#include <cmath>
#include <limits>
#include <string>
#include <utility>

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>
#include <AMReX_Utility.H>
#include <AMReX_iMultiFab.H>

#include <gtest/gtest.h>

#include <ERF_Constants.H>
#include <ERF_EOS.H>
#include <ERF_IndexDefines.H>
#include <ERF_LandSurface.H>
#include <ERF_RadStruct.H>
#include <ERF_SEBSoilInit.H>
#include <ERF_TwoStreamRadiation.H>
#include "ERF_TwoStreamWithLand.H"

// The first soil water of the force-restore balance from the soil moisture profile of the
// initial file (ERF_SEBSoilInit.H, erf.radiation.seb_init_soil_moisture_from_file): the
// layer weights of a mean over a depth, the weighted copy into the land columns, and the
// deep water content as carried state of the balance (not reset each step, one of the
// fields a new level takes from its parent, held by the checkpoint).

namespace {

using namespace amrex;

// Layers whose thicknesses and partial sums are exact in binary: 0.125, 0.375, 1 and 2 m
const Vector<Real> layers {Real(0.125), Real(0.25), Real(0.625), Real(1.0)};

constexpr Real q_default = Real(0.75);
constexpr Real q_lo = Real(0.0);
constexpr Real q_hi = Real(0.5);

// The file's profile: exact in single precision, and not linear in the layer
Real file_value (int n, int i, int j)
{
    return Real(0.0625) + Real(0.015625) * n * n + Real(0.00390625) * i + Real(0.0078125) * j;
}
bool is_water (int i, int j) { return i >= 2 && j < 2; }

// The sum and the number of the values of one column: over the valid boxes, or, with
// ghosts, over every box that holds the column in its ghost cells too.
std::pair<Real, int> value_and_count (const MultiFab& mf, const IntVect& point, bool ghosts)
{
    ReduceOps<ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<Real, int> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;
    const Box point_box(point, point);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box overlap = point_box & (ghosts ? mfi.fabbox() : mfi.validbox());
        if (overlap.isEmpty()) { continue; }
        const auto array = mf.const_array(mfi);
        reduce_op.eval(overlap, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple { return {array(i, j, k), 1}; });
    }
    Gpu::streamSynchronize();
    const ReduceTuple result = reduce_data.value();
    Real value = amrex::get<0>(result);
    int count = amrex::get<1>(result);
    ParallelDescriptor::ReduceRealSum(value);
    ParallelDescriptor::ReduceIntSum(count);
    return {value, count};
}

// The value of one column: the valid one, or, for a column outside the valid boxes, the
// mean of the ghost values that hold it.
Real value_at (const MultiFab& mf, int i, int j)
{
    auto vc = value_and_count(mf, IntVect(i, j, 0), false);
    if (vc.second == 0) { vc = value_and_count(mf, IntVect(i, j, 0), true); }
    AMREX_ALWAYS_ASSERT(vc.second > 0);
    return vc.first / static_cast<Real>(vc.second);
}

void set_column (MultiFab& mf, int ic, int jc, int comp, Real value)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (i == ic && j == jc) { a(i, j, k, comp) = value; }
        });
    }
    Gpu::streamSynchronize();
}

// An 8 x 4 level in two boxes, i = 0..3 and i = 4..7. The balance's field starts at 0.75
// in every column and ghost column. The file's ghost columns hold -1. Water is i >= 2 with
// j < 2 (in both boxes); the column (0, 3) carries the mask of a building's column (2),
// which is land.
// The file's water content and the mask of SoilCase, valid cells only. A free function:
// nvcc refuses a device lambda inside a constructor.
void fill_soil_case (MultiFab& file, iMultiFab& mask)
{
    const int nlayers = file.nComp();
    for (MFIter mfi(file); mfi.isValid(); ++mfi) {
        const auto f = file.array(mfi);
        const auto m = mask.array(mfi);
        ParallelFor(mfi.validbox(), nlayers,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            f(i, j, k, n) = Real(0.0625) + Real(0.015625) * n * n + Real(0.00390625) * i +
                            Real(0.0078125) * j;
            m(i, j, k) = (i >= 2 && j < 2) ? 0 : ((i == 0 && j == 3) ? 2 : 1);
        });
    }
    Gpu::streamSynchronize();
}

struct SoilCase
{
    Box domain{IntVect(0, 0, 0), IntVect(7, 3, 0)};
    BoxArray ba;
    DistributionMapping dm;
    MultiFab q, file;
    iMultiFab mask;

    SoilCase ()
    {
        ba.define(domain);
        ba.maxSize(IntVect(4, 4, 1));
        dm.define(ba);
        const IntVect ng(1, 1, 0);
        const int nlayers = static_cast<int>(layers.size());
        q.define(ba, dm, 1, ng);
        file.define(ba, dm, nlayers, ng);
        mask.define(ba, dm, 1, ng);
        q.setVal(q_default);
        file.setVal(Real(-1.0));
        mask.setVal(0);
        fill_soil_case(file, mask);
    }
};

SEBSoilInitReport over_ranks (SEBSoilInitReport r)
{
    ParallelDescriptor::ReduceLongSum(r.n_set);
    ParallelDescriptor::ReduceLongSum(r.n_refused);
    ParallelDescriptor::ReduceRealMin(r.q_min);
    ParallelDescriptor::ReduceRealMax(r.q_max);
    ParallelDescriptor::ReduceRealMax(r.q_refused_max);
    return r;
}

Real mean_of (const Vector<Real>& w, int i, int j)
{
    Real mean = Real(0.0);
    for (int n = 0; n < static_cast<int>(w.size()); ++n) { mean += w[n] * file_value(n, i, j); }
    return mean;
}

// ---- the balance: a 2 x 1 level of 100 m columns on the scalar flux defaults ----

constexpr Real q_s0 = Real(0.25);
constexpr Real q_deep_default = Real(0.25);
constexpr Real q_deep_west = Real(0.25);    // column 0: the default's value
constexpr Real q_deep_east = Real(0.375);   // column 1
constexpr Real dt = Real(1024.0);
constexpr Real tau_q = Real(4096.0);

BoxArray collapse_z (const BoxArray& ba)
{
    BoxList boxes = ba.boxList();
    for (auto& box : boxes) { box.setRange(2, 0); }
    return BoxArray(std::move(boxes));
}

RadChoice balance (bool soil_from_file)
{
    RadChoice rad;
    rad.enabled = true;
    rad.sw_enabled = false;
    rad.lw_enabled = true;
    rad.fixed_solar_zenith_angle = Real(0.5);
    rad.fixed_total_solar_irradiance = Real(1360.9);
    rad.rad_t_sfc = Real(300.0);
    rad.surface_emissivity_lw = Real(1.0);
    rad.seb_enable = true;
    rad.seb_use_radiation_fluxes = false;
    rad.seb_prognostic_enable = true;
    rad.seb_sw_flux_default = Real(0.0);
    rad.seb_lw_flux_default = Real(0.0);
    rad.seb_hfx_default = Real(0.0);
    rad.seb_lh_default = Real(0.0);
    rad.seb_grdflx_default = Real(0.0);
    rad.seb_q_sfc_default = q_s0;
    rad.seb_q_deep_default = q_deep_default;
    rad.seb_moisture_restore_timescale_s = tau_q;
    rad.seb_turbulent_flux_source = SEBTurbulentFluxSource::Defaults;
    rad.seb_init_soil_moisture_from_file = soil_from_file;
    return rad;
}

struct Level
{
    Box domain{IntVect(0, 0, 0), IntVect(1, 0, 3)};
    RealBox real_box{{0.0, 0.0, 0.0}, {200.0, 100.0, 400.0}};
    int is_periodic[3] = {1, 1, 0};
    Geometry geom{domain, &real_box, 0, is_periodic};
    BoxArray ba{domain};
    BoxArray ba2d{collapse_z(ba)};
    DistributionMapping dm{ba};
};

// The deep water the test writes in place of ERF::init_seb_soil_moisture_from_file. With
// the input off the class hands out no writable field, so the test takes the read-only
// one: the balance must then overwrite what is written here.
void write_deep (TwoStreamWithLand& radiation)
{
    MultiFab* state_deep = radiation.land.seb_q_deep_state(0);
    MultiFab* deep = state_deep ? state_deep : const_cast<MultiFab*>(radiation.land.seb_q_deep(0));
    AMREX_ALWAYS_ASSERT(deep != nullptr);
    set_column(*deep, 0, 0, 0, q_deep_west);
    set_column(*deep, 1, 0, 0, q_deep_east);
}

struct Pair { Real west, east; };
struct StepResult { Pair q_s, q_deep; };

StepResult one_step (bool soil_from_file)
{
    const Level L{};
    const RadChoice rad = balance(soil_from_file);

    MultiFab state(L.ba, L.dm, RhoQ2_comp + 1, 0);
    state.setVal(Real(0.0));
    state.setVal(Real(1.0), Rho_comp, 1);
    state.setVal(getThgivenRandT(Real(1.0), Real(290.0), RdoCp), RhoTheta_comp, 1);

    TwoStreamWithLand radiation;
    radiation.resize(1, rad);
    radiation.define_level(0, rad, RdoCp, L.ba2d, L.dm, L.ba, L.domain);
    write_deep(radiation);

    LandSurface lsm;
    lsm.ReSize(1);
    lsm.SetModel<NullSurf>();
    MultiFab qheating(L.ba, L.dm, 2, 0);
    MultiFab rad_fluxes(convert(L.ba, IntVect(0, 0, 1)), L.dm, 4, 0);
    const Vector<const MultiFab*> radiation_inputs {};

    radiation.rad.advance(0, 1, Real(0.0), dt, "pre_dycore",
                          state, nullptr, L.geom, lsm, radiation_inputs, false,
                          &qheating, &rad_fluxes, nullptr, nullptr, nullptr, nullptr, nullptr,
                          0.0, false);
    radiation.rad.advance(0, 1, dt, dt, "post_dycore",
                          state, nullptr, L.geom, lsm, radiation_inputs, false,
                          nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                          0.0, false);

    const MultiFab* q_s = radiation.land.seb_q_sfc_state(0);
    const MultiFab* q_deep = radiation.land.seb_q_deep(0);
    AMREX_ALWAYS_ASSERT(q_s != nullptr && q_deep != nullptr);
    return {{value_at(*q_s, 0, 0), value_at(*q_s, 1, 0)},
            {value_at(*q_deep, 0, 0), value_at(*q_deep, 1, 0)}};
}

} // namespace

TEST(SEBSoilInit, DefaultIsOff)
{
    const RadChoice rad{};
    EXPECT_FALSE(rad.seb_init_soil_moisture_from_file);
}

// A depth at a layer boundary, inside a layer, inside the first layer and the whole soil.
// Every overlap is exact in binary, so the weights are compared without a tolerance.
TEST(SEBSoilInit, WeightsAreTheLayerOverlapsOverTheDepth)
{
    Vector<Real> w;
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(1.0), w));
    EXPECT_EQ(w, (Vector<Real>{Real(0.125), Real(0.25), Real(0.625), Real(0.0)}));
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(0.5), w));
    EXPECT_EQ(w, (Vector<Real>{Real(0.25), Real(0.5), Real(0.25), Real(0.0)}));
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(0.0625), w));
    EXPECT_EQ(w, (Vector<Real>{Real(1.0), Real(0.0), Real(0.0), Real(0.0)}));
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(2.0), w));
    EXPECT_EQ(w, (Vector<Real>{Real(0.0625), Real(0.125), Real(0.3125), Real(0.5)}));
    ASSERT_TRUE(seb_soil_layer_weights({Real(0.5)}, Real(0.25), w));
    EXPECT_EQ(w, (Vector<Real>{Real(1.0)}));
}

// The weights sum to one for thicknesses that are not exact, here Noah's as single
// precision holds them, and a layer below the depth has none.
TEST(SEBSoilInit, WeightsSumToOne)
{
    const Vector<Real> noah {static_cast<Real>(0.1F), static_cast<Real>(0.3F),
                             static_cast<Real>(0.6F), static_cast<Real>(1.0F)};
    for (const Real depth : {Real(0.05), Real(0.1), Real(0.4), Real(1.0), Real(1.7), Real(2.0)}) {
        Vector<Real> w;
        ASSERT_TRUE(seb_soil_layer_weights(noah, depth, w)) << depth;
        Real sum = Real(0.0);
        Real top = Real(0.0);
        for (int n = 0; n < 4; ++n) {
            EXPECT_GE(w[n], Real(0.0));
            if (top >= depth) { EXPECT_EQ(w[n], Real(0.0)) << depth << " " << n; }
            sum += w[n];
            top += noah[n];
        }
        EXPECT_NEAR(sum, Real(1.0), Real(4.0) * std::numeric_limits<Real>::epsilon()) << depth;
    }
}

// Soil shallower than the depth is refused, beyond a relative shortfall of
// seb_soil_depth_rel_tol that single-precision thicknesses can leave; so are a thickness
// or a depth that is not finite and positive, and no layer at all.
TEST(SEBSoilInit, WeightsRefuseShallowSoilAndBadThicknesses)
{
    Vector<Real> w {Real(9.0)};
    EXPECT_FALSE(seb_soil_layer_weights(layers, Real(2.5), w));
    EXPECT_TRUE(w.empty());
    EXPECT_FALSE(seb_soil_layer_weights(layers, Real(2.0) * (Real(1.0) + Real(4.0) * seb_soil_depth_rel_tol), w));
    // Inside the tolerance: the whole soil, with the weights of the thicknesses
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(2.0) * (Real(1.0) + Real(0.25) * seb_soil_depth_rel_tol), w));
    EXPECT_EQ(w, (Vector<Real>{Real(0.0625), Real(0.125), Real(0.3125), Real(0.5)}));

    const Real inf = std::numeric_limits<Real>::infinity();
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_FALSE(seb_soil_layer_weights({}, Real(1.0), w));
    for (const Real bad : {Real(0.0), Real(-0.25), inf, nan}) {
        EXPECT_FALSE(seb_soil_layer_weights(layers, bad, w)) << bad;
        EXPECT_FALSE(seb_soil_layer_weights({Real(0.5), bad, Real(2.0)}, Real(0.25), w)) << bad;
        EXPECT_TRUE(w.empty());
    }
}

TEST(SEBSoilInit, LandTakesTheWeightedMeanWaterKeepsTheDefault)
{
    SoilCase c;
    Vector<Real> w;
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(1.0), w));
    const SEBSoilInitReport r =
        over_ranks(seb_init_soil_moisture_from_file(c.q, c.file, w, &c.mask, q_lo, q_hi));
    EXPECT_EQ(r.n_set, 20);   // 32 columns, 12 of them water
    EXPECT_EQ(r.n_refused, 0);
    EXPECT_EQ(r.q_min, mean_of(w, 0, 0));
    EXPECT_EQ(r.q_max, mean_of(w, 7, 3));
    for (int j = 0; j < 4; ++j) {
        for (int i = 0; i < 8; ++i) {
            EXPECT_EQ(value_at(c.q, i, j), is_water(i, j) ? q_default : mean_of(w, i, j))
                << "column (" << i << ", " << j << ")";
        }
    }
    // The mean is not that of the top layer or an unweighted one: 0.125 * 0 + 0.25 * 1 +
    // 0.625 * 4 = 2.75 times the layer slope above the top layer's value.
    EXPECT_EQ(value_at(c.q, 0, 0), Real(0.0625) + Real(2.75) * Real(0.015625));
    // Ghost columns are the caller's to fill
    EXPECT_EQ(value_at(c.q, -1, 2), q_default);
    EXPECT_EQ(value_at(c.q, 8, 3), q_default);
    // also the ghost columns one box holds of the other's land: (3, 3) seen from the east box
    const auto seam = value_and_count(c.q, IntVect(3, 3, 0), true);
    EXPECT_EQ(seam.second, 2);
    EXPECT_EQ(seam.first, mean_of(w, 3, 3) + q_default);
}

TEST(SEBSoilInit, NoMaskMeansAllLand)
{
    SoilCase c;
    Vector<Real> w;
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(0.0625), w));
    const SEBSoilInitReport r =
        over_ranks(seb_init_soil_moisture_from_file(c.q, c.file, w, nullptr, q_lo, q_hi));
    EXPECT_EQ(r.n_set, 32);
    EXPECT_EQ(value_at(c.q, 5, 1), file_value(0, 5, 1));
}

// A mean outside the range, or not finite, is counted and the column is left as it was. A
// bad value in a layer the mean does not reach, and one on water, are not read.
TEST(SEBSoilInit, UnusableLandMeansAreCountedAndNotCopied)
{
    SoilCase c;
    Vector<Real> w;
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(1.0), w));
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    set_column(c.file, 1, 2, 0, Real(4.0));     // land, box 0: mean above q_hi
    set_column(c.file, 5, 3, 1, nan);           // land, box 1: not finite
    set_column(c.file, 6, 2, 2, Real(-2.0));    // land, box 1: mean below q_lo
    set_column(c.file, 0, 1, 3, nan);           // land: the fourth layer has no weight
    set_column(c.file, 3, 0, 0, nan);           // water
    const SEBSoilInitReport r =
        over_ranks(seb_init_soil_moisture_from_file(c.q, c.file, w, &c.mask, q_lo, q_hi));
    EXPECT_EQ(r.n_refused, 3);
    EXPECT_EQ(r.n_set, 17);
    EXPECT_EQ(value_at(c.q, 1, 2), q_default);
    EXPECT_EQ(value_at(c.q, 5, 3), q_default);
    EXPECT_EQ(value_at(c.q, 6, 2), q_default);
    EXPECT_EQ(value_at(c.q, 0, 1), mean_of(w, 0, 1));
    EXPECT_EQ(value_at(c.q, 3, 0), q_default);
    // The highest finite refused mean: column (1, 2) with 4 in its top layer
    EXPECT_EQ(r.q_refused_max, mean_of(w, 1, 2) + Real(0.125) * (Real(4.0) - file_value(0, 1, 2)));
    // The bounds themselves are usable
    SoilCase edge;
    const SEBSoilInitReport e = over_ranks(seb_init_soil_moisture_from_file(
        edge.q, edge.file, w, &edge.mask, mean_of(w, 0, 0), mean_of(w, 7, 3)));
    EXPECT_EQ(e.n_refused, 0);
    EXPECT_EQ(e.n_set, 20);
}

// With the input the deep water is one of the fields a new level takes from its parent,
// the two-way coupling averages down and RemakeLevel carries over.
// The weights sum to one only to rounding. A profile with the same value in every layer has
// exactly that value as its mean: the rounded sum is held between the lowest and the
// highest layer. The thicknesses are single-precision numbers, as a file holds them.
TEST(SEBSoilInit, AUniformProfileGivesExactlyItsValue)
{
    const Vector<Real> file_layers {static_cast<Real>(0.1F), static_cast<Real>(0.3F),
                                    static_cast<Real>(0.6F), static_cast<Real>(1.0F)};
    int cases = 0;
    for (const Real value : {Real(1.0), Real(0.468), Real(0.45), Real(0.339)}) {
        for (int m = 1; m <= 40; ++m) {
            const Real depth = Real(0.05) * static_cast<Real>(m);   // 0.05 to 2 m
            Vector<Real> w;
            if (!seb_soil_layer_weights(file_layers, depth, w)) { continue; }
            SoilCase c;
            c.file.setVal(value);
            const SEBSoilInitReport r = over_ranks(
                seb_init_soil_moisture_from_file(c.q, c.file, w, &c.mask, Real(0.0), Real(2.0)));
            EXPECT_EQ(r.n_refused, 0) << "value " << value << ", depth " << depth;
            EXPECT_EQ(r.n_set, 20);
            EXPECT_EQ(r.q_min, value);
            EXPECT_EQ(r.q_max, value);
            EXPECT_EQ(value_at(c.q, 1, 2), value);
            ++cases;
        }
    }
    EXPECT_GT(cases, 100);
}

// The file holds single-precision water contents and the bounds are Real. A soil the file
// holds at a bound (saturated at the porosity 0.439: the float is 2.4e-8 of the value above
// the double) is taken and starts on the bound; a mean further outside is refused.
TEST(SEBSoilInit, AFileValueOnABoundIsTakenAsTheBound)
{
    Vector<Real> w;
    ASSERT_TRUE(seb_soil_layer_weights(layers, Real(1.0), w));
    for (const float bound : {0.439F, 0.421F, 0.476F, 0.404F, 1.0F}) {
        const Real in_file = static_cast<Real>(bound);
        const Real exact = Real(static_cast<double>(std::round(1000.0 * bound)) / 1000.0);
        // As the upper bound, then as the lower one
        for (int side = 0; side < 2; ++side) {
            SoilCase c;
            c.file.setVal(in_file);
            const Real lo = (side == 0) ? Real(0.0) : exact;
            const Real hi = (side == 0) ? exact : Real(2.0);
            const SEBSoilInitReport r = over_ranks(
                seb_init_soil_moisture_from_file(c.q, c.file, w, &c.mask, lo, hi));
            EXPECT_EQ(r.n_refused, 0) << bound;
            EXPECT_EQ(r.n_set, 20);
            EXPECT_GE(value_at(c.q, 1, 2), lo);
            EXPECT_LE(value_at(c.q, 1, 2), hi);
            EXPECT_NEAR(value_at(c.q, 1, 2), exact, Real(1.0e-6));
        }
    }
    // Outside the allowance, on either side
    for (const Real factor : {Real(1.0) + Real(8.0) * seb_soil_value_rel_tol,
                              Real(1.0) - Real(8.0) * seb_soil_value_rel_tol}) {
        SoilCase c;
        c.file.setVal(Real(0.25) * factor);
        const bool above = factor > Real(1.0);
        const SEBSoilInitReport r = over_ranks(seb_init_soil_moisture_from_file(
            c.q, c.file, w, &c.mask, above ? Real(0.0) : Real(0.25), above ? Real(0.25) : Real(1.0)));
        EXPECT_EQ(r.n_refused, 20);
        EXPECT_EQ(r.n_set, 0);
        EXPECT_EQ(value_at(c.q, 1, 2), q_default);
    }
}

TEST(SEBSoilInit, DeepWaterIsCarriedStateOnlyWithTheInput)
{
    const Level L{};
    for (const bool on : {false, true}) {
        const RadChoice rad = balance(on);
        TwoStreamWithLand radiation;
        radiation.resize(1, rad);
        radiation.define_level(0, rad, RdoCp, L.ba2d, L.dm, L.ba, L.domain);
        EXPECT_EQ(radiation.land.seb_q_deep_is_state(), on);
        EXPECT_EQ(radiation.land.seb_q_deep_state(0) != nullptr, on);
        EXPECT_NE(radiation.land.seb_q_sfc_state(0), nullptr);
        // The deep temperature is not carried by this input
        EXPECT_FALSE(radiation.land.seb_t_deep_is_state());
        const Vector<MultiFab*> fields = radiation.land.seb_prognostic_fields(0);
        ASSERT_EQ(static_cast<int>(fields.size()), on ? 3 : 2);
        EXPECT_EQ(fields[1], radiation.land.seb_q_sfc_state(0));
        if (on) { EXPECT_EQ(fields[2], radiation.land.seb_q_deep_state(0)); }
        EXPECT_EQ(radiation.land.seb_q_deep(0)->min(0), q_deep_default);
        EXPECT_EQ(radiation.land.seb_q_deep(0)->max(0), q_deep_default);
    }
}

// Without the input the balance sets the deep water to the default before each step, as
// it did. With it the columns keep their own and q_s restores toward it: without a latent
// heat flux the update is q_s += -(dt / tau_q)(q_s - q_deep), here a quarter of the way.
TEST(SEBSoilInit, BalanceKeepsThePerColumnDeepWaterAndRestoresTowardIt)
{
    const StepResult off = one_step(false);
    EXPECT_EQ(off.q_deep.west, q_deep_default);
    EXPECT_EQ(off.q_deep.east, q_deep_default);
    EXPECT_EQ(off.q_s.west, q_s0);
    EXPECT_EQ(off.q_s.east, q_s0);

    const StepResult on = one_step(true);
    EXPECT_EQ(on.q_deep.west, q_deep_west);
    EXPECT_EQ(on.q_deep.east, q_deep_east);
    EXPECT_EQ(on.q_s.west, q_s0);
    const Real expected = q_s0 + (dt / tau_q) * (q_deep_east - q_s0);   // 0.28125
    EXPECT_NEAR(on.q_s.east, expected, Real(4.0) * std::numeric_limits<Real>::epsilon());
    EXPECT_GT(on.q_s.east - q_s0, Real(0.03));
}

// The checkpoint holds the deep water with the input and not without it. A checkpoint
// without it leaves the default and says so; one with it, read without the input, is not
// read and the run says so.
TEST(SEBSoilInit, CheckpointHoldsTheDeepWaterWithTheInput)
{
    const Level L{};
    const Periodicity period = L.geom.periodicity();
    const std::string with = "unit_seb_soil_init_chk_with";
    const std::string without = "unit_seb_soil_init_chk_without";
    for (const auto& chk : {with, without}) {
        amrex::UtilCreateCleanDirectory(chk, true);
        amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
    }
    const std::string deep_file = "/Level_0/TwoStream_QDeep_H";

    for (const bool on : {true, false}) {
        const RadChoice rad = balance(on);
        TwoStreamWithLand written;
        written.resize(1, rad);
        written.define_level(0, rad, RdoCp, L.ba2d, L.dm, L.ba, L.domain);
        write_deep(written);
        written.land.write_checkpoint(0, on ? with : without);
    }
    EXPECT_TRUE(amrex::FileExists(with + deep_file));
    EXPECT_FALSE(amrex::FileExists(without + deep_file));
    // The deep temperature belongs to the other inputs
    EXPECT_FALSE(amrex::FileExists(with + "/Level_0/TwoStream_TDeep_H"));

    struct Case { bool on; const std::string* chk; Real west, east; const char* note; };
    const Case cases[] = {
        {true,  &with,    q_deep_west,    q_deep_east,    nullptr},
        {true,  &without, q_deep_default, q_deep_default,
         "NOTE: the checkpoint has no TwoStream_QDeep: "
         "erf.radiation.seb_init_soil_moisture_from_file is not used on this restart"},
        {false, &with,    q_deep_default, q_deep_default,
         "NOTE: the checkpoint holds TwoStream_QDeep, which is not read"},
        {false, &without, q_deep_default, q_deep_default, nullptr},
    };
    for (const Case& c : cases) {
        const RadChoice rad = balance(c.on);
        TwoStreamWithLand radiation;
        radiation.resize(1, rad);
        radiation.define_level(0, rad, RdoCp, L.ba2d, L.dm, L.ba, L.domain);
        testing::internal::CaptureStdout();
        radiation.land.read_checkpoint(0, *c.chk, period);
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_EQ(value_at(*radiation.land.seb_q_deep(0), 0, 0), c.west) << *c.chk << " " << c.on;
        EXPECT_EQ(value_at(*radiation.land.seb_q_deep(0), 1, 0), c.east) << *c.chk << " " << c.on;
        // Only the I/O rank prints.
        if (!ParallelDescriptor::IOProcessor()) { continue; }
        if (c.note) {
            EXPECT_NE(report.find(c.note), std::string::npos) << report;
        } else {
            EXPECT_EQ(report.find("TwoStream_QDeep"), std::string::npos) << report;
        }
    }
    if (ParallelDescriptor::IOProcessor()) {
        for (const auto& chk : {with, without}) { amrex::FileSystem::RemoveAll(chk); }
    }
}
