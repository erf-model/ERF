#include <cmath>
#include <limits>
#include <utility>

#include <AMReX.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Reduce.H>

#include <gtest/gtest.h>

#include <ERF_Constants.H>
#include <ERF_EOS.H>
#include <ERF_IndexDefines.H>
#include <ERF_LandSurface.H>
#include <ERF_RadStruct.H>
#include <ERF_SEBSurfaceMaps.H>
#include <ERF_TwoStreamRadiation.H>
#include "ERF_TwoStreamWithLand.H"

// The ground's shortwave albedo and longwave emissivity per column from a file, with
// erf.radiation.seb_albedo_from_file and erf.radiation.seb_emissivity_from_file. ERF hands
// the two-stream scheme the file's fields (SEBSurfaceMaps) at every radiation step; what is
// tested here is the copy, the range the start-up message prints, and that the sweep and
// the balance then use the column's own value exactly as they use the one domain value.
//
// A 2 x 1 level of 100 m columns under a dry, clear atmosphere without Rayleigh scattering,
// so the shortwave reaching the ground does not depend on the ground:
//   absorbed shortwave = (1 - albedo) SW_down
//   absorbed longwave  = emissivity (LW_down - sigma T_s^4)
// and the two columns share SW_down, LW_down and T_s.

namespace {

using namespace amrex;

constexpr Real t_skin0 = Real(300.0);
constexpr Real dt = Real(10.0);
// Column 0 (west) holds the values of the inputs; column 1 (east) its own.
constexpr Real albedo_scalar = Real(0.20);
constexpr Real albedo_east = Real(0.45);
constexpr Real emissivity_scalar = Real(0.96);
constexpr Real emissivity_east = Real(0.80);

class ScopedThrowOnAbort
{
public:
    ScopedThrowOnAbort () : m_saved(amrex::system::throw_exception)
    {
        amrex::system::throw_exception = true;
    }
    ~ScopedThrowOnAbort () { amrex::system::throw_exception = m_saved; }
    ScopedThrowOnAbort (const ScopedThrowOnAbort&) = delete;
    ScopedThrowOnAbort& operator= (const ScopedThrowOnAbort&) = delete;
private:
    int m_saved;
};

BoxArray collapse_z (const BoxArray& ba)
{
    BoxList boxes = ba.boxList();
    for (auto& box : boxes) { box.setRange(2, 0); }
    return BoxArray(std::move(boxes));
}

// The value of a one-component field in the column (ic, 0), ghost columns included.
Real value_at (const MultiFab& mf, int ic)
{
    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    const Box point_box(IntVect(ic, 0, 0), IntVect(ic, 0, 0));
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box overlap = point_box & mfi.fabbox();
        if (overlap.isEmpty()) { continue; }
        const auto array = mf.const_array(mfi);
        reduce_op.eval(overlap, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real> { return {array(i, j, k)}; });
    }
    Gpu::streamSynchronize();
    Real value = amrex::get<0>(reduce_data.value());
    ParallelDescriptor::ReduceRealSum(value);
    return value;
}

// One column's value of a one-component field, ghost columns included.
void set_column (MultiFab& mf, int ic, Real value)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (i == ic) { a(i, j, k) = value; }
        });
    }
    Gpu::streamSynchronize();
}

RadChoice balance (Real albedo, Real emissivity)
{
    RadChoice rad;
    rad.enabled = true;
    rad.sw_enabled = true;
    rad.lw_enabled = true;
    rad.fixed_solar_zenith_angle = Real(0.5);
    rad.fixed_total_solar_irradiance = Real(1360.9);
    rad.sw_kscat_dry = Real(0.0);
    rad.rad_t_sfc = t_skin0;
    rad.surface_albedo_sw = albedo;
    rad.surface_emissivity_lw = emissivity;
    rad.seb_enable = true;
    rad.seb_use_radiation_fluxes = true;
    rad.seb_prognostic_enable = true;
    rad.seb_hfx_default = Real(0.0);
    rad.seb_lh_default = Real(0.0);
    rad.seb_grdflx_default = Real(0.0);
    rad.seb_t_deep_default = t_skin0;
    rad.seb_surface_heat_capacity = Real(20000.0);
    rad.seb_turbulent_flux_source = SEBTurbulentFluxSource::Defaults;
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

// A file field as the wrfinput reader holds it: one component on the level's 2D grids with
// one ghost column, west and east values in the valid columns and in the ghost columns
// beside them.
MultiFab file_field (const Level& L, Real west, Real east)
{
    MultiFab mf(L.ba2d, L.dm, 1, IntVect(1, 1, 0));
    mf.setVal(west);
    set_column(mf, 1, east);
    set_column(mf, 2, east);
    return mf;
}

struct Pair { Real west, east; };
struct StepResult { Pair albedo, emissivity, sw_net, lw_net, skin; };

// One radiation step and one step of the balance from a skin of 300 K. The inputs' values
// are albedo and emissivity; a non-null map replaces them per column.
StepResult one_step (Real albedo, Real emissivity, const MultiFab* albedo_map, const MultiFab* emissivity_map)
{
    const Level L{};
    const RadChoice rad = balance(albedo, emissivity);

    MultiFab state(L.ba, L.dm, RhoQ2_comp + 1, 0);
    state.setVal(Real(0.0));
    state.setVal(Real(1.0), Rho_comp, 1);
    state.setVal(getThgivenRandT(Real(1.0), Real(290.0), RdoCp), RhoTheta_comp, 1);

    TwoStreamWithLand radiation;
    radiation.resize(1, rad);
    radiation.define_level(0, rad, RdoCp, L.ba2d, L.dm, L.ba, L.domain);

    LandSurface lsm;
    lsm.ReSize(1);
    lsm.SetModel<NullSurf>();
    MultiFab qheating(L.ba, L.dm, 2, 0);
    MultiFab rad_fluxes(convert(L.ba, IntVect(0, 0, 1)), L.dm, 4, 0);
    const Vector<const MultiFab*> radiation_inputs {};
    const SEBSurfaceMaps maps{albedo_map, emissivity_map};

    radiation.rad.advance(0, 1, Real(0.0), dt, "pre_dycore",
                          state, nullptr, L.geom, lsm, radiation_inputs, false,
                          &qheating, &rad_fluxes, nullptr, nullptr, nullptr, nullptr, nullptr,
                          0.0, false, nullptr, maps);
    radiation.rad.advance(0, 1, dt, dt, "post_dycore",
                          state, nullptr, L.geom, lsm, radiation_inputs, false,
                          nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                          0.0, false, nullptr, maps);

    const MultiFab* alb = radiation.land.seb_albedo(0);
    const MultiFab* eps = radiation.land.seb_emissivity(0);
    const MultiFab* sw = radiation.land.seb_sw_net(0);
    const MultiFab* lw = radiation.land.seb_lw_net(0);
    const MultiFab* skin = radiation.rad.prognostic_surface_temperature_state(0);
    AMREX_ALWAYS_ASSERT(alb && eps && sw && lw && skin);
    return {{value_at(*alb, 0), value_at(*alb, 1)}, {value_at(*eps, 0), value_at(*eps, 1)},
            {value_at(*sw, 0), value_at(*sw, 1)}, {value_at(*lw, 0), value_at(*lw, 1)},
            {value_at(*skin, 0), value_at(*skin, 1)}};
}

} // namespace

TEST(SEBSurfaceMaps, DefaultsAreOffAndTheMapsAreEmpty)
{
    const RadChoice rad{};
    EXPECT_FALSE(rad.seb_albedo_from_file);
    EXPECT_FALSE(rad.seb_emissivity_from_file);
    const SEBSurfaceMaps maps{};
    EXPECT_EQ(maps.albedo, nullptr);
    EXPECT_EQ(maps.emissivity, nullptr);
}

// The copy takes the valid columns and the ghost columns the two fields share, as the
// fill with the one domain value does. Nothing reads those ghost columns today.
TEST(SEBSurfaceMaps, ApplyCopiesValidAndGhostColumns)
{
    const Level L{};
    const MultiFab map = file_field(L, Real(0.11), Real(0.37));
    MultiFab field(L.ba2d, L.dm, 1, IntVect(1, 1, 0));
    field.setVal(Real(0.3));
    seb_apply_surface_map(field, map, "albedo");
    EXPECT_EQ(value_at(field, -1), Real(0.11));
    EXPECT_EQ(value_at(field, 0), Real(0.11));
    EXPECT_EQ(value_at(field, 1), Real(0.37));
    EXPECT_EQ(value_at(field, 2), Real(0.37));

    // A field without ghost columns takes the valid ones.
    MultiFab bare(L.ba2d, L.dm, 1, 0);
    bare.setVal(Real(0.3));
    seb_apply_surface_map(bare, map, "albedo");
    EXPECT_EQ(bare.min(0), Real(0.11));
    EXPECT_EQ(bare.max(0), Real(0.37));
}

// A map on other grids, or with more than one component, stops the run.
TEST(SEBSurfaceMaps, ApplyRefusesAMapOnOtherGrids)
{
    const ScopedThrowOnAbort throw_on_abort;
    const Level L{};
    MultiFab field(L.ba2d, L.dm, 1, IntVect(1, 1, 0));
    field.setVal(Real(0.3));

    const BoxArray other(Box(IntVect(0, 0, 0), IntVect(3, 0, 0)));
    MultiFab wide(other, DistributionMapping(other), 1, 0);
    wide.setVal(Real(0.5));
    EXPECT_THROW(seb_apply_surface_map(field, wide, "albedo"), amrex::RuntimeError);

    MultiFab two_comp(L.ba2d, L.dm, 2, 0);
    two_comp.setVal(Real(0.5));
    EXPECT_THROW(seb_apply_surface_map(field, two_comp, "albedo"), amrex::RuntimeError);
    // Nothing was copied.
    EXPECT_EQ(field.min(0), Real(0.3));
    EXPECT_EQ(field.max(0), Real(0.3));
}

// The range of the start-up message: the valid columns only.
TEST(SEBSurfaceMaps, RangeCountsTheValidColumns)
{
    const Level L{};
    MultiFab map = file_field(L, Real(0.11), Real(0.37));
    set_column(map, -1, Real(0.01));   // ghost columns: not counted
    set_column(map, 2, Real(0.99));
    const SEBSurfaceMapRange range = seb_surface_map_range(map);
    EXPECT_EQ(range.n_columns, 2);
    EXPECT_EQ(range.v_min, Real(0.11));
    EXPECT_EQ(range.v_max, Real(0.37));
}

// apply_surface_maps sets the fields before the first radiation step, for output at step 0.
TEST(SEBSurfaceMaps, ApplyAtStartSetsTheFieldsBeforeTheFirstStep)
{
    const Level L{};
    const RadChoice rad = balance(albedo_scalar, emissivity_scalar);
    TwoStreamWithLand radiation;
    radiation.resize(1, rad);
    radiation.define_level(0, rad, RdoCp, L.ba2d, L.dm, L.ba, L.domain);
    ASSERT_NE(radiation.land.seb_albedo(0), nullptr);
    ASSERT_NE(radiation.land.seb_emissivity(0), nullptr);
    EXPECT_EQ(radiation.land.seb_albedo(0)->min(0), albedo_scalar);
    EXPECT_EQ(radiation.land.seb_albedo(0)->max(0), albedo_scalar);
    EXPECT_EQ(radiation.land.seb_emissivity(0)->min(0), emissivity_scalar);
    EXPECT_EQ(radiation.land.seb_emissivity(0)->max(0), emissivity_scalar);

    const MultiFab albedo_map = file_field(L, albedo_scalar, albedo_east);
    // The albedo alone: the emissivity stays the input's value.
    radiation.land.apply_surface_maps(0, SEBSurfaceMaps{&albedo_map, nullptr});
    EXPECT_EQ(value_at(*radiation.land.seb_albedo(0), 0), albedo_scalar);
    EXPECT_EQ(value_at(*radiation.land.seb_albedo(0), 1), albedo_east);
    EXPECT_EQ(radiation.land.seb_emissivity(0)->min(0), emissivity_scalar);
    EXPECT_EQ(radiation.land.seb_emissivity(0)->max(0), emissivity_scalar);

    const MultiFab emissivity_map = file_field(L, emissivity_scalar, emissivity_east);
    radiation.land.apply_surface_maps(0, SEBSurfaceMaps{nullptr, &emissivity_map});
    EXPECT_EQ(value_at(*radiation.land.seb_emissivity(0), 0), emissivity_scalar);
    EXPECT_EQ(value_at(*radiation.land.seb_emissivity(0), 1), emissivity_east);
}

// The sweep and the balance use the column's own albedo and emissivity.
TEST(SEBSurfaceMaps, SweepAndBalanceUseTheColumnsOwnValues)
{
    const Level L{};
    const MultiFab albedo_map = file_field(L, albedo_scalar, albedo_east);
    const MultiFab emissivity_map = file_field(L, emissivity_scalar, emissivity_east);

    // Without maps: the inputs' values in both columns, and two equal columns.
    const StepResult off = one_step(albedo_scalar, emissivity_scalar, nullptr, nullptr);
    EXPECT_EQ(off.albedo.west, albedo_scalar);
    EXPECT_EQ(off.albedo.east, albedo_scalar);
    EXPECT_EQ(off.emissivity.west, emissivity_scalar);
    EXPECT_EQ(off.emissivity.east, emissivity_scalar);
    EXPECT_EQ(off.sw_net.west, off.sw_net.east);
    EXPECT_EQ(off.lw_net.west, off.lw_net.east);
    EXPECT_EQ(off.skin.west, off.skin.east);
    // A lit ground that loses longwave: the ratios below are not ratios of zeros.
    EXPECT_GT(off.sw_net.west, Real(100.0));
    EXPECT_LT(off.lw_net.west, Real(-10.0));

    const StepResult on = one_step(albedo_scalar, emissivity_scalar, &albedo_map, &emissivity_map);
    EXPECT_EQ(on.albedo.west, albedo_scalar);
    EXPECT_EQ(on.albedo.east, albedo_east);
    EXPECT_EQ(on.emissivity.west, emissivity_scalar);
    EXPECT_EQ(on.emissivity.east, emissivity_east);

    // The west column holds the inputs' values: the run without the maps, bit for bit.
    EXPECT_EQ(on.sw_net.west, off.sw_net.west);
    EXPECT_EQ(on.lw_net.west, off.lw_net.west);
    EXPECT_EQ(on.skin.west, off.skin.west);

    // The east column: a run whose inputs hold the east values, bit for bit.
    const StepResult east = one_step(albedo_east, emissivity_east, nullptr, nullptr);
    EXPECT_EQ(on.sw_net.east, east.sw_net.east);
    EXPECT_EQ(on.lw_net.east, east.lw_net.east);
    EXPECT_EQ(on.skin.east, east.skin.east);

    // Closed forms. SW_down, LW_down and T_s are the same in the two columns, so
    //   sw_net,east / sw_net,west = (1 - albedo_east) / (1 - albedo_west)
    //   lw_net,east / lw_net,west = emissivity_east / emissivity_west
    const Real eps = std::numeric_limits<Real>::epsilon();
    const Real sw_expected = on.sw_net.west * (Real(1.0) - albedo_east) / (Real(1.0) - albedo_scalar);
    const Real lw_expected = on.lw_net.west * emissivity_east / emissivity_scalar;
    EXPECT_NEAR(on.sw_net.east, sw_expected, Real(64.0) * eps * std::abs(sw_expected));
    EXPECT_NEAR(on.lw_net.east, lw_expected, Real(64.0) * eps * std::abs(lw_expected));
    // The two ratios are far from one: 0.6875 and 0.8333.
    EXPECT_LT(on.sw_net.east, Real(0.7) * on.sw_net.west);
    EXPECT_GT(on.lw_net.east, Real(0.84) * on.lw_net.west);   // both negative

    // The balance is explicit: T_s += dt (sw_net + lw_net) / C_s with no other flux here
    // (the deep temperature equals the first skin), so the skins differ by the fluxes.
    const Real c_s = balance(albedo_scalar, emissivity_scalar).seb_surface_heat_capacity;
    const Real d_expected = dt * ((on.sw_net.east + on.lw_net.east) - (on.sw_net.west + on.lw_net.west)) / c_s;
    EXPECT_LT(d_expected, Real(-0.05));
    EXPECT_NEAR(on.skin.east - on.skin.west, d_expected, Real(16.0) * eps * t_skin0);
}

// One map alone leaves the other property at its input.
TEST(SEBSurfaceMaps, OneMapLeavesTheOtherPropertyAtItsInput)
{
    const Level L{};
    const MultiFab albedo_map = file_field(L, albedo_scalar, albedo_east);
    const MultiFab emissivity_map = file_field(L, emissivity_scalar, emissivity_east);
    const StepResult off = one_step(albedo_scalar, emissivity_scalar, nullptr, nullptr);

    const StepResult alb = one_step(albedo_scalar, emissivity_scalar, &albedo_map, nullptr);
    EXPECT_EQ(alb.albedo.east, albedo_east);
    EXPECT_EQ(alb.emissivity.east, emissivity_scalar);
    EXPECT_EQ(alb.lw_net.east, off.lw_net.east);
    EXPECT_LT(alb.sw_net.east, off.sw_net.east);

    const StepResult emi = one_step(albedo_scalar, emissivity_scalar, nullptr, &emissivity_map);
    EXPECT_EQ(emi.albedo.east, albedo_scalar);
    EXPECT_EQ(emi.emissivity.east, emissivity_east);
    EXPECT_EQ(emi.sw_net.east, off.sw_net.east);
    EXPECT_GT(emi.lw_net.east, off.lw_net.east);
}
