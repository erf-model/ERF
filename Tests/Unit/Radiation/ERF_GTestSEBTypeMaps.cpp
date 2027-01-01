#include <array>
#include <cmath>
#include <limits>
#include <utility>

#include <AMReX.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_Reduce.H>

#include <gtest/gtest.h>

#include <ERF_CanopyAir.H>
#include <ERF_Constants.H>
#include <ERF_EpochTime.H>
#include <ERF_NoahMPSoilTable.H>
#include <ERF_NoahMPVegetationTable.H>
#include <ERF_RadStruct.H>
#include <ERF_SEBTypeMaps.H>
#include <ERF_SimplifiedSEB.H>
#include <ERF_SurfaceMoisture.H>
#include <ERF_TwoStreamRadiation.H>
#include "ERF_TwoStreamWithLand.H"

// The soil and land-use categories per column from the initial file, with
// erf.radiation.seb_soil_type_from_file and erf.radiation.seb_vegetation_type_from_file.
// ERF hands the moisture field of the balance (ForceRestoreLand::seb_surface_moisture)
// the file's ISLTYP and IVGTYP (SEBTypeMaps). What is tested here:
//   - the tables hold Noah-MP's parameters by category, with water soil (14) unusable and
//     the land-use categories without vegetation (13, 15, 16, 17, 20) bare;
//   - each column of the moisture field is what the one-category formulas give for that
//     column's own category, a water or unknown category taking the inputs' one category;
//   - without the maps, or with maps that hold the inputs' categories everywhere, the field
//     is bit-identical to the one-category field;
//   - the start-up counts and the porosity check.
//
// A 4 x 1 level of surface columns, every column with the same skin temperature, water
// content and shortwave, so the columns differ only through their categories.

namespace {

using namespace amrex;
using namespace erf_surface_moisture;

constexpr int domain_soil = 3;          // sandy loam
constexpr int domain_veg = 5;           // mixed forests
constexpr Real t_skin = Real(295.0);
constexpr Real q_soil = Real(0.30);     // below the porosity of every land category
constexpr Real sw_net = Real(400.0);
constexpr Real albedo = Real(0.20);
constexpr Real lai = Real(2.0);
constexpr Real f_veg = Real(0.7);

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

struct Level
{
    Box domain{IntVect(0, 0, 0), IntVect(3, 0, 3)};
    BoxArray ba{domain};
    BoxArray ba2d{collapse_z(ba)};
    DistributionMapping dm{ba};
};

// The value of component @p comp of a field in the column (ic, 0).
Real value_at (const MultiFab& mf, int ic, int comp = 0)
{
    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    const Box point_box(IntVect(ic, 0, 0), IntVect(ic, 0, 0));
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box overlap = point_box & mfi.validbox();
        if (overlap.isEmpty()) { continue; }
        const auto array = mf.const_array(mfi);
        reduce_op.eval(overlap, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real> { return {array(i, j, k, comp)}; });
    }
    Gpu::streamSynchronize();
    Real value = amrex::get<0>(reduce_data.value());
    ParallelDescriptor::ReduceRealSum(value);
    return value;
}

// An integer field with one value per column, ghost columns included.
iMultiFab column_field (const Level& L, const std::array<int, 4>& values, int ngrow = 1)
{
    iMultiFab mf(L.ba2d, L.dm, 1, IntVect(ngrow, ngrow, 0));
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        const int v0 = values[0], v1 = values[1], v2 = values[2], v3 = values[3];
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            a(i, j, k) = (i <= 0) ? v0 : (i == 1) ? v1 : (i == 2) ? v2 : v3;
        });
    }
    Gpu::streamSynchronize();
    return mf;
}

RadChoice moisture_balance (int soil_type, int veg_type)
{
    RadChoice rad;
    rad.enabled = true;
    rad.surface_albedo_sw = albedo;
    rad.rad_t_sfc = t_skin;
    rad.seb_enable = true;
    rad.seb_sw_flux_default = sw_net;
    rad.seb_q_sfc_default = q_soil;
    rad.seb_surface_layer_uses_moisture = true;
    rad.seb_soil_type = soil_type;
    rad.seb_vegetation_type = veg_type;
    rad.seb_vegetation_fraction = f_veg;
    rad.seb_leaf_area_index = lai;
    // What RadChoice::init_params sets from the soil category.
    if (soil_type != 0) {
        rad.seb_soil_moisture_wilt = noahmp_soil_params(soil_type)->smc_wilt;
        rad.seb_soil_moisture_fc = noahmp_soil_params(soil_type)->smc_ref;
    }
    return rad;
}

// The moisture field of one level for the categories of @p rad and the maps.
MultiFab moisture_field (const RadChoice& rad, const iMultiFab* soil, const iMultiFab* veg,
                         const iMultiFab* land_mask = nullptr,
                         const SEBLeafColumns& leaves = SEBLeafColumns{})
{
    const Level L{};
    TwoStreamWithLand radiation;
    radiation.resize(1, rad);
    radiation.define_level(0, rad, Real(0.2857), L.ba2d, L.dm, L.ba, L.domain);
    const MultiFab* out = radiation.land.seb_surface_moisture(0, SEBTypeMaps{soil, veg, land_mask}, leaves);
    AMREX_ALWAYS_ASSERT(out != nullptr);
    MultiFab copy(out->boxArray(), out->DistributionMap(), out->nComp(), 0);
    MultiFab::Copy(copy, *out, 0, 0, out->nComp(), 0);
    return copy;
}

// One column's moisture as the one-category formulas give it for soil category @p sc and
// land-use category @p vc (0 for none).
struct Expected { Real soil_factor, veg_fraction, r_canopy, r_soil, rh, hs, z0; };
Expected one_category (int sc, int vc)
{
    const NoahMPSoilParams* s = noahmp_soil_params(sc);
    const NoahMPVegetationParams* v = (vc != 0) ? noahmp_vegetation_params(vc) : nullptr;
    // The land uses with LAI 0 all year in NoahmpTable.TBL, listed here rather than taken
    // from noahmp_has_vegetation, so that a change of that rule shows up as a failure.
    const bool bare = (vc == 13 || vc == 15 || vc == 16 || vc == 17 || vc == 20);
    const bool vegetated = (v != nullptr) && !bare;
    Expected e{};
    e.soil_factor = seb_moisture_availability(q_soil, s->smc_wilt, s->smc_ref);
    e.veg_fraction = vegetated ? f_veg : Real(0.0);
    e.r_canopy = vegetated
               ? seb_canopy_resistance_without_vpd(v->rs_min, v->rs_max, v->rgl, v->t_opt, lai,
                                                   sw_net / (Real(1.0) - albedo), t_skin, e.soil_factor)
               : no_flux_resistance;
    e.r_soil = seb_soil_evaporation_resistance(q_soil, s->smc_max, s->smc_wilt, s->bb, Real(0.1),
                                               noahmp_soil_resistance_exponent);
    e.rh = seb_soil_surface_relative_humidity(q_soil, s->smc_max, s->psi_sat, s->bb, t_skin);
    e.hs = vegetated ? v->hs : Real(0.0);
    // Z0MVT of the category, which the snow's masking by the canopy takes.
    e.z0 = vegetated ? v->z0 : Real(0.0);
    return e;
}

void expect_column (const MultiFab& m, int ic, const Expected& e, const char* what)
{
    const Real tol = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);
    EXPECT_NEAR(value_at(m, ic, SoilFactor), e.soil_factor, tol) << what;
    EXPECT_EQ(value_at(m, ic, VegetationFraction), e.veg_fraction) << what;
    EXPECT_NEAR(value_at(m, ic, CanopyResistanceWithoutVPD), e.r_canopy, tol * e.r_canopy) << what;
    EXPECT_NEAR(value_at(m, ic, SoilResistance), e.r_soil, tol * (Real(1.0) + e.r_soil)) << what;
    EXPECT_NEAR(value_at(m, ic, GroundRelativeHumidity), e.rh, tol) << what;
    EXPECT_EQ(value_at(m, ic, VaporDeficitParameter), e.hs) << what;
    EXPECT_EQ(value_at(m, ic, VegetationRoughness), e.z0) << what;
}

} // namespace

TEST(SEBTypeMaps, DefaultsAreOffAndTheMapsAreEmpty)
{
    const RadChoice rad{};
    EXPECT_FALSE(rad.seb_soil_type_from_file);
    EXPECT_FALSE(rad.seb_vegetation_type_from_file);
    const SEBTypeMaps maps{};
    EXPECT_EQ(maps.soil, nullptr);
    EXPECT_EQ(maps.vegetation, nullptr);
    EXPECT_EQ(maps.land_mask, nullptr);
}

TEST(SEBTypeMaps, TablesHoldNoahMPByCategory)
{
    const SEBTypeTables t = make_seb_type_tables();
    ASSERT_EQ(SEBTypeTables::n_soil, noahmp_num_soil_categories + 1);
    ASSERT_EQ(SEBTypeTables::n_veg, noahmp_num_vegetation_categories + 1);
    EXPECT_EQ(t.soil[0].usable, 0);
    EXPECT_EQ(t.veg[0].valid, 0);
    for (int c = 1; c < SEBTypeTables::n_soil; ++c) {
        const NoahMPSoilParams* p = noahmp_soil_params(c);
        EXPECT_EQ(t.soil[c].wilt, p->smc_wilt) << c;
        EXPECT_EQ(t.soil[c].fc, p->smc_ref) << c;
        EXPECT_EQ(t.soil[c].smc_max, p->smc_max) << c;
        EXPECT_EQ(t.soil[c].bb, p->bb) << c;
        EXPECT_EQ(t.soil[c].psi_sat, p->psi_sat) << c;
        EXPECT_EQ(t.soil[c].quartz, p->quartz) << c;
        EXPECT_EQ(t.soil[c].usable, (c == 14) ? 0 : 1) << c;
    }
    for (int c = 1; c < SEBTypeTables::n_veg; ++c) {
        const NoahMPVegetationParams* p = noahmp_vegetation_params(c);
        EXPECT_EQ(t.veg[c].rs_min, p->rs_min) << c;
        EXPECT_EQ(t.veg[c].rs_max, p->rs_max) << c;
        EXPECT_EQ(t.veg[c].rgl, p->rgl) << c;
        EXPECT_EQ(t.veg[c].t_opt, p->t_opt) << c;
        EXPECT_EQ(t.veg[c].hs, p->hs) << c;
        EXPECT_EQ(t.veg[c].valid, 1) << c;
        // Urban, snow and ice, barren, water and barren tundra have LAI 0 all year in
        // NoahmpTable.TBL, and no vegetation; urban (13) and barren tundra (20) have
        // Z0MVT > 0, so a roughness test would count them as vegetated.
        const bool bare = (c == 13 || c == 15 || c == 16 || c == 17 || c == 20);
        EXPECT_EQ(t.veg[c].vegetated, bare ? 0 : 1) << c;
    }
    // Categories outside the tables take entry 0.
    EXPECT_EQ(t.soil_of(0).usable, 0);
    EXPECT_EQ(t.soil_of(-3).usable, 0);
    EXPECT_EQ(t.soil_of(SEBTypeTables::n_soil).usable, 0);
    EXPECT_EQ(t.veg_of(0).valid, 0);
    EXPECT_EQ(t.veg_of(SEBTypeTables::n_veg).valid, 0);
    EXPECT_EQ(t.soil_of(8).smc_max, noahmp_soil_params(8)->smc_max);
}

// Each column takes its own categories. Column 0: silty clay loam under grassland.
// Column 1: water soil (14) and water land use (17), so the inputs' soil and no canopy.
// Column 2: sand (1) and barren (16), so sand with no canopy. Column 3: categories outside
// the tables (0), so the inputs' soil and canopy.
TEST(SEBTypeMaps, EachColumnTakesItsOwnCategories)
{
    const Level L{};
    const RadChoice rad = moisture_balance(domain_soil, domain_veg);
    const iMultiFab soil = column_field(L, {8, 14, 1, 0});
    const iMultiFab veg = column_field(L, {10, 17, 16, 0});
    const MultiFab m = moisture_field(rad, &soil, &veg);
    expect_column(m, 0, one_category(8, 10), "column 0: soil 8, grassland");
    expect_column(m, 1, one_category(domain_soil, 0), "column 1: water soil, water land use");
    expect_column(m, 2, one_category(1, 0), "column 2: sand, barren");
    expect_column(m, 3, one_category(domain_soil, domain_veg), "column 3: unknown categories");
}

// Motivation: with water on the leaves (erf.radiation.seb_canopy_interception) the moisture
// field hands the surface layer the wet fraction of each column (NP89 Eqs. 24 and 32), and
// marks the columns whose leaves can hold none (a category without vegetation, water, a
// building footprint, a leaf area index of 0), where the surface layer must keep the
// dry-leaf form.
TEST(SEBTypeMaps, WetLeafFractionMarksColumnsWithoutLeaves)
{
    using namespace erf_surface_moisture;
    const Level L{};
    // Grassland, barren, grassland under the water mask, grassland.
    const iMultiFab veg = column_field(L, {10, 16, 10, 10});
    const iMultiFab mask = column_field(L, {1, 1, 0, 1});
    RadChoice rad = moisture_balance(8, 10);
    rad.seb_canopy_interception = true;
    rad.seb_canopy_water_initial_kg_m2 = Real(0.1);
    const Real w_max = rad.seb_canopy_water_capacity_kg_m2 * rad.seb_vegetation_fraction *
                       rad.seb_leaf_area_index;
    ASSERT_GT(w_max, Real(0.1));
    const Real expected = std::cbrt((Real(0.1) / w_max) * (Real(0.1) / w_max));
    const MultiFab m = moisture_field(rad, nullptr, &veg, &mask);
    EXPECT_NEAR(value_at(m, 0, WetLeafFraction), expected, Real(1.0e-6));
    EXPECT_EQ(value_at(m, 1, WetLeafFraction), no_wet_leaves);
    EXPECT_EQ(value_at(m, 2, WetLeafFraction), no_wet_leaves);
    EXPECT_NEAR(value_at(m, 3, WetLeafFraction), expected, Real(1.0e-6));

    // Without a step the leaves' evaporation has no limit.
    EXPECT_EQ(m.min(WetLeafWaterRate), no_wet_leaf_limit);
    EXPECT_EQ(m.max(WetLeafWaterRate), no_wet_leaf_limit);

    // The columns the canopy water step holds no water in (a building footprint, a water
    // column of the balance's land mask, with or without type maps) are marked as well: the
    // surface layer must form no wet-leaf flux, dew included, that the step then drops.
    // With a step, the other columns carry the water on the leaves over it.
    {
        MultiFab foot(L.ba2d, L.dm, 1, 0);
        foot.setVal(Real(0.0));
        foot.setVal(Real(1.0), Box(IntVect(0, 0, 0), IntVect(0, 0, 0)), 0, 1);
        const iMultiFab balance_mask = column_field(L, {1, 1, 1, 0});
        const iMultiFab all_grass = column_field(L, {10, 10, 10, 10});
        SEBLeafColumns leaves;
        leaves.footprint = &foot;
        leaves.land_mask = &balance_mask;
        leaves.dt = Real(20.0);
        // No type maps at all: one category everywhere.
        for (const iMultiFab* map : {static_cast<const iMultiFab*>(nullptr), &all_grass}) {
            const MultiFab f = moisture_field(rad, nullptr, map, nullptr, leaves);
            EXPECT_EQ(value_at(f, 0, WetLeafFraction), no_wet_leaves) << "footprint";
            EXPECT_NEAR(value_at(f, 1, WetLeafFraction), expected, Real(1.0e-6));
            EXPECT_NEAR(value_at(f, 2, WetLeafFraction), expected, Real(1.0e-6));
            EXPECT_EQ(value_at(f, 3, WetLeafFraction), no_wet_leaves) << "water";
            EXPECT_EQ(value_at(f, 0, WetLeafWaterRate), no_wet_leaf_limit);
            EXPECT_NEAR(value_at(f, 1, WetLeafWaterRate), Real(0.1) / Real(20.0), Real(1.0e-8));
            EXPECT_EQ(value_at(f, 3, WetLeafWaterRate), no_wet_leaf_limit);
        }
        // A step that is not usable: no limit.
        leaves.dt = std::numeric_limits<Real>::infinity();
        EXPECT_EQ(value_at(moisture_field(rad, nullptr, nullptr, nullptr, leaves), 1, WetLeafWaterRate),
                  no_wet_leaf_limit);
    }

    // No leaf area: no leaves to hold water anywhere.
    rad.seb_leaf_area_index = Real(0.0);
    const MultiFab none = moisture_field(rad, nullptr, &veg, &mask);
    EXPECT_EQ(none.max(WetLeafFraction), no_wet_leaves);

    // Without the reservoir the component is 0 everywhere.
    rad.seb_leaf_area_index = Real(2.0);
    rad.seb_canopy_interception = false;
    rad.seb_canopy_water_initial_kg_m2 = Real(0.0);
    const MultiFab off = moisture_field(rad, nullptr, &veg, &mask);
    EXPECT_EQ(off.max(WetLeafFraction), Real(0.0));
    EXPECT_EQ(off.min(WetLeafFraction), Real(0.0));
}

// Motivation: with the snow's own vapor flux (erf.radiation.seb_snow_direct_sublimation) the
// moisture field hands the surface layer the snow-covered part of each column, the vegetated
// fraction of the rest and the snow there is over the step. A building footprint and a water
// column hold no snow (ForceRestoreSnow::step drops any flux there), so they must carry no
// snow-covered part; without the input the three components must leave every column as it
// was.
TEST(SEBTypeMaps, SnowCoveredPartAndTheVegetatedFractionOfTheRest)
{
    using namespace erf_surface_moisture;
    const Level L{};
    // Grassland, barren, grassland, grassland.
    const iMultiFab veg = column_field(L, {10, 16, 10, 10});
    RadChoice rad = moisture_balance(8, 10);
    rad.seb_snow_enable = true;
    rad.seb_snow_initial_swe_kg_m2 = Real(30.0);
    ASSERT_EQ(rad.seb_snow_critical_swe_kg_m2, Real(10.0));
    const Real veg_0 = rad.seb_vegetation_fraction;
    ASSERT_GT(veg_0, Real(0.0));
    ASSERT_LT(veg_0, Real(1.0));

    // Without the input: no snow-covered part, the column's own fraction, no limit.
    {
        const MultiFab off = moisture_field(rad, nullptr, &veg);
        EXPECT_EQ(off.max(SnowFraction), Real(0.0));
        EXPECT_EQ(off.min(SnowFraction), Real(0.0));
        EXPECT_EQ(value_at(off, 0, SnowFreeVegetationFraction), value_at(off, 0, VegetationFraction));
        EXPECT_EQ(value_at(off, 1, SnowFreeVegetationFraction), Real(0.0));
        EXPECT_EQ(off.min(SnowWaterRate), no_snow_limit);
        EXPECT_EQ(off.max(SnowWaterRate), no_snow_limit);
    }

    rad.seb_snow_direct_sublimation = true;
    // p_ng = 30 / (30 + 10) on vegetation and bare soil alike (DRM95 Eq. 7).
    {
        const MultiFab m = moisture_field(rad, nullptr, &veg);
        for (int ic = 0; ic < 4; ++ic) {
            EXPECT_NEAR(value_at(m, ic, SnowFraction), Real(0.75), Real(1.0e-6)) << ic;
        }
        EXPECT_NEAR(value_at(m, 0, SnowFreeVegetationFraction), veg_0, Real(1.0e-6));
        EXPECT_EQ(value_at(m, 1, SnowFreeVegetationFraction), Real(0.0));   // barren
        // The other components are those of the run without the input.
        RadChoice plain = rad;
        plain.seb_snow_direct_sublimation = false;
        const MultiFab ref = moisture_field(plain, nullptr, &veg);
        for (int comp = 0; comp < static_cast<int>(SnowFraction); ++comp) {
            for (int ic = 0; ic < 4; ++ic) {
                EXPECT_EQ(value_at(m, ic, comp), value_at(ref, ic, comp)) << comp << " " << ic;
            }
        }
        // Without a step the sublimation has no limit.
        EXPECT_EQ(m.min(SnowWaterRate), no_snow_limit);
        EXPECT_EQ(m.max(SnowWaterRate), no_snow_limit);
    }

    // A building footprint and a water column of the balance's mask hold no snow; with a
    // step the other columns carry W_n / dt = 30 / 20.
    {
        MultiFab foot(L.ba2d, L.dm, 1, 0);
        foot.setVal(Real(0.0));
        foot.setVal(Real(1.0), Box(IntVect(0, 0, 0), IntVect(0, 0, 0)), 0, 1);
        const iMultiFab balance_mask = column_field(L, {1, 1, 1, 0});
        SEBLeafColumns cols;
        cols.footprint = &foot;
        cols.land_mask = &balance_mask;
        cols.dt = Real(20.0);
        const MultiFab m = moisture_field(rad, nullptr, &veg, nullptr, cols);
        EXPECT_EQ(value_at(m, 0, SnowFraction), Real(0.0)) << "footprint";
        EXPECT_NEAR(value_at(m, 0, SnowFreeVegetationFraction), veg_0, Real(1.0e-6));
        EXPECT_EQ(value_at(m, 0, SnowWaterRate), no_snow_limit);
        EXPECT_NEAR(value_at(m, 1, SnowFraction), Real(0.75), Real(1.0e-6));
        EXPECT_NEAR(value_at(m, 1, SnowWaterRate), Real(1.5), Real(1.0e-6));
        EXPECT_NEAR(value_at(m, 2, SnowWaterRate), Real(1.5), Real(1.0e-6));
        EXPECT_EQ(value_at(m, 3, SnowFraction), Real(0.0)) << "water";
        EXPECT_EQ(value_at(m, 3, SnowWaterRate), no_snow_limit);
        // A step that is not usable: no limit.
        cols.dt = std::numeric_limits<Real>::quiet_NaN();
        EXPECT_EQ(value_at(moisture_field(rad, nullptr, &veg, nullptr, cols), 1, SnowWaterRate),
                  no_snow_limit);
    }

    // No snow: no snow-covered part, and a limit of zero over a step.
    {
        RadChoice bare = rad;
        bare.seb_snow_initial_swe_kg_m2 = Real(0.0);
        SEBLeafColumns cols;
        cols.dt = Real(20.0);
        const MultiFab m = moisture_field(bare, nullptr, &veg, nullptr, cols);
        EXPECT_EQ(m.max(SnowFraction), Real(0.0));
        EXPECT_EQ(m.max(SnowWaterRate), Real(0.0));
        EXPECT_NEAR(value_at(m, 0, SnowFreeVegetationFraction), veg_0, Real(1.0e-6));
    }

    // With the canopy masking (DRM95 Eqs. 20-22): h_n = W_n / rho_n, p_nv = h_n / (h_n + 5 z0),
    // veg = veg_0 (1 - p_nv); the snow covers (1 - veg) p_ng and the rest has the
    // vegetated fraction veg / (1 - (1 - veg) p_ng).
    {
        RadChoice mask = rad;
        mask.seb_snow_ageing_enable = true;
        mask.seb_snow_canopy_masking = true;
        mask.seb_snow_initial_swe_kg_m2 = Real(3.0);
        mask.seb_snow_initial_density_kg_m3 = Real(150.0);
        const MultiFab m = moisture_field(mask, nullptr, &veg);
        const Real z0 = value_at(m, 0, VegetationRoughness);
        ASSERT_GT(z0, Real(0.0));
        const Real h_n = Real(3.0) / Real(150.0);
        const Real p_nv = h_n / (h_n + Real(5.0) * z0);
        ASSERT_LT(p_nv, Real(1.0));
        ASSERT_GT(p_nv, Real(0.01));
        const Real veg_a = veg_0 * (Real(1.0) - p_nv);
        const Real p_ng = Real(3.0) / Real(13.0);
        const Real snow = (Real(1.0) - veg_a) * p_ng;
        EXPECT_NEAR(value_at(m, 0, SnowFraction), snow, Real(1.0e-6));
        EXPECT_NEAR(value_at(m, 0, SnowFreeVegetationFraction), veg_a / (Real(1.0) - snow), Real(1.0e-6));
        // The masked fraction differs from p_ng by far more than the tolerance.
        EXPECT_LT(value_at(m, 0, SnowFraction), p_ng - Real(0.01));
        // Barren: nothing to mask.
        EXPECT_NEAR(value_at(m, 1, SnowFraction), p_ng, Real(1.0e-6));
        EXPECT_EQ(value_at(m, 1, SnowFreeVegetationFraction), Real(0.0));
    }
}

// With Ball-Berry the field carries the leaf's parameters of each column's category, and no
// Jarvis resistance: the surface layer forms the resistance with the air's humidity.
TEST(SEBTypeMaps, BallBerryLeafTakesEachColumnsCategory)
{
    const Level L{};
    RadChoice rad = moisture_balance(domain_soil, domain_veg);
    rad.seb_stomatal_resistance = SEBStomatalResistance::BallBerry;
    const iMultiFab soil = column_field(L, {8, 8, 8, 0});
    const iMultiFab veg = column_field(L, {1, 12, 16, 0});
    const MultiFab m = moisture_field(rad, &soil, &veg);
    const Real tol = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);
    // VCMX25, MP and TMIN of NoahmpTable.TBL: needleleaf forest, cropland, and (column 3,
    // outside the table) the inputs' category.
    const NoahMPVegetationParams* v = noahmp_vegetation_params(domain_veg);
    const Real vcmax[4] = {Real(50.0), Real(80.0), Real(0.0), v->vcmax25};
    const Real slope[4] = {Real(6.0), Real(9.0), Real(0.0), v->slope};
    const Real t_min[4] = {Real(265.0), Real(273.0), Real(0.0), v->t_min};
    for (int ic = 0; ic < 4; ++ic) {
        const bool leaves = (ic != 2);  // barren (16) has none
        const Real nitrogen = Real(1.0) / Real(1.5);
        EXPECT_NEAR(value_at(m, ic, LeafCapacity),
                    vcmax[ic] * nitrogen * value_at(m, ic, SoilFactor), tol * Real(100.0)) << ic;
        EXPECT_EQ(value_at(m, ic, LeafSlope), slope[ic]) << ic;
        EXPECT_EQ(value_at(m, ic, LeafMinTemperature), t_min[ic]) << ic;
        EXPECT_EQ(value_at(m, ic, LeafAreaIndex), leaves ? lai : Real(0.0)) << ic;
        const Real sw_down = sw_net / (Real(1.0) - albedo);
        EXPECT_NEAR(value_at(m, ic, LeafLight),
                    leaves ? Real(0.55) * sw_down / amrex::max(Real(1.0), lai) : Real(0.0),
                    tol * sw_down) << ic;
        EXPECT_EQ(value_at(m, ic, CanopyResistanceWithoutVPD), no_flux_resistance) << ic;
        EXPECT_EQ(value_at(m, ic, VaporDeficitParameter), Real(0.0)) << ic;
    }
}

// With soil under the canopy the field carries each column's resistance between that soil and
// the canopy air times u*, 0 where there is no canopy, and 0 everywhere without the input.
TEST(SEBTypeMaps, SoilUnderCanopyTakesEachColumnsCategory)
{
    const Level L{};
    RadChoice rad = moisture_balance(domain_soil, domain_veg);
    const iMultiFab veg = column_field(L, {1, 10, 16, 0});
    const MultiFab off = moisture_field(rad, nullptr, &veg);
    for (int ic = 0; ic < 4; ++ic) { EXPECT_EQ(value_at(off, ic, UnderCanopyResistance), Real(0.0)) << ic; }

    rad.seb_soil_under_canopy = true;
    rad.seb_stem_area_index = Real(1.0);
    const MultiFab on = moisture_field(rad, nullptr, &veg);
    // HVT, CWPVT and Z0MVT of NoahmpTable.TBL: needleleaf forest, grassland, and (column 3,
    // outside the table) the inputs' category.
    const NoahMPVegetationParams* v = noahmp_vegetation_params(domain_veg);
    const Real height[4] = {Real(20.0), Real(1.0), Real(0.0), v->height};
    const Real absorption[4] = {Real(0.18), Real(5.0), Real(0.0), v->wind_absorption};
    const Real z0[4] = {Real(1.09), Real(0.12), Real(0.0), v->z0};
    const Real tol = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);
    for (int ic = 0; ic < 4; ++ic) {
        const Real expected = (ic == 2) ? Real(0.0)
            : erf_canopy_air::under_canopy_resistance_times_ustar(
                  height[ic], absorption[ic], lai + Real(1.0), z0[ic], Real(0.002), KAPPA);
        EXPECT_NEAR(value_at(on, ic, UnderCanopyResistance), expected, tol * expected) << ic;
        // Nothing else changes.
        for (int comp = 0; comp < NumComponents; ++comp) {
            if (comp == UnderCanopyResistance) { continue; }
            EXPECT_EQ(value_at(on, ic, comp), value_at(off, ic, comp)) << ic << " component " << comp;
        }
    }
}

// One map without the other: the other kind keeps the inputs' category.
TEST(SEBTypeMaps, OneMapAloneKeepsTheOtherKindsCategory)
{
    const Level L{};
    const RadChoice rad = moisture_balance(domain_soil, domain_veg);
    const iMultiFab soil = column_field(L, {8, 1, 12, 3});
    const MultiFab ms = moisture_field(rad, &soil, nullptr);
    expect_column(ms, 0, one_category(8, domain_veg), "soil map: column 0");
    expect_column(ms, 1, one_category(1, domain_veg), "soil map: column 1");
    expect_column(ms, 2, one_category(12, domain_veg), "soil map: column 2");

    // Urban (13) has no leaf area: it is bare, like barren (16).
    const iMultiFab veg = column_field(L, {10, 2, 16, 13});
    const MultiFab mv = moisture_field(rad, nullptr, &veg);
    expect_column(mv, 0, one_category(domain_soil, 10), "vegetation map: column 0");
    expect_column(mv, 1, one_category(domain_soil, 2), "vegetation map: column 1");
    expect_column(mv, 2, one_category(domain_soil, 0), "vegetation map: barren column");
    expect_column(mv, 3, one_category(domain_soil, 0), "vegetation map: urban column");
}

// Without the maps, and with maps holding the inputs' categories in every column, the
// field is that of the one category, bit for bit.
TEST(SEBTypeMaps, MapsOfTheInputsCategoriesAreBitIdentical)
{
    const Level L{};
    const RadChoice rad = moisture_balance(domain_soil, domain_veg);
    const MultiFab none = moisture_field(rad, nullptr, nullptr);
    const iMultiFab soil = column_field(L, {domain_soil, domain_soil, domain_soil, domain_soil});
    const iMultiFab veg = column_field(L, {domain_veg, domain_veg, domain_veg, domain_veg});
    const MultiFab same = moisture_field(rad, &soil, &veg);
    for (int comp = 0; comp < NumComponents; ++comp) {
        for (int ic = 0; ic < 4; ++ic) {
            EXPECT_EQ(value_at(same, ic, comp), value_at(none, ic, comp)) << "component " << comp;
        }
    }
    expect_column(none, 0, one_category(domain_soil, domain_veg), "no maps");
}

// A map of a kind without the inputs' category of that kind is not used: a vegetation
// map over bare land (seb_vegetation_type = 0). RadChoice::init_params stops such a run;
// the kernel does not depend on it.
TEST(SEBTypeMaps, AVegetationMapOverBareLandIsNotUsed)
{
    const Level L{};
    const RadChoice rad = moisture_balance(domain_soil, 0);
    const iMultiFab veg = column_field(L, {10, 2, 5, 13});
    const MultiFab m = moisture_field(rad, nullptr, &veg);
    for (int ic = 0; ic < 4; ++ic) {
        expect_column(m, ic, one_category(domain_soil, 0), "bare land");
    }
}

// With the land mask the maps apply on land only (mask >= 1, building columns included): a
// water column (0) keeps the inputs' categories, whatever the file holds there. Without the
// mask, column 1 of EachColumnTakesItsOwnCategories takes the file's water land use.
TEST(SEBTypeMaps, AWaterColumnKeepsTheInputsCategories)
{
    const Level L{};
    const RadChoice rad = moisture_balance(domain_soil, domain_veg);
    const iMultiFab soil = column_field(L, {8, 8, 1, 3});
    const iMultiFab veg = column_field(L, {10, 17, 16, 2});
    const iMultiFab mask = column_field(L, {1, 0, 2, 1});
    const MultiFab m = moisture_field(rad, &soil, &veg, &mask);
    expect_column(m, 0, one_category(8, 10), "land column");
    expect_column(m, 1, one_category(domain_soil, domain_veg), "water column");
    expect_column(m, 2, one_category(1, 0), "building column: sand, barren");
    expect_column(m, 3, one_category(3, 2), "land column 3");
    const MultiFab no_mask = moisture_field(rad, &soil, &veg);
    expect_column(no_mask, 1, one_category(8, 0), "water column without the mask");
}

TEST(SEBTypeMaps, AMapOnOtherGridsStopsTheRun)
{
    const ScopedThrowOnAbort throw_on_abort;
    const RadChoice rad = moisture_balance(domain_soil, domain_veg);
    const BoxArray other(Box(IntVect(0, 0, 0), IntVect(7, 0, 0)));
    iMultiFab wide(other, DistributionMapping(other), 1, 0);
    wide.setVal(8);
    EXPECT_THROW((void)moisture_field(rad, &wide, nullptr), amrex::RuntimeError);
    EXPECT_THROW((void)moisture_field(rad, nullptr, &wide), amrex::RuntimeError);
    const Level L{};
    const iMultiFab soil = column_field(L, {8, 8, 8, 8});
    EXPECT_THROW((void)moisture_field(rad, &soil, nullptr, &wide), amrex::RuntimeError);
}

// The start-up counts: land columns only, categories outside the tables in entry 0.
TEST(SEBTypeMaps, CountsTakeTheLandColumns)
{
    const Level L{};
    const iMultiFab soil = column_field(L, {8, 14, 8, 25});
    const iMultiFab veg = column_field(L, {10, 17, 0, 16});
    // Column 1 is water (0), column 2 a building column (2); a ghost column of value 1
    // must not count.
    const iMultiFab mask = column_field(L, {1, 0, 2, 1});
    const SEBTypeCounts c = seb_type_counts(&soil, &veg, mask);
    Long total_soil = 0, total_veg = 0;
    for (Long n : c.soil) { total_soil += n; }
    for (Long n : c.veg) { total_veg += n; }
    EXPECT_EQ(total_soil, 3);
    EXPECT_EQ(total_veg, 3);
    EXPECT_EQ(c.soil[8], 2);
    EXPECT_EQ(c.soil[14], 0);
    EXPECT_EQ(c.soil[0], 1);    // 25 is outside the table
    EXPECT_EQ(c.veg[10], 1);
    EXPECT_EQ(c.veg[0], 1);     // 0 is outside the table
    EXPECT_EQ(c.veg[16], 1);

    const SEBTypeCounts only_soil = seb_type_counts(&soil, nullptr, mask);
    EXPECT_EQ(only_soil.soil[8], 2);
    for (Long n : only_soil.veg) { EXPECT_EQ(n, 0); }
}

// Land columns of a usable category whose water exceeds that category's porosity.
TEST(SEBTypeMaps, AbovePorosityCountsUsableLandColumns)
{
    const Level L{};
    // Sand (1) has MAXSMC 0.339, silty clay loam (8) 0.464.
    const iMultiFab soil = column_field(L, {1, 8, 14, 1});
    const iMultiFab mask = column_field(L, {1, 1, 1, 0});
    MultiFab q(L.ba2d, L.dm, 1, 0);
    q.setVal(Real(0.40));
    const SEBAbovePorosity a = seb_above_porosity(q, soil, &mask);
    // Column 0 only: column 1 is below its porosity, column 2 is water soil, column 3 is
    // a water column.
    EXPECT_EQ(a.n_columns, 1);
    EXPECT_NEAR(a.max_excess, Real(0.40) - noahmp_soil_params(1)->smc_max, Real(1.0e-6));

    const SEBAbovePorosity no_mask = seb_above_porosity(q, soil, nullptr);
    EXPECT_EQ(no_mask.n_columns, 2);

    q.setVal(Real(0.20));
    EXPECT_EQ(seb_above_porosity(q, soil, &mask).n_columns, 0);
}

// The land roughness of each land-use category with erf.most.roughness_type_land =
// vegetation_table. Z0MVT is transcribed here from NoahmpTable.TBL (modified IGBP MODIS),
// independently of ERF_NoahMPVegetationTable.H; Z0SOIL is 0.002 m.
TEST(SEBTypeMaps, ColumnRoughnessPinsEveryCategory)
{
    constexpr std::array<double, 21> z0mvt{0.0,
        1.09, 1.10, 0.85, 0.80, 0.80, 0.20, 0.06, 0.60, 0.50, 0.12,
        0.30, 0.15, 1.00, 0.14, 0.00, 0.00, 0.00, 0.30, 0.20, 0.03};
    const double z0soil = 0.002;
    const double fv = 0.75;
    EXPECT_EQ(noahmp_soil_roughness, Real(z0soil));
    const SEBTypeTables t = make_seb_type_tables();
    const Real tol = sizeof(Real) == 8 ? Real(1.0e-15) : Real(1.0e-6);
    for (int c = 1; c < SEBTypeTables::n_veg; ++c) {
        EXPECT_EQ(t.veg[c].z0, Real(z0mvt[c])) << c;
        double want = 0;
        if (c == 13 || c == 20) {            // no vegetation, Z0MVT > 0: the full Z0MVT
            want = z0mvt[c];
        } else if (c == 15 || c == 16 || c == 17) {  // no vegetation, Z0MVT = 0: Z0SOIL
            want = z0soil;
        } else {                             // vegetated: the blend of the one value
            want = fv * z0mvt[c] + (1.0 - fv) * z0soil;
        }
        EXPECT_NEAR(seb_column_roughness(t.veg[c], Real(fv), noahmp_soil_roughness), Real(want),
                    tol * Real(want)) << c;
    }
    // Grasslands (10) at the deck's fraction: 0.75 * 0.12 + 0.25 * 0.002 = 0.0905 m, the
    // one domain roughness of WRFInput_SEBTypeMaps.
    EXPECT_NEAR(seb_column_roughness(t.veg[10], Real(0.75), noahmp_soil_roughness), Real(0.0905),
                tol * Real(0.0905));
    // The fraction's ends: bare soil and the full vegetation roughness.
    EXPECT_EQ(seb_column_roughness(t.veg[1], Real(0.0), noahmp_soil_roughness), noahmp_soil_roughness);
    EXPECT_EQ(seb_column_roughness(t.veg[1], Real(1.0), noahmp_soil_roughness), t.veg[1].z0);
    // The categories without vegetation do not take the fraction.
    EXPECT_EQ(seb_column_roughness(t.veg[13], Real(0.0), noahmp_soil_roughness), t.veg[13].z0);
    // An invalid category gives 0, which ERF::init_seb_type_maps refuses first.
    EXPECT_EQ(seb_column_roughness(t.veg_of(0), Real(fv), noahmp_soil_roughness), Real(0.0));
    EXPECT_EQ(seb_column_roughness(t.veg_of(21), Real(fv), noahmp_soil_roughness), Real(0.0));
}

// The roughness map: a land column takes its category's roughness and a water column holds
// -1, which SurfaceLayer::set_land_roughness leaves at the sea roughness.
TEST(SEBTypeMaps, RoughnessMapHoldsLandColumnsAndMarksWater)
{
    const Level L{};
    // Grasslands, urban, barren on land; grasslands in a water column.
    const iMultiFab veg = column_field(L, {10, 13, 16, 10});
    const iMultiFab mask = column_field(L, {1, 2, 1, 0});
    const MultiFab z0 = seb_roughness_map(veg, mask, Real(0.75));
    EXPECT_EQ(z0.nComp(), 1);
    EXPECT_EQ(z0.boxArray(), veg.boxArray());
    const Real tol = sizeof(Real) == 8 ? Real(1.0e-15) : Real(1.0e-6);
    EXPECT_NEAR(value_at(z0, 0), Real(0.0905), tol * Real(0.0905));
    EXPECT_EQ(value_at(z0, 1), noahmp_vegetation_params(13)->z0);   // a building column (mask 2) is land
    EXPECT_EQ(value_at(z0, 2), noahmp_soil_roughness);
    EXPECT_EQ(value_at(z0, 3), Real(-1.0));
}

TEST(SEBTypeMaps, LeafAreaIndexOfARemadeLevelIsAtTheRegridDate)
{
    // erf.radiation.seb_leaf_area_index_follows_date on grassland: a level made again by a
    // regrid takes the date of the level below it (the time of the regrid), not the value
    // it held when it was removed; level 0 keeps its own date; before any date is set, the
    // start-date value of the inputs.
    RadChoice rad = moisture_balance(6, 10);
    rad.seb_leaf_area_index_follows_date = true;
    rad.seb_soil_under_canopy = true;
    rad.seb_stem_area_index = Real(0.9);
    const Level L{};
    const std::string fmt = "%Y-%m-%d %H:%M:%S";
    const double day10 = static_cast<double>(getEpochTime("2026-01-11 00:00:00", fmt));
    const double day100 = static_cast<double>(getEpochTime("2026-04-11 00:00:00", fmt));
    const NoahMPVegetationParams* grass = noahmp_vegetation_params(10);
    ASSERT_NE(grass, nullptr);
    Real lai10 = 0, lai100 = 0;
    std::string date;
    ASSERT_TRUE(noahmp_leaf_area_index_at(*grass, day10, rad.rad_cons_lat < 0.0, lai10, date));
    ASSERT_TRUE(noahmp_leaf_area_index_at(*grass, day100, rad.rad_cons_lat < 0.0, lai100, date));
    ASSERT_NE(lai10, lai100);
    ASSERT_NE(lai10, rad.seb_leaf_area_index);

    TwoStreamWithLand r;
    r.resize(2, rad);
    r.define_level(0, rad, Real(0.2857), L.ba2d, L.dm, L.ba, L.domain);
    r.define_level(1, rad, Real(0.2857), L.ba2d, L.dm, L.ba, L.domain);
    EXPECT_EQ(r.land.leaf_area_index(1), rad.seb_leaf_area_index);
    r.land.set_model_time(0, day10);
    r.land.set_model_time(1, day10);
    EXPECT_EQ(r.land.leaf_area_index(1), lai10);
    // Level 1 is removed at day 10 and made again at day 100.
    r.land.set_model_time(0, day100);
    r.define_level(1, rad, Real(0.2857), L.ba2d, L.dm, L.ba, L.domain);
    EXPECT_EQ(r.land.leaf_area_index(1), lai100);
    // The stem area index goes with it.
    Real sai100 = 0;
    ASSERT_TRUE(noahmp_stem_area_index_at(*grass, day100, rad.rad_cons_lat < 0.0, sai100, date));
    ASSERT_NE(sai100, rad.seb_stem_area_index);
    EXPECT_EQ(r.land.stem_area_index(1), sai100);
    // Both reach the field the surface layer reads.
    const MultiFab* m = r.land.seb_surface_moisture(1, SEBTypeMaps{});
    ASSERT_NE(m, nullptr);
    const Real expected = erf_canopy_air::under_canopy_resistance_times_ustar(
        grass->height, grass->wind_absorption, lai100 + sai100, grass->z0, noahmp_soil_roughness, KAPPA);
    EXPECT_NEAR(m->max(UnderCanopyResistance), expected, Real(1.0e-5) * expected);
    r.define_level(0, rad, Real(0.2857), L.ba2d, L.dm, L.ba, L.domain);
    EXPECT_EQ(r.land.leaf_area_index(0), lai100);
}

TEST(SEBTypeMaps, C1TermsAreFormedAgainWhenALevelIsMadeAgain)
{
    // erf.radiation.seb_moisture_c1_from_soil with the soil map: the C1 terms are formed at
    // the first step after define_level and then kept. A level made again (a regrid, here
    // on the same grids) with other soil categories takes C1 of the new categories: loam
    // (6) before, clay (12) after.
    RadChoice rad;
    rad.enabled = true;
    rad.seb_enable = true;
    rad.seb_use_radiation_fluxes = true;
    rad.seb_prognostic_enable = true;
    rad.seb_turbulent_flux_source = SEBTurbulentFluxSource::Defaults;
    rad.seb_q_sfc_default = Real(0.25);
    rad.seb_soil_type = 6;
    rad.seb_soil_type_from_file = true;
    rad.seb_moisture_c1_from_soil = true;
    const Level L{};
    iMultiFab soil(L.ba2d, L.dm, 1, 0);
    soil.setVal(6);
    ForceRestoreLand land;
    land.resize(1, rad);
    land.set_type_maps_source([&soil] (int) { return SEBTypeMaps{&soil, nullptr, nullptr}; });
    auto c1_of = [] (int cat, Real q) {
        const NoahMPSoilParams* s = noahmp_soil_params(cat);
        return seb_surface_moisture_c1(q, s->smc_max, s->smc_wilt, s->bb, seb_np89_c1_sat(cat),
                                       Real(0.1));
    };
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);
    MultiFab c1(L.ba2d, L.dm, 1, 0);
    for (int cat : {6, 12}) {
        soil.setVal(cat);
        land.define_level(0, rad, L.ba2d, L.dm);
        land.step(0, 1, Real(60.0), false, nullptr, nullptr);
        ASSERT_TRUE(land.fill_moisture_c1(0, c1, 0));
        const Real q = land.seb_q_sfc(0)->min(0);
        ASSERT_EQ(q, land.seb_q_sfc(0)->max(0));
        EXPECT_NEAR(c1.min(0), c1_of(cat, q), rel * c1_of(cat, q)) << "category " << cat;
        EXPECT_NEAR(c1.max(0), c1_of(cat, q), rel * c1_of(cat, q)) << "category " << cat;
    }
    // The two soils give C1 far apart at this water content, so the check above tells them apart.
    EXPECT_GT(c1_of(12, Real(0.25)), Real(2.0) * c1_of(6, Real(0.25)));
}
