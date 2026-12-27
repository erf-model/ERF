#include <cmath>
#include <limits>
#include <utility>

#include <AMReX_Geometry.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>

#include <gtest/gtest.h>

#include <ERF_EOS.H>
#include <ERF_ForceRestoreRRTMGP.H>
#include <ERF_ForceRestoreSnow.H>
#include <ERF_IndexDefines.H>
#include <ERF_OrbCosZenith.H>
#include <ERF_SEBSurfaceAlbedo.H>
#include <ERF_SurfaceMoisture.H>
#include <ERF_TwoStreamColumn.H>

#include "ERF_TwoStreamWithLand.H"

// The albedo of the force-restore ground as a function of the soil water
// (erf.radiation.seb_albedo_saturated: Noah-MP, NCAR/TN-575+STR, Eqs. 3.6.53-3.6.54) and, for
// the direct beam, of the sun (erf.radiation.seb_albedo_sun_angle: Yang et al. 2008, Eq. 14).

namespace {

using namespace amrex;

constexpr bool dbl = sizeof(Real) == 8;
constexpr Real tol = dbl ? Real(1.0e-12) : Real(1.0e-5);

// The value of component comp of the 2D field mf in column (i, j), on every rank. For a field
// on z faces, that of the lowest face.
Real column (const MultiFab& mf, int i, int j, int comp = 0)
{
    const Box cell(IntVect(i, j, 0), IntVect(i, j, 0), mf.ixType());
    ReduceOps<ReduceOpSum> op;
    ReduceData<Real> data(op);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box b = mfi.validbox() & cell;
        if (!b.ok()) { continue; }
        const auto a = mf.const_array(mfi);
        op.eval(b, data, [=] AMREX_GPU_DEVICE (int ii, int jj, int kk) -> GpuTuple<Real> {
            return {a(ii, jj, kk, comp)};
        });
    }
    Real v = amrex::get<0>(data.value());
    ParallelDescriptor::ReduceRealSum(v);
    return v;
}

// mf(i, j) = a + b i + c j in component comp.
void set_linear (MultiFab& mf, int comp, Real a, Real b, Real c)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto f = mf.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            f(i, j, k, comp) = a + b * Real(i) + c * Real(j);
        });
    }
    Gpu::streamSynchronize();
}

// 1 on the row j = row of a mask, other elsewhere.
void set_mask_row (iMultiFab& mask, int row, int in_row, int other)
{
    for (MFIter mfi(mask); mfi.isValid(); ++mfi) {
        const auto m = mask.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            m(i, j, k) = (j == row) ? in_row : other;
        });
    }
    Gpu::streamSynchronize();
}

// Two boxes of 4 x 4 columns and four layers.
struct Level
{
    Box domain{IntVect(0, 0, 0), IntVect(3, 3, 3)};
    BoxArray ba, ba2d;
    DistributionMapping dm;
    Geometry geom;
    Level ()
    {
        BoxList boxes;
        boxes.push_back(Box(IntVect(0, 0, 0), IntVect(1, 3, 3)));
        boxes.push_back(Box(IntVect(2, 0, 0), IntVect(3, 3, 3)));
        BoxList flat = boxes;
        for (auto& b : flat) { b.setRange(2, 0); }
        ba = BoxArray(std::move(boxes));
        ba2d = BoxArray(std::move(flat));
        dm = DistributionMapping(ba);
        const RealBox real_box({0.0, 0.0, 0.0}, {400.0, 400.0, 400.0});
        const int is_periodic[3] = {1, 1, 0};
        geom.define(domain, &real_box, 0, is_periodic);
    }
};

// The two-stream model with scattering (so that diffuse light reaches the ground) over a wet
// soil, sun of cosine 0.4.
RadChoice sweep_choice ()
{
    RadChoice rad;
    rad.enabled = true;
    rad.sw_enabled = true;
    rad.lw_enabled = true;
    rad.tau_per_layer = Real(0.1);
    rad.single_scattering_albedo = Real(0.9);
    rad.fixed_solar_zenith_angle = Real(0.4);
    rad.fixed_total_solar_irradiance = Real(1360.0);
    rad.rad_t_sfc = Real(300.0);
    rad.surface_albedo_sw = Real(0.25);
    rad.surface_emissivity_lw = Real(1.0);
    rad.seb_enable = true;
    rad.seb_use_radiation_fluxes = true;
    rad.seb_prognostic_enable = true;
    rad.seb_hfx_default = Real(0.0);
    rad.seb_lh_default = Real(0.0);
    rad.seb_t_deep_default = Real(300.0);
    rad.seb_q_sfc_default = Real(0.20);
    rad.seb_q_deep_default = Real(0.35);
    rad.seb_moisture_restore_timescale_s = Real(200.0);
    rad.seb_surface_heat_capacity = Real(1.0e5);
    rad.seb_turbulent_flux_source = SEBTurbulentFluxSource::Defaults;
    rad.seb_albedo_saturated = Real(0.15);
    rad.seb_albedo_sun_angle = true;
    return rad;
}

struct Sweep
{
    Level L;
    RadChoice rad;
    TwoStreamWithLand model;
    LandSurface lsm;
    MultiFab state, qheating, fluxes;
    explicit Sweep (const RadChoice& rc) : rad(rc)
    {
        model.resize(1, rad);
        model.define_level(0, rad, RdoCp, L.ba2d, L.dm, L.ba, L.domain);
        lsm.ReSize(1);
        lsm.SetModel<NullSurf>();
        state.define(L.ba, L.dm, RhoQ2_comp + 1, 0);
        state.setVal(Real(0.0));
        state.setVal(Real(1.0), Rho_comp, 1);
        state.setVal(getThgivenRandT(Real(1.0), Real(290.0), RdoCp), RhoTheta_comp, 1);
        qheating.define(L.ba, L.dm, 2, 0);
        fluxes.define(convert(L.ba, IntVect(0, 0, 1)), L.dm, 4, 0);
    }
    void advance (const char* where, const Vector<const MultiFab*>& inputs = {},
                  const MultiFab* lat = nullptr, const MultiFab* lon = nullptr,
                  double epoch = 0.0, bool datetime = false)
    {
        model.rad.advance(0, 1, Real(0.0), Real(20.0), where, state, nullptr, L.geom, lsm,
                          inputs, false, &qheating, &fluxes, nullptr, nullptr, nullptr,
                          lat, lon, epoch, datetime);
    }
};

} // namespace

// Motivation: pin the published formula, its floor and its cap.
TEST(SEBSurfaceAlbedo, SoilWaterIsNoahMPs)
{
    // Dry 0.25, saturated 0.12: 0.11 above it when dry, linear, saturated from 0.275 on.
    EXPECT_NEAR(seb_soil_albedo(Real(0.25), Real(0.12), Real(0.0)), Real(0.23), tol);
    EXPECT_NEAR(seb_soil_albedo(Real(0.25), Real(0.12), Real(0.10)), Real(0.19), tol);
    EXPECT_NEAR(seb_soil_albedo(Real(0.25), Real(0.12), Real(0.275)), Real(0.12), tol);
    EXPECT_NEAR(seb_soil_albedo(Real(0.25), Real(0.12), Real(0.45)), Real(0.12), tol);
    // The dry albedo caps it.
    EXPECT_NEAR(seb_soil_albedo(Real(0.25), Real(0.18), Real(0.0)), Real(0.25), tol);
    // Noah-MP's visible band of soil colour 4 (0.09, 0.18) at 0.1: 0.09 + 0.07.
    EXPECT_NEAR(seb_soil_albedo(Real(0.18), Real(0.09), Real(0.1)), Real(0.16), tol);
}

// Motivation: pin the published coefficients, and that nothing above 1 or below the horizon
// is ever returned.
TEST(SEBSurfaceAlbedo, SunAngleIsYangEq14)
{
    EXPECT_NEAR(seb_direct_albedo(Real(0.2), Real(1.0)), Real(0.17258064516129032), tol);
    EXPECT_NEAR(seb_direct_albedo(Real(0.2), Real(0.5)), Real(0.24597701149425288), tol);
    EXPECT_NEAR(seb_direct_albedo(Real(0.2), Real(0.1)), Real(0.37282229965156795), tol);
    // The two albedos agree where 1.14 = 1.48 mu.
    EXPECT_NEAR(seb_direct_albedo(Real(0.2), Real(1.14 / 1.48)), Real(0.2), tol);
    EXPECT_EQ(seb_direct_albedo(Real(0.2), Real(0.0)), Real(0.2));
    EXPECT_EQ(seb_direct_albedo(Real(0.2), Real(-0.3)), Real(0.2));
    EXPECT_EQ(seb_direct_albedo(Real(0.2), std::numeric_limits<Real>::quiet_NaN()), Real(0.2));
    EXPECT_EQ(seb_direct_albedo(Real(0.6), Real(0.01)), Real(1.0));
    EXPECT_LE(seb_direct_albedo(Real(1.0 / 2.14), Real(1.0e-6)), Real(1.0));
}

// Motivation: with one albedo the shortwave down is read back from the net, as before; the
// diffuse light beside walls is the sweep's plus what the walls' term stands for.
TEST(SEBSurfaceAlbedo, ShortwaveDown)
{
    EXPECT_EQ(seb_shortwave_down(Real(210.0), Real(0.3)), Real(210.0) / (Real(1.0) - Real(0.3)));
    EXPECT_EQ(seb_shortwave_down(Real(210.0), Real(1.0)), Real(0.0));
    // 80 W/m2 from the sky, 0.4 of it behind walls that send 10 W/m2: 58 W/m2.
    const Real d_sw = Real(0.75) * (Real(10.0) - Real(0.4) * Real(80.0));
    EXPECT_NEAR(seb_diffuse_down_with_walls(Real(80.0), d_sw, Real(0.75)), Real(58.0), Real(100.0) * tol);
    EXPECT_EQ(seb_diffuse_down_with_walls(Real(80.0), Real(0.0), Real(0.0)), Real(80.0));
    EXPECT_EQ(seb_diffuse_down_with_walls(Real(1.0), Real(-3.0), Real(0.5)), Real(0.0));
}

// Motivation: each column's own water, ice and vegetation, and the columns that are not soil.
TEST(SEBSurfaceAlbedo, FieldsPerColumn)
{
    const Level L;
    MultiFab alb(L.ba2d, L.dm, 1, 0), q(L.ba2d, L.dm, 1, 0), ice(L.ba2d, L.dm, 2, 0);
    MultiFab veg(L.ba2d, L.dm, 3, 0), foot(L.ba2d, L.dm, 1, 0), mu(L.ba2d, L.dm, 1, 0);
    MultiFab dir(L.ba2d, L.dm, 1, 0);
    iMultiFab mask(L.ba2d, L.dm, 1, 0);
    alb.setVal(Real(0.25));
    set_linear(q, 0, Real(0.05), Real(0.05), Real(0.0));    // 0.05, 0.10, 0.15, 0.20 along i
    ice.setVal(Real(9.0));
    ice.setVal(Real(0.02), 1, 1);
    veg.setVal(Real(-5.0));
    set_linear(veg, 2, Real(0.0), Real(0.0), Real(0.25));   // 0, 0.25, 0.5, 0.75 along j
    foot.setVal(Real(0.0));
    set_mask_row(mask, 3, 0, 1);                             // j = 3 is water
    seb_apply_soil_wetness(alb, Real(0.12), q, &ice, 1, &veg, 2, &foot, &mask);
    // i = 1: theta = 0.12, bare 0.12 + 0.11 - 0.048 = 0.182.
    EXPECT_NEAR(column(alb, 1, 0), Real(0.182), tol);
    EXPECT_NEAR(column(alb, 1, 1), Real(0.25 * 0.25 + 0.75 * 0.182), tol);
    EXPECT_NEAR(column(alb, 1, 2), Real(0.5 * 0.25 + 0.5 * 0.182), tol);
    EXPECT_NEAR(column(alb, 3, 0), Real(0.142), tol);        // the second box
    EXPECT_EQ(column(alb, 1, 3), Real(0.25));                // water

    set_linear(mu, 0, Real(-0.1), Real(0.5), Real(0.0));     // -0.1, 0.4, 0.9, 1.4
    seb_fill_direct_albedo(dir, alb, mu, &foot, &mask);
    EXPECT_NEAR(column(dir, 0, 0), column(alb, 0, 0), tol);  // sun below the horizon
    EXPECT_NEAR(column(dir, 1, 0), Real(0.182 * 2.14 / (1.0 + 1.48 * 0.4)), tol);
    EXPECT_EQ(column(dir, 1, 3), Real(0.25));

    // A footprint keeps its albedo in both.
    foot.setVal(Real(1.0));
    alb.setVal(Real(0.25));
    seb_apply_soil_wetness(alb, Real(0.12), q, nullptr, 0, nullptr, 0, &foot, nullptr);
    seb_fill_direct_albedo(dir, alb, mu, &foot, nullptr);
    EXPECT_EQ(alb.max(0), Real(0.25));
    EXPECT_EQ(dir.min(0), Real(0.25));
    EXPECT_EQ(dir.max(0), Real(0.25));
    // Without ice or vegetation given: liquid water, bare soil.
    seb_apply_soil_wetness(alb, Real(0.12), q, nullptr, 0, nullptr, 0, nullptr, nullptr);
    EXPECT_NEAR(column(alb, 1, 0), Real(0.19), tol);
}

// Motivation: the sweep, the ground's net shortwave and the fields must take the same two
// albedos, the beam's for the beam and the other for the diffuse light, and the call after the
// dycore must not change them.
TEST(SEBSurfaceAlbedo, SweepAndBalanceTakeBothAlbedos)
{
    Sweep s(sweep_choice());
    s.advance("pre_dycore");
    // 0.15 + 0.11 - 0.4 * 0.20 = 0.18; times 2.14 / (1 + 1.48 * 0.4).
    const Real a_dif = Real(0.18);
    const Real a_dir = Real(0.18 * 2.14 / 1.592);
    EXPECT_NEAR(s.model.land.seb_albedo(0)->min(0), a_dif, tol);
    EXPECT_NEAR(s.model.land.seb_albedo(0)->max(0), a_dif, tol);
    EXPECT_NEAR(s.model.land.direct_albedo_field(0)->min(0), a_dir, tol);
    EXPECT_NEAR(s.model.land.direct_albedo_field(0)->max(0), a_dir, tol);
    const MultiFab* down = s.model.land.surface_downwelling(0);
    ASSERT_NE(down, nullptr);
    const Real beam = column(*down, 2, 1, ForceRestoreLand::SFC_DOWN_BEAM);
    const Real sky = column(*down, 2, 1, ForceRestoreLand::SFC_DOWN_DIFFUSE);
    EXPECT_GT(beam, Real(50.0));
    EXPECT_GT(sky, Real(20.0));
    const Real wtol = Real(1.0e4) * tol;
    const Real net = (Real(1.0) - a_dir) * beam + (Real(1.0) - a_dif) * sky;
    EXPECT_NEAR(column(*s.model.land.sw_net_field(0), 2, 1), net, wtol);
    EXPECT_NEAR(column(s.fluxes, 2, 1, 0), a_dir * beam + a_dif * sky, wtol);

    s.advance("post_dycore");
    EXPECT_NEAR(s.model.land.seb_albedo(0)->min(0), a_dif, tol);
    EXPECT_NEAR(s.model.land.direct_albedo_field(0)->min(0), a_dir, tol);
    EXPECT_NEAR(column(*s.model.land.seb_sw_net(0), 2, 1), net, wtol);

    // The step brought the soil water toward 0.35: the next sweep sees a darker ground.
    const Real q1 = s.model.land.seb_q_sfc(0)->min(0);
    EXPECT_GT(q1, Real(0.21));
    s.advance("pre_dycore");
    EXPECT_NEAR(s.model.land.seb_albedo(0)->min(0), Real(0.26) - Real(0.4) * q1, tol);
}

// Motivation: each input alone. Without the sun the ground keeps no second albedo, and without
// the water it keeps the input's.
TEST(SEBSurfaceAlbedo, EachInputAlone)
{
    RadChoice wet = sweep_choice();
    wet.seb_albedo_sun_angle = false;
    Sweep a(wet);
    a.advance("pre_dycore");
    EXPECT_EQ(a.model.land.direct_albedo_field(0), nullptr);
    EXPECT_EQ(a.model.land.cos_zenith_field(0), nullptr);
    EXPECT_NEAR(a.model.land.seb_albedo(0)->min(0), Real(0.18), tol);

    RadChoice sun = sweep_choice();
    sun.seb_albedo_saturated = Real(-1.0);
    Sweep b(sun);
    b.advance("pre_dycore");
    EXPECT_EQ(b.model.land.seb_albedo(0)->min(0), Real(0.25));
    EXPECT_NEAR(b.model.land.direct_albedo_field(0)->min(0), Real(0.25 * 2.14 / 1.592), tol);
}

// Motivation: the snow lies on the ground whatever the sun: its one albedo blends onto both.
TEST(SEBSurfaceAlbedo, SnowBlendsOntoBoth)
{
    RadChoice rad = sweep_choice();
    rad.seb_snow_enable = true;
    rad.seb_snow_initial_swe_kg_m2 = Real(5.0);
    Sweep s(rad);
    s.advance("pre_dycore");
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(s.rad);
    const Real a_dif = force_restore_snow_albedo(Real(0.18), Real(5.0), prm);
    const Real a_dir = force_restore_snow_albedo(Real(0.18 * 2.14 / 1.592), Real(5.0), prm);
    EXPECT_GT(a_dif, Real(0.3));
    EXPECT_NEAR(s.model.land.seb_albedo(0)->min(0), a_dif, tol);
    EXPECT_NEAR(s.model.land.direct_albedo_field(0)->min(0), a_dir, tol);
}

// Motivation: under a canopy that masks the snow (DRM95 Eq. 22) the wet ground and the dry
// canopy keep weights of their own; one blended albedo for both would be off by up to 0.075.
TEST(SEBSurfaceAlbedo, MaskedSnowKeepsGroundAndCanopyApart)
{
    ForceRestoreSnowParams prm;
    prm.w_crn = Real(10.0);
    // p_ng = 0.2, half of the ground under canopy: 0.5 0.8 0.15 + 0.5 0.2 0.7 + 0.5 0.25.
    EXPECT_NEAR(force_restore_snow_albedo_masked(Real(0.15), Real(0.25), Real(2.5), Real(0.7), Real(0.5), prm),
                Real(0.255), tol);
    // The canopy buried: the ground's albedo and the snow's only.
    EXPECT_NEAR(force_restore_snow_albedo_masked(Real(0.15), Real(0.25), Real(2.5), Real(0.7), Real(0.0), prm),
                Real(0.26), tol);
    EXPECT_EQ(force_restore_snow_albedo_masked(Real(0.2), Real(0.2), Real(2.5), Real(0.7), Real(0.5), prm),
              force_restore_snow_albedo_masked(Real(0.2), Real(2.5), Real(0.7), Real(0.5), prm));
}

// Motivation: the same through the ground: both of its albedos, with the vegetated fraction and
// the snow of the column.
TEST(SEBSurfaceAlbedo, MaskedSnowThroughTheGround)
{
    RadChoice rad = sweep_choice();
    rad.seb_surface_layer_uses_skin = true;
    rad.seb_surface_layer_uses_moisture = true;
    rad.seb_deep_prognostic_enable = true;
    rad.seb_soil_type = 6;
    rad.seb_vegetation_type = 10;
    rad.seb_vegetation_fraction = Real(0.6);
    rad.seb_snow_enable = true;
    rad.seb_snow_ageing_enable = true;
    rad.seb_snow_canopy_masking = true;
    rad.seb_snow_initial_swe_kg_m2 = Real(5.0);
    Sweep s(rad);
    const MultiFab* moist = s.model.land.seb_surface_moisture(0, SEBTypeMaps{});
    ASSERT_NE(moist, nullptr);
    s.advance("pre_dycore");
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(s.rad);
    ASSERT_TRUE(prm.canopy_masking);
    const Real f = column(*moist, 1, 1, erf_surface_moisture::VegetationFraction);
    const Real z0 = column(*moist, 1, 1, erf_surface_moisture::VegetationRoughness);
    EXPECT_NEAR(f, Real(0.6), tol);
    const MultiFab* age = s.model.land.snow_age(0);
    ASSERT_NE(age, nullptr);
    const Real rho_n = column(*age, 1, 1, ForceRestoreSnow::Density);
    const Real alb_n = column(*age, 1, 1, ForceRestoreSnow::Albedo);
    const Real v = force_restore_snow_vegetation(f, Real(5.0), rho_n, z0, prm);
    EXPECT_LT(v, Real(0.95) * f);    // the snow hides part of the canopy
    const Real r = Real(2.14 / 1.592);
    const Real want = force_restore_snow_albedo_masked(Real(0.18), Real(0.25), Real(5.0), alb_n, v, prm);
    const Real want_dir = force_restore_snow_albedo_masked(Real(0.18) * r, Real(0.25) * r, Real(5.0), alb_n, v, prm);
    EXPECT_NEAR(column(*s.model.land.seb_albedo(0), 1, 1), want, tol);
    EXPECT_NEAR(column(*s.model.land.direct_albedo_field(0), 1, 1), want_dir, tol);
}

// Motivation: with a calendar sun each column takes the sun of its own latitude and longitude,
// the sweep's, and at night the two albedos are the same.
TEST(SEBSurfaceAlbedo, CalendarSunPerColumn)
{
    RadChoice rad = sweep_choice();
    rad.fixed_solar_zenith_angle = Real(-1.0);
    rad.seb_albedo_saturated = Real(-1.0);
    Sweep s(rad);
    MultiFab lat(s.L.ba2d, s.L.dm, 1, 0), lon(s.L.ba2d, s.L.dm, 1, 0);
    set_linear(lat, 0, Real(10.0), Real(0.0), Real(15.0));    // 10, 25, 40, 55 N
    set_linear(lon, 0, Real(0.0), Real(60.0), Real(0.0));     // 0, 60, 120, 180 E
    const double epoch = 1775044800.0;                        // 2026-04-01 12:00 UTC
    s.advance("pre_dycore", {}, &lat, &lon, epoch, true);
    TwoStreamRadiation::OrbitalCache orbit;
    const TwoStreamSunDate sun = two_stream_sun_date(rad, orbit, epoch);
    const double rpd = std::acos(-1.0) / 180.0;
    for (const int i : {0, 1, 3}) {
        for (const int j : {0, 3}) {
            const double mu = orbital_cos_zenith_instant(sun.calday, (10.0 + 15.0 * j) * rpd,
                                                         60.0 * i * rpd, sun.declin);
            const Real want = (mu > 0.0) ? Real(0.25 * 2.14 / (1.0 + 1.48 * mu)) : Real(0.25);
            EXPECT_NEAR(column(*s.model.land.direct_albedo_field(0), i, j), want,
                        dbl ? Real(1.0e-10) : Real(1.0e-4)) << i << " " << j;
            EXPECT_EQ(mu > 0.0, i < 3);
        }
    }
}

// Motivation: a level made again (a regrid) has no sun until its next sweep.
TEST(SEBSurfaceAlbedo, ANewLevelHasOneAlbedoUntilItsSweep)
{
    Sweep s(sweep_choice());
    s.advance("pre_dycore");
    s.model.define_level(0, s.rad, RdoCp, s.L.ba2d, s.L.dm, s.L.ba, s.L.domain);
    EXPECT_EQ(s.model.land.direct_albedo_field(0)->min(0), Real(0.25));
    MultiFab map(s.L.ba2d, s.L.dm, 1, 0);
    map.setVal(Real(0.31));
    SEBSurfaceMaps maps;
    maps.albedo = &map;
    s.model.land.apply_surface_maps(0, maps);
    EXPECT_EQ(s.model.land.seb_albedo(0)->min(0), Real(0.31));
    EXPECT_EQ(s.model.land.direct_albedo_field(0)->min(0), Real(0.31));
}

// Motivation: under RRTMGP the wet soil's albedo is both RRTMGP's lower boundary and the
// ground's own net shortwave.
TEST(SEBSurfaceAlbedo, RRTMGPTakesTheWetSoil)
{
    const Level L;
    RadChoice rad = sweep_choice();
    rad.enabled = false;
    rad.rrtmgp_drives_seb = true;
    rad.seb_albedo_sun_angle = false;
    ForceRestoreLand land;
    ForceRestoreRRTMGP drv;
    LandSurface lsm;
    land.resize(1, rad);
    drv.resize(1, land, rad);
    land.define_level(0, rad, L.ba2d, L.dm);
    drv.define_level(0, L.ba2d, L.dm);
    lsm.ReSize(1);
    lsm.SetModel<NullSurf>();
    drv.fill_forcing(0, lsm, nullptr, nullptr, 0, SEBSurfaceMaps{}, nullptr);
    const auto inputs = drv.radiation_inputs(0);
    for (int n = 2; n < 6; ++n) {
        ASSERT_NE(inputs[n], nullptr);
        EXPECT_NEAR(inputs[n]->min(0), Real(0.18), tol);
    }
    MultiFab fluxes(convert(L.ba, IntVect(0, 0, 1)), L.dm, 4, 0);
    fluxes.setVal(Real(500.0));
    drv.capture(0, fluxes, 0);
    drv.form_net_radiation(0);
    EXPECT_NEAR(land.sw_net_field(0)->max(0), Real(410.0), Real(1.0e3) * tol);
}

// Motivation: a file's map can hold columns whose direct albedo reaches the cap of 1 at a low
// sun; the run counts the land ones and says so.
TEST(SEBSurfaceAlbedo, CountsTheLandColumnsAtTheCap)
{
    const Level L;
    MultiFab map(L.ba2d, L.dm, 1, 0);
    set_linear(map, 0, Real(0.30), Real(0.10), Real(0.0));    // 0.30, 0.40, 0.50, 0.60
    iMultiFab mask(L.ba2d, L.dm, 1, 0);
    set_mask_row(mask, 1, 0, 1);                              // the row j = 1 is water
    Long all = seb_count_capped_columns(map, nullptr);
    Long land = seb_count_capped_columns(map, &mask);
    ParallelDescriptor::ReduceLongSum(all);
    ParallelDescriptor::ReduceLongSum(land);
    EXPECT_EQ(all, 8);
    EXPECT_EQ(land, 6);
    EXPECT_LT(seb_direct_albedo(Real(0.40), Real(1.0e-6)), Real(1.0));
    EXPECT_EQ(seb_direct_albedo(Real(0.50), Real(1.0e-6)), Real(1.0));
}
