#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include <AMReX_MultiFab.H>

#include <ERF_ForceRestoreHydrology.H>
#include <ERF_ForceRestoreHydrologyState.H>
#include <ERF_ForceRestoreSnowState.H>
#include <ERF_NoahMPSoilTable.H>
#include <ERF_RadStruct.H>

// One step of the force-restore hydrology (ERF_ForceRestoreHydrology.H) against closed forms:
// rain into the surface layer (NP89 Eq. 11), the column's water (NP89 Eq. 12), exact
// drainage toward field capacity (MN96 Eq. 4), exact relaxation of the deep temperature
// (NP89 Eq. 6), runoff above the porosity, the deficit, and the column budget.

namespace {
using amrex::Real;
constexpr Real tol = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);

ForceRestoreHydrologyParams base ()
{
    ForceRestoreHydrologyParams p;
    p.d_s = Real(0.1);
    p.d_2 = Real(1.0);
    p.tau = Real(86400.0);
    p.w_fc = Real(0.3);
    p.w_sat = Real(0.45);
    p.c3 = Real(0.5);
    p.q_min = Real(0.0);
    p.q_max = Real(1.0);
    return p;
}
}

TEST(ForceRestoreHydrology, RainRateIsTheAccumulationChangeOverTheStep)
{
    EXPECT_NEAR(force_restore_rain_rate(Real(2.5), Real(1.0), Real(10.0)), Real(0.15), tol);
    // No step, no change, a reset accumulator, or a non-finite value: no rain.
    EXPECT_EQ(force_restore_rain_rate(Real(2.0), Real(1.0), Real(0.0)), Real(0.0));
    EXPECT_EQ(force_restore_rain_rate(Real(2.0), Real(1.0), Real(-1.0)), Real(0.0));
    EXPECT_EQ(force_restore_rain_rate(Real(1.0), Real(1.0), Real(10.0)), Real(0.0));
    EXPECT_EQ(force_restore_rain_rate(Real(0.0), Real(5.0), Real(10.0)), Real(0.0));
    EXPECT_EQ(force_restore_rain_rate(std::numeric_limits<Real>::quiet_NaN(), Real(0.0),
                                      Real(10.0)), Real(0.0));
    EXPECT_EQ(force_restore_rain_rate(std::numeric_limits<Real>::infinity(), Real(0.0),
                                      Real(10.0)), Real(0.0));
}

TEST(ForceRestoreHydrology, AllOffChangesNothing)
{
    const ForceRestoreHydrologyParams prm = base();  // rain, deep, drain all false
    Real qs = Real(0.25), qd = Real(0.35), td = Real(285.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(300.0), Real(1.0e-3),
                                                Real(1.0e-4), Real(60.0), prm);
    EXPECT_EQ(qs, Real(0.25));
    EXPECT_EQ(qd, Real(0.35));
    EXPECT_EQ(td, Real(285.0));
    EXPECT_EQ(f.runoff, Real(0.0));
    EXPECT_EQ(f.drainage, Real(0.0));
    EXPECT_EQ(f.deficit, Real(0.0));
}

TEST(ForceRestoreHydrology, RainEntersTheSurfaceLayer)
{
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    const Real p = Real(2.0e-3), dt = Real(30.0);
    Real qs = Real(0.2), qd = Real(0.3), td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(300.0), p, Real(0.0), dt, prm);
    // NP89 Eq. (11), C1 = 1: dq_s = P dt / (rho_w d_s) = 2e-3 * 30 / 100 = 6e-4.
    EXPECT_NEAR(qs, Real(0.2) + p * dt / (Real(1000.0) * prm.d_s), tol);
    EXPECT_EQ(qd, Real(0.3));       // no deep reservoir
    EXPECT_EQ(td, Real(290.0));
    EXPECT_EQ(f.runoff, Real(0.0));
}

TEST(ForceRestoreHydrology, ColumnTakesRainMinusEvaporation)
{
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    const Real p = Real(1.0e-3), e = Real(2.0e-4), dt = Real(100.0);
    Real qs = Real(0.2), qd = Real(0.25), td = Real(290.0);
    force_restore_hydrology_step(qs, qd, td, Real(290.0), p, e, dt, prm);
    // NP89 Eq. (12): dq_deep = (P - E) dt / (rho_w d_2) = 8e-4 * 100 / 1000 = 8e-5.
    EXPECT_NEAR(qd, Real(0.25) + (p - e) * dt / (Real(1000.0) * prm.d_2), tol);

    // Without seb_precipitation_source a rain rate handed in is ignored: the column loses
    // the evaporation alone and the surface layer gains nothing.
    prm.rain = false;
    Real qs2 = Real(0.2), qd2 = Real(0.25), td2 = Real(290.0);
    force_restore_hydrology_step(qs2, qd2, td2, Real(290.0), p, e, dt, prm);
    EXPECT_NEAR(qd2, Real(0.25) - e * dt / (Real(1000.0) * prm.d_2), tol);
    EXPECT_EQ(qs2, Real(0.2));
}

TEST(ForceRestoreHydrology, DrainageIsExactExponentialTowardFieldCapacity)
{
    ForceRestoreHydrologyParams prm = base();
    prm.deep = true;
    prm.drain = true;
    const Real q0 = Real(0.42), dt = Real(3600.0);
    Real qs = Real(0.2), qd = q0, td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(290.0), Real(0.0), Real(0.0),
                                                dt, prm);
    const Real expect = prm.w_fc + (q0 - prm.w_fc) * std::exp(-prm.c3 * dt / prm.tau);
    EXPECT_NEAR(qd, expect, tol);
    EXPECT_NEAR(f.drainage, Real(1000.0) * prm.d_2 * (q0 - expect), Real(1.0e3) * tol);

    // A step much longer than tau / C3 stops at field capacity and does not pass it.
    Real qd2 = q0;
    force_restore_hydrology_step(qs, qd2, td, Real(290.0), Real(0.0), Real(0.0),
                                 Real(1.0e9), prm);
    EXPECT_NEAR(qd2, prm.w_fc, tol);
    EXPECT_GE(qd2, prm.w_fc);

    // MN96 Table 1 gives C_3 for tau = 1 day, so the drainage does not depend on the restore
    // period of T_2 (seb_restore_timescale_s).
    ForceRestoreHydrologyParams prm_tau = prm;
    prm_tau.tau = Real(3600.0);
    Real qd_tau = q0;
    force_restore_hydrology_step(qs, qd_tau, td, Real(290.0), Real(0.0), Real(0.0), dt, prm_tau);
    EXPECT_NEAR(qd_tau, expect, tol);
    EXPECT_NEAR(expect, prm.w_fc + (q0 - prm.w_fc) * std::exp(-prm.c3 * dt / Real(86400.0)), tol);

    // Below field capacity there is no drainage.
    Real qd3 = Real(0.2);
    const auto f3 = force_restore_hydrology_step(qs, qd3, td, Real(290.0), Real(0.0), Real(0.0),
                                                 dt, prm);
    EXPECT_EQ(qd3, Real(0.2));
    EXPECT_EQ(f3.drainage, Real(0.0));
}

TEST(ForceRestoreHydrology, DeepTemperatureRelaxesExactly)
{
    ForceRestoreHydrologyParams prm = base();
    prm.deep = true;
    const Real ts = Real(300.0), t0 = Real(285.0), dt = Real(7200.0);
    Real qs = Real(0.2), qd = Real(0.25), td = t0;
    force_restore_hydrology_step(qs, qd, td, ts, Real(0.0), Real(0.0), dt, prm);
    // NP89 Eq. (6), exact: T2 = Ts + (T2_0 - Ts) exp(-dt / tau).
    EXPECT_NEAR(td, ts + (t0 - ts) * std::exp(-dt / prm.tau), Real(300.0) * tol);
    Real td2 = t0;
    force_restore_hydrology_step(qs, qd, td2, ts, Real(0.0), Real(0.0), Real(1.0e9), prm);
    EXPECT_NEAR(td2, ts, Real(300.0) * tol);
}

TEST(ForceRestoreHydrology, WaterAboveSaturationRunsOff)
{
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    const Real p = Real(0.05), dt = Real(100.0);   // 5 kg/m^2 into a 0.1 m layer: +0.05
    Real qs = Real(0.43), qd = Real(0.30), td = Real(290.0);
    const Real qd0 = qd;
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(290.0), p, Real(0.0), dt, prm);
    // q_s would reach 0.48; 0.03 * 0.1 m * 1000 = 3 kg/m^2 runs off and leaves the column.
    EXPECT_NEAR(qs, prm.w_sat, tol);
    EXPECT_NEAR(f.runoff, Real(3.0), Real(1.0e3) * tol);
    EXPECT_NEAR(qd, qd0 + (p * dt - f.runoff) / (Real(1000.0) * prm.d_2), tol);

    // A column above saturation spills its excess.
    Real qs2 = Real(0.2), qd2 = Real(0.46);
    ForceRestoreHydrologyParams prm2 = base();
    prm2.deep = true;
    const auto f2 = force_restore_hydrology_step(qs2, qd2, td, Real(290.0), Real(0.0), Real(0.0),
                                                 dt, prm2);
    EXPECT_NEAR(qd2, prm2.w_sat, tol);
    EXPECT_NEAR(f2.runoff, Real(1000.0) * (Real(0.46) - prm2.w_sat), Real(1.0e3) * tol);
}

TEST(ForceRestoreHydrology, SurfaceRunoffIsAtMostTheStepsRain)
{
    // q_s already above the porosity (a restore overshoot, or a restart from a run without
    // the hydrology): only the rain of this step runs off and leaves the column; the rest
    // is clamped off q_s and the column keeps it.
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    const Real p = Real(1.0e-6), dt = Real(7200.0);   // 7.2e-3 kg/m^2 of rain
    Real qs = Real(0.70), qd = Real(0.40), td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(290.0), p, Real(0.0), dt, prm);
    EXPECT_NEAR(qs, prm.w_sat, tol);
    EXPECT_NEAR(f.runoff, p * dt, Real(1.0e-3) * tol);
    EXPECT_NEAR(qd, Real(0.40), tol);
    EXPECT_EQ(f.deficit, Real(0.0));
}

TEST(ForceRestoreHydrology, OnlyInfiltratedRainDrains)
{
    // q_s = 0.40, w_sat = 0.45, d_s = 0.1 m: the layer holds 5 kg/m^2 more. 10 kg/m^2 of rain
    // falls, so 5 kg/m^2 runs off and 5 kg/m^2 enters the column (q_deep 0.300 -> 0.305) before
    // it drains toward w_fc = 0.3 with C3 = 0.5 over tau_1d. The runoff never drains.
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    prm.drain = true;
    const Real p = Real(0.01), dt = Real(1000.0);
    Real qs = Real(0.40), qd = Real(0.30), td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(290.0), p, Real(0.0), dt, prm);
    const Real decay = std::exp(-Real(0.5) * dt / Real(86400.0));
    const Real qd_expected = Real(0.30) + Real(0.005) * decay;
    EXPECT_NEAR(f.runoff, Real(5.0), Real(1.0e3) * tol);
    EXPECT_NEAR(qs, prm.w_sat, tol);
    EXPECT_NEAR(qd, qd_expected, tol);
    EXPECT_NEAR(f.drainage, Real(5.0) * (Real(1.0) - decay), Real(1.0e3) * tol);
    EXPECT_EQ(f.deficit, Real(0.0));

    // A saturated surface layer over a column at field capacity: all rain runs off, nothing
    // enters, nothing drains, and no deficit is recorded.
    Real qs2 = Real(0.45), qd2 = Real(0.30), td2 = Real(290.0);
    const auto f2 = force_restore_hydrology_step(qs2, qd2, td2, Real(290.0), p, Real(0.0), dt, prm);
    EXPECT_NEAR(f2.runoff, p * dt, Real(1.0e3) * tol);
    EXPECT_NEAR(qd2, Real(0.30), tol);
    EXPECT_EQ(f2.drainage, Real(0.0));
    EXPECT_EQ(f2.deficit, Real(0.0));
}

TEST(ForceRestoreHydrology, EvaporationTheColumnCannotSupplyIsADeficit)
{
    ForceRestoreHydrologyParams prm = base();
    prm.deep = true;
    const Real e = Real(1.0e-3), dt = Real(1000.0);  // 1 kg/m^2 from a column holding 0.5
    Real qs = Real(0.0), qd = Real(5.0e-4), td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(290.0), Real(0.0), e, dt, prm);
    EXPECT_EQ(qd, Real(0.0));
    EXPECT_NEAR(f.deficit, Real(0.5), Real(1.0e3) * tol);
}

TEST(ForceRestoreHydrology, ColumnBudgetCloses)
{
    // Rain, evaporation, drainage and runoff all active in one step.
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    prm.drain = true;
    prm.d_2 = Real(0.5);
    const Real cases[][4] = {
        // q_s, q_deep, P, E
        {Real(0.44), Real(0.40), Real(0.02), Real(1.0e-4)},
        {Real(0.10), Real(0.31), Real(1.0e-4), Real(5.0e-5)},
        {Real(0.05), Real(1.0e-4), Real(0.0), Real(2.0e-3)},
        {Real(0.45), Real(0.449), Real(0.05), Real(0.0)},
        {Real(0.90), Real(0.20), Real(1.0e-5), Real(0.0)},   // q_s above w_sat before the rain
    };
    for (const auto& c : cases) {
        Real qs = c[0], qd = c[1], td = Real(290.0);
        const Real qd0 = qd;
        const Real dt = Real(300.0);
        const auto f = force_restore_hydrology_step(qs, qd, td, Real(295.0), c[2], c[3], dt, prm);
        const Real lhs = Real(1000.0) * prm.d_2 * (qd - qd0);
        const Real rhs = (c[2] - c[3]) * dt - f.drainage - f.runoff + f.deficit;
        EXPECT_NEAR(lhs, rhs, Real(1.0e3) * tol);
        EXPECT_GE(qd, Real(0.0));
        EXPECT_LE(qd, prm.w_sat);
        EXPECT_LE(qs, prm.w_sat);
    }
}

TEST(ForceRestoreHydrology, RainOfASkippedStepIsCarriedIntoTheNext)
{
    // A level whose balance skips a step (a new level's first step without its radiation
    // sweep) calls begin_step and end_step but no step. The rain of that step must reach
    // the soil with the next step: begin_step keeps the earlier start of the accumulation,
    // and the rate is the mean over the time since that start, not over the last step alone.
    using namespace amrex;
    RadChoice rc;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab accum(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.total.accum = &accum;
    const int klo = 0;

    ForceRestoreHydrology hydro;
    hydro.resize(1);
    hydro.define_level(0, rc, ba2d, dm, IntVect(0));
    ASSERT_TRUE(hydro.defined(0));
    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);
    ASSERT_TRUE(precip.defined(0));
    EXPECT_FALSE(precip.split());
    EXPECT_EQ(precip.rate(0)->nComp(), 1);
    // No frozen part without the snow layer, and no rain before the first end_step.
    EXPECT_EQ(precip.frozen(0, Real(1.0)).rate, nullptr);
    EXPECT_EQ(precip.rain(0, Real(1.0)).scale, Real(0.0));

    MultiFab t_s(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_deep(ba2d, dm, 1, 0);
    MultiFab t_deep(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    t_s.setVal(295.0); q_s.setVal(0.1); q_deep.setVal(0.1); t_deep.setVal(295.0); lh.setVal(0.0);
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;

    // Step 1 (dt = 1 s): 2 kg/m^2 of rain, skipped by the balance.
    accum.setVal(1.0);
    precip.begin_step(0, src, klo);
    accum.setVal(3.0);
    precip.end_step(0, src, klo, Real(1.0));
    // Step 2 (dt = 2 s): 1 kg/m^2 more; the soil takes in both steps' rain.
    precip.begin_step(0, src, klo);
    accum.setVal(4.0);
    precip.end_step(0, src, klo, Real(2.0));
    // 3 kg/m^2 over 1 + 2 s, taken by a 2 s step.
    EXPECT_NEAR(precip.rate(0)->min(0), Real(1.0), tol);
    EXPECT_NEAR(precip.rate(0)->max(0), Real(1.0), tol);
    EXPECT_NEAR(precip.rain(0, Real(2.0)).scale, Real(1.5), tol);
    const auto sums = hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(2.0), prm,
                                 precip.rain(0, Real(2.0)));
    precip.mark_used(0);
    EXPECT_EQ(sums.columns, Long(16));
    EXPECT_NEAR(hydro.totals(0)->min(ForceRestoreHydrology::Rain), Real(3.0), tol);
    EXPECT_NEAR(hydro.totals(0)->max(ForceRestoreHydrology::Rain), Real(3.0), tol);
    // All 3 kg/m^2 entered the 0.1 m surface layer: q_s 0.1 -> 0.13.
    EXPECT_NEAR(q_s.min(0), Real(0.13), tol);
    EXPECT_NEAR(q_s.max(0), Real(0.13), tol);

    // A step without a new end_step (a level whose radiation is interpolated has neither
    // begin_step nor end_step, but its balance runs): the rate of the step before is still
    // there for output, and must not reach the soil a second time.
    EXPECT_NEAR(precip.rate(0)->max(0), Real(1.0), tol);
    EXPECT_EQ(precip.rain(0, Real(2.0)).scale, Real(0.0));
    const auto again = hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(2.0), prm,
                                  precip.rain(0, Real(2.0)));
    precip.mark_used(0);
    EXPECT_EQ(again.rain, Real(0.0));
    EXPECT_NEAR(hydro.totals(0)->max(ForceRestoreHydrology::Rain), Real(3.0), tol);
    EXPECT_NEAR(q_s.max(0), Real(0.13), tol);

    // Step 3 (dt = 1 s), with the step run: only its own rain, 0.5 kg/m^2.
    precip.begin_step(0, src, klo);
    accum.setVal(4.5);
    precip.end_step(0, src, klo, Real(1.0));
    EXPECT_NEAR(precip.rate(0)->max(0), Real(0.5), tol);
    hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(1.0), prm, precip.rain(0, Real(1.0)));
    precip.mark_used(0);
    EXPECT_NEAR(hydro.totals(0)->max(ForceRestoreHydrology::Rain), Real(3.5), tol);

    // A level whose step never runs: the rate stays the mean since the kept start, bounded
    // by the rain rate, instead of growing with each step.
    for (int n = 0; n < 4; ++n) {
        precip.begin_step(0, src, klo);
        accum.setVal(Real(5.5) + Real(n));   // 1 kg/m^2 per 1 s step
        precip.end_step(0, src, klo, Real(1.0));
    }
    EXPECT_NEAR(precip.rate(0)->max(0), Real(1.0), tol);
    EXPECT_NEAR(precip.rain(0, Real(1.0)).scale, Real(4.0), tol);
}

// Land where i < 2, with a building's column (2, which is land) at (0,0); water where
// i >= 2. Outside the TEST body: a device lambda cannot be launched from a private member.
namespace {
void fill_water_east_mask (amrex::iMultiFab& mask)
{
    for (amrex::MFIter mfi(mask); mfi.isValid(); ++mfi) {
        const auto m = mask.array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            m(i, j, k) = (i >= 2) ? 0 : ((i == 0 && j == 0) ? 2 : 1);
        });
    }
    amrex::Gpu::streamSynchronize();
}
}

TEST(ForceRestoreHydrology, WaterColumnsAreLeftOut)
{
    // With a land mask the step runs on the land columns only: a water column (mask 0)
    // keeps its soil water, books no rain, and is not counted. 4 x 4 columns, water where
    // i >= 2, 2 kg/m^2 of rain in a 1 s step into a 0.1 m layer: q_s 0.1 -> 0.12 on land.
    using namespace amrex;
    RadChoice rc;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab accum(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.total.accum = &accum;

    ForceRestoreHydrology hydro;
    hydro.resize(1);
    hydro.define_level(0, rc, ba2d, dm, IntVect(0));
    MultiFab t_s(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_deep(ba2d, dm, 1, 0);
    MultiFab t_deep(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    t_s.setVal(295.0); q_s.setVal(0.1); q_deep.setVal(0.1); t_deep.setVal(295.0); lh.setVal(0.0);
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    iMultiFab mask(ba2d, dm, 1, 0);
    fill_water_east_mask(mask);   // a building's column is land here

    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);
    accum.setVal(0.0);
    precip.begin_step(0, src, 0);
    accum.setVal(2.0);
    precip.end_step(0, src, 0, Real(1.0));
    const auto sums = hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(1.0), prm,
                                 precip.rain(0, Real(1.0)), nullptr, &mask);
    precip.mark_used(0);
    EXPECT_EQ(sums.columns, Long(8));
    EXPECT_NEAR(sums.rain, Real(16.0), Real(16.0) * tol);
    const Box land(IntVect(0, 0, 0), IntVect(1, 3, 0)), water(IntVect(2, 0, 0), IntVect(3, 3, 0));
    EXPECT_NEAR(q_s.min(land, 0), Real(0.12), tol);
    EXPECT_NEAR(q_s.max(land, 0), Real(0.12), tol);
    EXPECT_EQ(q_s.min(water, 0), Real(0.1));
    EXPECT_EQ(q_s.max(water, 0), Real(0.1));
    EXPECT_EQ(hydro.totals(0)->max(water, ForceRestoreHydrology::Rain), Real(0.0));
    EXPECT_NEAR(hydro.totals(0)->min(land, ForceRestoreHydrology::Rain), Real(2.0), tol);
}

namespace {
// The C1 term of loam (category 6) for d_s = 0.1 m (NP89 Eq. 19 and Table 2).
SEBMoistureC1 loam_c1 ()
{
    const NoahMPSoilParams* loam = noahmp_soil_params(6);
    return SEBMoistureC1::of_soil(loam->smc_max, loam->smc_wilt, loam->bb, seb_np89_c1_sat(6),
                                  Real(0.1));
}
}

TEST(ForceRestoreHydrology, RainEntersTheSurfaceLayerWithC1)
{
    // erf.radiation.seb_moisture_c1_from_soil: NP89 Eq. (11), dq_s/dt = C1(q_s) P / (rho_w d_s)
    // over the step, against a separate RK4 integration; the column (Eq. 12) still takes
    // P dt, so its budget closes.
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    const Real p = Real(2.0e-3), dt = Real(30.0);
    Real qs = Real(0.2), qd = Real(0.3), td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(300.0), p, Real(0.0), dt, prm,
                                                Real(0.0), Real(0.0), loam_c1());
    EXPECT_NEAR(qs, Real(0.2019463756531171), sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5));
    EXPECT_NEAR(qd, Real(0.3) + p * dt / (Real(1000.0) * prm.d_2), tol);
    EXPECT_EQ(f.runoff, Real(0.0));
    // A default-constructed term (C1 = 1) is the step without the argument, bit for bit.
    Real qs1 = Real(0.2), qd1 = Real(0.3), td1 = Real(290.0);
    Real qs2 = qs1, qd2 = qd1, td2 = td1;
    (void) force_restore_hydrology_step(qs1, qd1, td1, Real(300.0), p, Real(1.0e-4), dt, prm);
    (void) force_restore_hydrology_step(qs2, qd2, td2, Real(300.0), p, Real(1.0e-4), dt, prm,
                                        Real(0.0), Real(0.0), SEBMoistureC1{});
    EXPECT_EQ(qs1, qs2);
    EXPECT_EQ(qd1, qd2);
}

TEST(ForceRestoreHydrology, RunoffWithC1IsTheRainThatDidNotFit)
{
    // Rain that would fill the layer past the loam's porosity, 0.439 (the one C1 takes, not
    // prm.w_sat = 0.45): the rain that fits is rho_w d_s times the integral of dq / C1 from
    // q_s to w_sat (a separate Simpson quadrature: 17.377 kg/m^2 from 0.40), the rest runs
    // off; the column's budget closes.
    const Real w_sat_loam = noahmp_soil_params(6)->smc_max;
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    prm.d_2 = Real(10.0);  // room for the infiltrated rain
    const Real p = Real(1.0e-2), dt = Real(3600.0);
    Real qs = Real(0.40), qd = Real(0.3), td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(300.0), p, Real(0.0), dt, prm,
                                                Real(0.0), Real(0.0), loam_c1());
    EXPECT_EQ(qs, w_sat_loam);
    EXPECT_NEAR(f.runoff, Real(18.6225280786158), sizeof(Real) == 8 ? Real(1.0e-8) : Real(1.0e-2));
    EXPECT_NEAR(Real(1000.0) * prm.d_2 * (qd - Real(0.3)), p * dt - f.runoff,
                sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-2));
    // The same rain in 60 steps runs off the same water: the update does not depend on dt
    // (C1 taken at the start of each step would fill a dry layer in one step).
    Real qs6 = Real(0.40), qd6 = Real(0.3), td6 = Real(290.0), runoff = Real(0.0);
    for (int n = 0; n < 60; ++n) {
        runoff += force_restore_hydrology_step(qs6, qd6, td6, Real(300.0), p, Real(0.0),
                                               dt / Real(60.0), prm, Real(0.0), Real(0.0),
                                               loam_c1()).runoff;
    }
    EXPECT_NEAR(runoff, f.runoff, sizeof(Real) == 8 ? Real(1.0e-8) : Real(1.0e-2));
    EXPECT_EQ(qs6, w_sat_loam);
    // From the wilting point, light rain (1 mm/h) in one hour-long step and in 3600 one-second
    // steps leaves the same water in the layer, and none runs off.
    const NoahMPSoilParams* loam = noahmp_soil_params(6);
    Real qa = loam->smc_wilt, qb = loam->smc_wilt, qda = Real(0.3), qdb = Real(0.3);
    Real tda = Real(290.0), tdb = Real(290.0);
    const Real light = Real(1.0) / Real(3600.0);
    const auto fa = force_restore_hydrology_step(qa, qda, tda, Real(300.0), light, Real(0.0),
                                                 Real(3600.0), prm, Real(0.0), Real(0.0), loam_c1());
    Real rb = Real(0.0);
    for (int n = 0; n < 3600; ++n) {
        rb += force_restore_hydrology_step(qb, qdb, tdb, Real(300.0), light, Real(0.0), Real(1.0),
                                           prm, Real(0.0), Real(0.0), loam_c1()).runoff;
    }
    EXPECT_EQ(fa.runoff, Real(0.0));
    EXPECT_EQ(rb, Real(0.0));
    EXPECT_NEAR(qa, qb, sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-4));
}

TEST(ForceRestoreHydrology, SurfaceLayerWithC1IsBoundedByTheColumnsPorosity)
{
    // With erf.radiation.seb_soil_type_from_file a clay column (category 12, w_sat = 0.468)
    // in a run whose seb_soil_type is sand (prm.w_sat = 0.339): its surface layer fills to
    // the clay's porosity, the one its C1 takes, and the rain that fits is rho_w d_s times
    // the integral of dq / C1 from 0.30 to 0.468 (a separate Simpson quadrature:
    // 17.046 kg/m^2); the rest of 10 mm/h over an hour runs off.
    const NoahMPSoilParams* clay = noahmp_soil_params(12);
    const SEBMoistureC1 c1 = SEBMoistureC1::of_soil(clay->smc_max, clay->smc_wilt, clay->bb,
                                                    seb_np89_c1_sat(12), Real(0.1));
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    prm.d_2 = Real(10.0);
    prm.w_sat = noahmp_soil_params(1)->smc_max;
    const Real p = Real(1.0e-2), dt = Real(3600.0);
    Real qs = Real(0.30), qd = Real(0.2), td = Real(290.0);
    const auto f = force_restore_hydrology_step(qs, qd, td, Real(300.0), p, Real(0.0), dt, prm,
                                                Real(0.0), Real(0.0), c1);
    EXPECT_EQ(qs, clay->smc_max);
    EXPECT_GT(qs, prm.w_sat);
    EXPECT_NEAR(f.runoff, Real(18.9543237761712), sizeof(Real) == 8 ? Real(1.0e-8) : Real(1.0e-2));
    EXPECT_NEAR(Real(1000.0) * prm.d_2 * (qd - Real(0.2)), p * dt - f.runoff,
                sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-2));
}

TEST(ForceRestoreHydrology, ColumnOnlyWaterEntersTheColumnButNotTheSurfaceLayer)
{
    // Water that enters q_deep and not q_s (the share of the snow's sublimation the balance
    // did not take from q_s with C1): q_s is that of the step with the rest of the water
    // alone, bit for bit, and the column takes all of it, so its budget still closes.
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    const Real p = Real(2.0e-3), p_col = Real(5.0e-4), e = Real(1.0e-4), dt = Real(30.0);
    for (const SEBMoistureC1& c1 : {SEBMoistureC1{}, loam_c1()}) {
        Real qs = Real(0.2), qd = Real(0.3), td = Real(290.0);
        const auto f = force_restore_hydrology_step(qs, qd, td, Real(300.0), p, e, dt, prm,
                                                    Real(0.0), Real(0.0), c1, p_col);
        Real qs_ref = Real(0.2), qd_ref = Real(0.3), td_ref = Real(290.0);
        (void) force_restore_hydrology_step(qs_ref, qd_ref, td_ref, Real(300.0), p - p_col, e,
                                            dt, prm, Real(0.0), Real(0.0), c1);
        EXPECT_EQ(qs, qs_ref);
        EXPECT_NEAR(qd, Real(0.3) + (p - e) * dt / (Real(1000.0) * prm.d_2), tol);
        EXPECT_NEAR(Real(1000.0) * prm.d_2 * (qd - Real(0.3)),
                    (p - e) * dt - f.drainage - f.runoff + f.deficit, Real(100.0) * tol);
        // None of it: the step without the argument, bit for bit.
        Real qs0 = Real(0.2), qd0 = Real(0.3), td0 = Real(290.0);
        Real qs1 = qs0, qd1 = qd0, td1 = td0;
        (void) force_restore_hydrology_step(qs0, qd0, td0, Real(300.0), p, e, dt, prm,
                                            Real(0.0), Real(0.0), c1);
        (void) force_restore_hydrology_step(qs1, qd1, td1, Real(300.0), p, e, dt, prm,
                                            Real(0.0), Real(0.0), c1, Real(0.0));
        EXPECT_EQ(qs0, qs1);
        EXPECT_EQ(qd0, qd1);
        // More than the water of the step is all of it: q_s gets none.
        Real qs2 = Real(0.2), qd2 = Real(0.3), td2 = Real(290.0);
        (void) force_restore_hydrology_step(qs2, qd2, td2, Real(300.0), p, Real(0.0), dt, prm,
                                            Real(0.0), Real(0.0), c1, Real(2.0) * p);
        EXPECT_EQ(qs2, Real(0.2));
        EXPECT_NEAR(qd2, Real(0.3) + p * dt / (Real(1000.0) * prm.d_2), tol);
    }
}

TEST(ForceRestoreHydrology, SnowSublimationReturnsToTheSurfaceLayerAtTheBareSoilShare)
{
    // With C1 the balance took only s E from q_s, so the snow's sublimation S returns to q_s
    // at s and to q_deep in full: q_s gets the melt plus s S through C1. 4 x 4 columns, 0.2
    // kg/m^2 of melt and 0.4 of sublimation in a 1 s step; s = 0.25 where i < 2 and not a
    // number (taken as 1, as the balance does) where i >= 2.
    using namespace amrex;
    RadChoice rc;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    ForceRestoreHydrology hydro;
    hydro.resize(1);
    hydro.define_level(0, rc, ba2d, dm, IntVect(0));
    MultiFab t_s(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_deep(ba2d, dm, 1, 0);
    MultiFab t_deep(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    t_s.setVal(275.0); q_s.setVal(0.2); q_deep.setVal(0.3); t_deep.setVal(275.0); lh.setVal(0.0);
    MultiFab snow(ba2d, dm, ForceRestoreSnow::NumSoilWater, 0);
    snow.setVal(0.6, ForceRestoreSnow::SoilWaterTotal, 1);
    snow.setVal(0.4, ForceRestoreSnow::SoilWaterSublimation, 1);
    const SEBMoistureC1 c = loam_c1();
    MultiFab c1(ba2d, dm, SEBMoistureC1::NumComponents, 0);
    c1.setVal(c.k, SEBMoistureC1::K, 1);
    c1.setVal(c.n, SEBMoistureC1::N, 1);
    c1.setVal(c.w_wilt, SEBMoistureC1::WWilt, 1);
    c1.setVal(c.w_sat, SEBMoistureC1::WSat, 1);
    MultiFab share(ba2d, dm, 1, 0);
    share.setVal(std::numeric_limits<Real>::quiet_NaN());
    const Box west(IntVect(0, 0, 0), IntVect(1, 3, 0)), east(IntVect(2, 0, 0), IntVect(3, 3, 0));
    share.setVal(0.25, west, 0, 1);
    ForceRestoreHydrologyParams prm = base();
    prm.rain = true;
    prm.deep = true;
    MultiFab q_s0(ba2d, dm, 1, 0), q_deep0(ba2d, dm, 1, 0);
    MultiFab::Copy(q_s0, q_s, 0, 0, 1, 0);
    MultiFab::Copy(q_deep0, q_deep, 0, 0, 1, 0);
    const auto sums = hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(1.0), prm,
                                 ForceRestorePrecipInput{}, &snow, nullptr, nullptr, &c1, &share);
    EXPECT_EQ(sums.columns, Long(16));
    EXPECT_LE(sums.max_residual, Real(100.0) * tol);
    const Real rd = Real(1000.0) * prm.d_s;
    const Real q_west = c.advance(Real(0.2), (Real(0.2) + Real(0.25) * Real(0.4)) / rd);
    const Real q_east = c.advance(Real(0.2), Real(0.6) / rd);
    EXPECT_NEAR(q_s.min(west, 0), q_west, tol);
    EXPECT_NEAR(q_s.max(west, 0), q_west, tol);
    EXPECT_NEAR(q_s.min(east, 0), q_east, tol);
    EXPECT_NEAR(q_s.max(east, 0), q_east, tol);
    EXPECT_GT(q_east - q_west, Real(1.0e-4));
    // The column takes all of the snow's water, whatever the share.
    const Real qd = Real(0.3) + Real(0.6) / (Real(1000.0) * prm.d_2);
    EXPECT_NEAR(q_deep.min(0), qd, tol);
    EXPECT_NEAR(q_deep.max(0), qd, tol);

    // Without the share field all of it enters q_s, as before the input.
    MultiFab::Copy(q_s, q_s0, 0, 0, 1, 0);
    MultiFab::Copy(q_deep, q_deep0, 0, 0, 1, 0);
    (void) hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(1.0), prm,
                      ForceRestorePrecipInput{}, &snow, nullptr, nullptr, &c1);
    EXPECT_NEAR(q_s.min(0), q_east, tol);
    EXPECT_NEAR(q_s.max(0), q_east, tol);

    // With the snow's own flux (erf.radiation.seb_snow_direct_sublimation) the balance took
    // none of the sublimation from q_s: only the melt enters q_s, whatever the share field
    // holds and with or without it, and the column still takes all of the snow's water.
    const Real q_melt = c.advance(Real(0.2), Real(0.2) / rd);
    ASSERT_GT(q_west - q_melt, Real(1.0e-5));
    for (const MultiFab* field : {static_cast<const MultiFab*>(&share), static_cast<const MultiFab*>(nullptr)}) {
        MultiFab::Copy(q_s, q_s0, 0, 0, 1, 0);
        MultiFab::Copy(q_deep, q_deep0, 0, 0, 1, 0);
        const auto direct = hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(1.0), prm,
                                       ForceRestorePrecipInput{}, &snow, nullptr, nullptr, &c1,
                                       field, nullptr, true);
        EXPECT_LE(direct.max_residual, Real(100.0) * tol);
        EXPECT_NEAR(q_s.min(0), q_melt, tol);
        EXPECT_NEAR(q_s.max(0), q_melt, tol);
        EXPECT_NEAR(q_deep.min(0), qd, tol);
        EXPECT_NEAR(q_deep.max(0), qd, tol);
    }
    // Without C1 the balance took the whole evaporation from q_s, the snow's part included:
    // all of the snow's water returns to it, with the input as without.
    {
        Real q_c1_off[2] = {Real(0.0), Real(0.0)};
        for (int n = 0; n < 2; ++n) {
            MultiFab::Copy(q_s, q_s0, 0, 0, 1, 0);
            MultiFab::Copy(q_deep, q_deep0, 0, 0, 1, 0);
            (void) hydro.step(0, t_s, q_s, q_deep, t_deep, lh, nullptr, Real(1.0), prm,
                              ForceRestorePrecipInput{}, &snow, nullptr, nullptr, nullptr,
                              nullptr, nullptr, n == 1);
            EXPECT_EQ(q_s.min(0), q_s.max(0));
            q_c1_off[n] = q_s.max(0);
        }
        EXPECT_EQ(q_c1_off[0], q_c1_off[1]);
        EXPECT_NEAR(q_c1_off[0], Real(0.2) + Real(0.6) / rd, tol);
    }
}
