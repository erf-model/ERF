#include <limits>
#include <utility>

#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>

#include <gtest/gtest.h>

#include <ERF_Constants.H>
#include <ERF_ForceRestoreLand.H>
#include <ERF_RadStruct.H>
#include <ERF_SimplifiedSEB.H>

// The ground heat flux output of the surface energy balance (2D plotfile field
// seb_ground_heat_flux): the heat the last force-restore update conducted into the deep
// soil, from the T_s that update started from,
//   G_fr = C_s (2 pi / tau) (T_s - T_deep),
// added to the ground heat flux term G of the balance; G alone where no update ran.
// A 4 x 4 level of two boxes, with C_s and tau away from their defaults.

namespace {

using namespace amrex;

constexpr Real tol = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);

RadChoice choice (bool prognostic, Real grdflx)
{
    RadChoice rad;
    rad.enabled = true;
    rad.seb_enable = true;
    rad.seb_use_radiation_fluxes = true;
    rad.seb_prognostic_enable = prognostic;
    rad.seb_grdflx_default = grdflx;
    rad.seb_t_deep_default = Real(285.0);
    rad.rad_t_sfc = Real(290.0);
    rad.seb_surface_heat_capacity = Real(3.0e4);
    rad.seb_restore_timescale_s = Real(43200.0);
    rad.seb_turbulent_flux_source = SEBTurbulentFluxSource::Defaults;
    return rad;
}

struct Ground
{
    BoxArray ba2d;
    DistributionMapping dm;
    RadChoice rad;
    ForceRestoreLand land;
    Ground (bool prognostic, Real grdflx) : rad(choice(prognostic, grdflx))
    {
        BoxList boxes;
        boxes.push_back(Box(IntVect(0, 0, 0), IntVect(1, 3, 0)));
        boxes.push_back(Box(IntVect(2, 0, 0), IntVect(3, 3, 0)));
        ba2d = BoxArray(std::move(boxes));
        dm = DistributionMapping(ba2d);
        land.resize(1, rad);
        land.define_level(0, rad, ba2d, dm);
    }
};

// T_s = 280 + 2 i + j on every column of the level.
void set_skin (MultiFab& ts)
{
    for (MFIter mfi(ts); mfi.isValid(); ++mfi) {
        const auto a = ts.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            a(i, j, k) = Real(280.0) + Real(2 * i + j);
        });
    }
    Gpu::streamSynchronize();
}

// The largest |out - (g + scale (280 + 2 i + j - t_deep))| over the valid columns.
Real worst (const MultiFab& out, int comp, Real g, Real scale, Real t_deep)
{
    ReduceOps<ReduceOpMax> ops;
    ReduceData<Real> data(ops);
    for (MFIter mfi(out); mfi.isValid(); ++mfi) {
        const auto a = out.const_array(mfi);
        ops.eval(mfi.validbox(), data,
                 [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> GpuTuple<Real> {
            const Real expected = g + scale * (Real(280.0) + Real(2 * i + j) - t_deep);
            return {amrex::Math::abs(a(i, j, k, comp) - expected)};
        });
    }
    Gpu::streamSynchronize();
    Real v = amrex::get<0>(data.value());
    ParallelDescriptor::ReduceRealMax(v);
    return v;
}

}

// Motivation: pin the closed form and its sign (positive into the ground when the surface
// is warmer than the deep soil), and the zero the update's own guards give.
TEST(SEBGroundHeatFlux, KernelIsTheRestoringTermTimesTheHeatCapacity)
{
    // C_s = 2e4 J/m^2/K, tau = 86400 s, T_s - T_deep = 5 K:
    // 2e4 * 2 pi / 86400 * 5 = 7.2722052166... W/m^2.
    const Real g = force_restore_ground_heat_flux(Real(290.0), Real(285.0), Real(2.0e4), Real(86400.0));
    EXPECT_NEAR(g, Real(7.2722052166430399), sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5));
    EXPECT_GT(g, Real(0.0));
    EXPECT_NEAR(force_restore_ground_heat_flux(Real(285.0), Real(290.0), Real(2.0e4), Real(86400.0)),
                -g, tol);
    EXPECT_EQ(force_restore_ground_heat_flux(Real(285.0), Real(285.0), Real(2.0e4), Real(86400.0)),
              Real(0.0));
    // C_s times the restoring term of the tendency: with a zero residual the update's
    // tendency is -G_fr / C_s.
    const Real dtdt = prognostic_dTs_dt(Real(0.0), Real(290.0), Real(285.0), Real(2.0e4), Real(86400.0));
    EXPECT_NEAR(-Real(2.0e4) * dtdt, g, Real(100.0) * tol);
    // Where the tendency is a safe zero, so is the flux.
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_EQ(force_restore_ground_heat_flux(nan, Real(285.0), Real(2.0e4), Real(86400.0)), Real(0.0));
    EXPECT_EQ(force_restore_ground_heat_flux(Real(290.0), nan, Real(2.0e4), Real(86400.0)), Real(0.0));
    EXPECT_EQ(force_restore_ground_heat_flux(Real(290.0), Real(285.0), Real(0.0), Real(86400.0)), Real(0.0));
    EXPECT_EQ(force_restore_ground_heat_flux(Real(290.0), Real(285.0), Real(2.0e4), Real(0.0)), Real(0.0));
}

// Motivation: the output must be G plus the restoring heat the update used, from the T_s
// each column had before the update, written into the requested component only; and no
// value (the caller's -999) before any update ran, since the term is not checkpointed.
TEST(SEBGroundHeatFlux, AfterAStepItIsTheRestoringHeatOfTheOldSurfaceTemperature)
{
    Ground g(true, Real(3.0));
    set_skin(*g.land.seb_t_sfc(0));
    MultiFab out(g.ba2d, g.dm, 3, 0);
    out.setVal(Real(-7.0));
    // Before the first update the restoring term is not known: no value, out untouched.
    EXPECT_FALSE(g.land.fill_ground_heat_flux(0, out, 1));
    EXPECT_EQ(out.min(1), Real(-7.0));
    EXPECT_EQ(out.max(1), Real(-7.0));

    g.land.step(0, 1, Real(600.0), false, nullptr, nullptr);
    ASSERT_TRUE(g.land.fill_ground_heat_flux(0, out, 1));
    // The update moved T_s (600 s of a 12 h restoring time); the output is that of the
    // T_s = 280 + 2 i + j it started from, not of the T_s it left.
    const Real scale = Real(3.0e4) * Real(2.0) * PI / Real(43200.0);
    EXPECT_LE(worst(out, 1, Real(3.0), scale, Real(285.0)), Real(1.0e3) * tol);
    // Column (0, 0), T_s - T_deep = -5 K: 3 - 3e4 * 2 pi / 43200 * 5 = -18.8166156499...
    EXPECT_NEAR(out.min(1), Real(-18.816615649929119), sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-4));
    // The neighbouring components are untouched.
    EXPECT_EQ(out.min(0), Real(-7.0));
    EXPECT_EQ(out.max(0), Real(-7.0));
    EXPECT_EQ(out.min(2), Real(-7.0));
    EXPECT_EQ(out.max(2), Real(-7.0));
    // Both signs occur: T_s ran from 280 to 289 K around T_deep = 285 K.
    EXPECT_GT(out.max(1), Real(3.0));
}

// Motivation: a column the update holds (a water column of the land mask) and a level a
// land-surface model owns conduct nothing: the restoring heat there must be zero, also
// after an earlier update had set it.
TEST(SEBGroundHeatFlux, ZeroWhereTheUpdateDoesNotRun)
{
    Ground g(true, Real(3.0));
    set_skin(*g.land.seb_t_sfc(0));
    // Water (0) on the columns i < 2, land (1) elsewhere.
    // No device lambda here: one cannot be launched from a TEST body (a private member).
    iMultiFab mask(g.ba2d, g.dm, 1, 0);
    mask.setVal(1);
    Box water = g.ba2d.minimalBox();
    water.setBig(0, 1);
    mask.setVal(0, water, 0, 1);
    Gpu::streamSynchronize();
    // An update of every column first, so that the water columns hold a restoring heat
    // the masked update has to clear.
    g.land.step(0, 1, Real(600.0), false, nullptr, nullptr);
    set_skin(*g.land.seb_t_sfc(0));
    g.land.step(0, 2, Real(600.0), false, nullptr, &mask);
    MultiFab out(g.ba2d, g.dm, 1, 0);
    ASSERT_TRUE(g.land.fill_ground_heat_flux(0, out, 0));
    const Real scale = Real(3.0e4) * Real(2.0) * PI / Real(43200.0);
    Real worst_land = Real(0.0);
    Real worst_water = Real(0.0);
    for (MFIter mfi(out); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        // Host read of a few columns.
        Gpu::streamSynchronize();
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                IntVect iv(i, j, 0);
                const Real v = out[mfi](iv, 0);
                const Real land = Real(3.0) + scale * (Real(280.0) + Real(2 * i + j) - Real(285.0));
                if (i < 2) { worst_water = amrex::max(worst_water, amrex::Math::abs(v - Real(3.0))); }
                else       { worst_land  = amrex::max(worst_land,  amrex::Math::abs(v - land)); }
            }
        }
    }
    ParallelDescriptor::ReduceRealMax(worst_land);
    ParallelDescriptor::ReduceRealMax(worst_water);
    EXPECT_EQ(worst_water, Real(0.0));
    EXPECT_LE(worst_land, Real(1.0e3) * tol);

    // With the land mask given, the water columns take the missing value, the land columns
    // keep theirs.
    MultiFab masked(g.ba2d, g.dm, 1, 0);
    ASSERT_TRUE(g.land.fill_ground_heat_flux(0, masked, 0, nullptr, &mask));
    Real water_min = std::numeric_limits<Real>::max(), water_max = std::numeric_limits<Real>::lowest();
    Real land_diff = Real(0.0);
    for (MFIter mfi(masked); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        Gpu::streamSynchronize();
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                IntVect iv(i, j, 0);
                const Real v = masked[mfi](iv, 0);
                if (i < 2) { water_min = amrex::min(water_min, v); water_max = amrex::max(water_max, v); }
                else       { land_diff = amrex::max(land_diff, amrex::Math::abs(v - out[mfi](iv, 0))); }
            }
        }
    }
    ParallelDescriptor::ReduceRealMin(water_min);
    ParallelDescriptor::ReduceRealMax(water_max);
    ParallelDescriptor::ReduceRealMax(land_diff);
    EXPECT_EQ(water_min, Real(-999.0));
    EXPECT_EQ(water_max, Real(-999.0));
    EXPECT_EQ(land_diff, Real(0.0));

    // A land-surface model takes the surface temperature over: the heat of the earlier
    // update must not stay in the output.
    g.land.step(0, 3, Real(600.0), true, nullptr, nullptr);
    ASSERT_TRUE(g.land.fill_ground_heat_flux(0, out, 0));
    EXPECT_EQ(out.min(0), Real(3.0));
    EXPECT_EQ(out.max(0), Real(3.0));
}

// Motivation: a level made again (a regrid, a restart) has lost the term of its last update,
// so the output must report no value until the level's next update, and a value after it.
TEST(SEBGroundHeatFlux, NoValueAfterTheLevelIsMadeAgainUntilItsNextUpdate)
{
    Ground g(true, Real(3.0));
    set_skin(*g.land.seb_t_sfc(0));
    g.land.step(0, 1, Real(600.0), false, nullptr, nullptr);
    MultiFab out(g.ba2d, g.dm, 1, 0);
    ASSERT_TRUE(g.land.fill_ground_heat_flux(0, out, 0));
    EXPECT_GT(out.max(0), Real(3.0));

    g.land.define_level(0, g.rad, g.ba2d, g.dm);
    out.setVal(Real(-7.0));
    EXPECT_FALSE(g.land.fill_ground_heat_flux(0, out, 0));
    EXPECT_EQ(out.max(0), Real(-7.0));

    set_skin(*g.land.seb_t_sfc(0));
    g.land.step(0, 2, Real(600.0), false, nullptr, nullptr);
    ASSERT_TRUE(g.land.fill_ground_heat_flux(0, out, 0));
    EXPECT_GT(out.max(0), Real(3.0));
}

// Motivation: without the force-restore update nothing restores T_s, so the output is the
// balance's ground heat flux term alone, whatever T_s and T_deep hold, also after step().
TEST(SEBGroundHeatFlux, DiagnosticBalanceGivesTheGroundTermAlone)
{
    Ground g(false, Real(12.5));
    set_skin(*g.land.seb_t_sfc(0));
    g.land.step(0, 1, Real(600.0), false, nullptr, nullptr);
    MultiFab out(g.ba2d, g.dm, 1, 0);
    out.setVal(Real(-7.0));
    ASSERT_TRUE(g.land.fill_ground_heat_flux(0, out, 0));
    EXPECT_EQ(out.min(0), Real(12.5));
    EXPECT_EQ(out.max(0), Real(12.5));
}

// Motivation: with the balance off, or on a level that was never built, the caller must be
// told to write its missing value: the destination is left as it was.
TEST(SEBGroundHeatFlux, ReportsABalanceThatIsOffOrALevelNotBuilt)
{
    Ground g(true, Real(0.0));
    MultiFab out(g.ba2d, g.dm, 1, 0);
    out.setVal(Real(-7.0));
    EXPECT_FALSE(g.land.fill_ground_heat_flux(1, out, 0));
    EXPECT_FALSE(g.land.fill_ground_heat_flux(-1, out, 0));
    EXPECT_EQ(out.min(0), Real(-7.0));
    EXPECT_EQ(out.max(0), Real(-7.0));

    RadChoice off = choice(true, Real(0.0));
    off.seb_enable = false;
    ForceRestoreLand land;
    land.resize(1, off);
    land.define_level(0, off, g.ba2d, g.dm);
    EXPECT_FALSE(land.fill_ground_heat_flux(0, out, 0));
    EXPECT_EQ(out.min(0), Real(-7.0));
}
