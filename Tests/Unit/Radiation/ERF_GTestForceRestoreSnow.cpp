#include <cmath>
#include <cstdio>
#include <limits>
#include <string>

#include <gtest/gtest.h>

#include <AMReX.H>
#include <AMReX_FileSystem.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <ERF_ForceRestoreHydrology.H>
#include <ERF_ForceRestoreHydrologyState.H>
#include <ERF_ForceRestoreSnow.H>
#include <ERF_ForceRestoreSnowState.H>
#include <ERF_MicrophysicsConstants.H>
#include <ERF_RadStruct.H>
#include <ERF_SurfacePrecipitation.H>

// One step of the force-restore snow layer (ERF_ForceRestoreSnow.H) against the closed forms
// of Douville, Royer and Mahfouf (1995, "DRM95") Sec. 2.1: the cover fraction (Eq. 7), the
// albedo (Eq. 8), the roughness length (Eqs. 9-10), the mass balance (Eq. 6) and the melt
// (Eq. 12); then the liquid/frozen split of the surface precipitation, and the state class
// with the hydrology.

namespace {
using amrex::Real;
constexpr Real tol = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);
constexpr Real t00 = Real(273.16);     // DRM95 Eq. (12)
constexpr Real l_f = Real(3.337e5);    // ERF's latent heat of fusion [J/kg]

// amrex::Abort throws instead of ending the process, for the life of the object.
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
    bool m_saved;
};

ForceRestoreSnowParams base ()
{
    ForceRestoreSnowParams p;
    p.w_crn = Real(10.0);
    p.albedo = Real(0.70);
    p.c_s = Real(2.0e4);
    return p;
}
}

TEST(ForceRestoreSnow, ConstantsAreThePapersAndERFs)
{
    EXPECT_EQ(force_restore_snow_t_melt, t00);
    EXPECT_EQ(lat_ice, l_f);
    const ForceRestoreSnowParams p{};
    EXPECT_EQ(p.w_crn, Real(10.0));    // DRM95: W_crn = 10 mm
    EXPECT_EQ(p.albedo, Real(0.70));   // DRM95: alpha_n = 0.70
    RadChoice rc;
    EXPECT_FALSE(rc.seb_snow_enable);
    EXPECT_EQ(rc.seb_snow_critical_swe_kg_m2, Real(10.0));
    EXPECT_EQ(rc.seb_snow_albedo, Real(0.70));
    EXPECT_EQ(rc.seb_snow_initial_swe_kg_m2, Real(0.0));
    // DRM95 Eqs. (9)-(10): z_0n = 1e-3 m, beta = 0.408; off by default.
    EXPECT_EQ(p.z0n, Real(1.0e-3));
    EXPECT_EQ(force_restore_snow_beta, Real(0.408));
    EXPECT_EQ(CONST_GRAV, Real(9.81));
    EXPECT_FALSE(rc.seb_snow_roughness);
    EXPECT_EQ(rc.seb_snow_roughness_length_m, Real(1.0e-3));
    rc.seb_snow_roughness_length_m = Real(2.0e-3);
    EXPECT_EQ(ForceRestoreSnow::params(rc).z0n, Real(2.0e-3));
}

TEST(ForceRestoreSnow, CoverFractionIsEq7)
{
    // p_ng = W_n / (W_n + W_crn)
    EXPECT_NEAR(force_restore_snow_fraction(Real(10.0), Real(10.0)), Real(0.5), tol);
    EXPECT_NEAR(force_restore_snow_fraction(Real(30.0), Real(10.0)), Real(0.75), tol);
    EXPECT_NEAR(force_restore_snow_fraction(Real(2.0), Real(8.0)), Real(0.2), tol);
    EXPECT_EQ(force_restore_snow_fraction(Real(0.0), Real(10.0)), Real(0.0));
    EXPECT_EQ(force_restore_snow_fraction(Real(-1.0), Real(10.0)), Real(0.0));
    EXPECT_EQ(force_restore_snow_fraction(std::numeric_limits<Real>::quiet_NaN(), Real(10.0)),
              Real(0.0));
    EXPECT_EQ(force_restore_snow_fraction(std::numeric_limits<Real>::infinity(), Real(10.0)),
              Real(0.0));
}

TEST(ForceRestoreSnow, AlbedoIsEq8ForBareGround)
{
    const ForceRestoreSnowParams prm = base();
    // (1 - p_ng) alpha_g + p_ng alpha_n: p_ng = 0.5 -> 0.5 * 0.2 + 0.5 * 0.7.
    EXPECT_NEAR(force_restore_snow_albedo(Real(0.2), Real(10.0), prm), Real(0.45), tol);
    // p_ng = 0.75 -> 0.25 * 0.2 + 0.75 * 0.7.
    EXPECT_NEAR(force_restore_snow_albedo(Real(0.2), Real(30.0), prm), Real(0.575), tol);
    // No snow: the ground's albedo, bit for bit.
    EXPECT_EQ(force_restore_snow_albedo(Real(0.2), Real(0.0), prm), Real(0.2));
}

TEST(ForceRestoreSnow, AlbedoIsEq8WithVegetation)
{
    const ForceRestoreSnowParams prm = base();
    // DRM95 Eq. (8): (1 - veg)(1 - p_ng) alpha_g + p_ng alpha_n + veg (1 - p_ng) alpha_v, with
    // veg = 0.6, alpha_g = 0.25, alpha_v = 0.15 and p_ng = 0.75 (W_n = 30):
    //   0.4 * 0.25 * 0.25 + 0.75 * 0.7 + 0.6 * 0.25 * 0.15 = 0.5725.
    // The balance holds the snow-free albedo of the column, 0.4 * 0.25 + 0.6 * 0.15 = 0.19.
    const Real veg = Real(0.6), alpha_g = Real(0.25), alpha_v = Real(0.15);
    const Real snow_free = (Real(1.0) - veg) * alpha_g + veg * alpha_v;
    EXPECT_NEAR(snow_free, Real(0.19), tol);
    EXPECT_NEAR(force_restore_snow_albedo(snow_free, Real(30.0), prm), Real(0.5725), tol);
    // Deep snow covers the canopy in this scheme: the albedo tends to the snow's.
    EXPECT_NEAR(force_restore_snow_albedo(snow_free, Real(1.0e7), prm), Real(0.70), Real(1.0e-5));
}

TEST(ForceRestoreSnow, RoughnessFractionIsEq10)
{
    // p_nz0 = W_n / (W_n + W_crn + beta g z_0), beta g = 0.408 * 9.81 = 4.00248.
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-13) : Real(1.0e-6);
    EXPECT_NEAR(force_restore_snow_roughness_fraction(Real(10.0), Real(10.0), Real(0.1)),
                Real(0.4901901192573737), rtol);
    EXPECT_NEAR(force_restore_snow_roughness_fraction(Real(50.0), Real(10.0), Real(1.0)),
                Real(0.7812197277355502), rtol);
    // On a surface with no roughness it is the cover fraction of Eq. (7).
    EXPECT_EQ(force_restore_snow_roughness_fraction(Real(30.0), Real(10.0), Real(0.0)),
              force_restore_snow_fraction(Real(30.0), Real(10.0)));
    // A rougher surface needs more snow: the fraction falls with z_0.
    EXPECT_LT(force_restore_snow_roughness_fraction(Real(10.0), Real(10.0), Real(1.0)),
              force_restore_snow_roughness_fraction(Real(10.0), Real(10.0), Real(0.1)));
    // No snow, or a W_n that is not a snow amount: none.
    EXPECT_EQ(force_restore_snow_roughness_fraction(Real(0.0), Real(10.0), Real(0.1)), Real(0.0));
    EXPECT_EQ(force_restore_snow_roughness_fraction(Real(-1.0), Real(10.0), Real(0.1)), Real(0.0));
    EXPECT_EQ(force_restore_snow_roughness_fraction(std::numeric_limits<Real>::quiet_NaN(),
                                                    Real(10.0), Real(0.1)), Real(0.0));
    EXPECT_EQ(force_restore_snow_roughness_fraction(std::numeric_limits<Real>::infinity(),
                                                    Real(10.0), Real(0.1)), Real(0.0));
}

TEST(ForceRestoreSnow, RoughnessIsEq9)
{
    const ForceRestoreSnowParams prm = base();
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-13) : Real(1.0e-6);
    // z_0t = (1 - p_nz0) z_0 + p_nz0 z_0n with z_0n = 1e-3 m.
    // Grass, z_0 = 0.1 m, W_n = 10: p_nz0 = 0.49019..., z_0t = 0.05147... m.
    EXPECT_NEAR(force_restore_snow_roughness(Real(0.1), Real(10.0), prm),
                Real(0.05147117819352001), rtol);
    // Forest, z_0 = 1 m, W_n = 50: p_nz0 = 0.78121..., z_0t = 0.21956... m.
    EXPECT_NEAR(force_restore_snow_roughness(Real(1.0), Real(50.0), prm),
                Real(0.2195614919921854), rtol);
    // The same 50 kg/m^2 smooths the grass more than the forest.
    EXPECT_NEAR(force_restore_snow_roughness(Real(0.1), Real(50.0), prm),
                Real(0.018046694112911585), rtol);
    // No snow: the snow-free roughness, bit for bit.
    EXPECT_EQ(force_restore_snow_roughness(Real(0.1), Real(0.0), prm), Real(0.1));
    EXPECT_EQ(force_restore_snow_roughness(Real(0.1), Real(-3.0), prm), Real(0.1));
    // Between z_0n and z_0, falling as the snow deepens, toward z_0n.
    Real last = Real(0.1);
    for (const Real w : {Real(1.0), Real(10.0), Real(100.0), Real(1.0e4)}) {
        const Real z = force_restore_snow_roughness(Real(0.1), w, prm);
        EXPECT_LT(z, last);
        EXPECT_GT(z, prm.z0n);
        last = z;
    }
    EXPECT_NEAR(force_restore_snow_roughness(Real(0.1), Real(1.0e9), prm), prm.z0n, Real(1.0e-7));
    // A surface smoother than the snow is roughened toward z_0n (Eq. 9 as written):
    // z_0 = 1e-4 m, W_n = 10 -> 5.4999e-4 m.
    EXPECT_NEAR(force_restore_snow_roughness(Real(1.0e-4), Real(10.0), prm),
                Real(0.0005499909946002198), rtol);
    // The snow roughness length is the parameter's.
    ForceRestoreSnowParams rough = prm;
    rough.z0n = Real(0.01);
    const Real p = force_restore_snow_roughness_fraction(Real(10.0), Real(10.0), Real(0.1));
    EXPECT_NEAR(force_restore_snow_roughness(Real(0.1), Real(10.0), rough),
                (Real(1.0) - p) * Real(0.1) + p * Real(0.01), rtol);
}

TEST(ForceRestoreSnow, StateRoughnessBlendsLandColumnsAndLeavesWaterMarkers)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_snow_roughness = true;
    rc.seb_snow_initial_swe_kg_m2 = Real(10.0);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    ForceRestoreSnow snow;
    snow.resize(2);
    snow.define_level(0, rc, ba2d, dm, IntVect(1, 1, 0));
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    const Box land(IntVect(0, 0, 0), IntVect(1, 3, 0)), water(IntVect(2, 0, 0), IntVect(3, 3, 0));
    const Box i0(IntVect(0, 0, 0), IntVect(0, 3, 0)), i1(IntVect(1, 0, 0), IntVect(1, 3, 0));
    // The snow differs from column to column: 10 kg/m^2 at i = 0, 50 at i = 1. Set with
    // setVal: a device lambda cannot sit in a gtest TEST body under CUDA.
    snow.swe(0)->setVal(Real(10.0));
    snow.swe(0)->setVal(Real(50.0), i1, 0, 1);
    MultiFab z0(ba2d, dm, 1, 0);
    z0.setVal(Real(0.1), land, 0, 1);
    z0.setVal(Real(-1.0), water, 0, 1);
    snow.apply_roughness(0, z0, prm);
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-13) : Real(1.0e-6);
    EXPECT_NEAR(z0.min(i0, 0), Real(0.05147117819352001), rtol);
    EXPECT_NEAR(z0.max(i0, 0), Real(0.05147117819352001), rtol);
    EXPECT_NEAR(z0.min(i1, 0), Real(0.018046694112911585), rtol);
    EXPECT_NEAR(z0.max(i1, 0), Real(0.018046694112911585), rtol);
    // A water column's marker is left as it is, whatever snow the state holds there.
    EXPECT_EQ(z0.min(water, 0), Real(-1.0));
    EXPECT_EQ(z0.max(water, 0), Real(-1.0));
    // A level without the snow layer: nothing is written.
    MultiFab z1(ba2d, dm, 1, 0);
    z1.setVal(Real(0.1));
    snow.apply_roughness(1, z1, prm);
    EXPECT_EQ(z1.min(0), Real(0.1));
    EXPECT_EQ(z1.max(0), Real(0.1));
    // A roughness on other grids is refused.
    {
        ScopedThrowOnAbort guard;
        const BoxArray other(Box(IntVect(0, 0, 0), IntVect(7, 3, 0)));
        MultiFab zo(other, DistributionMapping(other), 1, 0);
        zo.setVal(Real(0.1));
        EXPECT_ANY_THROW(snow.apply_roughness(0, zo, prm));
    }
}

TEST(ForceRestoreSnow, SnowfallBuildsTheSnowBelowFreezing)
{
    const ForceRestoreSnowParams prm = base();
    Real w = Real(1.0), ts = Real(260.0);
    const auto f = force_restore_snow_step(w, ts, Real(1.0e-3), Real(0.0), Real(60.0), prm);
    EXPECT_NEAR(f.snowfall, Real(0.06), tol);
    EXPECT_EQ(f.sublimation, Real(0.0));
    EXPECT_EQ(f.melt, Real(0.0));
    EXPECT_NEAR(w, Real(1.06), tol);
    EXPECT_EQ(ts, Real(260.0));
}

TEST(ForceRestoreSnow, PartialMeltIsEq12AndHoldsTheMeltingPoint)
{
    const ForceRestoreSnowParams prm = base();
    // T_s* = T_00 + 1 K: F_n dt = (T_s* - T_00) / (C_t L_f) = C_s * 1 / L_f.
    Real w = Real(5.0), ts = t00 + Real(1.0);
    const auto f = force_restore_snow_step(w, ts, Real(0.0), Real(0.0), Real(60.0), prm);
    const Real expected = Real(2.0e4) / l_f;   // 0.0599341... kg/m^2
    EXPECT_NEAR(f.melt, expected, Real(100.0) * tol);
    EXPECT_NEAR(f.melt, Real(0.059934), Real(1.0e-6));
    EXPECT_NEAR(w, Real(5.0) - expected, Real(100.0) * tol);
    EXPECT_EQ(ts, t00);
}

TEST(ForceRestoreSnow, FullMeltLeavesTheRestOfTheHeatInTheSurface)
{
    const ForceRestoreSnowParams prm = base();
    // 0.01 kg/m^2 of snow needs L_f * 0.01 = 3337 J/m^2: 0.16685 K of the surface's 2 K.
    Real w = Real(0.01), ts = t00 + Real(2.0);
    const auto f = force_restore_snow_step(w, ts, Real(0.0), Real(0.0), Real(60.0), prm);
    EXPECT_NEAR(f.melt, Real(0.01), tol);
    EXPECT_EQ(w, Real(0.0));
    EXPECT_NEAR(ts, t00 + Real(2.0) - Real(0.16685), sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-3));
    EXPECT_GT(ts, t00);
}

TEST(ForceRestoreSnow, MeltHeatEqualsTheSurfaceCooling)
{
    const ForceRestoreSnowParams prm = base();
    for (const Real w0 : {Real(0.001), Real(0.05), Real(0.3), Real(40.0)}) {
        for (const Real excess : {Real(0.01), Real(0.5), Real(4.0)}) {
            Real w = w0, ts = t00 + excess;
            const auto f = force_restore_snow_step(w, ts, Real(0.0), Real(0.0), Real(10.0), prm);
            EXPECT_NEAR(prm.c_s * (t00 + excess - ts), l_f * f.melt,
                        Real(1.0e-6) * prm.c_s * excess + Real(1.0e3) * tol
                        // T_s near 273 K resolves 8 eps T_00: 3e-4 K in single precision.
                        + prm.c_s * Real(8.0) * std::numeric_limits<Real>::epsilon() * t00);
            EXPECT_GE(ts, t00);
            // While snow remains the surface is at T_00, up to the heat of the round-off
            // of W_n, which stays in T_s.
            EXPECT_TRUE(w == Real(0.0) ||
                        ts - t00 <= (sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-3)));
        }
    }
}

TEST(ForceRestoreSnow, NoMeltAtOrBelowTheMeltingPointOrWithoutSnow)
{
    const ForceRestoreSnowParams prm = base();
    Real w = Real(5.0), ts = t00;
    auto f = force_restore_snow_step(w, ts, Real(0.0), Real(0.0), Real(60.0), prm);
    EXPECT_EQ(f.melt, Real(0.0));
    EXPECT_EQ(w, Real(5.0));
    EXPECT_EQ(ts, t00);
    // No snow: the step changes nothing, at any temperature.
    w = Real(0.0); ts = Real(300.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(60.0), prm);
    EXPECT_EQ(f.snowfall, Real(0.0));
    EXPECT_EQ(f.sublimation, Real(0.0));
    EXPECT_EQ(f.melt, Real(0.0));
    EXPECT_EQ(w, Real(0.0));
    EXPECT_EQ(ts, Real(300.0));
}

TEST(ForceRestoreSnow, SublimationIsTheCoveredFractionOfTheEvaporation)
{
    const ForceRestoreSnowParams prm = base();
    // p_ng = 0.5 at W_n = W_crn: E_n dt = 0.5 * 1e-4 * 100.
    Real w = Real(10.0), ts = Real(265.0);
    auto f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    EXPECT_NEAR(f.sublimation, Real(0.005), tol);
    EXPECT_NEAR(w, Real(9.995), Real(10.0) * tol);
    // At most the snow there is: p_ng = 1/3, E dt = 100 kg/m^2.
    w = Real(5.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0), Real(100.0), prm);
    EXPECT_NEAR(f.sublimation, Real(5.0), tol);
    EXPECT_EQ(w, Real(0.0));
    // A downward flux (frost) stays with the soil; a non-finite one does nothing.
    w = Real(5.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(-1.0e-4), Real(100.0), prm);
    EXPECT_EQ(f.sublimation, Real(0.0));
    EXPECT_EQ(w, Real(5.0));
    f = force_restore_snow_step(w, ts, std::numeric_limits<Real>::quiet_NaN(),
                                std::numeric_limits<Real>::quiet_NaN(), Real(100.0), prm);
    EXPECT_EQ(f.snowfall, Real(0.0));
    EXPECT_EQ(f.sublimation, Real(0.0));
    EXPECT_EQ(w, Real(5.0));
}

// Motivation: snow that sublimates takes L_s = L_v + L_f per unit mass; the balance's
// latent heat flux has taken L_v, so the step must take L_f E_n dt from the surface.
TEST(ForceRestoreSnow, SublimationTakesTheHeatOfFusionFromTheSurface)
{
    const ForceRestoreSnowParams prm = base();
    // p_ng = 0.5 at W_n = W_crn: E_n dt = 0.5 * 1e-4 * 100 = 0.005 kg/m^2, and
    // L_f E_n dt / C_s = 3.337e5 * 0.005 / 2e4 = 0.083425 K.
    Real w = Real(10.0), ts = Real(265.0);
    auto f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    const Real loose = sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-4);
    EXPECT_NEAR(f.sublimation_cooling, Real(0.083425), loose);
    EXPECT_NEAR(ts, Real(265.0) - Real(0.083425), loose);
    // In J/m^2; in single precision one ulp of T_s (3e-5 K) is 0.6 J/m^2.
    EXPECT_NEAR(prm.c_s * f.sublimation_cooling, l_f * f.sublimation,
                sizeof(Real) == 8 ? Real(1.0e-4) : Real(2.0));
    EXPECT_EQ(f.melt, Real(0.0));
    // No sublimation, no cooling: a downward flux, no evaporation, and no snow.
    w = Real(10.0); ts = Real(265.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(-1.0e-4), Real(100.0), prm);
    EXPECT_EQ(f.sublimation_cooling, Real(0.0));
    EXPECT_EQ(ts, Real(265.0));
    f = force_restore_snow_step(w, ts, Real(1.0e-3), Real(0.0), Real(100.0), prm);
    EXPECT_EQ(f.sublimation_cooling, Real(0.0));
    EXPECT_EQ(ts, Real(265.0));
    w = Real(0.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    EXPECT_EQ(f.sublimation_cooling, Real(0.0));
    EXPECT_EQ(ts, Real(265.0));
}

// Motivation: the heat of sublimation comes before the melt, so an estimate just above
// the melting point that the sublimation takes below it melts nothing, and one that stays
// above it melts with what is left: the surface's heat loss is L_f (E_n dt + F_n dt).
TEST(ForceRestoreSnow, TheMeltActsOnTheTemperatureTheSublimationLeaves)
{
    const ForceRestoreSnowParams prm = base();
    const Real loose = sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-3);
    // 0.05 K above T_00, cooled by 0.083425 K: below T_00, no melt.
    Real w = Real(10.0), ts = t00 + Real(0.05);
    auto f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    EXPECT_EQ(f.melt, Real(0.0));
    EXPECT_NEAR(ts, t00 + Real(0.05) - Real(0.083425), loose);
    EXPECT_LT(ts, t00);
    // 1 K above T_00: the melt takes the 0.916575 K the sublimation left,
    // F_n dt = 2e4 * 0.916575 / 3.337e5 = 0.0549341 kg/m^2, and the surface is at T_00.
    w = Real(10.0); ts = t00 + Real(1.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    EXPECT_NEAR(f.melt, Real(0.0549341), sizeof(Real) == 8 ? Real(1.0e-6) : Real(1.0e-5));
    EXPECT_NEAR(ts, t00, loose);
    EXPECT_NEAR(prm.c_s * Real(1.0), l_f * (f.sublimation + f.melt),
                sizeof(Real) == 8 ? Real(1.0e-6) : Real(20.0));
}

// Motivation: the heat of sublimation must not take T_s below the balance's lower bound,
// and must leave alone an estimate that is already below it.
TEST(ForceRestoreSnow, SublimationCoolingStopsAtTheLowerBound)
{
    ForceRestoreSnowParams prm = base();
    prm.t_min = Real(264.95);
    const Real loose = sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-4);
    Real w = Real(10.0), ts = Real(265.0);
    auto f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    EXPECT_EQ(ts, Real(264.95));
    EXPECT_NEAR(f.sublimation_cooling, Real(0.05), loose);
    EXPECT_NEAR(f.sublimation, Real(0.005), tol);   // the snow still sublimates
    w = Real(10.0); ts = Real(264.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    EXPECT_EQ(ts, Real(264.0));
    EXPECT_EQ(f.sublimation_cooling, Real(0.0));
    // Without a bound (the default of the parameters) the whole heat is taken.
    const ForceRestoreSnowParams unbounded = base();
    w = Real(10.0); ts = Real(265.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), unbounded);
    EXPECT_NEAR(f.sublimation_cooling, Real(0.083425), sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-4));
}

TEST(ForceRestoreSnow, ColumnBudgetClosesEq6)
{
    const ForceRestoreSnowParams prm = base();
    Real w = Real(0.0), ts = Real(268.0);
    Real snowfall = Real(0.0), sublimation = Real(0.0), melt = Real(0.0);
    for (int n = 0; n < 400; ++n) {
        // Snow for the first half with a cold surface, then a warm surface melting it.
        const Real p = (n < 200) ? Real(2.0e-3) * (Real(1.0) + std::sin(Real(0.1) * Real(n))) : Real(0.0);
        const Real e = Real(2.0e-5) * std::cos(Real(0.05) * Real(n));
        ts = (n < 200) ? Real(268.0) : t00 + Real(0.4);
        const Real w_old = w;
        const auto f = force_restore_snow_step(w, ts, p, e, Real(30.0), prm);
        EXPECT_NEAR(w - w_old, f.snowfall - f.sublimation - f.melt, Real(100.0) * tol);
        EXPECT_GE(w, Real(0.0));
        EXPECT_GE(f.sublimation, Real(0.0));
        EXPECT_GE(f.melt, Real(0.0));
        snowfall += f.snowfall; sublimation += f.sublimation; melt += f.melt;
    }
    EXPECT_GT(snowfall, Real(10.0));
    EXPECT_GT(melt, Real(1.0));
    EXPECT_NEAR(w, snowfall - sublimation - melt, Real(1.0e4) * tol);
}

TEST(ForceRestoreSnow, StepReportsWhatTheSnowActuallyChangedBy)
{
    const ForceRestoreSnowParams prm = base();
    // A negative W_n (a corrupt state the driver refuses) must not sublimate a negative
    // amount, which would take water from the soil.
    {
        Real w = Real(-1.0), t = Real(280.0);
        const ForceRestoreSnowFluxes f = force_restore_snow_step(w, t, Real(0.0), Real(1.0e-4),
                                                                 Real(1.0), prm);
        EXPECT_EQ(f.sublimation, Real(0.0));
        EXPECT_EQ(f.melt, Real(0.0));
        EXPECT_EQ(w, Real(-1.0));
        EXPECT_EQ(t, Real(280.0));
    }
    // A melt far below the resolution of a deep pack: W_n cannot take it, so no melt is
    // reported (no water for the soil) and its heat stays in T_s. The potential is
    // C_s (T - T_00) / L_f with T one representable step above T_00.
    {
        const Real t0 = std::nextafter(force_restore_snow_t_melt, Real(300.0));
        const Real w0 = Real(1.0e12);
        Real w = w0, t = t0;
        const ForceRestoreSnowFluxes f = force_restore_snow_step(w, t, Real(0.0), Real(0.0),
                                                                 Real(1.0), prm);
        EXPECT_EQ(w, w0);
        EXPECT_EQ(f.melt, Real(0.0));
        EXPECT_EQ(t, t0);
    }
    // The reported terms are the changes of W_n, exactly.
    {
        Real w = Real(50.0), t = Real(275.0);
        const ForceRestoreSnowFluxes f = force_restore_snow_step(w, t, Real(1.0e-3), Real(1.0e-4),
                                                                 Real(1.0), prm);
        EXPECT_GT(f.melt, Real(0.0));
        EXPECT_NEAR(w - Real(50.0), f.snowfall - f.sublimation - f.melt, Real(100.0) * tol);
        EXPECT_NEAR(t, force_restore_snow_t_melt, Real(1.0e3) * tol);
        EXPECT_GE(t, force_restore_snow_t_melt);
    }
}

TEST(ForceRestoreSnow, LiquidAndFrozenSplitTheAccumulation)
{
    using namespace amrex;
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab total(ba3d, dm, 1, 0), rain(ba3d, dm, 1, 0), snow(ba3d, dm, 1, 0);
    MultiFab graupel(ba3d, dm, 1, 0), hail(ba3d, dm, 1, 0);
    total.setVal(10.0); rain.setVal(4.0); snow.setVal(3.0); graupel.setVal(2.0); hail.setVal(1.0);
    MultiFab out(ba2d, dm, 1, 0);

    // A scheme whose total holds more than its species (Morrison's also counts the cloud
    // water and ice that fell out; here total 10, rain 4, frozen 5): Liquid is the total
    // minus the frozen part, so that Liquid + Frozen is the Total the hydrology takes
    // without the snow layer.
    SurfacePrecipAccumulationSources src;
    src.total.accum = &total; src.rain.accum = &rain; src.snow.accum = &snow;
    src.graupel.accum = &graupel; src.hail.accum = &hail;
    src.snow.native_to_kg_m2 = Real(2.0);   // a native unit of 2 kg/m^2
    snow.setVal(1.0);
    surface_precip_accum_k0(out, src, 0, SurfacePrecipPhase::Frozen);
    EXPECT_NEAR(out.min(0), Real(5.0), tol);   // 2 * 1 + 2 + 1
    EXPECT_NEAR(out.max(0), Real(5.0), tol);
    surface_precip_accum_k0(out, src, 0, SurfacePrecipPhase::Liquid);
    EXPECT_NEAR(out.min(0), Real(5.0), tol);   // 10 - 5, not the rain slot's 4
    EXPECT_NEAR(out.max(0), Real(5.0), tol);
    snow.setVal(3.0);
    surface_precip_accum_k0(out, src, 0, SurfacePrecipPhase::Total);
    EXPECT_NEAR(out.min(0), Real(10.0), tol);
    surface_precip_accum_k0(out, src, 0);
    EXPECT_NEAR(out.max(0), Real(10.0), tol);

    // No total (SAM): Liquid is the rain slot.
    {
        SurfacePrecipAccumulationSources species = src;
        species.total.accum = nullptr;
        surface_precip_accum_k0(out, species, 0, SurfacePrecipPhase::Liquid);
        EXPECT_EQ(out.min(0), Real(4.0));
        EXPECT_EQ(out.max(0), Real(4.0));
    }

    // A total and frozen species but no rain slot: rain = total - frozen.
    src.rain.accum = nullptr; src.snow.native_to_kg_m2 = Real(1.0);
    surface_precip_accum_k0(out, src, 0, SurfacePrecipPhase::Liquid);
    EXPECT_NEAR(out.min(0), Real(4.0), tol);   // 10 - (3 + 2 + 1)
    // The accumulation is not bounded at zero: a bound there would change the difference
    // of two accumulations, which is what a step takes (see the test below).
    total.setVal(5.0);
    surface_precip_accum_k0(out, src, 0, SurfacePrecipPhase::Liquid);
    EXPECT_NEAR(out.min(0), Real(-1.0), tol);
    EXPECT_NEAR(out.max(0), Real(-1.0), tol);

    // Both parts from one pass: the same values, in components 0 and 1.
    MultiFab both(ba2d, dm, 2, 0);
    surface_precip_liquid_frozen_accum_k0(both, src, 0);
    EXPECT_NEAR(both.min(0), Real(-1.0), tol);
    EXPECT_NEAR(both.max(0), Real(-1.0), tol);
    EXPECT_NEAR(both.min(1), Real(6.0), tol);
    EXPECT_NEAR(both.max(1), Real(6.0), tol);

    // A warm-rain scheme (Kessler): rain only; nothing frozen, liquid = total.
    SurfacePrecipAccumulationSources warm;
    warm.rain.accum = &rain;
    surface_precip_accum_k0(out, warm, 0, SurfacePrecipPhase::Frozen);
    EXPECT_EQ(out.max(0), Real(0.0));
    surface_precip_accum_k0(out, warm, 0, SurfacePrecipPhase::Liquid);
    EXPECT_EQ(out.min(0), Real(4.0));
    surface_precip_accum_k0(out, warm, 0, SurfacePrecipPhase::Total);
    EXPECT_EQ(out.min(0), Real(4.0));
}

TEST(ForceRestoreSnow, StateTakesSnowfallMeltsAndHandsTheSoilItsWater)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    rc.seb_snow_initial_swe_kg_m2 = Real(2.0);
    rc.seb_surface_heat_capacity = Real(2.0e4);
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab rain(ba3d, dm, 1, 0), snowacc(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.rain.accum = &rain; src.snow.accum = &snowacc;

    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(1, 1, 0));
    ASSERT_TRUE(snow.defined(0));
    EXPECT_EQ(snow.swe(0)->min(0), Real(2.0));
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    EXPECT_EQ(prm.c_s, Real(2.0e4));

    ForceRestoreHydrology hydro;
    hydro.resize(1);
    hydro.define_level(0, rc, ba2d, dm, IntVect(0));
    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);
    ASSERT_TRUE(precip.split());
    EXPECT_EQ(precip.rate(0)->nComp(), 2);

    MultiFab t_s(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_deep(ba2d, dm, 1, 0);
    MultiFab t_deep(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0), foot(ba2d, dm, 1, 0);
    t_s.setVal(t00 + 1.0); q_s.setVal(0.1); q_deep.setVal(0.1); t_deep.setVal(270.0);
    lh.setVal(0.0); foot.setVal(0.0);
    // One building footprint cell.
    for (MFIter mfi(foot); mfi.isValid(); ++mfi) { foot.array(mfi)(1, 2, 0) = Real(1.0); }

    // One 10 s step: 0.5 kg/m^2 of snow and 0.3 kg/m^2 of rain.
    rain.setVal(1.0); snowacc.setVal(4.0);
    precip.begin_step(0, src, 0);
    rain.setVal(1.3); snowacc.setVal(4.5);
    precip.end_step(0, src, 0, Real(10.0));
    // The hydrology's rain is the liquid part only; the snow layer's is the frozen part.
    EXPECT_NEAR(precip.rate(0)->min(ForceRestorePrecipRate::Rain), Real(0.03), tol);
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Rain), Real(0.03), tol);
    EXPECT_NEAR(precip.rate(0)->min(ForceRestorePrecipRate::Frozen), Real(0.05), tol);
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Frozen), Real(0.05), tol);

    // Before the first step the footprint still holds the initial snow, and the albedo
    // must not see it: no snow lies on a building.
    {
        MultiFab alb0(ba2d, dm, 1, 0);
        alb0.setVal(0.2);
        snow.apply_albedo(0, alb0, prm, &foot);
        for (MFIter mfi(alb0); mfi.isValid(); ++mfi) {
            const auto a = alb0.const_array(mfi);
            EXPECT_EQ(snow.swe(0)->const_array(mfi)(1, 2, 0), Real(2.0));
            EXPECT_EQ(a(1, 2, 0), Real(0.2));
            // An open column: p_ng = 2 / 12.
            EXPECT_NEAR(a(0, 0, 0), Real(0.2) + (Real(0.7) - Real(0.2)) / Real(6.0), tol);
        }
    }

    Real ts_sum = 0.0, ts_max = 0.0;
    const auto ss = snow.step(0, t_s, lh, &foot, Real(10.0), prm, precip.frozen(0, Real(10.0)),
                              ts_sum, ts_max);
    EXPECT_EQ(ss.bad_columns, Long(0));
    const Real melt = Real(2.0e4) / l_f;   // Eq. 12 with a 1 K excess
    EXPECT_EQ(ss.columns, Long(15));
    EXPECT_NEAR(ss.snowfall, Real(15.0 * 0.5), Real(100.0) * tol);
    EXPECT_NEAR(ss.melt, Real(15.0) * melt, Real(100.0) * tol);
    EXPECT_LE(ss.max_residual, Real(100.0) * tol);
    EXPECT_NEAR(ts_sum, Real(15.0) * t00, Real(1.0e4) * tol);
    EXPECT_NEAR(ts_max, t00, tol);
    for (MFIter mfi(t_s); mfi.isValid(); ++mfi) {
        const auto ts = t_s.const_array(mfi);
        const auto w = snow.swe(0)->const_array(mfi);
        const auto out = snow.soil_water(0)->const_array(mfi);
        const auto tot = snow.totals(0)->const_array(mfi);
        // The footprint keeps its temperature, loses its initial snow and hands the soil
        // nothing.
        EXPECT_EQ(ts(1, 2, 0), t00 + Real(1.0));
        EXPECT_EQ(w(1, 2, 0), Real(0.0));
        EXPECT_EQ(out(1, 2, 0), Real(0.0));
        EXPECT_EQ(tot(1, 2, 0, ForceRestoreSnow::Snowfall), Real(0.0));
        // An open column: snow held at the melting point.
        EXPECT_NEAR(ts(0, 0, 0), t00, Real(1.0e3) * tol);
        EXPECT_GE(ts(0, 0, 0), t00);
        EXPECT_NEAR(w(0, 0, 0), Real(2.5) - melt, Real(100.0) * tol);
        EXPECT_NEAR(out(0, 0, 0), melt, Real(100.0) * tol);
        EXPECT_NEAR(tot(0, 0, 0, ForceRestoreSnow::Snowfall), Real(0.5), Real(100.0) * tol);
        EXPECT_NEAR(tot(0, 0, 0, ForceRestoreSnow::Melt), melt, Real(100.0) * tol);
    }

    // The hydrology takes the rain and the melt water; its Rain total counts the rain only.
    ForceRestoreHydrologyParams hp = ForceRestoreHydrology::params(rc);
    hp.rain = true; hp.d_s = Real(0.1); hp.w_sat = Real(0.45); hp.q_max = Real(1.0);
    // The soil takes the snow layer's water only with prm.rain: without it the step stops
    // instead of dropping the water.
    {
        ForceRestoreHydrologyParams dry = hp;
        dry.rain = false;
        ScopedThrowOnAbort throw_on_abort;
        EXPECT_THROW(hydro.step(0, t_s, q_s, q_deep, t_deep, lh, &foot, Real(10.0), dry,
                                precip.rain(0, Real(10.0)), snow.soil_water(0)),
                     amrex::RuntimeError);
    }
    hydro.step(0, t_s, q_s, q_deep, t_deep, lh, &foot, Real(10.0), hp, precip.rain(0, Real(10.0)),
               snow.soil_water(0));
    precip.mark_used(0);
    for (MFIter mfi(q_s); mfi.isValid(); ++mfi) {
        const auto q = q_s.const_array(mfi);
        const auto tot = hydro.totals(0)->const_array(mfi);
        // (0.3 + melt) kg/m^2 into a 0.1 m layer: 1 kg/m^2 is 1e-3 m of water.
        EXPECT_NEAR(q(0, 0, 0), Real(0.1) + (Real(0.3) + melt) * Real(1.0e-2), Real(100.0) * tol);
        EXPECT_NEAR(tot(0, 0, 0, ForceRestoreHydrology::Rain), Real(0.3), Real(100.0) * tol);
        EXPECT_EQ(q(1, 2, 0), Real(0.1));
    }

    // The albedo of a column with snow (Eq. 8), on valid cells; the ghost cells keep the
    // snow-free value.
    MultiFab alb(ba2d, dm, 1, IntVect(1, 1, 0));
    alb.setVal(0.2);
    snow.swe(0)->setVal(Real(10.0), 0, 1, IntVect(1, 1, 0));
    snow.apply_albedo(0, alb, prm);
    for (MFIter mfi(alb); mfi.isValid(); ++mfi) {
        const auto a = alb.const_array(mfi);
        const Box vbx = mfi.validbox();
        EXPECT_EQ(vbx.numPts(), Long(16));
        for (int j = vbx.smallEnd(1); j <= vbx.bigEnd(1); ++j) {
            for (int i = vbx.smallEnd(0); i <= vbx.bigEnd(0); ++i) {
                EXPECT_NEAR(a(i, j, 0), Real(0.45), tol);
            }
        }
        EXPECT_EQ(a(-1, 0, 0), Real(0.2));
        EXPECT_EQ(a(4, 4, 0), Real(0.2));
    }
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

// With a land mask the snow layer is kept on land columns only. A water column (mask 0)
// keeps its temperature, loses its initial snow at the first step, hands the soil nothing,
// books no snowfall, is not counted, and the albedo there is the snow-free one before and
// after that step. 4 x 4 columns, water where i >= 2; a building's column (mask 2) is land.
// 2 kg/m^2 of snow at 1 K above the melting point with C_s = 2e4 J/m^2/K: Eq. 12 melts
// C_s / L_f, and 0.5 kg/m^2 of snow falls in the 10 s step.
TEST(ForceRestoreSnow, WaterColumnsAreLeftOut)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    rc.seb_snow_initial_swe_kg_m2 = Real(2.0);
    rc.seb_surface_heat_capacity = Real(2.0e4);
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab rain(ba3d, dm, 1, 0), snowacc(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.rain.accum = &rain; src.snow.accum = &snowacc;

    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(1, 1, 0));
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);

    MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    t_s.setVal(t00 + 1.0); lh.setVal(0.0);
    iMultiFab mask(ba2d, dm, 1, 0);
    fill_water_east_mask(mask);
    const Box land(IntVect(0, 0, 0), IntVect(1, 3, 0)), water(IntVect(2, 0, 0), IntVect(3, 3, 0));

    rain.setVal(0.0); snowacc.setVal(4.0);
    precip.begin_step(0, src, 0);
    snowacc.setVal(4.5);
    precip.end_step(0, src, 0, Real(10.0));

    // Before the first step the water columns still hold the initial snow; the albedo does
    // not see it. On land: p_ng = 2 / 12.
    const Real albedo_snow = Real(0.2) + (Real(0.7) - Real(0.2)) / Real(6.0);
    {
        MultiFab alb(ba2d, dm, 1, 0);
        alb.setVal(0.2);
        snow.apply_albedo(0, alb, prm, nullptr, &mask);
        EXPECT_EQ(snow.swe(0)->min(water, 0), Real(2.0));
        EXPECT_EQ(alb.min(water, 0), Real(0.2));
        EXPECT_EQ(alb.max(water, 0), Real(0.2));
        EXPECT_NEAR(alb.min(land, 0), albedo_snow, tol);
        EXPECT_NEAR(alb.max(land, 0), albedo_snow, tol);
    }

    Real ts_sum = 0.0, ts_max = 0.0;
    const auto ss = snow.step(0, t_s, lh, nullptr, Real(10.0), prm, precip.frozen(0, Real(10.0)),
                              ts_sum, ts_max, &mask);
    precip.mark_used(0);
    const Real melt = Real(2.0e4) / l_f;
    EXPECT_EQ(ss.columns, Long(8));
    EXPECT_EQ(ss.bad_columns, Long(0));
    EXPECT_NEAR(ss.snowfall, Real(8.0 * 0.5), Real(100.0) * tol);
    EXPECT_NEAR(ss.melt, Real(8.0) * melt, Real(100.0) * tol);
    EXPECT_NEAR(ts_sum, Real(8.0) * t00, Real(1.0e4) * tol);
    // Water: the temperature as it was, no snow, nothing for the soil, nothing booked.
    EXPECT_EQ(t_s.min(water, 0), t00 + Real(1.0));
    EXPECT_EQ(t_s.max(water, 0), t00 + Real(1.0));
    EXPECT_EQ(snow.swe(0)->max(water, 0), Real(0.0));
    EXPECT_EQ(snow.soil_water(0)->max(water, 0), Real(0.0));
    EXPECT_EQ(snow.totals(0)->max(water, ForceRestoreSnow::Snowfall), Real(0.0));
    EXPECT_EQ(snow.totals(0)->max(water, ForceRestoreSnow::Melt), Real(0.0));
    // Land, the building's column with it: snow held at the melting point.
    EXPECT_NEAR(t_s.max(land, 0), t00, Real(1.0e3) * tol);
    EXPECT_NEAR(snow.swe(0)->min(land, 0), Real(2.5) - melt, Real(100.0) * tol);
    EXPECT_NEAR(snow.swe(0)->max(land, 0), Real(2.5) - melt, Real(100.0) * tol);
    EXPECT_NEAR(snow.totals(0)->min(land, ForceRestoreSnow::Snowfall), Real(0.5), Real(100.0) * tol);

    // After the step the albedo over water is still the snow-free one.
    MultiFab alb(ba2d, dm, 1, 0);
    alb.setVal(0.2);
    snow.apply_albedo(0, alb, prm, nullptr, &mask);
    EXPECT_EQ(alb.max(water, 0), Real(0.2));
    EXPECT_GT(alb.min(land, 0), Real(0.2) + Real(0.01));
}

TEST(ForceRestoreSnow, SnowfallOfASkippedStepIsCarriedIntoTheNext)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab snowacc(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.snow.accum = &snowacc;
    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(0));
    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    t_s.setVal(260.0); lh.setVal(0.0);

    // Step 1 (1 s): 2 kg/m^2, skipped by the balance. Step 2 (2 s): 1 kg/m^2 more.
    snowacc.setVal(1.0);
    precip.begin_step(0, src, 0);
    snowacc.setVal(3.0);
    precip.end_step(0, src, 0, Real(1.0));
    precip.begin_step(0, src, 0);
    snowacc.setVal(4.0);
    precip.end_step(0, src, 0, Real(2.0));
    Real ts_sum = 0.0, ts_max = 0.0;
    snow.step(0, t_s, lh, nullptr, Real(2.0), prm, precip.frozen(0, Real(2.0)), ts_sum, ts_max);
    precip.mark_used(0);
    EXPECT_NEAR(snow.swe(0)->min(0), Real(3.0), tol);
    EXPECT_NEAR(snow.swe(0)->max(0), Real(3.0), tol);
    // Step 3 (1 s), used at once: its own 0.5 kg/m^2.
    precip.begin_step(0, src, 0);
    snowacc.setVal(4.5);
    precip.end_step(0, src, 0, Real(1.0));
    snow.step(0, t_s, lh, nullptr, Real(1.0), prm, precip.frozen(0, Real(1.0)), ts_sum, ts_max);
    precip.mark_used(0);
    EXPECT_NEAR(snow.swe(0)->max(0), Real(3.5), tol);
    EXPECT_NEAR(snow.totals(0)->min(ForceRestoreSnow::Snowfall), Real(3.5), tol);
    // A step without begin_step (the first after a restart): no snowfall.
    precip.end_step(0, src, 0, Real(1.0));
    snow.step(0, t_s, lh, nullptr, Real(1.0), prm, precip.frozen(0, Real(1.0)), ts_sum, ts_max);
    precip.mark_used(0);
    EXPECT_NEAR(snow.swe(0)->max(0), Real(3.5), tol);
}

TEST(ForceRestoreSnow, ARateIsNotAppliedAgainWithoutANewEndStep)
{
    // A level whose radiation is interpolated has neither begin_step nor end_step, but its
    // balance and snow step run. The rate of the last end_step is then still in the field,
    // and must not add its snowfall to W_n and the Snowfall total a second time.
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab snowacc(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.snow.accum = &snowacc;
    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(0));
    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    t_s.setVal(260.0); lh.setVal(0.0);

    snowacc.setVal(1.0);
    precip.begin_step(0, src, 0);
    snowacc.setVal(1.5);
    precip.end_step(0, src, 0, Real(1.0));
    Real ts_sum = 0.0, ts_max = 0.0;
    snow.step(0, t_s, lh, nullptr, Real(1.0), prm, precip.frozen(0, Real(1.0)), ts_sum, ts_max);
    precip.mark_used(0);
    EXPECT_NEAR(snow.swe(0)->max(0), Real(0.5), tol);

    // Three more steps with no end_step between them.
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Frozen), Real(0.5), tol);
    for (int n = 0; n < 3; ++n) {
        EXPECT_EQ(precip.frozen(0, Real(1.0)).scale, Real(0.0));
        const auto ss = snow.step(0, t_s, lh, nullptr, Real(1.0), prm, precip.frozen(0, Real(1.0)),
                                  ts_sum, ts_max);
        precip.mark_used(0);
        EXPECT_EQ(ss.snowfall, Real(0.0));
    }
    EXPECT_NEAR(snow.swe(0)->max(0), Real(0.5), tol);
    EXPECT_NEAR(snow.totals(0)->max(ForceRestoreSnow::Snowfall), Real(0.5), tol);
}

TEST(ForceRestoreSnow, RainOfAStepIsTheChangeOfTheTotalMinusTheFrozenPart)
{
    // Early in a run the frozen accumulators can exceed the total by round-off (a unit
    // conversion, single precision). The rain of a step is the change of (total - frozen)
    // over the step: with the accumulation bounded at zero, a start value below zero would
    // be raised to zero and the step would lose that much rain.
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab total(ba3d, dm, 1, 0), snowacc(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.total.accum = &total; src.snow.accum = &snowacc;
    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);

    // Start: total 5, frozen 5.25 (liquid -0.25). End: total 6.5, frozen 5.75 (liquid 0.75).
    // Over 2 s: 1.5 kg/m^2 in all, 0.5 frozen and 1.0 rain.
    total.setVal(5.0); snowacc.setVal(5.25);
    precip.begin_step(0, src, 0);
    total.setVal(6.5); snowacc.setVal(5.75);
    precip.end_step(0, src, 0, Real(2.0));
    EXPECT_NEAR(precip.rate(0)->min(ForceRestorePrecipRate::Rain), Real(0.5), tol);
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Rain), Real(0.5), tol);
    EXPECT_NEAR(precip.rate(0)->min(ForceRestorePrecipRate::Frozen), Real(0.25), tol);
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Frozen), Real(0.25), tol);
    precip.mark_used(0);

    // A step in which the liquid part falls (frozen grows faster than the total): no rain,
    // never a negative rate.
    precip.begin_step(0, src, 0);
    total.setVal(6.75); snowacc.setVal(6.5);
    precip.end_step(0, src, 0, Real(1.0));
    EXPECT_EQ(precip.rate(0)->min(ForceRestorePrecipRate::Rain), Real(0.0));
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Frozen), Real(0.75), tol);
}

TEST(ForceRestoreSnow, HeatAboveTheUpperBoundMeltsSnowBeforeTheBoundApplies)
{
    // The balance bounds T_s at erf.radiation.seb_prognostic_t_max_k. Under snow the bound
    // waits for the melt: the estimate comes in unbounded, the heat above the melting point
    // melts snow (Eq. 12), and the bound applies to what is left.
    ForceRestoreSnowParams p = base();
    p.t_max = Real(274.0);
    // A deep pack: all the heat of a 10 K excess goes to melt, not only the 0.84 K below
    // the bound.
    Real w = Real(100.0), t = t00 + Real(10.0);
    ForceRestoreSnowFluxes f = force_restore_snow_step(w, t, Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_NEAR(f.melt, p.c_s * Real(10.0) / l_f, Real(100.0) * tol);
    EXPECT_NEAR(t, t00, Real(1.0e3) * tol);
    // A thin pack melts in full; the rest of the heat would leave T_s above the bound,
    // which then applies.
    w = Real(0.01); t = t00 + Real(10.0);
    f = force_restore_snow_step(w, t, Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_NEAR(f.melt, Real(0.01), tol);
    EXPECT_EQ(w, Real(0.0));
    EXPECT_EQ(t, Real(274.0));
    // No bound by default: the kernel's answers without one are unchanged.
    EXPECT_EQ(ForceRestoreSnowParams().t_max, std::numeric_limits<Real>::max());
    // The state class takes the bound from the balance's input.
    RadChoice rc;
    rc.seb_prognostic_t_max_k = Real(300.0);
    EXPECT_EQ(ForceRestoreSnow::params(rc).t_max, Real(300.0));
    // So for the lower bound, which stops the heat of sublimation.
    EXPECT_EQ(ForceRestoreSnowParams().t_min, std::numeric_limits<Real>::lowest());
    rc.seb_prognostic_t_min_k = Real(210.0);
    EXPECT_EQ(ForceRestoreSnow::params(rc).t_min, Real(210.0));
}

TEST(ForceRestoreSnow, StepCountsTheColumnsItLeavesInARefusedState)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_snow_initial_swe_kg_m2 = Real(1.0);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(0));
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0), foot(ba2d, dm, 1, 0);
    t_s.setVal(260.0); lh.setVal(0.0); foot.setVal(0.0);
    Real ts_sum = 0.0, ts_max = 0.0;
    auto ss = snow.step(0, t_s, lh, &foot, Real(1.0), prm, ForceRestorePrecipInput{}, ts_sum, ts_max);
    EXPECT_EQ(ss.columns, Long(16));
    EXPECT_EQ(ss.bad_columns, Long(0));

    // A non-finite W_n, a negative W_n and a non-finite T_s: three columns. The same
    // values on a footprint are not counted: the step does not use them.
    for (MFIter mfi(t_s); mfi.isValid(); ++mfi) {
        snow.swe(0)->array(mfi)(0, 0, 0) = std::numeric_limits<Real>::quiet_NaN();
        snow.swe(0)->array(mfi)(1, 0, 0) = Real(-1.0);
        t_s.array(mfi)(2, 0, 0) = std::numeric_limits<Real>::infinity();
        t_s.array(mfi)(3, 3, 0) = std::numeric_limits<Real>::quiet_NaN();
        foot.array(mfi)(3, 3, 0) = Real(1.0);
    }
    ss = snow.step(0, t_s, lh, &foot, Real(1.0), prm, ForceRestorePrecipInput{}, ts_sum, ts_max);
    EXPECT_EQ(ss.columns, Long(15));
    EXPECT_EQ(ss.bad_columns, Long(3));
}

TEST(ForceRestoreSnow, RestartRefusesHalfOfTheSnowFiles)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_snow_initial_swe_kg_m2 = Real(1.0);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    const Periodicity period = Periodicity::NonPeriodic();
    const std::string chk = "unit_force_restore_snow_chk";
    amrex::UtilCreateCleanDirectory(chk, true);
    amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
    amrex::UtilCreateCleanDirectory(chk + "/Level_1", true);

    ForceRestoreSnow written;
    written.resize(2);
    written.define_level(0, rc, ba2d, dm, IntVect(0));
    written.swe(0)->setVal(7.0);
    written.totals(0)->setVal(3.0);

    // Neither file: a checkpoint without the snow layer. The snow starts from the input,
    // and the note is printed once, not per level.
    {
        ForceRestoreSnow snow;
        snow.resize(2);
        snow.define_level(0, rc, ba2d, dm, IntVect(0));
        snow.define_level(1, rc, ba2d, dm, IntVect(0));
        testing::internal::CaptureStdout();
        snow.read_checkpoint(0, chk, period);
        snow.read_checkpoint(1, chk, period);
        const std::string report = testing::internal::GetCapturedStdout();
        const std::string note = "NOTE: the checkpoint has no force-restore snow";
        const auto first = report.find(note);
        ASSERT_NE(first, std::string::npos) << report;
        EXPECT_EQ(report.find(note, first + 1), std::string::npos) << report;
        EXPECT_EQ(snow.swe(0)->min(0), Real(1.0));
    }

    // Both files: the snow of the checkpoint.
    written.write_checkpoint(0, chk);
    {
        ForceRestoreSnow snow;
        snow.resize(1);
        snow.define_level(0, rc, ba2d, dm, IntVect(0));
        snow.read_checkpoint(0, chk, period);
        EXPECT_EQ(snow.swe(0)->min(0), Real(7.0));
        EXPECT_EQ(snow.swe(0)->max(0), Real(7.0));
        EXPECT_EQ(snow.totals(0)->min(ForceRestoreSnow::Melt), Real(3.0));
    }

    // One file without the other: the run stops and names the missing file, instead of
    // starting the snow from the input.
    for (const char* missing : {"TwoStream_SnowTotals", "TwoStream_SnowSWE"}) {
        SCOPED_TRACE(missing);
        amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
        written.write_checkpoint(0, chk);
        const std::string name = MultiFabFileFullPrefix(0, chk, "Level_", missing);
        ASSERT_EQ(std::remove((name + "_H").c_str()), 0);
        ForceRestoreSnow snow;
        snow.resize(1);
        snow.define_level(0, rc, ba2d, dm, IntVect(0));
        ScopedThrowOnAbort throw_on_abort;
        try {
            snow.read_checkpoint(0, chk, period);
            ADD_FAILURE() << "read_checkpoint did not stop";
        } catch (const amrex::RuntimeError& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find(std::string("but not ") + name), std::string::npos) << what;
        }
    }
    amrex::FileSystem::RemoveAll(chk);
}

// WSM6 and WDM6 add the cloud-ice fallout to their total (rest_is_frozen). The snow layer
// then takes the total less the rain as frozen, so the cloud ice builds snow, and the
// hydrology takes the rain only.
TEST(ForceRestoreSnow, TheCloudIceOfATotalWithAFrozenRestFallsAsSnow)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    const BoxArray ba3d(Box(IntVect(0, 0, 0), IntVect(3, 3, 2)));
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba3d);
    MultiFab total(ba3d, dm, 1, 0), rain(ba3d, dm, 1, 0), snowacc(ba3d, dm, 1, 0);
    SurfacePrecipAccumulationSources src;
    src.total.accum = &total; src.rain.accum = &rain; src.snow.accum = &snowacc;
    src.rest_is_frozen = true;

    ForceRestorePrecipRate precip;
    precip.resize(1);
    precip.define_level(0, rc, ba2d, dm);
    ASSERT_TRUE(precip.split());

    // One 10 s step: 0.3 kg/m^2 of rain, 0.5 of snow and 0.2 of cloud ice.
    total.setVal(5.0); rain.setVal(1.0); snowacc.setVal(4.0);
    precip.begin_step(0, src, 0);
    total.setVal(6.0); rain.setVal(1.3); snowacc.setVal(4.5);
    precip.end_step(0, src, 0, Real(10.0));
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Rain), Real(0.03), tol);
    EXPECT_NEAR(precip.rate(0)->min(ForceRestorePrecipRate::Frozen), Real(0.07), tol);
    EXPECT_NEAR(precip.rate(0)->max(ForceRestorePrecipRate::Frozen), Real(0.07), tol);
}

// erf.radiation.seb_snow_ageing_enable: the snow density, the snow albedo, the snow in the
// heat capacity of the surface and the melt of DRM95 Sec. 2.2 (Eqs. 13-19 and Eq. 24 without
// vegetation). The expected numbers are those of the paper's formulas evaluated apart from
// the code, with the paper's constants and the specific heat and density of ice of Boone et
// al. (2000) Table 1 (2106 J/kg/K, 900 kg/m^3).

namespace {
ForceRestoreSnowParams ageing ()
{
    ForceRestoreSnowParams p = base();
    p.ageing = true;
    return p;
}
// What a surface temperature near T_00 resolves [K]: 5e-13 in double precision, 3e-4 in
// single. A heat taken from a temperature difference carries this times the heat capacity.
constexpr Real t_res = Real(8.0) * std::numeric_limits<Real>::epsilon() * t00;
// Relative tolerance of a pinned number.
Real rel (Real expected) { return std::abs(expected) * (sizeof(Real) == 8 ? Real(1.0e-11) : Real(2.0e-5)); }
constexpr Real day = Real(86400.0);
}

TEST(ForceRestoreSnowAgeing, ConstantsAndDefaultsAreThePapers)
{
    EXPECT_EQ(force_restore_snow_tau_day, Real(86400.0));           // tau_1
    EXPECT_EQ(force_restore_snow_tau_f, Real(0.24));                // Eqs. 13, 19
    EXPECT_EQ(force_restore_snow_tau_a, Real(0.008));               // Eq. 18
    EXPECT_EQ(force_restore_snow_conductivity_exponent, Real(1.88)); // Eq. 14
    EXPECT_EQ(force_restore_soil_ice_lambda_i, Real(2.22));         // Eq. 14
    EXPECT_EQ(rhor, Real(1000.0));                                  // Eq. 14
    const ForceRestoreSnowParams p{};
    EXPECT_FALSE(p.ageing);
    EXPECT_EQ(p.rho_min, Real(100.0));
    EXPECT_EQ(p.rho_max, Real(300.0));
    EXPECT_EQ(p.alb_min, Real(0.50));
    EXPECT_EQ(p.alb_max, Real(0.85));
    EXPECT_EQ(p.w_refresh, Real(10.0));
    EXPECT_EQ(p.w_1, Real(70.0));
    // The inputs carry the same defaults, and reach the parameters.
    RadChoice rc;
    EXPECT_FALSE(rc.seb_snow_ageing_enable);
    EXPECT_FALSE(ForceRestoreSnow::params(rc).ageing);
    EXPECT_EQ(ForceRestoreSnow::params(rc).rho_min, Real(100.0));
    EXPECT_EQ(ForceRestoreSnow::params(rc).rho_max, Real(300.0));
    EXPECT_EQ(ForceRestoreSnow::params(rc).alb_min, Real(0.50));
    EXPECT_EQ(ForceRestoreSnow::params(rc).alb_max, Real(0.85));
    EXPECT_EQ(ForceRestoreSnow::params(rc).w_refresh, Real(10.0));
    EXPECT_EQ(ForceRestoreSnow::params(rc).w_1, Real(70.0));
    rc.seb_snow_ageing_enable = true;
    rc.seb_snow_density_min_kg_m3 = Real(80.0);
    rc.seb_snow_density_max_kg_m3 = Real(400.0);
    rc.seb_snow_albedo_min = Real(0.4);
    rc.seb_snow_albedo_max = Real(0.9);
    rc.seb_snow_refresh_swe_kg_m2 = Real(5.0);
    rc.seb_snow_thermal_swe_kg_m2 = Real(50.0);
    rc.seb_restore_timescale_s = Real(43200.0);
    const ForceRestoreSnowParams q = ForceRestoreSnow::params(rc);
    EXPECT_TRUE(q.ageing);
    EXPECT_EQ(q.rho_min, Real(80.0));
    EXPECT_EQ(q.rho_max, Real(400.0));
    EXPECT_EQ(q.alb_min, Real(0.4));
    EXPECT_EQ(q.alb_max, Real(0.9));
    EXPECT_EQ(q.w_refresh, Real(5.0));
    EXPECT_EQ(q.w_1, Real(50.0));
    EXPECT_EQ(q.tau, Real(43200.0));
}

TEST(ForceRestoreSnowAgeing, HeatCapacityAndConductivityAreSec221AndEq14)
{
    // c_n = c_i rho_n / rho_i with c_i = 2106 x 900 J/m^3/K.
    EXPECT_NEAR(force_restore_snow_heat_capacity(Real(100.0)), Real(210600.0), rel(Real(210600.0)));
    EXPECT_NEAR(force_restore_snow_heat_capacity(Real(300.0)), Real(631800.0), rel(Real(631800.0)));
    // Ice has the heat capacity of ice.
    EXPECT_NEAR(force_restore_snow_heat_capacity(Real(900.0)), Real(2106.0) * Real(900.0),
                rel(Real(1.8954e6)));
    // lambda_n = 2.22 (rho_n / 1000)^1.88.
    EXPECT_NEAR(force_restore_snow_conductivity(Real(100.0)), Real(0.029265299596), rel(Real(0.0293)));
    EXPECT_NEAR(force_restore_snow_conductivity(Real(200.0)), Real(0.10771826912), rel(Real(0.108)));
    EXPECT_NEAR(force_restore_snow_conductivity(Real(300.0)), Real(0.23085587608), rel(Real(0.231)));
    EXPECT_NEAR(force_restore_snow_conductivity(Real(1000.0)), Real(2.22), rel(Real(2.22)));
}

TEST(ForceRestoreSnowAgeing, ThermalInertiaIsTheInverseOfEq15)
{
    // 1 / C_n with C_n = 2 (pi / (lambda_n c_n tau_1))^(1/2), tau_1 one day.
    EXPECT_NEAR(force_restore_snow_thermal_inertia(Real(100.0), day), Real(6509.64956687), rel(Real(6509.6)));
    EXPECT_NEAR(force_restore_snow_thermal_inertia(Real(200.0), day), Real(17662.0375452), rel(Real(17662.0)));
    EXPECT_NEAR(force_restore_snow_thermal_inertia(Real(300.0), day), Real(31667.3860638), rel(Real(31667.4)));
    // It goes as the square root of the period.
    EXPECT_NEAR(force_restore_snow_thermal_inertia(Real(200.0), Real(4.0) * day),
                Real(2.0) * Real(17662.0375452), rel(Real(35324.0)));
}

TEST(ForceRestoreSnowAgeing, ThermalFractionIsEq17)
{
    EXPECT_EQ(force_restore_snow_thermal_fraction(Real(0.0), Real(70.0)), Real(0.0));
    EXPECT_NEAR(force_restore_snow_thermal_fraction(Real(35.0), Real(70.0)), Real(0.5), tol);
    EXPECT_EQ(force_restore_snow_thermal_fraction(Real(70.0), Real(70.0)), Real(1.0));
    EXPECT_EQ(force_restore_snow_thermal_fraction(Real(700.0), Real(70.0)), Real(1.0));
    EXPECT_EQ(force_restore_snow_thermal_fraction(Real(-1.0), Real(70.0)), Real(0.0));
    EXPECT_EQ(force_restore_snow_thermal_fraction(std::numeric_limits<Real>::quiet_NaN(), Real(70.0)), Real(0.0));
    // Not the cover fraction of Eq. 7, which is 35 / 45 here.
    EXPECT_NE(force_restore_snow_thermal_fraction(Real(35.0), Real(70.0)),
              force_restore_snow_fraction(Real(35.0), Real(10.0)));
}

TEST(ForceRestoreSnowAgeing, SurfaceHeatCapacityIsEq16)
{
    const ForceRestoreSnowParams p = ageing();
    // 1 / C_t = (1 - veg)(1 - p_nc) C_s + (1 - veg) p_nc / C_n + veg C_s, C_s = 2e4 J/m^2/K.
    EXPECT_NEAR(force_restore_snow_surface_heat_capacity(Real(35.0), Real(100.0), Real(0.0), p),
                Real(13254.8247834), rel(Real(13254.8)));
    EXPECT_NEAR(force_restore_snow_surface_heat_capacity(Real(140.0), Real(300.0), Real(0.0), p),
                Real(31667.3860638), rel(Real(31667.4)));
    EXPECT_NEAR(force_restore_snow_surface_heat_capacity(Real(35.0), Real(200.0), Real(0.4), p),
                Real(19298.6112636), rel(Real(19298.6)));
    // The soil's without snow, under a full canopy, and without the input.
    EXPECT_EQ(force_restore_snow_surface_heat_capacity(Real(0.0), Real(100.0), Real(0.0), p), p.c_s);
    EXPECT_EQ(force_restore_snow_surface_heat_capacity(Real(35.0), Real(100.0), Real(1.0), p), p.c_s);
    EXPECT_EQ(force_restore_snow_surface_heat_capacity(Real(35.0), Real(100.0), Real(0.0), base()), base().c_s);
    // A density that is not a density leaves the soil's (the step reports the column).
    EXPECT_EQ(force_restore_snow_surface_heat_capacity(Real(35.0), Real(0.0), Real(0.0), p), p.c_s);
    EXPECT_EQ(force_restore_snow_surface_heat_capacity(Real(35.0), std::numeric_limits<Real>::quiet_NaN(),
                                                       Real(0.0), p), p.c_s);
}

TEST(ForceRestoreSnowAgeing, DensityIsEq13)
{
    const ForceRestoreSnowParams p = ageing();
    // (100 - 300) exp(-0.24) + 300 after one day.
    EXPECT_NEAR(force_restore_snow_age_density(Real(100.0), day, p), Real(142.6744277866893), rel(Real(142.7)));
    EXPECT_NEAR(force_restore_snow_age_density(Real(100.0), Real(600.0), p), Real(100.33305570981227),
                rel(Real(100.3)));
    // "An exponential e-folding time of about 4 days": 1 / 0.24 days.
    const Real after = force_restore_snow_age_density(Real(100.0), day / Real(0.24), p);
    EXPECT_NEAR((p.rho_max - after) / (p.rho_max - Real(100.0)), std::exp(Real(-1.0)), Real(10.0) * tol);
    // The old snow stays; no step takes the density above it; two steps are one of the sum.
    EXPECT_EQ(force_restore_snow_age_density(Real(300.0), day, p), Real(300.0));
    EXPECT_LE(force_restore_snow_age_density(Real(299.0), Real(1.0e9), p), Real(300.0));
    const Real half = force_restore_snow_age_density(Real(100.0), Real(0.5) * day, p);
    EXPECT_NEAR(force_restore_snow_age_density(half, Real(0.5) * day, p), Real(142.6744277866893),
                rel(Real(142.7)));
}

TEST(ForceRestoreSnowAgeing, AlbedoIsEq18BelowTheMeltingPointAndEq19AtOrAboveIt)
{
    const ForceRestoreSnowParams p = ageing();
    // Eq. 18: 0.85 - 0.008 after one cold day.
    EXPECT_NEAR(force_restore_snow_age_albedo(Real(0.85), Real(260.0), day, p), Real(0.842), tol);
    // Eq. 19: (0.85 - 0.50) exp(-0.24) + 0.50 after one day at or above T_00.
    EXPECT_NEAR(force_restore_snow_age_albedo(Real(0.85), Real(275.0), day, p), Real(0.7753197513732937),
                rel(Real(0.775)));
    // T_00 itself is the melting branch; just below it is the cold one.
    EXPECT_NEAR(force_restore_snow_age_albedo(Real(0.85), t00, day, p), Real(0.7753197513732937),
                rel(Real(0.775)));
    EXPECT_NEAR(force_restore_snow_age_albedo(Real(0.85), std::nextafter(t00, Real(0.0)), day, p),
                Real(0.842), tol);
    // Both decrease, and neither goes below alpha_min.
    EXPECT_EQ(force_restore_snow_age_albedo(Real(0.501), Real(260.0), day, p), Real(0.50));
    EXPECT_GE(force_restore_snow_age_albedo(Real(0.85), Real(275.0), Real(1.0e9), p), Real(0.50));
    EXPECT_LT(force_restore_snow_age_albedo(Real(0.60), Real(275.0), day, p), Real(0.60));
    EXPECT_EQ(force_restore_snow_age_albedo(Real(0.50), Real(275.0), day, p), Real(0.50));
}

TEST(ForceRestoreSnowAgeing, AlbedoWithSnowUsesTheSnowAlbedoOfTheColumn)
{
    const ForceRestoreSnowParams p = ageing();
    // Eq. 8 with p_ng = 30 / 40: 0.25 x 0.2 + 0.75 x 0.6.
    EXPECT_NEAR(force_restore_snow_albedo(Real(0.2), Real(30.0), Real(0.6), p), Real(0.5), tol);
    EXPECT_EQ(force_restore_snow_albedo(Real(0.2), Real(0.0), Real(0.6), p), Real(0.2));
}

TEST(ForceRestoreSnowAgeing, SnowfallMixesTheDensityByMass)
{
    const ForceRestoreSnowParams p = ageing();
    // 20 kg/m^2 at 250 kg/m^3 and 5 kg/m^2 of new snow at 100: 220, then one second of Eq. 13.
    Real w = Real(20.0), t = Real(260.0);
    ForceRestoreSnowAge a; a.rho = Real(250.0); a.alb = Real(0.6); a.fresh = Real(0.0);
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(5.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_NEAR(f.snowfall, Real(5.0), tol);
    EXPECT_NEAR(w, Real(25.0), Real(25.0) * tol);
    const Real aged = (Real(220.0) - Real(300.0)) * std::exp(Real(-0.24) / day) + Real(300.0);
    EXPECT_NEAR(a.rho, aged, rel(aged));
    EXPECT_NEAR(a.fresh, Real(5.0), tol);
    // Not refreshed: one cold second of Eq. 18.
    EXPECT_NEAR(a.alb, Real(0.6) - Real(0.008) / day, tol);
}

TEST(ForceRestoreSnowAgeing, TenMillimetresOfSnowfallRefreshTheAlbedo)
{
    const ForceRestoreSnowParams p = ageing();
    Real w = Real(20.0), t = Real(260.0);
    ForceRestoreSnowAge a; a.rho = Real(250.0); a.alb = Real(0.6); a.fresh = Real(0.0);
    const Real dt = Real(1.0);
    const Real cold = Real(0.008) * dt / day;
    // 4 + 4 kg/m^2 over two steps: below the threshold, the albedo only ages.
    force_restore_snow_step_ageing(w, t, a, Real(4.0), Real(0.0), Real(0.0), dt, p);
    force_restore_snow_step_ageing(w, t, a, Real(4.0), Real(0.0), Real(0.0), dt, p);
    EXPECT_NEAR(a.alb, Real(0.6) - Real(2.0) * cold, tol);
    EXPECT_NEAR(a.fresh, Real(8.0), Real(10.0) * tol);
    // The third step takes the sum to 12: the albedo of new snow (less the step's ageing),
    // and the sum starts again.
    force_restore_snow_step_ageing(w, t, a, Real(4.0), Real(0.0), Real(0.0), dt, p);
    EXPECT_NEAR(a.alb, Real(0.85) - cold, tol);
    EXPECT_EQ(a.fresh, Real(0.0));
    // A step without snowfall leaves the sum.
    a.fresh = Real(3.0);
    force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), dt, p);
    EXPECT_EQ(a.fresh, Real(3.0));
    // Exactly the threshold refreshes.
    a.alb = Real(0.6); a.fresh = Real(0.0);
    force_restore_snow_step_ageing(w, t, a, Real(10.0), Real(0.0), Real(0.0), dt, p);
    EXPECT_NEAR(a.alb, Real(0.85) - cold, tol);
}

TEST(ForceRestoreSnowAgeing, MeltIsEq24AndLeavesTheRestOfTheHeatInTheSurface)
{
    const ForceRestoreSnowParams p = ageing();
    // W_n = 35 (p_nc = 0.5), rho_n = 200, T_s* = T_00 + 2, bare ground:
    // F_n dt = p_nc (T_s* - T_00) / (C_n L_f) and T_s = T_s* - L_f F_n dt C_t.
    Real w = Real(35.0), t = t00 + Real(2.0);
    ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
    const Real c_t = force_restore_snow_surface_heat_capacity(w, a.rho, Real(0.0), p);
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_NEAR(f.melt, Real(0.05292789195436737), rel(Real(0.0529)));
    EXPECT_NEAR(t, Real(274.2220774288174), Real(274.0) * tol);
    EXPECT_NEAR(w, Real(35.0) - Real(0.05292789195436737), Real(35.0) * tol);
    // Above the melting point with snow on the ground, unlike Eq. 12.
    EXPECT_GT(t, t00);
    EXPECT_GT(w, Real(0.0));
    // The heat of the melt is the heat the surface lost.
    EXPECT_NEAR(lat_ice * f.melt, c_t * (t00 + Real(2.0) - t), Real(1.0e-9) * lat_ice + c_t * t_res);
    // The heat above T_00 splits as DRM95 writes it: p_nc / C_n to the melt and
    // (1 - p_nc) / C_g to the soil.
    const Real c_n = force_restore_snow_thermal_inertia(Real(200.0), day);
    EXPECT_NEAR(c_t * (t - t00), Real(0.5) * p.c_s * Real(2.0), Real(1.0e-8) * p.c_s + c_t * t_res);
    EXPECT_NEAR(lat_ice * f.melt, Real(0.5) * c_n * Real(2.0), Real(1.0e-9) * lat_ice + c_n * t_res);
    // The albedo took the melting branch of Eq. 19.
    EXPECT_NEAR(a.alb, (Real(0.7) - Real(0.5)) * std::exp(Real(-0.24) / day) + Real(0.5), tol);
}

TEST(ForceRestoreSnowAgeing, DeepSnowHoldsTheMeltingPointAsEq12)
{
    const ForceRestoreSnowParams p = ageing();
    // p_nc = 1 on bare ground: all the heat above T_00 melts snow.
    Real w = Real(140.0), t = t00 + Real(2.0);
    ForceRestoreSnowAge a; a.rho = Real(300.0); a.alb = Real(0.7);
    const Real c_n = force_restore_snow_thermal_inertia(Real(300.0), day);
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_NEAR(f.melt, c_n * Real(2.0) / lat_ice, rel(Real(0.19)) + c_n * t_res / lat_ice);
    EXPECT_NEAR(t, t00, Real(274.0) * tol);
    EXPECT_GE(t, t00);
}

TEST(ForceRestoreSnowAgeing, MeltHeatIsAtMostTheHeatOfTheSurfaceUnderACanopy)
{
    const ForceRestoreSnowParams p = ageing();
    // Dense old snow under a nearly full canopy: p_nc / C_n is above C_t, so the melt is
    // bounded by the heat the surface holds and T_s does not go below T_00.
    Real w = Real(140.0), t = t00 + Real(2.0);
    ForceRestoreSnowAge a; a.rho = Real(300.0); a.alb = Real(0.7);
    const Real c_t = force_restore_snow_surface_heat_capacity(w, a.rho, Real(0.95), p);
    ASSERT_LT(c_t, force_restore_snow_thermal_inertia(Real(300.0), day));
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.95), Real(1.0), p);
    EXPECT_NEAR(f.melt, c_t * Real(2.0) / lat_ice, rel(Real(0.12)) + c_t * t_res / lat_ice);
    EXPECT_NEAR(t, t00, Real(274.0) * tol);
    EXPECT_GE(t, t00);
}

TEST(ForceRestoreSnowAgeing, AColumnWithoutSnowHoldsNewSnow)
{
    const ForceRestoreSnowParams p = ageing();
    // A thin pack melts by a fraction of itself each step (p_nc = W_n / W_1): it thins
    // without end and keeps its state.
    Real w = Real(1.0e-3), t = t00 + Real(5.0);
    ForceRestoreSnowAge a; a.rho = Real(280.0); a.alb = Real(0.55); a.fresh = Real(4.0);
    auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_GT(w, Real(0.0));
    EXPECT_LT(w, Real(1.0e-3));
    EXPECT_EQ(a.fresh, Real(4.0));
    EXPECT_NEAR(f.melt, Real(1.0e-3) / Real(70.0) * force_restore_snow_thermal_inertia(Real(280.0), day)
                        * Real(5.0) / lat_ice, Real(1.0e-9));
    // The step that would leave less than the trace amount takes the last snow, and the
    // state returns to that of new snow.
    w = Real(1.0e-6); t = t00 + Real(5.0);
    a.rho = Real(280.0); a.alb = Real(0.55); a.fresh = Real(4.0);
    f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_EQ(w, Real(0.0));
    EXPECT_EQ(f.melt, Real(1.0e-6));
    EXPECT_GE(t, t00);
    // Below the melting point the same trace of snow stays.
    Real w_cold = Real(1.0e-7), t_cold = Real(270.0);
    ForceRestoreSnowAge c; c.rho = Real(280.0); c.alb = Real(0.55);
    force_restore_snow_step_ageing(w_cold, t_cold, c, Real(0.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_EQ(w_cold, Real(1.0e-7));
    EXPECT_EQ(a.rho, Real(100.0));
    EXPECT_EQ(a.alb, Real(0.85));
    EXPECT_EQ(a.fresh, Real(0.0));
    // Snow on a column that had none (whatever its fields held) is new snow.
    w = Real(0.0); t = Real(260.0);
    a.rho = Real(250.0); a.alb = Real(0.6); a.fresh = Real(7.0);
    force_restore_snow_step_ageing(w, t, a, Real(2.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_NEAR(w, Real(2.0), tol);
    const Real aged = (Real(100.0) - Real(300.0)) * std::exp(Real(-0.24) / day) + Real(300.0);
    EXPECT_NEAR(a.rho, aged, rel(aged));
    EXPECT_NEAR(a.alb, Real(0.85) - Real(0.008) / day, tol);
    EXPECT_NEAR(a.fresh, Real(2.0), tol);
    // A column that stays without snow keeps the state of new snow.
    w = Real(0.0); t = Real(280.0);
    a.rho = Real(250.0); a.alb = Real(0.6); a.fresh = Real(7.0);
    force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_EQ(a.rho, Real(100.0));
    EXPECT_EQ(a.alb, Real(0.85));
    EXPECT_EQ(a.fresh, Real(0.0));
    EXPECT_EQ(t, Real(280.0));
}

TEST(ForceRestoreSnowAgeing, SublimationTakesItsHeatFromTheSurfaceWithItsSnow)
{
    const ForceRestoreSnowParams p = ageing();
    Real w = Real(35.0), t = Real(260.0);
    ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
    const Real c_t = force_restore_snow_surface_heat_capacity(w, a.rho, Real(0.0), p);
    const Real e = Real(1.0e-4), dt = Real(10.0);
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), e, Real(0.0), dt, p);
    // E_n = p_ng E with p_ng = 35 / 45 (Eq. 7, not p_nc).
    EXPECT_NEAR(f.sublimation, Real(35.0) / Real(45.0) * e * dt, tol);
    EXPECT_NEAR(f.sublimation_cooling, lat_ice * f.sublimation / c_t, Real(1.0e-9) + t_res);
    EXPECT_NEAR(t, Real(260.0) - lat_ice * f.sublimation / c_t, Real(260.0) * tol);
}

TEST(ForceRestoreSnowAgeing, ColumnBudgetClosesEq6)
{
    const ForceRestoreSnowParams p = ageing();
    Real w = Real(3.0), t = t00 + Real(1.5);
    ForceRestoreSnowAge a; a.rho = Real(150.0); a.alb = Real(0.8);
    Real in = Real(0.0), out = Real(0.0);
    const Real w0 = w;
    for (int n = 0; n < 200; ++n) {
        const auto f = force_restore_snow_step_ageing(w, t, a, Real(2.0e-3), Real(1.0e-4), Real(0.2), Real(5.0), p);
        in += f.snowfall; out += f.sublimation + f.melt;
        t += Real(0.02);   // the balance keeps warming the surface
        ASSERT_GE(w, Real(0.0));
        ASSERT_GE(a.rho, p.rho_min); ASSERT_LE(a.rho, p.rho_max);
        ASSERT_GE(a.alb, p.alb_min); ASSERT_LE(a.alb, p.alb_max);
        ASSERT_GE(t, t00);
    }
    EXPECT_NEAR(w - w0, in - out, Real(200.0) * Real(10.0) * tol);
}

TEST(ForceRestoreSnowAgeing, WithoutTheInputTheStepIsTheOneOfSec21)
{
    // The state class takes the step of Sec. 2.1 unless the input is on: same snow, same
    // surface temperature, and no density or albedo field.
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_snow_initial_swe_kg_m2 = Real(35.0);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(0));
    EXPECT_EQ(snow.age(0), nullptr);
    MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    t_s.setVal(t00 + Real(2.0)); lh.setVal(0.0);
    Real ts_sum = 0.0, ts_max = 0.0;
    snow.step(0, t_s, lh, nullptr, Real(1.0), ForceRestoreSnow::params(rc), ForceRestorePrecipInput{},
              ts_sum, ts_max);
    Real w = Real(35.0), t = t00 + Real(2.0);
    force_restore_snow_step(w, t, Real(0.0), Real(0.0), Real(1.0), ForceRestoreSnow::params(rc));
    EXPECT_EQ(snow.swe(0)->min(0), w);
    EXPECT_EQ(snow.swe(0)->max(0), w);
    EXPECT_EQ(t_s.min(0), t);
    EXPECT_EQ(t, t00);   // Eq. 12 holds the melting point
}

TEST(ForceRestoreSnowAgeing, StateCarriesDensityAndAlbedoThroughStepAlbedoAndRestart)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_snow_ageing_enable = true;
    rc.seb_snow_initial_swe_kg_m2 = Real(35.0);
    rc.seb_snow_initial_density_kg_m3 = Real(200.0);
    rc.seb_snow_albedo = Real(0.7);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    const Periodicity period = Periodicity::NonPeriodic();
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);

    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(0));
    ASSERT_NE(snow.age(0), nullptr);
    EXPECT_EQ(snow.age(0)->nComp(), int(ForceRestoreSnow::NumAge));
    EXPECT_EQ(snow.age(0)->min(ForceRestoreSnow::Density), Real(200.0));
    EXPECT_EQ(snow.age(0)->max(ForceRestoreSnow::Albedo), Real(0.7));
    EXPECT_EQ(snow.age(0)->max(ForceRestoreSnow::FreshSnow), Real(0.0));

    // One melting step on every column, with a vegetation fraction of 0.4 in component 1.
    MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0), veg(ba2d, dm, 2, 0);
    t_s.setVal(t00 + Real(2.0)); lh.setVal(0.0);
    veg.setVal(0.9, 0, 1, 0); veg.setVal(0.4, 1, 1, 0);
    Real ts_sum = 0.0, ts_max = 0.0;
    const auto ss = snow.step(0, t_s, lh, nullptr, Real(1.0), prm, ForceRestorePrecipInput{},
                              ts_sum, ts_max, nullptr, &veg, 1);
    EXPECT_EQ(ss.columns, Long(16));
    EXPECT_EQ(ss.bad_columns, Long(0));
    Real w = Real(35.0), t = t00 + Real(2.0);
    ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.4), Real(1.0), prm);
    EXPECT_EQ(snow.swe(0)->min(0), w);
    EXPECT_EQ(t_s.max(0), t);
    EXPECT_EQ(snow.age(0)->min(ForceRestoreSnow::Density), a.rho);
    EXPECT_EQ(snow.age(0)->max(ForceRestoreSnow::Density), a.rho);
    EXPECT_EQ(snow.age(0)->min(ForceRestoreSnow::Albedo), a.alb);
    EXPECT_NEAR(ss.melt, Real(16.0) * f.melt, Real(16.0) * tol);
    // The vegetation fraction of component 1 was used, not that of component 0 or none.
    Real w0 = Real(35.0), tb = t00 + Real(2.0);
    ForceRestoreSnowAge b; b.rho = Real(200.0); b.alb = Real(0.7);
    force_restore_snow_step_ageing(w0, tb, b, Real(0.0), Real(0.0), Real(0.0), Real(1.0), prm);
    EXPECT_NE(t, tb);

    // The albedo of the column takes the snow albedo of the column.
    for (MFIter mfi(*snow.age(0)); mfi.isValid(); ++mfi) {
        snow.age(0)->array(mfi)(1, 2, 0, ForceRestoreSnow::Albedo) = Real(0.52);
    }
    MultiFab alb(ba2d, dm, 1, 0);
    alb.setVal(0.2);
    snow.apply_albedo(0, alb, prm);
    for (MFIter mfi(alb); mfi.isValid(); ++mfi) {
        EXPECT_NEAR(alb.const_array(mfi)(1, 2, 0), force_restore_snow_albedo(Real(0.2), w, Real(0.52), prm), tol);
        EXPECT_NEAR(alb.const_array(mfi)(0, 0, 0), force_restore_snow_albedo(Real(0.2), w, a.alb, prm), tol);
    }

    // A density or an albedo outside its bounds is a refused column.
    {
        ForceRestoreSnow bad;
        bad.resize(1);
        bad.define_level(0, rc, ba2d, dm, IntVect(0));
        for (MFIter mfi(*bad.age(0)); mfi.isValid(); ++mfi) {
            bad.age(0)->array(mfi)(0, 0, 0, ForceRestoreSnow::Density) = std::numeric_limits<Real>::quiet_NaN();
            bad.age(0)->array(mfi)(1, 0, 0, ForceRestoreSnow::Albedo) = Real(1.2);
            bad.age(0)->array(mfi)(2, 0, 0, ForceRestoreSnow::Density) = Real(50.0);
        }
        MultiFab cold(ba2d, dm, 1, 0);
        cold.setVal(260.0);
        // A value one rounding step outside a bound (the mean of fine columns on the bound
        // can be so) is not refused: the step sets it on the bound.
        const Real eps = std::numeric_limits<Real>::epsilon();
        for (MFIter mfi(*bad.age(0)); mfi.isValid(); ++mfi) {
            bad.age(0)->array(mfi)(3, 0, 0, ForceRestoreSnow::Albedo) = prm.alb_max * (Real(1.0) + eps);
            bad.age(0)->array(mfi)(3, 0, 0, ForceRestoreSnow::Density) = prm.rho_min * (Real(1.0) - eps);
            bad.age(0)->array(mfi)(3, 1, 0, ForceRestoreSnow::Density) = prm.rho_max * (Real(1.0) + eps);
            bad.age(0)->array(mfi)(3, 1, 0, ForceRestoreSnow::Albedo) = prm.alb_min - eps;
            // A counter above the refresh amount (a restart with a smaller one) is not refused.
            bad.age(0)->array(mfi)(3, 2, 0, ForceRestoreSnow::FreshSnow) = Real(2.0) * prm.w_refresh;
        }
        const auto bs = bad.step(0, cold, lh, nullptr, Real(1.0), prm, ForceRestorePrecipInput{}, ts_sum, ts_max);
        EXPECT_EQ(bs.bad_columns, Long(3));
        for (MFIter mfi(*bad.age(0)); mfi.isValid(); ++mfi) {
            const auto& g = bad.age(0)->const_array(mfi);
            EXPECT_LE(g(3, 0, 0, ForceRestoreSnow::Albedo), prm.alb_max);
            EXPECT_GE(g(3, 0, 0, ForceRestoreSnow::Density), prm.rho_min);
            EXPECT_LE(g(3, 1, 0, ForceRestoreSnow::Density), prm.rho_max);
            EXPECT_GE(g(3, 1, 0, ForceRestoreSnow::Albedo), prm.alb_min);
        }
    }

    // A run that starts without snow holds the values of new snow, not those of the inputs.
    {
        RadChoice rc0 = rc;
        rc0.seb_snow_initial_swe_kg_m2 = Real(0.0);
        ForceRestoreSnow none;
        none.resize(1);
        none.define_level(0, rc0, ba2d, dm, IntVect(0));
        EXPECT_EQ(none.age(0)->min(ForceRestoreSnow::Density), Real(rc0.seb_snow_density_min_kg_m3));
        EXPECT_EQ(none.age(0)->max(ForceRestoreSnow::Density), Real(rc0.seb_snow_density_min_kg_m3));
        EXPECT_EQ(none.age(0)->min(ForceRestoreSnow::Albedo), Real(rc0.seb_snow_albedo_max));
        EXPECT_EQ(none.age(0)->max(ForceRestoreSnow::Albedo), Real(rc0.seb_snow_albedo_max));
    }

    // Restart: the three fields come back; a checkpoint written without them leaves the
    // input's values, with a note.
    const std::string chk = "unit_force_restore_snow_age_chk";
    amrex::UtilCreateCleanDirectory(chk, true);
    amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
    snow.age(0)->setVal(3.5, ForceRestoreSnow::FreshSnow, 1, 0);
    snow.write_checkpoint(0, chk);
    {
        ForceRestoreSnow read;
        read.resize(1);
        read.define_level(0, rc, ba2d, dm, IntVect(0));
        read.read_checkpoint(0, chk, period);
        EXPECT_EQ(read.swe(0)->min(0), w);
        EXPECT_EQ(read.age(0)->max(ForceRestoreSnow::Density), a.rho);
        EXPECT_EQ(read.age(0)->min(ForceRestoreSnow::Albedo), Real(0.52));
        EXPECT_EQ(read.age(0)->min(ForceRestoreSnow::FreshSnow), Real(3.5));
        EXPECT_EQ(read.age(0)->max(ForceRestoreSnow::FreshSnow), Real(3.5));
    }
    {
        const std::string name = MultiFabFileFullPrefix(0, chk, "Level_", "TwoStream_SnowAge");
        ASSERT_EQ(std::remove((name + "_H").c_str()), 0);
        ForceRestoreSnow read;
        read.resize(1);
        read.define_level(0, rc, ba2d, dm, IntVect(0));
        testing::internal::CaptureStdout();
        read.read_checkpoint(0, chk, period);
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("NOTE: the checkpoint has no force-restore snow density and albedo"),
                  std::string::npos) << report;
        EXPECT_EQ(read.swe(0)->min(0), w);
        EXPECT_EQ(read.age(0)->min(ForceRestoreSnow::Density), Real(200.0));
        EXPECT_EQ(read.age(0)->max(ForceRestoreSnow::Albedo), Real(0.7));

        // The same restart with no snow in the inputs of the start: the snow of the
        // checkpoint still takes the density and the albedo of the inputs, not those of new
        // snow, and the note names the values.
        RadChoice rc0 = rc;
        rc0.seb_snow_initial_swe_kg_m2 = Real(0.0);
        ForceRestoreSnow read0;
        read0.resize(1);
        read0.define_level(0, rc0, ba2d, dm, IntVect(0));
        EXPECT_EQ(read0.age(0)->max(ForceRestoreSnow::Albedo), Real(rc0.seb_snow_albedo_max));
        testing::internal::CaptureStdout();
        read0.read_checkpoint(0, chk, period);
        const std::string report0 = testing::internal::GetCapturedStdout();
        EXPECT_NE(report0.find("seb_snow_initial_density_kg_m3 = 200"), std::string::npos) << report0;
        EXPECT_NE(report0.find("seb_snow_albedo = 0."), std::string::npos) << report0;
        EXPECT_EQ(read0.swe(0)->min(0), w);
        EXPECT_EQ(read0.age(0)->min(ForceRestoreSnow::Density), Real(200.0));
        EXPECT_EQ(read0.age(0)->max(ForceRestoreSnow::Density), Real(200.0));
        EXPECT_EQ(read0.age(0)->min(ForceRestoreSnow::Albedo), Real(0.7));
        EXPECT_EQ(read0.age(0)->max(ForceRestoreSnow::Albedo), Real(0.7));
    }
    // A run without the input does not write the file, and reads a checkpoint that has it.
    {
        RadChoice off = rc;
        off.seb_snow_ageing_enable = false;
        snow.write_checkpoint(0, chk);
        ForceRestoreSnow read;
        read.resize(1);
        read.define_level(0, off, ba2d, dm, IntVect(0));
        read.read_checkpoint(0, chk, period);
        EXPECT_EQ(read.age(0), nullptr);
        EXPECT_EQ(read.swe(0)->min(0), w);
    }
    amrex::FileSystem::RemoveAll(chk);
}

TEST(ForceRestoreSnowAgeing, SublimationSnowfallAndClipsOfTheStep)
{
    const ForceRestoreSnowParams p = ageing();
    // Sublimation is at most the snow of the column; taking it all returns the column to
    // the state of new snow.
    Real w = Real(1.0e-3), t = Real(265.0);
    ForceRestoreSnowAge a; a.rho = Real(250.0); a.alb = Real(0.6); a.fresh = Real(3.0);
    auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(1000.0), Real(0.0), Real(10.0), p);
    EXPECT_EQ(w, Real(0.0));
    EXPECT_EQ(f.sublimation, Real(1.0e-3));
    EXPECT_EQ(a.rho, p.rho_min);
    EXPECT_EQ(a.alb, p.alb_max);
    EXPECT_EQ(a.fresh, Real(0.0));

    // Snow onto a warm column without snow does not melt in that step: the snow fraction of
    // Eq. 17 is that of the start of the step.
    w = Real(0.0); t = t00 + Real(3.0);
    a = ForceRestoreSnowAge{};
    f = force_restore_snow_step_ageing(w, t, a, Real(0.5), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_EQ(w, Real(0.5));
    EXPECT_EQ(f.melt, Real(0.0));
    EXPECT_EQ(t, t00 + Real(3.0));
    EXPECT_EQ(a.rho, force_restore_snow_age_density(p.rho_min, Real(1.0), p));
    EXPECT_EQ(a.fresh, Real(0.5));

    // More than the refresh amount in one step refreshes once and zeroes the counter.
    w = Real(20.0); t = Real(260.0);
    a.rho = Real(300.0); a.alb = Real(0.5); a.fresh = Real(0.0);
    force_restore_snow_step_ageing(w, t, a, Real(35.0), Real(0.0), Real(0.0), Real(1.0), p);
    EXPECT_EQ(a.fresh, Real(0.0));
    EXPECT_NEAR(a.alb, p.alb_max - force_restore_snow_tau_a / force_restore_snow_tau_day, Real(1.0e-12));

    // The mixture of snow on the lower bound with new snow stays on the bound.
    for (int n = 1; n <= 50; ++n) {
        Real wm = Real(0.37) * static_cast<Real>(n), tm = Real(250.0);
        ForceRestoreSnowAge m; m.rho = p.rho_min; m.alb = Real(0.7);
        force_restore_snow_step_ageing(wm, tm, m, Real(0.013) * static_cast<Real>(n), Real(0.0), Real(0.0), Real(1.0e-6), p);
        EXPECT_GE(m.rho, p.rho_min);
    }

    // A density or an albedo one rounding step outside a bound comes back on or inside it.
    {
        const Real eps = std::numeric_limits<Real>::epsilon();
        Real wr = Real(20.0), tr = t00;
        ForceRestoreSnowAge r; r.rho = p.rho_max * (Real(1.0) + eps); r.alb = p.alb_min - eps;
        force_restore_snow_step_ageing(wr, tr, r, Real(0.0), Real(0.0), Real(0.0), Real(1.0e-3), p);
        EXPECT_LE(r.rho, p.rho_max);
        EXPECT_GE(r.alb, p.alb_min);
        wr = Real(20.0); tr = Real(260.0);
        r.rho = p.rho_min * (Real(1.0) - eps); r.alb = p.alb_max * (Real(1.0) + eps);
        force_restore_snow_step_ageing(wr, tr, r, Real(0.0), Real(0.0), Real(0.0), Real(1.0e-9), p);
        EXPECT_GE(r.rho, p.rho_min);
        EXPECT_LE(r.alb, p.alb_max);
    }

    // The upper clip of the surface temperature holds after the melt, the lower one after
    // the cooling by sublimation.
    ForceRestoreSnowParams q = p;
    q.t_max = t00 + Real(1.0);
    w = Real(7.0); t = t00 + Real(30.0);
    a.rho = Real(200.0); a.alb = Real(0.7); a.fresh = Real(0.0);
    force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), Real(1.0), q);
    EXPECT_EQ(t, q.t_max);
    q.t_min = Real(259.9);
    w = Real(50.0); t = Real(260.0);
    force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(1.0), Real(0.0), Real(100.0), q);
    EXPECT_EQ(t, q.t_min);
}

TEST(ForceRestoreSnowAgeing, StepLimitOfTheWarningIsTheNewSnowOne)
{
    // 1 / (lambda / C + 2 pi / tau) with lambda = 100 W/m^2/K, tau = 1 day and the smaller of
    // C_s = 2e4 and 1 / C_n(100 kg/m^3) = 6509.64956687 J/m^2/K: 64.7898 s. With C_s alone
    // it would be 197.1 s.
    ForceRestoreSnowParams p = ageing();
    p.c_s = Real(2.0e4);
    EXPECT_NEAR(force_restore_snow_step_limit(p), Real(64.7898), Real(1.0e-3));
    // A surface lighter than new snow sets the step itself.
    p.c_s = Real(3.0e3);
    EXPECT_NEAR(force_restore_snow_step_limit(p), Real(29.9347), Real(1.0e-3));
    // The snow's own vapor flux is explicit in T_s and adds 100 W/m^2/K:
    // 1 / (200 / 6509.65 + 2 pi / 86400) = 32.4714 s, and 14.9837 s for C_s = 3e3.
    p.direct_sublimation = true;
    EXPECT_EQ(force_restore_snow_step_lambda(p), Real(200.0));
    EXPECT_EQ(force_restore_snow_step_lambda(ageing()), Real(100.0));
    EXPECT_NEAR(force_restore_snow_step_limit(p), Real(14.9837), Real(1.0e-3));
    p.c_s = Real(2.0e4);
    EXPECT_NEAR(force_restore_snow_step_limit(p), Real(32.4714), Real(1.0e-3));
}

// The masking of the snow by the canopy and the snow temperature under it (DRM95 Eqs. 20-23,
// erf.radiation.seb_snow_canopy_masking). The pinned numbers come from a short script written
// from the paper (Eqs. 7 and 14-24), not from this code.
namespace {
ForceRestoreSnowParams canopy ()
{
    ForceRestoreSnowParams p = ageing();
    p.canopy_masking = true;
    return p;
}
}

TEST(ForceRestoreSnowCanopy, ConstantsAndDefaults)
{
    EXPECT_EQ(force_restore_snow_canopy_z0_factor, Real(5.0));   // Eq. 20
    const ForceRestoreSnowParams p{};
    EXPECT_FALSE(p.canopy_masking);
    RadChoice rc;
    EXPECT_FALSE(rc.seb_snow_canopy_masking);
    EXPECT_FALSE(ForceRestoreSnow::params(rc).canopy_masking);
    rc.seb_snow_canopy_masking = true;
    EXPECT_TRUE(ForceRestoreSnow::params(rc).canopy_masking);
}

TEST(ForceRestoreSnowCanopy, CanopyFractionIsEq20)
{
    // h_n = 50 / 250 = 0.2 m under an evergreen needleleaf forest (Z0MVT 1.09 m).
    EXPECT_NEAR(force_restore_snow_canopy_fraction(Real(50.0), Real(250.0), Real(1.09)),
                Real(0.035398230088495575), rel(Real(0.0354)));
    // Deep old snow on grass (Z0MVT 0.12 m) nearly buries it.
    EXPECT_NEAR(force_restore_snow_canopy_fraction(Real(1000.0), Real(300.0), Real(0.12)),
                Real(0.847457627118644), rel(Real(0.847)));
    // No snow, no density, a non-finite state: no snow on the canopy.
    EXPECT_EQ(force_restore_snow_canopy_fraction(Real(0.0), Real(250.0), Real(1.0)), Real(0.0));
    EXPECT_EQ(force_restore_snow_canopy_fraction(Real(50.0), Real(0.0), Real(1.0)), Real(0.0));
    EXPECT_EQ(force_restore_snow_canopy_fraction(std::numeric_limits<Real>::quiet_NaN(),
                                                 Real(250.0), Real(1.0)), Real(0.0));
    EXPECT_EQ(force_restore_snow_canopy_fraction(Real(50.0),
                                                 std::numeric_limits<Real>::infinity(), Real(1.0)), Real(0.0));
    // A surface without roughness is buried by any snow.
    EXPECT_EQ(force_restore_snow_canopy_fraction(Real(1.0), Real(100.0), Real(0.0)), Real(1.0));
    EXPECT_EQ(force_restore_snow_canopy_fraction(Real(1.0), Real(100.0), Real(-1.0)), Real(1.0));
    // A trace of snow whose depth underflows to 0 on a column without roughness: no snow on
    // the canopy, not 0 / 0.
    EXPECT_EQ(force_restore_snow_canopy_fraction(std::numeric_limits<Real>::denorm_min(),
                                                 Real(250.0), Real(0.0)), Real(0.0));
    // A deeper or lighter pack covers more of the canopy; a taller canopy less.
    const Real f = force_restore_snow_canopy_fraction(Real(50.0), Real(200.0), Real(0.5));
    EXPECT_GT(force_restore_snow_canopy_fraction(Real(60.0), Real(200.0), Real(0.5)), f);
    EXPECT_GT(force_restore_snow_canopy_fraction(Real(50.0), Real(150.0), Real(0.5)), f);
    EXPECT_LT(force_restore_snow_canopy_fraction(Real(50.0), Real(200.0), Real(0.8)), f);
}

TEST(ForceRestoreSnowCanopy, ApparentVegetationIsEq21AndOnlyWithTheInput)
{
    const ForceRestoreSnowParams p = canopy();
    EXPECT_NEAR(force_restore_snow_vegetation(Real(0.8), Real(50.0), Real(250.0), Real(1.09), p),
                Real(0.7716814159292036), rel(Real(0.77)));
    // Without the input the fraction is the one given, whatever the snow.
    const ForceRestoreSnowParams q = ageing();
    EXPECT_EQ(force_restore_snow_vegetation(Real(0.8), Real(50.0), Real(250.0), Real(1.09), q), Real(0.8));
    // No snow: the snow-free fraction; bare ground stays bare; the fraction is held in [0, 1].
    EXPECT_EQ(force_restore_snow_vegetation(Real(0.8), Real(0.0), Real(250.0), Real(1.09), p), Real(0.8));
    EXPECT_EQ(force_restore_snow_vegetation(Real(0.0), Real(50.0), Real(250.0), Real(1.09), p), Real(0.0));
    EXPECT_EQ(force_restore_snow_vegetation(Real(1.5), Real(0.0), Real(250.0), Real(1.09), p), Real(1.0));
    EXPECT_EQ(force_restore_snow_vegetation(Real(-0.5), Real(50.0), Real(250.0), Real(1.09), p), Real(0.0));
    EXPECT_EQ(force_restore_snow_vegetation(Real(0.0), std::numeric_limits<Real>::denorm_min(),
                                            Real(250.0), Real(0.0), p), Real(0.0));
    // 5000 kg/m^2 of old snow (h_n = 16.7 m) on a short canopy (z_0 = 0.06 m) buries nearly
    // all of it: p_nv = 0.982, veg = 0.0141.
    EXPECT_NEAR(force_restore_snow_canopy_fraction(Real(5000.0), Real(300.0), Real(0.06)),
                Real(0.9823182711198428), rel(Real(0.98)));
    EXPECT_NEAR(force_restore_snow_vegetation(Real(0.8), Real(5000.0), Real(300.0), Real(0.06), p),
                Real(0.014145383104125742), Real(0.98) * rel(Real(1.0)));
}

TEST(ForceRestoreSnowCanopy, AlbedoIsEq22)
{
    const ForceRestoreSnowParams p = canopy();
    const Real veg = force_restore_snow_vegetation(Real(0.8), Real(50.0), Real(250.0), Real(1.09), p);
    // A forest that the snow does not bury keeps most of its snow-free albedo: 0.274, where
    // Eq. 8 gives 0.692.
    EXPECT_NEAR(force_restore_snow_albedo_masked(Real(0.15), Real(50.0), Real(0.8), veg, p),
                Real(0.2736725663716814), rel(Real(0.27)));
    EXPECT_NEAR(force_restore_snow_albedo(Real(0.15), Real(50.0), Real(0.8), p),
                Real(0.6916666666666668), rel(Real(0.69)));
    // No apparent canopy: exactly Eq. 8. A full one: the snow-free albedo. No snow: snow-free.
    // Two expressions of one value: a fused multiply-add may move the last bit.
    EXPECT_NEAR(force_restore_snow_albedo_masked(Real(0.15), Real(50.0), Real(0.8), Real(0.0), p),
                force_restore_snow_albedo(Real(0.15), Real(50.0), Real(0.8), p), rel(Real(0.69)));
    EXPECT_EQ(force_restore_snow_albedo_masked(Real(0.15), Real(50.0), Real(0.8), Real(1.0), p), Real(0.15));
    EXPECT_NEAR(force_restore_snow_albedo_masked(Real(0.15), Real(0.0), Real(0.8), Real(0.5), p), Real(0.15), tol);
}

TEST(ForceRestoreSnowCanopy, SnowTemperatureIsEq23)
{
    EXPECT_NEAR(force_restore_snow_canopy_temperature(Real(275.0), Real(270.0), Real(0.6)),
                Real(272.0), Real(272.0) * tol);
    EXPECT_EQ(force_restore_snow_canopy_temperature(Real(275.0), Real(270.0), Real(0.0)), Real(275.0));
    EXPECT_EQ(force_restore_snow_canopy_temperature(Real(275.0), Real(270.0), Real(1.0)), Real(270.0));
}

TEST(ForceRestoreSnowCanopy, HeatCapacityUsesTheApparentVegetation)
{
    // DRM95 Eq. 16 with the veg of Eq. 21: W_n = 35, rho_n = 200, veg_0 = 0.8, z_0 = 1.09.
    const ForceRestoreSnowParams p = canopy();
    const Real veg = force_restore_snow_vegetation(Real(0.8), Real(35.0), Real(200.0), Real(1.09), p);
    EXPECT_NEAR(veg, Real(0.7751111111111112), rel(Real(0.78)));
    EXPECT_NEAR(force_restore_snow_surface_heat_capacity(Real(35.0), Real(200.0), veg, p),
                Real(19737.10911063494), rel(Real(2.0e4)));
    EXPECT_NEAR(force_restore_snow_surface_heat_capacity(Real(35.0), Real(200.0), Real(0.8), p),
                Real(19766.20375451724), rel(Real(2.0e4)));
}

TEST(ForceRestoreSnowCanopy, MeltUnderTheCanopyIsEq24AtTheTemperatureOfEq23)
{
    const ForceRestoreSnowParams p = canopy();
    const Real veg0 = Real(0.8), z0 = Real(1.09), ts0 = t00 + Real(2.0);
    // A cold deep soil: T_n = 272.83 K < T_00, so the snow under the canopy does not melt,
    // though T_s* is 2 K above T_00 (and the snow would melt without the input).
    {
        Real w = Real(35.0), t = ts0;
        ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
        const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), veg0, Real(1.0), p,
                                                      z0, t00 - Real(1.0));
        EXPECT_EQ(f.melt, Real(0.0));
        EXPECT_EQ(t, ts0);
        EXPECT_EQ(w, Real(35.0));
        Real w2 = Real(35.0), t2 = ts0;
        ForceRestoreSnowAge b; b.rho = Real(200.0); b.alb = Real(0.7);
        const auto g = force_restore_snow_step_ageing(w2, t2, b, Real(0.0), Real(0.0), veg0, Real(1.0), ageing());
        EXPECT_GT(g.melt, Real(0.0));
    }
    // A deep soil 0.5 K above T_00: T_n = 273.997 K and F_n dt = p_nc (T_n - T_00) / (C_n L_f).
    {
        Real w = Real(35.0), t = ts0;
        ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
        const Real veg = force_restore_snow_vegetation(veg0, w, a.rho, z0, p);
        const Real c_t = force_restore_snow_surface_heat_capacity(w, a.rho, veg, p);
        const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), veg0, Real(1.0), p,
                                                      z0, t00 + Real(0.5));
        EXPECT_NEAR(f.melt, Real(0.022159144098228473), rel(Real(0.022)) + c_t * t_res / lat_ice);
        EXPECT_NEAR(t, Real(274.78535007816345), Real(275.0) * tol + t_res);
        EXPECT_NEAR(w, Real(35.0) - Real(0.022159144098228473), Real(35.0) * tol);
        // The heat of the melt is the heat the surface lost.
        EXPECT_NEAR(lat_ice * f.melt, c_t * (ts0 - t), Real(1.0e-9) * lat_ice + c_t * t_res);
    }
    // A warm deep soil: T_n is above T_s*, and the heat of the melt stops at what the surface
    // holds above T_00: T_s ends at T_00.
    {
        Real w = Real(35.0), t = ts0;
        ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
        const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), veg0, Real(1.0), p,
                                                      z0, t00 + Real(10.0));
        EXPECT_NEAR(f.melt, Real(0.11829253287764424), rel(Real(0.12)) + Real(2.0e4) * t_res / lat_ice);
        EXPECT_NEAR(t, t00, Real(274.0) * tol);
        EXPECT_GE(t, t00);
    }
    // A surface below T_00 over a warm deep soil melts no snow and gains no heat.
    {
        Real w = Real(35.0), t = t00 - Real(0.5);
        ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
        const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), veg0, Real(1.0), p,
                                                      z0, t00 + Real(10.0));
        EXPECT_EQ(f.melt, Real(0.0));
        EXPECT_EQ(t, t00 - Real(0.5));
    }
}

TEST(ForceRestoreSnowCanopy, WithoutVegetationOrWithoutTheInputTheMeltIsUnchanged)
{
    // Bare ground: T_n = T_s* and the melt is that of Eq. 24 without vegetation.
    Real w = Real(35.0), t = t00 + Real(2.0);
    ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.0), Real(1.0),
                                                  canopy(), Real(1.09), Real(250.0));
    Real wb = Real(35.0), tb = t00 + Real(2.0);
    ForceRestoreSnowAge b; b.rho = Real(200.0); b.alb = Real(0.7);
    const auto g = force_restore_snow_step_ageing(wb, tb, b, Real(0.0), Real(0.0), Real(0.0), Real(1.0), ageing());
    EXPECT_NEAR(f.melt, g.melt, rel(g.melt));
    EXPECT_NEAR(t, tb, Real(274.0) * tol);
    // Without the input the roughness length and the deep temperature are not read.
    Real wc = Real(35.0), tc = t00 + Real(2.0);
    ForceRestoreSnowAge c; c.rho = Real(200.0); c.alb = Real(0.7);
    const auto h = force_restore_snow_step_ageing(wc, tc, c, Real(0.0), Real(0.0), Real(0.6), Real(1.0),
                                                  ageing(), Real(1.09), Real(250.0));
    Real wd = Real(35.0), td = t00 + Real(2.0);
    ForceRestoreSnowAge d; d.rho = Real(200.0); d.alb = Real(0.7);
    const auto k = force_restore_snow_step_ageing(wd, td, d, Real(0.0), Real(0.0), Real(0.6), Real(1.0), ageing());
    EXPECT_EQ(h.melt, k.melt);
    EXPECT_EQ(tc, td);
    EXPECT_EQ(wc, wd);
}

TEST(ForceRestoreSnowCanopy, ColumnBudgetClosesWithSnowfallAndSublimation)
{
    const ForceRestoreSnowParams p = canopy();
    Real w = Real(35.0), t = t00 + Real(3.0);
    ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
    const Real w0 = w;
    const auto f = force_restore_snow_step_ageing(w, t, a, Real(1.0e-3), Real(2.0e-5), Real(0.7), Real(60.0), p,
                                                  Real(0.5), t00 + Real(1.0));
    EXPECT_GT(f.melt, Real(0.0));
    EXPECT_GT(f.sublimation, Real(0.0));
    EXPECT_NEAR(w - w0, f.snowfall - f.sublimation - f.melt, Real(35.0) * tol);
}

TEST(ForceRestoreSnowCanopy, StateUsesTheRoughnessComponentAndTheDeepTemperature)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_snow_ageing_enable = true;
    rc.seb_snow_canopy_masking = true;
    rc.seb_snow_initial_swe_kg_m2 = Real(35.0);
    rc.seb_snow_initial_density_kg_m3 = Real(200.0);
    rc.seb_snow_albedo = Real(0.7);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    ASSERT_TRUE(prm.canopy_masking);

    // The vegetation fraction in component 1, the roughness length in component 2, decoys
    // elsewhere; column (2, 1) has a canopy of its own.
    MultiFab veg(ba2d, dm, 3, 0);
    veg.setVal(0.3, 0, 1, 0); veg.setVal(0.8, 1, 1, 0); veg.setVal(1.09, 2, 1, 0);
    for (MFIter mfi(veg); mfi.isValid(); ++mfi) {
        veg.array(mfi)(2, 1, 0, 1) = Real(0.6);
        veg.array(mfi)(2, 1, 0, 2) = Real(0.12);
    }
    MultiFab t_deep(ba2d, dm, 1, 0);
    t_deep.setVal(t00 + Real(0.5));

    // The albedo is Eq. 22 with each column's fraction and roughness length.
    {
        ForceRestoreSnow snow;
        snow.resize(1);
        snow.define_level(0, rc, ba2d, dm, IntVect(0));
        MultiFab alb(ba2d, dm, 1, 0);
        alb.setVal(0.15);
        snow.apply_albedo(0, alb, prm, nullptr, nullptr, &veg, 1, 2);
        const Real v = force_restore_snow_vegetation(Real(0.8), Real(35.0), Real(200.0), Real(1.09), prm);
        const Real v21 = force_restore_snow_vegetation(Real(0.6), Real(35.0), Real(200.0), Real(0.12), prm);
        // Kernel against host: a device compiler may fuse multiply-adds, so not bit for bit.
        for (MFIter mfi(alb); mfi.isValid(); ++mfi) {
            EXPECT_NEAR(alb.const_array(mfi)(0, 0, 0),
                        force_restore_snow_albedo_masked(Real(0.15), Real(35.0), Real(0.7), v, prm),
                        rel(Real(1.0)));
            EXPECT_NEAR(alb.const_array(mfi)(2, 1, 0),
                        force_restore_snow_albedo_masked(Real(0.15), Real(35.0), Real(0.7), v21, prm),
                        rel(Real(1.0)));
        }
        EXPECT_NE(v, v21);
        // The fields are required with the input.
        ScopedThrowOnAbort guard;
        MultiFab alb2(ba2d, dm, 1, 0);
        alb2.setVal(0.15);
        EXPECT_THROW(snow.apply_albedo(0, alb2, prm), std::runtime_error);
    }

    // The step melts at T_n with the column's apparent fraction and the deep temperature.
    {
        ForceRestoreSnow snow;
        snow.resize(1);
        snow.define_level(0, rc, ba2d, dm, IntVect(0));
        MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
        t_s.setVal(t00 + Real(2.0)); lh.setVal(0.0);
        Real ts_sum = 0.0, ts_max = 0.0;
        const auto ss = snow.step(0, t_s, lh, nullptr, Real(1.0), prm, ForceRestorePrecipInput{},
                                  ts_sum, ts_max, nullptr, &veg, 1, 2, &t_deep);
        EXPECT_EQ(ss.columns, Long(16));
        EXPECT_EQ(ss.bad_columns, Long(0));
        Real w = Real(35.0), t = t00 + Real(2.0);
        ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
        force_restore_snow_step_ageing(w, t, a, Real(0.0), Real(0.0), Real(0.8), Real(1.0), prm,
                                       Real(1.09), t00 + Real(0.5));
        Real w21 = Real(35.0), t21 = t00 + Real(2.0);
        ForceRestoreSnowAge a21; a21.rho = Real(200.0); a21.alb = Real(0.7);
        force_restore_snow_step_ageing(w21, t21, a21, Real(0.0), Real(0.0), Real(0.6), Real(1.0), prm,
                                       Real(0.12), t00 + Real(0.5));
        for (MFIter mfi(t_s); mfi.isValid(); ++mfi) {
            EXPECT_NEAR(t_s.const_array(mfi)(0, 0, 0), t, rel(t));
            EXPECT_NEAR(snow.swe(0)->const_array(mfi)(0, 0, 0), w, rel(w));
            EXPECT_NEAR(t_s.const_array(mfi)(2, 1, 0), t21, rel(t21));
            EXPECT_NEAR(snow.swe(0)->const_array(mfi)(2, 1, 0), w21, rel(w21));
        }
        EXPECT_NEAR(w, Real(35.0) - Real(0.022159144098228473), Real(35.0) * tol);
        // The fields are required with the input.
        ScopedThrowOnAbort guard;
        EXPECT_THROW(snow.step(0, t_s, lh, nullptr, Real(1.0), prm, ForceRestorePrecipInput{},
                               ts_sum, ts_max, nullptr, &veg, 1), std::runtime_error);
    }
}

// erf.radiation.seb_snow_direct_sublimation: the snow's own vapor flux.

// Motivation: the vapor flux needs the parts of the column DRM95 Fig. 1 draws. Without the
// masking the snow covers the ground and the canopy alike (their Eq. 8); with it the parts
// are those of the albedo of their Eq. 22. The three parts must add up to 1 in both cases.
TEST(ForceRestoreSnowDirectSublimation, AreasAreThePartsOfFig1)
{
    ForceRestoreSnowParams p = base();
    // No snow: no snow-covered part, and the column keeps its vegetated fraction.
    auto a = force_restore_snow_areas(Real(0.7), Real(0.0), Real(100.0), Real(0.5), p);
    EXPECT_EQ(a.snow, Real(0.0));
    EXPECT_EQ(a.veg_snow_free, Real(0.7));
    // W_n = 30, W_crn = 10: p_ng = 0.75 on the ground and the canopy alike.
    a = force_restore_snow_areas(Real(0.7), Real(30.0), Real(100.0), Real(0.5), p);
    EXPECT_NEAR(a.snow, Real(0.75), tol);
    EXPECT_EQ(a.veg_snow_free, Real(0.7));
    // A fraction outside [0, 1] is held to it; no vegetation stays none.
    EXPECT_EQ(force_restore_snow_areas(Real(1.5), Real(30.0), Real(100.0), Real(0.5), p).veg_snow_free, Real(1.0));
    EXPECT_EQ(force_restore_snow_areas(Real(-0.5), Real(30.0), Real(100.0), Real(0.5), p).veg_snow_free, Real(0.0));
    // A corrupt W_n gives no snow-covered part.
    EXPECT_EQ(force_restore_snow_areas(Real(0.7), std::numeric_limits<Real>::quiet_NaN(), Real(100.0),
                                       Real(0.5), p).snow, Real(0.0));

    // With the masking: h_n = 30 / 200 = 0.15 m, z0 = 0.09 m, p_nv = 0.15 / 0.6 = 0.25,
    // veg = 0.8 * 0.75 = 0.6 (Eqs. 20-21); snow = 0.4 * 0.75 = 0.3; the rest, 0.7, has the
    // vegetated fraction 0.6 / 0.7.
    p = canopy();
    ASSERT_EQ(p.w_crn, Real(10.0));
    a = force_restore_snow_areas(Real(0.8), Real(30.0), Real(200.0), Real(0.09), p);
    EXPECT_NEAR(a.snow, Real(0.3), Real(10.0) * tol);
    EXPECT_NEAR(a.veg_snow_free, Real(0.6) / Real(0.7), Real(10.0) * tol);
    // Bare soil, snow and vegetation add up to 1.
    const Real open = Real(1.0) - a.snow;
    const Real veg_part = open * a.veg_snow_free;
    const Real bare_part = open * (Real(1.0) - a.veg_snow_free);
    EXPECT_NEAR(bare_part + a.snow + veg_part, Real(1.0), Real(10.0) * tol);
    EXPECT_NEAR(veg_part, Real(0.6), Real(10.0) * tol);
    EXPECT_NEAR(bare_part, Real(0.4) * Real(0.25), Real(10.0) * tol);
    // The masking changes the parts: the snow-covered part is smaller than p_ng.
    EXPECT_LT(a.snow, Real(0.75) - Real(0.1));
    // Without vegetation the masking changes nothing.
    a = force_restore_snow_areas(Real(0.0), Real(30.0), Real(200.0), Real(0.09), p);
    EXPECT_NEAR(a.snow, Real(0.75), tol);
    EXPECT_EQ(a.veg_snow_free, Real(0.0));
}

// Motivation: with the input the step is handed the snow's own flux E_n and must take all
// of it from the snow, not the part p_ng of it, with the heat of fusion of what it took.
TEST(ForceRestoreSnowDirectSublimation, StepTakesTheSnowsOwnFlux)
{
    ForceRestoreSnowParams prm = base();
    prm.direct_sublimation = true;
    // p_ng = 0.5 at W_n = W_crn. E_n dt = 1e-4 * 100 = 0.01, not 0.005.
    Real w = Real(10.0), ts = Real(265.0);
    auto f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0e-4), Real(100.0), prm);
    EXPECT_NEAR(f.sublimation, Real(0.01), tol);
    EXPECT_NEAR(w, Real(9.99), Real(10.0) * tol);
    EXPECT_NEAR(Real(265.0) - ts, l_f * Real(0.01) / Real(2.0e4), Real(300.0) * tol);
    EXPECT_NEAR(f.sublimation_cooling, l_f * Real(0.01) / Real(2.0e4), Real(300.0) * tol);
    // The rate helper is the one place that differs.
    EXPECT_EQ(force_restore_snow_sublimation_rate(Real(2.0e-4), Real(0.25), prm), Real(2.0e-4));
    EXPECT_EQ(force_restore_snow_sublimation_rate(Real(2.0e-4), Real(0.25), base()), Real(0.25) * Real(2.0e-4));
    // At most the snow there is, and none for a downward flux.
    w = Real(5.0); ts = Real(265.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(1.0), Real(100.0), prm);
    EXPECT_NEAR(f.sublimation, Real(5.0), tol);
    EXPECT_EQ(w, Real(0.0));
    w = Real(5.0);
    f = force_restore_snow_step(w, ts, Real(0.0), Real(-1.0e-4), Real(100.0), prm);
    EXPECT_EQ(f.sublimation, Real(0.0));
    EXPECT_EQ(w, Real(5.0));

    // The step with the density and the albedo takes it the same way.
    ForceRestoreSnowParams pa = ageing();
    pa.direct_sublimation = true;
    ForceRestoreSnowAge a; a.rho = Real(200.0); a.alb = Real(0.7);
    w = Real(10.0); ts = Real(265.0);
    f = force_restore_snow_step_ageing(w, ts, a, Real(0.0), Real(1.0e-4), Real(0.0), Real(100.0), pa);
    EXPECT_NEAR(f.sublimation, Real(0.01), tol);
    ForceRestoreSnowAge b; b.rho = Real(200.0); b.alb = Real(0.7);
    Real w2 = Real(10.0), ts2 = Real(265.0);
    const auto g = force_restore_snow_step_ageing(w2, ts2, b, Real(0.0), Real(1.0e-4), Real(0.0), Real(100.0), ageing());
    EXPECT_NEAR(g.sublimation, force_restore_snow_fraction(Real(10.0), ageing().w_crn) * Real(0.01), tol);
    EXPECT_GT(f.sublimation, g.sublimation * Real(1.5));
}

// Motivation: the state must take E_n from the share field the surface layer writes
// (E_n = SnowShare E + SnowRemainder), hold the field only with the input, start it at zero
// so that a level made again sublimates nothing before its next flux, and take no negative
// rate. Without the input it must keep the part p_ng of the evaporation.
TEST(ForceRestoreSnowDirectSublimation, StateTakesTheShareTheSurfaceLayerWrote)
{
    using namespace amrex;
    using namespace erf_surface_moisture;
    RadChoice rc;
    rc.seb_snow_enable = true;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    rc.seb_snow_initial_swe_kg_m2 = Real(10.0);
    rc.seb_surface_heat_capacity = Real(2.0e4);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);

    // Without the input: no field, and p_ng of the evaporation.
    {
        ForceRestoreSnow snow;
        snow.resize(1);
        snow.define_level(0, rc, ba2d, dm, IntVect(0));
        EXPECT_EQ(snow.share(0), nullptr);
        const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
        EXPECT_FALSE(prm.direct_sublimation);
        MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
        t_s.setVal(265.0); lh.setVal(Real(1.0e-4) * L_v);
        Real ts_sum = 0.0, ts_max = 0.0;
        const auto ss = snow.step(0, t_s, lh, nullptr, Real(100.0), prm, ForceRestorePrecipInput{},
                                  ts_sum, ts_max);
        EXPECT_NEAR(ss.sublimation, Real(16.0) * Real(0.005), Real(100.0) * tol);
    }

    rc.seb_snow_direct_sublimation = true;
    ForceRestoreSnow snow;
    snow.resize(1);
    snow.define_level(0, rc, ba2d, dm, IntVect(0));
    const ForceRestoreSnowParams prm = ForceRestoreSnow::params(rc);
    ASSERT_TRUE(prm.direct_sublimation);
    ASSERT_NE(snow.share(0), nullptr);
    ASSERT_EQ(snow.share(0)->nComp(), static_cast<int>(NumSnowFlux));
    EXPECT_EQ(snow.share(0)->min(SnowShare), Real(0.0));
    EXPECT_EQ(snow.share(0)->max(SnowShare), Real(0.0));
    EXPECT_EQ(snow.share(0)->max(SnowRemainder), Real(0.0));

    MultiFab t_s(ba2d, dm, 1, 0), lh(ba2d, dm, 1, 0);
    lh.setVal(Real(1.0e-4) * L_v);
    Real ts_sum = 0.0, ts_max = 0.0;
    const auto step = [&] () {
        t_s.setVal(265.0);
        return snow.step(0, t_s, lh, nullptr, Real(100.0), prm, ForceRestorePrecipInput{},
                         ts_sum, ts_max);
    };

    // Before the surface layer has written the share: an evaporation, and no sublimation.
    auto ss = step();
    EXPECT_EQ(ss.sublimation, Real(0.0));
    EXPECT_EQ(snow.swe(0)->min(0), Real(10.0));
    EXPECT_EQ(snow.soil_water(0)->max(ForceRestoreSnow::SoilWaterSublimation), Real(0.0));

    // West: share 0.8 and a remainder of 1e-5 kg/m^2/s. East: share 0.3, no remainder.
    // E_n dt = (0.8 * 1e-4 + 1e-5) * 100 = 0.009 and 0.3 * 1e-4 * 100 = 0.003.
    const Box west(IntVect(0, 0, 0), IntVect(1, 3, 0)), east(IntVect(2, 0, 0), IntVect(3, 3, 0));
    snow.share(0)->setVal(Real(0.8), west, SnowShare, 1);
    snow.share(0)->setVal(Real(1.0e-5), west, SnowRemainder, 1);
    snow.share(0)->setVal(Real(0.3), east, SnowShare, 1);
    snow.share(0)->setVal(Real(0.0), east, SnowRemainder, 1);
    ss = step();
    EXPECT_NEAR(snow.swe(0)->max(west, 0), Real(10.0) - Real(0.009), Real(100.0) * tol);
    EXPECT_NEAR(snow.swe(0)->min(west, 0), Real(10.0) - Real(0.009), Real(100.0) * tol);
    EXPECT_NEAR(snow.swe(0)->max(east, 0), Real(10.0) - Real(0.003), Real(100.0) * tol);
    EXPECT_NEAR(ss.sublimation, Real(8.0) * (Real(0.009) + Real(0.003)), Real(1000.0) * tol);
    EXPECT_NEAR(snow.soil_water(0)->max(west, ForceRestoreSnow::SoilWaterSublimation), Real(0.009),
                Real(100.0) * tol);
    EXPECT_NEAR(snow.totals(0)->max(east, ForceRestoreSnow::Sublimation), Real(0.003), Real(100.0) * tol);
    EXPECT_LE(ss.max_residual, Real(100.0) * tol);
    // The heat of fusion of what each column lost.
    EXPECT_NEAR(Real(265.0) - t_s.min(west, 0), l_f * Real(0.009) / Real(2.0e4), Real(1.0e-4));
    EXPECT_NEAR(Real(265.0) - t_s.min(east, 0), l_f * Real(0.003) / Real(2.0e4), Real(1.0e-4));

    // Frost on the snow (a negative E_n) and a share that is not a number take no snow.
    const Real w_west = snow.swe(0)->max(west, 0), w_east = snow.swe(0)->max(east, 0);
    snow.share(0)->setVal(Real(0.0), west, SnowShare, 1);
    snow.share(0)->setVal(Real(-2.0e-5), west, SnowRemainder, 1);
    snow.share(0)->setVal(std::numeric_limits<Real>::quiet_NaN(), east, SnowShare, 1);
    snow.share(0)->setVal(std::numeric_limits<Real>::quiet_NaN(), east, SnowRemainder, 1);
    ss = step();
    EXPECT_EQ(ss.sublimation, Real(0.0));
    EXPECT_EQ(ss.bad_columns, Long(0));
    EXPECT_EQ(snow.swe(0)->max(west, 0), w_west);
    EXPECT_EQ(snow.swe(0)->max(east, 0), w_east);

    // A level made again starts from a zero share.
    snow.share(0)->setVal(Real(0.8));
    snow.define_level(0, rc, ba2d, dm, IntVect(0));
    ASSERT_NE(snow.share(0), nullptr);
    EXPECT_EQ(snow.share(0)->max(SnowShare), Real(0.0));
    // Parameters without the input on a level with the field are a call that does not match.
    {
        ScopedThrowOnAbort guard;
        ForceRestoreSnowParams off = prm;
        off.direct_sublimation = false;
        t_s.setVal(265.0);
        EXPECT_THROW((void) snow.step(0, t_s, lh, nullptr, Real(100.0), off, ForceRestorePrecipInput{},
                                      ts_sum, ts_max), std::runtime_error);
    }
}
