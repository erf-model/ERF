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

#include <ERF_ForceRestoreHydrology.H>
#include <ERF_ForceRestoreHydrologyState.H>
#include <ERF_ForceRestoreSoilIce.H>
#include <ERF_ForceRestoreSoilIceState.H>
#include <ERF_MicrophysicsConstants.H>
#include <ERF_RadStruct.H>

// One step of the force-restore soil ice (ERF_ForceRestoreSoilIce.H) against the closed
// forms of Boone, Masson, Meyers and Noilhan (2000, "B00") Sec. 3a: the constants (their
// Table 1 and Eqs. 9-11), the ice thermal coefficient (Eq. B3), the canopy factor (Eq. 11),
// the available water (Eqs. 12a-b), the freeze and melt rates (Eqs. 9-10) with the snow
// factor (Eq. 8), the depth limit (Eqs. 13-15), the latent heat (Eqs. 1-2) and the water of
// each layer (Eqs. 4-7); then the porosity the ice leaves the hydrology (Eqs. 16-17a), and
// the state class.

namespace {
using amrex::Real;
constexpr Real tol = sizeof(Real) == 8 ? Real(1.0e-12) : Real(1.0e-5);
constexpr Real t_f = Real(273.16);     // B00 Eqs. (9)-(10)
constexpr Real l_f = Real(3.337e5);    // ERF's latent heat of fusion [J/kg]
constexpr Real rho_w = Real(1000.0);   // ERF's density of water [kg/m^3]
constexpr Real tau_i = Real(3300.0);   // B00 Sec. 3a
constexpr Real w_min = Real(0.01);     // B00 Sec. 3a
// 1 / C_I of B00 Eq. (B3) with Table 1 and tau = 86400 s:
// (1/2) sqrt(2.22 * 2106 * 900 * 86400 / pi), computed apart from the code.
constexpr Real c_ice_day = Real(170090.03268356217);

ForceRestoreSoilIceParams base ()
{
    ForceRestoreSoilIceParams p;
    p.d_s = Real(0.1);
    p.d_2 = Real(1.0);
    p.w_sat = Real(0.45);
    p.c_s = Real(1.2e5);
    p.c_ice = c_ice_day;
    p.c_soil = Real(2.0e6);
    p.lai = Real(0.0);
    p.w_crn = Real(10.0);
    return p;
}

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
}

TEST(ForceRestoreSoilIce, ConstantsAreThePapersAndERFs)
{
    EXPECT_EQ(force_restore_soil_ice_t_freeze, Real(273.16));
    EXPECT_EQ(force_restore_soil_ice_w_min, Real(0.01));
    EXPECT_EQ(force_restore_soil_ice_tau, Real(3300.0));
    EXPECT_EQ(force_restore_soil_ice_k2, Real(5.0));
    EXPECT_EQ(force_restore_soil_ice_k3, Real(30.0));
    EXPECT_EQ(force_restore_soil_ice_c_i, Real(2106.0));
    EXPECT_EQ(force_restore_soil_ice_rho_i, Real(900.0));
    EXPECT_EQ(force_restore_soil_ice_lambda_i, Real(2.22));
    EXPECT_EQ(lat_ice, l_f);
    EXPECT_EQ(rhor, rho_w);
}

TEST(ForceRestoreSoilIce, IceThermalCoefficientIsEqB3)
{
    // C_I = 2 sqrt(pi / (lambda_i c_i rho_i tau)); the code holds 1 / C_I.
    EXPECT_NEAR(force_restore_soil_ice_inertia(Real(86400.0)), c_ice_day, c_ice_day * tol * Real(10.0));
    // C_I scales as tau^(-1/2).
    EXPECT_NEAR(force_restore_soil_ice_inertia(Real(4.0 * 86400.0)), Real(2.0) * c_ice_day,
                c_ice_day * tol * Real(10.0));
}

TEST(ForceRestoreSoilIce, ParamsComeFromTheInputs)
{
    RadChoice rc;
    rc.seb_moisture_layer_depth_m = Real(0.05);
    rc.seb_deep_layer_depth_m = Real(2.0);
    rc.seb_soil_porosity = Real(0.4);
    rc.seb_surface_heat_capacity = Real(9.0e4);
    rc.seb_restore_timescale_s = Real(86400.0);
    rc.seb_snow_critical_swe_kg_m2 = Real(12.0);
    rc.seb_leaf_area_index = Real(3.0);
    const ForceRestoreSoilIceParams bare = ForceRestoreSoilIce::params(rc);
    EXPECT_EQ(bare.d_s, Real(0.05));
    EXPECT_EQ(bare.d_2, Real(2.0));
    EXPECT_EQ(bare.w_sat, Real(0.4));
    EXPECT_EQ(bare.c_s, Real(9.0e4));
    EXPECT_NEAR(bare.c_ice, c_ice_day, c_ice_day * tol * Real(10.0));
    EXPECT_EQ(bare.c_soil, Real(2.0e6));
    EXPECT_EQ(bare.w_crn, Real(12.0));
    // The leaf area index counts only with a vegetation type.
    EXPECT_EQ(bare.lai, Real(0.0));
    rc.seb_vegetation_type = 10;
    EXPECT_EQ(ForceRestoreSoilIce::params(rc).lai, Real(3.0));
}

TEST(ForceRestoreSoilIce, CanopyFactorIsEq11)
{
    EXPECT_EQ(force_restore_soil_ice_canopy_factor(Real(0.0), Real(0.0)), Real(1.0));
    // (1 - 1/5)(1 - 3/30) = 0.72
    EXPECT_NEAR(force_restore_soil_ice_canopy_factor(Real(1.0), Real(3.0)), Real(0.72), tol);
    // (1 - 0.5/5)(1 - 6/30) = 0.72
    EXPECT_NEAR(force_restore_soil_ice_canopy_factor(Real(0.5), Real(6.0)), Real(0.72), tol);
    // A leaf area index of K_3 = 30 or more stops the phase change; never negative.
    EXPECT_EQ(force_restore_soil_ice_canopy_factor(Real(1.0), Real(30.0)), Real(0.0));
    EXPECT_EQ(force_restore_soil_ice_canopy_factor(Real(1.0), Real(45.0)), Real(0.0));
    EXPECT_EQ(force_restore_soil_ice_canopy_factor(std::numeric_limits<Real>::quiet_NaN(), Real(1.0)),
              Real(0.0));
}

TEST(ForceRestoreSoilIce, AvailableWaterIsEq12)
{
    // Eq. (12a): (w - w_min) / w_sat
    EXPECT_NEAR(force_restore_soil_ice_eps_freeze(Real(0.28), Real(0.45)), Real(0.27) / Real(0.45), tol);
    EXPECT_EQ(force_restore_soil_ice_eps_freeze(Real(0.01), Real(0.45)), Real(0.0));
    EXPECT_EQ(force_restore_soil_ice_eps_freeze(Real(0.005), Real(0.45)), Real(0.0));
    // Eq. (12b): w_f / (w_sat - w_min)
    EXPECT_NEAR(force_restore_soil_ice_eps_melt(Real(0.11), Real(0.45)), Real(0.11) / Real(0.44), tol);
    EXPECT_EQ(force_restore_soil_ice_eps_melt(Real(0.0), Real(0.45)), Real(0.0));
    EXPECT_EQ(force_restore_soil_ice_eps_melt(Real(0.6), Real(0.45)), Real(1.0));
}

TEST(ForceRestoreSoilIce, IceDepthIsEq15AndItsLimitEq14)
{
    // Eq. (15): z_f = d_2 w_pf / (w_pf + w_p)
    EXPECT_NEAR(force_restore_soil_ice_depth(Real(0.1), Real(0.3), Real(2.0)), Real(0.5), tol);
    EXPECT_EQ(force_restore_soil_ice_depth(Real(0.0), Real(0.3), Real(2.0)), Real(0.0));
    EXPECT_NEAR(force_restore_soil_ice_depth(Real(0.2), Real(0.0), Real(2.0)), Real(2.0), tol);
    EXPECT_EQ(force_restore_soil_ice_depth(Real(0.0), Real(0.0), Real(2.0)), Real(0.0));
    // Eq. (14) with 1 / C_G = C_s: z_fmax = 4 C_s / c_g, and c_g the soil's heat capacity
    // at its liquid water content: 0.3 * 4.188e6 + 0.55 * 2e6 + 0.15 * 1004.64 J/m^3/K.
    const ForceRestoreSoilIceParams prm = base();
    const Real c_g = Real(0.3) * Real(4.188e6) + Real(0.55) * Real(2.0e6) + Real(0.15) * Real(1004.64);
    EXPECT_NEAR(force_restore_soil_ice_max_depth(Real(0.3), prm), Real(4.0) * Real(1.2e5) / c_g,
                tol);
    // About 0.2 m for this soil: the layer the daily wave reaches.
    EXPECT_NEAR(force_restore_soil_ice_max_depth(Real(0.3), prm), Real(0.2036), Real(1.0e-4));
}

TEST(ForceRestoreSoilIce, SurfaceFreezeIsEq9aWhenTheHeatLimits)
{
    const ForceRestoreSoilIceParams prm = base();
    const Real dt = Real(1.0);
    Real t = t_f - Real(4.0), w = Real(0.30), w_f = Real(0.0);
    const Real eps = (Real(0.30) - w_min) / Real(0.45);
    // Eq. (9a), first argument, times dt: eps (T_f - T_s) / (C_I L_f) dt / tau_i.
    const Real euler = eps * Real(4.0) * c_ice_day / l_f * dt / tau_i;
    // Integrated exactly over the step (the relaxation of T_s toward T_f).
    const Real rate = eps * c_ice_day / (tau_i * Real(1.2e5));
    const Real exact = Real(1.2e5) * Real(4.0) * (Real(1.0) - std::exp(-rate * dt)) / l_f;
    const Real m = force_restore_soil_ice_layer(t, w, w_f, prm.d_s, prm.d_s, Real(1.0), prm.c_s, Real(1.0),
                                                true, dt, prm);
    EXPECT_NEAR(m, exact, exact * Real(1.0e3) * tol);
    // For rate * dt << 1 the exact integral is B00's rate times dt.
    EXPECT_NEAR(m, euler, euler * rate * dt);
    EXPECT_GT(m, Real(0.0));
    // Eqs. (4), (6): the layer's water moves from liquid to ice.
    EXPECT_NEAR(w_f, m / (rho_w * Real(0.1)), tol);
    EXPECT_NEAR(w, Real(0.30) - m / (rho_w * Real(0.1)), tol);
    // Eq. (1): the latent heat warms the layer.
    EXPECT_NEAR(t, t_f - Real(4.0) + l_f * m / Real(1.2e5), Real(1.0e3) * tol);
}

TEST(ForceRestoreSoilIce, SurfaceFreezeIsEq9aWhenTheWaterLimits)
{
    const ForceRestoreSoilIceParams prm = base();
    const Real dt = Real(10.0);
    // Little liquid water above w_min, and a cold surface with a small heat capacity.
    ForceRestoreSoilIceParams thin = prm;
    thin.c_s = Real(1.0e7);
    Real t = t_f - Real(30.0), w = Real(0.0101), w_f = Real(0.0);
    // The heat argument uses eps = (w - w_min) / w_sat, so make the water the smaller one
    // by a large factor in the heat argument: K_s * eps * dT / (C_I L_f) against
    // rho_w d_s (w - w_min). Their ratio is dT c_ice / (w_sat L_f rho_w d_s) = 0.34 here,
    // so the heat still limits; raise it with a thicker ice coefficient.
    thin.c_ice = Real(1.0e8);
    // Eq. (9a), second argument, over the step: rho_w d_s (w - w_min) (1 - exp(-dt/tau_i)).
    const Real by_water = rho_w * Real(0.1) * Real(0.0001) * (Real(1.0) - std::exp(-dt / tau_i));
    const Real m = force_restore_soil_ice_layer(t, w, w_f, thin.d_s, thin.d_s, Real(1.0), thin.c_s,
                                                Real(1.0), true, dt, thin);
    EXPECT_NEAR(m, by_water, by_water * (sizeof(Real) == 8 ? Real(1.0e-6) : Real(1.0e-2)));
    // For dt << tau_i it is B00's (1/tau_i) rho_w d_s (w - w_min) dt.
    EXPECT_NEAR(m, rho_w * Real(0.1) * Real(0.0001) * dt / tau_i, by_water * dt / tau_i);
    // The liquid never falls below w_min.
    EXPECT_GE(w, w_min);
}

TEST(ForceRestoreSoilIce, SurfaceMeltIsEq9b)
{
    const ForceRestoreSoilIceParams prm = base();
    const Real dt = Real(1.0);
    Real t = t_f + Real(2.0), w = Real(0.20), w_f = Real(0.11);
    const Real eps = Real(0.11) / (Real(0.45) - w_min);
    const Real rate = eps * c_ice_day / (tau_i * Real(1.2e5));
    // expm1, as the scheme takes it: rate * dt is about 1e-4, and 1 - exp loses three digits
    //    of it in single precision
    const Real exact = Real(1.2e5) * Real(2.0) * (-std::expm1(-rate * dt)) / l_f;
    const Real m = force_restore_soil_ice_layer(t, w, w_f, prm.d_s, prm.d_s, Real(1.0), prm.c_s, Real(1.0),
                                                true, dt, prm);
    // Melt is returned negative.
    EXPECT_NEAR(-m, exact, exact * Real(1.0e3) * tol);
    // The melt the layer can take is a change of w_f, so in single precision it is only good
    //    to an ulp or two of w_f (0.11 here, against a change of 8e-7)
    const Real w_res = Real(4.0) * std::numeric_limits<Real>::epsilon() * Real(0.11) * rho_w * Real(0.1);
    EXPECT_NEAR(-m, eps * Real(2.0) * c_ice_day / l_f * dt / tau_i, exact * rate * dt + w_res);
    EXPECT_NEAR(w_f, Real(0.11) + m / (rho_w * Real(0.1)), tol);
    EXPECT_NEAR(w, Real(0.20) - m / (rho_w * Real(0.1)), tol);
    // Eq. (1): melting cools the layer.
    EXPECT_NEAR(t, t_f + Real(2.0) + l_f * m / Real(1.2e5), Real(1.0e3) * tol);
    EXPECT_LT(t, t_f + Real(2.0));

    // Second argument of Eq. (9b): the ice there is, a trace under a hot surface.
    Real t2 = t_f + Real(40.0), w2 = Real(0.20), w_f2 = Real(1.0e-9);
    ForceRestoreSoilIceParams fast = prm;
    fast.c_ice = Real(1.0e12);
    const Real by_ice = rho_w * Real(0.1) * Real(1.0e-9) * (Real(1.0) - std::exp(-dt / tau_i));
    const Real m2 = force_restore_soil_ice_layer(t2, w2, w_f2, fast.d_s, fast.d_s, Real(1.0), fast.c_s,
                                                 Real(1.0), true, dt, fast);
    // As above, to an ulp or two of the ice there was (1e-9)
    const Real w_res2 = Real(4.0) * std::numeric_limits<Real>::epsilon() * Real(1.0e-9) * rho_w * Real(0.1);
    EXPECT_NEAR(-m2, by_ice, by_ice * Real(1.0e-6) + w_res2);
    EXPECT_GE(w_f2, Real(0.0));
}

TEST(ForceRestoreSoilIce, NothingMovesAtTheFreezingPointOrWithoutIceAboveIt)
{
    const ForceRestoreSoilIceParams prm = base();
    Real t = t_f, w = Real(0.3), w_f = Real(0.1);
    EXPECT_EQ(force_restore_soil_ice_layer(t, w, w_f, prm.d_s, prm.d_s, Real(1.0), prm.c_s, Real(1.0), true,
                                           Real(10.0), prm), Real(0.0));
    EXPECT_EQ(t, t_f); EXPECT_EQ(w, Real(0.3)); EXPECT_EQ(w_f, Real(0.1));
    Real t2 = t_f + Real(5.0), w2 = Real(0.3), w_f2 = Real(0.0);
    EXPECT_EQ(force_restore_soil_ice_layer(t2, w2, w_f2, prm.d_s, prm.d_s, Real(1.0), prm.c_s, Real(1.0),
                                           true, Real(10.0), prm), Real(0.0));
    EXPECT_EQ(t2, t_f + Real(5.0));
    // Below T_f with the liquid at w_min: Eq. (12a) gives no water to freeze.
    Real t3 = t_f - Real(5.0), w3 = w_min, w_f3 = Real(0.2);
    EXPECT_EQ(force_restore_soil_ice_layer(t3, w3, w_f3, prm.d_s, prm.d_s, Real(1.0), prm.c_s, Real(1.0),
                                           true, Real(10.0), prm), Real(0.0));
    EXPECT_EQ(t3, t_f - Real(5.0));
}

TEST(ForceRestoreSoilIce, TheTemperatureNeverCrossesTheFreezingPoint)
{
    // A thin surface (small C_s) and steps far longer than tau_i: forward Euler with B00's
    // rate would overshoot T_f; the exact relaxation does not.
    ForceRestoreSoilIceParams prm = base();
    prm.c_s = Real(2.0e3);
    for (const Real dt : {Real(1.0), Real(600.0), Real(3600.0), Real(86400.0), Real(1.0e7)}) {
        Real t = t_f - Real(10.0), w = Real(0.40), w_f = Real(0.0);
        const Real m = force_restore_soil_ice_layer(t, w, w_f, prm.d_s, prm.d_s, Real(1.0), prm.c_s,
                                                    Real(1.0), true, dt, prm);
        EXPECT_GT(m, Real(0.0)) << "dt = " << dt;
        EXPECT_LE(t, t_f) << "dt = " << dt;
        EXPECT_GE(w, w_min) << "dt = " << dt;
        EXPECT_NEAR(prm.c_s * (t - (t_f - Real(10.0))), l_f * m, l_f * m * Real(1.0e3) * tol + Real(1.0e4) * tol)
            << "dt = " << dt;
        Real t2 = t_f + Real(10.0), w2 = Real(0.10), w_f2 = Real(0.30);
        const Real m2 = force_restore_soil_ice_layer(t2, w2, w_f2, prm.d_s, prm.d_s, Real(1.0), prm.c_s,
                                                     Real(1.0), true, dt, prm);
        EXPECT_LT(m2, Real(0.0)) << "dt = " << dt;
        EXPECT_GE(t2, t_f) << "dt = " << dt;
        EXPECT_GE(w_f2, Real(0.0)) << "dt = " << dt;
    }
}

TEST(ForceRestoreSoilIce, IceFillsThePoresUpToThePorosityLessWMin)
{
    // Eqs. (6)-(7): w_f <= w_sat - w_min. A layer whose ice is at that bound takes no more,
    // even with liquid water above w_min (a state the hydrology's bounds do not allow, but
    // an initial state may hold).
    const ForceRestoreSoilIceParams prm = base();
    Real t = t_f - Real(20.0), w = Real(0.2), w_f = Real(0.44);
    EXPECT_EQ(force_restore_soil_ice_layer(t, w, w_f, prm.d_s, prm.d_s, Real(1.0), prm.c_s, Real(1.0), true,
                                           Real(100.0), prm), Real(0.0));
    EXPECT_EQ(w_f, Real(0.44));
}

TEST(ForceRestoreSoilIce, SnowCoverScalesThePhaseChangeEq8)
{
    ForceRestoreSoilIceParams prm = base();
    const Real dt = Real(1.0);
    auto freeze = [&] (Real w_n) {
        Real t_s = t_f - Real(4.0), t_d = t_f, q_s = Real(0.3), q_d = Real(0.3);
        Real w_sf = Real(0.0), w_pf = Real(0.0);
        return force_restore_soil_ice_step(t_s, t_d, q_s, q_d, w_sf, w_pf, w_n, Real(0.0), prm.c_s, dt, prm)
               .sfc_freeze;
    };
    const Real bare = freeze(Real(0.0));
    // p_ng = W_n / (W_n + W_crn): 5 / 15 = 1/3 with W_crn = 10 kg/m^2. For rate * dt << 1
    // the freeze is (1 - p_ng) times the bare one.
    const Real shallow = freeze(Real(5.0));
    EXPECT_NEAR(shallow / bare, Real(2.0) / Real(3.0), Real(1.0e-4));
    // Deep snow: nearly none.
    EXPECT_LT(freeze(Real(1.0e6)), bare * Real(2.0e-5));
    EXPECT_GT(bare, Real(0.0));
    // The critical snow water equivalent is the snow layer's input.
    prm.w_crn = Real(20.0);
    EXPECT_NEAR(freeze(Real(5.0)) / bare, Real(0.8), Real(1.0e-4));
}

TEST(ForceRestoreSoilIce, CanopyScalesTheSurfaceLayerOnly)
{
    ForceRestoreSoilIceParams prm = base();
    prm.lai = Real(3.0);
    const Real dt = Real(1.0);
    Real t_s = t_f - Real(4.0), t_d = t_f - Real(4.0), q_s = Real(0.3), q_d = Real(0.3);
    Real w_sf = Real(0.0), w_pf = Real(0.0);
    const ForceRestoreSoilIceFluxes veg = force_restore_soil_ice_step(
        t_s, t_d, q_s, q_d, w_sf, w_pf, Real(0.0), Real(1.0), prm.c_s, dt, prm);
    Real t_s2 = t_f - Real(4.0), t_d2 = t_f - Real(4.0), q_s2 = Real(0.3), q_d2 = Real(0.3);
    Real w_sf2 = Real(0.0), w_pf2 = Real(0.0);
    const ForceRestoreSoilIceFluxes bare = force_restore_soil_ice_step(
        t_s2, t_d2, q_s2, q_d2, w_sf2, w_pf2, Real(0.0), Real(0.0), prm.c_s, dt, prm);
    // Eq. (11): K_s = 0.72 in Eq. (9a); none in Eq. (10a).
    EXPECT_NEAR(veg.sfc_freeze / bare.sfc_freeze, Real(0.72), Real(1.0e-4));
    EXPECT_EQ(veg.deep_freeze, bare.deep_freeze);
    EXPECT_GT(bare.deep_freeze, Real(0.0));
}

TEST(ForceRestoreSoilIce, DeepLayerIsEq10WithItsOwnDepths)
{
    const ForceRestoreSoilIceParams prm = base();
    const Real dt = Real(1.0);
    Real t_s = t_f, t_d = t_f - Real(3.0), q_s = Real(0.3), q_d = Real(0.25);
    Real w_sf = Real(0.0), w_pf = Real(0.0);
    const ForceRestoreSoilIceFluxes f = force_restore_soil_ice_step(
        t_s, t_d, q_s, q_d, w_sf, w_pf, Real(0.0), Real(0.0), prm.c_s, dt, prm);
    const Real eps = (Real(0.25) - w_min) / Real(0.45);
    const Real rate = eps * c_ice_day / (tau_i * Real(1.2e5));
    const Real exact = Real(1.2e5) * Real(3.0) * (Real(1.0) - std::exp(-rate * dt)) / l_f;
    EXPECT_NEAR(f.deep_freeze, exact, exact * Real(1.0e3) * tol);
    EXPECT_EQ(f.sfc_freeze, Real(0.0));
    EXPECT_EQ(f.sfc_melt, Real(0.0));
    EXPECT_EQ(f.deep_melt, Real(0.0));
    // Eq. (7): the ice is that of the layer d_2 - d_s; Eq. (5): the liquid is the mean of d_2.
    EXPECT_NEAR(w_pf, f.deep_freeze / (rho_w * Real(0.9)), tol);
    EXPECT_NEAR(q_d, Real(0.25) - f.deep_freeze / (rho_w * Real(1.0)), tol);
    // Eq. (2): the latent heat warms T_2.
    EXPECT_NEAR(t_d, t_f - Real(3.0) + l_f * f.deep_freeze / Real(1.2e5), Real(1.0e3) * tol);
    // The surface layer was at T_f: untouched.
    EXPECT_EQ(t_s, t_f);
    EXPECT_EQ(q_s, Real(0.3));
}

TEST(ForceRestoreSoilIce, DeepFreezingStopsAtTheDepthLimitEq13)
{
    const ForceRestoreSoilIceParams prm = base();
    // z_fmax = 4 C_s / c_g is about 0.2 m here; z_f = d_2 w_pf / (w_pf + q_deep).
    const Real q_deep = Real(0.3);
    const Real z_max = force_restore_soil_ice_max_depth(q_deep, prm);
    // Just below the limit the deep water freezes; at or above it, none (delta_pf = 0).
    const Real w_below = Real(0.99) * z_max * q_deep / (prm.d_2 - Real(0.99) * z_max);
    const Real w_above = Real(1.01) * z_max * q_deep / (prm.d_2 - Real(1.01) * z_max);
    for (const bool below : {true, false}) {
        Real t_s = t_f, t_d = t_f - Real(3.0), q_s = Real(0.3), q_d = q_deep;
        Real w_sf = Real(0.0), w_pf = below ? w_below : w_above;
        const ForceRestoreSoilIceFluxes f = force_restore_soil_ice_step(
            t_s, t_d, q_s, q_d, w_sf, w_pf, Real(0.0), Real(0.0), prm.c_s, Real(1.0), prm);
        if (below) {
            EXPECT_GT(f.deep_freeze, Real(0.0));
        } else {
            EXPECT_EQ(f.deep_freeze, Real(0.0));
            EXPECT_EQ(t_d, t_f - Real(3.0));
        }
    }
    // The limit does not stop the melt.
    Real t_s = t_f, t_d = t_f + Real(3.0), q_s = Real(0.3), q_d = q_deep;
    Real w_sf = Real(0.0), w_pf = w_above;
    EXPECT_GT(force_restore_soil_ice_step(t_s, t_d, q_s, q_d, w_sf, w_pf, Real(0.0), Real(0.0), prm.c_s,
                                          Real(1.0), prm).deep_melt, Real(0.0));
}

TEST(ForceRestoreSoilIce, EachLayerConservesItsWaterAndHeat)
{
    const ForceRestoreSoilIceParams prm = base();
    struct Case { Real t_s, t_d, q_s, q_d, w_sf, w_pf, w_n, veg, dt; };
    const Case cases[] = {
        {t_f - Real(8.0), t_f - Real(2.0), Real(0.35), Real(0.30), Real(0.02), Real(0.01), Real(0.0), Real(0.0), Real(1.0)},
        {t_f + Real(6.0), t_f + Real(1.0), Real(0.15), Real(0.20), Real(0.20), Real(0.10), Real(3.0), Real(0.7), Real(30.0)},
        {t_f - Real(1.0), t_f + Real(4.0), Real(0.05), Real(0.25), Real(0.30), Real(0.15), Real(0.0), Real(1.0), Real(900.0)},
        {t_f + Real(0.5), t_f - Real(9.0), Real(0.40), Real(0.40), Real(0.00), Real(0.00), Real(40.0), Real(0.0), Real(7200.0)},
    };
    for (const Case& c : cases) {
        Real t_s = c.t_s, t_d = c.t_d, q_s = c.q_s, q_d = c.q_d, w_sf = c.w_sf, w_pf = c.w_pf;
        const ForceRestoreSoilIceFluxes f = force_restore_soil_ice_step(
            t_s, t_d, q_s, q_d, w_sf, w_pf, c.w_n, c.veg, prm.c_s, c.dt, prm);
        const Real net_s = f.sfc_freeze - f.sfc_melt;
        const Real net_p = f.deep_freeze - f.deep_melt;
        const Real wtol = Real(1.0e3) * tol;
        // Water: rho_w d_s (dq_s + dw_sf) = 0 and rho_w [d_2 dq_deep + (d_2 - d_s) dw_pf] = 0.
        EXPECT_NEAR(rho_w * prm.d_s * (w_sf - c.w_sf), net_s, wtol);
        EXPECT_NEAR(rho_w * prm.d_s * (q_s - c.q_s), -net_s, wtol);
        EXPECT_NEAR(rho_w * (prm.d_2 - prm.d_s) * (w_pf - c.w_pf), net_p, wtol);
        EXPECT_NEAR(rho_w * prm.d_2 * (q_d - c.q_d), -net_p, wtol);
        // Heat: C_s dT = L_f (frozen - melted).
        EXPECT_NEAR(prm.c_s * (t_s - c.t_s), l_f * net_s, Real(1.0e9) * tol);
        EXPECT_NEAR(prm.c_s * (t_d - c.t_d), l_f * net_p, Real(1.0e9) * tol);
        // One direction per layer per step, and the bounds of Eqs. (4)-(7).
        EXPECT_TRUE(f.sfc_freeze == Real(0.0) || f.sfc_melt == Real(0.0));
        EXPECT_TRUE(f.deep_freeze == Real(0.0) || f.deep_melt == Real(0.0));
        EXPECT_GE(w_sf, Real(0.0)); EXPECT_GE(w_pf, Real(0.0));
        EXPECT_LE(w_sf, prm.w_sat - w_min + tol); EXPECT_LE(w_pf, prm.w_sat - w_min + tol);
    }
}

// B00 Eq. (1): the surface layer takes its latent heat with the heat capacity of the surface
// C_T that the balance uses (with the snow in it under erf.radiation.seb_snow_ageing_enable),
// Eq. (2): the deep layer with the soil's, C_s here. The rate r = K_s eps / (tau_i C_I C) and
// the heat bound C (T_f - T) of the surface layer both take C_T.
TEST(ForceRestoreSoilIce, SurfaceLatentHeatUsesTheSurfaceHeatCapacityEq1)
{
    const ForceRestoreSoilIceParams prm = base();
    // A step of an hour: r dt is of order one, so C_T sets the mass through
    // 1 - exp(-r dt) (for r dt << 1 the mass C (T_f - T) r dt / L_f does not depend on C).
    const Real dt = Real(3600.0);
    for (const Real c_t : {Real(0.4) * prm.c_s, Real(3.0) * prm.c_s}) {
        // Freezing surface (heat limited), melting deep layer.
        Real t_s = t_f - Real(5.0), t_d = t_f + Real(2.0), q_s = Real(0.30), q_d = Real(0.28);
        Real w_sf = Real(0.02), w_pf = Real(0.01);
        const ForceRestoreSoilIceFluxes f = force_restore_soil_ice_step(
            t_s, t_d, q_s, q_d, w_sf, w_pf, Real(0.0), Real(0.0), c_t, dt, prm);
        // The same column with C_T = C_s.
        Real t_s0 = t_f - Real(5.0), t_d0 = t_f + Real(2.0), q_s0 = Real(0.30), q_d0 = Real(0.28);
        Real w_sf0 = Real(0.02), w_pf0 = Real(0.01);
        const ForceRestoreSoilIceFluxes f0 = force_restore_soil_ice_step(
            t_s0, t_d0, q_s0, q_d0, w_sf0, w_pf0, Real(0.0), Real(0.0), prm.c_s, dt, prm);

        // Surface: the closed form of B00 Eq. (9a) with C_T, computed apart from the code.
        const Real eps = (Real(0.30) - w_min) / prm.w_sat;
        const Real rate = eps * c_ice_day / (tau_i * c_t);
        const Real freeze = c_t * Real(5.0) * (Real(1.0) - std::exp(-rate * dt)) / l_f;
        EXPECT_NEAR(f.sfc_freeze, freeze, Real(1.0e3) * tol * freeze);
        EXPECT_EQ(f.sfc_melt, Real(0.0));
        // Heat: C_T dT_s = L_f m_s (B00 Eq. 1), not C_s dT_s.
        EXPECT_NEAR(c_t * (t_s - (t_f - Real(5.0))), l_f * f.sfc_freeze, Real(1.0e9) * tol);
        EXPECT_GT(std::abs(prm.c_s * (t_s - (t_f - Real(5.0))) - l_f * f.sfc_freeze),
                  Real(0.1) * l_f * f.sfc_freeze);
        // The surface mass differs from that with C_s by more than 10 %: C_T enters the rate.
        EXPECT_GT(std::abs(f.sfc_freeze - f0.sfc_freeze), Real(0.1) * f0.sfc_freeze);
        // Deep layer: B00 Eq. (2) with C_s, the same as with C_T = C_s.
        EXPECT_EQ(f.deep_melt, f0.deep_melt);
        EXPECT_EQ(f.deep_freeze, f0.deep_freeze);
        EXPECT_EQ(t_d, t_d0);
        EXPECT_EQ(q_d, q_d0);
        EXPECT_EQ(w_pf, w_pf0);
        EXPECT_NEAR(prm.c_s * (t_d - (t_f + Real(2.0))), -l_f * f.deep_melt, Real(1.0e9) * tol);
    }
    // A heat capacity that is not finite and positive moves nothing in the surface layer.
    for (const Real bad : {Real(0.0), Real(-1.0), std::numeric_limits<Real>::quiet_NaN()}) {
        Real t_s = t_f - Real(5.0), t_d = t_f - Real(5.0), q_s = Real(0.30), q_d = Real(0.28);
        Real w_sf = Real(0.02), w_pf = Real(0.0);
        const ForceRestoreSoilIceFluxes f = force_restore_soil_ice_step(
            t_s, t_d, q_s, q_d, w_sf, w_pf, Real(0.0), Real(0.0), bad, dt, prm);
        EXPECT_EQ(f.sfc_freeze, Real(0.0));
        EXPECT_EQ(t_s, t_f - Real(5.0));
        EXPECT_EQ(w_sf, Real(0.02));
    }
}

TEST(ForceRestoreSoilIce, PorosityLeftToTheWaterIsEq16)
{
    EXPECT_EQ(force_restore_soil_ice_porosity(Real(0.45), Real(0.0)), Real(0.45));
    EXPECT_NEAR(force_restore_soil_ice_porosity(Real(0.45), Real(0.15)), Real(0.30), tol);
    // w_min <= w_sat* <= w_sat
    EXPECT_EQ(force_restore_soil_ice_porosity(Real(0.45), Real(0.449)), w_min);
    EXPECT_EQ(force_restore_soil_ice_porosity(Real(0.45), Real(-0.1)), Real(0.45));
}

TEST(ForceRestoreSoilIce, HydrologyRunsOffAndDrainsWithThePoresTheIceLeaves)
{
    ForceRestoreHydrologyParams hp;
    hp.d_s = Real(0.1); hp.d_2 = Real(1.0); hp.tau = Real(86400.0);
    hp.w_fc = Real(0.30); hp.w_sat = Real(0.45); hp.c3 = Real(0.5);
    hp.q_min = Real(0.0); hp.q_max = Real(1.0);
    hp.rain = true; hp.deep = true; hp.drain = true;
    const Real dt = Real(10.0);
    const Real p = Real(0.5);   // 5 kg/m^2 of rain in the step

    // Without ice the two calls are the same arithmetic: bit for bit.
    {
        Real q_s = Real(0.40), q_d = Real(0.35), t_d = Real(280.0);
        Real q_s0 = q_s, q_d0 = q_d, t_d0 = t_d;
        const ForceRestoreHydrologyFluxes a =
            force_restore_hydrology_step(q_s, q_d, t_d, Real(285.0), p, Real(0.0), dt, hp);
        const ForceRestoreHydrologyFluxes b =
            force_restore_hydrology_step(q_s0, q_d0, t_d0, Real(285.0), p, Real(0.0), dt, hp,
                                         Real(0.0), Real(0.0));
        EXPECT_EQ(a.runoff, b.runoff); EXPECT_EQ(a.drainage, b.drainage);
        EXPECT_EQ(q_s, q_s0); EXPECT_EQ(q_d, q_d0); EXPECT_EQ(t_d, t_d0);
        // 0.40 + 5 / 100 = 0.45: exactly full, no surface runoff.
        EXPECT_NEAR(a.runoff, Real(0.0), Real(1.0e3) * tol);
    }
    // Surface ice of 0.03: the layer holds 0.42 (Eq. 16), so 3 kg/m^2 of the rain runs off.
    {
        Real q_s = Real(0.40), q_d = Real(0.20), t_d = Real(280.0);
        const ForceRestoreHydrologyFluxes f =
            force_restore_hydrology_step(q_s, q_d, t_d, Real(285.0), p, Real(0.0), dt, hp,
                                         Real(0.03), Real(0.0));
        EXPECT_NEAR(f.runoff, Real(3.0), Real(1.0e3) * tol);
        EXPECT_NEAR(q_s, Real(0.42), tol);
        // The 2 kg/m^2 that infiltrated: q_deep 0.202, below field capacity, no drainage.
        EXPECT_NEAR(q_d, Real(0.202), tol);
        EXPECT_EQ(f.drainage, Real(0.0));
    }
    // Deep ice of 0.15 in the layer d_2 - d_s = 0.9 m is 0.135 of the 1 m column: the
    // column holds 0.315 (Eq. 16), and its field capacity is 0.30 * (0.315 / 0.45) = 0.21
    // (Eq. 17a).
    {
        Real q_s = Real(0.10), q_d = Real(0.26), t_d = Real(280.0);
        const ForceRestoreHydrologyFluxes f =
            force_restore_hydrology_step(q_s, q_d, t_d, Real(285.0), Real(0.0), Real(0.0), dt, hp,
                                         Real(0.0), Real(0.15));
        const Real removed = Real(0.05) * (Real(1.0) - std::exp(-Real(0.5) * dt / Real(86400.0)));
        EXPECT_NEAR(f.drainage, rho_w * Real(1.0) * removed, Real(1.0e3) * tol);
        EXPECT_GT(f.drainage, Real(0.0));
        // Without the ice 0.26 is below field capacity: no drainage.
        Real q_s2 = Real(0.10), q_d2 = Real(0.26), t_d2 = Real(280.0);
        EXPECT_EQ(force_restore_hydrology_step(q_s2, q_d2, t_d2, Real(285.0), Real(0.0), Real(0.0),
                                               dt, hp).drainage, Real(0.0));
        // Above the reduced porosity the column runs off.
        Real q_s3 = Real(0.10), q_d3 = Real(0.345), t_d3 = Real(280.0);
        ForceRestoreHydrologyParams nodrain = hp;
        nodrain.drain = false;
        const ForceRestoreHydrologyFluxes g =
            force_restore_hydrology_step(q_s3, q_d3, t_d3, Real(285.0), Real(0.0), Real(0.0), dt,
                                         nodrain, Real(0.0), Real(0.15));
        EXPECT_NEAR(g.runoff, rho_w * Real(1.0) * Real(0.03), Real(1.0e3) * tol);
        EXPECT_NEAR(q_d3, Real(0.315), tol);
    }
}

TEST(ForceRestoreSoilIce, FreezingASaturatedColumnMakesNoRunoff)
{
    // The deep ice takes its water from q_deep (Eqs. 5, 7), so a saturated column that
    // freezes stays exactly full: the hydrology's bound counts the ice per depth of d_2.
    const ForceRestoreSoilIceParams prm = base();
    ForceRestoreHydrologyParams hp;
    hp.d_s = prm.d_s; hp.d_2 = prm.d_2; hp.tau = Real(86400.0);
    hp.w_fc = Real(0.30); hp.w_sat = prm.w_sat;
    hp.q_min = Real(0.0); hp.q_max = Real(1.0);
    hp.rain = true; hp.deep = true; hp.drain = false;
    Real t_s = t_f, t_d = t_f - Real(15.0), q_s = Real(0.30), q_d = prm.w_sat;
    Real w_sf = Real(0.0), w_pf = Real(0.0);
    Real runoff = Real(0.0), frozen = Real(0.0);
    for (int n = 0; n < 50; ++n) {
        frozen += force_restore_soil_ice_step(t_s, t_d, q_s, q_d, w_sf, w_pf, Real(0.0), Real(0.0), prm.c_s,
                                              Real(600.0), prm).deep_freeze;
        Real t_keep = t_d;   // hold the deep temperature: only the water is under test
        runoff += force_restore_hydrology_step(q_s, q_d, t_keep, t_d, Real(0.0), Real(0.0),
                                               Real(600.0), hp, w_sf, w_pf).runoff;
    }
    EXPECT_GT(frozen, Real(1.0));
    EXPECT_NEAR(runoff, Real(0.0), Real(1.0e6) * tol);
    EXPECT_NEAR(rho_w * (prm.d_2 * q_d + (prm.d_2 - prm.d_s) * w_pf), rho_w * prm.d_2 * prm.w_sat,
                Real(1.0e6) * tol);
}

TEST(ForceRestoreSoilIce, AnHourStepIsCloseToTheCoupledEquations)
{
    // B00 Eqs. (9a), (1), (4) and (6) integrated together with 200000 sub-steps by a
    // separate script (surface layer, C_s = 1.2e5 J/m^2/K, 10 K below T_f, q_s = 0.30,
    // w_sat = 0.45, d_s = 0.1 m, one hour): 2.208259 kg/m^2. The step holds eps at its
    // starting value, so it freezes a little more: within 3 %.
    const ForceRestoreSoilIceParams prm = base();
    Real t = t_f - Real(10.0), w = Real(0.30), w_f = Real(0.0);
    const Real m = force_restore_soil_ice_layer(t, w, w_f, prm.d_s, prm.d_s, Real(1.0), prm.c_s, Real(1.0),
                                                true, Real(3600.0), prm);
    EXPECT_NEAR(m, Real(2.208259), Real(0.03) * Real(2.208259));
    EXPECT_GT(m, Real(2.208259));
    // Forward Euler with B00's rate would give 3.23 kg/m^2 here.
    EXPECT_LT(m, Real(2.3));
}

TEST(ForceRestoreSoilIce, SnowSlowsTheWaterLimitedBranchAtItsOwnRate)
{
    // Eq. (8) on the second argument of Eq. (9a): the rate is (1 - p_ng) / tau_i, so the
    // fraction moved over a step is 1 - exp(-(1 - p_ng) dt / tau_i).
    ForceRestoreSoilIceParams prm = base();
    prm.c_s = Real(1.0e7);
    prm.c_ice = Real(1.0e9);
    const Real dt = Real(3300.0);
    Real t_s = t_f - Real(30.0), t_d = t_f, q_s = Real(0.0101), q_d = Real(0.3);
    Real w_sf = Real(0.0), w_pf = Real(0.0);
    // W_n = W_crn: half covered.
    const ForceRestoreSoilIceFluxes f = force_restore_soil_ice_step(
        t_s, t_d, q_s, q_d, w_sf, w_pf, Real(10.0), Real(0.0), prm.c_s, dt, prm);
    const Real water = rho_w * Real(0.1) * (Real(0.0101) - w_min);
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-6) : Real(1.0e-2);
    EXPECT_NEAR(f.sfc_freeze, water * (Real(1.0) - std::exp(Real(-0.5))), water * rtol);
}

TEST(ForceRestoreSoilIce, SurfaceIceBoundsTheSurfaceWaterWithoutRainToo)
{
    // Without a precipitation source the hydrology has no surface runoff; the pores the
    // surface ice leaves (Eq. 16) still bound q_s, and the water stays in the column.
    ForceRestoreHydrologyParams hp;
    hp.d_s = Real(0.1); hp.d_2 = Real(1.0); hp.tau = Real(86400.0);
    hp.w_fc = Real(0.30); hp.w_sat = Real(0.45);
    hp.q_min = Real(0.0); hp.q_max = Real(1.0);
    hp.rain = false; hp.deep = true; hp.drain = false;
    Real q_s = Real(0.40), q_d = Real(0.20), t_d = Real(270.0);
    const ForceRestoreHydrologyFluxes f =
        force_restore_hydrology_step(q_s, q_d, t_d, Real(270.0), Real(0.0), Real(0.0), Real(10.0),
                                     hp, Real(0.10), Real(0.0));
    EXPECT_NEAR(q_s, Real(0.35), tol);
    EXPECT_EQ(q_d, Real(0.20));
    EXPECT_EQ(f.runoff, Real(0.0));
    // Without ice the same call leaves q_s alone, as before.
    Real q_s2 = Real(0.40), q_d2 = Real(0.20), t_d2 = Real(270.0);
    force_restore_hydrology_step(q_s2, q_d2, t_d2, Real(270.0), Real(0.0), Real(0.0), Real(10.0), hp);
    EXPECT_EQ(q_s2, Real(0.40));
}

TEST(ForceRestoreSoilIce, RestartReadsBothFilesOrNeitherAndRefusesOne)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_soil_freezing_enable = true;
    rc.seb_deep_prognostic_enable = true;
    rc.seb_soil_porosity = Real(0.45);
    rc.seb_soil_ice_sfc_default = Real(0.02);
    rc.seb_soil_ice_deep_default = Real(0.01);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    const Periodicity period = Periodicity::NonPeriodic();
    const std::string chk = "unit_force_restore_soil_ice_chk";
    amrex::UtilCreateCleanDirectory(chk, true);
    amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
    amrex::UtilCreateCleanDirectory(chk + "/Level_1", true);

    ForceRestoreSoilIce written;
    written.resize(2);
    written.define_level(0, rc, ba2d, dm, IntVect(0));
    written.ice(0)->setVal(Real(0.07), ForceRestoreSoilIce::Surface, 1);
    written.ice(0)->setVal(Real(0.03), ForceRestoreSoilIce::Deep, 1);
    written.totals(0)->setVal(Real(5.0));

    // Neither file: a checkpoint without the soil ice. It starts from the inputs, and the
    // note is printed once, not per level.
    {
        ForceRestoreSoilIce ice;
        ice.resize(2);
        ice.define_level(0, rc, ba2d, dm, IntVect(0));
        ice.define_level(1, rc, ba2d, dm, IntVect(0));
        testing::internal::CaptureStdout();
        ice.read_checkpoint(0, chk, period);
        ice.read_checkpoint(1, chk, period);
        const std::string report = testing::internal::GetCapturedStdout();
        const std::string note = "NOTE: the checkpoint has no force-restore soil ice";
        const auto first = report.find(note);
        ASSERT_NE(first, std::string::npos) << report;
        EXPECT_EQ(report.find(note, first + 1), std::string::npos) << report;
        EXPECT_EQ(ice.ice(0)->min(ForceRestoreSoilIce::Surface), Real(0.02));
        EXPECT_EQ(ice.ice(0)->min(ForceRestoreSoilIce::Deep), Real(0.01));
    }

    // Both files: the ice and the totals of the checkpoint.
    written.write_checkpoint(0, chk);
    {
        ForceRestoreSoilIce ice;
        ice.resize(1);
        ice.define_level(0, rc, ba2d, dm, IntVect(0));
        ice.read_checkpoint(0, chk, period);
        EXPECT_EQ(ice.ice(0)->min(ForceRestoreSoilIce::Surface), Real(0.07));
        EXPECT_EQ(ice.ice(0)->max(ForceRestoreSoilIce::Surface), Real(0.07));
        EXPECT_EQ(ice.ice(0)->min(ForceRestoreSoilIce::Deep), Real(0.03));
        EXPECT_EQ(ice.totals(0)->min(ForceRestoreSoilIce::DeepMelt), Real(5.0));
    }

    // A run without soil freezing reading that checkpoint says that the ice is dropped.
    {
        RadChoice rc_off;
        ForceRestoreSoilIce off;
        off.resize(1);
        off.define_level(0, rc_off, ba2d, dm, IntVect(0));
        testing::internal::CaptureStdout();
        off.read_checkpoint(0, chk, period);
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("NOTE: the checkpoint holds force-restore soil ice"),
                  std::string::npos) << report;
        EXPECT_FALSE(off.defined(0));
    }

    // One file without the other: the run stops and names the missing file, instead of
    // starting the ice from the inputs.
    for (const char* missing : {"TwoStream_SoilIceTotals", "TwoStream_SoilIce"}) {
        SCOPED_TRACE(missing);
        amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
        written.write_checkpoint(0, chk);
        const std::string name = MultiFabFileFullPrefix(0, chk, "Level_", missing);
        ASSERT_EQ(std::remove((name + "_H").c_str()), 0);
        ForceRestoreSoilIce ice;
        ice.resize(1);
        ice.define_level(0, rc, ba2d, dm, IntVect(0));
        ScopedThrowOnAbort throw_on_abort;
        try {
            ice.read_checkpoint(0, chk, period);
            ADD_FAILURE() << "read_checkpoint did not stop";
        } catch (const amrex::RuntimeError& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find(std::string("but not ") + name), std::string::npos) << what;
        }
    }
    amrex::FileSystem::RemoveAll(chk);
}

TEST(ForceRestoreSoilIce, StateStepsLandColumnsHoldsFootprintsAndClearsWater)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_soil_freezing_enable = true;
    rc.seb_deep_prognostic_enable = true;
    rc.seb_soil_porosity = Real(0.45);
    rc.seb_surface_heat_capacity = Real(1.2e5);
    rc.seb_restore_timescale_s = Real(86400.0);
    rc.seb_soil_ice_sfc_default = Real(0.02);
    rc.seb_soil_ice_deep_default = Real(0.01);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);

    ForceRestoreSoilIce off;
    off.resize(1);
    RadChoice rc_off;
    off.define_level(0, rc_off, ba2d, dm, IntVect(1, 1, 0));
    EXPECT_FALSE(off.defined(0));
    EXPECT_EQ(off.ice(0), nullptr);

    ForceRestoreSoilIce ice;
    ice.resize(1);
    ice.define_level(0, rc, ba2d, dm, IntVect(1, 1, 0));
    ASSERT_TRUE(ice.defined(0));
    EXPECT_EQ(ice.ice(0)->nComp(), 2);
    EXPECT_EQ(ice.ice(0)->min(ForceRestoreSoilIce::Surface), Real(0.02));
    EXPECT_EQ(ice.ice(0)->min(ForceRestoreSoilIce::Deep), Real(0.01));
    EXPECT_EQ(ice.totals(0)->max(0), Real(0.0));
    const ForceRestoreSoilIceParams prm = ForceRestoreSoilIce::params(rc);

    MultiFab t_s(ba2d, dm, 1, 0), t_d(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_d(ba2d, dm, 1, 0);
    MultiFab foot(ba2d, dm, 1, 0);
    iMultiFab land(ba2d, dm, 1, 0);
    t_s.setVal(t_f - Real(5.0)); t_d.setVal(t_f + Real(2.0));
    q_s.setVal(Real(0.30)); q_d.setVal(Real(0.28));
    // One footprint cell and one water column; the fills are setVal on single-cell boxes
    // (no device lambda in a test body).
    foot.setVal(Real(0.0));
    foot.setVal(Real(1.0), Box(IntVect(1, 2, 0), IntVect(1, 2, 0)), 0, 1);
    land.setVal(1);
    land.setVal(0, Box(IntVect(3, 0, 0), IntVect(3, 0, 0)), 0, 1);

    const Real dt = Real(2.0);
    Real ts_sum = 0.0, ts_max = 0.0, qs_sum = 0.0, qs_max = 0.0;
    const auto ss = ice.step(0, t_s, t_d, q_s, q_d, nullptr, nullptr, 0, &foot, nullptr, dt, prm,
                             ts_sum, ts_max, qs_sum, qs_max, &land);
    EXPECT_EQ(ss.bad_columns, Long(0));
    EXPECT_EQ(ss.columns, Long(14));
    EXPECT_LE(ss.max_water_residual, Real(1.0e3) * tol);
    EXPECT_LE(ss.max_heat_residual, Real(1.0e9) * tol);

    // The expected step of an open land column, from the kernel's closed forms.
    const Real eps_f = (Real(0.30) - w_min) / Real(0.45);
    const Real rate_f = eps_f * c_ice_day / (tau_i * Real(1.2e5));
    const Real freeze = Real(1.2e5) * Real(5.0) * (Real(1.0) - std::exp(-rate_f * dt)) / l_f;
    const Real eps_m = Real(0.01) / (Real(0.45) - w_min);
    const Real rate_m = eps_m * c_ice_day / (tau_i * Real(1.2e5));
    const Real melt = Real(1.2e5) * Real(2.0) * (Real(1.0) - std::exp(-rate_m * dt)) / l_f;
    EXPECT_NEAR(ss.sfc_freeze, Real(14.0) * freeze, Real(1.0e4) * tol);
    EXPECT_NEAR(ss.deep_melt, Real(14.0) * melt, Real(1.0e4) * tol);
    EXPECT_EQ(ss.sfc_melt, Real(0.0));
    EXPECT_EQ(ss.deep_freeze, Real(0.0));
    EXPECT_NEAR(ts_sum, Real(14.0) * (t_f - Real(5.0) + l_f * freeze / Real(1.2e5)), Real(1.0e5) * tol);
    // The q_s statistics are those after the phase change, over the same 14 columns.
    EXPECT_NEAR(qs_sum, Real(14.0) * (Real(0.30) - freeze / Real(100.0)), Real(1.0e2) * tol);
    EXPECT_NEAR(qs_max, Real(0.30) - freeze / Real(100.0), tol);
    EXPECT_LT(qs_max, Real(0.30));

    for (MFIter mfi(t_s); mfi.isValid(); ++mfi) {
        const auto ts = t_s.const_array(mfi);
        const auto td = t_d.const_array(mfi);
        const auto qs = q_s.const_array(mfi);
        const auto w = ice.ice(0)->const_array(mfi);
        const auto tot = ice.totals(0)->const_array(mfi);
        // An open land column.
        EXPECT_NEAR(w(0, 0, 0, ForceRestoreSoilIce::Surface), Real(0.02) + freeze / Real(100.0), tol);
        EXPECT_NEAR(w(0, 0, 0, ForceRestoreSoilIce::Deep), Real(0.01) - melt / Real(900.0), tol);
        EXPECT_NEAR(qs(0, 0, 0), Real(0.30) - freeze / Real(100.0), tol);
        EXPECT_NEAR(ts(0, 0, 0), t_f - Real(5.0) + l_f * freeze / Real(1.2e5), Real(1.0e3) * tol);
        EXPECT_NEAR(td(0, 0, 0), t_f + Real(2.0) - l_f * melt / Real(1.2e5), Real(1.0e3) * tol);
        EXPECT_NEAR(tot(0, 0, 0, ForceRestoreSoilIce::SurfaceFreeze), freeze, Real(1.0e3) * tol);
        EXPECT_NEAR(tot(0, 0, 0, ForceRestoreSoilIce::DeepMelt), melt, Real(1.0e3) * tol);
        EXPECT_EQ(tot(0, 0, 0, ForceRestoreSoilIce::SurfaceMelt), Real(0.0));
        EXPECT_EQ(tot(0, 0, 0, ForceRestoreSoilIce::DeepFreeze), Real(0.0));
        // The footprint keeps its whole state.
        EXPECT_EQ(ts(1, 2, 0), t_f - Real(5.0));
        EXPECT_EQ(qs(1, 2, 0), Real(0.30));
        EXPECT_EQ(w(1, 2, 0, ForceRestoreSoilIce::Surface), Real(0.02));
        EXPECT_EQ(w(1, 2, 0, ForceRestoreSoilIce::Deep), Real(0.01));
        EXPECT_EQ(tot(1, 2, 0, ForceRestoreSoilIce::SurfaceFreeze), Real(0.0));
        // The water column holds no soil ice and keeps its temperature and water.
        EXPECT_EQ(w(3, 0, 0, ForceRestoreSoilIce::Surface), Real(0.0));
        EXPECT_EQ(w(3, 0, 0, ForceRestoreSoilIce::Deep), Real(0.0));
        EXPECT_EQ(ts(3, 0, 0), t_f - Real(5.0));
        EXPECT_EQ(qs(3, 0, 0), Real(0.30));
        EXPECT_EQ(tot(3, 0, 0, ForceRestoreSoilIce::SurfaceFreeze), Real(0.0));
    }

    // The hydrology reads the two ice components for its porosity.
    ForceRestoreHydrology hydro;
    hydro.resize(1);
    hydro.define_level(0, rc, ba2d, dm, IntVect(0));
    ASSERT_TRUE(hydro.defined(0));
    ForceRestoreHydrologyParams hp = ForceRestoreHydrology::params(rc);
    hp.w_sat = Real(0.45); hp.deep = true; hp.rain = false; hp.q_max = Real(1.0);
    MultiFab lh(ba2d, dm, 1, 0);
    lh.setVal(Real(0.0));
    // Fill the column's pores: with the deep ice the column runs off above 0.45 - w_pf.
    q_d.setVal(Real(0.449));
    const auto hs = hydro.step(0, t_s, q_s, q_d, t_d, lh, &foot, dt, hp, ForceRestorePrecipInput{},
                               nullptr, &land, ice.ice(0));
    EXPECT_EQ(hs.columns, Long(14));
    EXPECT_GT(hs.runoff, Real(0.0));
    for (MFIter mfi(q_d); mfi.isValid(); ++mfi) {
        const auto qd = q_d.const_array(mfi);
        const auto w = ice.ice(0)->const_array(mfi);
        EXPECT_NEAR(qd(0, 0, 0), Real(0.45) - Real(0.9) * w(0, 0, 0, ForceRestoreSoilIce::Deep), tol);
        // The footprint and the water column are not the hydrology's.
        EXPECT_EQ(qd(1, 2, 0), Real(0.449));
        EXPECT_EQ(qd(3, 0, 0), Real(0.449));
    }
}

// The state step takes the heat capacity of the surface per column (B00 Eq. 1) where it is
// given, and C_s for the deep layer; its heat residual uses the same C_T.
TEST(ForceRestoreSoilIce, StateTakesTheSurfaceHeatCapacityPerColumn)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_soil_freezing_enable = true;
    rc.seb_deep_prognostic_enable = true;
    rc.seb_soil_porosity = Real(0.45);
    rc.seb_surface_heat_capacity = Real(1.2e5);
    rc.seb_restore_timescale_s = Real(86400.0);
    rc.seb_soil_ice_sfc_default = Real(0.02);
    rc.seb_soil_ice_deep_default = Real(0.0);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    ForceRestoreSoilIce ice;
    ice.resize(1);
    ice.define_level(0, rc, ba2d, dm, IntVect(1, 1, 0));
    ASSERT_TRUE(ice.defined(0));
    const ForceRestoreSoilIceParams prm = ForceRestoreSoilIce::params(rc);

    MultiFab t_s(ba2d, dm, 1, 0), t_d(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_d(ba2d, dm, 1, 0);
    MultiFab c_sfc(ba2d, dm, 1, 0);
    t_s.setVal(t_f - Real(5.0)); t_d.setVal(t_f - Real(1.0));
    q_s.setVal(Real(0.30)); q_d.setVal(Real(0.28));
    // Two heat capacities: C_s and a third of it in column (2, 1).
    const Real c_low = Real(4.0e4);
    c_sfc.setVal(prm.c_s);
    c_sfc.setVal(c_low, Box(IntVect(2, 1, 0), IntVect(2, 1, 0)), 0, 1);

    const Real dt = Real(2.0);
    Real ts_sum = 0.0, ts_max = 0.0, qs_sum = 0.0, qs_max = 0.0;
    const auto ss = ice.step(0, t_s, t_d, q_s, q_d, nullptr, nullptr, 0, nullptr, &c_sfc, dt, prm,
                             ts_sum, ts_max, qs_sum, qs_max);
    EXPECT_EQ(ss.bad_columns, Long(0));
    EXPECT_EQ(ss.columns, Long(16));
    EXPECT_LE(ss.max_heat_residual, Real(1.0e9) * tol);

    const Real eps = (Real(0.30) - w_min) / Real(0.45);
    auto freeze_of = [&] (Real c) {
        const Real rate = eps * c_ice_day / (tau_i * c);
        return c * Real(5.0) * (Real(1.0) - std::exp(-rate * dt)) / l_f;
    };
    const Real f_hi = freeze_of(prm.c_s), f_lo = freeze_of(c_low);
    for (MFIter mfi(t_s); mfi.isValid(); ++mfi) {
        const auto ts = t_s.const_array(mfi);
        const auto td = t_d.const_array(mfi);
        const auto tot = ice.totals(0)->const_array(mfi);
        EXPECT_NEAR(tot(0, 0, 0, ForceRestoreSoilIce::SurfaceFreeze), f_hi, Real(1.0e3) * tol);
        EXPECT_NEAR(tot(2, 1, 0, ForceRestoreSoilIce::SurfaceFreeze), f_lo, Real(1.0e3) * tol);
        EXPECT_NEAR(ts(0, 0, 0), t_f - Real(5.0) + l_f * f_hi / prm.c_s, Real(1.0e3) * tol);
        EXPECT_NEAR(ts(2, 1, 0), t_f - Real(5.0) + l_f * f_lo / c_low, Real(1.0e3) * tol);
        // The surface warms more where C_T is smaller.
        EXPECT_GT(ts(2, 1, 0) - ts(0, 0, 0), Real(1.0e-3) * (ts(0, 0, 0) - (t_f - Real(5.0))));
        // The deep layer does not see C_T: the same in both columns.
        EXPECT_EQ(td(2, 1, 0), td(0, 0, 0));
        EXPECT_EQ(tot(2, 1, 0, ForceRestoreSoilIce::DeepFreeze),
                  tot(0, 0, 0, ForceRestoreSoilIce::DeepFreeze));
    }
}

TEST(ForceRestoreSoilIce, StateRefusesACorruptColumn)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_soil_freezing_enable = true;
    rc.seb_deep_prognostic_enable = true;
    rc.seb_soil_porosity = Real(0.45);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(1, 1, 0)));
    const DistributionMapping dm(ba2d);
    ForceRestoreSoilIce ice;
    ice.resize(1);
    ice.define_level(0, rc, ba2d, dm, IntVect(0));
    MultiFab t_s(ba2d, dm, 1, 0), t_d(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_d(ba2d, dm, 1, 0);
    t_s.setVal(t_f - Real(1.0)); t_d.setVal(t_f); q_s.setVal(Real(0.3)); q_d.setVal(Real(0.3));
    // One column with a negative ice content, one with a non-finite deep temperature.
    ice.ice(0)->setVal(Real(-0.1), Box(IntVect(0, 0, 0), IntVect(0, 0, 0)),
                       ForceRestoreSoilIce::Surface, 1);
    t_d.setVal(std::numeric_limits<Real>::quiet_NaN(), Box(IntVect(1, 1, 0), IntVect(1, 1, 0)), 0, 1);
    Real ts_sum = 0.0, ts_max = 0.0, qs_sum = 0.0, qs_max = 0.0;
    const auto ss = ice.step(0, t_s, t_d, q_s, q_d, nullptr, nullptr, 0, nullptr, nullptr, Real(1.0),
                             ForceRestoreSoilIce::params(rc), ts_sum, ts_max, qs_sum, qs_max);
    EXPECT_EQ(ss.columns, Long(4));
    EXPECT_EQ(ss.bad_columns, Long(2));
}
