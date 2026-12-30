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

#include <ERF_Constants.H>
#include <ERF_ForceRestoreCanopyWater.H>
#include <ERF_ForceRestoreCanopyWaterState.H>
#include <ERF_ForceRestoreHydrology.H>
#include <ERF_ForceRestoreHydrologyState.H>
#include <ERF_MicrophysicsConstants.H>
#include <ERF_RadStruct.H>
#include <ERF_SurfaceMoisture.H>

// The water on the leaves of the force-restore surface (ERF_ForceRestoreCanopyWater.H)
// against Noilhan and Planton (1989, "NP89") Sec. 5 and 6: the capacity (Eq. 24), the wet
// fraction (Eq. 32), one step of the reservoir (Eq. 23), the fluxes of wet leaves and dew
// (Eqs. 29-31), the state class, and what the hydrology takes from it. The expected
// numbers are worked out here from the paper's equations, apart from the code.

namespace {
using amrex::Real;
constexpr Real tol = sizeof(Real) == 8 ? Real(1.0e-13) : Real(1.0e-6);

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

RadChoice canopy_inputs ()
{
    RadChoice rc;
    rc.seb_canopy_interception = true;
    rc.seb_canopy_water_capacity_kg_m2 = Real(0.2);
    return rc;
}
}

TEST(ForceRestoreCanopyWater, CapacityIsEq24)
{
    // W_rmax = 0.2 veg LAI [mm]: 0.2 * 0.8 * 3 = 0.48 kg/m^2.
    EXPECT_NEAR(force_restore_canopy_water_capacity(Real(0.2), Real(0.8), Real(3.0)), Real(0.48), tol);
    EXPECT_EQ(ForceRestoreCanopyWaterParams{}.capacity, Real(0.2));
    EXPECT_EQ(ForceRestoreCanopyWater::params(canopy_inputs()).capacity, Real(0.2));
    RadChoice rc = canopy_inputs();
    rc.seb_canopy_water_capacity_kg_m2 = Real(0.35);
    EXPECT_EQ(ForceRestoreCanopyWater::params(rc).capacity, Real(0.35));
    // No vegetation or no leaves: nothing is held. The fraction is held in [0, 1].
    EXPECT_EQ(force_restore_canopy_water_capacity(Real(0.2), Real(0.0), Real(3.0)), Real(0.0));
    EXPECT_EQ(force_restore_canopy_water_capacity(Real(0.2), Real(0.8), Real(0.0)), Real(0.0));
    EXPECT_NEAR(force_restore_canopy_water_capacity(Real(0.2), Real(1.5), Real(3.0)), Real(0.6), tol);
    EXPECT_EQ(force_restore_canopy_water_capacity(Real(0.2), Real(-0.5), Real(3.0)), Real(0.0));
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_EQ(force_restore_canopy_water_capacity(nan, Real(0.8), Real(3.0)), Real(0.0));
    EXPECT_EQ(force_restore_canopy_water_capacity(Real(0.2), nan, Real(3.0)), Real(0.0));
    EXPECT_EQ(force_restore_canopy_water_capacity(Real(0.2), Real(0.8), nan), Real(0.0));
}

TEST(ForceRestoreCanopyWater, WetFractionIsEq32)
{
    // delta = (W_r / W_rmax)^(2/3): (1/8)^(2/3) = 1/4, (1/27)^(2/3) = 1/9.
    EXPECT_NEAR(force_restore_wet_leaf_fraction(Real(0.06), Real(0.48)), Real(0.25), Real(10.0) * tol);
    EXPECT_NEAR(force_restore_wet_leaf_fraction(Real(1.0), Real(27.0)), Real(1.0) / Real(9.0),
                Real(10.0) * tol);
    EXPECT_EQ(force_restore_wet_leaf_fraction(Real(0.0), Real(0.48)), Real(0.0));
    EXPECT_EQ(force_restore_wet_leaf_fraction(Real(0.48), Real(0.48)), Real(1.0));
    EXPECT_EQ(force_restore_wet_leaf_fraction(Real(0.9), Real(0.48)), Real(1.0));
    // Leaves that can hold nothing are not wet; nor is a negative or non-finite reservoir.
    EXPECT_EQ(force_restore_wet_leaf_fraction(Real(0.1), Real(0.0)), Real(0.0));
    EXPECT_EQ(force_restore_wet_leaf_fraction(Real(-0.1), Real(0.48)), Real(0.0));
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_EQ(force_restore_wet_leaf_fraction(nan, Real(0.48)), Real(0.0));
    EXPECT_EQ(force_restore_wet_leaf_fraction(Real(0.1), nan), Real(0.0));
}

TEST(ForceRestoreCanopyWater, RainOnTheVegetatedFractionFillsTheLeaves)
{
    // Eq. 23, first term: veg P dt = 0.8 * 1e-4 * 600 = 0.048 kg/m^2 on the leaves, and
    // (1 - veg) P dt = 0.012 kg/m^2 straight to the soil.
    Real w = Real(0.1);
    const auto f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(1.0e-4),
                                                   Real(0.0), Real(600.0));
    EXPECT_NEAR(w, Real(0.148), tol);
    EXPECT_NEAR(f.intercepted, Real(0.048), tol);
    EXPECT_NEAR(f.throughfall, Real(0.012), tol);
    EXPECT_EQ(f.drip, Real(0.0));
    EXPECT_EQ(f.dew, Real(0.0));
    EXPECT_EQ(f.evaporated, Real(0.0));
    EXPECT_EQ(f.shortfall, Real(0.0));
}

TEST(ForceRestoreCanopyWater, WaterAboveTheCapacityDripsToTheSoil)
{
    // 0.4 + 0.8 * 1e-3 * 600 = 0.88 kg/m^2 against a capacity of 0.48: 0.40 drips, and
    // with the 0.12 that missed the leaves the soil gets 0.52 of the 0.60 of rain.
    Real w = Real(0.4);
    const auto f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(1.0e-3),
                                                   Real(0.0), Real(600.0));
    EXPECT_NEAR(w, Real(0.48), tol);
    EXPECT_NEAR(f.intercepted, Real(0.48), tol);
    EXPECT_NEAR(f.drip, Real(0.40), Real(10.0) * tol);
    EXPECT_NEAR(f.throughfall, Real(0.52), Real(10.0) * tol);
    // All of the rain is on the leaves or in the soil.
    EXPECT_NEAR((w - Real(0.4)) + f.throughfall, Real(1.0e-3) * Real(600.0), Real(10.0) * tol);
}

TEST(ForceRestoreCanopyWater, LeavesGiveAtMostTheWaterTheyHold)
{
    // Eq. 23, second term: E_r dt = 2e-5 * 600 = 0.012 kg/m^2 from 0.1.
    Real w = Real(0.1);
    auto f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(0.0),
                                             Real(2.0e-5), Real(600.0));
    EXPECT_NEAR(w, Real(0.088), tol);
    EXPECT_NEAR(f.evaporated, Real(0.012), tol);
    EXPECT_EQ(f.shortfall, Real(0.0));
    EXPECT_EQ(f.throughfall, Real(0.0));
    // The same flux asked of 0.005 kg/m^2: the leaves dry, and 0.007 is left to the soil.
    w = Real(0.005);
    f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(0.0), Real(2.0e-5),
                                        Real(600.0));
    EXPECT_EQ(w, Real(0.0));
    EXPECT_NEAR(f.evaporated, Real(0.005), tol);
    EXPECT_NEAR(f.shortfall, Real(0.007), tol);
    // Rain of the same step can be evaporated: 0.8 * 1e-5 * 600 = 0.0048 comes first.
    w = Real(0.005);
    f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(1.0e-5), Real(2.0e-5),
                                        Real(600.0));
    EXPECT_EQ(w, Real(0.0));
    EXPECT_NEAR(f.evaporated, Real(0.0098), tol);
    EXPECT_NEAR(f.shortfall, Real(0.0022), tol);
}

TEST(ForceRestoreCanopyWater, DewFillsTheLeavesAndDripsAboveTheCapacity)
{
    // A downward E_r of 1e-5 kg/m^2/s over 600 s: 0.006 kg/m^2 of dew.
    Real w = Real(0.1);
    auto f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(0.0),
                                             Real(-1.0e-5), Real(600.0));
    EXPECT_NEAR(w, Real(0.106), tol);
    EXPECT_NEAR(f.dew, Real(0.006), tol);
    EXPECT_EQ(f.evaporated, Real(0.0));
    EXPECT_EQ(f.throughfall, Real(0.0));
    // On full leaves the dew drips.
    w = Real(0.478);
    f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(0.0), Real(-1.0e-5),
                                        Real(600.0));
    EXPECT_NEAR(w, Real(0.48), tol);
    EXPECT_NEAR(f.drip, Real(0.004), Real(10.0) * tol);
    EXPECT_NEAR(f.throughfall, Real(0.004), Real(10.0) * tol);
    // Leaves that can hold nothing (LAI = 0) pass all of it on.
    w = Real(0.0);
    f = force_restore_canopy_water_step(w, Real(0.0), Real(0.8), Real(1.0e-4), Real(-1.0e-5),
                                        Real(600.0));
    EXPECT_EQ(w, Real(0.0));
    EXPECT_NEAR(f.throughfall, Real(0.06) + Real(0.006), tol);
}

TEST(ForceRestoreCanopyWater, BadInputsMoveNoWater)
{
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    Real w = Real(0.1);
    auto f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), nan, nan, Real(600.0));
    EXPECT_EQ(w, Real(0.1));
    EXPECT_EQ(f.intercepted + f.dew + f.evaporated + f.drip + f.throughfall, Real(0.0));
    // A negative rain rate is no rain.
    f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(-1.0), Real(0.0), Real(600.0));
    EXPECT_EQ(w, Real(0.1));
    EXPECT_EQ(f.throughfall, Real(0.0));
    // A negative or non-finite reservoir is taken as dry.
    w = Real(-0.3);
    f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(0.0), Real(0.0), Real(600.0));
    EXPECT_EQ(w, Real(0.0));
    w = nan;
    f = force_restore_canopy_water_step(w, Real(0.48), Real(0.8), Real(0.0), Real(0.0), Real(600.0));
    EXPECT_EQ(w, Real(0.0));
    // Without vegetation the rain misses the leaves.
    w = Real(0.0);
    f = force_restore_canopy_water_step(w, Real(0.0), Real(0.0), Real(1.0e-4), Real(0.0), Real(600.0));
    EXPECT_EQ(w, Real(0.0));
    EXPECT_NEAR(f.throughfall, Real(0.06), tol);
}

TEST(ForceRestoreCanopyWater, EveryStepClosesItsBudget)
{
    // A sweep over the reservoir, the rain, the flux of both signs and the step.
    int cases = 0;
    for (const Real w0 : {Real(0.0), Real(0.01), Real(0.2), Real(0.48)}) {
        for (const Real p : {Real(0.0), Real(1.0e-5), Real(2.0e-3)}) {
            for (const Real e_r : {Real(-5.0e-5), Real(0.0), Real(1.0e-5), Real(4.0e-4)}) {
                for (const Real dt : {Real(1.0), Real(60.0), Real(1800.0)}) {
                    for (const Real f_veg : {Real(0.3), Real(1.0)}) {
                        SCOPED_TRACE(testing::Message() << w0 << " " << p << " " << e_r << " "
                                                        << dt << " " << f_veg);
                        const Real w_max = force_restore_canopy_water_capacity(Real(0.2), f_veg, Real(2.4));
                        Real w = amrex::min(w0, w_max);
                        const Real w_old = w;
                        const auto f = force_restore_canopy_water_step(w, w_max, f_veg, p, e_r, dt);
                        const Real scale = amrex::max(Real(1.0), p * dt);
                        // The reservoir: Eq. 23.
                        EXPECT_NEAR(w - w_old, f.intercepted + f.dew - f.evaporated - f.drip,
                                    Real(100.0) * tol * scale);
                        // The rain: on the leaves or to the soil.
                        EXPECT_NEAR(f.intercepted + (f.throughfall - f.drip), p * dt,
                                    Real(100.0) * tol * scale);
                        // The flux: what the leaves gave plus what they could not.
                        EXPECT_NEAR(f.evaporated + f.shortfall - f.dew, e_r * dt,
                                    Real(100.0) * tol * scale);
                        EXPECT_GE(w, Real(0.0));
                        EXPECT_LE(w, w_max);
                        for (const Real x : {f.intercepted, f.dew, f.evaporated, f.drip,
                                             f.throughfall, f.shortfall}) {
                            EXPECT_GE(x, Real(0.0));
                        }
                        ++cases;
                    }
                }
            }
        }
    }
    EXPECT_EQ(cases, 288);
}

TEST(ForceRestoreCanopyWater, WetLeavesEvaporateAtThePotentialRateEq29)
{
    using namespace erf_surface_moisture;
    // NP89 Eqs. 27 and 29: E_v = veg rho (q_sat - q_a) h_v / R_a with
    // h_v = (1 - delta) R_a / (R_a + R_s) + delta. With R_a = 50, R_s = 150, delta = 0.25:
    // h_v = 0.75 * 0.25 + 0.25 = 0.4375.
    const Real r_a = Real(50.0), r_c = Real(150.0), r_soil = Real(400.0);
    const Real f_veg = Real(0.8), q_sat = Real(0.020), q_air = Real(0.012), rh = Real(0.9);
    const Real delta = Real(0.25);
    const WetLeafFluxes w = two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh,
                                                              q_air, delta);
    const Real potential = f_veg * (q_sat - q_air) / r_a;
    EXPECT_NEAR(w.dry + w.wet, Real(0.4375) * potential, tol);
    // Eq. 30: E_r = veg delta (q_sat - q_a) / R_a; Eq. 31: the transpiration.
    EXPECT_NEAR(w.wet, f_veg * delta * (q_sat - q_air) / r_a, tol);
    EXPECT_NEAR(w.dry, f_veg * (Real(1.0) - delta) * (q_sat - q_air) / (r_a + r_c), tol);
    // The bare soil is that of the two-source form.
    EXPECT_NEAR(w.ground, (Real(1.0) - f_veg) * (rh * q_sat - q_air) / (r_a + r_soil), tol);
    // Dry leaves: the two-source surface.
    const WetLeafFluxes dry = two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh,
                                                                q_air, Real(0.0));
    EXPECT_EQ(dry.wet, Real(0.0));
    EXPECT_NEAR(dry.surface_mixing_ratio(r_a, q_air),
                two_source_surface_mixing_ratio(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air), tol);
    EXPECT_NEAR(dry.ground_share(),
                two_source_ground_share(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air), Real(1.0e-5));
    EXPECT_EQ(dry.wet_share(), Real(0.0));
    // Leaves all under water: the vegetated fraction at the potential rate, h_v = 1.
    const WetLeafFluxes full = two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh,
                                                                 q_air, Real(1.0));
    EXPECT_EQ(full.dry, Real(0.0));
    EXPECT_NEAR(full.wet, potential, tol);
    // The surface layer's flux (q_surf - q_air) / r_a is the sum of the three, and the
    // shares give back each part.
    const Real total = (w.surface_mixing_ratio(r_a, q_air) - q_air) / r_a;
    EXPECT_NEAR(total, w.ground + w.dry + w.wet, tol);
    EXPECT_NEAR(w.wet_share() * total, w.wet, Real(1.0e-5) * std::abs(w.wet));
    EXPECT_NEAR(w.ground_share() * total, w.ground, Real(1.0e-5) * std::abs(w.ground));
    // A wet fraction outside [0, 1] is held at its bound.
    EXPECT_EQ(two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air,
                                                Real(1.7)).wet, full.wet);
    EXPECT_EQ(two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air,
                                                Real(-0.2)).wet, Real(0.0));
}

TEST(ForceRestoreCanopyWater, DewFormsAtThePotentialRate)
{
    using namespace erf_surface_moisture;
    // NP89 after Eq. 31: with a downward flux h_v = 1 and E_tr = 0, whatever the stomata
    // and however wet the leaves.
    const Real r_a = Real(50.0), r_soil = Real(400.0);
    const Real f_veg = Real(0.8), q_sat = Real(0.008), q_air = Real(0.012), rh = Real(1.0);
    for (const Real r_c : {Real(150.0), Real(1.0e6)}) {
        for (const Real delta : {Real(0.0), Real(0.25), Real(1.0)}) {
            const WetLeafFluxes w = two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg,
                                                                      q_sat, rh, q_air, delta);
            EXPECT_EQ(w.dry, Real(0.0));
            EXPECT_NEAR(w.wet, f_veg * (q_sat - q_air) / r_a, tol);
            EXPECT_LT(w.wet, Real(0.0));
        }
    }
    // Without the reservoir the same leaves take dew through the stomata: less.
    const Real through_stomata = f_veg * (q_sat - q_air) / (r_a + Real(150.0));
    const WetLeafFluxes w = two_source_fluxes_with_wet_leaves(r_a, Real(150.0), r_soil, f_veg,
                                                              q_sat, rh, q_air, Real(0.0));
    EXPECT_NEAR(w.wet / through_stomata, Real(4.0), Real(1.0e-10));
    // The leaves' flux is continuous where the deficit changes sign: zero on both sides.
    for (const Real delta : {Real(0.0), Real(0.6)}) {
        const WetLeafFluxes at = two_source_fluxes_with_wet_leaves(r_a, Real(150.0), r_soil, f_veg,
                                                                   q_air, rh, q_air, delta);
        EXPECT_EQ(at.dry, Real(0.0));
        EXPECT_EQ(at.wet, Real(0.0));
    }
    // Dew on the leaves while the soil beside them evaporates: the leaves' share of the
    // upward total is negative, and its product with the total is still the dew.
    const WetLeafFluxes mixed = two_source_fluxes_with_wet_leaves(
        r_a, Real(150.0), Real(10.0), Real(0.2), Real(0.0119), Real(1.0), Real(0.012), Real(0.0));
    const WetLeafFluxes soil_up{Real(2.0e-6), Real(0.0), Real(-5.0e-7)};
    EXPECT_LT(soil_up.wet_share(), Real(0.0));
    EXPECT_NEAR(soil_up.wet_share() * (soil_up.ground + soil_up.wet), soil_up.wet, Real(1.0e-11));
    EXPECT_LT(mixed.wet, Real(0.0));
}

// Motivation: the reservoir takes E_r as the leaves' share of the whole flux. Where the
// soil's and the leaves' fluxes have opposite signs the share is outside [0, 1], and where
// they nearly cancel it is regularized. The flux it gives back must never be larger than
// the leaves' own, nor of the other sign: only then can the share make no water.
TEST(ForceRestoreCanopyWater, TheShareNeverGivesMoreThanTheLeavesFlux)
{
    using namespace erf_surface_moisture;
    int mixed = 0, cancelling = 0;
    for (const Real wet : {Real(-3.0e-6), Real(-1.0e-8), Real(2.0e-9), Real(4.0e-6)}) {
        for (int n = -400; n <= 400; ++n) {
            // The soil and the dry leaves from far below -wet to far above it, densely
            // around -wet, where the three cancel.
            const Real ratio = (n == 0) ? Real(0.0)
                : (n > 0 ? Real(1.0) : Real(-1.0)) * std::pow(Real(10.0), Real(std::abs(n)) / Real(100.0) - Real(2.0));
            for (const Real offset : {Real(0.0), Real(1.0)}) {
                const Real rest = -wet * (offset + (offset > Real(0.0) ? Real(1.0e-2) : Real(1.0)) * ratio);
                const WetLeafFluxes f{Real(0.25) * rest, Real(0.75) * rest, wet};
                const Real back = f.wet_share() * (f.ground + f.dry + f.wet);
                const Real part = back / wet;
                EXPECT_GE(part, Real(0.0)) << wet << " " << rest;
                EXPECT_LE(part, Real(1.0) + Real(1.0e-6)) << wet << " " << rest;
                if (rest * wet < Real(0.0)) { ++mixed; }
                if (part < Real(0.5)) { ++cancelling; }
                // Away from the cancellation the share gives the leaves' flux back.
                if (std::abs(rest + wet) > Real(0.1) * (std::abs(rest) + std::abs(wet))) {
                    EXPECT_NEAR(part, Real(1.0), Real(1.0e-3)) << wet << " " << rest;
                }
            }
        }
    }
    EXPECT_GT(mixed, 1000);
    EXPECT_GT(cancelling, 0);
}

// Motivation: where the leaves evaporate while dry soil beside them takes up as much
// vapor, the column's flux is near zero and the share of it gives the leaves nothing: they
// would keep water they evaporated. The remainder carries what the share leaves out, so
// that share * sum + remainder is the leaves' flux for every pair of fluxes.
TEST(ForceRestoreCanopyWater, ShareAndRemainderGiveTheLeavesFluxAlsoWhereTheFluxesCancel)
{
    using namespace erf_surface_moisture;
    // Exactly cancelling: the share is 0 and the remainder is the whole flux.
    const WetLeafFluxes cancel{Real(-0.25e-6), Real(-0.75e-6), Real(1.0e-6)};
    EXPECT_EQ(cancel.wet_share(), Real(0.0));
    EXPECT_EQ(cancel.wet_remainder(), Real(1.0e-6));
    // Away from it the remainder is a relative 1e-6 of the flux.
    const WetLeafFluxes plain{Real(1.0e-6), Real(2.0e-6), Real(3.0e-6)};
    EXPECT_GT(plain.wet_remainder(), Real(0.0));
    EXPECT_LT(plain.wet_remainder(), Real(2.0e-6) * plain.wet);
    // No flux at all, and a flux that is not finite: nothing.
    EXPECT_EQ((WetLeafFluxes{Real(0.0), Real(0.0), Real(0.0)}).wet_remainder(), Real(0.0));
    EXPECT_EQ((WetLeafFluxes{std::numeric_limits<Real>::infinity(), Real(0.0), Real(1.0)}).wet_remainder(),
              Real(0.0));
    int near = 0;
    for (const Real wet : {Real(-3.0e-6), Real(-1.0e-8), Real(2.0e-9), Real(4.0e-6)}) {
        for (int n = -400; n <= 400; ++n) {
            const Real ratio = (n == 0) ? Real(0.0)
                : (n > 0 ? Real(1.0) : Real(-1.0)) * std::pow(Real(10.0), Real(std::abs(n)) / Real(100.0) - Real(2.0));
            for (const Real offset : {Real(0.0), Real(1.0)}) {
                const Real rest = -wet * (offset + (offset > Real(0.0) ? Real(1.0e-2) : Real(1.0)) * ratio);
                const WetLeafFluxes f{Real(0.25) * rest, Real(0.75) * rest, wet};
                const Real sum = f.ground + f.dry + f.wet;
                EXPECT_NEAR(f.wet_share() * sum + f.wet_remainder(), wet,
                            Real(64.0) * std::numeric_limits<Real>::epsilon() * std::abs(wet))
                    << wet << " " << rest;
                if (std::abs(sum) < Real(1.0e-3) * std::abs(wet)) { ++near; }
            }
        }
    }
    EXPECT_GT(near, 100);
}

// Motivation: Eq. 32 gives a wet fraction of 0.01 for a reservoir at 1e-3 of its capacity,
// and that fraction evaporates at the potential rate. Over a long step that is more than
// the leaves hold, and the rest would come out of the soil. The upward wet flux is held to
// the water on the leaves; dew is not, and a negative limit is no limit.
TEST(ForceRestoreCanopyWater, WetLeavesGiveAtMostTheLimit)
{
    using namespace erf_surface_moisture;
    const Real r_a = Real(40.0), r_c = Real(5000.0), r_soil = Real(300.0), f_veg = Real(0.8);
    const Real q_sat = Real(0.020), q_air = Real(0.008), rh = Real(0.9), wet = Real(0.01);
    const WetLeafFluxes free = two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh,
                                                                 q_air, wet);
    EXPECT_EQ(free.wet, f_veg * wet * (q_sat - q_air) / r_a);
    const Real limit = Real(0.25) * free.wet;
    const WetLeafFluxes held = two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh,
                                                                 q_air, wet, limit);
    EXPECT_EQ(held.wet, limit);
    // The soil and the dry leaves do not take up what the leaves could not give.
    EXPECT_EQ(held.ground, free.ground);
    EXPECT_EQ(held.dry, free.dry);
    EXPECT_LT(held.surface_mixing_ratio(r_a, q_air), free.surface_mixing_ratio(r_a, q_air));
    // A limit above the potential rate, and none: the potential rate.
    EXPECT_EQ(two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air, wet,
                                                Real(4.0) * free.wet).wet, free.wet);
    EXPECT_EQ(two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air, wet,
                                                no_wet_leaf_limit).wet, free.wet);
    // Dry leaves hold nothing: a limit of 0 gives no wet flux.
    EXPECT_EQ(two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air, wet,
                                                Real(0.0)).wet, Real(0.0));
    // Dew does not come out of the reservoir: no limit applies.
    const WetLeafFluxes dew = two_source_fluxes_with_wet_leaves(r_a, r_c, r_soil, f_veg, Real(0.006), rh,
                                                                q_air, wet, Real(0.0));
    EXPECT_EQ(dew.wet, f_veg * (Real(0.006) - q_air) / r_a);
}

TEST(ForceRestoreCanopyWater, StateStepsLandColumnsDropsWaterOfFootprintsAndWater)
{
    using namespace amrex;
    const RadChoice rc = canopy_inputs();
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);

    ForceRestoreCanopyWater off;
    off.resize(1);
    RadChoice rc_off;
    off.define_level(0, rc_off, ba2d, dm, IntVect(1, 1, 0));
    EXPECT_FALSE(off.defined(0));
    EXPECT_EQ(off.water(0), nullptr);
    EXPECT_EQ(off.share(0), nullptr);
    EXPECT_EQ(off.soil_water(0), nullptr);
    EXPECT_EQ(off.totals(0), nullptr);

    ForceRestoreCanopyWater canopy;
    canopy.resize(1);
    canopy.define_level(0, rc, ba2d, dm, IntVect(1, 1, 0));
    ASSERT_TRUE(canopy.defined(0));
    // Dry leaves by default, no totals, no share until the surface layer writes one.
    EXPECT_EQ(canopy.water(0)->max(0), Real(0.0));
    {
        RadChoice rc_wet = canopy_inputs();
        rc_wet.seb_canopy_water_initial_kg_m2 = Real(0.11);
        ForceRestoreCanopyWater wet;
        wet.resize(1);
        wet.define_level(0, rc_wet, ba2d, dm, IntVect(1, 1, 0));
        EXPECT_EQ(wet.water(0)->min(0), Real(0.11));
        EXPECT_EQ(wet.water(0)->max(0), Real(0.11));
    }
    EXPECT_EQ(canopy.totals(0)->nComp(), int(ForceRestoreCanopyWater::NumTotals));
    EXPECT_EQ(canopy.totals(0)->max(0), Real(0.0));
    EXPECT_EQ(canopy.share(0)->max(0), Real(0.0));
    EXPECT_EQ(canopy.share(0)->min(0), Real(0.0));

    // The fields of one step: a latent heat of 100 W/m^2 of which the leaves give 30 %,
    // rain of 1e-4 kg/m^2/s scaled by 0.5, a vegetated fraction of 0.8 in component 1.
    const Real dt = Real(600.0), lai = Real(3.0), f_veg = Real(0.8);
    MultiFab lh(ba2d, dm, 1, 0), veg(ba2d, dm, 2, 0), rate(ba2d, dm, 1, 0), foot(ba2d, dm, 1, 0);
    iMultiFab mask(ba2d, dm, 1, 0);
    lh.setVal(Real(100.0));
    veg.setVal(Real(-7.0), 0, 1);
    veg.setVal(f_veg, 1, 1);
    rate.setVal(Real(1.0e-4));
    // One footprint cell and one water column; the fills are setVal on single-cell boxes
    // (no device lambda in a test body).
    foot.setVal(Real(0.0));
    foot.setVal(Real(1.0), Box(IntVect(0, 0, 0), IntVect(0, 0, 0)), 0, 1);
    mask.setVal(1);
    mask.setVal(0, Box(IntVect(3, 3, 0), IntVect(3, 3, 0)), 0, 1);
    canopy.water(0)->setVal(Real(0.2));
    canopy.share(0)->setVal(Real(0.3), erf_surface_moisture::LeavesShare, 1);
    canopy.share(0)->setVal(Real(0.0), erf_surface_moisture::LeavesRemainder, 1);
    ForceRestorePrecipInput rain;
    rain.rate = &rate;
    rain.comp = 0;
    rain.scale = Real(0.5);
    const ForceRestoreCanopyWaterParams prm = ForceRestoreCanopyWater::params(rc);
    const ForceRestoreCanopyWater::StepSums s =
        canopy.step(0, lh, veg, 1, lai, &foot, dt, prm, rain, &mask);

    // One land column: W_rmax = 0.48; rain on the leaves 0.8 * 5e-5 * 600 = 0.024;
    // E_r dt = 0.3 * 100 / L_v * 600; no drip.
    const Real e_r_dt = Real(0.3) * Real(100.0) / L_v * dt;
    const Real w_new = Real(0.2) + Real(0.024) - e_r_dt;
    EXPECT_EQ(s.columns, Long(14));
    EXPECT_EQ(s.bad_columns, Long(0));
    EXPECT_NEAR(s.intercepted, Real(14.0) * Real(0.024), Real(100.0) * tol);
    EXPECT_NEAR(s.evaporated, Real(14.0) * e_r_dt, Real(100.0) * tol);
    EXPECT_EQ(s.dew, Real(0.0));
    EXPECT_EQ(s.drip, Real(0.0));
    EXPECT_EQ(s.shortfall, Real(0.0));
    EXPECT_NEAR(s.water, Real(14.0) * w_new, Real(100.0) * tol);
    EXPECT_LT(s.max_residual, Real(100.0) * tol);
    // One cell of a field, read through a reduction (no host read of device memory).
    const auto cell = [] (const MultiFab* mf, int i, int j, int comp) {
        return mf->max(Box(IntVect(i, j, 0), IntVect(i, j, 0)), comp);
    };
    const int thr = ForceRestoreCanopyWater::Throughfall, from = ForceRestoreCanopyWater::FromLeaves;
    EXPECT_NEAR(cell(canopy.water(0), 1, 1, 0), w_new, tol);
    EXPECT_NEAR(cell(canopy.soil_water(0), 1, 1, thr), Real(0.2) * Real(0.03), tol);
    EXPECT_NEAR(cell(canopy.soil_water(0), 1, 1, from), e_r_dt, tol);
    EXPECT_NEAR(cell(canopy.totals(0), 1, 1, ForceRestoreCanopyWater::Intercepted), Real(0.024), tol);
    EXPECT_NEAR(cell(canopy.totals(0), 1, 1, ForceRestoreCanopyWater::Evaporated), e_r_dt, tol);
    // A building has no leaves: the water of the start is dropped, and the soil gets nothing.
    EXPECT_EQ(cell(canopy.water(0), 0, 0, 0), Real(0.0));
    EXPECT_EQ(cell(canopy.soil_water(0), 0, 0, thr), Real(0.0));
    EXPECT_EQ(cell(canopy.totals(0), 0, 0, ForceRestoreCanopyWater::Intercepted), Real(0.0));
    // Water has no leaves.
    EXPECT_EQ(cell(canopy.water(0), 3, 3, 0), Real(0.0));
    EXPECT_EQ(cell(canopy.soil_water(0), 3, 3, from), Real(0.0));

    // Dew: a downward latent heat, all of it onto the leaves. No rain rate at all.
    lh.setVal(Real(-50.0));
    canopy.share(0)->setVal(Real(1.0), erf_surface_moisture::LeavesShare, 1);
    const ForceRestoreCanopyWater::StepSums d =
        canopy.step(0, lh, veg, 1, lai, nullptr, dt, prm, ForceRestorePrecipInput{}, nullptr);
    const Real dew = Real(50.0) / L_v * dt;
    EXPECT_EQ(d.columns, Long(16));
    EXPECT_NEAR(d.dew, Real(14.0) * dew + Real(2.0) * dew, Real(100.0) * tol);
    EXPECT_EQ(d.intercepted, Real(0.0));
    EXPECT_NEAR(cell(canopy.water(0), 1, 1, 0), w_new + dew, tol);
    EXPECT_NEAR(cell(canopy.soil_water(0), 1, 1, from), -dew, tol);
    EXPECT_EQ(cell(canopy.soil_water(0), 1, 1, thr), Real(0.0));

    // The part of the leaves' flux the share does not carry: with no share and no
    // latent heat at all (the soil took up what the leaves gave), the leaves still dry.
    {
        const Real w0 = cell(canopy.water(0), 1, 1, 0);
        const Real rest = Real(2.0e-5);
        lh.setVal(Real(0.0));
        canopy.share(0)->setVal(Real(0.0), erf_surface_moisture::LeavesShare, 1);
        canopy.share(0)->setVal(rest, erf_surface_moisture::LeavesRemainder, 1);
        const ForceRestoreCanopyWater::StepSums r =
            canopy.step(0, lh, veg, 1, lai, nullptr, dt, prm, ForceRestorePrecipInput{}, nullptr);
        EXPECT_NEAR(cell(canopy.water(0), 1, 1, 0), w0 - rest * dt, tol);
        EXPECT_NEAR(cell(canopy.soil_water(0), 1, 1, from), rest * dt, tol);
        EXPECT_GT(r.evaporated, Real(0.0));
        // Without the sums only the count of bad columns is reduced; the state is the same.
        const ForceRestoreCanopyWater::StepSums quiet =
            canopy.step(0, lh, veg, 1, lai, nullptr, dt, prm, ForceRestorePrecipInput{}, nullptr, false);
        EXPECT_EQ(quiet.bad_columns, Long(0));
        EXPECT_NEAR(cell(canopy.water(0), 1, 1, 0), w0 - Real(2.0) * rest * dt, tol);
        canopy.share(0)->setVal(Real(0.0), erf_surface_moisture::LeavesRemainder, 1);
    }

    // A share or a remainder that is not finite takes nothing from the leaves.
    const Real before = canopy.water(0)->min(0);
    canopy.share(0)->setVal(std::numeric_limits<Real>::quiet_NaN());
    lh.setVal(Real(100.0));
    const ForceRestoreCanopyWater::StepSums n =
        canopy.step(0, lh, veg, 1, lai, nullptr, dt, prm, ForceRestorePrecipInput{}, nullptr);
    EXPECT_EQ(n.evaporated, Real(0.0));
    EXPECT_EQ(n.bad_columns, Long(0));
    EXPECT_EQ(canopy.water(0)->min(0), before);

    // A corrupt reservoir is counted.
    canopy.water(0)->setVal(Real(-1.0));
    const ForceRestoreCanopyWater::StepSums bad =
        canopy.step(0, lh, veg, 1, lai, nullptr, dt, prm, ForceRestorePrecipInput{}, nullptr);
    EXPECT_EQ(bad.bad_columns, Long(16));
}

TEST(ForceRestoreCanopyWater, HydrologyTakesTheThroughfallAndNotTheLeavesVapor)
{
    using namespace amrex;
    RadChoice rc;
    rc.seb_precipitation_source = SEBPrecipitationSource::Microphysics;
    rc.seb_deep_prognostic_enable = true;
    rc.seb_soil_porosity = Real(0.45);
    rc.seb_soil_moisture_fc = Real(0.30);
    rc.seb_moisture_layer_depth_m = Real(0.1);
    rc.seb_deep_layer_depth_m = Real(1.0);
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(1, 1, 0)));
    const DistributionMapping dm(ba2d);
    ForceRestoreHydrology hydro;
    hydro.resize(1);
    hydro.define_level(0, rc, ba2d, dm, IntVect(0));
    ASSERT_TRUE(hydro.defined(0));
    const ForceRestoreHydrologyParams prm = ForceRestoreHydrology::params(rc);

    const Real dt = Real(600.0), p = Real(1.0e-4), le = Real(100.0);
    const Real throughfall = Real(0.02), from_leaves = Real(0.015);
    MultiFab t_s(ba2d, dm, 1, 0), q_s(ba2d, dm, 1, 0), q_d(ba2d, dm, 1, 0), t_d(ba2d, dm, 1, 0);
    MultiFab lh(ba2d, dm, 1, 0), rate(ba2d, dm, 1, 0);
    MultiFab leaves(ba2d, dm, ForceRestoreCanopyWater::NumSoilWater, 0);
    t_s.setVal(Real(290.0)); t_d.setVal(Real(290.0));
    q_s.setVal(Real(0.2)); q_d.setVal(Real(0.25));
    lh.setVal(le); rate.setVal(p);
    leaves.setVal(throughfall, ForceRestoreCanopyWater::Throughfall, 1);
    leaves.setVal(from_leaves, ForceRestoreCanopyWater::FromLeaves, 1);
    ForceRestorePrecipInput rain;
    rain.rate = &rate; rain.comp = 0; rain.scale = Real(1.0);

    const ForceRestoreHydrology::StepSums s = hydro.step(
        0, t_s, q_s, q_d, t_d, lh, nullptr, dt, prm, rain, nullptr, nullptr, nullptr, nullptr,
        nullptr, &leaves);
    // The surface layer gets the throughfall, not the 0.06 kg/m^2 of rain.
    EXPECT_NEAR(q_s.min(0), Real(0.2) + throughfall / (rhor * Real(0.1)), tol);
    // The column gets the throughfall less the soil's evaporation, E dt less the leaves'.
    const Real e_soil = le / L_v * dt - from_leaves;
    EXPECT_NEAR(q_d.min(0), Real(0.25) + (throughfall - e_soil) / (rhor * Real(1.0)), tol);
    EXPECT_NEAR(s.evaporation, Real(4.0) * e_soil, Real(100.0) * tol);
    // The Rain total keeps the rain above the leaves.
    EXPECT_NEAR(s.rain, Real(4.0) * p * dt, Real(100.0) * tol);
    EXPECT_NEAR(hydro.totals(0)->min(ForceRestoreHydrology::Rain), p * dt, tol);
    EXPECT_LT(s.max_residual, Real(1.0e3) * tol);

    // Dew on the leaves (a negative FromLeaves) is not water of the soil either: a
    // downward flux of the same size leaves the column alone.
    q_s.setVal(Real(0.2)); q_d.setVal(Real(0.25));
    lh.setVal(Real(-50.0));
    leaves.setVal(Real(0.0), ForceRestoreCanopyWater::Throughfall, 1);
    leaves.setVal(Real(-50.0) / L_v * dt, ForceRestoreCanopyWater::FromLeaves, 1);
    hydro.step(0, t_s, q_s, q_d, t_d, lh, nullptr, dt, prm, ForceRestorePrecipInput{}, nullptr,
               nullptr, nullptr, nullptr, nullptr, &leaves);
    EXPECT_NEAR(q_d.min(0), Real(0.25), tol);
    EXPECT_NEAR(q_d.max(0), Real(0.25), tol);

    // Without a soil that takes water the leaves' water has nowhere to go: refused.
    RadChoice rc_dry;
    rc_dry.seb_deep_prognostic_enable = true;
    rc_dry.seb_soil_porosity = Real(0.45);
    ForceRestoreHydrology dry;
    dry.resize(1);
    dry.define_level(0, rc_dry, ba2d, dm, IntVect(0));
    ScopedThrowOnAbort throw_on_abort;
    EXPECT_THROW(dry.step(0, t_s, q_s, q_d, t_d, lh, nullptr, dt,
                          ForceRestoreHydrology::params(rc_dry), ForceRestorePrecipInput{},
                          nullptr, nullptr, nullptr, nullptr, nullptr, &leaves),
                 amrex::RuntimeError);
}

TEST(ForceRestoreCanopyWater, RestartReadsBothFilesOrNeitherAndRefusesOne)
{
    using namespace amrex;
    const RadChoice rc = canopy_inputs();
    const BoxArray ba2d(Box(IntVect(0, 0, 0), IntVect(3, 3, 0)));
    const DistributionMapping dm(ba2d);
    const Periodicity period = Periodicity::NonPeriodic();
    const std::string chk = "unit_force_restore_canopy_water_chk";
    amrex::UtilCreateCleanDirectory(chk, true);
    amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
    amrex::UtilCreateCleanDirectory(chk + "/Level_1", true);

    ForceRestoreCanopyWater written;
    written.resize(2);
    written.define_level(0, rc, ba2d, dm, IntVect(0));
    written.water(0)->setVal(Real(0.17));
    written.totals(0)->setVal(Real(5.0));

    // Neither file: a checkpoint without the reservoir. The leaves start from the input
    // (dry here), and the note is printed once, not per level.
    {
        ForceRestoreCanopyWater canopy;
        canopy.resize(2);
        canopy.define_level(0, rc, ba2d, dm, IntVect(0));
        canopy.define_level(1, rc, ba2d, dm, IntVect(0));
        testing::internal::CaptureStdout();
        canopy.read_checkpoint(0, chk, period);
        canopy.read_checkpoint(1, chk, period);
        const std::string report = testing::internal::GetCapturedStdout();
        const std::string note = "NOTE: the checkpoint has no force-restore canopy water";
        const auto first = report.find(note);
        ASSERT_NE(first, std::string::npos) << report;
        EXPECT_EQ(report.find(note, first + 1), std::string::npos) << report;
        EXPECT_EQ(canopy.water(0)->max(0), Real(0.0));
    }

    // Both files: the water and the totals of the checkpoint.
    written.write_checkpoint(0, chk);
    // A checkpoint that holds them on level 0 and not on a finer level (written with a
    // smaller max_level): the note names that level, once.
    {
        ForceRestoreCanopyWater canopy;
        canopy.resize(3);
        for (int lev = 0; lev < 3; ++lev) { canopy.define_level(lev, rc, ba2d, dm, IntVect(0)); }
        amrex::UtilCreateCleanDirectory(chk + "/Level_2", true);
        testing::internal::CaptureStdout();
        for (int lev = 0; lev < 3; ++lev) { canopy.read_checkpoint(lev, chk, period); }
        const std::string report = testing::internal::GetCapturedStdout();
        const std::string note = "NOTE: the checkpoint has no force-restore canopy water at level 1";
        const auto first = report.find(note);
        ASSERT_NE(first, std::string::npos) << report;
        EXPECT_EQ(report.find("NOTE: the checkpoint has no force-restore canopy water", first + 1),
                  std::string::npos) << report;
        EXPECT_EQ(canopy.water(0)->min(0), Real(0.17));
        EXPECT_EQ(canopy.water(1)->max(0), Real(0.0));
    }
    {
        ForceRestoreCanopyWater canopy;
        canopy.resize(1);
        canopy.define_level(0, rc, ba2d, dm, IntVect(0));
        canopy.read_checkpoint(0, chk, period);
        EXPECT_EQ(canopy.water(0)->min(0), Real(0.17));
        EXPECT_EQ(canopy.water(0)->max(0), Real(0.17));
        EXPECT_EQ(canopy.totals(0)->min(ForceRestoreCanopyWater::Drip), Real(5.0));
    }

    // A run without the reservoir reading that checkpoint says that the water is dropped.
    {
        RadChoice rc_off;
        ForceRestoreCanopyWater off;
        off.resize(1);
        off.define_level(0, rc_off, ba2d, dm, IntVect(0));
        testing::internal::CaptureStdout();
        off.read_checkpoint(0, chk, period);
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("NOTE: the checkpoint holds force-restore canopy water"),
                  std::string::npos) << report;
        EXPECT_FALSE(off.defined(0));
    }

    // One file without the other: the run stops and names the missing file.
    for (const char* missing : {"TwoStream_CanopyWaterTotals", "TwoStream_CanopyWater"}) {
        SCOPED_TRACE(missing);
        amrex::UtilCreateCleanDirectory(chk + "/Level_0", true);
        written.write_checkpoint(0, chk);
        const std::string name = MultiFabFileFullPrefix(0, chk, "Level_", missing);
        ASSERT_EQ(std::remove((name + "_H").c_str()), 0);
        ForceRestoreCanopyWater canopy;
        canopy.resize(1);
        canopy.define_level(0, rc, ba2d, dm, IntVect(0));
        ScopedThrowOnAbort throw_on_abort;
        try {
            canopy.read_checkpoint(0, chk, period);
            ADD_FAILURE() << "read_checkpoint did not stop";
        } catch (const amrex::RuntimeError& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find(std::string("but not ") + name), std::string::npos) << what;
        }
    }
    amrex::FileSystem::RemoveAll(chk);
}

// Motivation: the share of a flux times the sum of the two fluxes, plus the remainder, must
// be the flux itself for every pair, also where the two cancel and the regularized share
// falls to zero. The water on the leaves and the snow both hand back a flux this way.
TEST(ForceRestoreCanopyWater, ShareAndRemainderGiveTheFluxBack)
{
    using namespace erf_surface_moisture;
    const Real cases[][2] = {{Real(3.0e-5), Real(1.0e-5)},  {Real(3.0e-5), Real(-1.0e-5)},
                             {Real(3.0e-5), Real(-3.0e-5)}, {Real(3.0e-5), Real(-2.99999e-5)},
                             {Real(-2.0e-5), Real(5.0e-6)}, {Real(3.0e-5), Real(0.0)},
                             {Real(0.0), Real(4.0e-5)}};
    for (const auto& c : cases) {
        const Real part = c[0], rest = c[1];
        const Real got = ground_share_of_fluxes(part, rest) * (part + rest) + remainder_of_fluxes(part, rest);
        EXPECT_NEAR(got, part, Real(1.0e-5) * std::abs(part) + Real(1.0e-30)) << part << " " << rest;
    }
    // Where the two cancel the remainder carries all of the flux.
    EXPECT_EQ(remainder_of_fluxes(Real(3.0e-5), Real(-3.0e-5)), Real(3.0e-5));
    // Away from the cancellation it is a relative 1e-6 of the flux: 3e-5 * (1e-3 * 4e-5)^2 /
    // ((4e-5)^2 + (1e-3 * 4e-5)^2).
    EXPECT_NEAR(remainder_of_fluxes(Real(3.0e-5), Real(1.0e-5)), Real(3.0e-11) / Real(1.000001),
                Real(1.0e-15));
    EXPECT_EQ(remainder_of_fluxes(Real(0.0), Real(0.0)), Real(0.0));
    EXPECT_EQ(remainder_of_fluxes(std::numeric_limits<Real>::infinity(), Real(1.0)), Real(0.0));
    // The leaves' remainder is this function of their flux and the rest.
    const WetLeafFluxes w{Real(-1.0e-5), Real(2.0e-6), Real(8.0e-6)};
    EXPECT_EQ(w.wet_remainder(), remainder_of_fluxes(Real(8.0e-6), Real(-1.0e-5) + Real(2.0e-6)));
}

// Motivation: the snow-covered part of a column gives vapor at the potential rate, through
// the aerodynamic resistance alone (erf.radiation.seb_snow_direct_sublimation), at most the
// snow there is over the step; frost forms on it at the potential rate without a limit.
TEST(ForceRestoreCanopyWater, SnowFluxIsThePotentialRateOfItsPart)
{
    using namespace erf_surface_moisture;
    const Real r_a = Real(50.0), q_sat = Real(0.004), q_air = Real(0.003);
    // 0.6 * 0.001 / 50 = 1.2e-5.
    EXPECT_NEAR(snow_flux(r_a, Real(0.6), q_sat, q_air), Real(1.2e-5), Real(1.0e-11));
    EXPECT_EQ(snow_flux(r_a, Real(0.0), q_sat, q_air), Real(0.0));
    // The fraction is held in [0, 1].
    EXPECT_NEAR(snow_flux(r_a, Real(1.5), q_sat, q_air), Real(2.0e-5), Real(1.0e-11));
    EXPECT_EQ(snow_flux(r_a, Real(-0.5), q_sat, q_air), Real(0.0));
    // At most the limit, which a negative value turns off; a limit of zero gives nothing.
    EXPECT_EQ(snow_flux(r_a, Real(0.6), q_sat, q_air, Real(5.0e-6)), Real(5.0e-6));
    EXPECT_NEAR(snow_flux(r_a, Real(0.6), q_sat, q_air, Real(5.0e-5)), Real(1.2e-5), Real(1.0e-11));
    EXPECT_NEAR(snow_flux(r_a, Real(0.6), q_sat, q_air, no_snow_limit), Real(1.2e-5), Real(1.0e-11));
    EXPECT_EQ(snow_flux(r_a, Real(0.6), q_sat, q_air, Real(0.0)), Real(0.0));
    // Frost: downward, and not limited.
    EXPECT_NEAR(snow_flux(r_a, Real(0.6), q_air, q_sat, Real(0.0)), Real(-1.2e-5), Real(1.0e-11));
}
