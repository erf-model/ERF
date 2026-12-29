#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include <ERF_CanopyAir.H>

// The soil under the canopy (erf.radiation.seb_soil_under_canopy, ERF_CanopyAir.H): the
// resistance between it and the canopy air, the canopy air's humidity that balances the
// leaves, the soil and the air above, and the surface mixing ratio and soil's share formed
// with it. The reference numbers come from a separate Python script that writes Noah-MP's
// ResistanceLeafToGround out itself and finds the canopy air by bisection.

namespace {
using amrex::Real;
constexpr Real rtol = sizeof(Real) == 8 ? Real(1.0e-8) : Real(2.0e-4);

/** A canopy that counts how often it is evaluated, and keeps where it is first. */
template <typename Canopy>
struct CountedCanopy
{
    Canopy canopy;
    int* count;
    Real* first;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real operator() (Real q) const { if ((*count)++ == 0) { *first = q; } return canopy(q); }
};

struct FixedCanopy
{
    Real r_c;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real operator() (Real) const { return r_c; }
};
}

TEST(CanopyAir, UnderCanopyResistanceIsNoahMPs)
{
    using erf_canopy_air::under_canopy_resistance_times_ustar;
    const Real z0g = Real(0.002);
    const Real kappa = Real(0.41);
    // Grassland, evergreen needleleaf and broadleaf forest: HVT, CWPVT, LAI + SAI, Z0MVT.
    EXPECT_NEAR(under_canopy_resistance_times_ustar(Real(1.0), Real(5.0), Real(3.35), Real(0.12), z0g, kappa),
                Real(96.79623848563834), rtol * Real(97.0));
    EXPECT_NEAR(under_canopy_resistance_times_ustar(Real(20.0), Real(0.18), Real(4.5), Real(1.09), z0g, kappa),
                Real(91.18871185121213), rtol * Real(92.0));
    // The leaf and stem area counts up to 6.
    const Real capped = under_canopy_resistance_times_ustar(Real(20.0), Real(0.67), Real(7.5), Real(1.10), z0g, kappa);
    EXPECT_NEAR(capped, Real(6074.291569534709), rtol * Real(6100.0));
    EXPECT_EQ(capped, under_canopy_resistance_times_ustar(Real(20.0), Real(0.67), Real(6.0), Real(1.10), z0g, kappa));
    // Without leaves and stems, the limit (z0c + d - z0g) / (kappa (h - d)).
    EXPECT_NEAR(under_canopy_resistance_times_ustar(Real(1.0), Real(5.0), Real(0.0), Real(0.12), z0g, kappa),
                Real(5.351916376306621), rtol * Real(5.4));
    // A sparse canopy (a = 0.5).
    EXPECT_NEAR(under_canopy_resistance_times_ustar(Real(1.0), Real(5.0), Real(0.05), Real(0.12), z0g, kappa),
                Real(7.3198597344028835), rtol * Real(7.4));
    // The limit is reached continuously.
    EXPECT_NEAR(under_canopy_resistance_times_ustar(Real(1.0), Real(5.0), Real(1.0e-7), Real(0.12), z0g, kappa),
                Real(5.351916376306621), Real(1.0e-2));
}

TEST(CanopyAir, FixedResistanceGivesTheWeightedMean)
{
    // With a resistance that does not depend on humidity the balance is linear.
    const Real r_a = Real(40.0), r_g = Real(700.0), r_c = Real(300.0);
    const Real q_g = Real(0.02), q_sat = Real(0.03), q_air = Real(0.008);
    const auto air = erf_canopy_air::solve_canopy_air(r_a, r_g, q_g, q_sat, q_air, q_air, FixedCanopy{r_c});
    const Real expected = (q_air / r_a + q_g / r_g + q_sat / r_c) /
                          (Real(1.0) / r_a + Real(1.0) / r_g + Real(1.0) / r_c);
    EXPECT_NEAR(air.q, expected, rtol * expected);
    EXPECT_EQ(air.r_c, r_c);
}

TEST(CanopyAir, JarvisMatchesTheClosedForm)
{
    // r_c = r0 (1 + HS x) with x = q_sat - q_c the deficit makes the balance
    //   (g_a (q_sat - q_air) + g_g (q_sat - q_g) - (g_a + g_g) x) r0 (1 + HS x) = x,
    // a quadratic in x with one positive root.
    const Real r0 = Real(150.0), hs = Real(36.35);
    const Real r_a = Real(35.0), r_g = Real(755.0);
    const Real q_sat = Real(0.045), q_g = Real(0.95) * q_sat, q_air = Real(0.009);
    const Real g_a = Real(1.0) / r_a, g_g = Real(1.0) / r_g;
    const Real d = g_a * (q_sat - q_air) + g_g * (q_sat - q_g);
    const Real s = g_a + g_g;
    const Real a = s * r0 * hs, b = Real(1.0) + r0 * (s - d * hs), c = -d * r0;
    const Real x = (-b + std::sqrt(b * b - Real(4.0) * a * c)) / (Real(2.0) * a);
    const auto air = erf_canopy_air::solve_canopy_air(
        r_a, r_g, q_g, q_sat, q_air, q_air, erf_canopy_air::JarvisCanopy{r0, hs, q_sat});
    EXPECT_NEAR(air.q, q_sat - x, rtol * q_sat);
    EXPECT_NEAR(air.r_c, r0 * (Real(1.0) + hs * x), rtol * r0 * Real(10.0));
    // The leaf is in moister air than the reference height's, so it is more open.
    EXPECT_GT(air.q, q_air);
    EXPECT_LT(air.r_c, erf_surface_moisture::canopy_resistance(r0, hs, q_sat, q_air));
}

TEST(CanopyAir, BallBerryMatchesTheReference)
{
    // A grass leaf at 312 K in dry air, as in the case TwoStream_NoahMP_vs_ForceRestore.
    const erf_ball_berry::Leaf leaf{Real(240.0), Real(312.0), Real(303.0), Real(1.0e5),
                                    std::numeric_limits<Real>::quiet_NaN(),  // not used
                                    Real(40.0) / Real(1.5) * Real(0.47), Real(9.0), Real(273.0)};
    const Real q_sat = Real(0.045), q_air = Real(0.009);
    const auto s = erf_canopy_air::surface_with_soil_under_canopy(
        Real(35.0), Real(180.0), Real(575.0), Real(0.8), q_sat, Real(0.95), q_air, q_air,
        erf_canopy_air::BallBerryCanopy{leaf, Real(2.23), q_sat, Real(0.622)});
    EXPECT_NEAR(s.r_c, Real(1727.026320), Real(3.0) * rtol * Real(1727.0));
    EXPECT_NEAR(s.q_surf, Real(0.0111079749), Real(3.0) * rtol * Real(0.0111));
    // The share is regularized by a relative 1e-6 (ground_share_of_fluxes).
    EXPECT_NEAR(s.ground_share, Real(0.73965970), Real(1.0e-6) + Real(3.0) * rtol);
}

TEST(CanopyAir, FluxesBalanceOverASweepOfColumns)
{
    // The flux to the air is the sum of the leaves' and the soil's, for dry and saturated
    // soil, dew, a dark leaf and calm air; the canopy air lies between the three sources.
    const Real eps = std::numeric_limits<Real>::epsilon();
    for (const Real t_leaf : {Real(270.0), Real(295.0), Real(318.0)}) {
    for (const Real q_sat : {Real(0.003), Real(0.018), Real(0.06)}) {
    for (const Real q_ratio : {Real(0.05), Real(0.5), Real(1.3)}) {
    for (const Real rh : {Real(0.005), Real(1.0)}) {
    for (const Real r_a : {Real(8.0), Real(80.0), Real(3000.0)}) {
    for (const Real r_g : {Real(30.0), Real(900.0), Real(1.0e6)}) {
    for (const Real par : {Real(0.0), Real(60.0), Real(400.0)}) {
        const Real q_air = q_ratio * q_sat, q_g = rh * q_sat;
        const Real lo = amrex::min(q_air, amrex::min(q_g, q_sat));
        const Real hi = amrex::max(q_air, amrex::max(q_g, q_sat));
        const erf_canopy_air::JarvisCanopy jarvis{Real(20.0) + Real(1.0e3) / (Real(1.0) + par), Real(42.0), q_sat};
        const erf_canopy_air::BallBerryCanopy ball_berry{
            {par, t_leaf, t_leaf - Real(3.0), Real(1.0e5), Real(0.0), Real(20.0), Real(6.0), Real(265.0)},
            Real(3.0), q_sat, Real(0.622)};
        const auto check = [&] (const erf_canopy_air::CanopyAir& air, const auto& canopy) {
            const Real up = (air.q - q_air) / r_a;
            const Real in = (q_sat - air.q) / air.r_c + (q_g - air.q) / r_g;
            const Real scale = hi * (Real(1.0) / r_a + Real(1.0) / air.r_c + Real(1.0) / r_g);
            EXPECT_NEAR(up, in, Real(64.0) * eps * scale);
            EXPECT_GE(air.q, lo - Real(4.0) * eps * hi);
            EXPECT_LE(air.q, hi + Real(4.0) * eps * hi);
            // The resistance is that of the canopy air it is returned with.
            EXPECT_NEAR(canopy(air.q), air.r_c, Real(1.0e6) * eps * air.r_c);
        };
        check(erf_canopy_air::solve_canopy_air(r_a, r_g, q_g, q_sat, q_air, q_air, jarvis), jarvis);
        check(erf_canopy_air::solve_canopy_air(r_a, r_g, q_g, q_sat, q_air, q_air, ball_berry), ball_berry);
    }}}}}}}
}

TEST(CanopyAir, WithoutASoilPathItIsTheTwoSourceForm)
{
    // An under-canopy resistance far above the others leaves the transpiration and the bare
    // soil of two_source_surface_mixing_ratio, the resistance at the canopy air's humidity.
    const Real r_a = Real(40.0), r_soil = Real(575.0), r_c = Real(300.0), f = Real(0.8);
    const Real q_sat = Real(0.04), rh = Real(0.9), q_air = Real(0.01);
    const auto s = erf_canopy_air::surface_with_soil_under_canopy(
        r_a, Real(1.0e12), r_soil, f, q_sat, rh, q_air, q_air, FixedCanopy{r_c});
    EXPECT_NEAR(s.q_surf, erf_surface_moisture::two_source_surface_mixing_ratio(
                              r_a, r_c, r_soil, f, q_sat, rh, q_air), rtol * q_sat);
    EXPECT_NEAR(s.ground_share, erf_surface_moisture::two_source_ground_share(
                                    r_a, r_c, r_soil, f, q_sat, rh, q_air), rtol);
    // With a path the column evaporates more, and more of it from the soil.
    const auto open = erf_canopy_air::surface_with_soil_under_canopy(
        r_a, Real(200.0), r_soil, f, q_sat, rh, q_air, q_air, FixedCanopy{r_c});
    EXPECT_GT(open.q_surf, s.q_surf + Real(1.0e-4));
    EXPECT_GT(open.ground_share, s.ground_share + Real(0.05));
}

TEST(CanopyAir, StartsFromAnyHumidity)
{
    // Where one humidity balances, the start does not matter: at the ends, outside the three
    // sources, not finite, and at the solution itself.
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Real q_sat = Real(0.045), q_air = Real(0.009), q_g = Real(0.95) * q_sat;
    const erf_canopy_air::JarvisCanopy canopy{Real(150.0), Real(36.35), q_sat};
    const auto solve = [&] (const Real start) {
        return erf_canopy_air::solve_canopy_air(Real(35.0), Real(755.0), q_g, q_sat, q_air, start, canopy).q;
    };
    const Real q = solve(q_air);
    for (const Real start : {Real(-1.0), Real(0.0), q, q * Real(1.001), q_sat, Real(1.0), nan}) {
        EXPECT_NEAR(solve(start), q, rtol * q);
    }
    // The start is held within the sources, and is q_air where it is not finite.
    const auto starts_at = [&] (const Real start) {
        int count = 0;
        Real first = Real(0.0);
        const CountedCanopy<erf_canopy_air::JarvisCanopy> counted{canopy, &count, &first};
        amrex::ignore_unused(erf_canopy_air::solve_canopy_air(
            Real(35.0), Real(755.0), q_g, q_sat, q_air, start, counted));
        return first;
    };
    EXPECT_EQ(starts_at(q), q);
    EXPECT_EQ(starts_at(Real(-1.0)), q_air);
    EXPECT_EQ(starts_at(Real(1.0)), q_sat);
    EXPECT_EQ(starts_at(nan), q_air);
}

TEST(CanopyAir, FollowsOneOfSeveralSolutions)
{
    // A Ball-Berry column with three balances: the outer two attract, and from a start near
    // one of them, or between it and the middle one, the search takes that one. The reference values come from a separate
    // Python script that scans the balance and bisects each change of sign.
    const Real q_sat = Real(0.023), q_air = Real(0.0026), r_a = Real(300.0), r_g = Real(1.0e5);
    const Real low = Real(0.0067165406), middle = Real(0.0080874089), high = Real(0.0108008897);
    const erf_canopy_air::BallBerryCanopy canopy{
        {Real(150.0), Real(300.0), Real(300.0), Real(1.0e5), Real(0.0), Real(25.0), Real(6.0), Real(273.0)},
        Real(2.0), q_sat, Real(0.622)};
    const Real tol = Real(30.0) * rtol * q_sat;
    for (const Real start : {Real(0.96) * low, Real(0.98) * low, low, Real(1.01) * low, Real(0.98) * middle}) {
        EXPECT_NEAR(erf_canopy_air::solve_canopy_air(r_a, r_g, q_sat, q_sat, q_air, start, canopy).q, low, tol);
    }
    for (const Real start : {Real(1.02) * middle, high, Real(1.01) * high, Real(1.2) * high, q_sat}) {
        EXPECT_NEAR(erf_canopy_air::solve_canopy_air(r_a, r_g, q_sat, q_sat, q_air, start, canopy).q, high, tol);
    }

    // From close by, the search looks only close by: 6 or 7 evaluations of the leaf here in
    // double precision, against 10 with the whole bracket.
    for (const Real q : {low, high}) {
        int count = 0;
        Real first = Real(0.0);
        const CountedCanopy<erf_canopy_air::BallBerryCanopy> counted{canopy, &count, &first};
        const auto air = erf_canopy_air::solve_canopy_air(
            r_a, r_g, q_sat, q_sat, q_air, Real(1.0001) * q, counted);
        EXPECT_NEAR(air.q, q, tol);
        EXPECT_LE(count, 8);
    }

    // The surface mixing ratio of the step before gives the start: with a bare fraction and
    // slightly different air, the column keeps the solution it had.
    const Real f = Real(0.3), r_u = Real(9.6e4), r_soil = Real(4.0e3);
    for (const Real before : {low, high}) {
        const Real other = (before == low) ? high : low;
        Real q_surf = q_air + f * (before - q_air) +
                      (Real(1.0) - f) * r_a * (q_sat - q_air) / (r_a + r_soil);
        for (const Real drift : {Real(1.0), Real(1.01), Real(0.99), Real(1.0)}) {
            q_surf = erf_canopy_air::surface_with_soil_under_canopy(
                r_a, r_u, r_soil, f, q_sat, Real(1.0), drift * q_air, q_surf, canopy).q_surf;
        }
        const Real q_c = q_air + (q_surf - q_air -
            (Real(1.0) - f) * r_a * (q_sat - q_air) / (r_a + r_soil)) / f;
        EXPECT_NEAR(q_c, before, Real(10.0) * tol);
        EXPECT_GT(std::abs(q_c - other), Real(0.003));
    }
}
