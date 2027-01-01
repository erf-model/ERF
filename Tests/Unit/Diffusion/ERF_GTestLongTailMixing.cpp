// Unit tests for the long-tail stable mixing of the k-eqn RANS closure
// (erf.rans_long_tail_length, ERF_LongTailMixing.H): the same inline function
// that ComputeTurbulentViscosityRANS evaluates on the device.

#include <ERF_LongTailMixing.H>

#include <gtest/gtest.h>

#include <cmath>
#include <type_traits>

using amrex::Real;

namespace {

constexpr Real kappa = Real(0.41);

Real rel_tol ()
{
    return std::is_same_v<Real, float> ? Real(1e-5) : Real(1e-12);
}

} // namespace

// Published coefficients (b = 5, d = 1; IFS documentation Part IV, Cy50r1,
// Eqs. 3.55 and 3.57), values computed independently: Ri = 1e-4 / 0.02^2 =
// 0.25, lambda = 30 m, z = 500 m, l = 1 / (1 / 205 + 1 / 30) = 26.1702128 m,
// f_m = 1 / (1 + 2.5 / sqrt(1.25)) = 0.309017, f_h = 1 / (1 + 2.5 sqrt(1.25))
// = 0.263519. The same values as kynema-sgf's KLAxellFreeAtmosphere.long_tail.
TEST(LongTailMixing, PublishedValues)
{
    const auto K = long_tail::diffusivities(Real(30), kappa, Real(500), Real(1e-4), Real(0.02));
    EXPECT_NEAR(K.Km, Real(4.232791405974268),  rel_tol() * Real(4.232791405974268));
    EXPECT_NEAR(K.Kh, Real(3.6093001410566976), rel_tol() * Real(3.6093001410566976));
}

// The mixing length is the harmonic blend of kappa z and lambda: near the
// wall it is kappa z, far above it lambda.
TEST(LongTailMixing, MixingLengthLimits)
{
    // Ri = 0.25 everywhere: K / (S f_m) = l^2
    const Real S = Real(0.02), N2 = Real(1e-4);
    const Real fm = Real(1) / (Real(1) + Real(2.5) / std::sqrt(Real(1.25)));
    const auto Kz = long_tail::diffusivities(Real(30), kappa, Real(1), N2, S);
    const Real lz = Real(1) / (Real(1) / Real(0.41) + Real(1) / Real(30));
    EXPECT_NEAR(Kz.Km, lz * lz * S * fm, rel_tol() * Kz.Km);
    const auto Kh = long_tail::diffusivities(Real(30), kappa, Real(1e6), N2, S);
    EXPECT_NEAR(Kh.Km / (S * fm), Real(30) * Real(30), Real(1e-3) * Real(900));
}

// The tails: f_m ~ Ri^(-1/2), f_h ~ Ri^(-3/2). Ri = 400 and 1600.
TEST(LongTailMixing, AsymptoticTails)
{
    const auto a = long_tail::diffusivities(Real(30), kappa, Real(500), Real(0.16), Real(0.02));
    const auto b = long_tail::diffusivities(Real(30), kappa, Real(500), Real(0.64), Real(0.02));
    EXPECT_NEAR(b.Km / a.Km, Real(0.5),   Real(2e-3));
    EXPECT_NEAR(b.Kh / a.Kh, Real(0.125), Real(1e-3));
}

// Off, unstable or neutral, without shear and at the wall: no mixing
TEST(LongTailMixing, ZeroCases)
{
    const Real z = Real(500), N2 = Real(1e-4), S = Real(0.02);
    for (const auto& K : {long_tail::diffusivities(Real(0),  kappa, z, N2, S),
                          long_tail::diffusivities(Real(30), kappa, z, -N2, S),
                          long_tail::diffusivities(Real(30), kappa, z, Real(0), S),
                          long_tail::diffusivities(Real(30), kappa, z, N2, Real(0)),
                          long_tail::diffusivities(Real(30), kappa, Real(0), N2, S)}) {
        EXPECT_EQ(K.Km, Real(0));
        EXPECT_EQ(K.Kh, Real(0));
    }
}
