// Unit tests for the large-Courant stability limit of beta_s (ERF_BetaSStabilityLimit.H): with
// erf.use_variable_beta_s unset, the constant beta_s must be raised exactly when it is below the
// limit, to the limit, with the limit capped at 1 on very steep terrain (erf-model/ERF#5082).

#include <ERF_BetaSStabilityLimit.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <limits>

using amrex::Real;

// In single precision (2 sigma^2 + 1 - lambda)/(1 + lambda) rounds the O(1) numerator and the
// division, up to ~2 eps of an O(1) result (e.g. 0.42 comes back 0.41999996, 0.1 as 0.10000002),
// so the exact comparisons take 4 eps there; a missed raise or a wrong limit is off by >= 1e-2.
// Double precision keeps the exact comparisons and the 1e-12 tolerances.
static const double limit_tol = std::max(1.e-12, double(4 * std::numeric_limits<Real>::epsilon()));
#ifdef AMREX_USE_FLOAT
#define EXPECT_REAL_EQ(a, b) EXPECT_NEAR((a), (b), limit_tol)
#else
#define EXPECT_REAL_EQ(a, b) EXPECT_DOUBLE_EQ((a), (b))
#endif

TEST(BetaSStabilityLimit, NeutralLimitIsSigma2)
{
    // lambda = 1: the limit is min(sigma^2, 1)
    EXPECT_REAL_EQ(BetaSHighCourantLimit(Real(0.0),  Real(1.0)), Real(0.0));
    EXPECT_REAL_EQ(BetaSHighCourantLimit(Real(0.42), Real(1.0)), Real(0.42));
    EXPECT_REAL_EQ(BetaSHighCourantLimit(Real(3.0),  Real(1.0)), Real(1.0));
}

TEST(BetaSStabilityLimit, DampedLimitAboveNeutral)
{
    // lambda < 1 asks for more off-centering than neutral stability, also over flat terrain
    EXPECT_NEAR(BetaSHighCourantLimit(Real(0.0), Real(0.98)), Real(0.02/1.98), limit_tol);
    EXPECT_NEAR(BetaSHighCourantLimit(Real(0.2), Real(0.8)),  Real(0.6/1.8),   limit_tol);
    EXPECT_GT  (BetaSHighCourantLimit(Real(0.42), Real(0.9)), Real(0.42));
    // capped at 1 on steep terrain
    EXPECT_REAL_EQ(BetaSHighCourantLimit(Real(3.0), Real(0.8)), Real(1.0));
}

TEST(BetaSStabilityLimit, RaisedOnlyBelowLimit)
{
    // flat or gentle terrain: the default beta_s = 0.1 is kept
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.1), Real(0.0),  Real(1.0)), Real(0.1));
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.1), Real(0.05), Real(1.0)), Real(0.1));
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.1), Real(0.1),  Real(1.0)), Real(0.1));  // at the limit
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.1), Real(0.05), Real(0.98)), Real(0.1));
    // steeper terrain: the default beta_s is raised to the limit
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.1), Real(0.18), Real(1.0)), Real(0.18));
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.1), Real(0.42), Real(1.0)), Real(0.42));
    EXPECT_NEAR     (StableConstantBetaS(Real(0.1), Real(0.42), Real(0.98)),
                     Real((0.84 + 0.02)/1.98), limit_tol);
    // a larger beta_s covers the steeper slope
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.5), Real(0.42), Real(1.0)), Real(0.5));
    // sigma^2 > 1: raised to 1, not sigma^2
    EXPECT_REAL_EQ(StableConstantBetaS(Real(0.95), Real(3.0), Real(1.0)), Real(1.0));
    EXPECT_REAL_EQ(StableConstantBetaS(Real(1.0),  Real(3.0), Real(0.8)), Real(1.0));
}
