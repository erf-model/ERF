// Unit tests for the large-Courant stability limit of beta_s (ERF_BetaSStabilityLimit.H): with
// erf.use_variable_beta_s unset, the constant beta_s must be raised exactly when it is below the
// limit, to the limit, with the limit capped at 1 on very steep terrain (erf-model/ERF#5082).

#include <ERF_BetaSStabilityLimit.H>

#include <gtest/gtest.h>

using amrex::Real;

TEST(BetaSStabilityLimit, NeutralLimitIsSigma2)
{
    // lambda = 1: the limit is min(sigma^2, 1)
    EXPECT_DOUBLE_EQ(BetaSHighCourantLimit(Real(0.0),  Real(1.0)), Real(0.0));
    EXPECT_DOUBLE_EQ(BetaSHighCourantLimit(Real(0.42), Real(1.0)), Real(0.42));
    EXPECT_DOUBLE_EQ(BetaSHighCourantLimit(Real(3.0),  Real(1.0)), Real(1.0));
}

TEST(BetaSStabilityLimit, DampedLimitAboveNeutral)
{
    // lambda < 1 asks for more off-centering than neutral stability, also over flat terrain
    EXPECT_NEAR(BetaSHighCourantLimit(Real(0.0), Real(0.98)), Real(0.02/1.98), 1.e-12);
    EXPECT_NEAR(BetaSHighCourantLimit(Real(0.2), Real(0.8)),  Real(0.6/1.8),   1.e-12);
    EXPECT_GT  (BetaSHighCourantLimit(Real(0.42), Real(0.9)), Real(0.42));
    // capped at 1 on steep terrain
    EXPECT_DOUBLE_EQ(BetaSHighCourantLimit(Real(3.0), Real(0.8)), Real(1.0));
}

TEST(BetaSStabilityLimit, RaisedOnlyBelowLimit)
{
    // flat or gentle terrain: the default beta_s = 0.1 is kept
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.1), Real(0.0),  Real(1.0)), Real(0.1));
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.1), Real(0.05), Real(1.0)), Real(0.1));
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.1), Real(0.1),  Real(1.0)), Real(0.1));  // at the limit
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.1), Real(0.05), Real(0.98)), Real(0.1));
    // steeper terrain: the default beta_s is raised to the limit
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.1), Real(0.18), Real(1.0)), Real(0.18));
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.1), Real(0.42), Real(1.0)), Real(0.42));
    EXPECT_NEAR     (StableConstantBetaS(Real(0.1), Real(0.42), Real(0.98)),
                     Real((0.84 + 0.02)/1.98), 1.e-12);
    // a larger beta_s covers the steeper slope
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.5), Real(0.42), Real(1.0)), Real(0.5));
    // sigma^2 > 1: raised to 1, not sigma^2
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(0.95), Real(3.0), Real(1.0)), Real(1.0));
    EXPECT_DOUBLE_EQ(StableConstantBetaS(Real(1.0),  Real(3.0), Real(0.8)), Real(1.0));
}
