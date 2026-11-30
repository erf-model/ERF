#include <array>
#include "ERF_Constants.H"

#include <gtest/gtest.h>

#include "ERF_GTestMicrophysicsCommon.H"

using namespace microphysics_test;

namespace {

void expect_near_relative (const amrex::Real actual,
                           const amrex::Real expected,
                           const amrex::Real factor = kValueRelTol)
{
    EXPECT_NEAR(actual, expected, scaled_tol(actual, expected, factor));
}

} // namespace

// Motivation: Morrison and SAM only call this gamma wrapper with positive
// arguments. The test locks in that positive-only contract and key identities.
TEST(MicrophysicsGamma, PositiveIdentities)
{
    expect_near_relative(erf_gammafff(amrex::Real(1.0)), amrex::Real(1.0));
    expect_near_relative(erf_gammafff(amrex::Real(0.5)), kSqrtPi);
    expect_near_relative(erf_gammafff(amrex::Real(2.5)), amrex::Real(1.5) * erf_gammafff(amrex::Real(1.5)));
}

// Motivation: The Bolton helper is ERF's Magnus-style exponential fallback for
// hot water saturation pressure. Its derivative should match both the analytic
// derivative of that closed-form expression and a finite-difference check.
TEST(MicrophysicsWaterBolton, DerivativeMatchesAnalyticAndFiniteDifference)
{
    const std::array<amrex::Real, 4> temperatures = {
        amrex::Real(190.0), amrex::Real(240.0), amrex::Real(300.0), amrex::Real(350.0)};

    for (const amrex::Real temperature : temperatures) {
        const amrex::Real esat = erf_esatw_bolton(temperature).esat;
        const amrex::Real derivative = erf_esatw_bolton(temperature).dtesat;
        const amrex::Real expected = cc_derivative_formula(temperature);
        const amrex::Real finite_difference =
            central_difference([] (const amrex::Real value) { return erf_esatw_bolton(value).esat; }, temperature);

        EXPECT_GT(esat, amrex::Real(0.0));
        EXPECT_GT(derivative, amrex::Real(0.0));
        expect_near_relative(derivative, expected, kDerivativeRelTol);
        expect_near_relative(derivative, finite_difference, kDerivativeRelTol);
    }
}

// Motivation: The empirical branch is selectable at runtime. It must report the
// same mbar units as the default branch or the HSE initialization uses the
// wrong vapor pressure by a factor of 100.
TEST(MicrophysicsWaterSaturation, EmpiricalBranchUsesMbarUnits)
{
    expect_near_relative(erf_esatw(amrex::Real(273.15), SatMethod::Huang), kEmpiricalTriplePointMbar);

    const std::array<amrex::Real, 3> temperatures = {
        amrex::Real(273.15), amrex::Real(300.0), amrex::Real(343.15)};

    for (const amrex::Real temperature : temperatures) {
        const amrex::Real empirical = erf_esatw(temperature, SatMethod::Huang);
        const amrex::Real default_fit = erf_esatw(temperature);

        EXPECT_GT(empirical, amrex::Real(0.0));
        expect_near_relative(empirical, default_fit, kEmpiricalAgreementRelTol);
    }
}

// Motivation: The old low-temperature polynomial produced negative vapor
// pressures near 188 K. These regression points must stay positive.
TEST(MicrophysicsWaterSaturation, RegressionCasesStayPositive)
{
    const std::array<amrex::Real, 4> regression_temperatures = {
        amrex::Real(188.16), amrex::Real(188.17), amrex::Real(189.0), amrex::Real(189.17)};

    for (const amrex::Real temperature : regression_temperatures) {
        SCOPED_TRACE(std::to_string(temperature));
        EXPECT_GT(erf_esatw(temperature), amrex::Real(0.0));
    }
}

// Motivation: The water saturation helper should never go negative anywhere in
// the supported cold-to-warm range used by the current branch logic.
TEST(MicrophysicsWaterSaturation, NoNegativeValuesOnRepresentativeGrid)
{
    for (int index = 0; index <= 64; ++index) {
        const amrex::Real temperature = amrex::Real(188.16) + amrex::Real(2.5) * index;
        EXPECT_GT(erf_esatw(temperature), amrex::Real(0.0));
    }
}

// Motivation: The low and high water-branch switches do not need to be exactly
// continuous, but they must avoid the large jump created by the old cold fit.
TEST(MicrophysicsWaterSaturation, SwitchJumpsStayBounded)
{
    const amrex::Real low_below = erf_esatw(kWaterLowerSwitchK - amrex::Real(1.0e-3));
    const amrex::Real low_above = erf_esatw(kWaterLowerSwitchK + amrex::Real(1.0e-3));
    const amrex::Real high_below = erf_esatw(kWaterUpperSwitchK - amrex::Real(1.0e-3));
    const amrex::Real high_above = erf_esatw(kWaterUpperSwitchK + amrex::Real(1.0e-3));

    EXPECT_NEAR(low_above, low_below, scaled_tol(low_above, low_below, kSwitchValueRelTol));
    EXPECT_NEAR(high_above, high_below, scaled_tol(high_above, high_below, kSwitchValueRelTol));
}

// Motivation: The value and derivative use the same branch selector, but the
// two fitted forms are independent. This test characterizes the derivative jump
// directly rather than using a finite difference across the switch.
TEST(MicrophysicsWaterSaturation, SwitchDerivativeJumpsStayBounded)
{
    const amrex::Real low_below = erf_dtesatw(kWaterLowerSwitchK - amrex::Real(1.0e-3));
    const amrex::Real low_above = erf_dtesatw(kWaterLowerSwitchK + amrex::Real(1.0e-3));
    const amrex::Real high_below = erf_dtesatw(kWaterUpperSwitchK - amrex::Real(1.0e-3));
    const amrex::Real high_above = erf_dtesatw(kWaterUpperSwitchK + amrex::Real(1.0e-3));

    EXPECT_NEAR(low_above, low_below, scaled_tol(low_above, low_below, kSwitchDerivativeRelTol));
    EXPECT_NEAR(high_above, high_below, scaled_tol(high_above, high_below, kSwitchDerivativeRelTol));
}

// Motivation: The Flatau water branch uses the polynomial only inside its
// switch interval, Murphy & Koop colder and Bolton hotter. The positivity
// clause is currently defensive: within the active [-70, 70] C switch interval
// the Flatau polynomial stays positive on this branch.
TEST(MicrophysicsWaterSaturation, BranchSelectorBoundariesAndPositivityGuard)
{
    const amrex::Real cold = kWaterLowerSwitchK - amrex::Real(1.0e-3);
    const amrex::Real hot  = kWaterUpperSwitchK + amrex::Real(1.0e-3);
    EXPECT_EQ(erf_esatw(cold), erf_esatw_murphy_koop(cold).esat);
    EXPECT_EQ(erf_esatw(amrex::Real(273.16)), erf_esatw_flatau_poly(amrex::Real(0.0)));
    EXPECT_EQ(erf_esatw(hot), erf_esatw_bolton(hot).esat);

    for (int dtt_c = -69; dtt_c <= 69; ++dtt_c) {
        const amrex::Real dtt = amrex::Real(dtt_c);
        SCOPED_TRACE(std::to_string(static_cast<double>(dtt)));
        EXPECT_GT(erf_esatw_flatau_poly(dtt), amrex::Real(0.0));
    }
}

// Motivation: The water saturation helper and its derivative must represent the
// same piecewise function away from the explicit branch transitions.
TEST(MicrophysicsWaterSaturation, DerivativeMatchesFiniteDifferenceAwayFromSwitches)
{
    const std::array<amrex::Real, 4> temperatures = {
        amrex::Real(190.0), amrex::Real(210.0), amrex::Real(300.0), amrex::Real(345.0)};
    amrex::Real previous = -amrex::Real(1.0);

    for (const amrex::Real temperature : temperatures) {
        const amrex::Real esat = erf_esatw(temperature);
        const amrex::Real derivative = erf_dtesatw(temperature);
        const amrex::Real finite_difference =
            central_difference([] (const amrex::Real value) { return erf_esatw(value); }, temperature);

        EXPECT_GT(esat, amrex::Real(0.0));
        EXPECT_GT(derivative, amrex::Real(0.0));
        expect_near_relative(derivative, finite_difference, kDerivativeRelTol);

        if (previous > amrex::Real(0.0)) {
            EXPECT_GT(esat, previous);
        }
        previous = esat;
    }
}

// Motivation: Ice saturation intentionally clamps to zero above freezing.
// These checks document that preserved discontinuity explicitly.
TEST(MicrophysicsIceSaturation, PreservesAboveFreezingClamp)
{
    expect_near_relative(erf_esati(amrex::Real(273.16)), amrex::Real(6.11147274));
    EXPECT_EQ(erf_esati(amrex::Real(273.160001)), amrex::Real(0.0));
    expect_near_relative(erf_dtesati(amrex::Real(273.16)), amrex::Real(0.503223089));
    EXPECT_EQ(erf_dtesati(amrex::Real(273.160001)), amrex::Real(0.0));
}

// Motivation: The ice value and derivative polynomials should stay positive and
// agree with finite differences over the documented derivative domain.
TEST(MicrophysicsIceSaturation, DerivativeMatchesFiniteDifferenceWithinContract)
{
    const std::array<amrex::Real, 4> temperatures = {
        amrex::Real(188.1601), amrex::Real(210.0), amrex::Real(240.0), amrex::Real(260.0)};
    amrex::Real previous = -amrex::Real(1.0);

    for (const amrex::Real temperature : temperatures) {
        const amrex::Real esat = erf_esati(temperature);
        const amrex::Real derivative = erf_dtesati(temperature);

        EXPECT_GT(esat, amrex::Real(0.0));
        EXPECT_GT(derivative, amrex::Real(0.0));

        if (temperature > amrex::Real(188.16)) {
            const amrex::Real finite_difference =
                central_difference([] (const amrex::Real value) { return erf_esati(value); }, temperature);
            expect_near_relative(derivative, finite_difference, kDerivativeRelTol);
        }

        if (previous > amrex::Real(0.0)) {
            EXPECT_GT(esat, previous);
        }
        previous = esat;
    }
}

// Motivation: The Flatau ice value fit is valid down to about 183.16 K and
// falls back to Murphy & Koop below that instead of aborting.
TEST(MicrophysicsIceSaturation, ValueColdContract)
{
    const amrex::Real inside = amrex::Real(183.16) + amrex::Real(1.0e-3);
    const amrex::Real below  = amrex::Real(183.16) - amrex::Real(1.0e-3);
    EXPECT_EQ(erf_esati(inside), erf_esati_flatau_poly(inside - amrex::Real(273.16)));
    EXPECT_EQ(erf_esati(below), erf_esati_murphy_koop(below).esat);
    EXPECT_GT(erf_esati(below), amrex::Real(0.0));
}

// Motivation: The derivative fit is stated down to about 188.16 K and is
// extended to the 183.16 K value-fit limit. Over that gap it must stay close to
// Murphy & Koop, unlike the analytic derivative of the value polynomial.
TEST(MicrophysicsIceSaturation, DerivativeColdContract)
{
    EXPECT_GT(erf_dtesati(amrex::Real(188.16) + amrex::Real(1.0e-3)), amrex::Real(0.0));

    for (const amrex::Real temperature : {amrex::Real(183.2), amrex::Real(185.0), amrex::Real(188.16)}) {
        SCOPED_TRACE(std::to_string(temperature));
        EXPECT_EQ(erf_dtesati(temperature), erf_dtesati_flatau_poly(temperature - amrex::Real(273.16)));
        const amrex::Real reference = erf_esati_murphy_koop(temperature).dtesat;
        EXPECT_NEAR(erf_dtesati(temperature), reference, amrex::Real(5.0e-2) * reference);
    }
}

// Motivation: Below freezing, saturation vapor pressure over ice should stay
// below the corresponding supercooled-water saturation vapor pressure.
TEST(MicrophysicsIceSaturation, IcePressureStaysBelowSupercooledWater)
{
    for (int temperature = 230; temperature <= 270; temperature += 5) {
        const amrex::Real t = amrex::Real(temperature);
        EXPECT_LT(erf_esati(t), erf_esatw(t));
    }
}

// Motivation: The qsat helpers should differentiate the actual capped
// implementation, not the uncapped algebraic form.
TEST(MicrophysicsQSat, WaterNormalBranchMatchesFiniteDifference)
{
    const std::array<std::pair<amrex::Real, amrex::Real>, 2> states = {{
        {amrex::Real(260.0), amrex::Real(800.0)},
        {amrex::Real(300.0), amrex::Real(800.0)}
    }};

    for (const auto& state : states) {
        const amrex::Real temperature = state.first;
        const amrex::Real pressure = state.second;
        const amrex::Real esat = erf_esatw(temperature);
        SCOPED_TRACE(tp_label("water-normal", temperature, pressure));
        ASSERT_TRUE(uses_normal_qsat_branch(esat, pressure));

        amrex::Real qsat;
        amrex::Real dqsat;
        erf_qsatw(temperature, pressure, qsat);
        erf_dtqsatw(temperature, pressure, dqsat);

        const amrex::Real expected = RdoRv * erf_dtesatw(temperature) * pressure /
                                     ((pressure - esat) * (pressure - esat));
        const amrex::Real finite_difference = central_difference(
            [pressure] (const amrex::Real value) {
                amrex::Real qsat_local;
                erf_qsatw(value, pressure, qsat_local);
                return qsat_local;
            },
            temperature);

        EXPECT_GE(qsat, amrex::Real(0.0));
        EXPECT_LE(qsat, RdoRv);
        EXPECT_GT(dqsat, amrex::Real(0.0));
        expect_near_relative(dqsat, expected, kDerivativeRelTol);
        expect_near_relative(dqsat, finite_difference, kDerivativeRelTol);
    }
}

// Motivation: The uncapped qsat helper should preserve the same algebraic
// information as the underlying saturation vapor pressure when inverted.
TEST(MicrophysicsQSat, WaterNormalBranchRoundTripRecoversEsat)
{
    const std::array<std::pair<amrex::Real, amrex::Real>, 2> states = {{
        {amrex::Real(260.0), amrex::Real(800.0)},
        {amrex::Real(300.0), amrex::Real(800.0)}
    }};

    for (const auto& state : states) {
        const amrex::Real temperature = state.first;
        const amrex::Real pressure = state.second;
        const amrex::Real esat = erf_esatw(temperature);
        SCOPED_TRACE(tp_label("water-roundtrip", temperature, pressure));
        ASSERT_TRUE(uses_normal_qsat_branch(esat, pressure));

        amrex::Real qsat;
        erf_qsatw(temperature, pressure, qsat);
        const amrex::Real recovered_esat = pressure * qsat / (RdoRv + qsat);

        expect_near_relative(recovered_esat, esat);
    }
}

// Motivation: Once the qsat cap is active, qsat should be fixed at RdoRv and
// its temperature derivative should collapse to zero.
TEST(MicrophysicsQSat, WaterCappedBranchIsConstant)
{
    const amrex::Real temperature = amrex::Real(300.0);
    const amrex::Real pressure = capped_branch_pressure(erf_esatw(temperature));

    amrex::Real qsat;
    amrex::Real dqsat;
    erf_qsatw(temperature, pressure, qsat);
    erf_dtqsatw(temperature, pressure, dqsat);

    expect_near_relative(qsat, RdoRv);
    expect_near_relative(dqsat, amrex::Real(0.0));
}

// Motivation: Ice qsat uses the same capped formula and must preserve the same
// normal-branch and capped-branch contracts.
TEST(MicrophysicsQSat, IceNormalAndCappedBranchesAreConsistent)
{
    const amrex::Real temperature = amrex::Real(260.0);
    const amrex::Real normal_pressure = amrex::Real(800.0);
    const amrex::Real capped_pressure = microphysics_test::capped_branch_pressure(erf_esati(temperature));

    amrex::Real qsat_normal;
    amrex::Real dqsat_normal;
    amrex::Real qsat_capped;
    amrex::Real dqsat_capped;
    erf_qsati(temperature, normal_pressure, qsat_normal);
    erf_dtqsati(temperature, normal_pressure, dqsat_normal);
    erf_qsati(temperature, capped_pressure, qsat_capped);
    erf_dtqsati(temperature, capped_pressure, dqsat_capped);

    const amrex::Real esat = erf_esati(temperature);
    ASSERT_TRUE(uses_normal_qsat_branch(esat, normal_pressure));
    EXPECT_GT(dqsat_normal, amrex::Real(0.0));
    EXPECT_GE(qsat_normal, amrex::Real(0.0));
    EXPECT_LE(qsat_normal, RdoRv);
    expect_near_relative(qsat_capped, RdoRv);
    expect_near_relative(dqsat_capped, amrex::Real(0.0));
}

// Motivation: The public ice qsat-derivative wrapper should preserve the
// above-freezing clamp instead of relying on callers to avoid warm inputs.
TEST(MicrophysicsQSat, IceDerivativeClampsAboveFreezing)
{
    amrex::Real dqsat;
    erf_dtqsati(amrex::Real(273.160001), amrex::Real(800.0), dqsat);
    EXPECT_EQ(dqsat, amrex::Real(0.0));
}

// Motivation: The ice qsat helper should agree with both the finite-difference
// derivative and the algebraic inversion of the uncapped branch.
TEST(MicrophysicsQSat, IceNormalBranchFiniteDifferenceAndRoundTrip)
{
    const std::array<std::pair<amrex::Real, amrex::Real>, 2> states = {{
        {amrex::Real(240.0), amrex::Real(800.0)},
        {amrex::Real(260.0), amrex::Real(800.0)}
    }};

    for (const auto& state : states) {
        const amrex::Real temperature = state.first;
        const amrex::Real pressure = state.second;
        const amrex::Real esat = erf_esati(temperature);
        SCOPED_TRACE(tp_label("ice-roundtrip", temperature, pressure));
        ASSERT_TRUE(uses_normal_qsat_branch(esat, pressure));

        amrex::Real qsat;
        amrex::Real dqsat;
        erf_qsati(temperature, pressure, qsat);
        erf_dtqsati(temperature, pressure, dqsat);

        const amrex::Real recovered_esat = pressure * qsat / (RdoRv + qsat);
        const amrex::Real finite_difference = central_difference(
            [pressure] (const amrex::Real value) {
                amrex::Real qsat_local;
                erf_qsati(value, pressure, qsat_local);
                return qsat_local;
            },
            temperature);

        expect_near_relative(recovered_esat, esat);
        expect_near_relative(dqsat, finite_difference, kDerivativeRelTol);
    }
}

// Motivation: These are physical property checks rather than regression values:
// qsat should stay bounded, increase with temperature, and decrease with
// pressure while it remains on the uncapped branch.
TEST(MicrophysicsQSat, BoundsAndMonotonicityHoldOnNormalBranch)
{
    const std::array<amrex::Real, 4> temperatures = {
        amrex::Real(240.0), amrex::Real(260.0), amrex::Real(280.0), amrex::Real(300.0)};
    const std::array<amrex::Real, 3> pressures = {
        amrex::Real(500.0), amrex::Real(800.0), amrex::Real(1000.0)};

    amrex::Real previous_water = -amrex::Real(1.0);
    amrex::Real previous_ice = -amrex::Real(1.0);

    for (const amrex::Real temperature : temperatures) {
        amrex::Real qsat_water;
        amrex::Real qsat_ice;
        erf_qsatw(temperature, amrex::Real(800.0), qsat_water);
        erf_qsati(std::min(temperature, amrex::Real(260.0)), amrex::Real(800.0), qsat_ice);

        EXPECT_GE(qsat_water, amrex::Real(0.0));
        EXPECT_LE(qsat_water, RdoRv);

        if (temperature <= amrex::Real(260.0)) {
            EXPECT_GE(qsat_ice, amrex::Real(0.0));
            EXPECT_LE(qsat_ice, RdoRv);
            if (previous_ice > amrex::Real(0.0)) {
                EXPECT_GT(qsat_ice, previous_ice);
            }
            previous_ice = qsat_ice;
        }

        if (previous_water > amrex::Real(0.0)) {
            EXPECT_GT(qsat_water, previous_water);
        }
        previous_water = qsat_water;
    }

    for (const amrex::Real temperature : {amrex::Real(260.0), amrex::Real(300.0)}) {
        amrex::Real previous = -amrex::Real(1.0);

        for (const amrex::Real pressure : pressures) {
            amrex::Real qsat;
            erf_qsatw(temperature, pressure, qsat);

            if (previous > amrex::Real(0.0)) {
                EXPECT_LT(qsat, previous);
            }
            previous = qsat;
        }
    }
}

// Motivation: The empirical branch is only useful if the downstream HSE helper
// converts both water-pressure fits from mbar to Pa the same way.
TEST(MicrophysicsHSE, SaturationPressureUsesMbarToPaForBothBranches)
{
    const std::array<amrex::Real, 2> temperatures = {
        amrex::Real(273.15), amrex::Real(300.0)};

    for (const amrex::Real temperature : temperatures) {
        expect_near_relative(HSEutils::compute_saturation_pressure(temperature, SatMethod::Flatau),
                             amrex::Real(100.0) * erf_esatw(temperature, SatMethod::Flatau));
        expect_near_relative(HSEutils::compute_saturation_pressure(temperature, SatMethod::Huang),
                             amrex::Real(100.0) * erf_esatw(temperature, SatMethod::Huang));
    }

    expect_near_relative(HSEutils::compute_saturation_pressure(amrex::Real(273.15), SatMethod::Huang),
                         kEmpiricalTriplePointPa);
}

namespace {

constexpr std::array<SatMethod, 5> kSatMethods = {
    SatMethod::Flatau, SatMethod::MurphyKoop, SatMethod::GoffGratch, SatMethod::Bolton, SatMethod::Huang};

// Strictly relative comparison: the cold saturation pressures are far below the
// absolute floor of scaled_tol.
void expect_rel (const amrex::Real actual, const amrex::Real expected, const amrex::Real rel)
{
    EXPECT_NEAR(actual, expected, rel * std::abs(expected));
}

} // namespace

// Motivation: Each correlation must reproduce a published reference value so a
// coefficient typo cannot hide behind the agreement between methods.
TEST(MicrophysicsSatMethods, PublishedReferenceValues)
{
    // Murphy & Koop (2005): 611.657 Pa at the triple point over both phases
    expect_rel(erf_esatw(amrex::Real(273.16), SatMethod::MurphyKoop), amrex::Real(6.11657), amrex::Real(1.0e-5));
    expect_rel(erf_esati(amrex::Real(273.16), SatMethod::MurphyKoop), amrex::Real(6.11657), amrex::Real(1.0e-5));
    // Goff & Gratch (1946): 1013.246 hPa at the steam point, 6.1071 hPa over ice at the triple point
    expect_rel(erf_esatw(amrex::Real(373.16), SatMethod::GoffGratch), amrex::Real(1013.246), amrex::Real(1.0e-6));
    expect_rel(erf_esati(amrex::Real(273.16), SatMethod::GoffGratch), amrex::Real(6.1071), amrex::Real(1.0e-6));
    // Huang (2018): 2339.2 Pa over water at 20 C, 103.25 Pa over ice at -20 C
    expect_rel(erf_esatw(amrex::Real(293.15), SatMethod::Huang), amrex::Real(23.392), amrex::Real(1.0e-4));
    expect_rel(erf_esati(amrex::Real(253.15), SatMethod::Huang), amrex::Real(1.0325), amrex::Real(1.0e-3));
}

// Motivation: Every correlation's analytic derivative must match its value
// away from the fallback switches, over water and ice.
TEST(MicrophysicsSatMethods, DerivativesMatchFiniteDifference)
{
    const std::array<amrex::Real, 6> temperatures = {
        amrex::Real(150.0), amrex::Real(178.0), amrex::Real(215.0),
        amrex::Real(250.0), amrex::Real(270.0), amrex::Real(300.0)};

    for (const SatMethod method : kSatMethods) {
        if (method == SatMethod::Flatau) { continue; } // independent value/derivative fits
        for (const amrex::Real temperature : temperatures) {
            SCOPED_TRACE(std::string(amrex::getEnumNameString(method)) + " " + std::to_string(temperature));
            const SatVaporPressure esw = erf_esatw_and_dt(temperature, method);
            expect_rel(esw.dtesat,
                central_difference([method] (const amrex::Real t) { return erf_esatw(t, method); }, temperature),
                kDerivativeRelTol);
            if (temperature < amrex::Real(273.16)) {
                const SatVaporPressure esi = erf_esati_and_dt(temperature, method);
                expect_rel(esi.dtesat,
                    central_difference([method] (const amrex::Real t) { return erf_esati(t, method); }, temperature),
                    kDerivativeRelTol);
            }
        }
    }
}

// Motivation: The fused qsat/dqsat calls exist only to save a correlation
// evaluation, so they must return exactly what the separate calls do.
TEST(MicrophysicsSatMethods, FusedCallsMatchSeparateCalls)
{
    const amrex::Real pressure = amrex::Real(850.0);
    for (const SatMethod method : kSatMethods) {
        for (const amrex::Real temperature : {amrex::Real(180.0), amrex::Real(230.0), amrex::Real(290.0)}) {
            amrex::Real qs, dqs, qs_fused, dqs_fused;
            erf_qsatw(temperature, pressure, qs, method);
            erf_dtqsatw(temperature, pressure, dqs, method);
            erf_qsatw_dtqsatw(temperature, pressure, qs_fused, dqs_fused, method);
            EXPECT_EQ(qs, qs_fused);
            EXPECT_EQ(dqs, dqs_fused);

            erf_qsati(temperature, pressure, qs, method);
            erf_dtqsati(temperature, pressure, dqs, method);
            erf_qsati_dtqsati(temperature, pressure, qs_fused, dqs_fused, method);
            EXPECT_EQ(qs, qs_fused);
            EXPECT_EQ(dqs, dqs_fused);
        }
    }
}

// Motivation: Every correlation must stay positive and monotonic down to the
// Murphy & Koop fit limits (and below), where the old helpers aborted.
TEST(MicrophysicsSatMethods, ColdFallbackStaysPositiveAndMonotonic)
{
    for (const SatMethod method : kSatMethods) {
        SCOPED_TRACE(amrex::getEnumNameString(method));
        amrex::Real prev_w = amrex::Real(0.0);
        amrex::Real prev_i = amrex::Real(0.0);
        for (int index = 0; index <= 160; ++index) {
            const amrex::Real temperature = amrex::Real(100.0) + amrex::Real(1.0) * index;
            const amrex::Real esw = erf_esatw(temperature, method);
            const amrex::Real esi = erf_esati(temperature, method);
            EXPECT_GT(esw, prev_w);
            // The Flatau ice polynomial runs low near its -90 C limit, so the value
            // steps down where it takes over from Murphy & Koop
            const bool flatau_ice_switch = (method == SatMethod::Flatau) &&
                                           (temperature - amrex::Real(1.0) < flatau_ice_min_dtt + amrex::Real(273.16)) &&
                                           (temperature >= flatau_ice_min_dtt + amrex::Real(273.16));
            if (!flatau_ice_switch) {
                EXPECT_GT(esi, prev_i);
            }
            EXPECT_GT(erf_dtesatw(temperature, method), amrex::Real(0.0));
            EXPECT_GT(erf_dtesati(temperature, method), amrex::Real(0.0));
            prev_w = esw;
            prev_i = esi;
        }
    }
}

// Motivation: Ice over every correlation is 0 above freezing, while the
// WRF-scheme helper follows the water curve there instead.
TEST(MicrophysicsSatMethods, IceAboveFreezing)
{
    const amrex::Real warm = amrex::Real(280.0);
    const amrex::Real cold = amrex::Real(260.0);
    for (const SatMethod method : kSatMethods) {
        EXPECT_EQ(erf_esati(warm, method), amrex::Real(0.0));
        EXPECT_EQ(erf_dtesati(warm, method), amrex::Real(0.0));
        EXPECT_EQ(erf_esati_or_esatw(warm, method), erf_esatw(warm, method));
        EXPECT_EQ(erf_esati_or_esatw(cold, method), erf_esati(cold, method));
    }
}

// Motivation: Bolton has no ice formula, so its ice branch is Murphy & Koop.
TEST(MicrophysicsSatMethods, BoltonIceIsMurphyKoop)
{
    for (const amrex::Real temperature : {amrex::Real(150.0), amrex::Real(230.0), amrex::Real(270.0)}) {
        EXPECT_EQ(erf_esati(temperature, SatMethod::Bolton), erf_esati(temperature, SatMethod::MurphyKoop));
    }
}
