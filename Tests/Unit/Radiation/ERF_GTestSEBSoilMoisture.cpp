#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include <ERF_NoahMPSoilTable.H>
#include <ERF_BallBerry.H>
#include <ERF_SimplifiedSEB.H>
#include <ERF_SkinMoistureFlux.H>
#include <ERF_SurfaceMoisture.H>
#include <ERF_NoahMPVegetationTable.H>

// The pieces of erf.radiation.seb_surface_layer_uses_moisture: the soil-water factor of
// the force-restore surface, the surface mixing ratio the surface layer takes from beta or
// from the two source fluxes (with the bare soil's pore-air humidity),
// Noah-MP's soil and vegetation tables (wilting point, field capacity, Jarvis parameters,
// monthly leaf area index), the Jarvis canopy and Sakaguchi-Zeng soil resistances, the
// aerodynamic resistance, the vapor-deficit factor,
// and the surface heat capacity derived from the soil.

namespace {
using amrex::Real;
constexpr Real tol = sizeof(Real) == 8 ? Real(1.0e-14) : Real(1.0e-6);
}

TEST(SEBSoilMoisture, AvailabilityIsLinearBetweenWiltingPointAndFieldCapacity)
{
    const Real wilt = Real(0.12);
    const Real fc = Real(0.387);
    EXPECT_EQ(seb_moisture_availability(Real(0.05), wilt, fc), Real(0.0));
    EXPECT_EQ(seb_moisture_availability(wilt, wilt, fc), Real(0.0));
    EXPECT_NEAR(seb_moisture_availability(Real(0.25), wilt, fc),
                (Real(0.25) - wilt) / (fc - wilt), tol);
    EXPECT_EQ(seb_moisture_availability(fc, wilt, fc), Real(1.0));
    EXPECT_EQ(seb_moisture_availability(Real(0.45), wilt, fc), Real(1.0));
}

TEST(SEBSoilMoisture, AvailabilityIsZeroForInvalidInputs)
{
    // No range between wilting point and field capacity, or a non-finite water content:
    // the surface does not evaporate rather than evaporating at an undefined rate.
    EXPECT_EQ(seb_moisture_availability(Real(0.3), Real(0.2), Real(0.2)), Real(0.0));
    EXPECT_EQ(seb_moisture_availability(Real(0.3), Real(0.3), Real(0.2)), Real(0.0));
    EXPECT_EQ(seb_moisture_availability(std::numeric_limits<Real>::quiet_NaN(),
                                        Real(0.1), Real(0.3)), Real(0.0));
}

TEST(SEBSoilMoisture, SurfaceMixingRatioBlendsSaturationAndAir)
{
    const Real q_sat = Real(0.030);
    const Real q_air = Real(0.010);
    // beta = 1: saturated surface; beta = 0: the air's own, so no moisture flux.
    EXPECT_EQ(erf_surface_moisture::surface_mixing_ratio(Real(1.0), q_sat, q_air), q_sat);
    EXPECT_EQ(erf_surface_moisture::surface_mixing_ratio(Real(0.0), q_sat, q_air), q_air);
    // The flux, proportional to q_surface - q_air, is beta times the potential one.
    const Real beta = Real(0.4);
    const Real q_surface = erf_surface_moisture::surface_mixing_ratio(beta, q_sat, q_air);
    EXPECT_NEAR(q_surface - q_air, beta * (q_sat - q_air), tol);
    // Out-of-range beta is clamped.
    EXPECT_EQ(erf_surface_moisture::surface_mixing_ratio(Real(1.5), q_sat, q_air), q_sat);
    EXPECT_EQ(erf_surface_moisture::surface_mixing_ratio(Real(-0.5), q_sat, q_air), q_air);
}

TEST(SEBSoilMoisture, NoahMPSoilTableLookup)
{
    // Silty clay loam (STAS 8), as NoahmpTable.TBL has it.
    const NoahMPSoilParams* silty_clay_loam = noahmp_soil_params(8);
    ASSERT_NE(silty_clay_loam, nullptr);
    EXPECT_EQ(silty_clay_loam->smc_wilt, Real(0.120));
    EXPECT_EQ(silty_clay_loam->smc_ref, Real(0.387));
    EXPECT_EQ(silty_clay_loam->smc_max, Real(0.464));
    // Categories are numbered from 1, and there are 19.
    EXPECT_NE(noahmp_soil_params(1), nullptr);
    EXPECT_NE(noahmp_soil_params(19), nullptr);
    EXPECT_EQ(noahmp_soil_params(0), nullptr);
    EXPECT_EQ(noahmp_soil_params(20), nullptr);
    // Every land category has a field capacity above its wilting point; water does not.
    for (int category = 1; category <= noahmp_num_soil_categories; ++category) {
        const NoahMPSoilParams* soil = noahmp_soil_params(category);
        if (category == 14) {
            EXPECT_FALSE(soil->smc_ref > soil->smc_wilt);
        } else {
            EXPECT_GT(soil->smc_ref, soil->smc_wilt) << "category " << category;
        }
    }
}

TEST(SEBSoilMoisture, CanopyResistanceFollowsJarvis)
{
    // Noah-MP's grassland (MODIS 10): RS 40 s/m, RGL 100 W/m^2, TOPT 298 K, RSMAX 5000 s/m.
    const NoahMPVegetationParams* grass = noahmp_vegetation_params(10);
    ASSERT_NE(grass, nullptr);
    const Real lai = Real(2.0);
    const Real sw = Real(800.0);
    const Real r = seb_canopy_resistance_without_vpd(grass->rs_min, grass->rs_max, grass->rgl,
                                                     grass->t_opt, lai, sw, grass->t_opt, Real(1.0));
    // At TOPT and a wet soil only the radiation factor acts.
    const Real f = Real(0.55) * Real(2.0) * sw / (grass->rgl * lai);
    const Real f_sw = (f + grass->rs_min / grass->rs_max) / (Real(1.0) + f);
    EXPECT_NEAR(r, grass->rs_min / (lai * f_sw), tol * r);
    // Darker, hotter (or colder) and drier all raise it.
    EXPECT_GT(seb_canopy_resistance_without_vpd(grass->rs_min, grass->rs_max, grass->rgl,
                                                grass->t_opt, lai, Real(100.0), grass->t_opt, Real(1.0)), r);
    EXPECT_GT(seb_canopy_resistance_without_vpd(grass->rs_min, grass->rs_max, grass->rgl,
                                                grass->t_opt, lai, sw, grass->t_opt + Real(10.0), Real(1.0)), r);
    EXPECT_GT(seb_canopy_resistance_without_vpd(grass->rs_min, grass->rs_max, grass->rgl,
                                                grass->t_opt, lai, sw, grass->t_opt, Real(0.5)), r);
    // No leaves: no transpiration.
    EXPECT_EQ(seb_canopy_resistance_without_vpd(grass->rs_min, grass->rs_max, grass->rgl,
                                                grass->t_opt, Real(0.0), sw, grass->t_opt, Real(1.0)),
              Real(1.0e6));
}

// Reference values from Noah-MP's own routine (ResistanceCanopyStomataBallBerry of
// Submodules/Noah-MP at abb2a34, compiled alone in double precision with the MODIS table's
// constants, foliage nitrogen 1 % and a leaf boundary layer of 30 s/m).
TEST(SEBSoilMoisture, BallBerryLeafMatchesNoahMP)
{
    using namespace erf_ball_berry;
    struct Case { double par, t_leaf, t_air, p, rh, soil, vcmax25, slope, t_min, expected; };
    const Case cases[] = {
        {241.0, 310.0, 301.0, 1.0e5, 0.35, 0.45, 40.0, 9.0, 273.0, 2060.0123700349},  // hot, dry air
        { 15.0, 295.0, 293.0, 1.0e5, 0.70, 1.00, 40.0, 9.0, 273.0,  701.8910825968},  // limited by light
        {200.0, 298.0, 296.0, 9.0e4, 0.60, 1.00, 80.0, 9.0, 273.0,  143.1947029610},  // cropland, moist
        {200.0, 313.0, 303.0, 1.0e5, 0.10, 0.80, 50.0, 6.0, 265.0, 1588.1679361204},  // humidity floor
        {150.0, 300.0, 302.0, 1.0e5, 1.10, 0.60, 60.0, 9.0, 273.0,  194.4981741026},  // dew: humidity cap
        {100.0, 270.0, 271.0, 1.0e5, 0.80, 1.00, 40.0, 9.0, 273.0, 22191.7061605064}, // below TMIN
        {100.0, 270.0, 271.0, 1.0e5, 0.80, 1.00, 50.0, 6.0, 265.0, 2296.7527610618},  // above TMIN
        {  0.0, 290.0, 289.0, 1.0e5, 0.80, 1.00, 40.0, 9.0, 273.0, 20809.5237698866}, // night
    };
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-11) : Real(1.0e-3);
    for (const Case& c : cases) {
        const Leaf leaf{Real(c.par), Real(c.t_leaf), Real(c.t_air), Real(c.p), Real(c.rh),
                        leaf_capacity(Real(c.vcmax25), Real(c.soil)), Real(c.slope), Real(c.t_min)};
        EXPECT_NEAR(leaf_resistance(leaf, Real(30.0)), Real(c.expected), rtol * Real(c.expected))
            << "leaf at " << c.t_leaf << " K, light " << c.par << " W/m^2";
        // The canopy: stomata and boundary layer in series, over the leaf area.
        EXPECT_NEAR(canopy_resistance(leaf, Real(2.5), Real(1.0e6)),
                    Real((c.expected + 30.0) / 2.5), rtol * Real(c.expected));
        EXPECT_EQ(canopy_resistance(leaf, Real(0.0), Real(1.0e6)), Real(1.0e6));
    }
    // A non-finite input does not transpire.
    Leaf bad{Real(100.0), std::numeric_limits<Real>::quiet_NaN(), Real(300.0), Real(1.0e5),
             Real(0.5), Real(20.0), Real(9.0), Real(273.0)};
    EXPECT_EQ(canopy_resistance(bad, Real(2.0), Real(1.0e6)), Real(1.0e6));
    // The light of the Jarvis form, and not more than falls on a thin canopy.
    EXPECT_NEAR(leaf_light(Real(800.0), Real(2.0)), Real(220.0), Real(1.0e-3));
    EXPECT_NEAR(leaf_light(Real(800.0), Real(0.5)), Real(440.0), Real(1.0e-3));
    // Relative humidity as the ratio of vapor pressures, e = q p / (R_d/R_v + q).
    EXPECT_NEAR(leaf_relative_humidity(Real(0.010), Real(0.030), Real(0.622)),
                Real((0.010 / 0.632) / (0.030 / 0.652)), Real(1.0e-6));
}

TEST(SEBSoilMoisture, SoilResistanceFollowsSakaguchiZeng)
{
    // Silty clay loam at 0.25 m^3/m^3 in a 0.1 m top layer, by Noah-MP's formula.
    const NoahMPSoilParams* soil = noahmp_soil_params(8);
    const Real theta = Real(0.25);
    const Real r = seb_soil_evaporation_resistance(theta, soil->smc_max, soil->smc_wilt, soil->bb,
                                                   Real(0.1), noahmp_soil_resistance_exponent);
    const double d_dry = 0.1 * (std::exp(std::pow(1.0 - 0.25 / 0.464, 5.0)) - 1.0) / (2.71828 - 1.0);
    const double diff = 2.2e-5 * 0.464 * 0.464 * std::pow(1.0 - 0.120 / 0.464, 2.0 + 3.0 / 8.72);
    EXPECT_NEAR(r, Real(d_dry / diff), Real(1.0e-6) * r);
    // A drier top layer resists more; a saturated one not at all.
    EXPECT_GT(seb_soil_evaporation_resistance(Real(0.15), soil->smc_max, soil->smc_wilt, soil->bb,
                                              Real(0.1), noahmp_soil_resistance_exponent), r);
    EXPECT_EQ(seb_soil_evaporation_resistance(soil->smc_max, soil->smc_max, soil->smc_wilt, soil->bb,
                                              Real(0.1), noahmp_soil_resistance_exponent), Real(0.0));
    EXPECT_EQ(seb_soil_evaporation_resistance(Real(0.005), soil->smc_max, soil->smc_wilt, soil->bb,
                                              Real(0.1), noahmp_soil_resistance_exponent), Real(1.0e6));
}

TEST(SEBSoilMoisture, TwoSourceSurfaceMixingRatioAndVaporDeficit)
{
    using namespace erf_surface_moisture;
    const Real q_sat = Real(0.020);
    const Real q_air = Real(0.008);
    // No surface resistance and moist pores: the saturated surface.
    EXPECT_NEAR(two_source_surface_mixing_ratio(Real(50.0), Real(0.0), Real(0.0), Real(0.7),
                                                q_sat, Real(1.0), q_air), q_sat, tol);
    // A canopy resistance four times the aerodynamic one gives 1/5 of the potential flux.
    EXPECT_NEAR(two_source_surface_mixing_ratio(Real(50.0), Real(200.0), Real(1.0e6), Real(1.0),
                                                q_sat, Real(1.0), q_air),
                q_air + Real(0.2) * (q_sat - q_air), Real(1.0e-6));
    // With moist pores (RH = 1) it is beta q_sat + (1 - beta) q_air, beta weighted by f_veg.
    const Real beta = Real(0.8) * Real(0.2) + Real(0.2) * Real(0.1);
    EXPECT_NEAR(two_source_surface_mixing_ratio(Real(50.0), Real(200.0), Real(450.0), Real(0.8),
                                                q_sat, Real(1.0), q_air),
                surface_mixing_ratio(beta, q_sat, q_air), tol);
    // The bare part evaporates from RH q_sat: with RH q_sat below the air's, the surface
    // mixing ratio falls below q_air (the soil takes up vapor), as in Noah-MP.
    EXPECT_LT(two_source_surface_mixing_ratio(Real(50.0), Real(1.0e6), Real(450.0), Real(0.0),
                                              q_sat, Real(0.2), q_air), q_air);
    EXPECT_NEAR(two_source_surface_mixing_ratio(Real(50.0), Real(1.0e6), Real(450.0), Real(0.0),
                                                q_sat, Real(0.2), q_air),
                q_air + Real(0.1) * (Real(0.2) * q_sat - q_air), tol);
    // The vapor-deficit factor: 1 with no deficit, smaller with one, floored at 0.01.
    EXPECT_EQ(vapor_deficit_factor(Real(36.35), Real(0.010), Real(0.012)), Real(1.0));
    EXPECT_NEAR(vapor_deficit_factor(Real(36.35), Real(0.020), Real(0.010)),
                Real(1.0) / (Real(1.0) + Real(0.3635)), tol);
    EXPECT_EQ(vapor_deficit_factor(Real(1.0e6), Real(0.020), Real(0.010)), Real(0.01));
    // The canopy resistance divides by that factor and is capped after the divide, so a
    // resistance below the cap cannot exceed it once the factor is applied.
    EXPECT_NEAR(canopy_resistance(Real(200.0), Real(36.35), Real(0.020), Real(0.010)),
                Real(200.0) * (Real(1.0) + Real(0.3635)), tol * Real(1000.0));
    EXPECT_EQ(canopy_resistance(Real(2.0e4), Real(1.0e6), Real(0.020), Real(0.010)),
              no_flux_resistance);
}

TEST(SEBSoilMoisture, LeafAreaIndexInterpolatesTheMonthsAsNoahMP)
{
    const NoahMPVegetationParams* grass = noahmp_vegetation_params(10);
    // Day 218 of 366 (6 August of a leap year, counted from 0): month index 7.148, between
    // July (3.5) and August (1.5).
    const Real month = Real(12.0) * Real(218.0) / Real(366.0);
    const Real w_jul = Real(7.5) - month;
    EXPECT_NEAR(noahmp_leaf_area_index(*grass, Real(218.0), Real(366.0), false),
                w_jul * grass->lai[6] + (Real(1.0) - w_jul) * grass->lai[7], tol * Real(10.0));
    // Mid-month gives that month's value; early January wraps from December.
    EXPECT_NEAR(noahmp_leaf_area_index(*grass, Real(365.0) / Real(24.0), Real(365.0), false),
                grass->lai[0], tol * Real(10.0));
    const Real jan1 = noahmp_leaf_area_index(*grass, Real(1.0), Real(365.0), false);
    EXPECT_GT(jan1, std::min(grass->lai[11], grass->lai[0]) - tol);
    EXPECT_LT(jan1, std::max(grass->lai[11], grass->lai[0]) + tol);
}

TEST(SEBSoilMoisture, ForceRestoreHeatCapacityFromNoahMPSoil)
{
    // Silty clay loam at 0.25 m^3/m^3, by Noah-MP's formulas, worked by hand.
    const NoahMPSoilParams* soil = noahmp_soil_params(8);
    const Real c = seb_soil_heat_capacity(Real(0.25), soil->smc_max, noahmp_soil_heat_capacity);
    EXPECT_NEAR(c, Real(0.25 * 4.188e6 + (1.0 - 0.464) * 2.0e6 + (0.464 - 0.25) * 1004.64),
                Real(1.0e-6) * c);
    const double lambda_solid = std::pow(7.7, 0.1) * std::pow(2.0, 0.9);
    const double lambda_sat = std::pow(lambda_solid, 1.0 - 0.464) * std::pow(0.57, 0.464);
    const double gamma = (1.0 - 0.464) * 2700.0;
    const double lambda_dry = (0.135 * gamma + 64.7) / (2700.0 - 0.947 * gamma);
    const double kersten = std::log10(0.25 / 0.464) + 1.0;
    const Real lambda = seb_soil_thermal_conductivity(Real(0.25), soil->smc_max, soil->quartz);
    EXPECT_NEAR(lambda, Real(kersten * (lambda_sat - lambda_dry) + lambda_dry), Real(1.0e-5) * lambda);
    // The force-restore capacity: sqrt(lambda c tau / pi) / 2, about 1.2e5 J/m^2/K here.
    const Real c_s = seb_force_restore_heat_capacity(lambda, c, Real(86400.0));
    EXPECT_NEAR(c_s, Real(0.5 * std::sqrt(double(lambda) * double(c) * 86400.0 / 3.141592653589793)),
                Real(1.0e-5) * c_s);
    EXPECT_GT(c_s, Real(1.0e5));
    EXPECT_LT(c_s, Real(1.3e5));
    // A wetter soil holds more heat and conducts better.
    EXPECT_GT(seb_force_restore_heat_capacity(
                  seb_soil_thermal_conductivity(Real(0.4), soil->smc_max, soil->quartz),
                  seb_soil_heat_capacity(Real(0.4), soil->smc_max, noahmp_soil_heat_capacity),
                  Real(86400.0)), c_s);
}

TEST(SEBSoilMoisture, SurfaceHeatCapacityFromSoilWaterIsNoilhanPlantonEq9)
{
    // erf.radiation.seb_heat_capacity_from_soil_water: 1 / C_G of Noilhan and Planton
    // (1989), Eq. (9), C_G = 2 sqrt(pi / (lambda c tau)), with Noah-MP's unfrozen heat
    // capacity and conductivity (SoilThermalPropertyMod) and the soil rows of
    // NoahmpTable.TBL, over one day. The values were computed by a separate Python script
    // that reads NoahmpTable.TBL itself, not from the functions tested here.
    const Real tau = Real(86400.0);
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-12) : Real(2.0e-5);
    const auto c_s = [tau] (int cat, Real theta) {
        const NoahMPSoilParams* s = noahmp_soil_params(cat);
        return seb_soil_surface_heat_capacity(theta, s->smc_max, s->quartz,
                                              noahmp_soil_heat_capacity, tau);
    };
    struct Case { int cat; Real theta; double expected; };
    const Case cases[] = {
        {6,  Real(0.30), 147873.70801074686},  // loam
        {1,  Real(0.10), 136396.3709675852},   // sand
        {12, Real(0.40), 153571.36336293488},  // clay
        {6,  Real(0.05), 51425.968751710934},  // loam below a saturation of 0.1: Kersten 0
        {6,  Real(0.0),  40514.83595640923},   // dry loam
    };
    for (const Case& k : cases) {
        EXPECT_NEAR(c_s(k.cat, k.theta), Real(k.expected), rel * Real(k.expected))
            << "category " << k.cat << " at " << k.theta;
    }
    // The water content is held in [0, porosity]: below 0 the dry soil, above the
    // porosity the saturated soil (loam, MAXSMC 0.439).
    EXPECT_EQ(c_s(6, Real(-0.1)), c_s(6, Real(0.0)));
    EXPECT_EQ(c_s(6, Real(0.5)), c_s(6, Real(0.439)));
    EXPECT_NEAR(c_s(6, Real(0.5)), Real(178188.20687981186), rel * Real(178188.20687981186));
    // The same as the heat capacity the start-up derives from one water content
    // (RadChoice::init_params with seb_soil_type), at that water content.
    const NoahMPSoilParams* loam = noahmp_soil_params(6);
    EXPECT_EQ(c_s(6, Real(0.3)),
              seb_force_restore_heat_capacity(
                  seb_soil_thermal_conductivity(Real(0.3), loam->smc_max, loam->quartz),
                  seb_soil_heat_capacity(Real(0.3), loam->smc_max, noahmp_soil_heat_capacity), tau));
    // A wetter soil holds more heat and conducts better, in every usable category.
    for (int cat = 1; cat <= noahmp_num_soil_categories; ++cat) {
        if (cat == 14) { continue; }  // water
        const Real sat = noahmp_soil_params(cat)->smc_max;
        Real prev = c_s(cat, Real(0.0));
        for (int n = 1; n <= 10; ++n) {
            const Real next = c_s(cat, sat * Real(n) / Real(10));
            EXPECT_GT(next, prev) << "category " << cat << " at " << n << "/10 of the porosity";
            prev = next;
        }
    }
}

TEST(SEBSoilMoisture, AerodynamicResistanceIsTheSurfaceLayersLimitedCmPsih)
{
    using erf_skin_moisture::transfer_at;
    const similarity_funs sfuns{};
    const Real wind = Real(5.0);
    const Real c = std::log(Real(100.0));
    const Real rtol = Real(1.0e-5);
    // Neutral: u* = kappa U / ln(z/z0) and r_a = ln(z/z0) / (kappa u*).
    const auto neutral = transfer_at(sfuns, c, wind, Real(0.0));
    EXPECT_NEAR(neutral.u_star, KAPPA * wind / c, rtol * neutral.u_star);
    EXPECT_NEAR(neutral.r_a, c * c / (KAPPA * KAPPA * wind), rtol * neutral.r_a);

    // Unstable air (z/L = -5): Jimenez's functions, the kernel's, not Businger-Dyer's.
    const auto unstable = transfer_at(sfuns, c, wind, Real(-5.0));
    const Real u_jimenez = KAPPA * wind / (c - sfuns.calc_psi_m2(Real(-5.0)));
    const Real r_jimenez = (c - sfuns.calc_psi_h2(Real(-5.0))) / (KAPPA * u_jimenez);
    const Real r_businger = (c - sfuns.calc_psi_h(Real(-5.0))) / (KAPPA * u_jimenez);
    EXPECT_NEAR(unstable.u_star, u_jimenez, rtol * u_jimenez);
    EXPECT_NEAR(unstable.r_a, r_jimenez, rtol * r_jimenez);
    EXPECT_GT(std::abs(r_jimenez - r_businger), Real(0.05) * r_jimenez);

    // z = 2 z0: the brackets stop at the kernel's floor, 1/2, not at 1.
    const auto rough = transfer_at(sfuns, std::log(Real(2.0)), wind, Real(-50.0));
    EXPECT_NEAR(rough.u_star, KAPPA * wind / Real(0.5), rtol * rough.u_star);
    EXPECT_NEAR(rough.r_a, Real(0.5) / (KAPPA * rough.u_star), rtol * rough.r_a);
}

// Motivation: where the search for z/L ends away from a root, the surface layer takes a
// mixture of the two solutions beside it (surface_at), or keeps the kernel's own surface
// mixing ratio. On a column with snow (erf.radiation.seb_snow_direct_sublimation) the snow's
// share must then be formed again from the mixing ratio actually handed back: the share times
// that flux plus the remainder is the snow's flux at the resistance of that z/L.
TEST(SEBSoilMoisture, SnowShareOfAMixedSolutionGivesTheSnowsFluxBack)
{
    using namespace erf_skin_moisture;
    using namespace erf_surface_moisture;
    const similarity_funs sfuns{};
    Sources src{};
    src.q_sat = Real(0.004);
    src.q_air = Real(0.002);
    src.q_surf_before = src.q_air;
    src.f_veg = Real(0.3);
    src.r_soil = Real(100.0);
    src.rh_ground = Real(0.8);
    src.r_c_without_vpd = Real(200.0);
    src.snow_fraction = Real(0.6);
    src.set_canopy_resistance();
    Air air{};
    air.z_ref = Real(10.0);
    air.z0 = Real(0.1);
    air.wind = Real(5.0);
    air.theta = Real(280.0);
    air.q_air = src.q_air;
    air.theta_v = air.theta * (Real(1.0) + epsv * air.q_air);
    air.theta_surf = Real(277.0);   // stable
    air.pblh = Real(1000.0);
    const Real c = std::log(air.z_ref / air.z0);
    const Residual resid{sfuns, src, air, c, air.wind};

    // The root of the kernel's equation, by bisection.
    Real lo = Real(0.0), hi = Real(5.0);
    ASSERT_NE(resid(lo) > Real(0.0), resid(hi) > Real(0.0));
    for (int n = 0; n < 60; ++n) {
        const Real mid = Real(0.5) * (lo + hi);
        ((resid(mid) > Real(0.0)) == (resid(lo) > Real(0.0)) ? lo : hi) = mid;
    }
    const Real root = Real(0.5) * (lo + hi);
    ASSERT_GT(root, Real(0.01));
    ASSERT_LT(root, Real(4.0));

    const auto expect_snow_flux = [&] (const erf_canopy_air::Surface& s, const Real zeta,
                                       const char* what) {
        const Real r_a = transfer_at(sfuns, c, air.wind, zeta).r_a;
        const Real snow = snow_flux(r_a, src.snow_fraction, src.q_sat, src.q_air);
        const Real e_all = (s.q_surf - src.q_air) / r_a;
        ASSERT_GT(snow, Real(1.0e-7)) << what;
        EXPECT_NEAR(s.snow_share * e_all + s.snow_remainder, snow, Real(1.0e-5) * snow) << what;
    };

    // At the root, as the search leaves it.
    Point p = resid.at(root);
    ASSERT_LT(std::abs(p.resid), Real(1.0e-3));
    expect_snow_flux(surface_at(resid, p, zeta_tolerance(root)), root, "at the root");

    // The same point reported as a jump: the two solutions beside it straddle the root, so
    // the mixture is taken, with the mixing ratio the kernel keeps this z/L with.
    p.resid = Real(1.0);
    const erf_canopy_air::Surface mixed = surface_at(resid, p, zeta_tolerance(root));
    // (to the two solutions' distance in single precision, where the root is known to 1e-4)
    EXPECT_NEAR(mixed.q_surf, resid.q_surf_of_kernel(root), Real(1.0e-4) * mixed.q_surf);
    expect_snow_flux(mixed, root, "the mixture");
    EXPECT_GT(mixed.snow_share, Real(0.1));

    // Away from the root no jump lies between the two: the kernel's own mixing ratio, held
    // between the air's and the saturation value, differs from the sources', and the share is
    // that of the flux it gives (the remainder carries the snow's flux where that flux is near 0).
    const Real away = root + Real(0.5);
    const Point q = resid.at(away);
    ASSERT_GT(std::abs(q.resid), Real(1.0e-3) * std::max(Real(1.0), away));
    const erf_canopy_air::Surface kept = surface_at(resid, q, zeta_tolerance(away));
    ASSERT_GT(std::abs(kept.q_surf - q.surface.q_surf), Real(1.0e-6));
    expect_snow_flux(kept, away, "no jump");
}

TEST(SEBSoilMoisture, DayOfYearCountsFromZeroAsNoahMP)
{
    Real day = Real(-1.0);
    Real days = Real(0.0);
    // PhenologyMainMod: 0 <= day < days in the year, 0 at 00:00 on 1 January.
    ASSERT_TRUE(noahmp_day_of_year("2024-01-01 00:00:00", day, days));
    EXPECT_EQ(day, Real(0.0));
    EXPECT_EQ(days, Real(366.0));
    ASSERT_TRUE(noahmp_day_of_year("2024-03-01", day, days));
    EXPECT_EQ(day, Real(60.0));
    ASSERT_TRUE(noahmp_day_of_year("2023-12-31 12:00:00", day, days));
    EXPECT_NEAR(day, Real(364.5), tol * Real(1000.0));
    EXPECT_EQ(days, Real(365.0));
    // The start of the comparison case: 2024-08-05 15:00 UTC.
    ASSERT_TRUE(noahmp_day_of_year("2024-08-05 15:00:00", day, days));
    EXPECT_NEAR(day, Real(217.625), tol * Real(1000.0));
    // Grassland LAI there: month index 12 * 217.625 / 366, between July and August.
    const NoahMPVegetationParams* grass = noahmp_vegetation_params(10);
    const Real w_jul = Real(7.5) - Real(12.0) * Real(217.625) / Real(366.0);
    EXPECT_NEAR(noahmp_leaf_area_index(*grass, day, days, false),
                w_jul * grass->lai[6] + (Real(1.0) - w_jul) * grass->lai[7], tol * Real(1000.0));
    // Dates that are not dates.
    EXPECT_FALSE(noahmp_day_of_year("2023-02-29", day, days));
    EXPECT_FALSE(noahmp_day_of_year("2024-13-01", day, days));
    EXPECT_FALSE(noahmp_day_of_year("2024-04-31 00:00:00", day, days));
    EXPECT_FALSE(noahmp_day_of_year("2024-08-05 24:00:00", day, days));
    EXPECT_FALSE(noahmp_day_of_year("August 5", day, days));
}

TEST(SEBSoilMoisture, UnvegetatedCategoriesHaveNoRoughness)
{
    // Snow and ice, barren and water: Z0MVT = 0 and no leaf area all year. With urban (13)
    // and barren tundra (20), which have no leaf area but Z0MVT > 0, they are the categories
    // on which erf.radiation.seb_vegetation_type stops at start-up.
    for (int category : {15, 16, 17}) {
        const NoahMPVegetationParams* veg = noahmp_vegetation_params(category);
        ASSERT_NE(veg, nullptr);
        EXPECT_EQ(veg->z0, Real(0.0)) << "category " << category;
        for (int m = 0; m < 12; ++m) { EXPECT_EQ(veg->lai[m], Real(0.0)) << "category " << category; }
    }
    // Every other category has a positive roughness.
    for (int category = 1; category <= 20; ++category) {
        if (category >= 15 && category <= 17) { continue; }
        EXPECT_GT(noahmp_vegetation_params(category)->z0, Real(0.0)) << "category " << category;
    }
}

TEST(SEBSoilMoisture, CategoriesWithoutLeafAreaHaveNoVegetation)
{
    // NoahmpTable.TBL, MODIS: LAI_JAN ... LAI_DEC and SAI_JAN ... SAI_DEC are 0 in every
    // month for urban (13), snow and ice (15), barren (16), water (17) and barren tundra
    // (20), and Noah-MP treats a surface without leaf or stem area as bare ground.
    for (int category = 1; category <= 20; ++category) {
        const bool bare = (category == 13 || category == 15 || category == 16 ||
                           category == 17 || category == 20);
        EXPECT_EQ(noahmp_has_vegetation(*noahmp_vegetation_params(category)), !bare)
            << "category " << category;
    }
    // Deciduous categories with LAI 0 in winter still have vegetation.
    EXPECT_EQ(noahmp_vegetation_params(3)->lai[0], Real(0.0));
    EXPECT_TRUE(noahmp_has_vegetation(*noahmp_vegetation_params(3)));
}

TEST(SEBSoilMoisture, BareSoilAtTheWiltingPointDoesNotEvaporate)
{
    using namespace erf_surface_moisture;
    // Noah-MP's pore-air humidity exp(psi g / (R_v T)), psi = -psi_sat (theta/theta_sat)^-b.
    const NoahMPSoilParams* soil = noahmp_soil_params(8);
    const Real t = Real(325.0);
    const double psi = -double(soil->psi_sat) *
                       std::pow(double(soil->smc_wilt) / double(soil->smc_max), -double(soil->bb));
    const Real rh_wilt = seb_soil_surface_relative_humidity(soil->smc_wilt, soil->smc_max,
                                                            soil->psi_sat, soil->bb, t);
    EXPECT_NEAR(rh_wilt, Real(std::exp(psi * 9.80616 / (461.269 * 325.0))), Real(1.0e-4) * rh_wilt);
    EXPECT_GT(rh_wilt, Real(0.003));   // about 0.005 for silty clay loam at 325 K
    EXPECT_LT(rh_wilt, Real(0.007));
    // Moist soil: the pores are nearly saturated.
    EXPECT_GT(seb_soil_surface_relative_humidity(Real(0.25), soil->smc_max, soil->psi_sat,
                                                 soil->bb, t), Real(0.98));
    // Invalid inputs give no reduction.
    EXPECT_EQ(seb_soil_surface_relative_humidity(Real(0.25), soil->smc_max, soil->psi_sat,
                                                 soil->bb, Real(0.0)), Real(1.0));
    // At the wilting point on a hot afternoon (q_sat(325 K) about 0.1 kg/kg, air 8 g/kg),
    // bare soil does not evaporate: q_surf <= q_air, so LE <= 0, as Noah-MP gives.
    const Real r_soil = seb_soil_evaporation_resistance(soil->smc_wilt, soil->smc_max, soil->smc_wilt,
                                                        soil->bb, Real(0.1),
                                                        noahmp_soil_resistance_exponent);
    EXPECT_LE(two_source_surface_mixing_ratio(Real(40.0), Real(1.0e6), r_soil, Real(0.0),
                                              Real(0.1), rh_wilt, Real(0.008)), Real(0.008));
}

TEST(SEBSoilMoisture, SurfaceMoistureC1IsNoilhanPlantonEq19)
{
    // erf.radiation.seb_moisture_c1_from_soil: C1 = C1sat (d_s / 0.1 m) (w_sat / w)^(b/2 + 1)
    // (Noilhan and Planton 1989, Eq. 19, C1sat of their Table 2), w held in [w_wilt, w_sat],
    // with BB, MAXSMC and WLTSMC of NoahmpTable.TBL. The values were computed by a separate
    // Python script that reads NoahmpTable.TBL itself, not from the functions tested here.
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-12) : Real(2.0e-5);
    const auto c1 = [] (int cat, Real q, Real d_s) {
        const NoahMPSoilParams* s = noahmp_soil_params(cat);
        return seb_surface_moisture_c1(q, s->smc_max, s->smc_wilt, s->bb, seb_np89_c1_sat(cat), d_s);
    };
    struct Case { int cat; Real q; Real d_s; double expected; };
    const Case cases[] = {
        {6,  Real(0.30), Real(0.1),  0.7592813014018422},   // loam
        {1,  Real(0.10), Real(0.1),  1.5263078209001002},   // sand
        {12, Real(0.40), Real(0.1),  0.9907984520078659},   // clay
        {6,  Real(0.30), Real(0.05), 0.3796406507009211},   // loam, half the layer depth
        {6,  Real(0.02), Real(0.1),  183.70479268440172},   // loam below the wilting point: held there
        {6,  Real(0.60), Real(0.1),  0.191},                // loam above saturation: C1sat
        {8,  Real(0.25), Real(0.1),  10.593480190327412},   // silty clay loam
    };
    for (const Case& k : cases) {
        EXPECT_NEAR(c1(k.cat, k.q, k.d_s), Real(k.expected), rel * Real(k.expected))
            << "category " << k.cat << " at " << k.q << ", d_s " << k.d_s;
    }
    // Table 2's eleven textures, and none for the Noah-MP categories it does not have.
    const int with[] = {1, 2, 3, 4, 6, 7, 8, 9, 10, 11, 12};
    for (const int cat : with) { EXPECT_GT(seb_np89_c1_sat(cat), Real(0.0)) << cat; }
    const int without[] = {-1, 0, 5, 13, 14, 15, 16, 17, 18, 19, 20};
    for (const int cat : without) { EXPECT_EQ(seb_np89_c1_sat(cat), Real(0.0)) << cat; }
    EXPECT_EQ(seb_np89_c1_sat(4), Real(0.153));
    EXPECT_EQ(seb_np89_c1_sat(10), Real(0.421));
    // C1 = 1, the balance without the option, for a soil without C1sat or invalid inputs.
    EXPECT_EQ(seb_surface_moisture_c1(Real(0.2), Real(0.45), Real(0.05), Real(5.0), Real(0.0), Real(0.1)), Real(1.0));
    EXPECT_EQ(seb_surface_moisture_c1(Real(0.2), Real(0.45), Real(0.0), Real(5.0), Real(0.2), Real(0.1)), Real(1.0));
    EXPECT_EQ(seb_surface_moisture_c1(Real(0.2), Real(0.05), Real(0.05), Real(5.0), Real(0.2), Real(0.1)), Real(1.0));
    EXPECT_EQ(seb_surface_moisture_c1(Real(0.2), Real(0.45), Real(0.05), Real(5.0), Real(0.2), Real(0.0)), Real(1.0));
    EXPECT_EQ(seb_surface_moisture_c1(std::numeric_limits<Real>::quiet_NaN(), Real(0.45), Real(0.05),
                                      Real(5.0), Real(0.2), Real(0.1)), Real(1.0));
    // C1 rises as the soil dries, and C1 / d_s does not depend on d_s.
    for (const int cat : with) {
        const NoahMPSoilParams* s = noahmp_soil_params(cat);
        Real prev = Real(0.0);
        for (int n = 0; n <= 20; ++n) {
            const Real q = s->smc_max - (s->smc_max - s->smc_wilt) * Real(n) / Real(20);
            const Real v = c1(cat, q, Real(0.1));
            EXPECT_GE(v, prev) << "category " << cat << " at " << q;
            prev = v;
            EXPECT_NEAR(c1(cat, q, Real(0.02)) / Real(0.02), v / Real(0.1), rel * v / Real(0.1));
        }
    }
}

TEST(SEBSoilMoisture, C1TermIntegratesEq19OverTheStep)
{
    // erf.radiation.seb_moisture_c1_from_soil: dq/dt = C1(q) F / (rho_w d_s) integrated over a
    // step, for loam (category 6) and d_s = 0.1 m, against a separate RK4 integration of
    // dq/ds = C1(q) over s in [0, x] in 200000 steps (C1 of Eq. 19, held at w_wilt below it).
    const NoahMPSoilParams* loam = noahmp_soil_params(6);
    ASSERT_NE(loam, nullptr);
    const SEBMoistureC1 c = SEBMoistureC1::of_soil(loam->smc_max, loam->smc_wilt, loam->bb,
                                                   seb_np89_c1_sat(6), Real(0.1));
    ASSERT_TRUE(c.active());
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-4);
    struct Case { double q0, x, q1; };
    const Case cases[] = {
        {0.20,    0.01,   0.2261002009903262},   // rain, C1 falls as it wets
        {0.20,   -0.01,   0.1464326069212442},   // drying, C1 rises
        {0.08,   -0.02,  -3.5876258941960937},   // through the wilting point: C1(w_wilt) below
        {0.40,    0.03,   0.4077513471976524},
        {0.066,   0.0006, 0.10542446202006354},  // from the wilting point up
    };
    for (const Case& k : cases) {
        EXPECT_NEAR(c.advance(Real(k.q0), Real(k.x)), Real(k.q1), rel * std::abs(Real(k.q1)))
            << k.q0 << " " << k.x;
    }
    // C1 itself is Eq. 19 (seb_surface_moisture_c1), and a small step is C1 x.
    for (const Real q : {Real(0.03), Real(0.066), Real(0.2), Real(0.439), Real(0.47)}) {
        EXPECT_EQ(c.at(q), seb_surface_moisture_c1(q, loam->smc_max, loam->smc_wilt, loam->bb,
                                                   seb_np89_c1_sat(6), Real(0.1)));
        EXPECT_NEAR(c.q_of_phi(c.phi(q)), q, rel * q);
    }
    // dq/dx at x = 0 is C1 (a central difference).
    const Real dx = sizeof(Real) == 8 ? Real(1.0e-6) : Real(1.0e-3);
    EXPECT_NEAR((c.advance(Real(0.2), dx) - c.advance(Real(0.2), -dx)) / (Real(2.0) * dx),
                c.at(Real(0.2)), sizeof(Real) == 8 ? Real(1.0e-6) : Real(5.0e-2));
    // The update does not depend on how the water is cut into steps: ten steps are one.
    Real q = Real(0.08);
    for (int n = 0; n < 10; ++n) { q = c.advance(q, Real(0.003)); }
    EXPECT_NEAR(q, c.advance(Real(0.08), Real(0.03)), rel);
    // Default-constructed, and for a soil without a Table 2 texture, C1 = 1: q + x exactly.
    EXPECT_EQ(SEBMoistureC1{}.advance(Real(0.2), Real(0.01)), Real(0.2) + Real(0.01));
    const SEBMoistureC1 none = SEBMoistureC1::of_soil(loam->smc_max, loam->smc_wilt, loam->bb,
                                                      Real(0.0), Real(0.1));
    EXPECT_FALSE(none.active());
    EXPECT_EQ(none.at(Real(0.2)), Real(1.0));
}

TEST(SEBSoilMoisture, GroundShareIsTheBareSoilPartOfTheTwoSourceFlux)
{
    using namespace erf_surface_moisture;
    // Without a canopy all of the flux is the bare soil's.
    EXPECT_EQ(two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.0),
                                      Real(0.02), Real(0.9), Real(0.01)), Real(1.0));
    // g = 0.25 (0.9 * 0.02 - 0.01) / 250 = 8e-6, c = 0.75 (0.02 - 0.01) / 150 = 5e-5:
    // g / (g + c) = 8 / 58 = 0.13793103..., and the regularized value (a separate script)
    // 0.1379308965518621, 1e-6 below it.
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-13) : Real(1.0e-5);
    EXPECT_NEAR(two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.75),
                                        Real(0.02), Real(0.9), Real(0.01)),
                Real(0.1379308965518621), rel);
    // Net dew while the canopy transpires (g = -2.02e-5, c = 1.3e-5): the soil takes up more
    // than the net flux, s = 2.805495904131842 (g / (g + c) = 2.80556).
    EXPECT_NEAR(two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.5),
                                        Real(0.02), Real(0.3), Real(0.0161)),
                Real(2.805495904131842), rel * Real(3.0));
    // Through the cancellation (q_air = 0.017: g + c = 0) s is continuous and odd in g + c:
    // 0 there, +-1.3333 at q_air -+ 1e-8 (a separate script).
    const Real at = two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.5),
                                            Real(0.02), Real(0.6), Real(0.017));
    EXPECT_NEAR(at, Real(0.0), sizeof(Real) == 8 ? Real(1.0e-8) : Real(1.0));
    if (sizeof(Real) == 8) {
        EXPECT_NEAR(two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.5),
                                            Real(0.02), Real(0.6), Real(0.017) + Real(1.0e-8)),
                    Real(1.3333282966580677), Real(1.0e-6));
        EXPECT_NEAR(two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.5),
                                            Real(0.02), Real(0.6), Real(0.017) - Real(1.0e-8)),
                    Real(-1.3333194076035646), Real(1.0e-6));
    }
    // The soil takes up vapor (rh q_sat < q_air) while the canopy transpires: a negative share.
    EXPECT_LT(two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.5),
                                      Real(0.02), Real(0.3), Real(0.01)), Real(0.0));
    // Neither part carries a flux: 0.
    EXPECT_EQ(two_source_ground_share(Real(50.0), Real(100.0), Real(200.0), Real(0.5),
                                      Real(0.01), Real(1.0), Real(0.01)), Real(0.0));
}

TEST(SEBSoilMoisture, LeafAreaIndexWrapsBetweenDecemberAndJanuary)
{
    // In Noah-MP's MODIS table LAI_JAN = LAI_DEC for every category, so the table cannot
    // show the wrap of months 0 -> 12 and 13 -> 1. Monthly values 1 (January) ... 12
    // (December): at 00:00 on 1 January (T = 0) the weights are one half on December and
    // one half on January, 6.5; on day 5, T = 60/365 and w(Dec) = 0.5 - T; on day 364.5,
    // w(Dec) = 12.5 - 12 * 364.5 / 365; on day 200 (mid-July), between July and August.
    NoahMPVegetationParams p{};
    for (int m = 0; m < 12; ++m) { p.lai[m] = Real(m + 1); }
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-13) : Real(1.0e-6);
    const Real n = Real(365.0);
    struct Case { double day, north, south; };
    const Case cases[] = {
        {0.0,   6.5,               6.5},
        {5.0,   4.691780821917808, 6.664383561643835},
        {364.5, 6.680821917808226, 6.483561643835617},
        {200.0, 7.075342465753424, 1.0753424657534247},
    };
    for (const Case& k : cases) {
        EXPECT_NEAR(noahmp_leaf_area_index(p, Real(k.day), n, false), Real(k.north), rel * Real(k.north)) << k.day;
        EXPECT_NEAR(noahmp_leaf_area_index(p, Real(k.day), n, true), Real(k.south), rel * Real(k.south)) << k.day;
    }
}

TEST(SEBSoilMoisture, LeafAreaIndexAtAModelDate)
{
    // erf.radiation.seb_leaf_area_index_follows_date: the leaf area index of land-use category
    // 10 (grassland) at UTC epoch times, against a separate Python script that reads
    // NoahmpTable.TBL and writes Noah-MP's interpolation out itself.
    const NoahMPVegetationParams* grass = noahmp_vegetation_params(10);
    ASSERT_NE(grass, nullptr);
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-12) : Real(2.0e-5);
    struct Case { const char* when; double north; double south; };
    const Case cases[] = {
        {"2026-04-01 00:00:00", 0.6458904109589041, 0.654109589041096},
        {"2026-04-11 00:00:00", 0.6787671232876712, 0.6212328767123286},
        {"2026-04-01 06:00:00", 0.6467123287671233, 0.6532876712328766},
        {"2024-02-29 12:00:00", 0.5450819672131147, 1.1393442622950822},
        {"2026-12-31 23:00:00", 0.4,                3.2493150684931495},
    };
    const std::string fmt = "%Y-%m-%d %H:%M:%S";
    for (const Case& k : cases) {
        const double epoch = static_cast<double>(getEpochTime(k.when, fmt));
        Real lai = Real(-1.0);
        std::string date;
        ASSERT_TRUE(noahmp_leaf_area_index_at(*grass, epoch, false, lai, date));
        EXPECT_EQ(date, std::string(k.when));
        EXPECT_NEAR(lai, Real(k.north), rel * Real(k.north)) << k.when;
        ASSERT_TRUE(noahmp_leaf_area_index_at(*grass, epoch, true, lai, date));
        EXPECT_NEAR(lai, Real(k.south), rel * Real(k.south)) << k.when << " (south)";
        // The value the start-up takes from start_datetime, bit for bit.
        Real day = 0, days = 0;
        ASSERT_TRUE(noahmp_day_of_year(k.when, day, days));
        ASSERT_TRUE(noahmp_leaf_area_index_at(*grass, epoch, false, lai, date));
        EXPECT_EQ(lai, noahmp_leaf_area_index(*grass, day, days, false));
    }
}

TEST(SEBSoilMoisture, StemAreaIndexAtAModelDate)
{
    // The stem area index of erf.radiation.seb_soil_under_canopy, interpolated as the leaf
    // area index is. Grassland, SAI_JUL = 0.8 and SAI_AUG = 1.3 of NoahmpTable.TBL: 5 August
    // 2024 15:00 is day 217.625 of 366, month 7.1352, so a weight of 0.3648 on July.
    const NoahMPVegetationParams* grass = noahmp_vegetation_params(10);
    ASSERT_NE(grass, nullptr);
    const std::string when = "2024-08-05 15:00:00";
    const double epoch = static_cast<double>(getEpochTime(when, "%Y-%m-%d %H:%M:%S"));
    Real sai = Real(-1.0);
    std::string date;
    ASSERT_TRUE(noahmp_stem_area_index_at(*grass, epoch, false, sai, date));
    EXPECT_EQ(date, when);
    const double month = 12.0 * 217.625 / 366.0;
    const double july = 7.5 - month;
    const Real rel = sizeof(Real) == 8 ? Real(1.0e-12) : Real(2.0e-5);
    EXPECT_NEAR(sai, Real(july * 0.8 + (1.0 - july) * 1.3), rel);
    EXPECT_NEAR(sai, Real(1.1176), Real(1.0e-4));
}
