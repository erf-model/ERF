#include <gtest/gtest.h>

#include <algorithm>
#include <limits>
#include <string>

#include "ERF_MetgridLandUtils.H"

using amrex::Real;
using metgrid_land::monthly_interp_weights;
using metgrid_land::real_land_column;
using metgrid_land::RealLandError;
using metgrid_land::RealLandInput;
using metgrid_land::RealLandOutput;
using metgrid_land::RealLandSettings;
using metgrid_land::water_tsk_after_sst_update;
using metgrid_land::zs_noah;

namespace {

// Soil moisture and vegetation fraction: copied or set from a constant, one rounding of an
// O(1) value; 4 eps is 4.8e-7 in float and 8.9e-16 in double.
const Real kTol = std::max(Real(1.0e-10), Real(4) * std::numeric_limits<Real>::epsilon());

// Temperatures near 300 K, after a lapse-rate correction or an interpolation in depth: a few
// roundings of the result; 8 eps of 300 K is 2.9e-4 K in float and 5.3e-13 K in double, far
// below the K-sized error of a wrong layer or a missing correction.
const Real kTolT = std::max(Real(1.0e-10),
                            Real(8) * std::numeric_limits<Real>::epsilon() * Real(300.0));

// The settings of a GFS met_em file with MODIS land use: soil layers 0-10, 10-40, 40-100
// and 100-200 cm, whose midpoints are the Noah layers' centers
RealLandSettings gfs_settings ()
{
    RealLandSettings s;
    s.iswater = 17;
    s.islake = 21;
    s.isice = 15;
    s.isoilwater = 14;
    s.z_layers = {0.05, 0.25, 0.7, 1.5};
    return s;
}

// A land column at 500 m with a reasonable soil
RealLandInput land_column ()
{
    RealLandInput in;
    in.landmask = 1.0;
    in.lu_index = 10.0;
    in.sct_dom  = 3.0;
    in.skintemp = 295.0;
    in.soiltemp = 290.0;
    in.hgt      = 500.0;
    in.vegfra   = 40.0;
    in.st = {294.0, 292.0, 289.0, 286.0};
    in.sm = {0.30, 0.28, 0.25, 0.22};
    return in;
}

// A water column
RealLandInput water_column ()
{
    RealLandInput in;
    in.landmask = 0.0;
    in.lu_index = 17.0;
    in.sct_dom  = 14.0;
    in.skintemp = 288.0;
    in.soiltemp = 280.0;
    in.hgt      = 0.0;
    in.st = {288.0, 288.0, 288.0, 288.0};
    in.sm = {1.0, 1.0, 1.0, 1.0};
    return in;
}

} // namespace

// Motivation: real.exe interpolates the monthly fields in whole days between the 15th of
// each month; the date of the 2026-05-13 met_em files lies 28 days after mid-April and 2
// before mid-May.
TEST(MetgridLandUtils, MonthlyWeightsInWholeDays)
{
    int m0 = -1, m1 = -1, n0 = -1, n1 = -1;
    monthly_interp_weights("2026-05-13_00:00:00", m0, m1, n0, n1);
    EXPECT_EQ(m0, 3);
    EXPECT_EQ(m1, 4);
    EXPECT_EQ(n0, 2);
    EXPECT_EQ(n1, 28);

    // The 15th belongs to the interval ending there, and takes that month alone
    monthly_interp_weights("2026-05-15_00:00:00", m0, m1, n0, n1);
    EXPECT_EQ(m1, 4);
    EXPECT_EQ(n0, 0);
}

// Motivation: real.exe ignores the hour, so every hour of a day gets the same weights.
TEST(MetgridLandUtils, MonthlyWeightsIgnoreTheHour)
{
    int a0, a1, an0, an1, b0, b1, bn0, bn1;
    monthly_interp_weights("2026-05-13_00:00:00", a0, a1, an0, an1);
    monthly_interp_weights("2026-05-13_21:00:00", b0, b1, bn0, bn1);
    EXPECT_EQ(a0, b0);
    EXPECT_EQ(a1, b1);
    EXPECT_EQ(an0, bn0);
    EXPECT_EQ(an1, bn1);
}

// Motivation: between mid-December and mid-January real.exe takes 31 days, on either side
// of the end of the year.
TEST(MetgridLandUtils, MonthlyWeightsWrapFromDecemberToJanuary)
{
    int m0 = -1, m1 = -1, n0 = -1, n1 = -1;

    // January 1 lies 17 days after mid-December and 14 before mid-January
    monthly_interp_weights("2024-01-01_00:00:00", m0, m1, n0, n1);
    EXPECT_EQ(m0, 11);
    EXPECT_EQ(m1, 0);
    EXPECT_EQ(n0, 14);
    EXPECT_EQ(n1, 17);

    // December 31 lies 16 days after mid-December
    monthly_interp_weights("2023-12-31_12:00:00", m0, m1, n0, n1);
    EXPECT_EQ(m0, 11);
    EXPECT_EQ(m1, 0);
    EXPECT_EQ(n0, 15);
    EXPECT_EQ(n1, 16);
}

// Motivation: February 29 lengthens the interval from mid-February to mid-March.
TEST(MetgridLandUtils, MonthlyWeightsLeapYear)
{
    int m0 = -1, m1 = -1, n0 = -1, n1 = -1;
    monthly_interp_weights("2024-03-01_00:00:00", m0, m1, n0, n1);
    EXPECT_EQ(m0, 1);
    EXPECT_EQ(m1, 2);
    EXPECT_EQ(n0, 14);
    EXPECT_EQ(n1, 15);

    monthly_interp_weights("2023-03-01_00:00:00", m0, m1, n0, n1);
    EXPECT_EQ(n0, 14);
    EXPECT_EQ(n1, 14);
}

// Motivation: over land with GFS's layers the soil is copied, TMN is SOILTEMP brought from
// sea level to the terrain, and the categories and mask come from the file.
TEST(MetgridLandUtils, GFSLandColumn)
{
    const RealLandSettings s = gfs_settings();
    RealLandInput in = land_column();
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);

    EXPECT_NEAR(out.tsk, 295.0, kTolT);
    EXPECT_NEAR(out.tmn, 290.0 - 0.0065 * 500.0, kTolT);
    for (int k = 0; k < 4; ++k) {
        EXPECT_NEAR(out.tslb[k], in.st[k], kTolT);
        EXPECT_NEAR(out.smois[k], in.sm[k], kTol);
    }
    EXPECT_EQ(out.ivgtyp, 10);
    EXPECT_EQ(out.isltyp, 3);
    EXPECT_EQ(out.landmask, 1.0);
    EXPECT_EQ(out.xland, 1.0);
    EXPECT_EQ(out.xice, 0.0);
    EXPECT_NEAR(out.vegfra, 40.0, kTol);
    // Without SST in the file, SST is TSK
    EXPECT_NEAR(out.sst, out.tsk, kTolT);
}

// Motivation: the soil data's terrain (SOILHGT) differs from the model's, and real.exe
// brings TSK and every soil temperature to the model's terrain over land, unless SOILHGT
// is unrealistic.
TEST(MetgridLandUtils, SoilHeightCorrection)
{
    RealLandSettings s = gfs_settings();
    s.have_soilhgt = true;
    RealLandInput in = land_column();
    in.soilhgt = 300.0;
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    const Real d = 0.0065 * 200.0;
    EXPECT_NEAR(out.tsk, 295.0 - d, kTolT);
    EXPECT_NEAR(out.tslb[0], 294.0 - d, kTolT);
    EXPECT_NEAR(out.tslb[3], 286.0 - d, kTolT);
    // TMN is from sea level, whatever SOILHGT
    EXPECT_NEAR(out.tmn, 290.0 - 0.0065 * 500.0, kTolT);

    in = land_column();
    in.soilhgt = 12000.0;
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_NEAR(out.tsk, 295.0, kTolT);
    EXPECT_NEAR(out.tslb[0], 294.0, kTolT);
}

// Motivation: real.exe takes each layer's midpoint in whole cm (ERA5's 0-7 cm layer is at
// 3 cm) and puts TSK at the surface and TMN at 3 m, so a Noah layer above the shallowest
// midpoint is interpolated from TSK.
TEST(MetgridLandUtils, SoilProfileEnds)
{
    RealLandSettings s = gfs_settings();
    // ERA5: 0-7, 7-28, 28-100, 100-289 cm
    s.z_layers = {0.03, 0.17, 0.64, 1.94};
    RealLandInput in = land_column();
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_NEAR(out.tslb[0], (294.0 * (0.17 - 0.05) + 292.0 * (0.05 - 0.03)) / 0.14, kTolT);
    EXPECT_NEAR(out.tslb[2], (289.0 * (1.94 - 0.7) + 286.0 * (0.7 - 0.64)) / 1.30, kTolT);

    // One layer at 10-40 cm: the top Noah layer lies between TSK and it, the bottom one
    // between it and TMN, and the moisture is constant
    s.z_layers = {0.25};
    in = land_column();
    in.st = {292.0};
    in.sm = {0.28};
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    const Real tmn = 290.0 - 0.0065 * 500.0;
    EXPECT_NEAR(out.tslb[0], (295.0 * 0.20 + 292.0 * 0.05) / 0.25, kTolT);
    EXPECT_NEAR(out.tslb[3], (292.0 * (3.0 - 1.5) + tmn * (1.5 - 0.25)) / 2.75, kTolT);
    for (int k = 0; k < 4; ++k) { EXPECT_NEAR(out.smois[k], 0.28, kTol); }
}

// Motivation: over water TSK, TMN and the soil are SST where the file has a valid one.
TEST(MetgridLandUtils, WaterTakesSST)
{
    RealLandSettings s = gfs_settings();
    s.have_sst = true;
    RealLandInput in = water_column();
    in.sst = 285.0;
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_NEAR(out.tsk, 285.0, kTolT);
    EXPECT_NEAR(out.tmn, 285.0, kTolT);
    for (int k = 0; k < 4; ++k) {
        EXPECT_NEAR(out.tslb[k], 285.0, kTolT);
        EXPECT_NEAR(out.smois[k], 1.0, kTol);
    }
    EXPECT_EQ(out.landmask, 0.0);
    EXPECT_EQ(out.xland, 2.0);
    EXPECT_EQ(out.isltyp, 14);

    // An SST outside 170-400 K leaves TSK and TMN at SKINTEMP
    in = water_column();
    in.sst = 100.0;
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_NEAR(out.tsk, 288.0, kTolT);
    EXPECT_NEAR(out.tmn, 288.0, kTolT);
}

// Motivation: real.exe makes lakes water, and with TAVGSFC gives them its temperature.
TEST(MetgridLandUtils, LakesBecomeWater)
{
    RealLandSettings s = gfs_settings();
    RealLandInput in = water_column();
    in.lu_index = 21.0;
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_EQ(out.ivgtyp, 17);
    EXPECT_EQ(out.lu_index, 17);
    EXPECT_EQ(out.landmask, 0.0);
    EXPECT_NEAR(out.tsk, 288.0, kTolT);

    s.have_tavgsfc = true;
    in = water_column();
    in.lu_index = 21.0;
    in.tavgsfc = 283.0;
    in.t2 = 290.0;
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_NEAR(out.tsk, 283.0, kTolT);
    EXPECT_NEAR(out.tmn, 283.0, kTolT);
}

// Motivation: the soil category must agree with LANDMASK: soil water over land becomes
// category 8, and anything else over water soil water.
TEST(MetgridLandUtils, SoilCategoryMatchesLandmask)
{
    const RealLandSettings s = gfs_settings();
    RealLandInput in = land_column();
    in.sct_dom = 14.0;
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_EQ(out.isltyp, 8);
    EXPECT_TRUE(out.soil_cat_forced);

    in = water_column();
    in.sct_dom = 3.0;
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_EQ(out.isltyp, 14);
    EXPECT_TRUE(out.soil_cat_forced);
}

// Motivation: sea ice over water becomes land ice, with 3 m of ice from TSK down to
// 271.4 K; sea ice over land is removed.
TEST(MetgridLandUtils, SeaIceBecomesLandIce)
{
    const RealLandSettings s = gfs_settings();
    RealLandInput in = water_column();
    in.skintemp = 260.0;
    in.seaice = 0.8;
    in.vegfra = 10.0;
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_TRUE(out.became_ice);
    EXPECT_EQ(out.xice, 1.0);
    EXPECT_EQ(out.ivgtyp, 15);
    EXPECT_EQ(out.lu_index, 15);
    EXPECT_EQ(out.isltyp, 16);
    EXPECT_EQ(out.landmask, 1.0);
    EXPECT_EQ(out.xland, 1.0);
    EXPECT_EQ(out.vegfra, 0.0);
    EXPECT_NEAR(out.tmn, 271.4, kTolT);
    for (int k = 0; k < 4; ++k) {
        const Real z = 0.375 + 0.75 * k;
        EXPECT_NEAR(out.tslb[k], ((3.0 - z) * 260.0 + z * 271.4) / 3.0, kTolT);
        EXPECT_NEAR(out.smois[k], 1.0, kTol);
    }

    in = land_column();
    in.seaice = 0.8;
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_FALSE(out.became_ice);
    EXPECT_EQ(out.xice, 0.0);
    EXPECT_EQ(out.ivgtyp, 10);

    // Sea ice below 0.5 is no sea ice
    in = water_column();
    in.seaice = 0.3;
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_FALSE(out.became_ice);
    EXPECT_EQ(out.xice, 0.0);
}

// Motivation: an unreasonable TSK takes TMN, and an unreasonable TMN over land takes TSK;
// with neither (nor SST) reasonable, real.exe stops.
TEST(MetgridLandUtils, UnreasonableTskAndTmn)
{
    const RealLandSettings s = gfs_settings();
    RealLandInput in = land_column();
    in.skintemp = 0.0;
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_NEAR(out.tsk, 290.0 - 0.0065 * 500.0, kTolT);

    in = land_column();
    in.soiltemp = 0.0;
    out = RealLandOutput{};
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_NEAR(out.tmn, 295.0, kTolT);

    in = land_column();
    in.skintemp = 0.0;
    in.soiltemp = 0.0;
    out = RealLandOutput{};
    EXPECT_EQ(real_land_column(s, in, out), RealLandError::tsk_unreasonable);
}

// Motivation: soil moisture below 0.005 at the top of a land column sets the whole column
// to 0.005, as real.exe does.
TEST(MetgridLandUtils, SmallSoilMoisture)
{
    const RealLandSettings s = gfs_settings();
    RealLandInput in = land_column();
    in.sm = {0.001, 0.28, 0.25, 0.22};
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_TRUE(out.small_moisture);
    for (int k = 0; k < 4; ++k) { EXPECT_NEAR(out.smois[k], 0.005, kTol); }
}

// Motivation: an unreasonable top soil temperature over land makes the column from TSK and
// TMN with real.exe's formula, TMN with a minus sign included (ERF issue #5613).
TEST(MetgridLandUtils, FakeSoilTemperature)
{
    const RealLandSettings s = gfs_settings();
    RealLandInput in = land_column();
    in.st = {0.0, 292.0, 289.0, 286.0};
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_TRUE(out.fake_soil_temp);
    const Real tmn = 290.0 - 0.0065 * 500.0;
    for (int k = 0; k < 4; ++k) {
        EXPECT_NEAR(out.tslb[k], (295.0 * (3.0 - zs_noah[k]) - tmn * zs_noah[k]) / 3.0, kTolT);
    }
}

// Motivation: a land point whose land use is water is water by real.exe's mask, but its
// soil category is not soil water; with a soil temperature real.exe makes it land.  The
// check that does so leaves LU_INDEX at the water category.
TEST(MetgridLandUtils, MismatchForcedToLand)
{
    const RealLandSettings s = gfs_settings();
    RealLandInput in = land_column();
    in.lu_index = 17.0;
    RealLandOutput out;
    ASSERT_EQ(real_land_column(s, in, out), RealLandError::none);
    EXPECT_TRUE(out.forced_land);
    EXPECT_EQ(out.ivgtyp, 5);
    EXPECT_EQ(out.isltyp, 8);
    EXPECT_EQ(out.landmask, 1.0);
    EXPECT_EQ(out.xland, 1.0);
    EXPECT_EQ(out.lu_index, 17);
}

// Motivation: WRF takes an updated SST as the skin temperature of a water point only
// between 250 and 350 K, both excluded, and otherwise keeps the skin temperature it had.
TEST(MetgridLandUtils, WaterSkinTemperatureFromUpdatedSST)
{
    EXPECT_EQ(water_tsk_after_sst_update(Real(290.0), Real(285.0)), Real(285.0));
    EXPECT_EQ(water_tsk_after_sst_update(Real(290.0), Real(250.0)), Real(290.0));
    EXPECT_EQ(water_tsk_after_sst_update(Real(290.0), Real(350.0)), Real(290.0));
    EXPECT_EQ(water_tsk_after_sst_update(Real(290.0), Real(0.0)),   Real(290.0));
    EXPECT_EQ(water_tsk_after_sst_update(Real(290.0), Real(349.5)), Real(349.5));
}
