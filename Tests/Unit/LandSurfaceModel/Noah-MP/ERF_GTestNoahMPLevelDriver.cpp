#include <gtest/gtest.h>

#include "ERF_NOAHMP_LevelDriver.H"

// Which AMR levels run the Noah-MP driver on a land setup file of their own, and which
// take their land state from level 0 (noahmp_level_runs_driver).

TEST(NoahMPLevelDriver, LevelZeroAlwaysRunsTheDriver)
{
    for (const bool file : {false, true}) {
        for (const bool idealized : {false, true}) {
            for (const bool named : {false, true}) {
                EXPECT_TRUE(noahmp_level_runs_driver(0, file, idealized, named));
            }
        }
    }
}

TEST(NoahMPLevelDriver, InitFileRunsTheDriverOnAFinerLevel)
{
    // erf.nc_init_file_<lev>, the WRF/metgrid way, whatever the namelist says.
    for (const int lev : {1, 2}) {
        for (const bool idealized : {false, true}) {
            for (const bool named : {false, true}) {
                EXPECT_TRUE(noahmp_level_runs_driver(lev, true, idealized, named));
            }
        }
    }
}

TEST(NoahMPLevelDriver, IdealizedRunFollowsTheNamelist)
{
    // An idealized run has no init file: ERF_SETUP_FILE_0<lev+1> decides.
    for (const int lev : {1, 2}) {
        EXPECT_TRUE(noahmp_level_runs_driver(lev, false, true, true));
        EXPECT_FALSE(noahmp_level_runs_driver(lev, false, true, false));
    }
}

TEST(NoahMPLevelDriver, WrfRunIgnoresTheNamelistAlone)
{
    // A run from WRF or metgrid files without erf.nc_init_file_<lev> keeps taking the
    // level's land state from level 0, even if namelist.erf names a setup file: such runs
    // behave as they did before idealized runs could use one.
    for (const int lev : {1, 2}) {
        EXPECT_FALSE(noahmp_level_runs_driver(lev, false, false, true));
        EXPECT_FALSE(noahmp_level_runs_driver(lev, false, false, false));
    }
}

TEST(NoahMPLevelDriver, DelayedNestUsesItsOwnWrfClock)
{
    // A level whose file starts 2 h after level 0 must take its first 15 min
    // Noah-MP step then, not treat the global elapsed time as a 2 h land clock.
    constexpr double start = 7200.0;
    constexpr double dtbl  = 900.0;
    EXPECT_TRUE(noahmp_land_step_due(start, start, 1, dtbl));
    EXPECT_FALSE(noahmp_land_step_due(start + 1.0, start, 2, dtbl));
    EXPECT_TRUE(noahmp_land_step_due(start + dtbl, start, 2, dtbl));

    // This is the pre-fix calculation: the second driver step fires one
    // second after activation because it compares to the level-0 clock.
    EXPECT_TRUE(noahmp_land_step_due(start + 1.0, 0.0, 2, dtbl));
}

TEST(NoahMPLevelDriver, SiblingNestsMustStartTogether)
{
    EXPECT_TRUE(noahmp_same_start_time(7200.0, 7200.0));
    EXPECT_TRUE(noahmp_same_start_time(7200.0, 7200.4));
    EXPECT_FALSE(noahmp_same_start_time(7200.0, 7201.0));
    EXPECT_FALSE(noahmp_same_start_time(10800.0, 7200.0));
}

TEST(NoahMPLevelDriver, SiblingNestBoxMatchingAndOverlapDetection)
{
    const std::vector<NoahmpNestFootprint> disjoint = {
        {438, 471, 467, 500}, // d02
        {474, 441, 503, 470}, // d03
    };
    EXPECT_FALSE(noahmp_nests_overlap(disjoint));

    // Exact nest boxes and split sub-boxes inside each nest.
    EXPECT_EQ(noahmp_match_box_to_nest(disjoint, 438, 471, 467, 500), 0);
    EXPECT_EQ(noahmp_match_box_to_nest(disjoint, 438, 471, 452, 485), 0);
    EXPECT_EQ(noahmp_match_box_to_nest(disjoint, 474, 441, 503, 470), 1);
    EXPECT_EQ(noahmp_match_box_to_nest(disjoint, 480, 450, 503, 470), 1);

    // Outside all nests or spanning across both nests -> unmatched (-1).
    EXPECT_EQ(noahmp_match_box_to_nest(disjoint, 0, 0, 10, 10), -1);
    EXPECT_EQ(noahmp_match_box_to_nest(disjoint, 438, 441, 503, 500), -1);
    EXPECT_EQ(noahmp_match_box_to_nest(disjoint, 460, 471, 475, 500), -1);

    // Overlapping footprints must be rejected.
    const std::vector<NoahmpNestFootprint> overlapping = {
        {100, 100, 150, 150},
        {140, 140, 200, 200},
    };
    EXPECT_TRUE(noahmp_nests_overlap(overlapping));
    EXPECT_EQ(noahmp_match_box_to_nest(overlapping, 142, 142, 148, 148), -2);
}
