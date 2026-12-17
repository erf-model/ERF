#include <string>

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include "ERF_TerrainReconstruction.H"

// Motivation: erf.avg_grid_faces_to_nodes = true was the way to ask for what is now
// erf.terrain_reconstruction = average.  It is still read: true selects average, false
// keeps terrain_reconstruction or its default, and the two keys are an error only when
// they contradict each other.  Each case uses its own ParmParse prefix.

namespace {

struct Keys
{
    NodalTerrainReconstruction method;
    std::string error;
};

// avg < 0 leaves avg_grid_faces_to_nodes unset; an empty tr leaves terrain_reconstruction unset
Keys
read_keys (std::string const& prefix, int avg, std::string const& tr)
{
    amrex::ParmParse pp(prefix);
    if (avg >= 0)     { pp.add("avg_grid_faces_to_nodes", avg == 1); }
    if (!tr.empty())  { pp.add("terrain_reconstruction", tr); }

    NodalTerrainReconstruction method = NodalTerrainReconstruction::Lim4;
    std::string error = read_terrain_reconstruction(pp, method);
    return { method, error };
}

} // namespace

TEST(TerrainReconstructionKeys, NeitherKeyKeepsTheDefault)
{
    auto const k = read_keys("tr_keys_none", -1, "");
    EXPECT_TRUE(k.error.empty());
    EXPECT_EQ(k.method, NodalTerrainReconstruction::Lim4);
}

TEST(TerrainReconstructionKeys, NewKeyIsCaseInsensitive)
{
    auto const k = read_keys("tr_keys_new", -1, "EXACT");
    EXPECT_TRUE(k.error.empty());
    EXPECT_EQ(k.method, NodalTerrainReconstruction::Exact);
}

TEST(TerrainReconstructionKeys, OldKeyTrueSelectsAverage)
{
    auto const k = read_keys("tr_keys_true", 1, "");
    EXPECT_TRUE(k.error.empty());
    EXPECT_EQ(k.method, NodalTerrainReconstruction::Average);

    auto const both = read_keys("tr_keys_true_average", 1, "average");
    EXPECT_TRUE(both.error.empty());
    EXPECT_EQ(both.method, NodalTerrainReconstruction::Average);
}

TEST(TerrainReconstructionKeys, OldKeyFalseKeepsTheNewKeyOrTheDefault)
{
    auto const k = read_keys("tr_keys_false", 0, "");
    EXPECT_TRUE(k.error.empty());
    EXPECT_EQ(k.method, NodalTerrainReconstruction::Lim4);

    auto const both = read_keys("tr_keys_false_exact", 0, "exact");
    EXPECT_TRUE(both.error.empty());
    EXPECT_EQ(both.method, NodalTerrainReconstruction::Exact);
}

TEST(TerrainReconstructionKeys, ContradictionsAreErrors)
{
    EXPECT_FALSE(read_keys("tr_keys_true_exact", 1, "exact").error.empty());
    EXPECT_FALSE(read_keys("tr_keys_true_lim4",  1, "lim4").error.empty());
    EXPECT_FALSE(read_keys("tr_keys_false_average", 0, "average").error.empty());
}
