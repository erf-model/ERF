// Unit tests for the coarse/fine z-faces of a box of a refined level (ERF_CoarseFineZFaces.H),
// where (rho w) takes the coarse level's rate of change: only the parts of the box's bottom and
// top faces with no cell of the level on their other side, never a face the box shares with
// another box of the level, and never the bottom or top of the domain (erf-model/ERF#5653).

#include <ERF_CoarseFineZFaces.H>

#include <gtest/gtest.h>

#include <vector>

using amrex::Box;
using amrex::BoxArray;
using amrex::BoxList;
using amrex::IntVect;

namespace {

// The level's domain: 32 x 8 x 32 cells
const Box domain(IntVect(0,0,0), IntVect(31,7,31));

Box cells (int ilo, int ihi, int klo, int khi)
{
    return Box(IntVect(ilo,0,klo), IntVect(ihi,7,khi));
}

// The z-faces k over cells i in [ilo, ihi], all j, as a box nodal in z
Box zfaces (int ilo, int ihi, int k)
{
    return Box(IntVect(ilo,0,k), IntVect(ihi,7,k), amrex::IndexType(IntVect(0,0,1)));
}

BoxArray level (const std::vector<Box>& boxes)
{
    BoxList bl;
    for (const auto& b : boxes) { bl.push_back(b); }
    return BoxArray(std::move(bl));
}

// The faces returned must be exactly the expected ones: the same faces, each once
void expect_faces (const BoxList& got, const std::vector<Box>& expected)
{
    long n_got = 0;
    for (const auto& f : got) {
        EXPECT_EQ(f.ixType(), amrex::IndexType(IntVect(0,0,1))) << f;
        EXPECT_EQ(f.length(2), 1) << f;
        n_got += f.numPts();
    }
    long n_expected = 0;
    for (const auto& e : expected) {
        n_expected += e.numPts();
        if (e.isEmpty()) { continue; }
        long covered = 0;
        for (const auto& f : got) { covered += (f & e).numPts(); }
        EXPECT_EQ(covered, e.numPts()) << "expected faces " << e;
    }
    EXPECT_EQ(n_got, n_expected);
}

} // namespace

TEST(CoarseFineZFaces, OneBoxAloft)
{
    const Box b = cells(8, 23, 8, 15);
    const BoxArray ba = level({b});
    expect_faces(CoarseFineZFacesOfBox(ba, b, domain), {zfaces(8, 23, 8), zfaces(8, 23, 16)});
}

TEST(CoarseFineZFaces, DomainBottomAndTopLeftOut)
{
    const Box ground = cells(8, 23, 0, 15);
    expect_faces(CoarseFineZFacesOfBox(level({ground}), ground, domain), {zfaces(8, 23, 16)});

    const Box top = cells(8, 23, 16, 31);
    expect_faces(CoarseFineZFacesOfBox(level({top}), top, domain), {zfaces(8, 23, 16)});

    const Box column = cells(8, 23, 0, 31);
    expect_faces(CoarseFineZFacesOfBox(level({column}), column, domain), {});
}

TEST(CoarseFineZFaces, StackedBoxesShareAnInteriorFace)
{
    // A box aloft split in z: the face between the two halves is inside the level
    const Box lower = cells(8, 23, 8, 15);
    const Box upper = cells(8, 23, 16, 23);
    const BoxArray ba = level({lower, upper});
    expect_faces(CoarseFineZFacesOfBox(ba, lower, domain), {zfaces(8, 23, 8)});
    expect_faces(CoarseFineZFacesOfBox(ba, upper, domain), {zfaces(8, 23, 24)});
}

TEST(CoarseFineZFaces, LShapedLevel)
{
    // A wide lower box with a narrower box on the right half of its top: the top of the lower
    // box is coarse/fine only where the upper box is not
    const Box lower = cells(8, 23, 8, 15);
    const Box upper = cells(16, 23, 16, 23);
    const BoxArray ba = level({lower, upper});
    expect_faces(CoarseFineZFacesOfBox(ba, lower, domain), {zfaces(8, 23, 8), zfaces(8, 15, 16)});
    expect_faces(CoarseFineZFacesOfBox(ba, upper, domain), {zfaces(16, 23, 24)});
}

TEST(CoarseFineZFaces, TopCoveredByTwoBoxes)
{
    // Two boxes side by side over all of the top of a third: none of that top is coarse/fine
    const Box lower = cells(8, 23, 8, 15);
    const Box left  = cells(8, 15, 16, 23);
    const Box right = cells(16, 23, 16, 23);
    const BoxArray ba = level({lower, left, right});
    expect_faces(CoarseFineZFacesOfBox(ba, lower, domain), {zfaces(8, 23, 8)});
    expect_faces(CoarseFineZFacesOfBox(ba, left,  domain), {zfaces(8, 15, 24)});
    expect_faces(CoarseFineZFacesOfBox(ba, right, domain), {zfaces(16, 23, 24)});
}

TEST(CoarseFineZFaces, OverhangOverANarrowBox)
{
    // A wide box over a narrow one in the middle: its bottom is coarse/fine on both sides of it
    const Box pillar = cells(12, 19, 8, 15);
    const Box slab   = cells(8, 23, 16, 23);
    const BoxArray ba = level({pillar, slab});
    expect_faces(CoarseFineZFacesOfBox(ba, slab, domain),
                 {zfaces(8, 11, 16), zfaces(20, 23, 16), zfaces(8, 23, 24)});
    expect_faces(CoarseFineZFacesOfBox(ba, pillar, domain), {zfaces(12, 19, 8)});
}

TEST(CoarseFineZFaces, TileOfABox)
{
    // A tile that spans its box in z but not in x gets the faces over its own cells only
    const Box lower = cells(8, 23, 8, 15);
    const Box upper = cells(16, 23, 16, 23);
    const BoxArray ba = level({lower, upper});
    const Box left_tile  = cells(8, 15, 8, 15);
    const Box right_tile = cells(16, 23, 8, 15);
    expect_faces(CoarseFineZFacesOfBox(ba, left_tile,  domain), {zfaces(8, 15, 8), zfaces(8, 15, 16)});
    expect_faces(CoarseFineZFacesOfBox(ba, right_tile, domain), {zfaces(16, 23, 8)});
}
