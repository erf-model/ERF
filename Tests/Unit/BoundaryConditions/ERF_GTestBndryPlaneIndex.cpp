// Contract of bndry_plane_index, which picks the cell of a boundary plane (read from a precursor's
// boundary registers) that fills each ghost cell beside the face: inside the domain the cell
// itself; along a periodic direction the periodic image, as across the seam inside the domain, so
// that the ghost cells beside an inflow face at y = -1 hold the plane at y = ny - 1, not at y = 0;
// along a non-periodic direction the nearest cell of the plane. Also plane_index, which places a
// fine ghost cell or node between two plane cells for refined levels, with the same periodic image
// and clamp: across a periodic seam it blends the cells either side of the seam. And
// plane_cell_slope, which places a fine cell inside the plane cell that holds it, for the
// reconstruction of the velocity normal to an inflow face whose mean over every plane cell is the
// plane value.

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

#include "ERF_BndryPlaneIndex.H"

TEST(BndryPlaneIndex, InsideTheDomainACellIsItself)
{
    for (int i = 0; i < 96; ++i) {
        EXPECT_EQ(bndry_plane_index(i, 0, 95, true), i);
        EXPECT_EQ(bndry_plane_index(i, 0, 95, false), i);
    }
}

TEST(BndryPlaneIndex, APeriodicDirectionTakesThePeriodicImage)
{
    // the ghost cells either side of a periodic seam, as many as a high-order stencil reaches
    EXPECT_EQ(bndry_plane_index(-1, 0, 95, true), 95);
    EXPECT_EQ(bndry_plane_index(-3, 0, 95, true), 93);
    EXPECT_EQ(bndry_plane_index(96, 0, 95, true), 0);
    EXPECT_EQ(bndry_plane_index(98, 0, 95, true), 2);
    // a domain that does not start at zero, and a ghost further out than the domain is wide
    EXPECT_EQ(bndry_plane_index(3, 4, 7, true), 7);
    EXPECT_EQ(bndry_plane_index(-6, 4, 7, true), 6);
    EXPECT_EQ(bndry_plane_index(12, 4, 7, true), 4);
}

TEST(BndryPlaneIndex, ANonPeriodicDirectionTakesTheNearestCell)
{
    EXPECT_EQ(bndry_plane_index(-1, 0, 47, false), 0);
    EXPECT_EQ(bndry_plane_index(-3, 0, 47, false), 0);
    EXPECT_EQ(bndry_plane_index(48, 0, 47, false), 47);
    EXPECT_EQ(bndry_plane_index(50, 0, 47, false), 47);
}

// plane_index places a fine index among the level-0 plane indices (a plane of 4 cells, 0..3, at
// ratio 2 below): the two neighbors to blend and the weight on the second, with the neighbors
// wrapped across a periodic seam and clamped otherwise
namespace {
void expect_plane_index (const PlaneIndex& p, int lo, int hi, double w)
{
    EXPECT_EQ(p.lo, lo);
    EXPECT_EQ(p.hi, hi);
    EXPECT_NEAR(static_cast<double>(p.w), w, 1.0e-6);
}
} // namespace

TEST(BndryPlaneIndex, AtLevelZeroAPlaneIndexIsTheCellItselfWithNoWeight)
{
    for (int j = -3; j < 7; ++j) {
        for (bool periodic : {false, true}) {
            const PlaneIndex p = plane_index(j, 1, false, 0, 3, periodic);
            EXPECT_EQ(p.lo, bndry_plane_index(j, 0, 3, periodic)) << j;
            EXPECT_EQ(p.w, 0.0) << j;
        }
    }
}

// The plane holds cell-centered values (the writer averages the face velocities to cell
// centers), so at level 0 node j lies halfway between plane cells j - 1 and j
TEST(BndryPlaneIndex, AtLevelZeroANodeAveragesTheTwoPlaneCellsItSeparates)
{
    for (int j = -3; j < 7; ++j) {
        for (bool periodic : {false, true}) {
            const PlaneIndex p = plane_index(j, 1, true, 0, 3, periodic);
            EXPECT_EQ(p.lo, bndry_plane_index(j-1, 0, 3, periodic)) << j;
            EXPECT_EQ(p.hi, bndry_plane_index(j  , 0, 3, periodic)) << j;
            EXPECT_NEAR(static_cast<double>(p.w), 0.5, 1.0e-6) << j;
        }
    }
}

// A velocity linear along the face, v = a + b y, written as the writer does (the average of
// the two faces of each cell, so plane cell j holds v at its center (j + 1/2) dy), is read
// back exactly at every node between the first and last plane cell centers (beyond them the
// plane is clamped); the old nodal reading was half a cell off, b dy / 2
TEST(BndryPlaneIndex, ALinearFaceVelocityIsRecoveredAtTheNodes)
{
    const double a = 3.0, b = 0.25, dy = 2.0;
    auto v_face = [=] (int j) { return a + b * j * dy; };
    double plane[8];
    for (int c = 0; c < 8; ++c) { plane[c] = 0.5 * (v_face(c) + v_face(c+1)); }
    for (int ratio : {1, 2, 4}) {
        for (int j = ratio/2 + (ratio == 1); j <= 8*ratio - ratio/2 - (ratio == 1); ++j) {
            const PlaneIndex p = plane_index(j, ratio, true, 0, 7, false);
            const double w = static_cast<double>(p.w);
            const double v = (1.0 - w) * plane[p.lo] + w * plane[p.hi];
            EXPECT_NEAR(v, a + b * (static_cast<double>(j) / ratio) * dy, 1.0e-12)
                << "ratio " << ratio << " node " << j;
        }
    }
}

TEST(BndryPlaneIndex, AFineCellAcrossAPeriodicSeamBlendsTheCellsEitherSideOfIt)
{
    // fine cell 0 sits a quarter of a coarse cell inside the domain: between coarse cell 3
    // (its periodic image at -1) and coarse cell 0
    expect_plane_index(plane_index(0, 2, false, 0, 3, true), 3, 0, 0.75);
    expect_plane_index(plane_index(7, 2, false, 0, 3, true), 3, 0, 0.25);
    expect_plane_index(plane_index(-1, 2, false, 0, 3, true), 3, 0, 0.25);
    // away from the seam, the same as without the periodic image
    expect_plane_index(plane_index(3, 2, false, 0, 3, true), 1, 2, 0.25);
    expect_plane_index(plane_index(3, 2, false, 0, 3, false), 1, 2, 0.25);
}

TEST(BndryPlaneIndex, AFineNodeAcrossAPeriodicSeamBlendsTheCellsEitherSideOfIt)
{
    // fine node 8 is coarse node 4, the periodic image of node 0: the face between coarse
    // cell 3 and its periodic neighbor, coarse cell 0
    expect_plane_index(plane_index(8, 2, true, 0, 3, true), 3, 0, 0.5);
    expect_plane_index(plane_index(0, 2, true, 0, 3, true), 3, 0, 0.5);
    // fine node 7 is the center of coarse cell 3; fine node -1 the center of its image
    expect_plane_index(plane_index(7, 2, true, 0, 3, true), 3, 0, 0.0);
    expect_plane_index(plane_index(-1, 2, true, 0, 3, true), 3, 0, 0.0);
}

TEST(BndryPlaneIndex, ANonPeriodicDirectionClampsBothNeighborsToThePlane)
{
    expect_plane_index(plane_index(0, 2, false, 0, 3, false), 0, 0, 0.75);
    expect_plane_index(plane_index(7, 2, false, 0, 3, false), 3, 3, 0.25);
    expect_plane_index(plane_index(8, 2, true, 0, 3, false), 3, 3, 0.5);
    expect_plane_index(plane_index(-1, 2, true, 0, 3, false), 0, 0, 0.0);
}

// plane_cell_slope: the plane cell that holds a fine cell, its two neighbors and the offset of
// the fine cell center from the plane cell center, in plane cells. The value at a fine cell is
// plane_cell_value (limited slopes), as in ERF::fill_from_bndryregs.
namespace {
void expect_plane_cell_slope (const PlaneCellSlope& s, int lo, int mid, int hi, double eta)
{
    EXPECT_EQ(s.lo, lo);
    EXPECT_EQ(s.mid, mid);
    EXPECT_EQ(s.hi, hi);
    EXPECT_NEAR(static_cast<double>(s.eta), eta, 1.0e-6);
}

// A plane of nj x nk cells, j periodic or not, k never (the vertical), stored j fastest
struct Plane {
    int nj, nk;
    bool jper;
    std::vector<amrex::Real> b;
    amrex::Real operator() (int j, int k) const { return b[j + nj * k]; }
};

// The value at fine cell (jf, kf), with the same ratio in both directions
amrex::Real reconstruct (const Plane& p, int jf, int kf, int ratio)
{
    const PlaneCellSlope sj = plane_cell_slope(jf, ratio, 0, p.nj - 1, p.jper);
    const PlaneCellSlope sk = plane_cell_slope(kf, ratio, 0, p.nk - 1, false);
    return plane_cell_value(p(sj.mid, sk.mid), p(sj.lo, sk.mid), p(sj.hi, sk.mid),
                            p(sj.mid, sk.lo), p(sj.mid, sk.hi), sj, sk, ratio, ratio);
}

// Round-off of a sum of ratio^2 values of order one, with room for the inexact offsets of
// ratio 3 in single precision
amrex::Real mean_tol ()
{
    return std::max(amrex::Real(1.0e-12), amrex::Real(64.0) * std::numeric_limits<amrex::Real>::epsilon());
}
} // namespace

TEST(BndryPlaneIndex, AtLevelZeroAPlaneCellSlopeIsTheCellItselfWithNoOffset)
{
    for (int j = -3; j < 7; ++j) {
        for (bool periodic : {false, true}) {
            const PlaneCellSlope s = plane_cell_slope(j, 1, 0, 3, periodic);
            EXPECT_EQ(s.mid, bndry_plane_index(j, 0, 3, periodic)) << j;
            // exactly zero, so that level 0 copies the plane bit for bit
            EXPECT_EQ(s.eta, amrex::Real(0.0)) << j;
        }
    }
}

TEST(BndryPlaneIndex, APlaneCellSlopeFindsTheCellThatHoldsAFineCell)
{
    // ratio 2: fine cells 2c and 2c+1 lie a quarter of a plane cell below and above its center
    expect_plane_cell_slope(plane_cell_slope(2, 2, 0, 3, false), 0, 1, 2, -0.25);
    expect_plane_cell_slope(plane_cell_slope(3, 2, 0, 3, false), 0, 1, 2,  0.25);
    // ratio 3: the middle fine cell sits on the plane cell center
    expect_plane_cell_slope(plane_cell_slope(3, 3, 0, 3, false), 0, 1, 2, -1.0/3.0);
    expect_plane_cell_slope(plane_cell_slope(4, 3, 0, 3, false), 0, 1, 2,  0.0);
    expect_plane_cell_slope(plane_cell_slope(5, 3, 0, 3, false), 0, 1, 2,  1.0/3.0);
    // ratio 4
    expect_plane_cell_slope(plane_cell_slope(9, 4, 0, 3, false), 1, 2, 3, -0.125);
}

TEST(BndryPlaneIndex, APlaneCellSlopeWrapsAcrossAPeriodicSeam)
{
    // fine cells 0 and 7 at ratio 2 lie in plane cells 0 and 3, whose neighbors across the
    // seam are 3 and 0; fine cell -1 is the periodic image of fine cell 7 and -3 of fine cell 5
    expect_plane_cell_slope(plane_cell_slope(0, 2, 0, 3, true), 3, 0, 1, -0.25);
    expect_plane_cell_slope(plane_cell_slope(7, 2, 0, 3, true), 2, 3, 0,  0.25);
    expect_plane_cell_slope(plane_cell_slope(-1, 2, 0, 3, true), 2, 3, 0,  0.25);
    expect_plane_cell_slope(plane_cell_slope(-3, 2, 0, 3, true), 1, 2, 3,  0.25);
    expect_plane_cell_slope(plane_cell_slope(8, 2, 0, 3, true), 3, 0, 1, -0.25);
    // ratio 3 below zero: fine cell -1 is the last of plane cell -1, the image of 3
    expect_plane_cell_slope(plane_cell_slope(-1, 3, 0, 3, true), 2, 3, 0, 1.0/3.0);
}

TEST(BndryPlaneIndex, APlaneCellSlopeIsOneSidedAtAClampedEndAndFlatBeyondIt)
{
    // the end cells take the neighbor inside the plane on one side and themselves on the other
    expect_plane_cell_slope(plane_cell_slope(0, 2, 0, 3, false), 0, 0, 1, -0.25);
    expect_plane_cell_slope(plane_cell_slope(7, 2, 0, 3, false), 2, 3, 3,  0.25);
    // fine ghost cells beyond an end take the end cell of the plane with no slope, as the
    // linear interpolation does there (plane_index)
    for (int ratio : {2, 3, 4}) {
        for (int j : {-1, -2, -ratio, -ratio - 1}) {
            const PlaneCellSlope s = plane_cell_slope(j, ratio, 0, 3, false);
            EXPECT_EQ(s.lo, 0) << ratio << " " << j;
            EXPECT_EQ(s.mid, 0) << ratio << " " << j;
            EXPECT_EQ(s.hi, 0) << ratio << " " << j;
        }
        for (int j : {4*ratio, 4*ratio + 1, 5*ratio}) {
            const PlaneCellSlope s = plane_cell_slope(j, ratio, 0, 3, false);
            EXPECT_EQ(s.lo, 3) << ratio << " " << j;
            EXPECT_EQ(s.mid, 3) << ratio << " " << j;
            EXPECT_EQ(s.hi, 3) << ratio << " " << j;
        }
    }
}

// The contract the inflow face needs: whatever the plane holds, the mean of the reconstructed
// values over the fine cells of each plane cell is the plane value, so a refined level carries
// the plane's volume flux through the face. The oracle is the plane itself. Random plane data
// (fixed seed), periodic and clamped tangential direction, ratios 2, 3 and 4
TEST(BndryPlaneIndex, TheMeanOverAPlaneCellOfThePlaneCellSlopeValuesIsThePlaneValue)
{
    const unsigned int seed = 20261218u;
    SCOPED_TRACE("seed " + std::to_string(seed));
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    for (bool jper : {false, true}) {
        Plane p{6, 5, jper, std::vector<amrex::Real>(30)};
        for (auto& v : p.b) { v = static_cast<amrex::Real>(dist(gen)); }
        for (int ratio : {2, 3, 4}) {
            for (int ck = 0; ck < p.nk; ++ck) {
                for (int cj = 0; cj < p.nj; ++cj) {
                    amrex::Real sum = amrex::Real(0.0);
                    for (int mk = 0; mk < ratio; ++mk) {
                        for (int mj = 0; mj < ratio; ++mj) {
                            sum += reconstruct(p, cj*ratio + mj, ck*ratio + mk, ratio);
                        }
                    }
                    EXPECT_NEAR(sum / amrex::Real(ratio*ratio), p(cj, ck), mean_tol())
                        << "periodic " << jper << " ratio " << ratio << " plane cell " << cj << " " << ck;
                }
            }
        }
    }
}

// The linear interpolation of plane_index does not keep that mean: at ratio 2 it differs from
// the plane by an eighth of the second difference, which this curved plane makes 0.25 / 8
TEST(BndryPlaneIndex, TheMeanOverAPlaneCellOfTheLinearInterpolationIsNotThePlaneValue)
{
    const int nk = 6;
    double b[nk];
    for (int k = 0; k < nk; ++k) { b[k] = 0.125 * k * k; }
    const int c = 2;
    double sum = 0.0;
    for (int kf = 2*c; kf < 2*c + 2; ++kf) {
        const PlaneIndex pk = plane_index(kf, 2, false, 0, nk - 1, false);
        const double w = static_cast<double>(pk.w);
        sum += (1.0 - w) * b[pk.lo] + w * b[pk.hi];
    }
    EXPECT_NEAR(sum / 2.0 - b[c], 0.25 / 8.0, 1.0e-6);
    double sum_slope = 0.0;
    for (int kf = 2*c; kf < 2*c + 2; ++kf) {
        const PlaneCellSlope sk = plane_cell_slope(kf, 2, 0, nk - 1, false);
        sum_slope += b[sk.mid] + static_cast<double>(sk.eta) * 0.5 * (b[sk.hi] - b[sk.lo]);
    }
    EXPECT_NEAR(sum_slope / 2.0, b[c], 1.0e-6);
}

// A field linear in both directions, b = a + p y + q z at the plane cell centers, is read back
// exactly at every fine cell center inside plane cells that have both neighbors (the end cells
// of a clamped direction are flat): the limiter leaves a linear field alone
TEST(BndryPlaneIndex, ALinearFieldIsReproducedAtTheFineCellCenters)
{
    const amrex::Real a = amrex::Real(3.0), py = amrex::Real(0.25), qz = amrex::Real(-0.5);
    Plane p{6, 5, false, std::vector<amrex::Real>(30)};
    for (int k = 0; k < p.nk; ++k) {
        for (int j = 0; j < p.nj; ++j) {
            const amrex::Real y = amrex::Real(j) + amrex::Real(0.5);
            const amrex::Real z = amrex::Real(k) + amrex::Real(0.5);
            p.b[j + p.nj * k] = a + py * y + qz * z;
        }
    }
    for (int ratio : {1, 2, 3, 4}) {
        for (int kf = ratio; kf < (p.nk - 1) * ratio; ++kf) {
            for (int jf = ratio; jf < (p.nj - 1) * ratio; ++jf) {
                const amrex::Real y = (amrex::Real(jf) + amrex::Real(0.5)) / amrex::Real(ratio);
                const amrex::Real z = (amrex::Real(kf) + amrex::Real(0.5)) / amrex::Real(ratio);
                EXPECT_NEAR(reconstruct(p, jf, kf, ratio), a + py * y + qz * z, mean_tol())
                    << "ratio " << ratio << " fine cell " << jf << " " << kf;
            }
        }
    }
}

// The monotonized-central slope: the centered difference where the profile is smooth, twice the
// smaller one-sided difference where it is steep on one side, zero at a local extremum and in an
// end cell of a clamped direction (whose outer neighbor is the cell itself)
TEST(BndryPlaneIndex, TheMCSlopeIsCenteredWhereSmoothAndLimitedElsewhere)
{
    using amrex::Real;
    EXPECT_NEAR(plane_cell_mc_slope(Real(1.0), Real(2.0), Real(3.5)), Real(1.25), 1.0e-6);
    EXPECT_NEAR(plane_cell_mc_slope(Real(3.5), Real(2.0), Real(1.0)), Real(-1.25), 1.0e-6);
    EXPECT_NEAR(plane_cell_mc_slope(Real(1.9), Real(2.0), Real(8.0)), Real(0.2), 1.0e-6);
    EXPECT_EQ(plane_cell_mc_slope(Real(1.0), Real(2.0), Real(1.5)), Real(0.0));
    EXPECT_EQ(plane_cell_mc_slope(Real(2.0), Real(2.0), Real(5.0)), Real(0.0));
}

// The overshoot the limiter is for: a plane cell with a small inflow (0.5) whose neighbors below
// in both directions are at 0 and above at 8. The centered slopes (4 each), or even slopes limited
// in each direction alone (1 each), put the corner fine face nearest the low neighbors below zero
// at ratio 4 (0.5 - 3/8 - 3/8 = -0.25), reversing the flow there; the scaled slopes keep it at 0,
// the lowest value around it, and the mean is still the plane value
TEST(BndryPlaneIndex, TheCornerOfAPlaneCellDoesNotOvershootItsNeighbors)
{
    using amrex::Real;
    const int r = 4;
    Real sum = Real(0.0), lowest = Real(1.0);
    for (int mk = 0; mk < r; ++mk) {
        for (int mj = 0; mj < r; ++mj) {
            const PlaneCellSlope sj = plane_cell_slope(r + mj, r, 0, 2, false);
            const PlaneCellSlope sk = plane_cell_slope(r + mk, r, 0, 2, false);
            const Real v = plane_cell_value(Real(0.5), Real(0.0), Real(8.0), Real(0.0), Real(8.0),
                                            sj, sk, r, r);
            sum += v;
            lowest = amrex::min(lowest, v);
        }
    }
    EXPECT_GE(lowest, Real(0.0));
    EXPECT_NEAR(lowest, Real(0.0), mean_tol());
    EXPECT_NEAR(sum / Real(r*r), Real(0.5), mean_tol());
}

// No fine value leaves the range of its plane cell and that cell's four neighbors, whatever the
// plane holds. Random plane data (fixed seed), periodic and clamped tangential direction,
// ratios 2, 3 and 4
TEST(BndryPlaneIndex, NoFineValueLeavesTheRangeOfThePlaneValuesAroundIt)
{
    const unsigned int seed = 20261222u;
    SCOPED_TRACE("seed " + std::to_string(seed));
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    for (bool jper : {false, true}) {
        Plane p{6, 5, jper, std::vector<amrex::Real>(30)};
        for (auto& v : p.b) { v = static_cast<amrex::Real>(dist(gen)); }
        for (int ratio : {2, 3, 4}) {
            for (int kf = 0; kf < p.nk * ratio; ++kf) {
                for (int jf = 0; jf < p.nj * ratio; ++jf) {
                    const PlaneCellSlope sj = plane_cell_slope(jf, ratio, 0, p.nj - 1, p.jper);
                    const PlaneCellSlope sk = plane_cell_slope(kf, ratio, 0, p.nk - 1, false);
                    const amrex::Real around[5] = {p(sj.mid, sk.mid), p(sj.lo, sk.mid), p(sj.hi, sk.mid),
                                                   p(sj.mid, sk.lo), p(sj.mid, sk.hi)};
                    const amrex::Real lo = *std::min_element(around, around + 5);
                    const amrex::Real hi = *std::max_element(around, around + 5);
                    const amrex::Real v = reconstruct(p, jf, kf, ratio);
                    EXPECT_GE(v, lo - mean_tol()) << "periodic " << jper << " ratio " << ratio
                                                  << " fine cell " << jf << " " << kf;
                    EXPECT_LE(v, hi + mean_tol()) << "periodic " << jper << " ratio " << ratio
                                                  << " fine cell " << jf << " " << kf;
                }
            }
        }
    }
}
