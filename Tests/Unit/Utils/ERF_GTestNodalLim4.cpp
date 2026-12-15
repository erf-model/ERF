#include <cmath>
#include <limits>

#include <AMReX_Box.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_REAL.H>

#include <gtest/gtest.h>

#include "ERF_NodalReconstruction.H"

// Motivation: inverting the four-node average exactly (deaverage_nodal_slice) leaves a
// sawtooth of hundreds of meters over flat ocean and plains when the terrain is rough at
// the grid scale (erf-model/ERF#5531).  lim4_nodal_slice treats each w-face height as a
// cell average instead: a fourth-order reconstruction clamped to the range of the four
// cells around each node, except at a smooth extremum.  It must reproduce a smooth surface
// to fourth order, keep a resolved summit or valley floor, keep flat regions (a narrow
// inlet among them) exactly flat next to rough ones, create no new extrema in rough data,
// and keep a step monotone.

using namespace amrex;

namespace {

constexpr int nx = 16;
constexpr int ny = 12;

Box
w_face_slice ()
{
    return Box(IntVect(0,0,0), IntVect(nx-1,ny-1,0), IntVect(0,0,1));
}

// Nodal box with the k = 0 indexing that lim4_nodal_slice returns
Box
node_slice ()
{
    Box nd = surroundingNodes(w_face_slice());
    nd.setSmall(2,0);
    nd.setBig(2,0);
    return nd;
}

// Run lim4 on cell values given by f(i,j)
template <typename F>
std::pair<FArrayBox,SolveInfo>
run_lim4 (F const& f)
{
    FArrayBox T(w_face_slice(), 1, The_Pinned_Arena());
    auto const T_arr = T.array();
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) { T_arr(i,j,0) = f(i,j); }
    }
    FArrayBox z_ref(node_slice(), 1, The_Pinned_Arena());
    z_ref.setVal<RunOn::Host>(Real(0.));
    return lim4_nodal_slice(w_face_slice(), T, z_ref);
}

// Range of the (up to four) cells around node (i,j), clamped at the domain edge
template <typename F>
std::pair<Real,Real>
cell_range (F const& f, int i, int j)
{
    int const im = std::max(i-1,0), ip = std::min(i,nx-1);
    int const jm = std::max(j-1,0), jp = std::min(j,ny-1);
    Real const a = f(im,jm), b = f(ip,jm), c = f(im,jp), d = f(ip,jp);
    return { std::min(std::min(a,b),std::min(c,d)), std::max(std::max(a,b),std::max(c,d)) };
}

} // namespace

// The cell averages of a product of cubics are reconstructed to the point values
// at every node whose 4 x 4 stencil lies inside the domain.  The surface increases
// in x and y, so the clamp does not act there.
TEST(NodalLim4, CubicIsExactInTheInterior)
{
    // f(x) = x + x^3/20 and its average over [a, a+1]
    auto f   = [] (Real x) { return x + x*x*x/Real(20.); };
    auto avg = [] (Real a) {
        Real const b = a + Real(1.);
        return (b*b - a*a)/Real(2.) + (b*b*b*b - a*a*a*a)/Real(80.);
    };
    // Shift the origin so the surface is positive and increasing everywhere
    Real const x0 = Real(1.), y0 = Real(2.);
    auto cells = [=] (int i, int j) { return avg(x0+Real(i)) * avg(y0+Real(j)); };

    auto [S, info] = run_lim4(cells);
    auto const S_arr = S.const_array();

    Real const scale = f(x0+Real(nx)) * f(y0+Real(ny));
    Real const tol   = Real(100.) * std::numeric_limits<Real>::epsilon() * scale;
    for (int j = 2; j <= ny-2; ++j) {
        for (int i = 2; i <= nx-2; ++i) {
            EXPECT_NEAR(S_arr(i,j,0), f(x0+Real(i)) * f(y0+Real(j)), tol) << "node " << i << "," << j;
        }
    }
}

// Rough land next to a diagonal coast: every node whose four cells are all ocean is
// exactly 0, no node leaves the range of its four cells, and none is below sea level.
TEST(NodalLim4, FlatOceanStaysFlatAndNoNewExtrema)
{
    auto cells = [] (int i, int j) {
        return (2*i + j < 16) ? Real(0.) : Real(500.) + Real(137.) * Real((i*j + 3*i) % 7);
    };
    auto [S, info] = run_lim4(cells);
    auto const S_arr = S.const_array();

    int n_ocean = 0;
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            auto const [lo, hi] = cell_range(cells, i, j);
            EXPECT_GE(S_arr(i,j,0), lo) << "node " << i << "," << j;
            EXPECT_LE(S_arr(i,j,0), hi) << "node " << i << "," << j;
            if (hi == Real(0.)) {
                EXPECT_EQ(S_arr(i,j,0), Real(0.)) << "ocean node " << i << "," << j;
                ++n_ocean;
            }
        }
    }
    EXPECT_GT(n_ocean, 10);
    EXPECT_EQ(info.min_value, Real(0.));
}

// A coast parallel to y: the nodes rise monotonically across it, the node on the step
// is midway, and the four-node average misses the cells next to the step by H/4,
// the least any monotone nodal field can.
TEST(NodalLim4, StepIsMonotone)
{
    Real const H = Real(1000.);
    Real const tol = Real(10.) * std::numeric_limits<Real>::epsilon() * H;
    auto cells = [=] (int i, int /*j*/) { return (i < nx/2) ? Real(0.) : H; };
    auto [S, info] = run_lim4(cells);
    auto const S_arr = S.const_array();

    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            EXPECT_LE(S_arr(i,j,0), S_arr(i+1,j,0)) << "node " << i << "," << j;
        }
        EXPECT_NEAR(S_arr(nx/2,j,0), H/Real(2.), tol);
    }
    EXPECT_NEAR(info.max_average_error, H/Real(4.), tol);
}

// A Gaussian hill (and valley) of half-width 5 cells with its summit on a node: every
// cell average around the summit is below it, so a clamp alone takes the node down to
// 974 m of 1000 m.  The node instead keeps its fourth-order value, to within 0.5 %.
TEST(NodalLim4, SummitOnANodeIsKept)
{
    Real const H = Real(1000.), L = Real(5.);
    int const ic = nx/2, jc = ny/2;
    // Average of exp(-(x/L)^2) over the cell [a - c, a + 1 - c]
    auto avg = [=] (int a, int c) {
        Real const r = std::sqrt(Real(3.14159265358979323846)) / Real(2.) * L;
        return r * (std::erf(Real(a+1-c)/L) - std::erf(Real(a-c)/L));
    };
    for (Real const sign : { Real(1.), Real(-1.) }) {
        auto cells = [=] (int i, int j) { return sign * H * avg(i,ic) * avg(j,jc); };
        auto [S, info] = run_lim4(cells);
        auto const S_arr = S.const_array();

        auto const [lo, hi] = cell_range(cells, ic, jc);
        EXPECT_NEAR(S_arr(ic,jc,0), sign * H, Real(0.005) * H) << "sign " << sign;
        if (sign > Real(0.)) {
            EXPECT_GT(S_arr(ic,jc,0), hi);
        } else {
            EXPECT_LT(S_arr(ic,jc,0), lo);
        }
    }
}

// A two-cell ocean inlet whose walls rise 200, 500, 900, 1400 m.  Its averages look like
// a smooth valley whose floor is below sea level, and without the curvature test in
// lim4_interface the inlet's nodes would dip by 21 m.  They stay at 0.
TEST(NodalLim4, NarrowInletStaysAtSeaLevel)
{
    Real const wall[nx] = { 1400, 1400, 1400, 1400, 900, 500, 200, 0,
                               0,  200,  500,  900, 1400, 1400, 1400, 1400 };
    auto cells = [&] (int i, int /*j*/) { return wall[i]; };
    auto [S, info] = run_lim4(cells);
    auto const S_arr = S.const_array();

    for (int j = 0; j <= ny; ++j) {
        EXPECT_EQ(S_arr(nx/2,j,0), Real(0.)) << "node " << nx/2 << "," << j;
    }
    EXPECT_EQ(info.min_value, Real(0.));
}

// The cells beyond the domain edge are copies of the edge cells, so the nodes on the
// edge take the value of the edge cell: first order, by design.  A ramp in x shows it.
TEST(NodalLim4, EdgeNodesTakeTheEdgeCell)
{
    auto cells = [] (int i, int /*j*/) { return Real(100.) * Real(i+1); };
    auto [S, info] = run_lim4(cells);
    auto const S_arr = S.const_array();

    for (int j = 0; j <= ny; ++j) {
        EXPECT_EQ(S_arr(0 ,j,0), cells(0   ,j)) << "node 0," << j;
        EXPECT_EQ(S_arr(nx,j,0), cells(nx-1,j)) << "node " << nx << "," << j;
    }
}
