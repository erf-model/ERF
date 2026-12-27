#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>

#include <AMReX_Geometry.H>
#include <AMReX_EB2.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Vector.H>

#include <gtest/gtest.h>

#include "ERF_ProbCommon.H"
#include "ERF_TerrainFileChecks.H"
#include "ERF_EBIFTerrain.H"
#include "../ERF_GTestTempDir.H"

// Motivation: malformed or mis-ordered height files, or terrain tables too small
// for the domain, used to be read without a word -- a short x list held the edge height over
// the rest of the domain, lists out of order bracketed the wrong points -- and a file written
// with x varying fastest put a north-south ridge east-west.  TableProblem names the first such
// problem, TableSummary prints where the highest point and the steepest slopes sit, and
// FaceBandSlopes / OpenFaceSlopeWarning report steep terrain next to inflow and outflow faces.

using namespace amrex;
using namespace erf_terrain_file;

namespace {

const Real tol = (sizeof(Real) == 8) ? Real(1.e-12) : Real(1.e-5);

GpuArray<Real,AMREX_SPACEDIM> lo_of (Real x, Real y) { return {x, y, Real(0.)}; }
GpuArray<Real,AMREX_SPACEDIM> hi_of (Real x, Real y) { return {x, y, Real(1000.)}; }

// An ERF-order table over [0, 800] x [0, 400] with nodes every 50 m and h = a x + b y
struct Table
{
    int nx = 17, ny = 9;
    Vector<Real> x, y, z;
    Table (Real a, Real b, bool usgs = false)
    {
        for (int i = 0; i < nx; ++i) { x.push_back(Real(50.) * Real(i)); }
        for (int j = 0; j < ny; ++j) { y.push_back(Real(50.) * Real(j)); }
        z.resize(nx*ny);
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                const Real h = a * x[i] + b * y[j];
                if (usgs) { z[j*nx + i] = h; } else { z[i*ny + j] = h; }
            }
        }
        if (usgs) {
            Vector<Real> xu;
            for (int j = 0; j < ny; ++j) { for (int i = 0; i < nx; ++i) { xu.push_back(x[i]); } }
            x = xu;
        }
    }
};

std::string
problem (const Table& t, bool usgs = false, Real xlo = 0, Real xhi = 800, Real ylo = 0, Real yhi = 400,
         bool require_domain_coverage = true)
{
    return TableProblem(usgs, t.nx, t.ny, t.x, t.y, t.z, lo_of(xlo, ylo), hi_of(xhi, yhi),
                        require_domain_coverage);
}

// Nodal heights on 50 m cells: a ramp of slope 0.6 in x from x = 400 m to 600 m, flat before
// and after it, and 100 m layers in k (at namespace scope: nvcc rejects a device lambda in a
// TEST body)
void
fill_ramp (MultiFab& z)
{
    for (MFIter mfi(z); mfi.isValid(); ++mfi) {
        auto a = z.array(mfi);
        amrex::ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            const Real x = Real(50.) * Real(i);
            const Real h = Real(0.6) * amrex::min(amrex::max(x - Real(400.), Real(0.)), Real(200.));
            a(i,j,k) = h + Real(100.) * Real(k);
        });
    }
}

} // namespace

TEST(TerrainFileChecks, AcceptsANodalAndAPerCellTable)
{
    Table t(Real(0.1), Real(0.));
    EXPECT_EQ(problem(t), "");
    // One height per cell starting at prob_lo (x = 0 .. 750 over a 0 .. 800 domain): each end
    // may stop one table spacing inside the domain, the layout of the buildings files
    EXPECT_EQ(problem(t, false, 0, 850, 0, 450), "");
    // A table larger than the domain is fine
    EXPECT_EQ(problem(t, false, 100, 700, 100, 300), "");
}

TEST(TerrainFileChecks, CoverageLimitIsOneTableSpacing)
{
    Table t(Real(0.), Real(0.));
    // 50 m spacing: a 50 m gap at the top passes, 51 m does not; the same at the bottom
    EXPECT_EQ(problem(t, false, 0, 850), "");
    EXPECT_NE(problem(t, false, 0, 851).find("do not cover the domain"), std::string::npos);
    EXPECT_EQ(problem(t, false, -50, 800), "");
    EXPECT_NE(problem(t, false, -51, 800).find("x values 0 .. 800 do not cover"), std::string::npos);
    EXPECT_NE(problem(t, false, 0, 800, 0, 451).find("y values 0 .. 400 do not cover"), std::string::npos);
}

TEST(TerrainFileChecks, BuildingPatchMayCoverOnlyPartOfDomain)
{
    Table t(Real(0.), Real(0.));
    for (auto& x : t.x) { x += Real(10000.); }
    for (auto& y : t.y) { y += Real(45002.5); }
    // A local building patch inside a 60 km domain must pass, while the same
    // table used as terrain must still fail the default coverage check.
    EXPECT_EQ(problem(t, false, 0, 60000, 0, 60000, false), "");
    EXPECT_NE(problem(t, false, 0, 60000, 0, 60000).find("do not cover the domain"),
              std::string::npos);
}

TEST(TerrainFileChecks, BuildingPatchIsZeroOutsideItsTable)
{
    const std::string fname = erf_gtest_temp_path("erf_unit_building_patch").string() + ".txt";
    if (ParallelDescriptor::IOProcessor()) {
        std::ofstream file(fname);
        // x = 2, 3, 4; y = 2, 3, 4. Nonzero border rows expose edge extension.
        file << "3\n3\n2\n3\n4\n2\n3\n4\n"
             << "20\n20\n20\n0\n0\n0\n20\n20\n20\n";
    }
    ParallelDescriptor::Barrier();

    const Box domain(IntVect(0,0,0), IntVect(5,5,0));
    const RealBox rb({Real(0.), Real(0.), Real(0.)},
                     {Real(6.), Real(6.), Real(1.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    const Box nodes = convert(domain, IntVect(1, 1, 0));
    FArrayBox heights(nodes, 1);
    ProblemBase problem;
    problem.read_custom_terrain(fname, false, geom, heights, 0.0,
                                /*require_domain_coverage=*/false,
                                /*zero_outside_table=*/true);

    FArrayBox host_heights(nodes, 1, The_Pinned_Arena());
    Gpu::copy(Gpu::deviceToHost, heights.dataPtr(), heights.dataPtr() + heights.size(),
              host_heights.dataPtr());
    Gpu::streamSynchronize();
    const auto h = host_heights.const_array();
    for (int j = 0; j <= 6; ++j) {
        for (int i = 0; i <= 6; ++i) {
            if (i < 2 || i > 4 || j < 2 || j > 4) {
                EXPECT_EQ(h(i,j,0), Real(0.)) << "node (" << i << ", " << j << ")";
            }
        }
    }
    EXPECT_NEAR(h(2,3,0), Real(20.), Real(0.05));
    EXPECT_NEAR(h(3,3,0), Real(0.), Real(0.05));
    EXPECT_NEAR(h(4,3,0), Real(20.), Real(0.05));
    EXPECT_NEAR(h(2,4,0), Real(20.), Real(0.05));

    ParallelDescriptor::Barrier();
    if (ParallelDescriptor::IOProcessor()) { std::filesystem::remove(fname); }
}

TEST(TerrainFileChecks, OneDimensionalBuildingTableExtendsItsConstantDirection)
{
    const Box domain(IntVect(0,0,0), IntVect(5,5,0));
    const RealBox rb({Real(0.), Real(0.), Real(0.)},
                     {Real(6.), Real(6.), Real(1.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    const Box nodes = convert(domain, IntVect(1, 1, 0));
    ProblemBase problem;

    for (const bool one_x : {false, true}) {
        const std::string fname = erf_gtest_temp_path(
            one_x ? "erf_unit_building_one_x" : "erf_unit_building_one_y").string() + ".txt";
        if (ParallelDescriptor::IOProcessor()) {
            std::ofstream file(fname);
            if (one_x) {
                file << "1\n3\n2\n2\n3\n4\n20\n0\n20\n";
            } else {
                file << "3\n1\n2\n3\n4\n2\n20\n0\n20\n";
            }
        }
        ParallelDescriptor::Barrier();

        FArrayBox heights(nodes, 1);
        problem.read_custom_terrain(fname, false, geom, heights, 0.0,
                                    /*require_domain_coverage=*/false,
                                    /*zero_outside_table=*/true);
        FArrayBox host_heights(nodes, 1, The_Pinned_Arena());
        Gpu::copy(Gpu::deviceToHost, heights.dataPtr(), heights.dataPtr() + heights.size(),
                  host_heights.dataPtr());
        Gpu::streamSynchronize();
        const auto h = host_heights.const_array();
        for (int j = 0; j <= 6; ++j) {
            for (int i = 0; i <= 6; ++i) {
                const int varying_node = one_x ? j : i;
                const Real expected = varying_node < 2 || varying_node > 4 ||
                    varying_node == 3 ? Real(0.) : Real(20.);
                EXPECT_NEAR(h(i,j,0), expected, Real(0.05))
                    << "one_x=" << one_x << " node (" << i << ", " << j << ")";
            }
        }

        ParallelDescriptor::Barrier();
        if (ParallelDescriptor::IOProcessor()) { std::filesystem::remove(fname); }
    }
}

TEST(TerrainFileChecks, BuildingPatchStillRejectsMalformedTables)
{
    const Table valid(Real(0.), Real(0.));
    auto patch_problem = [] (const Table& t) {
        return problem(t, false, -10000, 60000, -10000, 60000, false);
    };
    Table t = valid;
    std::swap(t.x[5], t.x[6]);
    EXPECT_NE(patch_problem(t).find("x values must increase strictly"), std::string::npos);
    t = valid;
    t.y[3] = t.y[2];
    EXPECT_NE(patch_problem(t).find("y values must increase strictly"), std::string::npos);
    t = valid;
    t.z.pop_back();
    EXPECT_NE(patch_problem(t).find("expected"), std::string::npos);
    t = valid;
    t.z[0] = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_NE(patch_problem(t).find("not finite"), std::string::npos);
}

TEST(TerrainFileChecks, AcceptsPerCellTablesWithRoundedCoordinates)
{
    // 128 cells of 46.875 m over 0 .. 6000 m, one height per cell, coordinates written with
    // six significant digits (Python's %g): the last x is 5953.12, so the gap at the top
    // (46.88 m) exceeds the last spacing (46.87 m) by rounding alone
    Table t(Real(0.), Real(0.));
    t.nx = 128; t.ny = 2;
    t.x.clear();
    for (int i = 0; i < t.nx; ++i) {
        t.x.push_back(std::round(Real(46.875) * Real(i) * Real(100.)) / Real(100.));
    }
    t.x[t.nx-1] = Real(5953.12);
    t.x[t.nx-2] = Real(5906.25);
    t.y = {Real(0.), Real(10.)};
    t.z.assign(t.nx*t.ny, Real(0.));
    EXPECT_EQ(problem(t, false, 0, 6000, 0, 20), "");
    // ... while stopping two cells short still fails
    EXPECT_NE(problem(t, false, 0, 6046.875, 0, 20).find("do not cover the domain"), std::string::npos);

    // Map coordinates: x from 500000 m, 48 cells of 13.3333 m; one cell short at the top
    Table u(Real(0.), Real(0.));
    u.nx = 48; u.ny = 2;
    u.x.clear();
    for (int i = 0; i < u.nx; ++i) { u.x.push_back(Real(500000.) + Real(640.) * Real(i) / Real(48.)); }
    u.y = {Real(0.), Real(10.)};
    u.z.assign(u.nx*u.ny, Real(0.));
    EXPECT_EQ(problem(u, false, 500000, 500640, 0, 20), "");
}

TEST(TerrainFileChecks, RejectsSwappedLists)
{
    // nx/ny and the x/y lists exchanged: on a domain that is not square the x list falls short
    Table t(Real(0.), Real(0.));
    std::swap(t.nx, t.ny);
    std::swap(t.x, t.y);
    EXPECT_NE(problem(t).find("x values 0 .. 400 do not cover the domain 0 .. 800"), std::string::npos);
}

TEST(TerrainFileChecks, RejectsListsThatDoNotIncrease)
{
    Table t(Real(0.), Real(0.));
    std::swap(t.x[5], t.x[6]);
    EXPECT_NE(problem(t).find("x values must increase strictly, but x[6] = 250 follows x[5] = 300"),
              std::string::npos);
    Table u(Real(0.), Real(0.));
    u.y[3] = u.y[2];   // a repeated value is not an increase
    EXPECT_NE(problem(u).find("y values must increase strictly, but y[3]"), std::string::npos);
}

TEST(TerrainFileChecks, RejectsSmallTablesWrongSizesAndNonFiniteValues)
{
    Table t(Real(0.), Real(0.));
    // One row (ny = 1) is a profile constant in y in the ERF format, whatever the y extent;
    // nx = 0 is not a table; the USGS layout needs two points in each direction
    Table one_row = t; one_row.ny = 1; one_row.y.resize(1); one_row.z.resize(t.nx);
    EXPECT_EQ(problem(one_row), "");
    Table none = one_row; none.nx = 0; none.x.clear(); none.z.clear();
    EXPECT_NE(problem(none).find("must both be at least 1"), std::string::npos);
    Table u1(Real(0.), Real(0.), true); u1.ny = 1; u1.y.resize(1); u1.x.resize(u1.nx); u1.z.resize(u1.nx);
    EXPECT_NE(problem(u1, true).find("must both be at least 2 in the USGS format"), std::string::npos);
    Table shrt = t; shrt.z.pop_back();
    EXPECT_NE(problem(shrt).find("expected 17 x values, 9 y values and 153 heights"), std::string::npos);
    Table bad = t; bad.z[40] = std::numeric_limits<Real>::quiet_NaN();
    EXPECT_NE(problem(bad).find("height value 40 is not finite"), std::string::npos);
    Table inf = t; inf.x[3] = std::numeric_limits<Real>::infinity();
    EXPECT_NE(problem(inf).find("x value 3 is not finite"), std::string::npos);
}

TEST(TerrainFileChecks, UsgsLayoutChecksEveryRow)
{
    Table t(Real(0.), Real(0.), true);
    EXPECT_EQ(problem(t, true), "");
    // An ERF-order (y fastest) file read as USGS: the x values of a row do not increase
    Table e(Real(0.), Real(0.), true);
    for (int j = 0; j < e.ny; ++j) {
        for (int i = 0; i < e.nx; ++i) { e.x[j*e.nx + i] = Real(50.) * Real((j*e.nx + i) / e.ny); }
    }
    EXPECT_NE(problem(e, true).find("(row 0 of the x-fastest USGS layout)"), std::string::npos);
    // One short row is enough
    Table s(Real(0.), Real(0.), true);
    for (int i = 0; i < s.nx; ++i) { s.x[4*s.nx + i] *= Real(0.9); }
    EXPECT_NE(problem(s, true).find("(row 4 of the x-fastest USGS layout)"), std::string::npos);
}

TEST(TerrainFileChecks, SummaryGivesOrderExtremesAndSlopes)
{
    // h = 0.2 x + 0.05 y: lowest at (0,0), highest at (800,400), slopes 0.2 and 0.05 everywhere
    Table t(Real(0.2), Real(0.05));
    const std::string s = TableSummary("hill.txt", false, t.nx, t.ny, t.x, t.y, t.z);
    EXPECT_NE(s.find("Height file hill.txt: 17 x 9 heights over x 0 .. 800, y 0 .. 400"), std::string::npos) << s;
    EXPECT_NE(s.find("y varies fastest, height n is at (x[n / ny], y[n % ny])"), std::string::npos) << s;
    EXPECT_NE(s.find("lowest  0 m at (x, y) = (0, 0)"), std::string::npos) << s;
    EXPECT_NE(s.find("highest 180 m at (x, y) = (800, 400)"), std::string::npos) << s;
    EXPECT_NE(s.find("largest |dh/dx| 0.2 at"), std::string::npos) << s;
    EXPECT_NE(s.find("largest |dh/dy| 0.05 at"), std::string::npos) << s;

    // The same surface in the USGS layout gives the same extremes and slopes
    Table u(Real(0.2), Real(0.05), true);
    const std::string su = TableSummary("hill.txt", true, u.nx, u.ny, u.x, u.y, u.z);
    EXPECT_NE(su.find("x varies fastest, height n is at (x[n], y[n / nx])"), std::string::npos) << su;
    EXPECT_NE(su.find("highest 180 m at (x, y) = (800, 400)"), std::string::npos) << su;
    EXPECT_NE(su.find("largest |dh/dx| 0.2 at"), std::string::npos) << su;

    // A ridge along y read with x fastest by mistake shows up as slope in y, not in x
    Table r(Real(0.), Real(0.));
    for (int i = 0; i < r.nx; ++i) {
        for (int j = 0; j < r.ny; ++j) {
            r.z[j*r.nx + i] = (i == 8) ? Real(100.) : Real(0.);   // written x fastest
        }
    }
    const std::string sr = TableSummary("ridge.txt", false, r.nx, r.ny, r.x, r.y, r.z);
    EXPECT_EQ(sr.find("largest |dh/dy| 0 at"), std::string::npos) << sr;

    // A single row: no y slope to report
    Vector<Real> z1;
    for (int i = 0; i < t.nx; ++i) { z1.push_back(Real(0.2) * t.x[i]); }
    const std::string s1 = TableSummary("row.txt", false, t.nx, 1, t.x, {Real(0.)}, z1);
    EXPECT_NE(s1.find("largest |dh/dx| 0.2 at"), std::string::npos) << s1;
    EXPECT_NE(s1.find("one y value: constant in y"), std::string::npos) << s1;
}

TEST(TerrainFileChecks, CellTerrainSlopeOfAPlaneWithMapFactors)
{
    // A plane h = a x + b y in physical coordinates on a cell of grid spacing dx, dy with map
    // factors mfx, mfy: the physical spacing is dx/mfx, so the drop across the cell is
    // a dx/mfx and the slope is sqrt(a^2 + b^2) whatever the map factors
    const Box nodes(IntVect(0,0,0), IntVect(1,1,1), IntVect(1,1,1));
    FArrayBox fab(nodes, 1, The_Pinned_Arena());   // written and read on the host
    const Real a = Real(0.3), b = Real(-0.4), dx = Real(20.), dy = Real(10.);
    const Real mfx = Real(1.3), mfy = Real(0.8);
    auto z = fab.array();
    for (int k = 0; k <= 1; ++k) {
        for (int j = 0; j <= 1; ++j) {
            for (int i = 0; i <= 1; ++i) {
                z(i,j,k) = a * (dx/mfx) * Real(i) + b * (dy/mfy) * Real(j) + Real(50.) * Real(k);
            }
        }
    }
    EXPECT_NEAR(CellTerrainSlope(0, 0, 0, fab.const_array(), mfx, mfy, one/dx, one/dy), Real(0.5), tol);
    // Ignoring the map factors would report sqrt((a/mfx)^2 + (b/mfy)^2) = 0.5507 instead
    EXPECT_GT(std::abs(CellTerrainSlope(0, 0, 0, fab.const_array(), one, one, one/dx, one/dy) - Real(0.5)),
              Real(0.03));
}

TEST(TerrainFileChecks, FaceBandSlopesSeeOnlyTheirBands)
{
    // 24 x 12 cells of 50 m, split into 6 x 6 boxes.  A ramp of slope 0.6 in x between
    // x = 400 m and 600 m, flat before and after it: the x faces' bands (3 cells) are flat,
    // the y faces' bands cross the ramp.
    const Box domain(IntVect(0,0,0), IntVect(23,11,3));
    const RealBox rb({Real(0.), Real(0.), Real(0.)}, {Real(1200.), Real(600.), Real(400.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    BoxArray ba(domain);
    ba.maxSize(6);
    const DistributionMapping dm(ba);
    MultiFab z(convert(ba, IntVect(1)), dm, 1, 1);
    fill_ramp(z);
    // map factors on the same boxes flattened to one k, as ERF's ba2d
    BoxList bl2d = ba.boxList();
    for (auto& b : bl2d) { b.setRange(2, 0); }
    const BoxArray ba2d(std::move(bl2d));
    MultiFab mf1(ba2d, dm, 1, 0), mf2(ba2d, dm, 1, 0);
    mf1.setVal(one);
    mf2.setVal(Real(2.));
    const auto s3 = FaceBandSlopes(z, mf1, mf1, geom, 3);
    EXPECT_NEAR(s3[0], Real(0.), tol);    // xlo
    EXPECT_NEAR(s3[1], Real(0.), tol);    // xhi
    EXPECT_NEAR(s3[2], Real(0.6), tol);   // ylo
    EXPECT_NEAR(s3[3], Real(0.6), tol);   // yhi

    // A band of 8 cells (400 m) stops just short of the ramp; 9 cells (450 m) reach its
    // first cell (400 .. 450 m) from xlo
    EXPECT_NEAR(FaceBandSlopes(z, mf1, mf1, geom, 8)[0], Real(0.), tol);
    const auto s9 = FaceBandSlopes(z, mf1, mf1, geom, 9);
    EXPECT_NEAR(s9[0], Real(0.6), tol);
    EXPECT_NEAR(s9[1], Real(0.), tol);    // xhi band 750 .. 1200 m stays flat

    // A map factor of 2 halves the physical cell: the same drops are twice as steep
    EXPECT_NEAR(FaceBandSlopes(z, mf2, mf2, geom, 3)[2], Real(1.2), tol);
}

TEST(TerrainFileChecks, OpenFaceWarningOnlyForSteepOpenFaces)
{
    const Array<std::string,4> names{"Inflow", "Outflow", "SlipWall", "SlipWall"};
    const Array<bool,4> open{true, true, false, false};
    // Below or at the threshold: nothing
    EXPECT_EQ(OpenFaceSlopeWarning(0, 3, {Real(0.2), open_face_slope_warn, Real(-1.), Real(-1.)}, open, names), "");
    // Steep, but only next to walls: nothing
    EXPECT_EQ(OpenFaceSlopeWarning(0, 3, {Real(0.1), Real(0.1), Real(0.9), Real(0.9)}, open, names), "");
    // Steep next to the outflow face
    const std::string w = OpenFaceSlopeWarning(1, 3, {Real(0.1), Real(0.45), Real(0.), Real(0.)}, open, names);
    EXPECT_NE(w.find("WARNING: at level 1 the terrain slope |grad h| reaches 0.45 within 3 cells of the xhi face (Outflow)"),
              std::string::npos) << w;
    EXPECT_EQ(w.find("xlo face"), std::string::npos) << w;
    EXPECT_NE(w.find("Flattening the terrain within 3 cells"), std::string::npos) << w;
    EXPECT_NE(w.find("none of them is on here"), std::string::npos) << w;
}

// A periodic direction needs the same terrain on its two faces.  A table with points on both
// faces must already have it; a table with points on one face only (one height per node from
// prob_lo, say, which used to hold the last height at prob_hi) gets the heights of that face on
// the other.
TEST(TerrainFileChecks, PeriodicTableHasTheSameHeightsOnBothFaces)
{
    auto make = [] (int nx, int ny, Real x0, Real y0) {
        HeightTable t;
        t.nx = nx; t.ny = ny;
        for (int i = 0; i < nx; ++i) { t.x.push_back(x0 + Real(50.) * Real(i)); }
        for (int j = 0; j < ny; ++j) { t.y.push_back(y0 + Real(50.) * Real(j)); }
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) { t.z.push_back(Real(10.) * Real(i) + Real(j)); }
        }
        return t;
    };
    std::string note;

    // Points on both x faces with different heights there: a problem; not periodic: none
    HeightTable both = make(17, 9, 0, 0);
    EXPECT_NE(MakeTablePeriodic(both, lo_of(0, 0), hi_of(800, 400), {true, false}, note)
              .find("heights on the two x faces differ"), std::string::npos);
    EXPECT_EQ(MakeTablePeriodic(both, lo_of(0, 0), hi_of(800, 400), {false, false}, note), "");
    EXPECT_EQ(both.nx, 17);

    // The same heights on the two faces: accepted and unchanged
    for (int j = 0; j < both.ny; ++j) { both.z[16*both.ny + j] = both.z[j]; }
    EXPECT_EQ(MakeTablePeriodic(both, lo_of(0, 0), hi_of(800, 400), {true, false}, note), "");
    EXPECT_EQ(both.nx, 17);

    // Points from prob_lo to one spacing short of prob_hi in x and in y: the heights at
    // prob_lo are repeated at prob_hi
    HeightTable lo_only = make(16, 8, 0, 0);
    const HeightTable orig = lo_only;
    EXPECT_EQ(MakeTablePeriodic(lo_only, lo_of(0, 0), hi_of(800, 400), {true, true}, note), "");
    ASSERT_EQ(lo_only.nx, 17);
    ASSERT_EQ(lo_only.ny, 9);
    EXPECT_EQ(lo_only.x.back(), Real(800.));
    EXPECT_EQ(lo_only.y.back(), Real(400.));
    for (int i = 0; i < 17; ++i) {
        for (int j = 0; j < 9; ++j) {
            const int io = (i == 16) ? 0 : i;
            const int jo = (j == 8) ? 0 : j;
            EXPECT_EQ(lo_only.z[i*9 + j], orig.z[io*8 + jo]) << "(" << i << ", " << j << ")";
        }
    }
    EXPECT_EQ(TableProblem(false, lo_only.nx, lo_only.ny, lo_only.x, lo_only.y, lo_only.z,
                           lo_of(0, 0), hi_of(800, 400)), "");

    // Points from one spacing inside prob_lo up to prob_hi in x: the heights at prob_hi are
    // repeated at prob_lo
    HeightTable hi_only = make(16, 9, 50, 0);
    EXPECT_EQ(MakeTablePeriodic(hi_only, lo_of(0, 0), hi_of(800, 400), {true, false}, note), "");
    ASSERT_EQ(hi_only.nx, 17);
    EXPECT_EQ(hi_only.x.front(), Real(0.));
    for (int j = 0; j < 9; ++j) {
        EXPECT_EQ(hi_only.z[j], hi_only.z[16*9 + j]) << "j = " << j;
    }
}

// read_custom_terrain puts the same heights on the two faces of a periodic domain from a table
// with one height per node from prob_lo
TEST(TerrainFileChecks, PeriodicDomainGetsTheSameTerrainOnBothFaces)
{
    const std::string fname = erf_gtest_temp_path("erf_unit_periodic_terrain").string() + ".txt";
    if (ParallelDescriptor::IOProcessor()) {
        std::ofstream file(fname);
        // x = 0 .. 5 and y = 0 .. 5 over a 0 .. 6 domain; h = 10 x + y
        file << "6\n6\n";
        for (int i = 0; i < 6; ++i) { file << i << "\n"; }
        for (int j = 0; j < 6; ++j) { file << j << "\n"; }
        for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) { file << 10*i + j << "\n"; }
        }
    }
    ParallelDescriptor::Barrier();

    const Box domain(IntVect(0,0,0), IntVect(5,5,0));
    const RealBox rb({Real(0.), Real(0.), Real(0.)},
                     {Real(6.), Real(6.), Real(1.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {1, 1, 0});
    const Box nodes = convert(domain, IntVect(1, 1, 0));
    FArrayBox heights(nodes, 1);
    ProblemBase problem;
    problem.read_custom_terrain(fname, false, geom, heights, 0.0);

    FArrayBox host_heights(nodes, 1, The_Pinned_Arena());
    Gpu::copy(Gpu::deviceToHost, heights.dataPtr(), heights.dataPtr() + heights.size(),
              host_heights.dataPtr());
    Gpu::streamSynchronize();
    const auto h = host_heights.const_array();
    for (int m = 0; m <= 6; ++m) {
        EXPECT_EQ(h(6,m,0), h(0,m,0)) << "x faces, j = " << m;
        EXPECT_EQ(h(m,6,0), h(m,0,0)) << "y faces, i = " << m;
    }

    ParallelDescriptor::Barrier();
    if (ParallelDescriptor::IOProcessor()) { std::filesystem::remove(fname); }
}

namespace {

// The immersed terrain surface at the points (x[n], y) and (x[n] + shift, y), at height z
// (at namespace scope: nvcc rejects a device lambda in a TEST body)
Vector<Real>
terrain_if_pairs (const TerrainIF& tif, const Vector<Real>& x, Real shift, Real y, Real z)
{
    const int n = static_cast<int>(x.size());
    Gpu::DeviceVector<Real> d_x(n), d_out(2*n);
    Gpu::copy(Gpu::hostToDevice, x.begin(), x.end(), d_x.begin());
    const Real* px = d_x.data();
    Real* pout = d_out.data();
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (int m) {
        pout[2*m  ] = tif(px[m]        , y, z);
        pout[2*m+1] = tif(px[m] + shift, y, z);
    });
    Vector<Real> out(2*n);
    Gpu::copy(Gpu::deviceToHost, d_out.begin(), d_out.end(), out.begin());
    return out;
}

// Values of a cropped terrain IF at one in-table point and two points outside its local slab.
// Keep the device lambda at namespace scope: nvcc rejects one in a TEST body.
Vector<Real>
cropped_terrain_if_values (const TerrainIF& tif)
{
    Gpu::DeviceVector<Real> result(3);
    Real* out = result.data();
    ParallelFor(3, [=] AMREX_GPU_DEVICE (int n) {
        if (n == 0) { out[n] = tif(45.5, 35.5, 2.0); }
        if (n == 1) { out[n] = tif(20.5, 35.5, 2.0); }
        if (n == 2) { out[n] = tif(45.5, 60.5, 2.0); }
    });
    Vector<Real> host(3);
    Gpu::copy(Gpu::deviceToHost, result.begin(), result.end(), host.begin());
    return host;
}

// Values of a computational-height terrain IF below and above its roof.  As above, the device
// lambda must not live in a TEST body for CUDA compilation.
Vector<Real>
computational_height_terrain_if_values (const TerrainIF& tif)
{
    Gpu::DeviceVector<Real> result(2);
    Real* out = result.data();
    ParallelFor(2, [=] AMREX_GPU_DEVICE (int n) {
        out[n] = tif(Real(1.5), Real(1.5), n == 0 ? Real(1.5) : Real(2.0));
    });
    Vector<Real> host(2);
    Gpu::copy(Gpu::deviceToHost, result.begin(), result.end(), host.begin());
    return host;
}

} // namespace

// The immersed terrain is built from cells and faces that straddle the domain faces.  In a
// periodic direction the implicit function must see the same surface on both sides of a face:
// it used to hold the edge height beyond each face, so the two copies of a periodic face got
// different fluid fractions (7.5e-6 apart in ImmersedForcing_Terrain).
TEST(TerrainFileChecks, PeriodicTerrainIFIsTheSameAcrossThePeriodicFaces)
{
    const std::string fname = erf_gtest_temp_path("erf_unit_periodic_terrain_if").string() + ".txt";
    if (ParallelDescriptor::IOProcessor()) {
        std::ofstream file(fname);
        // x = 0 .. 5 and y = 0 .. 5 over a 0 .. 6 domain; h = 0.1 x (x - 6) + 0.05 y, which
        // differs on the two sides of x = 0
        file << "6\n6\n";
        for (int i = 0; i < 6; ++i) { file << i << "\n"; }
        for (int j = 0; j < 6; ++j) { file << j << "\n"; }
        for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) { file << Real(0.1)*i*(i-6) + Real(0.05)*j + 2 << "\n"; }
        }
    }
    ParallelDescriptor::Barrier();

    const Box domain(IntVect(0,0,0), IntVect(5,5,5));
    const RealBox rb({Real(0.), Real(0.), Real(0.)}, {Real(6.), Real(6.), Real(6.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {1, 1, 0});
    Box nodes = surroundingNodes(domain); nodes.grow(3);
    FArrayBox heights(makeSlab(nodes, 2, 0), 1);
    ProblemBase problem;
    problem.read_custom_terrain(fname, false, geom, heights, 0.0);

    Gpu::DeviceVector<Real> dz(6, Real(1.));
    // Points within a cell of the faces x = 0 and x = 6, and their periodic images
    const Vector<Real> x{Real(-0.75), Real(-0.25), Real(0.), Real(0.25), Real(0.75)};
    const TerrainIF wrapped(heights, geom, dz, true);
    const TerrainIF clamped(heights, geom, dz, false);
    const Vector<Real> w = terrain_if_pairs(wrapped, x, Real(6.), Real(2.5), Real(1.5));
    const Vector<Real> c = terrain_if_pairs(clamped, x, Real(6.), Real(2.5), Real(1.5));
    bool clamped_differs = false;
    for (int m = 0; m < static_cast<int>(x.size()); ++m) {
        EXPECT_NEAR(w[2*m], w[2*m+1], Real(1.e3)*tol) << "x = " << x[m];
        if (std::abs(c[2*m] - c[2*m+1]) > Real(1.e-3)) { clamped_differs = true; }
    }
    // The comparison would pass trivially if this surface had no slope at the faces
    EXPECT_TRUE(clamped_differs);

    ParallelDescriptor::Barrier();
    if (ParallelDescriptor::IOProcessor()) { std::filesystem::remove(fname); }
}

// A local buildings slab uses global grid indices but does not allocate the rest of the domain.
// TerrainIF must interpolate within that slab and return a zero-height surface elsewhere without
// dereferencing beyond the cropped FArrayBox.
TEST(TerrainFileChecks, CroppedTerrainIFIsZeroOutsideItsData)
{
    const Box domain(IntVect(0,0,0), IntVect(99,79,9));
    const RealBox rb({Real(0.), Real(0.), Real(0.)},
                     {Real(100.), Real(80.), Real(10.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    const Box local_nodes(IntVect(39,29,0), IntVect(51,41,0));
    FArrayBox heights(local_nodes, 1);
    heights.setVal<RunOn::Gpu>(Real(0.));
    const Box building_nodes(IntVect(40,30,0), IntVect(50,40,0));
    heights.setVal<RunOn::Gpu>(Real(4.), building_nodes, 0, 1);

    Gpu::DeviceVector<Real> dz(domain.length(2), Real(1.));
    const TerrainIF local(heights, geom, dz, false, true, false, true);
    const Vector<Real> host = cropped_terrain_if_values(local);
    // Outside the slab the surface is a small offset below the domain: 1e-4 of the smallest cell
    // side, or 4x GeometryShop's roundoff (16 eps times the coordinate size 100+80+10) where that
    // is larger, as it is in single precision.
    const Real offset = std::max(Real(1.e-4),
                                 Real(64.)*std::numeric_limits<Real>::epsilon()*Real(190.));
    EXPECT_NEAR(host[0], Real(2.), tol);
    EXPECT_NEAR(host[1], -(Real(2.) + offset), tol);
    EXPECT_NEAR(host[2], -(Real(2.) + offset), tol);
}

// Zero is part of the body under EB2's sign convention. Therefore a zero-height roof on
// the bottom domain face is not all regular: it makes every horizontal EB build box a cut
// box. This is catastrophic when the full fine domain is much larger than its refinement
// patch. No-building columns must instead place the implicit surface just below the domain.
TEST(TerrainFileChecks, ZeroHeightBuildingMapBuildsAnAllRegularEBLevel)
{
    const Box domain(IntVect(0,0,0), IntVect(99,79,9));
    const RealBox rb({Real(0.), Real(0.), Real(0.)},
                     {Real(100.), Real(80.), Real(10.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    FArrayBox heights(Box(IntVect(39,29,0), IntVect(51,41,0)), 1);
    heights.setVal<RunOn::Gpu>(Real(0.));
    Gpu::DeviceVector<Real> dz(domain.length(2), Real(1.));

    const TerrainIF local(heights, geom, dz, false, true, false, true);
    auto shop = EB2::makeShop(local);
    EB2::Build(shop, geom, 0, 0, 4, false);
    auto* index_space = &EB2::IndexSpace::top();
    const EB2::Level& level = index_space->getLevel(geom);
    EXPECT_TRUE(level.isAllRegular());
    EXPECT_TRUE(level.boxArray().empty());
    EB2::IndexSpace::erase(index_space);
}

// A zero height is no building only for the building path. EB terrain at the lower domain
// boundary must retain its wall rather than being moved below the domain.
TEST(TerrainFileChecks, ZeroHeightTerrainAtDomainBottomRemainsAnEBWall)
{
    const Box domain(IntVect(0,0,0), IntVect(7,7,3));
    const RealBox rb({Real(0.), Real(0.), Real(0.)},
                     {Real(8.), Real(8.), Real(4.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    FArrayBox heights(makeSlab(surroundingNodes(domain), 2, 0), 1);
    heights.setVal<RunOn::Gpu>(Real(0.));
    Gpu::DeviceVector<Real> dz(domain.length(2), Real(1.));

    const TerrainIF terrain(heights, geom, dz);
    auto shop = EB2::makeShop(terrain);
    EB2::Build(shop, geom, 0, 0, 4, false);
    auto* index_space = &EB2::IndexSpace::top();
    const EB2::Level& level = index_space->getLevel(geom);
    EXPECT_FALSE(level.isAllRegular());
    EXPECT_FALSE(level.boxArray().empty());
    EB2::IndexSpace::erase(index_space);
}

// A roof that has already been inverted through z_phys is expressed in ERF's
// computational coordinate. TerrainIF must compare it directly with the EB query z;
// the unrelated physical layer thicknesses must not remap either value a second time.
TEST(TerrainFileChecks, ComputationalHeightTerrainIFUsesQueryCoordinateDirectly)
{
    const Box domain(IntVect(0,0,0), IntVect(3,3,3));
    const RealBox rb({Real(0.), Real(0.), Real(0.)},
                     {Real(4.), Real(4.), Real(4.)});
    const Geometry geom(domain, rb, CoordSys::cartesian, {0, 0, 0});
    FArrayBox roof(makeSlab(surroundingNodes(domain), 2, 0), 1);
    roof.setVal<RunOn::Gpu>(Real(1.75));

    // If TerrainIF applied this stretch, z=1.5 would map to 6 and be outside.
    Gpu::DeviceVector<Real> physical_dz(domain.length(2), Real(4.));
    const TerrainIF mapped(roof, geom, physical_dz, false, false, true);
    const Vector<Real> host = computational_height_terrain_if_values(mapped);
    EXPECT_NEAR(host[0], Real(0.25), tol);
    EXPECT_NEAR(host[1], Real(-0.25), tol);
}
