#include <AMReX_BoxArray.H>
#include <AMReX_BoxList.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <gtest/gtest.h>

#include "ERF_PlaneAverage.H"

// Motivation: PlaneAverage built its owner mask on boxes grown by the ghost cells it includes
// in the averaging direction.  A box that sits on another box in z had its first plane covered
// by the ghost cell of the box below, which then owned it, but each box sums only its valid
// cells, so that plane was counted by no box.  Its average was copied from the plane below, so
// the subsidence, nudging and SAM profiles were wrong wherever the grids were split in z.

using namespace amrex;

namespace {

constexpr int nx = 16;
constexpr int ny = 8;
constexpr int nz = 8;

// A value that depends on the index only.  Its average over a plane is exact in single
// precision as well: the mean of 2i over i < nx is nx-1, and of j over j < ny is (ny-1)/2.
Real
cell_value (int i, int j, int k)
{
    return Real(100.)*k + Real(2.)*i + j;
}

Real
plane_mean (int k)
{
    return Real(100.)*k + Real(nx-1) + Real(0.5)*Real(ny-1);
}

// Ghost cells hold a value far from any valid one; only those beyond the domain in z, which
// the average includes, get the formula
constexpr Real junk = Real(1.0e6);

Geometry
make_geom ()
{
    const Box domain(IntVect(0,0,0), IntVect(nx-1,ny-1,nz-1));
    const RealBox rb(Real(0.), Real(0.), Real(0.), Real(160.), Real(80.), Real(80.));
    return Geometry(domain, rb, CoordSys::cartesian, {1, 1, 0});
}

MultiFab
make_field (const BoxArray& ba, const Box& domain)
{
    MultiFab mf(ba, DistributionMapping(ba), 1, IntVect(2,2,1));
    mf.setVal(junk);
    const int klo = domain.smallEnd(2);
    const int khi = domain.bigEnd(2);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        Box bx = mfi.validbox();
        if (bx.smallEnd(2) == klo) { bx.growLo(2, 1); }
        if (bx.bigEnd(2)   == khi) { bx.growHi(2, 1); }
        auto a = mf.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i,j,k) = Real(100.)*k + Real(2.)*i + j;
        });
    }
    return mf;
}

// Average over z with one ghost plane at each end; ind 0 is the plane below the domain
void
check_profile (const BoxArray& ba, int klo, int khi)
{
    const Geometry geom = make_geom();
    const Box domain = amrex::convert(geom.Domain(), ba.ixType());
    MultiFab mf = make_field(ba, domain);

    PlaneAverage pa(&mf, geom, 2, IntVect(0,0,1));
    pa();

    EXPECT_EQ(pa.ncell_line(), khi - klo + 3);
    EXPECT_EQ(pa.ncell_plane(), nx*ny);
    const auto& avg = pa.line_average();
    for (int k = klo-1; k <= khi+1; ++k) {
        EXPECT_EQ(avg[k-klo+1], plane_mean(k)) << "k = " << k;
    }
}

} // namespace

// Full columns: every plane, the two ghost planes included, has the exact mean
TEST(PlaneAverage, FullColumns)
{
    BoxList bl;
    bl.push_back(Box(IntVect(0, 0, 0), IntVect(7, ny-1, nz-1)));
    bl.push_back(Box(IntVect(8, 0, 0), IntVect(nx-1, ny-1, nz-1)));
    check_profile(BoxArray(bl), 0, nz-1);
}

// Boxes stacked in z, split differently on either side of x = 8: the first plane of each box
// that sits on another (k = 3, 4 and 6) is counted, once
TEST(PlaneAverage, BoxesStackedInZ)
{
    BoxList bl;
    bl.push_back(Box(IntVect(0, 0, 0), IntVect(7, ny-1, 2)));
    bl.push_back(Box(IntVect(0, 0, 3), IntVect(7, ny-1, 5)));
    bl.push_back(Box(IntVect(0, 0, 6), IntVect(7, ny-1, nz-1)));
    bl.push_back(Box(IntVect(8, 0, 0), IntVect(nx-1, ny-1, 3)));
    bl.push_back(Box(IntVect(8, 0, 4), IntVect(nx-1, ny-1, nz-1)));
    check_profile(BoxArray(bl), 0, nz-1);
}

// The same on z faces: the face two stacked boxes share is counted once
TEST(PlaneAverage, FacesOfBoxesStackedInZ)
{
    BoxList bl;
    bl.push_back(Box(IntVect(0, 0, 0), IntVect(nx-1, ny-1, 2)));
    bl.push_back(Box(IntVect(0, 0, 3), IntVect(nx-1, ny-1, 5)));
    bl.push_back(Box(IntVect(0, 0, 6), IntVect(nx-1, ny-1, nz-1)));
    check_profile(amrex::convert(BoxArray(bl), IntVect(0, 0, 1)), 0, nz);
}
