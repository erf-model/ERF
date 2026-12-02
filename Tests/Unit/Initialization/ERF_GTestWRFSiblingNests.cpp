#include <algorithm>
#include <cmath>

#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>

#include <gtest/gtest.h>

#include <ERF_Constants.H>
#include <ERF_NodalReconstruction.H>
#include <ERF_ReadFromWRFInput.H>

namespace {

using namespace amrex;

// Exact bilinear manufactured surface heights for two disjoint sibling nests.
Real z_nest0 (int i, int j)
{
    const Real x = static_cast<Real>(i - 10);
    const Real y = static_cast<Real>(j - 20);
    return Real(120.0) + Real(3.0) * x - Real(2.0) * y + Real(0.25) * x * y;
}

Real z_nest1 (int i, int j)
{
    const Real x = static_cast<Real>(i - 26);
    const Real y = static_cast<Real>(j - 8);
    return Real(450.0) - Real(4.0) * x + Real(5.0) * y - Real(0.125) * x * y;
}

FArrayBox copy_to_host (const FArrayBox& dev_fab)
{
    FArrayBox host(dev_fab.box(), dev_fab.nComp(), The_Pinned_Arena());
    Gpu::dtoh_memcpy(host.dataPtr(), dev_fab.dataPtr(), host.nBytes());
    Gpu::streamSynchronize();
    return host;
}

} // namespace

TEST(WRFSiblingNests, SubdomainFillBoxDisjointSplitAndTouching)
{
    const Box nest0(IntVect(10, 20, 0), IntVect(17, 25, 7));
    const Box nest1(IntVect(26,  8, 0), IntVect(33, 13, 7));

    // Box wholly inside nest0 keeps its full grown region (including lateral ghosts).
    const Box split0(IntVect(10, 20, 0), IntVect(13, 25, 7));
    const Box gbx_split0 = amrex::grow(split0, IntVect(2, 2, 0));
    EXPECT_EQ(erf_wrfinput::subdomain_fill_box(gbx_split0, split0, nest0), gbx_split0);

    // Box in nest1 is skipped completely when filling nest0.
    const Box gbx_nest1 = amrex::grow(nest1, IntVect(2, 2, 0));
    EXPECT_FALSE(erf_wrfinput::subdomain_fill_box(gbx_nest1, nest1, nest0).ok());

    // Touching sibling nests merged into one AMReX box clip strictly at the interior seam.
    const Box left_nest (IntVect(10, 10, 0), IntVect(17, 17, 7));
    const Box right_nest(IntVect(18, 10, 0), IntVect(25, 17, 7));
    const Box merged    (IntVect(10, 10, 0), IntVect(25, 17, 7));
    const Box gbx_merged = amrex::grow(merged, IntVect(2, 2, 0));

    const Box fill_left  = erf_wrfinput::subdomain_fill_box(gbx_merged, merged, left_nest);
    const Box fill_right = erf_wrfinput::subdomain_fill_box(gbx_merged, merged, right_nest);
    EXPECT_EQ(fill_left,  Box(IntVect( 8, 8, 0), IntVect(17, 19, 7)));
    EXPECT_EQ(fill_right, Box(IntVect(18, 8, 0), IntVect(27, 19, 7)));
    EXPECT_FALSE((fill_left & fill_right).ok());

    // A tile strictly on the right side of a merged box produces an empty fill box for left_nest.
    const Box right_tile(IntVect(20, 10, 0), IntVect(25, 17, 7));
    EXPECT_FALSE(erf_wrfinput::subdomain_fill_box(right_tile, merged, left_nest).ok());
}

TEST(WRFSiblingNests, FillNodalLevelFromSliceTwoDisjointSiblingNests)
{
    const Box nest0(IntVect(10, 20, 0), IntVect(17, 25, 5));
    const Box nest1(IntVect(26,  8, 0), IntVect(33, 13, 5));

    BoxList bl;
    bl.push_back(nest0);
    bl.push_back(nest1);
    BoxArray ba(bl);
    ba.maxSize(IntVect(4, 4, 8));
    DistributionMapping dm(ba);

    const BoxArray ba_nd = amrex::convert(ba, IntVect(1, 1, 1));
    MultiFab z_phys_nd(ba_nd, dm, 1, IntVect(1, 1, 0));
    z_phys_nd.setVal(Real(-999.0));

    auto make_nodal_slice = [] (const Box& sub, auto&& fn) {
        Box nd = amrex::makeSlab(amrex::surroundingNodes(sub), 2, 0);
        FArrayBox fab(nd, 1, The_Managed_Arena());
        const auto a = fab.array();
        const Dim3 lo = lbound(nd);
        const Dim3 hi = ubound(nd);
        for (int j = lo.y; j <= hi.y; ++j) {
            for (int i = lo.x; i <= hi.x; ++i) {
                a(i, j, 0) = fn(i, j);
            }
        }
        return fab;
    };

    const FArrayBox slice0 = make_nodal_slice(nest0, z_nest0);
    const FArrayBox slice1 = make_nodal_slice(nest1, z_nest1);

    fill_nodal_level_from_slice(z_phys_nd, 0, slice0);
    fill_nodal_level_from_slice(z_phys_nd, 0, slice1);

    const Box nd0 = amrex::surroundingNodes(nest0);
    const Box nd1 = amrex::surroundingNodes(nest1);

    for (MFIter mfi(z_phys_nd, false); mfi.isValid(); ++mfi) {
        const Box vbx = mfi.validbox();
        const Box gbx = mfi.fabbox();
        const bool is_nest0 = nd0.contains(vbx);
        const bool is_nest1 = nd1.contains(vbx);
        ASSERT_TRUE(is_nest0 != is_nest1);

        const Box& nd_sub = is_nest0 ? nd0 : nd1;
        const FArrayBox host = copy_to_host(z_phys_nd[mfi]);
        const auto a = host.const_array();
        const Dim3 lo = lbound(gbx);
        const Dim3 hi = ubound(gbx);
        for (int j = lo.y; j <= hi.y; ++j) {
            for (int i = lo.x; i <= hi.x; ++i) {
                const int ii = std::clamp(i, nd_sub.smallEnd(0), nd_sub.bigEnd(0));
                const int jj = std::clamp(j, nd_sub.smallEnd(1), nd_sub.bigEnd(1));
                const Real expected = is_nest0 ? z_nest0(ii, jj) : z_nest1(ii, jj);
                EXPECT_NEAR(a(i, j, 0), expected, Real(1.0e-12))
                    << "Mismatch at (" << i << "," << j << ") in nest " << (is_nest0 ? 0 : 1);
            }
        }
    }
}

#ifdef ERF_USE_NETCDF
TEST(WRFSiblingNests, InitTerrainFromWrfinputReconstructTwoDisjointSiblingNests)
{
    const Box domain(IntVect(0, 0, 0), IntVect(47, 47, 7));
    RealBox rb({Real(0.0), Real(0.0), Real(0.0)}, {Real(48000.0), Real(48000.0), Real(800.0)});
    Array<int, AMREX_SPACEDIM> is_per{0, 0, 0};
    Geometry geom(domain, rb, CoordSys::cartesian, is_per);

    const Box nest0(IntVect(10, 20, 0), IntVect(17, 25, 7));
    const Box nest1(IntVect(26,  8, 0), IntVect(33, 13, 7));

    BoxList bl;
    bl.push_back(nest0);
    bl.push_back(nest1);
    BoxArray ba(bl);
    ba.maxSize(IntVect(4, 4, 8));
    DistributionMapping dm(ba);

    const BoxArray ba_w  = amrex::convert(ba, IntVect(0, 0, 1));
    const BoxArray ba_nd = amrex::convert(ba, IntVect(1, 1, 1));

    MultiFab mf_PH (ba_w,  dm, 1, IntVect(2, 2, 0));
    MultiFab mf_PHB(ba_w,  dm, 1, IntVect(2, 2, 0));
    MultiFab z_phys_nd(ba_nd, dm, 1, IntVect(1, 1, 1));
    mf_PH.setVal(Real(0.0));
    z_phys_nd.setVal(Real(-999.0));

    const Real z_top = Real(2000.0);
    const int nz = domain.length(2);

    // Populate exact 4-node-averaged WRF z-faces on each sibling nest from its bilinear surface.
    for (MFIter mfi(mf_PHB, false); mfi.isValid(); ++mfi) {
        const Box vbx = mfi.validbox();
        const Box gbx = mfi.fabbox();
        const bool is_nest0 = amrex::convert(nest0, IntVect(0, 0, 1)).contains(vbx);
        const bool is_nest1 = amrex::convert(nest1, IntVect(0, 0, 1)).contains(vbx);
        ASSERT_TRUE(is_nest0 != is_nest1);
        const Box& sub = is_nest0 ? nest0 : nest1;
        const int ilo = sub.smallEnd(0); const int ihi = sub.bigEnd(0);
        const int jlo = sub.smallEnd(1); const int jhi = sub.bigEnd(1);

        FArrayBox host(gbx, 1, The_Pinned_Arena());
        const auto a = host.array();
        const Dim3 lo = lbound(gbx);
        const Dim3 hi = ubound(gbx);
        for (int k = lo.z; k <= hi.z; ++k) {
            const Real frac = static_cast<Real>(k) / static_cast<Real>(nz);
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    const int ci = std::clamp(i, ilo, ihi);
                    const int cj = std::clamp(j, jlo, jhi);
                    auto eval = [&] (int ni, int nj) {
                        return is_nest0 ? z_nest0(ni, nj) : z_nest1(ni, nj);
                    };
                    const Real z_sfc = Real(0.25) * (eval(ci, cj)     + eval(ci + 1, cj) +
                                                     eval(ci, cj + 1) + eval(ci + 1, cj + 1));
                    const Real z_val = z_sfc + frac * (z_top - z_sfc);
                    a(i, j, k) = CONST_GRAV * z_val;
                }
            }
        }
        Gpu::htod_memcpy(mf_PHB[mfi].dataPtr(), host.dataPtr(), host.nBytes());
        Gpu::streamSynchronize();
    }

    init_terrain_from_wrfinput(1, geom, z_top, nest0, &z_phys_nd, mf_PH, mf_PHB, false);
    init_terrain_from_wrfinput(1, geom, z_top, nest1, &z_phys_nd, mf_PH, mf_PHB, false);
    z_phys_nd.FillBoundary(geom.periodicity());

    // Exact de-averaging must recover every WRF z-face height on BOTH sibling nests to round-off.
    const Box nd0 = amrex::surroundingNodes(nest0);
    const Box nd1 = amrex::surroundingNodes(nest1);
    for (MFIter mfi(mf_PHB, false); mfi.isValid(); ++mfi) {
        const Box vbx = mfi.validbox();
        const bool is_nest0 = amrex::convert(nest0, IntVect(0, 0, 1)).contains(vbx);
        const bool is_nest1 = amrex::convert(nest1, IntVect(0, 0, 1)).contains(vbx);
        ASSERT_TRUE(is_nest0 != is_nest1);

        const FArrayBox host_phb = copy_to_host(mf_PHB[mfi]);
        const FArrayBox host_z   = copy_to_host(z_phys_nd[mfi]);
        const auto phb = host_phb.const_array();
        const auto z   = host_z.const_array();

        const Dim3 lo = lbound(vbx);
        const Dim3 hi = ubound(vbx);
        for (int j = lo.y; j <= hi.y; ++j) {
            for (int i = lo.x; i <= hi.x; ++i) {
                const Real z_wrf = phb(i, j, 0) / CONST_GRAV;
                const Real z_avg = Real(0.25) * (z(i, j, 0)     + z(i + 1, j, 0) +
                                                 z(i, j + 1, 0) + z(i + 1, j + 1, 0));
                EXPECT_NEAR(z_avg, z_wrf, Real(1.0e-10))
                    << "avg4 mismatch at (" << i << "," << j << ") in nest " << (is_nest0 ? 0 : 1);
            }
        }

        // Also check lateral ghost nodes remain within their own nest's surface range (no cross-nest overwrite).
        const Box gbx = host_z.box();
        const Box& nd_sub = is_nest0 ? nd0 : nd1;
        const Real expected_min = is_nest0 ? Real(100.0) : Real(400.0);
        const Real expected_max = is_nest0 ? Real(200.0) : Real(500.0);
        for (int j = gbx.smallEnd(1); j <= gbx.bigEnd(1); ++j) {
            for (int i = gbx.smallEnd(0); i <= gbx.bigEnd(0); ++i) {
                if (i >= nd_sub.smallEnd(0) - 1 && i <= nd_sub.bigEnd(0) + 1 &&
                    j >= nd_sub.smallEnd(1) - 1 && j <= nd_sub.bigEnd(1) + 1) {
                    EXPECT_GE(z(i, j, 0), expected_min);
                    EXPECT_LE(z(i, j, 0), expected_max);
                }
            }
        }
    }
}

TEST(WRFSiblingNests, InitTerrainFromWrfinputAvgFacesTwoDisjointSiblingNests)
{
    const Box domain(IntVect(0, 0, 0), IntVect(47, 47, 5));
    RealBox rb({Real(0.0), Real(0.0), Real(0.0)}, {Real(48000.0), Real(48000.0), Real(1000.0)});
    Array<int, AMREX_SPACEDIM> is_per{0, 0, 0};
    Geometry geom(domain, rb, CoordSys::cartesian, is_per);

    const Box nest0(IntVect(10, 20, 0), IntVect(17, 25, 5));
    const Box nest1(IntVect(26,  8, 0), IntVect(33, 13, 5));

    BoxList bl;
    bl.push_back(nest0);
    bl.push_back(nest1);
    BoxArray ba(bl);
    ba.maxSize(IntVect(4, 4, 6));
    DistributionMapping dm(ba);

    const BoxArray ba_w  = amrex::convert(ba, IntVect(0, 0, 1));
    const BoxArray ba_nd = amrex::convert(ba, IntVect(1, 1, 1));

    MultiFab mf_PH (ba_w,  dm, 1, IntVect(2, 2, 0));
    MultiFab mf_PHB(ba_w,  dm, 1, IntVect(2, 2, 0));
    MultiFab z_phys_nd(ba_nd, dm, 1, IntVect(1, 1, 1));
    mf_PH.setVal(Real(0.0));
    z_phys_nd.setVal(Real(-999.0));

    // Horizontally constant but distinct elevations on each nest: exact for avg_grid_faces_to_nodes = true.
    const Real z0_sfc = Real(150.0);
    const Real z1_sfc = Real(450.0);
    const Real z_top  = Real(1650.0);
    const int nz = domain.length(2);

    for (MFIter mfi(mf_PHB, false); mfi.isValid(); ++mfi) {
        const Box vbx = mfi.validbox();
        const Box gbx = mfi.fabbox();
        const bool is_nest0 = amrex::convert(nest0, IntVect(0, 0, 1)).contains(vbx);
        const Real z_sfc = is_nest0 ? z0_sfc : z1_sfc;

        FArrayBox host(gbx, 1, The_Pinned_Arena());
        const auto a = host.array();
        const Dim3 lo = lbound(gbx);
        const Dim3 hi = ubound(gbx);
        for (int k = lo.z; k <= hi.z; ++k) {
            const Real z_val = z_sfc + (static_cast<Real>(k) / static_cast<Real>(nz)) * (z_top - z_sfc);
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    a(i, j, k) = CONST_GRAV * z_val;
                }
            }
        }
        Gpu::htod_memcpy(mf_PHB[mfi].dataPtr(), host.dataPtr(), host.nBytes());
        Gpu::streamSynchronize();
    }

    init_terrain_from_wrfinput(1, geom, z_top, nest0, &z_phys_nd, mf_PH, mf_PHB, true);
    init_terrain_from_wrfinput(1, geom, z_top, nest1, &z_phys_nd, mf_PH, mf_PHB, true);
    z_phys_nd.FillBoundary(geom.periodicity());

    const Box nd0 = amrex::surroundingNodes(nest0);
    for (MFIter mfi(z_phys_nd, false); mfi.isValid(); ++mfi) {
        const Box vbx = mfi.validbox();
        const Box gbx = mfi.fabbox();
        const bool is_nest0 = nd0.contains(vbx);
        const Real z_sfc = is_nest0 ? z0_sfc : z1_sfc;
        const Real dz = (z_top - z_sfc) / static_cast<Real>(nz);

        const FArrayBox host = copy_to_host(z_phys_nd[mfi]);
        const auto z = host.const_array();
        const Dim3 lo = lbound(gbx);
        const Dim3 hi = ubound(gbx);
        for (int k = lo.z; k <= hi.z; ++k) {
            const Real expected = z_sfc + static_cast<Real>(k) * dz;
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    EXPECT_NEAR(z(i, j, k), expected, Real(1.0e-10))
                        << "avg_faces mismatch at (" << i << "," << j << "," << k << ") in nest "
                        << (is_nest0 ? 0 : 1);
                }
            }
        }
    }
}
#endif // ERF_USE_NETCDF
