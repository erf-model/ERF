#include <algorithm>
#include <cmath>
#include <limits>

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
#include <ERF_WRFNestHierarchy.H>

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

    init_terrain_from_wrfinput(1, geom, z_top, nest0, &z_phys_nd, mf_PH, mf_PHB, NodalTerrainReconstruction::Exact);
    init_terrain_from_wrfinput(1, geom, z_top, nest1, &z_phys_nd, mf_PH, mf_PHB, NodalTerrainReconstruction::Exact);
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
                // Heights reach 500 m and the de-averaging sweeps a row of about ten nodes, each
                // step a few roundings of that size; 32 eps of 500 m (1.9e-3 m in float, 3.6e-12 m
                // in double) is still far below the 1.5 m error of direct interpolation.
                const Real tol = std::max(Real(1.0e-10),
                                          Real(32) * std::numeric_limits<Real>::epsilon() * Real(500.0));
                EXPECT_NEAR(z_avg, z_wrf, tol)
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

    // Horizontally constant but distinct elevations on each nest: exact for terrain_reconstruction = average.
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

    init_terrain_from_wrfinput(1, geom, z_top, nest0, &z_phys_nd, mf_PH, mf_PHB, NodalTerrainReconstruction::Average);
    init_terrain_from_wrfinput(1, geom, z_top, nest1, &z_phys_nd, mf_PH, mf_PHB, NodalTerrainReconstruction::Average);
    z_phys_nd.FillBoundary(geom.periodicity());

    // Heights up to z_top pass through g z / g and a linear interpolation in k, a few roundings
    // of up to 1650 m; 8 eps of z_top is 1.6e-3 m in float and 2.9e-12 m in double, far below
    // the 300 m between the two nests' surfaces.
    const Real tol = std::max(Real(1.0e-10), Real(8) * std::numeric_limits<Real>::epsilon() * z_top);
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
                    EXPECT_NEAR(z(i, j, k), expected, tol)
                        << "avg_faces mismatch at (" << i << "," << j << "," << k << ") in nest "
                        << (is_nest0 ? 0 : 1);
                }
            }
        }
    }
}
#endif // ERF_USE_NETCDF

namespace {

erf_wrf_nest::WRFNestFileMeta make_meta (
    const std::string& path, int lev, int idx,
    int nx, int ny, int nz,
    int is0, int js0, int ratio, double dx,
    bool has_gid, int gid, bool has_pid, int pid,
    bool has_t = true, double t = 0.0, const std::string& date = "2024-08-05_12:00:00")
{
    erf_wrf_nest::WRFNestFileMeta m;
    m.path = path; m.level = lev; m.file_index = idx;
    m.nx = nx; m.ny = ny; m.nz = nz;
    m.i_parent_start = is0; m.j_parent_start = js0; m.parent_grid_ratio = ratio;
    m.dx = dx; m.dy = dx;
    m.has_grid_id = has_gid; m.grid_id = gid;
    m.has_parent_id = has_pid; m.parent_id = pid;
    m.has_start_time = has_t; m.start_time = t; m.start_date = date;
    return m;
}

} // namespace

TEST(WRFSiblingNests, MultiParentHierarchyResolutionAndReordering)
{
    using namespace erf_wrf_nest;
    const auto d01 = make_meta("wrfinput_d01", 0, 0, 16, 16, 12, 0, 0, 1, 3000.0, true, 1, false, 0);
    const auto d02 = make_meta("wrfinput_d02", 1, 0, 12, 12, 12, 1, 1, 2, 1500.0, true, 2, true, 1);
    const auto d03 = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 9, 9, 2, 1500.0, true, 3, true, 1);
    const auto d04 = make_meta("wrfinput_d04", 2, 0,  8,  8, 12, 2, 2, 2,  750.0, true, 4, true, 2);
    const auto d05 = make_meta("wrfinput_d05", 2, 1,  8,  8, 12, 2, 2, 2,  750.0, true, 5, true, 3);

    const std::vector<IntVect> rrs = {IntVect(2, 2, 1), IntVect(2, 2, 1)};
    WRFNestHierarchy h1, h2;
    std::string err;

    ASSERT_TRUE(build_wrf_nest_hierarchy({{d01}, {d02, d03}, {d04, d05}}, rrs, 12, h1, err)) << err;
    EXPECT_EQ(h1.levels[2][0].parent_index, 0);
    EXPECT_EQ(h1.levels[2][0].lo_x, 8);  // 2 * (2 + 2)
    EXPECT_EQ(h1.levels[2][0].lo_y, 8);
    EXPECT_EQ(h1.levels[2][0].hi_x, 15);
    EXPECT_EQ(h1.levels[2][0].ancestry, "1->2->4");

    EXPECT_EQ(h1.levels[2][1].parent_index, 1);
    EXPECT_EQ(h1.levels[2][1].lo_x, 40); // 2 * (18 + 2)
    EXPECT_EQ(h1.levels[2][1].lo_y, 40);
    EXPECT_EQ(h1.levels[2][1].hi_x, 47);
    EXPECT_EQ(h1.levels[2][1].ancestry, "1->3->5");

    // Reorder both level 1 and level 2: footprints & ancestries must be invariant.
    ASSERT_TRUE(build_wrf_nest_hierarchy({{d01}, {d03, d02}, {d05, d04}}, rrs, 12, h2, err)) << err;
    EXPECT_EQ(h2.levels[2][0].parent_index, 0); // d05 -> d03 (now index 0)
    EXPECT_EQ(h2.levels[2][0].lo_x, 40);
    EXPECT_EQ(h2.levels[2][0].ancestry, "1->3->5");
    EXPECT_EQ(h2.levels[2][1].parent_index, 1); // d04 -> d02 (now index 1)
    EXPECT_EQ(h2.levels[2][1].lo_x, 8);
    EXPECT_EQ(h2.levels[2][1].ancestry, "1->2->4");
}

TEST(WRFSiblingNests, HierarchyRejectsBadParentDuplicateIdSpacingAndVerticalMismatch)
{
    using namespace erf_wrf_nest;
    const auto d01 = make_meta("wrfinput_d01", 0, 0, 16, 16, 12, 0, 0, 1, 3000.0, true, 1, false, 0);
    const auto d02 = make_meta("wrfinput_d02", 1, 0, 12, 12, 12, 1, 1, 2, 1500.0, true, 2, true, 1);
    const std::vector<IntVect> rrs = {IntVect(2, 2, 1), IntVect(2, 2, 1)};
    WRFNestHierarchy h;
    std::string err;

    // Single-chain wrong PARENT_ID
    const auto bad_pid = make_meta("wrfinput_d04", 2, 0, 8, 8, 12, 2, 2, 2, 750.0, true, 4, true, 3);
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {d02}, {bad_pid}}, rrs, 12, h, err));
    EXPECT_NE(err.find("wrfinput_d04"), std::string::npos);
    EXPECT_NE(err.find("PARENT_ID = 3"), std::string::npos);

    // Duplicate GRID_ID
    const auto dup_gid = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 9, 9, 2, 1500.0, true, 2, true, 1);
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {d02, dup_gid}}, rrs, 12, h, err));
    EXPECT_NE(err.find("Duplicate WRF GRID_ID"), std::string::npos);

    // Inconsistent DX
    const auto bad_dx = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 9, 9, 2, 1000.0, true, 3, true, 1);
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {d02, bad_dx}}, rrs, 12, h, err));
    EXPECT_NE(err.find("DX"), std::string::npos);

    // Mismatched vertical eta count (pre-refined 24 layers vs root 12)
    const auto bad_nz = make_meta("wrfinput_d03", 1, 1, 12, 12, 24, 9, 9, 2, 1500.0, true, 3, true, 1);
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {d02, bad_nz}}, rrs, 12, h, err));
    EXPECT_NE(err.find("BOTTOM-TOP_GRID_DIMENSION"), std::string::npos);

    // ERF-only intermediate level beneath a WRF child
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {}, {bad_pid}}, rrs, 12, h, err));
    EXPECT_NE(err.find("parent level 1"), std::string::npos);
}

TEST(WRFSiblingNests, RejectsOverlappingFaceTouchingAndCornerTouchingAllowsNarrowGap)
{
    using namespace erf_wrf_nest;
    const auto d01 = make_meta("wrfinput_d01", 0, 0, 16, 16, 12, 0, 0, 1, 3000.0, true, 1, false, 0);
    const auto d02 = make_meta("wrfinput_d02", 1, 0, 12, 12, 12, 1, 1, 2, 1500.0, true, 2, true, 1); // (2..13, 2..13)
    const std::vector<IntVect> rrs = {IntVect(2, 2, 1)};
    WRFNestHierarchy h;
    std::string err;

    // Face-touching: d03 at (7,1) -> (14..25, 2..13)
    const auto d03_face = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 7, 1, 2, 1500.0, true, 3, true, 1);
    EXPECT_EQ(classify_sibling_contact(2, 2, 13, 13, 14, 2, 25, 13), SiblingContact::FaceTouching);
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {d02, d03_face}}, rrs, 12, h, err));
    EXPECT_NE(err.find("touch along a shared face"), std::string::npos);

    // Corner-touching: d03 at (7,7) -> (14..25, 14..25)
    const auto d03_corner = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 7, 7, 2, 1500.0, true, 3, true, 1);
    EXPECT_EQ(classify_sibling_contact(2, 2, 13, 13, 14, 14, 25, 25), SiblingContact::CornerTouching);
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {d02, d03_corner}}, rrs, 12, h, err));
    EXPECT_NE(err.find("touch at a shared corner node"), std::string::npos);

    // Overlapping: d03 at (6,1) -> (12..23, 2..13)
    const auto d03_ovl = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 6, 1, 2, 1500.0, true, 3, true, 1);
    EXPECT_EQ(classify_sibling_contact(2, 2, 13, 13, 12, 2, 23, 13), SiblingContact::Overlapping);
    EXPECT_FALSE(build_wrf_nest_hierarchy({{d01}, {d02, d03_ovl}}, rrs, 12, h, err));
    EXPECT_NE(err.find("overlap"), std::string::npos);

    // Narrow 1-parent-cell gap: d03 at (8,1) -> (16..27, 2..13)
    const auto d03_gap = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 8, 1, 2, 1500.0, true, 3, true, 1);
    EXPECT_EQ(classify_sibling_contact(2, 2, 13, 13, 16, 2, 27, 13), SiblingContact::Separated);
    EXPECT_TRUE(build_wrf_nest_hierarchy({{d01}, {d02, d03_gap}}, rrs, 12, h, err)) << err;
}

TEST(WRFSiblingNests, VerticalRefinementIndexConversionsExact)
{
    using namespace erf_wrf_nest;
    // 2 -> 2 vertical refinement across 3 levels (12 -> 24 -> 48)
    {
        const std::vector<IntVect> rrs = {IntVect(2, 2, 2), IntVect(2, 2, 2)};
        EXPECT_EQ(cumulative_vertical_ref_ratio(rrs, 0), 1);
        EXPECT_EQ(cumulative_vertical_ref_ratio(rrs, 1), 2);
        EXPECT_EQ(cumulative_vertical_ref_ratio(rrs, 2), 4);
        const auto pz = wrf_source_z_to_parent_z(0, 11, 2, 0, 23);
        EXPECT_EQ(pz, std::make_pair(0, 23));
        const auto cz = wrf_parent_z_to_child_z(pz.first, pz.second, 2);
        EXPECT_EQ(cz, std::make_pair(0, 47));
    }
    // 2 -> 1 (12 -> 24 -> 24)
    {
        const std::vector<IntVect> rrs = {IntVect(2, 2, 2), IntVect(2, 2, 1)};
        EXPECT_EQ(cumulative_vertical_ref_ratio(rrs, 2), 2);
        const auto pz = wrf_source_z_to_parent_z(0, 11, 2, 0, 23);
        const auto cz = wrf_parent_z_to_child_z(pz.first, pz.second, 1);
        EXPECT_EQ(cz, std::make_pair(0, 23));
    }
    // 1 -> 2 (12 -> 12 -> 24)
    {
        const std::vector<IntVect> rrs = {IntVect(2, 2, 1), IntVect(2, 2, 2)};
        EXPECT_EQ(cumulative_vertical_ref_ratio(rrs, 2), 2);
        const auto pz = wrf_source_z_to_parent_z(0, 11, 1, 0, 11);
        const auto cz = wrf_parent_z_to_child_z(pz.first, pz.second, 2);
        EXPECT_EQ(cz, std::make_pair(0, 23));
    }
    // Source file thicker than ERF domain (clips to parent domain)
    {
        const auto pz = wrf_source_z_to_parent_z(0, 15, 2, 0, 23);
        EXPECT_EQ(pz, std::make_pair(0, 23));
    }
}

TEST(WRFSiblingNests, NoahMPCheckpointManifestRoundTripReorderingAndFailClosed)
{
    using namespace erf_wrf_nest;
    NoahmpRestartEntry e0{0, -1, "Level_0.nc",   0,  0, 15, 15, 16, 16,  0,  0, 1, "1",    3000.0, 3000.0, 4, 4};
    NoahmpRestartEntry e1{1,  0, "Level_1_0.nc", 2,  2, 13, 13, 12, 12,  2,  2, 2, "1->2", 1500.0, 1500.0, 4, 4};
    NoahmpRestartEntry e2{1,  1, "Level_1_1.nc", 18, 18, 29, 29, 12, 12, 18, 18, 3, "1->3", 1500.0, 1500.0, 4, 4};

    const std::string text = format_noahmp_restart_manifest({e0, e1, e2});
    std::vector<NoahmpRestartEntry> parsed;
    std::string err;
    ASSERT_TRUE(parse_noahmp_restart_manifest(text, parsed, err)) << err;
    ASSERT_EQ(parsed.size(), 3u);

    // Reordered equal-size siblings at level 1 must map to swapped recorded slots [1, 0].
    NoahmpRestartEntry exp0 = e2; exp0.slot = 0; exp0.file = "Level_1_0.nc";
    NoahmpRestartEntry exp1 = e1; exp1.slot = 1; exp1.file = "Level_1_1.nc";
    std::vector<int> slots;
    std::vector<std::string> files;
    ASSERT_TRUE(match_noahmp_restart_level(1, {exp0, exp1}, parsed, slots, files, err)) << err;
    EXPECT_EQ(slots, (std::vector<int>{1, 0}));
    EXPECT_EQ(files, (std::vector<std::string>{"Level_1_1.nc", "Level_1_0.nc"}));

    // Missing level fails closed.
    EXPECT_FALSE(match_noahmp_restart_level(1, {exp0, exp1}, {e0}, slots, files, err));

    // Wrong ancestry on same footprint fails closed.
    NoahmpRestartEntry bad_anc = exp0;
    bad_anc.ancestry = "1->9";
    EXPECT_FALSE(match_noahmp_restart_level(1, {bad_anc, exp1}, parsed, slots, files, err));
    EXPECT_NE(err.find("ancestry"), std::string::npos);

    // Duplicate footprint in manifest fails closed.
    NoahmpRestartEntry dup = e1; dup.slot = 1; dup.file = "Level_1_1.nc";
    EXPECT_FALSE(match_noahmp_restart_level(1, {exp0, exp1}, {e0, e1, dup}, slots, files, err));
    EXPECT_NE(err.find("Duplicate"), std::string::npos);
}

TEST(WRFSiblingNests, NoahMPCroppedPatchManifestAndPayloadMetaValidation)
{
    using namespace erf_wrf_nest;

    // Idealized cropped patch: active footprint (2,2)..(3,5) [2x4] inside 4x4 setup payload.
    NoahmpRestartEntry cropped{1, -1, "Level_1.nc", 2, 2, 3, 5, 4, 4, 2, 2, -1, "", 125.0, 125.0, 4, 4};
    const std::string text = format_noahmp_restart_manifest({cropped});
    std::vector<NoahmpRestartEntry> parsed;
    std::string err;
    ASSERT_TRUE(parse_noahmp_restart_manifest(text, parsed, err)) << err;
    ASSERT_EQ(parsed.size(), 1u);
    EXPECT_EQ(parsed[0].lo_x, 2);
    EXPECT_EQ(parsed[0].hi_x, 3);
    EXPECT_EQ(parsed[0].nx, 4);
    EXPECT_EQ(parsed[0].ny, 4);

    // Same cropped patch matches; expanding to full 4x4 fails closed (unwritten cells).
    std::vector<int> slots;
    std::vector<std::string> files;
    ASSERT_TRUE(match_noahmp_restart_level(1, {cropped}, parsed, slots, files, err)) << err;
    NoahmpRestartEntry expanded = cropped;
    expanded.hi_x = 5;
    EXPECT_FALSE(match_noahmp_restart_level(1, {expanded}, parsed, slots, files, err));

    // Active footprint larger than payload nx/ny must fail manifest parsing.
    NoahmpRestartEntry invalid_crop = cropped;
    invalid_crop.hi_x = 6; // width 5 > nx=4
    EXPECT_FALSE(parse_noahmp_restart_manifest(format_noahmp_restart_manifest({invalid_crop}), parsed, err));

    // On-disk NetCDF payload metadata validation: valid stamped & legacy pre-stamp pass.
    NoahmpRestartNcMeta ok_meta;
    ok_meta.nx = 4; ok_meta.ny = 4;
    ok_meta.has_nsoil = true; ok_meta.nsoil = 4;
    ok_meta.has_nsnow = true; ok_meta.nsnow = 4;
    ok_meta.has_identity = true;
    ok_meta.lo_x = 2; ok_meta.lo_y = 2; ok_meta.hi_x = 3; ok_meta.hi_y = 5;
    ok_meta.has_offsets = true; ok_meta.xoffset = 2; ok_meta.yoffset = 2;
    EXPECT_TRUE(validate_noahmp_restart_nc_meta(cropped, ok_meta, "Level_1.nc", err)) << err;

    NoahmpRestartNcMeta legacy_meta = ok_meta;
    legacy_meta.has_identity = false;
    EXPECT_TRUE(validate_noahmp_restart_nc_meta(cropped, legacy_meta, "Level_1.nc", err)) << err;

    // Bad NSOIL attribute (e.g. mutated to 99) fails pre-read validation.
    NoahmpRestartNcMeta bad_nsoil = ok_meta;
    bad_nsoil.nsoil = 99;
    EXPECT_FALSE(validate_noahmp_restart_nc_meta(cropped, bad_nsoil, "Level_1.nc", err));
    EXPECT_NE(err.find("NSOIL=99"), std::string::npos);

    // Missing NSOIL/NSNOW attributes fail pre-read validation.
    NoahmpRestartNcMeta missing_layers = ok_meta;
    missing_layers.has_nsnow = false;
    EXPECT_FALSE(validate_noahmp_restart_nc_meta(cropped, missing_layers, "Level_1.nc", err));
    EXPECT_NE(err.find("NSOIL/NSNOW"), std::string::npos);

    // Swapped equal-sized sibling payloads fail via embedded identity mismatch.
    NoahmpRestartEntry sib0{1, 0, "Level_1_0.nc", 2, 2, 13, 13, 12, 12, 2, 2, 2, "1->2", 1500.0, 1500.0, 4, 4};
    NoahmpRestartNcMeta sib1_on_disk;
    sib1_on_disk.nx = 12; sib1_on_disk.ny = 12;
    sib1_on_disk.has_nsoil = true; sib1_on_disk.nsoil = 4;
    sib1_on_disk.has_nsnow = true; sib1_on_disk.nsnow = 4;
    sib1_on_disk.has_identity = true;
    sib1_on_disk.lo_x = 18; sib1_on_disk.lo_y = 18; sib1_on_disk.hi_x = 29; sib1_on_disk.hi_y = 29;
    sib1_on_disk.has_offsets = true; sib1_on_disk.xoffset = 18; sib1_on_disk.yoffset = 18;
    sib1_on_disk.grid_id = 3; sib1_on_disk.ancestry = "1->3";
    EXPECT_FALSE(validate_noahmp_restart_nc_meta(sib0, sib1_on_disk, "Level_1_0.nc", err));
    EXPECT_NE(err.find("swapped or mislabeled"), std::string::npos);

    // Payload offset mismatch fails closed.
    NoahmpRestartNcMeta bad_off = ok_meta;
    bad_off.xoffset = 6;
    EXPECT_FALSE(validate_noahmp_restart_nc_meta(cropped, bad_off, "Level_1.nc", err));
    EXPECT_NE(err.find("offset"), std::string::npos);

    // Backward compatibility for pre-stamp V1 (d96c688ea) cropped WRF checkpoints:
    // Manifest recorded the full setup-file footprint (2,2)..(13,13), while the
    // restarting checkpoint grids are cropped to (4,4)..(11,11) inside 12x12 payload.
    NoahmpRestartEntry v1_full_manifest{1, -1, "Level_1.nc", 2, 2, 13, 13, 12, 12, 2, 2, 2, "1->2", 1500.0, 1500.0, 4, 4};
    NoahmpRestartEntry wrf_cropped_exp{1, -1, "Level_1.nc", 4, 4, 11, 11, 12, 12, 2, 2, 2, "1->2", 1500.0, 1500.0, 4, 4};
    std::vector<bool> legacy_flags;
    ASSERT_TRUE(match_noahmp_restart_level(1, {wrf_cropped_exp}, {v1_full_manifest}, slots, files, err, &legacy_flags)) << err;
    ASSERT_EQ(legacy_flags.size(), 1u);
    EXPECT_TRUE(legacy_flags[0]);

    // Un-stamped NetCDF passes legacy compatibility check; stamped NetCDF fails closed.
    NoahmpRestartNcMeta v1_unstamped;
    v1_unstamped.nx = 12; v1_unstamped.ny = 12;
    v1_unstamped.has_nsoil = true; v1_unstamped.nsoil = 4;
    v1_unstamped.has_nsnow = true; v1_unstamped.nsnow = 4;
    v1_unstamped.has_identity = false;
    EXPECT_TRUE(validate_noahmp_restart_nc_meta(wrf_cropped_exp, v1_unstamped, "Level_1.nc", err, true)) << err;

    NoahmpRestartNcMeta v1_stamped = v1_unstamped;
    v1_stamped.has_identity = true;
    v1_stamped.lo_x = 4; v1_stamped.lo_y = 4; v1_stamped.hi_x = 11; v1_stamped.hi_y = 11;
    EXPECT_FALSE(validate_noahmp_restart_nc_meta(wrf_cropped_exp, v1_stamped, "Level_1.nc", err, true));
    EXPECT_NE(err.find("inconsistent with a legacy pre-stamp V1"), std::string::npos);
}

TEST(WRFSiblingNests, NoahMPStaggeredStartValidation)
{
    using namespace erf_wrf_nest;
    const auto d01 = make_meta("wrfinput_d01", 0, 0, 16, 16, 12, 0, 0, 1, 3000.0, true, 1, false, 0, true, 1000.0, "2024-08-05_12:00:00");
    const auto d02 = make_meta("wrfinput_d02", 1, 0, 12, 12, 12, 1, 1, 2, 1500.0, true, 2, true,  1, true, 1000.0, "2024-08-05_12:00:00");
    const auto d03_same = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 9, 9, 2, 1500.0, true, 3, true, 1, true, 1000.0, "2024-08-05_12:00:00");
    const auto d02_del  = make_meta("wrfinput_d02", 1, 0, 12, 12, 12, 1, 1, 2, 1500.0, true, 2, true, 1, true, 1010.0, "2024-08-05_12:00:10");
    const auto d03_del  = make_meta("wrfinput_d03", 1, 1, 12, 12, 12, 9, 9, 2, 1500.0, true, 3, true, 1, true, 1010.0, "2024-08-05_12:00:10");
    const std::vector<IntVect> rrs = {IntVect(2, 2, 1)};

    WRFNestHierarchy h;
    std::string err;

    ASSERT_TRUE(build_wrf_nest_hierarchy({{d01}, {d02, d03_same}}, rrs, 12, h, err)) << err;
    EXPECT_TRUE(validate_noahmp_sibling_start_times(h, err)) << err;

    ASSERT_TRUE(build_wrf_nest_hierarchy({{d01}, {d02_del, d03_del}}, rrs, 12, h, err)) << err;
    EXPECT_TRUE(validate_noahmp_sibling_start_times(h, err)) << err;

    ASSERT_TRUE(build_wrf_nest_hierarchy({{d01}, {d02, d03_del}}, rrs, 12, h, err)) << err;
    EXPECT_FALSE(validate_noahmp_sibling_start_times(h, err));
    EXPECT_NE(err.find("level 1"), std::string::npos);
    EXPECT_NE(err.find("wrfinput_d02"), std::string::npos);
    EXPECT_NE(err.find("wrfinput_d03"), std::string::npos);
    EXPECT_NE(err.find("2024-08-05_12:00:10"), std::string::npos);
}
