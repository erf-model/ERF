#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <memory>

#include <ERF_IndexDefines.H>
#include <ERF_DataStruct.H>
#include <ERF_PhysBCFunct.H>

/**
 * @file ERF_GTestInflowProfileFaceHeight.cpp
 * @brief Theta from a terrain-following inflow profile is imposed at the face height
 *
 * Motivation: on an open lateral face the ghost cell holds the scalar on the face, which
 * the one-sided diffusive stencil there takes as the face value
 * (ScalarDiffusionLateralExtDir). impose_inflow_profile_cons sampled theta (and tke) at the
 * height above the ground of the edge interior cell instead, and where the column depth
 * varies across the face the two heights differ by O(dx), which gives an O(1) error in the
 * face flux (erf-model/ERF#5391).
 *
 * The ground rises across the domain in x and in y, so that every face sees a column depth
 * that differs from its edge cell's; the levels are compressed by basic terrain following
 * under a flat top. The profile is linear in the height above the ground, so the table
 * lookup is exact and the ghost value tells the height it was taken at.
 */

using namespace amrex;

namespace {

constexpr int nx = 4;
constexpr int ny = 4;
constexpr int nz = 4;
constexpr Real dz0  = Real(10);   // level spacing over flat ground
constexpr Real ztop = Real(40);   // flat top
constexpr Real th0  = Real(300);
constexpr Real dth  = Real(0.5);  // theta gradient [K/m] above the ground

Real ground (int i, int j) { return Real(4) * i + Real(2) * j; }

Real node_height (int i, int j, int k)
{
    const Real g = ground(i, j);
    return g + (Real(1) - g / ztop) * dz0 * k;
}

// Height above the ground of the mid-level of row k, averaged over the nodes (i, j) given
Real face_height (int ilo, int ihi, int jlo, int jhi, int k)
{
    Real sum = Real(0);
    int n = 0;
    for (int j = jlo; j <= jhi; ++j) {
        for (int i = ilo; i <= ihi; ++i) {
            sum += Real(0.5) * (node_height(i,j,k) + node_height(i,j,k+1)) - ground(i,j);
            ++n;
        }
    }
    return sum / Real(n);
}

/**
 * Fill the theta ghosts of the faces of direction `dir` (the other lateral direction
 * periodic) from the profile, and return the largest difference from the profile at the
 * face height. With rho = 2 in the interior, the ghost holds 2 * theta.
 */
Real face_height_error (int dir)
{
    const Box domain(IntVect(0), IntVect(nx-1, ny-1, nz-1));
    const RealBox rb(Real(0), Real(0), Real(0), Real(nx), Real(ny), ztop);
    const int per_x = (dir == 0) ? 0 : 1;
    const int per_y = (dir == 1) ? 0 : 1;
    const Geometry geom(domain, rb, CoordSys::cartesian, {per_x, per_y, 0});

    Vector<BCRec> bcs(BCVars::NumTypes);
    for (auto& bc : bcs) {
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            bc.setLo(d, ERFBCType::foextrap);
            bc.setHi(d, ERFBCType::foextrap);
        }
    }
    bcs[BCVars::RhoTheta_bc_comp].setLo(dir, ERFBCType::ext_dir);
    bcs[BCVars::RhoTheta_bc_comp].setHi(dir, ERFBCType::ext_dir);
    Gpu::DeviceVector<BCRec> device_bcs(bcs.size());
    Gpu::copy(Gpu::hostToDevice, bcs.begin(), bcs.end(), device_bcs.begin());
    Array<Array<Real,6>, AMREX_SPACEDIM+NBCVAR_max> extdir{}, neumann{};

    // Nodal heights, with ghost nodes so that the face reads stay in the array
    const BoxArray nba(convert(domain, IntVect(1)));
    const DistributionMapping dm(nba);
    auto z = std::make_unique<MultiFab>(nba, dm, 1, 1);
    for (MFIter mfi(*z); mfi.isValid(); ++mfi) {
        const auto zarr = z->array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const Real g = Real(4) * i + Real(2) * j;
            zarr(i,j,k) = g + (Real(1) - g / ztop) * dz0 * k;
        });
    }
    const Array4<const Real> z_nd = z->const_array(0);

    // theta = th0 + dth * (height above ground), tabulated well past the top
    Array<InflowProfile, 2*AMREX_SPACEDIM> profiles;
    for (const auto side : {Orientation::low, Orientation::high}) {
        InflowProfile& p = profiles[Orientation(dir, side)];
        p.active = true;
        p.has_theta = true;
        p.z     = {Real(0), Real(100)};
        p.u     = {Real(0), Real(0)};
        p.v     = {Real(0), Real(0)};
        p.theta = {th0, th0 + dth * Real(100)};
        p.copy_to_device();
    }

    Vector<std::unique_ptr<MultiFab>> mapfac(MapFacType::num);
    ERFPhysBCFunct_cons bc(0, geom, bcs, device_bcs, extdir, neumann,
                           TerrainType::StaticFittedMesh, mapfac, z, false, nullptr, {});
    bc.set_inflow_profiles(&profiles);

    // The fill box covers the ghost layer on both faces of direction dir
    const Box bx = grow(domain, dir, 1);
    FArrayBox fab(bx, NVAR_max);
    fab.setVal<RunOn::Device>(Real(-999));
    fab.setVal<RunOn::Device>(Real(2), Rho_comp);
    FArrayBox ufab(surroundingNodes(bx, 0), 1), vfab(surroundingNodes(bx, 1), 1);
    ufab.setVal<RunOn::Device>(Real(0));
    vfab.setVal<RunOn::Device>(Real(0));

    bc.impose_inflow_profile_cons(fab.array(), ufab.const_array(), vfab.const_array(), z_nd,
                                  bx, domain, RhoTheta_comp, 1);
    Gpu::streamSynchronize();

    FArrayBox host(fab.box(), NVAR_max, The_Pinned_Arena());
    Gpu::dtoh_memcpy(host.dataPtr(), fab.dataPtr(), fab.nBytes());
    const auto h = host.const_array();

    Real err = Real(0);
    for (int k = 0; k < nz; ++k) {
        if (dir == 0) {
            for (int j = 0; j < ny; ++j) {
                // the faces i = 0 and i = nx hold the ghosts i = -1 and i = nx
                const Real th_lo = th0 + dth * face_height(0, 0, j, j+1, k);
                const Real th_hi = th0 + dth * face_height(nx, nx, j, j+1, k);
                err = std::max(err, std::abs(h(-1,j,k,RhoTheta_comp) - Real(2) * th_lo));
                err = std::max(err, std::abs(h(nx,j,k,RhoTheta_comp) - Real(2) * th_hi));
            }
        } else {
            for (int i = 0; i < nx; ++i) {
                const Real th_lo = th0 + dth * face_height(i, i+1, 0, 0, k);
                const Real th_hi = th0 + dth * face_height(i, i+1, ny, ny, k);
                err = std::max(err, std::abs(h(i,-1,k,RhoTheta_comp) - Real(2) * th_lo));
                err = std::max(err, std::abs(h(i,ny,k,RhoTheta_comp) - Real(2) * th_hi));
            }
        }
    }
    return err;
}

// Sampled at the edge cell instead, the x-face ghost of row k is off by
// 2 * dth * 0.05 * dz0 * (k + 1/2), up to 1.75 here: far above this in either precision
Real tol () { return Real(1.e4) * std::numeric_limits<Real>::epsilon() * th0; }

} // namespace

TEST(InflowProfileFaceHeight, XFaceThetaIsTakenAtTheFaceHeight)
{
    EXPECT_LT(face_height_error(0), tol());
}

TEST(InflowProfileFaceHeight, YFaceThetaIsTakenAtTheFaceHeight)
{
    EXPECT_LT(face_height_error(1), tol());
}
