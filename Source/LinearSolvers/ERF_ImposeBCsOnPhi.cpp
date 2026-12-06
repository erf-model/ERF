/**
 * \file ERF_ImposeBCsOnPhi.cpp
 */
#include "ERF.H"
#include "ERF_Utils.H"

#include <AMReX_MLMG.H>
#include <AMReX_MLPoisson.H>

using namespace amrex;

/**
 * Impose bc's on the pressure that comes out of the solve
 *
 * @param lev Level index for the pressure field
 * @param phi Pressure increment with ghost cells to fill
 * @param subdomain Subdomain over which the solve was performed
 * @param terrain_extrap True after a solve with the terrain operator (TerrainPoisson or
 *        amrex::MLTerrainPoisson): the ghost cell below the bottom of the subdomain, and above
 *        a Neumann top, is then extrapolated linearly, as the operator treats it
 *        (TerrainPoisson::apply_bcs), instead of mirrored.  A subdomain one cell tall keeps the
 *        mirror.
 */
void ERF::ImposeBCsOnPhi (int lev, MultiFab& phi, const Box& subdomain, bool terrain_extrap)
{
    BL_PROFILE("ERF::ImposeBCsOnPhi()");

    auto const sub_lo = lbound(subdomain);
    auto const sub_hi = ubound(subdomain);

    auto const dom_lo = lbound(geom[lev].Domain());
    auto const dom_hi = ubound(geom[lev].Domain());

    // Linear extrapolation at the Neumann z-faces (see terrain_extrap)
    const bool extrap_z = terrain_extrap && (sub_hi.z > sub_lo.z);

    phi.setBndry(Real(1.e25));
    phi.FillBoundary(geom[lev].periodicity());

    // ****************************************************************************
    // Impose bc's on pprime
    // ****************************************************************************
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(phi,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Array4<Real> const& pp_arr  = phi.array(mfi);
        Box const& bx    = mfi.tilebox();
        auto const bx_lo = lbound(bx);
        auto const bx_hi = ubound(bx);

        auto bc_type_xlo = domain_bc_type[Orientation(0,Orientation::low)];
        auto bc_type_xhi = domain_bc_type[Orientation(0,Orientation::high)];
        auto bc_type_ylo = domain_bc_type[Orientation(1,Orientation::low)];
        auto bc_type_yhi = domain_bc_type[Orientation(1,Orientation::high)];
        auto bc_type_zhi = domain_bc_type[Orientation(2,Orientation::high)];

        if ( (bx_lo.x == dom_lo.x) && (bc_type_xlo == "Outflow" || bc_type_xlo == "Open") && !solverChoice.use_real_bcs) {
            ParallelFor(makeSlab(bx,0,dom_lo.x), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i-1,j,k) = -pp_arr(i,j,k);
            });
        } else if (bx_lo.x == sub_lo.x) {
            ParallelFor(makeSlab(bx,0,sub_lo.x), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i-1,j,k) = pp_arr(i,j,k);
            });
        }

        if ( (bx_hi.x == dom_hi.x) && (bc_type_xhi == "Outflow" || bc_type_xhi == "Open") && !solverChoice.use_real_bcs) {
            ParallelFor(makeSlab(bx,0,dom_hi.x), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i+1,j,k) = -pp_arr(i,j,k);
            });
        } else if (bx_hi.x == sub_hi.x) {
            ParallelFor(makeSlab(bx,0,sub_hi.x), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i+1,j,k) = pp_arr(i,j,k);
            });
        }

        if ( (bx_lo.y == dom_lo.y) && (bc_type_ylo == "Outflow" || bc_type_ylo == "Open") && !solverChoice.use_real_bcs) {
            ParallelFor(makeSlab(bx,1,dom_lo.y), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i,j-1,k) = -pp_arr(i,j,k);
            });
        } else if (bx_lo.y == sub_lo.y) {
            ParallelFor(makeSlab(bx,1,sub_lo.y), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i,j-1,k) = pp_arr(i,j,k);
            });
        }

        if ( (bx_hi.y == dom_hi.y) && (bc_type_yhi == "Outflow" || bc_type_yhi == "Open") && !solverChoice.use_real_bcs) {
            ParallelFor(makeSlab(bx,1,dom_hi.y), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i,j+1,k) = -pp_arr(i,j,k);
            });
        } else if (bx_hi.y == sub_hi.y) {
            ParallelFor(makeSlab(bx,1,sub_hi.y), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                pp_arr(i,j+1,k) = pp_arr(i,j,k);
            });
        }

        const bool odd_xlo = (bx_lo.x == dom_lo.x) && (bc_type_xlo == "Outflow" || bc_type_xlo == "Open") && !solverChoice.use_real_bcs;
        const bool odd_xhi = (bx_hi.x == dom_hi.x) && (bc_type_xhi == "Outflow" || bc_type_xhi == "Open") && !solverChoice.use_real_bcs;
        const bool odd_ylo = (bx_lo.y == dom_lo.y) && (bc_type_ylo == "Outflow" || bc_type_ylo == "Open") && !solverChoice.use_real_bcs;
        const bool odd_yhi = (bx_hi.y == dom_hi.y) && (bc_type_yhi == "Outflow" || bc_type_yhi == "Open") && !solverChoice.use_real_bcs;
        const bool odd_zhi = (bx_hi.z == dom_hi.z) && (bc_type_zhi == "Outflow" || bc_type_zhi == "Open");

        if (extrap_z) {
            // Terrain operator: extrapolate on the tile's own columns, then give the ghost row
            // the lateral rule (x, then y with the x ghost columns this tile filled), as
            // TerrainPoisson::apply_bcs does.  The extrapolation reads no lateral ghost cell,
            // so a box or tile one cell tall, and the order of the tiles, do not matter.
            for (int side = 0; side < 2; ++side) {
                const bool lo_side = (side == 0);
                if ( lo_side && (bx_lo.z != sub_lo.z)) { continue; }
                if (!lo_side && (bx_hi.z != sub_hi.z) && !odd_zhi) { continue; }
                const int kb = lo_side ? sub_lo.z : bx_hi.z;
                const int dk = lo_side ? -1 : 1;
                if (!lo_side && odd_zhi) {
                    ParallelFor(makeSlab(bx,2,kb), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        pp_arr(i,j,k+dk) = -pp_arr(i,j,k);
                    });
                } else {
                    ParallelFor(makeSlab(bx,2,kb), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        pp_arr(i,j,k+dk) = Real(2.0)*pp_arr(i,j,k) - pp_arr(i,j,k-dk);
                    });
                }
                const int kg = kb + dk;
                Box rowx(bx); rowx.setSmall(2,kg); rowx.setBig(2,kg);
                Box rowy(rowx);
                if (odd_xlo || bx_lo.x == sub_lo.x) {
                    const Real sgn = odd_xlo ? -one : one;
                    ParallelFor(makeSlab(rowx,0,bx_lo.x), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        pp_arr(i-1,j,k) = sgn*pp_arr(i,j,k);
                    });
                    rowy.growLo(0,1);
                }
                if (odd_xhi || bx_hi.x == sub_hi.x) {
                    const Real sgn = odd_xhi ? -one : one;
                    ParallelFor(makeSlab(rowx,0,bx_hi.x), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        pp_arr(i+1,j,k) = sgn*pp_arr(i,j,k);
                    });
                    rowy.growHi(0,1);
                }
                if (odd_ylo || bx_lo.y == sub_lo.y) {
                    const Real sgn = odd_ylo ? -one : one;
                    ParallelFor(makeSlab(rowy,1,bx_lo.y), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        pp_arr(i,j-1,k) = sgn*pp_arr(i,j,k);
                    });
                }
                if (odd_yhi || bx_hi.y == sub_hi.y) {
                    const Real sgn = odd_yhi ? -one : one;
                    ParallelFor(makeSlab(rowy,1,bx_hi.y), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        pp_arr(i,j+1,k) = sgn*pp_arr(i,j,k);
                    });
                }
            }
        } else {
            // At low z we are always Neumann whether the box touches the bottom boundary or not
            Box zbx(bx); zbx.grow(0,1); zbx.grow(1,1); // Grow in x-dir and y-dir because we have filled that above
            if (bx_lo.z == sub_lo.z) {
                ParallelFor(makeSlab(zbx,2,sub_lo.z), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    pp_arr(i,j,k-1) = pp_arr(i,j,k);
                });
            }

            if (odd_zhi) {
                ParallelFor(makeSlab(bx,2,dom_hi.z), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    pp_arr(i,j,k+1) = -pp_arr(i,j,k);
                });
            } else if (bx_hi.z == sub_hi.z) {
                ParallelFor(makeSlab(bx,2,sub_hi.z), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    pp_arr(i,j,k+1) = pp_arr(i,j,k);
                });
            }
        }
    } // mfi

    // Now overwrite with periodic fill outside domain and fine-fine fill inside
    phi.FillBoundary(geom[lev].periodicity());
}
