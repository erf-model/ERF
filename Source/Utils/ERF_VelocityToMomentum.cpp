/**
 * \file ERF_VelocityToMomentum.cpp
 */
#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <ERF_Utils.H>
#include <AMReX_MultiFabUtil.H>

using namespace amrex;

/**
 * Convert velocity to momentum by multiplying by density averaged onto faces.
 * @param[in] xvel_in x-component of velocity
 * @param[in] xvel_ngrow how many cells to grow the tilebox for the x-momentum
 * @param[in] yvel_in y-component of velocity
 * @param[in] yvel_ngrow how many cells to grow the tilebox for the y-momentum
 * @param[in] zvel_in z-component of velocity
 * @param[in] zvel_ngrow how many cells to grow the tilebox for the z-momentum
 * @param[in] density density at cell centers
 * @param[out] xmom x-component of momentum
 * @param[out] ymom y-component of momentum
 * @param[out] zmom z-component of momentum
 * @param[in] domain  Domain at this level
 * @param[in] domain_bcs_type_h   host vector for domain boundary conditions
 * @param[in] l_use_ndiff flag describing whether we will later add explicit numerical diffusion
 * @param[in] u_vfrac u-face volume fraction (optional, only needed for EB)
 * @param[in] v_vfrac v-face volume fraction (optional, only needed for EB)
 * @param[in] w_vfrac w-face volume fraction (optional, only needed for EB)
 */

void VelocityToMomentum (const MultiFab& xvel_in,
                         const  IntVect& xvel_ngrow,
                         const MultiFab& yvel_in,
                         const  IntVect& yvel_ngrow,
                         const MultiFab& zvel_in,
                         const  IntVect& zvel_ngrow,
                         const MultiFab& density,
                         MultiFab& xmom, MultiFab& ymom, MultiFab& zmom,
                         const Box& domain,
                         const Vector<BCRec>& domain_bcs_type_h,
                         const MultiFab* c_vfrac // optional
) {
    BL_PROFILE_VAR("VelocityToMomentum()",VelocityToMomentum);

    const BCRec* bc_ptr_h = domain_bcs_type_h.data();

    // Loop over boxes = valid boxes grown by ngrow
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(density,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        // We need momentum in the interior ghost cells (init == real)
        const Box& bx = mfi.tilebox();
        Box tbx, tby, tbz;

        tbx = mfi.tilebox(IntVect(1,0,0),xvel_ngrow);
        tby = mfi.tilebox(IntVect(0,1,0),yvel_ngrow);
        tbz = mfi.tilebox(IntVect(0,0,1),zvel_ngrow);

        // Don't actually try to fill w above or below a non-periodic domain
        if (bc_ptr_h[BCVars::zvel_bc].lo(2) != ERFBCType::int_dir && tbz.smallEnd(2) < domain.smallEnd(2)) {
            tbz.setSmall(2,domain.smallEnd(2));
        }
        if (bc_ptr_h[BCVars::zvel_bc].hi(2) != ERFBCType::int_dir && tbz.bigEnd(2) > domain.bigEnd(2)+1) {
            tbz.setBig(2,domain.bigEnd(2)+1);
        }

        // Conserved/state variables on cell centers -- we use this for density
        const Array4<const Real>& dens_arr = density.array(mfi);

        // Momentum on faces, to be computed
        Array4<Real> const& momx = xmom.array(mfi);
        Array4<Real> const& momy = ymom.array(mfi);
        Array4<Real> const& momz = zmom.array(mfi);

        // Velocity on faces, used in computation
        const Array4<Real const>& velx = xvel_in.const_array(mfi);
        const Array4<Real const>& vely = yvel_in.const_array(mfi);
        const Array4<Real const>& velz = zvel_in.const_array(mfi);

        // ********************************************************************************************

        if (c_vfrac==nullptr) {
            ParallelFor(tbx, tby, tbz,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                momx(i,j,k) = velx(i,j,k) * myhalf * (dens_arr(i,j,k,Rho_comp) + dens_arr(i-1,j,k,Rho_comp));
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                momy(i,j,k) = vely(i,j,k) * myhalf * (dens_arr(i,j,k,Rho_comp) + dens_arr(i,j-1,k,Rho_comp));
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                momz(i,j,k) = velz(i,j,k) * myhalf * (dens_arr(i,j,k,Rho_comp) + dens_arr(i,j,k-1,Rho_comp));
            });
        } else {
            // EB
            const Array4<const Real>& c_vfrac_arr = c_vfrac->const_array(mfi);

            ParallelFor(tbx, tby, tbz,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                Real vfrac_i = c_vfrac_arr(i,j,k);
                Real vfrac_im1 = c_vfrac_arr(i-1,j,k);
                Real vfrac_sum = vfrac_i + vfrac_im1;
                if (vfrac_sum > zero) {
                    Real rho = (vfrac_i > zero ? vfrac_i * dens_arr(i,j,k,Rho_comp) : zero)
                             + (vfrac_im1 > zero ? vfrac_im1 * dens_arr(i-1,j,k,Rho_comp) : zero);
                    rho /= vfrac_sum;
                    momx(i,j,k) = velx(i,j,k) * rho;
                } else {
                    momx(i,j,k) = zero;
                }
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                Real vfrac_j = c_vfrac_arr(i,j,k);
                Real vfrac_jm1 = c_vfrac_arr(i,j-1,k);
                Real vfrac_sum = vfrac_j + vfrac_jm1;
                if (vfrac_sum > zero) {
                    Real rho = (vfrac_j > zero ? vfrac_j * dens_arr(i,j,k,Rho_comp) : zero)
                             + (vfrac_jm1 > zero ? vfrac_jm1 * dens_arr(i,j-1,k,Rho_comp) : zero);
                    rho /= vfrac_sum;
                    momy(i,j,k) = vely(i,j,k) * rho;
                } else {
                    momy(i,j,k) = zero;
                }
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                Real vfrac_k = c_vfrac_arr(i,j,k);
                Real vfrac_km1 = c_vfrac_arr(i,j,k-1);
                Real vfrac_sum = vfrac_k + vfrac_km1;
                if (vfrac_sum > zero) {
                    Real rho = (vfrac_k > zero ? vfrac_k * dens_arr(i,j,k,Rho_comp) : zero)
                             + (vfrac_km1 > zero ? vfrac_km1 * dens_arr(i,j,k-1,Rho_comp) : zero);
                    rho /= vfrac_sum;
                    momz(i,j,k) = velz(i,j,k) * rho;
                } else {
                    momz(i,j,k) = zero;
                }
            });
        }
        // ********************************************************************************************

        if (bx.smallEnd(0) == domain.smallEnd(0)) {
            if (bc_ptr_h[BCVars::cons_bc].lo(0) == ERFBCType::ext_dir)
            {
                ParallelFor(makeSlab(tbx,0,domain.smallEnd(0)), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    momx(i,j,k) = velx(i,j,k) * dens_arr(i-1,j,k,Rho_comp);
                });
            }
            else if (bc_ptr_h[BCVars::cons_bc].lo(0) == ERFBCType::ext_dir_upwind)
            {
                ParallelFor(makeSlab(tbx,0,domain.smallEnd(0)), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    if (velx(i,j,k) >= zero) {
                        momx(i,j,k) = velx(i,j,k) * dens_arr(i-1,j,k,Rho_comp);
                    }
                });
            }
        }

        if (bx.bigEnd(0) == domain.bigEnd(0)) {
            if (bc_ptr_h[BCVars::cons_bc].hi(0) == ERFBCType::ext_dir)
            {
                ParallelFor(makeSlab(tbx,0,domain.bigEnd(0)+1), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    momx(i,j,k) = velx(i,j,k) * dens_arr(i,j,k,Rho_comp);
                });
            }
            else if (bc_ptr_h[BCVars::cons_bc].hi(0) == ERFBCType::ext_dir_upwind)
            {
                ParallelFor(makeSlab(tbx,0,domain.bigEnd(0)+1), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    if (velx(i,j,k) <= zero) {
                        momx(i,j,k) = velx(i,j,k) * dens_arr(i,j,k,Rho_comp);
                    }
                });
            }
        }

        if (bx.smallEnd(1) == domain.smallEnd(1)) {
            if (bc_ptr_h[BCVars::cons_bc].lo(1) == ERFBCType::ext_dir)
            {
                ParallelFor(makeSlab(tby,1,domain.smallEnd(1)), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    momy(i,j,k) = vely(i,j,k) * dens_arr(i,j-1,k,Rho_comp);
                });
            }
            else if (bc_ptr_h[BCVars::cons_bc].lo(1) == ERFBCType::ext_dir_upwind)
            {
                ParallelFor(makeSlab(tby,1,domain.smallEnd(1)), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    if (vely(i,j,k) >= zero) {
                        momy(i,j,k) = vely(i,j,k) * dens_arr(i,j-1,k,Rho_comp);
                    }
                });
            }
        }

        if (bx.bigEnd(1) == domain.bigEnd(1)) {
            if (bc_ptr_h[BCVars::cons_bc].hi(1) == ERFBCType::ext_dir)
            {
                ParallelFor(makeSlab(tby,1,domain.bigEnd(1)+1), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    momy(i,j,k) = vely(i,j,k) * dens_arr(i,j,k,Rho_comp);
                });
            }
            else if (bc_ptr_h[BCVars::cons_bc].hi(1) == ERFBCType::ext_dir_upwind)
            {
                ParallelFor(makeSlab(tby,1,domain.bigEnd(1)+1), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    if (vely(i,j,k) <= zero) {
                        momy(i,j,k) = vely(i,j,k) * dens_arr(i,j,k,Rho_comp);
                    }
                });
            }
        }

        // Extrapolate momenta at non-periodic top of domain (in case they need to be used in OmegaFromW)
        if (bx.bigEnd(2) == domain.bigEnd(2))
        {
            if (bc_ptr_h[BCVars::xvel_bc].hi(2) != ERFBCType::ext_dir &&
                bc_ptr_h[BCVars::xvel_bc].hi(2) != ERFBCType::int_dir) {
                ParallelFor(makeSlab(tbx,2,domain.bigEnd(2)+1), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    momx(i,j,k) = momx(i,j,k-1);
                });
            }

            if (bc_ptr_h[BCVars::yvel_bc].hi(2) != ERFBCType::ext_dir &&
                bc_ptr_h[BCVars::yvel_bc].hi(2) != ERFBCType::int_dir) {
                ParallelFor(makeSlab(tby,2,domain.bigEnd(2)+1), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    momy(i,j,k) = momy(i,j,k-1);
                });
            }
        }
    } // end MFIter
}
