#include <AMReX.H>
#include <ERF_Diffusion.H>
#include <ERF_IndexDefines.H>
#include <ERF_Constants.H>
#include <ERF_GetRhoAlphaForFaces.H>

using namespace amrex;

/**
 * Function for computing the momentum RHS from diffusion
 *
 * @param[in]  bxx nodal x box for x-mom
 * @param[in]  bxy nodal y box for y-mom
 * @param[in]  bxz nodal z box for z-mom
 * @param[out] rho_u_rhs RHS for x-mom
 * @param[out] rho_v_rhs RHS for y-mom
 * @param[out] rho_w_rhs RHS for z-mom
 * @param[in]  tau11 11 stress
 * @param[in]  tau22 22 stress
 * @param[in]  tau33 33 stress
 * @param[in]  tau12 12 stress
 * @param[in]  tau13 13 stress
 * @param[in]  tau21 21 stress
 * @param[in]  tau23 23 stress
 * @param[in]  tau31 31 stress
 * @param[in]  tau32 32 stress
 * @param[in]  detJ Jacobian determinant
 * @param[in]  stretched_dz_d array of vertical grid spacings
 * @param[in]  dxInv inverse cell size array
 * @param[in]  mf_mx x map factor at cell centers
 * @param[in]  mf_ux x map factor at x-faces
 * @param[in]  mf_vx x map factor at y-faces
 * @param[in]  mf_my y map factor at cell centers
 * @param[in]  mf_uy y map factor at x-faces
 * @param[in]  mf_vy y map factor at y-faces
 * @param[in]  l_stretched_dz flag for stretched vertical spacing
 * @param[in]  l_variable_dz flag for terrain-fitted vertical metrics
 */
void
DiffusionSrcForMom (const Box& bxx, const Box& bxy , const Box& bxz,
                    const Array4<Real>& rho_u_rhs  ,
                    const Array4<Real>& rho_v_rhs  ,
                    const Array4<Real>& rho_w_rhs  ,
                    const Array4<const Real>& tau11,
                    const Array4<const Real>& tau22,
                    const Array4<const Real>& tau33,
                    const Array4<const Real>& tau12, const Array4<const Real>& tau21,
                    const Array4<const Real>& tau13, const Array4<const Real>& tau31,
                    const Array4<const Real>& tau23, const Array4<const Real>& tau32,
                    const Array4<const Real>& detJ ,
                    const Gpu::DeviceVector<Real>& stretched_dz_d,
                    const GpuArray<Real, AMREX_SPACEDIM>& dxInv,
                    const Array4<const Real>& mf_mx,
                    const Array4<const Real>& mf_ux,
                    const Array4<const Real>& mf_vx,
                    const Array4<const Real>& mf_my,
                    const Array4<const Real>& mf_uy,
                    const Array4<const Real>& mf_vy,
                    const bool l_stretched_dz, const bool l_variable_dz)
{
    BL_PROFILE_VAR("DiffusionSrcForMom()",DiffusionSrcForMom);

    auto dxinv = dxInv[0], dyinv = dxInv[1], dzinv = dxInv[2];

    if (l_variable_dz) { // Variable dz (i.e. terrain-fitted coordinates)
        ParallelFor(bxx, bxy, bxz,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Inv Jacobian
            Real mfsq = mf_ux(i,j,0) * mf_uy(i,j,0);

            Real diffContrib  = ( (tau11(i  , j  , k  ) - tau11(i-1, j  ,k  )) * dxinv * mfsq // Contribution to x-mom eqn from diffusive flux in x-dir
                                + (tau12(i  , j+1, k  ) - tau12(i  , j  ,k  )) * dyinv * mfsq // Contribution to x-mom eqn from diffusive flux in y-dir
                                + (tau13(i  , j  , k+1) - tau13(i  , j  ,k  )) * dzinv );     // Contribution to x-mom eqn from diffusive flux in z-dir;
            diffContrib      /= myhalf*(detJ(i,j,k) + detJ(i-1,j,k));
            rho_u_rhs(i,j,k) -= diffContrib;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Inv Jacobian
            Real mfsq = mf_vx(i,j,0) * mf_vy(i,j,0);

            Real diffContrib  = ( (tau21(i+1, j  , k  ) - tau21(i  , j  , k  )) * dxinv * mfsq // Contribution to y-mom eqn from diffusive flux in x-dir
                                + (tau22(i  , j  , k  ) - tau22(i  , j-1, k  )) * dyinv * mfsq // Contribution to y-mom eqn from diffusive flux in y-dir
                                + (tau23(i  , j  , k+1) - tau23(i  , j  , k  )) * dzinv );     // Contribution to y-mom eqn from diffusive flux in z-dir;
            diffContrib      /= myhalf*(detJ(i,j,k) + detJ(i,j-1,k));
            rho_v_rhs(i,j,k) -= diffContrib;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Inv Jacobian
            Real mfsq = mf_mx(i,j,0) * mf_my(i,j,0);

            Real diffContrib  = ( (tau31(i+1, j  , k  ) - tau31(i  , j  , k  )) * dxinv * mfsq // Contribution to z-mom eqn from diffusive flux in x-dir
                                + (tau32(i  , j+1, k  ) - tau32(i  , j  , k  )) * dyinv * mfsq // Contribution to z-mom eqn from diffusive flux in y-dir
                                + (tau33(i  , j  , k  ) - tau33(i  , j  , k-1)) * dzinv );     // Contribution to z-mom eqn from diffusive flux in z-dir;
            diffContrib      /= myhalf*(detJ(i,j,k) + detJ(i,j,k-1));
            rho_w_rhs(i,j,k) -= diffContrib;
        });

    } else if (l_stretched_dz) { // Stretched dz

        auto dz_ptr = stretched_dz_d.data();
        const int nz_dz = static_cast<int>(stretched_dz_d.size());

        ParallelFor(bxx, bxy, bxz,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            Real mfsq = mf_ux(i,j,0) * mf_uy(i,j,0);
            const int kw = (k % nz_dz + nz_dz) % nz_dz;

            Real diffContrib  = ( (tau11(i  , j  , k  ) - tau11(i-1, j  ,k  )) * dxinv * mfsq // Contribution to x-mom eqn from diffusive flux in x-dir
                                + (tau12(i  , j+1, k  ) - tau12(i  , j  ,k  )) * dyinv * mfsq // Contribution to x-mom eqn from diffusive flux in y-dir
                                + (tau13(i  , j  , k+1) - tau13(i  , j  ,k  )) / dz_ptr[kw] ); // Contribution to x-mom eqn from diffusive flux in z-dir;

            rho_u_rhs(i,j,k) -= diffContrib;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            Real mfsq = mf_vx(i,j,0) * mf_vy(i,j,0);
            const int kw = (k % nz_dz + nz_dz) % nz_dz;

            Real diffContrib  = ( (tau21(i+1, j  , k  ) - tau21(i  , j  , k  )) * dxinv * mfsq // Contribution to y-mom eqn from diffusive flux in x-dir
                                + (tau22(i  , j  , k  ) - tau22(i  , j-1, k  )) * dyinv * mfsq // Contribution to y-mom eqn from diffusive flux in y-dir
                                + (tau23(i  , j  , k+1) - tau23(i  , j  , k  )) / dz_ptr[kw] ); // Contribution to y-mom eqn from diffusive flux in z-dir;

            rho_v_rhs(i,j,k) -= diffContrib;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            Real mfsq = mf_mx(i,j,0) * mf_my(i,j,0);

            // Wrap indices so z-periodic domain-end w-faces (k == 0 and k == nz_dz)
            // evaluate the seam spacing 2 / (dz[0] + dz[nz_dz-1]) safely.
            const int k_hi = (k % nz_dz + nz_dz) % nz_dz;
            const int k_lo = ((k - 1) % nz_dz + nz_dz) % nz_dz;
            Real dzinv_loc = two / (dz_ptr[k_hi] + dz_ptr[k_lo]);

            Real diffContrib  = ( (tau31(i+1, j  , k  ) - tau31(i  , j  , k  )) * dxinv * mfsq // Contribution to z-mom eqn from diffusive flux in x-dir
                                + (tau32(i  , j+1, k  ) - tau32(i  , j  , k  )) * dyinv * mfsq // Contribution to z-mom eqn from diffusive flux in y-dir
                                + (tau33(i  , j  , k  ) - tau33(i  , j  , k-1)) * dzinv_loc ); // Contribution to z-mom eqn from diffusive flux in z-dir;

            rho_w_rhs(i,j,k) -= diffContrib;
        });

    } else { // Constant Dz

        ParallelFor(bxx, bxy, bxz,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Inv Jacobian
            Real mfsq = mf_ux(i,j,0) * mf_uy(i,j,0);

            // Area corrections
            Real Imfy_hi = one / mf_my(i  ,j,0);
            Real Imfy_lo = one / mf_my(i-1,j,0);
            Real Imfx_hi = one / (myhalf * (mf_vx(i,j+1,0) + mf_vx(i-1,j+1,0)));
            Real Imfx_lo = one / (myhalf * (mf_vx(i,j  ,0) + mf_vx(i-1,j  ,0)));
            rho_u_rhs(i,j,k) -= ( (tau11(i  , j  , k  )*Imfy_hi - tau11(i-1, j  ,k  )*Imfy_lo) * dxinv * mfsq   // Contribution to x-mom eqn from diffusive flux in x-dir
                                + (tau12(i  , j+1, k  )*Imfx_hi - tau12(i  , j  ,k  )*Imfx_lo) * dyinv * mfsq   // Contribution to x-mom eqn from diffusive flux in y-dir
                                + (tau13(i  , j  , k+1)         - tau13(i  , j  ,k  )        ) * dzinv );       // Contribution to x-mom eqn from diffusive flux in z-dir;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Inv Jacobian
            Real mfsq = mf_vx(i,j,0) * mf_vy(i,j,0);

            // Area corrections
            Real Imfy_hi = one / (myhalf * (mf_uy(i+1,j,0) + mf_uy(i+1,j-1,0)));
            Real Imfy_lo = one / (myhalf * (mf_uy(i  ,j,0) + mf_uy(i  ,j-1,0)));
            Real Imfx_hi = one / mf_mx(i  ,j,0);
            Real Imfx_lo = one / mf_mx(i,j-1,0);
            rho_v_rhs(i,j,k) -= ( (tau12(i+1, j  , k  )*Imfy_hi - tau12(i  , j  , k  )*Imfy_lo) * dxinv * mfsq  // Contribution to y-mom eqn from diffusive flux in x-dir
                                + (tau22(i  , j  , k  )*Imfx_hi - tau22(i  , j-1, k  )*Imfx_lo) * dyinv * mfsq  // Contribution to y-mom eqn from diffusive flux in y-dir
                                + (tau23(i  , j  , k+1)         - tau23(i  , j  , k  )        ) * dzinv );      // Contribution to y-mom eqn from diffusive flux in z-dir;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Inv Jacobian
            Real mfsq = mf_mx(i,j,0) * mf_my(i,j,0);

            // Area corrections
            Real Imfy_hi = one / mf_uy(i+1,j  ,0);
            Real Imfy_lo = one / mf_uy(i  ,j  ,0);
            Real Imfx_hi = one / mf_vx(i  ,j+1,0);
            Real Imfx_lo = one / mf_vx(i  ,j  ,0);
            rho_w_rhs(i,j,k) -= ( (tau13(i+1, j  , k  )*Imfy_hi - tau13(i  , j  , k  )*Imfy_lo) * dxinv * mfsq  // Contribution to z-mom eqn from diffusive flux in x-dir
                                + (tau23(i  , j+1, k  )*Imfx_hi - tau23(i  , j  , k  )*Imfx_lo) * dyinv * mfsq  // Contribution to z-mom eqn from diffusive flux in y-dir
                                + (tau33(i  , j  , k  )         - tau33(i  , j  , k-1)        ) * dzinv );      // Contribution to z-mom eqn from diffusive flux in z-dir;
        });
    }
}

/**
 * Add the nonlocal PBL momentum countergradient vertical flux divergence to
 * rho_u_rhs and rho_v_rhs.  Because HGAMU_v and HGAMV_v do not depend on the
 * unknown velocity, the full countergradient flux (factor 1) is applied here
 * rather than split with ImplicitDiffForMomLU_{N,S,T}, and kept separate from
 * tau13/tau23 (which ConstantDz reuses as tau31/tau32 in rho_w_rhs).
 *
 * Domain bottom and top faces carry no countergradient flux, and closed
 * immersed wall faces (wall_face13/23 == 0) carry none either; nonzero
 * wall_face values on the face above a partial wall cell are finite-difference
 * derivative spacing factors and do not scale this non-derivative flux.
 */
void
AddMomCountergradientSrc (const Box& bxx, const Box& bxy,
                          const Box& domain,
                          const int level,
                          const Array4<      Real>& rho_u_rhs,
                          const Array4<      Real>& rho_v_rhs,
                          const Array4<const Real>& cell_data,
                          const Array4<const Real>& mu_turb,
                          const Array4<const Real>& detJ,
                          const Gpu::DeviceVector<Real>& stretched_dz_d,
                          const GpuArray<Real, AMREX_SPACEDIM>& dxInv,
                          const SolverChoice& solverChoice,
                          const bool l_stretched_dz,
                          const bool l_variable_dz,
                          const Array4<const Real>& wall_face13,
                          const Array4<const Real>& wall_face23)
{
    BL_PROFILE_VAR("AddMomCountergradientSrc()",AddMomCountergradientSrc);

    const TurbChoice& tc = solverChoice.turbChoice[level];
    if (!tc.uses_momentum_countergradient() || !mu_turb) {
        return;
    }

    const DiffChoice& dc = solverChoice.diffChoice;
    const bool l_consA = (dc.molec_diff_type == MolecDiffType::ConstantAlpha);
    const bool l_turb  = tc.use_kturb;
    // Match getRhoAlphaForFaces convention: no factor of 2 on mu_eff
    const Real mu_eff  = l_consA ? dc.dynamic_viscosity / dc.rho0_trans
                                 : dc.dynamic_viscosity;

    const int dom_klo = domain.smallEnd(2);
    const int dom_khi = domain.bigEnd(2);
    const Real dzinv  = dxInv[2];
    const Real* dz_ptr = l_stretched_dz ? stretched_dz_d.data() : nullptr;

    ParallelFor(bxx, bxy,
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real rhoAlpha_lo = zero, rhoAlpha_hi = zero;
        getRhoAlphaForFaces(i, j, k, 1, 0, rhoAlpha_lo, rhoAlpha_hi,
                            cell_data, mu_turb, mu_eff, l_consA, l_turb);
        const Real gam_k = myhalf * (mu_turb(i, j, k, EddyDiff::HGAMU_v) +
                                     mu_turb(i - 1, j, k, EddyDiff::HGAMU_v));
        const bool open_lo = (k > dom_klo) &&
            !(wall_face13 && wall_face13.contains(i, j, k) && wall_face13(i, j, k) == zero);
        const bool open_hi = (k < dom_khi) &&
            !(wall_face13 && wall_face13.contains(i, j, k + 1) && wall_face13(i, j, k + 1) == zero);
        const Real flx_lo = open_lo
            ? rhoAlpha_lo * myhalf * (gam_k + myhalf * (mu_turb(i, j, k - 1, EddyDiff::HGAMU_v) +
                                                        mu_turb(i - 1, j, k - 1, EddyDiff::HGAMU_v)))
            : zero;
        const Real flx_hi = open_hi
            ? rhoAlpha_hi * myhalf * (gam_k + myhalf * (mu_turb(i, j, k + 1, EddyDiff::HGAMU_v) +
                                                        mu_turb(i - 1, j, k + 1, EddyDiff::HGAMU_v)))
            : zero;
        Real contrib = flx_hi - flx_lo;
        if (l_variable_dz) {
            contrib = contrib * dzinv / (myhalf * (detJ(i, j, k) + detJ(i - 1, j, k)));
        } else if (l_stretched_dz) {
            contrib /= dz_ptr[k];
        } else {
            contrib *= dzinv;
        }
        rho_u_rhs(i, j, k) -= contrib;
    },
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real rhoAlpha_lo = zero, rhoAlpha_hi = zero;
        getRhoAlphaForFaces(i, j, k, 0, 1, rhoAlpha_lo, rhoAlpha_hi,
                            cell_data, mu_turb, mu_eff, l_consA, l_turb);
        const Real gam_k = myhalf * (mu_turb(i, j, k, EddyDiff::HGAMV_v) +
                                     mu_turb(i, j - 1, k, EddyDiff::HGAMV_v));
        const bool open_lo = (k > dom_klo) &&
            !(wall_face23 && wall_face23.contains(i, j, k) && wall_face23(i, j, k) == zero);
        const bool open_hi = (k < dom_khi) &&
            !(wall_face23 && wall_face23.contains(i, j, k + 1) && wall_face23(i, j, k + 1) == zero);
        const Real flx_lo = open_lo
            ? rhoAlpha_lo * myhalf * (gam_k + myhalf * (mu_turb(i, j, k - 1, EddyDiff::HGAMV_v) +
                                                        mu_turb(i, j - 1, k - 1, EddyDiff::HGAMV_v)))
            : zero;
        const Real flx_hi = open_hi
            ? rhoAlpha_hi * myhalf * (gam_k + myhalf * (mu_turb(i, j, k + 1, EddyDiff::HGAMV_v) +
                                                        mu_turb(i, j - 1, k + 1, EddyDiff::HGAMV_v)))
            : zero;
        Real contrib = flx_hi - flx_lo;
        if (l_variable_dz) {
            contrib = contrib * dzinv / (myhalf * (detJ(i, j, k) + detJ(i, j - 1, k)));
        } else if (l_stretched_dz) {
            contrib /= dz_ptr[k];
        } else {
            contrib *= dzinv;
        }
        rho_v_rhs(i, j, k) -= contrib;
    });
}
