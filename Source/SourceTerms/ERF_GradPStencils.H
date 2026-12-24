#ifndef ERF_GRADP_STENCILS_H_
#define ERF_GRADP_STENCILS_H_

#include <AMReX_Array4.H>
#include <AMReX_REAL.H>

#include "ERF_Constants.H"

/*
 * Face stencils of the lateral pressure gradient with terrain-fitted coordinates, shared by
 * the slow gradient (make_gradp_pert) and the acoustic substeps (erf_substep_T).  Each
 * stencil is linear in its inputs for a fixed mesh, so applying it to the linearized
 * increments of a substep gives the exact linearization of the slow gradient.
 */

/**
 * Second-order one-sided vertical derivative of a cell-centered quantity at the bottom
 * (sgn = 1) or top (sgn = -1) cell center, taken with respect to physical height from
 * the quadratic through cells k, k+sgn and k+2*sgn.
 *
 * @param[in] i x-index
 * @param[in] j y-index
 * @param[in] k z-index of the bottom or top cell
 * @param[in] sgn 1 at the bottom of the domain, -1 at the top
 * @param[in] q_arr cell-centered quantity to differentiate
 * @param[in] z_cc_arr physical height at cell centers
 * @return dq/dz at (i,j,k)
 */
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
dqdz_cc_onesided (int i, int j, int k, int sgn,
                  const amrex::Array4<const amrex::Real>& q_arr,
                  const amrex::Array4<const amrex::Real>& z_cc_arr)
{
    amrex::Real a = z_cc_arr(i,j,k+  sgn) - z_cc_arr(i,j,k);
    amrex::Real b = z_cc_arr(i,j,k+2*sgn) - z_cc_arr(i,j,k);
    return - (a + b) / (a * b)       * q_arr(i,j,k      )
           +  b      / (a * (b - a)) * q_arr(i,j,k+  sgn)
           -  a      / (b * (b - a)) * q_arr(i,j,k+2*sgn);
}

/**
 * ChainRule lateral pressure gradient on the face between cells (i-di,j-dj,k) and
 * (i,j,k), in computational coordinates (without the map factor): the difference along
 * the coordinate surface minus the terrain slope times dp/dz, with dp/dz taken in each
 * column with respect to physical height and averaged over the two columns.  dp/dz is
 * centered in the interior and one-sided at the bottom and top of the domain, optionally
 * (three_point) second order there.  (di,dj) = (1,0) gives the x-face and (0,1) the y-face.
 *
 * @param[in] i x-index of the face
 * @param[in] j y-index of the face
 * @param[in] k z-index of the face
 * @param[in] di 1 for an x-face, else 0
 * @param[in] dj 1 for a y-face, else 0
 * @param[in] dxinv inverse cell size normal to the face
 * @param[in] use_terrain whether to add the terrain term
 * @param[in] three_point whether dp/dz at the bottom and top is the second-order one-sided difference
 * @param[in] klo lowest k index of the domain
 * @param[in] khi highest k index of the domain
 * @param[in] p_arr pressure (full or perturbational)
 * @param[in] z_cc_arr physical height at cell centers
 * @return the lateral pressure gradient on the face
 */
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
gradp_chainrule_face (int i, int j, int k, int di, int dj,
                      const amrex::Real dxinv,
                      const bool use_terrain,
                      const bool three_point,
                      int klo, int khi,
                      const amrex::Array4<const amrex::Real>& p_arr,
                      const amrex::Array4<const amrex::Real>& z_cc_arr)
{
    const int im = i - di;
    const int jm = j - dj;

    amrex::Real gp = dxinv * (p_arr(i,j,k) - p_arr(im,jm,k));

    if (use_terrain) {
        amrex::Real met_h = (z_cc_arr(i,j,k) - z_cc_arr(im,jm,k)) * dxinv;

        amrex::Real dz_phys_hi, dz_phys_lo;
        amrex::Real gpz_lo, gpz_hi;
        // At the bottom and top, optionally a second-order one-sided difference,
        //    so that dp/dz is as accurate there as the centered difference is inside
        //    (with the two-point difference the error is first order and sits
        //    right at the ground)
        if (k==klo && three_point) {
            gpz_hi  = dqdz_cc_onesided(i ,j ,k, 1,p_arr,z_cc_arr);
            gpz_lo  = dqdz_cc_onesided(im,jm,k, 1,p_arr,z_cc_arr);
        } else if (k==khi && three_point) {
            gpz_hi  = dqdz_cc_onesided(i ,j ,k,-1,p_arr,z_cc_arr);
            gpz_lo  = dqdz_cc_onesided(im,jm,k,-1,p_arr,z_cc_arr);
        } else if (k==klo) {
            dz_phys_hi = z_cc_arr(i ,j ,k+1) - z_cc_arr(i ,j ,k  );
            dz_phys_lo = z_cc_arr(im,jm,k+1) - z_cc_arr(im,jm,k  );
            gpz_hi  = (p_arr(i ,j ,k+1) - p_arr(i ,j ,k  )) / dz_phys_hi;
            gpz_lo  = (p_arr(im,jm,k+1) - p_arr(im,jm,k  )) / dz_phys_lo;
        } else if (k==khi) {
            dz_phys_hi = z_cc_arr(i ,j ,k  ) - z_cc_arr(i ,j ,k-1);
            dz_phys_lo = z_cc_arr(im,jm,k  ) - z_cc_arr(im,jm,k-1);
            gpz_hi  = (p_arr(i ,j ,k  ) - p_arr(i ,j ,k-1)) / dz_phys_hi;
            gpz_lo  = (p_arr(im,jm,k  ) - p_arr(im,jm,k-1)) / dz_phys_lo;
        } else {
            dz_phys_hi = z_cc_arr(i ,j ,k+1) - z_cc_arr(i ,j ,k-1);
            dz_phys_lo = z_cc_arr(im,jm,k+1) - z_cc_arr(im,jm,k-1);
            gpz_hi  = (p_arr(i ,j ,k+1) - p_arr(i ,j ,k-1)) / dz_phys_hi;
            gpz_lo  = (p_arr(im,jm,k+1) - p_arr(im,jm,k-1)) / dz_phys_lo;
        }
        amrex::Real gp_metric = met_h * myhalf * (gpz_hi + gpz_lo);
        gp -= gp_metric;
    }
    return gp;
}

/**
 * Vertical derivative of a cell-centered quantity, taken with respect to physical
 * height.  Centered in the interior of the domain, one-sided at the bottom and top.
 *
 * @param[in] i x-index
 * @param[in] j y-index
 * @param[in] k z-index
 * @param[in] klo lowest k index of the domain
 * @param[in] khi highest k index of the domain
 * @param[in] q_arr cell-centered quantity to differentiate
 * @param[in] z_cc_arr physical height at cell centers
 * @return dq/dz at (i,j,k)
 */
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
dqdz_cc (int i, int j, int k,
         int klo, int khi,
         const amrex::Array4<const amrex::Real>& q_arr,
         const amrex::Array4<const amrex::Real>& z_cc_arr)
{
    int km = (k == klo) ? k : k-1;
    int kp = (k == khi) ? k : k+1;
    if (kp == km) { return zero; }
    return (q_arr(i,j,kp) - q_arr(i,j,km)) / (z_cc_arr(i,j,kp) - z_cc_arr(i,j,km));
}

/**
 * Non-hydrostatic residual of the vertical pressure gradient, dp'/dz + g rho', brought to
 * the cell center.  On each w-face this residual is exactly gpz + buoyancy as the dycore
 * forms them (with buoyancy_rhopert), so it vanishes wherever the w-equation sees no net
 * vertical force.  In the interior the two face values are combined with the same
 * Delta z weighting that the centered difference of ChainRule implies; at the bottom
 * and top the single interior face is used.
 *
 * @param[in] i x-index
 * @param[in] j y-index
 * @param[in] k z-index
 * @param[in] klo lowest k index of the domain
 * @param[in] khi highest k index of the domain
 * @param[in] grav magnitude of gravity
 * @param[in] p_arr perturbational pressure
 * @param[in] rp_arr perturbational density
 * @param[in] z_cc_arr physical height at cell centers
 * @return dp'/dz + g rho' at (i,j,k)
 */
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
nonhydro_residual_cc (int i, int j, int k,
                      int klo, int khi,
                      const amrex::Real grav,
                      const amrex::Array4<const amrex::Real>& pp_arr,
                      const amrex::Array4<const amrex::Real>& rp_arr,
                      const amrex::Array4<const amrex::Real>& z_cc_arr)
{
    int km = (k == klo) ? k : k-1;
    int kp = (k == khi) ? k : k+1;
    if (kp == km) { return zero; }
    amrex::Real dz_lo = z_cc_arr(i,j,k ) - z_cc_arr(i,j,km);
    amrex::Real dz_hi = z_cc_arr(i,j,kp) - z_cc_arr(i,j,k );
    amrex::Real wtd_rhopert = dz_hi * (rp_arr(i,j,kp) + rp_arr(i,j,k ))
                            + dz_lo * (rp_arr(i,j,k ) + rp_arr(i,j,km));
    return ( (pp_arr(i,j,kp) - pp_arr(i,j,km)) + myhalf * grav * wtd_rhopert )
           / (z_cc_arr(i,j,kp) - z_cc_arr(i,j,km));
}

/**
 * HydrostaticHybrid lateral pressure gradient on the face between cells (i-di,j-dj,k)
 * and (i,j,k), in computational coordinates (without the map factor); see
 * compute_gradp_hse for the derivation.  (di,dj) = (1,0) gives the x-face and (0,1)
 * the y-face.
 *
 * The stencil is linear in (p, rho) for a fixed mesh, so the same function gives both
 * the slow gradient, from (p', rho'), and the fast gradient of the acoustic substeps,
 * from their linearized increments (p'', rho''), which is what keeps the two consistent.
 *
 * @param[in] i x-index of the face
 * @param[in] j y-index of the face
 * @param[in] k z-index of the face
 * @param[in] di 1 for an x-face, else 0
 * @param[in] dj 1 for a y-face, else 0
 * @param[in] dxinv inverse cell size normal to the face
 * @param[in] use_terrain whether to add the terrain term
 * @param[in] klo lowest k index of the domain
 * @param[in] khi highest k index of the domain
 * @param[in] grav magnitude of gravity
 * @param[in] pp_arr perturbational pressure
 * @param[in] rp_arr perturbational (moist) density
 * @param[in] z_cc_arr physical height at cell centers
 * @return the lateral pressure gradient on the face
 */
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
gradp_hse_face (int i, int j, int k, int di, int dj,
                const amrex::Real dxinv,
                const bool use_terrain,
                int klo, int khi,
                const amrex::Real grav,
                const amrex::Array4<const amrex::Real>& pp_arr,
                const amrex::Array4<const amrex::Real>& rp_arr,
                const amrex::Array4<const amrex::Real>& z_cc_arr)
{
    const int im = i - di;
    const int jm = j - dj;

    amrex::Real gp = dxinv * (pp_arr(i,j,k) - pp_arr(im,jm,k));

    if (use_terrain) {
        amrex::Real met_h  = (z_cc_arr(i,j,k) - z_cc_arr(im,jm,k)) * dxinv;
        amrex::Real dz_int = myhalf * (z_cc_arr(i,j,k) - z_cc_arr(im,jm,k));

        // rho' at the midpoint of each of the two extrapolation segments
        amrex::Real rp_hi = rp_arr(i ,j ,k) - myhalf * dz_int * dqdz_cc(i ,j ,k,klo,khi,rp_arr,z_cc_arr);
        amrex::Real rp_lo = rp_arr(im,jm,k) + myhalf * dz_int * dqdz_cc(im,jm,k,klo,khi,rp_arr,z_cc_arr);

        // -dp'/dz in each column: the hydrostatic part plus the non-hydrostatic remainder
        amrex::Real force_hi = grav * rp_hi - nonhydro_residual_cc(i ,j ,k,klo,khi,grav,pp_arr,rp_arr,z_cc_arr);
        amrex::Real force_lo = grav * rp_lo - nonhydro_residual_cc(im,jm,k,klo,khi,grav,pp_arr,rp_arr,z_cc_arr);

        gp += met_h * myhalf * (force_hi + force_lo);
    }
    return gp;
}

#endif
