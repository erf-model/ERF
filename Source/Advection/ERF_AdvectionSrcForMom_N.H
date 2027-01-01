#include "ERF_IndexDefines.H"
#include "ERF_Interpolation.H"

/**
 * Function for computing the advective tendency for the x-component of momentum
 * without metric terms (constant OR stretched dz) and for higher-order stencils
 *
 * @tparam InterpType_H horizontal interpolation type
 * @tparam InterpType_V vertical interpolation type
 * @param[in] i i-index of x-face at which to create tendency
 * @param[in] j j-index of x-face at which to create tendency
 * @param[in] k k-index of x-face at which to create tendency
 * @param[in] rho_u x-component of momentum
 * @param[in] rho_v y-component of momentum
 * @param[in] rho_w z-component of momentum
 * @param[in] interp_u_h horizontal interpolator for x-component velocity
 * @param[in] interp_u_v vertical interpolator for x-component velocity
 * @param[in] mf_ux_inv inverse x map factor on x-faces
 * @param[in] mf_uy_inv inverse y map factor on x-faces
 * @param[in] mf_vx_inv inverse x map factor on y-faces
 * @param[in] dxInv inverse grid spacing in x
 * @param[in] dyInv inverse grid spacing in y
 * @param[in] dzInv inverse grid spacing in z
 * @return advective tendency for x-momentum
 */
template<typename InterpType_H, typename InterpType_V>
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
AdvectionSrcForXMom_N (int i, int j, int k,
                       const amrex::Array4<const amrex::Real>& rho_u,
                       const amrex::Array4<const amrex::Real>& rho_v,
                       const amrex::Array4<const amrex::Real>& rho_w,
                       InterpType_H interp_u_h,
                       InterpType_V interp_u_v,
                       const amrex::Array4<const amrex::Real>& mf_ux_inv,
                       const amrex::Array4<const amrex::Real>& mf_uy_inv,
                       const amrex::Array4<const amrex::Real>& mf_vx_inv,
                       const amrex::Real dxInv, const amrex::Real dyInv, const amrex::Real dzInv)
{
    amrex::Real advectionSrc;

    amrex::Real rho_u_avg_lo, rho_u_avg_hi;
    amrex::Real rho_v_avg_lo, rho_v_avg_hi;
    amrex::Real rho_w_avg_lo, rho_w_avg_hi;

    amrex::Real xflux_hi; amrex::Real xflux_lo;
    amrex::Real yflux_hi; amrex::Real yflux_lo;
    amrex::Real zflux_hi; amrex::Real zflux_lo;

    amrex::Real interp_hi(zero), interp_lo(zero);

    rho_u_avg_hi = myhalf * (rho_u(i+1, j, k) * mf_uy_inv(i+1,j,0) + rho_u(i, j, k) * mf_uy_inv(i,j,0));
    interp_u_h.InterpolateInX(i+1,j,k,0,interp_hi,rho_u_avg_hi);
    xflux_hi = rho_u_avg_hi * interp_hi;

    rho_u_avg_lo = myhalf * (rho_u(i-1, j, k) * mf_uy_inv(i-1,j,0) + rho_u(i, j, k) * mf_uy_inv(i,j,0));
    interp_u_h.InterpolateInX(i,j,k,0,interp_lo,rho_u_avg_lo);
    xflux_lo = rho_u_avg_lo * interp_lo;

    rho_v_avg_hi = myhalf * (rho_v(i, j+1, k) * mf_vx_inv(i,j+1,0) + rho_v(i-1, j+1, k) * mf_vx_inv(i-1,j+1,0));
    interp_u_h.InterpolateInY(i,j+1,k,0,interp_hi,rho_v_avg_hi);
    yflux_hi = rho_v_avg_hi * interp_hi;

    rho_v_avg_lo = myhalf * (rho_v(i, j  , k) * mf_vx_inv(i,j  ,0) + rho_v(i-1, j  , k) * mf_vx_inv(i-1,j  ,0));
    interp_u_h.InterpolateInY(i,j,k,0,interp_lo,rho_v_avg_lo);
    yflux_lo = rho_v_avg_lo * interp_lo;

    rho_w_avg_hi = myhalf * (rho_w(i, j, k+1) + rho_w(i-1, j, k+1));
    interp_u_v.InterpolateInZ(i,j,k+1,0,interp_hi,rho_w_avg_hi);
    zflux_hi = rho_w_avg_hi * interp_hi;

    rho_w_avg_lo = myhalf * (rho_w(i, j, k  ) + rho_w(i-1, j, k  ));
    interp_u_v.InterpolateInZ(i,j,k,0,interp_lo,rho_w_avg_lo);
    zflux_lo = rho_w_avg_lo * interp_lo;

    amrex::Real mfsq = 1 / (mf_ux_inv(i,j,0) * mf_uy_inv(i,j,0));

    advectionSrc = (xflux_hi - xflux_lo) * dxInv * mfsq
                 + (yflux_hi - yflux_lo) * dyInv * mfsq
                 + (zflux_hi - zflux_lo) * dzInv;

    return advectionSrc;
}

/**
 * Function for computing the advective tendency for the y-component of momentum
 * without metric terms and for higher-order stencils
 *
 * @tparam InterpType_H horizontal interpolation type
 * @tparam InterpType_V vertical interpolation type
 * @param[in] i i-index of y-face at which to create tendency
 * @param[in] j j-index of y-face at which to create tendency
 * @param[in] k k-index of y-face at which to create tendency
 * @param[in] rho_u x-component of momentum
 * @param[in] rho_v y-component of momentum
 * @param[in] rho_w z-component of momentum
 * @param[in] interp_v_h horizontal interpolator for y-component velocity
 * @param[in] interp_v_v vertical interpolator for y-component velocity
 * @param[in] mf_uy_inv inverse y map factor on x-faces
 * @param[in] mf_vx_inv inverse x map factor on y-faces
 * @param[in] mf_vy_inv inverse y map factor on y-faces
 * @param[in] dxInv inverse grid spacing in x
 * @param[in] dyInv inverse grid spacing in y
 * @param[in] dzInv inverse grid spacing in z
 * @return advective tendency for y-momentum
 */
template<typename InterpType_H, typename InterpType_V>
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
AdvectionSrcForYMom_N (int i, int j, int k,
                       const amrex::Array4<const amrex::Real>& rho_u,
                       const amrex::Array4<const amrex::Real>& rho_v,
                       const amrex::Array4<const amrex::Real>& rho_w,
                       InterpType_H interp_v_h,
                       InterpType_V interp_v_v,
                       const amrex::Array4<const amrex::Real>& mf_uy_inv,
                       const amrex::Array4<const amrex::Real>& mf_vx_inv,
                       const amrex::Array4<const amrex::Real>& mf_vy_inv,
                       const amrex::Real dxInv, const amrex::Real dyInv, const amrex::Real dzInv)
{
    amrex::Real advectionSrc;

    amrex::Real rho_u_avg_lo, rho_u_avg_hi;
    amrex::Real rho_v_avg_lo, rho_v_avg_hi;
    amrex::Real rho_w_avg_lo, rho_w_avg_hi;

    amrex::Real xflux_hi; amrex::Real xflux_lo;
    amrex::Real yflux_hi; amrex::Real yflux_lo;
    amrex::Real zflux_hi; amrex::Real zflux_lo;

    amrex::Real interp_hi(zero), interp_lo(zero);

    rho_u_avg_hi = myhalf * (rho_u(i+1, j, k) * mf_uy_inv(i+1,j  ,0) + rho_u(i+1, j-1, k) * mf_uy_inv(i+1,j-1,0));
    interp_v_h.InterpolateInX(i+1,j,k,0,interp_hi,rho_u_avg_hi);
    xflux_hi = rho_u_avg_hi * interp_hi;

    rho_u_avg_lo = myhalf * (rho_u(i  , j, k) * mf_uy_inv(i  ,j  ,0) + rho_u(i  , j-1, k) * mf_uy_inv(i  ,j-1,0));
    interp_v_h.InterpolateInX(i,j,k,0,interp_lo,rho_u_avg_lo);
    xflux_lo = rho_u_avg_lo * interp_lo;

    rho_v_avg_hi = myhalf * (rho_v(i, j, k) * mf_vx_inv(i  ,j  ,0) + rho_v(i, j+1, k) * mf_vx_inv(i  ,j+1,0));
    interp_v_h.InterpolateInY(i,j+1,k,0,interp_hi,rho_v_avg_hi);
    yflux_hi = rho_v_avg_hi * interp_hi;

    rho_v_avg_lo = myhalf * (rho_v(i, j, k) * mf_vx_inv(i  ,j  ,0) + rho_v(i, j-1, k) * mf_vx_inv(i  ,j-1,0));
    interp_v_h.InterpolateInY(i,j,k,0,interp_lo,rho_v_avg_lo);
    yflux_lo = rho_v_avg_lo * interp_lo;

    rho_w_avg_hi = myhalf * (rho_w(i, j, k+1) + rho_w(i, j-1, k+1));
    interp_v_v.InterpolateInZ(i,j,k+1,0,interp_hi,rho_w_avg_hi);
    zflux_hi = rho_w_avg_hi * interp_hi;

    rho_w_avg_lo = myhalf * (rho_w(i, j, k  ) + rho_w(i, j-1, k  ));
    interp_v_v.InterpolateInZ(i,j,k  ,0,interp_lo,rho_w_avg_lo);
    zflux_lo = rho_w_avg_lo * interp_lo;

    amrex::Real mfsq = 1 / (mf_vx_inv(i,j,0) * mf_vy_inv(i,j,0));

    advectionSrc = (xflux_hi - xflux_lo) * dxInv * mfsq
                 + (yflux_hi - yflux_lo) * dyInv * mfsq
                 + (zflux_hi - zflux_lo) * dzInv;

    return advectionSrc;
}

/**
 * Function for computing the advective tendency for the z-component of momentum
 * without metric terms and for higher-order stencils
 *
 * @tparam InterpType_H horizontal interpolation type
 * @tparam InterpType_V vertical interpolation type
 * @tparam WallInterpType wall-aware vertical interpolation type
 * @param[in] i i-index of z-face at which to create tendency
 * @param[in] j j-index of z-face at which to create tendency
 * @param[in] k k-index of z-face at which to create tendency
 * @param[in] rho_u x-component of momentum
 * @param[in] rho_v y-component of momentum
 * @param[in] rho_w z-component of momentum
 * @param[in] w     z-component of velocity
 * @param[in] interp_w_h horizontal interpolator for z-component velocity
 * @param[in] interp_w_v vertical interpolator for z-component velocity
 * @param[in] interp_w_wall wall-aware vertical interpolator for z-component velocity
 * @param[in] mf_mx x map factor on cell centers
 * @param[in] mf_my y map factor on cell centers
 * @param[in] mf_uy_inv inverse y map factor on x-faces
 * @param[in] mf_vx_inv inverse x map factor on y-faces
 * @param[in] vert_adv_type vertical advection stencil
 * @param[in] lo_z_face minimum z-face k-index at this level
 * @param[in] hi_z_face maximum z-face k-index at this level
 * @param[in] dxInv inverse grid spacing in x
 * @param[in] dyInv inverse grid spacing in y
 * @param[in] dzInv inverse grid spacing in z
 * @return advective tendency for z-momentum
 */
template<typename InterpType_H, typename InterpType_V, typename WallInterpType>
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
amrex::Real
AdvectionSrcForZMom_N (int i, int j, int k,
                       const amrex::Array4<const amrex::Real>& rho_u,
                       const amrex::Array4<const amrex::Real>& rho_v,
                       const amrex::Array4<const amrex::Real>& rho_w,
                       const amrex::Array4<const amrex::Real>& w,
                       InterpType_H   interp_w_h,
                       InterpType_V   interp_w_v,
                       WallInterpType interp_w_wall,
                       const amrex::Array4<const amrex::Real>& mf_mx,
                       const amrex::Array4<const amrex::Real>& mf_my,
                       const amrex::Array4<const amrex::Real>& mf_uy_inv,
                       const amrex::Array4<const amrex::Real>& mf_vx_inv,
                       const AdvType vert_adv_type,
                       const int lo_z_face, const int hi_z_face,
                       const amrex::Real dxInv, const amrex::Real dyInv, const amrex::Real dzInv)
{

    amrex::Real advectionSrc;

    amrex::Real rho_u_avg_lo, rho_u_avg_hi;
    amrex::Real rho_v_avg_lo, rho_v_avg_hi;
    amrex::Real rho_w_avg_lo, rho_w_avg_hi;

    amrex::Real xflux_hi; amrex::Real xflux_lo;
    amrex::Real yflux_hi; amrex::Real yflux_lo;
    amrex::Real zflux_hi; amrex::Real zflux_lo;

    amrex::Real interp_hi(zero), interp_lo(zero);

    rho_u_avg_hi = myhalf * (rho_u(i+1, j, k) + rho_u(i+1, j, k-1)) * mf_uy_inv(i+1,j  ,0);
    interp_w_h.InterpolateInX(i+1,j,k,0,interp_hi,rho_u_avg_hi);
    xflux_hi = rho_u_avg_hi * interp_hi;

    rho_u_avg_lo = myhalf * (rho_u(i  , j, k) + rho_u(i  , j, k-1)) * mf_uy_inv(i  ,j  ,0);
    interp_w_h.InterpolateInX(i,j,k,0,interp_lo,rho_u_avg_lo);
    xflux_lo = rho_u_avg_lo * interp_lo;

    rho_v_avg_hi = myhalf * (rho_v(i, j+1, k) + rho_v(i, j+1, k-1)) * mf_vx_inv(i  ,j+1,0);
    interp_w_h.InterpolateInY(i,j+1,k,0,interp_hi,rho_v_avg_hi);
    yflux_hi = rho_v_avg_hi * interp_hi;

    rho_v_avg_lo = myhalf * (rho_v(i, j  , k) + rho_v(i, j  , k-1)) * mf_vx_inv(i  ,j  ,0);
    interp_w_h.InterpolateInY(i,j,k,0,interp_lo,rho_v_avg_lo);
    yflux_lo = rho_v_avg_lo * interp_lo;

    // int l_spatial_order_hi = std::min(std::min(vert_spatial_order, 2*(hi_z_face-k)), 2*(k+1));
    // If k == hi_z_face-1, l_spatial_order_hi = 2
    // If k == hi_z_face-2, l_spatial_order_hi = std::min(vert_spatial_order, 4);
    // If k == lo_z+face+1, l_spatial_order_hi = std::min(vert_spatial_order, 4);

    if (k == hi_z_face) {
        zflux_hi =  rho_w(i,j,k) * w(i,j,k);
    } else {
        rho_w_avg_hi = myhalf * (rho_w(i,j,k) + rho_w(i,j,k+1));
        // The center next to the top or bottom face is second order, seen from either side
        if (k == hi_z_face-1 || k == lo_z_face) {
            interp_w_wall.InterpolateInZ(i,j,k+1,0,interp_hi,rho_w_avg_hi,AdvType::Centered_2nd);
        } else if (k == hi_z_face-2 || k == lo_z_face+1) {
            if (vert_adv_type != AdvType::Centered_2nd && vert_adv_type != AdvType::Upwind_3rd) {
               interp_w_wall.InterpolateInZ(i,j,k+1,0,interp_hi,rho_w_avg_hi,AdvType::Centered_4th);
            } else {
               interp_w_wall.InterpolateInZ(i,j,k+1,0,interp_hi,rho_w_avg_hi,vert_adv_type);
            }
        } else {
            interp_w_v.InterpolateInZ(i,j,k+1,0,interp_hi,rho_w_avg_hi);
        }
        zflux_hi = rho_w_avg_hi * interp_hi;
    }

    // int l_spatial_order_lo = std::min(std::min(vert_spatial_order, 2*(hi_z_face+1-k)), 2*k);
    // If k == lo_z_face+1, l_spatial_order_hi = 2
    // If k == lo_z_face+2, l_spatial_order_hi = std::min(vert_spatial_order, 4);
    // If k == hi_z_face-1, l_spatial_order_hi = std::min(vert_spatial_order, 4);

    if (k == lo_z_face) {
        zflux_lo = rho_w(i,j,k) * w(i,j,k);
    } else {
        rho_w_avg_lo = myhalf * (rho_w(i,j,k) + rho_w(i,j,k-1));
        if (k == lo_z_face+1 || k == hi_z_face) {
            interp_w_wall.InterpolateInZ(i,j,k,0,interp_lo,rho_w_avg_lo,AdvType::Centered_2nd);
        } else if (k == lo_z_face+2 || k == hi_z_face-1) {
            if (vert_adv_type != AdvType::Centered_2nd && vert_adv_type != AdvType::Upwind_3rd) {
                interp_w_wall.InterpolateInZ(i,j,k,0,interp_lo,rho_w_avg_lo,AdvType::Centered_4th);
            } else {
                interp_w_wall.InterpolateInZ(i,j,k,0,interp_lo,rho_w_avg_lo,vert_adv_type);
            }
        } else {
            interp_w_v.InterpolateInZ(i,j,k,0,interp_lo,rho_w_avg_lo);
        }
        zflux_lo = rho_w_avg_lo * interp_lo;
    }

    amrex::Real mfsq = mf_mx(i,j,0) * mf_my(i,j,0);

    advectionSrc = (xflux_hi - xflux_lo) * dxInv * mfsq
                 + (yflux_hi - yflux_lo) * dyInv * mfsq
                 + (zflux_hi - zflux_lo) * dzInv;

    return advectionSrc;
}

/**
 * Wrapper function for computing the advective tendency w/ spatial order > two
 *
 * @tparam InterpType_H horizontal interpolation type
 * @tparam InterpType_V vertical interpolation type
 * @tparam WallInterpType wall-aware vertical interpolation type
 * @param[in] bxx box over which x-momentum is updated
 * @param[in] bxy box over which y-momentum is updated
 * @param[in] bxz box over which z-momentum is updated
 * @param[out] rho_u_rhs tendency for the x-momentum equation
 * @param[out] rho_v_rhs tendency for the y-momentum equation
 * @param[out] rho_w_rhs tendency for the z-momentum equation
 * @param[in] rho_u x-component of momentum
 * @param[in] rho_v y-component of momentum
 * @param[in] rho_w z-component of momentum
 * @param[in] u x-component of velocity
 * @param[in] v y-component of velocity
 * @param[in] w z-component of velocity
 * @param[in] cellSizeInv inverse grid spacing
 * @param[in] stretched_dz_d device vector of vertical cell spacing
 * @param[in] mf_mx x map factor on cell centers
 * @param[in] mf_ux_inv inverse x map factor on x-faces
 * @param[in] mf_vx_inv inverse x map factor on y-faces
 * @param[in] mf_my y map factor on cell centers
 * @param[in] mf_uy_inv inverse y map factor on x-faces
 * @param[in] mf_vy_inv inverse y map factor on y-faces
 * @param[in] upw_frac_h horizontal upwind blending fraction
 * @param[in] upw_frac_v vertical upwind blending fraction
 * @param[in] vert_adv_type vertical advection stencil
 * @param[in] lo_z_face minimum z-face k-index at this level
 * @param[in] hi_z_face maximum z-face k-index at this level
 */
template<typename InterpType_H, typename InterpType_V, typename WallInterpType>
void
AdvectionSrcForMomWrapper_N (const amrex::Box& bxx, const amrex::Box& bxy, const amrex::Box& bxz,
                             const amrex::Array4<amrex::Real>& rho_u_rhs,
                             const amrex::Array4<amrex::Real>& rho_v_rhs,
                             const amrex::Array4<amrex::Real>& rho_w_rhs,
                             const amrex::Array4<const amrex::Real>& rho_u,
                             const amrex::Array4<const amrex::Real>& rho_v,
                             const amrex::Array4<const amrex::Real>& rho_w,
                             const amrex::Array4<const amrex::Real>& u,
                             const amrex::Array4<const amrex::Real>& v,
                             const amrex::Array4<const amrex::Real>& w,
                             const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
                             const amrex::Gpu::DeviceVector<amrex::Real>& stretched_dz_d,
                             const amrex::Array4<const amrex::Real>& mf_mx,
                             const amrex::Array4<const amrex::Real>& mf_ux_inv,
                             const amrex::Array4<const amrex::Real>& mf_vx_inv,
                             const amrex::Array4<const amrex::Real>& mf_my,
                             const amrex::Array4<const amrex::Real>& mf_uy_inv,
                             const amrex::Array4<const amrex::Real>& mf_vy_inv,
                             const amrex::Real upw_frac_h,
                             const amrex::Real upw_frac_v,
                             const AdvType vert_adv_type,
                             const int lo_z_face, const int hi_z_face)
{
    // Instantiate the appropriate structs
    InterpType_H interp_u_h(u, upw_frac_h); InterpType_V interp_u_v(u, upw_frac_v); // X-MOM
    InterpType_H interp_v_h(v, upw_frac_h); InterpType_V interp_v_v(v, upw_frac_v); // Y-MOM
    InterpType_H interp_w_h(w, upw_frac_h); InterpType_V interp_w_v(w, upw_frac_v); // Z-MOM
    WallInterpType interp_w_wall(w, upw_frac_v); // Z-MOM @ wall

    auto dxInv = cellSizeInv[0];
    auto dyInv = cellSizeInv[1];

    auto dz_ptr = stretched_dz_d.data();

    amrex::ParallelFor(bxx,
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        auto dzInv = one/dz_ptr[k];
        rho_u_rhs(i, j, k) = -AdvectionSrcForXMom_N(i, j, k, rho_u, rho_v, rho_w,
                                                    interp_u_h, interp_u_v,
                                                    mf_ux_inv, mf_uy_inv, mf_vx_inv,
                                                    dxInv, dyInv, dzInv);
    });

    amrex::ParallelFor(bxy,
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        auto dzInv = one/dz_ptr[k];
        rho_v_rhs(i, j, k) = -AdvectionSrcForYMom_N(i, j, k, rho_u, rho_v, rho_w,
                                                    interp_v_h, interp_v_v,
                                                    mf_uy_inv, mf_vx_inv, mf_vy_inv,
                                                    dxInv, dyInv, dzInv);
    });

    const int n_dz = static_cast<int>(stretched_dz_d.size());
    amrex::ParallelFor(bxz,
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        // dz_ptr holds cell widths (0 .. n_dz-1); when z is periodic (lo_z_face < 0),
        // faces k == 0 and k == n_dz wrap across cells 0 and n_dz-1
        auto dzInv = (k <= 0)    ? ((lo_z_face < 0) ? two / (dz_ptr[0] + dz_ptr[n_dz-1]) : one / dz_ptr[0]) :
                     (k >= n_dz) ? ((lo_z_face < 0) ? two / (dz_ptr[0] + dz_ptr[n_dz-1]) : one / dz_ptr[n_dz-1]) :
                                   two / (dz_ptr[k] + dz_ptr[k-1]);
        rho_w_rhs(i, j, k) = -AdvectionSrcForZMom_N(i, j, k, rho_u, rho_v, rho_w, w,
                                                    interp_w_h, interp_w_v, interp_w_wall,
                                                    mf_mx, mf_my, mf_uy_inv, mf_vx_inv,
                                                    vert_adv_type, lo_z_face, hi_z_face,
                                                    dxInv, dyInv, dzInv);
    });
}

/**
 * Wrapper function for computing the advective tendency w/ spatial order > two
 *
 * @tparam InterpType_H horizontal interpolation type
 * @param[in] bxx box over which x-momentum is updated
 * @param[in] bxy box over which y-momentum is updated
 * @param[in] bxz box over which z-momentum is updated
 * @param[out] rho_u_rhs tendency for the x-momentum equation
 * @param[out] rho_v_rhs tendency for the y-momentum equation
 * @param[out] rho_w_rhs tendency for the z-momentum equation
 * @param[in] rho_u x-component of momentum
 * @param[in] rho_v y-component of momentum
 * @param[in] rho_w z-component of momentum
 * @param[in] u x-component of velocity
 * @param[in] v y-component of velocity
 * @param[in] w z-component of velocity
 * @param[in] cellSizeInv inverse grid spacing
 * @param[in] stretched_dz_d device vector of vertical cell spacing
 * @param[in] mf_mx x map factor on cell centers
 * @param[in] mf_ux_inv inverse x map factor on x-faces
 * @param[in] mf_vx_inv inverse x map factor on y-faces
 * @param[in] mf_my y map factor on cell centers
 * @param[in] mf_uy_inv inverse y map factor on x-faces
 * @param[in] mf_vy_inv inverse y map factor on y-faces
 * @param[in] upw_frac_h horizontal upwind blending fraction
 * @param[in] upw_frac_v vertical upwind blending fraction
 * @param[in] vert_adv_type vertical advection stencil
 * @param[in] lo_z_face minimum z-face k-index at this level
 * @param[in] hi_z_face maximum z-face k-index at this level
 */
template<typename InterpType_H>
void
AdvectionSrcForMomVert_N (const amrex::Box& bxx, const amrex::Box& bxy, const amrex::Box& bxz,
                          const amrex::Array4<amrex::Real>& rho_u_rhs,
                          const amrex::Array4<amrex::Real>& rho_v_rhs,
                          const amrex::Array4<amrex::Real>& rho_w_rhs,
                          const amrex::Array4<const amrex::Real>& rho_u,
                          const amrex::Array4<const amrex::Real>& rho_v,
                          const amrex::Array4<const amrex::Real>& rho_w,
                          const amrex::Array4<const amrex::Real>& u,
                          const amrex::Array4<const amrex::Real>& v,
                          const amrex::Array4<const amrex::Real>& w,
                          const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
                          const amrex::Gpu::DeviceVector<amrex::Real>& stretched_dz_d,
                          const amrex::Array4<const amrex::Real>& mf_mx,
                          const amrex::Array4<const amrex::Real>& mf_ux_inv,
                          const amrex::Array4<const amrex::Real>& mf_vx_inv,
                          const amrex::Array4<const amrex::Real>& mf_my,
                          const amrex::Array4<const amrex::Real>& mf_uy_inv,
                          const amrex::Array4<const amrex::Real>& mf_vy_inv,
                          const amrex::Real upw_frac_h,
                          const amrex::Real upw_frac_v,
                          const AdvType vert_adv_type,
                          const int lo_z_face, const int hi_z_face)
{
    if (vert_adv_type == AdvType::Centered_2nd) {
        AdvectionSrcForMomWrapper_N<InterpType_H,CENTERED2,UPWINDALL>(bxx, bxy, bxz,
                                                                      rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                      rho_u, rho_v, rho_w, u, v, w,
                                                                      cellSizeInv, stretched_dz_d,
                                                                      mf_mx, mf_ux_inv, mf_vx_inv,
                                                                      mf_my, mf_uy_inv, mf_vy_inv,
                                                                      upw_frac_h, upw_frac_v,
                                                                      vert_adv_type,
                                                                      lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Upwind_3rd) {
        AdvectionSrcForMomWrapper_N<InterpType_H,UPWIND3,UPWINDALL>(bxx, bxy, bxz,
                                                                    rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                    rho_u, rho_v, rho_w, u, v, w,
                                                                    cellSizeInv, stretched_dz_d,
                                                                    mf_mx, mf_ux_inv, mf_vx_inv,
                                                                    mf_my, mf_uy_inv, mf_vy_inv,
                                                                    upw_frac_h, upw_frac_v,
                                                                    vert_adv_type,
                                                                    lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Centered_4th) {
        AdvectionSrcForMomWrapper_N<InterpType_H,CENTERED4,UPWINDALL>(bxx, bxy, bxz,
                                                                      rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                      rho_u, rho_v, rho_w, u, v, w,
                                                                      cellSizeInv, stretched_dz_d,
                                                                      mf_mx, mf_ux_inv, mf_vx_inv,
                                                                      mf_my, mf_uy_inv, mf_vy_inv,
                                                                      upw_frac_h, upw_frac_v,
                                                                      vert_adv_type,
                                                                      lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Upwind_5th) {
        AdvectionSrcForMomWrapper_N<InterpType_H,UPWIND5,UPWINDALL>(bxx, bxy, bxz,
                                                                    rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                    rho_u, rho_v, rho_w, u, v, w,
                                                                    cellSizeInv, stretched_dz_d,
                                                                    mf_mx, mf_ux_inv, mf_vx_inv,
                                                                    mf_my, mf_uy_inv, mf_vy_inv,
                                                                    upw_frac_h, upw_frac_v,
                                                                    vert_adv_type,
                                                                    lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Centered_6th) {
        AdvectionSrcForMomWrapper_N<InterpType_H,CENTERED6,UPWINDALL>(bxx, bxy, bxz,
                                                                      rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                      rho_u, rho_v, rho_w, u, v, w,
                                                                      cellSizeInv, stretched_dz_d,
                                                                      mf_mx, mf_ux_inv, mf_vx_inv,
                                                                      mf_my, mf_uy_inv, mf_vy_inv,
                                                                      upw_frac_h, upw_frac_v,
                                                                      vert_adv_type,
                                                                      lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Weno_3) {
        AdvectionSrcForMomWrapper_N<InterpType_H,WENO3,UPWINDALL>(bxx, bxy, bxz,
                                                                  rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                  rho_u, rho_v, rho_w, u, v, w,
                                                                  cellSizeInv, stretched_dz_d,
                                                                  mf_mx, mf_ux_inv, mf_vx_inv,
                                                                  mf_my, mf_uy_inv, mf_vy_inv,
                                                                  upw_frac_h, upw_frac_v,
                                                                  vert_adv_type,
                                                                  lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Weno_3Z) {
        AdvectionSrcForMomWrapper_N<InterpType_H,WENO_Z3,UPWINDALL>(bxx, bxy, bxz,
                                                                    rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                    rho_u, rho_v, rho_w, u, v, w,
                                                                    cellSizeInv, stretched_dz_d,
                                                                    mf_mx, mf_ux_inv, mf_vx_inv,
                                                                    mf_my, mf_uy_inv, mf_vy_inv,
                                                                    upw_frac_h, upw_frac_v,
                                                                    vert_adv_type,
                                                                    lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Weno_3MZQ) {
        AdvectionSrcForMomWrapper_N<InterpType_H,WENO_MZQ3,UPWINDALL>(bxx, bxy, bxz,
                                                                      rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                      rho_u, rho_v, rho_w, u, v, w,
                                                                      cellSizeInv, stretched_dz_d,
                                                                      mf_mx, mf_ux_inv, mf_vx_inv,
                                                                      mf_my, mf_uy_inv, mf_vy_inv,
                                                                      upw_frac_h, upw_frac_v,
                                                                      vert_adv_type,
                                                                      lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Weno_5) {
        AdvectionSrcForMomWrapper_N<InterpType_H,WENO5,UPWINDALL>(bxx, bxy, bxz,
                                                                  rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                  rho_u, rho_v, rho_w, u, v, w,
                                                                  cellSizeInv, stretched_dz_d,
                                                                  mf_mx, mf_ux_inv, mf_vx_inv,
                                                                  mf_my, mf_uy_inv, mf_vy_inv,
                                                                  upw_frac_h, upw_frac_v,
                                                                  vert_adv_type,
                                                                  lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Weno_5Z) {
        AdvectionSrcForMomWrapper_N<InterpType_H,WENO_Z5,UPWINDALL>(bxx, bxy, bxz,
                                                                    rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                    rho_u, rho_v, rho_w, u, v, w,
                                                                    cellSizeInv, stretched_dz_d,
                                                                    mf_mx, mf_ux_inv, mf_vx_inv,
                                                                    mf_my, mf_uy_inv, mf_vy_inv,
                                                                    upw_frac_h, upw_frac_v,
                                                                    vert_adv_type,
                                                                    lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Weno_7) {
        AdvectionSrcForMomWrapper_N<InterpType_H,WENO7,UPWINDALL>(bxx, bxy, bxz,
                                                                  rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                  rho_u, rho_v, rho_w, u, v, w,
                                                                  cellSizeInv, stretched_dz_d,
                                                                  mf_mx, mf_ux_inv, mf_vx_inv,
                                                                  mf_my, mf_uy_inv, mf_vy_inv,
                                                                  upw_frac_h, upw_frac_v,
                                                                  vert_adv_type,
                                                                  lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Weno_7Z) {
        AdvectionSrcForMomWrapper_N<InterpType_H,WENO_Z7,UPWINDALL>(bxx, bxy, bxz,
                                                                    rho_u_rhs, rho_v_rhs, rho_w_rhs,
                                                                    rho_u, rho_v, rho_w, u, v, w,
                                                                    cellSizeInv, stretched_dz_d,
                                                                    mf_mx, mf_ux_inv, mf_vx_inv,
                                                                    mf_my, mf_uy_inv, mf_vy_inv,
                                                                    upw_frac_h, upw_frac_v,
                                                                    vert_adv_type,
                                                                    lo_z_face, hi_z_face);
    } else {
        AMREX_ASSERT_WITH_MESSAGE(false, "Unknown advection scheme!");
    }
}
