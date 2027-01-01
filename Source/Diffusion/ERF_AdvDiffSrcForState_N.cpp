#include "ERF_Advection.H"
#include "ERF_AdvectionSrcForScalars.H"
#include "ERF_Diffusion.H"
#include "ERF_ScalarDiffusion.H"
#include "ERF_NativeScalarDiffusion.H"
#include "ERF_EddyViscosity.H"

using namespace amrex;

/** What the combined face kernels need for one scalar component. */
struct CombinedScalarFluxArgs
{
    Box bx;
    ScalarDiffusionFaceFlux_N diffusion;
    ScalarDiffusionCoefficientMode mode;
    ScalarDiffusionCoefficients coefficients;
    ScalarDiffusionRawFluxDiagnostic diagnostic;
    GpuArray<Array4<const Real>, AMREX_SPACEDIM> mom;  // mass flux on each face
    GpuArray<Array4<const Real>, AMREX_SPACEDIM> upw;  // its sign picks the upwind side
    GpuArray<Array4<Real>, AMREX_SPACEDIM> flx;
    int flux_comp;
    Real upw_frac_h;
    Real upw_frac_v;
    Real vert_diff_fac;                                // explicit part of the vertical diffusion
    Array4<const Real> mf_mx;
    Array4<const Real> mf_my;
};

/** Advective plus diffusive flux on the x- and y-faces. */
template <typename Interp>
void
BuildCombinedScalarFluxes_XY (const CombinedScalarFluxArgs& a)
{
    const Interp interp(a.diffusion.scalar, a.upw_frac_h);
    const auto diffusion    = a.diffusion;
    const auto mode         = a.mode;
    const auto coefficients = a.coefficients;
    const int  scalar_comp  = a.diffusion.scalar_comp;
    const int  flux_comp    = a.flux_comp;
    const auto xmom = a.mom[0]; const auto upw_x = a.upw[0]; const auto xflx = a.flx[0];
    const auto ymom = a.mom[1]; const auto upw_y = a.upw[1]; const auto yflx = a.flx[1];

    ParallelFor(surroundingNodes(a.bx,0), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real q(zero);
        interp.InterpolateInX(i,j,k,scalar_comp,q,upw_x(i,j,k));
        const Real coeff = ScalarDiffusionFaceCoefficient(
            mode, diffusion.density, diffusion.rho_comp, diffusion.mu_turb, coefficients,
            i, j, k, 1, 0, 0, coefficients.eddy_h_comp);
        xflx(i,j,k,flux_comp) = xmom(i,j,k) * q + diffusion.X(i,j,k,coeff);
    });
    ParallelFor(surroundingNodes(a.bx,1), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real q(zero);
        interp.InterpolateInY(i,j,k,scalar_comp,q,upw_y(i,j,k));
        const Real coeff = ScalarDiffusionFaceCoefficient(
            mode, diffusion.density, diffusion.rho_comp, diffusion.mu_turb, coefficients,
            i, j, k, 0, 1, 0, coefficients.eddy_h_comp);
        yflx(i,j,k,flux_comp) = ymom(i,j,k) * q + diffusion.Y(i,j,k,coeff);
    });
}

/**
 * Advective plus diffusive flux on the z-faces. The advective divergence multiplies the
 * vertical difference by m_x m_y and the diffusive one does not, so the diffusive flux is
 * divided by m_x m_y here (as AddScalarDiffusionRefluxFluxes_N does).
 */
template <typename Interp>
void
BuildCombinedScalarFluxes_Z (const CombinedScalarFluxArgs& a)
{
    const Interp interp(a.diffusion.scalar, a.upw_frac_v);
    const auto diffusion    = a.diffusion;
    const auto mode         = a.mode;
    const auto coefficients = a.coefficients;
    const auto diagnostic   = a.diagnostic;
    const int  scalar_comp  = a.diffusion.scalar_comp;
    const int  flux_comp    = a.flux_comp;
    const Real fac          = a.vert_diff_fac;
    const auto zmom = a.mom[2]; const auto upw_z = a.upw[2]; const auto zflx = a.flx[2];
    const auto mf_mx = a.mf_mx; const auto mf_my = a.mf_my;

    ParallelFor(surroundingNodes(a.bx,2), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real q(zero);
        interp.InterpolateInZ(i,j,k,scalar_comp,q,upw_z(i,j,k));
        const Real coeff = ScalarDiffusionFaceCoefficient(
            mode, diffusion.density, diffusion.rho_comp, diffusion.mu_turb, coefficients,
            i, j, k, 0, 0, 1, coefficients.eddy_v_comp);
        const Real raw = diffusion.Z(i,j,k,coeff);
        if (diagnostic.enabled && (diagnostic.write_on_surface || !diffusion.on_surface_z(k))) {
            diagnostic.z(i,j,k,diagnostic.z_comp) = raw;
        }
        zflx(i,j,k,flux_comp) = zmom(i,j,k) * q + fac * raw / (mf_mx(i,j,0) * mf_my(i,j,0));
    });
}

namespace {

template <typename T> struct InterpTag { using type = T; };

struct BuildXY {
    const CombinedScalarFluxArgs& a;
    template <typename T> void operator() (InterpTag<T>) const { BuildCombinedScalarFluxes_XY<T>(a); }
};

struct BuildZ {
    const CombinedScalarFluxArgs& a;
    template <typename T> void operator() (InterpTag<T>) const { BuildCombinedScalarFluxes_Z<T>(a); }
};

/** Call op with the interpolation type of an advection scheme. */
template <typename Op>
void
WithInterpType (const AdvType adv_type, const Op& op)
{
    switch (adv_type) {
    case AdvType::Centered_2nd:  op(InterpTag<CENTERED2>{}); break;
    case AdvType::Upwind_3rd:    op(InterpTag<UPWIND3>{});   break;
    case AdvType::Upwind_3rd_SL: op(InterpTag<UPWIND3SL>{}); break;
    case AdvType::Centered_4th:  op(InterpTag<CENTERED4>{}); break;
    case AdvType::Upwind_5th:    op(InterpTag<UPWIND5>{});   break;
    case AdvType::Centered_6th:  op(InterpTag<CENTERED6>{}); break;
    case AdvType::Weno_3:        op(InterpTag<WENO3>{});     break;
    case AdvType::Weno_5:        op(InterpTag<WENO5>{});     break;
    case AdvType::Weno_7:        op(InterpTag<WENO7>{});     break;
    case AdvType::Weno_3Z:       op(InterpTag<WENO_Z3>{});   break;
    case AdvType::Weno_3MZQ:     op(InterpTag<WENO_MZQ3>{}); break;
    case AdvType::Weno_5Z:       op(InterpTag<WENO_Z5>{});   break;
    case AdvType::Weno_7Z:       op(InterpTag<WENO_Z7>{});   break;
    default: Abort("AdvDiffSrcForScalars_N: unknown advection scheme!");
    }
}

bool
IsWeno (const AdvType t)
{
    return t == AdvType::Weno_3  || t == AdvType::Weno_5    || t == AdvType::Weno_7  ||
           t == AdvType::Weno_3Z || t == AdvType::Weno_3MZQ || t == AdvType::Weno_5Z ||
           t == AdvType::Weno_7Z;
}

} // namespace

/**
 * Advection and diffusion of cell-centered scalars on a grid with constant dz and no terrain,
 * from one flux on each face: the same tendency, to roundoff, as AdvectionSrcForScalars
 * followed by DiffusionSrcForState_N, with half the kernels and less memory traffic.
 *
 * On return flx_arr holds the sum of the advective and diffusive fluxes, which is what the flux
 * registers take. Immersed-wall and countergradient fluxes are not included: the caller uses
 * the separate routines for those.
 *
 * @param[in]  xflux,yflux,zflux scratch for the diffusive fluxes, used only next to open boundaries
 * @param[in]  bc_ptr_d boundary conditions, on the device
 * @param[in]  bc_ptr_h boundary conditions, on the host
 * The other arguments are those of AdvectionSrcForScalars and DiffusionSrcForState_N.
 */
void
AdvDiffSrcForScalars_N (const Box& bx, const Box& domain,
                        const int start_comp, const int num_comp,
                        const Array4<const Real>& avg_xmom,
                        const Array4<const Real>& avg_ymom,
                        const Array4<const Real>& avg_zmom,
                        const Array4<const Real>& upw_x,
                        const Array4<const Real>& upw_y,
                        const Array4<const Real>& upw_z,
                        const Array4<const Real>& u,
                        const Array4<const Real>& v,
                        const Array4<const Real>& cell_data,
                        const Array4<const Real>& cell_prim,
                        const Array4<Real>& cell_rhs,
                        const GpuArray<const Array4<Real>, AMREX_SPACEDIM>& flx_arr,
                        const Array4<Real>& xflux,
                        const Array4<Real>& yflux,
                        const Array4<Real>& zflux,
                        const Array4<const Real>& detJ,
                        const GpuArray<Real, AMREX_SPACEDIM>& cellSizeInv,
                        const Array4<const Real>& mf_mx,
                        const Array4<const Real>& mf_ux,
                        const Array4<const Real>& mf_vx,
                        const Array4<const Real>& mf_my,
                        const Array4<const Real>& mf_uy,
                        const Array4<const Real>& mf_vy,
                        const AdvType horiz_adv_type,
                        const AdvType vert_adv_type,
                        const Real horiz_upw_frac,
                        const Real vert_upw_frac,
                              Array4<Real>& hfx_x,
                              Array4<Real>& hfx_y,
                              Array4<Real>& hfx_z,
                              Array4<Real>& qfx1_x,
                              Array4<Real>& qfx1_y,
                              Array4<Real>& qfx1_z,
                              Array4<Real>& qfx2_z,
                        const Array4<const Real>& mu_turb,
                        const SolverChoice& solverChoice,
                        const int level,
                        const BCRec* bc_ptr_d,
                        const BCRec* bc_ptr_h,
                        const bool use_SurfLayer,
                        const Vector<std::unique_ptr<SurfaceLayer>>& SurfLayer,
                        const Real implicit_fac)
{
    BL_PROFILE("AdvDiffSrcForScalars_N()");

    // As in BuildScalarAdvectionFluxes, a WENO scheme is used in all three directions
    if (!IsWeno(horiz_adv_type) && IsWeno(vert_adv_type)) {
        Abort("AdvDiffSrcForScalars_N: WENO must be selected for both the horizontal and the vertical");
    }
    const AdvType z_adv_type = IsWeno(horiz_adv_type) ? horiz_adv_type : vert_adv_type;

#include "ERF_SetupScalarDiffusion.H"
    amrex::ignore_unused(zbx);

    for (int n(0); n<num_comp; ++n) {
        const int qty_index = start_comp + n;
        const NativeScalarDiffusionPolicy native_policy =
            ResolveNativeScalarDiffusionPolicy(qty_index, diffChoice);
        const ScalarDiffusionFluxPolicy flux_policy = MakeNativeScalarDiffusionFluxPolicy_N(
            native_policy, {l_consA, l_turb},
            {SurfLayer_xlo, SurfLayer_xhi, SurfLayer_ylo, SurfLayer_yhi, SurfLayer_zlo, SurfLayer_zhi},
            hfx_x, hfx_y, hfx_z, qfx1_x, qfx1_y, qfx1_z, qfx2_z);

        CombinedScalarFluxArgs a;
        a.bx = bx;
        a.diffusion = {cell_prim, native_policy.scalar_comp, cell_data, Rho_comp, mu_turb, u, v,
                       mf_ux, mf_uy, mf_vx, mf_vy, flux_policy.prescribed, flux_policy.surface,
                       bc_ptr_d, native_policy.bc_comp, lbound(domain), ubound(domain),
                       cellSizeInv[0], cellSizeInv[1], cellSizeInv[2]};
        a.mode          = flux_policy.coefficient_mode;
        a.coefficients  = flux_policy.coefficients;
        a.diagnostic    = flux_policy.diagnostic;
        a.mom           = {avg_xmom, avg_ymom, avg_zmom};
        a.upw           = {upw_x, upw_y, upw_z};
        a.flx           = {flx_arr[0], flx_arr[1], flx_arr[2]};
        a.flux_comp     = qty_index; // the flux registers index the fluxes by state component
        a.upw_frac_h    = horiz_upw_frac;
        a.upw_frac_v    = vert_upw_frac;
        a.vert_diff_fac = native_policy.scale_raw_vertical_flux ? one - implicit_fac : one;
        a.mf_mx         = mf_mx;
        a.mf_my         = mf_my;

        WithInterpType(horiz_adv_type, BuildXY{a});
        WithInterpType(z_adv_type, BuildZ{a});

        ApplyScalarAdvectionFluxDivergence(bx, flx_arr, qty_index, cell_rhs, qty_index, detJ,
                                           cellSizeInv, mf_mx, mf_my);
    }

    // Next to an open boundary the tangential advection operator assigns the tendency (see
    // AdvectionSrcForScalars), which drops the diffusion with the advection it replaces: add
    // the diffusion of those cells back on its own.
    const BCRec& bc_cons = bc_ptr_h[BCVars::cons_bc];
    for (const OpenBCPatch& patch : OpenBCTangentPatches(bx, domain,
                                                         bc_cons.lo(0) == ERFBCType::open,
                                                         bc_cons.hi(0) == ERFBCType::open,
                                                         bc_cons.lo(1) == ERFBCType::open,
                                                         bc_cons.hi(1) == ERFBCType::open))
    {
        AdvectionSrcForOpenBC_Tangent_Cons(patch.box, patch.x_side, patch.y_side,
                                           start_comp, num_comp, cell_rhs, cell_prim,
                                           avg_xmom, avg_ymom, avg_zmom,
                                           detJ, mf_mx, mf_my, cellSizeInv);
        DiffusionSrcForState_N(patch.box, domain, start_comp, num_comp, u, v,
                               cell_data, cell_prim, cell_rhs, xflux, yflux, zflux, cellSizeInv,
                               mf_mx, mf_ux, mf_vx, mf_my, mf_uy, mf_vy,
                               hfx_x, hfx_y, hfx_z, qfx1_x, qfx1_y, qfx1_z, qfx2_z,
                               mu_turb, solverChoice, level, bc_ptr_d,
                               use_SurfLayer, SurfLayer, implicit_fac);
    }
}
