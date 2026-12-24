#include <ERF_TI_fast_headers.H>
#include "ERF_Constants.H"
#include "ERF_GradPStencils.H"

using namespace amrex;

/**
 * The half kick of the x- and y-momenta that closes an RK stage of the acoustic substeps with
 * erf.substep_verlet (velocity Verlet).  The first substep of the stage gives the momenta half a
 * kick (erf_substep_NS, erf_substep_T), so that the momentum of each substep sits at the middle
 * of the substep, where it gives the fluxes of rho and (rho theta); this brings it to the end of
 * the stage, with the pressure gradient of the (rho theta) the last substep has reached.
 *
 * The terms are those of the momentum update of the substeps: the slow RHS, the fast sources and
 * the fast lateral pressure gradient.  Without terrain (erf_substep_NS) that is the gradient of
 * the perturbation (rho theta_m) times the Exner function of the stage; on a terrain-fitted mesh
 * (erf_substep_T) it is the stencil of the slow gradient (ERF_GradPStencils.H, erf.gradp_type)
 * applied to p'' = Gamma R_d pi_stage (rho theta_m)'' and, with HydrostaticHybrid, rho''.  The
 * increments are those at the end of the stage, without the forward extrapolation of the
 * substeps (beta_d).  A wall face keeps its momentum, as in the substeps.
 *
 * The increments are taken with one ghost cell, filled across grids and periodic faces; across
 * a face of the domain that is not periodic they repeat the cell inside, so that the gradient
 * normal to that face is zero there.
 *
 * @param[in   ] level        level of resolution
 * @param[in   ] S_slow_rhs   slow RHS of the stage
 * @param[in   ] S_stage_data solution at the stage
 * @param[in   ] S_stage_prim primitive variables at the stage
 * @param[in   ] qt           total moisture
 * @param[in   ] pi_stage     Exner function at the stage
 * @param[inout] S_data       solution at the end of the last substep of the stage
 * @param[in   ] xmom_src     fast sources of the x-momentum
 * @param[in   ] ymom_src     fast sources of the y-momentum
 * @param[in   ] geom         container for geometric information
 * @param[in   ] z_phys_cc    height of the cell centers on a terrain-fitted mesh, or nullptr
 * @param[in   ] gradp_type   lateral pressure-gradient formulation on a terrain-fitted mesh
 * @param[in   ] gradp_three_point whether the ChainRule dp/dz at the bottom and top is one-sided over three cells
 * @param[in   ] gravity      magnitude of gravity
 * @param[in   ] dtau         fast time step
 * @param[in   ] mapfac       map factors
 * @param[in   ] l_use_moisture
 * @param[in   ] l_real_bc
 * @param[in   ] lateral_walls whether the xlo, xhi, ylo and yhi faces are walls (zero normal velocity)
 */
void verlet_closing_kick (int level,
                          const Vector<MultiFab>& S_slow_rhs,
                          const Vector<MultiFab>& S_stage_data,
                          const MultiFab& S_stage_prim,
                          const MultiFab& qt,
                          const MultiFab& pi_stage,
                          Vector<MultiFab>& S_data,
                          const MultiFab& xmom_src,
                          const MultiFab& ymom_src,
                          const Geometry& geom,
                          const MultiFab* z_phys_cc,
                          const GradpType gradp_type,
                          const bool gradp_three_point,
                          const Real gravity,
                          const Real dtau,
                          Vector<std::unique_ptr<MultiFab>>& mapfac,
                          bool l_use_moisture,
                          bool l_real_bc,
                          const GpuArray<bool,4>& lateral_walls)
{
    BL_PROFILE("verlet_closing_kick()");

    const Box& domain = geom.Domain();
    auto const domlo  = lbound(domain);
    auto const domhi  = ubound(domain);
    const int ilo = domlo.x;
    const int ihi = domhi.x + 1;
    const int jlo = domlo.y;
    const int jhi = domhi.y + 1;
    const bool wall_xlo = lateral_walls[0];
    const bool wall_xhi = lateral_walls[1];
    const bool wall_ylo = lateral_walls[2];
    const bool wall_yhi = lateral_walls[3];

    const GpuArray<Real, AMREX_SPACEDIM> dxInv = geom.InvCellSizeArray();
    const Real dxi = dxInv[0];
    const Real dyi = dxInv[1];

    const bool l_terrain   = (z_phys_cc != nullptr);
    const bool l_gradp_hse = l_terrain && (gradp_type == GradpType::HydrostaticHybrid);
    // As in erf_substep_T
    const bool l_three_point = gradp_three_point && (domhi.z - domlo.z >= 2);
    const Real dtau_kick = myhalf * dtau;

    // The increments at the end of the stage: (rho theta_m)'' without terrain, p'' with it, and
    // rho'' (HydrostaticHybrid only)
    const int ncomp = (l_gradp_hse) ? 2 : 1;
    MultiFab delta_rt(S_data[IntVars::cons].boxArray(), S_data[IntVars::cons].DistributionMap(), ncomp, 1);
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(delta_rt, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<Real>&       drt   = delta_rt.array(mfi);
        const Array4<const Real>& cur   = S_data[IntVars::cons].const_array(mfi);
        const Array4<const Real>& stage = S_stage_data[IntVars::cons].const_array(mfi);
        const Array4<const Real>& prim  = S_stage_prim.const_array(mfi);
        const Array4<const Real>& pi_stage_ca = pi_stage.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // qv is not changing over the fast steps, as in the substeps
            Real qv = (l_use_moisture) ? prim(i,j,k,PrimQ1_comp) : zero;
            drt(i,j,k,0) = (cur(i,j,k,RhoTheta_comp) - stage(i,j,k,RhoTheta_comp)) * (one + RvoRd*qv);
            if (l_terrain) {
                drt(i,j,k,0) *= Gamma * R_d * pi_stage_ca(i,j,k);
            }
            if (l_gradp_hse) {
                drt(i,j,k,1) = cur(i,j,k,Rho_comp) - stage(i,j,k,Rho_comp);
            }
        });
    }
    delta_rt.FillBoundary(geom.periodicity());

    const auto is_per = geom.isPeriodicArray();
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(delta_rt); mfi.isValid(); ++mfi)
    {
        const Box& gbx = mfi.fabbox();
        const Array4<Real>& drt = delta_rt.array(mfi);
        ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int ii = (is_per[0]) ? i : amrex::max(domlo.x, amrex::min(domhi.x, i));
            int jj = (is_per[1]) ? j : amrex::max(domlo.y, amrex::min(domhi.y, j));
            int kk = (is_per[2]) ? k : amrex::max(domlo.z, amrex::min(domhi.z, k));
            if (ii != i || jj != j || kk != k) {
                for (int n = 0; n < ncomp; ++n) { drt(i,j,k,n) = drt(ii,jj,kk,n); }
            }
        });
    }

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(S_data[IntVars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Box tbx = mfi.nodaltilebox(0);
        Box tby = mfi.nodaltilebox(1);

        const Array4<const Real>& drt            = delta_rt.const_array(mfi);
        const Array4<const Real>& qt_arr         = qt.const_array(mfi);
        const Array4<const Real>& pi_stage_ca    = pi_stage.const_array(mfi);
        const Array4<const Real>& slow_rhs_rho_u = S_slow_rhs[IntVars::xmom].const_array(mfi);
        const Array4<const Real>& slow_rhs_rho_v = S_slow_rhs[IntVars::ymom].const_array(mfi);
        const Array4<const Real>& xmom_src_arr   = xmom_src.const_array(mfi);
        const Array4<const Real>& ymom_src_arr   = ymom_src.const_array(mfi);
        const Array4<const Real>& z_cc = (l_terrain) ? z_phys_cc->const_array(mfi) : Array4<const Real>{};
        const Array4<const Real>  drp  = (l_gradp_hse) ? Array4<const Real>(drt, 1, 1) : Array4<const Real>{};

        const Array4<Real>& cur_xmom = S_data[IntVars::xmom].array(mfi);
        const Array4<Real>& cur_ymom = S_data[IntVars::ymom].array(mfi);

        const Array4<const Real>& mf_ux = mapfac[MapFacType::u_x]->const_array(mfi);
        const Array4<const Real>& mf_vy = mapfac[MapFacType::v_y]->const_array(mfi);

        ParallelFor(tbx, tby,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if ((wall_xlo && i == ilo) || (wall_xhi && i == ihi)) { return; }

            Real q = (l_use_moisture) ? myhalf * (qt_arr(i,j,k) + qt_arr(i-1,j,k)) : zero;

            Real fast_rhs_rho_u;
            if (l_terrain) {
                // The stencil of the slow gradient applied to (p'', rho''), as in erf_substep_T
                Real gpx = (l_gradp_hse) ?
                    gradp_hse_face      (i,j,k,1,0,dxi,true,domlo.z,domhi.z,gravity,drt,drp,z_cc) :
                    gradp_chainrule_face(i,j,k,1,0,dxi,true,l_three_point,domlo.z,domhi.z,drt,z_cc);
                if (l_real_bc && (level==0) && (i==ilo || i==ihi)) { gpx = zero; }
                gpx *= mf_ux(i,j,0);
                fast_rhs_rho_u = -gpx / (one + q);
            } else {
                // As in erf_substep_NS
                Real gpx = (l_real_bc && (level==0) && (i==ilo || i==ihi)) ? zero :
                    (drt(i,j,k) - drt(i-1,j,k)) * dxi;
                gpx *= mf_ux(i,j,0);
                Real pi_c = myhalf * (pi_stage_ca(i-1,j,k,0) + pi_stage_ca(i,j,k,0));
                fast_rhs_rho_u = -Gamma * R_d * pi_c * gpx / (one + q);
            }

            cur_xmom(i,j,k) += dtau_kick * fast_rhs_rho_u + dtau_kick * slow_rhs_rho_u(i,j,k)
                             + dtau_kick * xmom_src_arr(i,j,k);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if ((wall_ylo && j == jlo) || (wall_yhi && j == jhi)) { return; }

            Real q = (l_use_moisture) ? myhalf * (qt_arr(i,j,k) + qt_arr(i,j-1,k)) : zero;

            Real fast_rhs_rho_v;
            if (l_terrain) {
                // The stencil of the slow gradient applied to (p'', rho''), as in erf_substep_T
                Real gpy = (l_gradp_hse) ?
                    gradp_hse_face      (i,j,k,0,1,dyi,true,domlo.z,domhi.z,gravity,drt,drp,z_cc) :
                    gradp_chainrule_face(i,j,k,0,1,dyi,true,l_three_point,domlo.z,domhi.z,drt,z_cc);
                if (l_real_bc && (level==0) && (j==jlo || j==jhi)) { gpy = zero; }
                gpy *= mf_vy(i,j,0);
                fast_rhs_rho_v = -gpy / (one + q);
            } else {
                // As in erf_substep_NS
                Real gpy = (l_real_bc && (level==0) && (j==jlo || j==jhi)) ? zero :
                    (drt(i,j,k) - drt(i,j-1,k)) * dyi;
                gpy *= mf_vy(i,j,0);
                Real pi_c = myhalf * (pi_stage_ca(i,j-1,k,0) + pi_stage_ca(i,j,k,0));
                fast_rhs_rho_v = -Gamma * R_d * pi_c * gpy / (one + q);
            }

            cur_ymom(i,j,k) += dtau_kick * fast_rhs_rho_v + dtau_kick * slow_rhs_rho_v(i,j,k)
                             + dtau_kick * ymom_src_arr(i,j,k);
        });
    }
}
