#include <ERF.H>
#include <ERF_Diffusion.H>
#include <ERF_TI_slow_headers.H>

using namespace amrex;

/**
 * Add the implicit part of the vertical diffusive fluxes of the components in comps, as the
 * implicit solves of RK stage nrk at this level applied them, to the flux registers.  The
 * explicit part, and the advective fluxes, are added where they are computed
 * (erf_slow_rhs_pre / erf_slow_rhs_post).  Does nothing outside the stages whose fluxes are
 * refluxed, with an embedded boundary, or when comps is empty.
 *
 * The solves are vertical, so only the z fluxes are nonzero.  They matter only on the
 * horizontal coarse/fine faces, at the top or bottom of a fine grid that does not span the
 * column.
 *
 * @param[in] level       AMR level
 * @param[in] nrk         RK stage
 * @param[in] slow_dt     the interval the stage advances over
 * @param[in] cons        conserved state after the solves, with the ghost values a column that
 *                        ends at a coarse/fine boundary was closed with
 * @param[in] comps       conserved components solved for
 * @param[in] fr_as_crse  flux register with this level as the coarse one (or nullptr)
 * @param[in] fr_as_fine  flux register with this level as the fine one (or nullptr)
 */
void
ERF::AddImplicitVerticalFluxesToRegisters (int level, int nrk, Real slow_dt,
                                           const MultiFab& cons,
                                           const Vector<int>& comps,
                                           YAFluxRegister* fr_as_crse,
                                           YAFluxRegister* fr_as_fine)
{
    if (!IsRefluxStage(solverChoice, level, finest_level, nrk) || comps.empty() ||
        solverChoice.terrain_type == TerrainType::EB)
    {
        return;
    }
    if (fr_as_crse == nullptr && fr_as_fine == nullptr) { return; }

    BL_PROFILE("AddImplicitVerticalFluxesToRegisters()");

    const Geometry& fine_geom = geom[level];

    const Real l_fac = solverChoice.vert_implicit_fac[level][nrk];
    // weighted as in the step's update (RefluxStageWeight)
    const Real l_dt  = RefluxStageWeight(solverChoice, level, finest_level, nrk) * slow_dt;
    const bool l_stretched = (solverChoice.mesh_type == MeshType::StretchedDz);
    const bool l_use_terrain_fitted_coords = (solverChoice.mesh_type != MeshType::ConstantDz);
    const bool l_implicit_metric = solverChoice.implicit_terrain_metric &&
                                   l_use_terrain_fitted_coords;
    const bool l_turb = solverChoice.turbChoice[level].use_kturb;
    const MultiFab* eddyDiffs = eddyDiffs_lev[level].get();
    const Real* l_dx = fine_geom.CellSize();
    const GpuArray<Real, AMREX_SPACEDIM> l_dxInv = fine_geom.InvCellSizeArray();

    // The fluxes hold only the components solved for, packed in the order of comps; each run
    // of consecutive state components goes to the registers in one call
    const int l_ncomp = static_cast<int>(comps.size());

    for (MFIter mfi(cons, false); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.validbox();

        FArrayBox fx(surroundingNodes(bx,0), l_ncomp, The_Async_Arena());
        FArrayBox fy(surroundingNodes(bx,1), l_ncomp, The_Async_Arena());
        FArrayBox fz(surroundingNodes(bx,2), l_ncomp, The_Async_Arena());
        fx.setVal<RunOn::Device>(zero);
        fy.setVal<RunOn::Device>(zero);

        const Array4<const Real>& cell_data = cons.const_array(mfi);
        const Array4<const Real>& mu_turb   = l_turb ? eddyDiffs->const_array(mfi)
                                                     : Array4<const Real>{};
        const Array4<const Real>& mf_mx = mapfac[level][MapFacType::m_x]->const_array(mfi);
        const Array4<const Real>& mf_my = mapfac[level][MapFacType::m_y]->const_array(mfi);

        for (int m = 0; m < l_ncomp; ++m) {
            const int c = comps[m];
            const Array4<Real> fz_arr(fz.array(), m, 1);
            if (l_stretched) {
                ImplicitVerticalFluxForReflux_S(bx, fine_geom.Domain(), level, c, l_fac, cell_data,
                                                stretched_dz_d[level], mu_turb, solverChoice,
                                                mf_mx, mf_my, fz_arr);
            } else if (l_use_terrain_fitted_coords) {
                ImplicitVerticalFluxForReflux_T(bx, fine_geom.Domain(), level, c, l_fac, cell_data,
                                                z_phys_nd[level]->const_array(mfi), l_dxInv, mu_turb,
                                                solverChoice, mf_mx, mf_my, l_implicit_metric,
                                                fz_arr);
            } else {
                ImplicitVerticalFluxForReflux_N(bx, fine_geom.Domain(), level, c, l_fac, cell_data,
                                                l_dxInv, mu_turb, solverChoice, mf_mx, mf_my,
                                                fz_arr);
            }
        }

        for (int m = 0; m < l_ncomp; ) {
            int len = 1;
            while (m + len < l_ncomp && comps[m+len] == comps[m] + len) {
                ++len;
            }
            // (rho KE) only between levels that both evolve it alike, as in erf_slow_rhs_post; the
            // passive scalar after it is never in comps, so it is a run of its own
            const bool is_ke = (comps[m] == RhoKE_comp);
            AMREX_ASSERT(!is_ke || len == 1);
            if (fr_as_crse && (!is_ke || solverChoice.refluxes_ke(level))) {
                fr_as_crse->CrseAdd(mfi, {{AMREX_D_DECL(&fx, &fy, &fz)}}, l_dx, l_dt,
                                    m, comps[m], len, RunOn::Device);
            }
            if (fr_as_fine && (!is_ke || solverChoice.refluxes_ke(level-1))) {
                fr_as_fine->FineAdd(mfi, {{AMREX_D_DECL(&fx, &fy, &fz)}}, l_dx, l_dt,
                                    m, comps[m], len, RunOn::Device);
            }
            m += len;
        }
        // The FArrayBoxes come from The_Async_Arena, which frees them only once the kernels
        // queued on the stream above have finished with them
    }
}
