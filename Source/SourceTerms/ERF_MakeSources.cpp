#include <AMReX_MultiFab.H>
#include "ERF_Constants.H"
#include <AMReX_ArrayLim.H>
#include <AMReX_BCRec.H>
#include <AMReX_TableData.H>
#include <AMReX_GpuContainers.H>

#include <ERF_ImmersedForcing.H>
#include <ERF_NumericalDiffusion.H>
#include <ERF_PlaneAverage.H>
#include <ERF_SrcHeaders.H>
#include <ERF_CanopyTurbulence.H>
#include <ERF_TI_slow_headers.H>
#include <ERF_MOSTStress.H>

using namespace amrex;

/**
 * Function for computing the slow RHS for the evolution equations for the density, potential temperature and momentum.
 *
 * @param[in]  level level of resolution
 * @param[in]  nrk   which RK stage
 * @param[in]  dt    slow time step
 * @param[in]  S_data current solution
 * @param[in]  S_prim primitive variables (i.e. conserved variables divided by density)
 * @param[in] source source terms for conserved variables
 * @param[in]  geom   Container for geometric information
 * @param[in]  solverChoice  Container for solver parameters
 * @param[in] mapfac map factors
 * @param[in] dptr_rhotheta_src  custom temperature source term
 * @param[in] dptr_rhoqt_src  custom moisture source term
 * @param[in] dptr_wbar_sub  subsidence source term
 * @param[in] d_rayleigh_ptrs_at_lev  Vector of {strength of Rayleigh damping, reference value of theta} used to define Rayleigh damping
 * @param[in] d_sinesq_at_lev  sin( (pi/2) (z-z_t)/(damping depth)) at cell centers
 * @param[in] forest_drag  forest drag field C_d LAD, or null without a forest
 * @param[in] cons_old  conserved state at the start of the step, read by the canopy TKE source
 */

void make_sources (int level,
                   int /*nrk*/,
                   double dt,
                   double time_d,
                   const Vector<MultiFab>& S_data,
                   const  MultiFab & S_prim,
                          MultiFab & source,
                   const  MultiFab & base_state,
                   const  MultiFab*  z_phys_cc,
                   const  MultiFab & xvel,
                   const  MultiFab & yvel,
                   const  MultiFab & zvel,
                   const MultiFab* qheating_rates,
                          MultiFab* terrain_blank,
                   const Geometry geom,
                   const SolverChoice& solverChoice,
                   Vector<std::unique_ptr<MultiFab>>& mapfac,
                   const MultiFab* rhotheta_src,
                   const MultiFab* rhoqt_src,
                   const Real* dptr_wbar_sub,
                   const Vector<Real*> d_rayleigh_ptrs_at_lev,
                   const Real* d_sinesq_at_lev,
                   TurbulentPerturbation& turbPert,
                   const Table1D<Real> r_plane_avg,
                   const Table1D<Real> t_plane_avg,
                   const MultiFab* forest_drag,
                   const MultiFab* cons_old,
                   bool is_slow_step,
                   MultiFab* ib_wall_hfx,
                   MultiFab* ib_wall_ktarget,
                   MultiFab* ib_wall_qfx)
{
    BL_PROFILE_REGION("erf_make_sources()");

    Real time = static_cast<Real>(time_d);

    // *****************************************************************************
    // Initialize source to zero since we re-compute it every RK stage
    // *****************************************************************************
    if (is_slow_step) {
        source.setVal(0.);
    } else {
        source.setVal(0.0,Rho_comp,2);
    }

    const bool l_use_ndiff      = solverChoice.use_num_diff;

    TurbChoice tc = solverChoice.turbChoice[level];
    const bool l_use_KE  = tc.use_tke;
    const bool l_diff_KE = tc.diffuse_tke_3D;

    const Box& domain = geom.Domain();

    const GpuArray<Real, AMREX_SPACEDIM> dxInv = geom.InvCellSizeArray();
    const GpuArray<Real, AMREX_SPACEDIM> dx    = geom.CellSizeArray();

    MultiFab r_hse (base_state, make_alias, BaseState::r0_comp , 1);
    MultiFab th_hse (base_state, make_alias, BaseState::th0_comp , 1);
    MultiFab qv_hse (base_state, make_alias, BaseState::qv0_comp , 1);

    Real* thetabar = d_rayleigh_ptrs_at_lev[Rayleigh::thetabar];

    // flags to apply certain source terms in substep call only
    bool use_Rayleigh_fast = solverChoice.rayleigh_fast_uvT(level);
    bool use_ImmersedForcing_fast = solverChoice.immersed_forcing_fast(level);

    // flag for a moisture model
    bool has_moisture = (solverChoice.moisture_type != MoistureType::None);

    // Canopy terms of the k-eqn RANS model (erf.forest_canopy_tke); check_config
    // has already required a forest and kEqn on every level
    const bool use_canopy_tke = is_slow_step && solverChoice.canopyTurb.enabled;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!use_canopy_tke || (forest_drag && cons_old),
        "erf.forest_canopy_tke needs the forest drag field and the old state in make_sources");

    // *****************************************************************************
    // Planar averages for subsidence terms and immersed forcing
    // *****************************************************************************
    Table1D<Real>      dptr_r_plane, dptr_t_plane, dptr_qv_plane, dptr_qc_plane;
    Table1D<Real>      dptr_r_plane_if, dptr_t_plane_if;  // Separate tables for immersed forcing
    TableData<Real, 1>  r_plane_tab,  t_plane_tab,  qv_plane_tab,  qc_plane_tab;

    bool use_immersed_forcing = (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                  solverChoice.buildings_type == BuildingsType::ImmersedForcing);

    // Use passed-in planar averages for immersed forcing (computed once in ERF_AdvanceDycore.cpp)
    AMREX_ALWAYS_ASSERT(!use_immersed_forcing || (r_plane_avg && t_plane_avg));
    if (use_immersed_forcing && r_plane_avg && t_plane_avg) {
        // Use pre-computed values from persistent storage (already in Table1D format)
        dptr_r_plane_if = r_plane_avg;
        dptr_t_plane_if = t_plane_avg;
    }

    // Compute planar averages if needed for subsidence
    bool compute_averages = (is_slow_step && dptr_wbar_sub);

    if (compute_averages)
    {
        // The plane averaging operates at fixed k-index (not fixed height), which is
        // acceptable for immersed forcing but not correct for subsidence with variable dz
        AMREX_ALWAYS_ASSERT(solverChoice.mesh_type != MeshType::VariableDz);

        //
        // The call to "compute_averages" currently does all the components in one call
        // We can then extract each component separately with the "line_average" call
        //
        // We need just one ghost cell in the vertical
        //
        IntVect ng_c(S_data[IntVars::cons].nGrowVect()); ng_c[2] = 1;
        //
        // With no moisture we only (rho) and (rho theta); with moisture we also do qv and qc
        // We use the alias here to control ncomp inside the PlaneAverage
        //
        int ncomp = (!has_moisture) ? 2 : RhoQ2_comp+1;
        MultiFab cons(S_data[IntVars::cons], make_alias, 0, ncomp);

        PlaneAverage cons_ave(&cons, geom, solverChoice.ave_plane, ng_c);
        cons_ave.compute_averages(ZDir(), cons_ave.field());

        int ncell = cons_ave.ncell_line();

        Gpu::HostVector<    Real> r_plane_h(ncell);
        Gpu::DeviceVector<  Real> r_plane_d(ncell);

        Gpu::HostVector<    Real> t_plane_h(ncell);
        Gpu::DeviceVector<  Real> t_plane_d(ncell);

        cons_ave.line_average(Rho_comp     , r_plane_h);
        cons_ave.line_average(RhoTheta_comp, t_plane_h);

        Gpu::copyAsync(Gpu::hostToDevice, r_plane_h.begin(), r_plane_h.end(), r_plane_d.begin());
        Gpu::copyAsync(Gpu::hostToDevice, t_plane_h.begin(), t_plane_h.end(), t_plane_d.begin());

        Real* dptr_r = r_plane_d.data();
        Real* dptr_t = t_plane_d.data();

        Box tdomain  = domain; tdomain.grow(2,ng_c[2]);
        r_plane_tab.resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});
        t_plane_tab.resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});

        int offset = ng_c[2];

        dptr_r_plane = r_plane_tab.table();
        dptr_t_plane = t_plane_tab.table();
        ParallelFor(ncell, [=] AMREX_GPU_DEVICE (int k) noexcept
        {
            dptr_r_plane(k-offset) = dptr_r[k];
            dptr_t_plane(k-offset) = dptr_t[k];
        });

        if (has_moisture)
        {
            Gpu::HostVector<  Real> qv_plane_h(ncell), qc_plane_h(ncell);
            Gpu::DeviceVector<Real> qv_plane_d(ncell), qc_plane_d(ncell);

            // Water vapor
            cons_ave.line_average(RhoQ1_comp, qv_plane_h);
            Gpu::copyAsync(Gpu::hostToDevice, qv_plane_h.begin(), qv_plane_h.end(), qv_plane_d.begin());

            // Cloud water
            cons_ave.line_average(RhoQ2_comp, qc_plane_h);
            Gpu::copyAsync(Gpu::hostToDevice, qc_plane_h.begin(), qc_plane_h.end(), qc_plane_d.begin());

            Real* dptr_qv = qv_plane_d.data();
            Real* dptr_qc = qc_plane_d.data();

            qv_plane_tab.resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});
            qc_plane_tab.resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});

            dptr_qv_plane = qv_plane_tab.table();
            dptr_qc_plane = qc_plane_tab.table();
            ParallelFor(ncell, [=] AMREX_GPU_DEVICE (int k) noexcept
            {
                dptr_qv_plane(k-offset) = dptr_qv[k];
                dptr_qc_plane(k-offset) = dptr_qc[k];
            });

            // Wait for the copies and the kernel before the vectors are freed
            Gpu::streamSynchronize();
        }

        // The same for r_plane and t_plane
        Gpu::streamSynchronize();
    }

    // *****************************************************************************
    // Vertical extent used by the four stream radiation approximation
    // *****************************************************************************
    // NOTE: The fluxes live on w-faces
    //
    // NOTE: There is deliberately no scratch storage for the Q integral or the
    //       radiative flux here.  Those used to be two nk-length device vectors
    //       shared by every (i,j) thread of the 2-D ParallelFor below, so all the
    //       columns raced on the same buffers (issue 3714).  The kernel now keeps
    //       the running integral and the lower-face flux in thread-private scalars.
    int klo = domain.smallEnd(2);
    int khi = domain.bigEnd(2);

    // *****************************************************************************
    // Define source term for cell-centered conserved variables, from
    //    1. user-defined source terms for (rho theta) and (rho q_t)
    //    2. radiation           for (rho theta)
    //    3. Rayleigh damping    for (rho theta)
    //    4. custom forcing      for (rho theta) and (rho Q1)
    //    5. custom subsidence   for (rho theta) and (rho Q1)
    //    6. numerical diffusion for (rho theta)
    //    7. sponging
    //    8. turbulent perturbation
    //    9. nudging towards input sounding values (only for theta)
    //    9b. canopy wake production and short-circuit dissipation for (rho KE)
    //   10a. Immersed forcing for terrain
    //   10b. Immersed forcing for buildings
    //   Real(11.) Four stream radiation source for (rho theta)
    // *****************************************************************************

    // ***********************************************************************************************
    // Add remaining source terms
    // ***********************************************************************************************
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
    for ( MFIter mfi(S_data[IntVars::cons],TileNoZ()); mfi.isValid(); ++mfi)
    {
        Box bx  = mfi.tilebox();

        const Array4<const Real>& cell_data  = S_data[IntVars::cons].array(mfi);
        const Array4<const Real>& cell_prim  = S_prim.array(mfi);
        const Array4<Real>      & cell_src   = source.array(mfi);

        const Array4<const Real>& r0 = r_hse.const_array(mfi);
        const Array4<const Real>& th0 = th_hse.const_array(mfi);
        const Array4<const Real>& qv0 = qv_hse.const_array(mfi);

        const Array4<const Real>& z_cc_arr = z_phys_cc->const_array(mfi);

        const Array4<const Real>& t_blank_arr = (terrain_blank) ? terrain_blank->const_array(mfi) :
                                                               Array4<const Real>{};



        // *************************************************************************************
        // 2. Add radiation source terms to (rho theta)
        // *************************************************************************************
        // Every erf.radiation_model (RRTMGP, Simple, TwoStream) writes the
        // same 2-component (SW, LW) qheating_rates MultiFab (see
        // Source/ERF_MakeNewArrays.cpp and
        // Source/Radiation/TwoStream/ERF_TwoStreamRadiation.cpp), so the
        // injection formula is the same either way. The nullptr check is
        // defensive: qheating_rates is only allocated when at least one
        // solver is active, and this can be reached before that allocation
        // during early init.
        //
        // Temporal consistency is guaranteed by where advance_radiation() sits
        // and by the is_slow_step gating:
        //   1. qheating_rates[lev] contains heating rates computed from the old
        //      state (t^n) at the beginning of the slow step (called in
        //      ERF::Advance before dycore, see ERF_AdvanceRadiation.cpp).
        //   2. This source term is ONLY added when is_slow_step==true, ensuring
        //      it is computed once per slow step and NOT repeated in fast
        //      substeps.
        //   3. The resulting radiative tendency is consistent with the old-state
        //      atmosphere throughout all fast substeps of the current slow step,
        //      providing a single radiative "kick" per slow step.
        //   4. No adaptation or re-evaluation of radiation occurs within a slow
        //      step; the heating field is frozen at the beginning of the slow
        //      step and applies uniformly to all fast substeps.
        if (solverChoice.rad_type != RadiationType::None &&
            is_slow_step && qheating_rates != nullptr) {
            auto const& qheating_arr = qheating_rates->const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // Short-wavelength and long-wavelength radiation source terms
                // Computed once per slow step from the old state (t^n)
                cell_src(i,j,k,RhoTheta_comp) += cell_data(i,j,k,Rho_comp) * ( qheating_arr(i,j,k,0) + qheating_arr(i,j,k,1) );
            });
        }

        // *************************************************************************************
        // 3. Add Rayleigh damping for (rho theta)
        // *************************************************************************************
        Real dampcoef = solverChoice.dampingChoice.rayleigh_dampcoef;

        if (solverChoice.dampingChoice.rayleigh_damp_T) {
            if ((is_slow_step && !use_Rayleigh_fast) || (!is_slow_step && use_Rayleigh_fast)) {
                int n  = RhoTheta_comp;
                int nr = Rho_comp;
                int np = PrimTheta_comp;

                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    Real theta = cell_prim(i,j,k,np);
                    Real sinesq = d_sinesq_at_lev[k];
                    cell_src(i, j, k, n) -= dampcoef*sinesq * (theta - thetabar[k]) * cell_data(i,j,k,nr);
                });
            }
        }

        // *************************************************************************************
        // 4. Add custom forcing for (rho theta)
        // *************************************************************************************
        //    (with custom_rhotheta_forcing_after_step it is applied after the dycore instead)
        if (solverChoice.custom_rhotheta_forcing && !solverChoice.custom_rhotheta_forcing_after_step && is_slow_step) {
            const int n = RhoTheta_comp;
            auto const& rhotheta_src_arr = rhotheta_src->const_array(mfi);
            if (solverChoice.spatial_rhotheta_forcing)
            {
                if (solverChoice.custom_forcing_prim_vars) {
                    const int nr = Rho_comp;
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += cell_data(i,j,k,nr) * rhotheta_src_arr(i, j, k);
                    });
                } else {
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += rhotheta_src_arr(i, j, k);
                    });
                }
            } else {
                if (solverChoice.custom_forcing_prim_vars) {
                    const int nr = Rho_comp;
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += cell_data(i,j,k,nr) * rhotheta_src_arr(0, 0, k);
                    });
                } else {
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += rhotheta_src_arr(0, 0, k);
                    });
                }
            }
        }

        // *************************************************************************************
        // 4. Add custom forcing for RhoQ1
        // *************************************************************************************
        if (solverChoice.custom_moisture_forcing && is_slow_step) {
            const int n = RhoQ1_comp;
            auto const& rhoqt_src_arr = rhoqt_src->const_array(mfi);
            if (solverChoice.spatial_moisture_forcing)
            {
                if (solverChoice.custom_forcing_prim_vars) {
                    const int nr = Rho_comp;
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += cell_data(i,j,k,nr) * rhoqt_src_arr(i, j, k);
                    });
                } else {
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += rhoqt_src_arr(i, j, k);
                    });
                }
            } else {
                if (solverChoice.custom_forcing_prim_vars) {
                    const int nr = Rho_comp;
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += cell_data(i,j,k,nr) * rhoqt_src_arr(0, 0, k);
                    });
                } else {
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        cell_src(i, j, k, n) += rhoqt_src_arr(0, 0, k);
                    });
                }
            }
        }

        // *************************************************************************************
        // 5. Add custom subsidence for (rho theta)
        // *************************************************************************************
        if (solverChoice.custom_w_subsidence && is_slow_step && solverChoice.do_theta_advection) {
            const int n = RhoTheta_comp;
            // -w dtheta/dz is a tendency of theta whichever way the custom forcing is
            //    specified, so it is weighted by the cell density to give one of rho*theta
            const int nr = Rho_comp;
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                Real dzInv = (z_cc_arr) ? one/ (z_cc_arr(i,j,k+1) - z_cc_arr(i,j,k-1)) : myhalf*dxInv[2];
                Real T_hi = dptr_t_plane(k+1) / dptr_r_plane(k+1);
                Real T_lo = dptr_t_plane(k-1) / dptr_r_plane(k-1);
                Real wbar_cc = myhalf * (dptr_wbar_sub[k] + dptr_wbar_sub[k+1]);
                cell_src(i, j, k, n) -= cell_data(i,j,k,nr) * wbar_cc * (T_hi - T_lo) * dzInv;
            });
        }

        // *************************************************************************************
        // 5. Add custom subsidence for RhoQ1 and RhoQ2
        // *************************************************************************************
        if (solverChoice.custom_w_subsidence && (solverChoice.moisture_type != MoistureType::None) && is_slow_step) {
            const int nv = RhoQ1_comp;
            // -w dq/dz is a tendency of the mixing ratios whichever way the custom forcing is
            //    specified, so it is weighted by the cell density to give one of rho*q
            const int nr = Rho_comp;
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                Real dzInv = (z_cc_arr) ? one/ (z_cc_arr(i,j,k+1) - z_cc_arr(i,j,k-1)) : myhalf*dxInv[2];
                Real Qv_hi = dptr_qv_plane(k+1) / dptr_r_plane(k+1);
                Real Qv_lo = dptr_qv_plane(k-1) / dptr_r_plane(k-1);
                Real Qc_hi = dptr_qc_plane(k+1) / dptr_r_plane(k+1);
                Real Qc_lo = dptr_qc_plane(k-1) / dptr_r_plane(k-1);
                Real wbar_cc = myhalf * (dptr_wbar_sub[k] + dptr_wbar_sub[k+1]);
                cell_src(i, j, k, nv  ) -= cell_data(i,j,k,nr) * wbar_cc * (Qv_hi - Qv_lo) * dzInv;
                cell_src(i, j, k, nv+1) -= cell_data(i,j,k,nr) * wbar_cc * (Qc_hi - Qc_lo) * dzInv;
            });
        }

        // *************************************************************************************
        // 6. Add numerical diffusion for rho and (rho theta)
        // *************************************************************************************
        if (l_use_ndiff && is_slow_step)
        {
            const Array4<const Real>& mf_mx   = mapfac[MapFacType::m_x]->const_array(mfi);
            const Array4<const Real>& mf_my   = mapfac[MapFacType::m_y]->const_array(mfi);

            // Rho is a special case
            NumericalDiffusion_Scal(bx, 0, 1, dt, solverChoice.num_diff_coeff,
                                    cell_data, cell_data, cell_src, mf_mx, mf_my);

            // Other scalars proceed as normal
            NumericalDiffusion_Scal(bx, 1, 1, dt, solverChoice.num_diff_coeff,
                                    cell_prim, cell_data, cell_src, mf_mx, mf_my);


            if (l_use_KE && l_diff_KE) {
                NumericalDiffusion_Scal(bx, RhoKE_comp, 1, dt, solverChoice.num_diff_coeff,
                                        cell_prim, cell_data, cell_src, mf_mx, mf_my);
            }

            NumericalDiffusion_Scal(bx, RhoScalar_comp, NSCALARS, dt, solverChoice.num_diff_coeff,
                                    cell_prim, cell_data, cell_src, mf_mx, mf_my);
        }

        // *************************************************************************************
        // 7. Add sponging
        // *************************************************************************************
        if ( (solverChoice.spongeChoice.sponge_type != SpongeType::None) && is_slow_step) {
            const int n_qstate = S_data[IntVars::cons].nComp() - (NDRY + NSCALARS);
            ApplySpongeZoneBCsForCC(solverChoice.spongeChoice, geom, bx, cell_src, cell_data, r0, th0, qv0, z_cc_arr, n_qstate);
        }

        // *************************************************************************************
        // 8. Add perturbation
        // *************************************************************************************
        if (solverChoice.use_source_perturbation(level) && is_slow_step) {
            auto m_ixtype = S_data[IntVars::cons].boxArray().ixType(); // Conserved term
            const amrex::Array4<const amrex::Real>& pert_cell = turbPert.pb_cell[level].const_array(mfi);
            turbPert.apply_tpi(level, bx, RhoTheta_comp, m_ixtype, cell_src, pert_cell); // Applied as source term
        }

        // *************************************************************************************
        // 9b. Add the canopy wake production and short-circuit dissipation to (rho KE)
        // *************************************************************************************
        if (use_canopy_tke) {
            AddCanopyTKESources(bx, cell_src, cell_data, cons_old->const_array(mfi),
                                xvel.const_array(mfi), yvel.const_array(mfi), zvel.const_array(mfi),
                                forest_drag->const_array(mfi), t_blank_arr,
                                solverChoice.canopyTurb, static_cast<Real>(dt));
        }

        // *************************************************************************************
        // 10a. Add immersed source terms for terrain
        // *************************************************************************************
        if (solverChoice.terrain_type == TerrainType::ImmersedForcing &&
           ((is_slow_step && !use_ImmersedForcing_fast) || (!is_slow_step && use_ImmersedForcing_fast))) {

            const Array4<const Real>& u = xvel.array(mfi);
            const Array4<const Real>& v = yvel.array(mfi);

            AMREX_ALWAYS_ASSERT(dptr_r_plane_if && dptr_t_plane_if);  // Tables must be filled before immersed forcing
            if (solverChoice.if_fraction_stress) {
                const Array4<Real> wall_hfx = (ib_wall_hfx) ? ib_wall_hfx->array(mfi) : Array4<Real>{};
                const Array4<Real> wall_kt  = (ib_wall_ktarget) ? ib_wall_ktarget->array(mfi) : Array4<Real>{};
                const Array4<Real> wall_qfx = (ib_wall_qfx) ? ib_wall_qfx->array(mfi) : Array4<Real>{};
                const auto& tc_lev = solverChoice.turbChoice[level];
                const bool wall_tke = solverChoice.if_wall_tke && (tc_lev.rans_type == RANSType::kEqn);
                ImmersedForcingTerrain_Scalar_FractionStress(bx, u, v, cell_data, t_blank_arr, cell_src, wall_hfx, wall_kt,
                                                             geom, solverChoice, dptr_r_plane_if, dptr_t_plane_if,
                                                             static_cast<Real>(dt), static_cast<Real>(time),
                                                             wall_tke, tc_lev.Cmu0, wall_qfx,
                                                             tc_lev.rans_moist_buoyancy);
            } else {
                ImmersedForcingTerrain_Scalar(bx, u, v, cell_data, t_blank_arr, z_cc_arr,
                                             cell_src, geom, solverChoice, dptr_r_plane_if, dptr_t_plane_if, time);
            }
        }

        // *************************************************************************************
        // 10b. Add immersed source terms for buildings
        // *************************************************************************************
        if (solverChoice.use_building_immersed_forcing(level, geom) &&
           ((is_slow_step && !use_ImmersedForcing_fast) || (!is_slow_step && use_ImmersedForcing_fast))) {

            const Array4<const Real>& u = xvel.array(mfi);
            const Array4<const Real>& v = yvel.array(mfi);
            const Array4<const Real>& w = zvel.array(mfi);

            AMREX_ALWAYS_ASSERT(dptr_r_plane_if && dptr_t_plane_if);  // Tables must be filled before immersed forcing
            ImmersedForcingBuildings_Scalar(bx, u, v, w, cell_data, t_blank_arr, z_cc_arr,
                                           cell_src, geom, solverChoice, dptr_r_plane_if, dptr_t_plane_if, time);
        }

        // *************************************************************************************
        // Real(11.) Add 4 stream radiation src to RhoTheta
        // *************************************************************************************
        if (solverChoice.four_stream_radiation && has_moisture && is_slow_step)
        {
            AMREX_ALWAYS_ASSERT((bx.smallEnd(2) == klo) && (bx.bigEnd(2) == khi));
            Real D    = Real(3.75e-6); // [s^-1]
            Real F0   = 70;      // [W/m^2]
            Real F1   = 22;      // [W/m^2]
            Real krad = 85;      // [m^2 kg^-1]
            Real qt_i = Real(0.008);

            Box xybx = makeSlab(bx,2,klo);
            ParallelFor(xybx, [=]
                        AMREX_GPU_DEVICE(int i, int j, int /*k*/) noexcept
            {
                // Pass 1: total Q integral through the column (also find "i" values).
                // NOTE: the running integral is kept in a thread-private scalar rather
                //       than a shared nk-length buffer, and is simply re-formed in the
                //       second pass below.  The accumulation order is unchanged, so the
                //       values are identical to the old per-level array.
                Real q_int_inf = zero;
                // Height of the ground (the bottom face).  zi is an absolute height; the
                //    zi factor in the flux below is the inversion's height above the ground.
                Real z_sfc = myhalf * (z_cc_arr(i,j,klo) + z_cc_arr(i,j,klo-1));
                Real zi   = myhalf * (z_cc_arr(i,j,khi) + z_cc_arr(i,j,khi-1));
                Real rhoi = myhalf * (cell_data(i,j,khi,Rho_comp) + cell_data(i,j,khi-1,Rho_comp));
                for (int k(klo+1); k<=khi+1; ++k) {
                    // Average to w-faces when looping w-faces
                    Real dz    = (z_cc_arr) ? myhalf * (z_cc_arr(i,j,k) - z_cc_arr(i,j,k-2)) : dx[2];
                    q_int_inf += krad * cell_data(i,j,k-1,Rho_comp) * cell_data(i,j,k-1,RhoQ2_comp) * dz;
                    Real qt_hi = cell_data(i,j,k  ,RhoQ1_comp) + cell_data(i,j,k  ,RhoQ2_comp);
                    Real qt_lo = cell_data(i,j,k-1,RhoQ1_comp) + cell_data(i,j,k-1,RhoQ2_comp);
                    if ( (qt_lo > qt_i) && (qt_hi < qt_i) ) {
                        zi   = myhalf * (z_cc_arr(i,j,k) + z_cc_arr(i,j,k-1));
                        rhoi = myhalf * (cell_data(i,j,k,Rho_comp) + cell_data(i,j,k-1,Rho_comp));
                    }
                }

                // Pass 2: re-form the integral level by level, decompose it into the
                // w-face flux, and difference the flux to get the heating.  The flux on
                // the lower face is carried across iterations so each face is evaluated
                // once, exactly as when both faces were read from the shared array.
                Real q_int   = zero;                                             // face klo
                Real z_lo    = z_sfc;
                Real flux_lo = F1*std::exp(-q_int) + F0*std::exp(-(q_int_inf - q_int));
                if (z_lo > zi) {
                    flux_lo += rhoi * Cp_d * D * ( std::pow(z_lo-zi,Real(4.)/three)/Real(4.) + (zi-z_sfc)*std::pow(z_lo-zi,one/three) ) ;
                }

                for (int k(klo); k<=khi; ++k) {
                    // Advance the integral from face k to face k+1
                    Real dz      = (z_cc_arr) ? myhalf * (z_cc_arr(i,j,k+1) - z_cc_arr(i,j,k-1)) : dx[2];
                    q_int       += krad * cell_data(i,j,k,Rho_comp) * cell_data(i,j,k,RhoQ2_comp) * dz;

                    Real z_hi    = myhalf * (z_cc_arr(i,j,k+1) + z_cc_arr(i,j,k));
                    Real flux_hi = F1*std::exp(-q_int) + F0*std::exp(-(q_int_inf - q_int));
                    if (z_hi > zi) {
                        flux_hi += rhoi * Cp_d * D * ( std::pow(z_hi-zi,Real(4.)/three)/Real(4.) + (zi-z_sfc)*std::pow(z_hi-zi,one/three) ) ;
                    }

                    // Average to w-faces when looping CC
                    Real dzInv   = (z_cc_arr) ? one/ (myhalf * (z_cc_arr(i,j,k+1) - z_cc_arr(i,j,k-1))) : dxInv[2];
                    // NOTE: Fnet  = Up - Dn (all fluxes are up here)
                    //       dT/dt = dF/dz * (1/(-rho*Cp))
                    Real dTdt    = (flux_hi - flux_lo) * dzInv / (-cell_data(i,j,k,Rho_comp)*Cp_d);
                    Real qv      = cell_data(i,j,k,RhoQ1_comp)/cell_data(i,j,k,Rho_comp);
                    Real iexner  = one/getExnergivenRTh(cell_data(i,j,k,RhoTheta_comp), RdoCp, qv);
                    // Convert dT/dt to dTheta/dt and multiply rho
                    cell_src(i,j,k,RhoTheta_comp) += cell_data(i,j,k,Rho_comp) * dTdt * iexner;

                    flux_lo = flux_hi;
                }
            });
        }
    } // mfi
    } // OMP
}
