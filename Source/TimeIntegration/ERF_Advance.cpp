#include <cmath>
#include <ERF.H>
#include <ERF_SurfaceLayer.H>
#include "ERF_Constants.H"
#include <ERF_Utils.H>
#include "ERF_PBLModels.H"
#include "Microphysics/SBM/ERF_SBMStateManager.H"
#include "Microphysics/SBM/ERF_SBMTransport.H"

#ifdef ERF_USE_WINDFARM
#include <ERF_WindFarm.H>
#endif

using namespace amrex;

namespace {

// Add dt * (rho theta) source to S_new at fixed rho.  This lives outside ERF::Advance because
// nvcc does not allow an extended __device__ lambda inside a private member function.
void
apply_rhotheta_forcing_after_step (MultiFab& S_new, const MultiFab& rhotheta_src,
                                   const bool spatial, const bool prim_vars, const Real dt_r)
{
    for (MFIter mfi(S_new, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<Real>&       cons_arr = S_new.array(mfi);
        const Array4<const Real>& src_arr  = rhotheta_src.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real src = (spatial) ? src_arr(i,j,k) : src_arr(0,0,k);
            if (prim_vars) { src *= cons_arr(i,j,k,Rho_comp); }
            cons_arr(i,j,k,RhoTheta_comp) += dt_r * src;
        });
    }
}

} // namespace

/**
 * Function that advances the solution at one level for a single time step --
 * this does some preliminaries then calls erf_advance
 *
 * @param[in] lev level of refinement (coarsest level is 0)
 * @param[in] time start time for time advance
 * @param[in] dt_lev time step for this time advance
 */

void
ERF::Advance (int lev, double time, double dt_lev, int iteration, int /*ncycle*/)
{
    BL_PROFILE("ERF::Advance()");

    // erf.advance_atmosphere = false: the state is held and only the fire coupling advances
    if (!solverChoice.advance_atmosphere) {
        AdvanceWithoutAtmosphere(lev, time, dt_lev);
        return;
    }

    // We must swap the pointers so the previous step's "new" is now this step's "old"
    std::swap(vars_old[lev], vars_new[lev]);

    if (sbm_state_manager) {
        std::string diagnostic;
        const bool began = lev > 0
            ? sbm_state_manager->begin_step(lev, time, diagnostic, dt_lev)
            : sbm_state_manager->begin_step(lev, time, diagnostic);
        if (!began) {
            Abort("SBM state lifecycle at ERF::Advance: " + diagnostic);
        }
        if (!sbm_transport ||
            !sbm_transport->begin_physical_step(lev, time, time + dt_lev,
                                                diagnostic)) {
            Abort("SBM AMR register step lifecycle at ERF::Advance: " + diagnostic);
        }
    }

    // Surface energy balance on the building faces, with the state at the start of the step.
    // With the two-stream columns as their radiation it runs after advance_radiation below.
    if (!ibseb_after_radiation()) {
        ibseb_advance(lev, time, dt_lev, vars_old[lev][Vars::cons],
                      vars_old[lev][Vars::xvel], vars_old[lev][Vars::yvel], vars_old[lev][Vars::zvel]);
    }

    // The force-restore hydrology's rain (erf.radiation.seb_precipitation_source =
    // microphysics): the surface precipitation accumulation at the start of the step, before
    // the dycore and microphysics change it; its change over the step is the rain the
    // post-dycore update takes (hydrology_end_step below). A no-op otherwise. A level whose
    // balance does not run (a nest aloft, or one with buildings; seb_balance_runs()) takes
    // no rain rate either.
    if (force_restore_land.active() && seb_balance_runs(lev)) {
        force_restore_land.hydrology_begin_step(lev, micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(lev)
                                                       : SurfacePrecipAccumulationSources{},
                                            geom[lev].Domain().smallEnd(2));
    }

    MultiFab& S_old = vars_old[lev][Vars::cons];
    MultiFab& S_new = vars_new[lev][Vars::cons];

    MultiFab& U_old = vars_old[lev][Vars::xvel];
    MultiFab& V_old = vars_old[lev][Vars::yvel];
    MultiFab& W_old = vars_old[lev][Vars::zvel];

    MultiFab& U_new = vars_new[lev][Vars::xvel];
    MultiFab& V_new = vars_new[lev][Vars::yvel];
    MultiFab& W_new = vars_new[lev][Vars::zvel];

    // We need to set these because otherwise in the first call to erf_advance we may
    //    read uninitialized data on ghost values in setting the bc's on the velocities
    U_new.setVal(bogus_large_value,U_new.nGrowVect());
    V_new.setVal(bogus_large_value,V_new.nGrowVect());
    W_new.setVal(bogus_large_value,W_new.nGrowVect());

    //
    // NOTE: the momenta here are not fillpatched (they are only used as scratch space)
    // If lev == 0 we have already FillPatched this in ERF::TimeStep
    //
    if (lev > 0) {
        // Set ghost cells to bogus values so they aren't uninitialized
        W_old.setBndry(bogus_large_value);
        FillPatchFineLevel(lev, time, {&S_old, &U_old, &V_old, &W_old},
                           {&S_old, &rU_old[lev], &rV_old[lev], &rW_old[lev]});
    }

    // Update the inflow perturbation update time and amplitude
    bool apply_perturbations = true;
    if (solverChoice.use_perturbation(lev))
    {
        turbPert_resolve_height_bounds(lev);
        if (solverChoice.perturbation_auto) {
            turbPert_update_automatic(lev, time);
        }
        if (turbPert.uniform_refresh_enabled(lev)) {
            if (!solverChoice.perturbation_auto) { turbPert_update_uniform_wind(lev, time); }
            apply_perturbations = turbPert.calc_tpi_uniform_update(lev, time);
        } else {
            turbPert.calc_tpi_update(lev, dt_lev, U_old, V_old, S_old);
        }
    }

    // If PerturbationType::Direct or CPM is selected, directly add the computed perturbation
    // on the conserved field
    if (solverChoice.use_direct_perturbation(lev) && apply_perturbations)
    {
        if (solverChoice.use_wvel_perturbation(lev)) { // CPM_W
            auto m_ixtype = W_old.boxArray().ixType();
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(W_old,TileNoZ()); mfi.isValid(); ++mfi) {
                Box bx  = mfi.tilebox();
                const Array4<Real> &cell_data  = W_old.array(mfi);
                const Array4<const Real> &pert_cell = turbPert.pb_cell[lev].array(mfi);
                turbPert.apply_tpi(lev, bx, -1, m_ixtype, cell_data, pert_cell);
            }
            // apply_tpi only modifies valid faces; refresh the ghost faces so they agree (see below)
            (*physbcs_w[lev])(W_old, U_old, V_old, W_old.nGrowVect(), time, BCVars::zvel_bc, true);
        } else {
            auto m_ixtype = S_old.boxArray().ixType(); // Conserved term
            // The direct perturbation stores a rate, so it adds rate * dt at every step;
            //    CPM stores the increment itself, which it adds once per refresh
            const Real pert_scale = (solverChoice.pert_type[lev] == PerturbationType::Direct) ? Real(dt_lev) : one;
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(S_old,TileNoZ()); mfi.isValid(); ++mfi) {
                Box bx  = mfi.tilebox();
                const Array4<Real> &cell_data  = S_old.array(mfi);
                const Array4<const Real> &pert_cell = turbPert.pb_cell[lev].array(mfi);
                turbPert.apply_tpi(lev, bx, RhoTheta_comp, m_ixtype, cell_data, pert_cell, pert_scale);
            }
            // apply_tpi only modifies valid cells, but the ghost cells must agree with them:
            //   the first RK stage reads them across box boundaries, and the next finer
            //   level's FillPatchTwoLevels copies coarse ghost cells as well as valid ones,
            //   so a stale ghost overlapping another box's valid cell would make the fine
            //   ghost data depend on copy order (issue 4304).
            (*physbcs_cons[lev])(S_old, U_old, V_old, RhoTheta_comp, 1, S_old.nGrowVect(),
                                 time, BCVars::cons_bc, true);
        }
    }

    //
    // So we must convert the fillpatched to momenta, including the ghost values.
    // This comes after the inflow perturbation above, since the dycore advances the
    //    momenta: a CPM_W perturbation of W_old must reach rW_old
    //
    const MultiFab* c_vfrac = nullptr;
    if (solverChoice.terrain_type == TerrainType::EB) {
        c_vfrac = &((get_eb(lev).get_const_factory())->getVolFrac());
    }

    VelocityToMomentum(U_old, rU_old[lev].nGrowVect(),
                       V_old, rV_old[lev].nGrowVect(),
                       W_old, rW_old[lev].nGrowVect(),
                       S_old, rU_old[lev], rV_old[lev], rW_old[lev],
                       Geom(lev).Domain(),
                       domain_bcs_type, c_vfrac, cf_fine_side(lev, S_old));

    // configure SurfaceLayer params if needed
    bool updated_prim = false;
    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
        if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
            AMREX_ALWAYS_ASSERT(m_SurfaceLayer[ori]);
            if (!updated_prim) {
                // This only needs to be done once
                IntVect ng = Theta_prim[lev]->nGrowVect();
                MultiFab::Copy(  *Theta_prim[lev], S_old, RhoTheta_comp, 0, 1, ng);
                MultiFab::Divide(*Theta_prim[lev], S_old, Rho_comp     , 0, 1, ng);
                if (solverChoice.moisture_type != MoistureType::None) {
                    ng = Qv_prim[lev]->nGrowVect();

                    MultiFab::Copy(  *Qv_prim[lev], S_old, RhoQ1_comp, 0, 1, ng);
                    MultiFab::Divide(*Qv_prim[lev], S_old, Rho_comp  , 0, 1, ng);

                    if (solverChoice.moisture_indices.qr > -1) {
                        MultiFab::Copy(  *Qr_prim[lev], S_old, solverChoice.moisture_indices.qr, 0, 1, ng);
                        MultiFab::Divide(*Qr_prim[lev], S_old, Rho_comp  , 0, 1, ng);
                    } else {
                        Qr_prim[lev]->setVal(0);
                    }
                }
                updated_prim = true;
            }
            // NOTE: std::swap above causes the field ptrs to be out of date.
            //       Reassign the field ptrs for MAC avg computation.
            m_SurfaceLayer[ori]->update_mac_ptrs(lev, vars_old, Theta_prim, Qv_prim, Qr_prim);
            m_SurfaceLayer[ori]->update_pblh(lev, vars_old, z_phys_cc[lev].get(),
                                             solverChoice.moisture_indices);

#ifdef ERF_USE_NETCDF
            double elapsed_time_since_start_low = time + (start_time - start_low_time);
#else
            double elapsed_time_since_start_low = time;
#endif
            if (static_cast<int>(ori) == Orientation::zlo()) {
                // The force-restore update after the dycore takes the step dt_lev
                set_surface_layer_skin(lev, static_cast<Real>(dt_lev));
                set_surface_layer_snow_roughness(lev);
            }
            m_SurfaceLayer[ori]->update_fluxes(lev, time, elapsed_time_since_start_low,
                                               S_old, z_phys_nd[lev], walldist[lev]);
        }
    }

#if defined(ERF_USE_WINDFARM)
    // **************************************************************************************
    // Update the windfarm sources
    // **************************************************************************************
    if (solverChoice.windfarm_type != WindFarmType::None) {
        // The actuator disk models write the power output only from level 0
        windfarm->set_write_power_output(lev == 0);
        advance_windfarm(Geom(lev), dt_lev, S_old,
                         U_old, V_old, W_old, vars_windfarm[lev],
                         Nturb[lev], SMark[lev],
                         z_phys_nd[lev].get(), z_phys_cc[lev].get(), time);
    }

#endif

#ifdef ERF_USE_MOVING_BODIES
    // **************************************************************************************
    // Advance the structure model (erf.structures.model) over this step of its level,
    // from the state at the start of the step; its momentum source then holds over the step
    // **************************************************************************************
    if (m_structure_model && lev == m_structure_model->level(finest_level)) {
        advance_structure_model(lev, time, dt_lev, U_old, V_old, W_old, S_old);
    }

    // On a coarser level, the model's latest source restricted onto this level, held over the
    // step, so that the air under the finer level feels the force while this level steps
    if (m_structure_model && lev < m_structure_model->level(finest_level)) {
        make_structure_coarse_sources(lev);
    }
#endif

    // **************************************************************************************
    // Update the radiation sources with the "old" state
    // **************************************************************************************
    advance_radiation(lev, S_old, dt_lev);

    // The building faces on this step's two-stream sweep (erf.ibseb.radiation = two_stream),
    // with the state at the start of the step that the sweep saw: after any direct inflow
    // perturbation above, and with the ground surface layer's Obukhov length and boundary-layer
    // height of this step's update_fluxes (the call at the start of the step sees the previous
    // step's).
    if (ibseb_after_radiation()) {
        ibseb_advance(lev, time, dt_lev, vars_old[lev][Vars::cons],
                      vars_old[lev][Vars::xvel], vars_old[lev][Vars::yvel], vars_old[lev][Vars::zvel]);
    }

    // **************************************************************************************
    // Update the "old" state using SHOC
    // **************************************************************************************
    if (solverChoice.turbChoice[lev].uses_shoc_family()) {
        // Get SFC fluxes from SurfaceLayer
        if (m_SurfaceLayer[Orientation::zlo()]) {
            Vector<const MultiFab*> mfs = {&S_old, &U_old, &V_old, &W_old};
            m_SurfaceLayer[Orientation::zlo()]->impose_SurfaceLayer_bcs(lev, mfs, Tau[lev],
                                                                        SFS_hfx1_lev[lev].get() , SFS_hfx2_lev[lev].get() , SFS_hfx3_lev[lev].get(),
                                                                        SFS_q1fx1_lev[lev].get(), SFS_q1fx2_lev[lev].get(), SFS_q1fx3_lev[lev].get(),
                                                                        z_phys_nd[lev].get(), &mfvec_surface_fluxes[lev]);
        }

        // Apply SHOC before the dycore so it sees a coherent state.
        Real* w_sub = (solverChoice.custom_w_subsidence) ? d_w_subsid[lev].data() : nullptr;
        if (solverChoice.turbChoice[lev].uses_native_shoc()) {
            compute_native_shoc_tendencies(lev, &S_old, &U_old, &V_old, &W_old, w_sub,
                                           Tau[lev][TauType::tau13].get(), Tau[lev][TauType::tau23].get(),
                                           SFS_hfx3_lev[lev].get()       , SFS_q1fx3_lev[lev].get()      ,
                                           eddyDiffs_lev[lev].get()      , z_phys_nd[lev].get()          ,
                                           dt_lev);

            if (native_shoc_driver[lev]) {
                // Native SHOC updates the old-time state before the dycore reads it.
                // Re-fill the updated state, velocities, and momenta now so the
                // pre-dycore checks and strain calculation see coherent fields.
                Vector<MultiFab*> mfs_vel = {&S_old, &U_old, &V_old, &W_old};
                if (lev == 0) {
                    FillPatchCrseLevel(lev, time, mfs_vel, false);
                    VelocityToMomentum(U_old, rU_old[lev].nGrowVect(),
                                       V_old, rV_old[lev].nGrowVect(),
                                       W_old, rW_old[lev].nGrowVect(),
                                       S_old, rU_old[lev], rV_old[lev], rW_old[lev],
                                       Geom(lev).Domain(),
                                       domain_bcs_type, c_vfrac);
                } else {
                    Vector<MultiFab*> mfs_mom = {&S_old, &rU_old[lev], &rV_old[lev], &rW_old[lev]};
                    FillPatchFineLevel(lev, time, mfs_vel, mfs_mom,
                                       true, false);
                }
            }
        }
    }

    // **************************************************************************************
    // Update the "old" state with MYNN-EDMF's column solve (erf.mynnedmf.coupling = tendency)
    // **************************************************************************************
    if (solverChoice.turbChoice[lev].pbl_type == PBLType::MYNNEDMF &&
        solverChoice.turbChoice[lev].mynnedmf_tendencies)
    {
        AMREX_ALWAYS_ASSERT(m_SurfaceLayer[Orientation::zlo()] && mynnedmf_state[lev]);
        ApplyMYNNEDMFTendencies(dt_lev, S_old, U_old, V_old, W_old, Geom(lev),
                                *m_SurfaceLayer[Orientation::zlo()],
                                (solverChoice.moisture_type != MoistureType::None), lev,
                                z_phys_nd[lev].get(), solverChoice.moisture_indices,
                                qheating_rates[lev].get(), *mynnedmf_state[lev]);

        // As for SHOC: re-fill the updated state and velocities, and the momenta, so the
        // dycore sees coherent fields
        Vector<MultiFab*> mfs_vel = {&S_old, &U_old, &V_old, &W_old};
        if (lev == 0) {
            FillPatchCrseLevel(lev, time, mfs_vel, false);
            VelocityToMomentum(U_old, rU_old[lev].nGrowVect(),
                               V_old, rV_old[lev].nGrowVect(),
                               W_old, rW_old[lev].nGrowVect(),
                               S_old, rU_old[lev], rV_old[lev], rW_old[lev],
                               Geom(lev).Domain(),
                               domain_bcs_type, c_vfrac);
        } else {
            Vector<MultiFab*> mfs_mom = {&S_old, &rU_old[lev], &rV_old[lev], &rW_old[lev]};
            FillPatchFineLevel(lev, time, mfs_vel, mfs_mom,
                               true, false);
        }
    }

    const BoxArray&            ba = S_old.boxArray();
    const DistributionMapping& dm = S_old.DistributionMap();

    int nvars = S_old.nComp();

    // Source array for conserved cell-centered quantities -- this will be filled
    //     in the call to make_sources in ERF_TI_slow_rhs_pre.H
    MultiFab cc_source(ba,dm,nvars,1); cc_source.setVal(0);

    // Source arrays for momenta -- these will be filled
    //     in the call to make_mom_sources in ERF_TI_slow_rhs_pre.H
    BoxArray ba_x(ba); ba_x.surroundingNodes(0);
    MultiFab xmom_source(ba_x,dm,1,1); xmom_source.setVal(0);

    BoxArray ba_y(ba); ba_y.surroundingNodes(1);
    MultiFab ymom_source(ba_y,dm,1,1); ymom_source.setVal(0);

    BoxArray ba_z(ba); ba_z.surroundingNodes(2);
    MultiFab zmom_source(ba_z,dm,1,1); zmom_source.setVal(0);
    MultiFab    buoyancy(ba_z,dm,1,1); buoyancy.setVal(0);

    amrex::Vector<MultiFab> state_old;
    amrex::Vector<MultiFab> state_new;

    // **************************************************************************************
    // Here we define state_old and state_new which are to be advanced
    // **************************************************************************************
    // Initial solution
    // Note that "old" and "new" here are relative to each RK stage.
    state_old.push_back(MultiFab(S_old      , amrex::make_alias, 0, nvars)); // cons
    state_old.push_back(MultiFab(rU_old[lev], amrex::make_alias, 0,     1)); // xmom
    state_old.push_back(MultiFab(rV_old[lev], amrex::make_alias, 0,     1)); // ymom
    state_old.push_back(MultiFab(rW_old[lev], amrex::make_alias, 0,     1)); // zmom

    // Final solution
    // state_new at the end of the last RK stage holds the t^{n+1} data
    state_new.push_back(MultiFab(S_new      , amrex::make_alias, 0, nvars)); // cons
    state_new.push_back(MultiFab(rU_new[lev], amrex::make_alias, 0,     1)); // xmom
    state_new.push_back(MultiFab(rV_new[lev], amrex::make_alias, 0,     1)); // ymom
    state_new.push_back(MultiFab(rW_new[lev], amrex::make_alias, 0,     1)); // zmom

    // **************************************************************************************
    // Tests on the reasonableness of the solution before the dycore
    // **************************************************************************************
    // Test for NaNs after dycore
    if (check_for_nans > 1) {
        if (verbose > 1) {
            amrex::Print() << "Testing old state and vels for NaNs before dycore" << std::endl;
        }
        check_state_for_nans(S_old);
        check_vels_for_nans(rU_old[lev],rV_old[lev],rW_old[lev]);
    }

    // We only test on low temp if we have a moisture model, whose saturation vapor
    //    pressure correlations are only fit down to sat_min_fit_t
    if (solverChoice.moisture_type != MoistureType::None) {
        if (verbose > 1) {
            amrex::Print() << "Testing on low temperature before dycore" << std::endl;
        }
        check_for_low_temp(S_old);
    } else {
        if (verbose > 1) {
            amrex::Print() << "Testing on negative temperature before dycore" << std::endl;
        }
        check_for_negative_theta(S_old);
    }

    // **************************************************************************************
    // Update the dycore
    // **************************************************************************************
    advance_dycore(lev, state_old, state_new,
                   U_old, V_old, W_old,
                   U_new, V_new, W_new,
                   cc_source, xmom_source, ymom_source, zmom_source, buoyancy,
                   Geom(lev), dt_lev, time);

    // **************************************************************************************
    // Tests on the reasonableness of the solution after the dycore
    // **************************************************************************************
    // Test for NaNs after dycore
    if (check_for_nans > 0) {
        if (verbose > 1) {
            amrex::Print() << "Testing new state and vels for NaNs after dycore" << std::endl;
        }
        check_state_for_nans(S_new);
        check_vels_for_nans(rU_new[lev],rV_new[lev],rW_new[lev]);
    }

    // We only test on low temp if we have a moisture model, whose saturation vapor
    //    pressure correlations are only fit down to sat_min_fit_t
    if (solverChoice.moisture_type != MoistureType::None) {
        if (verbose > 1) {
            amrex::Print() << "Testing on low temperature after dycore" << std::endl;
        }
        check_for_low_temp(S_new);
    } else {
        // Otherwise we will test on negative (rhotheta) coming out of the dycore
        if (verbose > 1) {
            amrex::Print() << "Testing on negative temperature after dycore" << std::endl;
        }
        check_for_negative_theta(S_new);
    }

    // **************************************************************************************
    // With erf.lagged_mp_heating the dycore has added dt * mp_heating, the heating at fixed
    //    rho after the last step, to (rho theta): take it back out, so that the heating over
    //    this step is what the updates below give, and keep the state they start from.
    // **************************************************************************************
    MultiFab theta_m_before;
    if (mp_preview_at(lev)) {
        remove_lagged_mp_heating(lev, S_new, dt_lev, theta_m_before);
    }

    // **************************************************************************************
    // Apply the custom (rho theta) forcing in one update at fixed rho, after the dycore,
    //    the way microphysics updates theta (erf.custom_rhotheta_forcing_after_step).
    //    The source was set at the old time inside advance_dycore.
    // **************************************************************************************
    if (solverChoice.custom_rhotheta_forcing && solverChoice.custom_rhotheta_forcing_after_step)
    {
        apply_rhotheta_forcing_after_step(S_new, *rhotheta_src[lev],
                                          solverChoice.spatial_rhotheta_forcing,
                                          solverChoice.custom_forcing_prim_vars, dt_lev);
    }

    // **************************************************************************************
    // Update the microphysics (moisture)
    // **************************************************************************************
    if (!solverChoice.moisture_tight_coupling)
    {
        // S_new ghost cells are stale after the dycore RK stages; refresh
        // them before microphysics (Lagrangian particle interpolation reads
        // the ghost region for cells along level boundaries).
        if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
            if (lev == 0) {
                FillPatchCrseLevel(lev, t_new[lev],
                                   {&S_new, &U_new, &V_new, &W_new},
                                   /*cons_only=*/true);
            } else {
                FillPatchFineLevel(lev, t_new[lev],
                                   {&S_new, &U_new, &V_new, &W_new},
                                   {&S_new, &rU_new[lev], &rV_new[lev], &rW_new[lev]},
                                   /*fillset=*/true, /*cons_only=*/true);
            }
        }

        advance_microphysics(lev, S_new, dt_lev, iteration, time);

        // Test for NaNs after microphysics
        if (check_for_nans > 0) {
            amrex::Print() << "Testing new state for NaNs after advance_microphysics" << std::endl;
            check_state_for_nans(S_new);
        }
    }

    // Moisture tags: the water of the source regions takes their labels, that of the sinks loses them
    if (moisture_tags) {
        moisture_tags->apply_sources_and_sinks(S_new, geom[lev], geom[0], z_phys_cc[lev].get());
    }

    // The heating at fixed rho of this step, which the dycore will spread over the next one
    if (mp_preview_at(lev)) {
        set_lagged_mp_heating(lev, S_new, dt_lev, theta_m_before);
    }

    // **************************************************************************************
    // Update the land surface model
    // **************************************************************************************
    double time_at_end_of_step = time+dt_lev;
    advance_lsm(lev, S_new, U_new, V_new, time_at_end_of_step, dt_lev);

    // z_phys_nd is null for a ConstantDz mesh, so pass the pointer rather than dereferencing it
    // here: advance_urban is called unconditionally and only returns early once inside.
    advance_urban(lev, S_new, U_new, V_new, dt_lev, Geom(lev),
                  z_phys_nd[lev].get(), *eddyDiffs_lev[lev]);

    // Update the weighted average of land-surface and urban-model fields.  The models have now
    // integrated, so whatever they registered holds computed values from here on.
    if (m_SurfaceModel) {
        m_SurfaceModel->calculate_weight_average(lev, urb_frac_lev[lev][0].get());
        m_SurfaceModel->mark_fields_valid();
    }

#ifdef ERF_USE_PARTICLES
    // **************************************************************************************
    // Update the particle positions
    // **************************************************************************************
   evolveTracers(lev, dt_lev, vars_new, z_phys_nd);
#endif

    // ***********************************************************************************************
    // Impose domain boundary conditions here so that in FillPatching the fine data we won't
    // need to re-fill these
    // ***********************************************************************************************
    if (lev < finest_level) {
         IntVect ngvect_vels = vars_new[lev][Vars::xvel].nGrowVect();
         (*physbcs_cons[lev])(vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel],
                              0,vars_new[lev][Vars::cons].nComp(),
                              vars_new[lev][Vars::cons].nGrowVect(),time,BCVars::cons_bc,true);
            (*physbcs_u[lev])(vars_new[lev][Vars::xvel], vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel],
                              ngvect_vels,time,BCVars::xvel_bc,true);
            (*physbcs_v[lev])(vars_new[lev][Vars::yvel], vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel],
                              ngvect_vels,time,BCVars::yvel_bc,true);
            (*physbcs_w[lev])(vars_new[lev][Vars::zvel], vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel],
                              ngvect_vels,time,BCVars::zvel_bc,true);
    }

    // **************************************************************************************
    // Register old and new coarse data if we are at a level less than the finest level
    // **************************************************************************************
    if (lev < finest_level) {
        if (cf_width > 0) {
            // We must fill the ghost cells of these so that the parallel copy works correctly
            state_old[IntVars::cons].FillBoundary(geom[lev].periodicity());
            state_new[IntVars::cons].FillBoundary(geom[lev].periodicity());
            FPr_c[lev].RegisterCoarseData({&state_old[IntVars::cons], &state_new[IntVars::cons]},
                                          {time, time+dt_lev});
        }

        if (cf_width >= 0) {
            // We must fill the ghost cells of these so that the parallel copy works correctly
            state_old[IntVars::xmom].FillBoundary(geom[lev].periodicity());
            state_new[IntVars::xmom].FillBoundary(geom[lev].periodicity());
            state_old[IntVars::ymom].FillBoundary(geom[lev].periodicity());
            state_new[IntVars::ymom].FillBoundary(geom[lev].periodicity());
            RegisterCoarseMomentumCF(lev, state_old[IntVars::xmom], state_new[IntVars::xmom],
                                     state_old[IntVars::ymom], state_new[IntVars::ymom],
                                     {time, time+dt_lev});

            state_old[IntVars::zmom].FillBoundary(geom[lev].periodicity());
            state_new[IntVars::zmom].FillBoundary(geom[lev].periodicity());
            RegisterCoarseZMomentumCF(lev, state_old[IntVars::zmom], state_new[IntVars::zmom],
                                      {time, time+dt_lev});
        }

            //
            // Now create a MultiFab that holds (S_new - S_old) / dt from the coarse level interpolated
            //     on to the coarse/fine boundary at the fine resolution
            //
            Interpolater* mapper_f = &face_cons_linear_interp;

            // PhysBCFunctNoOp null_bc;
            // MultiFab tempx(vars_new[lev+1][Vars::xvel].boxArray(),vars_new[lev+1][Vars::xvel].DistributionMap(),1,0);
            // tempx.setVal(0);
            // xmom_crse_rhs[lev+1].setVal(0);
            // FPr_u[lev].FillSet(tempx               , time       , null_bc, domain_bcs_type);
            // FPr_u[lev].FillSet(xmom_crse_rhs[lev+1], time+dt_lev, null_bc, domain_bcs_type);
            // MultiFab::Subtract(xmom_crse_rhs[lev+1],tempx,0,0,1,IntVect{0});
            // xmom_crse_rhs[lev+1].mult(one/dt_lev,0,1,0);

            // MultiFab tempy(vars_new[lev+1][Vars::yvel].boxArray(),vars_new[lev+1][Vars::yvel].DistributionMap(),1,0);
            // tempy.setVal(0);
            // ymom_crse_rhs[lev+1].setVal(0);
            // FPr_v[lev].FillSet(tempy               , time       , null_bc, domain_bcs_type);
            // FPr_v[lev].FillSet(ymom_crse_rhs[lev+1], time+dt_lev, null_bc, domain_bcs_type);
            // MultiFab::Subtract(ymom_crse_rhs[lev+1],tempy,0,0,1,IntVect{0});
            // ymom_crse_rhs[lev+1].mult(one/dt_lev,0,1,0);

            MultiFab temp_state(zmom_crse_rhs[lev+1].boxArray(),zmom_crse_rhs[lev+1].DistributionMap(),1,0);
            InterpFromCoarseLevel(temp_state,            IntVect{0}, IntVect{0}, state_old[IntVars::zmom], 0, 0, 1,
                                  geom[lev], geom[lev+1], refRatio(lev), mapper_f, domain_bcs_type, BCVars::zvel_bc);
            InterpFromCoarseLevel(zmom_crse_rhs[lev+1],  IntVect{0}, IntVect{0}, state_new[IntVars::zmom], 0, 0, 1,
                                  geom[lev], geom[lev+1], refRatio(lev), mapper_f, domain_bcs_type, BCVars::zvel_bc);
            MultiFab::Subtract(zmom_crse_rhs[lev+1],temp_state,0,0,1,IntVect{0});

            Real inv_dt = static_cast<Real>(one/dt_lev);
            zmom_crse_rhs[lev+1].mult(inv_dt,0,1,0);
    }

    // ***********************************************************************************************
    // Update the time averaged velocities if they are requested
    // ***********************************************************************************************
    if (solverChoice.time_avg_vel) {
        Time_Avg_Vel_atCC(dt[lev], t_avg_cnt[lev], vel_t_avg[lev].get(), U_new, V_new, W_new);
    }

    // A periodic face velocity is stored twice, at both ends of the domain; make the two copies equal
    if (solverChoice.face_sync_int > 0 && (istep[lev] % solverChoice.face_sync_int == 0)
        && geom[lev].isAnyPeriodic())
    {
        U_new.OverrideSync(geom[lev].periodicity());
        V_new.OverrideSync(geom[lev].periodicity());
        W_new.OverrideSync(geom[lev].periodicity());
    }

#ifdef ERF_USE_FIRE
    AdvanceFireCoupler(lev, time, dt_lev);
#endif

#ifdef ERF_USE_FLOOD
    // Advance the flood on the level its grid refines (erf.flood.anchor_level),
    // with the wind after the dycore and, when the engine asks for them, the
    // surface precipitation of this step's microphysics and the surface
    // pressure of the state after it. Nothing returns.
    if (m_flood_coupler && lev == m_flood_coupler->level()) {
        const SurfacePrecipAccumulationSources precip_sources =
            micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(lev)
                  : SurfacePrecipAccumulationSources{};
        FloodSurfacePressureSources pres_sources;
        pres_sources.cons     = &vars_new[lev][Vars::cons];
        pres_sources.z_nd     = z_phys_nd[lev].get();
        pres_sources.z_sfc_nd = (z_phys_nd[lev]) ? z_sfc_nd[lev].get() : nullptr;
        pres_sources.moist    = (solverChoice.moisture_type != MoistureType::None);
        m_flood_coupler->advance(time, dt_lev,
                                 vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel],
                                 *z_phys_cc[lev], precip_sources, pres_sources);
    }
#endif

    // The force-restore hydrology's rain of the step just taken (hydrology_begin_step above),
    // before the post-dycore balance step takes it. A no-op without the balance.
    if (force_restore_land.active() && seb_balance_runs(lev)) {
        force_restore_land.hydrology_end_step(lev, micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(lev)
                                                     : SurfacePrecipAccumulationSources{},
                                          geom[lev].Domain().smallEnd(2), dt_lev);
    }

    // ***********************************************************************************************
    // Two-stream radiation, post-dycore call: reports the cached flux
    // diagnostics and advances the force-restore surface state by dt_lev.
    // No column sweep runs here; that happened in advance_radiation above.
    // ***********************************************************************************************
    if (solverChoice.rad_type == RadiationType::TwoStream) {
#ifdef ERF_USE_NETCDF
        const MultiFab* lat_ptr = lat_m[lev].get();
        const MultiFab* lon_ptr = lon_m[lev].get();
#else
        const MultiFab* lat_ptr = nullptr;
        const MultiFab* lon_ptr = nullptr;
#endif
        const MultiFab* t_surf = (m_SurfaceLayer[Orientation::zlo()])
                               ? m_SurfaceLayer[Orientation::zlo()]->get_t_surf(lev)
                               : nullptr;
        // The fluxes the surface layer applied to the air during this step: the
        // H and LE the force-restore update removes from the ground.
        const MultiFab* sfc_sens_flux = nullptr;
        const MultiFab* sfc_laten_flux = nullptr;
        seb_surface_layer_fluxes(lev, sfc_sens_flux, sfc_laten_flux);
        Vector<const MultiFab*> radiation_inputs(6, nullptr);
        const bool noahmp_active = solverChoice.lsm_type == LandSurfaceType::NOAHMP;
        if (m_SurfaceModel) {
            radiation_inputs = m_SurfaceModel->get_radiation_fields(lev);
        }
        two_stream_rad.advance(lev, iteration, time + dt_lev, dt_lev, "post_dycore",
                               vars_old[lev][Vars::cons], z_phys_nd[lev].get(), geom[lev],
                               lsm, radiation_inputs, noahmp_active,
                               qheating_rates[lev].get(), rad_fluxes[lev].get(),
                               t_surf, sfc_sens_flux, sfc_laten_flux, lat_ptr, lon_ptr,
                               time + dt_lev + start_time, use_datetime,
                               lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get(),
                               seb_surface_maps(lev));
    }
    // RRTMGP driving the force-restore ground, post-dycore: the ground's residual and its
    // step by dt_lev on the net radiation formed before the dycore (advance_radiation).
    if (rrtmgp_land.active() && seb_balance_runs(lev)) {
        const MultiFab* sfc_sens_flux = nullptr;
        const MultiFab* sfc_laten_flux = nullptr;
        seb_surface_layer_fluxes(lev, sfc_sens_flux, sfc_laten_flux);
        rrtmgp_land.post_dycore(lev, istep[lev], dt_lev, lsm, sfc_sens_flux, sfc_laten_flux,
                                geom[lev].Domain().smallEnd(2), seb_surface_maps(lev),
                                lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get());
    }
    if (solverChoice.compute_mean_vars) {
        // The interval window is shared by all AMR levels.  Reset it before
        // accumulating the first sample whose step starts at or beyond the
        // configured reset time.  The restart reader restores the flags when
        // that time has already passed, so this is a one-shot transition.
        if (solverChoice.mean_vars_reset_mode == "time" &&
            time >= static_cast<double>(solverChoice.mean_vars_reset_time)) {
            if (mean_vars_time_reset_done == 0) {
                ResetIntervalMeans();
                mean_vars_time_reset_done = 1;
            }
        }

        Accumulate_Interval_Means(dt_lev, t_mean_cnt[lev], interval_means[lev].get(),
                                  U_new, V_new, W_new, S_new);
    }

}

#ifdef ERF_USE_FIRE
// Advance the fire on the level its grid refines (erf.fire.anchor_level).
// The coupler hands the engine the wind (before the dycore with passive and
// lagged coupling, after it with synchronous), the air temperature and
// humidity at k = 0 from the state before the dycore and, when the engine
// asks for it, the surface precipitation accumulated through this step's
// microphysics; it then holds the engine's fluxes for the next step.
//
// With erf.fire.finest_level_coupling the levels above the fire grid's give the wind where they
// cover the fire and take its fluxes. The fire advances with its grid's level (al), before those
// levels step, so vars_new holds their state at the start of the step; or, with
// erf.fire.advance_with_finer_level, with every step of the level above (lev = al + 1), after its
// dycore, on that level's state before it and on level al's state at the start of al's step.
// While that level does not exist the fire steps with its own (FireCoupler::step_level).
//
// A finer level can regrid between the fire's step and its own (level 2 inside level 1's step):
// every level that has a finer one puts the fluxes on the present boxes before that one steps.
void
ERF::AdvanceFireCoupler (int lev, double time, double dt_lev)
{
    if (m_fire_coupler) {
        const int al = m_fire_coupler->level();
        const int sl = m_fire_coupler->step_level(finest_level);
        const bool use_finer = m_fire_coupler->params().finest_level_coupling;
        if (lev == al || lev == sl || (use_finer && lev > al && lev < finest_level)) {
            std::vector<FireFinerLevel> finer_levels;
            if (use_finer) {
                int ratio = 1;
                for (int l = al+1; l <= finest_level; ++l) {
                    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(refRatio(l-1)[0] == refRatio(l-1)[1],
                        "[FIRE] erf.fire.finest_level_coupling needs the same refinement ratio in x and y");
                    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(grids[l].minimalBox().smallEnd(2) == geom[l].Domain().smallEnd(2),
                        "[FIRE] erf.fire.finest_level_coupling needs every finer level to start at the ground:"
                        " the fire reads the wind and puts its heat there");
                    ratio *= refRatio(l-1)[0];
                    auto& vars = (l == lev) ? vars_old[l] : vars_new[l];
                    finer_levels.push_back(FireFinerLevel{l, ratio, &vars[Vars::xvel], &vars[Vars::yvel],
                                                          z_phys_cc[l].get(), z_phys_nd[l].get(), grids[l], geom[l],
                                                          l == lev});  // filled at the start of its own step
                }
            }
            if (lev == sl) {
                // Which of level sl's steps inside level al's step this is, from 1 (iteration counts
                // the level's steps from the start of the run)
                const int substep = (sl > al) ? static_cast<int>(std::lround((time - t_old[al]) / dt_lev)) + 1 : 1;
                const SurfacePrecipAccumulationSources precip_sources =
                    micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(al)
                          : SurfacePrecipAccumulationSources{};
                m_fire_coupler->advance(time, dt_lev, vars_old[al][Vars::cons],
                                        vars_old[al][Vars::xvel], vars_old[al][Vars::yvel],
                                        vars_new[al][Vars::xvel], vars_new[al][Vars::yvel],
                                        *z_phys_cc[al], ba2d[al], Geom(al), precip_sources,
                                        use_finer ? &finer_levels : nullptr,
                                        substep, (sl > al) ? nsubsteps[sl] : 1);
            } else {
                m_fire_coupler->refresh_finer_fluxes(finer_levels);
            }
        }
    }
}
#endif

/**
 * The step of a level with erf.advance_atmosphere = false. The state at the end of the step is
 * the state at its start: vars_new is copied to vars_old, with its ghost cells, so both hold
 * what a step leaves in them. The radiation, the surface schemes, the dycore and the
 * microphysics do not run. The fire coupling advances on the held state.
 *
 * @param[in] lev level of refinement (CheckAdvanceAtmosphere allows level 0 only)
 * @param[in] time start time of the step
 * @param[in] dt_lev time step of this level
 */
void
ERF::AdvanceWithoutAtmosphere (int lev, double time, double dt_lev)
{
    BL_PROFILE("ERF::AdvanceWithoutAtmosphere()");

    for (int var = 0; var < Vars::NumTypes; ++var) {
        const MultiFab& mf_new = vars_new[lev][var];
        MultiFab::Copy(vars_old[lev][var], mf_new, 0, 0, mf_new.nComp(), mf_new.nGrowVect());
    }

#ifdef ERF_USE_FIRE
    AdvanceFireCoupler(lev, time, dt_lev);
#else
    amrex::ignore_unused(time, dt_lev);
#endif
}
