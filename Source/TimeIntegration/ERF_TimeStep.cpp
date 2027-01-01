#include <ERF.H>
#include <ERF_SurfaceLayer.H>
#include <ERF_Utils.H>
#include <ERF_ReadFromWRFBdy.H>
#include <ERF_ReadFromERFBdy.H>
#include <ERF_LagrangianMicrophysics.H>
#include "Microphysics/SBM/ERF_SBMAMRFluxRegister.H"
#include "Microphysics/SBM/ERF_SBMTransport.H"

using namespace amrex;

/**
 * Function that coordinates the evolution across levels -- this calls Advance to do the
 * actual advance at this level,  then recursively calls itself at finer levels
 *
 * @param[in] lev level of refinement (coarsest level is 0)
 * @param[in] time start time for time advance
 * @param[in] iteration time step counter
 */

void
ERF::timeStep (int lev, double time, int /*iteration*/)
{
    //
    // We need to FillPatch the coarse level before assessing whether to regrid
    // We have not done the swap yet so we fill the "new" which will become the "old"
    //
    MultiFab& S_new = vars_new[lev][Vars::cons];
    MultiFab& U_new = vars_new[lev][Vars::xvel];
    MultiFab& V_new = vars_new[lev][Vars::yvel];
    MultiFab& W_new = vars_new[lev][Vars::zvel];

#ifdef ERF_USE_NETCDF
    //
    // Since we now only read in a subset of the time slices in wrfbdy and
    //     wrflowinp, we need to check whether it's time to read in more.
    //
    bool use_moist = (solverChoice.moisture_type != MoistureType::None);
    if (solverChoice.use_real_bcs && (lev==0))
    {
        MultiFab r_hse(base_state[lev], make_alias, BaseState::r0_comp, 1);
        Array<MultiFab*, AMREX_SPACEDIM> area_vec = {ax[lev].get(), ay[lev].get(), az[lev].get()};

        int ntimes = bdy_data_xlo.size();
        double time_since_start_bdy = time + (start_time - start_bdy_time);
        int n_time_old = std::min(static_cast<int>( (time_since_start_bdy        ) /  bdy_time_interval), ntimes-1);
        int n_time_new = std::min(static_cast<int>( (time_since_start_bdy+dt[lev]) /  bdy_time_interval), ntimes-1);

        for (int itime = 0; itime < ntimes; itime++)
        {
            /*
            if (bdy_data_xlo[itime].size() > 0) {
                amrex::Print() << "HAVE  BDY DATA AT TIME " << itime << std::endl;
            } else {
                amrex::Print() << " NO   BDY DATA AT TIME " << itime << std::endl;
            }
            */

            // Note that we never release itime == 0 because it is used for the spatial interpolation at later times
            bool clear_itime = (itime > 0 && itime < n_time_old);

            if (clear_itime && bdy_data_xlo[itime].size() > 0) {
                bdy_data_xlo[itime].clear();
                bdy_data_xhi[itime].clear();
                bdy_data_ylo[itime].clear();
                bdy_data_yhi[itime].clear();
                //amrex::Print() << "CLEAR BDY DATA AT TIME " << itime << std::endl;
            }

            bool need_itime = (itime >= n_time_old && itime <= n_time_new+1);
            //if (need_itime) { amrex::Print()  << "NEED  BDY DATA AT TIME " << itime << std::endl; }

            // Handle erfbdy files (AMReX native format).
            if (use_erfbdy) {
                if (bdy_data_xlo[itime].size() == 0 && need_itime) {
                    read_from_erfbdy(itime, erfbdy_file,
                                     bdy_data_xlo, bdy_data_xhi,
                                     bdy_data_ylo, bdy_data_yhi,
                                     nvars_erfbdy, real_width);
                }
            // Handle wrfbdy files (NetCDF format).
            } else {
                if (bdy_data_xlo[itime].size() == 0 && need_itime) {
                    bool is_anelastic = (solverChoice.compressibility_type[0] != CompressibilityType::FullyCompressible);
                    read_and_convert_from_wrfbdy(itime,nc_bdy_file,bdy_data_xlo,bdy_data_xhi,bdy_data_ylo,bdy_data_yhi,
                                                 wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                                 mapfac[lev],
                                                 z_phys_cc[lev], z_phys_nd[lev],
                                                 vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel], vars_new[lev][Vars::cons],
                                                 r_hse, area_vec, geom[lev], use_moist, use_theta_m_bdy, domain_bcs_type,
                                                 real_width, bdy_time_interval, is_anelastic);
                }
            } // use_erfbdy
        } // itime
    } // use_real_bcs && lev == 0

    if (!nc_low_file.empty() && (lev==0))
    {
        int ntimes = low_data_zlo.size();
        double time_since_start_low = time + (start_time - start_low_time);
        int n_time_old = std::min(static_cast<int>( (time_since_start_low        ) /  low_time_interval), ntimes-1);
        int n_time_new = std::min(static_cast<int>( (time_since_start_low+dt[lev]) /  low_time_interval), ntimes-1);

        for (int itime = 0; itime < ntimes; itime++)
        {
            /*
            if (low_data_zlo[itime].size() > 0) {
                amrex::Print() << "HAVE  LOW DATA AT TIME " << itime << std::endl;
            } else {
                amrex::Print() << " NO   LOW DATA AT TIME " << itime << std::endl;
            }
            */

            bool clear_itime = (itime < n_time_old);

            if (clear_itime && low_data_zlo[itime].size() > 0) {
                low_data_zlo[itime].clear();
                //amrex::Print() << "CLEAR LOW DATA AT TIME " << itime << std::endl;
            }

            bool need_itime = (itime >= n_time_old && itime <= n_time_new+1);
            //if (need_itime) { amrex::Print()  << "NEED  LOW DATA AT TIME " << itime << std::endl; }

            if (low_data_zlo[itime].size() == 0 && need_itime) {
                read_from_wrflow(itime, nc_low_file, geom[lev].Domain(), low_data_zlo);

                update_sst_tsk(lev, itime, geom[lev], ba2d[lev],
                               sst_lev[lev], tsk_lev[lev],
                               m_SurfaceLayer[Orientation(Direction::z, Orientation::low)], low_data_zlo,
                               S_new, lmask_lev[lev][0], use_moist);

                // Give the finer levels this slice too, coarsest first, and point the surface
                // layer at it: a level with a wrflow file of its own (erf.nc_low_file_<lev>)
                // reads it from that file, and any other level -- made by refinement, or from
                // an init file of its own -- takes it from its parent.
                auto& SurfLayer = m_SurfaceLayer[Orientation(Direction::z, Orientation::low)];
                for (int flev = 1; flev <= finest_level; ++flev) {
                    if (has_own_low_file(flev)) {
                        read_own_low_slice(flev, itime, SurfLayer);
                        continue;
                    }
                    Interp2DTimeSlice(flev, itime, sst_lev, ba2d[flev], dmap[flev]);
                    Interp2DTimeSlice(flev, itime, tsk_lev, ba2d[flev], dmap[flev]);
                    if (SurfLayer) {
                        if (itime < static_cast<int>(sst_lev[flev].size()) && sst_lev[flev][itime]) {
                            SurfLayer->update_sst_ptr(flev, itime, sst_lev[flev][itime].get());
                        }
                        if (itime < static_cast<int>(tsk_lev[flev].size()) && tsk_lev[flev][itime]) {
                            SurfLayer->update_tsk_ptr(flev, itime, tsk_lev[flev][itime].get());
                        }
                    }
                }
            }
        } // itime
    } // have nc_low_file && lev == 0
#endif

    //
    // NOTE: the momenta here are not fillpatched (they are only used as scratch space)
    //
    if (lev == 0) {
        FillPatchCrseLevel(lev, time, {&S_new, &U_new, &V_new, &W_new});
    } else if (lev < finest_level) {
        FillPatchFineLevel(lev, time, {&S_new, &U_new, &V_new, &W_new},
                           {&S_new, &rU_new[lev], &rV_new[lev], &rW_new[lev]});
    }

    // We may need to regrid: every regrid_int steps, or when a nest read from an init file
    //     reaches its start time, which ErrorEst compares with t_new (= time here) as well.
    //     The second needs no regrid_int, so a nest that starts after the run does not
    //     force a regrid on every step. It regrids from level 0, at the start of a coarse step,
    //     as the gridding at the start of the run does: a regrid from the nest's parent
    //     could only clip the nest to fit inside the parent's grids.
    const bool nest_due = (lev == 0) && (lev < max_level) && any_nest_start_due(t_new[lev]);

    if (regrid_int > 0 || nest_due)
    {
        // help keep track of whether a level was already regridded
        // from a coarser level call to regrid
        static Vector<int> last_regrid_step(max_level+1, 0);

        // regrid changes level "lev+1" so we don't regrid on max_level
        // also make sure we don't regrid fine levels again if
        // it was taken care of during a coarser regrid
        if (lev < max_level)
        {
            const bool periodic_regrid = (regrid_int > 0) && (istep[lev] % regrid_int == 0) &&
                                         (istep[lev] > last_regrid_step[lev]);
            if (periodic_regrid || nest_due)
            {
                // regrid could add newly refine levels (if finest_level < max_level)
                // so we save the previous finest level index
                int old_finest = finest_level;

                if (solverChoice.coupling_type == CouplingType::TwoWay &&
                    solverChoice.moisture_type != MoistureType::None &&
                    Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian &&
                    finest_level >= 1) {
                    micro->AverageDownMicroVars(finest_level);
                    for (int flev = finest_level-1; flev >= lev; --flev) {
                        AverageDownMoistStateTo(flev);
                    }
                }

#ifdef ERF_USE_PARTICLES
                // Snapshot the per-level particle BoxArrays before regrid so
                // we can identify cells that lost fine coverage and merge
                // them down to the coarse-level SD density.
                Vector<BoxArray> old_pc_ba;
                if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
                    auto* pc = dynamic_cast<LagrangianMicrophysics&>(*micro).getParticleContainer();
                    AMREX_ALWAYS_ASSERT(pc != nullptr);
                    old_pc_ba.resize(old_finest + 1);
                    for (int k = 0; k <= old_finest; k++) {
                        old_pc_ba[k] = pc->ParticleBoxArray(k);
                    }
                }
#endif

                // IBSEB faces index the current boxes and carry prognostic skin/slab
                // temperatures. Save their compact keyed state before AMR replaces
                // any boxes; rebuild the geometry only when the hierarchy changes.
                // This collective snapshot is also taken when regrid() ultimately leaves
                // the grids unchanged. The current regrid callbacks leave m_ibseb intact,
                // so the capture could be deferred until a change is detected if profiling
                // shows this conservative, pre-regrid snapshot to be significant.
                std::vector<IBFaceSet::RegridState> ibseb_old_state;
                Vector<BoxArray> ibseb_old_grids;
                Vector<Vector<int>> ibseb_old_pmap;
                if (ibseb_params.enable) {
                    ibseb_old_state.reserve(old_finest + 1);
                    ibseb_old_grids.reserve(old_finest + 1);
                    ibseb_old_pmap.reserve(old_finest + 1);
                    for (int k = 0; k <= old_finest; ++k) {
                        AMREX_ALWAYS_ASSERT(m_ibseb[k]);
                        ibseb_old_state.push_back(m_ibseb[k]->capture_regrid_state());
                        ibseb_old_grids.push_back(grids[k]);
                        ibseb_old_pmap.push_back(dmap[k].ProcessorMap());
                    }
                }

                regrid(lev, static_cast<Real>(time));

                // A nest whose parent this regrid has just made can only be tagged now that
                //    the parent exists: regrid again while that adds a level
                if (nest_due) {
                    int made_finest = old_finest;
                    while (finest_level > made_finest && any_nest_start_due(t_new[lev])) {
                        made_finest = finest_level;
                        regrid(lev, static_cast<Real>(time));
                    }
                }

                if (ibseb_params.enable) {
                    bool changed = (finest_level != old_finest);
                    for (int k = 0; !changed && k <= finest_level; ++k) {
                        changed = (grids[k] != ibseb_old_grids[k] ||
                                   dmap[k].ProcessorMap() != ibseb_old_pmap[k]);
                    }
                    if (changed) { ibseb_rebuild_after_regrid(ibseb_old_state); }
                }

#ifdef ERF_USE_PARTICLES
                if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
                    auto* pc = dynamic_cast<LagrangianMicrophysics&>(*micro).getParticleContainer();
                    AMREX_ALWAYS_ASSERT(pc != nullptr);
                    // Sync the particle container's per-level storage with
                    // the post-regrid BoxArrays/DistributionMaps before any
                    // iMultiFab-based work touches it.  Note: this is the
                    // bare ParticleContainer::Redistribute (no SplitMerge);
                    // tag-based splitting and merging still run below.
                    pc->Redistribute();
                    // Split super-droplets that ended up on a level deeper
                    // than their tag indicates (cumulative cascading split
                    // for L0-natives that landed directly on L1 or L2 after
                    // the regrid created multiple new levels in one shot).
                    pc->SplitParticlesForRefinement(finest_level);
                }
                // Redistribute moves split daughters to their destination
                // sub-cells and runs each species' SplitMergeAtLevelBoundary,
                // whose per-level tag-normalizing merge sweep cleans up any
                // leftover super-droplets from levels that have just vanished.
                particleData.Redistribute(z_phys_nd);

                if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
                    auto* pc = dynamic_cast<LagrangianMicrophysics&>(*micro).getParticleContainer();
                    AMREX_ALWAYS_ASSERT(pc != nullptr);
                    // Reduce SD count in cells that lost fine-level coverage.
                    // Walks old_finest..1 so each level's masked merge runs
                    // while clev = k-1 still holds the just-moved fines.
                    for (int k = old_finest; k >= 1; k--) {
                        pc->MergeParticlesAtDerefinement(k, old_pc_ba[k], refRatio(k-1));
                    }
                    if (solverChoice.diffChoice.n_qstate_nonmoist > 0) {
                        for (int k = lev; k <= finest_level; ++k) {
                            micro->Update_Diagnostic_State_Lev(k, vars_new[k][Vars::cons], *z_phys_nd[k]);
                        }
                    }
                }
#endif

                // A regrid makes the finer levels' surface layer again without the fields an
                //    ocean coupler supplies on level 0: hand them over again. The regrid
                //    leaves levels lev and below as they were
                FillCoupledCurrentOnFinerLevels(lev+1);
                FillCoupledSSTOnFinerLevels(lev+1);
                StartFinerA2OPrecipSnapshots();

                // mark that we have regridded this level already
                for (int k = lev; k <= finest_level; ++k) {
                    last_regrid_step[k] = istep[k];
                }

                // if there are newly created levels, set the time step
                for (int k = old_finest+1; k <= finest_level; ++k) {
                    dt[k] = dt[k-1] / static_cast<double>(nsubsteps[k]);
                }

                // The CFL limit of a fixed dt on the new grids, before they take a step; a
                // lowered fixed dt applies from the next coarse step
                CheckFixedDtCFLLimitAfterRegrid(lev);

                // A regridded level over steep terrain may need a larger beta_s before
                // its first substep, not at the next ComputeDt
                for (int k = lev+1; k <= finest_level; ++k) {
                    CheckBetaSStability(k);
                }

                // The terrain under each regridded level has moved with its
                // grids.  Find it now, as start-up does, so that a level the
                // nudging cannot handle (on a terrain-fitted mesh, one whose
                // grids no longer reach the ground) is refused here rather
                // than part-way through the next right-hand side.
                if (solverChoice.nudging_from_observations && obs_nudging) {
                    for (int k = lev+1; k <= finest_level; ++k) {
                        obs_nudging->prepare_level(k, geom[k], vars_new[k][Vars::cons],
                                                   z_phys_nd[k].get(), time);
                    }
                }
            } // if
        } // lev
    }

    // Update what we call "old" and "new" time.  These are set from the start time
    // handed down by the coarser level rather than accumulated with "+=", so that a
    // finer level's clock cannot drift away from its parent's over many steps.
    t_old[lev] = time;
    t_new[lev] = time + dt[lev];
    // With erf.radiation.seb_leaf_area_index_follows_date, the leaf area index of the
    // level at the start of its step (a no-op otherwise); a level a regrid has just made
    // has had no step yet.
    force_restore_land.set_model_time(lev, start_time + t_old[lev]);

    if (Verbose()) {
        amrex::Print() << "[Level " << lev << " step " << istep[lev]+1 << "] ";
        amrex::Print() << std::setprecision(timeprecision)
                       << "ADVANCE from elapsed time = " << t_old[lev] << " to " << t_new[lev]
                       << " with dt = " << dt[lev] << std::endl;
    }

    // Start each SBM coarse/fine register interval before the coarse step.
    // It remains pending until the coarse advance and every fine substep are
    // accepted below; only then may post_timestep consume it.
    if (sbm_state_manager && lev < finest_level &&
        lev + 1 < static_cast<int>(sbm_amr_flux_regs.size()) &&
        sbm_amr_flux_regs[lev + 1]) {
        std::string diagnostic;
        if (!sbm_amr_flux_regs[lev + 1]->begin_interval(
                time, time + dt[lev], nsubsteps[lev + 1], diagnostic)) {
            Abort("SBM AMR register interval at ERF::timeStep: " + diagnostic);
        }
    }

    // Advance a single level for a single time step
    Advance(lev, time, dt[lev], istep[lev], nsubsteps[lev]);
    // ... and at its end, the value the next step takes, which the outputs show.
    force_restore_land.set_model_time(lev, start_time + t_new[lev]);

    if (sbm_state_manager) {
        std::string diagnostic;
        if (!sbm_transport ||
            !sbm_transport->accept_physical_step(
                lev, time, time + dt[lev], diagnostic)) {
            Abort("SBM AMR register step admission at ERF::timeStep: " + diagnostic);
        }
    }

    ++istep[lev];

    if (Verbose()) {
        amrex::Print() << "[Level " << lev << " step " << istep[lev] << "] ";
        amrex::Print() << "Advanced " << CountCells(lev) << " cells" << std::endl;
    }

    if (lev < finest_level)
    {
        // recursive call for next-finer level
        for (int i = 1; i <= nsubsteps[lev+1]; ++i)
        {
            double strt_time_for_fine = time + (i-1)*dt[lev+1];
            timeStep(lev+1, strt_time_for_fine, i);
        }

        // The finer level has now reached this level's new time; make the two agree
        // exactly rather than to within the roundoff of summing its substeps.
        t_new[lev+1] = t_new[lev];
        // ... and the finer levels' leaf area index takes that time too (no round-off
        // between the levels' model dates).
        for (int flev = lev + 1; flev <= finest_level; ++flev) {
            force_restore_land.set_model_time(flev, start_time + t_new[lev]);
        }

        // Two-way coupling: the finer level onto this one, before this level's next step resets
        // the flux register of their interface.  Level 0 is synchronized in post_timestep.
        if (solverChoice.coupling_type == CouplingType::TwoWay && lev > 0) {
            synchronize_with_finer(lev);
        }
#ifdef ERF_USE_FIRE
        // A fire on a finer level has reached this time too; its fields take the same time
        if (m_fire_coupler && m_fire_coupler->step_level(finest_level) > lev) {
            m_fire_coupler->set_fields_time(t_new[lev]);
        }
#endif
#ifdef ERF_USE_FLOOD
        // A flood on a finer level has reached this time too
        if (m_flood_coupler && m_flood_coupler->level() > lev) {
            m_flood_coupler->set_fields_time(t_new[lev]);
        }
#endif
    }

    if ( verbose && lev == 0 && solverChoice.moisture_type != MoistureType::None) {
        amrex::Print() << "Cloud fraction " << time << "  " << cloud_fraction(time) << std::endl;
    }
}
