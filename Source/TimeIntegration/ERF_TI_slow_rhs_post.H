#include "ERF_SrcHeaders.H"

    auto slow_rhs_fun_post = [&,bogus_large_value_d=bogus_large_value](Vector<MultiFab>& S_rhs,
                                 Vector<MultiFab>& S_old,
                                 Vector<MultiFab>& S_new,
                                 Vector<MultiFab>& S_data,
                                 const double old_step_time,
                                 const double old_stage_time,
                                 const double new_stage_time,
                                 const int nrk)
    {
        // Note that the "old" and "new" metric terms correspond to
        // t^n and the RK stage (either t^*, t^** or t^{n+1} that this source
        // will be used to advance to
        double slow_dt = new_stage_time - old_step_time;

        if (verbose) amrex::Print() << "Time integration of scalars at level " << level
                                    << std::setprecision(timeprecision)
                                    << " from " << old_step_time << " to " << new_stage_time
                                    << " with dt = " << slow_dt
                                    << " using RHS created at " << old_stage_time << std::endl;

        const GpuArray<Real, AMREX_SPACEDIM> dxInv = fine_geom.InvCellSizeArray();

        // *************************************************************************
        // Set up flux registers if using two_way coupling
        // *************************************************************************
        YAFluxRegister* fr_as_crse = nullptr;
        YAFluxRegister* fr_as_fine = nullptr;
        if (solverChoice.coupling_type == CouplingType::TwoWay && finest_level > 0)
        {
            if (level < finest_level) {
                fr_as_crse = getAdvFluxReg(level+1);
            }
            if (level > 0) {
                fr_as_fine = getAdvFluxReg(level);
            }
        }

        MultiFab* new_detJ =
           (solverChoice.terrain_type == TerrainType::MovingFittedMesh) ? (detJ_cc_new[level].get()) : (detJ_cc[level].get());

        // Immersed Forcing
        MultiFab* terrain_blank = (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                   solverChoice.buildings_type == BuildingsType::ImmersedForcing) ?
            terrain_blanking[level].get() : nullptr;
        MultiFab* terrain_blank_xface = (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                         solverChoice.buildings_type == BuildingsType::ImmersedForcing) ?
            terrain_blanking_xface[level].get() : nullptr;
        MultiFab* terrain_blank_yface = (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                         solverChoice.buildings_type == BuildingsType::ImmersedForcing) ?
            terrain_blanking_yface[level].get() : nullptr;
        MultiFab* terrain_blank_zface = (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                         solverChoice.buildings_type == BuildingsType::ImmersedForcing) ?
            terrain_blanking_zface[level].get() : nullptr;

        erf_sbm::SBMAMRStageParent sbm_parent_stage;
        const erf_sbm::SBMAMRStageParent* sbm_parent_stage_ptr = nullptr;
        if (sbm_state_manager != nullptr && level > 0) {
            sbm_parent_stage.conserved_old =
                &vars_old[level - 1][Vars::cons];
            sbm_parent_stage.conserved_new =
                &vars_new[level - 1][Vars::cons];
            sbm_parent_stage.old_time = t_old[level - 1];
            sbm_parent_stage.new_time = t_new[level - 1];
            sbm_parent_stage.fine_step_dt = dt_advance;
            sbm_parent_stage.refinement_ratio = refRatio(level - 1);
            sbm_parent_stage.profile_parent_fill =
                solverChoice.sbm_amr_qualification_test;
            sbm_parent_stage.validate_split_ghost_values =
                solverChoice.sbm_amr_qualification_expect_split;
            sbm_parent_stage.inject_parent_store_fault =
                solverChoice.sbm_amr_qualification_parent_store_fault;
            sbm_parent_stage_ptr = &sbm_parent_stage;
        }

        // Pseudo-incompressible: the upwind direction erf_slow_rhs_pre advected with in this stage
        Array<const MultiFab*,AMREX_SPACEDIM> upw_dir{AMREX_D_DECL(nullptr,nullptr,nullptr)};
        if (solverChoice.compressibility_type[level] == CompressibilityType::PseudoIncompressible &&
            solverChoice.terrain_type != TerrainType::EB) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                upw_dir[idim] = pi_upw_dir_stage[level][idim].get();
            }
        }

        erf_slow_rhs_post(level, finest_level, nrk,
                          old_step_time, old_stage_time, new_stage_time, slow_dt,
                          micro->Get_Qstate_Moist_Size(),
                          S_rhs, S_old, S_new, S_data, S_prim, avg_xmom[level], avg_ymom[level], avg_zmom[level],
                          upw_dir,
                          xvel_new, yvel_new, zvel_new, cc_src, terrain_blank,
                          terrain_blank_xface, terrain_blank_yface, terrain_blank_zface,
                          SmnSmn, eddyDiffs,
                          Hfx1, Hfx2, Hfx3, Q1fx1, Q1fx2, Q1fx3, Q2fx3, Diss,
                          Tau[level][TauType::tau13].get(), Tau[level][TauType::tau23].get(),
                          fine_geom, solverChoice, m_SurfaceLayer, domain_bcs_type_d, domain_bcs_type,
                          z_phys_nd[level], z_phys_cc[level], ax[level], ay[level], az[level],
                          detJ_cc[level], new_detJ, stretched_dz_d[level], mapfac[level], get_eb(level),
                          physbnd_mask[IntVars::cons],
                          native_shoc_driver[level].get(),
                          fr_as_crse, fr_as_fine,
                          m_r2d, &base_state[level],
                          cloud_chamber_config.active ? &cloud_chamber_config : nullptr,
                          cloud_chamber_budget.get(), auxiliary_inert_tracer.get(),
                          sbm_state_manager.get(), sbm_transport.get(),
                          ib_wall_face33[level].get(), ib_wall_ktarget[level].get(), ib_wall_qfx[level].get(),
                          sbm_parent_stage_ptr);

        // One component list for the solve, stage ghosts and implicit reflux.
        Vector<int> implicit_post_comps;
        if (solverChoice.vert_implicit_fac[level][nrk] > zero) {
            if (solverChoice.do_implicit_ke_diffusion(level) && solverChoice.turbChoice[level].use_tke) {
                implicit_post_comps.push_back(RhoKE_comp);
            }
            if (solverChoice.do_implicit_moisture_diffusion(level) && solverChoice.moisture_type != MoistureType::None) {
                const int q_end = (solverChoice.moisture_type == MoistureType::SBM) ?
                    RhoQ1_comp + 1 : S_new[IntVars::cons].nComp();
                for (int n = RhoQ1_comp; n < q_end; ++n) {
                    if (solverChoice.diffChoice.implicit_q(n)) {
                        implicit_post_comps.push_back(n);
                    }
                }
            }
        }

        // The ghost cells of S_new still hold the previous stage (S_old at the first stage): only
        // its valid region has been advanced.  At a coarse/fine boundary fill them with the coarse
        // data at the time we are advancing to, since a column that ends there is closed with the
        // value on the other side (as for the scratch state in slow_rhs_fun_pre)
        if (level > 0 && !implicit_post_comps.empty()) {
            FillCoarseFineGhostsForImplicit(level, new_stage_time, S_new[IntVars::cons], implicit_post_comps,
                                            {nullptr, nullptr, nullptr});
        }

        // Implicit diffusion of moisture
        #include "ERF_ImplicitPost.H"

        // In the stage whose fluxes are refluxed, add the implicit part of the vertical diffusive
        // fluxes the solves above applied to the flux registers.  erf_slow_rhs_post has added the
        // advective fluxes and the explicit part of the diffusive ones.
        AddImplicitVerticalFluxesToRegisters(level, nrk, static_cast<Real>(slow_dt),
                                             S_new[IntVars::cons], implicit_post_comps,
                                             fr_as_crse, fr_as_fine);

        // Apply state redistribution for cons states

        // The slow variables evolved here, as in erf_slow_rhs_post: a passive scalar that
        // is not transported stays frozen, so it is not redistributed either.
        Vector<int> is_valid_slow_var; is_valid_slow_var.resize(RhoQ1_comp+1,0);
        if (solverChoice.turbChoice[level].use_tke) {is_valid_slow_var[    RhoKE_comp] = 1;}
        if (solverChoice.transport_scalar)          {is_valid_slow_var[RhoScalar_comp] = 1;}
        if (solverChoice.moisture_type != MoistureType::None) {
            is_valid_slow_var[RhoQ1_comp] = 1;
        }
        const bool any_slow_var = std::any_of(is_valid_slow_var.begin(), is_valid_slow_var.end(),
                                              [] (int v) { return v != 0; });

        if (solverChoice.terrain_type == TerrainType::EB && any_slow_var)
        {
            const int num_comp_total = S_rhs[IntVars::cons].nComp();
            const int num_grow       = S_rhs[IntVars::cons].nGrow();
            const int nvars          = S_data[IntVars::cons].nComp();
            const DiffChoice l_diff_choice = solverChoice.diffChoice;

            MultiFab dUdt_tmp(ba, dm, num_comp_total, num_grow, MFInfo(), EBFactory(level));
            dUdt_tmp.setVal(0, 0, num_comp_total, num_grow);

            int start_comp;
            int num_comp;

            for (int ivar(RhoKE_comp); ivar<= RhoQ1_comp; ++ivar)
            {
                if (is_valid_slow_var[ivar])
                {
                    start_comp = ivar;
                    num_comp   = 1;
                    if (ivar == RhoQ1_comp) {
                        num_comp = nvars - RhoQ1_comp;
                    } else if (ivar == RhoScalar_comp) {
                        num_comp = NSCALARS;
                    }
                    MultiFab::Copy(dUdt_tmp, S_rhs[IntVars::cons], start_comp, start_comp, num_comp, 0);
                }
            }
            // Redistribute only the slow-variable components, in as few contiguous ranges as
            // possible: RhoKE (with TKE), the scalars (if transported), and the moisture
            // variables up to nvars.  This is one range unless an untransported scalar lies
            // between RhoKE and the moisture variables.  The scalar is then skipped, not
            // redistributed as zero input: state redistribution of zero input is not zero
            // (it merges the state of small cells with their neighbors), and S_rhs of the
            // skipped components is left untouched.
            Vector<std::pair<int,int>> redist_ranges; // (first component, one past the last)
            for (int ivar(RhoKE_comp); ivar<= RhoQ1_comp; ++ivar)
            {
                if (is_valid_slow_var[ivar])
                {
                    const int ecomp = (ivar == RhoQ1_comp)     ? nvars
                                    : (ivar == RhoScalar_comp) ? ivar + NSCALARS
                                                               : ivar + 1;
                    if (!redist_ranges.empty() && redist_ranges.back().second == ivar) {
                        redist_ranges.back().second = ecomp;
                    } else {
                        redist_ranges.emplace_back(ivar, ecomp);
                    }
                }
            }

            const BCRec* bc_ptr_d = domain_bcs_type_d.data();

            for (auto const& [redist_scomp, redist_ecomp] : redist_ranges)
            {
                const int redist_ncomp = redist_ecomp - redist_scomp;
                AMREX_ALWAYS_ASSERT(redist_ncomp > 0 && redist_ecomp <= num_comp_total);

                // redistribute_term fills the interior and periodic ghost cells; setDomainBndry
                // touches only ghost cells outside the (periodically extended) domain, so the
                // two do not overlap and no FillBoundary is needed here.
                dUdt_tmp.setDomainBndry(bogus_large_value_d, redist_scomp, redist_ncomp, fine_geom);

                // Update S_rhs by Redistribution, for these components only.
                redistribute_term ( redist_ncomp, fine_geom, S_rhs[IntVars::cons], dUdt_tmp,
                                    S_old[IntVars::cons], EBFactory(level), bc_ptr_d, slow_dt,
                                    -1, redist_scomp);
            }

            // Update state using the updated S_rhs. (NOTE: redistribute_term returns RHS not state variables.)
            //
            // erf_slow_rhs_post has already advanced S_new with the RHS before redistribution, and
            // in the second stage of RK2 at an anelastic or pseudo-incompressible level that update
            // is the Heun average
            // old + (dt R1 + dt R2) / 2.  So add only the change redistribution makes to this
            // stage's RHS, with this stage's weight: setting S_new = S_old + dt R2 here would
            // drop R1 and make the scalars first order in time (#4876).
            const Real stage_wt = (solverChoice.compressibility_type[level] != CompressibilityType::FullyCompressible &&
                                   solverChoice.timestepping_type[level] == TimesteppingType::RK2 &&
                                   nrk == 1) ? myhalf : one;
            for ( MFIter mfi(S_new[IntVars::cons],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                Box tbx  = mfi.tilebox();
                const Array4<Real>& snew = S_new[IntVars::cons].array(mfi);
                const Array4<const Real>& srhs = S_rhs[IntVars::cons].const_array(mfi);
                const Array4<const Real>& srhs_unredist = dUdt_tmp.const_array(mfi);
                Array4<const Real> detJ_arr = EBFactory(level).getVolFrac().const_array(mfi);

                for (int ivar(RhoKE_comp); ivar<= RhoQ1_comp; ++ivar)
                {
                    if (is_valid_slow_var[ivar])
                    {
                        start_comp = ivar;
                        num_comp   = 1;
                        if (ivar == RhoQ1_comp) {
                            num_comp = nvars - RhoQ1_comp;
                        } else if (ivar == RhoScalar_comp) {
                            num_comp = NSCALARS;
                        }
                        Real wdt = stage_wt * static_cast<Real>(slow_dt);
                        ParallelFor(tbx, num_comp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn)
                        {
                            if (detJ_arr(i,j,k) > zero) {
                                const int n = start_comp + nn;
                                if (l_diff_choice.host_transports(n)) {
                                    snew(i,j,k,n) += wdt * (srhs(i,j,k,n) - srhs_unredist(i,j,k,n));
                                }
                            }
                        });
                    }
                }
            }
        } // EB

        // Limit KE and Q now that the explicit update, implicit diffusion and
        //    redistribution have all been applied
        #include "ERF_ScalarLimitPost.H"

        // Apply boundary conditions on all the state variables that have been updated
        // in both the fast and slow integrators
        apply_bcs(S_new, new_stage_time, S_new[IntVars::cons].nGrow(), S_new[IntVars::xmom].nGrow(),
                  fast_only=false, vel_and_mom_synced=false);

        if (solverChoice.moisture_tight_coupling) {
            // TODO: need iteration var for lagrangian microphysics
            // call signature in ERF::Advance() is
            //advance_microphysics(lev, S_new,    dt_lev,  iteration, time);
            advance_microphysics(level, S_new[0], slow_dt, 123456789, old_step_time);
        }
    }; // end slow_rhs_fun_post
