/**
 *  Wrapper for advancing the solution with the slow RHS in the absence of acoustic substepping
 */
    auto no_substep_fun = [&,bogus_large_value_d=bogus_large_value](Vector<MultiFab>& S_sum,
                              Vector<MultiFab>& S_old,
                              Vector<MultiFab>& F_slow,
                              const double time_for_fp, const double slow_dt_d,
                              const int nrk)
    {
        BL_PROFILE("no_substep_fun");
        int n_data = IntVars::NumTypes;

        amrex::Real slow_dt = static_cast<Real>(slow_dt_d);

        const auto& dxInv = fine_geom.InvCellSizeArray();

        const amrex::GpuArray<int, IntVars::NumTypes> scomp_fast = {0,0,0,0};
        const amrex::GpuArray<int, IntVars::NumTypes> ncomp_fast = {2,1,1,1};

        if (verbose) amrex::Print() << " No-substepping time integration at level " << level
                                    << std::setprecision(timeprecision)
                                    << " to " << time_for_fp
                                    << " with dt = " << slow_dt << std::endl;

        // Update S_sum = S_stage only for the fast variables
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        {
            //
            // NOTE: we must not tile if the terrain is moving because the update of zmom at
            //       k = 0 below calls WFromOmega, which reads the x- and y-momenta at
            //       (i+1,j) and (i,j+1).  Those faces are written on nodaltilebox(0) and
            //       nodaltilebox(1), which exclude a tile's upper faces, so with tiling
            //       they would still hold the values from the previous stage -- and, under
            //       OpenMP, would be written by another thread at the same time.
            //       (The substepping version in ERF_Substep_MT.cpp leaves tiling off for
            //        this same reason.)
            //
            const bool do_tiling = (solverChoice.terrain_type == TerrainType::MovingFittedMesh)
                                 ? false : TilingIfNotGPU();

            for ( MFIter mfi(S_sum[IntVars::cons],do_tiling); mfi.isValid(); ++mfi)
            {
                const Box bx = mfi.tilebox();
                Box tbx = mfi.nodaltilebox(0);
                Box tby = mfi.nodaltilebox(1);
                Box tbz = mfi.nodaltilebox(2);

                Vector<Array4<Real> >  ssum_h(n_data);
                Vector<Array4<Real> >  sold_h(n_data);
                Vector<Array4<Real> > fslow_h(n_data);

                for (int i = 0; i < n_data; ++i) {
                     ssum_h[i]  = S_sum[i].array(mfi);
                     sold_h[i]  = S_old[i].array(mfi);
                    fslow_h[i] = F_slow[i].array(mfi);
                }

                Gpu::AsyncVector<Array4<Real> >  sold_d(n_data);
                Gpu::AsyncVector<Array4<Real> >  ssum_d(n_data);
                Gpu::AsyncVector<Array4<Real> > fslow_d(n_data);

                Gpu::copy(Gpu::hostToDevice,  sold_h.begin(),  sold_h.end(),  sold_d.begin());
                Gpu::copy(Gpu::hostToDevice,  ssum_h.begin(),  ssum_h.end(),  ssum_d.begin());
                Gpu::copy(Gpu::hostToDevice, fslow_h.begin(), fslow_h.end(), fslow_d.begin());

                Array4<Real>*  sold =  sold_d.dataPtr();
                Array4<Real>*  ssum =  ssum_d.dataPtr();
                Array4<Real>* fslow = fslow_d.dataPtr();

                // Moving terrain
                if ( solverChoice.terrain_type == TerrainType::MovingFittedMesh )
                {
                    const Array4<const Real>& dJ_old =     detJ_cc[level]->const_array(mfi);
                    const Array4<const Real>& dJ_new = detJ_cc_new[level]->const_array(mfi);
                    const Array4<const Real>& dJ_stg = detJ_cc_src[level]->const_array(mfi);

                    const Array4<const Real>& z_nd_old =     z_phys_nd[level]->const_array(mfi);
                    const Array4<const Real>& z_nd_new = z_phys_nd_new[level]->const_array(mfi);

                    const Array4<const Real>& mf_u = mapfac[level][MapFacType::u_x]->const_array(mfi);
                    const Array4<const Real>& mf_v = mapfac[level][MapFacType::v_y]->const_array(mfi);

                    const Array4<Real      >& z_t_arr  =  z_t_rk[level]->array(mfi);

                    // We have already scaled the slow source term to have the extra factor of dJ
                    ParallelFor(bx, ncomp_fast[IntVars::cons],
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn) {
                        const int n = scomp_fast[IntVars::cons] + nn;
                        ssum[IntVars::cons](i,j,k,n)  = dJ_old(i,j,k) *  sold[IntVars::cons](i,j,k,n)
                                                      + slow_dt * dJ_stg(i,j,k) * fslow[IntVars::cons](i,j,k,n);
                        ssum[IntVars::cons](i,j,k,n) /= dJ_new(i,j,k);
                    });

                    // We have already scaled the slow source term to have the extra factor of dJ
                    ParallelFor(tbx, tby,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        Real h_zeta_old = Compute_h_zeta_AtIface(i, j, k, dxInv, z_nd_old);
                        Real h_zeta_new = Compute_h_zeta_AtIface(i, j, k, dxInv, z_nd_new);
                        ssum[IntVars::xmom](i,j,k) = ( h_zeta_old *  sold[IntVars::xmom](i,j,k)
                                                     + slow_dt * fslow[IntVars::xmom](i,j,k) ) / h_zeta_new;
                    },
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        Real h_zeta_old = Compute_h_zeta_AtJface(i, j, k, dxInv, z_nd_old);
                        Real h_zeta_new = Compute_h_zeta_AtJface(i, j, k, dxInv, z_nd_new);
                        ssum[IntVars::ymom](i,j,k) = ( h_zeta_old *  sold[IntVars::ymom](i,j,k)
                                                     + slow_dt * fslow[IntVars::ymom](i,j,k) ) / h_zeta_new;
                    });
                    ParallelFor(tbz,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        if (k == 0) {
                            // Here we take advantage of the fact that moving terrain has a slip wall
                            // so we can just use the new value at (i,j,0).
                            Real rho_on_face =  ssum[IntVars::cons](i,j,k,Rho_comp);
                            ssum[IntVars::zmom](i,j,k) = WFromOmega(i,j,k,rho_on_face*z_t_arr(i,j,k),
                                                                    ssum[IntVars::xmom], ssum[IntVars::ymom],
                                                                    mf_u, mf_v, z_nd_new,dxInv);
                        } else {
                            Real dJ_old_kface = myhalf * (dJ_old(i,j,k) + dJ_old(i,j,k-1));
                            Real dJ_new_kface = myhalf * (dJ_new(i,j,k) + dJ_new(i,j,k-1));
                            ssum[IntVars::zmom](i,j,k) = ( dJ_old_kface *  sold[IntVars::zmom](i,j,k)
                                                         + slow_dt * fslow[IntVars::zmom](i,j,k) ) / dJ_new_kface;
                        }
                    });

                } else if (solverChoice.terrain_type != TerrainType::EB) { // Fixed or no terrain
                    const Array4<const Real>& dJ_old = detJ_cc[level]->const_array(mfi);
                    ParallelFor(bx, ncomp_fast[IntVars::cons],
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn) {
                        const int n = scomp_fast[IntVars::cons] + nn;
                        if (dJ_old(i,j,k) > zero) {
                            ssum[IntVars::cons](i,j,k,n) = sold[IntVars::cons](i,j,k,n) + slow_dt *
                               ( fslow[IntVars::cons](i,j,k,n) );
                        } else {
                            ssum[IntVars::cons](i,j,k,n) = sold[IntVars::cons](i,j,k,n);
                        }
                    });

                    ParallelFor(tbx, tby, tbz,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        ssum[IntVars::xmom](i,j,k) = sold[IntVars::xmom](i,j,k)
                                                   + slow_dt * fslow[IntVars::xmom](i,j,k);
                    },
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        ssum[IntVars::ymom](i,j,k) = sold[IntVars::ymom](i,j,k)
                                                   + slow_dt * fslow[IntVars::ymom](i,j,k);
                    },
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        ssum[IntVars::zmom](i,j,k) = sold[IntVars::zmom](i,j,k)
                                                   + slow_dt * fslow[IntVars::zmom](i,j,k);
                    });
                } // not moving terrain (with EB, S_sum is set after the redistribution below)
            } // mfi
        } // omp

        // Redistribution performs MPI communication and manages its own OpenMP regions.
        if (solverChoice.terrain_type == TerrainType::EB)
        {
            BL_PROFILE("no_substep_fun_redistribute");
            // Redistribute cons states (cell-centered)

            Vector<MultiFab> dUdt(IntVars::NumTypes);
            dUdt[IntVars::cons].define(ba, dm, F_slow[IntVars::cons].nComp(), F_slow[IntVars::cons].nGrow(), MFInfo(), EBFactory(level));
            for (int i = 1; i <= AMREX_SPACEDIM; ++i) {
                dUdt[i].define(F_slow[i].boxArray(), F_slow[i].DistributionMap(), F_slow[i].nComp(), F_slow[i].nGrow(), MFInfo());
            }
            for (int i = 0; i <= AMREX_SPACEDIM; ++i) {
                // Copy F_slow to dUdt, INCLUDING GHOST CELLS
                // Ghost cells are required by redistribute_term which operates on grown boxes
                MultiFab::Copy(dUdt[i], F_slow[i], 0, 0, F_slow[i].nComp(), F_slow[i].nGrow());
                // redistribute_term fills the interior and periodic ghost cells
                dUdt[i].setDomainBndry(bogus_large_value_d, 0, ncomp_fast[i], fine_geom);
            }

            BCRec const* bc_ptr_d = domain_bcs_type_d.data();
            IntVect ngv_pert = S_old[IntVars::cons].nGrowVect();

            MultiFab S_pert_cons(ba, dm, S_old[IntVars::cons].nComp(), ngv_pert, MFInfo(), EBFactory(level));
            MultiFab rt0(ba, dm, 1, ngv_pert, MFInfo(), EBFactory(level));

            // Copy S_old into S_pert
            MultiFab::Copy(S_pert_cons, S_old[IntVars::cons],0,0,S_pert_cons.nComp(), ngv_pert);

            // Copy theta0 into rt0
            MultiFab::Copy(rt0,base_state[level],BaseState::th0_comp,0,1,ngv_pert);

            // Multiply theta0 by rho0 in rt0
            MultiFab::Multiply(rt0,base_state[level],BaseState::r0_comp,0,1,ngv_pert);

            MultiFab::Subtract(S_pert_cons, base_state[level], BaseState::r0_comp,0,1,ngv_pert);
            MultiFab::Subtract(S_pert_cons, rt0              ,                  0,1,1,ngv_pert);

            // Update F_slow for perturbational fast quantities (rho - rho0) and (rho_theta - rho_theta_0)
            redistribute_term(ncomp_fast[IntVars::cons], fine_geom, F_slow[IntVars::cons], dUdt[IntVars::cons],
                              S_pert_cons, EBFactory(level), bc_ptr_d, slow_dt);

            // Update F_slow for momenta
            redistribute_term(ncomp_fast[IntVars::xmom], fine_geom, F_slow[IntVars::xmom], dUdt[IntVars::xmom],
                              S_old[IntVars::xmom], *(get_eb(level).get_u_const_factory()), bc_ptr_d, slow_dt, IntVars::xmom);
            redistribute_term(ncomp_fast[IntVars::ymom], fine_geom, F_slow[IntVars::ymom], dUdt[IntVars::ymom],
                              S_old[IntVars::ymom], *(get_eb(level).get_v_const_factory()), bc_ptr_d, slow_dt, IntVars::ymom);
            redistribute_term(ncomp_fast[IntVars::zmom], fine_geom, F_slow[IntVars::zmom], dUdt[IntVars::zmom],
                              S_old[IntVars::zmom], *(get_eb(level).get_w_const_factory()), bc_ptr_d, slow_dt, IntVars::zmom);


            // Update state using the updated F_slow; covered cells and faces keep S_old
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(S_sum[IntVars::cons],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box bx = mfi.tilebox();
                Box tbx = mfi.nodaltilebox(0);
                Box tby = mfi.nodaltilebox(1);
                Box tbz = mfi.nodaltilebox(2);

                const Array4<Real      >& ssum_c  =  S_sum[IntVars::cons].array(mfi);
                const Array4<Real      >& ssum_u  =  S_sum[IntVars::xmom].array(mfi);
                const Array4<Real      >& ssum_v  =  S_sum[IntVars::ymom].array(mfi);
                const Array4<Real      >& ssum_w  =  S_sum[IntVars::zmom].array(mfi);
                const Array4<const Real>& sold_c  =  S_old[IntVars::cons].const_array(mfi);
                const Array4<const Real>& sold_u  =  S_old[IntVars::xmom].const_array(mfi);
                const Array4<const Real>& sold_v  =  S_old[IntVars::ymom].const_array(mfi);
                const Array4<const Real>& sold_w  =  S_old[IntVars::zmom].const_array(mfi);
                const Array4<const Real>& fslow_c = F_slow[IntVars::cons].const_array(mfi);
                const Array4<const Real>& fslow_u = F_slow[IntVars::xmom].const_array(mfi);
                const Array4<const Real>& fslow_v = F_slow[IntVars::ymom].const_array(mfi);
                const Array4<const Real>& fslow_w = F_slow[IntVars::zmom].const_array(mfi);

                const Array4<const Real>& vfrac_c = (get_eb(level).get_const_factory())->getVolFrac().const_array(mfi);
                const Array4<const Real>& vfrac_u = (get_eb(level).get_u_const_factory())->getVolFrac().const_array(mfi);
                const Array4<const Real>& vfrac_v = (get_eb(level).get_v_const_factory())->getVolFrac().const_array(mfi);
                const Array4<const Real>& vfrac_w = (get_eb(level).get_w_const_factory())->getVolFrac().const_array(mfi);

                ParallelFor(bx, ncomp_fast[IntVars::cons], [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn)
                {
                    const int n = scomp_fast[IntVars::cons] + nn;
                    ssum_c(i,j,k,n) = (vfrac_c(i,j,k) > zero) ? sold_c(i,j,k,n) + slow_dt * fslow_c(i,j,k,n)
                                                              : sold_c(i,j,k,n);
                });

                ParallelFor(tbx, tby, tbz,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    ssum_u(i,j,k) = (vfrac_u(i,j,k) > zero) ? sold_u(i,j,k) + slow_dt * fslow_u(i,j,k)
                                                            : sold_u(i,j,k);
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    ssum_v(i,j,k) = (vfrac_v(i,j,k) > zero) ? sold_v(i,j,k) + slow_dt * fslow_v(i,j,k)
                                                            : sold_v(i,j,k);
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    ssum_w(i,j,k) = (vfrac_w(i,j,k) > zero) ? sold_w(i,j,k) + slow_dt * fslow_w(i,j,k)
                                                            : sold_w(i,j,k);
                });
            } // MFIter
        } // EB

        // Implicit Rayleigh damping of w (erf.rayleigh_damping_type = SlowImplicit).  The slow
        // source leaves it out (make_mom_sources), and with (rho w)* the update above
        //     (rho w)^new = ( (rho w)* + dt c s^2 rho wbar ) / ( 1 + dt c s^2 ),
        // which is stable for any dt; the explicit term is not once c s^2 dt reaches 2 (RK2).
        // The ground and the top keep the values the boundary conditions set.
        if (solverChoice.rayleigh_slow_implicit_w(level))
        {
            const Real dampcoef = solverChoice.dampingChoice.rayleigh_dampcoef;
            const Real* sinesq_stag = d_sinesq_stag_at_lev;
            const Real* wbar        = d_rayleigh_ptrs_at_lev[Rayleigh::wbar];
            const int klo = fine_geom.Domain().smallEnd(2);
            const int khi = fine_geom.Domain().bigEnd(2);
            const bool is_eb = (solverChoice.terrain_type == TerrainType::EB);
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(S_sum[IntVars::zmom],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box tbz = mfi.tilebox();
                const Array4<Real      >& rho_w = S_sum[IntVars::zmom].array(mfi);
                const Array4<const Real>& cons  = S_old[IntVars::cons].const_array(mfi);
                const Array4<const Real>  vfrac = is_eb ?
                    (get_eb(level).get_w_const_factory())->getVolFrac().const_array(mfi) : Array4<const Real>{};
                ParallelFor(tbz, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    if (k <= klo || k > khi) { return; }
                    if (is_eb && vfrac(i,j,k) <= zero) { return; }
                    const Real a = slow_dt * dampcoef * sinesq_stag[k];
                    const Real rho_on_w_face = myhalf * (cons(i,j,k,Rho_comp) + cons(i,j,k-1,Rho_comp));
                    rho_w(i,j,k) = (rho_w(i,j,k) + a * rho_on_w_face * wbar[k]) / (one + a);
                });
            }
        }

        // A coarse level records, in the stage its step ends with, the cells just outside the x-
        // and y- coarse/fine faces of the level above at the start and the end of the step: that
        // level advances those faces itself, with the pressure in them (ERF_CFFineMomentum.cpp)
        if (StageFluxWeight(solverChoice, level, nrk) > Real(0) && cf_fine_momentum_active(level+1)) {
            cf_fine_momentum_record(level, 0, 1, static_cast<Real>(time_for_fp - slow_dt_d),
                                    static_cast<Real>(time_for_fp),
                                    S_old[IntVars::cons], S_sum[IntVars::cons]);
        }

        // Even if we update all the conserved variables we don't need
        // to fillpatch the slow ones every acoustic substep
        apply_bcs(S_sum, time_for_fp, S_sum[IntVars::cons].nGrow(), S_sum[IntVars::xmom].nGrow(),
                  fast_only=true, vel_and_mom_synced=false);

        if (solverChoice.compressibility_type[level] != CompressibilityType::FullyCompressible) {
            bool have_tb = (thin_xforce[level] || thin_yforce[level] || thin_zforce[level]);
            if (have_tb) {
                project_velocity_tb(level, slow_dt, S_sum);
            } else {
                project_momenta(level, time_for_fp, slow_dt, S_sum, true);
            }
        }
    };
