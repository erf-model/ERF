#include <AMReX_BC_TYPES.H>
#include <AMReX_TimeIntegrator.H>

#include <ERF.H>
#include <ERF_SurfaceLayer.H>
#include <ERF_MRI.H>
#include <ERF_EddyViscosity.H>
#include <ERF_EOS.H>
#include <ERF_TerrainMetrics.H>
#include <ERF_Diffusion.H>
#include <ERF_NativeScalarDiffusion.H>
#include <ERF_TileNoZ.H>
#include <cstdio>
#include <string>
#include <ERF_Utils.H>
#include <ERF_EBRedistribute.H>
#include <ERF_PlaneAverage.H>
#include <ERF_CanopyBiophysics.H>
#include <ERF_SBMOwnership.H>
#include "Microphysics/SBM/ERF_SBMTransport.H"

using namespace amrex;

/**
 * Function that advances the solution at one level for a single time step --
 * this sets up the multirate time integrator and calls the integrator's advance function
 *
 * @param[in] level level of refinement (coarsest level is 0)
 * @param[in] state_old old-time conserved variables
 * @param[in] state_new new-time conserved variables
 * @param[in] xvel_old old-time x-component of velocity
 * @param[in] yvel_old old-time y-component of velocity
 * @param[in] zvel_old old-time z-component of velocity
 * @param[in] xvel_new new-time x-component of velocity
 * @param[in] yvel_new new-time y-component of velocity
 * @param[in] zvel_new new-time z-component of velocity
 * @param[in] cc_src source term for conserved variables
 * @param[in] xmom_src source term for x-momenta
 * @param[in] ymom_src source term for y-momenta
 * @param[in] zmom_src source term for z-momenta
 * @param[in] fine_geom container for geometry information at current level
 * @param[in] dt_advance time step for this time advance
 * @param[in] old_time old time for this time advance
 */

void ERF::advance_dycore (int level,
                          Vector<MultiFab>& state_old,
                          Vector<MultiFab>& state_new,
                          MultiFab& xvel_old, MultiFab& yvel_old, MultiFab& zvel_old,
                          MultiFab& xvel_new, MultiFab& yvel_new, MultiFab& zvel_new,
                          MultiFab&   cc_src, MultiFab& xmom_src,
                          MultiFab& ymom_src, MultiFab& zmom_src,
                          MultiFab& buoyancy,
                          const Geometry fine_geom,
                          const double dt_advance, const double old_time)
{
    BL_PROFILE_VAR("erf_advance_dycore()",erf_advance_dycore);

    const Box& domain = fine_geom.Domain();

    // No walls at the bottom and top z-faces (see SolverChoice::dycore_periodic_z)
    const bool periodic_z = solverChoice.dycore_periodic_z(fine_geom.isPeriodic(2), level);

    if (cloud_chamber_budget) {
        cloud_chamber_budget->set_initial_state(state_old[IntVars::cons], fine_geom, 0, old_time);
    }

    DiffChoice dc    = solverChoice.diffChoice;
    TurbChoice tc    = solverChoice.turbChoice[level];

    MultiFab r_hse (base_state[level], make_alias, BaseState::r0_comp , 1);
    MultiFab p_hse (base_state[level], make_alias, BaseState::p0_comp , 1);

    // These pointers are used in the MRI utility functions
    MultiFab* r0  = &r_hse;
    MultiFab* p0  = &p_hse;

    // The custom forcing must have been built on this level's current grids (init_custom_forcing,
    //    called at start-up and whenever a regrid makes or remakes the level)
    auto built_on_this_level = [&] (const std::unique_ptr<MultiFab>& src, bool spatial) {
        const MultiFab& cons = state_old[IntVars::cons];
        if (!src || src->size() != cons.size() || !(src->DistributionMap() == cons.DistributionMap())) {
            return false;
        }
        if (spatial) { return src->boxArray() == cons.boxArray(); }
        // A source defined only in z spans the z range of each of the level's boxes
        for (int i = 0; i < cons.size(); ++i) {
            const Box& bs = src->boxArray()[i];
            const Box& bc = cons.boxArray()[i];
            if (bs.smallEnd(2) != bc.smallEnd(2) || bs.bigEnd(2) != bc.bigEnd(2)) { return false; }
        }
        return true;
    };
    if (solverChoice.custom_rhotheta_forcing) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(built_on_this_level(rhotheta_src[level], solverChoice.spatial_rhotheta_forcing),
                                         "custom rhotheta forcing is not built on this level's grids");
    }
    if (solverChoice.custom_moisture_forcing) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(built_on_this_level(rhoqt_src[level], solverChoice.spatial_moisture_forcing),
                                         "custom moisture forcing is not built on this level's grids");
    }
    if (solverChoice.custom_w_subsidence) {
        // amrex::Vector::size() is a Long, Gpu::DeviceVector::size() a std::size_t
        const Long domlen = domain.length(2) + 1;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(h_w_subsid[level].size() == domlen &&
                                         d_w_subsid[level].size() == static_cast<std::size_t>(domlen),
                                         "custom w subsidence profile is not built on this level");
    }

    MultiFab* rhotheta_src_ptr = solverChoice.custom_rhotheta_forcing ? rhotheta_src[level].get() : nullptr;
    MultiFab* rhoqt_src_ptr    = solverChoice.custom_moisture_forcing ? rhoqt_src[level].get()   : nullptr;
    Real* dptr_wbar_sub        = solverChoice.custom_w_subsidence     ? d_w_subsid[level].data()     : nullptr;

    // Turbulent Perturbation Pointer
    //Real* dptr_rhotheta_src = solverChoice.pert_type ? d_rhotheta_src[level].data() : nullptr;

    Vector<Real*> d_rayleigh_ptrs_at_lev;
    d_rayleigh_ptrs_at_lev.resize(Rayleigh::nvars);
    d_rayleigh_ptrs_at_lev[Rayleigh::ubar]     = solverChoice.dampingChoice.rayleigh_damp_U   ? d_rayleigh_ptrs[level][Rayleigh::ubar].data() : nullptr;
    d_rayleigh_ptrs_at_lev[Rayleigh::vbar]     = solverChoice.dampingChoice.rayleigh_damp_V   ? d_rayleigh_ptrs[level][Rayleigh::vbar].data() : nullptr;
    d_rayleigh_ptrs_at_lev[Rayleigh::wbar]     = solverChoice.dampingChoice.rayleigh_damp_W   ? d_rayleigh_ptrs[level][Rayleigh::wbar].data() : nullptr;
    d_rayleigh_ptrs_at_lev[Rayleigh::thetabar] = solverChoice.dampingChoice.rayleigh_damp_T   ? d_rayleigh_ptrs[level][Rayleigh::thetabar].data() : nullptr;

    bool use_rayleigh =
       (solverChoice.dampingChoice.rayleigh_damp_U ||solverChoice.dampingChoice.rayleigh_damp_V ||
        solverChoice.dampingChoice.rayleigh_damp_W ||solverChoice.dampingChoice.rayleigh_damp_T);
    Real* d_sinesq_at_lev      = (use_rayleigh)  ? d_sinesq_ptrs[level].data() : nullptr;
    Real* d_sinesq_stag_at_lev = (use_rayleigh)  ? d_sinesq_stag_ptrs[level].data() : nullptr;

    Vector<Real*> d_sponge_ptrs_at_lev;
    if (SpongeChoice::sponge_type == SpongeType::Input_Sponge)
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(d_sponge_ptrs[level].size() == Sponge::nvars_sponge,
                                         "input_sponge profiles were not set up at this level");
        d_sponge_ptrs_at_lev.resize(Sponge::nvars_sponge);
        d_sponge_ptrs_at_lev[Sponge::ubar_sponge]  =  d_sponge_ptrs[level][Sponge::ubar_sponge].data();
        d_sponge_ptrs_at_lev[Sponge::vbar_sponge]  =  d_sponge_ptrs[level][Sponge::vbar_sponge].data();
    }

    bool l_use_terrain_fitted_coords = (solverChoice.mesh_type != MeshType::ConstantDz);
    bool l_use_kturb   = tc.use_kturb;
    bool l_use_diff    = ( (dc.molec_diff_type != MolecDiffType::None) ||
                           l_use_kturb );

    const bool use_SurfLayer = (m_SurfaceLayer[Orientation(Direction::z, Orientation::low)] != nullptr);
    const MultiFab* z_0      = (use_SurfLayer) ? m_SurfaceLayer[Orientation(Direction::z, Orientation::low)]->get_z0(level) : nullptr;

    const bool use_nudging = solverChoice.nudging_from_input_sounding;
    const bool has_moisture = (solverChoice.moisture_type != MoistureType::None);
    const bool use_lsf = solverChoice.large_scale_forcing;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        solverChoice.moisture_type != MoistureType::SBM || (!use_lsf && !use_nudging),
        "SBM M3 does not support large-scale subsidence or sounding nudging");

    const BoxArray& ba            = state_old[IntVars::cons].boxArray();
    const BoxArray& ba_z          = zvel_old.boxArray();
    const DistributionMapping& dm = state_old[IntVars::cons].DistributionMap();

    int num_prim = state_old[IntVars::cons].nComp() - 1;

    MultiFab    S_prim  (ba  , dm, num_prim,          state_old[IntVars::cons].nGrowVect());
    MultiFab  pi_stage  (ba  , dm,        1,          1);
    MultiFab fast_coeffs(ba_z, dm,        6,          0);

    // Pressure of the stage state, for the acoustic sub-steps on a moving mesh (filled in make_pi_stage)
    const bool l_need_p_stage = (solverChoice.terrain_type == TerrainType::MovingFittedMesh &&
                                 solverChoice.timestepping_type[level] == TimesteppingType::RK3_ImplicitSubstep);
    MultiFab   p_stage;
    if (l_need_p_stage) {
        p_stage.define(ba, dm, 1, 1);
    }

    MultiFab* eddyDiffs = eddyDiffs_lev[level].get();
    MultiFab* SmnSmn    = SmnSmn_lev[level].get();

    // *****************************************************************************
    // Planar averages for subsidence terms, nudging, and immersed forcing
    // *****************************************************************************
    bool use_immersed_forcing = (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                  solverChoice.buildings_type == BuildingsType::ImmersedForcing);

    Table1D<Real> dptr_r_plane, dptr_t_plane, dptr_qv_plane;
    TableData<Real, 1> r_plane_tab, t_plane_tab,  qv_plane_tab;

    Table1D<Real> dptr_u_plane, dptr_v_plane;
    TableData<Real, 1> u_plane_tab, v_plane_tab;
    if (use_nudging || use_immersed_forcing)
    {
        // Rho
        IntVect ng_c(state_old[IntVars::cons].nGrowVect()); ng_c[2] = 1;
        int ncomp = (solverChoice.moisture_type == MoistureType::None) ? 2 : RhoQ2_comp;
        MultiFab cons(state_old[IntVars::cons], make_alias, 0, ncomp);

        // Immersed forcing requires z-direction (ave_plane=2) averages to match persistent table sizing
        if (use_immersed_forcing) {
            AMREX_ALWAYS_ASSERT(solverChoice.ave_plane == 2);
        }

        PlaneAverage cons_ave(&cons, fine_geom, solverChoice.ave_plane, ng_c);
        cons_ave.compute_averages(ZDir(), cons_ave.field());

        int ncell = cons_ave.ncell_line();

        Gpu::HostVector<    Real> r_plane_h(ncell);
        Gpu::DeviceVector<  Real> r_plane_d(ncell);
        Gpu::HostVector<    Real> t_plane_h(ncell);
        Gpu::DeviceVector<  Real> t_plane_d(ncell);

        cons_ave.line_average(Rho_comp, r_plane_h);
        cons_ave.line_average(RhoTheta_comp, t_plane_h);

        Gpu::copy(Gpu::hostToDevice, r_plane_h.begin(), r_plane_h.end(), r_plane_d.begin());
        Gpu::copy(Gpu::hostToDevice, t_plane_h.begin(), t_plane_h.end(), t_plane_d.begin());

        Real* dptr_r = r_plane_d.data();
        Real* dptr_t = t_plane_d.data();

        Box tdomain  = domain; tdomain.grow(2,ng_c[2]);
        int offset = ng_c[2];

        // For immersed forcing without nudging, write directly to persistent storage
        // to avoid redundant allocation and kernel launch
        if (use_immersed_forcing && !use_nudging) {
            dptr_r_plane = r_plane_avg[level].table();
            dptr_t_plane = t_plane_avg[level].table();
        } else {
            r_plane_tab.resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});
            t_plane_tab.resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});
            dptr_r_plane = r_plane_tab.table();
            dptr_t_plane = t_plane_tab.table();
        }

        ParallelFor(ncell, [=] AMREX_GPU_DEVICE (int k) noexcept
        {
            dptr_r_plane(k-offset) = dptr_r[k];
            dptr_t_plane(k-offset) = dptr_t[k];
        });

        // U, V, and Qv velocity (only needed for nudging, not for immersed forcing)
        if (use_nudging) {
            if (solverChoice.moisture_type != MoistureType::None)
            {
                Gpu::HostVector<  Real> qv_plane_h(ncell), qc_plane_h(ncell);
                Gpu::DeviceVector<Real> qv_plane_d(ncell), qc_plane_d(ncell);

                // Water vapor
                cons_ave.line_average(RhoQ1_comp, qv_plane_h);
                Gpu::copy(Gpu::hostToDevice, qv_plane_h.begin(), qv_plane_h.end(), qv_plane_d.begin());

                Real* dptr_qv = qv_plane_d.data();
                qv_plane_tab.resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});
                dptr_qv_plane = qv_plane_tab.table();
                ParallelFor(ncell, [=] AMREX_GPU_DEVICE (int k) noexcept
                {
                    dptr_qv_plane(k-offset) = dptr_qv[k];
                });

                // Wait for the kernel before the vectors are freed
                Gpu::streamSynchronize();
            }
            // U, V velocity averages are only needed for the momentum nudging diagnostics below
            // (either sounding-based, gated by nudging_u, or LSF-based, gated by use_lsf)
            if (solverChoice.nudging_u || use_lsf) {
                IntVect ng_u = xvel_old.nGrowVect(); ng_u[2] = 1;
                IntVect ng_v = yvel_old.nGrowVect(); ng_v[2] = 1;

                PlaneAverage u_ave(&(xvel_old), fine_geom, solverChoice.ave_plane, ng_u);
                PlaneAverage v_ave(&(yvel_old), fine_geom, solverChoice.ave_plane, ng_v);

                u_ave.compute_averages(ZDir(), u_ave.field());
                v_ave.compute_averages(ZDir(), v_ave.field());

                int u_ncell = u_ave.ncell_line();
                int v_ncell = v_ave.ncell_line();
                Gpu::HostVector<    Real> u_plane_h(u_ncell), v_plane_h(v_ncell);
                Gpu::DeviceVector<  Real> u_plane_d(u_ncell), v_plane_d(v_ncell);

                u_ave.line_average(0, u_plane_h);
                v_ave.line_average(0, v_plane_h);

                Gpu::copy(Gpu::hostToDevice, u_plane_h.begin(), u_plane_h.end(), u_plane_d.begin());
                Gpu::copy(Gpu::hostToDevice, v_plane_h.begin(), v_plane_h.end(), v_plane_d.begin());

                Real* dptr_u = u_plane_d.data();
                Real* dptr_v = v_plane_d.data();

                Box udomain = domain; udomain.grow(2,ng_u[2]);
                Box vdomain = domain; vdomain.grow(2,ng_v[2]);
                u_plane_tab.resize({udomain.smallEnd(2)}, {udomain.bigEnd(2)});
                v_plane_tab.resize({vdomain.smallEnd(2)}, {vdomain.bigEnd(2)});

                int u_offset = ng_u[2];
                dptr_u_plane = u_plane_tab.table();
                ParallelFor(u_ncell, [=] AMREX_GPU_DEVICE (int k) noexcept
                {
                    dptr_u_plane(k-u_offset) = dptr_u[k];
                });

                int v_offset = ng_v[2];
                dptr_v_plane = v_plane_tab.table();
                ParallelFor(v_ncell, [=] AMREX_GPU_DEVICE (int k) noexcept
                {
                    dptr_v_plane(k-v_offset) = dptr_v[k];
                });

                // Wait for the kernels before the vectors are freed
                Gpu::streamSynchronize();
            }
        }

        // Store planar averages in persistent ERF member variables for immersed forcing
        // (only needed when nudging is also enabled; otherwise we wrote directly above)
        if (use_immersed_forcing && use_nudging) {
            Table1D<Real> r_avg_persistent = r_plane_avg[level].table();
            Table1D<Real> t_avg_persistent = t_plane_avg[level].table();

            // Copy from local computation to persistent storage
            // Both use the same Table1D indexing with offset, so direct copy
            ParallelFor(ncell, [=] AMREX_GPU_DEVICE (int k) noexcept
            {
                r_avg_persistent(k-offset) = dptr_r_plane(k-offset);
                t_avg_persistent(k-offset) = dptr_t_plane(k-offset);
            });
        }

        // Wait for the kernel that reads r_plane_d and t_plane_d before they are freed
        Gpu::streamSynchronize();
    }

    if (use_lsf) {
        lsf_data[level]->setVal(0.0);

        // The forcing profiles interpolated to this level's cell centers, so that index k
        // below is this level's cell k
        const LargeScaleForcingData& lsf_lev = lsf_at_level(level);

        int itime_curr = 0;
        int itime_next = 0;
        amrex::Real coeff_curr = 1.0;
        amrex::Real coeff_next = 0.0;

        lsf_lev.get_forcing_time_coeffs(old_time, itime_curr, itime_next, coeff_curr, coeff_next);

        // ttend, qtend, wsub = lsf
        // ug0, vg0 = lsf - avg u,v

        const Real* theta_lsf_n   = lsf_lev.t_int_lsf_d[itime_curr].dataPtr();
        const Real* theta_lsf_np1 = lsf_lev.t_int_lsf_d[itime_next].dataPtr();
        const Real* qv_lsf_n   = lsf_lev.q_int_lsf_d[itime_curr].dataPtr();
        const Real* qv_lsf_np1 = lsf_lev.q_int_lsf_d[itime_next].dataPtr();
        const Real* w_lsf_n   = lsf_lev.w_int_lsf_d[itime_curr].dataPtr();
        const Real* w_lsf_np1 = lsf_lev.w_int_lsf_d[itime_next].dataPtr();

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        {
        for ( MFIter mfi(state_old[IntVars::cons],TileNoZ()); mfi.isValid(); ++mfi)
        {
            Box bx  = mfi.tilebox();
            const Array4<Real>& cell_data = state_old[IntVars::cons].array(mfi);
            const Array4<Real>& lsf_arr = lsf_data[level]->array(mfi);
            Real dzInv = fine_geom.InvCellSize(2);
            const int kmin = domain.smallEnd(2) + 1; // minimum k for vertical subsidence
            const int kmax = domain.bigEnd(2) - 1;   // maximum k for vertical subsidence
            const Array4<const Real>& z_cc_arr = (l_use_terrain_fitted_coords) ? z_phys_cc[level]->const_array(mfi) : Array4<Real>{};

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                amrex::Real ttend = coeff_curr*theta_lsf_n[k] + coeff_next*theta_lsf_np1[k];
                amrex::Real qtend = coeff_curr*qv_lsf_n[k] + coeff_next*qv_lsf_np1[k];
                amrex::Real wsub  = coeff_curr*w_lsf_n[k] + coeff_next*w_lsf_np1[k];

                lsf_arr(i, j, k, 0) = ttend;
                lsf_arr(i, j, k, 1) = qtend;
                lsf_arr(i, j, k, 2) = wsub;

                // horizontal tendencies
                lsf_arr(i, j, k, 3) = ttend;
                lsf_arr(i, j, k, 4) = qtend;

                if (k >= kmin && k <= kmax) {
                    int k1, k2;
                    amrex::Real rdz;
                    if (wsub >= 0.0)
                    {
                        k1 = k;
                        k2 = k-1;
                    } else {
                        k1 = k+1;
                        k2 = k;
                    }
                    rdz = (z_cc_arr) ? 1.0 / (z_cc_arr(i,j,k1) - z_cc_arr(i,j,k2)) : dzInv;
                    rdz *= wsub;

                    amrex::Real tvtend = -rdz * ( (cell_data(i, j, k1, RhoTheta_comp) / cell_data(i, j, k1, Rho_comp)) - (cell_data(i, j, k2, RhoTheta_comp) / cell_data(i, j, k2, Rho_comp)));
                    amrex::Real qvtend = zero, qctend = zero;
                    if (has_moisture) {
                        qvtend = -rdz * ( (cell_data(i, j, k1, RhoQ1_comp) / cell_data(i, j, k1, Rho_comp)) - (cell_data(i, j, k2, RhoQ1_comp) / cell_data(i, j, k2, Rho_comp)));
                        qctend = -rdz * ( (cell_data(i, j, k1, RhoQ2_comp) / cell_data(i, j, k1, Rho_comp)) - (cell_data(i, j, k2, RhoQ2_comp) / cell_data(i, j, k2, Rho_comp)));
                    }

                    lsf_arr(i, j, k, 0) += tvtend;
                    lsf_arr(i, j, k, 1) += qvtend;

                    lsf_arr(i, j, k, 5) = tvtend;
                    lsf_arr(i, j, k, 6) = qvtend;
                    lsf_arr(i, j, k, 7) = qctend;
                }
            });

            // subsidence
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // directly apply tendencies for theta and qv
                cell_data(i, j, k, RhoTheta_comp) += cell_data(i, j, k, Rho_comp) * lsf_arr(i, j, k, 0) * dt_advance;
                if (has_moisture) {
                    cell_data(i, j, k, RhoQ1_comp) = max(Real(0), cell_data(i, j, k, RhoQ1_comp) + cell_data(i, j, k, Rho_comp) * lsf_arr(i, j, k, 1) * Real(dt_advance));
                    cell_data(i, j, k, RhoQ2_comp) += cell_data(i, j, k, Rho_comp) * lsf_arr(i, j, k, 7) * dt_advance;
                }
            });
        }
        }
    }

    if (use_nudging) {
        nudge_data[level]->setVal(0.0);

        // The sounding sampled at this level's cell centers, so that index k below is this
        // level's cell k (the level-0 profile indexed by a fine k is the wrong height)
        const InputSoundingData& snd = sounding_at_level(level);

        int itime_n    = 0;
        int itime_np1  = 0;
        Real coeff_n   = Real(1.0);
        Real coeff_np1 = Real(0.0);
        Real tau_inv = Real(1.0) / snd.tau_nudging;

        int n_sounding_times = snd.input_sounding_time.size();

        for (int nt = 1; nt < n_sounding_times; nt++) {
            if (old_time > snd.input_sounding_time[nt]) itime_n = nt;
        }
        if (itime_n == n_sounding_times-1) {
            itime_np1 = itime_n;
        } else {
            itime_np1 = itime_n+1;
            coeff_np1 = (old_time                                           - snd.input_sounding_time[itime_n]) /
                        (snd.input_sounding_time[itime_np1] - snd.input_sounding_time[itime_n]);
            coeff_n   = Real(1.0) - coeff_np1;
        }

        const Real* theta_inp_sound_n   = snd.theta_inp_sound_d[itime_n].dataPtr() + 1;
        const Real* theta_inp_sound_np1 = snd.theta_inp_sound_d[itime_np1].dataPtr() + 1;
        const Real* qv_inp_sound_n   = snd.qv_inp_sound_d[itime_n].dataPtr() + 1;
        const Real* qv_inp_sound_np1 = snd.qv_inp_sound_d[itime_np1].dataPtr() + 1;

        const int n  = RhoTheta_comp;
        const int nq  = RhoQ1_comp;

        // lower and upper bounds to apply theta nudging
        const Real t_z1 = solverChoice.nudging_t_z1;
        const Real t_z2 = solverChoice.nudging_t_z2;

        // whether to nudge theta at all
        const bool nudge_theta   = solverChoice.nudging_t;

        // lower and upper bounds to apply qv nudging
        const Real q_z1 = solverChoice.nudging_q_z1;
        const Real q_z2 = solverChoice.nudging_q_z2;

        // whether to nudge qv at all
        const bool nudge_q = solverChoice.nudging_q;

        // lower and upper bounds to apply u,v nudging (sounding-based branch only; see below)
        const Real u_z1 = solverChoice.nudging_u_z1;
        const Real u_z2 = solverChoice.nudging_u_z2;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        {
        for ( MFIter mfi(state_old[IntVars::cons],TileNoZ()); mfi.isValid(); ++mfi)
        {
            Box bx = mfi.tilebox();
            const Array4<Real>& cell_data  = state_old[IntVars::cons].array(mfi);
            const Array4<const Real>& z_cc_arr = (l_use_terrain_fitted_coords) ? z_phys_cc[level]->const_array(mfi) : Array4<Real>{};
            const Array4<Real>& nudge_arr = nudge_data[level]->array(mfi);
            Real zlo = fine_geom.ProbLo(2);
            Real dz = fine_geom.CellSize(2);

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                Real z = (z_cc_arr) ? z_cc_arr(i,j,k) : zlo + (k+0.5)*dz;

                // nudge_data = tnudge, qnudge, unudge, vnudge

                // Nudging for theta
                if (nudge_theta && z >= t_z1 && z <= t_z2) {
                    Real nudge = (coeff_n*theta_inp_sound_n[k] + coeff_np1*theta_inp_sound_np1[k]) - (dptr_t_plane(k)/dptr_r_plane(k));
                    nudge_arr(i, j, k, 0) = nudge * tau_inv;
                    //if (i == 0 && j == 0)
                    //    amrex::Print() << "   nudge i = " << i << " j = " << j << " k = " << k << ": theta_n = " << theta_inp_sound_n[k] << " theta_np1 = " << theta_inp_sound_np1[k] << " t / r plane(k) = " << dptr_t_plane(k) / dptr_r_plane(k) << ": nudge = " << nudge << " nudge*tau = " << nudge*tau_inv << " gamaz = " << gamaz << std::endl;
                    cell_data(i, j, k, n) += nudge * dptr_r_plane(k) * tau_inv * dt_advance;
                }

                // Nudging for qv
                if (has_moisture && nudge_q && z >= q_z1 && z <= q_z2) {
                    Real nudge = (coeff_n*qv_inp_sound_n[k] + coeff_np1*qv_inp_sound_np1[k]) - (dptr_qv_plane(k)/dptr_r_plane(k));
                    nudge_arr(i, j, k, 1) = nudge * tau_inv;
                    //if (i == 0 && j == 0)
                    //    amrex::Print() << "   nudge i = " << i << " j = " << j << " k = " << k << " z = " << z << ": q_n = " << qv_inp_sound_n[k] << " qv_np1 = " << qv_inp_sound_np1[k] << " q / r plane(k) = " << dptr_qv_plane(k) / dptr_r_plane(k) << ": nudge = " << nudge << " nudge*tau = " << nudge*tau_inv << " dptr_qv_plane(k) = " << dptr_qv_plane(k) << " dptr_r_plane(k) = " << dptr_r_plane(k) << std::endl;
                    cell_data(i, j, k, nq) += nudge * dptr_r_plane(k) * tau_inv * dt_advance;
                }
            });

            // Nudging for u and v
            // NOTE: if LSF is enabled, then the U,V nudging here uses the LSF values, not U and V from the input sounding
            if (solverChoice.nudging_u || use_lsf) {
                Real uv_coeff_n = coeff_n;
                Real uv_coeff_np1 = coeff_np1;
                Real tau = tau_inv;
                const Real *u_nudge_n, *u_nudge_np1, *v_nudge_n, *v_nudge_np1;
                if (!use_lsf)
                {
                    u_nudge_n = snd.U_inp_sound_d[itime_n].dataPtr() + 1;
                    u_nudge_np1 = snd.U_inp_sound_d[itime_np1].dataPtr() + 1;
                    v_nudge_n  = snd.V_inp_sound_d[itime_n].dataPtr() + 1;
                    v_nudge_np1 = snd.V_inp_sound_d[itime_np1].dataPtr() + 1;
                } else {
                    int itime_curr = 0;
                    int itime_next = 0;
                    uv_coeff_n = 1.0;
                    uv_coeff_np1 = 0.0;
                    const LargeScaleForcingData& lsf_uv = lsf_at_level(level);
                    tau = 1.0 / lsf_uv.tau_lsf; // only applies to u,v LSF nudging

                    lsf_uv.get_forcing_time_coeffs(old_time, itime_curr, itime_next, uv_coeff_n, uv_coeff_np1);
                    u_nudge_n   = lsf_uv.u_int_lsf_d[itime_curr].dataPtr();
                    u_nudge_np1 = lsf_uv.u_int_lsf_d[itime_next].dataPtr();
                    v_nudge_n   = lsf_uv.v_int_lsf_d[itime_curr].dataPtr();
                    v_nudge_np1 = lsf_uv.v_int_lsf_d[itime_next].dataPtr();
                }

                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    // height bound below applies only to sounding-based wind nudging, not LSF
                    Real z = (z_cc_arr) ? z_cc_arr(i,j,k) : zlo + (k+0.5)*dz;
                    if (use_lsf || (z >= u_z1 && z <= u_z2)) {
                        Real unudge = -(dptr_u_plane(k) - (uv_coeff_n*u_nudge_n[k] + uv_coeff_np1*u_nudge_np1[k]));
                        unudge *= tau;

                        Real vnudge = -(dptr_v_plane(k) - (uv_coeff_n*v_nudge_n[k] + uv_coeff_np1*v_nudge_np1[k]));
                        vnudge *= tau;

                        nudge_arr(i, j, k, 2) = unudge;
                        nudge_arr(i, j, k, 3) = vnudge;
                    }
                });
            }
        }
        }
    }

    // **************************************************************************************
    // Compute strain for use in slow RHS and Smagorinsky model
    // **************************************************************************************
    {
    BL_PROFILE("erf_advance_strain");
    if (l_use_diff) {

        const BCRec* bc_ptr_h = domain_bcs_type.data();
        const GpuArray<Real, AMREX_SPACEDIM> dxInv = fine_geom.InvCellSizeArray();

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(state_new[IntVars::cons],TileNoZ()); mfi.isValid(); ++mfi)
        {
            Box bxcc  = mfi.growntilebox(IntVect(1,1,0));
            Box tbxxy = mfi.tilebox(IntVect(1,1,0),IntVect(1,1,0));
            Box tbxxz = mfi.tilebox(IntVect(1,0,1),IntVect(1,1,0));
            Box tbxyz = mfi.tilebox(IntVect(0,1,1),IntVect(1,1,0));

            if (periodic_z || bxcc.smallEnd(2) != domain.smallEnd(2)) {
                 bxcc.growLo(2,1);
                tbxxy.growLo(2,1);
                tbxxz.growLo(2,1);
                tbxyz.growLo(2,1);
            }

            if (periodic_z || bxcc.bigEnd(2) != domain.bigEnd(2)) {
                 bxcc.growHi(2,1);
                tbxxy.growHi(2,1);
                tbxxz.growHi(2,1);
                tbxyz.growHi(2,1);
            }

            const Array4<const Real> & u = xvel_old.array(mfi);
            const Array4<const Real> & v = yvel_old.array(mfi);
            const Array4<const Real> & w = zvel_old.array(mfi);

            Array4<Real> tau11 = Tau[level][TauType::tau11].get()->array(mfi);
            Array4<Real> tau22 = Tau[level][TauType::tau22].get()->array(mfi);
            Array4<Real> tau33 = Tau[level][TauType::tau33].get()->array(mfi);
            Array4<Real> tau12 = Tau[level][TauType::tau12].get()->array(mfi);
            Array4<Real> tau13 = Tau[level][TauType::tau13].get()->array(mfi);
            Array4<Real> tau23 = Tau[level][TauType::tau23].get()->array(mfi);

            Array4<Real> tau21  = (Tau[level][TauType::tau21]) ? Tau[level][TauType::tau21].get()->array(mfi) : Array4<Real>{};
            Array4<Real> tau31  = (Tau[level][TauType::tau31]) ? Tau[level][TauType::tau31].get()->array(mfi) : Array4<Real>{};
            Array4<Real> tau32  = (Tau[level][TauType::tau32]) ? Tau[level][TauType::tau32].get()->array(mfi) : Array4<Real>{};

            const Array4<const Real>& z_nd = z_phys_nd[level]->const_array(mfi);

            const Array4<const Real> mf_mx = mapfac[level][MapFacType::m_x]->const_array(mfi);
            const Array4<const Real> mf_ux = mapfac[level][MapFacType::u_x]->const_array(mfi);
            const Array4<const Real> mf_vx = mapfac[level][MapFacType::v_x]->const_array(mfi);
            const Array4<const Real> mf_my = mapfac[level][MapFacType::m_y]->const_array(mfi);
            const Array4<const Real> mf_uy = mapfac[level][MapFacType::u_y]->const_array(mfi);
            const Array4<const Real> mf_vy = mapfac[level][MapFacType::v_y]->const_array(mfi);

            // We update Tau_corr[level] in erf_make_tau_terms, not here
            Array4<Real> no_tau_corr_update_here{};

            if (solverChoice.mesh_type == MeshType::StretchedDz) {
                ComputeStrain_S(bxcc, tbxxy, tbxxz, tbxyz, domain,
                                u, v, w,
                                tau11, tau22, tau33,
                                tau12, tau21,
                                tau13, tau31,
                                tau23, tau32,
                                stretched_dz_d[level], dxInv,
                                mf_mx, mf_ux, mf_vx, mf_my, mf_uy, mf_vy, bc_ptr_h,
                                no_tau_corr_update_here, no_tau_corr_update_here);
            } else if (l_use_terrain_fitted_coords) {
                ComputeStrain_T(bxcc, tbxxy, tbxxz, tbxyz, domain,
                                u, v, w,
                                tau11, tau22, tau33,
                                tau12, tau21,
                                tau13, tau31,
                                tau23, tau32,
                                z_nd, detJ_cc[level]->const_array(mfi), dxInv,
                                mf_mx, mf_ux, mf_vx, mf_my, mf_uy, mf_vy, bc_ptr_h,
                                no_tau_corr_update_here, no_tau_corr_update_here);
            } else {
                if (solverChoice.terrain_type == TerrainType::EB) {
                    ComputeStrain_EB(mfi, bxcc, tbxxy, tbxxz, tbxyz, domain,
                                    u, v, w,
                                    tau11, tau22, tau33,
                                    tau12, tau13, tau23,
                                    dxInv,
                                    bc_ptr_h,
                                    get_eb(level),
                                    no_tau_corr_update_here, no_tau_corr_update_here);
                } else {
                    ComputeStrain_N(bxcc, tbxxy, tbxxz, tbxyz, domain,
                                    u, v, w,
                                    tau11, tau22, tau33,
                                    tau12, tau13, tau23,
                                    dxInv,
                                    mf_mx, mf_ux, mf_vx, mf_my, mf_uy, mf_vy, bc_ptr_h,
                                    no_tau_corr_update_here, no_tau_corr_update_here);
                }
            }
        } // mfi
    } // l_use_diff
    } // profile

#include "ERF_TI_utils.H"

    // Additional SFS quantities, calculated once per timestep
    MultiFab* Hfx1  = SFS_hfx1_lev[level].get();
    MultiFab* Hfx2  = SFS_hfx2_lev[level].get();
    MultiFab* Hfx3  = SFS_hfx3_lev[level].get();
    MultiFab* Q1fx1 = SFS_q1fx1_lev[level].get();
    MultiFab* Q1fx2 = SFS_q1fx2_lev[level].get();
    MultiFab* Q1fx3 = SFS_q1fx3_lev[level].get();
    MultiFab* Q2fx3 = SFS_q2fx3_lev[level].get();
    MultiFab* Diss  = SFS_diss_lev[level].get();
    MultiFab* mf_surface_fluxes = &mfvec_surface_fluxes[level];

    MultiFab* Hfx3_EB = nullptr;
    if (solverChoice.terrain_type == TerrainType::EB) {
        Hfx3_EB = hfx3_EB[level].get();
    }

    // *************************************************************************
    // Calculate cell-centered eddy viscosity & diffusivities
    //
    // Notes -- we fill all the data in ghost cells before calling this so
    //    that we can fill the eddy viscosity in the ghost regions and
    //    not have to call a boundary filler on this data itself
    //
    // LES - updates both horizontal and vertical eddy viscosity components
    // PBL - only updates vertical eddy viscosity components so horizontal
    //       components come from the LES model or are left as zero.
    // *************************************************************************
    if (l_use_kturb)
    {
        // NOTE: state_new transfers to state_old for PBL (due to ptr swap in advance)
        bool l_use_moisture = ( solverChoice.moisture_type != MoistureType::None );
        const BCRec* bc_ptr_h = domain_bcs_type.data();

        // Prepare fire heat flux for PBL if needed; the flux lives on the atmospheric
        // columns of the fire grid's level only
        const MultiFab* Q_fire_for_pbl = nullptr;
#ifdef ERF_USE_FIRE
        if (m_fire_coupler && m_fire_coupler->injects_on(level) &&
            m_fire_coupler->params().injects_flux() &&
            tc.mrf_fire_thermal_excess) {
            Q_fire_for_pbl = m_fire_coupler->get_Q_atm_prev(level);
        }
#endif

        ComputeTurbulentViscosity(dt_advance, xvel_old, yvel_old,Tau[level],
                                  state_old[IntVars::cons],
                                  *walldist[level].get(),
                                  *eddyDiffs, *Hfx1, *Hfx2, *Hfx3, *Diss, // to be updated
                                  fine_geom, mapfac[level],
                                  z_phys_nd[level], z_sfc_nd[level], z_phys_cc[level], solverChoice,
                                  m_SurfaceLayer[Orientation(Direction::z, Orientation::low)], z_0, l_use_terrain_fitted_coords,
                                  l_use_moisture, level,
                                  bc_ptr_h,
                                  get_eb(level),
                                  false, // vert_only
                                  qheating_rates[level].get(),
                                  (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                   solverChoice.buildings_type == BuildingsType::ImmersedForcing) ?
                                      terrain_blanking[level].get() : nullptr,
                                  (solverChoice.do_forest_drag) ?
                                      m_forest_drag[level]->get_drag_field() : nullptr,
                                  Q_fire_for_pbl,
                                  mynnedmf_state[level].get());

        // Zero turbulent mixing in fully immersed cells
        MultiFab* terrain_blank = (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                                   solverChoice.buildings_type == BuildingsType::ImmersedForcing) ?
            terrain_blanking[level].get() : nullptr;

        if (terrain_blank) {
            for (MFIter mfi(*eddyDiffs); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.growntilebox(eddyDiffs->nGrowVect());
                auto const& t_blank_arr = terrain_blank->const_array(mfi);
                auto const& eddy_arr = eddyDiffs->array(mfi);

                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    // Zero eddy diffusivities in fully immersed cells (sanitizes NaN/Inf)
                    if (t_blank_arr(i,j,k) == one) {
                        for (int n = 0; n < EddyDiff::NumDiffs; ++n) {
                            eddy_arr(i,j,k,n) = zero;
                        }
                    }
                });
            }
        }
    }

    // ***********************************************************************************************
    // Update user-defined source terms -- these are defined once per time step (not per RK stage)
    // ***********************************************************************************************
    if (solverChoice.custom_rhotheta_forcing) {
        prob->update_rhotheta_sources(old_time,
                                      rhotheta_src_ptr,
                                      fine_geom, z_phys_cc[level], zlevels_stag[level]);
    }

    if (solverChoice.custom_moisture_forcing) {
        prob->update_rhoqt_sources(old_time,
                                   rhoqt_src_ptr,
                                   fine_geom, z_phys_cc[level], zlevels_stag[level]);
    }

    if (solverChoice.custom_geostrophic_profile) {
        prob->update_geostrophic_profile(old_time,
                                   h_u_geos[level], d_u_geos[level],
                                   h_v_geos[level], d_v_geos[level],
                                   fine_geom, z_phys_cc[level], zlevels_stag[level]);
    }

    if (solverChoice.custom_w_subsidence) {
        prob->update_w_subsidence(old_time,
                                  h_w_subsid[level], d_w_subsid[level],base_state[level],
                                  fine_geom, z_phys_nd[level], zlevels_stag[level]);
    }

    // ***********************************************************************************************
    // Convert old velocity available on faces to old momentum on faces to be used in time integration
    // ***********************************************************************************************
    MultiFab density(state_old[IntVars::cons], make_alias, Rho_comp, 1);

    //
    // This is an optimization since we won't need more than one ghost
    // cell of momentum in the integrator if not using numerical diffusion
    // or EB (the EB momentum fluxes and Omega read two cells outside the valid region)
    //
    const bool all_mom_ghosts = solverChoice.use_num_diff ||
                                (solverChoice.terrain_type == TerrainType::EB);
    IntVect ngu = (!all_mom_ghosts) ? IntVect(1,1,1) : xvel_old.nGrowVect();
    IntVect ngv = (!all_mom_ghosts) ? IntVect(1,1,1) : yvel_old.nGrowVect();
    IntVect ngw = (!all_mom_ghosts) ? IntVect(1,1,periodic_z ? 1 : 0) : zvel_old.nGrowVect();

    const MultiFab* c_vfrac = nullptr;
    if (solverChoice.terrain_type == TerrainType::EB) {
        c_vfrac = &((get_eb(level).get_const_factory())->getVolFrac());
    }

    VelocityToMomentum(xvel_old, ngu, yvel_old, ngv, zvel_old, ngw, density,
                       state_old[IntVars::xmom],
                       state_old[IntVars::ymom],
                       state_old[IntVars::zmom],
                       domain, domain_bcs_type, c_vfrac, cf_fine_side(level, density));

    MultiFab::Copy(xvel_new,xvel_old,0,0,1,xvel_old.nGrowVect());
    MultiFab::Copy(yvel_new,yvel_old,0,0,1,yvel_old.nGrowVect());
    MultiFab::Copy(zvel_new,zvel_old,0,0,1,zvel_old.nGrowVect());

    bool fast_only = false;
    bool vel_and_mom_synced = true;

    apply_bcs(state_old, old_time,
              state_old[IntVars::cons].nGrow(), state_old[IntVars::xmom].nGrow(),
              fast_only, vel_and_mom_synced);

    cons_to_prim(state_old[IntVars::cons], S_prim, state_old[IntVars::cons].nGrow());

    make_pi_stage(state_old[IntVars::cons]);

    // ***********************************************************************************************
    // Define a new MultiFab that holds q_total and fill it by summing the moisture components --
    //      to be used in buoyancy calculation and as part of the inertial weighting in the
    // ***********************************************************************************************

    const bool l_eb_terrain = (solverChoice.terrain_type == TerrainType::EB);
    MultiFab qt(grids[level], dmap[level], 1, (l_eb_terrain) ? 2 : 1);
    qt.setVal(0);

    // With EB, masks of the physical-boundary ghost cells for the flux interpolation in
    // erf_slow_rhs_pre and erf_slow_rhs_post.  They depend only on the grids and the domain,
    // so they are built once here for every RK stage.
    Vector<iMultiFab> physbnd_mask(IntVars::NumTypes);
    if (l_eb_terrain) {
        for (int i = 0; i < IntVars::NumTypes; ++i) {
            physbnd_mask[i].define(state_old[i].boxArray(), state_old[i].DistributionMap(), 1, 1);
            physbnd_mask[i].BuildMask(fine_geom.Domain(), fine_geom.periodicity(), 1, 1, 0, 1);
        }
    }

    // The time of the stage state, which slow_rhs_fun_pre sets for the acoustic substeps of the
    // stage (ERF_CFFineMomentum.cpp)
    double cf_stage_time = old_time;

#include "ERF_TI_no_substep_fun.H"
#include "ERF_TI_substep_fun.H"
#include "ERF_TI_slow_rhs_pre.H"
#include "ERF_TI_slow_rhs_post.H"

    // ***************************************************************************************
    // Setup the integrator and integrate for a single timestep
    // **************************************************************************************
    MRISplitIntegrator<Vector<MultiFab> >& mri_integrator = *mri_integrator_mem[level];

    // Define rhs and 'post update' utility function that is called after calculating
    // any state data (e.g. at RK stages or at the end of a timestep)
    mri_integrator.set_slow_rhs_pre(slow_rhs_fun_pre);
    mri_integrator.set_slow_rhs_post(slow_rhs_fun_post);

    mri_integrator.set_acoustic_substepping(acoustic_substepping_fun);
    mri_integrator.set_slow_fast_timestep_ratio(fixed_mri_dt_ratio > 0 ? fixed_mri_dt_ratio : dt_mri_ratio[level]);
    mri_integrator.set_no_substep(no_substep_fun);

    mri_integrator.advance(state_old, state_new, old_time, dt_advance);

    if (verbose) Print() << "Done with advance_dycore at level " << level << std::endl;
}
