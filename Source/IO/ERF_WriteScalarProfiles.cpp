/**
 * \file ERF_WriteScalarProfiles.cpp
 */
#include <iomanip>
#include <limits>
#include "ERF_Constants.H"

#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_SampleData.H"
#include "ERF_Derive.H"
#include "ERF_MoistUtils.H"
#include "ERF_MicrophysicsConstants.H"

using namespace amrex;

/**
 * Computes the integrated quantities on the grid such as the
 * total scalar and total mass quantities. Prints and writes to output file.
 *
 * @param time Current time
 */
void
ERF::sum_integrated_quantities (double time)
{
    BL_PROFILE("ERF::sum_integrated_quantities()");

    // The point and line logs are asked for by name, so they are written whatever erf.v is
    if (sample_point_sampler) {
        run_line_sampler(*sample_point_sampler);
    }
    if (sample_line_sampler) {
        run_line_sampler(*sample_line_sampler);
    }

    if (verbose <= 0)
      return;

    // Single level sum
    Real mass_sl;

    // Multilevel sums
    Real mass_ml = zero;
    Real rhth_ml = zero;
    Real scal_ml = zero;
    Real mois_ml = zero;
#ifdef ERF_USE_DUST
    Real dust_sl = zero;   // every dust scalar the dust model fills
    Real dust_ml = zero;
#endif
#ifdef ERF_USE_FIRE
    Real smoke_sl = zero;
    Real smoke_ml = zero;
#endif

    bool local = true;

    auto& mfx0 = *mapfac[0][MapFacType::m_x];
    auto& mfy0 = *mapfac[0][MapFacType::m_y];
    auto&  dJ0 = *detJ_cc[0];

    mass_sl = volWgtSumMF(0,vars_new[0][Vars::cons],Rho_comp,dJ0,mfx0,mfy0,false,local);

    for (int lev = 0; lev <= finest_level; lev++) {
        auto& mfx = *mapfac[lev][MapFacType::m_x];
        auto& mfy = *mapfac[lev][MapFacType::m_y];
        auto&  dJ = *detJ_cc[lev];
        mass_ml += volWgtSumMF(lev,vars_new[lev][Vars::cons],Rho_comp,dJ,mfx,mfy,true);
    }

    Real rhth_sl = volWgtSumMF(0,vars_new[0][Vars::cons], RhoTheta_comp,dJ0,mfx0,mfy0,false);
    Real scal_sl = volWgtSumMF(0,vars_new[0][Vars::cons],RhoScalar_comp,dJ0,mfx0,mfy0,false);
    Real mois_sl = zero;
    if (solverChoice.moisture_type != MoistureType::None) {
        int n_qstate_into_total = micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size();
        for (int qoff(0); qoff<n_qstate_into_total; ++qoff) {
            mois_sl += volWgtSumMF(0,vars_new[0][Vars::cons],RhoQ1_comp+qoff,dJ0,mfx0,mfy0,false);
        }
    }
#ifdef ERF_USE_DUST
    if (m_dust_model) {
        for (int n = 0; n < m_dust_model->num_scalars(); ++n) {
            dust_sl += volWgtSumMF(0, vars_new[0][Vars::cons], RhoDust_comp + n, dJ0, mfx0, mfy0, false);
        }
    }
#endif
#ifdef ERF_USE_FIRE
    if (m_fire_coupler) {
        smoke_sl = volWgtSumMF(0, vars_new[0][Vars::cons], RhoSmoke_comp, dJ0, mfx0, mfy0, false);
    }
#endif

    for (int lev = 0; lev <= finest_level; lev++) {
        auto& mfx = *mapfac[lev][MapFacType::m_x];
        auto& mfy = *mapfac[lev][MapFacType::m_y];
        auto&  dJ = *detJ_cc[lev];
        rhth_ml += volWgtSumMF(lev,vars_new[lev][Vars::cons], RhoTheta_comp,dJ,mfx,mfy,true);
        scal_ml += volWgtSumMF(lev,vars_new[lev][Vars::cons],RhoScalar_comp,dJ,mfx,mfy,true);
        if (solverChoice.moisture_type != MoistureType::None) {
            int n_qstate_into_total = micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size();
            for (int qoff(0); qoff<n_qstate_into_total; ++qoff) {
                mois_ml += volWgtSumMF(lev,vars_new[lev][Vars::cons],RhoQ1_comp+qoff,dJ,mfx,mfy,true);
            }
        }
#ifdef ERF_USE_DUST
        if (m_dust_model) {
            for (int n = 0; n < m_dust_model->num_scalars(); ++n) {
                dust_ml += volWgtSumMF(lev, vars_new[lev][Vars::cons], RhoDust_comp + n, dJ, mfx, mfy, true);
            }
        }
#endif
#ifdef ERF_USE_FIRE
        if (m_fire_coupler) {
            smoke_ml += volWgtSumMF(lev, vars_new[lev][Vars::cons], RhoSmoke_comp, dJ, mfx, mfy, true);
        }
#endif
    }

    Orientation zlo(Direction::z, Orientation::low);
    // With EB MOST (whatever zlo.type is), surface_sum samples the lowest grid
    // plane, not the embedded surface. Its surface averages are unavailable;
    // write NaN so the data log does not show zero or fill values as fluxes.
    const bool eb_most = use_eb_surface_layer();
    const Real surface_default = eb_most ? std::numeric_limits<Real>::quiet_NaN() : zero;
    Real h_avg_ustar = surface_default;
    Real h_avg_tstar = surface_default;
    Real h_avg_olen  = surface_default;
    if ((m_SurfaceLayer[zlo] != nullptr) && (NumDataLogs() > 0) && !eb_most) {
        // Sum each surface cell once: on grids split in z the planar arrays hold one
        // duplicate box per stacked 3D box
        h_avg_ustar = m_SurfaceLayer[zlo]->surface_sum(0, *m_SurfaceLayer[zlo]->get_u_star(0));
        h_avg_tstar = m_SurfaceLayer[zlo]->surface_sum(0, *m_SurfaceLayer[zlo]->get_t_star(0));
        h_avg_olen  = m_SurfaceLayer[zlo]->surface_sum(0, *m_SurfaceLayer[zlo]->get_olen(0));

        // Divide by the total number of cells we are averaging over
        const Box& domain = geom[0].Domain();
        const Real area_z = static_cast<Real>(domain.length(0)*domain.length(1));
        h_avg_ustar /= area_z;
        h_avg_tstar /= area_z;
        h_avg_olen  /= area_z;
    }

    // On pseudo-incompressible levels, the departure of (rho theta) from (rho0 theta0), which the
    // constraint div(rho0 theta0 u) = S keeps small: max over the valid cells (with fluid) of all
    // such levels of |rho theta - rho0 theta0| / (rho0 theta0), leaving out the cells covered by a
    // finer level, whose data is the average of the finer level's.  With moisture, of rho theta_m
    // = rho theta (1 + R_v/R_d q_v) from rho0 theta_m0, which the constraint holds.
    const int  pi_qv_comp = solverChoice.moisture_indices.qv;
    const bool pi_moist   = (solverChoice.moisture_type != MoistureType::None) && (pi_qv_comp >= 0);
    Real pi_drift = -one;
    for (int lev = 0; lev <= finest_level; lev++) {
        if (solverChoice.compressibility_type[lev] != CompressibilityType::PseudoIncompressible) { continue; }
        const bool l_masked = (lev < finest_level);
        if (l_masked && (!fine_mask[lev+1] ||
                         fine_mask[lev+1]->boxArray()        != grids[lev] ||
                         fine_mask[lev+1]->DistributionMap() != dmap[lev]))
        {
            fine_mask[lev+1] = std::make_unique<MultiFab>(grids[lev], dmap[lev], 1, 0);
            build_fine_mask(lev+1, *fine_mask[lev+1]);
        }
        auto const& s_arr  = vars_new[lev][Vars::cons].const_arrays();
        auto const& b_arr  = base_state[lev].const_arrays();
        auto const& dJ_arr = detJ_cc[lev]->const_arrays();
        auto const  m_arr  = l_masked ? fine_mask[lev+1]->const_arrays() : MultiArray4<Real const>{};
        Real lev_drift = ParReduce(TypeList<ReduceOpMax>{}, TypeList<Real>{},
                                   vars_new[lev][Vars::cons], IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> GpuTuple<Real>
        {
            if (dJ_arr[b](i,j,k) <= zero) { return { zero }; }
            if (l_masked && m_arr[b](i,j,k) == zero) { return { zero }; }
            Real rt0 = b_arr[b](i,j,k,BaseState::r0_comp) * b_arr[b](i,j,k,BaseState::th0_comp);
            Real rt  = s_arr[b](i,j,k,RhoTheta_comp);
            if (pi_moist) {
                rt0 *= (one + RvoRd * b_arr[b](i,j,k,BaseState::qv0_comp));
                rt  *= (one + RvoRd * s_arr[b](i,j,k,pi_qv_comp) / s_arr[b](i,j,k,Rho_comp));
            }
            return { std::abs(rt - rt0) / rt0 };
        });
        ParallelDescriptor::ReduceRealMax(lev_drift);
        if (verbose > 1) {
            Print() << std::setprecision(std::numeric_limits<Real>::max_digits10) << " PI DRIFT at level " << lev << " = " << lev_drift << '\n';
        }
        pi_drift = std::max(pi_drift, lev_drift);
    }

    // The sums in a fixed order: single level, then multilevel, each with the
    // optional dust and smoke sums after the moisture
    Vector<Real> foo_v = {mass_sl,rhth_sl,scal_sl,mois_sl};
#ifdef ERF_USE_DUST
    foo_v.push_back(dust_sl);
#endif
#ifdef ERF_USE_FIRE
    foo_v.push_back(smoke_sl);
#endif
    foo_v.insert(foo_v.end(), {mass_ml,rhth_ml,scal_ml,mois_ml});
#ifdef ERF_USE_DUST
    foo_v.push_back(dust_ml);
#endif
#ifdef ERF_USE_FIRE
    foo_v.push_back(smoke_ml);
#endif
    const int nfoo = static_cast<int>(foo_v.size());
    Real zero_d = zero;
#ifdef AMREX_LAZY
    Lazy::QueueReduction([=]() mutable {
#endif
    ParallelDescriptor::ReduceRealSum(
        foo_v.data(), nfoo, ParallelDescriptor::IOProcessorNumber());

      if (ParallelDescriptor::IOProcessor()) {
        int i = 0;
        mass_sl = foo_v[i++];
        rhth_sl = foo_v[i++];
        scal_sl = foo_v[i++];
        mois_sl = foo_v[i++];
#ifdef ERF_USE_DUST
        dust_sl = foo_v[i++];
#endif
#ifdef ERF_USE_FIRE
        smoke_sl = foo_v[i++];
#endif
        mass_ml = foo_v[i++];
        rhth_ml = foo_v[i++];
        scal_ml = foo_v[i++];
        mois_ml = foo_v[i++];
#ifdef ERF_USE_DUST
        dust_ml = foo_v[i++];
#endif
#ifdef ERF_USE_FIRE
        smoke_ml = foo_v[i++];
#endif

        // Print the integrals with every digit, so that a run can be checked for conservation
        // from its output (Tests/RunConservation.cmake)
        const int sumprecision = std::numeric_limits<Real>::max_digits10;

        Print() << '\n';
        Print() << "TIME= " << std::setw(datwidth) << std::setprecision(timeprecision) << std::left << time << '\n';
        if (finest_level ==  0) {
#if 1
           Print() << std::setprecision(sumprecision) << " MASS       = " << mass_sl << '\n';
#else
           Print() << std::setprecision(sumprecision) << " PERT MASS  = " << mass_sl << '\n';
#endif
           Print() << std::setprecision(sumprecision) << " RHO THETA  = " << rhth_sl << '\n';
           if (solverChoice.transport_scalar) { Print() << std::setprecision(sumprecision) << " RHO SCALAR = " << scal_sl << '\n'; }
           if (solverChoice.moisture_type != MoistureType::None) { Print() << std::setprecision(sumprecision) << " RHO QTOTAL = " << mois_sl << '\n'; }
#ifdef ERF_USE_DUST
           if (m_dust_model) { Print() << std::setprecision(sumprecision) << " RHO DUST   = " << dust_sl << '\n'; }
#endif
#ifdef ERF_USE_FIRE
           if (m_fire_coupler) { Print() << std::setprecision(sumprecision) << " RHO SMOKE  = " << smoke_sl << '\n'; }
#endif
        } else {
#if 1
           Print() << std::setprecision(sumprecision) << " MASS       SL/ML = " << mass_sl << " " << mass_ml << '\n';
#else
           Print() << std::setprecision(sumprecision) << " PERT MASS  SL/ML = " << mass_sl << " " << mass_ml << '\n';
#endif
           Print() << std::setprecision(sumprecision) << " RHO THETA  SL/ML = " << rhth_sl << " " << rhth_ml << '\n';
           if (solverChoice.transport_scalar) { Print() << std::setprecision(sumprecision) << " RHO SCALAR SL/ML = " << scal_sl << " " << scal_ml << '\n'; }
           if (solverChoice.moisture_type != MoistureType::None) { Print() << std::setprecision(sumprecision) << " RHO QTOTAL SL/ML = " << mois_sl << " " << mois_ml << '\n'; }
#ifdef ERF_USE_DUST
           if (m_dust_model) { Print() << std::setprecision(sumprecision) << " RHO DUST   SL/ML = " << dust_sl << " " << dust_ml << '\n'; }
#endif
#ifdef ERF_USE_FIRE
           if (m_fire_coupler) { Print() << std::setprecision(sumprecision) << " RHO SMOKE  SL/ML = " << smoke_sl << " " << smoke_ml << '\n'; }
#endif
        }
        if (pi_drift >= zero) {
           Print() << std::setprecision(sumprecision) << " PI DRIFT   = " << pi_drift
                   << (pi_moist ? "  (max |rho theta_m - rho0 theta_m0| / (rho0 theta_m0))"
                                : "  (max |rho theta - rho0 theta0| / (rho0 theta0))") << '\n';
        }

        // The first data log only holds scalars
        if (NumDataLogs() > 0)
        {
            int n_d = 0;
            std::ostream& data_log1 = DataLog(n_d);
            if (data_log1.good()) {
                if (time == zero_d) {
                    data_log1 << std::setw(datwidth) << "          time";
                    data_log1 << std::setw(datwidth) << "          u_star";
                    data_log1 << std::setw(datwidth) << "          t_star";
                    data_log1 << std::setw(datwidth) << "          olen";
                    data_log1 << std::endl;
                } // time = 0

              // Write the quantities at this time
              data_log1 << std::setw(datwidth) << std::setprecision(timeprecision) << time;
              data_log1 << std::setw(datwidth) << std::setprecision(datprecision)  << h_avg_ustar;
              data_log1 << std::setw(datwidth) << std::setprecision(datprecision)  << h_avg_tstar;
              data_log1 << std::setw(datwidth) << std::setprecision(datprecision)  << h_avg_olen;
              data_log1 << std::endl;
            } // if good
        } // loop over i
      } // if IOProcessor
#ifdef AMREX_LAZY
    });
#endif
}

void
ERF::sum_derived_quantities (double time)
{
    if (verbose <= 0 || NumDerDataLogs() <= 0) return;

    int lev = 0;

    AMREX_ALWAYS_ASSERT(lev == 0);

    auto& mfx0 = *mapfac[0][MapFacType::m_x];
    auto& mfy0 = *mapfac[0][MapFacType::m_y];
    auto&  dJ0 = *detJ_cc[0];

    // ************************************************************************
    // WARNING: we are not filling ghost cells other than periodic outside the domain
    // ************************************************************************

    MultiFab mf_cc_vel(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(1,1,1));
    mf_cc_vel.setVal(0.); // We just do this to avoid uninitialized values

    // Average all three components of velocity (on faces) to the cell center
    average_face_to_cellcenter(mf_cc_vel,0,
                               Array<const MultiFab*,3>{&vars_new[lev][Vars::xvel],
                                                        &vars_new[lev][Vars::yvel],
                                                        &vars_new[lev][Vars::zvel]});
    mf_cc_vel.FillBoundary(geom[lev].periodicity());

    if (!geom[lev].isPeriodic(0) || !geom[lev].isPeriodic(1) || !geom[lev].isPeriodic(2)) {
        amrex::Warning("Ghost cells outside non-periodic physical boundaries are not filled -- vel set to 0 there");
    }

    MultiFab r_wted_magvelsq(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(0,0,0));
    MultiFab unwted_magvelsq(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(0,0,0));
    MultiFab     enstrophysq(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(1,1,1));
    MultiFab        theta_mf(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(0,0,0));

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(unwted_magvelsq, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto& src_fab = mf_cc_vel[mfi];

        auto& dest1_fab = unwted_magvelsq[mfi];
        // NOTE: we send in src_fab where we should
        derived::erf_dermagvelsq(bx, dest1_fab, 0, 1, src_fab, (*z_phys_cc[lev])[mfi], Geom(lev),
                                 static_cast<Real>(t_new[0]), nullptr, lev);

        auto& dest2_fab = enstrophysq[mfi];
        derived::erf_derenstrophysq(bx, dest2_fab, 0, 1, src_fab, (*z_phys_cc[lev])[mfi], Geom(lev),
                                    static_cast<Real>(t_new[0]), nullptr, lev,
                                    &(*mapfac[lev][MapFacType::m_x])[mfi],
                                    &(*mapfac[lev][MapFacType::m_y])[mfi]);
    }

    // Copy the MF holding (u^2 + v^2 + w^2) into the MF that will hold rho (u^2 + v^2 + w^2)
    MultiFab::Copy(r_wted_magvelsq, unwted_magvelsq, 0, 0, 1, 0);

    // Multiply the MF holding (u^2 + v^2 + w^2) by rho to get rho (u^2 + v^2 + w^2)
    MultiFab::Multiply(r_wted_magvelsq, vars_new[lev][Vars::cons], 0, 0, 1, 0);

    // Copy the MF holding (rho theta) into "theta_mf"
    MultiFab::Copy(theta_mf, vars_new[lev][Vars::cons], RhoTheta_comp, 0, 1, 0);

    // Divide (rho theta) by rho to get theta in the MF "theta_mf"
    MultiFab::Divide(theta_mf, vars_new[lev][Vars::cons], Rho_comp, 0, 1, 0);

    Real  unwted_avg = volWgtSumMF(lev, unwted_magvelsq, 0, dJ0, mfx0, mfy0, false);
    Real  r_wted_avg = volWgtSumMF(lev, r_wted_magvelsq, 0, dJ0, mfx0, mfy0, false);
    Real enstrsq_avg = volWgtSumMF(lev, enstrophysq,     0, dJ0, mfx0, mfy0, false);
    Real   theta_avg = volWgtSumMF(lev, theta_mf,        0, dJ0, mfx0, mfy0, false);

    // Get volume including terrain (consistent with volWgtSumMF routine)
    MultiFab volume(grids[lev], dmap[lev], 1, 0);
    auto const& dx = geom[lev].CellSizeArray();
    Real cell_vol  = dx[0]*dx[1]*dx[2];
    volume.setVal(cell_vol);
    if (SolverChoice::mesh_type != MeshType::ConstantDz) {
        MultiFab::Multiply(volume, *detJ_cc[lev], 0, 0, 1, 0);
    }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(volume, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& tbx  = mfi.tilebox();
        auto dst        = volume.array(mfi);
        const auto& mfx = mapfac[lev][MapFacType::m_x]->const_array(mfi);
        const auto& mfy = mapfac[lev][MapFacType::m_y]->const_array(mfi);
        ParallelFor(tbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            dst(i,j,k) /= (mfx(i,j,0)*mfy(i,j,0));
        });
    }
    Real vol = volume.sum();

     unwted_avg /= vol;
     r_wted_avg /= vol;
    enstrsq_avg /= vol;
      theta_avg /= vol;

    const int nfoo = 4;
    Real foo[nfoo] = {unwted_avg,r_wted_avg,enstrsq_avg,theta_avg};
    Real zero_d = zero;
#ifdef AMREX_LAZY
    Lazy::QueueReduction([=]() mutable {
#endif
    ParallelDescriptor::ReduceRealSum(
        foo, nfoo, ParallelDescriptor::IOProcessorNumber());

      if (ParallelDescriptor::IOProcessor()) {
        int i = 0;
        unwted_avg  = foo[i++];
        r_wted_avg  = foo[i++];
        enstrsq_avg = foo[i++];
          theta_avg = foo[i++];

        std::ostream& data_log_der = DerDataLog(0);

        if (time == zero_d) {
            data_log_der << std::setw(datwidth) << "          time";
            // the columns are <|u|^2>, <rho |u|^2>, the enstrophy and <theta> (no factor 1/2)
            data_log_der << std::setw(datwidth) << "         velsq";
            data_log_der << std::setw(datwidth) << "     rho_velsq";
            data_log_der << std::setw(datwidth) << "     enstrophy";
            data_log_der << std::setw(datwidth) << "         theta";
            data_log_der << std::endl;
        }
        data_log_der << std::setw(datwidth) << std::setprecision(timeprecision) << time;
        data_log_der << std::setw(datwidth) << std::setprecision(datprecision)  <<  unwted_avg;
        data_log_der << std::setw(datwidth) << std::setprecision(datprecision)  <<  r_wted_avg;
        data_log_der << std::setw(datwidth) << std::setprecision(datprecision)  << enstrsq_avg;
        data_log_der << std::setw(datwidth) << std::setprecision(datprecision)  <<   theta_avg;
        data_log_der << std::endl;

      } // if IOProcessor
#ifdef AMREX_LAZY
    });
#endif
}

void
ERF::sum_energy_quantities (double time)
{
    if ( (verbose <= 0) || (tot_e_datalog.size() < 1) ) { return; }

    int lev = 0;

    auto& mfx0 = *mapfac[0][MapFacType::m_x];
    auto& mfy0 = *mapfac[0][MapFacType::m_y];
    auto&  dJ0 = *detJ_cc[0];

    AMREX_ALWAYS_ASSERT(lev == 0);

    bool local = true;

    // ************************************************************************
    // WARNING: we are not filling ghost cells other than periodic outside the domain
    // ************************************************************************

    MultiFab mf_cc_vel(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(1,1,1));
    mf_cc_vel.setVal(0.); // We just do this to avoid uninitialized values

    // Average all three components of velocity (on faces) to the cell center
    average_face_to_cellcenter(mf_cc_vel,0,
                               Array<const MultiFab*,3>{&vars_new[lev][Vars::xvel],
                                                        &vars_new[lev][Vars::yvel],
                                                        &vars_new[lev][Vars::zvel]});
    mf_cc_vel.FillBoundary(geom[lev].periodicity());

    if (!geom[lev].isPeriodic(0) || !geom[lev].isPeriodic(1) || !geom[lev].isPeriodic(2)) {
        amrex::Warning("Ghost cells outside non-periodic physical boundaries are not filled -- vel set to 0 there");
    }

    MultiFab tot_mass  (grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(0,0,0));
    MultiFab tot_energy(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(0,0,0));

    auto const& dx = geom[lev].CellSizeArray();
    auto const  prob_lo = geom[lev].ProbLoArray();
    bool is_moist = (solverChoice.moisture_type != MoistureType::None);
    const MoistureComponentIndices moist_idx = solverChoice.moisture_indices;

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(tot_mass, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        const Array4<Real>& cc_vel_arr     = mf_cc_vel.array(mfi);
        const Array4<Real>& tot_mass_arr   = tot_mass.array(mfi);
        const Array4<Real>& tot_energy_arr = tot_energy.array(mfi);
        const Array4<const Real>& cons_arr = vars_new[lev][Vars::cons].const_array(mfi);
        const Array4<const Real>& z_arr    = (z_phys_cc[lev]) ? z_phys_cc[lev]->const_array(mfi) :
                                                                Array4<const Real>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Mixing ratios of vapor, of all liquid (cloud and rain) and of all ice (cloud
            // ice, snow, graupel); the state holds rho_d times each species
            Real Qv = zero, Ql = zero, Qi = zero;
            if (is_moist) { GetMoistureVars(i, j, k, cons_arr, Qv, Ql, Qi, moist_idx); }
            Real Qt   = Qv + Ql + Qi;
            Real Rhod = cons_arr(i,j,k,Rho_comp);
            Real Rhot = Rhod * (one + Qt);
            Real Temp = getTgivenRandRTh(Rhod, cons_arr(i,j,k,RhoTheta_comp), Qv);
            Real TKE  = myhalf * ( cc_vel_arr(i,j,k,0)*cc_vel_arr(i,j,k,0)
                              + cc_vel_arr(i,j,k,1)*cc_vel_arr(i,j,k,1)
                              + cc_vel_arr(i,j,k,2)*cc_vel_arr(i,j,k,2) );
            // Height of the cell center
            Real zval = (z_arr) ? z_arr(i,j,k) : prob_lo[2] + (Real(k) + myhalf)*dx[2];

            // Internal energy with constant heat capacities (Romps 2008, J. Atmos. Sci. 65,
            // 3779), measured from liquid water at the triple point: vapor carries
            // E0v = L_v - R_v T_trip, ice -E0s with E0s = L_f. The latent heats this
            // implies follow Kirchhoff's law, e.g. L_v(T) = L_v + (c_pv - c_l)(T - T_trip).
            Real Cv   = Cp_d - R_d;
            Real Cvv  = Cp_v - R_v;
            Real E0v  = L_v - R_v*h2otrip;
            Real E0s  = lfus;

            tot_mass_arr(i,j,k)   = Rhot;
            tot_energy_arr(i,j,k) = Rhod * ( (Cv + Cvv*Qv + Cp_l*Ql + Cp_i*Qi)*(Temp - h2otrip)
                                           + Qv*E0v - Qi*E0s
                                           + (one + Qt)*TKE + (one + Qt)*CONST_GRAV*zval );

        });

    }

    Real  tot_mass_avg   = volWgtSumMF(lev, tot_mass  , 0, dJ0, mfx0, mfy0, false, local);
    Real  tot_energy_avg = volWgtSumMF(lev, tot_energy, 0, dJ0, mfx0, mfy0, false, local);

    // Get volume including terrain (consistent with volWgtSumMF routine)
    MultiFab volume(grids[lev], dmap[lev], 1, 0);
    Real cell_vol  = dx[0]*dx[1]*dx[2];
    volume.setVal(cell_vol);
    if (SolverChoice::mesh_type != MeshType::ConstantDz) {
        MultiFab::Multiply(volume, *detJ_cc[lev], 0, 0, 1, 0);
    }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(volume, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& tbx  = mfi.tilebox();
        auto dst        = volume.array(mfi);
        const auto& mfx = mapfac[lev][MapFacType::m_x]->const_array(mfi);
        const auto& mfy = mapfac[lev][MapFacType::m_y]->const_array(mfi);
        ParallelFor(tbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            dst(i,j,k) /= (mfx(i,j,0)*mfy(i,j,0));
        });
    }
    Real vol = volume.sum();

    // Divide by the volume
    tot_mass_avg   /= vol;
    tot_energy_avg /= vol;

    const int nfoo = 2;
    Real foo[nfoo] = {tot_mass_avg,tot_energy_avg};
    Real zero_d = zero;
#ifdef AMREX_LAZY
    Lazy::QueueReduction([=]() mutable {
#endif
    ParallelDescriptor::ReduceRealSum(
        foo, nfoo, ParallelDescriptor::IOProcessorNumber());

      if (ParallelDescriptor::IOProcessor()) {
        int i = 0;
        tot_mass_avg   = foo[i++];
        tot_energy_avg = foo[i++];

        std::ostream& data_log_energy = *tot_e_datalog[0];

        if (time == zero_d) {
            data_log_energy << std::setw(datwidth) << "          time";
            data_log_energy << std::setw(datwidth) << "      tot_mass";
            data_log_energy << std::setw(datwidth) << "    tot_energy";
            data_log_energy << std::endl;
        }
        data_log_energy << std::setw(datwidth) << std::setprecision(timeprecision) << time;
        data_log_energy << std::setw(datwidth) << std::setprecision(datprecision)  << tot_mass_avg;
        data_log_energy << std::setw(datwidth) << std::setprecision(datprecision)  << tot_energy_avg;
        data_log_energy << std::endl;

      } // if IOProcessor
#ifdef AMREX_LAZY
    });
#endif
}

/**
 * Computes the volume integral of the linear acoustic energy density
 *
 *    e_a = p'^2 / (2 rho_0 c_0^2) + (1/2) rho_0 |u'|^2
 *
 * where p' = p - p_0 and rho_0, p_0 are the hydrostatic base state,
 * c_0^2 = gamma p_0 / rho_0, and u' = u - acoustic_ref_vel. Writes
 * time, the potential (pressure) part, the kinetic part and their sum
 * to the file given by erf.acoustic_energy_data_log.
 *
 * With erf.add_custom_rhotheta_forcing it also writes the rate at which the
 * custom theta source Q works on the acoustic energy,
 *
 *    P_heat = int p' Q / theta_0 dV,
 *
 * since the linearized pressure equation gains gamma p_0 Q / theta_0, and
 * dE_a/dt = P_heat for linear, lossless acoustics. Q is the source the last
 * step used (set at that step's old time).
 *
 * The last column is the volume mean of p', the k = 0 part that is not
 * acoustic: in a closed domain net heating raises the pressure everywhere.
 * For a uniform base state, the energy without it is
 * Ea_tot - V p_mean^2 / (2 rho_0 c_0^2).
 *
 * dps_dt is the mean over the columns of level 0 of |dp/dt| in the lowest cells, from the
 * change since the last call (WRF's measure of acoustic noise); log every step for it.
 *
 * @param time Current time
 */
void
ERF::sum_acoustic_energy (double time)
{
    if (!do_acoustic_datalog) { return; }

    BL_PROFILE("ERF::sum_acoustic_energy()");

    const MoistureComponentIndices moist_idx = solverChoice.moisture_indices;
    const auto ref_vel = acoustic_ref_vel;

    Real ea_pot  = zero;
    Real ea_kin  = zero;
    Real ea_heat = zero;
    Real pp_sum  = zero;
    Real vol     = zero;

    const bool l_heat    = solverChoice.custom_rhotheta_forcing;
    const bool spatial   = solverChoice.spatial_rhotheta_forcing;
    const bool prim_vars = solverChoice.custom_forcing_prim_vars;

    for (int lev = 0; lev <= finest_level; lev++)
    {
        MultiFab mf_cc_vel(grids[lev], dmap[lev], AMREX_SPACEDIM, 0);
        average_face_to_cellcenter(mf_cc_vel,0,
                                   Array<const MultiFab*,3>{&vars_new[lev][Vars::xvel],
                                                            &vars_new[lev][Vars::yvel],
                                                            &vars_new[lev][Vars::zvel]});

        MultiFab ea(grids[lev], dmap[lev], 5, 0);

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(ea, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();

            const Array4<Real>&       ea_arr     = ea.array(mfi);
            const Array4<const Real>& cc_vel_arr = mf_cc_vel.const_array(mfi);
            const Array4<const Real>& cons_arr   = vars_new[lev][Vars::cons].const_array(mfi);
            const Array4<const Real>& base_arr   = base_state[lev].const_array(mfi);
            const Array4<const Real>  src_arr    = (l_heat) ? rhotheta_src[lev]->const_array(mfi)
                                                            : Array4<const Real>{};

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                Real qv    = (moist_idx.qv >= 0) ? cons_arr(i,j,k,moist_idx.qv)/cons_arr(i,j,k,Rho_comp) : zero;
                Real p     = getPgivenRTh(cons_arr(i,j,k,RhoTheta_comp), qv);
                Real r0    = base_arr(i,j,k,BaseState::r0_comp);
                Real p0    = base_arr(i,j,k,BaseState::p0_comp);
                Real c0sq  = Gamma * p0 / r0;
                Real pp    = p - p0;
                Real up    = cc_vel_arr(i,j,k,0) - ref_vel[0];
                Real vp    = cc_vel_arr(i,j,k,1) - ref_vel[1];
                Real wp    = cc_vel_arr(i,j,k,2) - ref_vel[2];

                ea_arr(i,j,k,0) = myhalf * pp * pp / (r0 * c0sq);
                ea_arr(i,j,k,1) = myhalf * r0 * (up*up + vp*vp + wp*wp);

                Real q_theta = zero;
                if (l_heat) {
                    q_theta = (spatial) ? src_arr(i,j,k) : src_arr(0,0,k);
                    if (!prim_vars) { q_theta /= cons_arr(i,j,k,Rho_comp); }
                }
                ea_arr(i,j,k,2) = pp * q_theta / base_arr(i,j,k,BaseState::th0_comp);
                ea_arr(i,j,k,3) = pp;
                ea_arr(i,j,k,4) = one;
            });
        }

        auto& mfx = *mapfac[lev][MapFacType::m_x];
        auto& mfy = *mapfac[lev][MapFacType::m_y];
        auto&  dJ = *detJ_cc[lev];
        ea_pot += volWgtSumMF(lev, ea, 0, dJ, mfx, mfy, true, true);
        ea_kin += volWgtSumMF(lev, ea, 1, dJ, mfx, mfy, true, true);
        ea_heat += volWgtSumMF(lev, ea, 2, dJ, mfx, mfy, true, true);
        pp_sum  += volWgtSumMF(lev, ea, 3, dJ, mfx, mfy, true, true);
        vol     += volWgtSumMF(lev, ea, 4, dJ, mfx, mfy, true, true);
    }

    // The domain mean of |dp_s/dt| on level 0, WRF's measure of acoustic noise, from the
    // pressure in the lowest cells and its value at the last call (0 on the first call, or
    // after the grids change)
    Real dps_dt = zero;
    {
        const int klo = geom[0].Domain().smallEnd(2);
        MultiFab ps(grids[0], dmap[0], 1, 0);
        ps.setVal(zero);
        for (MFIter mfi(ps, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            Box bx = mfi.tilebox();
            if (bx.smallEnd(2) > klo) { continue; }
            bx.setBig(2, klo);
            const Array4<Real>&       ps_arr   = ps.array(mfi);
            const Array4<const Real>& cons_arr = vars_new[0][Vars::cons].const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                Real qv = (moist_idx.qv >= 0) ? cons_arr(i,j,k,moist_idx.qv)/cons_arr(i,j,k,Rho_comp) : zero;
                ps_arr(i,j,k) = getPgivenRTh(cons_arr(i,j,k,RhoTheta_comp), qv);
            });
        }
        if (acoustic_ps_prev && acoustic_ps_prev->boxArray() == grids[0] &&
            acoustic_ps_prev->DistributionMap() == dmap[0] && time > acoustic_ps_prev_time)
        {
            MultiFab dps(grids[0], dmap[0], 1, 0);
            MultiFab::Copy(dps, ps, 0, 0, 1, 0);
            MultiFab::Subtract(dps, *acoustic_ps_prev, 0, 0, 1, 0);
            dps.abs(0, 1);
            const Box& dom = geom[0].Domain();
            const Real ncol = Real(dom.length(0)) * Real(dom.length(1));
            dps_dt = dps.sum(0) / (ncol * Real(time - acoustic_ps_prev_time));
        }
        acoustic_ps_prev = std::make_unique<MultiFab>(grids[0], dmap[0], 1, 0);
        MultiFab::Copy(*acoustic_ps_prev, ps, 0, 0, 1, 0);
        acoustic_ps_prev_time = time;
    }

    const int nfoo = 5;
    Real foo[nfoo] = {ea_pot,ea_kin,ea_heat,pp_sum,vol};
#ifdef AMREX_LAZY
    Lazy::QueueReduction([=]() mutable {
#endif
    ParallelDescriptor::ReduceRealSum(
        foo, nfoo, ParallelDescriptor::IOProcessorNumber());

      if (ParallelDescriptor::IOProcessor()) {
        ea_pot = foo[0];
        ea_kin = foo[1];
        ea_heat = foo[2];
        const Real pp_mean = foo[3] / foo[4];

        std::ostream& data_log_acoustic = *acoustic_datalog;

        if (time == double(0)) {
            data_log_acoustic << "#" << std::setw(datwidth-1) << "time";
            data_log_acoustic << std::setw(datwidth) << "Ea_pot";
            data_log_acoustic << std::setw(datwidth) << "Ea_kin";
            data_log_acoustic << std::setw(datwidth) << "Ea_tot";
            data_log_acoustic << std::setw(datwidth) << "P_heat";
            data_log_acoustic << std::setw(datwidth) << "p_mean";
            data_log_acoustic << std::setw(datwidth) << "dps_dt";
            data_log_acoustic << std::endl;
        }
        data_log_acoustic << std::setw(datwidth) << std::setprecision(timeprecision) << time;
        data_log_acoustic << std::setw(datwidth) << std::setprecision(datprecision)  << ea_pot;
        data_log_acoustic << std::setw(datwidth) << std::setprecision(datprecision)  << ea_kin;
        data_log_acoustic << std::setw(datwidth) << std::setprecision(datprecision)  << ea_pot + ea_kin;
        data_log_acoustic << std::setw(datwidth) << std::setprecision(datprecision)  << ea_heat;
        data_log_acoustic << std::setw(datwidth) << std::setprecision(datprecision)  << pp_mean;
        data_log_acoustic << std::setw(datwidth) << std::setprecision(datprecision)  << dps_dt;
        data_log_acoustic << std::endl;

      } // if IOProcessor
#ifdef AMREX_LAZY
    });
#endif
}

Real
ERF::cloud_fraction (double /*time*/)
{
    BL_PROFILE("ERF::cloud_fraction()");

    int lev = 0;
    // This holds all of qc
    MultiFab qc(vars_new[lev][Vars::cons],make_alias,RhoQ2_comp,1);

    int direction = 2; // z-direction
    Box const& domain = geom[lev].Domain();

    auto const& qc_arr = qc.const_arrays();

    // qc_2d is an BaseFab<int> holding the max value over the column
    auto qc_2d = ReduceToPlane<ReduceOpMax,int>(direction, domain, qc,
         [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) -> int
         {
             if (qc_arr[box_no](i,j,k) > 0) {
                 return 1;
             } else {
                 return 0;
             }
         });

    auto* p = qc_2d.dataPtr();

    Long numpts = qc_2d.numPts();

    AMREX_ASSERT(numpts < Long(std::numeric_limits<int>::max));

#if 1
    if (ParallelDescriptor::UseGpuAwareMpi()) {
        ParallelDescriptor::ReduceIntMax(p,static_cast<int>(numpts));
    } else {
        Gpu::PinnedVector<int> hv(numpts);
        Gpu::copyAsync(Gpu::deviceToHost, p, p+numpts, hv.data());
        Gpu::streamSynchronize();
        ParallelDescriptor::ReduceIntMax(hv.data(),static_cast<int>(numpts));
        Gpu::copyAsync(Gpu::hostToDevice, hv.data(), hv.data()+numpts, p);
        // We must synchronize before hv goes out of scope and its pinned memory
        //    is returned to the arena, since the copy above may still be reading it
        Gpu::streamSynchronize();
    }

    // Sum over component 0
    Long num_cloudy = qc_2d.template sum<RunOn::Device>(0);

#else
    //
    // We need this if we allow domain decomposition in the vertical
    //    but for now we leave it commented out
    //
    Long num_cloudy = Reduce::Sum<Long>(numpts,
         [=] AMREX_GPU_DEVICE (Long i) -> Long {
             if (p[i] == 1) {
                 return 1;
             } else {
                 return 0;
             }
         });
    ParallelDescriptor::ReduceLongSum(num_cloudy);
#endif

    Real num_total = Real(qc_2d.box().d_numPts());

    Real cloud_frac = num_cloudy / num_total;

    return cloud_frac;
}

/**
 * The volume fraction of each level, which line and plane sampling write as volfrac and use
 * to blank the cells covered by immersed terrain (erf.terrain_type = EB or ImmersedForcing);
 * nullptr otherwise, and on the levels up to max_level that do not exist, whose EB factory
 * is not built
 */
Vector<const MultiFab*>
ERF::sampling_volfrac () const
{
    Vector<const MultiFab*> volfrac_lev(vars_new.size(), nullptr);
    if (solverChoice.terrain_type == TerrainType::EB ||
        solverChoice.terrain_type == TerrainType::ImmersedForcing) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            volfrac_lev[lev] = &EBFactory(lev).getVolFrac();
        }
    }
    return volfrac_lev;
}

/**
 * The ground of each level that exists, the bottom of its mesh or, with immersed terrain, the
 * terrain surface (station_ground), for a line sampler that needs the ground; nullptr otherwise
 */
Vector<const MultiFab*>
ERF::sampling_ground (const LineSampler& sampler)
{
    Vector<const MultiFab*> ground_lev(vars_new.size(), nullptr);
    if (sampler.needs_ground()) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            ground_lev[lev] = &station_ground(lev);
        }
    }
    return ground_lev;
}

/**
 * Sample the lines of a LineSampler and write them, passing it the stresses, the SGS heat
 * flux, whether each level carries a prognostic TKE, the heights of each level and the ground
 * on level 0.  Used for erf.do_line_sampling, for erf.sample_line, which is a LineSampler
 * of full-depth columns on level 0, and for erf.sample_point, a LineSampler of single cells.
 *
 * @param sampler the line sampler
 */
void
ERF::run_line_sampler (LineSampler& sampler)
{
    const int nlev = static_cast<int>(vars_new.size());
    Vector<Vector<MultiFab*>> tau_lev(nlev);
    Vector<MultiFab*> hfx3_lev(nlev, nullptr);
    Vector<int> prognostic_tke_available(nlev, 0);
    Vector<MultiFab*> z_cc_lev(nlev, nullptr);
    Vector<MultiFab*> z_nd_lev(nlev, nullptr);
    for (int lev = 0; lev < nlev; ++lev) {
        prognostic_tke_available[lev] = solverChoice.turbChoice[lev].use_tke ? 1 : 0;
        if (lev < static_cast<int>(z_phys_cc.size())) { z_cc_lev[lev] = z_phys_cc[lev].get(); }
        if (lev < static_cast<int>(z_phys_nd.size())) { z_nd_lev[lev] = z_phys_nd[lev].get(); }
        if (lev < static_cast<int>(Tau.size())) {
            for (const auto& tau : Tau[lev]) {
                tau_lev[lev].push_back(tau.get());
            }
        }
        if (lev < static_cast<int>(SFS_hfx3_lev.size())) {
            hfx3_lev[lev] = SFS_hfx3_lev[lev].get();
        }
    }
    // With immersed terrain the ground is the terrain surface, not the bottom of the mesh
    const MultiFab* ground_nd = sampler.needs_ground() ? &station_ground(0) : nullptr;
    const Vector<const MultiFab*> ground_lev = sampling_ground(sampler);
    const Vector<const MultiFab*> volfrac_lev = sampling_volfrac();
    // The line coordinates of a level made or regridded since they were last written
    sampler.write_coords(z_phys_cc, z_phys_nd, geom, ground_nd, ground_lev, volfrac_lev);
    sampler.get_sample_data(geom, vars_new, tau_lev, hfx3_lev, prognostic_tke_available,
                            z_cc_lev, z_nd_lev, ground_nd, volfrac_lev, ground_lev);
    sampler.write_sample_data(t_new, istep, ref_ratio, geom);
}

/**
 * Helper function which uses the current step number, time, and timestep to
 * determine whether it is time to take an action specified at every interval
 * of timesteps.
 *
 * No action is taken before action_start_time. The actions after it fall on the
 * steps and times of a run without a start time: the start time removes the
 * earlier ones and does not shift the later ones. The time is the sum of the
 * steps, so a step that ends nominally at the start time may end just short of it
 * (ten steps of 0.1 end at 0.9999999999999999); a step that ends within a hundredth
 * of a step of the start time counts as ending at it.
 *
 * @param nstep Timestep number
 * @param time Current time
 * @param dtlev Timestep for the current level
 * @param action_interval Interval in number of timesteps for taking action
 * @param action_per Interval in simulation time for taking action
 * @param action_start_time Time, measured as time is, before which no action is taken
 */
bool
ERF::is_it_time_for_action (int nstep, double time, double dtlev, int action_interval, double action_per,
                            double action_start_time)
{
  if (time < action_start_time - 0.01 * amrex::max(dtlev, 0.0)) {
    return false;
  }

  bool int_test = (action_interval > 0 && nstep % action_interval == 0);

  bool per_test = false;
  if (action_per > zero) {
    const int num_per_old = static_cast<int>(amrex::Math::floor((time - dtlev) / action_per));
    const int num_per_new = static_cast<int>(amrex::Math::floor((time) / action_per));

    if (num_per_old != num_per_new) {
      per_test = true;
    }
  }

  return int_test || per_test;
}
