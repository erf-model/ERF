#include <AMReX_Reduce.H>
#include "ERF_Constants.H"

#include <ERF_EOS.H>
#include <ERF_Utils.H>
#include <ERF_TimestepUtils.H>
#include <ERF_TerrainMetrics.H>
#include "Diffusion/ERF_TerrainDiffusionLimits.H"
#include <ERF.H>
#include "Diffusion/ERF_CloudChamberWallFlux.H"
#include "TimeIntegration/ERF_CloudChamberWallDtGuard.H"
#include "TimeIntegration/ERF_FixedDtCFLLimit.H"
#include "TimeIntegration/ERF_BetaSStabilityLimit.H"
#include "AuxiliaryState/ERF_AuxiliaryMappedTransport.H"
#include "Microphysics/SBM/ERF_SBMTransport.H"

#include <cmath>
#include <limits>
#include <sstream>

using namespace amrex;

/**
 * Function that calls estTimeStep for each level
 *
 */
void
ERF::ComputeDt (int step, double cur_time_d)
{
    // erf.advance_atmosphere = false: no flow is advanced, so erf.fixed_dt has no stability
    // limit to meet and is kept as given (CheckAdvanceAtmosphere requires it, on one level)
    if (!solverChoice.advance_atmosphere) {
        dt[0] = ClampDtToStopTime(fixed_dt[0], cur_time_d);
        return;
    }

    Vector<double> dt_tmp(finest_level+1);

    // Explicit diffusion rates per level (1/s): eddy, from the diffusivities of the last step,
    // plus molecular
    const bool do_diffusive_check = (diffusive_dt_check || diffusive_dt_limit);
    Vector<Real> rate_mom (finest_level+1, zero);
    Vector<Real> rate_scal(finest_level+1, zero);
    // What estTimeStep finds per level besides dt, for the limits of a fixed dt
    Vector<DtEstimateInfo> dt_info(finest_level+1);

    // Track exactly the current levels, so a level removed and later re-created is reported again
    slope_report_grids.resize(finest_level+1);
    slope_report_alpha.resize(finest_level+1, zero);
    openface_grids.resize(finest_level+1);

    const bool fitted = (solverChoice.terrain_type == TerrainType::StaticFittedMesh ||
                         solverChoice.terrain_type == TerrainType::MovingFittedMesh);
    const bool moving = (solverChoice.terrain_type == TerrainType::MovingFittedMesh);

    for (int lev = 0; lev <= finest_level; ++lev)
    {
        // The terrain slope factor is reported only when one of the options it informs is on:
        // the diffusive check or limit, or a Smagorinsky2D limit at this level.  It is printed
        // whenever a level has a new set of grids (at initialization, on the first step after a
        // restart, and on the coarse step after a regrid), and on a moving terrain also whenever
        // its largest value changes by more than 1 %.
        const TurbChoice& tc = solverChoice.turbChoice[lev];
        const bool slope_report = fitted && tc.use_kturb && tc.kh_kv_can_differ() &&
            (do_diffusive_check || tc.smag2d_slope_limiter || tc.smag2d_kh_cap > zero);
        if (slope_report) {
            const bool new_grids = (slope_report_grids[lev] != grids[lev]);
            if (SlopeReportEvaluate(new_grids, moving)) {
                ReportTerrainSlopeFactor(lev, new_grids);
                slope_report_grids[lev] = grids[lev];
            }
        }

        // Stability of the constant beta_s on this level's terrain (also checked after a regrid)
        CheckBetaSStability(lev);

        // Steep terrain next to an inflow or outflow face: checked for every new set of grids
        if (openface_grids[lev] != grids[lev]) {
            WarnSteepTerrainAtOpenFaces(lev);
            openface_grids[lev] = grids[lev];
        }

        // SBM particle mixing estimates with the density ghost cells a stage reads
        MultiFab sbm_mixing_density;
        if (sbm_transport && sbm_transport->mixes_particles()) {
            fill_sbm_mixing_density(lev, sbm_mixing_density);
        }

        dt_tmp[lev] = estTimeStep(lev, dt_mri_ratio[lev], dt_info[lev],
                                  sbm_mixing_density.ok() ? &sbm_mixing_density : nullptr);

        if (do_diffusive_check) {
            ComputeDiffusiveRates(lev, rate_mom[lev], rate_scal[lev]);
            const Real rate = amrex::max(rate_mom[lev], rate_scal[lev]);
            if (diffusive_dt_limit && fixed_dt[lev] <= zero) {
                if (rate > zero) {
                    const double dt_diff = static_cast<double>(diffusive_cfl) / static_cast<double>(rate);
                    if (verbose) {
                        Print() << "Diffusive dt at level " << lev << ":  " << dt_diff
                                << " (erf.diffusive_cfl = " << diffusive_cfl << ")" << std::endl;
                    }
                    dt_tmp[lev] = std::min(dt_tmp[lev], dt_diff);
                } else if (diffusive_first_call && !restart_chkfile.empty() && istep[lev] > 0) {
                    // The eddy diffusivities are not checkpointed, so on the first step after a
                    // restart they are not known yet: do not let dt grow past the checkpointed
                    // step (which the limit bounded if the run that wrote it used the limit).
                    dt_tmp[lev] = std::min(dt_tmp[lev], dt[lev]);
                }
            }
        }
    }

    if (fixed_dt[0] > zero) {
        // The CFL limit of a fixed dt, on the levels with a new set of grids
        Vector<double> cfl_rate(finest_level+1);
        for (int lev = 0; lev <= finest_level; ++lev) { cfl_rate[lev] = dt_info[lev].cfl_rate; }
        if (CheckFixedDtCFLLimit(cfl_rate, 0, false)) {
            // The substep ratios follow from the new fixed dt; the estimates are unchanged
            for (int lev = 0; lev <= finest_level; ++lev) {
                dt_tmp[lev] = fixed_dt[lev];
                ComputeSubstepRatio(lev, dt_info[lev].estdt_acoustic, dt_mri_ratio[lev]);
            }
        }
        // Limits the fixed dt must respect whatever erf.cfl, once the CFL limit had its say
        for (int lev = 0; lev <= finest_level; ++lev) {
            CheckFixedDtHardLimits(lev, dt_info[lev]);
        }
    }

    ParallelDescriptor::ReduceRealMin(&dt_tmp[0], dt_tmp.size());

    double dt_0 = dt_tmp[0];
    int n_factor = 1;
    for (int lev = 0; lev <= finest_level; ++lev) {
        dt_tmp[lev] = amrex::min(dt_tmp[lev], static_cast<double>(change_max*dt[lev]));
        n_factor *= nsubsteps[lev];
        dt_0 = std::min(dt_0, static_cast<double>(n_factor*dt_tmp[lev]));

    }
    // Limit level 0 time step if requested
    if (step == 0) {
        dt_0 *= init_shrink;
        if (verbose && init_shrink != one) {
            Print() << "Timestep 0: shrink level 0 initial dt by " << init_shrink << std::endl;
        }
    }
    // Limit dt by the value of stop_time
    dt[0] = ClampDtToStopTime(dt_0, cur_time_d);
    for (int lev = 1; lev <= finest_level; ++lev) {
        dt[lev] = dt[lev-1] / nsubsteps[lev];
    }

    diffusive_first_call = false;

    // Warn when the step just chosen exceeds the explicit diffusive limit.  The warning repeats
    // on a level only when the Fourier number has grown by half since it was last reported.
    if (diffusive_dt_check) {
        if (static_cast<int>(diffusive_fourier_warned.size()) < finest_level+1) {
            diffusive_fourier_warned.resize(finest_level+1, zero);
        }
        for (int lev = 0; lev <= finest_level; ++lev) {
            const Real F_mom  = static_cast<Real>(dt[lev]) * rate_mom[lev];
            const Real F_scal = static_cast<Real>(dt[lev]) * rate_scal[lev];
            const Real F      = amrex::max(F_mom, F_scal);
            if (verbose > 1) {
                Print() << "Diffusive Fourier number at level " << lev << ": " << F
                        << " (momentum " << F_mom << ", scalars " << F_scal << ")" << std::endl;
            }
            if (F > diffusive_cfl && F > Real(1.5) * diffusive_fourier_warned[lev]) {
                Print() << "WARNING: explicit diffusion at level " << lev
                        << " has Fourier number dt * rate = " << F
                        << " (momentum " << F_mom << ", scalars " << F_scal
                        << ") > erf.diffusive_cfl = " << diffusive_cfl
                        << " with dt = " << dt[lev] << ".\n"
                        << "         The rate is a conservative estimate of the horizontal, terrain-metric and"
                        << " explicit vertical eddy and molecular diffusion; the run may go unstable.  Consider"
                        << " erf.diffusive_dt_limit = true (adaptive dt), a smaller erf.fixed_dt, or for"
                        << " Smagorinsky2D erf.smag2d_slope_limiter / erf.smag2d_kh_cap; on a terrain-fitted"
                        << " mesh, erf.implicit_terrain_metric = true with erf.vert_implicit_fac = 1 1 1."
                        << "  Repeated only if it grows by half." << std::endl;
                diffusive_fourier_warned[lev] = F;
            }
        }
    }
}

/**
 * The level 0 time step limited by stop_time. Recall that stop_time is total time, but
 * cur_time_d is elapsed time, so start_time is added to it.
 *
 * @param[in] dt_0 the level 0 time step before the limit
 * @param[in] cur_time_d elapsed time at the start of the step
 * @return dt_0, or the time left to stop_time if that is shorter
 */
double
ERF::ClampDtToStopTime (double dt_0, double cur_time_d) const
{
    const double eps = 1.e-3*dt_0;
    if (cur_time_d + dt_0 > (stop_time - start_time) - eps) {
        const double dt_clamp = (stop_time - start_time) - cur_time_d;
        // Shorten the step only for a real partial step, not when the remaining interval is dt
        // to within the round-off of cur_time_d (tolerance as in the stop test of Evolve)
        if (std::abs(dt_clamp - dt_0) > 1.e-6*dt_0) {
            dt_0 = dt_clamp;
        }
    }
    return dt_0;
}

/**
 * Largest explicit diffusion rates on a level, for the diffusive time-step check: the
 * maximum over valid cells of CellDiffusiveRates (ERF_TerrainDiffusionLimits.H), which takes
 * the largest diffusivities and the smallest density over each cell's 3x3x3 neighborhood,
 * built from the eddy diffusivities of the last step (zero
 * before the first step and on the first step after a restart, since they are not
 * checkpointed; a regrid happens before the advance that recomputes them) plus the molecular
 * ones of erf.molec_diff_type.
 *
 * @param[in]  lev       level
 * @param[out] rate_mom  momentum rate (1/s), Mom_h and Mom_v
 * @param[out] rate_scal scalar rate (1/s): the largest over theta, and moisture, turbulent
 *                       kinetic energy and the advected scalar where they are carried
 */
void
ERF::ComputeDiffusiveRates (int lev, Real& rate_mom, Real& rate_scal) const
{
    rate_mom  = zero;
    rate_scal = zero;
    const DiffChoice& dc = solverChoice.diffChoice;
    const bool has_eddy  = (eddyDiffs_lev[lev] != nullptr);
    const bool has_molec = (dc.molec_diff_type != MolecDiffType::None);
    if (!has_eddy && !has_molec) { return; }

    const auto dxinv       = geom[lev].InvCellSizeArray();
    const bool variable_dz = (SolverChoice::mesh_type != MeshType::ConstantDz);

    // Explicit fraction of the vertical diffusion (ExplicitVerticalFraction): 0 where the
    // partly implicit stages keep it bounded, 1 otherwise.  Compressible levels use the
    // three-stage scheme; MidPoint (anelastic and pseudo-incompressible levels) is two stages;
    // RK2 turns the implicit solve off (its factors are zero).
    const auto& fac = solverChoice.vert_implicit_fac[lev];
    const int nstages = (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible &&
                         solverChoice.timestepping_type[lev] == TimesteppingType::MidPoint) ? 2 : 3;
    const Real e_uv = ExplicitVerticalFraction(nstages, fac, solverChoice.do_implicit_momentum_diffusion(lev));
    const Real e_th = ExplicitVerticalFraction(nstages, fac, solverChoice.do_implicit_thermal_diffusion(lev));
    const Real e_ke = ExplicitVerticalFraction(nstages, fac, solverChoice.do_implicit_ke_diffusion(lev));
    const Real e_q  = ExplicitVerticalFraction(nstages, fac, solverChoice.do_implicit_moisture_diffusion(lev));
    DiffusiveRateSettings set;
    set.variable_dz = variable_dz;
    set.has_q       = (solverChoice.moisture_type != MoistureType::None);
    set.has_ke      = solverChoice.turbChoice[lev].use_tke;
    set.has_scalar  = solverChoice.transport_scalar;
    set.implicit_metric = solverChoice.implicit_terrain_metric;
    set.e_uv = e_uv; set.e_th = e_th; set.e_q = e_q; set.e_ke = e_ke;
    set.has_eddy = has_eddy;
    // As in estTimeStep, the level 0 domain decides whether a lateral direction counts
    set.x_active = (geom[0].Domain().length(0) > 1);
    set.y_active = (geom[0].Domain().length(1) > 1);
    // Molecular diffusivities as the diffusion operators use them: the stresses take
    // 2 * dynamic_viscosity (ComputeStress*), i.e. dynamic_viscosity in the convention of
    // MomentumDiffusiveRate, and the scalars rhoAlpha_T and rhoAlpha_C; with ConstantAlpha
    // these are kinematic and scaled by the local density
    if (dc.molec_diff_type == MolecDiffType::Constant) {
        set.mol_mom = dc.dynamic_viscosity;
        set.mol_th  = dc.rhoAlpha_T;
        set.mol_c   = dc.rhoAlpha_C;
    } else if (dc.molec_diff_type == MolecDiffType::ConstantAlpha) {
        set.mol_mom = dc.dynamic_viscosity / dc.rho0_trans;
        set.mol_th  = dc.alpha_T;
        set.mol_c   = dc.alpha_C;
        set.mol_times_rho = true;
    }

    const MultiFab& S = vars_new[lev][Vars::cons];
    // CellDiffusiveRates reads the 3x3x3 neighborhood of each valid cell
    AMREX_ALWAYS_ASSERT(S.nGrowVect().min() >= 1);
    AMREX_ALWAYS_ASSERT(!has_eddy || eddyDiffs_lev[lev]->nGrowVect().min() >= 1);

    ReduceOps<ReduceOpMax, ReduceOpMax> reduce_op;
    ReduceData<Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(S, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<const Real> s_arr = S.const_array(mfi);
        const Array4<const Real> k_arr = has_eddy ? eddyDiffs_lev[lev]->const_array(mfi)
                                                  : Array4<const Real>{};
        const Array4<const Real> z_nd  = z_phys_nd[lev]->const_array(mfi);
        const Array4<const Real> mf_mx = mapfac[lev][MapFacType::m_x]->const_array(mfi);
        const Array4<const Real> mf_my = mapfac[lev][MapFacType::m_y]->const_array(mfi);

        reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            Real rm = zero, rs = zero;
            CellDiffusiveRates(i, j, k, s_arr, k_arr, z_nd, mf_mx(i,j,0), mf_my(i,j,0), dxinv, set, rm, rs);
            return {rm, rs};
        });
    }

    ReduceTuple hv = reduce_data.value(reduce_op);
    rate_mom  = amrex::get<0>(hv);
    rate_scal = amrex::get<1>(hv);
    ParallelDescriptor::ReduceRealMax(rate_mom);
    ParallelDescriptor::ReduceRealMax(rate_scal);
}

/**
 * Print the largest terrain slope factor alpha = h dx/dz (TerrainSlopeFactor) on a level, and
 * how many cells have alpha > 1.  ComputeDt calls it on terrain-fitted meshes where the closure
 * lets K_h and K_v differ (the explicit terrain-metric diffusion K_h h^2 d2/dz2 then limits the
 * time step), only when the diffusive check or limit or a Smagorinsky2D limit is on.
 *
 * @param[in] lev   level
 * @param[in] force print even if the largest alpha is within 1 % of the last report (new grids)
 */
void
ERF::ReportTerrainSlopeFactor (int lev, bool force)
{
    AMREX_ALWAYS_ASSERT(z_phys_nd[lev]);
    const TurbChoice& tc = solverChoice.turbChoice[lev];

    const MultiFab& S = vars_new[lev][Vars::cons];

    ReduceOps<ReduceOpMax, ReduceOpSum> reduce_op;
    ReduceData<Real, Long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(S, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<const Real> z_nd = z_phys_nd[lev]->const_array(mfi);
        reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            const Real alpha = TerrainSlopeFactor(ComputeTerrainCellDrops(i,j,k,z_nd));
            return {alpha, (alpha > one) ? Long(1) : Long(0)};
        });
    }

    ReduceTuple hv = reduce_data.value(reduce_op);
    Real alpha_max = amrex::get<0>(hv);
    Long n_steep   = amrex::get<1>(hv);
    ParallelDescriptor::ReduceRealMax(alpha_max);

    if (!SlopeReportPrint(force, alpha_max, slope_report_alpha[lev])) { return; }
    ParallelDescriptor::ReduceLongSum(n_steep);   // needed only for the printed line
    slope_report_alpha[lev] = alpha_max;

    Print() << "Terrain slope factor alpha = h dx/dz at level " << lev << ": max " << alpha_max
            << ", alpha > 1 in " << n_steep << " of " << grids[lev].numPts() << " cells" << std::endl;
    if (alpha_max > one) {
        Print() << "    the explicit terrain-metric diffusion K h^2 d2/dz2 limits dt to about"
                << " dz^2 / (4 K_m h^2) for momentum and dz^2 / (2 K_s h^2) for scalars";
        if (tc.les_type == LESType::Smagorinsky && tc.smag2d) {
            Print() << ",\n    i.e. 1 / (4 Cs^2 |S| alpha^2) and Pr_t / (2 Cs^2 |S| alpha^2) for Smagorinsky2D"
                    << " without the WRF slope limiter (";
            if (tc.smag2d_slope_limiter) {
                Print() << "on here: K_h is divided by alpha or alpha^2)";
            } else {
                Print() << "off here)";
            }
        }
        Print() << std::endl;
    }
}

/**
 * Implicit acoustic substepping on a terrain-fitted mesh with erf.use_variable_beta_s not given
 * in the inputs: raise erf.beta_s, for all levels and the rest of the run, to the large-Courant
 * stability limit BetaSHighCourantLimit of the steepest w-face of level lev (min(sigma^2, 1) for
 * erf.beta_s_lambda = 1; see make_fast_coeffs) if it is below it.  Checked whenever the level has
 * a new set of grids (called by ComputeDt, and by timeStep right after a regrid so that a new
 * level does not take a step with the smaller beta_s), and every coarse step on a moving terrain.
 * beta_s is never lowered again, and the raised value is saved in the checkpoint, so a restarted
 * run keeps it.
 *
 * @param[in] lev   level
 */
void
ERF::CheckBetaSStability (int lev)
{
    beta_s_check_grids.resize(finest_level+1);

    const bool fitted = (solverChoice.terrain_type == TerrainType::StaticFittedMesh ||
                         solverChoice.terrain_type == TerrainType::MovingFittedMesh);
    const bool moving = (solverChoice.terrain_type == TerrainType::MovingFittedMesh);
    const bool new_grids = (beta_s_check_grids[lev] != grids[lev]);
    beta_s_check_grids[lev] = grids[lev];

    if (!fitted || !solverChoice.auto_raise_beta_s || solverChoice.use_variable_beta_s ||
        solverChoice.timestepping_type[lev] != TimesteppingType::RK3_ImplicitSubstep ||
        !(new_grids || moving)) {
        return;
    }

    const Real sigma2_max = ComputeMaxTerrainSlope(lev);
    const Real beta_s_stable = StableConstantBetaS(solverChoice.beta_s, sigma2_max,
                                                   solverChoice.beta_s_lambda);
    if (beta_s_stable > solverChoice.beta_s) {
        Print() << "Level " << lev << ": erf.beta_s = " << solverChoice.beta_s
                << " is below the acoustic stability limit " << beta_s_stable
                << " (largest sigma^2 = h_xi^2 + h_eta^2 = " << sigma2_max
                << ", erf.beta_s_lambda = " << solverChoice.beta_s_lambda
                << "); raising beta_s to " << beta_s_stable << " on all levels"
                << " (set erf.use_variable_beta_s = false to keep erf.beta_s,"
                << " or true for a beta_s that varies with the terrain)" << std::endl;
        solverChoice.beta_s = beta_s_stable;
    }
}

/**
 * Return the largest terrain slope sigma^2 = h_xi^2 + h_eta^2 over the w-faces of a level, the
 * quantity make_fast_coeffs sets the variable beta_s from.  ComputeDt raises beta_s to its stability
 * limit on a terrain-fitted mesh with implicit acoustic substepping (CheckBetaSStability).
 *
 * @param[in] lev   level
 */
Real
ERF::ComputeMaxTerrainSlope (int lev)
{
    AMREX_ALWAYS_ASSERT(z_phys_nd[lev]);

    const GpuArray<Real, AMREX_SPACEDIM> dxInv = geom[lev].InvCellSizeArray();

    const MultiFab& w = vars_new[lev][Vars::zvel];

    ReduceOps<ReduceOpMax> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(w, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<const Real> z_nd = z_phys_nd[lev]->const_array(mfi);
        reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            const Real h_xi   = Compute_h_xi_AtKface (i, j, k, dxInv, z_nd);
            const Real h_eta  = Compute_h_eta_AtKface(i, j, k, dxInv, z_nd);
            const Real sigma2 = h_xi*h_xi + h_eta*h_eta;
            return {sigma2};
        });
    }

    ReduceTuple hv = reduce_data.value(reduce_op);
    Real sigma2_max = amrex::get<0>(hv);
    ParallelDescriptor::ReduceRealMax(sigma2_max);
    return sigma2_max;
}

/**
 * Function that calls estTimeStep for each level
 *
 * @param[in] level level of refinement (coarsest level i 0)
 * @param[out] dt_fast_ratio ratio of slow to fast time step
 * @param[out] info what the estimate finds besides dt (DtEstimateInfo): the rate behind the
 *                  adaptive dt, the compressible estimate, and the limits of a fixed dt that
 *                  hold whatever erf.cfl (checked by ComputeDt, CheckFixedDtHardLimits)
 * @param[in] sbm_mixing_density Rho with its ghost cell filled as a stage's
 *            (fill_sbm_mixing_density); required when SBM mixes particles
 * @param[in] cfl_rate_only return once info.cfl_rate is set (CheckFixedDtCFLLimitAfterRegrid)
 */
double
ERF::estTimeStep (int level,
                  long& dt_fast_ratio,
                  DtEstimateInfo& info,
                  const MultiFab* sbm_mixing_density,
                  bool cfl_rate_only) const
{
    BL_PROFILE("ERF::estTimeStep()");

    // Terrain aware (T) and terrain unaware (N) time step estimates.
    double estdt_comp_T = bogus_large_value;
    double estdt_comp_N = bogus_large_value;
    double estdt_lowM_T = bogus_large_value;
    double estdt_lowM_N = bogus_large_value;

    // We intentionally use the level 0 domain to compute whether to use this direction in the dt calculation
    const int nxc = geom[0].Domain().length(0);
    const int nyc = geom[0].Domain().length(1);

    auto const dxinv = geom[level].InvCellSizeArray();
    auto dxinv_EB = dxinv; dxinv_EB[2] = one / dz_min[level];

    MultiFab const& S_new = vars_new[level][Vars::cons];

    // Keep the thermodynamic samples alongside the cell-centered velocity so
    // the wall-rate reduction can call the same pointwise MOST evaluator as
    // production wall transfer without allocating a second global temporary.
    MultiFab ccvel_N(grids[level],dmap[level],7,0);
    MultiFab ccvel_T(grids[level],dmap[level],3,0);

    int klo = geom[level].Domain().smallEnd(2);
    int khi = geom[level].Domain().bigEnd(2);
    MultiFab omega(convert(grids[level],IntVect(0,0,1)),dmap[level],1,0);
    for (MFIter mfi(vars_new[level][Vars::zvel]); mfi.isValid(); ++mfi)
    {
        Box vbx = mfi.validbox();

        const Array4<      Real>& omega_arr = omega.array(mfi);
        const Array4<const Real>& u_arr     = vars_new[level][IntVars::xmom].const_array(mfi);
        const Array4<const Real>& v_arr     = vars_new[level][IntVars::ymom].const_array(mfi);
        const Array4<const Real>& w_arr     = vars_new[level][IntVars::zmom].const_array(mfi);

        const Array4<const Real>& z_nd_arr  = z_phys_nd[level]->const_array(mfi);

        const Array4<const Real>& mf_ux     = mapfac[level][MapFacType::u_x]->const_array(mfi);
        const Array4<const Real>& mf_vy     = mapfac[level][MapFacType::v_y]->const_array(mfi);

        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (k==klo || k==(khi+1)) {
                omega_arr(i,j,k) = zero;
            } else {
                omega_arr(i,j,k) = OmegaFromW(i,j,k,w_arr(i,j,k),
                                              u_arr,v_arr,mf_ux,mf_vy,
                                              z_nd_arr,dxinv);
            }
        });
    }

    average_face_to_cellcenter(ccvel_T,0,
                               Array<const MultiFab*,3>{&vars_new[level][Vars::xvel],
                                                        &vars_new[level][Vars::yvel],
                                                        &omega});
    average_face_to_cellcenter(ccvel_N,0,
                               Array<const MultiFab*,3>{&vars_new[level][Vars::xvel],
                                                        &vars_new[level][Vars::yvel],
                                                        &vars_new[level][Vars::zvel],});

    const bool chamber_has_moisture = cloud_chamber_config.active &&
        cloud_chamber_config.has_moisture;
    const Real rdOcp = solverChoice.rdOcp;
    const MultiFab& chamber_base_state = base_state[level];
    for (MFIter mfi(S_new); mfi.isValid(); ++mfi) {
        const Array4<const Real> state = S_new.const_array(mfi);
        const Array4<const Real> base = chamber_base_state.const_array(mfi);
        const Array4<Real> velocity = ccvel_N.array(mfi);
        const Box bx = mfi.validbox();
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real rho = state(i,j,k,Rho_comp);
            velocity(i,j,k,3) = state(i,j,k,RhoTheta_comp) / rho;
            velocity(i,j,k,4) = chamber_has_moisture ?
                state(i,j,k,RhoQ1_comp) / rho : Real(0.0);
            velocity(i,j,k,5) = base(i,j,k,BaseState::p0_comp);
            velocity(i,j,k,6) = rdOcp;
        });
    }

    bool l_substepping = (solverChoice.timestepping_type[level] == TimesteppingType::RK3_ImplicitSubstep);
    int  l_anelastic   = solverChoice.compressibility_type[level] != CompressibilityType::FullyCompressible;

    bool l_comp_substepping_diag = (verbose && l_substepping && !l_anelastic && solverChoice.substepping_diag);

    Real estdt_comp_inv_N, estdt_comp_inv_T;
    Real estdt_lowM_inv_N, estdt_lowM_inv_T;
    Real estdt_vert_comp_inv, estdt_vert_lowM_inv;

    const MultiFab& z_nd_mf = *z_phys_nd[level];

    if (l_substepping && (nxc==1) && (nyc==1)) {
        // SCM -- should not depend on dx or dy; force minimum number of substeps
        estdt_comp_inv_T = std::numeric_limits<Real>::min();
        estdt_comp_inv_N = estdt_comp_inv_T;
    }
    else if (solverChoice.terrain_type == TerrainType::EB)
    {
        const eb_& eb_lev = get_eb(level);
        const MultiFab& detJ = (eb_lev.get_const_factory())->getVolFrac();

        ReduceOps<ReduceOpMax> reduce_op;
        ReduceData<Real>       reduce_data(reduce_op);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(S_new,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();

            const Array4<const Real>& s     = S_new.const_array(mfi);
            const Array4<const Real>& u     = ccvel_N.const_array(mfi);
            const Array4<const Real>& vf    = detJ.const_array(mfi);
            const Array4<const Real>& z_nd  = z_nd_mf.const_array(mfi);
            const Array4<const Real>& mf_mx = mapfac[level][MapFacType::m_x]->const_array(mfi);
            const Array4<const Real>& mf_my = mapfac[level][MapFacType::m_y]->const_array(mfi);

            reduce_op.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> GpuTuple<Real>
            {
               Real new_comp_dt = -bogus_large_value;
               if (vf(i,j,k) > zero)
               {
                   const Real rho      = s(i, j, k, Rho_comp);
                   const Real rhotheta = s(i, j, k, RhoTheta_comp);

                   // NOTE: even when moisture is present,
                   //       we only use the partial pressure of the dry air
                   //       to compute the soundspeed
                   Real pressure = getPgivenRTh(rhotheta);
                   Real c = std::sqrt(Gamma * pressure / rho);

                   // As without EB (with implicit acoustic substepping, a third of the sound speed
                   // horizontally and none vertically), on the smallest vertical spacing
                   new_comp_dt = Compute_InvDt_Compressible(i,j,k, c,
                                     u(i,j,k,0), u(i,j,k,1), u(i,j,k,2),
                                     z_nd, mf_mx(i,j,0), mf_my(i,j,0), dxinv_EB,
                                     false, l_substepping, nxc, nyc);
               }
               return {new_comp_dt};
            });
        }

        estdt_comp_inv_N = amrex::get<0>(reduce_data.value(reduce_op));

        // The metric terms do not exist for EB, so the terrain aware
        // estimate is identical to the terrain unaware estimate
        estdt_comp_inv_T = estdt_comp_inv_N;

    } else {
        // One pass over the data returning both the terrain aware (T) estimate,
        // and the terrain unaware (N) estimate
        ReduceOps<ReduceOpMax,ReduceOpMax> reduce_op;
        ReduceData<Real,Real>              reduce_data(reduce_op);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(S_new,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();

            const Array4<const Real>& s     = S_new.const_array(mfi);
            const Array4<const Real>& u_T   = ccvel_T.const_array(mfi);
            const Array4<const Real>& u_N   = ccvel_N.const_array(mfi);
            const Array4<const Real>& z_nd  = z_nd_mf.const_array(mfi);
            const Array4<const Real>& mf_mx = mapfac[level][MapFacType::m_x]->const_array(mfi);
            const Array4<const Real>& mf_my = mapfac[level][MapFacType::m_y]->const_array(mfi);

            reduce_op.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> GpuTuple<Real,Real>
            {
                const Real rho      = s(i,j,k,Rho_comp);
                const Real rhotheta = s(i,j,k,RhoTheta_comp);

                // NOTE: even when moisture is present,
                //       we only use the partial pressure of the dry air
                //       to compute the soundspeed
                Real pressure = getPgivenRTh(rhotheta);
                Real c = std::sqrt(Gamma * pressure / rho);

                Real inv_dt_T = Compute_InvDt_Compressible(i,j,k, c,
                                    u_T(i,j,k,0), u_T(i,j,k,1), u_T(i,j,k,2),
                                    z_nd, mf_mx(i,j,0), mf_my(i,j,0), dxinv,
                                    true, l_substepping, nxc, nyc);

                Real inv_dt_N = Compute_InvDt_Compressible(i,j,k, c,
                                    u_N(i,j,k,0), u_N(i,j,k,1), u_N(i,j,k,2),
                                    z_nd, mf_mx(i,j,0), mf_my(i,j,0), dxinv,
                                    false, l_substepping, nxc, nyc);

                return {inv_dt_T, inv_dt_N};
            });
        }

        GpuTuple<Real,Real> hv = reduce_data.value(reduce_op);
        estdt_comp_inv_T       = amrex::get<0>(hv);
        estdt_comp_inv_N       = amrex::get<1>(hv);
    } // not EB

    {
        Real comp_inv[2] = {estdt_comp_inv_T, estdt_comp_inv_N};
        ParallelDescriptor::ReduceRealMax(comp_inv,2);
        estdt_comp_inv_T = comp_inv[0];
        estdt_comp_inv_N = comp_inv[1];
    }

    // Globally empty level -> ReduceMax = lowest(); treat level as non-constraining.
    estdt_comp_T = (estdt_comp_inv_T > zero) ? (cfl / estdt_comp_inv_T) : bogus_large_value;
    estdt_comp_N = (estdt_comp_inv_N > zero) ? (cfl / estdt_comp_inv_N) : bogus_large_value;

    //
    // Anelastic / pseudo-incompressible (low Mach) estimate -- purely advective, again terrain aware
    // and terrain unaware
    //
    if (solverChoice.terrain_type == TerrainType::EB)
    {
        ReduceOps<ReduceOpMax> reduce_op;
        ReduceData<Real>       reduce_data(reduce_op);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(ccvel_N,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();

            const Array4<const Real>& u     = ccvel_N.const_array(mfi);
            const Array4<const Real>& z_nd  = z_nd_mf.const_array(mfi);
            const Array4<const Real>& mf_mx = mapfac[level][MapFacType::m_x]->const_array(mfi);
            const Array4<const Real>& mf_my = mapfac[level][MapFacType::m_y]->const_array(mfi);

            reduce_op.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> GpuTuple<Real>
            {
                Real inv_dt_lowM_N = Compute_InvDt_Anelastic(i,j,k,
                                             u(i,j,k,0), u(i,j,k,1), u(i,j,k,2),
                                             z_nd, mf_mx(i,j,0), mf_my(i,j,0),
                                             dxinv_EB, false, nxc, nyc);
                return {inv_dt_lowM_N};
            });
        }

        estdt_lowM_inv_N = amrex::get<0>(reduce_data.value(reduce_op));

        // The metric terms do not exist for EB
        estdt_lowM_inv_T = estdt_lowM_inv_N;

    } else {

        ReduceOps<ReduceOpMax,ReduceOpMax> reduce_op;
        ReduceData<Real,Real>              reduce_data(reduce_op);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(ccvel_T,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();

            const Array4<const Real>& u_T   = ccvel_T.const_array(mfi);
            const Array4<const Real>& u_N   = ccvel_N.const_array(mfi);
            const Array4<const Real>& z_nd  = z_nd_mf.const_array(mfi);
            const Array4<const Real>& mf_mx = mapfac[level][MapFacType::m_x]->const_array(mfi);
            const Array4<const Real>& mf_my = mapfac[level][MapFacType::m_y]->const_array(mfi);

            reduce_op.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> GpuTuple<Real,Real>
            {
                Real inv_dt_T = Compute_InvDt_Anelastic(i,j,k,
                                    u_T(i,j,k,0), u_T(i,j,k,1), u_T(i,j,k,2),
                                    z_nd, mf_mx(i,j,0), mf_my(i,j,0), dxinv, true, nxc, nyc);

                Real inv_dt_N = Compute_InvDt_Anelastic(i,j,k,
                                    u_N(i,j,k,0), u_N(i,j,k,1), u_N(i,j,k,2),
                                    z_nd, mf_mx(i,j,0), mf_my(i,j,0), dxinv, false, nxc, nyc);

                return {inv_dt_T, inv_dt_N};
            });
        }

        GpuTuple<Real,Real> hv = reduce_data.value(reduce_op);
        estdt_lowM_inv_T       = amrex::get<0>(hv);
        estdt_lowM_inv_N       = amrex::get<1>(hv);
    }

    {
        Real lowM_inv[2] = {estdt_lowM_inv_T, estdt_lowM_inv_N};
        ParallelDescriptor::ReduceRealMax(lowM_inv,2);
        estdt_lowM_inv_T = lowM_inv[0];
        estdt_lowM_inv_N = lowM_inv[1];
    }

    if (estdt_lowM_inv_T > zero) { estdt_lowM_T = cfl / estdt_lowM_inv_T; }
    if (estdt_lowM_inv_N > zero) { estdt_lowM_N = cfl / estdt_lowM_inv_N; }

    // Rate behind the adaptive dt returned below, for the CFL limit of a fixed dt (ComputeDt)
    {
        const Real rate = l_anelastic ? estdt_lowM_inv_T : estdt_comp_inv_T;
        info.cfl_rate = (rate > zero) ? static_cast<double>(rate) : 0.0;
    }
    if (cfl_rate_only) { return fixed_dt[level]; }

    // The host estimator uses a directional maximum, whereas M3's donor
    // positivity condition is based on the sum of all mapped outgoing faces.
    // Rebuild the current-time dry-air carrier with the same momentum and
    // static-terrain conventions as AdvectionSrcForRho.
    if (solverChoice.moisture_type == MoistureType::SBM) {
        const BoxArray& cell_ba = S_new.boxArray();
        const DistributionMapping& cell_dm = S_new.DistributionMap();
        const BoxArray xface_ba = convert(
            cell_ba, IntVect::TheDimensionVector(0));
        const BoxArray yface_ba = convert(
            cell_ba, IntVect::TheDimensionVector(1));
        const BoxArray zface_ba = convert(
            cell_ba, IntVect::TheDimensionVector(2));

        MultiFab rho_u(xface_ba, cell_dm, 1, 2);
        MultiFab rho_v(yface_ba, cell_dm, 1, 2);
        MultiFab rho_w(zface_ba, cell_dm, 1, 2);
        rho_u.setVal(Real(0.0));
        rho_v.setVal(Real(0.0));
        rho_w.setVal(Real(0.0));

        const IntVect valid_faces(0);
        const auto& current_u = vars_new[level][Vars::xvel];
        const auto& current_v = vars_new[level][Vars::yvel];
        const auto& current_w = vars_new[level][Vars::zvel];
        VelocityToMomentum(current_u, valid_faces, current_v, valid_faces,
                           current_w, valid_faces, S_new, rho_u, rho_v, rho_w,
                           geom[level].Domain(), domain_bcs_type, nullptr);
        rho_u.FillBoundary(geom[level].periodicity());
        rho_v.FillBoundary(geom[level].periodicity());
        rho_w.FillBoundary(geom[level].periodicity());

        erf_auxiliary::MappedFaceFluxRate mapped_carrier;
        mapped_carrier.define(cell_ba, cell_dm, 1, 0);
        std::string sbm_diagnostic;
        // The same mapped carrier for both integrators: erf_slow_rhs_pre gives the anelastic and
        // pseudo-incompressible transport these faces too, from the current momenta
        MultiFab sbm_vertical_carrier(zface_ba, cell_dm, 1, 0);
        const bool terrain_fitted =
            solverChoice.mesh_type == MeshType::VariableDz;
        const int zlo = geom[level].Domain().smallEnd(2);
        const int zhi = geom[level].Domain().bigEnd(2);
        const auto inv_dx = geom[level].InvCellSizeArray();
        const MultiFab& z_nd = *z_phys_nd[level];
        const MultiFab& mf_ux = *mapfac[level][MapFacType::u_x];
        const MultiFab& mf_vy = *mapfac[level][MapFacType::v_y];
        for (MFIter mfi(sbm_vertical_carrier, TilingIfNotGPU());
             mfi.isValid(); ++mfi) {
            const Box bx = mfi.tilebox();
            const auto ru = rho_u.const_array(mfi);
            const auto rv = rho_v.const_array(mfi);
            const auto rw = rho_w.const_array(mfi);
            const auto ux = mf_ux.const_array(mfi);
            const auto vy = mf_vy.const_array(mfi);
            const auto z = z_nd.const_array(mfi);
            const auto out = sbm_vertical_carrier.array(mfi);
            const bool fitted = terrain_fitted;
            const int bottom = zlo;
            const int top = zhi + 1;
            const auto dx = inv_dx;
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (!fitted) {
                    out(i, j, k, 0) = rw(i, j, k, 0);
                } else if (k == bottom) {
                    out(i, j, k, 0) = Real(0.0);
                } else if (k == top) {
                    out(i, j, k, 0) = rw(i, j, k, 0);
                } else {
                    out(i, j, k, 0) = OmegaFromW(i, j, k, rw(i, j, k, 0),
                                                  ru, rv, ux, vy, z, dx);
                }
            });
        }
        const bool carrier_ok =
            erf_auxiliary::BuildMappedDryAirCarrierFluxRate(
                mapped_carrier, rho_u, rho_v, sbm_vertical_carrier,
                *ax[level], *ay[level], *az[level],
                *mapfac[level][MapFacType::u_y],
                *mapfac[level][MapFacType::v_x],
                *mapfac[level][MapFacType::m_x],
                *mapfac[level][MapFacType::m_y], sbm_diagnostic);
        if (!carrier_ok) {
            Abort("SBM M3 current mapped carrier: " + sbm_diagnostic);
        }

        if (sbm_transport == nullptr || !sbm_transport->is_defined(level) ||
            !sbm_transport->measure_is_ready(level)) {
            Abort("SBM M3 donor timestep estimate requires a ready static measure");
        }
        const MultiFab& measure = sbm_transport->static_measure(level);

        // Particle mixing adds its low-order exchange to the donor demand.  ERF
        // prepares the eddy diffusivity inside the step, so the estimate uses
        // the last step's coefficients and the stage check the actual ones.
        const bool sbm_mixing = sbm_transport->mixes_particles();
        Real max_sbm_outgoing_rate = Real(0.0);
        bool rate_ok = false;
        if (sbm_mixing) {
            const auto inputs = erf_sbm::make_stage_mixing_inputs(
                *sbm_transport, eddyDiffs_lev[level].get(), mapfac[level],
                ax[level].get(), ay[level].get(), stretched_dz_d[level].data(),
                z_phys_nd[level].get(), z_phys_cc[level].get());
            // The ghost cells the transmissibility reads hold what a stage
            // reads there: ERF's fill of the step's state, made here before
            // the step regrids.
            AMREX_ALWAYS_ASSERT(sbm_mixing_density != nullptr &&
                                sbm_mixing_density->boxArray() == cell_ba &&
                                sbm_mixing_density->nGrowVect().allGE(IntVect(1)));
            erf_auxiliary::MappedFaceTransmissibility transmissibility;
            transmissibility.define(cell_ba, cell_dm, 1, 0);
            const auto mixing_boundary = erf_sbm::particle_mixing_boundary(
                sbm_transport->physical_boundaries(),
                {&mapped_carrier.dir(0), &mapped_carrier.dir(1), &mapped_carrier.dir(2)});
            if (!erf_sbm::build_particle_mixing_transmissibility(
                    sbm_transport->particle_mixing(), geom[level], inputs.metrics,
                    *sbm_mixing_density, Rho_comp, inputs.eddy_diffusivity, mixing_boundary,
                    transmissibility, sbm_diagnostic)) {
                Abort("SBM particle mixing timestep estimate: " + sbm_diagnostic);
            }
            rate_ok = erf_auxiliary::ComputeMaxMappedCombinedOutgoingRate(
                mapped_carrier, transmissibility, measure, S_new, Rho_comp, dxinv,
                max_sbm_outgoing_rate, sbm_diagnostic);
        } else {
            rate_ok = erf_auxiliary::ComputeMaxMappedOutgoingRate(
                mapped_carrier, measure, S_new, Rho_comp, dxinv,
                max_sbm_outgoing_rate, sbm_diagnostic);
        }
        if (!rate_ok) {
            Abort(std::string(sbm_mixing ? "SBM combined advection-diffusion rate estimate: "
                                         : "SBM M3 current donor-rate estimate: ") +
                  sbm_diagnostic);
        }
        double adaptive_sbm_dt = std::numeric_limits<double>::infinity();
        if (max_sbm_outgoing_rate > Real(0.0)) {
            adaptive_sbm_dt = static_cast<double>(amrex::min(cfl, Real(1.0)) /
                                                  max_sbm_outgoing_rate);
        }
        // The eddy diffusivity is not checkpointed: on the first step after a
        // restart do not let dt grow past the checkpointed step. This holds with
        // no rate too: a flow at rest has none until the step computes its
        // coefficients.
        const bool lagged_coefficients =
            sbm_mixing && sbm_transport->particle_mixing().policy ==
                              erf_sbm::ParticleMixingPolicy::HostPassiveScalar;
        if (lagged_coefficients && diffusive_first_call && !restart_chkfile.empty() &&
            istep[level] > 0) {
            adaptive_sbm_dt = std::min(adaptive_sbm_dt, dt[level]);
        }
        if (adaptive_sbm_dt < std::numeric_limits<double>::infinity()) {
            estdt_comp_T = std::min(estdt_comp_T, adaptive_sbm_dt);
            estdt_comp_N = std::min(estdt_comp_N, adaptive_sbm_dt);
            estdt_lowM_T = std::min(estdt_lowM_T, adaptive_sbm_dt);
            estdt_lowM_N = std::min(estdt_lowM_N, adaptive_sbm_dt);

            // A fixed dt above the donor positivity limit aborts in ComputeDt, after the CFL
            // limit of the fixed dt (CheckFixedDtHardLimits)
            info.sbm_rate   = max_sbm_outgoing_rate;
            info.sbm_mixing = sbm_mixing;

            if (verbose) {
                double hard_sbm_dt = std::numeric_limits<double>::infinity();
                erf_auxiliary::FixedDtExceedsMappedDonorLimit(
                    static_cast<double>(fixed_dt[level]), max_sbm_outgoing_rate, hard_sbm_dt);
                Print() << "SBM mapped donor dt at level " << level << ": "
                        << adaptive_sbm_dt << " (hard fixed-dt limit "
                        << hard_sbm_dt << ")" << std::endl;
            }
        }
    }

     Real max_wall_rate = Real(0.0);
     Real estdt_wall = bogus_large_value;
     if (cloud_chamber_config.active &&
         cloud_chamber_config.physical_initialization &&
         cloud_chamber_config.has_wall_rate_channel()) {
         const auto walls = cloud_chamber_config.transport_boundary();
         const Box domain = geom[level].Domain();
         max_wall_rate = ReduceMax(ccvel_N, 0,
         [=] AMREX_GPU_HOST_DEVICE (Box const& b,
                                    Array4<Real const> const& velocity) -> Real
         {
             Real rate = Real(0.0);
             amrex::Loop(b, [=,&rate] (int i, int j, int k) noexcept
             {
                 rate = amrex::max(rate, erf_cloud_chamber_wall_flux::wall_rate_for_cell(
                     i, j, k, domain, walls, dxinv, velocity));
             });
             return rate;
         });
         ParallelDescriptor::ReduceRealMax(max_wall_rate);
         if (max_wall_rate > Real(0.0)) {
             estdt_wall = erf_cloud_chamber_wall_flux::wall_dt_from_max_rate(max_wall_rate);
         }
     }
     // Wall-rate kernels and reductions use amrex::Real, while ERF's host
     // timestep estimates are double even in ERF_PRECISION=SINGLE builds.
     const double estdt_wall_host = static_cast<double>(estdt_wall);
     estdt_comp_T = std::min(estdt_comp_T, estdt_wall_host);
     estdt_comp_N = std::min(estdt_comp_N, estdt_wall_host);
     estdt_lowM_T = std::min(estdt_lowM_T, estdt_wall_host);
     estdt_lowM_N = std::min(estdt_lowM_N, estdt_wall_host);

     // A fixed dt above the wall-transfer limit aborts in ComputeDt, after the CFL limit of the
     // fixed dt (CheckFixedDtHardLimits)
     info.wall_dt   = estdt_wall_host;
     info.wall_rate = max_wall_rate;

     // Additional vertical diagnostics
     if (l_comp_substepping_diag) {
         estdt_vert_comp_inv = ReduceMax(S_new, ccvel_T, z_nd_mf, 0,
         [=] AMREX_GPU_HOST_DEVICE (Box const& b,
                                    Array4<Real const> const& s,
                                    Array4<Real const> const& u,
                                    Array4<Real const> const& z_nd) -> Real
         {
             Real new_comp_dt = -bogus_large_value;
             amrex::Loop(b, [=,&new_comp_dt] (int i, int j, int k) noexcept
             {
                 {
                     const Real rho      = s(i, j, k, Rho_comp);
                     const Real rhotheta = s(i, j, k, RhoTheta_comp);

                     // NOTE: even when moisture is present,
                     //       we only use the partial pressure of the dry air
                     //       to compute the soundspeed
                     Real pressure = getPgivenRTh(rhotheta);
                     Real c = std::sqrt(Gamma * pressure / rho);

                     Real h_zeta  = Compute_h_zeta_AtCellCenter(i,j,k,dxinv,z_nd);
                     Real idz_loc = dxinv[2] / h_zeta;

                     // Look at z-direction only
                     new_comp_dt = amrex::max((amrex::Math::abs(u(i,j,k,2)) + c) * idz_loc, new_comp_dt);
                 }
             });
             return new_comp_dt;
         });

         estdt_vert_lowM_inv = ReduceMax(ccvel_T, z_nd_mf, 0,
         [=] AMREX_GPU_HOST_DEVICE (Box const& b,
                                    Array4<Real const> const& u,
                                    Array4<Real const> const& z_nd) -> Real
         {
             Real new_lowM_dt = -bogus_large_value;
             amrex::Loop(b, [=,&new_lowM_dt] (int i, int j, int k) noexcept
             {
                 Real h_zeta  = Compute_h_zeta_AtCellCenter(i,j,k,dxinv,z_nd);
                 Real idz_loc = dxinv[2] / h_zeta;
                 new_lowM_dt = amrex::max((amrex::Math::abs(u(i,j,k,2))) * idz_loc, new_lowM_dt);
             });
             return new_lowM_dt;
         });

         ParallelDescriptor::ReduceRealMax(estdt_vert_comp_inv);
         ParallelDescriptor::ReduceRealMax(estdt_vert_lowM_inv);
     }

     if (verbose) {
         // Terrain aware   (T): includes h_xi, h_eta and h_zeta
         // Terrain unaware (N): no metric terms, dxinv[2] used for the vertical spacing
         if (fixed_dt[level] <= zero) {
             // Smallest physical horizontal spacing, dx/mf_x and dy/mf_y
             const Real mf_x_max = mapfac[level][MapFacType::m_x]->max(0);
             const Real mf_y_max = mapfac[level][MapFacType::m_y]->max(0);
             Print() << "Using cfl = " << cfl << " and dx/dy/dz_min = " <<
               one/(mf_x_max*dxinv[0]) << " " << one/(mf_y_max*dxinv[1]) << " " << dz_min[level] << std::endl;
             Print() << "Compressible dt at level " << level << ":  "
                     << estdt_comp_T << " (terrain aware)  "
                     << estdt_comp_N << " (terrain unaware)" << std::endl;
             if (estdt_lowM_inv_T > 0.0_rt) {
                 Print() << "Anelastic   dt at level " << level << ":  "
                         << estdt_lowM_T << " (terrain aware)  "
                         << estdt_lowM_N << " (terrain unaware)" << std::endl;
             } else {
                 Print() << "Anelastic dt at level " << level << ": undefined " << std::endl;
             }
         }

         if (fixed_dt[level] > zero) {
             Print() << "Based on cfl of one " << std::endl;
             Print() << "Compressible dt at level " << level << " would be:  "
                     << estdt_comp_T/cfl << " (terrain aware)  "
                     << estdt_comp_N/cfl << " (terrain unaware)" << std::endl;
             if (estdt_lowM_inv_T > zero) {
                 Print() << "Anelastic    dt at level " << level << " would be:  "
                         << estdt_lowM_T/cfl << " (terrain aware)  "
                         << estdt_lowM_N/cfl << " (terrain unaware)" << std::endl;
             } else {
                 Print() << "Anelastic    dt at level " << level << " would be undefined " << std::endl;
             }
             Print() << "Fixed dt at level " << level << "       is:  " << fixed_dt[level] << std::endl;
             if (fixed_fast_dt[level] > zero) {
                 Print() << "Fixed fast dt at level " << level << "       is:  " << fixed_fast_dt[level] << std::endl;
             }
         }
     }

     // Ratio of slow to fast time step (also redone by ComputeDt when it lowers a fixed dt)
     info.estdt_acoustic = estdt_comp_T;
     ComputeSubstepRatio(level, estdt_comp_T, dt_fast_ratio);

     // Print out some extra diagnostics -- dt calcs are repeated so as to not
     // disrupt the overall code flow...
     if (l_comp_substepping_diag) {
         double dt_diag = (fixed_dt[level] > zero) ? fixed_dt[level] : static_cast<double>(estdt_comp_T);
         int  ns      = (fixed_mri_dt_ratio > zero) ? fixed_mri_dt_ratio : dt_fast_ratio;

         // horizontal acoustic CFL must be < 1 (fully explicit)
         // vertical   acoustic CFL may  be > 1
         Print() << "effective horiz,vert acoustic CFL with " << ns << " substeps : "
            << (dt_diag / ns) * estdt_comp_inv_T << " "
            << (dt_diag / ns) * estdt_vert_comp_inv << std::endl;

         // vertical advective CFL should be < 1, otherwise w-damping may be needed
         Print() << "effective vert advective CFL : "
            << dt_diag * estdt_vert_lowM_inv << std::endl;
     }

     if (fixed_dt[level] > zero) {
         return fixed_dt[level];
     } else {
         // Anelastic or pseudo-incompressible (substepping is not allowed)
         if (l_anelastic) {

            // Make sure that timestep is less than the dt_max
            estdt_lowM_T = std::min(estdt_lowM_T, dt_max);

            // On the first timestep enforce dt_max_initial
            if (istep[level] == 0) {
                return std::min(dt_max_initial, estdt_lowM_T);
            } else {
                return estdt_lowM_T;
            }


         // Compressible with or without substepping
         } else {
             return estdt_comp_T;
         }
     }
}

/**
 * Ratio of slow to fast time step on a level with implicit acoustic substepping: from
 * erf.fixed_fast_dt, from erf.fixed_dt and the acoustic limit of a substep, or from erf.cfl,
 * then made even (or a multiple of 6).  Left unchanged on a level without substepping.
 * Called by estTimeStep, and by ComputeDt after it lowers a fixed dt to the CFL limit.
 *
 * @param[in]  level          level of refinement
 * @param[in]  estdt_comp_T   compressible dt estimate of the level at erf.cfl (estTimeStep)
 * @param[out] dt_fast_ratio  ratio of slow to fast time step
 */
void
ERF::ComputeSubstepRatio (int level, double estdt_comp_T, long& dt_fast_ratio) const
{
    if (solverChoice.timestepping_type[level] == TimesteppingType::RK3_ImplicitSubstep) {
        if (fixed_dt[level] > zero && fixed_fast_dt[level] > zero) {
            dt_fast_ratio = static_cast<long>( fixed_dt[level] / fixed_fast_dt[level] );
            if (dt_fast_ratio < 1) {
                Abort("Invalid fixed_fast_dt: must be <= fixed_dt so mri_dt_ratio >= 1");
            }
        } else if (fixed_dt[level] > zero) {
            // Max CFL_c = one for substeps by default, but we enforce a min of 4 substeps
            const double dt_sub_max = static_cast<double>(estdt_comp_T * (third/cfl) * sub_cfl);
            //
            // Check dt_sub_max BEFORE dividing by it, and the quotient before casting it.
            // Converting a non-finite or wildly out-of-range double to long is undefined
            // behavior and in practice traps, and the division itself raises on a zero
            // denominator under erf's FPE trapping.  A level handed corrupted state
            // arrives here with an enormous sound speed, hence a vanishing estdt_comp_T
            // and a vanishing dt_sub_max; without this the first symptom is a bare signal
            // inside the time-step estimate rather than a message naming the cause.
            //
            auto bad_substep_ratio = [&] (const char* what, double value)
            {
                std::ostringstream message;
                message.precision(17);
                message << "ComputeSubstepRatio: cannot form the acoustic substep ratio at level "
                        << level << ": " << what << " = " << value
                        << " (fixed_dt=" << fixed_dt[level]
                        << ", estdt_comp_T=" << estdt_comp_T
                        << ", cfl=" << cfl << ", substepping_cfl=" << sub_cfl << ")."
                        << " The compressible time-step estimate came back zero or"
                           " non-finite, so the state this level was handed is not usable.";
                Abort(message.str());
            };

            //
            // +inf is deliberately allowed through: an SCM level and a globally empty
            // level both report an unconstrained acoustic dt on purpose, the quotient
            // below is then zero, and the ratio correctly floors at the minimum of 4.
            // Only a zero, negative or NaN denominator is a real failure.
            //
            if (std::isnan(dt_sub_max) || (dt_sub_max <= 0.0)) {
                bad_substep_ratio("dt_sub_max", dt_sub_max);
            }
            const double sub_ratio = std::max(std::ceil(fixed_dt[level]/dt_sub_max), double(4.0));
            if (!std::isfinite(sub_ratio) || (sub_ratio > 1.0e9)) {
                bad_substep_ratio("mri_dt_ratio", sub_ratio);
            }
            dt_fast_ratio = static_cast<long>(sub_ratio);
        } else {
            const double sub_ratio = std::max(std::ceil((cfl/third)/sub_cfl), Real(4.0));
            dt_fast_ratio = static_cast<long>(sub_ratio);
        }

        // Force time step ratio to be an even value
        if (solverChoice.force_stage1_single_substep) {
            if ( dt_fast_ratio%2 != 0) dt_fast_ratio += 1;
        } else {
            if ( dt_fast_ratio%6 != 0) {
                Print() << "mri_dt_ratio = " << dt_fast_ratio
                        << " not divisible by 6 for N/3 substeps in stage 1" << std::endl;
                dt_fast_ratio = static_cast<int>(std::ceil(dt_fast_ratio/Real(6.0)) * 6);
            }
        }

        if (verbose) {
            Print() << "smallest even ratio is: " << dt_fast_ratio << std::endl;
        }
    } // if substepping
}

/**
 * CFL limit of a fixed dt.  On each level from lev_min to finest_level with a new set of grids
 * (at initialization, on restart unless the checkpoint holds the fixed dt, and after a regrid
 * that changes the cells the level covers; a new box layout over the same cells is not new),
 * a fixed dt above the Courant number min(erf.cfl, 0.8) is lowered, on all levels, to that Courant
 * number on the most constrained level; erf.fixed_fast_dt is scaled with it.  The dt then stays
 * fixed as the flow evolves; a level whose fixed dt is more than 10 % above that limit on
 * grids already checked (the flow sped up, or erf.fixed_dt_cfl_limit = false) gets a warning,
 * once per set of grids.
 *
 * @param[in] cfl_rate      inverse dt at a Courant number of one per level (estTimeStep); zero
 *                          on a level not to be checked
 * @param[in] lev_min       coarsest level to check
 * @param[in] after_regrid  called right after a regrid, part-way through a coarse step: the dt
 *                          of the step under way is left alone and the new fixed dt applies
 *                          from the next coarse step (ComputeDt)
 * @return whether the fixed dt was lowered
 */
bool
ERF::CheckFixedDtCFLLimit (const Vector<double>& cfl_rate, int lev_min, bool after_regrid)
{
    fixed_dt_check_grids.resize(finest_level+1);
    fixed_dt_cfl_warned.resize(finest_level+1, 0);
    const double limit = FixedDtCFLLimitValue(static_cast<double>(cfl));

    double scale = 1.0;
    int lev_lim = lev_min;
    for (int lev = lev_min; lev <= finest_level; ++lev) {
        if (FixedDtSameCells(fixed_dt_check_grids[lev], grids[lev])) { continue; }
        fixed_dt_check_grids[lev] = grids[lev];
        fixed_dt_cfl_warned[lev] = 0;
        if (!fixed_dt_cfl_limit) { continue; }
        const double s = FixedDtCFLScale(fixed_dt[lev], cfl_rate[lev], static_cast<double>(cfl));
        if (s < scale) { scale = s; lev_lim = lev; }
    }

    const bool lowered = (scale < 1.0);
    if (lowered) {
        const double old_dt  = fixed_dt[0];
        const double courant = fixed_dt[lev_lim] * cfl_rate[lev_lim];
        for (int lev = 0; lev <= max_level; ++lev) {
            fixed_dt[lev] *= scale;
            if (fixed_fast_dt[lev] > zero) { fixed_fast_dt[lev] *= scale; }
        }
        Print() << "Fixed dt at level 0 = " << old_dt << " exceeds the CFL limit min(erf.cfl, 0.8) = " << limit
                << " (Courant number " << courant << " at level " << lev_lim
                << (after_regrid ? " after a regrid" : "")
                << "); lowering the fixed dt on all levels, to " << fixed_dt[0]
                << " at level 0 (Courant number " << limit << ")"
                << (after_regrid ? " from the next coarse step; the coarse step under way keeps the old dt" : "")
                << "; set erf.fixed_dt_cfl_limit = false to keep erf.fixed_dt" << std::endl;
#ifdef ERF_USE_MOVING_BODIES
        if (m_structure_model && m_structure_model_initialized) {
            const int lev_s = m_structure_model->level(finest_level);
            m_structure_model->fixed_dt_changed(lev_s, fixed_dt[lev_s]);
        }
#endif
    }

    // A fixed dt set to the limit drifts just past it as the flow evolves, so the warning
    // allows 10 % over the limit
    for (int lev = lev_min; lev <= finest_level; ++lev) {
        if (fixed_dt_cfl_warned[lev]) { continue; }
        if (fixed_dt[lev] * cfl_rate[lev] > 1.1 * limit) {
            fixed_dt_cfl_warned[lev] = 1;
            Print() << "WARNING: fixed dt at level " << lev << " = " << fixed_dt[lev]
                    << " exceeds the CFL limit min(erf.cfl, 0.8) = " << limit << " (Courant number "
                    << fixed_dt[lev] * cfl_rate[lev] << "); "
                    << (fixed_dt_cfl_limit ? "the fixed dt is checked only when the grids change"
                                           : "erf.fixed_dt_cfl_limit = false keeps it")
                    << std::endl;
        }
    }

    return lowered;
}

/**
 * CFL limit of a fixed dt on the levels a regrid of level lev just made or remade, before they
 * take their first step (timeStep).  The levels lev and coarser are part-way through their step,
 * so a lowered fixed dt applies from the next coarse step.
 *
 * @param[in] lev  level whose regrid changed the finer levels
 */
void
ERF::CheckFixedDtCFLLimitAfterRegrid (int lev)
{
    if (fixed_dt[0] <= zero) { return; }
    fixed_dt_check_grids.resize(finest_level+1);
    Vector<double> cfl_rate(finest_level+1, 0.0);
    for (int k = lev+1; k <= finest_level; ++k) {
        if (FixedDtSameCells(fixed_dt_check_grids[k], grids[k])) { continue; }
        long dt_fast_ratio = 0;
        DtEstimateInfo info;
        // cfl_rate_only returns before the SBM estimate reads the mixing density
        estTimeStep(k, dt_fast_ratio, info, nullptr, true);
        cfl_rate[k] = info.cfl_rate;
    }
    CheckFixedDtCFLLimit(cfl_rate, lev+1, true);
}

/**
 * Abort if the fixed dt of a level exceeds a limit that holds whatever erf.cfl: the SBM donor
 * positivity limit or the cloud-chamber wall-transfer limit, as estTimeStep found them.  Checked
 * by ComputeDt after the CFL limit of the fixed dt, so a fixed dt that the CFL limit lowers below
 * them is accepted.
 *
 * @param[in] lev   level
 * @param[in] info  what estTimeStep found on the level
 */
void
ERF::CheckFixedDtHardLimits (int lev, const DtEstimateInfo& info) const
{
    if (info.sbm_rate > Real(0.0)) {
        double hard_sbm_dt = std::numeric_limits<double>::infinity();
        if (erf_auxiliary::FixedDtExceedsMappedDonorLimit(
                static_cast<double>(fixed_dt[lev]), info.sbm_rate, hard_sbm_dt)) {
            std::ostringstream message;
            message.precision(17);
            message << (info.sbm_mixing
                            ? "SBM fixed timestep exceeds the combined advection-diffusion "
                              "positivity limit: fixed_dt="
                            : "SBM M3 fixed timestep exceeds donor positivity "
                              "limit: fixed_dt=")
                    << fixed_dt[lev]
                    << " hard_limit=" << hard_sbm_dt
                    << " max_outgoing_rate=" << info.sbm_rate;
            Abort(message.str());
        }
    }

    erf_cloud_chamber_wall_dt_guard::enforce_fixed_dt_limit(
        lev, static_cast<double>(fixed_dt[lev]), info.wall_dt, info.wall_rate);
}
