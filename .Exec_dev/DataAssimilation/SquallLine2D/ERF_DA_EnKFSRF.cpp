#include <filesystem>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <array>
#include <vector>
#include <stdexcept>
#include <filesystem>

#include <ERF.H>
#include <ERF_DataStruct.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include "ERF_DA_EnKFSRF.H"

using namespace amrex;
namespace fs = std::filesystem;

void ApplyNeumannBCsToEnsembles(const Geometry& geom,
                               MultiFab& mf_cc)
{

     // -------------------------------------------------
    // 2. Fill interior + periodic ghost cells
    // -------------------------------------------------
    mf_cc.FillBoundary(geom.periodicity());
    // -------------------------------------------------
    // 3. Apply FOExtrap (Neumann) at domain boundaries
    // -------------------------------------------------
    const Box& domain = geom.Domain();

    for (MFIter mfi(mf_cc, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& gbx = mfi.growntilebox();   // includes ghost cells
        const Box& vbx = mfi.validbox();

        auto const& arr = mf_cc.array(mfi);
        int ncomp = mf_cc.nComp();

        ParallelFor(gbx, ncomp,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
        {
            if (vbx.contains(i,j,k)) return;

            int ii = i;
            int jj = j;
            int kk = k;

            // Clamp to domain interior (FOExtrap)
            ii = amrex::max(domain.smallEnd(0),
                 amrex::min(i, domain.bigEnd(0)));

            jj = amrex::max(domain.smallEnd(1),
                 amrex::min(j, domain.bigEnd(1)));

            kk = amrex::max(domain.smallEnd(2),
                 amrex::min(k, domain.bigEnd(2)));

            arr(i,j,k,n) = arr(ii,jj,kk,n);
        });
    }
}

/**
 * Split cell-centered interpolated background data into ERF state and face velocities.
 *
 * @param mf_cc_fine Fine-grid cell-centered source data
 * @param cons_pert Conserved-state perturbation MultiFab to fill
 * @param xvel_pert x-face velocity perturbation MultiFab to fill
 * @param yvel_pert y-face velocity perturbation MultiFab to fill
 * @param zvel_pert z-face velocity perturbation MultiFab to fill
 */
void
WriteUpdatedEnsembleToERFClassData (const MultiFab& mf_cc_fine,
                                    MultiFab& cons_pert,
                                    MultiFab& xvel_pert,
                                    MultiFab& yvel_pert,
                                    MultiFab& zvel_pert,
                                    const int n_qstate_moist)
{

    for (MFIter mfi(cons_pert, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        auto const& mf_cc_fine_arr  = mf_cc_fine.const_array(mfi);
        auto const& cons_pert_arr = cons_pert.array(mfi);

        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            Real tmp_rho   = mf_cc_fine_arr(i,j,k,0);
            Real tmp_theta = mf_cc_fine_arr(i,j,k,1);
            Real tmp_qv    = mf_cc_fine_arr(i,j,k,5);
            Real tmp_qc    = mf_cc_fine_arr(i,j,k,6);
            Real tmp_qrain = mf_cc_fine_arr(i,j,k,7);
            cons_pert_arr(i,j,k,Rho_comp)      = tmp_rho;
            cons_pert_arr(i,j,k,RhoTheta_comp) = tmp_rho*tmp_theta;
            if (n_qstate_moist > 0) cons_pert_arr(i,j,k,RhoQ1_comp)    = std::max(tmp_rho*tmp_qv,0.0_rt);
            if (n_qstate_moist > 1) cons_pert_arr(i,j,k,RhoQ2_comp)    = std::max(tmp_rho*tmp_qc,0.0_rt);
            if (n_qstate_moist > 2) cons_pert_arr(i,j,k,RhoQ3_comp)    = std::max(tmp_rho*tmp_qrain,0.0_rt);
        });
    }

    // --- X-faces (component 2) ---
    for (MFIter mfi(xvel_pert, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto const& uface = xvel_pert.array(mfi);
        auto const& cc    = mf_cc_fine.const_array(mfi);

        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            uface(i,j,k) = myhalf * (cc(i-1,j,k,2) + cc(i,j,k,2));
        });
    }

    // --- Y-faces (component 3) ---
    for (MFIter mfi(yvel_pert, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto const& vface = yvel_pert.array(mfi);
        auto const& cc    = mf_cc_fine.const_array(mfi);

        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            vface(i,j,k) = 0.0;//myhalf * (cc(i,j-1,k,3) + cc(i,j,k,3));
        });
    }

    // --- Z-faces (component 4) ---
    for (MFIter mfi(zvel_pert, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto const& wface = zvel_pert.array(mfi);
        auto const& cc    = mf_cc_fine.const_array(mfi);

        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            wface(i,j,k) = myhalf * (cc(i,j,k-1,4) + cc(i,j,k,4));
        });
    }
}

void
ERF::ComputeAndWriteEnsemblePerturbations(const int da_iter)
{

    auto pltfiles = get_plotfile_list(da_iter);

    // Step 2: loop over all plotfiles (timestamps at which the plotfiles are written)
    // ie.find the ensemble mean at iteration 100, loop over the plt00100 file in each of the
    // member*/plotfiles/plt00100
    int Nens = solverChoice.n_ensemble;
    Vector<std::string> varnames_ens = {"density","theta", "rhoQ1", "rhoQ2", "rhoQ3", "x_velocity","y_velocity","z_velocity"};
    const std::string member_prefix = "member_";
    for (const auto& pf_name : pltfiles)
    {
        MultiFab mf_mean = compute_ensemble_mean(da_iter, Nens, pf_name, varnames_ens);
        // -------------------------------
        // Step 3 & 4: Compute perturbations and write plotfiles
        // -------------------------------
        for (int n = 0; n < Nens; ++n)
        {
            MultiFab mf_pert = read_member_multifab(da_iter, n, pf_name, varnames_ens);
            MultiFab::Subtract(mf_pert, mf_mean, 0, 0, mf_mean.nComp(), mf_mean.nGrow());

            // Create output directory
            std::string member_dir = member_prefix + amrex::Concatenate("", n, 2);
            std::string out_dir = member_dir + "/pertfiles";
            fs::create_directories(out_dir);

            // Extract numeric suffix (everything after "pltfile")
            std::string suffix = pf_name.substr(3);  // "00020"

           // Construct perturbation plotfile name
            std::string pltname = out_dir + "/plt_pert_" + suffix;
            WriteSingleLevelPlotfile(pltname,
                                     mf_pert,
                                     varnames_ens,
                                     geom[0],
                                     0.0,   // time
                                     0);    // level
        }
    }
}


// Sum of squares of mf over the observed cells (valid region, all components)
static Real
MaskedSumSquares (const MultiFab& mf, const ObsMask& obs_mask)
{
    Real sum_sq = 0.0;
    for (MFIter mfi(mf); mfi.isValid(); ++mfi)
    {
        const auto& arr = mf.const_array(mfi);
        const Box& box = mfi.validbox();
        for (int n = 0; n < mf.nComp(); ++n)
        {
            ReduceOps<ReduceOpSum> reduce_op;
            ReduceData<Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;
            reduce_op.eval(box, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                {
                    const Real val = obs_mask(i, j, k) ? arr(i, j, k, n) : 0.0_rt;
                    return {val * val};
                });
            sum_sq += amrex::get<0>(reduce_data.value());
        }
    }
    ParallelDescriptor::ReduceRealSum(sum_sq);
    return sum_sq;
}

// Spread-skill consistency check at the initial time (da_iter = 0):
//   RMS_spread = sqrt( 1/N sum_i 1/N_O sum_o (y_io - ybar_o)^2 )
//   RMS_skill  = sqrt( 1/N_O sum_o (ybar_o - yref_o)^2 )
// The two should be comparable when the initial perturbation amplitude is tuned.
// The reported spread/skill is the raw ratio: the finite-ensemble factor
// sqrt((N+1)/N) is not applied. The raw ratio is what is checked against [0.8, 1.2].
void
ERF::SpreadSkillConsistencyCheck_Idealized()
{
    const int da_iter = 0;
    const int Nens = solverChoice.n_ensemble;
    Vector<std::string> varnames_ens = {"density","theta", "x_velocity","y_velocity","z_velocity", "qv", "qc", "qrain"};
    Vector<std::string> varnames_obs = {"theta"};

    auto pltfiles = get_plotfile_list(da_iter);
    if (pltfiles.empty()) { Abort("No plotfiles found."); }
    const std::string last_pf_name = pltfiles.back();

    // Read in the observation file (Apply_H already applied): y_ref,o
    MultiFab y_obs;
    read_in_observations(da_iter, varnames_ens, varnames_obs, y_obs);

    // Ensemble mean of the forecast observations ybar_o = mean_i H x_i
    MultiFab mean_H_xf;
    compute_mean_H_xf(da_iter, mean_H_xf, Nens, last_pf_name, varnames_ens, varnames_obs);

    Print() << "Spread-skill: computed mean of H x_f" << std::endl;

    // Observation set (N_O cells, thinned by the strides)
    const ObsMask obs_mask = get_obs_mask(geom[0], varnames_obs.size());
    const Real N_O = static_cast<Real>(obs_mask.count()) * varnames_obs.size();
    AMREX_ALWAYS_ASSERT(N_O > 0);

    // Spread: sum over members of squared deviation from the mean
    Real spread_sum = 0.0;
    for (int n = 0; n < Nens; ++n)
    {
        MultiFab xf_i = read_member_multifab(da_iter, n, last_pf_name, varnames_ens);
        MultiFab H_xf_i;
        Apply_H(xf_i, H_xf_i, varnames_obs);
        MultiFab::Subtract(H_xf_i, mean_H_xf, 0, 0, H_xf_i.nComp(), H_xf_i.nGrow());
        spread_sum += MaskedSumSquares(H_xf_i, obs_mask);
    }
    const Real rms_spread = std::sqrt(spread_sum / (Nens * N_O));

    // Skill: error of the ensemble mean relative to the reference
    MultiFab d_vec;
    compute_d_vec(y_obs, mean_H_xf, d_vec);
    const Real rms_skill = std::sqrt(MaskedSumSquares(d_vec, obs_mask) / N_O);

    const Real ratio = (rms_skill > 0 ? rms_spread / rms_skill : 0.0);

    Print() << "Spread-skill consistency check (initial time):\n"
            << "    RMS spread = " << rms_spread << "\n"
            << "    RMS skill  = " << rms_skill << "\n"
            << "    spread/skill (raw, no finite-ensemble correction) = " << ratio << std::endl;

    // The initial ensemble is acceptable only if spread/skill is in [0.8, 1.2]
    constexpr Real ratio_min = 0.8;
    constexpr Real ratio_max = 1.2;
    if (!(ratio >= ratio_min && ratio <= ratio_max)) {
        Abort("The spread/skill ratio of the initial ensemble is outside the range [0.8, 1.2]. "
              "The ensemble.ens_pert_std_* values in the inputs have to be adjusted to bring the "
              "spread/skill ratio into this range.");
    }
    Print() << "Spread/skill ratio is within [0.8, 1.2]. Continuing." << std::endl;
}

void
ERF::PerformDataAssimilation(int da_iter)
{
    //lapack_testing();

    auto pltfiles = get_plotfile_list(da_iter);
    std::string last_pf_name;
    if (!pltfiles.empty()) {
        last_pf_name = pltfiles.back();
        std::cout << "Last plotfile: " << last_pf_name << std::endl;
    } else {
        amrex::Abort("No plotfiles found.");
    }

    Print() << "Reaching here. Beginning data assimilation" << std::endl;

    // Step 2: loop over all plotfiles (timestamps at which the plotfiles are written)
    // ie.find the ensemble mean at iteration 100, loop over the plt00100 file in each of the
    // member*-plotfiles-plt00100
    int Nens = solverChoice.n_ensemble;
    Vector<std::string> varnames_ens = {"density","theta", "x_velocity","y_velocity","z_velocity", "qv", "qc", "qrain"};
    Vector<std::string> varnames_obs = {"theta"};

    // Observation set: cells inside the region of interest (da.obs_roi_lo/hi),
    // thinned with strides da.roi_stride_x/y/z counted from the box lower corner.
    // Built once and shared by d', S and the innovation RMS.
    const ObsMask obs_mask = get_obs_mask(geom[0], varnames_obs.size());

    // Compute the ensemble mean
    MultiFab xf_bar = compute_ensemble_mean(da_iter, Nens, last_pf_name, varnames_ens);

    Print() << "Computing ensemble mean complete" << std::endl;

    // Construct perturbation plotfile name
    std::string pltname = MakeFullPath("plt_ens_mean", da_iter);
    WriteSingleLevelPlotfile(pltname,
                             xf_bar,
                             varnames_ens,
                             geom[0],
                             0.0,   // time
                             0);    // level

    // Compute the mean of forecast observations yf_bar = Hx_f
    MultiFab mean_H_xf;
    compute_mean_H_xf(da_iter, mean_H_xf, Nens, last_pf_name, varnames_ens, varnames_obs);

    Print() << "compute_mean_H_xf complete" << std::endl;

    // Construct perturbation plotfile name
    std::string pltname1 = MakeFullPath("plt_mean_H_xf", da_iter);
    WriteSingleLevelPlotfile(pltname1,
                             mean_H_xf,
                             varnames_obs,
                             geom[0],
                             0.0,   // time
                             0);    // level

    // Read in the observation file
    MultiFab y_obs;
    read_in_observations(da_iter, varnames_ens, varnames_obs, y_obs);

    Print() << "Observation reading complete" << std::endl;

    // Compute y_obs - yf_bar
    MultiFab d_vec;
    compute_d_vec(y_obs, mean_H_xf, d_vec);

    WriteInnovationRMS(d_vec, obs_mask, "innovation_norm.txt", da_iter);

    Print() << "Computing dvec complete" << std::endl;

    /*std::string pltname_diff = "plt_rhs_diff";
    Vector<std::string> varnames_diff = {"x_velocity", "y_velocity"};
    WriteSingleLevelPlotfile(pltname_diff,
                            d_vec,
                            varnames_diff,
                            geom[0],
                            0.0,   // time
                            0);    // level*/


    // Assign values for the observation error covarinace matrix
    Vector<Real> R_diag;
    compute_R_diag_vals(R_diag);

    Print() << "compute_R_diag_vals complete" << std::endl;

    // Compute d'=R_inv*d
    MultiFab d_prime_vec;
    compute_d_prime_vec(d_prime_vec, d_vec, R_diag, obs_mask);

    Print() << "compute_d_prime_vec complete" << std::endl;

    // Compute r = Y'^Td'
    Vector<Real> r_vec;
    compute_r_vec(da_iter, Nens, last_pf_name, varnames_ens, varnames_obs, mean_H_xf, d_prime_vec, r_vec);

    Print() << "compute_r_vec complete" << std::endl;

    // Compute the S matrix
    Matrix S_mat(Nens);
    compute_S_matrix(da_iter, S_mat, Nens, mean_H_xf, R_diag, obs_mask, last_pf_name, varnames_ens, varnames_obs);

    Print() << "compute_S_matrix complete" << std::endl;

    Vector<Real> alpha_vec;
    compute_alpha_vec(Nens, S_mat, r_vec, alpha_vec);

    Print() << "compute_alpha_vec complete" << std::endl;

    MultiFab Xf_prime_alpha;
    compute_Xf_prime_times_vector(da_iter, Nens, last_pf_name, varnames_ens, xf_bar, alpha_vec, Xf_prime_alpha);

    Print() << "compute_Xf_prime_times_vector complete" << std::endl;

    // Covariance of theta at the observation point with theta at every cell, and the check of
    // the increment of the ensemble mean for a single observation (analytical against Xf' alpha)
    ComputeAndWriteCovarianceField(da_iter, last_pf_name, "theta", "theta", varnames_ens, varnames_obs,
                                   d_vec, R_diag, obs_mask, Xf_prime_alpha);

    std::string pltname3 = MakeFullPath("plt_Xf_prime_alpha", da_iter);
    WriteSingleLevelPlotfile(pltname3,
                            Xf_prime_alpha,
                            varnames_ens,
                            geom[0],
                            0.0,   // time
                            0);    // level

    // Update the ensemble mean
    MultiFab xf_bar_updated;
    add_multifabs(xf_bar, Xf_prime_alpha, xf_bar_updated);

    Print() << "add_multifabs(xf_bar, Xf_prime_alpha, xf_bar_updated) complete" << std::endl;

    std::string pltname4 = MakeFullPath("plt_xf_bar_updated", da_iter);
    WriteSingleLevelPlotfile(pltname4,
                            xf_bar_updated,
                            varnames_ens,
                            geom[0],
                            0.0,   // time
                            0);    // level*/

    Matrix T_mat(Nens);
    compute_T_matrix(S_mat, T_mat);

    Print() << "compute_T_matrix complete" << std::endl;

    // Update all the ensembles and write checkpoint file
    for(int n=0; n< Nens; n++) {
        Print() << "Updating for ensemble " << n << std::endl;
        MultiFab mf_ens_pert;
        update_ensemble(da_iter, Nens, last_pf_name, varnames_ens, xf_bar, T_mat, n, mf_ens_pert);

        const std::string member_prefix = "member_";
        std::string member_dir = member_prefix + amrex::Concatenate("", n, 2);
        std::string outfile = member_dir + "/" + "plt_ens_update";

        std::string pltname5 = MakeFullPath(outfile, da_iter);

        Print() << "pltname5 is " << pltname5 << std::endl;

        WriteSingleLevelPlotfile(pltname5,
                            mf_ens_pert,
                            varnames_ens,
                            geom[0],
                            0.0,   // time
                            0);    // level*/

        // Update the ensemble
        MultiFab mf_ens_updated;
        add_multifabs(mf_ens_pert, xf_bar_updated, mf_ens_updated);

        MultiFab mf_ens_updated_ng(mf_ens_updated.boxArray(),
                                   mf_ens_updated.DistributionMap(),
                                   mf_ens_updated.nComp(),
                                    1);

        mf_ens_updated_ng.ParallelCopy(mf_ens_updated,
                                       0,  // src component
                                       0,  // dst component
                                       mf_ens_updated.nComp());

        // Apply Neumann boundary condition to the updated ensembles
        ApplyNeumannBCsToEnsembles(geom[0], mf_ens_updated_ng);

        bool use_moisture = (solverChoice.moisture_type != MoistureType::None);
        int n_qstate_moist = 0;
        if (use_moisture) {
            n_qstate_moist = micro->Get_Qstate_Moist_Size();
        }

        m_plot3d_int_1 = -1;
        m_check_int = -1;
        // InitData() handles all the initialization including when doing a
        // restart. But when doing data assimilation, in the inputs file, we do not specify a
        // erf.restart. So, the ERF class does not know it is a restart.
        // So, whenever InitData() is called without assigning a restart_chkfile,
        // it just does the from scratch initialization. This function is called by the
        // temporararily created erf class - tmp_erf, from main.cpp. We simply want to fill all the data
        // structures here by calling InitData(), and then the WriteUpdatedEnsembleToERFClassData will write
        // all the updated ensemble data into the lev_new data structure, which will then be
        // written into the checkpoint files by MakeEnsembleCheckpointName.

        InitData();
        auto& lev_new = vars_new[0];

        // Copy the cell centered ensemble multifab to the ERF class data structures
        WriteUpdatedEnsembleToERFClassData(mf_ens_updated_ng,
                                           lev_new[Vars::cons],
                                           lev_new[Vars::xvel],
                                           lev_new[Vars::yvel],
                                           lev_new[Vars::zvel],
                                           n_qstate_moist);
        check_file = "chk";
        check_file = MakeEnsembleCheckpointName(da_iter, n);
        WriteCheckpointFile();
    }
}
