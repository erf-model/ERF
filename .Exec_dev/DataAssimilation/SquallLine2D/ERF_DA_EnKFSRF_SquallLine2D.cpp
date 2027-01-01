#include <vector>
#include <stdexcept>
#include <cassert>
#include <algorithm>
#include <filesystem>
#include <cmath>
#include <string>

#include <ERF.H>
#include <ERF_DataStruct.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_ParmParse.H>
#include "ERF_DA_EnKFSRF.H"

using namespace amrex;
namespace fs = std::filesystem;

// The observation is theta
void
Apply_H (const amrex::MultiFab& x_mf,
         amrex::MultiFab& y_mf,
         const Vector<std::string>& varnames_obs)
{
    // Define y_mf with one component (theta)
    y_mf.define(x_mf.boxArray(),
                x_mf.DistributionMap(),
                varnames_obs.size(),
                x_mf.nGrowVect());

    for (amrex::MFIter mfi(y_mf); mfi.isValid(); ++mfi)
    {
        const amrex::Box& bx = mfi.validbox();

        auto const& x = x_mf.const_array(mfi);
        auto const& y = y_mf.array(mfi);

        amrex::ParallelFor(bx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            y(i,j,k,0) = x(i,j,k,1); // theta
        });
    }
}

void
read_in_observations (const int& da_iter,
                      const Vector<std::string>& varnames_ens,
                      const Vector<std::string>& varnames_obs,
                      MultiFab& y_obs)
{
    const std::string obs_dir = "Observations";

    // Collect all files/directories
    std::vector<std::string> obs_files;

    for (const auto& entry : fs::directory_iterator(obs_dir))
    {
        obs_files.push_back(entry.path().string());
    }

    // Sort alphabetically
    std::sort(obs_files.begin(), obs_files.end());

    // Check bounds
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        da_iter >= 0 && da_iter < obs_files.size(),
        "da_iter exceeds number of observation files");

    // Select file
    const std::string& pf_path = obs_files[da_iter];

    amrex::Print() << "Reading observation file: "
                   << pf_path << "\n";

    PlotFileData pf(pf_path);

    const BoxArray& ba = pf.boxArray(0);
    const DistributionMapping& dm = pf.DistributionMap(0);

    int ncomp = varnames_ens.size();

    MultiFab mf_ens;
    mf_ens.define(ba, dm, ncomp, 0);

    read_plot_file(pf, varnames_ens, mf_ens);

    Apply_H(mf_ens, y_obs, varnames_obs);
}

void compute_R_diag_vals (Vector<Real>& R_diag)
{
    // One observed variable (theta)
    R_diag.resize(1,0.01);

    R_diag[0] = 1.0; // theta
}

// Standard deviation of the initial ensemble perturbation of a plotfile variable, read from
// the inputs (ensemble.ens_pert_std_*). The names are the plotfile variable names.
static Real
get_ens_pert_std (const std::string& varname)
{
    std::string suffix;
    if      (varname == "density")    { suffix = "rho";   }
    else if (varname == "theta")      { suffix = "theta"; }
    else if (varname == "x_velocity") { suffix = "u";     }
    else if (varname == "y_velocity") { suffix = "v";     }
    else if (varname == "z_velocity") { suffix = "w";     }
    else if (varname == "qv")         { suffix = "qv";    }
    else if (varname == "qc")         { suffix = "qc";    }
    else if (varname == "qrain")      { suffix = "qrain"; }
    else {
        Abort("ComputeAndWriteCovarianceField: no initial perturbation is defined for the variable " + varname +
              ". Use one of density, theta, x_velocity, y_velocity, z_velocity, qv, qc, qrain");
    }

    ParmParse pp_ens("ensemble");
    Real sigma = 0.0;
    pp_ens.query(("ens_pert_std_" + suffix).c_str(), sigma);
    return sigma;
}

// Theoretical correlation in one direction between the test cell (index i0) and every cell
// of that direction: C(d) = exp(-d^2/(2 L^2)), with d the distance between the cell centers.
// In a periodic direction the kernel wraps around the domain, so the correlation is the sum
// over the periodic images, normalised to 1 at d = 0. When L is larger than the domain
// width this gives a correlation of about 1 everywhere, i.e. a field uniform in that direction.
static Vector<Real>
compute_theory_correlation_1d (const int n_cells, const int lo, const int i0,
                               const Real dx, const Real L, const bool is_periodic)
{
    Vector<Real> corr(n_cells);
    const Real width = n_cells * dx;
    const int n_images = is_periodic ? static_cast<int>(std::ceil(6.0 * L / width)) + 1 : 0;

    Real norm = 0.0;
    for (int m = -n_images; m <= n_images; ++m) {
        const Real d = m * width;
        norm += std::exp(-d * d / (2.0 * L * L));
    }

    for (int i = 0; i < n_cells; ++i) {
        Real val = 0.0;
        for (int m = -n_images; m <= n_images; ++m) {
            const Real d = (lo + i - i0) * dx + m * width;
            val += std::exp(-d * d / (2.0 * L * L));
        }
        corr[i] = val / norm;
    }
    return corr;
}

// Covariance field of the ensemble with respect to one observation point, for DA cycle da_iter.
//
// For the observation coordinate r0 = ensemble.obs_coord_xyz_for_covar and every cell center r,
// this computes the sample covariance across the ensemble members
//
//   cov(r) = 1/(N-1) * sum_n (a_n(r0) - mean(a(r0))) * (b_n(r) - mean(b(r))),
//
// with a = var1 and b = var2, and the covariance expected from the Gaussian smoothing of the
// initial perturbations,
//
//   cov_theory(r) = sigma_a^2 * exp[-1/2 (dx^2/Lx^2 + dy^2/Ly^2 + dz^2/Lz^2)]   if var1 == var2
//                 = 0                                                           otherwise,
//
// where sigma_a is ensemble.ens_pert_std_* of the variable and Lx, Ly, Lz are
// ensemble.ens_pert_cor_Lx, _Ly, _Lz. The perturbations of different variables are
// independent, which is why the theoretical cross-covariance is zero.
//
// var1 and var2 are plotfile variable names: density, theta, x_velocity, y_velocity,
// z_velocity, qv, qc, qrain. The perturbations are set for theta and not for rhotheta, so
// use theta. The members are read from DA_Cycle_<da_iter>/member_XX/plotfiles/<plotfile>,
// where <plotfile> is the latest plotfile in that directory, the same one the DA uses. At
// initialization that is the plotfile at t = 0 in DA_Cycle_0.
//
// The result is written in the directory of that DA cycle, as the plotfile
// DA_Cycle_<da_iter>/covar_<var1>_<var2>_<plotfile>, with the two components covar_computed
// and covar_theory. The name of the member plotfile is part of the name because DA_Cycle_0
// holds both the ensemble at t = 0 and the ensemble at the end of the first forecast.
//
// covar_theory is the covariance of the initial perturbations. It is the expected value only
// at t = 0; at later times the covariance is set by the model dynamics.
//
// Check of the increment of the ensemble mean (Stage 1). For a single observation of var1 at
// the observation point r0, the increment of the ensemble mean of var2 is exactly
//
//   delta_x(r) = cov(r) * d / (s^2 + R),
//
// where cov(r) is the sample covariance above, d is the innovation at r0, s^2 is the sample
// variance of var1 at r0 and R is the observation error variance of var1. This is compared
// with the increment computed by the DA, the component var2 of Xf' alpha. The two are the
// same quantity computed in two ways, so they have to agree to round-off. They are written as
// the two components mean_update_analytical and mean_update_DA of the plotfile
// DA_Cycle_<da_iter>/plt_mean_update_<var1>_<var2>_<plotfile>. The check needs var1 to be an
// observed variable and the observation set (da.obs_roi_lo, da.obs_roi_hi and the strides) to
// be the single cell that contains r0, and it is skipped with a message otherwise.
//
// Notes on the comparison:
//   - The noise is extended past the non-periodic domain faces before the smoothing, so the
//     theory holds up to those faces.
//   - The sample covariance has a sampling error of about sigma_a^2 sqrt((1+C^2)/(N-1)).
//   - The velocities in the plotfile are averages of the face values to the cell centers,
//     so for them the theory is only approximate.
void
ComputeAndWriteCovarianceField (const int da_iter,
                                const std::string& pf_name,
                                const std::string& var1,
                                const std::string& var2,
                                const Vector<std::string>& varnames_ens,
                                const Vector<std::string>& varnames_obs,
                                const MultiFab& d_vec,
                                const Vector<Real>& R_diag,
                                const ObsMask& obs_mask,
                                const MultiFab& Xf_prime_alpha)
{
    ParmParse pp_ens("ensemble");

    Vector<Real> obs_coord;
    if (!pp_ens.queryarr("obs_coord_xyz_for_covar", obs_coord, 0, AMREX_SPACEDIM)) {
        Print() << "ComputeAndWriteCovarianceField: ensemble.obs_coord_xyz_for_covar is not set. "
                << "Skipping the covariance field of " << var1 << " and " << var2 << std::endl;
        return;
    }

    // Location at which the testing is done. It is read here but not used yet.
    Vector<Real> test_coord;
    pp_ens.queryarr("test_coord_xyz_for_covar", test_coord, 0, AMREX_SPACEDIM);
    amrex::ignore_unused(test_coord);

    int Nens = 1;
    pp_ens.query("n_members", Nens);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(Nens >= 2,
        "ComputeAndWriteCovarianceField: at least 2 ensemble members are needed for a covariance");

    // Correlation lengths: same rule as in SolverChoice::init_params
    Real L_common = -1.0;
    pp_ens.query("ens_pert_cor_L", L_common);
    Real Lx = L_common, Ly = L_common, Lz = L_common;
    pp_ens.query("ens_pert_cor_Lx", Lx);
    pp_ens.query("ens_pert_cor_Ly", Ly);
    pp_ens.query("ens_pert_cor_Lz", Lz);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(Lx > 0.0 && Ly > 0.0 && Lz > 0.0,
        "ComputeAndWriteCovarianceField: ensemble.ens_pert_cor_Lx, _Ly and _Lz have to be greater than 0.0");

    // Variance of the theoretical covariance: the variables are perturbed independently
    const Real sigma1 = get_ens_pert_std(var1);
    const Real sigma2 = get_ens_pert_std(var2);
    const Real amp_theory = (var1 == var2) ? sigma1 * sigma1 : 0.0;

    // ------------------------------------------------------------
    // Geometry from the plotfile of member 0 that the DA of this cycle uses
    // ------------------------------------------------------------
    Box domain;
    Array<Real,AMREX_SPACEDIM> prob_lo, prob_hi, dx;
    {
        const std::string pf_path = "DA_Cycle_" + std::to_string(da_iter) + "/member_"
                                  + Concatenate("", 0, 2) + "/plotfiles/" + pf_name;
        PlotFileData pf(pf_path);
        domain  = pf.probDomain(0);
        prob_lo = pf.probLo();
        prob_hi = pf.probHi();
        dx      = pf.cellSize(0);
    }

    Vector<int> is_periodic(AMREX_SPACEDIM, 0);
    ParmParse pp_geom("geometry");
    pp_geom.queryarr("is_periodic", is_periodic, 0, AMREX_SPACEDIM);

    RealBox real_box(prob_lo.data(), prob_hi.data());
    Geometry geom(domain, &real_box, 0, is_periodic.data());

    // ------------------------------------------------------------
    // Observation cell: the cell that contains the observation coordinate
    // ------------------------------------------------------------
    IntVect iv_obs;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        iv_obs[d] = domain.smallEnd(d)
                   + static_cast<int>(std::floor((obs_coord[d] - prob_lo[d]) / dx[d]));
    }
    if (!domain.contains(iv_obs)) {
        Abort("ComputeAndWriteCovarianceField: ensemble.obs_coord_xyz_for_covar is outside the domain");
    }
    const Box obs_box(iv_obs, iv_obs);

    Print() << "Covariance field of " << var1 << " at the observation point and " << var2 << " at every cell\n"
            << "  DA cycle and plotfile : " << da_iter << " " << pf_name << "\n"
            << "  obs coordinate        : " << obs_coord[0] << " " << obs_coord[1] << " " << obs_coord[2] << "\n"
            << "  obs cell              : " << iv_obs << " with center "
            << prob_lo[0] + (iv_obs[0] - domain.smallEnd(0) + 0.5) * dx[0] << " "
            << prob_lo[1] + (iv_obs[1] - domain.smallEnd(1) + 0.5) * dx[1] << " "
            << prob_lo[2] + (iv_obs[2] - domain.smallEnd(2) + 0.5) * dx[2] << "\n"
            << "  correlation lengths   : " << Lx << " " << Ly << " " << Lz << "\n"
            << "  standard deviations   : " << sigma1 << " (" << var1 << ") " << sigma2 << " (" << var2 << ")\n"
            << "  number of members     : " << Nens << std::endl;
    if (var1 != var2) {
        Print() << "  The two variables are perturbed independently, so the theoretical covariance is zero" << std::endl;
    }

    // ------------------------------------------------------------
    // Accumulate the sums over the members
    //   component 0 of each member MultiFab is var1, component 1 is var2
    // The values of member 0 are subtracted from every member before the sums are formed.
    // The covariance does not change under such a shift, and the sums are then of the size
    // of the perturbations and not of the full fields, which avoids loss of precision.
    // ------------------------------------------------------------
    const Vector<std::string> varnames = {var1, var2};

    MultiFab mf_ref = read_member_multifab(da_iter, 0, pf_name, varnames);
    const Real a_ref = mf_ref.sum(obs_box, 0);

    const BoxArray& ba = mf_ref.boxArray();
    const DistributionMapping& dm = mf_ref.DistributionMap();

    MultiFab sum_b (ba, dm, 1, 0);   // sum_n b_n(r)
    MultiFab sum_ab(ba, dm, 1, 0);   // sum_n a_n(r0) b_n(r)
    sum_b.setVal(0.0);
    sum_ab.setVal(0.0);
    Real sum_a = 0.0;                // sum_n a_n(r0)
    Real sum_aa = 0.0;               // sum_n a_n(r0)^2

    for (int n = 1; n < Nens; ++n) {
        MultiFab mf_n = read_member_multifab(da_iter, n, pf_name, varnames);
        AMREX_ALWAYS_ASSERT(mf_n.boxArray() == ba && mf_n.DistributionMap() == dm);

        const Real a_n = mf_n.sum(obs_box, 0) - a_ref;

        MultiFab::Subtract(mf_n, mf_ref, 1, 1, 1, 0);       // b_n(r) - b_0(r)
        MultiFab::Add     (sum_b,  mf_n, 1, 0, 1, 0);
        MultiFab::Saxpy   (sum_ab, a_n, mf_n, 1, 0, 1, 0);
        sum_a  += a_n;
        sum_aa += a_n * a_n;
    }

    // ------------------------------------------------------------
    // Theoretical correlation, one factor per direction
    // ------------------------------------------------------------
    const Vector<Real> cx_h = compute_theory_correlation_1d(domain.length(0), domain.smallEnd(0), iv_obs[0],
                                                            dx[0], Lx, is_periodic[0] != 0);
    const Vector<Real> cy_h = compute_theory_correlation_1d(domain.length(1), domain.smallEnd(1), iv_obs[1],
                                                            dx[1], Ly, is_periodic[1] != 0);
    const Vector<Real> cz_h = compute_theory_correlation_1d(domain.length(2), domain.smallEnd(2), iv_obs[2],
                                                            dx[2], Lz, is_periodic[2] != 0);

    Gpu::DeviceVector<Real> cx_d(cx_h.size()), cy_d(cy_h.size()), cz_d(cz_h.size());
    Gpu::copy(Gpu::hostToDevice, cx_h.begin(), cx_h.end(), cx_d.begin());
    Gpu::copy(Gpu::hostToDevice, cy_h.begin(), cy_h.end(), cy_d.begin());
    Gpu::copy(Gpu::hostToDevice, cz_h.begin(), cz_h.end(), cz_d.begin());
    const Real* cx = cx_d.data();
    const Real* cy = cy_d.data();
    const Real* cz = cz_d.data();

    // ------------------------------------------------------------
    // Covariance at every cell: component 0 is computed, component 1 is theory
    // ------------------------------------------------------------
    MultiFab mf_covar(ba, dm, 2, 0);

    const int ilo = domain.smallEnd(0);
    const int jlo = domain.smallEnd(1);
    const int klo = domain.smallEnd(2);
    const Real rN = static_cast<Real>(Nens);

    for (MFIter mfi(mf_covar, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        auto const& sb    = sum_b.const_array(mfi);
        auto const& sab   = sum_ab.const_array(mfi);
        auto const& covar = mf_covar.array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Sample covariance between var1 at the obs cell and var2 at this cell
            covar(i,j,k,0) = (sab(i,j,k) - sum_a * sb(i,j,k) / rN) / (rN - 1.0);

            // Covariance expected from the Gaussian smoothing
            covar(i,j,k,1) = amp_theory * cx[i-ilo] * cy[j-jlo] * cz[k-klo];
        });
    }

    const Real covar_at_obs = mf_covar.sum(obs_box, 0);
    Print() << "  computed covariance at the obs cell : " << covar_at_obs << "\n"
            << "  theory covariance at the obs cell   : " << amp_theory << std::endl;

    const std::string covar_pf_name = MakeFullPath("plt_covar_" + var1 + "_" + var2 + "_" + pf_name, da_iter);
    WriteSingleLevelPlotfile(covar_pf_name, mf_covar, {"covar_computed", "covar_theory"}, geom, 0.0, 0);
    Print() << "  wrote the plotfile " << covar_pf_name << std::endl;

    // ------------------------------------------------------------
    // Increment of the ensemble mean for a single observation of var1 at the observation cell
    // ------------------------------------------------------------
    const auto it_obs = std::find(varnames_obs.begin(), varnames_obs.end(), var1);
    const auto it_ens = std::find(varnames_ens.begin(), varnames_ens.end(), var2);

    if (it_obs == varnames_obs.end() || it_ens == varnames_ens.end()) {
        Print() << "  Skipping the check of the mean increment: " << var1 << " has to be an observed variable and "
                << var2 << " a variable of the ensemble state" << std::endl;
        return;
    }
    if (obs_mask.count() != 1 || !obs_mask(iv_obs[0], iv_obs[1], iv_obs[2])) {
        Print() << "  Skipping the check of the mean increment: it holds for a single observation at the obs cell "
                << iv_obs << ", but the observation set has " << obs_mask.count() << " cells in the box "
                << obs_mask.roi << ". Set da.obs_roi_lo and da.obs_roi_hi so that only the center of that cell"
                << " is inside, with the strides equal to 1." << std::endl;
        return;
    }

    const int comp_obs = static_cast<int>(std::distance(varnames_obs.begin(), it_obs));
    const int comp_ens = static_cast<int>(std::distance(varnames_ens.begin(), it_ens));
    AMREX_ALWAYS_ASSERT(comp_obs < d_vec.nComp() && comp_obs < R_diag.size());
    AMREX_ALWAYS_ASSERT(comp_ens < Xf_prime_alpha.nComp());

    // Innovation, sample variance of var1 and observation error variance at the observation cell
    const Real innov  = d_vec.sum(obs_box, comp_obs);
    const Real s2_hat = (sum_aa - sum_a * sum_a / rN) / (rN - 1.0);
    const Real R_obs  = R_diag[comp_obs];
    const Real gain_fac = innov / (s2_hat + R_obs);

    // Component 0: analytical increment. Component 1: increment computed by the DA.
    MultiFab mf_incr(ba, dm, 2, 0);
    MultiFab::Copy(mf_incr, mf_covar, 0, 0, 1, 0);
    mf_incr.mult(gain_fac, 0, 1, 0);
    mf_incr.ParallelCopy(Xf_prime_alpha, comp_ens, 1, 1);

    MultiFab mf_diff(ba, dm, 1, 0);
    MultiFab::Copy(mf_diff, mf_incr, 0, 0, 1, 0);
    MultiFab::Subtract(mf_diff, mf_incr, 1, 0, 1, 0);

    Print() << "Check of the increment of the ensemble mean of " << var2 << " for a single observation of " << var1 << "\n"
            << "  innovation at the obs cell                  : " << innov << "\n"
            << "  sample variance of " << var1 << " at the obs cell  : " << s2_hat << "\n"
            << "  observation error variance R                : " << R_obs << "\n"
            << "  analytical increment at the obs cell        : " << mf_incr.sum(obs_box, 0) << "\n"
            << "  DA increment at the obs cell                : " << mf_incr.sum(obs_box, 1) << "\n"
            << "  max |analytical increment|                  : " << mf_incr.norminf(0) << "\n"
            << "  max |analytical - DA| (round-off expected)  : " << mf_diff.norminf(0) << std::endl;

    const std::string incr_pf_name = MakeFullPath("plt_mean_update_" + var1 + "_" + var2 + "_" + pf_name, da_iter);
    WriteSingleLevelPlotfile(incr_pf_name, mf_incr, {"mean_update_analytical", "mean_update_DA"}, geom, 0.0, 0);
    Print() << "  wrote the plotfile " << incr_pf_name << std::endl;
}
