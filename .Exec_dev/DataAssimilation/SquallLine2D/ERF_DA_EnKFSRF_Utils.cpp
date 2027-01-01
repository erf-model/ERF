#include <ERF.H>
#include <ERF_DataStruct.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Utility.H>
#include <AMReX_ParmParse.H>
#include "ERF_DA_EnKFSRF.H"

#include <vector>
#include <stdexcept>
#include <cassert>
#include <filesystem>
#include <string>

using namespace amrex;
namespace fs = std::filesystem;

// Simple matrix multiplication
Matrix
matrix_multiply(const Matrix& A, const Matrix& B)
{
    int n = A.size();
    Matrix C(n);

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {

            double sum = 0.0;
            for (int k = 0; k < n; ++k) {
                sum += A(i,k) * B(k,j);
            }

            C(i,j) = sum;
        }
    }

    return C;
}

// Print matrix
void matrix_print(const Matrix& A)
{
    int n = A.size();

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            std::cout << A(i,j) << " ";
        }
        std::cout << "\n";
    }
}

void
lapack_testing()
{
 Matrix S(3);
    S(0,0) = 4.0;  S(0,1) = 1.0;  S(0,2) = 1.0;
    S(1,0) = 1.0;  S(1,1) = 3.0;  S(1,2) = 0.5;
    S(2,0) = 1.0;  S(2,1) = 0.5;  S(2,2) = 2.5;

    Matrix Sinv = S.inverse();
    // fill Sinv ...

    Matrix T = Sinv.cholesky_lower();
    Matrix T_trans = T.transpose();

    Matrix T_T_trans = matrix_multiply(T, T_trans);
    if (ParallelDescriptor::IOProcessor()) {
        matrix_print(T_T_trans);
        std::cout << "T*T_trans done" << std::endl;
    }

    if (ParallelDescriptor::IOProcessor()) {
        std::cout  << "Sinv is " << std::endl;
        matrix_print(Sinv);
    }

    Matrix I_mat = matrix_multiply(S, Sinv);
    if (ParallelDescriptor::IOProcessor()) {
        std::cout << "Checking S*Sinv " << std::endl;
        matrix_print(I_mat);
    }
}

std::vector<std::string>
get_plotfile_list(const int da_iter)
{
    const std::string da_dir = "DA_Cycle_" + std::to_string(da_iter) + "/";

    std::vector<std::string> pltfiles;
    const std::string member_prefix = da_dir + "member_";

    std::string pf_dir = member_prefix + "00/plotfiles";

    if (!fs::exists(pf_dir)) {
        Abort("Plotfile directory not found: " + pf_dir);
    }

    for (const auto& entry : fs::directory_iterator(pf_dir)) {
        if (entry.is_directory()) {
            std::string name = entry.path().filename().string();
            if (name.rfind("plt", 0) == 0) {  // starts with "plt"
                pltfiles.push_back(name);
            }
        }
    }

    std::sort(pltfiles.begin(), pltfiles.end());
    return pltfiles;
}

// Reads the plotfile data into cell cenetred multifab
// Does not fill ghost cells
void
read_plot_file(PlotFileData& pf,
               const std::vector<std::string> varnames_ens,
               MultiFab& mf)
{
    // ------------------------------------------------------------
    // Open plotfile
    // ------------------------------------------------------------
    const std::vector<std::string>& var_names_pf = pf.varNames();

    // ------------------------------------------------------------
    // Validate requested variables
    // ------------------------------------------------------------
    for (auto const& v : varnames_ens) {
        bool found = false;
        for (auto const& vpf : var_names_pf) {
            if (v == vpf) {
                found = true;
                break;
            }
        }
        if (!found) {
            Abort("read_plot_file: invalid variable name: " + v);
        }
    }

    // ------------------------------------------------------------
    // Define destination MultiFab (single level only)
    // ------------------------------------------------------------
    const int level = 0;

    BoxArray ba = pf.boxArray(level);
    DistributionMapping dm(ba);

    int ncomp = varnames_ens.size();

    mf.define(ba, dm, ncomp, 0);

    // ------------------------------------------------------------
    // Copy plotfile data → mf
    // ------------------------------------------------------------
    for (int comp = 0; comp < ncomp; ++comp)
    {
        const MultiFab& src = pf.get(level, varnames_ens[comp]);
        MultiFab::Copy(mf, src, 0, comp, 1, 0);
    }
}

MultiFab
read_member_multifab(const int da_iter,
                     const int n,
                     const std::string& pf_name,
                     const Vector<std::string>& varnames_ens)
{

    const std::string da_dir = "DA_Cycle_" + std::to_string(da_iter) + "/";

    const std::string member_prefix = da_dir + "member_";
    std::string member_dir = member_prefix + Concatenate("", n, 2);
    std::string pf_path = member_dir + "/plotfiles/" + pf_name;

    PlotFileData pf(pf_path);

    const BoxArray& ba = pf.boxArray(0);
    const DistributionMapping& dm = pf.DistributionMap(0);
    int ncomp = varnames_ens.size();

    MultiFab mf(ba, dm, ncomp, 0);

    read_plot_file(pf, varnames_ens, mf);

    return mf;
}

MultiFab
compute_ensemble_mean(const int da_iter,
                      const int Nens,
                      const std::string& pf_name,
                      const Vector<std::string>& varnames_ens)
{
    MultiFab mf_mean;
    bool initialized = false;

    for (int n = 0; n < Nens; ++n)
    {
        std::cout << "Reading ensembles for compute_ensemble_mean = " << n << std::endl;
        MultiFab mf_tmp = read_member_multifab(da_iter, n, pf_name, varnames_ens);

        if (!initialized) {
            mf_mean.define(mf_tmp.boxArray(),
                           mf_tmp.DistributionMap(),
                           mf_tmp.nComp(),
                           mf_tmp.nGrow());
            mf_mean.setVal(0.0);
            initialized = true;
        }

        MultiFab::Add(mf_mean, mf_tmp, 0, 0, mf_tmp.nComp(), mf_tmp.nGrow());
    }

    mf_mean.mult(1.0 / Real(Nens));
    return mf_mean;
}

void
compute_d_vec (const MultiFab& y_obs,
               const MultiFab& mean_H_xf,
               MultiFab& d_vec)
{
    AMREX_ALWAYS_ASSERT(y_obs.boxArray() == mean_H_xf.boxArray());
    AMREX_ALWAYS_ASSERT(y_obs.DistributionMap() == mean_H_xf.DistributionMap());
    AMREX_ALWAYS_ASSERT(y_obs.nComp() == mean_H_xf.nComp());
    AMREX_ALWAYS_ASSERT(y_obs.nGrowVect() == mean_H_xf.nGrowVect());

    d_vec.define(y_obs.boxArray(),
                 y_obs.DistributionMap(),
                 y_obs.nComp(),
                 y_obs.nGrowVect());

    MultiFab::Copy(d_vec,
                   y_obs,
                   0, 0,
                   y_obs.nComp(),
                   y_obs.nGrowVect());

    MultiFab::Subtract(d_vec,
                       mean_H_xf,
                       0, 0,
                       y_obs.nComp(),
                       y_obs.nGrowVect());
}

ObsMask
get_obs_mask (const Geometry& geom, int n_obs_fields)
{
    const Box&  domain = geom.Domain();
    const Real* plo    = geom.ProbLo();
    const Real* phi    = geom.ProbHi();
    const Real* dx     = geom.CellSize();

    Vector<Real> roi_lo(plo, plo + AMREX_SPACEDIM);
    Vector<Real> roi_hi(phi, phi + AMREX_SPACEDIM);

    ParmParse pp("da");
    pp.queryarr("obs_roi_lo", roi_lo, 0, AMREX_SPACEDIM);
    pp.queryarr("obs_roi_hi", roi_hi, 0, AMREX_SPACEDIM);

    // A cell is inside iff its center x_c = plo + (i+0.5)*dx lies in [lo, hi]
    IntVect ilo, ihi;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(roi_lo[d] <= roi_hi[d],
                                         "da.obs_roi_lo must be <= da.obs_roi_hi in every direction");
        ilo[d] = static_cast<int>(std::ceil ((roi_lo[d] - plo[d]) / dx[d] - 0.5_rt));
        ihi[d] = static_cast<int>(std::floor((roi_hi[d] - plo[d]) / dx[d] - 0.5_rt));
        ilo[d] = std::max(ilo[d], domain.smallEnd(d));
        ihi[d] = std::min(ihi[d], domain.bigEnd(d));
    }

    // Strides inside the box, counted from the box lower corner
    int stride_x = 1, stride_y = 1, stride_z = 1;
    pp.query("roi_stride_x", stride_x);
    pp.query("roi_stride_y", stride_y);
    pp.query("roi_stride_z", stride_z);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(stride_x >= 1 && stride_y >= 1 && stride_z >= 1,
                                     "da.roi_stride_x/y/z must be >= 1");

    ObsMask mask;
    mask.roi    = Box(ilo, ihi);
    mask.stride = IntVect(stride_x, stride_y, stride_z);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(mask.roi.ok(),
        "Observation region of interest (da.obs_roi_lo/hi) contains no cell centers");

    const Long ncells = mask.count();
    Print() << "Observation region of interest:\n";
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        Print() << "    dir " << d << ": requested [" << roi_lo[d] << ", " << roi_hi[d] << "]"
                << ", cell centers [" << plo[d] + (ilo[d] + 0.5_rt) * dx[d] << ", "
                << plo[d] + (ihi[d] + 0.5_rt) * dx[d] << "]"
                << ", index [" << ilo[d] << ", " << ihi[d] << "]"
                << " (" << ihi[d] - ilo[d] + 1 << " of " << domain.length(d) << " cells)"
                << ", stride " << mask.stride[d]
                << " -> " << mask.count_dir(d) << " observed\n";
    }
    Print() << "    observed cells = " << ncells
            << ", m = " << ncells << " x " << n_obs_fields << " = " << ncells * n_obs_fields
            << std::endl;

    return mask;
}

// d' = R^{-1} d at observed cells; zero elsewhere (unobserved cells get zero weight)
void
compute_d_prime_vec(MultiFab& d_prime_vec,
                    const MultiFab& d_vec,
                    const Vector<Real>& R_diag,
                    const ObsMask& obs_mask)
{
    AMREX_ALWAYS_ASSERT(d_vec.nComp() == R_diag.size());

    const int ncomp = d_vec.nComp();

    d_prime_vec.define(d_vec.boxArray(),
                       d_vec.DistributionMap(),
                       ncomp,
                       d_vec.nGrowVect());

    Gpu::DeviceVector<Real> R_diag_d(R_diag.size());
    Gpu::copy(Gpu::hostToDevice, R_diag.begin(), R_diag.end(), R_diag_d.begin());
    const Real* R_diag_d_ptr = R_diag_d.data();

    for (MFIter mfi(d_vec, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<const Real> d_arr = d_vec.const_array(mfi);
        const Array4<Real> dp_arr = d_prime_vec.array(mfi);

        ParallelFor(bx, ncomp,
                            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
        {
            dp_arr(i,j,k,n) = obs_mask(i,j,k) ? d_arr(i,j,k,n) / R_diag_d_ptr[n] : 0.0_rt;
        });
    }
}

void
compute_mean_H_xf (const int da_iter,
                   MultiFab& mean_H_xf,
                   const int Nens,
                   const std::string& last_pf_name,
                   const Vector<std::string>& varnames_ens,
                   const Vector<std::string>& varnames_obs)
{

    for (int n = 0; n < Nens; ++n)
    {
        MultiFab xf_i = read_member_multifab(da_iter, n, last_pf_name, varnames_ens);
        if (n==0) {
            mean_H_xf.define(xf_i.boxArray(),
                             xf_i.DistributionMap(),
                             varnames_obs.size(),
                             xf_i.nGrow());
            mean_H_xf.setVal(0.0);
        }

        MultiFab H_xf_i;

        Apply_H(xf_i, H_xf_i, varnames_obs);

        if(n==0){
            MultiFab sum_H_xf_i(H_xf_i.boxArray(), H_xf_i.DistributionMap(), H_xf_i.nComp(), H_xf_i.nGrow());
        }

        MultiFab::Add(mean_H_xf, H_xf_i, 0, 0, H_xf_i.nComp(), H_xf_i.nGrow());
    }

    mean_H_xf.mult(1.0 / Nens);
}

Real
Compute_yf_prime_i_T_Rinv_yf_prime_j(const MultiFab& Yi,
                                   const MultiFab& Yj,
                                   const Vector<Real>& R_diag,
                                   const ObsMask& obs_mask)
{
    const int ncomp = Yi.nComp();

    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);

    using ReduceTuple = typename decltype(reduce_data)::Type;

    Gpu::DeviceVector<Real> R_diag_d(R_diag.size());
    Gpu::copy(Gpu::hostToDevice, R_diag.begin(), R_diag.end(), R_diag_d.begin());
    const Real* R_diag_d_ptr = R_diag_d.data();

    for (MFIter mfi(Yi, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        auto const& yi = Yi.const_array(mfi);
        auto const& yj = Yj.const_array(mfi);

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            Real local = 0.0;

            // Only observed cells contribute
            if (obs_mask(i,j,k)) {
                for (int n = 0; n < ncomp; ++n) {
                    local += yi(i,j,k,n) * yj(i,j,k,n)/R_diag_d_ptr[n];
                }
            }

            return {local};
        });
    }

    ReduceTuple hv = reduce_data.value();
    Real result = get<0>(hv);

    ParallelDescriptor::ReduceRealSum(result);

    return result;
}

void
compute_yf_prime (const int da_iter,
                  const int i,
                  const std::string& last_pf_name,
                  const Vector<std::string>& varnames_ens,
                  const Vector<std::string>& varnames_obs,
                  const MultiFab& mean_H_xf,
                  MultiFab& yf_prime_i)
{
    // Read ensemble member
    MultiFab xf_i = read_member_multifab(da_iter, i, last_pf_name, varnames_ens);

    // Apply observation operator
    MultiFab H_xf_i;
    Apply_H(xf_i, H_xf_i, varnames_obs);

    // Allocate output
    yf_prime_i.define(H_xf_i.boxArray(),
                      H_xf_i.DistributionMap(),
                      H_xf_i.nComp(),
                      H_xf_i.nGrow());

    // y'_i = H(xf_i) - mean(H(xf))
    MultiFab::Copy(yf_prime_i,
                   H_xf_i,
                   0, 0,
                   H_xf_i.nComp(),
                   H_xf_i.nGrow());

    MultiFab::Subtract(yf_prime_i,
                       mean_H_xf,
                       0, 0,
                       H_xf_i.nComp(),
                       H_xf_i.nGrow());
}

void
compute_S_matrix(const int da_iter,
                 Matrix& S,
                 const int& Nens,
                 const MultiFab& mean_H_xf,
                 const Vector<Real>& R_diag,
                 const ObsMask& obs_mask,
                 const std::string& last_pf_name,
                 const Vector<std::string>& varnames_ens,
                 const Vector<std::string>& varnames_obs)
{
    for (int i = 0; i < Nens; ++i) {
        std::cout << "Doing S matrix ensemble " << i << "\n";
        MultiFab yf_prime_i;
        compute_yf_prime(da_iter, i, last_pf_name, varnames_ens, varnames_obs, mean_H_xf, yf_prime_i);

        for (int j = 0; j < Nens; ++j) {
            MultiFab yf_prime_j;
            compute_yf_prime(da_iter, j, last_pf_name, varnames_ens, varnames_obs, mean_H_xf, yf_prime_j);
            Real val = Compute_yf_prime_i_T_Rinv_yf_prime_j(yf_prime_i, yf_prime_j, R_diag, obs_mask);
            S(i,j) = val/(Nens-1);
            if(i==j) {
                S(i,j) = 1.0 + S(i,j);
            }
        }
    }
}

Real
compute_yf_prime_T_d_prime_vec (const MultiFab& yf_prime,
                                const MultiFab& d_prime_vec)
{
    AMREX_ALWAYS_ASSERT(yf_prime.nComp() ==
                        d_prime_vec.nComp());

    const int ncomp = yf_prime.nComp();

    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);

    using ReduceTuple =
        typename decltype(reduce_data)::Type;

    for (MFIter mfi(yf_prime, TilingIfNotGPU());
         mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        auto const& yf_arr =
            yf_prime.const_array(mfi);

        auto const& d_arr =
            d_prime_vec.const_array(mfi);

        reduce_op.eval(
        bx,
        reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
            -> ReduceTuple
        {
            Real local = 0.0;

            for (int n = 0; n < ncomp; ++n)
            {
                local +=
                    yf_arr(i,j,k,n) *
                    d_arr(i,j,k,n);
            }

            return {local};
        });
    }

    ReduceTuple hv = reduce_data.value();

    Real r = get<0>(hv);

    // Global MPI reduction
    ParallelDescriptor::ReduceRealSum(r);

    return r;
}

void
compute_r_vec (const int da_iter,
               int Nens,
               const std::string& last_pf_name,
               const Vector<std::string>& varnames_ens,
               const Vector<std::string>& varnames_obs,
               const MultiFab& mean_H_xf,
               const MultiFab& d_prime_vec,
               Vector<Real>& r_vec)
{
    r_vec.resize(Nens);

    for (int i = 0; i < Nens; ++i)
    {
        MultiFab yf_prime_i;

        compute_yf_prime(da_iter, i, last_pf_name, varnames_ens, varnames_obs, mean_H_xf, yf_prime_i);

        r_vec[i] = compute_yf_prime_T_d_prime_vec(yf_prime_i, d_prime_vec);
    }
}


void
compute_alpha_vec (const int& Nens,
                   const Matrix& S,
                   const Vector<Real>& r_vec,
                   Vector<Real>& alpha_vec)
{
    AMREX_ALWAYS_ASSERT(r_vec.size() == Nens);

    Matrix Sinv = S.inverse();

    alpha_vec.resize(Nens, 0.0);

    const Real fac = 1.0_rt / static_cast<Real>(Nens - 1);

    for (int i = 0; i < Nens; ++i)
    {
        Real sum = 0.0_rt;

        for (int j = 0; j < Nens; ++j)
        {
            sum += Sinv(i,j) * r_vec[j];
        }

        alpha_vec[i] = fac * sum;
    }
}

// Perform a matrix time a small vector multiply as a summation of
// column-vector element multiply

void
compute_Xf_prime_times_vector (const int da_iter,
                               const int Nens,
                               const std::string& last_pf_name,
                               const Vector<std::string>& varnames_ens,
                               const MultiFab& xf_bar,
                               const Vector<Real>& vec_in,
                               MultiFab& result)
{
    AMREX_ALWAYS_ASSERT(vec_in.size() == Nens);

    // Read first member to define result
    MultiFab xf_0 =
        read_member_multifab(da_iter,
                             0,
                             last_pf_name,
                             varnames_ens);

    result.define(xf_0.boxArray(),
                  xf_0.DistributionMap(),
                  xf_0.nComp(),
                  xf_0.nGrow());

    result.setVal(0.0);

    for (int n = 0; n < Nens; ++n)
    {
        MultiFab xf_n = read_member_multifab(da_iter, n, last_pf_name, varnames_ens);

        AMREX_ALWAYS_ASSERT(xf_n.boxArray() == result.boxArray());
        AMREX_ALWAYS_ASSERT(xf_n.DistributionMap() == result.DistributionMap());
        AMREX_ALWAYS_ASSERT(xf_n.ixType() == result.ixType());

        AMREX_ALWAYS_ASSERT(xf_bar.boxArray() == result.boxArray());
        AMREX_ALWAYS_ASSERT(xf_bar.DistributionMap() == result.DistributionMap());

        // xf_n_prime = xf_n - xf_bar
        MultiFab xf_n_prime(xf_n.boxArray(),
                            xf_n.DistributionMap(),
                            xf_n.nComp(),
                            xf_n.nGrow());

        MultiFab::Copy(xf_n_prime,
                       xf_n,
                       0, 0,
                       xf_n.nComp(),
                       xf_n.nGrow());

        MultiFab::Subtract(xf_n_prime,
                           xf_bar,
                           0, 0,
                           xf_n.nComp(),
                           xf_n.nGrow());

        // result += vec_in[n] * xf_n_prime
        MultiFab::Saxpy(result,
                        vec_in[n],
                        xf_n_prime,
                        0, 0,
                        xf_n.nComp(),
                        xf_n.nGrow());
    }
}

void
add_multifabs (const MultiFab& xf_bar,
              const MultiFab& Xf_prime_alpha,
              MultiFab& result)
{
    result.define(
        xf_bar.boxArray(),
        xf_bar.DistributionMap(),
        xf_bar.nComp(),
        xf_bar.nGrowVect()
    );
    result.setVal(0.0);
    MultiFab::Copy(result, xf_bar, 0, 0, xf_bar.nComp(), 0);

    MultiFab::Add(result, Xf_prime_alpha,
                  0, 0, Xf_prime_alpha.nComp(), 0);
}

void
compute_T_matrix (const Matrix& S_mat,
                  Matrix& T_mat)
{
    // T = S^{-1/2} (symmetric square root), so that T*T^T = S^{-1} and T*1 = 1.
    // A Cholesky factor of S^{-1} also gives T*T^T = S^{-1} but does not
    // preserve the zero-mean property of the analysis perturbations.
    T_mat = S_mat.inverse_sqrt_symmetric();

    // Sanity check: T*1 should equal 1 (S*1 = 1 because Y'*1 = 0)
    const int n = T_mat.size();
    Real max_dev = 0.0;
    for (int i = 0; i < n; ++i) {
        Real row_sum = 0.0;
        for (int j = 0; j < n; ++j) {
            row_sum += T_mat(i,j);
        }
        max_dev = std::max(max_dev, std::abs(row_sum - 1.0));
    }
    Print() << "compute_T_matrix: max |T*1 - 1| = " << max_dev << std::endl;
}


void
update_ensemble (const int da_iter,
                 const int Nens,
                 const std::string& last_pf_name,
                 const Vector<std::string>& varnames_ens,
                 const MultiFab& xf_bar,
                 const Matrix& T,
                 const int& n,
                 MultiFab& result)
{
    Vector<Real> T_colvec(Nens);
    for (int i = 0; i < Nens; ++i) {
        T_colvec[i] = T(i,n);
    }
    compute_Xf_prime_times_vector(da_iter, Nens, last_pf_name, varnames_ens, xf_bar, T_colvec, result);
}

void
ERF::SetDirsForPlotfilesAndCheckpointsForDA (const int da_iter,
                                             const int ens_no)
{
    // --------------------------------------------------------
    // Set up cycle- and member-specific output directories
    // --------------------------------------------------------
    std::stringstream cycle_ss;
    cycle_ss << "DA_Cycle_" << da_iter;
    std::string cycle_dir = cycle_ss.str();

    std::stringstream member_ss;
    member_ss << "member_" << std::setw(2) << std::setfill('0') << ens_no;
    std::string member_dir = cycle_dir + "/" + member_ss.str();

    if (ParallelDescriptor::IOProcessor())
    {
        fs::create_directories(member_dir + "/plotfiles");
        fs::create_directories(member_dir + "/chkfiles");
        fs::create_directories(member_dir + "/pertfiles");
    }

    ParallelDescriptor::Barrier();

    // Set file prefixes under the specific cycle and member path
    check_file   = member_dir + "/chkfiles/chk";
    plot3d_file_1 = member_dir + "/plotfiles/plt";
}
// da_iter : DA iteration number
// ens_no  : Ensemble number

std::string
MakeEnsembleCheckpointName (int da_iter, int ens_no)
{
    // Create CheckpointAfterDA if needed
    const std::string da_dir = "DA_Cycle_" + std::to_string(da_iter) + "/";
    fs::create_directories(da_dir);

    const std::string chk_after_da_dir = da_dir + "CheckpointAfterDA";

    // Create DA_Cycle_<da_iter>/CheckpointAfterDA
    fs::create_directories(chk_after_da_dir);

    std::ostringstream chk_name;
    chk_name << chk_after_da_dir
             << "/chk_"
             << std::setw(2) << std::setfill('0') << ens_no
             << "_";

    return chk_name.str();
}

void
ERF::GetEnsembleCheckpointName (int da_iter, int ens_no)
{
    // Create CheckpointAfterDA if needed
    const std::string da_dir = "DA_Cycle_" + std::to_string(da_iter) + "/";
    fs::create_directories(da_dir);

    // Create CheckpointAfterDA/DA_Cycle_<da_iter>
    const std::string chk_after_da_dir = da_dir + "CheckpointAfterDA";
    fs::create_directories(chk_after_da_dir);

    std::ostringstream chk_name;
    chk_name << chk_after_da_dir
             << "/chk_"
             << std::setw(2) << std::setfill('0') << ens_no
             << "_" <<  "00000";

    restart_chkfile = chk_name.str();
}

std::string
MakeFullPath (const std::string& filename, const int da_iter)
{
    std::stringstream ss;
    ss << "DA_Cycle_" << da_iter << "/" << filename;
    return ss.str();
}

// RMS of the innovation d over the observation set (observed cells, all fields)
void WriteInnovationRMS(const MultiFab& dvec,
                        const ObsMask& obs_mask,
                        const std::string& filename,
                        int da_iter)
{
    Real sum_sq = 0.0;
    long count = 0;

    for (MFIter mfi(dvec); mfi.isValid(); ++mfi)
    {
        const auto& arr = dvec.const_array(mfi);
        const auto& box = mfi.validbox();

        for (int n = 0; n < dvec.nComp(); ++n)
        {
            ReduceOps<ReduceOpSum> reduce_op;
            ReduceData<Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

            reduce_op.eval(box, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                -> ReduceTuple
                {
                    const Real val = obs_mask(i, j, k) ? arr(i, j, k, n) : 0.0_rt;
                    return {val * val};
                });

            sum_sq += get<0>(reduce_data.value());
        }

        count += static_cast<long>(obs_mask.count(box)) * dvec.nComp();
    }

    // Global reductions across MPI ranks
    ParallelDescriptor::ReduceRealSum(sum_sq);
    ParallelDescriptor::ReduceLongSum(count);

    if (ParallelDescriptor::IOProcessor())
    {
        const Real rms =
            (count > 0) ? std::sqrt(sum_sq / count) : 0.0;

        std::ofstream out(filename, std::ios::app);
        out << da_iter << " "
            << std::setprecision(16) << rms << '\n';
    }
}

