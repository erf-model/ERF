/**
 * \file ERF_InitForEnsemble.cpp
 */

#include <ERF.H>
#include <ERF_TileNoZ.H>
#include <AMReX_PlotFileUtil.H>
#include <filesystem>

using namespace amrex;
namespace fs = std::filesystem;

void ApplyNeumannBCs (const Geometry& geom, MultiFab& mf_cc);

/**
 * Create a cell-centered MultiFab of random perturbations for one AMR level.
 *
 * @param lev Integer specifying the current level
 * @param mf_cc_pert MultiFab filled with random perturbation components
 */
void
ERF::create_random_perturbations (const int lev,
                                  MultiFab& mf_cc_pert)
{
    const MultiFab& src = vars_new[lev][Vars::cons];

    int ncomp = 8;
    mf_cc_pert.define(src.boxArray(), src.DistributionMap(),
                      ncomp, src.nGrow());

    // Loop over cell-centered boxes
    for (MFIter mfi(mf_cc_pert, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        auto const& pert_arr = mf_cc_pert.array(mfi);

        // Loop over all 5 components
        amrex::ParallelForRNG(bx, ncomp,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n,
                             const amrex::RandomEngine& engine) noexcept
        {
            pert_arr(i,j,k,n) = amrex::Real(2.0) * amrex::Random(engine) - amrex::Real(1.0);
        });
    }
}

/**
 * Apply 3D Gaussian smoothing to cell-centered perturbations, with a correlation length per direction.
 *
 * @param lev Integer specifying the current level
 * @param mf_cc_pert MultiFab containing perturbations to smooth in place
 */

void
ERF::apply_gaussian_smoothing_to_perturbations (const int lev, MultiFab& mf_cc_pert)
{
    const Geometry& gm = geom[lev];
    const Real dx = gm.CellSize(0);
    const Real dy = gm.CellSize(1);
    const Real dz = gm.CellSize(2);

    // The inputs give the correlation length L of the perturbation in each direction, i.e. the
    // covariance is exp(-d^2/(2 L^2)). The covariance of smoothed white noise is the kernel
    // convolved with itself, which is wider than the kernel by sqrt(2), so the standard
    // deviation of the Gaussian kernel is L/sqrt(2).
    const Real sigma_x = solverChoice.ens_pert_cor_Lx / std::sqrt(Real(2.0));
    const Real sigma_y = solverChoice.ens_pert_cor_Ly / std::sqrt(Real(2.0));
    const Real sigma_z = solverChoice.ens_pert_cor_Lz / std::sqrt(Real(2.0));

    const int rx = static_cast<int>(std::ceil(3.0 * sigma_x / dx));
    const int ry = static_cast<int>(std::ceil(3.0 * sigma_y / dy));
    const int rz = static_cast<int>(std::ceil(3.0 * sigma_z / dz));

    const int ncomp = mf_cc_pert.nComp();

    // 1. Build 1D Gaussian weight vectors on host
    auto compute_1d_weights = [](int r, Real d, Real sig) {
        Vector<Real> w(2*r + 1);
        Real sum = 0.0;
        for (int m = -r; m <= r; ++m) {
            Real val = std::exp(-(m * m * d * d) / (2.0 * sig * sig));
            w[m + r] = val;
            sum += val;
        }
        for (auto& v : w) v /= sum;
        return w;
    };

    Vector<Real> wx_h = compute_1d_weights(rx, dx, sigma_x);
    Vector<Real> wy_h = compute_1d_weights(ry, dy, sigma_y);
    Vector<Real> wz_h = compute_1d_weights(rz, dz, sigma_z);

    Gpu::DeviceVector<Real> wx_d(wx_h.size()), wy_d(wy_h.size()), wz_d(wz_h.size());
    Gpu::copy(Gpu::hostToDevice, wx_h.begin(), wx_h.end(), wx_d.begin());
    Gpu::copy(Gpu::hostToDevice, wy_h.begin(), wy_h.end(), wy_d.begin());
    Gpu::copy(Gpu::hostToDevice, wz_h.begin(), wz_h.end(), wz_d.begin());

    Real const* wx = wx_d.data();
    Real const* wy = wy_d.data();
    Real const* wz = wz_d.data();

    // The smoothing needs noise up to rx, ry or rz cells past the domain.  In a periodic
    // direction that is the periodic image.  Past a non-periodic domain face there is no data,
    // so the noise is extended there with independent random numbers of the same distribution:
    // the smoothing is done on the domain grown by the stencil half-width in the non-periodic
    // directions, and only the part inside the domain is kept.  The smoothed perturbations then
    // have the same variance and the same Gaussian covariance at a domain face as in the
    // interior.  (Extending the noise at the face with zero gradient instead gives the cell at
    // the face a large part of the kernel weight, and the variance near the face grows by
    // several times.)
    const Box& domain = gm.Domain();
    Box domain_ext = domain;
    if (!gm.isPeriodic(0)) { domain_ext.grow(0, rx); }
    if (!gm.isPeriodic(1)) { domain_ext.grow(1, ry); }
    if (!gm.isPeriodic(2)) { domain_ext.grow(2, rz); }

    BoxArray ba_ext(domain_ext);
    ba_ext.maxSize(maxGridSize(lev));
    DistributionMapping dm_ext(ba_ext);

    // The periodic directions are not grown, so the periodicity of the domain is also the
    // periodicity of the grown domain.
    const Periodicity period = gm.periodicity();

    IntVect ngrow(AMREX_D_DECL(rx, ry, rz));
    MultiFab mf_ext(ba_ext, dm_ext, ncomp, 0);
    MultiFab mf_tmp(ba_ext, dm_ext, ncomp, ngrow);

    // Noise on the grown domain: same distribution as in create_random_perturbations.  Inside
    // the domain it is then replaced by the noise that was passed in.
    for (MFIter mfi(mf_ext, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& ext_arr = mf_ext.array(mfi);
        ParallelForRNG(bx, ncomp,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, const RandomEngine& engine) noexcept
        {
            ext_arr(i,j,k,n) = Real(2.0) * Random(engine) - Real(1.0);
        });
    }
    mf_ext.ParallelCopy(mf_cc_pert, 0, 0, ncomp);

    // Temp MultiFab for separable intermediate states.  Each pass reads up to rx, ry or rz
    // cells past the box.  Cells past a non-periodic face of the grown domain are set to zero:
    // they only enter the result in the cells outside the domain, which are not kept.
    auto fill_tmp = [&] () {
        mf_tmp.setVal(zero);
        MultiFab::Copy(mf_tmp, mf_ext, 0, 0, ncomp, 0);
        mf_tmp.FillBoundary(period);
    };

    // --- Pass 1: X Direction ---
    fill_tmp();
    for (MFIter mfi(mf_ext, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& in  = mf_tmp.const_array(mfi);
        auto const& out = mf_ext.array(mfi);
        ParallelFor(bx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept {
            Real sum = 0.0;
            for (int m = -rx; m <= rx; ++m) {
                sum += wx[m + rx] * in(i + m, j, k, n);
            }
            out(i, j, k, n) = sum;
        });
    }

    // --- Pass 2: Y Direction ---
    fill_tmp();
    for (MFIter mfi(mf_ext, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& in  = mf_tmp.const_array(mfi);
        auto const& out = mf_ext.array(mfi);
        ParallelFor(bx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept {
            Real sum = 0.0;
            for (int nn = -ry; nn <= ry; ++nn) {
                sum += wy[nn + ry] * in(i, j + nn, k, n);
            }
            out(i, j, k, n) = sum;
        });
    }

    // --- Pass 3: Z Direction ---
    fill_tmp();
    for (MFIter mfi(mf_ext, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& in  = mf_tmp.const_array(mfi);
        auto const& out = mf_ext.array(mfi);
        ParallelFor(bx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept {
            Real sum = 0.0;
            for (int p = -rz; p <= rz; ++p) {
                sum += wz[p + rz] * in(i, j, k + p, n);
            }
            out(i, j, k, n) = sum;
        });
    }

    // Keep the part inside the domain
    mf_cc_pert.ParallelCopy(mf_ext, 0, 0, ncomp);

    // Normalize to unit variance with a constant known from the weights alone, and not with
    // the RMS of this realization.  Smoothing independent noise of variance s^2 leaves the
    // variance s^2 * sum(wx^2) * sum(wy^2) * sum(wz^2); s^2 = 1/3 for the uniform noise on
    // [-1,1] of create_random_perturbations.  Because the noise is extended past the
    // non-periodic domain faces, this holds in every cell of the domain.
    auto sum_sq_weights = [&gm] (const Vector<Real>& w, int dir) {
        const int nw    = static_cast<int>(w.size());
        const int ncell = gm.Domain().length(dir);
        Real sumsq = zero;
        if (gm.isPeriodic(dir) && nw > ncell) {
            // The stencil is wider than the periodic domain, so it wraps around and several
            // weights multiply the same cell: add those weights before squaring.
            Vector<Real> w_wrapped(ncell, zero);
            for (int m = 0; m < nw; ++m) {
                w_wrapped[m % ncell] += w[m];
            }
            for (const auto& v : w_wrapped) { sumsq += v * v; }
        } else {
            for (const auto& v : w) { sumsq += v * v; }
        }
        return sumsq;
    };

    const Real noise_variance    = third;
    const Real smoothed_variance = noise_variance * sum_sq_weights(wx_h, 0)
                                                  * sum_sq_weights(wy_h, 1)
                                                  * sum_sq_weights(wz_h, 2);

    mf_cc_pert.mult(one / std::sqrt(smoothed_variance), 0, ncomp, 0);
}

/**
 * Fill periodic ghost cells and apply first-order extrapolation at boundaries.
 *
 * @param geom Geometry defining domain bounds and periodicity
 * @param mf_cc Cell-centered MultiFab whose ghost cells are filled in place
 */
void ApplyNeumannBCs (const Geometry& geom,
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

    const bool periodic_x = geom.isPeriodic(0);
    const bool periodic_y = geom.isPeriodic(1);
    const bool periodic_z = geom.isPeriodic(2);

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

             if (!periodic_x) {
                ii = amrex::max(domain.smallEnd(0),
                                amrex::min(i, domain.bigEnd(0)));
            }

            if (!periodic_y) {
                jj = amrex::max(domain.smallEnd(1),
                                amrex::min(j, domain.bigEnd(1)));
            }

            if (!periodic_z) {
                kk = amrex::max(domain.smallEnd(2),
                                amrex::min(k, domain.bigEnd(2)));
            }

            arr(i,j,k,n) = arr(ii,jj,kk,n);
        });
    }
}


/**
 * Read binary custom ensemble background data into host vectors.
 *
 * @param filename_custom Path to the custom binary data file
 * @param nx Number of cells in the x-direction read from the file
 * @param ny Number of cells in the y-direction read from the file
 * @param nz Number of cells in the z-direction read from the file
 * @param ng Number of ghost cells read from the file
 * @param ncomp Number of stored components read from the file
 * @param problo_ext Physical lower bounds read from the file
 * @param probhi_ext Physical upper bounds read from the file
 * @param data_rho Density values read from the file
 * @param data_theta Potential temperature values read from the file
 * @param data_xvel x-velocity values read from the file
 * @param data_yvel y-velocity values read from the file
 * @param data_zvel z-velocity values read from the file
 * @param data_qv Water vapor values read from the file
 * @param data_qc Cloud water values read from the file
 * @param data_qrain Rain water values read from the file
 */
void
ReadCustomDataFile (const std::string& filename_custom,
                        int& nx, int& ny, int& nz,
                        int& ng, int& ncomp,
                        std::array<Real,3>& problo_ext,
                        std::array<Real,3>& probhi_ext,
                        Vector<Real>& data_rho,
                        Vector<Real>& data_theta,
                        Vector<Real>& data_xvel,
                        Vector<Real>& data_yvel,
                        Vector<Real>& data_zvel,
                        Vector<Real>& data_qv,
                        Vector<Real>& data_qc,
                        Vector<Real>& data_qrain)
{
    std::ifstream ifs(filename_custom, std::ios::binary);
    if (!ifs.is_open()) {
        Abort("Failed to open file " + filename_custom + " for reading");
    }

    // ----------------------------
    // Read header
    // ----------------------------
    ifs.read(reinterpret_cast<char*>(&nx), sizeof(int));
    ifs.read(reinterpret_cast<char*>(&ny), sizeof(int));
    ifs.read(reinterpret_cast<char*>(&nz), sizeof(int));

    ifs.read(reinterpret_cast<char*>(&ng), sizeof(int));
    ifs.read(reinterpret_cast<char*>(&ncomp), sizeof(int));

    ifs.read(reinterpret_cast<char*>(&problo_ext[0]), sizeof(Real));
    ifs.read(reinterpret_cast<char*>(&problo_ext[1]), sizeof(Real));
    ifs.read(reinterpret_cast<char*>(&problo_ext[2]), sizeof(Real));

    ifs.read(reinterpret_cast<char*>(&probhi_ext[0]), sizeof(Real));
    ifs.read(reinterpret_cast<char*>(&probhi_ext[1]), sizeof(Real));
    ifs.read(reinterpret_cast<char*>(&probhi_ext[2]), sizeof(Real));

    const std::size_t ncell = static_cast<std::size_t>(nx) * ny * nz;

    // ----------------------------
    // Allocate storage
    // ----------------------------
    data_rho.resize(ncell);
    data_theta.resize(ncell);
    data_xvel.resize(ncell);
    data_yvel.resize(ncell);
    data_zvel.resize(ncell);
    data_qv.resize(ncell);
    data_qc.resize(ncell);
    data_qrain.resize(ncell);

    // ----------------------------
    // Read data
    // ----------------------------
    std::size_t idx = 0;

    for (int k = 0; k < nz; ++k)
    {
        for (int j = 0; j < ny; ++j)
        {
            for (int i = 0; i < nx; ++i)
            {
                // Skip coordinates
                Real x, y, z;
                ifs.read(reinterpret_cast<char*>(&x), sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&y), sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&z), sizeof(Real));

                // Read components (fixed order)
                ifs.read(reinterpret_cast<char*>(&data_rho[idx]),   sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&data_theta[idx]), sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&data_xvel[idx]),  sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&data_yvel[idx]),  sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&data_zvel[idx]),  sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&data_qv[idx]),  sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&data_qc[idx]),  sizeof(Real));
                ifs.read(reinterpret_cast<char*>(&data_qrain[idx]),  sizeof(Real));

                /*if(ParallelDescriptor::IOProcessor()) {
                    std::cout << "Values are " << data_rho[idx] << " " << data_theta[idx] << " "
                                               << data_xvel[idx] << " " << data_yvel[idx] << " "
                                               << data_zvel[idx] << " " << data_qv[idx] << " "
                                               << data_qc[idx] << " " << data_qrain[idx] << std::endl;
                }*/
                ++idx;
            }
        }
    }

    ifs.close();
}

AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
/**
 * Convert a three-dimensional cell index into a flattened array index.
 *
 * @param i x-index
 * @param j y-index
 * @param k z-index
 * @param nx Number of cells in the x-direction
 * @param ny Number of cells in the y-direction
 * @return Flattened index into a row-major 3D array
 */
int idx (int i, int j, int k, int nx, int ny)
{
    return i + nx * (j + ny * k);
}

AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
/**
 * Trilinearly interpolate one scalar component from a flattened array.
 *
 * @param f Flattened source data
 * @param i Lower x-index of the interpolation cell
 * @param j Lower y-index of the interpolation cell
 * @param k Lower z-index of the interpolation cell
 * @param tx Fractional x-coordinate within the cell
 * @param ty Fractional y-coordinate within the cell
 * @param tz Fractional z-coordinate within the cell
 * @param nx Number of cells in the x-direction
 * @param ny Number of cells in the y-direction
 * @param nz Number of cells in the z-direction
 * @return Interpolated scalar value
 */
Real interp_trilinear (
    const Real* f,      // <-- raw pointer
    int i, int j, int k,
    Real tx, Real ty, Real tz,
    int nx, int ny, int nz)
{
    int i1 = amrex::min(i+1, nx-1);
    int j1 = amrex::min(j+1, ny-1);
    int k1 = amrex::min(k+1, nz-1);

    Real c000 = f[idx(i ,j ,k ,nx,ny)];
    Real c100 = f[idx(i1,j ,k ,nx,ny)];
    Real c010 = f[idx(i ,j1,k ,nx,ny)];
    Real c110 = f[idx(i1,j1,k ,nx,ny)];
    Real c001 = f[idx(i ,j ,k1,nx,ny)];
    Real c101 = f[idx(i1,j ,k1,nx,ny)];
    Real c011 = f[idx(i ,j1,k1,nx,ny)];
    Real c111 = f[idx(i1,j1,k1,nx,ny)];

    Real c00 = c000*(1-tx) + c100*tx;
    Real c10 = c010*(1-tx) + c110*tx;
    Real c01 = c001*(1-tx) + c101*tx;
    Real c11 = c011*(1-tx) + c111*tx;

    Real c0 = c00*(1-ty) + c10*ty;
    Real c1 = c01*(1-ty) + c11*ty;

    return c0*(1-tz) + c1*tz;
}

/**
 * Interpolate coarse custom background data onto the fine cell-centered grid.
 *
 * @param data_rho Coarse density values
 * @param data_theta Coarse potential temperature values
 * @param data_xvel Coarse x-velocity values
 * @param data_yvel Coarse y-velocity values
 * @param data_zvel Coarse z-velocity values
 * @param data_qv Coarse water vapor values
 * @param data_qc Coarse cloud water values
 * @param data_qrain Coarse rain water values
 * @param nx Number of coarse cells in the x-direction
 * @param ny Number of coarse cells in the y-direction
 * @param nz Number of coarse cells in the z-direction
 * @param problo Physical lower bounds of the coarse data
 * @param probhi Physical upper bounds of the coarse data
 * @param mf_fine Fine-grid cell-centered MultiFab to fill
 * @param geom_fine Geometry of the fine grid
 */
void
InterpolateToFineMF (
    const Vector<Real>& data_rho,
    const Vector<Real>& data_theta,
    const Vector<Real>& data_xvel,
    const Vector<Real>& data_yvel,
    const Vector<Real>& data_zvel,
    const Vector<Real>& data_qv,
    const Vector<Real>& data_qc,
    const Vector<Real>& data_qrain,
    int nx, int ny, int nz,
    const std::array<Real,3>& problo,
    const std::array<Real,3>& probhi,
    MultiFab& mf_fine,
    const Geometry& geom_fine)
{
    // coarse spacing
    Real dx_c[3];
    dx_c[0] = (probhi[0] - problo[0]) / nx;
    dx_c[1] = (probhi[1] - problo[1]) / ny;
    dx_c[2] = (probhi[2] - problo[2]) / nz;

    const auto problo_f = geom_fine.ProbLoArray();
    const auto dx_f     = geom_fine.CellSizeArray();

    // Step 1: declare device vectors with correct size
    amrex::Gpu::DeviceVector<Real> d_rho(data_rho.size());
    amrex::Gpu::DeviceVector<Real> d_theta(data_theta.size());
    amrex::Gpu::DeviceVector<Real> d_xvel(data_xvel.size());
    amrex::Gpu::DeviceVector<Real> d_yvel(data_yvel.size());
    amrex::Gpu::DeviceVector<Real> d_zvel(data_zvel.size());
    amrex::Gpu::DeviceVector<Real> d_qv(data_qv.size());
    amrex::Gpu::DeviceVector<Real> d_qc(data_qc.size());
    amrex::Gpu::DeviceVector<Real> d_qrain(data_qrain.size());

    // Step 2: copy data from host to device
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_rho.begin(), data_rho.end(),
                      d_rho.begin());

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_theta.begin(), data_theta.end(),
                      d_theta.begin());

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_xvel.begin(), data_xvel.end(),
                      d_xvel.begin());

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_yvel.begin(), data_yvel.end(),
                      d_yvel.begin());

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_zvel.begin(), data_zvel.end(),
                      d_zvel.begin());

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_qv.begin(), data_qv.end(),
                      d_qv.begin());

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_qc.begin(), data_qc.end(),
                      d_qc.begin());

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                      data_qrain.begin(), data_qrain.end(),
                      d_qrain.begin());

    const Real* rho_ptr   = d_rho.data();
    const Real* theta_ptr = d_theta.data();
    const Real* xvel_ptr  = d_xvel.data();
    const Real* yvel_ptr  = d_yvel.data();
    const Real* zvel_ptr  = d_zvel.data();
    const Real* qv_ptr    = d_qv.data();
    const Real* qc_ptr    = d_qc.data();
    const Real* qrain_ptr = d_qrain.data();

    // -------------------------------
    // GPU kernel over MultiFab
    // -------------------------------
    for (MFIter mfi(mf_fine); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.validbox();
        auto arr = mf_fine.array(mfi);

        amrex::ParallelFor(bx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // physical location (fine cell center)
            Real x = problo_f[0] + (i + myhalf) * dx_f[0];
            Real y = problo_f[1] + (j + myhalf) * dx_f[1];
            Real z = problo_f[2] + (k + myhalf) * dx_f[2];

            // map to coarse index space (cell centers)
            Real rx = (x - problo[0]) / dx_c[0] - myhalf;
            Real ry = (y - problo[1]) / dx_c[1] - myhalf;
            Real rz = (z - problo[2]) / dx_c[2] - myhalf;

            // clamp coordinates into valid coarse cell-center range
            rx = amrex::max(Real(0), amrex::min(rx, Real(nx-1)));
            ry = amrex::max(Real(0), amrex::min(ry, Real(ny-1)));
            rz = amrex::max(Real(0), amrex::min(rz, Real(nz-1)));

            int ic = static_cast<int>(amrex::Math::floor(rx));
            int jc = static_cast<int>(amrex::Math::floor(ry));
            int kc = static_cast<int>(amrex::Math::floor(rz));

            Real tx = rx - ic;
            Real ty = ry - jc;
            Real tz = rz - kc;

            // optional: avoid degenerate interpolation at upper edge
            if (ic == nx-1) tx = Real(0);
            if (jc == ny-1) ty = Real(0);
            if (kc == nz-1) tz = Real(0);

            //printf("The values are x, y, z, rx, ry, rz = %0.15g %0.15g %0.15g %0.15g %0.15g %0.15g\n", x, y, z, rx, ry, rz);

            // interpolate each component using device trilinear
            arr(i,j,k,0) = interp_trilinear(rho_ptr,   ic,jc,kc, tx,ty,tz, nx,ny,nz);
            arr(i,j,k,1) = interp_trilinear(theta_ptr, ic,jc,kc, tx,ty,tz, nx,ny,nz);
            arr(i,j,k,2) = interp_trilinear(xvel_ptr,  ic,jc,kc, tx,ty,tz, nx,ny,nz);
            arr(i,j,k,3) = interp_trilinear(yvel_ptr,  ic,jc,kc, tx,ty,tz, nx,ny,nz);
            arr(i,j,k,4) = interp_trilinear(zvel_ptr,  ic,jc,kc, tx,ty,tz, nx,ny,nz);
            arr(i,j,k,5) = interp_trilinear(qv_ptr,  ic,jc,kc, tx,ty,tz, nx,ny,nz);
            arr(i,j,k,6) = interp_trilinear(qc_ptr,  ic,jc,kc, tx,ty,tz, nx,ny,nz);
            arr(i,j,k,7) = interp_trilinear(qrain_ptr,  ic,jc,kc, tx,ty,tz, nx,ny,nz);

            /*printf("Values are %0.15g %0.15g %0.15g %0.15g %0.15g %0.15g %0.15g %0.15g\n",
                    arr(i,j,k,0), arr(i,j,k,1), arr(i,j,k,2), arr(i,j,k,3),
                    arr(i,j,k,4), arr(i,j,k,5), arr(i,j,k,6), arr(i,j,k,7));*/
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
MakeFinalMultiFabs (const MultiFab& mf_cc_fine,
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
            if (n_qstate_moist > 0) cons_pert_arr(i,j,k,RhoQ1_comp)  = std::max(tmp_rho*tmp_qv,0.0_rt);
            if (n_qstate_moist > 1) cons_pert_arr(i,j,k,RhoQ2_comp)  = std::max(tmp_rho*tmp_qc,0.0_rt);
            if (n_qstate_moist > 2) cons_pert_arr(i,j,k,RhoQ3_comp)  = std::max(tmp_rho*tmp_qrain,0.0_rt);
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
            vface(i,j,k) = myhalf * (cc(i,j-1,k,3) + cc(i,j,k,3));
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

/**
 * Add normalized perturbations to the interpolated background state.
 *
 * The perturbation of each variable has unit variance, so pert_std is the standard deviation
 * of that variable across the ensemble, the same at every cell.
 *
 * @param mf_cc_fine Background state modified in place
 * @param mf_cc_pert Perturbation field to apply
 * @param pert_std Standard deviation of the perturbation of each component, in its own units
 */
void
AddPertToBckgnd (MultiFab& mf_cc_fine,
                 const MultiFab& mf_cc_pert,
                 const GpuArray<Real, 8>& pert_std)
{
    const int ncomp = mf_cc_fine.nComp();

    AMREX_ALWAYS_ASSERT(mf_cc_pert.nComp() == ncomp);
    AMREX_ALWAYS_ASSERT(ncomp <= 8);

    for (MFIter mfi(mf_cc_fine, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        auto const& bg   = mf_cc_fine.array(mfi);
        auto const& pert = mf_cc_pert.const_array(mfi);

        amrex::ParallelFor(bx, ncomp,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            bg(i,j,k,n) += pert_std[n]*pert(i,j,k,n);
        });
    }
}

/**
 * Build ensemble background perturbation MultiFabs from custom coarse data.
 *
 * @param lev Integer specifying the current level
 * @param mf_cc_pert Cell-centered perturbations to apply to the background
 * @param cons_pert Conserved-state perturbation MultiFab to fill
 * @param xvel_pert x-face velocity perturbation MultiFab to fill
 * @param yvel_pert y-face velocity perturbation MultiFab to fill
 * @param zvel_pert z-face velocity perturbation MultiFab to fill
 */
void
ERF::create_background_state_for_ensemble (int lev,
                                           MultiFab& mf_cc_pert,
                                           MultiFab& cons_pert,
                                           MultiFab& xvel_pert,
                                           MultiFab& yvel_pert,
                                           MultiFab& zvel_pert)
{

    ignore_unused(lev);
    int nx_crse, ny_crse, nz_crse, ng_crse, ncomp_crse;
    Vector<Vector<Real>> data_crse;
    std::array<Real,3> problo_ext, probhi_ext;

    Vector<Real> data_rho, data_theta, data_xvel, data_yvel, data_zvel;
    Vector<Real> data_qv, data_qc, data_qrain;

    ReadCustomDataFile(solverChoice.coarse_bckgnd_data_file,
                       nx_crse, ny_crse, nz_crse, ng_crse, ncomp_crse,
                       problo_ext, probhi_ext,
                       data_rho, data_theta,
                       data_xvel, data_yvel, data_zvel,
                       data_qv, data_qc, data_qrain);

    Geometry& geom_fine = geom[0];
    // Create a cell-centered multifab on the fine mesh - ie. something with the same boxarray,
    // distributed mapping, nGrow, but with 5 components
    MultiFab mf_cc_fine;
    const MultiFab& src = vars_new[0][0];
    int ncomp = 8;
    mf_cc_fine.define(src.boxArray(), src.DistributionMap(),
                      ncomp, src.nGrow());

    InterpolateToFineMF(data_rho, data_theta,
                        data_xvel, data_yvel, data_zvel,
                        data_qv, data_qc, data_qrain,
                        nx_crse, ny_crse, nz_crse,
                        problo_ext, probhi_ext,
                        mf_cc_fine,
                        geom_fine);


    Vector<std::string> varnames = {"density","theta", "x_velocity","y_velocity","z_velocity", "qv", "qc", "qrain"};
    //WriteSingleLevelPlotfile("1_plt_final_interp", mf_cc_fine, varnames, geom_fine, zero, 0);

    ApplyNeumannBCs(geom_fine, mf_cc_fine);
     // Add pertubrations stored in the "pert" variables in the function arguments
    // (multiplied by the standard deviation of each variable, in the component order of
    // mf_cc_fine: density, theta, x-velocity, y-velocity, z-velocity, qv, qc, qrain)
    const GpuArray<Real, 8> pert_std = {solverChoice.ens_pert_std_rho,
                                        solverChoice.ens_pert_std_theta,
                                        solverChoice.ens_pert_std_u,
                                        solverChoice.ens_pert_std_v,
                                        solverChoice.ens_pert_std_w,
                                        solverChoice.ens_pert_std_qv,
                                        solverChoice.ens_pert_std_qc,
                                        solverChoice.ens_pert_std_qrain};
    AddPertToBckgnd(mf_cc_fine, mf_cc_pert, pert_std);
    ApplyNeumannBCs(geom_fine, mf_cc_fine);

    bool use_moisture = (solverChoice.moisture_type != MoistureType::None);
    int n_qstate_moist = 0;
    if (use_moisture) {
        n_qstate_moist = micro->Get_Qstate_Moist_Size();
    }

    MakeFinalMultiFabs(mf_cc_fine, cons_pert, xvel_pert, yvel_pert, zvel_pert, n_qstate_moist);
}
