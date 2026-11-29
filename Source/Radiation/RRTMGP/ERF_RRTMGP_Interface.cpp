#include "ERF_RRTMGP_Interface.H"
#include "ERF_Constants.H"
#include "ERF_RRTMGP_AMReXLWSolver.H"
#include "ERF_RRTMGP_AMReXGasOptics.H"
#include "ERF_RRTMGP_AMReXCloudOptics.H"
#include "ERF_RRTMGP_AMReXLWLoops.H"
#include "ERF_RRTMGP_AMReXLWDriver.H"
#include "ERF_RRTMGP_AMReXSWDriver.H"
#include "ERF_RRTMGP_AMReXLWLoad.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <tuple>
#include <type_traits>
#include <utility>

namespace rrtmgp {

/*
 * Objects containing k-distribution information need to be initialized
 * once and then persist throughout the life of the program, so we
 * declare them here within the rrtmgp namespace.
 */
std::unique_ptr<gas_optics_t> k_dist_sw_k;
std::unique_ptr<gas_optics_t> k_dist_lw_k;

/*
 * Objects containing cloud optical property look-up table information.
 * We want to initialize these once and use throughout the life of the
 * program, so declare here and read data in during rrtmgp_initialize().
 */
std::unique_ptr<cloud_optics_t> cloud_optics_sw_k;
std::unique_ptr<cloud_optics_t> cloud_optics_lw_k;


pool_t kokkos_mem_pool;

bool initialized = false;

LWImpl lw_solver    = LWImpl::Kokkos;
LWImpl lw_gas_major = LWImpl::Kokkos;
LWImpl lw_gas_minor = LWImpl::Kokkos;
LWImpl lw_planck    = LWImpl::Kokkos;
LWImpl lw_interp    = LWImpl::Kokkos;
LWImpl lw_cloud     = LWImpl::Kokkos;
LWImpl lw_misc      = LWImpl::Kokkos;
LWImpl lw_driver    = LWImpl::Kokkos;
LWImpl sw_driver    = LWImpl::Kokkos;
bool lw_port_report = false;

// Track the maximum ncol, nlay, and nvar for pool reinitialization with vertical refinement
size_t pool_max_ncol = 0;
size_t pool_max_nlay = 0;
int pool_nvar = 0;


namespace lw_detail {

namespace ap = amrex_port;

/*
 * Choice between the Kokkos and AMReX versions of a ported kernel
 * (erf.rad_lw_solver, erf.rad_lw_gas_major, erf.rad_lw_gas_minor, erf.rad_lw_planck,
 * erf.rad_lw_interp, erf.rad_lw_cloud, erf.rad_lw_misc), and the timing and comparison of
 * the two. Totals accumulate over one radiation update and are printed and reset by
 * report_lw_solver_stats.
 */
struct KernelStats
{
    long ncalls = 0;
    double t_kokkos = 0;
    double t_amrex  = 0;
    RealT max_rel_diff = 0;
};

KernelStats lw_stats;
KernelStats major_stats;
KernelStats minor_stats;
KernelStats planck_stats;
KernelStats interp_stats;
KernelStats cloud_stats;

template <typename T, int N, typename View, std::size_t... I>
ap::Array<T,N>
wrap_impl (View const& v, std::index_sequence<I...>)
{
    return ap::Array<T,N>(v.data(), v.extent(I)...);
}

// Non-owning AMReX array over the memory of a Kokkos view
template <typename T, int N, typename View>
ap::Array<T,N>
wrap (View const& v)
{
    static_assert(View::rank() == N, "wrap: rank mismatch");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(v.span_is_contiguous(),
                                     "rrtmgp: the AMReX LW solver needs contiguous views");
    return wrap_impl<T,N>(v, std::make_index_sequence<N>{});
}

// Run a solve; when timing is on, fence both programming models on both sides
template <typename F>
double
timed_solve (F&& f)
{
    if (!lw_port_report) {
        f();
        return 0.;
    }
    Kokkos::fence();
    amrex::Gpu::streamSynchronize();
    const double t0 = amrex::second();
    f();
    Kokkos::fence();
    amrex::Gpu::streamSynchronize();
    return amrex::second() - t0;
}

// Largest |b - a| relative to the largest |a|, over the first ncol entries of the
// first dimension; int and bool views are compared through their values as RealT
template <typename ViewA, typename ViewB>
RealT
max_rel_diff (ViewA const& a, ViewB const& b, int ncol)
{
    if (!a.is_allocated()) { return 0; }
    using T = typename ViewA::non_const_value_type;
    static_assert(std::is_same_v<T, typename ViewB::non_const_value_type>, "max_rel_diff: value types differ");
    const int n = ncol * int(a.span() / a.extent(0));
    const T* pa = a.data();
    const T* pb = b.data();
    RealT diff = 0;
    RealT mag  = 0;
    Kokkos::parallel_reduce(n, KOKKOS_LAMBDA (int i, RealT& m)
    {
        m = Kokkos::fmax(m, Kokkos::fabs(RealT(pb[i]) - RealT(pa[i])));
    }, Kokkos::Max<RealT>(diff));
    Kokkos::parallel_reduce(n, KOKKOS_LAMBDA (int i, RealT& m)
    {
        m = Kokkos::fmax(m, Kokkos::fabs(RealT(pa[i])));
    }, Kokkos::Max<RealT>(mag));
    return (mag > 0) ? diff / mag : diff;
}

KernelStats misc_stats;

// The tables of the AMReX LW and SW drivers (erf.rad_lw_driver, erf.rad_sw_driver),
// read from the netCDF files by init_tables, and the timing of the two versions of each
std::unique_ptr<ap::RadTables<RealT>> lw_tables;
std::unique_ptr<ap::RadTables<RealT>> sw_tables;
KernelStats driver_stats;
KernelStats sw_driver_stats;

// Read lw_tables (lw true) or sw_tables; defined below
void init_tables (gas_concs_t const& gas_concs, std::string const& kdist_file,
                  std::string const& cloud_file, bool lw);

// The number of LW and SW g-points, from whichever of the two drivers' tables are loaded
int
lw_ngpt ()
{
    return k_dist_lw_k ? k_dist_lw_k->get_ngpt() : lw_tables->ngpt;
}

int
sw_ngpt ()
{
    return k_dist_sw_k ? k_dist_sw_k->get_ngpt() : sw_tables->ngpt;
}

// Whether any Kokkos radiation runs, which needs RRTMGP's memory pool
bool
need_pool ()
{
    return lw_driver != LWImpl::AMReX || sw_driver != LWImpl::AMReX;
}

// A copy of v in new device memory, or an unallocated view if v is unallocated
template <typename View>
auto
copy_of (View const& v)
{
    using Copy = decltype(Kokkos::create_mirror(typename View::memory_space(), v));
    if (!v.is_allocated()) { return Copy(); }
    Copy c = Kokkos::create_mirror(typename View::memory_space(), v);
    Kokkos::deep_copy(c, v);
    return c;
}

template <typename OutsT, typename CopiesT, std::size_t... I>
RealT
max_rel_diff_all (OutsT const& outs, CopiesT const& copies, std::index_sequence<I...>)
{
    return std::max({RealT(0), max_rel_diff(std::get<I>(outs), std::get<I>(copies),
                                            int(std::get<I>(outs).extent(0)))...});
}

/*
 * Run one of the remaining LW loops, with the version chosen by erf.rad_lw_misc.
 * Both versions are called with the views they write, given as a tuple; views that
 * are added into count as written. With "both" the AMReX version writes into
 * copies of them made before the Kokkos version runs, and every one is compared.
 * The Kokkos versions are the code that runs when no option is given.
 */
template <typename... Views, typename FK, typename FA>
void
run_misc (std::tuple<Views&...> const& outs, FK&& kokkos_f, FA&& amrex_f)
{
    auto amrex_synced = [&] (auto const&... o) {
        // The inputs were written by Kokkos kernels, which run on Kokkos's own stream
        Kokkos::fence();
        amrex_f(o...);
        // The Kokkos kernels that follow read the outputs
        amrex::Gpu::streamSynchronize();
    };

    if (lw_misc == LWImpl::AMReX) {
        misc_stats.t_amrex += timed_solve([&] () { std::apply(amrex_synced, outs); });
    } else if (lw_misc == LWImpl::Kokkos) {
        misc_stats.t_kokkos += timed_solve([&] () { std::apply(kokkos_f, outs); });
    } else {
        auto copies = std::apply([] (auto const&... o) { return std::make_tuple(copy_of(o)...); }, outs);
        misc_stats.t_kokkos += timed_solve([&] () { std::apply(kokkos_f, outs); });
        misc_stats.t_amrex  += timed_solve([&] () { std::apply(amrex_synced, copies); });
        misc_stats.max_rel_diff = std::max(misc_stats.max_rel_diff,
                                           max_rel_diff_all(outs, copies, std::index_sequence_for<Views...>{}));
    }
    ++misc_stats.ncalls;
}

// The same for a loop that returns a value; with "both" a different value counts as a difference of 1
template <typename T, typename FK, typename FA>
T
run_misc_value (FK&& kokkos_f, FA&& amrex_f)
{
    T val{};
    if (lw_misc == LWImpl::AMReX) {
        misc_stats.t_amrex += timed_solve([&] () { Kokkos::fence(); val = amrex_f(); });
    } else {
        misc_stats.t_kokkos += timed_solve([&] () { val = kokkos_f(); });
        if (lw_misc == LWImpl::Both) {
            T val_amrex{};
            misc_stats.t_amrex += timed_solve([&] () { Kokkos::fence(); val_amrex = amrex_f(); });
            if (val_amrex != val) { misc_stats.max_rel_diff = std::max(misc_stats.max_rel_diff, RealT(1)); }
        }
    }
    ++misc_stats.ncalls;
    return val;
}
} // namespace lw_detail


optical_props2_t
get_cloud_optics_sw (const int ncol,
                     const int nlay,
                     cloud_optics_t& cloud_optics,
                     gas_optics_t& kdist,
                     real2d_k& lwp,
                     real2d_k& iwp,
                     real2d_k& rel,
                     real2d_k& rei)
{
    // Initialize optics
    optical_props2_t clouds;
    clouds.init(kdist.get_band_lims_wavenumber());
    clouds.alloc_2str(ncol, nlay);

    // Needed for consistency with all-sky example problem?
    cloud_optics.set_ice_roughness(2);

    // Limit effective radii to be within bounds of lookup table
    real2d_k rel_limited("rel_limited", ncol, nlay);
    real2d_k rei_limited("rei_limited", ncol, nlay);
    limit_to_bounds_2d(rel, cloud_optics.radliq_lwr,
                       cloud_optics.radliq_upr, rel_limited);
    limit_to_bounds_2d(rei, cloud_optics.radice_lwr,
                       cloud_optics.radice_upr, rei_limited);

    // Calculate cloud optics
    cloud_optics.cloud_optics(ncol, nlay, lwp, iwp, rel_limited, rei_limited, clouds);

    // Return optics
    return clouds;
}


namespace lw_detail {
// LW cloud optics with the implementation chosen by erf.rad_lw_cloud; defined below
void run_cloud_optics_lw (cloud_optics_t& cloud_optics, int ncol, int nlay,
                          real2d_k const& clwp, real2d_k const& ciwp,
                          real2d_k const& reliq, real2d_k const& reice,
                          optical_props1_t& optical_props);
}

optical_props1_t
get_cloud_optics_lw (const int ncol,
                     const int nlay,
                     cloud_optics_t& cloud_optics,
                     gas_optics_t& kdist,
                     real2d_k& lwp,
                     real2d_k& iwp,
                     real2d_k& rel,
                     real2d_k& rei)
{
    // Initialize optics
    optical_props1_t clouds;
    clouds.init(kdist.get_band_lims_wavenumber());
    clouds.alloc_1scl(ncol, nlay);

    // Needed for consistency with all-sky example problem?
    cloud_optics.set_ice_roughness(2);

    // Limit effective radii to be within bounds of lookup table
    real2d_k rel_limited("rel_limited", ncol, nlay);
    real2d_k rei_limited("rei_limited", ncol, nlay);
    lw_detail::run_misc(std::tie(rel_limited, rei_limited),
        [&] (auto const& rel_out, auto const& rei_out) {
            limit_to_bounds_2d(rel, cloud_optics.radliq_lwr,
                               cloud_optics.radliq_upr, rel_out);
            limit_to_bounds_2d(rei, cloud_optics.radice_lwr,
                               cloud_optics.radice_upr, rei_out);
        },
        [&] (auto const& rel_out, auto const& rei_out) {
            using lw_detail::wrap;
            amrex_port::limit_to_bounds_2d<RealT>(wrap<RealT const,2>(rel), cloud_optics.radliq_lwr,
                                                  cloud_optics.radliq_upr, wrap<RealT,2>(rel_out));
            amrex_port::limit_to_bounds_2d<RealT>(wrap<RealT const,2>(rei), cloud_optics.radice_lwr,
                                                  cloud_optics.radice_upr, wrap<RealT,2>(rei_out));
        });

    // Calculate cloud optics; when the ported kernels are being compared, the
    // implementation is chosen by erf.rad_lw_cloud
    if (lw_port_report) {
        lw_detail::run_cloud_optics_lw(cloud_optics, ncol, nlay, lwp, iwp, rel_limited, rei_limited, clouds);
    } else {
        cloud_optics.cloud_optics(ncol, nlay, lwp, iwp, rel_limited, rei_limited, clouds);
    }

    // Return optics
    return clouds;
}


optical_props2_t
get_subsampled_clouds (const int ncol,
                       const int nlay,
                       const int nbnd,
                       const int ngpt,
                       optical_props2_t& cloud_optics,
                       gas_optics_t& kdist,
                       real2d_k& cld,
                       real2d_k& p_lay,
                       const bool do_subcol_sampling)
{
    // Initialized subsampled optics
    optical_props2_t subsampled_optics;
    subsampled_optics.init(kdist.get_band_lims_wavenumber(), kdist.get_band_lims_gpoint(), "subsampled_optics");
    subsampled_optics.alloc_2str(ncol, nlay);

    // Check that we do not have clouds with no optical properties; this would get corrected
    // when we assign optical props, but we want to use a "radiative cloud fraction"
    // for the subcolumn sampling too because otherwise we can get vertically-contiguous cloud
    // mask profiles with no actual cloud properties in between, which would just further overestimate
    // the vertical correlation of cloudy layers. I.e., cloudy layers might look maximally overlapped
    // even when separated by layers with no cloud properties, when in fact those layers should be
    // randomly overlapped.
    real2d_k cldfrac_rad("cldfrac_rad", ncol, nlay);
    Kokkos::deep_copy(cldfrac_rad, zero);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay, nbnd}),
                         KOKKOS_LAMBDA (int icol, int ilay, int ibnd)
    {
        if (cloud_optics.tau(icol,ilay,ibnd) > 0) {
            cldfrac_rad(icol,ilay) = cld(icol,ilay);
        }
    });

    // Get subcolumn cloud mask; get_subcolumn_mask supports overlap options 0 (trivial all-or-nothing
    // cloud: any layer with nonzero radiative cloud fraction is overcast in every gpoint) or 1 (max-rand
    // MCICA sampling), selected here by erf.rad_do_subcol_sampling. In the future, we should support
    // generalized overlap as well, with parameters derived from DPSCREAM simulations with very
    // high resolution.
    int overlap = do_subcol_sampling ? 1 : 0;

    // Get unique seeds for each column that are reproducible across different MPI rank layouts;
    // use decimal part of pressure for this, consistent with the implementation in EAM
    int1d_k seeds("seeds", ncol);
    Kokkos::parallel_for(ncol, KOKKOS_LAMBDA(int icol)
    {
        seeds(icol) = amrex::Real(1.0e9) * (p_lay(icol,nlay-1) - int(p_lay(icol,nlay-1)));
    });
    auto cldmask = get_subcolumn_mask(ncol, nlay, ngpt, cldfrac_rad, overlap, seeds);

    // Assign optical properties to subcolumns (note this implements MCICA)
    auto gpoint_bands = kdist.get_gpoint_bands();
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay, ngpt}),
                         KOKKOS_LAMBDA (int icol, int ilay, int igpt)
    {
        auto ibnd = gpoint_bands(igpt);
        if (cldmask(icol,ilay,igpt) == 1) {
            subsampled_optics.tau(icol,ilay,igpt) = cloud_optics.tau(icol,ilay,ibnd);
            subsampled_optics.ssa(icol,ilay,igpt) = cloud_optics.ssa(icol,ilay,ibnd);
            subsampled_optics.g  (icol,ilay,igpt) = cloud_optics.g  (icol,ilay,ibnd);
        } else {
            subsampled_optics.tau(icol,ilay,igpt) = 0;
            subsampled_optics.ssa(icol,ilay,igpt) = 0;
            subsampled_optics.g  (icol,ilay,igpt) = 0;
        }
    });
    return subsampled_optics;
}


namespace lw_detail {

// The loops of the LW get_subsampled_clouds, writing the subsampled tau
void
subsampled_clouds_lw_kokkos (const int ncol, const int nlay, const int nbnd, const int ngpt,
                             optical_props1_t const& cloud_optics, gas_optics_t const& kdist,
                             real2d_k const& cld, real2d_k const& p_lay, const bool do_subcol_sampling,
                             real3d_k const& subsampled_tau)
{
    // Check that we do not have clouds with no optical properties; this would get corrected
    // when we assign optical props, but we want to use a "radiative cloud fraction"
    // for the subcolumn sampling too because otherwise we can get vertically-contiguous cloud
    // mask profiles with no actual cloud properties in between, which would just further overestimate
    // the vertical correlation of cloudy layers. I.e., cloudy layers might look maximally overlapped
    // even when separated by layers with no cloud properties, when in fact those layers should be
    // randomly overlapped.
    real2d_k cldfrac_rad("cldfrac_rad", ncol, nlay);
    Kokkos::deep_copy(cldfrac_rad, zero);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay, nbnd}),
                         KOKKOS_LAMBDA (int icol, int ilay, int ibnd)
    {
        if (cloud_optics.tau(icol,ilay,ibnd) > 0) {
            cldfrac_rad(icol,ilay) = cld(icol,ilay);
        }
    });

    // Get subcolumn cloud mask (see the shortwave overload for the overlap options)
    int overlap = do_subcol_sampling ? 1 : 0;
    // Get unique seeds for each column that are reproducible across different MPI rank layouts;
    // use decimal part of pressure for this, consistent with the implementation in EAM; use different
    // seed values for longwave and shortwave
    int1d_k seeds("seeds", ncol);
    Kokkos::parallel_for(ncol, KOKKOS_LAMBDA(int icol)
    {
        seeds(icol) = 1e9 * (p_lay(icol,nlay-1) - int(p_lay(icol,nlay-1)));
    });
    auto cldmask = get_subcolumn_mask(ncol, nlay, ngpt, cldfrac_rad, overlap, seeds);

    // Assign optical properties to subcolumns (note this implements MCICA)
    auto gpoint_bands = kdist.get_gpoint_bands();
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay, ngpt}),
                         KOKKOS_LAMBDA (int icol, int ilay, int igpt)
    {
        auto ibnd = gpoint_bands(igpt);
        if (cldmask(icol,ilay,igpt) == 1) {
            subsampled_tau(icol,ilay,igpt) = cloud_optics.tau(icol,ilay,ibnd);
        } else {
            subsampled_tau(icol,ilay,igpt) = 0;
        }
    });
}

} // namespace lw_detail

optical_props1_t
get_subsampled_clouds (const int ncol,
                       const int nlay,
                       const int nbnd,
                       const int ngpt,
                       optical_props1_t& cloud_optics,
                       gas_optics_t& kdist,
                       real2d_k& cld,
                       real2d_k& p_lay,
                       const bool do_subcol_sampling)
{
    // Initialized subsampled optics
    optical_props1_t subsampled_optics;
    subsampled_optics.init(kdist.get_band_lims_wavenumber(), kdist.get_band_lims_gpoint(), "subsampled_optics");
    subsampled_optics.alloc_1scl(ncol, nlay);

    // Map the cloud optical depth from bands to g-points with the subcolumn cloud mask
    lw_detail::run_misc(std::tie(subsampled_optics.tau),
        [&] (auto const& tau_out) {
            lw_detail::subsampled_clouds_lw_kokkos(ncol, nlay, nbnd, ngpt, cloud_optics, kdist, cld, p_lay,
                                                   do_subcol_sampling, tau_out);
        },
        [&] (auto const& tau_out) {
            using lw_detail::wrap;
            amrex_port::subsampled_clouds_lw<RealT>(ncol, nlay, nbnd, ngpt, wrap<RealT const,3>(cloud_optics.tau),
                                                    wrap<int const,1>(kdist.get_gpoint_bands()),
                                                    wrap<RealT const,2>(cld), wrap<RealT const,2>(p_lay),
                                                    do_subcol_sampling, wrap<RealT,3>(tau_out));
        });
    return subsampled_optics;
}


/*
 * The following routines provide a simple interface to RRTMGP. These
 * can be used as-is, but are intended to be wrapped by the SCREAM AD
 * interface to radiation.
 */
void
rrtmgp_initialize (gas_concs_t& gas_concs_k,
                   const std::string& coefficients_file_sw,
                   const std::string& coefficients_file_lw,
                   const std::string& cloud_optics_file_sw,
                   const std::string& cloud_optics_file_lw,
                   const int& nvar)
{
    // Initialize Kokkos
    if (!Kokkos::is_initialized()) {  Kokkos::initialize(); }

    // The AMReX drivers read their own tables, so RRTMGP's LW and SW objects are only
    // made when the Kokkos LW and SW run
    const bool kokkos_lw = (lw_driver != LWImpl::AMReX);
    const bool kokkos_sw = (sw_driver != LWImpl::AMReX);

    // Create objects for static ptrs
    if (kokkos_sw) {
        k_dist_sw_k = std::make_unique<gas_optics_t>();
        cloud_optics_sw_k = std::make_unique<cloud_optics_t>();
    }
    if (kokkos_lw) {
        k_dist_lw_k = std::make_unique<gas_optics_t>();
        cloud_optics_lw_k = std::make_unique<cloud_optics_t>();
    }

    // Load and initialize absorption coefficient data
    if (kokkos_sw) { load_and_init(*k_dist_sw_k, coefficients_file_sw, gas_concs_k); }
    if (kokkos_lw) { load_and_init(*k_dist_lw_k, coefficients_file_lw, gas_concs_k); }

    // Load and initialize cloud optical property look-up table information
    if (kokkos_sw) { load_cld_lutcoeff(*cloud_optics_sw_k, cloud_optics_file_sw); }
    if (kokkos_lw) { load_cld_lutcoeff(*cloud_optics_lw_k, cloud_optics_file_lw); }

    // The same for the AMReX drivers
    if (sw_driver != LWImpl::Kokkos) {
        lw_detail::init_tables(gas_concs_k, coefficients_file_sw, cloud_optics_file_sw, false);
    }
    if (lw_driver != LWImpl::Kokkos) {
        lw_detail::init_tables(gas_concs_k, coefficients_file_lw, cloud_optics_file_lw, true);
    }

    // Initialize kokkos rrtmgp pool allocator, which only the Kokkos versions use
    const size_t ncol = gas_concs_k.ncol;
    const size_t nlay = gas_concs_k.nlay;
    if (lw_detail::need_pool()) {
        const size_t ngpt = std::max(lw_detail::sw_ngpt(), lw_detail::lw_ngpt());
        auto my_size_ref  = static_cast<unsigned long>(nvar * ncol * nlay * ngpt);
        pool_t::init(my_size_ref);
    }
    pool_max_ncol = ncol;
    pool_max_nlay = nlay;
    pool_nvar = nvar;

    // We are now initialized!
    initialized = true;
}


void
rrtmgp_finalize ()
{
    initialized = false;
    if (k_dist_sw_k) { k_dist_sw_k->finalize(); }
    if (k_dist_lw_k) { k_dist_lw_k->finalize(); }
    if (cloud_optics_sw_k) { cloud_optics_sw_k->finalize(); }
    if (cloud_optics_lw_k) { cloud_optics_lw_k->finalize(); }
    k_dist_sw_k = nullptr;
    k_dist_lw_k = nullptr;
    cloud_optics_sw_k = nullptr;
    cloud_optics_lw_k = nullptr;
    lw_detail::lw_tables = nullptr;
    lw_detail::sw_tables = nullptr;
    if (lw_detail::need_pool()) { pool_t::finalize(); }
}


void
compute_band_by_band_surface_albedos (const int ncol,
                                      const int nswbands,
                                      real1d_k& sfc_alb_dir_vis,
                                      real1d_k& sfc_alb_dir_nir,
                                      real1d_k& sfc_alb_dif_vis,
                                      real1d_k& sfc_alb_dif_nir,
                                      real2d_k& sfc_alb_dir,
                                      real2d_k& sfc_alb_dif)
{
    // With the AMReX SW driver, this is AMReX too
    if (sw_driver == LWImpl::AMReX) {
        using lw_detail::wrap;
        Kokkos::fence();
        amrex_port::band_by_band_surface_albedos<RealT>(ncol, nswbands, lw_detail::sw_tables->band_lims_wvn.array(),
                                                        wrap<RealT const,1>(sfc_alb_dir_vis), wrap<RealT const,1>(sfc_alb_dir_nir),
                                                        wrap<RealT const,1>(sfc_alb_dif_vis), wrap<RealT const,1>(sfc_alb_dif_nir),
                                                        wrap<RealT,2>(sfc_alb_dir), wrap<RealT,2>(sfc_alb_dif));
        amrex::Gpu::streamSynchronize();
        return;
    }

    auto wavenumber_limits = k_dist_sw_k->get_band_lims_wavenumber();

    // Loop over bands, and determine for each band whether it is broadly in the
    // visible or infrared part of the spectrum (visible or "not visible")
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nswbands}),
                         KOKKOS_LAMBDA (int icol, int ibnd)
    {
        // Threshold between visible and infrared is amrex::Real(0.7) micron, or 14286 cm^-one
        const RealT visible_wavenumber_threshold = amrex::Real(14286.0);

        // Wavenumber is in the visible if it is above the visible wavenumber
        // threshold, and in the infrared if it is below the threshold
        const bool is_visible_wave1 = (wavenumber_limits(0, ibnd) > visible_wavenumber_threshold ? true : false);
        const bool is_visible_wave2 = (wavenumber_limits(1, ibnd) > visible_wavenumber_threshold ? true : false);

        if (is_visible_wave1 && is_visible_wave2) {
            // Entire band is in the visible
            sfc_alb_dir(icol,ibnd) = sfc_alb_dir_vis(icol);
            sfc_alb_dif(icol,ibnd) = sfc_alb_dif_vis(icol);
        } else if (!is_visible_wave1 && !is_visible_wave2) {
            // Entire band is in the longwave (near-infrared)
            sfc_alb_dir(icol,ibnd) = sfc_alb_dir_nir(icol);
            sfc_alb_dif(icol,ibnd) = sfc_alb_dif_nir(icol);
        } else {
            // Band straddles the visible to near-infrared transition, so we take
            // the albedo to be the average of the visible and near-infrared
            // broadband albedos
            sfc_alb_dir(icol,ibnd) = myhalf*(sfc_alb_dir_vis(icol) + sfc_alb_dir_nir(icol));
            sfc_alb_dif(icol,ibnd) = myhalf*(sfc_alb_dif_vis(icol) + sfc_alb_dif_nir(icol));
        }
    });
}


void
compute_broadband_surface_fluxes (const int ncol,
                                  const int kbot,
                                  const int nswbands,
                                  real3d_k& sw_bnd_flux_dir ,
                                  real3d_k& sw_bnd_flux_dif ,
                                  real1d_k& sfc_flux_dir_vis,
                                  real1d_k& sfc_flux_dir_nir,
                                  real1d_k& sfc_flux_dif_vis,
                                  real1d_k& sfc_flux_dif_nir)
{
    // With the AMReX SW driver, this is AMReX too
    if (sw_driver == LWImpl::AMReX) {
        using lw_detail::wrap;
        Kokkos::fence();
        amrex_port::broadband_surface_fluxes<RealT>(ncol, kbot, nswbands, lw_detail::sw_tables->band_lims_wvn.array(),
                                                    wrap<RealT const,3>(sw_bnd_flux_dir), wrap<RealT const,3>(sw_bnd_flux_dif),
                                                    wrap<RealT,1>(sfc_flux_dir_vis), wrap<RealT,1>(sfc_flux_dir_nir),
                                                    wrap<RealT,1>(sfc_flux_dif_vis), wrap<RealT,1>(sfc_flux_dif_nir));
        amrex::Gpu::streamSynchronize();
        return;
    }

    // Band 10 straddles the near-IR and visible, so divide contributions from band 10 between both broadband sums
    // TODO: Hard-coding these band indices is really bad practice. If the bands ever were to change (like when
    // the RRTMG bands were re-ordered for RRTMGP), we would be using the wrong bands for the IR and UV/VIS. This
    // should be refactored to grab the correct bands by specifying appropriate wavenumber rather than index.
    //sfc_flux_dir_nir(i) = sum(sw_bnd_flux_dir(i+1,kbot,1:9))   + myhalf * sw_bnd_flux_dir(i+1,kbot,10);
    //sfc_flux_dir_vis(i) = sum(sw_bnd_flux_dir(i+1,kbot,11:14)) + myhalf * sw_bnd_flux_dir(i+1,kbot,10);
    //sfc_flux_dif_nir(i) = sum(sw_bnd_flux_dif(i+1,kbot,1:9))   + myhalf * sw_bnd_flux_dif(i+1,kbot,10);
    //sfc_flux_dif_vis(i) = sum(sw_bnd_flux_dif(i+1,kbot,11:14)) + myhalf * sw_bnd_flux_dif(i+1,kbot,10);

    // Initialize sums over bands
    Kokkos::deep_copy(sfc_flux_dir_nir, 0);
    Kokkos::deep_copy(sfc_flux_dir_vis, 0);
    Kokkos::deep_copy(sfc_flux_dif_nir, 0);
    Kokkos::deep_copy(sfc_flux_dif_vis, 0);

    // Threshold between visible and infrared is amrex::Real(0.7) micron, or 14286 cm^-one
    const RealT visible_wavenumber_threshold = amrex::Real(14286.0);
    auto wavenumber_limits = k_dist_sw_k->get_band_lims_wavenumber();
    Kokkos::parallel_for(ncol, KOKKOS_LAMBDA(const int icol)
    {
        for (int ibnd = 0; ibnd < nswbands; ++ibnd) {
            // Wavenumber is in the visible if it is above the visible wavenumber
            // threshold, and in the infrared if it is below the threshold
            const bool is_visible_wave1 = (wavenumber_limits(0, ibnd) > visible_wavenumber_threshold ? true : false);
            const bool is_visible_wave2 = (wavenumber_limits(1, ibnd) > visible_wavenumber_threshold ? true : false);

            if (is_visible_wave1 && is_visible_wave2) {
                // Entire band is in the visible
                sfc_flux_dir_vis(icol) += sw_bnd_flux_dir(icol,kbot,ibnd);
                sfc_flux_dif_vis(icol) += sw_bnd_flux_dif(icol,kbot,ibnd);
            } else if (!is_visible_wave1 && !is_visible_wave2) {
                // Entire band is in the longwave (near-infrared)
                sfc_flux_dir_nir(icol) += sw_bnd_flux_dir(icol,kbot,ibnd);
                sfc_flux_dif_nir(icol) += sw_bnd_flux_dif(icol,kbot,ibnd);
            } else {
                // Band straddles the visible to near-infrared transition, so put myhalf
                // the flux in visible and myhalf in near-infrared fluxes
                sfc_flux_dir_vis(icol) += myhalf * sw_bnd_flux_dir(icol,kbot,ibnd);
                sfc_flux_dif_vis(icol) += myhalf * sw_bnd_flux_dif(icol,kbot,ibnd);
                sfc_flux_dir_nir(icol) += myhalf * sw_bnd_flux_dir(icol,kbot,ibnd);
                sfc_flux_dif_nir(icol) += myhalf * sw_bnd_flux_dif(icol,kbot,ibnd);
            }
        }
    });
}


namespace lw_detail {

// dst = a copy in AMReX device memory of the view v
template <typename T, int N, typename View>
void
copy_table (ap::DeviceArray<T,N>& dst, View const& v)
{
    static_assert(View::rank() == N, "copy_table: rank mismatch");
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
    std::array<int,N> n;
    for (int d = 0; d < N; ++d) { n[d] = int(v.extent(d)); }
    dst.define(h.data(), n);
}

// The constants of get_col_dry, which RRTMGP lets the host model set
void
set_constants (ap::RadTables<RealT>& t)
{
    using const_t = rrtmgp_constants<RealT>;
    t.grav   = const_t::grav;
    t.m_dry  = const_t::m_dry;
    t.m_h2o  = const_t::m_h2o;
    t.avogad = const_t::avogad;
}

// A copy of the tables of RRTMGP's loaded k-distribution and cloud optics, to check
// those that init_tables reads
std::unique_ptr<ap::RadTables<RealT>>
make_tables (gas_optics_t const& k, cloud_optics_t& co)
{
    auto t = std::make_unique<ap::RadTables<RealT>>();

    // Gas optics
    t->nband       = k.get_nband();
    t->ngpt        = k.get_ngpt();
    t->ngas        = k.get_ngas();
    t->nflav       = k.get_nflav();
    t->neta        = k.get_neta();
    t->npres       = k.get_npres();
    t->ntemp       = k.get_ntemp();
    t->nPlanckTemp = k.get_nPlanckTemp();
    t->gas_names   = k.gas_names;
    auto is_key_h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), k.is_key);
    for (int i = 0; i < int(is_key_h.extent(0)); ++i) {
        if (is_key_h(i)) { t->key_gas_names.push_back(k.gas_names[i]); }
    }
    t->temp_ref_min        = k.temp_ref_min;
    t->temp_ref_max        = k.temp_ref_max;
    t->temp_ref_delta      = k.temp_ref_delta;
    t->press_ref_log_delta = k.press_ref_log_delta;
    t->press_ref_trop_log  = k.press_ref_trop_log;
    t->totplnk_delta       = k.totplnk_delta;
    copy_table(t->band_lims_gpoint, k.get_band_lims_gpoint());
    copy_table(t->gpoint_bands    , k.get_gpoint_bands());
    copy_table(t->flavor          , k.flavor);
    copy_table(t->gpoint_flavor   , k.gpoint_flavor);
    copy_table(t->press_ref_log   , k.press_ref_log);
    copy_table(t->temp_ref        , k.temp_ref);
    copy_table(t->vmr_ref         , k.vmr_ref);
    copy_table(t->kmajor          , k.kmajor);
    if (k.planck_frac.is_allocated()) { copy_table(t->planck_frac, k.planck_frac); }
    if (k.totplnk    .is_allocated()) { copy_table(t->totplnk    , k.totplnk    ); }
    if (k.krayl      .is_allocated()) { copy_table(t->krayl      , k.krayl      ); }
    if (k.solar_src  .is_allocated()) { copy_table(t->solar_src  , k.solar_src  ); }
    copy_table(t->band_lims_wvn, k.get_band_lims_wavenumber());
    auto copy_minor = [] (auto& m, auto const& kminor, auto const& minor_limits_gpt,
                          auto const& minor_scales_with_density, auto const& scale_by_complement,
                          auto const& idx_minor, auto const& idx_minor_scaling, auto const& kminor_start) {
        copy_table(m.kminor                   , kminor);
        copy_table(m.minor_limits_gpt         , minor_limits_gpt);
        copy_table(m.minor_scales_with_density, minor_scales_with_density);
        copy_table(m.scale_by_complement      , scale_by_complement);
        copy_table(m.idx_minor                , idx_minor);
        copy_table(m.idx_minor_scaling        , idx_minor_scaling);
        copy_table(m.kminor_start             , kminor_start);
    };
    copy_minor(t->minor[0], k.kminor_lower, k.minor_limits_gpt_lower, k.minor_scales_with_density_lower,
               k.scale_by_complement_lower, k.idx_minor_lower, k.idx_minor_scaling_lower, k.kminor_start_lower);
    copy_minor(t->minor[1], k.kminor_upper, k.minor_limits_gpt_upper, k.minor_scales_with_density_upper,
               k.scale_by_complement_upper, k.idx_minor_upper, k.idx_minor_scaling_upper, k.kminor_start_upper);

    set_constants(*t);

    // Cloud optics, with the ice roughness that get_cloud_optics_lw sets
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(co.lut_extliq.is_allocated(),
                                     "rrtmgp: the AMReX drivers need the lookup-table cloud optics");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(co.get_nband() == t->nband,
                                     "rrtmgp: cloud optics and k-distribution have different bands");
    co.set_ice_roughness(2);
    t->icergh        = co.icergh;
    t->liq_nsteps    = co.liq_nsteps;
    t->ice_nsteps    = co.ice_nsteps;
    t->liq_step_size = co.liq_step_size;
    t->ice_step_size = co.ice_step_size;
    t->radliq_lwr    = co.radliq_lwr;
    t->radliq_upr    = co.radliq_upr;
    t->radice_lwr    = co.radice_lwr;
    t->radice_upr    = co.radice_upr;
    copy_table(t->lut_extliq, co.lut_extliq);
    copy_table(t->lut_ssaliq, co.lut_ssaliq);
    copy_table(t->lut_asyliq, co.lut_asyliq);
    copy_table(t->lut_extice, co.lut_extice);
    copy_table(t->lut_ssaice, co.lut_ssaice);
    copy_table(t->lut_asyice, co.lut_asyice);

    return t;
}

void
init_tables (gas_concs_t const& gas_concs, std::string const& kdist_file,
             std::string const& cloud_file, bool lw)
{
    BL_PROFILE("rrtmgp::load_tables");
    auto& tables = lw ? lw_tables : sw_tables;
    tables = ap::load_tables(kdist_file, cloud_file, gas_concs.gas_name, lw);
    set_constants(*tables);

    // With "both", check them against RRTMGP's, bit for bit
    const std::string name = lw ? "LW" : "SW";
    if ((lw ? lw_driver : sw_driver) == LWImpl::Both) {
        auto const diffs = lw ? ap::diff_tables(*tables, *make_tables(*k_dist_lw_k, *cloud_optics_lw_k))
                              : ap::diff_tables(*tables, *make_tables(*k_dist_sw_k, *cloud_optics_sw_k));
        if (diffs.empty()) {
            amrex::Print() << "rrtmgp: the AMReX " << name << " tables are the same as RRTMGP's\n";
        } else {
            amrex::Print() << "rrtmgp: WARNING: the AMReX " << name << " tables differ from RRTMGP's in";
            for (auto const& d : diffs) { amrex::Print() << " " << d; }
            amrex::Print() << "\n";
        }
    }
}

// The SW of rrtmgp_main with RRTMGP's classes: cloud optics, their subcolumn sampling and rrtmgp_sw
void
sw_kokkos (const int ncol, const int nlay,
           real2d_k& p_lay, real2d_k& t_lay, real2d_k& p_lev, real2d_k& t_lev,
           gas_concs_t& gas_concs, real2d_k& sfc_alb_dir, real2d_k& sfc_alb_dif, real1d_k& mu0,
           real2d_k& lwp, real2d_k& iwp, real2d_k& rel, real2d_k& rei, real2d_k& cldfrac,
           fluxes_t& fluxes_sw, fluxes_broadband_t& clnclrsky_fluxes_sw,
           fluxes_broadband_t& clrsky_fluxes_sw, fluxes_broadband_t& clnsky_fluxes_sw,
           const RealT tsi_scaling, const bool do_subcol_sampling,
           const bool extra_clnclrsky_diag, const bool extra_clnsky_diag)
{
    auto nswbands = k_dist_sw_k->get_nband();

    // Setup aerosol optical properties
    optical_props2_t aerosol_sw;
    aerosol_sw.init(k_dist_sw_k->get_band_lims_wavenumber());
    aerosol_sw.alloc_2str(ncol, nlay);

    // Convert cloud physical properties to optical properties for input to RRTMGP
    optical_props2_t clouds_sw = get_cloud_optics_sw(ncol, nlay,
                                                     *cloud_optics_sw_k, *k_dist_sw_k,
                                                     lwp, iwp, rel, rei);
    // Do subcolumn sampling to map bands -> gpoints based on cloud fraction and overlap assumption;
    // This implements the Monte Carlo Independent Column Approximation by mapping only a single
    // subcolumn (cloud state) to each gpoint.
    auto nswgpts = k_dist_sw_k->get_ngpt();
    auto clouds_sw_gpt = get_subsampled_clouds(ncol, nlay, nswbands, nswgpts,
                                               clouds_sw, *k_dist_sw_k, cldfrac, p_lay,
                                               do_subcol_sampling);

    rrtmgp_sw(ncol, nlay,
              *k_dist_sw_k, p_lay, t_lay, p_lev, t_lev, gas_concs,
              sfc_alb_dir, sfc_alb_dif, mu0, aerosol_sw, clouds_sw_gpt,
              fluxes_sw, clnclrsky_fluxes_sw, clrsky_fluxes_sw, clnsky_fluxes_sw,
              tsi_scaling, extra_clnclrsky_diag, extra_clnsky_diag);
}

// The same with the AMReX driver, on the memory of the views
void
sw_amrex (const int ncol, const int nlay,
          real2d_k const& p_lay, real2d_k const& t_lay, real2d_k const& p_lev, real2d_k const& t_lev,
          gas_concs_t const& gas_concs, real2d_k const& sfc_alb_dir, real2d_k const& sfc_alb_dif,
          real1d_k const& mu0,
          real2d_k const& lwp, real2d_k const& iwp, real2d_k const& rel, real2d_k const& rei,
          real2d_k const& cldfrac, ap::SWFluxes<RealT> const& fluxes, const RealT tsi_scaling,
          const bool do_subcol_sampling, const bool extra_clnclrsky_diag, const bool extra_clnsky_diag)
{
    // The inputs may have been written by Kokkos kernels, which run on Kokkos's own stream
    Kokkos::fence();
    ap::rrtmgp_sw<RealT>(*sw_tables, ncol, nlay,
                         wrap<RealT const,2>(p_lay), wrap<RealT const,2>(t_lay),
                         wrap<RealT const,2>(p_lev), wrap<RealT const,2>(t_lev),
                         wrap<RealT const,3>(gas_concs.concs), gas_concs.gas_name,
                         wrap<RealT const,2>(sfc_alb_dir), wrap<RealT const,2>(sfc_alb_dif),
                         wrap<RealT const,1>(mu0),
                         wrap<RealT const,2>(lwp), wrap<RealT const,2>(iwp),
                         wrap<RealT const,2>(rel), wrap<RealT const,2>(rei),
                         wrap<RealT const,2>(cldfrac), do_subcol_sampling, tsi_scaling,
                         fluxes, extra_clnclrsky_diag, extra_clnsky_diag);
    // The Kokkos kernels that follow may read the fluxes
    amrex::Gpu::streamSynchronize();
}

// The LW of rrtmgp_main with RRTMGP's classes: cloud optics, their subcolumn sampling and rrtmgp_lw
void
lw_kokkos (const int ncol, const int nlay,
           real2d_k& p_lay, real2d_k& t_lay, real2d_k& p_lev, real2d_k& t_lev,
           gas_concs_t& gas_concs, real1d_k& t_sfc, real1d_k& sfc_emis, real1d_k& lw_src,
           real2d_k& lwp, real2d_k& iwp, real2d_k& rel, real2d_k& rei, real2d_k& cldfrac,
           fluxes_t& fluxes_lw, fluxes_broadband_t& clnclrsky_fluxes_lw,
           fluxes_broadband_t& clrsky_fluxes_lw, fluxes_broadband_t& clnsky_fluxes_lw,
           const bool do_subcol_sampling, const bool extra_clnclrsky_diag, const bool extra_clnsky_diag)
{
    // Setup aerosol optical properties
    optical_props1_t aerosol_lw;
    aerosol_lw.init(k_dist_lw_k->get_band_lims_wavenumber());
    aerosol_lw.alloc_1scl(ncol, nlay);

    // Convert cloud physical properties to optical properties for input to RRTMGP
    optical_props1_t clouds_lw = get_cloud_optics_lw(ncol, nlay,
                                                     *cloud_optics_lw_k, *k_dist_lw_k,
                                                     lwp, iwp, rel, rei);

    // Do subcolumn sampling to map bands -> gpoints based on cloud fraction and overlap assumption;
    // This implements the Monte Carlo Independent Column Approximation by mapping only a single
    // subcolumn (cloud state) to each gpoint.
    auto nlwbands = k_dist_lw_k->get_nband();
    auto nlwgpts  = k_dist_lw_k->get_ngpt();
    auto clouds_lw_gpt = get_subsampled_clouds(ncol, nlay, nlwbands, nlwgpts,
                                               clouds_lw, *k_dist_lw_k, cldfrac, p_lay,
                                               do_subcol_sampling);

    rrtmgp_lw(ncol, nlay,
              *k_dist_lw_k, p_lay, t_lay, p_lev, t_lev,
              t_sfc, sfc_emis, lw_src,
              gas_concs, aerosol_lw, clouds_lw_gpt,
              fluxes_lw, clnclrsky_fluxes_lw, clrsky_fluxes_lw, clnsky_fluxes_lw,
              extra_clnclrsky_diag, extra_clnsky_diag);
}

// The same with the AMReX driver, on the memory of the views
void
lw_amrex (const int ncol, const int nlay,
          real2d_k const& p_lay, real2d_k const& t_lay, real2d_k const& p_lev, real2d_k const& t_lev,
          gas_concs_t const& gas_concs, real1d_k const& t_sfc, real1d_k const& sfc_emis,
          real2d_k const& lwp, real2d_k const& iwp, real2d_k const& rel, real2d_k const& rei,
          real2d_k const& cldfrac, ap::LWFluxes<RealT> const& fluxes,
          const bool do_subcol_sampling, const bool extra_clnclrsky_diag, const bool extra_clnsky_diag)
{
    // The inputs were written by Kokkos kernels, which run on Kokkos's own stream
    Kokkos::fence();
    ap::rrtmgp_lw<RealT>(*lw_tables, ncol, nlay,
                         wrap<RealT const,2>(p_lay), wrap<RealT const,2>(t_lay),
                         wrap<RealT const,2>(p_lev), wrap<RealT const,2>(t_lev),
                         wrap<RealT const,1>(t_sfc), wrap<RealT const,1>(sfc_emis),
                         wrap<RealT const,3>(gas_concs.concs), gas_concs.gas_name,
                         wrap<RealT const,2>(lwp), wrap<RealT const,2>(iwp),
                         wrap<RealT const,2>(rel), wrap<RealT const,2>(rei),
                         wrap<RealT const,2>(cldfrac), do_subcol_sampling,
                         fluxes, extra_clnclrsky_diag, extra_clnsky_diag);
    // The Kokkos kernels that follow read the fluxes
    amrex::Gpu::streamSynchronize();
}

} // namespace lw_detail


void
rrtmgp_main (const int ncol, const int nlay,
             real2d_k& p_lay, real2d_k& t_lay,
             real2d_k& p_lev, real2d_k& t_lev,
             gas_concs_t& gas_concs,
             real2d_k& sfc_alb_dir, real2d_k& sfc_alb_dif, real1d_k& mu0,
             real1d_k& t_sfc      , real1d_k& sfc_emis   , real1d_k& lw_src,
             real2d_k& lwp, real2d_k& iwp,
             real2d_k& rel, real2d_k& rei, real2d_k& cldfrac,
             real2d_k& sw_flux_up, real2d_k& sw_flux_dn, real2d_k& sw_flux_dn_dir,
             real2d_k& lw_flux_up, real2d_k& lw_flux_dn,
             real2d_k& sw_clnclrsky_flux_up, real2d_k& sw_clnclrsky_flux_dn, real2d_k& sw_clnclrsky_flux_dn_dir,
             real2d_k& sw_clrsky_flux_up   , real2d_k& sw_clrsky_flux_dn   , real2d_k& sw_clrsky_flux_dn_dir,
             real2d_k& sw_clnsky_flux_up   , real2d_k& sw_clnsky_flux_dn   , real2d_k& sw_clnsky_flux_dn_dir,
             real2d_k& lw_clnclrsky_flux_up, real2d_k& lw_clnclrsky_flux_dn,
             real2d_k& lw_clrsky_flux_up   , real2d_k& lw_clrsky_flux_dn   ,
             real2d_k& lw_clnsky_flux_up   , real2d_k& lw_clnsky_flux_dn   ,
             real3d_k& sw_bnd_flux_up      , real3d_k& sw_bnd_flux_dn      , real3d_k& sw_bnd_flux_dn_dir,
             real3d_k& lw_bnd_flux_up      , real3d_k& lw_bnd_flux_dn      ,
             const RealT tsi_scaling,
             const bool do_subcol_sampling,
             const bool extra_clnclrsky_diag, const bool extra_clnsky_diag)
{
    // Check if we need to reinitialize the memory pool for larger ncol or nlay
    // This happens with vertical refinement (more layers) or regridding (more columns per chunk)
    // (only the Kokkos versions use the pool)
    if (lw_detail::need_pool() &&
        (static_cast<size_t>(ncol) > pool_max_ncol || static_cast<size_t>(nlay) > pool_max_nlay)) {

        // Finalize old pool (pass false to avoid printing from every MPI rank)
        pool_t::finalize(false);

        // Reinitialize with new larger size using maximum ncol and nlay seen so far
        // This prevents the pool from shrinking and causing heap overwrites
        const size_t ngpt = std::max(lw_detail::sw_ngpt(), lw_detail::lw_ngpt());
        const size_t new_max_ncol = std::max(pool_max_ncol, static_cast<size_t>(ncol));
        const size_t new_max_nlay = std::max(pool_max_nlay, static_cast<size_t>(nlay));
        auto my_size_ref = static_cast<unsigned long>(pool_nvar * new_max_ncol * new_max_nlay * ngpt);
        pool_t::init(my_size_ref);
        pool_max_ncol = new_max_ncol;
        pool_max_nlay = new_max_nlay;
    }

    // Setup pointers to RRTMGP SW fluxes
    fluxes_t fluxes_sw;
    fluxes_sw.flux_up = sw_flux_up;
    fluxes_sw.flux_dn = sw_flux_dn;
    fluxes_sw.flux_dn_dir = sw_flux_dn_dir;
    fluxes_sw.bnd_flux_up = sw_bnd_flux_up;
    fluxes_sw.bnd_flux_dn = sw_bnd_flux_dn;
    fluxes_sw.bnd_flux_dn_dir = sw_bnd_flux_dn_dir;
    // Clean-clear-sky
    fluxes_broadband_t clnclrsky_fluxes_sw;
    clnclrsky_fluxes_sw.flux_up = sw_clnclrsky_flux_up;
    clnclrsky_fluxes_sw.flux_dn = sw_clnclrsky_flux_dn;
    clnclrsky_fluxes_sw.flux_dn_dir = sw_clnclrsky_flux_dn_dir;
    // Clear-sky
    fluxes_broadband_t clrsky_fluxes_sw;
    clrsky_fluxes_sw.flux_up = sw_clrsky_flux_up;
    clrsky_fluxes_sw.flux_dn = sw_clrsky_flux_dn;
    clrsky_fluxes_sw.flux_dn_dir = sw_clrsky_flux_dn_dir;
    // Clean-sky
    fluxes_broadband_t clnsky_fluxes_sw;
    clnsky_fluxes_sw.flux_up = sw_clnsky_flux_up;
    clnsky_fluxes_sw.flux_dn = sw_clnsky_flux_dn;
    clnsky_fluxes_sw.flux_dn_dir = sw_clnsky_flux_dn_dir;

    // Setup pointers to RRTMGP LW fluxes
    fluxes_t fluxes_lw;
    fluxes_lw.flux_up = lw_flux_up;
    fluxes_lw.flux_dn = lw_flux_dn;
    fluxes_lw.bnd_flux_up = lw_bnd_flux_up;
    fluxes_lw.bnd_flux_dn = lw_bnd_flux_dn;
    // Clean-clear-sky
    fluxes_broadband_t clnclrsky_fluxes_lw;
    clnclrsky_fluxes_lw.flux_up = lw_clnclrsky_flux_up;
    clnclrsky_fluxes_lw.flux_dn = lw_clnclrsky_flux_dn;
    // Clear-sky
    fluxes_broadband_t clrsky_fluxes_lw;
    clrsky_fluxes_lw.flux_up = lw_clrsky_flux_up;
    clrsky_fluxes_lw.flux_dn = lw_clrsky_flux_dn;
    // Clean-sky
    fluxes_broadband_t clnsky_fluxes_lw;
    clnsky_fluxes_lw.flux_up = lw_clnsky_flux_up;
    clnsky_fluxes_lw.flux_dn = lw_clnsky_flux_dn;

    using lw_detail::timed_solve;
    using lw_detail::wrap;

    // Do shortwave, with the driver chosen by erf.rad_sw_driver; with "both" the AMReX
    // driver writes into separate fluxes, which are compared with those of the Kokkos one
    using lw_detail::sw_driver_stats;
    auto run_sw_amrex = [&] (amrex_port::SWFluxes<RealT> const& f) {
        BL_PROFILE("rrtmgp::sw_driver_amrex");
        lw_detail::sw_amrex(ncol, nlay, p_lay, t_lay, p_lev, t_lev, gas_concs, sfc_alb_dir, sfc_alb_dif, mu0,
                            lwp, iwp, rel, rei, cldfrac, f, tsi_scaling,
                            do_subcol_sampling, extra_clnclrsky_diag, extra_clnsky_diag);
    };
    if (sw_driver == LWImpl::AMReX) {
        amrex_port::SWFluxes<RealT> f;
        f.flux_up               = wrap<RealT,2>(sw_flux_up);
        f.flux_dn               = wrap<RealT,2>(sw_flux_dn);
        f.flux_dn_dir           = wrap<RealT,2>(sw_flux_dn_dir);
        f.bnd_flux_up           = wrap<RealT,3>(sw_bnd_flux_up);
        f.bnd_flux_dn           = wrap<RealT,3>(sw_bnd_flux_dn);
        f.bnd_flux_dn_dir       = wrap<RealT,3>(sw_bnd_flux_dn_dir);
        f.clrsky_flux_up        = wrap<RealT,2>(sw_clrsky_flux_up);
        f.clrsky_flux_dn        = wrap<RealT,2>(sw_clrsky_flux_dn);
        f.clrsky_flux_dn_dir    = wrap<RealT,2>(sw_clrsky_flux_dn_dir);
        f.clnclrsky_flux_up     = wrap<RealT,2>(sw_clnclrsky_flux_up);
        f.clnclrsky_flux_dn     = wrap<RealT,2>(sw_clnclrsky_flux_dn);
        f.clnclrsky_flux_dn_dir = wrap<RealT,2>(sw_clnclrsky_flux_dn_dir);
        f.clnsky_flux_up        = wrap<RealT,2>(sw_clnsky_flux_up);
        f.clnsky_flux_dn        = wrap<RealT,2>(sw_clnsky_flux_dn);
        f.clnsky_flux_dn_dir    = wrap<RealT,2>(sw_clnsky_flux_dn_dir);
        sw_driver_stats.t_amrex += timed_solve([&] () { run_sw_amrex(f); });
    } else {
        sw_driver_stats.t_kokkos += timed_solve([&] () {
            BL_PROFILE("rrtmgp::sw_driver_kokkos");
            lw_detail::sw_kokkos(ncol, nlay, p_lay, t_lay, p_lev, t_lev, gas_concs, sfc_alb_dir, sfc_alb_dif, mu0,
                                 lwp, iwp, rel, rei, cldfrac,
                                 fluxes_sw, clnclrsky_fluxes_sw, clrsky_fluxes_sw, clnsky_fluxes_sw,
                                 tsi_scaling, do_subcol_sampling, extra_clnclrsky_diag, extra_clnsky_diag);
        });
        if (sw_driver == LWImpl::Both) {
            const int nlev = nlay+1;
            const int nbnd = k_dist_sw_k->get_nband();
            amrex_port::ScratchArray<RealT,2> up(ncol, nlev), dn(ncol, nlev), dir(ncol, nlev);
            amrex_port::ScratchArray<RealT,3> bnd_up(ncol, nlev, nbnd), bnd_dn(ncol, nlev, nbnd), bnd_dir(ncol, nlev, nbnd);
            amrex_port::ScratchArray<RealT,2> clrsky_up(ncol, nlev), clrsky_dn(ncol, nlev), clrsky_dir(ncol, nlev);
            amrex_port::ScratchArray<RealT,2> clnclrsky_up(ncol, nlev), clnclrsky_dn(ncol, nlev), clnclrsky_dir(ncol, nlev);
            amrex_port::ScratchArray<RealT,2> clnsky_up(ncol, nlev), clnsky_dn(ncol, nlev), clnsky_dir(ncol, nlev);
            amrex_port::SWFluxes<RealT> f{up.array(), dn.array(), dir.array(),
                                          bnd_up.array(), bnd_dn.array(), bnd_dir.array(),
                                          clrsky_up.array(), clrsky_dn.array(), clrsky_dir.array(),
                                          clnclrsky_up.array(), clnclrsky_dn.array(), clnclrsky_dir.array(),
                                          clnsky_up.array(), clnsky_dn.array(), clnsky_dir.array()};
            sw_driver_stats.t_amrex += timed_solve([&] () { run_sw_amrex(f); });

            auto diff = [&] (auto const& kokkos_flux, auto const& amrex_flux) {
                constexpr int N = std::decay_t<decltype(amrex_flux)>::rank;
                return amrex_port::max_rel_diff<RealT,N>(wrap<RealT const,N>(kokkos_flux), amrex_flux, ncol);
            };
            RealT d = std::max({diff(sw_flux_up, f.flux_up), diff(sw_flux_dn, f.flux_dn),
                                diff(sw_flux_dn_dir, f.flux_dn_dir),
                                diff(sw_bnd_flux_up, f.bnd_flux_up), diff(sw_bnd_flux_dn, f.bnd_flux_dn),
                                diff(sw_bnd_flux_dn_dir, f.bnd_flux_dn_dir),
                                diff(sw_clrsky_flux_up, f.clrsky_flux_up), diff(sw_clrsky_flux_dn, f.clrsky_flux_dn),
                                diff(sw_clrsky_flux_dn_dir, f.clrsky_flux_dn_dir)});
            if (extra_clnclrsky_diag) {
                d = std::max({d, diff(sw_clnclrsky_flux_up, f.clnclrsky_flux_up),
                                 diff(sw_clnclrsky_flux_dn, f.clnclrsky_flux_dn),
                                 diff(sw_clnclrsky_flux_dn_dir, f.clnclrsky_flux_dn_dir)});
            }
            if (extra_clnsky_diag) {
                d = std::max({d, diff(sw_clnsky_flux_up, f.clnsky_flux_up),
                                 diff(sw_clnsky_flux_dn, f.clnsky_flux_dn),
                                 diff(sw_clnsky_flux_dn_dir, f.clnsky_flux_dn_dir)});
            }
            sw_driver_stats.max_rel_diff = std::max(sw_driver_stats.max_rel_diff, d);
        }
    }
    ++sw_driver_stats.ncalls;

    // Do longwave, with the driver chosen by erf.rad_lw_driver; with "both" the AMReX
    // driver writes into separate fluxes, which are compared with those of the Kokkos one
    using lw_detail::driver_stats;
    auto run_lw_amrex = [&] (amrex_port::LWFluxes<RealT> const& f) {
        BL_PROFILE("rrtmgp::lw_driver_amrex");
        lw_detail::lw_amrex(ncol, nlay, p_lay, t_lay, p_lev, t_lev, gas_concs, t_sfc, sfc_emis,
                            lwp, iwp, rel, rei, cldfrac, f,
                            do_subcol_sampling, extra_clnclrsky_diag, extra_clnsky_diag);
    };
    if (lw_driver == LWImpl::AMReX) {
        amrex_port::LWFluxes<RealT> f;
        f.flux_up           = wrap<RealT,2>(lw_flux_up);
        f.flux_dn           = wrap<RealT,2>(lw_flux_dn);
        f.bnd_flux_up       = wrap<RealT,3>(lw_bnd_flux_up);
        f.bnd_flux_dn       = wrap<RealT,3>(lw_bnd_flux_dn);
        f.clrsky_flux_up    = wrap<RealT,2>(lw_clrsky_flux_up);
        f.clrsky_flux_dn    = wrap<RealT,2>(lw_clrsky_flux_dn);
        f.clnclrsky_flux_up = wrap<RealT,2>(lw_clnclrsky_flux_up);
        f.clnclrsky_flux_dn = wrap<RealT,2>(lw_clnclrsky_flux_dn);
        f.clnsky_flux_up    = wrap<RealT,2>(lw_clnsky_flux_up);
        f.clnsky_flux_dn    = wrap<RealT,2>(lw_clnsky_flux_dn);
        driver_stats.t_amrex += timed_solve([&] () { run_lw_amrex(f); });
    } else {
        driver_stats.t_kokkos += timed_solve([&] () {
            BL_PROFILE("rrtmgp::lw_driver_kokkos");
            lw_detail::lw_kokkos(ncol, nlay, p_lay, t_lay, p_lev, t_lev, gas_concs, t_sfc, sfc_emis, lw_src,
                                 lwp, iwp, rel, rei, cldfrac,
                                 fluxes_lw, clnclrsky_fluxes_lw, clrsky_fluxes_lw, clnsky_fluxes_lw,
                                 do_subcol_sampling, extra_clnclrsky_diag, extra_clnsky_diag);
        });
        if (lw_driver == LWImpl::Both) {
            const int nlev = nlay+1;
            const int nbnd = k_dist_lw_k->get_nband();
            amrex_port::ScratchArray<RealT,2> up(ncol, nlev), dn(ncol, nlev);
            amrex_port::ScratchArray<RealT,3> bnd_up(ncol, nlev, nbnd), bnd_dn(ncol, nlev, nbnd);
            amrex_port::ScratchArray<RealT,2> clrsky_up(ncol, nlev), clrsky_dn(ncol, nlev);
            amrex_port::ScratchArray<RealT,2> clnclrsky_up(ncol, nlev), clnclrsky_dn(ncol, nlev);
            amrex_port::ScratchArray<RealT,2> clnsky_up(ncol, nlev), clnsky_dn(ncol, nlev);
            amrex_port::LWFluxes<RealT> f{up.array(), dn.array(), bnd_up.array(), bnd_dn.array(),
                                          clrsky_up.array(), clrsky_dn.array(),
                                          clnclrsky_up.array(), clnclrsky_dn.array(),
                                          clnsky_up.array(), clnsky_dn.array()};
            driver_stats.t_amrex += timed_solve([&] () { run_lw_amrex(f); });

            auto diff = [&] (auto const& kokkos_flux, auto const& amrex_flux) {
                constexpr int N = std::decay_t<decltype(amrex_flux)>::rank;
                return amrex_port::max_rel_diff<RealT,N>(wrap<RealT const,N>(kokkos_flux), amrex_flux, ncol);
            };
            RealT d = std::max({diff(lw_flux_up, f.flux_up), diff(lw_flux_dn, f.flux_dn),
                                diff(lw_bnd_flux_up, f.bnd_flux_up), diff(lw_bnd_flux_dn, f.bnd_flux_dn),
                                diff(lw_clrsky_flux_up, f.clrsky_flux_up), diff(lw_clrsky_flux_dn, f.clrsky_flux_dn)});
            if (extra_clnclrsky_diag) {
                d = std::max({d, diff(lw_clnclrsky_flux_up, f.clnclrsky_flux_up),
                                 diff(lw_clnclrsky_flux_dn, f.clnclrsky_flux_dn)});
            }
            if (extra_clnsky_diag) {
                d = std::max({d, diff(lw_clnsky_flux_up, f.clnsky_flux_up),
                                 diff(lw_clnsky_flux_dn, f.clnsky_flux_dn)});
            }
            driver_stats.max_rel_diff = std::max(driver_stats.max_rel_diff, d);
        }
    }
    ++driver_stats.ncalls;
}


int3d_k
get_subcolumn_mask (const int ncol,
                    const int nlay,
                    const int ngpt,
                    real2d_k& cldf,
                    const int overlap_option,
                    int1d_k& seeds)
{
    // Routine will return subcolumn mask with values of 0 indicating no cloud, 1 indicating cloud
    int3d_k subcolumn_mask("subcolumn_mask", ncol, nlay, ngpt);

    // Subcolumn generators are a means for producing a variable x(i,j,k), where
    //
    //     c(i,j,k) = 1 for x(i,j,k) >  1 - cldf(i,j)
    //     c(i,j,k) = 0 for x(i,j,k) <= 1 - cldf(i,j)
    //
    // I am going to call this "cldx" to be just slightly less ambiguous
    real3d_k cldx("cldx", ncol, nlay, ngpt);

    // Apply overlap assumption to set cldx
    if (overlap_option == 0) {  // Dummy mask, always cloudy
        Kokkos::deep_copy(cldx, 1);
    } else {  // Default case, maximum-random overlap
        // Maximum-random overlap:
        // Uses essentially the algorithm described in eq (14) in Raisanen et al. 2004,
        // https://rmets.onlinelibrary.wiley.com/doi/epdf/amrex::Real(10.1256)/qj.03.99. Also the same
        // algorithm used in RRTMG implementation of maximum-random overlap (see
        // https://github.com/AER-RC/RRTMG_SW/blob/master/src/mcica_subcol_gen_sw.f90)
        //
        // First, fill cldx with random numbers.
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay, ngpt}),
                             KOKKOS_LAMBDA (int icol, int ilay, int igpt)
        {
            conv::Random rand(seeds(icol) + ilay*ngpt + igpt);
            cldx(icol,ilay,igpt) = rand.genFP<RealT>();
        });

        // Step down columns and apply algorithm from eq (14)
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, ngpt}),
                             KOKKOS_LAMBDA (int icol, int igpt)
        {
            for (int ilay = 1; ilay < nlay; ilay++) {
                // Check cldx in level above and see if it satisfies conditions to create a cloudy subcolumn
                if (cldx(icol,ilay-1,igpt) > one - cldf(icol,ilay-1)) {
                    // Cloudy subcolumn above, use same random number here so that clouds in these two adjacent
                    // layers are maximimally overlapped
                    cldx(icol,ilay,igpt) = cldx(icol,ilay-1,igpt);
                } else {
                    // Cloud-less above, use new random number so that clouds are distributed
                    // randomly in this layer. Need to scale new random number to range
                    // [0, one - cldf(ilay-1)] because we have artificially changed the distribution
                    // of random numbers in this layer with the above branch of the conditional,
                    // which would otherwise inflate cloud fraction in this layer.
                    cldx(icol,ilay,igpt) = cldx(icol,ilay  ,igpt) * (one - cldf(icol,ilay-1));
                }
            }
        });
    }

    // Use cldx array to create subcolumn mask
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay, ngpt}),
                             KOKKOS_LAMBDA (int icol, int ilay, int igpt)
    {
        if (cldx(icol,ilay,igpt) > one - cldf(icol,ilay)) {
            subcolumn_mask(icol,ilay,igpt) = 1;
        } else {
            subcolumn_mask(icol,ilay,igpt) = 0;
        }
    });
    return subcolumn_mask;
}


void
rrtmgp_sw (const int ncol,
           const int nlay,
           gas_optics_t& k_dist,
           real2d_k& p_lay, real2d_k& t_lay,
           real2d_k& p_lev, real2d_k& t_lev,
           gas_concs_t& gas_concs,
           real2d_k& sfc_alb_dir, real2d_k& sfc_alb_dif,
           real1d_k& mu0,
           optical_props2_t& aerosol,
           optical_props2_t& clouds,
           fluxes_t& fluxes,
           fluxes_broadband_t& clnclrsky_fluxes,
           fluxes_broadband_t& clrsky_fluxes,
           fluxes_broadband_t& clnsky_fluxes,
           const RealT tsi_scaling,
           const bool extra_clnclrsky_diag,
           const bool extra_clnsky_diag)
{
    // Get problem sizes
    int nbnd = k_dist.get_nband();
    int ngpt = k_dist.get_ngpt();
    int ngas = gas_concs.get_num_gases();

    // Associate local pointers for fluxes
    auto& flux_up = fluxes.flux_up;
    auto& flux_dn = fluxes.flux_dn;
    auto& flux_dn_dir = fluxes.flux_dn_dir;
    auto& bnd_flux_up = fluxes.bnd_flux_up;
    auto& bnd_flux_dn = fluxes.bnd_flux_dn;
    auto& bnd_flux_dn_dir = fluxes.bnd_flux_dn_dir;
    auto& clnclrsky_flux_up = clnclrsky_fluxes.flux_up;
    auto& clnclrsky_flux_dn = clnclrsky_fluxes.flux_dn;
    auto& clnclrsky_flux_dn_dir = clnclrsky_fluxes.flux_dn_dir;
    auto& clrsky_flux_up = clrsky_fluxes.flux_up;
    auto& clrsky_flux_dn = clrsky_fluxes.flux_dn;
    auto& clrsky_flux_dn_dir = clrsky_fluxes.flux_dn_dir;
    auto& clnsky_flux_up = clnsky_fluxes.flux_up;
    auto& clnsky_flux_dn = clnsky_fluxes.flux_dn;
    auto& clnsky_flux_dn_dir = clnsky_fluxes.flux_dn_dir;

    // Reset fluxes to zero
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nlay+1}),
                             KOKKOS_LAMBDA (int icol, int ilev)
    {
        flux_up    (icol,ilev) = 0;
        flux_dn    (icol,ilev) = 0;
        flux_dn_dir(icol,ilev) = 0;
        clrsky_flux_up    (icol,ilev) = 0;
        clrsky_flux_dn    (icol,ilev) = 0;
        clrsky_flux_dn_dir(icol,ilev) = 0;
    });
    if (extra_clnclrsky_diag) {
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nlay+1}),
                             KOKKOS_LAMBDA (int icol, int ilev)
        {
            clnclrsky_flux_up    (icol,ilev) = 0;
            clnclrsky_flux_dn    (icol,ilev) = 0;
            clnclrsky_flux_dn_dir(icol,ilev) = 0;
        });
    }
    if (extra_clnsky_diag) {
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nlay+1}),
                             KOKKOS_LAMBDA (int icol, int ilev)
        {
            clnsky_flux_up    (icol,ilev) = 0;
            clnsky_flux_dn    (icol,ilev) = 0;
            clnsky_flux_dn_dir(icol,ilev) = 0;
        });
    }
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay+1, nbnd}),
                         KOKKOS_LAMBDA (int icol, int ilev, int ibnd)
    {
        bnd_flux_up    (icol,ilev,ibnd) = 0;
        bnd_flux_dn    (icol,ilev,ibnd) = 0;
        bnd_flux_dn_dir(icol,ilev,ibnd) = 0;
    });

    // Get daytime indices
    int1d_k dayIndices("dayIndices", ncol);
    Kokkos::deep_copy(dayIndices, -1);

    // Serialized for now.
    int nday = 0;
    Kokkos::parallel_reduce(1, KOKKOS_LAMBDA(int, int& nday_inner)
    {
        for (int icol = 0; icol < ncol; ++icol) {
            if (mu0(icol) > 0) {
                dayIndices(nday_inner++) = icol;
            }
        }
    }, Kokkos::Sum<int>(nday));

    // Copy data back to the device
    if (nday == 0) {
        // No daytime columns in this chunk, skip the rest of this routine
        return;
    }

    // Subset mu0
    real1d_k mu0_day("mu0_day", nday);
    Kokkos::parallel_for(nday, KOKKOS_LAMBDA(int iday)
    {
        mu0_day(iday) = mu0(dayIndices(iday));
    });

    // subset state variables
    real2d_k p_lay_day("p_lay_day", nday, nlay);
    real2d_k t_lay_day("t_lay_day", nday, nlay);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, nlay}),
                         KOKKOS_LAMBDA (int iday, int ilay)
    {
        p_lay_day(iday,ilay) = p_lay(dayIndices(iday),ilay);
        t_lay_day(iday,ilay) = t_lay(dayIndices(iday),ilay);
    });
    real2d_k p_lev_day("p_lev_day", nday, nlay+1);
    real2d_k t_lev_day("t_lev_day", nday, nlay+1);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, nlay+1}),
                         KOKKOS_LAMBDA (int iday, int ilay)
    {
        p_lev_day(iday,ilay) = p_lev(dayIndices(iday),ilay);
        t_lev_day(iday,ilay) = t_lev(dayIndices(iday),ilay);
    });

    // Subset gases
    auto gas_names = gas_concs.get_gas_names();
    gas_concs_t gas_concs_day;
    gas_concs_day.init(gas_names, nday, nlay);
    for (int igas = 0; igas < ngas; igas++) {
        real2d_k vmr_day("vmr_day", nday, nlay);
        real2d_k vmr("vmr"    , ncol, nlay);
        gas_concs.get_vmr(gas_names[igas], vmr);
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, nlay}),
                         KOKKOS_LAMBDA (int iday, int ilay)
        {
            vmr_day(iday,ilay) = vmr(dayIndices(iday),ilay);
        });
        gas_concs_day.set_vmr(gas_names[igas], vmr_day);
    }

    // Subset aerosol optics
    optical_props2_t aerosol_day;
    aerosol_day.init(k_dist.get_band_lims_wavenumber());
    aerosol_day.alloc_2str(nday, nlay);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {nday, nlay, nbnd}),
                         KOKKOS_LAMBDA (int iday, int ilay, int ibnd)
    {
        aerosol_day.tau(iday,ilay,ibnd) = aerosol.tau(dayIndices(iday),ilay,ibnd);
        aerosol_day.ssa(iday,ilay,ibnd) = aerosol.ssa(dayIndices(iday),ilay,ibnd);
        aerosol_day.g  (iday,ilay,ibnd) = aerosol.g  (dayIndices(iday),ilay,ibnd);
    });

    // Subset cloud optics
    // TODO: nbnd -> ngpt once we pass sub-sampled cloud state
    optical_props2_t clouds_day;
    clouds_day.init(k_dist.get_band_lims_wavenumber(), k_dist.get_band_lims_gpoint());
    clouds_day.alloc_2str(nday, nlay);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {nday, nlay, ngpt}),
                         KOKKOS_LAMBDA (int iday, int ilay, int igpt)
    {
        clouds_day.tau(iday,ilay,igpt) = clouds.tau(dayIndices(iday),ilay,igpt);
        clouds_day.ssa(iday,ilay,igpt) = clouds.ssa(dayIndices(iday),ilay,igpt);
        clouds_day.g  (iday,ilay,igpt) = clouds.g  (dayIndices(iday),ilay,igpt);
    });

    // RRTMGP assumes surface albedos have a screwy dimension ordering
    // for some strange reason, so we need to transpose these; also do
    // daytime subsetting in the same kernel
    real2d_k sfc_alb_dir_T("sfc_alb_dir", nbnd, nday);
    real2d_k sfc_alb_dif_T("sfc_alb_dif", nbnd, nday);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nbnd, nday}),
                         KOKKOS_LAMBDA (int ibnd, int icol)
    {
        sfc_alb_dir_T(ibnd,icol) = sfc_alb_dir(dayIndices(icol),ibnd);
        sfc_alb_dif_T(ibnd,icol) = sfc_alb_dif(dayIndices(icol),ibnd);
    });

    // Temporaries we need for daytime-only fluxes
    real2d_k flux_up_day("flux_up_day", nday, nlay+1);
    real2d_k flux_dn_day("flux_dn_day", nday, nlay+1);
    real2d_k flux_dn_dir_day("flux_dn_dir_day", nday, nlay+1);
    real3d_k bnd_flux_up_day("bnd_flux_up_day", nday, nlay+1, nbnd);
    real3d_k bnd_flux_dn_day("bnd_flux_dn_day", nday, nlay+1, nbnd);
    real3d_k bnd_flux_dn_dir_day("bnd_flux_dn_dir_day", nday, nlay+1, nbnd);
    fluxes_t fluxes_day;
    fluxes_day.flux_up         = flux_up_day;
    fluxes_day.flux_dn         = flux_dn_day;
    fluxes_day.flux_dn_dir     = flux_dn_dir_day;
    fluxes_day.bnd_flux_up     = bnd_flux_up_day;
    fluxes_day.bnd_flux_dn     = bnd_flux_dn_day;
    fluxes_day.bnd_flux_dn_dir = bnd_flux_dn_dir_day;

    // Allocate space for optical properties
    optical_props2_t optics;
    optics.alloc_2str(nday, nlay, k_dist);

    optical_props2_t optics_no_aerosols;
    if (extra_clnsky_diag) {
        // Allocate space for optical properties (no aerosols)
        optics_no_aerosols.alloc_2str(nday, nlay, k_dist);
    }

    // Limit temperatures for gas optics look-up tables
    real2d_k t_lay_limited("t_lay_limited", nday, nlay);
    limit_to_bounds_2d(t_lay_day, k_dist_sw_k->get_temp_min(),
                       k_dist_sw_k->get_temp_max(), t_lay_limited);

    // Do gas optics
    real2d_k toa_flux("toa_flux", nday, ngpt);
    real3d_k col_gas("col_gas", ncol, nlay, k_dist.get_ngas()+1);
    bool top_at_1 = false;
    Kokkos::parallel_reduce(1, KOKKOS_LAMBDA(int, bool& val)
    {
        val |= p_lay(0, 0) < p_lay(0, nlay-1);
    }, Kokkos::LOr<bool>(top_at_1));

    k_dist.gas_optics(nday, nlay, top_at_1, p_lay_day, p_lev_day,
                      t_lay_limited, gas_concs_day, col_gas, optics, toa_flux);
    if (extra_clnsky_diag) {
        k_dist.gas_optics(nday, nlay, top_at_1, p_lay_day, p_lev_day,
                          t_lay_limited, gas_concs_day, col_gas, optics_no_aerosols, toa_flux);
    }

    // Apply tsi_scaling
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, ngpt}),
                         KOKKOS_LAMBDA (int iday, int igpt)
    {
        toa_flux(iday,igpt) = tsi_scaling * toa_flux(iday,igpt);
    });

    if (extra_clnclrsky_diag) {
        // Compute clear-clean-sky (just gas) fluxes on daytime columns
        rte_sw(optics, top_at_1, mu0_day, toa_flux, sfc_alb_dir_T, sfc_alb_dif_T, fluxes_day);
        // Expand daytime fluxes to all columns
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, nlay+1}),
                         KOKKOS_LAMBDA (int iday, int ilev)
        {
            int icol = dayIndices(iday);
            clnclrsky_flux_up    (icol,ilev) = flux_up_day    (iday,ilev);
            clnclrsky_flux_dn    (icol,ilev) = flux_dn_day    (iday,ilev);
            clnclrsky_flux_dn_dir(icol,ilev) = flux_dn_dir_day(iday,ilev);
        });
    }

    // Combine gas and aerosol optics
    aerosol_day.delta_scale();
    aerosol_day.increment(optics);

    // Compute clearsky (gas + aerosol) fluxes on daytime columns
    rte_sw(optics, top_at_1, mu0_day, toa_flux, sfc_alb_dir_T, sfc_alb_dif_T, fluxes_day);

    // Expand daytime fluxes to all columns
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, nlay+1}),
                         KOKKOS_LAMBDA (int iday, int ilev)
    {
        int icol = dayIndices(iday);
        clrsky_flux_up    (icol,ilev) = flux_up_day    (iday,ilev);
        clrsky_flux_dn    (icol,ilev) = flux_dn_day    (iday,ilev);
        clrsky_flux_dn_dir(icol,ilev) = flux_dn_dir_day(iday,ilev);
    });

    // Now merge in cloud optics and do allsky calculations

    // Combine gas and cloud optics
    clouds_day.delta_scale();
    clouds_day.increment(optics);

    // Compute fluxes on daytime columns
    rte_sw(optics, top_at_1, mu0_day, toa_flux, sfc_alb_dir_T, sfc_alb_dif_T, fluxes_day);

    // Expand daytime fluxes to all columns
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, nlay+1}),
                         KOKKOS_LAMBDA (int iday, int ilev)
    {
        int icol = dayIndices(iday);
        flux_up    (icol,ilev) = flux_up_day    (iday,ilev);
        flux_dn    (icol,ilev) = flux_dn_day    (iday,ilev);
        flux_dn_dir(icol,ilev) = flux_dn_dir_day(iday,ilev);
    });
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {nday, nlay+1, nbnd}),
                         KOKKOS_LAMBDA (int iday, int ilev, int ibnd)
    {
        int icol = dayIndices(iday);
        bnd_flux_up    (icol,ilev,ibnd) = bnd_flux_up_day    (iday,ilev,ibnd);
        bnd_flux_dn    (icol,ilev,ibnd) = bnd_flux_dn_day    (iday,ilev,ibnd);
        bnd_flux_dn_dir(icol,ilev,ibnd) = bnd_flux_dn_dir_day(iday,ilev,ibnd);
    });

    if (extra_clnsky_diag) {
        // First increment clouds in optics_no_aerosols
        clouds_day.increment(optics_no_aerosols);
        // Compute cleansky (gas + clouds) fluxes on daytime columns
        rte_sw(optics_no_aerosols, top_at_1, mu0_day, toa_flux, sfc_alb_dir_T, sfc_alb_dif_T, fluxes_day);
        // Expand daytime fluxes to all columns
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {nday, nlay+1}),
                         KOKKOS_LAMBDA (int iday, int ilev)
        {
            int icol = dayIndices(iday);
            clnsky_flux_up    (icol,ilev) = flux_up_day    (iday,ilev);
            clnsky_flux_dn    (icol,ilev) = flux_dn_day    (iday,ilev);
            clnsky_flux_dn_dir(icol,ilev) = flux_dn_dir_day(iday,ilev);
        });
    }
}


namespace lw_detail {

/*
 * FluxesBroadbandK::reduce with the AMReX kernels: the spectral fluxes up and down,
 * (ncol,nlev,ngpt), summed into the broadband fluxes that are allocated. There is no
 * direct beam in the LW.
 */
void
reduce_amrex (fluxes_broadband_t const& fluxes, ap::Array<RealT const,3> const& gpt_flux_up,
              ap::Array<RealT const,3> const& gpt_flux_dn, optical_props1_t const& /*spectral_disc*/)
{
    const int ncol = gpt_flux_up.extent(0);
    const int nlev = gpt_flux_up.extent(1);
    const int ngpt = gpt_flux_up.extent(2);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!fluxes.flux_dn_dir.is_allocated(),
                                     "reduce: requesting direct downward flux but this hasn't been supplied");

    if (fluxes.flux_up.is_allocated()) { ap::sum_broadband<RealT>(ncol, nlev, ngpt, gpt_flux_up, wrap<RealT,2>(fluxes.flux_up)); }
    if (fluxes.flux_dn.is_allocated()) { ap::sum_broadband<RealT>(ncol, nlev, ngpt, gpt_flux_dn, wrap<RealT,2>(fluxes.flux_dn)); }
    if (fluxes.flux_net.is_allocated()) {
        // Reuse down and up results if possible
        if (fluxes.flux_dn.is_allocated() && fluxes.flux_up.is_allocated()) {
            ap::net_broadband<RealT>(ncol, nlev, wrap<RealT const,2>(fluxes.flux_dn), wrap<RealT const,2>(fluxes.flux_up),
                                     wrap<RealT,2>(fluxes.flux_net));
        } else {
            ap::net_broadband<RealT>(ncol, nlev, ngpt, gpt_flux_dn, gpt_flux_up, wrap<RealT,2>(fluxes.flux_net));
        }
    }
}

// FluxesBybandK::reduce with the AMReX kernels: the broadband fluxes, then those by band
void
reduce_amrex (fluxes_t const& fluxes, ap::Array<RealT const,3> const& gpt_flux_up,
              ap::Array<RealT const,3> const& gpt_flux_dn, optical_props1_t const& spectral_disc)
{
    const int ncol = gpt_flux_up.extent(0);
    const int nlev = gpt_flux_up.extent(1);
    const int nbnd = fluxes.bnd_flux_up.extent(2);

    reduce_amrex(static_cast<fluxes_broadband_t const&>(fluxes), gpt_flux_up, gpt_flux_dn, spectral_disc);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!fluxes.bnd_flux_dn_dir.is_allocated(),
                                     "reduce: requesting direct downward flux by band but this hasn't been supplied");
    auto const band2gpt = wrap<int const,2>(spectral_disc.get_band_lims_gpoint());
    if (fluxes.bnd_flux_up.is_allocated()) {
        ap::sum_byband<RealT>(ncol, nlev, nbnd, band2gpt, gpt_flux_up, wrap<RealT,3>(fluxes.bnd_flux_up));
    }
    if (fluxes.bnd_flux_dn.is_allocated()) {
        ap::sum_byband<RealT>(ncol, nlev, nbnd, band2gpt, gpt_flux_dn, wrap<RealT,3>(fluxes.bnd_flux_dn));
    }
    if (fluxes.bnd_flux_net.is_allocated()) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(fluxes.bnd_flux_dn.is_allocated() && fluxes.bnd_flux_up.is_allocated(),
                                         "reduce: bnd_flux_net requested but bnd_flux_dn or bnd_flux_up not allocated.");
        ap::net_byband<RealT>(ncol, nlev, nbnd, wrap<RealT const,3>(fluxes.bnd_flux_dn),
                              wrap<RealT const,3>(fluxes.bnd_flux_up), wrap<RealT,3>(fluxes.bnd_flux_net));
    }
}

/*
 * The steps of RRTMGP's rte_lw (mo_rte_lw.h) with the AMReX port of the solver and
 * of the reduction to broadband and by-band fluxes.
 */
template <class FluxesType>
void
rte_lw_amrex (int max_gauss_pts,
              real2d_k const& gauss_Ds, real2d_k const& gauss_wts,
              optical_props1_t const& optical_props, bool top_at_1,
              source_func_t const& sources, real2d_k const& sfc_emis,
              FluxesType& fluxes)
{
    BL_PROFILE("rrtmgp::rte_lw_amrex");

    const int ncol  = optical_props.get_ncol();
    const int nlay  = optical_props.get_nlay();
    const int ngpt  = optical_props.get_ngpt();
    const int nband = optical_props.get_nband();

    // ERF does not pass n_gauss_angles to rte_lw, which then uses one angle
    const int n_quad_angs = 1;
    AMREX_ALWAYS_ASSERT(n_quad_angs <= max_gauss_pts);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(fluxes.are_desired(), "rte_lw_amrex: no space allocated for fluxes");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(sources.get_ncol() == ncol && sources.get_nlay() == nlay &&
                                     sources.get_ngpt() == ngpt,
                                     "rte_lw_amrex: sources and optical properties inconsistently sized");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(int(sfc_emis.extent(0)) == nband && int(sfc_emis.extent(1)) == ncol,
                                     "rte_lw_amrex: sfc_emis inconsistently sized");
    optical_props.validate();

    // The inputs were written by Kokkos kernels, which run on Kokkos's own stream
    Kokkos::fence();

    ap::ScratchArray<RealT,3> gpt_flux_up_s (ncol, nlay+1, ngpt);
    ap::ScratchArray<RealT,3> gpt_flux_dn_s (ncol, nlay+1, ngpt);
    ap::ScratchArray<RealT,2> sfc_emis_gpt_s(ncol, ngpt);
    ap::ScratchArray<RealT,1> Ds_s          (n_quad_angs);
    ap::ScratchArray<RealT,1> wts_s         (n_quad_angs);
    auto const& gpt_flux_up  = gpt_flux_up_s.array();
    auto const& gpt_flux_dn  = gpt_flux_dn_s.array();
    auto const& sfc_emis_gpt = sfc_emis_gpt_s.array();
    auto const& Ds           = Ds_s.array();
    auto const& wts          = wts_s.array();

    // Lower boundary condition -- expand surface emissivity by band to gpoints
    ap::expand_and_transpose<RealT>(ncol, nband,
                                    wrap<int const,2>(optical_props.get_band_lims_gpoint()),
                                    wrap<RealT const,2>(sfc_emis), sfc_emis_gpt);

    // Upper boundary condition: zero incident diffuse flux
    ap::apply_BC<RealT>(ncol, nlay, ngpt, top_at_1, gpt_flux_dn);

    auto const gDs  = wrap<RealT const,2>(gauss_Ds);
    auto const gwts = wrap<RealT const,2>(gauss_wts);
    amrex::ParallelFor(n_quad_angs, [=] AMREX_GPU_DEVICE (int i) noexcept
    {
        Ds (i) = gDs (i,n_quad_angs - 1);
        wts(i) = gwts(i,n_quad_angs - 1);
    });

    ap::lw_solver_noscat_GaussQuad<RealT>(ncol, nlay, ngpt, top_at_1, n_quad_angs,
                                          ap::real1d<RealT>(Ds.p, n_quad_angs),
                                          ap::real1d<RealT>(wts.p, n_quad_angs),
                                          wrap<RealT const,3>(optical_props.tau),
                                          wrap<RealT const,3>(sources.lay_source),
                                          wrap<RealT const,3>(sources.lev_source_inc),
                                          wrap<RealT const,3>(sources.lev_source_dec),
                                          sfc_emis_gpt,
                                          wrap<RealT const,2>(sources.sfc_source),
                                          gpt_flux_up, gpt_flux_dn);

    // ...and reduce spectral fluxes to desired output quantities
    reduce_amrex(fluxes, ap::Array<RealT const,3>(gpt_flux_up.p, ncol, nlay+1, ngpt),
                 ap::Array<RealT const,3>(gpt_flux_dn.p, ncol, nlay+1, ngpt), optical_props);

    // The Kokkos kernels that follow read the fluxes
    amrex::Gpu::streamSynchronize();
}

// A view with the same shape as v, or an unallocated one if v is unallocated
template <typename View>
View
same_shape (View const& v)
{
    return v.is_allocated() ? View(v.label() + "_amrex", v.layout()) : View();
}

fluxes_broadband_t
scratch_fluxes (fluxes_broadband_t const& f)
{
    fluxes_broadband_t s;
    s.flux_up     = same_shape(f.flux_up);
    s.flux_dn     = same_shape(f.flux_dn);
    s.flux_net    = same_shape(f.flux_net);
    s.flux_dn_dir = same_shape(f.flux_dn_dir);
    return s;
}

fluxes_t
scratch_fluxes (fluxes_t const& f)
{
    fluxes_t s;
    s.flux_up         = same_shape(f.flux_up);
    s.flux_dn         = same_shape(f.flux_dn);
    s.flux_net        = same_shape(f.flux_net);
    s.flux_dn_dir     = same_shape(f.flux_dn_dir);
    s.bnd_flux_up     = same_shape(f.bnd_flux_up);
    s.bnd_flux_dn     = same_shape(f.bnd_flux_dn);
    s.bnd_flux_net    = same_shape(f.bnd_flux_net);
    s.bnd_flux_dn_dir = same_shape(f.bnd_flux_dn_dir);
    return s;
}

RealT
max_rel_diff (fluxes_broadband_t const& a, fluxes_broadband_t const& b, int ncol)
{
    return std::max({max_rel_diff(a.flux_up , b.flux_up , ncol),
                     max_rel_diff(a.flux_dn , b.flux_dn , ncol),
                     max_rel_diff(a.flux_net, b.flux_net, ncol)});
}

RealT
max_rel_diff (fluxes_t const& a, fluxes_t const& b, int ncol)
{
    return std::max({max_rel_diff(a.flux_up     , b.flux_up     , ncol),
                     max_rel_diff(a.flux_dn     , b.flux_dn     , ncol),
                     max_rel_diff(a.flux_net    , b.flux_net    , ncol),
                     max_rel_diff(a.bnd_flux_up , b.bnd_flux_up , ncol),
                     max_rel_diff(a.bnd_flux_dn , b.bnd_flux_dn , ncol),
                     max_rel_diff(a.bnd_flux_net, b.bnd_flux_net, ncol)});
}

// Run the LW solver chosen by erf.rad_lw_solver
template <class FluxesType>
void
run_rte_lw (int max_gauss_pts,
            real2d_k const& gauss_Ds, real2d_k const& gauss_wts,
            optical_props1_t const& optical_props, bool top_at_1,
            source_func_t const& sources, real2d_k const& sfc_emis,
            FluxesType& fluxes)
{
    if (lw_solver == LWImpl::AMReX) {
        lw_stats.t_amrex += timed_solve([&] () {
            rte_lw_amrex(max_gauss_pts, gauss_Ds, gauss_wts, optical_props, top_at_1, sources, sfc_emis, fluxes);
        });
    } else {
        lw_stats.t_kokkos += timed_solve([&] () {
            BL_PROFILE("rrtmgp::rte_lw_kokkos");
            rte_lw(max_gauss_pts, gauss_Ds, gauss_wts, optical_props, top_at_1, sources, sfc_emis, fluxes);
        });
        if (lw_solver == LWImpl::Both) {
            FluxesType fluxes_amrex = scratch_fluxes(fluxes);
            lw_stats.t_amrex += timed_solve([&] () {
                rte_lw_amrex(max_gauss_pts, gauss_Ds, gauss_wts, optical_props, top_at_1, sources, sfc_emis, fluxes_amrex);
            });
            lw_stats.max_rel_diff = std::max(lw_stats.max_rel_diff,
                                             max_rel_diff(fluxes, fluxes_amrex, optical_props.get_ncol()));
        }
    }
    ++lw_stats.ncalls;
}

/*
 * Run a ported gas-optics kernel that adds into tau(ngpt,nlay,ncol): the Kokkos
 * version, the AMReX version, or both, where the AMReX version adds into a copy of
 * the incoming tau and only the Kokkos result is kept.
 */
template <typename TauT, typename FK, typename FA>
void
run_tau_kernel (LWImpl impl, KernelStats& stats, TauT const& tau, FK&& kokkos_f, FA&& amrex_f)
{
    auto amrex_synced = [&] (auto const& tau_out) {
        // The inputs were written by Kokkos kernels, which run on Kokkos's own stream
        Kokkos::fence();
        amrex_f(tau_out);
        // The Kokkos kernels that follow read tau
        amrex::Gpu::streamSynchronize();
    };

    if (impl == LWImpl::AMReX) {
        stats.t_amrex += timed_solve([&] () { amrex_synced(tau); });
    } else if (impl == LWImpl::Kokkos) {
        stats.t_kokkos += timed_solve([&] () { kokkos_f(tau); });
    } else {
        auto tau_amrex = pool_t::template alloc<RealT>(tau.extent(0), tau.extent(1), tau.extent(2));
        Kokkos::deep_copy(tau_amrex, tau);
        stats.t_kokkos += timed_solve([&] () { kokkos_f(tau); });
        stats.t_amrex  += timed_solve([&] () { amrex_synced(tau_amrex); });
        stats.max_rel_diff = std::max(stats.max_rel_diff,
                                      max_rel_diff(tau, tau_amrex, int(tau.extent(0))));
        pool_t::dealloc(tau_amrex);
    }
    ++stats.ncalls;
}

// Add the major-species optical depths into tau, with the kernel chosen by erf.rad_lw_gas_major
template <typename ColMixT, typename FmajorT, typename JetaT, typename TropoT,
          typename JtempT, typename JpressT, typename TauT>
void
run_gas_optical_depths_major (gas_optics_t const& k, int ncol, int nlay, int nbnd, int ngpt,
                              ColMixT const& col_mix, FmajorT const& fmajor, JetaT const& jeta,
                              TropoT const& tropo, JtempT const& jtemp, JpressT const& jpress,
                              TauT const& tau)
{
    const int nflav = k.get_nflav();
    const int neta  = k.get_neta();
    const int npres = k.get_npres();
    const int ntemp = k.get_ntemp();

    run_tau_kernel(lw_gas_major, major_stats, tau,
        [&] (auto const& tau_out) {
            BL_PROFILE("rrtmgp::gas_major_kokkos");
            ::gas_optical_depths_major(ncol, nlay, nbnd, ngpt, nflav, neta, npres, ntemp, k.gpoint_flavor,
                                       k.get_band_lims_gpoint(), k.kmajor, col_mix, fmajor, jeta, tropo,
                                       jtemp, jpress, tau_out);
        },
        [&] (auto const& tau_out) {
            BL_PROFILE("rrtmgp::gas_major_amrex");
            ap::gas_optical_depths_major<RealT>(ncol, nlay, ngpt,
                                                wrap<int const,2>(k.gpoint_flavor),
                                                wrap<RealT const,4>(k.kmajor),
                                                wrap<RealT const,4>(col_mix),
                                                wrap<RealT const,6>(fmajor),
                                                wrap<int const,4>(jeta),
                                                wrap<bool const,2>(tropo),
                                                wrap<int const,2>(jtemp),
                                                wrap<int const,2>(jpress),
                                                wrap<RealT,3>(tau_out));
        });
}

/*
 * Add the minor-species optical depths of the lower and then the upper atmosphere
 * into tau, with the kernel chosen by erf.rad_lw_gas_minor. The two calls are
 * timed and compared together.
 */
template <typename FminorT, typename JetaT, typename LayerT, typename JtempT, typename TauT>
void
run_gas_optical_depths_minor (gas_optics_t const& k, int ncol, int nlay, int ngpt, int idx_h2o,
                              real2d_k const& play, real2d_k const& tlay, real3d_k const& col_gas,
                              FminorT const& fminor, JetaT const& jeta,
                              LayerT const& itropo_lower, LayerT const& itropo_upper,
                              JtempT const& jtemp, TauT const& tau)
{
    const int ngas  = k.get_ngas();
    const int nflav = k.get_nflav();
    const int neta  = k.get_neta();
    const int ntemp = k.get_ntemp();
    const int nminorlower  = k.minor_scales_with_density_lower.extent(0);
    const int nminorklower = k.kminor_lower.extent(0);
    const int nminorupper  = k.minor_scales_with_density_upper.extent(0);
    const int nminorkupper = k.kminor_upper.extent(0);

    run_tau_kernel(lw_gas_minor, minor_stats, tau,
        [&] (auto const& tau_out) {
            BL_PROFILE("rrtmgp::gas_minor_kokkos");
            // Minor species - lower
            int idx_tropo = 0;
            ::gas_optical_depths_minor(k.max_gpt_diff_lower, ncol, nlay, ngpt, ngas, nflav, ntemp, neta, nminorlower, nminorklower,
                                       idx_h2o, idx_tropo, k.gpoint_flavor, k.kminor_lower, k.minor_limits_gpt_lower,
                                       k.minor_scales_with_density_lower, k.scale_by_complement_lower, k.idx_minor_lower,
                                       k.idx_minor_scaling_lower, k.kminor_start_lower, play,  tlay, col_gas, fminor,
                                       jeta, itropo_lower, jtemp, tau_out);
            // Minor species - upper
            idx_tropo = 1;
            ::gas_optical_depths_minor(k.max_gpt_diff_upper, ncol, nlay, ngpt, ngas, nflav, ntemp, neta, nminorupper, nminorkupper,
                                       idx_h2o, idx_tropo, k.gpoint_flavor, k.kminor_upper, k.minor_limits_gpt_upper,
                                       k.minor_scales_with_density_upper, k.scale_by_complement_upper, k.idx_minor_upper,
                                       k.idx_minor_scaling_upper, k.kminor_start_upper, play, tlay, col_gas, fminor,
                                       jeta, itropo_upper, jtemp, tau_out);
        },
        [&] (auto const& tau_out) {
            BL_PROFILE("rrtmgp::gas_minor_amrex");
            auto minor = [&] (int idx_tropo, auto const& kminor, auto const& minor_limits_gpt,
                              auto const& minor_scales_with_density, auto const& scale_by_complement,
                              auto const& idx_minor, auto const& idx_minor_scaling, auto const& kminor_start,
                              LayerT const& layer_limits)
            {
                ap::gas_optical_depths_minor<RealT>(ncol, nlay, idx_h2o, idx_tropo,
                                                    wrap<int const,2>(k.gpoint_flavor),
                                                    wrap<RealT const,3>(kminor),
                                                    wrap<int const,2>(minor_limits_gpt),
                                                    wrap<bool const,1>(minor_scales_with_density),
                                                    wrap<bool const,1>(scale_by_complement),
                                                    wrap<int const,1>(idx_minor),
                                                    wrap<int const,1>(idx_minor_scaling),
                                                    wrap<int const,1>(kminor_start),
                                                    wrap<RealT const,2>(play),
                                                    wrap<RealT const,2>(tlay),
                                                    wrap<RealT const,3>(col_gas),
                                                    wrap<RealT const,5>(fminor),
                                                    wrap<int const,4>(jeta),
                                                    wrap<int const,2>(layer_limits),
                                                    wrap<int const,2>(jtemp),
                                                    wrap<RealT,3>(tau_out));
            };
            minor(0, k.kminor_lower, k.minor_limits_gpt_lower, k.minor_scales_with_density_lower,
                  k.scale_by_complement_lower, k.idx_minor_lower, k.idx_minor_scaling_lower,
                  k.kminor_start_lower, itropo_lower);
            minor(1, k.kminor_upper, k.minor_limits_gpt_upper, k.minor_scales_with_density_upper,
                  k.scale_by_complement_upper, k.idx_minor_upper, k.idx_minor_scaling_upper,
                  k.kminor_start_upper, itropo_upper);
        });
}

// The layer limits of the lower and upper atmosphere, from the start of compute_tau_absorption
template <typename TropoT, typename LayerT>
void
tropo_layer_limits_kokkos (int ncol, int nlay, bool top_at_1, TropoT const& tropo, real2d_k const& play,
                           LayerT const& itropo_lower, LayerT const& itropo_upper)
{
    int huge  = std::numeric_limits<int>::max();
    int small = std::numeric_limits<int>::min();

    if (top_at_1) {

        Kokkos::parallel_for( ncol , KOKKOS_LAMBDA (int icol) {
            itropo_lower(icol,1) = nlay - 1;
            {
                int minloc = huge;
                RealT mn = (RealT) huge;
                for (int i=0; i<nlay; i++) {
                    if ( tropo(icol,i) ) {
                        if (play(icol,i) < mn) {
                            minloc = i;
                        }
                        mn = Kokkos::fmin(mn,play(icol,i));
                    }
                }
                itropo_lower(icol,0) = minloc;
            }

            itropo_upper(icol,0) = 0;
            {
                int maxloc = small;
                RealT mx = (RealT) small;
                for (int i=0; i<nlay; i++) {
                    if ( !tropo(icol,i) ) {
                        if (play(icol,i) > mx) {
                            maxloc = i;
                        }
                        mx = Kokkos::fmax(mx,play(icol,i));
                    }
                }
                itropo_upper(icol,1) = maxloc;
            }
        });

    } else {  // top_at_1

        Kokkos::parallel_for( ncol , KOKKOS_LAMBDA ( int icol ) {
            itropo_lower(icol,0) = 0;
            {
                int minloc = huge;
                RealT mn = (RealT) huge;
                for (int i=0; i<nlay; i++) {
                    if ( tropo(icol,i) ) {
                        if (play(icol,i) < mn) {
                            minloc = i;
                        }
                        mn = Kokkos::fmin(mn,play(icol,i));
                    }
                }
                itropo_lower(icol,1) = minloc;
            }

            itropo_upper(icol,1) = nlay-1;
            {
                int maxloc = small;
                RealT mx = (RealT) small;
                for (int i=0; i<nlay; i++) {
                    if ( !tropo(icol,i) ) {
                        if (play(icol,i) > mx) {
                            maxloc = i;
                        }
                        mx = Kokkos::fmax(mx,play(icol,i));
                    }
                }
                itropo_upper(icol,0) = maxloc;
            }
        });

    }  // top_at_1
}

// col_gas(:,:,0) is the dry air column and col_gas(:,:,igas+1) that of gas igas
template <typename VmrT, typename ColDryT, typename ColGasT>
void
fill_col_gas_kokkos (int ncol, int nlay, int ngas, VmrT const& vmr, ColDryT const& col_dry_wk, ColGasT const& col_gas)
{
    // The library's loop macros need LayoutT
    using LayoutT = layout_t;
    FLATTEN_MD_KERNEL2(ncol, nlay, icol, ilay,
      col_gas(icol,ilay,0) = col_dry_wk(icol,ilay);
    );
    FLATTEN_MD_KERNEL3(ncol, nlay, ngas, icol, ilay, igas,
      col_gas(icol,ilay,igas+1) = vmr(icol,ilay,igas) * col_dry_wk(icol,ilay);
    );
}

/*
 * ERF's copy of the LW (internal source) overload of GasOpticsRRTMGPK::gas_optics,
 * with its compute_gas_taus and the free function compute_tau_absorption
 * (Submodules/RRTMGP/cpp/rrtmgp/mo_gas_optics_rrtmgp.h and
 * kernels/mo_gas_optics_kernels.h, RRTMGP_ENABLE_KOKKOS path). It is the same
 * sequence of calls, but the interpolation goes through run_interpolation, the
 * major- and minor-species kernels through run_gas_optical_depths_major and
 * run_gas_optical_depths_minor, and the source function through source_lw, so that
 * they can be swapped for the AMReX ports.
 * Everything else still calls the library. ERF never passes col_dry, so the dry
 * air column is always computed here.
 */
template <typename TropoT, typename ColMixT, typename FmajorT, typename FminorT,
          typename JetaT, typename JtempT, typename JpressT, typename TauT>
void
compute_tau_absorption_lw (gas_optics_t const& k, int ncol, int nlay, int nbnd, int ngpt, int idx_h2o,
                           TropoT const& tropo, ColMixT const& col_mix,
                           FmajorT const& fmajor, FminorT const& fminor,
                           real2d_k const& play, real2d_k const& tlay, real3d_k const& col_gas,
                           JetaT const& jeta, JtempT const& jtemp,
                           JpressT const& jpress, TauT const& tau, bool top_at_1)
{
    auto itropo_lower= pool_t::template alloc<int>(ncol,2);
    auto itropo_upper= pool_t::template alloc<int>(ncol,2);

    // Layer limits of the lower and upper atmosphere
    run_misc(std::tie(itropo_lower, itropo_upper),
        [&] (auto const& lower, auto const& upper) {
            tropo_layer_limits_kokkos(ncol, nlay, top_at_1, tropo, play, lower, upper);
        },
        [&] (auto const& lower, auto const& upper) {
            ap::tropo_layer_limits<RealT>(ncol, nlay, top_at_1, wrap<bool const,2>(tropo), wrap<RealT const,2>(play),
                                          wrap<int,2>(lower), wrap<int,2>(upper));
        });

    // Major species
    run_gas_optical_depths_major(k, ncol, nlay, nbnd, ngpt, col_mix, fmajor, jeta, tropo, jtemp, jpress, tau);

    // Minor species - lower, then upper
    run_gas_optical_depths_minor(k, ncol, nlay, ngpt, idx_h2o, play, tlay, col_gas, fminor, jeta,
                                 itropo_lower, itropo_upper, jtemp, tau);

    pool_t::dealloc(itropo_lower);
    pool_t::dealloc(itropo_upper);
}

/*
 * Interpolation indices and weights for gas optics, with the interpolation chosen
 * by erf.rad_lw_interp. The outputs are overwritten, not added into, so with
 * "both" the AMReX version writes into separate arrays and all seven are compared.
 */
template <typename JtempT, typename FmajorT, typename FminorT, typename ColMixT,
          typename TropoT, typename JetaT, typename JpressT>
void
run_interpolation (gas_optics_t const& k, int ncol, int nlay,
                   real2d_k const& play, real2d_k const& tlay, real3d_k const& col_gas,
                   JtempT const& jtemp, FmajorT const& fmajor, FminorT const& fminor,
                   ColMixT const& col_mix, TropoT const& tropo, JetaT const& jeta, JpressT const& jpress)
{
    const int ngas  = k.get_ngas();
    const int nflav = k.get_nflav();
    const int neta  = k.get_neta();
    const int npres = k.get_npres();
    const int ntemp = k.get_ntemp();

    auto kokkos_interp = [&] (auto const& jt, auto const& fmaj, auto const& fmin, auto const& cm,
                              auto const& tr, auto const& je, auto const& jp) {
        BL_PROFILE("rrtmgp::interp_kokkos");
        ::interpolation(ncol, nlay, ngas, nflav, neta, npres, ntemp, k.flavor, k.press_ref_log, k.temp_ref,
                        k.press_ref_log_delta, k.temp_ref_min, k.temp_ref_delta, k.press_ref_trop_log,
                        k.vmr_ref, play, tlay, col_gas, jt, fmaj, fmin, cm, tr, je, jp);
    };
    auto amrex_interp = [&] (auto const& jt, auto const& fmaj, auto const& fmin, auto const& cm,
                             auto const& tr, auto const& je, auto const& jp) {
        BL_PROFILE("rrtmgp::interp_amrex");
        // The inputs were written by Kokkos kernels, which run on Kokkos's own stream
        Kokkos::fence();
        ap::interpolation<RealT>(ncol, nlay, nflav, neta, npres, ntemp,
                                 wrap<int const,2>(k.flavor),
                                 wrap<RealT const,1>(k.press_ref_log),
                                 wrap<RealT const,1>(k.temp_ref),
                                 k.press_ref_log_delta, k.temp_ref_min,
                                 k.temp_ref_delta, k.press_ref_trop_log,
                                 wrap<RealT const,3>(k.vmr_ref),
                                 wrap<RealT const,2>(play),
                                 wrap<RealT const,2>(tlay),
                                 wrap<RealT const,3>(col_gas),
                                 wrap<int,2>(jt), wrap<RealT,6>(fmaj), wrap<RealT,5>(fmin),
                                 wrap<RealT,4>(cm), wrap<bool,2>(tr), wrap<int,4>(je), wrap<int,2>(jp));
        // The Kokkos kernels that follow read the outputs
        amrex::Gpu::streamSynchronize();
    };

    if (lw_interp == LWImpl::AMReX) {
        interp_stats.t_amrex += timed_solve([&] () {
            amrex_interp(jtemp, fmajor, fminor, col_mix, tropo, jeta, jpress); });
    } else if (lw_interp == LWImpl::Kokkos) {
        interp_stats.t_kokkos += timed_solve([&] () {
            kokkos_interp(jtemp, fmajor, fminor, col_mix, tropo, jeta, jpress); });
    } else {
        auto jtemp_a   = pool_t::template alloc<int>(ncol, nlay);
        auto jpress_a  = pool_t::template alloc<int>(ncol, nlay);
        auto jeta_a    = pool_t::template alloc<int>(2, nflav, ncol, nlay);
        auto tropo_a   = pool_t::template alloc<bool>(ncol, nlay);
        auto fmajor_a  = pool_t::template alloc<RealT>(2,2,2,nflav,ncol,nlay);
        auto col_mix_a = pool_t::template alloc<RealT>(2,nflav,ncol,nlay);
        auto fminor_a  = pool_t::template alloc<RealT>(2,2,nflav,ncol,nlay);
        interp_stats.t_kokkos += timed_solve([&] () {
            kokkos_interp(jtemp, fmajor, fminor, col_mix, tropo, jeta, jpress); });
        interp_stats.t_amrex  += timed_solve([&] () {
            amrex_interp(jtemp_a, fmajor_a, fminor_a, col_mix_a, tropo_a, jeta_a, jpress_a); });
        interp_stats.max_rel_diff = std::max({interp_stats.max_rel_diff,
                                              max_rel_diff(jtemp  , jtemp_a  , ncol),
                                              max_rel_diff(jpress , jpress_a , ncol),
                                              max_rel_diff(tropo  , tropo_a  , ncol),
                                              max_rel_diff(jeta   , jeta_a   , 2),
                                              max_rel_diff(col_mix, col_mix_a, 2),
                                              max_rel_diff(fminor , fminor_a , 2),
                                              max_rel_diff(fmajor , fmajor_a , 2)});
        pool_t::dealloc(fminor_a);
        pool_t::dealloc(col_mix_a);
        pool_t::dealloc(fmajor_a);
        pool_t::dealloc(tropo_a);
        pool_t::dealloc(jeta_a);
        pool_t::dealloc(jpress_a);
        pool_t::dealloc(jtemp_a);
    }
    ++interp_stats.ncalls;
}

/*
 * Planck source functions at the surface, layers and levels, with the
 * compute_Planck_source chosen by erf.rad_lw_planck. The outputs are overwritten,
 * not added into, so with "both" the AMReX version writes into separate arrays.
 */
template <typename FmajorT, typename JetaT, typename TropoT, typename JtempT, typename JpressT,
          typename SfcT, typename SrcT>
void
run_compute_Planck_source (gas_optics_t const& k, int ncol, int nlay, int nbnd, int ngpt,
                           real2d_k const& tlay, real2d_k const& tlev, real1d_k const& tsfc, int sfc_lay,
                           FmajorT const& fmajor, JetaT const& jeta, TropoT const& tropo,
                           JtempT const& jtemp, JpressT const& jpress,
                           SfcT const& sfc_src, SrcT const& lay_src, SrcT const& lev_src_inc, SrcT const& lev_src_dec)
{
    auto kokkos_planck = [&] (auto const& sfc, auto const& lay, auto const& inc, auto const& dec) {
        BL_PROFILE("rrtmgp::planck_kokkos");
        ::compute_Planck_source(ncol, nlay, nbnd, ngpt, k.get_nflav(), k.get_neta(), k.get_npres(), k.get_ntemp(),
                                k.get_nPlanckTemp(), tlay, tlev, tsfc, sfc_lay, fmajor, jeta, tropo, jtemp, jpress,
                                k.get_gpoint_bands(), k.get_band_lims_gpoint(), k.planck_frac, k.temp_ref_min,
                                k.totplnk_delta, k.totplnk, k.gpoint_flavor, sfc, lay, inc, dec);
    };
    auto amrex_planck = [&] (auto const& sfc, auto const& lay, auto const& inc, auto const& dec) {
        BL_PROFILE("rrtmgp::planck_amrex");
        // The inputs were written by Kokkos kernels, which run on Kokkos's own stream
        Kokkos::fence();
        ap::compute_Planck_source<RealT>(ncol, nlay, nbnd, ngpt, k.get_nPlanckTemp(),
                                         wrap<RealT const,2>(tlay),
                                         wrap<RealT const,2>(tlev),
                                         wrap<RealT const,1>(tsfc),
                                         sfc_lay,
                                         wrap<RealT const,6>(fmajor),
                                         wrap<int const,4>(jeta),
                                         wrap<bool const,2>(tropo),
                                         wrap<int const,2>(jtemp),
                                         wrap<int const,2>(jpress),
                                         wrap<int const,1>(k.get_gpoint_bands()),
                                         wrap<RealT const,4>(k.planck_frac),
                                         k.temp_ref_min, k.totplnk_delta,
                                         wrap<RealT const,2>(k.totplnk),
                                         wrap<int const,2>(k.gpoint_flavor),
                                         wrap<RealT,2>(sfc), wrap<RealT,3>(lay),
                                         wrap<RealT,3>(inc), wrap<RealT,3>(dec));
        // The Kokkos kernels that follow read the sources
        amrex::Gpu::streamSynchronize();
    };

    if (lw_planck == LWImpl::AMReX) {
        planck_stats.t_amrex += timed_solve([&] () { amrex_planck(sfc_src, lay_src, lev_src_inc, lev_src_dec); });
    } else if (lw_planck == LWImpl::Kokkos) {
        planck_stats.t_kokkos += timed_solve([&] () { kokkos_planck(sfc_src, lay_src, lev_src_inc, lev_src_dec); });
    } else {
        auto sfc_a = pool_t::template alloc<RealT>(ngpt, ncol);
        auto lay_a = pool_t::template alloc<RealT>(ngpt, nlay, ncol);
        auto inc_a = pool_t::template alloc<RealT>(ngpt, nlay, ncol);
        auto dec_a = pool_t::template alloc<RealT>(ngpt, nlay, ncol);
        planck_stats.t_kokkos += timed_solve([&] () { kokkos_planck(sfc_src, lay_src, lev_src_inc, lev_src_dec); });
        planck_stats.t_amrex  += timed_solve([&] () { amrex_planck(sfc_a, lay_a, inc_a, dec_a); });
        planck_stats.max_rel_diff = std::max({planck_stats.max_rel_diff,
                                              max_rel_diff(sfc_src    , sfc_a, ngpt),
                                              max_rel_diff(lay_src    , lay_a, ngpt),
                                              max_rel_diff(lev_src_inc, inc_a, ngpt),
                                              max_rel_diff(lev_src_dec, dec_a, ngpt)});
        pool_t::dealloc(sfc_a);
        pool_t::dealloc(lay_a);
        pool_t::dealloc(inc_a);
        pool_t::dealloc(dec_a);
    }
    ++planck_stats.ncalls;
}

// sfc_source(icol,igpt) = sfc_source_t(igpt,icol), from GasOpticsRRTMGPK::source
template <typename SfcT, typename SfcOutT>
void
transpose_sfc_source_kokkos (int ncol, int ngpt, SfcT const& sfc_source_t, SfcOutT const& sources_sfc_source)
{
    // The library's loop macros need LayoutT
    using LayoutT = layout_t;
    FLATTEN_MD_KERNEL2(ncol, ngpt, icol, igpt,
      sources_sfc_source(icol,igpt) = sfc_source_t(igpt,icol);
    );
}

/*
 * ERF's copy of GasOpticsRRTMGPK::source, with compute_Planck_source going through
 * run_compute_Planck_source. ERF always passes tlev, so the interpolation of
 * temperature to levels is not needed.
 */
template <typename JtempT, typename JpressT, typename JetaT, typename TropoT, typename FmajorT>
void
source_lw (gas_optics_t const& k, bool top_at_1, int ncol, int nlay, int nbnd, int ngpt,
           real2d_k const& tlay, real1d_k const& tsfc, JtempT const& jtemp, JpressT const& jpress,
           JetaT const& jeta, TropoT const& tropo, FmajorT const& fmajor,
           source_func_t& sources, real2d_k const& tlev)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(tlev.is_allocated(), "source_lw: tlev must be given");

    auto lay_source_t     = pool_t::template alloc<RealT>(ngpt,nlay,ncol);
    auto lev_source_inc_t = pool_t::template alloc<RealT>(ngpt,nlay,ncol);
    auto lev_source_dec_t = pool_t::template alloc<RealT>(ngpt,nlay,ncol);
    auto sfc_source_t     = pool_t::template alloc<RealT>(ngpt     ,ncol);

    // Compute internal (Planck) source functions at layers and levels,
    //  which depend on mapping from spectral space that creates k-distribution.
    int nlayTmp = conv::merge( nlay-1 , 0 , top_at_1 );
    run_compute_Planck_source(k, ncol, nlay, nbnd, ngpt, tlay, tlev, tsfc, nlayTmp, fmajor, jeta, tropo,
                              jtemp, jpress, sfc_source_t, lay_source_t, lev_source_inc_t, lev_source_dec_t);

    // Transpose the sources to (ncol,nlay,ngpt)
    run_misc(std::tie(sources.sfc_source, sources.lay_source, sources.lev_source_inc, sources.lev_source_dec),
        [&] (auto const& sfc, auto const& lay, auto const& inc, auto const& dec) {
            transpose_sfc_source_kokkos(ncol, ngpt, sfc_source_t, sfc);
            ::reorder123x321(ngpt, nlay, ncol, lay_source_t    , lay);
            ::reorder123x321(ngpt, nlay, ncol, lev_source_inc_t, inc);
            ::reorder123x321(ngpt, nlay, ncol, lev_source_dec_t, dec);
        },
        [&] (auto const& sfc, auto const& lay, auto const& inc, auto const& dec) {
            ap::transpose_sfc_source<RealT>(ncol, ngpt, wrap<RealT const,2>(sfc_source_t), wrap<RealT,2>(sfc));
            ap::reorder123x321<RealT>(ngpt, nlay, ncol, wrap<RealT const,3>(lay_source_t    ), wrap<RealT,3>(lay));
            ap::reorder123x321<RealT>(ngpt, nlay, ncol, wrap<RealT const,3>(lev_source_inc_t), wrap<RealT,3>(inc));
            ap::reorder123x321<RealT>(ngpt, nlay, ncol, wrap<RealT const,3>(lev_source_dec_t), wrap<RealT,3>(dec));
        });

    pool_t::dealloc(lay_source_t);
    pool_t::dealloc(lev_source_inc_t);
    pool_t::dealloc(lev_source_dec_t);
    pool_t::dealloc(sfc_source_t);
}

void
gas_optics_lw (gas_optics_t& k, int ncol, int nlay, bool top_at_1,
               real2d_k const& play, real2d_k const& plev, real2d_k const& tlay,
               real1d_k const& tsfc, gas_concs_t const& gas_desc, real3d_k const& col_gas,
               optical_props1_t& optical_props, source_func_t& sources, real2d_k const& tlev)
{
    BL_PROFILE("rrtmgp::gas_optics_lw_erf");

    const int ngpt  = k.get_ngpt();
    const int nband = k.get_nband();
    const int ngas  = k.get_ngas();
    const int nflav = k.get_nflav();
    const int neta  = k.get_neta();
    const int npres = k.get_npres();
    const int ntemp = k.get_ntemp();
    const int nlev  = plev.extent(1);

    // Interpolation coefficients for use in source function
    auto jtemp  = pool_t::template alloc<int>(ncol, nlay);
    auto jpress = pool_t::template alloc<int>(ncol, nlay);
    auto jeta   = pool_t::template alloc<int>(2, nflav, ncol, nlay);
    auto tropo  = pool_t::template alloc<bool>(ncol, nlay);
    auto fmajor = pool_t::template alloc<RealT>(2,2,2,nflav,ncol,nlay);

    // ---- compute_gas_taus ----
    auto tau         = pool_t::template alloc<RealT>(ngpt,nlay,ncol);
    auto tau_rayleigh= pool_t::template alloc<RealT>(ngpt,nlay,ncol);
    auto vmr         = pool_t::template alloc<RealT>(ncol,nlay,ngas);
    auto col_mix     = pool_t::template alloc<RealT>(2,nflav,ncol,nlay);
    auto fminor      = pool_t::template alloc<RealT>(2,2,nflav,ncol,nlay);
    auto g0          = pool_t::template alloc<RealT>(ncol);
    auto col_dry_tmp = pool_t::template alloc<RealT>(ncol, nlev-1);

    if (! k.is_initialized()) { stoprun("ERROR: spectral configuration not loaded"); }
    k.check_key_species_present(gas_desc);

    int idx_h2o = string_loc_in_array("h2o", k.gas_names);

    // The volume mixing ratios, the dry air column and the gas columns, and tau zeroed
    run_misc(std::tie(vmr, g0, col_dry_tmp, col_gas, tau),
        [&] (auto const& vmr_out, auto const& g0_out, auto const& col_dry_out, auto const& col_gas_out,
             auto const& tau_out) {
            for (int igas = 0 ; igas < ngas ; igas++) {
                for (size_t igas2 = 0 ; igas2 < gas_desc.gas_name.size() ; igas2++) {
                    if ( lower_case(k.gas_names[igas]) == lower_case(gas_desc.gas_name[igas2]) ) {
                        auto vmr_slice = Kokkos::subview(vmr_out, Kokkos::ALL, Kokkos::ALL, igas);
                        gas_desc.get_vmr(k.gas_names[igas], vmr_slice);
                    }
                }
            }
            k.get_col_dry(Kokkos::subview(vmr_out, Kokkos::ALL, Kokkos::ALL, idx_h2o), plev, g0_out, col_dry_out);
            fill_col_gas_kokkos(ncol, nlay, ngas, vmr_out, col_dry_out, col_gas_out);
            Kokkos::deep_copy(tau_out, 0);
        },
        [&] (auto const& vmr_out, auto const& g0_out, auto const& col_dry_out, auto const& col_gas_out,
             auto const& tau_out) {
            auto const v = wrap<RealT,3>(vmr_out);
            for (int igas = 0 ; igas < ngas ; igas++) {
                for (size_t igas2 = 0 ; igas2 < gas_desc.gas_name.size() ; igas2++) {
                    if ( lower_case(k.gas_names[igas]) == lower_case(gas_desc.gas_name[igas2]) ) {
                        const int igas_desc = gas_desc.find_gas(k.gas_names[igas]);
                        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(igas_desc != gas_concs_t::GAS_NOT_IN_LIST, "GasConcs::get_vmr; gas not found");
                        ap::get_vmr<RealT>(ncol, nlay, wrap<RealT const,3>(gas_desc.concs), igas_desc, v, igas);
                    }
                }
            }
            using const_t = rrtmgp_constants<RealT>;
            ap::get_col_dry<RealT>(ncol, nlev, wrap<RealT const,3>(vmr_out), idx_h2o, wrap<RealT const,2>(plev),
                                   wrap<RealT,1>(g0_out), wrap<RealT,2>(col_dry_out),
                                   const_t::grav, const_t::m_dry, const_t::m_h2o, const_t::avogad);
            ap::fill_col_gas<RealT>(ncol, nlay, ngas, wrap<RealT const,3>(vmr_out), wrap<RealT const,2>(col_dry_out),
                                    wrap<RealT,3>(col_gas_out));
            ap::set_value(wrap<RealT,3>(tau_out), RealT(0));
        });

    run_interpolation(k, ncol, nlay, play, tlay, col_gas, jtemp, fmajor, fminor, col_mix, tropo, jeta, jpress);

    compute_tau_absorption_lw(k, ncol, nlay, nband, ngpt, idx_h2o, tropo, col_mix, fmajor, fminor,
                              play, tlay, col_gas, jeta, jtemp, jpress, tau, top_at_1);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!k.krayl.is_allocated(), "gas_optics_lw: LW gas optics has no Rayleigh table");
    run_misc(std::tie(optical_props.tau),
        [&] (auto const&) { k.combine_and_reorder(tau, tau_rayleigh, false, optical_props); },
        [&] (auto const& tau_out) {
            // The LW (1scl) combine_and_reorder is a reorder of tau
            ap::reorder123x321<RealT>(ngpt, nlay, ncol, wrap<RealT const,3>(tau), wrap<RealT,3>(tau_out));
        });

    pool_t::dealloc(tau);
    pool_t::dealloc(tau_rayleigh);
    pool_t::dealloc(vmr);
    pool_t::dealloc(col_mix);
    pool_t::dealloc(fminor);
    pool_t::dealloc(g0);
    pool_t::dealloc(col_dry_tmp);

    // ---- back in gas_optics ----
    if (tsfc.extent(0) != size_t(ncol)) { stoprun("gas_optics(): array tsfc has wrong size"); }
    if (sources.get_ncol() != ncol || sources.get_nlay() != nlay || sources.get_ngpt() != ngpt) {
        stoprun("gas_optics%gas_optics: source function arrays inconsistently sized");
    }

    source_lw(k, top_at_1, ncol, nlay, nband, ngpt, tlay, tsfc, jtemp, jpress, jeta, tropo, fmajor, sources, tlev);

    pool_t::dealloc(jtemp);
    pool_t::dealloc(jpress);
    pool_t::dealloc(tropo);
    pool_t::dealloc(fmajor);
    pool_t::dealloc(jeta);
}

/*
 * The LW branch of CloudOpticsK::cloud_optics, from lookup tables. Kokkos runs the
 * library's own cloud_optics; AMReX runs the port in ERF_RRTMGP_AMReXCloudOptics.H.
 * The output tau is overwritten, so with "both" the AMReX version writes into a
 * separate array.
 */
void
run_cloud_optics_lw (cloud_optics_t& co, int ncol, int nlay,
                     real2d_k const& clwp, real2d_k const& ciwp,
                     real2d_k const& reliq, real2d_k const& reice,
                     optical_props1_t& optical_props)
{
    const int nbnd = co.get_nband();

    auto amrex_cloud = [&] (auto const& tau_out) {
        BL_PROFILE("rrtmgp::cloud_amrex");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(co.lut_extliq.is_allocated(),
                                         "rrtmgp: the AMReX cloud optics needs the lookup-table coefficients");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(co.bands_are_equal(optical_props) &&
                                         optical_props.get_nband() == optical_props.get_ngpt(),
                                         "rrtmgp: cloud optics must be requested by band");
        // The inputs were written by Kokkos kernels, which run on Kokkos's own stream
        Kokkos::fence();
        ap::cloud_optics_lw<RealT>(ncol, nlay, nbnd,
                                   wrap<RealT const,2>(clwp), wrap<RealT const,2>(ciwp),
                                   wrap<RealT const,2>(reliq), wrap<RealT const,2>(reice),
                                   co.liq_nsteps, co.liq_step_size, co.radliq_lwr,
                                   wrap<RealT const,2>(co.lut_extliq), wrap<RealT const,2>(co.lut_ssaliq),
                                   wrap<RealT const,2>(co.lut_asyliq),
                                   co.ice_nsteps, co.ice_step_size, co.radice_lwr,
                                   wrap<RealT const,3>(co.lut_extice), wrap<RealT const,3>(co.lut_ssaice),
                                   wrap<RealT const,3>(co.lut_asyice), co.icergh,
                                   wrap<RealT,3>(tau_out));
        // The Kokkos kernels that follow read tau
        amrex::Gpu::streamSynchronize();
    };
    auto kokkos_cloud = [&] () {
        BL_PROFILE("rrtmgp::cloud_kokkos");
        co.cloud_optics(ncol, nlay, clwp, ciwp, reliq, reice, optical_props);
    };

    if (lw_cloud == LWImpl::AMReX) {
        cloud_stats.t_amrex += timed_solve([&] () { amrex_cloud(optical_props.tau); });
    } else if (lw_cloud == LWImpl::Kokkos) {
        cloud_stats.t_kokkos += timed_solve(kokkos_cloud);
    } else {
        auto tau_amrex = pool_t::template alloc<RealT>(ncol, nlay, nbnd);
        cloud_stats.t_kokkos += timed_solve(kokkos_cloud);
        cloud_stats.t_amrex  += timed_solve([&] () { amrex_cloud(tau_amrex); });
        cloud_stats.max_rel_diff = std::max(cloud_stats.max_rel_diff,
                                            max_rel_diff(optical_props.tau, tau_amrex, ncol));
        pool_t::dealloc(tau_amrex);
    }
    ++cloud_stats.ncalls;
}

} // namespace lw_detail


namespace lw_detail {

void
report_kernel_stats (const char* what, const char* unit, LWImpl impl, KernelStats& stats)
{
    if (lw_port_report && stats.ncalls > 0) {
        amrex::Print() << "RRTMGP " << what << " timing on rank 0: " << stats.ncalls << " " << unit;
        if (impl != LWImpl::AMReX) {
            amrex::Print() << ", Kokkos " << stats.t_kokkos << " s";
        }
        if (impl != LWImpl::Kokkos) {
            amrex::Print() << ", AMReX " << stats.t_amrex << " s";
        }
        if (impl == LWImpl::Both) {
            amrex::Print() << ", max relative difference " << stats.max_rel_diff;
        }
        amrex::Print() << "\n";
    }
    stats = KernelStats{};
}

} // namespace lw_detail

namespace lw_detail {

// The flux reset at the start of rrtmgp_lw
void
zero_fluxes_kokkos (int ncol, int nlay, int nbnd, bool extra_clnclrsky_diag, bool extra_clnsky_diag,
                    real2d_k const& flux_up, real2d_k const& flux_dn,
                    real2d_k const& clrsky_flux_up, real2d_k const& clrsky_flux_dn,
                    real2d_k const& clnclrsky_flux_up, real2d_k const& clnclrsky_flux_dn,
                    real2d_k const& clnsky_flux_up, real2d_k const& clnsky_flux_dn,
                    real3d_k const& bnd_flux_up, real3d_k const& bnd_flux_dn)
{
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nlay+1}),
                         KOKKOS_LAMBDA (int icol, int ilev)
    {
        flux_up(icol, ilev)        = 0;
        flux_dn(icol, ilev)        = 0;
        clrsky_flux_up(icol, ilev) = 0;
        clrsky_flux_dn(icol, ilev) = 0;
    });
    if (extra_clnclrsky_diag) {
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nlay+1}),
                             KOKKOS_LAMBDA (int icol, int ilev)
        {
            clnclrsky_flux_up(icol, ilev) = 0;
            clnclrsky_flux_dn(icol, ilev) = 0;
        });
    }
    if (extra_clnsky_diag) {
        Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nlay+1}),
                             KOKKOS_LAMBDA (int icol, int ilev)
        {
            clnsky_flux_up(icol, ilev) = 0;
            clnsky_flux_dn(icol, ilev) = 0;
        });
    }
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay+1, nbnd}),
                         KOKKOS_LAMBDA (int icol, int ilev, int ibnd)
    {
        bnd_flux_up(icol, ilev, ibnd) = 0;
        bnd_flux_dn(icol, ilev, ibnd) = 0;
    });
}

// Whether the first layer is the top one
bool
top_at_1_kokkos (real2d_k const& p_lay, int nlay)
{
    bool top_at_1 = false;
    Kokkos::parallel_reduce(1, KOKKOS_LAMBDA(int, bool& val)
    {
        val |= p_lay(0, 0) < p_lay(0, nlay-1);
    }, Kokkos::LOr<bool>(top_at_1));
    return top_at_1;
}

// Surface emissivity by band, transposed
void
expand_sfc_emis_kokkos (int ncol, int nbnd, real1d_k const& sfc_emis, real2d_k const& emis_sfc_T)
{
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {ncol, nbnd}),
                         KOKKOS_LAMBDA (int icol, int ibnd)
    {
        emis_sfc_T(ibnd,icol) = sfc_emis(icol);
    });
}

// that.increment(optics), adding the optical depths of "that" into those of "optics";
// the sizes, and the band limits when "that" is by band, are those of "optics"
void
increment_lw (optical_props1_t& that, optical_props1_t& optics)
{
    run_misc(std::tie(optics.tau),
        [&] (auto const&) { that.increment(optics); },
        [&] (auto const& tau_out) {
            if (! that.bands_are_equal(optics)) { stoprun("OpticalProps::increment: optical properties objects have different band structures"); }
            int ncol = optics.get_ncol();
            int nlay = optics.get_nlay();
            int ngpt = optics.get_ngpt();
            if (that.gpoints_are_equal(optics)) {
                ap::increment_1scalar_by_1scalar<RealT>(ncol, nlay, ngpt, wrap<RealT,3>(tau_out), wrap<RealT const,3>(that.tau));
            } else {
                if (that.get_ngpt() != optics.get_nband()) {
                    stoprun("OpticalProps::increment: optical properties objects have incompatible g-point structures");
                }
                ap::inc_1scalar_by_1scalar_bybnd<RealT>(ncol, nlay, ngpt, wrap<RealT,3>(tau_out), wrap<RealT const,3>(that.tau),
                                                        optics.get_nband(), wrap<int const,2>(optics.get_band_lims_gpoint()));
            }
        });
}

} // namespace lw_detail


void
compute_sw_heating_rate (real2d_k const& flux_up, real2d_k const& flux_dn,
                         real2d_k const& rho, real2d_k const& dz, real2d_k& heating_rate)
{
    // With the AMReX SW driver, the heating rate is AMReX too
    if (sw_driver == LWImpl::AMReX) {
        const int ncol = flux_up.extent(0);
        const int nlay = flux_up.extent(1)-1;
        Kokkos::fence();
        // As in compute_heating_rate, only (ncol,nlay) is written
        amrex_port::compute_heating_rate<RealT>(amrex_port::Array<RealT const,2>(flux_up.data(), ncol, nlay+1),
                                                amrex_port::Array<RealT const,2>(flux_dn.data(), ncol, nlay+1),
                                                amrex_port::Array<RealT const,2>(rho.data(), ncol, nlay),
                                                amrex_port::Array<RealT const,2>(dz.data(), ncol, nlay),
                                                amrex_port::Array<RealT,2>(heating_rate.data(), ncol, nlay));
        amrex::Gpu::streamSynchronize();
        return;
    }
    compute_heating_rate(flux_up, flux_dn, rho, dz, heating_rate);
}

void
compute_lw_heating_rate (real2d_k const& flux_up, real2d_k const& flux_dn,
                         real2d_k const& rho, real2d_k const& dz, real2d_k& heating_rate)
{
    auto amrex_heating = [&] (auto const& heating_out) {
        const int ncol = flux_up.extent(0);
        const int nlay = flux_up.extent(1)-1;
        // As in compute_heating_rate, only (ncol,nlay) is written
        amrex_port::compute_heating_rate<RealT>(amrex_port::Array<RealT const,2>(flux_up.data(), ncol, nlay+1),
                                                amrex_port::Array<RealT const,2>(flux_dn.data(), ncol, nlay+1),
                                                amrex_port::Array<RealT const,2>(rho.data(), ncol, nlay),
                                                amrex_port::Array<RealT const,2>(dz.data(), ncol, nlay),
                                                amrex_port::Array<RealT,2>(heating_out.data(), ncol, nlay));
    };

    // With the AMReX LW driver, the heating rate is AMReX too
    if (lw_driver == LWImpl::AMReX) {
        // rho and dz were written by Kokkos kernels, which run on Kokkos's own stream
        Kokkos::fence();
        amrex_heating(heating_rate);
        // The Kokkos kernels that follow read the heating rate
        amrex::Gpu::streamSynchronize();
        return;
    }

    lw_detail::run_misc(std::tie(heating_rate),
        [&] (auto const& heating_out) { compute_heating_rate(flux_up, flux_dn, rho, dz, heating_out); },
        amrex_heating);
}

void
report_lw_solver_stats ()
{
    lw_detail::report_kernel_stats("LW solver", "solves", lw_solver, lw_detail::lw_stats);
    lw_detail::report_kernel_stats("LW gas major", "calls", lw_gas_major, lw_detail::major_stats);
    lw_detail::report_kernel_stats("LW gas minor", "calls", lw_gas_minor, lw_detail::minor_stats);
    lw_detail::report_kernel_stats("LW Planck source", "calls", lw_planck, lw_detail::planck_stats);
    lw_detail::report_kernel_stats("LW gas interpolation", "calls", lw_interp, lw_detail::interp_stats);
    lw_detail::report_kernel_stats("LW cloud optics", "calls", lw_cloud, lw_detail::cloud_stats);
    lw_detail::report_kernel_stats("LW other loops", "calls", lw_misc, lw_detail::misc_stats);
    lw_detail::report_kernel_stats("LW driver", "calls", lw_driver, lw_detail::driver_stats);
    lw_detail::report_kernel_stats("SW driver", "calls", sw_driver, lw_detail::sw_driver_stats);
}


void
rrtmgp_lw (const int ncol,
           const int nlay,
           gas_optics_t& k_dist,
           real2d_k& p_lay, real2d_k& t_lay,
           real2d_k& p_lev, real2d_k& t_lev,
           real1d_k& t_sfc, real1d_k& sfc_emis,
           // Only used by the surface LW source block below, which is commented out
           [[maybe_unused]] real1d_k& lw_src,
           gas_concs_t& gas_concs,
           optical_props1_t& aerosol,
           optical_props1_t& clouds,
           fluxes_t& fluxes,
           fluxes_broadband_t& clnclrsky_fluxes,
           fluxes_broadband_t& clrsky_fluxes,
           fluxes_broadband_t& clnsky_fluxes,
           const bool extra_clnclrsky_diag,
           const bool extra_clnsky_diag)
{
    // Problem size
    int nbnd = k_dist.get_nband();

    // Associate local pointers for fluxes
    auto& flux_up           = fluxes.flux_up;
    auto& flux_dn           = fluxes.flux_dn;
    auto& bnd_flux_up       = fluxes.bnd_flux_up;
    auto& bnd_flux_dn       = fluxes.bnd_flux_dn;
    auto& clnclrsky_flux_up = clnclrsky_fluxes.flux_up;
    auto& clnclrsky_flux_dn = clnclrsky_fluxes.flux_dn;
    auto& clrsky_flux_up    = clrsky_fluxes.flux_up;
    auto& clrsky_flux_dn    = clrsky_fluxes.flux_dn;
    auto& clnsky_flux_up    = clnsky_fluxes.flux_up;
    auto& clnsky_flux_dn    = clnsky_fluxes.flux_dn;

    // Reset fluxes to zero
    lw_detail::run_misc(std::tie(flux_up, flux_dn, clrsky_flux_up, clrsky_flux_dn, clnclrsky_flux_up,
                                 clnclrsky_flux_dn, clnsky_flux_up, clnsky_flux_dn, bnd_flux_up, bnd_flux_dn),
        [&] (auto const&... f) {
            lw_detail::zero_fluxes_kokkos(ncol, nlay, nbnd, extra_clnclrsky_diag, extra_clnsky_diag, f...);
        },
        [&] (auto const& up, auto const& dn, auto const& clrsky_up, auto const& clrsky_dn,
             auto const& clnclrsky_up, auto const& clnclrsky_dn, auto const& clnsky_up, auto const& clnsky_dn,
             auto const& bnd_up, auto const& bnd_dn) {
            // Only (ncol,nlay+1) of each flux is reset, as in the Kokkos version
            auto zero2d = [&] (auto const& f) {
                amrex_port::set_value(amrex_port::Array<RealT,2>(f.data(), ncol, nlay+1), RealT(0));
            };
            zero2d(up); zero2d(dn); zero2d(clrsky_up); zero2d(clrsky_dn);
            if (extra_clnclrsky_diag) { zero2d(clnclrsky_up); zero2d(clnclrsky_dn); }
            if (extra_clnsky_diag)    { zero2d(clnsky_up);    zero2d(clnsky_dn);    }
            amrex_port::set_value(amrex_port::Array<RealT,3>(bnd_up.data(), ncol, nlay+1, nbnd), RealT(0));
            amrex_port::set_value(amrex_port::Array<RealT,3>(bnd_dn.data(), ncol, nlay+1, nbnd), RealT(0));
        });

    // Allocate space for optical properties
    optical_props1_t optics;
    optics.alloc_1scl(ncol, nlay, k_dist);

    optical_props1_t optics_no_aerosols;
    if (extra_clnsky_diag) {
        // Allocate space for optical properties (no aerosols)
        optics_no_aerosols.alloc_1scl(ncol, nlay, k_dist);
    }

    bool top_at_1 = lw_detail::run_misc_value<bool>(
        [&] () { return lw_detail::top_at_1_kokkos(p_lay, nlay); },
        [&] () {
            RealT p_top[2];
            amrex::Gpu::dtoh_memcpy(&p_top[0], p_lay.data()         , sizeof(RealT));
            amrex::Gpu::dtoh_memcpy(&p_top[1], p_lay.data() + nlay-1, sizeof(RealT));
            return p_top[0] < p_top[1];
        });

    // Boundary conditions
    //=====================================================================
    source_func_t lw_sources;
    lw_sources.alloc(ncol, nlay, k_dist);

    /*
    // Surface LW source
    // AML NOTE: This is removed in EAMXX, LSM doesn't transfer its lw_src?
    auto d_lw_src = lw_sources.sfc_source;
    Kokkos::parallel_for(ncol, KOKKOS_LAMBDA (int icol)
    {
        d_lw_src(icol, 0) = lw_src(icol);
    });
    */

    // Surface temperature
    // AML NOTE: We already populate this when initializing data


    // Surface emissivity (transposed in RRTMGP)
    // AML NOTE: This transfer was removed in EAMXX, LSM doesn't transfer its emis_sfc?
    real2d_k emis_sfc_T("emis_sfc",nbnd,ncol);
    lw_detail::run_misc(std::tie(emis_sfc_T),
        [&] (auto const& emis_out) { lw_detail::expand_sfc_emis_kokkos(ncol, nbnd, sfc_emis, emis_out); },
        [&] (auto const& emis_out) {
            using lw_detail::wrap;
            amrex_port::expand_sfc_emis<RealT>(ncol, nbnd, wrap<RealT const,1>(sfc_emis), wrap<RealT,2>(emis_out));
        });
    //Kokkos::deep_copy(emis_sfc_T, amrex::Real(0.98));

    // Get Gaussian quadrature weights
    // Weights and angle secants for first order (k=1) Gaussian quadrature.
    //   Values from Table 2, Clough et al, 1992, doi:Real(10.1029)/92JD01419
    //   after Abramowitz & Stegun 1972, page 921
    int constexpr max_gauss_pts = 4;
    RealT gauss_Ds_host_raw[max_gauss_pts][max_gauss_pts] = { {amrex::Real(1.66), amrex::Real(1.18350343), amrex::Real(1.09719858), amrex::Real(1.06056257)},
                                                              {zero  , amrex::Real(2.81649655), amrex::Real(1.69338507), amrex::Real(1.38282560)},
                                                              {zero  , zero        , amrex::Real(4.70941630), amrex::Real(2.40148179)},
                                                              {zero  , zero        , zero        , amrex::Real(7.15513024)} };
    realHost2d_k gauss_Ds_host(&gauss_Ds_host_raw[0][0], max_gauss_pts, max_gauss_pts);

    RealT gauss_wts_host_raw[max_gauss_pts][max_gauss_pts] = { {myhalf, amrex::Real(0.3180413817), amrex::Real(0.2009319137), amrex::Real(0.1355069134)},
                                                               {zero , amrex::Real(0.1819586183), amrex::Real(0.2292411064), amrex::Real(0.2034645680)},
                                                               {zero , zero          , amrex::Real(0.0698269799), amrex::Real(0.1298475476)},
                                                               {zero , zero          , zero          , amrex::Real(0.0311809710)} };
    realHost2d_k gauss_wts_host(&gauss_wts_host_raw[0][0],max_gauss_pts,max_gauss_pts);

    real2d_k gauss_Ds ("gauss_Ds" ,max_gauss_pts,max_gauss_pts);
    real2d_k gauss_wts("gauss_wts",max_gauss_pts,max_gauss_pts);
    lw_detail::run_misc(std::tie(gauss_Ds, gauss_wts),
        [&] (auto const& Ds, auto const& wts) {
            Kokkos::deep_copy(Ds,  gauss_Ds_host);
            Kokkos::deep_copy(wts, gauss_wts_host);
        },
        [&] (auto const& Ds, auto const& wts) {
            amrex::Gpu::htod_memcpy(Ds.data() , &gauss_Ds_host_raw[0][0] , sizeof(gauss_Ds_host_raw));
            amrex::Gpu::htod_memcpy(wts.data(), &gauss_wts_host_raw[0][0], sizeof(gauss_wts_host_raw));
        });

    // Limit temperatures for gas optics look-up tables
    real2d_k t_lay_limited("t_lay_limited", ncol, nlay  );
    real2d_k t_lev_limited("t_lev_limited", ncol, nlay+1);
    lw_detail::run_misc(std::tie(t_lay_limited, t_lev_limited),
        [&] (auto const& t_lay_out, auto const& t_lev_out) {
            limit_to_bounds_2d(t_lay, k_dist.get_temp_min(),
                               k_dist.get_temp_max(), t_lay_out);
            limit_to_bounds_2d(t_lev, k_dist.get_temp_min(),
                               k_dist.get_temp_max(), t_lev_out);
        },
        [&] (auto const& t_lay_out, auto const& t_lev_out) {
            using lw_detail::wrap;
            amrex_port::limit_to_bounds_2d<RealT>(wrap<RealT const,2>(t_lay), k_dist.get_temp_min(),
                                                  k_dist.get_temp_max(), wrap<RealT,2>(t_lay_out));
            amrex_port::limit_to_bounds_2d<RealT>(wrap<RealT const,2>(t_lev), k_dist.get_temp_min(),
                                                  k_dist.get_temp_max(), wrap<RealT,2>(t_lev_out));
        });

    // Do gas optics
    real3d_k col_gas("col_gas", ncol, nlay, k_dist.get_ngas()+1);
    // When the ported kernels are being compared, run ERF's copy of gas_optics,
    // where the major-species kernel can be swapped
    auto do_gas_optics = [&] (optical_props1_t& optics_out) {
        if (lw_port_report) {
            lw_detail::gas_optics_lw(k_dist, ncol, nlay, top_at_1, p_lay, p_lev, t_lay_limited,
                                     t_sfc, gas_concs, col_gas, optics_out, lw_sources, t_lev_limited);
        } else {
            k_dist.gas_optics(ncol, nlay, top_at_1, p_lay, p_lev, t_lay_limited,
                              t_sfc, gas_concs, col_gas, optics_out, lw_sources, view_t<RealT**>(), t_lev_limited);
        }
    };
    do_gas_optics(optics);
    if (extra_clnsky_diag) {
        do_gas_optics(optics_no_aerosols);
    }

    if (extra_clnclrsky_diag) {
        // Compute clean-clear-sky fluxes before we add in aerosols and clouds
        lw_detail::run_rte_lw(max_gauss_pts, gauss_Ds, gauss_wts, optics, top_at_1, lw_sources, emis_sfc_T, clnclrsky_fluxes);
    }

    // Combine gas and aerosol optics
    lw_detail::increment_lw(aerosol, optics);

    // Compute clear-sky fluxes before we add in clouds
    lw_detail::run_rte_lw(max_gauss_pts, gauss_Ds, gauss_wts, optics, top_at_1, lw_sources, emis_sfc_T, clrsky_fluxes);

    // Combine gas and cloud optics
    lw_detail::increment_lw(clouds, optics);

    // Compute allsky fluxes
    lw_detail::run_rte_lw(max_gauss_pts, gauss_Ds, gauss_wts, optics, top_at_1, lw_sources, emis_sfc_T, fluxes);

    if (extra_clnsky_diag) {
        // First increment clouds in optics_no_aerosols
        lw_detail::increment_lw(clouds, optics_no_aerosols);
        // Compute clean-sky fluxes
        lw_detail::run_rte_lw(max_gauss_pts, gauss_Ds, gauss_wts, optics_no_aerosols, top_at_1, lw_sources, emis_sfc_T, clnsky_fluxes);
    }
}


void
compute_cloud_area (int ncol,
                    int nlay,
                    int ngpt,
                    const RealT pmin,
                    const RealT pmax,
                    const real2d_k& pmid,
                    const real3d_k& cld_tau_gpt,
                    real1d_k& cld_area)
{
    // Subcolumn binary cld mask; if any layers with pressure between pmin and pmax are cloudy
    // then 2d subcol mask is 1, otherwise it is 0
    real2d_k subcol_mask("subcol_mask", ncol, ngpt);
    Kokkos::deep_copy(subcol_mask, zero);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay, ngpt}),
                         KOKKOS_LAMBDA (int icol, int ilay, int igpt)
    {
        // NOTE: using plev would need to assume level ordering (top to bottom or bottom to top), but
        // using play/pmid does not
        if (cld_tau_gpt(icol,ilay,igpt) > 0 && pmid(icol,ilay) >= pmin && pmid(icol,ilay) < pmax) {
            subcol_mask(icol,igpt) = one;
        }
    });
    // Compute average over subcols to get cloud area
    auto ngpt_inv = one / ngpt;
    Kokkos::deep_copy(cld_area, 0);
    Kokkos::parallel_for(ncol, KOKKOS_LAMBDA(int icol)
    {
        // This loop needs to be serial because of the atomic reduction
        for (int igpt = 0; igpt < ngpt; ++igpt) {
            cld_area(icol) += subcol_mask(icol,igpt) * ngpt_inv;
        }
    });
}


int
get_wavelength_index_sw (RealT wavelength) { return get_wavelength_index(*k_dist_sw_k, wavelength); }


int
get_wavelength_index_lw (RealT wavelength) { return get_wavelength_index(*k_dist_lw_k, wavelength); }


int
get_wavelength_index (optical_props_t& kdist,
                      RealT wavelength)
{
    // Get wavelength bounds for all wavelength bands
    auto band_lims_wvn = kdist.get_band_lims_wavenumber();
    real2d_k wavelength_bounds("wavelength_bounds",band_lims_wvn.extent(0), band_lims_wvn.extent(1));
    wavelength_bounds = kdist.get_band_lims_wavelength();

    // Find the band index for the specified wavelength
    // Note that bands are stored in wavenumber space, units of cm-1, so if we are passed wavelength
    // in units of meters, we need a conversion factor of 10^2
    int nbnds = kdist.get_nband();
    int band_index = -1;
    Kokkos::parallel_reduce(nbnds, KOKKOS_LAMBDA(int ibnd, int& band_index_inner)
    {
        if (wavelength_bounds(0,ibnd) < wavelength_bounds(1,ibnd)) {
            if (wavelength_bounds(0,ibnd) <= wavelength * 1e2 && wavelength * 1e2 <= wavelength_bounds(1,ibnd)) {
                band_index_inner = ibnd;
            }
        } else {
            if (wavelength_bounds(0,ibnd) >= wavelength * 1e2 && wavelength * 1e2 >= wavelength_bounds(1,ibnd)) {
                band_index_inner = ibnd;
            }
        }
    }, Kokkos::Max<int>(band_index));
    return band_index;
}


void
compute_aerocom_cloudtop (int ncol, int nlay ,
                          const real2d_k& tmid , const real2d_k& pmid ,
                          const real2d_k& p_del, const real2d_k& z_del, const real2d_k& qc,
                          const real2d_k& qi   , const real2d_k& rel  , const real2d_k& rei,
                          const real2d_k& cldfrac_tot      , const real2d_k& nc,
                          real1d_k& T_mid_at_cldtop        , real1d_k& p_mid_at_cldtop,
                          real1d_k& cldfrac_ice_at_cldtop  , real1d_k& cldfrac_liq_at_cldtop,
                          real1d_k& cldfrac_tot_at_cldtop  , real1d_k& cdnc_at_cldtop,
                          real1d_k& eff_radius_qc_at_cldtop, real1d_k& eff_radius_qi_at_cldtop)
{
    /* The goal of this routine is to calculate properties at cloud top
     * based on the AeroCom recommendation. See reference for routine
     * get_subcolumn_mask above, where equation 14 is used for the
     * maximum-random overlap assumption for subcolumn generation. We use
     * equation 13, the column counterpart.
     */
    // Set outputs to zero
    Kokkos::deep_copy(T_mid_at_cldtop, zero);
    Kokkos::deep_copy(p_mid_at_cldtop, zero);
    Kokkos::deep_copy(cldfrac_ice_at_cldtop, zero);
    Kokkos::deep_copy(cldfrac_liq_at_cldtop, zero);
    Kokkos::deep_copy(cldfrac_tot_at_cldtop, zero);
    Kokkos::deep_copy(cdnc_at_cldtop, zero);
    Kokkos::deep_copy(eff_radius_qc_at_cldtop, zero);
    Kokkos::deep_copy(eff_radius_qi_at_cldtop, zero);

    // Initialize the 1D "clear fraction" as 1 (totally clear)
    real1d_k aerocom_clr("aerocom_clr", ncol);
    Kokkos::deep_copy(aerocom_clr, one);

    // TODO: move tunable constant to namelist
    constexpr RealT q_threshold = zero;  // BAD_CONSTANT!

    // TODO: move tunable constant to namelist
    constexpr RealT cldfrac_tot_threshold = amrex::Real(0.001);  // BAD_CONSTANT!

    // Loop over all columns in parallel
    Kokkos::parallel_for(ncol, KOKKOS_LAMBDA(int icol)
    {
        // Loop over all layers in serial (due to accumulative
        // product), starting at 2 (second highest) layer because the
        // highest is assumed to have no clouds
        for(int ilay = 1; ilay < nlay; ++ilay) {
            // Only do the calculation if certain conditions are met
            if((qc(icol, ilay) + qi(icol, ilay)) > q_threshold &&
               (cldfrac_tot(icol, ilay) > cldfrac_tot_threshold)) {
                /* PART I: Probabilistically determining cloud top */
                // Populate aerocom_tmp as the clear-sky fraction
                // probability of this level, where aerocom_clr is that of
                // the previous level
                auto aerocom_tmp = aerocom_clr(icol) *
                                   (one - std::max(cldfrac_tot(icol, ilay - 1),
                                                   cldfrac_tot(icol, ilay))) /
                                   (one - std::min(cldfrac_tot(icol, ilay - 1),
                                                   one - cldfrac_tot_threshold));
                // Temporary variable for probability "weights"
                auto aerocom_wts = aerocom_clr(icol) - aerocom_tmp;
                // Temporary variable for liquid "phase"
                auto aerocom_phi = qc(icol, ilay) / (qc(icol, ilay) + qi(icol, ilay));
                /* PART II: The inferred properties */
                /* In general, converting a 3D property X to a 2D cloud-top
                 * counterpart x follows: x(i) += X(i,k) * weights * Phase
                 * but X and Phase are not always needed */
                // T_mid_at_cldtop
                T_mid_at_cldtop(icol) += tmid(icol, ilay) * aerocom_wts;
                // p_mid_at_cldtop
                p_mid_at_cldtop(icol) += pmid(icol, ilay) * aerocom_wts;
                // cldfrac_ice_at_cldtop
                cldfrac_ice_at_cldtop(icol) += (one - aerocom_phi) * aerocom_wts;
                // cldfrac_liq_at_cldtop
                cldfrac_liq_at_cldtop(icol) += aerocom_phi * aerocom_wts;
                // cdnc_at_cldtop
                /* We need to convert nc from 1/mass to 1/volume first, and
                 * from grid-mean to in-cloud, but after that, the
                 * calculation follows the general logic */
                // AML NOTE: p_del/z_del/g should be replaced with RHO for our dycore
                auto cdnc = nc(icol, ilay) * p_del(icol, ilay) /
                            z_del(icol, ilay) / CONST_GRAV /
                            cldfrac_tot(icol, ilay);
                cdnc_at_cldtop(icol) += cdnc * aerocom_phi * aerocom_wts;
                // eff_radius_qc_at_cldtop
                eff_radius_qc_at_cldtop(icol) += rel(icol, ilay) * aerocom_phi * aerocom_wts;
                // eff_radius_qi_at_cldtop
                eff_radius_qi_at_cldtop(icol) += rei(icol, ilay) * (one - aerocom_phi) * aerocom_wts;
                // Reset aerocom_clr to aerocom_tmp to accumulate
                aerocom_clr(icol) = aerocom_tmp;
            }
        }
        // After the serial loop over levels, the cloudy fraction is
        // defined as (1 - aerocom_clr). This is true because
        // aerocom_clr is the result of accumulative probabilities
        // (their products)
        cldfrac_tot_at_cldtop(icol) = one - aerocom_clr(icol);
    });
}

}  // namespace rrtmgp
