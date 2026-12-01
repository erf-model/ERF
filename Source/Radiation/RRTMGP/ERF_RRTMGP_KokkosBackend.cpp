#include "ERF_RRTMGP_Backend.H"
#include "ERF_RRTMGP_Interface.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_GpuDevice.H>

/*
 * The Kokkos backend (erf.rrtmgp_backend = kokkos): the RRTMGP library's Kokkos
 * classes, through ERF_RRTMGP_Interface.*, on unmanaged Kokkos views of the
 * columns. The inputs were written on AMReX's stream and Kokkos runs on its own, so
 * each function waits for AMReX's stream first and fences Kokkos at the end.
 */

using amrex::Real;
namespace ap = rrtmgp::amrex_port;

namespace rrtmgp::kokkos_backend {

namespace {

// Unmanaged Kokkos views of the memory of AMReX arrays
template <typename T>
real1d_k
view (ap::Array<T, 1> const& a)
{
    return real1d_k(const_cast<Real*>(a.p), a.n[0]);
}

template <typename T>
real2d_k
view (ap::Array<T, 2> const& a)
{
    return real2d_k(const_cast<Real*>(a.p), a.n[0], a.n[1]);
}

template <typename T>
real3d_k
view (ap::Array<T, 3> const& a)
{
    return real3d_k(const_cast<Real*>(a.p), a.n[0], a.n[1], a.n[2]);
}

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

} // namespace

void
initialize (Setup const& setup)
{
    BL_PROFILE("rrtmgp::kokkos_backend::initialize");

    // Kokkos is only needed by this backend, so it is initialized here rather than in main
    if (!Kokkos::is_initialized()) {
        Kokkos::initialize(Kokkos::InitializationSettings()
                           .set_device_id(amrex::Gpu::Device::deviceId()));
    }

    // Load k-distribution and cloud optics data only once.
    // These are static lookup tables that never change.
    // Size the memory pool for the requested chunk size (not the effective one, and
    // not min with the current m_ncol) so that the pool remains valid even if m_ncol
    // grows after regridding/load balancing. The pool is created once and never
    // resized, whereas the effective chunk size is recomputed at every Init() and is
    // bounded above by the request.
    gas_concs_t gas_concs_pool;
    gas_concs_pool.init(setup.gas_names, setup.ncol, setup.nlay);
    rrtmgp_initialize(gas_concs_pool,
                      setup.kdist_file_sw, setup.kdist_file_lw,
                      setup.cloud_file_sw, setup.cloud_file_lw,
                      setup.nvar);
    gas_concs_pool.reset();
}

void
finalize ()
{
    rrtmgp_finalize();
}

void
sw (Columns const& c, SWOutputs const& out)
{
    BL_PROFILE("rrtmgp::kokkos_backend::sw");
    amrex::Gpu::streamSynchronize();

    const int ncol = c.ncol;
    const int nlay = c.nlay;
    rrtmgp_resize_pool(ncol, nlay);

    auto p_lay = view(c.p_lay);
    auto t_lay = view(c.t_lay);
    auto p_lev = view(c.p_lev);
    auto t_lev = view(c.t_lev);
    auto lwp = view(c.lwp);
    auto iwp = view(c.iwp);
    auto rel = view(c.rel);
    auto rei = view(c.rei);
    auto cldfrac = view(c.cldfrac);
    auto mu0 = view(c.mu0);
    auto sfc_alb_dir_vis = view(c.sfc_alb_dir_vis);
    auto sfc_alb_dir_nir = view(c.sfc_alb_dir_nir);
    auto sfc_alb_dif_vis = view(c.sfc_alb_dif_vis);
    auto sfc_alb_dif_nir = view(c.sfc_alb_dif_nir);
    auto sfc_alb_dir = view(out.sfc_alb_dir);
    auto sfc_alb_dif = view(out.sfc_alb_dif);
    // The chunk's gas concentrations, on the memory of c.vmr
    gas_concs_t gas_concs_c;
    gas_concs_c.init_no_alloc(c.gas_names, ncol, nlay, view(c.vmr));

    auto nswbands = k_dist_sw_k->get_nband();

    // Expand surface albedos along nswbands
    compute_band_by_band_surface_albedos(ncol, nswbands,
                                         sfc_alb_dir_vis, sfc_alb_dir_nir,
                                         sfc_alb_dif_vis, sfc_alb_dif_nir,
                                         sfc_alb_dir    , sfc_alb_dif);

    // Setup pointers to RRTMGP SW fluxes
    auto const& f = out.fluxes;
    fluxes_t fluxes_sw;
    fluxes_sw.flux_up = view(f.flux_up);
    fluxes_sw.flux_dn = view(f.flux_dn);
    fluxes_sw.flux_dn_dir = view(f.flux_dn_dir);
    fluxes_sw.bnd_flux_up = view(f.bnd_flux_up);
    fluxes_sw.bnd_flux_dn = view(f.bnd_flux_dn);
    fluxes_sw.bnd_flux_dn_dir = view(f.bnd_flux_dn_dir);
    // Clean-clear-sky
    fluxes_broadband_t clnclrsky_fluxes_sw;
    clnclrsky_fluxes_sw.flux_up = view(f.clnclrsky_flux_up);
    clnclrsky_fluxes_sw.flux_dn = view(f.clnclrsky_flux_dn);
    clnclrsky_fluxes_sw.flux_dn_dir = view(f.clnclrsky_flux_dn_dir);
    // Clear-sky
    fluxes_broadband_t clrsky_fluxes_sw;
    clrsky_fluxes_sw.flux_up = view(f.clrsky_flux_up);
    clrsky_fluxes_sw.flux_dn = view(f.clrsky_flux_dn);
    clrsky_fluxes_sw.flux_dn_dir = view(f.clrsky_flux_dn_dir);
    // Clean-sky
    fluxes_broadband_t clnsky_fluxes_sw;
    clnsky_fluxes_sw.flux_up = view(f.clnsky_flux_up);
    clnsky_fluxes_sw.flux_dn = view(f.clnsky_flux_dn);
    clnsky_fluxes_sw.flux_dn_dir = view(f.clnsky_flux_dn_dir);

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
                                               c.do_subcol_sampling);

    rrtmgp_sw(ncol, nlay,
              *k_dist_sw_k, p_lay, t_lay, p_lev, t_lev, gas_concs_c,
              sfc_alb_dir, sfc_alb_dif, mu0, aerosol_sw, clouds_sw_gpt,
              fluxes_sw, clnclrsky_fluxes_sw, clrsky_fluxes_sw, clnsky_fluxes_sw,
              c.tsi_scaling, c.extra_clnclrsky_diag, c.extra_clnsky_diag);

    // Heating rate
    auto heating = view(out.heating);
    compute_heating_rate(fluxes_sw.flux_up, fluxes_sw.flux_dn, view(c.r_lay), view(c.z_del), heating);

    // Diffuse band fluxes and broadband surface fluxes
    auto sw_bnd_flux_dn  = fluxes_sw.bnd_flux_dn;
    auto sw_bnd_flux_dir = fluxes_sw.bnd_flux_dn_dir;
    auto sw_bnd_flux_dif = view(out.bnd_flux_dif);
    Kokkos::parallel_for(Kokkos::MDRangePolicy<Kokkos::Rank<3>>({0, 0, 0}, {ncol, nlay+1, nswbands}),
                         KOKKOS_LAMBDA (int icol, int ilay, int ibnd)
    {
        sw_bnd_flux_dif(icol,ilay,ibnd) = sw_bnd_flux_dn(icol,ilay,ibnd) - sw_bnd_flux_dir(icol,ilay,ibnd);
    });
    auto sfc_flux_dir_vis = view(out.sfc_flux_dir_vis);
    auto sfc_flux_dir_nir = view(out.sfc_flux_dir_nir);
    auto sfc_flux_dif_vis = view(out.sfc_flux_dif_vis);
    auto sfc_flux_dif_nir = view(out.sfc_flux_dif_nir);
    const int kbot = 0;
    compute_broadband_surface_fluxes(ncol, kbot, nswbands,
                                     sw_bnd_flux_dir , sw_bnd_flux_dif ,
                                     sfc_flux_dir_vis, sfc_flux_dir_nir,
                                     sfc_flux_dif_vis, sfc_flux_dif_nir);

    gas_concs_c.reset();
    Kokkos::fence();
}

void
lw (Columns const& c, LWOutputs const& out)
{
    BL_PROFILE("rrtmgp::kokkos_backend::lw");
    amrex::Gpu::streamSynchronize();

    const int ncol = c.ncol;
    const int nlay = c.nlay;
    rrtmgp_resize_pool(ncol, nlay);

    auto p_lay = view(c.p_lay);
    auto t_lay = view(c.t_lay);
    auto p_lev = view(c.p_lev);
    auto t_lev = view(c.t_lev);
    auto lwp = view(c.lwp);
    auto iwp = view(c.iwp);
    auto rel = view(c.rel);
    auto rei = view(c.rei);
    auto cldfrac = view(c.cldfrac);
    auto t_sfc = view(c.t_sfc);
    auto sfc_emis = view(c.sfc_emis);
    auto lw_src = view(c.lw_src);
    // The chunk's gas concentrations, on the memory of c.vmr
    gas_concs_t gas_concs_c;
    gas_concs_c.init_no_alloc(c.gas_names, ncol, nlay, view(c.vmr));

    // Setup pointers to RRTMGP LW fluxes
    auto const& f = out.fluxes;
    fluxes_t fluxes_lw;
    fluxes_lw.flux_up = view(f.flux_up);
    fluxes_lw.flux_dn = view(f.flux_dn);
    fluxes_lw.bnd_flux_up = view(f.bnd_flux_up);
    fluxes_lw.bnd_flux_dn = view(f.bnd_flux_dn);
    // Clean-clear-sky
    fluxes_broadband_t clnclrsky_fluxes_lw;
    clnclrsky_fluxes_lw.flux_up = view(f.clnclrsky_flux_up);
    clnclrsky_fluxes_lw.flux_dn = view(f.clnclrsky_flux_dn);
    // Clear-sky
    fluxes_broadband_t clrsky_fluxes_lw;
    clrsky_fluxes_lw.flux_up = view(f.clrsky_flux_up);
    clrsky_fluxes_lw.flux_dn = view(f.clrsky_flux_dn);
    // Clean-sky
    fluxes_broadband_t clnsky_fluxes_lw;
    clnsky_fluxes_lw.flux_up = view(f.clnsky_flux_up);
    clnsky_fluxes_lw.flux_dn = view(f.clnsky_flux_dn);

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
                                               c.do_subcol_sampling);

    rrtmgp_lw(ncol, nlay,
              *k_dist_lw_k, p_lay, t_lay, p_lev, t_lev,
              t_sfc, sfc_emis, lw_src,
              gas_concs_c, aerosol_lw, clouds_lw_gpt,
              fluxes_lw, clnclrsky_fluxes_lw, clrsky_fluxes_lw, clnsky_fluxes_lw,
              c.extra_clnclrsky_diag, c.extra_clnsky_diag);

    // Heating rate
    auto heating = view(out.heating);
    compute_heating_rate(fluxes_lw.flux_up, fluxes_lw.flux_dn, view(c.r_lay), view(c.z_del), heating);

    gas_concs_c.reset();
    Kokkos::fence();
}

void
heating_rate (ap::Array<Real const, 2> const& flux_up, ap::Array<Real const, 2> const& flux_dn,
              ap::Array<Real const, 2> const& rho, ap::Array<Real const, 2> const& dz,
              ap::Array<Real, 2> const& heating)
{
    amrex::Gpu::streamSynchronize();
    auto heating_v = view(heating);
    compute_heating_rate(view(flux_up), view(flux_dn), view(rho), view(dz), heating_v);
    Kokkos::fence();
}

std::unique_ptr<ap::RadTables<Real>>
tables (bool lw)
{
    gas_optics_t const& k = lw ? *k_dist_lw_k : *k_dist_sw_k;
    cloud_optics_t& co    = lw ? *cloud_optics_lw_k : *cloud_optics_sw_k;

    auto t = std::make_unique<ap::RadTables<Real>>();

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

    // The constants of get_col_dry
    using const_t = rrtmgp_constants<RealT>;
    t->grav   = const_t::grav;
    t->m_dry  = const_t::m_dry;
    t->m_h2o  = const_t::m_h2o;
    t->avogad = const_t::avogad;

    // Cloud optics, with the ice roughness that get_cloud_optics_sw and _lw set
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(co.lut_extliq.is_allocated(),
                                     "rrtmgp: the AMReX backend needs the lookup-table cloud optics");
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

    // In the order of the AMReX tables, to compare them
    ap::order_by_gpoint(*t);
    return t;
}

} // namespace rrtmgp::kokkos_backend
