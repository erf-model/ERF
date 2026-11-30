#ifndef ERF_RRTMGP_AMREX_SW_DRIVER_H
#define ERF_RRTMGP_AMREX_SW_DRIVER_H

/**
 * The RRTMGP shortwave on AMReX-owned data (erf.rrtmgp_backend = amrex): the SW of
 * ERF's rrtmgp_main (cloud optics and their subcolumn sampling) and rrtmgp_sw (gas
 * optics on the daytime columns, the clear-sky, all-sky and optional clean fluxes),
 * on the tables of load_tables (ERF_RRTMGP_AMReXLoad.H) and with every temporary
 * from the AMReX arena. It calls the kernels of the ERF_RRTMGP_AMReX*.H headers in
 * the order the Kokkos version calls theirs, so the answers are the same bit for
 * bit. Like those headers, it does not include Kokkos.
 *
 * The cloud optics are computed on the daytime columns only; each column's are
 * independent of the others', so they are the same as those the Kokkos version
 * computes on all the columns and then subsets.
 */

#include "ERF_RRTMGP_AMReXLWDriver.H"
#include "ERF_RRTMGP_AMReXSWKernels.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_GpuContainers.H>

#include <optional>
#include <string>
#include <vector>

namespace rrtmgp::amrex_port {

/**
 * The SW fluxes that ERF asks for, (ncol,nlay+1) and by band (ncol,nlay+1,nband).
 * The clean-clear-sky and clean-sky fluxes are only written when asked for. The
 * first extents may be larger than ncol.
 */
template <typename RealT>
struct SWFluxes
{
    Array<RealT, 2> flux_up, flux_dn, flux_dn_dir;
    Array<RealT, 3> bnd_flux_up, bnd_flux_dn, bnd_flux_dn_dir;
    Array<RealT, 2> clrsky_flux_up, clrsky_flux_dn, clrsky_flux_dn_dir;
    Array<RealT, 2> clnclrsky_flux_up, clnclrsky_flux_dn, clnclrsky_flux_dn_dir;
    Array<RealT, 2> clnsky_flux_up, clnsky_flux_dn, clnsky_flux_dn_dir;
};

namespace sw_driver_detail {

// out(iday,j,k) = in(idx(iday),j,k), for the daytime columns idx
template <typename T>
void
gather (int nday, int n1, int n2, Array<int const,1> const& idx, Array<T const,3> const& in,
        Array<T,3> const& out)
{
    flat_for(nday, n1, n2, [=] AMREX_GPU_DEVICE (int iday, int j, int k) noexcept
    {
        out(iday,j,k) = in(idx(iday),j,k);
    });
}

template <typename T>
void
gather (int nday, int n1, Array<int const,1> const& idx, Array<T const,2> const& in, Array<T,2> const& out)
{
    flat_for(nday, n1, [=] AMREX_GPU_DEVICE (int iday, int j) noexcept
    {
        out(iday,j) = in(idx(iday),j);
    });
}

// out(idx(iday),j) = in(iday,j): the daytime fluxes expanded to all columns
template <typename T>
void
scatter (int nday, int n1, Array<int const,1> const& idx, Array<T const,2> const& in, Array<T,2> const& out)
{
    flat_for(nday, n1, [=] AMREX_GPU_DEVICE (int iday, int j) noexcept
    {
        out(idx(iday),j) = in(iday,j);
    });
}

template <typename T>
void
scatter (int nday, int n1, int n2, Array<int const,1> const& idx, Array<T const,3> const& in,
         Array<T,3> const& out)
{
    flat_for(nday, n1, n2, [=] AMREX_GPU_DEVICE (int iday, int j, int k) noexcept
    {
        out(idx(iday),j,k) = in(iday,j,k);
    });
}

// Surface albedos (ncol,nbnd) of the daytime columns, transposed to (nbnd,nday)
template <typename RealT>
void
gather_albedo_T (int nbnd, int nday, Array<int const,1> const& idx, Array<RealT const,2> const& sfc_alb,
                 Array<RealT,2> const& sfc_alb_T)
{
    flat_for(nbnd, nday, [=] AMREX_GPU_DEVICE (int ibnd, int icol) noexcept
    {
        sfc_alb_T(ibnd,icol) = sfc_alb(idx(icol),ibnd);
    });
}

// toa_src(icol,igpt) = solar_src(igpt), the constant external source
template <typename RealT>
void
set_toa_src (int ncol, int ngpt, Array<RealT const,1> const& solar_src, Array<RealT,2> const& toa_src)
{
    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        toa_src(icol,igpt) = solar_src(igpt);
    });
}

// toa_flux = tsi_scaling * toa_flux
template <typename RealT>
void
scale_toa_flux (int nday, int ngpt, RealT tsi_scaling, Array<RealT,2> const& toa_flux)
{
    flat_for(nday, ngpt, [=] AMREX_GPU_DEVICE (int iday, int igpt) noexcept
    {
        toa_flux(iday,igpt) = tsi_scaling * toa_flux(iday,igpt);
    });
}

// a copy of in, of the same shape
template <typename T, int N>
void
copy_array (Array<T const,N> const& in, Array<T,N> const& out)
{
    long n = 1;
    for (int d = 0; d < N; ++d) { n *= in.extent(d); }
    T const* pi = in.p;
    T* po = out.p;
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (long i) noexcept
    {
        po[i] = pi[i];
    });
}

} // namespace sw_driver_detail

/**
 * SW gas optics with external sources, as GasOpticsRRTMGPK::gas_optics with
 * compute_gas_taus. The temperatures are those already limited to the table. The
 * outputs are tau, ssa and g (ncol,nlay,ngpt) and the incident flux toa_src
 * (ncol,ngpt).
 */
template <typename RealT>
void
gas_optics_sw (RadTables<RealT> const& k, int ncol, int nlay, bool top_at_1,
               Array<RealT const, 2> const& play, Array<RealT const, 2> const& plev,
               Array<RealT const, 2> const& tlay,
               Array<RealT const, 3> const& concs, std::vector<std::string> const& conc_names,
               Array<RealT, 3> const& optics_tau, Array<RealT, 3> const& optics_ssa,
               Array<RealT, 3> const& optics_g, Array<RealT, 2> const& toa_src)
{
    BL_PROFILE("rrtmgp::gas_optics_sw_amrex");
    using lw_driver_detail::find_name;

    const int ngpt  = k.ngpt;
    const int ngas  = k.ngas;
    const int nflav = k.nflav;
    const int nlev  = nlay+1;

    for (auto const& name : k.key_gas_names) {
        if (find_name(name, conc_names) < 0) {
            amrex::Abort("rrtmgp: gas " + name + " required by the k-distribution is not given");
        }
    }
    const int idx_h2o = find_name("h2o", k.gas_names);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(idx_h2o >= 0, "rrtmgp: the k-distribution has no h2o");

    // The volume mixing ratios, the dry air column and the gas columns, and tau zeroed
    ScratchArray<RealT, 3> vmr_s         (ncol, nlay, ngas);
    ScratchArray<RealT, 1> g0_s          (ncol);
    ScratchArray<RealT, 2> col_dry_s     (ncol, nlay);
    ScratchArray<RealT, 3> col_gas_s     (ncol, nlay, ngas+1);
    ScratchArray<RealT, 3> tau_s         (ngpt, nlay, ncol);
    ScratchArray<RealT, 3> tau_rayleigh_s(ngpt, nlay, ncol);
    auto const& vmr     = vmr_s.array();
    auto const& col_gas = col_gas_s.array();
    auto const& tau     = tau_s.array();

    for (int igas = 0; igas < ngas; ++igas) {
        const int igas_desc = find_name(k.gas_names[igas], conc_names);
        if (igas_desc >= 0) {
            get_vmr<RealT>(ncol, nlay, concs, igas_desc, vmr, igas);
        } else {
            // The Kokkos version leaves these unset; they are not used
            lw_driver_detail::zero_vmr<RealT>(ncol, nlay, vmr, igas);
        }
    }
    get_col_dry<RealT>(ncol, nlev, vmr, idx_h2o, plev, g0_s.array(), col_dry_s.array(),
                       k.grav, k.m_dry, k.m_h2o, k.avogad);
    fill_col_gas<RealT>(ncol, nlay, ngas, vmr, col_dry_s.array(), col_gas);
    set_value(tau, RealT(0));

    // Interpolation coefficients
    ScratchArray<int, 2>   jtemp_s  (ncol, nlay);
    ScratchArray<int, 2>   jpress_s (ncol, nlay);
    ScratchArray<int, 4>   jeta_s   (2, nflav, ncol, nlay);
    ScratchArray<bool, 2>  tropo_s  (ncol, nlay);
    ScratchArray<RealT, 6> fmajor_s (2, 2, 2, nflav, ncol, nlay);
    ScratchArray<RealT, 5> fminor_s (2, 2, nflav, ncol, nlay);
    ScratchArray<RealT, 4> col_mix_s(2, nflav, ncol, nlay);
    auto const& jtemp  = jtemp_s.array();
    auto const& jpress = jpress_s.array();
    auto const& jeta   = jeta_s.array();
    auto const& tropo  = tropo_s.array();
    auto const& fmajor = fmajor_s.array();

    interpolation<RealT>(ncol, nlay, nflav, k.neta, k.npres, k.ntemp,
                         k.flavor.array(), k.press_ref_log.array(), k.temp_ref.array(),
                         k.press_ref_log_delta, k.temp_ref_min, k.temp_ref_delta, k.press_ref_trop_log,
                         k.vmr_ref.array(), play, tlay, col_gas,
                         jtemp, fmajor, fminor_s.array(), col_mix_s.array(), tropo, jeta, jpress);

    // Layer limits of the lower and upper atmosphere
    ScratchArray<int, 2> itropo_lower_s(ncol, 2);
    ScratchArray<int, 2> itropo_upper_s(ncol, 2);
    tropo_layer_limits<RealT>(ncol, nlay, top_at_1, tropo, play, itropo_lower_s.array(), itropo_upper_s.array());

    // Major species
    gas_optical_depths_major<RealT>(ncol, nlay, ngpt, k.gpoint_flavor.array(), k.kmajor.array(),
                                    col_mix_s.array(), fmajor, jeta, tropo, jtemp, jpress, tau);

    // Minor species - lower, then upper
    for (int idx_tropo = 0; idx_tropo < 2; ++idx_tropo) {
        auto const& m = k.minor[idx_tropo];
        gas_optical_depths_minor<RealT>(ncol, nlay, idx_h2o, idx_tropo, k.gpoint_flavor.array(),
                                        m.kminor.array(), m.minor_limits_gpt.array(),
                                        m.minor_scales_with_density.array(), m.scale_by_complement.array(),
                                        m.idx_minor.array(), m.idx_minor_scaling.array(), m.kminor_start.array(),
                                        play, tlay, col_gas, fminor_s.array(), jeta,
                                        (idx_tropo == 0 ? itropo_lower_s : itropo_upper_s).array(),
                                        jtemp, tau);
    }

    // Rayleigh scattering, and the 2-stream optical properties
    const bool has_rayleigh = (k.krayl.extent(0) > 0);
    if (has_rayleigh) {
        compute_tau_rayleigh<RealT>(ncol, nlay, ngpt, k.gpoint_flavor.array(), k.krayl.array(), idx_h2o,
                                    col_dry_s.array(), col_gas, fminor_s.array(), jeta, tropo, jtemp,
                                    tau_rayleigh_s.array());
        combine_and_reorder_2str<RealT>(ncol, nlay, ngpt, tau, tau_rayleigh_s.array(),
                                        optics_tau, optics_ssa, optics_g);
    } else {
        reorder123x321<RealT>(ngpt, nlay, ncol, tau, optics_tau);
        set_value(optics_ssa, RealT(0));
        set_value(optics_g  , RealT(0));
    }

    // External source function is constant
    sw_driver_detail::set_toa_src<RealT>(ncol, ngpt, k.solar_src.array(), toa_src);
}

/**
 * RRTMGP's rte_sw: the two-stream solve and the reduction of the spectral fluxes to
 * broadband fluxes and, when bnd_flux_up.p is not null, fluxes by band
 */
template <typename RealT>
void
rte_sw (RadTables<RealT> const& k, int ncol, int nlay, bool top_at_1,
        Array<RealT const, 3> const& tau, Array<RealT const, 3> const& ssa, Array<RealT const, 3> const& g,
        Array<RealT const, 1> const& mu0, Array<RealT const, 2> const& inc_flux,
        Array<RealT const, 2> const& sfc_alb_dir, Array<RealT const, 2> const& sfc_alb_dif,
        Array<RealT, 2> const& flux_up, Array<RealT, 2> const& flux_dn, Array<RealT, 2> const& flux_dn_dir,
        Array<RealT, 3> const& bnd_flux_up, Array<RealT, 3> const& bnd_flux_dn,
        Array<RealT, 3> const& bnd_flux_dn_dir)
{
    BL_PROFILE("rrtmgp::rte_sw_amrex");

    const int ngpt  = k.ngpt;
    const int nband = k.nband;
    const int nlev  = nlay+1;

    ScratchArray<RealT, 3> gpt_flux_up_s    (ncol, nlev, ngpt);
    ScratchArray<RealT, 3> gpt_flux_dn_s    (ncol, nlev, ngpt);
    ScratchArray<RealT, 3> gpt_flux_dir_s   (ncol, nlev, ngpt);
    ScratchArray<RealT, 2> sfc_alb_dir_gpt_s(ncol, ngpt);
    ScratchArray<RealT, 2> sfc_alb_dif_gpt_s(ncol, ngpt);
    auto const& gpt_flux_up  = gpt_flux_up_s.array();
    auto const& gpt_flux_dn  = gpt_flux_dn_s.array();
    auto const& gpt_flux_dir = gpt_flux_dir_s.array();

    // Lower boundary condition -- expand surface albedos by band to gpoints
    //   and switch dimension ordering
    expand_and_transpose<RealT>(ncol, nband, k.band_lims_gpoint.array(), sfc_alb_dir, sfc_alb_dir_gpt_s.array());
    expand_and_transpose<RealT>(ncol, nband, k.band_lims_gpoint.array(), sfc_alb_dif, sfc_alb_dif_gpt_s.array());

    // Apply boundary conditions
    //   On input flux_dn is the diffuse component; the last action in each solver is to add
    //   direct and diffuse to represent the total, consistent with the LW
    apply_BC<RealT>(ncol, nlay, ngpt, top_at_1, inc_flux, mu0, gpt_flux_dir);
    apply_BC<RealT>(ncol, nlay, ngpt, top_at_1, gpt_flux_dn);

    // two-stream calculation with scattering
    sw_solver_2stream<RealT>(ncol, nlay, ngpt, top_at_1, tau, ssa, g, mu0,
                             sfc_alb_dir_gpt_s.array(), sfc_alb_dif_gpt_s.array(),
                             gpt_flux_up, gpt_flux_dn, gpt_flux_dir);

    // ...and reduce spectral fluxes to desired output quantities
    sum_broadband<RealT>(ncol, nlev, ngpt, gpt_flux_up , flux_up);
    sum_broadband<RealT>(ncol, nlev, ngpt, gpt_flux_dn , flux_dn);
    sum_broadband<RealT>(ncol, nlev, ngpt, gpt_flux_dir, flux_dn_dir);
    if (bnd_flux_up.p != nullptr) {
        auto const& lims = k.band_lims_gpoint.array();
        sum_byband<RealT>(ncol, nlev, nband, lims, gpt_flux_up , bnd_flux_up);
        sum_byband<RealT>(ncol, nlev, nband, lims, gpt_flux_dn , bnd_flux_dn);
        sum_byband<RealT>(ncol, nlev, nband, lims, gpt_flux_dir, bnd_flux_dn_dir);
    }
}

/**
 * The SW of ERF's rrtmgp_main: cloud optics and their subcolumn sampling, then
 * rrtmgp_sw. The inputs are the layer (ncol,nlay) and level (ncol,nlay+1)
 * pressures and temperatures, the gas volume mixing ratios (ncol,nlay,ngas) with
 * their names, the surface albedos by band (ncol,nbnd), the cosine of the solar
 * zenith angle (ncol), the cloud water paths, effective radii and fraction
 * (ncol,nlay), and the scaling of the solar source. ERF has no aerosols; like the
 * Kokkos version, this one adds a zero aerosol, since doing so can change the bits.
 */
template <typename RealT>
void
rrtmgp_sw (RadTables<RealT> const& k, int ncol, int nlay,
           Array<RealT const, 2> const& p_lay, Array<RealT const, 2> const& t_lay,
           Array<RealT const, 2> const& p_lev, Array<RealT const, 2> const& /*t_lev*/,
           Array<RealT const, 3> const& concs, std::vector<std::string> const& conc_names,
           Array<RealT const, 2> const& sfc_alb_dir, Array<RealT const, 2> const& sfc_alb_dif,
           Array<RealT const, 1> const& mu0,
           Array<RealT const, 2> const& lwp, Array<RealT const, 2> const& iwp,
           Array<RealT const, 2> const& rel, Array<RealT const, 2> const& rei,
           Array<RealT const, 2> const& cldfrac, bool do_subcol_sampling, RealT tsi_scaling,
           SWFluxes<RealT> const& fluxes, bool extra_clnclrsky_diag, bool extra_clnsky_diag)
{
    BL_PROFILE("rrtmgp::rrtmgp_sw_amrex");
    using namespace sw_driver_detail;

    const int nbnd = k.nband;
    const int ngpt = k.ngpt;
    const int ngas = concs.extent(2);
    const int nlev = nlay+1;

    // Reset fluxes to zero; only (ncol,nlay+1) of each is reset, as in the Kokkos version
    auto zero2d = [&] (Array<RealT, 2> const& f) {
        set_value(Array<RealT, 2>(f.p, ncol, nlev), RealT(0));
    };
    zero2d(fluxes.flux_up);
    zero2d(fluxes.flux_dn);
    zero2d(fluxes.flux_dn_dir);
    zero2d(fluxes.clrsky_flux_up);
    zero2d(fluxes.clrsky_flux_dn);
    zero2d(fluxes.clrsky_flux_dn_dir);
    if (extra_clnclrsky_diag) {
        zero2d(fluxes.clnclrsky_flux_up); zero2d(fluxes.clnclrsky_flux_dn); zero2d(fluxes.clnclrsky_flux_dn_dir);
    }
    if (extra_clnsky_diag) {
        zero2d(fluxes.clnsky_flux_up); zero2d(fluxes.clnsky_flux_dn); zero2d(fluxes.clnsky_flux_dn_dir);
    }
    set_value(Array<RealT, 3>(fluxes.bnd_flux_up.p    , ncol, nlev, nbnd), RealT(0));
    set_value(Array<RealT, 3>(fluxes.bnd_flux_dn.p    , ncol, nlev, nbnd), RealT(0));
    set_value(Array<RealT, 3>(fluxes.bnd_flux_dn_dir.p, ncol, nlev, nbnd), RealT(0));

    // Get daytime indices
    std::vector<RealT> mu0_h(ncol);
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, mu0.p, mu0.p + ncol, mu0_h.begin());
    std::vector<int> day_h;
    for (int icol = 0; icol < ncol; ++icol) {
        if (mu0_h[icol] > 0) { day_h.push_back(icol); }
    }
    const int nday = int(day_h.size());
    if (nday == 0) {
        // No daytime columns in this chunk, skip the rest of this routine
        return;
    }
    amrex::Gpu::DeviceVector<int> day_d(nday);
    amrex::Gpu::copy(amrex::Gpu::hostToDevice, day_h.begin(), day_h.end(), day_d.begin());
    const Array<int const, 1> idx(day_d.data(), nday);

    // Subset mu0, the state, the gases and the cloud properties
    ScratchArray<RealT, 2> mu0_day_s  (nday, 1);
    ScratchArray<RealT, 2> p_lay_day_s(nday, nlay);
    ScratchArray<RealT, 2> t_lay_day_s(nday, nlay);
    ScratchArray<RealT, 2> p_lev_day_s(nday, nlev);
    ScratchArray<RealT, 3> concs_day_s(nday, nlay, ngas);
    gather<RealT>(nday, 1   , idx, Array<RealT const, 2>(mu0.p, ncol, 1), mu0_day_s.array());
    gather<RealT>(nday, nlay, idx, p_lay, p_lay_day_s.array());
    gather<RealT>(nday, nlay, idx, t_lay, t_lay_day_s.array());
    gather<RealT>(nday, nlev, idx, p_lev, p_lev_day_s.array());
    gather<RealT>(nday, nlay, ngas, idx, concs, concs_day_s.array());
    const Array<RealT const, 1> mu0_day(mu0_day_s.array().p, nday);
    using C2 = Array<RealT const, 2>;
    using C3 = Array<RealT const, 3>;

    // ---- Clouds, from rrtmgp_main ----
    // The cloud properties of the daytime columns
    ScratchArray<RealT, 2> lwp_day_s(nday, nlay), iwp_day_s(nday, nlay);
    ScratchArray<RealT, 2> rel_day_s(nday, nlay), rei_day_s(nday, nlay), cld_day_s(nday, nlay);
    gather<RealT>(nday, nlay, idx, lwp    , lwp_day_s.array());
    gather<RealT>(nday, nlay, idx, iwp    , iwp_day_s.array());
    gather<RealT>(nday, nlay, idx, rel    , rel_day_s.array());
    gather<RealT>(nday, nlay, idx, rei    , rei_day_s.array());
    gather<RealT>(nday, nlay, idx, cldfrac, cld_day_s.array());

    // Limit effective radii to be within bounds of lookup table
    ScratchArray<RealT, 2> rel_limited_s(nday, nlay);
    ScratchArray<RealT, 2> rei_limited_s(nday, nlay);
    limit_to_bounds_2d<RealT>(C2(rel_day_s.array()), k.radliq_lwr, k.radliq_upr, rel_limited_s.array());
    limit_to_bounds_2d<RealT>(C2(rei_day_s.array()), k.radice_lwr, k.radice_upr, rei_limited_s.array());

    // Cloud optical properties by band
    ScratchArray<RealT, 3> cloud_tau_s(nday, nlay, nbnd);
    ScratchArray<RealT, 3> cloud_ssa_s(nday, nlay, nbnd);
    ScratchArray<RealT, 3> cloud_g_s  (nday, nlay, nbnd);
    cloud_optics_sw<RealT>(nday, nlay, nbnd, C2(lwp_day_s.array()), C2(iwp_day_s.array()),
                           C2(rel_limited_s.array()), C2(rei_limited_s.array()),
                           k.liq_nsteps, k.liq_step_size, k.radliq_lwr,
                           k.lut_extliq.array(), k.lut_ssaliq.array(), k.lut_asyliq.array(),
                           k.ice_nsteps, k.ice_step_size, k.radice_lwr,
                           k.lut_extice.array(), k.lut_ssaice.array(), k.lut_asyice.array(), k.icergh,
                           cloud_tau_s.array(), cloud_ssa_s.array(), cloud_g_s.array());

    // Map bands -> gpoints based on cloud fraction and overlap assumption (MCICA)
    ScratchArray<RealT, 3> clouds_tau_s(nday, nlay, ngpt);
    ScratchArray<RealT, 3> clouds_ssa_s(nday, nlay, ngpt);
    ScratchArray<RealT, 3> clouds_g_s  (nday, nlay, ngpt);
    subsampled_clouds_sw<RealT>(nday, nlay, nbnd, ngpt, C3(cloud_tau_s.array()), C3(cloud_ssa_s.array()),
                                C3(cloud_g_s.array()), k.gpoint_bands.array(), C2(cld_day_s.array()),
                                C2(p_lay_day_s.array()), do_subcol_sampling,
                                clouds_tau_s.array(), clouds_ssa_s.array(), clouds_g_s.array());

    // ---- rrtmgp_sw ----
    // Aerosol optics by band, which are zero in ERF
    ScratchArray<RealT, 3> aer_tau_s(nday, nlay, nbnd);
    ScratchArray<RealT, 3> aer_ssa_s(nday, nlay, nbnd);
    ScratchArray<RealT, 3> aer_g_s  (nday, nlay, nbnd);
    set_value(aer_tau_s.array(), RealT(0));
    set_value(aer_ssa_s.array(), RealT(0));
    set_value(aer_g_s  .array(), RealT(0));

    // Surface albedos of the daytime columns, transposed
    ScratchArray<RealT, 2> sfc_alb_dir_T_s(nbnd, nday);
    ScratchArray<RealT, 2> sfc_alb_dif_T_s(nbnd, nday);
    gather_albedo_T<RealT>(nbnd, nday, idx, sfc_alb_dir, sfc_alb_dir_T_s.array());
    gather_albedo_T<RealT>(nbnd, nday, idx, sfc_alb_dif, sfc_alb_dif_T_s.array());

    // Temporaries we need for daytime-only fluxes
    ScratchArray<RealT, 2> flux_up_day_s        (nday, nlev);
    ScratchArray<RealT, 2> flux_dn_day_s        (nday, nlev);
    ScratchArray<RealT, 2> flux_dn_dir_day_s    (nday, nlev);
    ScratchArray<RealT, 3> bnd_flux_up_day_s    (nday, nlev, nbnd);
    ScratchArray<RealT, 3> bnd_flux_dn_day_s    (nday, nlev, nbnd);
    ScratchArray<RealT, 3> bnd_flux_dn_dir_day_s(nday, nlev, nbnd);

    // Limit temperatures for gas optics look-up tables
    ScratchArray<RealT, 2> t_lay_limited_s(nday, nlay);
    limit_to_bounds_2d<RealT>(C2(t_lay_day_s.array()), k.temp_ref_min, k.temp_ref_max, t_lay_limited_s.array());

    // Whether the first layer is the top one
    RealT p_top[2];
    amrex::Gpu::dtoh_memcpy_async(&p_top[0], p_lay.p         , sizeof(RealT));
    amrex::Gpu::dtoh_memcpy_async(&p_top[1], p_lay.p + nlay-1, sizeof(RealT));
    amrex::Gpu::streamSynchronize();
    const bool top_at_1 = p_top[0] < p_top[1];

    // Gas optics
    ScratchArray<RealT, 3> tau_s(nday, nlay, ngpt), ssa_s(nday, nlay, ngpt), g_s(nday, nlay, ngpt);
    ScratchArray<RealT, 2> toa_flux_s(nday, ngpt);
    auto const& tau = tau_s.array();
    auto const& ssa = ssa_s.array();
    auto const& g   = g_s.array();
    auto const& toa_flux = toa_flux_s.array();
    gas_optics_sw<RealT>(k, nday, nlay, top_at_1, C2(p_lay_day_s.array()), C2(p_lev_day_s.array()),
                         C2(t_lay_limited_s.array()), C3(concs_day_s.array()), conc_names,
                         tau, ssa, g, toa_flux);

    // Optical properties without aerosols: the gas optics again, which give the same bits
    std::optional<ScratchArray<RealT, 3>> tau_na_s, ssa_na_s, g_na_s;
    if (extra_clnsky_diag) {
        tau_na_s.emplace(nday, nlay, ngpt);
        ssa_na_s.emplace(nday, nlay, ngpt);
        g_na_s  .emplace(nday, nlay, ngpt);
        copy_array<RealT, 3>(tau, tau_na_s->array());
        copy_array<RealT, 3>(ssa, ssa_na_s->array());
        copy_array<RealT, 3>(g  , g_na_s  ->array());
    }

    // Apply tsi_scaling
    scale_toa_flux<RealT>(nday, ngpt, tsi_scaling, toa_flux);

    auto solve = [&] (Array<RealT const, 3> const& t, Array<RealT const, 3> const& w,
                      Array<RealT const, 3> const& a, bool by_band) {
        rte_sw<RealT>(k, nday, nlay, top_at_1, t, w, a, mu0_day, C2(toa_flux),
                      C2(sfc_alb_dir_T_s.array()), C2(sfc_alb_dif_T_s.array()),
                      flux_up_day_s.array(), flux_dn_day_s.array(), flux_dn_dir_day_s.array(),
                      by_band ? bnd_flux_up_day_s.array()     : Array<RealT, 3>{},
                      by_band ? bnd_flux_dn_day_s.array()     : Array<RealT, 3>{},
                      by_band ? bnd_flux_dn_dir_day_s.array() : Array<RealT, 3>{});
    };
    // Expand daytime fluxes to all columns
    auto expand = [&] (Array<RealT, 2> const& up, Array<RealT, 2> const& dn, Array<RealT, 2> const& dir) {
        scatter<RealT>(nday, nlev, idx, C2(flux_up_day_s.array())    , up);
        scatter<RealT>(nday, nlev, idx, C2(flux_dn_day_s.array())    , dn);
        scatter<RealT>(nday, nlev, idx, C2(flux_dn_dir_day_s.array()), dir);
    };

    if (extra_clnclrsky_diag) {
        // Compute clear-clean-sky (just gas) fluxes on daytime columns
        solve(tau, ssa, g, false);
        expand(fluxes.clnclrsky_flux_up, fluxes.clnclrsky_flux_dn, fluxes.clnclrsky_flux_dn_dir);
    }

    // Combine gas and aerosol optics
    delta_scale_2str<RealT>(nday, nlay, nbnd, aer_tau_s.array(), aer_ssa_s.array(), aer_g_s.array());
    inc_2stream_by_2stream_bybnd<RealT>(nday, nlay, ngpt, tau, ssa, g,
                                        C3(aer_tau_s.array()), C3(aer_ssa_s.array()), C3(aer_g_s.array()),
                                        nbnd, k.band_lims_gpoint.array());

    // Compute clearsky (gas + aerosol) fluxes on daytime columns
    solve(tau, ssa, g, false);
    expand(fluxes.clrsky_flux_up, fluxes.clrsky_flux_dn, fluxes.clrsky_flux_dn_dir);

    // Now merge in cloud optics and do allsky calculations
    delta_scale_2str<RealT>(nday, nlay, ngpt, clouds_tau_s.array(), clouds_ssa_s.array(), clouds_g_s.array());
    increment_2stream_by_2stream<RealT>(nday, nlay, ngpt, tau, ssa, g,
                                        C3(clouds_tau_s.array()), C3(clouds_ssa_s.array()), C3(clouds_g_s.array()));

    // Compute fluxes on daytime columns
    solve(tau, ssa, g, true);
    expand(fluxes.flux_up, fluxes.flux_dn, fluxes.flux_dn_dir);
    scatter<RealT>(nday, nlev, nbnd, idx, C3(bnd_flux_up_day_s.array())    , fluxes.bnd_flux_up);
    scatter<RealT>(nday, nlev, nbnd, idx, C3(bnd_flux_dn_day_s.array())    , fluxes.bnd_flux_dn);
    scatter<RealT>(nday, nlev, nbnd, idx, C3(bnd_flux_dn_dir_day_s.array()), fluxes.bnd_flux_dn_dir);

    if (extra_clnsky_diag) {
        // First increment clouds in optics_no_aerosols
        auto const& tau_na = tau_na_s->array();
        auto const& ssa_na = ssa_na_s->array();
        auto const& g_na   = g_na_s  ->array();
        increment_2stream_by_2stream<RealT>(nday, nlay, ngpt, tau_na, ssa_na, g_na,
                                            C3(clouds_tau_s.array()), C3(clouds_ssa_s.array()),
                                            C3(clouds_g_s.array()));
        // Compute cleansky (gas + clouds) fluxes on daytime columns
        solve(tau_na, ssa_na, g_na, false);
        expand(fluxes.clnsky_flux_up, fluxes.clnsky_flux_dn, fluxes.clnsky_flux_dn_dir);
    }

    // The scratch memory is released in stream order, but day_d is not
    amrex::Gpu::streamSynchronize();
}

} // namespace rrtmgp::amrex_port
#endif
