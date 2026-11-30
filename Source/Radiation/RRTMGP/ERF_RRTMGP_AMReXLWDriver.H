#ifndef ERF_RRTMGP_AMREX_LW_DRIVER_H
#define ERF_RRTMGP_AMREX_LW_DRIVER_H

/**
 * The RRTMGP longwave on AMReX-owned data (erf.rrtmgp_backend = amrex): the
 * k-distribution and cloud-optics tables in AMReX device memory, and the whole LW
 * path of ERF's rrtmgp_main and rrtmgp_lw with every temporary from the AMReX
 * arena. It calls the kernels ported in the other ERF_RRTMGP_AMReX*.H headers in
 * the order the Kokkos version calls theirs, so the answers are the same bit for
 * bit. Like those headers, it does not include Kokkos.
 *
 * The inputs and outputs are non-owning arrays, so the caller can hand over any
 * contiguous row-major memory. The tables are read from RRTMGP's netCDF files by
 * load_tables (ERF_RRTMGP_AMReXLoad.H), which does not use Kokkos either.
 */

#include "ERF_RRTMGP_AMReXArray.H"
#include "ERF_RRTMGP_AMReXLWSolver.H"
#include "ERF_RRTMGP_AMReXGasOptics.H"
#include "ERF_RRTMGP_AMReXCloudOptics.H"
#include "ERF_RRTMGP_AMReXLWLoops.H"

#include <AMReX_BLassert.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Reduce.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstring>
#include <string>
#include <vector>

namespace rrtmgp::amrex_port {

/** Owning N-dimensional row-major array in device memory, filled once from the host */
template <typename T, int N>
class DeviceArray
{
public:
    void define (T const* host_data, std::array<int, N> const& a_n)
    {
        m_n = a_n;
        long size = 1;
        for (int e : m_n) { size *= e; }
        m_data.resize(size);
        if (size > 0) {
            amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, host_data, host_data + size, m_data.begin());
            amrex::Gpu::streamSynchronize();
        }
    }

    [[nodiscard]] Array<T const, N> array () const noexcept
    {
        Array<T const, N> a;
        a.p = m_data.data();
        a.n = m_n;
        return a;
    }

    /** The same, writable, for a table that is computed on the device after define */
    [[nodiscard]] Array<T, N> writable_array () noexcept
    {
        Array<T, N> a;
        a.p = m_data.data();
        a.n = m_n;
        return a;
    }

    [[nodiscard]] int extent (int d) const noexcept { return m_n[d]; }

    /** Reverse the order of the dimensions, so a(i,j,k) becomes a(k,j,i) */
    void reverse_dims ()
    {
        const std::array<int, N> n = m_n;
        std::reverse(m_n.begin(), m_n.end());
        const long size = static_cast<long>(m_data.size());
        if (size == 0) { return; }
        amrex::Gpu::DeviceVector<T> out(size);
        T const* src = m_data.data();
        T* dst = out.data();
        amrex::ParallelFor(size, [=] AMREX_GPU_DEVICE (long i) noexcept
        {
            // The index of the first dimension of the input is that of the last one
            // of the output, whose stride is the product of the other extents
            long r = i;
            int idx[N];
            for (int d = N-1; d >= 0; --d) { idx[d] = static_cast<int>(r % n[d]); r /= n[d]; }
            long j = 0;
            long stride = 1;
            for (int d = 0; d < N; ++d) { j += idx[d] * stride; stride *= n[d]; }
            dst[j] = src[i];
        });
        amrex::Gpu::streamSynchronize();
        m_data = std::move(out);
    }

    [[nodiscard]] std::array<int, N> const& extents () const noexcept { return m_n; }

    /** The bytes of the data, copied to the host, to compare two tables */
    [[nodiscard]] std::vector<char> host_bytes () const
    {
        std::vector<char> b(m_data.size() * sizeof(T));
        if (!b.empty()) {
            amrex::Gpu::dtoh_memcpy_async(b.data(), m_data.data(), b.size());
            amrex::Gpu::streamSynchronize();
        }
        return b;
    }

private:
    amrex::Gpu::DeviceVector<T> m_data;
    std::array<int, N> m_n {};
};

/**
 * The tables of a k-distribution (GasOpticsRRTMGPK) and of the cloud optics from
 * lookup tables (CloudOpticsK), with the same names and shapes. The Planck tables
 * are only filled for the LW (internal sources), and the Rayleigh and solar source
 * tables only for the SW (external sources).
 */
template <typename RealT>
struct RadTables
{
    // Gas optics
    int nband = 0, ngpt = 0, ngas = 0, nflav = 0, neta = 0, npres = 0, ntemp = 0, nPlanckTemp = 0;
    std::vector<std::string> gas_names;      // as in the k-distribution
    std::vector<std::string> key_gas_names;  // the gases that must be given
    RealT temp_ref_min = 0, temp_ref_max = 0, temp_ref_delta = 0;
    RealT press_ref_log_delta = 0, press_ref_trop_log = 0, totplnk_delta = 0;
    DeviceArray<int, 2>   band_lims_gpoint;  // (2,nband)
    DeviceArray<int, 1>   gpoint_bands;      // (ngpt)
    DeviceArray<int, 2>   flavor;            // (2,nflav)
    DeviceArray<int, 2>   gpoint_flavor;     // (2,ngpt)
    DeviceArray<RealT, 1> press_ref_log;
    DeviceArray<RealT, 1> temp_ref;
    DeviceArray<RealT, 3> vmr_ref;
    DeviceArray<RealT, 4> kmajor;            // (ntemp,npres+1,neta,ngpt), see order_by_gpoint
    DeviceArray<RealT, 4> planck_frac;       // (ntemp,npres+1,neta,ngpt)
    DeviceArray<RealT, 2> totplnk;
    DeviceArray<RealT, 4> krayl;             // (2,ntemp,neta,ngpt)
    DeviceArray<RealT, 1> solar_src;         // (ngpt)
    DeviceArray<RealT, 2> band_lims_wvn;     // (2,nband)

    // Minor species, lower (0) and upper (1) atmosphere
    struct Minor
    {
        DeviceArray<RealT, 3> kminor;        // (ntemp,neta,the g-points of the minor gases)
        DeviceArray<int, 2>   minor_limits_gpt;
        DeviceArray<bool, 1>  minor_scales_with_density;
        DeviceArray<bool, 1>  scale_by_complement;
        DeviceArray<int, 1>   idx_minor;
        DeviceArray<int, 1>   idx_minor_scaling;
        DeviceArray<int, 1>   kminor_start;
        DeviceArray<int, 1>   gpt_minor_offset;  // (ngpt+1), see index_minors_by_gpoint
        DeviceArray<int, 1>   gpt_minors;
    };
    Minor minor[2];

    // The constants of get_col_dry, from rrtmgp_constants
    RealT grav = 0, m_dry = 0, m_h2o = 0, avogad = 0;

    // Cloud optics
    int liq_nsteps = 0, ice_nsteps = 0, icergh = 0;
    RealT liq_step_size = 0, ice_step_size = 0;
    RealT radliq_lwr = 0, radliq_upr = 0, radice_lwr = 0, radice_upr = 0;
    DeviceArray<RealT, 2> lut_extliq, lut_ssaliq, lut_asyliq;  // (nsize_liq,nband)
    DeviceArray<RealT, 3> lut_extice, lut_ssaice, lut_asyice;  // (nsize_ice,nband,nrghice)
};

/**
 * Reverse the dimensions of the absorption and Planck-fraction tables, which RRTMGP
 * stores with the g-point first: kmajor and planck_frac (ngpt,neta,npres+1,ntemp)
 * become (ntemp,npres+1,neta,ngpt), krayl (ngpt,neta,ntemp,2) becomes
 * (2,ntemp,neta,ngpt) and kminor (ngpt,neta,ntemp) becomes (ntemp,neta,ngpt). The
 * gas-optics kernels loop over the g-points fastest, so they then read consecutive
 * entries of the tables. The values are not changed.
 */
template <typename RealT>
void
order_by_gpoint (RadTables<RealT>& t)
{
    t.kmajor.reverse_dims();
    t.planck_frac.reverse_dims();
    t.krayl.reverse_dims();
    t.minor[0].kminor.reverse_dims();
    t.minor[1].kminor.reverse_dims();
}

/**
 * For each g-point, the minor gases of the lower and of the upper atmosphere whose
 * g-point ranges include it, in their order in the tables: gpt_minors[
 * gpt_minor_offset(igpt) : gpt_minor_offset(igpt+1) ]. The fused gas-optics kernels
 * use these to add the minor optical depths of each g-point in the order RRTMGP
 * adds them.
 */
template <typename RealT>
void
index_minors_by_gpoint (RadTables<RealT>& t)
{
    for (auto& m : t.minor) {
        const int nminor = m.minor_limits_gpt.extent(1);
        const std::vector<char> bytes = m.minor_limits_gpt.host_bytes();
        std::vector<int> limits(bytes.size() / sizeof(int));
        if (!bytes.empty()) { std::memcpy(limits.data(), bytes.data(), bytes.size()); }
        std::vector<int> offset(t.ngpt+1, 0);
        std::vector<int> minors;
        for (int igpt = 0; igpt < t.ngpt; ++igpt) {
            offset[igpt] = static_cast<int>(minors.size());
            for (int imnr = 0; imnr < nminor; ++imnr) {
                // limits is (2,nminor)
                if (limits[imnr] <= igpt && igpt <= limits[nminor + imnr]) { minors.push_back(imnr); }
            }
        }
        offset[t.ngpt] = static_cast<int>(minors.size());
        m.gpt_minor_offset.define(offset.data(), {t.ngpt+1});
        m.gpt_minors.define(minors.data(), {static_cast<int>(minors.size())});
    }
}

/** The minor-species tables m with the layer limits (ncol,2), for the gas-optics kernels */
template <typename RealT>
MinorSpecies<RealT>
minor_species (typename RadTables<RealT>::Minor const& m, Array<int const, 2> const& layer_limits)
{
    MinorSpecies<RealT> r;
    r.kminor                    = m.kminor.array();
    r.minor_limits_gpt          = m.minor_limits_gpt.array();
    r.minor_scales_with_density = m.minor_scales_with_density.array();
    r.scale_by_complement       = m.scale_by_complement.array();
    r.idx_minor                 = m.idx_minor.array();
    r.idx_minor_scaling         = m.idx_minor_scaling.array();
    r.kminor_start              = m.kminor_start.array();
    r.gpt_minor_offset          = m.gpt_minor_offset.array();
    r.gpt_minors                = m.gpt_minors.array();
    r.layer_limits              = layer_limits;
    return r;
}

/**
 * The LW fluxes that ERF asks for, (ncol,nlay+1) and by band (ncol,nlay+1,nband).
 * The clean-clear-sky and clean-sky fluxes are only written when asked for. The
 * first extents may be larger than ncol.
 */
template <typename RealT>
struct LWFluxes
{
    Array<RealT, 2> flux_up, flux_dn;
    Array<RealT, 3> bnd_flux_up, bnd_flux_dn;
    Array<RealT, 2> clrsky_flux_up, clrsky_flux_dn;
    Array<RealT, 2> clnclrsky_flux_up, clnclrsky_flux_dn;
    Array<RealT, 2> clnsky_flux_up, clnsky_flux_dn;
};

namespace lw_driver_detail {

inline std::string
lower_case (std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(), [] (unsigned char c) { return std::tolower(c); });
    return s;
}

// Index of name in names, ignoring case, or -1, as string_loc_in_array
inline int
find_name (std::string const& name, std::vector<std::string> const& names)
{
    for (int i = 0; i < int(names.size()); ++i) {
        if (lower_case(names[i]) == lower_case(name)) { return i; }
    }
    return -1;
}

// vmr(:,:,igas) = 0, for a gas of the k-distribution that is not given
template <typename RealT>
void
zero_vmr (int ncol, int nlay, Array<RealT, 3> const& vmr, int igas)
{
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        vmr(icol,ilay,igas) = 0;
    });
}

// The angle and weight of first-order Gaussian quadrature, which is all ERF uses
template <typename RealT>
void
set_gauss (Array<RealT, 1> const& Ds, Array<RealT, 1> const& wts, RealT D, RealT w)
{
    amrex::ParallelFor(1, [=] AMREX_GPU_DEVICE (int i) noexcept
    {
        Ds (i) = D;
        wts(i) = w;
    });
}

} // namespace lw_driver_detail

/**
 * Largest |b - a| relative to the largest |a|, over the first nrows entries of the
 * first dimension
 */
template <typename RealT, int N>
RealT
max_rel_diff (Array<RealT const, N> const& a, Array<RealT const, N> const& b, int nrows)
{
    long n = nrows;
    for (int d = 1; d < N; ++d) { n *= a.extent(d); }
    if (n == 0) { return 0; }
    RealT const* pa = a.p;
    RealT const* pb = b.p;
    amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpMax> reduce_op;
    amrex::ReduceData<RealT, RealT> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;
    reduce_op.eval(n, reduce_data, [=] AMREX_GPU_DEVICE (long i) -> ReduceTuple
    {
        return {std::abs(pb[i] - pa[i]), std::abs(pa[i])};
    });
    auto const r = reduce_data.value(reduce_op);
    RealT const diff = amrex::get<0>(r);
    RealT const mag  = amrex::get<1>(r);
    return (mag > 0) ? diff / mag : diff;
}

/**
 * LW gas optics with internal sources, as RRTMGP's GasOpticsRRTMGPK::gas_optics.
 * The temperatures are
 * those already limited to the table. The outputs are tau and the sources, all
 * (ncol,nlay,ngpt), and the surface source (ncol,ngpt).
 */
template <typename RealT>
void
gas_optics_lw (RadTables<RealT> const& k, int ncol, int nlay, bool top_at_1,
               Array<RealT const, 2> const& play, Array<RealT const, 2> const& plev,
               Array<RealT const, 2> const& tlay, Array<RealT const, 2> const& tlev,
               Array<RealT const, 1> const& tsfc,
               Array<RealT const, 3> const& concs, std::vector<std::string> const& conc_names,
               Array<RealT, 3> const& optics_tau,
               Array<RealT, 3> const& lay_source, Array<RealT, 3> const& lev_source_inc,
               Array<RealT, 3> const& lev_source_dec, Array<RealT, 2> const& sfc_source)
{
    BL_PROFILE("rrtmgp::gas_optics_lw_amrex");
    using lw_driver_detail::find_name;

    const int ngpt  = k.ngpt;
    const int nband = k.nband;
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

    // The volume mixing ratios, the dry air column and the gas columns
    ScratchArray<RealT, 3> vmr_s    (ncol, nlay, ngas);
    ScratchArray<RealT, 1> g0_s     (ncol);
    ScratchArray<RealT, 2> col_dry_s(ncol, nlay);
    ScratchArray<RealT, 3> col_gas_s(ncol, nlay, ngas+1);
    auto const& vmr     = vmr_s.array();
    auto const& col_gas = col_gas_s.array();
    auto const& tau     = optics_tau;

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

    // The optical depths and the Planck sources, in one kernel by g-point. RRTMGP
    // computes them by g-point and then transposes them to (ncol,nlay,ngpt); here
    // they are written that way.
    const int sfc_lay = top_at_1 ? nlay-1 : 0;
    gas_optics_kernel_lw<RealT>(ncol, nlay, nband, ngpt, k.nPlanckTemp, idx_h2o, play, tlay, tlev, tsfc,
                                sfc_lay, col_gas, fmajor, fminor_s.array(), col_mix_s.array(), jeta,
                                tropo, jtemp, jpress, k.gpoint_flavor.array(), k.gpoint_bands.array(),
                                k.kmajor.array(),
                                minor_species<RealT>(k.minor[0], itropo_lower_s.array()),
                                minor_species<RealT>(k.minor[1], itropo_upper_s.array()),
                                k.planck_frac.array(), k.temp_ref_min, k.totplnk_delta, k.totplnk.array(),
                                tau, sfc_source, lay_source, lev_source_inc, lev_source_dec);
}

/**
 * RRTMGP's rte_lw with one quadrature angle: the solve and the reduction of the
 * spectral fluxes to broadband fluxes and, when bnd_flux_up.p is not null, fluxes by
 * band. When tau_add.p is not null, the optical depth is tau + tau_add.
 */
template <typename RealT>
void
rte_lw (RadTables<RealT> const& k, int ncol, int nlay, bool top_at_1,
        Array<RealT const, 1> const& Ds, Array<RealT const, 1> const& wts,
        Array<RealT const, 3> const& tau, Array<RealT const, 3> const& tau_add,
        Array<RealT const, 3> const& lay_source, Array<RealT const, 3> const& lev_source_inc,
        Array<RealT const, 3> const& lev_source_dec, Array<RealT const, 2> const& sfc_source,
        Array<RealT const, 2> const& emis_sfc_T,
        Array<RealT, 2> const& flux_up, Array<RealT, 2> const& flux_dn,
        Array<RealT, 3> const& bnd_flux_up, Array<RealT, 3> const& bnd_flux_dn)
{
    BL_PROFILE("rrtmgp::rte_lw_amrex_driver");

    const int ngpt  = k.ngpt;
    const int nband = k.nband;
    const int nlev  = nlay+1;

    ScratchArray<RealT, 3> gpt_flux_up_s (ncol, nlev, ngpt);
    ScratchArray<RealT, 3> gpt_flux_dn_s (ncol, nlev, ngpt);
    ScratchArray<RealT, 2> sfc_emis_gpt_s(ncol, ngpt);
    auto const& gpt_flux_up = gpt_flux_up_s.array();
    auto const& gpt_flux_dn = gpt_flux_dn_s.array();

    // Lower boundary condition -- expand surface emissivity by band to gpoints
    expand_and_transpose<RealT>(ncol, nband, k.band_lims_gpoint.array(), emis_sfc_T, sfc_emis_gpt_s.array());

    // Upper boundary condition: zero incident diffuse flux
    apply_BC<RealT>(ncol, nlay, ngpt, top_at_1, gpt_flux_dn);

    lw_solver_noscat_GaussQuad<RealT>(ncol, nlay, ngpt, top_at_1, 1, Ds, wts, tau, tau_add,
                                      lay_source, lev_source_inc, lev_source_dec,
                                      sfc_emis_gpt_s.array(), sfc_source, gpt_flux_up, gpt_flux_dn);

    // ...and reduce spectral fluxes to desired output quantities
    sum_fluxes<RealT, 2>(ncol, nlev, nband, k.band_lims_gpoint.array(), {gpt_flux_up, gpt_flux_dn},
                         {flux_up, flux_dn}, {bnd_flux_up, bnd_flux_dn});
}

/**
 * The LW of ERF's rrtmgp_main: cloud optics and their subcolumn sampling, then
 * rrtmgp_lw. The inputs are the layer (ncol,nlay) and level (ncol,nlay+1)
 * pressures and temperatures, the surface temperature and emissivity (ncol), the
 * gas volume mixing ratios (ncol,nlay,ngas) with their names, and the cloud water
 * paths, effective radii and fraction (ncol,nlay). ERF has no LW aerosols; the
 * Kokkos version adds a zero aerosol optical depth, which this one leaves out.
 */
template <typename RealT>
void
rrtmgp_lw (RadTables<RealT> const& k, int ncol, int nlay,
           Array<RealT const, 2> const& p_lay, Array<RealT const, 2> const& t_lay,
           Array<RealT const, 2> const& p_lev, Array<RealT const, 2> const& t_lev,
           Array<RealT const, 1> const& t_sfc, Array<RealT const, 1> const& sfc_emis,
           Array<RealT const, 3> const& concs, std::vector<std::string> const& conc_names,
           Array<RealT const, 2> const& lwp, Array<RealT const, 2> const& iwp,
           Array<RealT const, 2> const& rel, Array<RealT const, 2> const& rei,
           Array<RealT const, 2> const& cldfrac, bool do_subcol_sampling,
           LWFluxes<RealT> const& fluxes, bool extra_clnclrsky_diag, bool extra_clnsky_diag)
{
    BL_PROFILE("rrtmgp::rrtmgp_lw_amrex");

    const int nbnd = k.nband;
    const int ngpt = k.ngpt;

    // ---- Clouds, from rrtmgp_main ----
    // Limit effective radii to be within bounds of lookup table
    ScratchArray<RealT, 2> rel_limited_s(ncol, nlay);
    ScratchArray<RealT, 2> rei_limited_s(ncol, nlay);
    limit_to_bounds_2d<RealT>(rel, k.radliq_lwr, k.radliq_upr, rel_limited_s.array());
    limit_to_bounds_2d<RealT>(rei, k.radice_lwr, k.radice_upr, rei_limited_s.array());

    // Cloud optical depth by band
    ScratchArray<RealT, 3> cloud_tau_s(ncol, nlay, nbnd);
    cloud_optics_lw<RealT>(ncol, nlay, nbnd, lwp, iwp, rel_limited_s.array(), rei_limited_s.array(),
                           k.liq_nsteps, k.liq_step_size, k.radliq_lwr,
                           k.lut_extliq.array(), k.lut_ssaliq.array(), k.lut_asyliq.array(),
                           k.ice_nsteps, k.ice_step_size, k.radice_lwr,
                           k.lut_extice.array(), k.lut_ssaice.array(), k.lut_asyice.array(), k.icergh,
                           cloud_tau_s.array());

    // Map bands -> gpoints based on cloud fraction and overlap assumption (MCICA)
    ScratchArray<RealT, 3> clouds_tau_s(ncol, nlay, ngpt);
    subsampled_clouds_lw<RealT>(ncol, nlay, nbnd, ngpt, cloud_tau_s.array(), k.gpoint_bands.array(),
                                cldfrac, p_lay, do_subcol_sampling, clouds_tau_s.array());

    // ---- rrtmgp_lw ----
    // Reset fluxes to zero; only (ncol,nlay+1) of each is reset, as in the Kokkos version
    auto zero2d = [&] (Array<RealT, 2> const& f) {
        set_value(Array<RealT, 2>(f.p, ncol, nlay+1), RealT(0));
    };
    zero2d(fluxes.flux_up);
    zero2d(fluxes.flux_dn);
    zero2d(fluxes.clrsky_flux_up);
    zero2d(fluxes.clrsky_flux_dn);
    if (extra_clnclrsky_diag) { zero2d(fluxes.clnclrsky_flux_up); zero2d(fluxes.clnclrsky_flux_dn); }
    if (extra_clnsky_diag)    { zero2d(fluxes.clnsky_flux_up);    zero2d(fluxes.clnsky_flux_dn);    }
    set_value(Array<RealT, 3>(fluxes.bnd_flux_up.p, ncol, nlay+1, nbnd), RealT(0));
    set_value(Array<RealT, 3>(fluxes.bnd_flux_dn.p, ncol, nlay+1, nbnd), RealT(0));

    // Whether the first layer is the top one
    RealT p_top[2];
    amrex::Gpu::dtoh_memcpy_async(&p_top[0], p_lay.p         , sizeof(RealT));
    amrex::Gpu::dtoh_memcpy_async(&p_top[1], p_lay.p + nlay-1, sizeof(RealT));
    amrex::Gpu::streamSynchronize();
    const bool top_at_1 = p_top[0] < p_top[1];

    // Surface emissivity (transposed in RRTMGP)
    ScratchArray<RealT, 2> emis_sfc_T_s(nbnd, ncol);
    expand_sfc_emis<RealT>(ncol, nbnd, sfc_emis, emis_sfc_T_s.array());

    // Weights and angle secants for first order (k=1) Gaussian quadrature, from the
    // table in rrtmgp_lw (Clough et al, 1992, doi:10.1029/92JD01419)
    ScratchArray<RealT, 1> Ds_s (1);
    ScratchArray<RealT, 1> wts_s(1);
    lw_driver_detail::set_gauss<RealT>(Ds_s.array(), wts_s.array(), RealT(1.66), RealT(0.5));

    // Limit temperatures for gas optics look-up tables
    ScratchArray<RealT, 2> t_lay_limited_s(ncol, nlay  );
    ScratchArray<RealT, 2> t_lev_limited_s(ncol, nlay+1);
    limit_to_bounds_2d<RealT>(t_lay, k.temp_ref_min, k.temp_ref_max, t_lay_limited_s.array());
    limit_to_bounds_2d<RealT>(t_lev, k.temp_ref_min, k.temp_ref_max, t_lev_limited_s.array());

    // Gas optics, and the sources
    ScratchArray<RealT, 3> optics_s        (ncol, nlay, ngpt);
    ScratchArray<RealT, 3> lay_source_s    (ncol, nlay, ngpt);
    ScratchArray<RealT, 3> lev_source_inc_s(ncol, nlay, ngpt);
    ScratchArray<RealT, 3> lev_source_dec_s(ncol, nlay, ngpt);
    ScratchArray<RealT, 2> sfc_source_s    (ncol, ngpt);
    auto const& optics = optics_s.array();
    gas_optics_lw<RealT>(k, ncol, nlay, top_at_1, p_lay, p_lev, t_lay_limited_s.array(),
                         t_lev_limited_s.array(), t_sfc, concs, conc_names, optics,
                         lay_source_s.array(), lev_source_inc_s.array(), lev_source_dec_s.array(),
                         sfc_source_s.array());

    // The clouds are not added into optics: the solves that include them add
    // clouds_tau to it as they read it, which gives the same optical depths as the
    // increment of the Kokkos version. So optics stays the gas optics, which the
    // Kokkos version computes a second time for the clean-sky fluxes (it would add
    // aerosols to the first, and ERF has none).
    auto const& clouds_tau = clouds_tau_s.array();
    auto solve = [&] (Array<RealT const, 3> const& tau_add, Array<RealT, 2> const& up, Array<RealT, 2> const& dn,
                      Array<RealT, 3> const& bnd_up, Array<RealT, 3> const& bnd_dn) {
        rte_lw<RealT>(k, ncol, nlay, top_at_1, Ds_s.array(), wts_s.array(), optics, tau_add,
                      lay_source_s.array(), lev_source_inc_s.array(), lev_source_dec_s.array(),
                      sfc_source_s.array(), emis_sfc_T_s.array(), up, dn, bnd_up, bnd_dn);
    };

    if (extra_clnclrsky_diag) {
        // Compute clean-clear-sky fluxes before we add in aerosols and clouds
        solve({}, fluxes.clnclrsky_flux_up, fluxes.clnclrsky_flux_dn, {}, {});
    }

    // Compute clear-sky fluxes before we add in clouds
    solve({}, fluxes.clrsky_flux_up, fluxes.clrsky_flux_dn, {}, {});

    // Compute allsky fluxes, with the clouds
    solve(clouds_tau, fluxes.flux_up, fluxes.flux_dn, fluxes.bnd_flux_up, fluxes.bnd_flux_dn);

    if (extra_clnsky_diag) {
        // Compute clean-sky fluxes, the gas optics without aerosols and with the clouds
        solve(clouds_tau, fluxes.clnsky_flux_up, fluxes.clnsky_flux_dn, {}, {});
    }
}

} // namespace rrtmgp::amrex_port
#endif
