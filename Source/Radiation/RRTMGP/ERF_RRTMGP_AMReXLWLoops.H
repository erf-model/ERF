#ifndef ERF_RRTMGP_AMREX_LW_LOOPS_H
#define ERF_RRTMGP_AMREX_LW_LOOPS_H

/**
 * AMReX port of the remaining loops of the RRTMGP longwave path, around the kernels
 * ported in the other ERF_RRTMGP_AMReX*.H headers: the set-up in ERF's rrtmgp_lw,
 * the column amounts and reorderings of gas optics, the tropopause limits of
 * compute_tau_absorption, the increments of optical properties, the subcolumn
 * sampling of the clouds, the reduction of the spectral fluxes and the LW heating
 * rate. They come from ERF_RRTMGP_Interface.cpp, ERF_RRTMGP_Utils.H and, under
 * Submodules/RRTMGP/cpp (RRTMGP_ENABLE_KOKKOS path), mo_gas_optics_rrtmgp.h,
 * mo_gas_concentrations.h, mo_rrtmgp_util_reorder_kernels.h,
 * mo_optical_props_kernels.h, mo_fluxes_broadband_kernels.h,
 * mo_fluxes_byband_kernels.h and conv::Random in rrtmgp_conversion.h.
 *
 * As in the other ports, the loop bodies are copied with the arithmetic and its
 * order unchanged, so that the two versions can be compared bit for bit.
 */

#include "ERF_RRTMGP_AMReXArray.H"
#include "ERF_Constants.H"

#include <algorithm>
#include <cmath>
#include <limits>

namespace rrtmgp::amrex_port {

/** Set every entry of a to v, as Kokkos::deep_copy(view, value) does */
template <typename T, int N>
void
set_value (Array<T,N> const& a, T v)
{
    long n = 1;
    for (int d = 0; d < N; ++d) { n *= a.extent(d); }
    T* p = a.data();
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (long i) noexcept
    {
        p[i] = v;
    });
}

/** Clamp to [lower, upper], as limit_to_bounds_2d in ERF_RRTMGP_Utils.H */
template <typename RealT>
void
limit_to_bounds_2d (Array<RealT const,2> const& arr_in, RealT lower, RealT upper,
                    Array<RealT,2> const& arr_out)
{
    const int ex0 = arr_out.extent(0);
    const int ex1 = arr_out.extent(1);
    flat_for(ex0, ex1, [=] AMREX_GPU_DEVICE (int i, int j) noexcept
    {
        arr_out(i, j) = std::min(std::max(arr_in(i, j), lower), upper);
    });
}

/** Surface emissivity by band, transposed: emis_sfc_T(ibnd,icol) = sfc_emis(icol) */
template <typename RealT>
void
expand_sfc_emis (int ncol, int nbnd, Array<RealT const,1> const& sfc_emis, Array<RealT,2> const& emis_sfc_T)
{
    flat_for(ncol, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ibnd) noexcept
    {
        emis_sfc_T(ibnd,icol) = sfc_emis(icol);
    });
}

/**
 * vmr(:,:,igas) = concs(:,:,igas_desc), which is what GasConcsK::get_vmr writes
 * into the slice of vmr for gas igas
 */
template <typename RealT>
void
get_vmr (int ncol, int nlay, Array<RealT const,3> const& concs, int igas_desc,
         Array<RealT,3> const& vmr, int igas)
{
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        vmr(icol,ilay,igas) = concs(icol,ilay,igas_desc);
    });
}

/**
 * Column amounts of dry air from the hydrostatic equation, as
 * GasOpticsRRTMGPK::get_col_dry without latitude. The water vapor is
 * vmr(:,:,idx_h2o).
 */
template <typename RealT>
void
get_col_dry (int ncol, int nlev, Array<RealT const,3> const& vmr, int idx_h2o,
             Array<RealT const,2> const& plev, Array<RealT,1> const& g0, Array<RealT,2> const& col_dry,
             RealT grav, RealT m_dry, RealT m_h2o, RealT avogad)
{
    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
    {
        g0(icol) = grav;
    });

    flat_for(ncol, nlev-1, [=] AMREX_GPU_DEVICE (int icol, int ilev) noexcept
    {
        RealT delta_plev = std::fabs(plev(icol,ilev) - plev(icol,ilev+1));
        // Get average mass of moist air per mole of moist air
        RealT fact = 1. / (1.+vmr(icol,ilev,idx_h2o));
        RealT m_air = (m_dry + m_h2o * vmr(icol,ilev,idx_h2o)) * fact;
        col_dry(icol,ilev) = 10. * delta_plev * avogad * fact/(1000.*m_air*100.*g0(icol));
    });
}

/** col_gas(:,:,0) is the dry air column and col_gas(:,:,igas+1) that of gas igas */
template <typename RealT>
void
fill_col_gas (int ncol, int nlay, int ngas, Array<RealT const,3> const& vmr,
              Array<RealT const,2> const& col_dry, Array<RealT,3> const& col_gas)
{
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        col_gas(icol,ilay,0) = col_dry(icol,ilay);
    });
    flat_for(ncol, nlay, ngas, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igas) noexcept
    {
        col_gas(icol,ilay,igas+1) = vmr(icol,ilay,igas) * col_dry(icol,ilay);
    });
}

/**
 * The layer limits of the lower and upper atmosphere for the minor-species
 * kernels, from the start of compute_tau_absorption
 */
template <typename RealT>
void
tropo_layer_limits (int ncol, int nlay, bool top_at_1, Array<bool const,2> const& tropo,
                    Array<RealT const,2> const& play,
                    Array<int,2> const& itropo_lower, Array<int,2> const& itropo_upper)
{
    int huge  = std::numeric_limits<int>::max();
    int small = std::numeric_limits<int>::min();

    if (top_at_1) {

        amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
        {
            itropo_lower(icol,1) = nlay - 1;
            {
                int minloc = huge;
                RealT mn = (RealT) huge;
                for (int i=0; i<nlay; i++) {
                    if ( tropo(icol,i) ) {
                        if (play(icol,i) < mn) {
                            minloc = i;
                        }
                        mn = std::fmin(mn,play(icol,i));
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
                        mx = std::fmax(mx,play(icol,i));
                    }
                }
                itropo_upper(icol,1) = maxloc;
            }
        });

    } else {  // top_at_1

        amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
        {
            itropo_lower(icol,0) = 0;
            {
                int minloc = huge;
                RealT mn = (RealT) huge;
                for (int i=0; i<nlay; i++) {
                    if ( tropo(icol,i) ) {
                        if (play(icol,i) < mn) {
                            minloc = i;
                        }
                        mn = std::fmin(mn,play(icol,i));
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
                        mx = std::fmax(mx,play(icol,i));
                    }
                }
                itropo_upper(icol,0) = maxloc;
            }
        });

    }  // top_at_1
}

/** (x,y,z) -> (z,y,x), as reorder_123x321_kernel */
template <typename T>
void
reorder123x321 (int d1, int d2, int d3, Array<T const,3> const& array_in, Array<T,3> const& array_out)
{
    flat_for(d1, d2, d3, [=] AMREX_GPU_DEVICE (int i1, int i2, int i3) noexcept
    {
        array_out(i3,i2,i1) = array_in(i1,i2,i3);
    });
}

/** sfc_source(icol,igpt) = sfc_source_t(igpt,icol), from GasOpticsRRTMGPK::source */
template <typename T>
void
transpose_sfc_source (int ncol, int ngpt, Array<T const,2> const& sfc_source_t, Array<T,2> const& sfc_source)
{
    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        sfc_source(icol,igpt) = sfc_source_t(igpt,icol);
    });
}

/** tau1 += tau2, both by g-point */
template <typename RealT>
void
increment_1scalar_by_1scalar (int ncol, int nlay, int ngpt, Array<RealT,3> const& tau1,
                              Array<RealT const,3> const& tau2)
{
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        tau1(icol,ilay,igpt) = tau1(icol,ilay,igpt) + tau2(icol,ilay,igpt);
    });
}

/** tau1 += tau2, tau1 by g-point and tau2 by band */
template <typename RealT>
void
inc_1scalar_by_1scalar_bybnd (int ncol, int nlay, int ngpt, Array<RealT,3> const& tau1,
                              Array<RealT const,3> const& tau2, int nbnd, Array<int const,2> const& gpt_lims)
{
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        for (int ibnd=0; ibnd<nbnd; ibnd++) {
            if (igpt >= gpt_lims(0,ibnd) && igpt <= gpt_lims(1,ibnd) ) {
                tau1(icol,ilay,igpt) += tau2(icol,ilay,ibnd);
            }
        }
    });
}

/** Spectral reduction over all g-points */
template <typename RealT>
void
sum_broadband (int ncol, int nlev, int ngpt, Array<RealT const,3> const& spectral_flux,
               Array<RealT,2> const& broadband_flux)
{
    flat_for(ncol, nlev, [=] AMREX_GPU_DEVICE (int icol, int ilev) noexcept
    {
        RealT bb_flux_s = 0.0;
        for (int igpt=0; igpt<ngpt; igpt++) {
            bb_flux_s += spectral_flux(icol, ilev, igpt);
        }
        broadband_flux(icol, ilev) = bb_flux_s;
    });
}

/** Net flux: spectral reduction over all g-points */
template <typename RealT>
void
net_broadband (int ncol, int nlev, int ngpt, Array<RealT const,3> const& spectral_flux_dn,
               Array<RealT const,3> const& spectral_flux_up, Array<RealT,2> const& broadband_flux_net)
{
    flat_for(ncol, nlev, [=] AMREX_GPU_DEVICE (int icol, int ilev) noexcept
    {
        RealT diff = spectral_flux_dn(icol, ilev, 0) - spectral_flux_up(icol, ilev, 0);
        broadband_flux_net(icol, ilev) = diff;
    });
    flat_for(ncol, nlev, [=] AMREX_GPU_DEVICE (int icol, int ilev) noexcept
    {
        for (int igpt=1; igpt<ngpt; igpt++) {
            RealT diff = spectral_flux_dn(icol, ilev, igpt) - spectral_flux_up(icol, ilev, igpt);
            broadband_flux_net(icol,ilev) += diff;
        }
    });
}

/** Net flux when the broadband fluxes up and down are already available */
template <typename RealT>
void
net_broadband (int ncol, int nlev, Array<RealT const,2> const& flux_dn, Array<RealT const,2> const& flux_up,
               Array<RealT,2> const& broadband_flux_net)
{
    flat_for(ncol, nlev, [=] AMREX_GPU_DEVICE (int icol, int ilev) noexcept
    {
        broadband_flux_net(icol,ilev) = flux_dn(icol,ilev) - flux_up(icol,ilev);
    });
}

/** Spectral reduction over the g-points of each band */
template <typename RealT>
void
sum_byband (int ncol, int nlev, int nbnd, Array<int const,2> const& bnd_lims,
            Array<RealT const,3> const& spectral_flux, Array<RealT,3> const& byband_flux)
{
    flat_for(ncol, nlev, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilev, int ibnd) noexcept
    {
        RealT bb_flux_s = 0.0;
        for (int igpt=bnd_lims(0,ibnd); igpt<=bnd_lims(1,ibnd); igpt++) {
            bb_flux_s += spectral_flux(icol,ilev,igpt);
        }
        byband_flux(icol,ilev,ibnd) = bb_flux_s;
    });
}

/** Net flux by band */
template <typename RealT>
void
net_byband (int ncol, int nlev, int nbnd, Array<RealT const,3> const& bnd_flux_dn,
            Array<RealT const,3> const& bnd_flux_up, Array<RealT,3> const& bnd_flux_net)
{
    flat_for(ncol, nlev, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilev, int ibnd) noexcept
    {
        bnd_flux_net(icol,ilev,ibnd) = bnd_flux_dn(icol,ilev,ibnd) - bnd_flux_up(icol,ilev,ibnd);
    });
}

/**
 * The pseudo-random number generator of RRTMGP's conv::Random (from YAKL), with the
 * same state, warm-up and output, so that the subcolumn masks are the same
 */
class Random
{
    using u8 = unsigned long long;
    static constexpr u8 rot (u8 x, u8 k) { return (((x)<<(k))|((x)>>(64-(k)))); }
    struct State { u8 a, b, c, d; };
    State state;

public:
    AMREX_GPU_HOST_DEVICE explicit Random (u8 seed) { set_seed(seed); }

    AMREX_GPU_HOST_DEVICE void set_seed (u8 seed)
    {
        state.a = 0xf1ea5eed;  state.b = seed;  state.c = seed;  state.d = seed;
        for (int i=0; i<20; ++i) { gen(); }
    }

    AMREX_GPU_HOST_DEVICE u8 gen ()
    {
        u8 e    = state.a - rot(state.b, 7);
        state.a = state.b ^ rot(state.c,13);
        state.b = state.c + rot(state.d,37);
        state.c = state.d + e;
        state.d = e       + state.a;
        return state.d;
    }

    /** A floating point value between 0 and 1 */
    template <class T>
    AMREX_GPU_HOST_DEVICE T genFP ()
    {
        return static_cast<T>(gen()) / static_cast<T>(std::numeric_limits<u8>::max());
    }
};

/**
 * Subcolumn cloud mask, 1 for cloud and 0 for none, as get_subcolumn_mask in
 * ERF_RRTMGP_Interface.cpp: overlap_option 0 makes every g-point of a cloudy layer
 * cloudy, and anything else is maximum-random overlap.
 */
template <typename RealT>
void
get_subcolumn_mask (int ncol, int nlay, int ngpt, Array<RealT const,2> const& cldf, int overlap_option,
                    Array<int const,1> const& seeds, Array<int,3> const& subcolumn_mask)
{
    RealT constexpr one = 1;

    // Subcolumn generators are a means for producing a variable x(i,j,k), where
    //
    //     c(i,j,k) = 1 for x(i,j,k) >  1 - cldf(i,j)
    //     c(i,j,k) = 0 for x(i,j,k) <= 1 - cldf(i,j)
    //
    // I am going to call this "cldx" to be just slightly less ambiguous
    ScratchArray<RealT,3> cldx_s(ncol, nlay, ngpt);
    auto const& cldx = cldx_s.array();

    // Apply overlap assumption to set cldx
    if (overlap_option == 0) {  // Dummy mask, always cloudy
        set_value(cldx, RealT(1));
    } else {  // Default case, maximum-random overlap
        // Maximum-random overlap (eq (14) in Raisanen et al. 2004); see get_subcolumn_mask
        // in ERF_RRTMGP_Interface.cpp.
        // First, fill cldx with random numbers.
        flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
        {
            Random rand(seeds(icol) + ilay*ngpt + igpt);
            cldx(icol,ilay,igpt) = rand.template genFP<RealT>();
        });

        // Step down columns and apply algorithm from eq (14)
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            for (int ilay = 1; ilay < nlay; ilay++) {
                // Check cldx in level above and see if it satisfies conditions to create a cloudy subcolumn
                if (cldx(icol,ilay-1,igpt) > one - cldf(icol,ilay-1)) {
                    // Cloudy subcolumn above, use same random number here so that clouds in these two adjacent
                    // layers are maximimally overlapped
                    cldx(icol,ilay,igpt) = cldx(icol,ilay-1,igpt);
                } else {
                    // Cloud-less above, use new random number so that clouds are distributed
                    // randomly in this layer, scaled to [0, one - cldf(ilay-1)]
                    cldx(icol,ilay,igpt) = cldx(icol,ilay  ,igpt) * (one - cldf(icol,ilay-1));
                }
            }
        });
    }

    // Use cldx array to create subcolumn mask
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        if (cldx(icol,ilay,igpt) > one - cldf(icol,ilay)) {
            subcolumn_mask(icol,ilay,igpt) = 1;
        } else {
            subcolumn_mask(icol,ilay,igpt) = 0;
        }
    });
}

/**
 * The LW overload of get_subsampled_clouds in ERF_RRTMGP_Interface.cpp: the cloud
 * optical depth by band, cloud_tau(ncol,nlay,nbnd), mapped to g-points with the
 * subcolumn cloud mask (MCICA), into subsampled_tau(ncol,nlay,ngpt)
 */
template <typename RealT>
void
subsampled_clouds_lw (int ncol, int nlay, int nbnd, int ngpt, Array<RealT const,3> const& cloud_tau,
                      Array<int const,1> const& gpoint_bands, Array<RealT const,2> const& cld,
                      Array<RealT const,2> const& p_lay, bool do_subcol_sampling,
                      Array<RealT,3> const& subsampled_tau)
{
    // "Radiative cloud fraction": no cloud where the cloud has no optical properties
    ScratchArray<RealT,2> cldfrac_rad_s(ncol, nlay);
    auto const& cldfrac_rad = cldfrac_rad_s.array();
    set_value(cldfrac_rad, RealT(0));
    flat_for(ncol, nlay, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilay, int ibnd) noexcept
    {
        if (cloud_tau(icol,ilay,ibnd) > 0) {
            cldfrac_rad(icol,ilay) = cld(icol,ilay);
        }
    });

    int overlap = do_subcol_sampling ? 1 : 0;

    // Seeds from the decimal part of the pressure, as in the Kokkos version
    ScratchArray<int,1> seeds_s(ncol);
    auto const& seeds = seeds_s.array();
    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
    {
        seeds(icol) = 1e9 * (p_lay(icol,nlay-1) - int(p_lay(icol,nlay-1)));
    });

    ScratchArray<int,3> cldmask_s(ncol, nlay, ngpt);
    auto const& cldmask = cldmask_s.array();
    get_subcolumn_mask<RealT>(ncol, nlay, ngpt, Array<RealT const,2>(cldfrac_rad.p, ncol, nlay), overlap,
                              Array<int const,1>(seeds.p, ncol), cldmask);

    // Assign optical properties to subcolumns (note this implements MCICA)
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        auto ibnd = gpoint_bands(igpt);
        if (cldmask(icol,ilay,igpt) == 1) {
            subsampled_tau(icol,ilay,igpt) = cloud_tau(icol,ilay,ibnd);
        } else {
            subsampled_tau(icol,ilay,igpt) = 0;
        }
    });
}

/**
 * Heating rate from the net flux into each layer, as compute_heating_rate in
 * ERF_RRTMGP_Utils.H
 */
template <typename RealT>
void
compute_heating_rate (Array<RealT const,2> const& flux_up, Array<RealT const,2> const& flux_dn,
                      Array<RealT const,2> const& rho, Array<RealT const,2> const& dz,
                      Array<RealT,2> const& heating_rate)
{
    const int ncol = flux_up.extent(0);
    const int nlay = flux_up.extent(1)-1;
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        // NOTE: This calculation defines Fnet = Up - Dn
        //       H = dT/dt = g/Cp dF/dP
        //       Using dF/dz * dz/dP = dF/dz * (1/(-rho*g)) = dF/dP
        //       We have: dT/dt = dF/dz * (1/(-rho*Cp))
        heating_rate(icol,ilay) = ( flux_up(icol,ilay+1) - flux_up(icol,ilay)
                                  - flux_dn(icol,ilay+1) + flux_dn(icol,ilay) )
                                  / ( -rho(icol,ilay) * dz(icol,ilay) * Cp_d );
    });
}

} // namespace rrtmgp::amrex_port
#endif
