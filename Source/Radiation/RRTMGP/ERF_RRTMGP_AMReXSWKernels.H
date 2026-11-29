#ifndef ERF_RRTMGP_AMREX_SW_KERNELS_H
#define ERF_RRTMGP_AMREX_SW_KERNELS_H

/**
 * AMReX port of the RRTMGP shortwave kernels that the LW does not share, from the
 * RRTMGP_ENABLE_KOKKOS paths under Submodules/RRTMGP/cpp: compute_tau_rayleigh and
 * combine_and_reorder_2str (mo_gas_optics_kernels.h), the 2-stream combine of the
 * cloud optics (mo_cloud_optics.h), delta-scaling and the 2-stream increments
 * (mo_optical_props_kernels.h), and sw_two_stream, sw_source_2str, adding and
 * sw_solver_2stream (mo_rte_solver_kernels.h). Also the 2-stream subcolumn sampling
 * of the clouds, and the surface albedos and broadband surface fluxes by band, from
 * ERF_RRTMGP_Interface.cpp.
 *
 * As in the other ports, the kernel bodies are copied with the arithmetic, its order
 * and the types of its literals unchanged, so that the two versions can be compared
 * bit for bit.
 */

#include "ERF_RRTMGP_AMReXArray.H"
#include "ERF_RRTMGP_AMReXCloudOptics.H"
#include "ERF_RRTMGP_AMReXLWLoops.H"
#include "ERF_Constants.H"

#include <cmath>
#include <limits>

namespace rrtmgp::amrex_port {

/**
 * Rayleigh scattering optical depths, tau_rayleigh(ngpt,nlay,ncol), from krayl
 * (ngpt,neta,ntemp,2)
 */
template <typename RealT>
void
compute_tau_rayleigh (int ncol, int nlay, int ngpt,
                      Array<int const,2> const& gpoint_flavor, Array<RealT const,4> const& krayl, int idx_h2o,
                      Array<RealT const,2> const& col_dry, Array<RealT const,3> const& col_gas,
                      Array<RealT const,5> const& fminor, Array<int const,4> const& jeta,
                      Array<bool const,2> const& tropo, Array<int const,2> const& jtemp,
                      Array<RealT,3> const& tau_rayleigh)
{
    flat_for(ngpt, ncol, nlay, [=] AMREX_GPU_DEVICE (int igpt, int icol, int ilay) noexcept
    {
        int itropo = tropo(icol,ilay) ? 0 : 1; // itropo = 0 lower atmosphere; itropo = 1 upper atmosphere
        int iflav = gpoint_flavor(itropo, igpt);
        // Inlining interpolate2D
        RealT k = fminor(0,0,iflav,icol,ilay) * krayl(igpt, jeta(0,iflav,icol,ilay)  , jtemp(icol,ilay)  ,itropo) +
                  fminor(1,0,iflav,icol,ilay) * krayl(igpt, jeta(0,iflav,icol,ilay)+1, jtemp(icol,ilay)  ,itropo) +
                  fminor(0,1,iflav,icol,ilay) * krayl(igpt, jeta(1,iflav,icol,ilay)  , jtemp(icol,ilay)+1,itropo) +
                  fminor(1,1,iflav,icol,ilay) * krayl(igpt, jeta(1,iflav,icol,ilay)+1, jtemp(icol,ilay)+1,itropo);
        tau_rayleigh(igpt,ilay,icol) =  k * (col_gas(icol,ilay,idx_h2o+1)+col_dry(icol,ilay));
    });
}

/**
 * Combine the absorption and Rayleigh optical depths (ngpt,nlay,ncol) into tau, ssa
 * and g (ncol,nlay,ngpt)
 */
template <typename RealT>
void
combine_and_reorder_2str (int ncol, int nlay, int ngpt,
                          Array<RealT const,3> const& tau_abs, Array<RealT const,3> const& tau_rayleigh,
                          Array<RealT,3> const& tau, Array<RealT,3> const& ssa, Array<RealT,3> const& g)
{
    RealT tiny = std::numeric_limits<RealT>::min();
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        RealT t = tau_abs(igpt,ilay,icol) + tau_rayleigh(igpt,ilay,icol);
        tau(icol,ilay,igpt) = t;
        g  (icol,ilay,igpt) = 0.;
        if(t > 2. * tiny) {
            ssa(icol,ilay,igpt) = tau_rayleigh(igpt,ilay,icol) / t;
        } else {
            ssa(icol,ilay,igpt) = 0.;
        }
    });
}

/**
 * SW (2-stream) cloud optical properties by band, tau, ssa and g (ncol,nlay,nbnd),
 * from liquid and ice water paths and effective radii, with the tables as in
 * cloud_optics_lw
 */
template <typename RealT>
void
cloud_optics_sw (int ncol, int nlay, int nbnd,
                 Array<RealT const, 2> const& clwp, Array<RealT const, 2> const& ciwp,
                 Array<RealT const, 2> const& reliq, Array<RealT const, 2> const& reice,
                 int liq_nsteps, RealT liq_step_size, RealT radliq_lwr,
                 Array<RealT const, 2> const& lut_extliq, Array<RealT const, 2> const& lut_ssaliq,
                 Array<RealT const, 2> const& lut_asyliq,
                 int ice_nsteps, RealT ice_step_size, RealT radice_lwr,
                 Array<RealT const, 3> const& lut_extice, Array<RealT const, 3> const& lut_ssaice,
                 Array<RealT const, 3> const& lut_asyice, int icergh,
                 Array<RealT, 3> const& optical_props_tau, Array<RealT, 3> const& optical_props_ssa,
                 Array<RealT, 3> const& optical_props_g)
{
    ScratchArray<RealT,2> liqmsk_s  (ncol, nlay);
    ScratchArray<RealT,2> icemsk_s  (ncol, nlay);
    ScratchArray<RealT,3> ltau_s    (ncol, nlay, nbnd);
    ScratchArray<RealT,3> ltaussa_s (ncol, nlay, nbnd);
    ScratchArray<RealT,3> ltaussag_s(ncol, nlay, nbnd);
    ScratchArray<RealT,3> itau_s    (ncol, nlay, nbnd);
    ScratchArray<RealT,3> itaussa_s (ncol, nlay, nbnd);
    ScratchArray<RealT,3> itaussag_s(ncol, nlay, nbnd);
    auto const& liqmsk   = liqmsk_s.array();
    auto const& icemsk   = icemsk_s.array();
    auto const& ltau     = ltau_s.array();
    auto const& ltaussa  = ltaussa_s.array();
    auto const& ltaussag = ltaussag_s.array();
    auto const& itau     = itau_s.array();
    auto const& itaussa  = itaussa_s.array();
    auto const& itaussag = itaussag_s.array();

    // Cloud masks; don't need value re values if there's no cloud
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        liqmsk(icol,ilay) = clwp(icol,ilay) > 0.;
        icemsk(icol,ilay) = ciwp(icol,ilay) > 0.;
    });

    using CArr2 = Array<RealT const, 2>;
    // Liquid
    compute_all_from_table<RealT>(ncol, nlay, nbnd, CArr2(liqmsk.p, ncol, nlay), clwp, reliq,
                                  liq_nsteps, liq_step_size, radliq_lwr,
                                  lut_extliq, lut_ssaliq, lut_asyliq, ltau, ltaussa, ltaussag);
    // Ice
    using Slice = LastIndexSlice<RealT const>;
    compute_all_from_table<RealT>(ncol, nlay, nbnd, CArr2(icemsk.p, ncol, nlay), ciwp, reice,
                                  ice_nsteps, ice_step_size, radice_lwr,
                                  Slice{lut_extice, icergh-1}, Slice{lut_ssaice, icergh-1},
                                  Slice{lut_asyice, icergh-1}, itau, itaussa, itaussag);

    // Combine liquid and ice contributions into total cloud optical properties
    flat_for(ncol, nlay, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilay, int ibnd) noexcept
    {
        RealT tau    = ltau   (icol,ilay,ibnd) + itau   (icol,ilay,ibnd);
        RealT taussa = ltaussa(icol,ilay,ibnd) + itaussa(icol,ilay,ibnd);
        constexpr RealT eps = std::numeric_limits<RealT>::epsilon();
        optical_props_g  (icol,ilay,ibnd) = (ltaussag(icol,ilay,ibnd) + itaussag(icol,ilay,ibnd)) / std::fmax(eps, taussa);
        optical_props_ssa(icol,ilay,ibnd) = taussa / std::fmax(eps, tau);
        optical_props_tau(icol,ilay,ibnd) = tau;
    });
}

/**
 * The SW overload of get_subsampled_clouds in ERF_RRTMGP_Interface.cpp: the cloud
 * optical properties by band (ncol,nlay,nbnd) mapped to g-points (ncol,nlay,ngpt)
 * with the subcolumn cloud mask (MCICA)
 */
template <typename RealT>
void
subsampled_clouds_sw (int ncol, int nlay, int nbnd, int ngpt,
                      Array<RealT const,3> const& cloud_tau, Array<RealT const,3> const& cloud_ssa,
                      Array<RealT const,3> const& cloud_g,
                      Array<int const,1> const& gpoint_bands, Array<RealT const,2> const& cld,
                      Array<RealT const,2> const& p_lay, bool do_subcol_sampling,
                      Array<RealT,3> const& subsampled_tau, Array<RealT,3> const& subsampled_ssa,
                      Array<RealT,3> const& subsampled_g)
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
        seeds(icol) = amrex::Real(1.0e9) * (p_lay(icol,nlay-1) - int(p_lay(icol,nlay-1)));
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
            subsampled_ssa(icol,ilay,igpt) = cloud_ssa(icol,ilay,ibnd);
            subsampled_g  (icol,ilay,igpt) = cloud_g  (icol,ilay,ibnd);
        } else {
            subsampled_tau(icol,ilay,igpt) = 0;
            subsampled_ssa(icol,ilay,igpt) = 0;
            subsampled_g  (icol,ilay,igpt) = 0;
        }
    });
}

/** Delta-scale 2-stream optical properties, with f = g*g */
template <typename RealT>
void
delta_scale_2str (int ncol, int nlay, int ngpt,
                  Array<RealT,3> const& tau, Array<RealT,3> const& ssa, Array<RealT,3> const& g)
{
    constexpr RealT eps = 3*std::numeric_limits<RealT>::min();
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        if (tau(icol,ilay,igpt) > eps) {
            RealT f  = g  (icol,ilay,igpt) * g  (icol,ilay,igpt);
            RealT wf = ssa(icol,ilay,igpt) * f;
            tau(icol,ilay,igpt) = (1. - wf) * tau(icol,ilay,igpt);
            ssa(icol,ilay,igpt) = (ssa(icol,ilay,igpt) - wf) / (1.0 - wf);
            g  (icol,ilay,igpt) = (g  (icol,ilay,igpt) -  f) / (1.0 -  f);
        }
    });
}

/** Increment the 2-stream properties 1 by the 2-stream properties 2, both by g-point */
template <typename RealT>
void
increment_2stream_by_2stream (int ncol, int nlay, int ngpt,
                              Array<RealT,3> const& tau1, Array<RealT,3> const& ssa1, Array<RealT,3> const& g1,
                              Array<RealT const,3> const& tau2, Array<RealT const,3> const& ssa2,
                              Array<RealT const,3> const& g2)
{
    constexpr RealT eps = 3*std::numeric_limits<RealT>::min();
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        // t=tau1 + tau2
        RealT tau12 = tau1(icol,ilay,igpt) + tau2(icol,ilay,igpt);
        // w=(tau1*ssa1 + tau2*ssa2) / t
        RealT tauscat12 = tau1(icol,ilay,igpt) * ssa1(icol,ilay,igpt) +
                          tau2(icol,ilay,igpt) * ssa2(icol,ilay,igpt);
        g1(icol,ilay,igpt) = (tau1(icol,ilay,igpt) * ssa1(icol,ilay,igpt) * g1(icol,ilay,igpt) +
                              tau2(icol,ilay,igpt) * ssa2(icol,ilay,igpt) * g2(icol,ilay,igpt))
                               / std::fmax(eps,tauscat12);
        ssa1(icol,ilay,igpt) = tauscat12 / std::fmax(eps,tau12);
        tau1(icol,ilay,igpt) = tau12;
    });
}

/**
 * Increment the 2-stream properties 1 by g-point by the 2-stream properties 2 by band,
 * with the g-point limits of the bands gpt_lims(2,nbnd)
 */
template <typename RealT>
void
inc_2stream_by_2stream_bybnd (int ncol, int nlay, int ngpt,
                              Array<RealT,3> const& tau1, Array<RealT,3> const& ssa1, Array<RealT,3> const& g1,
                              Array<RealT const,3> const& tau2, Array<RealT const,3> const& ssa2,
                              Array<RealT const,3> const& g2, int nbnd, Array<int const,2> const& gpt_lims)
{
    constexpr RealT eps = 3*std::numeric_limits<RealT>::min();
    flat_for(ncol, nlay, ngpt, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt, int ibnd) noexcept
    {
        if (igpt >= gpt_lims(0,ibnd) && igpt <= gpt_lims(1,ibnd) ) {
            // t=tau1 + tau2
            RealT tau12 = tau1(icol,ilay,igpt) + tau2(icol,ilay,ibnd);
            // w=(tau1*ssa1 + tau2*ssa2) / t
            RealT tauscat12 = tau1(icol,ilay,igpt) * ssa1(icol,ilay,igpt) +
                              tau2(icol,ilay,ibnd) * ssa2(icol,ilay,ibnd);
            g1(icol,ilay,igpt) = (tau1(icol,ilay,igpt) * ssa1(icol,ilay,igpt) * g1(icol,ilay,igpt) +
                                  tau2(icol,ilay,ibnd) * ssa2(icol,ilay,ibnd) * g2(icol,ilay,ibnd)) / std::fmax(eps,tauscat12);
            ssa1(icol,ilay,igpt) = tauscat12 / std::fmax(eps,tau12);
            tau1(icol,ilay,igpt) = tau12;
        }
    });
}

/** Upper boundary condition: incident flux times a factor by column */
template <typename RealT>
void
apply_BC (int ncol, int nlay, int ngpt, bool top_at_1, Array<RealT const,2> const& inc_flux,
          Array<RealT const,1> const& factor, Array<RealT,3> const& flux_dn)
{
    const int top_level = top_at_1 ? 0 : nlay;
    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        flux_dn(icol, top_level, igpt) = inc_flux(icol,igpt) * factor(icol);
    });
}

/**
 * Two-stream solutions to direct and diffuse reflectance and transmittance for a
 * layer with optical depth tau, single scattering albedo w0, and asymmetery
 * parameter g (Meador and Weaver, 1980, doi:10.1175/1520-0469(1980)037<0630:TSATRT>2.0.CO;2)
 */
template <typename RealT>
void
sw_two_stream (int ncol, int nlay, int ngpt, Array<RealT const,1> const& mu0,
               Array<RealT const,3> const& tau, Array<RealT const,3> const& w0, Array<RealT const,3> const& g,
               Array<RealT,3> const& Rdif, Array<RealT,3> const& Tdif, Array<RealT,3> const& Rdir,
               Array<RealT,3> const& Tdir, Array<RealT,3> const& Tnoscat)
{
    ScratchArray<RealT,1> mu0_inv_s(ncol);
    auto const& mu0_inv = mu0_inv_s.array();

    RealT eps = std::numeric_limits<RealT>::epsilon();

    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
    {
        mu0_inv(icol) = 1./mu0(icol);
    });

    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        // Zdunkowski Practical Improved Flux Method "PIFM"
        //  (Zdunkowski et al., 1980;  Contributions to Atmospheric Physics 53, 147-66)
        RealT gamma1= (8. - w0(icol,ilay,igpt) * (5. + 3. * g(icol,ilay,igpt))) * .25;
        RealT gamma2=  3. *(w0(icol,ilay,igpt) * (1. -      g(icol,ilay,igpt))) * .25;
        RealT gamma3= (2. - 3. * mu0(icol)  *               g(icol,ilay,igpt) ) * .25;
        RealT gamma4=  1. - gamma3;

        RealT alpha1 = gamma1 * gamma4 + gamma2 * gamma3;           // Eq. 16
        RealT alpha2 = gamma1 * gamma3 + gamma2 * gamma4;           // Eq. 17
        // Eq 18;  k = SQRT(gamma1**2 - gamma2**2), limited below to avoid div by 0.
        //   k = 0 for isotropic, conservative scattering; this lower limit on k
        //   gives relative error with respect to conservative solution
        //   of < 0.1% in Rdif down to tau = 10^-9
        RealT k = std::sqrt(std::fmax((gamma1 - gamma2) *
                                      (gamma1 + gamma2),
                                      1.e-12));
        RealT exp_minusktau = std::exp(-tau(icol,ilay,igpt)*k);

        // Diffuse reflection and transmission
        RealT exp_minus2ktau = exp_minusktau * exp_minusktau;

        // Refactored to avoid rounding errors when k, gamma1 are of very different magnitudes
        RealT RT_term = 1. / (k      * (1. + exp_minus2ktau)  +
                              gamma1 * (1. - exp_minus2ktau) );

        // Equation 25
        Rdif(icol,ilay,igpt) = RT_term * gamma2 * (1. - exp_minus2ktau);

        // Equation 26
        Tdif(icol,ilay,igpt) = RT_term * 2. * k * exp_minusktau;

        // Transmittance of direct, unscattered beam. Also used below
        Tnoscat(icol,ilay,igpt) = std::exp(-tau(icol,ilay,igpt)*mu0_inv(icol));

        // Direct reflect and transmission
        RealT k_mu     = k * mu0(icol);
        RealT k_gamma3 = k * gamma3;
        RealT k_gamma4 = k * gamma4;

        // Equation 14, multiplying top and bottom by exp(-k*tau)
        //   and rearranging to avoid div by 0.
        RT_term =  w0(icol,ilay,igpt) * RT_term/((std::fabs(1. - k_mu*k_mu) >= eps) ? 1. - k_mu*k_mu : eps);

        Rdir(icol,ilay,igpt) = RT_term  *
           ((1. - k_mu) * (alpha2 + k_gamma3)                  -
            (1. + k_mu) * (alpha2 - k_gamma3) * exp_minus2ktau -
            2.0 * (k_gamma3 - alpha2 * k_mu)  * exp_minusktau  * Tnoscat(icol,ilay,igpt));

        // Equation 15, multiplying top and bottom by exp(-k*tau),
        //   multiplying through by exp(-tau/mu0) to
        //   prefer underflow to overflow
        // Omitting direct transmittance
        Tdir(icol,ilay,igpt) =
                 -RT_term * ((1. + k_mu) * (alpha1 + k_gamma4) * Tnoscat(icol,ilay,igpt) -
                             (1. - k_mu) * (alpha1 - k_gamma4) * exp_minus2ktau * Tnoscat(icol,ilay,igpt) -
                              2.0 * (k_gamma4 + alpha1 * k_mu)  * exp_minusktau );
    });
}

/** Direct beam source for diffuse radiation in layers and at surface; report direct beam as a byproduct */
template <typename RealT>
void
sw_source_2str (int ncol, int nlay, int ngpt, bool top_at_1, Array<RealT const,3> const& Rdir,
                Array<RealT const,3> const& Tdir, Array<RealT const,3> const& Tnoscat,
                Array<RealT const,2> const& sfc_albedo, Array<RealT,3> const& source_up,
                Array<RealT,3> const& source_dn, Array<RealT,2> const& source_sfc,
                Array<RealT,3> const& flux_dn_dir)
{
    if (top_at_1) {
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            for (int ilev=0; ilev<nlay; ilev++) {
                source_up(icol,ilev,igpt)     =    Rdir(icol,ilev,igpt) * flux_dn_dir(icol,ilev,igpt);
                source_dn(icol,ilev,igpt)     =    Tdir(icol,ilev,igpt) * flux_dn_dir(icol,ilev,igpt);
                flux_dn_dir(icol,ilev+1,igpt) = Tnoscat(icol,ilev,igpt) * flux_dn_dir(icol,ilev,igpt);
                if (ilev == nlay-1) {
                    source_sfc(icol,igpt) = flux_dn_dir(icol,nlay,igpt)*sfc_albedo(icol,igpt);
                }
            }
        });
    } else {
        // layer index = level index
        // previous level is up (+1)
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            for (int ilev=nlay-1; ilev>=0; ilev--) {
                source_up(icol,ilev,igpt)   =    Rdir(icol,ilev,igpt) * flux_dn_dir(icol,ilev+1,igpt);
                source_dn(icol,ilev,igpt)   =    Tdir(icol,ilev,igpt) * flux_dn_dir(icol,ilev+1,igpt);
                flux_dn_dir(icol,ilev,igpt) = Tnoscat(icol,ilev,igpt) * flux_dn_dir(icol,ilev+1,igpt);
                if (ilev ==    0) {
                    source_sfc(icol,igpt) = flux_dn_dir(icol,    0,igpt)*sfc_albedo(icol,igpt);
                }
            }
        });
    }
}

/**
 * Transport of diffuse radiation through a vertically layered atmosphere.
 * Equations are after Shonk and Hogan 2008, doi:10.1175/2007JCLI1940.1 (SH08)
 */
template <typename RealT>
void
adding (int ncol, int nlay, int ngpt, bool top_at_1, Array<RealT const,2> const& albedo_sfc,
        Array<RealT const,3> const& rdif, Array<RealT const,3> const& tdif,
        Array<RealT const,3> const& src_dn, Array<RealT const,3> const& src_up,
        Array<RealT const,2> const& src_sfc, Array<RealT,3> const& flux_up, Array<RealT,3> const& flux_dn)
{
    ScratchArray<RealT,3> albedo_s(ncol, ngpt, nlay+1);
    ScratchArray<RealT,3> src_s   (ncol, ngpt, nlay+1);
    ScratchArray<RealT,3> denom_s (ncol, ngpt, nlay);
    auto const& albedo = albedo_s.array();
    auto const& src    = src_s.array();
    auto const& denom  = denom_s.array();

    if (top_at_1) {
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            int ilev = nlay;
            // Albedo of lowest level is the surface albedo...
            albedo(icol,igpt,ilev)  = albedo_sfc(icol,igpt);
            // ... and source of diffuse radiation is surface emission
            src(icol,igpt,ilev) = src_sfc(icol,igpt);

            // From bottom to top of atmosphere --
            //   compute albedo and source of upward radiation
            for (ilev=nlay-1; ilev>=0; ilev--) {
                denom(icol,igpt,ilev) = 1./(1. - rdif(icol,ilev,igpt)*albedo(icol,igpt,ilev+1));    // Eq 10
                albedo(icol,igpt,ilev) = rdif(icol,ilev,igpt) +
                    tdif(icol,ilev,igpt)*tdif(icol,ilev,igpt) * albedo(icol,igpt,ilev+1) * denom(icol,igpt,ilev); // Equation 9
                // Equation 11 -- source is emitted upward radiation at top of layer plus
                //   radiation emitted at bottom of layer,
                //   transmitted through the layer and reflected from layers below (tdiff*src*albedo)
                src(icol,igpt,ilev) =  src_up(icol, ilev, igpt) +
                    tdif(icol,ilev,igpt) * denom(icol,igpt,ilev) *
                    (src(icol,igpt,ilev+1) + albedo(icol,igpt,ilev+1)*src_dn(icol,ilev,igpt));
            }

            // Eq 12, at the top of the domain upwelling diffuse is due to ...
            ilev = 0;
            flux_up(icol,ilev,igpt) = flux_dn(icol,ilev,igpt) * albedo(icol,igpt,ilev) +  // ... reflection of incident diffuse and
                src(icol,igpt,ilev);                                  // emission from below

            // From the top of the atmosphere downward -- compute fluxes
            for (ilev = 1; ilev <= nlay; ilev++) {
                flux_dn(icol,ilev,igpt) = (tdif(icol,ilev-1,igpt)*flux_dn(icol,ilev-1,igpt) +   // Equation 13
                                           rdif(icol,ilev-1,igpt)*src(icol,igpt,ilev) +
                                           src_dn(icol,ilev-1,igpt)) * denom(icol,igpt,ilev-1);
                flux_up(icol,ilev,igpt) = flux_dn(icol,ilev,igpt) * albedo(icol,igpt,ilev) +  // Equation 12
                                          src(icol,igpt,ilev);
            }
        });
    } else {
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            int ilev = 0;
            // Albedo of lowest level is the surface albedo...
            albedo(icol,igpt,ilev)  = albedo_sfc(icol,igpt);
            // ... and source of diffuse radiation is surface emission
            src(icol,igpt,ilev) = src_sfc(icol,igpt);

            // From bottom to top of atmosphere --
            //   compute albedo and source of upward radiation
            for (ilev = 0; ilev < nlay; ilev++) {
                denom (icol,igpt,ilev) = 1./(1. - rdif(icol,ilev,igpt)*albedo(icol,igpt,ilev));                // Eq 10
                albedo(icol,igpt,ilev+1) = rdif(icol,ilev,igpt) +
                    tdif(icol,ilev,igpt)*tdif(icol,ilev,igpt) * albedo(icol,igpt,ilev) * denom(icol,igpt,ilev); // Equation 9
                // Equation 11 -- source is emitted upward radiation at top of layer plus
                //   radiation emitted at bottom of layer,
                //   transmitted through the layer and reflected from layers below (tdiff*src*albedo)
                src(icol,igpt,ilev+1) =  src_up(icol, ilev, igpt) +
                    tdif(icol,ilev,igpt) * denom(icol,igpt,ilev) *
                    (src(icol,igpt,ilev) + albedo(icol,igpt,ilev)*src_dn(icol,ilev,igpt));
            }

            // Eq 12, at the top of the domain upwelling diffuse is due to ...
            ilev = nlay;
            flux_up(icol,ilev,igpt) = flux_dn(icol,ilev,igpt) * albedo(icol,igpt,ilev) +  // ... reflection of incident diffuse and
                src(icol,igpt,ilev);                          // scattering by the direct beam below

            // From the top of the atmosphere downward -- compute fluxes
            for (ilev=nlay-1; ilev >= 0; ilev--) {
                flux_dn(icol,ilev,igpt) = (tdif(icol,ilev,igpt)*flux_dn(icol,ilev+1,igpt) +   // Equation 13
                                           rdif(icol,ilev,igpt)*src(icol,igpt,ilev) +
                                           src_dn(icol, ilev, igpt)) * denom(icol,igpt,ilev);
                flux_up(icol,ilev,igpt) = flux_dn(icol,ilev,igpt) * albedo(icol,igpt,ilev) +  // Equation 12
                                          src(icol,igpt,ilev);
            }
        });
    }
}

/** Two-stream SW solve with scattering; flux_dn is the total (diffuse plus direct) */
template <typename RealT>
void
sw_solver_2stream (int ncol, int nlay, int ngpt, bool top_at_1, Array<RealT const,3> const& tau,
                   Array<RealT const,3> const& ssa, Array<RealT const,3> const& g, Array<RealT const,1> const& mu0,
                   Array<RealT const,2> const& sfc_alb_dir, Array<RealT const,2> const& sfc_alb_dif,
                   Array<RealT,3> const& flux_up, Array<RealT,3> const& flux_dn, Array<RealT,3> const& flux_dir)
{
    ScratchArray<RealT,3> Rdif_s      (ncol, nlay, ngpt);
    ScratchArray<RealT,3> Tdif_s      (ncol, nlay, ngpt);
    ScratchArray<RealT,3> Rdir_s      (ncol, nlay, ngpt);
    ScratchArray<RealT,3> Tdir_s      (ncol, nlay, ngpt);
    ScratchArray<RealT,3> Tnoscat_s   (ncol, nlay, ngpt);
    ScratchArray<RealT,3> source_up_s (ncol, nlay, ngpt);
    ScratchArray<RealT,3> source_dn_s (ncol, nlay, ngpt);
    ScratchArray<RealT,2> source_srf_s(ncol, ngpt);
    using C3 = Array<RealT const,3>;

    // Cell properties: transmittance and reflectance for direct and diffuse radiation
    sw_two_stream<RealT>(ncol, nlay, ngpt, mu0, tau, ssa, g,
                         Rdif_s.array(), Tdif_s.array(), Rdir_s.array(), Tdir_s.array(), Tnoscat_s.array());

    sw_source_2str<RealT>(ncol, nlay, ngpt, top_at_1,
                          C3(Rdir_s.array()), C3(Tdir_s.array()), C3(Tnoscat_s.array()), sfc_alb_dir,
                          source_up_s.array(), source_dn_s.array(), source_srf_s.array(), flux_dir);

    adding<RealT>(ncol, nlay, ngpt, top_at_1, sfc_alb_dif, C3(Rdif_s.array()), C3(Tdif_s.array()),
                  C3(source_dn_s.array()), C3(source_up_s.array()),
                  Array<RealT const,2>(source_srf_s.array()), flux_up, flux_dn);

    // adding computes only diffuse flux; flux_dn is total
    flat_for(ncol, nlay+1, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        flux_dn(icol,ilay,igpt) = flux_dn(icol,ilay,igpt) + flux_dir(icol,ilay,igpt);
    });
}

/**
 * Surface albedos by band (ncol,nbnd) from the visible and near-infrared broadband
 * albedos, as compute_band_by_band_surface_albedos in ERF_RRTMGP_Interface.cpp
 */
template <typename RealT>
void
band_by_band_surface_albedos (int ncol, int nswbands, Array<RealT const,2> const& wavenumber_limits,
                              Array<RealT const,1> const& sfc_alb_dir_vis, Array<RealT const,1> const& sfc_alb_dir_nir,
                              Array<RealT const,1> const& sfc_alb_dif_vis, Array<RealT const,1> const& sfc_alb_dif_nir,
                              Array<RealT,2> const& sfc_alb_dir, Array<RealT,2> const& sfc_alb_dif)
{
    flat_for(ncol, nswbands, [=] AMREX_GPU_DEVICE (int icol, int ibnd) noexcept
    {
        // Threshold between visible and infrared is 0.7 micron, or 14286 cm^-1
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

/**
 * Visible and near-infrared broadband surface fluxes, direct and diffuse, from the
 * fluxes by band at level kbot, as compute_broadband_surface_fluxes in
 * ERF_RRTMGP_Interface.cpp
 */
template <typename RealT>
void
broadband_surface_fluxes (int ncol, int kbot, int nswbands, Array<RealT const,2> const& wavenumber_limits,
                          Array<RealT const,3> const& sw_bnd_flux_dir, Array<RealT const,3> const& sw_bnd_flux_dif,
                          Array<RealT,1> const& sfc_flux_dir_vis, Array<RealT,1> const& sfc_flux_dir_nir,
                          Array<RealT,1> const& sfc_flux_dif_vis, Array<RealT,1> const& sfc_flux_dif_nir)
{
    // Initialize sums over bands
    set_value(sfc_flux_dir_nir, RealT(0));
    set_value(sfc_flux_dir_vis, RealT(0));
    set_value(sfc_flux_dif_nir, RealT(0));
    set_value(sfc_flux_dif_vis, RealT(0));

    // Threshold between visible and infrared is 0.7 micron, or 14286 cm^-1
    const RealT visible_wavenumber_threshold = amrex::Real(14286.0);
    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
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
                // Band straddles the visible to near-infrared transition, so put half
                // the flux in visible and half in near-infrared fluxes
                sfc_flux_dir_vis(icol) += myhalf * sw_bnd_flux_dir(icol,kbot,ibnd);
                sfc_flux_dif_vis(icol) += myhalf * sw_bnd_flux_dif(icol,kbot,ibnd);
                sfc_flux_dir_nir(icol) += myhalf * sw_bnd_flux_dir(icol,kbot,ibnd);
                sfc_flux_dif_nir(icol) += myhalf * sw_bnd_flux_dif(icol,kbot,ibnd);
            }
        }
    });
}

} // namespace rrtmgp::amrex_port
#endif
