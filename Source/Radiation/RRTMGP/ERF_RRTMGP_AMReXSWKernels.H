#ifndef ERF_RRTMGP_AMREX_SW_KERNELS_H
#define ERF_RRTMGP_AMREX_SW_KERNELS_H

/**
 * AMReX port of the RRTMGP shortwave kernels that the LW does not share, from the
 * RRTMGP_ENABLE_KOKKOS paths under Submodules/RRTMGP/cpp: the 2-stream combine of
 * the cloud optics (mo_cloud_optics.h), delta-scaling and the 2-stream increments
 * (mo_optical_props_kernels.h), and sw_solver_2stream with sw_two_stream,
 * sw_source_2str and adding (mo_rte_solver_kernels.h), fused into one kernel that
 * also makes the increments. The SW gas optics are in ERF_RRTMGP_AMReXGasOptics.H. Also the 2-stream subcolumn sampling of the clouds,
 * and the surface albedos and broadband surface fluxes by band, from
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
 * with the subcolumn cloud mask (MCICA), and then delta-scaled, which the Kokkos
 * rrtmgp_sw does before it adds them to the gas optics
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

    // Assign optical properties to subcolumns (note this implements MCICA), and
    // delta-scale them as delta_scale_2str does
    constexpr RealT eps = 3*std::numeric_limits<RealT>::min();
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        auto ibnd = gpoint_bands(igpt);
        RealT tau = 0;
        RealT ssa = 0;
        RealT g   = 0;
        if (cldmask(icol,ilay,igpt) == 1) {
            tau = cloud_tau(icol,ilay,ibnd);
            ssa = cloud_ssa(icol,ilay,ibnd);
            g   = cloud_g  (icol,ilay,ibnd);
        }
        if (tau > eps) {
            RealT f  = g   * g;
            RealT wf = ssa * f;
            tau = (1. - wf) * tau;
            ssa = (ssa - wf) / (1.0 - wf);
            g   = (g   -  f) / (1.0 -  f);
        }
        subsampled_tau(icol,ilay,igpt) = tau;
        subsampled_ssa(icol,ilay,igpt) = ssa;
        subsampled_g  (icol,ilay,igpt) = g;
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

/**
 * Increment the 2-stream properties 1 by the 2-stream properties 2, as
 * RRTMGP's increment_2stream_by_2stream and inc_2stream_by_2stream_bybnd
 * (mo_optical_props_kernels.h) do for each element
 */
template <typename RealT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
increment_2stream (RealT& tau1, RealT& ssa1, RealT& g1, RealT tau2, RealT ssa2, RealT g2) noexcept
{
    constexpr RealT eps = 3*std::numeric_limits<RealT>::min();
    // t=tau1 + tau2
    RealT tau12 = tau1 + tau2;
    // w=(tau1*ssa1 + tau2*ssa2) / t
    RealT tauscat12 = tau1 * ssa1 + tau2 * ssa2;
    g1   = (tau1 * ssa1 * g1 + tau2 * ssa2 * g2) / std::fmax(eps,tauscat12);
    ssa1 = tauscat12 / std::fmax(eps,tau12);
    tau1 = tau12;
}

/**
 * Direct-beam reflectance Rdir and transmittance Tdir of a layer (Meador and Weaver,
 * 1980, Eqs. 14 and 15, before the energy clamp), for the cosine mu0 of the solar
 * zenith angle; Tnoscat_mu0 = exp(-tau/mu0) is the unscattered transmittance for that
 * mu0. RT_diffuse is the reciprocal of the denominator of Eqs. 25 and 26, which does
 * not depend on mu0. The denominator 1 - (k mu0)^2 must not be near zero: see
 * sw_two_stream.
 */
template <typename RealT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
sw_two_stream_direct (RealT mu0, RealT Tnoscat_mu0, RealT w0, RealT g, RealT gamma1, RealT gamma2,
                      RealT k, RealT exp_minusktau, RealT exp_minus2ktau, RealT RT_diffuse,
                      RealT& Rdir, RealT& Tdir) noexcept
{
    RealT gamma3= (2. - 3. * mu0  *     g ) * .25;
    RealT gamma4=  1. - gamma3;

    RealT alpha1 = gamma1 * gamma4 + gamma2 * gamma3;           // Eq. 16
    RealT alpha2 = gamma1 * gamma3 + gamma2 * gamma4;           // Eq. 17

    RealT k_mu     = k * mu0;
    RealT k_gamma3 = k * gamma3;
    RealT k_gamma4 = k * gamma4;

    // Equation 14, multiplying top and bottom by exp(-k*tau)
    //   and rearranging to avoid div by 0.
    RealT RT_term = w0 * RT_diffuse / (1. - k_mu*k_mu);

    Rdir = RT_term  *
       ((1. - k_mu) * (alpha2 + k_gamma3)                  -
        (1. + k_mu) * (alpha2 - k_gamma3) * exp_minus2ktau -
        2.0 * (k_gamma3 - alpha2 * k_mu)  * exp_minusktau  * Tnoscat_mu0);

    // Equation 15, multiplying top and bottom by exp(-k*tau),
    //   multiplying through by exp(-tau/mu0) to
    //   prefer underflow to overflow
    // Omitting direct transmittance
    Tdir = -RT_term * ((1. + k_mu) * (alpha1 + k_gamma4) * Tnoscat_mu0 -
                       (1. - k_mu) * (alpha1 - k_gamma4) * exp_minus2ktau * Tnoscat_mu0 -
                        2.0 * (k_gamma4 + alpha1 * k_mu)  * exp_minusktau );
}

/**
 * Two-stream solutions to direct and diffuse reflectance and transmittance for a
 * layer with optical depth tau, single scattering albedo w0, and asymmetery
 * parameter g (Meador and Weaver, 1980, doi:10.1175/1520-0469(1980)037<0630:TSATRT>2.0.CO;2),
 * as sw_two_stream computes them for each layer and g-point
 */
template <typename RealT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
sw_two_stream (RealT mu0, RealT mu0_inv, RealT tau, RealT w0, RealT g,
               RealT& Rdif, RealT& Tdif, RealT& Rdir, RealT& Tdir, RealT& Tnoscat) noexcept
{
    // Zdunkowski Practical Improved Flux Method "PIFM"
    //  (Zdunkowski et al., 1980;  Contributions to Atmospheric Physics 53, 147-66)
    RealT gamma1= (8. - w0 * (5. + 3. * g)) * .25;
    RealT gamma2=  3. *(w0 * (1. -      g)) * .25;

    // Eq 18;  k = SQRT(gamma1**2 - gamma2**2), limited below to avoid div by 0.
    //   k = 0 for isotropic, conservative scattering; in double precision the lower
    //   limit k^2 >= 1e-12 gives relative error with respect to conservative solution
    //   of < 0.1% in Rdif down to tau = 10^-9.
    //   In single precision the limit is k >= 1e-3 / (1 + gamma1*tau): the brackets of
    //   Eqs. 14 and 15 cancel while RT_term ~ 1 / (2k (1 + gamma1*tau)), so with k = 1e-6
    //   the float rounding of the brackets became errors of a few percent per layer and
    //   negative fluxes. Letting the limit fall with tau keeps thick, nearly conservative
    //   layers accurate; the float error is then below 1e-4 for tau up to 1e4
    //   (erf-model/ERF#5491)
    RealT k;
    if constexpr (sizeof(RealT) == sizeof(float)) {
        k = std::fmax(std::sqrt(std::fmax((gamma1 - gamma2) * (gamma1 + gamma2), RealT(0.))),
                      RealT(1.e-3) / (RealT(1.) + gamma1 * tau));
    } else {
        k = std::sqrt(std::fmax((gamma1 - gamma2) *
                                (gamma1 + gamma2),
                                RealT(1.e-12)));
    }
    RealT exp_minusktau = std::exp(-tau*k);

    // Diffuse reflection and transmission
    RealT exp_minus2ktau = exp_minusktau * exp_minusktau;

    // Refactored to avoid rounding errors when k, gamma1 are of very different magnitudes
    RealT RT_term = 1. / (k      * (1. + exp_minus2ktau)  +
                          gamma1 * (1. - exp_minus2ktau) );

    // Equation 25
    Rdif = RT_term * gamma2 * (1. - exp_minus2ktau);

    // Equation 26
    Tdif = RT_term * 2. * k * exp_minusktau;

    // Transmittance of direct, unscattered beam. Also used below
    Tnoscat = std::exp(-tau*mu0_inv);

    // Direct reflect and transmission.
    //   Eqs. 14 and 15 have a removable singularity at k mu0 = 1: there both the
    //   denominator 1 - (k mu0)^2 and the brackets vanish, so near it the rounding of
    //   the brackets is amplified by 1 / |1 - k mu0| (errors of 1e-2 within 1e-4 of it in
    //   single precision). Within |1 - k mu0| < t the terms are instead interpolated
    //   linearly in k mu0 between their values at k mu0 = 1 - t and 1 + t, with mu0 moved
    //   to (1 -/+ t) / k there. The interpolation error grows as t^2 and the rounding error
    //   as eps / t, so t = 2 eps^(1/3) balances them: 1e-2 in single precision (error
    //   below 1e-5) and 1.2e-5 in double (error about 1e-10) (erf-model/ERF#5601)
    constexpr RealT t_kmu = (sizeof(RealT) == sizeof(float)) ? RealT(9.84e-3) : RealT(1.21e-5);
    const RealT k_mu = k * mu0;
    if (std::fabs(RealT(1.) - k_mu) >= t_kmu) {
        sw_two_stream_direct(mu0, Tnoscat, w0, g, gamma1, gamma2, k,
                             exp_minusktau, exp_minus2ktau, RT_term, Rdir, Tdir);
    } else {
        const RealT mu_lo = (RealT(1.) - t_kmu) / k;
        const RealT mu_hi = (RealT(1.) + t_kmu) / k;
        RealT Rdir_lo, Tdir_lo, Rdir_hi, Tdir_hi;
        sw_two_stream_direct(mu_lo, RealT(std::exp(-tau / mu_lo)), w0, g, gamma1, gamma2, k,
                             exp_minusktau, exp_minus2ktau, RT_term, Rdir_lo, Tdir_lo);
        sw_two_stream_direct(mu_hi, RealT(std::exp(-tau / mu_hi)), w0, g, gamma1, gamma2, k,
                             exp_minusktau, exp_minus2ktau, RT_term, Rdir_hi, Tdir_hi);
        const RealT a = (k_mu - (RealT(1.) - t_kmu)) / (RealT(2.) * t_kmu);
        Rdir = Rdir_lo + a * (Rdir_hi - Rdir_lo);
        Tdir = Tdir_lo + a * (Tdir_hi - Tdir_lo);
    }

    // Energy conservation: the direct beam reflected and transmitted after scattering
    //   cannot be negative or exceed what the layer did not transmit unscattered
    //   (as in rte-rrtmgp; Hogan and Ukkonen).
    //   Comparisons rather than fmax/fmin: a comparison with NaN is false, so a NaN passes
    //   through instead of being replaced by a bound and hidden
    const RealT Rdir_max = RealT(1.) - Tnoscat;
    Rdir = (Rdir < RealT(0.)) ? RealT(0.) : ((Rdir > Rdir_max) ? Rdir_max : Rdir);
    const RealT Tdir_max = Rdir_max - Rdir;
    Tdir = (Tdir < RealT(0.)) ? RealT(0.) : ((Tdir > Tdir_max) ? Tdir_max : Tdir);
}

/**
 * Two-stream SW solve with scattering, which is RRTMGP's sw_solver_2stream
 * (sw_two_stream, sw_source_2str, adding and the sum of the direct and diffuse
 * fluxes) and its boundary conditions, in one kernel by column and g-point.
 *
 * The optical properties of each layer are those of the gas, tau, ssa and g
 * (ncol,nlay,ngpt), incremented by the aerosols by band (ncol,nlay,nbnd) when
 * aer_tau.p is not null, and then by the clouds by g-point (ncol,nlay,ngpt) when
 * cld_tau.p is not null. These are the increments the Kokkos version makes to its
 * optical properties before it solves, so the solves are the same bit for bit.
 *
 * The incident flux is inc_flux (ncol,ngpt) times mu0, and the surface albedos are
 * by band, transposed (nbnd,ncol). flux_dn is the total (diffuse plus direct).
 */
template <typename RealT>
void
sw_solver_2stream (int ncol, int nlay, int ngpt, bool top_at_1,
                   Array<RealT const,3> const& tau, Array<RealT const,3> const& ssa,
                   Array<RealT const,3> const& g,
                   Array<RealT const,3> const& aer_tau, Array<RealT const,3> const& aer_ssa,
                   Array<RealT const,3> const& aer_g,
                   Array<RealT const,3> const& cld_tau, Array<RealT const,3> const& cld_ssa,
                   Array<RealT const,3> const& cld_g,
                   Array<int const,1> const& gpoint_bands, Array<RealT const,1> const& mu0,
                   Array<RealT const,2> const& inc_flux,
                   Array<RealT const,2> const& sfc_alb_dir, Array<RealT const,2> const& sfc_alb_dif,
                   Array<RealT,3> const& flux_up, Array<RealT,3> const& flux_dn, Array<RealT,3> const& flux_dir)
{
    // What the upward sweep of adding keeps for the downward one
    ScratchArray<RealT,3> rdif_s  (ncol, nlay, ngpt);
    ScratchArray<RealT,3> tdif_s  (ncol, nlay, ngpt);
    ScratchArray<RealT,3> src_up_s(ncol, nlay, ngpt);
    ScratchArray<RealT,3> src_dn_s(ncol, nlay, ngpt);
    ScratchArray<RealT,3> denom_s (ncol, nlay, ngpt);
    ScratchArray<RealT,3> albedo_s(ncol, nlay+1, ngpt);
    ScratchArray<RealT,3> src_s   (ncol, nlay+1, ngpt);
    auto const& rdif   = rdif_s.array();
    auto const& tdif   = tdif_s.array();
    auto const& src_up = src_up_s.array();
    auto const& src_dn = src_dn_s.array();
    auto const& denom  = denom_s.array();
    auto const& albedo = albedo_s.array();
    auto const& src    = src_s.array();

    const bool add_aer = (aer_tau.p != nullptr);
    const bool add_cld = (cld_tau.p != nullptr);

    // The levels at the top of the domain and at the surface, and, for the layer
    // ilay, the levels above and below it
    const int top_level = top_at_1 ? 0 : nlay;
    const int sfc_level = top_at_1 ? nlay : 0;
    const int above = top_at_1 ? 0 : 1;
    const int below = top_at_1 ? 1 : 0;

    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        const int ibnd = gpoint_bands(igpt);
        const RealT mu0_inv = 1./mu0(icol);

        // Upper boundary conditions: the incident direct flux and no diffuse flux
        flux_dir(icol,top_level,igpt) = inc_flux(icol,igpt) * mu0(icol);
        const RealT flux_dn_top = 0;

        // From the top of the atmosphere down: the optical properties and the
        // two-stream solution of each layer, and the direct beam and the sources
        // of diffuse radiation it gives (sw_source_2str)
        for (int i = 0; i < nlay; ++i) {
            const int ilay = top_at_1 ? i : nlay-1-i;
            RealT t = tau(icol,ilay,igpt);
            RealT w = ssa(icol,ilay,igpt);
            RealT a = g  (icol,ilay,igpt);
            if (add_aer) {
                increment_2stream(t, w, a, aer_tau(icol,ilay,ibnd), aer_ssa(icol,ilay,ibnd),
                                  aer_g(icol,ilay,ibnd));
            }
            if (add_cld) {
                increment_2stream(t, w, a, cld_tau(icol,ilay,igpt), cld_ssa(icol,ilay,igpt),
                                  cld_g(icol,ilay,igpt));
            }
            RealT Rdif, Tdif, Rdir, Tdir, Tnoscat;
            sw_two_stream(mu0(icol), mu0_inv, t, w, a, Rdif, Tdif, Rdir, Tdir, Tnoscat);
            rdif(icol,ilay,igpt) = Rdif;
            tdif(icol,ilay,igpt) = Tdif;

            const RealT dir_above = flux_dir(icol,ilay+above,igpt);
            src_up(icol,ilay,igpt)         =    Rdir * dir_above;
            src_dn(icol,ilay,igpt)         =    Tdir * dir_above;
            flux_dir(icol,ilay+below,igpt) = Tnoscat * dir_above;
        }

        // adding: transport of diffuse radiation (Shonk and Hogan 2008,
        // doi:10.1175/2007JCLI1940.1). Albedo of lowest level is the surface
        // albedo, and source of diffuse radiation is the direct beam it reflects
        albedo(icol,sfc_level,igpt) = sfc_alb_dif(ibnd,icol);
        src   (icol,sfc_level,igpt) = flux_dir(icol,sfc_level,igpt)*sfc_alb_dir(ibnd,icol);

        // From bottom to top of atmosphere --
        //   compute albedo and source of upward radiation
        for (int i = nlay-1; i >= 0; --i) {
            const int ilay = top_at_1 ? i : nlay-1-i;
            const int lev_up = ilay+above;
            const int lev_dn = ilay+below;
            denom(icol,ilay,igpt) = 1./(1. - rdif(icol,ilay,igpt)*albedo(icol,lev_dn,igpt));    // Eq 10
            albedo(icol,lev_up,igpt) = rdif(icol,ilay,igpt) +
                tdif(icol,ilay,igpt)*tdif(icol,ilay,igpt) * albedo(icol,lev_dn,igpt) * denom(icol,ilay,igpt); // Equation 9
            // Equation 11 -- source is emitted upward radiation at top of layer plus
            //   radiation emitted at bottom of layer,
            //   transmitted through the layer and reflected from layers below (tdiff*src*albedo)
            src(icol,lev_up,igpt) =  src_up(icol,ilay,igpt) +
                tdif(icol,ilay,igpt) * denom(icol,ilay,igpt) *
                (src(icol,lev_dn,igpt) + albedo(icol,lev_dn,igpt)*src_dn(icol,ilay,igpt));
        }

        // Eq 12, at the top of the domain upwelling diffuse is due to ...
        flux_up(icol,top_level,igpt) = flux_dn_top * albedo(icol,top_level,igpt) +  // ... reflection of incident diffuse and
            src(icol,top_level,igpt);                                                // scattering by the direct beam below
        flux_dn(icol,top_level,igpt) = flux_dn_top + flux_dir(icol,top_level,igpt);

        // From the top of the atmosphere downward -- compute fluxes; flux_dn is the
        // total, and dn the diffuse flux
        RealT dn = flux_dn_top;
        for (int i = 0; i < nlay; ++i) {
            const int ilay = top_at_1 ? i : nlay-1-i;
            const int lev_dn = ilay+below;
            dn = (tdif(icol,ilay,igpt)*dn +   // Equation 13
                  rdif(icol,ilay,igpt)*src(icol,lev_dn,igpt) +
                  src_dn(icol,ilay,igpt)) * denom(icol,ilay,igpt);
            flux_up(icol,lev_dn,igpt) = dn * albedo(icol,lev_dn,igpt) +  // Equation 12
                                        src(icol,lev_dn,igpt);
            flux_dn(icol,lev_dn,igpt) = dn + flux_dir(icol,lev_dn,igpt);
        }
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
