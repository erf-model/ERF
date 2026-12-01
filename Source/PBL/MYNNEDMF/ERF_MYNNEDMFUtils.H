#ifndef ERF_MYNNEDMF_UTILS_H_
#define ERF_MYNNEDMF_UTILS_H_

/**
 * Thermodynamic helpers, similarity functions, the scale-aware blending and the
 * tridiagonal solver of MYNN-EDMF (WRF v4.6.1 phys/module_bl_mynn.F: esat_blend,
 * qsat_blend, xl_blend, phim, phih, condensation_edmf, SCALE_AWARE, tridiag2).
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MOSTUtils.H"

namespace mynnedmf {

namespace detail {
    // WRF's Flatau et al. (1992) polynomials for the saturation vapor pressure (Pa) over
    // liquid (J) and ice (K), as functions of xc = max(-80, T - t0c) (C)
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real wrf_esat_liq (Real xc) noexcept
    {
        constexpr Real J0 = Real( .611583699E03), J1 = Real( .444606896E02), J2 = Real( .143177157E01);
        constexpr Real J3 = Real( .264224321E-1), J4 = Real( .299291081E-3), J5 = Real( .203154182E-5);
        constexpr Real J6 = Real( .702620698E-8), J7 = Real( .379534310E-11), J8 = Real(-.321582393E-13);
        return J0+xc*(J1+xc*(J2+xc*(J3+xc*(J4+xc*(J5+xc*(J6+xc*(J7+xc*J8)))))));
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real wrf_esat_ice (Real xc) noexcept
    {
        constexpr Real K0 = Real( .609868993E03), K1 = Real( .499320233E02), K2 = Real( .184672631E01);
        constexpr Real K3 = Real( .402737184E-1), K4 = Real( .565392987E-3), K5 = Real( .521693933E-5);
        constexpr Real K6 = Real( .307839583E-7), K7 = Real( .105785160E-9), K8 = Real( .161444444E-12);
        return K0+xc*(K1+xc*(K2+xc*(K3+xc*(K4+xc*(K5+xc*(K6+xc*(K7+xc*K8)))))));
    }

    // Saturation vapor pressure (Pa) over liquid and over ice, from WRF's fits or from
    // ERF's correlation (erf_esatw/erf_esati are in hPa)
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real sat_liq (Real t, const MYNNConstants& c) noexcept
    {
        return (c.thermo == MYNNThermo::WRF) ? wrf_esat_liq(amrex::max(Real(-80.), t - c.t0c()))
                                             : Real(100.)*erf_esatw(t, c.sat_method);
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real sat_ice (Real t, const MYNNConstants& c) noexcept
    {
        // (erf_esati is zero above freezing, but sat_ice is only used below t0c - 6)
        return (c.thermo == MYNNThermo::WRF) ? wrf_esat_ice(amrex::max(Real(-80.), t - c.t0c()))
                                             : Real(100.)*erf_esati(t, c.sat_method);
    }

    // Ratio of the gas constants in the saturation mixing ratio
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real sat_eps (const MYNNConstants& c) noexcept
    {
        return (c.thermo == MYNNThermo::WRF) ? Real(0.622) : RdoRv;
    }
}

/** Saturation vapor pressure (Pa), blended between liquid and ice for tice < T < t0c-6 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real esat_blend (Real t, const MYNNConstants& c) noexcept
{
    const Real t0c = c.t0c();
    if (t >= (t0c - Real(6.))) {
        return detail::sat_liq(t, c);
    } else if (t <= c.tice) {
        return detail::sat_ice(t, c);
    } else {
        const Real esl = detail::sat_liq(t, c);
        const Real esi = detail::sat_ice(t, c);
        const Real chi = ((t0c - Real(6.)) - t)/((t0c - Real(6.)) - c.tice);
        return (Real(1.) - chi)*esl + chi*esi;
    }
}

/** Saturation mixing ratio (kg/kg) at temperature t (K) and pressure p (Pa) */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real qsat_blend (Real t, Real p, const MYNNConstants& c) noexcept
{
    const Real t0c = c.t0c();
    const Real eps = detail::sat_eps(c);
    if (t >= (t0c - Real(6.))) {
        // Even with P = 1050 mb and T = 55 C, the saturation vapor pressure is only ~15% of P
        const Real esl = amrex::min(detail::sat_liq(t, c), p*Real(0.15));
        return eps*esl/amrex::max(p - esl, Real(1e-5));
    } else if (t <= c.tice) {
        const Real esi = amrex::min(detail::sat_ice(t, c), p*Real(0.15));
        return eps*esi/amrex::max(p - esi, Real(1e-5));
    } else {
        const Real esl  = amrex::min(detail::sat_liq(t, c), p*Real(0.15));
        const Real esi  = amrex::min(detail::sat_ice(t, c), p*Real(0.15));
        const Real rslf = eps*esl/amrex::max(p - esl, Real(1e-5));
        const Real rsif = eps*esi/amrex::max(p - esi, Real(1e-5));
        const Real chi  = ((t0c - Real(6.)) - t)/((t0c - Real(6.)) - c.tice);
        return (Real(1.) - chi)*rslf + chi*rsif;
    }
}

/** Latent heat (J/kg) of vaporization above t0c, of sublimation below tice, blended between */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real xl_blend (Real t, const MYNNConstants& c) noexcept
{
    const Real t0c = c.t0c();
    if (t >= t0c) {
        return c.xlv + (c.cpv - c.cliq)*(t - t0c);
    } else if (t <= c.tice) {
        return c.xls + (c.cpv - c.cice)*(t - t0c);
    } else {
        const Real xlvt = c.xlv + (c.cpv - c.cliq)*(t - t0c);
        const Real xlst = c.xls + (c.cpv - c.cice)*(t - t0c);
        const Real chi  = (t0c - t)/(t0c - c.tice);
        return (Real(1.) - chi)*xlvt + chi*xlst;
    }
}

namespace detail {
    // WRF's unstable branch of phim/phih, with its truncated constants: blends the
    // Kansas-type function phi_k (psi_k its integral) with the free-convection limit,
    // coefficient a_unst
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real wrf_phi_unstable_blend (Real zet, Real phi_k, Real psi_k, Real a_unst) noexcept
    {
        Real d0  = Real(1.) - a_unst*zet;
        Real d1  = std::pow(d0, Real(0.333333));                       // y
        Real d11 = Real(-0.33333)*a_unst*std::pow(d0, Real(-0.6666667)); // dy/dzet
        Real d2  = Real(0.33333)*(std::pow(d1, Real(2.)) + d1 + Real(1.)); // f
        Real d22 = Real(0.3333)*d11*(Real(2.)*d1 + Real(1.));          // df/dzet
        Real d3  = Real(0.57735)*(Real(2.)*d1 + Real(1.));             // g
        Real d33 = Real(1.1547)*d11;                                   // dg/dzet
        Real d4  = Real(1.5)*std::log(d2) - Real(1.73205)*std::atan(d3) + Real(1.813799364); // psic
        Real d44 = (Real(1.5)/d2)*d22 - Real(1.73205)*d33/(Real(1.) + std::pow(d3, Real(2.))); // dpsic/dzet
        d0  = zet*zet;
        d1  = Real(1.)/(Real(1.) + d0);  // denominator
        d11 = Real(2.)*zet;              // d(denominator)/dzet
        d2  = ((Real(1.) - phi_k)/zet + d11*d4 + d0*d44)*d1;
        d22 = -d11*(psi_k + d0*d4)*d1*d1;
        return Real(1.) - zet*(d2 + d22);
    }

    // WRF module_bl_mynn.F phim
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real wrf_phim (Real zet) noexcept
    {
        constexpr Real am_st = Real(6.1), bm_st = Real(2.5), rbm_st = Real(1.)/bm_st;
        constexpr Real am_unst = Real(10.);
        if (zet >= Real(0.0)) {
            const Real d0  = Real(1.) + std::pow(zet, bm_st);
            const Real d1  = zet + std::pow(d0, rbm_st);
            const Real d11 = Real(1.) + std::pow(d0, rbm_st - Real(1.))*std::pow(zet, bm_st - Real(1.));
            const Real d2  = (-am_st/d1)*d11;
            return Real(1.) - zet*d2;
        } else {
            const Real d0    = std::pow(Real(1.0) - closure::cphm_unst*zet, Real(0.25));
            const Real phi_k = Real(1.)/d0;
            const Real psi_k = Real(2.)*std::log(Real(0.5)*(Real(1.) + d0))
                             + std::log(Real(0.5)*(Real(1.) + std::pow(d0, Real(2))))
                             - Real(2.)*std::atan(d0) + Real(1.570796);
            return wrf_phi_unstable_blend(zet, phi_k, psi_k, am_unst);
        }
    }

    // WRF module_bl_mynn.F phih
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real wrf_phih (Real zet) noexcept
    {
        constexpr Real ah_st = Real(5.3), bh_st = Real(1.1), rbh_st = Real(1.)/bh_st;
        constexpr Real ah_unst = Real(34.);
        if (zet >= Real(0.0)) {
            const Real d0  = Real(1.) + std::pow(zet, bh_st);
            const Real d1  = zet + std::pow(d0, rbh_st);
            const Real d11 = Real(1.) + std::pow(d0, rbh_st - Real(1.))*std::pow(zet, bh_st - Real(1.));
            const Real d2  = (-ah_st/d1)*d11;
            return Real(1.) - zet*d2;
        } else {
            const Real d0    = std::pow(Real(1.0) - closure::cphh_unst*zet, Real(0.5));
            const Real phi_k = Real(1.)/d0;
            const Real psi_k = Real(2.)*std::log(Real(0.5)*(Real(1.) + d0));
            return wrf_phi_unstable_blend(zet, phi_k, psi_k, ah_unst);
        }
    }
}

/**
 * Similarity function for momentum, phi_m(z/L), for the surface boundary condition of the
 * TKE: WRF's phim (bl_mynn_stfunc = 1, the gradient function of the Jimenez 2012 pair), or
 * the one ERF's surface layer uses (c.sfuns.calc_phi_m: Businger-Dyer, or QNSE when
 * stable), the companion of the psi_m its fluxes came from -- as ERF's TKE source for
 * MYNN25 does (ComputeQKESourceTerms)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real phim (Real zet, const MYNNConstants& c) noexcept
{
    return (c.thermo == MYNNThermo::WRF) ? detail::wrf_phim(zet) : c.sfuns.calc_phi_m(zet);
}

/** Similarity function for heat, phi_h(z/L); see phim */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real phih (Real zet, const MYNNConstants& c) noexcept
{
    return (c.thermo == MYNNThermo::WRF) ? detail::wrf_phih(zet) : c.sfuns.calc_phi_h(zet);
}

/**
 * Saturation adjustment for a plume parcel: given total water qt, liquid-water
 * potential temperature thl and pressure p, iterate for the condensate qc (inout: the
 * first guess) and return the virtual potential temperature thv.  No condensate below
 * 100 m above ground.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void condensation_edmf (Real qt, Real thl, Real p, Real zagl, Real& thv, Real& qc,
                        const MYNNConstants& c) noexcept
{
    constexpr int  niter = 50;
    constexpr Real diff  = Real(1.e-6);
    const Real xlvcp = c.xlvcp();
    const Real exn   = std::pow(p/c.p1000mb, c.rcp());
    for (int i = 0; i < niter; ++i) {
        const Real t     = exn*thl + xlvcp*qc;
        const Real qs    = qsat_blend(t, p, c);
        const Real qcold = qc;
        qc = Real(0.5)*qc + Real(0.5)*amrex::max(qt - qs, Real(0.));
        if (std::abs(qc - qcold) < diff) { break; }
    }
    const Real t  = exn*thl + xlvcp*qc;
    const Real qs = qsat_blend(t, p, c);
    qc = amrex::max(qt - qs, Real(0.));
    if (zagl < Real(100.)) { qc = Real(0.); }
    thv = (thl + xlvcp*qc)*(Real(1.) + qt*(c.rvovrd() - Real(1.)) - c.rvovrd()*qc);
}

/**
 * Scale-aware partition functions for grid spacing dx and PBL height pbl1 (Honnert et
 * al. 2011; Shin and Hong 2013): psig_bl for the boundary layer, psig_shcu for shallow
 * cumulus.  Both are 1 at coarse resolution and fall toward 0 in the gray zone.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void scale_aware (Real dx, Real pbl1, Real& psig_bl, Real& psig_shcu) noexcept
{
    Real dxdh = amrex::max(Real(2.5)*dx, Real(10.))/amrex::min(pbl1, Real(3000.));
    psig_bl = (std::pow(dxdh, Real(2)) + Real(0.106)*std::pow(dxdh, Real(0.667)))
            / (std::pow(dxdh, Real(2)) + Real(0.066)*std::pow(dxdh, Real(0.667)) + Real(0.071));

    dxdh = amrex::max(Real(2.5)*dx, Real(10.))/amrex::min(pbl1 + Real(500.), Real(3500.));
    psig_shcu = (std::pow(dxdh, Real(2)) + Real(0.145)*std::pow(dxdh, Real(0.667)))
              / (std::pow(dxdh, Real(2)) + Real(0.172)*std::pow(dxdh, Real(0.667)) + Real(0.170));

    psig_bl   = amrex::min(amrex::max(psig_bl,   Real(0.0)), Real(1.0));
    psig_shcu = amrex::min(amrex::max(psig_shcu, Real(0.0)), Real(1.0));
}

/**
 * Thomas algorithm for a(k) x(k-1) + b(k) x(k) + c(k) x(k+1) = d(k), k = 0..n-1
 * (tridiag2): a(0) and c(n-1) are not used.  a, b, c, d are unchanged.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void tridiag2 (int n, MYNNCol a, MYNNCol b, MYNNCol c, MYNNCol d, MYNNCol x,
               MYNNWorkspace& ws) noexcept
{
    MYNNWorkspaceScope scope(ws);
    MYNNCol cp = ws.get();
    MYNNCol dp = ws.get();

    cp(0) = c(0)/b(0);
    dp(0) = d(0)/b(0);
    for (int i = 1; i < n; ++i) {
        const Real m = b(i) - cp(i-1)*a(i);
        cp(i) = c(i)/m;
        dp(i) = (d(i) - dp(i-1)*a(i))/m;
    }
    x(n-1) = dp(n-1);
    for (int i = n-2; i >= 0; --i) {
        x(i) = dp(i) - cp(i)*x(i+1);
    }
}

} // namespace mynnedmf

#endif
