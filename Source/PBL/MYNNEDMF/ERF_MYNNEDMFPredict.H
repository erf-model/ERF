#ifndef ERF_MYNNEDMF_PREDICT_H_
#define ERF_MYNNEDMF_PREDICT_H_

/**
 * Prognostic equations for the TKE and the scalar variances of MYNN-EDMF (WRF v4.6.1
 * phys/module_bl_mynn.F: mym_predict).
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MYNNEDMFUtils.H"

namespace mynnedmf {

/** Work columns mym_predict holds at once, tridiag2 included */
constexpr int mym_predict_nwork = 16;

/**
 * Implicit update over delt of qke (= 2 TKE) and, for closure > 2.5, the variances.
 *
 * Vertical diffusion with dfq (face values, K/dz), production pdk/pdt/pdq/pdc and
 * dissipation are solved together; with edmf_tke = 1 the mass-flux transport of qke
 * (s_aw, s_awqke on faces 0..nz) is included.  For closure 2.5 qsq is diagnosed, and
 * below closure 3.0 tsq and cov are diagnosed, from the level-2.5 balance.
 *
 * pdk(0), pdt(0), pdq(0), pdc(0) are overwritten with the surface values, as in WRF.
 * qwt and qdiss (the TKE transport and dissipation budget terms) are set only for
 * tke_budget = 1; qdiss is zero in the top cell (WRF leaves it unset).
 *
 * pmz, phh are the surface similarity values (phi_m - z/L, phi_h) at z = dz(0)/2.
 */
AMREX_GPU_HOST_DEVICE inline
void mym_predict (int nz, Real closure_level, Real delt, MYNNCol dz,
                  Real ust, Real /*flt*/, Real /*flq*/, Real pmz, Real phh,
                  MYNNCol el, MYNNCol dfq, MYNNCol rho,
                  MYNNCol pdk, MYNNCol pdt, MYNNCol pdq, MYNNCol pdc,
                  MYNNCol qke, MYNNCol tsq, MYNNCol qsq, MYNNCol cov,
                  MYNNCol s_aw, MYNNCol s_awqke, int edmf_tke,
                  MYNNCol qwt, MYNNCol qdiss, int tke_budget,
                  MYNNWorkspace& ws, const MYNNConstants& c) noexcept
{
    using namespace closure;
    MYNNWorkspaceScope scope(ws);
    MYNNCol qkw    = ws.get();
    MYNNCol bp     = ws.get();
    MYNNCol rp     = ws.get();
    MYNNCol df3q   = ws.get();
    MYNNCol dtz    = ws.get();
    MYNNCol a      = ws.get();
    MYNNCol b      = ws.get();
    MYNNCol cc     = ws.get();
    MYNNCol d      = ws.get();
    MYNNCol x      = ws.get();
    MYNNCol rhoinv = ws.get();
    MYNNCol rhoz   = ws.get();
    MYNNCol kqdz   = ws.get();
    MYNNCol kmdz   = ws.get();

    const int kte = nz - 1;
    const Real onoff = (edmf_tke == 0) ? Real(0.0) : Real(1.0);

    const Real vkz = c.karman*Real(0.5)*dz(0);

    for (int k = 0; k <= kte; ++k) {
        qkw(k)  = std::sqrt(amrex::max(qke(k), Real(0.0)));
        df3q(k) = sqfac*dfq(k);
        dtz(k)  = delt/dz(k);
    }

    // Density on faces and density-weighted diffusivities
    rhoz(0)   = rho(0);
    rhoinv(0) = Real(1.)/rho(0);
    kqdz(0)   = rhoz(0)*df3q(0);
    kmdz(0)   = rhoz(0)*dfq(0);
    for (int k = 1; k <= kte; ++k) {
        rhoz(k)   = (rho(k)*dz(k-1) + rho(k-1)*dz(k))/(dz(k-1) + dz(k));
        rhoz(k)   = amrex::max(rhoz(k), Real(1E-4));
        rhoinv(k) = Real(1.)/amrex::max(rho(k), Real(1E-4));
        kqdz(k)   = rhoz(k)*df3q(k);  // for TKE
        kmdz(k)   = rhoz(k)*dfq(k);   // for T'2, q'2, and T'q'
    }
    rhoz(kte+1) = rhoz(kte);
    kqdz(kte+1) = rhoz(kte+1)*df3q(kte);
    kmdz(kte+1) = rhoz(kte+1)*dfq(kte);

    // Stability criteria for the mass-flux terms
    for (int k = 1; k <= kte-1; ++k) {
        kqdz(k) = amrex::max(kqdz(k),  Real(0.5)* s_aw(k));
        kqdz(k) = amrex::max(kqdz(k), -Real(0.5)*(s_aw(k) - s_aw(k+1)));
        kmdz(k) = amrex::max(kmdz(k),  Real(0.5)* s_aw(k));
        kmdz(k) = amrex::max(kmdz(k), -Real(0.5)*(s_aw(k) - s_aw(k+1)));
    }

    // Surface production.  (WRF also forms the surface variance productions
    // phm*flt**2 etc. but does not use them: the lowest pdt, pdq, pdc copy the face above.)
    const Real pdk1 = Real(2.0)*std::pow(ust, Real(3))*pmz/vkz;
    (void) phh;
    pdk(0) = pdk1 - pdk(1);
    pdt(0) = pdt(1);
    pdq(0) = pdq(1);
    pdc(0) = pdc(1);

    // --- TKE ---
    for (int k = 0; k <= kte-1; ++k) {
        const Real b1l = b1*Real(0.5)*(el(k+1) + el(k));
        bp(k) = Real(2.)*qkw(k)/b1l;
        rp(k) = pdk(k+1) + pdk(k);
    }
    bp(kte) = Real(0.);   // WRF leaves it unset; only qdiss(kte) reads it
    for (int k = 0; k <= kte-1; ++k) {
        a(k)  =           - dtz(k)*kqdz(k)*rhoinv(k)
                + Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k)*onoff;
        b(k)  = Real(1.) + dtz(k)*(kqdz(k) + kqdz(k+1))*rhoinv(k)
                + Real(0.5)*dtz(k)*rhoinv(k)*(s_aw(k) - s_aw(k+1))*onoff
                + bp(k)*delt;
        cc(k) =           - dtz(k)*kqdz(k+1)*rhoinv(k)
                - Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k+1)*onoff;
        d(k)  = rp(k)*delt + qke(k)
                + dtz(k)*rhoinv(k)*(s_awqke(k) - s_awqke(k+1))*onoff;
    }
    a(kte)  = Real(0.);
    b(kte)  = Real(1.);
    cc(kte) = Real(0.);
    d(kte)  = qke(kte);

    tridiag2(nz, a, b, cc, d, x, ws);

    for (int k = 0; k <= kte; ++k) {
        qke(k) = amrex::max(x(k), Real(qkemin));
        qke(k) = amrex::min(qke(k), Real(150.));
    }

    if (tke_budget == 1) {
        // tke_up = 0.5*qke (updated)
        auto tke_up = [&] (int k) { return Real(0.5)*qke(k); };
        int k = 0;
        qwt(k) = (Real(1.)/dz(k))*(
                 (kqdz(k+1)*(tke_up(k+1) - tke_up(k)) - kqdz(k)*tke_up(k))
                 + Real(0.5)*rhoinv(k)*(s_aw(k+1)*tke_up(k+1)
                 + (s_aw(k+1) - s_aw(k))*tke_up(k)
                 + (s_awqke(k) - s_awqke(k+1)))*onoff);
        for (k = 1; k <= kte-1; ++k) {
            qwt(k) = (Real(1.)/dz(k))*(
                     (kqdz(k+1)*(tke_up(k+1) - tke_up(k)) - kqdz(k)*(tke_up(k) - tke_up(k-1)))
                     + Real(0.5)*rhoinv(k)*(s_aw(k+1)*tke_up(k+1)
                     + (s_aw(k+1) - s_aw(k))*tke_up(k)
                     - s_aw(k)*tke_up(k-1)
                     + (s_awqke(k) - s_awqke(k+1)))*onoff);
        }
        k = kte;
        qwt(k) = (Real(1.)/dz(k))*(-kqdz(k)*(tke_up(k) - tke_up(k-1))
                 + Real(0.5)*rhoinv(k)*(-s_aw(k)*tke_up(k) - s_aw(k)*tke_up(k-1) + s_awqke(k))*onoff);
        // TKE dissipation rate (zero in the top cell, where bp(kte) = 0)
        for (k = 0; k <= kte; ++k) {
            qdiss(k) = bp(k)*tke_up(k);
        }
    }

    // --- q'2 ---
    if (closure_level > Real(2.5)) {
        for (int k = 0; k <= kte-1; ++k) {
            const Real b2l = b2*Real(0.5)*(el(k+1) + el(k));
            bp(k) = Real(2.)*qkw(k)/b2l;
            rp(k) = pdq(k+1) + pdq(k);
        }
        for (int k = 0; k <= kte-1; ++k) {
            a(k)  =          - dtz(k)*kmdz(k)*rhoinv(k);
            b(k)  = Real(1.) + dtz(k)*(kmdz(k) + kmdz(k+1))*rhoinv(k) + bp(k)*delt;
            cc(k) =          - dtz(k)*kmdz(k+1)*rhoinv(k);
            d(k)  = rp(k)*delt + qsq(k);
        }
        a(kte)  = Real(-1.);
        b(kte)  = Real(1.);
        cc(kte) = Real(0.);
        d(kte)  = Real(0.);

        tridiag2(nz, a, b, cc, d, x, ws);

        for (int k = 0; k <= kte; ++k) {
            qsq(k) = amrex::max(x(k), Real(1e-17));
        }
    } else {
        // Level 2.5: diagnostic
        for (int k = 0; k <= kte-1; ++k) {
            const Real b2l = (qkw(k) <= Real(0.0)) ? Real(0.0)
                           : b2*Real(0.25)*(el(k+1) + el(k))/qkw(k);
            qsq(k) = b2l*(pdq(k+1) + pdq(k));
        }
        qsq(kte) = qsq(kte-1);
    }

    // --- T'2 and T'q' ---
    if (closure_level >= Real(3.0)) {
        for (int k = 0; k <= kte-1; ++k) {
            const Real b2l = b2*Real(0.5)*(el(k+1) + el(k));
            bp(k) = Real(2.)*qkw(k)/b2l;
            rp(k) = pdt(k+1) + pdt(k);
        }
        for (int k = 0; k <= kte-1; ++k) {
            a(k)  =          - dtz(k)*kmdz(k)*rhoinv(k);
            b(k)  = Real(1.) + dtz(k)*(kmdz(k) + kmdz(k+1))*rhoinv(k) + bp(k)*delt;
            cc(k) =          - dtz(k)*kmdz(k+1)*rhoinv(k);
            d(k)  = rp(k)*delt + tsq(k);
        }
        a(kte)  = Real(-1.);
        b(kte)  = Real(1.);
        cc(kte) = Real(0.);
        d(kte)  = Real(0.);

        tridiag2(nz, a, b, cc, d, x, ws);

        for (int k = 0; k <= kte; ++k) { tsq(k) = x(k); }

        for (int k = 0; k <= kte-1; ++k) {
            const Real b2l = b2*Real(0.5)*(el(k+1) + el(k));
            bp(k) = Real(2.)*qkw(k)/b2l;
            rp(k) = pdc(k+1) + pdc(k);
        }
        for (int k = 0; k <= kte-1; ++k) {
            a(k)  =          - dtz(k)*kmdz(k)*rhoinv(k);
            b(k)  = Real(1.) + dtz(k)*(kmdz(k) + kmdz(k+1))*rhoinv(k) + bp(k)*delt;
            cc(k) =          - dtz(k)*kmdz(k+1)*rhoinv(k);
            d(k)  = rp(k)*delt + cov(k);
        }
        a(kte)  = Real(-1.);
        b(kte)  = Real(1.);
        cc(kte) = Real(0.);
        d(kte)  = Real(0.);

        tridiag2(nz, a, b, cc, d, x, ws);

        for (int k = 0; k <= kte; ++k) { cov(k) = x(k); }
    } else {
        for (int k = 0; k <= kte-1; ++k) {
            const Real b2l = (qkw(k) <= Real(0.0)) ? Real(0.0)
                           : b2*Real(0.25)*(el(k+1) + el(k))/qkw(k);
            tsq(k) = b2l*(pdt(k+1) + pdt(k));
            cov(k) = b2l*(pdc(k+1) + pdc(k));
        }
        tsq(kte) = tsq(kte-1);
        cov(kte) = cov(kte-1);
    }
}

} // namespace mynnedmf

#endif
