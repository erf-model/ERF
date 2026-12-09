#ifndef ERF_MYNNEDMF_TOPDOWN_H_
#define ERF_MYNNEDMF_TOPDOWN_H_

/**
 * Top-down mixing driven by cloud-top radiative cooling (WRF v4.6.1 phys/module_bl_mynn.F:
 * topdown_cloudrad, bl_mynn_topdown = 1).  Where a cloud sits near the PBL top, the
 * longwave cooling there drives a downward buoyancy flux; the routine returns the TKE
 * production it implies (TKEprodTD, which mym_turbulence adds at half weight to the shear
 * and buoyancy production) and a top-down eddy diffusivity (KHtopdown, which WRF computes
 * but does not use).
 */

#include "ERF_MYNNEDMFColumn.H"

namespace mynnedmf {

/**
 * @param[in]  kpbl      highest cell below the PBL top, 0-based (WRF's KPBL - 1)
 * @param[in]  rthraten  radiative tendency of theta (K/s), shortwave plus longwave
 * @param[out] maxkhtopdown  largest KHtopdown in the column
 * @param[out] khtopdown, tkeprodtd  top-down diffusivity (m2/s) and TKE production (m2/s3)
 *
 * WRF's loops reach kpbl+3 without checking the column top; they are capped at the top
 * cell (the face above it for p), which changes nothing where WRF stays inside the column.
 */
AMREX_GPU_HOST_DEVICE inline
void topdown_cloudrad (int nz, MYNNCol dz1, MYNNCol zw, Real fltv, Real xland, int kpbl, Real pblh,
                       MYNNCol sqc, MYNNCol sqi, MYNNCol sqw, MYNNCol thl, MYNNCol th1,
                       MYNNCol ex1, MYNNCol p1, MYNNCol rho1, MYNNCol thetav,
                       MYNNCol cldfra_bl1d, MYNNCol rthraten,
                       Real& maxkhtopdown, MYNNCol khtopdown, MYNNCol tkeprodtd,
                       const MYNNConstants& c) noexcept
{
    constexpr Real zfmin = Real(0.01), phifac = Real(8.0);
    constexpr Real onethird = Real(1.)/Real(3.), twothirds = Real(2.)/Real(3.);
    const int kte = nz - 1;
    const Real ep_2 = c.ep_2(), p608 = c.p608(), xlvcp = c.xlvcp();

    bool cloudflg = false;
    Real minrad   = Real(100.);
    int  kminrad  = kpbl;
    Real zminrad  = pblh;

    for (int k = 0; k < nz; ++k) { khtopdown(k) = Real(0.0); tkeprodtd(k) = Real(0.0); }
    maxkhtopdown = Real(0.0);

    // A cloud near the PBL top, and the level of strongest radiative cooling
    for (int kk = amrex::max(0, kpbl-2); kk <= amrex::min(kpbl+3, kte); ++kk) {
        if (sqc(kk) > Real(1.e-6) || sqi(kk) > Real(1.e-6) || cldfra_bl1d(kk) > Real(0.5)) {
            cloudflg = true;
        }
        if (rthraten(kk) < minrad) {
            minrad  = rthraten(kk);
            kminrad = kk;
            zminrad = zw(kk) + Real(0.5)*dz1(kk);
        }
    }
    if (amrex::max(kminrad, kpbl) < 1) { cloudflg = false; }   // WRF: MAX(kminrad,kpbl) < 2

    if (cloudflg) {
        const Real zl1 = dz1(0);
        const int  k   = amrex::max(kpbl-1, kminrad-1);

        // Cloud water below cloud top from a saturation adjustment
        const Real templ = thl(k)*ex1(k);
        Real rvls = Real(100.)*Real(6.112)*std::exp(Real(17.67)*(templ - Real(273.16))/(templ - Real(29.65)))
                  *(ep_2/p1(k+1));
        const Real temps = templ + (sqw(k) - rvls)/(c.cp/c.xlv + ep_2*c.xlv*rvls/(c.r_d*templ*templ));
        rvls = Real(100.)*Real(6.112)*std::exp(Real(17.67)*(temps - Real(273.15))/(temps - Real(29.65)))
             *(ep_2/p1(k+1));
        const Real rcldb = amrex::max(sqw(k) - rvls, Real(0.));

        // Entrainment efficiency.  k+2 is clamped to the column top: with the PBL top or
        // the strongest cooling in the top two cells, k = kte-1 and WRF reads above the column
        const int k2 = amrex::min(k+2, kte);
        Real dthvx = (thl(k2) + th1(k2)*p608*sqw(k2)) - (thl(k) + th1(k)*p608*sqw(k));
        dthvx = amrex::max(dthvx, Real(0.1));
        const Real tmp1    = xlvcp*rcldb/(ex1(k)*dthvx);
        const Real ent_eff = Real(0.2) + Real(0.2)*Real(8.)*tmp1;

        // Column radiative cooling near the PBL top (W/m2)
        Real radsum = Real(0.);
        for (int kk = amrex::max(0, kpbl-3); kk <= amrex::min(kpbl+3, kte-1); ++kk) {
            Real radflux = rthraten(kk)*ex1(kk);                    // theta/s to temperature/s
            radflux = radflux*c.cp/c.grav*(p1(kk) - p1(kk+1));      // temperature/s to W/m2
            if (radflux < Real(0.0)) { radsum = std::abs(radflux) + radsum; }
        }

        Real bfx0;
        if ((xland - Real(1.5)) >= Real(0)) {   // water
            radsum = amrex::min(radsum, Real(90.0));
            bfx0 = amrex::max(radsum/rho1(k)/c.cp, Real(0.));
        } else {                                // land: practically off
            radsum = amrex::min(Real(0.25)*radsum, Real(30.0));
            bfx0 = amrex::max(radsum/rho1(k)/c.cp - amrex::max(fltv, Real(0.0)), Real(0.));
        }

        const Real wm3    = c.grav/thetav(k)*bfx0*amrex::min(pblh, Real(1500.));  // wstar^3
        const Real bfxpbl = -ent_eff*bfx0;
        dthvx = amrex::max(thetav(k+1) - thetav(k), Real(0.1));
        const Real we = amrex::max(bfxpbl/dthvx, -std::sqrt(std::pow(wm3, twothirds)));
        amrex::ignore_unused(we);

        for (int kk = 0; kk <= amrex::min(kpbl+3, kte); ++kk) {
            const Real zfac    = amrex::min(amrex::max((Real(1.) - (zw(kk+1) - zl1)/(zminrad - zl1)), zfmin), Real(1.));
            const Real zfacent = Real(10.)*amrex::max((zminrad - zw(kk+1))/zminrad, Real(0.0))
                               *std::pow(Real(1.) - zfac, Real(3));
            const Real wscalek2 = std::pow(phifac*c.karman*wm3*zfac, onethird);
            khtopdown(kk) = wscalek2*c.karman*(zminrad - zw(kk+1))*std::pow(Real(1.) - zfac, Real(3));
            khtopdown(kk) = amrex::max(khtopdown(kk), Real(0.0));
            tkeprodtd(kk) = Real(2.)*ent_eff*wm3/amrex::max(pblh, Real(100.))*zfacent;
            tkeprodtd(kk) = amrex::max(tkeprodtd(kk), Real(0.0));
        }
    }

    for (int k = 0; k < nz; ++k) { maxkhtopdown = amrex::max(maxkhtopdown, khtopdown(k)); }
}

} // namespace mynnedmf

#endif
