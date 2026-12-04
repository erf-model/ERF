#ifndef ERF_MYNNEDMF_CONDENSATION_H_
#define ERF_MYNNEDMF_CONDENSATION_H_

/**
 * Subgrid-scale (nonconvective) cloud PDF of MYNN-EDMF and the buoyancy coefficients
 * vt, vq (WRF v4.6.1 phys/module_bl_mynn.F: mym_condensation).
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MYNNEDMFUtils.H"

namespace mynnedmf {

// The Fortran work arrays (alp, a, bet, b, ql, q1, rh) are only read at the level that
// sets them, so they are scalars here and no work columns are needed
constexpr int mym_condensation_nwork = 0;

/**
 * Cloud fraction, condensate and the buoyancy coefficients beta-theta (vt) and beta-q
 * (vq) of NN09 Eq. 39 on cells 0..nz-2; the top cell copies vt, vq from below and has no
 * cloud.  sgm (inout) keeps its input value in the top cell, as in WRF.
 *
 * @param[in] cloudpdf  bl_mynn_cloudpdf: 0 (Sommeria-Deardorff, from tsq/qsq/cov),
 *                      1 (Kuwano et al. 2010), 2 (Chaboureau-Bechtold 2002, the WRF
 *                      default); negative values compute vt, vq but return no cloud
 * @param[in] rstoch_col  SPP perturbation; may be null when spp_pbl == 0
 *
 * WRF's dx, zw, hfx1 and rmo arguments are unused there and are dropped.
 */
AMREX_GPU_HOST_DEVICE inline
void mym_condensation (int nz, MYNNCol dz, Real xland,
                       MYNNCol thl, MYNNCol qw, MYNNCol /*qv*/, MYNNCol qc, MYNNCol qi, MYNNCol qs,
                       MYNNCol p, MYNNCol exner,
                       MYNNCol tsq, MYNNCol qsq, MYNNCol cov,
                       MYNNCol sh, MYNNCol el, int cloudpdf,
                       MYNNCol qc_bl1d, MYNNCol qi_bl1d, MYNNCol cldfra_bl1d,
                       Real pblh1,
                       MYNNCol vt, MYNNCol vq, MYNNCol th, MYNNCol sgm,
                       int spp_pbl, MYNNCol rstoch_col,
                       const MYNNConstants& c) noexcept
{
    using namespace closure;

    constexpr Real qpct_sfc = Real(0.025);
    constexpr Real qpct_pbl = Real(0.030);
    constexpr Real qpct_trp = Real(0.040);
    constexpr Real rhcrit   = Real(0.83);
    constexpr Real rhmax    = Real(1.02);

    const int kte = nz - 1;
    const Real ep_2  = c.ep_2();
    const Real ep_3  = c.ep_3();
    const Real xlvcp = c.xlvcp();
    const Real p608  = c.p608();
    const Real tv0   = c.tv0();

    // Approximate tropopause: the highest level between 4 and 19 km (standard-atmosphere
    // height) with a lapse rate of theta under 10 K / 1.5 km.  If none, k ends at -1, as
    // the Fortran loop variable ends at kts-1; the same formula holds 0-based.
    int k = kte - 3;
    for (; k >= 0; --k) {
        const Real theta1 = th(k);
        const Real theta2 = th(k+2);
        const Real ht1 = Real(44307.692)*(Real(1.0) - std::pow(p(k)/Real(101325.), Real(0.190)));
        const Real ht2 = Real(44307.692)*(Real(1.0) - std::pow(p(k+2)/Real(101325.), Real(0.190)));
        if ((((theta2 - theta1)/(ht2 - ht1)) < Real(10.)/Real(1500.)) &&
            (ht1 < Real(19000.)) && (ht1 > Real(4000.))) {
            break;
        }
    }
    // Without a tropopause in the column (it tops out below 4 km, or has no stable layer)
    // WRF falls through to k = kts-1, so k_tropo = 2 and no subgrid clouds are kept above
    // the second level; see MYNNConstants::wrf_tropopause_fallback
    const int k_tropo = (k >= 0 || c.wrf_tropopause_fallback) ? amrex::max(2, k + 2) : nz;

    if (cloudpdf == 0 || cloudpdf == 1 || cloudpdf == -1)
    {
        for (k = 0; k <= kte-1; ++k) {
            const Real t    = th(k)*exner(k);
            const Real esat = esat_blend(t, c);
            const Real qsl  = ep_2*esat/amrex::max(Real(1.e-4), (p(k) - ep_3*esat));
            const Real dqsl = qsl*ep_2*c.xlv/(c.r_d*t*t);
            const Real alp  = Real(1.0)/(Real(1.0) + dqsl*xlvcp);
            const Real bet  = dqsl*exner(k);

            if (cloudpdf == 0) {
                // Sommeria and Deardorff (1977): variance of s from tsq, qsq, cov
                const Real t3sq = amrex::max(tsq(k), Real(0.0));
                Real r3sq = amrex::max(qsq(k), Real(0.0));
                Real c3sq = cov(k);
                c3sq = std::copysign(amrex::min(std::abs(c3sq), std::sqrt(t3sq*r3sq)), c3sq);
                r3sq = r3sq + bet*bet*t3sq - Real(2.0)*bet*c3sq;
                sgm(k) = std::sqrt(amrex::max(r3sq, Real(1.0e-10)));
            } else {
                // Kuwano et al. (2010): variance from the mixing length and gradients
                const Real dzk = (k == 0) ? Real(0.5)*dz(k) : dz(k);
                const int km1 = amrex::max(k-1, 0);
                const Real dth = Real(0.5)*(thl(k+1) + thl(k)) - Real(0.5)*(thl(k) + thl(km1));
                const Real dqw = Real(0.5)*(qw(k+1) + qw(k)) - Real(0.5)*(qw(k) + qw(km1));
                const Real grad = dqw/dzk - bet*(dth/dzk);
                sgm(k) = std::sqrt(amrex::max((alp*alp*amrex::max(el(k)*el(k), Real(0.1))*
                                               b2*amrex::max(sh(k), Real(0.03)))/Real(4.)*
                                              grad*grad, Real(1.0e-10)));
            }

            const Real qmq = qw(k) - qsl;
            const Real q1k = qmq/sgm(k);
            cldfra_bl1d(k) = Real(0.5)*(Real(1.0) + std::erf(q1k*rr2));

            const Real eq1 = rrp*std::exp(Real(-0.5)*q1k*q1k);
            const Real qll = amrex::max(cldfra_bl1d(k)*q1k + eq1, Real(0.0));
            const Real ql  = alp*sgm(k)*qll;
            const Real liq_frac = amrex::min(Real(1.0), amrex::max(Real(0.0), (t - Real(240.0))/Real(29.0)));
            qc_bl1d(k) = liq_frac*ql;
            qi_bl1d(k) = (Real(1.0) - liq_frac)*ql;

            // Buoyancy coefficients (NN09 Eq. B8 and B9)
            const Real q2p = xlvcp/exner(k);
            const Real pt  = thl(k) + q2p*ql;
            const Real qt  = Real(1.0) + p608*qw(k) - (Real(1.) + p608)*(qc_bl1d(k) + qi_bl1d(k))*cldfra_bl1d(k);
            const Real rac = alp*(cldfra_bl1d(k) - qll*eq1)*(q2p*qt - (Real(1.) + p608)*pt);
            vt(k) = qt - Real(1.0) - rac*bet;
            vq(k) = p608*pt - tv0 + rac;
        }
    }
    else if (cloudpdf == 2 || cloudpdf == -2)
    {
        // Chaboureau and Bechtold (2002, 2005), with modifications by J. Olson
        const Real pblh2 = amrex::max(Real(10.), pblh1);
        Real zagl = Real(0.);
        Real dzm1 = Real(0.);
        for (k = 0; k <= kte-1; ++k) {
            zagl = zagl + Real(0.5)*(dz(k) + dzm1);
            dzm1 = dz(k);

            const Real t       = th(k)*exner(k);
            const Real xl      = xl_blend(t, c);
            const Real qsat_tk = qsat_blend(t, p(k), c);
            Real rh = amrex::max(amrex::min(rhmax, qw(k)/amrex::max(Real(1.E-10), qsat_tk)), Real(0.001));

            const Real rsl = xl*qsat_tk/(c.r_v*t*t);  // Clausius-Clapeyron
            const Real cpm = c.cp + qw(k)*c.cpv;
            const Real a   = Real(1.)/(Real(1.) + xl*rsl/cpm);
            const Real b   = a*rsl;

            Real qw_pert = qw(k);
            if (spp_pbl != 0 && rstoch_col.valid()) {
                qw_pert = qw(k) + qw(k)*Real(0.5)*rstoch_col(k)*Real(spp_pbl);
            }
            const Real qmq = qw_pert - qsat_tk;

            // Variance of s: from qsq, bounded, inflated over coarse layers, with a
            // floor that grows with height above ground
            const Real r3sq = amrex::max(qsq(k), Real(0.0));
            sgm(k) = std::sqrt(r3sq);
            sgm(k) = amrex::min(sgm(k), qsat_tk*Real(0.666));
            Real wt = amrex::max(Real(500.) - amrex::max(dz(k) - Real(100.), Real(0.0)), Real(0.0))/Real(500.);
            sgm(k) = sgm(k) + sgm(k)*Real(0.2)*(Real(1.0) - wt);
            Real qpct = qpct_pbl*wt + qpct_trp*(Real(1.0) - wt);
            qpct = amrex::min(qpct, amrex::max(qpct_sfc, qpct_pbl*zagl/Real(500.)));
            sgm(k) = amrex::max(sgm(k), qsat_tk*qpct);

            Real q1 = qmq/sgm(k);

            // Above the PBL, raise q1 where resolved ice/snow or liquid exists
            const Real wt2 = amrex::min(amrex::max(zagl - pblh2, Real(0.0))/Real(300.), Real(1.0));
            if ((qi(k) + qs(k)) > Real(1.e-9) && (zagl > pblh2)) {
                const Real rh_hack = amrex::min(rhmax, rhcrit + wt2*Real(0.045)*(Real(9.0) + std::log10(qi(k) + qs(k))));
                rh = amrex::max(rh, rh_hack);
                const Real q1_rh = Real(-3.) + Real(3.)*(rh - rhcrit)/(Real(1.) - rhcrit);
                q1 = amrex::max(q1_rh, q1);
            }
            if (qc(k) > Real(1.e-6) && (zagl > pblh2)) {
                const Real rh_hack = amrex::min(rhmax, rhcrit + wt2*Real(0.08)*(Real(6.0) + std::log10(qc(k))));
                rh = amrex::max(rh, rh_hack);
                const Real q1_rh = Real(-3.) + Real(3.)*(rh - rhcrit)/(Real(1.) - rhcrit);
                q1 = amrex::max(q1_rh, q1);
            }

            Real q1k = q1;
            cldfra_bl1d(k) = amrex::max(Real(0.), amrex::min(Real(1.), Real(0.5) + Real(0.36)*std::atan(Real(1.8)*(q1 + Real(0.2)))));

            const Real maxqc = amrex::max(qw(k) - qsat_tk, Real(0.0));
            Real ql_water, ql_ice;
            if (q1k < Real(0.)) {
                ql_water = sgm(k)*std::exp(Real(1.2)*q1k - Real(1.));
                ql_ice   = sgm(k)*std::exp(Real(1.2)*q1k - Real(1.));
            } else if (q1k > Real(2.)) {
                ql_water = amrex::min(sgm(k)*q1k, maxqc);
                ql_ice   = sgm(k)*q1k;
            } else {
                ql_water = amrex::min(sgm(k)*(std::exp(Real(-1.)) + Real(0.66)*q1k + Real(0.086)*q1k*q1k), maxqc);
                ql_ice   = sgm(k)*(std::exp(Real(-1.)) + Real(0.66)*q1k + Real(0.086)*q1k*q1k);
            }

            if (cldfra_bl1d(k) < Real(0.001)) {
                ql_ice   = Real(0.0);
                ql_water = Real(0.0);
                cldfra_bl1d(k) = Real(0.0);
            }

            const Real liq_frac = amrex::min(Real(1.0), amrex::max(Real(0.0), (t - c.tice)/(tliq - c.tice)));
            qc_bl1d(k) = liq_frac*ql_water;
            qi_bl1d(k) = (Real(1.0) - liq_frac)*ql_ice;

            // No subgrid clouds above the tropopause
            if (k >= k_tropo) {
                cldfra_bl1d(k) = Real(0.);
                qc_bl1d(k)     = Real(0.);
                qi_bl1d(k)     = Real(0.);
            }

            // Non-Gaussian correction to the buoyancy flux (Bechtold et al. 1995)
            q1k = ((xland - Real(1.5)) >= Real(0)) ? amrex::max(q1, Real(-2.5)) : amrex::max(q1, Real(-2.0));
            Real fng;
            if (q1k >= Real(1.0)) {
                fng = Real(1.0);
            } else if (q1k >= Real(-1.7) && q1k < Real(1.0)) {
                fng = std::exp(Real(-0.4)*(q1k - Real(1.0)));
            } else if (q1k >= Real(-2.5) && q1k < Real(-1.7)) {
                fng = Real(3.0) + std::exp(Real(-3.8)*(q1k + Real(1.7)));
            } else {
                fng = amrex::min(Real(23.9) + std::exp(Real(-1.6)*(q1k + Real(2.5))), Real(60.));
            }

            Real cfmax = amrex::min(cldfra_bl1d(k), Real(0.6));
            const Real zsl = amrex::min(amrex::max(Real(25.), Real(0.1)*pblh2), Real(100.));
            wt = amrex::min(zagl/zsl, Real(1.0));
            cfmax = cfmax*wt;

            const Real bb    = b*t/th(k);
            const Real qww   = Real(1.) + Real(0.61)*qw(k);
            const Real alpha = Real(0.61)*th(k);
            const Real beta  = (th(k)/t)*(xl/c.cp) - Real(1.61)*th(k);
            vt(k) = qww   - cfmax*beta*bb*fng - Real(1.);
            vq(k) = alpha + cfmax*beta*a*fng  - tv0;

            // Enhance the cloud fraction toward saturation, damped near the surface
            const Real fac_damp = amrex::min(zagl*Real(0.0025), Real(1.0));
            const Real rhx = amrex::max(Real(0.0), (rh - Real(0.92)))/Real(0.145);
            const Real cld_factor = Real(1.0) + fac_damp*amrex::min(rhx*rhx, Real(0.37));
            cldfra_bl1d(k) = amrex::min(Real(1.), cld_factor*cldfra_bl1d(k));
        }
    }

    if (cloudpdf < 0) {
        for (k = 0; k <= kte-1; ++k) {
            cldfra_bl1d(k) = Real(0.0);
            qc_bl1d(k)     = Real(0.0);
            qi_bl1d(k)     = Real(0.0);
        }
    }

    vt(kte) = vt(kte-1);
    vq(kte) = vq(kte-1);
    qc_bl1d(kte)     = Real(0.);
    qi_bl1d(kte)     = Real(0.);
    cldfra_bl1d(kte) = Real(0.);
}

} // namespace mynnedmf

#endif
