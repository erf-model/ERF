#ifndef ERF_MYNNEDMF_TURBULENCE_H_
#define ERF_MYNNEDMF_TURBULENCE_H_

/**
 * Level 2.5 / 3 stability functions, eddy diffusivities and production terms of
 * MYNN-EDMF (WRF v4.6.1 phys/module_bl_mynn.F: mym_turbulence).
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MYNNEDMFLevel2.H"
#include "ERF_MYNNEDMFLength.H"

namespace mynnedmf {

constexpr int mym_turbulence_nwork = 6 + mym_length_nwork;

/**
 * Face values (k = 1..nz-1, between cells k-1 and k) of the stability functions and
 * diffusivities, with the Helfand and Labraga (1988) limiter for q below its level-2
 * value and, for closure >= 3, the level-3 counter-gradient terms.
 *
 * @param[out] el            master length (mym_length)
 * @param[inout] sh, sm      stability functions (k = 0 untouched)
 * @param[out] dfm, dfh, dfq diffusivities divided by the face spacing, K/dzk (k = 0: 0)
 * @param[out] tcd, qcd      counter-gradient flux divergences of thl and qw (cells)
 * @param[out] pdk, pdt, pdq, pdc  production terms of qke, tsq, qsq and cov (faces)
 * @param[inout] qshear1d, qbuoy1d  TKE budget terms, written when tke_budget == 1
 * @param[in] rstoch_col     SPP perturbations, used when spp_pbl == 1 (may be null)
 */
AMREX_GPU_HOST_DEVICE inline
void mym_turbulence (int nz, Real xland, Real closure,
                     MYNNCol dz, Real dx, MYNNCol zw,
                     MYNNCol u, MYNNCol v, MYNNCol thl, MYNNCol thetav, MYNNCol ql, MYNNCol qw,
                     MYNNCol qke, MYNNCol tsq, MYNNCol qsq, MYNNCol cov,
                     MYNNCol vt, MYNNCol vq,
                     Real rmo, Real flt, Real fltv, Real flq,
                     Real zi, MYNNCol theta,
                     MYNNCol sh, MYNNCol sm, MYNNCol el,
                     MYNNCol dfm, MYNNCol dfh, MYNNCol dfq, MYNNCol tcd, MYNNCol qcd,
                     MYNNCol pdk, MYNNCol pdt, MYNNCol pdq, MYNNCol pdc,
                     MYNNCol qshear1d, MYNNCol qbuoy1d, int tke_budget,
                     Real psig_bl, Real /*psig_shcu*/, MYNNCol cldfra_bl1d,
                     int mixlength, MYNNCol edmf_w1, MYNNCol edmf_a1, MYNNCol tkeprodtd,
                     int spp_pbl, MYNNCol rstoch_col,
                     const MYNNConstants& c, MYNNWorkspace& ws) noexcept
{
    using namespace closure;
    MYNNWorkspaceScope scope(ws);
    MYNNCol qkw = ws.get();
    MYNNCol dtl = ws.get();
    MYNNCol dqw = ws.get();
    MYNNCol dtv = ws.get();
    MYNNCol gm  = ws.get();
    MYNNCol gh  = ws.get();

    constexpr Real Prlimit = Real(5.0);
    const int kte = nz - 1;
    const Real gtr = c.gtr();
    const Real tv0 = c.tv0();

    mym_level2(nz, dz, u, v, thl, thetav, qw, ql, vt, vq, dtl, dqw, dtv, gm, gh, sm, sh, c);

    mym_length(nz, xland, dz, dx, zw, rmo, flt, fltv, flq, vt, vq, u, v, qke, dtv, el,
               zi, theta, qkw, psig_bl, cldfra_bl1d, mixlength, edmf_w1, edmf_a1, c, ws);

    for (int k = 1; k <= kte; ++k) {
        const Real dzk = Real(0.5)*(dz(k) + dz(k-1));
        const Real afk = dz(k)/(dz(k) + dz(k-1));
        const Real abk = Real(1.0) - afk;
        const Real elsq = el(k)*el(k);
        Real q3sq = qkw(k)*qkw(k);
        const Real q2sq = b1*elsq*(sm(k)*gm(k) + sh(k)*gh(k));

        sh(k) = amrex::max(sh(k), Real(1e-5));

        Real duz = std::pow(u(k) - u(k-1), Real(2)) + std::pow(v(k) - v(k-1), Real(2));
        duz = duz/std::pow(dzk, Real(2));
        // Gradient Richardson number
        const Real ri = -gh(k)/amrex::max(duz, Real(1.0e-10));
        const Real a2fac = (ckmod == Real(1)) ? Real(1.)/(Real(1.) + amrex::max(ri, Real(0.0))) : Real(1.);

        const Real a2f2 = a2fac*a2fac;
        const Real gmel = gm(k)*elsq;
        const Real ghel = gh(k)*elsq;

        Real dlsq = elsq;
        if (q3sq/dlsq < -gh(k)) { q3sq = -dlsq*gh(k); }

        // Helfand and Labraga (1988): reduce the stability functions when q is below
        // its level-2 value
        Real qdiv, e1, e2, e3, e4, eden;
        if (q3sq < q2sq) {
            qdiv = std::sqrt(q3sq/q2sq);  // HL89: (1-alfa)
            sh(k) = sh(k)*qdiv;
            sm(k) = sm(k)*qdiv;
            const Real q2 = qdiv*qdiv;
            e1   = q3sq - e1c*ghel*a2fac*q2;
            e2   = q3sq - e2c*ghel*a2fac*q2;
            e3   = e1   + e3c*ghel*a2f2*q2;
            e4   = e1   - e4c*ghel*a2fac*q2;
            eden = e2*e4 + e3*e5c*gmel*q2;
            eden = amrex::max(eden, Real(1.0e-20));
        } else {
            e1   = q3sq - e1c*ghel*a2fac;
            e2   = q3sq - e2c*ghel*a2fac;
            e3   = e1   + e3c*ghel*a2f2;
            e4   = e1   - e4c*ghel*a2fac;
            eden = e2*e4 + e3*e5c*gmel;
            eden = amrex::max(eden, Real(1.0e-20));
            qdiv = Real(1.0);
            sm(k) = q3sq*a1*(e3 - Real(3.0)*c1*e4)/eden;
            sh(k) = q3sq*(a2*a2fac)*(e2 + Real(3.0)*c1*e5c*gmel)/eden;
        }

        constexpr Real sh25max = Real(4.);
        constexpr Real sh25min = Real(0.0);
        if (sh(k) > sh25max) { sh(k) = sh25max; }
        if (sh(k) < sh25min) { sh(k) = sh25min; }

        // Limit the Prandtl number
        const Real shb = amrex::max(sh(k), Real(0.02));
        sm(k) = amrex::min(sm(k), Prlimit*shb);

        Real gamt, gamq, gamv;
        if (closure >= Real(3.0)) {
            // Level 3: counter-gradient terms from the prognostic tsq, qsq, cov
            Real t2sq = qdiv*b2*elsq*sh(k)*(dtl(k)*dtl(k));
            Real r2sq = qdiv*b2*elsq*sh(k)*(dqw(k)*dqw(k));
            Real c2sq = qdiv*b2*elsq*sh(k)*dtl(k)*dqw(k);
            Real t3sq = amrex::max(tsq(k)*abk + tsq(k-1)*afk, Real(0.0));
            Real r3sq = amrex::max(qsq(k)*abk + qsq(k-1)*afk, Real(0.0));
            Real c3sq = cov(k)*abk + cov(k-1)*afk;
            c3sq = std::copysign(amrex::min(std::abs(c3sq), std::sqrt(t3sq*r3sq)), c3sq);

            const Real vtt = Real(1.0) + vt(k)*abk + vt(k-1)*afk;
            const Real vqq = tv0 + vq(k)*abk + vq(k-1)*afk;

            t2sq = vtt*t2sq + vqq*c2sq;
            r2sq = vtt*c2sq + vqq*r2sq;
            c2sq = amrex::max(vtt*t2sq + vqq*r2sq, Real(0.0));
            t3sq = vtt*t3sq + vqq*c3sq;
            r3sq = vtt*c3sq + vqq*r3sq;
            c3sq = amrex::max(vtt*t3sq + vqq*r3sq, Real(0.0));

            const Real q2 = qdiv*qdiv;
            const Real cw25 = e1*(e2 + Real(3.0)*c1*e5c*gmel*q2)/(Real(3.0)*eden);

            // Limit the level-3 buoyancy flux between the realizability bounds
            dlsq = elsq;
            if (q3sq/dlsq < -gh(k)) { q3sq = -dlsq*gh(k); }

            e2   = q3sq - e2c*ghel*a2fac*q2;
            e3   = q3sq + e3c*ghel*a2f2*q2;
            e4   = q3sq - e4c*ghel*a2fac*q2;
            eden = e2*e4 + e3*e5c*gmel*q2;

            const Real wden = cc3*(gtr*gtr)*(dlsq*dlsq)/elsq*q2
                            * (e2*e4c*a2fac - e3c*e5c*gmel*a2f2*q2);

            if (wden != Real(0.0)) {
                const Real clow = q3sq*(Real(0.12) - cw25)*eden/wden;
                const Real cupp = q3sq*(Real(0.76) - cw25)*eden/wden;
                if (wden > Real(0.0)) {
                    c3sq = amrex::min(amrex::max(c3sq, c2sq + clow), c2sq + cupp);
                } else {
                    c3sq = amrex::max(amrex::min(c3sq, c2sq + clow), c2sq + cupp);
                }
            }

            e1   = e2 + e5c*gmel*q2;
            eden = amrex::max(eden, Real(1.0e-20));

            const Real e6c = Real(3.0)*(a2*a2fac)*cc3*gtr*dlsq/elsq;

            Real enum_;
            if (t2sq >= Real(0.0)) {
                enum_ = amrex::max(qdiv*e6c*(t3sq - t2sq), Real(0.0));
            } else {
                enum_ = amrex::min(qdiv*e6c*(t3sq - t2sq), Real(0.0));
            }
            gamt = -e1*enum_/eden;

            if (r2sq >= Real(0.0)) {
                enum_ = amrex::max(qdiv*e6c*(r3sq - r2sq), Real(0.0));
            } else {
                enum_ = amrex::min(qdiv*e6c*(r3sq - r2sq), Real(0.0));
            }
            gamq = -e1*enum_/eden;

            enum_ = amrex::max(qdiv*e6c*(c3sq - c2sq), Real(0.0));

            const Real smd = dlsq*enum_*gtr/eden*q2*(e3c*a2f2 + e4c*a2fac)*a1/(a2*a2fac);
            gamv = e1*enum_*gtr/eden;
            sm(k) = sm(k) + smd;

            qdiv = Real(1.0);
        } else {
            gamt = Real(0.0);
            gamq = Real(0.0);
            gamv = Real(0.0);
        }

        // Minimum stability functions in mass-flux plumes and SGS clouds
        const Real cldavg = Real(0.5)*(cldfra_bl1d(k-1) + cldfra_bl1d(k));
        if (edmf_a1(k) > Real(0.001) || cldavg > Real(0.02)) {
            sm(k) = amrex::max(sm(k), Real(0.03)*amrex::min(Real(10.)*edmf_a1(k)*edmf_w1(k), Real(1.0)));
            sh(k) = amrex::max(sh(k), Real(0.03)*amrex::min(Real(10.)*edmf_a1(k)*edmf_w1(k), Real(1.0)));
            sm(k) = amrex::max(sm(k), Real(0.05)*amrex::min(cldavg, Real(1.0)));
            sh(k) = amrex::max(sh(k), Real(0.05)*amrex::min(cldavg, Real(1.0)));
        }

        const Real elq = el(k)*qkw(k);
        const Real elh = elq*qdiv;

        pdk(k) = elq*(sm(k)*gm(k) + sh(k)*gh(k) + gamv) + Real(0.5)*tkeprodtd(k);
        pdt(k) = elh*(sh(k)*dtl(k) + gamt)*dtl(k);
        pdq(k) = elh*(sh(k)*dqw(k) + gamq)*dqw(k);
        pdc(k) = elh*(sh(k)*dtl(k) + gamt)*dqw(k)*Real(0.5)
               + elh*(sh(k)*dqw(k) + gamq)*dtl(k)*Real(0.5);

        tcd(k) = elq*gamt;
        qcd(k) = elq*gamq;

        dfm(k) = elq*sm(k)/dzk;
        dfh(k) = elq*sh(k)/dzk;
        dfq(k) = dfm(k);

        if (tke_budget == 1) {
            qshear1d(k) = elq*sm(k)*gm(k);  // staggered
            qbuoy1d(k)  = elq*(sh(k)*gh(k) + gamv) + Real(0.5)*tkeprodtd(k);
        }
    }

    dfm(0) = Real(0.0);
    dfh(0) = Real(0.0);
    dfq(0) = Real(0.0);
    tcd(0) = Real(0.0);
    qcd(0) = Real(0.0);
    tcd(kte) = Real(0.0);
    qcd(kte) = Real(0.0);

    // Counter-gradient flux divergences, to the cells
    for (int k = 0; k <= kte-1; ++k) {
        const Real dzk = dz(k);
        tcd(k) = (tcd(k+1) - tcd(k))/dzk;
        qcd(k) = (qcd(k+1) - qcd(k))/dzk;
    }

    if (spp_pbl == 1) {
        for (int k = 0; k <= kte; ++k) {
            const Real taper = amrex::max(std::exp(-amrex::max(zw(k) - Real(8000.), Real(0.0))/Real(2000.)), Real(0.001));
            dfm(k) = dfm(k) + dfm(k)*rstoch_col(k)*Real(1.5)*taper;
            dfh(k) = dfh(k) + dfh(k)*rstoch_col(k)*Real(1.5)*taper;
        }
    }
}

} // namespace mynnedmf

#endif
