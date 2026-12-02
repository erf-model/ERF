#ifndef ERF_MYNNEDMF_INITIALIZE_H_
#define ERF_MYNNEDMF_INITIALIZE_H_

/**
 * Initial mixing length, TKE and second moments of MYNN-EDMF (WRF v4.6.1
 * phys/module_bl_mynn.F: mym_initialize).
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MYNNEDMFLevel2.H"
#include "ERF_MYNNEDMFLength.H"

namespace mynnedmf {

constexpr int mym_initialize_nwork = 13 + mym_length_nwork;

/**
 * Iterates the level-2 balance with the mixing length five times for el and, when
 * initialize_qke, qke; tsq, qsq and cov follow from the same balance (all zero for the
 * zero surface fluxes WRF assumes here).
 *
 * @param[inout] el, qke     mixing length (faces) and q^2 (cells)
 * @param[out] tsq, qsq, cov second moments
 * @param[inout] sh, sm      level-2 stability functions (k = 1..nz-1)
 */
AMREX_GPU_HOST_DEVICE inline
void mym_initialize (int nz, Real xland, MYNNCol dz, Real dx, MYNNCol zw,
                     MYNNCol u, MYNNCol v, MYNNCol thl, MYNNCol qw,
                     Real zi, MYNNCol theta, MYNNCol thetav, MYNNCol sh, MYNNCol sm,
                     Real ust, Real rmo, MYNNCol el,
                     MYNNCol qke, MYNNCol tsq, MYNNCol qsq, MYNNCol cov,
                     Real psig_bl, MYNNCol cldfra_bl1d, int mixlength,
                     MYNNCol edmf_w1, MYNNCol edmf_a1, bool initialize_qke,
                     int /*spp_pbl*/, MYNNCol /*rstoch_col*/,
                     const MYNNConstants& c, MYNNWorkspace& ws) noexcept
{
    using namespace closure;
    MYNNWorkspaceScope scope(ws);
    MYNNCol ql  = ws.get();
    MYNNCol pdk = ws.get();
    MYNNCol pdt = ws.get();
    MYNNCol pdq = ws.get();
    MYNNCol pdc = ws.get();
    MYNNCol dtl = ws.get();
    MYNNCol dqw = ws.get();
    MYNNCol dtv = ws.get();
    MYNNCol gm  = ws.get();
    MYNNCol gh  = ws.get();
    MYNNCol qkw = ws.get();
    MYNNCol vt  = ws.get();
    MYNNCol vq  = ws.get();

    // No clouds yet: ql, vt and vq are zero, as WRF sets them
    for (int k = 0; k <= nz; ++k) { ql(k) = vt(k) = vq(k) = Real(0.0); }

    const int kte = nz - 1;
    constexpr Real pmz = Real(1.), phh = Real(1.);
    constexpr Real flt = Real(0.), fltv = Real(0.), flq = Real(0.);
    constexpr Real twothirds = Real(2.)/Real(3.);

    mym_level2(nz, dz, u, v, thl, thetav, qw, ql, vt, vq, dtl, dqw, dtv, gm, gh, sm, sh, c);

    // Initial q^2 and mixing length
    el(0) = Real(0.0);
    if (initialize_qke) {
        qke(0) = Real(1.5)*(ust*ust)*std::pow(b1*pmz, Real(2.0)/Real(3.0));
        for (int k = 1; k <= kte; ++k) {
            qke(k) = qke(0)*amrex::max((ust*Real(700.) - zw(k))/(amrex::max(ust, Real(0.01))*Real(700.)), Real(0.01));
        }
    }

    Real phm = phh*b2/std::pow(b1*pmz, Real(1.0)/Real(3.0));
    tsq(0) = phm*((flt/ust)*(flt/ust));
    qsq(0) = phm*((flq/ust)*(flq/ust));
    cov(0) = phm*(flt/ust)*(flq/ust);

    for (int k = 1; k <= kte; ++k) {
        const Real vkz = c.karman*zw(k);
        el(k)  = vkz/(Real(1.0) + vkz/Real(100.0));
        tsq(k) = Real(0.0);
        qsq(k) = Real(0.0);
        cov(k) = Real(0.0);
    }

    constexpr int lmax = 5;
    for (int l = 1; l <= lmax; ++l) {
        mym_length(nz, xland, dz, dx, zw, rmo, flt, fltv, flq, vt, vq, u, v, qke, dtv, el,
                   zi, theta, qkw, psig_bl, cldfra_bl1d, mixlength, edmf_w1, edmf_a1, c, ws);

        for (int k = 1; k <= kte; ++k) {
            const Real elq = el(k)*qkw(k);
            pdk(k) = elq*(sm(k)*gm(k) + sh(k)*gh(k));
            pdt(k) = elq*sh(k)*(dtl(k)*dtl(k));
            pdq(k) = elq*sh(k)*(dqw(k)*dqw(k));
            pdc(k) = elq*sh(k)*dtl(k)*dqw(k);
        }

        const Real vkz = c.karman*Real(0.5)*dz(0);
        const Real elv = Real(0.5)*(el(1) + el(0))/vkz;
        if (initialize_qke) {
            const Real ust2 = amrex::max(ust, Real(0.02));
            qke(0) = Real(1.0)*(ust2*ust2)*std::pow(b1*pmz*elv, Real(2.0)/Real(3.0));
        }

        phm = phh*b2/std::pow(b1*pmz/(elv*elv), Real(1.0)/Real(3.0));
        tsq(0) = phm*((flt/ust)*(flt/ust));
        qsq(0) = phm*((flq/ust)*(flq/ust));
        cov(0) = phm*(flt/ust)*(flq/ust);

        for (int k = 1; k <= kte-1; ++k) {
            const Real b1l = b1*Real(0.25)*(el(k+1) + el(k));
            const Real tmpq = amrex::min(amrex::max(b1l*(pdk(k+1) + pdk(k)), Real(qkemin)), Real(125.));
            if (initialize_qke) {
                qke(k) = std::pow(tmpq, twothirds);
            }
            const Real b2l = (qke(k) <= Real(0.0)) ? Real(0.0) : b2*(b1l/b1)/std::sqrt(qke(k));
            tsq(k) = b2l*(pdt(k+1) + pdt(k));
            qsq(k) = b2l*(pdq(k+1) + pdq(k));
            cov(k) = b2l*(pdc(k+1) + pdc(k));
        }
    }

    if (initialize_qke) {
        qke(0)   = Real(0.5)*(qke(0) + qke(1));
        qke(kte) = qke(kte-1);
    }
    tsq(kte) = tsq(kte-1);
    qsq(kte) = qsq(kte-1);
    cov(kte) = cov(kte-1);
}

} // namespace mynnedmf

#endif
