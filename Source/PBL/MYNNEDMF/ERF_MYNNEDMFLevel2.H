#ifndef ERF_MYNNEDMF_LEVEL2_H_
#define ERF_MYNNEDMF_LEVEL2_H_

/**
 * PBL height and the level-2 stability functions of MYNN-EDMF (WRF v4.6.1
 * phys/module_bl_mynn.F: GET_PBLH, mym_level2).
 */

#include "ERF_MYNNEDMFColumn.H"

namespace mynnedmf {

/**
 * Hybrid theta_v / TKE PBL height (Nielsen-Gammon et al. 2008).
 *
 * @param[out] zi    PBL height (m above ground)
 * @param[out] kzi   highest cell whose bottom face is below zi (0-based; WRF's KPBL - 1)
 * @param[in]  thetav, qke, dz  cell values; zw face heights (0..nz)
 * @param[in]  landsea  1 for land, 2 for water (WRF xland)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void get_pblh (int nz, Real& zi, int& kzi,
               MYNNCol thetav, MYNNCol qke, MYNNCol zw, MYNNCol dz, Real landsea) noexcept
{
    constexpr Real sbl_lim  = Real(200.);  // upper limit of stable BL height (m)
    constexpr Real sbl_damp = Real(400.);  // transition length for blending (m)

    const int kte = nz - 1;

    kzi = 1;

    // Minimum theta_v in the lowest 200 m.  (WRF does not bound this search; it would
    // read past the column for a domain 200 m deep or less.)
    Real minthv = Real(9.E9);
    for (int k = 1; k <= kte && zw(k) <= Real(200.); ++k) {
        if (minthv > thetav(k)) { minthv = thetav(k); }
    }

    // Theta_v-based height: first level exceeding minthv + delt_thv
    const Real delt_thv = (landsea - Real(1.5) >= Real(0)) ? Real(1.0) : Real(1.25);
    zi = Real(0.);
    for (int k = 1; k <= kte-1; ++k) {
        if (thetav(k) >= (minthv + delt_thv)) {
            zi = zw(k) - dz(k-1)*
                 amrex::min((thetav(k) - (minthv + delt_thv))/
                            amrex::max(thetav(k) - thetav(k-1), Real(1E-6)), Real(1.0));
        }
        if (k == kte-1) { zi = zw(1); }  // exit safeguard
        if (zi != Real(0.0)) { break; }
    }

    // TKE-based height: first level where TKE falls below TKEeps
    const Real maxqke = amrex::max(qke(0), Real(0.));
    Real tkeeps = maxqke/Real(40.);
    tkeeps = amrex::max(tkeeps, Real(0.02));
    Real pblh_tke = Real(0.);
    for (int k = 1; k <= kte-1; ++k) {
        const Real qtke   = amrex::max(qke(k)/Real(2.), Real(0.));
        const Real qtkem1 = amrex::max(qke(k-1)/Real(2.), Real(0.));
        if (qtke <= tkeeps) {
            pblh_tke = zw(k) - dz(k-1)*
                       amrex::min((tkeeps - qtke)/amrex::max(qtkem1 - qtke, Real(1E-6)), Real(1.0));
            pblh_tke = amrex::max(pblh_tke, zw(1));
        }
        if (k == kte-1) { pblh_tke = zw(1); }  // exit safeguard
        if (pblh_tke != Real(0.)) { break; }
    }

    // Limit the TKE-based height to within 350 m of the theta_v-based one
    pblh_tke = amrex::min(pblh_tke, zi + Real(350.));
    pblh_tke = amrex::max(pblh_tke, amrex::max(zi - Real(350.), Real(10.)));

    // Blend: TKE-based for shallow (stable) layers, theta_v-based for deep ones
    const Real wt = Real(.5)*std::tanh((zi - sbl_lim)/sbl_damp) + Real(.5);
    if (maxqke > Real(0.05)) {
        zi = pblh_tke*(Real(1.) - wt) + zi*wt;
    }

    for (int k = 1; k <= kte-1; ++k) {
        if (zw(k) >= zi) {
            kzi = k - 1;
            break;
        }
    }
}

/**
 * Level-2 gradients and stability functions on the interior faces k = 1..nz-1
 * (between cells k-1 and k), with the Canuto/Kitamura modification (CKmod = 1).
 *
 * @param[out] dtl, dqw, dtv  vertical gradients of thl, qw and theta_v
 * @param[out] gm, gh         shear (S^2) and buoyancy (-g/T0 dtheta_v/dz) parameters
 * @param[out] sm, sh         level-2 stability functions
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mym_level2 (int nz, MYNNCol dz,
                 MYNNCol u, MYNNCol v, MYNNCol thl, MYNNCol /*thetav*/, MYNNCol qw,
                 MYNNCol /*ql*/, MYNNCol vt, MYNNCol vq,
                 MYNNCol dtl, MYNNCol dqw, MYNNCol dtv, MYNNCol gm, MYNNCol gh,
                 MYNNCol sm, MYNNCol sh, const MYNNConstants& c) noexcept
{
    using namespace closure;
    const Real tv0 = c.tv0();
    const Real gtr = c.gtr();

    for (int k = 1; k < nz; ++k) {
        const Real dzk = Real(0.5)*(dz(k) + dz(k-1));
        const Real afk = dz(k)/(dz(k) + dz(k-1));
        const Real abk = Real(1.0) - afk;
        Real duz = std::pow(u(k) - u(k-1), Real(2)) + std::pow(v(k) - v(k-1), Real(2));
        duz = duz/std::pow(dzk, Real(2));
        const Real dtz = (thl(k) - thl(k-1))/dzk;
        const Real dqz = (qw(k) - qw(k-1))/dzk;

        const Real vtt = Real(1.0) + vt(k)*abk + vt(k-1)*afk;  // beta-theta in NN09, Eq. 39
        const Real vqq = tv0 + vq(k)*abk + vq(k-1)*afk;        // beta-q
        const Real dtq = vtt*dtz + vqq*dqz;

        dtl(k) = dtz;
        dqw(k) = dqz;
        dtv(k) = dtq;
        gm(k)  = duz;
        gh(k)  = -dtq*gtr;

        // Gradient Richardson number
        const Real ri = -gh(k)/amrex::max(duz, Real(1.0e-10));

        // Canuto/Kitamura: a2 reduced in stable conditions
        const Real a2fac = (ckmod == Real(1)) ? Real(1.)/(Real(1.) + amrex::max(ri, Real(0.0))) : Real(1.);

        const Real rfc = g1/(g1 + g2);
        const Real f1  = b1*(g1 - c1) + Real(3.0)*a2*a2fac*(Real(1.0) - c2)*(Real(1.0) - c5)
                       + Real(2.0)*a1*(Real(3.0) - Real(2.0)*c2);
        const Real f2  = b1*(g1 + g2) - Real(3.0)*a1*(Real(1.0) - c2);
        const Real rf1 = b1*(g1 - c1)/f1;
        const Real rf2 = b1*g1/f2;
        const Real smc = a1/(a2*a2fac)*f1/f2;
        const Real shc = Real(3.0)*(a2*a2fac)*(g1 + g2);

        const Real ri1 = Real(0.5)/smc;
        const Real ri2 = rf1*smc;
        const Real ri3 = Real(4.0)*rf2*smc - Real(2.0)*ri2;
        const Real ri4 = ri2*ri2;

        // Flux Richardson number
        const Real rf = amrex::min(ri1*(ri + ri2 - std::sqrt(ri*ri - ri3*ri + ri4)), rfc);

        sh(k) = shc*(rfc - rf)/(Real(1.0) - rf);
        sm(k) = smc*(rf1 - rf)/(rf2 - rf)*sh(k);
    }
}

} // namespace mynnedmf

#endif
