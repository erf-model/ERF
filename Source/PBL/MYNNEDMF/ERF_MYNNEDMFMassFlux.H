#ifndef ERF_MYNNEDMF_MASSFLUX_H_
#define ERF_MYNNEDMF_MASSFLUX_H_

/**
 * Dynamic multi-plume (DMP) mass-flux scheme of MYNN-EDMF (WRF v4.6.1
 * phys/module_bl_mynn.F: DMP_mf; Olson et al. 2019, Neggers 2015).
 *
 * Differences from the Fortran, none of which changes a result beyond roundoff:
 *   - The plume arrays UP*(k, nup) are not stored.  A plume only reads its own values
 *     one level down, so each plume is marched with scalars and its contribution added
 *     to the fluxes (s_aw*) and plume averages (edmf_*) as it goes.  The fluxes are
 *     summed in the Fortran order (plume by plume at each level) and are bitwise
 *     equal; the plume averages take the flux-limiter adjustment after the sum over
 *     plumes instead of before (equal to roundoff).
 *   - Chemistry (mix_chem) and the unused inputs (ust, flqv, kpbl, sgm, the *_old
 *     cloud fields, the F_Q* flags) are left out; the debug printing is not ported.
 *   - spp_pbl: rstoch_col multiplies the entrainment as in WRF; pass an invalid column
 *     for zero.
 *   - env_subs (a compile-time .false. in WRF) is ported, but WRF divides the k = kts
 *     subsidence terms by rhoz(k) with k left at kte+1 by the previous loop, past the
 *     end of rhoz; that term uses rhoz(kts) here.  This path cannot be compared with
 *     WRF, where it is compiled out.
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MYNNEDMFUtils.H"

namespace mynnedmf {

/** Work columns DMP_mf holds at once */
constexpr int dmp_mf_nwork = 10;

/** Output columns of DMP_mf.  Face arrays (s_aw*) have nz+1 values; others nz. */
struct DMPMFOutput
{
    // plume-area-weighted plume properties (cells; edmf_a is the total plume area)
    MYNNCol edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc;
    // sum over plumes of rho*a*w*phi at faces (face k is the bottom of cell k)
    MYNNCol s_aw, s_awthl, s_awqt, s_awqv, s_awqc, s_awu, s_awv, s_awqke;
    MYNNCol s_awqnc, s_awqni, s_awqnwfa, s_awqnifa, s_awqnbca;
    // environmental subsidence and detrainment tendencies (zero unless env_subs)
    MYNNCol sub_thl, sub_sqv, sub_u, sub_v;
    MYNNCol det_thl, det_sqv, det_sqc, det_u, det_v;
};

/**
 * DMP mass flux for one column.
 *
 * @param[in]    momentum_opt, tke_opt, scalar_opt  bl_mynn_edmf_mom, _edmf_tke, _mixscalars
 * @param[inout] vt, vq    buoyancy coefficients, replaced where the plumes make cloud
 * @param[inout] qc_bl, cldfra_bl  subgrid cloud water and fraction, likewise
 * @param[out]   maxwidth  width of the largest plume (m)
 * @param[out]   ktop      highest cell a plume reaches, 0-based; -1 for none (WRF's KTOP - 1)
 * @param[out]   maxmf     largest a*w; negative if the plumes make no cloud
 * @param[out]   ztop      height of the bottom face of cell ktop (0 for none)
 */
AMREX_GPU_HOST_DEVICE inline
void dmp_mf (int nz, Real dt, MYNNCol zw, MYNNCol dz, MYNNCol p, MYNNCol rho,
             int momentum_opt, int tke_opt, int scalar_opt,
             MYNNCol u, MYNNCol v, MYNNCol w, MYNNCol th, MYNNCol thl, MYNNCol thv, MYNNCol tk,
             MYNNCol qt, MYNNCol qv, MYNNCol qc, MYNNCol qke,
             MYNNCol qnc, MYNNCol qni, MYNNCol qnwfa, MYNNCol qnifa, MYNNCol qnbca,
             MYNNCol exner, MYNNCol vt, MYNNCol vq,
             Real flt, Real fltv, Real flq,
             Real pblh, Real dx, Real landsea, Real ts,
             const DMPMFOutput& o,
             MYNNCol qc_bl, MYNNCol cldfra_bl,
             Real psig_shcu, MYNNCol rstoch_col,
             Real& maxwidth, int& ktop, Real& maxmf, Real& ztop,
             MYNNWorkspace& ws, const MYNNConstants& c) noexcept
{
    constexpr int nup = 8;
    constexpr Real Atot  = Real(0.10);   // maximum total fractional area of all updrafts
    constexpr Real lmax  = Real(1000.);  // diameter of largest plume
    constexpr Real lmin  = Real(300.);   // diameter of smallest plume
    constexpr Real dlmin = Real(0.);     // increase in the smallest diameter for large fltv
    constexpr Real dcut  = Real(1.2);    // max plume diameter relative to dx
    constexpr Real cf_thresh   = Real(0.5);   // only overwrite stratus CF less than this
    constexpr Real fluxportion = Real(0.75);
    constexpr Real Cdet   = Real(1.)/Real(45.);
    constexpr Real dzpmax = Real(300.);  // limit dz used in detrainment
    constexpr Real Csub   = Real(0.25);
    constexpr Real pgfac  = Real(0.00);
    constexpr Real onethird = Real(1.)/Real(3.);

    const int kts = 0;
    const int kte = nz - 1;
    const Real grav  = c.grav;
    const Real gtr   = c.gtr();
    const Real p608  = c.p608();
    const Real xlvcp = c.xlvcp();
    const Real tv0   = c.tv0();
    const bool water = (landsea - Real(1.5)) >= Real(0);

    MYNNWorkspaceScope scope(ws);
    MYNNCol envm_thl = ws.get();
    MYNNCol envm_sqv = ws.get();
    MYNNCol envm_sqc = ws.get();
    MYNNCol envm_u   = ws.get();
    MYNNCol envm_v   = ws.get();
    MYNNCol envi_a   = ws.get();
    MYNNCol envi_w   = ws.get();
    MYNNCol rhoz     = ws.get();
    MYNNCol dzi      = ws.get();
    MYNNCol edmf_th  = ws.get();

    for (int k = 0; k < nz; ++k) {
        o.edmf_a(k) = Real(0.); o.edmf_w(k) = Real(0.); o.edmf_qt(k) = Real(0.);
        o.edmf_thl(k) = Real(0.); o.edmf_ent(k) = Real(0.); o.edmf_qc(k) = Real(0.);
        o.sub_thl(k) = Real(0.); o.sub_sqv(k) = Real(0.); o.sub_u(k) = Real(0.); o.sub_v(k) = Real(0.);
        o.det_thl(k) = Real(0.); o.det_sqv(k) = Real(0.); o.det_sqc(k) = Real(0.);
        o.det_u(k) = Real(0.); o.det_v(k) = Real(0.);
    }
    for (int k = 0; k <= nz; ++k) {
        o.s_aw(k) = Real(0.); o.s_awthl(k) = Real(0.); o.s_awqt(k) = Real(0.);
        o.s_awqv(k) = Real(0.); o.s_awqc(k) = Real(0.); o.s_awu(k) = Real(0.);
        o.s_awv(k) = Real(0.); o.s_awqke(k) = Real(0.); o.s_awqnc(k) = Real(0.);
        o.s_awqni(k) = Real(0.); o.s_awqnwfa(k) = Real(0.); o.s_awqnifa(k) = Real(0.);
        o.s_awqnbca(k) = Real(0.);
    }

    Real nup2 = nup;  // set to zero if the activation criteria fail

    // Large resolved w deactivates the scheme; find cloud base and the cell below 50 m
    Real maxw = Real(0.0);
    Real cloud_base = Real(9000.0);
    int k50 = 0;
    for (int k = 0; k <= kte-1; ++k) {
        if (zw(k) > pblh + Real(500.)) { break; }
        Real wpbl = w(k);
        if (w(k) < Real(0.)) { wpbl = Real(2.)*w(k); }
        maxw = amrex::max(maxw, std::abs(wpbl));
        if (zw(k) <= Real(50.)) { k50 = k; }
        const Real qc_sgs = amrex::max(qc(k), qc_bl(k));
        if (qc_sgs > Real(1E-5) && (cldfra_bl(k) >= Real(0.5)) && cloud_base == Real(9000.0)) {
            cloud_base = Real(0.5)*(zw(k) + zw(k+1));
        }
    }
    maxw = amrex::max(Real(0.), maxw - Real(1.0));
    Real psig_w = amrex::max(Real(0.0), Real(1.0) - maxw);
    psig_w = amrex::min(psig_w, psig_shcu);

    Real fltv2 = fltv;
    if (psig_w == Real(0.0) && fltv > Real(0.0)) { fltv2 = Real(-1.)*fltv; }

    // Require a superadiabatic surface layer (WRF compares thv with ts*(1+p608*qv))
    bool superadiabatic = false;
    const Real hux = water ? Real(-0.001) : Real(-0.005);
    const Real tvs = ts*(Real(1.0) + p608*qv(kts));
    for (int k = 0; k <= amrex::max(0, k50 - 1); ++k) {
        const Real grad = (k == 0) ? (thv(k) - tvs)/(Real(0.5)*dz(k))
                                   : (thv(k) - thv(k-1))/(Real(0.5)*(dz(k) + dz(k-1)));
        if (grad < hux) {
            superadiabatic = true;
        } else {
            superadiabatic = false;
            break;
        }
    }

    // Plume widths
    maxwidth = amrex::min(dx*dcut, lmax);
    maxwidth = amrex::min(maxwidth, Real(1.1)*pblh);
    maxwidth = water ? amrex::min(maxwidth, Real(0.9)*cloud_base)
                     : amrex::min(maxwidth, Real(0.5)*cloud_base);
    const Real wspd_pbl = std::sqrt(amrex::max(u(kts)*u(kts) + v(kts)*v(kts), Real(0.01)));
    const Real width_flx = water
        ? amrex::max(amrex::min(Real(1000.)*(Real(0.6)*std::tanh((fltv - Real(0.007))/Real(0.02)) + Real(.5)), Real(1000.)), Real(0.))
        : amrex::max(amrex::min(Real(1000.)*(Real(0.6)*std::tanh((fltv - Real(0.040))/Real(0.04)) + Real(.5)), Real(1000.)), Real(0.));
    maxwidth = amrex::min(maxwidth, width_flx);
    Real minwidth = lmin;
    if (maxwidth >= (lmax - Real(1.0)) && fltv > Real(0.2)) {
        minwidth = lmin + dlmin*amrex::min((fltv - Real(0.2))/Real(0.3), Real(1.));
    }
    if (maxwidth <= minwidth) {  // deactivate MF component
        nup2 = 0;
        maxwidth = Real(0.0);
    }

    ktop  = -1;
    ztop  = Real(0.0);
    maxmf = Real(0.0);

    for (int k = kts; k <= kte-1; ++k) {
        rhoz(k) = (rho(k)*dz(k+1) + rho(k+1)*dz(k))/(dz(k+1) + dz(k));
    }
    rhoz(kte) = rho(kte);

    for (int k = 0; k < nz; ++k) {
        envm_thl(k) = thl(k);
        envm_sqv(k) = qv(k);
        envm_sqc(k) = qc(k);
        envm_u(k)   = u(k);
        envm_v(k)   = v(k);
    }

    if (fltv2 > Real(0.002) && (maxwidth > minwidth) && superadiabatic) {

        // Plume size spectrum: number density N = C l^d (Neggers 2015)
        constexpr Real d = Real(-1.9);
        const Real dl = (maxwidth - minwidth)/Real(nup - 1);
        Real cn = Real(0.);
        for (int i = 0; i < nup; ++i) {
            const Real l = minwidth + dl*Real(i);
            cn = cn + std::pow(l, d)*(l*l)/(dx*dx)*dl;  // sum fractional area of each plume
        }
        const Real C = Atot/cn;  // normalize to the total fraction Atot

        // Area reduced for small fluxes and high winds
        Real acfac = Real(.5)*std::tanh((fltv2 - Real(0.02))/Real(0.05)) + Real(.5);
        const Real ac_wsp = (wspd_pbl <= Real(10.)) ? Real(1.0)
                          : Real(1.0) - amrex::min((wspd_pbl - Real(10.0))/Real(15.), Real(1.0));
        acfac = acfac*ac_wsp;

        // Surface-layer scales and initial plume excesses
        constexpr Real z0 = Real(50.), pwmin = Real(0.1), pwmax = Real(0.4);
        const Real wstar  = amrex::max(Real(1.E-2), std::pow(gtr*fltv2*pblh, onethird));
        const Real qstar  = amrex::max(flq, Real(1.0E-5))/wstar;
        const Real thstar = flt/wstar;
        const Real csigma = Real(1.34);
        Real exc_fac;
        if (closure::env_subs) {
            exc_fac = Real(0.0);
        } else {
            exc_fac = water ? Real(0.58)*Real(4.0) : Real(0.58);
        }
        exc_fac = exc_fac*ac_wsp;

        const Real sigmaW  = csigma*wstar*std::pow(z0/pblh, onethird)*(Real(1) - Real(0.8)*z0/pblh);
        const Real sigmaQT = csigma*qstar*std::pow(z0/pblh, onethird);
        const Real sigmaTH = csigma*thstar*std::pow(z0/pblh, onethird);
        const Real wmin0 = amrex::min(sigmaW*pwmin, Real(0.1));
        const Real wmax0 = amrex::min(sigmaW*pwmax, Real(0.5));

        // Face-interpolated values at the top of the first cell
        auto face0 = [&] (MYNNCol f) {
            return (f(kts)*dz(kts+1) + f(kts+1)*dz(kts))/(dz(kts) + dz(kts+1));
        };

        const Real dxsa = Real(1.) - amrex::min(amrex::max((Real(12000.0) - dx)/(Real(12000.0) - Real(3000.0)), Real(0.)), Real(1.));

        Real dzp = Real(0.);  // persists across levels, as in WRF
        for (int i = 0; i < nup; ++i) {

            // Initial plume state at kts
            const Real l = minwidth + dl*Real(i);  // diameter of plume
            Real upa = C*std::pow(l, d)*l*l/(dx*dx)*dl;  // fractional area of plume
            upa = upa*acfac;
            Real upw   = wmin0 + Real(i+1)/Real(nup)*(wmax0 - wmin0);
            Real upu   = face0(u);
            Real upv   = face0(v);
            Real upqc  = Real(0.0);
            const Real exc_heat = exc_fac*upw*sigmaTH/sigmaW;
            Real upthl = face0(thl) + exc_heat;
            const Real exc_moist = exc_fac*upw*sigmaQT/sigmaW;
            Real upqt  = face0(qt) + exc_moist;
            Real upqke = face0(qke);
            Real upqnc = face0(qnc), upqni = face0(qni);
            Real upqnwfa = face0(qnwfa), upqnifa = face0(qnifa), upqnbca = face0(qnbca);
            Real ent = Real(0.001);

            // Add this plume's contribution at level k (the WRF sums after the loop)
            auto accumulate = [&] (int k) {
                o.s_aw(k+1)    += rhoz(k)*upa*upw*psig_w;
                o.s_awthl(k+1) += rhoz(k)*upa*upw*upthl*psig_w;
                o.s_awqt(k+1)  += rhoz(k)*upa*upw*upqt*psig_w;
                o.s_awqc(k+1)  += rhoz(k)*upa*upw*upqc*psig_w;
                if (momentum_opt > 0) {
                    o.s_awu(k+1) += rhoz(k)*upa*upw*upu*psig_w;
                    o.s_awv(k+1) += rhoz(k)*upa*upw*upv*psig_w;
                }
                if (tke_opt > 0) {
                    o.s_awqke(k+1) += rhoz(k)*upa*upw*upqke*psig_w;
                }
                if (scalar_opt > 0) {
                    o.s_awqnc(k+1)   += rhoz(k)*upa*upw*upqnc*psig_w;
                    o.s_awqni(k+1)   += rhoz(k)*upa*upw*upqni*psig_w;
                    o.s_awqnwfa(k+1) += rhoz(k)*upa*upw*upqnwfa*psig_w;
                    o.s_awqnifa(k+1) += rhoz(k)*upa*upw*upqnifa*psig_w;
                    o.s_awqnbca(k+1) += rhoz(k)*upa*upw*upqnbca*psig_w;
                }
                o.edmf_a(k)   += upa;
                o.edmf_w(k)   += upa*upw;
                o.edmf_qt(k)  += upa*upqt;
                o.edmf_thl(k) += upa*upthl;
                o.edmf_ent(k) += upa*ent;
                o.edmf_qc(k)  += upa*upqc;
            };
            accumulate(kts);

            Real qcn = Real(0.);
            int overshoot = 0;
            for (int k = kts+1; k <= kte-1; ++k) {
                // Entrainment rate
                const Real wmin = Real(0.3) + l*Real(0.0005);
                ent = Real(0.33)/(amrex::min(amrex::max(upw, wmin), Real(0.9))*l);
                ent = amrex::max(ent, Real(0.0003));
                if (zw(k) >= amrex::min(pblh + Real(1500.), Real(4000.))) {
                    ent = ent + (zw(k) - amrex::min(pblh + Real(1500.), Real(4000.)))*Real(5.0E-6);
                }
                ent = ent*(Real(1.0) - (rstoch_col.valid() ? rstoch_col(k) : Real(0.)));
                ent = amrex::min(ent, Real(0.9)/(zw(k+1) - zw(k)));

                const Real Uk   = (u(k)*dz(k+1) + u(k+1)*dz(k))/(dz(k+1) + dz(k));
                const Real Ukm1 = (u(k-1)*dz(k) + u(k)*dz(k-1))/(dz(k-1) + dz(k));
                const Real Vk   = (v(k)*dz(k+1) + v(k+1)*dz(k))/(dz(k+1) + dz(k));
                const Real Vkm1 = (v(k-1)*dz(k) + v(k)*dz(k-1))/(dz(k-1) + dz(k));

                // Entrain: mix the plume with the environment
                const Real EntExp = ent*(zw(k+1) - zw(k));
                const Real EntExm = EntExp*Real(0.3333);  // reduce entrainment for momentum
                const Real qtn  = upqt*(Real(1.) - EntExp) + qt(k)*EntExp;
                const Real thln = upthl*(Real(1.) - EntExp) + thl(k)*EntExp;
                const Real un   = upu*(Real(1.) - EntExm) + u(k)*EntExm + dxsa*pgfac*(Uk - Ukm1);
                const Real vn   = upv*(Real(1.) - EntExm) + v(k)*EntExm + dxsa*pgfac*(Vk - Vkm1);
                const Real qken = upqke*(Real(1.) - EntExp) + qke(k)*EntExp;
                const Real qncn = upqnc*(Real(1.) - EntExp) + qnc(k)*EntExp;
                const Real qnin = upqni*(Real(1.) - EntExp) + qni(k)*EntExp;
                const Real qnwfan = upqnwfa*(Real(1.) - EntExp) + qnwfa(k)*EntExp;
                const Real qnifan = upqnifa*(Real(1.) - EntExp) + qnifa(k)*EntExp;
                const Real qnbcan = upqnbca*(Real(1.) - EntExp) + qnbca(k)*EntExp;

                const Real qc_ent  = qcn;
                const Real qt_ent  = qtn;
                const Real thl_ent = thln;

                // Condensation and buoyancy at the top face of cell k
                const Real Pk = (p(k)*dz(k+1) + p(k+1)*dz(k))/(dz(k+1) + dz(k));
                Real thvn;
                condensation_edmf(qtn, thln, Pk, zw(k+1), thvn, qcn, c);

                const Real THVk   = (thv(k)*dz(k+1) + thv(k+1)*dz(k))/(dz(k+1) + dz(k));
                const Real THVkm1 = (thv(k-1)*dz(k) + thv(k)*dz(k-1))/(dz(k-1) + dz(k));

                const Real B = grav*(thvn/THVk - Real(1.0));
                const Real BCOEFF = (B > Real(0.)) ? Real(0.15) : Real(0.2);

                // Vertical velocity
                Real wn;
                if (upw < Real(0.2)) {
                    wn = upw + (Real(-2.)*ent*upw + BCOEFF*B/amrex::max(upw, Real(0.2)))*amrex::min(zw(k) - zw(k-1), Real(250.));
                } else {
                    wn = upw + (Real(-2.)*ent*upw + BCOEFF*B/upw)*amrex::min(zw(k) - zw(k-1), Real(250.));
                }
                // Limit the change in w
                const Real dwmax = amrex::min(Real(1.25)*(zw(k) - zw(k-1))/Real(200.), Real(2.0));
                if (wn > upw + dwmax) { wn = upw + dwmax; }
                if (wn < upw - dwmax) { wn = upw - dwmax; }
                wn = amrex::min(amrex::max(wn, Real(0.0)), Real(3.0));

                // A plume that does not leave the first level disables the scheme
                if (k == kts+1 && wn == Real(0.)) {
                    nup2 = 0;
                    break;
                }

                // Penetrated portion of the highest layer
                if (wn <= Real(0.0) && overshoot == 0) {
                    overshoot = 1;
                    if (THVk - THVkm1 > Real(0.0)) {
                        const Real bvf = std::sqrt(gtr*(THVk - THVkm1)/dz(k));
                        const Real Frz = upw/(bvf*dz(k));
                        dzp = dz(k)*amrex::max(amrex::min(Frz, Real(1.0)), Real(0.0));
                    }
                } else {
                    dzp = dz(k);
                }

                // Environmental modification by detrainment
                const Real aratio = amrex::min(upa/(Real(1.) - upa), Real(0.5));
                constexpr Real detturb = Real(0.00008);
                const Real oow = Real(-0.060)/amrex::max(Real(1.0), (Real(0.5)*(wn + upw)));
                const Real detrate   = amrex::min(amrex::max(oow*(wn - upw)/dz(k), detturb), Real(.0002));
                const Real detrateUV = amrex::min(amrex::max(oow*(wn - upw)/dz(k), detturb), Real(.0001));
                const Real dzd = amrex::min(dzp, dzpmax);
                envm_thl(k) = envm_thl(k) + (Real(0.5)*(thl_ent + upthl) - thl(k))*detrate*aratio*dzd;
                const Real qv_ent = Real(0.5)*(amrex::max(qt_ent - qc_ent, Real(0.)) + amrex::max(upqt - upqc, Real(0.)));
                envm_sqv(k) = envm_sqv(k) + (qv_ent - qv(k))*detrate*aratio*dzd;
                if (upqc > Real(1E-8)) {
                    const Real qc_grid = (qc(k) > Real(1E-6)) ? qc(k) : cldfra_bl(k)*qc_bl(k);
                    envm_sqc(k) = envm_sqc(k) + amrex::max(upa*Real(0.5)*(qcn + upqc) - qc_grid, Real(0.0))*detrate*aratio*dzd;
                }
                envm_u(k) = envm_u(k) + (Real(0.5)*(un + upu) - u(k))*detrateUV*aratio*dzd;
                envm_v(k) = envm_v(k) + (Real(0.5)*(vn + upv) - v(k))*detrateUV*aratio*dzd;

                if (wn > Real(0.)) {
                    upw = wn;  upthl = thln;  upqt = qtn;  upqc = qcn;
                    upu = un;  upv = vn;      upqke = qken;
                    upqnc = qncn; upqni = qnin;
                    upqnwfa = qnwfan; upqnifa = qnifan; upqnbca = qnbcan;
                    accumulate(k);
                    ktop = amrex::max(ktop, k);
                } else {
                    break;
                }
            }
        }
    } else {
        nup2 = Real(0.);
    }

    ktop = amrex::min(ktop, kte-1);
    ztop = (ktop < 0) ? Real(0.0) : zw(ktop);

    if (nup2 > Real(0)) {
        for (int k = kts; k <= kte-1; ++k) {
            o.s_awqv(k+1) = o.s_awqt(k+1) - o.s_awqc(k+1);
        }

        // Flux limiter: the plumes' heat flux out of the first face may not exceed a
        // portion of the surface flux
        Real flx1;
        if (o.s_aw(kts+1) != Real(0.)) {
            dzi(kts) = Real(0.5)*(dz(kts) + dz(kts+1));
            flx1 = amrex::max(o.s_aw(kts+1)*(th(kts) - th(kts+1))/dzi(kts), Real(1.0e-5));
        } else {
            flx1 = Real(0.0);
        }
        Real adjustment = Real(1.0);
        const Real flt2 = amrex::max(flt, Real(0.0));
        if (flx1 > fluxportion*flt2/dz(kts) && flx1 > Real(0.0)) {
            adjustment = fluxportion*flt2/dz(kts)/flx1;
            for (int k = 0; k <= nz; ++k) {
                o.s_aw(k)      *= adjustment;
                o.s_awthl(k)   *= adjustment;
                o.s_awqt(k)    *= adjustment;
                o.s_awqc(k)    *= adjustment;
                o.s_awqv(k)    *= adjustment;
                o.s_awqnc(k)   *= adjustment;
                o.s_awqni(k)   *= adjustment;
                o.s_awqnwfa(k) *= adjustment;
                o.s_awqnifa(k) *= adjustment;
                o.s_awqnbca(k) *= adjustment;
                if (momentum_opt > 0) {
                    o.s_awu(k) *= adjustment;
                    o.s_awv(k) *= adjustment;
                }
                if (tke_opt > 0) {
                    o.s_awqke(k) *= adjustment;
                }
            }
        }

        // Plume averages.  WRF applies the adjustment to each plume area before the sums;
        // apply it to every sum, since it is zero when flt <= 0 < fltv and the
        // unnormalized sums must then vanish too.
        for (int k = kts; k <= kte-1; ++k) {
            o.edmf_a(k)   *= adjustment;
            o.edmf_w(k)   *= adjustment;
            o.edmf_qt(k)  *= adjustment;
            o.edmf_thl(k) *= adjustment;
            o.edmf_ent(k) *= adjustment;
            o.edmf_qc(k)  *= adjustment;
            if (o.edmf_a(k) > Real(0.)) {
                o.edmf_w(k)   = o.edmf_w(k)/o.edmf_a(k);
                o.edmf_qt(k)  = o.edmf_qt(k)/o.edmf_a(k);
                o.edmf_thl(k) = o.edmf_thl(k)/o.edmf_a(k);
                o.edmf_ent(k) = o.edmf_ent(k)/o.edmf_a(k);
                o.edmf_qc(k)  = o.edmf_qc(k)/o.edmf_a(k);
                o.edmf_a(k)   = o.edmf_a(k)*psig_w;
                if (o.edmf_a(k)*o.edmf_w(k) > maxmf) { maxmf = o.edmf_a(k)*o.edmf_w(k); }
            }
        }

        if (closure::env_subs) {
            for (int k = kts+1; k <= kte-1; ++k) {
                envi_w(k) = onethird*(o.edmf_w(k-1) + o.edmf_w(k) + o.edmf_w(k+1));
                envi_a(k) = onethird*(o.edmf_a(k-1) + o.edmf_a(k) + o.edmf_a(k+1))*adjustment;
            }
            envi_w(kts)   = o.edmf_w(kts);
            envi_a(kts)   = o.edmf_a(kts);
            envi_w(kte)   = Real(0.0);
            envi_a(kte)   = o.edmf_a(kte);
            envi_w(kte+1) = Real(0.0);
            envi_a(kte+1) = o.edmf_a(kte);
            const Real sublim = (envi_w(kts) > Real(0.9)*dz(kts)/dt) ? Real(0.9)*dz(kts)/dt/envi_w(kts) : Real(1.0);
            for (int k = kts; k <= kte; ++k) {
                const Real temp = envi_a(k);
                envi_a(k) = Real(1.0) - temp;
                envi_w(k) = Csub*sublim*envi_w(k)*temp/(Real(1.) - temp);
            }
            // (WRF divides the kts terms by rhoz(kte+1), past the end of rhoz)
            dzi(kts) = Real(0.5)*(dz(kts) + dz(kts+1));
            o.sub_thl(kts) = Real(0.5)*envi_w(kts)*envi_a(kts)*
                             (rho(kts+1)*thl(kts+1) - rho(kts)*thl(kts))/dzi(kts)/rhoz(kts);
            o.sub_sqv(kts) = Real(0.5)*envi_w(kts)*envi_a(kts)*
                             (rho(kts+1)*qv(kts+1) - rho(kts)*qv(kts))/dzi(kts)/rhoz(kts);
            for (int k = kts+1; k <= kte-1; ++k) {
                dzi(k) = Real(0.5)*(dz(k) + dz(k+1));
                const Real fac = Real(0.5)*(envi_w(k) + envi_w(k-1))*Real(0.5)*(envi_a(k) + envi_a(k-1));
                o.sub_thl(k) = fac*(rho(k+1)*thl(k+1) - rho(k)*thl(k))/dzi(k)/rhoz(k);
                o.sub_sqv(k) = fac*(rho(k+1)*qv(k+1) - rho(k)*qv(k))/dzi(k)/rhoz(k);
            }
            for (int k = kts; k <= kte-1; ++k) {
                o.det_thl(k) = Cdet*(envm_thl(k) - thl(k))*envi_a(k)*psig_w;
                o.det_sqv(k) = Cdet*(envm_sqv(k) - qv(k))*envi_a(k)*psig_w;
                o.det_sqc(k) = Cdet*(envm_sqc(k) - qc(k))*envi_a(k)*psig_w;
            }
            if (momentum_opt > 0) {
                o.sub_u(kts) = Real(0.5)*envi_w(kts)*envi_a(kts)*
                               (rho(kts+1)*u(kts+1) - rho(kts)*u(kts))/dzi(kts)/rhoz(kts);
                o.sub_v(kts) = Real(0.5)*envi_w(kts)*envi_a(kts)*
                               (rho(kts+1)*v(kts+1) - rho(kts)*v(kts))/dzi(kts)/rhoz(kts);
                for (int k = kts+1; k <= kte-1; ++k) {
                    const Real fac = Real(0.5)*(envi_w(k) + envi_w(k-1))*Real(0.5)*(envi_a(k) + envi_a(k-1));
                    o.sub_u(k) = fac*(rho(k+1)*u(k+1) - rho(k)*u(k))/dzi(k)/rhoz(k);
                    o.sub_v(k) = fac*(rho(k+1)*v(k+1) - rho(k)*v(k))/dzi(k)/rhoz(k);
                }
                for (int k = kts; k <= kte-1; ++k) {
                    o.det_u(k) = Cdet*(envm_u(k) - u(k))*envi_a(k)*psig_w;
                    o.det_v(k) = Cdet*(envm_v(k) - v(k))*envi_a(k)*psig_w;
                }
            }
        }

        for (int k = kts; k <= kte-1; ++k) {
            const Real exneri = (exner(k)*dz(k+1) + exner(k+1)*dz(k))/(dz(k+1) + dz(k));
            edmf_th(k) = o.edmf_thl(k) + xlvcp/exneri*o.edmf_qc(k);
            dzi(k) = Real(0.5)*(dz(k) + dz(k+1));
        }

        // Subgrid cloud from the plumes where the stratus fraction is small
        for (int k = kts+1; k <= kte-2; ++k) {
            if (k > ktop) { break; }
            if (Real(0.5)*(o.edmf_qc(k) + o.edmf_qc(k-1)) > Real(0.0) && (cldfra_bl(k) < cf_thresh)) {
                const Real Aup = (o.edmf_a(k)*dzi(k-1) + o.edmf_a(k-1)*dzi(k))/(dzi(k-1) + dzi(k));
                const Real QTp = (o.edmf_qt(k)*dzi(k-1) + o.edmf_qt(k-1)*dzi(k))/(dzi(k-1) + dzi(k));
                Real QCp;
                if (o.edmf_qc(k) > Real(0.0) && o.edmf_qc(k-1) > Real(0.0)) {
                    QCp = (o.edmf_qc(k)*dzi(k-1) + o.edmf_qc(k-1)*dzi(k))/(dzi(k-1) + dzi(k));
                } else {
                    QCp = amrex::max(o.edmf_qc(k), o.edmf_qc(k-1));
                }

                const Real xl      = xl_blend(tk(k), c);
                const Real qsat_tk = qsat_blend(tk(k), p(k), c);
                const Real rsl = xl*qsat_tk/(c.r_v*std::pow(tk(k), Real(2)));  // slope of C-C curve
                const Real cpm = c.cp + qt(k)*c.cpv;
                const Real a   = Real(1.)/(Real(1.) + xl*rsl/cpm);
                const Real b9  = a*rsl;
                const Real q2p = xlvcp/exner(k);
                const Real pt  = thl(k) + q2p*QCp*Aup;  // potential temp (env + plume)
                const Real bb  = b9*tk(k)/pt;
                const Real qww   = Real(1.) + Real(0.61)*qt(k);
                const Real alpha = Real(0.61)*pt;
                const Real beta  = pt*xl/(tk(k)*c.cp) - Real(1.61)*pt;

                Real sigq = Real(10.)*Aup*(QTp - qt(k));
                sigq = amrex::max(sigq, qsat_tk*Real(0.02));
                sigq = amrex::min(sigq, qsat_tk*Real(0.25));
                const Real qmq = a*(qt(k) - qsat_tk);  // saturation deficit/excess
                Real Q1 = qmq/sigq;

                Real mf_cf = amrex::min(amrex::max(Real(0.5) + Real(0.36)*std::atan(Real(1.55)*Q1), Real(0.01)), Real(0.6));
                mf_cf = amrex::max(mf_cf, (water ? Real(1.2) : Real(1.8))*Aup);
                mf_cf = amrex::min(mf_cf, Real(5.0)*Aup);

                if (QCp*Aup > Real(5e-5)) {
                    qc_bl(k) = Real(1.86)*(QCp*Aup) - Real(2.2e-5);
                } else {
                    qc_bl(k) = Real(1.18)*(QCp*Aup);
                }
                cldfra_bl(k) = mf_cf;

                // Buoyancy coefficients with the non-Gaussian factor Fng
                Q1 = amrex::max(Q1, Real(-2.25));
                Real Fng;
                if (Q1 >= Real(1.0)) {
                    Fng = Real(1.0);
                } else if (Q1 >= Real(-1.7) && Q1 < Real(1.0)) {
                    Fng = std::exp(Real(-0.4)*(Q1 - Real(1.0)));
                } else if (Q1 >= Real(-2.5) && Q1 < Real(-1.7)) {
                    Fng = Real(3.0) + std::exp(Real(-3.8)*(Q1 + Real(1.7)));
                } else {
                    Fng = amrex::min(Real(23.9) + std::exp(Real(-1.6)*(Q1 + Real(2.5))), Real(60.));
                }
                vt(k) = qww - (Real(1.5)*Aup)*beta*bb*Fng - Real(1.);
                vq(k) = alpha + (Real(1.5)*Aup)*beta*a*Fng - tv0;
            }
        }
    } else {
        // Plumes that ran before the scheme was disabled leave no trace
        for (int k = 0; k < nz; ++k) {
            o.edmf_a(k) = Real(0.); o.edmf_w(k) = Real(0.); o.edmf_qt(k) = Real(0.);
            o.edmf_thl(k) = Real(0.); o.edmf_ent(k) = Real(0.); o.edmf_qc(k) = Real(0.);
        }
        for (int k = 0; k <= nz; ++k) {
            o.s_aw(k) = Real(0.); o.s_awthl(k) = Real(0.); o.s_awqt(k) = Real(0.);
            o.s_awqv(k) = Real(0.); o.s_awqc(k) = Real(0.); o.s_awu(k) = Real(0.);
            o.s_awv(k) = Real(0.); o.s_awqke(k) = Real(0.); o.s_awqnc(k) = Real(0.);
            o.s_awqni(k) = Real(0.); o.s_awqnwfa(k) = Real(0.); o.s_awqnifa(k) = Real(0.);
            o.s_awqnbca(k) = Real(0.);
        }
    }

    if (ktop >= 0) {
        Real maxqc = o.edmf_qc(0);
        for (int k = 1; k <= ktop; ++k) { maxqc = amrex::max(maxqc, o.edmf_qc(k)); }
        if (maxqc < Real(1.E-8)) { maxmf = Real(-1.0)*maxmf; }
    }
}

} // namespace mynnedmf

#endif
