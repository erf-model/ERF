#ifndef ERF_MYNNEDMF_TENDENCIES_H_
#define ERF_MYNNEDMF_TENDENCIES_H_

/**
 * Implicit vertical mixing of MYNN-EDMF: eddy diffusion plus the mass-flux, subsidence
 * and detrainment terms, solved column by column, returning tendencies (WRF v4.6.1
 * phys/module_bl_mynn.F: mynn_tendencies, moisture_check).
 *
 * Index convention as in ERF_MYNNEDMFColumn.H: Fortran k -> k-1.  Cell arrays use
 * 0..nz-1; the face arrays (dfm, dfh, s_aw*, sd_aw*) hold the value on the bottom face
 * of cell k at index k, with the top face at nz for s_aw* and sd_aw*.
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MYNNEDMFUtils.H"

namespace mynnedmf {

/** Column profiles for mynn_tendencies.  thl is updated in place (inout in WRF). */
struct MYNNTendColumns
{
    MYNNCol dz, rho, p, exner;
    MYNNCol u, v, th, tk, qv;                // qv: water vapor mixing ratio
    MYNNCol qnc, qni;                        // number concentrations
    MYNNCol thl, sqv, sqc, sqi, sqs, sqw;    // specific contents; thl inout
    MYNNCol qnwfa, qnifa, qnbca, ozone;
    MYNNCol tcd, qcd;                        // countergradient (top-down) terms
    MYNNCol dfm, dfh;                        // K/dz on faces (dfh: scalars)
    MYNNCol diss_heat;                       // dissipative heating (K/s)
};

/** Lowest-level boundary values (kinematic fluxes, WRF's naming) */
struct MYNNTendSurface
{
    Real psfc = 0, ust = 0, flt = 0, flq = 0, flqv = 0, flqc = 0, wspd = 0;
    Real uoce = 0, voce = 0;                 // ocean surface currents
};

/** Updraft (s_*) and downdraft (sd_*) face fluxes, subsidence (sub_*) and detrainment (det_*) */
struct MYNNTendMassFlux
{
    MYNNCol s_aw, s_awthl, s_awqt, s_awqv, s_awqc, s_awu, s_awv;
    MYNNCol s_awqnc, s_awqni, s_awqnwfa, s_awqnifa, s_awqnbca;
    MYNNCol sd_aw, sd_awthl, sd_awqt, sd_awqv, sd_awqc, sd_awu, sd_awv;
    MYNNCol sub_thl, sub_sqv, sub_u, sub_v;
    MYNNCol det_thl, det_sqv, det_sqc, det_u, det_v;
};

/** Which species the host model carries (WRF FLAG_*) */
struct MYNNTendFlags
{
    bool qc = true, qi = false, qnc = false, qni = false, qs = false;
    bool qnwfa = false, qnifa = false, qnbca = false, ozone = false;
};

/**
 * Output tendencies (per second) and, optionally (an invalid MYNNCol is not computed), the
 * kinematic vertical fluxes the solve applied, on faces 0..nz-1 (face k below cell k; face
 * 0 the surface): uw, vw (m2/s2), wthl (K m/s) and wqv (m/s, of the specific content; of
 * total water with mixqt > 0).  Eddy diffusion, updraft and downdraft transport are summed,
 * so that for k < nz-1
 *     rho(k) dz(k) (phi_new(k) - phi(k))/delt = -(rho_f(k+1) F(k+1) - rho_f(k) F(k)) + sources,
 * with rho_f the face density of the solve (the surface density at face 0) and the sources
 * the countergradient, dissipative heating, subsidence and detrainment terms.
 */
struct MYNNTendOutput
{
    MYNNCol du, dv, dth, dqv, dqc, dqi, dqs, dqnc, dqni, dqnwfa, dqnifa, dqnbca, dozone;
    MYNNCol uw, vw, wthl, wqv;
};

/** Work columns needed by mynn_tendencies, including tridiag2 */
constexpr int mynn_tendencies_nwork = 23;

/**
 * Remove negative moisture, from the top down, borrowing vapor from the level below and
 * finally from the whole column (moisture_check).  qv, qc, qi, qs and th are updated
 * and the corresponding tendencies adjusted.  dp: layer pressure thickness.
 */
AMREX_GPU_HOST_DEVICE inline
void moisture_check (int nz, Real delt, MYNNCol dp, MYNNCol exner,
                     MYNNCol qv, MYNNCol qc, MYNNCol qi, MYNNCol qs, MYNNCol th,
                     MYNNCol dqv, MYNNCol dqc, MYNNCol dqi, MYNNCol dqs, MYNNCol dth,
                     const MYNNConstants& c) noexcept
{
    constexpr Real qvmin = Real(1e-20), qcmin = Real(0.0), qimin = Real(0.0);
    const Real xlvcp = c.xlvcp();
    const Real xlscp = c.xlscp();

    Real dqv2 = Real(0.0);
    for (int k = nz-1; k >= 0; --k) {  // from the top to the surface
        const Real dqc2 = amrex::max(Real(0.0), qcmin - qc(k));  // qc deficit (>=0)
        const Real dqi2 = amrex::max(Real(0.0), qimin - qi(k));  // qi deficit (>=0)
        const Real dqs2 = amrex::max(Real(0.0), qimin - qs(k));  // qs deficit (>=0)

        // fix tendencies
        dqc(k) = dqc(k) + dqc2/delt;
        dqi(k) = dqi(k) + dqi2/delt;
        dqs(k) = dqs(k) + dqs2/delt;
        dqv(k) = dqv(k) - (dqc2 + dqi2 + dqs2)/delt;
        dth(k) = dth(k) + xlvcp/exner(k)*(dqc2/delt) + xlscp/exner(k)*((dqi2 + dqs2)/delt);
        // update species
        qc(k) = qc(k) + dqc2;
        qi(k) = qi(k) + dqi2;
        qs(k) = qs(k) + dqs2;
        qv(k) = qv(k) - dqc2 - dqi2 - dqs2;
        th(k) = th(k) + xlvcp/exner(k)*dqc2 + xlscp/exner(k)*(dqi2 + dqs2);

        // then fix qv, borrowing from the level below
        dqv2   = amrex::max(Real(0.0), qvmin - qv(k));  // qv deficit (>=0)
        dqv(k) = dqv(k) + dqv2/delt;
        qv(k)  = qv(k) + dqv2;
        if (k != 0) {
            qv(k-1)  = qv(k-1)  - dqv2*dp(k)/dp(k-1);
            dqv(k-1) = dqv(k-1) - dqv2*dp(k)/dp(k-1)/delt;
        }
        qv(k) = amrex::max(qv(k), qvmin);
        qc(k) = amrex::max(qc(k), qcmin);
        qi(k) = amrex::max(qi(k), qimin);
        qs(k) = amrex::max(qs(k), qimin);
    }

    // Deficit left at the lowest level: take it from the whole column
    if (dqv2 > Real(1.e-20)) {
        Real sum = Real(0.0);
        for (int k = 0; k < nz; ++k) {
            if (qv(k) > Real(2.0)*qvmin) { sum = sum + qv(k)*dp(k); }
        }
        const Real aa = dqv2*dp(0)/amrex::max(Real(1.e-20), sum);
        if (aa < Real(0.5)) {
            for (int k = 0; k < nz; ++k) {
                if (qv(k) > Real(2.0)*qvmin) {
                    const Real dum = aa*qv(k);
                    qv(k)  = qv(k) - dum;
                    dqv(k) = dqv(k) - dum/delt;
                }
            }
        }
        // else: the column is too dry to fix
    }
}

namespace detail {

/**
 * Implicit diffusion of one scalar phi into phi2, with optional updraft (s_aw, s_awphi),
 * downdraft (sd_aw, sd_awphi) terms, a lowest-level flux term dtz*rhosfc*flux/rho, and
 * per-level sources src0, ex1..ex3 (times delt).  An invalid MYNNCol drops its term;
 * the terms are summed in the order WRF writes them, so dropping a term is the same
 * as WRF's version without it.
 */
AMREX_GPU_HOST_DEVICE inline
void tend_solve_scalar (int nz, Real delt, MYNNCol phi, MYNNCol phi2,
                        MYNNCol dtz, MYNNCol khdz, MYNNCol rhoinv,
                        MYNNCol s_aw, MYNNCol s_awphi, MYNNCol sd_aw, MYNNCol sd_awphi,
                        bool sfc, Real rhosfc, Real flux,
                        MYNNCol src0, MYNNCol ex1, MYNNCol ex2, MYNNCol ex3,
                        MYNNCol a, MYNNCol b, MYNNCol cc, MYNNCol d, MYNNWorkspace& ws) noexcept
{
    const int kte = nz - 1;
    const bool up = s_aw.valid();
    const bool dn = sd_aw.valid();

    int k = 0;
    a(k) = -dtz(k)*khdz(k)*rhoinv(k);
    b(k) = Real(1.) + dtz(k)*(khdz(k+1) + khdz(k))*rhoinv(k);
    cc(k) = -dtz(k)*khdz(k+1)*rhoinv(k);
    if (up) {
        b(k)  = b(k)  - Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k+1);
        cc(k) = cc(k) - Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k+1);
    }
    if (dn) {
        b(k)  = b(k)  - Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k+1);
        cc(k) = cc(k) - Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k+1);
    }
    d(k) = phi(k);
    if (sfc)            { d(k) = d(k) + dtz(k)*rhosfc*flux*rhoinv(k); }
    if (src0.valid())   { d(k) = d(k) + src0(k)*delt; }
    if (up)             { d(k) = d(k) - dtz(k)*rhoinv(k)*s_awphi(k+1); }
    if (dn)             { d(k) = d(k) - dtz(k)*rhoinv(k)*sd_awphi(k+1); }
    if (ex1.valid())    { d(k) = d(k) + ex1(k)*delt; }
    if (ex2.valid())    { d(k) = d(k) + ex2(k)*delt; }
    if (ex3.valid())    { d(k) = d(k) + ex3(k)*delt; }

    for (k = 1; k <= kte-1; ++k) {
        a(k) = -dtz(k)*khdz(k)*rhoinv(k);
        b(k) = Real(1.) + dtz(k)*(khdz(k) + khdz(k+1))*rhoinv(k);
        cc(k) = -dtz(k)*khdz(k+1)*rhoinv(k);
        if (up) {
            a(k)  = a(k)  + Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k);
            b(k)  = b(k)  + Real(0.5)*dtz(k)*rhoinv(k)*(s_aw(k) - s_aw(k+1));
            cc(k) = cc(k) - Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k+1);
        }
        if (dn) {
            a(k)  = a(k)  + Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k);
            b(k)  = b(k)  + Real(0.5)*dtz(k)*rhoinv(k)*(sd_aw(k) - sd_aw(k+1));
            cc(k) = cc(k) - Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k+1);
        }
        d(k) = phi(k);
        if (src0.valid()) { d(k) = d(k) + src0(k)*delt; }
        if (up)           { d(k) = d(k) + dtz(k)*rhoinv(k)*(s_awphi(k) - s_awphi(k+1)); }
        if (dn)           { d(k) = d(k) + dtz(k)*rhoinv(k)*(sd_awphi(k) - sd_awphi(k+1)); }
        if (ex1.valid())  { d(k) = d(k) + ex1(k)*delt; }
        if (ex2.valid())  { d(k) = d(k) + ex2(k)*delt; }
        if (ex3.valid())  { d(k) = d(k) + ex3(k)*delt; }
    }

    // prescribed value at the top
    a(kte) = Real(0.);
    b(kte) = Real(1.);
    cc(kte) = Real(0.);
    d(kte) = phi(kte);

    tridiag2(nz, a, b, cc, d, phi2, ws);
}

/** Implicit diffusion of one momentum component, with surface drag and ocean current */
AMREX_GPU_HOST_DEVICE inline
void tend_solve_momentum (int nz, Real delt, MYNNCol phi, MYNNCol phi2,
                          MYNNCol dtz, MYNNCol kmdz, MYNNCol rhoinv,
                          MYNNCol s_aw, MYNNCol s_awphi, MYNNCol sd_aw, MYNNCol sd_awphi,
                          MYNNCol sub, MYNNCol det, Real onoff,
                          Real rhosfc, Real ust, Real wspd, Real ocean,
                          MYNNCol a, MYNNCol b, MYNNCol cc, MYNNCol d, MYNNWorkspace& ws) noexcept
{
    const int kte = nz - 1;
    int k = 0;
    a(k) = -dtz(k)*kmdz(k)*rhoinv(k);
    b(k) = Real(1.) + dtz(k)*(kmdz(k+1) + rhosfc*(ust*ust)/wspd)*rhoinv(k)
         - Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k+1)*onoff
         - Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k+1)*onoff;
    cc(k) = -dtz(k)*kmdz(k+1)*rhoinv(k)
          - Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k+1)*onoff
          - Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k+1)*onoff;
    d(k) = phi(k) + dtz(k)*ocean*(ust*ust)/wspd
         - dtz(k)*rhoinv(k)*s_awphi(k+1)*onoff
         + dtz(k)*rhoinv(k)*sd_awphi(k+1)*onoff
         + sub(k)*delt + det(k)*delt;

    for (k = 1; k <= kte-1; ++k) {
        a(k) = -dtz(k)*kmdz(k)*rhoinv(k)
             + Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k)*onoff
             + Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k)*onoff;
        b(k) = Real(1.) + dtz(k)*(kmdz(k) + kmdz(k+1))*rhoinv(k)
             + Real(0.5)*dtz(k)*rhoinv(k)*(s_aw(k) - s_aw(k+1))*onoff
             + Real(0.5)*dtz(k)*rhoinv(k)*(sd_aw(k) - sd_aw(k+1))*onoff;
        cc(k) = -dtz(k)*kmdz(k+1)*rhoinv(k)
              - Real(0.5)*dtz(k)*rhoinv(k)*s_aw(k+1)*onoff
              - Real(0.5)*dtz(k)*rhoinv(k)*sd_aw(k+1)*onoff;
        d(k) = phi(k) + dtz(k)*rhoinv(k)*(s_awphi(k) - s_awphi(k+1))*onoff
             - dtz(k)*rhoinv(k)*(sd_awphi(k) - sd_awphi(k+1))*onoff
             + sub(k)*delt + det(k)*delt;
    }

    a(kte) = Real(0);
    b(kte) = Real(1.);
    cc(kte) = Real(0.);
    d(kte) = phi(kte);

    tridiag2(nz, a, b, cc, d, phi2, ws);
}

/**
 * Kinematic flux on the faces 1..nz-1 of a field solved by tend_solve_scalar or
 * tend_solve_momentum, from its new values phi2: the eddy diffusion with the solve's
 * rho K/dz (kdz) plus the updraft and downdraft terms, divided by the face density.
 * mfon scales the plume terms (edmf_mom for momentum); dnsign is the sign the downdraft
 * flux sd_awphi enters with (+1 in the scalar solves, -1 in the momentum solves, as WRF
 * writes them).  An invalid s_aw or sd_aw drops its term.
 */
AMREX_GPU_HOST_DEVICE inline
void tend_face_flux (int nz, MYNNCol phi2, MYNNCol kdz, MYNNCol rhoz,
                     MYNNCol s_aw, MYNNCol s_awphi, MYNNCol sd_aw, MYNNCol sd_awphi,
                     Real mfon, Real dnsign, MYNNCol flux) noexcept
{
    for (int k = 1; k < nz; ++k) {
        const Real phif = Real(0.5)*(phi2(k-1) + phi2(k));
        Real f = -kdz(k)*(phi2(k) - phi2(k-1));
        if (s_aw.valid())  { f = f + mfon*(s_awphi(k) - s_aw(k)*phif); }
        if (sd_aw.valid()) { f = f + mfon*(dnsign*sd_awphi(k) - sd_aw(k)*phif); }
        flux(k) = f/rhoz(k);
    }
}

} // namespace detail

/**
 * Implicit vertical mixing of momentum, thl, moisture and the optional species
 * (mynn_tendencies).  Snow mixing is disabled, as in WRF (dqs only carries the
 * moisture_check correction).  Cloud species are mixed when opt.cloudmix > 0;
 * opt.mixqt > 0 mixes total water and re-partitions it by saturation adjustment.
 *
 * Reproduced WRF quirks: the surface density is psfc/(r_d*(tk + p608*qv)); qcd is
 * added to both qc and qv; thl comes back updated by moisture_check, and dth is then
 * recomputed from it, so moisture_check's own dth correction is overwritten.
 */
AMREX_GPU_HOST_DEVICE inline
void mynn_tendencies (int nz, Real delt,
                      const MYNNTendColumns& col, const MYNNTendSurface& sfc,
                      const MYNNTendMassFlux& mf, const MYNNTendFlags& flag,
                      const MYNNOptions& opt, const MYNNTendOutput& out,
                      MYNNWorkspace& ws, const MYNNConstants& c) noexcept
{
    const int kte = nz - 1;
    const Real p608  = c.p608();
    const Real xlvcp = c.xlvcp();
    const Real xlscp = c.xlscp();

    MYNNWorkspaceScope scope(ws);
    MYNNCol dtz    = ws.get();
    MYNNCol delp   = ws.get();
    MYNNCol rhoinv = ws.get();
    MYNNCol rhoz   = ws.get();
    MYNNCol khdz   = ws.get();
    MYNNCol kmdz   = ws.get();
    MYNNCol a = ws.get(), b = ws.get(), cc = ws.get(), d = ws.get(), x = ws.get();
    MYNNCol sqv2 = ws.get(), sqc2 = ws.get(), sqi2 = ws.get(), sqs2 = ws.get(), sqw2 = ws.get();
    MYNNCol qni2 = ws.get(), qnc2 = ws.get(), qnwfa2 = ws.get(), qnifa2 = ws.get(), qnbca2 = ws.get();
    const MYNNCol none{};

    const Real onoff = (opt.edmf_mom == 0) ? Real(0.0) : Real(1.0);

    // Surface density (as WRF writes it)
    const Real rhosfc = sfc.psfc/(c.r_d*(col.tk(0) + p608*col.qv(0)));

    dtz(0)    = delt/col.dz(0);
    rhoz(0)   = col.rho(0);
    rhoinv(0) = Real(1.)/col.rho(0);
    khdz(0)   = rhoz(0)*col.dfh(0);
    kmdz(0)   = rhoz(0)*col.dfm(0);
    delp(0)   = sfc.psfc - (col.p(1)*col.dz(0) + col.p(0)*col.dz(1))/(col.dz(0) + col.dz(1));
    for (int k = 1; k <= kte; ++k) {
        dtz(k)    = delt/col.dz(k);
        // density on the faces
        rhoz(k)   = (col.rho(k)*col.dz(k-1) + col.rho(k-1)*col.dz(k))/(col.dz(k-1) + col.dz(k));
        rhoz(k)   = amrex::max(rhoz(k), Real(1E-4));
        rhoinv(k) = Real(1.)/amrex::max(col.rho(k), Real(1E-4));
        khdz(k)   = rhoz(k)*col.dfh(k);
        kmdz(k)   = rhoz(k)*col.dfm(k);
    }
    for (int k = 1; k <= kte-1; ++k) {
        delp(k) = (col.p(k)*col.dz(k-1) + col.p(k-1)*col.dz(k))/(col.dz(k) + col.dz(k-1))
                - (col.p(k+1)*col.dz(k) + col.p(k)*col.dz(k+1))/(col.dz(k) + col.dz(k+1));
    }
    delp(kte)  = delp(kte-1);
    rhoz(kte+1) = rhoz(kte);
    khdz(kte+1) = rhoz(kte+1)*col.dfh(kte);
    kmdz(kte+1) = rhoz(kte+1)*col.dfm(kte);

    // Stability criteria for the mass flux
    for (int k = 1; k <= kte-1; ++k) {
        khdz(k) = amrex::max(khdz(k), Real(0.5)*mf.s_aw(k));
        khdz(k) = amrex::max(khdz(k), Real(-0.5)*(mf.s_aw(k) - mf.s_aw(k+1)));
        kmdz(k) = amrex::max(kmdz(k), Real(0.5)*mf.s_aw(k));
        kmdz(k) = amrex::max(kmdz(k), Real(-0.5)*(mf.s_aw(k) - mf.s_aw(k+1)));
    }

    for (int k = 0; k < nz; ++k) { out.dth(k) = Real(0.0); }  // moisture_check adds to it

    // Surface drag on the lowest level, with the ocean current, as the momentum solve
    // applies it (the current term carries the cell density, as WRF writes it)
    auto drag_flux = [&] (Real phi0, Real ocean) {
        return -(rhosfc*phi0 - col.rho(0)*ocean)*(sfc.ust*sfc.ust)/sfc.wspd/rhosfc;
    };

    // Momentum
    detail::tend_solve_momentum(nz, delt, col.u, x, dtz, kmdz, rhoinv,
                                mf.s_aw, mf.s_awu, mf.sd_aw, mf.sd_awu, mf.sub_u, mf.det_u,
                                onoff, rhosfc, sfc.ust, sfc.wspd, sfc.uoce, a, b, cc, d, ws);
    for (int k = 0; k < nz; ++k) { out.du(k) = (x(k) - col.u(k))/delt; }
    if (out.uw.valid()) {
        out.uw(0) = drag_flux(x(0), sfc.uoce);
        detail::tend_face_flux(nz, x, kmdz, rhoz, mf.s_aw, mf.s_awu, mf.sd_aw, mf.sd_awu,
                               onoff, Real(-1.), out.uw);
    }

    detail::tend_solve_momentum(nz, delt, col.v, x, dtz, kmdz, rhoinv,
                                mf.s_aw, mf.s_awv, mf.sd_aw, mf.sd_awv, mf.sub_v, mf.det_v,
                                onoff, rhosfc, sfc.ust, sfc.wspd, sfc.voce, a, b, cc, d, ws);
    for (int k = 0; k < nz; ++k) { out.dv(k) = (x(k) - col.v(k))/delt; }
    if (out.vw.valid()) {
        out.vw(0) = drag_flux(x(0), sfc.voce);
        detail::tend_face_flux(nz, x, kmdz, rhoz, mf.s_aw, mf.s_awv, mf.sd_aw, mf.sd_awv,
                               onoff, Real(-1.), out.vw);
    }

    // thl
    detail::tend_solve_scalar(nz, delt, col.thl, x, dtz, khdz, rhoinv,
                              mf.s_aw, mf.s_awthl, mf.sd_aw, mf.sd_awthl,
                              true, rhosfc, sfc.flt, col.tcd,
                              col.diss_heat, mf.sub_thl, mf.det_thl, a, b, cc, d, ws);
    for (int k = 0; k < nz; ++k) { col.thl(k) = x(k); }
    if (out.wthl.valid()) {
        out.wthl(0) = sfc.flt;
        detail::tend_face_flux(nz, x, khdz, rhoz, mf.s_aw, mf.s_awthl, mf.sd_aw, mf.sd_awthl,
                               Real(1.), Real(1.), out.wthl);
    }

    // Total water
    if (opt.mixqt > 0) {
        detail::tend_solve_scalar(nz, delt, col.sqw, sqw2, dtz, khdz, rhoinv,
                                  mf.s_aw, mf.s_awqt, mf.sd_aw, mf.sd_awqt,
                                  true, rhosfc, sfc.flq, col.qcd,
                                  none, none, none, a, b, cc, d, ws);
        if (out.wqv.valid()) {
            out.wqv(0) = sfc.flq;
            detail::tend_face_flux(nz, sqw2, khdz, rhoz, mf.s_aw, mf.s_awqt, mf.sd_aw, mf.sd_awqt,
                                   Real(1.), Real(1.), out.wqv);
        }
    } else {
        for (int k = 0; k < nz; ++k) { sqw2(k) = col.sqw(k); }
    }

    if (opt.mixqt == 0) {
        // Cloud water
        if (opt.cloudmix > 0 && flag.qc) {
            detail::tend_solve_scalar(nz, delt, col.sqc, sqc2, dtz, khdz, rhoinv,
                                      mf.s_aw, mf.s_awqc, mf.sd_aw, mf.sd_awqc,
                                      true, rhosfc, sfc.flqc, col.qcd,
                                      mf.det_sqc, none, none, a, b, cc, d, ws);
        } else {
            for (int k = 0; k < nz; ++k) { sqc2(k) = col.sqc(k); }
        }

        // Water vapor; limit a negative surface flux so it cannot empty the lowest level
        Real qvflux = sfc.flqv;
        if (qvflux < Real(0.0)) {
            qvflux = amrex::max(qvflux, (amrex::min(Real(0.9)*col.sqv(0) - Real(1e-8), Real(0.0))/dtz(0)));
        }
        detail::tend_solve_scalar(nz, delt, col.sqv, sqv2, dtz, khdz, rhoinv,
                                  mf.s_aw, mf.s_awqv, mf.sd_aw, mf.sd_awqv,
                                  true, rhosfc, qvflux, col.qcd,
                                  mf.sub_sqv, mf.det_sqv, none, a, b, cc, d, ws);
        if (out.wqv.valid()) {
            out.wqv(0) = qvflux;
            detail::tend_face_flux(nz, sqv2, khdz, rhoz, mf.s_aw, mf.s_awqv, mf.sd_aw, mf.sd_awqv,
                                   Real(1.), Real(1.), out.wqv);
        }
    } else {
        for (int k = 0; k < nz; ++k) { sqv2(k) = col.sqv(k); }
    }

    // Cloud ice: local mixing only
    if (opt.cloudmix > 0 && flag.qi) {
        detail::tend_solve_scalar(nz, delt, col.sqi, sqi2, dtz, khdz, rhoinv,
                                  none, none, none, none, false, rhosfc, Real(0),
                                  none, none, none, none, a, b, cc, d, ws);
    } else {
        for (int k = 0; k < nz; ++k) { sqi2(k) = col.sqi(k); }
    }

    // Snow mixing is disabled in WRF
    for (int k = 0; k < nz; ++k) { sqs2(k) = col.sqs(k); }

    // Number concentrations and aerosols: local mixing plus the updraft (nonloc = 1)
    auto mix_number = [&] (bool on, MYNNCol q, MYNNCol s_awq, MYNNCol q2)
    {
        if (opt.cloudmix > 0 && on && opt.mixscalars > 0) {
            detail::tend_solve_scalar(nz, delt, q, q2, dtz, khdz, rhoinv,
                                      mf.s_aw, s_awq, none, none, false, rhosfc, Real(0),
                                      none, none, none, none, a, b, cc, d, ws);
        } else {
            for (int k = 0; k < nz; ++k) { q2(k) = q(k); }
        }
    };
    mix_number(flag.qni,   col.qni,   mf.s_awqni,   qni2);
    mix_number(flag.qnc,   col.qnc,   mf.s_awqnc,   qnc2);
    mix_number(flag.qnwfa, col.qnwfa, mf.s_awqnwfa, qnwfa2);
    mix_number(flag.qnifa, col.qnifa, mf.s_awqnifa, qnifa2);
    mix_number(flag.qnbca, col.qnbca, mf.s_awqnbca, qnbca2);

    // Ozone: local mixing only
    if (flag.ozone) {
        detail::tend_solve_scalar(nz, delt, col.ozone, x, dtz, khdz, rhoinv,
                                  none, none, none, none, false, rhosfc, Real(0),
                                  none, none, none, none, a, b, cc, d, ws);
        for (int k = 0; k < nz; ++k) { out.dozone(k) = (x(k) - col.ozone(k))/delt; }
    } else {
        for (int k = 0; k < nz; ++k) { out.dozone(k) = Real(0.0); }
    }

    // Partition the mixed total water by saturation adjustment
    if (opt.mixqt > 0) {
        for (int k = 0; k < nz; ++k) {
            const Real th_new = col.thl(k) + xlvcp/col.exner(k)*col.sqc(k)
                              + xlscp/col.exner(k)*col.sqi(k);
            const Real t    = th_new*col.exner(k);
            const Real qsat = qsat_blend(t, col.p(k), c);
            if (col.sqc(k) > Real(0.0) || col.sqi(k) > Real(0.0)) {  // initially saturated
                sqv2(k) = amrex::min(sqw2(k), qsat);
                const Real portion_qc = col.sqc(k)/(col.sqc(k) + col.sqi(k));
                const Real portion_qi = col.sqi(k)/(col.sqc(k) + col.sqi(k));
                const Real condensate = amrex::max(sqw2(k) - qsat, Real(0.0));
                sqc2(k) = condensate*portion_qc;
                sqi2(k) = condensate*portion_qi;
            } else {  // initially unsaturated: let the microphysics decide
                sqv2(k) = sqw2(k);
                sqi2(k) = Real(0.0);
                sqc2(k) = Real(0.0);
            }
        }
    }

    // Moisture tendencies
    for (int k = 0; k < nz; ++k) { out.dqv(k) = (sqv2(k) - col.sqv(k))/delt; }

    if (opt.cloudmix > 0) {
        for (int k = 0; k < nz; ++k) {
            out.dqc(k)  = flag.qc ? (sqc2(k) - col.sqc(k))/delt : Real(0.);
            out.dqnc(k) = (flag.qnc && opt.mixscalars > 0) ? (qnc2(k) - col.qnc(k))/delt : Real(0.);
            out.dqi(k)  = flag.qi ? (sqi2(k) - col.sqi(k))/delt : Real(0.);
            out.dqs(k)  = Real(0.);  // snow mixing disabled
            out.dqni(k) = (flag.qni && opt.mixscalars > 0) ? (qni2(k) - col.qni(k))/delt : Real(0.);
        }
    } else {
        for (int k = 0; k < nz; ++k) {
            out.dqc(k) = Real(0.); out.dqnc(k) = Real(0.); out.dqi(k) = Real(0.);
            out.dqni(k) = Real(0.); out.dqs(k) = Real(0.);
        }
    }

    // Remove negative moisture; updates thl and the tendencies
    moisture_check(nz, delt, delp, col.exner, sqv2, sqc2, sqi2, sqs2, col.thl,
                   out.dqv, out.dqc, out.dqi, out.dqs, out.dth, c);

    for (int k = 0; k < nz; ++k) {
        if (out.dozone(k)*delt + col.ozone(k) < Real(0.)) {
            out.dozone(k) = -col.ozone(k)*Real(0.99)/delt;
        }
    }

    // Theta tendency from the updated thl and condensate
    if (flag.qi) {
        for (int k = 0; k < nz; ++k) {
            out.dth(k) = (col.thl(k) + xlvcp/col.exner(k)*sqc2(k)
                          + xlscp/col.exner(k)*(sqi2(k)) - col.th(k))/delt;
        }
    } else {
        for (int k = 0; k < nz; ++k) {
            out.dth(k) = (col.thl(k) + xlvcp/col.exner(k)*sqc2(k) - col.th(k))/delt;
        }
    }

    for (int k = 0; k < nz; ++k) {
        const bool wfa_ifa = flag.qnwfa && flag.qnifa && opt.mixscalars > 0;
        out.dqnwfa(k) = wfa_ifa ? (qnwfa2(k) - col.qnwfa(k))/delt : Real(0.);
        out.dqnifa(k) = wfa_ifa ? (qnifa2(k) - col.qnifa(k))/delt : Real(0.);
        out.dqnbca(k) = (flag.qnbca && opt.mixscalars > 0) ? (qnbca2(k) - col.qnbca(k))/delt : Real(0.);
    }
}

constexpr int mynn_mix_scalar_nwork = 10;

/**
 * Implicit eddy diffusion of one more scalar (mixing ratio phi) over delt with the
 * scheme's heat diffusivity, for the fields WRF mixes outside mynn_tendencies (tracers, as
 * mynn_mix_chem does without emission or deposition): the same solve as the scalars of
 * mynn_tendencies, without the mass flux (DMP_mf carries no plume value for them), with no
 * flux through the ground and the top value held, as there.
 *
 * @param[in]  exch_h  K_h (m2/s) on the faces 1..nz-1 (face k below cell k), as
 *                     MYNNColumnOutput::exch_h
 * @param[out] dphi    tendency of phi (1/s)
 */
AMREX_GPU_HOST_DEVICE inline
void mynn_mix_scalar (int nz, Real delt, MYNNCol dz, MYNNCol rho, MYNNCol exch_h,
                      MYNNCol phi, MYNNCol dphi, MYNNWorkspace& ws) noexcept
{
    const int kte = nz - 1;
    MYNNWorkspaceScope scope(ws);
    MYNNCol dtz = ws.get(), rhoinv = ws.get(), khdz = ws.get();
    MYNNCol a = ws.get(), b = ws.get(), cc = ws.get(), d = ws.get(), x = ws.get();
    const MYNNCol none{};

    // As in mynn_tendencies, with dfh = K_h/dzk on the faces and no diffusion through the ground
    dtz(0)    = delt/dz(0);
    rhoinv(0) = Real(1.)/rho(0);
    khdz(0)   = Real(0.);
    for (int k = 1; k <= kte; ++k) {
        dtz(k)    = delt/dz(k);
        Real rhoz = (rho(k)*dz(k-1) + rho(k-1)*dz(k))/(dz(k-1) + dz(k));
        rhoz      = amrex::max(rhoz, Real(1E-4));
        rhoinv(k) = Real(1.)/amrex::max(rho(k), Real(1E-4));
        const Real dzk = Real(0.5)*(dz(k) + dz(k-1));
        khdz(k)   = rhoz*exch_h(k)/dzk;
    }
    // (khdz above the top cell is not used: the top value is held)

    detail::tend_solve_scalar(nz, delt, phi, x, dtz, khdz, rhoinv, none, none, none, none,
                              false, Real(0.), Real(0.), none, none, none, none,
                              a, b, cc, d, ws);
    for (int k = 0; k < nz; ++k) { dphi(k) = (x(k) - phi(k))/delt; }
}

} // namespace mynnedmf

#endif
