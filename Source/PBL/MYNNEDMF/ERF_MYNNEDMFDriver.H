#ifndef ERF_MYNNEDMF_DRIVER_H_
#define ERF_MYNNEDMF_DRIVER_H_

/**
 * One column of the MYNN-EDMF driver: the body of the i-loop of WRF v4.6.1
 * mynn_bl_driver (phys/module_bl_mynn.F), for the options this port supports
 * (no top-down mixing, no downdrafts, no chemistry; bl_mynn_stfunc = 1, dheat_opt = 1).
 *
 * Inputs follow the WRF conventions: water species as specific contents (sqv = qv/(1+qv)),
 * number concentrations and aerosols as WRF passes them, surface fluxes hfx (W/m2) and
 * qfx (kg/m2/s).
 */

#include "ERF_MYNNEDMFColumn.H"
#include "ERF_MYNNEDMFUtils.H"
#include "ERF_MYNNEDMFLevel2.H"
#include "ERF_MYNNEDMFLength.H"
#include "ERF_MYNNEDMFInitialize.H"
#include "ERF_MYNNEDMFTurbulence.H"
#include "ERF_MYNNEDMFPredict.H"
#include "ERF_MYNNEDMFCondensation.H"
#include "ERF_MYNNEDMFMassFlux.H"
#include "ERF_MYNNEDMFTendencies.H"
#include "ERF_MYNNEDMFTopdown.H"

namespace mynnedmf {

/** Resolved state of one column and its surface; unused species may be null */
struct MYNNColumnInput
{
    MYNNCol dz, u, v, w, th, tk, p, exner, rho;
    MYNNCol sqv, sqc, sqi, sqs;
    MYNNCol qnc, qni, qnwfa, qnifa, qnbca, ozone;
    MYNNCol rthraten;  // radiative tendency of theta (K/s), for top-down mixing; may be null

    Real dx    = 0;  // horizontal grid spacing (m)
    Real xland = 1;  // 1 land, 2 water
    Real ust   = 0;  // friction velocity (m/s)
    Real hfx   = 0;  // sensible heat flux (W/m2)
    Real qfx   = 0;  // moisture flux (kg/m2/s)
    Real ts    = 0;  // surface temperature (K)
    Real ps    = 0;  // surface pressure (Pa)
    Real wspd  = 0;  // wind speed in the first cell (m/s), as the surface layer used it
    Real uoce  = 0, voce = 0;  // ocean surface currents
};

/** State the scheme keeps between steps (WRF qke, el_pbl, sh3d, sm3d, ..., pblh, kpbl) */
struct MYNNColumnState
{
    MYNNCol qke, el, sh, sm, tsq, qsq, cov;
    MYNNCol qc_bl, qi_bl, cldfra_bl;
    Real pblh = 0;
    Real rmol = 0;
    int  kpbl = 0;   // 0-based (WRF's KPBL - 1)
};

/**
 * Results of one column.  exch_m, exch_h and exch_q are the eddy diffusivities (m2/s)
 * on faces 1..nz-1 (face k between cells k-1 and k; face 0 is 0), as WRF's exch_m,
 * exch_h.  The tendencies are filled only when the step is asked for them; the
 * diagnostics only when their columns are valid.  uw, vw, wthl and wqv are the kinematic
 * fluxes the column solve applied, on faces 0..nz-1 (face 0 the surface; see
 * MYNNTendOutput), filled with the tendencies.
 */
struct MYNNColumnOutput
{
    MYNNCol exch_m, exch_h, exch_q;
    MYNNCol du, dv, dth, dqv, dqc, dqi, dqs, dqnc, dqni, dqnwfa, dqnifa, dqnbca, dozone;
    MYNNCol uw, vw, wthl, wqv;
    MYNNCol edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc;
    MYNNCol sub_thl, sub_sqv, det_thl, det_sqv;
    Real maxwidth = 0, maxmf = 0, ztop = 0;
    int  ktop = -1;  // 0-based; -1 for no plume
};

namespace detail {
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    MYNNCol or_work (MYNNCol c, MYNNWorkspace& ws) noexcept { return c.valid() ? c : ws.get_zeroed(); }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    MYNNCol or_zero (bool use, MYNNCol c, MYNNCol zero) noexcept { return (use && c.valid()) ? c : zero; }

    // zw, sqw, thl and theta_v from the resolved state
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void column_thermo (int nz, const MYNNColumnInput& in, MYNNCol sqi, MYNNCol zw, MYNNCol sqw,
                        MYNNCol thl, MYNNCol thetav, const MYNNConstants& c) noexcept
    {
        const Real xlvcp = c.xlvcp(), xlscp = c.xlscp(), p608 = c.p608();
        for (int k = 0; k < nz; ++k) {
            zw(k) = (k == 0) ? Real(0.) : zw(k-1) + in.dz(k-1);
            sqw(k)    = in.sqv(k) + in.sqc(k) + sqi(k);
            thl(k)    = in.th(k) - xlvcp/in.exner(k)*in.sqc(k) - xlscp/in.exner(k)*sqi(k);
            thetav(k) = in.th(k)*(Real(1.) + p608*in.sqv(k));
        }
        zw(nz) = zw(nz-1) + in.dz(nz-1);
    }
}

constexpr int mynn_column_init_nwork = 8 + mym_initialize_nwork;

/**
 * First-step initialization of one column (the initflag > 0, .not. restart branch of
 * mynn_bl_driver): zeroes the state, sets qke from u* when initialize_qke, and spins up
 * el, qke, tsq, qsq, cov, sh, sm with mym_initialize.  st.rmol must hold the inverse
 * Obukhov length from the surface layer.  With initialize_qke false the incoming qke is
 * kept (WRF zeroes it first, which is only reached when cycling).
 */
AMREX_GPU_HOST_DEVICE inline
void mynn_column_init (int nz, const MYNNColumnInput& in, MYNNColumnState& st,
                       const MYNNOptions& opt, bool flag_qi, bool initialize_qke,
                       MYNNWorkspace& ws, const MYNNConstants& c) noexcept
{
    MYNNWorkspaceScope scope(ws);
    MYNNCol zero   = ws.get_zeroed();
    MYNNCol sqi    = detail::or_zero(flag_qi, in.sqi, zero);
    MYNNCol zw     = ws.get();
    MYNNCol sqw    = ws.get();
    MYNNCol thl    = ws.get();
    MYNNCol thetav = ws.get();
    MYNNCol edmf_w = ws.get_zeroed();  // no plumes yet
    MYNNCol edmf_a = ws.get_zeroed();
    MYNNCol rstoch = ws.get_zeroed();  // SPP is not ported: zero pattern

    for (int k = 0; k < nz; ++k) {
        st.sh(k) = st.sm(k) = st.el(k) = Real(0.);
        st.tsq(k) = st.qsq(k) = st.cov(k) = Real(0.);
        st.cldfra_bl(k) = st.qc_bl(k) = st.qi_bl(k) = Real(0.);
    }

    detail::column_thermo(nz, in, sqi, zw, sqw, thl, thetav, c);

    if (initialize_qke) {
        for (int k = 0; k < nz; ++k) {
            st.qke(k) = Real(5.)*in.ust*amrex::max((in.ust*Real(700.) - zw(k))
                                                   /(amrex::max(in.ust, Real(0.01))*Real(700.)), Real(0.01));
        }
    }

    get_pblh(nz, st.pblh, st.kpbl, thetav, st.qke, zw, in.dz, in.xland);

    Real psig_bl = Real(1.0), psig_shcu = Real(1.0);
    if (opt.scaleaware) { scale_aware(in.dx, st.pblh, psig_bl, psig_shcu); }

    mym_initialize(nz, in.xland, in.dz, in.dx, zw, in.u, in.v, thl, in.sqv,
                   st.pblh, in.th, thetav, st.sh, st.sm, in.ust, st.rmol, st.el,
                   st.qke, st.tsq, st.qsq, st.cov, psig_bl, st.cldfra_bl, opt.mixlength,
                   edmf_w, edmf_a, initialize_qke, opt.spp_pbl, rstoch, c, ws);
}

constexpr int mynn_column_step_nwork_local = 74;
constexpr int mynn_column_step_nwork = mynn_column_step_nwork_local +
    amrex::max(amrex::max(mym_condensation_nwork, dmp_mf_nwork),
               amrex::max(amrex::max(mym_turbulence_nwork, mym_predict_nwork), mynn_tendencies_nwork));

// Without the tendencies: no diss_heat, no tendency columns, no mynn_tendencies
constexpr int mynn_column_step_k_only_nwork = (mynn_column_step_nwork_local - 14) +
    amrex::max(amrex::max(mym_condensation_nwork, dmp_mf_nwork),
               amrex::max(mym_turbulence_nwork, mym_predict_nwork));

/**
 * One step of one column.  With do_tendencies false the step stops after the exchange
 * coefficients (and the state update): the host model mixes with exch_m/exch_h itself.
 * st.qke is updated by mym_predict either way; a host model that carries its own TKE
 * should pass a copy.
 */
AMREX_GPU_HOST_DEVICE inline
void mynn_column_step (int nz, Real delt, const MYNNColumnInput& in, MYNNColumnState& st,
                       MYNNColumnOutput& out, const MYNNTendFlags& flag,
                       const MYNNOptions& opt, bool do_tendencies,
                       MYNNWorkspace& ws, const MYNNConstants& c) noexcept
{
    MYNNWorkspaceScope scope(ws);

    MYNNCol zero = ws.get_zeroed();
    // Snow is not mixed: WRF passes kzero for qs and sqs to mynn_tendencies
    MYNNCol sqi   = detail::or_zero(flag.qi, in.sqi, zero);
    MYNNCol sqs   = detail::or_zero(flag.qs, in.sqs, zero);
    MYNNCol qnc   = detail::or_zero(flag.qnc, in.qnc, zero);
    MYNNCol qni   = detail::or_zero(flag.qni, in.qni, zero);
    MYNNCol qnwfa = detail::or_zero(flag.qnwfa, in.qnwfa, zero);
    MYNNCol qnifa = detail::or_zero(flag.qnifa, in.qnifa, zero);
    MYNNCol qnbca = detail::or_zero(flag.qnbca, in.qnbca, zero);
    MYNNCol ozone = detail::or_zero(flag.ozone, in.ozone, zero);

    // Mixing ratios
    MYNNCol qv1 = ws.get();
    for (int k = 0; k < nz; ++k) { qv1(k) = in.sqv(k)/(Real(1.) - in.sqv(k)); }

    MYNNCol zw     = ws.get();
    MYNNCol sqw    = ws.get();
    MYNNCol thl    = ws.get();
    MYNNCol thetav = ws.get();
    detail::column_thermo(nz, in, sqi, zw, sqw, thl, thetav, c);

    // Subgrid clouds: carried between steps only with icloud_bl > 0; otherwise each step
    // starts from none and keeps nothing
    const bool keep_clouds = opt.icloud_bl > 0;
    MYNNCol qc_bl     = keep_clouds ? st.qc_bl     : ws.get();
    MYNNCol qi_bl     = keep_clouds ? st.qi_bl     : ws.get();
    MYNNCol cldfra_bl = keep_clouds ? st.cldfra_bl : ws.get();

    get_pblh(nz, st.pblh, st.kpbl, thetav, st.qke, zw, in.dz, in.xland);

    Real psig_bl = Real(1.0), psig_shcu = Real(1.0);
    if (opt.scaleaware) { scale_aware(in.dx, st.pblh, psig_bl, psig_shcu); }

    // Surface fluxes and similarity functions
    const Real cpm    = c.cp*(Real(1.) + Real(0.84)*qv1(0));
    const Real flqv   = in.qfx/in.rho(0);
    const Real flqc   = Real(0.0);  // no sea-spray fluxes
    const Real th_sfc = in.ts/in.exner(0);
    const Real flq    = flqv + flqc;
    const Real flt    = in.hfx/(in.rho(0)*cpm) - c.xlvcp()*flqc/in.exner(0);
    const Real fltv   = flt + flqv*c.p608()*th_sfc;
    st.rmol = -c.karman*c.gtr()*fltv/amrex::max(std::pow(in.ust, Real(3)), Real(1.0e-6));
    Real zet = Real(0.5)*in.dz(0)*st.rmol;
    zet = amrex::min(amrex::max(zet, Real(-20.)), Real(20.));
    const Real phi_m = phim(zet, c);
    const Real pmz   = phi_m - zet;
    const Real phh   = phih(zet, c);

    // Subgrid clouds and the buoyancy coefficients
    MYNNCol vt  = ws.get();
    MYNNCol vq  = ws.get();
    MYNNCol sgm = ws.get_zeroed();     // inout; mym_condensation leaves the top cell
    MYNNCol rstoch = ws.get_zeroed();  // SPP is not ported: zero pattern
    mym_condensation(nz, in.dz, in.xland, thl, sqw, in.sqv, in.sqc, sqi, sqs, in.p, in.exner,
                     st.tsq, st.qsq, st.cov, st.sh, st.el, opt.cloudpdf,
                     qc_bl, qi_bl, cldfra_bl, st.pblh, vt, vq, in.th, sgm,
                     opt.spp_pbl, rstoch, c);

    // Top-down mixing driven by cloud-top radiative cooling (bl_mynn_topdown): TKE
    // production for mym_turbulence; WRF computes KHtopdown but does not use it
    MYNNCol tkeprodtd = ws.get_zeroed();
    if (opt.topdown > 0 && in.rthraten.valid()) {
        MYNNWorkspaceScope tdscope(ws);
        MYNNCol khtopdown = ws.get();
        Real maxkhtopdown;
        topdown_cloudrad(nz, in.dz, zw, fltv, in.xland, st.kpbl, st.pblh, in.sqc, sqi, sqw, thl,
                         in.th, in.exner, in.p, in.rho, thetav, cldfra_bl, in.rthraten,
                         maxkhtopdown, khtopdown, tkeprodtd, c);
    }

    // Mass flux (downdrafts are off: bl_mynn_edmf_dd = 0)
    DMPMFOutput mf;
    mf.edmf_a   = detail::or_work(out.edmf_a, ws);
    mf.edmf_w   = detail::or_work(out.edmf_w, ws);
    mf.edmf_qt  = detail::or_work(out.edmf_qt, ws);
    mf.edmf_thl = detail::or_work(out.edmf_thl, ws);
    mf.edmf_ent = detail::or_work(out.edmf_ent, ws);
    mf.edmf_qc  = detail::or_work(out.edmf_qc, ws);
    for (int k = 0; k < nz; ++k) {
        mf.edmf_a(k) = mf.edmf_w(k) = mf.edmf_qt(k) = Real(0.);
        mf.edmf_thl(k) = mf.edmf_ent(k) = mf.edmf_qc(k) = Real(0.);
    }
    // Zero, as WRF sets them, since mym_predict and mynn_tendencies read them with or
    // without the mass flux
    mf.s_aw = ws.get_zeroed(); mf.s_awthl = ws.get_zeroed(); mf.s_awqt = ws.get_zeroed();
    mf.s_awqv = ws.get_zeroed(); mf.s_awqc = ws.get_zeroed(); mf.s_awu = ws.get_zeroed();
    mf.s_awv = ws.get_zeroed(); mf.s_awqke = ws.get_zeroed(); mf.s_awqnc = ws.get_zeroed();
    mf.s_awqni = ws.get_zeroed(); mf.s_awqnwfa = ws.get_zeroed();
    mf.s_awqnifa = ws.get_zeroed(); mf.s_awqnbca = ws.get_zeroed();
    mf.sub_thl = detail::or_work(out.sub_thl, ws);
    mf.sub_sqv = detail::or_work(out.sub_sqv, ws);
    mf.det_thl = detail::or_work(out.det_thl, ws);
    mf.det_sqv = detail::or_work(out.det_sqv, ws);
    for (int k = 0; k < nz; ++k) {
        mf.sub_thl(k) = mf.sub_sqv(k) = mf.det_thl(k) = mf.det_sqv(k) = Real(0.);
    }
    mf.sub_u = ws.get_zeroed(); mf.sub_v = ws.get_zeroed(); mf.det_sqc = ws.get_zeroed();
    mf.det_u = ws.get_zeroed(); mf.det_v = ws.get_zeroed();

    out.maxwidth = Real(0.); out.maxmf = Real(0.); out.ztop = Real(0.); out.ktop = -1;
    if (opt.edmf > 0) {
        dmp_mf(nz, delt, zw, in.dz, in.p, in.rho, opt.edmf_mom, opt.edmf_tke, opt.mixscalars,
               in.u, in.v, in.w, in.th, thl, thetav, in.tk, sqw, in.sqv, in.sqc, st.qke,
               qnc, qni, qnwfa, qnifa, qnbca, in.exner, vt, vq, flt, fltv, flq,
               st.pblh, in.dx, in.xland, th_sfc, mf, qc_bl, cldfra_bl,
               psig_shcu, rstoch, out.maxwidth, out.ktop, out.maxmf, out.ztop, ws, c);
    }

    // Eddy diffusivities and production terms
    MYNNCol dfm = ws.get(), dfh = ws.get(), dfq = ws.get();
    MYNNCol tcd = ws.get(), qcd = ws.get();
    MYNNCol pdk = ws.get(), pdt = ws.get(), pdq = ws.get(), pdc = ws.get();
    // tke_budget outputs: written only with tke_budget = 1
    MYNNCol qshear = ws.get_zeroed(), qbuoy = ws.get_zeroed(), qwt = ws.get_zeroed(), qdiss = ws.get_zeroed();
    mym_turbulence(nz, in.xland, opt.closure, in.dz, in.dx, zw, in.u, in.v, thl, thetav,
                   in.sqc, sqw, st.qke, st.tsq, st.qsq, st.cov, vt, vq,
                   st.rmol, flt, fltv, flq, st.pblh, in.th, st.sh, st.sm, st.el,
                   dfm, dfh, dfq, tcd, qcd, pdk, pdt, pdq, pdc, qshear, qbuoy, opt.tke_budget,
                   psig_bl, psig_shcu, cldfra_bl, opt.mixlength, mf.edmf_w, mf.edmf_a,
                   tkeprodtd, opt.spp_pbl, rstoch, c, ws);

    // Prognostic TKE (and second moments for closure 3)
    mym_predict(nz, opt.closure, delt, in.dz, in.ust, flt, flq, pmz, phh,
                st.el, dfq, in.rho, pdk, pdt, pdq, pdc, st.qke, st.tsq, st.qsq, st.cov,
                mf.s_aw, mf.s_awqke, opt.edmf_tke, qwt, qdiss, opt.tke_budget, ws, c);

    // Exchange coefficients on faces (retrieve_exchange_coeffs; exch_q likewise from dfq)
    MYNNCol exch_m = detail::or_work(out.exch_m, ws);
    MYNNCol exch_h = detail::or_work(out.exch_h, ws);
    MYNNCol exch_q = detail::or_work(out.exch_q, ws);
    exch_m(0) = exch_h(0) = exch_q(0) = Real(0.);
    for (int k = 1; k < nz; ++k) {
        const Real dzk = Real(0.5)*(in.dz(k) + in.dz(k-1));
        exch_m(k) = dfm(k)*dzk;
        exch_h(k) = dfh(k)*dzk;
        exch_q(k) = dfq(k)*dzk;
    }

    if (!do_tendencies) { return; }

    // Dissipative heating (dheat_opt = 1)
    MYNNCol diss_heat = ws.get();
    for (int k = 0; k < nz-1; ++k) {
        diss_heat(k) = amrex::min(amrex::max(Real(1.0)*std::pow(st.qke(k), Real(1.5))
                       /(closure::b1*amrex::max(Real(0.5)*(st.el(k) + st.el(k+1)), Real(1.)))/c.cp,
                       Real(0.0)), Real(0.002));
        diss_heat(k) = diss_heat(k)*std::exp(Real(-10000.)/amrex::max(in.p(k), Real(1.)));
    }
    diss_heat(nz-1) = Real(0.);

    MYNNTendColumns tc;
    tc.dz = in.dz; tc.rho = in.rho; tc.p = in.p; tc.exner = in.exner;
    tc.u = in.u; tc.v = in.v; tc.th = in.th; tc.tk = in.tk; tc.qv = qv1;
    tc.qnc = qnc; tc.qni = qni;
    tc.thl = thl; tc.sqv = in.sqv; tc.sqc = in.sqc; tc.sqi = sqi; tc.sqs = zero; tc.sqw = sqw;
    tc.qnwfa = qnwfa; tc.qnifa = qnifa; tc.qnbca = qnbca; tc.ozone = ozone;
    tc.tcd = tcd; tc.qcd = qcd; tc.dfm = dfm; tc.dfh = dfh; tc.diss_heat = diss_heat;

    MYNNTendSurface sfc;
    sfc.psfc = in.ps; sfc.ust = in.ust; sfc.flt = flt; sfc.flq = flq; sfc.flqv = flqv;
    sfc.flqc = flqc; sfc.wspd = in.wspd; sfc.uoce = in.uoce; sfc.voce = in.voce;

    // No downdrafts: the sd_* fluxes are zero
    MYNNTendMassFlux tm;
    tm.s_aw = mf.s_aw; tm.s_awthl = mf.s_awthl; tm.s_awqt = mf.s_awqt; tm.s_awqv = mf.s_awqv;
    tm.s_awqc = mf.s_awqc; tm.s_awu = mf.s_awu; tm.s_awv = mf.s_awv;
    tm.s_awqnc = mf.s_awqnc; tm.s_awqni = mf.s_awqni; tm.s_awqnwfa = mf.s_awqnwfa;
    tm.s_awqnifa = mf.s_awqnifa; tm.s_awqnbca = mf.s_awqnbca;
    tm.sd_aw = tm.sd_awthl = tm.sd_awqt = tm.sd_awqv = tm.sd_awqc = tm.sd_awu = tm.sd_awv = zero;
    tm.sub_thl = mf.sub_thl; tm.sub_sqv = mf.sub_sqv; tm.sub_u = mf.sub_u; tm.sub_v = mf.sub_v;
    tm.det_thl = mf.det_thl; tm.det_sqv = mf.det_sqv; tm.det_sqc = mf.det_sqc;
    tm.det_u = mf.det_u; tm.det_v = mf.det_v;

    MYNNTendOutput to;
    to.du = detail::or_work(out.du, ws);         to.dv = detail::or_work(out.dv, ws);
    to.dth = detail::or_work(out.dth, ws);       to.dqv = detail::or_work(out.dqv, ws);
    to.dqc = detail::or_work(out.dqc, ws);       to.dqi = detail::or_work(out.dqi, ws);
    to.dqs = detail::or_work(out.dqs, ws);       to.dqnc = detail::or_work(out.dqnc, ws);
    to.dqni = detail::or_work(out.dqni, ws);     to.dqnwfa = detail::or_work(out.dqnwfa, ws);
    to.dqnifa = detail::or_work(out.dqnifa, ws); to.dqnbca = detail::or_work(out.dqnbca, ws);
    to.dozone = detail::or_work(out.dozone, ws);
    to.uw = out.uw; to.vw = out.vw; to.wthl = out.wthl; to.wqv = out.wqv;  // optional

    mynn_tendencies(nz, delt, tc, sfc, tm, flag, opt, to, ws, c);
}

} // namespace mynnedmf

#endif
