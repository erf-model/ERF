#include "harness.H"
#include "ERF_MYNNEDMFUtils.H"
#include "ERF_MYNNEDMFLevel2.H"

extern "C" {
double f_esat_blend (double t);
double f_qsat_blend (double t, double p);
double f_xl_blend (double t);
double f_phim (double z);
double f_phih (double z);
void f_condensation_edmf (double qt, double thl, double p, double zagl, double* thv, double* qc);
void f_scale_aware (double dx, double pbl1, double* psig_bl, double* psig_shcu);
void f_tridiag2 (int n, double* a, double* b, double* c, double* d, double* x);
void f_get_pblh (int nz, double* zi, double* thetav, double* qke, double* zw, double* dz,
                 double landsea, int* kzi);
void f_mym_level2 (int nz, double* dz, double* u, double* v, double* thl, double* thetav,
                   double* qw, double* ql, double* vt, double* vq,
                   double* dtl, double* dqw, double* dtv, double* gm, double* gh,
                   double* sm, double* sh);
}

MYNN_TEST(thermo_and_similarity)
{
    Report rep;
    for (int i = 0; i <= 4000; ++i) {
        const double t = 180. + 0.04*i;  // through tice, t0c-6 and t0c
        const std::string w = "t=" + std::to_string(t);
        rep.cmp("esat_blend", f_esat_blend(t), mynnedmf::esat_blend(t, c), 1e-30, w);
        rep.cmp("xl_blend", f_xl_blend(t), mynnedmf::xl_blend(t, c), 1e-30, w);
        for (double p : {20000., 70000., 101325.}) {
            rep.cmp("qsat_blend", f_qsat_blend(t, p), mynnedmf::qsat_blend(t, p, c), 1e-30, w);
        }
    }
    for (int i = 0; i <= 4000; ++i) {
        const double z = -20. + 0.01*i;  // z/L from -20 to 20
        if (z == 0.) { continue; }
        const std::string w = "zet=" + std::to_string(z);
        rep.cmp("phim", f_phim(z), mynnedmf::phim(z, c), 1e-30, w);
        rep.cmp("phih", f_phih(z), mynnedmf::phih(z, c), 1e-30, w);
    }
    for (const auto& cs : cases) {
        for (int k = 0; k < cs.nz; ++k) {
            double thv_f, qc_f = cs.sqc[k], thv_c, qc_c = cs.sqc[k];
            // Nudge the total water toward saturation so the iteration has work to do
            const double qt = cs.sqw[k] + 4e-3*(k % 3);
            f_condensation_edmf(qt, cs.thl[k], cs.p[k], cs.zw[k+1], &thv_f, &qc_f);
            mynnedmf::condensation_edmf(qt, cs.thl[k], cs.p[k], cs.zw[k+1], thv_c, qc_c, c);
            rep.cmp("cond_edmf.thv", thv_f, thv_c, 1e-30, cs.label);
            rep.cmp("cond_edmf.qc", qc_f, qc_c, 1e-12, cs.label);
        }
        double bf, sf, bc, sc;
        f_scale_aware(cs.dx, cs.pblh, &bf, &sf);
        mynnedmf::scale_aware(cs.dx, cs.pblh, bc, sc);
        rep.cmp("scale_aware.psig_bl", bf, bc, 1e-30, cs.label);
        rep.cmp("scale_aware.psig_shcu", sf, sc, 1e-30, cs.label);
    }
    return rep.print(kTol);
}

MYNN_TEST(tridiag2)
{
    Report rep;
    for (const auto& cs : cases) {
        const int n = cs.nz;
        Vec a(n+1), b(n+1), cc(n+1), d(n+1), xf(n+1), xc(n+1);
        for (int k = 0; k < n; ++k) {
            // diagonally dominant, like the implicit diffusion operators
            a[k] = -cs.qke[k]; cc[k] = -cs.qke[(k+1) % n]; b[k] = 1. + 2.5*cs.qke[k] + cs.dz[k]*1e-3;
            d[k] = cs.th[k];
        }
        f_tridiag2(n, a.data(), b.data(), cc.data(), d.data(), xf.data());
        HostWorkspace hw(n, 4);
        mynnedmf::tridiag2(n, col(a), col(b), col(cc), col(d), col(xc), hw.ws);
        rep.cmp_col("x", xf, xc, 0, n-1, 1e-30, cs.label);
    }
    return rep.print(kTol);
}

MYNN_TEST(get_pblh)
{
    Report rep;
    for (const auto& cs : cases) {
        Case w = cs;
        double zi_f; int kzi_f;
        f_get_pblh(w.nz, &zi_f, w.thetav.data(), w.qke.data(), w.zw.data(), w.dz.data(), w.xland, &kzi_f);
        double zi_c; int kzi_c;
        mynnedmf::get_pblh(w.nz, zi_c, kzi_c, col(w.thetav), col(w.qke), col(w.zw), col(w.dz), w.xland);
        rep.cmp("zi", zi_f, zi_c, 1e-30, cs.label);
        rep.cmp("kzi (0-based + 1)", kzi_f, kzi_c + 1, 1e-30, cs.label);
    }
    return rep.print(kTol);
}

MYNN_TEST(mym_level2)
{
    Report rep;
    for (const auto& cs : cases) {
        Case w = cs;
        const int nz = w.nz;
        Vec vt(nz+1), vq(nz+1);
        for (int k = 0; k < nz; ++k) { vt[k] = 0.1*std::sin(0.3*k); vq[k] = 50.*std::cos(0.2*k); }
        Vec f[7], g[7];
        for (int n = 0; n < 7; ++n) { f[n].assign(nz+1, 0.); g[n].assign(nz+1, 0.); }
        f_mym_level2(nz, w.dz.data(), w.u.data(), w.v.data(), w.thl.data(), w.thetav.data(),
                     w.sqw.data(), w.sqc.data(), vt.data(), vq.data(),
                     f[0].data(), f[1].data(), f[2].data(), f[3].data(), f[4].data(), f[5].data(), f[6].data());
        mynnedmf::mym_level2(nz, col(w.dz), col(w.u), col(w.v), col(w.thl), col(w.thetav),
                             col(w.sqw), col(w.sqc), col(vt), col(vq),
                             col(g[0]), col(g[1]), col(g[2]), col(g[3]), col(g[4]), col(g[5]), col(g[6]), c);
        const char* names[7] = {"dtl", "dqw", "dtv", "gm", "gh", "sm", "sh"};
        for (int n = 0; n < 7; ++n) { rep.cmp_col(names[n], f[n], g[n], 1, nz-1, 1e-14, cs.label); }
    }
    return rep.print(kTol);
}

// ERF's saturation correlation and similarity functions (thermo = ERF) against WRF's
// fits: documents the drift, and checks that calc_phi_*2 are the companions of calc_psi_*2
MYNN_TEST(erf_thermo_vs_wrf)
{
    MYNNConstants ce = c;
    ce.thermo = mynnedmf::MYNNThermo::ERF;
    Report drift, companion;
    for (int i = 0; i <= 3200; ++i) {
        const double t = 200. + 0.04*i;
        const std::string w = "t=" + std::to_string(t);
        drift.cmp("esat_blend (ERF vs WRF)", f_esat_blend(t), mynnedmf::esat_blend(t, ce), 1e-30, w);
        for (double p : {50000., 70000., 101325.}) {
            drift.cmp("qsat_blend (ERF vs WRF)", f_qsat_blend(t, p), mynnedmf::qsat_blend(t, p, ce), 1e-30, w);
        }
    }
    const similarity_funs sf{};
    const similarity_funs& sf_j = sf;
    for (int i = 0; i <= 4000; ++i) {
        const double z = -20. + 0.01*i;
        if (std::abs(z) < 1e-9) { continue; }
        const std::string w = "zet=" + std::to_string(z);
        // WRF's phim/phih are the Jimenez pair's gradient functions, up to truncated constants
        drift.cmp("phim (Jimenez vs WRF)", f_phim(z), sf_j.calc_phi_m2(z), 1e-30, w);
        drift.cmp("phih (Jimenez vs WRF)", f_phih(z), sf_j.calc_phi_h2(z), 1e-30, w);
        // phi = 1 - zeta dpsi/dzeta, with a centered difference of the psi pair
        const double h = 1e-5*std::max(1.0, std::abs(z));
        if (z - h < 0. && z + h > 0.) { continue; }
        const double dpm = (sf.calc_psi_m2(z + h) - sf.calc_psi_m2(z - h))/(2*h);
        const double dph = (sf.calc_psi_h2(z + h) - sf.calc_psi_h2(z - h))/(2*h);
        companion.cmp("phi_m2 = 1 - z psi_m2'", 1. - z*dpm, sf.calc_phi_m2(z), 1e-30, w);
        companion.cmp("phi_h2 = 1 - z psi_h2'", 1. - z*dph, sf.calc_phi_h2(z), 1e-30, w);
    }
    const bool ok_drift = drift.print(3e-3);
    const bool ok_comp  = companion.print(1e-7);
    return ok_drift && ok_comp;
}
