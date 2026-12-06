#include "harness.H"
#include "ERF_MYNNEDMFUtils.H"
#include "ERF_MYNNEDMFLevel2.H"
#include "ERF_MYNNEDMFLength.H"
#include "ERF_MYNNEDMFInitialize.H"
#include "ERF_MYNNEDMFTurbulence.H"

extern "C" {
void f_boulac_length (int nz, double* zw, double* dz, double* qtke, double* theta, double* lb1, double* lb2);
void f_mym_length (int nz, double xland, double* dz, double dx, double* zw, double rmo, double flt,
                   double fltv, double flq, double* vt, double* vq, double* u1, double* v1, double* qke,
                   double* dtv, double* el, double zi, double* theta, double* qkw, double psig_bl,
                   double* cldfra, int mixlength, double* edmf_w1, double* edmf_a1);
void f_mym_initialize (int nz, double xland, double* dz, double dx, double* zw, double* u, double* v,
                       double* thl, double* qw, double zi, double* theta, double* thetav, double* sh,
                       double* sm, double ust, double rmo, double* el, double* qke, double* tsq,
                       double* qsq, double* cov, double psig_bl, double* cldfra, int mixlength,
                       double* edmf_w1, double* edmf_a1, int init_qke, int spp_pbl, double* rstoch);
void f_mym_turbulence (int nz, double xland, double closure, double* dz, double dx, double* zw,
                       double* u, double* v, double* thl, double* thetav, double* ql, double* qw,
                       double* qke, double* tsq, double* qsq, double* cov, double* vt, double* vq,
                       double rmo, double flt, double fltv, double flq, double zi, double* theta,
                       double* sh, double* sm, double* el, double* dfm, double* dfh, double* dfq,
                       double* tcd, double* qcd, double* pdk, double* pdt, double* pdq, double* pdc,
                       double* qwt1d, double* qshear1d, double* qbuoy1d, double* qdiss1d, int tke_budget,
                       double psig_bl, double psig_shcu, double* cldfra, int mixlength,
                       double* edmf_w1, double* edmf_a1, double* tkeprodtd, int spp_pbl, double* rstoch);
}

namespace {

// WRF integrates the mixing-length scale up to zi + h1 (or 10 km + h1 for mixlength 0)
// without checking the column top, reading past the arrays for shallow domains.  The
// test columns are therefore extended to 12 km with 400 m cells in a stable free
// atmosphere so the Fortran stays in bounds.
Case make_tall (const Case& in, const MYNNConstants& c)
{
    Case cs = in;
    int nz = cs.nz;
    double ztop = cs.zw[nz];
    int add = 0;
    while (ztop < 12000.) { ztop += 400.; ++add; }
    const int nnz = nz + add;
    for (Vec* v : {&cs.dz, &cs.zw, &cs.u, &cs.v, &cs.w, &cs.th, &cs.tk, &cs.p, &cs.exner, &cs.rho,
                   &cs.sqv, &cs.sqc, &cs.sqi, &cs.sqs, &cs.sqw, &cs.thl, &cs.thetav, &cs.qke,
                   &cs.tsq, &cs.qsq, &cs.cov, &cs.el, &cs.sh, &cs.sm, &cs.cldfra_bl, &cs.qc_bl}) {
        const double last = (*v)[nz-1];
        v->resize(nnz + 1, 0.0);
        for (int k = nz; k < nnz; ++k) { (*v)[k] = last; }
        (*v)[nnz] = 0.0;
    }
    for (int k = nz; k < nnz; ++k) {
        cs.dz[k] = 400.;
        cs.zw[k+1] = cs.zw[k] + 400.;
        cs.th[k] = cs.th[k-1] + 0.005*400.;
        cs.sqv[k] = cs.sqv[k-1]*0.8; cs.sqc[k] = 0.; cs.cldfra_bl[k] = 0.; cs.qc_bl[k] = 0.;
        cs.sqw[k] = cs.sqv[k];
        cs.thl[k] = cs.th[k];
        cs.thetav[k] = cs.th[k]*(1. + c.p608()*cs.sqv[k]);
        cs.qke[k] = 0.02; cs.tsq[k] = 0.; cs.qsq[k] = 0.; cs.cov[k] = 0.;
    }
    cs.nz = nnz;
    return cs;
}

struct Extras {
    Vec vt, vq, edmf_a, edmf_w, tkeprodtd, rstoch, zero;
};

Extras make_extras (const Case& cs, int seed)
{
    std::mt19937_64 gen(77ull*seed + 5);
    auto U = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    Extras e;
    const int n = cs.nz + 1;
    for (Vec* v : {&e.vt, &e.vq, &e.edmf_a, &e.edmf_w, &e.tkeprodtd, &e.rstoch, &e.zero}) { v->assign(n, 0.); }
    for (int k = 0; k < cs.nz; ++k) {
        const double z = 0.5*(cs.zw[k] + cs.zw[k+1]);
        e.vt[k] = (cs.cldfra_bl[k] > 0.) ? U(-0.05, 0.05) : U(-1e-3, 1e-3);
        e.vq[k] = U(-20., 20.);
        if (cs.regime == Regime::Convective && z < cs.h_ml) {
            e.edmf_a[k] = U(0., 0.12);
            e.edmf_w[k] = U(0., 2.5);
        }
        e.tkeprodtd[k] = (z < cs.h_ml && U(0, 1) < 0.3) ? U(0., 1e-3) : 0.;
        e.rstoch[k] = U(-0.5, 0.5);
    }
    return e;
}

double col_floor (const Vec& v, int nz)
{
    double m = 0.;
    for (int k = 0; k <= nz; ++k) { m = std::max(m, std::abs(v[k])); }
    return std::max(1e-12*m, 1e-300);
}

} // namespace

MYNN_TEST(boulac_length)
{
    Report rep;
    for (const auto& c0 : cases) {
        Case cs = make_tall(c0, c);
        const int nz = cs.nz;
        Vec qtke(nz+1), lf1(nz+1), lf2(nz+1), lc1(nz+1), lc2(nz+1);
        for (int k = 0; k < nz; ++k) { qtke[k] = 0.5*cs.qke[k]; }
        f_boulac_length(nz, cs.zw.data(), cs.dz.data(), qtke.data(), cs.th.data(), lf1.data(), lf2.data());
        HostWorkspace hw(nz, mynnedmf::boulac_length_nwork);
        mynnedmf::boulac_length(nz, col(cs.zw), col(cs.dz), col(qtke), col(cs.th), col(lc1), col(lc2), c, hw.ws);
        rep.cmp_col("lb1", lf1, lc1, 0, nz-1, 1e-14, cs.label);
        rep.cmp_col("lb2", lf2, lc2, 0, nz-1, 1e-14, cs.label);
    }
    return rep.print(kTol);
}

MYNN_TEST(mym_length)
{
    Report rep;
    int seed = 0;
    for (const auto& c0 : cases) {
        Case cs = make_tall(c0, c);
        const int nz = cs.nz;
        Extras e = make_extras(cs, seed++);
        // dtv from the level-2 routine, as in mym_turbulence
        Vec dtl(nz+1), dqw(nz+1), dtv(nz+1), gm(nz+1), gh(nz+1), sm(nz+1), sh(nz+1);
        mynnedmf::mym_level2(nz, col(cs.dz), col(cs.u), col(cs.v), col(cs.thl), col(cs.thetav),
                             col(cs.sqw), col(cs.sqc), col(e.vt), col(e.vq),
                             col(dtl), col(dqw), col(dtv), col(gm), col(gh), col(sm), col(sh), c);
        double psig_bl, psig_shcu;
        mynnedmf::scale_aware(cs.dx, cs.pblh, psig_bl, psig_shcu);
        for (int ml : {0, 1, 2}) {
            const std::string w = cs.label + " ml=" + std::to_string(ml);
            Vec elf(nz+1), qkwf(nz+1), elc(nz+1), qkwc(nz+1);
            f_mym_length(nz, cs.xland, cs.dz.data(), cs.dx, cs.zw.data(), cs.rmol, cs.flt, cs.fltv, cs.flq,
                         e.vt.data(), e.vq.data(), cs.u.data(), cs.v.data(), cs.qke.data(), dtv.data(),
                         elf.data(), cs.pblh, cs.th.data(), qkwf.data(), psig_bl, cs.cldfra_bl.data(), ml,
                         e.edmf_w.data(), e.edmf_a.data());
            HostWorkspace hw(nz, mynnedmf::mym_length_nwork);
            mynnedmf::mym_length(nz, cs.xland, col(cs.dz), cs.dx, col(cs.zw), cs.rmol, cs.flt, cs.fltv, cs.flq,
                                 col(e.vt), col(e.vq), col(cs.u), col(cs.v), col(cs.qke), col(dtv),
                                 col(elc), cs.pblh, col(cs.th), col(qkwc), psig_bl, col(cs.cldfra_bl), ml,
                                 col(e.edmf_w), col(e.edmf_a), c, hw.ws);
            rep.cmp_col("el ml=" + std::to_string(ml), elf, elc, 0, nz-1, 1e-14, w);
            rep.cmp_col("qkw ml=" + std::to_string(ml), qkwf, qkwc, 0, nz-1, 1e-14, w);
        }
    }
    return rep.print(kTol);
}

MYNN_TEST(mym_initialize)
{
    Report rep;
    int seed = 0;
    for (const auto& c0 : cases) {
        Case cs = make_tall(c0, c);
        const int nz = cs.nz;
        Extras e = make_extras(cs, seed++);
        double psig_bl, psig_shcu;
        mynnedmf::scale_aware(cs.dx, cs.pblh, psig_bl, psig_shcu);
        for (int ml : {0, 1, 2}) {
            for (int iq : {0, 1}) {
                const std::string tag = " ml=" + std::to_string(ml) + " iq=" + std::to_string(iq);
                const std::string w = cs.label + tag;
                Case f = cs, g = cs;
                f_mym_initialize(nz, f.xland, f.dz.data(), f.dx, f.zw.data(), f.u.data(), f.v.data(),
                                 f.thl.data(), f.sqw.data(), f.pblh, f.th.data(), f.thetav.data(),
                                 f.sh.data(), f.sm.data(), f.ust, f.rmol, f.el.data(), f.qke.data(),
                                 f.tsq.data(), f.qsq.data(), f.cov.data(), psig_bl, f.cldfra_bl.data(), ml,
                                 e.edmf_w.data(), e.edmf_a.data(), iq, 0, e.rstoch.data());
                HostWorkspace hw(nz, mynnedmf::mym_initialize_nwork);
                mynnedmf::mym_initialize(nz, g.xland, col(g.dz), g.dx, col(g.zw), col(g.u), col(g.v),
                                         col(g.thl), col(g.sqw), g.pblh, col(g.th), col(g.thetav),
                                         col(g.sh), col(g.sm), g.ust, g.rmol, col(g.el), col(g.qke),
                                         col(g.tsq), col(g.qsq), col(g.cov), psig_bl, col(g.cldfra_bl), ml,
                                         col(e.edmf_w), col(e.edmf_a), iq != 0, 0, MYNNCol{}, c, hw.ws);
                rep.cmp_col("el" + tag, f.el, g.el, 0, nz-1, col_floor(f.el, nz), w);
                rep.cmp_col("qke" + tag, f.qke, g.qke, 0, nz-1, col_floor(f.qke, nz), w);
                rep.cmp_col("tsq" + tag, f.tsq, g.tsq, 0, nz-1, col_floor(f.tsq, nz), w);
                rep.cmp_col("qsq" + tag, f.qsq, g.qsq, 0, nz-1, col_floor(f.qsq, nz), w);
                rep.cmp_col("cov" + tag, f.cov, g.cov, 0, nz-1, col_floor(f.cov, nz), w);
                rep.cmp_col("sh" + tag, f.sh, g.sh, 0, nz-1, 1e-14, w);
                rep.cmp_col("sm" + tag, f.sm, g.sm, 0, nz-1, 1e-14, w);
            }
        }
    }
    return rep.print(kTol);
}

MYNN_TEST(mym_turbulence)
{
    Report rep;
    int seed = 0;
    for (const auto& c0 : cases) {
        Case cs = make_tall(c0, c);
        const int nz = cs.nz;
        Extras e = make_extras(cs, seed++);
        double psig_bl, psig_shcu;
        mynnedmf::scale_aware(cs.dx, cs.pblh, psig_bl, psig_shcu);
        // closure 3 also with second moments far from their level-2 balance (x0.05, x20),
        // so the realizability clip of the buoyancy flux and the counter-gradient terms act
        for (double closure : {2.5, 2.6, 3.0, 3.01, 3.02}) {
            const double msc = (closure == 3.01) ? 0.05 : (closure == 3.02) ? 20. : 1.;
            Case cm = cs;
            for (int k = 0; k <= nz; ++k) {
                cm.tsq[k] *= msc; cm.qsq[k] = cm.qsq[k]*msc + ((msc != 1.) ? 1e-8*msc : 0.);
                cm.cov[k] = cm.cov[k]*msc + ((msc != 1.) ? 1e-5*std::sqrt(msc) : 0.);
            }
            for (int ml : {0, 1, 2}) {
                for (int tb : {0, 1}) {
                    for (int spp : {0, 1}) {
                        if (spp == 1 && (tb == 1 || ml != 1)) { continue; }
                        char buf[64];
                        std::snprintf(buf, sizeof(buf), " cl=%.1f ml=%d", closure, ml);
                        const std::string tag = buf;
                        const std::string w = cs.label + tag + " tb=" + std::to_string(tb) + " spp=" + std::to_string(spp);
                        enum { DFM, DFH, DFQ, TCD, QCD, PDK, PDT, PDQ, PDC, QWT, QSH, QBU, QDI, NOUT };
                        Vec fo[NOUT], go[NOUT];
                        for (int n = 0; n < NOUT; ++n) { fo[n].assign(nz+1, 0.); go[n].assign(nz+1, 0.); }
                        Case f = cm, g = cm;
                        f_mym_turbulence(nz, f.xland, closure, f.dz.data(), f.dx, f.zw.data(), f.u.data(), f.v.data(),
                                         f.thl.data(), f.thetav.data(), f.sqc.data(), f.sqw.data(), f.qke.data(),
                                         f.tsq.data(), f.qsq.data(), f.cov.data(), e.vt.data(), e.vq.data(),
                                         f.rmol, f.flt, f.fltv, f.flq, f.pblh, f.th.data(),
                                         f.sh.data(), f.sm.data(), f.el.data(),
                                         fo[DFM].data(), fo[DFH].data(), fo[DFQ].data(), fo[TCD].data(), fo[QCD].data(),
                                         fo[PDK].data(), fo[PDT].data(), fo[PDQ].data(), fo[PDC].data(),
                                         fo[QWT].data(), fo[QSH].data(), fo[QBU].data(), fo[QDI].data(), tb,
                                         psig_bl, psig_shcu, f.cldfra_bl.data(), ml, e.edmf_w.data(), e.edmf_a.data(),
                                         e.tkeprodtd.data(), spp, e.rstoch.data());
                        HostWorkspace hw(nz, mynnedmf::mym_turbulence_nwork);
                        mynnedmf::mym_turbulence(nz, g.xland, closure, col(g.dz), g.dx, col(g.zw), col(g.u), col(g.v),
                                                 col(g.thl), col(g.thetav), col(g.sqc), col(g.sqw), col(g.qke),
                                                 col(g.tsq), col(g.qsq), col(g.cov), col(e.vt), col(e.vq),
                                                 g.rmol, g.flt, g.fltv, g.flq, g.pblh, col(g.th),
                                                 col(g.sh), col(g.sm), col(g.el),
                                                 col(go[DFM]), col(go[DFH]), col(go[DFQ]), col(go[TCD]), col(go[QCD]),
                                                 col(go[PDK]), col(go[PDT]), col(go[PDQ]), col(go[PDC]),
                                                 col(go[QSH]), col(go[QBU]), tb,
                                                 psig_bl, psig_shcu, col(g.cldfra_bl), ml, col(e.edmf_w), col(e.edmf_a),
                                                 col(e.tkeprodtd), spp, spp ? col(e.rstoch) : MYNNCol{}, c, hw.ws);
                        const char* names[NOUT] = {"dfm", "dfh", "dfq", "tcd", "qcd", "pdk", "pdt", "pdq", "pdc",
                                                   "qwt1d", "qshear1d", "qbuoy1d", "qdiss1d"};
                        for (int n = 0; n < NOUT; ++n) {
                            rep.cmp_col(std::string(names[n]) + tag, fo[n], go[n], 0, nz-1, col_floor(fo[n], nz), w);
                        }
                        rep.cmp_col("el" + tag, f.el, g.el, 0, nz-1, 1e-14, w);
                        rep.cmp_col("sh" + tag, f.sh, g.sh, 0, nz-1, 1e-14, w);
                        rep.cmp_col("sm" + tag, f.sm, g.sm, 0, nz-1, 1e-14, w);
                    }
                }
            }
        }
    }
    return rep.print(kTol);
}
