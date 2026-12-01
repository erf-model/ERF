// End to end: the native column driver against WRF's mynn_bl_driver, several steps
#include "harness.H"
#include "ERF_MYNNEDMFDriver.H"
#include <cstdlib>

extern "C" void f_mynn_driver(int nz, int initflag, double delt, double dx, double xland, double ust,
    double hfx, double qfx, double ts, double ps, double wspd, double uoce, double voce,
    double* dz, double* u, double* v, double* w, double* th, double* sqv, double* sqc, double* sqi,
    double* sqs, double* qnc, double* qni, double* qnwfa, double* qnifa, double* qnbca, double* ozone,
    double* p, double* exner, double* rho, double* tk,
    double* qke, double* tsq, double* qsq, double* cov, double* el, double* sh, double* sm,
    double* qc_bl, double* qi_bl, double* cldfra_bl, double* rmol, double* pblh, int* kpbl,
    double* exch_m, double* exch_h, double* du, double* dv, double* dth, double* dqv, double* dqc,
    double* dqi, double* dqs, double* dqnc, double* dqni, double* dqnwfa, double* dqnifa,
    double* dqnbca, double* dozone,
    double* edmf_a, double* edmf_w, double* edmf_qt, double* edmf_thl, double* edmf_ent,
    double* edmf_qc, double* sub_thl, double* sub_sqv, double* det_thl, double* det_sqv,
    double* maxwidth, double* maxmf, double* ztop, int* ktop, int* iopt, double closure, int* iflag,
    double* rthraten);

namespace {

struct DriverRun
{
    int nz;
    // state
    Vec qke, tsq, qsq, cov, el, sh, sm, qc_bl, qi_bl, cldfra_bl;
    double rmol, pblh; int kpbl;
    // outputs
    Vec exch_m, exch_h, du, dv, dth, dqv, dqc, dqi, dqs, dqnc, dqni, dqnwfa, dqnifa, dqnbca, dozone;
    Vec edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, sub_thl, sub_sqv, det_thl, det_sqv;
    double maxwidth = 0, maxmf = 0, ztop = 0; int ktop = 0;

    explicit DriverRun (const Case& cs) : nz(cs.nz)
    {
        for (Vec* v : {&qke, &tsq, &qsq, &cov, &el, &sh, &sm, &qc_bl, &qi_bl, &cldfra_bl,
                       &exch_m, &exch_h, &du, &dv, &dth, &dqv, &dqc, &dqi, &dqs, &dqnc, &dqni,
                       &dqnwfa, &dqnifa, &dqnbca, &dozone, &edmf_a, &edmf_w, &edmf_qt, &edmf_thl,
                       &edmf_ent, &edmf_qc, &sub_thl, &sub_sqv, &det_thl, &det_sqv}) {
            v->assign(nz + 1, 0.0);
        }
        rmol = cs.rmol; pblh = 0.; kpbl = 0;
    }
#ifdef MYNN_WORKSPACE_POISON
    // ERF hands the step uninitialized output columns: every output it is compared on must
    // be written
    void poison_outputs () {
        for (Vec* v : {&exch_m, &exch_h, &du, &dv, &dth, &dqv, &dqc, &dqi, &dqs, &dqnc, &dqni,
                       &dqnwfa, &dqnifa, &dqnbca, &dozone, &edmf_a, &edmf_w, &edmf_qt, &edmf_thl,
                       &edmf_ent, &edmf_qc, &sub_thl, &sub_sqv, &det_thl, &det_sqv}) {
            for (int k = 0; k < nz; ++k) { (*v)[k] = std::nan(""); }
        }
    }
#endif
};

struct Inputs
{
    Vec sqi, sqs, qnc, qni, qnwfa, qnifa, qnbca, ozone, rthraten;
    explicit Inputs (const Case& cs)
    {
        const int nz = cs.nz;
        for (Vec* v : {&sqi, &sqs, &qnc, &qni, &qnwfa, &qnifa, &qnbca, &ozone, &rthraten}) { v->assign(nz + 1, 0.0); }
        for (int k = 0; k < nz; ++k) {
            const double z = 0.5*(cs.zw[k] + cs.zw[k+1]);
            sqi[k]   = (z > 0.6*cs.h_ml && z < 1.2*cs.h_ml) ? 2e-6*(1 + std::sin(0.7*k)) : 0.;
            sqs[k]   = 0.5*sqi[k];
            qnc[k]   = 1e8*cs.sqc[k]/(cs.sqc[k] + 1e-4);
            qni[k]   = 1e5*sqi[k]/(sqi[k] + 1e-6);
            qnwfa[k] = 1e9*std::exp(-z/2000.);
            qnifa[k] = 1e6*std::exp(-z/3000.);
            qnbca[k] = 1e7*std::exp(-z/1500.);
            ozone[k] = 5e-8*(1. + z/5000.);
            // longwave cooling of a few K/day at the top of the moist layer, weak elsewhere
            rthraten[k] = (z > 0.8*cs.h_ml && z < 1.1*cs.h_ml) ? -1e-4 : -1e-5;
        }
    }
};

struct OptionSet { const char* name; mynnedmf::MYNNOptions opt; mynnedmf::MYNNTendFlags flag; };

std::vector<OptionSet> option_sets ()
{
    std::vector<OptionSet> sets;
    mynnedmf::MYNNOptions base;
#ifdef MYNN_WRF_TOPDOWN
    base.topdown = 1;   // the WRF module is built with bl_mynn_topdown = 1 (make TOPDOWN=1)
#endif
    mynnedmf::MYNNTendFlags fl;
    fl.qc = true; fl.qi = true;
    sets.push_back({"default", base, fl});

    { auto o = base; o.closure = 2.5; sets.push_back({"closure2.5", o, fl}); }
    { auto o = base; o.closure = 3.0; sets.push_back({"closure3.0", o, fl}); }
    { auto o = base; o.mixlength = 2; sets.push_back({"mixlength2", o, fl}); }
    { auto o = base; o.edmf = 0; sets.push_back({"no-edmf", o, fl}); }
    { auto o = base; o.edmf_mom = 0; o.edmf_tke = 1; sets.push_back({"edmf_tke", o, fl}); }
    { auto o = base; o.cloudpdf = 1; o.mixqt = 1; sets.push_back({"cloudpdf1-mixqt", o, fl}); }
    { auto o = base; o.cloudpdf = 0; o.cloudmix = 0; o.icloud_bl = 0; sets.push_back({"cloudpdf0-nomix", o, fl}); }
    {
        auto o = base; o.mixscalars = 1;
        mynnedmf::MYNNTendFlags all;
        all.qc = all.qi = all.qnc = all.qni = all.qs = true;
        all.qnwfa = all.qnifa = all.qnbca = all.ozone = true;
        sets.push_back({"all-scalars", o, all});
    }
    return sets;
}


void run_fortran_step (Case& cs, Inputs& ex, DriverRun& F, int step, double delt, double wspd,
                       int* iopt, double closure, int* iflag)
{
                f_mynn_driver(cs.nz, step == 0 ? 1 : 0, delt, cs.dx, cs.xland, cs.ust, cs.hfx, cs.qfx,
                    cs.ts, cs.ps, wspd, 0., 0.,
                    cs.dz.data(), cs.u.data(), cs.v.data(), cs.w.data(), cs.th.data(), cs.sqv.data(),
                    cs.sqc.data(), ex.sqi.data(), ex.sqs.data(), ex.qnc.data(), ex.qni.data(),
                    ex.qnwfa.data(), ex.qnifa.data(), ex.qnbca.data(), ex.ozone.data(),
                    cs.p.data(), cs.exner.data(), cs.rho.data(), cs.tk.data(),
                    F.qke.data(), F.tsq.data(), F.qsq.data(), F.cov.data(), F.el.data(), F.sh.data(),
                    F.sm.data(), F.qc_bl.data(), F.qi_bl.data(), F.cldfra_bl.data(), &F.rmol, &F.pblh, &F.kpbl,
                    F.exch_m.data(), F.exch_h.data(), F.du.data(), F.dv.data(), F.dth.data(), F.dqv.data(),
                    F.dqc.data(), F.dqi.data(), F.dqs.data(), F.dqnc.data(), F.dqni.data(), F.dqnwfa.data(),
                    F.dqnifa.data(), F.dqnbca.data(), F.dozone.data(),
                    F.edmf_a.data(), F.edmf_w.data(), F.edmf_qt.data(), F.edmf_thl.data(), F.edmf_ent.data(),
                    F.edmf_qc.data(), F.sub_thl.data(), F.sub_sqv.data(), F.det_thl.data(), F.det_sqv.data(),
                    &F.maxwidth, &F.maxmf, &F.ztop, &F.ktop, iopt, closure, iflag,
                    ex.rthraten.data());
}

} // namespace

MYNN_TEST(mynn_column_driver)
{
    Report rep;
    constexpr int nsteps = 4;
    const auto sets = option_sets();
    int nplume = 0;

    for (const auto& os : sets) {
        const auto& opt = os.opt;
        int iopt[10] = {opt.cloudpdf, opt.mixlength, opt.icloud_bl, opt.edmf, opt.edmf_mom,
                        opt.edmf_tke, opt.mixscalars, opt.cloudmix, opt.mixqt, opt.tke_budget};
        const auto& fl = os.flag;
        int iflag[9] = {fl.qc, fl.qi, fl.qnc, fl.qni, fl.qs, fl.qnwfa, fl.qnifa, fl.qnbca, fl.ozone};

        for (const auto& cs0 : cases) {
            Case cs = cs0;
            Inputs ex(cs);
            DriverRun F(cs), C(cs);
            const double delt = 30.0;
            const double wspd = std::max(std::hypot(cs.u[0], cs.v[0]), 0.1);
            HostWorkspace hw(cs.nz, std::max(mynnedmf::mynn_column_step_nwork, mynnedmf::mynn_column_init_nwork));
            const std::string where0 = std::string(os.name) + " " + cs.label;

            for (int step = 0; step < nsteps; ++step) {
                const std::string where = where0 + " step " + std::to_string(step);
                run_fortran_step(cs, ex, F, step, delt, wspd, iopt, opt.closure, iflag);

                mynnedmf::MYNNColumnInput in;
                in.dz = col(cs.dz); in.u = col(cs.u); in.v = col(cs.v); in.w = col(cs.w);
                in.th = col(cs.th); in.tk = col(cs.tk); in.p = col(cs.p); in.exner = col(cs.exner);
                in.rho = col(cs.rho); in.sqv = col(cs.sqv); in.sqc = col(cs.sqc);
                in.sqi = col(ex.sqi); in.sqs = col(ex.sqs); in.qnc = col(ex.qnc); in.qni = col(ex.qni);
                in.qnwfa = col(ex.qnwfa); in.qnifa = col(ex.qnifa); in.qnbca = col(ex.qnbca);
                in.ozone = col(ex.ozone); in.rthraten = col(ex.rthraten);
                in.dx = cs.dx; in.xland = cs.xland; in.ust = cs.ust; in.hfx = cs.hfx; in.qfx = cs.qfx;
                in.ts = cs.ts; in.ps = cs.ps; in.wspd = wspd;

                mynnedmf::MYNNColumnState st;
                st.qke = col(C.qke); st.el = col(C.el); st.sh = col(C.sh); st.sm = col(C.sm);
                st.tsq = col(C.tsq); st.qsq = col(C.qsq); st.cov = col(C.cov);
                st.qc_bl = col(C.qc_bl); st.qi_bl = col(C.qi_bl); st.cldfra_bl = col(C.cldfra_bl);
                st.pblh = C.pblh; st.rmol = C.rmol; st.kpbl = C.kpbl;

#ifdef MYNN_WORKSPACE_POISON
                C.poison_outputs();
                // ERF's input box has an unfilled slot at k = nz
                for (Vec* pv : {&cs.dz, &cs.u, &cs.v, &cs.w, &cs.th, &cs.tk, &cs.p, &cs.exner, &cs.rho,
                                &cs.sqv, &cs.sqc, &ex.sqi, &ex.sqs, &ex.qnc, &ex.qni, &ex.qnwfa,
                                &ex.qnifa, &ex.qnbca, &ex.ozone}) {
                    (*pv)[cs.nz] = std::nan("");
                }
#endif
                mynnedmf::MYNNColumnOutput out;
                out.exch_m = col(C.exch_m); out.exch_h = col(C.exch_h);
                out.du = col(C.du); out.dv = col(C.dv); out.dth = col(C.dth); out.dqv = col(C.dqv);
                out.dqc = col(C.dqc); out.dqi = col(C.dqi); out.dqs = col(C.dqs);
                out.dqnc = col(C.dqnc); out.dqni = col(C.dqni); out.dqnwfa = col(C.dqnwfa);
                out.dqnifa = col(C.dqnifa); out.dqnbca = col(C.dqnbca); out.dozone = col(C.dozone);
                out.edmf_a = col(C.edmf_a); out.edmf_w = col(C.edmf_w); out.edmf_qt = col(C.edmf_qt);
                out.edmf_thl = col(C.edmf_thl); out.edmf_ent = col(C.edmf_ent); out.edmf_qc = col(C.edmf_qc);
                out.sub_thl = col(C.sub_thl); out.sub_sqv = col(C.sub_sqv);
                out.det_thl = col(C.det_thl); out.det_sqv = col(C.det_sqv);

                if (step == 0) {
                    mynnedmf::mynn_column_init(cs.nz, in, st, opt, fl.qi, true, hw.ws, c);
                }
                mynnedmf::mynn_column_step(cs.nz, delt, in, st, out, fl, opt, true, hw.ws, c);
                C.pblh = st.pblh; C.rmol = st.rmol; C.kpbl = st.kpbl;
                C.maxwidth = out.maxwidth; C.maxmf = out.maxmf; C.ztop = out.ztop; C.ktop = out.ktop;
                if (step == 0 && out.ktop >= 0) { ++nplume; }

                const int n = cs.nz - 1;
                rep.cmp("pblh", F.pblh, C.pblh, 1e-30, where);
                rep.cmp("kpbl (0-based + 1)", F.kpbl, C.kpbl + 1, 1e-30, where);
                rep.cmp("rmol", F.rmol, C.rmol, 1e-30, where);
                rep.cmp("ktop (0-based + 1)", F.ktop, C.ktop + 1, 1e-30, where);
                rep.cmp("maxmf", F.maxmf, C.maxmf, 1e-30, where);
                rep.cmp("maxwidth", F.maxwidth, C.maxwidth, 1e-30, where);
                rep.cmp("ztop", F.ztop, C.ztop, 1e-30, where);

                rep.cmp_col("qke", F.qke, C.qke, 0, n, 1e-30, where);
                rep.cmp_col("el", F.el, C.el, 0, n, 1e-30, where);
                rep.cmp_col("sh", F.sh, C.sh, 0, n, 1e-30, where);
                rep.cmp_col("sm", F.sm, C.sm, 0, n, 1e-30, where);
                rep.cmp_col("tsq", F.tsq, C.tsq, 0, n, 1e-20, where);
                rep.cmp_col("qsq", F.qsq, C.qsq, 0, n, 1e-20, where);
                rep.cmp_col("cov", F.cov, C.cov, 0, n, 1e-20, where);
                rep.cmp_col("qc_bl", F.qc_bl, C.qc_bl, 0, n, 1e-20, where);
                rep.cmp_col("qi_bl", F.qi_bl, C.qi_bl, 0, n, 1e-20, where);
                rep.cmp_col("cldfra_bl", F.cldfra_bl, C.cldfra_bl, 0, n, 1e-20, where);

                rep.cmp_col("exch_m", F.exch_m, C.exch_m, 0, n, 1e-30, where);
                rep.cmp_col("exch_h", F.exch_h, C.exch_h, 0, n, 1e-30, where);

                rep.cmp_col_scaled("du", F.du, C.du, 0, n, 1e-20, where);
                rep.cmp_col_scaled("dv", F.dv, C.dv, 0, n, 1e-20, where);
                rep.cmp_col_scaled("dth", F.dth, C.dth, 0, n, 1e-20, where);
                rep.cmp_col_scaled("dqv", F.dqv, C.dqv, 0, n, 1e-12, where);
                if (opt.cloudmix > 0) {
                    if (fl.qc) { rep.cmp_col_scaled("dqc", F.dqc, C.dqc, 0, n, 1e-12, where); }
                    if (fl.qi) { rep.cmp_col_scaled("dqi", F.dqi, C.dqi, 0, n, 1e-12, where); }
                    if (fl.qs) { rep.cmp_col_scaled("dqs", F.dqs, C.dqs, 0, n, 1e-12, where); }
                    if (opt.mixscalars > 0) {
                        if (fl.qnc) { rep.cmp_col_scaled("dqnc", F.dqnc, C.dqnc, 0, n, 1e-10, where); }
                        if (fl.qni) { rep.cmp_col_scaled("dqni", F.dqni, C.dqni, 0, n, 1e-10, where); }
                        if (fl.qnwfa) { rep.cmp_col_scaled("dqnwfa", F.dqnwfa, C.dqnwfa, 0, n, 1e-10, where); }
                        if (fl.qnifa) { rep.cmp_col_scaled("dqnifa", F.dqnifa, C.dqnifa, 0, n, 1e-10, where); }
                        if (fl.qnbca) { rep.cmp_col_scaled("dqnbca", F.dqnbca, C.dqnbca, 0, n, 1e-10, where); }
                    }
                }
                rep.cmp_col_scaled("dozone", F.dozone, C.dozone, 0, n, 1e-30, where);

                if (opt.edmf > 0) {
                    rep.cmp_col("edmf_a", F.edmf_a, C.edmf_a, 0, n, 1e-30, where);
                    rep.cmp_col("edmf_w", F.edmf_w, C.edmf_w, 0, n, 1e-30, where);
                    rep.cmp_col("edmf_qt", F.edmf_qt, C.edmf_qt, 0, n, 1e-30, where);
                    rep.cmp_col("edmf_thl", F.edmf_thl, C.edmf_thl, 0, n, 1e-30, where);
                    rep.cmp_col("edmf_ent", F.edmf_ent, C.edmf_ent, 0, n, 1e-30, where);
                    rep.cmp_col("edmf_qc", F.edmf_qc, C.edmf_qc, 0, n, 1e-30, where);
                    rep.cmp_col("sub_thl", F.sub_thl, C.sub_thl, 0, n, 1e-20, where);
                    rep.cmp_col("sub_sqv", F.sub_sqv, C.sub_sqv, 0, n, 1e-24, where);
                    rep.cmp_col("det_thl", F.det_thl, C.det_thl, 0, n, 1e-20, where);
                    rep.cmp_col("det_sqv", F.det_sqv, C.det_sqv, 0, n, 1e-24, where);
                }
            }
        }
    }
    std::printf("  (%d of %zu option-set x column runs have plumes on the first step)\n",
                nplume, sets.size()*cases.size());
    return rep.print(kTol);
}

// --- gtest fixtures: WRF mynn_bl_driver results for a few columns -------------------
// Written only when MYNN_FIXTURE_DIR is set; read by Tests/Unit/MYNNEDMF.

namespace {

void put (std::FILE* f, const char* key, const Vec& v, int n, const char* fmt)
{
    std::fprintf(f, "%s:", key);
    for (int k = 0; k < n; ++k) { std::fprintf(f, " "); std::fprintf(f, fmt, v[k]); }
    std::fprintf(f, "\n");
}

void put (std::FILE* f, const char* key, double x) { std::fprintf(f, "%s: %.17g\n", key, x); }

} // namespace

MYNN_TEST(write_fixtures)
{
    const char* dir = std::getenv("MYNN_FIXTURE_DIR");
    if (!dir) { std::printf("  (skipped: MYNN_FIXTURE_DIR not set)\n"); return true; }

    const auto sets = option_sets();
    auto find_set = [&](const char* name) -> const OptionSet& {
        for (const auto& s : sets) { if (std::string(s.name) == name) { return s; } }
        std::abort();
    };
    struct Pick { Regime r; bool moist; const char* set; };
#ifdef MYNN_WRF_TOPDOWN
    // Built with bl_mynn_topdown = 1 (make TOPDOWN=1): only the top-down fixtures
    const Pick picks[] = {
        {Regime::Convective, true,  "default"},    {Regime::Stable,     true,  "default"},
    };
    const std::string prefix = "topdown_";
#else
    const std::string prefix = "";
    const Pick picks[] = {
        {Regime::Convective, true,  "default"},    {Regime::Convective, false, "default"},
        {Regime::Stable,     false, "default"},    {Regime::Stable,     true,  "default"},
        {Regime::Neutral,    true,  "default"},    {Regime::Convective, true,  "closure3.0"},
        {Regime::Convective, true,  "all-scalars"},{Regime::Convective, false, "mixlength2"},
    };
#endif
    constexpr int nsteps = 2;
    const double delt = 30.0;
    int nwritten = 0;

    for (const auto& pk : picks) {
        const auto& os = find_set(pk.set);
        const auto& opt = os.opt; const auto& fl = os.flag;
        int iopt[10] = {opt.cloudpdf, opt.mixlength, opt.icloud_bl, opt.edmf, opt.edmf_mom,
                        opt.edmf_tke, opt.mixscalars, opt.cloudmix, opt.mixqt, opt.tke_budget};
        int iflag[9] = {fl.qc, fl.qi, fl.qnc, fl.qni, fl.qs, fl.qnwfa, fl.qnifa, fl.qnbca, fl.ozone};

        // Smallest column (fewest levels) among the seeds, with plumes if convective
        Case best; int best_nz = 1 << 30;
        for (int seed = 0; seed < 40; ++seed) {
            Case cs = make_case(seed, pk.r, pk.moist, c);
            if (!prefix.empty()) { cs.xland = 2.0; }   // top-down mixing is (nearly) off over land
            if (cs.nz >= best_nz) { continue; }
            if ((pk.r == Regime::Convective && opt.edmf > 0) || !prefix.empty()) {
                Inputs ex(cs); DriverRun F(cs);
                run_fortran_step(cs, ex, F, 0, delt, std::max(std::hypot(cs.u[0], cs.v[0]), 0.1), iopt, opt.closure, iflag);
                if (pk.r == Regime::Convective && opt.edmf > 0 && F.ktop <= 0) { continue; }
                if (!prefix.empty()) {
                    // topdown_cloudrad's trigger: cloud within kpbl-2..kpbl+3 (1-based)
                    bool cloud = false;
                    for (int k = std::max(0, F.kpbl-3); k <= std::min(F.kpbl+2, cs.nz-1); ++k) {
                        cloud = cloud || cs.sqc[k] > 1e-6 || F.cldfra_bl[k] > 0.5;
                    }
                    if (!cloud) { continue; }
                }
            }
            best = cs; best_nz = cs.nz;
        }
        Case cs = best;
        Inputs ex(cs);
        DriverRun F(cs);
        const double wspd = std::max(std::hypot(cs.u[0], cs.v[0]), 0.1);

        const std::string path = std::string(dir) + "/" + prefix + pk.set + "_" + cs.label + ".txt";
        std::FILE* f = std::fopen(path.c_str(), "w");
        std::fprintf(f, "# WRF v4.6.1 mynn_bl_driver (module_bl_mynn.F, double precision), one column,\n"
                        "# %d steps of %g s from initflag = 1.  Generated by the MYNN-EDMF port harness.\n"
                        "# Profiles bottom up, cells 0..nz-1; kpbl and ktop are WRF's 1-based indices.\n",
                     nsteps, delt);
        const int nz = cs.nz;
        put(f, "nz", nz); put(f, "nsteps", nsteps); put(f, "delt", delt);
        put(f, "dx", cs.dx); put(f, "xland", cs.xland); put(f, "ust", cs.ust); put(f, "hfx", cs.hfx);
        put(f, "qfx", cs.qfx); put(f, "ts", cs.ts); put(f, "ps", cs.ps); put(f, "wspd", wspd);
        put(f, "rmol", cs.rmol);
        put(f, "closure", opt.closure);
        put(f, "topdown", opt.topdown);
        for (int n = 0; n < 10; ++n) {
            static const char* on[10] = {"cloudpdf", "mixlength", "icloud_bl", "edmf", "edmf_mom",
                                         "edmf_tke", "mixscalars", "cloudmix", "mixqt", "tke_budget"};
            put(f, on[n], iopt[n]);
        }
        for (int n = 0; n < 9; ++n) {
            static const char* fn[9] = {"flag_qc", "flag_qi", "flag_qnc", "flag_qni", "flag_qs",
                                        "flag_qnwfa", "flag_qnifa", "flag_qnbca", "flag_ozone"};
            put(f, fn[n], iflag[n]);
        }
        const char* g = "%.17g";
        put(f, "dz", cs.dz, nz, g); put(f, "u", cs.u, nz, g); put(f, "v", cs.v, nz, g);
        put(f, "w", cs.w, nz, g); put(f, "th", cs.th, nz, g); put(f, "tk", cs.tk, nz, g);
        put(f, "p", cs.p, nz, g); put(f, "exner", cs.exner, nz, g); put(f, "rho", cs.rho, nz, g);
        put(f, "sqv", cs.sqv, nz, g); put(f, "sqc", cs.sqc, nz, g); put(f, "sqi", ex.sqi, nz, g);
        put(f, "sqs", ex.sqs, nz, g); put(f, "qnc", ex.qnc, nz, g); put(f, "qni", ex.qni, nz, g);
        put(f, "qnwfa", ex.qnwfa, nz, g); put(f, "qnifa", ex.qnifa, nz, g);
        put(f, "qnbca", ex.qnbca, nz, g); put(f, "ozone", ex.ozone, nz, g);
        put(f, "rthraten", ex.rthraten, nz, g);

        const char* o = "%.13e";
        for (int step = 0; step < nsteps; ++step) {
            run_fortran_step(cs, ex, F, step, delt, wspd, iopt, opt.closure, iflag);
            const std::string s = "s" + std::to_string(step) + "_";
            auto P = [&](const char* key, const Vec& v) { put(f, (s + key).c_str(), v, nz, o); };
            put(f, (s + "pblh").c_str(), F.pblh); put(f, (s + "kpbl").c_str(), F.kpbl);
            put(f, (s + "rmol").c_str(), F.rmol); put(f, (s + "ktop").c_str(), F.ktop);
            put(f, (s + "maxmf").c_str(), F.maxmf);
            P("qke", F.qke); P("el", F.el); P("sh", F.sh); P("sm", F.sm);
            P("tsq", F.tsq); P("qsq", F.qsq); P("cov", F.cov);
            P("qc_bl", F.qc_bl); P("qi_bl", F.qi_bl); P("cldfra_bl", F.cldfra_bl);
            P("exch_m", F.exch_m); P("exch_h", F.exch_h);
            P("du", F.du); P("dv", F.dv); P("dth", F.dth); P("dqv", F.dqv); P("dqc", F.dqc);
            P("edmf_a", F.edmf_a); P("edmf_w", F.edmf_w); P("edmf_thl", F.edmf_thl);
        }
        std::fclose(f);
        std::printf("  wrote %s (nz=%d, ktop=%d)\n", path.c_str(), nz, F.ktop);
        ++nwritten;
    }
    return nwritten == int(sizeof(picks)/sizeof(picks[0]));
}
