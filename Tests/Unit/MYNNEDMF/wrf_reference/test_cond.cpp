#include "harness.H"
#include "ERF_MYNNEDMFCondensation.H"

extern "C" void f_mym_condensation (int nz, double dx, double* dz, double* zw, double xland,
    double* thl, double* qw, double* qv, double* qc, double* qi, double* qs, double* p, double* exner,
    double* tsq, double* qsq, double* cov, double* sh, double* el, int cloudpdf,
    double* qc_bl1d, double* qi_bl1d, double* cldfra_bl1d, double pblh1, double hfx1,
    double* vt, double* vq, double* th, double* sgm, double rmo, int spp_pbl, double* rstoch_col);

// Cold variant of a case: cooled by 45 K (ice-phase and mixed-phase temperatures), with
// resolved ice/snow and liquid above the PBL so the RH hacks of cloudpdf 2 are exercised
static Case make_cold (const Case& in, const MYNNConstants& c)
{
    Case cs = in;
    cs.label += "-cold";
    for (int k = 0; k < cs.nz; ++k) {
        cs.th[k] -= 45.;
        cs.tk[k] = cs.th[k]*cs.exner[k];
        const double qs = mynnedmf::qsat_blend(cs.tk[k], cs.p[k], c);
        cs.sqv[k] = qs*(0.7 + 0.4*std::fabs(std::sin(0.37*k)));
        cs.sqi[k] = (k % 4 == 0) ? 2e-6*(1 + k % 3) : 0.;
        cs.sqs[k] = (k % 5 == 1) ? 5e-7 : 0.;
        cs.sqc[k] = (k % 6 == 2) ? 3e-6 : 0.;
        cs.sqw[k] = cs.sqv[k] + cs.sqc[k] + cs.sqi[k];
        cs.thl[k] = cs.th[k] - c.xlvcp()/cs.exner[k]*cs.sqc[k] - c.xlscp()/cs.exner[k]*cs.sqi[k];
        cs.qsq[k] = 1e-8*(k % 7);
        cs.tsq[k] = 0.02*(k % 3);
        cs.cov[k] = 1e-5*((k % 5) - 2);
    }
    return cs;
}

MYNN_TEST(mym_condensation)
{
    Report rep;
    std::vector<Case> all = cases;
    for (const auto& cs : cases) { all.push_back(make_cold(cs, c)); }
    for (const auto& base : all) {
        for (int pdf : {0, 1, 2, -1, -2}) {
            for (int spp : {0, 1}) {
                if (spp == 1 && pdf != 2) { continue; }
                Case w = base;
                const int nz = w.nz;
                Vec rst(nz+1, 0.0);
                for (int k = 0; k < nz; ++k) { rst[k] = spp ? 0.5*std::sin(0.7*k) : 0.0; }
                Vec out_f[6], out_c[6];  // qc_bl, qi_bl, cldfra, vt, vq, sgm
                for (int n = 0; n < 6; ++n) { out_f[n].assign(nz+1, 0.); }
                for (int k = 0; k < nz; ++k) { out_f[5][k] = 1e-4*(k % 3); }  // sgm is inout
                for (int n = 0; n < 6; ++n) { out_c[n] = out_f[n]; }
                Vec sh = w.sh, el = w.el, zw = w.zw;
                f_mym_condensation(nz, w.dx, w.dz.data(), zw.data(), w.xland, w.thl.data(), w.sqw.data(),
                    w.sqv.data(), w.sqc.data(), w.sqi.data(), w.sqs.data(), w.p.data(), w.exner.data(),
                    w.tsq.data(), w.qsq.data(), w.cov.data(), sh.data(), el.data(), pdf,
                    out_f[0].data(), out_f[1].data(), out_f[2].data(), w.pblh, w.hfx,
                    out_f[3].data(), out_f[4].data(), w.th.data(), out_f[5].data(), w.rmol, spp, rst.data());
                HostWorkspace hw(nz, 1);
                mynnedmf::mym_condensation(nz, col(w.dz), w.xland, col(w.thl), col(w.sqw), col(w.sqv),
                    col(w.sqc), col(w.sqi), col(w.sqs), col(w.p), col(w.exner),
                    col(w.tsq), col(w.qsq), col(w.cov), col(sh), col(el), pdf,
                    col(out_c[0]), col(out_c[1]), col(out_c[2]), w.pblh,
                    col(out_c[3]), col(out_c[4]), col(w.th), col(out_c[5]),
                    spp, spp ? col(rst) : MYNNCol{}, c);
                const char* names[6] = {"qc_bl", "qi_bl", "cldfra_bl", "vt", "vq", "sgm"};
                const double floors[6] = {1e-14, 1e-14, 1e-14, 1e-14, 1e-12, 1e-14};
                const std::string where = w.label + " pdf=" + std::to_string(pdf) + " spp=" + std::to_string(spp);
                for (int n = 0; n < 6; ++n) {
                    rep.cmp_col(std::string(names[n]) + ".pdf" + std::to_string(pdf), out_f[n], out_c[n],
                                0, nz-1, floors[n], where);
                }
            }
        }
    }
    return rep.print(kTol);
}
