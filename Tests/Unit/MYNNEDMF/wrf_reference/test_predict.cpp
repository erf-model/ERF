#include "harness.H"
#include "ERF_MYNNEDMFUtils.H"
#include "ERF_MYNNEDMFPredict.H"

extern "C" void f_mym_predict (int nz, double closure, double delt, double* dz, double ust,
    double flt, double flq, double pmz, double phh, double* el, double* dfq, double* rho,
    double* pdk, double* pdt, double* pdq, double* pdc, double* qke, double* tsq, double* qsq,
    double* cov, double* s_aw, double* s_awqke, int edmf_tke, double* qwt, double* qdiss,
    int tke_budget);

MYNN_TEST(mym_predict)
{
    Report rep;
    int icase = 0;
    for (const auto& cs : cases) {
        const int nz = cs.nz;
        // Plausible inputs: diffusivity K/dz ~ q*el*0.4/dz on faces, production terms
        // from the column gradients, an updraft mass flux confined to the mixed layer
        Vec dfq(nz+1), pdk(nz+1), pdt(nz+1), pdq(nz+1), pdc(nz+1), s_aw(nz+1), s_awqke(nz+1);
        for (int k = 1; k < nz; ++k) {
            const double dzk = 0.5*(cs.dz[k] + cs.dz[k-1]);
            const double q = std::sqrt(std::max(cs.qke[k], 0.));
            const double el = std::max(cs.el[k], 1.);
            dfq[k] = el*q*0.4/dzk;
            const double duz = (std::pow(cs.u[k]-cs.u[k-1], 2) + std::pow(cs.v[k]-cs.v[k-1], 2))/(dzk*dzk);
            const double dtz = (cs.thl[k]-cs.thl[k-1])/dzk, dqz = (cs.sqw[k]-cs.sqw[k-1])/dzk;
            const double km = el*q*0.4, kh = el*q*0.5;
            pdk[k] = 2.*(km*duz - kh*c.gtr()*dtz);
            pdt[k] = 2.*kh*dtz*dtz;
            pdq[k] = 2.*kh*dqz*dqz;
            pdc[k] = 2.*kh*dtz*dqz;
        }
        dfq[0] = dfq[1];
        for (int k = 0; k <= nz; ++k) {
            const double z = cs.zw[k];
            if (k > 0 && z < cs.h_ml) {
                s_aw[k] = 0.05*std::sin(M_PI*z/cs.h_ml);
                s_awqke[k] = s_aw[k]*cs.qke[std::min(k, nz-1)]*1.2;
            }
        }
        // Surface similarity, as the WRF driver does
        double zet = 0.5*cs.dz[0]*cs.rmol;
        zet = std::min(std::max(zet, -20.), 20.);
        const double pmz = mynnedmf::phim(zet, c) - zet, phh = mynnedmf::phih(zet, c);

        const double closures[3] = {2.5, 2.6, 3.0};
        const double delts[3] = {1., 10., 60.};
        for (int opt = 0; opt < 3; ++opt) {
            const double clo = closures[(icase + opt) % 3];
            const double delt = delts[(icase/3 + opt) % 3];
            const int edmf_tke = (icase + opt) % 2;
            const int tke_budget = (icase/2 + opt) % 2;
            const std::string w = cs.label + " closure=" + std::to_string(clo) + " delt=" + std::to_string(delt)
                                + " edmf_tke=" + std::to_string(edmf_tke) + " budget=" + std::to_string(tke_budget);
            Vec F[10] = {pdk, pdt, pdq, pdc, cs.qke, cs.tsq, cs.qsq, cs.cov, Vec(nz+1, 0.), Vec(nz+1, 0.)};
            Vec C[10] = {pdk, pdt, pdq, pdc, cs.qke, cs.tsq, cs.qsq, cs.cov, Vec(nz+1, 0.), Vec(nz+1, 0.)};
            Vec dz = cs.dz, el = cs.el, rho = cs.rho, saw = s_aw, sawq = s_awqke, dfqf = dfq;
            f_mym_predict(nz, clo, delt, dz.data(), cs.ust, cs.flt, cs.flq, pmz, phh, el.data(),
                          dfqf.data(), rho.data(), F[0].data(), F[1].data(), F[2].data(), F[3].data(),
                          F[4].data(), F[5].data(), F[6].data(), F[7].data(), saw.data(), sawq.data(),
                          edmf_tke, F[8].data(), F[9].data(), tke_budget);
            HostWorkspace hw(nz, mynnedmf::mym_predict_nwork);
            mynnedmf::mym_predict(nz, clo, delt, col(dz), cs.ust, cs.flt, cs.flq, pmz, phh, col(el),
                                  col(dfqf), col(rho), col(C[0]), col(C[1]), col(C[2]), col(C[3]),
                                  col(C[4]), col(C[5]), col(C[6]), col(C[7]), col(saw), col(sawq),
                                  edmf_tke, col(C[8]), col(C[9]), tke_budget, hw.ws, c);
            const char* names[10] = {"pdk", "pdt", "pdq", "pdc", "qke", "tsq", "qsq", "cov", "qwt", "qdiss"};
            const double floors[10] = {1e-14, 1e-20, 1e-24, 1e-22, 1e-14, 1e-18, 1e-22, 1e-20, 1e-14, 1e-14};
            for (int n = 0; n < 8; ++n) { rep.cmp_col(names[n], F[n], C[n], 0, nz-1, floors[n], w); }
            if (tke_budget == 1) {
                rep.cmp_col("qwt", F[8], C[8], 0, nz-1, floors[8], w);
                rep.cmp_col("qdiss", F[9], C[9], 0, nz-2, floors[9], w);  // top cell unset in WRF
            }
            rep.get(std::string("closure ") + std::to_string(clo).substr(0, 3)).n++;
        }
        ++icase;
    }
    return rep.print(kTol);
}
