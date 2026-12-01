#include "harness.H"
#include "ERF_MYNNEDMFLevel2.H"
#include "ERF_MYNNEDMFTopdown.H"

extern "C" void f_topdown_cloudrad (int nz, double* dz1, double* zw, double fltv, double xland, int kpbl,
                                    double pblh, double* sqc, double* sqi, double* sqw, double* thl,
                                    double* th1, double* ex1, double* p1, double* rho1, double* thetav,
                                    double* cldfra, double* rthraten, double* maxkh, double* khtopdown,
                                    double* tkeprodtd);

// Columns with a cloud layer and strong longwave cooling at the PBL top (and some without
// cloud, where nothing should happen), over land and water
MYNN_TEST(topdown_cloudrad)
{
    Report rep;
    int nactive = 0;
    for (const auto& cs0 : cases) {
        for (int variant = 0; variant < 3; ++variant) {
            Case cs = cs0;
            const int nz = cs.nz;
            double zi; int kzi;
            mynnedmf::get_pblh(nz, zi, kzi, col(cs.thetav), col(cs.qke), col(cs.zw), col(cs.dz), cs.xland);
            Vec sqc(cs.sqc), cf(nz+1, 0.), rth(nz+1, 0.);
            for (int k = 0; k < nz; ++k) {
                const int d = k - kzi;
                if (variant > 0 && d >= -2 && d <= 0) { sqc[k] = 3e-4*(1. + 0.2*d); cf[k] = 0.8; }
                // cooling of a few K/day peaking at the cloud top, slight warming below
                rth[k] = (d == 0 || d == 1) ? -(variant == 2 ? 3e-4 : 8e-5) : (d < 0 ? 5e-6 : -1e-5);
            }
            if (variant == 2) { cs.xland = 3. - cs.xland; }  // the other surface
            Vec sqw(nz+1); for (int k = 0; k < nz; ++k) { sqw[k] = cs.sqv[k] + sqc[k]; }
            Vec khf(nz+1, 0.), tkf(nz+1, 0.), khc(nz+1, 0.), tkc(nz+1, 0.);
            double maxf, maxc;
            f_topdown_cloudrad(nz, cs.dz.data(), cs.zw.data(), cs.fltv, cs.xland, kzi + 1, zi, sqc.data(),
                               cs.sqi.data(), sqw.data(), cs.thl.data(), cs.th.data(), cs.exner.data(),
                               cs.p.data(), cs.rho.data(), cs.thetav.data(), cf.data(), rth.data(),
                               &maxf, khf.data(), tkf.data());
            mynnedmf::topdown_cloudrad(nz, col(cs.dz), col(cs.zw), cs.fltv, cs.xland, kzi, zi, col(sqc),
                                       col(cs.sqi), col(sqw), col(cs.thl), col(cs.th), col(cs.exner),
                                       col(cs.p), col(cs.rho), col(cs.thetav), col(cf), col(rth),
                                       maxc, col(khc), col(tkc), c);
            const std::string w = cs.label + " v" + std::to_string(variant);
            if (maxf > 0.) { ++nactive; }
            rep.cmp("maxKHtopdown", maxf, maxc, 1e-30, w);
            rep.cmp_col("KHtopdown", khf, khc, 0, nz-1, 1e-20, w);
            rep.cmp_col("TKEprodTD", tkf, tkc, 0, nz-1, 1e-20, w);
        }
    }
    std::printf("  (%d of %zu columns active)\n", nactive, 3*cases.size());
    return rep.print(kTol) && nactive > 0;
}
