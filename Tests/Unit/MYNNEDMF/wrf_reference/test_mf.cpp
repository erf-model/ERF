#include "harness.H"
#include "ERF_MYNNEDMFUtils.H"
#include "ERF_MYNNEDMFLevel2.H"
#include "ERF_MYNNEDMFMassFlux.H"

extern "C" void f_dmp_mf (int nz, double* col, double* sc, int* iopt, int* ktop);

namespace {
constexpr int NCOL = 54;
const char* out_names[] = {
    "edmf_a", "edmf_w", "edmf_qt", "edmf_thl", "edmf_ent", "edmf_qc",
    "s_aw", "s_awthl", "s_awqt", "s_awqv", "s_awqc", "s_awu", "s_awv", "s_awqke",
    "s_awqnc", "s_awqni", "s_awqnwfa", "s_awqnifa", "s_awqnbca",
    "sub_thl", "sub_sqv", "sub_u", "sub_v", "det_thl", "det_sqv", "det_sqc", "det_u", "det_v"};
}

MYNN_TEST(dmp_mf)
{
    Report rep;
    int ntrig = 0, nclouds = 0, ncases = 0;
    int variant = 0;
    for (const auto& cs0 : cases) {
        // Each column three times with different options and surface conditions
        for (int rep_i = 0; rep_i < 3; ++rep_i, ++variant) {
            Case cs = cs0;
            const int nz = cs.nz;
            const int mom = variant & 1, tke = (variant >> 1) & 1, scal = (variant >> 2) & 1;
            std::mt19937_64 gen(77 + variant);
            auto U = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };

            if (rep_i == 1) { cs.xland = 3. - cs.xland; }    // flip land/water
            if (rep_i == 2) { cs.dx = std::pow(10., U(2.7, 3.7)); } // gray zone
            // Make most convective columns superadiabatic at the surface: WRF compares
            // thv(1) with ts*(1 + p608*qv(1))
            if (cs.regime == Regime::Convective && !(rep_i == 1 && variant % 4 == 0)) {
                cs.ts = cs.thetav[0]/(1. + c.p608()*cs.sqv[0]) + U(0.3, 3.);
            }

            // Stronger winds (area reduction) and weak heat flux vs. fltv (flux limiter)
            if (variant % 6 == 3) { for (int k = 0; k < nz; ++k) { cs.u[k] *= 3.; } }
            if (variant % 6 == 0) { cs.flt *= 0.05; }
            // Warm layer right above the first cell: plumes cannot rise (nup2 = 0)
            if (variant % 7 == 5) {
                for (int k = 2; k <= 4; ++k) {
                    cs.th[k] += 3.; cs.thl[k] += 3.; cs.thetav[k] = cs.th[k]*(1. + c.p608()*cs.sqv[k]);
                }
            }

            // pblh, psig from the shared routines
            double zi; int kzi;
            mynnedmf::get_pblh(nz, zi, kzi, col(cs.thetav), col(cs.qke), col(cs.zw), col(cs.dz), cs.xland);
            double psig_bl, psig_shcu;
            mynnedmf::scale_aware(cs.dx, zi, psig_bl, psig_shcu);

            std::vector<double> cf(std::size_t(nz+1)*NCOL, 0.0);
            auto C = [&](int j) { return cf.data() + std::size_t(nz+1)*(j-1); };
            for (int k = 0; k <= nz; ++k) { C(1)[k] = cs.zw[k]; }
            for (int k = 0; k < nz; ++k) {
                C(2)[k] = cs.dz[k]; C(3)[k] = cs.p[k]; C(4)[k] = cs.rho[k];
                C(5)[k] = cs.u[k]; C(6)[k] = cs.v[k]; C(7)[k] = cs.w[k]*(rep_i == 2 ? 15. : 1.);
                C(8)[k] = cs.th[k]; C(9)[k] = cs.thl[k]; C(10)[k] = cs.thetav[k]; C(11)[k] = cs.tk[k];
                C(12)[k] = cs.sqw[k]; C(13)[k] = cs.sqv[k]; C(14)[k] = cs.sqc[k]; C(15)[k] = cs.qke[k];
                C(16)[k] = U(0., 1e8); C(17)[k] = U(0., 1e5); C(18)[k] = U(0., 1e9);
                C(19)[k] = U(0., 1e6); C(20)[k] = U(0., 1e-9);
                C(21)[k] = cs.exner[k];
                C(22)[k] = (variant % 5 == 4) ? U(-0.5, 0.5) : 0.;   // spp pattern
                C(23)[k] = 0.61*cs.sqw[k]*U(0.5, 1.5) + U(-0.01, 0.01);              // vt
                C(24)[k] = 0.61*cs.th[k] - c.tv0() + U(-5., 5.);                     // vq
                C(25)[k] = cs.qc_bl[k]; C(26)[k] = cs.cldfra_bl[k]*(rep_i == 1 ? 0.5 : 1.);
            }
            const double dt = U(1., 60.);
            double sc[14] = {dt, cs.ust, cs.flt, cs.fltv, cs.flq, cs.flqv, zi, cs.dx, cs.xland,
                             cs.ts, psig_shcu, 0, 0, 0};
            int iopt[4] = {mom, tke, scal, kzi + 1};
            int ktop_f = -99;

            // C++ first, from copies of the inputs
            std::vector<double> cc = cf;
            auto Cc = [&](int j) { return MYNNCol{cc.data() + std::size_t(nz+1)*(j-1), 1}; };
            mynnedmf::DMPMFOutput o;
            MYNNCol* outs[] = {&o.edmf_a, &o.edmf_w, &o.edmf_qt, &o.edmf_thl, &o.edmf_ent, &o.edmf_qc,
                               &o.s_aw, &o.s_awthl, &o.s_awqt, &o.s_awqv, &o.s_awqc, &o.s_awu, &o.s_awv,
                               &o.s_awqke, &o.s_awqnc, &o.s_awqni, &o.s_awqnwfa, &o.s_awqnifa, &o.s_awqnbca,
                               &o.sub_thl, &o.sub_sqv, &o.sub_u, &o.sub_v,
                               &o.det_thl, &o.det_sqv, &o.det_sqc, &o.det_u, &o.det_v};
            for (int n = 0; n < 28; ++n) { *outs[n] = Cc(27 + n); }
            HostWorkspace hw(nz, mynnedmf::dmp_mf_nwork);
            double maxwidth_c, maxmf_c, ztop_c; int ktop_c;
            MYNNCol rst = (variant % 5 == 4) ? Cc(22) : MYNNCol{};
            mynnedmf::dmp_mf(nz, dt, Cc(1), Cc(2), Cc(3), Cc(4), mom, tke, scal,
                             Cc(5), Cc(6), Cc(7), Cc(8), Cc(9), Cc(10), Cc(11),
                             Cc(12), Cc(13), Cc(14), Cc(15), Cc(16), Cc(17), Cc(18), Cc(19), Cc(20),
                             Cc(21), Cc(23), Cc(24),
                             cs.flt, cs.fltv, cs.flq, zi, cs.dx, cs.xland, cs.ts,
                             o, Cc(25), Cc(26), psig_shcu, rst,
                             maxwidth_c, ktop_c, maxmf_c, ztop_c, hw.ws, c);

            f_dmp_mf(nz, cf.data(), sc, iopt, &ktop_f);

            const std::string w = cs.label + " v" + std::to_string(variant);
            ++ncases;
            if (maxmf_c != 0.) { ++ntrig; }
            if (maxmf_c > 0.) { ++nclouds; }
            for (int n = 0; n < 28; ++n) {
                const int kmax = (n >= 6 && n <= 18) ? nz : nz-1;
                for (int k = 0; k <= kmax; ++k) {
                    rep.cmp(out_names[n], C(27+n)[k], cc[std::size_t(nz+1)*(26+n) + k], 1e-15,
                            w + " k=" + std::to_string(k));
                }
            }
            for (int k = 0; k < nz; ++k) {
                rep.cmp("vt", C(23)[k], Cc(23)(k), 1e-15, w);
                rep.cmp("vq", C(24)[k], Cc(24)(k), 1e-15, w);
                rep.cmp("qc_bl", C(25)[k], Cc(25)(k), 1e-15, w);
                rep.cmp("cldfra_bl", C(26)[k], Cc(26)(k), 1e-15, w);
            }
            rep.cmp("maxwidth", sc[11], maxwidth_c, 1e-15, w);
            rep.cmp("maxmf", sc[12], maxmf_c, 1e-15, w);
            rep.cmp("ztop", sc[13], ztop_c, 1e-15, w);
            rep.cmp("ktop (0-based + 1)", ktop_f, ktop_c + 1, 1e-15, w);
        }
    }
    std::printf("  columns %d, plumes active in %d, cloudy plumes in %d\n", ncases, ntrig, nclouds);
    return rep.print(kTol);
}
