#include "harness.H"
#include "ERF_MYNNEDMFTendencies.H"

extern "C" {
void f_mynn_tendencies (int nz, double delt, double* prof, double* sfcv, double* mff, double* mfc,
                        int* iflag, int* iopt, double* tend);
void f_moisture_check (int nz, double delt, double* dp, double* exner, double* qv, double* qc,
                       double* qi, double* qs, double* th, double* dqv, double* dqc, double* dqi,
                       double* dqs, double* dth);
}

namespace {

constexpr int NPROF = 34, NMFF = 19, NMFC = 9, NTEND = 13;
const char* tend_names[NTEND] = {"du", "dv", "dth", "dqv", "dqc", "dqi", "dqs", "dqnc", "dqni",
                                 "dqnwfa", "dqnifa", "dqnbca", "dozone"};

// Inputs for one case, packed column-major as the Fortran wrapper expects
struct TendInputs {
    int nz;
    std::vector<Vec> prof, mff, mfc;
    double sfcv[9];
};

TendInputs make_inputs (const Case& cs, const MYNNConstants& c, int variant)
{
    std::mt19937_64 gen(std::hash<std::string>{}(cs.label) + 31*variant);
    auto U = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
    const int nz = cs.nz;
    TendInputs in;
    in.nz = nz;
    in.prof.assign(NPROF, Vec(nz+1, 0.));
    in.mff.assign(NMFF, Vec(nz+1, 0.));
    in.mfc.assign(NMFC, Vec(nz+1, 0.));
    auto& P = in.prof;
    const bool ice = (variant % 2) == 1;
    for (int k = 0; k < nz; ++k) {
        const double z = 0.5*(cs.zw[k] + cs.zw[k+1]);
        P[0][k] = cs.dz[k]; P[1][k] = cs.rho[k]; P[2][k] = cs.p[k]; P[3][k] = cs.exner[k];
        P[4][k] = cs.u[k]; P[5][k] = cs.v[k]; P[6][k] = cs.th[k]; P[7][k] = cs.tk[k];
        const double sqi = (ice && z > 0.6*cs.h_ml && z < 1.5*cs.h_ml) ? U(0., 5e-5) : 0.;
        const double sqs = ice ? U(0., 2e-5) : 0.;
        const double sqv = cs.sqv[k], sqc = cs.sqc[k];
        P[8][k]  = sqv/(1. - sqv);                     // qv
        P[9][k]  = sqc/(1. - sqv); P[10][k] = sqi/(1. - sqv); P[11][k] = sqs/(1. - sqv);
        P[12][k] = U(1e7, 1e8); P[13][k] = U(1e3, 1e5);  // qnc, qni
        P[15][k] = sqv; P[16][k] = sqc; P[17][k] = sqi; P[18][k] = sqs;
        P[19][k] = sqv + sqc + sqi;
        P[14][k] = cs.th[k] - c.xlvcp()/cs.exner[k]*sqc - c.xlscp()/cs.exner[k]*sqi;  // thl
        P[20][k] = U(1e8, 1e10); P[21][k] = U(1e5, 1e7); P[22][k] = U(1e6, 1e8);
        P[23][k] = U(1e-8, 1e-7);  // ozone
        P[24][k] = cs.tsq[k]; P[25][k] = cs.qsq[k]; P[26][k] = cs.cov[k];
        P[27][k] = U(-1e-4, 1e-4); P[28][k] = U(-1e-8, 1e-8);           // tcd, qcd
        const double K = 0.4*cs.el[k]*std::sqrt(std::max(cs.qke[k], 1e-6)) + 0.01;
        const double dzk = (k == 0) ? cs.dz[0] : 0.5*(cs.dz[k] + cs.dz[k-1]);
        P[29][k] = K/dzk*U(0.9, 1.1); P[30][k] = K/dzk*U(0.9, 1.2); P[31][k] = P[29][k];
        P[32][k] = U(0., 5e-4);                    // diss_heat
        P[33][k] = cs.cldfra_bl[k];
    }
    // Make moisture_check work at a few levels: a negative qcd sink in the dry cases
    if (variant % 3 == 2) {
        for (int k = 0; k < nz; k += 7) { P[16][k] = -U(0., 1e-6); P[17][k] = -U(0., 1e-7); P[23][k] = -U(0., 1e-7); }
    }
    // Nearly dry lowest level, where WRF's limiter on a negative vapor flux bites
    if (variant == 3) { P[15][0] = U(1e-10, 1e-8); P[19][0] = P[15][0] + P[16][0] + P[17][0]; }
    // Updraft face fluxes in the mixed layer (kg/m2/s), zero at the surface and above
    const bool up = (variant % 4) != 3, dn = (variant % 5) == 1;
    for (int k = 1; k < nz; ++k) {
        if (!up || cs.zw[k] > cs.h_ml*1.1) { break; }
        const double s = cs.rho[k]*U(0.005, 0.15);
        in.mff[0][k] = s;
        const double base[11] = {P[14][k] + U(0., 1.), P[19][k]*(1. + U(0., 0.1)), P[15][k]*(1. + U(0., .1)),
                                 P[16][k] + U(0., 1e-5), P[4][k] + U(-1., 1.), P[5][k] + U(-1., 1.),
                                 P[12][k], P[13][k], P[20][k], P[21][k], P[22][k]};
        for (int n = 0; n < 11; ++n) { in.mff[n+1][k] = s*base[n]; }
    }
    if (dn) {
        for (int k = 1; k < nz/2; ++k) {
            const double s = -cs.rho[k]*U(0., 0.03);
            in.mff[12][k] = s;
            const double base[6] = {P[14][k] - U(0., 1.), P[19][k], P[15][k], P[16][k], P[4][k], P[5][k]};
            for (int n = 0; n < 6; ++n) { in.mff[13+n][k] = s*base[n]; }
        }
    }
    for (int k = 0; k < nz; ++k) {
        in.mfc[0][k] = U(-1e-5, 1e-5); in.mfc[1][k] = U(-1e-9, 1e-9);
        in.mfc[2][k] = U(-1e-4, 1e-4); in.mfc[3][k] = U(-1e-4, 1e-4);
        in.mfc[4][k] = U(-1e-5, 1e-5); in.mfc[5][k] = U(-1e-9, 1e-9); in.mfc[6][k] = U(0., 1e-9);
        in.mfc[7][k] = U(-1e-4, 1e-4); in.mfc[8][k] = U(-1e-4, 1e-4);
    }
    const double wspd = std::max(std::hypot(cs.u[0], cs.v[0]), 0.5);
    const double flqv = (variant % 3 == 0) ? -U(0., 2e-2) : cs.flqv;  // exercise the qvflux limiter
    double s[9] = {cs.ps, cs.ust, cs.flt, cs.flq, flqv, U(0., 1e-7), wspd, U(-.3, .3), U(-.3, .3)};
    std::copy(s, s+9, in.sfcv);
    return in;
}

std::vector<double> pack (const std::vector<Vec>& cols, int n)
{
    std::vector<double> out(std::size_t(n)*cols.size());
    for (std::size_t m = 0; m < cols.size(); ++m) { std::copy(cols[m].begin(), cols[m].begin()+n, out.begin()+m*n); }
    return out;
}

} // namespace

MYNN_TEST(mynn_tendencies)
{
    Report rep;
    const double delts[3] = {5., 30., 120.};
    int run = 0;
    for (const auto& cs : cases) {
        for (int variant = 0; variant < 6; ++variant) {
            const TendInputs in0 = make_inputs(cs, c, variant);
            const int nz = in0.nz;
            for (int cloudmix : {0, 1}) for (int mixqt : {0, 1, 2}) for (int mom : {0, 1})
            for (int mixs : {0, 1}) for (int fl = 0; fl < 3; ++fl) {
                const double delt = delts[run % 3];
                ++run;
                int iflag[9];
                for (int n = 0; n < 9; ++n) { iflag[n] = (fl == 0) ? 1 : (fl == 1) ? 0 : ((run >> n) & 1); }
                int iopt[5] = {cloudmix, mixqt, 1, mom, mixs};

                // Fortran
                TendInputs f = in0;
                auto prof = pack(f.prof, nz), mff = pack(f.mff, nz+1), mfc = pack(f.mfc, nz);
                std::vector<double> tend(std::size_t(nz)*NTEND, 0.);
                f_mynn_tendencies(nz, delt, prof.data(), f.sfcv, mff.data(), mfc.data(), iflag, iopt, tend.data());

                // C++
                TendInputs g = in0;
                auto& P = g.prof;
                mynnedmf::MYNNTendColumns tc;
                tc.dz = col(P[0]); tc.rho = col(P[1]); tc.p = col(P[2]); tc.exner = col(P[3]);
                tc.u = col(P[4]); tc.v = col(P[5]); tc.th = col(P[6]); tc.tk = col(P[7]); tc.qv = col(P[8]);
                tc.qnc = col(P[12]); tc.qni = col(P[13]);
                tc.thl = col(P[14]); tc.sqv = col(P[15]); tc.sqc = col(P[16]); tc.sqi = col(P[17]);
                tc.sqs = col(P[18]); tc.sqw = col(P[19]);
                tc.qnwfa = col(P[20]); tc.qnifa = col(P[21]); tc.qnbca = col(P[22]); tc.ozone = col(P[23]);
                tc.tcd = col(P[27]); tc.qcd = col(P[28]); tc.dfm = col(P[29]); tc.dfh = col(P[30]);
                tc.diss_heat = col(P[32]);
                mynnedmf::MYNNTendSurface sf{g.sfcv[0], g.sfcv[1], g.sfcv[2], g.sfcv[3], g.sfcv[4],
                                             g.sfcv[5], g.sfcv[6], g.sfcv[7], g.sfcv[8]};
                auto& F = g.mff; auto& M = g.mfc;
                mynnedmf::MYNNTendMassFlux mf{col(F[0]), col(F[1]), col(F[2]), col(F[3]), col(F[4]), col(F[5]), col(F[6]),
                                              col(F[7]), col(F[8]), col(F[9]), col(F[10]), col(F[11]),
                                              col(F[12]), col(F[13]), col(F[14]), col(F[15]), col(F[16]), col(F[17]), col(F[18]),
                                              col(M[0]), col(M[1]), col(M[2]), col(M[3]),
                                              col(M[4]), col(M[5]), col(M[6]), col(M[7]), col(M[8])};
                mynnedmf::MYNNTendFlags flags{bool(iflag[0]), bool(iflag[1]), bool(iflag[2]), bool(iflag[3]),
                                              bool(iflag[4]), bool(iflag[5]), bool(iflag[6]), bool(iflag[7]), bool(iflag[8])};
                mynnedmf::MYNNOptions opt;
                opt.cloudmix = cloudmix; opt.mixqt = mixqt; opt.edmf = 1; opt.edmf_mom = mom; opt.mixscalars = mixs;
                std::vector<Vec> to(NTEND, Vec(nz+1, 0.));
                mynnedmf::MYNNTendOutput out{col(to[0]), col(to[1]), col(to[2]), col(to[3]), col(to[4]), col(to[5]),
                                             col(to[6]), col(to[7]), col(to[8]), col(to[9]), col(to[10]), col(to[11]), col(to[12])};
                HostWorkspace hw(nz, mynnedmf::mynn_tendencies_nwork);
                mynnedmf::mynn_tendencies(nz, delt, tc, sf, mf, flags, opt, out, hw.ws, c);

                const std::string w = cs.label + " v" + std::to_string(variant) + " cm" + std::to_string(cloudmix)
                                    + " qt" + std::to_string(mixqt) + " mom" + std::to_string(mom)
                                    + " ms" + std::to_string(mixs) + " fl" + std::to_string(fl);
                for (int n = 0; n < NTEND; ++n) {
                    Vec ref(tend.begin() + std::size_t(n)*nz, tend.begin() + std::size_t(n+1)*nz);
                    // tendency floors: scale of each field per second
                    const double floor = (n < 3) ? 1e-12 : (n < 7 || n == 12) ? 1e-20 : 1e-6;
                    rep.cmp_col(tend_names[n], ref, to[n], 0, nz-1, floor, w);
                }
                Vec thl_f(prof.begin() + 14*nz, prof.begin() + 15*nz);
                rep.cmp_col("thl (updated)", thl_f, P[14], 0, nz-1, 1e-12, w);
            }
        }
    }
    return rep.print(kTol);
}

MYNN_TEST(moisture_check)
{
    Report rep;
    for (const auto& cs : cases) {
        std::mt19937_64 gen(std::hash<std::string>{}(cs.label));
        auto U = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };
        const int nz = cs.nz;
        const double delt = 20.;
        std::vector<Vec> f(12, Vec(nz+1, 0.));  // dp exner qv qc qi qs th dqv dqc dqi dqs dth
        for (int k = 0; k < nz; ++k) {
            f[0][k] = cs.rho[k]*c.grav*cs.dz[k]; f[1][k] = cs.exner[k];
            f[2][k] = cs.sqv[k] + ((k % 5 == 0) ? -U(0., 2e-3) : 0.) + ((k < 2) ? -cs.sqv[k] : 0.);
            f[3][k] = U(-1e-5, 1e-5); f[4][k] = U(-1e-6, 1e-6); f[5][k] = U(-1e-6, 1e-6);
            f[6][k] = cs.thl[k];
            for (int n = 7; n < 12; ++n) { f[n][k] = U(-1e-6, 1e-6); }
        }
        std::vector<Vec> g = f;
        f_moisture_check(nz, delt, f[0].data(), f[1].data(), f[2].data(), f[3].data(), f[4].data(), f[5].data(),
                         f[6].data(), f[7].data(), f[8].data(), f[9].data(), f[10].data(), f[11].data());
        mynnedmf::moisture_check(nz, delt, col(g[0]), col(g[1]), col(g[2]), col(g[3]), col(g[4]), col(g[5]),
                                 col(g[6]), col(g[7]), col(g[8]), col(g[9]), col(g[10]), col(g[11]), c);
        const char* names[10] = {"qv", "qc", "qi", "qs", "th", "dqv", "dqc", "dqi", "dqs", "dth"};
        for (int n = 0; n < 10; ++n) { rep.cmp_col(names[n], f[n+2], g[n+2], 0, nz-1, 1e-20, cs.label); }
    }
    return rep.print(kTol);
}
