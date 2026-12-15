// Development harness: compares the native C++ MYNN-EDMF column routines with WRF
// v4.6.1 module_bl_mynn.F (compiled in double precision) on generated columns.
#pragma once

#include "ERF_MYNNEDMFColumn.H"

#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>
#include <algorithm>

using mynnedmf::Real;
using mynnedmf::MYNNCol;
using mynnedmf::MYNNWorkspace;
using mynnedmf::MYNNConstants;

using Vec = std::vector<double>;

// --- host column storage -------------------------------------------------------------

inline MYNNCol col (Vec& v) { return MYNNCol{v.data(), 1}; }

struct HostWorkspace {
    std::vector<double> store;
    MYNNWorkspace ws;
    HostWorkspace (int nz, int ncol) : store(std::size_t(ncol)*(nz+1), 0.0) {
        ws.base = store.data(); ws.kstride = 1; ws.cstride = nz+1; ws.nz = nz; ws.ncol = ncol;
    }
};

// --- comparison -------------------------------------------------------------------

struct Stat {
    std::string name;
    double max_rel = 0.0;
    double max_abs = 0.0;
    long   n = 0;
    std::string where;
};

struct Report {
    std::vector<Stat> stats;
    Stat& get (const std::string& name) {
        for (auto& s : stats) { if (s.name == name) { return s; } }
        stats.push_back(Stat{name});
        return stats.back();
    }
    // floor: magnitude below which differences are judged absolutely
    void cmp (const std::string& name, double ref, double val, double floor, const std::string& where) {
        Stat& s = get(name);
        const double ad = std::abs(ref - val);
        const double rel = ad / std::max({std::abs(ref), std::abs(val), floor});
        ++s.n;
        if (!(rel <= s.max_rel)) {  // also catches NaN
            s.max_rel = std::isnan(rel) ? INFINITY : rel; s.max_abs = ad; s.where = where;
        }
    }
    void cmp_col (const std::string& name, const Vec& ref, const Vec& val, int k0, int k1,
                  double floor, const std::string& where) {
        for (int k = k0; k <= k1; ++k) { cmp(name, ref[k], val[k], floor, where + " k=" + std::to_string(k)); }
    }
    // Differences relative to the largest |ref| in the column: for tendencies, which are
    // (new - old)/dt and so carry the roundoff of the state, not of the tendency
    void cmp_col_scaled (const std::string& name, const Vec& ref, const Vec& val, int k0, int k1,
                         double floor, const std::string& where) {
        double scale = floor;
        for (int k = k0; k <= k1; ++k) { scale = std::max(scale, std::abs(ref[k])); }
        for (int k = k0; k <= k1; ++k) { cmp(name, ref[k], val[k], scale, where + " k=" + std::to_string(k)); }
    }
    bool print (double tol) const {
        bool ok = true;
        for (const auto& s : stats) {
            const bool pass = s.max_rel <= tol;
            ok = ok && pass;
            std::printf("  %-4s %-22s n=%-7ld max_rel=%.3e max_abs=%.3e %s\n", pass ? "ok" : "FAIL",
                        s.name.c_str(), s.n, s.max_rel, s.max_abs, pass ? "" : s.where.c_str());
        }
        return ok;
    }
};

// --- generated columns --------------------------------------------------------------

enum class Regime { Convective, Stable, Neutral };

struct Case {
    std::string label;
    Regime regime;
    int nz;
    Vec dz, zw;                         // zw has nz+1 values
    Vec u, v, w, th, tk, p, exner, rho;
    Vec sqv, sqc, sqi, sqs, sqw, thl, thetav;
    Vec qke, tsq, qsq, cov, el, sh, sm;
    Vec cldfra_bl, qc_bl;
    double ust, hfx, qfx, flt, flq, flqv, fltv, rmol, xland, dx, ts, ps, pblh, h_ml;
};

inline Case make_case (int seed, Regime regime, bool moist, const MYNNConstants& c)
{
    std::mt19937_64 gen(1000003ull*seed + 17ull*int(regime) + (moist ? 7 : 0));
    auto U = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(gen); };

    Case cs;
    cs.regime = regime;
    cs.label = std::string(regime == Regime::Convective ? "conv" : regime == Regime::Stable ? "stbl" : "neut")
             + (moist ? "-moist" : "-dry") + "-" + std::to_string(seed);
    // Stretched grid, capped at 400 m, at least 12 km deep: WRF's mym_length integrates
    // up to zi + h1 (and 10 km + h1 for mixlength 0) without checking the column top
    const double dz0 = U(10., 40.), r = U(1.0, 1.06);
    int nz = 40 + int(U(0, 50));
    {
        double ztop = 0.;
        for (int k = 0; k < nz; ++k) { ztop += std::min(dz0*std::pow(r, k), 400.); }
        while (ztop < 12000.) { ztop += std::min(dz0*std::pow(r, nz), 400.); ++nz; }
    }
    cs.nz = nz;
    auto alloc = [nz](Vec& v, int extra = 0) { v.assign(nz + 1 + extra, 0.0); };
    for (Vec* v : {&cs.dz, &cs.zw, &cs.u, &cs.v, &cs.w, &cs.th, &cs.tk, &cs.p, &cs.exner, &cs.rho,
                   &cs.sqv, &cs.sqc, &cs.sqi, &cs.sqs, &cs.sqw, &cs.thl, &cs.thetav, &cs.qke,
                   &cs.tsq, &cs.qsq, &cs.cov, &cs.el, &cs.sh, &cs.sm, &cs.cldfra_bl, &cs.qc_bl}) {
        alloc(*v);
    }

    for (int k = 0; k < nz; ++k) { cs.dz[k] = std::min(dz0*std::pow(r, k), 400.); }
    cs.zw[0] = 0.;
    for (int k = 1; k <= nz; ++k) { cs.zw[k] = cs.zw[k-1] + cs.dz[k-1]; }

    const double h  = (regime == Regime::Convective) ? U(400., 2000.)
                    : (regime == Regime::Stable) ? U(80., 300.) : U(300., 1000.);
    cs.h_ml = h;
    const double th0 = U(285., 305.), jump = U(1., 5.), lapse = U(3e-3, 7e-3);
    const double q0 = moist ? U(4e-3, 14e-3) : 0.0;
    const double ug = U(3., 15.), vg = U(-3., 3.), z0 = U(0.01, 0.5);
    const double tke0 = (regime == Regime::Convective) ? U(0.5, 2.5)
                      : (regime == Regime::Stable) ? U(0.05, 0.4) : U(0.2, 1.0);

    for (int k = 0; k < nz; ++k) {
        const double z = 0.5*(cs.zw[k] + cs.zw[k+1]);
        double th;
        if (regime == Regime::Stable) {
            th = th0 + 4.*(1. - std::exp(-z/150.)) + lapse*z;
        } else {
            th = th0 + ((regime == Regime::Convective) ? 1.0*std::exp(-z/50.) : 0.)
               + ((z > h) ? jump*std::min((z - h)/100., 1.) + lapse*(z - h) : 0.);
        }
        cs.th[k] = th + U(-0.05, 0.05);
        const double qv = (z < h) ? q0*(1. - 0.1*z/h) : 0.5*q0*std::exp(-(z - h)/2500.);
        cs.sqv[k] = std::max(qv*(1. + U(-0.02, 0.02)), 0.0);
        const double fz = std::min(std::log(1. + z/z0)/std::log(1. + h/z0), 1.0);
        cs.u[k] = ug*fz + U(-0.2, 0.2);
        cs.v[k] = vg*fz + 1.5*std::sin(M_PI*std::min(z/h, 1.)) + U(-0.2, 0.2);
        cs.w[k] = U(-0.05, 0.05);
        const double tke = (z < h) ? tke0*std::pow(1. - z/h, 1.5) + 0.01 : 0.01;
        cs.qke[k] = 2.*tke*(1. + U(-0.05, 0.05));
        cs.tsq[k] = (z < h) ? U(0., 0.05) : 0.;
        cs.qsq[k] = (z < h && moist) ? U(0., 1e-7) : 0.;
        cs.cov[k] = (z < h && moist) ? U(-1e-5, 1e-5) : 0.;
        cs.el[k]  = std::min(0.4*z, 100.);
        cs.sh[k]  = U(0.2, 0.6);
        cs.sm[k]  = U(0.2, 0.6);
    }

    // Hydrostatic pressure from the surface, then T, exner and density
    cs.ps = U(95000., 102000.);
    const double rcp = c.r_d/c.cp;
    double pf = cs.ps;
    for (int k = 0; k < nz; ++k) {
        // half step to the cell center, half to the next face
        for (int half = 0; half < 2; ++half) {
            const double ex = std::pow(pf/1e5, rcp);
            const double tv = cs.th[k]*ex*(1. + 0.608*cs.sqv[k]);
            pf *= std::exp(-c.grav*0.5*cs.dz[k]/(c.r_d*tv));
            if (half == 0) { cs.p[k] = pf; }
        }
        cs.exner[k] = std::pow(cs.p[k]/c.p1000mb, rcp);
        cs.tk[k]    = cs.th[k]*cs.exner[k];
        cs.rho[k]   = cs.p[k]/(c.r_d*cs.tk[k]*(1. + 0.608*cs.sqv[k]));
    }

    // Some condensate near the top of a moist mixed layer
    for (int k = 0; k < nz; ++k) {
        const double z = 0.5*(cs.zw[k] + cs.zw[k+1]);
        if (moist && z > 0.8*h && z < h) {
            cs.sqc[k] = U(0., 3e-4);
            cs.cldfra_bl[k] = U(0., 0.6);
            cs.qc_bl[k] = cs.sqc[k];
        }
        cs.sqw[k]    = cs.sqv[k] + cs.sqc[k] + cs.sqi[k];
        cs.thl[k]    = cs.th[k] - c.xlvcp()/cs.exner[k]*cs.sqc[k] - c.xlscp()/cs.exner[k]*cs.sqi[k];
        cs.thetav[k] = cs.th[k]*(1. + c.p608()*cs.sqv[k]);
    }

    // Surface
    cs.xland = (U(0, 1) < 0.7) ? 1.0 : 2.0;
    cs.dx    = std::pow(10., U(2., 4.5));   // 100 m to ~30 km
    if (regime == Regime::Convective) { cs.ust = U(0.15, 0.6); cs.hfx = U(30., 400.); }
    else if (regime == Regime::Stable) { cs.ust = U(0.05, 0.3); cs.hfx = U(-60., -2.); }
    else { cs.ust = U(0.3, 0.8); cs.hfx = U(-2., 5.); }
    cs.qfx = moist ? U(0., 2e-4) : 0.0;
    const double cpm = c.cp*(1. + 0.84*cs.sqv[0]/(1. - cs.sqv[0]));
    cs.ts   = cs.tk[0] + ((regime == Regime::Convective) ? U(0.5, 4.) : (regime == Regime::Stable) ? U(-4., -0.5) : 0.);
    const double th_sfc = cs.ts/cs.exner[0];
    cs.flqv = cs.qfx/cs.rho[0];
    cs.flq  = cs.flqv;
    cs.flt  = cs.hfx/(cs.rho[0]*cpm);
    cs.fltv = cs.flt + cs.flqv*c.p608()*th_sfc;
    cs.rmol = -c.karman*c.gtr()*cs.fltv/std::max(std::pow(cs.ust, 3.), 1.0e-6);
    cs.pblh = h*U(0.8, 1.2);
    return cs;
}

inline std::vector<Case> make_cases (int nper, const MYNNConstants& c)
{
    std::vector<Case> cases;
    for (int s = 0; s < nper; ++s) {
        for (Regime r : {Regime::Convective, Regime::Stable, Regime::Neutral}) {
            for (bool moist : {false, true}) { cases.push_back(make_case(s, r, moist, c)); }
        }
    }
    return cases;
}

// --- self-registering tests (one test_*.cpp per routine group) ---------------------

using TestFn = bool (*)(const std::vector<Case>&, const MYNNConstants&);
struct TestEntry { const char* name; TestFn fn; };
inline std::vector<TestEntry>& test_registry () { static std::vector<TestEntry> r; return r; }
struct TestRegistrar { TestRegistrar (const char* n, TestFn f) { test_registry().push_back({n, f}); } };
#define MYNN_TEST(name) \
    static bool name (const std::vector<Case>&, const MYNNConstants&); \
    static TestRegistrar name##_registrar(#name, name); \
    static bool name (const std::vector<Case>& cases, const MYNNConstants& c)

// Tolerance on the max relative difference against Fortran for every compared field
constexpr double kTol = 1e-10;
