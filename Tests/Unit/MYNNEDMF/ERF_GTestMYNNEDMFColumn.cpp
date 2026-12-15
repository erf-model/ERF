// Unit tests for the native MYNN-EDMF column driver (Source/PBL/MYNNEDMF) against WRF
// v4.6.1 mynn_bl_driver.  Each fixture holds one column, its options and WRF's results for
// two steps from initflag = 1 (README.md here says how they were made).  The column is
// copied into several columns of a box and stepped inside a ParallelFor, so the test runs
// the device code path, with the column views and work columns strided as in the driver.

#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include <AMReX_INT.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>

#include <ERF_MYNNEDMFDriver.H>
#include <ERF_MYNNEDMFState.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace amrex;
using namespace mynnedmf;

namespace {

using Fixture = std::map<std::string, std::vector<double>>;

Fixture read_fixture (const std::string& name)
{
    const std::string path = std::string(ERF_MYNNEDMF_FIXTURE_DIR) + "/" + name;
    std::ifstream ifs(path);
    Fixture fx;
    std::string line;
    while (std::getline(ifs, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) { line.erase(hash); }
        const auto colon = line.find(':');
        if (colon == std::string::npos) { continue; }
        std::string key = line.substr(0, colon);
        key.erase(std::remove_if(key.begin(), key.end(), [](unsigned char ch) { return std::isspace(ch); }),
                  key.end());
        std::istringstream iss(line.substr(colon + 1));
        // strtod, not iss >> double: libc++ fails the stream on subnormal values
        std::string tok;
        while (iss >> tok) { fx[key].push_back(std::strtod(tok.c_str(), nullptr)); }
    }
    return fx;
}

// Returned by value: callers pass temporary keys, and GCC 13's -Wdangling-reference
// flags a returned reference even though it never refers to the key
std::vector<double> get (const Fixture& fx, const std::string& key)
{
    const auto it = fx.find(key);
    return it == fx.end() ? std::vector<double>{} : it->second;
}

double scalar (const Fixture& fx, const std::string& key) { return get(fx, key).at(0); }

// Components of the input, state and output boxes
const char* const in_names[] = {"dz", "u", "v", "w", "th", "tk", "p", "exner", "rho", "sqv", "sqc",
                                "sqi", "sqs", "qnc", "qni", "qnwfa", "qnifa", "qnbca", "ozone", "rthraten"};
constexpr int n_in = 20;   // rthraten (top-down fixtures only) is optional
const char* const st_names[] = {"qke", "el", "sh", "sm", "tsq", "qsq", "cov", "qc_bl", "qi_bl", "cldfra_bl"};
constexpr int n_st = 10;
const char* const out_names[] = {"exch_m", "exch_h", "du", "dv", "dth", "dqv", "dqc", "edmf_a", "edmf_w", "edmf_thl"};
constexpr int n_out = 10;
constexpr int n_out_all = 25;   // plus dqi .. dozone, exch_q, edmf_qt/ent/qc, sub/det
//const char* const sc_names[] = {"pblh", "kpbl", "rmol", "ktop", "maxmf"};
constexpr int n_sc = 5;

struct FieldTol { const char* name; double floor; };

// Differences are judged against the largest |value| in the column, or the floor where
// that is smaller: tendencies are (new - old)/dt and inherit the roundoff of the state.
// The fixtures are double precision, and run_fixture skips in single precision.
constexpr FieldTol tols[] = {
    {"qke", 1e-6}, {"el", 1e-3}, {"sh", 1e-6}, {"sm", 1e-6}, {"tsq", 1e-12}, {"qsq", 1e-16},
    {"cov", 1e-14}, {"qc_bl", 1e-12}, {"qi_bl", 1e-12}, {"cldfra_bl", 1e-6},
    {"exch_m", 1e-6}, {"exch_h", 1e-6}, {"du", 1e-9}, {"dv", 1e-9}, {"dth", 1e-9},
    {"dqv", 1e-12}, {"dqc", 1e-12}, {"edmf_a", 1e-8}, {"edmf_w", 1e-6}, {"edmf_thl", 1e-3},
};
constexpr double rtol = (sizeof(Real) == 8) ? 1e-8 : 1e-3;

double floor_of (const std::string& name)
{
    for (const auto& t : tols) { if (name == t.name) { return t.floor; } }
    return 1e-30;
}

void run_fixture (const std::string& file)
{
    if (sizeof(Real) != 8) { GTEST_SKIP() << "WRF fixtures are double precision"; }

    const Fixture fx = read_fixture(file);
    ASSERT_FALSE(fx.empty()) << "could not read fixture " << file;
    const int nz     = int(scalar(fx, "nz"));
    const int nsteps = int(scalar(fx, "nsteps"));
    const Real delt  = Real(scalar(fx, "delt"));

    MYNNOptions opt;
    opt.closure    = Real(scalar(fx, "closure"));
    opt.cloudpdf   = int(scalar(fx, "cloudpdf"));   opt.mixlength  = int(scalar(fx, "mixlength"));
    opt.icloud_bl  = int(scalar(fx, "icloud_bl"));  opt.edmf       = int(scalar(fx, "edmf"));
    opt.edmf_mom   = int(scalar(fx, "edmf_mom"));   opt.edmf_tke   = int(scalar(fx, "edmf_tke"));
    opt.mixscalars = int(scalar(fx, "mixscalars")); opt.cloudmix   = int(scalar(fx, "cloudmix"));
    opt.mixqt      = int(scalar(fx, "mixqt"));      opt.tke_budget = int(scalar(fx, "tke_budget"));
    opt.topdown    = get(fx, "topdown").empty() ? 0 : int(scalar(fx, "topdown"));
    MYNNTendFlags flag;
    flag.qc = scalar(fx, "flag_qc") != 0;       flag.qi = scalar(fx, "flag_qi") != 0;
    flag.qnc = scalar(fx, "flag_qnc") != 0;     flag.qni = scalar(fx, "flag_qni") != 0;
    flag.qs = scalar(fx, "flag_qs") != 0;       flag.qnwfa = scalar(fx, "flag_qnwfa") != 0;
    flag.qnifa = scalar(fx, "flag_qnifa") != 0; flag.qnbca = scalar(fx, "flag_qnbca") != 0;
    flag.ozone = scalar(fx, "flag_ozone") != 0;

    const Real dx = Real(scalar(fx, "dx")), xland = Real(scalar(fx, "xland"));
    const Real ust = Real(scalar(fx, "ust")), hfx = Real(scalar(fx, "hfx")), qfx = Real(scalar(fx, "qfx"));
    const Real ts = Real(scalar(fx, "ts")), ps = Real(scalar(fx, "ps")), wspd = Real(scalar(fx, "wspd"));
    const Real rmol0 = Real(scalar(fx, "rmol"));

    // Several copies of the column, so neighboring threads stride through the boxes as in ERF
    constexpr int ncx = 3, ncy = 2;
    const Box box(IntVect(0, 0, 0), IntVect(ncx-1, ncy-1, nz));
    const Box xybox(IntVect(0, 0, 0), IntVect(ncx-1, ncy-1, 0));
    const int nwork = amrex::max(mynn_column_step_nwork, mynn_column_init_nwork);

    FArrayBox in_h(box, n_in, The_Pinned_Arena());
    in_h.setVal<RunOn::Host>(0.0);
    const auto ih = in_h.array();
    for (int n = 0; n < n_in; ++n) {
        const auto v = get(fx, in_names[n]);
        if (v.empty() && std::string(in_names[n]) == "rthraten") { continue; }  // zero
        ASSERT_EQ(int(v.size()), nz) << in_names[n];
        for (int j = 0; j < ncy; ++j) { for (int i = 0; i < ncx; ++i) {
            for (int k = 0; k < nz; ++k) { ih(i,j,k,n) = Real(v[k]); }
        }}
    }

    FArrayBox in_d(box, n_in, The_Arena()), st_d(box, n_st, The_Arena());
    FArrayBox out_d(box, n_out_all, The_Arena()), work_d(box, nwork, The_Arena());
    FArrayBox sc_d(xybox, n_sc + 1, The_Arena());   // pblh, kpbl (0-based), rmol, ktop, maxmf, kpbl
    Gpu::htod_memcpy(in_d.dataPtr(), in_h.dataPtr(), in_h.nBytes());
    st_d.setVal<RunOn::Device>(0.0);
    out_d.setVal<RunOn::Device>(0.0);
    work_d.setVal<RunOn::Device>(0.0);
    sc_d.setVal<RunOn::Device>(0.0);

    const auto ia = in_d.const_array();
    const auto sa = st_d.array();
    const auto oa = out_d.array();
    const auto wa = work_d.array();
    const auto ca = sc_d.array();
    const MYNNConstants c{};

    for (int step = 0; step < nsteps; ++step) {
        ParallelFor(xybox, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            auto in_col = [&](int n) { return MYNNCol{const_cast<Real*>(&ia(i,j,0,n)), ia.get_stride<2>()}; };
            auto st_col = [&](int n) { return MYNNCol{&sa(i,j,0,n), sa.get_stride<2>()}; };
            auto o_col  = [&](int n) { return MYNNCol{&oa(i,j,0,n), oa.get_stride<2>()}; };

            MYNNColumnInput in;
            in.dz = in_col(0); in.u = in_col(1); in.v = in_col(2); in.w = in_col(3);
            in.th = in_col(4); in.tk = in_col(5); in.p = in_col(6); in.exner = in_col(7);
            in.rho = in_col(8); in.sqv = in_col(9); in.sqc = in_col(10); in.sqi = in_col(11);
            in.sqs = in_col(12); in.qnc = in_col(13); in.qni = in_col(14); in.qnwfa = in_col(15);
            in.qnifa = in_col(16); in.qnbca = in_col(17); in.ozone = in_col(18);
            in.rthraten = in_col(19);
            in.dx = dx; in.xland = xland; in.ust = ust; in.hfx = hfx; in.qfx = qfx;
            in.ts = ts; in.ps = ps; in.wspd = wspd;

            MYNNColumnState st;
            st.qke = st_col(0); st.el = st_col(1); st.sh = st_col(2); st.sm = st_col(3);
            st.tsq = st_col(4); st.qsq = st_col(5); st.cov = st_col(6);
            st.qc_bl = st_col(7); st.qi_bl = st_col(8); st.cldfra_bl = st_col(9);
            st.pblh = ca(i,j,0,0); st.kpbl = int(ca(i,j,0,1));
            st.rmol = (step == 0) ? rmol0 : ca(i,j,0,2);

            MYNNColumnOutput out;
            out.exch_m = o_col(0); out.exch_h = o_col(1); out.du = o_col(2); out.dv = o_col(3);
            out.dth = o_col(4); out.dqv = o_col(5); out.dqc = o_col(6);
            out.edmf_a = o_col(7); out.edmf_w = o_col(8); out.edmf_thl = o_col(9);
            out.dqi = o_col(10); out.dqs = o_col(11); out.dqnc = o_col(12); out.dqni = o_col(13);
            out.dqnwfa = o_col(14); out.dqnifa = o_col(15); out.dqnbca = o_col(16);
            out.dozone = o_col(17); out.exch_q = o_col(18); out.edmf_qt = o_col(19);
            out.edmf_ent = o_col(20); out.edmf_qc = o_col(21); out.sub_thl = o_col(22);
            out.sub_sqv = o_col(23); out.det_thl = o_col(24);

            MYNNWorkspace ws;
            ws.base = &wa(i,j,0,0); ws.kstride = wa.get_stride<2>(); ws.cstride = wa.get_stride<3>();
            ws.nz = nz; ws.ncol = nwork;

            if (step == 0) { mynn_column_init(nz, in, st, opt, flag.qi, true, ws, c); }
            mynn_column_step(nz, delt, in, st, out, flag, opt, true, ws, c);

            // kpbl is carried 0-based; ktop and kpbl are compared as WRF's 1-based indices
            ca(i,j,0,0) = st.pblh; ca(i,j,0,1) = Real(st.kpbl); ca(i,j,0,2) = st.rmol;
            ca(i,j,0,3) = Real(out.ktop + 1); ca(i,j,0,4) = out.maxmf;
            ca(i,j,0,5) = Real(st.kpbl + 1);
        });
        Gpu::streamSynchronize();

        FArrayBox st_h(box, n_st, The_Pinned_Arena()), out_h(box, n_out_all, The_Pinned_Arena());
        FArrayBox sc_h(xybox, n_sc + 1, The_Pinned_Arena());
        Gpu::dtoh_memcpy(st_h.dataPtr(), st_d.dataPtr(), st_d.nBytes());
        Gpu::dtoh_memcpy(out_h.dataPtr(), out_d.dataPtr(), out_d.nBytes());
        Gpu::dtoh_memcpy(sc_h.dataPtr(), sc_d.dataPtr(), sc_d.nBytes());
        const auto sh = st_h.const_array();
        const auto oh = out_h.const_array();
        const auto ch = sc_h.const_array();

        const std::string s = "s" + std::to_string(step) + "_";
        auto check_col = [&](const char* name, auto arr, int n, int i, int j) {
            const auto ref = get(fx, s + name);
            ASSERT_EQ(int(ref.size()), nz) << s << name;
            double scale = floor_of(name);
            for (int k = 0; k < nz; ++k) { scale = std::max(scale, std::abs(ref[k])); }
            for (int k = 0; k < nz; ++k) {
                EXPECT_NEAR(double(arr(i,j,k,n)), ref[k], rtol*scale)
                    << file << " step " << step << " " << name << " column (" << i << "," << j << ") k=" << k;
            }
        };
        for (int j = 0; j < ncy; ++j) { for (int i = 0; i < ncx; ++i) {
            for (int n = 0; n < n_st; ++n) { check_col(st_names[n], sh, n, i, j); }
            for (int n = 0; n < n_out; ++n) {
                if (opt.edmf == 0 && n >= 7) { continue; }
                check_col(out_names[n], oh, n, i, j);
            }
            EXPECT_NEAR(ch(i,j,0,0), scalar(fx, s + "pblh"), rtol*std::abs(scalar(fx, s + "pblh"))) << file;
            EXPECT_EQ(int(ch(i,j,0,5)), int(scalar(fx, s + "kpbl"))) << file;
            EXPECT_NEAR(ch(i,j,0,2), scalar(fx, s + "rmol"), rtol*std::max(std::abs(scalar(fx, s + "rmol")), 1e-6)) << file;
            EXPECT_EQ(int(ch(i,j,0,3)), int(scalar(fx, s + "ktop"))) << file;
            EXPECT_NEAR(ch(i,j,0,4), scalar(fx, s + "maxmf"), rtol*std::max(std::abs(scalar(fx, s + "maxmf")), 1e-6)) << file;
        }}
    }
}

} // namespace

TEST(MYNNEDMFColumn, ConvectiveMoistDefault)  { run_fixture("default_conv-moist-32.txt"); }
TEST(MYNNEDMFColumn, ConvectiveDryDefault)    { run_fixture("default_conv-dry-27.txt"); }
TEST(MYNNEDMFColumn, StableDryDefault)        { run_fixture("default_stbl-dry-14.txt"); }
TEST(MYNNEDMFColumn, StableMoistDefault)      { run_fixture("default_stbl-moist-9.txt"); }
TEST(MYNNEDMFColumn, NeutralMoistDefault)     { run_fixture("default_neut-moist-17.txt"); }
TEST(MYNNEDMFColumn, ConvectiveMoistClosure3) { run_fixture("closure3.0_conv-moist-32.txt"); }
TEST(MYNNEDMFColumn, ConvectiveMoistScalars)  { run_fixture("all-scalars_conv-moist-32.txt"); }
TEST(MYNNEDMFColumn, ConvectiveDryMixLength2) { run_fixture("mixlength2_conv-dry-27.txt"); }
// Top-down mixing (WRF built with bl_mynn_topdown = 1), ocean columns with cloud at the PBL top
TEST(MYNNEDMFColumn, TopdownConvectiveMoist)  { run_fixture("topdown_default_conv-moist-32.txt"); }
TEST(MYNNEDMFColumn, TopdownStableMoist)      { run_fixture("topdown_default_stbl-moist-9.txt"); }

// The gradient functions of ERF's Jimenez (2012) pair are the companions of the psi pair,
// phi = 1 - zeta dpsi/dzeta, and stay within 1e-3 of WRF's phim/phih (the same functions,
// with some constants truncated); with erf.mynnedmf.thermo = erf MYNN-EDMF takes the
// surface layer's own gradient functions instead
TEST(MYNNEDMFThermo, JimenezPhiIsCompanionOfPsi)
{
    const similarity_funs sf{};
    MYNNConstants cw;                       // WRF
    MYNNConstants ce; ce.thermo = MYNNThermo::ERF;
    for (int i = 0; i <= 400; ++i) {
        const Real z = Real(-20.0) + Real(0.1)*i;
        if (std::abs(z) < Real(1.e-6)) { continue; }
        // Central difference with the step that balances truncation and roundoff,
        // accurate to about eps^(2/3)
        const Real h = std::cbrt(real_eps)*amrex::max(Real(1.0), std::abs(z));
        if (z - h < 0 && z + h > 0) { continue; }
        const Real dpm = (sf.calc_psi_m2(z + h) - sf.calc_psi_m2(z - h))/(2*h);
        const Real dph = (sf.calc_psi_h2(z + h) - sf.calc_psi_h2(z - h))/(2*h);
        const Real fd_tol = Real(1000.)*std::cbrt(real_eps*real_eps);
        EXPECT_NEAR(sf.calc_phi_m2(z), one - z*dpm, fd_tol*std::abs(sf.calc_phi_m2(z))) << "zeta=" << z;
        EXPECT_NEAR(sf.calc_phi_h2(z), one - z*dph, fd_tol*std::abs(sf.calc_phi_h2(z))) << "zeta=" << z;
        EXPECT_NEAR(sf.calc_phi_m2(z), phim(z, cw), Real(1.e-3)*std::abs(phim(z, cw))) << "zeta=" << z;
        EXPECT_NEAR(sf.calc_phi_h2(z), phih(z, cw), Real(1.e-3)*std::abs(phih(z, cw))) << "zeta=" << z;
        EXPECT_EQ(phim(z, ce), ce.sfuns.calc_phi_m(z)) << "zeta=" << z;
        EXPECT_EQ(phih(z, ce), ce.sfuns.calc_phi_h(z)) << "zeta=" << z;
    }
}

// With erf.mynnedmf.thermo = erf the saturation mixing ratio comes from ERF's correlation
// (SolverChoice::saturation_method) in WRF's liquid/ice blend; it stays within 0.3% of
// WRF's own fits, and every ERF correlation keeps it positive and increasing with T
// (up to 310 K: above about 323 K at 800 hPa WRF's cap e <= 0.15 p holds it constant)
TEST(MYNNEDMFThermo, SaturationFollowsErfCorrelation)
{
    MYNNConstants cw;
    for (SatMethod m : {SatMethod::Flatau, SatMethod::MurphyKoop, SatMethod::GoffGratch}) {
        MYNNConstants ce; ce.thermo = MYNNThermo::ERF; ce.sat_method = m;
        Real prev = 0;
        for (int i = 0; i <= 110; ++i) {
            const Real t = Real(200.0) + Real(1.0)*i;
            const Real q = qsat_blend(t, Real(80000.0), ce);
            EXPECT_GT(q, prev) << "T=" << t;
            prev = q;
            if (m == SatMethod::Flatau && t > Real(215.0)) {
                EXPECT_NEAR(q, qsat_blend(t, Real(80000.0), cw), Real(3.e-3)*qsat_blend(t, Real(80000.0), cw)) << "T=" << t;
            }
        }
    }
}

// In a column with no tropopause (here 4 km deep, as in BOMEX) WRF's mym_condensation
// keeps no subgrid clouds above the second level; ERF's runs turn that fallback off
// (MYNNConstants::wrf_tropopause_fallback), so a moist layer aloft keeps its clouds
TEST(MYNNEDMFCondensation, NoTropopauseFallbackKeepsCloudsInShallowColumns)
{
    constexpr int nz = 40;   // 100 m cells to 4 km
    std::vector<std::vector<Real>> v(20, std::vector<Real>(nz + 1, Real(0)));
    auto col = [&](int n) { return MYNNCol{v[n].data(), 1}; };
    MYNNCol dz = col(0), thl = col(1), qw = col(2), qc = col(3), qi = col(4), qs = col(5);
    MYNNCol p = col(6), ex = col(7), tsq = col(8), qsq = col(9), cov = col(10), sh = col(11);
    MYNNCol el = col(12), qc_bl = col(13), qi_bl = col(14), cf = col(15), vt = col(16);
    MYNNCol vq = col(17), th = col(18), sgm = col(19);

    const MYNNConstants wrf{};
    Real pk = Real(100000.0);
    for (int k = 0; k < nz; ++k) {
        const Real z = (k + Real(0.5))*Real(100.0);
        dz(k) = Real(100.0);
        th(k) = Real(298.0) + Real(0.003)*z;          // under 10 K per 1.5 km: no tropopause
        p(k)  = pk*std::exp(-Real(9.81)*Real(50.0)/(Real(287.0)*Real(290.0)));
        pk    = p(k)*std::exp(-Real(9.81)*Real(50.0)/(Real(287.0)*Real(290.0)));
        ex(k) = std::pow(p(k)/Real(1.e5), wrf.rcp());
        thl(k) = th(k);
        // saturated at 1 km, drier elsewhere
        const Real qsat = qsat_blend(th(k)*ex(k), p(k), wrf);
        qw(k) = qsat*((std::abs(z - Real(1000.0)) < Real(200.0)) ? Real(1.01) : Real(0.7));
        sh(k) = Real(0.4); el(k) = Real(50.0);
    }

    for (bool fallback : {true, false}) {
        MYNNConstants c;
        c.wrf_tropopause_fallback = fallback;
        mym_condensation(nz, dz, Real(2.0), thl, qw, qw, qc, qi, qs, p, ex, tsq, qsq, cov, sh, el, 2,
                         qc_bl, qi_bl, cf, Real(600.0), vt, vq, th, sgm, 0, MYNNCol{}, c);
        Real cf_aloft = 0;
        for (int k = 2; k < nz; ++k) { cf_aloft = amrex::max(cf_aloft, cf(k)); }
        if (fallback) {
            EXPECT_EQ(cf_aloft, Real(0)) << "WRF fallback: no subgrid clouds above the second level";
        } else {
            EXPECT_GT(cf(10), Real(0.5)) << "saturated layer at 1 km keeps its cloud fraction";
        }
    }
}

namespace {

// A value unique to each cell, to tell carried-over state from zeroed state
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real regrid_value (int i, int j, int k) { return Real(i + 100*j + 10000*k + 1); }

// Set el and pblh to regrid_value and mark every column initialized.  This is a free
// function, not part of the TEST body, because nvcc does not allow a device lambda in the
// private TestBody() that gtest generates
void fill_regrid_state (MYNNEDMFState& mynn)
{
    for (MFIter mfi(mynn.state()); mfi.isValid(); ++mfi) {
        const auto st = mynn.state().array(mfi);
        const auto co = mynn.columns().array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            st(i,j,k,StateComp::el) = regrid_value(i,j,k);
            if (k == 0) {
                co(i,j,0,ColumnComp::pblh) = regrid_value(i,j,0);
                co(i,j,0,ColumnComp::initialized) = Real(1);
            }
        });
    }
}

} // namespace

// Regrid: when the grids change the per-level state is carried over where the old and new
// grids overlap, and the columns outside the old grids are marked for initialization;
// ClearLevel's clear() drops it all
TEST(MYNNEDMFState, RegridCarriesStateAndMarksNewColumns)
{
    const Box old_region(IntVect(0, 0, 0), IntVect(11, 15, 9));   // 12 x 16 columns
    const Box new_region(IntVect(0, 0, 0), IntVect(15, 15, 9));   // 16 x 16 columns
    BoxArray ba_old(old_region); ba_old.maxSize(IntVect(8, 8, 10));
    BoxArray ba_new(new_region); ba_new.maxSize(IntVect(4, 16, 10));
    const DistributionMapping dm_old(ba_old), dm_new(ba_new);

    MYNNEDMFState mynn(0, SatMethod::Flatau);
    mynn.ensure_storage(ba_old, dm_old);
    ASSERT_TRUE(mynn.initialized());
    EXPECT_EQ(mynn.columns().sum(ColumnComp::initialized), Real(0)) << "nothing initialized yet";

    fill_regrid_state(mynn);

    mynn.ensure_storage(ba_new, dm_new);
    ASSERT_EQ(mynn.state().boxArray(), ba_new);

    // Copy to the host to check every cell
    MultiFab st_h(ba_new, dm_new, StateComp::NumComps, 0, MFInfo().SetArena(The_Pinned_Arena()));
    MultiFab co_h(mynn.columns().boxArray(), dm_new, ColumnComp::NumComps, 0, MFInfo().SetArena(The_Pinned_Arena()));
    st_h.ParallelCopy(mynn.state(), 0, 0, StateComp::NumComps);
    co_h.ParallelCopy(mynn.columns(), 0, 0, ColumnComp::NumComps);
    Gpu::streamSynchronize();
    Long nnew = 0;
    for (MFIter mfi(st_h); mfi.isValid(); ++mfi) {
        const auto st = st_h.const_array(mfi);
        const auto co = co_h.const_array(mfi);
        const Box& b = mfi.validbox();
        for (int k = b.smallEnd(2); k <= b.bigEnd(2); ++k) {
        for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
        for (int i = b.smallEnd(0); i <= b.bigEnd(0); ++i) {
            const bool was_covered = old_region.contains(IntVect(i, j, k));
            EXPECT_EQ(st(i,j,k,StateComp::el), was_covered ? regrid_value(i,j,k) : Real(0)) << i << " " << j << " " << k;
            if (k == 0) {
                EXPECT_EQ(co(i,j,0,ColumnComp::initialized), was_covered ? Real(1) : Real(0));
                EXPECT_EQ(co(i,j,0,ColumnComp::pblh), was_covered ? regrid_value(i,j,0) : Real(0));
                if (!was_covered) { ++nnew; }
            }
        }}}
    }
    ParallelDescriptor::ReduceLongSum(nnew);
    EXPECT_EQ(nnew, Long(4*16)) << "the 4 x 16 new columns wait for initialization";

    mynn.clear();
    EXPECT_FALSE(mynn.initialized());
    mynn.ensure_storage(ba_new, dm_new);
    EXPECT_EQ(mynn.columns().sum(ColumnComp::initialized), Real(0)) << "a cleared level starts afresh";
}

// mynn_mix_scalar, the eddy diffusion of the tracers MYNN-EDMF's column solve does not carry
// (passive scalars, aerosol number) with tendency coupling: a uniform field and zero K leave
// the tracer unchanged, a spike spreads without overshoot, and the column's rho*phi is
// conserved (no flux through the ground; the top value is held, zero here)
TEST(MYNNEDMFTracers, MixScalarConservesAndSmooths)
{
    constexpr int nz = 30;
    std::vector<std::vector<Real>> v(6, std::vector<Real>(nz + 1, Real(0)));
    auto col = [&](int n) { return MYNNCol{v[n].data(), 1}; };
    MYNNCol dz = col(0), rho = col(1), kh = col(2), phi = col(3), dphi = col(4);
    std::vector<Real> wsdata(std::size_t(mynn_mix_scalar_nwork)*(nz + 1));
    MYNNWorkspace ws;
    ws.base = wsdata.data(); ws.kstride = 1; ws.cstride = nz + 1; ws.nz = nz; ws.ncol = mynn_mix_scalar_nwork;

    for (int k = 0; k < nz; ++k) {
        dz(k)  = Real(20.0) + Real(2.0)*k;
        rho(k) = Real(1.2)*std::exp(-Real(1.e-4)*Real(20.0)*k);
        kh(k)  = (k == 0) ? Real(0) : Real(50.0)*std::sin(Real(3.14159)*k/nz) + Real(1.0);
    }
    const Real dt = Real(30.0);

    // Uniform field: no tendency
    for (int k = 0; k < nz; ++k) { phi(k) = Real(2.5); }
    mynn_mix_scalar(nz, dt, dz, rho, kh, phi, dphi, ws);
    for (int k = 0; k < nz; ++k) { EXPECT_NEAR(dphi(k), Real(0), Real(100.)*real_eps); }

    // A spike at k = 10: conserved, smoothed, no new extremes
    for (int k = 0; k < nz; ++k) { phi(k) = (k == 10) ? Real(1.0) : Real(0.0); }
    Real mass0 = 0, mass1 = 0;
    for (int k = 0; k < nz; ++k) { mass0 += rho(k)*phi(k)*dz(k); }
    mynn_mix_scalar(nz, dt, dz, rho, kh, phi, dphi, ws);
    Real maxv = 0, minv = 1;
    for (int k = 0; k < nz; ++k) {
        const Real p1 = phi(k) + dt*dphi(k);
        mass1 += rho(k)*p1*dz(k);
        maxv = amrex::max(maxv, p1); minv = amrex::min(minv, p1);
    }
    EXPECT_NEAR(mass1, mass0, Real(1000.)*real_eps*mass0);
    EXPECT_LT(maxv, Real(1.0));
    EXPECT_GE(minv, -Real(100.)*real_eps);
    EXPECT_GT(phi(9) + dt*dphi(9), Real(0));
    EXPECT_GT(phi(11) + dt*dphi(11), Real(0));

    // No diffusivity: no tendency
    for (int k = 0; k < nz; ++k) { kh(k) = 0; }
    mynn_mix_scalar(nz, dt, dz, rho, kh, phi, dphi, ws);
    for (int k = 0; k < nz; ++k) { EXPECT_EQ(dphi(k), Real(0)); }
}

// The face fluxes mynn_tendencies reports (MYNNTendOutput uw, vw, wthl, wqv) are the ones its
// implicit solve applied: on a column with updrafts, downdrafts, an ocean current and a face
// diffusivity alternating from face to face, rho dz (phi_new - phi)/delt equals minus the
// difference of rho_f F across each cell below the top (whose value the solve holds)
TEST(MYNNEDMFTendencies, FaceFluxesReproduceTheTendencies)
{
    constexpr int nz = 24;
    const Real delt = Real(20.0);
    const MYNNConstants c{};

    enum { dz = 0, rho, p, exner, u, v, th, tk, qv, thl, sqv, sqw, zero_c, dfm, dfh,
           s_aw, s_awthl, s_awqv, s_awu, s_awv, sd_aw, sd_awthl, sd_awqv, sd_awu, sd_awv,
           du, dv, dth, dqv, dqc, dqi, dqs, dqnc, dqni, dqnwfa, dqnifa, dqnbca, dozone,
           uw, vw, wthl, wqv, ncols };
    std::vector<std::vector<Real>> v_(ncols, std::vector<Real>(nz + 1, Real(0)));
    auto col = [&](int n) { return MYNNCol{v_[n].data(), 1}; };
    std::vector<Real> wsdata(std::size_t(mynn_tendencies_nwork)*(nz + 1));
    MYNNWorkspace ws;
    ws.base = wsdata.data(); ws.kstride = 1; ws.cstride = nz + 1; ws.nz = nz;
    ws.ncol = mynn_tendencies_nwork;

    Real z = 0;
    for (int k = 0; k < nz; ++k) {
        col(dz)(k)    = Real(20.0) + Real(1.5)*k;
        const Real zc = z + Real(0.5)*col(dz)(k);
        z += col(dz)(k);
        const Real T  = Real(290.0) - Real(0.0065)*zc;
        col(rho)(k)   = Real(1.2)*std::exp(-zc/Real(8000.0));
        col(p)(k)     = col(rho)(k)*c.r_d*T;
        col(exner)(k) = std::pow(col(p)(k)/Real(1.e5), c.rcp());
        col(tk)(k)    = T;
        col(th)(k)    = T/col(exner)(k);
        col(thl)(k)   = col(th)(k);
        col(sqv)(k)   = Real(0.01)*std::exp(-zc/Real(2000.0));
        col(sqw)(k)   = col(sqv)(k);
        col(qv)(k)    = col(sqv)(k)/(Real(1.0) - col(sqv)(k));
        col(u)(k)     = Real(5.0) + Real(3.0)*std::sin(zc/Real(150.0));
        col(v)(k)     = Real(2.0)*std::cos(zc/Real(200.0));
    }
    // Face diffusivities (K/dz, zero at the ground), alternating as in a stable layer
    for (int k = 1; k < nz; ++k) {
        const Real dzk = Real(0.5)*(col(dz)(k) + col(dz)(k-1));
        col(dfm)(k) = (Real(3.0) + Real(2.0)*((k % 2) ? Real(1) : Real(-1)))/dzk;
        col(dfh)(k) = Real(0.8)*col(dfm)(k);
    }
    // Updrafts in the lowest 12 faces, downdrafts a third as strong (rho*a*w, kg/m2/s),
    // carrying values that differ from the face mean
    for (int k = 1; k <= 12; ++k) {
        const Real m = Real(0.02)*std::sin(Real(3.14159)*k/Real(13.0));
        auto face = [&](int n) { return Real(0.5)*(col(n)(k-1) + col(n)(k)); };
        col(s_aw)(k)    = m;
        col(s_awthl)(k) = m*(face(thl) + Real(0.5));
        col(s_awqv)(k)  = m*(face(sqv) + Real(5.e-4));
        col(s_awu)(k)   = m*(face(u) - Real(0.3));
        col(s_awv)(k)   = m*(face(v) + Real(0.2));
        col(sd_aw)(k)    = -m/Real(3.0);
        col(sd_awthl)(k) = col(sd_aw)(k)*(face(thl) - Real(0.4));
        col(sd_awqv)(k)  = col(sd_aw)(k)*(face(sqv) - Real(3.e-4));
        col(sd_awu)(k)   = col(sd_aw)(k)*(face(u) + Real(0.2));
        col(sd_awv)(k)   = col(sd_aw)(k)*(face(v) - Real(0.1));
    }

    MYNNTendColumns tc;
    tc.dz = col(dz); tc.rho = col(rho); tc.p = col(p); tc.exner = col(exner);
    tc.u = col(u); tc.v = col(v); tc.th = col(th); tc.tk = col(tk); tc.qv = col(qv);
    tc.qnc = tc.qni = col(zero_c);
    tc.thl = col(thl); tc.sqv = col(sqv); tc.sqc = tc.sqi = tc.sqs = col(zero_c); tc.sqw = col(sqw);
    tc.qnwfa = tc.qnifa = tc.qnbca = tc.ozone = col(zero_c);
    tc.tcd = tc.qcd = tc.diss_heat = col(zero_c);   // no sources: the fluxes alone
    tc.dfm = col(dfm); tc.dfh = col(dfh);

    MYNNTendSurface sfc;
    sfc.psfc = col(p)(0) + col(rho)(0)*c.grav*Real(0.5)*col(dz)(0);
    sfc.ust = Real(0.3); sfc.flt = Real(0.05); sfc.flq = sfc.flqv = Real(1.e-4); sfc.flqc = Real(0);
    sfc.wspd = std::sqrt(col(u)(0)*col(u)(0) + col(v)(0)*col(v)(0));
    sfc.uoce = Real(0.1); sfc.voce = Real(-0.05);

    MYNNTendMassFlux mf;
    mf.s_aw = col(s_aw); mf.s_awthl = col(s_awthl); mf.s_awqt = col(s_awqv); mf.s_awqv = col(s_awqv);
    mf.s_awqc = col(zero_c); mf.s_awu = col(s_awu); mf.s_awv = col(s_awv);
    mf.s_awqnc = mf.s_awqni = mf.s_awqnwfa = mf.s_awqnifa = mf.s_awqnbca = col(zero_c);
    mf.sd_aw = col(sd_aw); mf.sd_awthl = col(sd_awthl); mf.sd_awqt = col(sd_awqv);
    mf.sd_awqv = col(sd_awqv); mf.sd_awqc = col(zero_c); mf.sd_awu = col(sd_awu); mf.sd_awv = col(sd_awv);
    mf.sub_thl = mf.sub_sqv = mf.sub_u = mf.sub_v = col(zero_c);
    mf.det_thl = mf.det_sqv = mf.det_sqc = mf.det_u = mf.det_v = col(zero_c);

    MYNNTendFlags flag;
    flag.qc = false;
    MYNNOptions opt;   // edmf_mom = 1, mixqt = 0

    MYNNTendOutput out;
    out.du = col(du); out.dv = col(dv); out.dth = col(dth); out.dqv = col(dqv); out.dqc = col(dqc);
    out.dqi = col(dqi); out.dqs = col(dqs); out.dqnc = col(dqnc); out.dqni = col(dqni);
    out.dqnwfa = col(dqnwfa); out.dqnifa = col(dqnifa); out.dqnbca = col(dqnbca); out.dozone = col(dozone);
    out.uw = col(uw); out.vw = col(vw); out.wthl = col(wthl); out.wqv = col(wqv);

    const std::vector<Real> thl0 = v_[thl];
    mynn_tendencies(nz, delt, tc, sfc, mf, flag, opt, out, ws, c);

    // The solve's face densities: the surface density at face 0, interpolated above
    std::vector<Real> rhof(nz);
    rhof[0] = sfc.psfc/(c.r_d*(col(tk)(0) + c.p608()*col(qv)(0)));
    for (int k = 1; k < nz; ++k) {
        rhof[k] = amrex::max((col(rho)(k)*col(dz)(k-1) + col(rho)(k-1)*col(dz)(k))
                             /(col(dz)(k-1) + col(dz)(k)), Real(1.e-4));
    }

    EXPECT_EQ(out.wthl(0), sfc.flt);
    EXPECT_EQ(out.wqv(0), sfc.flqv);
    auto check = [&](const char* name, int flux, auto tend) {
        Real scale = 0;
        for (int k = 0; k < nz-1; ++k) { scale = amrex::max(scale, std::abs(col(rho)(k)*col(dz)(k)*tend(k))); }
        ASSERT_GT(scale, Real(0)) << name;
        for (int k = 0; k < nz-1; ++k) {
            const Real lhs = col(rho)(k)*col(dz)(k)*tend(k);
            const Real rhs = -(rhof[k+1]*col(flux)(k+1) - rhof[k]*col(flux)(k));
            // thl's tendency is (new - old)/delt of a value near 300 K: about 2e4 eps of scale
            EXPECT_NEAR(lhs, rhs, Real(2.e5)*real_eps*scale) << name << " k=" << k;
        }
    };
    check("u",   uw,   [&](int k) { return col(du)(k); });
    check("v",   vw,   [&](int k) { return col(dv)(k); });
    check("thl", wthl, [&](int k) { return (col(thl)(k) - thl0[k])/delt; });
    check("qv",  wqv,  [&](int k) { return col(dqv)(k); });
}
