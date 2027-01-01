#include <array>
#include <initializer_list>
#include <memory>
#include <string>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_RealBox.H>

#include <gtest/gtest.h>

#include <ERF_Constants.H>
#include <ERF_DataStruct.H>
#include <ERF_EOS.H>
#include <ERF_EulerianMicrophysics.H>
#include <ERF_IndexDefines.H>
#include <ERF_SaturationUtils.H>

#include "../../MovingBodies/ERF_GTestThrowOnAbort.H"

namespace {

using amrex::Box;
using amrex::BoxArray;
using amrex::DistributionMapping;
using amrex::Geometry;
using amrex::IntVect;
using amrex::MFIter;
using amrex::MultiFab;
using amrex::Real;

#ifdef AMREX_USE_FLOAT
constexpr Real kStateTol       = Real(1.0e-5);
constexpr Real kWaterTol       = Real(1.0e-6);
constexpr Real kSatAdjMatchTol = Real(1.0e-5);
#else
constexpr Real kStateTol       = Real(1.0e-11);
constexpr Real kWaterTol       = Real(1.0e-12);
constexpr Real kSatAdjMatchTol = Real(1.0e-7);
#endif

constexpr Real kTabsInit = Real(284.0);
constexpr Real kPresPa   = Real(92000.0);
constexpr Real kExcessQv = Real(1.5e-3);

class ScopedParmParseString
{
public:
    ScopedParmParseString (const char* prefix, const char* name, const std::string& value)
        : m_pp(prefix),
          m_name(name)
    {
        m_had_previous = m_pp.query(m_name, m_previous);
        m_pp.remove(m_name);
        m_pp.add(m_name, value);
    }

    ~ScopedParmParseString ()
    {
        m_pp.remove(m_name);
        if (m_had_previous) {
            m_pp.add(m_name, m_previous);
        }
    }

private:
    amrex::ParmParse m_pp;
    std::string m_name;
    std::string m_previous;
    bool m_had_previous = false;
};

Geometry make_unit_geometry ()
{
    const Box domain(IntVect(0, 0, 0), IntVect(1, 1, 1));
    const amrex::RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                                  {AMREX_D_DECL(100.0, 100.0, 100.0)});
    amrex::Array<int, AMREX_SPACEDIM> periodicity{AMREX_D_DECL(1, 1, 0)};
    return Geometry(domain, &real_box, amrex::CoordSys::cartesian, periodicity.data());
}

SolverChoice make_solver_choice (const MoistureType moisture_type,
                                 const std::initializer_list<PBLType> pbl_types)
{
    SolverChoice sc{};
    sc.c_p = Cp_d;
    sc.rdOcp = R_d / Cp_d;
    sc.ave_plane = 2;
    sc.moisture_type = moisture_type;
    sc.turbChoice.resize(static_cast<int>(pbl_types.size()));
    sc.use_native_shoc = false;
    int lev = 0;
    for (const PBLType pbl : pbl_types) {
        sc.turbChoice[lev].pbl_type = pbl;
        sc.use_native_shoc = sc.use_native_shoc || sc.turbChoice[lev].uses_native_shoc();
        ++lev;
    }
    return sc;
}

void fill_supersaturated_state (MultiFab& cons)
{
    Real qsatw = Real(0.0);
    erf_qsatw(kTabsInit, kPresPa * Real(0.01), qsatw);
    const Real qv = qsatw + kExcessQv;
    const Real rho = getRhogivenTandPress(kTabsInit, kPresPa, qv);
    const Real theta = getThgivenTandP(kTabsInit, kPresPa, R_d / Cp_d);

    cons.setVal(Real(0.0));
    for (MFIter mfi(cons); mfi.isValid(); ++mfi) {
        const Box bx = mfi.growntilebox();
        const auto arr = cons.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            arr(i,j,k,Rho_comp)      = rho;
            arr(i,j,k,RhoTheta_comp) = rho * theta;
            arr(i,j,k,RhoQ1_comp)    = rho * qv;
            arr(i,j,k,RhoQ2_comp)    = Real(0.0);
        });
    }
    amrex::Gpu::streamSynchronize();
}

void advance_eulerian_level (EulerianMicrophysics& micro,
                             const int lev,
                             const SolverChoice& sc,
                             const Geometry& geom,
                             MultiFab& cons,
                             const MultiFab* base_state = nullptr)
{
    std::unique_ptr<MultiFab> z_phys_nd;
    std::unique_ptr<MultiFab> detJ_cc;
    const Real dt = Real(1.0);
    micro.Set_dzmin(lev, geom.CellSize(2));
    micro.Init(lev, cons, cons.boxArray(), geom, dt, z_phys_nd, detJ_cc);
    micro.Update_Micro_Vars_Lev(lev, cons, base_state);

    amrex::Vector<amrex::Vector<MultiFab>> dummy_vars;
    amrex::Vector<std::unique_ptr<MultiFab>> dummy_z;
    amrex::GpuArray<ERF_BC, AMREX_SPACEDIM * 2> dummy_bcs{};
    micro.Advance(lev, dt, 0, Real(0.0), sc, dummy_vars, dummy_z, dummy_bcs);

    MultiFab dummy_z_lev;
    micro.Update_State_Vars_Lev(lev, cons, dummy_z_lev);
    amrex::Gpu::streamSynchronize();
}

Real reference_satadj_qc ()
{
    Real qsatw = Real(0.0);
    erf_qsatw(kTabsInit, kPresPa * Real(0.01), qsatw);
    Real tabs = kTabsInit;
    Real pres_mbar = kPresPa * Real(0.01);
    Real theta = getThgivenTandP(kTabsInit, kPresPa, R_d / Cp_d);
    Real qv = qsatw + kExcessQv;
    Real qc = Real(0.0);
    SatAdj::AdjustSatAdjCell(lcond / Cp_d, R_d / Cp_d, tabs, pres_mbar, theta, qv, qc);
    return qc;
}

void check_hierarchy_condensation (const MoistureType mt,
                                   const int ncomp,
                                   const int ngrow,
                                   const bool check_exact_satadj,
                                   const std::initializer_list<PBLType> pbls)
{
    const Geometry geom = make_unit_geometry();
    const BoxArray ba(geom.Domain());
    const DistributionMapping dm(ba);
    const int nlev = static_cast<int>(pbls.size());
    const Real qc_ref = check_exact_satadj ? reference_satadj_qc() : Real(0.0);

    SolverChoice sc = make_solver_choice(mt, pbls);
    EulerianMicrophysics micro(nlev, mt);

    int lev = 0;
    for (const PBLType pbl : pbls) {
        SCOPED_TRACE("scheme=" + amrex::getEnumNameString(mt) + " lev=" + std::to_string(lev));
        micro.Define(lev, sc);

        MultiFab cons(ba, dm, ncomp, ngrow);
        fill_supersaturated_state(cons);
        const Real rho_init = cons.max(Rho_comp);
        const Real rhoqv_init = cons.max(RhoQ1_comp);
        const Real rhotheta_init = cons.max(RhoTheta_comp);

        advance_eulerian_level(micro, lev, sc, geom, cons);

        if (pbl == PBLType::NATIVE_SHOC) {
            EXPECT_NEAR(cons.max(RhoQ2_comp), Real(0.0), kWaterTol);
            EXPECT_NEAR(cons.max(RhoQ1_comp), rhoqv_init, kStateTol);
        } else {
            EXPECT_GT(cons.max(RhoQ2_comp), Real(1.0e-4) * rho_init);
            EXPECT_GT(cons.max(RhoTheta_comp), rhotheta_init);
            if (check_exact_satadj) {
                EXPECT_NEAR(cons.max(RhoQ2_comp), rho_init * qc_ref, kSatAdjMatchTol);
                EXPECT_NEAR(cons.max(RhoQ1_comp) + cons.max(RhoQ2_comp), rhoqv_init, kWaterTol);
            }
        }
        ++lev;
    }
}

} // namespace

// Motivation: Per-level SHOC queries on SolverChoice must inspect turbChoice[lev],
// assert on out-of-range level indices when turbChoice is populated, and fall back
// to the global flag only when turbChoice is empty.
TEST(PerLevelShocCondensation, SolverChoicePerLevelQueriesAndBoundsAssert)
{
    const SolverChoice sc = make_solver_choice(
        MoistureType::SAM_NoIce, {PBLType::NATIVE_SHOC, PBLType::None});
    EXPECT_TRUE(sc.uses_shoc_family());
    EXPECT_TRUE(sc.pbl_suppresses_microphysics_condensation());
    EXPECT_TRUE(sc.uses_shoc_family(0));
    EXPECT_TRUE(sc.pbl_suppresses_microphysics_condensation(0));
    EXPECT_FALSE(sc.uses_shoc_family(1));
    EXPECT_FALSE(sc.pbl_suppresses_microphysics_condensation(1));

    EXPECT_FALSE(erf_gtest::abort_message([&] { (void)sc.uses_shoc_family(-1); }).empty());
    EXPECT_FALSE(erf_gtest::abort_message([&] { (void)sc.uses_shoc_family(2); }).empty());
    EXPECT_FALSE(erf_gtest::abort_message(
        [&] { (void)sc.pbl_suppresses_microphysics_condensation(-1); }).empty());
    EXPECT_FALSE(erf_gtest::abort_message(
        [&] { (void)sc.pbl_suppresses_microphysics_condensation(2); }).empty());

    // Empty turbChoice falls back to the global use_native_shoc flag.
    SolverChoice empty_sc{};
    empty_sc.use_native_shoc = true;
    EXPECT_TRUE(empty_sc.uses_shoc_family(0));
    EXPECT_TRUE(empty_sc.pbl_suppresses_microphysics_condensation(0));
    empty_sc.use_native_shoc = false;
    EXPECT_FALSE(empty_sc.uses_shoc_family(0));
    EXPECT_FALSE(empty_sc.pbl_suppresses_microphysics_condensation(0));
}

// Motivation: Across all six Eulerian microphysics schemes, SHOC levels must
// suppress condensation (qc == 0) while nested LES levels condense supersaturated
// vapor (qc > 0), including 3-level (SHOC, SHOC, LES) and (SHOC, LES, LES) setups.
TEST(PerLevelShocCondensation, AllSixSchemesCondenseOnlyOnLesLevels)
{
    [[maybe_unused]] ScopedParmParseString use_morr_cpp("erf", "use_morr_cpp_answer", "true");
    [[maybe_unused]] ScopedParmParseString use_wsm6_cpp("erf", "use_wsm6_cpp_answer", "true");
    [[maybe_unused]] ScopedParmParseString use_wdm6_cpp("erf", "use_wdm6_cpp_answer", "true");

    struct SchemeSpec {
        MoistureType mt;
        int ncomp;
        int ngrow;
        bool check_exact_satadj;
    };
    const SchemeSpec schemes[] = {
        {MoistureType::SatAdj,             RhoQ2_comp + 1,  1, true},
        {MoistureType::SAM_NoPrecip_NoIce, RhoQ6_comp + 1,  1, true},
        {MoistureType::Kessler_NoRain,     RhoQ3_comp + 1,  1, false},
        {MoistureType::Morrison_NoIce,     RhoQ11_comp + 1, 3, false},
        {MoistureType::WSM6,               RhoQ6_comp + 1,  3, false},
        {MoistureType::WDM6,               RhoQ11_comp + 1, 3, false}
    };

    for (const auto& s : schemes) {
        check_hierarchy_condensation(
            s.mt, s.ncomp, s.ngrow, s.check_exact_satadj,
            {PBLType::NATIVE_SHOC, PBLType::None});
    }

    // Reversed 2-level ordering and 3-level nested hierarchies.
    check_hierarchy_condensation(
        MoistureType::SatAdj, RhoQ2_comp + 1, 1, true,
        {PBLType::None, PBLType::NATIVE_SHOC});
    check_hierarchy_condensation(
        MoistureType::SAM_NoPrecip_NoIce, RhoQ6_comp + 1, 1, true,
        {PBLType::NATIVE_SHOC, PBLType::NATIVE_SHOC, PBLType::None});
    check_hierarchy_condensation(
        MoistureType::SAM_NoPrecip_NoIce, RhoQ6_comp + 1, 1, true,
        {PBLType::NATIVE_SHOC, PBLType::None, PBLType::None});
}

// Motivation: Calling Define(sc) without SetCurrentLevel leaves m_level == 0,
// so populated turbChoice inspects level 0 and empty turbChoice falls back to
// sc.use_native_shoc.
TEST(PerLevelShocCondensation, DefineWithoutSetCurrentLevelUsesLevelZeroOrGlobalFallback)
{
    const Geometry geom = make_unit_geometry();
    const BoxArray ba(geom.Domain());
    const DistributionMapping dm(ba);

    auto run_satadj_and_return_rho_qc = [&] (SolverChoice& sc) {
        SatAdj satadj;
        satadj.Define(sc);

        MultiFab cons(ba, dm, RhoQ2_comp + 1, 1);
        fill_supersaturated_state(cons);
        std::unique_ptr<MultiFab> z_phys_nd;
        std::unique_ptr<MultiFab> detJ_cc;
        satadj.Init(cons, ba, geom, Real(1.0), z_phys_nd, detJ_cc);
        satadj.Update_Micro_Vars(cons);
        satadj.Advance(Real(1.0), sc);
        MultiFab dummy_z;
        satadj.Update_State_Vars(cons, dummy_z);
        amrex::Gpu::streamSynchronize();
        return cons.max(RhoQ2_comp);
    };

    // Empty turbChoice falls back to global use_native_shoc.
    {
        SolverChoice sc{};
        sc.c_p = Cp_d;
        sc.rdOcp = R_d / Cp_d;
        sc.moisture_type = MoistureType::SatAdj;
        sc.use_native_shoc = true;
        EXPECT_NEAR(run_satadj_and_return_rho_qc(sc), Real(0.0), kWaterTol);
    }

    // Populated turbChoice inspects level 0 (default m_level == 0).
    {
        SolverChoice sc = make_solver_choice(MoistureType::SatAdj, {PBLType::NATIVE_SHOC});
        EXPECT_NEAR(run_satadj_and_return_rho_qc(sc), Real(0.0), kWaterTol);
    }
    {
        SolverChoice sc = make_solver_choice(
            MoistureType::SatAdj, {PBLType::None, PBLType::NATIVE_SHOC});
        EXPECT_GT(run_satadj_and_return_rho_qc(sc), Real(1.0e-4));
    }
}

// Motivation: theta must receive all of the latent heating, whether the level is compressible,
// anelastic or pseudo-incompressible. The schemes heat at constant pressure (dT = L dq / c_p), so
// theta must rise by L dq / (c_p pi), with pi from the pressure before the step (compressible) or
// from the base state (the other two). Converting T back to theta at fixed density, which WSM6
// used to do on compressible levels, keeps only about three quarters of it.
TEST(CondensationHeating, ThetaGetsAllOfTheLatentHeat)
{
    [[maybe_unused]] ScopedParmParseString use_morr_cpp("erf", "use_morr_cpp_answer", "true");
    [[maybe_unused]] ScopedParmParseString use_wsm6_cpp("erf", "use_wsm6_cpp_answer", "true");
    [[maybe_unused]] ScopedParmParseString use_wdm6_cpp("erf", "use_wdm6_cpp_answer", "true");

    struct SchemeSpec {
        MoistureType mt;
        int ncomp;
        int ngrow;
    };
    const SchemeSpec schemes[] = {
        {MoistureType::SatAdj,         RhoQ2_comp + 1,  1},
        {MoistureType::SAM,            RhoQ6_comp + 1,  1},
        {MoistureType::Kessler,        RhoQ3_comp + 1,  1},
        {MoistureType::Morrison,       RhoQ11_comp + 1, 3},
        {MoistureType::WSM6,           RhoQ6_comp + 1,  3},
        {MoistureType::WDM6,           RhoQ11_comp + 1, 3}
    };

    const Geometry geom = make_unit_geometry();
    const BoxArray ba(geom.Domain());
    const DistributionMapping dm(ba);

    for (const auto mode : {CompressibilityType::FullyCompressible,
                            CompressibilityType::Anelastic,
                            CompressibilityType::PseudoIncompressible}) {
    for (const auto& s : schemes) {
        const std::string name = amrex::getEnumNameString(s.mt) + "_" + amrex::getEnumNameString(mode);
        SCOPED_TRACE(name);
        SolverChoice sc = make_solver_choice(s.mt, {PBLType::None});
        sc.compressibility_type = {mode};
        EulerianMicrophysics micro(1, s.mt);
        micro.Define(0, sc);

        MultiFab cons(ba, dm, s.ncomp, s.ngrow);
        fill_supersaturated_state(cons);
        MultiFab base_state(ba, dm, BaseState::num_comps, s.ngrow);
        base_state.setVal(Real(0.0));
        base_state.setVal(kPresPa, BaseState::p0_comp, 1, s.ngrow);
        const Real rho = cons.max(Rho_comp);
        const Real theta_before = cons.max(RhoTheta_comp) / rho;
        const Real qv_before = cons.max(RhoQ1_comp) / rho;
        advance_eulerian_level(micro, 0, sc, geom, cons,
            (mode == CompressibilityType::FullyCompressible) ? nullptr : &base_state);

        const Real condensed = qv_before - cons.max(RhoQ1_comp) / rho;
        ASSERT_GT(condensed, Real(1.0e-4));
        const Real exner = getExnergivenP(kPresPa, R_d / Cp_d);
        const Real expected = lcond * condensed / (Cp_d * exner);
        const Real actual = cons.max(RhoTheta_comp) / rho - theta_before;
        // The schemes differ by a few percent in L(T) and in the vapor's share of c_p. The
        // fixed-density conversion is about 25% low.
        EXPECT_NEAR(actual / expected, Real(1.0), Real(0.05));
        ::testing::Test::RecordProperty(name.c_str(), std::to_string(actual / expected).c_str());
    }
    }
}
