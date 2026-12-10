#include <string>
#include <vector>

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <ERF_DataStruct.H>

#include "../MovingBodies/ERF_GTestThrowOnAbort.H"

namespace {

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

SolverChoice init_multilevel_solver_choice (const std::string& prefix,
                                            const std::vector<std::string>& pbl_types,
                                            const std::vector<std::string>& les_types)
{
    amrex::ParmParse pp(prefix);
    pp.remove("init_type");
    pp.remove("pbl_type");
    pp.remove("les_type");
    pp.add("init_type", std::string("Uniform"));
    pp.addarr("pbl_type", pbl_types);
    pp.addarr("les_type", les_types);

    SolverChoice sc;
    sc.init_params(static_cast<int>(pbl_types.size()) - 1, prefix);
    return sc;
}

} // namespace

// Motivation: Per-level host vertical diffusion ownership and effective implicit
// diffusion queries must resolve per level (including mixed SHOC, MYNN-EDMF
// tendency coupling, and LES hierarchies), assert on out-of-range level indices
// when turbChoice is populated, and fall back to the global query only when
// turbChoice is empty.
TEST(PerLevelImplicitDiffusion, OwnershipAndEffectiveQueriesWithBoundsAssert)
{
    SolverChoice sc{};
    sc.use_native_shoc = true;
    sc.use_pbl_column_mixing = true;
    sc.shoc_momentum_transport = ShocMomentumTransport::None;
    sc.turbChoice.resize(3);
    sc.turbChoice[0].pbl_type = PBLType::NATIVE_SHOC;
    sc.turbChoice[1].pbl_type = PBLType::MYNNEDMF;
    sc.turbChoice[1].mynnedmf_tendencies = true;
    sc.turbChoice[2].pbl_type = PBLType::None;
    sc.turbChoice[2].les_type = LESType::Deardorff;

    // Level 0 (SHOC with momentum_transport = none): host owns momentum only.
    EXPECT_FALSE(sc.host_owns_vertical_scalar_diffusion(0));
    EXPECT_TRUE(sc.host_owns_vertical_momentum_diffusion(0));
    EXPECT_FALSE(sc.do_implicit_thermal_diffusion(0));
    EXPECT_FALSE(sc.do_implicit_moisture_diffusion(0));
    EXPECT_FALSE(sc.do_implicit_ke_diffusion(0));
    EXPECT_TRUE(sc.do_implicit_momentum_diffusion(0));

    // Level 1 (MYNN-EDMF tendency): PBL owns both scalars and momentum.
    EXPECT_FALSE(sc.host_owns_vertical_scalar_diffusion(1));
    EXPECT_FALSE(sc.host_owns_vertical_momentum_diffusion(1));
    EXPECT_FALSE(sc.do_implicit_thermal_diffusion(1));
    EXPECT_FALSE(sc.do_implicit_moisture_diffusion(1));
    EXPECT_FALSE(sc.do_implicit_ke_diffusion(1));
    EXPECT_FALSE(sc.do_implicit_momentum_diffusion(1));

    // Level 2 (Deardorff LES): host owns all vertical diffusion.
    EXPECT_TRUE(sc.host_owns_vertical_scalar_diffusion(2));
    EXPECT_TRUE(sc.host_owns_vertical_momentum_diffusion(2));
    EXPECT_TRUE(sc.do_implicit_thermal_diffusion(2));
    EXPECT_TRUE(sc.do_implicit_moisture_diffusion(2));
    EXPECT_TRUE(sc.do_implicit_ke_diffusion(2));
    EXPECT_TRUE(sc.do_implicit_momentum_diffusion(2));

    // Domain-BC disables (as in ERF_InitBCs.cpp) propagate to all levels.
    sc.implicit_thermal_diffusion = false;
    sc.implicit_momentum_diffusion = false;
    EXPECT_FALSE(sc.do_implicit_thermal_diffusion(2));
    EXPECT_FALSE(sc.do_implicit_momentum_diffusion(0));
    EXPECT_FALSE(sc.do_implicit_momentum_diffusion(2));
    EXPECT_TRUE(sc.do_implicit_moisture_diffusion(2));
    EXPECT_TRUE(sc.do_implicit_ke_diffusion(2));

    // Out-of-range level indices assert when turbChoice is populated.
    EXPECT_FALSE(erf_gtest::abort_message([&] { (void)sc.host_owns_vertical_scalar_diffusion(-1); }).empty());
    EXPECT_FALSE(erf_gtest::abort_message([&] { (void)sc.host_owns_vertical_scalar_diffusion(3); }).empty());
    EXPECT_FALSE(erf_gtest::abort_message([&] { (void)sc.host_owns_vertical_momentum_diffusion(-1); }).empty());
    EXPECT_FALSE(erf_gtest::abort_message([&] { (void)sc.host_owns_vertical_momentum_diffusion(3); }).empty());

    // Empty turbChoice falls back to the global ownership query.
    SolverChoice empty_sc{};
    empty_sc.use_native_shoc = true;
    empty_sc.shoc_momentum_transport = ShocMomentumTransport::StateUpdate;
    EXPECT_FALSE(empty_sc.host_owns_vertical_scalar_diffusion(0));
    EXPECT_FALSE(empty_sc.host_owns_vertical_momentum_diffusion(0));
    empty_sc.shoc_momentum_transport = ShocMomentumTransport::None;
    EXPECT_FALSE(empty_sc.host_owns_vertical_scalar_diffusion(0));
    EXPECT_TRUE(empty_sc.host_owns_vertical_momentum_diffusion(0));
}

// Motivation: SolverChoice::init_params must turn off vert_implicit_fac only on
// levels whose PBL scheme owns vertical diffusion, preserving vertical implicit
// diffusion on nested non-SHOC/non-tendency LES levels (erf-model/ERF#5589).
TEST(PerLevelImplicitDiffusion, InitParamsPreservesImplicitSolveOnNestedLesLevels)
{
    [[maybe_unused]] ScopedParmParseString zlo_bc("zlo", "type", "surface_layer");

    // 3-level (SHOC, SHOC, Deardorff) with default SHOC momentum_transport = state_update.
    {
        [[maybe_unused]] ScopedParmParseString mom("erf.shoc", "momentum_transport", "state_update");
        const SolverChoice sc = init_multilevel_solver_choice(
            "per_lev_imp_shoc2_les",
            {"NATIVE_SHOC", "NATIVE_SHOC", "None"},
            {"None", "None", "Deardorff"});

        for (int lev : {0, 1}) {
            EXPECT_FALSE(sc.do_implicit_thermal_diffusion(lev));
            EXPECT_FALSE(sc.do_implicit_moisture_diffusion(lev));
            EXPECT_FALSE(sc.do_implicit_ke_diffusion(lev));
            EXPECT_FALSE(sc.do_implicit_momentum_diffusion(lev));
            EXPECT_EQ(sc.vert_implicit_fac[lev][0], amrex::Real(0));
            EXPECT_EQ(sc.vert_implicit_fac[lev][1], amrex::Real(0));
            EXPECT_EQ(sc.vert_implicit_fac[lev][2], amrex::Real(0));
        }
        EXPECT_TRUE(sc.do_implicit_thermal_diffusion(2));
        EXPECT_TRUE(sc.do_implicit_moisture_diffusion(2));
        EXPECT_TRUE(sc.do_implicit_ke_diffusion(2));
        EXPECT_TRUE(sc.do_implicit_momentum_diffusion(2));
        EXPECT_EQ(sc.vert_implicit_fac[2][0], amrex::Real(1));
        EXPECT_EQ(sc.vert_implicit_fac[2][1], amrex::Real(1));
        EXPECT_EQ(sc.vert_implicit_fac[2][2], amrex::Real(0));
    }

    // 2-level (SHOC with momentum_transport = none, Deardorff): L0 keeps momentum
    // implicit solve only; L1 keeps all four components implicit.
    {
        [[maybe_unused]] ScopedParmParseString mom("erf.shoc", "momentum_transport", "none");
        const SolverChoice sc = init_multilevel_solver_choice(
            "per_lev_imp_shoc_nomom_les",
            {"NATIVE_SHOC", "None"},
            {"None", "Deardorff"});

        EXPECT_FALSE(sc.do_implicit_thermal_diffusion(0));
        EXPECT_FALSE(sc.do_implicit_moisture_diffusion(0));
        EXPECT_FALSE(sc.do_implicit_ke_diffusion(0));
        EXPECT_TRUE(sc.do_implicit_momentum_diffusion(0));
        EXPECT_EQ(sc.vert_implicit_fac[0][0], amrex::Real(1));
        EXPECT_EQ(sc.vert_implicit_fac[0][1], amrex::Real(1));

        EXPECT_TRUE(sc.do_implicit_thermal_diffusion(1));
        EXPECT_TRUE(sc.do_implicit_moisture_diffusion(1));
        EXPECT_TRUE(sc.do_implicit_ke_diffusion(1));
        EXPECT_TRUE(sc.do_implicit_momentum_diffusion(1));
        EXPECT_EQ(sc.vert_implicit_fac[1][0], amrex::Real(1));
        EXPECT_EQ(sc.vert_implicit_fac[1][1], amrex::Real(1));
    }

    // 2-level (MYNNEDMF tendency coupling, Deardorff): L0 disables vertical implicit
    // solve; L1 keeps vertical implicit solve enabled.
    {
        [[maybe_unused]] ScopedParmParseString mynn("erf.mynnedmf", "coupling", "tendency");
        const SolverChoice sc = init_multilevel_solver_choice(
            "per_lev_imp_mynn_tend_les",
            {"MYNNEDMF", "None"},
            {"None", "Deardorff"});

        EXPECT_FALSE(sc.do_implicit_thermal_diffusion(0));
        EXPECT_FALSE(sc.do_implicit_momentum_diffusion(0));
        EXPECT_EQ(sc.vert_implicit_fac[0][0], amrex::Real(0));
        EXPECT_EQ(sc.vert_implicit_fac[0][1], amrex::Real(0));

        EXPECT_TRUE(sc.do_implicit_thermal_diffusion(1));
        EXPECT_TRUE(sc.do_implicit_moisture_diffusion(1));
        EXPECT_TRUE(sc.do_implicit_ke_diffusion(1));
        EXPECT_TRUE(sc.do_implicit_momentum_diffusion(1));
        EXPECT_EQ(sc.vert_implicit_fac[1][0], amrex::Real(1));
        EXPECT_EQ(sc.vert_implicit_fac[1][1], amrex::Real(1));
    }
}
