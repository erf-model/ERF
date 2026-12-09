#include "ERF_ShocStructure.H"
#include "ERF_Constants.H"
#include "ERF_ShocThermoUtils.H"
#include "ERF_ShocTestUtils.H"
#include "ERF_ShocTypes.H"

#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

TEST(ShocRuntimeOptions, DefaultsValidate)
{
    ShocRuntimeOptions opts;
    EXPECT_NO_FATAL_FAILURE(validate_shoc_runtime_options(opts));
    EXPECT_GT(opts.length_fac, 0.0);
    EXPECT_GE(opts.coeff_km, 0.0);
    EXPECT_GE(opts.coeff_kh, 0.0);
    EXPECT_FALSE(opts.debug_summary);
    EXPECT_EQ(opts.transport_mode, ShocTransportMode::StateUpdate);
    EXPECT_EQ(opts.momentum_transport, ShocMomentumTransport::StateUpdate);
}

TEST(ShocRuntimeOptions, TransportModeHelpersMatchIntent)
{
    EXPECT_TRUE(shoc_uses_momentum_state_update(ShocMomentumTransport::StateUpdate));
    EXPECT_FALSE(shoc_uses_momentum_state_update(ShocMomentumTransport::None));
    EXPECT_TRUE(shoc_disables_momentum_transport(ShocMomentumTransport::None));
    EXPECT_FALSE(shoc_disables_momentum_transport(ShocMomentumTransport::StateUpdate));
    EXPECT_EQ(std::string(shoc_transport_mode_name(ShocTransportMode::StateUpdate)), "state_update");
    EXPECT_EQ(std::string(shoc_momentum_transport_name(ShocMomentumTransport::StateUpdate)), "state_update");
    EXPECT_EQ(std::string(shoc_momentum_transport_name(ShocMomentumTransport::None)), "none");
}

namespace
{
class ScopedParmParseString
{
public:
    ScopedParmParseString (const char* name, const std::string& value)
        : m_pp("erf.shoc"),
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

class ScopedParmParseRemoval
{
public:
    explicit ScopedParmParseRemoval (const char* name)
        : m_pp("erf.shoc"),
          m_name(name)
    {
        m_had_previous = m_pp.query(m_name, m_previous);
        m_pp.remove(m_name);
    }

    ~ScopedParmParseRemoval ()
    {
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

void
shift_column_heights (ShocColumnData& col, amrex::Real offset)
{
    auto zt = col.zt.array();
    auto zi = col.zi.array();
    for (int k = 0; k < col.layout.nlev; ++k) {
        zt(0,k,0) += offset;
    }
    for (int k = 0; k <= col.layout.nlev; ++k) {
        zi(0,k,0) += offset;
    }
    shoc_test::sync();
}

ShocColumnData
make_first_level_ri_crossing_column (amrex::Real surface_sensible_flux)
{
    auto col = shoc_test::make_column(2);
    auto thetal = col.thetal.array();
    auto qv = col.qv.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();
    auto qw = col.qw.array();
    auto u = col.u.array();
    auto v = col.v.array();

    // Nominally target a Richardson number well above the critical value;
    // the expected crossing below is derived from the represented state.
    constexpr amrex::Real theta_increment = amrex::Real(0.002752293577981651);
    for (int k = 0; k < col.layout.nlev; ++k) {
        thetal(0,k,0) = amrex::Real(300.0) + theta_increment * k;
        qv(0,k,0) = amrex::Real(0.0);
        qc(0,k,0) = amrex::Real(0.0);
        qi(0,k,0) = amrex::Real(0.0);
        qw(0,k,0) = amrex::Real(0.0);
        u(0,k,0) = amrex::Real(2.0);
        v(0,k,0) = amrex::Real(1.0);
    }

    shoc::set_fab_val(col.surf_sens_flux, surface_sensible_flux, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_lat_flux, amrex::Real(0.0), shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_tau_u, amrex::Real(0.0), shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_tau_v, amrex::Real(0.0), shoc::InitRunOn::Host);
    shoc_test::sync();

    return col;
}
}

TEST(ShocRuntimeOptions, LegacyTendenciesTransportModeIsRejected)
{
    ShocRuntimeOptions opts;
    std::string error_message;
    EXPECT_FALSE(parse_shoc_transport_mode_string("tendencies", opts.transport_mode, error_message));
    EXPECT_NE(error_message.find("removed for native SHOC"), std::string::npos);
}

TEST(ShocRuntimeOptions, RemovedScalarHostDiffusionModeIsRejected)
{
    ShocRuntimeOptions opts;
    std::string error_message;
    EXPECT_FALSE(parse_shoc_transport_mode_string("HOST_DIFFUSION", opts.transport_mode,
                                                  error_message));
    EXPECT_NE(error_message.find("has been removed for native SHOC"), std::string::npos);
    EXPECT_NE(error_message.find("Use erf.shoc.transport_mode = state_update"),
              std::string::npos);
}

TEST(ShocRuntimeOptions, RemovedMomentumHostDiffusionModeIsRejected)
{
    ShocMomentumTransport transport = ShocMomentumTransport::StateUpdate;
    std::string error_message;
    EXPECT_FALSE(parse_shoc_momentum_transport_string("HoSt_DiFfUsIoN", transport,
                                                      error_message));
    EXPECT_NE(error_message.find("has been removed for native SHOC"), std::string::npos);
    EXPECT_NE(error_message.find("'state_update'"), std::string::npos);
    EXPECT_NE(error_message.find("'none'"), std::string::npos);
}

TEST(ShocRuntimeOptions, InvalidMomentumTransportIsRejected)
{
    ShocMomentumTransport transport = ShocMomentumTransport::None;
    std::string error_message;
    EXPECT_FALSE(parse_shoc_momentum_transport_string("tendons", transport, error_message));
    EXPECT_NE(error_message.find("erf.shoc.momentum_transport"), std::string::npos);
    EXPECT_NE(error_message.find("'none'"), std::string::npos);
    EXPECT_NE(error_message.find("'state_update'"), std::string::npos);
    EXPECT_EQ(error_message.find("host_diffusion"), std::string::npos);
}

TEST(ShocRuntimeOptions, InvalidScalarTransportAdvertisesOnlyStateUpdate)
{
    ShocRuntimeOptions opts;
    std::string error_message;
    EXPECT_FALSE(parse_shoc_transport_mode_string("unknown", opts.transport_mode, error_message));
    EXPECT_NE(error_message.find("'state_update'"), std::string::npos);
    EXPECT_EQ(error_message.find("host_diffusion"), std::string::npos);
}

TEST(ShocRuntimeOptions, SharedReaderUsesDefaultsAndAcceptsSupportedModes)
{
    ScopedParmParseRemoval remove_transport("transport_mode");
    ScopedParmParseRemoval remove_momentum("momentum_transport");

    ShocRuntimeOptions defaults;
    read_shoc_transport_modes(defaults.transport_mode, defaults.momentum_transport);
    EXPECT_EQ(defaults.transport_mode, ShocTransportMode::StateUpdate);
    EXPECT_EQ(defaults.momentum_transport, ShocMomentumTransport::StateUpdate);

    ScopedParmParseString transport("transport_mode", "state_update");
    ScopedParmParseString momentum("momentum_transport", "none");
    ShocTransportMode transport_mode = ShocTransportMode::StateUpdate;
    ShocMomentumTransport momentum_mode = ShocMomentumTransport::StateUpdate;
    read_shoc_transport_modes(transport_mode, momentum_mode);
    EXPECT_EQ(transport_mode, ShocTransportMode::StateUpdate);
    EXPECT_EQ(momentum_mode, ShocMomentumTransport::None);
}

TEST(SolverChoice, NativeStateUpdateOwnsNoVerticalDiffusion)
{
    SolverChoice choice;
    choice.use_native_shoc = true;
    choice.shoc_transport_mode = ShocTransportMode::StateUpdate;
    choice.shoc_momentum_transport = ShocMomentumTransport::StateUpdate;

    EXPECT_FALSE(choice.host_owns_vertical_scalar_diffusion());
    EXPECT_FALSE(choice.host_owns_vertical_momentum_diffusion());
}

TEST(SolverChoice, NativeMomentumNoneLeavesHostMomentumOwnership)
{
    SolverChoice choice;
    choice.use_native_shoc = true;
    choice.shoc_transport_mode = ShocTransportMode::StateUpdate;
    choice.shoc_momentum_transport = ShocMomentumTransport::None;

    EXPECT_FALSE(choice.host_owns_vertical_scalar_diffusion());
    EXPECT_TRUE(choice.host_owns_vertical_momentum_diffusion());
}

TEST(SolverChoice, NonNativeShocRetainsGenericHostOwnership)
{
    SolverChoice choice;
    choice.use_native_shoc = false;

    EXPECT_TRUE(choice.host_owns_vertical_scalar_diffusion());
    EXPECT_TRUE(choice.host_owns_vertical_momentum_diffusion());
}

// Motivation: the vertical diffusion is handed to the PBL scheme only on the levels where it
// runs; a nested LES level without one keeps it (erf-model/ERF#5589)
TEST(SolverChoice, HostOwnershipFollowsEachLevelsPBLScheme)
{
    SolverChoice choice;
    choice.turbChoice.resize(4);
    choice.turbChoice[0].pbl_type = PBLType::NATIVE_SHOC;
    choice.turbChoice[1].pbl_type = PBLType::None;
    choice.turbChoice[2].pbl_type = PBLType::MYNNEDMF;
    choice.turbChoice[2].mynnedmf_tendencies = true;
    choice.turbChoice[3].pbl_type = PBLType::MYNNEDMF;
    choice.use_native_shoc = true;
    choice.use_pbl_column_mixing = true;
    choice.shoc_momentum_transport = ShocMomentumTransport::None;

    // Over all levels the host owns no scalar diffusion, as before
    EXPECT_FALSE(choice.host_owns_vertical_scalar_diffusion());

    EXPECT_FALSE(choice.host_owns_vertical_scalar_diffusion(0));   // SHOC
    EXPECT_TRUE (choice.host_owns_vertical_momentum_diffusion(0)); // erf.shoc.momentum_transport = none
    EXPECT_TRUE (choice.host_owns_vertical_scalar_diffusion(1));   // no PBL scheme
    EXPECT_TRUE (choice.host_owns_vertical_momentum_diffusion(1));
    EXPECT_FALSE(choice.host_owns_vertical_scalar_diffusion(2));   // MYNN-EDMF, tendency coupling
    EXPECT_FALSE(choice.host_owns_vertical_momentum_diffusion(2));
    EXPECT_TRUE (choice.host_owns_vertical_scalar_diffusion(3));   // MYNN-EDMF, diffusivities only
    EXPECT_TRUE (choice.host_owns_vertical_momentum_diffusion(3));
}

// Motivation: SolverChoice::init_params turned the vertical implicit diffusion off on every
// level when any level used SHOC.  With SHOC on level 0 and Deardorff LES on level 1, level 1
// must keep it (erf-model/ERF#5589)
TEST(SolverChoice, InitParamsKeepsImplicitDiffusionOnNonShocLevels)
{
    constexpr char prefix[] = "shoc_per_level_implicit_test";
    amrex::ParmParse pp(prefix);
    pp.add("init_type", "ConstantDensity");
    pp.addarr("pbl_type", std::vector<std::string>{"NATIVE_SHOC", "None"});
    pp.addarr("les_type", std::vector<std::string>{"None", "Deardorff"});

    // SHOC needs a surface layer at the bottom; take the key out again for the tests that follow
    struct ScopedZloType {
        amrex::ParmParse zlo{"zlo"};
        std::string previous;
        bool had_previous = zlo.query("type", previous);
        ScopedZloType () { zlo.remove("type"); zlo.add("type", std::string("surface_layer")); }
        ~ScopedZloType () { zlo.remove("type"); if (had_previous) { zlo.add("type", previous); } }
    } zlo_type;

    // init_params writes the static members of SolverChoice; restore them for the tests that follow
    struct ScopedSolverChoiceStatics {
        InitType      init_type      = SolverChoice::init_type;
        SoundingType  sounding_type  = SolverChoice::sounding_type;
        TerrainType   terrain_type   = SolverChoice::terrain_type;
        bool          flat_terrain   = SolverChoice::flat_terrain;
        BuildingsType buildings_type = SolverChoice::buildings_type;
        bool          use_real_bcs   = SolverChoice::use_real_bcs;
        MeshType      mesh_type      = SolverChoice::mesh_type;
        ~ScopedSolverChoiceStatics () {
            SolverChoice::init_type      = init_type;
            SolverChoice::sounding_type  = sounding_type;
            SolverChoice::terrain_type   = terrain_type;
            SolverChoice::flat_terrain   = flat_terrain;
            SolverChoice::buildings_type = buildings_type;
            SolverChoice::use_real_bcs   = use_real_bcs;
            SolverChoice::mesh_type      = mesh_type;
        }
    } restore_statics;

    SolverChoice choice;
    choice.init_params(1, prefix);

    ASSERT_EQ(choice.implicit_thermal_diffusion.size(), 2);
    // Level 0: SHOC owns the vertical diffusion of scalars and momenta
    EXPECT_FALSE(choice.implicit_thermal_diffusion [0]);
    EXPECT_FALSE(choice.implicit_moisture_diffusion[0]);
    EXPECT_FALSE(choice.implicit_ke_diffusion      [0]);
    EXPECT_FALSE(choice.implicit_momentum_diffusion[0]);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(choice.vert_implicit_fac[0][i], amrex::Real(0));
    }
    // Level 1: the default implicit solve
    EXPECT_TRUE(choice.implicit_thermal_diffusion [1]);
    EXPECT_TRUE(choice.implicit_moisture_diffusion[1]);
    EXPECT_TRUE(choice.implicit_ke_diffusion      [1]);
    EXPECT_TRUE(choice.implicit_momentum_diffusion[1]);
    EXPECT_GT(choice.vert_implicit_fac[1][0], amrex::Real(0));
}

TEST(ShocStructure, SurfaceLayerUsesUstarFloorAndFiniteObukhov)
{
    auto col = shoc_test::make_column(4);
    auto wthv = col.wthv_sec.array();
    for (int k = 1; k < col.layout.nlev; ++k) {
        wthv(0,k,0) = 1.0e-3 * k;
    }
    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
    });

    const auto ustar = col.ustar.const_array();
    const auto obklen = col.obklen.const_array();
    const auto wthv_out = col.wthv_sec.const_array();

    EXPECT_DOUBLE_EQ(ustar(0,0,0), amrex::Real(0.01));
    EXPECT_TRUE(std::isfinite(obklen(0,0,0)));
    EXPECT_DOUBLE_EQ(wthv_out(0,0,0), wthv_out(0,0,0));
    for (int k = 1; k < col.layout.nlev; ++k) {
        // Compare against the value represented by amrex::Real, not the
        // ideal double literal that was used to initialize the float field.
        EXPECT_DOUBLE_EQ(wthv_out(0,k,0), amrex::Real(1.0e-3) * k);
    }
}

TEST(ShocStructure, SurfaceLayerObukhovUsesClampedUstar)
{
    auto col = shoc_test::make_column(4);
    auto thetal = col.thetal.array();
    auto qv = col.qv.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();
    auto exner = col.exner.array();

    thetal(0,0,0) = 300.0;
    qv(0,0,0) = 0.010;
    qc(0,0,0) = 0.0;
    qi(0,0,0) = 0.0;
    exner(0,0,0) = 1.0;

    shoc::set_fab_val(col.surf_tau_u, 0.0, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_tau_v, 0.0, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_sens_flux, 0.02, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_lat_flux, 0.0, shoc::InitRunOn::Host);

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
    });

    const amrex::Real thv_sfc = amrex::Real(300.0) *
                                (amrex::Real(1.0) + amrex::Real(0.61) * amrex::Real(0.010));
    const amrex::Real ustar = amrex::Real(0.01);
    const amrex::Real ustar_cu = ustar * ustar * ustar;
    const amrex::Real kbfs = amrex::Real(0.02);
    const amrex::Real expected_obk = -thv_sfc * ustar_cu /
                                     (CONST_GRAV * KAPPA * (kbfs + amrex::Real(1.0e-10)));

    EXPECT_DOUBLE_EQ(col.ustar.const_array()(0,0,0), ustar);
    // The SINGLE result differs by 2.33e-10 at |obk| ~= 3.75e-3 in the
    // baseline; eight output-scale ulps leave a narrow roundoff envelope.
    EXPECT_NEAR(col.obklen.const_array()(0,0,0), expected_obk,
                shoc_test::precision_scaled_tolerance(amrex::Real(1.0e-12),
                                                       expected_obk, 8));
}

TEST(ShocStructure, SurfaceLayerUsesShocThermodynamicMapping)
{
    auto col = shoc_test::make_column(4);
    auto thetal = col.thetal.array();
    auto qv = col.qv.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();
    auto qw = col.qw.array();

    thetal(0,0,0) = 298.0;
    qv(0,0,0) = 0.010;
    qc(0,0,0) = 1.0e-3;
    qi(0,0,0) = 2.0e-4;
    qw(0,0,0) = qv(0,0,0) + qc(0,0,0) + qi(0,0,0);
    for (int k = 1; k < col.layout.nlev; ++k) {
        col.wthv_sec.array()(0,k,0) = 5.0e-4 * k;
    }
    shoc::set_fab_val(col.surf_tau_u, 0.04, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_tau_v, 0.03, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_sens_flux, 0.02, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_lat_flux, 2.0e-4, shoc::InitRunOn::Host);

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
    });

    const amrex::Real qc_sfc = amrex::Real(1.0e-3);
    const amrex::Real qi_sfc = amrex::Real(2.0e-4);
    const amrex::Real cldliq = qc_sfc + qi_sfc;
    const amrex::Real th_sfc = amrex::Real(298.0) +
                               (L_v * qc_sfc + shoc::latent_sublimation() * qi_sfc) / Cp_d;
    const amrex::Real thv_sfc = th_sfc *
                                (amrex::Real(1.0) + amrex::Real(0.61) * amrex::Real(0.010) - cldliq);
    const amrex::Real ustar_raw = std::sqrt(std::sqrt(amrex::Real(0.04) * amrex::Real(0.04) +
                                                      amrex::Real(0.03) * amrex::Real(0.03)));
    const amrex::Real ustar = amrex::max(amrex::Real(0.01), ustar_raw);
    const amrex::Real kbfs = amrex::Real(0.02) + amrex::Real(0.61) * th_sfc * amrex::Real(2.0e-4);
    const amrex::Real expected_obk = -thv_sfc * std::pow(ustar, 3) /
                                     (CONST_GRAV * KAPPA * (kbfs + amrex::Real(1.0e-10)));

    EXPECT_NEAR(col.ustar.const_array()(0,0,0), ustar, 1.0e-12);
    EXPECT_NEAR(col.obklen.const_array()(0,0,0), expected_obk,
                shoc_test::precision_scaled_tolerance(amrex::Real(1.0e-10),
                                                       expected_obk, 8));
    EXPECT_NEAR(col.wthv_sec.const_array()(0,0,0), kbfs,
                shoc_test::precision_scaled_tolerance(amrex::Real(1.0e-12), kbfs, 4));
    for (int k = 1; k < col.layout.nlev; ++k) {
        EXPECT_DOUBLE_EQ(col.wthv_sec.const_array()(0,k,0), amrex::Real(5.0e-4) * k);
    }
}

TEST(ShocStructure, SurfaceLayerThermodynamicMappingUsesExner)
{
    auto col = shoc_test::make_column(4);
    auto thetal = col.thetal.array();
    auto qv = col.qv.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();
    auto qw = col.qw.array();
    auto exner = col.exner.array();

    thetal(0,0,0) = 298.0;
    qv(0,0,0) = 0.010;
    qc(0,0,0) = 1.0e-3;
    qi(0,0,0) = 2.0e-4;
    qw(0,0,0) = qv(0,0,0) + qc(0,0,0) + qi(0,0,0);
    exner(0,0,0) = 0.8;
    shoc::set_fab_val(col.surf_tau_u, 0.04, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_tau_v, 0.03, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_sens_flux, 0.02, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_lat_flux, 2.0e-4, shoc::InitRunOn::Host);

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
    });

    const amrex::Real qc_sfc = amrex::Real(1.0e-3);
    const amrex::Real qi_sfc = amrex::Real(2.0e-4);
    const amrex::Real theta_sfc = amrex::Real(298.0) +
                                  (L_v * qc_sfc + shoc::latent_sublimation() * qi_sfc) /
                                  (Cp_d * amrex::Real(0.8));
    const amrex::Real kbfs = amrex::Real(0.02) + amrex::Real(0.61) * theta_sfc * amrex::Real(2.0e-4);

    EXPECT_NEAR(col.wthv_sec.const_array()(0,0,0), kbfs,
                shoc_test::precision_scaled_tolerance(amrex::Real(1.0e-12), kbfs, 4))
        << "SHOC theta_l to theta conversion must divide the latent term by ERF exner.";
}

TEST(ShocStructure, SurfaceLayerMatchesTranslatedE3smFixture)
{
    auto col = shoc_test::make_column(4);
    auto thetal = col.thetal.array();
    auto qv = col.qv.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();
    auto qw = col.qw.array();

    thetal(0,0,0) = 298.0;
    qv(0,0,0) = 0.010;
    qc(0,0,0) = 1.0e-3;
    qi(0,0,0) = 0.0;
    qw(0,0,0) = 0.011;
    shoc::set_fab_val(col.surf_tau_u, 0.04, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_tau_v, 0.03, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_sens_flux, 0.02, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_lat_flux, 2.0e-4, shoc::InitRunOn::Host);

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
    });

    const auto fixture =
        shoc_test::read_fixture_vector("structure/e3sm_diag_obklen_surface_mapping.txt");
    ASSERT_EQ(fixture.size(), 3);

    EXPECT_NEAR(col.ustar.const_array()(0,0,0), fixture[0],
                shoc_test::precision_scaled_tolerance(amrex::Real(1.0e-15), fixture[0], 2));
    EXPECT_NEAR(col.wthv_sec.const_array()(0,0,0), fixture[1],
                shoc_test::precision_scaled_tolerance(amrex::Real(1.0e-15), fixture[1], 4));
    EXPECT_NEAR(col.obklen.const_array()(0,0,0), fixture[2],
                shoc_test::precision_scaled_tolerance(amrex::Real(1.0e-14), fixture[2], 4));
}

TEST(ShocStructure, PblHeightUsesVaporNotTotalWaterInVirtualTheta)
{
    auto col = shoc_test::make_column(5);
    auto thetal = col.thetal.array();
    auto qv = col.qv.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();
    auto qw = col.qw.array();
    auto u = col.u.array();
    auto v = col.v.array();

    shoc::set_fab_val(col.surf_tau_u, 0.04, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_tau_v, 0.03, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_sens_flux, 0.0, shoc::InitRunOn::Host);
    shoc::set_fab_val(col.surf_lat_flux, 0.0, shoc::InitRunOn::Host);

    for (int k = 0; k < col.layout.nlev; ++k) {
        thetal(0,k,0) = 299.0 + 0.3 * k;
        qv(0,k,0) = 0.010;
        qc(0,k,0) = 0.0;
        qi(0,k,0) = 0.0;
        qw(0,k,0) = qv(0,k,0);
        u(0,k,0) = 2.0 + 0.2 * k;
        v(0,k,0) = 1.0 + 0.1 * k;
    }

    qc(0,2,0) = 2.0e-3;
    qw(0,2,0) = qv(0,2,0) + qc(0,2,0);

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
        ShocStructure::diagnose_pblh(col);
    });
    const auto pblh_consistent_qw = col.pblh.const_array()(0,0,0);

    qw(0,2,0) = qv(0,2,0) + qc(0,2,0) + 0.02;

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
        ShocStructure::diagnose_pblh(col);
    });
    const auto pblh_inconsistent_qw = col.pblh.const_array()(0,0,0);

    EXPECT_NEAR(pblh_consistent_qw, pblh_inconsistent_qw, 1.0e-10);
}

// Motivation: A bulk Richardson number that first exceeds the critical value
// above the reference level must locate the crossing between the two levels;
// this prevents the first crossing from being rounded up to the upper height.
TEST(ShocStructure, PblHeightInterpolatesFirstStableRichardsonCrossing)
{
    auto col = make_first_level_ri_crossing_column(amrex::Real(0.0));

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
    });

    const auto zt = col.zt.const_array();
    const auto zi = col.zi.const_array();
    const auto thetal = col.thetal.const_array();
    const amrex::Real ustar = col.ustar.const_array()(0,0,0);
    const amrex::Real z0_agl = shoc::height_agl(zt(0,0,0), zi(0,0,0));
    const amrex::Real z1_agl = shoc::height_agl(zt(0,1,0), zi(0,0,0));
    const amrex::Real theta0 = thetal(0,0,0);
    const amrex::Real theta1 = thetal(0,1,0);
    const amrex::Real ri1 = CONST_GRAV * (theta1 - theta0) * (z1_agl - z0_agl) /
                            (theta0 * (amrex::Real(100.0) * ustar * ustar));
    ASSERT_TRUE(std::isfinite(ri1));
    ASSERT_GT(ri1, amrex::Real(0.3));

    // The first-level reference Richardson number is zero, so interpolate the
    // critical crossing from the represented Ri(1), not from its nominal input.
    const amrex::Real expected = z0_agl + (amrex::Real(0.3) / ri1) *
                                           (z1_agl - z0_agl);
    const amrex::Real tolerance = amrex::max(
        amrex::Real(1.0e-8),
        amrex::Real(1000.0) * std::numeric_limits<amrex::Real>::epsilon() * expected);

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_pblh(col);
    });
    const auto pblh = col.pblh.const_array()(0,0,0);

    EXPECT_GT(pblh, z0_agl);
    EXPECT_LT(pblh, z1_agl);
    EXPECT_NEAR(pblh, expected, tolerance);
}

// Motivation: Positive surface buoyancy runs a second Richardson search for
// the convective correction; this protects that duplicated first-level branch
// from retaining the old upper-level shortcut after the stable search is fixed.
TEST(ShocStructure, PblHeightInterpolatesFirstConvectiveRichardsonCrossing)
{
    auto col = make_first_level_ri_crossing_column(amrex::Real(1.0e-8));

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
        ShocStructure::diagnose_pblh(col);
    });

    const auto pblh = col.pblh.const_array()(0,0,0);
    const auto zt = col.zt.const_array();
    const auto zi = col.zi.const_array();
    const amrex::Real z0_agl = shoc::height_agl(zt(0,0,0), zi(0,0,0));
    const amrex::Real z1_agl = shoc::height_agl(zt(0,1,0), zi(0,0,0));

    EXPECT_GT(pblh, z0_agl);
    EXPECT_LT(pblh, z1_agl);
}

TEST(ShocStructure, PblHeightStaysInsideColumn)
{
    auto col = shoc_test::make_column(6);
    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
        ShocStructure::diagnose_pblh(col);
    });

    const auto pblh = col.pblh.const_array();
    const auto zt = col.zt.const_array();
    const auto zi = col.zi.const_array();

    EXPECT_GE(pblh(0,0,0), shoc::height_agl(zt(0,0,0), zi(0,0,0)));
    EXPECT_LE(pblh(0,0,0), shoc::height_agl(zt(0,col.layout.nlev-1,0), zi(0,0,0)));
}

TEST(ShocStructure, LowestCloudLayerAppliesVentilationFloor)
{
    auto col = shoc_test::make_column(6);
    auto qc = col.qc.array();
    qc(0,0,0) = 5.0e-4;

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
        ShocStructure::diagnose_pblh(col);
    });

    const auto pblh = col.pblh.const_array();
    const auto zi = col.zi.const_array();
    EXPECT_GE(pblh(0,0,0), shoc::height_agl(zi(0,1,0), zi(0,0,0)) + 50.0);
}

TEST(ShocStructure, BruntInvariantToTerrainOffset)
{
    auto base = shoc_test::make_column(6);
    auto shifted = shoc_test::make_column(6);
    shift_column_heights(shifted, amrex::Real(750.0));
    ShocRuntimeOptions opts;

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(base);
        ShocStructure::diagnose_pblh(base);
        ShocStructure::diagnose_length_and_brunt(base, opts, 2000.0, 2000.0);
        ShocStructure::diagnose_surface_layer(shifted);
        ShocStructure::diagnose_pblh(shifted);
        ShocStructure::diagnose_length_and_brunt(shifted, opts, 2000.0, 2000.0);
    });

    const auto base_brunt = base.brunt.const_array();
    const auto shifted_brunt = shifted.brunt.const_array();
    for (int k = 0; k < base.layout.nlev; ++k) {
        EXPECT_NEAR(base_brunt(0,k,0), shifted_brunt(0,k,0), 1.0e-12);
    }
}

TEST(ShocStructure, LengthScaleInvariantToTerrainOffset)
{
    auto base = shoc_test::make_column(6);
    auto shifted = shoc_test::make_column(6);
    shift_column_heights(shifted, amrex::Real(750.0));
    ShocRuntimeOptions opts;

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(base);
        ShocStructure::diagnose_pblh(base);
        ShocStructure::diagnose_length_and_brunt(base, opts, 2000.0, 2000.0);
        ShocStructure::diagnose_surface_layer(shifted);
        ShocStructure::diagnose_pblh(shifted);
        ShocStructure::diagnose_length_and_brunt(shifted, opts, 2000.0, 2000.0);
    });

    const auto base_mix = base.shoc_mix.const_array();
    const auto shifted_mix = shifted.shoc_mix.const_array();
    for (int k = 0; k < base.layout.nlev; ++k) {
        EXPECT_NEAR(base_mix(0,k,0), shifted_mix(0,k,0), 1.0e-12);
    }
}

TEST(ShocStructure, PblHeightInvariantToTerrainOffsetAndReturnsAgl)
{
    auto base = shoc_test::make_column(6);
    auto shifted = shoc_test::make_column(6);
    shift_column_heights(shifted, amrex::Real(750.0));

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(base);
        ShocStructure::diagnose_pblh(base);
        ShocStructure::diagnose_surface_layer(shifted);
        ShocStructure::diagnose_pblh(shifted);
    });

    const auto base_pblh = base.pblh.const_array();
    const auto shifted_pblh = shifted.pblh.const_array();
    const auto shifted_zt = shifted.zt.const_array();
    const auto shifted_zi = shifted.zi.const_array();
    const amrex::Real z_sfc = shifted_zi(0,0,0);

    EXPECT_NEAR(base_pblh(0,0,0), shifted_pblh(0,0,0), 1.0e-12);
    EXPECT_LT(shifted_pblh(0,0,0), amrex::Real(750.0));
    EXPECT_LE(shifted_pblh(0,0,0), shoc::height_agl(shifted_zt(0,shifted.layout.nlev-1,0), z_sfc));
}

TEST(ShocStructure, LengthScaleRespectsBoundsAndBruntIsFinite)
{
    auto col = shoc_test::make_column(5);
    ShocRuntimeOptions opts;

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_surface_layer(col);
        ShocStructure::diagnose_pblh(col);
        ShocStructure::diagnose_length_and_brunt(col, opts, 400.0, 900.0);
    });

    const auto brunt = col.brunt.const_array();
    const auto mix = col.shoc_mix.const_array();

    for (int k = 0; k < col.layout.nlev; ++k) {
        EXPECT_TRUE(std::isfinite(brunt(0,k,0)));
        EXPECT_TRUE(std::isfinite(mix(0,k,0)));
        EXPECT_GE(mix(0,k,0), 20.0);
        EXPECT_LE(mix(0,k,0), std::sqrt(400.0 * 900.0));
    }
}

// Motivation: the horizontal length cap must use the physical cell size sqrt(dx dy / (m_x m_y)),
// so a column with uniform map factor m matches one on a mesh m times finer with no map factors.
TEST(ShocStructure, LengthCapUsesPhysicalCellSizeWithMapFactors)
{
    const amrex::Real m = 2.0;
    const amrex::Real dx_comp = 60.0;
    auto mapped = shoc_test::make_column(6);
    auto fine = shoc_test::make_column(6);
    auto coarse = shoc_test::make_column(6);
    shoc::set_fab_val(mapped.mf_area, m * m, shoc::InitRunOn::Host);
    ShocRuntimeOptions opts;

    shoc_test::run_and_sync([&] {
        for (auto* col : {&mapped, &fine, &coarse}) {
            ShocStructure::diagnose_surface_layer(*col);
            ShocStructure::diagnose_pblh(*col);
        }
        ShocStructure::diagnose_length_and_brunt(mapped, opts, dx_comp, dx_comp);
        ShocStructure::diagnose_length_and_brunt(fine, opts, dx_comp / m, dx_comp / m);
        ShocStructure::diagnose_length_and_brunt(coarse, opts, dx_comp, dx_comp);
    });

    const auto mapped_mix = mapped.shoc_mix.const_array();
    const auto fine_mix = fine.shoc_mix.const_array();
    const auto coarse_mix = coarse.shoc_mix.const_array();
    bool cap_binds = false;
    for (int k = 0; k < mapped.layout.nlev; ++k) {
        EXPECT_NEAR(mapped_mix(0,k,0), fine_mix(0,k,0), 1.0e-12);
        EXPECT_LE(mapped_mix(0,k,0), dx_comp / m + 1.0e-12);
        if (coarse_mix(0,k,0) > mapped_mix(0,k,0) + 1.0e-6) { cap_binds = true; }
    }
    // Otherwise the test would not see the map factors at all
    EXPECT_TRUE(cap_binds);
}

TEST(ShocStructure, StableColumnHasPositiveBruntInBottomUpErfOrdering)
{
    auto col = shoc_test::make_column(5);
    ShocRuntimeOptions opts;
    auto thetal = col.thetal.array();
    auto qw = col.qw.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();

    for (int k = 0; k < col.layout.nlev; ++k) {
        thetal(0,k,0) = 298.0 + 0.01 * col.zt.const_array()(0,k,0);
        qw(0,k,0) = 0.0;
        qc(0,k,0) = 0.0;
        qi(0,k,0) = 0.0;
    }

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_length_and_brunt(col, opts, 400.0, 900.0);
    });

    const auto brunt = col.brunt.const_array();
    for (int k = 0; k < col.layout.nlev; ++k) {
        EXPECT_GT(brunt(0,k,0), 0.0);
    }
}

TEST(ShocStructure, UnstableColumnHasNegativeBruntInBottomUpErfOrdering)
{
    auto col = shoc_test::make_column(5);
    ShocRuntimeOptions opts;
    auto thetal = col.thetal.array();
    auto qw = col.qw.array();
    auto qc = col.qc.array();
    auto qi = col.qi.array();

    for (int k = 0; k < col.layout.nlev; ++k) {
        thetal(0,k,0) = 302.0 - 0.01 * col.zt.const_array()(0,k,0);
        qw(0,k,0) = 0.0;
        qc(0,k,0) = 0.0;
        qi(0,k,0) = 0.0;
    }

    shoc_test::run_and_sync([&] {
        ShocStructure::diagnose_length_and_brunt(col, opts, 400.0, 900.0);
    });

    const auto brunt = col.brunt.const_array();
    for (int k = 0; k < col.layout.nlev; ++k) {
        EXPECT_LT(brunt(0,k,0), 0.0);
    }
}
