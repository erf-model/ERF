/**
 * \file ERF_Constructors.cpp
 */

/**
 * Main class in ERF code, instantiated from main.cpp
*/

#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_SampleData.H"
#include "ERF_StationSampler.H"
#include "ERF_Constants.H"
#include "AMReX_buildInfo.H"
#include "ERF_NoahMPGitHash.H"
#include "ERF_SBMConstraintGroups.H"
#include "ERF_SBMFixtureValidation.H"
#include "ERF_SBMParticleMixing.H"
#include "ERF_SBMRemapping.H"
#include "ERF_SBMStateManager.H"
#include "ERF_SBMTransport.H"
#include "ERF_SBMAMRFluxRegister.H"
#ifdef ERF_SBM_AMR_QUALIFICATION
#include "ERF_SBMAMRQualification.H"
#endif
#ifdef ERF_USE_MOVING_BODIES
#include "ERF_StructureModelRegistry.H"
#endif

#include <algorithm>
#include <string>
#include <vector>

namespace {

erf_sbm::SBMLayout make_sbm_layout (const SolverChoice& choice)
{
    erf_sbm::SpectralGridSpec grid;
    grid.coordinate_kind = erf_sbm::CoordinateKind::Mass;
    grid.coordinate_units = "kg";
    grid.edges.assign(choice.sbm_edges.begin(), choice.sbm_edges.end());
    grid.pivots.assign(choice.sbm_pivots.begin(), choice.sbm_pivots.end());

    erf_sbm::SpectralPopulationSpec population;
    population.population_id = 0;
    population.semantic_id = "liquid_mass";
    population.phase = erf_sbm::PopulationPhase::Liquid;
    population.grid = std::move(grid);
    population.moment_mode = choice.sbm_moment_mode == 1 ?
        erf_sbm::MomentMode::OneMoment : erf_sbm::MomentMode::TwoMoment;

    erf_sbm::SBMLayoutSpec spec;
    spec.populations.push_back(std::move(population));
#ifdef ERF_SBM_AMR_QUALIFICATION
    erf_sbm::qualification::add_layout_properties(spec, choice);
#endif
    spec.liquid_projection = {0, choice.sbm_cloud_rain_split};
    const auto validation = erf_sbm::SBMLayout::validate(spec);
    if (!validation.valid) {
        amrex::Error("Invalid SBM configuration: " + validation.message);
    }
    return erf_sbm::SBMLayout(std::move(spec));
}

erf_sbm::ParticleMixingConfig sbm_particle_mixing (const SolverChoice& choice)
{
    erf_sbm::ParticleMixingConfig mixing;
    std::string reason;
    if (!erf_sbm::make_particle_mixing_config(choice.sbm_particle_mixing,
                                              choice.sbm_particle_mixing_kh,
                                              choice.sbm_particle_mixing_kv,
                                              mixing, reason)) {
        amrex::Abort(reason);
    }
    return mixing;
}

void validate_sbm_fixture_state (const erf_sbm::SBMLayout& layout,
                                 const amrex::Vector<amrex::Real>& values,
                                 const std::string& name)
{
    std::vector<amrex::Real> candidate(static_cast<std::size_t>(layout.ncomp()),
                                       amrex::Real(0.0));
    if (!values.empty()) {
        // ReadParameters checks the length against sbm_nbins and sbm_moment_mode;
        // check it against the layout itself before writing into candidate.
        if (values.size() != static_cast<amrex::Long>(layout.ncomp())) {
            amrex::Error(name + " has " + std::to_string(values.size()) +
                " entries but the SBM layout has " + std::to_string(layout.ncomp()) +
                " components");
        }
        std::copy(values.begin(), values.end(), candidate.begin());
    }
    const auto fixture_canonicality =
        erf_sbm::validate_fixture_initial_state_canonicality(layout, candidate);
    if (!fixture_canonicality.canonical) {
        const char* representation =
            fixture_canonicality.moment_mode == erf_sbm::MomentMode::OneMoment ?
            "one-moment" : "two-moment";
        amrex::Error("SBM fixture initial state is not canonical for selected spectral "
                     "representation: population=" +
            std::to_string(fixture_canonicality.population_id) + " representation=" +
            representation + " bin=" + std::to_string(fixture_canonicality.bin));
    }
    for (const auto& group : erf_sbm::make_constraint_groups(layout)) {
        amrex::Real margin = amrex::Real(0.0);
        std::string failed_constraint;
        if (!group.admissible(candidate, &margin, &failed_constraint)) {
            std::string members;
            for (const int component : group.members) {
                members += (members.empty() ? "" : ",") + std::to_string(component) + "=" +
                           std::to_string(candidate[static_cast<std::size_t>(component)]);
            }
            amrex::Error("SBM fixture initial state is unrealizable: population=" +
                std::to_string(group.population_id) + " bin=" + std::to_string(group.bin) +
                " semantic=" + group.semantic_id + " failed_constraint=" + failed_constraint +
                " margin=" + std::to_string(margin) + " members={" + members + "}");
        }
    }
}

// The qualified multilevel SBM envelope: two levels, refined by 2, two-way
// coupled, on a flat ConstantDz mesh, with one host integrator for both
// levels, in double precision.  Regridding and any fine-level subcycling
// count are allowed.
void validate_sbm_amr_capability (const SolverChoice& choice,
                                  const int max_level,
                                  const amrex::Vector<amrex::IntVect>& ref_ratio)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(max_level <= 1,
        "SBM supports at most two AMR levels (amr.max_level <= 1)");
    if (max_level == 0) return;
#ifdef AMREX_USE_FLOAT
    amrex::Abort("SBM AMR is qualified in double precision only; use amr.max_level = 0 "
                 "in a single-precision build");
#endif
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !ref_ratio.empty() && ref_ratio[0] == amrex::IntVect(2),
        "SBM AMR supports amr.ref_ratio = 2 in every direction only");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.coupling_type == CouplingType::TwoWay,
        "SBM AMR requires erf.coupling_type = TwoWay");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        choice.mesh_type == MeshType::ConstantDz &&
        choice.terrain_type == TerrainType::None,
        "SBM AMR requires a ConstantDz mesh without terrain");
    const auto same_on_every_level = [] (const auto& per_level) {
        return std::all_of(per_level.begin(), per_level.end(),
                           [&] (const auto& value) { return value == per_level.front(); });
    };
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        same_on_every_level(choice.compressibility_type) &&
        same_on_every_level(choice.timestepping_type),
        "SBM AMR requires the same compressibility and erf.timestepping_type on every level");
    // Each anelastic level computes its own base density and does not average
    // it down, so the coarse and fine dry-air carriers agree only if it is constant.
    const bool constant_base_density =
        choice.init_type == InitType::Uniform ||
        choice.init_type == InitType::ConstantDensity ||
        choice.init_type == InitType::ConstantDensityLinearTheta;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        choice.compressibility_type.front() == CompressibilityType::FullyCompressible ||
        constant_base_density,
        "SBM AMR with anelastic levels requires a constant base density "
        "(erf.init_type = Uniform, ConstantDensity, or ConstantDensityLinearTheta)");
}

void validate_sbm_m3_advection (const SolverChoice& choice,
                                const int max_level,
                                const amrex::Vector<amrex::IntVect>& ref_ratio,
                                const bool input_bndry_planes)
{
    if (choice.moisture_type != MoistureType::SBM) return;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(AMREX_SPACEDIM == 3,
        "SBM M3 mapped advection requires three dimensions");
    validate_sbm_amr_capability(choice, max_level, ref_ratio);
#ifdef ERF_SBM_AMR_QUALIFICATION
    erf_sbm::qualification::validate_configuration(choice, max_level);
#endif
    const bool anelastic = !choice.compressibility_type.empty() && choice.compressibility_type[0] != CompressibilityType::FullyCompressible;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        std::none_of(choice.compressibility_type.begin(), choice.compressibility_type.end(),
                     [] (CompressibilityType type) {
                         return type == CompressibilityType::PseudoIncompressible;
                     }),
        "SBM M3 does not yet support erf.compressibility_type = PseudoIncompressible "
        "(the density evolves there; SBM has been validated with a fixed density only)");
    // Grid stretching may set StaticFittedMesh as a label while retaining
    // StretchedDz; only VariableDz selects the fitted-terrain projection.
    const bool fitted_terrain_mesh =
        choice.terrain_type == TerrainType::StaticFittedMesh &&
        choice.mesh_type == MeshType::VariableDz;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !(anelastic && fitted_terrain_mesh),
        "SBM M3 does not currently support anelastic StaticFittedMesh: the "
        "fitted-terrain anelastic projection with spectral transport has not "
        "been qualified");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.terrain_type == TerrainType::None ||
                                     choice.terrain_type == TerrainType::StaticFittedMesh,
        "SBM M3 requires static non-EB geometry; moving terrain and embedded boundaries are unsupported");
    const bool supported_mesh = choice.mesh_type == MeshType::ConstantDz ||
        choice.mesh_type == MeshType::StretchedDz ||
        (choice.mesh_type == MeshType::VariableDz &&
         choice.terrain_type == TerrainType::StaticFittedMesh);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(supported_mesh,
        "SBM M3 supports ConstantDz, StretchedDz, or static fitted-mesh geometry");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.buildings_type == BuildingsType::None,
        "SBM M3 requires buildings_type=None");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        choice.timestepping_type.size() == max_level + 1 &&
        std::none_of(choice.timestepping_type.begin(), choice.timestepping_type.end(),
                     [] (TimesteppingType type) {
                         return type == TimesteppingType::RK3_ImplicitSubstep;
                     }),
        "SBM M3 does not support acoustic substepping (erf.timestepping_type = RK3_ImplicitSubstep)");
    for (int lev = 0; lev < static_cast<int>(choice.timestepping_type.size()); ++lev) {
        // A pseudo-incompressible level's mass flux is not divergence free at fixed density.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            choice.compressibility_type[lev] == CompressibilityType::FullyCompressible ||
            choice.compressibility_type[lev] == CompressibilityType::Anelastic,
            "SBM supports FullyCompressible and Anelastic levels only (erf.compressibility_type)");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            choice.compressibility_type[lev] == CompressibilityType::FullyCompressible ||
            choice.timestepping_type[lev] == TimesteppingType::RK2 ||
            choice.timestepping_type[lev] == TimesteppingType::MidPoint,
            "SBM M3 supports the anelastic RK2 (Heun) and MidPoint integrators only");
    }
    {
        const auto mixing = sbm_particle_mixing(choice);
        std::string reason;
        if (!erf_sbm::validate_particle_mixing_host(mixing, choice.turbChoice,
                                                    choice.diffChoice.molec_diff_type,
                                                    choice.mesh_type,
                                                    choice.sbm_particle_mixing_terrain_qualification,
                                                    reason)) {
            amrex::Abort(reason);
        }
    }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.use_num_diff,
        "SBM M3 does not support numerical diffusion");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.spongeChoice.sponge_type == SpongeType::None,
        "SBM M3 does not support sponge source terms");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.any_perturbation(),
        "SBM M3 does not support velocity perturbations");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.custom_w_subsidence,
        "SBM M3 does not support custom subsidence forcing");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.large_scale_forcing &&
                                     !choice.nudging_from_input_sounding &&
                                     !choice.custom_moisture_forcing &&
                                     !choice.use_real_bcs,
        "SBM M3 does not support large-scale, nudging, custom moisture forcing, or real physical boundary conditions");
    // Plane files would set an inflow face's density and compact qc, which SBM
    // derives from <face>.density and <face>.sbm_inflow_z.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!input_bndry_planes,
        "SBM does not support erf.input_bndry_planes: an SBM inflow face takes its "
        "density from <face>.density and its spectrum from <face>.sbm_inflow_z");

    std::string problem_name = "Undefined";
    amrex::ParmParse pp_erf("erf");
    pp_erf.queryAdd("prob_name", problem_name);
    const std::string problem_name_ci = amrex::toLower(problem_name);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        problem_name_ci == "undefined" || problem_name_ci == "sbm m3 periodic advection" ||
        problem_name_ci == "scalar advection/diffusion",
        "SBM M3 supports only the qualified Undefined, SBM M3 periodic advection, "
        "or Scalar Advection/Diffusion problem setups");
}

void validate_auxiliary_inert_tracer_fixture (const SolverChoice& choice,
                                              const int max_level,
                                              const amrex::Geometry& geom0)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.moisture_type == MoistureType::None,
        "M2 auxiliary inert tracer fixture requires moisture_model=None");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(AMREX_SPACEDIM == 3,
        "M2 auxiliary inert tracer fixture requires three dimensions");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(max_level == 0,
        "M2 auxiliary inert tracer fixture supports one AMR level only");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.mesh_type == MeshType::ConstantDz &&
                                     choice.terrain_type == TerrainType::None &&
                                     choice.buildings_type == BuildingsType::None,
        "M2 auxiliary inert tracer fixture requires static Cartesian ConstantDz geometry");
    // The tracer has no boundary conditions of its own: FillBoundary fills only periodic and
    // inter-box ghosts of its intensive field, so a face on a non-periodic domain boundary
    // would read stale ghost values (erf-model/ERF#4559)
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(geom0.isAllPeriodic(),
        "M2 auxiliary inert tracer fixture requires a fully periodic domain (geometry.is_periodic = 1 1 1)");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.use_gravity,
        "M2 auxiliary inert tracer fixture requires gravity disabled");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.timestepping_type.size() == 1 &&
                                     choice.timestepping_type[0] != TimesteppingType::RK3_ImplicitSubstep,
        "M2 auxiliary inert tracer fixture does not support acoustic substepping");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(choice.diffChoice.molec_diff_type == MolecDiffType::None,
        "M2 auxiliary inert tracer fixture does not support scalar diffusion");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.use_num_diff,
        "M2 auxiliary inert tracer fixture does not support numerical diffusion");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.turbChoice[0].use_kturb &&
                                     choice.turbChoice[0].les_type == LESType::None &&
                                     choice.turbChoice[0].rans_type == RANSType::None &&
                                     choice.turbChoice[0].pbl_type == PBLType::None,
        "M2 auxiliary inert tracer fixture does not support LES, PBL, or turbulent diffusion");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!choice.advChoice.use_efficient_advection,
        "M2 auxiliary inert tracer fixture requires native scalar advection");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        choice.advChoice.dryscal_horiz_adv_type == AdvType::Centered_2nd &&
        choice.advChoice.dryscal_vert_adv_type == AdvType::Centered_2nd,
        "M2 auxiliary inert tracer fixture requires Centered_2nd dry scalar advection");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        (choice.compressibility_type[0] == CompressibilityType::FullyCompressible) || choice.timestepping_type[0] == TimesteppingType::RK2,
        "M2 auxiliary inert tracer fixture does not support Anelastic MidPoint");

    std::string problem_name = "Undefined";
    amrex::ParmParse pp_erf("erf");
    pp_erf.queryAdd("prob_name", problem_name);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        amrex::toLower(problem_name) == "scalar advection/diffusion",
        "M2 auxiliary inert tracer fixture requires erf.prob_name=Scalar Advection/Diffusion");
}

} // namespace

using namespace amrex;

// Constructor - reads in parameters from inputs file
//             - sizes multilevel arrays and data structures
//             - initializes BCRec boundary condition object
ERF::ERF ()
{
    ERF_shared();
}

#ifdef ERF_USE_MULTIBLOCK
// Constructor used when ERF is created by a multiblock driver
ERF::ERF (const RealBox& rb, int max_level_in,
          const Vector<int>& n_cell_in, int coord,
          const Vector<IntVect>& ref_ratio,
          const Array<int,AMREX_SPACEDIM>& is_per,
          std::string prefix)
    : AmrCore(rb, max_level_in, n_cell_in, coord, ref_ratio, is_per)
{
    SetParmParsePrefix(prefix);

    // Multiblock: public domain sizes (need to know which vars are nodal)
    Box nbx;
    domain_p.push_back(geom[0].Domain());
    nbx = convert(domain_p[0],IntVect(1,0,0));
    domain_p.push_back(nbx);
    nbx = convert(domain_p[0],IntVect(0,1,0));
    domain_p.push_back(nbx);
    nbx = convert(domain_p[0],IntVect(0,0,1));
    domain_p.push_back(nbx);

    ERF_shared();
}
#endif

void
ERF::ERF_shared ()
{
    // Seeding lives here so every constructor gets it
    int fix_random_seed = 0;
    long random_seed = -1;
    {
        ParmParse pp("erf");
        pp.queryAdd("fix_random_seed", fix_random_seed);
        pp.queryAdd("random_seed", random_seed);
    }
    // Note that the value of 1024UL is not significant -- the point here is just to set the
    // same seed for all MPI processes for the purpose of regression testing
    if (fix_random_seed) {
        Print() << "Fixing the random seed" << std::endl;
        InitRandom(1024UL, ParallelDescriptor::NProcs(), 1024UL);
    } else if (random_seed >= 0) {
        // User-supplied seed: vary the random sampling per run (e.g. across ensemble
        // realizations), still offset by rank so the ranks draw independent streams.
        Print() << "Using user random seed " << random_seed << std::endl;
        auto s = static_cast<unsigned long>(random_seed);
        InitRandom(s + static_cast<unsigned long>(ParallelDescriptor::MyProc()) + 1UL,
                   ParallelDescriptor::NProcs(), s * 1234567UL + 12345UL);
    }

    if (ParallelDescriptor::IOProcessor()) {
        const char* erf_hash = buildInfoGetGitHash(1);
        const char* amrex_hash = buildInfoGetGitHash(2);
        const char* noahmp_hash = NoahMPGitHash();
        const char* buildgithash = buildInfoGetBuildGitHash();
        const char* buildgitname = buildInfoGetBuildGitName();

        if (strlen(erf_hash) > 0) {
          Print() << "\n"
                         << "ERF git hash: " << erf_hash << "\n";
        }
        if (strlen(amrex_hash) > 0) {
          Print() << "AMReX git hash: " << amrex_hash << "\n";
        }
        if (strlen(noahmp_hash) > 0) {
          Print() << "Noah-MP git hash: " << noahmp_hash << "\n";
        }
        if (strlen(buildgithash) > 0) {
          Print() << buildgitname << " git hash: " << buildgithash << "\n";
        }

        Print() << "\n";
    }

    int nlevs_max = max_level + 1;

#ifdef ERF_USE_WINDFARM
    Nturb.resize(nlevs_max);
    vars_windfarm.resize(nlevs_max);
    SMark.resize(nlevs_max);
#endif

    qheating_rates.resize(nlevs_max);
    rad_fluxes.resize(nlevs_max);
    two_stream_rad.resize(nlevs_max);
    force_restore_land.resize(nlevs_max, solverChoice.radChoice);
    two_stream_rad.attach_land(&force_restore_land);
    // The soil categories of a level, for the heat capacity from the soil
    // (erf.radiation.seb_heat_capacity_from_soil_water with seb_soil_type_from_file).
    force_restore_land.set_type_maps_source([this] (int l) { return seb_type_maps(l); });
    rrtmgp_land.resize(nlevs_max, force_restore_land, solverChoice.radChoice);

    // NOTE: size lsm before readparams (chooses the model at all levels)
    lsm.ReSize(nlevs_max);
    lsm_data.resize(nlevs_max);
    lsm_flux.resize(nlevs_max);

    urban_data.resize(nlevs_max);
    urban_flux.resize(nlevs_max);

    nudge_data.resize(nlevs_max);
    lsf_data.resize(nlevs_max);

    rhotheta_src.resize(nlevs_max);
    rhoqt_src.resize(nlevs_max);
    h_w_subsid.resize(nlevs_max);
    d_w_subsid.resize(nlevs_max);

    // NOTE: size canopy model before readparams (if file exists, we construct)
    m_forest_drag.resize(nlevs_max);
    for (int lev = 0; lev <= max_level; ++lev) { m_forest_drag[lev] = nullptr;}

    // Surface layer object for each possible face
    m_SurfaceLayer.resize(AMREX_SPACEDIM*2);

    ReadParameters();
    validate_sbm_m3_advection(solverChoice, max_level, refRatio(), input_bndry_planes != 0);
    bool auxiliary_inert_tracer_test = false;
    ParmParse pp_auxiliary("erf");
    pp_auxiliary.queryAdd("auxiliary_inert_tracer_test", auxiliary_inert_tracer_test);
    if (auxiliary_inert_tracer_test) {
        validate_auxiliary_inert_tracer_fixture(solverChoice, max_level, geom[0]);
        auxiliary_inert_tracer = std::make_unique<erf_auxiliary::AuxiliaryInertTracer>(max_level + 1);
    }
    if (solverChoice.moisture_type == MoistureType::SBM) {
        auto layout = make_sbm_layout(solverChoice);
        validate_sbm_fixture_state(layout, solverChoice.sbm_fixture_initial_state,
                                   "sbm_fixture_initial_state");
        if (!solverChoice.sbm_fixture_initial_state_xhi.empty()) {
            validate_sbm_fixture_state(layout, solverChoice.sbm_fixture_initial_state_xhi,
                                       "sbm_fixture_initial_state_xhi");
        }
        sbm_state_manager = std::make_unique<erf_sbm::SBMStateManager>(
            std::move(layout), max_level + 1);
        sbm_transport = std::make_unique<erf_sbm::SBMTransport>(
            sbm_state_manager->layout(), max_level + 1,
            erf_sbm::SBMTransport::default_max_groups_per_chunk, false);
        {
            const auto mixing = sbm_particle_mixing(solverChoice);
            erf_auxiliary::DiffusionMesh mixing_mesh = erf_auxiliary::DiffusionMesh::ConstantDz;
            std::string reason;
            const bool terrain_qualification =
                solverChoice.sbm_particle_mixing_terrain_qualification;
            if (mixing.policy != erf_sbm::ParticleMixingPolicy::None &&
                !erf_sbm::particle_mixing_mesh(solverChoice.mesh_type, mixing_mesh, reason,
                                               terrain_qualification)) {
                amrex::Abort(reason);
            }
            sbm_transport->set_particle_mixing(mixing, mixing_mesh,
                                               {terrain_qualification, true});
            if (mixing.policy != erf_sbm::ParticleMixingPolicy::None &&
                mixing_mesh == erf_auxiliary::DiffusionMesh::VariableDz) {
                amrex::Print() << "WARNING: SBM particle mixing on a terrain-fitted mesh is "
                                  "enabled for qualification only "
                                  "(erf.sbm_particle_mixing_terrain_qualification)\n";
            }
            if (mixing.policy != erf_sbm::ParticleMixingPolicy::None) {
                amrex::Print() << "SBM particle mixing: " << mixing.identity() << "\n";
            }
        }
        sbm_transport->enable_zero_flow_diagnostics(
            solverChoice.sbm_amr_qualification_expect_zero_flow);
    }
    // Create one invocation identity after inputs are available and before
    // InitData can read restart metadata or write an output on restart.
    execution_provenance = erf_provenance::initialize_execution_provenance();
    initializeMicrophysics(nlevs_max);
    initializeFire(nlevs_max);
    initializeFlood(nlevs_max);

#ifdef ERF_USE_WINDFARM
    // A wind-farm build also runs cases without a wind farm (erf.windfarm_type = None)
    if (solverChoice.windfarm_type != WindFarmType::None) {
        initializeWindFarm(nlevs_max);
    }
#endif

#ifdef ERF_USE_MOVING_BODIES
    // The structure model erf.structures.model selects; it reads its own inputs here
    m_structure_model = make_structure_model_from_inputs(max_level);
    if (m_structure_model) {
        amrex::Print() << "Structure model: " << m_structure_model->name() << "\n";
    }
#else
    // A build without the structure coupling refuses the key instead of ignoring it
    {
        amrex::ParmParse pp_structures("erf.structures");
        if (pp_structures.contains("model")) {
            amrex::Abort("erf.structures.model needs ERF built with the structure coupling"
                         " (ERF_ENABLE_MOVING_BODIES=ON in CMake, USE_MOVING_BODIES=TRUE in GNU make)");
        }
    }
#endif

    // erf.advance_atmosphere = false, now that the fire, flood and structure couplings exist
    CheckAdvanceAtmosphere();

    native_shoc_driver.resize(nlevs_max);
    for (int lev = 0; lev <= max_level; ++lev) {
        if (solverChoice.turbChoice[lev].uses_native_shoc()) {
            native_shoc_driver[lev] = std::make_unique<ShocDriver>(lev, solverChoice);
        }
    }

    mynnedmf_state.resize(nlevs_max);
    for (int lev = 0; lev <= max_level; ++lev) {
        if (solverChoice.turbChoice[lev].pbl_type == PBLType::MYNNEDMF) {
            mynnedmf_state[lev] = std::make_unique<mynnedmf::MYNNEDMFState>(lev, SolverChoice::saturation_method);
            // Top-down mixing is driven by the radiative cooling; without radiation it would do nothing
            if (mynnedmf_state[lev]->options().topdown > 0 && solverChoice.rad_type == RadiationType::None) {
                Abort("erf.mynnedmf.topdown = 1 needs a radiation model (erf.radiation_model)");
            }
        }
    }

    rad.resize(nlevs_max);
    for (int lev = 0; lev <= max_level; ++lev) {
        if (solverChoice.rad_type == RadiationType::RRTMGP) {
#ifdef ERF_USE_NETCDF
            rad[lev] = std::make_unique<Radiation>(lev, solverChoice);
            // pass radiation datalog frequency to model - RRTMGP needs to know when to save data for profiles
            rad[lev]->setDataLogFrequency(rad_datalog_int);
#endif
        } else if (solverChoice.rad_type == RadiationType::Simple) {
            rad[lev] = std::make_unique<RadiationSimple>(lev, solverChoice);
            rad[lev]->setDataLogFrequency(rad_datalog_int);
        } else if (solverChoice.rad_type == RadiationType::TwoStream) {
            // Runs through TwoStreamRadiation (two_stream_rad), not IRadiation.
        } else if (solverChoice.rad_type != RadiationType::None) {
            Abort("Don't know this radiation model!");
        }
    }
    // NOTE: these must come after initializeMicrophysics() -- the conserved-state
    //       layout they select against is owned by the microphysics interface.
    const std::string& pv3d_1 = "plot_vars_1"  ; setPlotVariables(pv3d_1,plot3d_var_names_1);
    const std::string& pv3d_2 = "plot_vars_2"  ; setPlotVariables(pv3d_2,plot3d_var_names_2);
    setSubVolVariables("subvol_sampling_vars",subvol3d_var_names);

    // This is only used when we have mesh_type == MeshType::StretchedDz
    stretched_dz_h.resize(nlevs_max);
    stretched_dz_d.resize(nlevs_max);

    // Initialize staggered vertical levels for grid stretching or terrain, and
    // to simplify Rayleigh damping layer calculations.
    zlevels_stag.resize(max_level+1);
    init_zlevels(zlevels_stag,
                 stretched_dz_h,
                 stretched_dz_d,
                 geom,
                 refRatio(),
                 solverChoice.grid_stretching_ratio,
                 solverChoice.dz0);

    if (SolverChoice::mesh_type == MeshType::StretchedDz ||
        SolverChoice::mesh_type == MeshType::VariableDz) {
        // The vertical levels, not geometry.prob_lo[2] and prob_hi[2], are the physical extent
        //    of the domain on these meshes; prob_lo[2] and prob_hi[2] only bound the
        //    computational coordinate.  A mismatch is allowed (the top of a stretched grid is
        //    not obvious from erf.initial_dz and erf.grid_stretching_ratio), so only warn.
        int nz = geom[0].Domain().length(2) + 1; // staggered
        if (std::fabs(zlevels_stag[0][nz-1]-geom[0].ProbHi(2)) > Real(1.0e-4)) {
            Print() << "WARNING: geometry.prob_hi[2] = " << geom[0].ProbHi(2)
                << " does not match the highest z level, " << zlevels_stag[0][nz-1]
                << "; the domain top is z = " << zlevels_stag[0][nz-1] << std::endl;
        }
        if (std::fabs(zlevels_stag[0][0]-geom[0].ProbLo(2)) > Real(1.0e-4)) {
            Print() << "WARNING: geometry.prob_lo[2] = " << geom[0].ProbLo(2)
                << " does not match the lowest z level, " << zlevels_stag[0][0]
                << "; the domain bottom is z = " << zlevels_stag[0][0] << std::endl;
        }
    }

    // Get lo/hi indices for massflux calc
    if ((solverChoice.const_massflux_u != 0) || (solverChoice.const_massflux_v != 0)) {
        if (solverChoice.mesh_type == MeshType::ConstantDz) {
            const bool zlo_unset = (solverChoice.const_massflux_layer_lo == amrex::Real(-bogus_large_value));
            const bool zhi_unset = (solverChoice.const_massflux_layer_hi == amrex::Real( bogus_large_value));
            const Real massflux_zlo = solverChoice.const_massflux_layer_lo - geom[0].ProbLo(2);
            const Real massflux_zhi = solverChoice.const_massflux_layer_hi - geom[0].ProbLo(2);
            const Real dz = geom[0].CellSize(2);
            if (zlo_unset) {
                solverChoice.massflux_klo = geom[0].Domain().smallEnd(2);
            } else {
                solverChoice.massflux_klo = static_cast<int>(std::ceil(massflux_zlo / dz - myhalf));
            }
            if (zhi_unset) {
                solverChoice.massflux_khi = geom[0].Domain().bigEnd(2);
            } else {
                solverChoice.massflux_khi = static_cast<int>(std::floor(massflux_zhi / dz - myhalf));
            }
        } else if (solverChoice.mesh_type == MeshType::StretchedDz) {
            const Real massflux_zlo = solverChoice.const_massflux_layer_lo;
            const Real massflux_zhi = solverChoice.const_massflux_layer_hi;
            solverChoice.massflux_klo = geom[0].Domain().smallEnd(2);
            solverChoice.massflux_khi = geom[0].Domain().bigEnd(2) + 1;
            for (int k=0; k <= geom[0].Domain().bigEnd(2)+1; ++k) {
                if (zlevels_stag[0][k] <= massflux_zlo) solverChoice.massflux_klo = k;
                if (zlevels_stag[0][k] <= massflux_zhi) solverChoice.massflux_khi = k;
            }
        } else { // solverChoice.mesh_type == MeshType::VariableDz
            Error("Const massflux with variable dz not supported -- planar averages are on k rather than constant-z planes");
        }

        Print() << "Constant mass flux based on k in ["
            << solverChoice.massflux_klo << ", " << solverChoice.massflux_khi << "]" << std::endl;
    }

#ifdef ERF_REMORA_FORCE_PROBINIT_LINK
    extern void erf_probinit_link_anchor_func () noexcept;
    erf_probinit_link_anchor_func();
#endif
    {
        // The problem sees the physical extent of the domain: on a mesh other than ConstantDz
        //    that is the vertical levels, not geometry.prob_lo[2] and prob_hi[2]
        RealArray problo{AMREX_D_DECL(geom[0].ProbLo(0), geom[0].ProbLo(1), geom[0].ProbLo(2))};
        RealArray probhi{AMREX_D_DECL(geom[0].ProbHi(0), geom[0].ProbHi(1), geom[0].ProbHi(2))};
        if (SolverChoice::mesh_type != MeshType::ConstantDz) {
            problo[2] = zlevels_stag[0].front();
            probhi[2] = zlevels_stag[0].back();
        }
        prob = amrex_probinit(problo.data(), probhi.data());
    }
    prob->set_zlevels_stag(zlevels_stag);

    ParmParse pp_erf("erf");
    std::string prob_name;
    pp_erf.queryAdd("prob_name", prob_name);
    const std::string prob_name_ci = amrex::toLower(prob_name);
    if (prob_name_ci == "cloud chamber" || prob_name_ci == "cloudchamber") {
        cloud_chamber_config = erf_cloud_chamber::parse_config(
            geom[0], solverChoice.moisture_type, solverChoice.diffChoice);
    }
    {
        int budget_interval = 0;
        pp_erf.queryAdd("cloud_chamber_budget_interval", budget_interval);
        if (budget_interval > 0) {
            if (!cloud_chamber_config.active ||
                !cloud_chamber_config.physical_initialization ||
                (solverChoice.moisture_type != MoistureType::None &&
                 solverChoice.moisture_type != MoistureType::SatAdj)) {
                Error("Cloud Chamber: cloud_chamber_budget_interval supports only physical_temperature_rh with dry mode or SatAdj; bulk and other active moisture models are unsupported");
            }
            cloud_chamber_budget = std::make_unique<CloudChamberBudget>(budget_interval);
        }
    }

    // Geometry on all levels has been defined already.

    // No valid BoxArray and DistributionMapping have been defined.
    // But the arrays for them have been resized.

    t_new.resize(nlevs_max, zero);
    t_old.resize(nlevs_max, -bogus_large_value);
    dt.resize(nlevs_max, std::min(static_cast<double>(bogus_large_value),dt_max_initial));
    dt_mri_ratio.resize(nlevs_max, 1);

    vars_new.resize(nlevs_max);
    vars_old.resize(nlevs_max);
    gradp.resize(nlevs_max);

    // We resize this regardless in order to pass it without error
    pp_inc.resize(nlevs_max);
    pi_upw_dir.resize(nlevs_max);
    pi_upw_dir_stage.resize(nlevs_max);
    pi_adv_rt.resize(nlevs_max);
    pi_src.resize(nlevs_max);

    // Used in the fast substepping only
    lagged_delta_rt.resize(nlevs_max);
    mp_heating.resize(nlevs_max);
    mp_preview.resize(nlevs_max);
    avg_xmom.resize(nlevs_max);
    avg_ymom.resize(nlevs_max);
    avg_zmom.resize(nlevs_max);

    rU_new.resize(nlevs_max);
    rV_new.resize(nlevs_max);
    rW_new.resize(nlevs_max);

    rU_old.resize(nlevs_max);
    rV_old.resize(nlevs_max);
    rW_old.resize(nlevs_max);

    // xmom_crse_rhs.resize(nlevs_max);
    // ymom_crse_rhs.resize(nlevs_max);
    zmom_crse_rhs.resize(nlevs_max);

    for (int lev = 0; lev < nlevs_max; ++lev) {
        vars_new[lev].resize(Vars::NumTypes);
        vars_old[lev].resize(Vars::NumTypes);
        gradp[lev].resize(AMREX_SPACEDIM);
    }

    // Time integrator
    mri_integrator_mem.resize(nlevs_max);

    // Physical boundary conditions
    physbcs_cons.resize(nlevs_max);
    physbcs_u.resize(nlevs_max);
    physbcs_v.resize(nlevs_max);
    physbcs_w.resize(nlevs_max);
    physbcs_base.resize(nlevs_max);
    physbcs_base_new.resize(nlevs_max);

    // Planes to hold Dirichlet values at boundaries
    xvel_bc_data.resize(nlevs_max);
    yvel_bc_data.resize(nlevs_max);
    zvel_bc_data.resize(nlevs_max);
    th_bc_data.resize(nlevs_max);

    advflux_reg.resize(nlevs_max);
    sbm_amr_flux_regs.resize(nlevs_max);

    // Stresses
    Tau.resize(nlevs_max);
    Tau_corr.resize(nlevs_max);
    SFS_hfx1_lev.resize(nlevs_max);  SFS_hfx2_lev.resize(nlevs_max);  SFS_hfx3_lev.resize(nlevs_max);
    SFS_diss_lev.resize(nlevs_max);
    SFS_q1fx1_lev.resize(nlevs_max); SFS_q1fx2_lev.resize(nlevs_max); SFS_q1fx3_lev.resize(nlevs_max);
    SFS_q2fx3_lev.resize(nlevs_max);
    eddyDiffs_lev.resize(nlevs_max);
    SmnSmn_lev.resize(nlevs_max);
    Tau_EB.resize(nlevs_max);
    hfx3_EB.resize(nlevs_max);

    // Sea surface temps
    sst_lev.resize(nlevs_max);
    tsk_lev.resize(nlevs_max);
    lmask_lev.resize(nlevs_max);
    underlying_lmask_lev.resize(nlevs_max);

    // Land and soil grid type and urban fractions
    land_type_lev.resize(nlevs_max);
    soil_type_lev.resize(nlevs_max);
    urb_frac_lev.resize(nlevs_max);

    // Metric terms
    z_phys_nd.resize(nlevs_max);
    z_phys_cc.resize(nlevs_max);
    z_sfc_nd.resize(nlevs_max);
    detJ_cc.resize(nlevs_max);
    ax.resize(nlevs_max);
    ay.resize(nlevs_max);
    az.resize(nlevs_max);

    z_phys_nd_new.resize(nlevs_max);
    detJ_cc_new.resize(nlevs_max);

    z_phys_nd_src.resize(nlevs_max);
    z_phys_cc_src.resize(nlevs_max);
    detJ_cc_src.resize(nlevs_max);
    ax_src.resize(nlevs_max);
    ay_src.resize(nlevs_max);
    az_src.resize(nlevs_max);

    z_t_rk.resize(nlevs_max);

    terrain_blanking.resize(nlevs_max);
    terrain_blanking_xface.resize(nlevs_max);
    terrain_blanking_yface.resize(nlevs_max);
    terrain_blanking_zface.resize(nlevs_max);
    ib_wall_face13.resize(nlevs_max);
    ib_wall_face23.resize(nlevs_max);
    ib_wall_face33.resize(nlevs_max);
    ib_wall_hfx.resize(nlevs_max);
    ib_wall_qfx.resize(nlevs_max);
    ib_wall_ktarget.resize(nlevs_max);
    ib_wall_height.resize(nlevs_max);

    // Wall distance
    walldist.resize(nlevs_max);

    // BoxArrays to make MultiFabs needed to convert WRFBdy data
    ba1d.resize(nlevs_max);
    ba2d.resize(nlevs_max);
    column_kextent.resize(nlevs_max);
    cf_implicit_mask.resize(nlevs_max);

    // MultiFabs needed to convert WRFBdy data
    mf_PSFC.resize(nlevs_max);

    // Map factors
    mapfac.resize(nlevs_max);

    // Fine mask
    fine_mask.resize(nlevs_max);

    // Thin immersed body
    xflux_imask.resize(nlevs_max);
    yflux_imask.resize(nlevs_max);
    zflux_imask.resize(nlevs_max);
    //overset_imask.resize(nlevs_max);
    thin_xforce.resize(nlevs_max);
    thin_yforce.resize(nlevs_max);
    thin_zforce.resize(nlevs_max);

    // Base state
    base_state.resize(nlevs_max);
    base_state_new.resize(nlevs_max);

    // Wave coupling data, allocated only when a driver supplies it
    Hwave.resize(nlevs_max);
    Lwave.resize(nlevs_max);

    // Theta prim for MOST
    Theta_prim.resize(nlevs_max);

    // Qv prim for MOST
    Qv_prim.resize(nlevs_max);

    // Qr prim for MOST
    Qr_prim.resize(nlevs_max);

    // Time averaged velocity field
    vel_t_avg.resize(nlevs_max);
    t_avg_cnt.resize(nlevs_max);

    // Interval mean variables
    interval_means.resize(nlevs_max);
    t_mean_cnt.resize(nlevs_max);
    mean_vars_time_reset_done = 0;

    // Size lat long arrays and default to null pointers
    lat_m.resize(nlevs_max);
    lon_m.resize(nlevs_max);
    wrf_surface_fields.resize(nlevs_max);
    for (int lev = 0; lev < max_level; ++lev) {
        lat_m[lev] = nullptr;
        lon_m[lev] = nullptr;
    }

    // Variable coriolis
    sinPhi_m.resize(nlevs_max);
    cosPhi_m.resize(nlevs_max);
    for (int lev = 0; lev < max_level; ++lev) {
        sinPhi_m[lev] = nullptr;
        cosPhi_m[lev] = nullptr;
    }

    // Rayleigh damping
    h_rayleigh_ptrs.resize(nlevs_max);
    d_rayleigh_ptrs.resize(nlevs_max);
    h_sinesq_ptrs.resize(nlevs_max);
    d_sinesq_ptrs.resize(nlevs_max);
    h_sinesq_stag_ptrs.resize(nlevs_max);
    d_sinesq_stag_ptrs.resize(nlevs_max);

    // Planar averages for immersed forcing
    r_plane_avg.resize(nlevs_max);
    t_plane_avg.resize(nlevs_max);

    // Initialize tagging criteria for mesh refinement
    refinement_criteria_setup();

    for (int lev = 0; lev < max_level; ++lev)
    {
       Print() << "Refinement ratio at level " << lev+1 << " set to be " <<
          ref_ratio[lev][0]  << " " << ref_ratio[lev][1]  <<  " " << ref_ratio[lev][2] << std::endl;
    }

    // We will create each of these in MakeNewLevelFromScratch
    eb.resize(max_level+1);
    eb_index_space.resize(max_level+1, nullptr);
    mapped_building_roof.resize(max_level+1);
    immersed_building_heights.resize(max_level+1);
    for (int lev = 0; lev < max_level + 1; lev++){
        eb[lev] = std::make_unique<eb_>();
    }

    // Construct EB geometry based on terrain and buildings configuration
    initializeEB();

    forecast_state_1.resize(nlevs_max);
    forecast_state_2.resize(nlevs_max);
    forecast_state_interp.resize(nlevs_max);

    surface_state_1.resize(nlevs_max);
    surface_state_2.resize(nlevs_max);
    surface_state_interp.resize(nlevs_max);

    mfvec_surface_fluxes.resize(nlevs_max);
}

ERF::~ERF () = default;
