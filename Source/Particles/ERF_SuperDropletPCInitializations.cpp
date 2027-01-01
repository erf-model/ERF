#include <random>
#include <limits>
#include <cmath>
#include "ERF_NumericalConstants.H"
#include "ERF_SuperDropletPC.H"

#ifdef ERF_USE_PARTICLES

using namespace amrex;
using namespace SDPCDefn;

/*! Add super-droplet method-specific attributes to particles */
void SuperDropletPC::add_superdroplet_attributes ()
{
    BL_PROFILE("SuperDropletPC::add_superdroplets_attributes()");
    const bool communicate_this_comp = true;
    for (int i = 0; i < SuperDropletsIntIdxSoA_RT::ncomps; i++) {
        AddIntComp(communicate_this_comp);
    }
    Print() << "SuperDropletPC(" << m_name << "): added " << SuperDropletsIntIdxSoA_RT::ncomps << " int-type attribute(s).\n";
    int count(0);
    for (int i = 0; i < SuperDropletsRealIdxSoA_RT::ncomps; i++) {
        AddRealComp(communicate_this_comp);
        count++;
    }
    for (int i = 0; i < m_num_aerosols; i++) {
        AddRealComp(communicate_this_comp);
        count++;
    }
    for (int i = 0; i < m_num_species; i++) {
        AddRealComp(communicate_this_comp);
        count++;
    }
    /* Always add ice comps so SoA layout matches varNames() and coalescence ptrs are valid when cold processes are off */
    for (int i = 0; i < SDIceRealIdxSoA_RT::ncomps; i++) {
        AddRealComp(communicate_this_comp);
        count++;
    }
    Print() << "SuperDropletPC(" << m_name << "): added " << count << " real-type attribute(s).\n";
    return;
}

/*! Read inputs from file */
void SuperDropletPC::readInputs (const double a_dt)
{
    BL_PROFILE("SuperDropletPC::readInputs");
    ParmParse pp(m_name);

    /* default values */
    m_density_scaling = false;
    m_nucleate_particles = false;
    // advect_with_flow and advect_with_gravity are read by ERFPC with the defaults
    // selected in ERFPCOptions; re-reading them here would duplicate that.
    m_prescribed_advection = false;
    m_prescribed_w = 0.0;
    m_wall_normal_interp = SDWallNormalInterp::linear;
    m_wall_tangential_interp = SDWallTangentialInterp::ext_dir;
    m_advection_integrator = SDAdvectionIntegrator::forward_euler;
    m_distribution_grid_size = 100;
#ifdef ERF_USE_ML_UPHYS_DIAGNOSTICS
    m_bindist_rmin = 1e-6;
    m_bindist_rmax = 5e-3;
#endif
    m_sigma0 = Real(0.62);
    m_place_randomly_in_cells = true;
    m_deac_threshold = Real(0.01);
    m_save_inactive = false;

    /* Newton solver parameters */
    m_newton_rtol = Real(1.0e-6);
#ifdef AMREX_USE_FLOAT
    m_newton_atol = Real(0.0);
#else
    m_newton_atol = Real(1.0e-99);
#endif
    m_newton_stol = Real(1.0e-12);
    m_newton_maxits = 10;

    /* phase change eqn time integration */
    m_mass_change_cfl = Real(1000.0);
    m_mass_change_ti = SDMassChangeTIMethod::BE; // backward Euler

    /* ventilation factor (Bayley et al., 2025, Eq. 3); off by default */
    m_mass_change_ventilation = false;
    m_vent_alpha1 = Real(6.954e7);
    m_vent_beta1  = Real(1.963);
    m_vent_alpha2 = Real(1.069e3);
    m_vent_beta2  = Real(0.702);
    m_vent_fcap   = Real(20.0);

    /* log file for unconverged particles */
    m_mass_change_logging = false;
    m_mass_change_log_fname = "unconverged_superdroplets.log";

    /* recycled particle position bounds */
    const Geometry& geom = m_gdb->Geom(0);
    const auto plo = geom.ProbLoArray();
    const auto phi = geom.ProbHiArray();
    m_recyc_xmin = plo[0];
    m_recyc_xmax = phi[0];
    m_recyc_ymin = plo[1];
    m_recyc_ymax = phi[1];
    m_recyc_zmin = plo[2];
    m_recyc_zmax = phi[2];

    std::string coal_kernel_name = "";

    m_coalescence_kernel = SDCoalescenceKernelType::sedimentation;
    coal_kernel_name = "sedimentation";
    m_ice_agg_eff = amrex::Real(0.1);
    m_include_brownian_coalescence = false;
    m_kernel_relative_velocity = SDKernelRelativeVelocityType::terminal_velocity;
    m_term_vel_type_w = SDTerminalVelocityType::CloudRainShima;
    m_term_vel_type_i = SDTerminalVelocityType::IceBohm;

    /* read these parameters if specified */
    pp.queryAdd("density_scaling", m_density_scaling);
    pp.queryAdd("nucleate_particles", m_nucleate_particles);
    pp.queryAdd("prescribed_advection", m_prescribed_advection);
    pp.queryAdd("prescribed_w", m_prescribed_w);
    {
        std::string norm_interp_str = "linear";
        pp.queryAdd("wall_normal_interp", norm_interp_str);
        if (!SDAdvection::parseWallNormalInterp(norm_interp_str, m_wall_normal_interp)) {
            amrex::Abort("Error in SuperDropletPC::readInputs() - invalid choice for wall_normal_interp ('" +
                         norm_interp_str + "'); expected linear, lagrange_3node_noslip, lagrange_3node_onesided, or divfree_consistent");
        }

        const bool tang_explicit = pp.contains("wall_tangential_interp");
        std::string tang_interp_str =
            (m_wall_normal_interp == SDWallNormalInterp::divfree_consistent) ? "divfree_noslip" : "ext_dir";
        pp.queryAdd("wall_tangential_interp", tang_interp_str);
        if (!SDAdvection::parseWallTangentialInterp(tang_interp_str, m_wall_tangential_interp)) {
            amrex::Abort("Error in SuperDropletPC::readInputs() - invalid choice for wall_tangential_interp ('" +
                         tang_interp_str + "'); expected ext_dir, foextrap, reflect_odd, or divfree_noslip");
        }

        std::string compat_err;
        if (!SDAdvection::resolveAndValidateWallInterp(
                m_wall_normal_interp, m_wall_tangential_interp, tang_explicit, compat_err))
        {
            amrex::Abort("Error in SuperDropletPC::readInputs() - " + compat_err);
        }

        if (m_wall_tangential_interp == SDWallTangentialInterp::foextrap) {
            constexpr const char* face_names[6] = {"xlo", "xhi", "ylo", "yhi", "zlo", "zhi"};
            constexpr int face_normal_dir[6]    = {0, 0, 1, 1, 2, 2};
            for (int f = 0; f < 6; ++f) {
                std::string pp_face_prefix = std::string("erf.") + face_names[f];
                ParmParse pp_face(pp_face_prefix);
                std::string bc_type_in;
                if (pp_face.query("type", bc_type_in) <= 0) {
                    pp_face_prefix = face_names[f];
                    pp_face = ParmParse(pp_face_prefix);
                    pp_face.query("type", bc_type_in);
                }
                if (amrex::toLower(bc_type_in) == "noslipwall") {
                    Vector<Real> v_wall(AMREX_SPACEDIM, Real(0.0));
                    if (pp_face.queryarr("velocity", v_wall, 0, AMREX_SPACEDIM)) {
                        const int ndir = face_normal_dir[f];
                        const bool has_tang_vel =
                            ((ndir != 0) && (v_wall[0] != Real(0.0))) ||
                            ((ndir != 1) && (v_wall[1] != Real(0.0))) ||
                            ((ndir != 2) && (v_wall[2] != Real(0.0)));
                        if (has_tang_vel) {
                            amrex::Abort("Error in SuperDropletPC::readInputs() - "
                                         "wall_tangential_interp = foextrap ignores the wall velocity "
                                         "and cannot be used with a moving NoSlipWall (" +
                                         pp_face_prefix + ".velocity has nonzero tangential component); "
                                         "use reflect_odd, divfree_noslip, or ext_dir instead.");
                        }
                    }
                }
            }
        }

        std::string adv_int_str = "forward_euler";
        pp.queryAdd("advection_integrator", adv_int_str);
        if (!SDAdvection::parseAdvectionIntegrator(adv_int_str, m_advection_integrator)) {
            amrex::Abort("Error in SuperDropletPC::readInputs() - invalid choice for advection_integrator ('" +
                         adv_int_str + "'); expected forward_euler (or euler) or rk2 (or midpoint)");
        }
    }
    pp.queryAdd("split_merge_amr", m_split_merge_amr);
    pp.queryAdd("newton_solver_rtol", m_newton_rtol);
    pp.queryAdd("newton_solver_atol", m_newton_atol);
    pp.queryAdd("newton_solver_stol", m_newton_stol);
    pp.queryAdd("newton_solver_maxits", m_newton_maxits);
    pp.queryAdd("mass_change_unconverged_log", m_mass_change_logging);
    pp.queryAdd("mass_change_unconverged_log_filename", m_mass_change_log_fname);
    pp.queryAdd("distribution_grid_size", m_distribution_grid_size);
#ifdef ERF_USE_ML_UPHYS_DIAGNOSTICS
    pp.queryAdd("distribution_rmin", m_bindist_rmin);
    pp.queryAdd("distribution_rmax", m_bindist_rmax);
#endif
    pp.queryAdd("include_brownian_coalescence", m_include_brownian_coalescence);
    pp.queryAdd("sigma0", m_sigma0);
    pp.queryAdd("place_randomly_in_cells", m_place_randomly_in_cells);

    if (pp.contains("recycle_threshold")) {
        char err_msg[100];
        snprintf(err_msg, sizeof(err_msg), "Use \"inactive_threshold\" instead of \"recycle_threshold\"");
        amrex::Abort(err_msg);
    }
    pp.queryAdd("inactive_threshold", m_deac_threshold);
    pp.queryAdd("write_inactive_plt", m_save_inactive);
    pp.queryAdd("recycle_xmin", m_recyc_xmin);
    pp.queryAdd("recycle_xmax", m_recyc_xmax);
    pp.queryAdd("recycle_ymin", m_recyc_ymin);
    pp.queryAdd("recycle_ymax", m_recyc_ymax);
    pp.queryAdd("recycle_zmin", m_recyc_zmin);
    pp.queryAdd("recycle_zmax", m_recyc_zmax);

    std::string ti_name = "backward_euler";
    pp.queryAdd("mass_change_cfl", m_mass_change_cfl);
    pp.queryAdd("mass_change_ti_method", ti_name);
    pp.queryAdd("mass_change_ventilation", m_mass_change_ventilation);
    pp.queryAdd("ventilation_alpha1", m_vent_alpha1);
    pp.queryAdd("ventilation_beta1",  m_vent_beta1);
    pp.queryAdd("ventilation_alpha2", m_vent_alpha2);
    pp.queryAdd("ventilation_beta2",  m_vent_beta2);
    pp.queryAdd("ventilation_fcap",   m_vent_fcap);
    if (ti_name == "rk3bs") {
        m_mass_change_ti = SDMassChangeTIMethod::RK3BS;
    } else if (ti_name == "rk4") {
        m_mass_change_ti = SDMassChangeTIMethod::RK4;
    } else if (ti_name == "backward_euler") {
        m_mass_change_ti = SDMassChangeTIMethod::BE;
    } else if (ti_name == "crank_nicolson") {
        m_mass_change_ti = SDMassChangeTIMethod::CN;
    } else if (ti_name == "dirk2") {
        m_mass_change_ti = SDMassChangeTIMethod::DIRK2;
    } else {
        amrex::Abort("Error in SuperDropletPC::readInputs() - invalid choice for mass change time integrator!");
    }

    pp.queryAdd("coalescence_kernel", coal_kernel_name);
    if (coal_kernel_name == "golovin") {
        m_coalescence_kernel = SDCoalescenceKernelType::golovin;
    } else if (coal_kernel_name == "sedimentation") {
        m_coalescence_kernel = SDCoalescenceKernelType::sedimentation;
    } else if (coal_kernel_name == "Longs") {
        m_coalescence_kernel = SDCoalescenceKernelType::Longs;
    } else if (coal_kernel_name == "Halls") {
        m_coalescence_kernel = SDCoalescenceKernelType::Halls;
    } else if (coal_kernel_name == "geometric") {
        m_coalescence_kernel = SDCoalescenceKernelType::geometric;
    } else {
        amrex::Abort("Error in SuperDropletPC::readInputs() - invalid kernel choice!");
    }

    pp.queryAdd("kernel_relative_velocity", m_kernel_relative_velocity);

    // ice-ice aggregation collection efficiency (kernel prefactor; default 0.1)
    pp.queryAdd("ice_aggregation_efficiency", m_ice_agg_eff);

    {
        std::string inp_string = "terminal_velocity_model";
        if (pp.contains(inp_string.c_str())) {
            int num_inputs = pp.countval(inp_string.c_str());
            AMREX_ALWAYS_ASSERT((num_inputs == 1) || (num_inputs == 2));
            pp.get(inp_string.c_str(), m_term_vel_type_w, 0);
            if (num_inputs > 1) { pp.get(inp_string.c_str(), m_term_vel_type_i, 1); }
        }
    }

    // the IntVect overload of queryarr requires exactly AMREX_SPACEDIM values
    m_coalescence_bin_size = IntVect(1);
    pp.queryarr("coalescence_bin_size", m_coalescence_bin_size);
    AMREX_ALWAYS_ASSERT(m_coalescence_bin_size.allGT(0));

    const auto dx_h = Geom(0).CellSize();
    const Real cell_volume = dx_h[0]*dx_h[1]*dx_h[2];

    pp.queryAdd("num_initializations", m_num_initializations);
    m_initializations.resize(m_num_initializations);
    m_num_sd_per_cell = 0;
    for (int i = 0; i < m_num_initializations; i++) {
        m_initializations[i] = std::make_unique<SDInitialization>();
        m_initializations[i]->setDefaults(Geom(0), m_species_mat,m_aerosol_mat);

        char i_str[12]; snprintf(i_str, sizeof(i_str), "%d", i);
        std::string prefix = m_name + "." + std::string(i_str);
        SDInputs in(m_name, prefix);
        m_initializations[i]->readInputs(in, Geom(0), m_species_mat, m_aerosol_mat);
        m_num_sd_per_cell += m_initializations[i]->numSDPerCell(cell_volume);
    }

    pp.queryAdd("num_injections", m_num_injections);
    m_injections.resize(m_num_injections);
    for (int i = 0; i < m_num_injections; i++) {
        m_injections[i] = std::make_unique<SDInjection>();
        m_injections[i]->setDefaults(Geom(0), m_species_mat,m_aerosol_mat);

        char i_str[12]; snprintf(i_str, sizeof(i_str), "%d", i);
        std::string str = m_name + ".injection";
        std::string prefix = str + "." + std::string(i_str);
        SDInputs in(str, prefix);
        m_injections[i]->readInputs(in, Geom(0), m_species_mat, m_aerosol_mat, a_dt);
    }

    return;
}

/*! define super-droplets */
void SuperDropletPC::define (  const std::vector<Species::Name>& a_species_mat,
                               const std::vector<Species::Name>& a_aerosol_mat,
                               const BoxArray&                   a_ba,
                               const DistributionMapping&        a_dmap,
                               const double                      a_dt )
{
    BL_PROFILE("SuperDropletPC::define()");
    m_num_sd_per_cell = 0;
    m_num_unconverged_particles = 0;

    m_species_mat.clear();
    m_aerosol_mat.clear();

    setSpeciesMaterial( a_species_mat );
    m_num_species = static_cast<int>(m_species_mat.size());
    setAerosolMaterial( a_aerosol_mat );
    m_num_aerosols = static_cast<int>(m_aerosol_mat.size());

    AMREX_ALWAYS_ASSERT(m_num_species  > 0);
    AMREX_ALWAYS_ASSERT(m_num_species  <= SupDropInit::num_species_max);
    AMREX_ALWAYS_ASSERT(m_num_aerosols <= SupDropInit::num_aerosols_max);
    AMREX_ALWAYS_ASSERT(m_idx_w >= 0);

    add_superdroplet_attributes();
    readInputs(a_dt);

    // Initialize device properties for efficient GPU access
    initializeDeviceProperties();

#ifdef AMREX_USE_GPU
    AMREX_ASSERT(!m_mass_change_logging);
#endif
    if (m_mass_change_logging) {
        m_mass_change_log = fopen(m_mass_change_log_fname.c_str(), "w");
    }

    /* initialize random engine */
    {
        unsigned long int seed;
        int fix_seed = 0;
        long user_seed = -1;
        ParmParse pp_erf("erf");
        pp_erf.queryAdd("fix_random_seed", fix_seed);
        pp_erf.queryAdd("random_seed", user_seed);
        if (fix_seed) {
            Print() << "Using fixed seed for SuperDropletPC random engine.\n";
            seed = 1024UL;
        } else if (user_seed >= 0) {
            // Seed the collision engine from the user seed so each ensemble realization is a
            // reproducible draw, offset by rank so the ranks draw independent streams.
            seed = static_cast<unsigned long int>(user_seed)
                 + static_cast<unsigned long int>(amrex::ParallelDescriptor::MyProc()) + 1UL;
        } else {
            std::random_device rd;
            std::uniform_int_distribution<unsigned long int> dist(0, std::numeric_limits<unsigned long int>::max());
            seed = dist(rd);
        }
        m_rndeng.seed(seed);
    }

    if (m_save_inactive) {
        m_mf_buf.define(a_ba, a_dmap, 1, 0);
        m_mf_buf.setVal(0.0);
    }
#ifdef ERF_USE_ML_UPHYS_DIAGNOSTICS
    m_mass_ln_R_mf.define(a_ba, a_dmap, m_distribution_grid_size, 0);
    m_num_ln_R_mf.define(a_ba, a_dmap, m_distribution_grid_size, 0);
#else
    amrex::ignore_unused(a_ba);
    amrex::ignore_unused(a_dmap);
#endif
}

/*! Initialize the particles at AMR level a_lev */
void SuperDropletPC::InitializeParticles (const int a_lev, const double a_t, const MFPtr& a_ptr)
{
    amrex::ignore_unused(a_t);
    BL_PROFILE("SuperDropletPC::InitializeParticles()");

    // The configuration banner only depends on container-global parameters,
    // so print it once (at level 0) rather than duplicating per level.
    if (a_lev == 0) {
        Print() << "SuperDropletPC(" << m_name << "):\n"
                << "  Density scaling: " << (m_density_scaling ? "true" : "false") << "\n"
                << "  Nucleate particles: " << (m_nucleate_particles ? "true" : "false") << "\n"
                << "  Inactive particles threshold: " << m_deac_threshold << "\n"
                << "  Recycling bounding box: " <<    "[" << m_recyc_xmin << ", " << m_recyc_xmax << "] "
                                                  << " x [" << m_recyc_ymin << ", " << m_recyc_ymax << "] "
                                                  << " x [" << m_recyc_zmin << ", " << m_recyc_zmax << "]\n"
                << "  Advect with flow: " << (m_advect_w_flow ? "true" : "false") << "\n"
                << "  Advect with gravity: " << (m_advect_w_gravity ? "true" : "false") << "\n"
                << "  Advection integrator: "
                << SDAdvection::advectionIntegratorName(m_advection_integrator) << "\n"
                << "  Wall-normal velocity interp: "
                << SDAdvection::wallNormalInterpName(m_wall_normal_interp) << "\n"
                << "  Wall-tangential velocity interp: "
                << SDAdvection::wallTangentialInterpName(m_wall_tangential_interp) << "\n"
                << "  Prescribed advection: " << (m_prescribed_advection ? "true" : "false") << "\n"
                << "  Prescribed updraft [m/s]: " << m_prescribed_w << "\n"
                << "  Random initial placement: " << (m_place_randomly_in_cells ? "true" : "false") << "\n"
                << "  Coalescence bin size: " << m_coalescence_bin_size << "\n"
                << "  Include Brownian coaslescence: "
                << (m_include_brownian_coalescence ? "true" : "false") << "\n";
        Print() << "  Coalescence kernel: ";
        if (m_coalescence_kernel == SDCoalescenceKernelType::golovin) {
            Print() << "golovin" << "\n";
        } else if (m_coalescence_kernel == SDCoalescenceKernelType::sedimentation) {
            Print() << "sedimentation" << "\n";
        } else if (m_coalescence_kernel == SDCoalescenceKernelType::Longs) {
            Print() << "Longs" << "\n";
        } else if (m_coalescence_kernel == SDCoalescenceKernelType::Halls) {
            Print() << "Halls" << "\n";
        } else if (m_coalescence_kernel == SDCoalescenceKernelType::geometric) {
            Print() << "geometric" << "\n";
        }
        Print() << "  Kernel relative velocity: "
                << getEnumNameString(m_kernel_relative_velocity) << "\n";
        Print() << "  Mass change time integrator: ";
        if (m_mass_change_ti == SDMassChangeTIMethod::RK3BS) {
            Print() << "rk3bs";
        } else if (m_mass_change_ti == SDMassChangeTIMethod::RK4) {
            Print() << "rk4";
        } else if (m_mass_change_ti == SDMassChangeTIMethod::BE) {
            Print() << "backward_euler";
        } else if (m_mass_change_ti == SDMassChangeTIMethod::CN) {
            Print() << "crank_nicolson";
        } else if (m_mass_change_ti == SDMassChangeTIMethod::DIRK2) {
            Print() << "dirk2";
        }
        Print() << " (cfl = " << m_mass_change_cfl << ")\n";
        Print() << "    Ventilation factor: "
                << (m_mass_change_ventilation ? "true" : "false") << "\n";
        Print() << "    Terminal velocity model(s): "
                << getEnumNameString(m_term_vel_type_w) << " (water)";
        if (m_idx_i >= 0) {
            Print() << ", " << getEnumNameString(m_term_vel_type_i) << " (ice)";
        }
        Print() << "\n";
    }

    Print() << "SuperDropletPC(" << m_name << ") InitializeParticles at level " << a_lev << ":\n";

    for (int i = 0; i < m_num_initializations; i++) {
        Print() << "  SuperDropletPC(" << m_name << ") Initialization";
        if (m_num_initializations > 1) { Print() << " " << i; }
        Print() << ":\n";
        if (a_lev == 0) {
            m_initializations[i]->printParameters(m_species_mat, m_aerosol_mat);
        }
        // Initial populations occupy the composite hierarchy once. Injection
        // instead creates its whole physical source on level 0 before ownership.
        addParticles( a_lev, a_ptr, *(m_initializations[i]), true );
        Print() << "  Particle container size (level " << a_lev << "): "
                << NumberOfParticlesAtLevel(a_lev) << "\n";
    }
    if (a_lev == 0) {
        Print() << "  Total number of superdroplets per cell: " << m_num_sd_per_cell << "\n";

        for (int i = 0; i < m_num_injections; i++) {
            Print() << "  SuperDropletPC(" << m_name << ") Injection";
            if (m_num_injections > 1) { Print() << " " << i; }
            Print() << ":\n";
            m_injections[i]->printParameters(m_species_mat, m_aerosol_mat);
        }
    }
}

/*! Inject particles */
void SuperDropletPC::InjectParticles (const double a_t, const MFPtr& a_ptr, const double a_dt)
{
    bool injected = false;
    for (int i = 0; i < m_num_injections; i++) {
        const bool active = (m_injections[i]->m_inj_rate > 0)
                         && (a_t >= m_injections[i]->m_tstart)
                         && (a_t <= m_injections[i]->m_tstop);
        m_injections[i]->updateDt(a_dt, active);
        if (active) {
            Print() << "SuperDropletPC(" << m_name << "): "
                    << " injecting particles (" << i << ").\n";
            addParticles( 0, a_ptr, *(m_injections[i]) );
            injected = true;
            Print() << "    Particle container size: " << NumSuperDroplets() << "\n";
        }
    }
    if (injected) {
        // Phase change and composite deposition require finest-level ownership,
        // even when particle advection (and its redistribution) is disabled.
        Redistribute();
        SplitMergeAtLevelBoundary();
    }
}

/*! Scale the multiplicities with density of air */
void SuperDropletPC::DensityScaling (const MultiFab& a_rho, int a_lev)
{
    BL_PROFILE("SuperDropletPC::DensityScaling");
    if (!m_density_scaling) { return; }

    const auto plo = Geom(a_lev).ProbLoArray();
    const auto dxi = Geom(a_lev).InvCellSizeArray();
    const auto domain = Geom(a_lev).Domain();

    forEachParticleTile(a_lev,
        [&](ParIterType& /*pti*/, int grid, ParticleType* p_pbox,
            const SDProcess::ParticlePointers& ptrs, int np)
    {
        auto density = a_rho[grid].const_array();

        ParallelFor(np, [=] AMREX_GPU_DEVICE (int i)
        {
            ParticleType& p = p_pbox[i];
            if (p.id() <= 0) { return; }
            auto iv = getParticleCell(p, plo, dxi, domain);

            auto rho_air = density(iv[0],iv[1],iv[2],0);
            ptrs.mult_ptr[i] = std::ceil(ptrs.mult_ptr[i]*rho_air);
        });
    }); // end forEachParticleTile
}

#endif
