/**
 * \file ERF_InitBCs.cpp
 */
#include <AMReX_Vector.H>
#include <AMReX_BC_TYPES.H>
#include <AMReX_ParmParse.H>
#include <ERF.H>

using namespace amrex;

/**
 * Initializes data structures in the ERF class that specify
 * which boundary conditions we are implementing on each face
 * of the domain.
 *
 * This function also maps the selected boundary condition types
 * (e.g. Outflow, Inflow, InflowOutflow, Periodic, Dirichlet, ...) to the
 * specific implementation needed for each variable.
 *
 * Stores this information in both host and device vectors
 * so it is available for GPU kernels.
 *
 * @param[in,out] read_prim_theta Whether external Dirichlet theta values
 *                                should be read as primitive theta.
 */
void ERF::init_phys_bcs (bool& read_prim_theta)
{
    bool anelastic = false;
    for (int lev = 0; lev <= max_level; ++lev) {
        anelastic = anelastic || (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible);
    }

    auto f = [this,&read_prim_theta,anelastic,one_d=one,zero_d=zero] (std::string const& bcid, Orientation ori)
    {
        // These are simply defaults for Dirichlet faces -- they should be over-written below
        m_bc_extdir_vals[BCVars::Rho_bc_comp][ori]       =  one_d;
        m_bc_extdir_vals[BCVars::RhoTheta_bc_comp][ori]  = -one_d; // It is important to set this negative
                                                                 // because the sign is tested on below
        for (int n = BCVars::RhoKE_bc_comp; n < BCVars::xvel_bc; n++) {
            m_bc_extdir_vals[n][ori]                     = zero_d;
        }

        m_bc_extdir_vals[BCVars::xvel_bc][ori] = zero_d; // default
        m_bc_extdir_vals[BCVars::yvel_bc][ori] = zero_d;
        m_bc_extdir_vals[BCVars::zvel_bc][ori] = zero_d;

        // These are simply defaults for Neumann gradients -- they should be over-written below
        m_bc_neumann_vals[BCVars::Rho_bc_comp][ori]       = zero_d;
        m_bc_neumann_vals[BCVars::RhoTheta_bc_comp][ori]  = zero_d;

        m_bc_neumann_vals[BCVars::RhoKE_bc_comp][ori]     = zero_d;
        m_bc_neumann_vals[BCVars::RhoScalar_bc_comp][ori] = zero_d;
        for (int n = BCVars::RhoQ1_bc_comp; n < BCVars::xvel_bc; n++) {
            m_bc_neumann_vals[n][ori]                     = zero_d;
        }

        m_bc_neumann_vals[BCVars::xvel_bc][ori] = zero_d;
        m_bc_neumann_vals[BCVars::yvel_bc][ori] = zero_d;
        m_bc_neumann_vals[BCVars::zvel_bc][ori] = zero_d;

        for (int n = 0; n < NBCVAR_max; ++n) {
            m_wall_scalar_bc_intent[n][ori] = erf_wall_scalar_bc::WallScalarBCIntent::Unspecified;
        }

        std::string pp_text = pp_prefix + "." + bcid;
        ParmParse pp(pp_text);

        std::string bc_type_in;
        if (pp.queryAdd("type", bc_type_in) <= 0)
        {
            pp_text = bcid;
            pp = ParmParse(pp_text);
            pp.queryAdd("type", bc_type_in);
        }

        std::string bc_type = amrex::toLower(bc_type_in);

        // An anelastic or pseudo-incompressible run sets the inflow density itself (the base
        // state when anelastic; (rho theta)_interior / theta_in on a pseudo-incompressible face
        // that gives theta, see init_bcs), so no face may prescribe it (solid walls report this
        // themselves, with density_grad)
        for (int n = 0; n < NBCVAR_max; ++n) { m_bc_prim_given[n][ori] = 0; }
        if (anelastic && bc_type != "slipwall" && bc_type != "noslipwall" && pp.contains("density")) {
            Abort(pp_text + ".density must be omitted in anelastic and pseudo-incompressible runs: "
                  "ERF sets the inflow density -- the base state in an anelastic run, and in a "
                  "pseudo-incompressible one the density that keeps rho*theta at rho0*theta0 with "
                  "the face's theta.  The face's theta, scalar, qv, qc and KE are made conserved "
                  "with it.");
        }

        auto apply_wall_scalar = [this,ori] (int comp,
                                             const erf_wall_scalar_bc::ParsedWallScalarBC& parsed)
        {
            using Intent = erf_wall_scalar_bc::WallScalarBCIntent;
            if (parsed.intent == Intent::DirichletConserved ||
                parsed.intent == Intent::DirichletPrimitive) {
                m_bc_extdir_vals[comp][ori] = parsed.stored_value;
            } else if (parsed.intent == Intent::Neumann) {
                m_bc_neumann_vals[comp][ori] = parsed.stored_value;
            }
            m_wall_scalar_bc_intent[comp][ori] = parsed.intent;
        };

        if (bc_type == "symmetry")
        {
            // Print() << bcid << " set to symmetry.\n";
              phys_bc_type[ori] = ERF_BC::symmetry;
            domain_bc_type[ori] = "Symmetry";
        }
        else if ( (ori.coordDir() != 2 && solverChoice.use_real_bcs) || (bc_type == "outflow") )
        {
            // Print() << bcid << " set to outflow.\n";
              phys_bc_type[ori] = ERF_BC::outflow;
            domain_bc_type[ori] = "Outflow";
        }
        else if (bc_type == "open")
        {
            // Print() << bcid << " set to open.\n";
            AMREX_ASSERT_WITH_MESSAGE((ori.coordDir() != 2), "Open boundary not valid on zlo or zhi!");
              phys_bc_type[ori] = ERF_BC::open;
            domain_bc_type[ori] = "Open";
        }
        else if (bc_type == "ho_outflow")
        {
            phys_bc_type[ori] = ERF_BC::ho_outflow;
            domain_bc_type[ori] = "HO_Outflow";
        }

        else if (bc_type == "inflow" || bc_type == "inflow_outflow")
        {
            // impose_vertical_cons_bcs and the z-velocity fill have no ext_dir_upwind branch
            if (bc_type == "inflow_outflow" && ori.coordDir() == 2) {
                Abort(pp_text + ".type = inflow_outflow is supported on x and y faces only");
            }
            if (bc_type == "inflow") {
                // Print() << bcid << " set to inflow.\n";
                  phys_bc_type[ori] = ERF_BC::inflow;
                domain_bc_type[ori] = "Inflow";
            } else {
                // Print() << bcid << " set to inflow_outflow.\n";
                  phys_bc_type[ori] = ERF_BC::inflow_outflow;
                domain_bc_type[ori] = "InflowOutflow";
            }

            std::vector<Real> v;
            if (input_bndry_planes && m_r2d->ingested_velocity()) {
                m_bc_extdir_vals[BCVars::xvel_bc][ori] = zero_d;
                m_bc_extdir_vals[BCVars::yvel_bc][ori] = zero_d;
                m_bc_extdir_vals[BCVars::zvel_bc][ori] = zero_d;
            } else {
                // Test for input data file if at xlo face
                std::string dirichlet_file;
                auto file_exists = pp.queryAdd("dirichlet_file", dirichlet_file);
                // Terrain-following inflow profile: <face>.inflow_profile = log_law or file
                std::string inflow_profile;
                const bool has_profile = pp.queryAdd("inflow_profile", inflow_profile);
                if (has_profile && file_exists) {
                    Abort(bcid + ".inflow_profile and " + bcid + ".dirichlet_file cannot both be given");
                }
                if (has_profile) {
                    init_inflow_profile(bcid, ori, inflow_profile, pp);
                } else if (file_exists) {
                    pp.queryAdd("read_prim_theta", read_prim_theta);
                    const bool file_has_theta = init_Dirichlet_bc_data(dirichlet_file);
                    m_dirichlet_file_face[ori] = true;
                    m_th_file_face[ori] = file_has_theta ? (read_prim_theta ? 2 : 1) : 0;
                } else {
                    pp.getarr("velocity", v, 0, AMREX_SPACEDIM);
                    m_bc_extdir_vals[BCVars::xvel_bc][ori] = v[0];
                    m_bc_extdir_vals[BCVars::yvel_bc][ori] = v[1];
                    m_bc_extdir_vals[BCVars::zvel_bc][ori] = v[2];
                }
            }

            Real rho_in = zero_d;
            if (input_bndry_planes && m_r2d->ingested_density()) {
                m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] = zero_d;
            } else if (anelastic) {
                // The ghost density is the interior one (no <face>.density,
                // see above); the face's primitive values are made conserved with it
                m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] = zero_d;
                if (input_bndry_planes && bc_type == "inflow" && ori.coordDir() < 2 &&
                    (m_r2d->ingested_theta() || m_r2d->ingested_scalar() || m_r2d->ingested_q1() ||
                     m_r2d->ingested_q2()    || m_r2d->ingested_KE()) )
                {
                    Abort("erf.bndry_input_var_names reads a scalar (theta, scalar, qv, qc or ke) "
                          "but not density in an anelastic run, where " + pp_text + ".density "
                          "cannot be given: add density to erf.bndry_input_var_names (and to the "
                          "writer's erf.bndry_output_var_names)");
                }
            } else {
                // Negative sentinel rather than the queryAdd return value: a density is
                // always positive -- the "rho_in > 0" test just below already reads
                // presence off the value -- whereas the return value only reports whether
                // the key existed before this call.  init_bcs() runs twice on restart, so
                // the second pass would otherwise see every key as user-specified.
                rho_in = Real(-1.0);
                pp.queryAdd("density", rho_in);
                if (rho_in <= zero_d) {
                    rho_in = zero_d;
                    amrex::Print() << "Using interior values to set conserved vars" << std::endl;
                }
                // Planes of theta, scalar, qv, qc or ke read without density are made
                // conserved with this face's density, so it must be given (temperature
                // without density stops already in ReadBndryPlanes)
                if (input_bndry_planes && bc_type == "inflow" && ori.coordDir() < 2 && rho_in <= zero_d &&
                    (m_r2d->ingested_theta() || m_r2d->ingested_scalar() || m_r2d->ingested_q1() ||
                     m_r2d->ingested_q2()    || m_r2d->ingested_KE()) )
                {
                    Abort("erf.bndry_input_var_names reads a scalar (theta, scalar, qv, qc or ke) "
                          "but not density, so " + pp_text + ".density must be given to convert "
                          "it to conserved form; or add density to erf.bndry_input_var_names "
                          "(and to the writer's erf.bndry_output_var_names)");
                }
                m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] = rho_in;
            }

            // A value given on this face: conserved with <face>.density when compressible;
            // primitive when anelastic or pseudo-incompressible (no <face>.density), made conserved with the interior
            // density as the ghost cells are filled (ext_dir_prim, or ext_dir_upwind with
            // Rho not prescribed)
            auto set_inflow_value = [&] (int bccomp, Real value) {
                if (anelastic) {
                    m_bc_extdir_vals[bccomp][ori] = value;
                    m_bc_prim_given[bccomp][ori]  = 1;
                } else {
                    m_bc_extdir_vals[bccomp][ori] = rho_in*value;
                }
            };

            // this face's own theta comes from a file only if this face read one with theta
            bool th_read  = (m_th_file_face[ori] != 0);
            Real theta_in = zero_d;
            if (input_bndry_planes && m_r2d->ingested_theta()) {
                m_bc_extdir_vals[BCVars::RhoTheta_bc_comp][ori] = zero_d;
            } else if (!th_read) {
                if (anelastic) {
                    // optional: without it theta is extrapolated from the interior
                    m_bc_extdir_vals[BCVars::RhoTheta_bc_comp][ori] = zero_d;
                    if (pp.query("theta", theta_in)) {
                        set_inflow_value(BCVars::RhoTheta_bc_comp, theta_in);
                    }
                } else {
                    if (rho_in > 0) {
                        pp.get("theta", theta_in);
                    }
                    set_inflow_value(BCVars::RhoTheta_bc_comp, theta_in);
                }
            }

            // Non-reflecting inflow: prescribe velocity and density but
            // extrapolate RhoTheta (and hence pressure) from the interior.
            // This lets upstream-propagating acoustic waves exit the domain
            // instead of reflecting off the rigid Dirichlet boundary.
            bool nonreflecting = false;
            pp.queryAdd("nonreflecting", nonreflecting);
            m_bc_nonreflecting[ori] = nonreflecting;

            Real scalar_in = zero_d;
            if (input_bndry_planes && m_r2d->ingested_scalar()) {
                m_bc_extdir_vals[BCVars::RhoScalar_bc_comp][ori] = zero_d;
            } else {
                if (pp.query("scalar", scalar_in)) {
                    set_inflow_value(BCVars::RhoScalar_bc_comp, scalar_in);
                }
            }

            if (solverChoice.moisture_type != MoistureType::None) {
                Real qv_in = Real(-1.0);
                if (input_bndry_planes && m_r2d->ingested_q1()) {
                    m_bc_extdir_vals[BCVars::RhoQ1_bc_comp][ori] = zero_d;
                } else {
                    // Negative sentinel rather than the queryAdd return value: a mixing
                    // ratio is never negative, and the return value only reports whether
                    // the key existed before this call (init_bcs() runs twice on restart).
                    pp.queryAdd("qv", qv_in);
                    if (qv_in >= zero_d) {
                        set_inflow_value(BCVars::RhoQ1_bc_comp, qv_in);
                    }
                }
                Real qc_in = Real(-1.0);
                if (input_bndry_planes && m_r2d->ingested_q2()) {
                    m_bc_extdir_vals[BCVars::RhoQ2_bc_comp][ori] = zero_d;
                } else {
                    // Negative sentinel rather than the queryAdd return value: a mixing
                    // ratio is never negative, and the return value only reports whether
                    // the key existed before this call (init_bcs() runs twice on restart).
                    pp.queryAdd("qc", qc_in);
                    if (qc_in >= zero_d) {
                        set_inflow_value(BCVars::RhoQ2_bc_comp, qc_in);
                    }
                }

                // The tag set that labels the lateral inflow comes in as all the inflowing
                // water; the other tags come in as zero
                if (moisture_tags && moisture_tags->boundary_tag() >= 0) {
                    const MoistureTagLayout& tl = solverChoice.moisture_tag_layout;
                    for (int sp = 0; sp < tl.n_species; ++sp) {
                        const int tag_bc = cons_bc_comp(tl.tag_comp(moisture_tags->boundary_tag(), sp));
                        if (tl.parent_comp[sp] == RhoQ1_comp && qv_in >= zero_d) {
                            set_inflow_value(tag_bc, qv_in);
                        }
                        if (tl.parent_comp[sp] == RhoQ2_comp && qc_in >= zero_d) {
                            set_inflow_value(tag_bc, qc_in);
                        }
                    }
                }
            }

            Real KE_in = Real(-1.0);
            if (input_bndry_planes && m_r2d->ingested_KE()) {
                m_bc_extdir_vals[BCVars::RhoKE_bc_comp][ori] = zero_d;
            } else {
                // Negative sentinel rather than the queryAdd return value: a turbulent
                // kinetic energy is never negative, and the return value only reports
                // whether the key existed before this call (init_bcs() runs twice on
                // restart).
                pp.queryAdd("KE", KE_in);
                if (KE_in >= zero_d) {
                    set_inflow_value(BCVars::RhoKE_bc_comp, KE_in);
                }
            }

            // An anelastic or pseudo-incompressible face that gives any of these values brings in zero of every other
            // component it does not give, as a compressible face with <face>.density does;
            // a face that gives none takes them all from the interior.  Theta is never set to
            // zero: when it is not given it is extrapolated from the interior
            if (anelastic) {
                bool any_given = false;
                for (int n = BCVars::RhoTheta_bc_comp; n < NBCVAR_max; ++n) {
                    any_given = any_given || (m_bc_prim_given[n][ori] != 0);
                }
                if (any_given) {
                    for (int n = BCVars::RhoKE_bc_comp; n < NBCVAR_max; ++n) {
                        if (m_bc_prim_given[n][ori] == 0) { set_inflow_value(n, zero_d); }
                    }
                }
            }
        }
        else if (bc_type == "noslipwall")
        {
            // Print() << bcid <<" set to no-slip wall.\n";
              phys_bc_type[ori] = ERF_BC::no_slip_wall;
            domain_bc_type[ori] = "NoSlipWall";

            std::vector<Real> v;

            // The values of m_bc_extdir_vals default to zero
            // But if we find "velocity" in the inputs file, use those values instead.
            if (pp.queryarr("velocity", v, 0, AMREX_SPACEDIM))
            {
                v[ori.coordDir()] = zero_d;
                m_bc_extdir_vals[BCVars::xvel_bc][ori] = v[0];
                m_bc_extdir_vals[BCVars::yvel_bc][ori] = v[1];
                m_bc_extdir_vals[BCVars::zvel_bc][ori] = v[2];
            }

            const auto parsed = erf_wall_scalar_bc::parse_wall_face_scalars(
                pp, bcid, erf_wall_scalar_bc::SolidWallKind::NoSlip, anelastic);
            if (!parsed.ok()) {
                amrex::Error(parsed.error);
            }
            apply_wall_scalar(BCVars::Rho_bc_comp, parsed.scalars.density);
            apply_wall_scalar(BCVars::RhoTheta_bc_comp, parsed.scalars.theta);
            apply_wall_scalar(BCVars::RhoQ1_bc_comp, parsed.scalars.qv);
        }
        else if (bc_type == "slipwall")
        {
            // Print() << bcid <<" set to slip wall.\n";

              phys_bc_type[ori] = ERF_BC::slip_wall;
            domain_bc_type[ori] = "SlipWall";

            const auto parsed = erf_wall_scalar_bc::parse_wall_face_scalars(
                pp, bcid, erf_wall_scalar_bc::SolidWallKind::Slip, anelastic);
            if (!parsed.ok()) {
                amrex::Error(parsed.error);
            }
            apply_wall_scalar(BCVars::Rho_bc_comp, parsed.scalars.density);
            apply_wall_scalar(BCVars::RhoTheta_bc_comp, parsed.scalars.theta);
        }
        else if (bc_type == "surface_layer")
        {
              phys_bc_type[ori] = ERF_BC::surface_layer;
            domain_bc_type[ori] = "surface_layer";
        }
        else
        {
            phys_bc_type[ori] = ERF_BC::undefined;
        }

        if (geom[0].isPeriodic(ori.coordDir())) {
            domain_bc_type[ori] = "Periodic";
            if (phys_bc_type[ori] == ERF_BC::undefined)
            {
                phys_bc_type[ori] = ERF_BC::periodic;
            } else {
                Abort("Wrong BC type for periodic boundary");
            }
        }

        if (phys_bc_type[ori] == ERF_BC::undefined)
        {
             if (solverChoice.use_real_bcs && ori.coordDir() < 2) {
                 Print() << "We are using real bc's so don't need to set lateral bc's" << std::endl;
             } else {
                 Print() << "BC Type specified for face " << bcid << " is " << bc_type_in << std::endl;
                 Abort("This BC type is unknown");
             }
        }
    };

    f("xlo", Orientation(Direction::x,Orientation::low));
    f("xhi", Orientation(Direction::x,Orientation::high));
    f("ylo", Orientation(Direction::y,Orientation::low));
    f("yhi", Orientation(Direction::y,Orientation::high));
    f("zlo", Orientation(Direction::z,Orientation::low));
    f("zhi", Orientation(Direction::z,Orientation::high));

    // Gravity and periodic z are incompatible: the hydrostatic base state falls with height and
    // cannot be periodic, so the bottom and top of the domain would meet across a jump of the
    // whole column's hydrostatic pressure
    if (geom[0].isPeriodic(2) && solverChoice.gravity != Real(0)) {
        Abort("A domain that is periodic in z needs erf.use_gravity = false: the hydrostatic "
              "base state cannot be periodic in z");
    }

    // The acoustic substeps' implicit vertical solve holds w fixed at the bottom and top faces, so
    // a fully compressible level that the dycore would otherwise treat as periodic in z must be
    // advanced without them (see SolverChoice::dycore_periodic_z).  On a mesh that keeps its
    // walls in z (terrain, stretched dz, immersed buildings) the substeps are allowed as before.
    if (geom[0].isPeriodic(2) && solverChoice.periodic_z_mesh()) {
        for (int lev = 0; lev <= max_level; ++lev) {
            if (solverChoice.compressibility_type[lev] == CompressibilityType::FullyCompressible &&
                solverChoice.timestepping_type[lev] != TimesteppingType::RK3_NoSubstepping) {
                Abort("A fully compressible level that is periodic in z needs "
                      "erf.timestepping_type = RK3_NoSubstepping; level " +
                      std::to_string(lev) + " uses " +
                      amrex::getEnumNameString(solverChoice.timestepping_type[lev]));
            }
        }
    }
}

/**
 * Initialize ERF physical and component boundary condition data.
 */
void ERF::init_bcs ()
{
    bool read_prim_theta  = true;
    bool use_surfacelayer = false;

    init_phys_bcs(read_prim_theta);

    // Deardorff LES, RANS, and PBL models consume lower-z SurfaceLayer fields
    // explicitly. They cannot safely coexist with a lateral or upper
    // SurfaceLayer wall. Smagorinsky LES uses the generic all-face diffusion
    // path.
    bool has_non_zlo_surface_layer = false;
    for (OrientationIter oit; oit; ++oit) {
        const Orientation ori = oit();
        const bool is_zlo = (ori.coordDir() == static_cast<int>(Direction::z) &&
                             ori.faceDir() == Orientation::low);
        if (!is_zlo && phys_bc_type[ori] == ERF_BC::surface_layer) {
            has_non_zlo_surface_layer = true;
            break;
        }
    }

    if (has_non_zlo_surface_layer) {
        for (int lev = 0; lev <= max_level; ++lev) {
            const auto& turb_choice = solverChoice.turbChoice[lev];
            if (turb_choice.les_type  == LESType::Deardorff ||
                turb_choice.rans_type != RANSType::None ||
                turb_choice.pbl_type  != PBLType::None) {
                Abort("Deardorff LES, RANS, and PBL models (including SHOC) support "
                      "SurfaceLayer only at zlo. Remove non-zlo surface_layer boundaries "
                      "or select Smagorinsky LES.");
            }
        }
    }

    // With EB terrain the surface layer is applied on the EB surface, not on a
    // domain face: erf_slow_rhs_pre calls only the zlo SurfaceLayer's
    // impose_SurfaceLayer_bcs_EB, which writes Tau_EB, and Tau_EB is allocated
    // only when erf.eb_boundary_type = SurfaceLayer. That setting owns the EB
    // SurfaceLayer independently of the physical zlo boundary type.
    if (solverChoice.terrain_type == TerrainType::EB) {
        const bool zlo_surface_layer =
            (phys_bc_type[Orientation(Direction::z,Orientation::low)] == ERF_BC::surface_layer);
        const bool eb_surface_layer =
            (solverChoice.ebChoice.eb_boundary_type == EBBoundaryType::SurfaceLayer);
        if (has_non_zlo_surface_layer) {
            Abort("erf.terrain_type = EB supports a surface layer only at zlo "
                  "(applied on the EB surface): remove the non-zlo surface_layer boundaries");
        }
        if (zlo_surface_layer && !eb_surface_layer) {
            Abort("erf.terrain_type = EB with zlo.type = surface_layer requires "
                  "erf.eb_boundary_type = SurfaceLayer (the default is NoSlipWall)");
        }
    }

    // The projection treats the bottom as a Neumann face for phi (ImposeBCsOnPhi, and the zero
    // flux through the bottom face in solve_with_fft), while get_fft_bc would give the solvers a
    // Dirichlet face at an Outflow/Open bottom, so the two would disagree.
    {
        const std::string& zlo_type = domain_bc_type[Orientation(2,Orientation::low)];
        bool uses_projection = false;
        for (int lev = 0; lev <= max_level; ++lev) {
            if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible ||
                solverChoice.project_initial_velocity[lev] == 1) {
                uses_projection = true;
            }
        }
        if (uses_projection && (zlo_type == "Outflow" || zlo_type == "Open")) {
            Abort("zlo.type = " + zlo_type + " is not supported with a projection (erf.compressibility_type "
                  "Anelastic or PseudoIncompressible, or erf.project_initial_velocity = 1)");
        }
    }

    bool keqn_dir = (solverChoice.turbChoice[max_level].rans_type == RANSType::kEqn &&
                     solverChoice.turbChoice[max_level].dirichlet_k == true);
    if (keqn_dir) {
        // The wall value of k (AL01 Eq. 16) is written into the first cell by
        // SurfaceLayer::update_fluxes and held there through every RK stage
        // (erf_slow_rhs_post, ImplicitDiffForStateLU_*). The logical BC for
        // RhoKE at the wall stays foextrap, so the ghost cell carries the same
        // value and the surface-layer branch of the diffusion sets a zero flux
        // through the wall face. Assume for now that all levels are RANS.
        for (int lev = 0; lev < max_level; ++lev) {
            if (solverChoice.turbChoice[lev].rans_type != RANSType::kEqn) {
                Error("If using one-eqn RANS, all levels must be RANS for now");
            }
        }
        // The AL01 Eq. 16 wall value is computed only by SurfaceLayer::update_fluxes,
        // so without a surface layer at zlo nothing ever writes it. The pin in
        // erf_slow_rhs_post is gated on SurfLayer != nullptr and would silently do
        // nothing, while ImplicitDiffForStateLU_* would still collapse the klo row
        // and freeze the first cell at whatever it was initialized to. Rather than
        // let the two paths disagree, require the surface layer.
        if (phys_bc_type[Orientation(Direction::z,Orientation::low)] != ERF_BC::surface_layer) {
            Error("erf.dirichlet_k = true requires zlo.type = surface_layer: the wall value "
                  "of k (Axell & Liungman Eq. 16) is computed by the surface layer model");
        }
        Print() << "Using dirichlet wall value for the k equation (held in the first cell)" << std::endl;
    }

    // The log-consistent shear of the k-eqn RANS (erf.rans_shear_stencil = log_law) reads the
    // roughness length of the surface layer at zlo
    for (int lev = 0; lev <= max_level; ++lev) {
        if (solverChoice.turbChoice[lev].rans_shear_stencil == RANSShearStencil::log_law &&
            phys_bc_type[Orientation(Direction::z,Orientation::low)] != ERF_BC::surface_layer) {
            Error("erf.rans_shear_stencil = log_law requires zlo.type = surface_layer: the stencil "
                  "uses the roughness length of the surface layer (level " + std::to_string(lev) + ")");
        }
    }

    // k-eqn RANS under a surface layer without the Dirichlet wall value: the
    // first cell cannot resolve the near-wall shear production, so k there
    // settles at about half the AL01 equilibrium u*^2/Cmu0^2 (the mean wind
    // still follows the log law because MOST supplies the stress). Warn.
    for (int lev = 0; lev <= max_level; ++lev) {
        if (solverChoice.turbChoice[lev].rans_type == RANSType::kEqn &&
            !solverChoice.turbChoice[lev].dirichlet_k &&
            phys_bc_type[Orientation(Direction::z,Orientation::low)] == ERF_BC::surface_layer) {
            Warning("erf.rans_type = kEqn with zlo.type = surface_layer but erf.dirichlet_k = false: "
                    "near-wall TKE will be about half the Axell & Liungman equilibrium value; "
                    "set erf.dirichlet_k = true");
        }
    }

    // *****************************************************************************
    //
    // Here we translate the physical boundary conditions -- one type per face --
    //     into logical boundary conditions for each velocity component
    //
    // *****************************************************************************
    {
        domain_bcs_type.resize(AMREX_SPACEDIM+NBCVAR_max);
        domain_bcs_type_d.resize(AMREX_SPACEDIM+NBCVAR_max);

        for (OrientationIter oit; oit; ++oit) {
            Orientation ori = oit();
            int dir = ori.coordDir();
            Orientation::Side side = ori.faceDir();
            auto const bct = phys_bc_type[ori];
            if ( bct == ERF_BC::symmetry )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::reflect_even);
                    }
                    domain_bcs_type[BCVars::xvel_bc+dir].setLo(dir, ERFBCType::reflect_odd);
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::reflect_even);
                    }
                    domain_bcs_type[BCVars::xvel_bc+dir].setHi(dir, ERFBCType::reflect_odd);
                }
            }
            else if (bct == ERF_BC::outflow or bct == ERF_BC::ho_outflow )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::foextrap);
                    }
                    if (solverChoice.compressibility_type[0] == CompressibilityType::FullyCompressible) {
                        domain_bcs_type[BCVars::xvel_bc+dir].setLo(dir, ERFBCType::neumann_int);
                    }
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::foextrap);
                    }
                    if (solverChoice.compressibility_type[0] == CompressibilityType::FullyCompressible) {
                        domain_bcs_type[BCVars::xvel_bc+dir].setHi(dir, ERFBCType::neumann_int);
                    }
                }
            }
            else if (bct == ERF_BC::open)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++)
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::open);
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++)
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::open);
                }
            }
            else if (bct == ERF_BC::inflow)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::ext_dir);
                        if (input_bndry_planes && dir < 2 && m_r2d->ingested_velocity()) {
                            domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::ext_dir_ingested);
                        }
                    }
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::ext_dir);
                        if (input_bndry_planes && dir < 2 && m_r2d->ingested_velocity()) {
                            domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::ext_dir_ingested);
                        }
                    }
                }
            }
            else if (bct == ERF_BC::inflow_outflow)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::ext_dir_upwind);
                    }
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::ext_dir_upwind);
                    }
                }
            }
            else if (bct == ERF_BC::no_slip_wall)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::ext_dir);
                    }
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::ext_dir);
                    }
                }
            }
            else if (bct == ERF_BC::slip_wall)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::foextrap);
                    }
                    // Only normal direction has ext_dir
                    domain_bcs_type[BCVars::xvel_bc+dir].setLo(dir, ERFBCType::ext_dir);

                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::foextrap);
                    }
                    // Only normal direction has ext_dir
                    domain_bcs_type[BCVars::xvel_bc+dir].setHi(dir, ERFBCType::ext_dir);
                }
            }
            else if (bct == ERF_BC::periodic)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::int_dir);
                    }
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::int_dir);
                    }
                }
            }
            else if ( bct == ERF_BC::surface_layer )
            {
                use_surfacelayer = true;
                if (side == Orientation::low) {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setLo(dir, ERFBCType::hoextrap);
                    }
                    // Only normal direction has ext_dir
                    domain_bcs_type[BCVars::xvel_bc+dir].setLo(dir, ERFBCType::ext_dir);
                } else {
                    for (int i = 0; i < AMREX_SPACEDIM; i++) {
                        domain_bcs_type[BCVars::xvel_bc+i].setHi(dir, ERFBCType::hoextrap);
                    }
                    // Only normal direction has ext_dir
                    domain_bcs_type[BCVars::xvel_bc+dir].setHi(dir, ERFBCType::ext_dir);
                }
            }
        }
    }

    // *****************************************************************************
    //
    // Here we translate the physical boundary conditions -- one type per face --
    //     into logical boundary conditions for each cell-centered variable
    //     (including the base state variables)
    // NOTE: all "scalars" share the same type of boundary condition
    //
    // *****************************************************************************
    {
        auto wall_scalar_type = [this] (int bc_comp, Orientation ori) {
            return erf_wall_scalar_bc::logical_boundary_type(
                m_wall_scalar_bc_intent[bc_comp][ori]);
        };

        for (OrientationIter oit; oit; ++oit) {
            Orientation ori = oit();
            int dir = ori.coordDir();
            Orientation::Side side = ori.faceDir();
            auto const bct = phys_bc_type[ori];
            if ( bct == ERF_BC::symmetry )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::reflect_even);
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::reflect_even);
                    }
                }
            }
            else if ( bct == ERF_BC::outflow )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::foextrap);
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::foextrap);
                    }
                }
            }
            else if ( bct == ERF_BC::ho_outflow )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::hoextrap);
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::hoextrap);
                    }
                }
            }
            else if ( bct == ERF_BC::open )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++)
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::open);
                } else {
                    for (int i = 0; i < NBCVAR_max; i++)
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::open);
                }
            }
            else if ( bct == ERF_BC::no_slip_wall )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::foextrap);
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, wall_scalar_type(BCVars::cons_bc+i, ori));
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::foextrap);
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, wall_scalar_type(BCVars::cons_bc+i, ori));
                    }
                }
            }
            else if (bct == ERF_BC::slip_wall)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::foextrap);
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, wall_scalar_type(BCVars::cons_bc+i, ori));
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::foextrap);
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, wall_scalar_type(BCVars::cons_bc+i, ori));
                    }
                }
            }
            else if (bct == ERF_BC::inflow)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::ext_dir);
                        if ((BCVars::cons_bc+i == BCVars::RhoTheta_bc_comp) && (m_th_file_face[ori] != 0))
                        {
                            if (m_th_file_face[ori] == 2) domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::ext_dir_prim);
                        }
                        else if (input_bndry_planes && dir < 2 && (
                           ( (BCVars::cons_bc+i == BCVars::Rho_bc_comp)       && m_r2d->ingested_density()) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoTheta_bc_comp)  && m_r2d->ingested_theta()  ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoKE_bc_comp)     && m_r2d->ingested_KE()     ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoScalar_bc_comp) && m_r2d->ingested_scalar() ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoQ1_bc_comp)     && m_r2d->ingested_q1()     ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoQ2_bc_comp)     && m_r2d->ingested_q2()     )) )
                        {
                            domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::ext_dir_ingested);
                        }
                        else if (m_bc_prim_given[BCVars::cons_bc+i][ori]) {
                            // anelastic or pseudo-incompressible: the given primitive value times the interior density
                            domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::ext_dir_prim);
                        }
                        else if (m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] == 0) {
                            domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::foextrap);
                        }
                    }
                    // Non-reflecting: extrapolate RhoTheta from interior so
                    // pressure is not prescribed, allowing acoustic waves out
                    if (m_bc_nonreflecting[ori]) {
                        domain_bcs_type[BCVars::RhoTheta_bc_comp].setLo(dir, ERFBCType::foextrap);
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::ext_dir);
                        if ((BCVars::cons_bc+i == BCVars::RhoTheta_bc_comp) && (m_th_file_face[ori] != 0))
                        {
                            if (m_th_file_face[ori] == 2) domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::ext_dir_prim);
                        }
                        else if (input_bndry_planes && dir < 2 && (
                           ( (BCVars::cons_bc+i == BCVars::Rho_bc_comp)       && m_r2d->ingested_density()) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoTheta_bc_comp)  && m_r2d->ingested_theta()  ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoKE_bc_comp)     && m_r2d->ingested_KE()     ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoScalar_bc_comp) && m_r2d->ingested_scalar() ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoQ1_bc_comp)     && m_r2d->ingested_q1()     ) ||
                           ( (BCVars::cons_bc+i == BCVars::RhoQ2_bc_comp)     && m_r2d->ingested_q2()     )
                           ) )
                        {
                            domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::ext_dir_ingested);
                        }
                        else if (m_bc_prim_given[BCVars::cons_bc+i][ori]) {
                            // anelastic or pseudo-incompressible: the given primitive value times the interior density
                            domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::ext_dir_prim);
                        }
                        else if (m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] == 0) {
                            domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::foextrap);
                        }
                    }
                    // Non-reflecting: extrapolate RhoTheta from interior
                    if (m_bc_nonreflecting[ori]) {
                        domain_bcs_type[BCVars::RhoTheta_bc_comp].setHi(dir, ERFBCType::foextrap);
                    }
                }
            }
            else if (bct == ERF_BC::inflow_outflow )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::ext_dir_upwind);
                        const bool th_file = (BCVars::cons_bc+i == BCVars::RhoTheta_bc_comp) && (m_th_file_face[ori] != 0);
                        if (m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] == 0 && !m_bc_prim_given[BCVars::cons_bc+i][ori] && !th_file) {
                            domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::foextrap);
                        }
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::ext_dir_upwind);
                        const bool th_file = (BCVars::cons_bc+i == BCVars::RhoTheta_bc_comp) && (m_th_file_face[ori] != 0);
                        if (m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] == 0 && !m_bc_prim_given[BCVars::cons_bc+i][ori] && !th_file) {
                            domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::foextrap);
                        }
                    }
                }
            }
            else if (bct == ERF_BC::periodic)
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::int_dir);
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                       domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::int_dir);
                    }
                }
            }
            else if ( bct == ERF_BC::surface_layer )
            {
                if (side == Orientation::low) {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setLo(dir, ERFBCType::foextrap);
                    }
                } else {
                    for (int i = 0; i < NBCVAR_max; i++) {
                        domain_bcs_type[BCVars::cons_bc+i].setHi(dir, ERFBCType::foextrap);
                    }
                }
                // NOTE: with erf.dirichlet_k the RhoKE wall value lives in the
                //       first cell (see above); foextrap is the right logical BC.
            }
        }
    }

    // Terrain-following inflow profiles prescribe theta and tke where their
    // tables have them (rho times the tabulated value); density comes from
    // <face>.density when it is given, and is otherwise extrapolated from the
    // interior
    for (OrientationIter oit; oit; ++oit) {
        const Orientation ori = oit();
        const auto& prof = m_inflow_profiles[ori];
        if (!prof.active) { continue; }
        const int dir = ori.coordDir();
        const int t = (phys_bc_type[ori] == ERF_BC::inflow_outflow) ? ERFBCType::ext_dir_upwind
                                                                    : ERFBCType::ext_dir;
        auto prescribe = [&] (int bcvar) {
            if (ori.isLow()) { domain_bcs_type[bcvar].setLo(dir, t); }
            else             { domain_bcs_type[bcvar].setHi(dir, t); }
        };
        if (prof.has_theta) { prescribe(BCVars::RhoTheta_bc_comp); }
        if (prof.has_tke)   { prescribe(BCVars::RhoKE_bc_comp); }
    }

    // A pseudo-incompressible inflow face with a given theta prescribes its ghost density too:
    // rho = (rho theta)_interior / theta_in, which keeps rho theta at rho0 theta0 there
    // (impose_lateral_cons_bcs; on a level that is not pseudo-incompressible the ghost keeps the
    // interior density).  Typing Rho ext_dir makes the momentum on the inflow face and the
    // boundary-flux constraint use that ghost density, as they do with <face>.density (#5265)
    for (OrientationIter oit; oit; ++oit) {
        const Orientation ori = oit();
        const int pi_face = pi_theta_inflow_face(ori);
        if (pi_face == 0) { continue; }
        const int t = (pi_face == 1) ? ERFBCType::ext_dir : ERFBCType::ext_dir_upwind;
        if (ori.isLow()) { domain_bcs_type[BCVars::Rho_bc_comp].setLo(ori.coordDir(), t); }
        else             { domain_bcs_type[BCVars::Rho_bc_comp].setHi(ori.coordDir(), t); }
    }

    // Sanity check that implicit diffusion is consistent with the BC types.
    // Turn off implicit diffusion for a component if its BCs don't match
    // those allowed by the tridiagonal solver.
    // This clears the global erf.implicit_*_diffusion flags, so it turns the component off on
    // every level (SolverChoice::do_implicit_*_diffusion(lev)).  That is deliberate: the domain
    // BCs are the same at every level, and any level may have grids touching zlo or zhi.
    const BCRec* bc_ptr = domain_bcs_type.data();
    Vector<int> cc_comp_map = {BCVars::RhoTheta_bc_comp, BCVars::RhoKE_bc_comp};
    Vector<std::string> cc_comp_name = {"Theta", "KE"};
    const int nq = solverChoice.diffChoice.n_qstate_moist +
                   solverChoice.diffChoice.n_qstate_nonmoist +
                   solverChoice.diffChoice.n_qstate_tags;
    for (int q = 0; q < nq; ++q) {
        if (solverChoice.moisture_type == MoistureType::SBM && q > 0) { continue; }
        if (!solverChoice.diffChoice.implicit_q(RhoQ1_comp + q)) { continue; }
        cc_comp_map.push_back(cons_bc_comp(RhoQ1_comp + q));
        cc_comp_name.push_back("Q" + std::to_string(q + 1));
    }
    for (int icomp(0); icomp < cc_comp_map.size(); ++icomp) {
        int bc_comp = cc_comp_map[icomp];
        bool foextrap_on_zlo = (bc_ptr[bc_comp].lo(2) == ERFBCType::foextrap);
        bool foextrap_on_zhi = (bc_ptr[bc_comp].hi(2) == ERFBCType::foextrap);
        bool neumann_on_zlo  = (bc_ptr[bc_comp].lo(2) == ERFBCType::neumann);
        bool neumann_on_zhi  = (bc_ptr[bc_comp].hi(2) == ERFBCType::neumann);
        if ( (!foextrap_on_zlo && !neumann_on_zlo && !use_surfacelayer) ||
             (!foextrap_on_zhi && !neumann_on_zhi) ) {
            Print() << "WARNING: Selected BCs for " << cc_comp_name[icomp]
                    << " are not supported with implicit diffusion. "
                    << (bc_comp >= BCVars::RhoQ1_bc_comp
                        ? "All host-transported moisture species fall back to explicit diffusion."
                        : "Turning off implicit diffusion for this component.") << "\n";
            if (bc_comp == BCVars::RhoTheta_bc_comp) { solverChoice.implicit_thermal_diffusion  = false; }
            if (bc_comp == BCVars::RhoKE_bc_comp)    { solverChoice.implicit_ke_diffusion       = false; }
            if (bc_comp >= BCVars::RhoQ1_bc_comp)    { solverChoice.implicit_moisture_diffusion = false; }
        }
    }
    Vector<int> vel_comp_map = {BCVars::xvel_bc, BCVars::yvel_bc};
    Vector<std::string> vel_comp_name = {"xvel", "yvel"};
    for (int icomp(0); icomp < vel_comp_map.size(); ++icomp) {
        int bc_comp = vel_comp_map[icomp];
        bool ext_dir_on_zlo  = (bc_ptr[bc_comp].lo(2) == ERFBCType::ext_dir ||
                                bc_ptr[bc_comp].lo(2) == ERFBCType::ext_dir_prim);
        bool ext_dir_on_zhi  = (bc_ptr[bc_comp].hi(2) == ERFBCType::ext_dir ||
                                bc_ptr[bc_comp].hi(2) == ERFBCType::ext_dir_prim);
        bool foextrap_on_zlo = (bc_ptr[bc_comp].lo(2) == ERFBCType::foextrap);
        bool foextrap_on_zhi = (bc_ptr[bc_comp].hi(2) == ERFBCType::foextrap);
        if ( (!foextrap_on_zlo && !ext_dir_on_zlo && !use_surfacelayer) ||
             (!foextrap_on_zhi && !ext_dir_on_zhi) ) {
            Print() << "WARNING: Selected BCs for " << vel_comp_name[icomp] << " are not supported with implicit diffusion. Turning off implicit diffusion for this component." << "\n";
            solverChoice.implicit_momentum_diffusion  = false;
        }
    }

    // most.stable_functions = qnse must be read by something: the z-low surface layer (its
    // own checks say which of its kernels use it) or an immersed wall law that evaluates the
    // stability functions (erf.if_use_most with erf.if_stability_correction, or the
    // fraction_stress wall form)
    {
        ParmParse pp_sf(pp_prefix);
        std::string stable_functions = "businger_dyer";
        pp_sf.query("most.stable_functions", stable_functions);
        if (stable_functions != "businger_dyer" && stable_functions != "qnse") {
            amrex::Abort(pp_prefix + ".most.stable_functions must be businger_dyer or qnse, not " +
                         stable_functions);
        }
        const bool immersed_wall_law =
            (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
             solverChoice.buildings_type == BuildingsType::ImmersedForcing) &&
            solverChoice.if_use_most &&
            (solverChoice.if_stability_correction || solverChoice.if_fraction_stress);
        // The zlo surface layer reads the unqualified erf.most.* keys when it is the only
        // surface-layer face, or when legacy unqualified inputs are present with several
        // faces (the prefix rule of ERF::make_surface_layers); a side face reads erf.<face>.most.*
        int n_surface_layer_faces = 0;
        for (OrientationIter oit; oit; ++oit) {
            if (phys_bc_type[oit()] == ERF_BC::surface_layer) { ++n_surface_layer_faces; }
        }
        const bool zlo_reads_unqualified =
            phys_bc_type[Orientation::zlo()] == ERF_BC::surface_layer &&
            (n_surface_layer_faces == 1 || has_surface_layer_inputs(pp_prefix));
        // The MRF and YSU schemes carry their own QNSE switch and coefficients for the
        // stable functions of their profile (erf.enable_qnse_stable_functions, erf.qnse_*),
        // which the surface layer does not read: say so when the two choices disagree
        for (int lev = 0; lev <= max_level; ++lev) {
            const auto& tc = solverChoice.turbChoice[lev];
            if (tc.pbl_type != PBLType::MRF && tc.pbl_type != PBLType::YSU) { continue; }
            const bool sl_qnse = (stable_functions == "qnse");
            if (tc.enable_qnse_stable_functions != sl_qnse) {
                amrex::Warning("Level " + std::to_string(lev) + ": erf.enable_qnse_stable_functions = " +
                               (tc.enable_qnse_stable_functions ? "true" : "false") + " (the " +
                               std::string(amrex::getEnumNameString(tc.pbl_type)) +
                               " scheme's stable functions) while " + pp_prefix +
                               ".most.stable_functions = " + stable_functions +
                               " (the surface layer's): the PBL profile and the surface fluxes use "
                               "different stable functions");
            } else if (sl_qnse) {
                const char* keys[4] = {"qnse_am", "qnse_bm", "qnse_ah", "qnse_bh"};
                const Real pbl[4] = {tc.qnse_am, tc.qnse_bm, tc.qnse_ah, tc.qnse_bh};
                Real sl[4] = {Real(2.5), Real(0.2), Real(2.5), Real(0.2)};
                for (int n = 0; n < 4; ++n) {
                    pp_sf.query((std::string("most.") + keys[n]).c_str(), sl[n]);
                    if (sl[n] != pbl[n]) {
                        amrex::Warning("Level " + std::to_string(lev) + ": " + pp_prefix + ".most." + keys[n] +
                                       " = " + std::to_string(sl[n]) + " (surface layer) differs from " +
                                       pp_prefix + "." + keys[n] + " = " + std::to_string(pbl[n]) + " (" +
                                       std::string(amrex::getEnumNameString(tc.pbl_type)) + " scheme)");
                    }
                }
            }
        }
        if (stable_functions == "qnse" && !zlo_reads_unqualified && !immersed_wall_law) {
            amrex::Abort(pp_prefix + ".most.stable_functions = qnse is read by nothing in this run: "
                         "it needs a surface_layer boundary on the low z face that reads the "
                         "unqualified " + pp_prefix + ".most.* inputs (a side face reads " +
                         pp_prefix + ".<face>.most.stable_functions), or an immersed wall law with "
                         "stability functions (erf.if_stability_correction = true, or "
                         "erf.if_wall_form = fraction_stress)");
        }
    }

    configure_sbm_physical_boundaries();

    // NOTE: Gpu:copy is a wrapper to htod_memcpy (GPU) or memcpy (CPU) and is a blocking comm
    Gpu::copy(Gpu::hostToDevice, domain_bcs_type.begin(), domain_bcs_type.end(), domain_bcs_type_d.begin());
}

/**
 * Read vertical Dirichlet boundary data and interpolate it to ERF levels.
 *
 * @param input_file Path to the Dirichlet input profile file
 */
bool ERF::init_Dirichlet_bc_data (const std::string input_file)
{
    // Read the dirichlet_input file
    Print() << "dirichlet_input file location : " << input_file << std::endl;
    std::ifstream input_reader(input_file);
    if (!input_reader.is_open()) {
        amrex::Abort("Error opening the dirichlet_input file.\n");
    }

    Print() << "Successfully opened the dirichlet_input file. Now reading... " << std::endl;
    std::string line;

    // Size of Ninp (number of z points in input file)
    Vector<Real> z_inp_tmp, u_inp_tmp, v_inp_tmp, w_inp_tmp, th_inp_tmp;

    // Top and bot for domain
    const int  klo  = geom[0].Domain().smallEnd()[2];
    const int  khi  = geom[0].Domain().bigEnd()[2];
    const Real zbot = zlevels_stag[0][klo];
    const Real ztop = zlevels_stag[0][khi+1];

    // Flag if theta input
    Real th_init = -Real(300.0);
    bool th_read{false};

    // Add surface
    z_inp_tmp.push_back(zbot); // height above sea level [m]
    u_inp_tmp.push_back(zero);
    v_inp_tmp.push_back(zero);
    w_inp_tmp.push_back(zero);
    th_inp_tmp.push_back(th_init);

    // Read the vertical profile at each given height
    Real z, u, v, w, th;
    while(std::getline(input_reader, line)) {
        std::istringstream iss_z(line);

        Vector<Real> rval_v;
        Real rval;
        while (iss_z >> rval) {
            rval_v.push_back(rval);
        }
        if ((rval_v.size() != 4) && (rval_v.size() != 5)) {
            Abort("Unknown inflow file format!");
        }
        z = rval_v[0];
        u = rval_v[1];
        v = rval_v[2];
        w = rval_v[3];

        // Format without theta
        if (rval_v.size() == 4) {
            if (z == zbot) {
                u_inp_tmp[0] = u;
                v_inp_tmp[0] = v;
                w_inp_tmp[0] = w;
            } else {
                AMREX_ALWAYS_ASSERT(z > z_inp_tmp[z_inp_tmp.size()-1]); // sounding is increasing in height
                z_inp_tmp.push_back(z);
                u_inp_tmp.push_back(u);
                v_inp_tmp.push_back(v);
                w_inp_tmp.push_back(w);
                if (z >= ztop) break;
            }
        } else if (rval_v.size() == 5) {
            th_read = true;
            th = rval_v[4];
            if (z == zbot) {
                u_inp_tmp[0]  = u;
                v_inp_tmp[0]  = v;
                w_inp_tmp[0]  = w;
                th_inp_tmp[0] = th;
            } else {
                AMREX_ALWAYS_ASSERT(z > z_inp_tmp[z_inp_tmp.size()-1]); // sounding is increasing in height
                z_inp_tmp.push_back(z);
                u_inp_tmp.push_back(u);
                v_inp_tmp.push_back(v);
                w_inp_tmp.push_back(w);
                th_inp_tmp.push_back(th);
                if (z >= ztop) break;
            }
        } else {
            Abort("Unknown inflow file format!");
        }
    }

    // Ensure we set a reasonable theta surface
    if (th_read) {
        if (th_inp_tmp[0] == th_init) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE((th_inp_tmp.size() > 2) && (z_inp_tmp.size() > 2),
                "Need at least 3 theta profile points to extrapolate surface theta");
            Real slope = (th_inp_tmp[2] - th_inp_tmp[1]) / (z_inp_tmp[2] - z_inp_tmp[1]);
            Real dz    = z_inp_tmp[0] - z_inp_tmp[1];
            th_inp_tmp[0] = slope * dz + th_inp_tmp[1];
        }
    }

    amrex::Print() << "Successfully read and interpolated the dirichlet_input file..." << std::endl;
    input_reader.close();

    for (int lev = 0; lev <= max_level; lev++) {

        const int Nz  = geom[lev].Domain().size()[2];

        // Size of Nz (domain grid)
        Vector<Real> zcc_inp(Nz  );
        Vector<Real> znd_inp(Nz+1);
        Vector<Real> u_inp(Nz  ); xvel_bc_data[lev].resize(Nz  ,zero);
        Vector<Real> v_inp(Nz  ); yvel_bc_data[lev].resize(Nz  ,zero);
        Vector<Real> w_inp(Nz+1); zvel_bc_data[lev].resize(Nz+1,zero);
        Vector<Real> th_inp;
        if (th_read) {
            th_inp.resize(Nz);
            th_bc_data[lev].resize(Nz, zero);
        }

        // At this point, we have an input from zbot up to
        // z_inp_tmp[N-1] >= ztop. Now, interpolate to grid level 0 heights
        const int Ninp = z_inp_tmp.size();
        for (int k(0); k<Nz; ++k) {
            zcc_inp[k] = myhalf * (zlevels_stag[lev][k] + zlevels_stag[lev][k+1]);
            znd_inp[k] = zlevels_stag[lev][k];
            u_inp[k]   = interpolate_1d(z_inp_tmp.dataPtr(), u_inp_tmp.dataPtr(), zcc_inp[k], Ninp);
            v_inp[k]   = interpolate_1d(z_inp_tmp.dataPtr(), v_inp_tmp.dataPtr(), zcc_inp[k], Ninp);
            w_inp[k]   = interpolate_1d(z_inp_tmp.dataPtr(), w_inp_tmp.dataPtr(), znd_inp[k], Ninp);
            if (th_read) {
                th_inp[k] = interpolate_1d(z_inp_tmp.dataPtr(), th_inp_tmp.dataPtr(), zcc_inp[k], Ninp);
            }
        }
        znd_inp[Nz] = ztop;
        w_inp[Nz]   = interpolate_1d(z_inp_tmp.dataPtr(), w_inp_tmp.dataPtr(), ztop, Ninp);

        // Copy host data to the device
        Gpu::copy(Gpu::hostToDevice, u_inp.begin(), u_inp.end(), xvel_bc_data[lev].begin());
        Gpu::copy(Gpu::hostToDevice, v_inp.begin(), v_inp.end(), yvel_bc_data[lev].begin());
        Gpu::copy(Gpu::hostToDevice, w_inp.begin(), w_inp.end(), zvel_bc_data[lev].begin());
        if (th_read) {
           Gpu::copy(Gpu::hostToDevice, th_inp.begin(), th_inp.end(), th_bc_data[lev].begin());
        }

        // NOTE: These device vectors are passed to the PhysBC constructors when that
        //       class is instantiated in ERF_MakeNewArrays.cpp.
    } // lev
    return th_read;
}

/**
 * Build the terrain-following inflow profile of face `ori`.
 *
 * <face>.inflow_profile = log_law tabulates the neutral log law of
 * inflow_log_law.* (speed, height, direction, z0, max_speed, tke_zscale; z0
 * defaults to erf.most.z0); <face>.inflow_profile = file reads
 * <face>.inflow_profile_file in the layout of kynema-sgf's TabulatedProfile.
 * Heights are above the local ground: every boundary cell takes the profile at
 * its own height above the terrain beneath it.
 */
void
ERF::init_inflow_profile (const std::string& bcid, Orientation ori,
                          const std::string& kind, ParmParse& pp)
{
    if (ori.coordDir() == 2) {
        Abort(bcid + ".inflow_profile is only allowed on the lateral faces");
    }
    if (input_bndry_planes) {
        Abort(bcid + ".inflow_profile cannot be combined with erf.input_bndry_planes");
    }

    InflowProfile& prof = m_inflow_profiles[ori];
    if (kind == "log_law") {
        InflowLogLaw ll;
        ParmParse pp_ll("inflow_log_law");
        pp_ll.get("speed", ll.speed);
        pp_ll.queryAdd("height", ll.height);
        pp_ll.queryAdd("direction", ll.direction);
        ParmParse pp_erf("erf");
        pp_erf.query("most.z0", ll.z0);
        pp_ll.queryAdd("z0", ll.z0);
        pp_ll.queryAdd("max_speed", ll.max_speed);
        pp_ll.queryAdd("tke_zscale", ll.tke_zscale);
        ll.Cmu0 = solverChoice.turbChoice[0].Cmu0;
        const Real ztop = geom[0].ProbHi(2) - geom[0].ProbLo(2);
        const std::string err = make_log_law_inflow_profile(ll, ztop, prof);
        if (!err.empty()) {
            Abort(bcid + ".inflow_profile = log_law: " + err);
        }
    } else if (kind == "file") {
        std::string fname;
        pp.get("inflow_profile_file", fname);
        read_inflow_profile_file(fname, prof);
    } else {
        Abort(bcid + ".inflow_profile must be log_law or file, not '" + kind + "'");
    }
    prof.copy_to_device();

    Print() << bcid << ": terrain-following inflow profile from " << prof.source
            << " (" << prof.z.size() << " heights, u v"
            << (prof.has_theta ? " T" : "") << (prof.has_tke ? " tke" : "") << ")" << std::endl;

    // The inflow is applied above the local ground; an input sounding read at
    // physical heights starts the interior out of step with it over terrain
    if (restart_chkfile.empty() &&
        solverChoice.init_type == InitType::Input_Sounding &&
        SolverChoice::mesh_type == MeshType::VariableDz)
    {
        if (!input_sounding_data.wind_above_ground) {
            Warning(bcid + ".inflow_profile applies the wind above the local ground, but the input sounding "
                    "starts the interior at physical heights; set erf.input_sounding_wind_above_ground = true "
                    "to start it the same way");
        }
        if (prof.has_theta && !input_sounding_data.theta_above_ground) {
            Warning(bcid + ".inflow_profile applies T above the local ground, but the input sounding "
                    "starts theta at physical heights; set erf.input_sounding_theta_above_ground = true "
                    "to start it the same way");
        }
    }
}

/**
 * Whether a face is a lateral inflow face of a run with a pseudo-incompressible level that
 * gives a primitive theta (<face>.theta, or a theta dirichlet_file read as primitive) and no
 * inflow profile.  Its ghost density is then (rho theta)_interior / theta_in on the
 * pseudo-incompressible levels.
 *
 * @param[in] ori face
 * @return 0 if not, 1 for an inflow face, 2 for an inflow_outflow face
 */
int
ERF::pi_theta_inflow_face (const Orientation& ori) const
{
    bool any_pi = false;
    for (int lev = 0; lev <= max_level; ++lev) {
        any_pi = any_pi || (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible);
    }
    if (!any_pi || ori.coordDir() == 2 || m_inflow_profiles[ori].active) { return 0; }
    const bool inflow  = (phys_bc_type[ori] == ERF_BC::inflow);
    const bool inf_out = (phys_bc_type[ori] == ERF_BC::inflow_outflow);
    if (!inflow && !inf_out) { return 0; }
    const bool theta_key  = (m_bc_prim_given[BCVars::RhoTheta_bc_comp][ori] != 0);
    const bool theta_file = (m_th_file_face[ori] == 2);
    if (!theta_key && !theta_file) { return 0; }
    return inflow ? 1 : 2;
}
