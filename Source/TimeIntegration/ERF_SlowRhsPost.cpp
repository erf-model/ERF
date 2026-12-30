#include <AMReX.H>
#include <ERF_SrcHeaders.H>
#include <ERF_TI_slow_headers.H>
#include <ERF_SurfaceLayer.H>
#include <ERF_ShocDriver.H>
#include <ERF_EBAdvection.H>
#include <ERF_EBRedistribute.H>
#include "Diffusion/ERF_CloudChamberWallFlux.H"
#include "Diffusion/ERF_TurbKESources.H"
#include "Prob/ERF_CloudChamberBudget.H"
#include "ERF_SBMOwnership.H"
#include "ERF_SBMStageOwnership.H"
#include "ERF_SBMStateManager.H"
#include "ERF_SBMTransport.H"
#include "AuxiliaryState/ERF_AuxiliaryInertTracer.H"
#include "MoistureTags/ERF_MoistureTagAdvection.H"

using namespace amrex;

namespace {

// Map a level's host integrator onto an auxiliary stage recipe; any integrator of an anelastic or
// pseudo-incompressible level without a recipe aborts instead of borrowing another one's.
erf_auxiliary::HostIntegrator
auxiliary_host_integrator (const SolverChoice& solverChoice, const int level)
{
    if (solverChoice.compressibility_type[level] == CompressibilityType::FullyCompressible) {
        return erf_auxiliary::HostIntegrator::CompressibleRK3;
    }
    if (solverChoice.timestepping_type[level] == TimesteppingType::RK2) {
        return erf_auxiliary::HostIntegrator::AnelasticHeun;
    }
    if (solverChoice.timestepping_type[level] == TimesteppingType::MidPoint) {
        return erf_auxiliary::HostIntegrator::AnelasticMidPoint;
    }
    amrex::Abort("Auxiliary transport has no stage recipe for the anelastic integrator at level " +
                 std::to_string(level));
    return erf_auxiliary::HostIntegrator::AnelasticHeun;
}

} // namespace

/**
 * Function for computing the slow RHS for the evolution equations for the scalars other than density or potential temperature
 *
 * @param[in   ] evel level of resolution
 * @param[in   ] finest_level finest level of resolution
 * @param[in   ] nrk   which RK stage
 * @param[in   ] dt    slow time step
 * @param[  out] S_rhs RHS computed here
 * @param[in   ] S_old solution at start of time step
 * @param[in   ] S_new solution at end of current RK stage
 * @param[in   ] S_data current solution
 * @param[in   ] S_prim primitive variables (i.e. conserved variables divided by density)
 * @param[in   ] avg_xmom
 * @param[in   ] avg_ymom
 * @param[in   ] avg_zmom
 * @param[in   ] upw_dir upwind direction used by erf_slow_rhs_pre in this stage, on a
 *                       pseudo-incompressible level (nullptr otherwise: the mass flux picks it)
 * @param[in   ] xvel x-component of velocity
 * @param[in   ] yvel y-component of velocity
 * @param[in   ] zvel z-component of velocity
 * @param[in   ] source source terms for conserved variables
 * @param[in   ] terrain_blank immersed forcing mask
 * @param[in   ] SmnSmn strain rate magnitude
 * @param[in   ] eddyDiffs diffusion coefficients for LES turbulence models
 * @param[in   ] Hfx3 heat flux in z-dir
 * @param[in   ] Diss dissipation of turbulent kinetic energy
 * @param[in   ] Tau13 rho<u'w'>, carrying the surface-layer stress on the zlo face
 * @param[in   ] Tau23 rho<v'w'>, carrying the surface-layer stress on the zlo face
 * @param[in   ] geom   Container for geometric information
 * @param[in   ] solverChoice  Container for solver parameters
 * @param[in   ] SurfLayer  Pointer to SurfaceLayer class for Monin-Obukhov Similarity Theory boundary condition
 * @param[in   ] domain_bcs_type_d device vector for domain boundary conditions
 * @param[in   ] z_phys_nd height coordinate at nodes
 * @param[in   ] ax area fractions on x-faces
 * @param[in   ] ay area fractions on y-faces
 * @param[in   ] az area fractions on z-faces
 * @param[in   ] detJ     Jacobian of the metric transformation at start of time step (= 1 if use_terrain is false)
 * @param[in   ] detJ_new Jacobian of the metric transformation at new RK stage time (= 1 if use_terrain is false)
 * @param[in   ] mapfac map factors
 * @param[in   ] physbnd_mask EB only: mask of the physical-boundary ghost cells of the cell-centered variables
 * @param[inout] fr_as_crse YAFluxRegister at level l at level l   / l+1 interface
 * @param[inout] fr_as_fine YAFluxRegister at level l at level l-1 / l   interface
 */

void erf_slow_rhs_post (int level, int finest_level,
                        int nrk,
                        double step_old_time,
                        double input_time,
                        double target_time,
                        double dt_d,
                        int n_qstate,
                        Vector<MultiFab>& S_rhs,
                        Vector<MultiFab>& S_old,
                        Vector<MultiFab>& S_new,
                        Vector<MultiFab>& S_data,
                        const MultiFab& S_prim,
                              MultiFab& avg_xmom,
                              MultiFab& avg_ymom,
                              MultiFab& avg_zmom,
                        const Array<const MultiFab*,AMREX_SPACEDIM>& upw_dir,
                        const MultiFab& xvel,
                        const MultiFab& yvel,
                        const MultiFab& zvel,
                        const MultiFab& source,
                              MultiFab* terrain_blank,
                              MultiFab* terrain_blank_xface,
                              MultiFab* terrain_blank_yface,
                              MultiFab* terrain_blank_zface,
                        const MultiFab* SmnSmn,
                        const MultiFab* eddyDiffs,
                        MultiFab* Hfx1, MultiFab* Hfx2, MultiFab* Hfx3,
                        MultiFab* Q1fx1, MultiFab* Q1fx2,
                        MultiFab* Q1fx3, MultiFab* Q2fx3,
                        MultiFab* Diss,
                        MultiFab* Tau13, MultiFab* Tau23,
                        const Geometry geom,
                        const SolverChoice& solverChoice,
                        const Vector<std::unique_ptr<SurfaceLayer>>& SurfLayer,
                        const Gpu::DeviceVector<BCRec>& domain_bcs_type_d,
                        const Vector<BCRec>& domain_bcs_type_h,
                        std::unique_ptr<MultiFab>& z_phys_nd,
                        std::unique_ptr<MultiFab>& z_phys_cc,
                        std::unique_ptr<MultiFab>& ax,
                        std::unique_ptr<MultiFab>& ay,
                        std::unique_ptr<MultiFab>& az,
                        std::unique_ptr<MultiFab>& detJ,
                        MultiFab* detJ_new,
                        Gpu::DeviceVector<Real>& stretched_dz_d,
                        Vector<std::unique_ptr<MultiFab>>& mapfac,
                        const eb_& ebfact,
                        const iMultiFab& physbnd_mask,
                        ShocDriver* native_shoc_lev,
                        YAFluxRegister* fr_as_crse,
                        YAFluxRegister* fr_as_fine,
                        std::unique_ptr<ReadBndryPlanes>& m_r2d,
                        const MultiFab* cloud_chamber_base_state,
                        const erf_cloud_chamber::Config* cloud_chamber_config,
                        CloudChamberBudget* cloud_budget,
                        erf_auxiliary::AuxiliaryInertTracer* auxiliary_inert_tracer,
                        erf_sbm::SBMStateManager* sbm_state_manager,
                        erf_sbm::SBMTransport* sbm_transport,
                        const MultiFab* ib_wall_face33,
                        const MultiFab* ib_wall_ktarget,
                        const MultiFab* ib_wall_qfx,
                        const erf_sbm::SBMAMRStageParent* sbm_parent_stage)
{
    BL_PROFILE_REGION("erf_slow_rhs_post()");

    Real dt = static_cast<Real>(dt_d);

    const bool sbm_active = solverChoice.moisture_type == MoistureType::SBM;

    const BCRec* bc_ptr_d = domain_bcs_type_d.data();
    const BCRec* bc_ptr_h = domain_bcs_type_h.data();

    AdvChoice  ac = solverChoice.advChoice;
    DiffChoice dc = solverChoice.diffChoice;
    TurbChoice tc = solverChoice.turbChoice[level];

    const MultiFab*  t_mean_mf = nullptr;
    if (SurfLayer[Orientation(Direction::z, Orientation::low)]) { t_mean_mf = SurfLayer[Orientation(Direction::z, Orientation::low)]->get_mac_avg(level,3); }

    const bool l_use_terrain      = (solverChoice.mesh_type != MeshType::ConstantDz);
    const bool l_moving_terrain   = (solverChoice.terrain_type == TerrainType::MovingFittedMesh);
    if (l_moving_terrain) AMREX_ALWAYS_ASSERT(l_use_terrain);

    const bool l_anelastic     = solverChoice.compressibility_type[level] != CompressibilityType::FullyCompressible;
    const bool l_anelastic_rk2 = (solverChoice.timestepping_type[level] == TimesteppingType::RK2);

    // Add to the flux registers only in the stages whose fluxes the step's update applies,
    // weighted as in that update (RefluxStageWeight)
    const bool l_reflux    = IsRefluxStage(solverChoice, level, finest_level, nrk);
    const Real l_reflux_dt = RefluxStageWeight(solverChoice, level, finest_level, nrk) * dt;

    const bool l_use_KE         = ( tc.use_tke );
    const bool l_need_SmnSmn    = ( tc.les_type  == LESType::Deardorff ||
                                    tc.rans_type == RANSType::kEqn );
    // k-eqn RANS with a Dirichlet wall value: SurfaceLayer::update_fluxes
    // writes AL01 Eq. 16 into the first cell of S_old at the start of the
    // step; keep that value through every RK stage.
    const bool l_dirichlet_k    = ( tc.rans_type == RANSType::kEqn && tc.dirichlet_k &&
                                    (SurfLayer[Orientation(Direction::z, Orientation::low)] != nullptr) );
    // Implicit TKE dissipation: eps = c * (rho k)_new with c = diss_old / (rho k)_old,
    // i.e. Cmu0^3 sqrt(k_old) / L; the source skips the explicit sink and the
    // update divides by (1 + dt c).
    const bool l_implicit_diss  = ( tc.use_keqn && tc.implicit_tke_dissipation );
    const bool l_advect_KE      = ( tc.use_tke && tc.advect_tke );
    const bool l_use_diff       = ((dc.molec_diff_type != MolecDiffType::None) ||
                                   (tc.les_type        !=       LESType::None) ||
                                   (tc.rans_type       !=      RANSType::None) ||
                                   (tc.pbl_type        !=       PBLType::None) );
    const bool l_use_turb       = tc.use_kturb;
    const bool l_rotate         = (solverChoice.use_rotate_surface_flux);
    const bool l_do_scalar      = (solverChoice.transport_scalar);
    const bool l_use_eb         = (solverChoice.terrain_type == TerrainType::EB);

    auto any_SurfLayer = [&SurfLayer_ = SurfLayer]() -> bool {
        for (auto it = SurfLayer_.begin(); it != SurfLayer_.end(); it++)
        {
            if (*it != nullptr) { return true; }
        }
        return false;
    };

    amrex::ignore_unused(m_r2d);

    const Box& domain = geom.Domain();

    bool l_apply_surface_layer_fluxes_in_diffusion = any_SurfLayer();
    if (tc.uses_native_shoc()) {
        AMREX_ALWAYS_ASSERT(native_shoc_lev != nullptr);
        l_apply_surface_layer_fluxes_in_diffusion = false;
    } else if (tc.pbl_owns_vertical_mixing()) {
        l_apply_surface_layer_fluxes_in_diffusion = false;
    }

    const GpuArray<Real, AMREX_SPACEDIM> dxInv = geom.InvCellSizeArray();
    const Real* dx = geom.CellSize();

    // *************************************************************************
    // Set gravity as a vector
    // *************************************************************************
    const    Array<Real,AMREX_SPACEDIM> grav{zero, zero, -solverChoice.gravity};
    const GpuArray<Real,AMREX_SPACEDIM> grav_gpu{grav[0], grav[1], grav[2]};

    // *************************************************************************
    // Pre-computed quantities
    // *************************************************************************
    int nvars                     = S_data[IntVars::cons].nComp();

    // The Q layout includes particle projections; only host-owned runs are transported.
    const int n_qstate_total      = nvars - RhoQ1_comp;

    // Moisture tags (erf.moisture_tags), advected with their water species' fluxes
    const MoistureTagLayout& tag_layout = solverChoice.moisture_tag_layout;
    const bool l_moisture_tags = tag_layout.active() && solverChoice.moisture_type != MoistureType::None;

    const BoxArray& ba            = S_data[IntVars::cons].boxArray();
    const DistributionMapping& dm = S_data[IntVars::cons].DistributionMap();
    const bool use_physical_chamber_wall_flux =
        cloud_chamber_config != nullptr && cloud_chamber_base_state != nullptr &&
        cloud_chamber_config->physical_initialization;
    const erf_wall_thermodynamics::Boundary chamber_walls =
        use_physical_chamber_wall_flux ? cloud_chamber_config->transport_boundary() :
                                         erf_wall_thermodynamics::Boundary{};
    const auto chamber_bands = use_physical_chamber_wall_flux ? cloud_chamber_config->temperature_band_views() :
                                        erf_wall_thermodynamics::SidewallBandViews{};

    // Whether the first pass of the main loop below is tiled (see the note there). On GPU
    // it runs one box per iteration and writes the diffusive fluxes into dflux_x/y/z, as
    // before the loop was split.
    const bool l_budget_fluxes = (cloud_budget && l_use_diff && n_qstate > 0);
    const bool l_tile_post     = TilingIfNotGPU() && !l_use_eb &&
                                 !use_physical_chamber_wall_flux && !l_budget_fluxes;

    // The physical chamber needs one persistent component for each moist state even when
    // budgets are disabled: qv and qc are corrected and retained independently.  All other
    // configurations retain ERF's established one-component reusable diffusion storage.
    const int n_flux_components = use_physical_chamber_wall_flux ?
        std::max(1, n_qstate_total) : 1;

    // A tiled first pass builds each tile's diffusive fluxes in FABs of its own, so the
    // box-wide flux MultiFabs are needed only when it is not tiled
    std::unique_ptr<MultiFab> dflux_x;
    std::unique_ptr<MultiFab> dflux_y;
    std::unique_ptr<MultiFab> dflux_z;

    if (l_use_diff && !l_tile_post) {
        IntVect ng(0,0,1);
        dflux_x = std::make_unique<MultiFab>(convert(ba,IntVect(1,0,0)), dm, n_flux_components, ng);
        dflux_y = std::make_unique<MultiFab>(convert(ba,IntVect(0,1,0)), dm, n_flux_components, ng);
        dflux_z = std::make_unique<MultiFab>(convert(ba,IntVect(0,0,1)), dm, n_flux_components, 0);
        // Every physical wall override reads the old face flux before
        // replacing it; make that read deterministic regardless of budget
        // diagnostics.
        if (use_physical_chamber_wall_flux) {
            dflux_x->setVal(0.0);
            dflux_y->setVal(0.0);
            dflux_z->setVal(0.0);
        }
    } else {
        dflux_x = nullptr;
        dflux_y = nullptr;
        dflux_z = nullptr;
    }

    // Valid vars
    Vector<int> is_valid_slow_var; is_valid_slow_var.resize(RhoQ1_comp+1,0);
    if (l_use_KE)    { is_valid_slow_var[    RhoKE_comp] = 1; }
    if (l_do_scalar) { is_valid_slow_var[RhoScalar_comp] = 1; }
    if (solverChoice.moisture_type != MoistureType::None) {
         is_valid_slow_var[RhoQ1_comp] = 1;
    }

    // *************************************************************************
    // Calculate cell-centered eddy viscosity & diffusivities
    //
    // Notes -- we fill all the data in ghost cells before calling this so
    //    that we can fill the eddy viscosity in the ghost regions and
    //    not have to call a boundary filler on this data itself
    //
    // LES - updates both horizontal and vertical eddy viscosityS_tmp components
    // PBL - only updates vertical eddy viscosity components so horizontal
    //       components come from the LES model or are left as zero.
    // *************************************************************************

    // Anelastic and pseudo-incompressible: the slow scalars are advected with the momenta (EB)AdvectionSrcForRho set in
    // erf_slow_rhs_pre from the start of this stage (ax rho_u / mf_uy, ay rho_v / mf_vx,
    // az Omega / (mf_mx mf_my); with EB the area fractions are applied to the fluxes instead),
    // the same faces that advect theta.  These momenta are already projected, by the previous
    // stage or step.

    // M2 proof consumer: run after the stage carrier is final and before the
    // caller copies S_data over S_new, preserving the predictor density view.
    if (auxiliary_inert_tracer != nullptr) {
        const auto method = auxiliary_host_integrator(solverChoice, level);
        auxiliary_inert_tracer->advance_stage(
            level, method, nrk, step_old_time, input_time, target_time, dt_d,
            S_old[IntVars::cons], S_new[IntVars::cons], S_data[IntVars::cons],
            avg_xmom, avg_ymom, avg_zmom, solverChoice.advChoice, geom);
    }

    // M3 advances the authoritative spectrum after the host carrier has been
    // finalized and before the caller commits this stage's S_data into S_new.
    // The compact qc/qr lanes are refreshed as a projection of the accepted
    // spectrum at the same semantic target time.
    if (sbm_active) {
        AMREX_ALWAYS_ASSERT(sbm_state_manager != nullptr && sbm_transport != nullptr);
        if (solverChoice.sbm_test_donor_cfl_fault) {
            // Force an outgoing-demand violation at the production donor CFL gate.
            avg_xmom.setVal(Real(1.0e8));
        }
        const auto method = auxiliary_host_integrator(solverChoice, level);
        const MultiFab& stage_cons_anchor = S_old[IntVars::cons];
        const MultiFab& stage_cons_input = S_new[IntVars::cons];
        MultiFab& stage_cons_target = S_data[IntVars::cons];
        erf_sbm::SBMStageMixingInputs sbm_mixing_inputs;
        const erf_sbm::SBMStageMixingInputs* sbm_mixing = nullptr;
        if (sbm_transport->mixes_particles()) {
            sbm_mixing_inputs = erf_sbm::make_stage_mixing_inputs(
                *sbm_transport, eddyDiffs, mapfac, ax.get(), ay.get(),
                stretched_dz_d.data(), z_phys_nd.get(), z_phys_cc.get());
            sbm_mixing = &sbm_mixing_inputs;
        }
        sbm_transport->advance_stage_from_host(
            level, method, nrk, step_old_time, input_time, target_time, dt_d,
            *sbm_state_manager, stage_cons_anchor, stage_cons_input,
            stage_cons_target, avg_xmom, avg_ymom, avg_zmom, geom,
            solverChoice.moisture_indices.qc, solverChoice.moisture_indices.qr,
            sbm_parent_stage, sbm_mixing);
    }

    // *************************************************************************
    // Define updates and fluxes in the current RK stage
    //
    // This is done in two passes.  The first computes the RHS of the slow variables and
    // their update into S_data; its advection, diffusion and PBL source routines read S_new
    // with stencils that reach outside the tile they are given (AddTurbKESources, for
    // instance, forms a vertical theta_v gradient from k-1 and k+1).  The second copies
    // S_data into S_new.  The copy may not start before every tile has done its reads, so
    // the two are separate loops, each in its own parallel region.
    //
    // The first pass is tiled with TileNoZ, and each tile builds its diffusive face fluxes in
    // FABs of its own, as it does its advective fluxes.  The face fluxes cannot be shared
    // between tiles: dflux_x/y/z hold one component that every species reuses in turn, the
    // diffusion scales its vertical fluxes in place, and the immersed wall law corrects the
    // z-face fluxes and the Q1fx3/Q2fx3 diagnostics in place.  TileNoZ keeps each column in
    // one tile, so no z face, of the fluxes or of those diagnostics, is shared either.
    //
    // The diffusive fluxes stay in dflux_x/y/z, and the first pass one tile per box, where
    // they are used across the box: with the physical cloud-chamber wall correction, which
    // corrects the face fluxes in place, and with the cloud budget, which reads them after
    // the loop.  EB keeps one tile per box as well, and so does a GPU run (TilingIfNotGPU),
    // which then also writes its fluxes into dflux_x/y/z.  dflux_x/y/z are allocated only
    // for these untiled cases (l_tile_post, set above).
    // *************************************************************************
    const IntVect post_tile_size = l_tile_post ? TileNoZ() : IntVect::TheZeroVector();

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
      std::array<FArrayBox,AMREX_SPACEDIM> flux;
      std::array<FArrayBox,AMREX_SPACEDIM> diff_flux;
      // The advective face fluxes of the tagged water species, from which the moisture
      // tags' fluxes are made (ERF_MoistureTagAdvection.H)
      std::array<FArrayBox,AMREX_SPACEDIM> tag_parent_flux;

      int start_comp;
      int   num_comp;

      bool already_on_centroids = false;

      for (MFIter mfi(S_data[IntVars::cons],post_tile_size); mfi.isValid(); ++mfi)
      {
        Box tbx  = mfi.tilebox();

        // *************************************************************************
        // Define flux arrays for use in advection
        //
        // Every flux is written before the divergence reads it, so without EB the arrays need
        // zeroing only when they go to the flux registers, which also read the components that
        // are not advected.
        // *************************************************************************
        const bool l_zero_flux = l_reflux || l_use_eb;
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            if (!l_use_eb) {
                flux[dir].resize(surroundingNodes(tbx,dir),nvars,The_Async_Arena());
            } else {
                flux[dir].resize(surroundingNodes(tbx,dir).grow(1),nvars,The_Async_Arena());
            }
            if (l_zero_flux) { flux[dir].setVal<RunOn::Device>(0); }
        }
        const GpuArray<const Array4<Real>, AMREX_SPACEDIM>
            flx_arr{{AMREX_D_DECL(flux[0].array(), flux[1].array(), flux[2].array())}};

        GpuArray<Array4<Real>, AMREX_SPACEDIM> tag_parent_flx_arr{};
        if (l_moisture_tags) {
            for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                tag_parent_flux[dir].resize(surroundingNodes(tbx,dir), tag_layout.n_species, The_Async_Arena());
                tag_parent_flx_arr[dir] = tag_parent_flux[dir].array();
            }
        }

        // In the stage whose fluxes are refluxed, the diffusion adds its face fluxes to flux[]
        // too, so that the flux registers see the diffusive as well as the advective transport
        // (EB diffusion does not do this).  Nothing is counted twice: flux[] holds the faces of
        // tbx alone and is zeroed above for each box, and the registers take each coarse/fine
        // face once, from the box holding the cell on its coarse side (CrseAdd) or on its fine
        // side (FineAdd), tiled or not.
        const ScalarDiffusionRefluxViews* l_reflux_diffusion = (l_reflux && !l_use_eb) ? &flx_arr : nullptr;

        // *************************************************************************
        // Define Array4's
        // *************************************************************************
        const Array4<const Real> & old_cons   = S_old[IntVars::cons].array(mfi);
        const Array4<      Real> & cell_rhs   = S_rhs[IntVars::cons].array(mfi);

        // Read only in this pass (const, so the compiler checks it); the second pass writes it
        const Array4<const Real> & new_cons  = S_new[IntVars::cons].const_array(mfi);

        const Array4<      Real> & cur_cons  = S_data[IntVars::cons].array(mfi);
        const Array4<const Real> & cur_prim  = S_prim.array(mfi);

        Array4<Real> avg_xmom_arr = avg_xmom.array(mfi);
        Array4<Real> avg_ymom_arr = avg_ymom.array(mfi);
        Array4<Real> avg_zmom_arr = avg_zmom.array(mfi);
        // Pseudo-incompressible: the upwind side is the one the projection picked
        const Array4<const Real> upw_x_arr = upw_dir[0] ? upw_dir[0]->const_array(mfi) : avg_xmom.const_array(mfi);
        const Array4<const Real> upw_y_arr = upw_dir[1] ? upw_dir[1]->const_array(mfi) : avg_ymom.const_array(mfi);
        const Array4<const Real> upw_z_arr = upw_dir[2] ? upw_dir[2]->const_array(mfi) : avg_zmom.const_array(mfi);

        const Array4<const Real> & u = xvel.array(mfi);
        const Array4<const Real> & v = yvel.array(mfi);
        const Array4<const Real> & w = zvel.array(mfi);

        const Array4<const Real>& z_nd         = z_phys_nd->const_array(mfi);
        const Array4<const Real>& z_cc         = z_phys_cc->const_array(mfi);
        const Array4<const Real>& detJ_new_arr = l_moving_terrain ? detJ_new->const_array(mfi)    : Array4<const Real>{};

        // Map factors
        const Array4<const Real>& mf_mx = mapfac[MapFacType::m_x]->const_array(mfi);
        const Array4<const Real>& mf_ux = mapfac[MapFacType::u_x]->const_array(mfi);
        const Array4<const Real>& mf_vx = mapfac[MapFacType::v_x]->const_array(mfi);
        const Array4<const Real>& mf_my = mapfac[MapFacType::m_y]->const_array(mfi);
        const Array4<const Real>& mf_uy = mapfac[MapFacType::u_y]->const_array(mfi);
        const Array4<const Real>& mf_vy = mapfac[MapFacType::v_y]->const_array(mfi);

        // SmnSmn for KE src with Deardorff or k-eqn RANS
        const Array4<const Real>& SmnSmn_a = l_need_SmnSmn ? SmnSmn->const_array(mfi) : Array4<const Real>{};

        // **************************************************************************
        // Here we fill the "current" data with "new" data because that is the result of the previous RK stage
        // **************************************************************************
        const bool copy_sbm_active = sbm_active;
        const int copy_sbm_qc = solverChoice.moisture_indices.qc;
        const int copy_sbm_qr = solverChoice.moisture_indices.qr;

        // The update below (rhs_post_8) overwrites every transported component without reading
        // it, so those need no copy.  The exceptions, which copy every slow component, are the
        // second stage of anelastic RK2, which reads the first stage's state from cur_cons,
        // SBM, which updates only some of the moisture components, and EB.
        const bool l_copy_all_slow = l_use_eb || sbm_active ||
                                     (l_anelastic && l_anelastic_rk2 && (nrk == 1));
        auto needs_copy = [&] (int n) -> bool {
            if (l_copy_all_slow || !dc.host_transports(n)) { return true; }
            const int ivar = (n >= RhoQ1_comp) ? RhoQ1_comp : ((n >= RhoScalar_comp) ? RhoScalar_comp : n);
            return !is_valid_slow_var[ivar];
        };

        // **************************************************************************
        // Note that here we do copy only the "slow" variables, not (rho) or (rho theta)
        // **************************************************************************
        for (int copy_lo = RhoKE_comp; copy_lo < nvars; ) {
            if (!needs_copy(copy_lo)) { ++copy_lo; continue; }
            int copy_hi = copy_lo + 1;
            while (copy_hi < nvars && needs_copy(copy_hi)) { ++copy_hi; }
            ParallelFor(tbx, copy_hi - copy_lo,
            [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn) {
                erf_sbm::copy_host_slow_component(
                    cur_cons, new_cons, i, j, k, copy_lo + nn, copy_sbm_active,
                    copy_sbm_qc, copy_sbm_qr);
            });
            copy_lo = copy_hi;
        }

        // **************************************************************************
        // Define updates in the RHS of continuity, temperature, and scalar equations
        // **************************************************************************
        bool l_eb_terrain_cc = false; // EB terrain on cell-centered grid
        Array4<const int> mask_arr{};
        Array4<const EBCellFlag> cfg_arr{};
        Array4<const Real> ax_arr{};
        Array4<const Real> ay_arr{};
        Array4<const Real> az_arr{};
        Array4<const Real> fcx_arr{};
        Array4<const Real> fcy_arr{};
        Array4<const Real> fcz_arr{};
        Array4<const Real> detJ_arr{};
        Array4<const Real> barea_arr{};
        Array4<const Real> bcent_arr{};

        if (l_use_eb) {
            EBFArrayBoxFactory const& ebfact_cc = *(ebfact.get_const_factory());
            EBCellFlagFab const& cfg = ebfact_cc.getMultiEBCellFlagFab()[mfi];
            cfg_arr  = cfg.const_array();
            if (cfg.getType(tbx) == FabType::singlevalued) {
                l_eb_terrain_cc = true;
                ax_arr   = ebfact_cc.getAreaFrac()[0]->const_array(mfi);
                ay_arr   = ebfact_cc.getAreaFrac()[1]->const_array(mfi);
                az_arr   = ebfact_cc.getAreaFrac()[2]->const_array(mfi);
                fcx_arr  = ebfact_cc.getFaceCent()[0]->const_array(mfi);
                fcy_arr  = ebfact_cc.getFaceCent()[1]->const_array(mfi);
                fcz_arr  = ebfact_cc.getFaceCent()[2]->const_array(mfi);
                detJ_arr = ebfact_cc.getVolFrac().const_array(mfi);
                mask_arr = physbnd_mask.const_array(mfi);
                barea_arr = ebfact_cc.getBndryArea().const_array(mfi);
                bcent_arr = ebfact_cc.getBndryCent().const_array(mfi);
            } else {
                ax_arr   = ax->const_array(mfi);
                ay_arr   = ay->const_array(mfi);
                az_arr   = az->const_array(mfi);
                detJ_arr = detJ->const_array(mfi);
            }
        } else {
            ax_arr   = ax->const_array(mfi);
            ay_arr   = ay->const_array(mfi);
            az_arr   = az->const_array(mfi);
            detJ_arr = detJ->const_array(mfi);
        }

        AdvType horiz_adv_type, vert_adv_type;
        Real    horiz_upw_frac, vert_upw_frac;

        Array4<Real> diffflux_x, diffflux_y, diffflux_z;
        Array4<Real> hfx_x, hfx_y, hfx_z, diss;
        Array4<Real> q1fx_x, q1fx_y, q1fx_z, q2fx_z;
        Array4<Real> hfx_EB{};

        // The surface-layer stresses on the zlo face, consumed by the MYNN QKE
        // source at k = klo (see ERF_TurbKESources.H)
        Array4<const Real> tau13, tau23;

        if (l_use_diff) {
            if (Tau13) { tau13 = Tau13->const_array(mfi); }
            if (Tau23) { tau23 = Tau23->const_array(mfi); }
            if (l_tile_post) {
                // The tile's own face fluxes, over the faces dflux_x/y/z cover for it (the x and
                // y faces with one ghost cell in z, which the terrain-fitted fluxes write)
                for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                    Box fbx = surroundingNodes(tbx,dir);
                    if (dir != 2) { fbx.grow(2,1); }
                    diff_flux[dir].resize(fbx, n_flux_components, The_Async_Arena());
                }
                diffflux_x = diff_flux[0].array();
                diffflux_y = diff_flux[1].array();
                diffflux_z = diff_flux[2].array();
            } else {
                diffflux_x = dflux_x->array(mfi);
                diffflux_y = dflux_y->array(mfi);
                diffflux_z = dflux_z->array(mfi);
            }

            hfx_x = Hfx1->array(mfi);
            hfx_y = Hfx2->array(mfi);
            hfx_z = Hfx3->array(mfi);
            diss  = Diss->array(mfi);

            if (Q1fx1) q1fx_x = Q1fx1->array(mfi);
            if (Q1fx2) q1fx_y = Q1fx2->array(mfi);
            if (Q1fx3) q1fx_z = Q1fx3->array(mfi);
            if (Q2fx3) q2fx_z = Q2fx3->array(mfi);
        }

        if (l_use_diff && l_use_turb) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                eddyDiffs != nullptr,
                "erf_slow_rhs_post: active turbulence requires non-null eddyDiffs");
        }
        const Array4<const Real>& mu_turb =
            l_use_turb ? eddyDiffs->const_array(mfi) : Array4<const Real>{};

        for (int ivar(RhoKE_comp); ivar<= RhoQ1_comp; ++ivar)
        {

            if (is_valid_slow_var[ivar])
            {
                start_comp = ivar;
                num_comp = 1;

                if (ivar == RhoQ1_comp) {
                    horiz_adv_type = ac.moistscal_horiz_adv_type;
                     vert_adv_type = ac.moistscal_vert_adv_type;
                    horiz_upw_frac = ac.moistscal_horiz_upw_frac;
                     vert_upw_frac = ac.moistscal_vert_upw_frac;

                    if (ac.use_efficient_advection){
                         horiz_adv_type = EfficientAdvType(nrk,ac.moistscal_horiz_adv_type);
                          vert_adv_type = EfficientAdvType(nrk,ac.moistscal_vert_adv_type);
                    }

                    num_comp = n_qstate_total;
                    if (sbm_active) {
                        // Keep vapor on the normal path. The test fault widens
                        // the actual range so the ownership guard is exercised
                        // before native advection can write projected liquid.
                        num_comp = solverChoice.sbm_test_native_qc_write_fault ? 2 : 1;
                    }

                } else {
                    horiz_adv_type = ac.dryscal_horiz_adv_type;
                     vert_adv_type = ac.dryscal_vert_adv_type;
                    horiz_upw_frac = ac.dryscal_horiz_upw_frac;
                     vert_upw_frac = ac.dryscal_vert_upw_frac;

                    if (ac.use_efficient_advection){
                         horiz_adv_type = EfficientAdvType(nrk,ac.dryscal_horiz_adv_type);
                          vert_adv_type = EfficientAdvType(nrk,ac.dryscal_vert_adv_type);
                    }

                    if (ivar == RhoScalar_comp) {
                        num_comp = NSCALARS;
                    }
                }

                const int group_end = start_comp + num_comp;
                for (int run_start = start_comp; run_start < group_end; ) {
                    if (!dc.host_transports(run_start)) {
                        const int diagnostic_comp = run_start;
                        ParallelFor(tbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                            cell_rhs(i,j,k,diagnostic_comp) = zero;
                        });
                        ++run_start;
                        continue;
                    }
                    start_comp = run_start;
                    num_comp = 1;
                    while (start_comp + num_comp < group_end &&
                           dc.host_transports(start_comp + num_comp)) {
                        ++num_comp;
                    }
                    run_start += num_comp;

                    // One combined flux per face where the combined routine covers everything
                    // the separate advection and diffusion calls below would do
                    // The moisture tags' advective fluxes are made from their species' (see
                    // below), so the moisture runs are not combined when there are tags
                    const bool l_tags_run = l_moisture_tags && ivar == RhoQ1_comp;
                    const bool l_combine = solverChoice.combine_scalar_fluxes && l_use_diff && !l_tags_run &&
                        solverChoice.mesh_type == MeshType::ConstantDz &&
                        !l_use_terrain && !l_use_eb && !l_eb_terrain_cc && !l_moving_terrain &&
                        !sbm_active && !use_physical_chamber_wall_flux && !l_budget_fluxes &&
                        !ib_wall_face33 &&
                        (ivar != RhoKE_comp || l_advect_KE) &&
                        !(ivar == RhoQ1_comp && tc.uses_moisture_countergradient());
                    if (l_combine) {
                        const bool l_implicit =
                            (ivar == RhoKE_comp && solverChoice.do_implicit_ke_diffusion(level)) ||
                            (ivar == RhoQ1_comp && solverChoice.do_implicit_moisture_diffusion(level));
                        AdvDiffSrcForScalars_N(tbx, domain, start_comp, num_comp,
                                               avg_xmom_arr, avg_ymom_arr, avg_zmom_arr,
                                               upw_x_arr, upw_y_arr, upw_z_arr, u, v,
                                               new_cons, cur_prim, cell_rhs, flx_arr,
                                               diffflux_x, diffflux_y, diffflux_z,
                                               detJ_arr, dxInv,
                                               mf_mx, mf_ux, mf_vx,
                                               mf_my, mf_uy, mf_vy,
                                               horiz_adv_type, vert_adv_type,
                                               horiz_upw_frac, vert_upw_frac,
                                               hfx_x, hfx_y, hfx_z, q1fx_x, q1fx_y, q1fx_z, q2fx_z,
                                               mu_turb, solverChoice, level, bc_ptr_d, bc_ptr_h,
                                               l_apply_surface_layer_fluxes_in_diffusion, SurfLayer,
                                               l_implicit ? solverChoice.vert_implicit_fac[level][nrk] : zero);
                        continue;
                    }

                    if (( ivar != RhoKE_comp                 ) ||
                        ((ivar == RhoKE_comp) && l_advect_KE))
                    {
                        if (l_tags_run) {
                            // The water species of this run first, keeping the fluxes of the
                            // tagged ones; then the tags of this run, whose fluxes are those of
                            // their species times the tagged fraction upwind
                            // (ERF_MoistureTagAdvection.H)
                            const int run_end  = start_comp + num_comp;
                            const int tag_lo   = std::max(start_comp, tag_layout.first_comp);
                            const int n_parent = std::min(run_end, tag_layout.first_comp) - start_comp;
                            if (n_parent > 0) {
                                AdvectionSrcForScalars(tbx, start_comp, n_parent,
                                                       avg_xmom_arr, avg_ymom_arr, avg_zmom_arr,
                                                       upw_x_arr, upw_y_arr, upw_z_arr,
                                                       cur_prim, cell_rhs,
                                                       detJ_arr, dxInv, mf_mx, mf_my,
                                                       horiz_adv_type, vert_adv_type,
                                                       horiz_upw_frac, vert_upw_frac,
                                                       flx_arr, domain, bc_ptr_h);
                                SaveMoistureTagParentFluxes(tbx, tag_layout, flx_arr, tag_parent_flx_arr,
                                                            start_comp, n_parent);
                            }
                            MoistureTagAdvectionSrc(tbx, tag_layout, tag_lo, run_end, tag_parent_flx_arr,
                                                    avg_xmom_arr, avg_ymom_arr, avg_zmom_arr,
                                                    upw_x_arr, upw_y_arr, upw_z_arr,
                                                    cur_prim, cell_rhs,
                                                    detJ_arr, dxInv, mf_mx, mf_my,
                                                    flx_arr, domain, bc_ptr_h);
                        } else if (!l_eb_terrain_cc){
                            if (sbm_active && ivar == RhoQ1_comp) {
                                erf_sbm::require_host_write_range_allowed(
                                    true, start_comp, num_comp, erf_sbm::HostWritePath::Advection);
                            }
                            AdvectionSrcForScalars(tbx, start_comp, num_comp,
                                                   avg_xmom_arr, avg_ymom_arr, avg_zmom_arr,
                                                   upw_x_arr, upw_y_arr, upw_z_arr,
                                                   cur_prim, cell_rhs,
                                                   detJ_arr, dxInv, mf_mx, mf_my,
                                                   horiz_adv_type, vert_adv_type,
                                                   horiz_upw_frac, vert_upw_frac,
                                                   flx_arr, domain, bc_ptr_h);
                        } else {
                            if (sbm_active && ivar == RhoQ1_comp) {
                                erf_sbm::require_host_write_range_allowed(
                                    true, start_comp, num_comp, erf_sbm::HostWritePath::Advection);
                            }
                            EBAdvectionSrcForScalars(tbx, start_comp, num_comp,
                                                     avg_xmom_arr, avg_ymom_arr, avg_zmom_arr,
                                                     cur_prim, cell_rhs,
                                                     mask_arr, cfg_arr, ax_arr, ay_arr, az_arr,
                                                     fcx_arr, fcy_arr, fcz_arr,
                                                     detJ_arr, dxInv, mf_mx, mf_my,
                                                     horiz_adv_type, vert_adv_type,
                                                     horiz_upw_frac, vert_upw_frac,
                                                     flx_arr, domain, bc_ptr_h,
                                                     already_on_centroids);
                        }
                    }

                    if (l_use_diff)
                    {
                        // Allow for implicit moisture diffusion
                        Real l_vert_implicit_fac = zero;
                        if ( (ivar == RhoKE_comp && solverChoice.do_implicit_ke_diffusion(level)      ) ||
                             (ivar == RhoQ1_comp && solverChoice.do_implicit_moisture_diffusion(level)) ) {
                            l_vert_implicit_fac = solverChoice.vert_implicit_fac[level][nrk];
                        }

                        // Only the physical chamber needs separate qv/qc calls:
                        // its wall correction must be applied to distinct flux
                        // components.  Generic moisture models retain the
                        // established multi-component diffusion call.
                        const bool componentwise_moisture =
                            use_physical_chamber_wall_flux && ivar == RhoQ1_comp;
                        const int n_diff_calls = componentwise_moisture ? n_qstate_total : 1;
                        for (int qstate = 0; qstate < n_diff_calls; ++qstate) {
                            const int state_comp = componentwise_moisture ?
                                RhoQ1_comp + qstate : start_comp;
                            const int diffusion_start = state_comp;
                            const int diffusion_num = componentwise_moisture ? 1 : num_comp;
                            erf_sbm::require_host_write_range_allowed(
                                sbm_active, diffusion_start, diffusion_num,
                                erf_sbm::HostWritePath::Diffusion);
                            const int flux_comp = componentwise_moisture ? qstate : 0;
                            AMREX_ALWAYS_ASSERT(state_comp >= 0 && state_comp < nvars);
                            AMREX_ALWAYS_ASSERT(flux_comp < n_flux_components);
                            const Array4<Real> diffusion_x = l_tile_post ? diff_flux[0].array(flux_comp)
                                                                         : dflux_x->array(mfi, flux_comp);
                            const Array4<Real> diffusion_y = l_tile_post ? diff_flux[1].array(flux_comp)
                                                                         : dflux_y->array(mfi, flux_comp);
                            const Array4<Real> diffusion_z = l_tile_post ? diff_flux[2].array(flux_comp)
                                                                         : dflux_z->array(mfi, flux_comp);

                        if (solverChoice.mesh_type == MeshType::StretchedDz) {
                            DiffusionSrcForState_S(tbx, domain, diffusion_start, diffusion_num, u, v,
                                                   new_cons, cur_prim, cell_rhs,
                                                   diffusion_x, diffusion_y, diffusion_z,
                                                   stretched_dz_d, dxInv,
                                                   mf_mx, mf_ux, mf_vx,
                                                   mf_my, mf_uy, mf_vy,
                                                   hfx_x, hfx_y, hfx_z, q1fx_x, q1fx_y, q1fx_z,q2fx_z,
                                                   mu_turb, solverChoice, level,
                                                   bc_ptr_d,
                                                   l_apply_surface_layer_fluxes_in_diffusion, SurfLayer, l_vert_implicit_fac,
                                                   l_reflux_diffusion);
                        } else if (l_use_terrain) {
                            DiffusionSrcForState_T(tbx, domain, diffusion_start, diffusion_num, l_rotate, u, v,
                                                   new_cons, cur_prim, cell_rhs,
                                                   diffusion_x, diffusion_y, diffusion_z,
                                                   z_nd, z_cc, ax_arr, ay_arr, az_arr,
                                                   detJ_arr, dxInv,
                                                   mf_mx, mf_ux, mf_vx,
                                                   mf_my, mf_uy, mf_vy,
                                                   hfx_x, hfx_y, hfx_z, q1fx_x, q1fx_y, q1fx_z,q2fx_z,
                                                   mu_turb, solverChoice, level,
                                                   bc_ptr_d, bc_ptr_h,
                                                   l_apply_surface_layer_fluxes_in_diffusion, SurfLayer, l_vert_implicit_fac,
                                                   l_reflux_diffusion);
                        } else if (l_use_eb) {
                            DiffusionSrcForState_EB(tbx, domain, diffusion_start, diffusion_num, u, v,
                                                    new_cons, cur_prim, cell_rhs,
                                                    diffusion_x, diffusion_y, diffusion_z,
                                                    cfg_arr, ax_arr, ay_arr, az_arr, detJ_arr,
                                                    barea_arr, bcent_arr,
                                                    dx, dxInv,
                                                    hfx_z, q1fx_z, q2fx_z, hfx_EB,
                                                    mu_turb, solverChoice, level,
                                                    bc_ptr_d, l_apply_surface_layer_fluxes_in_diffusion, SurfLayer);
                        } else {
                            DiffusionSrcForState_N(tbx, domain, diffusion_start, diffusion_num, u, v,
                                                   new_cons, cur_prim, cell_rhs,
                                                   diffusion_x, diffusion_y, diffusion_z, dxInv,
                                                   mf_mx, mf_ux, mf_vx,
                                                   mf_my, mf_uy, mf_vy,
                                                   hfx_x, hfx_y, hfx_z, q1fx_x, q1fx_y, q1fx_z, q2fx_z,
                                                   mu_turb, solverChoice, level,
                                                   bc_ptr_d,
                                                   l_apply_surface_layer_fluxes_in_diffusion, SurfLayer, l_vert_implicit_fac,
                                                   l_reflux_diffusion,
                                                   (ib_wall_face33) ? ib_wall_face33->const_array(mfi) : Array4<const Real>{},
                                                   Array4<const Real>{},
                                                   (ib_wall_qfx) ? ib_wall_qfx->const_array(mfi) : Array4<const Real>{});
                        }
                        if (use_physical_chamber_wall_flux) {
                            // Apply the physical wall correction immediately to
                            // the flux component just computed.  This keeps the
                            // q-state diffusion path identical with budgets on
                            // and off and guarantees no stale flux is consumed.
                            // The diffusion views are component-shifted; the
                            // wall helper receives the unshifted views and the
                            // explicit flux component index.
                            erf_cloud_chamber_wall_flux::apply(
                                tbx, domain, state_comp, flux_comp, new_cons, cur_prim,
                                cloud_chamber_base_state->const_array(mfi), u, v, w, cell_rhs,
                                diffflux_x, diffflux_y, diffflux_z, dxInv,
                                chamber_walls, dc.alpha_T, dc.alpha_C,
                                solverChoice.rdOcp, cloud_chamber_config->has_moisture, chamber_bands);
                        }
                        }
                    } // use_diff
                } // host-transported run
            } // valid slow var
        } // loop ivar

        // **************************************************************************
        // TKE / QKE production and dissipation. These consume the face fluxes of
        // this stage's scalar diffusion (theta in erf_slow_rhs_pre, qv above), so
        // they are added only once every scalar has been diffused.
        // **************************************************************************
        if (l_use_diff && is_valid_slow_var[RhoKE_comp])
        {
            const Array4<const Real> tm_arr = t_mean_mf ? t_mean_mf->const_array(mfi) : Array4<const Real>{};

            if (solverChoice.mesh_type == MeshType::StretchedDz) {
                const PBLDerivativeDzInv_S pbl_dz_inv{stretched_dz_d.data(),
                                                      domain.smallEnd(2), domain.bigEnd(2)};
                AddTurbKESources(tbx, domain, u, v, new_cons, cur_prim, cell_rhs,
                                 SmnSmn_a, hfx_z, q1fx_z, diss, tau13, tau23, mu_turb,
                                 solverChoice, level, tm_arr, grav_gpu, bc_ptr_d,
                                 l_apply_surface_layer_fluxes_in_diffusion, SurfLayer, pbl_dz_inv);
            } else if (l_use_terrain) {
                const PBLDerivativeDzInv_T pbl_dz_inv{z_cc};
                AddTurbKESources(tbx, domain, u, v, new_cons, cur_prim, cell_rhs,
                                 SmnSmn_a, hfx_z, q1fx_z, diss, tau13, tau23, mu_turb,
                                 solverChoice, level, tm_arr, grav_gpu, bc_ptr_d,
                                 l_apply_surface_layer_fluxes_in_diffusion, SurfLayer, pbl_dz_inv);
            } else if (!l_use_eb) {
                const PBLDerivativeDzInv_N pbl_dz_inv{dxInv[2]};
                AddTurbKESources(tbx, domain, u, v, new_cons, cur_prim, cell_rhs,
                                 SmnSmn_a, hfx_z, q1fx_z, diss, tau13, tau23, mu_turb,
                                 solverChoice, level, tm_arr, grav_gpu, bc_ptr_d,
                                 l_apply_surface_layer_fluxes_in_diffusion, SurfLayer, pbl_dz_inv);
            }
        }

        // This updates just the "slow" conserved variables
        {
        BL_PROFILE("rhs_post_8");

        const Real eps = std::numeric_limits<Real>::epsilon();

        auto const& src_arr = source.const_array(mfi);

        for (int ivar(RhoKE_comp); ivar<= RhoQ1_comp; ++ivar)
        {
            if (is_valid_slow_var[ivar])
            {
                start_comp = ivar;
                num_comp = 1;
                if (ivar == RhoQ1_comp) {
                    num_comp = n_qstate_total;
                    if (sbm_active) {
                        // The host update applies source terms (positivity
                        // clipping is applied afterward in ERF_ScalarLimitPost.H
                        // with the same restriction).  Keep both projected liquid lanes out of
                        // that write path; they are refreshed from the spectrum
                        // after the no-op microphysics handoff.
                        num_comp = 1;
                    }
                } else if (ivar == RhoScalar_comp) {
                    num_comp = NSCALARS;
                }

               if (l_moving_terrain)
               {
                    erf_sbm::require_host_write_range_allowed(
                        sbm_active, start_comp, num_comp, erf_sbm::HostWritePath::Positivity);
                    ParallelFor(tbx, num_comp,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn) noexcept {
                        const int n = start_comp + nn;
                        if (!dc.host_transports(n)) { return; }
                        cell_rhs(i,j,k,n) += src_arr(i,j,k,n);
                        Real temp_val = detJ_arr(i,j,k) * old_cons(i,j,k,n) + dt * detJ_arr(i,j,k) * cell_rhs(i,j,k,n);
                        cur_cons(i,j,k,n) = temp_val / detJ_new_arr(i,j,k);
                        if (ivar == RhoKE_comp && l_implicit_diss) {
                            cur_cons(i,j,k,n) /= (one + dt * diss(i,j,k) / amrex::max(old_cons(i,j,k,n), eps));
                        }
                    });

                } else if (l_anelastic && l_anelastic_rk2 && (nrk == 1)) { // not moving and ( (anelastic or pseudo-incompressible RK2) and second RK stage) )

                    erf_sbm::require_host_write_range_allowed(
                        sbm_active, start_comp, num_comp, erf_sbm::HostWritePath::Positivity);
                    ParallelFor(tbx, num_comp,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn) noexcept {
                        const int n = start_comp + nn;
                        if (!dc.host_transports(n)) { return; }
                        cell_rhs(i,j,k,n) += src_arr(i,j,k,n);

                        // Re-construct the cell_rhs used in the first RK stage
                        Real dt_times_old_cell_rhs = cur_cons(i,j,k,n) - old_cons(i,j,k,n);

                        // Add the time-averaged RHS to the old state
                        cur_cons(i,j,k,n) = old_cons(i,j,k,n) + myhalf * (dt_times_old_cell_rhs + dt * cell_rhs(i,j,k,n));

                        if (ivar == RhoKE_comp && l_implicit_diss) {
                            // stage 1 of the trapezoidal update: half the step is implicit
                            cur_cons(i,j,k,n) /= (one + myhalf * dt * diss(i,j,k) / amrex::max(old_cons(i,j,k,n), eps));
                        }
                    });

                } else { // not moving and ( (not anelastic / pseudo-incompressible RK2) or (first RK stage) )

                    erf_sbm::require_host_write_range_allowed(
                        sbm_active, start_comp, num_comp, erf_sbm::HostWritePath::Positivity);
                    ParallelFor(tbx, num_comp,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn) noexcept {
                        const int n = start_comp + nn;
                        if (!dc.host_transports(n)) { return; }
                        cell_rhs(i,j,k,n) += src_arr(i,j,k,n);
                        cur_cons(i,j,k,n) = old_cons(i,j,k,n) + dt * cell_rhs(i,j,k,n);
                        if (ivar == RhoKE_comp && l_implicit_diss) {
                            cur_cons(i,j,k,n) /= (one + dt * diss(i,j,k) / amrex::max(old_cons(i,j,k,n), eps));
                        }
                    });

                } // moving, anelastic / pseudo-incompressible RK2, or neither?

            } // is_valid
        } // ivar

        // Fraction-stress immersed wall law with erf.if_wall_tke_time_factor = 1: hold the wall
        // cell of each column at its wall value (ib_wall::wall_tke), as erf.dirichlet_k holds the
        // first cell over flat ground. ib_wall_ktarget is -1 outside the wall cells.
        if (ib_wall_ktarget && solverChoice.if_wall_tke_time_factor <= one && is_valid_slow_var[RhoKE_comp]) {
            const Array4<const Real>& kt = ib_wall_ktarget->const_array(mfi);
            ParallelFor(tbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (kt(i,j,k) >= zero) {
                    cur_cons(i,j,k,RhoKE_comp) = cur_cons(i,j,k,Rho_comp) * kt(i,j,k);
                }
            });
        }

        // Re-impose the Dirichlet wall value of k (first cell above the wall)
        if (l_dirichlet_k && is_valid_slow_var[RhoKE_comp]) {
            const int klo = domain.smallEnd(2);
            if (tbx.smallEnd(2) <= klo && tbx.bigEnd(2) >= klo) {
                ParallelFor(makeSlab(tbx,2,klo), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    // Hold k, not rho*k.  Eq. 16 defines the primitive wall value, and
                    // cur_cons(Rho_comp) has already been updated for this stage (and,
                    // with moving terrain, rescaled by detJ/detJ_new along with RhoKE),
                    // so copying the conserved variable straight across would let the
                    // wall value drift by the first-cell density change every step.
                    // Both states carry the same detJ convention, so the ratio is exact.
                    cur_cons(i,j,k,RhoKE_comp) = cur_cons(i,j,k,Rho_comp) *
                        ( old_cons(i,j,k,RhoKE_comp) / old_cons(i,j,k,Rho_comp) );
                });
            }
        }
        } // profile

        {
        BL_PROFILE("rhs_post_10");
        // Only in the stages RefluxStageWeight weights
        if (l_reflux) {
            // (rho KE), the first of these components, only between levels that both evolve it alike
            if (level < finest_level) {
                const int strt_comp_reflux = solverChoice.refluxes_ke(level) ? RhoKE_comp : RhoKE_comp + 1;
                const int  num_comp_reflux = nvars - strt_comp_reflux;
                fr_as_crse->CrseAdd(mfi,
                    {{AMREX_D_DECL(&(flux[0]), &(flux[1]), &(flux[2]))}},
                    dx, l_reflux_dt, strt_comp_reflux, strt_comp_reflux, num_comp_reflux, RunOn::Device);
            }
            if (level > 0) {
                const int strt_comp_reflux = solverChoice.refluxes_ke(level-1) ? RhoKE_comp : RhoKE_comp + 1;
                const int  num_comp_reflux = nvars - strt_comp_reflux;
                fr_as_fine->FineAdd(mfi,
                    {{AMREX_D_DECL(&(flux[0]), &(flux[1]), &(flux[2]))}},
                    dx, l_reflux_dt, strt_comp_reflux, strt_comp_reflux, num_comp_reflux, RunOn::Device);
            }

            // This is necessary here so we don't go on to the next FArrayBox without
            // having finished copying the fluxes into the FluxRegisters (since the fluxes
            // are stored in temporary FArrayBox's)
            Gpu::streamSynchronize();

        } // two-way coupling
        } // end profile
      } // mfi
    } // OMP

    // *************************************************************************
    // Second pass: copy the stage's state into S_new, once every tile of the first
    // pass has done its reads of S_new
    // *************************************************************************
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(S_data[IntVars::cons],TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box tbx = mfi.tilebox();

        const Array4<const Real> & old_cons  = S_old[IntVars::cons].const_array(mfi);

        const Array4<      Real> & new_cons  = S_new[IntVars::cons].array(mfi);
        const Array4<      Real> & new_xmom  = S_new[IntVars::xmom].array(mfi);
        const Array4<      Real> & new_ymom  = S_new[IntVars::ymom].array(mfi);
        const Array4<      Real> & new_zmom  = S_new[IntVars::zmom].array(mfi);

        const Array4<const Real> & cur_cons  = S_data[IntVars::cons].const_array(mfi);
        const Array4<const Real> & cur_xmom  = S_data[IntVars::xmom].const_array(mfi);
        const Array4<const Real> & cur_ymom  = S_data[IntVars::ymom].const_array(mfi);
        const Array4<const Real> & cur_zmom  = S_data[IntVars::zmom].const_array(mfi);

        const Array4<const Real>& t_blank_arr = (terrain_blank) ? terrain_blank->const_array(mfi) :
                                                                Array4<const Real>{};
        const Array4<const Real>& t_blank_xface_arr = (terrain_blank_xface) ? terrain_blank_xface->const_array(mfi) :
                                                                              Array4<const Real>{};
        const Array4<const Real>& t_blank_yface_arr = (terrain_blank_yface) ? terrain_blank_yface->const_array(mfi) :
                                                                              Array4<const Real>{};
        const Array4<const Real>& t_blank_zface_arr = (terrain_blank_zface) ? terrain_blank_zface->const_array(mfi) :
                                                                              Array4<const Real>{};


        {
        BL_PROFILE("rhs_post_9");
        // This updates all the conserved variables (not just the "slow" ones)
        int   num_comp_all = S_data[IntVars::cons].nComp();
        ParallelFor(tbx, num_comp_all,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept {
            new_cons(i,j,k,n)  = cur_cons(i,j,k,n);
        });
        } // end profile

        Box xtbx = mfi.nodaltilebox(0);
        Box ytbx = mfi.nodaltilebox(1);
        Box ztbx = mfi.nodaltilebox(2);

        {
        BL_PROFILE("rhs_post_10()");
        if (l_anelastic && terrain_blank) { // explicitly set fully immersed cells to have 0 velocities for anelastic and pseudo-incompressible (unstable for fully compressible).
            // With erf.if_implicit_projection the drag of the solid is inside the projection, which
            // already left these momenta divergence free; zeroing the faces between solid cells here
            // would leave the surface faces unbalanced (a mass sink in the solid cells next to them,
            // under a terrain surface or behind building walls and roofs).
            const bool l_freeze_mom = !solverChoice.if_drag_in_projection(level);
            ParallelFor(xtbx, ytbx, ztbx,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                // Use face-centered terrain_blanking if available, otherwise average from cell centers
                Real t_blank = (t_blank_xface_arr) ? t_blank_xface_arr(i, j, k) :
                               myhalf * (t_blank_arr(i, j, k) + t_blank_arr(i-1, j, k));
                if (l_freeze_mom && t_blank == one) {
                    new_xmom(i,j,k) = zero;
                } else {
                    new_xmom(i,j,k) = cur_xmom(i,j,k);
                }
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                // Use face-centered terrain_blanking if available, otherwise average from cell centers
                Real t_blank = (t_blank_yface_arr) ? t_blank_yface_arr(i, j, k) :
                               myhalf * (t_blank_arr(i, j, k) + t_blank_arr(i, j-1, k));
                if (l_freeze_mom && t_blank == one) {
                    new_ymom(i,j,k) = zero;
                } else {
                    new_ymom(i,j,k) = cur_ymom(i,j,k);
                }
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                // Use face-centered terrain_blanking if available, otherwise average from cell centers
                Real t_blank = (t_blank_zface_arr) ? t_blank_zface_arr(i, j, k) :
                               myhalf * (t_blank_arr(i, j, k) + t_blank_arr(i, j, k-1));
                if (l_freeze_mom && t_blank == one) {
                    new_zmom(i,j,k) = zero;
                } else {
                    new_zmom(i,j,k) = cur_zmom(i,j,k);
                }
            });
            // With the fraction-stress wall law the microphysics species the host transports keep
            // their value in the solid as rho and theta do (the wall face is closed to them; the
            // lateral faces of a slope stay open to diffusion, as for theta). The implicit
            // moisture solves of ERF_ImplicitPost.H run after this and hold them again.
            const int l_ncomp = S_data[IntVars::cons].nComp();
            const int l_q_lo  = solverChoice.if_fraction_stress ? RhoQ1_comp : l_ncomp;
            const DiffChoice l_diff_choice = solverChoice.diffChoice;
            ParallelFor(tbx,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                Real t_blank       = t_blank_arr(i, j, k  );
                if (t_blank == one) { // don't update rho and theta for fully immersed cells
                    new_cons(i, j, k, Rho_comp)      = old_cons(i, j, k, Rho_comp);
                    new_cons(i, j, k, RhoTheta_comp) = old_cons(i, j, k, RhoTheta_comp);
                    for (int n = l_q_lo; n < l_ncomp; ++n) {
                        if (l_diff_choice.host_transports(n)) {
                            new_cons(i, j, k, n) = old_cons(i, j, k, n);
                        }
                    }
                }
            });
        } else {
            ParallelFor(xtbx, ytbx, ztbx,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                new_xmom(i,j,k) = cur_xmom(i,j,k);
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                new_ymom(i,j,k) = cur_ymom(i,j,k);
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                new_zmom(i,j,k) = cur_zmom(i,j,k);
            });
        }
        } // end profile
    } // mfi
    if (cloud_budget && l_use_diff && n_qstate > 0) {
        bool use_trapezoidal = (!l_anelastic || l_anelastic_rk2);
        for (int qstate = 0; qstate < n_qstate; ++qstate) {
            MultiFab qflux_x(*dflux_x, make_alias, qstate, 1);
            MultiFab qflux_y(*dflux_y, make_alias, qstate, 1);
            MultiFab qflux_z(*dflux_z, make_alias, qstate, 1);
            cloud_budget->capture_stage(
                qstate == 0 ? CloudChamberBudget::RhoQv : CloudChamberBudget::RhoQc,
                nrk, static_cast<Real>(dt_d), qflux_x, qflux_y, qflux_z, geom,
                0, use_trapezoidal);
        }
    }
}
