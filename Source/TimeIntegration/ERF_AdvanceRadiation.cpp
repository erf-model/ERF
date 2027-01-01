#include <ERF.H>
#include <ERF_SurfaceLayer.H>

using namespace amrex;

/**
 * @brief Advance radiation diagnostics and heating rates for one time step.
 *
 * **Temporal semantics**
 *
 * This function is called exactly once per ERF::Advance() invocation, after
 * the SurfaceLayer and LSM updates and before the dycore slow and fast
 * substeps. It operates on the old state (t^n) at the beginning of the slow
 * step.
 *
 * - RRTMGP / Simple path (erf.radiation_model = RRTMGP or Simple): a full
 *   spectral model with its own time-centering and source-term semantics.
 *   Produces qheating_rates[lev].
 *
 * - Two-stream path (erf.radiation_model = TwoStream): a
 *   shortwave and longwave model that computes heating rates from the
 *   old-state atmosphere (t^n) with clear-sky and cloudy column algorithms.
 *   The heating rates go into qheating_rates[lev], a 2-component MultiFab
 *   holding shortwave and longwave. With Noah-MP it also writes the land
 *   model's radiative forcing (SWDOWN, GLW, COSZEN), as RRTMGP does.
 *
 * **Source-term application**
 *
 * The computed qheating_rates are injected into the RhoTheta source term in
 * ERF_MakeSources.cpp only while the slow RHS is being built (is_slow_step is
 * true), which ensures:
 * 1. Radiation tendencies are applied once per slow step, not per substep.
 * 2. The tendencies represent the old-state atmosphere throughout all fast
 *    substeps of the current slow step.
 * 3. There is no temporal aliasing from repeated calls to advance_radiation()
 *    within a slow step, since there is only one call per slow step.
 *
 * **Key contracts**
 *
 * - Radiation heating is an old-state forcing. The qheating_rates computed
 *   here are the radiative heating of the old-state atmosphere (t^n), applied
 *   as a source term while the slow RHS is built. That gives one radiative
 *   increment per slow step, consistent with the old state across every fast
 *   substep. Radiation does not adapt to the state within a slow step.
 *
 * - The two radiation paths are mutually exclusive. RRTMGP and two-stream
 *   never both run in one simulation; the if/else below selects one. Both
 *   produce qheating_rates in the same 2-component (SW, LW) format, and the
 *   source-term gate in ERF_MakeSources.cpp tests both, so exactly one
 *   matches in any given simulation.
 *
 * @param[in] lev Level of refinement (coarsest level is 0)
 * @param[in,out] cons Conservative quantities (Rho, RhoTheta, RhoQ*, RhoRE)
 * @param[in] dt_advance Time step for this slow-step stage [seconds]
 */
void ERF::advance_radiation (int lev,
                             MultiFab& cons,
                             const double& dt_advance)
{
    BL_PROFILE("ERF::advance_radiation()");

    const auto& topo_choice = solverChoice.topographicChoice;
    const bool terrain_radiation = topo_choice.active();
    if (terrain_radiation) {
        // Initialize lazily, after WRFInput/Metgrid/custom terrain and map factors
        // are finalized. Regridding invalidates this cache in define_level.
        for (int l = 0; l <= lev; ++l) {
            if (!topographic_radiation.geometry_ready(l)) {
#ifdef ERF_USE_NETCDF
                const MultiFab* lat = lat_m[l].get();
                const MultiFab* lon = lon_m[l].get();
#else
                const MultiFab* lat = nullptr;
                const MultiFab* lon = nullptr;
#endif
                topographic_radiation.initialize_geometry(l, topo_choice, *z_phys_nd[l],
                    *mapfac[l][MapFacType::m_x], *mapfac[l][MapFacType::m_y], lat, lon,
                    l < static_cast<int>(immersed_building_heights.size()) ?
                        immersed_building_heights[l].get() : nullptr);
            }
        }
    }
    auto apply_terrain_radiation = [&] () {
        // The level-wide direct-sun check is an MPI reduction.  Compute it once
        // per TwoStream sweep and reuse it when the refreshed cache is marked.
        const bool level_has_direct_sun = solverChoice.rad_type == RadiationType::TwoStream &&
            topographic_radiation.has_direct_sun(lev);
        const bool update_shadows = solverChoice.rad_type != RadiationType::TwoStream ||
            topographic_radiation.shadows_need_update(lev, t_old[lev] + start_time,
                topo_choice.shading_update_interval, level_has_direct_sun);
        Vector<MultiFab*> outputs;
        if (m_SurfaceModel && solverChoice.rad_feeds_lsm()) {
            outputs = m_SurfaceModel->get_radiation_output_fields(lev);
        }
        topographic_radiation.apply(lev, topo_choice, outputs, update_shadows);
        if (solverChoice.rad_type == RadiationType::TwoStream && update_shadows) {
            topographic_radiation.mark_shadows_updated(lev, t_old[lev] + start_time,
                                                       level_has_direct_sun);
        }
        if (m_SurfaceModel) { m_SurfaceModel->distribute_radiation_outputs(lev); }
    };

    // Fill this level's radiation fields by interpolation from its parent.
    //
    // Two situations need this and need exactly the same work done:
    //
    //   * a nested patch -- a fine level that does not span the full column, for which
    //     RRTMGP cannot be run at all because it needs complete atmospheric columns; and
    //   * the first step of a level built by interp_atmos_from_coarse, whose atmospheric
    //     state came from FillCoarsePatch and is not yet thermodynamically consistent.
    //
    // NOTE: the coarse MultiFabs are handed to InterpFromCoarseLevel directly, with no
    //       intermediate ghosted temporary.  That is only correct because each of them
    //       carries -- and has filled -- the ghost cells this overload reads.  It builds a
    //       PhysBCFunctUseCoarseGhost, whose constructor derives the coarse halo the
    //       interpolation stencil needs and then asserts
    //
    //           cghost = min(cmf.nGrowVect(), src_ghost);
    //           AMREX_ALWAYS_ASSERT(cghost.allGE(src_ghost_outside_domain));
    //
    //       and the ParallelCopy that fills the coarse patch runs with send_ghost = cghost,
    //       i.e. it reads the coarse source's GHOST region, not only its valid region.  A
    //       coarse source with too few ghost cells therefore aborts on that assert, and one
    //       whose halo was never filled silently feeds garbage to the interpolation.  This
    //       is why qheating_rates and rad_fluxes are both defined with a (1,1,1) halo in
    //       ERF_MakeNewArrays.cpp, zeroed there, and FillBoundary'd below.
    // Can no column model run on this level, so that its radiation fields must be
    // interpolated from the parent instead?
    // ERF::rad_level_needs_interpolation carries the reasoning; post_timestep needs the
    // same answer, so it is a member rather than a lambda here.
    auto level_needs_interpolation = [&] (int l) -> bool
    {
        return rad_level_needs_interpolation(l);
    };

    // A level whose two-stream heating rates come from its parent has no sweep of its own
    // to leave the buildings' solid cells unheated (erf.ibseb.two_stream_buildings), so
    // they are set to zero after the interpolation, and the halo refilled from them. The
    // refill covers the ghost cells other boxes of the level and periodic images hold; a
    // ghost cell outside the level keeps its interpolated value, and no consumer of the
    // rates reads one (the source term reads valid cells).
    auto mask_two_stream_building_heating = [&] ()
    {
        if (solverChoice.rad_type == RadiationType::TwoStream && two_stream_rad.has_building_cover(lev)) {
            two_stream_rad.mask_building_heating(lev, *qheating_rates[lev]);
            qheating_rates[lev]->FillBoundary(geom[lev].periodicity());
        }
    };

    auto interp_rad_from_coarse = [&] ()
    {
        // Ensure the parent level's ghost cells are filled before interpolation.  This is
        // needed even when radiation did not run this step, especially with two-way coupling
        // where the grid structure may have changed.  A nested patch is exempt: it never
        // runs radiation itself, so its halo is already whatever its own pass through this
        // lambda interpolated into it.
        if (!level_needs_interpolation(lev-1)) {
            qheating_rates[lev-1]->FillBoundary(geom[lev-1].periodicity());
            if (rad_fluxes[lev-1]) {
                // The whole halo, as for qheating_rates -- the z ghosts matter too, since
                // grids split in z (amr.no_box_split_dir = -1) put interior z interfaces in
                // them -- but with z forced non-periodic.  The z-ghost at khi+1 holds the
                // top-of-atmosphere interface, physical data rather than a halo (see below);
                // it lies outside the domain, so no ordinary exchange reaches it, but a
                // z-periodic one would overwrite it with the bottom of the column.
                const IntVect per = geom[lev-1].periodicity().intVect();
                rad_fluxes[lev-1]->FillBoundary(Periodicity(IntVect(per[0],per[1],0)));
            }
        }

        InterpFromCoarseLevel(*qheating_rates[lev], qheating_rates[lev]->nGrowVect(),
                              IntVect(0,0,0),
                              *qheating_rates[lev-1], 0, 0, 2,
                              geom[lev-1], geom[lev],
                              refRatio(lev-1), &cell_cons_interp,
                              domain_bcs_type, BCVars::cons_bc);

        // Radiation fluxes (needed for plotfiles and diagnostics)
        if (rad_fluxes[lev] && rad_fluxes[lev-1]) {
            const int nc = rad_fluxes[lev]->nComp();

            InterpFromCoarseLevel(*rad_fluxes[lev], rad_fluxes[lev]->nGrowVect(),
                                  IntVect(0,0,0),
                                  *rad_fluxes[lev-1], 0, 0, nc,
                                  geom[lev-1], geom[lev],
                                  refRatio(lev-1), &cell_cons_interp,
                                  domain_bcs_type, BCVars::cons_bc);

            // The interpolation above cannot carry the top-of-atmosphere interface.
            // RRTMGP's layout puts the TOA fluxes in the z-ghost cell at k = khi+1 (see
            // ERF_MakeNewArrays.cpp), which is physical data rather than a halo.  On the
            // coarse side that cell does now fall inside the ghost region the ParallelCopy
            // reads, so it serves as the stencil's neighbor above the top layer -- the right
            // value for that role, being the next interface up in the same sequence -- but
            // it is only ever read there.  On the fine side, a level that spans the full
            // column has its TOA outside the fine domain, and the call above is asked for no
            // ghost cells outside the domain, so nothing is written there at all.  A nested
            // patch does not reach the model top, so its top plane is an ordinary interior
            // interface that the call above has already filled.
            //
            // Move both planes into valid index space -- a single layer at the coarse domain
            // top -- so the ordinary machinery can interpolate them horizontally, then put
            // the result back in the fine level's ghost cell.
            if (!level_needs_interpolation(lev)) {
                const int khi_c = geom[lev-1].Domain().bigEnd(2);
                const int khi_f = geom[lev  ].Domain().bigEnd(2);

                // Flatten a level's grids onto the single layer at k = khi_c, keeping only
                // the boxes that reach the top of their own domain.  A box that stops short
                // of it carries no TOA plane at all: flattening it would put a duplicate box
                // in the BoxArray, for which FillBoundary is ill-defined, and would ask the
                // copy below to read a z index outside the fab.  Every box spans the column
                // under the default amr.no_box_split_dir = 2, so this filter keeps all of
                // them there; it matters only for amr.no_box_split_dir = -1.  idx_out maps a
                // slab box back to the box it came from, since dropping boxes breaks the
                // one-to-one correspondence an MFIter would otherwise rely on.
                auto top_slab = [&] (const MultiFab& mf_in, int khi_in, BoxArray& ba_out,
                                     DistributionMapping& dm_out, Vector<int>& idx_out)
                {
                    const BoxArray&            ba_in = mf_in.boxArray();
                    const DistributionMapping& dm_in = mf_in.DistributionMap();
                    BoxList bl;
                    Vector<int> pmap;
                    for (int i = 0, n = int(ba_in.size()); i < n; ++i) {
                        if (ba_in[i].bigEnd(2) != khi_in) { continue; }
                        Box b = ba_in[i];
                        b.setSmall(2, khi_c); b.setBig(2, khi_c);
                        bl.push_back(b);
                        pmap.push_back(dm_in[i]);
                        idx_out.push_back(i);
                    }
                    ba_out = BoxArray(std::move(bl));
                    dm_out = DistributionMapping(std::move(pmap));
                };

                BoxArray            ba_toa_c, ba_toa_f;
                DistributionMapping dm_toa_c, dm_toa_f;
                Vector<int>         idx_toa_c, idx_toa_f;
                top_slab(*rad_fluxes[lev-1], khi_c, ba_toa_c, dm_toa_c, idx_toa_c);
                top_slab(*rad_fluxes[lev  ], khi_f, ba_toa_f, dm_toa_f, idx_toa_f);

                // toa_crse is the coarse source of an InterpFromCoarseLevel, so it must carry
                // the halo that stencil reads -- (1,1,0), the z ratio being one -- and that
                // halo must be defined.  Unlike rad_fluxes it is freshly allocated here and
                // the loop below writes valid boxes only, so zero it first: FillBoundary can
                // define only the ghosts backed by another box's valid data, and the ones
                // outside the domain are left to the setVal.
                MultiFab toa_crse(ba_toa_c, dm_toa_c, nc, IntVect(1,1,0));
                MultiFab toa_fine(ba_toa_f, dm_toa_f, nc, 0);
                toa_crse.setVal(zero);

                for (MFIter mfi(toa_crse); mfi.isValid(); ++mfi) {
                    const Box& dbx = mfi.validbox();
                    Box sbx(dbx); sbx.shift(2, 1);   // the coarse TOA, one above the top layer
                    toa_crse[mfi].template copy<RunOn::Device>(
                        (*rad_fluxes[lev-1])[idx_toa_c[mfi.index()]], sbx, 0, dbx, 0, nc);
                }
                // Unconditional, unlike the exchange at the top of this lambda: toa_crse is a
                // new MultiFab every step, so its halo is undefined here whatever the parent
                // level is -- being a nested patch says nothing about it.
                toa_crse.FillBoundary(geom[lev-1].periodicity());

                // Both planes live at the same z index, so the ratio in z is one and the
                // interpolation is purely horizontal.
                IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);
                InterpFromCoarseLevel(toa_fine, IntVect(0,0,0),
                                      IntVect(0,0,0),
                                      toa_crse, 0, 0, nc,
                                      geom[lev-1], geom[lev],
                                      rr2d, &cell_cons_interp,
                                      domain_bcs_type, BCVars::cons_bc);

                for (MFIter mfi(toa_fine); mfi.isValid(); ++mfi) {
                    const Box& sbx = mfi.validbox();
                    Box dbx(sbx); dbx.shift(2, khi_f + 1 - khi_c);
                    (*rad_fluxes[lev])[idx_toa_f[mfi.index()]].template copy<RunOn::Device>(
                        toa_fine[mfi], sbx, 0, dbx, 0, nc);
                }
            }
        }

        // A shallow level has no column sweep. Its building faces need the
        // parent's direct beam and solar cosine as well as the interface
        // fluxes above; use the same spatial interpolation for the beam so
        // SW down and its direct part stay on the same fine-grid stencil.
        if (solverChoice.rad_type == RadiationType::TwoStream &&
            two_stream_rad.supplies_canopy_forcing(lev)) {
            // timeStep advances and increments the parent before it recursively advances
            // this child. That order also holds without AMR subcycling (nsubsteps[lev] == 1):
            // the parent canopy is keyed by its pre-increment step, hence the minus one.
            const int parent_step = istep[lev-1] - 1;
            const TwoStreamCanopyView parent = two_stream_rad.canopy_forcing(lev-1, parent_step);
            if (!parent.beam || !parent.cos_zenith) {
                Abort("erf.ibseb.radiation = two_stream: level " + std::to_string(lev)
                      + " needs the beam from level " + std::to_string(lev-1)
                      + " at its current step, but that level has no canopy forcing");
            }
            MultiFab* beam = two_stream_rad.canopy_beam_for_interpolation(lev);
            MultiFab* cosz = two_stream_rad.canopy_cosine_for_interpolation(lev);
            MultiFab* albedo = two_stream_rad.canopy_albedo_for_interpolation(lev);
            InterpFromCoarseLevel(*beam, IntVect(0,0,0), IntVect(0,0,0),
                                  *parent.beam, 0, 0, 1,
                                  geom[lev-1], geom[lev], refRatio(lev-1),
                                  &cell_cons_interp, domain_bcs_type, BCVars::cons_bc);
            const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);
            InterpFromCoarseLevel(*cosz, IntVect(0,0,0), IntVect(0,0,0),
                                  *parent.cos_zenith, 0, 0, 1,
                                  geom[lev-1], geom[lev], rr2d,
                                  &cell_cons_interp, domain_bcs_type, BCVars::cons_bc);
            if (albedo) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(parent.ground_albedo_dir,
                    "A shallow IBSEB level requested ground albedo without its swept ancestor");
                InterpFromCoarseLevel(*albedo, IntVect(0,0,0), IntVect(0,0,0),
                                      *parent.ground_albedo_dir, 0, 0, 2,
                                      geom[lev-1], geom[lev], rr2d,
                                      &cell_cons_interp, domain_bcs_type, BCVars::cons_bc);
            }
            const IntVect per = geom[lev].periodicity().intVect();
            beam->FillBoundary(Periodicity(IntVect(per[0],per[1],0)));
            cosz->FillBoundary(Periodicity(IntVect(per[0],per[1],0)));
            if (albedo) { albedo->FillBoundary(Periodicity(IntVect(per[0],per[1],0))); }
            two_stream_rad.mark_canopy_interpolated(
                lev, istep[lev], two_stream_rad.canopy_source_epoch_time(lev-1, parent_step));
        }

        if (terrain_radiation) {
            topographic_radiation.interpolate_from_coarse(lev);
            apply_terrain_radiation();
        } else if (m_SurfaceModel && solverChoice.rad_feeds_lsm()) {
            const auto fine_outputs = m_SurfaceModel->get_radiation_output_fields(lev);
            const auto coarse_outputs = m_SurfaceModel->get_radiation_output_fields(lev-1);
            const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);
            for (int i = 0; i < fine_outputs.size(); ++i) {
                if (fine_outputs[i] && coarse_outputs[i]) {
                    BoxList coarse_boxes = coarse_outputs[i]->boxArray().boxList();
                    BoxList fine_boxes = fine_outputs[i]->boxArray().boxList();
                    for (Box& box : coarse_boxes) { box.setRange(2, 0); }
                    for (Box& box : fine_boxes) { box.setRange(2, 0); }
                    MultiFab coarse_surface(BoxArray(std::move(coarse_boxes)),
                                            coarse_outputs[i]->DistributionMap(), 1, 0);
                    MultiFab fine_surface(BoxArray(std::move(fine_boxes)),
                                          fine_outputs[i]->DistributionMap(), 1, 0);

                    // Radiation output fields are surface-slab fields even when stored in 3-D,
                    // and the surface plane k = 0 may sit in the field's z GHOST region (SLM
                    // stores soil layers at k < 0 and exchanges surface values at k = 0; see
                    // SurfaceModel::validate_radiation_output_layout). The copies must pair
                    // regions of identical size: the surface MultiFabs' valid boxes are the
                    // output fields' VALID boxes flattened to k = 0 (above), so take the i,j
                    // extent from the valid box -- a slab of the fab's own box also carries
                    // the ghost cells in x and y and is larger than the paired valid box.
                    for (MFIter mfi(coarse_surface); mfi.isValid(); ++mfi) {
                        const Box source_valid = coarse_outputs[i]->boxArray()[mfi.index()];
                        const Box& source_fab_box = (*coarse_outputs[i])[mfi.index()].box();
                        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                            source_fab_box.smallEnd(2) <= 0 && source_fab_box.bigEnd(2) >= 0,
                            "Radiation output source must contain the k=0 surface plane in "
                            "its valid or ghost region");
                        const Box source_slab = makeSlab(source_valid, 2, 0);
                        coarse_surface[mfi].template copy<RunOn::Device>(
                            (*coarse_outputs[i])[mfi.index()], source_slab, 0, mfi.validbox(), 0, 1);
                    }

                    InterpFromCoarseLevel(fine_surface, IntVect(0,0,0),
                                          IntVect(0,0,0), coarse_surface, 0, 0, 1,
                                          geom[lev-1], geom[lev], rr2d, &pc_interp,
                                          domain_bcs_type, BCVars::cons_bc);

                    for (MFIter mfi(fine_surface); mfi.isValid(); ++mfi) {
                        const Box destination_valid = fine_outputs[i]->boxArray()[mfi.index()];
                        const Box& destination_fab_box = (*fine_outputs[i])[mfi.index()].box();
                        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                            destination_fab_box.smallEnd(2) <= 0 && destination_fab_box.bigEnd(2) >= 0,
                            "Radiation output destination must contain the k=0 surface plane in "
                            "its valid or ghost region");
                        const Box destination_slab = makeSlab(destination_valid, 2, 0);
                        (*fine_outputs[i])[mfi.index()].template copy<RunOn::Device>(
                            fine_surface[mfi], mfi.validbox(), 0, destination_slab, 0, 1);
                    }
                    m_SurfaceModel->distribute_radiation_output(lev, i);
                }
            }
        }
        // The fluxes here are now the parent's: computed fluxes only if the parent's are
        rad_fluxes_filled[lev] = rad_fluxes_filled[lev-1];
    };

    // On the first step of a level that has just been built by interp_atmos_from_coarse,
    // interpolate the heating rates and radiation fluxes from the parent instead of
    // computing them.  That level's atmospheric state came from FillCoarsePatch, which
    // interpolates rho, theta and qv independently and so leaves them thermodynamically
    // inconsistent; running RRTMGP on it produces NaNs (see MakeNewLevelFromCoarse), and the
    // two-stream column sweep, which takes its optical properties from the same rho, theta
    // and qv, has no more claim on that state than RRTMGP does.  Interpolating also gives
    // the LSM the radiation fields it needs for that step.
    //
    // This sits ahead of the model dispatch because the flag is set for whichever model is
    // running (ERF_MakeNewLevel.cpp) and the reason for honoring it is a property of the
    // state, not of the model.  For the two-stream model, the post-dycore call that still
    // follows holds back the prognostic surface energy balance on such a level until its
    // first sweep (TwoStreamRadiation::advance), since the balance takes its surface
    // radiation from the sweep.
    //
    // The flag is set by whichever routine built the level and is cleared here as soon as
    // it has been acted on, so exactly one step is skipped per level creation.  Levels
    // that read a full state of their own never have it set.
    if (lev > 0 &&
        (solverChoice.rad_uses_interface() || solverChoice.rad_type == RadiationType::TwoStream) &&
        lev < static_cast<int>(rad_interp_from_coarse_pending.size()) &&
        rad_interp_from_coarse_pending[lev]) {
        amrex::Print() << "Interpolating radiation heating rates and fluxes from level " << lev-1
                       << " to level " << lev << " on the first step after that level was built\n";
        interp_rad_from_coarse();
        mask_two_stream_building_heating();
        rad_interp_from_coarse_pending[lev] = 0;
        return;
    }

    if (solverChoice.rad_uses_interface()) {
        BL_PROFILE_VAR("ERF::advance_radiation():RRTMGP", rrtmgp_region);

#ifdef ERF_USE_NETCDF
        MultiFab *lat_ptr = lat_m[lev].get();
        MultiFab *lon_ptr = lon_m[lev].get();
#else
        MultiFab *lat_ptr = nullptr;
        MultiFab *lon_ptr = nullptr;
#endif
        // T surf from SurfaceLayer if we have it
        MultiFab* t_surf = (m_SurfaceLayer[Orientation(Direction::z, Orientation::low)]) ? m_SurfaceLayer[Orientation(Direction::z, Orientation::low)]->get_t_surf(lev) : nullptr;

        // RRTMGP inputs names and pointers
        Vector<const MultiFab*> lsm_input_ptrs(6, nullptr);
        Vector<MultiFab*> lsm_output_ptrs;

        if (m_SurfaceModel) {
            lsm_input_ptrs = m_SurfaceModel->get_radiation_fields(lev);
            if (solverChoice.rad_feeds_lsm()) {
                lsm_output_ptrs = m_SurfaceModel->get_radiation_output_fields(lev);
            }
        }

        // RRTMGP driving the force-restore ground (ForceRestoreRRTMGP), on a level whose
        // ground balance runs (a nest that takes its radiation from its parent keeps none;
        // seb_balance_runs). No land-surface or surface model runs with it
        // (check_seb_surface_layer), so the ground is RRTMGP's lower boundary: its skin,
        // emissivity and albedo. A level whose held down fluxes are unset (new, regridded,
        // or restarted without them) asks RRTMGP for a call at this step.
        const bool rrtmgp_ground = rrtmgp_land.active() && seb_balance_runs(lev);
        if (rrtmgp_ground) {
            // The ground's forcing of this step first, so RRTMGP sees this step's albedo
            // and emissivity (with the snow)
            const MultiFab* sfc_sens_flux = nullptr;
            const MultiFab* sfc_laten_flux = nullptr;
            seb_surface_layer_fluxes(lev, sfc_sens_flux, sfc_laten_flux);
            rrtmgp_land.fill_forcing(lev, lsm, sfc_sens_flux, sfc_laten_flux,
                                     geom[lev].Domain().smallEnd(2), seb_surface_maps(lev),
                                     lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get());
            lsm_input_ptrs = rrtmgp_land.radiation_inputs(lev);
        }

        if (terrain_radiation) {
            lsm_output_ptrs = topographic_radiation.raw_fields(lev);
        }
        // NOTE: this used to force a radiation update whenever the land surface model
        // had updated, via
        //     (lev==0 && max_level>0) ? lsm.Get_LSM_Update_Status(lev) : false
        // which did not do what it reads as.  SLM and Noah-MP set their update status
        // true at the end of every Advance and clear it only at the start of the next
        // one, and advance_radiation runs before advance_lsm within a step, so from
        // here it read true on every step after the first.  The effect was that
        // erf.rad_freq_in_steps was silently ignored -- radiation ran every step --
        // whenever a run had max_level > 0 and an active LSM, and obeyed otherwise.
        // Nothing is lost by dropping it: running radiation every step is exactly
        // erf.rad_freq_in_steps = 1, which a user can ask for directly.
        //
        // SHOC's cloud fraction (erf.rad_cloud_fraction), from its last call. Radiation runs
        // before SHOC within a step, so it is the previous step's. A restart reads it from the
        // checkpoint and a regrid keeps it where the old grids cover the new ones; there is none
        // before SHOC's first call on a level.
        {
            const MultiFab* shoc_cldfrac = nullptr;
            if (native_shoc_driver[lev] && native_shoc_driver[lev]->has_cloud_fraction()) {
                const MultiFab& cf = native_shoc_driver[lev]->shoc_cldfrac_diagnostics();
                if (cf.boxArray() == cons.boxArray() && cf.DistributionMap() == cons.DistributionMap()) {
                    shoc_cldfrac = &cf;
                }
            }
            rad[lev]->set_subgrid_cloud_fraction(shoc_cldfrac);
        }

        // Enter radiation class driver
        double time_for_rad = t_old[lev] + start_time;
        // Subgrid clouds of MYNN-EDMF, from its last step (WRF icloud_bl: radiation runs
        //    before the PBL scheme, so on the first step and after a regrid there are none)
        SubgridClouds sgc;
        if (mynnedmf_state[lev] && mynnedmf_state[lev]->initialized() &&
            mynnedmf_state[lev]->options().icloud_bl > 0 &&
            mynnedmf_state[lev]->state().boxArray() == cons.boxArray() &&
            mynnedmf_state[lev]->state().DistributionMap() == cons.DistributionMap()) {
            sgc.mf      = &mynnedmf_state[lev]->state();
            sgc.cf_comp = mynnedmf::StateComp::cldfra_bl;
            sgc.qc_comp = mynnedmf::StateComp::qc_bl;
            sgc.qi_comp = mynnedmf::StateComp::qi_bl;
        }
        rad[lev]->set_subgrid_clouds(sgc);

        rad[lev]->Run(lev, istep[lev], time_for_rad, dt_advance,
                      cons.boxArray(), geom[lev], &(cons),
                      lmask_lev[lev][0].get(), t_surf,
                      lsm_input_ptrs, lsm_output_ptrs,
                      qheating_rates[lev].get(), rad_fluxes[lev].get(),
                      z_phys_nd[lev].get()     , z_sfc_nd[lev].get(), lat_ptr, lon_ptr,
                      (terrain_radiation && !topographic_radiation.forcing_ready(lev)) ||
                      (rrtmgp_ground && rrtmgp_land.needs_radiation(lev)),
                      solar_declin, calday);

        if (rad[lev]->radiation_updated()) {
            // A call that computed the fluxes (not one between two calls of
            // erf.rad_freq_in_steps, which leaves them as they were: zero after a restart or
            // on a new level). Simple also comes through here and fills no component fluxes.
            if (solverChoice.rad_type != RadiationType::Simple) { rad_fluxes_filled[lev] = 1; }
            if (terrain_radiation) {
                // RRTMGP averages mu0 over the upcoming radiation interval. Use
                // its midpoint for ray geometry, retaining the solver's mu0 for
                // Noah-MP. Geometry and forcing are held until the next update.
                topographic_radiation.set_sun(lev,
                    double(calday) + 0.5*topo_choice.radiation_interval*dt_advance/86400.0,
                    double(solar_declin));
                apply_terrain_radiation();
            } else if (m_SurfaceModel) {
                m_SurfaceModel->distribute_radiation_outputs(lev);
            }
        }

        // The ground keeps the down fluxes of each RRTMGP call and forms its net radiation
        // from them at every step, with its current albedo, emissivity and skin.
        if (rrtmgp_ground) {
            if (rad[lev]->radiation_updated()) {
                // With the topographic correction (topo_shades_seb_ground()) the ground keeps
                // the corrected shortwave down: the terrain's shadow and the slope take its
                // beam, as they take a land model's (apply_terrain_radiation above).
                rrtmgp_land.capture(lev, *rad_fluxes[lev], geom[lev].Domain().smallEnd(2),
                                    terrain_radiation ? topographic_radiation.diagnostics(lev) : nullptr,
                                    TopographicShading::SurfaceSW);
            }
            rrtmgp_land.form_net_radiation(lev);
        }

        // Fill ghost cells after radiation computes (needed for interpolation to finer levels)
        // This should be fast since it only fills this level's own ghost cells
        if (solverChoice.rad_type != RadiationType::None && !level_needs_interpolation(lev)) {
            qheating_rates[lev]->FillBoundary(geom[lev].periodicity());
        }

        // For nested patches (fine levels that don't reach model top), radiation
        // was skipped. Interpolate the radiation fields from the parent level.
        if (lev > 0 && level_needs_interpolation(lev)) {
            interp_rad_from_coarse();
        }
    }
    // Two-stream radiation driver, a separate path from the IRadiation
    // models above; erf.radiation_model selects exactly one of them.
    //
    // - The call happens exactly once per slow step (from ERF::Advance).
    // - The heating rates computed here are old-state based (t^n).
    // - They are injected into the RhoTheta source only on is_slow_step
    //   (see ERF_MakeSources.cpp), so there is no duplicate forcing.
    // - istep[lev] is the CSV row index, t_old[lev] the time logged with it,
    //   and dt_advance the step size (used by the surface-energy-balance
    //   update, which runs at the post-dycore call).
    // - The sun, the site and the surface temperature come from the same
    //   sources RRTMGP uses: start_time + t for the calendar, the lat_m/lon_m
    //   fields of a WRF or metgrid grid, and the surface layer's temperature.
    else if (solverChoice.rad_type == RadiationType::TwoStream) {
        // A nested patch has no complete column, so the sweep cannot run on it. Take the
        // same route RRTMGP takes: interpolate this level's heating rates and fluxes from
        // the parent rather than refusing the configuration. The two models now differ only
        // in how a level that *does* span the column is solved.
        //
        // A nest on the ground still takes its ground balance step (seb_balance_runs()): its
        // net radiation is formed from the parent's downwelling at the ground, handed down
        // here (fill_seb_nest_forcing()), with no sweep. Without the parent's field (its first
        // step after being built from coarse) the nest skips the step, as a level whose sweep
        // is skipped does.
        bool nest_balance = false;
        if (lev > 0 && level_needs_interpolation(lev)) {
            interp_rad_from_coarse();
            mask_two_stream_building_heating();
            if (!seb_balance_runs(lev)) { return; }
            // No forcing this step: the post-dycore balance must not take the net fluxes
            // the nest formed on an earlier step.
            // The nest's balance takes its parent's downwelling, beam included, with no sweep
            // and no direct factor of its own: the topographic correction cannot reach it.
            // Defensive guard: ERF::check_topo_ground_nest refuses such a level when it is made.
            if (solverChoice.topo_shades_seb_ground()) {
                Abort("erf.topo_shading or erf.slope_rad with the force-restore ground "
                      "(erf.radiation.seb_*) cannot be used with a nest on the ground whose "
                      "boxes do not span the column (level " + std::to_string(lev) + "): its "
                      "balance takes its parent's radiation, which the correction does not reach");
            }
            if (!fill_seb_nest_forcing(lev)) { two_stream_rad.invalidate_nest_radiation(lev); return; }
            nest_balance = true;
        }
#ifdef ERF_USE_NETCDF
        const MultiFab* lat_ptr = lat_m[lev].get();
        const MultiFab* lon_ptr = lon_m[lev].get();
#else
        const MultiFab* lat_ptr = nullptr;
        const MultiFab* lon_ptr = nullptr;
#endif
        const MultiFab* t_surf = (m_SurfaceLayer[Orientation::zlo()])
                               ? m_SurfaceLayer[Orientation::zlo()]->get_t_surf(lev)
                               : nullptr;
        const MultiFab* sfc_sens_flux = nullptr;
        const MultiFab* sfc_laten_flux = nullptr;
        seb_surface_layer_fluxes(lev, sfc_sens_flux, sfc_laten_flux);
        Vector<const MultiFab*> radiation_inputs(6, nullptr);
        bool noahmp_active = solverChoice.lsm_type == LandSurfaceType::NOAHMP;
        if (m_SurfaceModel) {
            radiation_inputs = m_SurfaceModel->get_radiation_fields(lev);
        }
        // The roofs the columns under buildings start on (erf.ibseb.two_stream_roofs); a nest
        // with its balance has no buildings.
        if (!nest_balance) { ibseb_give_roofs(lev); }
        two_stream_rad.advance(lev, istep[lev], t_old[lev], dt_advance, "pre_dycore",
                               vars_old[lev][Vars::cons], z_phys_nd[lev].get(), geom[lev],
                               lsm, radiation_inputs, noahmp_active,
                               qheating_rates[lev].get(), rad_fluxes[lev].get(),
                               t_surf, sfc_sens_flux, sfc_laten_flux, lat_ptr, lon_ptr,
                               t_old[lev] + start_time, use_datetime,
                               lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get(),
                               seb_surface_maps(lev));
        // A nest has no sweep: no land forcing (balance_on_nest() excludes it) and no
        // fields of its own to refill.
        if (nest_balance) { return; }
        rad_fluxes_filled[lev] = 1;   // the sweep ran: the fluxes are this call's

        // Hand the land-surface model the surface forcing of this sweep, as RRTMGP does
        // through lsm_output_ptrs. The two-stream model sweeps on every step, so this is
        // every step, and the land model -- which runs after the dycore -- always sees this
        // step's radiation. The destinations are LSM data, which the LSM checkpoints; a
        // restarted run refills them here before its first land step.
        // supplies_land_forcing(lev) is set in init_stuff from rad_feeds_lsm() or, for the
        // force-restore ground's correction (no land model), topo_shades_seb_ground(). That
        // correction uses the same raw forcing and direct factor; the sweep takes the factor
        // at its update after the dycore (TwoStreamRadiation::set_ground_direct_factor).
        const bool shade_ground = two_stream_rad.shades_ground(lev);
        if ((m_SurfaceModel || shade_ground) && two_stream_rad.supplies_land_forcing(lev)) {
            const bool slm_split = solverChoice.lsm_type == LandSurfaceType::SLM;
            if (terrain_radiation) {
                const MultiFab* sw = two_stream_rad.land_forcing_sw_dn(lev);
                const MultiFab* direct = two_stream_rad.land_forcing_direct_sw(lev);
                const MultiFab* lw = two_stream_rad.land_forcing_lw_dn(lev);
                const MultiFab* coszen = two_stream_rad.land_forcing_cos_zenith(lev);
                AMREX_ALWAYS_ASSERT(sw && direct && lw && coszen);
                topographic_radiation.set_raw_from_two_stream(lev, *sw, *direct, *lw, *coszen,
                    solverChoice.radChoice.sw_visible_fraction);
                topographic_radiation.set_sun(lev, two_stream_rad.solar_calday(lev),
                    two_stream_rad.solar_declination(lev));
                apply_terrain_radiation();
                if (shade_ground) {
                    two_stream_rad.set_ground_direct_factor(lev,
                        *topographic_radiation.diagnostics(lev), TopographicShading::SurfaceDirectFactor);
                }
            } else {
                two_stream_rad.write_land_forcing(lev,
                    m_SurfaceModel->get_radiation_output_field(lev, "sw_flux_dn"),
                    m_SurfaceModel->get_radiation_output_field(lev, "lw_flux_dn"),
                    m_SurfaceModel->get_radiation_output_field(lev, "cos_zenith_angle"),
                    slm_split ? m_SurfaceModel->get_radiation_output_field(lev, "sw_flux_dn_dir_vis") : nullptr,
                    slm_split ? m_SurfaceModel->get_radiation_output_field(lev, "sw_flux_dn_dir_nir") : nullptr,
                    slm_split ? m_SurfaceModel->get_radiation_output_field(lev, "sw_flux_dn_dif_vis") : nullptr,
                    slm_split ? m_SurfaceModel->get_radiation_output_field(lev, "sw_flux_dn_dif_nir") : nullptr);
                m_SurfaceModel->distribute_radiation_outputs(lev);
            }
        }

        // Fill this level's halo so a finer level can interpolate from it. The
        // InterpFromCoarseLevel overload above reads the coarse source's ghost cells, not
        // only its valid region (see the note on interp_rad_from_coarse), so an unfilled
        // halo here would feed garbage to a nested child.
        qheating_rates[lev]->FillBoundary(geom[lev].periodicity());
        if (rad_fluxes[lev]) {
            // z left non-periodic: the ghost at khi+1 holds the top-of-atmosphere
            // interface, which is physical data rather than a halo.
            const IntVect per = geom[lev].periodicity().intVect();
            rad_fluxes[lev]->FillBoundary(Periodicity(IntVect(per[0],per[1],0)));
        }
    }
}
