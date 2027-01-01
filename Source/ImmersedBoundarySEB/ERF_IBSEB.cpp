/**
 * \file ERF_IBSEB.cpp
 * \brief ERF-side hooks of the immersed-boundary surface energy balance.
 *
 * The balance lives in IBFaceSet (one per level, ``ERF::m_ibseb``); this file
 * holds the places ERF calls into it:
 *  - init_ibseb() from ERF::InitData_post(), after the immersed forcing has
 *    built the blanking on a fresh start or a restart, with its start-up
 *    checks ibseb_check_refined_levels(), ibseb_check_sun_matches_two_stream(),
 *    ibseb_check_two_stream_provider() and ibseb_check_two_stream_buildings();
 *    with the two-stream radiation it also has the columns see the buildings
 *    (erf.ibseb.two_stream_buildings, TwoStreamRadiation::set_building_cover());
 *  - ibseb_advance() from ERF::Advance(), per level and step, which with
 *    erf.ibseb.sun_mode = two_stream hands the faces the two-stream sun of
 *    the step first (ibseb_set_two_stream_sun(), as init_ibseb() does). It
 *    runs at the start of the step, or with erf.ibseb.radiation = two_stream
 *    after the step's radiation (ibseb_after_radiation()), whose column sweep
 *    the faces then take; either way before the two-stream ground balance's update
 *    after the dycore, which takes the buildings' shadow on the ground it gives;
 *  - ibseb_rebuild_after_regrid() after AMR changes the level grids;
 *  - ibseb_write_checkpoint() from ERF::WriteCheckpointFile(), per level;
 *  - ibseb_report() from ERF::post_timestep().
 * The inputs are parsed in ERF::ReadParameters() into ``ERF::ibseb_params``.
 * Every function is a no-op unless ``erf.ibseb.enable`` is set.
 */
#include <ERF.H>
#include <ERF_SurfaceLayer.H>
#include <ERF_PlaneAverage.H>
#include <ERF_DirectionSelector.H>
#include <ERF_ReadCheckpointMF.H>
#include <AMReX_VisMF.H>
#include <AMReX_MultiFabUtil.H>
#include <ERF_IBSEBSolar.H>
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

using namespace amrex;

/**
 * Build the face set of every level from the blanking and, on a restart,
 * refill its state from the checkpoint.
 *
 * Called from ERF::InitData_post() after restart(), which is the first point
 * where both paths (fresh start and restart) have the blanking of every
 * level built and ghost-filled. The face list is always rebuilt from the
 * blanking rather than read back, so the checkpoint carries only the state
 * (one record per face in ``Level_N/IBSEBFaces``, see IBFaceSet::write_state())
 * and a restart on a different number of ranks works. A checkpoint from a run
 * without the balance has no such file; the initial state is kept and a note
 * is printed. A checkpoint written before the records, which held the state
 * as the cell field ``IBSEBState``, is refused with a message.
 */
void
ERF::init_ibseb ()
{
    if (!ibseb_params.enable) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!ibseb_params.two_stream_roofs,
            "erf.ibseb.two_stream_roofs = true needs erf.ibseb.enable = true: the roofs the columns start on are the"
            " immersed-boundary balance's faces");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!ibseb_params.ground_sky_view,
            "erf.ibseb.ground_sky_view = true needs erf.ibseb.enable = true: the walls that send to the ground are the"
            " immersed-boundary balance's faces");
        if (ibseb_params.two_stream_buildings_given) {
            Print() << "WARNING: erf.ibseb.two_stream_buildings is given but erf.ibseb.enable is off, so it is"
                       " ignored: the two-stream columns see the buildings only through the immersed-boundary"
                       " balance.\n";
        }
        return;
    }
    if (solverChoice.buildings_type != BuildingsType::ImmersedForcing) {
        Abort("erf.ibseb.enable needs erf.buildings_type = ImmersedForcing");
    }
    // The face detection takes every solid column of the blanking for a
    // building, so terrain by immersed forcing would be put under the
    // balance as well; it is not supported.
    if (solverChoice.terrain_type == TerrainType::ImmersedForcing) {
        Abort("erf.ibseb.enable does not support erf.terrain_type = ImmersedForcing: "
              "the balance runs on building faces only");
    }
    if (solverChoice.terrain_type == TerrainType::MovingFittedMesh) {
        Abort("erf.ibseb.enable needs static terrain: building-face geometry is not updated as terrain moves");
    }
    if (solverChoice.mesh_type != MeshType::ConstantDz &&
        (z_phys_nd.empty() || !z_phys_nd[0] || detJ_cc.empty() || !detJ_cc[0])) {
        Abort("erf.ibseb.enable needs the physical nodal heights and cell Jacobian on a terrain-fitted mesh");
    }
    // The immersed forcing's own surface-temperature conditions would fight
    // the face balance for the same cells.
    if (solverChoice.if_init_surf_temp > 0.0 ||
        solverChoice.if_surf_temp_flux != Real(1.e-8) ||
        solverChoice.if_Olen_in != Real(1.e-8)) {
        Abort("erf.ibseb.enable: remove erf.if_init_surf_temp, erf.if_surf_temp_flux and erf.if_Olen; "
              "the face balance sets the temperature condition at the buildings");
    }
    ibseb_check_refined_levels();
    ibseb_check_sun_matches_two_stream();
    ibseb_check_two_stream_provider();
    ibseb_check_two_stream_buildings();
    m_ibseb.resize(finest_level + 1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        m_ibseb[lev] = std::make_unique<IBFaceSet>(ibseb_params, lev, solverChoice.moisture_indices.qv);
        const double t_init0 = ParallelDescriptor::second();
        const MultiFab* physical_nodes = solverChoice.mesh_type == MeshType::ConstantDz
                                       ? nullptr : z_phys_nd[lev].get();
        m_ibseb[lev]->build(*terrain_blanking[lev], geom[lev], physical_nodes);
        if (lev > 0) {
            std::vector<const IBFaceSet*> below;
            for (int c = 0; c < lev; ++c) { below.push_back(m_ibseb[c].get()); }
            m_ibseb[lev]->add_outside_occluders(below);
            m_ibseb[lev]->map_buildings_to_level0(*m_ibseb[lev-1], ref_ratio[lev-1]);
            m_ibseb[lev-1]->release_labels();
        }
        // No level above to map: the labels are no longer needed.
        if (lev == finest_level) { m_ibseb[lev]->release_labels(); }
        // The faces take the two-stream columns at their own heights, so from now on
        // every sweep of the level also keeps the direct beam up to the highest interface
        // a face reads. A level without faces needs none. A level with faces must sweep
        // its own columns: one whose grids do not span the domain in z takes its
        // radiation from the level below by interpolation, with no sweep of its own.
        // Shallow levels receive these fields from a swept ancestor; the requests are
        // installed after every level has built its faces.
        // The columns see the buildings: their solid cells and footprints from the blanking,
        // and every step the shadow on the ground (ibseb_advance()). Every level, faces or
        // not: a refined level without buildings of its own is still shaded by those
        // outside it (add_outside_occluders() above).
        if (ibseb_two_stream_buildings()) {
            two_stream_rad.set_building_cover(lev, *terrain_blanking[lev], geom[lev].Domain(),
                                              ibseb_params.ground_sky_view, ibseb_params.two_stream_roofs);
            if (ibseb_params.two_stream_roofs && !two_stream_rad.starts_on_roofs(lev)) {
                Print() << "NOTE: erf.ibseb.two_stream_roofs: level " << lev << " does not sweep its own columns: it"
                           " takes its heating rates and fluxes from the level below, whose columns start on"
                           " that level's roofs.\n";
            }
            if (ibseb_params.ground_sky_view && !two_stream_rad.takes_ground_walls(lev)) {
                Print() << "NOTE: erf.ibseb.ground_sky_view: level " << lev << " has no ground balance on its own"
                           " two-stream sweep (its radiation comes from the level below), so its ground takes"
                           " nothing from the walls.\n";
            }
        }
        // The face records of the checkpoint (IBFaceSet::read_state() checks
        // the layer count, the domain and the faces against this level and
        // stops on a mismatch). Read here for the skin temperature the initial
        // diagnostics below start from, and again after them.
        std::string state_file;
        if (!restart_chkfile.empty()) {
            const std::string name = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "IBSEBFaces");
            if (erf_checkpoint::file_exists_on_io(name)) {
                state_file = name;
                m_ibseb[lev]->read_state(state_file);
                Print() << "[IBSEB] Face state restored from " << restart_chkfile << "\n";
            } else if (erf_checkpoint::file_exists_on_io(MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "IBSEBState") + "_H")) {
                Abort("erf.ibseb: " + restart_chkfile + " holds the face state as the cell field IBSEBState of an"
                      " earlier ERF; this ERF reads one record per face (Level_" + std::to_string(lev)
                      + "/IBSEBFaces) and cannot unpack it. Restart from a checkpoint written by this ERF, or start"
                      " the run afresh.");
            } else if (m_ibseb[lev]->has_faces()) {
                Print() << "[IBSEB] Checkpoint has no face state; keeping the initial face state.\n";
            }
        }
        m_ibseb[lev]->assign_materials();
        m_ibseb[lev]->compute_view_fractions();
        m_ibseb[lev]->set_init_cost(ParallelDescriptor::second() - t_init0);
        // Initial diagnostics for the first report. On a restart they
        // overwrite the sensible flux with a diagnostic value, so the
        // checkpointed flux (which the convective velocity scale of the next
        // step reads as the previous step's) is put back afterwards. With
        // radiation = two_stream no sweep has run yet, so the initial report
        // carries no shortwave on the faces, nor longwave with lw_mode = two_stream.
        const bool two_stream_faces = (ibseb_params.radiation == "two_stream");
        if (two_stream_faces && m_ibseb[lev]->has_faces()) {
            Print() << "[IBSEB] Level " << lev << ": the faces take their radiation from the two-stream columns"
                    << (rad_level_needs_interpolation(lev) ? " interpolated from the parent," : ",")
                    << " each at its own height (up to interface " << m_ibseb[lev]->top_sample_interface() << ")."
                       " Radiation arrives in the first step, so the initial report shows no "
                    << (ibseb_params.lw_mode == "two_stream" ? "radiation" : "shortwave") << " on the faces.\n";
        }
        ibseb_set_two_stream_sun(lev, t_new[lev]);
        m_ibseb[lev]->compute_shortwave(t_new[lev]);
        // The buildings' shadow on the ground under this sun, for the plotfile written now
        // (the first step gives it again for its own sun).
        if (solverChoice.rad_type == RadiationType::TwoStream) {
            if (MultiFab* shadow = two_stream_rad.ground_shadow_for_step(lev, istep[lev])) {
                const MultiFab* latitude  = lev < static_cast<int>(lat_m.size()) ? lat_m[lev].get() : nullptr;
                const MultiFab* longitude = lev < static_cast<int>(lon_m.size()) ? lon_m[lev].get() : nullptr;
                m_ibseb[lev]->compute_ground_shadow(*shadow, latitude, longitude);
            }
        }
        m_ibseb[lev]->compute_longwave(vars_new[lev][Vars::cons]);
        // What the walls send to the ground, for the plotfile written now.
        ibseb_give_ground_walls(lev);
        m_ibseb[lev]->compute_sensible(vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel],
                                       vars_new[lev][Vars::yvel], vars_new[lev][Vars::zvel], solverChoice.c_p);
        if (!state_file.empty()) { m_ibseb[lev]->read_state(state_file); }
        const bool restarting = !restart_chkfile.empty();
        // A restart writes a 3D plotfile for its first step (plot_file_on_restart). With
        // two_stream no sweep has run yet, so the face fields that hold radiation are
        // empty there: the absorbed shortwave and the shadow, and the net longwave with
        // lw_mode = two_stream (the skin temperature and fluxes come from the
        // checkpoint, the face counts and view fractions from the geometry). Say so when
        // that plotfile holds one of them.
        if (two_stream_faces && restarting && plot_file_on_restart && lev == 0) {
            const bool lw_two_stream = (ibseb_params.lw_mode == "two_stream");
            auto has_radiation_fields = [lw_two_stream] (const Vector<std::string>& names) {
                return std::any_of(names.begin(), names.end(), [lw_two_stream] (const std::string& n) {
                    return n == "ibseb_sw_abs" || n == "ibseb_shadow" || (lw_two_stream && n == "ibseb_lw_net");
                });
            };
            const bool plot1 = (m_plot3d_int_1 > 0 || m_plot3d_per_1 > 0.0) && has_radiation_fields(plot3d_var_names_1);
            const bool plot2 = (m_plot3d_int_2 > 0 || m_plot3d_per_2 > 0.0) && has_radiation_fields(plot3d_var_names_2);
            if (plot1 || plot2) {
                Print() << "[IBSEB] Restart: the plotfile written at this step shows no "
                        << (lw_two_stream ? "radiation" : "shortwave") << " on the faces (no sweep has run yet)."
                           " If the run before wrote a plotfile at this step, AMReX kept it, renamed with an"
                           " .old suffix.\n";
            }
        }
        // The step a restart starts from was reported, and its faces dumped, by the run
        // before. Reporting it again would add a second row for the step (and replace its
        // dump) with values that differ: the sun here is that of the step's end, not its
        // start, and with two_stream there is no radiation yet. So a restart prints it only.
        m_ibseb[lev]->report(t_new[lev], istep[lev], ibseb_params.csv_int > 0 && !restarting);
    }
    ibseb_request_two_stream_canopy();
}

/** Request the beam on each level with faces and on its swept ancestors. */
void
ERF::ibseb_request_two_stream_canopy ()
{
    if (!ibseb_params.enable || ibseb_params.radiation != "two_stream") { return; }
    Vector<int> top(finest_level + 1, -1);
    for (int lev = finest_level; lev >= 0; --lev) {
        if (m_ibseb[lev] && m_ibseb[lev]->has_faces()) {
            top[lev] = std::max(top[lev], m_ibseb[lev]->top_sample_interface());
        }
        if (lev > 0 && top[lev] >= 0) {
            const bool from_parent = rad_level_needs_interpolation(lev) ||
                (lev < static_cast<int>(rad_interp_from_coarse_pending.size()) && rad_interp_from_coarse_pending[lev]);
            if (from_parent) {
                const int rz = ref_ratio[lev-1][2];
                const int parent_nz = geom[lev-1].Domain().length(2);
                // Keep one extra interface for the vertical interpolation stencil.
                const int parent_top = std::min(parent_nz, (top[lev] + rz - 1) / rz + 1);
                top[lev-1] = std::max(top[lev-1], parent_top);
            }
        }
    }
    for (int lev = 0; lev <= finest_level; ++lev) {
        if (top[lev] >= 0) {
            two_stream_rad.supply_canopy_forcing(lev, top[lev], ibseb_params.ground_view_shadow);
        }
    }
}

/** Rebuild geometric face data after AMR has made or remade a level. */
void
ERF::ibseb_rebuild_after_regrid (const std::vector<IBFaceSet::RegridState>& old_state)
{
    if (!ibseb_params.enable) { return; }
    ibseb_check_refined_levels();
    m_ibseb.resize(finest_level + 1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        const double t0 = ParallelDescriptor::second();
        m_ibseb[lev] = std::make_unique<IBFaceSet>(ibseb_params, lev, solverChoice.moisture_indices.qv);
        const MultiFab* nodes = solverChoice.mesh_type == MeshType::ConstantDz ? nullptr : z_phys_nd[lev].get();
        m_ibseb[lev]->build(*terrain_blanking[lev], geom[lev], nodes);
        if (lev > 0) {
            std::vector<const IBFaceSet*> below;
            for (int c = 0; c < lev; ++c) { below.push_back(m_ibseb[c].get()); }
            m_ibseb[lev]->add_outside_occluders(below);
            m_ibseb[lev]->map_buildings_to_level0(*m_ibseb[lev-1], ref_ratio[lev-1]);
            m_ibseb[lev-1]->release_labels();
        }
        if (lev == finest_level) { m_ibseb[lev]->release_labels(); }
        // TwoStream drops its level-local building cover when the level is
        // redefined. Recreate it on the new grids before the next sweep.
        if (ibseb_two_stream_buildings()) {
            two_stream_rad.set_building_cover(lev, *terrain_blanking[lev], geom[lev].Domain(),
                                              ibseb_params.ground_sky_view, ibseb_params.two_stream_roofs);
        }
        m_ibseb[lev]->assign_materials();
        m_ibseb[lev]->compute_view_fractions();
        if (lev < static_cast<int>(old_state.size())) {
            m_ibseb[lev]->restore_regrid_state(old_state[lev]);
        } else {
            Print() << "[IBSEB] Level " << lev << " created by regrid: "
                    << "faces start at T_skin_init until their first balance step.\n";
        }
        m_ibseb[lev]->set_init_cost(ParallelDescriptor::second() - t0);
    }
    ibseb_request_two_stream_canopy();
}

/** Reject a box decomposition IBSEB's one-entry-per-column maps cannot represent. */
void
ERF::check_ibseb_level_grid (int lev, const BoxArray& ba) const
{
    if (ibseb_params.enable && grids_are_split_in_z(ba)) {
        Abort("erf.ibseb.enable does not support grids split in z: level " + std::to_string(lev) +
              " has at least one (i,j) column spread across multiple boxes, while IBSEB's"
              " building and ray maps require each column to belong to one box. Leave"
              " amr.no_box_split_dir = 2 (the default), or set amr.max_grid_size_z for"
              " this level to at least its number of cells in z.");
    }
}

/**
 * Report when a building of the level below crosses the edge of a refined
 * level, or comes within one cell of the level below of it.
 *
 * Each level builds its face list, its building ids and its column map from
 * its own blanking (IBFaceSet::build()), so a building the refined level
 * covers in part gets a partial face list there. Outside the refined grids,
 * rays use the coarser column map (IBFaceSet::add_outside_occluders()). The
 * check marks the cells of level lev-1 that the coarsened grids of level lev
 * cover (amrex::makeFineMask,
 * periodic images included) and counts the solid cells of level lev-1 whose
 * 3 x 3 x 3 block, inside the domain, holds both covered and uncovered cells:
 * a building crossing the edge, or one so close to it that the fluid cells
 * next to its walls or above its roof straddle it. A building only the
 * refined level resolves is reported by IBFaceSet::build(). A no-op on a
 * single level.
 */
void
ERF::ibseb_check_refined_levels () const
{
    for (int lev = 1; lev <= finest_level; ++lev) {
        const MultiFab& crse = *terrain_blanking[lev-1];
        const iMultiFab covered = makeFineMask(crse.boxArray(), crse.DistributionMap(), IntVect(1),
                                               grids[lev], ref_ratio[lev-1], geom[lev-1].periodicity(), 0, 1);
        const Box& domain = geom[lev-1].Domain();
        const Dim3 dlo = lbound(domain);
        const Dim3 dhi = ubound(domain);
        const bool per_x = geom[lev-1].isPeriodic(0);
        const bool per_y = geom[lev-1].isPeriodic(1);
        // Count the cells and keep the lowest one (as a linear index over the
        // domain) for the message.
        const Long ny_d = domain.length(1), nz_d = domain.length(2);
        ReduceOps<ReduceOpSum, ReduceOpMin> reduce_op;
        ReduceData<int, Long> reduce_data(reduce_op);
        for (MFIter mfi(crse); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto const& blank = crse.const_array(mfi);
            auto const& fine  = covered.const_array(mfi);
            reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<int, Long>
            {
                constexpr Long none = std::numeric_limits<Long>::max();
                if (blank(i, j, k) < 0.5) { return {0, none}; }
                int n_in = 0, n_out = 0;
                for (int dk = -1; dk <= 1; ++dk) {
                for (int dj = -1; dj <= 1; ++dj) {
                for (int di = -1; di <= 1; ++di) {
                    const int ii = i + di, jj = j + dj, kk = k + dk;
                    if (kk < dlo.z || kk > dhi.z) { continue; }
                    if (!per_x && (ii < dlo.x || ii > dhi.x)) { continue; }
                    if (!per_y && (jj < dlo.y || jj > dhi.y)) { continue; }
                    if (fine(ii, jj, kk) == 0) { ++n_out; } else { ++n_in; }
                }}}
                if (n_in == 0 || n_out == 0) { return {0, none}; }
                return {1, (Long(i - dlo.x) * ny_d + (j - dlo.y)) * nz_d + (k - dlo.z)};
            });
        }
        const auto rv = reduce_data.value();
        int n_edge = amrex::get<0>(rv);
        Long first = amrex::get<1>(rv);
        ParallelDescriptor::ReduceIntSum(n_edge);
        ParallelDescriptor::ReduceLongMin(first);
        if (n_edge > 0) {
            const int fk = static_cast<int>(first % nz_d);
            const int fj = static_cast<int>((first / nz_d) % ny_d);
            const int fi = static_cast<int>(first / (nz_d * ny_d));
            const Real* dxc = geom[lev-1].CellSize();
            const Real* plo = geom[lev-1].ProbLo();
            std::ostringstream where;
            where << " (the first at x = " << plo[0] + (fi + 0.5) * dxc[0] << " m, y = "
                  << plo[1] + (fj + 0.5) * dxc[1] << " m, z = " << plo[2] + (fk + 0.5) * dxc[2] << " m)";
            Print() << "WARNING: erf.ibseb: " << n_edge << " solid cells of the buildings on level "
                    << lev-1 << where.str() << " lie on the edge of level " << lev
                    << " or within one level-" << lev-1 << " cell of it. The refined level models"
                       " only faces within its grids; its rays use the coarser building map"
                       " outside its grids. Where the edge cuts a building face, that face supplies"
                       " no sensible heat to the atmosphere on either level: the refined level has"
                       " no face source, and averaging down replaces the coarse source beneath the"
                       " refined grids. Per-building reports and face CSV files then include only"
                       " the modeled part of the building.\n";
        }
    }
}

/**
 * Abort unless the faces see the sun the two-stream columns see.
 *
 * Called by init_ibseb(). The prescribed provider places the faces' sun, and
 * nothing ties its own solar formulas (Spencer's, with the equation of time)
 * to the orbital formula of the radiation models (no equation of time), which
 * are up to about 4 degrees apart in hour angle through the year. So with
 * erf.radiation_model = TwoStream following start_datetime the faces must take
 * the two-stream sun, erf.ibseb.sun_mode = two_stream (ibseb_set_two_stream_sun()),
 * and with the two-stream sun fixed at erf.fixed_solar_zenith_angle (a cosine,
 * no azimuth) erf.ibseb.sun_mode = fixed at the same zenith. The two-stream sun
 * needs the start date. Where WRF supplies latitude and longitude per column,
 * the faces follow those coordinates as the two-stream columns do;
 * otherwise they use erf.rad_cons_lat / lon. sun_mode = two_stream without the two-stream
 * radiation stops too. With the two-stream shortwave off there is no column
 * sun to match, and only a two_stream request is checked.
 */
void
ERF::ibseb_check_sun_matches_two_stream () const
{
    const IBSEBParams& p = ibseb_params;
    if (solverChoice.rad_type != RadiationType::TwoStream) {
        if (p.sun_mode == "two_stream") {
            Abort("erf.ibseb.sun_mode = two_stream needs erf.radiation_model = TwoStream; "
                  "use sun_mode = solar (or fixed) for the faces' own sun");
        }
        return;
    }
    const RadChoice& rc = solverChoice.radChoice;
    // Without two-stream shortwave there is no column sun to match; the faces
    // may still take its calendar sun, which needs the date checked below.
    if (!rc.sw_enabled && p.sun_mode != "two_stream") { return; }
    if (rc.sw_enabled && rc.fixed_solar_zenith_angle > 0.0) {
        const Real mu_faces = std::cos(p.sun_zenith_deg * PI / Real(180.0));
        if (p.sun_mode != "fixed" || std::abs(mu_faces - rc.fixed_solar_zenith_angle) > Real(1.e-5)) {
            Abort("erf.ibseb: the two-stream sun is fixed at erf.fixed_solar_zenith_angle = "
                  + std::to_string(rc.fixed_solar_zenith_angle) + " (a cosine), so the faces need"
                    " erf.ibseb.sun_mode = fixed with erf.ibseb.sun_zenith_deg = "
                  + std::to_string(std::acos(rc.fixed_solar_zenith_angle) * Real(180.0) / PI)
                  + "; the deck has sun_mode = " + p.sun_mode + " and sun_zenith_deg = "
                  + std::to_string(p.sun_zenith_deg));
        }
        return;
    }
    if (p.sun_mode != "two_stream") {
        Abort("erf.ibseb: the two-stream sun follows start_datetime, so the faces need erf.ibseb.sun_mode = two_stream"
              " (the two-stream sun has no equation of time, so even a matching sun_mode = solar would sit up to about"
              " 4 degrees off it); the deck has sun_mode = " + p.sun_mode);
    }
    if (!use_datetime) {
        Abort("erf.ibseb.sun_mode = two_stream: the two-stream sun follows the calendar and no start date is known;"
              " set start_datetime = \"YYYY-MM-DD HH:MM:SS\" (UTC)");
    }
}

/**
 * Abort unless the two-stream columns can supply the faces of every level
 * (erf.ibseb.radiation = two_stream; a no-op otherwise).
 *
 * Called by init_ibseb(). The faces take the canopy forcing of the current
 * step (TwoStreamRadiation::canopy_forcing()), from their own sweep or interpolated
 * from the parent for a shallow level,
 * so the radiation model must be the two-stream one with its shortwave on (off,
 * the sweep places no sun, and the cosine it writes is not the faces'), and with
 * its longwave on under lw_mode = two_stream (off, the faces would see a 0 K sky
 * and ground). A level built from the coarse atmosphere also interpolates
 * its first step's radiation before it can sweep its own columns.
 *
 * It also warns, without stopping, when the faces' light and sky depend on the
 * number of layers above them: whenever some of the sky's optical depth is set
 * per layer. That is the clear-sky depth with erf.radiation.tau_model = per_layer
 * (for the longwave, also without erf.radiation.lw_mass_absorption_enable), and,
 * with either model, a cloud layer that is used, the moisture terms and the
 * aerosol. The attenuation above a face then counts the layers, so it changes with
 * the domain's depth and, on a level refined in z, with the refinement, as the
 * columns' own heating rates do.
 */
void
ERF::ibseb_check_two_stream_provider () const
{
    if (ibseb_params.radiation != "two_stream") { return; }
    if (solverChoice.rad_type != RadiationType::TwoStream) {
        Abort("erf.ibseb.radiation = two_stream needs erf.radiation_model = TwoStream; "
              "use erf.ibseb.radiation = prescribed for the faces' own clear-sky radiation");
    }
    const RadChoice& rc = solverChoice.radChoice;
    if (!rc.sw_enabled) {
        Abort("erf.ibseb.radiation = two_stream needs the two-stream shortwave (erf.radiation.sw_enabled = true):"
              " the faces take their direct and diffuse light from it");
    }
    if (ibseb_params.lw_mode == "two_stream" && !rc.lw_enabled) {
        Abort("erf.ibseb.lw_mode = two_stream needs the two-stream longwave (erf.radiation.lw_enabled = true);"
              " without it the faces would see no sky or ground longwave. Use erf.ibseb.lw_mode = gray or fixed");
    }
    // Some of the sky's optical depth is set per layer: the clear-sky depth under
    // per-layer optics, and with either model a cloud layer that is used (a cloud
    // fraction above zero), the moisture terms and the aerosol (every profile gives a
    // depth per layer). A transparent sky is the same whatever the layer count.
    const bool per_layer   = (rc.tau_model == TauModel::PerLayer);
    const bool cloud_layer = (rc.tau_profile_type == TauProfileType::CloudLayer)
                          && (rc.cloud_fraction > 0.0 || rc.cloud_fraction_prog_enable);
    const bool sw_per_layer = (per_layer && rc.tau_per_layer > 0.0)
                           || cloud_layer || rc.aerosol_enable || rc.tau_sw_dynamic_enable;
    const bool lw_per_layer = (ibseb_params.lw_mode == "two_stream")
                           && ((per_layer && !rc.lw_mass_absorption_enable && rc.tau_lw_per_layer > 0.0)
                               || cloud_layer || rc.aerosol_enable || rc.tau_lw_dynamic_enable);
    bool z_refined = false;
    for (int lev = 1; lev <= finest_level; ++lev) { z_refined = z_refined || ref_ratio[lev-1][2] > 1; }
    if (sw_per_layer || lw_per_layer) {
        const std::string bands = (sw_per_layer && lw_per_layer) ? "shortwave and longwave"
                                : (sw_per_layer ? "shortwave" : "longwave");
        Print() << "WARNING: erf.ibseb.radiation = two_stream with optical depth set per layer (" << bands << "):"
                << " the light and sky the faces get depend on the number of layers above them, so on the domain's"
                << " depth" << (z_refined ? " and on the refinement in z, which differs between the levels here" : "")
                << ". erf.radiation.tau_model = mass makes the clear-sky depth independent of the layers; a cloud"
                   " layer, the moisture terms and the aerosol stay per layer.\n";
    }
}

/**
 * Start-up checks of erf.ibseb.two_stream_buildings (called by init_ibseb()).
 *
 * The input acts only on the two-stream radiation: given without it, the run stops,
 * or warns when erf.radiation_model names another model. With it on, two notes:
 * a land-surface model keeps its own ground, which nothing here masks or shades;
 * and a ground balance on the fixed erf.radiation.seb_sw_flux_default (without
 * erf.radiation.seb_use_radiation_fluxes) has no beam to take off the shaded ground,
 * so only its footprints are held.
 */
void
ERF::ibseb_check_two_stream_buildings () const
{
    const IBSEBParams& p = ibseb_params;
    // erf.ibseb.two_stream_roofs changes the two-stream columns under the buildings, which
    // the columns must see: without these it would do nothing, so the run stops.
    // A land-surface model takes the radiation at the ground of every column, and the
    // ground under a roof gets none, so that combination stops too.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !p.two_stream_roofs || (solverChoice.rad_type == RadiationType::TwoStream && p.two_stream_buildings &&
                                solverChoice.lsm_type == LandSurfaceType::None),
        "erf.ibseb.two_stream_roofs = true needs erf.radiation_model = TwoStream and erf.ibseb.two_stream_buildings = true,"
        " and no land-surface model");
    // erf.ibseb.ground_sky_view changes the two-stream ground balance on the sweep's
    // fluxes, where the ground takes the buildings' shadow: without one of these it
    // would do nothing, so the run stops.
    if (p.ground_sky_view) {
        const RadChoice& rc = solverChoice.radChoice;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            solverChoice.rad_type == RadiationType::TwoStream && p.two_stream_buildings && p.radiation == "two_stream" &&
            rc.seb_enable && rc.seb_use_radiation_fluxes && rc.sw_enabled && rc.lw_enabled &&
            solverChoice.lsm_type == LandSurfaceType::None,
            "erf.ibseb.ground_sky_view = true needs erf.radiation_model = TwoStream, erf.ibseb.two_stream_buildings = true,"
            " erf.ibseb.radiation = two_stream, erf.radiation.seb_enable = true, erf.radiation.seb_use_radiation_fluxes = true,"
            " erf.radiation.sw_enabled = true, erf.radiation.lw_enabled = true and no land-surface model");
    }
    if (solverChoice.rad_type != RadiationType::TwoStream) {
        if (p.two_stream_buildings_given) {
            ParmParse pp_erf("erf");
            const std::string what = "erf.ibseb.two_stream_buildings acts only on the two-stream radiation"
                                     " (erf.radiation_model = TwoStream)";
            if (pp_erf.contains("radiation_model")) {
                Print() << "WARNING: " << what << "; the deck names another radiation model (or None), so it is ignored.\n";
            } else {
                Abort(what + ", and the deck sets no erf.radiation_model; remove it or set the model");
            }
        }
        return;
    }
    if (!p.two_stream_buildings) { return; }
    const RadChoice& rc = solverChoice.radChoice;
    if (solverChoice.lsm_type != LandSurfaceType::None) {
        Print() << "WARNING: erf.ibseb.two_stream_buildings: the land-surface model keeps its own ground,"
                   " which the buildings neither cover nor shade.\n";
    }
    if (rc.seb_enable && !rc.seb_use_radiation_fluxes) {
        Print() << "NOTE: erf.ibseb.two_stream_buildings: the two-stream ground balance takes the fixed"
                   " erf.radiation.seb_sw_flux_default (erf.radiation.seb_use_radiation_fluxes is off), so"
                   " there is no beam to take off the ground the buildings shade; only the ground under"
                   " the buildings is held.\n";
    }
    if (rc.seb_enable && rc.seb_use_radiation_fluxes && !rc.sw_enabled) {
        Print() << "NOTE: erf.ibseb.two_stream_buildings: the shortwave is off (erf.radiation.sw_enabled), so"
                   " there is no beam to take off the ground the buildings shade and no shadow is cast; only"
                   " the ground under the buildings is held.\n";
    }
}

/**
 * erf.ibseb.two_stream_roofs: before the two-stream sweep of @p lev, hand it the roof
 * face of each column under a building, as the faces hold it now (a no-op where the
 * columns do not start on roofs). The roofs' shadow is cast under the sun at the time of
 * that sweep (the start of the step), so it is the same in a restarted run.
 */
void
ERF::ibseb_give_roofs (int lev)
{
    if (!ibseb_params.enable || lev >= static_cast<int>(m_ibseb.size()) || !m_ibseb[lev]) { return; }
    if (solverChoice.rad_type != RadiationType::TwoStream) { return; }
    const iMultiFab* roof_cell = two_stream_rad.roof_cell(lev);
    if (roof_cell == nullptr) { return; }
    // What does not change (that a roof stands there, its albedo and emissivity) with the first field only.
    const bool first = !two_stream_rad.roofs_given(lev);
    if (MultiFab* roofs = two_stream_rad.roofs_for_step(lev, istep[lev])) {
        // The sweep that follows is at the start of the step (ERF::advance_radiation()).
        ibseb_set_two_stream_sun(lev, t_old[lev]);
        m_ibseb[lev]->fill_roofs(*roofs, *roof_cell, first, t_old[lev]);
    }
}

/**
 * erf.ibseb.ground_sky_view: have the faces of @p lev form what the walls send to the
 * ground this step and hand it to the two-stream ground balance (a no-op where that
 * balance takes none). The walls' share of the view depends on the geometry alone and
 * is formed with the first field only.
 */
void
ERF::ibseb_give_ground_walls (int lev)
{
    if (solverChoice.rad_type != RadiationType::TwoStream) { return; }
    const bool first = (two_stream_rad.ground_walls(lev) == nullptr);
    if (MultiFab* to_ground = two_stream_rad.ground_walls_for_step(lev, istep[lev])) {
        m_ibseb[lev]->compute_ground_walls(*to_ground, first);
    }
}

/**
 * Hand one level's face set the two-stream sun at a time, for its next
 * shortwave or roofs' shadow (erf.ibseb.sun_mode = two_stream; a no-op otherwise): the
 * declination, the distance factor and the calendar day from the start date
 * through two_stream_sun_date(), the shared routine of the two-stream sweep;
 * the hour angle of the same orbital formula (ibseb::orbital_hour_angle()) at
 * erf.rad_cons_lon, with per-column coordinates applied by IBFaceSet where
 * available; and the irradiance the sweep takes,
 * erf.fixed_total_solar_irradiance or the reference scaled by the distance
 * factor.
 *
 * @param[in] lev   Level whose face set takes the sun.
 * @param[in] time  Simulation time [s] of the source sweep (the parent's for
 *                  a canopy interpolated onto a fine level).
 */
void
ERF::ibseb_set_two_stream_sun (int lev, Real time)
{
    if (ibseb_params.sun_mode != "two_stream" || lev >= static_cast<int>(m_ibseb.size()) || !m_ibseb[lev]) { return; }
    const RadChoice& rc = solverChoice.radChoice;
    const TwoStreamSunDate sun = two_stream_sun_date(rc, ibseb_orbit, start_time + static_cast<double>(time));
    // The sweep stores calday as Real in TwoStreamParams before evaluating its
    // column cosines; round here as well so the face direction matches.
    const double sweep_calday = static_cast<Real>(sun.calday);
    const Real ha = ibseb::orbital_hour_angle(sweep_calday, rc.rad_cons_lon * PI / Real(180.0));
    const Real S0 = (rc.fixed_total_solar_irradiance >= 0.0)
                  ? rc.fixed_total_solar_irradiance
                  : two_stream_tsi_reference * static_cast<Real>(sun.eccf);
    m_ibseb[lev]->set_two_stream_sun(static_cast<Real>(sun.declin), ha, rc.rad_cons_lat, S0, sweep_calday);
}

/**
 * Per-step update of one level, called from ERF::Advance() with the state at
 * the start of the step: at the start of the step, or with
 * erf.ibseb.radiation = two_stream after advance_radiation(), whose sweep of
 * this step the faces take (ibseb_after_radiation()). Shortwave, longwave and the wall
 * function on the faces, then either the prognostic balance (which finds
 * the skin temperature at the end of the step and advances the slab with
 * it) or, with ``erf.ibseb.prognostic = false``, the slab alone under the
 * fixed skin. The sensible flux left in the set is what
 * add_heat_flux_to_source() deposits at every slow stage of the step, so
 * the air receives exactly the H of the closed balance. The atmosphere is
 * seen at the start of the step and the skin is implicit within it, the
 * usual coupling of a land-surface model.
 *
 * @param[in] lev     AMR level to update; a no-op if it has no face set.
 * @param[in] time    Time at the start of the step [s], at which the sun
 *                    position of the shortwave is taken.
 * @param[in] dt_lev  Length of the level's step [s], over which the slab is
 *                    advanced and within which the skin is implicit.
 * @param[in] cons    Conserved state at the start of the step: the air
 *                    temperature of the longwave and the wall function, and
 *                    the profile of the bulk Richardson depth.
 * @param[in] xvel    Face-centered x velocity at the start of the step.
 * @param[in] yvel    Face-centered y velocity at the start of the step.
 * @param[in] zvel    Face-centered z velocity at the start of the step; the
 *                    three together drive the wall function of the sensible
 *                    flux.
 */
void
ERF::ibseb_advance (int lev, Real time, Real dt_lev, const MultiFab& cons,
                    const MultiFab& xvel, const MultiFab& yvel, const MultiFab& zvel)
{
    if (!ibseb_params.enable || lev >= static_cast<int>(m_ibseb.size()) || !m_ibseb[lev]) { return; }
    const double t_wall0 = ParallelDescriptor::second();
    // With radiation = two_stream the faces take this step's sweep of their
    // level, or the radiation interpolated from its parent for a shallow patch.
    TwoStreamCanopyView canopy;
    if (ibseb_params.radiation == "two_stream" && m_ibseb[lev]->has_faces()) {
        canopy = two_stream_rad.canopy_forcing(lev, istep[lev]);
        canopy.fluxes = rad_fluxes[lev].get();
        if (!canopy.valid()) {
            Abort("erf.ibseb.radiation = two_stream: level " + std::to_string(lev) + " has no two-stream"
                  " canopy forcing at step " + std::to_string(istep[lev])
                  + " for its faces; the balance must run after this step's radiation sweep or interpolation");
        }
        m_ibseb[lev]->check_canopy_layout(cons, canopy);
    }
    // An interpolated canopy retains the parent sweep's solar time throughout
    // the child's substeps (and through any additional nested levels).
    const Real sun_time = (ibseb_params.radiation == "two_stream" && m_ibseb[lev]->has_faces())
        ? static_cast<Real>(two_stream_rad.canopy_source_epoch_time(lev, istep[lev]) - start_time)
        : time;
    ibseb_set_two_stream_sun(lev, sun_time);
    const MultiFab* latitude  = lev < static_cast<int>(lat_m.size()) ? lat_m[lev].get() : nullptr;
    const MultiFab* longitude = lev < static_cast<int>(lon_m.size()) ? lon_m[lev].get() : nullptr;
    m_ibseb[lev]->compute_shortwave(time, canopy, latitude, longitude);
    // The buildings' shadow on the ground of this step, under the sun just placed, for the
    // two-stream ground balance's update after the dycore (erf.ibseb.two_stream_buildings).
    if (solverChoice.rad_type == RadiationType::TwoStream) {
        if (MultiFab* shadow = two_stream_rad.ground_shadow_for_step(lev, istep[lev])) {
            m_ibseb[lev]->compute_ground_shadow(*shadow, latitude, longitude);
        }
    }
    m_ibseb[lev]->compute_longwave(cons, canopy);
    // What the walls send to the ground this step, from the shortwave and longwave just
    // placed and the faces' skin temperature at the start of the step (erf.ibseb.ground_sky_view).
    ibseb_give_ground_walls(lev);
    // The ground surface layer's fields and the mixed-layer depth
    // for the wall function beyond neutral (all null / zero unless asked).
    const MultiFab* olen2d = nullptr;
    const MultiFab* pblh2d = nullptr;
    Real z_i_bulk = 0.0;
    // The surface layer now exists per domain face.  What the wall function wants
    // here is the ground beneath the buildings, so take zlo; a surface layer on a
    // lateral or upper wall says nothing about the stability of this column.
    const auto& ground_sl = m_SurfaceLayer[Orientation(Direction::z, Orientation::low)];
    if (ground_sl && ibseb_params.stability_correction && ibseb_params.stability_scheme == "iterative") {
        olen2d = ground_sl->get_olen(lev);   // seed of the iteration; the Louis factors need none
    }
    if (ibseb_params.convective_velocity == "deardorff") {
        if (ground_sl && ground_sl->computes_pblh() && ibseb_params.z_i_mode == "pblh") {
            pblh2d = ground_sl->get_pblh(lev);
        }
        // The mixed layer is a property of the whole domain: on every level it
        // comes from level 0's profile, which spans the domain, where a
        // refined level's plane average covers only its patch and, on a
        // level that stops below the top, reads its last height above it.
        // Level 0 computes it from the state at the start of its step and
        // keeps it; a refined level, stepping inside that step, reuses it
        // rather than reading level 0's state at the step's end.
        if (ibseb_params.z_i_mode == "fixed") {
            z_i_bulk = ibseb_params.z_i;
        } else if (lev == 0) {
            z_i_bulk = ibseb_bulk_richardson_height(0, cons, xvel, yvel);
            ibseb_z_i_level0 = z_i_bulk;
        } else {
            z_i_bulk = ibseb_z_i_level0;
        }
        if (ibseb_params.debug) {
            Print() << "[IBSEB DEBUG] lev=" << lev << " mixed-layer depth for w*: " << z_i_bulk << " m ("
                    << ibseb_params.z_i_mode << (pblh2d ? ", pblh per column" : "") << ")\n";
        }
    }
    m_ibseb[lev]->compute_sensible(cons, xvel, yvel, zvel, solverChoice.c_p, olen2d, pblh2d, z_i_bulk);
    if (ibseb_params.prognostic) {
        m_ibseb[lev]->solve_balance(dt_lev);
    } else {
        m_ibseb[lev]->compute_ground(dt_lev);
    }
    m_ibseb[lev]->add_cost(ParallelDescriptor::second() - t_wall0);
}

/**
 * Write the face state of one level into the checkpoint as
 * ``Level_N/IBSEBFaces``: one record per face (IBFaceSet::write_state()), so
 * the file is the size of the data. Called inside the level loop of
 * ERF::WriteCheckpointFile(); a no-op unless the balance is on and the level
 * has faces.
 *
 * @param[in] checkpointname  Path of the checkpoint directory being written.
 * @param[in] lev             AMR level whose face state is written, as the
 *                            ``IBSEBFaces`` file of its ``Level_`` group.
 */
void
ERF::ibseb_write_checkpoint (const std::string& checkpointname, int lev) const
{
    if (!ibseb_params.enable || lev >= static_cast<int>(m_ibseb.size()) || !m_ibseb[lev]) { return; }
    // A level without faces has no records to write (and nothing to restore).
    if (!m_ibseb[lev]->has_faces()) { return; }
    m_ibseb[lev]->write_state(MultiFabFileFullPrefix(lev, checkpointname, "Level_", "IBSEBFaces"));
}

/**
 * Periodic report from ERF::post_timestep(), with ``nstep`` the number of
 * completed steps (the plotfiles' numbering; the initial state is the step-0
 * report of init_ibseb()): after every ``erf.ibseb.csv_int``-th step, print
 * the summary of each level and append its CSV rows. A non-positive interval
 * disables both.
 *
 * @param[in] nstep  Number of completed steps, tested against
 *                   ``erf.ibseb.csv_int`` and written to the CSV rows.
 * @param[in] time   Simulation time at the end of the step [s], written to
 *                   the summary and the CSV rows.
 */
void
ERF::ibseb_report (int nstep, Real time)
{
    if (!ibseb_params.enable) { return; }
    // With debug on the summary is printed every step, as the fire module
    // does; the CSV rows keep their interval.
    const bool csv_now = (ibseb_params.csv_int > 0) && (nstep % ibseb_params.csv_int == 0);
    if (!csv_now && !ibseb_params.debug) { return; }
    for (int lev = 0; lev <= finest_level && lev < static_cast<int>(m_ibseb.size()); ++lev) {
        if (m_ibseb[lev]) { m_ibseb[lev]->report(time, nstep, csv_now); }
    }
}

/**
 * Mixed-layer depth of a level by the bulk Richardson method on the
 * horizontal-mean profile (Troen and Mahrt; Vogelezang and Holtslag).
 *
 * With the first level as the reference, ``Ri_b(z) = g (z - z_1) (theta(z)
 * - theta_1) / (theta_1 (|U(z) - U_1|^2 + 100 u*^2))`` with u* = 0.1 m/s,
 * and the depth is the first cell center where it exceeds
 * ``erf.ibseb.ri_crit``, or the domain depth when it never does (a neutral
 * profile); both are heights above the domain bottom. The profile is the plane average of the conserved state and the
 * face velocities, using the level's mean staggered physical heights;
 * called once per step and level when the convective velocity
 * scale is on and z_i is not fixed, also as the fallback of the pblh mode,
 * on level 0 only (whose profile spans the domain), at the start of its
 * step; the faces of the refined levels take that value.
 *
 * @param[in] lev   AMR level whose horizontal-mean profile is taken.
 * @param[in] cons  Conserved state of the level; the ``Rho_comp`` and
 *                  ``RhoTheta_comp`` averages give the mean potential
 *                  temperature.
 * @param[in] xvel  Face-centered x velocity, for the mean wind profile.
 * @param[in] yvel  Face-centered y velocity, for the mean wind profile.
 * @return Mixed-layer depth above the domain bottom [m]; the depth of the
 *         domain when ``Ri_b`` never exceeds ``erf.ibseb.ri_crit``.
 */
Real
ERF::ibseb_bulk_richardson_height (int lev, const MultiFab& cons, const MultiFab& xvel, const MultiFab& yvel)
{
    MultiFab c2(cons, make_alias, Rho_comp, 2);   // rho and rho theta are the first two components
    PlaneAverage r_ave(&c2, geom[lev], 2);
    r_ave.compute_averages(ZDir(), r_ave.field());
    PlaneAverage u_ave(&xvel, geom[lev], 2);
    u_ave.compute_averages(ZDir(), u_ave.field());
    PlaneAverage v_ave(&yvel, geom[lev], 2);
    v_ave.compute_averages(ZDir(), v_ave.field());
    const int nz = r_ave.ncell_line();
    Gpu::HostVector<Real> rho(nz), rth(nz), uu(u_ave.ncell_line()), vv(v_ave.ncell_line());
    r_ave.line_average(0, rho);
    r_ave.line_average(1, rth);
    u_ave.line_average(0, uu);
    v_ave.line_average(0, vv);
    const Real z_top = zlevels_stag[lev].back() - zlevels_stag[lev].front();
    const Real th1 = rth[0] / rho[0];
    const Real ustar_floor2 = 100.0 * 0.1 * 0.1;
    Real z_i = z_top;
    for (int k = 1; k < nz; ++k) {
        const Real th = rth[k] / rho[k];
        // |U(z) - U_1|^2 of the wind vector, so a veering wind of constant speed
        // still counts as shear.
        const Real dU2 = (uu[k] - uu[0]) * (uu[k] - uu[0]) + (vv[k] - vv[0]) * (vv[k] - vv[0]);
        const Real z_agl = zlevels_stag[lev][k] - zlevels_stag[lev].front();
        const Real rib = CONST_GRAV * z_agl * (th - th1) / (th1 * (dU2 + ustar_floor2));
        if (rib > ibseb_params.ri_crit) {
            z_i = Real(0.5) * (zlevels_stag[lev][k] + zlevels_stag[lev][k+1]) - zlevels_stag[lev].front();
            break;
        }
    }
    return z_i;
}
