/**
 * \file ERF_MakeNewLevel.cpp
 */

/**
 * Routines that make and fill new levels after initialization, restart or regridding
 * The routines here call common routines in ERF_MakeNewArrays.cpp
*/

#include <memory>
#include "ERF_Constants.H"

#include "AMReX_buildInfo.H"

#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_Utils.H"
#include "ERF_ReadCheckpointMF.H"
#include "ERF_ProbCommon.H"
#include "ERF_RadiationRegrid.H"
#include "ERF_SBMStateManager.H"
#include "ERF_SBMTransport.H"
#include "ERF_SBMAMRFluxRegister.H"

using namespace amrex;

namespace erf_detail_MakeNewLevel {

//
// Fill the running sum of a time average on a level whose grids were just built.
//
// A time average is a running sum of value * dt and a counter of the elapsed time it covers;
// its value is sum / counter.  Where the level's old grids (old_sum) cover a new cell, the old
// sum is copied as it is.  Elsewhere the cell takes the coarse level's average, interpolated
// piecewise-constantly and scaled by this level's counter, so that it covers the same window
// as the rest of the level.  Without this, every regrid restarted the average from zero.
//
void
fill_time_average_sum (MultiFab& new_sum, const MultiFab* old_sum, double fine_cnt,
                       const MultiFab* crse_sum, double crse_cnt,
                       const Geometry& crse_geom, const Geometry& fine_geom, const IntVect& ratio)
{
    const int ncomp = new_sum.nComp();
    new_sum.setVal(zero);

    if (crse_sum != nullptr && crse_cnt > 0.0) {
        MultiFab crse_scaled(crse_sum->boxArray(), crse_sum->DistributionMap(), ncomp, 0);
        MultiFab::Copy(crse_scaled, *crse_sum, 0, 0, ncomp, 0);
        crse_scaled.mult(static_cast<Real>(fine_cnt / crse_cnt), 0, ncomp, 0);
        // Piecewise-constant interpolation reads no coarse ghost cells, so no boundary
        // condition is ever applied; the BCRecs are only required by the interface.
        Vector<BCRec> bcs(ncomp);
        for (auto& bc : bcs) {
            for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                bc.setLo(dir, BCType::foextrap);
                bc.setHi(dir, BCType::foextrap);
            }
        }
        InterpFromCoarseLevel(new_sum, IntVect(0), IntVect(0), crse_scaled, 0, 0, ncomp,
                              crse_geom, fine_geom, ratio, &pc_interp, bcs, 0);
    }

    if (old_sum != nullptr) {
        new_sum.ParallelCopy(*old_sum, 0, 0, ncomp);
    }
}

} // namespace
using namespace erf_detail_MakeNewLevel;

/**
 * Build the EB factories of level lev on the grids (ba, dm), with EB terrain or immersed
 * forcing; nothing otherwise.  The state of the level is defined with them (init_stuff), so
 * every path that makes or remakes a level builds them first.
 *
 * @param lev the level
 * @param ba  the grids of the level
 * @param dm  their distribution
 */
void
ERF::make_eb_factories (int lev, const BoxArray& ba, const DistributionMapping& dm)
{
    if ( solverChoice.terrain_type == TerrainType::EB ||
         solverChoice.terrain_type == TerrainType::ImmersedForcing ||
         solverChoice.buildings_type == BuildingsType::ImmersedForcing)
    {
        // Fitted-terrain building geometry is deferred until this level's z_phys exists.
        if (defer_fitted_building_eb()) { return; }
        if (lev >= static_cast<int>(eb_index_space.size()) || eb_index_space[lev] == nullptr) {
            amrex::Abort("The EB index space is unavailable before factory construction");
        }
        const amrex::EB2::IndexSpace& ebis = *eb_index_space[lev];
        const EB2::Level& eb_level = ebis.getLevel(geom[lev]);
        if (solverChoice.terrain_type == TerrainType::EB) {
            eb[lev]->make_all_factories(lev, geom[lev], ba, dm, eb_level,
                                        solverChoice.ebChoice.eb_cover_zero_area_faces);
        } else if (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                   solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
            if (use_native_fc_factories()) {
                eb[lev]->make_all_factories(lev, geom[lev], ba, dm, eb_level);
            } else {
                eb[lev]->make_cc_factory(lev, geom[lev], ba, dm, eb_level);
            }
        }
    }
}

// Make a new level from scratch using provided BoxArray and DistributionMapping.
void
ERF::regrid (int lbase, Real time, bool initial)
{
#ifdef ERF_USE_NETCDF
    if (solverChoice.init_type == InitType::WRFInput) {
        if (lbase >= max_level) { return; }

        int new_finest = finest_level;
        Vector<BoxArray> new_grids(finest_level + 2);
        MakeNewGridsWithWRF(lbase, time, new_finest, new_grids);

        AMREX_ALWAYS_ASSERT(new_finest <= finest_level + 1);

        bool coarse_ba_changed = false;
        for (int lev = lbase + 1; lev <= new_finest; ++lev) {
            if (lev <= finest_level) {
                const bool ba_changed = (new_grids[lev] != grids[lev]);
                if (ba_changed || coarse_ba_changed) {
                    BoxArray level_grids = grids[lev];
                    DistributionMapping level_dmap = dmap[lev];
                    if (ba_changed) {
                        level_grids = new_grids[lev];
                        level_dmap = MakeDistributionMap(lev, level_grids);
                    }
                    RemakeLevel(lev, time, level_grids, level_dmap);
                    SetBoxArray(lev, level_grids);
                    SetDistributionMap(lev, level_dmap);
                }
                coarse_ba_changed = ba_changed;
            } else {
                DistributionMapping new_dmap = MakeDistributionMap(lev, new_grids[lev]);
                MakeNewLevelFromCoarse(lev, time, new_grids[lev], new_dmap);
                SetBoxArray(lev, new_grids[lev]);
                SetDistributionMap(lev, new_dmap);
            }
        }

        for (int lev = new_finest + 1; lev <= finest_level; ++lev) {
            ClearLevel(lev);
            ClearBoxArray(lev);
            ClearDistributionMap(lev);
        }

        finest_level = new_finest;
        return;
    }
#endif
    AmrCore::regrid(lbase, time, initial);
}

#ifdef ERF_USE_NETCDF
BoxArray
ERF::build_wrf_nest_boxarray (int lev) const
{
    AMREX_ALWAYS_ASSERT(lev > 0 && lev < static_cast<int>(active_wrf_boxes_at_level.size()));
    const auto& active = active_wrf_boxes_at_level[lev];
    AMREX_ALWAYS_ASSERT(!active.empty());

    const IntVect& rr = ref_ratio[lev - 1];
    const IntVect eff_mgs = effectiveMaxGridSize(lev);
    const IntVect bf_lev = blockingFactor(lev);

    // Every fine box must be coarsenable by ref_ratio[lev-1] (required by AMReX
    // average_down, FluxRegister, and FillPatch across the coarse-fine interface).
    // Always split in coarse index space so no coarse cell is ever split across
    // neighboring fine boxes for any refinement ratio (even or odd, e.g. 2:1, 3:1, 4:1).
    IntVect crse_mgs(1);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (rr[d] > 1 && eff_mgs[d] < rr[d]) {
            bool needs_split = false;
            for (const Box& nest_bx : active) {
                if (nest_bx.length(d) > eff_mgs[d]) {
                    needs_split = true;
                    break;
                }
            }
            if (needs_split) {
                amrex::Abort("WRF nest at level " + std::to_string(lev) +
                             ": amr.max_grid_size[" + std::to_string(d) + "] = " +
                             std::to_string(eff_mgs[d]) +
                             " is smaller than amr.ref_ratio[" + std::to_string(d) + "] = " +
                             std::to_string(rr[d]) +
                             "; cannot partition fine boxes into coarsenable pieces.");
            }
        }
        int cm = amrex::max(1, eff_mgs[d] / rr[d]);
        const int crse_bf = amrex::max(1, bf_lev[d] / rr[d]);
        if (crse_bf > 1 && cm >= crse_bf) {
            cm = (cm / crse_bf) * crse_bf;
        }
        crse_mgs[d] = cm;
    }

    // Sort active nest boxes canonically by spatial corner so the constructed
    // BoxArray (and downstream MPI distribution) is strictly invariant to
    // arbitrary file ordering in erf.nc_init_file_<lev>.
    Vector<Box> sorted_active = active;
    std::sort(sorted_active.begin(), sorted_active.end(),
              [] (const Box& a, const Box& b) {
                  for (int d = AMREX_SPACEDIM - 1; d >= 0; --d) {
                      if (a.smallEnd(d) != b.smallEnd(d)) { return a.smallEnd(d) < b.smallEnd(d); }
                  }
                  for (int d = AMREX_SPACEDIM - 1; d >= 0; --d) {
                      if (a.bigEnd(d) != b.bigEnd(d)) { return a.bigEnd(d) < b.bigEnd(d); }
                  }
                  return false;
              });

    BoxList combined;
    for (const Box& nest_bx : sorted_active) {
        if (!nest_bx.coarsenable(rr)) {
            std::ostringstream os;
            os << "WRF nest at level " << lev << ": active nest box " << nest_bx
               << " is not coarsenable by ref_ratio " << rr << ".";
            amrex::Abort(os.str());
        }
        BoxList crse_bl;
        crse_bl.push_back(amrex::coarsen(nest_bx, rr));
        BoxArray nest_ba(std::move(crse_bl), crse_mgs);
        nest_ba.refine(rr);
        for (int i = 0; i < nest_ba.size(); ++i) {
            combined.push_back(nest_ba[i]);
        }
    }

    BoxArray result(std::move(combined));
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(result.isDisjoint(),
        "build_wrf_nest_boxarray: constructed WRF nest BoxArray is not disjoint");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(result.coarsenable(rr),
        "build_wrf_nest_boxarray: constructed WRF nest BoxArray is not coarsenable by ref_ratio");
    return result;
}

void
ERF::MakeNewGridsWithWRF (int lbase, Real time, int& new_finest, Vector<BoxArray>& new_grids)
{
    if (solverChoice.init_type == InitType::WRFInput) {
        // Guard before AmrMesh::MakeNewGrids: if max_grid_size < ref_ratio in any
        // refined direction on a WRF-initialized level, AMReX cannot form coarsenable
        // fine boxes and would otherwise abort with a cryptic internal message.
        for (int lev = lbase + 1; lev <= max_level; ++lev) {
            if (lev >= static_cast<int>(nc_init_file.size()) || nc_init_file[lev].empty()) {
                continue;
            }
            const IntVect& rr = ref_ratio[lev - 1];
            const IntVect eff_mgs = effectiveMaxGridSize(lev);
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                if (rr[d] > 1 && eff_mgs[d] < rr[d]) {
                    amrex::Abort("WRF nest at level " + std::to_string(lev) +
                                 ": amr.max_grid_size[" + std::to_string(d) + "] = " +
                                 std::to_string(eff_mgs[d]) +
                                 " is smaller than amr.ref_ratio[" + std::to_string(d) + "] = " +
                                 std::to_string(rr[d]) +
                                 "; cannot partition fine boxes into coarsenable pieces.");
                }
            }
        }
    }

    AmrMesh::MakeNewGrids(lbase, time, new_finest, new_grids);

    if (solverChoice.init_type != InitType::WRFInput) { return; }

    // Replace Berger-Rigoutsos BoxArrays on WRF-initialized levels with exact
    // per-nest BoxArrays so narrow gaps between sibling WRF nests are never
    // bridged into untagged cells regardless of amr.grid_eff or amr.max_grid_size.
    // AmrMesh::MakeNewGrids chopped the grids it made until there were as many
    // boxes as ranks; chop the exact nests the same way, or a nest that fits in
    // max_grid_size stays one box on one rank (#5698). ChopGrids only splits
    // boxes, in the directions of refine_grid_layout other than no_box_split_dir,
    // into pieces coarsenable by the ref_ratio, so sibling gaps stay open.
    for (int lev = lbase + 1; lev <= new_finest; ++lev) {
        if (lev < static_cast<int>(nc_init_file.size()) && !nc_init_file[lev].empty() &&
            lev < static_cast<int>(active_wrf_boxes_at_level.size()) &&
            !active_wrf_boxes_at_level[lev].empty())
        {
            new_grids[lev] = build_wrf_nest_boxarray(lev);
            if (refine_grid_layout) {
                ChopGrids(lev, new_grids[lev], ParallelDescriptor::NProcs());
                if (new_grids[lev] == grids[lev]) {
                    new_grids[lev] = grids[lev]; // to avoid duplicates, as in AmrMesh::MakeNewGrids
                }
            }
        }
    }
}

void
ERF::MakeNewGridsFromScratch (Real time)
{
    finest_level = 0;
    {
        BoxArray ba = MakeBaseGrids();
        DistributionMapping dm = MakeDistributionMap(0, ba);
        MakeNewLevelFromScratch(0, time, ba, dm);
    }

    if (max_level > 0) {
        Vector<BoxArray> new_grids(max_level + 1);
        new_grids[0] = grids[0];
        do {
            int new_finest = finest_level;
            MakeNewGridsWithWRF(finest_level, time, new_finest, new_grids);
            if (new_finest <= finest_level) { break; }
            finest_level = new_finest;

            DistributionMapping dm = MakeDistributionMap(new_finest, new_grids[new_finest]);
            MakeNewLevelFromScratch(new_finest, time, new_grids[new_finest], dm);
            SetBoxArray(new_finest, new_grids[new_finest]);
            SetDistributionMap(new_finest, dm);
        } while (finest_level < max_level);

        if (iterate_on_new_grids) {
            for (int it = 0; it < max_grid_iterations; ++it) {
                for (int i = 1; i <= finest_level; ++i) {
                    new_grids[i] = grids[i];
                }
                int new_finest = finest_level;
                MakeNewGridsWithWRF(0, time, new_finest, new_grids);
                if (new_finest < finest_level) { break; }
                finest_level = new_finest;

                bool grids_the_same = true;
                for (int lev = 1; lev <= new_finest; ++lev) {
                    if (new_grids[lev] != grids[lev]) {
                        grids_the_same = false;
                        DistributionMapping dm = MakeDistributionMap(lev, new_grids[lev]);
                        MakeNewLevelFromScratch(lev, time, new_grids[lev], dm);
                        SetBoxArray(lev, new_grids[lev]);
                        SetDistributionMap(lev, dm);
                    }
                }
                if (grids_the_same) { break; }
            }
        }
    }
}
#endif // ERF_USE_NETCDF

// This is called both for initialization and for restart
// (overrides the pure virtual function in AmrCore)
// main.cpp --> ERF::InitData --> InitFromScratch --> MakeNewGrids --> MakeNewLevelFromScratch
//                                       restart  --> MakeNewGrids --> MakeNewLevelFromScratch
void ERF::MakeNewLevelFromScratch (int lev, Real time, const BoxArray& ba_in,
                                   const DistributionMapping& dm_in)
{
    if_level_creation_time[lev] = time;
    if (auxiliary_inert_tracer) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(restart_chkfile.empty(),
            "M2 auxiliary inert tracer fixture does not support checkpoint/restart");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lev == 0,
            "M2 auxiliary inert tracer fixture supports level 0 only");
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(geom[lev].isPeriodic(dir),
                "M2 auxiliary inert tracer fixture requires triply periodic geometry");
        }
    }
    //
    // Note that "time" here is elapsed time
    //

    // A level built here gets its atmospheric state from its own initialization -- an input
    // file, a problem setup or a restart -- rather than from FillCoarsePatch, so radiation
    // has a consistent state to work with and nothing is pending for it.  Clearing this
    // explicitly matters because the entry may be left over from an earlier life of this
    // level: erf.interp_atmos_from_coarse is ignored on this path (see the warning below),
    // so a stale flag would skip a step of radiation for no reason.
    if (static_cast<int>(rad_interp_from_coarse_pending.size()) <= lev) {
        rad_interp_from_coarse_pending.resize(lev+1, 0);
    }
    rad_interp_from_coarse_pending[lev] = 0;
    // a new level: no radiation call yet (sized here for the same reason as the vector above)
    if (static_cast<int>(rad_fluxes_filled.size()) <= lev) { rad_fluxes_filled.resize(lev+1, 0); }
    rad_fluxes_filled[lev] = 0;

    BoxArray ba;
    DistributionMapping dm;
    Box domain(Geom(0).Domain());
    if (lev == 0 && restart_chkfile.empty() &&
        (max_grid_size[0][0] >= domain.length(0)) &&
        (max_grid_size[0][1] >= domain.length(1)) &&
        ba_in.size() != ParallelDescriptor::NProcs())
    {
        // We only decompose in z if max_grid_size_z indicates we should,
        //    and if we are allowed to split boxes in z at all
        // (amr.no_box_split_dir = 2, the ERF default, forbids that)
        bool decompose_in_z = (max_grid_size[0][2] < domain.length(2)) &&
                              (no_box_split_dir != 2);

        ba = ERFPostProcessBaseGrids(Geom(0).Domain(),decompose_in_z);
        dm = DistributionMapping(ba);
    } else {
        ba = ba_in;
        dm = dm_in;
    }

    // ********************************************************************************************
    // Define grids[lev] to be ba
    // ********************************************************************************************
    SetBoxArray(lev, ba);

    // ********************************************************************************************
    // Define dmap[lev] to be dm
    // ********************************************************************************************
    SetDistributionMap(lev, dm);

    if (verbose) {
        amrex::Print() <<            "BA FROM SCRATCH AT LEVEL " << lev << " " << ba << std::endl;
        // amrex::Print() <<" SIMPLIFIED BA FROM SCRATCH AT LEVEL " << lev << " " << ba.simplified_list() << std::endl;
    }

    // Grow only: the second MakeNewGrids pass makes this level again while the finer levels exist,
    // and resizing to lev+1 would drop their subdomains (erf-model/ERF#4988)
    if (static_cast<int>(subdomains.size()) < lev+1) { subdomains.resize(lev+1); }
    //
    // Create subdomains at each level within the domain such that
    // 1) all boxes in a given subdomain are "connected"
    // 2) no boxes in a subdomain touch any boxes in any other subdomain
    //
    make_subdomains(ba.simplified_list(), subdomains[lev]);

    if (lev == 0) init_bcs();

    // At a fresh start the boundary planes are read here, as soon as init_bcs has set the
    // values a plane variable that is not read falls back on: with a refined level the gridding
    // that follows level 0 tags it (ErrorEst), which fills its ghost cells from the planes.
    // A restart, which also comes through here, reads them in InitData_post as before
    if (lev == 0 && input_bndry_planes && restart_chkfile.empty()) {
        read_first_bndry_planes(time);
    }

    // The EB factories of the new grids, which init_stuff defines the state with
    make_eb_factories(lev, ba, dm);

    auto& lev_new = vars_new[lev];
    auto& lev_old = vars_old[lev];

    //********************************************************************************************
    // This allocates all kinds of things, including but not limited to: solution arrays,
    //      terrain arrays, metric terms and base state.
    // *******************************************************************************************
    init_stuff(lev, ba, dm, lev_new, lev_old, base_state[lev], z_phys_nd[lev]);

    // init_stuff rebuilds the flux register on the lev-1 / lev interface, but the one on the
    // lev / lev+1 interface also holds this level's grids.  AmrMesh::MakeNewGrids (AMReX) builds
    // the levels one at a time and then, with iterate_on_new_grids, regenerates them all from
    // level 0 once the finest level exists; an intermediate level whose grids changed in that pass
    // comes through here a second time with the finer level already in place.  Rebuild that
    // register as RemakeLevel does, or it keeps the grids of the first pass and the first
    // YAFluxRegister::CrseAdd indexes it with this level's new boxes (erf-model/ERF#4988).
    if (lev < finest_level && !grids[lev+1].empty()) {
        make_flux_register(lev+1);
    }

    // init_stuff leaves map factors of 1.  A refined level with no init file of its own takes them
    // from the coarser level; do that now, before the initial data, the terrain metrics and the
    // initial projection use them (Interp2DArrays, called only after every level has been made,
    // does it again, to the same values).  Otherwise the initial momenta on this level are made
    // divergence-free with the wrong map factors, and the first step does not keep a uniform
    // scalar uniform (erf-model/ERF#4905).
    if (lev > 0 && !has_own_init_file(lev)) { interp_mapfac_from_coarse(lev); }

    if (auxiliary_inert_tracer) {
        auxiliary_inert_tracer->define(lev, ba, dm);
    }
    if (sbm_state_manager) {
        const double sbm_initial_time = restart_chkfile.empty()
                                            ? static_cast<double>(time)
                                            : t_new[lev];
        sbm_state_manager->define(lev, ba, dm, sbm_initial_time);
        for (int comp = 0; comp < static_cast<int>(solverChoice.sbm_fixture_initial_state.size()); ++comp) {
            sbm_state_manager->new_state_for_initialization(lev).setVal(
                solverChoice.sbm_fixture_initial_state[static_cast<std::size_t>(comp)], comp, 1, 0);
        }
        if (!solverChoice.sbm_fixture_initial_state_xhi.empty()) {
            const auto& upper_state = solverChoice.sbm_fixture_initial_state_xhi;
            Gpu::DeviceVector<Real> upper(upper_state.size());
            Gpu::copy(Gpu::hostToDevice, upper_state.begin(), upper_state.end(), upper.begin());
            const Real* upper_values = upper.data();
            const int x_lo = geom[lev].Domain().smallEnd(0);
            const int nx = geom[lev].Domain().length(0);
            auto& spectrum = sbm_state_manager->new_state_for_initialization(lev);
            for (MFIter mfi(spectrum); mfi.isValid(); ++mfi) {
                const auto values = spectrum.array(mfi);
                ParallelFor(mfi.validbox(), spectrum.nComp(),
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept {
                        if (2 * (i - x_lo) + 1 > nx) { values(i, j, k, n) = upper_values[n]; }
                    });
            }
            Gpu::streamSynchronize();
        }
#ifdef ERF_SBM_AMR_QUALIFICATION
        sbm_qualification_apply_initial_profile(lev);
#endif
        AMREX_ALWAYS_ASSERT(sbm_transport != nullptr);
        sbm_transport->define(lev, ba, dm);
        bind_sbm_amr_flux_registers(lev);
        if (lev > 0) { bind_sbm_amr_flux_registers(lev - 1); }
    }

    //********************************************************************************************
    // Land Surface Model
    // *******************************************************************************************
    // from_regrid = true: in MakeNewLevelFromScratch, atmospheric data is available before
    // the LSM is built, so prevent the surface-only initialization path from being selected.
    // source_is_raw_input: a file-less WRFInput level inherits SLM's raw wrfinput fields
    // from level 0, so that SLM converts them once on this level.
    make_lsm_at_level(lev, true, -1, solverChoice.init_type == InitType::WRFInput);

    // *******************************************************************************************
    // Urban Model
    // *******************************************************************************************
    const int urban_size = urban.Get_Data_Size();
    urban_data[lev].resize(urban_size);
    urban_flux[lev].resize(urban_size);
    if (solverChoice.urban_enabled_lev[lev] == 1) {
        urban_data_name.resize(urban_size);
        urban.Define(lev, solverChoice);
        if (solverChoice.urban_type != UrbanType::None) {
            urban.Init(lev, vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel],
                       vars_new[lev][Vars::yvel], Geom(lev), zero, *z_phys_nd[lev],
                       *land_type_lev[lev][0], *urb_frac_lev[lev][0]);
        }
        for (int mvar = 0; mvar < urban_size; ++mvar) {
            urban_data[lev][mvar] = urban.Get_Data_Ptr(lev, mvar);
            urban_data_name[mvar] = urban.Get_DataName(mvar);
            urban_flux[lev][mvar] = urban.Get_Flux_Ptr(lev, mvar);
        }
    }

    // ********************************************************************************************
    // Build the data structures for calculating diffusive/turbulent terms
    // ********************************************************************************************
    update_diffusive_arrays(lev, ba, dm);

    // ********************************************************************************************
    // Build the data structures for holding sea surface temps and skin temps
    // ********************************************************************************************
    sst_lev[lev].resize(1);     sst_lev[lev][0] = nullptr;
    tsk_lev[lev].resize(1);     tsk_lev[lev][0] = nullptr;

    // ********************************************************************************************
    // Thin immersed body
    // *******************************************************************************************
    init_thin_body(lev, ba, dm);

    // ********************************************************************************************
    // Initialize the integrator class
    // ********************************************************************************************
    initialize_integrator(lev, lev_new[Vars::cons],lev_new[Vars::xvel]);

    // ********************************************************************************************
    // Initialize the data itself
    // If (init_type == InitType::WRFInput) then we are initializing terrain and the initial data in
    //                                      the same call so we must call init_only before update_terrain_arrays
    // If (init_type != InitType::WRFInput) then we want to initialize the terrain before the initial data
    //                                      since we may need to use the grid information before constructing
    //                                      initial idealized data
    // ********************************************************************************************
    if (restart_chkfile.empty()) {
        if ( (solverChoice.init_type == InitType::WRFInput) || (solverChoice.init_type == InitType::Metgrid) )
        {
            AMREX_ALWAYS_ASSERT(solverChoice.terrain_type == TerrainType::StaticFittedMesh);
            //
            // Note that "time" here is elapsed time, and start_time is the start_time from wrfinput/metgrid files
            //
            if (nc_init_file[lev].empty()) {
                //
                // A refined level with no file of its own has no PH/PHB to build terrain
                // from, so its terrain must be interpolated from the coarser level FIRST --
                // the base state init_only builds is a function of the cell-centered heights
                // and cannot run before they exist.  (init_zphys interpolates from coarse
                // exactly when this level has no file, which is the same condition.)
                //
                init_zphys(lev, time);
                update_terrain_arrays(lev);
                make_physbcs(lev);
                init_only(lev, time);
            } else {
                //
                // A level that does have a file reads its terrain and its data in the same
                // pass, so init_only must come first here.
                //
                // Check if user requested interp_atmos_from_coarse but we're in MakeNewLevelFromScratch.
                // In this case, both levels are starting at the same time, so the atmospheric states
                // in the files should already be consistent. We ignore the flag and read from the file.
                if (solverChoice.interp_atmos_from_coarse && lev > 0 &&
                    solverChoice.init_type == InitType::WRFInput) {
                    if (ParallelDescriptor::IOProcessor()) {
                        amrex::Warning("erf.interp_atmos_from_coarse = true is set, but both levels are starting "
                                       "from scratch at the same time. The atmospheric state at level " + std::to_string(lev) +
                                       " will be read from the wrfinput file instead of interpolated from coarse. "
                                       "This option is intended for time-mismatched WRF input files or regridding, "
                                       "not for initial startup with consistent files.");
                    }
                }
                init_only(lev, time);
                init_zphys(lev, time);
                update_terrain_arrays(lev);
                make_physbcs(lev);
            }
        } else {
            //
            // Note that "time" here is elapsed time, and start_time = 0 when not using wrfinput/metgrid
            //
            init_zphys(lev, time);
            update_terrain_arrays(lev);
            // Note that for init_type != InitType::WRFInput and != InitType::Metgrid,
            // make_physbcs is called inside init_only
            init_only(lev, time);
        }
    } else {
        // If restarting from an input-sounding run, load the sounding again. It is
        // needed for nudging, and InitData_post also takes the surface temperature
        // and moisture of the surface layer from its reference values; without this
        // read those are zero on a restart, the surface layer sees a 0 K surface,
        // and the restarted run drifts from the uninterrupted one.
        if (lev == 0 && solverChoice.init_type == InitType::Input_Sounding)
        {
            if (input_sounding_data.input_sounding_file.empty()) {
                Error("input_sounding file name must be provided via input");
            }

            input_sounding_data.resize_arrays();

            // this will interpolate the input profiles to the nominal height levels
            // (ranging from 0 to the domain top)
            bool is_moist = (solverChoice.moisture_type != MoistureType::None);
            for (int n = 0; n < input_sounding_data.n_sounding_files; n++) {
                input_sounding_data.read_from_file(geom[lev], zlevels_stag[lev], n, is_moist);
            }

            input_sounding_data.set_start_time(start_time);

            // this will calculate the hydrostatically balanced density and pressure
            // profiles following WRF ideal.exe
            if (solverChoice.sounding_type == SoundingType::Ideal) {
                input_sounding_data.calc_rho_p(0);
            } else if (solverChoice.sounding_type == SoundingType::Isentropic ||
                       solverChoice.sounding_type == SoundingType::DryIsentropic) {
                input_sounding_data.assume_dry = (solverChoice.sounding_type == SoundingType::DryIsentropic);
                input_sounding_data.calc_rho_p_isentropic(0);
            }
        }

        // We re-create terrain_blanking on restart rather than storing it in the checkpoint,
        // exactly as a fresh start makes it (the almost-fluid cells cleared), so the restarted
        // run forces the same cells
        if (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
            solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
            // A restart rebuilds fitted building EB after z_phys is available. WRFInput also
            // restores building_heights before ReadCheckpointFile performs that rebuild.
            if (!defer_fitted_building_eb()) { make_terrain_blanking(lev); }
        }
    }

    // define_level (inside init_stuff) filled the two-stream SEB state with the scalar
    // defaults; a level that evolves it needs its parent's values instead, or it
    // radiates at erf.rad_t_sfc for its first step. The fill reads this level's land mask,
    // so it comes after init_only: with wrfinput the mask is read from the level's file or
    // taken from the parent there (init_from_wrfinput, Interp2DArrays), and until then it
    // holds erf.is_land of the level. Not on a restart: the parent holds the scalar
    // defaults here and the mask is still erf.is_land, and the checkpoint read sets the
    // state and the mask of every level afterwards.
    if (restart_chkfile.empty()) {
        fill_seb_from_coarse(lev);
        // With erf.radiation.seb_init_skin_from_file the land columns of a level that read
        // an initial file then start from that file's skin temperature. After the fill:
        // the level's own file is the finer source. A level with no file keeps the fill,
        // which reads the parent's skin that was set here a moment ago.
        init_seb_skin_from_file(lev);
        // With erf.radiation.seb_init_t_deep_from_file the same for the deep temperature,
        // from the file's TMN.
        init_seb_t_deep_from_file(lev);
        // With erf.radiation.seb_init_soil_moisture_from_file the same for the surface and
        // deep soil water, from the layer means of the file's SMOIS.
        init_seb_soil_moisture_from_file(lev);
    }

    // Initialize the non-cons auxiliary tracer only after the host atmospheric
    // density has been initialized from the selected problem configuration.
    if (auxiliary_inert_tracer) {
        AMREX_ALWAYS_ASSERT(detJ_cc[lev] != nullptr);
        AMREX_ALWAYS_ASSERT(mapfac[lev][MapFacType::m_x] != nullptr);
        AMREX_ALWAYS_ASSERT(mapfac[lev][MapFacType::m_y] != nullptr);
        std::string measure_diagnostic;
        if (!auxiliary_inert_tracer->rebuild_static_measure(
                lev, *detJ_cc[lev], *mapfac[lev][MapFacType::m_x],
                *mapfac[lev][MapFacType::m_y], measure_diagnostic)) {
            amrex::Abort("M2 auxiliary inert tracer static measure: " + measure_diagnostic);
        }
        auxiliary_inert_tracer->initialize(lev, lev_new[Vars::cons], geom[lev]);
    }
    // Checkpoint geometry is restored after this level-creation routine. Leave
    // the restart measure unready until ReadCheckpointFile rebuilds it from
    // the restored geometry and terrain metrics.
    if (sbm_transport && restart_chkfile.empty()) {
        AMREX_ALWAYS_ASSERT(detJ_cc[lev] != nullptr);
        AMREX_ALWAYS_ASSERT(mapfac[lev][MapFacType::m_x] != nullptr);
        AMREX_ALWAYS_ASSERT(mapfac[lev][MapFacType::m_y] != nullptr);
        std::string measure_diagnostic;
        if (!sbm_transport->rebuild_static_measure(
                lev, *detJ_cc[lev], *mapfac[lev][MapFacType::m_x],
                *mapfac[lev][MapFacType::m_y], measure_diagnostic)) {
            amrex::Abort("SBM M3 static mapped measure: " + measure_diagnostic);
        }
        if (!sbm_transport->admit_terrain_geometry(lev, *z_phys_nd[lev], measure_diagnostic)) {
            amrex::Abort(measure_diagnostic);
        }
    }

     // Read in tables needed for windfarm simulations
    // fill in Nturb multifab - number of turbines in each mesh cell
    // write out the vtk files for wind turbine location and/or
    // actuator disks
    #ifdef ERF_USE_WINDFARM
    if (solverChoice.windfarm_type != WindFarmType::None) {
        init_windfarm(lev);
    }
    #endif

    // ********************************************************************************************
    // Build the data structures for canopy model (depends upon z_phys)
    // ********************************************************************************************
    if (restart_chkfile.empty()) {
        if (solverChoice.do_forest_drag) {
            m_forest_drag[lev]->define_drag_field(ba, dm, geom[lev],
                                                  z_phys_cc[lev].get(), z_phys_nd[lev].get(),
                                                  solverChoice.forest_biophysics &&
                                                  solverChoice.forest_biophysics_heat, lev);
        }
    }

    //********************************************************************************************
    // Microphysics
    // *******************************************************************************************
    // Define first: the number of qmoist variables depends on it (the moisture tags)
    micro->Define(lev, solverChoice);
    int q_size  = micro->Get_Qmoist_Size(lev);
    qmoist[lev].resize(q_size);
    if (solverChoice.moisture_type != MoistureType::None)
    {
        micro->Init(lev, vars_new[lev][Vars::cons],
                    grids[lev], Geom(lev), zero,
                    z_phys_nd[lev], detJ_cc[lev]); // dummy dt value
        // Refresh the land/water mask pointer. Must be re-issued at every
        // micro->Init site: init_stuff rebuilds lmask_lev[lev][0], so a stale
        // pointer would dangle. No-op for every scheme except WDM6.
        micro->Set_Lmask(lev, (lmask_lev[lev].empty()) ? nullptr : lmask_lev[lev][0].get());
    }
    for (int mvar(0); mvar<qmoist[lev].size(); ++mvar) {
        qmoist[lev][mvar] = micro->Get_Qmoist_Ptr(lev,mvar);
    }

    //********************************************************************************************
    // Radiation
    // *******************************************************************************************
    if (solverChoice.rad_uses_interface())
    {
        rad[lev]->Init(geom[lev], ba, &vars_new[lev][Vars::cons]);
    }

    // ********************************************************************************************
    // If we are making a new level then the FillPatcher for this level hasn't been allocated yet
    // ********************************************************************************************
    if (lev > 0 && cf_width >= 0) {
        Construct_ERFFillPatchers(lev);
           Define_ERFFillPatchers(lev);
    }

    // A level made again by the second MakeNewGrids pass (see the flux register above) has the
    // finer level in place already.  That pass then tags the levels again from the finest down
    // (ErrorEst), and tagging level lev+1 fills its ghost cells from this level before tagging this
    // level has filled ours; a level made in the first pass was always tagged, and so filled, before
    // its finer level was made.  Fill this level's ghost cells now, as ErrorEst does; otherwise level
    // lev+1 takes zero density into its ghost cells, and the initial average-down and projection
    // read it (erf-model/ERF#4988).
    if (restart_chkfile.empty() && lev > 0 && lev < finest_level && !grids[lev+1].empty()) {
        FillPatchFineLevel(lev, time, {&lev_new[Vars::cons], &lev_new[Vars::xvel],
                                       &lev_new[Vars::yvel], &lev_new[Vars::zvel]},
                           {&lev_new[Vars::cons], &rU_new[lev], &rV_new[lev], &rW_new[lev]},
                           false, true);
    }

#ifdef ERF_USE_PARTICLES
    if (restart_chkfile.empty()) {
        if (lev == 0) {
            initializeTracers((ParGDBBase*)GetParGDB(),z_phys_nd,time);
        }
        // For lev > 0: particle redistribute is handled in timeStep() AFTER
        // regrid() completes, not here inside MakeNewLevelFromCoarse.
    }
#endif

    if (sbm_state_manager) {
        sbm_state_manager->project_to_core(lev, vars_new[lev][Vars::cons],
                                           solverChoice.moisture_indices.qc,
                                           solverChoice.moisture_indices.qr);
    }
}

// The microphysics fields a checkpoint carries (the surface precipitation accumulators) are
// running totals over the whole run, but micro->Init rebuilds them as zero.  A regrid must
// keep them just as a restart does, so we copy them out before micro->Init and back after.
static Vector<std::unique_ptr<MultiFab>>
save_qmoist_restart_vars (const Vector<MultiFab*>& qmoist_lev, const std::vector<int>& idx)
{
    Vector<std::unique_ptr<MultiFab>> saved;
    for (int i : idx) {
        const MultiFab* src = (i < qmoist_lev.size()) ? qmoist_lev[i] : nullptr;
        if (src == nullptr) { saved.push_back(nullptr); continue; }
        saved.push_back(std::make_unique<MultiFab>(src->boxArray(), src->DistributionMap(),
                                                   src->nComp(), 0));
        MultiFab::Copy(*saved.back(), *src, 0, 0, src->nComp(), 0);
    }
    return saved;
}

// Fill an accumulator rebuilt by micro->Init on new grids: cells the old grids covered keep
// their old value, and the rest take the coarse level's value (piecewise constant).  The
// accumulators live in the bottom layer of cells, so only that layer is filled from coarse.
namespace erf_detail_MakeNewLevel {
void
fill_qmoist_restart_var (MultiFab& dst, const MultiFab* old_mf, const MultiFab* crse_mf,
                         const Geometry& crse_geom, const Geometry& fine_geom, const IntVect& ratio)
{
    const int ncomp = dst.nComp();
    if (crse_mf != nullptr) {
        MultiFab tmp(dst.boxArray(), dst.DistributionMap(), ncomp, 0);
        Vector<BCRec> bcs(ncomp); // unused by pc_interp, which needs no coarse ghost cells
        for (int n = 0; n < ncomp; ++n) {
            for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                bcs[n].setLo(dir, BCType::foextrap);
                bcs[n].setHi(dir, BCType::foextrap);
            }
        }
        InterpFromCoarseLevel(tmp, IntVect(0), IntVect(0), *crse_mf, 0, 0, ncomp,
                              crse_geom, fine_geom, ratio, &pc_interp, bcs, 0);
        const int klo = fine_geom.Domain().smallEnd(2);
        for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box bx = mfi.tilebox();
            if (bx.smallEnd(2) > klo) { continue; }
            bx.setBig(2, klo);
            const auto& dst_arr = dst.array(mfi);
            const auto& tmp_arr = tmp.const_array(mfi);
            ParallelFor(bx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
            {
                dst_arr(i,j,k,n) = tmp_arr(i,j,k,n);
            });
        }
    }
    if (old_mf != nullptr) { dst.ParallelCopy(*old_mf, 0, 0, ncomp); }
    dst.FillBoundary(fine_geom.periodicity());
}

// Fill the lagged microphysical heating (erf.lagged_mp_heating) on new grids: cells the old
// grids covered keep their old value, and the rest take the coarse level's (piecewise
// constant). It is a rate, so the different time steps of the levels do not matter.
void
fill_mp_heating (MultiFab& dst, const MultiFab* old_mf, const MultiFab* crse_mf,
                 const Geometry& crse_geom, const Geometry& fine_geom, const IntVect& ratio)
{
    dst.setVal(0.0);
    if (crse_mf != nullptr) {
        Vector<BCRec> bcs(1); // unused by pc_interp, which needs no coarse ghost cells
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            bcs[0].setLo(dir, BCType::foextrap);
            bcs[0].setHi(dir, BCType::foextrap);
        }
        InterpFromCoarseLevel(dst, IntVect(0), IntVect(0), *crse_mf, 0, 0, 1,
                              crse_geom, fine_geom, ratio, &pc_interp, bcs, 0);
    }
    if (old_mf != nullptr) { dst.ParallelCopy(*old_mf, 0, 0, 1); }
}
} // namespace erf_detail_MakeNewLevel
using namespace erf_detail_MakeNewLevel;

// Make a new level using provided BoxArray and DistributionMapping and
// fill with interpolated coarse level data (overrides the pure virtual function in AmrCore)
// regrid  --> RemakeLevel            (if level already existed)
// regrid  --> MakeNewLevelFromCoarse (if adding new level)
void
ERF::MakeNewLevelFromCoarse (int lev, Real time, const BoxArray& ba,
                             const DistributionMapping& dm)
{
    if_level_creation_time[lev] = time;
    // A new level: its radiative fluxes are zero until its first radiation call
    if (static_cast<int>(rad_fluxes_filled.size()) <= lev) { rad_fluxes_filled.resize(lev+1, 0); }
    rad_fluxes_filled[lev] = 0;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!auxiliary_inert_tracer,
        "M2 auxiliary inert tracer fixture does not support coarse-to-fine initialization");
    //
    // Note that "time" here is elapsed time
    //
    AMREX_ALWAYS_ASSERT(lev > 0);
    bool lsm_initialized = false;
#ifdef ERF_USE_NETCDF
    [[maybe_unused]] bool use_surface_only = false;
#endif

    if (verbose) {
        amrex::Print() <<" NEW BA FROM COARSE AT LEVEL " << lev << " " << ba << std::endl;
    }

    //
    // Grow the subdomains vector and build the subdomains vector at this level
    //
    subdomains.resize(lev+1);
    //
    // Create subdomains at each level within the domain such that
    // 1) all boxes in a given subdomain are "connected"
    // 2) no boxes in a subdomain touch any boxes in any other subdomain
    //
    make_subdomains(ba.simplified_list(), subdomains[lev]);

    // ****************************************************************************************
    // Define grids[lev]/dmap[lev] to be the passed-in ba/dm *before* usage.
    //
    // AmrCore::regrid does not call SetBoxArray/SetDistributionMap for this new level
    // until MakeNewLevelFromCoarse returns, so grids[lev]/dmap[lev] are still empty here.
    // Any subsequent calls that utilize grids[lev]/dmap[lev] will then fail (e.g. the
    // anelastic or pseudo-incompressible velocity projection below).
    // ****************************************************************************************
    SetBoxArray(lev, ba);
    SetDistributionMap(lev, dm);

    if (lev == 0) init_bcs();

    // The EB factories of the new grids, which init_stuff defines the state with: built here,
    // before it, as in MakeNewLevelFromScratch (erf-model/ERF#5033)
    make_eb_factories(lev, ba, dm);

    //********************************************************************************************
    // This allocates all kinds of things, including but not limited to: solution arrays,
    //      terrain arrays, ba2d, metric terms and base state.
    // *******************************************************************************************
    init_stuff(lev, ba, dm, vars_new[lev], vars_old[lev], base_state[lev], z_phys_nd[lev]);

    // The lagged microphysical heating of the new level, from the coarse level's
    if (mp_preview_at(lev)) {
        fill_mp_heating(*mp_heating[lev], nullptr, mp_heating[lev-1].get(),
                        geom[lev-1], geom[lev], refRatio(lev-1));
    }

    // init_stuff leaves map factors of 1.  A level with no init file of its own takes them from
    // the coarser level; do that now, as MakeNewLevelFromScratch and RemakeLevel do, so they are
    // in place for the detJ average-down below (average_down_detJ reads them).  Interp2DArrays,
    // further down, does it again, to the same values.
    if (!has_own_init_file(lev)) { interp_mapfac_from_coarse(lev); }

    // FillCoarsePatch fills the faces of the new level that touch fluid.  A face between two
    // covered cells it leaves as it is, so start every face at rest, as the initial state of a
    // level made from scratch is there, rather than at init_stuff's placeholder
    // (erf-model/ERF#5033)
    if (solverChoice.terrain_type == TerrainType::EB) {
        for (int var_idx : {Vars::xvel, Vars::yvel, Vars::zvel}) {
            vars_new[lev][var_idx].setVal(zero);
            vars_old[lev][var_idx].setVal(zero);
        }
    }

    // init_stuff starts the time averages of this new level empty; give them the coarse
    // level's averages and window instead
    if (solverChoice.time_avg_vel) {
        t_avg_cnt[lev] = t_avg_cnt[lev-1];
        fill_time_average_sum(*vel_t_avg[lev], nullptr, t_avg_cnt[lev],
                              vel_t_avg[lev-1].get(), t_avg_cnt[lev-1],
                              geom[lev-1], geom[lev], refRatio(lev-1));
    }
    if (solverChoice.compute_mean_vars) {
        t_mean_cnt[lev] = t_mean_cnt[lev-1];
        fill_time_average_sum(*interval_means[lev], nullptr, t_mean_cnt[lev],
                              interval_means[lev-1].get(), t_mean_cnt[lev-1],
                              geom[lev-1], geom[lev], refRatio(lev-1));
    }

    //
    // Note that t_new = time here is elapsed time
    //
    t_new[lev] = time;
    t_old[lev] = time - bogus_large_value;

    // A delayed real-data nest with its own file has not read that file yet. Its first z_phys
    // is only provisional, so do not make its fitted building EB until the read below has
    // supplied the final terrain and, for WRFInput, building_heights.
    const bool fitted_buildings_wait_for_file =
        defer_fitted_building_eb() && has_own_init_file(lev);
    init_zphys(lev, time, !fitted_buildings_wait_for_file);
    update_terrain_arrays(lev);

#ifdef ERF_USE_WINDFARM
    // Nturb, SMark and vars_windfarm were just allocated on the new grids by init_stuff (#5164)
    if (solverChoice.windfarm_type != WindFarmType::None) {
        fill_windfarm_markers(lev);
    }
#endif

    //
    // Make sure that detJ is the average of the data on a finer level if there is one
    //     *and* if there is two-way coupling
    //
    if ( (SolverChoice::mesh_type != MeshType::ConstantDz) && (solverChoice.coupling_type == CouplingType::TwoWay) ) {
        // NOTE: z_phys_cc is deliberately NOT averaged down.  Every level's base state is
        //       built to be in discrete hydrostatic balance against that level's own
        //       cell-centered heights, so replacing the coarse heights with the average of
        //       the fine ones -- after the base states have already been built -- leaves the
        //       coarse base state out of balance with the heights the dycore then uses for
        //       vertical gradients, Rayleigh damping and the sponge zones.  z_phys_cc is also
        //       derived from z_phys_nd, which is not averaged down either, so averaging only
        //       the cell-centered heights made the two disagree inside the refined region.
        //
        //       detJ IS still averaged down: AverageDownTo weights (rho S) by the cell volume
        //       detJ_cc/(m_x m_y) before averaging and divides by it afterwards, so the coarse
        //       volume must be the mean of the fine ones (average_down_detJ) for that
        //       average-down to telescope, stay conservative and keep a uniform value uniform.
        for (int crse_lev = lev-1; crse_lev >= 0; crse_lev--) {
            average_down_detJ(crse_lev);

            //
            // Keep the halo in step with the valid cells we just replaced.  The coarse detJ
            // under this level is now the average of the fine one, but its ghost cells still
            // hold what the coarse terrain alone gave, and the two differ in the last bits.
            // InitData_post does this FillBoundary after its own average-down, so without it
            // here a restart -- which goes through InitData_post -- does not reproduce the
            // run it continues.
            //
            detJ_cc[crse_lev]->FillBoundary(geom[crse_lev].periodicity());
        }
    }

    // ********************************************************************************************
    // Build the data structures for canopy model (depends upon z_phys)
    // ********************************************************************************************
    if (solverChoice.do_forest_drag) {
        m_forest_drag[lev]->define_drag_field(ba, dm, geom[lev],
                                              z_phys_cc[lev].get(), z_phys_nd[lev].get(),
                                              solverChoice.forest_biophysics &&
                                              solverChoice.forest_biophysics_heat, lev);
    }

    //********************************************************************************************
    // Radiation
    // *******************************************************************************************
    if (solverChoice.rad_uses_interface())
    {
        rad[lev]->Init(geom[lev], ba, &vars_new[lev][Vars::cons]);
    }

    // *****************************************************************************************************
    // Initialize the boundary conditions (after initializing the terrain but before calling
    //     initHSE or FillCoarsePatch)
    // *****************************************************************************************************
    make_physbcs(lev);

    // ********************************************************************************************
    // Update the base state at this level by interpolation from coarser level
    // ********************************************************************************************
    InterpFromCoarseLevel(base_state[lev], base_state[lev].nGrowVect(),
                          IntVect(0,0,0), // do not fill ghost cells outside the domain
                          base_state[lev-1], 0, 0, base_state[lev].nComp(),
                          geom[lev-1], geom[lev],
                          refRatio(lev-1), &cell_cons_interp,
                          domain_bcs_type, BCVars::cons_bc);

    // Impose bc's outside the domain
    (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());

    //********************************************************************************************
    // Microphysics
    // *******************************************************************************************
    // Define first: the number of qmoist variables depends on it (the moisture tags)
    micro->Define(lev, solverChoice);
    int q_size  = micro->Get_Qmoist_Size(lev);
    qmoist[lev].resize(q_size);
    if (solverChoice.moisture_type != MoistureType::None)
    {
        micro->Init(lev, vars_new[lev][Vars::cons],
                    grids[lev], Geom(lev), zero,
                    z_phys_nd[lev], detJ_cc[lev]); // dummy dt value
        // Refresh the land/water mask pointer. Must be re-issued at every
        // micro->Init site: init_stuff rebuilds lmask_lev[lev][0], so a stale
        // pointer would dangle. No-op for every scheme except WDM6.
        micro->Set_Lmask(lev, (lmask_lev[lev].empty()) ? nullptr : lmask_lev[lev][0].get());
    }
    for (int mvar(0); mvar<qmoist[lev].size(); ++mvar) {
        qmoist[lev][mvar] = micro->Get_Qmoist_Ptr(lev,mvar);
    }

    // A new level takes the accumulated precipitation of the coarse level beneath it
    {
        std::vector<int> qmoist_keep_idx;
        std::vector<std::string> qmoist_keep_names;
        micro->Get_Qmoist_Restart_Vars(lev, solverChoice, qmoist_keep_idx, qmoist_keep_names);
        for (int i : qmoist_keep_idx) {
            if (i < qmoist[lev].size() && qmoist[lev][i] && i < qmoist[lev-1].size() && qmoist[lev-1][i]) {
                fill_qmoist_restart_var(*qmoist[lev][i], nullptr, qmoist[lev-1][i],
                                        geom[lev-1], geom[lev], refRatio(lev-1));
            }
        }
    }

    // ********************************************************************************************
    // Build the data structures for calculating diffusive/turbulent terms
    // ********************************************************************************************
    update_diffusive_arrays(lev, ba, dm);

    // ********************************************************************************************
    // Build the data structures for holding sea surface temps and skin temps
    // ********************************************************************************************
    sst_lev[lev].resize(1);     sst_lev[lev][0] = nullptr;
    tsk_lev[lev].resize(1);     tsk_lev[lev][0] = nullptr;

    // ********************************************************************************************
    // Fill data at the new level by interpolation from the coarser level
    // Note that internal to FillCoarsePatch we will convert velocity to momentum,
    //      then interpolate momentum, then convert momentum back to velocity
    // Also note that FillCoarsePatch is hard-wired to act only on lev_new at coarse and fine
    // ********************************************************************************************

#ifdef ERF_USE_NETCDF
    if ( ( (solverChoice.init_type == InitType::WRFInput) || (solverChoice.init_type == InitType::Metgrid) ) &&
         !nc_init_file[lev].empty() )
    {
        // Just making sure that ghost cells aren't uninitialized...
        vars_new[lev][Vars::cons].setVal(0.0); vars_old[lev][Vars::cons].setVal(0.0);
        vars_new[lev][Vars::xvel].setVal(0.0); vars_old[lev][Vars::xvel].setVal(0.0);
        vars_new[lev][Vars::yvel].setVal(0.0); vars_old[lev][Vars::yvel].setVal(0.0);
        vars_new[lev][Vars::zvel].setVal(0.0); vars_old[lev][Vars::zvel].setVal(0.0);

        AMREX_ALWAYS_ASSERT(solverChoice.terrain_type == TerrainType::StaticFittedMesh);

        //
        // CHOOSE INITIALIZATION PATH:
        // If interp_atmos_from_coarse is enabled for a finer level with WRFInput,
        // read only surface fields from wrfinput and interpolate atmospheric state from coarse.
        // Metgrid files only contain surface data anyway, so use_surface_only doesn't apply.
        //
        use_surface_only = solverChoice.interp_atmos_from_coarse && (lev > 0) &&
                           (solverChoice.init_type == InitType::WRFInput);

        // Tell advance_radiation whether this level's atmospheric state is about to come from
        // FillCoarsePatch, in which case it must interpolate the radiation fields from the
        // parent for one step rather than run RRTMGP on a state that is not yet consistent.
        if (static_cast<int>(rad_interp_from_coarse_pending.size()) <= lev) {
            rad_interp_from_coarse_pending.resize(lev+1, 0);
        }
        rad_interp_from_coarse_pending[lev] = use_surface_only ? 1 : 0;

        // SLM must allocate its exposed fields before ERF reads the level's own file into
        // them (init_from_wrfinput, init_lsm_from_metgrid), whether or not the atmospheric
        // state comes from the file too: a nest whose file starts after level 0 is made here,
        // during the run (erf-model/ERF#5559). With its own file the level takes nothing from
        // its parent, as in MakeNewLevelFromScratch, which also builds SLM before the read.
        // SLM::Init takes only the layout of the still-empty state here, not its values: the
        // canopy is set from the air by init_wrfinput_vars on the level's first
        // Update_Lsm_Vars (a new SLM starts with first_step), after the state is filled, and
        // the reference height from the terrain on its first Advance (initialize_zrefxy).
        // NoahMP initialization remains deferred until the atmospheric state has been filled
        // from coarse.
        if (solverChoice.lsm_type == LandSurfaceType::SLM) {
            make_lsm_at_level(lev, false, lev-1, false, true);
            lsm_initialized = true;
        }

        if (solverChoice.init_type == InitType::Metgrid) {
            init_from_metgrid(lev);
        } else if (solverChoice.init_type == InitType::WRFInput) {
            if (use_surface_only) {
                amrex::Print() << "Using interp_atmos_from_coarse mode at level " << lev << ":\n";
                amrex::Print() << "  - Reading surface fields from wrfinput\n";
                amrex::Print() << "  - Atmospheric state will be interpolated from level " << lev-1 << "\n";
                init_from_wrfinput(lev, *mf_PSFC[lev], /*read_atmos_state*/ false);
            } else {
                init_from_wrfinput(lev, *mf_PSFC[lev]);
            }
        }
        init_zphys(lev, time);
        update_terrain_arrays(lev);

        // The telescoping detJ average-down above (after the first
        // init_zphys/update_terrain_arrays call) ran before this level's terrain was
        // read from its file, when detJ_cc[lev] still held the init_stuff placeholder
        // of one -- so it stamped 1.0 into the coarse detJ under this level's
        // footprint. Repeat it now that the real fine detJ exists: AverageDownTo
        // weights (rho S) by the cell volume detJ_cc/(m_x m_y) before averaging and
        // divides by the coarse volume afterwards, so a coarse volume that is not the
        // mean of the fine ones (let alone a placeholder ~9x too large) scales every
        // covered coarse cell wrongly on the first two-level step.
        if ( (SolverChoice::mesh_type != MeshType::ConstantDz) &&
             (solverChoice.coupling_type == CouplingType::TwoWay) ) {
            for (int crse_lev = lev-1; crse_lev >= 0; crse_lev--) {
                average_down_detJ(crse_lev);

                // Keep the halo in step with the valid cells we just replaced (see the note on
                // the first average-down in MakeNewLevelFromCoarse).
                detJ_cc[crse_lev]->FillBoundary(geom[crse_lev].periodicity());
            }
        }

        make_physbcs(lev);

        dz_min[lev] = (*detJ_cc[lev]).min(0) * geom[lev].CellSize(2);

        //
        // If we used surface-only init, we need to rebuild the base state and
        // interpolate the atmospheric state from coarse (just like a level with no init file)
        //
        if (use_surface_only) {
            // Rebuild base state from wrfinput on top of the fine terrain
            rebuild_base_state_from_wrfinput(lev, base_state[lev]);
            (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());

            // Interpolate atmospheric state from coarse level.
            // NOTE: This creates thermodynamically inconsistent data because ρ, θ, qv are
            // interpolated independently. We rely on:
            // 1. Skipping radiation on the first timestep (see ERF_AdvanceRadiation.cpp)
            // 2. Letting dynamics equilibrate the state on the first timestep
            FillCoarsePatch(lev, time);

        }

    } else {
#endif

#ifdef ERF_USE_NETCDF
    //
    // A WRFInput level created by refinement rather than read from a file: build its base
    // state by the same construction level 0 used, on top of the coarse interpolation done
    // above.
    //
    if ( (solverChoice.init_type == InitType::WRFInput) && nc_init_file[lev].empty() ) {
        rebuild_base_state_from_wrfinput(lev, base_state[lev]);
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
    }
#endif

    //
    // Rebuild the base state on this level's grids rather than keep the interpolation
    // above, which is out of hydrostatic balance next to the walls (erf-model/ERF#5236)
    //
    rebuild_base_state(lev);

    //
    // Interpolate the solution data
    //
    FillCoarsePatch(lev, time);

    //
    // Interpolate the 2D arrays at the lower boundary
    // Note that ba2d is constructed already in init_stuff, but we have not yet defined dmap[lev]
    // so we must explicitly pass dm.
    Interp2DArrays(lev,ba2d[lev],dm);

    // The wrfinput land and soil fields: a level without a file of its own takes those of
    // level lev-1. A level that has just read its own file keeps what the file gave.
    wrf_surface_fields.remake(lev, ba2d[lev], dm, geom[lev].periodicity(), refRatio(lev-1),
                              !has_own_init_file(lev), verbose);

    // Populate dz_min for dynamically-created fine levels (non-terrain path).
    if (static_cast<int>(dz_min.size()) <= lev) { dz_min.resize(lev+1); }
    dz_min[lev] = geom[lev].CellSize(2);
    if ( SolverChoice::mesh_type != MeshType::ConstantDz && detJ_cc[lev] ) {
        dz_min[lev] *= (*detJ_cc[lev]).min(0);
    }
#ifdef ERF_USE_NETCDF
    }
#endif

    // define_level (inside init_stuff) filled the two-stream SEB state with the scalar
    // defaults; a level that evolves it needs its parent's values instead, or it
    // radiates at erf.rad_t_sfc for its first step. The fill reads this level's land mask,
    // so it comes after both branches above: a level with its own wrfinput or metgrid file
    // has read its mask, and a wrfinput level with no file has taken its parent's
    // (Interp2DArrays). Until then the mask holds erf.is_land of the level. RemakeLevel has
    // the same order.
    fill_seb_from_coarse(lev);

    // define_level also wrote the one albedo and emissivity of the inputs; with
    // erf.radiation.seb_albedo_from_file or seb_emissivity_from_file the level holds the
    // file's fields again from here, which remake above has put on these grids.
    apply_seb_surface_maps(lev);

    // ********************************************************************************************
    // Initialize the integrator class
    // ********************************************************************************************
    dt_mri_ratio[lev] = dt_mri_ratio[lev-1];
    initialize_integrator(lev, vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel]);

    // ********************************************************************************************
    // If we are making a new level then the FillPatcher for this level hasn't been allocated yet
    // ********************************************************************************************
    if (lev > 0 && cf_width >= 0) {
        Construct_ERFFillPatchers(lev);
           Define_ERFFillPatchers(lev);
    }

    // ********************************************************************************************
    // For anelastic or pseudo-incompressible levels created from coarse (either on restart or during
    // a run), project the interpolated velocity to enforce the level's divergence constraint. This
    // initializes gradp[lev] via the pressure projection, which is where these levels get their
    // pressure gradient, handling both the case where lev-1 also projects and the hybrid case
    // (compressible lev-1) where there is no coarse gradp to interpolate.
    // FillPatchers must be constructed above before this call. pp_inc is scratch; zero afterward.
    // ********************************************************************************************
    if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
        double dummy_dt = 1.0;
        project_initial_velocity(lev, time, dummy_dt);
        pp_inc[lev].setVal(0.0);
    }

    //********************************************************************************************
    // Land Surface Model - setup data structures
    // *******************************************************************************************
    if (!lsm_initialized) {
        bool initialize_now = false;
#ifdef ERF_USE_NETCDF
        // NoahMP needs the atmospheric state supplied by FillCoarsePatch above,
        // but must not be deferred a second time after that state is available.
        initialize_now = use_surface_only &&
                         solverChoice.lsm_type == LandSurfaceType::NOAHMP;
#endif
        make_lsm_at_level(lev, false, lev-1, false, initialize_now);
    }

    // *******************************************************************************************
    // Urban Model
    // *******************************************************************************************
    const int urban_size = urban.Get_Data_Size();
    urban_data[lev].resize(urban_size);
    urban_flux[lev].resize(urban_size);
    if (solverChoice.urban_enabled_lev[lev] == 1) {
        urban_data_name.resize(urban_size);
        urban.Define(lev, solverChoice);
        if (solverChoice.urban_type != UrbanType::None) {
            urban.Init(lev, vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel],
                       vars_new[lev][Vars::yvel], Geom(lev), zero, *z_phys_nd[lev],
                       *land_type_lev[lev][0], *urb_frac_lev[lev][0]);
        }
        for (int mvar = 0; mvar < urban_size; ++mvar) {
            urban_data[lev][mvar] = urban.Get_Data_Ptr(lev, mvar);
            urban_data_name[mvar] = urban.Get_DataName(mvar);
            urban_flux[lev][mvar] = urban.Get_Flux_Ptr(lev, mvar);
        }
    }

    // Update Surface Model arrays for this new level
    //
    // Every level is added to the surface model, even one without surface physics (provider
    // mode None), so that it always holds finest_level+1 levels: ClearLevel removes levels
    // unconditionally, and level loops and the checkpoint index every level that exists.
    if (m_SurfaceModel) {
        m_SurfaceModel->initialize_for_level(lev, grids[lev], geom[lev], dmap[lev], lmask_lev[lev], domain_bcs_type, refRatio());

        if (solverChoice.lsm_type != LandSurfaceType::None) {
            m_SurfaceModel->set_model_data(lev, lsm_data[lev], lsm_data_name, SurfaceModelType::LAND);
            m_SurfaceModel->set_model_fluxes(lev, lsm_flux[lev], lsm_flux_name, SurfaceModelType::LAND);
            if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                m_SurfaceModel->set_field_map_pointers("olen", lev,
                                                       lsm_flux[lev][lsm.Get_FluxIdx(lev, "olen")], nullptr);
            }
        }

        if (solverChoice.urban_type != UrbanType::None && solverChoice.urban_enabled_lev[lev] == 1) {
            m_SurfaceModel->set_model_data(lev, urban_data[lev], urban_data_name, SurfaceModelType::URBAN);
        }

        m_SurfaceModel->calculate_weight_average(lev, urb_frac_lev[lev][0].get());
    }

    // ********************************************************************************************
    // Create the SurfaceLayer arrays at this (new) level
    // ********************************************************************************************
    apply_custom_binary_surface_data(lev, true);
    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
        if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
            AMREX_ALWAYS_ASSERT(m_SurfaceLayer[ori]);
            Vector<MultiFab*> mfv_old = {&vars_old[lev][Vars::cons], &vars_old[lev][Vars::xvel],
                                         &vars_old[lev][Vars::yvel], &vars_old[lev][Vars::zvel]};
            m_SurfaceLayer[ori]->make_SurfaceLayer_at_level(lev,lev+1,
                                                            mfv_old, Theta_prim[lev], Qv_prim[lev],
                                                            Qr_prim[lev], z_phys_nd[lev],
                                                            Hwave[lev].get(), Lwave[lev].get(), eddyDiffs_lev[lev].get(),
                                                            lsm_data[lev], lsm_data_name, lsm_flux[lev], lsm_flux_name,
                                                            sst_lev[lev], tsk_lev[lev], lmask_lev[lev], &mapfac[lev]);
        }
    }
    // The land roughness of each column from its land-use category (land_type_lev, just
    // filled from the level below): make_SurfaceLayer_at_level has set one z0.
    apply_seb_roughness_map(lev);

    // ********************************************************************************************
    // The RANS wall distance on the new grids: init_stuff reset it to bogus_large_value
    // ********************************************************************************************
    make_wall_dist(lev);

    // ********************************************************************************************
    // Set up the Rayleigh damping vectors at this (new) level
    // ********************************************************************************************
    if (solverChoice.dampingChoice.rayleigh_damp_U ||solverChoice.dampingChoice.rayleigh_damp_V ||
        solverChoice.dampingChoice.rayleigh_damp_W ||solverChoice.dampingChoice.rayleigh_damp_T)
    {
        initRayleigh_at_level(lev);
    }

    // The input-sponge profiles of this (new) level; the input sponge file is already read
    if (solverChoice.spongeChoice.sponge_type == SpongeType::Input_Sponge) {
        initSponge_at_level(lev);
        setSpongeRef_at_level(lev);
    }

    if (sbm_state_manager) {
        init_sbm_level_from_coarse(lev, time, ba, dm);
    }

    // The custom forcing of this (new) level, on its grids
    init_custom_forcing(lev, time);

}

// Copy the maps of level lev's own init file before the level's first regrid (erf.regrid_keep_file_maps)
void
ERF::save_file_maps (int lev)
{
    if (!regrid_keep_file_maps || lev == 0 || !has_own_init_file(lev) || has_file_maps(lev)) { return; }
    Box level_box = vars_new[lev][Vars::cons].boxArray().minimalBox();
    level_box.setRange(2, 0);
#ifdef ERF_USE_NETCDF
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(solverChoice.init_type == InitType::WRFInput,
        "erf.regrid_keep_file_maps needs erf.init_type = WRFInput");
    Box file_box = wrfinput_file_box(lev, 0);
    file_box.setRange(2, 0);
    if (!level_box.contains(file_box)) {
        Print() << "Region of " << nc_init_file[lev][0] << ": " << file_box << ", level " << lev << ": " << level_box << "\n";
        Abort("erf.regrid_keep_file_maps: the level must cover the whole region of its init file until its first"
              " regrid, or restart from a checkpoint that holds the maps");
    }
#endif
    if (static_cast<int>(file_maps.size()) <= max_level) { file_maps.resize(max_level+1); }
    FileMaps& m = file_maps[lev];
    auto keep = [] (const std::unique_ptr<MultiFab>& src) -> std::unique_ptr<MultiFab> {
        if (!src) { return nullptr; }
        auto dst = std::make_unique<MultiFab>(src->boxArray(), src->DistributionMap(), 1, src->nGrowVect());
        MultiFab::Copy(*dst, *src, 0, 0, 1, src->nGrowVect());
        return dst;
    };
    auto ikeep = [] (const iMultiFab* src) -> std::unique_ptr<iMultiFab> {
        if (!src) { return nullptr; }
        auto dst = std::make_unique<iMultiFab>(src->boxArray(), src->DistributionMap(), 1, src->nGrowVect());
        iMultiFab::Copy(*dst, *src, 0, 0, 1, src->nGrowVect());
        return dst;
    };
    auto first = [] (const Vector<std::unique_ptr<iMultiFab>>& v) { return v.empty() ? nullptr : v[0].get(); };
    m.z_nd    = keep(z_phys_nd[lev]);
    m.psfc    = keep(mf_PSFC[lev]);
    m.lat     = keep(lat_m[lev]);
    m.lon     = keep(lon_m[lev]);
    m.sin_phi = keep(sinPhi_m[lev]);
    m.cos_phi = keep(cosPhi_m[lev]);
#ifdef ERF_USE_NETCDF
    const bool sst_varies = !nc_low_file.empty();
#else
    const bool sst_varies = false;
#endif
    if (!sst_varies) {
        if (!sst_lev[lev].empty()) { m.sst = keep(sst_lev[lev][0]); }
        if (!tsk_lev[lev].empty()) { m.tsk = keep(tsk_lev[lev][0]); }
    }
    for (const auto& mf : mapfac[lev]) { m.mapfac.push_back(keep(mf)); }
    m.lmask            = ikeep(first(lmask_lev[lev]));
    m.underlying_lmask = ikeep(underlying_lmask_lev[lev].get());
    m.land_type        = ikeep(first(land_type_lev[lev]));
    m.soil_type        = ikeep(first(soil_type_lev[lev]));
    m.saved = true;
    Print() << "erf.regrid_keep_file_maps: kept the terrain and land maps of level " << lev << " over " << level_box << "\n";
}

// Write the kept maps of level lev to a checkpoint; nothing before the level's first regrid
void
ERF::write_file_maps (int lev, const std::string& checkpointname) const
{
    if (!has_file_maps(lev)) { return; }
    const FileMaps& m = file_maps[lev];
    auto name = [&] (const std::string& map) {
        return MultiFabFileFullPrefix(lev, checkpointname, "Level_", "FileMap_" + map);
    };
    auto write = [&] (const std::unique_ptr<MultiFab>& mf, const std::string& map) {
        if (mf) { VisMF::Write(*mf, name(map)); }
    };
    auto iwrite = [&] (const std::unique_ptr<iMultiFab>& mf, const std::string& map) {
        if (!mf) { return; }
        const MultiFab as_real = amrex::ToMultiFab(*mf);
        VisMF::Write(as_real, name(map));
    };
    write(m.z_nd, "z_nd");
    write(m.psfc, "psfc");
    write(m.lat, "lat");
    write(m.lon, "lon");
    write(m.sin_phi, "sin_phi");
    write(m.cos_phi, "cos_phi");
    write(m.sst, "sst");
    write(m.tsk, "tsk");
    for (int i = 0; i < m.mapfac.size(); ++i) { write(m.mapfac[i], "mapfac" + std::to_string(i)); }
    iwrite(m.lmask, "lmask");
    iwrite(m.underlying_lmask, "underlying_lmask");
    iwrite(m.land_type, "land_type");
    iwrite(m.soil_type, "soil_type");
}

// On a restart, with erf.regrid_keep_file_maps: read the kept maps from the checkpoint, and mark the init
// files of the levels it holds as read, as they are in the run that wrote it. Without that mark ErrorEst
// would tag the whole region of the file again at the first regrid instead of following the fire.
void
ERF::restore_file_maps ()
{
#ifdef ERF_USE_NETCDF
    if (!regrid_keep_file_maps || solverChoice.init_type != InitType::WRFInput) { return; }
    for (int lev = 1; lev <= finest_level; ++lev) {
        if (!has_own_init_file(lev) || nc_init_file[lev].size() != 1) { continue; }

        Box file_box = wrfinput_file_box(lev, 0);
        have_read_nc_init_file[lev][0]   = 1;
        have_tagged_nc_init_file[lev][0] = 1;
        if (boxes_at_level[lev].empty()) {
            // The box ErrorEst would have made from the file: all of its region, over the depth of the parent
            const Box& parent = geom[lev-1].Domain();
            Box whole = file_box;
            whole.setSmall(2, amrex::max(whole.smallEnd(2), parent.smallEnd(2)));
            whole.setBig  (2, amrex::min(whole.bigEnd(2),   parent.bigEnd(2)));
            whole.refine(IntVect(1, 1, ref_ratio[lev-1][2]));
            boxes_at_level[lev].push_back(whole);
            num_boxes_at_level[lev] = 1;
        }

        auto name = [&] (const std::string& map) {
            return MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "FileMap_" + map);
        };
        if (!erf_checkpoint::file_exists_on_io(name("z_nd") + "_H")) {
            // Written before the level's first regrid: save_file_maps takes the maps from the level itself
            Box level_box = grids[lev].minimalBox();
            file_box.setRange(2, 0); level_box.setRange(2, 0);
            if (!level_box.contains(file_box)) {
                Abort("erf.regrid_keep_file_maps: level " + std::to_string(lev) + " of the checkpoint " + restart_chkfile +
                      " covers only part of the region of its init file, and the checkpoint does not hold the maps of"
                      " that region (it was written by an older build, or without erf.regrid_keep_file_maps)");
            }
            continue;
        }
        if (static_cast<int>(file_maps.size()) <= max_level) { file_maps.resize(max_level+1); }
        FileMaps& m = file_maps[lev];
        auto read = [&] (const std::string& map) -> std::unique_ptr<MultiFab> {
            if (!erf_checkpoint::file_exists_on_io(name(map) + "_H")) { return nullptr; }
            auto mf = std::make_unique<MultiFab>();
            VisMF::Read(*mf, name(map));
            return mf;
        };
        auto iread = [&] (const std::string& map) -> std::unique_ptr<iMultiFab> {
            const std::unique_ptr<MultiFab> mf = read(map);
            if (!mf) { return nullptr; }
            return std::make_unique<iMultiFab>(amrex::cast<iMultiFab>(*mf));   // whole numbers, exact
        };
        m.z_nd    = read("z_nd");
        m.psfc    = read("psfc");
        m.lat     = read("lat");
        m.lon     = read("lon");
        m.sin_phi = read("sin_phi");
        m.cos_phi = read("cos_phi");
        m.sst     = read("sst");
        m.tsk     = read("tsk");
        m.mapfac.clear();
        for (int i = 0; i < mapfac[lev].size(); ++i) { m.mapfac.push_back(read("mapfac" + std::to_string(i))); }
        m.lmask            = iread("lmask");
        m.underlying_lmask = iread("underlying_lmask");
        m.land_type        = iread("land_type");
        m.soil_type        = iread("soil_type");
        m.saved = true;
        Print() << "erf.regrid_keep_file_maps: read the terrain and land maps of level " << lev << " over "
                << amrex::enclosedCells(m.z_nd->boxArray().minimalBox()) << " from " << restart_chkfile << "\n";
    }
#endif
}

// Remake an existing level using provided BoxArray and DistributionMapping and
// fill with existing fine and coarse data (overrides the pure virtual function in AmrCore)
// regrid  --> RemakeLevel            (if level already existed)
// regrid  --> MakeNewLevelFromCoarse (if adding new level)
void
ERF::RemakeLevel (int lev, Real time, const BoxArray& ba, const DistributionMapping& dm)
{
    ResetFinerA2OPrecipSnapshot(lev);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!auxiliary_inert_tracer,
        "M2 auxiliary inert tracer fixture does not support regrid/remake");
    //
    // Note that "time" here is elapsed time
    //
    if (verbose) {
        amrex::Print() <<" REMAKING WITH NEW BA AT LEVEL " << lev << " " << ba << std::endl;
    }

    AMREX_ALWAYS_ASSERT(solverChoice.terrain_type != TerrainType::MovingFittedMesh);

    // Before anything below moves or resets them
    save_file_maps(lev);

    BoxArray            ba_old(vars_new[lev][Vars::cons].boxArray());
    DistributionMapping dm_old(vars_new[lev][Vars::cons].DistributionMap());

    // The running sums of the time averages and their counters, which init_stuff resets
    std::unique_ptr<MultiFab> old_vel_t_avg      = std::move(vel_t_avg[lev]);
    std::unique_ptr<MultiFab> old_interval_means = std::move(interval_means[lev]);
    const double old_t_avg_cnt  = t_avg_cnt[lev];
    const double old_t_mean_cnt = t_mean_cnt[lev];

    // micro->Init below rebuilds the precipitation accumulators as zero, so save them first
    std::vector<int> qmoist_keep_idx;
    std::vector<std::string> qmoist_keep_names;
    micro->Get_Qmoist_Restart_Vars(lev, solverChoice, qmoist_keep_idx, qmoist_keep_names);
    Vector<std::unique_ptr<MultiFab>> old_qmoist_keep =
        save_qmoist_restart_vars(qmoist[lev], qmoist_keep_idx);

    if (verbose) {
        amrex::Print() <<"               OLD BA AT LEVEL " << lev << " " << ba_old << std::endl;
    }

    //
    // Re-define subdomain at this level within the domain such that
    // 1) all boxes in a given subdomain are "connected"
    // 2) no boxes in a subdomain touch any boxes in any other subdomain
    //
    subdomains[lev].clear();
    make_subdomains(ba.simplified_list(), subdomains[lev]);

    // ********************************************************************************************
    // Define grids[lev]/dmap[lev] to be the passed-in ba/dm *now*, not on the way out.
    //
    // AmrCore::regrid does not call SetBoxArray/SetDistributionMap for this level until this
    // function returns, so for the whole body below grids[lev]/dmap[lev] otherwise still
    // describe the PRE-regrid decomposition.  Anything that reads them instead of the ba/dm
    // passed in silently builds itself on the old grids. This is idempotent with the calls
    // AmrCore makes after we return, and is the only place it happens for lev == 0.
    // ********************************************************************************************
    SetBoxArray(lev, ba);
    SetDistributionMap(lev, dm);

    int     ncomp_cons  = vars_new[lev][Vars::cons].nComp();
    IntVect ngrow_state = vars_new[lev][Vars::cons].nGrowVect();

    int ngrow_vels = ComputeGhostCells(solverChoice);

    Vector<MultiFab> temp_lev_new(Vars::NumTypes);
    Vector<MultiFab> temp_lev_old(Vars::NumTypes);
    MultiFab temp_base_state;

    std::unique_ptr<MultiFab> temp_zphys_nd;

    //
    // init_stuff below rebuilds mapfac[lev] on the new grids and resets it to 1, and nothing
    // downstream of a regrid reads the map factors back out of a file, so hold on to the
    // pre-regrid arrays here and restore them afterwards.  Without this a level-0 regrid
    // (which restart() does whenever the checkpoint has fewer grids than ranks) silently
    // threw away the MAPFAC_M/U/V read from wrfinput_d01.
    //
    Vector<std::unique_ptr<MultiFab>> old_mapfac(mapfac[lev].size());
    for (int i = 0; i < mapfac[lev].size(); i++) {
        old_mapfac[i] = std::move(mapfac[lev][i]);
    }

    //
    // The surface pressure and the land mask / land type / soil type are in exactly the
    // same position: init_stuff rebuilds them on the new grids and leaves a placeholder
    // (an uninitialized PSFC, a uniform land mask and type 0), only init_from_wrfinput
    // ever puts the real PSFC / LANDMASK / IVGTYP / ISLTYP there, and a regrid does not
    // re-read the file.  So retain them here too.
    //
    // Retaining the land mask matters off the WRF pathways as well: init_zphys marks the
    // cells under a building with a land mask of 2, and a regrid goes through
    // remake_zphys instead, which does not redo that marking.
    //
    auto retain = [] (Vector<Vector<std::unique_ptr<iMultiFab>>>& v, int l)
                  { return (v[l].empty()) ? nullptr : std::move(v[l][0]); };

    std::unique_ptr<MultiFab>  old_psfc      = std::move(mf_PSFC[lev]);
    std::unique_ptr<iMultiFab> old_lmask     = retain(    lmask_lev,lev);
    std::unique_ptr<iMultiFab> old_underlying_lmask = std::move(underlying_lmask_lev[lev]);
    std::unique_ptr<iMultiFab> old_land_type = retain(land_type_lev,lev);
    std::unique_ptr<iMultiFab> old_soil_type = retain(soil_type_lev,lev);
    std::unique_ptr<MultiFab>  old_precip    = std::move(precip[lev]);

    //
    // The two-stream prognostic surface energy balance is in the same position again, and
    // it is genuinely prognostic: define_level (inside init_stuff) reallocates t_sfc/q_sfc
    // on the new grids and setVal()s them back to the scalar erf.rad_t_sfc, and nothing
    // downstream recomputes them, so a regrid that changes the fine grids would throw away
    // however far the surface had evolved.  Copy the pre-regrid fields out here.  (This
    // path only became reachable when the single-level restriction on the prognostic SEB
    // was lifted -- before that a level carrying this state could never be regridded.)
    //
    // t_sfc, q_sfc and, with the force-restore hydrology, its deep state and running totals
    // (ForceRestoreLand::seb_prognostic_fields).
    Vector<std::unique_ptr<MultiFab>> old_seb;
    if (force_restore_land.seb_prognostic_active())
    {
        auto keep = [] (MultiFab* src) -> std::unique_ptr<MultiFab> {
            if (!src) { return nullptr; }
            auto dst = std::make_unique<MultiFab>(src->boxArray(), src->DistributionMap(),
                                                  src->nComp(), src->nGrowVect());
            MultiFab::Copy(*dst, *src, 0, 0, src->nComp(), src->nGrowVect());
            return dst;
        };
        for (MultiFab* f : force_restore_land.seb_prognostic_fields(lev)) { old_seb.push_back(keep(f)); }
    }

    // The EB factories of the new grids, which init_stuff defines the state with: built here,
    // before it (erf-model/ERF#5033).  The old state keeps its own copy of the old factory.
    make_eb_factories(lev, ba, dm);

    // init_stuff rebuilds the lagged microphysical heating as zero, so keep it
    std::unique_ptr<MultiFab> old_mp_heating = std::move(mp_heating[lev]);

    // init_stuff zeroes the radiative heating and fluxes too, and the next radiation step may be
    // many steps away (erf.rad_freq_in_steps)
    std::unique_ptr<MultiFab> old_qheating, old_rad_fluxes;
    if (lev < static_cast<int>(qheating_rates.size())) { old_qheating   = std::move(qheating_rates[lev]); }
    if (lev < static_cast<int>(rad_fluxes.size()))     { old_rad_fluxes = std::move(rad_fluxes[lev]); }

    //********************************************************************************************
    // This allocates all kinds of things, including but not limited to: solution arrays,
    //      terrain arrays and metrics, and base state.
    // *******************************************************************************************
    init_stuff(lev, ba, dm, temp_lev_new, temp_lev_old, temp_base_state, temp_zphys_nd);

    // Carry the lagged microphysical heating onto the new grids
    if (mp_preview_at(lev)) {
        fill_mp_heating(*mp_heating[lev], old_mp_heating.get(),
                        (lev > 0) ? mp_heating[lev-1].get() : nullptr,
                        geom[(lev > 0) ? lev-1 : 0], geom[lev],
                        (lev > 0) ? refRatio(lev-1) : IntVect(1));
    }

    // The radiative heating and fluxes: the coarse level's, then the old grids' over them
    for (auto [mf, old] : {std::pair<Vector<std::unique_ptr<MultiFab>>*, MultiFab*>{&qheating_rates, old_qheating.get()},
                           std::pair<Vector<std::unique_ptr<MultiFab>>*, MultiFab*>{&rad_fluxes, old_rad_fluxes.get()}}) {
        if (!old || !(*mf)[lev]) { continue; }
        fill_radiation_on_new_grids(*(*mf)[lev], *old, (lev > 0) ? (*mf)[lev-1].get() : nullptr,
                                    geom[(lev > 0) ? lev-1 : 0], geom[lev], (lev > 0) ? refRatio(lev-1) : IntVect(1));
    }

    // init_stuff starts the time averages of this level empty; carry the old sums and their
    // windows onto the new grids, and fill newly covered cells from the coarse level
    if (solverChoice.time_avg_vel) {
        t_avg_cnt[lev] = old_t_avg_cnt;
        fill_time_average_sum(*vel_t_avg[lev], old_vel_t_avg.get(), t_avg_cnt[lev],
                              (lev > 0) ? vel_t_avg[lev-1].get() : nullptr,
                              (lev > 0) ? t_avg_cnt[lev-1] : 0.0,
                              geom[(lev > 0) ? lev-1 : 0], geom[lev],
                              (lev > 0) ? refRatio(lev-1) : IntVect(1));
    }
    if (solverChoice.compute_mean_vars) {
        t_mean_cnt[lev] = old_t_mean_cnt;
        fill_time_average_sum(*interval_means[lev], old_interval_means.get(), t_mean_cnt[lev],
                              (lev > 0) ? interval_means[lev-1].get() : nullptr,
                              (lev > 0) ? t_mean_cnt[lev-1] : 0.0,
                              geom[(lev > 0) ? lev-1 : 0], geom[lev],
                              (lev > 0) ? refRatio(lev-1) : IntVect(1));
    }

    // init_stuff rebuilds the flux register on the lev-1 / lev interface, but the one on the
    // lev / lev+1 interface also holds this level's grids. AmrCore::regrid remakes lev+1 after
    // lev and rebuilds it there, but a direct call (e.g. the level-0 regrid in restart) does not.
    if (lev < finest_level && !grids[lev+1].empty()) {
        make_flux_register(lev+1);
    }

    //
    // Restore the map factors onto the new grids.  At lev > 0 we interpolate from the parent
    // first so that cells the new grids added -- which the pre-regrid arrays never covered --
    // are filled as well, then copy the retained values on top wherever we still have them.
    // (For a level with no init file of its own the Interp2DArrays call further down repeats
    // that interpolation, which is what defines its map factors in the first place.)
    //
    if (lev > 0) { interp_mapfac_from_coarse(lev); }
    if (has_file_maps(lev)) {
        for (int i = 0; i < mapfac[lev].size(); i++) { copy_file_map(mapfac[lev][i].get(), file_maps[lev].mapfac[i].get(), lev); }
    }
    for (int i = 0; i < mapfac[lev].size(); i++) {
        if (!mapfac[lev][i] || !old_mapfac[i]) { continue; }
        IntVect ngv = mapfac[lev][i]->nGrowVect(); ngv[2] = 0;
        mapfac[lev][i]->ParallelCopy(*old_mapfac[i], 0, 0, 1, ngv, ngv, geom[lev].periodicity());
        mapfac[lev][i]->FillBoundary(geom[lev].periodicity());
    }

    //
    // Restore the surface pressure and the land arrays the same way.  Both interpolation
    // helpers return without doing anything off the wrfinput pathway, since there these
    // arrays hold what was asked for at this level rather than anything derived from the
    // parent; the copy below is what carries them across the regrid in that case.
    //
    if (lev > 0) {
        interp_psfc_from_coarse(lev);
        interp_land_masks_from_coarse(lev);
    }
    if (has_file_maps(lev)) {
        const FileMaps& m = file_maps[lev];
        copy_file_map(mf_PSFC[lev].get(), m.psfc.get(), lev);
        copy_file_map(underlying_lmask_lev[lev].get(), m.underlying_lmask.get(), lev);
        if (!    lmask_lev[lev].empty()) { copy_file_map(    lmask_lev[lev][0].get(), m.lmask.get(), lev); }
        if (!land_type_lev[lev].empty()) { copy_file_map(land_type_lev[lev][0].get(), m.land_type.get(), lev); }
        if (!soil_type_lev[lev].empty()) { copy_file_map(soil_type_lev[lev][0].get(), m.soil_type.get(), lev); }
    }
    if (mf_PSFC[lev] && old_psfc) {
        IntVect ngv = mf_PSFC[lev]->nGrowVect(); ngv[2] = 0;
        mf_PSFC[lev]->ParallelCopy(*old_psfc, 0, 0, 1, ngv, ngv, geom[lev].periodicity());
        mf_PSFC[lev]->FillBoundary(geom[lev].periodicity());
    }
    {
        auto entry = [] (Vector<Vector<std::unique_ptr<iMultiFab>>>& v, int l) -> iMultiFab*
                     { return (v[l].empty()) ? nullptr : v[l][0].get(); };

        Vector<iMultiFab*> new_land = {entry(    lmask_lev,lev),
                                       underlying_lmask_lev[lev].get(),
                                       entry(land_type_lev,lev),
                                       entry(soil_type_lev,lev)};
        Vector<iMultiFab*> old_land = {old_lmask.get(), old_underlying_lmask.get(),
                                       old_land_type.get(), old_soil_type.get()};
        for (int i = 0; i < new_land.size(); i++) {
            if (!new_land[i] || !old_land[i]) { continue; }
            IntVect ngv = new_land[i]->nGrowVect(); ngv[2] = 0;
            new_land[i]->ParallelCopy(*old_land[i], 0, 0, 1, ngv, ngv, geom[lev].periodicity());
            new_land[i]->FillBoundary(geom[lev].periodicity());
        }
    }

    //
    // Restore the prognostic surface state the same way the arrays above are restored:
    // interpolate from the parent first, so cells the new grids added -- which the
    // pre-regrid fields never covered -- start from the coarse surface rather than from
    // the scalar default, then copy the retained values on top wherever we still have them.
    //
    if (force_restore_land.seb_prognostic_active())
    {
        if (lev > 0) { fill_seb_from_coarse(lev); }

        const Vector<MultiFab*> new_seb = force_restore_land.seb_prognostic_fields(lev);
        AMREX_ALWAYS_ASSERT(new_seb.size() == old_seb.size());
        for (int i = 0; i < new_seb.size(); i++) {
            if (!new_seb[i] || !old_seb[i]) { continue; }
            IntVect ngv = new_seb[i]->nGrowVect(); ngv[2] = 0;
            //
            // Valid cells only as the SOURCE. Nothing refreshes these fields' halos away
            // from level creation -- the prognostic update writes mfi.validbox() -- so the
            // retained halo still holds the define_level setVal(erf.rad_t_sfc) while the
            // valid cells have evolved. Offering those cells as a copy source would let a
            // one-cell band of the regridded surface revert to the scalar wherever an old
            // box's halo overlaps a new box's valid region, and ParallelCopy gives no
            // ordering guarantee between overlapping sources. The destination halo is
            // filled by fill_seb_from_coarse above and the FillBoundary below.
            //
            // (This is where the mapfac/PSFC idiom does not carry over: those halos are
            // consistent with their valid data, and these are not.)
            //
            new_seb[i]->ParallelCopy(*old_seb[i], 0, 0, new_seb[i]->nComp(), IntVect(0), ngv,
                                     geom[lev].periodicity());
            new_seb[i]->FillBoundary(geom[lev].periodicity());
        }
    }

    // Put the retained WRF surface fields on the new grids before rebuilding z_phys.
    // Deferred immersed buildings consume building_heights inside remake_zphys, and the
    // old field layout no longer matches z_phys after a regrid.
    wrf_surface_fields.remake(lev, ba2d[lev], dm, geom[lev].periodicity(),
                              (lev > 0) ? refRatio(lev-1) : IntVect(1),
                              !has_own_init_file(lev), verbose);

    remake_zphys(lev, time, temp_zphys_nd);
    update_terrain_arrays(lev);

#ifdef ERF_USE_WINDFARM
    // Nturb, SMark and vars_windfarm were just allocated on the new grids by init_stuff (#5164)
    if (solverChoice.windfarm_type != WindFarmType::None) {
        fill_windfarm_markers(lev);
    }
#endif

    // ********************************************************************************************
    // Make sure that detJ is the average of the data on a finer level if there is one
    // Note that this shouldn't be necessary because the fine grid is created by interpolation
    // from the coarse ... but just in case ...
    // ********************************************************************************************
    if ( (SolverChoice::mesh_type != MeshType::ConstantDz) && (solverChoice.coupling_type == CouplingType::TwoWay) ) {
        // NOTE: z_phys_cc is deliberately NOT averaged down.  Every level's base state is
        //       built to be in discrete hydrostatic balance against that level's own
        //       cell-centered heights, so replacing the coarse heights with the average of
        //       the fine ones -- after the base states have already been built -- leaves the
        //       coarse base state out of balance with the heights the dycore then uses for
        //       vertical gradients, Rayleigh damping and the sponge zones.  z_phys_cc is also
        //       derived from z_phys_nd, which is not averaged down either, so averaging only
        //       the cell-centered heights made the two disagree inside the refined region.
        //
        //       detJ IS still averaged down: AverageDownTo weights (rho S) by the cell volume
        //       detJ_cc/(m_x m_y) before averaging and divides by it afterwards, so the coarse
        //       volume must be the mean of the fine ones (average_down_detJ) for that
        //       average-down to telescope, stay conservative and keep a uniform value uniform.
        for (int crse_lev = lev-1; crse_lev >= 0; crse_lev--) {
            average_down_detJ(crse_lev);

            // Keep the halo in step with the valid cells we just replaced (see the note on
            // the first average-down in MakeNewLevelFromCoarse).
            detJ_cc[crse_lev]->FillBoundary(geom[crse_lev].periodicity());
        }
    }

    //
    // Keep the vertical-spacing minimum in step with the new grids, as MakeNewLevelFromCoarse
    // does.  Without this the dt constraint keeps its pre-regrid value on a stretched or
    // terrain-fitted mesh, where the fine detJ minimum moves with the grids.
    //
    if (static_cast<int>(dz_min.size()) <= lev) { dz_min.resize(lev+1); }
    dz_min[lev] = geom[lev].CellSize(2);
    if ( (SolverChoice::mesh_type != MeshType::ConstantDz) && detJ_cc[lev] ) {
        dz_min[lev] *= (*detJ_cc[lev]).min(0);
    }

    // ********************************************************************************************
    // Build the data structures for canopy model (depends upon z_phys)
    // ********************************************************************************************
    if (solverChoice.do_forest_drag) {
        m_forest_drag[lev]->define_drag_field(ba, dm, geom[lev],
                                              z_phys_cc[lev].get(), z_phys_nd[lev].get(),
                                              solverChoice.forest_biophysics &&
                                              solverChoice.forest_biophysics_heat, lev);
    }

    // *****************************************************************************************************
    // Create the physbcs objects (after initializing the terrain but before calling FillCoarsePatch
    // *****************************************************************************************************
    make_physbcs(lev);

    // ********************************************************************************************
    // Update the base state at this level by interpolation from coarser level AND copy
    //    from previous (pre-regrid) base_state array
    // ********************************************************************************************
    if (lev > 0) {
        Interpolater* mapper = &cell_cons_interp;

        Vector<MultiFab*> fmf = {&base_state[lev  ], &base_state[lev  ]};
        Vector<MultiFab*> cmf = {&base_state[lev-1], &base_state[lev-1]};
        Vector<Real> ftime    = {time, time};
        Vector<Real> ctime    = {time, time};

        // Call FillPatch which ASSUMES that all ghost cells at lev-1 have already been filled
        FillPatchTwoLevels(temp_base_state, temp_base_state.nGrowVect(), IntVect(0,0,0),
                           time, cmf, ctime, fmf, ftime,
                           0, 0, temp_base_state.nComp(), geom[lev-1], geom[lev],
                           refRatio(lev-1), mapper, domain_bcs_type,
                           BaseBCVars::rho0_bc_comp);

        // Impose bc's outside the domain
        (*physbcs_base[lev])(temp_base_state,0,temp_base_state.nComp(),base_state[lev].nGrowVect());

#ifdef ERF_USE_NETCDF
        // *************************************************************************************************
        // For a WRFInput run, rebuild the base state on the new grids by the SAME construction
        // used at initialization -- the analytic reference profile from the level-0 parameters,
        // evaluated at this level's heights, followed by the discrete hydrostatic rebalance --
        // rather than leaving it as the conservative interpolation of the parent's base state.
        //
        // Without this, the first regrid silently replaces a base state that is discretely
        // hydrostatic on this level's mesh with one that is not, and the level stops agreeing
        // with its parent in the way it did at t = 0.
        //
        // Note this must come AFTER the FillPatchTwoLevels above (which fills the region of
        // this level outside the fine grids, and the ghost cells).
        // *************************************************************************************************
        if (solverChoice.init_type == InitType::WRFInput) {
            rebuild_base_state_from_wrfinput(lev, temp_base_state);
            (*physbcs_base[lev])(temp_base_state,0,temp_base_state.nComp(),base_state[lev].nGrowVect());
        }
#endif

        // *************************************************************************************************
        // The base state of the new grids is now complete except for its rebuild: put it in place,
        // and rebuild it, before the state is filled.  The fill of the state from the coarse level
        // can then use the base state of the grids it fills (erf.perturbational_interpolation).
        //
        // Rebuild it rather than keep the interpolation above: next to the bottom and top walls
        // that is out of hydrostatic balance in the cells newly covered and in the first c/f ghost
        // cells, and over terrain throughout the columns newly covered, so a remake that only
        // re-chops the level would change the answer (erf-model/ERF#5228, #5236)
        // *************************************************************************************************
        std::swap(temp_base_state, base_state[lev]);
        rebuild_base_state(lev);

        // *************************************************************************************************
        // This will fill the temporary MultiFabs with data from vars_new
        // NOTE: the momenta here are only used as scratch space, the momenta themselves are not fillpatched
        // *************************************************************************************************
        FillPatchFineLevel(lev, time, {&temp_lev_new[Vars::cons],&temp_lev_new[Vars::xvel],
                           &temp_lev_new[Vars::yvel],&temp_lev_new[Vars::zvel]},
                          {&temp_lev_new[Vars::cons],&rU_new[lev],&rV_new[lev],&rW_new[lev]},
                           false, false, true, true);
    } else {
        //
        // The base state may be copied from its halo as well as its valid region: the
        // checkpoint carries base_state WITH ghost cells and ReadCheckpointFile
        // FillBoundary's them (Source/IO/ERF_Checkpoint.cpp), so every cell offered here
        // holds real data.
        //
        temp_base_state.ParallelCopy(base_state[lev],0,0,base_state[lev].nComp(),
                                     base_state[lev].nGrowVect(),base_state[lev].nGrowVect());

        //
        // Valid cells only as the SOURCE for the state, for the same reason as the
        // prognostic surface fields above, and with a sharper edge: ReadCheckpointFile
        // reads only the valid region of cons/xvel/yvel/zvel and then deliberately poisons
        // their halos with bogus_large_value (Source/IO/ERF_Checkpoint.cpp -- the only
        // setBndry calls on state in the code).  An old box's interior halo overlaps its
        // neighbor's valid region, and ParallelCopy intersects the GROWN source box with
        // the grown destination boxes with no exclusion and no ordering guarantee between
        // overlapping sources.  Offering those halos would therefore land 1e150 in valid
        // cells of the new grids -- which is how a level-0 regrid on restart used to reach
        // estTimeStep with a sound speed of ~1e32 and trap on the cast of
        // fixed_dt/dt_sub_max to long.
        //
        // Poison the new halos up front so this keeps exactly the state a restart without
        // a regrid leaves behind.  Nothing reads them before they are refilled: physbcs_*
        // runs on all four arrays with do_fb = true once restart() returns (ERF.cpp), and
        // the FillPatchers follow.
        //
        temp_lev_new[Vars::cons].setBndry(bogus_large_value);
        temp_lev_new[Vars::xvel].setBndry(bogus_large_value);
        temp_lev_new[Vars::yvel].setBndry(bogus_large_value);

        temp_lev_new[Vars::cons].ParallelCopy(vars_new[lev][Vars::cons],0,0,ncomp_cons,IntVect(0),ngrow_state);
        temp_lev_new[Vars::xvel].ParallelCopy(vars_new[lev][Vars::xvel],0,0,         1,          0,ngrow_vels);
        temp_lev_new[Vars::yvel].ParallelCopy(vars_new[lev][Vars::yvel],0,0,         1,          0,ngrow_vels);

        temp_lev_new[Vars::zvel].setVal(0.);
        temp_lev_new[Vars::zvel].ParallelCopy(vars_new[lev][Vars::zvel],0,0,         1,
                                              IntVect(0),IntVect(ngrow_vels,ngrow_vels,0));
    }

    // Now swap the pointers since we needed both old and new in the copy (a fine level
    //    swapped its base state in above, before its fill)
    if (lev == 0) { std::swap(temp_base_state, base_state[lev]); }

    // update_terrain_arrays remade z_phys_cc from the nodes; a nested base state (copied above)
    //    needs the heights that hold it in balance, which its rebuild places
    if (lev == 0 && nested_base_state(lev)) {
        build_nested_base_state(lev, base_state[lev]);
    }

    // ********************************************************************************************
    // Copy from new into old just in case
    // ********************************************************************************************
    MultiFab::Copy(temp_lev_old[Vars::cons],temp_lev_new[Vars::cons],0,0,ncomp_cons,ngrow_state);
    MultiFab::Copy(temp_lev_old[Vars::xvel],temp_lev_new[Vars::xvel],0,0,         1,ngrow_vels);
    MultiFab::Copy(temp_lev_old[Vars::yvel],temp_lev_new[Vars::yvel],0,0,         1,ngrow_vels);
    MultiFab::Copy(temp_lev_old[Vars::zvel],temp_lev_new[Vars::zvel],0,0,         1,IntVect(ngrow_vels,ngrow_vels,0));

    // ********************************************************************************************
    // Now swap the pointers
    // ********************************************************************************************
    for (int var_idx = 0; var_idx < Vars::NumTypes; ++var_idx) {
        std::swap(temp_lev_new[var_idx], vars_new[lev][var_idx]);
        std::swap(temp_lev_old[var_idx], vars_old[lev][var_idx]);
    }

    //
    // Note that t_new = time here is elapsed time
    //
    t_new[lev] = time;
    t_old[lev] = time - bogus_large_value;

    // ********************************************************************************************
    // Build the data structures for calculating diffusive/turbulent terms
    // ********************************************************************************************
    update_diffusive_arrays(lev, ba, dm);

    // ********************************************************************************************
    // Thin immersed body -- thin_[xyz]force and [xyz]flux_imask must be re-defined on the new
    //                       (ba,dm), otherwise they still live on the pre-regrid grids
    // ********************************************************************************************
    init_thin_body(lev, ba, dm);

    //********************************************************************************************
    // Microphysics
    // *******************************************************************************************
    // Define first: the number of qmoist variables depends on it (the moisture tags)
    micro->Define(lev, solverChoice);
    int q_size = micro->Get_Qmoist_Size(lev);
    qmoist[lev].resize(q_size);
    if (solverChoice.moisture_type != MoistureType::None)
    {
        micro->Init(lev, vars_new[lev][Vars::cons],
                    grids[lev], Geom(lev), zero,
                    z_phys_nd[lev], detJ_cc[lev]); // dummy dt value
        // Refresh the land/water mask pointer. Must be re-issued at every
        // micro->Init site: init_stuff rebuilds lmask_lev[lev][0], so a stale
        // pointer would dangle. No-op for every scheme except WDM6.
        micro->Set_Lmask(lev, (lmask_lev[lev].empty()) ? nullptr : lmask_lev[lev][0].get());
    }
    for (int mvar(0); mvar<qmoist[lev].size(); ++mvar) {
        qmoist[lev][mvar] = micro->Get_Qmoist_Ptr(lev,mvar);
    }

    // Keep the accumulated precipitation: copy it back where the old grids covered, and take
    // the coarse level's value where they did not
    for (int n = 0; n < static_cast<int>(qmoist_keep_idx.size()); ++n) {
        const int i = qmoist_keep_idx[n];
        if (i >= qmoist[lev].size() || qmoist[lev][i] == nullptr) { continue; }
        const MultiFab* crse = (lev > 0 && i < qmoist[lev-1].size()) ? qmoist[lev-1][i] : nullptr;
        fill_qmoist_restart_var(*qmoist[lev][i], old_qmoist_keep[n].get(), crse,
                                (lev > 0) ? geom[lev-1] : geom[lev], geom[lev],
                                (lev > 0) ? refRatio(lev-1) : IntVect(1));
    }

    //********************************************************************************************
    // Radiation
    // *******************************************************************************************
    if (solverChoice.rad_uses_interface())
    {
        rad[lev]->Init(geom[lev], ba, &vars_new[lev][Vars::cons]);
    }

    // ********************************************************************************************
    // Initialize the integrator class
    // ********************************************************************************************
    initialize_integrator(lev, vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel]);

    // ********************************************************************************************
    // Re-define every FillPatcher that references this level's grids.
    //
    // FPr_*[lev-1] caches this level as the FINE side; FPr_*[lev] caches it as the COARSE side
    // (see Construct_ERFFillPatchers).  A regrid that moves this level invalidates both, but
    // only the first was being redefined -- so a finer level whose own grids happened not to
    // change kept a coarse-fine fill built against this level's pre-regrid layout, which then
    // faults on its first step.
    //
    // AmrCore::regrid walks coarse to fine and does not clear removed levels until its loop
    // finishes, so vars_new[lev+1] is still valid here.  If level lev+1 is itself remade
    // afterwards it just redefines its own patcher again; Define is idempotent.
    // ********************************************************************************************
    if ( (cf_width >= 0) && ((ba != ba_old) || (dm != dm_old)) ) {
        if (lev > 0) { Define_ERFFillPatchers(lev); }
        if ( (lev+1 <= finest_level) && (lev < static_cast<int>(FPr_c.size())) ) {
            Define_ERFFillPatchers(lev+1);
        }
    }

    // ********************************************************************************************
    // Re-establish the pressure gradient on an anelastic or pseudo-incompressible level.
    //
    // init_stuff has just re-defined gradp[lev] on the new grids and zeroed it.
    // MakeNewLevelFromCoarse recovers it with a projection; without the same call here every
    // regrid silently discards the pressure gradient.  Must follow the FillPatcher definition
    // above, which the projection's coarse-fine fill depends on.
    // ********************************************************************************************
    if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
        Real dummy_dt = Real(1.0);
        project_initial_velocity(lev, time, dummy_dt);
        pp_inc[lev].setVal(0.0);
    }

    // ********************************************************************************************
    // Initialize the 2D data structures
    // ********************************************************************************************
    // NOTE: 2D MFs must be filled before SurfaceLayer is defined since SL class uses sst/tsk
    // Clear the 2D arrays
    // Every slice, not only when slice 0 exists: a level made part-way through a run, or
    // given later slices as level 0 reads them, can hold slices > 0 without slice 0, and
    // those must not survive onto the new grids.
    for (auto& sst : sst_lev[lev]) { sst.reset(); }
    for (auto& tsk : tsk_lev[lev]) { tsk.reset(); }
    // The wrfinput land, building and soil fields were moved to the new grids above,
    // before remake_zphys consumed building_heights.  The surface-map options can now
    // apply those retained values to the newly defined two-stream state.
    // define_level (inside init_stuff) wrote the one albedo and emissivity of the inputs on
    // the new grids; with erf.radiation.seb_albedo_from_file or seb_emissivity_from_file
    // the level holds the file's fields again from here.
    apply_seb_surface_maps(lev);
    if (lat_m[lev]) {
        lat_m[lev].reset();
    }
    if (lon_m[lev]) {
        lon_m[lev].reset();
    }
    if (sinPhi_m[lev]) {
        sinPhi_m[lev].reset();
    }
    if (cosPhi_m[lev]) {
        cosPhi_m[lev].reset();
    }

    //
    // Interpolate the 2D arrays at the lower boundary. We assume that since we created
    //     them by interpolation it is ok just to recreate them by interpolation.
    // Note that ba2d is constructed already in init_stuff, but we have not yet defined dmap[lev]
    //     so we must explicitly pass dm.
    Interp2DArrays(lev,ba2d[lev],dm);

    if (has_file_maps(lev)) {
        const FileMaps& m = file_maps[lev];
        copy_file_map(   lat_m[lev].get(), m.lat.get(), lev);
        copy_file_map(   lon_m[lev].get(), m.lon.get(), lev);
        copy_file_map(sinPhi_m[lev].get(), m.sin_phi.get(), lev);
        copy_file_map(cosPhi_m[lev].get(), m.cos_phi.get(), lev);
        if (!sst_lev[lev].empty()) { copy_file_map(sst_lev[lev][0].get(), m.sst.get(), lev); }
        if (!tsk_lev[lev].empty()) { copy_file_map(tsk_lev[lev][0].get(), m.tsk.get(), lev); }
    }

#ifdef ERF_USE_NETCDF
    // A level with a wrflow file of its own takes its SST/TSK slices from it again
    if (has_own_low_file(lev) && !nc_low_file.empty()) {
        init_fine_low_slices(lev, /*restarting=*/ false);
    }
#endif

    if (precip[lev] && old_precip) {
        IntVect ngv = precip[lev]->nGrowVect(); ngv[2] = 0;
        precip[lev]->ParallelCopy(*old_precip, 0, 0, 1, ngv, ngv,
                                  geom[lev].periodicity());
        precip[lev]->FillBoundary(geom[lev].periodicity());
    }

    // *******************************************************************************************
    // Urban Model
    // *******************************************************************************************
    const int urban_size = urban.Get_Data_Size();
    urban_data[lev].resize(urban_size);
    urban_flux[lev].resize(urban_size);
    if (solverChoice.urban_enabled_lev[lev] == 1) {
        urban_data_name.resize(urban_size);
        urban.Define(lev, solverChoice);
        if (solverChoice.urban_type != UrbanType::None) {
            urban.Init(lev, vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel],
                       vars_new[lev][Vars::yvel], Geom(lev), zero, *z_phys_nd[lev],
                       *land_type_lev[lev][0], *urb_frac_lev[lev][0]);
        }
        for (int mvar = 0; mvar < urban_size; ++mvar) {
            urban_data[lev][mvar] = urban.Get_Data_Ptr(lev, mvar);
            urban_data_name[mvar] = urban.Get_DataName(mvar);
            urban_flux[lev][mvar] = urban.Get_Flux_Ptr(lev, mvar);
        }
    }

    // Update Surface Model arrays for this new level
    //
    // m_SurfaceModel is null while we are inside restart(): ReadCheckpointFile runs first, then
    // restart() regrids level 0 (which lands here) whenever there are more ranks than boxes, and
    // only after restart() returns does InitData_post construct the surface model.  In that case
    // InitData_post initializes every level against the post-regrid (ba,dm), so there is nothing
    // for us to update yet.  As in MakeNewLevelFromCoarse, every level is (re)initialized,
    // including those without surface physics.
    if (m_SurfaceModel) {
        m_SurfaceModel->initialize_for_level(lev, grids[lev], geom[lev], dmap[lev], lmask_lev[lev], domain_bcs_type, refRatio());
    }

    // ********************************************************************************************
    // Land Surface Model
    //
    // Must precede the SurfaceLayer update below, which caches lsm_data[lev]/lsm_flux[lev] as
    // raw MultiFab*.  Left out, those pointers survive the regrid on the OLD (ba,dm) and are
    // then indexed with an MFIter over the new grids -- an out-of-bounds device read on the
    // level's first step after the regrid.
    //
    // At lev > 0 this is cheap and lossless when the level takes its land state from level 0:
    // NOAHMP::Advance calls interp_from_lev0 after every level-0 land step and after a
    // rebuild, so such a level carries no prognostic state of its own.  A level that runs the driver on a land setup file of its
    // own (level 0 always; a finer level with erf.nc_init_file_<lev>, or in an idealized run
    // with ERF_SETUP_FILE_0<lev+1> in namelist.erf) keeps its state in the per-box Fortran
    // NoahmpIO_type objects, for which no redistribution onto a new decomposition exists.
    // At level 0 Init() would rebuild them from the land file, silently cold-starting the
    // soil column.  At a finer level the driver's block array cannot even be reallocated
    // (NoahmpIO_vector::resize stops with the generic "Noah-MP fatal error", its reason on
    // standard error).  Refuse in both cases, naming the cause.  (Level 0 is only ever
    // remade from ERF::restart, not from regrid, which starts at lbase+1.)
    // ********************************************************************************************
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !((lev == 0) && (solverChoice.lsm_type == LandSurfaceType::NOAHMP)),
        "RemakeLevel at level 0 would cold-start the Noah-MP soil state: "
        "NoahmpIO_type redistribution onto a new DistributionMapping is not implemented");
    if (lev > 0 && solverChoice.lsm_type == LandSurfaceType::NOAHMP && lsm.Runs_Own_Land_Driver(lev)) {
        Abort("Regridding level " + std::to_string(lev) + " would rebuild its Noah-MP land "
              "state: the level runs the land model on a setup file of its own, and "
              "NoahmpIO_type redistribution onto new grids is not implemented. Keep that "
              "level's grids fixed (a refinement box that does not move, erf.regrid_int "
              "< 0, and no erf.nc_init_file_<lev> entry at that level or below that starts "
              "after the run, which regrids when it starts), or drop its setup file so it "
              "takes its land state from level 0.");
    }

    // Rebuild SLM arrays after the atmospheric arrays have been remade. The SLM transfer
    // path preserves its existing state while rebuilding fields on the new grids; ERF's
    // WRFInput initialization is not reread by SLM during this operation.
    if (solverChoice.lsm_type == LandSurfaceType::SLM) {
        IntVect lsm_ref_ratio(1);
        if (lev > 0) {
            lsm_ref_ratio = refRatio(lev-1);
        }
        lsm.Remake_Level(lev, vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel],
                         vars_new[lev][Vars::yvel], Geom(lev), Geom(0),
                         domain_bcs_type, lsm_ref_ratio, zero,
                         z_phys_nd[lev], nc_init_file, lev-1, lsm_ref_ratio);
        for (int mvar = 0; mvar < lsm_data[lev].size(); ++mvar) {
            lsm_data[lev][mvar] = lsm.Get_Data_Ptr(lev, mvar);
        }
        for (int mvar = 0; mvar < lsm_flux[lev].size(); ++mvar) {
            lsm_flux[lev][mvar] = lsm.Get_Flux_Ptr(lev, mvar);
        }
    } else {
        make_lsm_at_level(lev, true);
    }

    //
    // A level-0 remake replaces the MultiFabs that every finer level's model caches for
    // interp_from_lev0, so re-issue those pointers all the way up.
    //
    if (lev == 0) {
        for (int k = 1; k <= finest_level; ++k) {
            if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                lsm.Set_Source_Ptrs(k, 0);
            } else {
                lsm.Set_Lev0_Data_Ptr(k);
                lsm.Set_Lev0_Flux_Ptr(k);
            }
        }
    } else if (solverChoice.lsm_type == LandSurfaceType::SLM) {
        lsm.Set_Source_Ptrs(lev, lev-1);
    }

    const bool urban_enabled = solverChoice.urban_type != UrbanType::None &&
                               solverChoice.urban_enabled_lev[lev] == 1;
    // As above, m_SurfaceModel does not exist yet when restart() regrids level 0.
    if (m_SurfaceModel && (solverChoice.lsm_type != LandSurfaceType::None || urban_enabled)) {
        const int first_lev = (lev == 0) ? 0 : lev;
        const int last_lev = (lev == 0) ? finest_level : lev;

        if (urban_enabled) {
            m_SurfaceModel->set_model_data(lev, urban_data[lev], urban_data_name,
                                           SurfaceModelType::URBAN);
        }
        for (int k = first_lev; k <= last_lev; ++k) {
            if (solverChoice.lsm_type != LandSurfaceType::None) {
                m_SurfaceModel->set_model_data(k, lsm_data[k], lsm_data_name, SurfaceModelType::LAND);
                m_SurfaceModel->set_model_fluxes(k, lsm_flux[k], lsm_flux_name, SurfaceModelType::LAND);
                if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                    m_SurfaceModel->set_field_map_pointers("olen", k,
                                                           lsm_flux[k][lsm.Get_FluxIdx(k, "olen")], nullptr);
                }
            }
            m_SurfaceModel->calculate_weight_average(k, urb_frac_lev[k][0].get());
        }
    }

    // ********************************************************************************************
    // Update the SurfaceLayer arrays at this level
    // ********************************************************************************************
    apply_custom_binary_surface_data(lev, true);
    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        if (m_SurfaceLayer[ori] != nullptr) {
            const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
            if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
                int nlevs = finest_level+1;
                Vector<MultiFab*> mfv_old = {&vars_old[lev][Vars::cons], &vars_old[lev][Vars::xvel],
                                             &vars_old[lev][Vars::yvel], &vars_old[lev][Vars::zvel]};
                m_SurfaceLayer[ori]->make_SurfaceLayer_at_level(lev,nlevs,
                                                                mfv_old, Theta_prim[lev], Qv_prim[lev],
                                                                Qr_prim[lev], z_phys_nd[lev],
                                                                Hwave[lev].get(),Lwave[lev].get(),eddyDiffs_lev[lev].get(),
                                                                lsm_data[lev], lsm_data_name, lsm_flux[lev], lsm_flux_name,
                                                                sst_lev[lev], tsk_lev[lev], lmask_lev[lev], &mapfac[lev]);
            }
        }
    }
    // The land roughness of each column from its land-use category (land_type_lev, carried
    // over from the old grids and the level below): make_SurfaceLayer_at_level has set one z0.
    apply_seb_roughness_map(lev);

    // ********************************************************************************************
    // The RANS wall distance on the new grids: init_stuff reset it to bogus_large_value
    // ********************************************************************************************
    make_wall_dist(lev);

    // ********************************************************************************************
    // Set up the Rayleigh damping vectors at this (new) level
    // ********************************************************************************************
    if (solverChoice.dampingChoice.rayleigh_damp_U ||solverChoice.dampingChoice.rayleigh_damp_V ||
        solverChoice.dampingChoice.rayleigh_damp_W ||solverChoice.dampingChoice.rayleigh_damp_T)
    {
        initRayleigh_at_level(lev);
    }

    // The input-sponge profiles of this level, at the heights of its new grids.  RemakeLevel
    // runs only from regrid, after InitData_post has allocated them for every existing level
    // (a level-0 regrid on restart goes through MakeNewLevelFromScratch instead)
    if (solverChoice.spongeChoice.sponge_type == SpongeType::Input_Sponge) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(static_cast<int>(h_sponge_ptrs.size()) > lev &&
                                         static_cast<int>(h_sponge_ptrs[lev].size()) == Sponge::nvars_sponge,
            "RemakeLevel: the input-sponge profiles must be allocated before a regrid");
        setSpongeRef_at_level(lev);
    }

    if (sbm_state_manager) {
        remake_sbm_level(lev, time, ba, dm);
    }

    // The custom forcing of this level, on its new grids
    init_custom_forcing(lev, time);

    // SHOC's carried state, on the new grids where the old ones cover them. Elsewhere SHOC
    // starts afresh, as on a new level.
    if (native_shoc_driver[lev] && native_shoc_driver[lev]->has_carried_state()) {
        MultiFab shoc_carried(ba, dm, ShocDriver::NumCarried, 0);
        ShocDriver::set_carried_state_unknown(shoc_carried);
        native_shoc_driver[lev]->get_carried_state(shoc_carried);
        native_shoc_driver[lev]->set_carried_state(shoc_carried);
    }

    // Particle redistribute handled in timeStep() after regrid() completes.
    // Calling it here causes stale-grid crashes.
}

//
// Delete level data (overrides the pure virtual function in AmrCore)
// NOTE: this is only called for levels that no longer exist
//
void
ERF::ClearLevel (int lev)
{
    ResetFinerA2OPrecipSnapshot(lev);

    if (lev < static_cast<int>(mynnedmf_state.size()) && mynnedmf_state[lev]) {
        mynnedmf_state[lev]->clear();
    }
    if (micro) {
        micro->ClearLevel(lev);
        if (lev < static_cast<int>(qmoist.size())) { qmoist[lev].clear(); }
    }
    for (int iface = lev; iface <= lev + 1; ++iface) {
        if (iface >= 0 && iface < static_cast<int>(sbm_amr_flux_regs.size()) &&
            sbm_amr_flux_regs[iface] &&
            sbm_amr_flux_regs[iface]->has_outstanding_amount()) {
            Abort("SBM interface register was cleared with a pending reflux amount");
        }
    }
    if (auxiliary_inert_tracer && auxiliary_inert_tracer->is_defined(lev)) {
        auxiliary_inert_tracer->destroy(lev);
    }
    // A fresh SHOC driver: the old one's diagnostics (the cloud fraction radiation reads)
    // and carried state must not carry over to a level later made again on the same grids
    if (native_shoc_driver[lev]) {
        native_shoc_driver[lev] = std::make_unique<ShocDriver>(lev, solverChoice);
    }
    if (sbm_state_manager && sbm_state_manager->is_defined(lev)) {
        sbm_state_manager->destroy(lev);
    }
    if (sbm_transport && sbm_transport->is_defined(lev)) {
        sbm_transport->destroy(lev);
    }
    if (lev >= 0 && lev < static_cast<int>(sbm_amr_flux_regs.size())) {
        sbm_amr_flux_regs[lev].reset();
    }
    if (lev + 1 >= 0 && lev + 1 < static_cast<int>(sbm_amr_flux_regs.size())) {
        sbm_amr_flux_regs[lev + 1].reset();
    }
    bind_sbm_amr_flux_registers(lev - 1);
    bind_sbm_amr_flux_registers(lev + 1);
    for (int var_idx = 0; var_idx < Vars::NumTypes; ++var_idx) {
        vars_new[lev][var_idx].clear();
        vars_old[lev][var_idx].clear();
    }

    base_state[lev].clear();
    if (lev < static_cast<int>(rhotheta_src.size())) { rhotheta_src[lev].reset(); }
    if (lev < static_cast<int>(rhoqt_src.size()))    { rhoqt_src[lev].reset(); }
    if (lev < static_cast<int>(h_w_subsid.size()))   { h_w_subsid[lev].clear(); }
    if (lev < static_cast<int>(d_w_subsid.size()))   { d_w_subsid[lev].clear(); }

    rU_new[lev].clear();
    rU_old[lev].clear();
    rV_new[lev].clear();
    rV_old[lev].clear();
    rW_new[lev].clear();
    rW_old[lev].clear();

    if (lev > 0) {
        zmom_crse_rhs[lev].clear();
    }

    if ( (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) || (solverChoice.project_initial_velocity[lev] == 1) ) {
        pp_inc[lev].clear();
    }
    if (solverChoice.compressibility_type[lev] == CompressibilityType::FullyCompressible) {
        lagged_delta_rt[lev].clear();
    }
    mp_heating[lev].reset();
    mp_preview[lev].reset();
    avg_xmom[lev].clear();
    avg_ymom[lev].clear();
    avg_zmom[lev].clear();

    // Clears the integrator memory
    mri_integrator_mem[lev].reset();

    // Clears the map of the vertical extent of the grid column over each (i,j)
    column_kextent[lev].reset();

    // Clears the coarse/fine ghost cell masks of the implicit vertical solves
    for (auto& m : cf_implicit_mask[lev]) { m.reset(); }

    // Clears the physical boundary condition routines
    physbcs_cons[lev].reset();
    physbcs_u[lev].reset();
    physbcs_v[lev].reset();
    physbcs_w[lev].reset();
    physbcs_base[lev].reset();
    physbcs_base_new[lev].reset();

    // Frees the flux register (only allocated for TwoWay coupling)
    advflux_reg[lev].reset();

    // Clears the 2D arrays
    // Every slice, not only when slice 0 exists: a level made part-way through a run, or
    // given later slices as level 0 reads them, can hold slices > 0 without slice 0, and
    // those must not survive onto the new grids.
    for (auto& sst : sst_lev[lev]) { sst.reset(); }
    for (auto& tsk : tsk_lev[lev]) { tsk.reset(); }
    underlying_lmask_lev[lev].reset();
    wrf_surface_fields.clear(lev);
    if (lat_m[lev]) {
        lat_m[lev].reset();
    }
    if (lon_m[lev]) {
        lon_m[lev].reset();
    }
    if (sinPhi_m[lev]) {
        sinPhi_m[lev].reset();
    }
    if (cosPhi_m[lev]) {
        cosPhi_m[lev].reset();
    }

#ifdef ERF_USE_FFT
    // Clear any FFT solvers built at this level
    if (m_3D_poisson.size() > lev) {
        for (int n = 0; n < m_3D_poisson[lev].size(); n++) {
            m_3D_poisson[lev][n].reset();
        }
    }
    if (m_2D_poisson.size() > lev) {
        for (int n = 0; n < m_2D_poisson[lev].size(); n++) {
            m_2D_poisson[lev][n].reset();
        }
    }
#endif

    // This level is going away, so nothing is pending for its radiation.  Whichever routine
    // builds the level next is responsible for setting this again.
    if (lev < static_cast<int>(rad_interp_from_coarse_pending.size())) {
        rad_interp_from_coarse_pending[lev] = 0;
    }
    if (lev < static_cast<int>(rad_fluxes_filled.size())) { rad_fluxes_filled[lev] = 0; }

    // Release the EB factories of the level's grids.  Whichever routine builds the level next
    // builds them again for its new grids; until then nothing may read them.
    if (lev < static_cast<int>(eb.size()) && eb[lev]) {
        eb[lev]->clear_factories();
    }
    // Only deferred fitted-building geometry owns one index space per level. Every other EB
    // path shares the hierarchy made by initializeEB(), so deleting one level must not erase it.
    if (defer_fitted_building_eb() &&
        lev < static_cast<int>(eb_index_space.size()) && eb_index_space[lev] != nullptr) {
        amrex::EB2::IndexSpace::erase(
            const_cast<amrex::EB2::IndexSpace*>(eb_index_space[lev]));
        eb_index_space[lev] = nullptr;
        mapped_building_roof[lev].reset();
    }
    if (lev < static_cast<int>(immersed_building_heights.size())) {
        immersed_building_heights[lev].reset();
    }

    // Drop the level from the surface model too, so its level count (used by its
    // checkpoint) matches finest_level once regridding has removed levels.
    if (m_SurfaceModel) {
        m_SurfaceModel->clear_level(lev);
    }
}

//
// (Re)build the land surface model at this level on the level's *current* grids.
//
// This must be called after vars_new[lev][Vars::cons] has been (re)defined on the new grids.
//
void
ERF::make_lsm_at_level (int lev, bool from_regrid,
                        int source_lev, bool source_is_raw_input,
                        bool initialize_now)
{
#ifndef ERF_USE_NETCDF
    amrex::ignore_unused(from_regrid, initialize_now);
#endif
    int lsm_data_size  = lsm.Get_Data_Size();
    int lsm_flux_size  = lsm.Get_Flux_Size();
    lsm_data[lev].resize(lsm_data_size);
    lsm_data_name.resize(lsm_data_size);
    lsm_flux[lev].resize(lsm_flux_size);
    lsm_flux_name.resize(lsm_flux_size);
    lsm.Define(lev, solverChoice);

    // Check if we'll be using surface-only init (atmospheric state comes later from FillCoarsePatch)
    // Only applies to fine levels (lev > 0) with WRFInput during initial level creation.
    // Metgrid files only contain surface data anyway, so this doesn't apply to Metgrid.
    // initialize_now is used when WRF surface fields must be read into the LSM before
    // the atmospheric state is interpolated from coarse.
    bool will_use_surface_only = false;
#ifdef ERF_USE_NETCDF
    if (!initialize_now && !from_regrid && lev > 0 && !nc_init_file[lev].empty() &&
        solverChoice.init_type == InitType::WRFInput) {
        will_use_surface_only = solverChoice.interp_atmos_from_coarse;
    }
#endif

    // Defer initialization only when surface-only initialization has not requested it yet.
    if (solverChoice.lsm_type != LandSurfaceType::None && !will_use_surface_only) {
#ifdef ERF_USE_NETCDF
        if (solverChoice.init_type == InitType::WRFInput) {
            lsm.Set_WRF_Nest_Hierarchy(&wrf_nest_hierarchy);
            lsm.Set_Nest_Start_Times(&nc_init_file_start);
        }
#endif
        IntVect RefRatio(1);
        for (int l = 0; l < lev; ++l) { RefRatio *= refRatio(l); }
        lsm.Init(lev, vars_new[lev][Vars::cons], vars_new[lev][Vars::xvel],
                 vars_new[lev][Vars::yvel], Geom(lev), Geom(0),
                 domain_bcs_type, RefRatio, zero, z_phys_nd[lev],
                 nc_init_file); // dummy dt value
    }

    // Access LSM data pointers only after initialization.
    if (solverChoice.lsm_type != LandSurfaceType::None && !will_use_surface_only) {
        for (int mvar(0); mvar<lsm_data[lev].size(); ++mvar) {
            lsm_data[lev][mvar] = lsm.Get_Data_Ptr(lev,mvar);
            lsm_data_name[mvar] = lsm.Get_DataName(mvar);
        }
        for (int mvar(0); mvar<lsm_flux[lev].size(); ++mvar) {
            lsm_flux[lev][mvar] = lsm.Get_Flux_Ptr(lev,mvar);
            lsm_flux_name[mvar] = lsm.Get_FluxName(mvar);
        }
        if (lev > 0) {
            if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                const int source = (source_lev >= 0) ? source_lev : 0;
                lsm.Set_Source_Ptrs(lev, source);

                // A file-less finer level inherits SLM state from level 0 or its parent.
                // ERF-populated WRFInput fields are transferred raw so SLM performs its
                // conversions once; idealized fields use the already-processed state.
                // A metgrid level always has its own file, from which it reads its land
                // state (init_lsm_from_metgrid).
                if ((restart_chkfile.empty() || source_lev >= 0) &&
                    !has_own_init_file(lev) &&
                    solverChoice.init_type != InitType::Metgrid) {
                    IntVect source_ref_ratio(1);
                    if (source_lev < 0) {
                        for (int l = 0; l < lev; ++l) {
                            source_ref_ratio *= refRatio(l);
                        }
                    } else {
                        source_ref_ratio = refRatio(source_lev);
                    }

                    const LSMTransferMode mode =
                        source_is_raw_input ? LSMTransferMode::RawInput
                                            : LSMTransferMode::ProcessedState;
                    lsm.Initialize_From_Source(lev, source, source_ref_ratio, mode);
                }
            } else {
                lsm.Set_Lev0_Data_Ptr(lev);
                lsm.Set_Lev0_Flux_Ptr(lev);
            }
        }
    }
}

namespace erf_detail_MakeNewLevel {
/**
 * Set the thin-body flux mask to 0 on the listed faces.  The mask lives in the default
 * arena, which is device memory on GPU builds, so the faces are copied to the device and
 * set in a kernel; the diagnostic print loops over the host list and reads no device memory.
 */
void
mask_thin_body_faces (iMultiFab& imask, const Vector<IntVect>& faces, int dir, const char* name)
{
    if (faces.empty()) { return; }
    const int nf = static_cast<int>(faces.size());
    Gpu::DeviceVector<IntVect> d_faces(nf);
    Gpu::copy(Gpu::hostToDevice, faces.begin(), faces.end(), d_faces.begin());
    const IntVect* f = d_faces.data();
    for (MFIter mfi(imask, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Array4<int> const& imask_arr = imask.array(mfi);
        const Box fbx = mfi.nodaltilebox(dir);
        ParallelFor(nf, [=] AMREX_GPU_DEVICE (int iv) noexcept
        {
            if (fbx.contains(f[iv])) { imask_arr(f[iv]) = 0; }
        });
        for (const auto& faceidx : faces) {
            if (fbx.contains(faceidx)) {
                amrex::AllPrint() << "  mask " << name << " at " << faceidx << std::endl;
            }
        }
    }
    // The MFIter may have launched on several streams; wait for all of them before d_faces
    // goes out of scope (a one-time setup, so a device-wide sync costs nothing)
    Gpu::synchronize();
}
} // namespace
using namespace erf_detail_MakeNewLevel;

void
ERF::init_thin_body (int lev, const BoxArray& ba, const DistributionMapping& dm)
{
    //********************************************************************************************
    // Thin immersed body
    // *******************************************************************************************
#if 0
    if ((solverChoice.advChoice.zero_xflux.size() > 0) ||
        (solverChoice.advChoice.zero_yflux.size() > 0) ||
        (solverChoice.advChoice.zero_zflux.size() > 0))
    {
        overset_imask[lev] = std::make_unique<iMultiFab>(ba,dm,1,0);
        overset_imask[lev]->setVal(1); // == value is unknown (to be solved)
    }
#endif

    if (solverChoice.advChoice.zero_xflux.size() > 0) {
        amrex::Print() << "Setting up thin immersed body for "
            << solverChoice.advChoice.zero_xflux.size() << " xfaces" << std::endl;
        BoxArray ba_xf(ba);
        ba_xf.surroundingNodes(0);
        thin_xforce[lev] = std::make_unique<MultiFab>(ba_xf,dm,1,0);
        thin_xforce[lev]->setVal(0.0);
        xflux_imask[lev] = std::make_unique<iMultiFab>(ba_xf,dm,1,0);
        xflux_imask[lev]->setVal(1);
        mask_thin_body_faces(*xflux_imask[lev], solverChoice.advChoice.zero_xflux, 0, "xface");
    } else {
        thin_xforce[lev] = nullptr;
        xflux_imask[lev] = nullptr;
    }

    if (solverChoice.advChoice.zero_yflux.size() > 0) {
        amrex::Print() << "Setting up thin immersed body for "
            << solverChoice.advChoice.zero_yflux.size() << " yfaces" << std::endl;
        BoxArray ba_yf(ba);
        ba_yf.surroundingNodes(1);
        thin_yforce[lev] = std::make_unique<MultiFab>(ba_yf,dm,1,0);
        thin_yforce[lev]->setVal(0.0);
        yflux_imask[lev] = std::make_unique<iMultiFab>(ba_yf,dm,1,0);
        yflux_imask[lev]->setVal(1);
        mask_thin_body_faces(*yflux_imask[lev], solverChoice.advChoice.zero_yflux, 1, "yface");
    } else {
        thin_yforce[lev] = nullptr;
        yflux_imask[lev] = nullptr;
    }

    if (solverChoice.advChoice.zero_zflux.size() > 0) {
        amrex::Print() << "Setting up thin immersed body for "
            << solverChoice.advChoice.zero_zflux.size() << " zfaces" << std::endl;
        BoxArray ba_zf(ba);
        ba_zf.surroundingNodes(2);
        thin_zforce[lev] = std::make_unique<MultiFab>(ba_zf,dm,1,0);
        thin_zforce[lev]->setVal(0.0);
        zflux_imask[lev] = std::make_unique<iMultiFab>(ba_zf,dm,1,0);
        zflux_imask[lev]->setVal(1);
        mask_thin_body_faces(*zflux_imask[lev], solverChoice.advChoice.zero_zflux, 2, "zface");
    } else {
        thin_zforce[lev] = nullptr;
        zflux_imask[lev] = nullptr;
    }
}
