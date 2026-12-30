/**
 * \file ERF.cpp
 */

/**
 * Main class in ERF code, instantiated from main.cpp
*/

#include <algorithm>
#include <limits>
#include <filesystem>
#include <memory>
#include "ERF_Constants.H"

#include "ERF_EOS.H"
#include "ERF_SaturationUtils.H"
#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_SampleData.H"
#include "ERF_StationSampler.H"
#include "ERF_ReadCheckpointMF.H"
#include "AMReX_buildInfo.H"
#include "AMReX_FileSystem.H"
#include "AMReX_Random.H"
#include "AMReX_WriteEBSurface.H"

#include "ERF_EpochTime.H"
#include "ERF_IntervalMeansCheckpoint.H"
#include "ERF_PlotfileSelection.H"
#include "ERF_Utils.H"
#include "ERF_PlanarBoundary.H"
#include "ERF_SEBLandAverageDown.H"
#include "ERF_SEBSurfaceAlbedo.H"
#include "ERF_SEBLandFill.H"
#include "ERF_SEBSkinInit.H"
#include "ERF_SEBSoilInit.H"
#include "ERF_SEBSurfaceMaps.H"
#include "ERF_SEBTypeMaps.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_TerrainFileChecks.H"
#include "ERF_SrcHeaders.H"
//#include "ERF_BuoyancyUtils.H"

#ifdef ERF_USE_NETCDF
#include "ERF_NCInterface.H"
#include "ERF_ReadFromWRFInput.H"
#include "ERF_ReadFromWRFBdy.H"
#endif

#ifdef ERF_USE_FIRE
#include "ERF_FirePrerequisites.H"
#include "ERF_FireEngineRegistry.H"
#endif

#ifdef ERF_USE_FLOOD
#include "ERF_FloodPrerequisites.H"
#include "ERF_FloodEngineRegistry.H"
#endif

using namespace amrex;

double ERF::startCPUTime        = 0.0;
double ERF::previousCPUTimeUsed = 0.0;

Vector<RefinementCriterion> ERF::ref_criteria;

SolverChoice ERF::solverChoice;

double ERF::start_time    = 0.0;
//
// Note: stop_time is total time, NOT elapsed time
//
double ERF::stop_time     = std::numeric_limits<double>::max();

#ifdef ERF_USE_NETCDF
double ERF::start_bdy_time     =  0.0;
double ERF::final_bdy_time     = -1.0;
bool   ERF::use_theta_m_bdy    = false;

double ERF::start_low_time     =  0.0;
double ERF::final_low_time     = -1.0;

double ERF::bdy_time_interval  = std::numeric_limits<double>::max();
double ERF::low_time_interval  = std::numeric_limits<double>::max();
#endif

// Time step control
Real ERF::cfl            = Real(0.8);
Real ERF::sub_cfl        = Real(0.7);
Real ERF::init_shrink    = one;
Real ERF::change_max     = Real(1.1);
double ERF::dt_max_initial = static_cast<double>(bogus_large_value);
double ERF:: dt_max        = 1.0e9;

// Explicit eddy-diffusion time-step check (ERF::ComputeDt)
bool ERF::diffusive_dt_check = false;
bool ERF::diffusive_dt_limit = false;
Real ERF::diffusive_cfl      = myhalf;

int  ERF::fixed_mri_dt_ratio = 0;
bool ERF::fixed_dt_cfl_limit = true;

// Dictate verbosity in screen output
int  ERF::verbose       = 0;
int  ERF::mg_verbose    = 0;
bool ERF::use_fft       = false;

// Should we check the solution for NaNs every time step?
// 1: check state/vels after dycore, state after microphysics, and state/vels at end of full time step
// 2: add checks of state before dycore and of slow rhs
int ERF::check_for_nans = 0;

// Frequency of diagnostic output
int  ERF::sum_interval  = -1;
double ERF::sum_per       = -1.0;

int  ERF::pert_interval = -1;

int ERF::last_plot3d_file_step_1 = -1;
int ERF::last_plot3d_file_step_2 = -1;
int ERF::last_plot2d_file_step_1 = -1;
int ERF::last_plot2d_file_step_2 = -1;
int ERF::last_check_file_step    = -1;

double ERF::last_plot3d_file_time_1 = 0.0;
double ERF::last_plot3d_file_time_2 = 0.0;
double ERF::last_plot2d_file_time_1 = 0.0;
double ERF::last_plot2d_file_time_2 = 0.0;
double ERF::last_check_file_time    = 0.0;

#ifdef ERF_USE_FIRE
// double: writeNow() takes double&, as for the other plot times. Starts at 0 like
// them (and is realigned on restart), so fire plots land on k * fire_plot_per.
double ERF::last_fire_plot_time = 0.0;
#endif

#ifdef ERF_USE_FLOOD
// As last_fire_plot_time: flood plots land on k * flood_plot_per
double ERF::last_flood_plot_time = 0.0;
#endif

bool ERF::plot_file_on_restart = true;

// Native AMReX vs NetCDF
PlotFileType ERF::plotfile3d_type_1  = PlotFileType::None;
PlotFileType ERF::plotfile3d_type_2  = PlotFileType::None;
PlotFileType ERF::plotfile2d_type_1  = PlotFileType::None;
PlotFileType ERF::plotfile2d_type_2  = PlotFileType::None;

// NetCDF wrfinput (initialization) file(s)
Vector<Vector<std::string>> ERF::nc_init_file = {{""}}; // Must provide via input
Vector<Vector<int>>         ERF::have_read_nc_init_file = {{0}};
Vector<Vector<double>>      ERF::nc_init_file_start;
Vector<Vector<int>>         ERF::have_tagged_nc_init_file;

// NetCDF wrfbdy (lateral boundary) file
std::string ERF::nc_bdy_file; // Must provide via input

// NetCDF wrflow (bottom boundary) file
std::string ERF::nc_low_file; // Must provide via input
Vector<std::string> ERF::nc_low_file_at_level;

// 2D BndryRegister output (for ingestion by AMR-Wind)
int  ERF::output_bndry_planes            = 0;
int  ERF::bndry_output_planes_interval   = -1;
double ERF::bndry_output_planes_per        = -1.0;
double ERF::bndry_output_planes_start_time =  0.0;

// 2D BndryRegister input
int  ERF::input_bndry_planes             = 0;

#ifdef ERF_USE_NETCDF
double read_start_time_from_wrfinput (int lev, const std::string& fname);
double read_start_time_from_metgrid  (int lev, const std::string& fname);
#endif

// advance solution to final time
void
ERF::Evolve ()
{
    BL_PROFILE_VAR("ERF::Evolve()", evolve);

    //
    // cur_time = t_new is elapsed time, not total time
    // stop_time is total time
    // Tracked in double to avoid float32 drift over many timesteps in single-precision builds.
    double cur_time = static_cast<double>(t_new[0]);

    // Write fire output at time 0 (initial condition)
#ifdef ERF_USE_FIRE
    if (m_fire_coupler && istep[0] == 0 && (m_fire_plot_int > 0 || m_fire_plot_per > zero)) {
        m_fire_coupler->engine().write_plotfile(m_fire_plot_file, cur_time, istep[0]);
        // the next fire plot is one period on, as for the other initial outputs
        if (m_fire_plot_per > zero) {last_fire_plot_time += m_fire_plot_per;}
        if (m_fire_coupler->params().fire_debug) {
            amrex::Print() << "[FIRE] Initial fire output written at time 0" << std::endl;
        }
    }
#endif
#ifdef ERF_USE_FLOOD
    if (m_flood_coupler && istep[0] == 0 && (m_flood_plot_int > 0 || m_flood_plot_per > zero)) {
        m_flood_coupler->engine().write_plotfile(m_flood_plot_file, static_cast<Real>(cur_time), istep[0]);
        if (m_flood_plot_per > zero) {last_flood_plot_time += m_flood_plot_per;}
    }
#endif

    // Take one coarse timestep by calling timeStep -- which recursively calls timeStep
    //      for finer levels (with or without subcycling)
    for (int step = istep[0]; (step < max_step) && (start_time+cur_time < stop_time); ++step)
    {
        if (use_datetime) {
            Print() << "\n" << getTimestamp(start_time+cur_time, datetime_format)
                    << " (" << cur_time << " s elapsed)" << std::endl;
        }
        Print() << "\nCoarse STEP " << step+1 << " starts ..." << std::endl;

        ComputeDt(step, cur_time);

        // Make sure we have read enough of the boundary plane data to make it through this timestep
        if (input_bndry_planes)
        {
            m_r2d->read_input_files(cur_time+start_time,dt[0],m_bc_extdir_vals);
        }

#ifdef ERF_USE_PARTICLES
        // We call this every time step with the knowledge that the particles may be
        //    initialized at a later time than the simulation start time.
        // The ParticleContainer carries a "start time" so the initialization will happen
        //    only when a) time > start_time, and b) particles have not yet been initialized
        initializeTracers((ParGDBBase*)GetParGDB(),z_phys_nd,cur_time);
#endif

        if (solverChoice.custom_binary_lateral_forcing) {
            for(int lev=0;lev<finest_level+1;lev++){
                WeatherDataInterpolation(lev,cur_time,z_phys_nd,false);
            }
        }

        if (solverChoice.custom_binary_surface_forcing) {
            for(int lev=0;lev<finest_level+1;lev++){
                SurfaceDataInterpolation(lev,cur_time,z_phys_nd,false);
                apply_custom_binary_surface_data(lev, false);
            }
        }

        auto dEvolveTime0 = amrex::second();

        int iteration = 1;
        timeStep(0, cur_time, iteration);

#ifdef ERF_USE_DUST
        // The dust model's own state, over the level-0 step just taken
        advance_dust_model(step, cur_time);
#endif

        cur_time += static_cast<double>(dt[0]);
        t_new[0] = cur_time;

        Print() << "Coarse STEP " << step+1 << " ends." << " TIME = " << cur_time
                << " DT = " << dt[0]  << std::endl;

        if (check_for_nans > 0) {
            amrex::Print() << "Testing new state and vels for NaNs at end of timestep" << std::endl;
            for (int lev = 0; lev <= finest_level; ++lev) {
                check_state_for_nans(vars_new[lev][IntVars::cons]);
                check_vels_for_nans(vars_new[lev][Vars::xvel],vars_new[lev][Vars::yvel],vars_new[lev][Vars::zvel]);
            }
        }

        if (verbose > 0)
        {
            auto dEvolveTime = amrex::second() - dEvolveTime0;
            ParallelDescriptor::ReduceRealMax(dEvolveTime,ParallelDescriptor::IOProcessorNumber());
            amrex::Print() << "Timestep time = " << dEvolveTime << " seconds." << '\n';
        }

        post_timestep(step, cur_time, dt[0]);

        WriteAtIntermediateTime(step, cur_time);

#ifdef AMREX_MEM_PROFILING
        {
            std::ostringstream ss;
            ss << "[STEP " << step+1 << "]";
            MemProfiler::report(ss.str());
        }
#endif

        if (start_time+cur_time >= stop_time - 1.e-6*dt[0]) break;
    }

    WriteAtFinalTime();

#ifdef ERF_USE_MOVING_BODIES
    // The structure model closes its own files and solvers, after the last plotfile and checkpoint
    if (m_structure_model) { m_structure_model->finalize(); }
#endif

    flush_stations();

    BL_PROFILE_VAR_STOP(evolve);
}

void
ERF::WriteAtIntermediateTime (int step, double cur_time)
{
    int plotfiles_3d_written = 0;
    bool interval_diagnostic_consumed = false;
    if (writeNow(cur_time, step+1, m_plot3d_int_1, m_plot3d_per_1, dt[0], last_plot3d_file_time_1)) {
        last_plot3d_file_step_1 = step+1;
        const bool wrote_plotfile = Write3DPlotFile(1,plotfile3d_type_1,plot3d_var_names_1);
        if (wrote_plotfile) {
            ++plotfiles_3d_written;
            interval_diagnostic_consumed = interval_diagnostic_consumed ||
                erf_plotfile::plot3d_selection_has_interval_mean_diagnostic(plot3d_var_names_1);
        }
        for (int lev = 0; lev <= finest_level; ++lev) {lsm.Plot(lev, step+1);}
        if (m_plot3d_per_1 > zero) {last_plot3d_file_time_1 += m_plot3d_per_1;}
    }
    if (writeNow(cur_time, step+1, m_plot3d_int_2, m_plot3d_per_2, dt[0], last_plot3d_file_time_2)) {
        last_plot3d_file_step_2 = step+1;
        const bool wrote_plotfile = Write3DPlotFile(2,plotfile3d_type_2,plot3d_var_names_2);
        if (wrote_plotfile) {
            ++plotfiles_3d_written;
            interval_diagnostic_consumed = interval_diagnostic_consumed ||
                erf_plotfile::plot3d_selection_has_interval_mean_diagnostic(plot3d_var_names_2);
        }
        for (int lev = 0; lev <= finest_level; ++lev) {lsm.Plot(lev, step+1);}
        if (m_plot3d_per_2 > zero) {last_plot3d_file_time_2 += m_plot3d_per_2;}
    }
    ResetIntervalMeansAfter3DPlotfileBatch(plotfiles_3d_written,
                                           interval_diagnostic_consumed);

    if (writeNow(cur_time, step+1, m_plot2d_int_1, m_plot2d_per_1, dt[0], last_plot2d_file_time_1)) {
        last_plot2d_file_step_1 = step+1;
        Write2DPlotFile(1,plotfile2d_type_1,plot2d_var_names_1);
        if (m_plot2d_per_1 > zero) {last_plot2d_file_time_1 += m_plot2d_per_1;}
    }

    if (writeNow(cur_time, step+1, m_plot2d_int_2, m_plot2d_per_2, dt[0], last_plot2d_file_time_2)) {
        last_plot2d_file_step_2 = step+1;
        Write2DPlotFile(2,plotfile2d_type_2,plot2d_var_names_2);
        if (m_plot2d_per_2 > zero) {last_plot2d_file_time_2 += m_plot2d_per_2;}
    }

#ifdef ERF_USE_FIRE
    if (m_fire_coupler && (m_fire_plot_int > 0 || m_fire_plot_per > zero)) {
        if (writeNow(cur_time, step+1, m_fire_plot_int, m_fire_plot_per, dt[0], last_fire_plot_time)) {
            m_fire_coupler->engine().write_plotfile(m_fire_plot_file, cur_time, step+1);
            if (m_fire_plot_per > zero) {last_fire_plot_time += m_fire_plot_per;}
        }
    }
#endif
#ifdef ERF_USE_FLOOD
    if (m_flood_coupler && (m_flood_plot_int > 0 || m_flood_plot_per > zero)) {
        if (writeNow(cur_time, step+1, m_flood_plot_int, m_flood_plot_per, dt[0], last_flood_plot_time)) {
            m_flood_coupler->engine().write_plotfile(m_flood_plot_file, static_cast<Real>(cur_time), step+1);
            if (m_flood_plot_per > zero) {last_flood_plot_time += m_flood_plot_per;}
        }
    }
#endif

    for (int i = 0; i < m_subvol_int.size(); i++) {
        if (writeNow(cur_time, step+1, m_subvol_int[i], m_subvol_per[i], dt[0], last_subvol_time[i])) {
            last_subvol_step[i] = step+1;
            WriteSubvolume(i,subvol3d_var_names);
            if (m_subvol_per[i] > zero) {last_subvol_time[i] += m_subvol_per[i];}
        }
    }

#ifdef ERF_USE_DUST
    // Dust output before the checkpoint, so a checkpoint of this step records
    // the step's dust output as written and a restart from it does not repeat it
    if (m_dust_model) { m_dust_model->write_output(step+1, cur_time, false); }
#endif

    if (writeNow(cur_time, step+1, m_check_int, m_check_per, dt[0], last_check_file_time)) {
        last_check_file_step = step+1;
        WriteCheckpointFile();
        if (m_check_per > zero) {last_check_file_time += m_check_per;}
    }
}

void
ERF::WriteAtFinalTime ()
{
    // Write plotfiles at final time
    int plotfiles_3d_written = 0;
    bool interval_diagnostic_consumed = false;
    if ( (m_plot3d_int_1 > 0 || m_plot3d_per_1 > zero) && istep[0] > last_plot3d_file_step_1 ) {
        const bool wrote_plotfile = Write3DPlotFile(1,plotfile3d_type_1,plot3d_var_names_1);
        if (wrote_plotfile) {
            ++plotfiles_3d_written;
            interval_diagnostic_consumed = interval_diagnostic_consumed ||
                erf_plotfile::plot3d_selection_has_interval_mean_diagnostic(plot3d_var_names_1);
        }
        if (m_plot3d_per_1 > zero) {last_plot3d_file_time_1 += m_plot3d_per_1;}
    }
    if ( (m_plot3d_int_2 > 0 || m_plot3d_per_2 > zero) && istep[0] > last_plot3d_file_step_2) {
        const bool wrote_plotfile = Write3DPlotFile(2,plotfile3d_type_2,plot3d_var_names_2);
        if (wrote_plotfile) {
            ++plotfiles_3d_written;
            interval_diagnostic_consumed = interval_diagnostic_consumed ||
                erf_plotfile::plot3d_selection_has_interval_mean_diagnostic(plot3d_var_names_2);
        }
        if (m_plot3d_per_2 > zero) {last_plot3d_file_time_2 += m_plot3d_per_2;}
    }
    ResetIntervalMeansAfter3DPlotfileBatch(plotfiles_3d_written,
                                           interval_diagnostic_consumed);
    if ( (m_plot2d_int_1 > 0 || m_plot2d_per_1 > zero) && istep[0] > last_plot2d_file_step_1 ) {
        Write2DPlotFile(1,plotfile2d_type_1,plot2d_var_names_1);
        if (m_plot2d_per_1 > zero) {last_plot2d_file_time_1 += m_plot2d_per_1;}
    }
    if ( (m_plot2d_int_2 > 0 || m_plot2d_per_2 > zero) && istep[0] > last_plot2d_file_step_2) {
        Write2DPlotFile(2,plotfile2d_type_2,plot2d_var_names_2);
        if (m_plot2d_per_2 > zero) {last_plot2d_file_time_2 += m_plot2d_per_2;}
    }

    for (int i = 0; i < m_subvol_int.size(); i++) {
        if ( (m_subvol_int[i] > 0 || m_subvol_per[i] > zero) && istep[0] > last_subvol_step[i]) {
            WriteSubvolume(i,subvol3d_var_names);
            if (m_subvol_per[i] > zero) {last_subvol_time[i] += m_subvol_per[i];}
        }
    }

#ifdef ERF_USE_DUST
    // Dust output before the checkpoint, as in WriteAtIntermediateTime
    if (m_dust_model) { m_dust_model->write_output(istep[0], t_new[0], true); }
#endif

    if ( (m_check_int > 0 || m_check_per > zero) && istep[0] > last_check_file_step) {
        WriteCheckpointFile();
        if (m_check_per > zero) {last_check_file_time += m_check_per;}
    }
}

void
ERF::ResetIntervalMeansAfter3DPlotfileBatch (int plotfiles_written,
                                             bool interval_diagnostic_consumed)
{
    if (!erf_plotfile::plot3d_batch_resets_interval_means(
            plotfiles_written, interval_diagnostic_consumed,
            solverChoice.compute_mean_vars,
            solverChoice.mean_vars_reset_mode)) {
        return;
    }

    ResetIntervalMeans();
}

void
ERF::ResetIntervalMeans ()
{
    for (int lev = 0; lev <= finest_level; ++lev) {
        if (interval_means[lev] != nullptr) {
            interval_means[lev]->setVal(zero);
            t_mean_cnt[lev] = 0.0;
        }
    }
}

// True when a level takes its radiation fields from its parent instead of sweeping.
//
// The column sweep needs a whole column inside ONE box, so the question is whether every
// box spans the domain in z, not whether the boxes together do. A bounding-box test gets
// three layouts right and one wrong: a level tagged at genuinely different heights in
// different horizontal regions has a bounding box reaching both domain ends while no single
// box holds a column.
//
// Every model uses this same per-box test, rad_boxes_span_column (RRTMGP and RadiationSimple
// in their Init, the two-stream solver in its advance), so derive it from the grids here. That
// also covers the two-stream model, which has no IRadiation object to ask.
//
// This lives here, rather than as a lambda in one caller, because three places have to
// agree about it: advance_radiation (which routes such a level through
// interp_rad_from_coarse), the two-stream solver's own early return, and post_timestep,
// which must not average a surface state down off a level that never advanced it.
bool
ERF::rad_level_needs_interpolation (int lev) const
{
    if (lev <= 0) { return false; }
    return !rad_boxes_span_column(grids[lev], geom[lev].Domain());
}

// The two-stream ground balance runs on every level that sweeps, and on a level above 0 that
// takes its radiation from its parent when all of its boxes start on the ground
// (TwoStreamRadiation::balance_on_nest() has the conditions). There it forms its net
// radiation from the parent's downwelling (fill_seb_nest_forcing()), so it evolves a skin of
// its own, the surface layer couples to it, and the state averages down as on any level that
// sweeps. A nest aloft, or one with buildings or a land-surface model, keeps none: those
// places test this rather than rad_level_needs_interpolation().
//
// The buildings are asked through the input (erf.ibseb.two_stream_buildings), which puts a
// building cover on every level, and not through TwoStreamRadiation::has_building_cover():
// the cover is set in init_ibseb (InitData_post), after the file reads of the level
// (init_seb_skin_from_file and the others) have already asked this.
bool
ERF::seb_balance_runs (int lev) const
{
    if (!rad_level_needs_interpolation(lev)) { return true; }
    // The parent supplies the downwelling the nest's balance takes, so the parent's balance
    // must run too. With the conditions above it always does (a nest on the ground cannot
    // sit inside a nest aloft, and the buildings and the land model apply to every level);
    // the test keeps the rule explicit.
    return solverChoice.rad_type == RadiationType::TwoStream &&
           !ibseb_two_stream_buildings() &&
           two_stream_rad.balance_on_nest(lev, grids[lev], geom[lev].Domain()) &&
           seb_balance_runs(lev-1);
}

// The topographic correction on the force-restore ground (topo_shades_seb_ground()) needs the
// level's own sweep: a nest on the ground whose boxes do not span the column takes its
// parent's downwelling, beam included, with no direct factor of its own. Called from
// init_stuff after two_stream_rad.define_level, so a level made at the start, at a restart
// or by a regrid is refused when it is made, not at its first radiation step. The conditions
// are those of seb_balance_runs(lev), on the new boxes @p ba (grids[lev] is not yet set on a
// regrid). The buildings are asked through the input, as there: the cover is set later.
void
ERF::check_topo_ground_nest (int lev, const BoxArray& ba) const
{
    if (lev <= 0 || !solverChoice.topo_shades_seb_ground() ||
        solverChoice.rad_type != RadiationType::TwoStream || ibseb_two_stream_buildings()) {
        return;
    }
    if (two_stream_rad.balance_on_nest(lev, ba, geom[lev].Domain()) && seb_balance_runs(lev-1)) {
        Abort("erf.topo_shading or erf.slope_rad with the force-restore ground "
              "(erf.radiation.seb_*) cannot be used with a nest on the ground whose boxes do "
              "not span the column: level " + std::to_string(lev) + " is refused when it is "
              "made. Its balance takes its parent's radiation, which the correction does not "
              "reach; refine the whole column (amr.refine_whole_domain_dir = 2)");
    }
}

// The downwelling radiation at the ground of the parent (beam, diffuse shortwave, longwave;
// ForceRestoreLand::surface_downwelling()) interpolated onto a nest on the ground, before
// its balance step. The parent advanced first in this step, so it is the parent's radiation
// of this step, or, under subcycling, of the parent step that contains it -- the step whose
// heating rates interp_rad_from_coarse gives the nest. Conservative interpolation in x and y
// with limited slopes, so it makes no new extremes and no negative flux. Returns false when
// the parent has no field yet (the first step of a parent built from coarse), and the nest
// then takes no balance step; true also when the nest's balance takes no radiation
// (erf.radiation.seb_use_radiation_fluxes = false), with nothing to fill.
bool
ERF::fill_seb_nest_forcing (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0);
    MultiFab* fine = force_restore_land.nest_downwelling(lev);
    if (!fine) { return true; }
    if (!force_restore_land.surface_downwelling(lev-1)) { return false; }
    MultiFab* crse = force_restore_land.nest_downwelling(lev-1);
    // The coarse halo feeds the stencil, as in fill_seb_from_coarse.
    seb_extend_halo(*crse, geom[lev-1]);
    const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);
    const Vector<BCRec> bcs(fine->nComp(), domain_bcs_type[BCVars::cons_bc]);
    InterpFromCoarseLevel(*fine, fine->nGrowVect(),
                          IntVect(0,0,0),          // no ghosts outside the domain
                          *crse, 0, 0, fine->nComp(),
                          geom[lev-1], geom[lev],
                          rr2d, &cell_cons_interp,
                          bcs, 0);
    return true;
}

// Called from init_stuff, so on every level build (from scratch, from coarse, and regrid) and
// before any radiation model sees the grids, which makes it the one place every model rejects
// a level 0 split in z.
//
// A fine level that fails the per-box test takes coarse radiation. That is intended for a
// partial-height patch, but a level whose boxes together reach both the ground and the top --
// full-height boxes chopped in z by max_grid_size, or full-column boxes beside partial ones --
// could have been swept, so say so rather than let it take coarse radiation unnoticed. Warned
// once per level each time it starts to be interpolated, so a regrid that turns another
// layout into one is reported too.
void
ERF::check_rad_level_grids (int lev, const BoxArray& ba)
{
    if (solverChoice.rad_type == RadiationType::None) { return; }

    const Box& dom = geom[lev].Domain();
    const bool spans = rad_boxes_span_column(ba, dom);

    if (lev == 0) {
        if (!spans) {
            amrex::Abort("Radiation cannot run on a level 0 whose grids are decomposed in z: "
                         "a box there holds only part of a column, and level 0 has no parent "
                         "to interpolate from. Set amr.max_grid_size_z to at least the number "
                         "of cells in z, or leave amr.no_box_split_dir at its default of 2 so "
                         "grids are never split in z.");
        }
        return;
    }

    if (lev >= static_cast<int>(m_rad_cut_in_z_warned.size())) {
        m_rad_cut_in_z_warned.resize(lev + 1, 0);
    }
    const Box bbox = ba.minimalBox();
    const bool cut_in_z = !spans && bbox.smallEnd(2) == dom.smallEnd(2)
                                 && bbox.bigEnd(2)   == dom.bigEnd(2);
    if (cut_in_z) {
        if (!m_rad_cut_in_z_warned[lev]) {
            Print() << "WARNING: level " << lev << " has grids reaching both the bottom and the "
                       "top of the domain, but not every box spans the column (grids split in z, "
                       "e.g. by amr.max_grid_size, or full-column boxes beside partial-height "
                       "ones). Radiation cannot sweep it, so its radiation is interpolated from "
                       "level " << lev - 1 << ". To compute it on this level, set "
                       "amr.max_grid_size_z there to at least its number of cells in z, or "
                       "leave amr.no_box_split_dir at its default of 2.\n";
            m_rad_cut_in_z_warned[lev] = 1;
        }
    } else {
        m_rad_cut_in_z_warned[lev] = 0;
    }
}

// Two-way coupling of the two-stream surface energy balance with the zlo surface layer
// (erf.radiation.seb_surface_layer_uses_skin): the surface layer takes its land surface
// temperature from the balance's skin temperature, so the heat flux it applies -- and the
// balance removes -- responds to the skin. Called before every update_fluxes on the zlo
// face, and it sets the pointer every time, since RemakeLevel reallocates the skin field.
//
// A level whose balance does not run (a nest aloft, or one with buildings or a land-surface
// model; see seb_balance_runs) evolves no skin of its own, so its surface layer keeps its own
// temperature there. A nest on the ground runs its balance and couples like any other level.
// The uncoupled case is warned once per level each time a level stops coupling, so a regrid
// that turns another level into such a nest is reported too.
void
ERF::set_surface_layer_skin (int lev, Real dt_step)
{
    SurfaceLayer* surface_layer = m_SurfaceLayer[Orientation::zlo()].get();
    if (!surface_layer) { return; }
    if (!solverChoice.radChoice.seb_radiation_selected() ||
        !solverChoice.radChoice.seb_surface_layer_uses_skin) {
        surface_layer->set_skin_temperature(lev, nullptr);
        surface_layer->set_skin_moisture(lev, nullptr);
        return;
    }
    // The initial update_fluxes runs inside InitData_post, before InitData's own call.
    if (!m_seb_surface_layer_checked) { check_seb_surface_layer(); }
    if (lev >= static_cast<int>(m_skin_uncoupled_warned.size())) {
        m_skin_uncoupled_warned.resize(lev + 1, 0);
    }
    if (!seb_balance_runs(lev)) {
        // A land-surface or surface model is not listed here: check_seb_surface_layer
        // aborts when one is combined with seb_surface_layer_uses_skin.
        if (!m_skin_uncoupled_warned[lev]) {
            Print() << "WARNING: erf.radiation.seb_surface_layer_uses_skin: level " << lev
                    << " takes its radiation from its parent and runs no ground balance (a "
                       "box that does not start on the ground, or "
                       "erf.ibseb.two_stream_buildings), so it evolves no skin temperature "
                       "and its surface layer keeps its own surface temperature.\n";
            m_skin_uncoupled_warned[lev] = 1;
        }
        surface_layer->set_skin_temperature(lev, nullptr);
        surface_layer->set_skin_moisture(lev, nullptr);
        return;
    }
    m_skin_uncoupled_warned[lev] = 0;
    surface_layer->set_skin_temperature(lev, force_restore_land.seb_t_sfc(lev));
    // With erf.radiation.seb_surface_layer_uses_moisture, also what the surface's mixing
    // ratio is formed from: the balance's current soil water and, with a soil type, the
    // soil's resistance (and with a vegetation type the canopy's too); nullptr when off.
    // With erf.radiation.seb_soil_type_from_file and seb_vegetation_type_from_file the
    // parameters of the soil and the canopy are those of each column's category.
    const RadChoice& rc = solverChoice.radChoice;
    // With erf.radiation.seb_moisture_c1_from_soil or seb_soil_under_canopy, the surface
    // layer also hands back the
    // soil's share of its flux, which C1 takes and the 2D output shows.
    // With erf.radiation.seb_canopy_interception: the columns the canopy water step treats
    // as without leaves (the footprints and the land mask ForceRestoreLand::step is
    // handed) and the step over which the leaves can give their water.
    // With erf.radiation.seb_snow_direct_sublimation: the same for the snow step, which
    // holds no snow in those columns, and the step over which the snow can sublimate.
    SEBLeafColumns leaf_columns;
    if (rc.seb_canopy_interception || rc.seb_snow_direct_sublimation) {
        leaf_columns.footprint = (solverChoice.rad_type == RadiationType::TwoStream)
                               ? two_stream_rad.building_footprint(lev) : nullptr;
        leaf_columns.land_mask = (lev < static_cast<int>(lmask_lev.size()) && !lmask_lev[lev].empty())
                               ? lmask_lev[lev][0].get() : nullptr;
        leaf_columns.dt = dt_step;
    }
    surface_layer->set_skin_moisture(lev, force_restore_land.seb_surface_moisture(lev, seb_type_maps(lev), leaf_columns),
                                     rc.seb_soil_type != 0,
                                     force_restore_land.seb_ground_evaporation_share(lev),
                                     force_restore_land.seb_ball_berry_resistance(lev),
                                     // With erf.radiation.seb_canopy_interception: the wet
                                     // leaves' share of the flux, which turns them on.
                                     force_restore_land.seb_canopy_water_share(lev),
                                     // With erf.radiation.seb_snow_direct_sublimation: the
                                     // snow's share of the flux, which turns its own flux on.
                                     force_restore_land.seb_snow_share(lev));
}

// Start-up checks of the two-stream balance's coupling with the zlo surface layer, run
// once: from InitData, from scratch and on restart alike (which is what catches a two-way
// run with no zlo surface layer, where set_surface_layer_skin is never called), or from
// the first set_surface_layer_skin, since the initial update_fluxes runs inside
// InitData_post. RadChoice::init_params has already checked the radiation inputs.
void
ERF::check_seb_surface_layer ()
{
    m_seb_surface_layer_checked = true;
    const RadChoice& rc = solverChoice.radChoice;
    // The balance reads its file inputs only with the two-stream model: with another model
    // (RRTMGP included, which drives the balance otherwise) a deck that sets one would run
    // with it unread.
    if (solverChoice.rad_type != RadiationType::TwoStream) {
        ParmParse pp(pp_prefix);
        bool skin_from_file = false;
        pp.query("radiation.seb_init_skin_from_file", skin_from_file);
        if (skin_from_file) {
            Abort("erf.radiation.seb_init_skin_from_file = true needs erf.radiation_model = "
                  "TwoStream: the balance reads the file only with the two-stream model");
        }
        bool t_deep_from_file = false;
        pp.query("radiation.seb_init_t_deep_from_file", t_deep_from_file);
        if (t_deep_from_file) {
            Abort("erf.radiation.seb_init_t_deep_from_file = true needs erf.radiation_model = "
                  "TwoStream: the balance reads the file only with the two-stream model");
        }
        bool soil_moisture_from_file = false;
        pp.query("radiation.seb_init_soil_moisture_from_file", soil_moisture_from_file);
        if (soil_moisture_from_file) {
            Abort("erf.radiation.seb_init_soil_moisture_from_file = true needs "
                  "erf.radiation_model = TwoStream: the balance reads the file only with the "
                  "two-stream model");
        }
        bool albedo_from_file = false;
        pp.query("radiation.seb_albedo_from_file", albedo_from_file);
        if (albedo_from_file) {
            Abort("erf.radiation.seb_albedo_from_file = true needs erf.radiation_model = "
                  "TwoStream: the balance reads the file only with the two-stream model");
        }
        bool emissivity_from_file = false;
        pp.query("radiation.seb_emissivity_from_file", emissivity_from_file);
        if (emissivity_from_file) {
            Abort("erf.radiation.seb_emissivity_from_file = true needs erf.radiation_model = "
                  "TwoStream: the balance reads the file only with the two-stream model");
        }
        for (const char* kind : {"soil", "vegetation"}) {
            bool type_from_file = false;
            pp.query((std::string("radiation.seb_") + kind + "_type_from_file").c_str(),
                     type_from_file);
            if (type_from_file) {
                Abort(std::string("erf.radiation.seb_") + kind + "_type_from_file = true needs "
                      "erf.radiation_model = TwoStream: the balance reads the file only with "
                      "the two-stream model");
            }
        }
        // The balance's own inputs are checked in RadChoice only where it is selected.
        if (!rc.seb_radiation_selected()) {
            bool albedo_sun_angle = false;
            pp.query("radiation.seb_albedo_sun_angle", albedo_sun_angle);
            if (albedo_sun_angle || pp.contains("radiation.seb_albedo_saturated")) {
                Abort(std::string("erf.radiation.") +
                      (albedo_sun_angle ? "seb_albedo_sun_angle = true" : "seb_albedo_saturated") +
                      " needs the force-restore ground (erf.radiation.seb_prognostic_enable = "
                      "true with a radiation model that drives it)");
            }
        }
    }
    if (!force_restore_land.active()) { return; }
    // RRTMGP drives the balance only on its own: a land-surface, urban or surface model would
    // own the surface.
    if (solverChoice.rad_type == RadiationType::RRTMGP) {
        if (solverChoice.lsm_type != LandSurfaceType::None ||
            solverChoice.urban_type != UrbanType::None || m_SurfaceModel) {
            Abort("The force-restore ground (erf.radiation.seb_*) with erf.radiation_model = RRTMGP cannot be used with "
                  "a land-surface, urban or surface model: it owns the surface");
        }
    }
    // The topographic correction on the ground (topo_shades_seb_ground()): the terrain's shadow
    // and the slope take the ground's direct beam (TopographicShading's direct factor). The
    // beam is the radiation model's: a ground on the scalar defaults has none to correct.
    // (erf.if_building_shading is refused with this ground in SolverChoice::init_params.)
    if (solverChoice.topo_shades_seb_ground()) {
        if (solverChoice.rad_type == RadiationType::TwoStream && !rc.sw_enabled) {
            Abort("erf.topo_shading or erf.slope_rad with the force-restore ground "
                  "(erf.radiation.seb_*) needs erf.radiation.sw_enabled = true: with the "
                  "shortwave off there is no direct beam to correct");
        }
        if (!rc.seb_use_radiation_fluxes) {
            Abort("erf.topo_shading or erf.slope_rad with the force-restore ground "
                  "(erf.radiation.seb_*) needs erf.radiation.seb_use_radiation_fluxes = true: "
                  "they correct the direct beam of the radiation model, and the ground takes "
                  "the scalar defaults otherwise");
        }
        // The direct albedo is formed with the sun's height over level ground. The terrain's
        // shadow alone leaves the beam or removes it, so that sun is the right one; on a slope
        // the beam meets the ground at another angle.
        if (rc.seb_albedo_sun_angle && solverChoice.topographicChoice.slope_rad) {
            Abort("erf.radiation.seb_albedo_sun_angle = true cannot be used with erf.slope_rad = "
                  "true: the direct albedo is formed with the sun's height over level ground, not "
                  "with the angle at which the beam meets the slope. erf.topo_shading can be used");
        }
    }
    // With a land-surface model the correction goes to its forcing (rad_feeds_lsm()); a
    // force-restore ground beside it on the two-stream sweep's shortwave is not corrected.
    if ((solverChoice.topographicChoice.topo_shading ||
         solverChoice.topographicChoice.slope_rad) &&
        solverChoice.lsm_type != LandSurfaceType::None &&
        solverChoice.rad_type == RadiationType::TwoStream && rc.seb_use_radiation_fluxes) {
        Print() << "NOTE: erf.topo_shading / erf.slope_rad with a land-surface model: the land "
                   "model's forcing takes the terrain's shadow and the slope; the force-restore "
                   "ground (erf.radiation.seb_*) takes the two-stream sweep's shortwave without "
                   "them.\n";
    }
    // Checked here and not in init_seb_skin_from_file, so that a restart is checked too, and
    // because the surface model does not exist yet when the level is made. At a fresh start
    // InitData calls this after MakeNewLevelFromScratch, so the skin has been written by
    // then; the run stops here before the first step.
    if (rc.seb_init_skin_from_file &&
        (solverChoice.lsm_type != LandSurfaceType::None ||
         solverChoice.urban_type != UrbanType::None || m_SurfaceModel)) {
        Abort("erf.radiation.seb_init_skin_from_file = true cannot be used with a land-surface, "
              "urban or surface model: it owns the surface temperature, and the two-stream "
              "balance does not advance its skin then");
    }
    // The same combinations: the balance does not restore its skin toward the deep
    // temperature then, and the initial file's soil fields go to the land model.
    if (rc.seb_init_t_deep_from_file &&
        (solverChoice.lsm_type != LandSurfaceType::None ||
         solverChoice.urban_type != UrbanType::None || m_SurfaceModel)) {
        Abort("erf.radiation.seb_init_t_deep_from_file = true cannot be used with a "
              "land-surface, urban or surface model: it owns the surface temperature, and the "
              "two-stream balance does not restore its skin toward the deep temperature then");
    }
    // The same combinations: the balance does not advance its soil water then.
    if (rc.seb_init_soil_moisture_from_file &&
        (solverChoice.lsm_type != LandSurfaceType::None ||
         solverChoice.urban_type != UrbanType::None || m_SurfaceModel)) {
        Abort("erf.radiation.seb_init_soil_moisture_from_file = true cannot be used with a "
              "land-surface, urban or surface model: it owns the surface, and the two-stream "
              "balance does not advance its soil water then");
    }
    // erf.radiation.seb_albedo_from_file and seb_emissivity_from_file with a land-surface
    // or urban model are refused in init_seb_surface_maps, which runs before this check.
    // The surface model exists only with one of those two, so there is no stop here.
    SurfaceLayer* surface_layer = m_SurfaceLayer[Orientation::zlo()].get();

    // The balance takes H and LE from the surface layer wherever it has a flux field,
    // which it has with any diffusion or closure -- an adiabatic surface layer included,
    // whose flux is zero. A nonzero scalar default is then not used; say so, since the
    // deck setting it most likely relied on it.
    if (rc.seb_turbulent_flux_source == SEBTurbulentFluxSource::SurfaceLayer) {
        const MultiFab* sens = nullptr;
        const MultiFab* laten = nullptr;
        seb_surface_layer_fluxes(0, sens, laten);
        if (sens && rc.seb_hfx_default != 0.0) {
            Print() << "WARNING: erf.radiation.seb_hfx_default = " << rc.seb_hfx_default
                    << " is not used: the surface energy balance takes H from the zlo surface "
                       "layer's applied flux (erf.radiation.seb_turbulent_flux_source = "
                       "surface_layer). Set seb_turbulent_flux_source = defaults to use it.\n";
        }
        if (laten && rc.seb_lh_default != 0.0) {
            Print() << "WARNING: erf.radiation.seb_lh_default = " << rc.seb_lh_default
                    << " is not used: the surface energy balance takes LE from the zlo surface "
                       "layer's applied flux (erf.radiation.seb_turbulent_flux_source = "
                       "surface_layer). Set seb_turbulent_flux_source = defaults to use it.\n";
        }
        // Rotated with the terrain slope, the surface flux is split over hfx1/hfx2/hfx3;
        // the balance (like sensible_heat_flux) reads the vertical face only.
        if (sens && surface_layer->rotates_surface_fluxes()) {
            Print() << "WARNING: erf.use_rotate_surface_flux: the surface energy balance removes "
                       "only the vertical-face part of the surface layer's flux, cos(slope) of "
                       "H and LE, as the sensible_heat_flux and latent_heat_flux outputs report.\n";
        }
    }

    // On a restart the initial file's value is not read again: the skin temperature of
    // every level comes from the checkpoint, or is erf.rad_t_sfc when the checkpoint was
    // written without the balance. Said once, since the input is still in the deck.
    if (rc.seb_init_skin_from_file && !restart_chkfile.empty()) {
        Print() << "NOTE: erf.radiation.seb_init_skin_from_file is not used on a restart: the "
                   "skin temperature comes from the checkpoint, or is erf.rad_t_sfc where "
                   "the checkpoint holds none.\n";
    }
    // The same for the deep temperature. read_checkpoint says what a checkpoint without
    // TwoStream_TDeep starts it from.
    if (rc.seb_init_t_deep_from_file && !restart_chkfile.empty()) {
        Print() << "NOTE: erf.radiation.seb_init_t_deep_from_file is not used on a restart: "
                   "the deep temperature comes from the checkpoint, or is "
                   "erf.radiation.seb_t_deep_default where the checkpoint holds none.\n";
    }
    if (rc.seb_init_soil_moisture_from_file && !restart_chkfile.empty()) {
        Print() << "NOTE: erf.radiation.seb_init_soil_moisture_from_file is not used on a "
                   "restart: the soil water comes from the checkpoint, or is "
                   "erf.radiation.seb_q_sfc_default and seb_q_deep_default where the "
                   "checkpoint holds none.\n";
    }

    // The snow roughness acts on the zlo surface layer's roughness length; without that
    // layer set_surface_layer_snow_roughness is never called and the input would go unread.
    if (rc.seb_snow_roughness) {
        if (!surface_layer) {
            Abort("erf.radiation.seb_snow_roughness = true needs zlo.type = surface_layer: the "
                  "snow changes that layer's roughness length");
        }
        const std::string snow_conflict = surface_layer->snow_roughness_conflict();
        if (!snow_conflict.empty()) {
            Abort("erf.radiation.seb_snow_roughness = true cannot be used: " + snow_conflict);
        }
    }

    if (!rc.seb_surface_layer_uses_skin) { return; }
    if (!surface_layer) {
        Abort("erf.radiation.seb_surface_layer_uses_skin = true needs zlo.type = surface_layer");
    }
    const std::string conflict = surface_layer->skin_temperature_conflict();
    if (!conflict.empty()) {
        Abort("erf.radiation.seb_surface_layer_uses_skin = true cannot be used: " + conflict);
    }
    if (rc.seb_surface_layer_uses_moisture) {
        const std::string moisture_conflict = surface_layer->skin_moisture_conflict();
        if (!moisture_conflict.empty()) {
            Abort("erf.radiation.seb_surface_layer_uses_moisture = true cannot be used: " +
                  moisture_conflict);
        }
    }
    if (solverChoice.lsm_type != LandSurfaceType::None || m_SurfaceModel) {
        Abort("erf.radiation.seb_surface_layer_uses_skin = true cannot be used with a land-surface "
              "or surface model: it owns the surface temperature, and the two-stream balance "
              "does not advance its skin then");
    }
}

// The fluxes the zlo surface layer applies to the air of level lev, for the two-stream
// surface energy balance's H and LE where no land-surface model supplies them (see
// ERF_SEBTurbulentFlux.H): the same fields the sensible_heat_flux and latent_heat_flux 2D
// outputs report. nullptr, and so the scalar defaults, without a zlo surface layer, and on
// EB terrain, where the surface layer writes its heat flux to hfx3_EB instead and the
// SFS field would read as a zero flux.
void
ERF::seb_surface_layer_fluxes (int lev,
                               const MultiFab*& sens_flux,
                               const MultiFab*& laten_flux) const
{
    sens_flux = nullptr;
    laten_flux = nullptr;
    if (!m_SurfaceLayer[Orientation::zlo()] ||
        solverChoice.terrain_type == TerrainType::EB) {
        return;
    }
    surface_flux_sources(lev, sens_flux, laten_flux);
}

// Give a newly built level its surface-energy-balance state.
//
// define_level allocates t_sfc and q_sfc filled with the erf.radiation.seb_* scalar
// defaults. For a level that is about to evolve them, that is wrong twice over: the
// defaults are not this column's surface, and the level would radiate at them for its
// first step. Interpolate from the parent instead, as the radiation heating rates are.
//
// The parent's covered values are the average of this level's own from the previous
// step (post_timestep averages them down), so on a regrid this recovers the fine field's
// cell means and loses only the sub-coarse-cell variation. On a level that never
// existed before there is nothing finer to lose.
void
ERF::fill_seb_from_coarse (int lev)
{
    if (lev == 0) { return; }
    if (!force_restore_land.seb_prognostic_active()) { return; }

    const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);
    // The coarse land mask is read here, each time a level is built or regridded: one
    // reduction and one collective. With no water column on the parent every fine column
    // is interpolated with slopes, as before the mask. With water, the slopes are dropped
    // only where the stencil touches a water column, and a fine land column over coarse
    // water takes its value from coarse land columns (ERF_SEBLandFill.H). The fine mask
    // does not choose the path: a fine water column holds its value in any case.
    iMultiFab* crse_lmask = lmask_lev[lev-1].empty() ? nullptr : lmask_lev[lev-1][0].get();
    const iMultiFab* fine_lmask = lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get();
    const bool crse_has_water = seb_land_mask_has_water(crse_lmask);
    // The 3 x 3 test reads the mask's ghost columns
    if (crse_has_water) { crse_lmask->FillBoundary(geom[lev-1].periodicity()); }
    Long n_no_land_source = 0;
    bool counted = false;
    auto fill_one = [&] (MultiFab* fine, MultiFab* crse)
    {
        if (!fine || !crse) { return; }
        // The coarse halo feeds the interpolation stencil (seb_extend_halo): interior and
        // periodic ghost columns from FillBoundary, the nearest column inside the domain
        // across a non-periodic face.
        seb_extend_halo(*crse, geom[lev-1]);
        // Every component takes the boundary conditions of the first cons component, as the
        // one-component fields always did: the running totals have none of their own.
        const Vector<BCRec> bcs(fine->nComp(), domain_bcs_type[BCVars::cons_bc]);
        if (!crse_has_water) {
            InterpFromCoarseLevel(*fine, fine->nGrowVect(),
                                  IntVect(0,0,0),          // no ghosts outside the domain
                                  *crse, 0, 0, fine->nComp(),
                                  geom[lev-1], geom[lev],
                                  rr2d, &cell_cons_interp,
                                  bcs, 0);
        } else {
            const Long n = seb_fill_from_coarse_over_land(*fine, *crse, *crse_lmask, fine_lmask,
                                                          geom[lev-1], geom[lev], rr2d, bcs);
            // The same columns for every field: counted once.
            if (!counted) { n_no_land_source = n; counted = true; }
        }
    };
    // t_sfc, q_sfc and, with the force-restore hydrology, its deep state and running totals.
    const Vector<MultiFab*> fine_fields = force_restore_land.seb_prognostic_fields(lev);
    const Vector<MultiFab*> crse_fields = force_restore_land.seb_prognostic_fields(lev-1);
    AMREX_ALWAYS_ASSERT(fine_fields.size() == crse_fields.size());
    for (int n = 0; n < fine_fields.size(); ++n) { fill_one(fine_fields[n], crse_fields[n]); }
    if (crse_has_water) {
        // One more collective, only with water on the parent.
        ParallelDescriptor::ReduceLongSum(n_no_land_source);
        if (n_no_land_source > 0) {
            amrex::Print() << "ERF::fill_seb_from_coarse: level " << lev << ": " << n_no_land_source
                           << " land column(s) lie over a coarse water column with no land column"
                           << " next to it. They take the coarse water column's held values"
                           << " (RemakeLevel then puts back the old values of the columns the"
                           << " level already had).\n";
        }
    }
}

// With erf.radiation.seb_init_skin_from_file, start the two-stream balance's skin
// temperature of level lev from the skin temperature of the level's initial file: TSK of a
// wrfinput file, SKINTEMP of a metgrid file, both held in tsk_lev as an absolute
// temperature [K].
//
// Called once per level at a fresh start, after init_only read the file and the land mask
// and after fill_seb_from_coarse. Level 0 and a finer level with a file of its own take
// the file's value on land. A finer level with no file keeps what fill_seb_from_coarse
// gave it from its parent, whose skin was set here before. A water column is not written:
// the balance does not run there (ERF_SEBLandMask.H). At level 0 it keeps erf.rad_t_sfc and
// at a finer level what fill_seb_from_coarse gave it.
//
// Not called for a level made later in the run (MakeNewLevelFromCoarse, RemakeLevel): by
// then the parent's skin has evolved and is the newer value. Not called on a restart.
//
// Nothing runs when the input is false.
void
ERF::init_seb_skin_from_file (int lev)
{
    const RadChoice& rc = solverChoice.radChoice;
    if (!rc.seb_init_skin_from_file) { return; }
    // The combinations the input cannot be used in are refused in check_seb_surface_layer.
    if (lev > 0) {
        if (!has_own_init_file(lev)) { return; }
        // A level whose balance does not run does not advance a skin.
        if (!seb_balance_runs(lev)) { return; }
        // With erf.nc_low_file and no erf.nc_low_file_<lev>, init_fine_low_slices replaced the
        // skin temperature the level read from its file by the parent's, interpolated, which
        // holds the sea surface temperature in the parent's water columns. That is not the
        // file's field, so the level keeps what fill_seb_from_coarse gave it.
        if (!nc_low_file.empty() && !has_own_low_file(lev)) {
            Print() << "ERF::init_seb_skin_from_file: level " << lev << ": the skin temperature "
                       "is that of level " << lev-1 << ", interpolated: with erf.nc_low_file and "
                       "no erf.nc_low_file_" << lev << " the level's surface temperature "
                       "follows its parent's.\n";
            return;
        }
    }

    const MultiFab* file_skin = tsk_lev[lev].empty() ? nullptr : tsk_lev[lev][0].get();
    if (!file_skin) {
        Abort("erf.radiation.seb_init_skin_from_file = true: the initial file of level " +
              std::to_string(lev) + " gave no skin temperature. It needs erf.init_type = "
              "WRFInput with TSK in the file, or erf.init_type = Metgrid with SKINTEMP");
    }
    MultiFab* t_sfc = force_restore_land.seb_t_sfc(lev);
    if (!t_sfc) {
        Abort("erf.radiation.seb_init_skin_from_file = true: the two-stream balance has no "
              "skin temperature at level " + std::to_string(lev));
    }
    const iMultiFab* lmask = lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get();

    SEBSkinInitReport report = seb_init_skin_from_file(*t_sfc, *file_skin, lmask,
                                                       rc.seb_prognostic_t_min_k,
                                                       rc.seb_prognostic_t_max_k);
    // Three collectives, only with the input and once per level at the start.
    ParallelDescriptor::ReduceLongSum({report.n_set, report.n_refused});
    ParallelDescriptor::ReduceRealMin(report.t_min);
    ParallelDescriptor::ReduceRealMax(report.t_max);
    if (report.n_refused > 0) {
        Abort("erf.radiation.seb_init_skin_from_file = true: at level " + std::to_string(lev) +
              " the skin temperature of the initial file is not finite or lies outside "
              "[erf.radiation.seb_prognostic_t_min_k, erf.radiation.seb_prognostic_t_max_k] = [" +
              std::to_string(rc.seb_prognostic_t_min_k) + ", " +
              std::to_string(rc.seb_prognostic_t_max_k) + "] K on " +
              std::to_string(report.n_refused) + " land column(s)");
    }
    t_sfc->FillBoundary(geom[lev].periodicity());

    Print() << "ERF::init_seb_skin_from_file: level " << lev << ": the skin temperature of "
            << report.n_set << " land column(s) starts from the initial file";
    if (report.n_set > 0) {
        Print() << " (" << report.t_min << " K to " << report.t_max << " K)";
    }
    if (lev == 0) {
        Print() << "; water columns keep erf.rad_t_sfc = " << rc.rad_t_sfc << " K.";
    } else {
        Print() << "; water columns keep what level " << lev-1 << " gave them.";
    }
    // With erf.radiation.seb_init_t_deep_from_file the restoring temperature of the land
    // columns is the file's too, and init_seb_t_deep_from_file reports it.
    if (rc.seb_init_t_deep_from_file) {
        Print() << "\n";
        return;
    }
    // The restoring temperature is still one value: say how far the start lies from it.
    Print() << " The restoring temperature stays erf.radiation.seb_t_deep_default = "
            << rc.seb_t_deep_default << " K in every column";
    if (report.n_set > 0) {
        const Real far = std::max(std::abs(report.t_min - rc.seb_t_deep_default),
                                  std::abs(report.t_max - rc.seb_t_deep_default));
        Print() << ", up to " << far << " K from the values set";
    }
    Print() << "; the skin relaxes toward it.\n";
}

// The ground's albedo and emissivity of the two-stream model, column by column from the
// initial file, with erf.radiation.seb_albedo_from_file and
// erf.radiation.seb_emissivity_from_file (ERF_SEBSurfaceMaps.H).
//
// The fields are those wrf_surface_fields holds as the wrfinput file gave them
// (erf.init_type = WRFInput): ALBBCK, the background (snow-free) albedo, or ALBEDO when the
// level holds no ALBBCK, and EMISS. They are not copied into state of the balance: the
// holder carries them through a regrid (piecewise constant from the level below onto
// columns a level did not hold), gives a level without a file those of the level below, and
// writes them to the checkpoint. So this is asked for at every call of the two-stream
// model, on a fresh start and a restart alike, and returns what the holder has then.
//
// Null pointers without the inputs, and for another radiation model.
SEBSurfaceMaps
ERF::seb_surface_maps (int lev) const
{
    SEBSurfaceMaps maps;
    const RadChoice& rc = solverChoice.radChoice;
    if (solverChoice.rad_type != RadiationType::TwoStream) { return maps; }
    if (!rc.seb_albedo_from_file && !rc.seb_emissivity_from_file) { return maps; }

    // The text of a stop; built only then, since this runs at every call of the model.
    const auto stop = [&] (const std::string& input, const std::string& missing)
    {
        Abort(input + ": " + ((restart_chkfile.empty())
                  ? "the initial file gave level " + std::to_string(lev)
                  : "the checkpoint holds for level " + std::to_string(lev)) +
              " no usable " + missing + ". It needs erf.init_type = WRFInput with the field "
              "in the wrfinput file of level 0 and of every finer level that has a file of "
              "its own, on every column and inside [0, 1] (see the reader's report), and on "
              "a restart a checkpoint of a run that read it");
    };
    if (rc.seb_albedo_from_file) {
        maps.albedo = wrf_surface_fields.get(lev, WRFSurfaceFields::Field::ALBBCK);
        if (!maps.albedo) {
            // ALBEDO is the albedo of the file's time, snow included: the snow layer of
            // the balance would count the snow a second time.
            if (rc.seb_snow_enable) {
                stop("erf.radiation.seb_albedo_from_file = true with "
                     "erf.radiation.seb_snow_enable = true",
                     "ALBBCK, the snow-free albedo the snow albedo is blended onto");
            }
            // The fit is one of snow-free ground: applied to a snow albedo it would reflect
            // nearly the whole beam of a low sun.
            if (rc.seb_albedo_sun_angle) {
                stop("erf.radiation.seb_albedo_from_file = true with "
                     "erf.radiation.seb_albedo_sun_angle = true",
                     "ALBBCK, the snow-free albedo the sun's height acts on");
            }
            maps.albedo = wrf_surface_fields.get(lev, WRFSurfaceFields::Field::ALBEDO);
        }
        if (!maps.albedo) {
            stop("erf.radiation.seb_albedo_from_file = true", "ALBBCK or ALBEDO");
        }
    }
    if (rc.seb_emissivity_from_file) {
        maps.emissivity = wrf_surface_fields.get(lev, WRFSurfaceFields::Field::EMISS);
        if (!maps.emissivity) {
            stop("erf.radiation.seb_emissivity_from_file = true",
                 "EMISS (a wrfinput file written by real.exe holds none; a wrfout file does)");
        }
    }
    return maps;
}

// Give the maps of seb_surface_maps to the two-stream model outside its advance: its
// albedo and emissivity then hold them wherever define_level has just written the one
// domain value. That is at the start, before the first sweep (the output of step 0), and
// after a regrid made or moved the level (MakeNewLevelFromCoarse, RemakeLevel), before the
// surface layer and the output read the fields and before the next sweep. A level that
// takes its radiation from its parent (rad_level_needs_interpolation) never sweeps; on one
// whose balance does not run either (seb_balance_runs) this is then the only place its two
// output fields are set.
//
// Nothing runs without the inputs. A level without the field stops the run here.
void
ERF::apply_seb_surface_maps (int lev)
{
    const SEBSurfaceMaps maps = seb_surface_maps(lev);
    if (!maps.albedo && !maps.emissivity) { return; }
    force_restore_land.apply_surface_maps(lev, maps);
}

// apply_seb_surface_maps when the run starts, with a report of the range of each field.
// Called from InitData_post for every level, after the levels without a file have taken
// the fields of the level below; on a restart too, after the checkpoint's fields are read.
//
// Nothing runs without the inputs.
void
ERF::init_seb_surface_maps (int lev)
{
    const RadChoice& rc = solverChoice.radChoice;
    // With a land-surface or urban model the reader hands the file's fields to that model
    // and wrf_surface_fields holds none, so seb_surface_maps would blame the file. Checked
    // here, once at the start, and not at every call of the model. The surface model is
    // built only with one of those two, so this stop covers it.
    if (solverChoice.rad_type == RadiationType::TwoStream &&
        (rc.seb_albedo_from_file || rc.seb_emissivity_from_file) &&
        (solverChoice.lsm_type != LandSurfaceType::None ||
         solverChoice.urban_type != UrbanType::None)) {
        Abort(std::string("erf.radiation.seb_") +
              (rc.seb_albedo_from_file ? "albedo" : "emissivity") + "_from_file = true cannot "
              "be used with a land-surface, urban or surface model: it supplies the albedo and "
              "the emissivity of the surface, and the file's map would not be used");
    }
    const SEBSurfaceMaps maps = seb_surface_maps(lev);
    if (!maps.albedo && !maps.emissivity) { return; }
    apply_seb_surface_maps(lev);

    const bool own = (lev == 0) || has_own_init_file(lev);
    const auto report = [&] (const MultiFab& map, const char* input, const std::string& field,
                             const char* scalar, Real scalar_value)
    {
        SEBSurfaceMapRange r = seb_surface_map_range(map);
        // Three collectives per map, only with the input and once per level at the start.
        ParallelDescriptor::ReduceLongSum(r.n_columns);
        ParallelDescriptor::ReduceRealMin(r.v_min);
        ParallelDescriptor::ReduceRealMax(r.v_max);
        Print() << "ERF::init_seb_surface_maps: level " << lev << ": " << input
                << " = true: the ground of " << r.n_columns << " column(s), land and water, "
                << "takes the " << field << " of "
                << (!restart_chkfile.empty() ? "the checkpoint"
                    : (own ? "the initial file" : "the level below"))
                << " (" << r.v_min << " to " << r.v_max << ") in place of " << scalar << " = "
                << scalar_value << ".\n";
    };
    if (maps.albedo) {
        const bool bck = maps.albedo == wrf_surface_fields.get(lev, WRFSurfaceFields::Field::ALBBCK);
        report(*maps.albedo, "erf.radiation.seb_albedo_from_file", bck ? "ALBBCK" : "ALBEDO",
               "erf.radiation.surface_albedo_sw", rc.surface_albedo_sw);
        if (rc.seb_albedo_sun_angle) {
            const iMultiFab* mask = lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get();
            Long n_capped = seb_count_capped_columns(*maps.albedo, mask);
            ParallelDescriptor::ReduceLongSum(n_capped);
            if (n_capped > 0) {
                Print() << "WARNING: erf.radiation.seb_albedo_sun_angle = true: on level " << lev
                        << ", " << n_capped << " land column(s) of the file's albedo are above "
                        << "1/2.14 = 0.467. Their direct albedo is held at 1 at a low sun, where "
                        << "the ground then absorbs none of the beam.\n";
            }
        }
        // ALBBCK is snow-free and ALBEDO includes the snow of the file's time: say so
        // when this level and the one below hold different kinds. The level below has
        // passed seb_surface_maps, so it holds one of the two.
        if (lev > 0) {
            const bool bck_below =
                wrf_surface_fields.get(lev-1, WRFSurfaceFields::Field::ALBBCK) != nullptr;
            if (bck != bck_below) {
                Print() << "WARNING: erf.radiation.seb_albedo_from_file = true: level " << lev
                        << " takes " << (bck ? "ALBBCK" : "ALBEDO") << " and level " << lev-1
                        << " takes " << (bck_below ? "ALBBCK" : "ALBEDO") << ". ALBBCK is the "
                        << "snow-free albedo and ALBEDO includes the snow on the ground at "
                        << "the file's time, so the two levels can differ where there was "
                        << "snow.\n";
            }
        }
    }
    if (maps.emissivity) {
        report(*maps.emissivity, "erf.radiation.seb_emissivity_from_file", "EMISS",
               "erf.radiation.surface_emissivity_lw", rc.surface_emissivity_lw);
    }
    if (!seb_balance_runs(lev)) {
        Print() << "NOTE: level " << lev << " takes its radiation from level " << lev-1
                << " and runs no ground balance (a box that does not start on the ground, "
                << "erf.ibseb.two_stream_buildings, or a land-surface model): the two fields "
                << "are held for the "
                << "output of the level, and its sweep and balance are those of level "
                << lev-1 << ".\n";
    }
    if (lev == 0 && !rc.seb_use_radiation_fluxes) {
        Print() << "NOTE: erf.radiation.seb_use_radiation_fluxes = false: the balance takes "
                << "its net shortwave and longwave from erf.radiation.seb_sw_flux_default and "
                << "seb_lw_flux_default, so the fields of the file act on the sweep (the "
                << "heating rates and the upward fluxes) and not on the balance.\n";
    }
}

// The soil and land-use categories of the two-stream balance's surface moisture, column by
// column from the initial file, with erf.radiation.seb_soil_type_from_file and
// erf.radiation.seb_vegetation_type_from_file (ERF_SEBTypeMaps.H).
//
// The fields are ERF's soil_type_lev and land_type_lev, which the wrfinput reader fills
// from ISLTYP and IVGTYP (erf.init_type = WRFInput). They are not copied into the balance:
// ERF carries them through a regrid (injection from the level below, which also gives them
// to a level without a file of its own) and writes them to the checkpoint. So they are
// asked for at every call of the moisture, on a fresh start and a restart alike.
//
// Null pointers without the inputs, and for another radiation model.
SEBTypeMaps
ERF::seb_type_maps (int lev) const
{
    SEBTypeMaps maps;
    const RadChoice& rc = solverChoice.radChoice;
    if (solverChoice.rad_type != RadiationType::TwoStream) { return maps; }
    const auto entry = [lev] (const Vector<Vector<std::unique_ptr<iMultiFab>>>& v) -> const iMultiFab*
    {
        return (lev < static_cast<int>(v.size()) && !v[lev].empty()) ? v[lev][0].get() : nullptr;
    };
    if (rc.seb_soil_type_from_file) { maps.soil = entry(soil_type_lev); }
    if (rc.seb_vegetation_type_from_file) { maps.vegetation = entry(land_type_lev); }
    if (maps.soil || maps.vegetation) { maps.land_mask = entry(lmask_lev); }
    return maps;
}

// The start-up checks of seb_type_maps, with a report of how many land columns hold each
// category. Called from InitData_post for every level, after the levels without a file have
// taken the categories of the level below; on a restart too, after the checkpoint's are read.
//
// Nothing runs without the inputs.
void
ERF::init_seb_type_maps (int lev)
{
    const RadChoice& rc = solverChoice.radChoice;
    if (solverChoice.rad_type != RadiationType::TwoStream ||
        (!rc.seb_soil_type_from_file && !rc.seb_vegetation_type_from_file)) {
        return;
    }
    const std::string input = std::string("erf.radiation.seb_") +
                              (rc.seb_soil_type_from_file ? "soil" : "vegetation") +
                              "_type_from_file = true";
    // Only the wrfinput reader fills the categories; with another init_type they are 0.
    if (solverChoice.init_type != InitType::WRFInput) {
        Abort(input + " needs erf.init_type = WRFInput: the categories are the ISLTYP and "
              "IVGTYP of the wrfinput file");
    }
    // Defensive guard: SolverChoice::init_params already refuses a land-surface or urban
    // model with these inputs, before any level is made.
    if (solverChoice.lsm_type != LandSurfaceType::None ||
        solverChoice.urban_type != UrbanType::None) {
        Abort(input + " cannot be used with a land-surface, urban or surface model: it owns "
              "the surface, and the two-stream balance does not supply the surface's moisture");
    }
    const SEBTypeMaps maps = seb_type_maps(lev);
    if ((rc.seb_soil_type_from_file && !maps.soil) ||
        (rc.seb_vegetation_type_from_file && !maps.vegetation) ||
        lev >= static_cast<int>(lmask_lev.size()) || lmask_lev[lev].empty()) {
        Abort(input + ": level " + std::to_string(lev) + " holds no categories or land mask");
    }

    const bool own = (lev == 0) || has_own_init_file(lev);
    const std::string from = !restart_chkfile.empty() ? "the checkpoint"
                           : (own ? "the initial file" : "the level below");

#ifdef ERF_USE_NETCDF
    // IVGTYP numbers the land-use categories of the file's table (MMINLU). The table of
    // the balance is MODIS's; the 24 USGS categories would be read as other land uses.
    if (rc.seb_vegetation_type_from_file && restart_chkfile.empty() && own) {
        std::string mminlu;
        if (ParallelDescriptor::IOProcessor()) {
            auto ncf = ncutils::NCFile::open(nc_init_file[lev][0], NC_NOWRITE);
            if (ncf.has_attr("MMINLU")) { mminlu = ncf.get_attr("MMINLU"); }
            ncf.close();
        }
        // Every rank holds the name, so that each aborts with the same message.
        int length = static_cast<int>(mminlu.size());
        ParallelDescriptor::Bcast(&length, 1, ParallelDescriptor::IOProcessorNumber());
        mminlu.resize(length);
        if (length > 0) {
            ParallelDescriptor::Bcast(mminlu.data(), length, ParallelDescriptor::IOProcessorNumber());
        }
        if (!mminlu.empty() && mminlu.find("MODIS") == std::string::npos) {
            Abort("erf.radiation.seb_vegetation_type_from_file = true: the initial file of "
                  "level " + std::to_string(lev) + " numbers its land uses in the categories "
                  "of MMINLU = \"" + mminlu + "\"; the vegetation table of the balance is "
                  "the modified IGBP MODIS one (ERF_NoahMPVegetationTable.H)");
        }
    }
#endif

    SEBTypeCounts counts = seb_type_counts(maps.soil, maps.vegetation, *lmask_lev[lev][0]);
    // Two collectives, only with the inputs and once per level at the start.
    ParallelDescriptor::ReduceLongSum(counts.soil.data(), static_cast<int>(counts.soil.size()));
    ParallelDescriptor::ReduceLongSum(counts.veg.data(), static_cast<int>(counts.veg.size()));

    const SEBTypeTables tables = make_seb_type_tables();
    const auto list = [] (const auto& n, const auto& keep) -> std::string
    {
        std::string out;
        for (int c = 1; c < static_cast<int>(n.size()); ++c) {
            if (n[c] > 0 && keep(c)) {
                out += (out.empty() ? "" : ", ") + std::to_string(c) + ": " + std::to_string(n[c]);
            }
        }
        return out;
    };
    if (maps.soil) {
        // A land column without a usable category would take the soil of seb_soil_type
        // without a word: stop instead.
        const std::string bad = list(counts.soil, [&] (int c) { return !tables.soil[c].usable; });
        if (counts.soil[0] > 0 || !bad.empty()) {
            Abort("erf.radiation.seb_soil_type_from_file = true: level " + std::to_string(lev) +
                  " has land columns (land mask >= 1) whose soil category from " + from +
                  " is not a Noah-MP STAS category with a field capacity above its wilting "
                  "point (1-19, not 14, water): " + std::to_string(counts.soil[0]) +
                  " column(s) outside 1-19" + (bad.empty() ? "" : "; category: columns " + bad) +
                  (!restart_chkfile.empty()
                   ? ". The checkpoint holds no category there; a checkpoint written without "
                     "SOILTYPE_0 holds none"
                   : ". The land mask and ISLTYP of the file disagree there"));
        }
        // With C1 from the soil, the surface layer of a column holds up to the porosity of
        // its own category (SEBMoistureC1::w_sat). The balance clamps q_s to
        // seb_prognostic_q_max after its update, so a cap below the porosity of a category
        // with C1 that holds land columns would remove rain the runoff never records.
        if (rc.seb_moisture_c1_from_soil &&
            rc.seb_precipitation_source == SEBPrecipitationSource::Microphysics) {
            Real w_sat_max = 0.0;
            int cat_max = 0;
            for (int c = 1; c < static_cast<int>(counts.soil.size()); ++c) {
                if (counts.soil[c] > 0 && tables.soil[c].usable && tables.soil[c].c1_sat > 0.0 &&
                    tables.soil[c].smc_max > w_sat_max) {
                    w_sat_max = tables.soil[c].smc_max;
                    cat_max = c;
                }
            }
            if (rc.seb_prognostic_q_max < w_sat_max) {
                Abort("erf.radiation.seb_prognostic_q_max (" +
                      std::to_string(rc.seb_prognostic_q_max) + ") must be at or above " +
                      std::to_string(w_sat_max) + ", the porosity of soil category " +
                      std::to_string(cat_max) + ", which holds land columns at level " +
                      std::to_string(lev) + ", with seb_moisture_c1_from_soil, "
                      "seb_soil_type_from_file and seb_precipitation_source = microphysics: "
                      "a lower cap would remove rain without counting it as runoff");
            }
        }
        Print() << "ERF::init_seb_type_maps: level " << lev
                << ": erf.radiation.seb_soil_type_from_file = true: the land columns take the "
                << "soil category of " << from << " (category: columns "
                << list(counts.soil, [] (int) { return true; }) << ") in place of "
                << "erf.radiation.seb_soil_type = " << rc.seb_soil_type
                << " for their surface moisture"
                << (rc.seb_heat_capacity_from_soil_water ? ", their heat capacity" : "")
                << (rc.seb_moisture_c1_from_soil ? ", their C1" : "")
                << "; the water columns, the hydrology"
                << (rc.seb_heat_capacity_from_soil_water ? "" : ", the heat capacity")
                << " and the roughness keep seb_soil_type.\n";
    }
    if (maps.vegetation) {
        if (counts.veg[0] > 0) {
            Abort("erf.radiation.seb_vegetation_type_from_file = true: level " +
                  std::to_string(lev) + " has " + std::to_string(counts.veg[0]) +
                  " land column(s) (land mask >= 1) whose land-use category from " + from +
                  " is not a Noah-MP MODIS category (1-20)");
        }
        Long bare = 0;
        for (int c = 1; c < SEBTypeTables::n_veg; ++c) {
            if (!tables.veg[c].vegetated) { bare += counts.veg[c]; }
        }
        Print() << "ERF::init_seb_type_maps: level " << lev
                << ": erf.radiation.seb_vegetation_type_from_file = true: the land columns take "
                << "the land-use category of " << from << " (category: columns "
                << list(counts.veg, [] (int) { return true; }) << ") in place of "
                << "erf.radiation.seb_vegetation_type = " << rc.seb_vegetation_type
                << " for their canopy; " << bare << " of them have no vegetation (13, 15, 16, 17, 20) and "
                << "are bare ground. erf.radiation.seb_vegetation_fraction = "
                << rc.seb_vegetation_fraction << " and seb_leaf_area_index = "
                << rc.seb_leaf_area_index
                << (rc.seb_leaf_area_index_follows_date
                    ? " (at the start date; it follows the model date)" : "")
                << (rc.seb_soil_under_canopy
                    ? " and seb_stem_area_index = " + std::to_string(rc.seb_stem_area_index) : "")
                << " stay one value for the vegetated columns; the "
                << "roughness keeps seb_vegetation_type unless erf.most.roughness_type_land = "
                << "vegetation_table.\n";
    }
    if (!seb_balance_runs(lev)) {
        Print() << "NOTE: level " << lev << " takes its radiation from level " << lev-1
                << " and runs no ground balance (a box that does not start on the ground, "
                << "erf.ibseb.two_stream_buildings, or a land-surface model): its surface "
                << "layer keeps its own "
                << "surface moisture, and the categories act on level " << lev-1 << " only.\n";
    }
}

// With erf.most.roughness_type_land = vegetation_table, the land columns of level lev take
// the roughness of their land-use category (IVGTYP, land_type_lev) from Noah-MP's table
// (seb_roughness_map); the water columns keep their sea roughness. Called where the zlo
// surface layer has just set one z0 everywhere: InitData_post (through
// init_seb_roughness_map, and again after a checkpoint's z0 is read), MakeNewLevelFromCoarse
// and RemakeLevel.
MultiFab
ERF::apply_seb_roughness_map (int lev)
{
    if (m_SurfaceLayer.empty()) { return MultiFab{}; }
    SurfaceLayer* sl = m_SurfaceLayer[Orientation::zlo()].get();
    if (!sl || !sl->land_roughness_from_map()) { return MultiFab{}; }
    const SEBTypeMaps maps = seb_type_maps(lev);
    if (!maps.vegetation || !maps.land_mask) {
        Abort(sl->pp_prefix() + ".most.roughness_type_land = vegetation_table: level " +
              std::to_string(lev) +
              " holds no land-use categories or land mask");
    }
    MultiFab z0 = seb_roughness_map(*maps.vegetation, *maps.land_mask,
                                    solverChoice.radChoice.seb_vegetation_fraction);
    sl->set_land_roughness(lev, z0);
    return z0;
}

// With erf.radiation.seb_snow_roughness, the land columns of level lev take the roughness
// length with snow (Douville et al. 1995, Eqs. 9-10; ERF_ForceRestoreSnow.H): the snow-free
// roughness of each column, blended with the snow roughness by the column's snow water
// equivalent. The snow-free roughness is formed again at each call (the map of
// seb_roughness_map with erf.most.roughness_type_land = vegetation_table, else the one land
// roughness), so the snow acts on it once however often this runs. The water columns keep
// their roughness. Called before each update of the zlo surface layer's fluxes, and with
// after_restart once the checkpoint's surface-layer fields are read.
//
// after_restart without the switch: the checkpoint's z0 may hold the blend of a run that had
// the switch on, so the land columns of a constant land roughness are set to it again (the
// map type is set again by apply_seb_roughness_map). The same values when the checkpoint's
// run had the switch off.
//
// A level that runs no ground balance (it takes its radiation from its parent) evolves no
// snow and keeps the snow-free roughness; a warning says so once. The ghost columns of a
// level at a coarse/fine boundary keep it too: set_land_roughness does not fill them. A
// building footprint holds the initial snow until the first step removes it, and its
// roughness follows that.
void
ERF::set_surface_layer_snow_roughness (int lev, bool after_restart)
{
    const RadChoice& rc = solverChoice.radChoice;
    if (!rc.seb_radiation_selected() || !rc.seb_snow_enable) { return; }
    const bool blend = rc.seb_snow_roughness;
    if (!blend && !after_restart) { return; }
    SurfaceLayer* sl = m_SurfaceLayer.empty() ? nullptr : m_SurfaceLayer[Orientation::zlo()].get();
    // check_seb_surface_layer stops a run with the switch and no zlo surface layer.
    if (!sl) { return; }
    // The initial update_fluxes runs inside InitData_post, before InitData's own call of
    // the check, which refuses the surface layers the snow roughness cannot act on.
    if (!m_seb_surface_layer_checked) { check_seb_surface_layer(); }
    // Without the switch only a surface layer the switch could have acted on is reset.
    if (!blend && (sl->land_roughness_from_map() || !sl->snow_roughness_conflict().empty())) {
        return;
    }
    const MultiFab* swe = force_restore_land.snow_swe(lev);
    if (!swe) { return; }
    if (lev >= static_cast<int>(m_snow_roughness_level_seen.size())) {
        m_snow_roughness_level_seen.resize(lev + 1, 0);
    }
    if (!seb_balance_runs(lev)) {
        if (blend && !(m_snow_roughness_level_seen[lev] & 1)) {
            Print() << "WARNING: erf.radiation.seb_snow_roughness: level " << lev
                    << " takes its radiation from its parent and runs no ground balance (a "
                       "box that does not start on the ground, or "
                       "erf.ibseb.two_stream_buildings), so it holds no snow and its surface "
                       "layer keeps the snow-free roughness.\n";
            m_snow_roughness_level_seen[lev] |= 1;
        }
        return;
    }
    // The roughness with snow lies between the snow-free one and the snow's, so the snow's
    // must be below the reference height too. Checked once per level, by name; a later
    // change of the reference height is caught by set_land_roughness's own check.
    if (blend && !(m_snow_roughness_level_seen[lev] & 2)) {
        const MultiFab* zref = sl->get_zref(lev);
        if (zref) {
            const Real zref_min = zref->min(0);
            if (!(rc.seb_snow_roughness_length_m < zref_min)) {
                Abort("erf.radiation.seb_snow_roughness_length_m (" +
                      std::to_string(rc.seb_snow_roughness_length_m) + " m) must be below " +
                      sl->pp_prefix() + ".most.zref (or the first cell center), " +
                      std::to_string(zref_min) + " m at its lowest on level " +
                      std::to_string(lev));
            }
        }
        m_snow_roughness_level_seen[lev] |= 2;
    }

    // The snow-free roughness of each land column, -1 in each water column.
    MultiFab z0(swe->boxArray(), swe->DistributionMap(), 1, 0);
    if (sl->land_roughness_from_map()) {
        const SEBTypeMaps maps = seb_type_maps(lev);
        if (!maps.vegetation || !maps.land_mask) {
            Abort("erf.radiation.seb_snow_roughness = true with " + sl->pp_prefix() +
                  ".most.roughness_type_land = "
                  "vegetation_table: level " + std::to_string(lev) +
                  " holds no land-use categories or land mask");
        }
        const MultiFab map = seb_roughness_map(*maps.vegetation, *maps.land_mask,
                                               rc.seb_vegetation_fraction);
        // The copy below is box by box: the map and the snow must share their grids.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            map.boxArray() == z0.boxArray() && map.DistributionMap() == z0.DistributionMap(),
            "ERF::set_surface_layer_snow_roughness: the land-use roughness map and the snow "
            "are on different grids");
        MultiFab::Copy(z0, map, 0, 0, 1, 0);
    } else {
        const Real z0_land = sl->roughness();
        const iMultiFab* land_mask = lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get();
        seb_assert_land_mask_layout(land_mask, z0, "ERF::set_surface_layer_snow_roughness");
        for (MFIter mfi(z0, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Array4<Real> z = z0.array(mfi);
            const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);
            ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                z(i, j, k) = mask.water(i, j) ? Real(-1.0) : z0_land;
            });
        }
    }
    if (blend) { force_restore_land.apply_snow_roughness(lev, z0, rc); }
    sl->set_land_roughness(lev, z0);
}

// The start-up checks of erf.most.roughness_type_land = vegetation_table, then
// apply_seb_roughness_map with a report of the range. Called from InitData_post for every
// level, after init_seb_type_maps has checked the categories and right after the zlo surface
// layer is made, before its first fluxes.
void
ERF::init_seb_roughness_map (int lev)
{
    if (m_SurfaceLayer.empty()) { return; }
    SurfaceLayer* sl = m_SurfaceLayer[Orientation::zlo()].get();
    if (!sl || !sl->land_roughness_from_map()) { return; }
    const std::string input = sl->pp_prefix() + ".most.roughness_type_land = vegetation_table";
    if (solverChoice.rad_type != RadiationType::TwoStream ||
        !solverChoice.radChoice.seb_vegetation_type_from_file) {
        Abort(input + " needs erf.radiation_model = TwoStream and "
              "erf.radiation.seb_vegetation_type_from_file = true: the roughness is that of "
              "each column's land-use category (IVGTYP)");
    }
    const Real f_veg = solverChoice.radChoice.seb_vegetation_fraction;
    const MultiFab z0 = apply_seb_roughness_map(lev);

    // The range over the land columns, for the report.
    Real z0_min = std::numeric_limits<Real>::max();
    Real z0_max = -std::numeric_limits<Real>::max();
    {
        ReduceOps<ReduceOpMin, ReduceOpMax> reduce_op;
        ReduceData<Real, Real> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;
        for (MFIter mfi(z0, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto a = z0.const_array(mfi);
            reduce_op.eval(mfi.tilebox(), reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
            {
                const Real v = a(i, j, k);
                return (v > Real(0.0)) ? ReduceTuple{v, v}
                                       : ReduceTuple{std::numeric_limits<Real>::max(),
                                                     -std::numeric_limits<Real>::max()};
            });
        }
        const ReduceTuple r = reduce_data.value(reduce_op);
        z0_min = amrex::get<0>(r);
        z0_max = amrex::get<1>(r);
    }
    ParallelDescriptor::ReduceRealMin(z0_min);
    ParallelDescriptor::ReduceRealMax(z0_max);
    Print() << "ERF::init_seb_roughness_map: level " << lev << ": " << input
            << ": the land columns take the roughness of their land-use category (Noah-MP "
            << "Z0MVT and Z0SOIL, seb_vegetation_fraction = " << f_veg << "): ";
    if (z0_max > Real(0.0)) {
        Print() << z0_min << " m to " << z0_max << " m";
    } else {
        Print() << "no land column";
    }
    Print() << "; the water columns keep the sea roughness.\n";
}

// The first value of the two-stream force-restore balance's deep (restoring) temperature
// from the initial file, with erf.radiation.seb_init_t_deep_from_file. Called from
// MakeNewLevelFromScratch after fill_seb_from_coarse and init_seb_skin_from_file, at a
// fresh start only.
//
// The file's field is TMN, the soil temperature at the lower boundary, which
// wrf_surface_fields holds as the wrfinput file gave it (erf.init_type = WRFInput; a
// metgrid file is not read for it). Land columns (lmask_lev >= 1) take it. Water columns
// keep what they hold: erf.radiation.seb_t_deep_default at level 0, the parent's value on a
// finer level. The balance does not run on water, so that value is not used there.
//
// A finer level takes TMN only when it read an initial file of its own. One that did not,
// or whose balance does not run (seb_balance_runs), keeps what fill_seb_from_coarse gave it:
// the parent's deep temperature, which is the parent's TMN on land. The erf.nc_low_file
// case of init_seb_skin_from_file does not apply: the level's TMN is its own file's.
//
// With the input the deep temperature is carried state of the balance
// (ForceRestoreLand::seb_t_deep_is_state): it is not reset each step, a level made later
// takes its parent's, and the checkpoint holds it. So this is not called on a restart.
//
// Nothing runs when the input is false.
void
ERF::init_seb_t_deep_from_file (int lev)
{
    const RadChoice& rc = solverChoice.radChoice;
    if (!rc.seb_init_t_deep_from_file) { return; }
    // The combinations the input cannot be used in are refused in check_seb_surface_layer.
    if (lev > 0) {
        if (!has_own_init_file(lev)) { return; }
        if (!seb_balance_runs(lev)) { return; }
    }

    // With a land-surface or urban model the reader hands the file's soil fields to that
    // model and wrf_surface_fields holds none, so the test below would blame the file. The
    // surface model does not exist yet; check_seb_surface_layer refuses it afterwards.
    if (solverChoice.lsm_type != LandSurfaceType::None ||
        solverChoice.urban_type != UrbanType::None) {
        Abort("erf.radiation.seb_init_t_deep_from_file = true cannot be used with a "
              "land-surface, urban or surface model: it owns the surface temperature, and the "
              "two-stream balance does not restore its skin toward the deep temperature then");
    }
    const MultiFab* tmn = wrf_surface_fields.get(lev, WRFSurfaceFields::Field::TMN);
    if (!tmn) {
        Abort("erf.radiation.seb_init_t_deep_from_file = true: the initial file of level " +
              std::to_string(lev) + " gave no usable TMN. It needs erf.init_type = WRFInput "
              "with TMN in the file, on every column of the level and inside the range the "
              "reader accepts (see the reader's report above)");
    }
    MultiFab* t_deep = force_restore_land.seb_t_deep_state(lev);
    if (!t_deep) {
        Abort("erf.radiation.seb_init_t_deep_from_file = true: the two-stream balance has no "
              "deep temperature at level " + std::to_string(lev));
    }
    const iMultiFab* lmask = lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get();

    // The copy, the land test and the range test are those of the skin temperature.
    SEBSkinInitReport report = seb_init_skin_from_file(*t_deep, *tmn, lmask,
                                                       rc.seb_prognostic_t_min_k,
                                                       rc.seb_prognostic_t_max_k);
    // Three collectives, only with the input and once per level at the start.
    ParallelDescriptor::ReduceLongSum({report.n_set, report.n_refused});
    ParallelDescriptor::ReduceRealMin(report.t_min);
    ParallelDescriptor::ReduceRealMax(report.t_max);
    if (report.n_refused > 0) {
        Abort("erf.radiation.seb_init_t_deep_from_file = true: at level " + std::to_string(lev) +
              " the TMN of the initial file is not finite or lies outside "
              "[erf.radiation.seb_prognostic_t_min_k, erf.radiation.seb_prognostic_t_max_k] = [" +
              std::to_string(rc.seb_prognostic_t_min_k) + ", " +
              std::to_string(rc.seb_prognostic_t_max_k) + "] K on " +
              std::to_string(report.n_refused) + " land column(s)");
    }
    t_deep->FillBoundary(geom[lev].periodicity());

    Print() << "ERF::init_seb_t_deep_from_file: level " << lev << ": the deep temperature of "
            << report.n_set << " land column(s) is the TMN of the initial file";
    if (report.n_set > 0) {
        Print() << " (" << report.t_min << " K to " << report.t_max << " K)";
    }
    if (lev == 0) {
        Print() << "; water columns keep erf.radiation.seb_t_deep_default = "
                << rc.seb_t_deep_default << " K.";
    } else {
        Print() << "; water columns keep what level " << lev-1 << " gave them.";
    }
    if (rc.seb_deep_prognostic_enable) {
        Print() << " It is the first value of the deep reservoir, which evolves.\n";
    } else {
        Print() << " The balance does not evolve it.\n";
    }
}

// The first soil water of the two-stream force-restore balance from the initial file, with
// erf.radiation.seb_init_soil_moisture_from_file. Called from MakeNewLevelFromScratch after
// fill_seb_from_coarse, at a fresh start only.
//
// The file's field is SMOIS, the volumetric water content of the soil layers, with the
// layer thicknesses DZS; wrf_surface_fields holds both as the wrfinput file gave them
// (erf.init_type = WRFInput; a metgrid file is not read for them). Land columns
// (lmask_lev >= 1) take the thickness-weighted mean over the top
// erf.radiation.seb_moisture_layer_depth_m as q_s and the mean over the top
// erf.radiation.seb_deep_layer_depth_m as q_deep (ERF_SEBSoilInit.H). Water columns keep
// what they hold: the defaults at level 0, the parent's values on a finer level. The
// balance does not run on water.
//
// A finer level takes the file's values only when it read an initial file of its own and
// runs its own balance, as in init_seb_t_deep_from_file. Otherwise it keeps what
// fill_seb_from_coarse gave it: the parent's values.
//
// With the input q_deep is carried state of the balance
// (ForceRestoreLand::seb_q_deep_is_state): it is not reset each step, a level made later
// takes its parent's, and the checkpoint holds it. So this is not called on a restart.
//
// Nothing runs when the input is false.
void
ERF::init_seb_soil_moisture_from_file (int lev)
{
    const RadChoice& rc = solverChoice.radChoice;
    if (!rc.seb_init_soil_moisture_from_file) { return; }
    const std::string input = "erf.radiation.seb_init_soil_moisture_from_file = true";
    // The combinations the input cannot be used in are refused in check_seb_surface_layer.
    if (lev > 0) {
        if (!has_own_init_file(lev)) { return; }
        if (!seb_balance_runs(lev)) { return; }
    }

    // check_seb_surface_layer also refuses a land-surface or urban model, but InitData calls
    // it after InitData_pre has made the levels, so at a fresh start this check runs first.
    // With such a model the reader hands the file's soil fields to it and
    // wrf_surface_fields holds none, so without this check the test below would blame the
    // file.
    if (solverChoice.lsm_type != LandSurfaceType::None ||
        solverChoice.urban_type != UrbanType::None) {
        Abort(input + " cannot be used with a land-surface, urban or surface model: it owns "
              "the surface, and the two-stream balance does not advance its soil water then");
    }
    const MultiFab* smois = wrf_surface_fields.get(lev, WRFSurfaceFields::Field::SMOIS);
    if (!smois) {
        Abort(input + ": the initial file of level " + std::to_string(lev) +
              " gave no usable SMOIS. It needs erf.init_type = WRFInput with SMOIS in the "
              "file, on every column of the level and inside the range the reader accepts "
              "(see the reader's report above)");
    }
    const Vector<Real>& dzs = wrf_surface_fields.soil_thickness(lev);
    if (dzs.empty()) {
        Abort(input + ": the initial file of level " + std::to_string(lev) +
              " gave no usable DZS (the soil layer thicknesses), which the means of SMOIS "
              "over the depths of the balance need (see the reader's report above)");
    }
    if (static_cast<int>(dzs.size()) != smois->nComp()) {
        Abort(input + ": at level " + std::to_string(lev) + " DZS has " +
              std::to_string(dzs.size()) + " layer(s) and SMOIS " +
              std::to_string(smois->nComp()));
    }
    MultiFab* q_sfc = force_restore_land.seb_q_sfc_state(lev);
    MultiFab* q_deep = force_restore_land.seb_q_deep_state(lev);
    if (!q_sfc || !q_deep) {
        Abort(input + ": the two-stream balance has no soil water at level " +
              std::to_string(lev));
    }

    // The layer weights of the two means. The layers must reach the deeper depth.
    Real soil_depth = Real(0.0);
    for (const Real dz : dzs) { soil_depth += dz; }
    Vector<Real> w_sfc;
    Vector<Real> w_deep;
    if (!seb_soil_layer_weights(dzs, rc.seb_moisture_layer_depth_m, w_sfc) ||
        !seb_soil_layer_weights(dzs, rc.seb_deep_layer_depth_m, w_deep)) {
        Abort(input + ": at level " + std::to_string(lev) + " the soil layers of the initial "
              "file (DZS, " + std::to_string(dzs.size()) + " layer(s), " +
              std::to_string(soil_depth) + " m in all) must each be finite and > 0 and "
              "together reach erf.radiation.seb_deep_layer_depth_m = " +
              std::to_string(rc.seb_deep_layer_depth_m) + " m (and "
              "erf.radiation.seb_moisture_layer_depth_m = " +
              std::to_string(rc.seb_moisture_layer_depth_m) + " m)");
    }

    // The usable range: the clamp of the balance and, with the hydrology, the porosity,
    // above which the reservoir holds no water.
    const Real q_lo = rc.seb_prognostic_q_min;
    const bool porosity = rc.seb_soil_porosity > Real(0.0);
    const Real q_hi = porosity ? std::min(rc.seb_prognostic_q_max, rc.seb_soil_porosity)
                               : rc.seb_prognostic_q_max;
    const iMultiFab* lmask = lmask_lev[lev].empty() ? nullptr : lmask_lev[lev][0].get();

    SEBSoilInitReport r_sfc = seb_init_soil_moisture_from_file(*q_sfc, *smois, w_sfc, lmask,
                                                               q_lo, q_hi);
    SEBSoilInitReport r_deep = seb_init_soil_moisture_from_file(*q_deep, *smois, w_deep, lmask,
                                                                q_lo, q_hi);
    // Three collectives, only with the input and once per level at the start.
    ParallelDescriptor::ReduceLongSum({r_sfc.n_set, r_sfc.n_refused,
                                       r_deep.n_set, r_deep.n_refused});
    ParallelDescriptor::ReduceRealMin({r_sfc.q_min, r_deep.q_min});
    ParallelDescriptor::ReduceRealMax({r_sfc.q_max, r_deep.q_max,
                                       r_sfc.q_refused_max, r_deep.q_refused_max});
    if (r_sfc.n_refused > 0 || r_deep.n_refused > 0) {
        // The largest refused mean above the range, the usual case with one porosity for a
        // file of many soils; a mean below the range or not finite leaves it at its start.
        const Real q_refused = std::max(r_sfc.q_refused_max, r_deep.q_refused_max);
        Abort(input + ": at level " + std::to_string(lev) + " the mean of the initial file's "
              "SMOIS is not finite or lies outside [erf.radiation.seb_prognostic_q_min, " +
              (porosity ? "min(erf.radiation.seb_prognostic_q_max, the porosity)"
                        : "erf.radiation.seb_prognostic_q_max") + "] = [" +
              std::to_string(q_lo) + ", " + std::to_string(q_hi) + "] m3/m3 on " +
              std::to_string(r_sfc.n_refused) + " land column(s) over the top " +
              std::to_string(rc.seb_moisture_layer_depth_m) + " m and on " +
              std::to_string(r_deep.n_refused) + " over the top " +
              std::to_string(rc.seb_deep_layer_depth_m) + " m" +
              (q_refused > q_hi ? "; the largest such mean is " + std::to_string(q_refused) +
                                  " m3/m3" : std::string()) +
              (porosity && q_refused > q_hi
                   ? ". The porosity (erf.radiation.seb_soil_porosity, or MAXSMC of "
                     "erf.radiation.seb_soil_type) is one value for the domain: give one "
                     "at or above the file's largest mean, or run without the hydrology"
                   : std::string()));
    }
    q_sfc->FillBoundary(geom[lev].periodicity());
    q_deep->FillBoundary(geom[lev].periodicity());

    Print() << "ERF::init_seb_soil_moisture_from_file: level " << lev << ": the soil water of "
            << r_sfc.n_set << " land column(s) is the mean of the initial file's SMOIS over "
            << "the top " << rc.seb_moisture_layer_depth_m << " m for q_s";
    if (r_sfc.n_set > 0) { Print() << " (" << r_sfc.q_min << " to " << r_sfc.q_max << " m3/m3)"; }
    Print() << " and over the top " << rc.seb_deep_layer_depth_m << " m for q_deep";
    if (r_deep.n_set > 0) {
        Print() << " (" << r_deep.q_min << " to " << r_deep.q_max << " m3/m3)";
    }
    if (lev == 0) {
        Print() << "; water columns keep erf.radiation.seb_q_sfc_default = "
                << rc.seb_q_sfc_default << " and seb_q_deep_default = "
                << rc.seb_q_deep_default << ".";
    } else {
        Print() << "; water columns keep what level " << lev-1 << " gave them.";
    }
    if (rc.seb_deep_prognostic_enable) {
        Print() << " q_deep is the first value of the deep reservoir.\n";
    } else {
        Print() << " q_deep holds its value in each column; q_s relaxes toward it.\n";
    }

    // With the soil categories of the file, a column's own porosity can lie below the mean
    // the range above accepts: its moisture is then that of saturated soil.
    const SEBTypeMaps type_maps = seb_type_maps(lev);
    if (type_maps.soil) {
        SEBAbovePorosity above = seb_above_porosity(*q_sfc, *type_maps.soil, lmask);
        ParallelDescriptor::ReduceLongSum(above.n_columns);
        ParallelDescriptor::ReduceRealMax(above.max_excess);
        if (above.n_columns > 0) {
            Print() << "NOTE: erf.radiation.seb_soil_type_from_file = true: at level " << lev
                    << " q_s starts above the porosity (MAXSMC) of the column's own soil "
                    << "category on " << above.n_columns << " land column(s), by up to "
                    << above.max_excess << " m3/m3. Their surface moisture is that of "
                    << "saturated soil until q_s falls below it; the hydrology keeps the "
                    << "porosity of erf.radiation.seb_soil_type.\n";
        }
    }
}

/**
 * Write the boundary planes. The planes read m_out_rad cells around the target box, and those
 * cells lie in ghost cells of vars_new wherever the box reaches the domain or grid edge, so the
 * ghost cells of every level up to the one the planes come from are filled first (coarse to
 * fine, as each fine-level fill reads the ghost cells of the level below).
 *
 * @param step Step written to the planes and time.dat
 * @param time Time written to time.dat
 */
void
ERF::write_bndry_planes (int step, double time)
{
    if (!m_w2d) { return; }

    FillPatchCrseLevel(0, t_new[0], {&vars_new[0][Vars::cons], &vars_new[0][Vars::xvel],
                       &vars_new[0][Vars::yvel], &vars_new[0][Vars::zvel]});

    for (int lev = 1; lev <= WriteBndryPlanes::get_bndry_lev(); ++lev) {
        bool fillset = false;
        FillPatchFineLevel(lev, t_new[lev], {&vars_new[lev][Vars::cons], &vars_new[lev][Vars::xvel],
                           &vars_new[lev][Vars::yvel], &vars_new[lev][Vars::zvel]},
                           {&vars_new[lev][Vars::cons], &rU_new[lev], &rV_new[lev], &rW_new[lev]},
                           fillset);
    }

    bool is_moist = (micro->Get_Qstate_Moist_Size() > 0);
    m_w2d->write_planes(step, time, vars_new, is_moist);
}

// Called after every coarse timestep
void
ERF::post_timestep (int nstep, double time, double dt_lev0)
{
    BL_PROFILE("ERF::post_timestep()");

    // nstep is the 0-based index of the step just completed; the balance
    // reports by the number of completed steps, the plotfiles' numbering.
    ibseb_report(nstep + 1, time);

    // The cloud-chamber budget observes the coarse state before the AMR sync,
    // except under SBM, where it follows the accepted spectral synchronization.
    const bool sbm_moisture = solverChoice.moisture_type == MoistureType::SBM;
    auto report_cloud_chamber_budget = [&] () {
        cloud_chamber_budget->report(
            nstep + 1, time, vars_new[0][Vars::cons], geom[0],
            solverChoice.moisture_type == MoistureType::SatAdj);
    };
    if (cloud_chamber_budget && !sbm_moisture) {
        report_cloud_chamber_budget();
    }

#ifdef ERF_USE_PARTICLES
    particleData.Redistribute(z_phys_nd);
    if (solverChoice.diffChoice.n_qstate_nonmoist > 0) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            micro->Update_Diagnostic_State_Lev(lev, vars_new[lev][Vars::cons], *z_phys_nd[lev]);
        }
    }
#endif

    // Microphysics diagnostics once every level has reached the end of the step
    if (solverChoice.moisture_type != MoistureType::None) {
        micro->Diagnostics(nstep + 1, static_cast<Real>(time), z_phys_nd, file_name_digits);
    }

    // Levels 1 and up were synchronized with their finer levels at the end of each of their
    // steps (timeStep); level 0 is here, once its finer levels have caught up with it
    if (solverChoice.coupling_type == CouplingType::TwoWay)
    {
        if (finest_level > 0) { synchronize_with_finer(0); }

        if (sbm_state_manager && sbm_moisture) {
            sbm_synchronize_levels(nstep);
        }
    }

    if (cloud_chamber_budget && sbm_moisture) {
        report_cloud_chamber_budget();
    }
    if (sbm_state_manager && sbm_moisture) {
        sbm_check_budget(nstep);
    }

    if (is_it_time_for_action(nstep, time, dt_lev0, sum_interval, sum_per)) {
        sum_integrated_quantities(time);
        sum_derived_quantities(time);
        sum_energy_quantities(time);
        sum_acoustic_energy(time);
    }

    if (solverChoice.any_perturbation()) {
        if (is_it_time_for_action(nstep, time, dt_lev0, pert_interval, -one)) {
            turbPert.debug(time);
        }
    }

    if (profile_int > 0 && (nstep+1) % profile_int == 0) {
        if (destag_profiles) {
            // all variables cell-centered
            write_1D_profiles(time);
        } else {
            // some variables staggered
            write_1D_profiles_stag(time);
        }
    }

    if (solverChoice.rad_uses_interface())
    {
        if ( rad_datalog_int > 0 &&
             (((nstep+1) % rad_datalog_int == 0) || (nstep==0)) ) {
            if (rad[0]->hasDatalog()) {
                rad[0]->WriteDataLog(time + start_time);
            }
        }
    }

    if (output_bndry_planes)
    {
      if (is_it_time_for_action(istep[0], time, dt_lev0, bndry_output_planes_interval, bndry_output_planes_per,
                                bndry_output_planes_start_time))
      {
         write_bndry_planes(istep[0], time+start_time);
      }
    }

    // Moving terrain: the heights at the end of the step, before the samplers below write them
    // with the state at the end of the step
    if ( solverChoice.terrain_type == TerrainType::MovingFittedMesh )
    {
      for (int lev = finest_level; lev >= 0; lev--)
      {
        // Copy z_phs_nd and detJ_cc at end of timestep
        MultiFab::Copy(*z_phys_nd[lev], *z_phys_nd_new[lev], 0, 0, 1, z_phys_nd[lev]->nGrowVect());
        MultiFab::Copy(  *detJ_cc[lev],   *detJ_cc_new[lev], 0, 0, 1,   detJ_cc[lev]->nGrowVect());
        MultiFab::Copy(base_state[lev],base_state_new[lev],0,0,BaseState::num_comps,base_state[lev].nGrowVect());

        make_zcc(geom[lev],*z_phys_nd[lev],*z_phys_cc[lev]);
      }
      // Coarsest first, since a level's z_sfc_nd may take values from the one below it
      for (int lev = 0; lev <= finest_level; ++lev) {
        update_zsfc_nd(lev);
      }
    }

    // Write plane/line sampler data, each from its own start time on (elapsed time, as for the
    // boundary planes above)
    if (line_sampler && is_it_time_for_action(nstep+1, time, dt_lev0, line_sampling_interval, line_sampling_per,
                                              line_sampling_start_time)) {
        run_line_sampler(*line_sampler);
    }
    if (plane_sampler && is_it_time_for_action(nstep+1, time, dt_lev0, plane_sampling_interval, plane_sampling_per,
                                               plane_sampling_start_time)) {
        plane_sampler->get_sample_data(geom, vars_new, z_phys_cc, sampling_volfrac());
        plane_sampler->write_sample_data(t_new, istep, ref_ratio, geom);
    }

    // Write station time series
    if (station_sampler &&
        is_it_time_for_action(nstep+1, time, dt_lev0, station_sampling_interval, station_sampling_per,
                              station_sampling_start_time)) {
        sample_stations(static_cast<Real>(time));
    }

    if (solverChoice.io_hurricane_eye_tracker and
         (nstep == 0 or (m_plot3d_int_1 > 0 and nstep%m_plot3d_int_1 == 0))) {

        int levc=finest_level;


        MultiFab& U_new = vars_new[levc][Vars::xvel];
        MultiFab& V_new = vars_new[levc][Vars::yvel];
        MultiFab& W_new = vars_new[levc][Vars::zvel];

        MultiFab mf_cc_vel(grids[levc], dmap[levc], AMREX_SPACEDIM, IntVect(0,0,0));
        average_face_to_cellcenter(mf_cc_vel,0,{AMREX_D_DECL(&U_new,&V_new,&W_new)},0);

        int hurricane_eye_i_glob, hurricane_eye_j_glob;
        Real hurricane_eye_latitude, hurricane_eye_longitude;

        HurricaneEyeTracker(solverChoice, mf_cc_vel,
                            hurricane_eye_i_glob, hurricane_eye_j_glob,
                            hurricane_eye_latitude, hurricane_eye_longitude);

        HurricaneMaxVelTracker(geom[levc],
                               mf_cc_vel,
                               t_new[0]);

        HurricaneMinPressureTracker(solverChoice.moisture_type,
                                    geom[levc],
                                    vars_new[levc][Vars::cons],
                                    t_new[0]);

        HurricaneSurfaceFluxesTracker(hurricane_eye_i_glob,
                                      hurricane_eye_j_glob,
                                      hurricane_eye_latitude,
                                      hurricane_eye_longitude,
                                      t_new[0]);

        std::string filename_tracker = MakeVTKFilename_TrackerCircle(nstep);
        std::string filename_xy      = MakeVTKFilename_EyeTracker_xy(nstep);
        std::string filename_latlon  = MakeFilename_EyeTracker_latlon(nstep);
        std::string filename_maxvel  = MakeFilename_EyeTracker_maxvel(nstep);
        std::string filename_minpressure  = MakeFilename_EyeTracker_minpressure(nstep);
        std::string filename_surface_fluxes = MakeFilename_EyeTracker_surface_fluxes(nstep);

        if (ParallelDescriptor::IOProcessor()) {
            WriteVTKPolyline(filename_tracker, hurricane_tracker_circle);
            WriteVTKPolyline(filename_xy, hurricane_eye_track_xy);
            WriteLinePlot(filename_latlon, hurricane_eye_track_latlon);
            WriteLinePlot(filename_maxvel, hurricane_maxvel_vs_time);
            WriteLinePlot(filename_minpressure, hurricane_minpressure_vs_time);
            WriteLinePlot(filename_surface_fluxes, hurricane_surface_fluxes_vs_time);
        }
    }
} // post_timestep

// This is called from main.cpp and handles all initialization, whether from start or restart
void
ERF::InitData ()
{
    BL_PROFILE_VAR("ERF::InitData()", InitData);
    InitData_pre();
    InitData_post();
    if (!m_seb_surface_layer_checked) { check_seb_surface_layer(); }
    BL_PROFILE_VAR_STOP(InitData);
}

/**
 * Two-way coupling: reflux the fluxes through the coarse/fine faces between levels lev and lev+1
 * onto level lev, and average level lev+1 down onto it.  This is done once level lev+1 has caught
 * up with level lev, at the end of each step of level lev: the flux register of the interface is
 * reset at the start of that step (ERF_TI_slow_rhs_pre.H), so it then holds exactly the fluxes of
 * that step and of the substeps of level lev+1 inside it.
 *
 * @param lev the coarse level (< finest_level)
 */
void
ERF::synchronize_with_finer (int lev)
{
    BL_PROFILE("ERF::synchronize_with_finer()");
    AMREX_ASSERT(lev < finest_level);
    int ncomp = vars_new[0][Vars::cons].nComp();
    // This call refluxes the cell-centered variables from the lev/lev+1 interface onto lev:
    // all "slow" variables, plus (rho theta) on anelastic levels and rho and (rho theta) on
    // pseudo-incompressible levels and on compressible levels of a flat mesh, where the fine
    // level advances the momentum on its x- and y- coarse/fine faces itself
    // (ERF_CFFineMomentum.cpp).  Density is not refluxed on anelastic levels (it is fixed), nor
    // on compressible levels with terrain, whose fine coarse/fine faces carry the coarse
    // level's mass flux (CFFaceFluxes).
    int reflux_comp;
    if (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible ||
        cf_fine_momentum_active(lev+1)) {
        reflux_comp = Rho_comp;
    } else {
        reflux_comp = RhoTheta_comp;
    }
    const int nreflux = ncomp - reflux_comp;

    // The quantity that is conserved is not (rho S), but rather (rho S detJ / m^2), with m
    // the map scale factor at cell centers.  The reflux correction is to that quantity, so
    // it goes into a temporary and is added to (rho S) times m^2 / detJ.  Scaling the state
    // itself and back again is not exact in floating point and changed every cell of the
    // level by round-off; the correction is zero away from the coarse/fine boundary, so
    // there the state is left exactly as it is.
    MultiFab reflux_corr(vars_new[lev][Vars::cons].boxArray(),
                         vars_new[lev][Vars::cons].DistributionMap(), nreflux, 0);
    reflux_corr.setVal(zero);
    getAdvFluxReg(lev+1)->Reflux(reflux_corr, reflux_comp, 0, nreflux);

    // The (rho KE) fluxes are in the register only if both levels evolve it (SolverChoice::refluxes_ke):
    // on a coarse level whose closure does not carry it, nothing advects or dissipates what the reflux adds.

    for (MFIter mfi(vars_new[lev][Vars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<      Real> cons_arr = vars_new[lev][Vars::cons].array(mfi);
        const Array4<const Real> corr_arr = reflux_corr.const_array(mfi);
        const Array4<const Real>  mfx_arr = mapfac[lev][MapFacType::m_x]->const_array(mfi);
        const Array4<const Real>  mfy_arr = mapfac[lev][MapFacType::m_y]->const_array(mfi);
        if (SolverChoice::mesh_type == MeshType::ConstantDz) {
            ParallelFor(bx, nreflux, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
            {
                cons_arr(i,j,k,reflux_comp+n) += corr_arr(i,j,k,n) * (mfx_arr(i,j,0)*mfy_arr(i,j,0));
            });
        } else {
            const Array4<const Real>   detJ_arr = detJ_cc[lev]->const_array(mfi);
            ParallelFor(bx, nreflux, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
            {
                cons_arr(i,j,k,reflux_comp+n) += corr_arr(i,j,k,n) * (mfx_arr(i,j,0)*mfy_arr(i,j,0))
                                               / detJ_arr(i,j,k);
            });
        }
    } // mfi

    // The corrections of the tags add up to that of their water species, but each tag's
    // may take it beyond its own share: keep every tag within its species
    LimitMoistureTags(vars_new[lev][Vars::cons], solverChoice.moisture_tag_layout);

    // We need to do this before anything else because refluxing changes the
    // values of coarse cells underneath fine grids with the assumption they'll
    // be over-written by averaging down
    // (rho is not averaged down on an anelastic level, where it is rho0)
    int src_comp = (solverChoice.compressibility_type[lev] == CompressibilityType::Anelastic) ? 1 : 0;
    int num_comp = ncomp - src_comp;
    AverageDownTo(lev,src_comp,num_comp);

    // The surface precipitation accumulators under the fine level's patches that
    // stand on the ground, which (like the state) the fine level tracks better
    average_down_precip_accumulators(lev);

    // The two-stream surface energy balance's prognostic state, for the same
    // reason and at the same moment as the state above: level lev+1 has just
    // finished its subcycles, and every level evolves its own copy of t_sfc
    // and q_sfc. Left alone those two estimates of one surface drift apart,
    // and since that surface temperature IS the longwave boundary condition,
    // the ground would radiate at two temperatures depending on which level
    // asked.
    //
    // Inside the TwoWay block deliberately: under OneWay ERF does not correct
    // a coarse level with its fine solution at all, and the surface should not
    // be the one exception. The levels then keep independent surfaces, which
    // is what OneWay means.
    //
    // The ratio is horizontal only -- these are 2D fields collapsed to a single
    // z index. Note the force-restore ODE is nonlinear in T_s, so the mean of
    // the fine temperatures is not the temperature the coarse column would have
    // reached on its own; defining the coarse value as that mean is the ordinary
    // AMR compromise. The coarse column's next longwave emission then uses
    // sigma*mean(T)^4 where mean(sigma*T^4) would be exact: about 0.03, 0.2 and
    // 0.75 W/m^2 low for fine skins spread by +-1, +-2.5 and +-5 K.
    // ... but only off a level that actually advanced it (seb_balance_runs): every
    // level that sweeps, and a nest on the ground, whose balance runs on its
    // parent's downwelling radiation. A nest aloft, one under
    // erf.ibseb.two_stream_buildings, or one fed by a land-surface model never
    // advances it: TwoStreamRadiation::advance returns at its top. Its t_sfc and
    // q_sfc therefore sit frozen at whatever fill_seb_from_coarse wrote when the
    // level was built, and averaging that down would overwrite the coarse level's
    // own evolving surface underneath the nest -- pinning the longwave boundary
    // condition there at its level-creation value.
    if (force_restore_land.seb_prognostic_active() &&
        seb_balance_runs(lev+1))
    {
        // t_sfc, q_sfc and, with the force-restore hydrology, its deep state and
        // running totals (seb_prognostic_fields).
        const IntVect rr2d(refRatio(lev)[0], refRatio(lev)[1], 1);
        const Vector<MultiFab*> crse_fields = force_restore_land.seb_prognostic_fields(lev);
        const Vector<MultiFab*> fine_fields = force_restore_land.seb_prognostic_fields(lev+1);
        AMREX_ALWAYS_ASSERT(fine_fields.size() == crse_fields.size());
        // With a water column on either level the mean is over the fine land
        // columns, and a coarse water column keeps its values: the balance does not
        // run on water, which holds what it started with (ERF_SEBLandAverageDown.H).
        // The masks are read here each time (one or two reductions and collectives
        // per pair of levels and coarse step): the answer does not wait for the
        // radiation to have run on a level, and it follows a mask that is rewritten
        // during the run. With no water the call is amrex::average_down, as before.
        const iMultiFab* crse_lmask = lmask_lev[lev  ].empty() ? nullptr : lmask_lev[lev  ][0].get();
        const iMultiFab* fine_lmask = lmask_lev[lev+1].empty() ? nullptr : lmask_lev[lev+1][0].get();
        const bool land_only = crse_lmask && fine_lmask &&
                               (seb_land_mask_has_water(crse_lmask) ||
                                seb_land_mask_has_water(fine_lmask));
        if (land_only) {
            // All fields in one call: one count of the land columns, one copy.
            const Vector<const MultiFab*> fine_const(fine_fields.begin(), fine_fields.end());
            seb_average_down_land(fine_const, crse_fields, *fine_lmask, *crse_lmask, rr2d);
        } else {
            for (int n = 0; n < fine_fields.size(); ++n) {
                if (crse_fields[n] && fine_fields[n]) {
                    average_down(*fine_fields[n], *crse_fields[n], 0, fine_fields[n]->nComp(), rr2d);
                }
            }
        }
    }
}
// This is called from main.cpp and handles all initialization, whether from start or restart
void
ERF::InitData_pre ()
{
    if (m_driver_has_atm2ocn_coupling && verbose > 0) {
        amrex::Print() << "ERF InitData_pre: driver-managed atm2ocn coupling enabled"
                       << " two_way=" << (m_driver_uses_two_way_coupling ? 1 : 0)
                       << " active_contract="
                       << (m_driver_atm2ocn_uses_state_contract ? "state" : "flux")
                       << "\n";
    }

    // Initialize the start time for our CPU-time tracker
    startCPUTime = ParallelDescriptor::second();

    // A run that wrote its output planes into the folder it reads its input planes from would
    // drop and replace the very planes it reads
    if (input_bndry_planes && output_bndry_planes) {
        ParmParse pp("erf");
        std::string in_dir, out_dir;
        pp.query("bndry_file", in_dir);
        pp.query("bndry_output_planes_file", out_dir);
        // Resolve symbolic links where the path exists; a folder not made yet is compared as
        // spelled. equivalent() also catches two names of one existing folder.
        auto folder = [] (const std::string& name) {
            std::error_code ec;
            const auto abs = std::filesystem::absolute(std::filesystem::path(name), ec);
            auto p = std::filesystem::weakly_canonical(abs, ec);
            if (ec) { p = abs.lexically_normal(); }
            return p.has_filename() ? p : p.parent_path();
        };
        std::error_code ec_same;
        const bool same_folder = !in_dir.empty() && !out_dir.empty() &&
            (folder(in_dir) == folder(out_dir) || std::filesystem::equivalent(in_dir, out_dir, ec_same));
        if (same_folder) {
            Abort("erf.bndry_file and erf.bndry_output_planes_file name the same folder (" + in_dir +
                  "); the run would overwrite the boundary planes it reads");
        }
    }

    // Create the ReadBndryPlanes object so we can read boundary plane data
    // m_r2d is used by init_bcs so we must instantiate this class before
    if (input_bndry_planes) {
        Print() << "Defining r2d for the first time " << std::endl;
        m_r2d = std::make_unique<ReadBndryPlanes>(geom[0], solverChoice.rdOcp);
    }

    if (restart_chkfile.empty()) {
        // Start simulation from the beginning
#ifdef ERF_USE_NETCDF
        if (solverChoice.init_type == InitType::WRFInput && max_level > 0) {
            MakeNewGridsFromScratch(zero);
        } else
#endif
        {
            InitFromScratch(zero);
        }
    } else {
        // For initialization this is done in init_only; it is done here for restart
        init_bcs();
    }

    solverChoice.check_params(max_level,geom,phys_bc_type);
}

/**
 * Warn when the terrain next to an inflow or outflow face of level lev is steep and no
 * steep-terrain option is on (erf.smag2d_slope_limiter and erf.smag2d_kh_cap per level).
 * ComputeDt calls it whenever a level has a new set of grids (at initialization, on the
 * first step after a restart, and after a regrid), so a fine level created later that
 * reaches a face is checked too; each level and face is reported at most once.  Only on a
 * terrain-fitted mesh without real-data lateral boundaries; the band is the cells whose
 * stencils read the face's ghost cells (ComputeGhostCells).
 *
 * @param[in] lev level
 */
void
ERF::WarnSteepTerrainAtOpenFaces (int lev)
{
    if (solverChoice.terrain_type != TerrainType::StaticFittedMesh &&
        solverChoice.terrain_type != TerrainType::MovingFittedMesh) { return; }
    if (solverChoice.use_real_bcs) { return; }
    if (solverChoice.implicit_terrain_metric || diffusive_dt_limit) { return; }
    const TurbChoice& tc = solverChoice.turbChoice[lev];
    if (tc.smag2d_slope_limiter || tc.smag2d_kh_cap > zero) { return; }

    // faces in the order xlo, xhi, ylo, yhi
    Array<bool,4> open;
    Array<std::string,4> names;
    bool any_open = false;
    for (int f = 0; f < 4; ++f) {
        const Orientation ori(f/2, (f%2 == 0) ? Orientation::low : Orientation::high);
        const ERF_BC bc = phys_bc_type[ori];
        open[f] = !geom[0].isPeriodic(ori.coordDir()) &&
                  (bc == ERF_BC::inflow  || bc == ERF_BC::outflow || bc == ERF_BC::inflow_outflow ||
                   bc == ERF_BC::ho_outflow || bc == ERF_BC::open);
        names[f] = domain_bc_type[ori];
        any_open = any_open || open[f];
    }
    if (!any_open) { return; }

    openface_warned.resize(finest_level+1, Array<bool,4>{false, false, false, false});
    const int band = ComputeGhostCells(solverChoice);
    auto slopes = erf_terrain_file::FaceBandSlopes(*z_phys_nd[lev], *mapfac[lev][MapFacType::m_x],
                                                   *mapfac[lev][MapFacType::m_y], geom[lev], band);
    // a face already reported on this level is not reported again
    for (int f = 0; f < 4; ++f) {
        if (openface_warned[lev][f]) { slopes[f] = Real(-1.); }
        if (open[f] && slopes[f] > erf_terrain_file::open_face_slope_warn) { openface_warned[lev][f] = true; }
    }
    Print() << erf_terrain_file::OpenFaceSlopeWarning(lev, band, slopes, open, names);
}

/**
 * Stop if a lateral face that reads a <face>.dirichlet_file is not at the flat-grid heights.
 * The file holds one value per grid level for the whole face, at the heights of the flat grid
 * (init_Dirichlet_bc_data). Where the terrain moves the face's levels off those heights, the
 * ghost cells hold the profile at the wrong height, and the open-face diffusion takes them as
 * the scalar at the face point, so the flux there would be wrong by O(1) (erf-model/ERF#5391).
 * A face with no terrain on it is at the flat-grid heights, terrain-fitted mesh or not.
 */
void
ERF::check_dirichlet_file_faces ()
{
    if (SolverChoice::mesh_type != MeshType::VariableDz || !z_phys_nd[0]) { return; }

    const Box& domain = geom[0].Domain();
    const Real tol    = Real(1.e-8) * geom[0].CellSize(2);
    Gpu::DeviceVector<Real> zlev_d(zlevels_stag[0].size());
    Gpu::copy(Gpu::hostToDevice, zlevels_stag[0].begin(), zlevels_stag[0].end(), zlev_d.begin());
    const Real* zlev = zlev_d.data();
    const int   klo  = domain.smallEnd(2);

    for (int dir = 0; dir < 2; ++dir) {
        for (const auto side : {Orientation::low, Orientation::high}) {
            const Orientation face(dir, side);
            if (!m_dirichlet_file_face[face]) { continue; }

            // The nodes on the face, every level
            Box slab = surroundingNodes(domain);
            const int n = face.isLow() ? domain.smallEnd(dir) : domain.bigEnd(dir) + 1;
            slab.setSmall(dir, n);
            slab.setBig(dir, n);

            ReduceOps<ReduceOpMax> reduce_op;
            ReduceData<Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;
            for (MFIter mfi(*z_phys_nd[0]); mfi.isValid(); ++mfi) {
                const Box b = mfi.validbox() & slab;
                if (!b.ok()) { continue; }
                const auto z = z_phys_nd[0]->const_array(mfi);
                reduce_op.eval(b, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                {
                    return { std::abs(z(i,j,k) - zlev[k-klo]) };
                });
            }
            Real dev = amrex::get<0>(reduce_data.value());
            ParallelDescriptor::ReduceRealMax(dev);

            if (dev > tol) {
                const std::string& name = BoundaryFaceName[face];
                Abort(name + ".dirichlet_file cannot be used where the terrain moves the face's levels off "
                      "the flat-grid heights: it holds one value per grid level at those heights, not at "
                      "the heights of the face's cells. Use " + name + ".inflow_profile = file, which "
                      "takes the profile at each cell's height above the local ground.");
            }
        }
    }
}

void
ERF::read_first_bndry_planes (Real time)
{
    // Read the "time.dat" file to know what data is available
    m_r2d->read_time_file();

    // We haven't populated dt yet, set to 0 to ensure assert doesn't crash
    double dt_dummy = 0.0;
    m_r2d->read_input_files(static_cast<double>(time)+start_time,dt_dummy,m_bc_extdir_vals);
}

void
ERF::InitData_post ()
{
    check_dirichlet_file_faces();

    if (solverChoice.advChoice.have_zero_flux_faces)
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(finest_level == 0,
            "Thin immersed body with refinement not currently supported.");
        if (SolverChoice::mesh_type != MeshType::ConstantDz) {
            amrex::Print() << "NOTE: Thin immersed body with non-constant dz has not been tested." << std::endl;
        }
    }

    if (!restart_chkfile.empty()) {
        restart();
    }
    // With erf.radiation.seb_leaf_area_index_follows_date, the leaf area index of each level
    // at its time: the start date from scratch, the checkpoint's time on a restart (no
    // checkpoint holds it). A no-op otherwise.
    for (int lev = 0; lev <= finest_level; ++lev) {
        force_restore_land.set_model_time(lev, start_time + t_new[lev]);
    }

    // The EB strain, stress and diffusion kernels (ComputeStrain_EB, ComputeStress_EB,
    //    DiffusionSrcForMom_EB, DiffusionSrcForState_EB) do not carry the map factors,
    //    so reject EB with diffusion when any map factor differs from one.
    if (solverChoice.terrain_type == TerrainType::EB) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            const DiffChoice& dc = solverChoice.diffChoice;
            const TurbChoice& tc = solverChoice.turbChoice[lev];
            const bool l_use_diff = (dc.molec_diff_type != MolecDiffType::None) || tc.use_kturb;
            if (l_use_diff && has_nonunit_mapfac(lev)) {
                Abort("EB terrain with diffusion does not support map factors other than one");
            }
        }
    }

    // Faces of the resolved buildings, from the blanking both paths have built.
    init_ibseb();

    // Select 2-D variables after the active LSM has initialized its runtime
    // field inventory, including provider-specific soil layers.
    setPlotVariables2D("plot2d_vars_1", plot2d_var_names_1);
    setPlotVariables2D("plot2d_vars_2", plot2d_var_names_2);

    //
    // Make sure that detJ is the average of the data on a finer level if there is one and if two way coupling
    //
    if (SolverChoice::mesh_type != MeshType::ConstantDz) {
        if (solverChoice.coupling_type == CouplingType::TwoWay) {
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
            for (int crse_lev = finest_level-1; crse_lev >= 0; crse_lev--) {
                average_down_detJ(crse_lev);
            }
        }
        for (int crse_lev = finest_level-1; crse_lev >= 0; crse_lev--) {
              detJ_cc[crse_lev]->FillBoundary(geom[crse_lev].periodicity());
            z_phys_cc[crse_lev]->FillBoundary(geom[crse_lev].periodicity());
        }
    }


    //
    // Copy vars_new into vars_old, then use vars_old to fill covered cells in vars_new during AverageDown
    //
    if (SolverChoice::terrain_type == TerrainType::EB) {
        for (int lev = 0; lev <= finest_level; lev++) {
            int ncomp_cons = vars_new[lev][Vars::cons].nComp();
            MultiFab::Copy(vars_old[lev][Vars::cons],vars_new[lev][Vars::cons],0,0,ncomp_cons,vars_new[lev][Vars::cons].nGrowVect());
        }
    }

    if (restart_chkfile.empty()) {
        if (solverChoice.coupling_type == CouplingType::TwoWay) {
            AverageDown();
        }
    }

#ifdef ERF_USE_PARTICLES
    if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
        // Promote the Lagrangian PC to the multi-level ParGDB before init so
        // per-level addParticles() can use ParticleBoxArray(lev)/DistributionMap(lev).
        auto* pc_ptr = dynamic_cast<LagrangianMicrophysics&>(*micro).getParticleContainer();
        AMREX_ALWAYS_ASSERT(pc_ptr != nullptr);
        pc_ptr->Define(static_cast<amrex::ParGDBBase*>(GetParGDB()));

        if (erf_interval_means::initialization_accumulates_state(
                !restart_chkfile.empty())) {
            if (solverChoice.moisture_tight_coupling) {
                Warning("Tight coupling has not been tested with Lagrangian microphysics");
            }

            for (int lev = 0; lev <= finest_level; lev++) {
                dynamic_cast<LagrangianMicrophysics&>(*micro).initParticles(lev, z_phys_nd[lev]);
            }
        }
    }
#endif

    if (!restart_chkfile.empty()) { // Restart from a checkpoint

        // Create the physbc objects for {cons, u, v, w, base state}
        // We fill the additional base state ghost cells just in case we have read the old format
        for (int lev(0); lev <= finest_level; ++lev) {
            make_physbcs(lev);
            (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
        }

        if (solverChoice.do_forest_drag) {
            for (int lev(0); lev <= finest_level; ++lev) {
                m_forest_drag[lev]->define_drag_field(grids[lev], dmap[lev], geom[lev],
                                                      z_phys_cc[lev].get(), z_phys_nd[lev].get(),
                                                      solverChoice.forest_biophysics &&
                                                      solverChoice.forest_biophysics_heat, lev);
            }
        }

#ifdef ERF_USE_NETCDF
        //
        // Create the needed bdy_data_xlo etc ... since we don't read it in from checkpoint any more
        // This follows init_from_wrfinput()
        //
        bool use_moist = (solverChoice.moisture_type != MoistureType::None);
        if (solverChoice.use_real_bcs && solverChoice.init_type == InitType::WRFInput) {

            if ( geom[0].isPeriodic(0) || geom[0].isPeriodic(1) ) {
                 amrex::Error("Cannot set periodic lateral boundary conditions when reading in real boundary values");
            }

            bdy_time_interval = read_times_from_wrfbdy(nc_bdy_file,
                                                       bdy_data_xlo,bdy_data_xhi,bdy_data_ylo,bdy_data_yhi,
                                                       start_bdy_time, final_bdy_time, use_theta_m_bdy);

            double time_since_start_bdy = t_new[0] + (start_time - start_bdy_time);
            int n_time_old = static_cast<int>(time_since_start_bdy /  bdy_time_interval);
            MultiFab r_hse(base_state[0], make_alias, BaseState::r0_comp, 1);
            Array<MultiFab*, AMREX_SPACEDIM> area_vec = {ax[0].get(), ay[0].get(), az[0].get()};

            // Need itime=0 for vertical interpolation
            if (n_time_old > 0) {
                int itime = 0;
                bool is_anelastic = (solverChoice.compressibility_type[0] != CompressibilityType::FullyCompressible);
                read_and_convert_from_wrfbdy(itime,nc_bdy_file,
                                             bdy_data_xlo,bdy_data_xhi,bdy_data_ylo,bdy_data_yhi,
                                             wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                             mapfac[0],
                                             z_phys_cc[0], z_phys_nd[0],
                                             vars_new[0][Vars::xvel], vars_new[0][Vars::yvel], vars_new[0][Vars::cons],
                                             r_hse, area_vec, geom[0], use_moist, use_theta_m_bdy, domain_bcs_type,
                                             real_width, bdy_time_interval, is_anelastic);
            }

            int ntimes = std::min(n_time_old+3, static_cast<int>(bdy_data_xlo.size()));

            for (int itime = n_time_old; itime < ntimes; itime++)
            {
                bool is_anelastic = (solverChoice.compressibility_type[0] != CompressibilityType::FullyCompressible);
                read_and_convert_from_wrfbdy(itime,nc_bdy_file,
                                             bdy_data_xlo,bdy_data_xhi,bdy_data_ylo,bdy_data_yhi,
                                             wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                             mapfac[0],
                                             z_phys_cc[0], z_phys_nd[0],
                                             vars_new[0][Vars::xvel], vars_new[0][Vars::yvel], vars_new[0][Vars::cons],
                                             r_hse, area_vec, geom[0], use_moist, use_theta_m_bdy, domain_bcs_type,
                                             real_width, bdy_time_interval, is_anelastic);
            } // itime
        } // use_real_bcs

        if (!nc_low_file.empty())
        {
            low_time_interval = read_times_from_wrflow(nc_low_file, low_data_zlo, start_low_time, final_low_time);

            int lev = 0;
            sst_lev[lev].resize(low_data_zlo.size());
            tsk_lev[lev].resize(low_data_zlo.size());

            double time_since_start_low = t_new[0] + (start_time - start_low_time);
            int n_time_old = static_cast<int>(time_since_start_low /  low_time_interval);

            int ntimes = std::min(n_time_old+3, static_cast<int>(low_data_zlo.size()));

            for (int itime = n_time_old; itime < ntimes; itime++)
            {
                read_from_wrflow(itime, nc_low_file, geom[lev].Domain(), low_data_zlo);

                update_sst_tsk(lev, itime, geom[lev], ba2d[lev],
                               sst_lev[lev], tsk_lev[lev],
                               m_SurfaceLayer[Orientation(Direction::z, Orientation::low)], low_data_zlo,
                               vars_new[lev][Vars::cons], lmask_lev[lev][0], use_moist);
            } // itime

            // The finer levels that read their own init files, coarsest first
            for (int flev = 1; flev <= finest_level; ++flev) {
                init_fine_low_slices(flev, /*restarting=*/ true);
            }
        }
#endif
#ifdef ERF_USE_FFT
        for (int lev = 0; lev <= finest_level; lev++) {
            // rebuild fft solvers here in case mesh type was changed when reading the checkpoint file
            if ( ( (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible)               || (solverChoice.project_initial_velocity[lev] == 1) ) &&
                 ( (solverChoice.mesh_type == MeshType::ConstantDz) || (solverChoice.mesh_type == MeshType::StretchedDz) ) ) {
                build_fft_solvers(lev);
            }
        }
#endif
    } // end restart

#ifdef ERF_USE_PARTICLES
    /* If using a Lagrangian microphysics model, its particle container has now been
       constructed and initialized (calls to micro->Init). So, add its pointer to
       ERF::particleData and remove its name from list of unallocated particle containers. */
    if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
        const auto& pc_name( dynamic_cast<LagrangianMicrophysics&>(*micro).getName() );
        const auto& pc_ptr( dynamic_cast<LagrangianMicrophysics&>(*micro).getParticleContainer() );
        AMREX_ALWAYS_ASSERT(pc_ptr != nullptr);
        particleData.pushBack(pc_name, pc_ptr);
        particleData.getNamesUnalloc().remove(pc_name);
    }
#endif

    // A run that starts from scratch has read the planes already, before its first gridding
    //    (MakeNewLevelFromScratch); a restart reads them here
    if (input_bndry_planes && !m_r2d->files_read()) {
        read_first_bndry_planes(t_new[0]);
    }

    // The custom rhotheta, moisture and subsidence forcing of each level; a level made or
    //    remade later by a regrid builds its own (MakeNewLevelFromCoarse, RemakeLevel)
    for (int lev = 0; lev <= finest_level; lev++) {
        init_custom_forcing(lev, t_new[0]);
    }

    if (solverChoice.have_geo_wind_profile)
    {
        h_u_geos.resize(max_level+1, Vector<Real>(0));
        d_u_geos.resize(max_level+1, Gpu::DeviceVector<Real>(0));
        h_v_geos.resize(max_level+1, Vector<Real>(0));
        d_v_geos.resize(max_level+1, Gpu::DeviceVector<Real>(0));
        // Every level that can exist, not only those there now: a level made later, by a
        //    regrid or after a restart with fewer levels, has no other place to get its profile.
        //    The profile depends only on the level's geometry and z levels, which exist for
        //    every level from the start.
        for (int lev = 0; lev <= max_level; lev++) {
            const int domlen = geom[lev].Domain().length(2);
            h_u_geos[lev].resize(domlen, 0.0_rt);
            d_u_geos[lev].resize(domlen, 0.0_rt);
            h_v_geos[lev].resize(domlen, 0.0_rt);
            d_v_geos[lev].resize(domlen, 0.0_rt);
            if (solverChoice.custom_geostrophic_profile) {
                // A custom profile may read the level's z_phys_cc, so a level not made yet
                //    is filled when it first advances (ERF::advance_dycore updates it every step)
                if (lev > finest_level) { continue; }
                prob->update_geostrophic_profile(t_new[0],
                                                 h_u_geos[lev], d_u_geos[lev],
                                                 h_v_geos[lev], d_v_geos[lev],
                                                 geom[lev], z_phys_cc[lev], zlevels_stag[lev]);
            } else {
                if (SolverChoice::mesh_type == MeshType::VariableDz) {
                    amrex::Print() << "Note: 1-D geostrophic wind profile input is not defined for real terrain" << std::endl;
                }
                init_geo_wind_profile(solverChoice.abl_geo_wind_table,
                                      h_u_geos[lev], d_u_geos[lev],
                                      h_v_geos[lev], d_v_geos[lev],
                                      geom[lev],
                                      zlevels_stag[lev]);
            }
        }
    }

    if (solverChoice.large_scale_forcing)
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!solverChoice.nudging_from_input_sounding || lsf.tau_lsf > 0.0,
                                         "erf.forcing_timescale must be positive when nudging with large-scale forcing");
        if (verbose) {
            lsf.verbose_print = true;
        }
        lsf.read_forcing_file();
        lsf.interp_forcing(geom[0].data(), zlevels_stag[0], input_sounding_data);
    }

    if (solverChoice.dampingChoice.rayleigh_damp_U ||solverChoice.dampingChoice.rayleigh_damp_V ||
        solverChoice.dampingChoice.rayleigh_damp_W ||solverChoice.dampingChoice.rayleigh_damp_T)
    {
        // With an input sounding, initRayleigh_at_level takes ubar, vbar and thetabar
        // from it, at start-up and whenever a regrid remakes or creates a level
        for (int lev = 0; lev <= finest_level; lev++) {
            initRayleigh_at_level(lev);
        }
    }

    // Read in sponge data from input file
    if(solverChoice.spongeChoice.sponge_type == SpongeType::Input_Sponge)
    {
        initSponge();
        bool restarting = (!restart_chkfile.empty());
        setSpongeRefFromSounding(restarting);
    }

    if (solverChoice.any_perturbation()) {
        if (is_it_time_for_action(istep[0], t_new[0], dt[0], pert_interval, -one)) {
            turbPert.debug(t_new[0]);
        }
    }

    // We only write the file at level 0 for now
    if (output_bndry_planes)
    {
        // Create the WriteBndryPlanes object so we can handle writing of boundary plane data
        m_w2d = std::make_unique<WriteBndryPlanes>(grids,geom);

        // A fresh start writes the plane at step 0 when output starts at 0. A restart continues
        // the series the run before it wrote and writes the plane at its own step only when the
        // series lacks it and post_timestep would have written it there, so that the restarted
        // series holds the planes a run without the restart writes; output switched on at a
        // restart thus begins at the first output step. The start time is elapsed time, as in
        // post_timestep.
        const bool restarting = !restart_chkfile.empty();
        const bool has_start_plane = m_w2d->start_series(istep[0], t_new[0]+start_time, restarting);
        const bool output_step = !restarting ||
            is_it_time_for_action(istep[0], t_new[0], dt[0], bndry_output_planes_interval, bndry_output_planes_per);

        if (!has_start_plane && output_step && t_new[0] >= bndry_output_planes_start_time) {
            write_bndry_planes(istep[0], t_new[0]+start_time);
        }
    }

    // Fill boundary conditions in vars_new
    for (int lev = 0; lev <= finest_level; ++lev)
    {
        auto& lev_new = vars_new[lev];

        // ***************************************************************************
        // Physical bc's at domain boundary
        // ***************************************************************************
        IntVect ngvect_cons = vars_new[lev][Vars::cons].nGrowVect();
        IntVect ngvect_vels = vars_new[lev][Vars::xvel].nGrowVect();

        int ncomp_cons = lev_new[Vars::cons].nComp();
        bool do_fb     = true;

#ifdef ERF_USE_NETCDF
        if (solverChoice.use_real_bcs && (lev==0)) {
            int icomp_cons = 0;
            bool cons_only = false;
            Vector<MultiFab*> mfs_vec = {&lev_new[Vars::cons],&lev_new[Vars::xvel],
                                         &lev_new[Vars::yvel],&lev_new[Vars::zvel]};
            fill_from_realbdy(mfs_vec,t_new[lev],cons_only,icomp_cons,
                              ncomp_cons,ngvect_cons,ngvect_vels);
            do_fb = false;
        }
#endif

        (*physbcs_cons[lev])(lev_new[Vars::cons],lev_new[Vars::xvel],lev_new[Vars::yvel],0,ncomp_cons,
                             ngvect_cons,t_new[lev],BCVars::cons_bc,do_fb);
        (   *physbcs_u[lev])(lev_new[Vars::xvel],lev_new[Vars::xvel],lev_new[Vars::yvel],
                             ngvect_vels,t_new[lev],BCVars::xvel_bc,do_fb);
        (   *physbcs_v[lev])(lev_new[Vars::yvel],lev_new[Vars::xvel],lev_new[Vars::yvel],
                             ngvect_vels,t_new[lev],BCVars::yvel_bc,do_fb);
        (   *physbcs_w[lev])(lev_new[Vars::zvel],lev_new[Vars::xvel],lev_new[Vars::yvel],
                             ngvect_vels,t_new[lev],BCVars::zvel_bc,do_fb);
    }

    //
    // On a pseudo-incompressible level, start from rho theta = rho0 theta0 (pressure p0), the state
    //    that the constraint div(rho0 theta0 u) = 0 maintains, whatever the initialization
    //
    if (restart_chkfile == "") {
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible) {
                make_pseudo_incompressible_initial_state(lev);
            }
        }
    }

    //
    // If we are starting from scratch, we have the option to project the initial velocity field
    //    regardless of how we initialized.  Note that project_initial_velocity operates on vars_new.
    // pp_inc is used as scratch space here; we zero it out after the projection
    //
    if (restart_chkfile == "")
    {
        for (int lev = 0; lev <= finest_level; ++lev)
        {
            if (solverChoice.project_initial_velocity[lev] == 1) {
                double dummy_dt = 1.0;
                if (verbose > 0) {
                    amrex::Print() << "Projecting initial velocity field at level " << lev << std::endl;
                }

                // A pseudo-incompressible projection maps rho0 theta0 / rho onto the faces with the
                // advection stencil, which reads the density in the ghost cells (two or three deep
                // with the higher-order schemes); fill them now, from the rescaled state of
                // make_pseudo_incompressible_initial_state and, at a coarse/fine boundary, from
                // the coarse level, since the full fill of the levels comes after the projection
                if (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible) {
                    auto& lev_new = vars_new[lev];
                    if (lev == 0) {
                        FillPatchCrseLevel(lev, t_new[lev],
                                           {&lev_new[Vars::cons],&lev_new[Vars::xvel],&lev_new[Vars::yvel],&lev_new[Vars::zvel]},
                                           true);
                    } else {
                        FillPatchFineLevel(lev, t_new[lev],
                                           {&lev_new[Vars::cons],&lev_new[Vars::xvel],&lev_new[Vars::yvel],&lev_new[Vars::zvel]},
                                           {&lev_new[Vars::cons],&rU_new[lev],&rV_new[lev],&rW_new[lev]},
                                           false, true);
                    }
                }

                project_initial_velocity(lev, t_new[lev], dummy_dt);

                pp_inc[lev].setVal(0.);
                gradp[lev][GpVars::gpx].setVal(0.);
                gradp[lev][GpVars::gpy].setVal(0.);
                gradp[lev][GpVars::gpz].setVal(0.);
            } // project
        } // lev
    }

    // Copy from new into old just in case (after filling boundary conditions and possibly projecting)
    for (int lev = 0; lev <= finest_level; ++lev)
    {
        int nc = vars_new[lev][Vars::cons].nComp();

        MultiFab::Copy(vars_old[lev][Vars::cons],vars_new[lev][Vars::cons],0,0,nc,vars_new[lev][Vars::cons].nGrowVect());
        MultiFab::Copy(vars_old[lev][Vars::xvel],vars_new[lev][Vars::xvel],0,0, 1,vars_new[lev][Vars::xvel].nGrowVect());
        MultiFab::Copy(vars_old[lev][Vars::yvel],vars_new[lev][Vars::yvel],0,0, 1,vars_new[lev][Vars::yvel].nGrowVect());
        MultiFab::Copy(vars_old[lev][Vars::zvel],vars_new[lev][Vars::zvel],0,0, 1,vars_new[lev][Vars::zvel].nGrowVect());
    }

    // Compute the minimum dz in the domain at each level (to be used for setting the timestep)
    dz_min.resize(max_level+1);
    for (int lev = 0; lev <= finest_level; ++lev)
    {
        dz_min[lev] = geom[lev].CellSize(2);
        if ( SolverChoice::mesh_type != MeshType::ConstantDz ) {
            dz_min[lev] *= (*detJ_cc[lev]).min(0);
        }
    }


    // We don't need to recompute dt[lev] on restart because we read it in from the checkpoint file.
    if (restart_chkfile.empty()) {
        ComputeDt();
    }

    // Check the viscous limit
    DiffChoice dc = solverChoice.diffChoice;
    if (dc.molec_diff_type == MolecDiffType::Constant ||
        dc.molec_diff_type == MolecDiffType::ConstantAlpha) {
        // A lateral direction with one cell on the level 0 domain carries no diffusion
        Real delta = dz_min[finest_level];
        if (geom[0].Domain().length(0) > 1) { delta = std::min(delta, geom[finest_level].CellSize(0)); }
        if (geom[0].Domain().length(1) > 1) { delta = std::min(delta, geom[finest_level].CellSize(1)); }
        if (dc.dynamic_viscosity == 0) {
            Print() << "Note: Molecular diffusion specified but dynamic_viscosity has not been specified" << std::endl;
        } else {
            Real nu = dc.dynamic_viscosity / dc.rho0_trans;
            Real viscous_limit = two * delta*delta / nu;
            Print() << "smallest grid spacing at level " << finest_level << " = " << delta << std::endl;
            Print() << "dt at level " << finest_level << " = " << dt[finest_level] << std::endl;
            Print() << "Viscous CFL is " << dt[finest_level] / viscous_limit << std::endl;
            if (fixed_dt[finest_level] >= viscous_limit) {
                Warning("Specified fixed_dt is above the viscous limit");
            } else if (dt[finest_level] >= viscous_limit) {
                Warning("Adaptive dt based on convective CFL only is above the viscous limit");
            }
        }
    }

    // Fill ghost cells/faces
    for (int lev = 0; lev <= finest_level; ++lev)
    {
        if (lev > 0 && cf_width >= 0) {
            Construct_ERFFillPatchers(lev);
        }

        auto& lev_new = vars_new[lev];

        //
        // Fill boundary conditions -- not sure why we need this here
        //
        bool fillset = false;
        if (lev == 0) {
            FillPatchCrseLevel(lev, t_new[lev],
                      {&lev_new[Vars::cons],&lev_new[Vars::xvel],&lev_new[Vars::yvel],&lev_new[Vars::zvel]});
        } else {
            FillPatchFineLevel(lev, t_new[lev],
                      {&lev_new[Vars::cons],&lev_new[Vars::xvel],&lev_new[Vars::yvel],&lev_new[Vars::zvel]},
                      {&lev_new[Vars::cons],&rU_new[lev],&rV_new[lev],&rW_new[lev]},
                      fillset);
        }

        //
        // We do this here to make sure level (lev-1) boundary conditions are filled
        // before we interpolate to level (lev) ghost cells
        //
        if (lev < finest_level) {
            auto& lev_old = vars_old[lev];
            MultiFab::Copy(lev_old[Vars::cons],lev_new[Vars::cons],0,0,lev_old[Vars::cons].nComp(),lev_old[Vars::cons].nGrowVect());
            MultiFab::Copy(lev_old[Vars::xvel],lev_new[Vars::xvel],0,0,lev_old[Vars::xvel].nComp(),lev_old[Vars::xvel].nGrowVect());
            MultiFab::Copy(lev_old[Vars::yvel],lev_new[Vars::yvel],0,0,lev_old[Vars::yvel].nComp(),lev_old[Vars::yvel].nGrowVect());
            MultiFab::Copy(lev_old[Vars::zvel],lev_new[Vars::zvel],0,0,lev_old[Vars::zvel].nComp(),lev_old[Vars::zvel].nGrowVect());
        }

        //
        // We fill the ghost cell values of the base state in case it wasn't done in the initialization
        //
        base_state[lev].FillBoundary(geom[lev].periodicity());

        // For moving terrain only
        if (solverChoice.terrain_type == TerrainType::MovingFittedMesh) {
            MultiFab::Copy(base_state_new[lev],base_state[lev],0,0,BaseState::num_comps,base_state[lev].nGrowVect());
            base_state_new[lev].FillBoundary(geom[lev].periodicity());
        }

    }

    // If lev > 0, we need to fill bc's by interpolation from coarser grid
    for (int lev = 1; lev <= finest_level; ++lev)
    {
        Interp2DArrays(lev,ba2d[lev],dmap[lev]);
        // A level without a file of its own takes the wrfinput land and soil fields of
        // level lev-1; nothing changes for a level that already holds them on these grids
        wrf_surface_fields.remake(lev, ba2d[lev], dmap[lev], geom[lev].periodicity(),
                                  refRatio(lev-1), !has_own_init_file(lev), verbose);
    } // lev

    // With erf.radiation.seb_albedo_from_file or seb_emissivity_from_file: the two-stream
    // model's albedo and emissivity take the wrfinput maps before the first sweep. Here,
    // where every level holds its fields: from its file, the level below or the checkpoint.
    for (int lev = 0; lev <= finest_level; ++lev) { init_seb_surface_maps(lev); }

    // With erf.radiation.seb_soil_type_from_file or seb_vegetation_type_from_file: check
    // that every land column holds a category of the tables, and report them.
    for (int lev = 0; lev <= finest_level; ++lev) { init_seb_type_maps(lev); }

    // Create wall distance field for RANS model
    for (int lev = 0; lev <= finest_level; lev++) {
        make_wall_dist(lev);
    }

#ifdef ERF_USE_FIRE
    // The fire coupling is initialized after the surface layers are built (so its
    // own prerequisite checks run there). An engine that reads the surface layer
    // (FireEngine::needs_surface_layer, the default) needs one at the bottom, so
    // stop here, with the inputs to set, instead of in the coupler's checks.
    if (m_fire_coupler && m_fire_coupler->engine().needs_surface_layer() &&
        phys_bc_type[Orientation(Direction::z,Orientation::low)] != ERF_BC::surface_layer) {
        Abort(std::string("[FIRE] The fire engine ") + m_fire_coupler->engine().name()
              + " requires a surface layer at the bottom boundary: "
              "set zlo.type = \"surface_layer\" with erf.most.z0 and a diffusion choice "
              "other than None (erf.molec_diff_type, erf.les_type, RANS or PBL)");
    }
#endif

    if (solverChoice.lsm_type != LandSurfaceType::None ||
        solverChoice.urban_type != UrbanType::None) {
        m_SurfaceModel = std::make_unique<SurfaceModel>(finest_level+1, grids, geom, dmap, solverChoice, lmask_lev);
        for (int lev = 0; lev <= finest_level; ++lev) {
            m_SurfaceModel->initialize_for_level(lev, grids[lev], geom[lev], dmap[lev], lmask_lev[lev], domain_bcs_type, refRatio());
        }
        if (solverChoice.lsm_type != LandSurfaceType::None) {
            for (int lev = 0; lev <= finest_level; ++lev) {
                m_SurfaceModel->set_model_data(lev, lsm_data[lev], lsm_data_name, SurfaceModelType::LAND);
                m_SurfaceModel->set_model_fluxes(lev, lsm_flux[lev], lsm_flux_name, SurfaceModelType::LAND);
            }

            const int flux_offset = lsm_data[0].size();
            const std::string tsurf_name = solverChoice.lsm_type == LandSurfaceType::SLM ? "tsurf" : "t_sfc";
            m_SurfaceModel->set_model_fields(SurfaceModelType::LAND, amrex::Vector<int>{flux_offset + lsm.Get_FluxIdx(0, "tau13"),
                                                                                        flux_offset + lsm.Get_FluxIdx(0, "tau23"),
                                                                                        flux_offset + lsm.Get_FluxIdx(0, "t_flux"),
                                                                                        flux_offset + lsm.Get_FluxIdx(0, "q_flux"),
                                                                                        lsm.Get_DataIdx(0, tsurf_name)}, true);

        }

        if (solverChoice.urban_type != UrbanType::None) {
            for (int lev = 0; lev <= finest_level; ++lev) {
                if (solverChoice.urban_enabled_lev[lev] == 0) {
                    continue;
                }
                m_SurfaceModel->set_model_data(lev, urban_data[lev], urban_data_name, SurfaceModelType::URBAN);
            }
        }

        if (phys_bc_type[Orientation::zlo()] == ERF_BC::surface_layer) {
            m_SurfaceModel->request_surface_layer_outputs();
        }

        if (solverChoice.lsm_type == LandSurfaceType::SLM) {
            m_SurfaceModel->register_radiation_input("tskin", {lsm.Get_DataIdx(0, "tsurf"), -1});
            m_SurfaceModel->register_radiation_input("emiss", {lsm.Get_DataIdx(0, "emis_sfc"), -1});
            m_SurfaceModel->register_radiation_input("albedo_vis", {lsm.Get_DataIdx(0, "alb_vis_sfc"), -1});
            m_SurfaceModel->register_radiation_input("albedo_nir", {lsm.Get_DataIdx(0, "alb_nir_sfc"), -1});
            m_SurfaceModel->register_radiation_input("albedo_vis_diff", {lsm.Get_DataIdx(0, "alb_vis_sfc_diff"), -1});
            m_SurfaceModel->register_radiation_input("albedo_nir_diff", {lsm.Get_DataIdx(0, "alb_nir_sfc_diff"), -1});
            if (solverChoice.rad_feeds_lsm()) {
                const amrex::Vector<std::string> rad_output_names = {
                    "cos_zenith_angle", "sw_flux_dn", "sw_flux_dn_dir_vis",
                    "sw_flux_dn_dir_nir", "sw_flux_dn_dif_vis", "sw_flux_dn_dif_nir",
                    "lw_flux_dn"};
                const auto& slm_output_map = lsm.get_model_lev<SLM>(0)->get_rad_output_map();
                for (const auto& output_name : rad_output_names) {
                    const auto output_it = slm_output_map.find(output_name);
                    if (output_it != slm_output_map.end() && !output_it->second.empty()) {
                        m_SurfaceModel->register_radiation_output(
                            output_name, {lsm.Get_DataIdx(0, output_it->second), -1});
                    }
                }
            }
        } else if (solverChoice.lsm_type != LandSurfaceType::None) {
            const amrex::Vector<std::pair<std::string, std::string>> rad_inputs = {
                {"tskin", "t_sfc"}, {"emiss", "sfc_emis"},
                {"albedo_vis", "sfc_alb_dir_vis"}, {"albedo_nir", "sfc_alb_dir_nir"},
                {"albedo_vis_diff", "sfc_alb_dif_vis"}, {"albedo_nir_diff", "sfc_alb_dif_nir"}};
            for (const auto& input : rad_inputs) {
                const int idx = lsm.Get_DataIdx(0, input.second);
                if (idx >= 0) { m_SurfaceModel->register_radiation_input(input.first, {idx, -1}); }
            }
            if (solverChoice.rad_feeds_lsm()) {
                // RRTMGP writes all seven. The two-stream model is broadband and writes
                // the three Noah-MP integrates on (TwoStreamRadiation::write_land_forcing);
                // registering the spectral split as well would publish outputs that nothing
                // ever fills.
                const amrex::Vector<std::string> rad_output_names =
                    (solverChoice.rad_type == RadiationType::TwoStream)
                    ? amrex::Vector<std::string>{"cos_zenith_angle", "sw_flux_dn", "lw_flux_dn"}
                    : amrex::Vector<std::string>{
                          "cos_zenith_angle", "sw_flux_dn", "sw_flux_dn_dir_vis",
                          "sw_flux_dn_dir_nir", "sw_flux_dn_dif_vis", "sw_flux_dn_dif_nir",
                          "lw_flux_dn"};
                for (const auto& output_name : rad_output_names) {
                    const int idx = lsm.Get_DataIdx(0, output_name);
                    if (idx >= 0) { m_SurfaceModel->register_radiation_output(output_name, {idx, -1}); }
                }
            }
        }

        // Populate weighted outputs after all active surface models are registered.
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (solverChoice.lsm_type == LandSurfaceType::None &&
                (solverChoice.urban_type == UrbanType::None ||
                 solverChoice.urban_enabled_lev[lev] == 0)) {
                continue;
            }
            m_SurfaceModel->calculate_weight_average(lev, urb_frac_lev[lev][0].get());
        }

        // Define surface value mapping between SLM and BEM_BEP
        if (solverChoice.lsm_type == LandSurfaceType::SLM) {
            amrex::Vector<amrex::MultiFab*> olen_ptrs_slm(finest_level+1);
            amrex::Vector<amrex::MultiFab*> olen_ptrs_urb(finest_level+1);
            for (int lev = 0; lev <= finest_level; ++lev) {
                olen_ptrs_slm[lev] = lsm_flux[lev][lsm.Get_FluxIdx(lev, "olen")];
                olen_ptrs_urb[lev] = nullptr;
            }
            /*
            if (solverChoice.urban_type == UrbanType::BEM_BEP) {
                m_SurfaceModel->register_field_map("tskin", {lsm.Get_DataIdx(0, "tsurf"), UrbanVar_BEP::tsk});
                m_SurfaceModel->register_field_map("emiss", {lsm.Get_DataIdx(0, "emis_sfc"), UrbanVar_BEP::emiss});
                m_SurfaceModel->register_field_map("albedo_vis", {lsm.Get_DataIdx(0, "alb_vis_sfc"), -1});
                m_SurfaceModel->register_field_map("albedo_nir", {lsm.Get_DataIdx(0, "alb_nir_sfc"), -1});
                m_SurfaceModel->register_field_map("albedo_vis_diff", {lsm.Get_DataIdx(0, "alb_vis_sfc_diff"), -1});
                m_SurfaceModel->register_field_map("albedo_nir_diff", {lsm.Get_DataIdx(0, "alb_nir_sfc_diff"), -1});
                m_SurfaceModel->register_field_map("ustar", {lsm.Get_DataIdx(0, "ustar"), UrbanVar_BEP::ustar}, true);
                m_SurfaceModel->register_field_map("tstar", {lsm.Get_DataIdx(0, "tstar"), -1}, true);
                m_SurfaceModel->register_field_map("qstar", {lsm.Get_DataIdx(0, "qstar"), -1}, true);
                m_SurfaceModel->register_field_map("olen", olen_ptrs_slm, olen_ptrs_urb, true);
            } else {
            */
            // Flux-based models do not consume these MOST mappings.  Keep them
            // registered for regridding and the non-flux path; their storage remains
            // lazy until a consumer activates them.
            m_SurfaceModel->register_field_map("ustar", {lsm.Get_DataIdx(0, "ustar"), -1}, true);
            m_SurfaceModel->register_field_map("tstar", {lsm.Get_DataIdx(0, "tstar"), -1}, true);
            m_SurfaceModel->register_field_map("qstar", {lsm.Get_DataIdx(0, "qstar"), -1}, true);
            m_SurfaceModel->register_field_map("olen", olen_ptrs_slm, olen_ptrs_urb, true);
            if (!m_SurfaceModel->are_fluxes()) {
                m_SurfaceModel->activate_all_field_maps();
            }
            //}
            for (int lev = 0; lev <= finest_level; ++lev) {
                // Seed olen to > 0 so that a surface model which exports u*/t*/q* directly
                // (rather than fluxes) does not hand the PBL a weight-averaged olen of 0 on the
                // first MOST compute_fluxes call, before the urban fraction has been set.
                //
                // NOTE: every model registered today calls set_model_fields with use_fluxes =
                // true, so are_fluxes() is always true and the block in
                // SurfaceLayer::update_fluxes that reads these "ustar"/"tstar"/"qstar"/"olen"
                // maps never runs.  This setVal, and the four register_field_map calls above,
                // therefore have no effect on any current configuration; they are kept for the
                // non-flux path.  The intended wiring needs confirming before that path is used.
                if (!m_SurfaceModel->are_fluxes()) {
                    m_SurfaceModel->get_field("olen", lev)->setVal(1.0E3);
                }
            }
        }

        if (restart_chkfile != "") {
            // Update surface fields if needed (and available)
            const std::string surface_model_header = restart_chkfile + "/SurfaceModel_Header";
            if (erf_checkpoint::file_exists_on_io(surface_model_header)) {
                m_SurfaceModel->ReadCheckpoint(restart_chkfile);
            } else {
                amrex::Warning("Checkpoint has no SurfaceModel state; rebuilding it from LSM fields");
            }
            for (int lev = 0; lev <= finest_level; ++lev) {
                m_SurfaceModel->calculate_weight_average(lev, urb_frac_lev[lev][0].get());
            }
        }
    }

    // Configure SurfaceLayer params if used
    // NOTE: we must set up the MOST routine after calling FillPatch
    //       in order to have lateral ghost cells filled (MOST + terrain interp).
    bool updated_prim = false;
    // Count owners for parser prefixes; record physical SurfaceLayer faces separately.
    int n_faces = 0;
    amrex::GpuArray<int, AMREX_SPACEDIM*2> surface_layer_faces{};
    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
        if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) { n_faces += 1; }
        if (phys_bc_type[ori] == ERF_BC::surface_layer) {
            surface_layer_faces[static_cast<int>(ori)] = 1;
        }
    }

    // With multiple surface-layer faces, face-qualified prefixes are normally
    // required.  Preserve the historical unqualified zlo inputs when a user adds
    // another surface-layer face.  What the user actually wrote is read from the
    // snapshot taken in ReadParameters; see has_surface_layer_inputs for why the
    // live ParmParse table cannot be asked this question here.
    bool use_legacy_zlo_prefix = false;
    if (n_faces > 1 &&
        ((phys_bc_type[Orientation::zlo()] == ERF_BC::surface_layer) || use_eb_surface_layer())) {
        const bool has_legacy_inputs = has_surface_layer_inputs(pp_prefix);
        const bool has_zlo_inputs = has_surface_layer_inputs(
            pp_prefix + "." + BoundaryFaceName[Orientation::zlo()]);

        if (has_legacy_inputs && has_zlo_inputs) {
            Abort("Both legacy unqualified and zlo-qualified surface-layer inputs "
                  "are present. Use only erf.zlo.most.* and/or "
                  "erf.zlo.surface_layer.* when multiple surface-layer faces "
                  "are enabled.");
        }

        if (has_legacy_inputs) {
            use_legacy_zlo_prefix = true;
            Warning("Multiple surface-layer faces are enabled while using legacy "
                    "unqualified surface-layer inputs. Applying erf.most.* and "
                    "erf.surface_layer.* to zlo; migrate them to erf.zlo.most.* "
                    "and erf.zlo.surface_layer.*.");
        }
    }

    bool any_surface_layer = false;
    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
        if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
            any_surface_layer = true;
            bool has_diff = ( (solverChoice.diffChoice.molec_diff_type != MolecDiffType::None) ||
                              (solverChoice.turbChoice[0].les_type  != LESType::None)          ||
                              (solverChoice.turbChoice[0].rans_type != RANSType::None)         ||
                              (solverChoice.turbChoice[0].pbl_type  != PBLType::None) );
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(has_diff,
                "A surface_layer boundary applies its fluxes through the diffusion operator, so it "
                "needs a diffusive closure: set erf.molec_diff_type, erf.les_type, erf.rans_type "
                "or erf.pbl_type.");

            bool rotate = solverChoice.use_rotate_surface_flux;
            if (rotate) {
                Print() << "Using surface layer model with stress rotations" << std::endl;
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ori.coordDir() == 2 && ori.faceDir() == Orientation::Side::low,
                                                 "Surface layer with stress rotations can only be enabled for the bottom z face");
            }

            //
            // This constructor will make the SurfaceLayer object but not allocate the arrays at each level.
            //
            // Build vector of eb pointers for all levels
            amrex::Vector<const eb_*> eb_ptrs;
            eb_ptrs.resize(max_level + 1, nullptr);
            if (solverChoice.terrain_type == TerrainType::EB) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ori.coordDir() == 2 && ori.faceDir() == Orientation::Side::low,
                                                 "Surface layer with EB can only be enabled for the bottom z face");
                for (int lev = 0; lev <= max_level; lev++) {
                    eb_ptrs[lev] = eb[lev] ? eb[lev].get() : nullptr;
                }
            }

            // Keep the historical unqualified prefix for a single zlo face,
            // and for multiple faces when legacy zlo inputs were detected.
            std::string face_pp_prefix(pp_prefix + "." + BoundaryFaceName[ori]);
            if ((n_faces == 1 || use_legacy_zlo_prefix) &&
                static_cast<int>(ori) == Orientation::zlo()) {
                face_pp_prefix = pp_prefix;
            }
            if (static_cast<int>(ori) == Orientation::zlo() &&
                solverChoice.perturbation_auto && solverChoice.any_perturbation()) {
                // Supply a diagnostic for PBL or LES ancestors using the selected bottom
                // face's namespace. Preserve an explicit choice (including "none").
                ParmParse pp_face(face_pp_prefix);
                if (!pp_face.contains("most.pblh_calc")) {
                    pp_face.add("most.pblh_calc", std::string("MYNN25"));
                }
            }
            m_SurfaceLayer[ori] = std::make_unique<SurfaceLayer>(ori, geom, rotate, face_pp_prefix, Qv_prim,
                                                                 z_phys_nd,
                                                                 zlevels_stag,
                                                                 solverChoice.mesh_type,
                                                                 solverChoice.terrain_type,
                                                                 solverChoice.turbChoice[finest_level],
                                                                 solverChoice.rdOcp,
#ifdef ERF_USE_NETCDF
                                                                 start_low_time, final_low_time, low_time_interval,
#else
                                                                 zero, zero, zero,
#endif
                                                                 eb_ptrs,
                                                                 (static_cast<int>(ori) == Orientation::zlo())
                                                                     ? m_SurfaceModel.get() : nullptr,
                                                                 solverChoice.buildings_type == BuildingsType::ImmersedForcing);
            m_SurfaceLayer[ori]->set_surface_layer_faces(surface_layer_faces);
            // The two-stream balance's land roughness (Noah-MP's tables), where erf.most.z0
            // is not given; before the levels below take z0. seb_land_roughness is -1 when
            // it is not derived, and positive when it is (RadChoice::init_params).
            if (static_cast<int>(ori) == Orientation::zlo() &&
                solverChoice.radChoice.seb_radiation_selected() &&
                solverChoice.radChoice.seb_land_roughness > 0.0) {
                const Real z0 = solverChoice.radChoice.seb_land_roughness;
                const bool taken = m_SurfaceLayer[ori]->set_default_roughness(z0);
                Print() << "NOTE: the zlo surface layer's "
                        << (!m_SurfaceLayer[ori]->land_roughness_from_map()
                            ? "land roughness is "
                            : m_SurfaceLayer[ori]->sea_roughness_is_constant()
                            ? "one roughness (that of the water columns, with "
                              "erf.most.roughness_type_sea = constant; the land columns take "
                              "erf.most.roughness_type_land = vegetation_table) is "
                            : "one roughness (the starting value of the water columns, whose "
                              "roughness follows erf.most.roughness_type_sea; the land columns "
                              "take erf.most.roughness_type_land = vegetation_table) is ")
                        << m_SurfaceLayer[ori]->roughness() << " m"
                        << (taken ? ", from Noah-MP's tables for the surface energy balance's "
                                    "soil and vegetation"
                                  : " as given (erf.most.z0); Noah-MP's tables for the surface "
                                    "energy balance's soil and vegetation give " + std::to_string(z0))
                        << ".\n";
            }
            m_SurfaceLayer[ori]->set_coupled_sst_active(solverChoice.use_coupled_sst &&
                                                        static_cast<int>(ori) == Orientation::zlo());
            m_SurfaceLayer[ori]->set_coupled_current_active(solverChoice.use_coupled_currents &&
                                                            static_cast<int>(ori) == Orientation::zlo());

            // This call will allocate the arrays at each level. If we regrid later, either changing
            // the number of levels or just the grids at each existing level, we will call an update routine
            // to redefine the internal arrays in m_SurfaceLayer.
            for (int lev = 0; lev <= finest_level; lev++)
            {
                apply_custom_binary_surface_data(lev, true);
                Vector<MultiFab*> mfv_old = {&vars_old[lev][Vars::cons], &vars_old[lev][Vars::xvel],
                                             &vars_old[lev][Vars::yvel], &vars_old[lev][Vars::zvel]};
                m_SurfaceLayer[ori]->make_SurfaceLayer_at_level(lev,finest_level+1,
                                                                mfv_old, Theta_prim[lev], Qv_prim[lev],
                                                                Qr_prim[lev], z_phys_nd[lev],
                                                                Hwave[lev].get(),Lwave[lev].get(),eddyDiffs_lev[lev].get(),
                                                                lsm_data[lev], lsm_data_name, lsm_flux[lev], lsm_flux_name,
                                                                sst_lev[lev], tsk_lev[lev], lmask_lev[lev], &mapfac[lev]);
            }

            // The land roughness of each column from its land-use category
            // (erf.most.roughness_type_land = vegetation_table), before the first fluxes
            // below use z0.
            if (static_cast<int>(ori) == Orientation::zlo()) {
                for (int lev = 0; lev <= finest_level; ++lev) { init_seb_roughness_map(lev); }
            }

            // The custom and rico flux types prescribe u*, T* and q* directly: these are
            // not MOST scales and no Obukhov length is computed, so olen keeps its initial
            // bogus value. PBL schemes that build near-surface gradients from u* and L
            // assume MOST consistency, so they cannot be used with these types.
            // Note: this check must come after make_SurfaceLayer_at_level(), which is where
            // most.use_sfc_fluxes promotes flux_type to CUSTOM.
            if (m_SurfaceLayer[ori]->flux_type == SurfaceLayer::FluxCalcType::CUSTOM ||
                m_SurfaceLayer[ori]->flux_type == SurfaceLayer::FluxCalcType::RICO) {
                for (const auto& tc : solverChoice.turbChoice) {
                    if (tc.pbl_type != PBLType::None && !tc.uses_shoc_family()) {
                        Abort("erf.pbl_type = " + std::string(amrex::getEnumNameString(tc.pbl_type)) +
                              " requires a MOST-consistent u* and Obukhov length;"
                              " it cannot be combined with surface_layer.flux_type = custom or rico"
                              " (note that most.use_sfc_fluxes selects the custom flux type)");
                    }
                }
            }

            // The surface layer computes the MYNN25 PBL height itself, but the MYNNEDMF, YSU
            // and MRF heights come from those PBL schemes (set_pblh). With any other
            // erf.pbl_type the PBL height would keep its initial bogus_large_value, which the
            // w* correction turns into a velocity scale of ~1e50.
            const auto pblh_type = m_SurfaceLayer[ori]->pblh_type;
            if (pblh_type == SurfaceLayer::PBLHeightCalcType::MYNNEDMF ||
                pblh_type == SurfaceLayer::PBLHeightCalcType::YSU ||
                pblh_type == SurfaceLayer::PBLHeightCalcType::MRF) {
                const PBLType needed = (pblh_type == SurfaceLayer::PBLHeightCalcType::MYNNEDMF)
                                     ? PBLType::MYNNEDMF
                                     : (pblh_type == SurfaceLayer::PBLHeightCalcType::YSU)
                                     ? PBLType::YSU : PBLType::MRF;
                for (const auto& tc : solverChoice.turbChoice) {
                    if (tc.pbl_type != needed) {
                        Abort("erf.most.pblh_calc = " + std::string(amrex::getEnumNameString(needed)) +
                              " takes its PBL height from erf.pbl_type = " +
                              std::string(amrex::getEnumNameString(needed)) +
                              ", but erf.pbl_type = " + std::string(amrex::getEnumNameString(tc.pbl_type)));
                    }
                }
            }

            // If initializing from an input_sounding, make sure the surface layer
            // is using the same surface conditions
            // Note: do this only if using a single face on zlo, otherwise this will overwrite user specified wall values
            if (n_faces == 1 && static_cast<int>(ori) == Orientation::zlo()) {
                if (solverChoice.init_type == InitType::Input_Sounding) {
                    const Real theta0 = input_sounding_data.theta_ref_inp_sound;
                    const Real qv0    = input_sounding_data.qv_ref_inp_sound;
                    for (int lev = 0; lev <= finest_level; lev++) {
                        m_SurfaceLayer[ori]->set_t_surf(lev, theta0);
                        m_SurfaceLayer[ori]->set_q_surf(lev, qv0);
                    }
                }
            }

            // We now configure ABLMost params here so that we can print the averages at t=0
            // Note we don't fill ghost cells here because this is just for diagnostics
            for (int lev = 0; lev <= finest_level; ++lev)
            {
                IntVect ng = Theta_prim[lev]->nGrowVect();

                if (!updated_prim) {
                    // This only needs to be done once (Theta,Qv_prim,Qr_prim should only be calculated once and reused for other faces)
                    MultiFab::Copy(  *Theta_prim[lev], vars_new[lev][Vars::cons], RhoTheta_comp, 0, 1, ng);
                    MultiFab::Divide(*Theta_prim[lev], vars_new[lev][Vars::cons],      Rho_comp, 0, 1, ng);

                    if (solverChoice.moisture_type != MoistureType::None) {
                        ng = Qv_prim[lev]->nGrowVect();

                        MultiFab::Copy(  *Qv_prim[lev], vars_new[lev][Vars::cons], RhoQ1_comp, 0, 1, ng);
                        MultiFab::Divide(*Qv_prim[lev], vars_new[lev][Vars::cons],   Rho_comp, 0, 1, ng);

                        int rhoqr_comp = solverChoice.moisture_indices.qr;
                        if (rhoqr_comp > -1) {
                            MultiFab::Copy(  *Qr_prim[lev], vars_new[lev][Vars::cons], rhoqr_comp, 0, 1, ng);
                            MultiFab::Divide(*Qr_prim[lev], vars_new[lev][Vars::cons],   Rho_comp, 0, 1, ng);
                        } else {
                            Qr_prim[lev]->setVal(0.0);
                        }
                    }
                }
                m_SurfaceLayer[ori]->update_mac_ptrs(lev, vars_new, Theta_prim, Qv_prim, Qr_prim);

                if (restart_chkfile == "") {
                    // Only do this if starting from scratch; if restarting, then
                    // we don't want to call update_fluxes multiple times because
                    // it will change u* and theta* from their previous values
                    m_SurfaceLayer[ori]->update_pblh(lev, vars_new, z_phys_cc[lev].get(),
                                                     solverChoice.moisture_indices);
#ifdef ERF_USE_NETCDF
                    double elapsed_time_since_start_low = t_new[lev] + (start_time - start_low_time);
#else
                    double elapsed_time_since_start_low = t_new[lev] + start_time;
#endif
                    if (static_cast<int>(ori) == Orientation::zlo()) {
                        // No force-restore update follows these fluxes: Advance forms them again
                        set_surface_layer_skin(lev, Real(0.0));
                        set_surface_layer_snow_roughness(lev);
                    }
                    m_SurfaceLayer[ori]->update_fluxes(lev, t_new[lev], elapsed_time_since_start_low,
                                                       vars_new[lev][Vars::cons],
                                                       z_phys_nd[lev],
                                                       walldist[lev]);

                    if (ori.coordDir() == 2 && ori.faceDir() == Orientation::Side::low) {
                        // Initialize tke(x,y,z) as a function of u*(x,y)
                        if (solverChoice.turbChoice[lev].init_tke_from_ustar) {
                            Real tkefac = one;
                            if (solverChoice.turbChoice[lev].pbl_type == PBLType::MYNN25 ||
                                solverChoice.turbChoice[lev].pbl_type == PBLType::MYNNEDMF)
                            {
                                // https://github.com/NCAR/MYNN-EDMF/blob/90f36c25259ec1960b24325f5b29ac7c5adeac73/module_bl_mynnedmf.F90#L1325-L1333
                                // WRF mym_initialize: qke(kts) = 1.5*ust^2*(b1*pmz)^(2/3); ERF carries TKE = qke/2
                                const Real B1 = solverChoice.turbChoice[lev].pbl_mynn.B1;
                                tkefac = myhalf * Real(1.5) * std::pow(B1, two/three);
                            }
                            m_SurfaceLayer[ori]->init_tke_from_ustar(lev, vars_new[lev][Vars::cons], z_phys_nd[lev], tkefac);
                        }
                    }
                }
            }
            updated_prim = true;
        } else {
            m_SurfaceLayer[ori] = nullptr;
        }
    } // SurfaceLayer owners

    // most.surface_current is read only by a z-low surface layer, under the prefix that face
    // takes its inputs from; anywhere else it would be silently ignored
    {
        const SurfaceLayer* zlo_layer = m_SurfaceLayer[Orientation::zlo()].get();
        const std::string zlo_prefix = (n_faces == 1 || use_legacy_zlo_prefix)
            ? pp_prefix : pp_prefix + "." + BoundaryFaceName[Orientation::zlo()];
        const std::string zlo_key = zlo_prefix + ".most.surface_current";
        // Only keys under ERF's own prefix: another code in the same run (a coupled ocean
        // model, say) may have a key of the same ending. AMReX's
        // amrex.abort_on_unused_inputs catches unused keys in general; this one is checked
        // here because, misplaced, it would silently change the physics.
        const std::string suffix(".most.surface_current");
        const std::string erf_prefix = pp_prefix + ".";
        for (const auto& key : user_specified_inputs) {
            if (key.size() < suffix.size() ||
                key.compare(key.size() - suffix.size(), suffix.size(), suffix) != 0 ||
                key.compare(0, erf_prefix.size(), erf_prefix) != 0) {
                continue;
            }
            if (!zlo_layer) {
                Abort(key + " is read only by a surface_layer boundary at zlo, and zlo is "
                      "not one: set zlo.type = \"surface_layer\".");
            }
            if (key != zlo_key) {
                Abort(key + " is not read: the surface current applies only to the zlo "
                      "surface layer, which reads it as " + zlo_key + ".");
            }
        }

        // The coupled current has the same reader, and arrives only once coupling starts
        if (solverChoice.use_coupled_currents) {
            if (!zlo_layer) {
                Abort("erf.use_coupled_currents is read only by a surface_layer boundary at "
                      "zlo, and zlo is not one: set zlo.type = \"surface_layer\".");
            }
            if (max_level > 0) {
                Print() << "WARNING: the coupled surface current is applied on level 0 only; "
                        << "the surface of the refined levels is at rest." << std::endl;
            }
        }
    }

    // A land-surface model hands its fluxes to the atmosphere only through the surface
    // layer (make_SurfaceLayer_at_level is the one consumer of lsm_flux). Without a
    // surface_layer boundary the land model still runs and still computes fluxes, but
    // nothing applies them: the atmosphere never sees the land surface.
    if (solverChoice.lsm_type != LandSurfaceType::None && !any_surface_layer) {
        amrex::Print() << "WARNING: erf.land_surface_model = "
                       << amrex::getEnumNameString(solverChoice.lsm_type)
                       << " but no boundary is a surface_layer. The land model's heat, "
                          "moisture and momentum fluxes reach the atmosphere only through "
                          "the surface layer, so they will not be applied; set "
                          "zlo.type = \"surface_layer\".\n";
    }

    if (!restart_chkfile.empty()) {
        // All active faces now exist, so restore every surface-layer field once.
        ReadCheckpointFileSurfaceLayer();
    }

    // A checkpoint's z0 replaces the map set when the surface layers were made: set it
    // again over land (the same values unless the categories, the table or
    // erf.radiation.seb_vegetation_fraction changed). Then the roughness with snow, from
    // the checkpoint's snow (erf.radiation.seb_snow_roughness), so that z0 is the same
    // before the first step as in the run that wrote the checkpoint; without the switch,
    // the snow-free roughness in place of a blend the checkpoint may hold.
    if (!restart_chkfile.empty()) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            apply_seb_roughness_map(lev);
            set_surface_layer_snow_roughness(lev, true);
        }
    }

    // Initialize the fire coupling and its engine once every surface layer
    // exists (on a restart, after their fields are restored), on the level the
    // fire grid refines: erf.fire.anchor_level, the finest level when unset
    // (level 0 on a single-level run). This runs on a clean start and on a
    // restart alike: on a restart the fields are allocated and set up from the
    // inputs here, then overwritten from the checkpoint by
    // FireCoupler::read_checkpoint() (the engine's state, then the lagged fluxes).
#ifdef ERF_USE_FIRE
    // z_phys_nd is allocated on every level, flat terrain included.
    if (m_fire_coupler) {
        const int fire_lev = fire_anchor_level(m_fire_coupler->params().anchor_level, finest_level);
        m_fire_coupler->initialize(*this, fire_lev, m_SurfaceLayer[Orientation::zlo()].get(), z_phys_nd[fire_lev].get());
        // The fields' time: the start, or the time of the checkpoint on a restart
        m_fire_coupler->set_fields_time(t_new[fire_lev]);
        // An engine that takes the rain per column needs the microphysics
        // accumulators of the fire grid's level, which exist now that every
        // level is built.
        if (m_fire_coupler->engine().wants_surface_precip()) {
            verify_fire_precip_source(m_fire_coupler->engine().name(),
                                      micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(fire_lev)
                                            : SurfacePrecipAccumulationSources{});
        }
        // The engine's own start-up once the run's end is known. max_step counts
        // level-0 steps, and the fire takes one step per step of its own level, or of the
        // one above it with erf.fire.advance_with_finer_level.
        int fire_steps_per_coarse_step = 1;
        for (int l = 1; l <= m_fire_coupler->step_level(max_level); ++l) { fire_steps_per_coarse_step *= nsubsteps[l]; }
        // stop_time is on the absolute clock (it includes start_time, an epoch time with
        // start_datetime); the engine counts elapsed time, so give it the run's length
        const amrex::Real fire_stop = (stop_time < std::numeric_limits<double>::max())
                                    ? static_cast<amrex::Real>(stop_time - start_time)
                                    : std::numeric_limits<amrex::Real>::max();
        m_fire_coupler->engine().start_run(fire_stop, max_step, fire_steps_per_coarse_step);

        if (restart_chkfile != "") {
            // the engine's state, then the coupling's lagged fluxes
            m_fire_coupler->read_checkpoint(restart_chkfile, max_level, istep[m_fire_coupler->step_level(finest_level)]);
        }
    }
#endif

    // The flood coupling, built once on the level it refines (the finest level
    // by default), on a clean start and on a restart alike. On a restart the
    // microphysics accumulators are already restored (restart() runs first), so
    // the precipitation reference is the checkpoint's accumulation.
#ifdef ERF_USE_FLOOD
    if (m_flood_coupler) {
        const int flood_lev = flood_anchor_level(m_flood_coupler->params().anchor_level, finest_level);
        m_flood_coupler->initialize(*this, flood_lev, z_phys_nd[flood_lev].get());
        m_flood_coupler->set_fields_time(t_new[flood_lev]);
        if (m_flood_coupler->engine().wants_surface_precip()) {
            const SurfacePrecipAccumulationSources sources =
                micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(flood_lev)
                      : SurfacePrecipAccumulationSources{};
            verify_flood_precip_source(m_flood_coupler->engine().name(), sources);
            m_flood_coupler->set_precip_reference(sources);
        }
        // max_step counts level-0 steps; the flood takes one step per step of its level
        int flood_steps_per_coarse_step = 1;
        for (int l = 1; l <= flood_lev; ++l) { flood_steps_per_coarse_step *= nsubsteps[l]; }
        // the engine counts elapsed time, so give it the run's length
        const amrex::Real flood_stop = (stop_time < std::numeric_limits<double>::max())
                                     ? static_cast<amrex::Real>(stop_time - start_time)
                                     : std::numeric_limits<amrex::Real>::max();
        m_flood_coupler->engine().start_run(flood_stop, max_step, flood_steps_per_coarse_step);

        if (restart_chkfile != "") {
            m_flood_coupler->read_checkpoint(restart_chkfile, istep[flood_lev]);
        }
    }
#endif

    // The force-restore hydrology's rain comes from the microphysics' surface precipitation
    // accumulators: a scheme without them would give no rain, silently.
    if (solverChoice.radChoice.seb_radiation_selected() &&
        solverChoice.radChoice.seb_precipitation_source == SEBPrecipitationSource::Microphysics) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (!micro || !surface_precip_has_any_source(micro->Get_Surface_Precip_Accumulation_Ptrs(lev))) {
                amrex::Abort("erf.radiation.seb_precipitation_source = microphysics needs a "
                             "microphysics scheme that accumulates surface precipitation "
                             "(erf.moisture_model = Kessler, SAM, Morrison, WSM6, WDM6, ...)");
            }
        }
    }
    // The hydrology acts on the two-stream force-restore state, which a land-surface model
    // that supplies the surface temperature (SLM, Noah-MP) leaves unused: stop here rather
    // than in the first step (TwoStreamRadiation::advance stops there too).
    if (solverChoice.radChoice.seb_radiation_selected() &&
        solverChoice.radChoice.seb_hydrology_enabled() &&
        (solverChoice.lsm_type == LandSurfaceType::SLM ||
         solverChoice.lsm_type == LandSurfaceType::NOAHMP)) {
        amrex::Abort("erf.radiation.seb_precipitation_source and seb_deep_prognostic_enable act "
                     "on the two-stream force-restore state, which erf.land_surface_model = SLM "
                     "or NOAHMP replaces; turn them off with a land-surface model");
    }
    // The same for C1 of the surface soil water: the balance whose soil water it sets does not
    // run. (A leaf area index that follows the date needs seb_vegetation_type, hence
    // seb_surface_layer_uses_skin, which check_seb_surface_layer refuses with such a model.)
    if (solverChoice.radChoice.seb_radiation_selected() &&
        solverChoice.radChoice.seb_moisture_c1_from_soil &&
        (solverChoice.lsm_type == LandSurfaceType::SLM ||
         solverChoice.lsm_type == LandSurfaceType::NOAHMP)) {
        amrex::Abort("erf.radiation.seb_moisture_c1_from_soil acts on the two-stream "
                     "force-restore balance, which erf.land_surface_model = SLM or NOAHMP "
                     "replaces; turn it off with a land-surface model");
    }

#ifdef ERF_USE_DUST
    // The dust model starts after the fire, which it may read; on a restart it
    // restores its own state, and on a fresh start the dust scalars start at zero
    initialize_dust_model();
#else
    {   // a dust deck on a build without the coupling would run as plain ERF, silently
        amrex::ParmParse pp("erf.dust"); bool want = false; pp.query("enable", want);
        if (want) { amrex::Abort("erf.dust.enable = true but this executable was built without the dust coupling"
                                 "; rebuild with it (CMake ERF_ENABLE_DUST=ON, GNU make USE_DUST=TRUE)"
                                 " and a dust model directory (CMake ERF_DUST_MODEL_DIRS, GNU make DUST_HOME)"); }
    }
#endif

    // Update micro vars and finish moisture model initializations before first plot file
    if (solverChoice.moisture_type != MoistureType::None) {
        const bool lagrangian =
            Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian;
        // Lagrangian initialization prepares attributes across the hierarchy
        // before ownership is established and any level starts phase relaxation.
        if (lagrangian) {
            for (int lev = 0; lev <= finest_level; ++lev) {
                const amrex::MultiFab* base = solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible ? &base_state[lev] : nullptr;
                micro->Update_Micro_Vars_Lev(lev, vars_new[lev][Vars::cons], base);
            }
        }
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (!lagrangian) {
                const amrex::MultiFab* base = solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible ? &base_state[lev] : nullptr;
                micro->Update_Micro_Vars_Lev(lev, vars_new[lev][Vars::cons], base);
            }
            micro->FinishInit(lev, vars_new[lev][Vars::cons], z_phys_nd);
        }

        // Lagrangian microphysics with AMR (TwoWay): the per-level init above
        // leaves the coarse moist state holding its own deposit rather than the
        // average of the fine one, and the regrid path (ERF_TimeStep.cpp) and
        // the plotfile path (BuildPlot3DScratch) both restrict it before they
        // use it.  Doing it here instead means initialization, not an output,
        // is what hands step 1 a coarse/fine consistent state -- so the initial
        // checkpoint records the same solution whether or not an initial
        // plotfile was written. The final particle diagnostic refresh below
        // repeats this restriction if it changes the coarse projection.
        //
        // Fresh starts only.  A restart has to hand step N+1 exactly the state
        // the checkpoint holds, which is the state the straight run carried at
        // step N; applying any extra transform here is what would make the two
        // legs differ.
        if (restart_chkfile.empty() &&
            solverChoice.coupling_type == CouplingType::TwoWay &&
            Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian &&
            finest_level >= 1) {
            micro->AverageDownMicroVars(finest_level);
            for (int flev = finest_level-1; flev >= 0; --flev) {
                AverageDownMoistStateTo(flev);
            }
        }
    }

    // The moisture tags follow the water vapor flux of a surface layer at zlo only
    if (moisture_tags) {
        bool other_surface_layer = false;
        for (OrientationIter oit; oit; ++oit) {
            if (oit() != Orientation(Direction::z, Orientation::low) && m_SurfaceLayer[oit()]) {
                other_surface_layer = true;
            }
        }
        moisture_tags->check_surface_layers(
            m_SurfaceLayer[Orientation(Direction::z, Orientation::low)] != nullptr, other_surface_layer);
        if (cloud_chamber_config.active) {
            Abort("erf.moisture_tags does not work with the cloud chamber's wall fluxes yet");
        }
    }

    // The moisture tags of a fresh start, once every level's water is final (a restart
    // reads them from the checkpoint)
    if (moisture_tags && restart_chkfile.empty()) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            moisture_tags->initialize(vars_new[lev][Vars::cons], geom[lev], geom[0],
                                      z_phys_cc[lev].get());
        }
    }

    // Update LSM with initial condition
    if (solverChoice.lsm_type != LandSurfaceType::None) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                lsm.get_model_lev<SLM>(lev)->set_dt(dt[lev]); // set SLM dt
            }
            lsm.set_LSM_latitude_input(lev, lat_m[lev].get());
            lsm.set_LSM_terrain_inputs(lev, tsk_lev, lmask_lev);
            lsm.Update_Lsm_Vars_Lev(lev, vars_new[lev][Vars::cons],
                                     vars_new[lev][Vars::xvel], vars_new[lev][Vars::yvel]);
        }
    }

    // Fill time averaged velocities before first plot file
    //
    // NOTE: only when starting from scratch.  On restart the running sum and its
    //       normalizer have just been read back in, and that sum already includes
    //       the state at the checkpoint time (ERF::Advance accumulates after each
    //       step).  Accumulating it again here would count that state twice, so a
    //       restarted run would not match the equivalent continuous run, and the
    //       bias would compound over a chain of restarts.
    if (solverChoice.time_avg_vel && restart_chkfile.empty()) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            Time_Avg_Vel_atCC(dt[lev], t_avg_cnt[lev], vel_t_avg[lev].get(),
                              vars_new[lev][Vars::xvel],
                              vars_new[lev][Vars::yvel],
                              vars_new[lev][Vars::zvel]);
        }
    }

    if (solverChoice.compute_mean_vars) {
        if (solverChoice.mean_vars_reset_mode == "time" &&
            static_cast<double>(t_new[0]) >=
            static_cast<double>(solverChoice.mean_vars_reset_time)) {
            if (mean_vars_time_reset_done == 0) {
                ResetIntervalMeans();
                mean_vars_time_reset_done = 1;
            }
        }
        // A restart restores the already accumulated window from the
        // checkpoint.  Sampling the restart state here would count that
        // instant twice; a fresh run still needs its initial sample for the
        // historical t=0 behavior.
        if (restart_chkfile.empty()) {
            for (int lev = 0; lev <= finest_level; ++lev) {
                Accumulate_Interval_Means(dt[lev], t_mean_cnt[lev], interval_means[lev].get(),
                                          vars_new[lev][Vars::xvel],
                                          vars_new[lev][Vars::yvel],
                                          vars_new[lev][Vars::zvel],
                                          vars_new[lev][Vars::cons]);
            }
        }
    }

#ifdef ERF_USE_PARTICLES
    // Redistribute particles so the container has valid data at all AMR levels
    // before the initial plotfile write
    if (finest_level > 0) {
        particleData.Redistribute(z_phys_nd);
        if (restart_chkfile.empty() && solverChoice.diffChoice.n_qstate_nonmoist > 0) {
            for (int lev = 0; lev <= finest_level; ++lev) {
                micro->Update_Diagnostic_State_Lev(lev, vars_new[lev][Vars::cons], *z_phys_nd[lev]);
            }
            // Composite deposition zeroes covered coarse cells. Restore their
            // fine averages before output or checkpointing can observe them.
            if (solverChoice.coupling_type == CouplingType::TwoWay &&
                Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
                micro->AverageDownMicroVars(finest_level);
                for (int flev = finest_level-1; flev >= 0; --flev) {
                    AverageDownMoistStateTo(flev);
                }
            }
        }
    }
#endif

    // Microphysics diagnostics of the initial state, once every level is initialized
    if (solverChoice.moisture_type != MoistureType::None) {
        micro->Diagnostics(istep[0], static_cast<Real>(t_new[0]), z_phys_nd, file_name_digits);
    }

    // Print max values of lateral gradients of base state pressure at level 0
    if (verbose > 0) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (lev == 0) {
                compute_max_pressure_gradient_diagnostic(lev);
                compute_max_buoyancy_gradp_diagnostic(lev);
            }
        }
    }

    // Every level's base state must be in hydrostatic balance; a regrid checks the levels it
    // makes or remakes again (ERF::rebuild_base_state).  A restart only warns: a checkpoint
    // written before refined levels' base states were rebuilt holds ones that are not.
    for (int lev = 0; lev <= finest_level; ++lev) {
        check_base_state_hse(lev, restart_chkfile.empty() ? "at initialization" : "on restart",
                             restart_chkfile.empty());
    }

    // check for additional plotting variables that are available after particle containers
    // are setup.
    const std::string& pv3d_1 = "plot_vars_1"  ; appendPlotVariables(pv3d_1,plot3d_var_names_1);
    const std::string& pv3d_2 = "plot_vars_2"  ; appendPlotVariables(pv3d_2,plot3d_var_names_2);
    const std::string& pv2d_1 = "plot2d_vars_1"; appendPlotVariables(pv2d_1,plot2d_var_names_1);
    const std::string& pv2d_2 = "plot2d_vars_2"; appendPlotVariables(pv2d_2,plot2d_var_names_2);

#ifdef ERF_USE_MOVING_BODIES
    // The structure model starts once the mesh and the initial (or restart) state
    // exist, before the step-0 outputs
    if (m_structure_model) { initialize_structure_model(); }
#endif

    // The combinations the surface energy balance refuses stop the run here, before the
    // step-0 plotfiles and the initial checkpoint are written. The surface model and the
    // surface layer exist by now. The check always runs here; the later calls, in
    // InitData and at the first skin update, act only on a path that did not pass here.
    if (!m_seb_surface_layer_checked) { check_seb_surface_layer(); }

#ifdef ERF_USE_DUST
    // Dust output of step 0 before the plotfiles and the initial checkpoint
    // (written below), as in WriteAtIntermediateTime
    if (m_dust_model) { m_dust_model->write_output(istep[0], t_new[0], false); }
#endif

    if ( (restart_chkfile.empty()) ||
         (!restart_chkfile.empty() && plot_file_on_restart) )
    {
        if (m_plot3d_int_1 > 0 || m_plot3d_per_1 > zero)
        {
            Write3DPlotFile(1,plotfile3d_type_1,plot3d_var_names_1);
            if (m_plot3d_per_1 > zero) {last_plot3d_file_time_1 += m_plot3d_per_1;}
            last_plot3d_file_step_1 = istep[0];
        }
        if (m_plot3d_int_2 > 0 || m_plot3d_per_2 > zero)
        {
            Write3DPlotFile(2,plotfile3d_type_2,plot3d_var_names_2);
            if (m_plot3d_per_2 > zero) {last_plot3d_file_time_2 += m_plot3d_per_2;}
            last_plot3d_file_step_2 = istep[0];
        }
        if (m_plot2d_int_1 > 0 || m_plot2d_per_1 > zero)
        {
            Write2DPlotFile(1,plotfile2d_type_1,plot2d_var_names_1);
            if (m_plot2d_per_1 > zero) {last_plot2d_file_time_1 += m_plot2d_per_1;}
            last_plot2d_file_step_1 = istep[0];
        }
        if (m_plot2d_int_2 > 0 || m_plot2d_per_2 > zero)
        {
            Write2DPlotFile(2,plotfile2d_type_2,plot2d_var_names_2);
            if (m_plot2d_per_2 > zero) {last_plot2d_file_time_2 += m_plot2d_per_2;}
            last_plot2d_file_step_2 = istep[0];
        }
        for (int i = 0; i < m_subvol_int.size(); i++) {
            if (m_subvol_int[i] > 0 || m_subvol_per[i] > zero) {
                WriteSubvolume(i,subvol3d_var_names);
                last_subvol_step[i] = istep[0];
                if (m_subvol_per[i] > zero) {last_subvol_time[i] += m_subvol_per[i];}
            }
        }
    }

    // A restart restores a window that must survive untouched: a restart-only
    // plot is observational and must not consume it before the first
    // post-restart advance.  A fresh start instead drops its t=0 sample here
    // whether or not an initial plotfile was written -- that sample is an
    // instantaneous state, not a completed step, and leaving it in made the
    // first interval depend on the output cadence, which is what kept the means
    // from being restart-exact (issue 4243).
    //
    // This sits outside the emission block above on purpose: the invariant is
    // "a fresh start carries no t=0 sample into step 1", which has nothing to
    // do with whether that start had anything to write.
    if (erf_interval_means::initialization_clears_interval(
            !restart_chkfile.empty(), solverChoice.compute_mean_vars,
            solverChoice.mean_vars_reset_mode)) {
        ResetIntervalMeans();
    }

    // After the plotfiles, as in WriteAtIntermediateTime: an initial checkpoint
    // has to record the averaging window the run carries into step 1, which is
    // the one left behind by the block above, not the t=0 sample that only the
    // initial plotfile reports.
    if ( restart_chkfile.empty() && (m_check_int > 0 || m_check_per > zero) )
    {
        WriteCheckpointFile();
        last_check_file_step = 0;
        if (m_check_per > zero) {last_check_file_time += m_check_per;}
    }

    // Set these up here because we need to know which MPI rank "cell" is on...
    ParmParse pp("erf");
    if (pp.contains("data_log"))
    {
        int num_datalogs = pp.countval("data_log");
        datalog.resize(num_datalogs);
        datalogname.resize(num_datalogs);
        pp.queryarr("data_log",datalogname,0,num_datalogs);
        for (int i = 0; i < num_datalogs; i++) {
            setRecordDataInfo(i,datalogname[i]);
        }
        // The fourth (stress) log needs the stresses and SFS fluxes, which exist only with
        // molecular diffusion or a turbulence closure at level 0; the 1D profile writers
        // leave it empty otherwise
        if (num_datalogs > 3 && Tau[0][TauType::tau11] == nullptr) {
            amrex::Print() << "WARNING: erf.data_log names a fourth (stress) log, but there is no molecular"
                           << " diffusion or turbulence closure at level 0, so it stays empty" << std::endl;
        }
    }

    if (pp.contains("der_data_log"))
    {
        int num_der_datalogs = pp.countval("der_data_log");
        der_datalog.resize(num_der_datalogs);
        der_datalogname.resize(num_der_datalogs);
        pp.queryarr("der_data_log",der_datalogname,0,num_der_datalogs);
        for (int i = 0; i < num_der_datalogs; i++) {
            setRecordDerDataInfo(i,der_datalogname[i]);
        }
    }

    if (pp.contains("energy_data_log"))
    {
        int num_energy_datalogs = pp.countval("energy_data_log");
        tot_e_datalog.resize(num_energy_datalogs);
        tot_e_datalogname.resize(num_energy_datalogs);
        pp.queryarr("energy_data_log",tot_e_datalogname,0,num_energy_datalogs);
        for (int i = 0; i < num_energy_datalogs; i++) {
            setRecordEnergyDataInfo(i,tot_e_datalogname[i]);
        }
    }

    if (pp.query("acoustic_energy_data_log", acoustic_datalogname))
    {
        do_acoustic_datalog = true;
        setRecordAcousticDataInfo(acoustic_datalogname);
        Vector<Real> ref_vel(AMREX_SPACEDIM, zero);
        pp.queryarr("acoustic_energy_ref_vel", ref_vel, 0, AMREX_SPACEDIM);
        for (int d = 0; d < AMREX_SPACEDIM; ++d) { acoustic_ref_vel[d] = ref_vel[d]; }
    }

    if (solverChoice.rad_uses_interface())
    {
        // Create data log for radiation model if requested
        rad[0]->setupDataLog();
    }


    if (restart_chkfile.empty() && profile_int > 0) {
        if (destag_profiles) {
            // all variables cell-centered
            write_1D_profiles(t_new[0]);
        } else {
            // some variables staggered
            write_1D_profiles_stag(t_new[0]);
        }
    }

    // Points sampled to logs: cells of level 0 (erf.sample_point), or points in domain
    //    coordinates or latitude and longitude, each a one-cell LineSampler line
    bool has_sample_point = pp.contains("sample_point");
    bool has_sample_point_real = pp.contains("sample_point_real");
    bool has_sample_point_latlon = pp.contains("sample_point_latlon");
    if (int(has_sample_point) + int(has_sample_point_real) + int(has_sample_point_latlon) > 1) {
        Abort("Specify only one of erf.sample_point, erf.sample_point_real or erf.sample_point_latlon");
    }
    bool sample_point_z_agl = false;
    pp.queryAdd("sample_point_z_agl", sample_point_z_agl);
    if (sample_point_z_agl && has_sample_point) {
        Abort("erf.sample_point_z_agl applies to erf.sample_point_real and erf.sample_point_latlon,"
              " not to points given by cell indices");
    }

    if (pp.contains("sample_point_log") && (has_sample_point || has_sample_point_real || has_sample_point_latlon))
    {
        const std::string key = has_sample_point      ? "sample_point"
                              : has_sample_point_real ? "sample_point_real" : "sample_point_latlon";
        const int num_vals = pp.countval(key.c_str());
        if (num_vals % AMREX_SPACEDIM != 0) {
            Abort("erf." + key + " must be specified as " +
                  (has_sample_point ? "(i,j,k)" : has_sample_point_real ? "(x,y,z)" : "(lat,long,z)") +
                  " triples");
        }
        const int num_samplepts = num_vals / AMREX_SPACEDIM;

        Vector<IntVect> cells;
        Vector<RealVect> points;
        const Box& domain = geom[0].Domain();
        if (has_sample_point) {
            Vector<int> index;
            pp.getarr("sample_point", index, 0, num_vals);
            for (int i = 0; i < num_samplepts; i++) {
                IntVect iv(index[AMREX_SPACEDIM*i+0],index[AMREX_SPACEDIM*i+1],index[AMREX_SPACEDIM*i+2]);
                if (!domain.contains(iv)) {
                    Abort("erf.sample_point " + std::to_string(i) + " is not a cell of the level-0 domain");
                }
                cells.push_back(iv);
            }
        } else {
            Vector<Real> vals;
            pp.getarr(key.c_str(), vals, 0, num_vals);
            std::unique_ptr<LatLonMap> latlon_map;
            if (has_sample_point_latlon) {
                if (lat_m.empty() || lat_m[0] == nullptr || lon_m.empty() || lon_m[0] == nullptr) {
                    Abort("erf.sample_point_latlon needs a run with latitude/longitude arrays "
                          "(a WRF or metgrid initialization, or a restart from one).  Give the "
                          "points with erf.sample_point_real in domain coordinates instead");
                }
                latlon_map = std::make_unique<LatLonMap>(*lat_m[0], *lon_m[0], ba2d[0], dmap[0], geom[0]);
            }
            const auto* prob_lo = geom[0].ProbLo();
            const auto* prob_hi = geom[0].ProbHi();
            for (int i = 0; i < num_samplepts; i++) {
                const std::string what = "erf." + key + " " + std::to_string(i);
                RealVect p(vals[AMREX_SPACEDIM*i+0], vals[AMREX_SPACEDIM*i+1], vals[AMREX_SPACEDIM*i+2]);
                if (latlon_map) {
                    const LatLonLocation where = latlon_map->locate_or_abort(p[0], p[1], what);
                    Print() << what << " at lat=" << p[0] << " long=" << p[1]
                            << " reaches lat=" << where.lat << " long=" << where.lon
                            << " (x=" << where.x << " y=" << where.y << ")" << std::endl;
                    p[0] = where.x;
                    p[1] = where.y;
                }
                if (p[0] < prob_lo[0] || p[0] > prob_hi[0] || p[1] < prob_lo[1] || p[1] > prob_hi[1]) {
                    Abort(what + " must lie within the level-0 domain in x and y");
                }
                // Found from column heights, z is clamped to the column; otherwise it must be
                //    in the domain to be in a cell
                const bool by_height = sample_point_z_agl || SolverChoice::mesh_type != MeshType::ConstantDz;
                if (!by_height && (p[2] < prob_lo[2] || p[2] >= prob_hi[2])) {
                    Abort(what + " must lie within the level-0 domain in z");
                }
                points.push_back(p);
            }
        }

        const int num_sampleptlogs = pp.countval("sample_point_log");
        if (num_sampleptlogs != num_samplepts) {
            Abort("erf.sample_point_log must give exactly one log name per point of erf." + key);
        }
        if (num_sampleptlogs > 0) {
            Vector<std::string> sampleptlogname;
            pp.getarr("sample_point_log", sampleptlogname, 0, num_sampleptlogs);
            sample_point_sampler = std::make_unique<LineSampler>(cells, points, sampleptlogname,
                                                                 sample_point_z_agl);
        }
    }

    bool has_sample_line = pp.contains("sample_line");
    bool has_sample_line_real = pp.contains("sample_line_real");
    bool has_sample_line_latlon = pp.contains("sample_line_latlon");
    if (int(has_sample_line) + int(has_sample_line_real) + int(has_sample_line_latlon) > 1) {
        Abort("Specify only one of erf.sample_line, erf.sample_line_real or erf.sample_line_latlon");
    }

    if (pp.contains("sample_line_log") && (has_sample_line || has_sample_line_real || has_sample_line_latlon))
    {
        int lev = 0;

        int num_samplelines = 0;
        Vector<IntVect> sampleline;
        if (has_sample_line) {
            num_samplelines = pp.countval("sample_line") / AMREX_SPACEDIM;
            if (num_samplelines > 0) {
                Vector<int> index; index.resize(num_samplelines*AMREX_SPACEDIM);
                sampleline.resize(num_samplelines);

                pp.queryarr("sample_line",index,0,num_samplelines*AMREX_SPACEDIM);
                for (int i = 0; i < num_samplelines; i++) {
                    IntVect iv(index[AMREX_SPACEDIM*i+0],index[AMREX_SPACEDIM*i+1],index[AMREX_SPACEDIM*i+2]);
                    sampleline[i] = iv;
                }
            }
        } else {
            // (x,y,z) triples, or (lat,long) pairs placed on the grid as stations are; the
            //    z of a triple is not used
            const std::string key = has_sample_line_real ? "sample_line_real" : "sample_line_latlon";
            const int nper = has_sample_line_real ? AMREX_SPACEDIM : 2;
            int num_real_vals = pp.countval(key.c_str());
            if (num_real_vals % nper != 0) {
                Abort(has_sample_line_real ? "erf.sample_line_real must be specified as (x,y,z) triples"
                                           : "erf.sample_line_latlon must be specified as (lat,long) pairs");
            }

            num_samplelines = num_real_vals / nper;
            if (num_samplelines > 0) {
                Vector<Real> location; location.resize(num_samplelines*AMREX_SPACEDIM);
                sampleline.resize(num_samplelines);

                if (has_sample_line_real) {
                    pp.queryarr("sample_line_real",location,0,num_real_vals);
                } else {
                    if (lat_m.empty() || lat_m[0] == nullptr || lon_m.empty() || lon_m[0] == nullptr) {
                        Abort("erf.sample_line_latlon needs a run with latitude/longitude arrays "
                              "(a WRF or metgrid initialization, or a restart from one).  Give the "
                              "lines with erf.sample_line_real in domain coordinates instead");
                    }
                    Vector<Real> latlon;
                    pp.getarr("sample_line_latlon",latlon,0,num_real_vals);
                    const LatLonMap latlon_map(*lat_m[0], *lon_m[0], ba2d[0], dmap[0], geom[0]);
                    for (int i = 0; i < num_samplelines; i++) {
                        const std::string what = "erf.sample_line_latlon line " + std::to_string(i);
                        const LatLonLocation where = latlon_map.locate_or_abort(latlon[2*i], latlon[2*i+1], what);
                        location[AMREX_SPACEDIM*i+0] = where.x;
                        location[AMREX_SPACEDIM*i+1] = where.y;
                        location[AMREX_SPACEDIM*i+2] = Real(0.0);
                        Print() << what << " at lat=" << latlon[2*i] << " long=" << latlon[2*i+1]
                                << " reaches lat=" << where.lat << " long=" << where.lon
                                << " (x=" << where.x << " y=" << where.y << ")" << std::endl;
                    }
                }

                const Box& domain = geom[lev].Domain();
                const auto* prob_lo = geom[lev].ProbLo();
                const auto* prob_hi = geom[lev].ProbHi();
                const auto* dx = geom[lev].CellSize();

                // Each line is the full-depth column through (x,y), so z is not used
                for (int i = 0; i < num_samplelines; i++) {
                    Real xloc = location[AMREX_SPACEDIM*i+0];
                    Real yloc = location[AMREX_SPACEDIM*i+1];

                    if (xloc < prob_lo[0] || xloc > prob_hi[0] ||
                        yloc < prob_lo[1] || yloc > prob_hi[1]) {
                        Abort(has_sample_line_real ? "erf.sample_line_real must lie within the level-0 domain in x and y"
                                                   : "erf.sample_line_latlon must lie within the level-0 domain");
                    }

                    int i_cell = domain.smallEnd(0) + static_cast<int>(std::floor((xloc - prob_lo[0]) / dx[0]));
                    int j_cell = domain.smallEnd(1) + static_cast<int>(std::floor((yloc - prob_lo[1]) / dx[1]));

                    i_cell = std::min(i_cell, domain.bigEnd(0));
                    j_cell = std::min(j_cell, domain.bigEnd(1));

                    sampleline[i] = IntVect(i_cell, j_cell, domain.smallEnd(2));
                }
            }
        }

        int num_samplelinelogs = pp.countval("sample_line_log");
        AMREX_ALWAYS_ASSERT(num_samplelinelogs == num_samplelines);
        if (num_samplelinelogs > 0) {
            Vector<std::string> samplelinelogname(num_samplelinelogs);
            pp.queryarr("sample_line_log",samplelinelogname,0,num_samplelinelogs);

            // Each line is the full-depth column through its cell on level 0
            sample_line_sampler = std::make_unique<LineSampler>(sampleline, samplelinelogname,
                                                                geom[lev].Domain());
        }

    }

    if (is_it_time_for_action(istep[0], t_new[0], dt[0], sum_interval, sum_per)) {
        sum_integrated_quantities(t_new[0]);
        sum_derived_quantities(t_new[0]);
        sum_energy_quantities(t_new[0]);
        sum_acoustic_energy(t_new[0]);
    }

    // Create object to do line and plane sampling if needed
    bool do_line = false; bool do_plane = false;
    pp.queryAdd("do_line_sampling",do_line); pp.queryAdd("do_plane_sampling",do_plane);
    if (do_line) {
        if (line_sampling_interval < 0 && line_sampling_per < 0) {
            Abort("Need to specify line_sampling_interval or line_sampling_per");
        }
        line_sampler = std::make_unique<LineSampler>();
        if (line_sampler->uses_latlon()) {
            if (lat_m.empty() || lat_m[0] == nullptr || lon_m.empty() || lon_m[0] == nullptr) {
                Abort("erf.sample_line_lo/hi_latlon need a run with latitude/longitude arrays "
                      "(a WRF or metgrid initialization, or a restart from one).  Give the "
                      "lines with erf.sample_line_lo/hi_real in domain coordinates instead");
            }
            const LatLonMap latlon_map(*lat_m[0], *lon_m[0], ba2d[0], dmap[0], geom[0]);
            line_sampler->resolve_latlon(latlon_map, geom[0]);
        }
        line_sampler->write_coords(z_phys_cc, z_phys_nd, geom,
                                   line_sampler->needs_ground() ? &station_ground(0) : nullptr,
                                   sampling_ground(*line_sampler), sampling_volfrac());
    }
    if (do_plane) {
        if (plane_sampling_interval < 0 && plane_sampling_per < 0) {
            Abort("Need to specify plane_sampling_interval or plane_sampling_per");
        }
        plane_sampler = std::make_unique<PlaneSampler>();
    }

    // Create the object that writes station time series if any stations are named
    {
        // Naming stations turns the output on; an explicit erf.do_station_sampling
        // = false turns it back off, so a deck can keep its stations and have the
        // output switched off from the command line.
        bool do_station = (pp.countval("station_names") > 0);
        pp.queryAdd("do_station_sampling", do_station);
        if (do_station && pp.countval("station_names") == 0) {
            Abort("erf.do_station_sampling is true but erf.station_names is empty, "
                  "so there is nothing to sample");
        }
        if (do_station) {
            if (station_sampling_interval < 0 && station_sampling_per < 0) {
                // No default, as for the line and plane samplers above.  A
                // sample costs a fillpatch and a fill of every requested
                // variable over every level that hosts a station, so defaulting
                // to every step would make a run with a one-second time step
                // pay for output nobody asked for, and write a row a second.
                Abort("Need to specify station_sampling_interval or station_sampling_per");
            }
            station_sampler = std::make_unique<StationSampler>(pp_prefix);
            station_sampler->setRestart(!restart_chkfile.empty());
            init_stations();
            // Start the series at the initial condition, as WRF's tslist does,
            // unless erf.station_sampling_start_time starts it later.
            // A restart does not repeat it: the row at that time is already in
            // the file the earlier run wrote.
            if (restart_chkfile.empty() && t_new[0] >= station_sampling_start_time) {
                sample_stations(static_cast<Real>(t_new[0]));
            }
        }
    }

    // Nudging towards observations at stations
    if (solverChoice.nudging_from_observations) {
        init_obs_nudging();
    }

    if ( solverChoice.terrain_type == TerrainType::EB ||
         solverChoice.terrain_type == TerrainType::ImmersedForcing  ||
         solverChoice.buildings_type == BuildingsType::ImmersedForcing )
    {
        bool write_eb_surface = false;
        pp.queryAdd("write_eb_surface", write_eb_surface);
        if (write_eb_surface) {
            if (verbose > 0) {
                amrex::Print() << "Writing the geometry to a vtp file.\n" << std::endl;
            }
            WriteEBSurface(grids[finest_level],dmap[finest_level],Geom(finest_level),&EBFactory(finest_level));
            if (solverChoice.terrain_type == TerrainType::EB) {
                if (verbose > 0) {
                    amrex::Print() << "Writing the nodal level set to eb_levelset.vtm.\n" << std::endl;
                }
                WriteEBLevelSet();
            }
        }
    }

#ifdef ERF_SBM_AMR_QUALIFICATION
    sbm_qualification_record_initial_inventory();
#endif
    sbm_record_budget_reference();
}

//
// Build the observation nudging: read the stations, place them on the grid and
// set the rotation of their winds.  The latitude/longitude arrays exist by now
// on every initialization path that has them, restarts included.
//
void
ERF::init_obs_nudging ()
{
    AMREX_ALWAYS_ASSERT(solverChoice.nudging_from_observations);

    obs_nudging = std::make_unique<ObsNudging>(solverChoice.terrain_type, prob.get(),
                                               use_datetime, start_time);

    const bool have_latlon = (lat_m[0] != nullptr && lon_m[0] != nullptr);
    std::unique_ptr<LatLonMap> latlon;
    if (have_latlon && obs_nudging->wants_latlon()) {
        latlon = std::make_unique<LatLonMap>(*lat_m[0], *lon_m[0], ba2d[0], dmap[0], geom[0]);
    }
    obs_nudging->resolve_positions(geom[0], latlon.get());
    obs_nudging->print_summary();

    for (int lev = 0; lev <= finest_level; ++lev) {
        obs_nudging->prepare_level(lev, geom[lev], vars_new[lev][Vars::cons],
                                   z_phys_nd[lev].get(), t_new[lev]);
    }
}

//
// Did this level read an initialization file (wrfinput_d0*/met_em) of its own?
//
// Level 0 always has one on those pathways.  A finer level only has one if the user
// supplied erf.nc_init_file_<lev>; a level created by ERF's own refinement machinery
// does not, and everything that would have come from the file has to be derived from
// the parent instead.
//
bool
ERF::has_own_init_file (int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(nc_init_file.size())) { return false; }
    return !nc_init_file[lev].empty();
}

//
// The init files at a level that define a nest box.  Each wrfinput file is a nest of its
// own, but the met_em files at a level are successive times of one nest, so only the first
// one places it.
//
int
ERF::num_nest_init_files (int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(nc_init_file.size())) { return 0; }
    const int num_files = static_cast<int>(nc_init_file[lev].size());
    return (solverChoice.init_type == InitType::Metgrid) ? amrex::min(1, num_files) : num_files;
}

//
// When each nest starts, in seconds after the start of level 0's first init file, which is
// the origin of the elapsed time t_new.  The files are read once here so that neither
// ErrorEst nor the regrid trigger in timeStep opens them again.  Every start is measured
// from level 0, not from the parent level's file, because t_new on every level -- including
// one created after the run began -- is the elapsed time of the whole run.
//
void
ERF::set_nest_start_times ()
{
    nc_init_file_start.assign(max_level+1, Vector<double>{});
    have_tagged_nc_init_file.assign(max_level+1, Vector<int>{});

#ifdef ERF_USE_NETCDF
    if ((solverChoice.init_type != InitType::WRFInput) &&
        (solverChoice.init_type != InitType::Metgrid)) { return; }

    const double level0_start = read_start_time_from_wrfinput(0, nc_init_file[0][0]);

    for (int lev = 1; lev <= max_level; ++lev) {
        const int num_files = num_nest_init_files(lev);
        nc_init_file_start[lev].resize(num_files);
        have_tagged_nc_init_file[lev].assign(num_files, 0);
        for (int i = 0; i < num_files; ++i) {
            nc_init_file_start[lev][i] = read_start_time_from_wrfinput(lev, nc_init_file[lev][i]) - level0_start;
            Print() << "Nest init file " << nc_init_file[lev][i] << " at level " << lev
                    << " starts at t = " << nc_init_file_start[lev][i] << " s" << std::endl;
        }
    }
#endif
}

//
// Whether nest init file i at lev has reached its start time by the elapsed time t.  The
// tolerance is the one ComputeDt gives stop_time, a thousandth of the level-0 step: t_new is
// a sum of steps, so with erf.fixed_dt = 0.1 it is 0.9999999999999999 after ten of them, and
// a nest that starts at 1 s would otherwise be made one step late.  dt still holds its
// placeholder during the gridding at the start of the run, where t is 0 and none is needed.
//
bool
ERF::nest_started (int lev, int i, double t) const
{
    const double dt0 = dt[0];
    const double tol = (dt0 > 0.0 && dt0 < static_cast<double>(bogus_large_value)) ? 1.e-3*dt0 : 0.0;
    return nc_init_file_start[lev][i] <= t + tol;
}

//
// Whether a nest at lev has reached its start time by the elapsed time t without its box
// having been tagged yet.
//
bool
ERF::nest_start_due (int lev, double t) const
{
    if (lev < 1 || lev >= static_cast<int>(nc_init_file_start.size())) { return false; }
    for (int i = 0; i < static_cast<int>(nc_init_file_start[lev].size()); ++i) {
        if (!have_tagged_nc_init_file[lev][i] && nest_started(lev, i, t)) { return true; }
    }
    return false;
}

//
// On a restart, count as tagged only the nests the checkpoint's grids are sure to hold: those
// that start with level 0, on a level the checkpoint has.  Such a nest is tagged whenever its
// parent exists, so it was placed when its level was made.  A nest that starts later is left
// untagged even if it had started by the checkpoint's time: the checkpoint is written at the
// end of a step and a nest is made by the regrid at the start of the next one, so one that
// started in the last step is not in it yet.  The first step then regrids from level 0, and
// ErrorEst places every started nest again, in order; AmrCore::regrid does not remake a level
// whose boxes have not changed, so a nest that is in the checkpoint keeps its data.  Marking
// the nests that start with level 0 keeps a restart without a later nest from regridding at
// all, which the couplings that build their data once from a level's boxes rely on.
//
void
ERF::mark_started_nests_tagged ()
{
    for (int lev = 1; lev <= amrex::min(finest_level, static_cast<int>(nc_init_file_start.size()) - 1); ++lev) {
        for (int i = 0; i < static_cast<int>(nc_init_file_start[lev].size()); ++i) {
            if (nc_init_file_start[lev][i] <= 0.0) { have_tagged_nc_init_file[lev][i] = 1; }
        }
    }
}

//
// Whether a nest at any level whose parent exists has reached its start time by t.  timeStep
// then regrids from level 0, whatever erf.regrid_int is, so that a nest which starts after the
// run does not need erf.regrid_int = 1.  The regrid starts at level 0, as the gridding at the
// start of the run does, so a nest gets the same grids whenever it starts.
//
bool
ERF::any_nest_start_due (double t) const
{
    for (int lev = 1; lev <= amrex::min(finest_level+1, max_level); ++lev) {
        if (nest_start_due(lev, t)) { return true; }
    }
    return false;
}

//
// A nest that starts after the run adds its box to its level during the run, which makes
// the level -- or changes its boxes -- and remakes the next finer level.  Couplings that
// build their data once from a level's boxes refuse such a nest just as they refuse
// erf.regrid_int > 0.
//
std::string
ERF::delayed_nest_file (int lev_lo, int lev_hi) const
{
    const int lo = amrex::max(lev_lo, 1);
    const int hi = amrex::min(lev_hi, static_cast<int>(nc_init_file_start.size()) - 1);
    for (int lev = lo; lev <= hi; ++lev) {
        for (int i = 0; i < static_cast<int>(nc_init_file_start[lev].size()); ++i) {
            if (nc_init_file_start[lev][i] > 0.0) {
                return "erf.nc_init_file_" + std::to_string(lev) + " entry " + std::to_string(i)
                       + " (" + nc_init_file[lev][i] + "), which starts at t = "
                       + std::to_string(nc_init_file_start[lev][i]) + " s";
            }
        }
    }
    return {};
}

//
// Did the user supply a wrflowinp file of its own for this level (erf.nc_low_file_<lev>)?
// Level 0 reads erf.nc_low_file, so this is only ever true for lev > 0.
//
bool
ERF::has_own_low_file (int lev) const
{
    if (lev < 1 || lev >= static_cast<int>(nc_low_file_at_level.size())) { return false; }
    return !nc_low_file_at_level[lev].empty();
}

//
// Fill the map scale factors at lev by interpolation from lev-1.
//
// init_stuff() (re)builds mapfac[lev] and sets it to 1 every time a level is created or
// remade, and only init_from_wrfinput/init_from_metgrid -- which require an init file at
// *this* level -- ever overwrite that.  A level created by tagging therefore ran with a
// map factor of 1 while its parent used the real MAPFAC_M/U/V from wrfinput_d01.  That is
// not a benign inconsistency: mfsq = mf_mx*mf_my divides the horizontal fluxes in the
// continuity and scalar equations (see AdvectionSrcForState) and in the acoustic substep,
// so the fine level was solving a different mass equation from the one that produced the
// momenta handed to it across the coarse/fine boundary.
//
// The map factor is a smooth geometric function of position, so interpolating the parent's
// is accurate to well below the level at which any of this matters; over one coarse cell it
// varies by O(1e-5).
//
// What is interpolated (conservatively) is not m itself but the factor the horizontal cell
// area and face lengths carry: 1/(m_x m_y) at cell centers (with isotropic map factors,
// 1/m^2) and 1/m on the faces.  The fine cells in a coarse cell then have the coarse cell's
// area between them, and the fine faces on a coarse face its length, so the volumes and the
// face areas of the two levels nest.  Interpolating m instead keeps the average of m, which
// is not the average of 1/m^2: the fine volumes then miss the coarse volume by O((dm/dx dx)^2),
// and a regrid changes the composite volume (and with it the mass) by that much.
//
// This assumes isotropic map factors (m_y aliases m_x).  With anisotropic ones the cell area
// 1/(m_x m_y) must still nest, which interpolating m_x and m_y separately does not do: it
// would need, e.g., the area factor interpolated conservatively and m_x/m_y interpolated
// linearly, with m_x and m_y recovered from the two.
//
void
ERF::interp_mapfac_from_coarse (int lev)
{
    static_assert(MapFacType::m_y == MapFacType::m_x,
                  "interp_mapfac_from_coarse nests the cell areas only for isotropic map factors");

    AMREX_ALWAYS_ASSERT(lev > 0);
    AMREX_ALWAYS_ASSERT(mapfac[lev].size() == mapfac[lev-1].size());

    for (int i = 0; i < mapfac[lev].size(); i++)
    {
        //
        // With the isotropic MapFacType the _y entries alias the _x ones, so this loop
        // visits m_x, u_x and v_x exactly once; with the anisotropic version enabled it
        // visits all six.
        //
        if (!mapfac[lev][i] || !mapfac[lev-1][i]) { continue; }

        //
        // m_x is cell-centered, u_x lives on x-faces and v_x on y-faces, so each needs
        // the interpolater that matches its index type.
        //
        const IndexType ixtype = mapfac[lev][i]->boxArray().ixType();
        Interpolater* mapper = &cell_cons_interp;
        int bccomp           = BCVars::cons_bc;
        if (ixtype.nodeCentered(0)) {
            mapper = &face_cons_linear_interp;
            bccomp = BCVars::xvel_bc;
        } else if (ixtype.nodeCentered(1)) {
            mapper = &face_cons_linear_interp;
            bccomp = BCVars::yvel_bc;
        }

        //
        // DO fill the ghost cells outside the domain: the coarse level's map factors are
        // defined there (init_from_wrfinput fills the grown box by clamping into the valid
        // region) and the advection routines read the map factors on grown boxes.
        //
        IntVect ngv = mapfac[lev][i]->nGrowVect(); ngv[2] = 0;

        // Ratio of 1 in z: the map factors live on ba2d, which has no vertical extent
        // (see the note in Interp2DArrays)
        const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);

        // The area (cell centers, 1/m^2) or length (faces, 1/m) factor
        const bool cell_area = !ixtype.nodeCentered(0) && !ixtype.nodeCentered(1);

        const MultiFab& mf_c = *mapfac[lev-1][i];
        MultiFab q_c(mf_c.boxArray(), mf_c.DistributionMap(), 1, mf_c.nGrowVect());
        for (MFIter mfi(q_c); mfi.isValid(); ++mfi) {
            const auto& q = q_c.array(mfi);
            const auto& m = mf_c.const_array(mfi);
            ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int ii, int jj, int kk) noexcept
            {
                q(ii,jj,kk) = (cell_area) ? one / (m(ii,jj,kk) * m(ii,jj,kk)) : one / m(ii,jj,kk);
            });
        }

        MultiFab& mf_f = *mapfac[lev][i];
        MultiFab q_f(mf_f.boxArray(), mf_f.DistributionMap(), 1, mf_f.nGrowVect());
        q_f.setVal(one);

        // NOTE: this interpolater assumes that ALL ghost cells of the coarse MultiFab
        //       have been pre-filled - this includes ghost cells both inside and outside
        //       the domain
        InterpFromCoarseLevel(q_f, ngv, ngv,
                              q_c, 0, 0, 1,
                              geom[lev-1], geom[lev],
                              rr2d, mapper,
                              domain_bcs_type, bccomp);

        for (MFIter mfi(mf_f); mfi.isValid(); ++mfi) {
            const auto& m = mf_f.array(mfi);
            const auto& q = q_f.const_array(mfi);
            ParallelFor(amrex::grow(mfi.validbox(), ngv), [=] AMREX_GPU_DEVICE (int ii, int jj, int kk) noexcept
            {
                m(ii,jj,kk) = (cell_area) ? one / std::sqrt(q(ii,jj,kk)) : one / q(ii,jj,kk);
            });
        }

        // Prefer this level's own data in the ghost cells it shares with another fine box
        mapfac[lev][i]->FillBoundary(geom[lev].periodicity());
    }
}

//
// Fill the surface pressure at lev by interpolation from lev-1.
//
// init_stuff() (re)builds mf_PSFC[lev] every time a level is created or remade, and
// leaves it uninitialized; only init_from_wrfinput -- which requires an init file at
// *this* level -- ever fills it.  A level created by tagging therefore never had a
// surface pressure at all, and a level that did read a file lost it at the next regrid.
// A restart from a checkpoint that holds the SST and TSK as potential temperature
// converts them back with it (convert_legacy_surface_temperature).
//
void
ERF::interp_psfc_from_coarse (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0);

    //
    // PSFC comes only from wrfinput.  On any other pathway it is never filled at any
    // level, so there is nothing to interpolate and interpolating anyway would read
    // uninitialized data.
    //
    if (solverChoice.init_type != InitType::WRFInput) { return; }

    if (!mf_PSFC[lev] || !mf_PSFC[lev-1]) { return; }

    IntVect ngv = mf_PSFC[lev]->nGrowVect(); ngv[2] = 0;

    // Ratio of 1 in z: PSFC lives on ba2d, which has no vertical extent (see the note
    // in Interp2DArrays)
    const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);

    //
    // Do NOT fill the fine ghost cells outside the domain: nothing reads those cells --
    // the conversion of the SST and TSK clamps its PSFC index into the valid box.
    //
    // The coarse ghost cells are another matter.  PSFC is copied out of the file over the
    // intersection with the domain, so the coarse ghost cells beyond a domain face hold
    // nothing, and the slope stencil of the interpolater reads them wherever the fine
    // level, with its ghost cells, comes within one coarse cell of that face.  They take
    // the nearest column inside the domain first (seb_extend_halo, which also calls
    // FillBoundary). During legacy restart migration, the coarse pressure ghosts have
    // also been prepared before this routine runs.
    //
    seb_extend_halo(*mf_PSFC[lev-1], geom[lev-1]);
    InterpFromCoarseLevel(*mf_PSFC[lev], ngv, IntVect(0,0,0),
                          *mf_PSFC[lev-1], 0, 0, 1,
                          geom[lev-1], geom[lev],
                          rr2d, &cell_cons_interp,
                          domain_bcs_type, BCVars::cons_bc);

    // Prefer this level's own data in the ghost cells it shares with another fine box
    mf_PSFC[lev]->FillBoundary(geom[lev].periodicity());
}

//
// Fill the land mask and the land / soil types at lev by injection from lev-1.
//
// As with the map factors, init_stuff() rebuilds these every time a level is created or
// remade -- and sets them to a single value over the whole level (all land or all sea per
// erf.is_land, and type 0) -- while only init_from_wrfinput, which requires an init file
// at *this* level, reads the real LANDMASK / IVGTYP / ISLTYP.  So a level created by
// tagging ran as uniform land while its parent had the WRF fields, and a regrid at any
// level (including the level-0 regrid that restart() does whenever the checkpoint has
// fewer grids than ranks) threw those fields away.  That is not benign: the land mask
// selects the land or the sea flux branch in SurfaceLayer::compute_fluxes, decides which
// cells update_sst_tsk applies the sea surface temperature to, and together with the land
// and soil types drives the LSM.
//
// These are categories, not smooth fields, so they are injected -- every fine cell takes
// the value of the coarse cell that contains it -- rather than interpolated.  We route
// that through the AMReX interpolaters on a real-valued copy: the values are small
// integers and piecewise-constant interpolation does no arithmetic on them, so they
// survive the round trip exactly.
//
void
ERF::interp_land_masks_from_coarse (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0);

    //
    // Only wrfinput fills these from a file.  For every other init_type the values that
    // init_stuff left at this level are the ones that were asked for -- erf.is_land is
    // set per level -- and must not be replaced by the parent's.
    //
    // NOTE: init_from_metgrid also reads LANDMASK, but as a time series (one iMultiFab
    //       per met_em time) rather than the single entry used here, so it needs its own
    //       handling and is left alone.
    //
    if (solverChoice.init_type != InitType::WRFInput) { return; }

    auto entry = [] (Vector<Vector<std::unique_ptr<iMultiFab>>>& v, int l) -> iMultiFab*
                 { return (v[l].empty()) ? nullptr : v[l][0].get(); };

    Vector<iMultiFab*> fine = {entry(    lmask_lev,lev),
                               underlying_lmask_lev[lev].get(),
                               entry(land_type_lev,lev),
                               entry(soil_type_lev,lev)};

    Vector<iMultiFab*> crse = {entry(    lmask_lev,lev-1),
                               underlying_lmask_lev[lev-1].get(),
                               entry(land_type_lev,lev-1),
                               entry(soil_type_lev,lev-1)};

    // Ratio of 1 in z: these live on ba2d, which has no vertical extent (see the note
    // in Interp2DArrays)
    const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);

    for (int n = 0; n < fine.size(); n++)
    {
        if (!fine[n] || !crse[n]) { continue; }

        // The current land mask is the first of the four above.  The second
        // is its underlying 0/1 version and must never retain building value 2.
        const bool is_lmask = (n == 0);

        IntVect ngc = crse[n]->nGrowVect(); ngc[2] = 0;
        IntVect ngf = fine[n]->nGrowVect(); ngf[2] = 0;

        MultiFab crse_real(crse[n]->boxArray(), crse[n]->DistributionMap(), 1, ngc);
        MultiFab fine_real(fine[n]->boxArray(), fine[n]->DistributionMap(), 1, ngf);

        for (MFIter mfi(crse_real, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& gbx = mfi.growntilebox(ngc);
            const Array4<      Real>& dst_arr = crse_real.array(mfi);
            const Array4<const int >& src_arr = crse[n]->const_array(mfi);
            ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                dst_arr(i,j,k) = static_cast<Real>(src_arr(i,j,k));
            });
        }

        //
        // DO fill the ghost cells outside the domain: SurfaceLayer::compute_fluxes reads
        // the land mask on grown boxes without clipping into the domain.  The coarse
        // level has those cells filled -- init_from_wrfinput fills the grown box by
        // clamping into the valid region, init_stuff does a whole-array setVal, and this
        // routine fills them at a level with no file of its own.
        //
        InterpFromCoarseLevel(fine_real, ngf, ngf,
                              crse_real, 0, 0, 1,
                              geom[lev-1], geom[lev],
                              rr2d, &pc_interp,
                              domain_bcs_type, BCVars::cons_bc);

        for (MFIter mfi(fine_real, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& gbx = mfi.growntilebox(ngf);
            const Array4<       int>& dst_arr = fine[n]->array(mfi);
            const Array4<const Real>& src_arr = fine_real.const_array(mfi);
            ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const int injected = static_cast<int>(std::round(src_arr(i,j,k)));
                //
                // A land mask of 2 means a building, which init_zphys marks from this
                // level's own terrain blanking before we get here (see the ordering in
                // MakeNewLevelFromCoarse).  That is finer information than anything the
                // parent can offer, so keep it.  2 is a legitimate category for the land
                // and soil types, hence the test on which array this is.
                //
                dst_arr(i,j,k) = (is_lmask && dst_arr(i,j,k) == 2) ? 2 : injected;
            });
        }

        // Prefer this level's own data in the ghost cells it shares with another fine box
        fine[n]->FillBoundary(geom[lev].periodicity());
    }
}

void
ERF::Interp2DArrays (int lev, const BoxArray& my_ba2d, const DistributionMapping& my_dm)
{
    if (lev == 0) { return; }

    //
    // These fields have no vertical extent: ba2d collapses z to a single index at both
    // levels, so there is nothing in the vertical for the interpolation to do.  It must
    // therefore be handed a ratio of 1 in z even when the levels really are refined in
    // the vertical -- a ratio greater than 1 makes the interpolator ask for a layer of
    // coarse ghost cells in z that a 2-D MultiFab does not, and cannot, carry.
    //
    const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);

    //
    // Map factors, surface pressure, land mask and land / soil types.  Unlike the fields
    // below, these always exist by the time we get here (init_stuff builds them), so there
    // is no "only if it hasn't been made yet" guard -- we must overwrite the placeholder
    // that init_stuff left behind (a map factor of 1, a uniform land mask, an
    // uninitialized surface pressure).  A level that read its own init file already has
    // all of them from that file and must be left alone.
    //
    if (!has_own_init_file(lev)) {
        interp_mapfac_from_coarse(lev);
        interp_psfc_from_coarse(lev);
        interp_land_masks_from_coarse(lev);
    }

    if (solverChoice.lsm_type == LandSurfaceType::SLM &&
        precip[lev-1] && precip[lev]) {
        IntVect ngv = precip[lev]->nGrowVect(); ngv[2] = 0;
        InterpFromCoarseLevel(*precip[lev], ngv, IntVect(0,0,0),
                              *precip[lev-1], 0, 0, 1,
                              geom[lev-1], geom[lev],
                              rr2d, &cell_cons_interp,
                              domain_bcs_type, BCVars::cons_bc);
    }

    if (lon_m[lev-1] && !lon_m[lev]) {
        auto ngv = lon_m[lev-1]->nGrowVect(); ngv[2] = 0;
        lon_m[lev] = std::make_unique<MultiFab>(my_ba2d,my_dm,1,ngv);
        InterpFromCoarseLevel(*lon_m[lev], ngv, IntVect(0,0,0), // do not fill ghost cells outside the domain
                              *lon_m[lev-1], 0, 0, 1,
                              geom[lev-1], geom[lev],
                              rr2d, &cell_cons_interp,
                              domain_bcs_type, BCVars::cons_bc);
    }
    if (lat_m[lev-1] && !lat_m[lev]) {
        auto ngv = lat_m[lev-1]->nGrowVect(); ngv[2] = 0;
        lat_m[lev] = std::make_unique<MultiFab>(my_ba2d,my_dm,1,ngv);
        InterpFromCoarseLevel(*lat_m[lev], ngv, IntVect(0,0,0), // do not fill ghost cells outside the domain
                              *lat_m[lev-1], 0, 0, 1,
                              geom[lev-1], geom[lev],
                              rr2d, &cell_cons_interp,
                              domain_bcs_type, BCVars::cons_bc);
    }
    //
    // The Coriolis factors.  Unlike lat_m/lon_m above, these are read one cell past the
    // hi domain faces: the momentum sources average them onto the faces of the nodal
    // tilebox (see the var_coriolis branch of ERF_MakeMomSources.cpp), so the x-momentum
    // source at i = nx reads sinPhi/cosPhi at i = nx.  A level that reads its own
    // wrfinput/met_em file fills those ghosts by clamping into the valid region; a level
    // created by refinement must get them from the parent instead, or the Coriolis source
    // on its hi faces is computed from uninitialized memory.
    //
    // NOTE: filling ghost cells outside the domain requires that ALL ghost cells of the
    //       coarse MultiFab have already been filled, inside the domain and out.  That
    //       holds here: init_from_wrfinput/init_from_metgrid fill the grown box at a level
    //       with a file, and this interpolation fills it at a level without one.
    //
    if (sinPhi_m[lev-1] && !sinPhi_m[lev]) {
        auto ngv = sinPhi_m[lev-1]->nGrowVect(); ngv[2] = 0;
        sinPhi_m[lev] = std::make_unique<MultiFab>(my_ba2d,my_dm,1,ngv);
        InterpFromCoarseLevel(*sinPhi_m[lev], ngv, ngv, // DO fill ghost cells outside the domain
                              *sinPhi_m[lev-1], 0, 0, 1,
                              geom[lev-1], geom[lev],
                              rr2d, &cell_cons_interp,
                              domain_bcs_type, BCVars::cons_bc);
    }
    if (cosPhi_m[lev-1] && !cosPhi_m[lev]) {
        auto ngv = cosPhi_m[lev-1]->nGrowVect(); ngv[2] = 0;
        cosPhi_m[lev] = std::make_unique<MultiFab>(my_ba2d,my_dm,1,ngv);
        InterpFromCoarseLevel(*cosPhi_m[lev], ngv, ngv, // DO fill ghost cells outside the domain
                              *cosPhi_m[lev-1], 0, 0, 1,
                              geom[lev-1], geom[lev],
                              rr2d, &cell_cons_interp,
                              domain_bcs_type, BCVars::cons_bc);
    }
    //
    // The SST and TSK time slices needed now: made and interpolated from the parent if
    // they do not exist yet, and (for a level with no init file of its own) given a halo
    // from the parent.  Later slices are filled as level 0 reads them (see
    // Interp2DTimeSlice and ERF::timeStep).
    //
    for (auto* field_lev : {&sst_lev, &tsk_lev}) {
        if (!(*field_lev)[lev-1][0] && !(*field_lev)[lev][0]) { continue; }
#ifdef ERF_USE_NETCDF
        double time_since_start_low = t_new[0] + (start_time - start_low_time);
        int n_time_old = static_cast<int>(time_since_start_low /  low_time_interval);
        int ntimes_to_interp = std::min(n_time_old+3, static_cast<int>((*field_lev)[lev-1].size()));
#else
        // TODO: Fix if SST/TSK is provided without NETCDF
        int n_time_old       = 0;
        int ntimes_to_interp = 1;
#endif
        for (int n = n_time_old; n < ntimes_to_interp; n++) {
            Interp2DTimeSlice(lev, n, *field_lev, my_ba2d, my_dm);
        }
    }

    //
    // What follows fills the HALO of these 2-D fields from the parent.  A level that read
    // its own init file already has one -- init_from_wrfinput/init_from_metgrid fill the
    // grown box by clamping the file indices into the valid region -- and that halo is the
    // level's own data, exactly as its valid cells are, so we must not replace it with the
    // parent's interpolation.  The same guard is applied to the map factors, the surface
    // pressure and the land masks at the top of this routine, and for the same reason.
    //
    // This is not cosmetic.  MakeNewLevelFromCoarse does NOT call this routine on the
    // branch that reads an init file, so a level created part-way through a run keeps the
    // file's halo -- while a restart rebuilds every level through MakeNewLevelFromScratch
    // and then comes through here, which overwrote the halo the checkpoint had just
    // restored.  The surface layer reads SST/TSK on grown tileboxes and the momentum
    // sources read sinPhi/cosPhi past the domain faces, so the restarted run saw different
    // surface temperatures and Coriolis factors than the run it was continuing -- by 29 K
    // in TSK on inputs_wps_ml_interp, which is what made KE and Kmv diverge there.
    //
    if (has_own_init_file(lev)) { return; }

    Real time_for_fp = 0.0; // This is not actually used
    Vector<Real> ftime    = {static_cast<Real>(time_for_fp), static_cast<Real>(time_for_fp)};
    Vector<Real> ctime    = {static_cast<Real>(time_for_fp), static_cast<Real>(time_for_fp)};
    if (lat_m[lev]) {
        // Call FillPatchTwoLevels which ASSUMES that all ghost cells at lev-1 have already been filled
        Vector<MultiFab*> fmf = {lat_m[lev  ].get(), lat_m[lev  ].get()};
        Vector<MultiFab*> cmf = {lat_m[lev-1].get(), lat_m[lev-1].get()};
        IntVect ngv = lat_m[lev]->nGrowVect(); ngv[2] = 0;
        Interpolater* mapper = &cell_cons_interp;
        FillPatchTwoLevels(*lat_m[lev].get(), ngv, IntVect(0,0,0),
                           time_for_fp, cmf, ctime, fmf, ftime,
                           0, 0, 1, geom[lev-1], geom[lev],
                           rr2d, mapper, domain_bcs_type,
                           BCVars::cons_bc);
    }
    if (lon_m[lev]) {
        // Call FillPatchTwoLevels which ASSUMES that all ghost cells at lev-1 have already been filled
        Vector<MultiFab*> fmf = {lon_m[lev  ].get(), lon_m[lev  ].get()};
        Vector<MultiFab*> cmf = {lon_m[lev-1].get(), lon_m[lev-1].get()};
        IntVect ngv = lon_m[lev]->nGrowVect(); ngv[2] = 0;
        Interpolater* mapper = &cell_cons_interp;
        FillPatchTwoLevels(*lon_m[lev].get(), ngv, IntVect(0,0,0),
                           time_for_fp, cmf, ctime, fmf, ftime,
                           0, 0, 1, geom[lev-1], geom[lev],
                           rr2d, mapper, domain_bcs_type,
                           BCVars::cons_bc);
    } // lon_m
    if (sinPhi_m[lev]) {
        // Call FillPatchTwoLevels which ASSUMES that all ghost cells at lev-1 have already been filled
        Vector<MultiFab*> fmf = {sinPhi_m[lev  ].get(), sinPhi_m[lev  ].get()};
        Vector<MultiFab*> cmf = {sinPhi_m[lev-1].get(), sinPhi_m[lev-1].get()};
        IntVect ngv = sinPhi_m[lev]->nGrowVect(); ngv[2] = 0;
        Interpolater* mapper = &cell_cons_interp;
        FillPatchTwoLevels(*sinPhi_m[lev].get(), ngv, IntVect(0,0,0),
                           time_for_fp, cmf, ctime, fmf, ftime,
                           0, 0, 1, geom[lev-1], geom[lev],
                           rr2d, mapper, domain_bcs_type,
                           BCVars::cons_bc);
    } // sinPhi
    if (cosPhi_m[lev]) {
        // Call FillPatchTwoLevels which ASSUMES that all ghost cells at lev-1 have already been filled
        Vector<MultiFab*> fmf = {cosPhi_m[lev  ].get(), cosPhi_m[lev  ].get()};
        Vector<MultiFab*> cmf = {cosPhi_m[lev-1].get(), cosPhi_m[lev-1].get()};
        IntVect ngv = cosPhi_m[lev]->nGrowVect(); ngv[2] = 0;
        Interpolater* mapper = &cell_cons_interp;
        FillPatchTwoLevels(*cosPhi_m[lev].get(), ngv, IntVect(0,0,0),
                           time_for_fp, cmf, ctime, fmf, ftime,
                           0, 0, 1, geom[lev-1], geom[lev],
                           rr2d, mapper, domain_bcs_type,
                           BCVars::cons_bc);
    } // cosPhi
}

/**
 * Fill time slice n of a 2D time-series field (sst_lev or tsk_lev) at lev from lev-1.
 *
 * The slice is made and interpolated from the parent only if it does not exist at lev yet.
 * Unless lev has an init file of its own, its halo is then filled from the parent and from
 * the other grids at lev -- see the notes in Interp2DArrays for both steps.
 *
 * @param[in]     lev       level to fill (> 0)
 * @param[in]     n         time slice
 * @param[in,out] field_lev sst_lev or tsk_lev
 * @param[in]     my_ba2d   2D BoxArray at lev
 * @param[in]     my_dm     DistributionMapping at lev
 */
void
ERF::Interp2DTimeSlice (int lev, int n, Vector<Vector<std::unique_ptr<MultiFab>>>& field_lev,
                        const BoxArray& my_ba2d, const DistributionMapping& my_dm)
{
    AMREX_ALWAYS_ASSERT(lev > 0);

    auto& crse = field_lev[lev-1];
    auto& fine = field_lev[lev];

    // As in Interp2DArrays: a ratio of 1 in z, since these fields have no vertical extent
    const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);

    if (crse[0]) {
        if (fine.size() < crse.size()) {
            fine.resize(crse.size());
        }
        if (n < static_cast<int>(crse.size()) && crse[n] && !fine[n]) {
            auto ngv = crse[0]->nGrowVect(); ngv[2] = 0;
            fine[n] = std::make_unique<MultiFab>(my_ba2d,my_dm,1,ngv);
            // DO fill the ghost cells outside the domain: SurfaceLayer populates t_surf
            // on grown tileboxes, so it reads the sea surface temperature past a
            // non-periodic domain face.  As for the Coriolis factors in Interp2DArrays, the
            // coarse level has those ghost cells filled (update_sst_tsk fills the grown box).
            InterpFromCoarseLevel(*fine[n], ngv, ngv,
                                  *crse[n], 0, 0, 1,
                                  geom[lev-1], geom[lev],
                                  rr2d, &cell_cons_interp,
                                  domain_bcs_type, BCVars::cons_bc);
        }
    }

    // A level that read its own init file keeps its own halo (see Interp2DArrays)
    if (has_own_init_file(lev)) { return; }

    if (fine[0] && n < static_cast<int>(fine.size()) && n < static_cast<int>(crse.size()) &&
        fine[n] && crse[n])
    {
        Real time_for_fp = 0.0; // This is not actually used
        Vector<Real> ftime    = {static_cast<Real>(time_for_fp), static_cast<Real>(time_for_fp)};
        Vector<Real> ctime    = {static_cast<Real>(time_for_fp), static_cast<Real>(time_for_fp)};
        // Call FillPatchTwoLevels which ASSUMES that all ghost cells at lev-1 have already been filled
        Vector<MultiFab*> fmf = {fine[n].get(), fine[n].get()};
        Vector<MultiFab*> cmf = {crse[n].get(), crse[n].get()};
        IntVect ngv = fine[n]->nGrowVect(); ngv[2] = 0;
        Interpolater* mapper = &cell_cons_interp;
        FillPatchTwoLevels(*fine[n].get(), ngv, IntVect(0,0,0),
                           time_for_fp, cmf, ctime, fmf, ftime,
                           0, 0, 1, geom[lev-1], geom[lev],
                           rr2d, mapper, domain_bcs_type,
                           BCVars::cons_bc);
    }
}

// Initialize microphysics object
void
ERF::initializeMicrophysics (const int& a_nlevsmax /*!< number of AMR levels */)
{
    if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Eulerian) {

        micro = std::make_unique<EulerianMicrophysics>(a_nlevsmax, solverChoice.moisture_type);

    } else if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
#ifdef ERF_USE_PARTICLES
        micro = std::make_unique<LagrangianMicrophysics>(a_nlevsmax, solverChoice.moisture_type);
        /* Lagrangian microphysics models will have a particle container; it needs to be added
           to ERF::particleData */
        const auto& pc_name( dynamic_cast<LagrangianMicrophysics&>(*micro).getName() );
        /* The particle container has not yet been constructed and initialized, so just add
           its name here for now (so that functions to set plotting variables can see it). */
        particleData.addName( pc_name );

#else
        Abort("Lagrangian microphysics can be used when compiled with ERF_USE_PARTICLES");
#endif
    }

    solverChoice.diffChoice.n_qstate_moist = micro->Get_Qstate_Moist_Size();
    AMREX_ALWAYS_ASSERT(solverChoice.diffChoice.n_qstate_moist >= 0 &&
                        solverChoice.diffChoice.n_qstate_moist <= NMOIST_max);
    solverChoice.diffChoice.n_qstate_nonmoist = micro->Get_Qstate_NonMoist_Size();
    AMREX_ALWAYS_ASSERT(solverChoice.diffChoice.n_qstate_nonmoist >= 0);

    // The moisture tags follow the scheme's own components (ERF_MoistureTagLayout.H)
    const int nq_micro = micro->Get_Qstate_Size();
    moisture_tags = MoistureTags::create_from_inputs();
    if (moisture_tags) {
        moisture_tags->check_supported(solverChoice);
        moisture_tags->set_moisture_model(solverChoice.moisture_type);
        solverChoice.moisture_tag_layout =
            moisture_tags->make_layout(solverChoice.moisture_indices, RhoQ1_comp + nq_micro);
        const int n_tag_comps = solverChoice.moisture_tag_layout.n_comps();
        if (RhoQ1_comp + nq_micro + n_tag_comps > NVAR_max) {
            Abort("erf.moisture_tags: " + std::to_string(moisture_tags->n_tags()) + " tag set(s) of " +
                  std::to_string(solverChoice.moisture_tag_layout.n_species) + " water species need " +
                  std::to_string(n_tag_comps) + " components, but there is room for only " +
                  std::to_string(NVAR_max - RhoQ1_comp - nq_micro) + " after this moisture model's");
        }
        micro->Set_Qstate_Tag_Size(n_tag_comps);
        solverChoice.diffChoice.n_qstate_tags = n_tag_comps;
        solverChoice.diffChoice.tag_n_species = solverChoice.moisture_tag_layout.n_species;
        for (int sp = 0; sp < solverChoice.moisture_tag_layout.n_species; ++sp) {
            if (solverChoice.moisture_tag_layout.parent_comp[sp] == RhoQ1_comp) {
                solverChoice.diffChoice.tag_qv_species = sp;
            }
        }
        moisture_tags->set_boundary_width(solverChoice.use_real_bcs ? real_width : 0);
        moisture_tags->print_summary();
    }

    const int nq = micro->Get_Qstate_Size();
    AMREX_ALWAYS_ASSERT(RhoQ1_comp + nq <= NVAR_max);
    // The tags are always transported by the host
    for (int q = 0; q < nq_micro; ++q) {
        solverChoice.diffChoice.qstate_is_diagnostic[q] = micro->Qstate_Is_Diagnostic(q);
    }

    qmoist.resize(a_nlevsmax);
    precip.resize(a_nlevsmax);
    return;
}

void
ERF::initializeFire (const int& /*a_nlevsmax*/ /*!< number of AMR levels */)
{
#ifndef ERF_USE_FIRE
    {   // a fire deck on a build without the module would run as plain ERF, silently
        amrex::ParmParse pp("erf.fire"); bool want = false; pp.query("enable", want);
        if (want) { amrex::Abort("erf.fire.enable = true but this executable was built without the fire coupling"
                                 "; rebuild with it (CMake ERF_ENABLE_FIRE=ON, GNU make USE_FIRE=TRUE)"
                                 " and a fire engine directory (GNU make FIRE_HOME, CMake ERF_FIRE_ENGINE_DIRS)"); }
    }
#else
    // The coupling inputs, with their range checks; with erf.fire.enable the
    // engine must be one compiled into this executable (ERF_REGISTER_FIRE_ENGINE)
    m_fire_params = FireCouplingParams::read();

    // erf.pbl_mrf_fire_thermal_excess adds the lagged fire flux to the MRF
    // thermal excess; it is inert without an injecting fire or another PBL.
    // TurbChoice reads it only under erf.pbl_type = MRF, so with any other PBL
    // the key was silently ignored: check the deck for it directly.
    {
        amrex::ParmParse pp_erf("erf");
        bool any_mrf = false;
        for (int lev = 0; lev <= max_level; ++lev) {
            any_mrf = any_mrf || (solverChoice.turbChoice[lev].pbl_type == PBLType::MRF);
        }
        if (!any_mrf && pp_erf.contains("pbl_mrf_fire_thermal_excess")) {
            amrex::Abort("[FIRE] erf.pbl_mrf_fire_thermal_excess is set but no level runs erf.pbl_type = MRF;"
                         " the key is read only by the MRF scheme");
        }
    }
    for (int lev = 0; lev <= max_level; ++lev) {
        const auto& tc = solverChoice.turbChoice[lev];
        if (!tc.mrf_fire_thermal_excess) { continue; }
        if (!m_fire_params.enable || !m_fire_params.injects_flux()) {
            amrex::Abort("[FIRE] erf.pbl_mrf_fire_thermal_excess = true on level " + std::to_string(lev)
                         + " needs erf.fire.enable = true with erf.fire.coupling_type = lagged or synchronous"
                         " (the fire flux it adds)");
        }
        // the lagged flux carries 5 halo columns (FireCoupler::initialize); the
        // smoothing stencil must fit them
        if (tc.enable_pblh_smoothing && tc.pblh_smoothing_passes > 5) {
            amrex::Abort("[FIRE] erf.pbl_mrf_fire_thermal_excess reads the lagged fire flux in a halo of 5 columns;"
                         " erf.pblh_smoothing_passes = " + std::to_string(tc.pblh_smoothing_passes) + " needs more."
                         " Use at most 5 passes with the fire thermal excess.");
        }
    }
    if (!m_fire_params.enable) { return; }
    check_fire_refinement();

    // Contracts between the fire inputs and the solver inputs, checked here
    // where ReadParameters() has filled solverChoice and before any level is
    // built (the grid-dependent checks are in verify_fire_prerequisites).
    // The smoke tracer is a transported scalar: without the scalar transport
    // its emission is injected and dropped every stage.
    if (m_fire_params.smoke_enable && !solverChoice.transport_scalar) {
        amrex::Abort("[FIRE] erf.fire.smoke_enable = true needs erf.transport_scalar = true"
                     " (the smoke tracer is advected with the scalars)");
    }
    // erf.fire.source_mode = overwrite (the default) REPLACES the theta (and,
    // with latent heat, the vapor) slots of the cell source on the fire level
    // every stage, discarding whatever make_sources put there. With no other
    // source that is the intended result; with one it silently drops physics.
    // Make the choice explicit in that case.
    if (m_fire_params.injects_flux() && !m_fire_params.source_mode_given) {
        std::string others;
        auto add = [&others] (bool on, const char* what) {
            if (on) { others += (others.empty() ? "" : ", ") + std::string(what); }
        };
        add(solverChoice.rad_type != RadiationType::None,        "radiation (erf.radiation_model)");
        add(solverChoice.four_stream_radiation,                   "erf.four_stream_radiation");
        add(solverChoice.dampingChoice.rayleigh_damp_T,           "erf.rayleigh_damp_T");
        add(solverChoice.custom_rhotheta_forcing,                 "erf.add_custom_rhotheta_forcing");
        add(solverChoice.custom_w_subsidence,                     "erf.add_custom_w_subsidence");
        add(solverChoice.custom_moisture_forcing && m_fire_params.inject_latent,
                                                                  "erf.add_custom_moisture_forcing");
        // immersed forcing meets the fire tendency only on the slow step; on the
        // acoustic substeps (erf.immersed_forcing_substep, the compressible
        // default) the two modes are identical.  The fire level is not known
        // yet, so any level that applies it on the slow step counts.
        bool if_slow = false;
        for (int lev = 0; lev <= max_level; ++lev) {
            if (!solverChoice.immersed_forcing_fast(lev)) { if_slow = true; }
        }
        add(if_slow && solverChoice.terrain_type == TerrainType::ImmersedForcing,
            "slow-step immersed-forcing terrain");
        add(if_slow && solverChoice.buildings_type == BuildingsType::ImmersedForcing,
            "slow-step immersed-forcing buildings");
        if (!others.empty()) {
            amrex::Abort("[FIRE] the default erf.fire.source_mode = overwrite replaces the theta source on"
                         " the fire level and would discard: " + others + ". Set erf.fire.source_mode ="
                         " add to keep them (recommended), or = overwrite to keep the theta source of the"
                         " fire alone.");
        }
    }

    // The engine erf.fire.engine selects, behind the shared coupling layer.
    // FireCouplingParams::read() has already rejected a name no engine has;
    // this is the backstop for a registered creator that returns no engine.
    std::unique_ptr<FireEngine> engine = make_fire_engine(m_fire_params.engine, m_fire_params);
    if (!engine) {
        amrex::Abort("[FIRE] erf.fire.engine = \"" + m_fire_params.engine + "\" is listed in "
                     "registered but its creator returned no engine");
    }
    m_fire_coupler = std::make_unique<FireCoupler>(m_fire_params, std::move(engine));
    amrex::Print() << "[FIRE] Fire coupling enabled (engine " << m_fire_params.engine
                   << ", grid_ratio=" << m_fire_params.grid_ratio << ")\n";
    if (m_fire_params.fire_debug) {
        amrex::Print() << "[FIRE DEBUG] Fire debug mode enabled. Coupling type: "
                       << m_fire_params.coupling_type << std::endl;
    }
#endif
}

#ifdef ERF_USE_FIRE
// The inputs of a fire coupled to finer levels against the grid's, before any level is built.
// Each of these would otherwise stop the run at the first regrid or fire step after ignition,
// or be ignored without a message.
void
ERF::check_fire_refinement ()
{
    const FireCouplingParams& p = m_fire_params;
    auto fail = [] (const std::string& msg) { amrex::Abort("[FIRE] " + msg); };

    if (p.finest_level_coupling && p.anchor_level >= 0) {
        int ratio = 1;
        for (int l = p.anchor_level; l < max_level; ++l) {
            ratio *= ref_ratio[l][0];
            if (p.grid_ratio % ratio != 0) {
                fail("erf.fire.finest_level_coupling: erf.fire.grid_ratio = " + std::to_string(p.grid_ratio)
                     + " must be a multiple of the refinement ratio " + std::to_string(ratio)
                     + " between the fire grid's level and level " + std::to_string(l+1));
            }
        }
        if (max_level > p.anchor_level && solverChoice.coupling_type == CouplingType::TwoWay &&
            solverChoice.terrain_type != TerrainType::None) {
            Print() << "[FIRE] WARNING: erf.fire.finest_level_coupling over terrain with erf.coupling_type = TwoWay"
                       " (the default): a 1 km / 111 m run over steep terrain failed at the edge of the refined"
                       " level. Use erf.coupling_type = OneWay.\n";
        }
    }
    if (!p.region.empty()) {
        bool dust = false;
        ParmParse("erf.dust").query("enable", dust);
        if (dust) {
            fail("erf.fire.region cannot be combined with erf.dust.enable = true: the dust grid takes the fire's"
                 " fields by index, and the region's fire grid is numbered from its own corner");
        }
    }

    if (p.refine_margin.empty()) { return; }
    // FireCouplingParams::read has checked that the fire grid is on level 0 and max_level = 1
    if (regrid_int <= 0) {
        fail("erf.fire.refine_margin needs erf.regrid_int > 0 (got " + std::to_string(regrid_int)
             + "): level 1 follows the fire at the regrids only");
    }
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (nErrorBuf(0, d) != 0) {
            fail("erf.fire.refine_margin needs amr.n_error_buf = 0 (got " + std::to_string(nErrorBuf(0, d))
                 + "): the margins are the buffer around the fire");
        }
        const int block = amrex::max(1, blocking_factor[1][d] / ref_ratio[0][d]);
        if (d < 2 && p.refine_snap % block != 0) {
            fail("erf.fire.refine_snap must be a multiple of amr.blocking_factor / amr.ref_ratio = "
                 + std::to_string(block) + ", got " + std::to_string(p.refine_snap));
        }
        if (d == 2 && p.refine_top_cells % block != 0 && p.refine_top_cells < geom[0].Domain().length(2)) {
            fail("erf.fire.refine_top_cells must be a multiple of amr.blocking_factor / amr.ref_ratio in z = "
                 + std::to_string(block) + ", got " + std::to_string(p.refine_top_cells));
        }
    }
#ifdef ERF_USE_NETCDF
    const int num_files = num_nest_init_files(1);
    if (num_files > 0 && (solverChoice.init_type != InitType::WRFInput || num_files > 1 || !regrid_keep_file_maps)) {
        fail("erf.fire.refine_margin: level 1 has an init file (erf.nc_init_file_1), whose whole region would stay"
             " refined. This needs erf.init_type = WRFInput, one file on level 1 and"
             " erf.regrid_keep_file_maps = true");
    }
#endif
}
#endif

void
ERF::initializeFlood (const int& /*a_nlevsmax*/ /*!< number of AMR levels */)
{
#ifndef ERF_USE_FLOOD
    {   // a flood deck on a build without the module would run as plain ERF, silently
        amrex::ParmParse pp("erf.flood"); bool want = false; pp.query("enable", want);
        if (want) { amrex::Abort("erf.flood.enable = true but this executable was built without the flood coupling"
                                 "; rebuild with it (CMake ERF_ENABLE_FLOOD=ON, GNU make USE_FLOOD=TRUE)"
                                 " and a flood engine directory (GNU make FLOOD_HOME, CMake ERF_FLOOD_ENGINE_DIRS)"); }
    }
#else
    // The coupling inputs, with their range checks; with erf.flood.enable the
    // engine must be one compiled into this executable (ERF_REGISTER_FLOOD_ENGINE)
    m_flood_params = FloodCouplingParams::read();
    if (!m_flood_params.enable) { return; }

    // FloodCouplingParams::read() has already rejected a name no engine has;
    // this is the backstop for a registered creator that returns no engine.
    std::unique_ptr<FloodEngine> engine = make_flood_engine(m_flood_params.engine, m_flood_params);
    if (!engine) {
        amrex::Abort("[FLOOD] erf.flood.engine = \"" + m_flood_params.engine + "\" is registered"
                     " but its creator returned no engine");
    }
    m_flood_coupler = std::make_unique<FloodCoupler>(m_flood_params, std::move(engine));
    amrex::Print() << "[FLOOD] Flood coupling enabled (engine " << m_flood_params.engine
                   << ", grid_ratio=" << m_flood_params.grid_ratio << ")\n";
#endif
}

#ifdef ERF_USE_WINDFARM
void
ERF::initializeWindFarm (const int& a_nlevsmax/*!< number of AMR levels */ )
{
    windfarm = std::make_unique<WindFarm>(a_nlevsmax, solverChoice.windfarm_type);
}
#endif

void
ERF::restart ()
{
    auto dRestartTime0 = amrex::second();

    ReadCheckpointFile();

    // The nests that start with level 0 are in the checkpoint's grids; any other nest that
    // has started is placed again by the first regrid (see mark_started_nests_tagged).
    mark_started_nests_tagged();

    // The maps of the levels that follow the fire, and their init files count as read
    restore_file_maps();

#ifdef ERF_USE_NETCDF
    //
    // The checkpoint carries every level's base state, but not the reference parameters
    // it was built from.  Recover them now, before anything can regrid: the first regrid
    // that creates or remakes a refined level rebuilds that level's base state from them.
    //
    restore_base_state_params_on_restart();
#endif


#ifdef ERF_USE_PARTICLES
    // We call this here without knowing whether the particles have already been initialized or not
    initializeTracers((ParGDBBase*)GetParGDB(),z_phys_nd,t_new[0]);
#endif

    // The period trackers hold the next time an output is due (see writeNow).  Put each
    // on the next k * per after the restart time, with the 0.1*dt tolerance writeNow uses
    // (a checkpoint written on schedule can carry a time just below k * per); setting them
    // to the last boundary instead wrote an unscheduled output at the first step.
    double cur_time = t_new[0];
    auto last_time = [&] (double per) {
        return std::floor((cur_time + 0.1*dt[0])/per) * per;
    };
    auto next_time = [&] (double per) {
        return last_time(per) + per;
    };
    if (m_check_per > zero) {last_check_file_time = next_time(m_check_per);}
#ifdef ERF_USE_FIRE
    // no restart-time fire plot moves this clock on, so it goes to the next instant too
    if (m_fire_plot_per > zero) {last_fire_plot_time = next_time(m_fire_plot_per);}
#endif
#ifdef ERF_USE_FLOOD
    // no restart-time flood plot moves this clock on, so it goes to the next instant too
    if (m_flood_plot_per > zero) {last_flood_plot_time = next_time(m_flood_plot_per);}
#endif

    // With erf.plot_file_on_restart the plot and subvolume files are written at restart
    // (InitData_post), which then adds one period to these trackers, so they start from
    // the last boundary; without it nothing does, so they go to the next one
    auto plot_time = [&] (double per) {
        return plot_file_on_restart ? last_time(per) : next_time(per);
    };
    if (m_plot2d_per_1 > zero) {last_plot2d_file_time_1 = plot_time(m_plot2d_per_1);}
    if (m_plot2d_per_2 > zero) {last_plot2d_file_time_2 = plot_time(m_plot2d_per_2);}
    if (m_plot3d_per_1 > zero) {last_plot3d_file_time_1 = plot_time(m_plot3d_per_1);}
    if (m_plot3d_per_2 > zero) {last_plot3d_file_time_2 = plot_time(m_plot3d_per_2);}

    for (int i = 0; i < m_subvol_per.size(); i++) {
        if (m_subvol_per[i] > zero) {last_subvol_time[i] = plot_time(m_subvol_per[i]);}
    }

    if (m_check_int    > zero) {last_check_file_step    = istep[0];}
    if (m_plot2d_int_1 > zero) {last_plot2d_file_step_1 = istep[0];}
    if (m_plot2d_int_2 > zero) {last_plot2d_file_step_2 = istep[0];}
    if (m_plot3d_int_1 > zero) {last_plot3d_file_step_1 = istep[0];}
    if (m_plot3d_int_2 > zero) {last_plot3d_file_step_2 = istep[0];}

    for (int i = 0; i < m_subvol_int.size(); i++) {
        if (m_subvol_int[i] > 0) {last_subvol_step[i] = istep[0];}
    }

    if (verbose > 0)
    {
        auto dRestartTime = amrex::second() - dRestartTime0;
        ParallelDescriptor::ReduceRealMax(dRestartTime,ParallelDescriptor::IOProcessorNumber());
        amrex::Print() << "Restart time = " << dRestartTime << " seconds." << '\n';
    }
}

// This is called only if starting from scratch (from ERF::MakeNewLevelFromScratch)
//
// If we are restarting, the base state is read from the restart file, including
// ghost cell data.
void
ERF::init_only (int lev, double elapsed_time)
{
    t_new[lev] = elapsed_time;
    t_old[lev] = elapsed_time - bogus_large_value;

    auto& lev_new = vars_new[lev];
    auto& lev_old = vars_old[lev];

    // Loop over grids at this level to initialize our grid data
    lev_new[Vars::cons].setVal(0.0); lev_old[Vars::cons].setVal(0.0);
    lev_new[Vars::xvel].setVal(0.0); lev_old[Vars::xvel].setVal(0.0);
    lev_new[Vars::yvel].setVal(0.0); lev_old[Vars::yvel].setVal(0.0);
    lev_new[Vars::zvel].setVal(0.0); lev_old[Vars::zvel].setVal(0.0);

    // Initialize background flow (optional)
    if (solverChoice.init_type == InitType::Input_Sounding) {
        // The physbc's need the terrain but are needed for initHSE
        // We have already made the terrain in the call to init_zphys
        //    in MakeNewLevelFromScratch
        make_physbcs(lev);

        // Now init the base state and the data itself
        init_from_input_sounding(lev);

        // Impose the physical bc's on the base state, as initHSE and restart do: the
        // sounding fills only the valid cells and (by its column integration) the first
        // lateral ghost, so without this a non-periodic lateral boundary leaves the base
        // state's ghosts differing from what a restart rebuilds there
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());

        // The base state has been initialized by integrating vertically
        // through the sounding for ideal (like WRF) or isentropic approaches
        if (solverChoice.sounding_type == SoundingType::Ideal ||
            solverChoice.sounding_type == SoundingType::Isentropic ||
            solverChoice.sounding_type == SoundingType::DryIsentropic) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(solverChoice.use_gravity,
                "Gravity should be on to be consistent with sounding initialization.");
        } else { // SoundingType::ConstantDensity
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!solverChoice.use_gravity || (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible),
                "Constant density probably doesn't make sense for compressible flow with gravity");
            initHSE();
        }

#ifdef ERF_USE_NETCDF
    }
    else if (solverChoice.init_type == InitType::WRFInput && !nc_init_file[lev].empty())
    {
        // The base state is initialized from WRF wrfinput data, output by
        // ideal.exe or real.exe

        init_from_wrfinput(lev, *mf_PSFC[lev]);

        // The physbc's need the terrain but are needed for initHSE
        make_physbcs(lev);
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
    }
    else if (solverChoice.init_type == InitType::WRFInput && nc_init_file[lev].empty())
    {
        //
        // A refined level with no wrfinput file of its own: the level was created by
        // ERF's own refinement machinery rather than read from a wrfinput_d0*.  Level 0
        // must always have a file (checked in ParameterSanityChecks), so this is lev > 0.
        //
        // Note the caller has already built the terrain at this level for us -- see the
        // ordering in MakeNewLevelFromScratch -- because unlike the has-a-file case there
        // is no file here to build z_phys from, and the base state below needs it.
        //
        AMREX_ALWAYS_ASSERT(lev > 0);
        AMREX_ALWAYS_ASSERT(z_phys_cc[lev] != nullptr);

        make_physbcs(lev);

        // Fill the part of this level that lies inside the domain but outside the fine
        // grids, and the fine ghost cells, from the coarser level.
        interp_base_state_from_coarse(lev);

        // Now build the base state on the fine grids by exactly the construction level 0
        // used: the analytic reference profile from the level-0 parameters, evaluated at
        // this level's cell-centered heights, followed by the discrete hydrostatic
        // rebalance.  Running the same procedure on both levels is what makes their base
        // states agree; interpolating the coarse base state instead would leave this level
        // not discretely hydrostatic on its own mesh.
        rebuild_base_state_from_wrfinput(lev, base_state[lev]);
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());

        // The state itself is interpolated from the coarser level.
        FillCoarsePatch(lev, elapsed_time);

        // The 2D/surface arrays likewise have no file to come from at this level.  That
        // includes PSFC and the land mask / land type / soil type, which Interp2DArrays
        // takes from the parent for a level with no init file of its own.
        Interp2DArrays(lev, ba2d[lev], dmap[lev]);
    }
    else if (solverChoice.init_type == InitType::NCFile)
    {
        // The state is initialized by reading from a Netcdf file
        init_from_ncfile(lev);

        // The physbc's need the terrain but are needed for initHSE
        make_physbcs(lev);
    }
    else if (solverChoice.init_type == InitType::Metgrid)
    {
        // The base state is initialized from data output by WPS metgrid;
        // we will rebalance after interpolation
        init_from_metgrid(lev);
#endif
    } else if (solverChoice.init_type == InitType::CustomBinary) {
        // The state and the base state from a custom binary file (see
        // ERF_InitFromCustomBinary.cpp); the physbc's are needed for the base state's ghost cells
        make_physbcs(lev);
        init_from_custom_binary(lev, elapsed_time);
    } else if ( (solverChoice.init_type == InitType::Uniform        ) ||
                (solverChoice.init_type == InitType::ConstantDensity) ||
                (solverChoice.init_type == InitType::Isentropic     ) ||
                (solverChoice.init_type == InitType::ConstantDensityLinearTheta     ) ||
                (solverChoice.init_type == InitType::MoistBaseState ) ) {
        // Initialize a uniform density/entropy background field and base state
        // based on the problem-specified reference density and temperature

        // The physbc's need the terrain but are needed for initHSE
        make_physbcs(lev);

        // We will initialize the state from the background state so must set that first
        // The choice between constant rho and constant theta will be made inside initHSE
        initHSE(lev);

        // Copy rho and rhotheta from rho_hse and p_hse
        init_from_hse(lev);

        if (lev == 0 && cloud_chamber_config.active &&
            cloud_chamber_config.physical_initialization) {
            MultiFab p0(base_state[lev], make_alias, BaseState::p0_comp, 1);
            const Real p0_min = p0.min(0);
            const Real p0_max = p0.max(0);
            if (ParallelDescriptor::IOProcessor()) {
                Print() << "Cloud Chamber base pressure [Pa]: min=" << p0_min
                        << " max=" << p0_max
                        << " lower-boundary=" << p0_max << "\n";
            }
        }

    } else {
        Abort("Unknown init_type!");
    }

    // Add problem-specific flow features
    //
    // Notes:
    // - This calls init_custom_pert that is defined for each problem
    // - This may modify the base state
    // - The fields set by init_custom_pert are **perturbations** to the
    //   background flow set based on init_type
    if (solverChoice.init_type != InitType::NCFile) {
        init_custom(lev);
    }

    // Ensure that the face-based data are the same on both sides of a periodic domain.
    // The data associated with the lower grid ID is considered the correct value.
    lev_new[Vars::xvel].OverrideSync(geom[lev].periodicity());
    lev_new[Vars::yvel].OverrideSync(geom[lev].periodicity());
    lev_new[Vars::zvel].OverrideSync(geom[lev].periodicity());

    if (solverChoice.spongeChoice.sponge_type == SpongeType::Input_Sponge)
    {
        input_sponge(lev);
    }

    // Initialize turbulent perturbation
    // Automatic controls and uniform refresh first sample winds in Advance,
    // after initialization is complete (also for delayed nests and restarts).
    if (solverChoice.use_perturbation(lev) && !solverChoice.perturbation_auto &&
        !turbPert.uniform_refresh_enabled(lev)) {
        turbPert_resolve_height_bounds(lev);
        turbPert_update(lev, zero);
        if (solverChoice.use_wvel_perturbation(lev)) {
            turbPert_amplitude_w(lev);
        } else if (solverChoice.pert_type[lev] == PerturbationType::CPM) {
            // Only CPM stores an increment [K]. The source and direct perturbations store a
            //    rate [K/s], which is applied over each time step, so they add nothing at the
            //    initial time
            turbPert_amplitude(lev);
        }
    }

    // On a WRFInput/Metgrid level with its own file, init_only runs before
    // init_zphys fills terrain_blanking from the EB volume fractions; until
    // then the allocated mask is one everywhere. Keep the imported winds here
    // and let immersed forcing relax them during time stepping where active.
    if (solverChoice.init_type != InitType::WRFInput &&
        solverChoice.init_type != InitType::Metgrid && immersed_forcing_active(lev)) {
        init_immersed_forcing(lev);
    }
}

// Read in some parameters from inputs file
void
ERF::ReadParameters ()
{
    // Record the inputs table before anything below can modify it.  Every query
    // here and in the classes built afterwards is a queryAdd, which inserts the
    // default it was handed when the key is absent, so this is the only point at
    // which "the key is in the table" still means "the user wrote it".
    user_specified_inputs = ParmParse::getEntries(pp_prefix);

    std::string prob_name = "Undefined";
    ParmParse pp_pn("erf");
    pp_pn.queryAdd("prob_name", prob_name);
    ibseb_params.init_params();
    Print() << "Problem name (from inputs file) is: "
            << " \"" << prob_name << "\" " << std::endl;

    ParmParse pp(pp_prefix);
    ParmParse pp_amr("amr");
    {
        pp.queryAdd("regrid_level_0_on_restart", regrid_level_0_on_restart);
        pp.queryAdd("regrid_int", regrid_int);
        pp.queryAdd("regrid_keep_file_maps", regrid_keep_file_maps);
        pp.queryAdd("check_file", check_file);

        // The regression tests use "amr.restart" and "amr.m_check_int" so we allow
        //    for those or "erf.restart" / "erf.m_check_int". The amr.* values are
        //    queried after the erf.* values and therefore take precedence if both
        //    are specified.
        pp.queryAdd("check_int", m_check_int);
        pp.queryAdd("check_per", m_check_per);
        pp_amr.queryAdd("check_int", m_check_int);
        pp_amr.queryAdd("check_per", m_check_per);

        pp.queryAdd("restart", restart_chkfile);
        pp_amr.queryAdd("restart", restart_chkfile);

        // Verbosity
        pp.queryAdd("v", verbose);
        pp.queryAdd("mg_v", mg_verbose);
        pp.queryAdd("use_fft", use_fft);
#ifndef ERF_USE_FFT
        if (use_fft) {
            Abort("You must build with USE_FFT in order to set use_fft = true in your inputs file");
        }
#endif

        // Check for NaNs?
        pp.queryAdd("check_for_nans", check_for_nans);

        // Frequency of diagnostic output
        pp.queryAdd("sum_interval", sum_interval);
        pp.queryAdd("sum_period"  , sum_per);

        pp.queryAdd("pert_interval", pert_interval);

        // Time step controls
        pp.queryAdd("cfl", cfl);
        pp.queryAdd("substepping_cfl", sub_cfl);
        pp.queryAdd("init_shrink", init_shrink);
        pp.queryAdd("change_max", change_max);
        pp.queryAdd("dt_max_initial", dt_max_initial);
        pp.queryAdd("dt_max", dt_max);

        pp.queryAdd("diffusive_dt_check", diffusive_dt_check);
        pp.queryAdd("diffusive_dt_limit", diffusive_dt_limit);
        const bool diffusive_cfl_given = pp.query("diffusive_cfl", diffusive_cfl);
        if (!(diffusive_cfl > zero && diffusive_cfl <= one)) {
            Abort("erf.diffusive_cfl must be in (0, 1]");
        }
        if (diffusive_cfl_given && !diffusive_dt_check && !diffusive_dt_limit) {
            Abort("erf.diffusive_cfl is used only with erf.diffusive_dt_check = true "
                  "or erf.diffusive_dt_limit = true");
        }

        fixed_dt.resize(max_level+1,-one);
        fixed_fast_dt.resize(max_level+1,-one);

        pp.queryAdd("fixed_dt", fixed_dt[0]);
        pp.queryAdd("fixed_fast_dt", fixed_fast_dt[0]);

        int nlevs_max = max_level + 1;
        istep.resize(nlevs_max, 0);
        if_level_creation_time.resize(nlevs_max, 0.0);
        nsubsteps.resize(nlevs_max, 1);
        rad_interp_from_coarse_pending.resize(nlevs_max, 0);
        rad_fluxes_filled.resize(nlevs_max, 0);
        // This is the default
        for (int lev = 1; lev <= max_level; ++lev) {
            nsubsteps[lev] = MaxRefRatio(lev-1);
        }

        if (max_level > 0) {
            ParmParse pp_erf("erf");
            int count = pp_erf.countval("dt_ref_ratio");
            if (count > 0) {
                Vector<int> nsub;
                nsub.resize(nlevs_max, 0);
                if (count == 1) {
                    pp_erf.queryarr("dt_ref_ratio", nsub, 0, 1);
                    for (int lev = 1; lev <= max_level; ++lev) {
                        nsubsteps[lev] = nsub[0];
                    }
                } else {
                    pp_erf.queryarr("dt_ref_ratio", nsub, 0, max_level);
                    for (int lev = 1; lev <= max_level; ++lev) {
                        nsubsteps[lev] = nsub[lev-1];
                    }
                }
            }
        }

        // Make sure we do this after we have defined nsubsteps above
        for (int lev = 1; lev <= max_level; lev++)
        {
            fixed_dt[lev]      = fixed_dt[lev-1]      / static_cast<Real>(nsubsteps[lev]);
            fixed_fast_dt[lev] = fixed_fast_dt[lev-1] / static_cast<Real>(nsubsteps[lev]);
        }

        pp.queryAdd("fixed_mri_dt_ratio", fixed_mri_dt_ratio);
        pp.queryAdd("fixed_dt_cfl_limit", fixed_dt_cfl_limit);

        // We use this to keep track of how many boxes we read in from WRF initialization
        num_files_at_level.resize(max_level+1,0);

        // We use this to keep track of how many boxes are specified thru the refinement indicators
        num_boxes_at_level.resize(max_level+1,0);
            boxes_at_level.resize(max_level+1);

        // We always have exactly one file at level 0
        num_boxes_at_level[0] = 1;
        boxes_at_level[0].resize(1);
        boxes_at_level[0][0] = geom[0].Domain();

#ifdef ERF_USE_NETCDF
        nc_init_file.resize(max_level+1);
        have_read_nc_init_file.resize(max_level+1);

        // NetCDF wrfinput initialization files -- possibly multiple files at each of multiple levels
        //        but we always have exactly one file at level 0
        for (int lev = 0; lev <= max_level; lev++) {
            const std::string nc_file_names = Concatenate("nc_init_file_",lev,1);
            if (pp.contains(nc_file_names.c_str())) {
                int num_files = pp.countval(nc_file_names.c_str());
                num_files_at_level[lev] = num_files;
                nc_init_file[lev].resize(num_files);
                have_read_nc_init_file[lev].resize(num_files);
                pp.queryarr(nc_file_names.c_str(), nc_init_file[lev],0,num_files);
                for (int j = 0; j < num_files; j++) {
                    Print() << "Reading NC init file names at level " << lev << " and index " << j << " : " << nc_init_file[lev][j] << std::endl;
                    have_read_nc_init_file[lev][j] = 0;
                } // j
            } // if pp.contains
        } // lev

        // NetCDF wrfbdy lateral boundary file
        if (pp.queryAdd("nc_bdy_file", nc_bdy_file)) {
            Print() << "Reading NC bdy file name " << nc_bdy_file << std::endl;
        }

        // NetCDF wrflow lateral boundary file
        if (pp.queryAdd("nc_low_file", nc_low_file)) {
            Print() << "Reading NC low file name " << nc_low_file << std::endl;
        }

        // NetCDF wrflow files for the finer levels, one per level (erf.nc_low_file_<lev>)
        nc_low_file_at_level.resize(max_level+1);
        for (int lev = 1; lev <= max_level; lev++) {
            const std::string nc_low_name = Concatenate("nc_low_file_",lev,1);
            if (pp.query(nc_low_name.c_str(), nc_low_file_at_level[lev])) {
                Print() << "Reading NC low file name at level " << lev << " : "
                        << nc_low_file_at_level[lev] << std::endl;
            }
        }

#endif

        // Options for vertical interpolation of met_em*.nc data.
        pp.queryAdd("metgrid_debug_quiescent",  metgrid_debug_quiescent);
        pp.queryAdd("metgrid_debug_isothermal", metgrid_debug_isothermal);
        pp.queryAdd("metgrid_debug_dry",        metgrid_debug_dry);
        pp.queryAdd("metgrid_debug_psfc",       metgrid_debug_psfc);
        pp.queryAdd("metgrid_debug_msf",        metgrid_debug_msf);
        pp.queryAdd("metgrid_interp_theta",     metgrid_interp_theta);
        pp.queryAdd("metgrid_basic_linear",     metgrid_basic_linear);
        pp.queryAdd("metgrid_use_below_sfc",    metgrid_use_below_sfc);
        pp.queryAdd("metgrid_use_sfc",          metgrid_use_sfc);
        pp.queryAdd("metgrid_retain_sfc",       metgrid_retain_sfc);
        pp.queryAdd("metgrid_proximity",        metgrid_proximity);
        pp.queryAdd("metgrid_order",            metgrid_order);
        pp.queryAdd("metgrid_force_sfc_k",      metgrid_force_sfc_k);

        // Options for boundary file.
        // NOTE: write_erfbdy is deliberately NOT parsed here.  Its default depends on
        //       solverChoice.init_type, which is not known until init_params() runs
        //       below, so it is parsed further down once that default has been chosen.
        pp.queryAdd("erfbdy_file",              erfbdy_file);
        pp.queryAdd("use_erfbdy",               use_erfbdy);

        PlotFileType plotfile3d_type_temp = PlotFileType::None;
        pp.query_enum_case_insensitive("plotfile_type"  ,plotfile3d_type_temp);
        pp.query_enum_case_insensitive("plotfile_type_1",plotfile3d_type_1);
        pp.query_enum_case_insensitive("plotfile_type_2",plotfile3d_type_2);

        PlotFileType plotfile2d_type_temp = PlotFileType::None;
        pp.query_enum_case_insensitive("plotfile2d_type"  ,plotfile2d_type_temp);
        pp.query_enum_case_insensitive("plotfile2d_type_1",plotfile2d_type_1);
        pp.query_enum_case_insensitive("plotfile2d_type_2",plotfile2d_type_2);
        //
        // This option is for backward consistency -- if only plotfile_type is set,
        //     then it will be used for both 1 and 2 if and only if they are not set
        //
        // Default is native amrex if no type is specified
        //
        if (plotfile3d_type_temp == PlotFileType::None) {
            if (plotfile3d_type_1 == PlotFileType::None) {
                plotfile3d_type_1  = PlotFileType::Amrex;
            }
            if (plotfile3d_type_2 == PlotFileType::None) {
                plotfile3d_type_2  = PlotFileType::Amrex;
            }
        } else {
            if (plotfile3d_type_1 == PlotFileType::None) {
                plotfile3d_type_1  = plotfile3d_type_temp;
            } else {
                Abort("You must set either plotfile_type or plotfile_type_1, not both");
            }
            if (plotfile3d_type_2 == PlotFileType::None) {
                plotfile3d_type_2  = plotfile3d_type_temp;
            } else {
                Abort("You must set either plotfile_type or plotfile_type_2, not both");
            }
        }
        if (plotfile2d_type_temp == PlotFileType::None) {
            if (plotfile2d_type_1 == PlotFileType::None) {
                plotfile2d_type_1  = PlotFileType::Amrex;
            }
            if (plotfile2d_type_2 == PlotFileType::None) {
                plotfile2d_type_2  = PlotFileType::Amrex;
            }
        } else {
            if (plotfile2d_type_1 == PlotFileType::None) {
                plotfile2d_type_1  = plotfile2d_type_temp;
            } else {
                Abort("You must set either plotfile2d_type or plotfile2d_type_1, not both");
            }
            if (plotfile2d_type_2 == PlotFileType::None) {
                plotfile2d_type_2  = plotfile2d_type_temp;
            } else {
                Abort("You must set either plotfile2d_type or plotfile2d_type_2, not both");
            }
        }
#ifndef ERF_USE_NETCDF
        if (plotfile3d_type_1 == PlotFileType::Netcdf ||
            plotfile3d_type_2 == PlotFileType::Netcdf ||
            plotfile2d_type_1 == PlotFileType::Netcdf ||
            plotfile2d_type_2 == PlotFileType::Netcdf) {
            Abort("Plotfile type = Netcdf is not allowed without USE_NETCDF = TRUE");
        }
#endif

        pp.queryAdd("plot_file_1"  ,   plot3d_file_1);
        pp.queryAdd("plot_file_2"  ,   plot3d_file_2);
        pp.queryAdd("plot2d_file_1",   plot2d_file_1);
        pp.queryAdd("plot2d_file_2",   plot2d_file_2);

        pp.queryAdd("plot_int_1"   , m_plot3d_int_1);
        pp.queryAdd("plot_int_2"   , m_plot3d_int_2);
        pp.queryAdd("plot_per_1"   , m_plot3d_per_1);
        pp.queryAdd("plot_per_2"   , m_plot3d_per_2);

        pp.queryAdd("plot2d_int_1" , m_plot2d_int_1);
        pp.queryAdd("plot2d_int_2" , m_plot2d_int_2);
        pp.queryAdd("plot2d_per_1",  m_plot2d_per_1);
        pp.queryAdd("plot2d_per_2",  m_plot2d_per_2);

        // Write the 3D/2D plotfiles and subvolumes at the restart time (they then resume
        // their schedules); off, a restart writes nothing until the next scheduled output
        pp.queryAdd("plot_file_on_restart", plot_file_on_restart);

        // Abort on an invalid cloud-optics or cloudy-PBL setting now, not at the first Plot2D write
        cloud_optics_parameters = plotfile2d::parse_cloud_optics_parameters();
        cloudy_pbl_parameters = plotfile2d::parse_cloudy_pbl_parameters();

#ifdef ERF_USE_FIRE
        // The engine's own fire plotfile, on the 3D plotfile schedule unless
        // the deck gives one of its own
        for (const char* old_key : {"fire_plot_file", "fire_plot_int", "fire_plot_per"}) {
            if (pp.contains(old_key)) {
                Abort(std::string("erf.") + old_key + " is now erf.fire." + std::string(old_key).substr(5));
            }
        }
        {
            ParmParse pp_fire("erf.fire");
            pp_fire.query("plot_file", m_fire_plot_file);
            const bool int_given = pp_fire.query("plot_int", m_fire_plot_int);
            const bool per_given = pp_fire.query("plot_per", m_fire_plot_per);
            if (!int_given && !per_given) {
                m_fire_plot_int = m_plot3d_int_1;
                m_fire_plot_per = m_plot3d_per_1;
            }
        }
#endif
#ifdef ERF_USE_FLOOD
        // The engine's own flood plotfile, on the 3D plotfile schedule unless
        // the deck gives one of its own
        {
            ParmParse pp_flood("erf.flood");
            pp_flood.query("plot_file", m_flood_plot_file);
            const bool int_given = pp_flood.query("plot_int", m_flood_plot_int);
            const bool per_given = pp_flood.query("plot_per", m_flood_plot_per);
            if (!int_given && !per_given) {
                m_flood_plot_int = m_plot3d_int_1;
                m_flood_plot_per = m_plot3d_per_1;
            }
        }
#endif

        pp.queryAdd("subvol_file",   subvol_file);

        // Should we use format like plt1970-01-01_00:00:Real(00.000000) (if true) or plt00001 (if false)
        pp.queryAdd("use_real_time_in_pltname", use_real_time_in_pltname);

        // If use_real_time_in_pltname is false, how many digits should we use for the timestep?
        pp.queryAdd("file_name_digits", file_name_digits);

        // Default if subvol_int not specified
        m_subvol_int.resize(1); m_subvol_int[0] = -1;
        m_subvol_per.resize(1); m_subvol_per[0] = -one;
        last_subvol_step.resize(1);
        last_subvol_time.resize(1);

        int nsi = pp.countval("subvol_int");
        int nsr = pp.countval("subvol_per");

        // We must specify only subvol_int OR subvol_per
        AMREX_ALWAYS_ASSERT (!(nsi > 0 && nsr > 0));

        int nsub = -1;
        if (nsi > 0 || nsr > 0) {
            ParmParse pp_sv("erf.subvol");
            int n1 = pp_sv.countval("origin"); int n2 = pp_sv.countval("nxnynz"); int n3 = pp_sv.countval("dxdydz");
            if (n1 != n2 || n1 != n3 || n2 != n3) {
                Abort("WriteSubvolume: must have same number of entries in origin, nxnynz, and dxdydz.");
            }
            if ( n1%AMREX_SPACEDIM != 0) {
                Abort("WriteSubvolume: origin, nxnynz, and dxdydz must have multiples of AMReX_SPACEDIM");
            }
            nsub = n1/AMREX_SPACEDIM;
            last_subvol_step.resize(nsub);
            last_subvol_time.resize(nsub);
            m_subvol_int.resize(nsub);
            m_subvol_per.resize(nsub);
        }

        if (nsi > 0) {
            for (int i = 0; i < nsub; i++) m_subvol_per[i] = -one;
            if ( nsi == 1) {
                m_subvol_int[0] = -1;
                pp.get("subvol_int" , m_subvol_int[0]);
                // A single value applies to every subdomain
                for (int i = 1; i < nsub; i++) m_subvol_int[i] = m_subvol_int[0];
            } else if ( nsi == nsub) {
                pp.getarr("subvol_int" , m_subvol_int);
            } else {
                Abort("There must either be a single value of subvol_int or one for every subdomain");
            }
        }

        if (nsr > 0) {
            for (int i = 0; i < nsub; i++) m_subvol_int[i] = -1;
            if ( nsr == 1) {
                m_subvol_per[0] = -one;
                pp.get("subvol_per" , m_subvol_per[0]);
                // A single value applies to every subdomain
                for (int i = 1; i < nsub; i++) m_subvol_per[i] = m_subvol_per[0];
            } else if ( nsr == nsub) {
                pp.getarr("subvol_per" , m_subvol_per);
            } else {
                Abort("There must either be a single value of subvol_per or one for every subdomain");
            }
        }

        // NOTE: the subvolume variable list is *not* selected here.  Choosing which
        //       "rhoQn" components exist needs the microphysics interface, and that
        //       is constructed after ReadParameters() returns, so setSubVolVariables
        //       is called alongside setPlotVariables in the ERF constructor.

        pp.queryAdd("plot_face_vels",m_plot_face_vels);
        pp.queryAdd("plot_face_perturbations",m_plot_face_perturbations);
        pp.queryAdd("plot_face_terrain_blanking",m_plot_face_terrain_blanking);
        if (m_plot_face_perturbations && !m_plot_face_vels) {
            Abort("erf.plot_face_perturbations requires erf.plot_face_vels = true");
        }

        if ( (m_plot3d_int_1 > 0 && m_plot3d_per_1 > 0) ||
             (m_plot3d_int_2 > 0 && m_plot3d_per_2 > zero) ) {
            Abort("Must choose only one of plot_int or plot_per");
        }
        if ( (m_plot2d_int_1 > 0 && m_plot2d_per_1 > 0) ||
             (m_plot2d_int_2 > 0 && m_plot2d_per_2 > zero) ) {
            Abort("Must choose only one of plot_int or plot_per");
        }

        pp.queryAdd("profile_int", profile_int);
        pp.queryAdd("destag_profiles", destag_profiles);

        pp.queryAdd("plot_lsm", plot_lsm);

#ifdef ERF_USE_NETCDF
        pp.queryAdd("plot_rad", plot_rad);
#endif
        pp.queryAdd("profile_rad_int", rad_datalog_int);

        // The 1D NetCDF column output has been removed
        int output_1d_column = 0;
        pp.query("output_1d_column", output_1d_column);
        if (output_1d_column) {
            amrex::Error("erf.output_1d_column is no longer supported; the 1D column output was removed");
        }

        // Sampler output frequency, and the elapsed time [s] before which a sampler writes nothing
        pp.queryAdd("line_sampling_per", line_sampling_per);
        pp.queryAdd("line_sampling_interval", line_sampling_interval);
        pp.queryAdd("line_sampling_start_time", line_sampling_start_time);
        pp.queryAdd("plane_sampling_per", plane_sampling_per);
        pp.queryAdd("plane_sampling_interval", plane_sampling_interval);
        pp.queryAdd("plane_sampling_start_time", plane_sampling_start_time);
        pp.queryAdd("station_sampling_per", station_sampling_per);
        pp.queryAdd("station_sampling_interval", station_sampling_interval);
        pp.queryAdd("station_sampling_start_time", station_sampling_start_time);
        auto require_finite = [&] (const std::string& name, double t) {
            if (!std::isfinite(t)) { amrex::Abort(pp_prefix + "." + name + " must be finite"); }
        };
        require_finite("line_sampling_start_time",    line_sampling_start_time);
        require_finite("plane_sampling_start_time",   plane_sampling_start_time);
        require_finite("station_sampling_start_time", station_sampling_start_time);

        // Specify information about outputting planes of data
        pp.queryAdd("output_bndry_planes", output_bndry_planes);
        pp.queryAdd("bndry_output_planes_interval", bndry_output_planes_interval);
        pp.queryAdd("bndry_output_planes_per", bndry_output_planes_per);
        pp.queryAdd("bndry_output_start_time", bndry_output_planes_start_time);

        // Specify whether ingest boundary planes of data
        pp.queryAdd("input_bndry_planes", input_bndry_planes);

        // Query the total width for wrfbdy interior ghost cells
        pp.queryAdd("real_width", real_width);

        // If using real boundaries, do we extrapolate w (or set to 0)
        pp.queryAdd("real_extrap_w", real_extrap_w);

        // Query the set and total widths for crse-fine interior ghost cells
        pp.queryAdd("cf_width", cf_width);
        pp.queryAdd("cf_set_width", cf_set_width);
        pp.queryAdd("perturbational_interpolation", perturbational_interp);
        pp.queryAdd("perturbational_average_down", perturbational_avgdown);

        // AmrMesh iterate on grids?
        bool iterate(true);
        pp_amr.queryAdd("iterate_grids",iterate);
        if (!iterate) SetIterateToFalse();
    }

#ifdef ERF_USE_PARTICLES
    readTracersParams();
#endif

    solverChoice.init_params(max_level,pp_prefix);

    bool land_from_level0 = false;
    ParmParse("erf").query("noahmp_land_from_level0", land_from_level0);
    if (land_from_level0 && solverChoice.lsm_type != LandSurfaceType::NOAHMP) {
        Abort("erf.noahmp_land_from_level0 = true needs erf.land_surface_model = NOAHMP");
    }

    // A wrflowinp file and the custom binary surface files would both give the surface layer its SST
    if (!nc_low_file.empty() && solverChoice.custom_binary_surface_forcing) {
        Abort("erf.nc_low_file and erf.custom_binary.surface_forcing both give the SST; use one of them");
    }

    m_mass_source = MassSource::from_inputs();
    if (m_mass_source) {
        for (int lev = 0; lev <= max_level; ++lev) {
            if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
                amrex::Abort("erf.mass_source needs erf.compressibility_type = FullyCompressible at every "
                             "level: the anelastic and pseudo-incompressible projections do not admit a mass source");
            }
        }
        // The region is measured up from the bottom of the terrain-fitted (or flat) grid, and
        // its volume is computed once per set of grids
        if (solverChoice.terrain_type == TerrainType::EB ||
            solverChoice.terrain_type == TerrainType::ImmersedForcing ||
            solverChoice.terrain_type == TerrainType::MovingFittedMesh) {
            amrex::Abort("erf.mass_source is not supported with erf.terrain_type = EB, ImmersedForcing "
                         "or MovingFittedMesh");
        }
        const auto plo = Geom(0).ProbLoArray();
        const auto phi = Geom(0).ProbHiArray();
        if (m_mass_source->x0() < plo[0] || m_mass_source->x0() > phi[0] ||
            m_mass_source->y0() < plo[1] || m_mass_source->y0() > phi[1]) {
            amrex::Abort("erf.mass_source.center is outside the domain");
        }
        if (!solverChoice.transport_scalar) {
            amrex::Print() << "WARNING: erf.transport_scalar = false: the passive scalar is not evolved, "
                           << "so the mass-source tracer is not added" << std::endl;
        }
    }

    // SurfaceModel output is opt-in for single-provider runs.  When both
    // providers are active, retain the useful combined diagnostic output
    // by default, while allowing an explicit false to disable it.
    bool urban_active = false;
    for (const int enabled : solverChoice.urban_enabled_lev) {
        urban_active = urban_active || (enabled != 0);
    }
    plot_surfmodel = solverChoice.lsm_type != LandSurfaceType::None &&
                     solverChoice.urban_type != UrbanType::None &&
                     urban_active;
    pp.queryAdd("plot_surfmodel", plot_surfmodel);

    // Implicit acoustic substepping inverts one tridiagonal system per column, so it is
    // only well posed if no column is chopped between boxes.  That does not require one
    // box per column: a level may have several boxes over the same (i,j) -- as it does
    // where the refined region is a staircase in z, or covers two separate layers -- as
    // long as they do not touch, so that each contiguous run of cells in the column is
    // solved by itself.  What must not happen is two boxes sharing a face normal to z,
    // which would split one column into pieces solved separately, with spurious internal
    // boundaries at the seam and an answer that depends on the decomposition.
    // amr.no_box_split_dir = 2 -- the ERF default, set in add_par -- is what rules that
    // out: the grid generator merges the boxes it makes along z, so no two of them share
    // a face normal to z.  Refuse to run with any other value while a level substeps
    // implicitly.
    for (int lev = 0; lev <= max_level; lev++) {
        if ( (solverChoice.timestepping_type[lev] == TimesteppingType::RK3_ImplicitSubstep) &&
             (no_box_split_dir != 2) )
        {
            Abort("erf.timestepping_type = RK3_ImplicitSubstep at level " + std::to_string(lev) +
                  " requires amr.no_box_split_dir = 2 (the ERF default), so that no two grids "
                  "share a face normal to z: the implicit substep solve inverts one tridiagonal "
                  "system per column, and a column chopped at such a seam would instead be "
                  "solved in pieces, giving an answer that depends on the grid decomposition.  "
                  "(Boxes stacked over the same column are fine as long as they do not touch.)  "
                  "Either remove amr.no_box_split_dir = " +
                  std::to_string(no_box_split_dir) + " from the inputs file, or set "
                  "erf.timestepping_type = RK3_NoSubstepping.");
        }
    }

    // A moving mesh advances its base state column by column, with a bottom-face flux
    // extrapolated from the three lowest cells of the box, and erf_substep_MT takes the bottom
    // of the box as the moving surface; both need every grid to span the full height of the
    // domain.  A moving mesh has only level 0 (amr.max_level = 0), whose grids cover the
    // domain, so amr.no_box_split_dir = 2 (the default) gives exactly that.
    if (solverChoice.terrain_type == TerrainType::MovingFittedMesh) {
        if (no_box_split_dir != 2) {
            Abort("erf.terrain_type = MovingFittedMesh requires amr.no_box_split_dir = 2 (the ERF "
                  "default), so that every grid spans the full height of the domain; remove "
                  "amr.no_box_split_dir = " + std::to_string(no_box_split_dir) + " from the inputs file.");
        }
        if (geom[0].Domain().length(2) < 3) {
            Abort("erf.terrain_type = MovingFittedMesh requires at least 3 cells in z (amr.n_cell)");
        }
    }

    // Set a default value for write_erfbdy following these rules.
    // Prioritize write_erfbdy provided by user.
    // write_erfbdy must be false for restarts.
    // write_erfbdy defaults to true for clean starts of the metgrid pathway, which
    //     requires the erfbdy file in order to restart.
    // write_erfbdy defaults to false for the wrfinput pathway, which reads the boundary
    //     data from the wrfbdy file named in the inputs file as the data are needed, and
    //     which stores the boundary data in the checkpoint file when it writes one.
    //
    // The context-dependent default is chosen FIRST and the user's value is parsed on
    // top of it, so that "did the user set this" never has to be asked.  It must not be
    // asked: this used to test ParmParse::contains("write_erfbdy") after the key had
    // already been parsed with queryAdd up in the metgrid block, and queryAdd inserts
    // the default into the global table on a miss.  contains() was therefore always
    // true, the metgrid/WRFInput default below never fired, no erfbdy was written on a
    // clean start, and the following restart aborted in ReadCheckpointFile.
    {
        ParmParse pp_erfbdy(pp_prefix);
        const bool is_restart = !restart_chkfile.empty();
        if (!is_restart && (solverChoice.init_type == InitType::Metgrid)) {
            write_erfbdy = true;
        }

        // A value given in the inputs file overrides the default chosen above.
        pp_erfbdy.queryAdd("write_erfbdy", write_erfbdy);

        if (is_restart && write_erfbdy) {
            Abort("Cannot set erf.write_erfbdy = true during restart. erfbdy should only be written during initial runs.");
        }
    }

    {
        ParmParse pp_no_prefix;  // Traditionally, max_step and stop_time do not have prefix.
        pp_no_prefix.queryAdd("max_step", max_step);
        if (max_step < 0) {
            max_step = std::numeric_limits<int>::max();
        }

        std::string start_datetime, stop_datetime;
        if (pp_no_prefix.queryAdd("start_datetime", start_datetime)) {
            if (start_datetime.length() == 16) { // YYYY-MM-DD HH:MM
                start_datetime += ":00"; // add seconds
            }
            if (start_datetime.length() != 19) {
                Abort("Got start_datetime = \"" + start_datetime +
                      "\", format should be " + datetime_format);
            }
            start_time = static_cast<double>(getEpochTime(start_datetime, datetime_format));

#ifdef ERF_USE_NETCDF
            if (solverChoice.init_type == InitType::WRFInput) {
                // This is the start time as written in the wrfinput file
                double start_time_from_wrfinput = read_start_time_from_wrfinput(0, nc_init_file[0][0]);
                if (start_time != start_time_from_wrfinput) {
                    amrex::Print() << "start_datetime from inputs file = "       << start_time <<
                                      " does not match SIMULATION START DATE from wrfinput = " <<
                                       start_time_from_wrfinput << std::endl;
                    amrex::Abort();
                }
            } else if (solverChoice.init_type == InitType::Metgrid) {
                // This is the start time as written in the metgrid file
                double start_time_from_metgrid = read_start_time_from_metgrid(0, nc_init_file[0][0]);
                if (start_time != start_time_from_metgrid) {
                    amrex::Print() << "start_datetime from inputs file = "       << start_time <<
                                      " does not match SIMULATION START DATE from metgrid = " <<
                                       start_time_from_metgrid << std::endl;
                    amrex::Abort();
                }
            }
#endif
            Print() << "Start datetime   : " << start_datetime << std::endl;

            use_datetime = true;

        } else {

#ifdef ERF_USE_NETCDF
            if (solverChoice.init_type == InitType::WRFInput) {
                // This is the start time as written in the wrfinput file
                double start_time_from_wrfinput = read_start_time_from_wrfinput(0, nc_init_file[0][0]);
                start_time = start_time_from_wrfinput;

                use_datetime = true;

                if (pp_no_prefix.query("start_time", start_time)) {
                    amrex::Print() << "start_time should not be set from inputs file; we are reading SIMULATION START DATE from wrfinput" << std::endl;
                    amrex::Abort();
                }
            } else if (solverChoice.init_type == InitType::Metgrid) {
                // This is the start time as written in the metgrid file
                double start_time_from_metgrid = read_start_time_from_metgrid(0, nc_init_file[0][0]);
                start_time = start_time_from_metgrid;

                use_datetime = true;

                if (pp_no_prefix.query("start_time", start_time)) {
                    amrex::Print() << "start_time should not be set from inputs file; we are reading SIMULATION START DATE from metgrid" << std::endl;
                    amrex::Abort();
                }
            }
#endif
        }

        if (pp_no_prefix.queryAdd("stop_datetime", stop_datetime)) {
            if (stop_datetime.length() == 16) { // YYYY-MM-DD HH:MM
                stop_datetime += ":00"; // add seconds
            }
            if (stop_datetime.length() != 19) {
                Abort("Got stop_datetime = \"" + stop_datetime +
                      "\", format should be " + datetime_format);
            }

            stop_time = static_cast<double>(getEpochTime(stop_datetime, datetime_format));
            Print() << "Stop  datetime : " << stop_datetime << std::endl;

        } else {

            // stop_time already defaults to numeric_limits<double>::max(), which no user
            // would type, so it serves as its own sentinel and we can test the value
            // instead of the queryAdd return value (which only reports whether the key
            // existed before this call).
            pp_no_prefix.queryAdd("stop_time", stop_time);
            if (stop_time < std::numeric_limits<double>::max()) {
                Print() << "Maximum simulation length based on stop_time: " << stop_time << " s (elapsed) " << std::endl;
                amrex::Print() <<" Adding stop time " << stop_time << " to start_time " << start_time << std::endl;
                stop_time += start_time;
            }
        }
    }

#ifndef ERF_USE_NETCDF
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(( (solverChoice.init_type != InitType::WRFInput) &&
                                       (solverChoice.init_type != InitType::Metgrid ) &&
                                       (solverChoice.init_type != InitType::NCFile  )  ),
                                     "init_type cannot be 'WRFInput', 'Metgrid' or 'NCFile' if we don't build with netcdf!");
#endif

    // Query the canopy model parameters
    {
        std::string forestfile;
        std::string forest_lai_file, forest_height_file, forest_cd_file;

        bool requested_forest_drag = false;
        bool has_forest_drag_switch = pp.query("do_forest_drag", requested_forest_drag);

        bool has_forest_file   = pp.query("forest_file",        forestfile);
        bool has_forest_lai    = pp.query("forest_lai_file",    forest_lai_file);
        bool has_forest_height = pp.query("forest_height_file", forest_height_file);
        bool has_forest_cd     = pp.query("forest_cd_file",     forest_cd_file);

        // Optional constant drag coefficient (alternative to forest_cd_file)
        Real forest_cd_const = -1.0;
        bool has_forest_cd_const = pp.query("forest_cd", forest_cd_const);

        if (has_forest_cd && has_forest_cd_const) {
            Abort("Cannot specify both 'forest_cd_file' and 'forest_cd'. Choose one.");
        }

        int  forest_tree_type = 1;
        Real forest_laimax    = 0.8;
        pp.query("forest_tree_type", forest_tree_type);
        pp.query("forest_laimax",    forest_laimax);

        if (has_forest_file && (has_forest_lai || has_forest_height || has_forest_cd || has_forest_cd_const)) {
            Abort("Cannot specify both 'forest_file' and gridded forest options. Choose one mode.");
        }

        if (has_forest_file) {
            solverChoice.do_forest_drag = true;
            for (int lev = 0; lev <= max_level; ++lev) {
                m_forest_drag[lev] = std::make_unique<ForestDrag>(forestfile);
            }
            Print() << "ForestDrag: Using discrete patch mode with file: " << forestfile << "\n";

        } else if (has_forest_lai && has_forest_height && has_forest_cd) {
            // Gridded NC mode with Cd from file
            solverChoice.do_forest_drag = true;
            for (int lev = 0; lev <= max_level; ++lev) {
                m_forest_drag[lev] = std::make_unique<ForestDrag>(
                    forest_lai_file, forest_height_file, forest_cd_file,
                    forest_tree_type, forest_laimax);
            }
            Print() << "ForestDrag: Using gridded NetCDF mode\n"
                    << "  LAI file: " << forest_lai_file << "\n"
                    << "  Height file: " << forest_height_file << "\n"
                    << "  Cd file: " << forest_cd_file << "\n"
                    << "  Tree type: " << forest_tree_type << "\n"
                    << "  LAImax: " << forest_laimax << "\n";

        } else if (has_forest_lai && has_forest_height && has_forest_cd_const) {
            // Gridded NC mode with constant Cd
            solverChoice.do_forest_drag = true;
            for (int lev = 0; lev <= max_level; ++lev) {
                m_forest_drag[lev] = std::make_unique<ForestDrag>(
                    forest_lai_file, forest_height_file, forest_cd_const,
                    forest_tree_type, forest_laimax);
            }
            Print() << "ForestDrag: Using gridded NetCDF mode with constant Cd=" << forest_cd_const << "\n"
                    << "  LAI file: " << forest_lai_file << "\n"
                    << "  Height file: " << forest_height_file << "\n"
                    << "  Tree type: " << forest_tree_type << "\n"
                    << "  LAImax: " << forest_laimax << "\n";

        } else if (has_forest_lai || has_forest_height || has_forest_cd || has_forest_cd_const) {
            Abort("Gridded forest mode requires forest_lai_file, forest_height_file, "
                  "and either forest_cd_file or forest_cd.");
        }

        if (has_forest_drag_switch && requested_forest_drag != solverChoice.do_forest_drag) {
            Abort("'do_forest_drag' must be true when a complete forest configuration is "
                  "provided, and false when no forest configuration is provided.");
        }

        if ((solverChoice.forest_biophysics || solverChoice.forest_biophysics_heat) &&
            !solverChoice.do_forest_drag) {
            Abort("Forest biophysics was requested (forest_biophysics=" +
                  std::string(solverChoice.forest_biophysics ? "true" : "false") +
                  ", forest_biophysics_heat=" +
                  std::string(solverChoice.forest_biophysics_heat ? "true" : "false") +
                  ") but no complete forest configuration was supplied. Provide "
                  "forest_lai_file, forest_height_file, and forest_cd or forest_cd_file.");
        }

        bool keqn_on_every_level = true;
        bool implicit_diss_on_every_level = true;
        for (int lev = 0; lev <= max_level; ++lev) {
            keqn_on_every_level = keqn_on_every_level &&
                                  (solverChoice.turbChoice[lev].rans_type == RANSType::kEqn);
            implicit_diss_on_every_level = implicit_diss_on_every_level &&
                                           solverChoice.turbChoice[lev].implicit_tke_dissipation;
        }
        solverChoice.canopyTurb.check_config(solverChoice.do_forest_drag, keqn_on_every_level,
                                             implicit_diss_on_every_level);

    }

    // If init from WRFInput or Metgrid make sure a valid file name is present at level zero
    // We allow for the possibility that finer levels may use native refinement rather than reading from a file
    if ((solverChoice.init_type == InitType::WRFInput) ||
        (solverChoice.init_type == InitType::Metgrid)  ||
        (solverChoice.init_type == InitType::NCFile) ) {
        int num_files = static_cast<int>(nc_init_file[0].size());
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(num_files>0, "A file name must be present at level 0 for init type WRFInput, Metgrid or NCFile.");
        for (int j = 0; j < num_files; j++) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!nc_init_file[0][j].empty(), "Valid file name must be present at level 0 for init type WRFInput, Metgrid or NCFile.");
        } //j

        // Fail here, rather than inside the NetCDF calls, if any of the files we have been
        // given don't actually exist -- this way the user is told which name is at fault
        for (int lev = 0; lev < static_cast<int>(nc_init_file.size()); lev++) {
            for (int j = 0; j < static_cast<int>(nc_init_file[lev].size()); j++) {
                const std::string& fname = nc_init_file[lev][j];
                if (!fname.empty() && !FileSystem::Exists(fname)) {
                    Abort("Could not find the file \"" + fname + "\" given as erf.nc_init_file_" +
                          std::to_string(lev) + " (entry " + std::to_string(j) + ")");
                }
            } // j
        } // lev
    } // InitType

    // When each nest starts, now that its file is known to exist
    set_nest_start_times();

    // Same check for the lateral (wrfbdy) and lower (wrflow) boundary files, which are
    // used whenever a name has been given for them
    if (!nc_bdy_file.empty() && !FileSystem::Exists(nc_bdy_file)) {
        Abort("Could not find the file \"" + nc_bdy_file + "\" given as erf.nc_bdy_file");
    }

    if (!nc_low_file.empty() && !FileSystem::Exists(nc_low_file)) {
        Abort("Could not find the file \"" + nc_low_file + "\" given as erf.nc_low_file");
    }

    // A wrflow file for a level > 0 replaces, for that level, the SST/TSK it would otherwise
    // take from its parent, so it needs level 0's file to be in use and an init file of its
    // own to say where the level is; its times are checked against level 0's when it is read
    for (int lev = 1; lev < static_cast<int>(nc_low_file_at_level.size()); lev++) {
        const std::string& fname = nc_low_file_at_level[lev];
        if (fname.empty()) { continue; }
        const std::string key = "erf.nc_low_file_" + std::to_string(lev);
        if (!FileSystem::Exists(fname)) {
            Abort("Could not find the file \"" + fname + "\" given as " + key);
        }
        if (nc_low_file.empty()) {
            Abort(key + " is given but erf.nc_low_file (the wrflow file for level 0) is not");
        }
        if (solverChoice.init_type != InitType::WRFInput || !has_own_init_file(lev)) {
            Abort(key + " requires erf.init_type = WRFInput and erf.nc_init_file_" +
                  std::to_string(lev) + " for that level");
        }
        if (nc_init_file[lev].size() != 1) {
            Abort(key + " is only supported for a level with a single init file (erf.nc_init_file_" +
                  std::to_string(lev) + " has " + std::to_string(nc_init_file[lev].size()) + ")");
        }
    }

    // A level that reads its own init file but has no wrflow file of its own takes every SST/TSK
    // time slice from its parent, starting with the first -- replacing what it read from its file
    if (!nc_low_file.empty() && solverChoice.init_type == InitType::WRFInput) {
        for (int lev = 1; lev <= max_level; lev++) {
            if (has_own_init_file(lev) && !has_own_low_file(lev)) {
                Print() << "WARNING: no wrflow file was provided for level " << lev
                        << " (erf.nc_low_file_" << lev << "): its SST and TSK will be interpolated from level "
                        << lev-1 << " at every time, starting at the beginning of the run, instead of being "
                        << "taken from erf.nc_init_file_" << lev << std::endl;
            }
        }
    }

    // What type of land surface model to use
    // NOTE: Must be checked after init_params
    if (solverChoice.lsm_type == LandSurfaceType::SLM) {
        lsm.SetModel<SLM>();
        Print() << "SLM land surface model!\n";
#ifdef ERF_USE_NOAHMP
    } else if (solverChoice.lsm_type == LandSurfaceType::NOAHMP) {
        lsm.SetModel<NOAHMP>();
        Print() << "Noah-MP land surface model!\n";
#endif
    } else if (solverChoice.lsm_type == LandSurfaceType::None) {
        lsm.SetModel<NullSurf>();
        Print() << "Null land surface model!\n";
    } else {
        Abort("Dont know this LandSurfaceType!") ;
    }

#ifdef ERF_USE_NETCDF
    if (solverChoice.init_type == InitType::WRFInput) {
        init_wrf_nest_hierarchy();
        lsm.Set_WRF_Nest_Hierarchy(&wrf_nest_hierarchy);
        lsm.Set_Nest_Start_Times(&nc_init_file_start);
    }
#endif

    urban.ReSize(max_level+1, solverChoice.urban_enabled_lev);
    urban.SetModel<NullUrban>();

    if (verbose > 0) {
        solverChoice.display(max_level,pp_prefix);
    }

    ParameterSanityChecks();

    // The fixed dt as the inputs give it, kept for the checkpoint once the CFL limit lowers it
    fixed_dt_input      = fixed_dt;
    fixed_fast_dt_input = fixed_fast_dt;
}

/**
 * erf.advance_atmosphere = false holds the state of the atmosphere: abort on the inputs that
 * need it to advance, or that would put a source into it. Called once the couplers exist.
 */
void
ERF::CheckAdvanceAtmosphere () const
{
    if (solverChoice.advance_atmosphere) { return; }

    if (fixed_dt[0] <= zero) {
        Abort("erf.advance_atmosphere = false needs erf.fixed_dt: no flow is advanced, so there is"
              " no CFL limit to set the time step from");
    }
    if (max_level > 0) {
        Abort("erf.advance_atmosphere = false needs amr.max_level = 0: the held state is not"
              " exchanged between levels");
    }
    // Data that ERF::timeStep and ERF::Evolve would still read each step and put into the state
    if (solverChoice.use_real_bcs) {
        Abort("erf.advance_atmosphere = false cannot be combined with erf.use_real_bcs = true: the"
              " boundary data would change the held state");
    }
    if (input_bndry_planes) {
        Abort("erf.advance_atmosphere = false cannot be combined with erf.input_bndry_planes = true:"
              " the boundary planes would change the held state");
    }
    if (solverChoice.custom_binary_lateral_forcing || solverChoice.custom_binary_surface_forcing) {
        Abort("erf.advance_atmosphere = false cannot be combined with erf.custom_binary.lateral_forcing"
              " or erf.custom_binary.surface_forcing: the forcing data would change the held state");
    }
    // The mesh heights are advanced in the step of the atmosphere
    if (solverChoice.terrain_type == TerrainType::MovingFittedMesh) {
        Abort("erf.advance_atmosphere = false cannot be combined with erf.terrain_type ="
              " MovingFittedMesh: the mesh is moved in the step of the atmosphere, which does not run");
    }
    // Output that is accumulated inside the step that does not run
    if (solverChoice.compute_mean_vars) {
        Abort("erf.advance_atmosphere = false cannot be combined with erf.compute_mean_vars = true:"
              " the interval means are accumulated in the step of the atmosphere, which does not run");
    }
    if (solverChoice.time_avg_vel) {
        Abort("erf.advance_atmosphere = false cannot be combined with erf.time_avg_vel = true:"
              " the average is accumulated in the step of the atmosphere, which does not run");
    }
    // The bin microphysics follows each step of the atmosphere from start to end
    if (sbm_state_manager) {
        Abort("erf.advance_atmosphere = false cannot be combined with the SBM microphysics:"
              " its transport is advanced in the step of the atmosphere, which does not run");
    }
#ifdef ERF_USE_PARTICLES
    if (m_use_tracer_particles ||
        Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
        Abort("erf.advance_atmosphere = false does not move particles: remove them or set"
              " erf.advance_atmosphere = true");
    }
#endif
#ifdef ERF_USE_FIRE
    if (m_fire_coupler) {
        if (!m_fire_params.is_passive()) {
            Abort("erf.advance_atmosphere = false needs erf.fire.coupling_type = passive, got \""
                  + m_fire_params.coupling_type + "\": the held atmosphere cannot take the fire's fluxes");
        }
        if (m_fire_params.smoke_enable) {
            Abort("erf.advance_atmosphere = false cannot be combined with erf.fire.smoke_enable = true:"
                  " the smoke is carried by the atmosphere's scalar transport, which does not run");
        }
        if (m_fire_coupler->engine().wants_surface_precip()) {
            Abort(std::string("erf.advance_atmosphere = false cannot give the fire engine ")
                  + m_fire_coupler->engine().name() + " the rain it asks for: the microphysics does"
                  " not run, so no rain accumulates. Choose a rain source in the engine's inputs"
                  " that does not come from the atmosphere");
        }
    }
#endif
#ifdef ERF_USE_FLOOD
    if (m_flood_coupler) {
        Abort("erf.advance_atmosphere = false does not advance the flood coupling: set"
              " erf.flood.enable = false or erf.advance_atmosphere = true");
    }
#endif
#ifdef ERF_USE_MOVING_BODIES
    if (m_structure_model) {
        Abort("erf.advance_atmosphere = false does not advance the structure model: remove"
              " erf.structures.model or set erf.advance_atmosphere = true");
    }
#endif

    Print() << "erf.advance_atmosphere = false: the state of the atmosphere is held as initialized or"
            << " restarted. Each step of erf.fixed_dt = " << fixed_dt[0] << " s advances the time"
#ifdef ERF_USE_FIRE
            << (m_fire_coupler ? " and the fire coupling" : "")
#endif
            << "; nothing else in the step of the atmosphere runs (dycore, microphysics, radiation,"
            << " turbulence and surface schemes, forcing and nudging, wind farms), and"
            << " erf.fixed_dt is not checked against the CFL limit." << std::endl;
}

/**
 * Checks of inputs that depend on each other: the time step (erf.cfl, erf.fixed_dt,
 * erf.fixed_fast_dt, erf.fixed_mri_dt_ratio, erf.diffusive_dt_limit), the real boundary data
 * (erf.use_wrf_bdy_density, the nudging factors, the relaxation width) and the coarse-fine
 * widths (cf_width, cf_set_width). Called at the end of ERF::ReadParameters.
 */
void
ERF::ParameterSanityChecks ()
{
    AMREX_ALWAYS_ASSERT(cfl > zero || fixed_dt[0] > zero);

    if (diffusive_dt_limit) {
        if (fixed_dt[0] > zero) {
            Abort("erf.diffusive_dt_limit = true cannot change erf.fixed_dt; "
                  "remove one of them (erf.diffusive_dt_check still reports the Fourier number)");
        }
        bool any_kturb = false;
        for (int lev = 0; lev <= max_level; ++lev) {
            any_kturb = any_kturb || solverChoice.turbChoice[lev].use_kturb;
        }
        if (!any_kturb && solverChoice.diffChoice.molec_diff_type == MolecDiffType::None) {
            Abort("erf.diffusive_dt_limit = true needs diffusion to limit: an eddy-diffusivity "
                  "closure (erf.les_type, erf.rans_type or erf.pbl_type) or erf.molec_diff_type");
        }
    }

    // We don't allow use_real_bcs to be true if init_type is not either InitType::WRFInput or InitType::Metgrid
    AMREX_ALWAYS_ASSERT( !solverChoice.use_real_bcs ||
                        ((solverChoice.init_type == InitType::WRFInput) || (solverChoice.init_type == InitType::Metgrid)) );

    if (solverChoice.use_wrf_bdy_density) {
        if (!solverChoice.use_real_bcs || solverChoice.init_type != InitType::WRFInput) {
            Abort("erf.use_wrf_bdy_density requires standard WRFInput real boundary conditions");
        }
        if (nc_bdy_file.empty()) {
            Abort("erf.use_wrf_bdy_density requires nc_bdy_file");
        }
        if (!solverChoice.compressibility_type.empty() && solverChoice.compressibility_type[0] != CompressibilityType::FullyCompressible) {
            Abort("erf.use_wrf_bdy_density is not supported for anelastic or pseudo-incompressible simulations");
        }
        if (input_bndry_planes) {
            Abort("erf.use_wrf_bdy_density is not supported with generic boundary-plane input");
        }
        const Real rho_factor = (solverChoice.bdy_rho_nudge_factor > zero)
                              ? solverChoice.bdy_rho_nudge_factor
                              : solverChoice.bdy_nudge_factor;
        if (rho_factor <= zero) {
            Abort("erf.bdy_rho_nudge_factor or erf.bdy_nudge_factor must be positive");
        }
        Print() << "WRF lateral boundary density forcing: enabled\n"
                << "WRF boundary density nudge factor: " << rho_factor << std::endl;
    } else {
        Print() << "WRF lateral boundary density forcing: disabled" << std::endl;
    }

    AMREX_ALWAYS_ASSERT(real_width >= 0);

    if (cf_set_width != 0) {
        Abort("You must set cf_set_width == 0");
    }
    if (cf_width < 0 || cf_set_width < 0 || cf_width < cf_set_width) {
        Abort("You must set cf_width >= cf_set_width >= 0");
    }
    if (max_level > 0 && cf_set_width > 0) {
        for (int lev = 1; lev <= max_level; lev++) {
            if (cf_set_width%ref_ratio[lev-1][0] != 0 ||
                cf_set_width%ref_ratio[lev-1][1] != 0 ||
                cf_set_width%ref_ratio[lev-1][2] != 0 ) {
                Abort("You must set cf_width to be a multiple of ref_ratio");
            }
        }
    }

    // If fixed_mri_dt_ratio is set, it must be even
    if (fixed_mri_dt_ratio > 0 && (fixed_mri_dt_ratio%2 != 0) )
    {
        Abort("If you specify fixed_mri_dt_ratio, it must be even");
    }

    for (int lev = 0; lev <= max_level; lev++)
    {
        // We ignore fixed_fast_dt if not substepping
        if (solverChoice.timestepping_type[lev] != TimesteppingType::RK3_ImplicitSubstep) {
            fixed_fast_dt[lev] = -one;
        }

        // If both fixed_dt and fast_dt are specified, their ratio must be an even integer
        if (fixed_dt[lev] > zero && fixed_fast_dt[lev] > zero && fixed_mri_dt_ratio <= 0)
        {
            Real eps = Real(1.e-12);
            int ratio = static_cast<int>( ( (one+eps) * fixed_dt[lev] ) / fixed_fast_dt[lev] );
            if (fixed_dt[lev] / fixed_fast_dt[lev] != ratio)
            {
                Abort("Ratio of fixed_dt to fixed_fast_dt must be an even integer");
            }
        }

        // If all three are specified, they must be consistent
        if (fixed_dt[lev] > zero && fixed_fast_dt[lev] > zero &&  fixed_mri_dt_ratio > 0)
        {
            if (fixed_dt[lev] / fixed_fast_dt[lev] != fixed_mri_dt_ratio)
            {
                Abort("Dt is over-specfied");
            }
        }
    } // lev

    if (solverChoice.coupling_type == CouplingType::TwoWay && cf_width > 0) {
        Abort("For two-way coupling you must set cf_width = 0");
    }
}

// Create horizontal average quantities for 5 variables:
//        density, temperature, pressure, qc, qv (if present)
void
ERF::MakeHorizontalAverages ()
{
    int lev = 0;

    // First, average down all levels (if doing two-way coupling)
    if (solverChoice.coupling_type == CouplingType::TwoWay) {
        AverageDown();
    }

    MultiFab mf(grids[lev], dmap[lev], 5, 0);

    int zdir = 2;
    auto domain = geom[0].Domain();

    bool use_moisture = (solverChoice.moisture_type != MoistureType::None);
    bool is_anelastic = (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible);

    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto  fab_arr = mf.array(mfi);
        auto const  hse_arr = base_state[lev].const_array(mfi);
        auto const cons_arr = vars_new[lev][Vars::cons].const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            Real dens = cons_arr(i, j, k, Rho_comp);
            fab_arr(i, j, k, 0) = dens;
            fab_arr(i, j, k, 1) = cons_arr(i, j, k, RhoTheta_comp) / dens;
            if (!use_moisture) {
                if (is_anelastic) {
                    fab_arr(i,j,k,2) = hse_arr(i,j,k,BaseState::p0_comp);
                } else {
                    fab_arr(i,j,k,2) = getPgivenRTh(cons_arr(i,j,k,RhoTheta_comp));
                }
            }
        });
    }

    if (use_moisture)
    {
        for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            auto  fab_arr = mf.array(mfi);
            auto const  hse_arr = base_state[lev].const_array(mfi);
            auto const cons_arr = vars_new[lev][Vars::cons].const_array(mfi);
            int ncomp = vars_new[lev][Vars::cons].nComp();

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                Real dens = cons_arr(i, j, k, Rho_comp);
                if (is_anelastic) {
                    fab_arr(i,j,k,2) = hse_arr(i,j,k,BaseState::p0_comp);
                } else {
                    Real qv = cons_arr(i, j, k, RhoQ1_comp) / dens;
                    fab_arr(i, j, k, 2) = getPgivenRTh(cons_arr(i, j, k, RhoTheta_comp), qv);
                }
                fab_arr(i, j, k, 3) = (ncomp > RhoQ1_comp ? cons_arr(i, j, k, RhoQ1_comp) / dens : zero);
                fab_arr(i, j, k, 4) = (ncomp > RhoQ2_comp ? cons_arr(i, j, k, RhoQ2_comp) / dens : zero);
            });
        }

        Gpu::HostVector<Real> h_avg_qv          = sumToLine(mf,3,1,domain,zdir);
        Gpu::HostVector<Real> h_avg_qc          = sumToLine(mf,4,1,domain,zdir);
    }

    // Sum in the horizontal plane
    Gpu::HostVector<Real> h_avg_density     = sumToLine(mf,0,1,domain,zdir);
    Gpu::HostVector<Real> h_avg_temperature = sumToLine(mf,1,1,domain,zdir);
    Gpu::HostVector<Real> h_avg_pressure    = sumToLine(mf,2,1,domain,zdir);

    // Divide by the total number of cells we are averaging over
    int size_z = domain.length(zdir);
    Real area_z = static_cast<Real>(domain.length(0)*domain.length(1));
    int klen = static_cast<int>(h_avg_density.size());

    for (int k = 0; k < klen; ++k) {
        h_havg_density[k]     /= area_z;
        h_havg_temperature[k] /= area_z;
        h_havg_pressure[k]    /= area_z;
        if (solverChoice.moisture_type != MoistureType::None)
        {
            h_havg_qc[k]          /= area_z;
            h_havg_qv[k]          /= area_z;
        }
    } // k

    // resize device vectors
    d_havg_density.resize(size_z, 0.0_rt);
    d_havg_temperature.resize(size_z, 0.0_rt);
    d_havg_pressure.resize(size_z, 0.0_rt);

    // copy host vectors to device vectors
    Gpu::copy(Gpu::hostToDevice, h_havg_density.begin(), h_havg_density.end(), d_havg_density.begin());
    Gpu::copy(Gpu::hostToDevice, h_havg_temperature.begin(), h_havg_temperature.end(), d_havg_temperature.begin());
    Gpu::copy(Gpu::hostToDevice, h_havg_pressure.begin(), h_havg_pressure.end(), d_havg_pressure.begin());

    if (solverChoice.moisture_type != MoistureType::None)
    {
        d_havg_qv.resize(size_z, 0.0_rt);
        d_havg_qc.resize(size_z, 0.0_rt);
        Gpu::copy(Gpu::hostToDevice, h_havg_qv.begin(), h_havg_qv.end(), d_havg_qv.begin());
        Gpu::copy(Gpu::hostToDevice, h_havg_qc.begin(), h_havg_qc.end(), d_havg_qc.begin());
    }
}

// Create horizontal average quantities for the MultiFab passed in
// NOTE: this does not create device versions of the 1d arrays
// NOLINTNEXTLINE
void // NOLINTNEXTLINE
ERF::MakeDiagnosticAverage (Vector<Real>& h_havg, MultiFab& S, int n)
{
    // Get the number of cells in z at level 0
    int dir_z = AMREX_SPACEDIM-1;
    auto domain = geom[0].Domain();
    int size_z = domain.length(dir_z);
    int start_z = domain.smallEnd()[dir_z];
    Real area_z = static_cast<Real>(domain.length(0)*domain.length(1));

    // resize the level 0 horizontal average vectors
    h_havg.resize(size_z, 0.0_rt);

    // Get the cell centered data and construct sums
    //
    // NOTE: deliberately not threaded.  Every iteration does "h_havg[k] += ..." into the
    //       same shared Vector with no atomic and no per-thread partials, so threading it
    //       would be an outright data race on top of an order-dependent sum.  The body is
    //       a pure reduction, so running it serially costs little.
    //
    for (MFIter mfi(S); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const IntVect& se = box.smallEnd();
        const IntVect& be = box.bigEnd();

        auto      fab_arr = S[mfi].array();

        FArrayBox fab_reduce(box, 1, The_Async_Arena());
        auto arr_reduce   = fab_reduce.array();

        ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            arr_reduce(i, j, k, 0) = fab_arr(i,j,k,n);
        });

        for (int k=se[dir_z]; k <= be[dir_z]; ++k) {
            Box kbox(box); kbox.setSmall(dir_z,k); kbox.setBig(dir_z,k);
            h_havg[k-start_z] += fab_reduce.sum<RunOn::Device>(kbox,0);
        }
    }

    // combine sums from different MPI ranks
    ParallelDescriptor::ReduceRealSum(h_havg.dataPtr(), static_cast<int>(h_havg.size()));

    // divide by the total number of cells we are averaging over
    for (int k = 0; k < size_z; ++k) {
        h_havg[k]     /= area_z;
    }
}

void
ERF::Construct_ERFFillPatchers (int lev)
{
    auto& fine_new = vars_new[lev];
    auto& crse_new = vars_new[lev-1];
    auto& ba_fine  = fine_new[Vars::cons].boxArray();
    auto& ba_crse  = crse_new[Vars::cons].boxArray();
    auto& dm_fine  = fine_new[Vars::cons].DistributionMap();
    auto& dm_crse  = crse_new[Vars::cons].DistributionMap();

    int ncomp = vars_new[lev][Vars::cons].nComp();

    FPr_c.emplace_back(ba_fine, dm_fine, geom[lev]  ,
                       ba_crse, dm_crse, geom[lev-1],
                       -cf_width, -cf_set_width, ncomp, &cell_cons_interp);
    FPr_u.emplace_back(convert(ba_fine, IntVect(1,0,0)), dm_fine, geom[lev]  ,
                       convert(ba_crse, IntVect(1,0,0)), dm_crse, geom[lev-1],
                       -cf_width, -cf_set_width, 1, &face_cons_linear_interp);
    FPr_v.emplace_back(convert(ba_fine, IntVect(0,1,0)), dm_fine, geom[lev]  ,
                       convert(ba_crse, IntVect(0,1,0)), dm_crse, geom[lev-1],
                       -cf_width, -cf_set_width, 1, &face_cons_linear_interp);
    FPr_w.emplace_back(convert(ba_fine, IntVect(0,0,1)), dm_fine, geom[lev]  ,
                       convert(ba_crse, IntVect(0,0,1)), dm_crse, geom[lev-1],
                       -cf_width, -cf_set_width, 1, &face_cons_linear_interp);
}

void
ERF::Define_ERFFillPatchers (int lev)
{
    auto& fine_new = vars_new[lev];
    auto& crse_new = vars_new[lev-1];
    auto& ba_fine  = fine_new[Vars::cons].boxArray();
    auto& ba_crse  = crse_new[Vars::cons].boxArray();
    auto& dm_fine  = fine_new[Vars::cons].DistributionMap();
    auto& dm_crse  = crse_new[Vars::cons].DistributionMap();

    int ncomp = fine_new[Vars::cons].nComp();

    FPr_c[lev-1].Define(ba_fine, dm_fine, geom[lev]  ,
                        ba_crse, dm_crse, geom[lev-1],
                        -cf_width, -cf_set_width, ncomp, &cell_cons_interp);
    FPr_u[lev-1].Define(convert(ba_fine, IntVect(1,0,0)), dm_fine, geom[lev]  ,
                        convert(ba_crse, IntVect(1,0,0)), dm_crse, geom[lev-1],
                        -cf_width, -cf_set_width, 1, &face_cons_linear_interp);
    FPr_v[lev-1].Define(convert(ba_fine, IntVect(0,1,0)), dm_fine, geom[lev]  ,
                        convert(ba_crse, IntVect(0,1,0)), dm_crse, geom[lev-1],
                        -cf_width, -cf_set_width, 1, &face_cons_linear_interp);
    FPr_w[lev-1].Define(convert(ba_fine, IntVect(0,0,1)), dm_fine, geom[lev]  ,
                        convert(ba_crse, IntVect(0,0,1)), dm_crse, geom[lev-1],
                        -cf_width, -cf_set_width, 1, &face_cons_linear_interp);

    // With two-way coupling the average-down overwrites the coarse faces under the fine level, so
    //    the face fill leaves those out of its slopes (ERFFillPatcher::InterpFace)
    const bool two_way = (solverChoice.coupling_type == CouplingType::TwoWay);
    FPr_u[lev-1].SetSkipCoveredSlopes(two_way);
    FPr_v[lev-1].SetSkipCoveredSlopes(two_way);
    FPr_w[lev-1].SetSkipCoveredSlopes(two_way);
}

bool
ERF::writeNow (double cur_time, const int nstep, const int plot_int, const double plot_per,
               const double dt_0, double& next_file_time)
{
    bool write_now = false;

    if ( plot_int > 0) {

        write_now = (nstep % plot_int == 0);

    } else if (plot_per > zero) {

        amrex::Print() << "CUR NEXT PER " << cur_time << " " << next_file_time << " " << plot_per << std::endl;

        // Only write now if nstep newly matches the number of elapsed periods
        write_now = (cur_time > (next_file_time - 0.1*dt_0));
    }

    return write_now;
}

void
ERF::check_state_for_nans (MultiFab const& S)
{
    amrex::Gpu::DeviceScalar<int> d_found(0);

    // comp, i, j, k
    amrex::Gpu::DeviceVector<int> d_info(4, -1);

    for (MFIter mfi(S,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto const& s_arr = S.const_array(mfi);

        const int ncomp = S.nComp();

        int* found = d_found.dataPtr();
        int* info  = d_info.dataPtr();

        ParallelFor(bx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Somebody already found a NaN
            if (*found) return;

            for (int n = 0; n < ncomp; ++n)
            {
                Real val = s_arr(i,j,k,n);

                if (val != val) // NaN test
                {
                    // Only one thread wins
                    if (amrex::Gpu::Atomic::CAS(found,0,1) == 0)
                    {
                        info[0] = n;
                        info[1] = i;
                        info[2] = j;
                        info[3] = k;
                    }
                    return;
                }
            }
        });
    }

    amrex::Gpu::streamSynchronize();

    if (d_found.dataValue())
    {
        amrex::Vector<int> h_info(4);
        amrex::Print() << "Found flag = " << d_found.dataValue() << "\n";

        amrex::Gpu::copy(
            amrex::Gpu::deviceToHost,
            d_info.begin(),
            d_info.end(),
            h_info.begin());

        std::cout << "NaN found in component " << h_info[0]
            << " at (i,j,k) = ("
            << h_info[1] << ", "
            << h_info[2] << ", "
            << h_info[3] << ")\n";

        amrex::Abort("NaN detected in state");
    }
}

void
ERF::check_vels_for_nans (MultiFab const& xvel, MultiFab const& yvel, MultiFab const& zvel)
{
    //
    // Test at the end of every full timestep whether the solution data contains NaNs
    //
    std::string have_nans;
    if (xvel.contains_nan(0,1,0)) { have_nans += " x-velocity"; }
    if (yvel.contains_nan(0,1,0)) { have_nans += " y-velocity"; }
    if (zvel.contains_nan(0,1,0)) { have_nans += " z-velocity"; }
    if (!have_nans.empty()) {
        amrex::Abort("NaNs found in" + have_nans);
    }
}

void
ERF::check_for_low_temp (amrex::MultiFab& S)
{
    // *****************************************************************************
    // Test for low temp (low is defined as colder than any saturation vapor pressure
    // correlation is fit to; see sat_min_fit_t in Source/Utils/ERF_SaturationUtils.H)
    // *****************************************************************************
    //
    Real t_low  = sat_min_fit_t;
    Real t_warn = sat_warn_t;
    //
    // A device-side Abort() is only an assert, so it does nothing at all in an
    // optimized GPU build.  Record the first failing cell on the device instead, then
    // report it and abort from the host, so that a GPU run stops wherever a CPU run would.
    //
    amrex::Gpu::DeviceScalar<int> d_found(0);

    // i, j, k
    amrex::Gpu::DeviceVector<int>  d_info(3, -1);

    // temp, rhotheta, rho, qv
    amrex::Gpu::DeviceVector<Real> d_state(4, 0.);

    // The same for the first cell colder than t_warn: i, j, k, temp
    amrex::Gpu::DeviceScalar<int>  d_cold(0);
    amrex::Gpu::DeviceVector<int>  d_cold_info(3, -1);
    amrex::Gpu::DeviceVector<Real> d_cold_temp(1, 0.);

    for (MFIter mfi(S); mfi.isValid(); ++mfi)
    {
        Box bx = mfi.tilebox();
        const Array4<Real> &s_arr  = S.array(mfi);

        int*  found = d_found.dataPtr();
        int*  info  = d_info.dataPtr();
        Real* state = d_state.dataPtr();

        int*  cold      = d_cold.dataPtr();
        int*  cold_info = d_cold_info.dataPtr();
        Real* cold_temp = d_cold_temp.dataPtr();

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Somebody already found a bad cell
            if (*found) { return; }

            const Real rho      = s_arr(i, j, k, Rho_comp);
            const Real rhotheta = s_arr(i, j, k, RhoTheta_comp);
            const Real qv       = s_arr(i, j, k, RhoQ1_comp) / rho;

            Real temp = getTgivenRandRTh(rho, rhotheta, qv);

            // Written so that a NaN trips it as well.  Every comparison against a NaN is
            // false, so "temp < t_low" lets exactly the state the microphysics cannot use
            // walk past the one check that runs on every step of every level.
            if (!(temp >= t_low)) {
                // Only one thread wins
                if (amrex::Gpu::Atomic::CAS(found,0,1) == 0)
                {
                    info[0]  = i;
                    info[1]  = j;
                    info[2]  = k;
                    state[0] = temp;
                    state[1] = rhotheta;
                    state[2] = rho;
                    state[3] = qv;
                }
            } else if (temp < t_warn && *cold == 0) {
                if (amrex::Gpu::Atomic::CAS(cold,0,1) == 0)
                {
                    cold_info[0] = i;
                    cold_info[1] = j;
                    cold_info[2] = k;
                    cold_temp[0] = temp;
                }
            }
        });
    }

    amrex::Gpu::streamSynchronize();

    if (d_found.dataValue())
    {
        amrex::Vector<int>  h_info(3);
        amrex::Vector<Real> h_state(4);
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_info.begin(),  d_info.end(),  h_info.begin());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_state.begin(), d_state.end(), h_state.begin());

        std::cout << "Temperature too low or not finite in cell: "
                  << h_info[0] << " " << h_info[1] << " " << h_info[2] << "\n";
        std::cout << "Based on temp / rhotheta / rho / qv "
                  << h_state[0] << " " << h_state[1] << " "
                  << h_state[2] << " " << h_state[3] << "\n";

        amrex::Abort("Temperature too low or not finite in check_for_low_temp");
    }

    // The abort above is set by the saturation fits, not by what is physically
    // sensible, so warn (once per rank, to keep the output readable) when a run
    // gets cold enough that it may be going unstable.
    static bool warned_cold = false;
    if (!warned_cold && d_cold.dataValue())
    {
        amrex::Vector<int>  h_cold_info(3);
        amrex::Vector<Real> h_cold_temp(1);
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_cold_info.begin(), d_cold_info.end(), h_cold_info.begin());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_cold_temp.begin(), d_cold_temp.end(), h_cold_temp.begin());

        amrex::AllPrint() << "WARNING: temperature " << h_cold_temp[0] << " K is below " << t_warn
                          << " K in cell " << h_cold_info[0] << " " << h_cold_info[1] << " " << h_cold_info[2]
                          << "; the run aborts below " << t_low << " K."
                          << " This warning is not repeated." << std::endl;
        warned_cold = true;
    }
}

void
ERF::check_for_negative_theta (amrex::MultiFab& S)
{
    // *****************************************************************************
    // Test for negative (rho theta)
    // *****************************************************************************
    //
    // As in check_for_low_temp, the abort has to happen on the host to also happen in
    // an optimized GPU build, so we carry the first failing cell back from the device.
    //
    amrex::Gpu::DeviceScalar<int> d_found(0);

    // which test failed (0 = rho, 1 = rhotheta), i, j, k
    amrex::Gpu::DeviceVector<int>  d_info(4, -1);

    // the value that failed
    amrex::Gpu::DeviceVector<Real> d_state(1, 0.);

    for (MFIter mfi(S); mfi.isValid(); ++mfi)
    {
        Box bx = mfi.tilebox();
        const Array4<Real> &s_arr  = S.array(mfi);

        int*  found = d_found.dataPtr();
        int*  info  = d_info.dataPtr();
        Real* state = d_state.dataPtr();

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Somebody already found a bad cell
            if (*found) { return; }

            const Real rho      = s_arr(i, j, k, Rho_comp);
            const Real rhotheta = s_arr(i, j, k, RhoTheta_comp);

            // As on the host, rho is the first thing this cell can fail on.  Both tests
            // are negated so that a NaN trips them too; see the note in check_for_low_temp
            const int which = !(rho      > zero) ? 0 :
                              !(rhotheta > zero) ? 1 : -1;

            if (which >= 0) {
                // Only one thread wins
                if (amrex::Gpu::Atomic::CAS(found,0,1) == 0)
                {
                    info[0]  = which;
                    info[1]  = i;
                    info[2]  = j;
                    info[3]  = k;
                    state[0] = (which == 0) ? rho : rhotheta;
                }
            }
        });
    } // mfi

    amrex::Gpu::streamSynchronize();

    if (d_found.dataValue())
    {
        amrex::Vector<int>  h_info(4);
        amrex::Vector<Real> h_state(1);
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_info.begin(),  d_info.end(),  h_info.begin());
        amrex::Gpu::copy(amrex::Gpu::deviceToHost, d_state.begin(), d_state.end(), h_state.begin());

        const bool bad_rho = (h_info[0] == 0);

        std::cout << (bad_rho ? "Rho is not positive at " : "RhoTheta is not positive at ")
                  << h_info[1] << " " << h_info[2] << " " << h_info[3] << " "
                  << h_state[0] << "\n";

        amrex::Abort(bad_rho ? "Bad rho in check_for_negative_theta"
                             : "Bad theta in check_for_negative_theta");
    }
}


void
ERF::check_mesh_type (int lev)
{
   if (SolverChoice::mesh_type == MeshType::VariableDz) {
       MultiFab z_slab(convert(ba2d[lev],IntVect(1,1,1)),dmap[lev],1,0);
       int klo = geom[lev].Domain().smallEnd(2);
       // The ground nodes under every box, including those that start above the ground
       const auto z_ground = copy_ground_plane(*z_phys_nd[lev], klo);
       for (MFIter mfi(z_slab); mfi.isValid(); ++mfi) {
           Box nbx = mfi.tilebox();
           Array4<Real const> const& z_arr      = z_ground->const_array(mfi);
           Array4<Real      > const& z_slab_arr = z_slab.array(mfi);
           ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
           {
               z_slab_arr(i,j,k) = z_arr(i,j,klo);
           });
       }
       Real z_min = z_slab.min(0);
       Real z_max = z_slab.max(0);

       auto dz = geom[lev].CellSize()[2];
       if (z_max - z_min < Real(1.e-8) * dz) {
           SolverChoice::set_mesh_type(MeshType::StretchedDz);
           if (verbose > 0) {
               amrex::Print() << "Resetting mesh type to StretchedDz since terrain is flat" << std::endl;
           }
       }
   }
}

/**
 * Whether the user wrote any surface-layer input under the given prefix.
 *
 * This asks the snapshot taken in ReadParameters, not the live ParmParse table.
 * The live table cannot answer the question: ERF_InputSoundingData.H queries
 * erf.most.surf_moist with queryAdd while reading the sounding, which runs during
 * InitData_pre and leaves that key in the table holding its negative sentinel.
 * Testing the live table would therefore
 * report unqualified MOST inputs for every input_sounding run, whether or not
 * the user wrote any.
 *
 * @param[in] prefix the prefix to test, e.g. "erf" or "erf.zlo"
 */
bool
ERF::has_surface_layer_inputs (const std::string& prefix) const
{
    const std::string most_prefix = prefix + ".most.";
    const std::string surface_layer_prefix = prefix + ".surface_layer.";

    for (const auto& key : user_specified_inputs) {
        if (key.compare(0, most_prefix.size(), most_prefix) == 0 ||
            key.compare(0, surface_layer_prefix.size(), surface_layer_prefix) == 0) {
            return true;
        }
    }
    return false;
}

bool
ERF::use_eb_surface_layer () const
{
    return solverChoice.terrain_type == TerrainType::EB &&
           solverChoice.ebChoice.eb_boundary_type == EBBoundaryType::SurfaceLayer;
}

/**
 * Build the custom rhotheta, moisture and subsidence forcing of one level on its current grids,
 * and fill it at the given time.  Called for every level in InitData_post, and for a level made
 * or remade by a regrid: the forcing sources live on the level's BoxArray and
 * DistributionMapping, and SHOC reads the subsidence profile before advance_dycore updates it.
 *
 * The geostrophic profile instead is sized for every level up to max_level in InitData_post and
 * filled in a new level's first advance_dycore.  That cannot work here: the sources need the
 * level's grids, and the subsidence profile is read by SHOC before advance_dycore and may read
 * the level's base_state.
 *
 * On return the host and device subsidence profiles have length domain length + 1 and hold
 * whatever update_w_subsidence wrote, zero where it wrote nothing.
 *
 * @param[in] lev  level
 * @param[in] time time at which the forcing is evaluated
 */
void
ERF::init_custom_forcing (int lev, Real time)
{
    // The source is only defined in z unless it is spatial
    auto source_ba = [&] (bool spatial) {
        BoxList bl_src = vars_new[lev][Vars::cons].boxArray().boxList();
        if (!spatial) {
            for (auto& b : bl_src) {
                b.setRange(0, 0, 1);
                b.setRange(1, 0, 1);
            }
        }
        return BoxArray(std::move(bl_src));
    };

    if (solverChoice.custom_rhotheta_forcing) {
        rhotheta_src[lev] = std::make_unique<MultiFab>(source_ba(solverChoice.spatial_rhotheta_forcing),
                                                       vars_new[lev][Vars::cons].DistributionMap(), 1, 0);
        rhotheta_src[lev]->setVal(0.);
        prob->update_rhotheta_sources(time, rhotheta_src[lev].get(),
                                      geom[lev], z_phys_cc[lev], zlevels_stag[lev]);
    }

    if (solverChoice.custom_moisture_forcing) {
        rhoqt_src[lev] = std::make_unique<MultiFab>(source_ba(solverChoice.spatial_moisture_forcing),
                                                    vars_new[lev][Vars::cons].DistributionMap(), 1, 0);
        rhoqt_src[lev]->setVal(0.);
        prob->update_rhoqt_sources(time, rhoqt_src[lev].get(),
                                   geom[lev], z_phys_cc[lev], zlevels_stag[lev]);
    }

    if (solverChoice.custom_w_subsidence) {
        const int domlen = geom[lev].Domain().length(2) + 1; // lives on z-faces
        h_w_subsid[lev].assign(domlen, 0.0_rt);
        // Zero the device copy too: on a remake resize alone would keep the old profile
        d_w_subsid[lev].resize(domlen);
        Gpu::copy(Gpu::hostToDevice, h_w_subsid[lev].begin(), h_w_subsid[lev].end(),
                  d_w_subsid[lev].begin());
        prob->update_w_subsidence(time, h_w_subsid[lev], d_w_subsid[lev], base_state[lev],
                                  geom[lev], z_phys_nd[lev], zlevels_stag[lev]);
    }
}
