#ifndef ERF_H_
#define ERF_H_

#include <algorithm>
#include <string>
#include <cstdint>
#include <limits>
#include <memory>
#include <set>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <AMReX_AmrCore.H>
#include <AMReX_BCRec.H>
#include <AMReX_Print.H>

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_VisMF.H>
#include <AMReX_PhysBCFunct.H>
#include <AMReX_YAFluxRegister.H>
#include <AMReX_ErrorList.H>
#include <AMReX_EBFabFactory.H>
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_TableData.H>

#include <ERF_EB.H>
#include "Prob/ERF_CloudChamberBudget.H"
#include "Prob/ERF_CloudChamber.H"

#ifdef ERF_USE_FFT
#include <AMReX_FFT_Poisson.H>
#endif

#ifdef AMREX_MEM_PROFILING
#include <AMReX_MemProfiler.H>
#endif

#include "ERF_ProbCommon.H"

#include <ERF_NumericalConstants.H>
#include <ERF_IndexDefines.H>
#include <ERF_DataStruct.H>
#include <ERF_RefinementCriterion.H>
#include <ERF_TopographicShading.H>
#include <ERF_PlotfileSelection.H>
#include <ERF_BaseStateParams.H>
#include <ERF_TurbPertStruct.H>
#include <ERF_InputSoundingData.H>
#include <ERF_LargeScaleForcingData.H>
#include <ERF_InputSpongeData.H>
#include <ERF_Derive.H>
#include <ERF_ReadBndryPlanes.H>
#include <ERF_WriteBndryPlanes.H>
#include <ERF_MRI.H>
#include <ERF_PhysBCFunct.H>
#include <ERF_WallScalarBC.H>
#include <ERF_FillPatcher.H>
#include <ERF_ObsNudging.H>
#include <ERF_ForestDrag.H>
#include <ERF_MassSource.H>
#include <ERF_IBFaceSet.H>
#include <ERF_Provenance.H>

#ifdef ERF_USE_PARTICLES
#include "ERF_ParticleData.H"
#endif

#include "ERF_EulerianMicrophysics.H"
#include "ERF_LagrangianMicrophysics.H"
#include "ERF_LandSurface.H"
#ifdef ERF_USE_FIRE
#include "ERF_FireCoupler.H"
#endif
#ifdef ERF_USE_FLOOD
#include "ERF_FloodCoupler.H"
#endif
#ifdef ERF_USE_DUST
#include "ERF_DustModel.H"
#endif
#include "ERF_Urban.H"
#include "ERF_TwoStreamRadiation.H"
#include "ERF_ForceRestoreRRTMGP.H"
#include "ERF_WRFSurfaceFields.H"
#include "ERF_MetgridLandUtils.H"
#include "ERF_Plotfile2DCloudOptics.H"
#include "ERF_Plotfile2DCloudyPBL.H"

#ifdef ERF_USE_WINDFARM
#include "ERF_WindFarm.H"
#endif
#ifdef ERF_USE_MOVING_BODIES
#include "ERF_StructureModel.H"
#include "ERF_ActuatorSampling.H"
#endif
#include <ERF_SurfaceModel.H>

#include <ERF_RadiationModels.H>

#include "ERF_ShocDriver.H"
#include "ERF_MYNNEDMFState.H"
#include "AuxiliaryState/ERF_AuxiliaryInertTracer.H"
#include "MoistureTags/ERF_MoistureTags.H"

#include <iostream>

#ifdef AMREX_LAZY
#include <AMReX_Lazy.H>
#endif

#ifndef AMREX_USE_MPI
using amrex::MPI_COMM_WORLD;
using amrex::MPI_Comm;
#endif

#ifdef ERF_USE_MULTIBLOCK
class MultiBlockContainer;
#endif

// Defined in BoundaryConditions/ERF_SurfaceLayer.H, which ERF.H does not need to include
class SurfaceLayer;
// Defined in IO/ERF_SampleData.H and IO/ERF_StationSampler.H, which ERF.H does not need to include
struct LineSampler;
struct PlaneSampler;
class StationSampler;
// Describes one component of a 2D plotfile; defined in
// IO/ERF_Plotfile2DSampledLevel.H, which ERF.H does not need to include.
namespace plotfile2d { struct Plotfile2DOutputDescriptor; }
// Defined in IO/ERF_CheckpointSurfaceTemperature.H
namespace erf_checkpoint_surface_temperature { struct SurfaceTemperatureMigrationPlan; }
namespace erf_sbm {
class SBMAMRFluxRegister;
class SBMStateManager;
class SBMTransport;
}

/**
 * Main class in ERF code, instantiated from main.cpp
*/

class ERF
    : public amrex::AmrCore
{
public:

    ////////////////
    // public member functions

    // constructor - reads in parameters from inputs file
    //             - sizes multilevel arrays and data structures
    ERF ();
    ~ERF () override;

    void ERF_shared ();

    // Declare a default move constructor so we ensure the destructor is
    // not called when we return an object of this class by value
    ERF (ERF&&)  noexcept = delete;

    // Declare a default move assignment operator
    ERF& operator= (ERF&& other)  noexcept = delete;

    // Delete the copy constructor
    ERF (const ERF& other) = delete;
    //
    // Delete the copy assignment operator
    ERF& operator= (const ERF& other) = delete;

    // Advance solution to final time
    void Evolve ();
    double EvolveOneStep (double time, double dt_request);

    void ConfigureDriverAtmosToOceanCoupling (bool use_coupling_driver,
                                              bool use_two_way_coupling,
                                              bool use_state_contract);
    void SetDriverAtmosToOceanStateContract (bool use_state_contract);
    // Driver currently consumes BoxArray/DistributionMapping only. If we later
    // need exact copy semantics, promote this to expose IndexType/ngrow
    // explicitly or return the underlying MultiFab pointer/reference instead.
    void GetOceanToAtmosSurfaceLayout (amrex::BoxArray& ba,
                                       amrex::DistributionMapping& dm, int lev = 0);
    // Returns pointers to a level's lon_m/lat_m coordinate MultiFabs (populated
    // by the WRF-grid init paths, e.g. ERF_InitFromWRFInput.cpp/ERF_InitFromMetgrid.cpp)
    // used to build ocean->atmos remap weights. Sets both to nullptr if
    // unavailable (e.g. idealized/non-WRF configurations).
    //
    // Staggering contract: both MultiFabs carry CELL index type and hold
    // mass-point values whichever init path filled them -- init_from_wrfinput
    // reads WRF's XLONG / XLAT and init_from_metgrid reads XLONG_M / XLAT_M.
    // Ghost cells at the domain boundary are clamped copies of the edge cell,
    // not extrapolations. These are not corners: a caller building a corner
    // mesh must derive the corners itself. The name says cell centers so that a
    // caller written against the old edge-staggered contract fails to compile
    // instead of silently building its mesh half a cell off.
    void GetOceanToAtmosCellCenterLonLat (const amrex::MultiFab*& lon_cc,
                                          const amrex::MultiFab*& lat_cc, int lev = 0) const;

    // Returns a level's current-time land mask (1 = land, 0 = water) used
    // by the driver to exclude land cells from atmos->ocean remap stencils.
    // Sets lmask to nullptr if unavailable.
    void GetLandMask (const amrex::iMultiFab*& lmask, int lev = 0) const;

    // Wave coupling through a driver that exchanges with a wave model (COASTER with WW3).
    // EnableDriverWaveCoupling must be called before InitData: it has ERF allocate the
    // level-0 significant wave height and mean wavelength that the surface layer reads
    // with erf.most.roughness_type_sea = wave_coupled. They hold zero until the first
    // SetWaveFields. ERF does not change its land mask from the wave fields; checking
    // the two against each other is left to the driver.
    void EnableDriverWaveCoupling ();
    [[nodiscard]] bool DriverWaveCouplingEnabled () const { return m_driver_supplies_waves; }

    // Copy the significant wave height and mean wavelength [m] into level 0, from any
    // 2D cell-centered layout (k = 0) whose boxes cover the level-0 domain -- a single
    // box on one rank, for instance -- and fill their ghost cells.
    void SetWaveFields (const amrex::MultiFab& hs, const amrex::MultiFab& lwave);

    // The level-0 wave fields the surface layer reads, on ba2d[0]; nullptr when they
    // are not allocated.
    void GetWaveFields (const amrex::MultiFab*& hs, const amrex::MultiFab*& lwave) const;

    // The wind a wave model is forced with, defined here on ba2d[0]: speed [m s^-1] and
    // direction [rad, counterclockwise from the grid x axis, in (-pi/2, 3pi/2)] at the
    // cell centers of the highest level-0 cell whose center is at or below 10 m (the
    // lowest cell when dz >= 10 m). The components are along the grid axes, not turned
    // to east and north. Needs a uniform dz.
    void GetWaveForcingWind (amrex::MultiFab& wind_speed, amrex::MultiFab& wind_dir) const;

    // True when a radiation model is *configured* at level 0. A coupling driver
    // needs this to know whether the SWrad/LWrad lanes it would hand an ocean
    // model carry real values or just zeros: passing zeros is worse than passing
    // nothing, because the ocean model then suppresses its own radiative forcing
    // in favor of them.
    //
    // Note this is a configuration predicate, not a data-validity one. rad_fluxes
    // is allocated and zero-filled as soon as solverChoice.rad_type != None, so
    // this returns true from level-0 allocation onward - including before the
    // first AdvanceRadiation, when the fluxes are still exactly zero. A caller
    // that needs "the lanes hold real radiation" must additionally know that a
    // radiation step has run (rad_fluxes_filled[lev]).
    //
    // RadiationType::Simple is excluded: it computes only a net upward LW flux,
    // not the (SW up, SW down, LW up, LW down) components, so its rad_fluxes
    // stay zero and must not be handed to an ocean model.
    [[nodiscard]] bool HasRadiation () const {
        return (!rad_fluxes.empty() && rad_fluxes[0] != nullptr) &&
               (solverChoice.rad_type != RadiationType::Simple);
    }

    // Whether ERF can pack cloud fraction on the atmos->ocean Cloud lane. The
    // pack fills that lane only when moisture is active AND the moisture model
    // carries cloud liquid or ice, so this mirrors that condition exactly; a
    // driver that handed the lane over regardless would be passing its own
    // prefill as though it were an ERF value.
    //
    // Like HasRadiation, this is a configuration predicate rather than a
    // data-validity one: it says the lane will be filled, not that any moisture
    // step has run yet.
    [[nodiscard]] bool HasCloudWater () const {
        return (solverChoice.moisture_type != MoistureType::None) &&
               (solverChoice.moisture_indices.qc != -1 ||
                solverChoice.moisture_indices.qi != -1);
    }

    // Which atmos->ocean lanes PackAtmosphericStates actually writes here, as
    // 0/1 in that routine's slot order: the 9-lane state view when
    // state_contract, else the 8-lane flux view.
    //
    // A lane reported 0 is one the pack leaves untouched, so handing it over
    // would pass the driver's own prefill off as an atmospheric value.
    // HasRadiation()/HasCloudWater() answer this for two lanes; this covers all
    // of them, and lives beside the pack so the gates cannot drift apart.
    void GetFillableAtmosToOceanLanes (bool state_contract,
                                       amrex::Vector<int>& can_fill) const;

    // Every lane is remapped from ERF's level-0 cell centers to REMORA's rho points with
    // the one set of weights weight_mf/index_mf the driver builds for that pair of grids.
    // The vectors (Uwind/Vwind and tau_x/tau_y) are sent as their eastward and northward
    // components, turned from the grid axes with the grid orientation from lat_m/lon_m,
    // so that the ocean can turn them to its own axes; the stress is averaged from the
    // faces to the cell centers first.
    // dst_mskr is REMORA's wet/dry mask (1 = wet, 0 = land) on the rho layout, applied
    // to the scalar lanes (Patm, Tair, cloud) and to the flux lanes, tau_x/tau_y
    // included, but deliberately NOT to Uwind/Vwind, so the wind lanes carry live
    // atmospheric values over REMORA land while Patm/Tair carry fallbacks there. REMORA
    // re-masks on its own side, so this asymmetry is currently harmless. Pass nullptr to
    // skip masking.
    //
    // lev is the level whose cells are sent, with weights built from that level's layout.
    // Its fluxes include the average of the finer levels over it; its state is that of
    // its own cells, which hold the average of the finer levels already.
    void PackAtmosphericStates (amrex::Vector<amrex::MultiFab*>& states, double time,
                                const amrex::MultiFab& weight_mf,
                                const amrex::iMultiFab& index_mf,
                                int max_stencil_size,
                                const amrex::MultiFab* dst_mskr = nullptr,
                                int lev = 0);

    // The coupler's own SST and current for the levels above 0, each on that level's
    // layout (GetOceanToAtmosSurfaceLayout(lev)), with their coverage flag and the fraction
    // of each cell the remap covered; entries are null for a level it sent nothing for.
    struct FinerOceanState {
        amrex::Vector<const amrex::MultiFab*>  sst;
        amrex::Vector<const amrex::MultiFab*>  east;
        amrex::Vector<const amrex::MultiFab*>  north;
        amrex::Vector<const amrex::iMultiFab*> valid;
        amrex::Vector<const amrex::MultiFab*>  cover;
        [[nodiscard]] bool has_sst (int lev) const {
            return lev < static_cast<int>(sst.size()) && sst[lev] != nullptr &&
                   valid[lev] != nullptr && cover[lev] != nullptr;
        }
        [[nodiscard]] bool has_current (int lev) const {
            return has_sst(lev) && east[lev] != nullptr && north[lev] != nullptr;
        }
    };
    // Apply ocean-model sea-surface temperature, and with erf.use_coupled_currents the
    // surface current, to the ERF lower boundary.
    //
    // state[0] carries SST in Kelvin, and state[1] and state[2] the eastward and
    // northward surface current in m/s, on the layout reported by
    // GetOceanToAtmosSurfaceLayout. erf_coverage is the per-cell coverage flag on
    // that same layout: nonzero where the driver's remap found at least one
    // ocean donor for that ERF cell. A cell without one is at rest.
    //
    // Coverage is a contract, not a hint. Where erf_coverage is zero the ocean
    // supplied nothing and state[0] holds the remap's zero fill, which is
    // indistinguishable from a computed zero; ERF keeps its own wrflowinp SST
    // there instead. Passing erf_coverage = nullptr therefore means "no cell is
    // covered", not "every cell is covered" -- a driver that has coverage
    // information must pass it.
    //
    // finer carries the coupler's own values for the levels above 0. They replace what those
    // levels take from the level below, or are averaged with it by area in cells they only
    // partly cover. Without finer, the levels take the level below's values alone.
    void ApplyOceanSurfaceState (const amrex::Vector<amrex::MultiFab*>& state,
                                 double time,
                                 const amrex::iMultiFab* erf_coverage = nullptr,
                                 const FinerOceanState* finer = nullptr);
    // As ApplyOceanSurfaceState, with state, erf_coverage and the covered fraction of each
    // cell given for each level; level 0's are what ApplyOceanSurfaceState takes. On a
    // finer level, where the level below has a coupled value a cell takes the covered
    // fraction of its own remapped value and the rest from below; where it has none, a
    // covered cell takes its own value.
    void ApplyOceanSurfaceStateOnLevels (const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& state,
                                         const amrex::Vector<const amrex::iMultiFab*>& erf_coverage,
                                         const amrex::Vector<const amrex::MultiFab*>& cover_fraction,
                                         double time);

    // Tag cells for refinement
    void ErrorEst (int lev, amrex::TagBoxArray& tags, amrex::Real time, int ngrow) override;

    void regrid (int lbase, amrex::Real time, bool initial = false) override;

#ifdef ERF_USE_FIRE
    //! Tag the rectangle that follows the fire (erf.fire.refine_margin), cut to the box within
    bool tag_fire_box (int levc, amrex::TagBoxArray& tags, amrex::Real time, const amrex::Box& within);
    //! Check the inputs of a fire coupled to finer levels against the grid's
    void check_fire_refinement ();
#endif

    // Fill mf (one component, one ghost cell) at level levc with the refinement field named
    //    field; returns whether its ghost cells were filled too
    bool compute_tag_field (int levc, const std::string& field, amrex::Real time,
                            amrex::MultiFab& mf, amrex::TagBoxArray& tags);

    // Tag cells in a given box
    void read_box_for_refinement   (std::string& ref_prefix, int& lev_for_box, amrex::RealBox& real_box);
    void refinement_box_offset     (const std::string& ref_prefix, const double time,
                                    amrex::Real& offset_x, amrex::Real& offset_y);

    // Refinement criteria for hurricanes
    void HurricaneTracker (int lev,
                           double time,
                           const amrex::MultiFab& cc_vel,
                           const amrex::Real velmag_threshold,
                           amrex::TagBoxArray* tags = nullptr);

    bool FindInitialEye (int lev,
                         const amrex::MultiFab& cc_vel,
                         const amrex::Real velmag_threshold,
                         amrex::Real& eye_x, amrex::Real& eye_y);

    // Hurricane track line output as VTKPolyline
    amrex::Vector<std::array<amrex::Real, 2>> hurricane_track_xy;
    amrex::Vector<std::array<amrex::Real, 2>> hurricane_eye_track_xy,
                                              hurricane_eye_track_latlon,
                                              hurricane_maxvel_vs_time,
                                              hurricane_minpressure_vs_time,
                                              hurricane_tracker_circle,
                                              hurricane_surface_fluxes_vs_time;
    amrex::Vector<amrex::MultiFab> weather_forecast_data_1, weather_forecast_data_2;
    amrex::Vector<amrex::Vector<amrex::MultiFab>> forecast_state_1,
                                                  forecast_state_2,
                                                  forecast_state_interp;
    amrex::Vector<amrex::MultiFab> surface_state_1,
                                   surface_state_2,
                                   surface_state_interp;

    amrex::Vector<amrex::Vector<amrex::MultiFab>> bckgnd_state;

    amrex::Vector<amrex::MultiFab> mfvec_surface_fluxes;

    std::string MakeVTKFilename (int nstep);
    std::string MakeVTKFilename_TrackerCircle (int nstep);
    std::string MakeVTKFilename_EyeTracker_xy (int nstep);
    std::string MakeFilename_EyeTracker_latlon (int nstep);
    std::string MakeFilename_EyeTracker_maxvel (int nstep);
    std::string MakeFilename_EyeTracker_minpressure (int nstep);
    std::string MakeFilename_EyeTracker_surface_fluxes (int nstep);

    void WriteVTKPolyline (const std::string& filename,
                           const amrex::Vector<std::array<amrex::Real, 2>>& points_xy);

    void WriteLinePlot (const std::string& filename,
                        amrex::Vector<std::array<amrex::Real, 2>>& points_xy);

    void HurricaneEyeTracker (const SolverChoice& solverChoice,
                              const amrex::MultiFab& mf_cc_vel,
                              int& hurricane_eye_i_glob,
                              int& hurricane_eye_j_glob,
                              amrex::Real& hurricane_eye_latitude,
                              amrex::Real& hurricane_eye_longitude);

    void HurricaneEyeTrackerInitial (const SolverChoice& sc,
                                     const amrex::Geometry& geom,
                                     const amrex::Vector<amrex::MultiFab>& S_data,
                                     int& hurricane_eye_i_glob,
                                     int& hurricane_eye_j_glob,
                                     amrex::Real& hurricane_eye_latitude,
                                     amrex::Real& hurricane_eye_longitude);

    void HurricaneEyeTrackerNotInitial (const SolverChoice& sc,
                                        const amrex::Geometry& geom,
                                        const amrex::MultiFab& mf_cc_vel,
                                        const amrex::Vector<amrex::MultiFab>& S_data,
                                        int& hurricane_eye_i_glob,
                                        int& hurricane_eye_j_glob,
                                        amrex::Real& hurricane_eye_latitude,
                                        amrex::Real& hurricane_eye_longitude);

    void ComputeGlobalMinLocation (const SolverChoice& sc,
                                   const amrex::Geometry& geom,
                                   const amrex::Vector<amrex::MultiFab>& S_data,
                                   amrex::Real* d_val_min_ptr,
                                   int* d_i_min_ptr,
                                   int* d_j_min_ptr,
                                   amrex::Real& global_val_min,
                                   int& global_i_min,
                                   int& global_j_min,
                                   amrex::Real& hurricane_eye_latitude,
                                   amrex::Real& hurricane_eye_longitude);

    void HurricaneMaxVelTracker (const amrex::Geometry& geom,
                                 const amrex::MultiFab& mf_cc_vel,
                                 const double& time);

    void HurricaneMinPressureTracker (MoistureType moisture_type,
                                      const amrex::Geometry& geom,
                                      const amrex::MultiFab& mf_cons_var,
                                      const double& time);

    void HurricaneSurfaceFluxesTracker (const int& hurricane_eye_i_glob,
                                        const int& hurricane_eye_j_glob,
                                        const amrex::Real& hurricane_eye_latitude,
                                        const amrex::Real& hurricane_eye_longitude,
                                        const amrex::Real time);

    void HurricaneTrackerCircle ();

    void ReadStormTrackerRestart ();

    // Initialize multilevel data
    void InitData ();

    // Initialize multilevel data before MultiBlock
    void InitData_pre ();

    // Initialize multilevel data after MultiBlock
    void InitData_post ();
    /** Stop if a lateral face that reads a dirichlet_file has terrain on it (#5391) */
    void check_dirichlet_file_faces ();

    // Interpolate 2D arrays lat_m, lon_m, sinPhi, cosPhi
    void Interp2DArrays (int lev, const amrex::BoxArray& my_ba2d, const amrex::DistributionMapping& my_dm);

    // Fill one time slice of a 2D time-series field (sst_lev or tsk_lev) at lev from lev-1
    void Interp2DTimeSlice (int lev, int n,
                            amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>>& field_lev,
                            const amrex::BoxArray& my_ba2d, const amrex::DistributionMapping& my_dm);

    // Fill the map factors at lev by interpolation from lev-1
    void interp_mapfac_from_coarse (int lev);

    // Fill the surface pressure at lev by interpolation from lev-1
    void interp_psfc_from_coarse (int lev);

    // Fill the land mask and the land / soil types at lev by injection from lev-1
    void interp_land_masks_from_coarse (int lev);

    // True if this level read its own initialization file, so its map factors
    //     came from that file rather than from its parent
    bool has_own_init_file (int lev) const;

    // How many of the init files at lev define a nest box: every wrfinput file, but
    //     only the first met_em file (the others are later times of the same nest)
    int num_nest_init_files (int lev) const;

    // Seconds after the start of level 0's first init file at which each nest init
    //     file starts (erf.nc_init_file_<lev>, entries 0 .. num_nest_init_files(lev)-1)
    void set_nest_start_times ();

    // True if nest init file i at lev has started by the elapsed time t, to within
    //     a thousandth of the level-0 step
    bool nest_started (int lev, int i, double t) const;

    // True if a nest init file at lev has started by the elapsed time t but its
    //     box has not been tagged yet
    bool nest_start_due (int lev, double t) const;

    // True if nest_start_due holds at any level whose parent exists, so the run
    //     must regrid from level 0 now (as at the start of the run)
    bool any_nest_start_due (double t) const;

    // On a restart: the nests that start with level 0, on the levels the checkpoint
    //     holds, are in its grids; every other started nest is placed again
    void mark_started_nests_tagged ();

    // The first nest init file at a level in [lev_lo, lev_hi] that starts after the run
    //     does, so that the level is made or remade during the run; empty if there is none
    std::string delayed_nest_file (int lev_lo, int lev_hi) const;

    // Did the user supply a wrflowinp file for this level (erf.nc_low_file_<lev>, lev > 0)?
    bool has_own_low_file (int lev) const;

    // Fill the coarse/fine ghost cells of the state (rho and the given components) and momenta
    // used by an implicit vertical solve with coarse data at the given time; all other cells
    // are left alone.  Public because it launches device lambdas (CUDA requires it)
    void FillCoarseFineGhostsForImplicit (int lev, double time,
                                          amrex::MultiFab& cons,
                                          const amrex::Vector<int>& cons_comps,
                                          const amrex::Vector<amrex::MultiFab*>& mom);

    // Add the implicit part of the vertical diffusive fluxes that the implicit solves of a
    // refluxed RK stage applied to the flux registers.  Public because it launches device
    // lambdas (CUDA requires it)
    void AddImplicitVerticalFluxesToRegisters (int level, int nrk, amrex::Real slow_dt,
                                               const amrex::MultiFab& cons,
                                               const amrex::Vector<int>& comps,
                                               amrex::YAFluxRegister* fr_as_crse,
                                               amrex::YAFluxRegister* fr_as_fine);

    // The coarse level's fluxes through the coarse/fine faces of level lev over each acoustic
    // substep of its last RK stage (ERF_CFFluxHistory.cpp).  The fast step of level lev takes
    // their average over each of its own substeps, so that what crosses its boundary adds up to
    // what the coarse level moved across it.
    struct CFFluxHistory {
        amrex::BoxArray fba;                                    // the grids it was made for
        amrex::DistributionMapping fdm;
        amrex::Array<amrex::BoxArray, AMREX_SPACEDIM> sba;      // coarse face slabs, per direction
        amrex::Array<amrex::DistributionMapping, AMREX_SPACEDIM> sdm;
        amrex::Array<amrex::Vector<int>, AMREX_SPACEDIM> slab_box;           // box of level lev of each slab
        amrex::Array<amrex::Vector<amrex::Box>, AMREX_SPACEDIM> slab_faces;  // its coarse/fine faces (fine index)
        amrex::Array<amrex::Vector<amrex::MultiFab>, AMREX_SPACEDIM> flux;   // per coarse substep
        amrex::Vector<amrex::MultiFab> rho_w;                   // (rho w), Omega with terrain, at the substep times
        amrex::Vector<amrex::Real> time;                        // the coarse substep times
        bool complete = false;
        amrex::Array<amrex::MultiFab, AMREX_SPACEDIM> tgt;      // the fine faces' fluxes (CFFaceFluxes)
        amrex::MultiFab tgt_w;
        // The fine-owned momentum (ERF_CFFineMomentum.cpp), x- and y-slabs only: the coarse cells
        // just outside each slab, the side of its box the slab is on (0 low, 1 high), their p',
        // (rho theta) and qv at the coarse substep times (or the start and end of the last RK
        // stage without substeps), and the coarse (rho theta)'' the fine
        // substeps see outside each face with the side of the level (CFFaceFluxes::cmp)
        amrex::Array<amrex::BoxArray, 2> cba;
        amrex::Array<amrex::Vector<int>, 2> slab_side;
        amrex::Array<amrex::Vector<amrex::MultiFab>, 2> cell;
        amrex::Vector<double> cell_time;
        bool cell_complete = false;
        bool cell_substeps = false;  // whether the record is of acoustic substeps
        // Without acoustic substeps, the p', (rho theta) and qv of the stage state of the coarse
        // level's last RK stage, whose pressure that stage applies over the whole step
        amrex::Array<amrex::MultiFab, 2> applied;
        amrex::Array<amrex::MultiFab, 2> cmp;
    };

    // The history of level lev's coarse/fine face fluxes, its layout made again when the level's
    // grids or distribution have changed
    CFFluxHistory& cf_flux_history (int lev);

    // Average the coarse level's recorded coarse/fine face fluxes over one substep of level lev
    // (ERF_CFFluxHistory.cpp).  Public because it launches device lambdas (CUDA requires it)
    void cf_flux_history_targets (int lev, amrex::Real t_beg, amrex::Real t_end);

    // The composite pressure gradient on the x- and y- coarse/fine faces of level lev, from the
    // first fine cell to the coarse cell outside (ERF_CFFineMomentum.cpp):
    // the stage pressure for the slow RHS, and the coarse (rho theta)'' for one acoustic substep.
    // Public because they launch device lambdas (CUDA requires it)
    void cf_fine_momentum_gradp (int lev, double t_stage, const amrex::MultiFab& cons,
                                 const amrex::MultiFab& base, amrex::Vector<amrex::MultiFab>& gradpv,
                                 bool last_stage, bool substeps, double t_step, double dt_step);
    void cf_fine_momentum_targets (int lev, double t_stage, double t_sub, double dtau,
                                   bool extrap, amrex::Real beta_d, bool last_stage);
    void cf_fine_momentum_record_applied (int crse_lev, const amrex::MultiFab& cons);
    void cf_fine_momentum_store (int crse_lev, const amrex::BoxArray& cba,
                                 const amrex::DistributionMapping& sdm, amrex::MultiFab& out,
                                 const amrex::MultiFab& cons);

    void WriteMyEBSurface ();

    // Compute the divergence -- whether EB, no-terrain, flat terrain or general terrain
    void compute_divergence (int lev, amrex::MultiFab& rhs,
                             amrex::Array<amrex::MultiFab const*,AMREX_SPACEDIM> rho0_u_const,
                             amrex::MultiFab const& mf_mx, amrex::MultiFab const& mf_my,
                             amrex::MultiFab const& mf_vx, amrex::MultiFab const& mf_uy,
                             amrex::MultiFab const& ax_in, amrex::MultiFab const& ay_in,
                             amrex::MultiFab const& dJ_in,
                             amrex::Geometry const& geom_at_lev);

    // Does any map factor at this level differ from one?
    bool has_nonunit_mapfac (int lev) const;

    // Does the projection at this level use the terrain Poisson solver?  Always on a
    //     terrain-fitted mesh, on a flat mesh whose map factors are not all one (#4903),
    //     and at a pseudo-incompressible level (variable-coefficient operator)
    bool projection_uses_terrain_solver (int lev) const;

    // Project the velocities to satisfy the level's divergence constraint -- this is only relevant
    // at an anelastic or pseudo-incompressible level, or with erf.project_initial_velocity
    void project_initial_velocity (int lev, double time, double dt);
    void project_momenta (int lev, double l_time, double l_dt, amrex::Vector<amrex::MultiFab >& vars,
                          bool apply_if_drag, const amrex::MultiFab* qv_state = nullptr);

    //! Face coefficients sigma = 1 / (1 + dt rate) of the implicit immersed drag in the projection
    //! (erf.if_implicit_projection); 1 on faces on the boundary of the level's grids
    void make_if_projection_sigma (int lev, amrex::Real l_dt, amrex::Array<amrex::MultiFab,AMREX_SPACEDIM>& sigma);

    // A refined level that stops inside the domain in z (ERF_CoarseFineFaces.cpp)
    void cf_zface_coarse_at (int lev, double tc, bool conserved_rho,
                             const amrex::MultiFab& pz, const amrex::MultiFab& pmu, const amrex::MultiFab& pmv,
                             amrex::MultiFab& cOm, amrex::MultiFab& cRu, amrex::MultiFab& cRv);
    bool cf_zface_coarse_data (int lev, double time, bool conserved_rho,
                               amrex::MultiFab& omega_t, amrex::MultiFab& rhou_g, amrex::MultiFab& rhov_g,
                               amrex::Vector<int>& slab_box);
    void set_cf_zghost_projection (int lev, double time, amrex::MultiFab& xmom, amrex::MultiFab& ymom,
                                   amrex::MultiFab& omega_t, amrex::Vector<int>& slab_box);
    void set_cf_zface_omega (int lev, amrex::MultiFab& omega, const amrex::MultiFab& omega_t,
                             const amrex::Vector<int>& slab_box);
    bool cf_interp_mass_flux (int lev) const;
    bool cf_flat_mapfac (int lev) const;
    void RegisterCoarseMomentumCF (int levc, const amrex::MultiFab& xold, const amrex::MultiFab& xnew,
                                   const amrex::MultiFab& yold, const amrex::MultiFab& ynew,
                                   const amrex::Vector<double>& times);
    void RegisterCoarseZMomentumCF (int levc, const amrex::MultiFab& wold, const amrex::MultiFab& wnew,
                                    const amrex::Vector<double>& times);
    // Anelastic and pseudo-incompressible coarse/fine faces in time (ERF_CoarseFineFaces.cpp)
    bool cf_anelastic_flux_match (int lev) const;
    void cf_anelastic_record (int levc, int nrk);
    void cf_anelastic_stage_registration (int lev, int nrk);
    void average_down_mass_flux (int crse_lev);
    bool cf_anelastic_stage1 (int lev) const;
    // Whether each fine level is in the first stage of its step (cf_anelastic_stage_registration)
    amrex::Vector<int> m_cf_stage1;
    // The horizontal mass flux the level's last step applied (cf_anelastic_record)
    amrex::Vector<amrex::Array<amrex::MultiFab, 2>> m_cf_step_flux;
    // ... and its vertical flux, as Omega
    amrex::Vector<amrex::MultiFab> m_cf_step_zflux;
    void FillSetHorizontalMomentaCF (int lev, double time, amrex::MultiFab& xmom, amrex::MultiFab& ymom);
    void FillSetZMomentumCF (int lev, double time, amrex::MultiFab& zmom);
    // Give the face fills of level lev the log-law share of the wall coarse face's flux
    // (erf.cf_loglaw_fill) for the set fills that follow, or clear it (on = false)
    void set_cf_fill_options (int lev, bool on);
    // Warn where a lateral coarse/fine boundary of level lev crosses the immersed surface so that
    // the two levels describe it differently (erf.if_cf_mismatch_warning)
    void check_if_cf_mismatch (int lev);
    void FillSetMomentaCF (int lev, double time, amrex::MultiFab& xmom, amrex::MultiFab& ymom,
                           amrex::MultiFab& zmom);
    void fill_surface_nodes (int lev, amrex::MultiFab& znd_surf);
    // The stretched dz of a solve region's own layers
    amrex::Gpu::DeviceVector<amrex::Real> make_sub_dz (int lev, const amrex::Box& subdomain);

    // Project the velocities to be divergence-free with a thin body
    void project_velocity_tb (int lev, double dt, amrex::Vector<amrex::MultiFab >& vars);

    // Calculate wall distance by solving a Poisson equation
    void poisson_wall_dist (int lev);

    // The RANS wall distance at this level (poisson_wall_dist plus the thin-body
    // correction); called when the level is made and again whenever a regrid
    // remakes or adds it, since init_stuff resets the field on new grids
    void make_wall_dist (int lev);
    //! Build the wall-face masks of the fraction-stress immersed wall law at this level
    //! (erf.if_wall_form = fraction_stress; make_wall_dist calls it, so regrids rebuild them)
    void make_ib_wall_face_masks_lev (int lev);

    void make_subdomains (const amrex::BoxList& ba, amrex::Vector<amrex::BoxArray>& bins);

#ifdef ERF_USE_FFT
    void build_fft_solvers (int lev);
    void solve_with_fft (int lev, int isub, const amrex::Box& subdomain,
                         amrex::MultiFab& rhs, amrex::MultiFab& p,
                         amrex::Array<amrex::MultiFab,AMREX_SPACEDIM>& fluxes);
#endif
    void solve_with_terrain_mlmg (int lev, const amrex::Box& subdomain,
                                  amrex::MultiFab& rhs, amrex::MultiFab& p,
                                  amrex::Array<amrex::MultiFab,AMREX_SPACEDIM>& fluxes,
                                  amrex::MultiFab& ax_sub, amrex::MultiFab& ay_sub,
                                  amrex::MultiFab& az_sub,
                                  amrex::MultiFab& dJ_sub, amrex::MultiFab& znd_sub,
                                  bool use_gmres);
    //! The equation solve_with_terrain_mlmg solves, on a region of a flat mesh whose boxes
    //! need not make a rectangle
    void solve_with_flat_mlmg (int lev, const amrex::Box& subdomain,
                               amrex::MultiFab& rhs, amrex::MultiFab& phi,
                               amrex::Array<amrex::MultiFab,AMREX_SPACEDIM>& fluxes,
                               const amrex::MultiFab& ax_sub, const amrex::MultiFab& ay_sub,
                               const amrex::MultiFab& az_sub,
                               const amrex::MultiFab& dJ_sub, const amrex::MultiFab& znd_sub);
    //! FFT-preconditioned GMRES solve of div(sigma grad phi) = rhs (erf.if_implicit_projection);
    //! fluxes = -grad phi, without sigma
    void solve_with_if_gmres (int lev, const amrex::Box& subdomain,
                              amrex::MultiFab& rhs, amrex::MultiFab& phi,
                              amrex::Array<amrex::MultiFab,AMREX_SPACEDIM>& fluxes,
                              amrex::Array<amrex::MultiFab const*,AMREX_SPACEDIM> const& sigma);
    //! Multigrid solve of div(sigma grad phi) = rhs (erf.if_implicit_projection) where the FFT
    //! preconditioner is not available; fluxes = -grad phi, without sigma
    void solve_with_if_mlmg (int lev, amrex::Vector<amrex::MultiFab>& rhs, amrex::Vector<amrex::MultiFab>& phi,
                             amrex::Vector<amrex::Array<amrex::MultiFab,AMREX_SPACEDIM>>& fluxes,
                             amrex::Array<amrex::MultiFab const*,AMREX_SPACEDIM> const& sigma);
    void solve_with_gmres (int lev, const amrex::Box& subdomain,
                           amrex::MultiFab& rhs, amrex::MultiFab& p,
                           amrex::Array<amrex::MultiFab,AMREX_SPACEDIM>& fluxes,
                           amrex::MultiFab& ax_sub, amrex::MultiFab& ay_sub,
                           amrex::MultiFab& az_sub,
                           amrex::MultiFab& /*dJ_sub*/, amrex::MultiFab& znd_sub,
                           const amrex::MultiFab& mfux_sub, const amrex::MultiFab& mfvy_sub);

    void ImposeBCsOnPhi (int lev, amrex::MultiFab& phi, const amrex::Box& subdomain,
                         bool terrain_extrap = false);

    // Init (NOT restart or regrid)
    void init_only (int lev, double time);

    // Restart
    void restart ();

    // Check for NaNs and other bad stuff
    void check_state_for_nans (amrex::MultiFab const& S);
    void check_vels_for_nans (amrex::MultiFab const& xvel, amrex::MultiFab const& yvel, amrex::MultiFab const& zvel);
    void check_for_negative_theta (amrex::MultiFab& S);
    void check_for_low_temp       (amrex::MultiFab& S);

    void compute_max_pressure_gradient_diagnostic (int lev);

    // Max of (buoyancy - vertical gradient of perturbational pressure);
    //    this is identically zero if the state is in HSE and buoyancy_type = 1
    void compute_max_buoyancy_gradp_diagnostic (int lev);

    void check_mesh_type (int lev);

    // Is it time to write a plotfile or checkpoint?
    // Note that "cur_time" is always in double precision
    bool writeNow (double cur_time, const int nstep, const int plot_int,
                   const double plot_per, const double dt_0, double& last_file_time);

    //! True when a level cannot sweep radiation itself -- no box on it holds a whole
    //! column -- and so takes its radiation fields by interpolation from its parent.
    [[nodiscard]] bool rad_level_needs_interpolation (int lev) const;

    //! True when the two-stream ground balance runs on a level: one that sweeps its own
    //! radiation, or a nest on the ground that takes its radiation from its parent
    //! (TwoStreamRadiation::balance_on_nest()). It is true on any level that sweeps,
    //! whatever erf.radiation.type is; callers check for TwoStream themselves.
    [[nodiscard]] bool seb_balance_runs (int lev) const;
    // Refuses erf.topo_shading / erf.slope_rad with the force-restore ground on a ground
    // nest that takes its parent's radiation, when level lev is made on ba (init_stuff).
    void check_topo_ground_nest (int lev, const amrex::BoxArray& ba) const;

    //! Hand a nest on the ground the downwelling radiation at the ground of its parent's
    //! last step, interpolated; false when the parent has none yet.
    bool fill_seb_nest_forcing (int lev);

    //! Check a level's grids against radiation's need for whole columns when the level is
    //! built: abort on a level 0 that is split in z, and warn on a fine level whose grids
    //! reach both domain ends but are cut in z, since its radiation is then interpolated
    //! from the parent.
    void check_rad_level_grids (int lev, const amrex::BoxArray& ba);

    //! Reject a z-split level before any arrays or physics that IBSEB needs are initialized.
    void check_ibseb_level_grid (int lev, const amrex::BoxArray& ba) const;

    //! Fill a newly built level's two-stream SEB state from its parent
    void fill_seb_from_coarse (int lev);

    //! With erf.radiation.seb_init_skin_from_file, start the two-stream SEB skin
    //! temperature of the land columns of level lev from the initial file's TSK or SKINTEMP
    void init_seb_skin_from_file (int lev);

    //! With erf.radiation.seb_init_t_deep_from_file, start the two-stream SEB deep
    //! (restoring) temperature of the land columns of level lev from the initial file's TMN
    void init_seb_t_deep_from_file (int lev);

    //! With erf.radiation.seb_init_soil_moisture_from_file, start the two-stream SEB soil
    //! water (q_s and q_deep) of the land columns of level lev from the initial file's
    //! SMOIS, averaged over the depths of the balance with the layer thicknesses DZS
    void init_seb_soil_moisture_from_file (int lev);

    //! With erf.radiation.seb_albedo_from_file and erf.radiation.seb_emissivity_from_file,
    //! the wrfinput albedo and emissivity of level lev for the two-stream model (null
    //! pointers without the inputs); stops when an input is set and the level holds no field
    [[nodiscard]] SEBSurfaceMaps seb_surface_maps (int lev) const;

    //! With either input, copy the maps of level lev over the two-stream model's albedo
    //! and emissivity: at the start and after a regrid made or moved the level, where
    //! define_level has just written the one value of the inputs
    void apply_seb_surface_maps (int lev);

    //! apply_seb_surface_maps with a report of the ranges; called once per level from
    //! InitData_post
    void init_seb_surface_maps (int lev);

    //! With erf.radiation.seb_soil_type_from_file and seb_vegetation_type_from_file, the
    //! soil and land-use categories of level lev (ISLTYP, IVGTYP) for the moisture of the
    //! two-stream balance (null pointers without the inputs)
    [[nodiscard]] SEBTypeMaps seb_type_maps (int lev) const;

    //! With either input, check that every land column of level lev holds a category of
    //! the tables and report how many columns hold each; called once per level from
    //! InitData_post
    void init_seb_type_maps (int lev);

    //! With erf.most.roughness_type_land = vegetation_table, give the land columns of level
    //! lev the roughness of their land-use category (seb_roughness_map): after the zlo
    //! surface layer is made or remade (which sets one z0 everywhere) and after a checkpoint
    //! is read. Returns the map (-1 in water columns), or an empty MultiFab when nothing
    //! runs (without the input).
    amrex::MultiFab apply_seb_roughness_map (int lev);

    //! With erf.radiation.seb_snow_roughness, give the land columns of level lev the
    //! roughness length with snow (Douville et al. 1995, Eqs. 9-10): the snow-free roughness
    //! (the map of apply_seb_roughness_map, or the one land roughness) blended with the snow
    //! roughness by the level's snow water equivalent. Called before each update of the zlo
    //! surface layer's fluxes, so also at the start, after a restart and after a regrid. A
    //! level that runs no ground balance keeps the snow-free roughness.
    void set_surface_layer_snow_roughness (int lev, bool after_restart = false);

    //! The start-up checks of erf.most.roughness_type_land = vegetation_table, then
    //! apply_seb_roughness_map with a report of the range; called once per level from
    //! InitData_post, after the surface layers are made (and the checkpoint is read)
    void init_seb_roughness_map (int lev);

    //! With erf.radiation.seb_surface_layer_uses_skin, hand the two-stream surface energy
    //! balance's skin temperature of level lev to the zlo surface layer before it
    //! computes its fluxes. dt_step is the step the force-restore update (and its canopy
    //! water) will take with these fluxes, over which the wet leaves can give at most their
    //! water (erf.radiation.seb_canopy_interception); 0 where no update follows: no limit.
    void set_surface_layer_skin (int lev, amrex::Real dt_step);

    //! Start-up checks of the two-stream balance's coupling with the zlo surface layer:
    //! warnings for a scalar default the surface layer's flux replaces and for rotated
    //! surface fluxes, aborts for erf.radiation.seb_surface_layer_uses_skin conflicts
    void check_seb_surface_layer ();

    //! check_seb_surface_layer has run
    bool m_seb_surface_layer_checked = false;

    //! Per level, for set_surface_layer_snow_roughness: bit 1 when the "no ground balance,
    //! snow-free roughness" warning has been printed, bit 2 when the snow roughness length
    //! has been checked against the reference height
    amrex::Vector<int> m_snow_roughness_level_seen;

    //! Per level: the "takes its radiation from its parent, no skin coupling" warning
    //! of set_surface_layer_skin has been printed since the level last coupled
    amrex::Vector<int> m_skin_uncoupled_warned;

    //! Per level: check_rad_level_grids has warned that the level's grids reach both domain
    //! ends but are cut in z, since the level last stopped being so
    amrex::Vector<int> m_rad_cut_in_z_warned;

    //! The zlo surface layer's applied heat and moisture fluxes for the two-stream
    //! surface energy balance's H and LE, or nullptr where it applies none
    void seb_surface_layer_fluxes (int lev,
                                   const amrex::MultiFab*& sens_flux,
                                   const amrex::MultiFab*& laten_flux) const;

    //! The conservative surface heat and moisture fluxes (z faces) applied to level
    //! lev, or nullptr where there is none. The sensible_heat_flux/latent_heat_flux
    //! 2D outputs and the two-stream surface energy balance both read them here.
    void surface_flux_sources (int lev,
                               const amrex::MultiFab*& sens_flux,
                               const amrex::MultiFab*& laten_flux) const;

    // Called after every level 0 timestep
    void post_timestep (int nstep, double time, double dt_lev);

    // Two-way coupling: reflux level lev+1 onto level lev and average it down, once level lev+1
    // has caught up with level lev (ERF.cpp)
    void synchronize_with_finer (int lev);

    // Defined only in ERF_SBM_AMR_QUALIFICATION builds
    // (Microphysics/SBM/ERF_SBMAMRQualification.cpp); public because they
    // launch device lambdas.
    void sbm_qualification_apply_initial_profile (int lev);
    void sbm_qualification_record_initial_inventory ();
    void sbm_qualification_check_step (int nstep, amrex::Real correction_linf,
                                       std::uint64_t reflux_calls,
                                       std::uint64_t reflux_syncs);
    void sbm_qualification_check_regrid (int lev, amrex::Long cells,
                                         amrex::Long retained,
                                         amrex::Long prolonged,
                                         amrex::Long released,
                                         const std::vector<amrex::Real>& inventory_before,
                                         const std::vector<std::uint64_t>& phase_bytes);
    [[nodiscard]] std::vector<amrex::Real>
    sbm_qualification_composite_inventory () const;

    // SBM leaf-domain inventory and its boundary budget
    // (Microphysics/SBM/ERF_SBMAMRCoupling.cpp); public because they launch device lambdas.
    [[nodiscard]] std::vector<amrex::Real> sbm_composite_inventory () const;
    void sbm_record_budget_reference ();
    void sbm_check_budget (int nstep);

    // Do whatever writing needs to be done at intermediate times
    void WriteAtIntermediateTime (int nstep, double time);

    // Do whatever writing needs to be done after time-stepping is complete
    void WriteAtFinalTime ();

    // Diagnostics
    void sum_integrated_quantities (double time);
    void sum_derived_quantities (double time);
    void sum_energy_quantities (double time);
    void sum_acoustic_energy (double time);

    void write_1D_profiles (double time);
    void write_1D_profiles_stag (double time);

    // Fill the ghost cells the boundary planes read, then write the planes
    void write_bndry_planes (int step, double time);

    amrex::Real cloud_fraction (double time);

    // Fill the physical boundary conditions for cell-centered velocity (diagnostic only)
    void FillBdyCCVels (amrex::MultiFab& mf_cc_vel, amrex::Geometry& lev_geom);

    // Sample and write the lines of sampler, with the stresses and heat flux of each level
    void run_line_sampler (LineSampler& sampler);
    // The volume fraction of each level for line and plane sampling, or nullptr without
    // immersed terrain
    amrex::Vector<const amrex::MultiFab*> sampling_volfrac () const;
    // The ground of each level for line sampling (station_ground), or nullptr where the
    // sampler does not need it
    amrex::Vector<const amrex::MultiFab*> sampling_ground (const LineSampler& sampler);

    void derive_diag_profiles (double time,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_u   , amrex::Gpu::HostVector<amrex::Real>& h_avg_v,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_w   , amrex::Gpu::HostVector<amrex::Real>& h_avg_rho,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_th  , amrex::Gpu::HostVector<amrex::Real>& h_avg_ksgs,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_Kmv , amrex::Gpu::HostVector<amrex::Real>& h_avg_Khv,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_qv  , amrex::Gpu::HostVector<amrex::Real>& h_avg_qc,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_qr  ,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_wqv , amrex::Gpu::HostVector<amrex::Real>& h_avg_wqc,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_wqr ,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_qi  , amrex::Gpu::HostVector<amrex::Real>& h_avg_qs,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_qg  ,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_uu  , amrex::Gpu::HostVector<amrex::Real>& h_avg_uv,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_uw,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_vv  , amrex::Gpu::HostVector<amrex::Real>& h_avg_vw,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_ww,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_uth , amrex::Gpu::HostVector<amrex::Real>& h_avg_vth,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_wth, amrex::Gpu::HostVector<amrex::Real>& h_avg_thth,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_ku, amrex::Gpu::HostVector<amrex::Real>& h_avg_kv,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_kw,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_p,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_pu, amrex::Gpu::HostVector<amrex::Real>& h_avg_pv,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_pw, amrex::Gpu::HostVector<amrex::Real>& h_avg_wthv,
                               amrex::Gpu::HostVector<amrex::Real>& h_avg_thv);
    void derive_diag_profiles_stag (double time,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_u   , amrex::Gpu::HostVector<amrex::Real>& h_avg_v,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_w   , amrex::Gpu::HostVector<amrex::Real>& h_avg_rho,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_th  , amrex::Gpu::HostVector<amrex::Real>& h_avg_ksgs,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_Kmv , amrex::Gpu::HostVector<amrex::Real>& h_avg_Khv,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_qv  , amrex::Gpu::HostVector<amrex::Real>& h_avg_qc,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_qr  ,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_wqv , amrex::Gpu::HostVector<amrex::Real>& h_avg_wqc,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_wqr ,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_qi  , amrex::Gpu::HostVector<amrex::Real>& h_avg_qs,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_qg  ,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_uu  , amrex::Gpu::HostVector<amrex::Real>& h_avg_uv,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_uw,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_vv  , amrex::Gpu::HostVector<amrex::Real>& h_avg_vw,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_ww,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_uth , amrex::Gpu::HostVector<amrex::Real>& h_avg_vth,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_wth, amrex::Gpu::HostVector<amrex::Real>& h_avg_thth,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_ku, amrex::Gpu::HostVector<amrex::Real>& h_avg_kv,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_kw,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_p,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_pu, amrex::Gpu::HostVector<amrex::Real>& h_avg_pv,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_pw, amrex::Gpu::HostVector<amrex::Real>& h_avg_wthv,
                                    amrex::Gpu::HostVector<amrex::Real>& h_avg_thv);

    void derive_stress_profiles (amrex::Gpu::HostVector<amrex::Real>& h_avg_tau11, amrex::Gpu::HostVector<amrex::Real>& h_avg_tau12,
                                 amrex::Gpu::HostVector<amrex::Real>& h_avg_tau13, amrex::Gpu::HostVector<amrex::Real>& h_avg_tau22,
                                 amrex::Gpu::HostVector<amrex::Real>& h_avg_tau23, amrex::Gpu::HostVector<amrex::Real>& h_avg_tau33,
                                 amrex::Gpu::HostVector<amrex::Real>& h_avg_hfx3,  amrex::Gpu::HostVector<amrex::Real>& h_avg_q1fx3,
                                 amrex::Gpu::HostVector<amrex::Real>& h_avg_q2fx3, amrex::Gpu::HostVector<amrex::Real>& h_avg_diss);
    void derive_stress_profiles_stag (amrex::Gpu::HostVector<amrex::Real>& h_avg_tau11, amrex::Gpu::HostVector<amrex::Real>& h_avg_tau12,
                                      amrex::Gpu::HostVector<amrex::Real>& h_avg_tau13, amrex::Gpu::HostVector<amrex::Real>& h_avg_tau22,
                                      amrex::Gpu::HostVector<amrex::Real>& h_avg_tau23, amrex::Gpu::HostVector<amrex::Real>& h_avg_tau33,
                                      amrex::Gpu::HostVector<amrex::Real>& h_avg_hfx3,  amrex::Gpu::HostVector<amrex::Real>& h_avg_q1fx3,
                                      amrex::Gpu::HostVector<amrex::Real>& h_avg_q2fx3, amrex::Gpu::HostVector<amrex::Real>& h_avg_diss);

    void derive_forcing_profiles_stag (amrex::Gpu::HostVector<amrex::Real>& h_avg_ttend,  amrex::Gpu::HostVector<amrex::Real>& h_avg_qtend,
                                       amrex::Gpu::HostVector<amrex::Real>& h_avg_wsub,   amrex::Gpu::HostVector<amrex::Real>& h_avg_thtend,
                                       amrex::Gpu::HostVector<amrex::Real>& h_avg_qhtend, amrex::Gpu::HostVector<amrex::Real>& h_avg_tvtend,
                                       amrex::Gpu::HostVector<amrex::Real>& h_avg_qvtend, amrex::Gpu::HostVector<amrex::Real>& h_avg_qcvtend,
                                       amrex::Gpu::HostVector<amrex::Real>& h_avg_tnudge, amrex::Gpu::HostVector<amrex::Real>& h_avg_qnudge,
                                       amrex::Gpu::HostVector<amrex::Real>& h_avg_unudge, amrex::Gpu::HostVector<amrex::Real>& h_avg_vnudge);

    // Perform the volume-weighted sum
    amrex::Real
    volWgtSumMF (int lev, const amrex::MultiFab& mf, int comp,
                 const amrex::MultiFab& dJ, const amrex::MultiFab& mfx, const amrex::MultiFab& mfy,
                 bool finemask, bool local = true);

    void
    volWgtColumnSum (int lev, const amrex::MultiFab& mf, int comp,
                     amrex::MultiFab& mf_2d, const amrex::MultiFab& dJ);

    // Decide if it is time to take an action; no action is taken before action_start_time
    static bool is_it_time_for_action (int nstep, double time, double dt,
                                       int action_interval, double action_per,
                                       double action_start_time = 0.0);

    // Make a new level using provided BoxArray and DistributionMapping and
    // fill with interpolated coarse level data.
    // overrides the pure virtual function in AmrCore
    void MakeNewLevelFromCoarse (int lev, amrex::Real time, const amrex::BoxArray& ba,
                                 const amrex::DistributionMapping& dm) override;

    // Remake an existing level using provided BoxArray and DistributionMapping and
    // fill with existing fine and coarse data.
    // overrides the pure virtual function in AmrCore
    void RemakeLevel (int lev, amrex::Real time, const amrex::BoxArray& ba,
                      const amrex::DistributionMapping& dm) override;

    // Delete level data
    // overrides the pure virtual function in AmrCore
    void ClearLevel (int lev) override;

    // Make a new level from scratch using provided BoxArray and DistributionMapping.
    // Only used during initialization.
    // overrides the pure virtual function in AmrCore
    void MakeNewLevelFromScratch (int lev, amrex::Real time, const amrex::BoxArray& ba,
                                  const amrex::DistributionMapping& dm) override;

    // What estTimeStep finds on a level besides the dt it returns
    struct DtEstimateInfo {
        // inverse dt at a Courant number of one behind the adaptive dt (compressible or
        // anelastic, terrain aware); zero if the level does not constrain dt
        double cfl_rate = 0.0;
        // compressible dt estimate at erf.cfl, for the substep ratio (ComputeSubstepRatio)
        double estdt_acoustic = 0.0;
        // limits a fixed dt must respect whatever erf.cfl, checked by ComputeDt after the CFL
        // limit of the fixed dt (CheckFixedDtHardLimits): the largest SBM donor outgoing rate
        // (zero without SBM) and whether it includes particle mixing, and the cloud-chamber
        // wall-transfer dt and rate
        amrex::Real sbm_rate   = amrex::Real(0.0);
        bool        sbm_mixing = false;
        double      wall_dt    = std::numeric_limits<double>::infinity();
        amrex::Real wall_rate  = amrex::Real(0.0);
    };

    // compute dt from CFL considerations; with cfl_rate_only, return after info.cfl_rate is set;
    //    sbm_mixing_density is required when SBM mixes particles (fill_sbm_mixing_density)
    //    unless cfl_rate_only
    double estTimeStep (int lev, long& dt_fast_ratio, DtEstimateInfo& info,
                        const amrex::MultiFab* sbm_mixing_density,
                        bool cfl_rate_only = false) const;

    // CFL limit of a fixed dt on the levels lev_min to finest_level that have a new set of grids,
    // and a warning, once per set of grids, on a level whose fixed dt exceeds erf.cfl; returns
    // whether the fixed dt was lowered (ComputeDt, and CheckFixedDtCFLLimitAfterRegrid)
    bool CheckFixedDtCFLLimit (const amrex::Vector<double>& cfl_rate, int lev_min, bool after_regrid);

    // CFL limit of a fixed dt on the levels a regrid of level lev just made or remade (timeStep)
    void CheckFixedDtCFLLimitAfterRegrid (int lev);

    // abort if the fixed dt of level lev exceeds the SBM donor-positivity or cloud-chamber
    // wall-transfer limit found by estTimeStep (ComputeDt, after the CFL limit of the fixed dt)
    void CheckFixedDtHardLimits (int lev, const DtEstimateInfo& info) const;

    // ratio of slow to fast dt on a level with implicit acoustic substepping, from the
    // compressible dt estimate of estTimeStep
    void ComputeSubstepRatio (int lev, double estdt_comp_T, long& dt_fast_ratio) const;

    // largest explicit diffusion rates (eddy and molecular, 1/s) on level lev, momentum and scalars, for the
    // diffusive time-step check (erf.diffusive_dt_check / erf.diffusive_dt_limit)
    void ComputeDiffusiveRates (int lev, amrex::Real& rate_mom, amrex::Real& rate_scal) const;

    // print the largest terrain slope factor alpha = h dx/dz on level lev: always when force is
    // true (new grids), otherwise only if it changed by more than 1 % since the last report
    void ReportTerrainSlopeFactor (int lev, bool force);

    // with implicit substepping on a terrain-fitted mesh and erf.use_variable_beta_s not given,
    // raise erf.beta_s to the large-Courant stability limit of the steepest w-face of level lev
    // (min(sigma^2, 1) for erf.beta_s_lambda = 1); called by ComputeDt and after a regrid for
    // every new set of grids, and every step on a moving terrain
    void CheckBetaSStability (int lev);

    // return the largest terrain slope sigma^2 = h_xi^2 + h_eta^2 over the w-faces of level lev
    amrex::Real ComputeMaxTerrainSlope (int lev);

    // on a terrain-fitted mesh, warn when the terrain next to an inflow or outflow face of
    // level lev is steeper than erf_terrain_file::open_face_slope_warn and no steep-terrain
    // option is on; called by ComputeDt for every new set of grids
    void WarnSteepTerrainAtOpenFaces (int lev);

    // The work behind GetWaveForcingWind and SetWaveFields at level lev
    // (Coupling/ERF_WaveCoupling.cpp); public because they launch device lambdas.
    void wave_forcing_wind (int lev, amrex::MultiFab& wind_speed, amrex::MultiFab& wind_dir) const;
    void copy_wave_fields (int lev, const amrex::MultiFab& hs, const amrex::MultiFab& lwave);

    // Interface for advancing the data at one level by one "slow" timestep
    void advance_dycore (int level,
                         amrex::Vector<amrex::MultiFab>& state_old,
                         amrex::Vector<amrex::MultiFab>& state_new,
                         amrex::MultiFab& xvel_old,  amrex::MultiFab& yvel_old,  amrex::MultiFab& zvel_old,
                         amrex::MultiFab& xvel_new,  amrex::MultiFab& yvel_new,  amrex::MultiFab& zvel_new,
                         amrex::MultiFab& source,    amrex::MultiFab& xmom_src,
                         amrex::MultiFab& ymom_src,  amrex::MultiFab& zmom_src,
                         amrex::MultiFab& buoyancy,  amrex::Geometry fine_geom,
                         double dt, double time);

    void advance_microphysics (int lev,
                               amrex::MultiFab& cons_in,
                               const double& dt_advance,
                               const int& iteration,
                               const double& time);

    // erf.lagged_mp_heating: take the last step's microphysical heating back out of the
    // state after the dycore, and set it from this step's microphysics
    void remove_lagged_mp_heating (int lev, amrex::MultiFab& cons, const double& dt_advance,
                                   amrex::MultiFab& theta_m_before);
    void set_lagged_mp_heating (int lev, const amrex::MultiFab& cons, const double& dt_advance,
                                const amrex::MultiFab& theta_m_before);

    // Whether level lev previews the microphysical heating in its dycore: with
    // erf.lagged_mp_heating, or on a moist pseudo-incompressible level (pi_mp_preview)
    [[nodiscard]] bool mp_preview_at (int lev) const;
    // A moist pseudo-incompressible level (not EB) previews the heating in its constraint:
    // diagnosed from the flow in saturated cells, the lagged heating elsewhere
    [[nodiscard]] bool pi_mp_preview (int lev) const;
    // On such a level, add the preview to cc_src (rho theta) and keep in mp_preview the part the
    // step's update applies
    void add_pi_mp_preview (int lev, int nrk, amrex::Real dt_lev,
                            const amrex::MultiFab& cons, const amrex::MultiFab& zvel,
                            amrex::MultiFab& cc_src);

    // Set the surface precipitation accumulators of level lev under its finer level's
    // ground-touching patches to the average of the finer level's (TwoWay coupling)
    void average_down_precip_accumulators (int lev);

    void advance_lsm (int lev,
                      amrex::MultiFab& cons_in,
                      amrex::MultiFab& xvel_in,
                      amrex::MultiFab& yvel_in,
                      const double& time,
                      const double& dt_advance);

    void advance_urban (int lev,
                        amrex::MultiFab& cons_in,
                        amrex::MultiFab& u_in,
                        amrex::MultiFab& v_in,
                        const amrex::Real& dt_advance,
                        const amrex::Geometry& geom,
                        const amrex::MultiFab* z_phys_nd,
                        amrex::MultiFab& eddyDiffs_in);

    void advance_radiation (int lev,
                            amrex::MultiFab& cons_in,
                            const double& dt_advance);

    void compute_native_shoc_tendencies (int lev,
                                         amrex::MultiFab* cons,
                                         amrex::MultiFab* xvel,
                                         amrex::MultiFab* yvel,
                                         amrex::MultiFab* zvel,
                                         amrex::Real* w_subsid,
                                         amrex::MultiFab* tau13,
                                         amrex::MultiFab* tau23,
                                         amrex::MultiFab* hfx3,
                                         amrex::MultiFab* qfx3,
                                         amrex::MultiFab* eddyDiffs,
                                         amrex::MultiFab* z_phys_nd,
                                         const double& dt_advance);

    void build_fine_mask (int lev, amrex::MultiFab& fine_mask);

    void MakeHorizontalAverages ();
    void MakeDiagnosticAverage (amrex::Vector<amrex::Real>& h_havg, amrex::MultiFab& S, int n);
    void derive_upwp (amrex::Vector<amrex::Real>& h_havg);

    // Write plotfile to disk
    bool Write3DPlotFile  (int which, PlotFileType plotfile_type, amrex::Vector<std::string> plot_var_names);
    void WriteEBLevelSet ();
    void Write2DPlotFile  (int which, PlotFileType plotfile_type, amrex::Vector<std::string> plot_var_names);
    void ResetIntervalMeansAfter3DPlotfileBatch (int plotfiles_written,
                                                 bool interval_diagnostic_consumed);
    void ResetIntervalMeans ();

    // Write subvolume of data into a different "plotfile"
    void WriteSubvolume (int isub, amrex::Vector<std::string> subvol_var_names);

    void WriteMultiLevelPlotfileWithTerrain (const std::string &plotfilename,
                                             int nlevels,
                                             const amrex::Vector<const amrex::MultiFab*> &mf,
                                             const amrex::Vector<const amrex::MultiFab*> &mf_nd,
                                             const amrex::Vector<std::string> &varnames,
                                             const amrex::Vector<amrex::Geometry>& my_geom,
                                             double time,
                                             const amrex::Vector<int> &level_steps,
                                             const amrex::Vector<amrex::IntVect>& my_ref_ratio,
                                             const std::string &versionName = "HyperCLaw-V1.1",
                                             const std::string &levelPrefix = "Level_",
                                             const std::string &mfPrefix = "Cell",
                                             const amrex::Vector<std::string>& extra_dirs = amrex::Vector<std::string>()) const;


    void WriteGenericPlotfileHeaderWithTerrain (std::ostream &HeaderFile,
                                                int nlevels,
                                                const amrex::Vector<amrex::BoxArray> &bArray,
                                                const amrex::Vector<std::string> &varnames,
                                                const amrex::Vector<amrex::Geometry>& my_geom,
                                                double time,
                                                const amrex::Vector<int> &level_steps,
                                                const amrex::Vector<amrex::IntVect>& my_ref_ratio,
                                                const std::string &versionName,
                                                const std::string &levelPrefix,
                                                const std::string &mfPrefix) const;

    // Filling the plot variables, and the station sampling that reuses it.  Split
    // out of the plotfile writers so that a station column and the corresponding
    // plotfile component are produced the same way.  Private for the same reason
    // canonicalizePlot3DVariables above is: this is output machinery rather than
    // something ERF offers a caller.

    // Per-level scratch needed to evaluate the 3D plot variables.  Held by the
    // caller so that the work is done once for a set of variables and then
    // reused for every level that is filled.
    struct Plot3DScratch
    {
        amrex::Vector<amrex::MultiFab> mf_cc_vel;   // cell-centered velocity, 1 ghost
        amrex::Vector<amrex::MultiFab> mf_cc_tau;   // cell-centered stress tensor
        amrex::Vector<amrex::MultiFab> mf_cc_fx;    // cell-centered SFS fluxes
    };

    void FillPlot2DVars (int lev,
                         const amrex::Vector<std::string>& plot_var_names,
                         const amrex::Vector<std::string>& varnames,
                         const amrex::Vector<plotfile2d::Plotfile2DOutputDescriptor>& output_descriptors,
                         amrex::MultiFab& mf_dst,
                         int ncomp_mf);

    void FillPlot3DVars (int lev,
                         const amrex::Vector<std::string>& plot_var_names,
                         Plot3DScratch& scratch,
                         amrex::MultiFab& mf_dst,
                         int ncomp_mf,
                         amrex::Real tnew);

    // max_lev caps the levels whose scratch is built, -1 meaning every level: a
    // caller that reads only the coarse levels should not pay for the fine ones.
    // sync_solution allows the microphysics average-down, which the plotfile
    // writer wants but a diagnostic that runs at every step must not do, since
    // it changes the coarse solution.
    void BuildPlot3DScratch (const amrex::Vector<std::string>& plot_var_names,
                             Plot3DScratch& scratch,
                             int max_lev = -1,
                             bool sync_solution = true);

    // Station time-series output
    void init_stations ();
    void resolve_station_positions ();
    void resolve_station_stencils ();
    void sample_stations (amrex::Real time);
    void flush_stations () const;
    // The nodes a station's terrain elevation is read from, at k = the bottom of
    // the domain: z_phys_nd, or with immersed-forcing terrain the immersed surface
    const amrex::MultiFab& station_ground (int lev);

    // Nudging towards observations at stations
    void init_obs_nudging ();

    void erf_enforce_hse (int lev,
                          amrex::MultiFab& dens, amrex::MultiFab& pres, amrex::MultiFab& pi,
                          amrex::MultiFab& th, amrex::MultiFab& qv,
                          std::unique_ptr<amrex::MultiFab>& z_cc);

    void init_from_input_sounding (int lev);

    /**
     * Build the hydrostatic base state of level lev from the input sounding, as a fresh
     * start does: the profile sampled at this level's heights, rebalanced column by
     * column, with p_0 and pi_0 recomputed.  The lateral ghost cells are built the same
     * way as the valid cells, so each holds the column it would hold were it valid, and
     * the base state is one field in balance everywhere, whichever box a cell is a
     * ghost cell of.  Not for SoundingType::ConstantDensity, whose base state comes from
     * initHSE.
     */
    void build_base_state_from_input_sounding (int lev, amrex::MultiFab& base_state_mf);

    // The input-sounding base state on the boxes of bs_g at the resolution of level lev
    void build_base_state_from_input_sounding_on (int lev, amrex::MultiFab& bs_g,
                                                  const amrex::MultiFab& z_nd_g,
                                                  const amrex::MultiFab* z_cc_g);

    /**
     * Whether the base state of level lev is the average of the base state of the mesh at
     * max_level resolution over its columns, with the cell-center heights placed so that it is
     * in discrete hydrostatic balance (ERF_NestedBaseState.cpp).  The levels' base states then
     * nest: the mass, (rho theta) and (rho qv) of the base state in a coarse cell are those of
     * the fine cells it holds, as its volume is their volume (metrics_from_finest).
     */
    bool nested_base_state (int lev);

    // Build the nested base state of level lev in bs (on lev's grids) and place z_phys_cc[lev]
    void build_nested_base_state (int lev, amrex::MultiFab& bs);

    // The nodal heights of a flat mesh at level lev's resolution on the boxes of z_nd
    void flat_heights (int lev, amrex::MultiFab& z_nd);

    /**
     * Rebuild level lev's base state from the input sounding after a regrid made or
     * remade the level, replacing the interpolation from the coarser level that the
     * regrid filled it with.  The state is not touched.  Next to the bottom and top
     * walls that interpolation has no vertical slope, which puts p_0 out of hydrostatic
     * balance by about rho_0 g dz there (erf-model/ERF#5236).
     */
    void rebuild_base_state_from_input_sounding (int lev, amrex::MultiFab& base_state_mf);

    // Rebuild base_state[lev] after a regrid made or remade level lev, by the construction
    // the run was initialized with where it can be repeated and from the coarser level
    // otherwise, then check it (erf-model/ERF#5228, #5236)
    void rebuild_base_state (int lev);

    // Rebuild base_state[lev] in hydrostatic balance from the coarser level alone
    void rebuild_base_state_from_coarse (int lev);

    // Continue the discrete hydrostatic balance of a refined level's base state into the
    //   vertical ghost cells of its grids that lie inside the domain
    void continue_base_state_hse_vertical (int lev, amrex::MultiFab& bs);

    // A copy of bs, a base state of level lev, on the boxes of bs's BoxArray grown laterally
    //    by grow, with ng ghost cells, and level lev's heights on the same boxes (z_nd_g nodal,
    //    z_cc_g cell-centered, both with ng ghost cells).  Building a base state there builds
    //    bs's ghost cells as valid cells: grow + ng must not exceed bs's lateral ghost cells.
    void make_base_state_on_grown_boxes (int lev, const amrex::MultiFab& bs, int grow,
                                         const amrex::IntVect& ng, amrex::MultiFab& bs_g,
                                         std::unique_ptr<amrex::MultiFab>& z_nd_g,
                                         std::unique_ptr<amrex::MultiFab>& z_cc_g);

    // Copy a base state built on the grown boxes of make_base_state_on_grown_boxes back into bs
    void copy_base_state_from_grown_boxes (int lev, amrex::MultiFab& bs, const amrex::MultiFab& bs_g);

    // Abort (or, with abort_if_fail false, warn) if base_state[lev] is out of discrete
    // hydrostatic balance in the valid region
    void check_base_state_hse (int lev, const std::string& when, bool abort_if_fail = true);

    /**
     * The input sounding sampled at the cell centers of level lev. Level 0 is
     * input_sounding_data itself; a finer level gets its own copy, resampled at
     * geom[lev] / zlevels_stag[lev], so that its profile index k is its own cell k
     * and no fine cell blends in the surface line of the sounding.
     */
    const InputSoundingData& sounding_at_level (int lev);

    /**
     * The large-scale forcing profiles interpolated to the cell centers of level lev.
     * Level 0 is lsf itself; a finer level gets its own copy, interpolated at
     * geom[lev] / zlevels_stag[lev] against sounding_at_level(lev), so that its profile
     * index k is its own cell k.
     */
    const LargeScaleForcingData& lsf_at_level (int lev);

    void init_immersed_forcing (int lev);

    // Immersed-boundary surface energy balance (Source/ImmersedBoundarySEB)
    void init_ibseb ();
    void ibseb_rebuild_after_regrid (const std::vector<IBFaceSet::RegridState>& old_state);
    void ibseb_request_two_stream_canopy ();
    void ibseb_check_refined_levels () const;
    void ibseb_check_sun_matches_two_stream () const;
    void ibseb_check_two_stream_provider () const;
    void ibseb_check_two_stream_buildings () const;
    void ibseb_give_ground_walls (int lev);
    void ibseb_give_roofs (int lev);
    [[nodiscard]] bool ibseb_two_stream_buildings () const {
        return ibseb_params.enable && ibseb_params.two_stream_buildings && solverChoice.rad_type == RadiationType::TwoStream;
    }
    [[nodiscard]] bool ibseb_after_radiation () const {
        return ibseb_params.enable && ibseb_params.radiation == "two_stream";
    }
    void ibseb_set_two_stream_sun (int lev, amrex::Real time);
    void ibseb_write_checkpoint (const std::string& checkpointname, int lev) const;
    void ibseb_report (int nstep, amrex::Real time);
    amrex::Real ibseb_bulk_richardson_height (int lev, const amrex::MultiFab& cons,
                                              const amrex::MultiFab& xvel, const amrex::MultiFab& yvel);
    void ibseb_advance (int lev, amrex::Real time, amrex::Real dt_lev, const amrex::MultiFab& cons,
                        const amrex::MultiFab& xvel, const amrex::MultiFab& yvel, const amrex::MultiFab& zvel);

    void input_sponge (int lev);

    void init_from_hse (int lev);

    void init_thin_body (int lev, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);

    void FillForecastStateMultiFabs (const int lev,
                                     const std::string& filename,
                                     const std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                                     amrex::Vector<amrex::Vector<amrex::MultiFab>>& forecast_state);

    void FillFromCustomBinaryFile (const int lev,
                                   const std::string& filename,
                                   const std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                                   amrex::MultiFab& cons,
                                   amrex::MultiFab& xvel,
                                   amrex::MultiFab& yvel,
                                   amrex::MultiFab& zvel,
                                   amrex::MultiFab& latlon);

    void FillSurfaceStateMultiFabs (const int lev,
                                    const std::string& filename,
                                    amrex::Vector<amrex::MultiFab>& surface_state);


    void WeatherDataInterpolation (const int nlevs,
                                   const double time,
                                   amrex::Vector<std::unique_ptr<amrex::MultiFab>>& z_phys_nd,
                                   bool regrid_forces_file_read);

    void SurfaceDataInterpolation (const int nlevs,
                                   const double time,
                                   amrex::Vector<std::unique_ptr<amrex::MultiFab>>& z_phys_nd,
                                   bool regrid_forces_file_read);

    // Copy the time-interpolated SST and land-sea mask of the custom binary surface files
    //    into sst_lev and lmask_lev of level lev, where the surface layer reads them; with
    //    check_mask, compare the file's mask with the run's own where it has one
    void apply_custom_binary_surface_data (int lev, bool check_mask);

    void create_background_state_for_ensemble (int lev,
                                               amrex::MultiFab& mf_cc_pert,
                                               amrex::MultiFab& cons_pert,
                                               amrex::MultiFab& xvel_pert,
                                               amrex::MultiFab& yvel_pert,
                                               amrex::MultiFab& zvel_pert);

    void create_random_perturbations (const int lev,
                                      amrex::MultiFab& mf_cc_pert);

    void apply_gaussian_smoothing_to_perturbations (const int lev,
                                                    amrex::MultiFab& mf_cc_pert);

    void ComputeAndWriteEnsemblePerturbations (const int da_iter);

    void PerformDataAssimilation (int da_iter);

    void SpreadSkillConsistencyCheck_Idealized ();

    void SetDirsForPlotfilesAndCheckpointsForDA (const int da_iter, const int ens_no);

    void GetEnsembleCheckpointName (int da_iter, int ens_no);

    void init_custom (int lev);
    // Set rho = rho0 theta0 / theta on a pseudo-incompressible level, keeping the mixing ratios
    void make_pseudo_incompressible_initial_state (int lev);

#ifdef ERF_USE_MULTIBLOCK
    // constructor used when ERF is created by a multiblock driver
    // calls AmrCore constructor -> AmrMesh constructor
    ERF (const amrex::RealBox& rb, int max_level_in,
         const amrex::Vector<int>& n_cell_in, int coord,
         const amrex::Vector<amrex::IntVect>& ref_ratio,
         const amrex::Array<int,AMREX_SPACEDIM>& is_per,
         std::string prefix);

    // Advance a block specified number of time steps
    void Evolve_MB (int MBstep, int max_block_step);

    // Set parmparse prefix for MultiBlock
    void SetParmParsePrefix (std::string name) { pp_prefix = name; }

    // Set 'this' from multiblock container
    void SetMultiBlockPointer (MultiBlockContainer *mbc) { m_mbc = mbc; }

    // Public data copy for MB
    std::vector<amrex::Box> domain_p;

    // Primary solution data data containers
    amrex::Vector<amrex::Vector<amrex::MultiFab> > vars_new;
    amrex::Vector<amrex::Vector<amrex::MultiFab> > vars_old;

    // Pressure gradient at each level
    amrex::Vector<amrex::Vector<amrex::MultiFab> > gradp;

    // Velocity time averaged field
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> vel_t_avg;
    amrex::Vector<double> t_avg_cnt;

    // Interval first and second moments used by mean/fluctuation plot fields
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> interval_means;
    amrex::Vector<double> t_mean_cnt;
    // The configured time reset is one global, one-shot event.  Keep this
    // separate from the per-level accumulation storage so regridding a level
    // cannot re-arm an event that has already happened.
    int mean_vars_time_reset_done{0};
#endif

    std::string pp_prefix {"erf"};

    // The inputs table as the user wrote it, captured at the top of
    // ReadParameters before anything in ERF can add to it.  ParmParse::queryAdd
    // inserts the default it was handed whenever a key is absent, so by the time
    // initialization is under way the table no longer distinguishes a key the
    // user typed from a key some other query defaulted (see
    // has_surface_layer_inputs).
    std::set<std::string> user_specified_inputs;

    void fill_from_bndryregs (int lev,
                              const amrex::Vector<amrex::MultiFab*>& mfs,
                              double time,
                              bool cons_only = false);

#ifdef ERF_USE_NETCDF
    // Version in which we always set the velocity values but don't set theta
    void fill_from_realbdy (const amrex::Vector<amrex::MultiFab*>& mfs,
                            double time,
                            bool cons_only,
                            int icomp_cons,
                            int ncomp_cons,
                            amrex::IntVect ngvect_cons,
                            amrex::IntVect ngvect_vels);
#endif

#ifdef ERF_USE_NETCDF
    // Read a wrfinput file at this level.
    //
    // With read_atmos_state = true (the default) this reads the full state: the
    // atmospheric fields (U, V, W, THM, the density triple and the moisture species)
    // as well as the surface fields, and it remaps the state onto the ERF vertical
    // grid, builds the base state and reads the boundary data.
    //
    // With read_atmos_state = false only the surface fields are read -- terrain,
    // surface pressure, surface and skin temperatures, the land/soil masks, the map
    // factors, the lat/lon fields and the LSM variables -- and the terrain and metric
    // terms are built from them.  The atmospheric state is left untouched for the
    // caller to fill by interpolation from the coarse level (see the
    // erf.interp_atmos_from_coarse path in MakeNewLevelFromCoarse), which is also
    // responsible for calling rebuild_base_state_from_wrfinput afterwards.
    void init_from_wrfinput (int lev, amrex::MultiFab& mf_PSFC, bool read_atmos_state = true);
    void init_from_metgrid  (int lev);
    // The land fields real.exe would write to wrfinput, built from a met_em file over this
    // rank's columns at the level (see ERF_InitLandFromMetgrid.cpp)
    metgrid_land::LandState build_land_state_from_metgrid (int lev, const std::string& fname,
                                                           const std::string& date);
    // Fill SLM's inputs from the land fields of a met_em file, and return those fields
    // (see ERF_InitLandFromMetgrid.cpp)
    metgrid_land::LandState init_lsm_from_metgrid (int lev, const std::string& fname,
                                                   const std::string& date);
    // The skin temperature (tsk_lev) of each met_em time as real.exe and WRF set it, from the
    // land state of the start time (see ERF_InitLandFromMetgrid.cpp)
    void set_tsk_from_metgrid_land (int lev, const metgrid_land::LandState& state0,
                                    const amrex::Vector<std::string>& dates);
    void init_from_ncfile   (int lev);

    // Rebuild the WRF base state on the grids of base_state_mf at this level, using the
    // level-0 reference parameters (wrf_bsp) and this level's z_phys_cc.  This is the same
    // construction init_from_wrfinput performs at initialization, factored out so that a
    // level remade by a regrid gets the same base state rather than one interpolated from
    // its parent.  Requires z_phys_cc[lev] and wrf_bsp to be valid.
    void rebuild_base_state_from_wrfinput (int lev, amrex::MultiFab& base_state_mf);

    // Re-read the six reference parameters that define the WRF base state from the level-0
    // wrfinput file.  These are read at initialization but are not part of the checkpoint,
    // so on restart wrf_bsp would otherwise be left unset -- and the first regrid that has
    // to rebuild a base state would abort in init_base_state_from_wrfinput.
    void restore_base_state_params_on_restart ();
#endif // ERF_USE_NETCDF

    // The state and the base state of a CustomBinary run from erf.custom_binary.init_file
    //    (see ERF_InitFromCustomBinary.cpp)
    void init_from_custom_binary (int lev, double elapsed_time);

#ifdef ERF_USE_WINDFARM
    void init_windfarm (int lev);
    void fill_windfarm_markers (int lev);
    void advance_windfarm (const amrex::Geometry& a_geom,
                           const double& dt_advance,
                           amrex::MultiFab& cons_in,
                           amrex::MultiFab& U_old,
                           amrex::MultiFab& V_old,
                           amrex::MultiFab& W_old,
                           amrex::MultiFab& mf_vars_windfarm,
                           const amrex::MultiFab& mf_Nturb,
                           const amrex::MultiFab& mf_SMark,
                           const amrex::MultiFab* z_phys_nd,
                           const amrex::MultiFab* z_phys_cc,
                           const double& time);
#endif

    void MakeEBGeometry ();
    void make_eb_box ();
    void make_eb_regular ();

    // more flexible version of AverageDown() that lets you average down across multiple levels
    void AverageDownTo (int crse_lev,
                        int scomp,
                        int ncomp,
                        bool do_full_state_and_momenta = true); // NOLINT

    /*! \brief Conservation-preserving fine-to-coarse average of RhoTheta and
     *  the active moist conserved components using detJ/mfac weighting, reusing
     *  AverageDownTo with the full-state component checks and the momentum average-down disabled. */
    void AverageDownMoistStateTo (int crse_lev);

    /*! \brief Set detJ_cc of level crse_lev under level crse_lev+1 so that each covered coarse
     *  cell's volume detJ/(m_x m_y) is the mean of the fine volumes over it. */
    void average_down_detJ (int crse_lev);
    bool fine_volume_average (int crse_lev) const;

    /*! \brief Average-down of the cell-centered state used by AverageDownTo when
     *  erf.perturbational_average_down is set: averages the perturbation from the base state in
     *  Rho_comp, RhoTheta_comp and RhoQ1_comp and adds back the coarse base state. */
    void AverageDownConsPerturbational (int crse_lev, int scomp, int ncomp);

    // Write checkpoint file to disk
    void WriteCheckpointFile () const;

    // Read checkpoint file from disk
    void ReadCheckpointFile ();

    // Read only velocities from checkpoint file
    void ReadVelsOnlyFromCheckpointFile (int lev_to_fill, std::string& chkfile);

    // read checkpoint file from disk -- called after instantiating m_SurfaceLayer
    void ReadCheckpointFileSurfaceLayer ();

    // Rebuild precip_accum, and for some schemes rain_accum, at a level read from a
    // checkpoint that predates precip_accum. Public because it launches a GPU lambda.
    void convert_legacy_precip_accumulations (int lev);

    // Convert the SST and TSK of a level read from a checkpoint that holds them as
    // potential temperature to absolute temperature, as planned from the provenance of the
    // checkpoint; psfc_recovered flags, per level, a recovered wrfinput surface pressure.
    // Public because it launches a GPU lambda.
    void convert_legacy_surface_temperature (
        int lev,
        const erf_checkpoint_surface_temperature::SurfaceTemperatureMigrationPlan& plan,
        amrex::Vector<int>& psfc_recovered);

    // Automatic inflow perturbation update on a nested level.
    // Public because it launches a GPU lambda.
    void turbPert_update_automatic (int lev, double time);
    void turbPert_resolve_height_bounds (int lev);

    void fill_terrain_surface  (int lev, amrex::MultiFab& z_phys, double elapsed_time);
    void build_zphys_nd        (int lev, const amrex::MultiFab* crse_znd, amrex::MultiFab& dst, double time);
    void init_zphys            (int lev, double elapsed_time,
                                bool make_immersed_geometry = true);
    void remake_zphys          (int lev, amrex::Real time, std::unique_ptr<amrex::MultiFab>& temp_zphys_nd);
    void update_terrain_arrays (int lev);
    bool metrics_from_finest   (int lev);
    void make_metrics_from_finest (int lev);
    void update_zsfc_nd        (int lev);
    void make_terrain_blanking (int lev);
    void capture_underlying_landmask (int lev);
    void sync_immersed_landmask (int lev);
    void rebuild_fitted_building_fillpatch_index_space ();
    //! Build the AGL building-height field used by immersed-building radiation shadows.
    void build_immersed_building_heights (int lev);
    //! Build one level's building EB from heights mapped through its actual z_phys.
    //! Public because nvcc rejects device lambdas in private member functions.
    void build_fitted_building_eb (int lev);

    [[nodiscard]] bool immersed_forcing_active (int lev) const noexcept
    {
        return solverChoice.terrain_type == TerrainType::ImmersedForcing ||
               solverChoice.use_building_immersed_forcing(lev, geom[lev]);
    }

    [[nodiscard]] bool building_immersed_forcing_active (int lev) const noexcept
    {
        return solverChoice.use_building_immersed_forcing(lev, geom[lev]);
    }

    bool m_driver_has_atm2ocn_coupling = false;
    bool m_driver_uses_two_way_coupling = false;
    bool m_driver_atm2ocn_uses_state_contract = true;

    // Set by EnableDriverWaveCoupling: a driver supplies Hwave/Lwave at level 0
    bool m_driver_supplies_waves = false;

    // Coupled sea-surface temperature and its per-cell coverage flag, on the
    // layout reported by GetOceanToAtmosSurfaceLayout. Allocated on the first
    // ApplyOceanSurfaceState call and handed to the SurfaceLayer as borrowed
    // pointers, so ERF must outlive the SurfaceLayer's use of them. Level 0
    // only: the coupler exchanges on the base grid.
    std::unique_ptr<amrex::MultiFab>  m_coupled_sst;
    std::unique_ptr<amrex::iMultiFab> m_coupled_sst_valid;

    // The orientation of the level-0 grid (cosine and sine of the angle of its x axis
    // from east) on ba2d[0], from lat_m and lon_m, for turning the vectors the coupler
    // exchanges between the grid axes and east/north. Made by SetCouplerGridRotation, and
    // made again when level 0's layout changes; null without lat/lon, where the grid is
    // taken to be aligned with east.
    std::unique_ptr<amrex::MultiFab> m_coupler_cos_alpha;
    std::unique_ptr<amrex::MultiFab> m_coupler_sin_alpha;
    bool m_warned_coupler_no_latlon = false;
    void SetCouplerGridRotation ();
    // The coupler's last eastward and northward surface current and its coverage, on the
    // layout of GetOceanToAtmosSurfaceLayout, made again when that changes. The
    // SurfaceLayer borrows them, and sets the current from them again when level 0 is
    // remade.
    std::unique_ptr<amrex::MultiFab>  m_coupled_current_east;
    std::unique_ptr<amrex::MultiFab>  m_coupled_current_north;
    std::unique_ptr<amrex::iMultiFab> m_coupled_current_valid;

    // The coupled fields above on each level above 0 (entry 0 unused), on ba2d[lev], copied
    // from the level below after each exchange and each regrid: the coupler exchanges on
    // level 0 only.
    // Borrowed by the SurfaceLayer like the level-0 fields.
    struct CoupledSurfaceFieldsOnLevel {
        std::unique_ptr<amrex::MultiFab>  sst;
        std::unique_ptr<amrex::iMultiFab> sst_valid;
        std::unique_ptr<amrex::MultiFab>  current_east;
        std::unique_ptr<amrex::MultiFab>  current_north;
        std::unique_ptr<amrex::iMultiFab> current_valid;
        std::unique_ptr<amrex::MultiFab>  cos_alpha;
        std::unique_ptr<amrex::MultiFab>  sin_alpha;
    };
    amrex::Vector<CoupledSurfaceFieldsOnLevel> m_coupled_fine;
    CoupledSurfaceFieldsOnLevel& CoupledFieldsOnLevel (int lev);
    // Copies the coupler's level-0 surface current and SST to every level above 0 and hands
    // them to the SurfaceLayer. Run at each exchange and after each regrid, which makes the
    // finer levels' surface layer again without them. Only levels lev_min and up are filled:
    // those below are unchanged since they were last filled.
    void FillCoupledCurrentOnFinerLevels (int lev_min = 1, const FinerOceanState* finer = nullptr);
    void FillCoupledSSTOnFinerLevels (int lev_min = 1, const FinerOceanState* finer = nullptr);

    // One-shot latch so a misconfigured deck says so once rather than every step.
    bool m_warned_coupled_sst_declined = false;
    bool m_warned_coupled_current_declined = false;
    // The coupled-SST diagnostics run on the first ApplyOceanSurfaceState call,
    // then only at erf.v >= 2.
    bool m_checked_coupled_sst = false;
    // Out-of-range report: the worst extremes and NaN count already reported;
    // at erf.v >= 2 it repeats only when a later call is worse. Start at the bounds.
    amrex::Real m_warned_coupled_sst_min = amrex::Real(260.0);
    amrex::Real m_warned_coupled_sst_max = amrex::Real(320.0);
    amrex::Long m_warned_coupled_sst_nan = 0;

    // The atmos->ocean rain lane is a rate, but the microphysics keeps only a
    // cumulative surface accumulation, so PackAtmosphericStates differences it
    // against the snapshot below. Level 0 only, on ba2d[0]:
    //   m_a2o_precip_accum  total liquid-equivalent accumulation [kg m^-2] at
    //                       m_a2o_precip_time (ERF's t_new[0], not the driver's clock)
    //   m_a2o_precip_rate   mean rate between the last two snapshots [kg m^-2 s^-1]
    // EvolveOneStep allocates them before its first step, so the first rate
    // covers this run's first step, on a cold start and on a restart alike.
    std::unique_ptr<amrex::MultiFab> m_a2o_precip_accum;
    std::unique_ptr<amrex::MultiFab> m_a2o_precip_rate;
    amrex::Real m_a2o_precip_time = amrex::Real(0.0);
    // The same on each level above 0 (entry 0 unused), on ba2d[lev], for a coupler that
    // also takes rain from the finer levels
    struct A2OPrecipSnapshot {
        std::unique_ptr<amrex::MultiFab> accum;
        std::unique_ptr<amrex::MultiFab> rate;
        amrex::Real time = amrex::Real(0.0);
    };
    amrex::Vector<A2OPrecipSnapshot> m_a2o_precip_finer;
    void StartFinerA2OPrecipSnapshots ();
    void ResetFinerA2OPrecipSnapshot (int lev);
    // Whether the level's microphysics keeps any surface precipitation accumulator
    [[nodiscard]] bool HasA2OPrecipSource (int lev = 0) const;
    // The total liquid-equivalent surface accumulation [kg m^-2] per column, on ba2d[lev].
    // Public because nvcc rejects extended __device__ lambdas in private members.
    void SampleA2OPrecipAccumulation (amrex::MultiFab& accum_2d, int lev = 0) const;

private:

    ///////////////////////////
    // private member functions
    ///////////////////////////

    // read in some parameters from inputs file
    void ReadParameters ();
    void ParameterSanityChecks ();

    [[nodiscard]] bool has_surface_layer_inputs (const std::string& prefix) const;

    [[nodiscard]] bool use_eb_surface_layer () const;

    // 0 unless ori is a lateral inflow (1) or inflow_outflow (2) face that gives a primitive
    // theta in a run with a pseudo-incompressible level (see set_pi_inflow_faces)
    [[nodiscard]] int pi_theta_inflow_face (const amrex::Orientation& ori) const;

    // Build and fill the custom rhotheta, moisture and subsidence forcing of one level
    void init_custom_forcing (int lev, amrex::Real time);

    // set covered coarse cells/faces to be the average of overlying fine cells/faces
    void AverageDown ();

    void update_diffusive_arrays (int lev, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);

    void make_flux_register (int lev);

    // SBM coarse/fine coupling (Microphysics/SBM/ERF_SBMAMRCoupling.cpp)
    void make_sbm_flux_register (int lev);
    void bind_sbm_amr_flux_registers (int lev);
    void init_sbm_level_from_coarse (int lev, amrex::Real time,
                                     const amrex::BoxArray& ba,
                                     const amrex::DistributionMapping& dm);
    void remake_sbm_level (int lev, amrex::Real time,
                           const amrex::BoxArray& ba,
                           const amrex::DistributionMapping& dm);
    void sbm_synchronize_levels (int nstep);
    void configure_sbm_physical_boundaries ();
    // Rho and RhoTheta of a level for the SBM particle-mixing timestep
    //    estimate, Rho's ghost cell filled as ERF fills a stage's state
    void fill_sbm_mixing_density (int lev, amrex::MultiFab& density);

    void Construct_ERFFillPatchers (int lev);

    void Define_ERFFillPatchers (int lev);

    void init1DArrays ();

    void init_bcs ();
    void init_phys_bcs (bool& read_prim_theta);

    // Read the boundary planes' time file and the first planes, for the time (without
    //    start_time) the run starts at; after init_bcs, which sets m_bc_extdir_vals
    void read_first_bndry_planes (amrex::Real time);

    // The EB factories of a level on the grids (ba, dm), built before init_stuff needs them
    void make_eb_factories (int lev, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm);

    void init_stuff (int lev, const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                     amrex::Vector<amrex::MultiFab>& lev_new, amrex::Vector<amrex::MultiFab>& lev_old,
                     amrex::MultiFab& tmp_base_state,
                     std::unique_ptr<amrex::MultiFab>& tmp_zphys_nd);

    // Initialize the Turbulent perturbation
    void turbPert_update (const int lev, const double dt);
    void turbPert_update_uniform_wind (int lev, double time);
    void turbPert_amplitude (const int lev);
    void turbPert_amplitude_w (const int lev);

    // Initialize the integrator object
    void initialize_integrator (int lev, amrex::MultiFab& cons_mf, amrex::MultiFab& vel_mf);

    // Create the physbcs objects
    void make_physbcs (int lev);

    // (Re)build the land surface model on this level's current grids
    void make_lsm_at_level (int lev, bool from_regrid = false,
                            int source_lev = -1, bool source_is_raw_input = false,
                            bool initialize_now = false);

    // Initialize the microphysics object
    void initializeMicrophysics (const int&);

    // Initialize the fire coupling and its engine (erf.fire.enable)
    void initializeFire (const int&);

    // Initialize the flood coupling and its engine (erf.flood.enable)
    void initializeFlood (const int&);

#ifdef ERF_USE_WINDFARM
    // Initialize the windfarm object
    void initializeWindFarm (const int&);
#endif

    // Initialize embedded boundary geometries
    void initializeEB ();

    //! Height-based buildings over a static fitted mesh are mapped through completed, per-level z_phys.
    //! Explicit EB2 shapes (box, plane, sphere) remain in their supplied computational coordinates.
    [[nodiscard]] bool defer_fitted_building_eb () const noexcept {
        std::string geometry = "terrain";
        amrex::ParmParse pp_eb2("eb2");
        pp_eb2.query("geometry", geometry);
        return solverChoice.terrain_type == TerrainType::StaticFittedMesh &&
               solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
               geometry == "terrain";
    }

    // Compute a vector of new MultiFabs by copying from valid region and filling ghost cells
    //
    // NOTE: FillPatch takes in an empty MF, and returns cell-centered + velocities (not momenta)
    //
    // This one works only at level = 0 (base state does not change)
    void FillPatchCrseLevel (int lev, double time,
                             const amrex::Vector<amrex::MultiFab*>& mfs_vel,
                             bool cons_only=false);

    // This one works only at level > 0 (base state does change)
    //
    // allow_perturbational = false keeps the fill of the conserved state from coarse
    //    full-state even with erf.perturbational_interpolation: for a destination that is not
    //    on the layout of base_state[lev], as when RemakeLevel fills the new grids
    void FillPatchFineLevel (int lev, double time,
                             const amrex::Vector<amrex::MultiFab*>& mfs_vel,
                             const amrex::Vector<amrex::MultiFab*>& mfs_mom,
                             bool fillset=true, bool cons_only=false,
                             bool allow_perturbational=true, bool volume_weighted=false);

    // Whether the fills that make a level's grids (regrid, new level) interpolate the
    //    conserved state weighted by detJ: on a terrain-fitted VariableDz mesh
    bool volume_weighted_interp () const;

    // FillPatchTwoLevels for the cell-centered conserved state, perturbational in
    //    Rho_comp, RhoTheta_comp and RhoQ1_comp when perturbational_interp and perturbational
    void FillPatchTwoLevelsCons (int lev, amrex::MultiFab& mf, const amrex::IntVect& nghost,
                                 amrex::Real time,
                                 const amrex::Vector<amrex::MultiFab*>& cmf,
                                 const amrex::Vector<amrex::Real>& ctime,
                                 const amrex::Vector<amrex::MultiFab*>& fmf,
                                 const amrex::Vector<amrex::Real>& ftime,
                                 int scomp, int dcomp, int ncomp, int bccomp,
                                 bool perturbational = true, bool volume_weighted = false);

    // InterpFromCoarseLevel for the whole cell-centered conserved state of a level made from
    //    the coarser one, perturbational in Rho_comp, RhoTheta_comp and RhoQ1_comp when perturbational_interp
    void InterpFromCoarseLevelCons (int lev, amrex::MultiFab& mf, const amrex::IntVect& nghost,
                                    const amrex::MultiFab& cmf, bool volume_weighted = false);


    // Compute new multifabs by copying data from valid region and filling ghost cells.
    // Unlike FillPatch, FillIntermediatePatch will use the supplied multifabs instead of fine level data.
    // This is to support filling boundary cells at an intermediate time between old/new times
    // on the fine level when valid data at a specific time is already available (such as
    // at each RK stage when integrating between initial and final times at a given level).
    //
    // NOTE: FillIntermediatePatch takes in updated momenta, and returns both updated velocity and momenta
    //
    void FillIntermediatePatch (int lev, double time,
                                const amrex::Vector<amrex::MultiFab*>& mfs_vel,
                                const amrex::Vector<amrex::MultiFab*>& mfs_mom,
                                int ng_cons, int ng_vel, bool cons_only, int icomp_cons, int ncomp_cons);

    // Fill all multifabs (and all components) in a vector of multifabs corresponding to the
    // grid variables defined in vars_old and vars_new just as FillCoarsePatch.
    void FillCoarsePatch (int lev, double time);

    // advance a level by dt
    // includes a recursive call for finer levels
    void timeStep (int lev, double time, int iteration);

    // advance a single level for a single time step
    void Advance (int lev, double time, double dt_lev, int iteration, int ncycle);

    // erf.advance_atmosphere = false: the step of a level whose state is held
    void AdvanceWithoutAtmosphere (int lev, double time, double dt_lev);

    // erf.advance_atmosphere = false: abort on the options a held atmosphere cannot serve
    void CheckAdvanceAtmosphere () const;

#ifdef ERF_USE_FIRE
    // advance the fire coupling within the step of level lev (ERF::Advance)
    void AdvanceFireCoupler (int lev, double time, double dt_lev);
#endif

    //! Initialize HSE
    void initHSE ();
    void initHSE (int lev);

    // Fill base_state[lev] by conservative interpolation from base_state[lev-1], then apply
    // the base-state physical bc's.  This is how the part of a fine level that lies inside
    // the domain but outside the fine grids -- and the fine ghost cells -- get their values,
    // so it must run before any construction that overwrites only the fine grids.
    void interp_base_state_from_coarse (int lev);

    //! Initialize Rayleigh damping profiles at a level
    void initRayleigh_at_level (const int& lev);

    //! Initialize sponge profiles at every level that exists
    void initSponge ();

    //! Allocate the sponge profiles at a level
    void initSponge_at_level (int lev);

    //! Set Rayleigh mean profiles at a level from the input sounding
    void setRayleighRefFromSounding_at_level (int lev);

    //! Set sponge mean profiles from the input sponge file at every level that exists
    void setSpongeRefFromSounding (bool restarting);

    //! Set sponge mean profiles at a level from the input sponge file (already read)
    void setSpongeRef_at_level (int lev);

    // a wrapper for estTimeStep()
    void ComputeDt (int step = -1, double cur_time_d = 0.0);

    // the level 0 time step limited by stop_time (ComputeDt)
    [[nodiscard]] double ClampDtToStopTime (double dt_0, double cur_time_d) const;

    // get plotfile name
    [[nodiscard]] std::string PlotFileName (int lev) const;

    // set plotfile variable names
    static amrex::Vector<std::string> PlotFileVarNames (amrex::Vector<std::string> plot_var_names);

    // set which variables and derived quantities go into plotfiles
    void setPlotVariables (const std::string& pp_plot_var_names, amrex::Vector<std::string>& plot_var_names);
    void canonicalizePlot3DVariables (amrex::Vector<std::string>& plot_var_names);
    void appendPlot3DVariables (const amrex::Vector<std::string>& plot_var_names,
                                amrex::Vector<std::string>& a_plot_var_names);
    void setPlotVariables2D (const std::string& pp_plot_var_names, amrex::Vector<std::string>& plot_var_names);
    // append variables to plot
    void appendPlotVariables (const std::string& pp_plot_var_names, amrex::Vector<std::string>& plot_var_names);

    void setSubVolVariables (const std::string& pp_subvol_var_names, amrex::Vector<std::string>& subvol_var_names);

#ifdef ERF_USE_NETCDF
    // Copy from the NC*fabs into the MultiFabs holding the boundary data
    void init_from_wrfbdy (amrex::Vector<amrex::FArrayBox*> x_vel_lateral,
                           amrex::Vector<amrex::FArrayBox*> y_vel_lateral,
                           amrex::Vector<amrex::FArrayBox*> z_vel_lateral,
                           amrex::Vector<amrex::FArrayBox*> T_lateral);

    static double start_bdy_time;
    static double final_bdy_time;
    static bool   use_theta_m_bdy;

    static double start_low_time;
    static double final_low_time;

    static double bdy_time_interval;
    static double low_time_interval;

    // *** *** FArrayBox's for holding the SURFACE data
    // amrex::IArrayBox NC_IVGTYP_fab; // Vegetation type (IVGTYP); Discrete numbers;
    // amrex::FArrayBox NC_z0_fab;     // Surface Roughness, z0 = z0 (IVGTYP)
    // amrex::FArrayBox NC_PSFC_fab;   // Surface pressure

    // TODO: Clarify the relation between SST and TSK
    // amrex::FArrayBox NC_SST_fab;    // Sea Surface Temperature; Defined even for land area
    // amrex::FArrayBox NC_TSK_fab;    // Surface Skin Temperature; Appears to be same as SST...

    // Vectors (over time) of Vector (over variables) of FArrayBoxs for holding the data read from the wrfbdy NetCDF file
    amrex::Vector<amrex::Vector<amrex::FArrayBox>> bdy_data_xlo;
    amrex::Vector<amrex::Vector<amrex::FArrayBox>> bdy_data_xhi;
    amrex::Vector<amrex::Vector<amrex::FArrayBox>> bdy_data_ylo;
    amrex::Vector<amrex::Vector<amrex::FArrayBox>> bdy_data_yhi;

    amrex::Vector<amrex::Vector<amrex::FArrayBox>> low_data_zlo;

    // SST/TSK time slices at a level > 0 that read its own init file, when level 0 reads a
    // wrflowinp file: from the level's own wrflowinp file if it has one, else from its parent
    void init_fine_low_slices (int lev, bool restarting);

    // Read time slice itime of this level's own wrflowinp file into sst_lev[lev], tsk_lev[lev]
    void read_own_low_slice (int lev, int itime, std::unique_ptr<SurfaceLayer>& SurfLayer);

    // Check that this level's wrflowinp file has the same times as level 0's
    void check_own_low_file_times (int lev);

    // Read local PSFC regions from a level's first WRFInput file for legacy checkpoint
    // temperature migration; this is not an input to ongoing SST/TSK updates.
    bool read_psfc_from_own_init_file (int lev, bool allow_uncovered);

    // The full WRF file box in ERF's global index space, including all ancestor nest offsets;
    // optionally return the requested refined file's parent-grid ratio
    amrex::Box wrfinput_file_box (int lev, int file_index, int* ratio_out = nullptr,
                                  amrex::Box* file_local_box = nullptr) const;

    // Build and validate the shared WRF nest hierarchy once at startup/restart.
    void init_wrf_nest_hierarchy ();

    // Construct a BoxArray strictly on active WRF nest footprints at level `lev`
    // (splitting each nest independently by effectiveMaxGridSize) so narrow gaps
    // between sibling nests are never bridged by Berger-Rigoutsos clustering.
    amrex::BoxArray build_wrf_nest_boxarray (int lev) const;

    void MakeNewGridsWithWRF (int lbase, amrex::Real time, int& new_finest,
                              amrex::Vector<amrex::BoxArray>& new_grids);

    void MakeNewGridsFromScratch (amrex::Real time);

    // The cells at a level > 0 that its own init file covers
    amrex::Box nest_box_from_own_init_file (int lev);

    // Validated WRF nest hierarchy shared across tagging, WRFInput init, Noah-MP, and checkpoints.
    erf_wrf_nest::WRFNestHierarchy wrf_nest_hierarchy;

    // Active WRF nest boxes at each level recorded during ErrorEst for exact grid construction.
    amrex::Vector<amrex::Vector<amrex::Box>> active_wrf_boxes_at_level;

    // Maximum value of terrain read in from wrfinput at level 0
    amrex::Real z_top = zero;

#endif // ERF_USE_NETCDF

    // Latitude and Longitude on the grid, always at cell centers: the wrfinput
    // path reads XLAT / XLONG and the metgrid path reads XLAT_M / XLONG_M, both
    // of which are mass-point values, so a consumer that wants the mass point
    // can use these directly.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> lat_m, lon_m;

    // The land, building and soil fields of the wrfinput file that no land model takes (LAI,
    // VEGFRA, TMN, ZNT, ALBEDO, ALBBCK, EMISS, SEAICE, SNOW, SNOWH, building_heights,
    // TSLB, SMOIS, ZS, DZS), as read at the initial
    // time. Filled by init_from_wrfinput when the two-stream force-restore balance runs
    // without a land model (reads_wrf_surface_fields); empty otherwise at a start. Written
    // to the checkpoint and read back on every restart, whatever that run's inputs, so the
    // fields stay in the checkpoints of a run that does not use them; carried onto the new
    // grids by RemakeLevel.
    WRFSurfaceFields wrf_surface_fields;

    //! True when wrf_surface_fields is filled from the wrfinput file at a start: the
    //! two-stream force-restore balance evolves the surface and no land model takes the
    //! fields
    [[nodiscard]] bool reads_wrf_surface_fields () const {
        return (solverChoice.lsm_type == LandSurfaceType::None) &&
               (solverChoice.rad_type == RadiationType::TwoStream) &&
               solverChoice.radChoice.seb_prognostic_enable;
    }

    //! Read the optional WRF building-height field only when it can supply immersed buildings.
    [[nodiscard]] bool reads_wrf_building_heights (int lev) const {
        amrex::ParmParse pp("erf");
        std::string text_file;
        const bool explicit_text = pp.query("buildings_file_name", text_file);
        return !explicit_text && defer_fitted_building_eb() &&
               solverChoice.building_immersed_forcing_resolution(geom[lev]);
    }

    amrex::Vector<std::unique_ptr<amrex::MultiFab>> sinPhi_m, cosPhi_m; // Coriolis factors on the grid

    // Struct for working with the sounding data we take as an input. Its profiles are
    // sampled at the level-0 cell centers; use sounding_at_level for any other level.
    InputSoundingData input_sounding_data;

    // The sounding sampled at the cell centers of each level > 0, built on first use
    // from input_sounding_data (index 0 is unused)
    amrex::Vector<std::unique_ptr<InputSoundingData>> input_sounding_data_fine;

    // Struct for working with the sponge data we take as an input
    InputSpongeData input_sponge_data;

    // Vector (6 planes) of DeviceVectors (ncell in plane) for Dirichlet BC data
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real>> xvel_bc_data;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real>> yvel_bc_data;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real>> zvel_bc_data;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real>> th_bc_data;

    // Terrain-following inflow profiles per face (xlo.inflow_profile = log_law or file)
    amrex::Array<InflowProfile, 2*AMREX_SPACEDIM> m_inflow_profiles;

    // Planar averages for immersed forcing (computed on slow step, used in slow and fast steps)
    amrex::Vector<amrex::TableData<amrex::Real, 1>> r_plane_avg;   // density planar average per level
    amrex::Vector<amrex::TableData<amrex::Real, 1>> t_plane_avg;   // RhoTheta planar average per level

    // Function to read and populate above vectors (if input file exists)
    bool init_Dirichlet_bc_data (const std::string input_file);

    // Build the terrain-following inflow profile of face ori (xlo.inflow_profile)
    void init_inflow_profile (const std::string& bcid, amrex::Orientation ori,
                              const std::string& kind, amrex::ParmParse& pp);

    // Read the file passed to amr.restart and use it as an initial condition for
    // the current simulation. Supports a different number of components and
    // ghost cells.
    void InitializeFromFile ();

    // Initialize the new-time data at a level from the initial_data MultiFab
    void InitializeLevelFromData (int lev, const amrex::MultiFab& initial_data);

    // utility to skip to next line in Header
    static void GotoNextLine (std::istream& is);

    // Single level functions called by advance()
    void post_update (amrex::MultiFab& state_mf, double time, const amrex::Geometry& geom);
    void fill_rhs (amrex::MultiFab& rhs_mf, const amrex::MultiFab& state_mf, double time, const amrex::Geometry& geom);

    ////////////////
    // private data members

    std::unique_ptr<ProblemBase> prob = nullptr;  // problem-specific functions

    amrex::Vector<int> num_boxes_at_level;                   // how many boxes specified at each level by tagging criteria
    amrex::Vector<int> num_files_at_level;                   // how many wrfinput files specified at each level
    amrex::Vector<amrex::Vector<amrex::Box>> boxes_at_level; //      the boxes specified at each level by tagging criteria

    amrex::Vector<int> istep;      // which step?
    int m_restart_step = -1;       // level-0 step of the checkpoint we restarted from (-1: none)
    // Simulation time when each level was first created in its current lifetime.
    amrex::Vector<double> if_level_creation_time;
    amrex::Vector<int> nsubsteps;  // how many substeps on each level?

    // One entry per level: set when that level has just been built by the
    // erf.interp_atmos_from_coarse path, whose atmospheric state comes from FillCoarsePatch
    // and is not yet thermodynamically consistent (rho, theta and qv are interpolated
    // independently).  advance_radiation interpolates the radiation fields from the parent
    // rather than running RRTMGP on that state, and clears the entry once it has done so, so
    // exactly one step is skipped per level creation.
    //
    // NOTE: this is deliberately a flag owned by the level's lifetime rather than a test on
    //       istep[lev].  istep is sized once in ReadParameters and is never reset when a
    //       level is removed, so it carries over from a level's previous life: a level that
    //       ran for fifty steps, was de-refined, and was then re-created would have
    //       istep[lev] == 50 and would silently miss the skip.
    //
    // (using int instead of bool to avoid the std::vector<bool> specialization)
    amrex::Vector<int> rad_interp_from_coarse_pending;

    // Whether rad_fluxes[lev] holds fluxes a radiation call of this run computed, on the
    // level's present life: 0 from the start or restart of the run (the fluxes are not in the
    // checkpoint) and from the creation of the level. advance_radiation sets it to 1 when the
    // model computes the level's fluxes (not on a call between two of erf.rad_freq_in_steps)
    // and to the parent's value when it interpolates them from the parent. A regrid that
    // keeps the level keeps it: the fluxes are carried onto the new grids. The structure
    // coupling hands the fluxes to a model only then (StructureStep::radiation).
    amrex::Vector<int> rad_fluxes_filled;

    // keep track of old time, new time, and time step at each level
    amrex::Vector<double> t_new;
    amrex::Vector<double> t_old;
    amrex::Vector<double> dt;
    amrex::Vector<long> dt_mri_ratio;

#ifndef ERF_USE_MULTIBLOCK
    // Array of multifabs to store the solution at each level of refinement;
    // after advancing a level we use "swap".
    amrex::Vector<amrex::Vector<amrex::MultiFab> > vars_new;
    amrex::Vector<amrex::Vector<amrex::MultiFab> > vars_old;

    // Pressure gradient at each level
    amrex::Vector<amrex::Vector<amrex::MultiFab> > gradp;

    // Velocity time averaged field
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> vel_t_avg;
    amrex::Vector<double> t_avg_cnt;

    // Interval first and second moments used by mean/fluctuation plot fields
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> interval_means;
    amrex::Vector<double> t_mean_cnt;
    // Global one-shot time-reset state; interval_means remains per level.
    int mean_vars_time_reset_done{0};
#endif
    amrex::Vector<std::unique_ptr<MRISplitIntegrator<amrex::Vector<amrex::MultiFab> > > > mri_integrator_mem;

    // Used for anelastic or pseudo-incompressible levels, or when we impose an initial projection
    amrex::Vector<amrex::MultiFab> pp_inc;

    // Pseudo-incompressible (non-EB) levels: the upwind direction on each face (+1, -1, or 0 for
    // a zero momentum, which selects the centered blend), the sign of the momentum the latest
    // projection on the level started from.  The projection maps rho0 theta0 / rho onto the
    // faces with it, and the advection of the cell-centered scalars from the projected state
    // picks its upwind side from it rather than from the sign of the projected mass flux, so
    // that with rho theta = rho0 theta0 the advective flux of (rho theta) is the flux the
    // projection made divergence-free, even where the projection reverses the flow.
    // pi_upw_dir_stage is the copy an RK stage advects with: the stage's projection overwrites
    // pi_upw_dir before erf_slow_rhs_post advects the remaining scalars.
    amrex::Vector<amrex::Array<std::unique_ptr<amrex::MultiFab>,AMREX_SPACEDIM>> pi_upw_dir;
    amrex::Vector<amrex::Array<std::unique_ptr<amrex::MultiFab>,AMREX_SPACEDIM>> pi_upw_dir_stage;

    //! Define pi_upw_dir[lev] and pi_upw_dir_stage[lev] on the level's faces (zero) if needed
    void define_pi_upw_dir (int lev);

    // Pseudo-incompressible (non-EB) levels: the advective part of the (rho theta) RHS of the
    // latest stage (pi_adv_rt), and the rest of that RHS (pi_src: diffusion, implicit diffusion
    // and the sources in cc_src), the non-advective tendency Q of (rho theta).  The projection
    // at the end of the stage imposes div(rho0 theta0 u) = Q + the drift correction, so that the
    // next update keeps rho theta = rho0 theta0 (see project_momenta)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> pi_adv_rt;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> pi_src;

    // Used only for fast substepping
    amrex::Vector<amrex::MultiFab> lagged_delta_rt;
    // The last step's microphysical heating as a (rho theta) tendency, added to the slow RHS
    // of this step and removed before the microphysics (erf.lagged_mp_heating)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> mp_heating;
    // On a moist pseudo-incompressible level: the previewed heating the step's update applied
    // (the stage previews weighted as the RK2 or MidPoint update weights the stage RHS), which
    // remove_lagged_mp_heating takes back out
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> mp_preview;
    amrex::Vector<amrex::MultiFab> avg_xmom;
    amrex::Vector<amrex::MultiFab> avg_ymom;
    amrex::Vector<amrex::MultiFab> avg_zmom;

    // Vector over levels of routines to impose physical boundary conditions
    amrex::Vector<std::unique_ptr<ERFPhysBCFunct_cons>> physbcs_cons;
    amrex::Vector<std::unique_ptr<ERFPhysBCFunct_u>> physbcs_u;
    amrex::Vector<std::unique_ptr<ERFPhysBCFunct_v>> physbcs_v;
    amrex::Vector<std::unique_ptr<ERFPhysBCFunct_w>> physbcs_w;
    amrex::Vector<std::unique_ptr<ERFPhysBCFunct_base>> physbcs_base;
    // The same on the mesh at the end of the stage, z_phys_nd_new (MovingFittedMesh only)
    amrex::Vector<std::unique_ptr<ERFPhysBCFunct_base>> physbcs_base_new;

    // Store primitive variable for MOST BC
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> Theta_prim;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> Qv_prim;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> Qr_prim;

    // Scratch space for time integrator
    amrex::Vector<amrex::MultiFab> rU_old;
    amrex::Vector<amrex::MultiFab> rU_new;
    amrex::Vector<amrex::MultiFab> rV_old;
    amrex::Vector<amrex::MultiFab> rV_new;
    amrex::Vector<amrex::MultiFab> rW_old;
    amrex::Vector<amrex::MultiFab> rW_new;

    // amrex::Vector<amrex::MultiFab> xmom_crse_rhs;
    // amrex::Vector<amrex::MultiFab> ymom_crse_rhs;
    amrex::Vector<amrex::MultiFab> zmom_crse_rhs;

    std::unique_ptr<Microphysics> micro;
    // Water tagged by source region (erf.moisture_tags), or null without tags
    std::unique_ptr<MoistureTags> moisture_tags;
    std::unique_ptr<erf_sbm::SBMStateManager> sbm_state_manager;
    // Declared before SBMTransport so the non-owning interface references in
    // transport are destroyed before these register owners.
    amrex::Vector<std::unique_ptr<erf_sbm::SBMAMRFluxRegister>> sbm_amr_flux_regs;
    std::vector<amrex::Real> sbm_qualification_initial_inventory;
    // Leaf inventory, cumulative outward boundary transfer and its gross scale
    // at the previous erf.sbm_budget_check (or the start or restart).
    std::vector<amrex::Real> sbm_budget_reference_inventory;
    std::vector<double> sbm_budget_reference_outward;
    std::vector<double> sbm_budget_reference_gross;
    std::uint64_t sbm_budget_reference_terms{0};
    // Declared after the state manager so its non-owning layout reference is
    // destroyed before the authoritative SBM owner.
    std::unique_ptr<erf_sbm::SBMTransport> sbm_transport;
    std::unique_ptr<erf_auxiliary::AuxiliaryInertTracer> auxiliary_inert_tracer;
    std::unique_ptr<CloudChamberBudget> cloud_chamber_budget;
    erf_cloud_chamber::Config cloud_chamber_config;
    amrex::Vector<amrex::Vector<amrex::MultiFab*>> qmoist; // (lev,ncomp) rain_accum, snow_accum, graupel_accum, precip_accum
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> precip; // SLM precipitation-rate scratch

    // Variables for wind farm parametrization models

#ifdef ERF_USE_WINDFARM
    std::unique_ptr<WindFarm> windfarm;
    amrex::Vector<amrex::MultiFab> Nturb;
    amrex::Vector<amrex::MultiFab> vars_windfarm; // Fitch: Vabs, Vabsdt, dudt, dvdt, dTKEdt
                                                  // EWP:                 dudt, dvdt, dTKEdt

    amrex::Vector<amrex::MultiFab> SMark; // A multifab that holds an integer corresponding
                                                   // to the number of the wind turbine to sample
                                                   // velocity upstream of the turbine
#endif

    std::unique_ptr<SurfaceModel> m_SurfaceModel = nullptr;

    LandSurface lsm;
    Urban urban;
    amrex::Vector<std::string> lsm_data_name;                // (ncomp) -- e.g., sw_dn_dir/dif_vis/nir, lw_dn, cos_zen
    amrex::Vector<amrex::Vector<amrex::MultiFab*>> lsm_data; // (lev,ncomp) Data for LSM coupling
    amrex::Vector<std::string> lsm_flux_name;                // (ncomp) -- e.g., hfx3, q1fx3, tau13, tau23
    amrex::Vector<amrex::Vector<amrex::MultiFab*>> lsm_flux; // (lev,ncomp) Fluxes from LSM needed by DYCORE
    amrex::Vector<amrex::Vector<amrex::MultiFab*>> urban_data; // (lev,ncomp) Data for urban coupling
    amrex::Vector<std::string> urban_data_name;                // (ncomp) Urban coupling field names
    amrex::Vector<amrex::Vector<amrex::MultiFab*>> urban_flux; // (lev,ncomp) Fluxes from urban model

    LargeScaleForcingData lsf;

    // The large-scale forcing profiles on each level > 0, built on first use from lsf
    // (index 0 is unused)
    amrex::Vector<std::unique_ptr<LargeScaleForcingData>> lsf_fine;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> nudge_data; // holds nudging inputs: tnudge, qnudge, unudge, vnudge
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> lsf_data; //  holds large scale forcing tendencies: ttend, qtend, wsub

    amrex::Vector<std::unique_ptr<IRadiation>> rad; // Radiation model at each level
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> qheating_rates;  // radiation heating rate source terms (SW, LW) (DYCORE)
    // Radiation fluxes (SW up, SW down, LW up, LW down) [W/m^2] at the
    // interfaces (OUTPUT ONLY). Index k holds the lower interface of layer k
    // (k = klo is the surface); the top-of-atmosphere interface is stored in
    // the z-ghost cell k = khi + 1, so the array has one ghost cell in z.
    // Both RRTMGP and the two-stream model fill all nz + 1 levels.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> rad_fluxes;

    amrex::Real solar_declin = 0.0;
    amrex::Real calday = 0.0;

    // Two-stream radiation model (erf.radiation_model = TwoStream): owns its
    // surface property fields and flux diagnostics; every call from ERF is behind
    // a test of solverChoice.rad_type == RadiationType::TwoStream.
    TwoStreamRadiation two_stream_rad;
    // The force-restore ground of the surface energy balance (erf.radiation.seb_enable):
    // its state, forcing, step, diagnostics and checkpoint. The two-stream model drives
    // it (attached in the constructor), or RRTMGP through rrtmgp_land. ERF's calls do not
    // test the radiation type: each method is a no-op, and each accessor returns nullptr,
    // without the balance (force_restore_land.active()).
    ForceRestoreLand force_restore_land;
    // RRTMGP as the radiation of the force-restore ground: the down fluxes held between
    // RRTMGP calls and the ground's net radiation and step (rrtmgp_land.active()).
    ForceRestoreRRTMGP rrtmgp_land;
    TopographicShading topographic_radiation;

    amrex::Vector<std::unique_ptr<ShocDriver>> native_shoc_driver; // Native SHOC model at each level
    amrex::Vector<std::unique_ptr<mynnedmf::MYNNEDMFState>> mynnedmf_state; // MYNN-EDMF state at each level

    bool plot_rad = false;
    int rad_datalog_int = -1;

    // Fillpatcher classes for coarse-fine boundaries
    int cf_width{0};
    int cf_set_width{0};

    // erf.perturbational_interpolation: fill rho, rho theta and (with moisture) rho qv from the
    //    coarser level (the c/f ghost cells, and the cells a regrid newly covers) by interpolating
    //    rho - rho0, rho theta - rho0 theta0 and rho qv - rho0 qv0 and adding back the fine base
    //    state.  On by default; false interpolates rho, rho theta and rho qv themselves.
    bool perturbational_interp{true};

    // erf.perturbational_average_down: average down rho - rho0, rho theta - rho0 theta0 and (with
    //    moisture) rho qv - rho0 qv0 and add back the coarse base state, so that a fine level in
    //    its base state averages to the coarse base state whatever the two levels' heights.
    //    Off by default.
    bool perturbational_avgdown{false};
    amrex::Vector<ERFFillPatcher> FPr_c;
    amrex::Vector<ERFFillPatcher> FPr_u;
    amrex::Vector<ERFFillPatcher> FPr_v;
    amrex::Vector<ERFFillPatcher> FPr_w;

    // Diffusive stresses and Smag
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> Tau;
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> Tau_corr; // correction to tau for implicit
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> eddyDiffs_lev;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> SmnSmn_lev;

    // Sea Surface Temps, Skin Temperature and Land Masks (lev, ntimes)
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>>  sst_lev;
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>>  tsk_lev;
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> lmask_lev;
    // Original 0/1 land-water classification, before immersed buildings temporarily
    // replace it with 2.  This lets a moved building footprint restore water as water.
    amrex::Vector<std::unique_ptr<amrex::iMultiFab>> underlying_lmask_lev;

    // Land grid types and urban fraction
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> land_type_lev;
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> soil_type_lev;
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>>  urb_frac_lev;

    // Other SFS terms
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> SFS_hfx1_lev, SFS_hfx2_lev, SFS_hfx3_lev;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> SFS_diss_lev;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> SFS_q1fx1_lev, SFS_q1fx2_lev, SFS_q1fx3_lev;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> SFS_q2fx3_lev;

    // Diffusive fluxes for EB
    // Tau_EB[level][component][grid_type]
    amrex::Vector<amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>>> Tau_EB;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> hfx3_EB;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> qfx3_EB;

    // Grid stretching
    amrex::Vector<amrex::Vector<amrex::Real>> zlevels_stag; // nominal height levels

    // Data structures for terrain-fitted coordinates
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> z_phys_nd;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> z_phys_cc;

    // Height of the bottom of the domain at each node, like z_phys_nd at its bottom: on
    // ba2d[lev] made nodal in x and y, with z_phys_nd's ghost cells in x and y; see update_zsfc_nd
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> z_sfc_nd;

    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   detJ_cc;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   ax;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   ay;

    // Layout of the coarse/fine z-face data of each level that stops inside the domain in z
    // (cf_zface_layout), kept until the level's grids or distribution change, so that every
    // fill reuses the same plane BoxArrays and DistributionMapping (and their copy patterns)
    struct CFZFaceLayout {
        amrex::BoxArray fba;                                // the grids it was made for
        amrex::DistributionMapping fdm;
        std::map<int, amrex::Vector<amrex::Box>> patches;   // coarse/fine w-faces, per box
        amrex::Vector<int> slab_box;                        // box of the level each slab belongs to
        amrex::DistributionMapping sdm;                     // the slabs' (and planes') distribution
        amrex::BoxArray ba_r, ba_ru, ba_rv, ba_rw, ba_rz;   // coarse planes: cells, faces, nodes
        amrex::BoxArray ba_mu, ba_mv;                       // coarse planes: map factors (2D)
        amrex::BoxArray ba_cf, ba_cx, ba_cy;                // coarse Omega, (rho u), (rho v)
        amrex::BoxArray ba_f, ba_x, ba_y;                   // fine slabs
    };
    const CFZFaceLayout& cf_zface_layout (int lev);
    std::map<int, CFZFaceLayout> m_cf_zface_cache;

    amrex::Vector<CFFluxHistory> m_cf_flux_hist;

    static bool cf_flux_history_enabled ();
    bool cf_flux_history_active (int crse_lev) const;
    bool cf_fine_momentum_active (int lev) const;
public:
    // The side of level lev on the x- and y- coarse/fine faces it owns, for the conversions
    // between velocity and momentum of the state cons there (MomentumToVelocity,
    // VelocityToMomentum); null where it owns none, or where cons is not on its grids
    // (ERF_CFFineMomentum.cpp)
    std::array<const amrex::MultiFab*,2> cf_fine_side (int lev, const amrex::MultiFab& cons);
private:
    void cf_fine_momentum_record (int crse_lev, int fast_step, int n_sub,
                                  double t_beg, double t_end,
                                  const amrex::MultiFab& cons_old, const amrex::MultiFab& cons_new,
                                  bool substeps);
    void cf_flux_history_record (int crse_lev, int fast_step, int n_sub,
                                 amrex::Real t_beg, amrex::Real t_end,
                                 const amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>& rec,
                                 const amrex::MultiFab& rho_w_old, const amrex::MultiFab& rho_w_new);
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   az;

    amrex::Vector<std::unique_ptr<amrex::MultiFab>> z_phys_nd_src;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> z_phys_cc_src;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   detJ_cc_src;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   ax_src;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   ay_src;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   az_src;

    amrex::Vector<std::unique_ptr<amrex::MultiFab>> z_phys_nd_new;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>   detJ_cc_new;

    amrex::Vector<std::unique_ptr<amrex::MultiFab>> z_t_rk;

    // Immersed-boundary surface energy balance: inputs and one face set per level
    IBSEBParams ibseb_params;
    amrex::Vector<std::unique_ptr<IBFaceSet>> m_ibseb;
    TwoStreamRadiation::OrbitalCache ibseb_orbit;   ///< Orbit of the year for erf.ibseb.sun_mode = two_stream
    amrex::Real ibseb_z_i_level0 = 0.0;             ///< Level 0's bulk-Richardson depth of its current step, for the refined levels

    // Data structures for terrain immersed forcing
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> terrain_blanking;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> terrain_blanking_xface;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> terrain_blanking_yface;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> terrain_blanking_zface;
    // Wall-face masks of the fraction-stress immersed wall law (erf.if_wall_form = fraction_stress):
    // zero on the bottom face of the wall cell of each x-face (xz edges) and y-face (yz edges) column,
    // the spacing factor on the face above it, one elsewhere
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> ib_wall_face13;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> ib_wall_face23;
    // and the same for the cell columns (z faces), applied to the vertical diffusive fluxes of theta and TKE
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> ib_wall_face33;
    // kinematic wall heat flux -u* theta* of the fraction-stress law in the wall cell (zero elsewhere),
    // written by the immersed scalar forcing, read as the TKE buoyancy flux on the wall face
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> ib_wall_hfx;
    // kinematic wall moisture flux -u* q* of the fraction-stress law in the wall cell (zero elsewhere;
    // allocated with a moisture model that carries water vapor), written by the immersed scalar
    // forcing, read as the water vapor flux on the wall face (qfx1_z: the moist TKE buoyancy, the output)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> ib_wall_qfx;
    // wall value of the k-eqn TKE in the wall cell (erf.if_wall_tke; -1 elsewhere), written by the
    // immersed scalar forcing; with erf.if_wall_tke_time_factor = 1 the cell is held at it after
    // every stage and in the implicit TKE solve
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> ib_wall_ktarget;
    // Height the immersed wall distance is measured from in each column (fraction-stress law with
    // RANS), on the level's BoxArray flattened to its bottom cell; a fine box that does not see the
    // surface of a column takes it from the coarser level
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> ib_wall_height;

    // Wall distance function
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>  walldist;

    // Map scale factors -- vector across levels of vector across types
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> mapfac;

    // Mask to be used to identify cells covered by finer level (if level > 0)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> fine_mask;

    amrex::Vector<amrex::Vector<amrex::Real>> stretched_dz_h;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real>> stretched_dz_d;

    amrex::Vector<amrex::MultiFab> base_state;
    amrex::Vector<amrex::MultiFab> base_state_new;

    // Wave coupling data
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> Hwave;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> Lwave;

    // array of flux registers
    amrex::Vector<std::unique_ptr<amrex::YAFluxRegister>> advflux_reg;

    // A BCRec is essentially a 2*DIM integer array storing the boundary
    // condition type at each lo/hi walls in each direction. We have one BCRec
    // for each component of the cell-centered variables and each velocity component.
    amrex::Vector           <amrex::BCRec> domain_bcs_type;
    amrex::Gpu::DeviceVector<amrex::BCRec> domain_bcs_type_d;

    // We store these so that we can print them out in the job_info file
    amrex::Array<std::string,2*AMREX_SPACEDIM> domain_bc_type;

    // These hold the Dirichlet values at walls which need them ...
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>, AMREX_SPACEDIM+NBCVAR_max> m_bc_extdir_vals;

    // These hold the Neumann values at walls which need them ...
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>, AMREX_SPACEDIM+NBCVAR_max> m_bc_neumann_vals;

    // Host-side, face-local metadata for solid-wall scalar inputs. This is
    // deliberately separate from the values copied into device ghost-fill
    // kernels so explicit zero values remain distinguishable from omission.
    amrex::Array<amrex::Array<erf_wall_scalar_bc::WallScalarBCIntent, AMREX_SPACEDIM*2>, NBCVAR_max>
        m_wall_scalar_bc_intent{};

    // Per-face flag: non-reflecting inflow (extrapolate RhoTheta instead of prescribing)
    amrex::Array<bool, AMREX_SPACEDIM*2> m_bc_nonreflecting = {{false}};
    // Per face: whether its Dirichlet theta comes from a dirichlet_file, and in which form
    // (0: not from a file, 1: the file holds rho*theta, 2: the file holds theta)
    amrex::Array<int, AMREX_SPACEDIM*2> m_th_file_face = {{0}};
    // Per face: whether it reads a <face>.dirichlet_file (checked in InitData_post)
    amrex::Array<bool, AMREX_SPACEDIM*2> m_dirichlet_file_face = {{false}};
    // Per conserved BC component and face: 1 where an anelastic or pseudo-incompressible inflow or inflow_outflow face
    // was given a primitive value (<face>.theta, scalar, qv, qc, KE).  m_bc_extdir_vals then
    // holds that primitive value, made conserved with the interior density
    amrex::Array<amrex::Array<int, AMREX_SPACEDIM*2>, NBCVAR_max> m_bc_prim_given{};

    // These are the "physical" boundary condition types (e.g. "inflow")
    amrex::GpuArray<ERF_BC, AMREX_SPACEDIM*2> phys_bc_type;

    // These are the masks for the thin immersed body
    amrex::Vector<std::unique_ptr<amrex::iMultiFab>> xflux_imask;
    amrex::Vector<std::unique_ptr<amrex::iMultiFab>> yflux_imask;
    amrex::Vector<std::unique_ptr<amrex::iMultiFab>> zflux_imask;
    //amrex::Vector<std::unique_ptr<amrex::iMultiFab>> overset_imask;

    // These are the body forces that result from the thin immersed body
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> thin_xforce;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> thin_yforce;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> thin_zforce;

    static int last_plot3d_file_step_1;
    static int last_plot3d_file_step_2;
    static int last_plot2d_file_step_1;
    static int last_plot2d_file_step_2;
    static int last_check_file_step;

    // Despite the names, the *_time trackers (and last_subvol_time, last_fire_plot_time)
    // hold the time the NEXT output with a period is due: writeNow() fires once the time
    // reaches it (less 0.1*dt), and each write then adds one period
    static double last_plot3d_file_time_1;
    static double last_plot3d_file_time_2;
    static double last_plot2d_file_time_1;
    static double last_plot2d_file_time_2;
    static double last_check_file_time;

#ifdef ERF_USE_FIRE
    static double last_fire_plot_time;   // double: writeNow() takes double&, as for the other plot times
#endif
#ifdef ERF_USE_FLOOD
    static double last_flood_plot_time;  // double: writeNow() takes double&, as for the other plot times
#endif

    amrex::Vector<int> last_subvol_step;
    amrex::Vector<double> last_subvol_time;

    static bool plot_file_on_restart;

    // Output control
    const int datwidth = 14;
    const int datprecision = 6;
    const int timeprecision = 13; // e.g., 1-yr LES: 31,536,000 s with dt ~ amrex::Real(0.01) ==> min prec = 10
                                  // epoch time for 2030-01-01 00:00:00 is 1,893,456,000 s with dt ~ amrex::Real(0.01) ==> min prec = 12

    ////////////////
    // runtime parameters

    // Maximum number of steps
    int max_step = -1;

    // Start and stop times
    static double start_time;
    static double  stop_time;

    bool use_datetime = false;
    const std::string datetime_format = "%Y-%m-%d %H:%M:%S"; // ISO 8601 standard

    // if >= 0 we restart from a checkpoint
    std::string restart_chkfile = "";

    // Host-only metadata shared by all native output paths. It never enters
    // device code or changes the model state read from a checkpoint.
    erf_provenance::ExecutionProvenance execution_provenance;

    // Time step controls
    static amrex::Real cfl;
    static amrex::Real sub_cfl;
    static amrex::Real init_shrink;
    static amrex::Real change_max;
    static double dt_max_initial;
    static double dt_max;

    // Explicit eddy-diffusion time-step check (opt-in): warn when dt * rate exceeds
    // diffusive_cfl (diffusive_dt_check) and optionally limit an adaptive dt to it
    static bool diffusive_dt_check;
    static bool diffusive_dt_limit;
    static amrex::Real diffusive_cfl;
    // true until the first ComputeDt of this run has finished (restart hold of the limit)
    bool diffusive_first_call = true;
    // largest Fourier number already reported per level (warnings repeat only when it grows)
    amrex::Vector<amrex::Real> diffusive_fourier_warned;
    // grids on which, and value at which, the terrain slope factor was last reported, per level
    amrex::Vector<amrex::BoxArray> slope_report_grids;
    // grids on which the open-face terrain slope was last checked, and the faces already
    // reported, per level (WarnSteepTerrainAtOpenFaces)
    amrex::Vector<amrex::BoxArray> openface_grids;
    amrex::Vector<amrex::Array<bool,4>> openface_warned;
    // grids on which the CFL limit of a fixed dt was last checked, per level, and whether the
    // fixed dt was since reported above erf.cfl on them (CheckFixedDtCFLLimit)
    amrex::Vector<amrex::BoxArray> fixed_dt_check_grids;
    amrex::Vector<int> fixed_dt_cfl_warned;
    // grids on which the stability of the constant beta_s was last checked, per level
    // (CheckBetaSStability)
    amrex::Vector<amrex::BoxArray> beta_s_check_grids;
    amrex::Vector<amrex::Real> slope_report_alpha;

    // Fixed dt at each level (only used if positive)
    amrex::Vector<double> fixed_dt;
    amrex::Vector<double> fixed_fast_dt;
    // The fixed dt and fixed fast dt at each level as the inputs give them, before the CFL limit
    // lowers them (written to the checkpoint with the lowered values)
    amrex::Vector<double> fixed_dt_input;
    amrex::Vector<double> fixed_fast_dt_input;
    static int fixed_mri_dt_ratio;
    // Lower a fixed dt that exceeds the CFL limit erf.cfl to the Courant number min(erf.cfl, 0.8)
    // (erf.fixed_dt_cfl_limit, default true; ComputeDt)
    static bool fixed_dt_cfl_limit;

    // how often each level regrids the higher levels of refinement
    // (after a level advances that many time steps)
    int regrid_int = -1;

    // Should we regrid level 0 after restart if Ngrids < Nprocs or
    //    max_grid_size has changed?
    bool regrid_level_0_on_restart = false;

    //
    // The grids each level's checkpoint was written on, and whether level 0's grids actually
    // moved when it was read. ReadCheckpointFile decides the level-0 grids before it builds
    // the levels, so every field is read on the grids in the file and redistributed onto the
    // grids the run will use; these carry the former. Empty away from a restart.
    //
    amrex::Vector<amrex::BoxArray>            ba_chkfile;
    amrex::Vector<amrex::DistributionMapping> dm_chkfile;
    bool regrid_level_0_on_restart_in_effect = false;

    //
    // Read one checkpoint MultiFab and deposit it into dst, which may live on different grids.
    //
    // The source is read into an undefined MultiFab, which VisMF::Read then defines on the
    // BoxArray recorded in the file, so no caller needs to know the checkpoint's grids. Only
    // the VALID cells of the source are offered by default: a file's ghost cells are not
    // guaranteed to agree with its valid data, and ParallelCopy intersects the grown source
    // with the grown destination without any ordering guarantee between overlapping sources,
    // so offering them can land stale values in valid cells (issue 4225). Pass
    // src_ghosts = true only for a field whose halo the checkpoint carries deliberately and
    // whose exterior halo cannot be rebuilt -- the terrain heights are the case that needs it.
    //
    void read_checkpoint_mf (amrex::MultiFab& dst,
                             const std::string& mf_name,
                             int lev,
                             int scomp, int dcomp, int ncomp,
                             const amrex::IntVect& dst_ghosts,
                             bool src_ghosts = false);

    //
    // As above, returning false instead of aborting when the file is not there, for fields a
    // older checkpoint may not carry.
    //
    bool read_checkpoint_mf_if_present (amrex::MultiFab& dst,
                                        const std::string& mf_name,
                                        int lev,
                                        int scomp, int dcomp, int ncomp,
                                        const amrex::IntVect& dst_ghosts,
                                        bool src_ghosts = false);

    // plotfile prefix and frequency
    std::string plot3d_file_1 {"plt_1_"};
    std::string plot3d_file_2 {"plt_2_"};
    std::string plot2d_file_1 {"plt2d_1_"};
    std::string plot2d_file_2 {"plt2d_2_"};
    std::string subvol_file {"subvol"};
    int m_plot3d_int_1 = -1;
    int m_plot3d_int_2 = -1;
    int m_plot2d_int_1 = -1;
    int m_plot2d_int_2 = -1;

    amrex::Vector<int> m_subvol_int;
    amrex::Vector<double> m_subvol_per;

    double m_plot3d_per_1 = -1.0;
    double m_plot3d_per_2 = -1.0;
    double m_plot2d_per_1 = -1.0;
    double m_plot2d_per_2 = -1.0;
    bool m_plot_face_vels = false;
    bool m_plot_face_perturbations = false;
    bool m_plot_face_terrain_blanking = false;

    bool plot_lsm = false;
    bool plot_surfmodel = false;

    // other sampling output control
    int profile_int = -1;
    bool destag_profiles = true;

    // Checkpoint type, prefix and frequency
    std::string check_file {"chk"};
    int m_check_int = -1;
    double m_check_per = -1.0;

    amrex::Vector<std::string> subvol3d_var_names;

    amrex::Vector<std::string> plot3d_var_names_1;
    amrex::Vector<std::string> plot3d_var_names_2;
    amrex::Vector<std::string> plot2d_var_names_1;
    amrex::Vector<std::string> plot2d_var_names_2;
    // erf.plot2d.cloud_optics.*, read and checked at startup; the resolved values
    // are printed once, when a Plot2D stream or a station first needs them
    plotfile2d::CloudOpticsParameters cloud_optics_parameters;
    bool cloud_optics_parameters_printed = false;
    // erf.plot2d.cloudy_pbl.*, read and checked at startup; the resolved values
    // are printed once, when a Plot2D stream first needs them
    plotfile2d::CloudyPBLParameters cloudy_pbl_parameters;
    bool cloudy_pbl_parameters_printed = false;
    // Raw conserved-state names in component order; the list and its
    // name-to-component map live together in IO/ERF_PlotfileSelection.H
    const amrex::Vector<std::string> cons_names = erf_plotfile::plot3d_conserved_state_names();

    // **************************************************************************************
    // NOTE: The order of variable names here **MUST MATCH THE ORDER** in IO/ERF_Plotfile.cpp
    // **************************************************************************************
    const amrex::Vector<std::string> derived_names {"temp", "theta", "KE", "scalar", "soundspeed", "pert_t",
                                                    "reflectivity","max_reflectivity", "precipitable", "mucape",
                                                    "vorticity_x","vorticity_y","vorticity_z",
                                                    "helicity", "local_helicity", "vort_stretching",
                                                    "lateral_convergence",
                                                    "magvel", "divU",
                                                    "pres_hse", "dens_hse", "theta_hse", "pi_hse", "qv_hse",
                                                    "pressure", "pert_pres", "pert_dens",
                                                    "buoyancy", "eq_pot_temp", "VPD",
#ifdef ERF_USE_WINDFARM
                                                    "num_turb", "SMark0", "SMark1",
#endif
                                                    "dpdx", "dpdy", "dpdz", "pres_hse_x", "pres_hse_y",
                                                    "z_phys", "detJ", "h_xi", "h_eta", "h_zeta",
                                                    "mapfac", "lat_m", "lon_m",
                                                    // Time averaged velocity
                                                    "u_t_avg", "v_t_avg", "w_t_avg", "umag_t_avg",
                                                    // Interval means and resolved turbulence moments
                                                    "u_mean", "v_mean", "w_mean", "theta_mean",
                                                    "uu_mean", "vv_mean", "ww_mean", "uw_mean", "vw_mean", "wtheta_mean",
                                                    "uu_fluct", "vv_fluct", "ww_fluct", "uw_fluct", "vw_fluct", "wtheta_fluct", "tke_resolved",
                                                    // eddy viscosity
                                                    "nut",
                                                    // eddy diffusivity of momentum
                                                    "Kmv","Kmh",
                                                    // eddy diffusivity of heat
                                                    "Khv","Khh",
                                                    // turbulence lengthscale
                                                    "Lturb",
                                                    // k-eqn RANS: smoothed turbulent Richardson number and stability functions
                                                    "Rt", "cmu", "cmu_prime",
                                                    // k-eqn RANS: eddy viscosity over its realizability cap
                                                    "cap_ratio",
                                                    // k-eqn RANS: N^2 and S of the long-tail stable mixing
                                                    "lt_N2", "lt_shear",
                                                    // native SHOC diagnostics
                                                    "pblh", "shoc_cldfrac", "shoc_ql", "shoc_ql2", "shoc_cond",
                                                    "wqls_sec", "wthv_sec", "w_sec",
                                                    "thl_sec", "qw_sec", "qwthl_sec", "wthl_sec", "wqw_sec", "w3",
                                                    "brunt", "isotropy", "shear_prod", "buoy_prod", "diss_tke",
                                                    // MYNN-EDMF diagnostics (subgrid clouds; plumes with erf.mynnedmf.diagnostics)
                                                    "mynn_cldfrac", "mynn_qc_bl", "mynn_qi_bl",
                                                    "mynn_edmf_a", "mynn_edmf_w", "mynn_edmf_qt", "mynn_edmf_thl", "mynn_edmf_qc",
                                                    "mynn_uw", "mynn_vw", "mynn_wthl", "mynn_wqv",
                                                    "mynn_ztop", "mynn_maxmf",
                                                    // wall distance
                                                    "walldist",
                                                    // dissipation
                                                    "diss",
                                                    // moisture vars
                                                    "moist_density", "qv", "qc", "qi", "qrain", "qsnow", "qgraup",
                                                    "qt", "qn", "qp", "qsat", "nc", "ni", "nr", "ns", "ng", "nn",
                                                    "rain_accum", "snow_accum", "graupel_accum", "precip_accum",
                                                    "rel_humidity", "condensation_rate",
                                                    // Terrain IB mask
                                                    "terrain_IB_mask",
                                                    "ibseb_nfaces", "ibseb_tskin",
                                                    "ibseb_sw_abs", "ibseb_shadow",
                                                    "ibseb_lw_net", "ibseb_f_sky", "ibseb_H", "ibseb_G",
                                                    // EB variables
                                                    "volfrac"
                                                    ,"qsrc_sw", "qsrc_lw",
                                                    "Tau11", "Tau12", "Tau13", "Tau21", "Tau22", "Tau23", "Tau31", "Tau32", "Tau33",
                                                    "hfx1", "hfx2", "hfx3", "q1fx1", "q1fx2", "q1fx3", "q2fx3"
                                                   };

    // **************************************************************************************
    // NOTE: This is the set of derived variables that WriteSubvolume knows how to fill; it
    //       is an unordered allow-list, since setSubVolVariables walks "derived_names" and
    //       keeps the entries found here.  That means the names are selected in
    //       "derived_names" order, which is the order WriteSubvolume must compute them in.
    // **************************************************************************************
    const amrex::Vector<std::string> derived_subvol_names {"soundspeed", "temp", "theta", "KE", "scalar",
                                                           "precipitable", "mucape"};

    // algorithm choices
    static SolverChoice solverChoice;

    // Turbulent perturbation structure
    TurbulentPerturbation turbPert;

#ifdef ERF_USE_PARTICLES
    // Particle container with all particle species
    ParticleData particleData;

    // variables and functions for tracers particles
    bool  m_use_tracer_particles; /*!< tracer particles that advect with flow with optional sedimentation */

    /*! Read tracer and hydro particles parameters */
    void readTracersParams ();

    /*! Initialize tracer and hydro particles */
    void initializeTracers ( amrex::ParGDBBase*,
                             const amrex::Vector<std::unique_ptr<amrex::MultiFab>>&,
                             const double time);

    /*! Restart tracer and hydro particles */
    void restartTracers ( amrex::ParGDBBase*, const std::string& );

    /*! Evolve tracers and hydro particles */
    void evolveTracers ( int,
                        double,
                        amrex::Vector<amrex::Vector<amrex::MultiFab>>&,
                        const amrex::Vector<std::unique_ptr<amrex::MultiFab>>& );

#endif

#ifdef ERF_USE_MULTIBLOCK
    MultiBlockContainer *m_mbc = nullptr;
#endif

    static int verbose;
    static int mg_verbose;
    static bool use_fft;

    static int check_for_nans;

    // Diagnostic output interval
    static int sum_interval;
    static int pert_interval;
    static double sum_per;

    // Write in native AMReX or NetCDF format for each plotfile
    static PlotFileType plotfile3d_type_1;
    static PlotFileType plotfile3d_type_2;
    static PlotFileType plotfile2d_type_1;
    static PlotFileType plotfile2d_type_2;

    int file_name_digits = 5;
    bool use_real_time_in_pltname = false;

    // NetCDF initialization (wrfinput) file
    static amrex::Vector<amrex::Vector<std::string>> nc_init_file;
    static amrex::Vector<amrex::Vector<int>> have_read_nc_init_file;
    // When each nest init file starts, relative to level 0 (see set_nest_start_times),
    //     and whether ErrorEst has tagged its box since it started
    static amrex::Vector<amrex::Vector<double>> nc_init_file_start;
    static amrex::Vector<amrex::Vector<int>> have_tagged_nc_init_file;

    // NetCDF initialization (wrfbdy/met_em) file
    static std::string nc_bdy_file;
    int real_width{0};
    bool real_extrap_w{true};

    // NetCDF initialization of zlo boundary values
    static std::string nc_low_file;

    // Per-level wrflowinp files (erf.nc_low_file_<lev>) for levels > 0 that read their own
    // init file; entry 0 is unused (level 0 always uses nc_low_file)
    static amrex::Vector<std::string> nc_low_file_at_level;

    // Options for vertical interpolation of met_em*.nc data.
    bool        metgrid_debug_quiescent{false};
    bool        metgrid_debug_isothermal{false};
    bool        metgrid_debug_dry{false};
    bool        metgrid_debug_psfc{false};
    bool        metgrid_debug_msf{false};
    bool        metgrid_interp_theta{false};
    bool        metgrid_basic_linear{false};
    bool        metgrid_use_below_sfc{true};
    bool        metgrid_use_sfc{true};
    bool        metgrid_retain_sfc{false};
    amrex::Real metgrid_proximity{amrex::Real(500.0)};
    int         metgrid_order{2};
    int         metgrid_force_sfc_k{6};

    // Options for ERF boundary files for real simulations.
    bool        write_erfbdy{false};   // User-settable: write erfbdy during initialization
    bool        use_erfbdy{false};     // User-settable for wrfinput: read erfbdy instead of
                                       //    nc_bdy_file.  Set internally for metgrid and on restart.
    std::string erfbdy_file{"erfbdy"}; // User-settable: erfbdy file name
    int         nvars_erfbdy{0};       // Internal: number of variables in erfbdy

    amrex::Vector<amrex::BoxArray> ba1d;
    amrex::Vector<amrex::BoxArray> ba2d;

    // Vertical extent of the grid column over each (i,j), stored on ba2d (so the
    // compressed z index is 0) with one ghost cell in x and y so that a box can also
    // read the extent of the column on the other side of each of its faces.
    //     component 0 : smallEnd(2) of the box covering this column
    //     component 1 : bigEnd(2)   of the box covering this column
    // Ghost entries that no box covers keep the "unconstraining" sentinels below.
    // This is well defined only because grids may not be split in the vertical --
    // see ERF::grids_are_split_in_z.  Used by the implicit vertical diffusion solves.
    amrex::Vector<std::unique_ptr<amrex::iMultiFab>> column_kextent;

    // Masks of the coarse/fine ghost cells (1 there, 0 elsewhere) used by
    // FillCoarseFineGhostsForImplicit: entry 0 is cell-centered with two ghost cells, entries
    // 1-3 are on the x-, y- and z-faces with one ghost cell.  Built on first use
    // and rebuilt whenever the grids they were built on change.
    amrex::Vector<amrex::Array<std::unique_ptr<amrex::iMultiFab>,AMREX_SPACEDIM+1>> cf_implicit_mask;

    const amrex::iMultiFab& get_cf_implicit_mask (int lev, int which, const amrex::BoxArray& ba,
                                                  const amrex::DistributionMapping& dm,
                                                  const amrex::IntVect& ng);

    static constexpr int column_kextent_lo_sentinel = std::numeric_limits<int>::min()/2;
    static constexpr int column_kextent_hi_sentinel = std::numeric_limits<int>::max()/2;

    void define_column_kextent (int lev, const amrex::BoxArray& ba,
                                const amrex::DistributionMapping& dm);

    static bool grids_are_split_in_z (const amrex::BoxArray& ba);

    // The six parameters defining the WRF analytic reference profile, plus the layer
    // interfaces derived from them.  These are read from the LEVEL 0 wrfinput file only
    // and then shared by every level: the levels of an AMR hierarchy must be built from
    // one reference profile, or their base states cannot agree across the coarse/fine
    // interface.  (A nested wrfinput file that disagrees produces a warning.)
    BaseStateParams wrf_bsp;

    std::unique_ptr<amrex::MultiFab> wrf_C1H;
    std::unique_ptr<amrex::MultiFab> wrf_C2H;
    // Hybrid coefficients on full (w) levels, used to decouple the wrfbdy geopotential
    std::unique_ptr<amrex::MultiFab> wrf_C1F;
    std::unique_ptr<amrex::MultiFab> wrf_C2F;
    std::unique_ptr<amrex::MultiFab> wrf_MUB;
    std::unique_ptr<amrex::MultiFab> wrf_RDNW;
    std::unique_ptr<amrex::MultiFab> wrf_PHB; // Base geopotential

    amrex::Vector<std::unique_ptr<amrex::MultiFab>> mf_PSFC;

    // erf.regrid_keep_file_maps: the time-independent fields a level read from its own init file
    //    (erf.nc_init_file_<lev>), kept over all of the file's region from the level's first regrid
    //    on. RemakeLevel fills the cells a regrid adds from them rather than from the coarser
    //    level. The level must start on the whole of the file's region. A checkpoint holds them once
    //    they are kept (Level_<lev>/FileMap_*), so a restart may start on a smaller level.
    bool regrid_keep_file_maps {false};
    struct FileMaps {
        bool saved = false;
        std::unique_ptr<amrex::MultiFab> z_nd, psfc, lat, lon, sin_phi, cos_phi, sst, tsk;
        amrex::Vector<std::unique_ptr<amrex::MultiFab>> mapfac;
        std::unique_ptr<amrex::iMultiFab> lmask, underlying_lmask, land_type, soil_type;
    };
    amrex::Vector<FileMaps> file_maps;
    void save_file_maps (int lev);
    void write_file_maps (int lev, const std::string& checkpointname) const;
    void restore_file_maps ();
    [[nodiscard]] bool has_file_maps (int lev) const {
        return lev < static_cast<int>(file_maps.size()) && file_maps[lev].saved;
    }
    //! Overwrite dst, where map covers it (ghost cells included), with map
    template <class FAB>
    void copy_file_map (amrex::FabArray<FAB>* dst, const amrex::FabArray<FAB>* map, int lev) const {
        if (!dst || !map) { return; }
        dst->ParallelCopy(*map, 0, 0, 1, map->nGrowVect(), dst->nGrowVect(), geom[lev].periodicity());
        dst->FillBoundary(geom[lev].periodicity());
    }

    // 2D BndryRegister output (for ingestion in AMR-Wind)
    static int         output_bndry_planes;
    static int         bndry_output_planes_interval;
    static double bndry_output_planes_per;
    static double bndry_output_planes_start_time;

    // 2D BndryRegister input
    static int          input_bndry_planes;

    static int ng_dens_hse;
    static int ng_pres_hse;

    // Custom source terms
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> rhotheta_src;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> rhoqt_src;

    amrex::Vector<           amrex::Vector<amrex::Real> > h_w_subsid;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real> > d_w_subsid;

    amrex::Vector<           amrex::Vector<amrex::Real> > h_u_geos;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real> > d_u_geos;

    amrex::Vector<           amrex::Vector<amrex::Real> > h_v_geos;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real> > d_v_geos;

    // Function to read and populate above host vectors (if input file exists)
    void init_geo_wind_profile (const std::string input_file,
                                amrex::Vector<amrex::Real>& u_geos,
                                amrex::Gpu::DeviceVector<amrex::Real>& u_geos_d,
                                amrex::Vector<amrex::Real>& v_geos,
                                amrex::Gpu::DeviceVector<amrex::Real>& v_geos_d,
                                const amrex::Geometry& lgeom,
                                const amrex::Vector<amrex::Real>& zlev_stag);

    // This is a vector over levels of vectors across quantities of Vectors
    amrex::Vector<amrex::Vector<amrex::Vector<amrex::Real> > > h_rayleigh_ptrs;
    amrex::Vector<amrex::Vector<amrex::Vector<amrex::Real> > > h_sponge_ptrs;

    // These are vectors over levels of Vectors
    amrex::Vector<amrex::Vector<amrex::Real> > h_sinesq_ptrs;
    amrex::Vector<amrex::Vector<amrex::Real> > h_sinesq_stag_ptrs;

    // This is a vector over levels of vectors across quantities of DeviceVectors
    amrex::Vector<amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real> > > d_rayleigh_ptrs;
    amrex::Vector<amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real> > > d_sponge_ptrs;

    // These are vectors over levels of DeviceVectors
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real> > d_sinesq_ptrs;
    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real> > d_sinesq_stag_ptrs;

    amrex::Vector<amrex::Real> h_havg_density;
    amrex::Vector<amrex::Real> h_havg_temperature;
    amrex::Vector<amrex::Real> h_havg_pressure;
    amrex::Vector<amrex::Real> h_havg_qv;
    amrex::Vector<amrex::Real> h_havg_qc;

    amrex::Gpu::DeviceVector<amrex::Real> d_havg_density;
    amrex::Gpu::DeviceVector<amrex::Real> d_havg_temperature;
    amrex::Gpu::DeviceVector<amrex::Real> d_havg_pressure;
    amrex::Gpu::DeviceVector<amrex::Real> d_havg_qv;
    amrex::Gpu::DeviceVector<amrex::Real> d_havg_qc;

    void refinement_criteria_setup ();

    std::unique_ptr<WriteBndryPlanes> m_w2d  = nullptr;
    std::unique_ptr<ReadBndryPlanes>  m_r2d  = nullptr;
    amrex::Vector<std::unique_ptr<SurfaceLayer>>     m_SurfaceLayer;
    amrex::Vector<std::unique_ptr<ForestDrag>> m_forest_drag;

    /// A localized source of gas (erf.mass_source.*); nullptr unless one is given
    std::unique_ptr<MassSource> m_mass_source = nullptr;

#ifdef ERF_USE_FIRE
    /// The fire coupling (atmosphere side) and the engine it owns (erf.fire.engine)
    std::unique_ptr<FireCoupler>      m_fire_coupler = nullptr;
    FireCouplingParams                m_fire_params;
    std::string m_fire_plot_file {"plt_fire_"};
    int         m_fire_plot_int  = -1;
    amrex::Real m_fire_plot_per  = -1.0;
#endif

#ifdef ERF_USE_FLOOD
    /// The flood coupling (atmosphere side) and the engine it owns (erf.flood.engine)
    std::unique_ptr<FloodCoupler> m_flood_coupler = nullptr;
    FloodCouplingParams           m_flood_params;
    std::string m_flood_plot_file {"plt_flood_"};
    int         m_flood_plot_int  = -1;
    amrex::Real m_flood_plot_per  = -1.0;
#endif

#ifdef ERF_USE_DUST
    /// The dust model erf.dust.model selects (ERF_DustModel.H); nullptr unless erf.dust.enable = true
    std::unique_ptr<DustModel> m_dust_model = nullptr;

    /// Make and set up the dust model, once, in InitData_post; zero the dust scalars on a fresh start
    void initialize_dust_model ();

    /// Advance the dust model over the step of level 0 just taken (from step, at time, by dt[0])
    void advance_dust_model (int step, double time);
#endif

#ifdef ERF_USE_MOVING_BODIES
    /// The structure model erf.structures.model selects (ERF_StructureModel.H); nullptr when the key is not set
    std::unique_ptr<StructureModel> m_structure_model = nullptr;

    /// Hand the structure model the mesh and the initial (or restart) state, once, in InitData_post
    void initialize_structure_model ();

    /// The structure model has been initialized (initialize_structure_model)
    bool m_structure_model_initialized = false;

    /// Advance the structure model over this step of level lev, then check its support() against level lev+1
    void advance_structure_model (int lev, double time, double dt_lev,
                                  const amrex::MultiFab& U_old, const amrex::MultiFab& V_old,
                                  const amrex::MultiFab& W_old, const amrex::MultiFab& S_old);

    /// Whether every map factor of level lev is 1 (the actuator core assumes so); a collective
    bool structure_unit_map_factors (int lev) const;

    /// Restrict the structure model's latest source onto level lev < level(), for lev's next step
    void make_structure_coarse_sources (int lev);

    /// The structure model's source restricted onto a coarser level (x, y, z faces); undefined when unset
    amrex::Vector<std::array<amrex::MultiFab,AMREX_SPACEDIM>> m_structure_crse_src;

    /// The grids of the model's level at its last advance(): the source add_momentum_sources() returns lives there
    amrex::BoxArray            m_structure_src_ba;
    amrex::DistributionMapping m_structure_src_dm;

    /// After a restart, until the model's first advance(): its source on its level when the checkpoint was written
    std::array<amrex::MultiFab,AMREX_SPACEDIM> m_structure_chk_src;

    /// has_heat_sources() of the structure model at initialize_structure_model (checked to agree on every rank and never to change)
    bool m_structure_has_heat = false;

    /// The structure model's heat source (rho theta) restricted onto a coarser level; undefined when unset
    amrex::Vector<amrex::MultiFab> m_structure_crse_heat;

    /// After a restart, until the model's first advance(): its heat source on its level when the checkpoint was written
    amrex::MultiFab m_structure_chk_heat;

    /// Write the model's current momentum source (and heat source, if it has one) on its level under checkpointname/StructureCoarseSource (TwoWay, level() > 0)
    void write_structure_coarse_source_checkpoint (const std::string& checkpointname) const;

    /// Read what write_structure_coarse_source_checkpoint wrote, for the model on level L, into m_structure_chk_src and m_structure_chk_heat
    void read_structure_coarse_source_checkpoint (int L);

    /// The node heights of the level above the model's, for the check of its support(): kept until that level's boxes change
    erf_actuator::LevelHeights m_structure_fine_heights;
#endif

    //
    // Tagging criteria read from erf.refinement_indicators. Not every indicator creates one
    // (e.g. "storm_tracker" does not), so these do not correspond one-to-one with that list;
    // each carries the name of the indicator that created it.
    //
    static amrex::Vector<RefinementCriterion> ref_criteria;

    amrex::Vector<amrex::Vector<amrex::BoxArray>> subdomains;

    amrex::Vector<amrex::Real> dz_min;

    static AMREX_FORCE_INLINE
    int
    ComputeGhostCells (const SolverChoice& sc)
    {
        // We never have fewer than 2 ghost cells
        int ngrow = 2;

        // This sets the minimum to 3 if using num_diff but we might still need more
        if (sc.use_num_diff) {
            ngrow = 3;
        }

        // With EB we always have 4 so no need to do further tests
        if (sc.terrain_type == TerrainType::EB) {
            ngrow = 4;
            return ngrow;
        }

        // Ghost cells each advection scheme needs; the largest over the six scheme choices
        // (dycore, dry and moist scalars, each horizontal and vertical) is taken, so no
        // choice can be missed and a wider scheme is never masked by a narrower one
        auto adv_ghost_cells = [] (AdvType t) {
            switch (t) {
                case AdvType::Centered_6th:
                case AdvType::Upwind_5th:
                case AdvType::Weno_5:
                case AdvType::Weno_5Z: return 3;
                // WENO7 and WENO_Z7 read i-4..i+3, so the momentum fluxes reach four
                // cells beyond the faces of a tile in the velocities
                case AdvType::Weno_7:
                case AdvType::Weno_7Z: return 4;
                default:               return 2;
            }
        };
        const auto& ac = sc.advChoice;
        for (const AdvType t : {ac.dycore_horiz_adv_type,    ac.dycore_vert_adv_type,
                                ac.dryscal_horiz_adv_type,   ac.dryscal_vert_adv_type,
                                ac.moistscal_horiz_adv_type, ac.moistscal_vert_adv_type}) {
            ngrow = std::max(ngrow, adv_ghost_cells(t));
        }

        return ngrow;
    }

    AMREX_FORCE_INLINE
    amrex::YAFluxRegister* getAdvFluxReg (int lev)
    {
        // The register on the lev-1 / lev interface holds the grids of both levels, so a level
        // made or remade after it was built must have rebuilt it; one built from an earlier
        // BoxArray would be indexed with the wrong boxes (erf-model/ERF#4988).  The BoxArray
        // comparison is a pointer comparison when the register is current.
        if (advflux_reg[lev]) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                advflux_reg[lev]->getCrseData().boxArray()        == grids[lev-1] &&
                advflux_reg[lev]->getCrseData().DistributionMap() == dmap[lev-1],
                "The advective flux register was built from an earlier BoxArray of its coarse level");
        }
        return advflux_reg[lev].get();
    }

    AMREX_FORCE_INLINE
    std::ostream&
    DataLog (int i)
    {
        return *datalog[i];
    }

    AMREX_FORCE_INLINE
    std::ostream&
    DerDataLog (int i)
    {
        return *der_datalog[i];
    }

    AMREX_FORCE_INLINE
    int
    NumDataLogs () noexcept
    {
        return static_cast<int>(datalog.size());
    }

    AMREX_FORCE_INLINE
    int
    NumDerDataLogs () noexcept
    {
        return static_cast<int>(der_datalog.size());
    }


    static double startCPUTime;
    static double previousCPUTimeUsed;

    static double
    getCPUTime ()
    {
      int numCores = amrex::ParallelDescriptor::NProcs();
#ifdef _OPENMP
      numCores = numCores * omp_get_max_threads();
#endif

      double T =
        numCores * (amrex::ParallelDescriptor::second() - startCPUTime) +
        previousCPUTimeUsed;

      return T;
    }

    void setRecordDataInfo (int i, const std::string& filename) // NOLINT
    {
        if (amrex::ParallelDescriptor::IOProcessor())
        {
            datalog[i] = std::make_unique<std::fstream>();
            datalog[i]->open(filename.c_str(),std::ios::out|std::ios::app);
            if (!datalog[i]->good()) {
                amrex::FileOpenFailed(filename);
            }
        }
        amrex::ParallelDescriptor::Barrier("ERF::setRecordDataInfo");
    }

    void setRecordDerDataInfo (int i, const std::string& filename) // NOLINT
    {
        if (amrex::ParallelDescriptor::IOProcessor())
        {
            der_datalog[i] = std::make_unique<std::fstream>();
            der_datalog[i]->open(filename.c_str(),std::ios::out|std::ios::app);
            if (!der_datalog[i]->good()) {
                amrex::FileOpenFailed(filename);
            }
        }
        amrex::ParallelDescriptor::Barrier("ERF::setRecordDerDataInfo");
    }

    void setRecordEnergyDataInfo (int i, const std::string& filename) // NOLINT
    {
        if (amrex::ParallelDescriptor::IOProcessor())
        {
            tot_e_datalog[i] = std::make_unique<std::fstream>();
            tot_e_datalog[i]->open(filename.c_str(),std::ios::out|std::ios::app);
            if (!tot_e_datalog[i]->good()) {
                amrex::FileOpenFailed(filename);
            }
        }
        amrex::ParallelDescriptor::Barrier("ERF::setRecordEnergyDataInfo");
    }

    void setRecordAcousticDataInfo (const std::string& filename) // NOLINT
    {
        if (amrex::ParallelDescriptor::IOProcessor())
        {
            acoustic_datalog = std::make_unique<std::fstream>();
            acoustic_datalog->open(filename.c_str(),std::ios::out|std::ios::app);
            if (!acoustic_datalog->good()) {
                amrex::FileOpenFailed(filename);
            }
        }
        amrex::ParallelDescriptor::Barrier("ERF::setRecordAcousticDataInfo");
    }

    // Data sampler for line and plane output
    int line_sampling_interval = -1;
    int plane_sampling_interval = -1;
    amrex::Real line_sampling_per = -one;
    amrex::Real plane_sampling_per = -one;
    // Elapsed time [s] before which the line and plane samplers write nothing
    double line_sampling_start_time = 0.0;
    double plane_sampling_start_time = 0.0;
    std::unique_ptr<LineSampler> line_sampler;
    // erf.sample_line / erf.sample_line_real: full-depth columns on level 0, written to logs
    // at the cadence of the other logs (erf.sum_interval / erf.sum_per)
    std::unique_ptr<LineSampler> sample_line_sampler;
    // erf.sample_point / _real / _latlon: single cells, written to logs at the same cadence
    std::unique_ptr<LineSampler> sample_point_sampler;
    std::unique_ptr<PlaneSampler> plane_sampler;

    // Station time-series output
    int station_sampling_interval = -1;
    amrex::Real station_sampling_per = -one;
    // Elapsed time [s] before which no station row is written
    double station_sampling_start_time = 0.0;
    std::unique_ptr<StationSampler> station_sampler;
    // The 3D and 2D plot variables the stations need, in the order the fill
    // routines produce their components
    amrex::Vector<std::string> station_vars_3d;
    amrex::Vector<std::string> station_vars_2d;
    // The immersed-forcing terrain surface under each level's grids, for the stations
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> station_ib_ground;

    // Nudging towards observations at stations; built only when
    // solverChoice.nudging_from_observations is true
    std::unique_ptr<ObsNudging> obs_nudging = nullptr;

    amrex::Vector<std::unique_ptr<std::fstream> >       datalog;
    amrex::Vector<std::unique_ptr<std::fstream> >   der_datalog;
    amrex::Vector<std::unique_ptr<std::fstream> > tot_e_datalog;
    amrex::Vector<std::string>       datalogname;
    amrex::Vector<std::string>   der_datalogname;
    amrex::Vector<std::string> tot_e_datalogname;

    // Volume-integrated acoustic energy; u' is measured relative to acoustic_ref_vel
    bool do_acoustic_datalog = false;
    std::unique_ptr<std::fstream> acoustic_datalog;
    std::string acoustic_datalogname;
    amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> acoustic_ref_vel{{amrex::Real(0),amrex::Real(0),amrex::Real(0)}};
    // Level-0 pressure in the lowest cells at the last acoustic log, for |dp_s/dt|
    std::unique_ptr<amrex::MultiFab> acoustic_ps_prev;
    double acoustic_ps_prev_time = 0.0;

    //! The filename of the ith datalog file.
    [[nodiscard]] std::string DataLogName (int i) const noexcept { return datalogname[i]; }
    [[nodiscard]] std::string DerDataLogName (int i) const noexcept { return der_datalogname[i]; }

    // array of EB objects
    amrex::Vector<std::unique_ptr<eb_>> eb;

    // The EB2 index space used by each level. Buildings on a static fitted mesh get a separate,
    // deferred index space per level because their roof coordinate comes from that level's z_phys.
    amrex::Vector<const amrex::EB2::IndexSpace*> eb_index_space;

    // AMReX's default coarse/fine fill asks the top EB2 index space for both participating
    // domains. Deferred fitted-mesh building geometry cannot be one hierarchy because every level
    // maps the physical roof through a different z_phys, so keep a lightweight all-regular
    // hierarchy on top for interpolation. The level factories retain their actual spaces above.
    const amrex::EB2::IndexSpace* fitted_building_fillpatch_index_space = nullptr;

    // Own the compact mapped roof arrays referenced by the deferred EB2 geometry shops.
    amrex::Vector<std::unique_ptr<amrex::FArrayBox>> mapped_building_roof;

    // Resolved AGL height maps for height-based immersed buildings.  They use
    // the 2-D mass-point layout and are also exposed as plotfile diagnostics.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> immersed_building_heights;

    // Keep EB geometry construction, factories, and face-mask allocation in agreement.
    // Immersed buildings on a static fitted mesh default to cell-centered blanking;
    // building-only cases retain their native face-centered default. Both are selectable.
    [[nodiscard]] bool use_native_fc_factories () const noexcept {
        return USE_FC_FACTORY &&
            !(solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
              (solverChoice.terrain_type == TerrainType::StaticFittedMesh ||
               solverChoice.terrain_type == TerrainType::None) &&
              !solverChoice.buildings_fc_factories);
    }

    [[nodiscard]] eb_ const& get_eb (int lev) const noexcept {
        AMREX_ASSERT(lev >= 0 && lev < eb.size() && eb[lev] != nullptr);
        return *eb[lev];
    }

    //
    // NOTE: this dereferences the cell-centered EB factory, which is only built when
    //       we are using EB or immersed forcing -- see ERF::MakeNewLevelFromScratch.
    //       Calling this in any other case is undefined behavior, so we assert here
    //       rather than relying on the (build-dependent) libstdc++ hardening check.
    //
    [[nodiscard]] amrex::EBFArrayBoxFactory const&
    EBFactory (int lev) const noexcept {
        AMREX_ASSERT(lev >= 0 && lev < eb.size() && eb[lev] != nullptr);
        AMREX_ASSERT(eb[lev]->get_const_factory() != nullptr);
        return *(eb[lev]->get_const_factory());
    }

    [[nodiscard]] static int nghost_eb_basic ()
    { return 5; }

    // We need 5 for doing StateRedistribution; otherwise 4 would be enough
    [[nodiscard]] static int nghost_eb_volume ()
    { return 5; }

    [[nodiscard]] static int nghost_eb_full ()
    { return 4; }

#ifdef ERF_USE_FFT
    // Vector over levels of Vector over subdomains of solvers
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::FFT::Poisson<amrex::MultiFab>>>> m_3D_poisson;
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::FFT::PoissonHybrid<amrex::MultiFab>>>> m_2D_poisson;
#endif

public:
    void writeJobInfo (const std::string& dir,
                       erf_provenance::ArtifactType artifact_type,
                       int artifact_step,
                       double artifact_time_seconds) const;
    static void writeBuildInfo (std::ostream& os);
    static void writeBuildInfoJSON (std::ostream& os);
    static void writeBuildInfoYAML (std::ostream& os);

    static void print_banner (MPI_Comm /*comm*/, std::ostream& /*out*/);
    static void print_usage (MPI_Comm /*comm*/, std::ostream& /*out*/);
    static void print_error (MPI_Comm /*comm*/, const std::string& msg);
    static void print_summary (std::ostream&);
    static void print_tpls (std::ostream& /*out*/);
};

#endif
