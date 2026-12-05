#ifndef ERF_HURRICANE_DIAGNOSTICS_H_
#define ERF_HURRICANE_DIAGNOSTICS_H_

#include <AMReX.H>
#include "ERF_Constants.H"
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelReduce.H>
#include <limits>

#include "ERF_DataStruct.H"
#include "ERF.H"

#include <filesystem>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <map>
#include <charconv>
#include <cctype>

using namespace amrex;

namespace fs = std::filesystem;

/**
 * Routines to compute hurricane diagnostics
 */

#ifndef M_PI
#define M_PI Real(3.14159265358979323846)
#endif

namespace {

/**
 * Linearize a 2D (i,j) index relative to the domain so that an arg-min can be
 * carried out with a single atomic. Using one packed index rather than storing
 * i and j separately keeps the recorded location consistent with the recorded
 * minimum, and makes the choice among tied cells deterministic.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Long pack_ij (const int i, const int j, const int nx, const Dim3& dlo) noexcept
{
    return static_cast<Long>(j - dlo.y) * static_cast<Long>(nx)
         + static_cast<Long>(i - dlo.x);
}

/**
 * Invert pack_ij. A packed index that was never set (still the initial
 * sentinel) decodes to the (-1,-1) "no local candidate" marker.
 */
void unpack_ij (const Long idx, const int nx, const Dim3& dlo, int& i, int& j) noexcept
{
    if (idx == std::numeric_limits<Long>::max()) {
        i = -1;
        j = -1;
    } else {
        i = static_cast<int>(idx % static_cast<Long>(nx)) + dlo.x;
        j = static_cast<int>(idx / static_cast<Long>(nx)) + dlo.y;
    }
}

} // anonymous namespace


/**
 * Compute the global minimum and its location across all ranks.
 *
 * @param[in] sc Solver choices
 * @param[in] lev_geom Geometry of the current level
 * @param[in] S_data Conservative state data
 * @param[in] d_val_min_ptr Device pointer to local minimum value
 * @param[in] d_i_min_ptr Device pointer to local minimum i-index
 * @param[in] d_j_min_ptr Device pointer to local minimum j-index
 * @param[out] global_val_min Global minimum value
 * @param[out] global_i_min Global minimum i-index
 * @param[out] global_j_min Global minimum j-index
 * @param[out] hurricane_eye_latitude Latitude of the hurricane eye
 * @param[out] hurricane_eye_longitude Longitude of the hurricane eye
 */
void
ERF::ComputeGlobalMinLocation (const SolverChoice& sc,
                               const Geometry& lev_geom,
                               const Vector<MultiFab>& S_data,
                               Real* d_val_min_ptr,
                               int* d_i_min_ptr,
                               int* d_j_min_ptr,
                               Real& global_val_min,
                               int& global_i_min,
                               int& global_j_min,
                               Real& hurricane_eye_latitude,
                               Real& hurricane_eye_longitude)
{
    Real h_val_min;
    int h_i_min, h_j_min;

    Gpu::copy(Gpu::deviceToHost, d_val_min_ptr, d_val_min_ptr + 1, &h_val_min);
    Gpu::copy(Gpu::deviceToHost, d_i_min_ptr, d_i_min_ptr + 1, &h_i_min);
    Gpu::copy(Gpu::deviceToHost, d_j_min_ptr, d_j_min_ptr + 1, &h_j_min);
    Gpu::synchronize();

    Real local_val_min = h_val_min;
    int local_i_min = h_i_min;
    int local_j_min = h_j_min;

    int rank = ParallelDescriptor::MyProc();

    // NOTE: reduce through the amrex wrappers rather than a hard-coded
    //       MPI_DOUBLE_INT MINLOC. The latter is a type mismatch whenever
    //       amrex::Real is float (ERF_PRECISION=SINGLE), in which case MPI
    //       reads and writes 8 bytes of a 4-byte member. Reducing the value
    //       and then taking the smallest rank that attains it reproduces
    //       MPI_MINLOC's lowest-rank tie-break without naming an MPI type.
    global_val_min = local_val_min;
    ParallelDescriptor::ReduceRealMin(global_val_min);

    int owner_rank = (local_val_min == global_val_min) ? rank : ParallelDescriptor::NProcs();
    ParallelDescriptor::ReduceIntMin(owner_rank);
    AMREX_ALWAYS_ASSERT(owner_rank < ParallelDescriptor::NProcs());

    // Broadcast the indices from the rank that owns the minimum
    global_i_min = local_i_min;
    global_j_min = local_j_min;

    ParallelDescriptor::Bcast(&global_i_min, 1, owner_rank);
    ParallelDescriptor::Bcast(&global_j_min, 1, owner_rank);

    if (rank == 0) {
        Print() << "Global minimum distance to hurricane eye (k=0): "
                       << global_val_min << " at (i,j) = ("
                       << global_i_min << ", " << global_j_min << ")\n";
    }

    Gpu::DeviceScalar<Real> d_eye_lat(zero), d_eye_lon(zero);

    Real* d_eye_lat_ptr = d_eye_lat.dataPtr();
    Real* d_eye_lon_ptr = d_eye_lon.dataPtr();

    int levc = finest_level;
    // On owner_rank, compute eye_lat and eye_lon
    if (sc.init_type == InitType::WRFInput and rank == owner_rank) {
        for (MFIter mfi(S_data[IntVars::cons]); mfi.isValid(); ++mfi) {
            const Box& box = mfi.validbox();
            FArrayBox& fab_lat = (*(lat_m[levc]))[mfi];
            FArrayBox& fab_lon = (*(lon_m[levc]))[mfi];
            const Array4<Real>& lat_arr = fab_lat.array();
            const Array4<Real>& lon_arr = fab_lon.array();

            if (box.smallEnd()[2] == 0) {
                Box bx2d = makeSlab(box,2,0);
                ParallelFor(bx2d, [=] AMREX_GPU_DEVICE(int i, int j, int ) {
                    if (i == global_i_min && j == global_j_min) {
                        *d_eye_lat_ptr = lat_arr(i,j,0);
                        *d_eye_lon_ptr = lon_arr(i,j,0);
                    }
                });
            }
        }
    }

    if (sc.init_type == InitType::CustomBinary and rank == owner_rank) {
        // On owner_rank, compute eye_lat and eye_lon
        if (rank == owner_rank) {
            for (amrex::MFIter mfi(S_data[IntVars::cons]); mfi.isValid(); ++mfi) {
                const amrex::Box& box = mfi.validbox();
                const auto& mf_latlon = forecast_state_interp[levc][4];
                const auto latlon_arr = mf_latlon.array(mfi);
                amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                    if (i == global_i_min && j == global_j_min && k == 0) {
                        *d_eye_lat_ptr = latlon_arr(i,j,k,0);
                        *d_eye_lon_ptr = latlon_arr(i,j,k,1);
                    }
                });
            }
        }
    }

    hurricane_eye_latitude = d_eye_lat.dataValue();
    hurricane_eye_longitude = d_eye_lon.dataValue();

    // Synchronize to ensure the owner has computed values
    Gpu::synchronize();

    ParallelDescriptor::Bcast(&hurricane_eye_latitude, 1, owner_rank);
    ParallelDescriptor::Bcast(&hurricane_eye_longitude, 1, owner_rank);

    const auto dx = lev_geom.CellSizeArray();
    const auto prob_lo = lev_geom.ProbLoArray();

    Real eye_x =  prob_lo[0] + (global_i_min+myhalf)*dx[0];
    Real eye_y =  prob_lo[1] + (global_j_min+myhalf)*dx[1];

    hurricane_eye_track_xy.push_back({eye_x, eye_y});
    hurricane_eye_track_latlon.push_back({hurricane_eye_longitude, hurricane_eye_latitude});
}

/**
 * Generate a circular set of points around the last known eye position.
 */
void
ERF::HurricaneTrackerCircle ()
{
    // Check that there is at least one eye position
    if (hurricane_eye_track_xy.empty()) return;

    // Get the last known (x, y) position of the eye
    const auto [x_last, y_last] = hurricane_eye_track_xy.back();

    // Define circle properties
    const int n_points = 100;        // number of points on the circle
    const Real radius = 100e3; // radius in meters (example: 50 km)

    // Clear previous points and reserve space
    hurricane_tracker_circle.clear();
    hurricane_tracker_circle.reserve(n_points);

    // Fill the circle points
    for (int i = 0; i < n_points; ++i) {
        Real theta = two * static_cast<Real>(M_PI) * static_cast<Real>(i) / static_cast<Real>(n_points);
        Real x = x_last + radius * std::cos(theta);
        Real y = y_last + radius * std::sin(theta);
        hurricane_tracker_circle.push_back({x, y});
    }
}

/**
 * Initialize the hurricane eye tracker using a given latitude and longitude.
 *
 * @param[in] sc Solver choices
 * @param[in] lev_geom Geometry of the current level
 * @param[in] S_data Conservative state data
 * @param[out] hurricane_eye_latitude Target latitude for the eye
 * @param[out] hurricane_eye_longitude Target longitude for the eye
 */
void
ERF::HurricaneEyeTrackerInitial (const SolverChoice& sc,
                                 const Geometry& lev_geom,
                                 const Vector<MultiFab>& S_data,
                                 int& hurricane_eye_i_glob,
                                 int& hurricane_eye_j_glob,
                                 Real& hurricane_eye_latitude,
                                 Real& hurricane_eye_longitude)
{
    int levc = finest_level;
    Gpu::DeviceScalar<Real> d_val_min(1e10);
    Gpu::DeviceScalar<int> d_i_min(-1), d_j_min(-1);

    Real* d_val_min_ptr = d_val_min.dataPtr();
    int* d_i_min_ptr = d_i_min.dataPtr();
    int* d_j_min_ptr = d_j_min.dataPtr();

    // NOTE: the arg-min is done in two passes. A single pass that takes an
    //       atomic min of the distance and then plainly stores i and j is
    //       racy: a thread with a worse distance can still win the store and
    //       leave an eye location that does not belong to the recorded
    //       minimum. The first pass reduces the distance only; the second
    //       records the location of the cells that attain it, through one
    //       atomic on a packed index so value and location stay consistent.
    const Dim3 dlo = lbound(lev_geom.Domain());
    const int nx = lev_geom.Domain().length(0);

    Gpu::DeviceScalar<Long> d_idx_min(std::numeric_limits<Long>::max());
    Long* d_idx_min_ptr = d_idx_min.dataPtr();

    if(sc.init_type == InitType::WRFInput){
        for (MFIter mfi(S_data[IntVars::cons]); mfi.isValid(); ++mfi) {
            const Box& box = mfi.validbox();
            FArrayBox& fab_lat = (*(lat_m[levc]))[mfi];
            FArrayBox& fab_lon = (*(lon_m[levc]))[mfi];
            const Array4<Real>& lat_arr = fab_lat.array();
            const Array4<Real>& lon_arr = fab_lon.array();

            ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                if (k==0) {

                    Real dlat = lat_arr(i,j,0) - hurricane_eye_latitude;
                    Real dlon = lon_arr(i,j,0) - hurricane_eye_longitude;
                    Real dist = std::sqrt(dlat*dlat + dlon*dlon);
                    Gpu::Atomic::Min(&d_val_min_ptr[0], dist);
                }
            });
        }

        // The minimum over every box on this rank must be known before the
        // locating pass below can test against it.
        Gpu::synchronize();

        for (MFIter mfi(S_data[IntVars::cons]); mfi.isValid(); ++mfi) {
            const Box& box = mfi.validbox();
            FArrayBox& fab_lat = (*(lat_m[levc]))[mfi];
            FArrayBox& fab_lon = (*(lon_m[levc]))[mfi];
            const Array4<Real>& lat_arr = fab_lat.array();
            const Array4<Real>& lon_arr = fab_lon.array();

            ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                if (k==0) {

                    Real dlat = lat_arr(i,j,0) - hurricane_eye_latitude;
                    Real dlon = lon_arr(i,j,0) - hurricane_eye_longitude;
                    Real dist = std::sqrt(dlat*dlat + dlon*dlon);
                    if (dist == d_val_min_ptr[0]) {
                        Gpu::Atomic::Min(d_idx_min_ptr, pack_ij(i,j,nx,dlo));
                    }
                }
            });
        }
    }

    if(sc.init_type == InitType::CustomBinary){
        for (amrex::MFIter mfi(S_data[IntVars::cons]); mfi.isValid(); ++mfi) {
            const amrex::Box& box = mfi.validbox();
            const auto& mf_latlon = forecast_state_interp[levc][4];
            const auto latlon_arr = mf_latlon.array(mfi);

            amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                if (k==0) {

                    amrex::Real dlat = latlon_arr(i,j,k,0) - hurricane_eye_latitude;
                    amrex::Real dlon = latlon_arr(i,j,k,1) - hurricane_eye_longitude;
                    amrex::Real dist = std::sqrt(dlat*dlat + dlon*dlon);
                    amrex::Gpu::Atomic::Min(&d_val_min_ptr[0], dist);
                }
            });
        }

        // The minimum over every box on this rank must be known before the
        // locating pass below can test against it.
        Gpu::synchronize();

        for (amrex::MFIter mfi(S_data[IntVars::cons]); mfi.isValid(); ++mfi) {
            const amrex::Box& box = mfi.validbox();
            const auto& mf_latlon = forecast_state_interp[levc][4];
            const auto latlon_arr = mf_latlon.array(mfi);

            amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
                if (k==0) {

                    amrex::Real dlat = latlon_arr(i,j,k,0) - hurricane_eye_latitude;
                    amrex::Real dlon = latlon_arr(i,j,k,1) - hurricane_eye_longitude;
                    amrex::Real dist = std::sqrt(dlat*dlat + dlon*dlon);
                    if (dist == d_val_min_ptr[0]) {
                        amrex::Gpu::Atomic::Min(d_idx_min_ptr, pack_ij(i,j,nx,dlo));
                    }
                }
            });
        }
    }

    Gpu::synchronize();

    // Unpack the located index back into the (i,j) device scalars that
    // ComputeGlobalMinLocation reads.
    {
        int h_i_min, h_j_min;
        unpack_ij(d_idx_min.dataValue(), nx, dlo, h_i_min, h_j_min);
        Gpu::copy(Gpu::hostToDevice, &h_i_min, &h_i_min + 1, d_i_min_ptr);
        Gpu::copy(Gpu::hostToDevice, &h_j_min, &h_j_min + 1, d_j_min_ptr);
    }

    Real global_val_min;

    ComputeGlobalMinLocation(sc, lev_geom, S_data,
                             d_val_min_ptr, d_i_min_ptr, d_j_min_ptr,
                             global_val_min, hurricane_eye_i_glob, hurricane_eye_j_glob,
                             hurricane_eye_latitude, hurricane_eye_longitude);
}

/**
 * Track the hurricane eye by searching for minimum velocity magnitude near the previous position.
 *
 * @param[in] sc Solver choices
 * @param[in] lev_geom Geometry of the current level
 * @param[in] S_data Conservative state data
 * @param[in] mf_cc_vel Cell-centered velocity multifabs
 * @param[out] global_i_min Global minimum i-index
 * @param[out] global_j_min Global minimum j-index
 * @param[in] hurricane_eye_latitude Latitude of the hurricane eye
 * @param[in] hurricane_eye_longitude Longitude of the hurricane eye
*/
void
ERF::HurricaneEyeTrackerNotInitial (const SolverChoice& sc,
                                    const Geometry& lev_geom,
                                    const MultiFab& mf_cc_vel,
                                    const Vector<MultiFab>& S_data,
                                    int& hurricane_eye_i_glob,
                                    int& hurricane_eye_j_glob,
                                    Real& hurricane_eye_latitude,
                                    Real& hurricane_eye_longitude)
{

    if (hurricane_eye_track_xy.empty()) {
        Print() << "Error: hurricane_eye_track_xy is empty!\n";
        Abort("Attempted to access hurricane_eye_track_xy[0]");
    }

    Real tmp_x_eye = hurricane_eye_track_xy.back()[0];
    Real tmp_y_eye = hurricane_eye_track_xy.back()[1];

    if(ParallelDescriptor::IOProcessor()){
        std::cout << "The value of x y are " << tmp_x_eye << " " << tmp_y_eye << std::endl;
    }

    Gpu::DeviceScalar<Real> d_val_min(1e10);
    Gpu::DeviceScalar<int> d_i_min(-1), d_j_min(-1);

    Real* d_val_min_ptr = d_val_min.dataPtr();
    int* d_i_min_ptr = d_i_min.dataPtr();
    int* d_j_min_ptr = d_j_min.dataPtr();

    const int ncomp = AMREX_SPACEDIM;

    const auto dx = lev_geom.CellSizeArray();
    const auto prob_lo = lev_geom.ProbLoArray();

    // NOTE: see HurricaneEyeTrackerInitial -- the arg-min is split into a
    //       reducing pass and a locating pass so that the recorded (i,j)
    //       always belongs to the cell holding the recorded minimum.
    const Dim3 dlo = lbound(lev_geom.Domain());
    const int nx = lev_geom.Domain().length(0);

    Gpu::DeviceScalar<Long> d_idx_min(std::numeric_limits<Long>::max());
    Long* d_idx_min_ptr = d_idx_min.dataPtr();

    for (MFIter mfi(mf_cc_vel); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const auto& vel_arr = mf_cc_vel.const_array(mfi);

        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            Real x = prob_lo[0] + (i+myhalf)*dx[0];
            Real y = prob_lo[1] + (j+myhalf)*dx[1];
            Real dist = std::sqrt((x-tmp_x_eye)*(x-tmp_x_eye) +
                                         (y-tmp_y_eye)*(y-tmp_y_eye));
            if(k==0 && dist < 100e3) {
                Real velmag = zero;
                for (int comp = 0; comp < ncomp; ++comp) {
                    Real vel = vel_arr(i, j, k, comp);
                    velmag += vel * vel;
                }
                velmag = std::sqrt(velmag);
                Gpu::Atomic::Min(&d_val_min_ptr[0], velmag);
            }
        });
    }

    // The minimum over every box on this rank must be known before the
    // locating pass below can test against it.
    Gpu::synchronize();

    for (MFIter mfi(mf_cc_vel); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const auto& vel_arr = mf_cc_vel.const_array(mfi);

        ParallelFor(box,[=] AMREX_GPU_DEVICE(int i, int j, int k) {
            if(k==0) {
                Real x =  prob_lo[0] + (i+myhalf)*dx[0];
                Real y =  prob_lo[1] + (j+myhalf)*dx[1];
                Real dist = std::sqrt((x-tmp_x_eye)*(x-tmp_x_eye) + (y-tmp_y_eye)*(y-tmp_y_eye));
                if(dist < 100e3) {
                    Real velmag = zero;
                    for (int comp = 0; comp < ncomp; ++comp) {
                        Real vel = vel_arr(i, j, k, comp);
                        velmag += vel * vel;
                    }
                    velmag = std::sqrt(velmag);
                    if (std::abs(velmag - d_val_min_ptr[0]) < 1e-6) {
                        Gpu::Atomic::Min(d_idx_min_ptr, pack_ij(i,j,nx,dlo));
                    }
                }
            }
        });
    }

    Gpu::synchronize();

    // Unpack the located index back into the (i,j) device scalars that
    // ComputeGlobalMinLocation reads.
    {
        int h_i_min, h_j_min;
        unpack_ij(d_idx_min.dataValue(), nx, dlo, h_i_min, h_j_min);
        Gpu::copy(Gpu::hostToDevice, &h_i_min, &h_i_min + 1, d_i_min_ptr);
        Gpu::copy(Gpu::hostToDevice, &h_j_min, &h_j_min + 1, d_j_min_ptr);
    }

    Real global_val_min;

    ComputeGlobalMinLocation(sc, lev_geom, S_data,
                             d_val_min_ptr, d_i_min_ptr, d_j_min_ptr,
                             global_val_min, hurricane_eye_i_glob, hurricane_eye_j_glob,
                             hurricane_eye_latitude, hurricane_eye_longitude);
}

/**
 * Read hurricane tracking history from restart files.
 */
void
ERF::ReadStormTrackerRestart ()
{
    hurricane_eye_track_xy.clear();
    hurricane_eye_track_latlon.clear();
    hurricane_maxvel_vs_time.clear();
    hurricane_minpressure_vs_time.clear();
    hurricane_surface_fluxes_vs_time.clear();

    // Only a restart has a history to load, and only the checkpoint's own step says which
    // files belong to it (by the first tracker call istep has moved past it)
    if (m_restart_step < 0) { return; }
    const long restart_step = m_restart_step;

    const fs::path base_dir("Output_StormTracker");

    // Every category is written at the same steps, into its own subdirectory, with the
    // step zero-padded at the end of the file name (storm_track_xy_0002000.vtk).
    struct Category { const char* subdir; const char* ext; };
    const Category cats[] = { {"latlon", ".txt"}, {"maxvel", ".txt"}, {"minpressure", ".txt"},
                              {"surface_fluxes", ".txt"}, {"xy", ".vtk"} };

    // The step a tracker file was written at, or -1 for any other file in the directory
    auto file_step = [] (const fs::path& path, const char* ext) -> long
    {
        if (path.extension() != ext) { return -1; }
        const std::string stem = path.stem().string();
        std::size_t p = stem.size();
        while (p > 0 && std::isdigit(static_cast<unsigned char>(stem[p-1]))) { --p; }
        if (p == stem.size()) { return -1; }
        long step = -1;
        const auto [ptr, ec] = std::from_chars(stem.data() + p, stem.data() + stem.size(), step);
        return (ec == std::errc() && ptr == stem.data() + stem.size()) ? step : -1;
    };

    // Read a two-column file (one header line) into hist
    auto read_columns = [] (const fs::path& file, Vector<std::array<Real,2>>& hist)
    {
        hist.clear();
        std::ifstream ifs(file);
        if (!ifs.is_open()) {
            Abort("Could not open " + file.string());
        }
        std::string line;
        std::getline(ifs, line); // header
        Real val1, val2;
        while (ifs >> val1 >> val2) {
            hist.push_back({val1, val2});
        }
    };

    // Every rank needs the histories, but one rank reads the files and broadcasts them
    if (ParallelDescriptor::IOProcessor() && fs::is_directory(base_dir))
    {
        // A run that went on past the checkpoint may have left files at later steps; those
        // hold positions this run discards.  Load the newest step at or before the
        // checkpoint that every category has, so the histories stay consistent.
        std::map<long,int> count;   // step -> number of categories with a file there
        int ncats = 0;
        for (const auto& c : cats) {
            const fs::path dir = base_dir / c.subdir;
            if (!fs::is_directory(dir)) { continue; }
            ++ncats;
            for (const auto& entry : fs::directory_iterator(dir)) {
                if (!entry.is_regular_file()) { continue; }
                const long step = file_step(entry.path(), c.ext);
                if (step >= 0 && step <= restart_step) { ++count[step]; }
            }
        }
        long step = -1;
        for (const auto& [st, n] : count) {
            if (n == ncats) { step = st; }   // the map is ordered, so this ends at the largest
        }

        if (ncats > 0 && step < 0) {
            amrex::Print() << "WARNING: Output_StormTracker has no step at or before the restart step "
                           << restart_step << " written by every tracker; starting the track afresh" << std::endl;
        } else if (step >= 0) {
            if (step != restart_step) {
                // The tracker writes only every erf.plot_int_1 steps: the points between that
                // step and the checkpoint were never written, so this history has a gap there
                amrex::Print() << "Storm tracker: restart from step " << restart_step
                               << " loads the track written at step " << step
                               << "; points between the two are not in the history" << std::endl;
            }
            auto file_for = [&] (const Category& c) -> fs::path {
                const fs::path dir = base_dir / c.subdir;
                if (fs::is_directory(dir)) {
                    for (const auto& entry : fs::directory_iterator(dir)) {
                        if (entry.is_regular_file() && file_step(entry.path(), c.ext) == step) {
                            return entry.path();
                        }
                    }
                }
                return fs::path{};
            };

            const fs::path f_latlon = file_for(cats[0]);
            const fs::path f_maxvel = file_for(cats[1]);
            const fs::path f_minp   = file_for(cats[2]);
            const fs::path f_sfc    = file_for(cats[3]);
            const fs::path f_xy     = file_for(cats[4]);
            if (!f_latlon.empty()) { read_columns(f_latlon, hurricane_eye_track_latlon); }
            if (!f_maxvel.empty()) { read_columns(f_maxvel, hurricane_maxvel_vs_time); }
            if (!f_minp.empty())   { read_columns(f_minp,   hurricane_minpressure_vs_time); }
            if (!f_sfc.empty())    { read_columns(f_sfc,    hurricane_surface_fluxes_vs_time); }

            // XY VTK file
            if (!f_xy.empty())
            {
                std::ifstream ifs(f_xy);
                if (!ifs.is_open()) {
                    Abort("Could not open " + f_xy.string());
                }
                std::string line;

                // Skip the first four header lines.
                for (int i = 0; i < 4; ++i) {
                    std::getline(ifs, line);
                }

                std::getline(ifs, line);
                std::istringstream iss(line);
                std::string keyword, datatype;
                int npoints = 0;

                iss >> keyword >> npoints >> datatype;
                hurricane_eye_track_xy.clear();
                hurricane_eye_track_xy.reserve(npoints);

                for (int i = 0; i < npoints; ++i)
                {
                    Real x, y, z;
                    if (!(ifs >> x >> y >> z)) {
                        amrex::Print() << "WARNING: " << f_xy.string() << " holds " << i << " of its "
                                       << npoints << " points; the rest of the eye track is lost" << std::endl;
                        break;
                    }
                    hurricane_eye_track_xy.push_back({x, y});
                }
                // WriteVTKPolyline writes a one-point track as two identical points; the
                // lat/lon history, written at the same step, says whether it was one point
                if (hurricane_eye_track_xy.size() == 2 && hurricane_eye_track_latlon.size() == 1 &&
                    hurricane_eye_track_xy[0] == hurricane_eye_track_xy[1]) {
                    hurricane_eye_track_xy.pop_back();
                }
            }
        }
    }

    // The histories are broadcast as flat arrays of Reals
    static_assert(sizeof(std::array<Real,2>) == 2*sizeof(Real),
                  "std::array<Real,2> must be two packed Reals");
    auto bcast_hist = [] (Vector<std::array<Real,2>>& hist)
    {
        const int root = ParallelDescriptor::IOProcessorNumber();
        int n = static_cast<int>(hist.size());
        ParallelDescriptor::Bcast(&n, 1, root);
        hist.resize(n);
        if (n > 0) {
            ParallelDescriptor::Bcast(hist[0].data(), 2*n, root);
        }
    };
    bcast_hist(hurricane_eye_track_xy);
    bcast_hist(hurricane_eye_track_latlon);
    bcast_hist(hurricane_maxvel_vs_time);
    bcast_hist(hurricane_minpressure_vs_time);
    bcast_hist(hurricane_surface_fluxes_vs_time);
}

/**
 * Compute and track the maximum wind velocity near the hurricane eye.
 *
 * @param[in] lev_geom Geometry of the current level
 * @param[in] mf_cc_vel MultiFab containing cell-centered velocity
 * @param[in] time Current simulation time
 */
void
ERF::HurricaneMaxVelTracker (const Geometry& lev_geom,
                             const MultiFab& mf_cc_vel,
                             const double& time)
{
    const int ncomp = AMREX_SPACEDIM;

    Real* d_val_max_ptr;
    Gpu::DeviceVector<Real> d_val_max(1, -bogus_large_value);
    d_val_max_ptr = d_val_max.data();

    const auto [x_last, y_last] = hurricane_eye_track_xy.back();
    const auto dx = lev_geom.CellSizeArray();
    const auto prob_lo = lev_geom.ProbLoArray();

    Real x_eye = x_last;
    Real y_eye = y_last;

    for (MFIter mfi(mf_cc_vel); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const auto& vel_arr = mf_cc_vel.const_array(mfi);

        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            Real x = prob_lo[0] + (i+myhalf)*dx[0];
            Real y = prob_lo[1] + (j+myhalf)*dx[1];
            Real dist = std::sqrt((x-x_eye)*(x-x_eye) +
                                         (y-y_eye)*(y-y_eye));
            if(k==0 && dist < 100e3) {
                Real velmag = zero;
                for (int comp = 0; comp < ncomp; ++comp) {
                    Real vel = vel_arr(i, j, k, comp);
                    velmag += vel * vel;
                }
                velmag = std::sqrt(velmag)*Real(3.6); // km/hr
                Gpu::Atomic::Max(&d_val_max_ptr[0], velmag);
            }
        });
    }

    Gpu::synchronize();

    Real h_val_max_local = -bogus_large_value;
    Gpu::copy(Gpu::deviceToHost, d_val_max.begin(), d_val_max.end(), &h_val_max_local);

    Real h_val_max_global = -bogus_large_value;
    #ifdef AMREX_USE_MPI
        h_val_max_global = h_val_max_local;
        amrex::ParallelDescriptor::ReduceRealMax(h_val_max_global);
    #else
        h_val_max_global = h_val_max_local;
    #endif

    double time_in_hrs = time / 3600.0;
    hurricane_maxvel_vs_time.push_back({static_cast<Real>(time_in_hrs), h_val_max_global});
}

/**
 * Compute and track the minimum pressure near the hurricane eye.
 *
 * @param[in] moisture_type Moisture model type
 * @param[in] lev_geom Geometry of the current level
 * @param[in] mf_cons_var MultiFab containing conservative variables
 * @param[in] time Current simulation time
 */
void
ERF::HurricaneMinPressureTracker (MoistureType moisture_type,
                                  const Geometry& lev_geom,
                                  const MultiFab& mf_cons_var,
                                  const double& time)
{


    Real* d_val_min_ptr;
    Gpu::DeviceVector<Real> d_val_min(1, bogus_large_value);
    d_val_min_ptr = d_val_min.data();

    const Real x_last = hurricane_eye_track_xy.back()[0];
    const Real y_last = hurricane_eye_track_xy.back()[1];
    const auto dx = lev_geom.CellSizeArray();
    const auto prob_lo = lev_geom.ProbLoArray();

    const int ncomp = mf_cons_var.nComp();
    bool use_moisture = (moisture_type != MoistureType::None);

    for (MFIter mfi(mf_cons_var); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const auto& S_arr = mf_cons_var.const_array(mfi);

        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            Real x = prob_lo[0] + (i+myhalf)*dx[0];
            Real y = prob_lo[1] + (j+myhalf)*dx[1];
            Real dist2 = (x-x_last)*(x-x_last) +
                                (y-y_last)*(y-y_last);
            if(k==0 && dist2 < 100e3*100e3) {
                const Real rhotheta = S_arr(i,j,k,RhoTheta_comp);
                const Real qv_for_p = (use_moisture && (ncomp > RhoQ1_comp)) ? S_arr(i,j,k,RhoQ1_comp)/S_arr(i,j,k,Rho_comp) : 0;
                const Real pressure = getPgivenRTh(rhotheta,qv_for_p);
                Gpu::Atomic::Min(&d_val_min_ptr[0], pressure);
            }
        });
    }

    Gpu::synchronize();

    Real h_val_min_local = bogus_large_value;
    Gpu::copy(Gpu::deviceToHost, d_val_min.begin(), d_val_min.end(), &h_val_min_local);

    // NOTE: use the amrex wrapper rather than a hard-coded MPI_DOUBLE, which is
    //       a type mismatch when amrex::Real is float (ERF_PRECISION=SINGLE).
    Real h_val_min_global = h_val_min_local;
    ParallelDescriptor::ReduceRealMin(h_val_min_global);

    double time_in_hrs = time / 3600.0;
    hurricane_minpressure_vs_time.push_back({static_cast<Real>(time_in_hrs), h_val_min_global});
}

/**
 * Compute and track surface fluxes near the hurricane eye.
 *
 * @param[in] lev_geom Geometry of the current level
 * @param[in] hurricane_eye_i_glob Global i-index of the hurricane eye
 * @param[in] hurricane_eye_j_glob Global j-index of the hurricane eye
 * @param[in] hurricane_eye_latitude Latitude of the hurricane eye
 * @param[in] hurricane_eye_longitude Longitude of the hurricane eye
 * @param[in] time Current simulation time
 */

void
ERF::HurricaneSurfaceFluxesTracker (const int& hurricane_eye_i_glob,
                                    const int& hurricane_eye_j_glob,
                                    const Real& hurricane_eye_latitude,
                                    const Real& hurricane_eye_longitude,
                                    const Real time)
{
    const int levc = finest_level;

    const MultiFab& surface_fluxes = mfvec_surface_fluxes[levc];

    const IntVect eye_iv(hurricane_eye_i_glob,
                         hurricane_eye_j_glob,
                         0);

    // ------------------------------------------------------------
    // 3 x 3 degree box centered on hurricane eye.
    // ------------------------------------------------------------

    const Real half_width = 1.5;

    const Real lat_min = hurricane_eye_latitude - half_width;
    const Real lat_max = hurricane_eye_latitude + half_width;
    const Real lon_min = hurricane_eye_longitude - half_width;
    const Real lon_max = hurricane_eye_longitude + half_width;

    // ------------------------------------------------------------
    // Device accumulators.
    // ------------------------------------------------------------

    Gpu::DeviceVector<Real> d_sum(1, 0.0);
    Gpu::DeviceVector<Real> d_area(1, 0.0);

    Real* d_sum_ptr  = d_sum.data();
    Real* d_area_ptr = d_area.data();

    // ------------------------------------------------------------
    // Loop over cells.
    // ------------------------------------------------------------

    for (MFIter mfi(surface_fluxes, TilingIfNotGPU());
         mfi.isValid();
         ++mfi)
    {
        const Box& box = mfi.validbox();

        const Array4<const Real> flux =
            surface_fluxes.const_array(mfi);

        const Array4<const Real> lat =
            (*(lat_m[levc]))[mfi].const_array();

        const Array4<const Real> lon =
            (*(lon_m[levc]))[mfi].const_array();

        ParallelFor(
            box,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (k != 0)
                    return;

                const Real cell_lat = lat(i,j,k);
                const Real cell_lon = lon(i,j,k);

                if (cell_lat >= lat_min &&
                    cell_lat <= lat_max &&
                    cell_lon >= lon_min &&
                    cell_lon <= lon_max)
                {
                    // For now assume equal-area cells.
                    // See note below regarding proper area weighting.

                    Gpu::Atomic::Add(
                        d_sum_ptr,
                        flux(i,j,k,1));

                    Gpu::Atomic::Add(
                        d_area_ptr,
                        Real(1.0));
                }
            });
    }

    Gpu::synchronize();

    // ------------------------------------------------------------
    // Copy local sums to host.
    // ------------------------------------------------------------

    Real local_sum  = 0.0;
    Real local_area = 0.0;

    Gpu::copy(Gpu::deviceToHost,
              d_sum.begin(), d_sum.end(),
              &local_sum);

    Gpu::copy(Gpu::deviceToHost,
              d_area.begin(), d_area.end(),
              &local_area);

    // ------------------------------------------------------------
    // MPI reduction.
    // ------------------------------------------------------------

    Real global_sum  = local_sum;
    Real global_area = local_area;

#ifdef AMREX_USE_MPI
    ParallelDescriptor::ReduceRealSum(global_sum);
    ParallelDescriptor::ReduceRealSum(global_area);
#endif

    // ------------------------------------------------------------
    // Average flux.
    // ------------------------------------------------------------

    Real average_flux = 0.0;

    if (global_area > 0.0)
        average_flux = global_sum / global_area;

    // Store time and averaged flux.
    hurricane_surface_fluxes_vs_time.push_back(
        {time, average_flux});

    if (ParallelDescriptor::IOProcessor())
    {
        Print() << "Eye lat/lon = "
                << hurricane_eye_latitude << " "
                << hurricane_eye_longitude << "\n";

        Print() << "3x3 degree average surface flux = "
                << average_flux << "\n";
    }
}

/**
 * Wrapper to track the hurricane eye position over time.
 *
 * @param[in] sc Solver choices
 * @param[in] mf_cc_vel The cell centered velocity mutlifab
 * @param[in] hurricane_eye_i_glob Global i index of the hurricane eye
 * @param[in] hurricane_eye_j_glob Global j index of the hurricane eye
 * @param[out] hurricane_eye_latitude Latitude of the hurricane eye
 * @param[out] hurricane_eye_longitude Longitude of the hurricane eye
 */
void
ERF::HurricaneEyeTracker (const SolverChoice& sc,
                          const MultiFab& mf_cc_vel,
                          int& hurricane_eye_i_glob,
                          int& hurricane_eye_j_glob,
                          Real& hurricane_eye_latitude,
                          Real& hurricane_eye_longitude)
{
    static bool is_start = true;
    int levc=finest_level;

    hurricane_eye_latitude  = sc.hurricane_eye_latitude;
    hurricane_eye_longitude = sc.hurricane_eye_longitude;

    if(is_start and restart_chkfile.empty()){
        HurricaneEyeTrackerInitial(sc, geom[levc],
                                   vars_new[levc],
                                   hurricane_eye_i_glob,
                                   hurricane_eye_j_glob,
                                   hurricane_eye_latitude,
                                   hurricane_eye_longitude);
    } else {
        // After a restart, load the track history once, at the first call; later calls
        // keep the history in memory (reloading it each time dropped the point the
        // previous call added whenever a stale file from a later step sorted last)
        if (is_start && !restart_chkfile.empty()) {
            ReadStormTrackerRestart();
        }
        HurricaneEyeTrackerNotInitial(sc, geom[levc],
                                      mf_cc_vel,
                                      vars_new[levc],
                                      hurricane_eye_i_glob,
                                      hurricane_eye_j_glob,
                                      hurricane_eye_latitude,
                                      hurricane_eye_longitude);
    }
    is_start = false;
    HurricaneTrackerCircle();
}
#endif
