#ifndef ERF_WEATHERDATAINTERPOLATION_H_
#define ERF_WEATHERDATAINTERPOLATION_H_
/**
 * Trilinear interpolation of weather forecast data onto the simulation mesh
 * The coarse weather forecast data is interpolated in time first to get the forecast
 * at the current time, and then spatially interpolated onto the simulation mesh
 */

#include <filesystem>
#include <stdexcept>
#include "ERF.H"
#include "ERF_ReadCustomBinaryIC.H"
#include "ERF_Interpolation_Bilinear.H"

using namespace amrex;
namespace fs = std::filesystem;

/**
 * Read surface state data from a binary file and interpolate onto MultiFabs.
 *
 * @param[in] lev Current level.
 * @param[in] filename Path to the binary data file.
 * @param[out] surface_state MultiFabs to be filled with interpolated surface data.
 */
void
ERF::FillSurfaceStateMultiFabs (const int lev,
                                const std::string& filename,
                                Vector<MultiFab>& surface_state)
{
       // Open the binary file in input mode
    std::ifstream infile(filename, std::ios::binary);
    if (!infile) {
        Abort("Error: Could not open the surface data file " + filename);
    }
    Vector<Real> xvec_h, yvec_h, zvec_h;
    // The fields erftools writes: SST, the surface sensible and latent heat fluxes, the friction
    //    velocity and the land-sea mask; only the SST and the mask are kept
    Vector<Real> sst_h, sens_hf_h, lat_hf_h, u_star_h, ls_mask_h;

    int nx, ny, nz, ndata;
    float value;

    // Read the four integers
    infile.read(reinterpret_cast<char*>(&nx), sizeof(int));
    infile.read(reinterpret_cast<char*>(&ny), sizeof(int));
    infile.read(reinterpret_cast<char*>(&nz), sizeof(int));
    infile.read(reinterpret_cast<char*>(&ndata), sizeof(int));

    // Everything below sizes arrays with these, so do not carry on with whatever
    // was on the stack if the file was too short to hold them
    if (!infile) {
        Abort("Error: Could not read nx, ny, nz and ndata from the surface data file " + filename);
    }

    // The coordinate arrays are indexed up to n-1 and the data below up to nx*ny*nz; the
    // land-sea mask is field 4 and the SST field 0, so there must be at least five fields
    if (nx < 1 || ny < 1 || nz < 1) {
        Abort("Error: the surface data file " + filename + " has nx = " + std::to_string(nx) +
              ", ny = " + std::to_string(ny) + ", nz = " + std::to_string(nz) +
              "; each must be at least 1");
    }
    if (ndata < 5) {
        Abort("Error: the surface data file " + filename + " has ndata = " + std::to_string(ndata) +
              "; at least 5 fields (SST, sensible heat flux, latent heat flux, friction velocity, land-sea mask) are needed");
    }

    amrex::Gpu::DeviceVector<Real> xvec_d(nx*ny*nz), yvec_d(nx*ny*nz), zvec_d(nz);
    for(int i=0; i<nx; i++) {
        infile.read(reinterpret_cast<char*>(&value), sizeof(float));
        xvec_h.emplace_back(value);
    }
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, xvec_h.begin(), xvec_h.end(), xvec_d.begin());

    for(int j=0; j<ny; j++) {
        infile.read(reinterpret_cast<char*>(&value), sizeof(float));
        yvec_h.emplace_back(value);
    }
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, yvec_h.begin(), yvec_h.end(), yvec_d.begin());

    for(int k=0; k<nz; k++) {
        infile.read(reinterpret_cast<char*>(&value), sizeof(float));
        zvec_h.emplace_back(value);
    }
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, zvec_h.begin(), zvec_h.end(), zvec_d.begin());

         // Vector to store the data

    Vector<Real>* data_h = nullptr; // Declare pointer outside the loop
    Vector<Real> unused_h;          // Fields past the fifth are read and discarded

    Real* xvec_d_ptr = xvec_d.data();
    Real* yvec_d_ptr = yvec_d.data();

    // A single point in a direction has no spacing; the interpolation does not use it then
    Real dxvec = (nx > 1) ? (xvec_h[nx-1]-xvec_h[0])/(nx-1) : Real(0);
    Real dyvec = (ny > 1) ? (yvec_h[ny-1]-yvec_h[0])/(ny-1) : Real(0);

    // Read the file
    for(int idx=0; idx<ndata; idx++){
        if(idx == 0){
            data_h = &sst_h;
        } else if (idx==1) {
            data_h = &sens_hf_h;
        } else if (idx==2) {
            data_h = &lat_hf_h;
        } else if (idx==3) {
            data_h = &u_star_h;
        } else if(idx==4) {
            data_h = &ls_mask_h;
        } else {
            unused_h.clear();
            data_h = &unused_h;
        }
        for(int k=0; k<nz; k++) {
            for(int j=0; j<ny; j++) {
                for(int i=0; i<nx; i++) {
                    infile.read(reinterpret_cast<char*>(&value), sizeof(float));
                    //if(idx == 3) {
                        //printf("theta is %0.15g, %0.15g, %0.15g %0.15g\n", xvec_h[i], yvec_h[j], zvec_h[k], value);
                    //}
                    data_h->emplace_back(value);
                }
            }
        }
    }

    if (!infile) {
        Abort("Error: the surface data file " + filename + " ended before all of its " +
              std::to_string(ndata) + " fields of " + std::to_string(nx) + " x " +
              std::to_string(ny) + " x " + std::to_string(nz) + " values were read");
    }

    infile.close();

    amrex::Gpu::DeviceVector<Real> ls_mask_d(nx*ny*nz), sst_d(nx*ny*nz);

    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, ls_mask_h.begin(), ls_mask_h.end(), ls_mask_d.begin());
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sst_h.begin(), sst_h.end(), sst_d.begin());

    Real* ls_mask_d_ptr = ls_mask_d.data();
    Real* sst_d_ptr   = sst_d.data();

    const auto prob_lo  = geom[lev].ProbLoArray();
    const auto dx       = geom[lev].CellSizeArray();

    // Only the k = 0 slab is filled below; zero the rest (the ghost cells in z) so that the time
    //    interpolation, which runs over every cell, never reads uninitialized values
    surface_state[lev].setVal(zero);

    for (amrex::MFIter mfi(surface_state[lev]); mfi.isValid(); ++mfi) {
        const Box gbx = mfi.growntilebox();
        const Array4<Real>& surf_arr = surface_state[lev].array(mfi);

        ParallelFor(gbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {

            if(k == 0) {
                const Real x        = prob_lo[0] + (i + myhalf) * dx[0];
                const Real y        = prob_lo[1] + (j + myhalf) * dx[1];

                // First interpolate where the weather data is available from
                Real tmp_ls_mask, tmp_sst;

                bilinear_interpolation_2d(xvec_d_ptr, yvec_d_ptr,
                                          dxvec, dyvec,
                                          nx, ny,
                                          x, y,
                                          ls_mask_d_ptr, tmp_ls_mask);

                bilinear_interpolation_2d(xvec_d_ptr, yvec_d_ptr,
                                          dxvec, dyvec,
                                          nx, ny,
                                          x, y,
                                          sst_d_ptr, tmp_sst);

                surf_arr(i, j, 0, 0) = std::min(tmp_ls_mask, amrex::Real(1.0));
                surf_arr(i, j, 0, 1) = tmp_sst;
            }
        });
    }

}

/**
 * Interpolate weather forecast surface data in time and space onto the simulation grid.
 *
 * @param[in] lev Current level.
 * @param[in] time Current simulation time.
 * @param[in] a_z_phys_nd Physical height MultiFabs.
 * @param[in] regrid_forces_file_read Flag indicating if a regrid requires a file read.
 */
void
ERF::SurfaceDataInterpolation (const int lev,
                               const double time,
                               amrex::Vector<std::unique_ptr<amrex::MultiFab>>& a_z_phys_nd,
                               bool regrid_forces_file_read)
{

    static amrex::Vector<double> next_read_forecast_time;
    static amrex::Vector<double> last_read_forecast_time;

    const int nlevs = a_z_phys_nd.size();

    Real custom_binary_data_interval = solverChoice.custom_binary_data_interval_in_hrs*Real(3600.0);

    // Initialize static vectors once
    if (next_read_forecast_time.empty()) {
        next_read_forecast_time.resize(nlevs, -one);
        last_read_forecast_time.resize(nlevs, -one);
        Print() << "Initializing the time vector values here by " << lev << std::endl;
    }

    if (next_read_forecast_time[lev] < zero) {
        int next_multiple = static_cast<int>(time / custom_binary_data_interval);
        next_read_forecast_time[lev] = next_multiple * custom_binary_data_interval;
        last_read_forecast_time[lev] = next_read_forecast_time[lev];
    }

    if (time >= next_read_forecast_time[lev] or regrid_forces_file_read) {

        Print() << "Data reading happening at level " << lev << std::endl;

        std::string folder = solverChoice.custom_binary_surface_data_dir;

        // Check if folder exists and is a directory
        if (!fs::exists(folder) || !fs::is_directory(folder)) {
            throw std::runtime_error("Error: Folder '" + folder + "' does not exist or is not a directory.");
        }

        std::vector<std::string> bin_files;

        for (const auto& entry : fs::directory_iterator(folder)) {
            if (!entry.is_regular_file()) continue;

            std::string fname = entry.path().filename().string();
            if (fname.size() >= 4 && fname.substr(fname.size() - 4) == ".bin") {
                bin_files.push_back(entry.path().string());
            }
        }
        std::sort(bin_files.begin(), bin_files.end());

    // Check if no .bin files were found
        if (bin_files.empty()) {
            throw std::runtime_error("Error: No .bin files found in folder '" + folder + "'.");
        }

        std::string filename1, filename2;

        int idx1 = static_cast<int>(time / custom_binary_data_interval);
        int idx2 = static_cast<int>(time / custom_binary_data_interval)+1;
        Print() << "Reading surface data " << time << " " << idx1 << " " << idx2 <<" " << bin_files.size() << std::endl;

        if (idx2 >= static_cast<int>(bin_files.size())) {
            throw std::runtime_error("Error: Not enough .bin files to cover time " + std::to_string(time));
        }

        filename1 = bin_files[idx1];
        filename2 = bin_files[idx2];

        FillSurfaceStateMultiFabs(lev, filename1, surface_state_1);
        FillSurfaceStateMultiFabs(lev, filename2, surface_state_2);

         // Create the time-interpolated forecast state
        //CreateForecastStateMultiFabs(forecast_state_interp);
        if(!regrid_forces_file_read){
            last_read_forecast_time[lev] = next_read_forecast_time[lev];
            next_read_forecast_time[lev] += custom_binary_data_interval;
            Print() << "Next forecast time getting updated here " << std::endl;
        }
    }

    double prev_read_time = last_read_forecast_time[lev];
    Real alpha1 = static_cast<Real>(1.0 - (time - prev_read_time)/custom_binary_data_interval);
    Real alpha2 = one - alpha1;

    amrex::Print()<< "The values of alpha1 and alpha2 are " << alpha1 << " "<< alpha2 <<std::endl;

    if (alpha1 < zero || alpha1 > one ||
    alpha2 < zero || alpha2 > one)
    {
        std::stringstream ss;
        ss << "Interpolation weights for custom binary files are incorrect: "
        << "alpha1 = " << alpha1 << ", alpha2 = " << alpha2;
       Abort(ss.str());
    }

    MultiFab& mf_surf_interp   = surface_state_interp[lev];

    // Fill the time-interpolated forecast states
    MultiFab::LinComb(surface_state_interp[lev],
                      alpha1, surface_state_1[lev], 0,
                      alpha2, surface_state_2[lev], 0,
                      0, mf_surf_interp.nComp(), mf_surf_interp.nGrow());

    /* debug plotfile dump follows — leave commented out
    std::string pltname = "plt_interp_surface";
    Vector<std::string> varnames_plot_mf = {"ls_mask", "SST"};

    const MultiFab& src = vars_new[0][0];

    MultiFab plot_mf(src.boxArray(),
                     src.DistributionMap(),
                     2, 0);

    plot_mf.setVal(0.0);

    for (MFIter mfi(plot_mf); mfi.isValid(); ++mfi) {
        const Array4<Real> &plot_mf_arr = plot_mf.array(mfi);
        const Array4<Real> &surf_mf_arr = surface_state_1[0].array(mfi);

        const Box& bx = mfi.validbox();

        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            plot_mf_arr(i,j,k,0) = surf_mf_arr(i,j,0);
            plot_mf_arr(i,j,k,1) = surf_mf_arr(i,j,1);
        });
    }

    WriteSingleLevelPlotfile(
            pltname,
            plot_mf,
            varnames_plot_mf,
            geom[0],
            time,
            0 // level
    );*/
}


/**
 * Copy the surface data of a run with erf.custom_binary.surface_forcing into the arrays the
 * surface layer reads: the time-interpolated SST into sst_lev[lev][0], as an absolute
 * temperature [K] like the SST of a wrflowinp file, and the land-sea mask, a cell being land
 * where the file's land fraction exceeds one half.
 *
 * Where the run has no land mask of its own -- every init type but WRFInput and Metgrid, whose
 * file gives one -- the file's mask replaces the uniform erf.is_land.  A WRFInput or Metgrid run
 * keeps its own mask, which matches that file's terrain and land fields; with check_mask the
 * file's mask is compared with it, and erf.custom_binary.mask_check says what a disagreement
 * does (abort, warn or off).
 *
 * Called each time the surface data are interpolated in time (check_mask false), and before
 * the surface layer of a level is made, which keeps a pointer to sst_lev[lev][0] (check_mask
 * true).
 *
 * Stops if a cell the run's mask calls water has no plausible SST: the surface layer would use it.
 *
 * @param[in] lev        level to fill
 * @param[in] check_mask compare the file's mask with the run's own, where it has one
 */
void
ERF::apply_custom_binary_surface_data (int lev, bool check_mask)
{
    if (!solverChoice.custom_binary_surface_forcing) { return; }
    if (lev >= static_cast<int>(surface_state_interp.size()) || surface_state_interp[lev].empty()) { return; }

    const MultiFab& surf = surface_state_interp[lev];
    IntVect ngv = surf.nGrowVect(); ngv[2] = 0;

    if (sst_lev[lev].empty()) { sst_lev[lev].resize(1); }
    // The surface layer takes the pointer when the level's surface layer is made, so the
    //    callers run this first
    if (!sst_lev[lev][0]) {
        sst_lev[lev][0] = std::make_unique<MultiFab>(surf.boxArray(), surf.DistributionMap(), 1, ngv);
    }
    MultiFab::Copy(*sst_lev[lev][0], surf, 1, 0, 1, ngv);

    // The land-sea mask, on the cells both arrays have: the file's, unless the run has its own
    const bool own_mask = (solverChoice.init_type == InitType::WRFInput ||
                           solverChoice.init_type == InitType::Metgrid);
    iMultiFab& lmask = *lmask_lev[lev][0];
    const IntVect ngm = amrex::min(ngv, lmask.nGrowVect());

    // Counts over the valid cells: water without a plausible SST, and the two kinds of
    //    disagreement between the run's mask and the file's
    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<int, int, int> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(lmask); mfi.isValid(); ++mfi)
    {
        const Box& gbx = mfi.growntilebox(ngm);
        const Box& vbx = mfi.validbox();
        const Array4<int       >& mask_arr = lmask.array(mfi);
        const Array4<Real const>& surf_arr = surf.const_array(mfi);
        if (!own_mask) {
            ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                mask_arr(i,j,k) = (surf_arr(i,j,k,0) > myhalf) ? 1 : 0;
            });
        }
        reduce_op.eval(vbx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            const bool file_land = (surf_arr(i,j,k,0) > myhalf);
            const bool run_land  = (mask_arr(i,j,k) != 0);
            const Real sst = surf_arr(i,j,k,1);
            const bool bad_sst = !run_land && !(sst >= Real(200.) && sst <= Real(350.));
            return { bad_sst ? 1 : 0, (run_land && !file_land) ? 1 : 0, (!run_land && file_land) ? 1 : 0 };
        });
    }
    auto counts = reduce_data.value();
    int n_bad_sst    = amrex::get<0>(counts);
    int n_land_water = amrex::get<1>(counts);
    int n_water_land = amrex::get<2>(counts);
    ParallelDescriptor::ReduceIntSum(n_bad_sst);
    ParallelDescriptor::ReduceIntSum(n_land_water);
    ParallelDescriptor::ReduceIntSum(n_water_land);

    if (n_bad_sst > 0) {
        Abort("erf.custom_binary.surface_forcing: " + std::to_string(n_bad_sst) + " cells of level " +
              std::to_string(lev) + " are water but have no SST between 200 K and 350 K in the surface "
              "files (in " + solverChoice.custom_binary_surface_data_dir + ")");
    }

    if (own_mask && check_mask && solverChoice.custom_binary_mask_check != "off" &&
        n_land_water + n_water_land > 0)
    {
        const std::string msg = "erf.custom_binary.surface_forcing at level " + std::to_string(lev) +
            ": the land mask of the file that initializes the level and that of the surface files (in " +
            solverChoice.custom_binary_surface_data_dir + ") disagree on " +
            std::to_string(n_land_water + n_water_land) + " cells: " + std::to_string(n_land_water) +
            " are land in the run and water in the surface files, " + std::to_string(n_water_land) +
            " water in the run and land in the surface files.  The run keeps its own mask, so the SST "
            "of the surface files is used only where the run has water.  Set "
            "erf.custom_binary.mask_check = warn (or off) to run anyway.";
        if (solverChoice.custom_binary_mask_check == "abort") { Abort(msg); }
        Print() << "WARNING: " << msg << std::endl;
    }

    static bool warned = false;
    if (!own_mask && !warned && ParmParse("erf").contains("is_land")) {
        Print() << "WARNING: erf.is_land is ignored: with erf.custom_binary.surface_forcing the land-sea mask "
                << "comes from the surface files" << std::endl;
        warned = true;
    }
}

#endif
