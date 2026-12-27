/**
 * \file ERF_InitFromMetgrid.cpp
 */
#include "ERF_Constants.H"
#include "ERF_MetgridUtils.H"
#include "ERF_WriteERFBdy.H"
#include "ERF_ReadFromERFBdy.H"
#include "ERF_NodalReconstruction.H"
#include "ERF_EOS.H"

#include <AMReX_Reduce.H>

using namespace amrex;

#ifdef ERF_USE_NETCDF

#include "ERF_NCWpsFile.H"

/**
 * Reads start_time from the first metgrid file
 *
 * @param lev Integer specifying the current level
 * @param fname Path to the metgrid file
 * @return Epoch time read from the first metgrid file
 */
double
read_start_time_from_metgrid (int lev, const std::string& fname)
{
    double NC_epochTime = 0.0;
    const std::string dateTimeFormat = "%Y-%m-%d_%H:%M:%S";

    if (ParallelDescriptor::IOProcessor()) {
        // Read the time stamps
        using CharArray = NDArray<char>;
        Vector<CharArray> array_ts(1);
        Vector<int> success(1);
        ReadNetCDFFile(fname, {"Times"}, array_ts, success);

        auto dateStrLen = array_ts[0].get_vshape()[1];
        const char* time_stamp_data = array_ts[0].get_data();

        std::string date(time_stamp_data, time_stamp_data + dateStrLen);

        auto epochTime = getEpochTime(date, dateTimeFormat);
        Print() << "  metgrid datetime 0 : " << date << " " << epochTime << std::endl;
        NC_epochTime = static_cast<double>(epochTime);

        amrex::Print() << "Have read start_time string at level "<< lev << " is " << date << std::endl;
        amrex::Print() << "Have read start_time number at level "<< lev << " is " << NC_epochTime << std::endl;
    }

    amrex::ParallelDescriptor::Bcast(&NC_epochTime,1,amrex::ParallelDescriptor::IOProcessorNumber());

    return NC_epochTime;
}

/**
 * Initializes ERF data using metgrid data supplied by an external NetCDF file.
 *
 * @param lev Integer specifying the current level
 */
void
ERF::init_from_metgrid (int lev)
{
    bool use_moisture = (solverChoice.moisture_type != MoistureType::None);
    const Real l_rdOcp = solverChoice.rdOcp;
    if (use_moisture) {
        Print() << "Init with met_em with valid moisture model." << std::endl;
    } else {
        Print() << "Init with met_em without moisture model." << std::endl;
    }

    // The boundary data come from an erfbdy file when this run writes one -- it then keeps
    // only the first two times in memory and reads the others back as they are needed --
    // or when there is one to read.  Otherwise every time stays in memory from the met_em
    // files, and no boundary file is read during the run.
    if (lev == 0) {
        std::string erfbdy_header = erfbdy_file + "/Header";
        use_erfbdy = write_erfbdy || FileSystem::Exists(erfbdy_header);
    }
    // Set nvars_erfbdy based on whether moisture is enabled
    if (use_erfbdy) {
        nvars_erfbdy = use_moisture ? MetGridBdyVars::NumTypes : (MetGridBdyVars::NumTypes - 1);
    }

    int ntimes = num_files_at_level[lev];
    Print() << ntimes << " met_em.d0" << lev+1 << "*.nc files are listed" << std::endl;

    if (nc_init_file.empty())
        Error("NetCDF initialization file name must be provided via input");

    if (nc_init_file[lev].empty())
        Error("NetCDF initialization file name must be provided via input");

    // At least two met_em files are necessary to calculate tendency terms.
    if (lev == 0) {
        AMREX_ALWAYS_ASSERT(ntimes >= 2);
    } else {
        AMREX_ALWAYS_ASSERT(ntimes == 1);
    }

    // Ensure a reasonable value for the order of the vertical interpolation scheme.
    AMREX_ALWAYS_ASSERT(metgrid_order > 0 && metgrid_order <= 9);

    // Odd behavior can occur if not using the surface and also omitting some near-surface levels.
    if (metgrid_force_sfc_k > 0)
        AMREX_ALWAYS_ASSERT(metgrid_use_sfc);

    // The surface is used through metgrid_force_sfc_k ERF levels, so it must be one of them
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(metgrid_force_sfc_k >= 0 &&
                                     metgrid_force_sfc_k <= geom[lev].Domain().length(2),
        "erf.metgrid_force_sfc_k must be in [0, number of ERF vertical levels]");

    // Base state parameters from WRF and the layer interfaces derived from them.
    BaseStateParams bsp;
    bsp.set_layer_interfaces();

    // Size the SST and LANDMASK
      sst_lev[lev].resize(ntimes);
      tsk_lev[lev].resize(ntimes);
    lmask_lev[lev].resize(ntimes);

    // *** FArrayBox's at this level for holding the metgrid data
    FArrayBox NC_xvel_fab;
    FArrayBox NC_yvel_fab;
    FArrayBox NC_temp_fab;
    FArrayBox NC_rhum_fab;
    FArrayBox NC_pres_fab;
    FArrayBox NC_ght_fab;
    FArrayBox NC_hgt_fab;
    FArrayBox NC_psfc_fab;
    FArrayBox NC_MSFU_fab;
    FArrayBox NC_MSFV_fab;
    FArrayBox NC_MSFM_fab;
    FArrayBox NC_sst_fab;
    FArrayBox NC_tsk_fab;
    FArrayBox NC_LAT_fab;
    FArrayBox NC_LON_fab;

    // *** IArrayBox's at this level for holding mask data
    IArrayBox NC_lmask_iab;

    // *** Variables at this level for holding metgrid file global attributes
    int flag_psfc = 0;
    int flag_msf = 0;
    int flag_sst = 0;
    int flag_tsk = 0;
    int flag_lmask = 0;
    int NC_nx;
    int NC_ny;
    Real NC_dx;
    Real NC_dy;
    Vector<std::string> NC_dateTime; NC_dateTime.resize( ntimes);
    Vector<double> NC_epochTime;     NC_epochTime.resize(ntimes);

    // Define the arena to be used for data allocation
    Arena* Arena_Used = The_Arena();
#ifdef AMREX_USE_GPU
    // Make sure this lives on CPU and GPU
    Arena_Used = The_Pinned_Arena();
#endif

    if (metgrid_debug_quiescent)  Print() << "metgrid_debug_quiescent  = true" << std::endl;
    if (metgrid_debug_isothermal) Print() << "metgrid_debug_isothermal = true" << std::endl;
    if (metgrid_debug_dry)        Print() << "metgrid_debug_dry        = true" << std::endl;
    if (metgrid_debug_psfc)       Print() << "metgrid_debug_psfc       = true" << std::endl;
    if (metgrid_debug_msf)        Print() << "metgrid_debug_msf        = true" << std::endl;
    if (metgrid_interp_theta)     Print() << "metgrid_interp_theta     = true" << std::endl;
    if (metgrid_basic_linear)     Print() << "metgrid_basic_linear     = true" << std::endl;

    auto& lev_new = vars_new[lev];

    // Metgrid initializes one vertical atmospheric column at a time and the
    // base-state integration is seeded only at the domain bottom.  A z-split
    // BoxArray would therefore read surface fields from one box and then
    // independently reseed each stacked box.  Keep this unsupported and fail
    // before terrain, SST, or SKINTEMP data are read.
    const Box& metgrid_domain = geom[lev].Domain();
    const BoxArray& state_ba = lev_new[Vars::cons].boxArray();
    for (int ibox = 0; ibox < state_ba.size(); ++ibox) {
        const Box& box = state_ba[ibox];
        if (box.smallEnd(2) != metgrid_domain.smallEnd(2) ||
            box.bigEnd(2) != metgrid_domain.bigEnd(2)) {
            Abort("init_from_metgrid does not support grids split in z; set "
                  "amr.max_grid_size_z >= the full vertical domain extent.");
        }
    }

    // interpolate_column_metgrid holds the ERF column in arrays of METGRID_MAX_LEVELS
    if (metgrid_domain.length(2) >= METGRID_MAX_LEVELS) {
        Abort("init_from_metgrid supports fewer than " + std::to_string(METGRID_MAX_LEVELS) +
              " cells in z; this level has " + std::to_string(metgrid_domain.length(2)));
    }

    z_phys_nd[lev]->setVal(0);

    AMREX_ALWAYS_ASSERT(SolverChoice::terrain_type != TerrainType::None);

    auto& dm = lev_new[Vars::cons].DistributionMap();
    auto ngv = lev_new[Vars::cons].nGrowVect(); ngv[2] = 0;

    int i_lo = boxes_at_level[lev][0].smallEnd(0); int i_hi = boxes_at_level[lev][0].bigEnd(0);
    int j_lo = boxes_at_level[lev][0].smallEnd(1); int j_hi = boxes_at_level[lev][0].bigEnd(1);

    // Set up FABs to hold data that will be used to set lateral boundary conditions.
    int MetGridBdyEnd = MetGridBdyVars::NumTypes-1;
    if (use_moisture) MetGridBdyEnd = MetGridBdyVars::NumTypes;

    if (lev == 0) {
        // Zero out the bdy data to start off
        bdy_data_xlo.resize(ntimes);
        bdy_data_xhi.resize(ntimes);
        bdy_data_ylo.resize(ntimes);
        bdy_data_yhi.resize(ntimes);

        for (int itime(0); itime < ntimes; itime++) {
            bdy_data_xlo[itime].resize(MetGridBdyEnd);
            bdy_data_xhi[itime].resize(MetGridBdyEnd);
            bdy_data_ylo[itime].resize(MetGridBdyEnd);
            bdy_data_yhi[itime].resize(MetGridBdyEnd);

            // Build the boxes for each BDY FAB
            const auto& lo = geom[lev].Domain().loVect();
            const auto& hi = geom[lev].Domain().hiVect();
            IntVect plo(lo);
            IntVect phi(hi);

            plo[0] = lo[0];              plo[1] = lo[1]; plo[2] = lo[2];
            phi[0] = lo[0]+real_width-1; phi[1] = hi[1]; phi[2] = hi[2];
            const Box pbx_xlo(plo, phi);
            Box xlo_plane_no_stag(pbx_xlo);
            Box xlo_plane_x_stag = pbx_xlo; xlo_plane_x_stag.shiftHalf(0,-1);
            Box xlo_plane_y_stag = convert(pbx_xlo, {0, 1, 0});

            plo[0] = hi[0]-real_width+1; plo[1] = lo[1]; plo[2] = lo[2];
            phi[0] = hi[0];              phi[1] = hi[1]; phi[2] = hi[2];
            const Box pbx_xhi(plo, phi);
            Box xhi_plane_no_stag(pbx_xhi);
            Box xhi_plane_x_stag = pbx_xhi; xhi_plane_x_stag.shiftHalf(0,1);
            Box xhi_plane_y_stag = convert(pbx_xhi, {0, 1, 0});

            plo[1] = lo[1];              plo[0] = lo[0]; plo[2] = lo[2];
            phi[1] = lo[1]+real_width-1; phi[0] = hi[0]; phi[2] = hi[2];
            const Box pbx_ylo(plo, phi);
            Box ylo_plane_no_stag(pbx_ylo);
            Box ylo_plane_x_stag = convert(pbx_ylo, {1, 0, 0});
            Box ylo_plane_y_stag = pbx_ylo; ylo_plane_y_stag.shiftHalf(1,-1);

            plo[1] = hi[1]-real_width+1; plo[0] = lo[0]; plo[2] = lo[2];
            phi[1] = hi[1];              phi[0] = hi[0]; phi[2] = hi[2];
            const Box pbx_yhi(plo, phi);
            Box yhi_plane_no_stag(pbx_yhi);
            Box yhi_plane_x_stag = convert(pbx_yhi, {1, 0, 0});
            Box yhi_plane_y_stag = pbx_yhi; yhi_plane_y_stag.shiftHalf(1,1);

            for (int nvar(0); nvar<MetGridBdyEnd; ++nvar) {
                if (nvar==MetGridBdyVars::U) {
                    bdy_data_xlo[itime][nvar].resize(xlo_plane_x_stag, 1, Arena_Used);
                    bdy_data_xhi[itime][nvar].resize(xhi_plane_x_stag, 1, Arena_Used);
                    bdy_data_ylo[itime][nvar].resize(ylo_plane_x_stag, 1, Arena_Used);
                    bdy_data_yhi[itime][nvar].resize(yhi_plane_x_stag, 1, Arena_Used);
                } else if (nvar==MetGridBdyVars::V) {
                    bdy_data_xlo[itime][nvar].resize(xlo_plane_y_stag, 1, Arena_Used);
                    bdy_data_xhi[itime][nvar].resize(xhi_plane_y_stag, 1, Arena_Used);
                    bdy_data_ylo[itime][nvar].resize(ylo_plane_y_stag, 1, Arena_Used);
                    bdy_data_yhi[itime][nvar].resize(yhi_plane_y_stag, 1, Arena_Used);
                } else {
                    bdy_data_xlo[itime][nvar].resize(xlo_plane_no_stag, 1, Arena_Used);
                    bdy_data_xhi[itime][nvar].resize(xhi_plane_no_stag, 1, Arena_Used);
                    bdy_data_ylo[itime][nvar].resize(ylo_plane_no_stag, 1, Arena_Used);
                    bdy_data_yhi[itime][nvar].resize(yhi_plane_no_stag, 1, Arena_Used);
                }
                bdy_data_xlo[itime][nvar].template setVal<RunOn::Device>(0);
                bdy_data_xhi[itime][nvar].template setVal<RunOn::Device>(0);
                bdy_data_ylo[itime][nvar].template setVal<RunOn::Device>(0);
                bdy_data_yhi[itime][nvar].template setVal<RunOn::Device>(0);
            } // nvar
        } // itime
    } // lev==0

    MultiFab r_hse (base_state[lev], make_alias, BaseState::r0_comp, 1);
    MultiFab p_hse (base_state[lev], make_alias, BaseState::p0_comp, 1);
    MultiFab pi_hse(base_state[lev], make_alias, BaseState::pi0_comp, 1);
    MultiFab th_hse(base_state[lev], make_alias, BaseState::th0_comp, 1);
    MultiFab qv_hse(base_state[lev], make_alias, BaseState::qv0_comp, 1);

    Vector<double> bdy_times(ntimes);

    // Read times from met_em files (necessary for erfbdy header initialization).
    if (lev == 0 && write_erfbdy) {
        Print() << "Reading times from " << ntimes << " met_em files for erfbdy initialization" << std::endl;
        for (int itime(0); itime < ntimes; itime++) {
            bdy_times[itime] = read_start_time_from_metgrid(lev, nc_init_file[lev][itime]);
        }

        // Initialize erfbdy file header.
        InitERFBdyFile(erfbdy_file, ntimes, bdy_times,
                       geom[lev].Domain(), nvars_erfbdy, real_width);
        Print() << "Initialized erfbdy file: " << erfbdy_file << std::endl;
    }

    for (int itime(0); itime < ntimes; itime++) {
        Print() << " init_from_metgrid: reading nc_init_file[" << lev << "][" << itime << "]\t" << nc_init_file[lev][itime] << std::endl;
        read_from_metgrid(lev, itime,
                          boxes_at_level[lev][0], nc_init_file[lev][itime],
                          NC_dateTime[itime],  NC_epochTime[itime],
                          flag_psfc,    flag_msf,
                          flag_sst,     flag_tsk,    flag_lmask,
                          NC_nx,        NC_ny,       NC_dx,       NC_dy,
                          NC_xvel_fab,  NC_yvel_fab,
                          NC_temp_fab,  NC_rhum_fab, NC_pres_fab,
                          NC_ght_fab,   NC_hgt_fab,  NC_psfc_fab,
                          NC_MSFU_fab,  NC_MSFV_fab, NC_MSFM_fab,
                          NC_sst_fab,   NC_tsk_fab,  NC_LAT_fab,  NC_LON_fab,
                          NC_lmask_iab, geom[lev]);

        if (lev == 0) {
            bdy_times[itime] = NC_epochTime[itime];

            if (itime == 0) {
                // Start at the earliest time in nc_init_file[lev].
                start_bdy_time = NC_epochTime[itime];

                //
                // Note that t_new and t_old carry *elapsed* time, not total time
                //
                Print() << "start_bdy_time is " << std::setprecision(timeprecision) << start_bdy_time
                        << " from metgrid file but note that time variable in simulation is elapsed time" << std::endl;
                t_new[lev] = zero;
                t_old[lev] = -bogus_large_value;
            } else {
                // Verify that files in nc_init_file[lev] are ordered from earliest to latest.
                AMREX_ALWAYS_ASSERT(NC_epochTime[itime] > NC_epochTime[itime-1]);

                // Determine the spacing between met_em files.
                bdy_time_interval = NC_epochTime[1]-NC_epochTime[0];

                // Verify that met_em files have even spacing in time.
                double NC_dt = NC_epochTime[itime]-NC_epochTime[itime-1];
                Print() << " " << nc_init_file[lev][itime-1] << " / " << nc_init_file[lev][itime] << " are " << NC_dt << " seconds apart" << std::endl;
                if (NC_dt != bdy_time_interval) Error("Time interval between consecutive met_em files must be consistent.");
            } // itime==0

            if (itime == ntimes-1) {
                final_bdy_time = NC_epochTime[itime];
                Print() << "final_bdy_time is " << std::setprecision(timeprecision) << final_bdy_time
                        << " from metgrid file but note that time variable in simulation is elapsed time" << std::endl;
            }
        } // lev==0


        // Verify that the grid size and resolution from met_em file matches that in geom (from ERF inputs file).
        Real tol   = Real(1.0e-3);
        AMREX_ALWAYS_ASSERT(std::fabs(geom[lev].CellSizeArray()[0]-NC_dx) < tol);
        AMREX_ALWAYS_ASSERT(std::fabs(geom[lev].CellSizeArray()[1]-NC_dy) < tol);
        // NC_nx-2 because NC_nx is the number of staggered grid points indexed from one
        AMREX_ALWAYS_ASSERT(i_hi-i_lo == NC_nx-2);
        // NC_ny-2 because NC_ny is the number of staggered grid points indexed from one
        AMREX_ALWAYS_ASSERT(j_hi-j_lo == NC_ny-2);

        if (itime == 0) {

            // Initialize the terrain
            init_terrain_from_metgrid(solverChoice.terrain_reconstruction, geom[lev],
                                      z_phys_nd[lev].get(), NC_hgt_fab);

            // This defines all the z(i,j,k) values given z(i,j,0) from above.
            make_terrain_fitted_coords(lev, geom[lev], *z_phys_nd[lev],
                                       zlevels_stag[lev], phys_bc_type);

            // Verify the mesh before it is handed to make_J.
            //
            // The nodal surface is either an average of HGT_M or a regularized
            // reconstruction of it.  The reconstruction only guarantees that the
            // nodal heights stay within a slack of the range of HGT_M -- it
            // explicitly permits over/undershoot where the terrain is under
            // resolved -- so steep, grid-scale metgrid terrain can pass that
            // check and still yield a degenerate or inverted first layer.  Since
            // reconstruction is the default here, check now rather than letting a
            // bad Jacobian propagate.  This mirrors the check that
            // init_from_wrfinput makes on the mesh it builds.
            {
                Print() << "Verifying grid integrity" << std::endl;

                const int klo_nd = convert(geom[lev].Domain(), IntVect(1,1,1)).smallEnd(2);

                ReduceOps<ReduceOpMin, ReduceOpMax> reduce_op;
                ReduceData<Real, Real> reduce_data(reduce_op);
                using ReduceTuple = typename decltype(reduce_data)::Type;

                for ( MFIter mfi(*z_phys_nd[lev]); mfi.isValid(); ++mfi ) {
                    Box vbx = mfi.validbox();
                    if (klo_nd < vbx.smallEnd(2) || klo_nd >= vbx.bigEnd(2)) { continue; }

                    const Array4<const Real>& z_arr = z_phys_nd[lev]->const_array(mfi);
                    reduce_op.eval(makeSlab(vbx,2,klo_nd), reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                    {
                        return {z_arr(i,j,k+1) - z_arr(i,j,k), std::fabs(z_arr(i,j,k))};
                    });
                } // mfi

                ReduceTuple hv  = reduce_data.value(reduce_op);
                Real min_dz     = amrex::get<0>(hv);
                Real max_abs_z  = amrex::get<1>(hv);
                ParallelAllReduce::Min(min_dz   , ParallelContext::CommunicatorAll());
                ParallelAllReduce::Max(max_abs_z, ParallelContext::CommunicatorAll());

                Print() << "Min nodal thickness of the first layer: " << min_dz << " m" << std::endl;

                if (!std::isfinite(min_dz) || !std::isfinite(max_abs_z)) {
                    Error("Non-finite nodal heights produced from the metgrid terrain");
                }
                if (min_dz <= zero) {
                    std::string msg("The metgrid terrain gives a non-positive first layer "
                                    "thickness; the terrain is too rough to represent on the "
                                    "ERF nodal mesh.");
                    if (solverChoice.terrain_reconstruction != NodalTerrainReconstruction::Average) {
                        msg += "  Consider running with erf.terrain_reconstruction = average.";
                    }
                    Error(msg);
                }
            }

            // This makes the Jacobian.
            make_J(geom[lev], *z_phys_nd[lev], *detJ_cc[lev]);
            make_areas(geom[lev], *z_phys_nd[lev], *ax[lev], *ay[lev], *az[lev]);

            // This defines z at w-cell faces.
            make_zcc(geom[lev],*z_phys_nd[lev],*z_phys_cc[lev]);

        } // itime==0

        //
        // How high the met_em data reach.  The highest level of a column is its top whichever
        // way the file is ordered, and the lowest such top over the domain is the height up to
        // which every column has data.  Above it the interpolation extrapolates, so say so.
        // NC_ght_fab holds the whole domain on every rank, so there is nothing to reduce
        // across ranks.
        //
        {
            const Box& gbx = NC_ght_fab.box();
            const int klo_g = gbx.smallEnd(2);
            const int khi_g = gbx.bigEnd(2);
            Box bx2d = gbx;
            bx2d.setRange(2, klo_g);
            auto const ght = NC_ght_fab.const_array();

            ReduceOps<ReduceOpMin> reduce_op;
            ReduceData<Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;
            reduce_op.eval(bx2d, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int) -> ReduceTuple
            {
                Real z_col_top = ght(i,j,klo_g);
                for (int k = klo_g+1; k <= khi_g; ++k) { z_col_top = amrex::max(z_col_top, ght(i,j,k)); }
                return { z_col_top };
            });
            const Real src_top = amrex::get<0>(reduce_data.value(reduce_op));
            const Real erf_top = z_phys_nd[lev]->max(0);

            Print() << "Read " << gbx.length(2) << " met_em levels from " << nc_init_file[lev][itime]
                    << "; every column has data up to " << src_top << " m (ERF top "
                    << erf_top << " m)" << std::endl;
            if (src_top < erf_top) {
                Print() << "WARNING: the met_em data stop below the top of the ERF domain; above "
                        << src_top << " m they are extrapolated" << std::endl;
            }
        }

        // Copy LATITUDE, LONGITUDE, SST and LANDMASK data into MF and iMF data structures

        amrex::Gpu::DeviceScalar<int> d_invalid_surface_temperature(0);
        int* invalid_surface_temperature = d_invalid_surface_temperature.dataPtr();

        if (flag_sst) {
            sst_lev[lev][itime] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
            for ( MFIter mfi(*(sst_lev[lev][itime]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                Box gtbx = mfi.growntilebox();
                FArrayBox& dst = (*(sst_lev[lev][itime]))[mfi];
                FArrayBox& src = NC_sst_fab;
                const Array4<      Real>& dst_arr = dst.array();
                const Array4<const Real>& src_arr = src.const_array();
                ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    int li = min(max(i, i_lo), i_hi);
                    int lj = min(max(j, j_lo), j_hi);
                    // Metgrid SST is absolute temperature, which is what the surface
                    // layer takes: it converts it with the current surface pressure.
                    const Real temperature = src_arr(li,lj,0);
                    if (erf_surface_temperature::valid_temperature(temperature)) {
                        dst_arr(i,j,0) = temperature;
                    } else {
                        amrex::Gpu::Atomic::Max(invalid_surface_temperature, 1);
                    }
                });
            }
            amrex::Gpu::streamSynchronize();
            int invalid = d_invalid_surface_temperature.dataValue();
            amrex::ParallelDescriptor::ReduceIntMax(invalid);
            if (invalid != 0) {
                Abort("Invalid Metgrid SST at level " + std::to_string(lev) +
                      ", time " + std::to_string(itime) + " in " +
                      nc_init_file[lev][itime]);
            }
            sst_lev[lev][itime]->FillBoundary(geom[lev].periodicity());
        } else {
            sst_lev[lev][itime] = nullptr;
        }

        if (flag_tsk) {
            tsk_lev[lev][itime] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
            for ( MFIter mfi(*(tsk_lev[lev][itime]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                Box gtbx = mfi.growntilebox();
                FArrayBox& dst = (*(tsk_lev[lev][itime]))[mfi];
                FArrayBox& src = NC_tsk_fab;
                const Array4<      Real>& dst_arr = dst.array();
                const Array4<const Real>& src_arr = src.const_array();
                ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    int li = min(max(i, i_lo), i_hi);
                    int lj = min(max(j, j_lo), j_hi);
                    // Metgrid SKINTEMP is absolute temperature, kept as it is (see SST)
                    const Real temperature = src_arr(li,lj,0);
                    if (erf_surface_temperature::valid_temperature(temperature)) {
                        dst_arr(i,j,0) = temperature;
                    } else {
                        amrex::Gpu::Atomic::Max(invalid_surface_temperature, 1);
                    }
                });
            }
            amrex::Gpu::streamSynchronize();
            int invalid = d_invalid_surface_temperature.dataValue();
            amrex::ParallelDescriptor::ReduceIntMax(invalid);
            if (invalid != 0) {
                Abort("Invalid Metgrid SKINTEMP at level " + std::to_string(lev) +
                      ", time " + std::to_string(itime) + " in " +
                      nc_init_file[lev][itime]);
            }
            tsk_lev[lev][itime]->FillBoundary(geom[lev].periodicity());
        } else {
            tsk_lev[lev][itime] = nullptr;
        }

        if (flag_lmask) {
            lmask_lev[lev][itime] = std::make_unique<iMultiFab>(ba2d[lev],dm,1,ngv);
            for ( MFIter mfi(*(lmask_lev[lev][itime]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                Box gtbx = mfi.growntilebox();
                IArrayBox& dst = (*(lmask_lev[lev][itime]))[mfi];
                IArrayBox& src = NC_lmask_iab;
                const Array4<      int>& dst_arr = dst.array();
                const Array4<const int>& src_arr = src.const_array();
                ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    int li = min(max(i, i_lo), i_hi);
                    int lj = min(max(j, j_lo), j_hi);
                    dst_arr(i,j,0) = src_arr(li,lj,0);
                });
            }
            lmask_lev[lev][itime]->FillBoundary(geom[lev].periodicity());
            if (itime == 0 && solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
                capture_underlying_landmask(lev);
            }
        }

        if (itime == 0) {
            // XLAT_M / XLONG_M are mass-point values already
            lat_m[lev]    = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
            sinPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
            cosPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
            for ( MFIter mfi(*(lat_m[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                Box gtbx = mfi.growntilebox();
                FArrayBox& dst = (*(lat_m[lev]))[mfi];
                FArrayBox& src = NC_LAT_fab;
                const Array4<      Real>& sin_arr = (sinPhi_m[lev])->array(mfi);
                const Array4<      Real>& cos_arr = (cosPhi_m[lev])->array(mfi);
                const Array4<      Real>& dst_arr = dst.array();
                const Array4<const Real>& src_arr = src.const_array();
                ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    int li = min(max(i, i_lo), i_hi);
                    int lj = min(max(j, j_lo), j_hi);
                    dst_arr(i,j,0) = src_arr(li,lj,0);

                    Real lat_rad = dst_arr(i,j,0) * (PI/Real(180.));
                    sin_arr(i,j,0) = std::sin(lat_rad);
                    cos_arr(i,j,0) = std::cos(lat_rad);
                });
            }

            lon_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
            for ( MFIter mfi(*(lon_m[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                Box gtbx = mfi.growntilebox();
                FArrayBox& dst = (*(lon_m[lev]))[mfi];
                FArrayBox& src = NC_LON_fab;
                const Array4<      Real>& dst_arr = dst.array();
                const Array4<const Real>& src_arr = src.const_array();
                ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    int li = min(max(i, i_lo), i_hi);
                    int lj = min(max(j, j_lo), j_hi);
                    dst_arr(i,j,0) = src_arr(li,lj,0);
                });
            }
        } // itime==0

        // Set up a temporary MultiFab with  mixing ratio and potential
        // temperature on the origin model vertical grid. This is
        // necessary for input data that has relative humidity and
        // temperature, but does not include mixing ratio and potential
        // temperature. Also set up a temporary MultiFab with pressure
        // and temperature on the ERF vertical grid. This is necessary
        // for calculating potential temperature from interpolated
        // pressure and temperature.
        MultiFab tmp_src; // variables on origin model vertical levels
        MultiFab tmp_dst; // variables on ERF vertical levels
        {   // Start with the level's boxArray then modify dim-2 to span
            // from 0 to the number of levels in the origin model data.
            // boxArray->boxList->boxArray gets around a shallow copy problem.
            BoxArray ba_dst = lev_new[Vars::cons].boxArray();
            Box box_nc = NC_pres_fab.box();
            int kmax = ubound(box_nc).z;
            BoxList bl_src = ba_dst.boxList();
            for (auto& b : bl_src) {
                b.setSmall(2, 0);
                b.setBig(2, kmax);
            }
            BoxArray ba_src(std::move(bl_src));
            tmp_src.define(ba_src, dm, MetGridTmpSrcVars::NumTypes, 0);
            tmp_dst.define(ba_dst, dm, MetGridTmpDstVars::NumTypes, 0);
        }

        std::unique_ptr<iMultiFab> mask_c = OwnerMask(lev_new[Vars::cons], geom[lev].periodicity());//, lev_new[Vars::cons].nGrowVect());
        std::unique_ptr<iMultiFab> mask_u = OwnerMask(lev_new[Vars::xvel], geom[lev].periodicity());//, lev_new[Vars::xvel].nGrowVect());
        std::unique_ptr<iMultiFab> mask_v = OwnerMask(lev_new[Vars::yvel], geom[lev].periodicity());//, lev_new[Vars::yvel].nGrowVect());
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(lev_new[Vars::cons], TileNoZ()); mfi.isValid(); ++mfi ) {
            Box tbxc = mfi.tilebox();
            Box tbxu = mfi.tilebox(IntVect(1,0,0));
            Box tbxv = mfi.tilebox(IntVect(0,1,0));
            Box tbxw = mfi.tilebox(IntVect(0,0,1));

            // Define FABs for holding some of the initial data
            FArrayBox &cons_fab = lev_new[Vars::cons][mfi];
            FArrayBox &xvel_fab = lev_new[Vars::xvel][mfi];
            FArrayBox &yvel_fab = lev_new[Vars::yvel][mfi];
            FArrayBox &zvel_fab = lev_new[Vars::zvel][mfi];
            FArrayBox& z_phys_nd_fab = (*z_phys_nd[lev])[mfi];

            // FABs holding temporary vars on origin and ERF grids, respectively.
            FArrayBox &tmp_src_fab = tmp_src[mfi];
            FArrayBox &tmp_dst_fab = tmp_dst[mfi];

            const Array4<const int>& mask_c_arr = mask_c->const_array(mfi);
            const Array4<const int>& mask_u_arr = mask_u->const_array(mfi);
            const Array4<const int>& mask_v_arr = mask_v->const_array(mfi);

            // Fill state data using origin data (initialization and BC arrays)
            //     x_vel   interpolated from origin levels
            //     y_vel   interpolated from origin levels
            //     z_vel   set to zero
            //     theta   (metgrid_interp_theta) calculate on origin levels then interpolate
            //             (!metgrid_interp_theta) interpolate P and T then calculate on ERF levels
            //     mxrat   convert RH -> Q on origin levels then interpolate
            init_state_from_metgrid(lev, itime, use_moisture, metgrid_interp_theta,
                                    metgrid_debug_quiescent, metgrid_debug_isothermal,
                                    metgrid_debug_dry, metgrid_basic_linear,
                                    metgrid_use_below_sfc, metgrid_use_sfc,
                                    metgrid_retain_sfc, metgrid_proximity,
                                    metgrid_order, metgrid_force_sfc_k, l_rdOcp,
                                    tbxc, tbxu, tbxv, tbxw,
                                    cons_fab, xvel_fab, yvel_fab, zvel_fab,
                                    z_phys_nd_fab,
                                    NC_ght_fab, NC_xvel_fab,
                                    NC_yvel_fab, NC_temp_fab, NC_rhum_fab,
                                    NC_pres_fab,
                                    tmp_src_fab, tmp_dst_fab,
                                    bdy_data_xlo, bdy_data_xhi,
                                    bdy_data_ylo, bdy_data_yhi,
                                    mask_c_arr, mask_u_arr, mask_v_arr);
        } // mfi

        if (itime == 0) {

            // Use map scale factors directly from the met_em files
            Print() << "[init_msfs_from_metgrid] lev = " << lev << ", itime = " << itime << std::endl;
            for ( MFIter mfi(*mapfac[lev][MapFacType::u_x], TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                // Define fabs for holding the initial data
                FArrayBox &msfu_fab = (*mapfac[lev][MapFacType::u_x])[mfi];
                FArrayBox &msfv_fab = (*mapfac[lev][MapFacType::v_x])[mfi];
                FArrayBox &msfm_fab = (*mapfac[lev][MapFacType::m_x])[mfi];

                init_msfs_from_metgrid(metgrid_debug_msf,
                                       msfu_fab, msfv_fab, msfm_fab, flag_msf,
                                       NC_MSFU_fab, NC_MSFV_fab, NC_MSFM_fab);
            } // mf

            Print() << "[init_base_state_from_metgrid] lev = " << lev << ", itime = " << itime << std::endl;

            amrex::Gpu::DeviceScalar<int> d_base_state_column_failed(0);
            int* base_state_column_failed = d_base_state_column_failed.dataPtr();

            //
            // NOTE: The code inside this MFIter is not tile-safe so we must set false for the tiling option
            //
            for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi ) {
                FArrayBox&     p_hse_fab = p_hse[mfi];
                FArrayBox&    pi_hse_fab = pi_hse[mfi];
                FArrayBox&    th_hse_fab = th_hse[mfi];
                FArrayBox&    qv_hse_fab = qv_hse[mfi];
                FArrayBox&     r_hse_fab = r_hse[mfi];
                FArrayBox&      cons_fab = lev_new[Vars::cons][mfi];
                FArrayBox& z_phys_cc_fab = (*z_phys_cc[lev])[mfi];
                FArrayBox& z_phys_nd_fab = (*z_phys_nd[lev])[mfi];

                // Fill base state data using origin data
                //     p_hse     calculate moist hydrostatic pressure
                //     r_hse     calculate moist hydrostatic density
                //     pi_hse    calculate Exner term given pressure
                //     th_hse    calculate potential temperature
                //     qv_hse    calculate qv
                const Box valid_bx = mfi.validbox();
                init_base_state_from_metgrid(use_moisture, metgrid_debug_psfc, l_rdOcp,
                                             geom[lev].Domain(), valid_bx, flag_psfc, cons_fab,
                                             r_hse_fab, p_hse_fab, pi_hse_fab, th_hse_fab,
                                             qv_hse_fab, z_phys_nd_fab, z_phys_cc_fab, NC_psfc_fab,
                                             NC_hgt_fab, base_state_column_failed,
                                             bsp);
            } // mf

            amrex::Gpu::streamSynchronize();
            int base_state_column_failed_host = d_base_state_column_failed.dataValue();
            amrex::ParallelDescriptor::ReduceIntMax(base_state_column_failed_host);
            if (base_state_column_failed_host != 0) {
                Abort("Invalid Metgrid base-state surface pressure or potential temperature "
                      "column at level " +
                      std::to_string(lev) + " in " + nc_init_file[lev][itime]);
            }

        } // itime==0

        if (lev == 0) {
            // NOTE: fabs_for_bcs is defined over the whole domain on each rank.
            //       However, the operations needed to define the data on the ERF
            //       grid are done over MultiFab boxes that are local to the rank.
            //       So when we save the data in fabs_for_bc, only regions owned
            //       by the rank are populated. Use an allreduce sum to make the
            //       complete data set; initialized to 0 above.
            for (int nvar(0); nvar<MetGridBdyEnd; ++nvar) {
                ParallelAllReduce::Sum(bdy_data_xlo[itime][nvar].dataPtr(),
                                       bdy_data_xlo[itime][nvar].size(),
                                       ParallelContext::CommunicatorAll());
                ParallelAllReduce::Sum(bdy_data_xhi[itime][nvar].dataPtr(),
                                       bdy_data_xhi[itime][nvar].size(),
                                       ParallelContext::CommunicatorAll());
                ParallelAllReduce::Sum(bdy_data_ylo[itime][nvar].dataPtr(),
                                       bdy_data_ylo[itime][nvar].size(),
                                       ParallelContext::CommunicatorAll());
                ParallelAllReduce::Sum(bdy_data_yhi[itime][nvar].dataPtr(),
                                       bdy_data_yhi[itime][nvar].size(),
                                       ParallelContext::CommunicatorAll());
            } // nvar

            if (write_erfbdy) {
                WriteERFBdyTimeSlice(erfbdy_file, itime,
                                     bdy_data_xlo[itime], bdy_data_xhi[itime],
                                     bdy_data_ylo[itime], bdy_data_yhi[itime],
                                     nvars_erfbdy);
                Print() << "Wrote erfbdy time slice " << itime << " of " << ntimes-1 << std::endl;

                // Clear this time from memory after writing unless it's one
                // of the first two times, which are needed at initialization.
                if (itime > 1) {
                    bdy_data_xlo[itime].clear();
                    bdy_data_xhi[itime].clear();
                    bdy_data_ylo[itime].clear();
                    bdy_data_yhi[itime].clear();
                }
            }
        } // lev==0

    } // itime

    // SLM's land state, from this level's own met_em file.  ERF's land mask is then real.exe's,
    // so the skin temperature over water is too, at every met_em time
    if (solverChoice.lsm_type == LandSurfaceType::SLM) {
        const metgrid_land::LandState state0 =
            init_lsm_from_metgrid(lev, nc_init_file[lev][0], NC_dateTime[0]);
        set_tsk_from_metgrid_land(lev, state0, NC_dateTime);
    }

    // FillBoundary to populate the internal halo cells
     r_hse.FillBoundary(geom[lev].periodicity());
     p_hse.FillBoundary(geom[lev].periodicity());
    pi_hse.FillBoundary(geom[lev].periodicity());
    th_hse.FillBoundary(geom[lev].periodicity());
    qv_hse.FillBoundary(geom[lev].periodicity());

    // If a preexisting erfbdy file is available, use it for boundary data only
    // after the metgrid path has initialized the interior state and metrics.
    if (lev == 0 && !write_erfbdy) {
        std::string erfbdy_header = erfbdy_file + "/Header";
        if (FileSystem::Exists(erfbdy_header)) {
            Print() << "Loading boundary data from erfbdy file: " << erfbdy_file << std::endl;

            int ntimes_erfbdy;
            Vector<double> bdy_times_erfbdy;
            bdy_time_interval = read_times_from_erfbdy(erfbdy_file, geom[lev].Domain(),
                                                       ntimes_erfbdy, nvars_erfbdy, real_width,
                                                       bdy_times_erfbdy, start_bdy_time, final_bdy_time);

            AMREX_ALWAYS_ASSERT(ntimes_erfbdy >= 2);

            Print() << "erfbdy file has " << ntimes_erfbdy << " times" << std::endl;
            Print() << "start_bdy_time = " << start_bdy_time << std::endl;
            Print() << "final_bdy_time = " << final_bdy_time << std::endl;
            Print() << "bdy_time_interval = " << bdy_time_interval << std::endl;

            bdy_data_xlo.clear();
            bdy_data_xhi.clear();
            bdy_data_ylo.clear();
            bdy_data_yhi.clear();
            bdy_data_xlo.resize(ntimes_erfbdy);
            bdy_data_xhi.resize(ntimes_erfbdy);
            bdy_data_ylo.resize(ntimes_erfbdy);
            bdy_data_yhi.resize(ntimes_erfbdy);

            // Load the first 2 times for initialization; more are loaded as needed later.
            for (int itime = 0; itime < 2; ++itime) {
                read_from_erfbdy(itime, erfbdy_file,
                                 bdy_data_xlo, bdy_data_xhi,
                                 bdy_data_ylo, bdy_data_yhi,
                                 nvars_erfbdy, real_width);
                Print() << "Loaded erfbdy time slice " << itime << std::endl;
            }

            Print() << "Loaded boundaries from erfbdy after metgrid state initialization" << std::endl;
        }
    }

    Print() << "Running with relaxation width: " << real_width << std::endl;
}

/**
 * Helper function to initialize terrain nodal z coordinates given metgrid data.
 *
 * @param terrain_reconstruction Average the metgrid surface heights onto the nodes, or
 *                               reconstruct nodal heights from them (Exact or Lim4)
 * @param geom Geometry at this level
 * @param z_phys_nd MultiFab holding the nodal z coordinates for terrain data we want to fill
 * @param NC_hgt_fab FArrayBox (Fab) holding height data read from the first NetCDF file of metgrid data
 */
void
init_terrain_from_metgrid (NodalTerrainReconstruction terrain_reconstruction,
                           Geometry& geom,
                           MultiFab* z_phys_nd,
                           FArrayBox& NC_hgt_fab)
{
    Print() << "Constructing nodal heights (z_phys_nd)" << std::endl;

    // HGT_M is a single level of surface heights on the (cell-centered) mass grid.
    // BuildFABsFromNetCDFFile shifts the fab to the low corner of the level's
    // domain, so this is the k index at which the heights actually live.
    const Box nc_box = NC_hgt_fab.box();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nc_box.ok() && nc_box.length(2) == 1,
                                     "HGT_M must be a single, non-empty k level");
    const int k_src = nc_box.smallEnd(2);

    // Nodal index of the surface, taken from the level domain rather than from
    // the input fab.  The reconstruction requires its input slab to be indexed
    // at k = 0, so the two must agree; assert that rather than leaving the
    // coupling implicit.
    const int klo = convert(geom.Domain(), IntVect(1,1,1)).smallEnd(2);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(k_src == klo && klo == 0,
                                     "init_terrain_from_metgrid assumes the domain and the "
                                     "metgrid heights both start at k = 0");

    // Slab pinned to k = 0, which is how the reconstruction indexes all of its fabs
    const Box hgt_box = makeSlab(nc_box, 2, 0);

    // NC height array
    const Array4<Real const>& nc_hgt_arr = NC_hgt_fab.const_array();

    if (terrain_reconstruction == NodalTerrainReconstruction::Average) {
        // Average the mass-grid cells that touch each node onto the node,
        // clamping at the domain edges so that a boundary node takes the
        // average of only the cells that exist
        const int ilo = hgt_box.smallEnd(0); const int ihi = hgt_box.bigEnd(0);
        const int jlo = hgt_box.smallEnd(1); const int jhi = hgt_box.bigEnd(1);

        for ( MFIter mfi(*z_phys_nd); mfi.isValid(); ++mfi ) {
            Box gbx = mfi.growntilebox();
            if (klo < gbx.smallEnd(2) || klo > gbx.bigEnd(2)) { continue; }
            const Array4<Real>& z_arr = z_phys_nd->array(mfi);
            ParallelFor(makeSlab(gbx,2,klo), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                int ii = std::max(std::min(i  ,ihi),ilo);
                int im = std::max(std::min(i-1,ihi),ilo);
                int jj = std::max(std::min(j  ,jhi),jlo);
                int jm = std::max(std::min(j-1,jhi),jlo);
                z_arr(i,j,k) = fourth * ( nc_hgt_arr(ii,jj,k_src) + nc_hgt_arr(im,jj,k_src) +
                                          nc_hgt_arr(ii,jm,k_src) + nc_hgt_arr(im,jm,k_src) );
            });
        } // mfi

        // ERF's ground, the four-node average of these nodes, is HGT_M smoothed over the
        // 3 x 3 cells around each cell, while the column's surface pressure is anchored
        // at HGT_M itself.  Report how far apart the two are, as the reconstruction does
        // for the other methods.  HGT_M is global, so every rank gets the same answer.
        ReduceOps<ReduceOpMax> reduce_op;
        ReduceData<Real> reduce_data(reduce_op);
        reduce_op.eval(hgt_box, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int) -> GpuTuple<Real>
        {
            auto node = [=] (int n, int m) {
                int const nn = std::max(std::min(n  ,ihi),ilo);
                int const nm = std::max(std::min(n-1,ihi),ilo);
                int const mm = std::max(std::min(m  ,jhi),jlo);
                int const mo = std::max(std::min(m-1,jhi),jlo);
                return fourth * ( nc_hgt_arr(nn,mm,k_src) + nc_hgt_arr(nm,mm,k_src) +
                                  nc_hgt_arr(nn,mo,k_src) + nc_hgt_arr(nm,mo,k_src) );
            };
            Real const z_sfc = fourth * ( node(i,j) + node(i+1,j) + node(i,j+1) + node(i+1,j+1) );
            return { std::abs(z_sfc - nc_hgt_arr(i,j,k_src)) };
        });
        Print() << "Nodal heights averaged from MetGrid heights: max |avg4(nodal) - HGT_M| = "
                << amrex::get<0>(reduce_data.value(reduce_op))
                << " m; the surface pressure is anchored at HGT_M" << std::endl;
    } else {
        // The reconstruction runs on the host, so stage the (already global)
        // metgrid heights into managed memory for it, mapping the source k index
        // onto the k = 0 slab the solver expects
        FArrayBox z_slice_hgt(hgt_box, 1, The_Managed_Arena());
        const Array4<Real>& z_slice_hgt_arr = z_slice_hgt.array();
        ParallelFor(hgt_box, [=] AMREX_GPU_DEVICE (int i, int j, int /*k*/) noexcept
        {
            z_slice_hgt_arr(i,j,0) = nc_hgt_arr(i,j,k_src);
        });

        // Solve for the nodal heights of the surface
        FArrayBox z_slice_erf = reconstruct_nodal_height_slice(hgt_box, geom, z_slice_hgt,
                                                              klo, "MetGrid heights",
                                                              terrain_reconstruction);

        // Copy back to z_phys, filling the lateral ghost nodes
        fill_nodal_level_from_slice(*z_phys_nd, klo, z_slice_erf);
    } // terrain_reconstruction
}

/**
 * Helper function to initialize state and velocity data read from metgrid data.
 *
 * @param lev int
 * @param itime int
 * @param use_moisture bool True if solverChoice.moisture_type != MoistureType::None
 * @param metgrid_interp_theta bool calculate theta on origin levels, then interpolate
 * @param metgrid_debug_quiescent bool overwrite u and v with zero
 * @param metgrid_debug_isothermal bool overwrite theta with Real(300.0)
 * @param metgrid_debug_dry bool overwrite qv with zero
 * @param metgrid_basic_linear bool linear interpolation without quality control
 * @param metgrid_use_below_sfc bool quality control includes points below the surface
 * @param metgrid_use_sfc bool quality control includes the point at the surface
 * @param metgrid_retain_sfc bool set the lowest level of interpolated field to the surface value
 * @param metgrid_proximity Real pressure difference for quality control pruning
 * @param metgrid_order int interpolation order
 * @param metgrid_force_sfc_k int lower levels pruned by quality control
 * @param l_rdOcp Real constant specifying Rhydberg constant ($R_d$) divided by specific heat at constant pressure ($c_p$)
 * @param tbxc Cell-centered box to initialize
 * @param tbxu x-face box to initialize
 * @param tbxv y-face box to initialize
 * @param tbxw z-face box to initialize
 * @param state_fab FArrayBox holding the state data to initialize
 * @param x_vel_fab FArrayBox holding the x-velocity data to initialize
 * @param y_vel_fab FArrayBox holding the y-velocity data to initialize
 * @param z_vel_fab FArrayBox holding the z-velocity data to initialize
 * @param z_phys_nd_fab FArrayBox holding nodal z coordinate data for terrain
 * @param NC_ght_fab  FArrayBox object holding metgrid data for height of cell centers
 * @param NC_xvel_fab FArrayBox object holding metgrid data for x-velocity
 * @param NC_yvel_fab FArrayBox object holding metgrid data for y-velocity
 * @param NC_temp_fab FArrayBox object holding metgrid data for temperature
 * @param NC_rhum_fab FArrayBox object holding metgrid data for relative humidity
 * @param NC_pres_fab FArrayBox object holding metgrid data for pressure
 * @param tmp_src_fab Scratch FArrayBox holding source metgrid variables
 * @param tmp_dst_fab Scratch FArrayBox holding interpolated destination variables
 * @param fabs_for_bcs_xlo Boundary-data FABs for the low-x face
 * @param fabs_for_bcs_xhi Boundary-data FABs for the high-x face
 * @param fabs_for_bcs_ylo Boundary-data FABs for the low-y face
 * @param fabs_for_bcs_yhi Boundary-data FABs for the high-y face
 * @param mask_c_arr Cell-centered land mask data
 * @param mask_u_arr x-face land mask data
 * @param mask_v_arr y-face land mask data
 */
void
init_state_from_metgrid (const int  lev,
                         const int  itime,
                         const bool use_moisture,
                         const bool metgrid_interp_theta,
                         const bool metgrid_debug_quiescent,
                         const bool metgrid_debug_isothermal,
                         const bool metgrid_debug_dry,
                         const bool metgrid_basic_linear,
                         const bool metgrid_use_below_sfc,
                         const bool metgrid_use_sfc,
                         const bool metgrid_retain_sfc,
                         const Real metgrid_proximity,
                         const int  metgrid_order,
                         const int  metgrid_force_sfc_k,
                         const Real l_rdOcp,
                         Box& tbxc,
                         Box& tbxu,
                         Box& tbxv,
                         Box& tbxw,
                         FArrayBox& state_fab,
                         FArrayBox& x_vel_fab,
                         FArrayBox& y_vel_fab,
                         FArrayBox& z_vel_fab,
                         FArrayBox& z_phys_nd_fab,
                         const FArrayBox& NC_ght_fab,
                         const FArrayBox& NC_xvel_fab,
                         const FArrayBox& NC_yvel_fab,
                         const FArrayBox& NC_temp_fab,
                         const FArrayBox& NC_rhum_fab,
                         const FArrayBox& NC_pres_fab,
                         FArrayBox& tmp_src_fab,
                         FArrayBox& tmp_dst_fab,
                         Vector<Vector<FArrayBox>>& fabs_for_bcs_xlo,
                         Vector<Vector<FArrayBox>>& fabs_for_bcs_xhi,
                         Vector<Vector<FArrayBox>>& fabs_for_bcs_ylo,
                         Vector<Vector<FArrayBox>>& fabs_for_bcs_yhi,
                         const Array4<const int>& mask_c_arr,
                         const Array4<const int>& mask_u_arr,
                         const Array4<const int>& mask_v_arr)
{
    bool metgrid_exp_interp = false; // interpolate w.r.t. exp(z) for non-pressure variables.

    // Staging FABs for velocities. Interpolated velocities will be saved to these,
    // then copied into the initialization and boundaries as necessary.
    FArrayBox u_staging(x_vel_fab.box(), 1, The_Async_Arena());
    FArrayBox v_staging(y_vel_fab.box(), 1, The_Async_Arena());

    // ********************************************************
    // U
    // ********************************************************
    {
#ifndef AMREX_USE_GPU
    Print() << "[init_state_from_metgrid] vertical interpolation of u-velocity, lev = " << lev << ", itime = " << itime << std::endl;
#endif
    Box bx2d = NC_xvel_fab.box() & tbxu;
    bx2d.setRange(2,0);
    auto const orig_data = NC_xvel_fab.const_array();
    auto const orig_z    = NC_ght_fab.const_array();
    auto       new_data  = u_staging.array();
    auto const new_z     = z_phys_nd_fab.const_array();
    int kmax = ubound(tbxu).z;
    int src_indx = 0;
    int tmp_indx = 0;
    int dst_indx = 0;

    ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        if (metgrid_debug_quiescent) { // Debugging option to run quiescent.
            for (int k(0); k<=kmax; k++) {
                new_data(i,j,k,tmp_indx) = zero;
            }
        } else if (metgrid_basic_linear) { // Linear interpolation with no quality control.
            for (int k(0); k<=kmax; k++) {
                Real Interp_Val = interpolate_column_metgrid_linear(i,j,k,'X',src_indx,orig_z,orig_data,new_z);
                new_data(i,j,k,tmp_indx) = Interp_Val;
            }
        } else { // Vertical interpolation and quality control similar to that from WRF.
            interpolate_column_metgrid(metgrid_use_below_sfc, metgrid_use_sfc, metgrid_exp_interp,
                                       metgrid_retain_sfc, metgrid_proximity, metgrid_order,
                                       metgrid_force_sfc_k, i, j, kmax, src_indx, tmp_indx,
                                       'U', 'X', orig_z, orig_data, new_z, new_data);
        }
    });

    if (itime == 0) { // Copy results for initialization.
        auto       dst = x_vel_fab.array();
        auto const tmp = u_staging.const_array();
        ParallelFor(tbxu, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            dst(i,j,k,dst_indx) = tmp(i,j,k,tmp_indx);
        });
    }
    }


    // ********************************************************
    // V
    // ********************************************************
    {
#ifndef AMREX_USE_GPU
    Print() << "[init_state_from_metgrid] vertical interpolation of v-velocity, lev = " << lev << ", itime = " << itime << std::endl;
#endif
    Box bx2d = NC_yvel_fab.box() & tbxv;
    bx2d.setRange(2,0);
    auto const orig_data = NC_yvel_fab.const_array();
    auto const orig_z    = NC_ght_fab.const_array();
    auto       new_data  = v_staging.array();
    auto const new_z     = z_phys_nd_fab.const_array();
    int kmax = ubound(tbxv).z;
    int src_indx = 0;
    int tmp_indx = 0;
    int dst_indx = 0;

    ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        if (metgrid_debug_quiescent) { // Debugging option to run quiescent.
            for (int k(0); k<=kmax; k++) {
                new_data(i,j,k,tmp_indx) = zero;
            }
        } else if (metgrid_basic_linear) { // Linear interpolation with no quality control.
            for (int k(0); k<=kmax; k++) {
                Real Interp_Val = interpolate_column_metgrid_linear(i,j,k,'Y',src_indx,orig_z,orig_data,new_z);
                new_data(i,j,k,tmp_indx) = Interp_Val;
            }
        } else {
            interpolate_column_metgrid(metgrid_use_below_sfc, metgrid_use_sfc, metgrid_exp_interp,
                                       metgrid_retain_sfc, metgrid_proximity, metgrid_order,
                                       metgrid_force_sfc_k, i, j, kmax, src_indx, tmp_indx,
                                       'V', 'Y', orig_z, orig_data, new_z, new_data);
        }
    });

    if (itime == 0) { // Copy results for initialization.
        auto       dst = y_vel_fab.array();
        auto const tmp = v_staging.const_array();
        ParallelFor(tbxv, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            dst(i,j,k,dst_indx) = tmp(i,j,k,tmp_indx);
        });
    }
    }


    // ********************************************************
    // W
    // ********************************************************
    if (itime == 0) { // update at initialization
        z_vel_fab.template setVal<RunOn::Device>(0, tbxw, 0, z_vel_fab.nComp());
    }


    // ********************************************************
    // Initialize all state_fab variables to zero
    // ********************************************************
    if (itime == 0) { // update at initialization
        state_fab.template setVal<RunOn::Device>(0, tbxc, 0, state_fab.nComp());
    }


    // ********************************************************
    // theta
    // ********************************************************
    if (metgrid_interp_theta) {
        // Calculate potential temperature on the origin model vertical levels
        // then interpolate that onto the ERF vertical levels.

        { // calculate potential temperature.
            // Every origin level, not just the first nz: limit to the tile in x and y only
            Box bx = tbxc;
            bx.setRange(2, NC_temp_fab.box().smallEnd(2), NC_temp_fab.box().length(2));
            bx &= NC_temp_fab.box();
            auto const temp  = NC_temp_fab.const_array();
            auto const pres  = NC_pres_fab.const_array();
            auto       tmp_src_arr = tmp_src_fab.array();
            int src_indx = MetGridTmpSrcVars::Theta;

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                tmp_src_arr(i,j,k,src_indx) = getThgivenTandP(temp(i,j,k),pres(i,j,k),l_rdOcp);
            });
        }

        { // vertical interpolation of potential temperature.
#ifndef AMREX_USE_GPU
        Print() << "[init_state_from_metgrid] vertical interpolation of potential temperature, lev = " << lev << ", itime = " << itime << std::endl;
#endif
        Box bx2d = NC_temp_fab.box() & tbxc;
        bx2d.setRange(2,0);
        auto const orig_data = tmp_src_fab.const_array();
        auto const orig_z    = NC_ght_fab.const_array();
        auto       new_data  = tmp_dst_fab.array();
        auto const new_z     = z_phys_nd_fab.const_array();
        int kmax = amrex::ubound(tbxc).z;
        int src_indx = MetGridTmpSrcVars::Theta;
        int tmp_indx = MetGridTmpDstVars::Theta;
        int dst_indx = RhoTheta_comp;

        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (metgrid_debug_isothermal) { // Debugging option to run isothermal.
                for (int k(0); k<=kmax; k++) {
                    new_data(i,j,k,tmp_indx) = Real(300.0);
                }
            } else if (metgrid_basic_linear) { // Linear interpolation with no quality control.
                for (int k(0); k<=kmax; k++) {
                    Real Interp_Val = interpolate_column_metgrid_linear(i,j,k,'M',src_indx,orig_z,orig_data,new_z);
                    new_data(i,j,k,tmp_indx) = Interp_Val;
                }
            } else { // Vertical interpolation and quality control similar to that from WRF.
                interpolate_column_metgrid(metgrid_use_below_sfc, metgrid_use_sfc, metgrid_exp_interp,
                                           metgrid_retain_sfc, metgrid_proximity, metgrid_order,
                                           metgrid_force_sfc_k, i, j, kmax, src_indx, tmp_indx,
                                           'T', 'M', orig_z, orig_data, new_z, new_data);
            }
        });

        if (itime == 0) { // Copy results for initialization.
            auto       dst = state_fab.array();
            auto const tmp = tmp_dst_fab.const_array();
            ParallelFor(tbxc, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                dst(i,j,k,dst_indx) = tmp(i,j,k,tmp_indx);
            });
        }
        }

    } else { // metgrid_interp_theta == false

        { // vertical interpolation of pressure.
#ifndef AMREX_USE_GPU
        Print() << "[init_state_from_metgrid] vertical interpolation of pressure, lev = " << lev << ", itime = " << itime << std::endl;
#endif
        Box bx2d = tmp_dst_fab.box() & tbxc;
        bx2d.setRange(2,0);
        auto const orig_data = NC_pres_fab.const_array();
        auto const orig_z    = NC_ght_fab.const_array();
        auto       new_data  = tmp_dst_fab.array();
        auto const new_z     = z_phys_nd_fab.const_array();
        int kmax = ubound(tbxc).z;
        int src_indx = 0;
        int tmp_indx = MetGridTmpDstVars::P;

        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (metgrid_basic_linear) { // Linear interpolation with no quality control.
                for (int k(0); k<=kmax; k++) {
                    Real Interp_Val = interpolate_column_metgrid_linear(i,j,k,'M',src_indx,orig_z,orig_data,new_z);
                    new_data(i,j,k,tmp_indx) = Interp_Val;
                }
            } else { // Vertical interpolation and quality control similar to that from WRF.
                // Interpolate pressure not w.r.t. z but rather p_0*exp(-CONST_GRAV*z/(t_0*R_d)).
                // This is akin to interpolating in pressure-space assuming a baroclinic atmosphere.
                interpolate_column_metgrid(metgrid_use_below_sfc, metgrid_use_sfc, true,
                                           metgrid_retain_sfc, metgrid_proximity, metgrid_order,
                                           metgrid_force_sfc_k, i, j, kmax, src_indx, tmp_indx,
                                           'T', 'M', orig_z, orig_data, new_z, new_data);
            }
        });
        }

        { // vertical interpolation of temperature.
#ifndef AMREX_USE_GPU
        Print() << "[init_state_from_metgrid] vertical interpolation of temperature, lev = " << lev << ", itime = " << itime << std::endl;
#endif
        Box bx2d = tmp_dst_fab.box() & tbxc;
        bx2d.setRange(2,0);
        auto const orig_data = NC_temp_fab.const_array();
        auto const orig_z    = NC_ght_fab.const_array();
        auto       new_data  = tmp_dst_fab.array();
        auto const new_z     = z_phys_nd_fab.const_array();
        int kmax = ubound(tbxc).z;
        int src_indx = 0;
        int tmp_indx = MetGridTmpDstVars::T;

        ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (metgrid_basic_linear) { // Linear interpolation with no quality control.
                for (int k(0); k<=kmax; k++) {
                    Real Interp_Val = interpolate_column_metgrid_linear(i,j,k,'M',src_indx,orig_z,orig_data,new_z);
                    new_data(i,j,k,tmp_indx) = Interp_Val;
                }
            } else { // Vertical interpolation and quality control similar to that from WRF.
                // According to WRF's code comments, "It is better to
                // interpolate temperature and potential temperature
                // in LOG(p), regardless of requested default."
                interpolate_column_metgrid(metgrid_use_below_sfc, metgrid_use_sfc, false,
                                           metgrid_retain_sfc, metgrid_proximity, metgrid_order,
                                           metgrid_force_sfc_k, i, j, kmax, src_indx, tmp_indx,
                                           'T', 'M', orig_z, orig_data, new_z, new_data);
            }
        });
        }

        { // calculate potential temperature on the ERF vertical levels.
        auto const tmp_dst_arr = tmp_dst_fab.array();
        auto       new_data = tmp_dst_fab.array();
        int T_indx = MetGridTmpDstVars::T;
        int P_indx = MetGridTmpDstVars::P;
        int tmp_indx = MetGridTmpDstVars::Theta;
        int dst_indx = RhoTheta_comp;

        ParallelFor(tbxc, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real Calc_Val = getThgivenTandP(tmp_dst_arr(i,j,k,T_indx),tmp_dst_arr(i,j,k,P_indx),l_rdOcp);
            if (metgrid_debug_isothermal) Calc_Val = Real(300.0); // Debugging option to run isothermal.
            new_data(i,j,k,tmp_indx) = Calc_Val;
        });

        if (itime == 0) { // Copy results for initialization.
            auto       dst = state_fab.array();
            auto const tmp = tmp_dst_fab.const_array();
            ParallelFor(tbxc, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                dst(i,j,k,dst_indx) = tmp(i,j,k,tmp_indx);
            });
        }
        }

    } // metgrid_interp_theta

    if (use_moisture) {
        // ********************************************************
        // specific humidity / relative humidity / mixing ratio
        // ********************************************************
        // TODO: we will need to check what input data we have for moisture
        // and then, if necessary, compute mixing ratio. For now, we will
        // focus on the case where we have relative humidity. Alternate cases
        // could be specific humidity or a mixing ratio.
        //
        { // calculate vapor mixing ratio from relative humidity.
            // Every origin level, not just the first nz: limit to the tile in x and y only
            Box bx = tbxc;
            bx.setRange(2, NC_temp_fab.box().smallEnd(2), NC_temp_fab.box().length(2));
            bx &= NC_temp_fab.box();
            auto const rhum  = NC_rhum_fab.const_array();
            auto const temp  = NC_temp_fab.const_array();
            auto const pres  = NC_pres_fab.const_array();
            auto    tmp_src_arr = tmp_src_fab.array();
            int src_indx = MetGridTmpSrcVars::QV;

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                rh_to_mxrat(i, j, k, rhum, temp, pres, src_indx, tmp_src_arr);
            });
        }

        { // vertical interpolation of vapor mixing ratio.
#ifndef AMREX_USE_GPU
            Print() << "[init_state_from_metgrid] vertical interpolation of vapor mixing ratio, lev = " << lev << ", itime = " << itime << std::endl;
#endif
            Box bx2d = NC_temp_fab.box() & tbxc;
            bx2d.setRange(2,0);
            auto const orig_data = tmp_src_fab.const_array();
            auto const orig_z    = NC_ght_fab.const_array();
            auto       new_data  = tmp_dst_fab.array();
            auto const new_z     = z_phys_nd_fab.const_array();
            int kmax = ubound(tbxc).z;
            int src_indx = MetGridTmpSrcVars::QV;
            int tmp_indx = MetGridTmpDstVars::QV;
            int dst_indx = RhoQ1_comp;

            ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (metgrid_debug_dry) { // Debugging option to run dry.
                    for (int k(0); k<=kmax; k++) {
                        new_data(i,j,k,tmp_indx)   = zero;
                    }
                } else if (metgrid_basic_linear) { // Linear interpolation with no quality control.
                    for (int k(0); k<=kmax; k++) {
                        Real Interp_Val  = interpolate_column_metgrid_linear(i,j,k,'M',src_indx,orig_z,orig_data,new_z);
                        new_data(i,j,k,tmp_indx)   = Interp_Val;
                    }
                } else { // Vertical interpolation and quality control similar to that from WRF.
                    interpolate_column_metgrid(metgrid_use_below_sfc, metgrid_use_sfc, metgrid_exp_interp,
                                               metgrid_retain_sfc, metgrid_proximity, metgrid_order,
                                               metgrid_force_sfc_k, i, j, kmax, src_indx, tmp_indx,
                                               'Q', 'M', orig_z, orig_data, new_z, new_data);
                }
            });

            if (itime == 0) { // Copy results for initialization.
                auto       dst = state_fab.array();
                auto const tmp = tmp_dst_fab.const_array();
                ParallelFor(tbxc, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    dst(i,j,k,dst_indx) = tmp(i,j,k,tmp_indx);
                });
            }
        }
    } // use_moisture

    if (lev == 0) { // Store boundary data if on level 0.

        { // U
            Box bx2d = NC_xvel_fab.box() & tbxu;
            bx2d.setRange(2,0);
            auto new_data = u_staging.const_array();
            Box bx_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::U].box();
            Box bx_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::U].box();
            Box bx_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::U].box();
            Box bx_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::U].box();
            auto bc_data_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::U].array();
            auto bc_data_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::U].array();
            auto bc_data_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::U].array();
            auto bc_data_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::U].array();
            int kmax = ubound(tbxu).z;
            ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                for (int k(0); k<=kmax; k++) {
                    if (mask_u_arr(i,j,k) && bx_xlo.contains(i,j,k)) bc_data_xlo(i,j,k,0) = new_data(i,j,k,0);
                    if (mask_u_arr(i,j,k) && bx_xhi.contains(i,j,k)) bc_data_xhi(i,j,k,0) = new_data(i,j,k,0);
                    if (mask_u_arr(i,j,k) && bx_ylo.contains(i,j,k)) bc_data_ylo(i,j,k,0) = new_data(i,j,k,0);
                    if (mask_u_arr(i,j,k) && bx_yhi.contains(i,j,k)) bc_data_yhi(i,j,k,0) = new_data(i,j,k,0);
                }
            });
        } // U

        { // V
            Box bx2d = NC_yvel_fab.box() & tbxv;
            bx2d.setRange(2,0);
            auto new_data = v_staging.const_array();
            Box bx_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::V].box();
            Box bx_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::V].box();
            Box bx_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::V].box();
            Box bx_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::V].box();
            auto bc_data_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::V].array();
            auto bc_data_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::V].array();
            auto bc_data_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::V].array();
            auto bc_data_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::V].array();
            int kmax = ubound(tbxv).z;
            ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                for (int k(0); k<=kmax; k++) {
                    if (mask_v_arr(i,j,k) && bx_xlo.contains(i,j,k)) bc_data_xlo(i,j,k,0) = new_data(i,j,k,0);
                    if (mask_v_arr(i,j,k) && bx_xhi.contains(i,j,k)) bc_data_xhi(i,j,k,0) = new_data(i,j,k,0);
                    if (mask_v_arr(i,j,k) && bx_ylo.contains(i,j,k)) bc_data_ylo(i,j,k,0) = new_data(i,j,k,0);
                    if (mask_v_arr(i,j,k) && bx_yhi.contains(i,j,k)) bc_data_yhi(i,j,k,0) = new_data(i,j,k,0);
                }
            });
        } // V

        { // theta
            Box bx2d = NC_temp_fab.box() & tbxc;
            bx2d.setRange(2,0);
            auto new_data = tmp_dst_fab.const_array();
            Box bx_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::T].box();
            Box bx_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::T].box();
            Box bx_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::T].box();
            Box bx_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::T].box();
            auto bc_data_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::T].array();
            auto bc_data_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::T].array();
            auto bc_data_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::T].array();
            auto bc_data_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::T].array();
            int kmax = amrex::ubound(tbxc).z;
            ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                for (int k(0); k<=kmax; k++) {
                    if (mask_c_arr(i,j,k) && bx_xlo.contains(i,j,k)) bc_data_xlo(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::Theta);
                    if (mask_c_arr(i,j,k) && bx_xhi.contains(i,j,k)) bc_data_xhi(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::Theta);
                    if (mask_c_arr(i,j,k) && bx_ylo.contains(i,j,k)) bc_data_ylo(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::Theta);
                    if (mask_c_arr(i,j,k) && bx_yhi.contains(i,j,k)) bc_data_yhi(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::Theta);
                }
            });
        } // theta

        if (use_moisture) {
            Box bx2d = NC_temp_fab.box() & tbxc;
            bx2d.setRange(2,0);
            auto       new_data  = tmp_dst_fab.const_array();
            Box bx_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::QV].box();
            Box bx_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::QV].box();
            Box bx_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::QV].box();
            Box bx_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::QV].box();
            auto bc_data_xlo = fabs_for_bcs_xlo[itime][MetGridBdyVars::QV].array();
            auto bc_data_xhi = fabs_for_bcs_xhi[itime][MetGridBdyVars::QV].array();
            auto bc_data_ylo = fabs_for_bcs_ylo[itime][MetGridBdyVars::QV].array();
            auto bc_data_yhi = fabs_for_bcs_yhi[itime][MetGridBdyVars::QV].array();
            int kmax = ubound(tbxc).z;
            ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                for (int k(0); k<=kmax; k++) {
                    if (mask_c_arr(i,j,k) && bx_xlo.contains(i,j,k)) bc_data_xlo(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::QV);
                    if (mask_c_arr(i,j,k) && bx_xhi.contains(i,j,k)) bc_data_xhi(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::QV);
                    if (mask_c_arr(i,j,k) && bx_ylo.contains(i,j,k)) bc_data_ylo(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::QV);
                    if (mask_c_arr(i,j,k) && bx_yhi.contains(i,j,k)) bc_data_yhi(i,j,k,0) = new_data(i,j,k,MetGridTmpDstVars::QV);
                }
            });
        } // use_moisture

    } // lev==0
}


/**
 * Helper function for initializing hydrostatic base state data from metgrid data
 *
 * @param use_moisture bool True if solverChoice.moisture_type != MoistureType::None
 * @param metgrid_debug_psfc bool use 10**5 Pa as surface pressure when True
 * @param l_rdOcp Real constant specifying Rhydberg constant ($R_d$) divided by specific heat at constant pressure ($c_p$)
 * @param domain Box specifying the index space of the entire domain at this level
 * @param valid_bx Box specifying the index space we are to initialize
 * @param flag_psfc Int 1 if surface pressure is in metgrid data, 0 otherwise
 * @param state_fab FArrayBox object holding the state data to initialize
 * @param r_hse_fab FArrayBox object holding the hydrostatic base state density we are initializing
 * @param p_hse_fab FArrayBox object holding the hydrostatic base state pressure we are initializing
 * @param pi_hse_fab FArrayBox object holding the hydrostatic base Exner pressure we are initializing
 * @param th_hse_fab FArrayBox object holding the base state potential temperature we are initializing
 * @param qv_hse_fab FArrayBox object holding the base state qv we are initializing
 * @param z_phys_nd_fab FArrayBox object holding node-centered z heights for terrain
 * @param z_phys_cc_fab FArrayBox object holding cell center z heights for terrain
 * @param NC_psfc_fab FArrayBox object holding metgrid data for surface pressure
 * @param NC_hgt_fab FArrayBox object holding the metgrid surface heights (HGT_M)
 * @param bsp WRF base state parameters and the layer interfaces derived from them
 */
void
init_base_state_from_metgrid (const bool use_moisture,
                              const bool metgrid_debug_psfc,
                              const Real l_rdOcp,
                              const Box& domain,
                              const Box& valid_bx,
                              const int& flag_psfc,
                              FArrayBox& state_fab,
                              FArrayBox& r_hse_fab,
                              FArrayBox& p_hse_fab,
                              FArrayBox& pi_hse_fab,
                              FArrayBox& th_hse_fab,
                              FArrayBox& qv_hse_fab,
                              FArrayBox& z_phys_nd_fab,
                              FArrayBox& z_phys_cc_fab,
                              const FArrayBox& NC_psfc_fab,
                              const FArrayBox& NC_hgt_fab,
                              int* base_state_column_failed,
                              const BaseStateParams& bsp)
{
    // Base state parameters and the layer interfaces derived from them. These are
    // set once by the caller; see BaseStateParams for the profile they define.
    const Real T00       = bsp.T00;
    const Real P00       = bsp.P00;
    const Real TLP       = bsp.TLP;
    const Real TISO      = bsp.TISO;
    const Real TLP_STRAT = bsp.TLP_STRAT;
    const Real P_STRAT   = bsp.P_STRAT;
    const Real P_iso     = bsp.P_iso;
    const Real z_iso     = bsp.z_iso;
    const Real z_strat   = bsp.z_strat;
    const bool use_strat = bsp.use_strat;

    //***********************************************************************************
    // Set the base state columns
    //***********************************************************************************
    {
        const Array4<Real>& r_hse_arr  = r_hse_fab.array();
        const Array4<Real>& p_hse_arr  = p_hse_fab.array();
        const Array4<Real>& pi_hse_arr = pi_hse_fab.array();
        const Array4<Real>& th_hse_arr = th_hse_fab.array();
        const Array4<Real>& qv_hse_arr = qv_hse_fab.array();
        auto const z_cc_arr = z_phys_cc_fab.const_array();

        ParallelFor(valid_bx, [=,zero_d=zero,RdoCp_d=l_rdOcp]
                    AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Analytical inversion with true CC heights, branching on the layer
            Real Pd, Td;
            const Real z = z_cc_arr(i,j,k);
            if (z <= z_iso) {
                // Troposphere: z = -(R_d/g) * (T00*x + TLP*x^2/2), x = ln(p/P00)
                const Real ToA  = T00 / TLP;
                const Real disc = amrex::max(ToA*ToA - two*CONST_GRAV*z/(TLP*R_d), zero_d);
                Pd = P00 * std::exp(-ToA + std::sqrt(disc));
                Td = T00 + TLP * std::log(Pd/P00);
            }
            else if (!use_strat || z <= z_strat) {
                // Isothermal layer: exponential decay with scale height R_d*TISO/g
                Pd = P_iso * std::exp(-CONST_GRAV*(z - z_iso)/(R_d*TISO));
                Td = TISO;
            }
            else {
                // Upper stratosphere. Same quadratic as the troposphere with
                // (TISO, TLP_STRAT, P_STRAT, z_strat) in place of (T00, TLP, P00, 0).
                // NOTE: TLP_STRAT is negative, so the root must NOT be folded as
                // sqrt(X)/TLP_STRAT -> sqrt(X/TLP_STRAT^2); that drops the sign.
                const Real disc = amrex::max(TISO*TISO
                                             - two*TLP_STRAT*CONST_GRAV*(z - z_strat)/R_d, zero_d);
                Pd = P_STRAT * std::exp((-TISO + std::sqrt(disc))/TLP_STRAT);
                Td = TISO + TLP_STRAT * std::log(Pd/P_STRAT);
            }

            // Fill HSE arrays for balancing
             p_hse_arr(i,j,k) = Pd;
            th_hse_arr(i,j,k) = getThgivenTandP(Td, Pd, RdoCp_d);
            qv_hse_arr(i,j,k) = zero;
             r_hse_arr(i,j,k) = getRhogivenThetaPress(th_hse_arr(i,j,k), Pd, RdoCp_d);
            pi_hse_arr(i,j,k) = getExnergivenP(Pd, RdoCp_d);
        });
    }

    // NOTE: FOEXTRAP is utilized on the validbox but
    //       the FillBoundary call will populate the
    //       internal ghost cells and we are left with
    //       zero gradient at the domain boundaries.

    // Create halo boxes to populate the ghost cells of hse quantities
    Box gvbx_xlo(valid_bx); Box gvbx_xhi(valid_bx);
    Box gvbx_ylo(valid_bx); Box gvbx_yhi(valid_bx);
    Box gvbx_zlo(valid_bx); Box gvbx_zhi(valid_bx);
    gvbx_xlo.grow(IntVect(1,1,0)); gvbx_xhi.grow(IntVect(1,1,0));
    gvbx_ylo.grow(IntVect(1,1,0)); gvbx_yhi.grow(IntVect(1,1,0));
    gvbx_zlo.grow(1); gvbx_zhi.grow(1);
    gvbx_xlo.makeSlab(0,gvbx_xlo.smallEnd(0)); gvbx_xhi.makeSlab(0,gvbx_xhi.bigEnd(0));
    gvbx_ylo.makeSlab(1,gvbx_ylo.smallEnd(1)); gvbx_yhi.makeSlab(1,gvbx_yhi.bigEnd(1));
    gvbx_zlo.makeSlab(2,gvbx_zlo.smallEnd(2)); gvbx_zhi.makeSlab(2,gvbx_zhi.bigEnd(2));

    // Expose for GPU
    Real grav = CONST_GRAV;

    //***********************************************************************************
    // Integrate to ensure HSE
    //***********************************************************************************
    {
        Box valid_bx2d = valid_bx;
        valid_bx2d.setRange(2,0);

        // Expose for copy to GPU
        int khi = ubound(valid_bx).z;
        int klo = lbound(valid_bx).z;

        // Each column is seeded from the analytic profile at klo and integrated
        // upward from there, which is only correct if klo is the bottom of the
        // domain. Boxes that do not span the domain in z (amr.max_grid_size_z
        // less than n_cell in z) would each re-seed and integrate independently.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE((klo == lbound(domain).z) && (khi == ubound(domain).z),
                                         "init_base_state_from_metgrid requires boxes that span "
                                         "the entire domain in the vertical direction");

        const Array4<Real>& r_hse_arr  = r_hse_fab.array();
        const Array4<Real>& p_hse_arr  = p_hse_fab.array();
        const Array4<Real>& pi_hse_arr = pi_hse_fab.array();
        const Array4<Real>& th_hse_arr = th_hse_fab.array();
        const Array4<Real>& qv_hse_arr = qv_hse_fab.array();
        auto const z_cc_arr = z_phys_cc_fab.const_array();

        ParallelFor(valid_bx2d, [=,RdoCp_d=l_rdOcp]
                    AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            // Integrate from surface to domain top
            Real T_hi;
            Real z_lo, z_hi;
            Real R_lo, R_hi;
            Real Th_lo, Th_hi;
            Real P_lo, P_hi;
            Real rho_tot_hi, rho_tot_lo;

            Real dz, F, C;

            Real qv_lo = zero;
            Real qv_hi = zero;

            z_lo =  z_cc_arr(i,j,klo);
            P_lo = p_hse_arr(i,j,klo);

            for (int k(klo+1); k<=khi; ++k) {
                // Vertical grid spacing
                z_hi = z_cc_arr(i,j,k);
                dz   = z_hi - z_lo;

                // Establish known constant
                Th_lo = th_hse_arr(i,j,k-1);
                R_lo  = getRhogivenThetaPress(Th_lo, P_lo, RdoCp_d, qv_lo);
                rho_tot_lo = R_lo;
                C  = -P_lo + myhalf*rho_tot_lo*grav*dz;

                // Initial guess and residual
                P_hi  =  p_hse_arr(i,j,k);
                Th_hi = th_hse_arr(i,j,k);
                T_hi  = getTgivenPandTh(P_hi, Th_hi, RdoCp_d);
                R_hi  = getRhogivenThetaPress(Th_hi, P_hi, RdoCp_d, qv_hi);
                rho_tot_hi = R_hi;
                F = P_hi + myhalf*rho_tot_hi*grav*dz + C;

                // Do iterations
                bool maintain_Th = true;
                HSEutils::Newton_Raphson_hse(RdoCp_d, dz,
                                             grav, C, Th_hi, T_hi,
                                             qv_hi, qv_hi,
                                             P_hi, R_hi, F, maintain_Th);

                // Assign data
                r_hse_arr(i,j,k) = R_hi;
                p_hse_arr(i,j,k) = P_hi;
                pi_hse_arr(i,j,k) = getExnergivenP(P_hi, RdoCp_d);

                P_lo = P_hi;
                z_lo = z_hi;
            }
        });

        // FOEXTRAP hse arrays to fill ghost cells. FillBoundary is
        // called later and will overwrite ghost cell values in the
        // interior of the domain, but the FOEXTRAP values will
        // remain along the lateral domain boundaries.
        ParallelFor(gvbx_xlo, gvbx_xhi,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int jj = max(j ,valid_bx.smallEnd(1));
                jj = min(jj,valid_bx.bigEnd(1));
            r_hse_arr(i,j,k) =  r_hse_arr(i+1,jj,k);
            p_hse_arr(i,j,k) =  p_hse_arr(i+1,jj,k);
            pi_hse_arr(i,j,k) = pi_hse_arr(i+1,jj,k);
            th_hse_arr(i,j,k) = th_hse_arr(i+1,jj,k);
            qv_hse_arr(i,j,k) = qv_hse_arr(i+1,jj,k);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int jj = max(j ,valid_bx.smallEnd(1));
                jj = min(jj,valid_bx.bigEnd(1));
             r_hse_arr(i,j,k) =  r_hse_arr(i-1,jj,k);
             p_hse_arr(i,j,k) =  p_hse_arr(i-1,jj,k);
            pi_hse_arr(i,j,k) = pi_hse_arr(i-1,jj,k);
            th_hse_arr(i,j,k) = th_hse_arr(i-1,jj,k);
            qv_hse_arr(i,j,k) = qv_hse_arr(i-1,jj,k);
        });
        ParallelFor(gvbx_ylo, gvbx_yhi,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            r_hse_arr(i,j,k) =  r_hse_arr(i,j+1,k);
            p_hse_arr(i,j,k) =  p_hse_arr(i,j+1,k);
            pi_hse_arr(i,j,k) = pi_hse_arr(i,j+1,k);
            th_hse_arr(i,j,k) = th_hse_arr(i,j+1,k);
            qv_hse_arr(i,j,k) = qv_hse_arr(i,j+1,k);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            r_hse_arr(i,j,k) =  r_hse_arr(i,j-1,k);
            p_hse_arr(i,j,k) =  p_hse_arr(i,j-1,k);
            pi_hse_arr(i,j,k) = pi_hse_arr(i,j-1,k);
            th_hse_arr(i,j,k) = th_hse_arr(i,j-1,k);
            qv_hse_arr(i,j,k) = qv_hse_arr(i,j-1,k);
        });
        ParallelFor(gvbx_zlo, gvbx_zhi,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            r_hse_arr(i,j,k) =  r_hse_arr(i,j,k+1);
            p_hse_arr(i,j,k) =  p_hse_arr(i,j,k+1);
            pi_hse_arr(i,j,k) = pi_hse_arr(i,j,k+1);
            th_hse_arr(i,j,k) = th_hse_arr(i,j,k+1);
            qv_hse_arr(i,j,k) = qv_hse_arr(i,j,k+1);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            r_hse_arr(i,j,k) =  r_hse_arr(i,j,k-1);
            p_hse_arr(i,j,k) =  p_hse_arr(i,j,k-1);
            pi_hse_arr(i,j,k) = pi_hse_arr(i,j,k-1);
            th_hse_arr(i,j,k) = th_hse_arr(i,j,k-1);
            qv_hse_arr(i,j,k) = qv_hse_arr(i,j,k-1);
        });
    }

    //***********************************************************************************
    // Set the state density only
    //***********************************************************************************
    {
        // Expose for GPU
        int RhoQ_comp = RhoQ1_comp;
        int klo  = lbound(valid_bx).z;
        int kmax = ubound(valid_bx).z;

        Box valid_bx2d = valid_bx;
        valid_bx2d.setRange(2,0);
        auto const orig_psfc = NC_psfc_fab.const_array();
        auto const orig_hgt  = NC_hgt_fab.const_array();
        auto       new_data  = state_fab.array();
        auto const new_z     = z_phys_cc_fab.const_array();
        auto const z_nd      = z_phys_nd_fab.const_array();

        ParallelFor(valid_bx2d, [=,RdoCp_d=l_rdOcp]
                    AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            // Low and Hi column variables
            Real psurf;
            Real z_lo,   z_hi;
            Real p_lo,   p_hi;
            Real qv_lo, qv_hi;
            Real rd_lo, rd_hi;
            Real th_lo, th_hi;
            Real t_hi;

            // Height of the ground (z_phys is nodal). Note that psurf is the
            // pressure at a ground height (z_psurf below), not at z = 0, so the
            // first step of the hydrostatic integration must start from there.
            Real z_sfc = Real(0.25) * ( z_nd(i,j  ,klo) + z_nd(i+1,j  ,klo)
                                      + z_nd(i,j+1,klo) + z_nd(i+1,j+1,klo) );

            // Calculate or use pressure at the surface.
            const Real file_psfc = flag_psfc == 1 ? orig_psfc(i,j,0) : zero;
            const bool valid_psurf = metgrid_surface_pressure(
                metgrid_debug_psfc, flag_psfc, file_psfc, z_sfc,
                P00, T00, TLP, psurf);
            if (!valid_psurf || !amrex::Math::isfinite(psurf) || psurf <= zero) {
                amrex::Gpu::Atomic::Max(base_state_column_failed, 1);
                return;
            }

            // The file's PSFC is taken to be the pressure at the file's ground, HGT_M.
            // (Strictly, metgrid interpolates the source model's surface pressure, which
            // belongs to the source model's own terrain, SOILHGT; real.exe recomputes it
            // at HGT_M.  ERF does not read SOILHGT.)  ERF's ground is the four-node
            // average of the nodal surface, which equals HGT_M only when the nodes are an
            // exact de-averaging of it; with Average or Lim4 the two can differ by
            // hundreds of meters.  So anchor the column at HGT_M: the first step below
            // integrates from there to the first cell center, up or down.  The debug and
            // standard-atmosphere pressures are computed at z_sfc itself.
            const Real z_psurf = (flag_psfc == 1 && !metgrid_debug_psfc) ? orig_hgt(i,j,0) : z_sfc;

            for (int k = klo; k <= kmax; ++k) {
                const Real theta = new_data(i,j,k,RhoTheta_comp);
                if (!amrex::Math::isfinite(theta) || theta <= zero) {
                    amrex::Gpu::Atomic::Max(base_state_column_failed, 1);
                    return;
                }
            }

            // Iterations for the first CC point that is 1/2 dz off the surface
            {
                z_lo  = new_z(i,j,0);
                qv_lo = (use_moisture) ? new_data(i,j,0,RhoQ_comp) : zero;
                th_lo = new_data(i,j,0,RhoTheta_comp);
                // NOTE: The first iteration is from the height of psurf, z_psurf, to
                //       z_cc(i,j,0).  Over terrain z_cc is the height above mean sea
                //       level, so we must subtract z_psurf to get the height above it;
                //       when ERF's ground is below HGT_M the difference is negative and
                //       the step goes down.
                //       p_lo = psurf - (z_lo - z_psurf) * rho_tot_lo * g is the form
                //       P + 1/2 rho_tot g dz + C = 0 with dz = 2 (z_lo - z_psurf), C = -psurf.
                Real dz_sfc = two * (z_lo - z_psurf);
                Real C_sfc  = -psurf;

                // Initial guess and residual
                p_lo  = psurf;
                rd_lo = getRhogivenThetaPress(th_lo, p_lo, RdoCp_d, qv_lo);
                Real F = p_lo + myhalf*rd_lo*(one+qv_lo)*grav*dz_sfc + C_sfc;

                bool maintain_Th = true;
                HSEutils::Newton_Raphson_hse(RdoCp_d, dz_sfc,
                                             grav, C_sfc, th_lo, th_lo,
                                             qv_lo, qv_lo, p_lo,
                                             rd_lo, F, maintain_Th);

                // Copy solution to state
                new_data(i,j,0,Rho_comp)       = rd_lo;
                new_data(i,j,0,RhoTheta_comp) *= rd_lo;
                if (use_moisture) {
                    new_data(i,j,0,RhoQ_comp) *= rd_lo;
                }
                for (int n(0); n < NSCALARS; n++) {
                    new_data(i,j,0,RhoScalar_comp+n) = zero;
                }
            }

            // Iterations for k \in [1 kmax]
            for (int k(1); k<=kmax; k++) {
                // Known hi data
                z_hi  = new_z(i,j,k);
                qv_hi = (use_moisture) ? new_data(i,j,k,RhoQ_comp) : zero;
                th_hi = new_data(i,j,k,RhoTheta_comp);

                // Initial guesses for hi data
                 p_hi = p_lo;
                 t_hi = getTgivenPandTh(p_hi, th_hi, RdoCp_d);
                rd_hi = getRhogivenThetaPress(th_hi, p_hi, RdoCp_d, qv_hi);

                // Vertical grid spacing
                Real dz = z_hi - z_lo;

                // Establish known constant
                Real rho_tot_lo = rd_lo * (one + qv_lo);
                Real C = -p_lo + myhalf*rho_tot_lo*grav*dz;

                // Initial residual
                Real rho_tot_hi = rd_hi * (one + qv_hi);
                Real F = p_hi + myhalf*rho_tot_hi*grav*dz + C;

                // Do iterations
                bool maintain_Th = true;
                HSEutils::Newton_Raphson_hse(RdoCp_d, dz,
                                             grav, C, th_hi, t_hi,
                                             qv_hi, qv_hi, p_hi,
                                             rd_hi, F, maintain_Th);

                // Copy solution to state
                new_data(i,j,k,Rho_comp)       = rd_hi;
                new_data(i,j,k,RhoTheta_comp) *= rd_hi;
                if (use_moisture) {
                    new_data(i,j,k,RhoQ_comp) *= rd_hi;
                }
                for (int n(0); n < NSCALARS; n++) {
                    new_data(i,j,k,RhoScalar_comp+n) = zero;
                }

                // Copy hi to lo
                z_lo  = z_hi;
                p_lo  = p_hi;
                qv_lo = qv_hi;
                rd_lo = rd_hi;
                th_lo = th_hi;
            }
        });
    }
}


/**
 * Helper function to initialize map factors from metgrid data
 *
 * @param metgrid_debug_msf Whether to ignore metgrid map factors and use unity factors
 * @param msfu_fab FArrayBox specifying x-velocity map factors
 * @param msfv_fab FArrayBox specifying y-velocity map factors
 * @param msfm_fab FArrayBox specifying z-velocity map factors
 * @param flag_msf Integer 1 if map factors are in metgrid data, 0 otherwise
 * @param NC_MSFU_fab FArrayBox object holding metgrid data for x-velocity map factors
 * @param NC_MSFV_fab FArrayBox object holding metgrid data for y-velocity map factors
 * @param NC_MSFM_fab FArrayBox object holding metgrid data for z-velocity map factors
 */
void
init_msfs_from_metgrid (const bool metgrid_debug_msf,
                        FArrayBox& msfu_fab,
                        FArrayBox& msfv_fab,
                        FArrayBox& msfm_fab,
                        const int& flag_msf,
                        FArrayBox& NC_MSFU_fab,
                        FArrayBox& NC_MSFV_fab,
                        FArrayBox& NC_MSFM_fab)
{
    //
    // FArrayBox to FArrayBox copy does "copy on intersection"
    // This only works here because we have broadcast the FArrayBox of data from the netcdf file to all ranks
    //

    // This copies or sets mapfac
    if ((flag_msf == 1) and (!metgrid_debug_msf)) {
        msfm_fab.template copy<RunOn::Device>(NC_MSFM_fab);
        msfu_fab.template copy<RunOn::Device>(NC_MSFU_fab);
        msfv_fab.template copy<RunOn::Device>(NC_MSFV_fab);
    } else {
#ifndef AMREX_USE_GPU
        Print() << " map factors are not present in met_em files. Setting to one" << std::endl;
#endif
        msfm_fab.template setVal<RunOn::Device>(1);
        msfu_fab.template setVal<RunOn::Device>(1);
        msfv_fab.template setVal<RunOn::Device>(1);
    }
}
#endif // ERF_USE_NETCDF
