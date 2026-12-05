/**
 * \file ERF_InitFromCustomBinary.cpp
 *
 * Initialization from a custom binary file (erf.init_type = CustomBinary), the format
 * ReadCustomBinaryIC reads: an atmosphere on a regular grid of projected x, y and one height
 * per level, with density, velocities, theta, qv, qc and qr.  erftools writes these from ERA5
 * and GFS data; the lateral-forcing data are files of the same format.
 */

#include <ERF.H>
#include <ERF_Constants.H>
#include <ERF_Utils.H>
#include <ERF_CustomBinaryFiles.H>

#include <tuple>

using namespace amrex;

/**
 * Initialize the state and the base state of level lev from the file named by
 * erf.custom_binary.init_file.
 *
 * Level 0 is read from the file.  The fields are interpolated to the cell centers and faces of
 * the mesh, at their physical heights, by FillFromCustomBinaryFile, the routine that also
 * interpolates the lateral-forcing data.  Each column is then put in discrete hydrostatic
 * balance from its lowest cell, holding theta and the moisture, as for a wrfinput file with
 * erf.rebalance_wrf_input.  The base state is that column with qv as its only water, balanced
 * the same way, so that it varies in the horizontal as the data do.
 *
 * The latitude and longitude of each column are kept in lat_m and lon_m, with the Coriolis
 * factors in sinPhi_m and cosPhi_m, as the wrfinput and met_em readers keep them, so that
 * variable Coriolis, the hurricane tracker and the outputs located by latitude and longitude
 * use them.
 *
 * A finer level made at the start of the run takes its base state from the coarser level and
 * its state by interpolation from it, as a level made by a regrid does; Interp2DArrays gives it
 * the latitude and longitude.
 *
 * @param[in] lev          level to initialize
 * @param[in] elapsed_time time of the level, for the interpolation from the coarser level
 */
void
ERF::init_from_custom_binary (int lev, double elapsed_time)
{
    auto& lev_new = vars_new[lev];

    if (lev > 0) {
        rebuild_base_state_from_coarse(lev);
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
        FillCoarsePatch(lev, elapsed_time);
        return;
    }

    // The file, under erf.custom_binary.init_file or one of its former names
    std::string fname;
    ParmParse pp_cb("erf.custom_binary");
    ParmParse pp("erf");
    int n_names = pp_cb.query("init_file", fname);
    for (const char* old_name : {"custom_binary_file", "hindcast_IC_filename"}) {
        if (pp.contains(old_name)) {
            n_names++;
            pp.query(old_name, fname);
            Print() << "WARNING: erf." << old_name << " is deprecated; please replace it by "
                    << "erf.custom_binary.init_file" << std::endl;
        }
    }
    if (n_names > 1) {
        Abort("erf.custom_binary.init_file is given more than once, under its former names too");
    }
    if (fname.empty()) {
        Abort("erf.init_type = CustomBinary needs erf.custom_binary.init_file, the file to read the initial state from");
    }
    Print() << "Initializing level " << lev << " from the custom binary file " << fname << std::endl;

    // The forcing takes the first file of each folder as the data at the start of the run, so,
    //    where the names give times (ERF_CustomBinaryFiles.H), it must be at the initial state's
    double t_init = 0.0;
    if (custom_binary_files::time_from_name(fname, t_init)) {
        const double interval = solverChoice.custom_binary_data_interval_in_hrs;
        for (const auto& [on, folder, key] : {
                 std::tuple<bool, std::string, std::string>{solverChoice.custom_binary_lateral_forcing,
                     solverChoice.custom_binary_boundary_data_dir, "erf.custom_binary.boundary_data_dir"},
                 std::tuple<bool, std::string, std::string>{solverChoice.custom_binary_surface_forcing,
                     solverChoice.custom_binary_surface_data_dir, "erf.custom_binary.surface_data_dir"}})
        {
            if (!on) { continue; }
            const std::string first = custom_binary_files::list_files(folder, interval, key).front();
            double t_first = 0.0;
            if (custom_binary_files::time_from_name(first, t_first) && std::abs(t_first - t_init) > 1.e-6) {
                Abort(key + ": its first file, " + first + ", is " + std::to_string(t_first - t_init) +
                      " hours from the initial state, " + fname + "; the forcing takes it as the data at the "
                      "start of the run");
            }
        }
    }

    const BoxArray&            ba = lev_new[Vars::cons].boxArray();
    const DistributionMapping& dm = lev_new[Vars::cons].DistributionMap();

    MultiFab latlon(ba, dm, 2, lev_new[Vars::cons].nGrowVect());
    FillFromCustomBinaryFile(lev, fname, z_phys_nd[lev],
                             lev_new[Vars::cons], lev_new[Vars::xvel], lev_new[Vars::yvel],
                             lev_new[Vars::zvel], latlon);

    // **************************************************************************
    // The latitude and longitude of each column, and the Coriolis factors.  ba2d holds the
    // footprint of each grid of ba, in the same order, so each 2-D box takes its values from
    // the lowest cell of its own grid (they are the same at every height).
    // **************************************************************************
    IntVect ngv = lev_new[Vars::cons].nGrowVect(); ngv[2] = 0;
    lat_m[lev]    = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    lon_m[lev]    = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    sinPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    cosPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    for (MFIter mfi(*lat_m[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& gbx = mfi.growntilebox();
        const int  k0  = ba[mfi.index()].smallEnd(2);
        const Array4<Real const>& ll_arr  = latlon.const_array(mfi);
        const Array4<Real      >& lat_arr = lat_m[lev]->array(mfi);
        const Array4<Real      >& lon_arr = lon_m[lev]->array(mfi);
        const Array4<Real      >& sin_arr = sinPhi_m[lev]->array(mfi);
        const Array4<Real      >& cos_arr = cosPhi_m[lev]->array(mfi);
        ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            lat_arr(i,j,0) = ll_arr(i,j,k0,0);
            lon_arr(i,j,0) = ll_arr(i,j,k0,1);
            const Real lat_rad = ll_arr(i,j,k0,0) * (PI/Real(180.));
            sin_arr(i,j,0) = std::sin(lat_rad);
            cos_arr(i,j,0) = std::cos(lat_rad);
        });
    }

    // **************************************************************************
    // Put the state in hydrostatic balance, holding theta and the moisture
    // **************************************************************************
    const int qv_comp = solverChoice.moisture_indices.qv;

    MultiFab rho(lev_new[Vars::cons], make_alias, Rho_comp, 1);

    MultiFab rho_read(ba, dm, 1, 0);
    MultiFab::Copy(rho_read, rho, 0, 0, 1, 0);

    MultiFab theta(ba, dm, 1, 0);
    MultiFab::Copy(theta, lev_new[Vars::cons], RhoTheta_comp, 0, 1, 0);
    MultiFab::Divide(theta, rho, 0, 0, 1, 0);

    MultiFab qv(ba, dm, 1, 0);
    MultiFab qt(ba, dm, 1, 0);
    qv.setVal(zero);
    qt.setVal(zero);
    if (qv_comp >= 0) {
        MultiFab::Copy(qv, lev_new[Vars::cons], qv_comp, 0, 1, 0);
        MultiFab::Divide(qv, rho, 0, 0, 1, 0);
        int n_qstate_into_total = micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size();
        make_qt(lev_new[Vars::cons], qt, n_qstate_into_total);
    }

    const bool maintain_Th = true;
    rebalance_columns(rho, theta, qv, qt, z_phys_nd[lev].get(), geom[lev], maintain_Th);

    // The other conserved quantities keep their mixing ratios
    const int ncomp = lev_new[Vars::cons].nComp();
    for (MFIter mfi(lev_new[Vars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<Real      >& cons_arr = lev_new[Vars::cons].array(mfi);
        const Array4<Real const>& rold_arr = rho_read.const_array(mfi);
        ParallelFor(bx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            if (n != Rho_comp) {
                cons_arr(i,j,k,n) *= cons_arr(i,j,k,Rho_comp) / rold_arr(i,j,k);
            }
        });
    }

    // **************************************************************************
    // The base state: the same columns with qv as the only water, balanced the same way
    // **************************************************************************
    MultiFab r_hse (base_state[lev], make_alias, BaseState::r0_comp , 1);
    MultiFab th_hse(base_state[lev], make_alias, BaseState::th0_comp, 1);
    MultiFab qv_hse(base_state[lev], make_alias, BaseState::qv0_comp, 1);

    MultiFab::Copy(r_hse , rho  , 0, 0, 1, 0);
    MultiFab::Copy(th_hse, theta, 0, 0, 1, 0);
    MultiFab::Copy(qv_hse, qv   , 0, 0, 1, 0);

    rebalance_columns(r_hse, th_hse, qv_hse, qv_hse, z_phys_nd[lev].get(), geom[lev], maintain_Th);

    recompute_p_pi_hse(base_state[lev], solverChoice.rdOcp);

    base_state[lev].FillBoundary(geom[lev].periodicity());
    (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
}
