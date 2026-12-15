/**
 * \file ERF_ReadFromMetgrid.cpp
 */
#include <ERF_NCWpsFile.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>
#include <AMReX_IArrayBox.H>
#include <AMReX_Math.H>
#include <ERF_MetgridUtils.H>

#include <limits>

using namespace amrex;

#ifdef ERF_USE_NETCDF

namespace erf_detail_ReadFromMetgrid {

void
canonicalize_metgrid_missing_values (const std::string& fname,
                                     const std::string& variable_name,
                                     FArrayBox& variable_fab)
{
    GpuArray<Real, 4> invalid_values{};
    int n_invalid = 0;

    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
        if (ncf.has_var(variable_name)) {
            const auto variable = ncf.var(variable_name);
            for (const char* attr_name : {"_FillValue", "missing_value"}) {
                if (!variable.has_attr(attr_name)) { continue; }
                std::vector<double> values;
                variable.get_attr(attr_name, values);
                for (const double value : values) {
                    if (n_invalid < static_cast<int>(invalid_values.size()) &&
                        std::isfinite(value)) {
                        invalid_values[n_invalid++] = static_cast<Real>(value);
                    }
                }
            }
        }
        ncf.close();
    }

    ParallelDescriptor::Bcast(&n_invalid, 1, ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(invalid_values.data(), static_cast<int>(invalid_values.size()),
                              ParallelDescriptor::IOProcessorNumber());

    // NetCDF applies a type-dependent default fill value when no explicit
    // attribute is present. Include both Real representations because the
    // input file type and the ERF build precision need not be identical.
    const Real default_double = static_cast<Real>(NC_FILL_DOUBLE);
    const Real default_float = static_cast<Real>(NC_FILL_FLOAT);
    auto add_invalid = [&] (const Real value) {
        for (int i = 0; i < n_invalid; ++i) {
            if (invalid_values[i] == value) { return; }
        }
        if (n_invalid < static_cast<int>(invalid_values.size())) {
            invalid_values[n_invalid++] = value;
        }
    };
    add_invalid(default_double);
    add_invalid(default_float);

    if (variable_fab.box().isEmpty()) { return; }
    const Box box = variable_fab.box();
    auto variable = variable_fab.array();
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real value = variable(i,j,k);
        bool invalid = !amrex::Math::isfinite(value);
        for (int n = 0; n < n_invalid; ++n) {
            invalid = invalid || value == invalid_values[n];
        }
        if (invalid) { variable(i,j,k) = nan; }
    });
    Gpu::streamSynchronize();
}

} // namespace
using namespace erf_detail_ReadFromMetgrid;

Box
read_subdomain_from_metgrid (int /*lev*/, const std::string& fname, int& ratio, int& klo, int& khi)
{
    int is, js;
    int nx, ny, nz;
    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_CLOBBER | NC_NETCDF4);
        { // Global Attributes (int)
            std::vector<int> attr;
            ncf.get_attr("WEST-EAST_GRID_DIMENSION"  , attr); nx = attr[0]-1;
            ncf.get_attr("SOUTH-NORTH_GRID_DIMENSION", attr); ny = attr[0]-1;
            ncf.get_attr("BOTTOM-TOP_GRID_DIMENSION" , attr); nz = attr[0]-1;
            Print() << "Have read (nx,ny,nz) = " << nx << " " << ny << " " << nz << std::endl;
            ncf.get_attr("i_parent_start", attr)   ; is    = attr[0]-1;
            ncf.get_attr("j_parent_start", attr)   ; js    = attr[0]-1;
            ncf.get_attr("parent_grid_ratio", attr); ratio = attr[0];
        }
        ncf.close();

        amrex::Print() << "Have read (parent_ilo,parent_jlo) = " << is << " " << js << std::endl;
        amrex::Print() << "Have read refinement ratio        = " << ratio << std::endl;

    }
    ParallelDescriptor::Bcast(&is   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&js   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&nx   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&ny   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&nz   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&ratio,1,amrex::ParallelDescriptor::IOProcessorNumber());

    return Box( IntVect(ratio*is, ratio*js, klo), IntVect(ratio*is+nx-1, ratio*js+ny-1, khi) );
}

void
read_from_metgrid (int lev, int /*itime*/,
                   const Box& domain, const std::string& fname,
                   std::string& NC_dateTime, double& NC_epochTime,
                   int& flag_psfc, int& flag_msf,
                   int& flag_sst,  int& flag_tsk, int& flag_lmask,
                   int& NC_nx,     int& NC_ny,
                   Real& NC_dx,    Real& NC_dy,
                   FArrayBox& NC_xvel_fab, FArrayBox& NC_yvel_fab,
                   FArrayBox& NC_temp_fab, FArrayBox& NC_rhum_fab,
                   FArrayBox& NC_pres_fab, FArrayBox& NC_ght_fab,
                   FArrayBox& NC_hgt_fab,  FArrayBox& NC_psfc_fab,
                   FArrayBox& NC_msfu_fab, FArrayBox& NC_msfv_fab,
                   FArrayBox& NC_msfm_fab,
                   FArrayBox& NC_sst_fab,  FArrayBox& NC_tsk_fab,
                   FArrayBox& NC_LAT_fab,  FArrayBox& NC_LON_fab,
                   IArrayBox& NC_lmask_iab,
                   Geometry& geom)
{
    Print() << "Loading header data from NetCDF file at level " << lev << std::endl;

    int NC_nlev = 0; // the number of met_em levels

    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_CLOBBER | NC_NETCDF4);

        { // Global Attributes (int)
            std::vector<int> attr;
            ncf.get_attr("WEST-EAST_GRID_DIMENSION", attr);   NC_nx = attr[0];
            ncf.get_attr("SOUTH-NORTH_GRID_DIMENSION", attr); NC_ny = attr[0];
        }

        { // Global Attributes (Real)
            std::vector<Real> attr;
            ncf.get_attr("DX", attr); NC_dx = attr[0];
            ncf.get_attr("DY", attr); NC_dy = attr[0];
        }

        // Count the levels from GHT itself, (Time, levels, south_north, west_east), rather
        // than from the name of its level dimension, so that a file whose dimension is not
        // called num_metgrid_levels is still read in full
        if (ncf.has_var("GHT")) {
            const std::vector<size_t> shape = ncf.var("GHT").shape();
            if (shape.size() == 4) { NC_nlev = static_cast<int>(shape[1]); }
        }
        if (NC_nlev == 0 && ncf.has_dim("num_metgrid_levels")) {
            NC_nlev = static_cast<int>(ncf.dim("num_metgrid_levels").len());
        }

        ncf.close();

        // Read the time stamps
        const std::string dateTimeFormat = "%Y-%m-%d_%H:%M:%S";
        using CharArray = NDArray<char>;
        Vector<CharArray> array_ts(1);
        Vector<int> success(1);
        ReadNetCDFFile(fname, {"Times"}, array_ts, success);

        auto dateStrLen = array_ts[0].get_vshape()[1];
        const char* time_stamp_data = array_ts[0].get_data();

        std::string date(time_stamp_data, time_stamp_data + dateStrLen);

        auto epochTime = getEpochTime(date, dateTimeFormat);
        Print() << "parsed metgrid datetime " << date << " " << epochTime << std::endl;

        NC_dateTime = date;
        NC_epochTime = static_cast<double>(epochTime);

        // Verify the inputs geometry matches what the NETCDF file has
        if (lev == 0) {
            Real tol   = Real(1.0e-3);
            Real Len_x = NC_dx * Real(NC_nx-1);
            Real Len_y = NC_dy * Real(NC_ny-1);
            if (std::fabs(Len_x - (geom.ProbHi(0) - geom.ProbLo(0))) > tol) {
                Print() << "X problem extent " << (geom.ProbHi(0) - geom.ProbLo(0)) << " does not match NETCDF file "
                        << Len_x << "!\n";
                Print() << "dx: " << NC_dx << ' ' << "Nx: " << NC_nx-1 << "\n";
                Abort("Domain specification error");
            }
            if (std::fabs(Len_y - (geom.ProbHi(1) - geom.ProbLo(1))) > tol) {
                Print() << "Y problem extent " << (geom.ProbHi(1) - geom.ProbLo(1)) << " does not match NETCDF file "
                        << Len_y << "!\n";
                Print() << "dy: " << NC_dy << ' ' << "Ny: " << NC_ny-1 << "\n";
                Abort("Domain specification error");
            }
        } // lev == 0
    } // IOProc

    int ioproc = ParallelDescriptor::IOProcessorNumber();  // I/O rank
    ParallelDescriptor::Bcast(&NC_nx,        1, ioproc);
    ParallelDescriptor::Bcast(&NC_ny,        1, ioproc);
    ParallelDescriptor::Bcast(&NC_epochTime, 1, ioproc);
    ParallelDescriptor::Bcast(&NC_dx,        1, ioproc);
    ParallelDescriptor::Bcast(&NC_dy,        1, ioproc);
    ParallelDescriptor::Bcast(&NC_nlev,      1, ioproc);

    if (NC_nlev <= 0) {
        Abort("Could not find the number of levels of GHT in " + fname);
    }
    if (NC_nlev > METGRID_MAX_LEVELS) {
        Abort(fname + " has " + std::to_string(NC_nlev) + " levels; the metgrid interpolation "
              "holds at most " + std::to_string(METGRID_MAX_LEVELS));
    }

    // The date string, so that every rank has the same value
    int date_len = ParallelDescriptor::IOProcessor() ? static_cast<int>(NC_dateTime.size()) : 0;
    ParallelDescriptor::Bcast(&date_len, 1, ioproc);
    NC_dateTime.resize(date_len);
    if (date_len > 0) { ParallelDescriptor::Bcast(NC_dateTime.data(), date_len, ioproc); }

    Print() << "Loading initial data from NetCDF file at level " << lev << std::endl;

    Vector<FArrayBox*>  NC_fabs;
    Vector<IArrayBox*>  NC_iabs;
    Vector<std::string> NC_fnames;
    Vector<std::string> NC_inames;
    Vector<enum NC_Data_Dims_Type> NC_fdim_types;
    Vector<enum NC_Data_Dims_Type> NC_idim_types;

    NC_fabs.push_back(&NC_xvel_fab);      NC_fnames.push_back("UU");        NC_fdim_types.push_back(NC_Data_Dims_Type::Time_BT_SN_WE);
    NC_fabs.push_back(&NC_yvel_fab);      NC_fnames.push_back("VV");        NC_fdim_types.push_back(NC_Data_Dims_Type::Time_BT_SN_WE);
    NC_fabs.push_back(&NC_temp_fab);      NC_fnames.push_back("TT");        NC_fdim_types.push_back(NC_Data_Dims_Type::Time_BT_SN_WE);
    NC_fabs.push_back(&NC_rhum_fab);      NC_fnames.push_back("RH");        NC_fdim_types.push_back(NC_Data_Dims_Type::Time_BT_SN_WE);
    NC_fabs.push_back(&NC_pres_fab);      NC_fnames.push_back("PRES");      NC_fdim_types.push_back(NC_Data_Dims_Type::Time_BT_SN_WE);
    NC_fabs.push_back(&NC_ght_fab);       NC_fnames.push_back("GHT");       NC_fdim_types.push_back(NC_Data_Dims_Type::Time_BT_SN_WE);
    NC_fabs.push_back(&NC_LAT_fab);       NC_fnames.push_back("XLAT_M");    NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);
    NC_fabs.push_back(&NC_LON_fab);       NC_fnames.push_back("XLONG_M");   NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);
    NC_fabs.push_back(&NC_hgt_fab);       NC_fnames.push_back("HGT_M");     NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);

    NC_fabs.push_back(&NC_psfc_fab);  NC_fnames.push_back("PSFC");      NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);
    NC_fabs.push_back(&NC_msfu_fab);      NC_fnames.push_back("MAPFAC_U");  NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);
    NC_fabs.push_back(&NC_msfv_fab);      NC_fnames.push_back("MAPFAC_V");  NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);
    NC_fabs.push_back(&NC_msfm_fab);      NC_fnames.push_back("MAPFAC_M");  NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);
    NC_fabs.push_back(&NC_sst_fab);       NC_fnames.push_back("SST");       NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);
    NC_fabs.push_back(&NC_tsk_fab);       NC_fnames.push_back("SKINTEMP");  NC_fdim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);

    NC_iabs.push_back(&NC_lmask_iab);     NC_inames.push_back("LANDMASK");   NC_idim_types.push_back(NC_Data_Dims_Type::Time_SN_WE);

    // Read the netcdf file and fill these FABs
    Print() << "Building initial FABS from file " << fname << std::endl;

    // The met_em levels have nothing to do with ERF's cells in z, but the reader takes the
    // levels 0 .. min(domain.bigEnd(2), levels-1) of a 3D field, so ask it for all of them.
    // With only nz+1 of them, a file written top-down (model-level input such as HRRR's native
    // levels) kept the surface and its highest levels and lost the lowest, and one written
    // bottom-up lost its highest, which with few cells in z can lie below the model top.
    Box read_domain = domain;
    read_domain.setBig(2, std::max(domain.bigEnd(2), domain.smallEnd(2) + NC_nlev - 1));

    Vector<int> success; success.resize(NC_fabs.size());
    BuildFABsFromNetCDFFile<FArrayBox,Real>(read_domain, fname, NC_fnames, NC_fdim_types, NC_fabs, success);

    for (int i = 0; i < success.size(); ++i) {
        if (success[i] != 1) { continue; }
        if (NC_fnames[i] == "PSFC") {
            canonicalize_metgrid_missing_values(fname, "PSFC", NC_psfc_fab);
        } else if (NC_fnames[i] == "TT") {
            canonicalize_metgrid_missing_values(fname, "TT", NC_temp_fab);
        } else if (NC_fnames[i] == "PRES") {
            canonicalize_metgrid_missing_values(fname, "PRES", NC_pres_fab);
        }
    }

    // Default values
    flag_psfc = 0;
    flag_sst  = 0;
    flag_tsk  = 0;
    flag_msf  = 0;

    // HGT_M is not optional: it is the only source of terrain on this path.
    // Without this check a missing HGT_M leaves NC_hgt_fab default-constructed
    // with an empty box, and init_terrain_from_metgrid goes on to build terrain
    // out of it instead of reporting what is actually wrong.
    int flag_hgt = 0;

    for (int i = 0; i < success.size(); i++) {
        if (NC_fnames[i] == "PSFC"     && success[i] == 1) { flag_psfc = 1; }
        if (NC_fnames[i] == "SST"      && success[i] == 1) { flag_sst  = 1; }
        if (NC_fnames[i] == "SKINTEMP" && success[i] == 1) { flag_tsk  = 1; }
        if (NC_fnames[i] == "MAPFAC_M" && success[i] == 1) { flag_msf  = 1; }
        if (NC_fnames[i] == "HGT_M"    && success[i] == 1) { flag_hgt  = 1; }
    }

    if (!flag_hgt) {
        Abort("HGT_M was not found in " + fname + "; it is required to build the terrain.");
    }
    // Read the netcdf file and fill these IABs
    Print() << "Building initial IABS from file " << fname << std::endl;
    Vector<int> success_i; success_i.resize(NC_iabs.size());
    // LANDMASK is 2D, so ERF's domain (rather than read_domain) is right here
    BuildFABsFromNetCDFFile<IArrayBox,int>(domain, fname, NC_inames, NC_idim_types, NC_iabs, success_i);
    for (int i = 0; i < success_i.size(); i++) {
        flag_lmask = (NC_inames[i] == "LANDMASK" && success_i[i] == 1) ? 1 : 0;
    }

    Print() << " flag_psfc:  " << flag_psfc << std::endl;
    Print() << " flag_sst:   " << flag_sst << std::endl;
    Print() << " flag_tsk:   " << flag_tsk << std::endl;
    Print() << " flag_msf:   " << flag_msf << std::endl;
    Print() << " flag_lmask: " << flag_lmask << std::endl;

    // The met_em winds are physical (grid-relative) velocities, which is what ERF's
    // xvel and yvel hold, so they are not divided by the map factors
}
#endif // ERF_USE_NETCDF
