/**
 * \file ERF_ReadFromWRFInput.cpp
 */
#include "ERF_NCWpsFile.H"
#include "ERF_ReadFromWRFInput.H"
#include "AMReX_FArrayBox.H"
#include "ERF_DataStruct.H"
#include "ERF_WRFSurfaceFields.H"
#include "ERF_ReadFromWRFInput.H"

#include <algorithm>
#include <limits>

using namespace amrex;

#ifdef ERF_USE_NETCDF
Box
read_subdomain_from_wrfinput (int /*lev*/, const std::string& fname, int& ratio)
{
    int  is, js;
    int  nx, ny, nz;
    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_CLOBBER | NC_NETCDF4);
        { // Global Attributes (int)
            std::vector<int> attr;
            ncf.get_attr("WEST-EAST_GRID_DIMENSION"  , attr); nx = attr[0]-1;
            ncf.get_attr("SOUTH-NORTH_GRID_DIMENSION", attr); ny = attr[0]-1;
            ncf.get_attr("BOTTOM-TOP_GRID_DIMENSION" , attr); nz = attr[0]-1;
            amrex::Print() << "Have read (nx,ny,nz) = " << nx << " " << ny << " " << nz << std::endl;
            ncf.get_attr("I_PARENT_START", attr)   ; is    = attr[0]-1;
            ncf.get_attr("J_PARENT_START", attr)   ; js    = attr[0]-1;
            ncf.get_attr("PARENT_GRID_RATIO", attr); ratio = attr[0];
        }
        ncf.close();
        amrex::Print() << "Have read (parent_ilo,parent_jlo) = " << is << " " << js << std::endl;
        amrex::Print() << "Have read refinement ratio        = " << ratio << std::endl;
    }

    amrex::ParallelDescriptor::Bcast(&is   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    amrex::ParallelDescriptor::Bcast(&js   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    amrex::ParallelDescriptor::Bcast(&nx   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    amrex::ParallelDescriptor::Bcast(&ny   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    amrex::ParallelDescriptor::Bcast(&nz   ,1,amrex::ParallelDescriptor::IOProcessorNumber());
    amrex::ParallelDescriptor::Bcast(&ratio,1,amrex::ParallelDescriptor::IOProcessorNumber());

    return Box( IntVect(ratio*is,ratio*js,0), IntVect(ratio*is+nx-1, ratio*js+ny-1, nz-1) );
}

/**
 * The layout in which a wrfinput variable is stored in the file.
 *
 * @param NC_name Variable name
 */
static NC_Data_Dims_Type
wrfinput_dim_type (const std::string& NC_name)
{
    if (NC_name == "ALB" || NC_name == "AL" || NC_name == "ALT" ||
        NC_name == "U" ||  NC_name == "V" ||  NC_name == "W" ||
        NC_name == "THM" || NC_name == "PH" || NC_name == "PHB" || NC_name == "PB" || NC_name == "P" ||
        NC_name == "QVAPOR"   || NC_name == "QCLOUD"  || NC_name == "QICE" ||
        NC_name == "QRAIN"    || NC_name == "QSNOW"   || NC_name == "QGRAUP")
    {
        // Note: staggering is handled in `fill_fab_from_arrays`
        return NC_Data_Dims_Type::Time_BT_SN_WE;
    }
    else if (NC_name == "MAPFAC_U" || NC_name == "MAPFAC_V" || NC_name == "MAPFAC_M" ||
             NC_name == "MUB"      || NC_name == "SST"      || NC_name == "LANDMASK"  ||
             NC_name == "XLAT"     || NC_name == "XLONG"    || NC_name == "TSK" ||
             NC_name == "PSFC"     || NC_name == "IVGTYP"   || NC_name == "ISLTYP" ||
             NC_name == "LAI"      || NC_name == "VEGFRA"   || NC_name == "TMN" ||
             NC_name == "SHDMIN"   || NC_name == "SHDMAX")
    {
        // Note: staggering is handled in `fill_fab_from_arrays`
        return NC_Data_Dims_Type::Time_SN_WE;
    }
    else if (NC_name == "C1H" || NC_name == "C2H" || NC_name == "RDNW" ||
             NC_name == "C1F" || NC_name == "C2F")
    {
        return NC_Data_Dims_Type::Time_BT;
    }
    else if (NC_name == "TSLB" || NC_name == "SMOIS" || NC_name == "SH2O")
    {
        return NC_Data_Dims_Type::Time_SL_SN_WE;
    }
    else if (NC_name == "ZS" || NC_name == "DZS") {
        return NC_Data_Dims_Type::Time_SL;
    }
    // The land and soil fields that no land model takes: their layout is in their catalog
    if (const WRFSurfaceFields::Descriptor* d = WRFSurfaceFields::find(NC_name)) {
        switch (d->kind) {
            case WRFSurfaceFields::Kind::Surface:     return NC_Data_Dims_Type::Time_SN_WE;
            case WRFSurfaceFields::Kind::SoilField:   return NC_Data_Dims_Type::Time_SL_SN_WE;
            case WRFSurfaceFields::Kind::LayerColumn: return NC_Data_Dims_Type::Time_SL;
        }
    }
    amrex::Abort("wrfinput_dim_type: no NC dim type for NC_name = '" + NC_name + "'");
    return NC_Data_Dims_Type::Time;
}

/**
 * Check that the wrfinput file matches the problem geometry (at level 0) and read
 * USE_THETA_M from it.
 *
 * @param lev Level of the file
 * @param fname Name of the wrfinput file
 * @param geom Geometry of the level
 * @param use_theta_m Set on all ranks from the file's USE_THETA_M attribute (0 if absent)
 */
void
check_wrfinput_geometry (int lev,
                         const std::string& fname,
                         const Geometry& geom,
                         int& use_theta_m)
{
    if (ParallelDescriptor::IOProcessor()) {
        int  NC_nx, NC_ny;
        Real NC_dx, NC_dy;
        Real NC_epochTime;
        std::string NC_dateTime;
        auto ncf = ncutils::NCFile::open(fname, NC_CLOBBER | NC_NETCDF4);
        { // Global Attributes (int)
            std::vector<int> attr;
            ncf.get_attr("WEST-EAST_GRID_DIMENSION", attr);   NC_nx = attr[0];
            ncf.get_attr("SOUTH-NORTH_GRID_DIMENSION", attr); NC_ny = attr[0];
            // WRF writes USE_THETA_M from v4.0 on; older files carry dry potential temperature
            if (ncf.has_attr("USE_THETA_M")) {
                ncf.get_attr("USE_THETA_M", attr);            use_theta_m = attr[0];
            } else {
                use_theta_m = 0;
                Print() << "wrfinput has no USE_THETA_M attribute; assuming dry potential temperature" << std::endl;
            }
        }
        { // Global Attributes (Real)
            std::vector<Real> attr;
            ncf.get_attr("DX", attr); NC_dx = attr[0];
            ncf.get_attr("DY", attr); NC_dy = attr[0];
        }
        { // Global Attributes (string)
            NC_dateTime = ncf.get_attr("SIMULATION_START_DATE");
            const std::string dateTimeFormat = "%Y-%m-%d_%H:%M:%S";
            NC_epochTime = getEpochTime(NC_dateTime, dateTimeFormat);
        }
        int west_east_stag   = static_cast<int>(ncf.dim("west_east_stag").len());
        int south_north_stag = static_cast<int>(ncf.dim("south_north_stag").len());
        int bottom_top       = static_cast<int>(ncf.dim("bottom_top").len());
        ncf.close();

        amrex::ignore_unused(NC_dateTime); amrex::ignore_unused(NC_epochTime);

        // Verify the inputs geometry matches what the NETCDF file has
        if (lev == 0) {
            AMREX_ASSERT(west_east_stag == NC_nx);
            AMREX_ASSERT(south_north_stag == NC_ny);
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(west_east_stag == geom.Domain().length(0)+1,
                    "amr.n_cell[0] does not match wrfinput (leave amr.n_cell out to take it from the file)");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(south_north_stag == geom.Domain().length(1)+1,
                    "amr.n_cell[1] does not match wrfinput (leave amr.n_cell out to take it from the file)");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bottom_top >= geom.Domain().length(2),
                    "amr.n_cell[2] does not match wrfinput");
            if (geom.Domain().length(2) < bottom_top) {
                Warning("Fewer vertical levels in ERF domain than the wrfinput");
            }

            Real rtol  = Real(1.0e-7);
            Real Len_x = NC_dx * Real(NC_nx-1);
            Real Len_y = NC_dy * Real(NC_ny-1);
            if (std::fabs((Len_x - (geom.ProbHi(0) - geom.ProbLo(0))) / Len_x) > rtol) {
                Print() << "X problem extent " << (geom.ProbHi(0) - geom.ProbLo(0)) << " does not match NETCDF file "
                            << Len_x << "!\n";
                Print() << "dx: " << NC_dx << ' ' << "Nx: " << NC_nx-1 << "\n";
                Abort("Domain specification error (leave geometry.prob_hi/prob_extent out to take it from the file)");
            }
            if (std::fabs((Len_y - (geom.ProbHi(1) - geom.ProbLo(1))) / Len_y) > rtol) {
                Print() << "Y problem extent " << (geom.ProbHi(1) - geom.ProbLo(1)) << " does not match NETCDF file "
                        << Len_y << "!\n";
                Print() << "dy: " << NC_dy << ' ' << "Ny: " << NC_ny-1 << "\n";
                Abort("Domain specification error (leave geometry.prob_hi/prob_extent out to take it from the file)");
            }
        } // lev == 0
    } // IOProc

    ParallelDescriptor::Bcast(&use_theta_m, 1, ParallelDescriptor::IOProcessorNumber());
}

/**
 * The level-0 domain a wrfinput file describes, for an inputs file that leaves it out.
 *
 * n_cell is the file's number of cells in x, y and z; len_x and len_y are DX and DY times
 * the number of cells.  z_top is the top of the domain by the rule
 * compute_terrain_top_and_bottom (ERF_InitFromWRFInput.cpp) applies when it builds the
 * mesh: the top face's height at each node (the mean of the four columns around it), and
 * z_top midway between the lowest and highest of them -- or, if the face below reaches
 * above that, midway between its highest node and the top's.  Keep the two in step.
 *
 * Read on the I/O rank and broadcast; aborts, naming the file, if it can't be read.
 */
void
read_domain_from_wrfinput (const std::string& fname,
                           Vector<int>& n_cell,
                           Real& len_x,
                           Real& len_y,
                           Real& z_top)
{
    n_cell.resize(3);
    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_CLOBBER | NC_NETCDF4);
        int nx, ny, nz;
        {
            std::vector<int> attr;
            ncf.get_attr("WEST-EAST_GRID_DIMENSION"  , attr); nx = attr[0]-1;
            ncf.get_attr("SOUTH-NORTH_GRID_DIMENSION", attr); ny = attr[0]-1;
            ncf.get_attr("BOTTOM-TOP_GRID_DIMENSION" , attr); nz = attr[0]-1;
        }
        {
            std::vector<Real> attr;
            ncf.get_attr("DX", attr); len_x = attr[0] * Real(nx);
            ncf.get_attr("DY", attr); len_y = attr[0] * Real(ny);
        }

        // PH + PHB on the top two faces, (face, j, i)
        const size_t nxy = static_cast<size_t>(nx) * static_cast<size_t>(ny);
        std::vector<double> ph(2*nxy), phb(2*nxy);
        const std::vector<size_t> start{0, static_cast<size_t>(nz-1), 0, 0};
        const std::vector<size_t> count{1, 2, static_cast<size_t>(ny), static_cast<size_t>(nx)};
        ncf.var("PH" ).get(ph.data() , start, count);
        ncf.var("PHB").get(phb.data(), start, count);
        ncf.close();

        // The height of face f at the node between columns (i-1,j-1) and (i,j), summed as
        //    compute_terrain_top_and_bottom sums it
        auto node_height = [&] (int f, int i, int j) {
            auto c = [&] (int ii, int jj) { return f*nxy + static_cast<size_t>(jj)*nx + ii; };
            const size_t a = c(i,j), b = c(i-1,j), d = c(i,j-1), e = c(i-1,j-1);
            return Real(0.25) * ( Real(ph [a]) + Real(ph [b]) + Real(ph [d]) + Real(ph [e]) +
                                  Real(phb[a]) + Real(phb[b]) + Real(phb[d]) + Real(phb[e]) ) / CONST_GRAV;
        };
        Real top_min = std::numeric_limits<Real>::max();
        Real top_max = std::numeric_limits<Real>::lowest();
        Real km1_max = std::numeric_limits<Real>::lowest();
        for (int j = 1; j < ny; ++j) {
            for (int i = 1; i < nx; ++i) {
                const Real top = node_height(1, i, j);
                top_min = std::min(top_min, top);
                top_max = std::max(top_max, top);
                km1_max = std::max(km1_max, node_height(0, i, j));
            }
        }
        z_top = myhalf * (top_min + top_max);
        if (km1_max > z_top) {
            z_top = myhalf * (km1_max + top_max);
        }
        n_cell[0] = nx; n_cell[1] = ny; n_cell[2] = nz;
    }
    const int io = ParallelDescriptor::IOProcessorNumber();
    ParallelDescriptor::Bcast(n_cell.data(), 3, io);
    ParallelDescriptor::Bcast(&len_x, 1, io);
    ParallelDescriptor::Bcast(&len_y, 1, io);
    ParallelDescriptor::Bcast(&z_top, 1, io);
}

void
read_from_wrfinput (int lev,
                    const Box& subdomain_to_read,
                    const std::string& fname,
                    FArrayBox& NC_fab_to_read,
                    const std::string& NC_name,
                    Geometry& geom,
                    int& use_theta_m,
                    int& success)
{
    check_wrfinput_geometry(lev, fname, geom, use_theta_m);

    Vector<FArrayBox*> NC_fabs_to_read; NC_fabs_to_read.push_back(&NC_fab_to_read);
    Vector<std::string> NC_names; NC_names.push_back(NC_name);
    Vector<enum NC_Data_Dims_Type> NC_dim_types; NC_dim_types.push_back(wrfinput_dim_type(NC_name));
    Vector<int> successes; successes.resize(NC_names.size());

    // Read the netcdf file and fill these FABs.  The fab spans the whole file domain on
    // every rank and every caller only copies out of it, so keep it in (pinned) host
    // memory rather than allocating a full-domain copy on the device.
    BuildFABsFromNetCDFFile<FArrayBox,Real>(subdomain_to_read, fname, NC_names, NC_dim_types, NC_fabs_to_read, successes,
                                            /*keep_on_host=*/ true);

    // Success was already broadcast in ERF_NCWpsFile.H
    success = successes[0];
}

/**
 * Find the box that read_from_wrfinput would fill for a variable, from the file's
 * metadata alone; no field data is read.  The box is in the same index space, and has
 * the same staggering, as the fab that read_from_wrfinput returns.
 *
 * @param subdomain_to_read Box specifying the region covered by the file (from read_subdomain_from_wrfinput)
 * @param fname Name of the wrfinput file
 * @param NC_name Variable name
 * @param var_box Box of the variable, set on all ranks when the variable is present
 * @return 1 if the file holds the variable, else 0, on all ranks
 */
int
wrfinput_var_box (const Box& subdomain_to_read,
                  const std::string& fname,
                  const std::string& NC_name,
                  Box& var_box)
{
    const int ioproc = ParallelDescriptor::IOProcessorNumber();
    int success = 0;
    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
        success = ncf.has_var(NC_name);
        if (success) {
            std::vector<size_t> shape = ncf.var(NC_name).shape();

            // This mirrors the box built by fill_fab_from_arrays, except for the soil
            // variables (see khi below)
            NC_Data_Dims_Type dim_type = wrfinput_dim_type(NC_name);
            int ns1 = 1, ns2 = 1, ns3 = 1;
            if (dim_type == NC_Data_Dims_Type::Time_BT || dim_type == NC_Data_Dims_Type::Time_SL) {
                ns1 = static_cast<int>(shape[1]);
            } else if (dim_type == NC_Data_Dims_Type::Time_SN_WE) {
                ns2 = static_cast<int>(shape[1]);
                ns3 = static_cast<int>(shape[2]);
            } else {
                ns1 = static_cast<int>(shape[1]);
                ns2 = static_cast<int>(shape[2]);
                ns3 = static_cast<int>(shape[3]);
            }
            // A soil variable's first index is the soil layer: every layer is read,
            // also when the file has fewer atmospheric levels than soil layers.
            const bool soil_layers = (dim_type == NC_Data_Dims_Type::Time_SL ||
                                      dim_type == NC_Data_Dims_Type::Time_SL_SN_WE);
            int khi = soil_layers ? ns1-1 : std::min(subdomain_to_read.bigEnd(2), ns1-1);

            var_box = Box(IntVect(0,0,0), IntVect(ns3-1,ns2-1,khi));
            if (NC_name == "PH" || NC_name == "PHB" || NC_name == "W" ||
                NC_name == "C1F" || NC_name == "C2F") {
                var_box.setType(IndexType(IntVect(0,0,1)));
                var_box.setBig(2, khi+1);
            } else if (NC_name == "U" || NC_name == "MAPFAC_U") {
                var_box.setType(IndexType(IntVect(1,0,0)));
            } else if (NC_name == "V" || NC_name == "MAPFAC_V") {
                var_box.setType(IndexType(IntVect(0,1,0)));
            } else if (NC_name == "SH2O" || WRFSurfaceFields::has_soil_layers(NC_name)) {
                // soil variables are staggered in z
                var_box.setType(IndexType(IntVect(0,0,1)));
            }
            var_box.shift(subdomain_to_read.smallEnd());
        }
        ncf.close();
    }
    ParallelDescriptor::Bcast(&success, 1, ioproc);
    if (success) {
        ParallelDescriptor::Bcast(&var_box, 1, ioproc);
    }
    return success;
}

/**
 * Read one region of a wrfinput variable on every rank.  Each rank reads only the part
 * of the file that its own region covers, so no rank ever holds the whole field.
 *
 * Every rank opens the file itself.  So that a large job does not have every rank
 * hitting the file at once, the ranks read in turns, at most max_readers at a time.
 *
 * @param fname Name of the wrfinput file
 * @param NC_name Variable name
 * @param var_box Box of the whole variable, as returned by wrfinput_var_box
 * @param region Part of var_box (same index type) this rank wants; may be empty
 * @param fab Fab we are to fill; on GPU builds it lives in pinned host memory
 * @param max_readers Most ranks reading at once (<= 0 for no limit)
 */
void
read_region_from_wrfinput (const std::string& fname,
                           const std::string& NC_name,
                           const Box& var_box,
                           const Box& region,
                           FArrayBox& fab,
                           int max_readers)
{
    AMREX_ALWAYS_ASSERT(region.ixType() == var_box.ixType());
    const Box bx = region & var_box;

    const int nprocs = ParallelDescriptor::NProcs();
    const int myproc = ParallelDescriptor::MyProc();
    const int nwaves = (max_readers > 0) ? (nprocs + max_readers - 1) / max_readers : 1;

    for (int wave = 0; wave < nwaves; ++wave) {
        if ((myproc % nwaves) == wave && bx.ok()) {
            // Offsets into the file, which indexes from zero at var_box's low corner
            const int ilo = bx.smallEnd(0) - var_box.smallEnd(0);
            const int jlo = bx.smallEnd(1) - var_box.smallEnd(1);
            const int klo = bx.smallEnd(2) - var_box.smallEnd(2);
            const int ni  = bx.length(0);
            const int nj  = bx.length(1);
            const int nk  = bx.length(2);

            // Only the first time is ever used
            std::vector<size_t> start, count;
            NC_Data_Dims_Type dim_type = wrfinput_dim_type(NC_name);
            if (dim_type == NC_Data_Dims_Type::Time_BT || dim_type == NC_Data_Dims_Type::Time_SL) {
                start = {0, size_t(klo)};
                count = {1, size_t(nk)};
            } else if (dim_type == NC_Data_Dims_Type::Time_SN_WE) {
                start = {0, size_t(jlo), size_t(ilo)};
                count = {1, size_t(nj), size_t(ni)};
            } else {
                start = {0, size_t(klo), size_t(jlo), size_t(ilo)};
                count = {1, size_t(nk), size_t(nj), size_t(ni)};
            }

            std::vector<float> buf(bx.numPts());
            {
                auto prev_fpe_except = amrex::disableFPExcept(amrex::FPExcept::all);
                auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
                ncf.var(NC_name).get(buf.data(), start, count);
                ncf.close();
                std::feclearexcept(FE_ALL_EXCEPT);
                amrex::setFPExcept(prev_fpe_except);
            }

#ifdef AMREX_USE_GPU
            fab.resize(bx, 1, The_Pinned_Arena());
#else
            fab.resize(bx, 1);
#endif
            const Array4<Real>& arr = fab.array();
            const Dim3 lo = lbound(bx);
            for (int k = 0; k < nk; ++k) {
                for (int j = 0; j < nj; ++j) {
                    for (int i = 0; i < ni; ++i) {
                        arr(lo.x+i,lo.y+j,lo.z+k) = static_cast<Real>(buf[(size_t(k)*nj + j)*ni + i]);
                    }
                }
            }
        }
        if (nwaves > 1) { ParallelDescriptor::Barrier(); }
    }
}

namespace {

void
bcast_string (std::string& s)
{
    int len = static_cast<int>(s.size());
    ParallelDescriptor::Bcast(&len, 1, ParallelDescriptor::IOProcessorNumber());
    if (!ParallelDescriptor::IOProcessor()) {
        s.resize(static_cast<std::size_t>(len));
    }
    if (len > 0) {
        ParallelDescriptor::Bcast(s.data(), len, ParallelDescriptor::IOProcessorNumber());
    }
}

bool
try_get_int_attr (const ncutils::NCFile& ncf, const std::string& name, int& val)
{
    if (!ncf.has_attr(name)) { return false; }
    std::vector<int> attr;
    ncf.get_attr(name, attr);
    if (attr.empty()) { return false; }
    val = attr[0];
    return true;
}

bool
try_get_double_attr (const ncutils::NCFile& ncf, const std::string& name, double& val)
{
    if (!ncf.has_attr(name)) { return false; }
    std::vector<double> attr;
    ncf.get_attr(name, attr);
    if (attr.empty()) { return false; }
    val = attr[0];
    return true;
}

} // namespace

void
read_wrfinput_hierarchy (const Vector<Vector<std::string>>& nc_init_file,
                         const Vector<IntVect>& ref_ratios,
                         int level0_dom_nz,
                         erf_wrf_nest::WRFNestHierarchy& out)
{
    using namespace erf_wrf_nest;

    const int nlev = static_cast<int>(nc_init_file.size());
    std::vector<std::vector<WRFNestFileMeta>> raw(static_cast<std::size_t>(nlev));

    if (ParallelDescriptor::IOProcessor()) {
        const std::string date_fmt = "%Y-%m-%d_%H:%M:%S";
        for (int lev = 0; lev < nlev; ++lev) {
            raw[lev].resize(nc_init_file[lev].size());
            for (int idx = 0; idx < static_cast<int>(nc_init_file[lev].size()); ++idx) {
                const std::string& fname = nc_init_file[lev][idx];
                WRFNestFileMeta& m = raw[lev][idx];
                m.path = fname;
                m.level = lev;
                m.file_index = idx;

                auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
                int we = 0, sn = 0, bt = 0;
                if (try_get_int_attr(ncf, "WEST-EAST_GRID_DIMENSION", we))   { m.nx = we - 1; }
                if (try_get_int_attr(ncf, "SOUTH-NORTH_GRID_DIMENSION", sn)) { m.ny = sn - 1; }
                if (try_get_int_attr(ncf, "BOTTOM-TOP_GRID_DIMENSION", bt))  { m.nz = bt - 1; }

                int is = 1, js = 1, rr = 1;
                if (try_get_int_attr(ncf, "I_PARENT_START", is))    { m.i_parent_start = is - 1; }
                if (try_get_int_attr(ncf, "J_PARENT_START", js))    { m.j_parent_start = js - 1; }
                if (try_get_int_attr(ncf, "PARENT_GRID_RATIO", rr)) { m.parent_grid_ratio = rr; }

                try_get_double_attr(ncf, "DX", m.dx);
                try_get_double_attr(ncf, "DY", m.dy);

                int gid = -1;
                if (try_get_int_attr(ncf, "GRID_ID", gid) || try_get_int_attr(ncf, "grid_id", gid)) {
                    m.has_grid_id = true;
                    m.grid_id = gid;
                }
                int pid = -1;
                if (try_get_int_attr(ncf, "PARENT_ID", pid) || try_get_int_attr(ncf, "parent_id", pid)) {
                    m.has_parent_id = true;
                    m.parent_id = pid;
                }

                // Prefer Times[0] (matching read_start_time_from_wrfinput), falling back to global attrs.
                std::string date_str;
                if (ncf.has_var("Times")) {
                    auto v = ncf.var("Times");
                    auto shp = v.shape();
                    if (shp.size() == 2 && shp[0] >= 1 && shp[1] >= 19) {
                        std::vector<char> cbuf(shp[1], '\0');
                        v.get(cbuf.data(), {0, 0}, {1, shp[1]});
                        date_str.assign(cbuf.data(), shp[1]);
                        while (!date_str.empty() && (date_str.back() == '\0' || date_str.back() == ' ')) {
                            date_str.pop_back();
                        }
                    }
                }
                if (date_str.empty() && ncf.has_attr("START_DATE")) {
                    date_str = ncf.get_attr("START_DATE");
                }
                if (date_str.empty() && ncf.has_attr("SIMULATION_START_DATE")) {
                    date_str = ncf.get_attr("SIMULATION_START_DATE");
                }
                if (date_str.size() >= 19) {
                    m.start_date = date_str.substr(0, 19);
                    m.start_time = static_cast<double>(getEpochTime(m.start_date, date_fmt));
                    m.has_start_time = true;
                }

                ncf.close();
            }
        }
    }

    // Broadcast raw metadata so all ranks run the exact same deterministic validator.
    for (int lev = 0; lev < nlev; ++lev) {
        const int nfiles = static_cast<int>(nc_init_file[lev].size());
        if (!ParallelDescriptor::IOProcessor()) {
            raw[lev].resize(static_cast<std::size_t>(nfiles));
        }
        for (int idx = 0; idx < nfiles; ++idx) {
            WRFNestFileMeta& m = raw[lev][idx];
            m.path = nc_init_file[lev][idx];
            m.level = lev;
            m.file_index = idx;

            int ibuf[11] = {
                m.nx, m.ny, m.nz,
                m.i_parent_start, m.j_parent_start, m.parent_grid_ratio,
                m.has_grid_id ? 1 : 0, m.grid_id,
                m.has_parent_id ? 1 : 0, m.parent_id,
                m.has_start_time ? 1 : 0
            };
            double dbuf[3] = {m.dx, m.dy, m.start_time};
            ParallelDescriptor::Bcast(ibuf, 11, ParallelDescriptor::IOProcessorNumber());
            ParallelDescriptor::Bcast(dbuf,  3, ParallelDescriptor::IOProcessorNumber());
            bcast_string(m.start_date);

            m.nx = ibuf[0]; m.ny = ibuf[1]; m.nz = ibuf[2];
            m.i_parent_start = ibuf[3]; m.j_parent_start = ibuf[4]; m.parent_grid_ratio = ibuf[5];
            m.has_grid_id = (ibuf[6] != 0); m.grid_id = ibuf[7];
            m.has_parent_id = (ibuf[8] != 0); m.parent_id = ibuf[9];
            m.has_start_time = (ibuf[10] != 0);
            m.dx = dbuf[0]; m.dy = dbuf[1]; m.start_time = dbuf[2];
        }
    }

    std::vector<IntVect> rr_vec(ref_ratios.begin(), ref_ratios.end());
    std::string err;
    if (!build_wrf_nest_hierarchy(raw, rr_vec, level0_dom_nz, out, err)) {
        amrex::Abort(err);
    }
}

bool
read_noahmp_restart_nc_meta (const std::string& path,
                             erf_wrf_nest::NoahmpRestartNcMeta& meta_out,
                             std::string& error)
{
    meta_out = erf_wrf_nest::NoahmpRestartNcMeta{};
    error.clear();
    if (!amrex::FileExists(path)) {
        error = "Noah-MP restart file '" + path + "' does not exist.";
        return false;
    }
    try {
        auto ncf = ncutils::NCFile::open(path, NC_NOWRITE);
        if (!ncf.has_dim("NX") || !ncf.has_dim("NY")) {
            ncf.close();
            error = "Noah-MP restart file '" + path + "' is missing NX/NY dimensions.";
            return false;
        }
        meta_out.nx = static_cast<int>(ncf.dim("NX").len());
        meta_out.ny = static_cast<int>(ncf.dim("NY").len());

        int attr_val = 0;
        if (try_get_int_attr(ncf, "NSOIL", attr_val)) {
            meta_out.has_nsoil = true;
            meta_out.nsoil = attr_val;
        }
        if (try_get_int_attr(ncf, "NSNOW", attr_val)) {
            meta_out.has_nsnow = true;
            meta_out.nsnow = attr_val;
        }

        int lo_x = 0, lo_y = 0, hi_x = -1, hi_y = -1;
        if (try_get_int_attr(ncf, "ERF_NEST_LO_X", lo_x) &&
            try_get_int_attr(ncf, "ERF_NEST_LO_Y", lo_y) &&
            try_get_int_attr(ncf, "ERF_NEST_HI_X", hi_x) &&
            try_get_int_attr(ncf, "ERF_NEST_HI_Y", hi_y)) {
            meta_out.has_identity = true;
            meta_out.lo_x = lo_x;
            meta_out.lo_y = lo_y;
            meta_out.hi_x = hi_x;
            meta_out.hi_y = hi_y;

            int xoff = 0, yoff = 0;
            if (try_get_int_attr(ncf, "ERF_NEST_XOFFSET", xoff) &&
                try_get_int_attr(ncf, "ERF_NEST_YOFFSET", yoff)) {
                meta_out.has_offsets = true;
                meta_out.xoffset = xoff;
                meta_out.yoffset = yoff;
            }
            int gid = -1;
            if (try_get_int_attr(ncf, "ERF_NEST_GRID_ID", gid)) {
                meta_out.grid_id = gid;
            }
            if (ncf.has_attr("ERF_NEST_ANCESTRY")) {
                std::string ancestry_str = ncf.get_attr("ERF_NEST_ANCESTRY");
                if (ancestry_str != "-") { meta_out.ancestry = std::move(ancestry_str); }
            }
        }

        ncf.close();
        return true;
    } catch (const std::exception& ex) {
        error = "Failed to inspect Noah-MP restart file '" + path + "': " + ex.what();
        return false;
    }
}

bool
write_noahmp_restart_nc_identity (const std::string& path,
                                  const erf_wrf_nest::NoahmpRestartEntry& entry,
                                  std::string& error)
{
    error.clear();
    try {
        auto ncf = ncutils::NCFile::open(path, NC_WRITE);
        ncf.enter_def_mode();
        ncf.put_attr("ERF_NEST_LO_X",    std::vector<int>{entry.lo_x});
        ncf.put_attr("ERF_NEST_LO_Y",    std::vector<int>{entry.lo_y});
        ncf.put_attr("ERF_NEST_HI_X",    std::vector<int>{entry.hi_x});
        ncf.put_attr("ERF_NEST_HI_Y",    std::vector<int>{entry.hi_y});
        ncf.put_attr("ERF_NEST_XOFFSET", std::vector<int>{entry.xoffset});
        ncf.put_attr("ERF_NEST_YOFFSET", std::vector<int>{entry.yoffset});
        ncf.put_attr("ERF_NEST_GRID_ID", std::vector<int>{entry.grid_id});
        ncf.put_attr("ERF_NEST_ANCESTRY", entry.ancestry.empty() ? std::string("-") : entry.ancestry);
        ncf.exit_def_mode();
        ncf.close();
        return true;
    } catch (const std::exception& ex) {
        error = "Failed to stamp nest identity on Noah-MP restart file '" + path + "': " + ex.what();
        return false;
    }
}

bool
verify_noahmp_restart_nc_active_cells (const std::string& path,
                                       const erf_wrf_nest::NoahmpRestartEntry& entry,
                                       const BoxArray& active_grids,
                                       std::string& error)
{
    error.clear();
    try {
        auto ncf = ncutils::NCFile::open(path, NC_NOWRITE);
        if (!ncf.has_var("TSK")) {
            ncf.close();
            error = "NoahMP restart NetCDF payload '" + path +
                    "' is missing required variable 'TSK' while validating legacy V1 cropped active grids.";
            return false;
        }
        auto var = ncf.var("TSK");
        const auto shp = var.shape(); // C-order: (NY, NX)
        if (shp.size() != 2 ||
            static_cast<int>(shp[0]) != entry.ny ||
            static_cast<int>(shp[1]) != entry.nx) {
            ncf.close();
            error = "NoahMP restart NetCDF payload '" + path +
                    "' has unexpected TSK shape while validating legacy V1 cropped active grids.";
            return false;
        }

        const int full_lo_x = entry.xoffset;
        const int full_lo_y = entry.yoffset;
        const int full_hi_x = entry.xoffset + entry.nx - 1;
        const int full_hi_y = entry.yoffset + entry.ny - 1;

        int checked_boxes = 0;
        for (int bi = 0; bi < static_cast<int>(active_grids.size()); ++bi) {
            const Box& b = active_grids[bi];
            if (b.smallEnd(0) < full_lo_x || b.bigEnd(0) > full_hi_x ||
                b.smallEnd(1) < full_lo_y || b.bigEnd(1) > full_hi_y) {
                continue;
            }
            ++checked_boxes;
            const std::size_t y0 = static_cast<std::size_t>(b.smallEnd(1) - entry.yoffset);
            const std::size_t x0 = static_cast<std::size_t>(b.smallEnd(0) - entry.xoffset);
            const std::size_t ny_b = static_cast<std::size_t>(b.length(1));
            const std::size_t nx_b = static_cast<std::size_t>(b.length(0));
            std::vector<double> buf(ny_b * nx_b, 0.0);
            var.get(buf.data(), {y0, x0}, {ny_b, nx_b});
            for (double v : buf) {
                if (!std::isfinite(v) || v <= 0.0 || v >= 1.0e20) {
                    ncf.close();
                    error = "Legacy V1 NoahMP restart NetCDF payload '" + path +
                            "' has unpopulated/fill cells inside saved checkpoint active footprint " +
                            erf_wrf_nest::format_footprint(entry.lo_x, entry.lo_y, entry.hi_x, entry.hi_y) +
                            " at level " + std::to_string(entry.level) +
                            "; checkpoint grids do not match the written Noah-MP crop.";
                    return false;
                }
            }
        }
        ncf.close();
        if (checked_boxes == 0) {
            error = "No saved checkpoint grid boxes fell inside legacy V1 NoahMP restart payload '" +
                    path + "' at level " + std::to_string(entry.level) + ".";
            return false;
        }
        return true;
    } catch (const std::exception& ex) {
        error = "Failed to verify active cells in legacy V1 NoahMP restart file '" +
                path + "': " + ex.what();
        return false;
    }
}
#endif // ERF_USE_NETCDF
