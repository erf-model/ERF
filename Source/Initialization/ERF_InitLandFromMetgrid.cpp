/**
 * \file ERF_InitLandFromMetgrid.cpp
 *
 * Build the land surface model's initial state from a met_em file, and fill SLM's from it.
 *
 * The land surface models' real-data initialization was written against the fields real.exe
 * puts in a wrfinput file (TSLB, SMOIS, DZS, ZS, IVGTYP, ISLTYP, TSK, VEGFRA, SHDMIN, SHDMAX,
 * LAI, ...); see SLM::wrfinput_map and SLM::init_wrfinput_vars.  A met_em file holds the raw
 * ingredients real.exe builds those from, so build_land_state_from_metgrid does exactly what
 * real.exe does with them, and init_lsm_from_metgrid hands SLM the result in the same form,
 * with real.exe's land mask, so that it takes exactly the path it takes for a wrfinput run.
 */
#include "ERF.H"
#include "ERF_Constants.H"
#include "ERF_LandSurface.H"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <map>
#include <regex>

using namespace amrex;

#ifdef ERF_USE_NETCDF

#include "ERF_NCInterface.H"
#include "ERF_MetgridLandUtils.H"

namespace {

// The Noah soil layers real.exe writes to wrfinput
using metgrid_land::nsoil_noah;
using metgrid_land::dzs_noah;
using metgrid_land::zs_noah;

// One soil layer of a met_em file, e.g. ST010040 is the layer from 10 to 40 cm.
struct MetgridSoilLayer {
    int top_cm;
    int bot_cm;
};

// Name of the met_em variable holding the given soil layer, e.g. ("ST", {10,40}) -> "ST010040"
std::string
soil_layer_name (const std::string& prefix, const MetgridSoilLayer& layer)
{
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%s%03d%03d", prefix.c_str(), layer.top_cm, layer.bot_cm);
    return std::string(buf);
}

//
// Find the soil layers in a met_em file.  Which layers are present depends on the source
// dataset (GFS gives 0-10, 10-40, 40-100 and 100-200 cm; ERA5 gives 0-7, 7-28, 28-100 and
// 100-289 cm), so they are discovered from the variable names rather than assumed.  The
// temperature and moisture layers must be the same.  Read on the I/O rank and broadcast.
//
Vector<MetgridSoilLayer>
find_metgrid_soil_layers (const std::string& fname)
{
    Vector<int> depths;
    if (ParallelDescriptor::IOProcessor()) {
        std::map<std::pair<int,int>, int> found; // (top,bot) -> bit 1 for ST, bit 2 for SM
        const std::regex layer_re("^(ST|SM)([0-9]{3})([0-9]{3})$");
        auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
        for (const auto& var : ncf.all_vars()) {
            std::smatch m;
            const std::string name = var.name();
            if (std::regex_match(name, m, layer_re)) {
                const auto key = std::make_pair(std::stoi(m[2].str()), std::stoi(m[3].str()));
                found[key] |= (m[1].str() == "ST") ? 1 : 2;
            }
        }
        ncf.close();
        for (const auto& [key, bits] : found) {
            if (bits != 3) {
                Abort("build_land_state_from_metgrid: " + fname + " has soil " +
                      std::string((bits == 1) ? "temperature" : "moisture") + " for the layer " +
                      std::to_string(key.first) + "-" + std::to_string(key.second) +
                      " cm but not soil " + std::string((bits == 1) ? "moisture" : "temperature"));
            }
            depths.push_back(key.first);
            depths.push_back(key.second);
        }
    }

    int n = depths.size();
    ParallelDescriptor::Bcast(&n, 1, ParallelDescriptor::IOProcessorNumber());
    depths.resize(n);
    if (n > 0) {
        ParallelDescriptor::Bcast(depths.data(), n, ParallelDescriptor::IOProcessorNumber());
    }

    // std::map iterates in order of increasing top depth
    Vector<MetgridSoilLayer> layers;
    for (int i = 0; i < n; i += 2) {
        layers.push_back({depths[i], depths[i+1]});
    }
    return layers;
}

// The shape of a met_em variable: (Time, south_north, west_east) for a 2D field, or
// (Time, nz, south_north, west_east) with nz months or categories
struct MetgridVar {
    int found = 0;
    int nz = 1;
    int ny = 0;
    int nx = 0;
};

// The shapes of the given met_em variables, read on the I/O rank and broadcast
Vector<MetgridVar>
metgrid_var_info (const std::string& fname, const Vector<std::string>& names)
{
    const int n = names.size();
    Vector<int> info(4*n, 0);
    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
        for (int i = 0; i < n; ++i) {
            if (!ncf.has_var(names[i])) { continue; }
            const std::vector<size_t> shape = ncf.var(names[i]).shape();
            if (shape.size() == 3) {
                info[4*i]   = 1;
                info[4*i+1] = 1;
                info[4*i+2] = static_cast<int>(shape[1]);
                info[4*i+3] = static_cast<int>(shape[2]);
            } else if (shape.size() == 4) {
                info[4*i]   = 1;
                info[4*i+1] = static_cast<int>(shape[1]);
                info[4*i+2] = static_cast<int>(shape[2]);
                info[4*i+3] = static_cast<int>(shape[3]);
            } else {
                Abort("build_land_state_from_metgrid: " + names[i] + " in " + fname + " has " +
                      std::to_string(shape.size()) + " dimensions; expected 3 or 4");
            }
        }
        ncf.close();
    }
    ParallelDescriptor::Bcast(info.data(), 4*n, ParallelDescriptor::IOProcessorNumber());

    Vector<MetgridVar> vars(n);
    for (int i = 0; i < n; ++i) {
        vars[i] = {info[4*i], info[4*i+1], info[4*i+2], info[4*i+3]};
    }
    return vars;
}

//
// Read the columns of a met_em variable over region (a box in the level's index space, one
// cell in z) into fab, whose k index is the month or category.  The file's (0,0) is the
// cell file_lo.  At most max_readers ranks read the file at the same time, as in
// read_region_from_wrfinput.  A rank with an empty region reads nothing, but every rank
// must call this.
//
void
read_metgrid_region (const std::string& fname, const std::string& name, const MetgridVar& var,
                     const IntVect& file_lo, const Box& region, FArrayBox& fab, int max_readers)
{
    const int nprocs = ParallelDescriptor::NProcs();
    const int myproc = ParallelDescriptor::MyProc();
    const int nwaves = (max_readers > 0) ? (nprocs + max_readers - 1) / max_readers : 1;

    for (int wave = 0; wave < nwaves; ++wave) {
        if ((myproc % nwaves) == wave && region.ok()) {
            const int ilo = region.smallEnd(0) - file_lo[0];
            const int jlo = region.smallEnd(1) - file_lo[1];
            const int ni  = region.length(0);
            const int nj  = region.length(1);
            const int nk  = var.nz;

            // Only the first time is ever used
            std::vector<size_t> start, count;
            if (var.nz == 1) {
                start = {0, size_t(jlo), size_t(ilo)};
                count = {1, size_t(nj), size_t(ni)};
            } else {
                start = {0, 0, size_t(jlo), size_t(ilo)};
                count = {1, size_t(nk), size_t(nj), size_t(ni)};
            }

            std::vector<float> buf(size_t(ni) * nj * nk);
            {
                auto prev_fpe_except = amrex::disableFPExcept(amrex::FPExcept::all);
                auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
                ncf.var(name).get(buf.data(), start, count);
                ncf.close();
                std::feclearexcept(FE_ALL_EXCEPT);
                amrex::setFPExcept(prev_fpe_except);
            }

            Box bx = region;
            bx.setRange(2, 0, nk);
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
                        arr(lo.x+i,lo.y+j,k) = static_cast<Real>(buf[(size_t(k)*nj + j)*ni + i]);
                    }
                }
            }
        }
        if (nwaves > 1) { ParallelDescriptor::Barrier(); }
    }
}

//
// Fill the ghost cells of a 2D field: across grids and periodic faces from the valid cells,
// and outside the domain with the value of the nearest cell inside it, as init_from_metgrid
// fills them
//
template <class MF>
void
fill_2d_ghost_cells (MF& mf, const Geometry& geom)
{
    mf.FillBoundary(geom.periodicity());
    const Box& domain = geom.Domain();
    const int i_lo = domain.smallEnd(0), i_hi = domain.bigEnd(0);
    const int j_lo = domain.smallEnd(1), j_hi = domain.bigEnd(1);
    const bool per_x = geom.isPeriodic(0), per_y = geom.isPeriodic(1);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto& arr = mf.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int li = per_x ? i : amrex::min(amrex::max(i, i_lo), i_hi);
            const int lj = per_y ? j : amrex::min(amrex::max(j, j_lo), j_hi);
            if (li != i || lj != j) { arr(i,j,k) = arr(li,lj,k); }
        });
    }
}

} // namespace

/**
 * Build the land fields real.exe would write to wrfinput at this level from a met_em file,
 * doing exactly what real.exe (WRF v4.7.1) does with sf_surface_physics = 4 (Noah-MP),
 * num_soil_layers = 4 and the namelist defaults; see metgrid_land::real_land_column for the
 * steps, and ERF issue #5514 for the specification.  The fields, named as in wrfinput:
 *
 *   TSK, TMN, SST, SEAICE, LANDMASK, XLAND, LU_INDEX, IVGTYP, ISLTYP   from real_land_column
 *   TSLB, SMOIS    the soil temperature and moisture of the Noah layers, also from it
 *   DZS, ZS        the thicknesses and depths of the Noah layers: 0.1, 0.3, 0.6 and 1.0 m
 *   VEGFRA         GREENFRAC interpolated to the date, in percent (0 on land ice)
 *   SHDMIN/SHDMAX  the smallest and largest monthly GREENFRAC, in percent
 *   LAI            LAI12M interpolated to the date
 *   SNOW, SNOWH    from the file; either one is made from the other (5:1) if missing, and
 *                  both are 0 if both are
 *   SNOWC          1 where SNOW >= 10 kg/m2, else 0
 *   CANWAT         0
 *   HGT, XLAT, XLONG, and MAPFAC_MX and MAPFAC_MY where the file has them
 *
 * Where real.exe would stop, so does this.  Each rank reads and builds only the columns of
 * its own boxes at the level.
 *
 * @param lev   Integer specifying the current level
 * @param fname Path to this level's met_em file for the initial time
 * @param date  The date of that file, as "YYYY-MM-DD_hh:mm:ss"
 * @return      The fields over this rank's columns, and the file's land use categories
 */
metgrid_land::LandState
ERF::build_land_state_from_metgrid (int lev, const std::string& fname, const std::string& date)
{
    metgrid_land::LandState state;

    const Vector<MetgridSoilLayer> layers = find_metgrid_soil_layers(fname);
    if (layers.empty()) {
        Abort("build_land_state_from_metgrid: " + fname + " has no soil temperature or moisture "
              "layers (variables ST<top><bottom> and SM<top><bottom>, depths in cm)");
    }
    const int nlay = layers.size();

    metgrid_land::RealLandSettings settings;
    Print() << "  met_em soil layers (cm):";
    for (int m = 0; m < nlay; ++m) {
        // real.exe takes the midpoint of each layer in whole cm
        settings.z_layers.push_back(Real((layers[m].top_cm + layers[m].bot_cm) / 2) / Real(100.));
        Print() << " " << layers[m].top_cm << "-" << layers[m].bot_cm;
    }
    Print() << std::endl;

    // The category numbers from the file's global attributes; ISLAKE is missing from data
    // without a lake category
    {
        Vector<int> cats = {-1, -1, -1, -1};
        const Vector<std::string> cat_names = {"ISWATER", "ISLAKE", "ISICE", "ISOILWATER"};
        std::string mminlu;
        if (ParallelDescriptor::IOProcessor()) {
            auto ncf = ncutils::NCFile::open(fname, NC_NOWRITE);
            for (int c = 0; c < 4; ++c) {
                if (ncf.has_attr(cat_names[c])) {
                    std::vector<int> attr;
                    ncf.get_attr(cat_names[c], attr);
                    cats[c] = attr[0];
                } else if (c != 1) {
                    Abort("build_land_state_from_metgrid: " + fname + " has no global attribute " +
                          cat_names[c]);
                }
            }
            if (ncf.has_attr("MMINLU")) { mminlu = ncf.get_attr("MMINLU"); }
            ncf.close();
        }
        ParallelDescriptor::Bcast(cats.data(), 4, ParallelDescriptor::IOProcessorNumber());
        settings.iswater    = cats[0];
        settings.islake     = cats[1];
        settings.isice      = cats[2];
        settings.isoilwater = cats[3];
        // Only the I/O rank reads it, which is the only rank that reports it
        state.mminlu = mminlu;
    }

    //
    // The met_em fields, with their shapes: the required ones, the soil layers, and the
    // optional ones
    //
    enum { i_lmask = 0, i_skin, i_luindex, i_sctdom, i_soiltemp, i_hgt, i_xlat, i_xlong,
           i_green, i_lai12m, i_first_layer };
    Vector<std::string> names = {"LANDMASK", "SKINTEMP", "LU_INDEX", "SCT_DOM", "SOILTEMP",
                                 "HGT_M", "XLAT_M", "XLONG_M", "GREENFRAC", "LAI12M"};
    for (int m = 0; m < nlay; ++m) {
        names.push_back(soil_layer_name("ST", layers[m]));
        names.push_back(soil_layer_name("SM", layers[m]));
    }
    const int n_required = names.size();
    const int i_sst = names.size();
    for (const char* name : {"SST", "SEAICE", "SOILHGT", "TAVGSFC", "SNOW", "SNOWH",
                             "MAPFAC_MX", "MAPFAC_MY", "TT", "LANDUSEF"}) {
        names.push_back(name);
    }
    const int i_seaice = i_sst + 1, i_soilhgt = i_sst + 2, i_tavgsfc = i_sst + 3;
    const int i_snow = i_sst + 4, i_snowh = i_sst + 5, i_msfx = i_sst + 6, i_msfy = i_sst + 7;
    const int i_tt = i_sst + 8, i_landusef = i_sst + 9;

    const Vector<MetgridVar> vars = metgrid_var_info(fname, names);
    for (int i = 0; i < n_required; ++i) {
        if (!vars[i].found) {
            Abort("build_land_state_from_metgrid: " + names[i] + " was not found in " + fname +
                  "; it is required to build the land state from met_em files");
        }
    }
    if (vars[i_green].nz != 12 || vars[i_lai12m].nz != 12) {
        Abort("build_land_state_from_metgrid: GREENFRAC and LAI12M in " + fname + " must have 12 months");
    }
    settings.have_sst     = vars[i_sst    ].found;
    settings.have_soilhgt = vars[i_soilhgt].found;
    settings.have_tavgsfc = vars[i_tavgsfc].found;
    const bool have_seaice = vars[i_seaice].found;
    const bool have_snow   = vars[i_snow  ].found;
    const bool have_snowh  = vars[i_snowh ].found;
    const bool have_msf    = vars[i_msfx].found && vars[i_msfy].found;

    // The surface air temperature and the land use fractions are used only with TAVGSFC or
    // data without a lake category
    const bool need_t2 = settings.have_tavgsfc || settings.islake < 0;
    const bool need_landusef_water = settings.islake < 0;
    const bool need_landusef_lake  = settings.have_tavgsfc && settings.islake >= 0;
    if (need_t2 && !vars[i_tt].found) {
        Abort("build_land_state_from_metgrid: TT was not found in " + fname);
    }
    if ((need_landusef_water || need_landusef_lake) && !vars[i_landusef].found) {
        Abort("build_land_state_from_metgrid: LANDUSEF was not found in " + fname);
    }
    const bool need_landusef = need_landusef_water || need_landusef_lake;
    if (need_landusef_water && vars[i_landusef].nz < settings.iswater) {
        Abort("build_land_state_from_metgrid: LANDUSEF in " + fname + " has no category ISWATER");
    }
    if (need_landusef_lake && vars[i_landusef].nz < settings.islake) {
        Abort("build_land_state_from_metgrid: LANDUSEF in " + fname + " has no category ISLAKE");
    }

    // The file covers this level's domain, its (0,0) at the domain's low corner, as for the
    // atmospheric fields in init_from_metgrid
    const Box& domain = boxes_at_level[lev][0];
    const IntVect file_lo = domain.smallEnd();
    for (int i = 0; i < static_cast<int>(names.size()); ++i) {
        if (vars[i].found && (vars[i].nx < domain.length(0) || vars[i].ny < domain.length(1))) {
            Abort("build_land_state_from_metgrid: " + names[i] + " in " + fname + " is " +
                  std::to_string(vars[i].nx) + " x " + std::to_string(vars[i].ny) +
                  ", smaller than level " + std::to_string(lev) + "'s " +
                  std::to_string(domain.length(0)) + " x " + std::to_string(domain.length(1)));
        }
    }

    //
    // The columns this rank needs: those of its boxes at the level (the LSM fields are 2D
    // slabs of the same grids), and the bounding box of them, which is what it reads
    //
    Vector<Box> my_columns;
    Box region;
    for (MFIter mfi(grids[lev], dmap[lev]); mfi.isValid(); ++mfi) {
        Box b = mfi.validbox();
        b.setRange(2, 0, 1);
        b &= makeSlab(domain, 2, 0);
        if (!b.ok()) { continue; }
        my_columns.push_back(b);
        region = region.ok() ? region.minBox(b) : b;
    }

    int max_readers = 256;
    {
        ParmParse pp("erf");
        pp.query("metgrid_max_readers", max_readers);
    }

    Vector<FArrayBox> NC_fab(names.size());
    for (int i = 0; i < static_cast<int>(names.size()); ++i) {
        bool read = vars[i].found;
        if (i == i_tt)       { read = need_t2; }
        if (i == i_landusef) { read = need_landusef; }
        if (read) {
            read_metgrid_region(fname, names[i], vars[i], file_lo, region, NC_fab[i], max_readers);
        }
    }

    // read_from_metgrid gives every rank the date
    int m0 = 0, m1 = 0, n0 = 0, n1 = 0;
    metgrid_land::monthly_interp_weights(date, m0, m1, n0, n1);
    Print() << "  monthly fields interpolated between months " << m0+1 << " and " << m1+1
            << " with weights " << n0 << " and " << n1 << " days" << std::endl;

    //
    // Build the wrfinput fields on the host over this rank's region.  The soil fields have
    // one component per layer, with k = 0 the top layer as in wrfinput.
    //
    Arena* arena = The_Arena();
#ifdef AMREX_USE_GPU
    // Make sure these live on the CPU, where they are filled, and on the GPU, where they
    // are copied from
    arena = The_Pinned_Arena();
#endif
    const Box bx2d = region;
    Box bxsoil = bx2d; bxsoil.setRange(2, 0, nsoil_noah);

    // A rank with no boxes here has empty fields, which it never reads
    const bool have_region = region.ok();
    std::map<std::string, FArrayBox>& wrf = state.fields;
    Vector<std::string> names2d = {"TSK", "TMN", "SST", "SEAICE", "LANDMASK", "XLAND", "LU_INDEX",
                                   "IVGTYP", "ISLTYP", "VEGFRA", "SHDMIN", "SHDMAX", "LAI",
                                   "SNOW", "SNOWH", "SNOWC", "CANWAT", "HGT", "XLAT", "XLONG"};
    if (have_msf) {
        names2d.push_back("MAPFAC_MX");
        names2d.push_back("MAPFAC_MY");
    }
    for (const auto& name : names2d) {
        if (have_region) { wrf[name].resize(bx2d, 1, arena); wrf[name].setVal<RunOn::Host>(zero); }
        else { wrf[name]; }
    }
    for (const char* name : {"TSLB", "SMOIS", "DZS", "ZS"}) {
        if (have_region) { wrf[name].resize(bxsoil, 1, arena); wrf[name].setVal<RunOn::Host>(zero); }
        else { wrf[name]; }
    }

    // The output fields, looked up once
    std::map<std::string, Array4<Real>> o;
    if (have_region) {
        for (auto& [name, fab] : wrf) { o[name] = fab.array(); }
    }
    const auto tsk = o["TSK"], tmn = o["TMN"], sst = o["SST"], seaice = o["SEAICE"];
    const auto landmask = o["LANDMASK"], xland = o["XLAND"], lu_index = o["LU_INDEX"];
    const auto ivgtyp = o["IVGTYP"], isltyp = o["ISLTYP"], vegfra = o["VEGFRA"];
    const auto shdmin = o["SHDMIN"], shdmax = o["SHDMAX"], lai = o["LAI"];
    const auto snow_o = o["SNOW"], snowh_o = o["SNOWH"], snowc = o["SNOWC"], canwat = o["CANWAT"];
    const auto hgt = o["HGT"], xlat = o["XLAT"], xlong = o["XLONG"];
    const auto msfx = o["MAPFAC_MX"], msfy = o["MAPFAC_MY"];
    const auto tslb = o["TSLB"], smois = o["SMOIS"], dzs = o["DZS"], zs = o["ZS"];

    // The met_em fields that are read
    Vector<Array4<const Real>> nc(names.size());
    for (int n = 0; n < static_cast<int>(names.size()); ++n) {
        if (NC_fab[n].isAllocated()) { nc[n] = NC_fab[n].const_array(); }
    }
    const auto green  = nc[i_green];
    const auto lai12m = nc[i_lai12m];

    metgrid_land::RealLandInput  in;
    metgrid_land::RealLandOutput out;
    in.st.resize(nlay);
    in.sm.resize(nlay);

    // What real.exe reports changing, over the columns this rank owns
    enum { c_small_moisture = 0, c_fake_soil_temp, c_ice, c_forced_land, c_forced_water,
           c_soil_cat, c_count };
    Vector<Long> counts(c_count, 0);

    for (const Box& b : my_columns) {
        const auto lo = lbound(b);
        const auto hi = ubound(b);
        for (int j = lo.y; j <= hi.y; ++j) {
        for (int i = lo.x; i <= hi.x; ++i) {
            auto get = [&] (int n) { return nc[n](i,j,0); };

            // The monthly fields
            Real gmin = green(i,j,0), gmax = green(i,j,0);
            for (int m = 1; m < 12; ++m) {
                gmin = std::min(gmin, green(i,j,m));
                gmax = std::max(gmax, green(i,j,m));
            }
            const Real nsum = Real(n0 + n1);
            in.vegfra = (green(i,j,m1) * Real(n1) + green(i,j,m0) * Real(n0)) / nsum * Real(100.);
            lai(i,j,0) = (lai12m(i,j,m1) * Real(n1) + lai12m(i,j,m0) * Real(n0)) / nsum;
            shdmin(i,j,0) = gmin * Real(100.);
            shdmax(i,j,0) = gmax * Real(100.);

            // Snow
            Real snow = zero, snowh = zero;
            if (have_snow && have_snowh) { snow = get(i_snow); snowh = get(i_snowh); }
            else if (have_snowh)         { snowh = get(i_snowh); snow = snowh * Real(1000.) / Real(5.); }
            else if (have_snow)          { snow = get(i_snow); snowh = snow / Real(1000.) * Real(5.); }
            snow_o(i,j,0) = snow;
            snowh_o(i,j,0) = snowh;
            snowc(i,j,0) = (snow >= Real(10.)) ? one : zero;

            // The column through real.exe's processing
            in.landmask = get(i_lmask);
            in.lu_index = get(i_luindex);
            in.sct_dom  = get(i_sctdom);
            in.skintemp = get(i_skin);
            in.soiltemp = get(i_soiltemp);
            in.hgt      = get(i_hgt);
            in.soilhgt  = settings.have_soilhgt ? get(i_soilhgt) : zero;
            in.sst      = settings.have_sst     ? get(i_sst)     : zero;
            in.seaice   = have_seaice           ? get(i_seaice)  : zero;
            in.tavgsfc  = settings.have_tavgsfc ? get(i_tavgsfc) : zero;
            in.t2       = need_t2 ? get(i_tt) : zero; // level 0 of TT is the surface
            in.landusef_water = need_landusef_water ? nc[i_landusef](i,j,settings.iswater-1) : zero;
            in.landusef_lake  = need_landusef_lake  ? nc[i_landusef](i,j,settings.islake -1) : zero;
            for (int m = 0; m < nlay; ++m) {
                in.st[m] = get(i_first_layer + 2*m);
                in.sm[m] = get(i_first_layer + 2*m + 1);
            }

            const metgrid_land::RealLandError err = metgrid_land::real_land_column(settings, in, out);
            if (err != metgrid_land::RealLandError::none) {
                Abort("build_land_state_from_metgrid: at (i,j) = (" + std::to_string(i) + "," +
                      std::to_string(j) + ") of level " + std::to_string(lev) + " in " + fname +
                      ": " + metgrid_land::real_land_error_message(err) + ", where real.exe would stop");
            }

            tsk(i,j,0) = out.tsk;
            tmn(i,j,0) = out.tmn;
            sst(i,j,0) = out.sst;
            seaice(i,j,0) = out.xice;
            landmask(i,j,0) = out.landmask;
            xland(i,j,0) = out.xland;
            lu_index(i,j,0) = Real(out.lu_index);
            ivgtyp(i,j,0) = Real(out.ivgtyp);
            isltyp(i,j,0) = Real(out.isltyp);
            vegfra(i,j,0) = out.vegfra;
            canwat(i,j,0) = zero;
            hgt(i,j,0) = get(i_hgt);
            xlat(i,j,0) = get(i_xlat);
            xlong(i,j,0) = get(i_xlong);
            if (have_msf) {
                msfx(i,j,0) = get(i_msfx);
                msfy(i,j,0) = get(i_msfy);
            }
            for (int k = 0; k < nsoil_noah; ++k) {
                tslb(i,j,k) = out.tslb[k];
                smois(i,j,k) = out.smois[k];
                dzs(i,j,k) = dzs_noah[k];
                zs(i,j,k) = zs_noah[k];
            }

            counts[c_small_moisture] += out.small_moisture;
            counts[c_fake_soil_temp] += out.fake_soil_temp;
            counts[c_ice]            += out.became_ice;
            counts[c_forced_land]    += out.forced_land;
            counts[c_forced_water]   += out.forced_water;
            counts[c_soil_cat]       += out.soil_cat_forced;
            out = metgrid_land::RealLandOutput{};
        }
        }
    }

    ParallelDescriptor::ReduceLongSum(counts.data(), c_count);
    const std::pair<int, const char*> reports[] = {
        {c_soil_cat,       "soil categories changed to match LANDMASK (to category 8 over land, soil water over water)"},
        {c_small_moisture, "land points with soil moisture below 0.005, set to 0.005"},
        {c_fake_soil_temp, "land points with an unreasonable soil temperature, made from TSK and TMN"},
        {c_ice,            "points made land ice (sea ice, or water below 100 K)"},
        {c_forced_land,    "points set to land, their categories not matching LANDMASK"},
        {c_forced_water,   "points set to water, their categories not matching LANDMASK"}};
    for (const auto& [c, what] : reports) {
        if (counts[c] > 0) { Print() << "  " << counts[c] << " " << what << std::endl; }
    }

    return state;
}

/**
 * Fill the SLM inputs at this level from a met_em file, with the fields real.exe would write
 * to wrfinput (build_land_state_from_metgrid).  SLM then makes its own conversions from these
 * fields in SLM::init_wrfinput_vars, as it does for a wrfinput run.
 *
 * @param lev   Integer specifying the current level
 * @param fname Path to this level's met_em file for the initial time
 * @param date  The date of that file, as "YYYY-MM-DD_hh:mm:ss"
 * @return      The fields built from the file over this rank's columns
 */
metgrid_land::LandState
ERF::init_lsm_from_metgrid (int lev, const std::string& fname, const std::string& date)
{
    AMREX_ALWAYS_ASSERT(solverChoice.lsm_type == LandSurfaceType::SLM);

    Print() << "Initializing SLM at level " << lev << " from the land fields in " << fname << std::endl;

    // SLM's layers must be the Noah layers we interpolate to
    {
        const int nsoil = lsm.Get_Lsm_Geom(lev).Domain().length(2);
        const auto& soil_dz = lsm.get_model_lev<SLM>(lev)->get_soil_dz();
        bool match = (nsoil == nsoil_noah) && (static_cast<int>(soil_dz.size()) == nsoil_noah);
        for (int k = 0; match && k < nsoil_noah; ++k) {
            match = std::fabs(soil_dz[k] - dzs_noah[k]) < Real(1.e-6);
        }
        if (!match) {
            Abort("init_lsm_from_metgrid: SLM initialized from met_em files uses the 4 Noah "
                  "soil layers that real.exe writes to wrfinput; set slm.nsoil = 4 and "
                  "slm.soil_dz = 0.1 0.3 0.6 1.0");
        }
    }

    metgrid_land::LandState state = build_land_state_from_metgrid(lev, fname, date);
    const std::map<std::string, FArrayBox>& wrf = state.fields;

    if (ParallelDescriptor::IOProcessor() && !state.mminlu.empty() &&
        state.mminlu.find("MODIS") == std::string::npos) {
        Warning("init_lsm_from_metgrid: " + fname + " uses the land use categories " + state.mminlu +
                "; SLM's vegetation tables assume the MODIS categories");
    }

    //
    // Copy into the LSM's input fields, as init_from_wrfinput does: the soil layers go to
    // LSM levels k = -1 (top) down to -nsoil, and the 2D fields to the top level.
    //
    for (const auto& [wrfname, lsmname] : lsm.Get_WRFInputNames()) {
        auto it = wrf.find(wrfname);
        if (it == wrf.end()) {
            Abort("init_lsm_from_metgrid: SLM expects the wrfinput field " + wrfname +
                  ", which is not built from met_em files");
        }
        const FArrayBox& src = it->second;
        const int nk = src.box().length(2);

        int lsm_idx = lsm.Get_DataIdx(lev, lsmname);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lsm_idx != -1, "LSM variable mapping invalid!");
        AMREX_ALWAYS_ASSERT(lsm_data[lev][lsm_idx]);

        for (MFIter mfi(*lsm_data[lev][lsm_idx], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box tbx = mfi.tilebox();
            const int lsm_khi = tbx.bigEnd(2);
            tbx.setRange(2, 0, nk);
            AMREX_ALWAYS_ASSERT(src.box().contains(tbx));
            const Array4<      Real>& dst_arr = lsm_data[lev][lsm_idx]->array(mfi);
            const Array4<const Real>& src_arr = src.const_array();
            ParallelFor(tbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                dst_arr(i,j,lsm_khi-k) = src_arr(i,j,k);
            });
        }
        lsm_data[lev][lsm_idx]->FillBoundary(geom[lev].periodicity());
    }

    //
    // The land mask at the initial time is real.exe's, as for a wrfinput run, rather than the
    // file's: real.exe makes lakes water, and can turn sea ice into land and resolve points
    // where the categories disagree with LANDMASK.  Ghost cells outside the domain take the
    // value of the nearest cell inside it, as init_from_metgrid fills them.
    //
    AMREX_ALWAYS_ASSERT(lmask_lev[lev][0]);
    iMultiFab& lmask = *lmask_lev[lev][0];
    const FArrayBox& landmask = wrf.at("LANDMASK");
    for (MFIter mfi(lmask); mfi.isValid(); ++mfi) {
        const Box bx = mfi.validbox();
        AMREX_ALWAYS_ASSERT(landmask.box().contains(bx));
        const Array4<      int >& dst_arr = lmask.array(mfi);
        const Array4<const Real>& src_arr = landmask.const_array();
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            dst_arr(i,j,0) = (src_arr(i,j,0) > Real(0.5)) ? 1 : 0;
        });
    }
    fill_2d_ghost_cells(lmask, geom[lev]);
    Gpu::streamSynchronize();

    return state;
}

/**
 * The skin temperature (tsk_lev) of each met_em time at this level as real.exe and WRF set
 * it (WRF v4.7.1), for the surface layer, which takes it over water.  ERF interpolates the
 * met_em times, the counterpart of WRF with sst_update = 1:
 *
 *   - at the start time, real.exe's TSK (build_land_state_from_metgrid), everywhere;
 *   - at each later time, a water point of real.exe's land mask at the start time takes the
 *     SST real.exe writes to wrflowinp for that time where it lies between 250 and 350 K,
 *     and keeps the value of the time before elsewhere (water_tsk_after_sst_update).  Land
 *     points keep the file's SKINTEMP; SLM sets their surface temperature itself.
 *
 * The land mask stays that of the start time, so sea ice that forms or melts after it does
 * not change the land and water points, as it can in WRF.
 *
 * @param lev    Integer specifying the current level
 * @param state0 The land state built from the met_em file of the start time
 * @param dates  The date of each met_em file at this level, as "YYYY-MM-DD_hh:mm:ss"
 */
void
ERF::set_tsk_from_metgrid_land (int lev, const metgrid_land::LandState& state0,
                                const Vector<std::string>& dates)
{
    const int ntimes = tsk_lev[lev].size();
    const FArrayBox& landmask0 = state0.fields.at("LANDMASK");

    for (int itime = 0; itime < ntimes; ++itime) {
        if (!tsk_lev[lev][itime]) { continue; }
        MultiFab& tsk = *tsk_lev[lev][itime];

        if (itime == 0) {
            const FArrayBox& tsk0 = state0.fields.at("TSK");
            for (MFIter mfi(tsk); mfi.isValid(); ++mfi) {
                const Box bx = mfi.validbox();
                AMREX_ALWAYS_ASSERT(tsk0.box().contains(bx));
                const Array4<      Real>& dst_arr = tsk.array(mfi);
                const Array4<const Real>& src_arr = tsk0.const_array();
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    dst_arr(i,j,0) = src_arr(i,j,0);
                });
            }
        } else {
            // The SST real.exe writes to wrflowinp for this time
            Print() << "Skin temperature over water at level " << lev << " from "
                    << nc_init_file[lev][itime] << std::endl;
            const metgrid_land::LandState state = build_land_state_from_metgrid(
                lev, nc_init_file[lev][itime], dates[itime]);
            const FArrayBox& sst = state.fields.at("SST");
            const MultiFab* tsk_before = tsk_lev[lev][itime-1].get();
            // The water points, and those whose SST WRF would not take (the fields are on
            // the host as well)
            Long counts[2] = {0, 0};
            for (MFIter mfi(tsk); mfi.isValid(); ++mfi) {
                const Box bx = mfi.validbox();
                AMREX_ALWAYS_ASSERT(sst.box().contains(bx) && landmask0.box().contains(bx));
                const Array4<const Real>& sst_h  = sst.const_array();
                const Array4<const Real>& mask_h = landmask0.const_array();
                const auto lo = lbound(bx);
                const auto hi = ubound(bx);
                for (int j = lo.y; j <= hi.y; ++j) {
                    for (int i = lo.x; i <= hi.x; ++i) {
                        if (mask_h(i,j,0) >= Real(0.5)) { continue; }
                        ++counts[0];
                        // The update keeps the old value where it does not take the SST
                        const Real s = sst_h(i,j,0);
                        if (metgrid_land::water_tsk_after_sst_update(Real(-1.), s) != s) {
                            ++counts[1];
                        }
                    }
                }
            }
            ParallelDescriptor::ReduceLongSum(counts, 2);
            Print() << "  " << counts[0] - counts[1] << " water points take this time's SST; "
                    << counts[1] << " keep the skin temperature of the time before "
                    << "(SST outside 250-350 K)" << std::endl;

            for (MFIter mfi(tsk); mfi.isValid(); ++mfi) {
                const Box bx = mfi.validbox();
                const Array4<      Real>& tsk_arr  = tsk.array(mfi);
                const Array4<const Real>& sst_arr  = sst.const_array();
                const Array4<const Real>& mask_arr = landmask0.const_array();
                const Array4<const Real>& prev_arr = (tsk_before) ? tsk_before->const_array(mfi)
                                                                  : tsk.const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    if (mask_arr(i,j,0) < Real(0.5)) {
                        tsk_arr(i,j,0) = metgrid_land::water_tsk_after_sst_update(
                            prev_arr(i,j,0), sst_arr(i,j,0));
                    }
                });
            }
        }
        fill_2d_ghost_cells(tsk, geom[lev]);
        Gpu::streamSynchronize();
    }
}

#endif // ERF_USE_NETCDF
