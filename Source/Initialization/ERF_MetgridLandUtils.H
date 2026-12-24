#ifndef ERF_METGRID_LAND_UTILS_H_
#define ERF_METGRID_LAND_UTILS_H_

/**
 * \file ERF_MetgridLandUtils.H
 *
 * The land state built from a met_em file (ERF::build_land_state_from_metgrid), and
 * real.exe's processing of the met_em land fields that builds it, one column at a time.
 */
#include <AMReX_Extension.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <cmath>
#include <map>
#include <string>

namespace metgrid_land {

// The Noah soil layers real.exe writes to wrfinput (DZS) for a 4-layer LSM, which SLM's
// initial state from met_em files is interpolated to, and so the layers SLM takes then
constexpr int nsoil_noah = 4;
constexpr amrex::Real dzs_noah[nsoil_noah] = {amrex::Real(0.1), amrex::Real(0.3),
                                              amrex::Real(0.6), amrex::Real(1.0)};

/**
 * The land fields real.exe would write to wrfinput, built from one level's met_em file over
 * the columns of this rank's boxes (ERF::build_land_state_from_metgrid).  Each field is named
 * as in wrfinput; a 2D field has k = 0, and a soil field k = 0 (the top layer) to
 * nsoil_noah-1.  A rank with no boxes at the level has empty fields.
 */
struct LandState {
    std::map<std::string, amrex::FArrayBox> fields;
    std::string mminlu; // the land use categories (MMINLU); empty if the file does not say
};

// The depths of the centers of those layers (ZS), as real.exe computes them
constexpr amrex::Real zs_noah[nsoil_noah] = {amrex::Real(0.05), amrex::Real(0.25),
                                             amrex::Real(0.7),  amrex::Real(1.5)};

/**
 * The two months whose mid-month values bracket the given date, and the weights of each,
 * as in real.exe's monthly_interp_to_date: each monthly value applies on the 15th of its
 * month, and values in between are interpolated linearly in whole days.  The hour of the
 * date is ignored, as real.exe does.  Between mid-December and mid-January the interval is
 * taken as 31 days, wrapping around the end of the year.  The value at the date is
 * (f[m0]*n0 + f[m1]*n1) / (n0 + n1).
 *
 * @param date "YYYY-MM-DD_hh:mm:ss"
 * @param m0   the earlier month (0 = January)
 * @param m1   the later month
 * @param n0   the weight of the earlier month: days from the date to the later mid-month
 * @param n1   the weight of the later month: days from the earlier mid-month to the date
 */
inline void
monthly_interp_weights (const std::string& date, int& m0, int& m1, int& n0, int& n1)
{
    const int year  = std::stoi(date.substr(0,4));
    const int month = std::stoi(date.substr(5,2));
    const int day   = std::stoi(date.substr(8,2));

    const bool leap = (year % 4 == 0 && year % 100 != 0) || (year % 400 == 0);
    const int days_in_month[12] = {31, leap ? 29 : 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};

    // Julian days (1 = January 1) of the 15th of each month, with mid-December of the year
    // before 31 days before mid-January and mid-January of the year after 31 days after
    // mid-December, as real.exe sets them
    int mid[14];
    int start = 0;
    for (int m = 0; m < 12; ++m) {
        mid[m+1] = start + 15;
        start += days_in_month[m];
    }
    mid[0]  = mid[1]  - 31;
    mid[13] = mid[12] + 31;
    int target = day;
    for (int m = 0; m < month-1; ++m) { target += days_in_month[m]; }

    // The interval (mid[l], mid[l+1]] holding the date
    int l = 0;
    while (!(mid[l] < target && target <= mid[l+1])) { ++l; }
    m0 = (l == 0 || l == 12) ? 11 : l-1;
    m1 = (l == 0 || l == 12) ?  0 : l;
    n0 = mid[l+1] - target;
    n1 = target - mid[l];
}

/**
 * The settings real.exe takes from the met_em file and its namelist for the land fields
 * (with sf_surface_physics = 4, Noah-MP, and the namelist defaults surface_input_source = 3,
 * fractional_seaice = 0, seaice_threshold = 100 K, default_soiltype = 8).
 */
struct RealLandSettings {
    int iswater    = 17;  // ISWATER: the land use category of water
    int islake     = -1;  // ISLAKE: that of lakes, or < 0 if the data has none
    int isice      = 15;  // ISICE: that of land ice
    int isoilwater = 14;  // ISOILWATER: the soil category of water
    bool have_sst     = false;
    bool have_soilhgt = false;
    bool have_tavgsfc = false;
    // The depths (m) of the met_em soil layers' midpoints, in whole cm as real.exe takes them,
    // from the shallowest
    amrex::Vector<amrex::Real> z_layers;
};

/**
 * One column of the met_em fields that real.exe's land processing reads.  A field the file
 * does not have (see RealLandSettings) is not read.
 */
struct RealLandInput {
    amrex::Real landmask = 0;   // LANDMASK
    amrex::Real lu_index = 0;   // LU_INDEX
    amrex::Real sct_dom  = 0;   // SCT_DOM
    amrex::Real skintemp = 0;   // SKINTEMP
    amrex::Real soiltemp = 0;   // SOILTEMP, the deep soil temperature at sea level
    amrex::Real hgt      = 0;   // HGT_M
    amrex::Real soilhgt  = 0;   // SOILHGT, the terrain height of the soil data's model
    amrex::Real sst      = 0;   // SST
    amrex::Real seaice   = 0;   // SEAICE, 0 if the file has none
    amrex::Real tavgsfc  = 0;   // TAVGSFC
    amrex::Real t2       = 0;   // TT at the surface; read only with TAVGSFC or when ISLAKE < 0
    amrex::Real landusef_water = 0; // LANDUSEF of the water category; read as for t2
    amrex::Real landusef_lake  = 0; // LANDUSEF of the lake category; read with TAVGSFC
    amrex::Real vegfra   = 0;   // VEGFRA, already interpolated to the date
    amrex::Vector<amrex::Real> st; // ST<top><bottom> of each layer, from the shallowest
    amrex::Vector<amrex::Real> sm; // SM<top><bottom>
};

/**
 * One column of the land fields real.exe writes to wrfinput, and what it changed on the way.
 */
struct RealLandOutput {
    amrex::Real tsk = 0, tmn = 0, sst = 0, xice = 0, landmask = 0, xland = 0, vegfra = 0;
    int ivgtyp = 0, isltyp = 0;
    int lu_index = 0; // IVGTYP before the final mismatch check, which does not change LU_INDEX
    amrex::Real tslb [nsoil_noah] = {};
    amrex::Real smois[nsoil_noah] = {};
    bool small_moisture  = false; // the soil moisture was set to 0.005
    bool fake_soil_temp  = false; // the soil temperature was made from TSK and TMN
    bool became_ice      = false; // the point was made land ice
    bool forced_land     = false; // a mask/category mismatch was resolved as land
    bool forced_water    = false; // ... or as water
    bool soil_cat_forced = false; // ISLTYP was changed to match LANDMASK
};

// Why real.exe would stop at a column
enum class RealLandError {
    none = 0,
    tsk_unreasonable,      // TSK outside 170-400 K, with TMN and SST no better
    tmn_unreasonable,      // TMN over land outside 170-400 K, with TSK and SST no better
    tslb_unreasonable,     // top soil temperature over land outside 170-400 K, TSK or TMN too
    seaice_tsk,            // TSK unrealistic when the sea ice is placed
    landmask_mismatch      // LANDMASK disagrees with IVGTYP/ISLTYP, and TSLB and SST can't say
};

inline const char*
real_land_error_message (RealLandError e)
{
    switch (e) {
    case RealLandError::tsk_unreasonable:  return "TSK unreasonable (outside 170-400 K, and so are TMN and SST)";
    case RealLandError::tmn_unreasonable:  return "TMN unreasonable over land (outside 170-400 K, and so are TSK and SST)";
    case RealLandError::tslb_unreasonable: return "the soil temperature is unreasonable over land (outside 170-400 K), and TSK or TMN is too";
    case RealLandError::seaice_tsk:        return "TSK is unrealistic, problems for sea ice";
    case RealLandError::landmask_mismatch: return "LANDMASK and the land use/soil categories do not match, and neither the soil temperature nor SST says which is right";
    default:                               return "";
    }
}

/**
 * real.exe's processing (WRF v4.7.1, dyn_em/module_initialize_real.F and
 * share/module_soil_pre.F) of one column of a met_em file into the land fields of wrfinput,
 * at the initial time, for Noah-MP's 4 soil layers.  The steps, in real.exe's order:
 *
 *   - lakes: with TAVGSFC, TSK and SST over lakes are TAVGSFC, and any SST outside
 *     150-400 K is the surface air temperature; lakes become water.  Data without a lake category
 *     instead fills an SST outside 150-400 K over water with TAVGSFC, TSK or the surface air
 *     temperature, the first in that range
 *   - TSK over water is SST where SST is valid
 *   - TMN is reduced from sea level to HGT over land; with SOILHGT, TSK and the soil
 *     temperatures are reduced from SOILHGT to HGT over land
 *   - TSLB is interpolated in depth from TSK at 0 m, the soil layers, and TMN at 3 m; SMOIS
 *     from the soil layers, extended to 0 and 3 m; over water both are SST (or TSK) and 1
 *   - ISLTYP = SCT_DOM, made to agree with LANDMASK; IVGTYP = LU_INDEX; no sea ice over land
 *   - LANDMASK and XLAND from IVGTYP
 *   - over water TMN and TSK are SST where SST is valid, else TMN is TSK; out-of-range TSK,
 *     TMN and soil values are filled in
 *   - sea ice (SEAICE >= 0.5, or water colder than 100 K) becomes land ice
 *   - a remaining LANDMASK/category mismatch is resolved by the soil temperature or SST;
 *     LU_INDEX keeps its value from before this step
 *
 * Where real.exe would stop, this returns the reason and the output is incomplete.
 *
 * @param s   the file's settings
 * @param in  the column's met_em fields; its st are changed
 * @param out the column's wrfinput fields
 */
inline RealLandError
real_land_column (const RealLandSettings& s, RealLandInput& in, RealLandOutput& out)
{
    using amrex::Real;
    const Real lapse = Real(0.0065);
    auto valid = [] (Real t) { return t > Real(170.) && t < Real(400.); };
    auto sst_bad = [] (Real t) { return t < Real(150.) || t > Real(400.); };
    const int nlay = static_cast<int>(in.st.size());

    Real tsk  = in.skintemp;
    Real tmn  = in.soiltemp;
    Real sst  = s.have_sst ? in.sst : Real(0.);
    Real xice = in.seaice;
    Real landmask = in.landmask;
    int  lu   = static_cast<int>(std::lround(in.lu_index));

    // Lakes
    if (s.islake < 0) {
        // Old data, with no lake category: fill in the SST of water points
        if ((in.landusef_water >= Real(0.5) || lu == s.iswater) && sst_bad(sst)) {
            if (s.have_tavgsfc) { sst = in.tavgsfc; }
            if (sst_bad(sst))   { sst = tsk; }
            if (sst_bad(sst))   { sst = in.t2; }
        }
    } else {
        if (s.have_tavgsfc) {
            if (in.landusef_lake >= Real(0.5) || lu == s.islake) {
                sst = in.tavgsfc;
                tsk = in.tavgsfc;
            }
            if (sst_bad(sst)) { sst = in.t2; }
        }
        if (lu == s.islake) { lu = s.iswater; }
    }

    const Real tsk_save = tsk;

    if (landmask < Real(0.5) && s.have_sst && valid(sst)) { tsk = sst; }

    // The soil temperatures: TMN is SOILTEMP at sea level, and the soil data is at SOILHGT
    const bool land_in = landmask > Real(0.5);
    if (land_in) { tmn -= lapse * in.hgt; }
    if (s.have_soilhgt && land_in) {
        const Real dif = in.hgt - in.soilhgt;
        if (in.soilhgt >= Real(-1000.) && in.soilhgt <= Real(10000.) &&
            dif >= Real(-3000.) && dif <= Real(3000.)) {
            tsk -= lapse * dif;
            for (auto& t : in.st) { t -= lapse * dif; }
        }
    }

    // Interpolate in depth to the Noah layers: TSK at the surface and TMN at 3 m below the
    // soil temperatures; the top and bottom soil moisture extended to them
    {
        amrex::Vector<Real> z(nlay+2), t(nlay+2), w(nlay+2);
        z[0] = Real(0.); t[0] = tsk; w[0] = in.sm[0];
        for (int m = 0; m < nlay; ++m) {
            z[m+1] = s.z_layers[m]; t[m+1] = in.st[m]; w[m+1] = in.sm[m];
        }
        z[nlay+1] = Real(3.); t[nlay+1] = tmn; w[nlay+1] = in.sm[nlay-1];
        for (int k = 0; k < nsoil_noah; ++k) {
            const Real zk = zs_noah[k];
            for (int m = 0; m < nlay+1; ++m) {
                if (zk >= z[m] && zk <= z[m+1]) {
                    out.tslb [k] = (t[m] * (z[m+1] - zk) + t[m+1] * (zk - z[m])) / (z[m+1] - z[m]);
                    out.smois[k] = (w[m] * (z[m+1] - zk) + w[m+1] * (zk - z[m])) / (z[m+1] - z[m]);
                    break;
                }
            }
        }
    }
    if (!land_in) {
        for (int k = 0; k < nsoil_noah; ++k) {
            out.tslb [k] = s.have_sst ? sst : tsk;
            out.smois[k] = Real(1.);
        }
    }

    // The dominant soil and land use categories, consistent with LANDMASK
    int isltyp = static_cast<int>(std::lround(in.sct_dom));
    int ivgtyp = lu;
    if (land_in && isltyp == s.isoilwater) {
        isltyp = 8;
        out.soil_cat_forced = true;
    } else if (!land_in && isltyp != s.isoilwater) {
        isltyp = s.isoilwater;
        out.soil_cat_forced = true;
    }

    // No sea ice over land
    if (land_in) { xice = Real(0.); }

    // The land mask from the land use
    landmask = (ivgtyp != s.iswater) ? Real(1.) : Real(0.);
    Real xland = (ivgtyp != s.iswater) ? Real(1.) : Real(2.);
    bool land = landmask > Real(0.5);

    // TMN over water
    if (!land && s.have_sst && valid(sst)) {
        tmn = sst;
        tsk = sst;
    } else if (!land) {
        tmn = tsk;
    }

    if (!valid(tsk)) {
        if      (valid(tmn)) { tsk = tmn; }
        else if (valid(sst)) { tsk = sst; }
        else { return RealLandError::tsk_unreasonable; }
    }
    if (land && !valid(tmn)) {
        if      (valid(tsk)) { tmn = tsk; }
        else if (valid(sst)) { tmn = sst; }
        else { return RealLandError::tmn_unreasonable; }
    }

    // Too little soil moisture: the whole column gets 0.005
    if (land && valid(out.tslb[0]) && out.smois[0] < Real(0.005)) {
        for (auto& w : out.smois) { w = Real(0.005); }
        out.small_moisture = true;
    }

    // An unreasonable top soil temperature: the column is made from TSK and TMN.  real.exe
    // subtracts TMN here (TMN*(0 - ZS)); kept for parity, see ERF issue #5613
    if (land && (out.tslb[0] < Real(170.) || out.tslb[0] > Real(400.))) {
        if (valid(tsk) && valid(tmn)) {
            for (int k = 0; k < nsoil_noah; ++k) {
                out.tslb[k] = (tsk * (Real(3.) - zs_noah[k]) + tmn * (Real(0.) - zs_noah[k])) / Real(3.);
            }
            out.fake_soil_temp = true;
        } else {
            return RealLandError::tslb_unreasonable;
        }
    }

    // Sea ice
    Real vegfra = in.vegfra;
    if (xice > Real(200.)) { xice = Real(0.); }
    if (!valid(tsk) && valid(tsk_save)) { tsk = tsk_save; }
    if (!valid(tsk)) {
        return RealLandError::seaice_tsk;
    } else if (xice >= Real(0.5) || (landmask < Real(0.5) && tsk < Real(100.))) {
        xice = Real(1.);
        if (landmask < Real(0.5)) { tmn = Real(271.4); }
        ivgtyp = s.isice;
        landmask = Real(1.);
        xland = Real(1.);
        vegfra = Real(0.);
        isltyp = 16;
        // 3 m of ice, in equal layers
        const Real dz = Real(3.) / Real(nsoil_noah);
        for (int k = 0; k < nsoil_noah; ++k) {
            const Real zmid = Real(0.5) * dz + Real(k) * dz;
            out.tslb [k] = ((Real(3.) - zmid) * tsk + zmid * tmn) / Real(3.);
            out.smois[k] = Real(1.);
        }
        out.became_ice = true;
    } else if (xice < Real(0.5)) {
        xice = Real(0.);
    }
    land = landmask > Real(0.5);

    // real.exe sets LU_INDEX to IVGTYP with the land mask, and to ISICE with the sea ice; the
    // check below changes IVGTYP but not LU_INDEX
    out.lu_index = ivgtyp;

    // A LANDMASK still at odds with the categories (real.exe tests soil category 14 here,
    // not ISOILWATER)
    if ((!land && (ivgtyp != s.iswater || isltyp != 14)) ||
        ( land && (ivgtyp == s.iswater || isltyp == 14))) {
        if (out.tslb[0] > Real(1.)) {
            ivgtyp = 5; isltyp = 8; landmask = Real(1.); xland = Real(1.);
            out.forced_land = true;
        } else if (sst > Real(1.)) {
            ivgtyp = s.iswater; isltyp = 14; landmask = Real(0.); xland = Real(2.);
            out.forced_water = true;
        } else {
            return RealLandError::landmask_mismatch;
        }
    }

    if (!s.have_sst) { sst = tsk; }

    out.tsk = tsk; out.tmn = tmn; out.sst = sst; out.xice = xice;
    out.landmask = landmask; out.xland = xland; out.vegfra = vegfra;
    out.ivgtyp = ivgtyp; out.isltyp = isltyp;
    return RealLandError::none;
}

/**
 * The skin temperature of a water point after WRF takes an updated SST (sst_update = 1,
 * sf_lake_physics = 0; WRF v4.7.1, phys/module_surface_driver.F): the SST where it lies
 * between 250 and 350 K, and otherwise the skin temperature the point had.
 *
 * @param tsk_before the point's skin temperature before the update
 * @param sst        the SST of the update, as real.exe writes it to wrflowinp
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
water_tsk_after_sst_update (amrex::Real tsk_before, amrex::Real sst)
{
    return (sst > amrex::Real(250.) && sst < amrex::Real(350.)) ? sst : tsk_before;
}

} // namespace metgrid_land

#endif
