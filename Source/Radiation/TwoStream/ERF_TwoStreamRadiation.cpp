#include <ERF_TwoStreamRadiation.H>
#include <ERF_RadiationInterface.H>
#include <ERF_RadStruct.H>
#include <AMReX_VisMF.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Utility.H>
#include <AMReX_Math.H>
#include <ERF_RadiationDiagnostics.H>
#include <ERF_TwoStreamColumn.H>
#include <ERF_TwoStreamCanopyForcing.H>
#include <ERF_Constants.H>
#include <ERF_ReadCheckpointMF.H>
#include <ERF_PrognosticCloudFraction.H>
#include <ERF_AerosolOpticalDepth.H>
#include <ERF_SimplifiedSEB.H>
#include <ERF_SurfaceMoisture.H>
#include <ERF_SEBTurbulentFlux.H>
#include <ERF_SEBLandMask.H>
#include <ERF_SEBNestForcing.H>
#include <ERF_OrbCosZenith.H>
#include <AMReX_Print.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Gpu.H>
#include <ERF_IndexDefines.H>
#include <ERF_EOS.H>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <limits>

using namespace amrex;

namespace {
// RRTMGP's reference total solar irradiance [W/m^2]; the date's Earth-Sun
// distance factor scales it unless erf.fixed_total_solar_irradiance is set.
constexpr amrex::Real tsi_reference = two_stream_tsi_reference;

/**
 * Set the sun of this call from the inputs shared with RRTMGP. A fixed
 * cosine (erf.fixed_solar_zenith_angle > 0) with a fixed irradiance needs no
 * calendar; a fixed cosine alone takes the date-scaled irradiance when a
 * start date is known and the unscaled reference otherwise. A calendar sun
 * needs the date: it comes from start_datetime (epoch_time = start_time + t,
 * as RRTMGP forms it, in double so a time of day at ~1.7e9 s is resolved) and
 * goes through the same orbital code (two_stream_sun_date(): orbital_params
 * once per year, orbital_decl per call, both of ERF_OrbCosZenith.H) for the
 * declination and the Earth-Sun distance factor; the column sweep then evaluates the position
 * over each column. Without a start date there is no sun to place, so the run
 * stops and says what to set.
 */
void set_solar_state (TwoStreamParams& p, const RadChoice& rc,
                      TwoStreamRadiation::OrbitalCache& orbit,
                      double epoch_time, bool have_datetime, int lev, int nstep)
{
    const bool fixed_sun = (rc.fixed_solar_zenith_angle > 0.0);
    const bool fixed_tsi = (rc.fixed_total_solar_irradiance >= 0.0);
    p.solar_dynamic    = !fixed_sun;
    p.cos_zenith_fixed = rc.fixed_solar_zenith_angle;
    p.lat_cons_rad     = rc.rad_cons_lat * PI / 180.0;
    p.lon_cons_rad     = rc.rad_cons_lon * PI / 180.0;
    p.S0               = fixed_tsi ? rc.fixed_total_solar_irradiance : tsi_reference;
    if (!rc.sw_enabled || (fixed_sun && fixed_tsi)) { return; }

    if (fixed_sun && !have_datetime) {
        // A fixed sun with the default irradiance and no calendar to scale it
        // by: the unscaled reference. Say so once.
        if (!orbit.noted_unscaled) {
            if (ParallelDescriptor::IOProcessor()) {
                Print() << "NOTE: erf.fixed_solar_zenith_angle is set, erf.fixed_total_solar_irradiance "
                           "is not, and no start_datetime is known: the two-stream model uses the "
                           "unscaled reference irradiance of " << tsi_reference << " W/m^2.\n";
            }
            orbit.noted_unscaled = true;
        }
        return;
    }
    if (!have_datetime) {
        amrex::Abort("TwoStreamRadiation (level " + std::to_string(lev) + ", step " +
                     std::to_string(nstep) + "): the sun follows the calendar because "
                     "erf.fixed_solar_zenith_angle is not set, and no start date is known. "
                     "Set start_datetime = \"YYYY-MM-DD HH:MM:SS\" (UTC), as for RRTMGP, or fix "
                     "the sun with erf.fixed_solar_zenith_angle (the cosine of the angle).");
    }

    const TwoStreamSunDate sun = two_stream_sun_date(rc, orbit, epoch_time);
    const double calday = sun.calday, delta = sun.declin, eccf = sun.eccf;

    p.calday = static_cast<amrex::Real>(calday);
    p.declin = static_cast<amrex::Real>(delta);
    if (!fixed_tsi) { p.S0 = tsi_reference * static_cast<amrex::Real>(eccf); }
}
} // namespace

/**
 * The calendar sun of the two-stream model at a UTC epoch time: the calendar
 * day with the time of day as its fraction, the declination and the Earth-Sun
 * distance factor, from the date as the RRTMGP interface forms it and the
 * orbital code of ERF_OrbCosZenith.H (orbital_params once per year into
 * ``orbit``, with the erf.rad_orbital_* overrides passed to it, then
 * orbital_decl per call). set_solar_state() takes the sun of every sweep from here, and
 * the immersed-boundary balance its erf.ibseb.sun_mode = two_stream sun, so the
 * two cannot drift apart.
 */
TwoStreamSunDate two_stream_sun_date (const RadChoice& rc, TwoStreamRadiation::OrbitalCache& orbit,
                                      double epoch_time)
{
    // Calendar date of this call (UTC), as the RRTMGP interface forms it.
    time_t timestamp = time_t(epoch_time);
    struct tm timeinfo{};
#if defined(_WIN32)
    gmtime_s(&timeinfo, &timestamp);
#else
    gmtime_r(&timestamp, &timeinfo);
#endif
    const int year = (rc.rad_orbital_year >= 0) ? rc.rad_orbital_year : timeinfo.tm_year + 1900;
    const int mon = timeinfo.tm_mon + 1;
    const int day = timeinfo.tm_mday;
    const int sec = timeinfo.tm_hour*3600 + timeinfo.tm_min*60 + timeinfo.tm_sec;

    // Orbital parameters of the year (Berger 1978) unless overridden: a few
    // hundred series terms and six vectors, so once per year, not per step.
    if (orbit.year != year) {
        int  iyear = year;
        double eccen = rc.rad_orbital_eccentricity;
        double obliq = rc.rad_orbital_obliquity;
        double mvelp = rc.rad_orbital_mvelp;
        double obliqr = 0.0, lambm0 = 0.0, mvelpp = 0.0;
        orbital_params(iyear, eccen, obliq, mvelp, obliqr, lambm0, mvelpp);
        orbit.year = year;
        orbit.eccen = eccen; orbit.obliqr = obliqr; orbit.lambm0 = lambm0; orbit.mvelpp = mvelpp;
    }

    // Declination and Earth-Sun distance factor of the day.
    double calday = orbital_calday(year, mon, day, sec);
    double eccen = orbit.eccen, mvelpp = orbit.mvelpp, lambm0 = orbit.lambm0, obliqr = orbit.obliqr;
    double delta = 0.0, eccf = 1.0;
    orbital_decl(calday, eccen, mvelpp, lambm0, obliqr, delta, eccf);

    TwoStreamSunDate out;
    out.calday = calday;
    out.declin = delta;
    out.eccf   = eccf;
    return out;
}


namespace {
// The LSM field of the given name on this level, or nullptr when the LSM has
// none.
const MultiFab* lsm_field (LandSurface& lsm, int lev, const char* field_name)
{
    std::string varname(field_name);
    const int lsm_idx = lsm.Get_DataIdx(lev, varname);
    return (lsm_idx >= 0) ? lsm.Get_Data_Ptr(lev, lsm_idx) : nullptr;
}

bool lsm_has_field (LandSurface& lsm, int lev, const char* field_name)
{
    return lsm_field(lsm, lev, field_name) != nullptr;
}

// Fill a 2D surface-energy-balance field from the LSM field of the given
// name, scaled by `scale` (Noah-MP's fira is positive upward, the SEB wants
// absorbed fluxes positive), plus an optional second field added on top
// (Noah-MP splits absorbed shortwave into sav and sag). Cell by cell: where the
// LSM holds no valid value -- the lsm_undefined placeholder Noah-MP leaves over
// water and sea ice, and everywhere before its first step -- and where the LSM
// does not expose the field at all, the scalar default stands.
void fill_or_copy_seb_field (
    MultiFab* seb_mf,
    LandSurface& lsm,
    int lev,
    const char* field_name,
    amrex::Real fallback_value,
    amrex::Real scale = 1.0,
    const char* add_field_name = nullptr)
{
    if (seb_mf == nullptr) return;
    const MultiFab* field = lsm_field(lsm, lev, field_name);
    const MultiFab* add_field = (add_field_name != nullptr)
                              ? lsm_field(lsm, lev, add_field_name) : nullptr;
    fill_seb_field_from_land_surface(*seb_mf, field, fallback_value, scale, add_field);
}

// The land-surface model's broadband shortwave albedo. The two-stream model has one
// shortwave band, so it takes Noah-MP's total surface albedo (ALBEDO = reflected over
// incident shortwave), which makes the shortwave it reflects at the ground the shortwave
// Noah-MP reflects. sfc_alb_dir_vis, the visible direct-beam albedo, is one of RRTMGP's
// four bands and can be several times smaller than the broadband value over vegetation.
constexpr const char* lsm_broadband_albedo_name = "albedo";
}

/**
 * @file ERF_TwoStreamRadiation.cpp
 * @brief TwoStreamRadiation: the two-stream radiation model and its surface state.
 *
 * Computes SW/LW fluxes and per-level heating rates using real per-column
 * vertical sweeps over the atmospheric grid. Reads temperature and density
 * from the state and properly accumulates optical depth through all
 * vertical levels.
 *
 * Capabilities include:
 * - Height-varying optical depth: optional "cloud_layer" tau_profile_type
 *   adds cloud_tau_per_layer on top of the clear-sky background within
 *   [cloud_base_height_m, cloud_top_height_m].
 * - Cloud fraction masking: blends clear-sky and cloudy-column fluxes via
 *   F = (1 - cloud_fraction) * F_clear + cloud_fraction) * F_cloudy.
 * - Diffuse (scattered) SW flux: two-stream reflectance/transmittance per
 *   layer combined with the surface albedo by the adding method, giving
 *   upward and downward diffuse streams (see ERF_TwoStreamSW.H).
 * - Per-level heating rate output: writes the SW/LW radiative tendencies of
 *   potential temperature, (dT/dt)/pi, to a 2-component MultiFab
 *   (component 0 = SW, component 1 = LW), mirroring the RRTMGP convention
 *   expected by the RhoTheta source term.
 *
 * Includes support for:
 * - Height-varying surface properties (albedo, emissivity, temperature)
 * - Dynamic cloud fraction from relative humidity and cloud water
 * - Prescribed bulk aerosol optical depth
 * - Dynamic solar geometry (time-varying solar position)
 * - Surface energy balance diagnostics and prognostic updates
 *
 * Vertical orientation follows ERF: k = kmin is the surface layer and
 * k = kmax the top layer. SW sweeps downward from kmax to kmin; LW sweeps
 * downward (TOA -> surface) and then upward (surface -> TOA). Layer
 * temperature is obtained from rho*theta through the Exner function.
 *
 * CSV diagnostics (domain means unless noted): SW_surface is the SW absorbed
 * by the surface, SW_TOA the incident SW at the top of the atmosphere,
 * SW_up_TOA the reflected SW leaving the top, LW_net_surface the net
 * (up - down) LW at the surface, LW_up_TOA the outgoing LW at the top, and
 * heating_rate_max the max(|Q_sw|+|Q_lw|) over the column evaluations.
 */

void
TwoStreamRadiation::resize (int nlevs_max)
{
    m_alb_sw.resize(nlevs_max);
    m_emiss_lw.resize(nlevs_max);
    m_t_sfc.resize(nlevs_max);
    m_sw_flux_sfc.resize(nlevs_max);
    m_lw_flux_sfc.resize(nlevs_max);
    m_hfx_sfc.resize(nlevs_max);
    m_lh_sfc.resize(nlevs_max);
    m_grdflx_sfc.resize(nlevs_max);
    m_sw_dn_sfc.resize(nlevs_max);
    m_sw_dir_sfc.resize(nlevs_max);
    m_lw_dn_sfc.resize(nlevs_max);
    m_cos_zenith.resize(nlevs_max);
    m_sfc_down.resize(nlevs_max);
    m_sfc_down_set.resize(nlevs_max, 0);
    m_q_sfc.resize(nlevs_max);
    m_t_deep.resize(nlevs_max);
    m_q_deep.resize(nlevs_max);
    m_moisture.resize(nlevs_max);
    m_sw_down_restart.resize(nlevs_max);
    m_canopy.resize(nlevs_max);
    m_canopy_cosz.resize(nlevs_max);
    m_canopy_alb.resize(nlevs_max);
    m_canopy_m.resize(nlevs_max, -1);
    m_canopy_step.resize(nlevs_max, -1);
    m_solid.resize(nlevs_max);
    m_footprint.resize(nlevs_max);
    m_ground_shadow.resize(nlevs_max);
    m_sw_beam_sfc.resize(nlevs_max);
    m_shadow_step.resize(nlevs_max, -1);
    m_ground_walls.resize(nlevs_max);
    m_ground_keep.resize(nlevs_max);
    m_walls_step.resize(nlevs_max, -1);
    m_roof_k.resize(nlevs_max);
    m_roof.resize(nlevs_max);
    m_roof_step.resize(nlevs_max, -1);
    m_sweep_step.resize(nlevs_max, -1);
    m_shaded_step.resize(nlevs_max, -1);
    m_has_cover.resize(nlevs_max, 0);
    m_seb_updated.resize(nlevs_max, 0);
    m_water_message.resize(nlevs_max, -1);
    m_flux_diag.resize(nlevs_max);
    m_diag.resize(nlevs_max);
    m_precip.resize(nlevs_max);
    m_hydro.resize(nlevs_max);
    m_snow.resize(nlevs_max);
}

void
TwoStreamRadiation::define_level (int lev,
                                  const RadChoice& rad_choice,
                                  const amrex::Real rdOcp,
                                  const BoxArray& ba2d,
                                  const DistributionMapping& dm,
                                  const BoxArray& ba,
                                  const Box& domain,
                                  bool supply_land_forcing,
                                  bool split_shortwave_for_slm)
{
    if (!rad_choice.enabled) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!split_shortwave_for_slm || supply_land_forcing,
        "SLM shortwave partition requires land-model radiation forcing");
    m_rad = &rad_choice;
    m_rdOcp = rdOcp;

    // The sweep integrates a whole column in one pass inside a single box, applying the
    // top-of-atmosphere boundary condition above the top layer and the surface condition
    // below the bottom one. So the requirement is per box: every box must span the domain
    // in z. Levels that do not meet it come in several shapes -- a shallow nest, a level
    // tagged at different heights in different horizontal regions, grids decomposed in z --
    // and they all have the same consequence, that no box holds a column to sweep.
    //
    // Above level 0 that is not an error: ERF::advance_radiation interpolates the level's
    // heating rates and fluxes from its parent, the route RRTMGP takes for a nested patch.
    // On level 0 there is no parent to interpolate from, so it is fatal; ERF rejects such a
    // level 0 for every radiation model when its grids are built (ERF::check_rad_level_grids,
    // called just before this), so here it is only asserted.
    AMREX_ASSERT(lev > 0 || rad_boxes_span_column(ba, domain));
    amrex::ignore_unused(ba, domain);

    // 2D surface fields on the horizontal BoxArray, one ghost cell in x and y
    const IntVect ng_sfc{1,1,0};
    m_alb_sw[lev]   = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_emiss_lw[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_t_sfc[lev]    = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_alb_sw[lev]->setVal(rad_choice.surface_albedo_sw);
    m_emiss_lw[lev]->setVal(rad_choice.surface_emissivity_lw);
    m_t_sfc[lev]->setVal(rad_choice.rad_t_sfc);

    if (rad_choice.seb_enable) {
        m_sw_flux_sfc[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_lw_flux_sfc[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_hfx_sfc[lev]     = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_lh_sfc[lev]      = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_grdflx_sfc[lev]  = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_q_sfc[lev]       = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_t_deep[lev]      = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_q_deep[lev]      = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
        m_sw_flux_sfc[lev]->setVal(rad_choice.seb_sw_flux_default);
        m_lw_flux_sfc[lev]->setVal(rad_choice.seb_lw_flux_default);
        m_hfx_sfc[lev]->setVal(rad_choice.seb_hfx_default);
        m_lh_sfc[lev]->setVal(rad_choice.seb_lh_default);
        m_grdflx_sfc[lev]->setVal(rad_choice.seb_grdflx_default);
        m_q_sfc[lev]->setVal(rad_choice.seb_q_sfc_default);
        m_t_deep[lev]->setVal(rad_choice.seb_t_deep_default);
        m_q_deep[lev]->setVal(rad_choice.seb_q_deep_default);
        if (rad_choice.seb_surface_layer_uses_moisture) {
            m_moisture[lev] = std::make_unique<MultiFab>(ba2d, dm,
                                                         erf_surface_moisture::NumComponents, ng_sfc);
            m_moisture[lev]->setVal(0.0);
        } else {
            m_moisture[lev].reset();
        }
        // Made again only by read_checkpoint; a level defined anew starts without it.
        m_sw_down_restart[lev].reset();
        // The precipitation rate of the step, and the hydrology's running totals (each a
        // no-op when it is off).
        m_precip.define_level(lev, rad_choice, ba2d, dm);
        m_hydro.define_level(lev, rad_choice, ba2d, dm, ng_sfc);
        // The snow water equivalent and its running totals (a no-op when it is off).
        m_snow.define_level(lev, rad_choice, ba2d, dm, ng_sfc);
    }
    // The downwelling radiation at the ground (surface_downwelling()): on a level that
    // sweeps, for a nest below it; on a nest, what the parent hands it. One ghost column:
    // when a level is the parent of a nest, ERF::fill_seb_nest_forcing() refreshes it
    // (seb_extend_halo()) before the interpolation reads it.
    if (rad_choice.seb_enable && rad_choice.seb_prognostic_enable && rad_choice.seb_use_radiation_fluxes) {
        m_sfc_down[lev] = std::make_unique<MultiFab>(ba2d, dm, SFC_DOWN_NCOMP, ng_sfc);
        m_sfc_down[lev]->setVal(0.0);
    } else {
        m_sfc_down[lev].reset();
    }
    m_sfc_down_set[lev] = 0;

    // The land-model forcing (see the members). It holds the lsm_undefined sentinel until a
    // sweep on this level fills it. Zero would be a valid forcing (night, no sky), so a copy
    // made before any sweep -- a level whose advance() returned early, or a caller that
    // drifts out of step with the sweep -- would hand the land model a 0 K sky that its
    // first-land-step check (NOAHMP::Advance_With_State) accepts. The sentinel is what
    // that check looks for.
    if (supply_land_forcing) {
        m_sw_dn_sfc[lev]  = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_lw_dn_sfc[lev]  = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_cos_zenith[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_sw_dn_sfc[lev]->setVal(lsm_undefined);
        m_lw_dn_sfc[lev]->setVal(lsm_undefined);
        m_cos_zenith[lev]->setVal(lsm_undefined);
        if (split_shortwave_for_slm) {
            m_sw_dir_sfc[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
            m_sw_dir_sfc[lev]->setVal(lsm_undefined);
        } else {
            m_sw_dir_sfc[lev].reset();
        }
    } else {
        m_sw_dn_sfc[lev].reset();
        m_sw_dir_sfc[lev].reset();
        m_lw_dn_sfc[lev].reset();
        m_cos_zenith[lev].reset();
    }
    // A rebuilt level has new grids: the canopy forcing, if the faces asked for it,
    // must be asked for again on them (the faces do not regrid; ERF::init_ibseb()).
    m_canopy[lev].reset();
    m_canopy_cosz[lev].reset();
    m_canopy_alb[lev].reset();
    m_canopy_m[lev] = -1;
    m_canopy_step[lev] = -1;
    // The building cover likewise (ERF::init_ibseb() sets it once; the balance refuses a regrid).
    m_solid[lev].reset();
    m_footprint[lev].reset();
    m_ground_shadow[lev].reset();
    m_sw_beam_sfc[lev].reset();
    m_ground_walls[lev].reset();
    m_ground_keep[lev].reset();
    m_roof_k[lev].reset();
    m_roof[lev].reset();
    m_roof_step[lev] = -1;
    m_walls_step[lev] = -1;
    m_shadow_step[lev] = -1;
    m_sweep_step[lev] = -1;
    m_shaded_step[lev] = -1;
    m_has_cover[lev] = 0;
    m_seb_updated[lev] = 0;
    // The level may have new grids: look at its land mask again.
    m_water_message[lev] = -1;
    m_flux_diag[lev] = FluxDiag{};
}

bool
TwoStreamRadiation::balance_on_nest (int lev, const BoxArray& ba, const Box& dom) const
{
    return lev > 0 && seb_prognostic_active() &&
           !rad_boxes_span_column(ba, dom) && rad_boxes_on_ground(ba, dom) &&
           !has_building_cover(lev) && !supplies_land_forcing(lev);
}

void
TwoStreamRadiation::supply_canopy_forcing (int lev, int m_top, bool ground_albedo)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(active(),
        "TwoStreamRadiation::supply_canopy_forcing: erf.radiation_model is not TwoStream");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lev >= 0 && lev < static_cast<int>(m_alb_sw.size()) && m_alb_sw[lev],
        "TwoStreamRadiation::supply_canopy_forcing: level " + std::to_string(lev) + " has not been defined");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_top >= 0,
        "TwoStreamRadiation::supply_canopy_forcing: the top of the canopy must be at or above the surface");
    // The level's grids flattened (the 2D fields' boxes, on their distribution), given the
    // interfaces 0 .. m_top in z; the sweep asserts that the column reaches m_top.
    BoxList canopy_boxes = m_alb_sw[lev]->boxArray().boxList();
    for (Box& b : canopy_boxes) { b.setRange(2, 0, m_top + 1); }
    // The beam alone: the diffuse light, the longwave and the ground's fluxes are the
    // sweep's interface fluxes, which ERF keeps (rad_fluxes); only the beam and the
    // cosine of the zenith are lost after the sweep.
    m_canopy[lev] = std::make_unique<MultiFab>(BoxArray(std::move(canopy_boxes)), m_alb_sw[lev]->DistributionMap(), 1, 0);
    m_canopy_cosz[lev] = std::make_unique<MultiFab>(m_alb_sw[lev]->boxArray(), m_alb_sw[lev]->DistributionMap(), 1, 0);
    // The ground's direct-beam albedo only for the faces that read it (erf.ibseb.ground_view_shadow).
    m_canopy_alb[lev].reset();
    if (ground_albedo) {
        m_canopy_alb[lev] = std::make_unique<MultiFab>(m_alb_sw[lev]->boxArray(), m_alb_sw[lev]->DistributionMap(), 2, 0);
        m_canopy_alb[lev]->setVal(0.0);
    }
    // Never read before a sweep has written them: canopy_forcing() returns null until then.
    m_canopy[lev]->setVal(0.0);
    m_canopy_cosz[lev]->setVal(0.0);
    m_canopy_m[lev] = m_top;
    m_canopy_step[lev] = -1;
}

void
TwoStreamRadiation::set_building_cover (int lev, const MultiFab& blanking, const Box& domain, bool take_ground_walls,
                                        bool start_on_roofs)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(active(),
        "TwoStreamRadiation::set_building_cover: erf.radiation_model is not TwoStream");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lev >= 0 && lev < static_cast<int>(m_alb_sw.size()) && m_alb_sw[lev],
        "TwoStreamRadiation::set_building_cover: level " + std::to_string(lev) + " has not been defined");
    // The sweep and the 2D fields go by the local index of the state's boxes, so the
    // blanking must be on the state's grids: the 2D boxes flattened from its own.
    BoxList flat = blanking.boxArray().boxList();
    for (Box& b : flat) { b.setRange(2, 0); }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(BoxArray(std::move(flat)) == m_alb_sw[lev]->boxArray() &&
                                     blanking.DistributionMap() == m_alb_sw[lev]->DistributionMap(),
        "TwoStreamRadiation::set_building_cover: the blanking is not on the level's grids");
    const BoxArray& ba2d = m_alb_sw[lev]->boxArray();
    const DistributionMapping& dm = m_alb_sw[lev]->DistributionMap();
    const int k0 = domain.smallEnd(2);
    // The solid cells are kept only up to the highest one of the level (the tallest
    // building), as the faces' beam is kept only up to the highest face: 4 bytes per cell
    // of that height, not of the whole column.
    int k_solid = k0 - 1;
    {
        ReduceOps<ReduceOpMax> reduce_op;
        ReduceData<int> reduce_data(reduce_op);
        for (MFIter mfi(blanking); mfi.isValid(); ++mfi) {
            const auto blank = blanking.const_array(mfi);
            reduce_op.eval(mfi.validbox(), reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<int> {
                return {(blank(i, j, k) >= Real(0.5)) ? k : std::numeric_limits<int>::lowest()};
            });
        }
        k_solid = amrex::max(k_solid, amrex::get<0>(reduce_data.value(reduce_op)));
        ParallelDescriptor::ReduceIntMax(k_solid);
    }
    BoxList solid_boxes = blanking.boxArray().boxList();
    for (Box& b : solid_boxes) {
        // A box wholly above the buildings keeps its bottom layer, all air.
        const int hi = amrex::max(b.smallEnd(2), amrex::min(b.bigEnd(2), k_solid));
        b.setBig(2, hi);
    }
    m_solid[lev] = std::make_unique<iMultiFab>(BoxArray(std::move(solid_boxes)), dm, 1, 0);
    m_footprint[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
    for (MFIter mfi(blanking); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        const auto blank = blanking.const_array(mfi);
        const auto solid = m_solid[lev]->array(mfi);
        const auto foot = m_footprint[lev]->array(mfi);
        ParallelFor((*m_solid[lev])[mfi].box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            solid(i, j, k) = (blank(i, j, k) >= Real(0.5)) ? 1 : 0;
        });
        // A box that does not reach the ground (a level whose radiation comes from its
        // parent) has no ground balance, and no footprint.
        if (bx.smallEnd(2) == k0) {
            ParallelFor(makeSlab(bx, 2, 0), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                foot(i, j, 0) = (blank(i, j, k0) >= Real(0.5)) ? Real(1.0) : Real(0.0);
            });
        } else {
            ParallelFor(makeSlab(bx, 2, 0), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                foot(i, j, 0) = Real(0.0);
            });
        }
    }
    m_has_cover[lev] = 1;
    // The shadow, and the beam it takes off, only where the ground balance will take them:
    // a balance on the sweep's shortwave, with the shortwave on, on a level that sweeps its
    // own columns (one whose rates come from its parent has no balance).
    bool sweeps = true;
    for (int ibox = 0; ibox < blanking.boxArray().size(); ++ibox) {
        const Box& b = blanking.boxArray()[ibox];
        sweeps = sweeps && b.smallEnd(2) == k0 && b.bigEnd(2) == domain.bigEnd(2);
    }
    if (m_rad->seb_enable && m_rad->seb_use_radiation_fluxes && m_rad->sw_enabled && sweeps) {
        m_ground_shadow[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_sw_beam_sfc[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_ground_shadow[lev]->setVal(0.0);
        m_sw_beam_sfc[lev]->setVal(0.0);
    } else {
        m_ground_shadow[lev].reset();
        m_sw_beam_sfc[lev].reset();
    }
    // What the walls send to the ground, only where the ground takes the shadow and the
    // longwave is on: the shortwave and the longwave terms are taken together or not at all.
    m_ground_walls[lev].reset();
    m_ground_keep[lev].reset();
    if (take_ground_walls && m_ground_shadow[lev] && m_rad->lw_enabled) {
        m_ground_walls[lev] = std::make_unique<MultiFab>(ba2d, dm, 3, 0);
        m_ground_keep[lev] = std::make_unique<MultiFab>(ba2d, dm, 3, 0);
        m_ground_walls[lev]->setVal(0.0);
        m_ground_keep[lev]->setVal(0.0);
    }
    m_walls_step[lev] = -1;
    // The cell on each column's roof, on a level that sweeps its own columns: the first
    // cell above the solid cells that stand on the ground (the bottom cell on open
    // ground; one above the kept solid cells where they are solid to their top).
    m_roof_k[lev].reset();
    m_roof[lev].reset();
    if (start_on_roofs && sweeps) {
        m_roof_k[lev] = std::make_unique<iMultiFab>(ba2d, dm, 1, 0);
        m_roof[lev] = std::make_unique<MultiFab>(ba2d, dm, ROOF_NCOMP, 0);
        m_roof[lev]->setVal(0.0);
        for (MFIter mfi(*m_roof_k[lev]); mfi.isValid(); ++mfi) {
            const auto solid = m_solid[lev]->const_array(mfi);
            const auto roof_k = m_roof_k[lev]->array(mfi);
            const int k_hi = (*m_solid[lev])[mfi].box().bigEnd(2);
            ParallelFor(makeSlab(mfi.validbox(), 2, 0), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                int k = k0;
                while (k <= k_hi && solid(i, j, k) != 0) { ++k; }
                roof_k(i, j, 0) = k;
            });
        }
        Gpu::streamSynchronize();
    }
    m_roof_step[lev] = -1;
    m_shadow_step[lev] = -1;
    m_shaded_step[lev] = -1;
}

MultiFab*
TwoStreamRadiation::roofs_for_step (int lev, int nstep)
{
    if (!has_building_cover(lev) || !starts_on_roofs(lev)) { return nullptr; }
    m_roof_step[lev] = nstep;
    return m_roof[lev].get();
}

MultiFab*
TwoStreamRadiation::ground_walls_for_step (int lev, int nstep)
{
    if (!has_building_cover(lev) || !takes_ground_walls(lev)) { return nullptr; }
    m_walls_step[lev] = nstep;
    return m_ground_walls[lev].get();
}

MultiFab*
TwoStreamRadiation::ground_shadow_for_step (int lev, int nstep)
{
    if (!has_building_cover(lev) || !m_ground_shadow[lev]) { return nullptr; }
    m_shadow_step[lev] = nstep;
    return m_ground_shadow[lev].get();
}

void
TwoStreamRadiation::mask_building_heating (int lev, MultiFab& qheating) const
{
    if (!has_building_cover(lev)) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(qheating.nComp() == 2 && qheating.boxArray().size() == m_solid[lev]->boxArray().size() &&
                                     qheating.DistributionMap() == m_solid[lev]->DistributionMap(),
        "TwoStreamRadiation::mask_building_heating: the heating rates are not on the level's grids");
    // The kept solid cells: each box of the level up to the tallest building.
    for (MFIter mfi(qheating); mfi.isValid(); ++mfi) {
        const Box sbx = (*m_solid[lev])[mfi].box() & mfi.validbox();
        if (sbx.isEmpty()) { continue; }
        const auto q = qheating.array(mfi);
        const auto solid = m_solid[lev]->const_array(mfi);
        ParallelFor(sbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (solid(i, j, k) != 0) { q(i, j, k, 0) = 0.0; q(i, j, k, 1) = 0.0; }
        });
    }
}

void
copy_surface_plane (const MultiFab& src2d, MultiFab& dst)
{
    BoxList flat = dst.boxArray().boxList();
    for (Box& b : flat) { b.setRange(2, 0); }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        BoxArray(std::move(flat)) == src2d.boxArray() &&
        dst.DistributionMap() == src2d.DistributionMap(),
        "copy_surface_plane: the destination's horizontal grids differ from the source's");
    for (MFIter mfi(dst); mfi.isValid(); ++mfi) {
        const Box& fab_box = dst[mfi].box();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(fab_box.smallEnd(2) <= 0 && fab_box.bigEnd(2) >= 0,
            "copy_surface_plane: the destination must hold the k = 0 plane in its valid or ghost region");
        const Box plane = makeSlab(mfi.validbox(), 2, 0);
        dst[mfi].template copy<RunOn::Device>(src2d[mfi], plane, 0, plane, 0, 1);
    }
}

// The gray sweep has one SW band. Publish its real direct/diffuse split using
// an assumed VIS fraction; the NIR components are residuals, so the four
// fields reconstruct the broadband downwelling flux (up to rounding).
void
write_slm_shortwave_plane (const MultiFab& sw2d, const MultiFab& beam2d,
                           Real visible_fraction, MultiFab* dir_vis, MultiFab* dir_nir,
                           MultiFab* dif_vis, MultiFab* dif_nir)
{
    if (!dir_vis && !dir_nir && !dif_vis && !dif_nir) { return; }
    auto validate = [&] (const MultiFab* dst) {
        if (!dst) { return; }
        BoxList flat = dst->boxArray().boxList();
        for (Box& b : flat) { b.setRange(2, 0); }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(BoxArray(std::move(flat)) == sw2d.boxArray() &&
                                         dst->DistributionMap() == sw2d.DistributionMap(),
            "TwoStream SLM shortwave destination grids differ from the sweep's surface grids");
    };
    validate(dir_vis);
    validate(dir_nir);
    validate(dif_vis);
    validate(dif_nir);
    for (MFIter mfi(sw2d); mfi.isValid(); ++mfi) {
        auto output = [&] (MultiFab* dst) -> Array4<Real> {
            if (!dst) { return {}; }
            const Box& fab_box = (*dst)[mfi].box();
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(fab_box.smallEnd(2) <= 0 && fab_box.bigEnd(2) >= 0,
                "TwoStream SLM shortwave destination does not contain the k = 0 surface plane");
            return dst->array(mfi);
        };
        const bool have_dv = dir_vis != nullptr, have_dn = dir_nir != nullptr;
        const bool have_fv = dif_vis != nullptr, have_fn = dif_nir != nullptr;
        const auto dv = output(dir_vis), dn = output(dir_nir);
        const auto fv = output(dif_vis), fn = output(dif_nir);
        const auto sw = sw2d.const_array(mfi), beam = beam2d.const_array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const Real total = sw(i, j, k), direct_raw = beam(i, j, k);
            Real direct_vis = lsm_undefined, direct_nir = lsm_undefined;
            Real diffuse_vis = lsm_undefined, diffuse_nir = lsm_undefined;
            if (amrex::Math::isfinite(total) && total >= 0.0 &&
                amrex::Math::isfinite(direct_raw) && direct_raw >= 0.0) {
                const Real direct = amrex::min(direct_raw, total);
                const Real diffuse = total - direct;
                direct_vis = visible_fraction * direct;
                direct_nir = direct - direct_vis;
                diffuse_vis = visible_fraction * diffuse;
                diffuse_nir = diffuse - diffuse_vis;
            }
            if (have_dv) { dv(i, j, k) = direct_vis; }
            if (have_dn) { dn(i, j, k) = direct_nir; }
            if (have_fv) { fv(i, j, k) = diffuse_vis; }
            if (have_fn) { fn(i, j, k) = diffuse_nir; }
        });
    }
}

const MultiFab*
TwoStreamRadiation::seb_surface_moisture (int lev, const SEBTypeMaps& maps)
{
    if (!active() || !m_rad->seb_enable || !m_rad->seb_surface_layer_uses_moisture ||
        lev >= static_cast<int>(m_moisture.size()) || !m_moisture[lev] || !m_q_sfc[lev]) {
        return nullptr;
    }
    using namespace erf_surface_moisture;
    const Real q_wilt = m_rad->seb_soil_moisture_wilt;
    const Real q_fc = m_rad->seb_soil_moisture_fc;

    // With a soil type: the soil's parameters for the bare-soil resistance of the top
    // seb_moisture_layer_depth_m, vegetation or not. With a vegetation type as well (which
    // needs a soil type): Noah-MP's canopy parameters. RadChoice::init_params checked both
    // categories.
    const NoahMPVegetationParams* veg = (m_rad->seb_vegetation_type != 0)
                                      ? noahmp_vegetation_params(m_rad->seb_vegetation_type) : nullptr;
    const NoahMPSoilParams* soil = (m_rad->seb_soil_type != 0)
                                 ? noahmp_soil_params(m_rad->seb_soil_type) : nullptr;
    const bool has_soil = (soil != nullptr);
    const bool vegetated = (veg != nullptr && has_soil);
    const Real f_veg = vegetated ? m_rad->seb_vegetation_fraction : Real(0.0);
    const Real lai = m_rad->seb_leaf_area_index;
    const Real rs_min = vegetated ? veg->rs_min : Real(0.0);
    const Real rs_max = vegetated ? veg->rs_max : Real(0.0);
    const Real rgl = vegetated ? veg->rgl : Real(0.0);
    const Real t_opt = vegetated ? veg->t_opt : Real(0.0);
    const Real hs = vegetated ? veg->hs : Real(0.0);
    const Real smc_max = has_soil ? soil->smc_max : Real(0.0);
    const Real bb = has_soil ? soil->bb : Real(0.0);
    const Real psi_sat = has_soil ? soil->psi_sat : Real(0.0);
    const Real d1 = m_rad->seb_moisture_layer_depth_m;
    const Real resistance_exponent = noahmp_soil_resistance_exponent;

    MultiFab& out = *m_moisture[lev];

    // The categories of the file (erf.radiation.seb_soil_type_from_file and
    // seb_vegetation_type_from_file). Each needs the one category of its kind, which
    // RadChoice::init_params checked; a map without it is not used.
    const bool soil_map = (maps.soil != nullptr) && has_soil;
    const bool veg_map = (maps.vegetation != nullptr) && vegetated;
    const bool use_mask = (soil_map || veg_map) && (maps.land_mask != nullptr);
    for (const iMultiFab* m : {soil_map ? maps.soil : nullptr, veg_map ? maps.vegetation : nullptr,
                               use_mask ? maps.land_mask : nullptr}) {
        if (m && (m->boxArray() != out.boxArray() || m->DistributionMap() != out.DistributionMap())) {
            Abort("TwoStreamRadiation::seb_surface_moisture: the soil or land-use categories or "
                  "the land mask of "
                  "level " + std::to_string(lev) + " are not on the grids of the surface fields");
        }
    }
    // The tables in device memory, made once; the kernel reads them through a pointer.
    if (!m_type_tables) { m_type_tables = std::make_unique<SEBTypeTablesOnDevice>(); }
    const SEBTypeTables* const tables = m_type_tables->data();

    const MultiFab& q_s = *m_q_sfc[lev];
    const MultiFab& t_s = *m_t_sfc[lev];
    // The shortwave down at the surface, from the net the balance holds and the albedo.
    const MultiFab* sw_net = m_sw_flux_sfc[lev].get();
    const MultiFab* albedo = m_alb_sw[lev].get();
    // Right after a restart, until the first call of advance refills the net shortwave:
    // the shortwave down of the checkpoint (see write_checkpoint).
    const MultiFab* sw_down_chk = (lev < static_cast<int>(m_sw_down_restart.size()))
                                ? m_sw_down_restart[lev].get() : nullptr;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto out_arr = out.array(mfi);
        const auto q_arr = q_s.const_array(mfi);
        const auto t_arr = t_s.const_array(mfi);
        const auto sw_arr = (vegetated && sw_net) ? sw_net->const_array(mfi) : Array4<const Real>{};
        const auto alb_arr = (vegetated && albedo) ? albedo->const_array(mfi) : Array4<const Real>{};
        const auto chk_arr = (vegetated && sw_down_chk) ? sw_down_chk->const_array(mfi) : Array4<const Real>{};
        const auto soil_arr = soil_map ? maps.soil->const_array(mfi) : Array4<const int>{};
        const auto veg_arr = veg_map ? maps.vegetation->const_array(mfi) : Array4<const int>{};
        const auto mask_arr = use_mask ? maps.land_mask->const_array(mfi) : Array4<const int>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // The maps apply on land (land mask >= 1); a water column keeps the inputs'.
            const bool land = !use_mask || mask_arr(i, j, k) >= 1;
            // The column's soil: its category's where the map holds a usable one, the one
            // category of the inputs elsewhere.
            Real c_wilt = q_wilt, c_fc = q_fc, c_smc_max = smc_max, c_bb = bb, c_psi_sat = psi_sat;
            if (soil_map && land) {
                const SEBSoilColumnParams& sp = tables->soil_of(soil_arr(i, j, k));
                if (sp.usable) {
                    c_wilt = sp.wilt;
                    c_fc = sp.fc;
                    c_smc_max = sp.smc_max;
                    c_bb = sp.bb;
                    c_psi_sat = sp.psi_sat;
                }
            }
            // The column's canopy: its category's where the map holds one, with no
            // vegetation for a category without (13, 15, 16, 17, 20).
            bool c_vegetated = vegetated;
            Real c_rs_min = rs_min, c_rs_max = rs_max, c_rgl = rgl, c_t_opt = t_opt, c_hs = hs;
            if (veg_map && land) {
                const SEBVegetationColumnParams& vp = tables->veg_of(veg_arr(i, j, k));
                if (vp.valid) {
                    c_vegetated = (vp.vegetated != 0);
                    c_rs_min = vp.rs_min;
                    c_rs_max = vp.rs_max;
                    c_rgl = vp.rgl;
                    c_t_opt = vp.t_opt;
                    c_hs = c_vegetated ? vp.hs : Real(0.0);
                }
            }

            const Real soil_factor = seb_moisture_availability(q_arr(i, j, k), c_wilt, c_fc);
            out_arr(i, j, k, SoilFactor) = soil_factor;
            out_arr(i, j, k, VegetationFraction) = c_vegetated ? f_veg : Real(0.0);
            Real r_c = no_flux_resistance;
            Real r_soil = no_flux_resistance;
            if (c_vegetated) {
                const Real a = (alb_arr) ? alb_arr(i, j, k) : Real(0.0);
                const Real sw_down = chk_arr ? chk_arr(i, j, k)
                                   : ((sw_arr && a < Real(1.0)) ? sw_arr(i, j, k) / (Real(1.0) - a) : Real(0.0));
                r_c = seb_canopy_resistance_without_vpd(c_rs_min, c_rs_max, c_rgl, c_t_opt, lai,
                                                        sw_down, t_arr(i, j, k), soil_factor);
            }
            Real rh_ground = Real(1.0);
            if (has_soil) {
                r_soil = seb_soil_evaporation_resistance(q_arr(i, j, k), c_smc_max, c_wilt, c_bb, d1,
                                                         resistance_exponent);
                rh_ground = seb_soil_surface_relative_humidity(q_arr(i, j, k), c_smc_max, c_psi_sat,
                                                               c_bb, t_arr(i, j, k));
            }
            out_arr(i, j, k, CanopyResistanceWithoutVPD) = r_c;
            out_arr(i, j, k, SoilResistance) = r_soil;
            out_arr(i, j, k, GroundRelativeHumidity) = rh_ground;
            out_arr(i, j, k, VaporDeficitParameter) = c_vegetated ? c_hs : Real(0.0);
        });
    }
    return m_moisture[lev].get();
}

void
TwoStreamRadiation::write_land_forcing (int lev,
                                        MultiFab* sw_flux_dn,
                                        MultiFab* lw_flux_dn,
                                        MultiFab* cos_zenith_angle,
                                        MultiFab* sw_dir_vis,
                                        MultiFab* sw_dir_nir,
                                        MultiFab* sw_dif_vis,
                                        MultiFab* sw_dif_nir) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(supplies_land_forcing(lev),
        "TwoStreamRadiation::write_land_forcing: level " + std::to_string(lev) +
        " was not defined to supply a land-surface model's forcing");
    if (sw_flux_dn != nullptr)       { copy_surface_plane(*m_sw_dn_sfc[lev], *sw_flux_dn); }
    if (lw_flux_dn != nullptr)       { copy_surface_plane(*m_lw_dn_sfc[lev], *lw_flux_dn); }
    if (cos_zenith_angle != nullptr) { copy_surface_plane(*m_cos_zenith[lev], *cos_zenith_angle); }
    if (sw_dir_vis || sw_dir_nir || sw_dif_vis || sw_dif_nir) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_sw_dir_sfc[lev] != nullptr,
            "TwoStream SLM shortwave outputs need direct-beam storage");
        write_slm_shortwave_plane(*m_sw_dn_sfc[lev], *m_sw_dir_sfc[lev], m_rad->sw_visible_fraction,
                                  sw_dir_vis, sw_dir_nir, sw_dif_vis, sw_dif_nir);
    }
}

void
TwoStreamRadiation::write_checkpoint (int lev, const std::string& checkpointname) const
{
    // The force-restore state is the only part of this model a restart must
    // carry; without it T_s and q_s restart from the scalar defaults.
    //
    // Every level: each one evolves its own force-restore state now, so each has
    // state worth restoring. A coarse level's values where a finer level covers it
    // are the average of that finer level's, restored on both sides.
    if (!active() || !m_rad->seb_enable) { return; }
    if (m_t_sfc[lev]) {
        VisMF::Write(*m_t_sfc[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_TSfc"));
    }
    if (m_q_sfc[lev]) {
        VisMF::Write(*m_q_sfc[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_QSfc"));
    }
    // The deep state evolves only with erf.radiation.seb_deep_prognostic_enable. The deep
    // temperature is also written when erf.radiation.seb_init_t_deep_from_file set it per
    // column, and the deep moisture when erf.radiation.seb_init_soil_moisture_from_file
    // did: the restart does not read the initial file again.
    if (seb_t_deep_is_state() && m_t_deep[lev]) {
        VisMF::Write(*m_t_deep[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_TDeep"));
    }
    if (seb_q_deep_is_state() && m_q_deep[lev]) {
        VisMF::Write(*m_q_deep[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_QDeep"));
    }
    // The shortwave down at the surface that the canopy resistance reads
    // (seb_surface_moisture). The surface layer forms the resistance before the step's sweep,
    // from the net shortwave and the albedo of the previous step, and neither is part of the
    // state above; without this a restarted run would take seb_sw_flux_default for one step.
    // The down flux is written, not the albedo, since the albedo maps are applied again at
    // the start of a run (ERF::init_seb_surface_maps) and would replace a snow-covered one.
    if (canopy_reads_shortwave() && m_sw_flux_sfc[lev] && m_alb_sw[lev]) {
        const MultiFab& net = *m_sw_flux_sfc[lev];
        const MultiFab& alb = *m_alb_sw[lev];
        MultiFab down(net.boxArray(), net.DistributionMap(), 1, 0);
        const MultiFab* restored = m_sw_down_restart[lev].get();
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(down, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.tilebox();
            const auto d = down.array(mfi);
            const auto n = net.const_array(mfi);
            const auto a = alb.const_array(mfi);
            const auto r = restored ? restored->const_array(mfi) : Array4<const Real>{};
            // The same expression as seb_surface_moisture, so a restart reads the same value
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                d(i, j, k) = r ? r(i, j, k)
                           : ((a(i, j, k) < Real(1.0)) ? n(i, j, k) / (Real(1.0) - a(i, j, k)) : Real(0.0));
            });
        }
        VisMF::Write(down, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_SWDown"));
    }
    m_hydro.write_checkpoint(lev, checkpointname);
    m_snow.write_checkpoint(lev, checkpointname);
}

void
TwoStreamRadiation::read_checkpoint (int lev, const std::string& restart_chkfile,
                                     const amrex::Periodicity& period)
{
    // Older checkpoints do not carry the state; then the defaults set by
    // define_level stand. Every level, matching write_checkpoint. A checkpoint
    // written before the SEB ran on fine levels simply has no file for them, which
    // the FileExists test below already handles.
    //
    // Each field is read on the grids in the file and redistributed onto the grids the
    // run uses, which differ when the restart re-made level 0 (issue 4225). The fields
    // are written with their ghost cells and an ordinary restart has always restored
    // those, so the halo is offered too.
    if (!active() || !m_rad->seb_enable) { return; }
    const std::string tsfc_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_TSfc");
    if (m_t_sfc[lev] && amrex::FileExists(tsfc_name + "_H")) {
        erf_checkpoint::read_checkpoint_multifab(*m_t_sfc[lev], tsfc_name, 0, 0, 1,
                                                 m_t_sfc[lev]->nGrowVect(), true, period);
    }
    const std::string qsfc_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_QSfc");
    if (m_q_sfc[lev] && amrex::FileExists(qsfc_name + "_H")) {
        erf_checkpoint::read_checkpoint_multifab(*m_q_sfc[lev], qsfc_name, 0, 0, 1,
                                                 m_q_sfc[lev]->nGrowVect(), true, period);
    }
    // A checkpoint written without the deep reservoir has no deep state: the defaults stand.
    // With erf.radiation.seb_init_t_deep_from_file and no deep reservoir only the deep
    // temperature is read. A checkpoint without it was written by a run whose deep
    // temperature was erf.radiation.seb_t_deep_default in every column, so that value, set
    // by define_level, continues that run; the initial file is not read on a restart.
    if (seb_t_deep_is_state()) {
        const bool reservoir = m_rad->seb_deep_prognostic_enable;
        const bool from_file = m_rad->seb_init_t_deep_from_file;
        bool t_deep_read = false;
        MultiFab* deep[] = {m_t_deep[lev].get(), m_q_deep[lev].get()};
        const char* deep_names[] = {"TwoStream_TDeep", "TwoStream_QDeep"};
        for (int n = 0; n < (reservoir ? 2 : 1); ++n) {
            const std::string name =
                MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", deep_names[n]);
            if (deep[n] && amrex::FileExists(name + "_H")) {
                erf_checkpoint::read_checkpoint_multifab(*deep[n], name, 0, 0, 1,
                                                         deep[n]->nGrowVect(), true, period);
                if (n == 0) { t_deep_read = true; }
            } else if (deep[n] && lev == 0 && n == 0 && from_file) {
                // Written by a run without the input and without the reservoir
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << ": erf.radiation.seb_init_t_deep_from_file is not used on "
                                  "this restart and the deep temperature "
                               << (reservoir ? "starts from " : "is ")
                               << "erf.radiation.seb_t_deep_default = "
                               << m_rad->seb_t_deep_default << " K in every column\n";
            } else if (deep[n] && lev == 0 && n == 1 && t_deep_read) {
                // Written with seb_init_t_deep_from_file and without the reservoir
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << "; the deep temperature is the checkpoint's and "
                                  "erf.radiation.seb_q_deep_default starts the deep moisture\n";
            } else if (deep[n] && lev == 0 && n == 0 && amrex::FileExists(
                           MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", deep_names[1]) + "_H")) {
                // Written with seb_init_soil_moisture_from_file and without the reservoir
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << "; erf.radiation.seb_t_deep_default starts the deep "
                                  "temperature and the deep moisture is the checkpoint's\n";
            } else if (deep[n] && lev == 0) {
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << "; erf.radiation.seb_t_deep_default and seb_q_deep_default "
                                  "start the deep reservoir\n";
            }
        }
    } else if (lev == 0 && amrex::FileExists(
                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_TDeep") + "_H")) {
        amrex::Print() << "NOTE: the checkpoint holds TwoStream_TDeep, which is not read: "
                          "neither erf.radiation.seb_deep_prognostic_enable nor "
                          "erf.radiation.seb_init_t_deep_from_file is set, and the deep "
                          "temperature is erf.radiation.seb_t_deep_default in every column\n";
    }
    // The deep moisture that erf.radiation.seb_init_soil_moisture_from_file set per column,
    // without the deep reservoir (with it the loop above read the field). A checkpoint
    // without it was written by a run whose deep moisture was
    // erf.radiation.seb_q_deep_default in every column, so that value continues that run.
    const std::string qdeep_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_QDeep");
    if (seb_q_deep_is_state() && !m_rad->seb_deep_prognostic_enable) {
        if (m_q_deep[lev] && amrex::FileExists(qdeep_name + "_H")) {
            erf_checkpoint::read_checkpoint_multifab(*m_q_deep[lev], qdeep_name, 0, 0, 1,
                                                     m_q_deep[lev]->nGrowVect(), true, period);
        } else if (m_q_deep[lev] && lev == 0) {
            amrex::Print() << "NOTE: the checkpoint has no TwoStream_QDeep: "
                              "erf.radiation.seb_init_soil_moisture_from_file is not used on "
                              "this restart and the deep moisture is "
                              "erf.radiation.seb_q_deep_default = "
                           << m_rad->seb_q_deep_default << " in every column\n";
        }
    } else if (!seb_q_deep_is_state() && lev == 0 && amrex::FileExists(qdeep_name + "_H")) {
        amrex::Print() << "NOTE: the checkpoint holds TwoStream_QDeep, which is not read: "
                          "neither erf.radiation.seb_deep_prognostic_enable nor "
                          "erf.radiation.seb_init_soil_moisture_from_file is set, and the "
                          "deep moisture is erf.radiation.seb_q_deep_default in every column\n";
    }
    // The shortwave down the canopy resistance read in the step before the checkpoint
    // (see write_checkpoint). It is used until the first call of advance; a checkpoint
    // without it leaves the net shortwave and the albedo of define_level, as before.
    const std::string swdown_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_SWDown");
    m_sw_down_restart[lev].reset();
    if (canopy_reads_shortwave() && m_sw_flux_sfc[lev] && amrex::FileExists(swdown_name + "_H")) {
        m_sw_down_restart[lev] = std::make_unique<MultiFab>(m_sw_flux_sfc[lev]->boxArray(),
                                                            m_sw_flux_sfc[lev]->DistributionMap(), 1, 0);
        erf_checkpoint::read_checkpoint_multifab(*m_sw_down_restart[lev], swdown_name, 0, 0, 1,
                                                 IntVect(0), false, period);
    } else if (canopy_reads_shortwave() && m_sw_flux_sfc[lev] && lev == 0) {
        amrex::Print() << "NOTE: the checkpoint has no TwoStream_SWDown: until the first "
                          "radiation step the canopy resistance reads "
                          "erf.radiation.seb_sw_flux_default = " << m_rad->seb_sw_flux_default
                       << " W/m^2, so this restart does not continue the run bit for bit\n";
    }
    m_hydro.read_checkpoint(lev, restart_chkfile, period);
    m_snow.read_checkpoint(lev, restart_chkfile, period);
}

Vector<MultiFab*>
TwoStreamRadiation::seb_prognostic_fields (int lev)
{
    Vector<MultiFab*> out;
    if (!seb_prognostic_active() || lev >= static_cast<int>(m_t_sfc.size())) { return out; }
    out.push_back(m_t_sfc[lev].get());
    out.push_back(m_q_sfc[lev].get());
    // The deep temperature is carried when it evolves and when it was set per column from
    // the initial file (seb_t_deep_is_state); so is the deep moisture (seb_q_deep_is_state).
    if (seb_t_deep_is_state()) { out.push_back(m_t_deep[lev].get()); }
    if (seb_q_deep_is_state()) { out.push_back(m_q_deep[lev].get()); }
    if (m_hydro.totals(lev)) { out.push_back(m_hydro.totals(lev)); }
    if (m_snow.defined(lev)) {
        out.push_back(m_snow.swe(lev));
        out.push_back(m_snow.totals(lev));
    }
    return out;
}

void
TwoStreamRadiation::hydrology_begin_step (int lev, const SurfacePrecipAccumulationSources& sources,
                                          int klo)
{
    if (!active() || m_rad->seb_precipitation_source == SEBPrecipitationSource::None) { return; }
    m_precip.begin_step(lev, sources, klo);
}

void
TwoStreamRadiation::hydrology_end_step (int lev, const SurfacePrecipAccumulationSources& sources,
                                        int klo, Real dt)
{
    if (!active() || m_rad->seb_precipitation_source == SEBPrecipitationSource::None) { return; }
    m_precip.end_step(lev, sources, klo, dt);
}

ForceRestoreSoil
TwoStreamRadiation::force_restore_soil (int lev) const
{
    ForceRestoreSoil v;
    if (!seb_prognostic_active() || lev < 0 || lev >= static_cast<int>(m_t_sfc.size()) ||
        !m_q_sfc[lev]) {
        return v;
    }
    const RadChoice& rc = *m_rad;
    v.q_sfc  = m_q_sfc[lev].get();
    v.q_deep = m_q_deep[lev].get();
    v.t_sfc  = m_t_sfc[lev].get();
    v.rain_rate = m_precip.rate(lev);
    v.d_s  = rc.seb_moisture_layer_depth_m;
    v.deep = rc.seb_deep_prognostic_enable;
    v.d_2  = v.deep ? rc.seb_deep_layer_depth_m : Real(0.0);  // 0 also when the depth only averages the file's SMOIS
    v.porosity = (rc.seb_soil_porosity > 0.0) ? rc.seb_soil_porosity
               : (rc.seb_soil_type != 0 ? noahmp_soil_params(rc.seb_soil_type)->smc_max : Real(-1.0));
    v.fc   = rc.seb_soil_moisture_fc;
    v.wilt = rc.seb_soil_moisture_wilt;
    return v;
}

void
TwoStreamRadiation::apply_surface_maps (int lev, const SEBSurfaceMaps& surface_maps)
{
    if (!active() || !m_rad->seb_enable) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lev >= 0 && lev < static_cast<int>(m_alb_sw.size()) &&
                                     m_alb_sw[lev] && m_emiss_lw[lev],
        "TwoStreamRadiation::apply_surface_maps called on a level define_level has not built");
    if (surface_maps.albedo) {
        seb_apply_surface_map(*m_alb_sw[lev], *surface_maps.albedo, "albedo");
    }
    if (surface_maps.emissivity) {
        seb_apply_surface_map(*m_emiss_lw[lev], *surface_maps.emissivity, "emissivity");
    }
}

void
TwoStreamRadiation::advance (int lev,
                             int nstep,
                             amrex::Real time,
                             amrex::Real dt_step,
                             const std::string& call_site,
                             const MultiFab& cons_old,
                             const MultiFab* z_phys_nd,
                             const Geometry& geom,
                             LandSurface& lsm,
                             const Vector<const MultiFab*>& radiation_inputs,
                             bool noahmp_active,
                             MultiFab* qheating,
                             MultiFab* rad_fluxes,
                             const MultiFab* t_surf,
                             const MultiFab* sfc_sens_flux,
                             const MultiFab* sfc_laten_flux,
                             const MultiFab* lat_m,
                             const MultiFab* lon_m,
                             double epoch_time,
                             bool have_datetime,
                             const iMultiFab* land_mask,
                             const SEBSurfaceMaps& surface_maps)
{
    BL_PROFILE("TwoStreamRadiation::advance()");

    // Only proceed if TwoStream radiation is enabled
    if (!active()) { return; }
    const RadChoice& rad_choice = *m_rad;

    // The checkpoint's shortwave down served the surface layer until now; from here the
    // net shortwave and the albedo this call writes take over (see read_checkpoint).
    if (lev < static_cast<int>(m_sw_down_restart.size())) { m_sw_down_restart[lev].reset(); }

    // A level on which no box holds a whole column has nothing for the sweep or the surface
    // state to work on; ERF::advance_radiation interpolates its fields from the parent
    // instead. Returning here covers the post-dycore call too, which comes from ERF::Advance
    // and does not test for it. Same test (rad_boxes_span_column) as level_needs_interpolation():
    // if the two tests disagreed, one of them would try to sweep a level the other had
    // already interpolated.
    //
    // The exception is a nest on the ground (balance_on_nest()): no sweep runs there, but its
    // ground balance does, on the parent's downwelling radiation that ERF hands it
    // (nest_downwelling()) before the call ahead of the dycore.
    const bool on_nest = lev > 0 && !rad_boxes_span_column(cons_old.boxArray(), geom.Domain());
    if (on_nest && !balance_on_nest(lev, cons_old.boxArray(), geom.Domain())) { return; }

    // ---- Contract checks. Each of these would otherwise surface as a wrong
    // heating rate or an out-of-bounds read several routines away.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(call_site == "pre_dycore" || call_site == "post_dycore",
        "TwoStreamRadiation::advance: call_site must be pre_dycore or post_dycore");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lev < m_alb_sw.size() && m_alb_sw[lev] != nullptr,
        "TwoStreamRadiation::advance called on a level define_level has not built");
    // The sweep indexes the 2D surface fields with the MFIter of the 3D state,
    // so both must have the same number of boxes on the same ranks.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_alb_sw[lev]->boxArray().size() == cons_old.boxArray().size() &&
        m_alb_sw[lev]->DistributionMap() == cons_old.DistributionMap(),
        "TwoStreamRadiation: the 2D surface fields and the 3D state are laid out differently");
    if (qheating != nullptr) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(qheating->nComp() == 2 &&
                                         qheating->boxArray() == cons_old.boxArray() &&
                                         qheating->DistributionMap() == cons_old.DistributionMap(),
            "TwoStreamRadiation: qheating must be the 2-component (SW, LW) field on the state's grids");
    }
    if (rad_choice.seb_enable) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_sw_flux_sfc[lev] && m_lw_flux_sfc[lev] && m_hfx_sfc[lev] &&
                                         m_lh_sfc[lev] && m_grdflx_sfc[lev] && m_q_sfc[lev] &&
                                         m_t_deep[lev] && m_q_deep[lev],
            "TwoStreamRadiation: seb_enable is set but the SEB fields were not allocated");
    }
    // The land-model forcing is read off the interface fluxes the sweep writes. Reached
    // only on a level that will sweep: the per-box interpolation return above comes first,
    // and a level whose radiation comes from its parent has no sweep and no rad_fluxes to
    // read here. Keep that order -- TwoStreamRadiationDriver.LandForcingIsUndefinedUntilASweep
    // advances such a level and expects it to return untouched.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!supplies_land_forcing(lev) || rad_fluxes != nullptr ||
                                     call_site == "post_dycore",
        "TwoStreamRadiation: supplying a land-surface model's forcing needs the rad_fluxes array");
    if (call_site == "post_dycore" && rad_choice.seb_prognostic_enable) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt_step > 0.0 && std::isfinite(dt_step),
            "TwoStreamRadiation: the force-restore update needs a positive, finite dt_step");
    }

    // The surface energy balance runs on every level that sweeps, and on a nest on the
    // ground (balance_on_nest()), each evolving its
    // own force-restore state.
    //
    // These fields are per level (see define_level), so two levels covering the same
    // column are not advancing one shared state twice -- they are forming two
    // independent estimates of one surface. Left alone those estimates drift apart,
    // which would give the longwave boundary condition two different values for the
    // same ground. ERF averages t_sfc and q_sfc down after the finer levels have
    // advanced, so a coarse cell carries the mean of its fine children and the two
    // agree where they overlap.
    //
    // A level that does not sweep returns earlier, unless it is a nest on the ground
    // (balance_on_nest()), whose balance forms its net radiation from its parent's.
    //
    // NOTE for anyone resolving a merge here: the development side of this line still
    // carries `&& (lev == 0)`, the single-level restriction. Taking that side back --
    // which a "resolve by accepting theirs" does -- silently turns this whole branch
    // into a no-op: the surface energy balance returns to level 0 only while the tests,
    // docs and PR all still claim otherwise. Keep this form.
    const bool seb_active = rad_choice.seb_enable;
    // The land mask counts only for the balance: a water column (mask 0) is not soil.
    // The mask is read by the local index of the state's boxes, as the 2D fields are.
    // How the mask is read is in ERF_SEBLandMask.H; balance_mask is nullptr with no balance.
    const iMultiFab* const balance_mask = seb_active ? land_mask : nullptr;
    if (balance_mask != nullptr) {
        AMREX_ALWAYS_ASSERT(m_alb_sw[lev]);
        seb_assert_land_mask_layout(balance_mask, *m_alb_sw[lev], "TwoStreamRadiation::advance");
        // A message only, once per set of grids (one reduction and one collective). The
        // kernels below read the mask as it is at each sweep, and ERF reads it again for
        // the average-down and the fill of a new level; none of them uses this flag.
        if (m_water_message[lev] < 0) {
            m_water_message[lev] = seb_land_mask_has_water(balance_mask) ? 1 : 0;
            if (m_water_message[lev] == 1) {
                // Say so once: the keys of the balance are read, but it does not run there.
                amrex::Print() << "TwoStreamRadiation: level " << lev
                               << " has water columns in its land mask. The force-restore "
                               << "balance does not run on them; their longwave boundary is "
                               << (t_surf != nullptr
                                   ? "the surface layer's surface temperature.\n"
                                   : "erf.rad_t_sfc (there is no surface layer at the lower boundary).\n");
            }
        }
    }
    // The force-restore state is only the longwave boundary when no external
    // surface-temperature provider owns that boundary on this level. The
    // canonical radiation input covers SurfaceModel providers such as SLM;
    // Noah-MP can also supply t_sfc directly when no canonical input is set.
    // Orthogonal to the level question above: this asks WHO owns the boundary,
    // that one asks WHETHER this level sweeps at all.
    const bool has_external_surface_temperature =
        (radiation_inputs.size() > 0 && radiation_inputs[0] != nullptr) ||
        (noahmp_active && lsm_has_field(lsm, lev, "t_sfc"));
    // The column kernel would substitute placeholders (rho = 1, rho*theta of
    // 288 K) for a non-finite or non-positive density or rho*theta and carry
    // on, hiding a corrupt state behind plausible heating rates. Refuse such
    // a state here instead.
    //
    // This runs every step, so it is one pass over the state and one
    // collective, not the three that contains_nan() plus two MultiFab::min()
    // calls would cost. A non-finite value is mapped to -infinity so that the
    // same minimum answers both questions: -infinity means non-finite, and any
    // other value <= 0 means non-positive. The reduction is collective, so
    // every rank takes the same branch.
    if (call_site == "pre_dycore") {
        ReduceOps<ReduceOpMin, ReduceOpMin> state_ops;
        ReduceData<amrex::Real, amrex::Real> state_data(state_ops);
        using StateTuple = typename decltype(state_data)::Type;
        for (MFIter mfi(cons_old, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto& arr = cons_old.const_array(mfi);
            state_ops.eval(mfi.tilebox(), state_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> StateTuple {
                    constexpr amrex::Real neg_inf = -std::numeric_limits<amrex::Real>::infinity();
                    const amrex::Real rho = arr(i,j,k,Rho_comp);
                    const amrex::Real rth = arr(i,j,k,RhoTheta_comp);
                    return {amrex::Math::isfinite(rho) ? rho : neg_inf,
                            amrex::Math::isfinite(rth) ? rth : neg_inf};
                });
        }
        auto state_tuple = state_data.value(state_ops);
        amrex::Real mins[2] = {amrex::get<0>(state_tuple), amrex::get<1>(state_tuple)};
        ParallelDescriptor::ReduceRealMin(mins, 2);
        const amrex::Real rho_min = mins[0];
        const amrex::Real rth_min = mins[1];
        if (!std::isfinite(rho_min) || !std::isfinite(rth_min)) {
            amrex::Abort("TwoStreamRadiation: the state handed to the column sweep at level " +
                         std::to_string(lev) + ", step " + std::to_string(nstep) +
                         " has a non-finite density or rho*theta");
        }
        if (!(rho_min > 0.0) || !(rth_min > 0.0)) {
            amrex::Abort("TwoStreamRadiation: the state handed to the column sweep at level " +
                         std::to_string(lev) + ", step " + std::to_string(nstep) +
                         " has a non-positive density (min " + std::to_string(rho_min) +
                         ") or rho*theta (min " + std::to_string(rth_min) + ")");
        }
    }

    // The column sweep runs once per step, at the pre-dycore call. The
    // post-dycore call would sweep the same old state (vars_old is not
    // swapped until the next step), so it reuses the cached flux diagnostics
    // and only advances the surface-energy-balance state.
    // A nest on the ground (on_nest) never sweeps.
    const bool do_sweep = !on_nest && (call_site != "post_dycore");

    // One diagnostics writer per level for the life of the run, so the
    // header-written flag and the (step, call_site, time) duplicate guard carry
    // over between calls. Per level rather than one for the run: the levels of a
    // hierarchy report the same step, call_site and time, so a single shared
    // guard would drop every level but the first. All of them append to the one
    // CSV, whose `level` column tells the rows apart.
    if (!m_diag[lev]) {
        m_diag[lev] = std::make_unique<RadiationDiagnostics>(
            rad_choice.verbosity, rad_choice.diag_file, lev,
            rad_choice.diag_enable, rad_choice.diag_stdout_enable,
            rad_choice.diag_tagged_enable, rad_choice.diag_regtest_line_enable,
            rad_choice.diag_csv_enable, rad_choice.diag_callsite_mode,
            rad_choice.diag_dedup_tol);
    }
    RadiationDiagnostics& rad_diag = *m_diag[lev];

    // ========================================
    // GPU-Safe ParallelFor Implementation with Cloud Fraction
    // Blending, Diffuse (Scattering) SW Flux, and Per-Level Heating Rate
    // Output (qheating_rates MultiFab)
    // ========================================

    // Initialize global diagnostics
    amrex::Real SW_surface = 0.0;
    amrex::Real SW_TOA = 0.0;
    amrex::Real SW_up_TOA = 0.0;
    amrex::Real LW_net_surface = 0.0;
    amrex::Real LW_up_TOA = 0.0;
    amrex::Real heating_rate_max = 0.0;
    amrex::Real seb_residual_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real seb_residual_max  = std::numeric_limits<amrex::Real>::quiet_NaN();

    //  Prognostic SEB surface temperature and moisture diagnostics
    amrex::Real t_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real t_s_max  = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real q_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real q_s_max  = std::numeric_limits<amrex::Real>::quiet_NaN();

    // Get state at this level (conservative variables: density, RhoTheta, etc.)
    const MultiFab& state_cons = cons_old;

    // Only compute radiation if we have valid state data
    if (state_cons.nComp() > 0 ) {

    // Trivially copyable parameter set for the device lambdas below
    // (RadChoice itself holds std::string members and cannot be captured),
    // with the sun of this call from the inputs shared with RRTMGP. The
    // incident SW at the top (SW_TOA) is a domain mean formed by the sweep,
    // since with a calendar sun it varies across the columns.
    TwoStreamParams ts_params = make_two_stream_params(rad_choice, m_rdOcp);
    if (do_sweep) { set_solar_state(ts_params, rad_choice, m_orbit, epoch_time, have_datetime, lev, nstep); }

        // Host-side storage for reduction results (will be set by device-side reduction)
        amrex::Real max_heating_global = 0.0;
        amrex::Real sw_surface_sum = 0.0;
        amrex::Real sw_up_toa_sum = 0.0;
        amrex::Real lw_net_sum = 0.0;
        amrex::Real lw_up_toa_sum = 0.0;
        amrex::Real sw_toa_sum = 0.0;
        amrex::Long n_columns_total = 0;

        // SEB residual diagnostics
        amrex::Real seb_residual_sum = 0.0;
        amrex::Long n_seb_columns = 0;

        // cloud fraction used to blend clear-sky and cloudy-column results.
        // cloud_fraction == 0.0 (default) means only the clear-sky column is
        // ever evaluated, and the blend below reduces to F = F_clear exactly.
        amrex::Real cloud_fraction = rad_choice.cloud_fraction;

        // qheating is ERF's 2-component (SW, LW) heating-rate MultiFab of this
        // level. If it is not allocated yet, the sweep still runs for the
        // diagnostics and skips the per-level heating write.
        MultiFab* qheating_mf = qheating;

        // Surface radiative fluxes for the SEB. Precedence: an LSM field when
        // the LSM exposes one; otherwise, with seb_use_radiation_fluxes, the
        // fluxes the column sweep below computes at the surface (written per
        // column by the sweep and left in place for the post-dycore call);
        // otherwise the scalar defaults.
        const bool sw_flux_from_rad = seb_active &&
                                      rad_choice.seb_use_radiation_fluxes &&
                                      !(noahmp_active && lsm_has_field(lsm, lev, "sav"));
        const bool lw_flux_from_rad = seb_active &&
                                      rad_choice.seb_use_radiation_fluxes &&
                                      !(noahmp_active && lsm_has_field(lsm, lev, "fira"));

        if (seb_active) {
            fill_or_copy_seb_field(m_alb_sw[lev].get(), lsm, lev, lsm_broadband_albedo_name, rad_choice.surface_albedo_sw);
            // With erf.radiation.seb_albedo_from_file the file's albedo of each column
            // replaces the one domain value just written. With the snow layer it is the
            // snow-free ALBBCK (ERF requires it then), and the snow below blends onto it;
            // without, it can be ALBEDO. ERF refuses the input with a land-surface model.
            if (surface_maps.albedo) {
                seb_apply_surface_map(*m_alb_sw[lev], *surface_maps.albedo, "albedo");
            }
            // With the snow layer, the albedo of each column is the blend of the snow-free
            // value just written and the snow albedo (Douville et al. 1995, Eq. 8).
            if (rad_choice.seb_snow_enable && m_snow.defined(lev)) {
                // The sweep below takes a land-surface model's albedo before this field;
                // the snow would then melt under an albedo that does not see it.
                if ((noahmp_active && lsm_has_field(lsm, lev, lsm_broadband_albedo_name)) ||
                    (radiation_inputs.size() > 2 && radiation_inputs[2] != nullptr)) {
                    amrex::Abort("erf.radiation.seb_snow_enable acts on the two-stream surface "
                                 "albedo, but a land-surface model supplies the albedo here; turn "
                                 "it off with a land-surface model");
                }
                // No snow lies on a building footprint, or on water.
                m_snow.apply_albedo(lev, *m_alb_sw[lev], ForceRestoreSnow::params(rad_choice),
                                    has_building_cover(lev) ? m_footprint[lev].get() : nullptr,
                                    balance_mask);
            }
            fill_or_copy_seb_field(m_emiss_lw[lev].get(), lsm, lev, "sfc_emis", rad_choice.surface_emissivity_lw);
            // With erf.radiation.seb_emissivity_from_file, the file's emissivity of each column.
            if (surface_maps.emissivity) {
                seb_apply_surface_map(*m_emiss_lw[lev], *surface_maps.emissivity, "emissivity");
            }

            // In prognostic mode, do not seed this state from an LSM field.
            // The column sweep applies external-provider precedence directly,
            // and the post-dycore update advances this state only when
            // TwoStream owns the surface-temperature boundary.
            if (!rad_choice.seb_prognostic_enable) {
                fill_or_copy_seb_field(m_t_sfc[lev].get(), lsm, lev, "t_sfc", rad_choice.rad_t_sfc);
            }

            // Net absorbed shortwave: Noah-MP splits it into the canopy (sav)
            // and ground (sag) parts. Net longwave: Noah-MP's fira is the
            // net flux to the atmosphere (positive up); the SEB wants the
            // absorbed flux, so the sign flips.
            if (!sw_flux_from_rad) {
                fill_or_copy_seb_field(m_sw_flux_sfc[lev].get(), lsm, lev, "sav",
                                       rad_choice.seb_sw_flux_default, 1.0, "sag");
            }
            if (!lw_flux_from_rad) {
                fill_or_copy_seb_field(m_lw_flux_sfc[lev].get(), lsm, lev, "fira",
                                       rad_choice.seb_lw_flux_default, -1.0);
            }
            // H and LE: a land-surface field of that name, else the flux the
            // surface layer applies to the air (so the ground loses what the air
            // receives), else the scalar defaults; see ERF_SEBTurbulentFlux.H.
            // No land model exposes "hfx" or "lh" today, so without one the
            // surface layer is the source. G is Noah-MP's grdflx when present.
            //
            // At the post-dycore call, the one the force-restore update uses, the
            // surface layer's flux is the one it applied during this step. At the
            // pre-dycore call it is the previous step's, which only the residual
            // diagnostic reads.
            const int surface_k = geom.Domain().smallEnd(2);
            fill_seb_turbulent_flux(*m_hfx_sfc[lev], SEBTurbulentFlux::Sensible,
                                    lsm_field(lsm, lev, "hfx"), sfc_sens_flux, surface_k,
                                    rad_choice.seb_turbulent_flux_source,
                                    rad_choice.seb_hfx_default);
            fill_seb_turbulent_flux(*m_lh_sfc[lev], SEBTurbulentFlux::Latent,
                                    lsm_field(lsm, lev, "lh"), sfc_laten_flux, surface_k,
                                    rad_choice.seb_turbulent_flux_source,
                                    rad_choice.seb_lh_default);
            fill_or_copy_seb_field(m_grdflx_sfc[lev].get(), lsm, lev, "grdflx", rad_choice.seb_grdflx_default);

            // Gate q_sfc fill on prognostic mode: same reasoning as t_sfc.
            if (!rad_choice.seb_prognostic_enable) {
                fill_or_copy_seb_field(m_q_sfc[lev].get(), lsm, lev, "noahmp_water_vapor_mixing_ratio_2m_vegetated", rad_choice.seb_q_sfc_default);
            }
            // No LSM exposes a deep-soil temperature or moisture in kg/kg by
            // name (Noah-MP's smstav / smstot are soil-moisture availability
            // and total column water), so the reservoir values are the
            // scalar defaults. With erf.radiation.seb_deep_prognostic_enable they evolve
            // (ERF_ForceRestoreHydrology.H) and are left alone here. So is the deep
            // temperature that erf.radiation.seb_init_t_deep_from_file set per column and
            // the deep moisture that erf.radiation.seb_init_soil_moisture_from_file set.
            if (!seb_t_deep_is_state()) {
                m_t_deep[lev]->setVal(rad_choice.seb_t_deep_default);
            }
            if (!seb_q_deep_is_state()) {
                m_q_deep[lev]->setVal(rad_choice.seb_q_deep_default);
            }
        }

        // The column sweep integrates the whole atmospheric column in one
        // kernel, so it needs every k of a box in a single pass. MFIter tiling
        // would hand it partial columns (the default CPU tile size splits z),
        // so this loop is deliberately untiled and works on valid boxes; the
        // horizontal ParallelFor below still provides the parallelism.
        const Box& rad_domain = geom.Domain();
        if (do_sweep) {
        for (MFIter mfi(state_cons, false); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.validbox();

            // A box that does not span the domain vertically would give this
            // column solver a truncated atmosphere: no beam from above, no
            // cooling to space. ERF only decomposes in z when max_grid_size_z
            // is smaller than the domain, so refuse that configuration rather
            // than return heating rates that look plausible and are wrong.
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                bx.smallEnd(2) == rad_domain.smallEnd(2) &&
                bx.bigEnd(2)   == rad_domain.bigEnd(2),
                "TwoStream radiation requires grids that span the domain in z; "
                "set amr.max_grid_size_z to at least amr.n_cell in z");
            const auto& state_arr = state_cons.const_array(mfi);
            // Geometry::CellSize() is host-only; read it here and hand the
            // value to the device sweep.
            const amrex::Real dz_uniform_lev = geom.CellSize(2);

            // Nodal heights for the layer thicknesses on a stretched or
            // terrain-following grid (nullptr on a uniform grid).
            Array4<const amrex::Real> z_phys_nd_arr;
            if (z_phys_nd != nullptr) {
                z_phys_nd_arr = z_phys_nd->const_array(mfi);
            }

            // Per-column scratch of the sweep (interfaces need nlev + 1 entries),
            // shared by the clear and cloudy evaluations of the same column.
            FArrayBox scratch_fab(two_stream_scratch_box(bx), TwoStreamScratch::NCOMP);
            Array4<amrex::Real> scratch_arr = scratch_fab.array();

            //  Wire LSM surface property fields or use standalone fallback MultiFabs
            // Priority:
            // 1. If LSM is active (lsm.Get_DataIdx() returns >=0), use real LSM fields
            // 2. Otherwise, use standalone fallback MultiFabs (allocated and constant-filled from RadChoice scalars)
            // The resolve_surface_*() helpers implement the full precedence chain with finite guards

            // SW albedo. With Noah-MP, its broadband albedo (see lsm_broadband_albedo_name)
            // comes first: the canonical SurfaceModel input radiation_inputs[2] is the
            // visible direct-beam band of RRTMGP's four (Noah-MP's sfc_alb_dir_vis), not a
            // broadband value. Otherwise that canonical input (SLM), then the standalone
            // field. resolve_surface_albedo_sw takes the value per column where it is in
            // [0, 1] and otherwise the erf.radiation.surface_albedo_sw default, so the
            // lsm_undefined placeholder over water, before the first land step and at
            // night (Noah-MP has no albedo without sunlight) falls back to the default.
            bool has_hetero_alb_sw = false;
            Array4<const amrex::Real> hetero_alb_sw_arr;
            const bool slm_albedo_split = m_sw_dir_sfc[lev] && radiation_inputs.size() > 5 &&
                radiation_inputs[2] && radiation_inputs[3] && radiation_inputs[4] && radiation_inputs[5];
            Array4<const amrex::Real> slm_alb_dir_vis_arr, slm_alb_dir_nir_arr;
            Array4<const amrex::Real> slm_alb_dif_vis_arr, slm_alb_dif_nir_arr;
            if (slm_albedo_split) {
                slm_alb_dir_vis_arr = radiation_inputs[2]->const_array(mfi);
                slm_alb_dir_nir_arr = radiation_inputs[3]->const_array(mfi);
                slm_alb_dif_vis_arr = radiation_inputs[4]->const_array(mfi);
                slm_alb_dif_nir_arr = radiation_inputs[5]->const_array(mfi);
            }
            {
                const MultiFab* lsm_albedo = noahmp_active
                                           ? lsm_field(lsm, lev, lsm_broadband_albedo_name)
                                           : nullptr;
                if (lsm_albedo != nullptr) {
                    hetero_alb_sw_arr = lsm_albedo->const_array(mfi);
                    has_hetero_alb_sw = true;
                } else if (radiation_inputs.size() > 2 && radiation_inputs[2]) {
                    hetero_alb_sw_arr = radiation_inputs[2]->const_array(mfi);
                    has_hetero_alb_sw = true;
                } else if (m_alb_sw[lev]) {
                    hetero_alb_sw_arr = m_alb_sw[lev]->const_array(mfi);
                    has_hetero_alb_sw = true;
                }
            }

            // LW emissivity: Try LSM field "sfc_emis"
            bool has_hetero_emiss_lw = false;
            Array4<const amrex::Real> hetero_emiss_lw_arr;
            {
                std::string varname_emiss = "sfc_emis";
                int lsm_idx = noahmp_active ? lsm.Get_DataIdx(lev, varname_emiss) : -1;
                if (radiation_inputs.size() > 1 && radiation_inputs[1]) {
                    hetero_emiss_lw_arr = radiation_inputs[1]->const_array(mfi);
                    has_hetero_emiss_lw = true;
                } else if (lsm_idx >= 0) {
                    auto lsm_ptr = lsm.Get_Data_Ptr(lev, lsm_idx);
                    if (lsm_ptr) {
                        hetero_emiss_lw_arr = lsm_ptr->const_array(mfi);
                        has_hetero_emiss_lw = true;
                    }
                } else if (m_emiss_lw[lev]) {
                    hetero_emiss_lw_arr = m_emiss_lw[lev]->const_array(mfi);
                    has_hetero_emiss_lw = true;
                }
            }

            // Keep the surface-temperature sources separate until the column
            // kernel resolves them per cell. An LSM field can exist globally
            // while carrying an undefined sentinel in an individual column;
            // that column must still fall through to SurfaceLayer theta.
            // The kernel's precedence is valid LSM absolute temperature,
            // valid prognostic SEB absolute temperature, SurfaceLayer theta,
            // then the scalar absolute-temperature fallback.
            bool has_lsm_t_sfc = false;
            Array4<const amrex::Real> lsm_t_sfc_arr;
            bool has_seb_t_sfc = false;
            Array4<const amrex::Real> seb_t_sfc_arr;
            bool has_surface_layer = false;
            Array4<const amrex::Real> surface_layer_theta_arr;
            {
                std::string varname_t_sfc = "t_sfc";
                int lsm_idx = noahmp_active ? lsm.Get_DataIdx(lev, varname_t_sfc) : -1;
                if (radiation_inputs.size() > 0 && radiation_inputs[0]) {
                    lsm_t_sfc_arr = radiation_inputs[0]->const_array(mfi);
                    has_lsm_t_sfc = true;
                } else if (lsm_idx >= 0) {
                    auto lsm_ptr = lsm.Get_Data_Ptr(lev, lsm_idx);
                    if (lsm_ptr) {
                        lsm_t_sfc_arr = lsm_ptr->const_array(mfi);
                        has_lsm_t_sfc = true;
                    }
                }
                // Prognostic SEB is a level-wide alternative to an authoritative
                // external surface-temperature provider. When one owns this
                // level's boundary, m_t_sfc is not advanced and is not offered
                // as a per-cell fallback.
                if (!has_lsm_t_sfc && rad_choice.seb_prognostic_enable &&
                    seb_active && m_t_sfc[lev]) {
                    seb_t_sfc_arr = m_t_sfc[lev]->const_array(mfi);
                    has_seb_t_sfc = true;
                }
                if (t_surf != nullptr) {
                    surface_layer_theta_arr = t_surf->const_array(mfi);
                    has_surface_layer = true;
                }
            }
            // The balance's skin is a soil temperature. Over water (land mask 0) it is
            // not offered, so the column falls through to the surface layer's sea surface
            // temperature, then to the scalar fallback.
            const SEBLandMaskView skin_mask = seb_land_mask_view(has_seb_t_sfc ? balance_mask : nullptr, mfi);

            // Per-column latitude and longitude for the calendar sun (only
            // the WRF and metgrid initializations fill them; otherwise the
            // erf.rad_cons_lat/lon constants apply).
            const bool has_latlon = (lat_m != nullptr) && (lon_m != nullptr);
            Array4<const amrex::Real> lat_arr, lon_arr;
            if (has_latlon) {
                lat_arr = lat_m->const_array(mfi);
                lon_arr = lon_m->const_array(mfi);
            }

            // Interface fluxes for ERF's rad_fluxes (SW up, SW down, LW up,
            // LW down at each layer's lower interface, plus the top of the
            // atmosphere in the z-ghost cell above the column), the level
            // layout RRTMGP writes. The cloudy evaluation goes to a scratch
            // FArrayBox on the same grown box and is blended like the
            // heating rates.
            const bool write_fluxes = (rad_fluxes != nullptr);
            Array4<amrex::Real> rad_flux_clear_arr;
            FArrayBox rad_flux_cloudy_fab;
            Array4<amrex::Real> rad_flux_cloudy_arr;
            if (write_fluxes) {
                rad_flux_clear_arr = rad_fluxes->array(mfi);
                if (cloud_fraction > 0.0) {
                    rad_flux_cloudy_fab.resize(two_stream_scratch_box(bx), 4);
                    rad_flux_cloudy_arr = rad_flux_cloudy_fab.array();
                }
            }


            // Surface flux arrays the sweep fills for the SEB when asked to.
            Array4<amrex::Real> sw_sfc_out;
            Array4<amrex::Real> lw_sfc_out;
            if (sw_flux_from_rad) sw_sfc_out = m_sw_flux_sfc[lev]->array(mfi);
            if (lw_flux_from_rad) lw_sfc_out = m_lw_flux_sfc[lev]->array(mfi);

            // What a land-surface model integrates on, written by the same kernel: the
            // surface-interface values of the (blended) fluxes, and the sun the sweep used.
            const bool supply_land = supplies_land_forcing(lev);
            const bool supply_split = m_sw_dir_sfc[lev] != nullptr;
            Array4<amrex::Real> sw_dn_out, sw_dir_out, lw_dn_out, coszen_out;
            if (supply_land) {
                sw_dn_out  = m_sw_dn_sfc[lev]->array(mfi);
                lw_dn_out  = m_lw_dn_sfc[lev]->array(mfi);
                coszen_out = m_cos_zenith[lev]->array(mfi);
                if (supply_split) { sw_dir_out = m_sw_dir_sfc[lev]->array(mfi); }
            }

            // What the building faces take (erf.ibseb.radiation = two_stream) besides the
            // interface fluxes, written by the same kernel: the direct beam at the canopy's
            // interfaces from the scratch of each evaluation, weighted as the blend weights
            // them, and the cosine of the zenith the sweep used.
            const bool supply_canopy = supplies_canopy_forcing(lev);
            const int  m_canopy_top = supply_canopy ? m_canopy_m[lev] : 0;
            const bool sw_on = rad_choice.sw_enabled;
            Array4<amrex::Real> canopy_out, canopy_cosz_out, canopy_alb_out;
            const bool supply_canopy_alb = supply_canopy && m_canopy_alb[lev];
            if (supply_canopy_alb) { canopy_alb_out = m_canopy_alb[lev]->array(mfi); }
            if (supply_canopy) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(write_fluxes,
                    "TwoStreamRadiation: the canopy forcing of the building faces needs the rad_fluxes array");
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_canopy_top <= bx.length(2),
                    "TwoStreamRadiation: the canopy reaches above the top of the column");
                canopy_out = m_canopy[lev]->array(mfi);
                canopy_cosz_out = m_canopy_cosz[lev]->array(mfi);
            }

            // The buildings, when the columns see them (set_building_cover): no heating in
            // their solid cells, and, for a ground balance on the sweep's shortwave, the
            // absorbed beam at the ground, which the update after the dycore takes off
            // the shaded open ground.
            const bool cover = has_building_cover(lev);
            const bool keep_beam = cover && sw_flux_from_rad && m_sw_beam_sfc[lev];
            Array4<const int> solid_arr;
            Array4<amrex::Real> sw_beam_out;
            int k_solid_top = bx.smallEnd(2) - 1;   // the solid cells are kept up to here
            if (cover) {
                solid_arr = m_solid[lev]->const_array(mfi);
                k_solid_top = amrex::min(bx.bigEnd(2), (*m_solid[lev])[mfi].box().bigEnd(2));
            }
            if (keep_beam) { sw_beam_out = m_sw_beam_sfc[lev]->array(mfi); }
            // For a nest on the ground below this level (surface_downwelling()): the beam,
            // the diffuse shortwave and the longwave reaching the ground, after the blend.
            // The total shortwave and the longwave down are the interface fluxes at the
            // ground; the beam is the scratch's of each evaluation.
            const bool keep_down = write_fluxes && m_sfc_down[lev];
            Array4<amrex::Real> sfc_down_out;
            if (keep_down) { sfc_down_out = m_sfc_down[lev]->array(mfi); }
            // For what the walls send to the ground (ground_walls_for_step()): the
            // longwave down at the ground and the ground's diffuse absorptance and emissivity.
            const bool keep_ground = keep_beam && takes_ground_walls(lev);
            Array4<amrex::Real> ground_keep_out;
            if (keep_ground) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(write_fluxes,
                    "TwoStreamRadiation: the walls' longwave on the ground (erf.ibseb.ground_sky_view) needs the rad_fluxes array");
                ground_keep_out = m_ground_keep[lev]->array(mfi);
            }

            // The roofs the columns under buildings start on (erf.ibseb.two_stream_roofs),
            // which the immersed-boundary balance gave for this step.
            const bool on_roofs = cover && starts_on_roofs(lev);
            Array4<const int> roof_k_arr;
            Array4<const amrex::Real> roof_arr;
            if (on_roofs) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_roof_step[lev] == nstep,
                    "TwoStreamRadiation: the roofs of level " + std::to_string(lev) + " are of step " +
                    std::to_string(m_roof_step[lev]) + ", the sweep of step " + std::to_string(nstep) +
                    "; the immersed-boundary balance must give them before the sweep (ERF::Advance())");
                roof_k_arr = m_roof_k[lev]->const_array(mfi);
                roof_arr = m_roof[lev]->const_array(mfi);
            }

            // Create a 2D box for (i,j) iteration over the horizontal extent
            // One GPU thread per (i,j) column; k-loop is sequential within each thread
            const auto& lo = bx.loVect();
            const auto& hi = bx.hiVect();
            Box xy_box(IntVect(lo[0], lo[1], 0), IntVect(hi[0], hi[1], 0));

            // Count columns in this box for later averaging
            amrex::Long n_cols = static_cast<amrex::Long>(bx.length(0)) *
                                 static_cast<amrex::Long>(bx.length(1));
            n_columns_total += n_cols;

            // Clear-sky-column heating rates are written directly
            // into the real qheating_rates MultiFab when available.
            // Fall back to a throwaway local FArrayBox otherwise (keeps the
            // kernel call GPU-safe even if qheating_rates isn't allocated).
            FArrayBox qheating_fallback_fab;
            Array4<amrex::Real> qheating_clear_arr;
            if (qheating_mf != nullptr) {
                qheating_clear_arr = qheating_mf->array(mfi);
            } else {
                qheating_fallback_fab.resize(bx, 2);
                qheating_clear_arr = qheating_fallback_fab.array();
            }

            // Cloudy-column heating rates always go into a scratch
            // FArrayBox; only used/blended when cloud_fraction > 0.
            FArrayBox qheating_cloudy_fab;
            Array4<amrex::Real> qheating_cloudy_arr;
            if (cloud_fraction > 0.0) {
                qheating_cloudy_fab.resize(bx, 2);
                qheating_cloudy_arr = qheating_cloudy_fab.array();
            }

            // GPU-safe reduction using ReduceOps (per-column results aggregated on device)
            amrex::Real max_heating_box = 0.0;
            amrex::Real sw_sum_box = 0.0;
            amrex::Real sw_up_sum_box = 0.0;
            amrex::Real lw_sum_box = 0.0;
            amrex::Real lw_up_sum_box = 0.0;
            amrex::Real sw_toa_sum_box = 0.0;

            // Device-side reduction: max heating, sums of the surface and
            // top-of-atmosphere fluxes
            ReduceOps<ReduceOpMax, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_ops;
            ReduceData<amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Real> reduce_data(reduce_ops);

            using ReduceTuple = typename decltype(reduce_data)::Type;

         // Launch parallel kernel over (i,j) columns
            reduce_ops.eval(xy_box, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int /*k_unused*/) -> ReduceTuple
                {
                    // Clear-sky column (always evaluated; this is the sole
                    // contributor when cloud_fraction == 0.0, matching earlier behavior)
                    amrex::Real max_heating_clear = 0.0;
                    amrex::Real sw_flux_clear = 0.0;
                    amrex::Real sw_up_clear = 0.0;
                    amrex::Real lw_net_clear = 0.0;
                    amrex::Real lw_up_clear = 0.0;
                    amrex::Real sw_toa_clear = 0.0;
                    amrex::Real cos_zenith_col = 0.0;
                    amrex::Real sw_beam_clear = 0.0;
                    // A column under a building starts on the roof face given for it; one
                    // without such a face (none given, or open ground) starts on the ground.
                    TwoStreamRoof roof_col;
                    // On a roof: a roof face stands on the column and its cell is above the
                    // box's bottom layer. The sweep takes the roof under the same condition
                    // (two_stream_starts_on_roof()), so what the faces read of this column
                    // below is what the sweep used.
                    const bool col_on_roof = on_roofs && roof_arr(i, j, 0, ROOF_SET) > amrex::Real(0.5)
                                          && two_stream_starts_on_roof(roof_k_arr(i, j, 0), bx.smallEnd(2));
                    if (col_on_roof) {
                        roof_col.k_lower = roof_k_arr(i, j, 0);
                        roof_col.albedo = roof_arr(i, j, 0, ROOF_ALBEDO);
                        roof_col.emissivity = roof_arr(i, j, 0, ROOF_EMISSIVITY);
                        roof_col.temperature = roof_arr(i, j, 0, ROOF_TEMPERATURE);
                        roof_col.lit = roof_arr(i, j, 0, ROOF_LIT);
                    }
                    const TwoStreamRoof* roof_ptr = col_on_roof ? &roof_col : nullptr;
                    vertical_two_stream_sweep(
                        i, j, bx, dz_uniform_lev, state_arr, ts_params, /*cloudy=*/false,
                        qheating_clear_arr,
                        max_heating_clear, sw_flux_clear, sw_up_clear, lw_net_clear, lw_up_clear,
                        sw_toa_clear,
                        z_phys_nd_arr, scratch_arr,
                        has_hetero_alb_sw, &hetero_alb_sw_arr,
                        has_hetero_emiss_lw, &hetero_emiss_lw_arr,
                        has_lsm_t_sfc, &lsm_t_sfc_arr,
                        has_seb_t_sfc && !skin_mask.water(i, j), &seb_t_sfc_arr,
                        has_surface_layer, &surface_layer_theta_arr,
                        has_latlon, &lat_arr, &lon_arr,
                        write_fluxes ? &rad_flux_clear_arr : nullptr,
                        &cos_zenith_col,
                        keep_beam ? &sw_beam_clear : nullptr,
                        roof_ptr,
                        slm_albedo_split ? &slm_alb_dir_vis_arr : nullptr,
                        slm_albedo_split ? &slm_alb_dir_nir_arr : nullptr,
                        slm_albedo_split ? &slm_alb_dif_vis_arr : nullptr,
                        slm_albedo_split ? &slm_alb_dif_nir_arr : nullptr);

                    const amrex::Real beam_clear = (supply_split && sw_on && cos_zenith_col > 0.0)
                        ? scratch_arr(i, j, bx.smallEnd(2), TwoStreamScratch::F_DIR) : 0.0;
                    amrex::Real beam_col = beam_clear;
                    // The scratch holds this evaluation's beam until the cloudy one overwrites it.
                    // Selected before any arithmetic: with the shortwave off or the sun down
                    // the scratch was never written (its signaling NaN must not be read).
                    const bool lit_col = sw_on && cos_zenith_col > amrex::Real(0.0);
                    const amrex::Real beam_down_clear = (keep_down && lit_col)
                        ? scratch_arr(i, j, bx.smallEnd(2), TwoStreamScratch::F_DIR) : amrex::Real(0.0);
                    amrex::Real beam_down_col = beam_down_clear;
                    if (supply_canopy) {
                        two_stream_canopy_beam(i, j, bx.smallEnd(2), m_canopy_top, scratch_arr,
                                               TwoStreamScratch::F_DIR, sw_on, cos_zenith_col,
                                               cloud_fraction, false, canopy_out);
                    }

                    amrex::Real max_heating_col = max_heating_clear;
                    amrex::Real sw_flux_col = sw_flux_clear;
                    amrex::Real sw_up_col = sw_up_clear;
                    amrex::Real lw_net_col = lw_net_clear;
                    amrex::Real lw_up_col = lw_up_clear;
                    amrex::Real sw_beam_col = sw_beam_clear;

                    // Cloudy column only needs to be evaluated when there is a
                    // nonzero cloud fraction; this keeps the cloud_fraction==0
                    // path numerically and computationally identical.
                    if (cloud_fraction > 0.0) {
                         amrex::Real max_heating_cloudy = 0.0;
                         amrex::Real sw_flux_cloudy = 0.0;
                         amrex::Real sw_up_cloudy = 0.0;
                         amrex::Real lw_net_cloudy = 0.0;
                         amrex::Real lw_up_cloudy = 0.0;
                         amrex::Real sw_toa_cloudy = 0.0;
                         amrex::Real sw_beam_cloudy = 0.0;
                         vertical_two_stream_sweep(
                            i, j, bx, dz_uniform_lev, state_arr, ts_params, /*cloudy=*/true,
                            qheating_cloudy_arr,
                            max_heating_cloudy, sw_flux_cloudy, sw_up_cloudy, lw_net_cloudy, lw_up_cloudy,
                            sw_toa_cloudy,
                            z_phys_nd_arr, scratch_arr,
                            has_hetero_alb_sw, &hetero_alb_sw_arr,
                            has_hetero_emiss_lw, &hetero_emiss_lw_arr,
                            has_lsm_t_sfc, &lsm_t_sfc_arr,
                            has_seb_t_sfc && !skin_mask.water(i, j), &seb_t_sfc_arr,
                            has_surface_layer, &surface_layer_theta_arr,
                            has_latlon, &lat_arr, &lon_arr,
                            write_fluxes ? &rad_flux_cloudy_arr : nullptr,
                            nullptr,
                            keep_beam ? &sw_beam_cloudy : nullptr,
                            roof_ptr,
                            slm_albedo_split ? &slm_alb_dir_vis_arr : nullptr,
                            slm_albedo_split ? &slm_alb_dir_nir_arr : nullptr,
                            slm_albedo_split ? &slm_alb_dif_vis_arr : nullptr,
                            slm_albedo_split ? &slm_alb_dif_nir_arr : nullptr);

                        // Blend clear-sky and cloudy-column results
                        sw_flux_col = (1.0 - cloud_fraction) * sw_flux_clear +
                                      cloud_fraction * sw_flux_cloudy;
                        sw_up_col = (1.0 - cloud_fraction) * sw_up_clear +
                                    cloud_fraction * sw_up_cloudy;
                        lw_net_col = (1.0 - cloud_fraction) * lw_net_clear +
                                     cloud_fraction * lw_net_cloudy;
                        lw_up_col = (1.0 - cloud_fraction) * lw_up_clear +
                                    cloud_fraction * lw_up_cloudy;
                        sw_beam_col = (1.0 - cloud_fraction) * sw_beam_clear +
                                      cloud_fraction * sw_beam_cloudy;
                        if (supply_split) {
                            const amrex::Real beam_cloudy = (sw_on && cos_zenith_col > 0.0)
                                ? scratch_arr(i, j, bx.smallEnd(2), TwoStreamScratch::F_DIR) : 0.0;
                            beam_col = (1.0 - cloud_fraction) * beam_clear + cloud_fraction * beam_cloudy;
                        }
                        const amrex::Real beam_down_cloudy = (keep_down && lit_col)
                            ? scratch_arr(i, j, bx.smallEnd(2), TwoStreamScratch::F_DIR) : amrex::Real(0.0);
                        beam_down_col = (1.0 - cloud_fraction) * beam_down_clear +
                                        cloud_fraction * beam_down_cloudy;
                        max_heating_col = std::max(max_heating_clear, max_heating_cloudy);
                        if (supply_canopy) {
                            two_stream_canopy_beam(i, j, bx.smallEnd(2), m_canopy_top, scratch_arr,
                                                   TwoStreamScratch::F_DIR, sw_on, cos_zenith_col,
                                                   cloud_fraction, true, canopy_out);
                        }

                        // Blend per-level heating rates in place
                        // into qheating_clear_arr (which is the real output
                        // MultiFab when qheating_mf != nullptr).
                        int kmin = bx.smallEnd(2);
                        int kmax = bx.bigEnd(2);
                        for (int k = kmin; k <= kmax; ++k) {
                            for (int comp = 0; comp < 2; ++comp) {
                                amrex::Real q_clear_val = qheating_clear_arr(i, j, k, comp);
                                amrex::Real q_cloudy_val = qheating_cloudy_arr(i, j, k, comp);
                                qheating_clear_arr(i, j, k, comp) =
                                    (1.0 - cloud_fraction) * q_clear_val +
                                    cloud_fraction * q_cloudy_val;
                            }
                        }
                        if (write_fluxes) {
                            // nlev + 1 levels: the top interface sits at kmax + 1
                            for (int k = kmin; k <= kmax + 1; ++k) {
                                for (int comp = 0; comp < 4; ++comp) {
                                    rad_flux_clear_arr(i, j, k, comp) =
                                        (1.0 - cloud_fraction) * rad_flux_clear_arr(i, j, k, comp) +
                                        cloud_fraction * rad_flux_cloudy_arr(i, j, k, comp);
                                }
                            }
                        }
                    }

                    // No heating in the solid cells of a building: what its cells would
                    // absorb is its faces' (the immersed-boundary balance takes the
                    // column at each face's own height). In a column that holds one, the
                    // largest rate is then taken over its air cells, from the blended rates.
                    if (cover) {
                        bool has_solid = false;
                        for (int k = bx.smallEnd(2); k <= k_solid_top; ++k) {
                            if (solid_arr(i, j, k) != 0) {
                                qheating_clear_arr(i, j, k, 0) = 0.0;
                                qheating_clear_arr(i, j, k, 1) = 0.0;
                                has_solid = true;
                            }
                        }
                        if (has_solid) {
                            amrex::Real q_max = 0.0;
                            for (int k = bx.smallEnd(2); k <= bx.bigEnd(2); ++k) {
                                q_max = amrex::max(q_max, std::abs(qheating_clear_arr(i, j, k, 0)) +
                                                          std::abs(qheating_clear_arr(i, j, k, 1)));
                            }
                            max_heating_col = q_max;
                        }
                    }

                    // Surface fluxes for the SEB: absorbed shortwave, and the
                    // absorbed longwave, which is minus the net (up - down).
                    if (sw_flux_from_rad) sw_sfc_out(i, j, 0) = sw_flux_col;
                    if (keep_beam) sw_beam_out(i, j, 0) = sw_beam_col;
                    if (lw_flux_from_rad) lw_sfc_out(i, j, 0) = -lw_net_col;
                    // What reaches the ground, for a nest below (after the blend above). The
                    // diffuse part is the total less the beam, floored at zero against rounding.
                    if (keep_down) {
                        const int k_ground = bx.smallEnd(2);
                        sfc_down_out(i, j, 0, SFC_DOWN_BEAM) = beam_down_col;
                        sfc_down_out(i, j, 0, SFC_DOWN_DIFFUSE) =
                            amrex::max(amrex::Real(0.0), rad_flux_clear_arr(i, j, k_ground, 1) - beam_down_col);
                        sfc_down_out(i, j, 0, SFC_DOWN_LW) = rad_flux_clear_arr(i, j, k_ground, 3);
                    }

                    // The land model's forcing, after the clear/cloudy blend above.
                    if (supply_land) {
                        two_stream_land_forcing(i, j, bx.smallEnd(2), rad_flux_clear_arr,
                                                cos_zenith_col, sw_dn_out(i, j, 0),
                                                lw_dn_out(i, j, 0), coszen_out(i, j, 0));
                        if (supply_split) {
                            sw_dir_out(i, j, 0) = amrex::min(amrex::max(beam_col, amrex::Real(0.0)),
                                                               amrex::max(sw_dn_out(i, j, 0), amrex::Real(0.0)));
                        }
                    }

                    // After the clear/cloudy blend: the longwave down at the ground, and the
                    // diffuse absorptance and the emissivity the sweep gave this column's ground.
                    if (keep_ground) {
                        const TwoStreamSurfaceAlbedos ground_albedos = resolve_two_stream_surface_albedos(
                            i, j, &hetero_alb_sw_arr, ts_params, has_hetero_alb_sw,
                            slm_albedo_split ? &slm_alb_dir_vis_arr : nullptr,
                            slm_albedo_split ? &slm_alb_dir_nir_arr : nullptr,
                            slm_albedo_split ? &slm_alb_dif_vis_arr : nullptr,
                            slm_albedo_split ? &slm_alb_dif_nir_arr : nullptr);
                        ground_keep_out(i, j, 0, 0) = rad_flux_clear_arr(i, j, bx.smallEnd(2), 3);
                        ground_keep_out(i, j, 0, 1) = amrex::Real(1.0) - ground_albedos.diffuse;
                        ground_keep_out(i, j, 0, 2) = resolve_surface_emissivity_lw(i, j, &hetero_emiss_lw_arr, ts_params,
                                                                                    has_hetero_emiss_lw);
                    }

                    // The sun the building faces must share (their beam is in canopy_out).
                    if (supply_canopy) {
                        canopy_cosz_out(i, j, 0) = (cos_zenith_col > amrex::Real(0.0)) ? cos_zenith_col : amrex::Real(0.0);
                    }
                    // The direct-beam albedo the sweep gave this column's ground.
                    if (supply_canopy_alb) {
                        // On a roof: the roof's albedo for the beam that reaches it, and
                        // the interface the roof is at, for the faces that read this column.
                        if (col_on_roof) {
                            canopy_alb_out(i, j, 0, 0) = roof_col.albedo * roof_col.lit;
                            canopy_alb_out(i, j, 0, 1) = static_cast<amrex::Real>(roof_col.k_lower - bx.smallEnd(2));
                        } else {
                            const TwoStreamSurfaceAlbedos ground_albedos = resolve_two_stream_surface_albedos(
                                i, j, &hetero_alb_sw_arr, ts_params, has_hetero_alb_sw,
                                slm_albedo_split ? &slm_alb_dir_vis_arr : nullptr,
                                slm_albedo_split ? &slm_alb_dir_nir_arr : nullptr,
                                slm_albedo_split ? &slm_alb_dif_vis_arr : nullptr,
                                slm_albedo_split ? &slm_alb_dif_nir_arr : nullptr);
                            canopy_alb_out(i, j, 0, 0) = ground_albedos.direct;
                            canopy_alb_out(i, j, 0, 1) = amrex::Real(0.0);
                        }
                    }

                    // The incident TOA flux is the same for both evaluations.
                    // Return tuple for reduction
                    return {max_heating_col, sw_flux_col, sw_up_col, lw_net_col, lw_up_col, sw_toa_clear};
                }
            );

            // Copy results from device to host
            amrex::Gpu::synchronize();
            auto reduce_tuple = reduce_data.value(reduce_ops);
            max_heating_box = amrex::get<0>(reduce_tuple);
            sw_sum_box = amrex::get<1>(reduce_tuple);
            sw_up_sum_box = amrex::get<2>(reduce_tuple);
            lw_sum_box = amrex::get<3>(reduce_tuple);
            lw_up_sum_box = amrex::get<4>(reduce_tuple);
            sw_toa_sum_box = amrex::get<5>(reduce_tuple);

            // Accumulate box results into global results
            max_heating_global = std::max(max_heating_global, max_heating_box);
            sw_surface_sum += sw_sum_box;
            sw_up_toa_sum += sw_up_sum_box;
            lw_net_sum += lw_sum_box;
            lw_up_toa_sum += lw_up_sum_box;
            sw_toa_sum += sw_toa_sum_box;

        }
        // Every accumulator above is rank-local. Reduce before forming means
        // and maxima, so the diagnostics describe the whole domain and do
        // not change with the decomposition. These are collective calls; the
        // conditions around them are input-driven and identical on all ranks.
        if (do_sweep) {
            amrex::Real sums[5] = {sw_surface_sum, sw_up_toa_sum, lw_net_sum, lw_up_toa_sum, sw_toa_sum};
            ParallelDescriptor::ReduceRealSum(sums, 5);
            sw_surface_sum = sums[0]; sw_up_toa_sum = sums[1];
            lw_net_sum = sums[2];     lw_up_toa_sum = sums[3];
            sw_toa_sum = sums[4];
            ParallelDescriptor::ReduceLongSum(n_columns_total);
            ParallelDescriptor::ReduceRealMax(max_heating_global);
            // The faces may take this sweep's canopy forcing in this step, and only in it.
            if (supplies_canopy_forcing(lev)) { m_canopy_step[lev] = nstep; }
            // The shadow on the ground must be of this step too (see the update below).
            m_sweep_step[lev] = nstep;
            // The downwelling at the ground is this sweep's (written only with the interface fluxes).
            if (m_sfc_down[lev] && rad_fluxes != nullptr) { m_sfc_down_set[lev] = 1; }
        }
        } // do_sweep

        // A nest on the ground (balance_on_nest()), before the dycore: its net radiation
        // from the parent's downwelling that ERF just put in m_sfc_down (nest_downwelling())
        // and the nest's own albedo, emissivity and skin (seb_nest_net_radiation()). The
        // shortwave and the longwave each only when the balance takes it from the radiation;
        // otherwise the field keeps the default or land-model value written above. Then the
        // level's cached means say a balance step may follow (seb_radiation_ready below).
        if (on_nest && seb_active && call_site == "pre_dycore") {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(sw_flux_from_rad || lw_flux_from_rad) || m_sfc_down[lev],
                "TwoStreamRadiation: the ground balance of nest level " + std::to_string(lev) +
                " takes the radiation, but the level keeps no downwelling field");
            const amrex::Real sigma = stefan_boltzmann;
            amrex::Real sw_sum = 0.0;
            amrex::Real lw_sum = 0.0;
            amrex::Long n_cols = 0;
            if (sw_flux_from_rad || lw_flux_from_rad) {
                ReduceOps<ReduceOpSum, ReduceOpSum> nest_ops;
                ReduceData<amrex::Real, amrex::Real> nest_data(nest_ops);
                using NestTuple = typename decltype(nest_data)::Type;
                for (MFIter mfi(*m_sfc_down[lev]); mfi.isValid(); ++mfi) {
                    const Box xy_box = makeSlab(mfi.validbox(), 2, 0);
                    n_cols += xy_box.numPts();
                    const auto down = m_sfc_down[lev]->const_array(mfi);
                    // The albedo and emissivity in the sweep's order (a land model is excluded
                    // on a nest): the surface model's fields where it gives them, else the
                    // level's maps.
                    const auto alb = (radiation_inputs.size() > 2 && radiation_inputs[2])
                                   ? radiation_inputs[2]->const_array(mfi) : m_alb_sw[lev]->const_array(mfi);
                    const auto emis = (radiation_inputs.size() > 1 && radiation_inputs[1])
                                    ? radiation_inputs[1]->const_array(mfi) : m_emiss_lw[lev]->const_array(mfi);
                    // The skin likewise: a surface model's where it gives one (the balance then
                    // does not advance the level's own). Over water the balance does not run, and
                    // the sweep would take the surface layer's temperature there; the nest takes
                    // its own t_sfc, which only the level's mean in the flux record sees.
                    const auto t_s = (radiation_inputs.size() > 0 && radiation_inputs[0])
                                   ? radiation_inputs[0]->const_array(mfi) : m_t_sfc[lev]->const_array(mfi);
                    const auto sw_out = sw_flux_from_rad ? m_sw_flux_sfc[lev]->array(mfi) : Array4<amrex::Real>{};
                    const auto lw_out = lw_flux_from_rad ? m_lw_flux_sfc[lev]->array(mfi) : Array4<amrex::Real>{};
                    const bool do_sw = sw_flux_from_rad;
                    const bool do_lw = lw_flux_from_rad;
                    nest_ops.eval(xy_box, nest_data,
                        [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept -> NestTuple {
                            // The same albedo and emissivity the sweep would give this column.
                            const amrex::Real alb_dir = resolve_surface_albedo_sw(i, j, &alb, ts_params, true);
                            const amrex::Real alb_dif =
                                resolve_surface_albedo_sw_diffuse(alb_dir, ts_params.surface_albedo_sw_diffuse);
                            const amrex::Real eps = resolve_surface_emissivity_lw(i, j, &emis, ts_params, true);
                            amrex::Real sw_net = 0.0;
                            amrex::Real lw_net = 0.0;
                            seb_nest_net_radiation(down(i, j, 0, SFC_DOWN_BEAM), down(i, j, 0, SFC_DOWN_DIFFUSE),
                                                   down(i, j, 0, SFC_DOWN_LW), alb_dir, alb_dif, eps,
                                                   t_s(i, j, 0), sigma, sw_net, lw_net);
                            if (do_sw) { sw_out(i, j, 0) = sw_net; }
                            if (do_lw) { lw_out(i, j, 0) = lw_net; }
                            return {sw_net, lw_net};
                        });
                }
                auto nest_tuple = nest_data.value(nest_ops);
                sw_sum = amrex::get<0>(nest_tuple);
                lw_sum = amrex::get<1>(nest_tuple);
                amrex::Real sums[2] = {sw_sum, lw_sum};
                ParallelDescriptor::ReduceRealSum(sums, 2);
                sw_sum = sums[0];
                lw_sum = sums[1];
                ParallelDescriptor::ReduceLongSum(n_cols);
            }
            constexpr amrex::Real nan = std::numeric_limits<amrex::Real>::quiet_NaN();
            const amrex::Real inv_n = (n_cols > 0) ? amrex::Real(1.0) / static_cast<amrex::Real>(n_cols) : nan;
            // A nest has no top of the atmosphere and no heating of its own: those stay NaN.
            // The net longwave is kept as the sweep keeps it, up minus down.
            m_flux_diag[lev] = FluxDiag{true, sw_sum * inv_n, nan, nan, -lw_sum * inv_n, nan, nan};
            if (m_sfc_down[lev]) { m_sfc_down_set[lev] = 1; }
        }

        // The heating rates go straight into the RhoTheta source term, so a
        // non-finite value here becomes a non-finite state one step later.
        if (do_sweep && qheating_mf != nullptr &&
            (qheating_mf->contains_nan(0, 2, 0) || qheating_mf->contains_inf(0, 2, 0))) {
            amrex::Abort("TwoStreamRadiation: non-finite heating rate after the column sweep at level " +
                         std::to_string(lev) + ", step " + std::to_string(nstep));
        }

         // Warn if diagnostic is requested but SEB infrastructure isn't enabled
        if (rad_choice.seb_diagnostic_enable && !rad_choice.seb_enable && lev == 0) {
            static bool warned_seb_misconfig = false;
            if (!warned_seb_misconfig && ParallelDescriptor::IOProcessor()) {
                Print() << "WARNING: erf.radiation.seb_diagnostic_enable=true but "
                           "seb_enable=false; SEB residual diagnostics will report NaN. "
                           "Set erf.radiation.seb_enable=true to enable SEB field "
                           "population.\n";
                warned_seb_misconfig = true;
            }
        }
        // The buildings on the ground balance, at the update after the dycore (see
        // set_building_cover): a footprint absorbs no shortwave, and with the shortwave
        // from the sweep the open ground the buildings shade loses the beam the sweep
        // brought it. The shadow is the immersed-boundary balance's, of the sun of this
        // step's sweep: that balance runs between the two calls (ERF::Advance()), and the
        // stamps say so. Once per sweep, so a second call cannot take the beam twice. The
        // call before the dycore sees the sweep's own values, which only its residual
        // diagnostic reads.
        const bool cover_seb = seb_active && has_building_cover(lev);
        if (cover_seb && call_site == "post_dycore") {
            const bool take_beam = sw_flux_from_rad && m_ground_shadow[lev] && m_flux_diag[lev].valid &&
                                   m_shaded_step[lev] != m_sweep_step[lev];
            if (take_beam) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_shadow_step[lev] == m_sweep_step[lev],
                    "TwoStreamRadiation: the ground's shadow on level " + std::to_string(lev) + " is of step " +
                    std::to_string(m_shadow_step[lev]) + ", its sweep of step " + std::to_string(m_sweep_step[lev]) +
                    "; the immersed-boundary balance must give it between the sweep and the update (ERF::Advance())");
            }
            // What the walls send to the open ground (erf.ibseb.ground_sky_view), with the
            // beam, once per sweep: the ground keeps its absorbed diffuse shortwave (the
            // sweep's less the beam) and the sky's longwave through the part of its view
            // the walls leave open, and takes the walls' through the rest.
            // The shortwave and the longwave together: only when the balance takes both from the sweep.
            const bool take_walls = take_beam && takes_ground_walls(lev) && lw_flux_from_rad;
            if (take_walls) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_walls_step[lev] == m_sweep_step[lev],
                    "TwoStreamRadiation: what the walls send to the ground on level " + std::to_string(lev) + " is of step " +
                    std::to_string(m_walls_step[lev]) + ", its sweep of step " + std::to_string(m_sweep_step[lev]) +
                    "; the immersed-boundary balance must give it between the sweep and the update (ERF::Advance())");
            }
            for (MFIter mfi(*m_sw_flux_sfc[lev]); mfi.isValid(); ++mfi) {
                const Box xy_box = makeSlab(mfi.validbox(), 2, 0);
                const auto sw = m_sw_flux_sfc[lev]->array(mfi);
                const auto foot = m_footprint[lev]->const_array(mfi);
                const auto shadow = take_beam ? m_ground_shadow[lev]->const_array(mfi) : Array4<const Real>{};
                const auto beam = take_beam ? m_sw_beam_sfc[lev]->const_array(mfi) : Array4<const Real>{};
                const auto walls = take_walls ? m_ground_walls[lev]->const_array(mfi) : Array4<const Real>{};
                const auto keep = take_walls ? m_ground_keep[lev]->const_array(mfi) : Array4<const Real>{};
                const auto lw = take_walls ? m_lw_flux_sfc[lev]->array(mfi) : Array4<Real>{};
                ParallelFor(xy_box, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                    if (foot(i, j, 0) > Real(0.5)) {
                        sw(i, j, 0) = 0.0;
                        return;
                    }
                    if (take_walls) {
                        const GroundWallTerms t = two_stream_ground_wall_terms(
                            sw(i, j, 0), beam(i, j, 0), walls(i, j, 0, 0), walls(i, j, 0, 1), walls(i, j, 0, 2),
                            keep(i, j, 0, 0), keep(i, j, 0, 1), keep(i, j, 0, 2));
                        sw(i, j, 0) += t.d_sw;
                        lw(i, j, 0) += t.d_lw;
                    }
                    if (take_beam && shadow(i, j, 0) > Real(0.5)) {
                        sw(i, j, 0) -= beam(i, j, 0);
                    }
                });
            }
            if (take_beam) { m_shaded_step[lev] = m_sweep_step[lev]; }
        }
        // From the level's first update after a sweep on, the net shortwave is the balance's.
        if (seb_active && call_site == "post_dycore" && m_flux_diag[lev].valid) { m_seb_updated[lev] = 1; }

        // Compute SEB residual diagnostics if enabled
        if (rad_choice.seb_diagnostic_enable && seb_active) {
            seb_residual_max = 0.0;
            // Second loop over boxes to compute SEB residual from populated SEB
            // MultiFabs. Untiled: the work below is per surface column, and a
            // tiled iteration would visit each (i,j) once per z tile.
            for (MFIter mfi(state_cons, false); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.validbox();
                const auto& lo = bx.loVect();
                const auto& hi = bx.hiVect();
                Box xy_box(IntVect(lo[0], lo[1], 0), IntVect(hi[0], hi[1], 0));

                // Get SEB field arrays
                Array4<const amrex::Real> sw_flux_arr = m_sw_flux_sfc[lev]->const_array(mfi);
                Array4<const amrex::Real> lw_flux_arr = m_lw_flux_sfc[lev]->const_array(mfi);
                Array4<const amrex::Real> hfx_arr = m_hfx_sfc[lev]->const_array(mfi);
                Array4<const amrex::Real> lh_arr = m_lh_sfc[lev]->const_array(mfi);
                Array4<const amrex::Real> grdflx_arr = m_grdflx_sfc[lev]->const_array(mfi);
                // A building's footprint is not ground the balance runs on.
                const bool skip_footprints = cover_seb;
                Array4<const amrex::Real> foot_arr;
                if (skip_footprints) { foot_arr = m_footprint[lev]->const_array(mfi); }
                // Nor is a water column (land mask 0).
                const SEBLandMaskView lmask = seb_land_mask_view(balance_mask, mfi);

                // Count columns and compute residuals
                amrex::Long n_cols_box = 0;
                amrex::Real residual_sum_box = 0.0;
                amrex::Real residual_max_box = 0.0;

                // GPU-safe reduction for SEB residuals
                ReduceOps<ReduceOpSum, ReduceOpMax, ReduceOpSum> seb_reduce_ops;
                ReduceData<amrex::Real, amrex::Real, amrex::Long> seb_reduce_data(seb_reduce_ops);

                using SEBReduceTuple = typename decltype(seb_reduce_data)::Type;

                seb_reduce_ops.eval(xy_box, seb_reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int /*k_unused*/) -> SEBReduceTuple {
                        if ((skip_footprints && foot_arr(i, j, 0) > amrex::Real(0.5)) ||
                            lmask.water(i, j)) {
                            return {amrex::Real(0.0), amrex::Real(0.0), amrex::Long(0)};
                        }
                        amrex::Real sw_net = sw_flux_arr(i, j, 0);
                        amrex::Real lw_net = lw_flux_arr(i, j, 0);
                        amrex::Real hfx = hfx_arr(i, j, 0);
                        amrex::Real lh = lh_arr(i, j, 0);
                        amrex::Real grdflx = grdflx_arr(i, j, 0);

                        // Compute residual using helper function
                        amrex::Real residual = diagnose_seb_residual(sw_net, lw_net, hfx, lh, grdflx);

                        // Return sum and abs(max) of residual, and the column count
                        return {residual, std::abs(residual), amrex::Long(1)};
                    }
                );

                // Copy results from device to host
                amrex::Gpu::synchronize();
                auto seb_reduce_tuple = seb_reduce_data.value(seb_reduce_ops);
                residual_sum_box = amrex::get<0>(seb_reduce_tuple);
                residual_max_box = amrex::get<1>(seb_reduce_tuple);
                n_cols_box = amrex::get<2>(seb_reduce_tuple);

                // Accumulate into global results
                seb_residual_sum += residual_sum_box;
                seb_residual_max = std::max(seb_residual_max, residual_max_box);
                n_seb_columns += n_cols_box;
            }
            ParallelDescriptor::ReduceRealSum(seb_residual_sum);
            ParallelDescriptor::ReduceRealMax(seb_residual_max);
            ParallelDescriptor::ReduceLongSum(n_seb_columns);
        }

        //  Prognostic SEB surface temperature and moisture evolution
        // Only advance the force-restore state when TwoStream owns the
        // surface-temperature boundary at this level.
        //
        // With the surface radiation taken from the sweep, also wait for this level's
        // first sweep. Until then m_sw_flux_sfc / m_lw_flux_sfc hold what define_level
        // left, and advancing on them would apply the scalar defaults for that step. That
        // is the first step of a level built by interp_atmos_from_coarse, whose pre-dycore
        // sweep ERF::advance_radiation skips (the level's state is not yet consistent),
        // while this post-dycore call still arrives.
        //
        // A nest on the ground always waits for its call before the dycore, which ERF makes
        // only when the nest's balance runs (ERF::seb_balance_runs(), which also asks the
        // parent), so the two agree on which nests evolve a skin.
        const bool seb_radiation_ready = m_flux_diag[lev].valid ||
                                         (!on_nest && !(sw_flux_from_rad || lw_flux_from_rad));
        if (rad_choice.seb_prognostic_enable && seb_active &&
            call_site == "post_dycore" && seb_radiation_ready) {
            if (!has_external_surface_temperature) {
                // No external provider owns the boundary; advance TwoStream's state.

                // Initialize diagnostics for T_s and q_s
                amrex::Real t_s_sum = 0.0;
                amrex::Real t_s_max_val = -std::numeric_limits<amrex::Real>::max();
                amrex::Real q_s_sum = 0.0;
                amrex::Real q_s_max_val = -std::numeric_limits<amrex::Real>::max();
                amrex::Long n_prog_columns = 0;

                // Third loop over boxes for prognostic SEB update. Untiled for
                // the same reason as above, and here it also matters for
                // correctness: the force-restore update is applied in place, so
                // visiting a column twice would advance it twice in one step.
                for (MFIter mfi(state_cons, false); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.validbox();
                    const auto& lo = bx.loVect();
                    const auto& hi = bx.hiVect();
                    Box xy_box(IntVect(lo[0], lo[1], 0), IntVect(hi[0], hi[1], 0));

                    // Get SEB field arrays (read-only)
                    Array4<const amrex::Real> sw_flux_arr = m_sw_flux_sfc[lev]->const_array(mfi);
                    Array4<const amrex::Real> lw_flux_arr = m_lw_flux_sfc[lev]->const_array(mfi);
                    Array4<const amrex::Real> hfx_arr = m_hfx_sfc[lev]->const_array(mfi);
                    Array4<const amrex::Real> lh_arr = m_lh_sfc[lev]->const_array(mfi);
                    Array4<const amrex::Real> grdflx_arr = m_grdflx_sfc[lev]->const_array(mfi);
                    Array4<const amrex::Real> t_deep_arr = m_t_deep[lev]->const_array(mfi);
                    Array4<const amrex::Real> q_deep_arr = m_q_deep[lev]->const_array(mfi);

                    // Get SEB state arrays (read-write for prognostic update)
                    Array4<amrex::Real> t_s_arr = m_t_sfc[lev]->array(mfi);
                    Array4<amrex::Real> q_s_arr = m_q_sfc[lev]->array(mfi);
                    // A building's footprint keeps its state (see set_building_cover).
                    const bool hold_footprints = cover_seb;
                    Array4<const amrex::Real> foot_arr;
                    if (hold_footprints) { foot_arr = m_footprint[lev]->const_array(mfi); }
                    // Under snow the upper bound of T_s waits for the snow step below: the
                    // heat above it melts snow first (ERF_ForceRestoreSnow.H).
                    const bool melt_first = rad_choice.seb_snow_enable && m_snow.defined(lev);
                    Array4<const amrex::Real> swe_arr;
                    if (melt_first) { swe_arr = m_snow.swe(lev)->const_array(mfi); }
                    // So does a water column (land mask 0): the update is a soil's.
                    const SEBLandMaskView lmask = seb_land_mask_view(balance_mask, mfi);
                    // Count columns and prepare for reductions
                    amrex::Long n_cols_box = 0;
                    amrex::Real t_s_sum_box = 0.0;
                    amrex::Real t_s_max_box = -std::numeric_limits<amrex::Real>::max();
                    amrex::Real q_s_sum_box = 0.0;
                    amrex::Real q_s_max_box = -std::numeric_limits<amrex::Real>::max();

                    // GPU-safe update for prognostic T_s and q_s with reductions
                    ReduceOps<ReduceOpSum, ReduceOpMax, ReduceOpSum, ReduceOpMax, ReduceOpSum> prog_reduce_ops;
                    ReduceData<amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Long> prog_reduce_data(prog_reduce_ops);

                    using ProgReduceTuple = typename decltype(prog_reduce_data)::Type;

                    prog_reduce_ops.eval(xy_box, prog_reduce_data,
                            [=,  C_s=rad_choice.seb_surface_heat_capacity,
                            tau=rad_choice.seb_restore_timescale_s,
                            d_s=rad_choice.seb_moisture_layer_depth_m,
                            tau_q=rad_choice.seb_moisture_restore_timescale_s,
                            t_min=rad_choice.seb_prognostic_t_min_k,
                            t_max=rad_choice.seb_prognostic_t_max_k,
                            q_min=rad_choice.seb_prognostic_q_min,
                            q_max=rad_choice.seb_prognostic_q_max]
                            AMREX_GPU_DEVICE (int i, int j, int /*k_unused*/) -> ProgReduceTuple {
                            if ((hold_footprints && foot_arr(i, j, 0) > amrex::Real(0.5)) ||
                                lmask.water(i, j)) {
                                constexpr amrex::Real lowest = std::numeric_limits<amrex::Real>::lowest();
                                return {amrex::Real(0.0), lowest, amrex::Real(0.0), lowest, amrex::Long(0)};
                            }
                            amrex::Real t_s_old = t_s_arr(i, j, 0);
                            amrex::Real q_s_old = q_s_arr(i, j, 0);

                            // Read forcing data
                            amrex::Real sw_net = sw_flux_arr(i, j, 0);
                            amrex::Real lw_net = lw_flux_arr(i, j, 0);
                            amrex::Real hfx = hfx_arr(i, j, 0);
                            amrex::Real lh = lh_arr(i, j, 0);
                            amrex::Real grdflx = grdflx_arr(i, j, 0);
                            amrex::Real t_deep_val = t_deep_arr(i, j, 0);
                            amrex::Real q_deep_val = q_deep_arr(i, j, 0);

                            // Compute SEB residual
                            amrex::Real seb_res = diagnose_seb_residual(sw_net, lw_net, hfx, lh, grdflx);

                            // Compute tendencies
                            amrex::Real dT_s_dt = prognostic_dTs_dt(seb_res, t_s_old, t_deep_val,
                                                                     C_s, tau);
                            amrex::Real dq_s_dt = prognostic_dqs_dt(lh, q_s_old, q_deep_val,
                                                                     d_s, tau_q);

                            // Explicit Euler update over the step size
                            amrex::Real t_s_new = t_s_old + dt_step * dT_s_dt;
                            amrex::Real q_s_new = q_s_old + dt_step * dq_s_dt;

                            // Clamp to valid ranges
                            const bool under_snow = melt_first && swe_arr(i, j, 0) > amrex::Real(0.0);
                            t_s_new = amrex::max(t_min, under_snow ? t_s_new : amrex::min(t_max, t_s_new));
                            q_s_new = amrex::max(q_min, amrex::min(q_max, q_s_new));

                            // Write back updated values (this modifies the device array)
                            t_s_arr(i, j, 0) = t_s_new;
                            q_s_arr(i, j, 0) = q_s_new;

                            // Return for reduction: sum T_s, max T_s, sum q_s, max q_s, one column
                            return {t_s_new, std::abs(t_s_new), q_s_new, std::abs(q_s_new), amrex::Long(1)};
                        });

                    // Copy results from device to host
                    amrex::Gpu::synchronize();
                    auto prog_reduce_tuple = prog_reduce_data.value(prog_reduce_ops);
                    t_s_sum_box = amrex::get<0>(prog_reduce_tuple);
                    t_s_max_box = amrex::get<1>(prog_reduce_tuple);
                    q_s_sum_box = amrex::get<2>(prog_reduce_tuple);
                    q_s_max_box = amrex::get<3>(prog_reduce_tuple);
                    n_cols_box = amrex::get<4>(prog_reduce_tuple);

                    // Accumulate into global results
                    t_s_sum += t_s_sum_box;
                    t_s_max_val = std::max(t_s_max_val, t_s_max_box);
                    q_s_sum += q_s_sum_box;
                    q_s_max_val = std::max(q_s_max_val, q_s_max_box);
                    n_prog_columns += n_cols_box;
                }

                // The force-restore kernels return a zero tendency on any
                // non-finite input, so a NaN here means the state itself was
                // corrupted (a bad restart file, or an overwrite elsewhere).
                if (m_t_sfc[lev]->contains_nan(0, 1, 0) || m_q_sfc[lev]->contains_nan(0, 1, 0)) {
                    amrex::Abort("TwoStreamRadiation: non-finite surface temperature or moisture "
                                 "after the force-restore update at level " + std::to_string(lev) +
                                 ", step " + std::to_string(nstep));
                }

                // The force-restore hydrology (ERF_ForceRestoreHydrology.H): rain, runoff,
                // the deep reservoir, drainage and the deep temperature, after the balance
                // and on the same columns. A second pass so that with it off the balance's
                // kernel and its answers are unchanged.
                // The snow layer (ERF_ForceRestoreSnow.H), between the balance and the
                // hydrology: it takes the frozen precipitation, lowers T_s where snow melts
                // and leaves the melt water for the hydrology step below.
                const bool snow_on = rad_choice.seb_snow_enable && m_snow.defined(lev);
                if (snow_on) {
                    amrex::Real t_s_sum_snow = 0.0;
                    amrex::Real t_s_max_snow = -std::numeric_limits<amrex::Real>::max();
                    const ForceRestoreSnow::StepSums ss = m_snow.step(
                        lev, *m_t_sfc[lev], *m_lh_sfc[lev],
                        cover_seb ? m_footprint[lev].get() : nullptr, dt_step,
                        ForceRestoreSnow::params(rad_choice), m_precip.frozen(lev, dt_step),
                        t_s_sum_snow, t_s_max_snow, balance_mask);
                    // The melt changed T_s: the step's T_s statistics are those after it.
                    t_s_sum = t_s_sum_snow;
                    t_s_max_val = t_s_max_snow;
                    // Counted in the step's own reduction.
                    if (ss.bad_columns > 0) {
                        amrex::Abort("TwoStreamRadiation: non-finite surface temperature, or "
                                     "non-finite or negative snow water equivalent, after the force-restore snow step at level " +
                                     std::to_string(lev) + ", step " + std::to_string(nstep));
                    }
                    if (rad_choice.verbosity >= 2 && ss.columns > 0) {
                        const amrex::Real inv_n = amrex::Real(1.0) / static_cast<amrex::Real>(ss.columns);
                        amrex::Print() << "Force-restore snow at level " << lev << ", step " << nstep
                                       << " (column means, kg/m^2): snowfall = " << ss.snowfall * inv_n
                                       << ", sublimation = " << ss.sublimation * inv_n
                                       << ", melt = " << ss.melt * inv_n
                                       << ", snow water equivalent = " << ss.swe * inv_n
                                       << "; max column budget residual = " << ss.max_residual
                                       << " kg/m^2\n";
                    }
                }

                if (rad_choice.seb_hydrology_enabled()) {
                    const ForceRestoreHydrology::StepSums hs = m_hydro.step(
                        lev, *m_t_sfc[lev], *m_q_sfc[lev], *m_q_deep[lev], *m_t_deep[lev],
                        *m_lh_sfc[lev], cover_seb ? m_footprint[lev].get() : nullptr,
                        dt_step, ForceRestoreHydrology::params(rad_choice),
                        m_precip.rain(lev, dt_step),
                        snow_on ? m_snow.soil_water(lev) : nullptr,
                        balance_mask);
                    if (m_q_sfc[lev]->contains_nan(0, 1, 0) || m_q_deep[lev]->contains_nan(0, 1, 0) ||
                        m_t_deep[lev]->contains_nan(0, 1, 0)) {
                        amrex::Abort("TwoStreamRadiation: non-finite soil water or deep temperature "
                                     "after the force-restore hydrology at level " + std::to_string(lev) +
                                     ", step " + std::to_string(nstep));
                    }
                    if (rad_choice.verbosity >= 2 && hs.columns > 0) {
                        const amrex::Real inv_n = amrex::Real(1.0) / static_cast<amrex::Real>(hs.columns);
                        amrex::Print() << "Force-restore hydrology at level " << lev << ", step " << nstep
                                       << " (column means, kg/m^2 this step): rain = " << hs.rain * inv_n
                                       << ", evaporation = " << hs.evaporation * inv_n
                                       << ", runoff = " << hs.runoff * inv_n
                                       << ", drainage = " << hs.drainage * inv_n
                                       << ", deficit = " << hs.deficit * inv_n
                                       << "; max column budget residual = " << hs.max_residual
                                       << " kg/m^2\n";
                    }
                }
                // The steps above took the precipitation rate of this step: a step that
                // follows without a new rate takes none.
                m_precip.mark_used(lev);

                {
                    amrex::Real sums[2] = {t_s_sum, q_s_sum};
                    ParallelDescriptor::ReduceRealSum(sums, 2);
                    t_s_sum = sums[0]; q_s_sum = sums[1];
                    ParallelDescriptor::ReduceRealMax(t_s_max_val);
                    ParallelDescriptor::ReduceRealMax(q_s_max_val);
                    ParallelDescriptor::ReduceLongSum(n_prog_columns);
                }

                // Compute mean values from sums
                if (n_prog_columns > 0) {
                    t_s_mean = t_s_sum / static_cast<amrex::Real>(n_prog_columns);
                    t_s_max = t_s_max_val;
                    q_s_mean = q_s_sum / static_cast<amrex::Real>(n_prog_columns);
                    q_s_max = q_s_max_val;
                } else {
                    t_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
                    t_s_max = std::numeric_limits<amrex::Real>::quiet_NaN();
                    q_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
                    q_s_max = std::numeric_limits<amrex::Real>::quiet_NaN();
                }
            } else {
                // The hydrology acts on TwoStream's own state, which an external provider
                // leaves unused: stop rather than silently drop the rain.
                if (rad_choice.seb_hydrology_enabled()) {
                    amrex::Abort("erf.radiation.seb_precipitation_source and "
                                 "seb_deep_prognostic_enable act on the two-stream force-restore "
                                 "state, but a land-surface model supplies the surface temperature "
                                 "here; turn them off with a land-surface model");
                }
                // An external provider owns the boundary; leave the unused
                // TwoStream state untouched and do not report it as active.
                t_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
                t_s_max = std::numeric_limits<amrex::Real>::quiet_NaN();
                q_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
                q_s_max = std::numeric_limits<amrex::Real>::quiet_NaN();
            }
        }
        // equivalent to a single-column value for spatially UNIFORM atmospheres
        // (as in the current SW_ClearSky_Analytical / LW_Isothermal RegTests).
        // Cloud layer and scattering tests are ALSO spatially uniform (identical
        // cloud/tau/scattering parameters applied to every column), so the
        // domain-averaged value still equals the true single-column flux there.
        // True horizontal heterogeneity (e.g., patchy clouds varying by column)
        // remains deferred to future work.
        if (on_nest) {
            // A nest reports no rows, as before its balance ran: its radiation is its
            // parent's, which that level reports.
            return;
        }
        if (do_sweep) {
            if (n_columns_total > 0) {
                const amrex::Real inv_n = 1.0 / static_cast<amrex::Real>(n_columns_total);
                SW_surface     = sw_surface_sum * inv_n;
                SW_TOA         = sw_toa_sum * inv_n;
                SW_up_TOA      = sw_up_toa_sum * inv_n;
                LW_net_surface = lw_net_sum * inv_n;
                LW_up_TOA      = lw_up_toa_sum * inv_n;
            }
            heating_rate_max = max_heating_global;
            m_flux_diag[lev] = FluxDiag{true, SW_surface, SW_TOA, SW_up_TOA,
                                        LW_net_surface, LW_up_TOA,
                                        heating_rate_max};
        } else {
            const FluxDiag& cached = m_flux_diag[lev];
            if (!cached.valid) {
                // No sweep has run on this level yet, so there is nothing to report. This
                // happens on the first step of a level built by interp_atmos_from_coarse:
                // ERF::advance_radiation interpolates that level's fields and returns
                // before the pre-dycore sweep, while this post-dycore call still arrives
                // from ERF::Advance. Emitting here would write a row of zeros that reads
                // exactly like a real zero-flux result. A nested patch already contributes
                // no rows for the same reason; this is the same rule for a level that
                // simply has not swept yet.
                return;
            }
            SW_surface       = cached.SW_surface;
            SW_TOA           = cached.SW_TOA;
            SW_up_TOA        = cached.SW_up_TOA;
            LW_net_surface   = cached.LW_net_surface;
            LW_up_TOA        = cached.LW_up_TOA;
            heating_rate_max = cached.heating_rate_max;
        }

        // Compute SEB residual mean from sum
        if (rad_choice.seb_diagnostic_enable && seb_active && n_seb_columns > 0) {
            seb_residual_mean = seb_residual_sum / static_cast<amrex::Real>(n_seb_columns);
        } else {
            // When feature is disabled, use NaN for backward compatibility
            seb_residual_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
            seb_residual_max = std::numeric_limits<amrex::Real>::quiet_NaN();
        }

    }

    // Logging output
    if (rad_choice.verbosity >= 1 && ParallelDescriptor::IOProcessor()) {
        Print() << "Radiation diagnostics at step " << nstep << ":\n"
                << "  SW TOA = " << SW_TOA << " W/m^2\n"
                << "  SW surface = " << SW_surface << " W/m^2\n"
                << "  SW up (TOA) = " << SW_up_TOA << " W/m^2\n"
                << "  LW net (surface) = " << LW_net_surface << " W/m^2\n"
                << "  LW up (TOA) = " << LW_up_TOA << " W/m^2\n"
                << "  Max heating rate = " << heating_rate_max << " K/s\n";
        if (rad_choice.seb_diagnostic_enable && std::isfinite(seb_residual_mean)) {
            Print() << "  SEB residual (mean) = " << seb_residual_mean << " W/m^2\n"
                    << "  SEB residual (max) = " << seb_residual_max << " W/m^2\n";
        }
        if (rad_choice.seb_prognostic_enable && std::isfinite(t_s_mean)) {
            Print() << "  Surface temperature (mean) = " << t_s_mean << " K\n"
                    << "  Surface temperature (max) = " << t_s_max << " K\n"
                    << "  Surface moisture (mean) = " << q_s_mean << " m^3/m^3\n"
                    << "  Surface moisture (max) = " << q_s_max << " m^3/m^3\n";
        }
    }

    rad_diag.append(nstep, time, call_site, SW_surface, SW_TOA,
                    SW_up_TOA, LW_net_surface, LW_up_TOA, heating_rate_max,
                    seb_residual_mean, seb_residual_max,
                    t_s_mean, t_s_max, q_s_mean, q_s_max);
}
