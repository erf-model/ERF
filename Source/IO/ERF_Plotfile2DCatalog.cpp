/**
 * \file ERF_Plotfile2DCatalog.cpp
 */
#include "ERF_Plotfile2DCatalog.H"

#include <deque>
#include <string>

namespace plotfile2d
{

// This catalog is the source of truth for built-in 2D plotfile names and
// metadata. Its order defines the canonical component order used for user
// selection. Keep this order synchronized with the fill blocks in
// ERF_Plotfile2D.cpp until those fill blocks move to dedicated diagnostic
// modules.
// The catalog is metadata only. It must not become a home for diagnostic
// science.

namespace
{

const amrex::Vector<DiagnosticDescriptor>& catalog_storage ()
{
    static const amrex::Vector<DiagnosticDescriptor> catalog{
        {DiagnosticID::ZSurf,         "z_surf",       "Surface elevation",                               "m",         DiagnosticCategory::Geometry,       MissingPolicy::AlwaysAvailable},
        {DiagnosticID::BuildingHeights, "building_heights", "Resolved immersed-building height above local ground", "m", DiagnosticCategory::Geometry, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandMask,       "landmask",     "Land-sea mask",                                   "1",         DiagnosticCategory::Geometry,       MissingPolicy::AlwaysAvailable},
        {DiagnosticID::MapFac,         "mapfac",       "Map factor at mass points",                       "1",         DiagnosticCategory::Geometry,       MissingPolicy::AlwaysAvailable},
        {DiagnosticID::LatM,           "lat_m",        "Latitude at unstaggered mass points",             "deg",       DiagnosticCategory::Geometry,       MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::LonM,           "lon_m",        "Longitude at unstaggered mass points",            "deg",       DiagnosticCategory::Geometry,       MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::UStar,          "u_star",       "Friction velocity from the surface layer",        "m/s",       DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::WStar,          "w_star",       "Convective velocity scale from the surface layer","m/s",       DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::TStar,          "t_star",       "Temperature scale from the surface layer",        "K",         DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::QStar,          "q_star",       "Humidity scale from the surface layer",           "kg/kg",     DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::Olen,           "Olen",         "Obukhov length from the surface layer",          "m",         DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::Pblh,           "pblh",         "Planetary boundary layer height from the active PBL diagnostic provider", "m",         DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::TSurf,          "t_surf",       "Surface potential temperature from the surface layer", "K",         DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::QSurf,          "q_surf",       "Surface humidity from the surface layer",         "kg/kg",     DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::Z0,             "z0",           "Roughness height from the surface layer",         "m",         DiagnosticCategory::SurfaceLayer,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::U10m,           "u_10m",        "Grid-relative x wind 10 m above the local surface, from the surface-layer profile", "m/s", DiagnosticCategory::SurfaceLayer, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::V10m,           "v_10m",        "Grid-relative y wind 10 m above the local surface, from the surface-layer profile", "m/s", DiagnosticCategory::SurfaceLayer, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::UEast10m,       "u_east_10m",   "Eastward wind 10 m above the local surface, from the surface-layer profile", "m/s", DiagnosticCategory::SurfaceLayer, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::VNorth10m,      "v_north_10m",  "Northward wind 10 m above the local surface, from the surface-layer profile", "m/s", DiagnosticCategory::SurfaceLayer, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::OLR,            "OLR",          "Outgoing longwave radiation at the model top",    "W/m^2",     DiagnosticCategory::Radiation,       MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::TopographicShadow, "topographic_shadow", "Direct sunlight blocked by terrain or by a midpoint sun below the cutoff when averaged cosine exceeds it (1 blocked, 0 otherwise)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::BuildingShadow, "building_shadow", "Direct sunlight blocked by resolved immersed buildings or by a midpoint sun below the cutoff when averaged cosine exceeds it (1 blocked, 0 otherwise)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::TerrainDirectFactor, "terrain_direct_factor", "Terrain-shadow and slope correction factor for direct shortwave", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::BuildingDirectFactor, "building_direct_factor", "Immersed-building correction factor for direct shortwave", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SurfaceDirectFactor, "surface_direct_factor", "Combined terrain/slope and immersed-building correction factor for direct shortwave delivered to the land model or the force-restore ground", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::TerrainIncidence, "terrain_incidence", "Nonnegative cosine of sunlight incidence on terrain", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::UnshadedSwFluxDn, "unshaded_sw_flux_dn", "Surface downwelling shortwave before terrain/slope or immersed-building correction", "W/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::TerrainSwFluxDn, "terrain_sw_flux_dn", "Surface downwelling shortwave after terrain-shadow and slope correction only", "W/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::BuildingSwFluxDn, "building_sw_flux_dn", "Surface downwelling shortwave after immersed-building correction only", "W/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SurfaceSwFluxDn, "surface_sw_flux_dn", "Surface downwelling shortwave after combined terrain/slope and immersed-building correction, delivered to the land model or the force-restore ground", "W/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebTsfc,        "seb_t_sfc",    "Prognostic surface temperature from the two-stream simplified surface energy balance", "K",         DiagnosticCategory::Radiation,       MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebQsfc,        "seb_q_sfc",    "Surface moisture of the two-stream surface energy balance: the soil water content (m3/m3) with seb_prognostic_enable, a land model's 2 m mixing ratio (kg/kg) with one", "1",     DiagnosticCategory::Radiation,       MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebHfx,         "seb_hfx",      "Sensible heat flux in the two-stream simplified surface energy balance", "W/m^2",     DiagnosticCategory::Radiation,       MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebLh,          "seb_lh",       "Latent heat flux in the two-stream simplified surface energy balance", "W/m^2",     DiagnosticCategory::Radiation,       MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebGroundHeatFlux, "seb_ground_heat_flux", "Heat the surface energy balance passed to the ground at its last update, positive into the ground: the heat the force-restore update conducted into the deep soil, C_s (2 pi / tau) (T_s - T_deep) (with erf.radiation.seb_heat_capacity_from_soil_water, C_s is the column's from its soil water, seb_surface_heat_capacity of the plotfile one step earlier; with erf.radiation.seb_snow_ageing_enable, the heat capacity of the surface with its snow), added to the balance's ground heat flux term; -999 before the level's first update (not checkpointed), on water columns, building footprints and levels where the balance does not run", "W/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSurfaceHeatCapacity, "seb_surface_heat_capacity", "Surface heat capacity the two-stream force-restore balance takes in its next step, per column: with erf.radiation.seb_heat_capacity_from_soil_water that of each column's soil at its current deep water q_deep, otherwise the one value erf.radiation.seb_surface_heat_capacity (without the snow layer's heat capacity); -999 on water columns and building footprints, where the balance does not run", "J/m^2/K", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebMoistureC1, "seb_moisture_c1", "Coefficient C1 of the surface soil-water equation of the two-stream force-restore balance at each column's current surface water q_s: with erf.radiation.seb_moisture_c1_from_soil that of the column's soil (Noilhan and Planton 1989, Eq. 19; the balance integrates it over each step), otherwise 1; -999 on water columns and building footprints, where the balance does not run", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebGroundEvaporationShare, "seb_ground_evaporation_share", "Share of the latent heat in the surface layer's last flux that comes from the soil, bare or (with erf.radiation.seb_soil_under_canopy) under the canopy, the part C1 of erf.radiation.seb_moisture_c1_from_soil takes from the surface layer (the canopy's transpiration does not enter it): 1 without a canopy; may lie outside [0, 1] (below 0 where the soil takes up vapor while the canopy transpires, above 1 where it takes up more than the net dew); -999 on water columns and building footprints, before the level's first step (it is not part of the checkpoint), and unless erf.radiation.seb_surface_layer_uses_moisture and one of erf.radiation.seb_moisture_c1_from_soil and erf.radiation.seb_soil_under_canopy are set. With erf.radiation.seb_snow_direct_sublimation the snow's own vapor flux is part of the flux the share is taken of, so the share is below 1 on snow-covered bare soil", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebLeafAreaIndex, "seb_leaf_area_index", "Leaf area index the two-stream force-restore balance takes, per column: erf.radiation.seb_leaf_area_index (with erf.radiation.seb_leaf_area_index_follows_date its table value at the level's current time, the value its next step takes) on vegetated land columns, 0 on columns without vegetation, -999 on water columns and building footprints; -999 everywhere without erf.radiation.seb_vegetation_type", "m^2/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSwNet,       "seb_sw_net",   "Net shortwave absorbed by the two-stream simplified surface energy balance at its last update after the dycore", "W/m^2",     DiagnosticCategory::Radiation,       MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::IbsebGroundShadow, "ibseb_ground_shadow", "Shadow of the immersed-boundary buildings on the ground for the two-stream surface energy balance on the sweep's shortwave: 1 shaded, 0 sunlit", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebLwNet,       "seb_lw_net",   "Net longwave absorbed by the two-stream simplified surface energy balance at its last update after the dycore", "W/m^2",     DiagnosticCategory::Radiation,       MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::IbsebGroundWallView, "ibseb_ground_wall_view", "Share of the ground's view of the sky taken by the walls of the immersed-boundary buildings (erf.ibseb.ground_sky_view)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebTDeep, "seb_t_deep", "Deep soil temperature of the two-stream force-restore balance (evolves with erf.radiation.seb_deep_prognostic_enable; per column with erf.radiation.seb_init_t_deep_from_file)", "K", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebQDeep, "seb_q_deep", "Mean water content of the soil column of the two-stream force-restore balance (evolves with erf.radiation.seb_deep_prognostic_enable; per column with erf.radiation.seb_init_soil_moisture_from_file)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebAlbedo, "seb_albedo", "Shortwave albedo of the ground as the two-stream surface energy balance holds it: erf.radiation.surface_albedo_sw, or the wrfinput map with erf.radiation.seb_albedo_from_file; after the first sweep with the soil water of erf.radiation.seb_albedo_saturated and the snow of erf.radiation.seb_snow_enable; with erf.radiation.seb_albedo_sun_angle that for diffuse light (seb_albedo_dir is that for the direct beam)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebAlbedoDir, "seb_albedo_dir", "Shortwave albedo of the ground for the direct beam with erf.radiation.seb_albedo_sun_angle: seb_albedo without its snow times 2.14 / (1 + 1.48 mu), at most 1, for a sun of zenith cosine mu > 0, with the snow of erf.radiation.seb_snow_enable blended onto it; seb_albedo on water, on a building footprint, without sun and until the first radiation call after a start, restart or regrid", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebEmissivity, "seb_emissivity", "Longwave emissivity of the ground as the two-stream surface energy balance holds it: erf.radiation.surface_emissivity_lw, or the wrfinput map with erf.radiation.seb_emissivity_from_file", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebRainRate, "seb_rain_rate", "Rain rate at the two-stream force-restore soil over the last step (erf.radiation.seb_precipitation_source; not checkpointed, so zero at a restart step)", "kg/m^2/s", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebRainTotal, "seb_rain_total", "Rain the two-stream force-restore hydrology has taken in since the start; with erf.radiation.seb_canopy_interception the rain above the leaves", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebRunoffTotal, "seb_runoff_total", "Water above the porosity that has run off the two-stream force-restore soil since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebDrainageTotal, "seb_drainage_total", "Gravitational drainage out of the bottom of the two-stream force-restore soil column since the start (erf.radiation.seb_drainage_enable)", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebDeficitTotal, "seb_deficit_total", "Evaporation the two-stream force-restore soil column could not supply since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSnowSwe, "seb_snow_swe", "Snow water equivalent on the two-stream force-restore surface (erf.radiation.seb_snow_enable)", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSnowfallTotal, "seb_snowfall_total", "Frozen precipitation the two-stream force-restore snow layer has taken in since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSnowSublimationTotal, "seb_snow_sublimation_total", "Snow sublimated from the two-stream force-restore snow layer since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSnowMeltTotal, "seb_snow_melt_total", "Snow melted on the two-stream force-restore surface since the start (the melt water goes to the soil as rain)", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSnowDensity, "seb_snow_density", "Density of the snow on the two-stream force-restore surface (erf.radiation.seb_snow_ageing_enable); that of new snow in a column without snow, on a building footprint and on water", "kg/m^3", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSnowAlbedo, "seb_snow_albedo", "Albedo of the snow on the two-stream force-restore surface (erf.radiation.seb_snow_ageing_enable); that of new snow in a column without snow, on a building footprint and on water. The albedo of the column with its snow cover is seb_albedo", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilIceSfc, "seb_soil_ice_sfc", "Ice content of the surface layer of the two-stream force-restore soil, as liquid water equivalent (erf.radiation.seb_soil_freezing_enable)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilIceDeep, "seb_soil_ice_deep", "Ice content of the layer below the surface layer of the two-stream force-restore soil, as liquid water equivalent (erf.radiation.seb_soil_freezing_enable)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilFreezeSfcTotal, "seb_soil_freeze_sfc_total", "Water frozen in the surface layer of the two-stream force-restore soil since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilMeltSfcTotal, "seb_soil_melt_sfc_total", "Ice melted in the surface layer of the two-stream force-restore soil since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilFreezeDeepTotal, "seb_soil_freeze_deep_total", "Water frozen in the layer below the surface layer of the two-stream force-restore soil since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilMeltDeepTotal, "seb_soil_melt_deep_total", "Ice melted in the layer below the surface layer of the two-stream force-restore soil since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebCanopyWater, "seb_canopy_water", "Water on the leaves of the two-stream force-restore surface, per unit of ground (erf.radiation.seb_canopy_interception)", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebWetLeafFraction, "seb_wet_leaf_fraction", "Fraction of the leaves under a film of water, as last handed to the surface layer: that of the water one step earlier, 0 in a plotfile written at a restart, -1 in a column without a canopy or leaf area, on water and on a building footprint (erf.radiation.seb_canopy_interception)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebCanopyInterceptedTotal, "seb_canopy_intercepted_total", "Rain that fell on the leaves of the two-stream force-restore surface since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebCanopyDewTotal, "seb_canopy_dew_total", "Dew the leaves of the two-stream force-restore surface took since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebCanopyEvaporationTotal, "seb_canopy_evaporation_total", "Water evaporated from the leaves of the two-stream force-restore surface since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebCanopyDripTotal, "seb_canopy_drip_total", "Water that dripped from the leaves of the two-stream force-restore surface to the soil since the start", "kg/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilFactor, "seb_soil_factor", "Soil-water factor of the two-stream surface energy balance's surface moisture, clamp((q_s - wilting point) / (field capacity - wilting point), 0, 1), as last handed to the surface layer (erf.radiation.seb_surface_layer_uses_moisture; the soil of erf.radiation.seb_soil_type, or of each column with erf.radiation.seb_soil_type_from_file)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebVegFraction, "seb_veg_fraction", "Vegetated fraction of the two-stream surface energy balance's surface moisture: erf.radiation.seb_vegetation_fraction, 0 without erf.radiation.seb_vegetation_type and on the columns whose land use has no vegetation with erf.radiation.seb_vegetation_type_from_file. With erf.radiation.seb_snow_canopy_masking and erf.radiation.seb_snow_direct_sublimation the evaporation uses the apparent fraction of the snow-free part; this output stays the snow-free value", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebCanopyResistance, "seb_canopy_resistance", "Canopy resistance to transpiration of the two-stream surface energy balance without its vapor-deficit factor, as last handed to the surface layer, or with erf.radiation.seb_stomatal_resistance = ball_berry the whole resistance as the surface layer last formed it, at the humidity of the air at the reference height or with erf.radiation.seb_soil_under_canopy of the canopy air (1e6 without vegetation, and on water with ball_berry)", "s/m", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSoilResistance, "seb_soil_resistance", "Bare-soil resistance to evaporation of the two-stream surface energy balance (Noah-MP's Sakaguchi-Zeng form), as last handed to the surface layer (1e6 without erf.radiation.seb_soil_type)", "s/m", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebGroundRh, "seb_ground_rh", "Relative humidity of the bare soil's pore air in the two-stream surface energy balance, as last handed to the surface layer (1 without erf.radiation.seb_soil_type)", "1", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebCanopyHs, "seb_canopy_hs", "Vapor-deficit parameter HS of the canopy resistance of the two-stream surface energy balance, as last handed to the surface layer (0 without vegetation or with erf.radiation.seb_stomatal_resistance = ball_berry); its factor takes the humidity of the air at the reference height, or with erf.radiation.seb_soil_under_canopy of the canopy air", "1/(kg/kg)", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebSwDown, "seb_sw_down", "Shortwave reaching the ground at the last RRTMGP call, which the force-restore ground holds between calls (erf.radiation_model = RRTMGP with erf.radiation.seb_enable)", "W/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SebLwDown, "seb_lw_down", "Longwave reaching the ground at the last RRTMGP call, which the force-restore ground holds between calls (erf.radiation_model = RRTMGP with erf.radiation.seb_enable)", "W/m^2", DiagnosticCategory::Radiation, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SensFlux,       "sens_flux",    "Surface sensible heat flux",                      "kg K m^-2 s^-1", DiagnosticCategory::SurfaceFlux, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LatenFlux,      "laten_flux",   "Surface moisture flux (legacy output name)",      "kg m^-2 s^-1", DiagnosticCategory::SurfaceFlux,    MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SurfPres,       "surf_pres",    "Surface pressure, at the ground",                 "Pa",        DiagnosticCategory::SurfaceState,   MissingPolicy::AlwaysAvailable},
        {DiagnosticID::SeaLevelPressure, "sea_level_pressure", "Sea-level pressure from the NMC/NGM reduction with Shuell correction", "Pa", DiagnosticCategory::SurfaceState, MissingPolicy::AlwaysAvailable},
        {DiagnosticID::PrecipTotalAccum,   "precip_total_accum",   "Accumulated surface precipitation, liquid-water equivalent", "kg/m^2", DiagnosticCategory::Precipitation, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::PrecipRainAccum,    "precip_rain_accum",    "Accumulated surface rain precipitation, liquid-water equivalent", "kg/m^2", DiagnosticCategory::Precipitation, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::PrecipSnowAccum,    "precip_snow_accum",    "Accumulated surface snow precipitation, liquid-water equivalent", "kg/m^2", DiagnosticCategory::Precipitation, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::PrecipGraupelAccum, "precip_graupel_accum", "Accumulated surface graupel precipitation, liquid-water equivalent", "kg/m^2", DiagnosticCategory::Precipitation, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::PrecipHailAccum,    "precip_hail_accum",    "Accumulated surface hail precipitation, liquid-water equivalent", "kg/m^2", DiagnosticCategory::Precipitation, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::PrecipFrozenAccum,  "precip_frozen_accum",  "Accumulated frozen surface precipitation, liquid-water equivalent", "kg/m^2", DiagnosticCategory::Precipitation, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::IntegratedQv,   "integrated_qv","Column-integrated water vapor",                   "kg/m^2",    DiagnosticCategory::ColumnIntegral, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::IntegratedQc,   "integrated_qc","Column-integrated cloud liquid water",            "kg/m^2",    DiagnosticCategory::ColumnIntegral, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::IntegratedQi,   "integrated_qi","Column-integrated cloud ice",                     "kg/m^2",    DiagnosticCategory::ColumnIntegral, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::IntegratedQr,   "integrated_qr","Column-integrated rain water",                    "kg/m^2",    DiagnosticCategory::ColumnIntegral, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::IntegratedQs,   "integrated_qs","Column-integrated snow",                          "kg/m^2",    DiagnosticCategory::ColumnIntegral, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::IntegratedQg,   "integrated_qg","Column-integrated graupel",                       "kg/m^2",    DiagnosticCategory::ColumnIntegral, MissingPolicy::FillZeroWhenUnavailable},
        {DiagnosticID::CloudOpticalDepthSW, "cloud_optical_depth_sw",
         "Estimated per-level shortwave hydrometeor extinction optical depth (including rain, snow, and graupel; may be partial-column)",
         "1", DiagnosticCategory::Radiation,
         MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::CloudAlbedoEst, "cloud_albedo_est",
         "Per-level hydrometeor-only reflectance proxy (including rain, snow, and graupel; excludes surface, gas, and aerosol contributions; may be partial-column)",
         "1", DiagnosticCategory::Radiation,
         MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::SurfaceDiagnosticSource,
                                         "surface_diagnostic_source",
                                                        "Surface diagnostic source code",
                                                        "1",         DiagnosticCategory::SurfaceLayer,    MissingPolicy::AlwaysAvailable},
        {DiagnosticID::SensibleHeatFlux,"sensible_heat_flux","Surface sensible heat flux",                  "W m^-2",    DiagnosticCategory::SurfaceFlux,     MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LatentHeatFlux,  "latent_heat_flux","Surface latent heat flux",                    "W m^-2",    DiagnosticCategory::SurfaceFlux,     MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::ShocUStar,      "shoc_u_star",  "Native SHOC friction velocity diagnostic",        "m/s",       DiagnosticCategory::PBL,             MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::ShocOlen,       "shoc_Olen",    "Native SHOC Obukhov length diagnostic",            "m",         DiagnosticCategory::PBL,             MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::ShocWthvSfc,    "shoc_wthv_sfc","Native SHOC surface virtual potential temperature flux", "K m s^-1", DiagnosticCategory::PBL,             MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::ZInvThetal,     "z_inv_thetal", "Inversion height AGL from maximum vertical gradient of liquid-ice potential temperature", "m", DiagnosticCategory::PBL, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::PblhTke,        "pblh_tke",     "Boundary-layer height AGL where turbulent kinetic energy drops below threshold", "m", DiagnosticCategory::PBL, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::CloudTopHeight, "cloud_top_height", "Highest cell-center height AGL where cloud condensate mixing ratio meets threshold", "m", DiagnosticCategory::PBL, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::CloudBaseHeight,"cloud_base_height", "Lowest cell-center height AGL where cloud condensate mixing ratio meets threshold", "m", DiagnosticCategory::PBL, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceTsfC, "t_sfc", "Noah-MP radiative surface temperature", "K", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceEmissivity, "sfc_emis", "Surface bulk emissivity", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceAlbDirVis, "sfc_alb_dir_vis", "Direct visible surface albedo", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceAlbDirNir, "sfc_alb_dir_nir", "Direct near-infrared surface albedo", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceAlbDifVis, "sfc_alb_dif_vis", "Diffuse visible surface albedo", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceAlbDifNir, "sfc_alb_dif_nir", "Diffuse near-infrared surface albedo", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceCosZenith, "cos_zenith_angle", "Cosine of the solar zenith angle supplied to Noah-MP", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSwFluxDn, "sw_flux_dn", "Downwelling shortwave flux supplied to Noah-MP", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSwFluxDnDirVis, "sw_flux_dn_dir_vis", "Direct visible downwelling shortwave flux", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSwFluxDnDirNir, "sw_flux_dn_dir_nir", "Direct near-infrared downwelling shortwave flux", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSwFluxDnDifVis, "sw_flux_dn_dif_vis", "Diffuse visible downwelling shortwave flux", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSwFluxDnDifNir, "sw_flux_dn_dif_nir", "Diffuse near-infrared downwelling shortwave flux", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceLwFluxDn, "lw_flux_dn", "Downwelling longwave flux supplied to Noah-MP", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceGrdflx, "grdflx", "Ground or snow heat flux", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceFira, "fira", "Total net longwave flux, positive toward the atmosphere", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSav, "sav", "Solar radiation absorbed by vegetation", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSag, "sag", "Solar radiation absorbed by the ground", "W m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceAlbedo, "albedo", "Broadband surface albedo", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSfcrunoff, "sfcrunoff", "Accumulated surface runoff", "m", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceUdrunoff, "udrunoff", "Accumulated subsurface runoff", "m", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSnow, "snow", "Noah-MP snow water equivalent", "kg m^-2", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::LandSurfaceSnowh, "snowh", "Noah-MP physical snow depth", "m", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::NoahmpTemperature2mVegetated, "noahmp_temperature_2m_vegetated", "Noah-MP 2-m temperature over the vegetated fraction", "K", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::NoahmpTemperature2mBare, "noahmp_temperature_2m_bare", "Noah-MP 2-m temperature over the bare fraction", "K", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::NoahmpWaterVaporMixingRatio2mVegetated, "noahmp_water_vapor_mixing_ratio_2m_vegetated", "Noah-MP 2-m water-vapor mixing ratio over the vegetated fraction", "kg kg^-1 dry air", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::NoahmpWaterVaporMixingRatio2mBare, "noahmp_water_vapor_mixing_ratio_2m_bare", "Noah-MP 2-m water-vapor mixing ratio over the bare fraction", "kg kg^-1 dry air", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::NoahmpVegetationFraction, "noahmp_vegetation_fraction", "Noah-MP vegetation fraction", "1", DiagnosticCategory::LandSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::Temperature2m, "temperature_2m", "Physical air temperature 2 m above the local surface", "K", DiagnosticCategory::NearSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::WaterVaporMixingRatio2m, "water_vapor_mixing_ratio_2m", "Water-vapor mixing ratio 2 m above the local surface per unit dry-air mass", "kg kg^-1 dry air", DiagnosticCategory::NearSurface, MissingPolicy::FillMinus999WhenUnavailable},
        {DiagnosticID::NearSurfaceDiagnosticSource, "near_surface_diagnostic_source", "Source code for the unified near-surface diagnostic bundle", "1", DiagnosticCategory::NearSurface, MissingPolicy::AlwaysAvailable},
    };

    return catalog;
}

struct DynamicDescriptorStorage
{
    std::string name;
    std::string long_name;
    std::string units;
    DiagnosticDescriptor descriptor;
};

std::deque<DynamicDescriptorStorage>& dynamic_storage ()
{
    static std::deque<DynamicDescriptorStorage> storage;
    return storage;
}

const DiagnosticDescriptor* ensure_dynamic_soil_descriptor (const std::string& name)
{
    for (const auto& item : dynamic_storage()) {
        if (item.name == name) {
            return &item.descriptor;
        }
    }

    const auto underscore = name.find('_');
    if (underscore == std::string::npos) {
        return nullptr;
    }

    const std::string group = name.substr(0, underscore);
    const int layer = std::stoi(name.substr(underscore + 1));
    const char* units = (group == "tslb") ? "K" : "m^3 m^-3";
    const char* meaning = (group == "smois") ? "Volumetric total soil moisture"
                         : (group == "sh2o") ? "Volumetric liquid soil water"
                                             : "Soil temperature";
    dynamic_storage().emplace_back();
    auto& item = dynamic_storage().back();
    item.name = name;
    item.long_name = std::string(meaning) + " in layer " + std::to_string(layer);
    item.units = units;
    const int group_id = (group == "smois") ? 0 : (group == "sh2o") ? 1 : 2;
    const int dynamic_id = static_cast<int>(DiagnosticID::DynamicSoilBase) +
                           group_id * 10000 + layer;
    item.descriptor = {static_cast<DiagnosticID>(dynamic_id), item.name.c_str(),
                       item.long_name.c_str(), item.units.c_str(),
                       DiagnosticCategory::LandSurface,
                       MissingPolicy::FillMinus999WhenUnavailable};
    return &item.descriptor;
}

} // namespace

const amrex::Vector<DiagnosticDescriptor>&
diagnostic_catalog ()
{
    return catalog_storage();
}

amrex::Vector<std::string>
diagnostic_names ()
{
    amrex::Vector<std::string> names;
    names.reserve(diagnostic_catalog().size());

    for (const auto& descriptor : diagnostic_catalog()) {
        names.push_back(descriptor.name);
    }

    return names;
}

const DiagnosticDescriptor*
find_diagnostic (const std::string& name)
{
    for (const auto& descriptor : diagnostic_catalog()) {
        if (name == descriptor.name) {
            return &descriptor;
        }
    }

    return nullptr;
}

amrex::Vector<std::string>
dynamic_soil_diagnostic_names (int nsoil)
{
    amrex::Vector<std::string> names;
    if (nsoil < 1) {
        return names;
    }
    names.reserve(3*nsoil);
    for (const char* group : {"smois", "sh2o", "tslb"}) {
        for (int layer = 1; layer <= nsoil; ++layer) {
            const std::string name = std::string(group) + "_" + std::to_string(layer);
            ensure_dynamic_soil_descriptor(name);
            names.push_back(name);
        }
    }
    return names;
}

amrex::Vector<std::string>
dynamic_soil_diagnostic_names (const amrex::Vector<std::string>& active_lsm_names)
{
    amrex::Vector<std::string> names;
    for (const auto& name : active_lsm_names) {
        if (is_dynamic_soil_diagnostic_name(name)) {
            ensure_dynamic_soil_descriptor(name);
            names.push_back(name);
        }
    }
    return names;
}

const DiagnosticDescriptor*
find_dynamic_soil_diagnostic (const std::string& name)
{
    if (!is_dynamic_soil_diagnostic_name(name)) {
        return nullptr;
    }
    return ensure_dynamic_soil_descriptor(name);
}

bool
is_dynamic_soil_diagnostic_name (const std::string& name)
{
    const auto underscore = name.find('_');
    if (underscore == std::string::npos) {
        return false;
    }
    const std::string group = name.substr(0, underscore);
    if (group != "smois" && group != "sh2o" && group != "tslb") {
        return false;
    }
    try {
        std::size_t parsed = 0;
        const int layer = std::stoi(name.substr(underscore + 1), &parsed);
        return parsed == name.size() - underscore - 1 && layer > 0;
    } catch (...) {
        return false;
    }
}

} // namespace plotfile2d
