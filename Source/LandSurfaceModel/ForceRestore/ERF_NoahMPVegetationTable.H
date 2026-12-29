#ifndef ERF_NOAHMP_VEGETATION_TABLE_H_
#define ERF_NOAHMP_VEGETATION_TABLE_H_

/**
 * @file ERF_NoahMPVegetationTable.H
 * @brief Noah-MP's canopy-resistance parameters (Jarvis and Ball-Berry), roughness length, canopy height, wind absorption and monthly leaf and stem
 * area index by land-use category, for the two-stream surface energy balance (erf.radiation.seb_vegetation_type).
 *
 * The 20 categories of the modified IGBP MODIS land-use dataset and their values in
 * &noahmp_modis_parameters of Submodules/Noah-MP/parameters/NoahmpTable.TBL -- the table
 * Noah-MP itself reads -- copied here so the balance can use them in builds without
 * Noah-MP. The CTest NoahMPSoilTable_MatchesSubmodule (Tests/check_noahmp_soil_table.py)
 * fails if the two drift apart.
 */

#include <AMReX_REAL.H>

#include <cstdio>
#include <string>

#include <ERF_EpochTime.H>

/** One land-use category's parameters, named as in NoahmpTable.TBL. */
struct NoahMPVegetationParams
{
    amrex::Real rs_min;   ///< RS     minimum stomatal resistance [s/m]
    amrex::Real rgl;      ///< RGL    radiation stress parameter [W/m^2]
    amrex::Real hs;       ///< HS     vapor pressure deficit parameter [1/(kg/kg)]
    amrex::Real t_opt;    ///< TOPT   optimum transpiration air temperature [K]
    amrex::Real rs_max;   ///< RSMAX  maximum stomatal resistance [s/m]
    amrex::Real z0;       ///< Z0MVT  momentum roughness length of the vegetation [m]
    amrex::Real vcmax25;  ///< VCMX25 maximum rate of carboxylation at 25 C [umol CO2/m^2/s]
    amrex::Real slope;    ///< MP     slope of the conductance-photosynthesis relationship [1]
    amrex::Real t_min;    ///< TMIN   minimum temperature for photosynthesis [K]
    amrex::Real lai[12];  ///< LAI_JAN ... LAI_DEC  monthly leaf area index [m^2/m^2]
    amrex::Real height;   ///< HVT    height of the canopy top [m]
    amrex::Real wind_absorption; ///< CWPVT  canopy wind absorption parameter [1/m]
    amrex::Real sai[12];  ///< SAI_JAN ... SAI_DEC  monthly stem area index [m^2/m^2]
};

/**
 * @name Ball-Berry parameters with one value for every vegetated MODIS category
 * (erf.radiation.seb_stomatal_resistance = ball_berry, ERF_BallBerry.H), and the gas
 * fractions, all of NoahmpTable.TBL. All those categories are C3 (C3PSN = 1).
 * @{
 */
inline constexpr amrex::Real noahmp_co2_mm_const = amrex::Real(30.0);           ///< KC25   CO2 Michaelis-Menten constant at 25 C [Pa]
inline constexpr amrex::Real noahmp_co2_mm_q10 = amrex::Real(2.1);              ///< AKC    its change for 10 C
inline constexpr amrex::Real noahmp_o2_mm_const = amrex::Real(3.0e4);           ///< KO25   O2 Michaelis-Menten constant at 25 C [Pa]
inline constexpr amrex::Real noahmp_o2_mm_q10 = amrex::Real(1.2);               ///< AKO    its change for 10 C
inline constexpr amrex::Real noahmp_carboxylation_q10 = amrex::Real(2.4);       ///< AVCMX  change of VCMX25 for 10 C
inline constexpr amrex::Real noahmp_leaf_conductance_min = amrex::Real(2.0e3);  ///< BP     minimum leaf conductance [umol/m^2/s]
inline constexpr amrex::Real noahmp_quantum_efficiency = amrex::Real(0.06);     ///< QE25   quantum efficiency [umol CO2/umol photon]
inline constexpr amrex::Real noahmp_foliage_nitrogen_max = amrex::Real(1.5);    ///< FOLNMX foliage nitrogen at which it no longer limits [%]
inline constexpr amrex::Real noahmp_co2_fraction = amrex::Real(395.0e-06);      ///< CO2    partial pressure over that of the air
inline constexpr amrex::Real noahmp_o2_fraction = amrex::Real(0.209);           ///< O2     partial pressure over that of the air
/** Foliage nitrogen [%]: not in the table, set in Noah-MP's driver (BiochemVarInTransferMod). */
inline constexpr amrex::Real noahmp_foliage_nitrogen = amrex::Real(1.0);
/** @} */

/** Number of MODIS land-use categories; categories are numbered from 1, as in Noah-MP. */
inline constexpr int noahmp_num_vegetation_categories = 20;

/**
 * @brief The parameters of MODIS land-use category @p category (1-20), as Noah-MP reads them.
 * @return nullptr for a category outside 1-20
 */
[[nodiscard]] inline const NoahMPVegetationParams*
noahmp_vegetation_params (int category) noexcept
{
    // {RS, RGL, HS, TOPT, RSMAX, Z0MVT, VCMX25, MP, TMIN, {LAI_JAN, ..., LAI_DEC}, HVT, CWPVT, {SAI_JAN, ..., SAI_DEC}}
    static constexpr NoahMPVegetationParams table[noahmp_num_vegetation_categories] = {
        {amrex::Real(125.0), amrex::Real(30.0), amrex::Real(47.35), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(1.09), amrex::Real(50.0), amrex::Real(6.0), amrex::Real(265.0),  //  1 Evergreen Needleleaf Forest
         {amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0), amrex::Real(4.0)},
         amrex::Real(20.00), amrex::Real(0.18),
         {amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.6), amrex::Real(0.6), amrex::Real(0.7), amrex::Real(0.6), amrex::Real(0.5)}},
        {amrex::Real(150.0), amrex::Real(30.0), amrex::Real(41.69), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(1.10), amrex::Real(60.0), amrex::Real(9.0), amrex::Real(273.0),  //  2 Evergreen Broadleaf Forest
         {amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5), amrex::Real(4.5)},
         amrex::Real(20.00), amrex::Real(0.67),
         {amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5), amrex::Real(0.5)}},
        {amrex::Real(150.0), amrex::Real(30.0), amrex::Real(47.35), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.85), amrex::Real(60.0), amrex::Real(6.0), amrex::Real(268.0),  //  3 Deciduous Needleleaf Forest
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.6), amrex::Real(1.2), amrex::Real(2.0), amrex::Real(2.6), amrex::Real(1.7), amrex::Real(1.0), amrex::Real(0.5), amrex::Real(0.2), amrex::Real(0.0)},
         amrex::Real(18.00), amrex::Real(0.18),
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.7), amrex::Real(1.3), amrex::Real(1.2), amrex::Real(1.0), amrex::Real(0.8), amrex::Real(0.6), amrex::Real(0.5)}},
        {amrex::Real(100.0), amrex::Real(30.0), amrex::Real(54.53), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.80), amrex::Real(60.0), amrex::Real(9.0), amrex::Real(273.0),  //  4 Deciduous Broadleaf Forest
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.3), amrex::Real(1.2), amrex::Real(3.0), amrex::Real(4.7), amrex::Real(4.5), amrex::Real(3.4), amrex::Real(1.2), amrex::Real(0.3), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(16.00), amrex::Real(0.67),
         {amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.9), amrex::Real(1.2), amrex::Real(1.6), amrex::Real(1.4), amrex::Real(0.6), amrex::Real(0.4)}},
        {amrex::Real(125.0), amrex::Real(30.0), amrex::Real(51.93), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.80), amrex::Real(55.0), amrex::Real(9.0), amrex::Real(268.0),  //  5 Mixed Forests
         {amrex::Real(2.0), amrex::Real(2.0), amrex::Real(2.2), amrex::Real(2.6), amrex::Real(3.5), amrex::Real(4.3), amrex::Real(4.3), amrex::Real(3.7), amrex::Real(2.6), amrex::Real(2.2), amrex::Real(2.0), amrex::Real(2.0)},
         amrex::Real(16.00), amrex::Real(0.29),
         {amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.7), amrex::Real(0.8), amrex::Real(1.0), amrex::Real(1.0), amrex::Real(0.5), amrex::Real(0.4)}},
        {amrex::Real(300.0), amrex::Real(100.0), amrex::Real(42.00), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.20), amrex::Real(40.0), amrex::Real(9.0), amrex::Real(273.0),  //  6 Closed Shrublands
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.3), amrex::Real(0.9), amrex::Real(2.2), amrex::Real(3.5), amrex::Real(3.5), amrex::Real(2.5), amrex::Real(0.9), amrex::Real(0.3), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(1.10), amrex::Real(1.00),
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.6), amrex::Real(0.9), amrex::Real(1.2), amrex::Real(0.9), amrex::Real(0.4), amrex::Real(0.3)}},
        {amrex::Real(170.0), amrex::Real(100.0), amrex::Real(39.18), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.06), amrex::Real(40.0), amrex::Real(9.0), amrex::Real(273.0),  //  7 Open Shrublands
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.2), amrex::Real(0.6), amrex::Real(1.5), amrex::Real(2.3), amrex::Real(2.3), amrex::Real(1.7), amrex::Real(0.6), amrex::Real(0.2), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(1.10), amrex::Real(2.00),
         {amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.4), amrex::Real(0.6), amrex::Real(0.8), amrex::Real(0.7), amrex::Real(0.3), amrex::Real(0.2)}},
        {amrex::Real(300.0), amrex::Real(100.0), amrex::Real(42.00), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.60), amrex::Real(40.0), amrex::Real(9.0), amrex::Real(273.0),  //  8 Woody Savannas
         {amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.4), amrex::Real(1.0), amrex::Real(2.4), amrex::Real(4.1), amrex::Real(4.1), amrex::Real(2.7), amrex::Real(1.0), amrex::Real(0.4), amrex::Real(0.2), amrex::Real(0.2)},
         amrex::Real(13.00), amrex::Real(1.30),
         {amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.7), amrex::Real(1.2), amrex::Real(1.4), amrex::Real(1.1), amrex::Real(0.5), amrex::Real(0.4)}},
        {amrex::Real(70.0), amrex::Real(65.0), amrex::Real(54.53), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.50), amrex::Real(40.0), amrex::Real(9.0), amrex::Real(273.0),  //  9 Savannas
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.5), amrex::Real(0.8), amrex::Real(1.8), amrex::Real(3.6), amrex::Real(3.8), amrex::Real(2.1), amrex::Real(0.9), amrex::Real(0.5), amrex::Real(0.3), amrex::Real(0.3)},
         amrex::Real(10.00), amrex::Real(1.00),
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(0.8), amrex::Real(1.2), amrex::Real(1.3), amrex::Real(0.7), amrex::Real(0.4), amrex::Real(0.4)}},
        {amrex::Real(40.0), amrex::Real(100.0), amrex::Real(36.35), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.12), amrex::Real(40.0), amrex::Real(9.0), amrex::Real(273.0),  // 10 Grasslands
         {amrex::Real(0.4), amrex::Real(0.5), amrex::Real(0.6), amrex::Real(0.7), amrex::Real(1.2), amrex::Real(3.0), amrex::Real(3.5), amrex::Real(1.5), amrex::Real(0.7), amrex::Real(0.6), amrex::Real(0.5), amrex::Real(0.4)},
         amrex::Real(1.00), amrex::Real(5.00),
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(0.8), amrex::Real(1.3), amrex::Real(1.1), amrex::Real(0.4), amrex::Real(0.4), amrex::Real(0.4)}},
        {amrex::Real(70.0), amrex::Real(65.0), amrex::Real(55.97), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.30), amrex::Real(50.0), amrex::Real(9.0), amrex::Real(268.0),  // 11 Permanent wetlands
         {amrex::Real(0.2), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.5), amrex::Real(1.5), amrex::Real(2.9), amrex::Real(3.5), amrex::Real(2.7), amrex::Real(1.2), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.2)},
         amrex::Real(5.00), amrex::Real(1.17),
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(0.6), amrex::Real(0.9), amrex::Real(0.9), amrex::Real(0.6), amrex::Real(0.4), amrex::Real(0.3)}},
        {amrex::Real(40.0), amrex::Real(100.0), amrex::Real(36.25), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.15), amrex::Real(80.0), amrex::Real(9.0), amrex::Real(273.0),  // 12 Croplands
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(1.0), amrex::Real(2.0), amrex::Real(3.0), amrex::Real(3.0), amrex::Real(1.5), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(2.00), amrex::Real(1.67),
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(0.5), amrex::Real(0.4), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3)}},
        {amrex::Real(200.0), amrex::Real(999.0), amrex::Real(999.0), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(1.00), amrex::Real(0.0), amrex::Real(9.0), amrex::Real(0.0),  // 13 Urban and Built-Up
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(15.00), amrex::Real(1.67),
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)}},
        {amrex::Real(40.0), amrex::Real(100.0), amrex::Real(36.25), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.14), amrex::Real(60.0), amrex::Real(9.0), amrex::Real(273.0),  // 14 cropland/natural vegetation mosaic
         {amrex::Real(0.2), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(1.1), amrex::Real(2.5), amrex::Real(3.2), amrex::Real(2.2), amrex::Real(1.1), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.2)},
         amrex::Real(1.50), amrex::Real(1.67),
         {amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.4), amrex::Real(0.6), amrex::Real(0.9), amrex::Real(0.7), amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.3)}},
        {amrex::Real(999.0), amrex::Real(999.0), amrex::Real(999.0), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.00), amrex::Real(0.0), amrex::Real(9.0), amrex::Real(0.0),  // 15 Snow and Ice
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(0.00), amrex::Real(0.18),
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)}},
        {amrex::Real(999.0), amrex::Real(999.0), amrex::Real(999.0), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.00), amrex::Real(0.0), amrex::Real(9.0), amrex::Real(0.0),  // 16 Barren or Sparsely Vegetated
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(0.00), amrex::Real(0.18),
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)}},
        {amrex::Real(100.0), amrex::Real(30.0), amrex::Real(51.75), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.00), amrex::Real(0.0), amrex::Real(9.0), amrex::Real(0.0),  // 17 Water
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(0.00), amrex::Real(0.18),
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)}},
        {amrex::Real(150.0), amrex::Real(100.0), amrex::Real(42.00), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.30), amrex::Real(50.0), amrex::Real(9.0), amrex::Real(268.0),  // 18 Wooded Tundra
         {amrex::Real(1.0), amrex::Real(1.0), amrex::Real(1.1), amrex::Real(1.3), amrex::Real(1.7), amrex::Real(2.1), amrex::Real(2.1), amrex::Real(1.8), amrex::Real(1.3), amrex::Real(1.1), amrex::Real(1.0), amrex::Real(1.0)},
         amrex::Real(4.00), amrex::Real(0.67),
         {amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.2), amrex::Real(0.4), amrex::Real(0.6), amrex::Real(0.8), amrex::Real(0.7), amrex::Real(0.3), amrex::Real(0.2)}},
        {amrex::Real(150.0), amrex::Real(100.0), amrex::Real(42.00), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.20), amrex::Real(50.0), amrex::Real(9.0), amrex::Real(268.0),  // 19 Mixed Tundra
         {amrex::Real(0.6), amrex::Real(0.6), amrex::Real(0.7), amrex::Real(0.8), amrex::Real(1.2), amrex::Real(1.8), amrex::Real(1.8), amrex::Real(1.3), amrex::Real(0.8), amrex::Real(0.7), amrex::Real(0.6), amrex::Real(0.6)},
         amrex::Real(2.00), amrex::Real(1.00),
         {amrex::Real(0.1), amrex::Real(0.1), amrex::Real(0.1), amrex::Real(0.1), amrex::Real(0.1), amrex::Real(0.2), amrex::Real(0.4), amrex::Real(0.6), amrex::Real(0.7), amrex::Real(0.5), amrex::Real(0.3), amrex::Real(0.2)}},
        {amrex::Real(200.0), amrex::Real(100.0), amrex::Real(42.00), amrex::Real(298.0), amrex::Real(5000.0), amrex::Real(0.03), amrex::Real(50.0), amrex::Real(9.0), amrex::Real(268.0),  // 20 Barren Tundra
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)},
         amrex::Real(0.50), amrex::Real(0.18),
         {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)}},
    };
    if (category < 1 || category > noahmp_num_vegetation_categories) { return nullptr; }
    return &table[category - 1];
}

/**
 * @brief Whether category @p params has vegetation: a leaf area index above zero in some
 * month of the table. Noah-MP treats a surface whose leaf and stem area are zero as bare
 * ground. In the MODIS table the categories with LAI 0 all year (13 urban, 15 snow and ice,
 * 16 barren, 17 water, 20 barren tundra) also have stem area (SAI) 0 all year, so the LAI
 * alone decides. Z0MVT is not the test: urban (13) and barren tundra (20) have Z0MVT > 0.
 */
[[nodiscard]] inline bool
noahmp_has_vegetation (const NoahMPVegetationParams& params) noexcept
{
    for (const amrex::Real lai : params.lai) {
        if (lai > amrex::Real(0.0)) { return true; }
    }
    return false;
}

/**
 * @brief One of the table's @p monthly series on day of year @p day, interpolated between the
 * monthly values as Noah-MP does for its table-LAI options (PhenologyMainMod): month
 * index 12 * day / days_in_year, linear between the two nearest months, wrapping December
 * to January. In the southern hemisphere Noah-MP shifts the day by half a year first;
 * pass @p southern = true for that.
 */
[[nodiscard]] inline amrex::Real
noahmp_monthly_index (const amrex::Real (&monthly)[12], amrex::Real day,
                      amrex::Real days_in_year, bool southern) noexcept
{
    amrex::Real d = day;
    if (southern) {
        d = d + amrex::Real(0.5) * days_in_year;
        while (d >= days_in_year) { d -= days_in_year; }
    }
    const amrex::Real month = amrex::Real(12.0) * d / days_in_year;
    // Noah-MP: IntpMonth1 = MonthCurrent + 0.5 (an integer, so truncated),
    // IntpMonth2 = IntpMonth1 + 1, weight of month 1 = (IntpMonth1 + 0.5) - MonthCurrent.
    int m1 = static_cast<int>(month + amrex::Real(0.5));
    int m2 = m1 + 1;
    const amrex::Real w1 = (static_cast<amrex::Real>(m1) + amrex::Real(0.5)) - month;
    const amrex::Real w2 = amrex::Real(1.0) - w1;
    if (m1 < 1)  { m1 = 12; }
    if (m2 > 12) { m2 = 1; }
    return w1 * monthly[m1 - 1] + w2 * monthly[m2 - 1];
}

/** @brief Leaf area index of @p params on day of year @p day (noahmp_monthly_index). */
[[nodiscard]] inline amrex::Real
noahmp_leaf_area_index (const NoahMPVegetationParams& params, amrex::Real day,
                        amrex::Real days_in_year, bool southern) noexcept
{
    return noahmp_monthly_index(params.lai, day, days_in_year, southern);
}

/** @brief Stem area index of @p params on day of year @p day (noahmp_monthly_index). */
[[nodiscard]] inline amrex::Real
noahmp_stem_area_index (const NoahMPVegetationParams& params, amrex::Real day,
                        amrex::Real days_in_year, bool southern) noexcept
{
    return noahmp_monthly_index(params.sai, day, days_in_year, southern);
}

/**
 * @brief The day of the year, as Noah-MP counts it, of a date "YYYY-MM-DD[ HH:MM[:SS]]"
 * (ERF's start_datetime).
 *
 * The day is Noah-MP's DayJulianInYear, which PhenologyMainMod takes as
 * 0 <= day < days_in_year. It is 0 at 00:00 on 1 January, and the time of day is added
 * as a fraction. @p days_in_year is 365 or 366.
 *
 * @return false when the date cannot be read, the month is outside 1-12, the day is
 * outside the month, or the time is outside 00:00:00-23:59:60.
 */
[[nodiscard]] inline bool
noahmp_day_of_year (const std::string& datetime, amrex::Real& day,
                    amrex::Real& days_in_year)
{
    int year = 0, month = 0, mday = 0, hour = 0, minute = 0;
    double second = 0.0;
    const int n = std::sscanf(datetime.c_str(), "%d-%d-%d %d:%d:%lf",
                              &year, &month, &mday, &hour, &minute, &second);
    if (n < 3 || month < 1 || month > 12) { return false; }
    if (n < 4) { hour = 0; }
    if (n < 5) { minute = 0; }
    if (n < 6) { second = 0.0; }
    const bool leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    const int month_days[12] = {31, leap ? 29 : 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    if (mday < 1 || mday > month_days[month - 1] || hour < 0 || hour > 23 ||
        minute < 0 || minute > 59 || second < 0.0 || second > 60.0) {
        return false;
    }
    int whole = mday - 1;
    for (int m = 0; m < month - 1; ++m) { whole += month_days[m]; }
    day = static_cast<amrex::Real>(whole) +
          static_cast<amrex::Real>((hour * 3600.0 + minute * 60.0 + second) / 86400.0);
    days_in_year = leap ? amrex::Real(366) : amrex::Real(365);
    return true;
}

/**
 * @brief Leaf area index of @p params at the UTC epoch time @p epoch_time (seconds since
 * 1970-01-01 00:00): the date written as start_datetime is ("YYYY-MM-DD HH:MM:SS", whole
 * seconds), its day of the year (noahmp_day_of_year) and the interpolated monthly value
 * (noahmp_leaf_area_index). At the run's start time this is the start-date value the
 * inputs take (erf.radiation.seb_leaf_area_index), bit for bit.
 *
 * @param[out] lai  the leaf area index; unchanged on failure
 * @param[out] date the date read
 * @return false when the date cannot be read
 */
[[nodiscard]] inline bool
noahmp_leaf_area_index_at (const NoahMPVegetationParams& params, double epoch_time,
                           bool southern, amrex::Real& lai, std::string& date)
{
    date = getTimestamp(epoch_time, "%Y-%m-%d %H:%M:%S", false);
    amrex::Real day = 0.0, days_in_year = 0.0;
    if (!noahmp_day_of_year(date, day, days_in_year)) { return false; }
    lai = noahmp_leaf_area_index(params, day, days_in_year, southern);
    return true;
}

/** @brief The stem area index at the same kind of date (see noahmp_leaf_area_index_at). */
[[nodiscard]] inline bool
noahmp_stem_area_index_at (const NoahMPVegetationParams& params, double epoch_time,
                           bool southern, amrex::Real& sai, std::string& date)
{
    date = getTimestamp(epoch_time, "%Y-%m-%d %H:%M:%S", false);
    amrex::Real day = 0.0, days_in_year = 0.0;
    if (!noahmp_day_of_year(date, day, days_in_year)) { return false; }
    sai = noahmp_stem_area_index(params, day, days_in_year, southern);
    return true;
}

#endif
