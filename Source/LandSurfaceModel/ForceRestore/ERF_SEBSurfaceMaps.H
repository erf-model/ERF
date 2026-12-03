#ifndef ERF_SEB_SURFACE_MAPS_H_
#define ERF_SEB_SURFACE_MAPS_H_

#include <AMReX_INT.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

/**
 * @file ERF_SEBSurfaceMaps.H
 * @brief The ground's shortwave albedo and longwave emissivity of the two-stream sweep and
 * force-restore balance, column by column from the initial file, with
 * erf.radiation.seb_albedo_from_file and erf.radiation.seb_emissivity_from_file.
 *
 * Without the inputs every column holds the one value erf.radiation.surface_albedo_sw and
 * erf.radiation.surface_emissivity_lw. With one of them the two-stream model copies the
 * file's field over that value each time it fills its surface fields, on land and water
 * columns alike. The fields are not state of the model: ERF::seb_surface_maps hands them
 * in from the wrfinput holder (WRFSurfaceFields), which carries them through a regrid and
 * a restart.
 */

/**
 * @brief The maps of one level. A null pointer leaves the one domain value in place.
 *
 * Each field is on the level's 2D grids with one component. The holder has already left
 * out a field with a value that is not finite or lies outside [0, 1].
 */
struct SEBSurfaceMaps
{
    const amrex::MultiFab* albedo = nullptr;      //!< snow-free shortwave albedo of the ground [1]
    const amrex::MultiFab* emissivity = nullptr;  //!< longwave emissivity of the ground [1]
};

/**
 * @brief Copy @p map into @p field, on the valid columns and on the ghost columns both hold.
 *
 * @param[in,out] field the two-stream model's albedo or emissivity of one level
 * @param[in]     map   the file's field on the same grids
 * @param[in]     what  the name of the field, for the message when the grids differ
 */
void seb_apply_surface_map (amrex::MultiFab& field, const amrex::MultiFab& map, const char* what);

/** @brief The columns of a map on the boxes of this rank and the range of their values. */
struct SEBSurfaceMapRange
{
    amrex::Long n_columns = 0;  //!< valid columns
    amrex::Real v_min = 0;      //!< lowest value; meaningful when n_columns > 0
    amrex::Real v_max = 0;      //!< highest value; meaningful when n_columns > 0
};

/**
 * @brief Count the valid columns of @p map and find the range of its values, on this rank.
 * The caller reduces the result over the ranks (sum, min, max).
 */
[[nodiscard]] SEBSurfaceMapRange seb_surface_map_range (const amrex::MultiFab& map);

#endif
