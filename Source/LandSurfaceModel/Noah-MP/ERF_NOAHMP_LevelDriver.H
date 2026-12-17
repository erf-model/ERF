#ifndef ERF_NOAHMP_LEVEL_DRIVER_H_
#define ERF_NOAHMP_LEVEL_DRIVER_H_

#include <cstddef>
#include <vector>

/**
 * @brief Whether Noah-MP at AMR level lev runs the land model on a setup file of its own.
 *
 * Level 0 always does. A finer level does if it has a land setup file of its own; it
 * otherwise takes its land state from level 0 (NOAHMP::interp_from_lev0). Which file counts:
 *
 * - a run initialized from WRF or metgrid files: erf.nc_init_file_<lev>, which also
 *   supplies the level's atmosphere. ERF_SETUP_FILE_0<lev+1> in namelist.erf alone does
 *   not, so such runs behave as they always have;
 * - any other run (input_sounding, a custom problem), which has no such file:
 *   ERF_SETUP_FILE_0<lev+1> in namelist.erf.
 *
 * @param lev                    AMR level
 * @param has_init_file          erf.nc_init_file_<lev> is given
 * @param idealized_init         the run is not initialized from WRF or metgrid files
 * @param namelist_names_setup   namelist.erf names ERF_SETUP_FILE_0<lev+1>
 */
[[nodiscard]] inline bool
noahmp_level_runs_driver (int lev, bool has_init_file, bool idealized_init,
                          bool namelist_names_setup) noexcept
{
    if (lev == 0 || has_init_file) { return true; }
    return idealized_init && namelist_names_setup;
}

/**
 * Whether two sibling nests start together, within the 1 s resolution of the
 * WRF Times strings their start times are read from.
 */
[[nodiscard]] inline constexpr bool
noahmp_same_start_time (double start_a, double start_b) noexcept
{
    return (start_a > start_b ? start_a - start_b : start_b - start_a) < 0.5;
}

/**
 * Whether a Noah-MP driver whose level was made at time_origin is due to run.
 *
 * ERF supplies elapsed time from level 0, while ITIMESTEP is counted from the
 * WRF timestamp of the file that created this level. The first call uses
 * ITIMESTEP = 1.
 */
[[nodiscard]] inline bool
noahmp_land_step_due (double elapsed_time, double time_origin, int itimestep,
                      double land_timestep) noexcept
{
    const double noah_time = static_cast<double>(itimestep - 1) * land_timestep;
    return elapsed_time - time_origin >= noah_time;
}

/** Inclusive 2D cell-index footprint of one WRF nest in global level-lev index space. */
struct NoahmpNestFootprint {
    int lo_x = 0;
    int lo_y = 0;
    int hi_x = -1;
    int hi_y = -1;

    [[nodiscard]] bool contains (int bx_lo_x, int bx_lo_y, int bx_hi_x, int bx_hi_y) const noexcept
    {
        return (bx_lo_x >= lo_x && bx_hi_x <= hi_x &&
                bx_lo_y >= lo_y && bx_hi_y <= hi_y);
    }

    [[nodiscard]] bool overlaps (const NoahmpNestFootprint& other) const noexcept
    {
        return (lo_x <= other.hi_x && other.lo_x <= hi_x &&
                lo_y <= other.hi_y && other.lo_y <= hi_y);
    }
};

/** Return true if any pair of sibling nest footprints on the same level overlap. */
[[nodiscard]] inline bool
noahmp_nests_overlap (const std::vector<NoahmpNestFootprint>& nests) noexcept
{
    for (std::size_t i = 0; i < nests.size(); ++i) {
        for (std::size_t j = i + 1; j < nests.size(); ++j) {
            if (nests[i].overlaps(nests[j])) { return true; }
        }
    }
    return false;
}

/**
 * Match a 2D AMReX box to the unique sibling nest footprint that completely contains it.
 *
 * Returns the 0-based nest index on a unique match, -1 if no nest contains the box
 * (outside all nests or spanning across disjoint nests), or -2 if more than one nest
 * contains the box (overlapping footprints).
 */
[[nodiscard]] inline int
noahmp_match_box_to_nest (const std::vector<NoahmpNestFootprint>& nests,
                          int bx_lo_x, int bx_lo_y, int bx_hi_x, int bx_hi_y) noexcept
{
    int match = -1;
    for (std::size_t i = 0; i < nests.size(); ++i) {
        if (nests[i].contains(bx_lo_x, bx_lo_y, bx_hi_x, bx_hi_y)) {
            if (match >= 0) { return -2; }
            match = static_cast<int>(i);
        }
    }
    return match;
}

#endif
