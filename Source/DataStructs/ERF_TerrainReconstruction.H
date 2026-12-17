#ifndef ERF_TERRAIN_RECONSTRUCTION_H_
#define ERF_TERRAIN_RECONSTRUCTION_H_

#include <string>

#include <AMReX_Enum.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

/**
 * How the nodal terrain heights are built from the wrfinput / met_em heights, which sit
 * at cell centers in x and y (erf.terrain_reconstruction).
 *
 * Average sets each node to the mean of the cells around it; for wrfinput it does so at
 * every level and takes the file's vertical grid.  Exact and Lim4 reconstruct only the
 * surface and build ERF's own vertical grid above it.  Exact inverts the four-node
 * average, falling back to a regularized fit when that leaves the range of the data.
 * Lim4 is the fourth-order reconstruction from cell averages, clamped to the range of
 * the four cells around each node except at a smooth extremum.
 */
AMREX_ENUM(NodalTerrainReconstruction,
    Average, Exact, Lim4
);

/**
 * Read erf.terrain_reconstruction, and the older erf.avg_grid_faces_to_nodes, from \p pp
 * into \p terrain_reconstruction, which holds the default on entry.
 *
 * avg_grid_faces_to_nodes = true selects average.  avg_grid_faces_to_nodes = false keeps
 * terrain_reconstruction, or the default if it is not set.  The two keys contradict
 * each other when avg_grid_faces_to_nodes = true is set with terrain_reconstruction
 * exact or lim4, or avg_grid_faces_to_nodes = false with terrain_reconstruction average.
 *
 * \return an empty string, or the reason the two keys contradict each other, for the
 *         caller to abort with
 */
inline std::string
read_terrain_reconstruction (amrex::ParmParse const& pp,
                             NodalTerrainReconstruction& terrain_reconstruction)
{
    pp.query_enum_case_insensitive("terrain_reconstruction", terrain_reconstruction);

    if (!pp.contains("avg_grid_faces_to_nodes")) { return {}; }

    bool avg_grid_faces_to_nodes = false;
    pp.query("avg_grid_faces_to_nodes", avg_grid_faces_to_nodes);
    amrex::Print() << "WARNING: erf.avg_grid_faces_to_nodes is deprecated; use "
                   << "erf.terrain_reconstruction = average, exact or lim4" << std::endl;

    bool const tr_set = pp.contains("terrain_reconstruction");
    if (avg_grid_faces_to_nodes) {
        if (tr_set && terrain_reconstruction != NodalTerrainReconstruction::Average) {
            return "erf.avg_grid_faces_to_nodes = true contradicts "
                   "erf.terrain_reconstruction; set only erf.terrain_reconstruction";
        }
        terrain_reconstruction = NodalTerrainReconstruction::Average;
    } else if (terrain_reconstruction == NodalTerrainReconstruction::Average) {
        return "erf.avg_grid_faces_to_nodes = false contradicts "
               "erf.terrain_reconstruction = average; set only erf.terrain_reconstruction";
    } else if (!tr_set) {
        amrex::Print() << "WARNING: erf.avg_grid_faces_to_nodes = false now selects the "
                       << "default, erf.terrain_reconstruction = lim4; set it to exact "
                       << "for the previous behavior" << std::endl;
    }
    return {};
}

#endif
