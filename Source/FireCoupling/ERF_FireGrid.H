#ifndef ERF_FIRE_GRID_H
#define ERF_FIRE_GRID_H

#include <ERF_SurfaceGrid.H>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

/**
 * @file ERF_FireGrid.H
 * @brief Fire grid data structure and construction
 *
 * Defines a 2D grid for fire simulation on the horizontal plane, refined by
 * factor C relative to one atmospheric AMR level (erf.fire.anchor_level, the
 * finest level by default). The fire grid covers that level's boxes, keeps their
 * x-y decomposition and their MPI owners, and its index space starts at zero at
 * the lower corner of the region they cover. It is the surface grid of the
 * surface-coupling layer (ERF_SurfaceGrid.H) under the fire coupling's name;
 * the functions below call that layer with the fire coupling's names.
 */

/// The fire coupling's names: erf.fire.<key>, "[FIRE]", "fire grid"
inline const SurfaceCouplingNames& fire_coupling_names ()
{
    static const SurfaceCouplingNames names{"fire", "Fire", "FIRE"};
    return names;
}

/**
 * @struct FireGrid
 * @brief 2D horizontal fire computational grid
 *
 * Represents a 2D slab (kmax=1) with dimensions C*nx × C*ny × 1, where C is the
 * refinement factor (erf.fire.grid_ratio) and (nx, ny) is the size of the
 * region the atmospheric level's boxes cover: the whole domain on level 0, the
 * refined region on a finer level. The members (ba, dm, geom, C, atm_lo, lev)
 * are those of SurfaceGrid.
 */
struct FireGrid : SurfaceGrid
{
};

/**
 * @brief Construct a refined 2D fire grid over one atmospheric level's boxes
 *
 * @param[in] ba_atm       BoxArray of the atmospheric level
 * @param[in] dm_atm       DistributionMapping of the atmospheric level
 * @param[in] geom_atm     Geometry of the atmospheric level
 * @param[in] C            Refinement factor (erf.fire.grid_ratio)
 *
 * @return FireGrid over the region the boxes cover; its lev is left at 0 for
 *         the caller to set. See create_surface_grid() for the algorithm.
 */
FireGrid create_fire_grid(const amrex::BoxArray& ba_atm,
                          const amrex::DistributionMapping& dm_atm,
                          const amrex::Geometry& geom_atm,
                          int C);

/**
 * @struct FireFinerLevel
 * @brief One atmospheric level above the fire grid's, for erf.fire.finest_level_coupling
 *
 * The state is the level's latest: the fire advances with its own level's step, before the finer
 * levels take theirs, so it is the state at the start of that step.
 */
struct FireFinerLevel
{
    int                    lev;        ///< AMR level
    int                    ratio;      ///< cells of this level per cell of the fire grid's level, in x and y
    const amrex::MultiFab* xvel;       ///< x-velocity on x-faces [m/s]
    const amrex::MultiFab* yvel;       ///< y-velocity on y-faces [m/s]
    const amrex::MultiFab* z_phys_cc;  ///< cell-center height [m]
    const amrex::MultiFab* z_phys_nd;  ///< nodal height [m]
    amrex::BoxArray        ba;         ///< the level's boxes
    amrex::Geometry        geom;       ///< the level's geometry
    bool                   ghosts_filled = false; ///< the ghost columns of xvel and yvel hold this time's wind
};

/// The atmospheric columns under each box of the fire grid, as k = 0 slabs: box n refines slab n
inline amrex::BoxArray fire_column_slabs (const FireGrid& fg)
{
    amrex::BoxArray ba = fg.ba;
    ba.coarsen(amrex::IntVect(fg.C, fg.C, 1));
    ba.shift(fg.atm_lo);
    return ba;
}

/**
 * The fire cells over the boxes of a finer level, paired with that level's columns and owners.
 * Cell (i, j) of fg is cell (i, j) + offset of the anchor fire grid, so a field moves between the
 * two with FabArray::shift and ParallelCopy. The anchor grid must be at least as fine as the level:
 * erf.fire.grid_ratio a multiple of the refinement ratio.
 */
struct FireGridOverFinerLevel
{
    FireGrid       fg;
    amrex::IntVect offset;
};

FireGridOverFinerLevel create_fire_grid_over_finer_level (const FireGrid& anchor,
                                                          const FireFinerLevel& level);

/**
 * Exchange the ghost cells of a fire-grid MultiFab and fill the ones outside a
 * non-periodic face of the domain by copying the nearest interior value
 * (surface_fill_boundary).
 *
 * FillBoundary alone leaves those cells untouched, so with an inflow-outflow
 * atmosphere (the fire grid inherits its periodicity) the gradient stencil of
 * the level set read whatever the allocator had left there. Whether that was
 * benign depended on the box layout: one box per rank happened to run, two
 * boxes on a rank blew the level set up at the inflow face within three steps.
 * Every fire-grid exchange goes through here.
 */
inline void fire_fill_boundary (amrex::MultiFab& mf, const amrex::Geometry& geom)
{
    surface_fill_boundary(mf, geom, fire_coupling_names());
}

/**
 * Copy a k = 0 atmospheric field onto the fire grid: every fire cell takes the
 * value of the atmospheric column it lies in, (i / C + atm_lo[0], j / C + atm_lo[1])
 * (surface_fill_from_atm_k0). Box n of the fire grid refines box n of the
 * atmospheric level and has the same owner, so one MFIter serves both MultiFabs.
 */
inline void fill_fire_from_atm_k0 (amrex::MultiFab& fire_mf, const amrex::MultiFab& atm_k0,
                                   const FireGrid& fg)
{
    surface_fill_from_atm_k0(fire_mf, atm_k0, fg, fire_coupling_names());
}

#endif
