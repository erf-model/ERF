#ifndef ERF_BNDRY_PLANE_INDEX_H
#define ERF_BNDRY_PLANE_INDEX_H

#include <cmath>

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IntVect.H>
#include <AMReX_REAL.H>

/**
 * The index along a boundary plane that fills the ghost cell at index i: inside the domain, i
 * itself; outside it, the periodic image when the direction is periodic, so that a ghost cell
 * beside the inflow face holds what the plane holds at the periodic image (as the interior cells
 * across the seam do); else the nearest cell of the plane. A plane holds the domain's cells only
 * along its face, so its ghost cells in the other directions come from here.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int bndry_plane_index (int i, int lo, int hi, bool periodic) noexcept
{
    if (i >= lo && i <= hi) { return i; }
    if (periodic) {
        const int n = hi - lo + 1;
        const int r = (i - lo) % n;
        return lo + ((r < 0) ? r + n : r);
    }
    return (i < lo) ? lo : hi;
}

/**
 * Where a fine index sits among the level-0 plane indices along one tangential direction:
 * the two plane indices to blend and the weight on the second.  The plane holds cell-centered
 * values in every direction (the writer averages the face velocities to cell centers), so a
 * cell-centered index and a nodal (face) index are both located by their positions relative
 * to the plane's cell centers.  At level 0 (ratio 1) a cell-centered index is the plane cell
 * itself with zero weight on its neighbor, and node j is the average of plane cells j - 1
 * and j, the two cells it separates.  Both indices are brought into the plane's extent, which
 * is the level-0 domain: along a periodic direction they take the periodic image, as the
 * interior cells across the seam do (bndry_plane_index); otherwise they are clamped.
 */
struct PlaneIndex { int lo; int hi; amrex::Real w; };

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
PlaneIndex plane_index (int i, int ratio, bool nodal, int plo, int phi, bool periodic) noexcept
{
    using amrex::Real;
    const Real x  = (nodal ? Real(i) : Real(i) + Real(0.5)) / Real(ratio) - Real(0.5);
    const int  i0 = static_cast<int>(std::floor(x));
    const Real w  = x - Real(i0);
    return { bndry_plane_index(i0  , plo, phi, periodic),
             bndry_plane_index(i0+1, plo, phi, periodic), w };
}

/**
 * Where a fine cell-centered index sits inside the level-0 plane cell that contains it, for a
 * reconstruction whose mean over the fine cells of a plane cell is the plane value: the plane
 * cell (mid), its two neighbors for a centered slope (lo, hi) and the offset eta of the fine
 * cell center from the plane cell center, in plane cells.  A value is then
 *     b(mid) + eta * (b(hi) - b(lo)) / 2
 * per tangential direction.  The offsets of the fine cells of one plane cell sum to zero, so
 * that mean is the plane value for any slope and any ratio, which the linear interpolation of
 * plane_index does not give (with ratio 2 its mean over a plane cell differs from the plane by
 * an eighth of the second difference).  The normal velocity on an inflow face uses it, so the
 * volume flux of a refined level through the face is the flux of the plane.  At level 0
 * (ratio 1) eta is zero and the value is the plane cell itself.  The three indices are brought
 * into the plane's extent as in plane_index (bndry_plane_index): along a periodic direction
 * they take the periodic image; otherwise they are clamped, which gives a one-sided slope in
 * the end cells and none beyond them, where fine ghost cells take the end cell of the plane.
 *
 * @param[in] i        fine cell-centered index along the direction
 * @param[in] ratio    refinement ratio between level 0 and the fine level along the direction
 * @param[in] plo      first index of the plane along the direction (level 0)
 * @param[in] phi      last index of the plane along the direction (level 0)
 * @param[in] periodic whether the direction is periodic
 */
struct PlaneCellSlope { int lo; int mid; int hi; amrex::Real eta; };

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
PlaneCellSlope plane_cell_slope (int i, int ratio, int plo, int phi, bool periodic) noexcept
{
    using amrex::Real;
    // the plane cell holding fine cell i (rounded toward negative infinity) and the position
    // of i inside it, 0 to ratio - 1
    const int  ic  = amrex::coarsen(i, ratio);
    const int  m   = i - ic * ratio;
    const Real eta = (Real(m) + Real(0.5)) / Real(ratio) - Real(0.5);
    return { bndry_plane_index(ic-1, plo, phi, periodic),
             bndry_plane_index(ic  , plo, phi, periodic),
             bndry_plane_index(ic+1, plo, phi, periodic), eta };
}

#endif
