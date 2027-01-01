#ifndef ERF_BNDRY_PLANE_INDEX_H
#define ERF_BNDRY_PLANE_INDEX_H

#include <cmath>

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IntVect.H>
#include <AMReX_Math.H>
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
 * cell (mid), its two neighbors for a slope (lo, hi) and the offset eta of the fine cell center
 * from the plane cell center, in plane cells.  A value is then b(mid) plus eta times a slope per
 * tangential direction (plane_cell_value).  The offsets of the fine cells of one plane cell sum
 * to zero, so
 * that mean is the plane value for any slope and any ratio, which the linear interpolation of
 * plane_index does not give (with ratio 2 its mean over a plane cell differs from the plane by
 * an eighth of the second difference).  The normal velocity on an inflow face uses it, so the
 * volume flux of a refined level through the face is the flux of the plane.  At level 0
 * (ratio 1) eta is zero and the value is the plane cell itself.  The three indices are brought
 * into the plane's extent as in plane_index (bndry_plane_index): along a periodic direction
 * they take the periodic image; otherwise they are clamped, which makes the end cells flat
 * (plane_cell_mc_slope) and fine ghost cells beyond them take the end cell of the plane.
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

/**
 * The monotonized-central (MC) slope of a plane cell along one direction, per plane cell:
 * the centered difference (b_hi - b_lo) / 2, limited to twice each one-sided difference, and
 * zero at a local extremum.  A clamped end (b_lo or b_hi the cell itself) has a zero one-sided
 * difference, so the end cells of a non-periodic direction are flat.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real plane_cell_mc_slope (amrex::Real b_lo, amrex::Real b_mid, amrex::Real b_hi) noexcept
{
    using amrex::Real;
    const Real dl = b_mid - b_lo;
    const Real dr = b_hi - b_mid;
    if (dl * dr <= Real(0.0)) { return Real(0.0); }
    const Real dc  = Real(0.5) * (dl + dr);
    const Real lim = Real(2.0) * amrex::min(amrex::Math::abs(dl), amrex::Math::abs(dr));
    return amrex::Math::copysign(amrex::min(amrex::Math::abs(dc), lim), dc);
}

/**
 * The value at a fine cell of a plane cell, reconstructed along the two directions of the face
 * from the plane cell's value b_mid and its neighbors (b_jlo, b_jhi along the first direction,
 * b_klo, b_khi along the second), at the offsets sj.eta, sk.eta of plane_cell_slope:
 *     b_mid + alpha (sj.eta s_j + sk.eta s_k)
 * with s_j, s_k the MC slopes (plane_cell_mc_slope).  Each limited slope stays within its own
 * direction's neighbors, but at a corner of the plane cell the two add up, so both are scaled by
 * one factor alpha <= 1 for the whole plane cell: the largest corner excursion,
 * eta_max_j |s_j| + eta_max_k |s_k| with eta_max = (r - 1) / (2 r), may not take the value past
 * the range of the plane cell and its four neighbors.  The factor is the same for every fine cell
 * of the plane cell and the offsets sum to zero, so the mean over its fine cells is still b_mid;
 * a linear field keeps alpha = 1 (its corner excursion is at most 3/4 of the larger difference)
 * and is reproduced, and no fine value lies outside the range of the plane values around it.
 *
 * @param[in] rj, rk refinement ratios between level 0 and the fine level along the two directions
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real plane_cell_value (amrex::Real b_mid,
                              amrex::Real b_jlo, amrex::Real b_jhi,
                              amrex::Real b_klo, amrex::Real b_khi,
                              const PlaneCellSlope& sj, const PlaneCellSlope& sk,
                              int rj, int rk) noexcept
{
    using amrex::Real;
    const Real s_j = plane_cell_mc_slope(b_jlo, b_mid, b_jhi);
    const Real s_k = plane_cell_mc_slope(b_klo, b_mid, b_khi);
    const Real eta_max_j = Real(rj - 1) / Real(2 * rj);
    const Real eta_max_k = Real(rk - 1) / Real(2 * rk);
    const Real excursion = eta_max_j * amrex::Math::abs(s_j) + eta_max_k * amrex::Math::abs(s_k);
    Real alpha = Real(1.0);
    if (excursion > Real(0.0)) {
        const Real b_max = amrex::max(b_mid, amrex::max(amrex::max(b_jlo, b_jhi), amrex::max(b_klo, b_khi)));
        const Real b_min = amrex::min(b_mid, amrex::min(amrex::min(b_jlo, b_jhi), amrex::min(b_klo, b_khi)));
        alpha = amrex::min(alpha, amrex::min(b_max - b_mid, b_mid - b_min) / excursion);
    }
    return b_mid + alpha * (sj.eta * s_j + sk.eta * s_k);
}

#endif
