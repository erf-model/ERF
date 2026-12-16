#ifndef ERF_SD_MAC_INTERPOLATE_H_
#define ERF_SD_MAC_INTERPOLATE_H_

#include <string>

#include <AMReX_Algorithm.H>
#include <AMReX_Array.H>
#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>
#include <AMReX_TracerParticle_mod_K.H>

#include "ERF_IndexDefines.H"
#include "ERF_NumericalConstants.H"

/*! \brief Velocity interpolation scheme for super-droplet MAC advection.
 *
 *  Note: linear, lagrange_3node_noslip, and lagrange_3node_onesided differ only in the
 *  wall-adjacent cell next to an impermeable wall, whereas divfree_consistent switches
 *  velocity interpolation across the entire domain to quadratic cardinal B-splines along
 *  each component's normal direction (with linear hat weights in the two transverse
 *  directions in the interior) and guarantees exact pointwise nabla . v_interp = 0 only
 *  on uniform Cartesian grids.
 */
enum class SDWallNormalInterp : int {
    linear = 0,              /*!< 2-node MAC linear V(eta) = (1 - eta)*u_0 + eta*u_1 (default) */
    lagrange_3node_noslip,   /*!< 3-node Lagrange across no-slip/surface_layer wall: V(eta) = (1 - eta^2)*u_0 + eta^2*u_1 */
    lagrange_3node_onesided, /*!< 3-node one-sided Lagrange on {0, dx, 2 dx} */
    divfree_consistent       /*!< Global 3D divergence-consistent Meyer-Jenny quadratic B-spline / wall polynomial */
};

/*! \brief Near-wall tangential velocity interpolation scheme in the wall half-cell eta in [0, 1/2]
 *  adjacent to NoSlipWall or surface_layer boundaries.
 */
enum class SDWallTangentialInterp : int {
    ext_dir = 0,             /*!< Use MultiFab ghost cell with linear weights (default) */
    foextrap,                /*!< Zero normal gradient (v_t = u_0; stationary walls only) */
    reflect_odd,             /*!< Linear profile to wall velocity: v_t = (1 - 2*eta)*u_wall + 2*eta*u_0 */
    divfree_noslip           /*!< Cell-average-preserving quadratic to wall velocity: v_t = (1 - phi_0)*u_wall + phi_0*u_0 */
};

/*! \brief Time integrator for super-droplet trajectory advection (evaluated on the frozen
 *  velocity field at t^n).
 */
enum class SDAdvectionIntegrator : int {
    forward_euler = 0,       /*!< 1-stage Forward Euler (default) */
    rk2                      /*!< 2-stage explicit midpoint on frozen t^n velocity field */
};

namespace SDAdvection {

inline const char* wallNormalInterpName (SDWallNormalInterp m) noexcept
{
    switch (m) {
    case SDWallNormalInterp::linear:                  return "linear";
    case SDWallNormalInterp::lagrange_3node_noslip:   return "lagrange_3node_noslip";
    case SDWallNormalInterp::lagrange_3node_onesided: return "lagrange_3node_onesided";
    case SDWallNormalInterp::divfree_consistent:      return "divfree_consistent";
    }
    return "unknown";
}

inline const char* wallTangentialInterpName (SDWallTangentialInterp m) noexcept
{
    switch (m) {
    case SDWallTangentialInterp::ext_dir:        return "ext_dir";
    case SDWallTangentialInterp::foextrap:       return "foextrap";
    case SDWallTangentialInterp::reflect_odd:    return "reflect_odd";
    case SDWallTangentialInterp::divfree_noslip: return "divfree_noslip";
    }
    return "unknown";
}

inline const char* advectionIntegratorName (SDAdvectionIntegrator m) noexcept
{
    switch (m) {
    case SDAdvectionIntegrator::forward_euler: return "forward_euler";
    case SDAdvectionIntegrator::rk2:           return "rk2";
    }
    return "unknown";
}

inline bool parseWallNormalInterp (const std::string& s, SDWallNormalInterp& out) noexcept
{
    if (s == "linear") {
        out = SDWallNormalInterp::linear;
        return true;
    }
    if (s == "lagrange_3node_noslip") {
        out = SDWallNormalInterp::lagrange_3node_noslip;
        return true;
    }
    if (s == "lagrange_3node_onesided") {
        out = SDWallNormalInterp::lagrange_3node_onesided;
        return true;
    }
    if (s == "divfree_consistent") {
        out = SDWallNormalInterp::divfree_consistent;
        return true;
    }
    return false;
}

inline bool parseWallTangentialInterp (const std::string& s, SDWallTangentialInterp& out) noexcept
{
    if (s == "ext_dir") {
        out = SDWallTangentialInterp::ext_dir;
        return true;
    }
    if (s == "foextrap") {
        out = SDWallTangentialInterp::foextrap;
        return true;
    }
    if (s == "reflect_odd") {
        out = SDWallTangentialInterp::reflect_odd;
        return true;
    }
    if (s == "divfree_noslip") {
        out = SDWallTangentialInterp::divfree_noslip;
        return true;
    }
    return false;
}

inline bool parseAdvectionIntegrator (const std::string& s, SDAdvectionIntegrator& out) noexcept
{
    if (s == "forward_euler" || s == "euler") {
        out = SDAdvectionIntegrator::forward_euler;
        return true;
    }
    if (s == "rk2" || s == "midpoint") {
        out = SDAdvectionIntegrator::rk2;
        return true;
    }
    return false;
}

/*! \brief Validate compatibility of wall_normal_interp and wall_tangential_interp.
 *
 *  When wall_normal_interp == divfree_consistent, exact 3D divergence preservation
 *  requires the tangential wall half-cell weight phi_0(eta) to preserve the cell
 *  mean (integral_0^{1/2} phi_0(eta) d_eta = 1/2), satisfied by divfree_noslip and
 *  foextrap.  If tangential_explicit is false, default tang_interp to divfree_noslip.
 */
inline bool resolveAndValidateWallInterp (SDWallNormalInterp norm_interp,
                                          SDWallTangentialInterp& tang_interp,
                                          bool tangential_explicit,
                                          std::string& err_msg)
{
    if (norm_interp == SDWallNormalInterp::divfree_consistent) {
        if (!tangential_explicit) {
            tang_interp = SDWallTangentialInterp::divfree_noslip;
        } else if (tang_interp != SDWallTangentialInterp::divfree_noslip &&
                   tang_interp != SDWallTangentialInterp::foextrap) {
            err_msg = "wall_normal_interp = divfree_consistent requires a cell-average-preserving "
                      "wall_tangential_interp (divfree_noslip or foextrap); got '" +
                      std::string(wallTangentialInterpName(tang_interp)) + "'";
            return false;
        }
    }
    return true;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool isImpermeableWallBC (ERF_BC bc) noexcept
{
    return (bc == ERF_BC::no_slip_wall ||
            bc == ERF_BC::slip_wall    ||
            bc == ERF_BC::surface_layer ||
            bc == ERF_BC::symmetry);
}

/*! \brief Boundaries where tangential velocity has a physical wall/surface condition
 *  (stationary or moving NoSlipWall, or stationary surface_layer).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool isNoSlipOrSurfaceLayerBC (ERF_BC bc) noexcept
{
    return (bc == ERF_BC::no_slip_wall ||
            bc == ERF_BC::surface_layer);
}

/*! \brief Whether the MAC tangential velocity ghost cell stores the physical wall velocity
 *  (true on NoSlipWall via ERFBCType::ext_dir; false on surface_layer where ERFBCType::hoextrap
 *  stores 2*u_0 - u_1 and the surface itself is stationary).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool macGhostStoresWallVelocity (ERF_BC bc) noexcept
{
    return (bc == ERF_BC::no_slip_wall);
}

/*! \brief Compute 2-point tangential interpolation weights along axis b != a.
 *
 *  Returns base cell index jb and weights w0, w1 on cells jb and jb+1.
 *  On NoSlipWall, the MAC ghost cell holds the prescribed wall velocity u_wall
 *  (0 when stationary, or <face>.velocity / terrain velocity when moving), so
 *  weights (1 - phi, phi) interpolate smoothly to u_wall at eta = 0 while
 *  reducing to phi * u_0 when u_wall = 0.  On surface_layer, the MAC ghost cell
 *  holds hoextrap (2*u_0 - u_1) while the physical surface is stationary (u_wall = 0),
 *  so the ghost weight is zeroed in foextrap, reflect_odd, and divfree_noslip.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void tangentialWeights1D (amrex::Real xi,
                          int dom_lo,
                          int dom_hi,
                          bool is_per,
                          ERF_BC bc_lo,
                          ERF_BC bc_hi,
                          SDWallTangentialInterp tang_mode,
                          bool divfree_mode,
                          int& jb,
                          amrex::Real& w0,
                          amrex::Real& w1) noexcept
{
    const amrex::Real lj = xi - amrex::Real(0.5);
    jb = static_cast<int>(amrex::Math::floor(lj));
    const amrex::Real sy = lj - static_cast<amrex::Real>(jb);

    // Low wall half-cell: xi in [dom_lo, dom_lo + 1/2], so jb == dom_lo - 1 and eta = xi - dom_lo in [0, 1/2]
    if (!is_per && jb == dom_lo - 1 && isImpermeableWallBC(bc_lo)) {
        const amrex::Real eta = amrex::Clamp(xi - static_cast<amrex::Real>(dom_lo),
                                             amrex::Real(0.0), amrex::Real(0.5));
        if (isNoSlipOrSurfaceLayerBC(bc_lo)) {
            const bool use_ghost_wall_vel = macGhostStoresWallVelocity(bc_lo);
            if (tang_mode == SDWallTangentialInterp::foextrap) {
                w0 = amrex::Real(0.0);
                w1 = amrex::Real(1.0);
                return;
            } else if (tang_mode == SDWallTangentialInterp::reflect_odd) {
                const amrex::Real phi = amrex::Real(2.0) * eta;
                w0 = use_ghost_wall_vel ? (amrex::Real(1.0) - phi) : amrex::Real(0.0);
                w1 = phi;
                return;
            } else if (tang_mode == SDWallTangentialInterp::divfree_noslip) {
                const amrex::Real phi = eta * (amrex::Real(8.0) - amrex::Real(12.0) * eta);
                w0 = use_ghost_wall_vel ? (amrex::Real(1.0) - phi) : amrex::Real(0.0);
                w1 = phi;
                return;
            }
        } else if (divfree_mode) {
            // Free-slip / symmetry impermeable wall in divfree_consistent mode:
            // enforce exact zero-gradient weight phi_0(eta) = 1 without relying on ghost values.
            w0 = amrex::Real(0.0);
            w1 = amrex::Real(1.0);
            return;
        }
    }

    // High wall half-cell: xi in [dom_hi + 1/2, dom_hi + 1], so jb == dom_hi and eta = (dom_hi + 1) - xi in [0, 1/2]
    if (!is_per && jb == dom_hi && isImpermeableWallBC(bc_hi)) {
        const amrex::Real eta = amrex::Clamp(static_cast<amrex::Real>(dom_hi + 1) - xi,
                                             amrex::Real(0.0), amrex::Real(0.5));
        if (isNoSlipOrSurfaceLayerBC(bc_hi)) {
            const bool use_ghost_wall_vel = macGhostStoresWallVelocity(bc_hi);
            if (tang_mode == SDWallTangentialInterp::foextrap) {
                w0 = amrex::Real(1.0);
                w1 = amrex::Real(0.0);
                return;
            } else if (tang_mode == SDWallTangentialInterp::reflect_odd) {
                const amrex::Real phi = amrex::Real(2.0) * eta;
                w0 = phi;
                w1 = use_ghost_wall_vel ? (amrex::Real(1.0) - phi) : amrex::Real(0.0);
                return;
            } else if (tang_mode == SDWallTangentialInterp::divfree_noslip) {
                const amrex::Real phi = eta * (amrex::Real(8.0) - amrex::Real(12.0) * eta);
                w0 = phi;
                w1 = use_ghost_wall_vel ? (amrex::Real(1.0) - phi) : amrex::Real(0.0);
                return;
            }
        } else if (divfree_mode) {
            w0 = amrex::Real(1.0);
            w1 = amrex::Real(0.0);
            return;
        }
    }

    // Default interior / periodic / ext_dir linear (hat) weights
    w0 = amrex::Real(1.0) - sy;
    w1 = sy;
}

/*! \brief Compute normal-direction face indices and weights (up to 3 faces) along axis a.
 *
 *  Note: When norm_mode == divfree_consistent, this uses quadratic cardinal B-splines
 *  across all interior spans (not only near walls), paired with linear hat weights in
 *  tangentialWeights1D so that on uniform Cartesian grids nabla . v_interp equals the
 *  trilinear interpolation of the discrete cell-centered MAC divergence.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void normalWeights1D (amrex::Real xi,
                      int dom_lo,
                      int dom_hi,
                      bool is_per,
                      ERF_BC bc_lo,
                      ERF_BC bc_hi,
                      SDWallNormalInterp norm_mode,
                      SDWallTangentialInterp tang_mode,
                      int& nfaces,
                      int idx[3],
                      amrex::Real wt[3]) noexcept
{
    const int ncell = dom_hi - dom_lo + 1;

    if (norm_mode == SDWallNormalInterp::divfree_consistent) {
        // Low impermeable wall half-cell: xi in [dom_lo, dom_lo + 1/2]
        if (!is_per && isImpermeableWallBC(bc_lo) &&
            xi <= static_cast<amrex::Real>(dom_lo) + amrex::Real(0.5))
        {
            const amrex::Real eta = amrex::Clamp(xi - static_cast<amrex::Real>(dom_lo),
                                                 amrex::Real(0.0), amrex::Real(0.5));
            const bool use_noslip_poly = isNoSlipOrSurfaceLayerBC(bc_lo) &&
                                         (tang_mode == SDWallTangentialInterp::divfree_noslip);
            const amrex::Real alpha = use_noslip_poly
                ? (eta * eta * (amrex::Real(4.0) - amrex::Real(4.0) * eta))
                : eta;
            nfaces = 2;
            idx[0] = dom_lo;
            idx[1] = dom_lo + 1;
            idx[2] = dom_lo + 1;
            wt[0]  = amrex::Real(1.0) - alpha;
            wt[1]  = alpha;
            wt[2]  = amrex::Real(0.0);
            return;
        }

        // High impermeable wall half-cell: xi in [dom_hi + 1/2, dom_hi + 1]
        if (!is_per && isImpermeableWallBC(bc_hi) &&
            xi >= static_cast<amrex::Real>(dom_hi) + amrex::Real(0.5))
        {
            const amrex::Real eta = amrex::Clamp(static_cast<amrex::Real>(dom_hi + 1) - xi,
                                                 amrex::Real(0.0), amrex::Real(0.5));
            const bool use_noslip_poly = isNoSlipOrSurfaceLayerBC(bc_hi) &&
                                         (tang_mode == SDWallTangentialInterp::divfree_noslip);
            const amrex::Real alpha = use_noslip_poly
                ? (eta * eta * (amrex::Real(4.0) - amrex::Real(4.0) * eta))
                : eta;
            nfaces = 2;
            idx[0] = dom_hi;
            idx[1] = dom_hi + 1;
            idx[2] = dom_hi + 1;
            wt[0]  = alpha;
            wt[1]  = amrex::Real(1.0) - alpha;
            wt[2]  = amrex::Real(0.0);
            return;
        }

        // Single-cell nonperiodic wall-to-wall degenerate fallback
        if (!is_per && ncell < 2 && isImpermeableWallBC(bc_lo) && isImpermeableWallBC(bc_hi)) {
            const amrex::Real eta = amrex::Clamp(xi - static_cast<amrex::Real>(dom_lo),
                                                 amrex::Real(0.0), amrex::Real(1.0));
            nfaces = 2;
            idx[0] = dom_lo;
            idx[1] = dom_lo + 1;
            idx[2] = dom_lo + 1;
            wt[0]  = amrex::Real(1.0) - eta;
            wt[1]  = eta;
            wt[2]  = amrex::Real(0.0);
            return;
        }

        // Interior / periodic / open span: quadratic cardinal B-spline on [k + 1/2, k + 3/2]
        int k = static_cast<int>(amrex::Math::floor(xi - amrex::Real(0.5)));
        if (!is_per) {
            if (isImpermeableWallBC(bc_lo) && k < dom_lo)     { k = dom_lo; }
            if (isImpermeableWallBC(bc_hi) && k > dom_hi - 1) { k = dom_hi - 1; }
        }
        const amrex::Real s = xi - (static_cast<amrex::Real>(k) + amrex::Real(0.5));
        const amrex::Real om = amrex::Real(1.0) - s;
        nfaces = 3;
        idx[0] = k;
        idx[1] = k + 1;
        idx[2] = k + 2;
        wt[0]  = amrex::Real(0.5) * om * om;
        wt[1]  = amrex::Real(0.5) + s - s * s;
        wt[2]  = amrex::Real(0.5) * s * s;
        return;
    }

    // Modes: linear, lagrange_3node_noslip, lagrange_3node_onesided
    int i0 = static_cast<int>(amrex::Math::floor(xi));

    // Low wall cell [dom_lo, dom_lo + 1]
    if (!is_per && i0 == dom_lo && isImpermeableWallBC(bc_lo)) {
        const amrex::Real eta = amrex::Clamp(xi - static_cast<amrex::Real>(dom_lo),
                                             amrex::Real(0.0), amrex::Real(1.0));
        if (norm_mode == SDWallNormalInterp::lagrange_3node_noslip && isNoSlipOrSurfaceLayerBC(bc_lo)) {
            // Centered 3-node Lagrange on {-dx, 0, +dx} with du_n/dn = 0 at the wall
            nfaces = 2;
            idx[0] = dom_lo;
            idx[1] = dom_lo + 1;
            idx[2] = dom_lo + 1;
            wt[0]  = amrex::Real(1.0) - eta * eta;
            wt[1]  = eta * eta;
            wt[2]  = amrex::Real(0.0);
            return;
        }
        if (norm_mode == SDWallNormalInterp::lagrange_3node_onesided && ncell >= 2) {
            // One-sided 3-node Lagrange on {0, dx, 2 dx}
            nfaces = 3;
            idx[0] = dom_lo;
            idx[1] = dom_lo + 1;
            idx[2] = dom_lo + 2;
            wt[0]  = amrex::Real(0.5) * (eta - amrex::Real(1.0)) * (eta - amrex::Real(2.0));
            wt[1]  = eta * (amrex::Real(2.0) - eta);
            wt[2]  = amrex::Real(0.5) * eta * (eta - amrex::Real(1.0));
            return;
        }
    }

    // High wall cell [dom_hi, dom_hi + 1]
    if (!is_per && i0 == dom_hi && isImpermeableWallBC(bc_hi)) {
        const amrex::Real eta = amrex::Clamp(static_cast<amrex::Real>(dom_hi + 1) - xi,
                                             amrex::Real(0.0), amrex::Real(1.0));
        if (norm_mode == SDWallNormalInterp::lagrange_3node_noslip && isNoSlipOrSurfaceLayerBC(bc_hi)) {
            nfaces = 2;
            idx[0] = dom_hi;
            idx[1] = dom_hi + 1;
            idx[2] = dom_hi + 1;
            wt[0]  = eta * eta;
            wt[1]  = amrex::Real(1.0) - eta * eta;
            wt[2]  = amrex::Real(0.0);
            return;
        }
        if (norm_mode == SDWallNormalInterp::lagrange_3node_onesided && ncell >= 2) {
            nfaces = 3;
            idx[0] = dom_hi - 1;
            idx[1] = dom_hi;
            idx[2] = dom_hi + 1;
            wt[0]  = amrex::Real(0.5) * eta * (eta - amrex::Real(1.0));
            wt[1]  = eta * (amrex::Real(2.0) - eta);
            wt[2]  = amrex::Real(0.5) * (eta - amrex::Real(1.0)) * (eta - amrex::Real(2.0));
            return;
        }
    }

    // Standard 2-node linear MAC interpolation on [i0, i0 + 1]
    const amrex::Real sx = xi - static_cast<amrex::Real>(i0);
    nfaces = 2;
    idx[0] = i0;
    idx[1] = i0 + 1;
    idx[2] = i0 + 1;
    wt[0]  = amrex::Real(1.0) - sx;
    wt[1]  = sx;
    wt[2]  = amrex::Real(0.0);
}

/*! \brief Clamp a probe particle's computational coordinates to safe bounds for
 *  mid-step RK2 velocity evaluation (preventing out-of-domain or out-of-FAB reads
 *  before final boundary crossing detection).
 */
template <typename P>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void clampProbePositionForVel (
    P& p,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& plo,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& dxi,
    const amrex::Box& domain,
    const amrex::GpuArray<bool, AMREX_SPACEDIM>& is_per,
    const amrex::GpuArray<amrex::Array4<const amrex::Real>, AMREX_SPACEDIM>& umac) noexcept
{
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        const amrex::Real dx = amrex::Real(1.0) / dxi[d];
        const amrex::Real eps = amrex::Real(1.0e-6) * dx;

        // Safe index range supported by all three staggered velocity FABs along axis d:
        //   * Normal array umac[d] (nodal in d): needs indices up to k+2 (with k = floor(xi - 0.5))
        //     and down to i0 (with i0 = floor(xi)) => xi in [begin_d, end_d - 1.5 - eps].
        //   * Tangential arrays umac[b != d] (cell-centered in d): needs jb and jb+1
        //     (with jb = floor(xi - 0.5)) => xi in [begin_b + 0.5, end_b - 0.5 - eps].
        amrex::Real xi_min = static_cast<amrex::Real>(umac[d].begin[d]);
        amrex::Real xi_max = static_cast<amrex::Real>(umac[d].end[d]) - amrex::Real(1.5);
        for (int b = 0; b < AMREX_SPACEDIM; ++b) {
            if (b != d) {
                xi_min = amrex::max(xi_min, static_cast<amrex::Real>(umac[b].begin[d]) + amrex::Real(0.5));
                xi_max = amrex::min(xi_max, static_cast<amrex::Real>(umac[b].end[d])   - amrex::Real(0.5));
            }
        }
        if (!is_per[d]) {
            xi_min = amrex::max(xi_min, static_cast<amrex::Real>(domain.smallEnd(d)));
            xi_max = amrex::min(xi_max, static_cast<amrex::Real>(domain.bigEnd(d) + 1));
        }

        const amrex::Real pos_min = plo[d] + xi_min * dx + eps;
        const amrex::Real pos_max = plo[d] + xi_max * dx - eps;
        if (pos_min <= pos_max) {
            p.pos(d) = static_cast<amrex::ParticleReal>(
                amrex::Clamp(static_cast<amrex::Real>(p.pos(d)), pos_min, pos_max));
        }
    }
}

/*! \brief Interpolate staggered MAC velocity to particle position with configurable
 *  near-wall normal and tangential reconstructions.
 *
 *  Fast-paths directly to amrex::mac_interpolate when both modes are at their
 *  defaults (linear + ext_dir), preserving bit-for-bit identity with existing runs.
 */
template <typename P, typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void sd_mac_interpolate (
    const P& p,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& plo,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& dxi,
    const amrex::GpuArray<amrex::Array4<const amrex::Real>, AMREX_SPACEDIM>& umac,
    T* val,
    const amrex::Box& domain,
    const amrex::GpuArray<bool, AMREX_SPACEDIM>& is_per,
    const amrex::GpuArray<ERF_BC, AMREX_SPACEDIM*2>& bctypes,
    SDWallNormalInterp norm_mode,
    SDWallTangentialInterp tang_mode) noexcept
{
    if (norm_mode == SDWallNormalInterp::linear &&
        tang_mode == SDWallTangentialInterp::ext_dir)
    {
        amrex::mac_interpolate(p, plo, dxi, umac, val);
        return;
    }

#if (AMREX_SPACEDIM == 3)
    const amrex::Real xi[3] = {
        (static_cast<amrex::Real>(p.pos(0)) - plo[0]) * dxi[0],
        (static_cast<amrex::Real>(p.pos(1)) - plo[1]) * dxi[1],
        (static_cast<amrex::Real>(p.pos(2)) - plo[2]) * dxi[2]
    };
    const int dlo[3] = { domain.smallEnd(0), domain.smallEnd(1), domain.smallEnd(2) };
    const int dhi[3] = { domain.bigEnd(0),   domain.bigEnd(1),   domain.bigEnd(2)   };
    const bool divfree_mode = (norm_mode == SDWallNormalInterp::divfree_consistent);

    // Precompute 1D tangential weights along all 3 axes (reused across components)
    int jbase[3];
    amrex::Real tw0[3], tw1[3];
    for (int d = 0; d < 3; ++d) {
        tangentialWeights1D(xi[d], dlo[d], dhi[d], is_per[d],
                            bctypes[d], bctypes[d + 3],
                            tang_mode, divfree_mode,
                            jbase[d], tw0[d], tw1[d]);
    }

    // Evaluate each velocity component a in {0, 1, 2}
    for (int a = 0; a < 3; ++a) {
        int nf = 0;
        int nidx[3] = {0, 0, 0};
        amrex::Real nwt[3] = {amrex::Real(0), amrex::Real(0), amrex::Real(0)};
        normalWeights1D(xi[a], dlo[a], dhi[a], is_per[a],
                        bctypes[a], bctypes[a + 3],
                        norm_mode, tang_mode,
                        nf, nidx, nwt);

        const int b1 = (a == 0) ? 1 : 0;
        const int b2 = (a == 2) ? 1 : 2;
        const auto& arr = umac[a];

        amrex::Real sum = amrex::Real(0.0);
        for (int m = 0; m < nf; ++m) {
            if (nwt[m] == amrex::Real(0.0)) { continue; }
            for (int t1 = 0; t1 < 2; ++t1) {
                const amrex::Real wb1 = (t1 == 0) ? tw0[b1] : tw1[b1];
                if (wb1 == amrex::Real(0.0)) { continue; }
                for (int t2 = 0; t2 < 2; ++t2) {
                    const amrex::Real wb2 = (t2 == 0) ? tw0[b2] : tw1[b2];
                    if (wb2 == amrex::Real(0.0)) { continue; }
                    int c[3];
                    c[a]  = nidx[m];
                    c[b1] = jbase[b1] + t1;
                    c[b2] = jbase[b2] + t2;
                    sum += nwt[m] * wb1 * wb2 * arr(c[0], c[1], c[2], 0);
                }
            }
        }
        val[a] = static_cast<T>(sum);
    }
#else
    amrex::ignore_unused(domain, is_per, bctypes, norm_mode, tang_mode);
    amrex::mac_interpolate(p, plo, dxi, umac, val);
#endif
}

} // namespace SDAdvection

#endif // ERF_SD_MAC_INTERPOLATE_H_
