#ifndef ERF_SCALAR_DIFFUSION_H_
#define ERF_SCALAR_DIFFUSION_H_

#include <type_traits>

#include "AMReX_BCRec.H"
#include "AMReX_Box.H"
#include "AMReX_FArrayBox.H"
#include "AMReX_Gpu.H"
#include "ERF_DiffStruct.H"
#include "ERF_NumericalConstants.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_TerrainImplicitMetric.H"

/**
 * Coefficients and state-layout mapping at the native ERF adapter boundary.
 *
 * The numerical routines below receive the scalar, density, flux, and RHS
 * components independently.  `molecular_coeff` is kinematic alpha for
 * ConstantAlpha and density-weighted rhoAlpha for Constant.  The density
 * multiplication is selected by the host-side template specialization.
 */
struct ScalarDiffusionCoefficients
{
  amrex::Real molecular_coeff = amrex::Real(0.0);
  int eddy_h_comp = 0;
  int eddy_v_comp = 0;
};

static_assert(std::is_trivially_copyable_v<ScalarDiffusionCoefficients>);

/** Scalar, density, RHS and flux views with independent component indices. */
struct ScalarDiffusionFieldViews
{
  amrex::Array4<const amrex::Real> scalar;
  int scalar_comp = 0;
  amrex::Array4<const amrex::Real> density;
  int rho_comp = 0;
  amrex::Array4<const amrex::Real> mu_turb;
  amrex::Array4<amrex::Real> xflux;
  amrex::Array4<amrex::Real> yflux;
  amrex::Array4<amrex::Real> zflux;
  int flux_comp = 0;
  amrex::Array4<amrex::Real> rhs;
  int rhs_comp = 0;
};

/** Host-side coefficient form; dispatches to compile-time face kernels. */
struct ScalarDiffusionCoefficientMode
{
  bool molecular_is_kinematic = false;
  bool add_turbulence = false;
};

/** Explicit face fluxes supplied by an application-specific boundary model. */
struct ScalarDiffusionPrescribedFluxes
{
  bool use_x_on_side = false;
  bool use_y_on_side = false;
  bool use_z_on_side = false;
  bool use_x_on_bottom_z = false;
  bool use_y_on_bottom_z = false;
  amrex::Array4<const amrex::Real> x;
  amrex::Array4<const amrex::Real> y;
  amrex::Array4<const amrex::Real> z;
  int x_comp = 0;
  int y_comp = 0;
  int z_comp = 0;
};

/** Optional raw vertical-flux diagnostic, written by the z-face kernel. */
struct ScalarDiffusionRawFluxDiagnostic
{
  bool enabled = false;
  bool write_on_surface = false;
  amrex::Array4<amrex::Real> z;
  int z_comp = 0;
};

/** Surface-layer faces that may select prescribed fluxes or zero flux. */
struct ScalarDiffusionSurfaceFaces
{
  bool xlo = false;
  bool xhi = false;
  bool ylo = false;
  bool yhi = false;
  bool zlo = false;
  bool zhi = false;
};

/** Configuration shared by component-explicit face builders. */
struct ScalarDiffusionFluxPolicy
{
  ScalarDiffusionCoefficients coefficients;
  ScalarDiffusionCoefficientMode coefficient_mode;
  ScalarDiffusionPrescribedFluxes prescribed;
  ScalarDiffusionRawFluxDiagnostic diagnostic;
  ScalarDiffusionSurfaceFaces surface;
};

static_assert(std::is_trivially_copyable_v<ScalarDiffusionFieldViews>);
static_assert(std::is_trivially_copyable_v<ScalarDiffusionFluxPolicy>);

/**
 * Density-weighted face transport coefficient.  The booleans are compile-time
 * choices for ConstantAlpha/Constant/None and turbulent/no-turbulence modes;
 * turbulent coefficients are already density weighted and are never
 * multiplied by rho here.
 *
 * `rho_comp` and the eddy component are independent of the scalar component.
 */
template <bool MultiplyMolecularByDensity, bool AddTurbulence>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionFaceCoefficient (
  const amrex::Array4<const amrex::Real>& rho,
  const int rho_comp,
  const amrex::Array4<const amrex::Real>& mu_turb,
  const ScalarDiffusionCoefficients& coefficients,
  const int i,
  const int j,
  const int k,
  const int di,
  const int dj,
  const int dk,
  const int eddy_comp) noexcept
{
  amrex::Real coeff = coefficients.molecular_coeff;
  if constexpr (MultiplyMolecularByDensity) {
    coeff *= amrex::Real(0.5) *
             (rho(i, j, k, rho_comp) + rho(i - di, j - dj, k - dk, rho_comp));
  }
  if constexpr (AddTurbulence) {
    coeff += amrex::Real(0.5) * (mu_turb(i, j, k, eddy_comp) +
                                 mu_turb(i - di, j - dj, k - dk, eddy_comp));
  }
  return coeff;
}

/** Face-value one-sided derivative weights for an S-grid vertical boundary. */
struct StretchedDiffusionBoundaryWeights
{
  amrex::Real c1, c2, c3;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE StretchedDiffusionBoundaryWeights
StretchedDiffusionDirichletWeights (
  const amrex::Real dz_near, const amrex::Real dz_next) noexcept
{
  const amrex::Real f = dz_next / dz_near + amrex::Real(2.0);
  const amrex::Real f2 = f * f;
  const amrex::Real c3 = amrex::Real(2.0) / (f - f2);
  return {-(amrex::Real(1.0) - f2) * c3, -f2 * c3, c3};
}

/**
 * Whether the x (Direction 0) or y (Direction 1) face at (i, j, k) is an open
 * domain face whose diffusive flux takes the one-sided stencil against the face
 * value held in the ghost cell: ext_dir, ext_dir_prim, or ext_dir_upwind where
 * the face velocity `vel` points into the domain. The face index is tested
 * first, so `vel` is read only on a domain face with ext_dir_upwind (a box away
 * from the domain face holds no velocity there, and a caller whose BCs never
 * use ext_dir_upwind may pass an empty array).
 *
 * The stencil this selects assumes the ghost cell holds the scalar at the face
 * point of the same cell row: on a terrain-fitted grid, at that row's height
 * on the face. A ghost filled at another height (for example a profile
 * interpolated to flat-grid levels while the boundary terrain is raised) gives
 * a flux error at the face of order one that does not shrink with dx, about
 * 8/3 times the error of the two-point difference (erf-model/ERF#5391).
 */
template <int Direction>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
ScalarDiffusionLateralExtDir (
  const amrex::BCRec& bc,
  const amrex::Array4<const amrex::Real>& vel,
  const int i,
  const int j,
  const int k,
  const amrex::Dim3& dom_lo,
  const amrex::Dim3& dom_hi,
  bool& ext_lo,
  bool& ext_hi) noexcept
{
  static_assert(Direction == 0 || Direction == 1);
  const int n = Direction == 0 ? i : j;
  const int face_lo = Direction == 0 ? dom_lo.x : dom_lo.y;
  const int face_hi = (Direction == 0 ? dom_hi.x : dom_hi.y) + 1;
  ext_lo = false;
  ext_hi = false;
  if (n == face_lo) {
    const int type = bc.lo(Direction);
    if (type == ERFBCType::ext_dir || type == ERFBCType::ext_dir_prim) {
      ext_lo = true;
    } else if (type == ERFBCType::ext_dir_upwind) {
      AMREX_ASSERT(vel.dataPtr() != nullptr);
      ext_lo = vel(i, j, k) >= amrex::Real(0.0);
    }
  } else if (n == face_hi) {
    const int type = bc.hi(Direction);
    if (type == ERFBCType::ext_dir || type == ERFBCType::ext_dir_prim) {
      ext_hi = true;
    } else if (type == ERFBCType::ext_dir_upwind) {
      AMREX_ASSERT(vel.dataPtr() != nullptr);
      ext_hi = vel(i, j, k) <= amrex::Real(0.0);
    }
  }
}

/**
 * The horizontal difference of the scalar at an x (Direction 0) or y
 * (Direction 1) face: its gradient there times the cell size. At an open domain face
 * (ext_dir_lo / ext_dir_hi, from ScalarDiffusionLateralExtDir) the ghost cell
 * holds the face value, half a cell from the edge-cell center, and the
 * (-8/3, 3, -1/3) stencil gives the gradient to the face to second order;
 * elsewhere it is the two-point difference.
 */
template <int Direction>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionHorizontalDelta (
  const amrex::Array4<const amrex::Real>& scalar,
  const int scalar_comp,
  const int i,
  const int j,
  const int k,
  const bool ext_dir_lo,
  const bool ext_dir_hi) noexcept
{
  static_assert(Direction == 0 || Direction == 1);
  constexpr int di = Direction == 0 ? 1 : 0;
  constexpr int dj = Direction == 1 ? 1 : 0;
  if (ext_dir_lo) {
    return -(amrex::Real(8.0) / amrex::Real(3.0)) *
             scalar(i - di, j - dj, k, scalar_comp) +
           amrex::Real(3.0) * scalar(i, j, k, scalar_comp) -
           (amrex::Real(1.0) / amrex::Real(3.0)) *
             scalar(i + di, j + dj, k, scalar_comp);
  }
  if (ext_dir_hi) {
    return
      (amrex::Real(8.0) / amrex::Real(3.0)) * scalar(i, j, k, scalar_comp) -
      amrex::Real(3.0) * scalar(i - di, j - dj, k, scalar_comp) +
      (amrex::Real(1.0) / amrex::Real(3.0)) *
        scalar(i - 2 * di, j - 2 * dj, k, scalar_comp);
  }
  return scalar(i, j, k, scalar_comp) - scalar(i - di, j - dj, k, scalar_comp);
}

/**
 * Compute the existing N-grid signed face flux, F^D=-K grad(chi). `scalar_comp`
 * selects the intensive scalar and `flux_comp` is applied by the caller to its
 * independent face-flux view. Horizontal map-factor numerator and denominator
 * remain separate to preserve the native arithmetic association. Physical
 * Dirichlet flags select the legacy one-sided stencil; ext_dir_upwind selection
 * stays in the adapter.
 */
template <int Direction>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionFlux_N (
  const amrex::Array4<const amrex::Real>& scalar,
  const int scalar_comp,
  const int i,
  const int j,
  const int k,
  const amrex::Real coeff,
  const amrex::Real inv_spacing,
  const amrex::Real map_numerator,
  const amrex::Real map_denominator,
  const bool ext_dir_lo,
  const bool ext_dir_hi) noexcept
{
  static_assert(Direction >= 0 && Direction < 3);
  amrex::Real grad;
  if constexpr (Direction == 0 || Direction == 1) {
    grad = ScalarDiffusionHorizontalDelta<Direction>(
      scalar, scalar_comp, i, j, k, ext_dir_lo, ext_dir_hi);
  } else {
    if (ext_dir_lo) {
      grad = -(amrex::Real(8.0) / amrex::Real(3.0)) *
               scalar(i, j, k - 1, scalar_comp) +
             amrex::Real(3.0) * scalar(i, j, k, scalar_comp) -
             (amrex::Real(1.0) / amrex::Real(3.0)) *
               scalar(i, j, k + 1, scalar_comp);
    } else if (ext_dir_hi) {
      grad =
        (amrex::Real(8.0) / amrex::Real(3.0)) * scalar(i, j, k, scalar_comp) -
        amrex::Real(3.0) * scalar(i, j, k - 1, scalar_comp) +
        (amrex::Real(1.0) / amrex::Real(3.0)) *
          scalar(i, j, k - 2, scalar_comp);
    } else {
      grad = scalar(i, j, k, scalar_comp) - scalar(i, j, k - 1, scalar_comp);
    }
  }
  if constexpr (Direction == 2) {
    return -coeff * grad * inv_spacing;
  } else {
    return -coeff * grad * inv_spacing * map_numerator / map_denominator;
  }
}

/** Existing S-grid vertical-center gradient, including boundary and tile-edge
 * spacing. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
StretchedScalarGradient (
  const amrex::Array4<const amrex::Real>& scalar,
  const int scalar_comp,
  const int i,
  const int j,
  const int k,
  const amrex::Real* dz,
  const int klo,
  const int khi,
  const bool ext_dir_lo,
  const bool ext_dir_hi,
  const bool periodic_z = false) noexcept
{
  if (ext_dir_lo) {
    const auto w = StretchedDiffusionDirichletWeights(dz[k], dz[k + 1]);
    return (amrex::Real(1.0) / dz[k]) *
           (w.c1 * scalar(i, j, k - 1, scalar_comp) +
            w.c2 * scalar(i, j, k, scalar_comp) +
            w.c3 * scalar(i, j, k + 1, scalar_comp));
  }
  if (ext_dir_hi) {
    const auto w = StretchedDiffusionDirichletWeights(dz[k - 1], dz[k - 2]);
    return (amrex::Real(1.0) / dz[k - 1]) *
           (-(
             w.c1 * scalar(i, j, k, scalar_comp) +
             w.c2 * scalar(i, j, k - 1, scalar_comp) +
             w.c3 * scalar(i, j, k - 2, scalar_comp)));
  }
  const amrex::Real inv = (k == klo)
                            ? (periodic_z ? amrex::Real(2.0) / (dz[klo] + dz[khi])
                                          : amrex::Real(1.0) / dz[k])
                          : (k == khi + 1)
                            ? (periodic_z ? amrex::Real(2.0) / (dz[klo] + dz[khi])
                                          : amrex::Real(1.0) / dz[k - 1])
                            : amrex::Real(2.0) / (dz[k] + dz[k - 1]);
  return inv *
         (scalar(i, j, k, scalar_comp) - scalar(i, j, k - 1, scalar_comp));
}

/** Existing S-grid horizontal raw flux before its separate map-factor
 * adjustment kernel. The horizontal spacing is uniform, so an open domain face
 * takes the N-grid one-sided stencil (ScalarDiffusionHorizontalDelta). */
template <int Direction>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionFlux_S_Horizontal (
  const amrex::Array4<const amrex::Real>& scalar,
  const int scalar_comp,
  const int i,
  const int j,
  const int k,
  const amrex::Real coeff,
  const amrex::Real inv_spacing,
  const amrex::Real face_map,
  const bool ext_dir_lo,
  const bool ext_dir_hi) noexcept
{
  static_assert(Direction == 0 || Direction == 1);
  const amrex::Real delta = ScalarDiffusionHorizontalDelta<Direction>(
    scalar, scalar_comp, i, j, k, ext_dir_lo, ext_dir_hi);
  const amrex::Real gradient = inv_spacing * delta;
  return -coeff * face_map * gradient;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionFlux_Tx (
  const amrex::Real coeff,
  const amrex::Real face_map,
  const amrex::Real grad_xi,
  const amrex::Real h_xi,
  const amrex::Real grad_z) noexcept
{
  return -coeff * face_map * (grad_xi - h_xi * grad_z);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionFlux_Ty (
  const amrex::Real coeff,
  const amrex::Real face_map,
  const amrex::Real grad_eta,
  const amrex::Real h_eta,
  const amrex::Real grad_z) noexcept
{
  return -coeff * face_map * (grad_eta - h_eta * grad_z);
}

/**
 * 1 / (z(k+1) - z(k-1)) on an x (Direction 0) or y (Direction 1) face, with
 * z(kk) the height of the face center in cell row kk: the mean of the face's
 * four nodes. The vertical derivative of the face trace at an open domain
 * face is taken over this spacing, not over the ghost column's, which sits
 * half a cell outside the face.
 */
template <int Direction>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainFaceHeightSpacingInv (
  const amrex::Array4<const amrex::Real>& z_nd,
  const int i,
  const int j,
  const int k) noexcept
{
  static_assert(Direction == 0 || Direction == 1);
  constexpr int di = Direction == 1 ? 1 : 0;
  constexpr int dj = Direction == 0 ? 1 : 0;
  const auto z_face = [&] (const int kk) {
    return amrex::Real(0.25) *
           (z_nd(i, j, kk) + z_nd(i + di, j + dj, kk) +
            z_nd(i, j, kk + 1) + z_nd(i + di, j + dj, kk + 1));
  };
  return amrex::Real(1.0) / (z_face(k + 1) - z_face(k - 1));
}

/**
 * Terrain x-face raw diffusion flux, including ERF's x-face map factor.
 * `coeff` is the already selected effective face coefficient. Prescribed
 * surface flux replacement is boundary policy and is intentionally outside
 * this geometry primitive. At an open domain face (ext_dir_lo / ext_dir_hi,
 * from ScalarDiffusionLateralExtDir) the ghost column holds the face trace:
 * the x derivative takes the one-sided stencil against it, and the vertical
 * derivative in the cross term is the trace's own, over the face's own height
 * spacing (TerrainFaceHeightSpacingInv).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainScalarDiffusionFluxAtIFace (
  const amrex::Array4<const amrex::Real>& scalar,
  const int scalar_comp,
  const amrex::Real coeff,
  const int i,
  const int j,
  const int k,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& z_cc,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const bool ext_dir_lo,
  const bool ext_dir_hi) noexcept
{
  const amrex::Real h_xi = Compute_h_xi_AtIface(i, j, k, cellSizeInv, z_nd);
  const amrex::Real idz_hi =
    amrex::Real(1.0) / (z_cc(i, j, k + 1) - z_cc(i, j, k - 1));
  const amrex::Real idz_lo =
    amrex::Real(1.0) / (z_cc(i - 1, j, k + 1) - z_cc(i - 1, j, k - 1));
  // At an open domain face the ghost column holds the face trace, so the
  // vertical derivative along the face is that trace's own, over the face's
  // height spacing; elsewhere it is the average of the two columns.
  amrex::Real grad_z;
  if (ext_dir_lo) {
    grad_z = (scalar(i - 1, j, k + 1, scalar_comp) -
              scalar(i - 1, j, k - 1, scalar_comp)) *
             TerrainFaceHeightSpacingInv<0>(z_nd, i, j, k);
  } else if (ext_dir_hi) {
    grad_z = (scalar(i, j, k + 1, scalar_comp) -
              scalar(i, j, k - 1, scalar_comp)) *
             TerrainFaceHeightSpacingInv<0>(z_nd, i, j, k);
  } else {
    grad_z =
      amrex::Real(0.5) * (scalar(i, j, k + 1, scalar_comp) * idz_hi +
                          scalar(i - 1, j, k + 1, scalar_comp) * idz_lo -
                          scalar(i, j, k - 1, scalar_comp) * idz_hi -
                          scalar(i - 1, j, k - 1, scalar_comp) * idz_lo);
  }
  const amrex::Real grad_xi =
    cellSizeInv[0] * ScalarDiffusionHorizontalDelta<0>(
      scalar, scalar_comp, i, j, k, ext_dir_lo, ext_dir_hi);
  return ScalarDiffusionFlux_Tx(coeff, mf_ux(i, j, 0), grad_xi, h_xi, grad_z);
}

/** Terrain y-face raw diffusion flux, including ERF's y-face map factor; open
 * domain faces as in TerrainScalarDiffusionFluxAtIFace. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainScalarDiffusionFluxAtJFace (
  const amrex::Array4<const amrex::Real>& scalar,
  const int scalar_comp,
  const amrex::Real coeff,
  const int i,
  const int j,
  const int k,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& z_cc,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const bool ext_dir_lo,
  const bool ext_dir_hi) noexcept
{
  const amrex::Real h_eta = Compute_h_eta_AtJface(i, j, k, cellSizeInv, z_nd);
  const amrex::Real idz_hi =
    amrex::Real(1.0) / (z_cc(i, j, k + 1) - z_cc(i, j, k - 1));
  const amrex::Real idz_lo =
    amrex::Real(1.0) / (z_cc(i, j - 1, k + 1) - z_cc(i, j - 1, k - 1));
  // At an open domain face the ghost column holds the face trace, so the
  // vertical derivative along the face is that trace's own, over the face's
  // height spacing; elsewhere it is the average of the two columns.
  amrex::Real grad_z;
  if (ext_dir_lo) {
    grad_z = (scalar(i, j - 1, k + 1, scalar_comp) -
              scalar(i, j - 1, k - 1, scalar_comp)) *
             TerrainFaceHeightSpacingInv<1>(z_nd, i, j, k);
  } else if (ext_dir_hi) {
    grad_z = (scalar(i, j, k + 1, scalar_comp) -
              scalar(i, j, k - 1, scalar_comp)) *
             TerrainFaceHeightSpacingInv<1>(z_nd, i, j, k);
  } else {
    grad_z =
      amrex::Real(0.5) * (scalar(i, j, k + 1, scalar_comp) * idz_hi +
                          scalar(i, j - 1, k + 1, scalar_comp) * idz_lo -
                          scalar(i, j, k - 1, scalar_comp) * idz_hi -
                          scalar(i, j - 1, k - 1, scalar_comp) * idz_lo);
  }
  const amrex::Real grad_eta =
    cellSizeInv[1] * ScalarDiffusionHorizontalDelta<1>(
      scalar, scalar_comp, i, j, k, ext_dir_lo, ext_dir_hi);
  return ScalarDiffusionFlux_Ty(coeff, mf_vy(i, j, 0), grad_eta, h_eta, grad_z);
}

/**
 * Terrain raw vertical diffusion flux at one k face. Dirichlet boundary
 * stencils are selected explicitly by the caller; surface-layer replacement
 * remains separate boundary policy.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainScalarDiffusionFluxAtKFace (
  const amrex::Array4<const amrex::Real>& scalar,
  const int scalar_comp,
  const amrex::Real coeff,
  const int i,
  const int j,
  const int kface,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const bool ext_dir_lo,
  const bool ext_dir_hi) noexcept
{
  amrex::Real grad_z;
  if (ext_dir_lo) {
    const amrex::Real zm = Compute_Z_AtWFace(i, j, kface + 1, z_nd);
    const amrex::Real dz0 = zm - Compute_Z_AtWFace(i, j, kface, z_nd);
    const amrex::Real dz1 = Compute_Z_AtWFace(i, j, kface + 2, z_nd) - zm;
    const amrex::Real idz0 = amrex::Real(1.0) / dz0;
    const amrex::Real f = dz1 / dz0 + amrex::Real(2.0);
    const amrex::Real f2 = f * f;
    const amrex::Real c3 = amrex::Real(2.0) / (f - f2);
    const amrex::Real c2 = -f2 * c3;
    const amrex::Real c1 = -(amrex::Real(1.0) - f2) * c3;
    grad_z = idz0 * (c1 * scalar(i, j, kface - 1, scalar_comp) +
                     c2 * scalar(i, j, kface, scalar_comp) +
                     c3 * scalar(i, j, kface + 1, scalar_comp));
  } else if (ext_dir_hi) {
    const amrex::Real zm = Compute_Z_AtWFace(i, j, kface - 1, z_nd);
    const amrex::Real dz0 = Compute_Z_AtWFace(i, j, kface, z_nd) - zm;
    const amrex::Real dz1 = zm - Compute_Z_AtWFace(i, j, kface - 2, z_nd);
    const amrex::Real idz0 = amrex::Real(1.0) / dz0;
    const amrex::Real f = dz1 / dz0 + amrex::Real(2.0);
    const amrex::Real f2 = f * f;
    const amrex::Real c3 = amrex::Real(2.0) / (f - f2);
    const amrex::Real c2 = -f2 * c3;
    const amrex::Real c1 = -(amrex::Real(1.0) - f2) * c3;
    grad_z = idz0 * (-(
                      c1 * scalar(i, j, kface, scalar_comp) +
                      c2 * scalar(i, j, kface - 1, scalar_comp) +
                      c3 * scalar(i, j, kface - 2, scalar_comp)));
  } else {
    const amrex::Real h_zeta =
      Compute_h_zeta_AtKface(i, j, kface, cellSizeInv, z_nd);
    grad_z = (cellSizeInv[2] / h_zeta) * (scalar(i, j, kface, scalar_comp) -
                                          scalar(i, j, kface - 1, scalar_comp));
  }
  return -coeff * grad_z;
}

/**
 * Raw terrain-coordinate F_z and its conservative transformed transfer are
 * distinct quantities. G_z is the numerator
 * F_z - m_x h_xi Fbar_x - m_y h_eta Fbar_y; T_z=G_z/(m_x m_y).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainDiffusionGz (
  const amrex::Real raw_Fz,
  const amrex::Real mx,
  const amrex::Real h_xi,
  const amrex::Real Fbar_x,
  const amrex::Real my,
  const amrex::Real h_eta,
  const amrex::Real Fbar_y) noexcept
{
  return raw_Fz - h_xi * mx * Fbar_x - h_eta * my * Fbar_y;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainDiffusionMappedTx (
  const amrex::Real raw_Fx,
  const amrex::Real h_zeta,
  const amrex::Real my) noexcept
{
  return raw_Fx * h_zeta / my;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainDiffusionMappedTy (
  const amrex::Real raw_Fy,
  const amrex::Real h_zeta,
  const amrex::Real mx) noexcept
{
  return raw_Fy * h_zeta / mx;
}

/**
 * Pointwise conversion to ERF's mapped conservative face-transfer convention.
 * The transfer is an instantaneous rate and includes the supplied face-area
 * measure; callers must not apply that measure again in the divergence.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionMappedHorizontalTransfer (
  const amrex::Real raw_flux,
  const amrex::Real face_area) noexcept
{
  return raw_flux * face_area;
}

/** Convert a raw vertical diffusion flux to the mapped face-transfer space. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionMappedVerticalTransfer (
  const amrex::Real raw_flux,
  const amrex::Real mx,
  const amrex::Real my) noexcept
{
  return raw_flux / (mx * my);
}

/**
 * Construct the native terrain numerator G_z at one vertical face. This
 * helper owns x/y-face interpolation, physical-boundary extrapolation, and
 * terrain cross terms; native divergence consumes G_z directly.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainScalarDiffusionGzAtKFace (
  const int i,
  const int j,
  const int kface,
  const amrex::Box& domain,
  const amrex::Array4<const amrex::Real>& raw_xflux,
  const amrex::Array4<const amrex::Real>& raw_yflux,
  const amrex::Array4<const amrex::Real>& raw_zflux,
  const int flux_comp,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my) noexcept
{
  const int klo = domain.smallEnd(2);
  const int khi = domain.bigEnd(2) + 1;
  amrex::Real xbar, ybar;

  if (kface == klo) {
    const amrex::Real xlo = myhalf * (raw_xflux(i, j, klo, flux_comp) +
                                    raw_xflux(i + 1, j, klo, flux_comp));
    const amrex::Real xhi = myhalf * (raw_xflux(i, j, klo + 1, flux_comp) +
                                    raw_xflux(i + 1, j, klo + 1, flux_comp));
    xbar = amrex::Real(1.5) * xlo - myhalf * xhi;
    const amrex::Real ylo = myhalf * (raw_yflux(i, j, klo, flux_comp) +
                                    raw_yflux(i, j + 1, klo, flux_comp));
    const amrex::Real yhi = myhalf * (raw_yflux(i, j, klo + 1, flux_comp) +
                                    raw_yflux(i, j + 1, klo + 1, flux_comp));
    ybar = amrex::Real(1.5) * ylo - myhalf * yhi;
  } else if (kface == khi) {
    const amrex::Real xlo = myhalf * (raw_xflux(i, j, khi - 2, flux_comp) +
                                    raw_xflux(i + 1, j, khi - 2, flux_comp));
    const amrex::Real xhi = myhalf * (raw_xflux(i, j, khi - 1, flux_comp) +
                                    raw_xflux(i + 1, j, khi - 1, flux_comp));
    xbar = amrex::Real(1.5) * xhi - myhalf * xlo;
    const amrex::Real ylo = myhalf * (raw_yflux(i, j, khi - 2, flux_comp) +
                                    raw_yflux(i, j + 1, khi - 2, flux_comp));
    const amrex::Real yhi = myhalf * (raw_yflux(i, j, khi - 1, flux_comp) +
                                    raw_yflux(i, j + 1, khi - 1, flux_comp));
    ybar = amrex::Real(1.5) * yhi - myhalf * ylo;
  } else {
    xbar = fourth * (raw_xflux(i, j, kface, flux_comp) +
                     raw_xflux(i + 1, j, kface, flux_comp) +
                     raw_xflux(i, j, kface - 1, flux_comp) +
                     raw_xflux(i + 1, j, kface - 1, flux_comp));
    ybar = fourth * (raw_yflux(i, j, kface, flux_comp) +
                     raw_yflux(i, j + 1, kface, flux_comp) +
                     raw_yflux(i, j, kface - 1, flux_comp) +
                     raw_yflux(i, j + 1, kface - 1, flux_comp));
  }

  const amrex::Real mx = mf_mx(i, j, 0);
  const amrex::Real my = mf_my(i, j, 0);
  const amrex::Real h_xi = Compute_h_xi_AtKface(i, j, kface, cellSizeInv, z_nd);
  const amrex::Real h_eta =
    Compute_h_eta_AtKface(i, j, kface, cellSizeInv, z_nd);
  const amrex::Real Gz = TerrainDiffusionGz(
    raw_zflux(i, j, kface, flux_comp), mx, h_xi, xbar, my, h_eta, ybar);
  return Gz;
}

/**
 * Complete terrain vertical transfer at one k face. Terrain interpolation,
 * boundary extrapolation and cross terms remain owned by the Gz helper above.
 * Set suppress_transfer when the caller's resolved boundary policy suppresses
 * the complete lower terrain-normal transfer.
 *
 * At an interior k face, raw_xflux and raw_yflux must be valid at kface and
 * kface-1. At the physical bottom or top face, the authoritative Gz helper
 * uses one-sided extrapolation and needs no out-of-domain z layer.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainScalarDiffusionMappedTransferAtKFace (
  const int i,
  const int j,
  const int kface,
  const amrex::Box& domain,
  const amrex::Array4<const amrex::Real>& raw_xflux,
  const amrex::Array4<const amrex::Real>& raw_yflux,
  const amrex::Array4<const amrex::Real>& raw_zflux,
  const int flux_comp,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my,
  const bool suppress_transfer = false) noexcept
{
  if (suppress_transfer) return amrex::Real(0.0);
  const amrex::Real Gz = TerrainScalarDiffusionGzAtKFace(
    i, j, kface, domain, raw_xflux, raw_yflux, raw_zflux, flux_comp, z_nd,
    cellSizeInv, mf_mx, mf_my);
  return ScalarDiffusionMappedVerticalTransfer(
    Gz, mf_mx(i, j, 0), mf_my(i, j, 0));
}

/**
 * Return the positive geometry-weighted mapped flux divergence. For
 * detJ_cell <= 0, return zero without dividing. The diffusion array wrapper
 * subtracts this value from the existing RHS.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionMappedFluxDivergence (
  const amrex::Real fx_hi,
  const amrex::Real fx_lo,
  const amrex::Real fy_hi,
  const amrex::Real fy_lo,
  const amrex::Real fz_hi,
  const amrex::Real fz_lo,
  const amrex::Real dx_inv,
  const amrex::Real dy_inv,
  const amrex::Real dzeta_inv,
  const amrex::Real mx,
  const amrex::Real my,
  const amrex::Real detJ_cell) noexcept
{
  if (detJ_cell <= amrex::Real(0.0))
    return amrex::Real(0.0);
  const amrex::Real map_over_jacobian = (mx * my) / detJ_cell;
  return map_over_jacobian *
         ((fx_hi - fx_lo) * dx_inv + (fy_hi - fy_lo) * dy_inv +
          (fz_hi - fz_lo) * dzeta_inv);
}

/** Native terrain divergence in the legacy arithmetic association. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
TerrainDiffusionDivergence_T (
  const amrex::Real mapped_Fx_hi,
  const amrex::Real mapped_Fx_lo,
  const amrex::Real mapped_Fy_hi,
  const amrex::Real mapped_Fy_lo,
  const amrex::Real Gz_hi,
  const amrex::Real Gz_lo,
  const amrex::Real dx_inv,
  const amrex::Real dy_inv,
  const amrex::Real dz_inv,
  const amrex::Real mfsq,
  const amrex::Real detJ_cell) noexcept
{
  amrex::Real stateContrib =
    (mapped_Fx_hi - mapped_Fx_lo) * dx_inv * mfsq +
    (mapped_Fy_hi - mapped_Fy_lo) * dy_inv * mfsq +
    (Gz_hi - Gz_lo) * dz_inv;
  stateContrib /= detJ_cell;
  return stateContrib;
}

/** ScalarDiffusionFaceCoefficient with the coefficient form chosen at run time. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ScalarDiffusionFaceCoefficient (
  const ScalarDiffusionCoefficientMode& mode,
  const amrex::Array4<const amrex::Real>& rho,
  const int rho_comp,
  const amrex::Array4<const amrex::Real>& mu_turb,
  const ScalarDiffusionCoefficients& coefficients,
  const int i,
  const int j,
  const int k,
  const int di,
  const int dj,
  const int dk,
  const int eddy_comp) noexcept
{
  if (mode.molecular_is_kinematic) {
    return mode.add_turbulence
      ? ScalarDiffusionFaceCoefficient<true, true>(
          rho, rho_comp, mu_turb, coefficients, i, j, k, di, dj, dk, eddy_comp)
      : ScalarDiffusionFaceCoefficient<true, false>(
          rho, rho_comp, mu_turb, coefficients, i, j, k, di, dj, dk, eddy_comp);
  }
  return mode.add_turbulence
    ? ScalarDiffusionFaceCoefficient<false, true>(
        rho, rho_comp, mu_turb, coefficients, i, j, k, di, dj, dk, eddy_comp)
    : ScalarDiffusionFaceCoefficient<false, false>(
        rho, rho_comp, mu_turb, coefficients, i, j, k, di, dj, dk, eddy_comp);
}

/**
 * The native N-grid diffusive flux on one face, with its open-boundary stencils and prescribed
 * surface fluxes, for a given face coefficient. Shared by BuildScalarDiffusionFluxes_N and the
 * combined advective and diffusive fluxes (AdvDiffSrcForScalars_N).
 */
struct ScalarDiffusionFaceFlux_N
{
  amrex::Array4<const amrex::Real> scalar;
  int scalar_comp;
  amrex::Array4<const amrex::Real> density;
  int rho_comp;
  amrex::Array4<const amrex::Real> mu_turb;
  amrex::Array4<const amrex::Real> u;
  amrex::Array4<const amrex::Real> v;
  amrex::Array4<const amrex::Real> mf_ux;
  amrex::Array4<const amrex::Real> mf_uy;
  amrex::Array4<const amrex::Real> mf_vx;
  amrex::Array4<const amrex::Real> mf_vy;
  ScalarDiffusionPrescribedFluxes prescribed;
  ScalarDiffusionSurfaceFaces surface;
  const amrex::BCRec* bc_ptr;
  int bc_comp;
  amrex::Dim3 dom_lo;
  amrex::Dim3 dom_hi;
  amrex::Real dx_inv;
  amrex::Real dy_inv;
  amrex::Real dz_inv;

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
  on_surface_z (const int k) const noexcept
  {
    return (surface.zlo && k == dom_lo.z) || (surface.zhi && k == dom_hi.z + 1);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
  X (const int i, const int j, const int k, const amrex::Real coeff) const noexcept
  {
    bool ext_lo, ext_hi;
    ScalarDiffusionLateralExtDir<0>(bc_ptr[bc_comp], u, i, j, k, dom_lo, dom_hi,
                                    ext_lo, ext_hi);
    const bool on_surface =
      (surface.xlo && i == dom_lo.x) || (surface.xhi && i == dom_hi.x + 1);
    if (!ext_lo && !ext_hi && on_surface && prescribed.use_x_on_side) {
      return prescribed.x(i, j, k, prescribed.x_comp);
    }
    return ScalarDiffusionFlux_N<0>(
      scalar, scalar_comp, i, j, k, coeff, dx_inv,
      mf_ux(i, j, 0), mf_uy(i, j, 0), ext_lo, ext_hi);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
  Y (const int i, const int j, const int k, const amrex::Real coeff) const noexcept
  {
    bool ext_lo, ext_hi;
    ScalarDiffusionLateralExtDir<1>(bc_ptr[bc_comp], v, i, j, k, dom_lo, dom_hi,
                                    ext_lo, ext_hi);
    const bool on_surface =
      (surface.ylo && j == dom_lo.y) || (surface.yhi && j == dom_hi.y + 1);
    if (!ext_lo && !ext_hi && on_surface && prescribed.use_y_on_side) {
      return prescribed.y(i, j, k, prescribed.y_comp);
    }
    return ScalarDiffusionFlux_N<1>(
      scalar, scalar_comp, i, j, k, coeff, dy_inv,
      mf_vy(i, j, 0), mf_vx(i, j, 0), ext_lo, ext_hi);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
  Z (const int i, const int j, const int k, const amrex::Real coeff) const noexcept
  {
    const int bc_lo = bc_ptr[bc_comp].lo(2);
    const int bc_hi = bc_ptr[bc_comp].hi(2);
    const bool ext_lo = k == dom_lo.z &&
      (bc_lo == ERFBCType::ext_dir || bc_lo == ERFBCType::ext_dir_prim);
    const bool ext_hi = k == dom_hi.z + 1 &&
      (bc_hi == ERFBCType::ext_dir || bc_hi == ERFBCType::ext_dir_prim);
    if (!ext_lo && !ext_hi && on_surface_z(k)) {
      return prescribed.use_z_on_side ? prescribed.z(i, j, k, prescribed.z_comp)
                                      : amrex::Real(0.0);
    }
    return ScalarDiffusionFlux_N<2>(
      scalar, scalar_comp, i, j, k, coeff, dz_inv, amrex::Real(1.0), amrex::Real(1.0),
      ext_lo, ext_hi);
  }
};

/**
 * Component-explicit N-grid face construction. Boundary-condition selection,
 * map factors, prescribed surface fluxes and raw-flux diagnostics are explicit
 * inputs; this operation does not inspect native conserved-state identity.
 */
template <bool MultiplyMolecularByDensity, bool AddTurbulence>
inline void
BuildScalarDiffusionFluxes_N_Impl (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& u,
  const amrex::Array4<const amrex::Real>& v,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const amrex::Array4<const amrex::Real>& mf_uy,
  const amrex::Array4<const amrex::Real>& mf_vx,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const amrex::BCRec* bc_ptr,
  const int bc_comp)
{
  using namespace amrex;
  const auto coefficients = policy.coefficients;
  const auto diagnostic = policy.diagnostic;
  const int flux_comp = field.flux_comp;
  const auto xflux = field.xflux;
  const auto yflux = field.yflux;
  const auto zflux = field.zflux;
  const ScalarDiffusionFaceFlux_N face{
    field.scalar, field.scalar_comp, field.density, field.rho_comp, field.mu_turb, u, v,
    mf_ux, mf_uy, mf_vx, mf_vy, policy.prescribed, policy.surface, bc_ptr, bc_comp,
    lbound(domain), ubound(domain), cellSizeInv[0], cellSizeInv[1], cellSizeInv[2]};

  ParallelFor(surroundingNodes(bx, 0), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      face.density, face.rho_comp, face.mu_turb, coefficients, i, j, k, 1, 0, 0,
      coefficients.eddy_h_comp);
    xflux(i, j, k, flux_comp) = face.X(i, j, k, coeff);
  });

  ParallelFor(surroundingNodes(bx, 1), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      face.density, face.rho_comp, face.mu_turb, coefficients, i, j, k, 0, 1, 0,
      coefficients.eddy_h_comp);
    yflux(i, j, k, flux_comp) = face.Y(i, j, k, coeff);
  });

  ParallelFor(surroundingNodes(bx, 2), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      face.density, face.rho_comp, face.mu_turb, coefficients, i, j, k, 0, 0, 1,
      coefficients.eddy_v_comp);
    zflux(i, j, k, flux_comp) = face.Z(i, j, k, coeff);

    if (diagnostic.enabled && (diagnostic.write_on_surface || !face.on_surface_z(k))) {
      diagnostic.z(i, j, k, diagnostic.z_comp) = zflux(i, j, k, flux_comp);
    }
  });
}

/** Build all native N-grid face fluxes for any intensive scalar field. */
inline void
BuildScalarDiffusionFluxes_N (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& u,
  const amrex::Array4<const amrex::Real>& v,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const amrex::Array4<const amrex::Real>& mf_uy,
  const amrex::Array4<const amrex::Real>& mf_vx,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const amrex::BCRec* bc_ptr,
  const int bc_comp)
{
  const auto mode = policy.coefficient_mode;
  if (mode.molecular_is_kinematic) {
    if (mode.add_turbulence) {
      BuildScalarDiffusionFluxes_N_Impl<true, true>(
        bx, domain, field, policy, cellSizeInv, u, v, mf_ux, mf_uy, mf_vx,
        mf_vy, bc_ptr, bc_comp);
    } else {
      BuildScalarDiffusionFluxes_N_Impl<true, false>(
        bx, domain, field, policy, cellSizeInv, u, v, mf_ux, mf_uy, mf_vx,
        mf_vy, bc_ptr, bc_comp);
    }
  } else if (mode.add_turbulence) {
    BuildScalarDiffusionFluxes_N_Impl<false, true>(
      bx, domain, field, policy, cellSizeInv, u, v, mf_ux, mf_uy, mf_vx,
      mf_vy, bc_ptr, bc_comp);
  } else {
    BuildScalarDiffusionFluxes_N_Impl<false, false>(
      bx, domain, field, policy, cellSizeInv, u, v, mf_ux, mf_uy, mf_vx,
      mf_vy, bc_ptr, bc_comp);
  }
}

template <bool MultiplyMolecularByDensity, bool AddTurbulence>
inline void
BuildScalarDiffusionFluxes_S_Impl (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const amrex::Real dx_inv,
  const amrex::Real dy_inv,
  const amrex::Real* dz,
  const int klo,
  const int khi,
  const amrex::Array4<const amrex::Real>& u,
  const amrex::Array4<const amrex::Real>& v,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const amrex::Array4<const amrex::Real>& mf_uy,
  const amrex::Array4<const amrex::Real>& mf_vx,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const amrex::BCRec* bc_ptr,
  const int bc_comp)
{
  using namespace amrex;
  const auto dom_lo = lbound(domain);
  const auto dom_hi = ubound(domain);
  const Box xbx = surroundingNodes(bx, 0);
  const Box ybx = surroundingNodes(bx, 1);
  const Box zbx = surroundingNodes(bx, 2);
  const auto coefficients = policy.coefficients;
  const auto prescribed = policy.prescribed;
  const auto diagnostic = policy.diagnostic;
  const auto surface = policy.surface;
  const int scalar_comp = field.scalar_comp;
  const int rho_comp = field.rho_comp;
  const int flux_comp = field.flux_comp;
  const auto scalar = field.scalar;
  const auto density = field.density;
  const auto mu_turb = field.mu_turb;
  const auto xflux = field.xflux;
  const auto yflux = field.yflux;
  const auto zflux = field.zflux;

  ParallelFor(xbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, coefficients, i, j, k, 1, 0, 0,
      coefficients.eddy_h_comp);
    const bool on_surface =
      (surface.xlo && i == dom_lo.x) ||
      (surface.xhi && i == dom_hi.x + 1);
    bool ext_lo, ext_hi;
    ScalarDiffusionLateralExtDir<0>(bc_ptr[bc_comp], u, i, j, k, dom_lo, dom_hi,
                                    ext_lo, ext_hi);
    if (on_surface && prescribed.use_x_on_side) {
      xflux(i, j, k, flux_comp) = prescribed.x(i, j, k, prescribed.x_comp);
    } else {
      xflux(i, j, k, flux_comp) = ScalarDiffusionFlux_S_Horizontal<0>(
        scalar, scalar_comp, i, j, k, coeff, dx_inv, mf_ux(i, j, 0),
        ext_lo, ext_hi);
    }
  });

  ParallelFor(ybx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, coefficients, i, j, k, 0, 1, 0,
      coefficients.eddy_h_comp);
    const bool on_surface =
      (surface.ylo && j == dom_lo.y) ||
      (surface.yhi && j == dom_hi.y + 1);
    bool ext_lo, ext_hi;
    ScalarDiffusionLateralExtDir<1>(bc_ptr[bc_comp], v, i, j, k, dom_lo, dom_hi,
                                    ext_lo, ext_hi);
    if (on_surface && prescribed.use_y_on_side) {
      yflux(i, j, k, flux_comp) = prescribed.y(i, j, k, prescribed.y_comp);
    } else {
      yflux(i, j, k, flux_comp) = ScalarDiffusionFlux_S_Horizontal<1>(
        scalar, scalar_comp, i, j, k, coeff, dy_inv, mf_vy(i, j, 0),
        ext_lo, ext_hi);
    }
  });

  ParallelFor(zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, coefficients, i, j, k, 0, 0, 1,
      coefficients.eddy_v_comp);
    const bool ext_lo =
      ((bc_ptr[bc_comp].lo(2) == ERFBCType::ext_dir) ||
       (bc_ptr[bc_comp].lo(2) == ERFBCType::ext_dir_prim)) &&
      k == dom_lo.z;
    const bool ext_hi =
      ((bc_ptr[bc_comp].hi(2) == ERFBCType::ext_dir) ||
       (bc_ptr[bc_comp].hi(2) == ERFBCType::ext_dir_prim)) &&
      k == dom_hi.z + 1;
    const bool on_surface =
      (surface.zlo && k == dom_lo.z) ||
      (surface.zhi && k == dom_hi.z + 1);
    const bool periodic_z = (bc_ptr[bc_comp].lo(2) == ERFBCType::int_dir);
    const Real grad = StretchedScalarGradient(
      scalar, scalar_comp, i, j, k, dz, klo, khi, ext_lo, ext_hi, periodic_z);
    if (on_surface && prescribed.use_z_on_side) {
      zflux(i, j, k, flux_comp) = prescribed.z(i, j, k, prescribed.z_comp);
    } else if (on_surface) {
      zflux(i, j, k, flux_comp) = Real(0.0);
    } else {
      zflux(i, j, k, flux_comp) = -coeff * grad;
    }
    if (diagnostic.enabled && (diagnostic.write_on_surface || !on_surface)) {
      diagnostic.z(i, j, k, diagnostic.z_comp) = zflux(i, j, k, flux_comp);
    }
  });

  // S-grid raw horizontal fluxes are adjusted in the same separate kernels as
  // the native implementation before scaling or applying divergence.
  ParallelFor(xbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    xflux(i, j, k, flux_comp) /= mf_uy(i, j, 0);
  });
  ParallelFor(ybx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    yflux(i, j, k, flux_comp) /= mf_vx(i, j, 0);
  });
}

/** Build and map-adjust all native S-grid face fluxes for an intensive field. */
inline void
BuildScalarDiffusionFluxes_S (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const amrex::Real dx_inv,
  const amrex::Real dy_inv,
  const amrex::Real* dz,
  const int klo,
  const int khi,
  const amrex::Array4<const amrex::Real>& u,
  const amrex::Array4<const amrex::Real>& v,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const amrex::Array4<const amrex::Real>& mf_uy,
  const amrex::Array4<const amrex::Real>& mf_vx,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const amrex::BCRec* bc_ptr,
  const int bc_comp)
{
  const auto mode = policy.coefficient_mode;
  if (mode.molecular_is_kinematic) {
    if (mode.add_turbulence) {
      BuildScalarDiffusionFluxes_S_Impl<true, true>(
        bx, domain, field, policy, dx_inv, dy_inv, dz, klo, khi, u, v,
        mf_ux, mf_uy, mf_vx, mf_vy, bc_ptr, bc_comp);
    } else {
      BuildScalarDiffusionFluxes_S_Impl<true, false>(
        bx, domain, field, policy, dx_inv, dy_inv, dz, klo, khi, u, v,
        mf_ux, mf_uy, mf_vx, mf_vy, bc_ptr, bc_comp);
    }
  } else if (mode.add_turbulence) {
    BuildScalarDiffusionFluxes_S_Impl<false, true>(
      bx, domain, field, policy, dx_inv, dy_inv, dz, klo, khi, u, v,
      mf_ux, mf_uy, mf_vx, mf_vy, bc_ptr, bc_comp);
  } else {
    BuildScalarDiffusionFluxes_S_Impl<false, false>(
      bx, domain, field, policy, dx_inv, dy_inv, dz, klo, khi, u, v,
      mf_ux, mf_uy, mf_vx, mf_vy, bc_ptr, bc_comp);
  }
}

template <bool MultiplyMolecularByDensity, bool AddTurbulence>
inline void
BuildScalarDiffusionFluxes_T_Impl (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const ScalarDiffusionCoefficients& vertical_coefficients,
  const bool rotate,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& z_cc,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& u,
  const amrex::Array4<const amrex::Real>& v,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const amrex::BCRec* bc_ptr,
  const int bc_comp)
{
  using namespace amrex;
  const auto dom_lo = lbound(domain);
  const auto dom_hi = ubound(domain);
  Box xbx = surroundingNodes(bx, 0);
  Box ybx = surroundingNodes(bx, 1);
  const Box zbx = surroundingNodes(bx, 2);
  if (xbx.smallEnd(2) != dom_lo.z) xbx.growLo(2, 1);
  if (ybx.smallEnd(2) != dom_lo.z) ybx.growLo(2, 1);
  if (xbx.bigEnd(2) != dom_hi.z) xbx.growHi(2, 1);
  if (ybx.bigEnd(2) != dom_hi.z) ybx.growHi(2, 1);

  const auto coefficients = policy.coefficients;
  const auto vertical = vertical_coefficients;
  const auto prescribed = policy.prescribed;
  const auto diagnostic = policy.diagnostic;
  const auto surface = policy.surface;
  const int scalar_comp = field.scalar_comp;
  const int rho_comp = field.rho_comp;
  const int flux_comp = field.flux_comp;
  const auto scalar = field.scalar;
  const auto density = field.density;
  const auto mu_turb = field.mu_turb;
  const auto xflux = field.xflux;
  const auto yflux = field.yflux;
  const auto zflux = field.zflux;

  ParallelFor(xbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, coefficients, i, j, k, 1, 0, 0,
      coefficients.eddy_h_comp);
    const bool on_side =
      (surface.xlo && i == dom_lo.x) ||
      (surface.xhi && i == dom_hi.x + 1);
    const bool on_bottom_z =
      surface.zlo && rotate && k == dom_lo.z;

    if (on_side && prescribed.use_x_on_side) {
      xflux(i, j, k, flux_comp) = prescribed.x(i, j, k, prescribed.x_comp);
    } else if (on_bottom_z && prescribed.use_x_on_bottom_z) {
      xflux(i, j, k, flux_comp) = prescribed.x(i, j, 0, prescribed.x_comp);
    } else {
      bool ext_lo, ext_hi;
      ScalarDiffusionLateralExtDir<0>(bc_ptr[bc_comp], u, i, j, k, dom_lo,
                                      dom_hi, ext_lo, ext_hi);
      xflux(i, j, k, flux_comp) = TerrainScalarDiffusionFluxAtIFace(
        scalar, scalar_comp, coeff, i, j, k, z_nd, z_cc, cellSizeInv, mf_ux,
        ext_lo, ext_hi);
    }
  });

  ParallelFor(ybx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, coefficients, i, j, k, 0, 1, 0,
      coefficients.eddy_h_comp);
    const bool on_side =
      (surface.ylo && j == dom_lo.y) ||
      (surface.yhi && j == dom_hi.y + 1);
    const bool on_bottom_z =
      surface.zlo && rotate && k == dom_lo.z;

    if (on_side && prescribed.use_y_on_side) {
      yflux(i, j, k, flux_comp) = prescribed.y(i, j, k, prescribed.y_comp);
    } else if (on_bottom_z && prescribed.use_y_on_bottom_z) {
      yflux(i, j, k, flux_comp) = prescribed.y(i, j, 0, prescribed.y_comp);
    } else {
      bool ext_lo, ext_hi;
      ScalarDiffusionLateralExtDir<1>(bc_ptr[bc_comp], v, i, j, k, dom_lo,
                                      dom_hi, ext_lo, ext_hi);
      yflux(i, j, k, flux_comp) = TerrainScalarDiffusionFluxAtJFace(
        scalar, scalar_comp, coeff, i, j, k, z_nd, z_cc, cellSizeInv, mf_vy,
        ext_lo, ext_hi);
    }
  });

  ParallelFor(zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real coeff = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, vertical, i, j, k, 0, 0, 1,
      vertical.eddy_v_comp);
    const bool ext_lo =
      ((bc_ptr[bc_comp].lo(2) == ERFBCType::ext_dir) ||
       (bc_ptr[bc_comp].lo(2) == ERFBCType::ext_dir_prim)) &&
      k == dom_lo.z;
    const bool ext_hi =
      ((bc_ptr[bc_comp].hi(2) == ERFBCType::ext_dir) ||
       (bc_ptr[bc_comp].hi(2) == ERFBCType::ext_dir_prim)) &&
      k == dom_hi.z + 1;
    const bool on_surface =
      (surface.zlo && k == dom_lo.z) ||
      (surface.zhi && k == dom_hi.z + 1);

    const Real raw_flux = TerrainScalarDiffusionFluxAtKFace(
      scalar, scalar_comp, coeff, i, j, k, z_nd, cellSizeInv, ext_lo, ext_hi);

    if (on_surface && prescribed.use_z_on_side) {
      zflux(i, j, k, flux_comp) = prescribed.z(i, j, k, prescribed.z_comp);
    } else if (on_surface) {
      zflux(i, j, k, flux_comp) = Real(0.0);
    } else {
      zflux(i, j, k, flux_comp) = raw_flux;
    }
    if (diagnostic.enabled && (diagnostic.write_on_surface || !on_surface)) {
      diagnostic.z(i, j, k, diagnostic.z_comp) = zflux(i, j, k, flux_comp);
    }
  });
}

/**
 * Build all native terrain-grid face fluxes, including the grown horizontal
 * face regions needed by the mapped z-face transfer. The x and y faces read
 * policy.coefficients and the z faces read `vertical_coefficients` (its
 * molecular coefficient and eddy_v_comp). Each raw flux carries the
 * coefficient of its own direction before the single terrain mapping, whose
 * vertical transfer then combines both. A pass that gives every raw flux the
 * vertical coefficient does not produce that transfer, even with K_v = 0.
 */
inline void
BuildScalarDiffusionFluxes_T (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const ScalarDiffusionCoefficients& vertical_coefficients,
  const bool rotate,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& z_cc,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& u,
  const amrex::Array4<const amrex::Real>& v,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const amrex::BCRec* bc_ptr,
  const int bc_comp)
{
  const auto mode = policy.coefficient_mode;
  const auto& vertical = vertical_coefficients;
  if (mode.molecular_is_kinematic) {
    if (mode.add_turbulence) {
      BuildScalarDiffusionFluxes_T_Impl<true, true>(
        bx, domain, field, policy, vertical, rotate, z_nd, z_cc, cellSizeInv,
        u, v, mf_ux, mf_vy, bc_ptr, bc_comp);
    } else {
      BuildScalarDiffusionFluxes_T_Impl<true, false>(
        bx, domain, field, policy, vertical, rotate, z_nd, z_cc, cellSizeInv,
        u, v, mf_ux, mf_vy, bc_ptr, bc_comp);
    }
  } else if (mode.add_turbulence) {
    BuildScalarDiffusionFluxes_T_Impl<false, true>(
      bx, domain, field, policy, vertical, rotate, z_nd, z_cc, cellSizeInv,
      u, v, mf_ux, mf_vy, bc_ptr, bc_comp);
  } else {
    BuildScalarDiffusionFluxes_T_Impl<false, false>(
      bx, domain, field, policy, vertical, rotate, z_nd, z_cc, cellSizeInv,
      u, v, mf_ux, mf_vy, bc_ptr, bc_comp);
  }
}

/** As above, with policy.coefficients on every face. */
inline void
BuildScalarDiffusionFluxes_T (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const bool rotate,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& z_cc,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& u,
  const amrex::Array4<const amrex::Real>& v,
  const amrex::Array4<const amrex::Real>& mf_ux,
  const amrex::Array4<const amrex::Real>& mf_vy,
  const amrex::BCRec* bc_ptr,
  const int bc_comp)
{
  BuildScalarDiffusionFluxes_T(bx, domain, field, policy, policy.coefficients,
                               rotate, z_nd, z_cc, cellSizeInv, u, v, mf_ux, mf_vy,
                               bc_ptr, bc_comp);
}

/**
 * Materialize the canonical N-grid face transfers. N-grid x/y builder outputs
 * already carry their map-factor ratios; only the vertical flux is divided by
 * the cell-centered horizontal map-factor product.
 */
inline void
BuildScalarDiffusionMappedTransfers_N (
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& raw_x,
  const int raw_x_comp,
  const amrex::Array4<const amrex::Real>& raw_y,
  const int raw_y_comp,
  const amrex::Array4<const amrex::Real>& raw_z,
  const int raw_z_comp,
  const amrex::Array4<amrex::Real>& mapped_x,
  const int mapped_x_comp,
  const amrex::Array4<amrex::Real>& mapped_y,
  const int mapped_y_comp,
  const amrex::Array4<amrex::Real>& mapped_z,
  const int mapped_z_comp,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my)
{
  const amrex::Box xbx = amrex::surroundingNodes(bx, 0);
  const amrex::Box ybx = amrex::surroundingNodes(bx, 1);
  const amrex::Box zbx = amrex::surroundingNodes(bx, 2);
  amrex::ParallelFor(
    xbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      mapped_x(i, j, k, mapped_x_comp) =
        ScalarDiffusionMappedHorizontalTransfer(
          raw_x(i, j, k, raw_x_comp), amrex::Real(1.0));
    });
  amrex::ParallelFor(
    ybx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      mapped_y(i, j, k, mapped_y_comp) =
        ScalarDiffusionMappedHorizontalTransfer(
          raw_y(i, j, k, raw_y_comp), amrex::Real(1.0));
    });
  amrex::ParallelFor(
    zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      mapped_z(i, j, k, mapped_z_comp) =
        ScalarDiffusionMappedVerticalTransfer(
          raw_z(i, j, k, raw_z_comp), mf_mx(i, j, 0), mf_my(i, j, 0));
    });
}

/**
 * Materialize the canonical S-grid face transfers. ax/ay restore the side
 * Jacobian measure omitted by the native S-grid divergence; detJ and the
 * computational z spacing are supplied separately to the mapped divergence.
 */
inline void
BuildScalarDiffusionMappedTransfers_S (
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& raw_x,
  const int raw_x_comp,
  const amrex::Array4<const amrex::Real>& raw_y,
  const int raw_y_comp,
  const amrex::Array4<const amrex::Real>& raw_z,
  const int raw_z_comp,
  const amrex::Array4<amrex::Real>& mapped_x,
  const int mapped_x_comp,
  const amrex::Array4<amrex::Real>& mapped_y,
  const int mapped_y_comp,
  const amrex::Array4<amrex::Real>& mapped_z,
  const int mapped_z_comp,
  const amrex::Array4<const amrex::Real>& ax,
  const amrex::Array4<const amrex::Real>& ay,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my)
{
  const amrex::Box xbx = amrex::surroundingNodes(bx, 0);
  const amrex::Box ybx = amrex::surroundingNodes(bx, 1);
  const amrex::Box zbx = amrex::surroundingNodes(bx, 2);
  amrex::ParallelFor(
    xbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      mapped_x(i, j, k, mapped_x_comp) =
        ScalarDiffusionMappedHorizontalTransfer(
          raw_x(i, j, k, raw_x_comp), ax(i, j, k));
    });
  amrex::ParallelFor(
    ybx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      mapped_y(i, j, k, mapped_y_comp) =
        ScalarDiffusionMappedHorizontalTransfer(
          raw_y(i, j, k, raw_y_comp), ay(i, j, k));
    });
  amrex::ParallelFor(
    zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      mapped_z(i, j, k, mapped_z_comp) =
        ScalarDiffusionMappedVerticalTransfer(
          raw_z(i, j, k, raw_z_comp), mf_mx(i, j, 0), mf_my(i, j, 0));
    });
}

/**
 * Materialize the canonical terrain-following transfers using ERF's existing
 * face mappings and authoritative Gz construction. The lower suppression
 * switch zeros the complete lower transfer, including terrain cross terms.
 *
 * Corresponding directional inputs and outputs may alias in place, including
 * the same component. The z transfer is launched first on AMReX's ordered
 * execution stream so it reads raw x/y fluxes before the x/y mapping launches
 * can overwrite them. Cross-direction aliasing is not supported.
 *
 * For each interior z face mapped from bx, raw_x and raw_y must be valid at
 * both kface and kface-1. Thus, if bx.smallEnd(2) is above the domain bottom,
 * raw_x/raw_y must include bx.smallEnd(2)-1; if bx.bigEnd(2) is below the
 * domain top, they must include bx.bigEnd(2)+1. No outside-domain layer is
 * required at a physical bottom/top face because the Gz helper uses one-sided
 * extrapolation. Raw candidates produced by BuildScalarDiffusionFluxes_T
 * already provide this z coverage.
 */
inline void
BuildScalarDiffusionMappedTransfers_T (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const amrex::Array4<const amrex::Real>& raw_x,
  const amrex::Array4<const amrex::Real>& raw_y,
  const amrex::Array4<const amrex::Real>& raw_z,
  const int raw_flux_comp,
  const amrex::Array4<amrex::Real>& mapped_x,
  const int mapped_x_comp,
  const amrex::Array4<amrex::Real>& mapped_y,
  const int mapped_y_comp,
  const amrex::Array4<amrex::Real>& mapped_z,
  const int mapped_z_comp,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& ax,
  const amrex::Array4<const amrex::Real>& ay,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_uy,
  const amrex::Array4<const amrex::Real>& mf_my,
  const amrex::Array4<const amrex::Real>& mf_vx,
  const bool suppress_lower_surface_z_transfer,
  const bool suppress_upper_z_transfer = false)
{
  const amrex::Box xbx = amrex::surroundingNodes(bx, 0);
  const amrex::Box ybx = amrex::surroundingNodes(bx, 1);
  const amrex::Box zbx = amrex::surroundingNodes(bx, 2);
  const amrex::Array4<const amrex::Real> xflux(raw_x);
  const amrex::Array4<const amrex::Real> yflux(raw_y);
  const amrex::Array4<const amrex::Real> zflux(raw_z);
  amrex::ParallelFor(
    zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const bool suppress =
        (suppress_lower_surface_z_transfer && k == domain.smallEnd(2)) ||
        (suppress_upper_z_transfer && k == domain.bigEnd(2) + 1);
      mapped_z(i, j, k, mapped_z_comp) =
        TerrainScalarDiffusionMappedTransferAtKFace(
          i, j, k, domain, xflux, yflux, zflux, raw_flux_comp, z_nd,
          cellSizeInv, mf_mx, mf_my, suppress);
    });
  amrex::ParallelFor(xbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    mapped_x(i, j, k, mapped_x_comp) = TerrainDiffusionMappedTx(
      raw_x(i, j, k, raw_flux_comp), ax(i, j, k), mf_uy(i, j, 0));
  });
  amrex::ParallelFor(ybx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    mapped_y(i, j, k, mapped_y_comp) = TerrainDiffusionMappedTy(
      raw_y(i, j, k, raw_flux_comp), ay(i, j, k), mf_vx(i, j, 0));
  });
}

/**
 * Add the divergence of caller-supplied mapped transfers to rhs. Inputs are
 * only the accepted face arrays and the mapped cell geometry; in particular,
 * this operation cannot reconstruct a raw or terrain diffusion candidate.
 * The supplied face arrays and mapped-geometry convention are the same as
 * ApplyScalarAdvectionFluxDivergence. This diffusion operation differs in RHS
 * semantics: it accumulates -divergence into an existing RHS and leaves cells
 * with nonpositive detJ unchanged, whereas advection assigns its output and
 * zeroes such cells.
 */
inline void
ApplyScalarMappedFluxDivergence (
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& mapped_x,
  const int mapped_x_comp,
  const amrex::Array4<const amrex::Real>& mapped_y,
  const int mapped_y_comp,
  const amrex::Array4<const amrex::Real>& mapped_z,
  const int mapped_z_comp,
  const amrex::Array4<amrex::Real>& rhs,
  const int rhs_comp,
  const amrex::Array4<const amrex::Real>& detJ,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my)
{
  const amrex::Real dx_inv = cellSizeInv[0];
  const amrex::Real dy_inv = cellSizeInv[1];
  const amrex::Real dzeta_inv = cellSizeInv[2];
  amrex::ParallelFor(
    bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (detJ(i, j, k) > amrex::Real(0.0)) {
        rhs(i, j, k, rhs_comp) -= ScalarDiffusionMappedFluxDivergence(
          mapped_x(i + 1, j, k, mapped_x_comp),
          mapped_x(i, j, k, mapped_x_comp),
          mapped_y(i, j + 1, k, mapped_y_comp),
          mapped_y(i, j, k, mapped_y_comp),
          mapped_z(i, j, k + 1, mapped_z_comp),
          mapped_z(i, j, k, mapped_z_comp), dx_inv, dy_inv, dzeta_inv,
          mf_mx(i, j, 0), mf_my(i, j, 0), detJ(i, j, k));
      }
    });
}

/** Apply native terrain diffusion in one kernel, mapping each face inline. */
inline void
ApplyScalarDiffusionMappedDivergence_T (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& ax,
  const amrex::Array4<const amrex::Real>& ay,
  const amrex::Array4<const amrex::Real>& detJ,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_uy,
  const amrex::Array4<const amrex::Real>& mf_my,
  const amrex::Array4<const amrex::Real>& mf_vx,
  const bool suppress_lower_z_flux,
  const bool suppress_upper_z_flux)
{
  using namespace amrex;
  const auto dom_lo = lbound(domain);
  const auto dom_hi = ubound(domain);
  const Real dx_inv = cellSizeInv[0];
  const Real dy_inv = cellSizeInv[1];
  const Real dz_inv = cellSizeInv[2];
  const Array4<const Real> xflux(field.xflux);
  const Array4<const Real> yflux(field.yflux);
  const Array4<const Real> zflux(field.zflux);
  const auto rhs = field.rhs;
  const int flux_comp = field.flux_comp;
  const int rhs_comp = field.rhs_comp;

  ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const Real mapped_Fx_lo = TerrainDiffusionMappedTx(
      xflux(i, j, k, flux_comp), ax(i, j, k), mf_uy(i, j, 0));
    const Real mapped_Fx_hi = TerrainDiffusionMappedTx(
      xflux(i + 1, j, k, flux_comp), ax(i + 1, j, k), mf_uy(i + 1, j, 0));
    const Real mapped_Fy_lo = TerrainDiffusionMappedTy(
      yflux(i, j, k, flux_comp), ay(i, j, k), mf_vx(i, j, 0));
    const Real mapped_Fy_hi = TerrainDiffusionMappedTy(
      yflux(i, j + 1, k, flux_comp), ay(i, j + 1, k), mf_vx(i, j + 1, 0));
    const Real Gz_lo = (suppress_lower_z_flux && k == dom_lo.z)
                         ? Real(0.0)
                         : TerrainScalarDiffusionGzAtKFace(
                             i, j, k, domain, xflux, yflux, zflux, flux_comp,
                             z_nd, cellSizeInv, mf_mx, mf_my);
    const Real Gz_hi = (suppress_upper_z_flux && k == dom_hi.z)
                         ? Real(0.0)
                         : TerrainScalarDiffusionGzAtKFace(
                             i, j, k + 1, domain, xflux, yflux, zflux, flux_comp,
                             z_nd, cellSizeInv, mf_mx, mf_my);
    const Real mfsq = mf_mx(i, j, 0) * mf_my(i, j, 0);
    const Real stateContrib = TerrainDiffusionDivergence_T(
      mapped_Fx_hi, mapped_Fx_lo, mapped_Fy_hi, mapped_Fy_lo, Gz_hi, Gz_lo,
      dx_inv, dy_inv, dz_inv, mfsq, detJ(i, j, k));
    rhs(i, j, k, rhs_comp) -= stateContrib;
  });
}

/**
 * Apply the conservative N-grid divergence to a separately selected RHS
 * component. Face scratch is component-selected independently in each view.
 */
inline void
ApplyScalarDiffusionFluxDivergence_N (
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& xflux,
  const amrex::Array4<const amrex::Real>& yflux,
  const amrex::Array4<const amrex::Real>& raw_Fz,
  const int flux_comp,
  const amrex::Array4<amrex::Real>& rhs,
  const int rhs_comp,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my)
{
  const amrex::Real dx_inv = cellSizeInv[0];
  const amrex::Real dy_inv = cellSizeInv[1];
  const amrex::Real dz_inv = cellSizeInv[2];
  amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const amrex::Real mfsq = mf_mx(i, j, 0) * mf_my(i, j, 0);
    rhs(i, j, k, rhs_comp) -=
      (xflux(i + 1, j, k, flux_comp) - xflux(i, j, k, flux_comp)) * dx_inv *
        mfsq +
      (yflux(i, j + 1, k, flux_comp) - yflux(i, j, k, flux_comp)) * dy_inv *
        mfsq +
      (raw_Fz(i, j, k + 1, flux_comp) - raw_Fz(i, j, k, flux_comp)) * dz_inv;
  });
}

/** S-grid conservative divergence; vertical cell width is the receiver's dz[k].
 */
inline void
ApplyScalarDiffusionFluxDivergence_S (
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& xflux,
  const amrex::Array4<const amrex::Real>& yflux,
  const amrex::Array4<const amrex::Real>& raw_Fz,
  const int flux_comp,
  const amrex::Array4<amrex::Real>& rhs,
  const int rhs_comp,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my,
  const amrex::Real dx_inv,
  const amrex::Real dy_inv,
  const amrex::Real* dz)
{
  amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const amrex::Real mfsq = mf_mx(i, j, 0) * mf_my(i, j, 0);
    const amrex::Real dzk_inv = amrex::Real(1.0) / dz[k];
    const amrex::Real stateContrib =
      (xflux(i + 1, j, k, flux_comp) - xflux(i, j, k, flux_comp)) * dx_inv *
        mfsq +
      (yflux(i, j + 1, k, flux_comp) - yflux(i, j, k, flux_comp)) * dy_inv *
        mfsq +
      (raw_Fz(i, j, k + 1, flux_comp) - raw_Fz(i, j, k, flux_comp)) * dzk_inv;
    rhs(i, j, k, rhs_comp) -= stateContrib;
  });
}

/**
 * erf.implicit_terrain_metric: the implicit vertical solve also takes the compact
 * terrain-metric flux -K_h M_s dphi/dz (ERF_TerrainImplicitMetric.H) on the interior
 * zeta faces, so add implicit_fac * K_h M_s dphi/dz to the explicit raw F_z there.  K_h
 * is the horizontal coefficient of the x/y fluxes, averaged to the z face; the bottom and
 * top faces, which carry the boundary condition, are left alone.
 */
template <bool MultiplyMolecularByDensity, bool AddTurbulence>
inline void
SubtractTerrainMetricImplicitPart_T_Impl (
  const amrex::Box& zbx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionCoefficients& coefficients,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my,
  const amrex::Real implicit_fac)
{
  using namespace amrex;
  const int dom_klo = domain.smallEnd(2);
  const int dom_khi = domain.bigEnd(2);
  const auto scalar = field.scalar;
  const auto density = field.density;
  const auto mu_turb = field.mu_turb;
  const auto zflux = field.zflux;
  const int scalar_comp = field.scalar_comp;
  const int rho_comp = field.rho_comp;
  const int flux_comp = field.flux_comp;
  ParallelFor(zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    if (!TerrainMetricImplicitFace(k, dom_klo, dom_khi)) { return; }
    const Real kh = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, coefficients, i, j, k, 0, 0, 1,
      coefficients.eddy_h_comp);
    const Real h_zeta = Compute_h_zeta_AtKface(i, j, k, cellSizeInv, z_nd);
    const Real grad_z = (cellSizeInv[2] / h_zeta) *
      (scalar(i, j, k, scalar_comp) - scalar(i, j, k - 1, scalar_comp));
    const Real metric = TerrainMetricScalarFactor(
      Compute_h_xi_AtKface(i, j, k, cellSizeInv, z_nd),
      Compute_h_eta_AtKface(i, j, k, cellSizeInv, z_nd),
      mf_mx(i, j, 0), mf_my(i, j, 0));
    zflux(i, j, k, flux_comp) += implicit_fac * kh * metric * grad_z;
  });
}

/** Dispatch SubtractTerrainMetricImplicitPart_T_Impl on the coefficient mode. */
inline void
SubtractTerrainMetricImplicitPart_T (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my,
  const amrex::Real implicit_fac)
{
  const amrex::Box zbx = amrex::surroundingNodes(bx, 2);
  const auto mode = policy.coefficient_mode;
  if (mode.molecular_is_kinematic) {
    if (mode.add_turbulence) {
      SubtractTerrainMetricImplicitPart_T_Impl<true, true>(
        zbx, domain, field, policy.coefficients, z_nd, cellSizeInv, mf_mx, mf_my, implicit_fac);
    } else {
      SubtractTerrainMetricImplicitPart_T_Impl<true, false>(
        zbx, domain, field, policy.coefficients, z_nd, cellSizeInv, mf_mx, mf_my, implicit_fac);
    }
  } else if (mode.add_turbulence) {
    SubtractTerrainMetricImplicitPart_T_Impl<false, true>(
      zbx, domain, field, policy.coefficients, z_nd, cellSizeInv, mf_mx, mf_my, implicit_fac);
  } else {
    SubtractTerrainMetricImplicitPart_T_Impl<false, false>(
      zbx, domain, field, policy.coefficients, z_nd, cellSizeInv, mf_mx, mf_my, implicit_fac);
  }
}

/** Scale only raw F_z for the explicit integration fraction. */
inline void
ScaleScalarDiffusionVerticalFlux (
  const amrex::Box& zbx,
  const amrex::Array4<amrex::Real>& raw_Fz,
  const int flux_comp,
  const amrex::Real explicit_fac)
{
  amrex::ParallelFor(zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    raw_Fz(i, j, k, flux_comp) *= explicit_fac;
  });
}

/**
 * Add the nonlocal PBL countergradient flux +rhoAlpha * gamma to raw F_z on interior
 * z/zeta faces (dom_klo < k <= dom_khi).  Because gamma does not depend on the unknown
 * scalar, the full flux (factor 1) is added here in the explicit vertical flux rather
 * than split across the implicit vertical solve and reflux reconstruction.
 *
 * Domain bottom and top faces carry no countergradient flux (surface layer / BC below,
 * lid above), and a closed immersed wall face (wall_face == 0) carries none either;
 * nonzero wall_face values on the face above a partial wall cell are finite-difference
 * derivative spacing factors (dz/dz_eff) and do not scale this non-derivative flux.
 */
template <bool MultiplyMolecularByDensity, bool AddTurbulence>
inline void
AddScalarCountergradientVerticalFlux_Impl (
  const amrex::Box& zbx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionCoefficients& coefficients,
  const int eddy_cg_comp,
  const amrex::Array4<const amrex::Real>& wall_face)
{
  using namespace amrex;
  const int dom_klo = domain.smallEnd(2);
  const int dom_khi = domain.bigEnd(2);
  const auto density = field.density;
  const auto mu_turb = field.mu_turb;
  const auto zflux = field.zflux;
  const int rho_comp = field.rho_comp;
  const int flux_comp = field.flux_comp;
  ParallelFor(zbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    if (k <= dom_klo || k > dom_khi) { return; }
    if (wall_face && wall_face.contains(i, j, k) && wall_face(i, j, k) == Real(0.0)) {
      return;
    }
    const Real rhoAlpha = ScalarDiffusionFaceCoefficient<
      MultiplyMolecularByDensity, AddTurbulence>(
      density, rho_comp, mu_turb, coefficients, i, j, k, 0, 0, 1,
      coefficients.eddy_v_comp);
    const Real gam_face = Real(0.5) *
      (mu_turb(i, j, k, eddy_cg_comp) + mu_turb(i, j, k - 1, eddy_cg_comp));
    zflux(i, j, k, flux_comp) += rhoAlpha * gam_face;
  });
}

/** Dispatch AddScalarCountergradientVerticalFlux_Impl on the coefficient mode. */
inline void
AddScalarCountergradientVerticalFlux (
  const amrex::Box& zbx,
  const amrex::Box& domain,
  const ScalarDiffusionFieldViews& field,
  const ScalarDiffusionFluxPolicy& policy,
  const int eddy_cg_comp,
  const amrex::Array4<const amrex::Real>& wall_face = {})
{
  if (!field.mu_turb) { return; }
  const auto mode = policy.coefficient_mode;
  if (mode.molecular_is_kinematic) {
    if (mode.add_turbulence) {
      AddScalarCountergradientVerticalFlux_Impl<true, true>(
        zbx, domain, field, policy.coefficients, eddy_cg_comp, wall_face);
    } else {
      AddScalarCountergradientVerticalFlux_Impl<true, false>(
        zbx, domain, field, policy.coefficients, eddy_cg_comp, wall_face);
    }
  } else if (mode.add_turbulence) {
    AddScalarCountergradientVerticalFlux_Impl<false, true>(
      zbx, domain, field, policy.coefficients, eddy_cg_comp, wall_face);
  } else {
    AddScalarCountergradientVerticalFlux_Impl<false, false>(
      zbx, domain, field, policy.coefficients, eddy_cg_comp, wall_face);
  }
}


/**
 * Face views into which the diffusive fluxes of each component are accumulated for refluxing,
 * indexed by state component, in the convention of the advective fluxes the flux registers
 * hold: a state update of -(m_x m_y / detJ) div F.  Null when nothing is refluxed.
 */
using ScalarDiffusionRefluxViews = amrex::GpuArray<const amrex::Array4<amrex::Real>, AMREX_SPACEDIM>;

/**
 * Add the diffusive face fluxes of one component on a flat mesh to the reflux face views.
 * ApplyScalarDiffusionFluxDivergence_N applies -(m^2 (dFx/dx + dFy/dy) + dFz/dz), so in the
 * advective convention the fluxes are Fx, Fy and Fz / m^2 (m^2 is per column, so it is the
 * same on both sides of a z face).
 */
inline void
AddScalarDiffusionRefluxFluxes_N (
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& xflux,
  const amrex::Array4<const amrex::Real>& yflux,
  const amrex::Array4<const amrex::Real>& zflux,
  const int flux_comp,
  const ScalarDiffusionRefluxViews& reflux,
  const int state_comp,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my)
{
  amrex::ParallelFor(amrex::surroundingNodes(bx, 0), amrex::surroundingNodes(bx, 1),
                     amrex::surroundingNodes(bx, 2),
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[0](i, j, k, state_comp) += xflux(i, j, k, flux_comp);
    },
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[1](i, j, k, state_comp) += yflux(i, j, k, flux_comp);
    },
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[2](i, j, k, state_comp) += zflux(i, j, k, flux_comp) / (mf_mx(i, j, 0) * mf_my(i, j, 0));
    });
}

/**
 * As AddScalarDiffusionRefluxFluxes_N, on a vertically stretched mesh: there detJ = dz[k] / dz,
 * and ApplyScalarDiffusionFluxDivergence_S applies -(m^2 (dFx/dx + dFy/dy) + dFz/dz[k]), so the
 * fluxes are detJ Fx, detJ Fy and Fz / m^2.
 */
inline void
AddScalarDiffusionRefluxFluxes_S (
  const amrex::Box& bx,
  const amrex::Array4<const amrex::Real>& xflux,
  const amrex::Array4<const amrex::Real>& yflux,
  const amrex::Array4<const amrex::Real>& zflux,
  const int flux_comp,
  const ScalarDiffusionRefluxViews& reflux,
  const int state_comp,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my,
  const amrex::Real* dz,
  const amrex::Real dz_inv)
{
  amrex::ParallelFor(amrex::surroundingNodes(bx, 0), amrex::surroundingNodes(bx, 1),
                     amrex::surroundingNodes(bx, 2),
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[0](i, j, k, state_comp) += dz[k] * dz_inv * xflux(i, j, k, flux_comp);
    },
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[1](i, j, k, state_comp) += dz[k] * dz_inv * yflux(i, j, k, flux_comp);
    },
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[2](i, j, k, state_comp) += zflux(i, j, k, flux_comp) / (mf_mx(i, j, 0) * mf_my(i, j, 0));
    });
}

/**
 * As AddScalarDiffusionRefluxFluxes_N, on a terrain-following mesh:
 * ApplyScalarDiffusionMappedDivergence_T applies -(1/detJ)(m^2 (dTx/dx + dTy/dy) + dGz/dzeta)
 * with the mapped transfers Tx, Ty and the vertical transfer Gz, so the fluxes are Tx, Ty and
 * Gz / m^2.  suppress_lower_z_flux and suppress_upper_z_flux must be what that divergence was
 * given.
 */
inline void
AddScalarDiffusionRefluxFluxes_T (
  const amrex::Box& bx,
  const amrex::Box& domain,
  const amrex::Array4<const amrex::Real>& xflux,
  const amrex::Array4<const amrex::Real>& yflux,
  const amrex::Array4<const amrex::Real>& zflux,
  const int flux_comp,
  const ScalarDiffusionRefluxViews& reflux,
  const int state_comp,
  const amrex::Array4<const amrex::Real>& z_nd,
  const amrex::Array4<const amrex::Real>& ax,
  const amrex::Array4<const amrex::Real>& ay,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
  const amrex::Array4<const amrex::Real>& mf_mx,
  const amrex::Array4<const amrex::Real>& mf_my,
  const amrex::Array4<const amrex::Real>& mf_uy,
  const amrex::Array4<const amrex::Real>& mf_vx,
  const bool suppress_lower_z_flux,
  const bool suppress_upper_z_flux)
{
  const int dom_klo = domain.smallEnd(2);
  const int dom_khi = domain.bigEnd(2);
  amrex::ParallelFor(amrex::surroundingNodes(bx, 0), amrex::surroundingNodes(bx, 1),
                     amrex::surroundingNodes(bx, 2),
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[0](i, j, k, state_comp) +=
        TerrainDiffusionMappedTx(xflux(i, j, k, flux_comp), ax(i, j, k), mf_uy(i, j, 0));
    },
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      reflux[1](i, j, k, state_comp) +=
        TerrainDiffusionMappedTy(yflux(i, j, k, flux_comp), ay(i, j, k), mf_vx(i, j, 0));
    },
    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const amrex::Real Gz = ((suppress_lower_z_flux && k == dom_klo) ||
                              (suppress_upper_z_flux && k == dom_khi + 1))
                           ? amrex::Real(0.0)
                           : TerrainScalarDiffusionGzAtKFace(i, j, k, domain, xflux, yflux, zflux,
                                                             flux_comp, z_nd, cellSizeInv,
                                                             mf_mx, mf_my);
      reflux[2](i, j, k, state_comp) += Gz / (mf_mx(i, j, 0) * mf_my(i, j, 0));
    });
}

#endif // ERF_SCALAR_DIFFUSION_H_
