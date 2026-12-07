/**
 * \file ERF_TerrainPoisson_3D_K.H
 */
#ifndef ERF_TERRAINPOISSON_3D_K_H_
#define ERF_TERRAINPOISSON_3D_K_H_

#include <AMReX_FArrayBox.H>
#include "ERF_NumericalConstants.H"

/**
 * Bits of the mask taken by the terrain Poisson kernels.
 *
 * tp_face_*: a face of the solve region whose flux is zero (TerrainPoisson masks the Neumann
 * faces of its region).  Such an x- or y-face also contributes nothing to the z-face fluxes of
 * the cells next to it: those hold the gradient at constant height on the x- and y-faces either
 * side, which is zero as a whole on a Neumann face (the mirrored ghost cell alone would zero
 * its d(phi)/d(xi) but keep its slope term; erf-model/ERF#5522).
 *
 * tp_ext_zlo, tp_ext_zhi: the ghost cell below the bottom (above the top) of the region is
 * extrapolated linearly (TerrainPoisson::apply_bcs).  The slope term of the x- and y-face
 * fluxes on the edge that lies on that face is then the difference of the two cells inside,
 * and it is divided by the distance between their centers (h_zeta of the next edge inside)
 * rather than by h_zeta at the boundary node, which is the height of the boundary cell or
 * depends on the ghost node beyond the face.  On a mesh stretched in z the two differ
 * (erf-model/ERF#5522); amrex::MLTerrainPoisson does the same.  TerrainPoisson sets each of
 * these bits only for a face whose z-face flux is zero (the ground, k = 0, or a face with
 * tp_face_zlo or tp_face_zhi); terrpoisson_adotx relies on that.
 */
enum TerrainPoissonFaceBit : int {
    tp_face_xlo = 1, tp_face_xhi = 2,
    tp_face_ylo = 4, tp_face_yhi = 8,
    tp_face_zlo = 16, tp_face_zhi = 32,
    tp_ext_zlo = 64, tp_ext_zhi = 128
};

/**
 * The square of a face map factor, or one when no map factors are given.
 *
 * @tparam T Real-valued array type
 * @param mf Face map factor (two-dimensional), or a null Array4
 * @param i x-index of the face
 * @param j y-index of the face
 * @return mf(i,j)^2, or one
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T terrpoisson_mf2 (amrex::Array4<T const> const& mf, int i, int j) noexcept
{
    if (!mf) { return T(1); }
    const T m = mf(i,j,0);
    return m*m;
}

/**
 * Compute the x-face terrain Poisson flux.
 *
 * @tparam T Real-valued array and spacing type
 * @param i x-index of the x-face
 * @param j y-index of the x-face
 * @param k z-index of the x-face
 * @param sol Cell-centered solution field
 * @param zp Node-centered physical height field
 * @param dxinv Inverse x grid spacing
 * @param dlo Low corner of the solve region (used with zf)
 * @param dhi High corner of the solve region (used with zf)
 * @param zf Mask (sum of TerrainPoissonFaceBit values); only tp_ext_zlo and tp_ext_zhi are
 *        used here: the edge on such a face takes h_zeta from the next edge inside
 * @return x-face flux for the terrain Poisson operator (not set to zero on a masked face)
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T terrpoisson_flux_x (int i, int j, int k,
                      amrex::Array4<T const> const& sol,
                      amrex::Array4<T const> const& zp,
                      T dxinv,
                      amrex::Dim3 const& dlo = amrex::Dim3{0,0,0},
                      amrex::Dim3 const& dhi = amrex::Dim3{0,0,0},
                      int zf = 0) noexcept
{
    using amrex::Real;

    // z-nodes of the edges whose h_zeta divides the slope terms: the edge itself, or the next
    // one inside where the edge lies on a face with an extrapolated ghost cell (tp_ext_*)
    const int ku = ((zf & tp_ext_zhi) && k == dhi.z) ? k   : k+1;
    const int kl = ((zf & tp_ext_zlo) && k == dlo.z) ? k+1 : k;

    Real h_xi, h_zeta;

    // On x-face
    Real px_lo = (sol(i,j,k) - sol(i-1,j,k)) * dxinv;

    // On y-edges
    Real pz_lo_md_hi  = myhalf * ( sol(i,j,k+1) + sol(i-1,j,k+1)
                                     -sol(i,j,k  ) - sol(i-1,j,k  ) );
         h_xi         = fourth * ( zp(i+1,j  ,k+1) - zp(i-1,j  ,k+1)
                                      +zp(i+1,j+1,k+1) - zp(i-1,j+1,k+1) ) * dxinv;
         h_zeta       = fourth * ( zp(i,j  ,ku+1) - zp(i  ,j  ,ku-1)
                                      +zp(i,j+1,ku+1) - zp(i  ,j+1,ku-1) );
         pz_lo_md_hi *= h_xi / h_zeta;

    // On y-edges
    Real pz_lo_md_lo  = myhalf * ( sol(i,j,k  ) + sol(i-1,j,k  )
                                     -sol(i,j,k-1) - sol(i-1,j,k-1) );

         h_xi         = fourth * ( zp(i+1,j  ,k  ) - zp(i-1,j  ,k  )
                                      +zp(i+1,j+1,k  ) - zp(i-1,j+1,k  ) ) * dxinv;
         h_zeta       = fourth * ( zp(i,j  ,kl+1) - zp(i  ,j  ,kl-1)
                                      +zp(i,j+1,kl+1) - zp(i  ,j+1,kl-1) );
         pz_lo_md_lo *= h_xi / h_zeta;

    // On x-face
    px_lo -= myhalf * ( pz_lo_md_hi + pz_lo_md_lo );

    return -px_lo;
}

/**
 * Compute the y-face terrain Poisson flux.
 *
 * @tparam T Real-valued array and spacing type
 * @param i x-index of the y-face
 * @param j y-index of the y-face
 * @param k z-index of the y-face
 * @param sol Cell-centered solution field
 * @param zp Node-centered physical height field
 * @param dyinv Inverse y grid spacing
 * @param dlo Low corner of the solve region (used with zf)
 * @param dhi High corner of the solve region (used with zf)
 * @param zf Mask (sum of TerrainPoissonFaceBit values); only tp_ext_zlo and tp_ext_zhi are
 *        used here: the edge on such a face takes h_zeta from the next edge inside
 * @return y-face flux for the terrain Poisson operator (not set to zero on a masked face)
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T terrpoisson_flux_y (int i, int j, int k,
                      amrex::Array4<T const> const& sol,
                      amrex::Array4<T const> const& zp,
                      T dyinv,
                      amrex::Dim3 const& dlo = amrex::Dim3{0,0,0},
                      amrex::Dim3 const& dhi = amrex::Dim3{0,0,0},
                      int zf = 0) noexcept
{
    using amrex::Real;

    // z-nodes of the edges whose h_zeta divides the slope terms: the edge itself, or the next
    // one inside where the edge lies on a face with an extrapolated ghost cell (tp_ext_*)
    const int ku = ((zf & tp_ext_zhi) && k == dhi.z) ? k   : k+1;
    const int kl = ((zf & tp_ext_zlo) && k == dlo.z) ? k+1 : k;

    Real h_eta, h_zeta;

    Real py_lo = (sol(i,j,k) - sol(i,j-1,k)) * dyinv;

    // On x-edges
    Real pz_md_lo_hi  = myhalf * ( sol(i,j,k+1) + sol(i,j-1,k+1)
                                     -sol(i,j,k  ) - sol(i,j-1,k  ) );
         h_eta        = fourth * ( zp(i  ,j+1,k+1) - zp(i  ,j-1,k+1)
                                      +zp(i+1,j+1,k+1) - zp(i+1,j-1,k+1) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j,ku+1) - zp(i  ,j  ,ku-1)
                                      +zp(i+1,j,ku+1) - zp(i+1,j  ,ku-1) );
         pz_md_lo_hi *= h_eta/ h_zeta;

    // On x-edges
    Real pz_md_lo_lo  = myhalf * ( sol(i,j,k  ) + sol(i,j-1,k  )
                                     -sol(i,j,k-1) - sol(i,j-1,k-1) );

         h_eta        = fourth * ( zp(i  ,j+1,k  ) - zp(i  ,j-1,k  )
                                      +zp(i+1,j+1,k  ) - zp(i+1,j-1,k  ) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j,kl+1) - zp(i  ,j  ,kl-1)
                                      +zp(i+1,j,kl+1) - zp(i+1,j  ,kl-1) );
         pz_md_lo_lo *= h_eta/ h_zeta;

    // On y-face
    py_lo -= myhalf * ( pz_md_lo_hi + pz_md_lo_lo );
    return -py_lo;
}

/**
 * Compute the z-face terrain Poisson flux.
 *
 * @tparam T Real-valued array and spacing type
 * @param i x-index of the z-face
 * @param j y-index of the z-face
 * @param k z-index of the z-face
 * @param sol Cell-centered solution field
 * @param zp Node-centered physical height field
 * @param dxinv Inverse x grid spacing
 * @param dyinv Inverse y grid spacing
 * @param mf_ux Map factor m_x on x-faces (null: one)
 * @param mf_vy Map factor m_y on y-faces (null: one)
 * @param dlo Low corner of the solve region (used with zf)
 * @param dhi High corner of the solve region (used with zf)
 * @param zf Mask (sum of TerrainPoissonFaceBit values); only the x- and y-face bits are used
 *        here: a masked x- or y-face next to the cell column contributes nothing
 * @return z-face flux for the terrain Poisson operator (not set to zero on a masked z-face)
 *
 * The flux is the correction to Omega = w - m_x h_xi u - m_y h_eta v (OmegaFromW): with the
 * lateral corrections m_x G_x phi and m_y G_y phi, the slope terms carry m_x^2 and m_y^2,
 * so that the w recovered from Omega has the correction (1/h_zeta) d(phi)/d(zeta).
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T terrpoisson_flux_z (int i, int j, int k,
                      amrex::Array4<T const> const& sol,
                      amrex::Array4<T const> const& zp,
                      T dxinv, T dyinv,
                      amrex::Array4<T const> const& mf_ux = {},
                      amrex::Array4<T const> const& mf_vy = {},
                      amrex::Dim3 const& dlo = amrex::Dim3{0,0,0},
                      amrex::Dim3 const& dhi = amrex::Dim3{0,0,0},
                      int zf = 0) noexcept
{
    using amrex::Real;

    Real h_xi, h_eta, h_zeta;

    // On z-face
    Real pz_lo = (sol(i,j,k  ) - sol(i,j,k-1));
    Real hzeta_inv_on_zlo = amrex::Real(8.0) / ( (zp(i,j,k+1) + zp(i+1,j,k+1) + zp(i,j+1,k+1) + zp(i+1,j+1,k+1))
                                   -(zp(i,j,k-1) + zp(i+1,j,k-1) + zp(i,j+1,k-1) + zp(i+1,j+1,k-1)) );
    pz_lo *= hzeta_inv_on_zlo;

    // On corners
    Real px_hi_md_lo = myhalf * ( sol(i+1,j  ,k  ) - sol(i  ,j  ,k  )
                                    +sol(i+1,j  ,k-1) - sol(i  ,j  ,k-1)) * dxinv;
    Real px_lo_md_lo = myhalf * ( sol(i  ,j  ,k  ) - sol(i-1,j  ,k  )
                                    +sol(i  ,j  ,k-1) - sol(i-1,j  ,k-1)) * dxinv;
    Real py_md_hi_lo = myhalf * ( sol(i  ,j+1,k  ) - sol(i  ,j  ,k  )
                                    +sol(i  ,j+1,k-1) - sol(i  ,j  ,k-1)) * dyinv;
    Real py_md_lo_lo = myhalf * ( sol(i  ,j  ,k  ) - sol(i  ,j-1,k  )
                                    +sol(i  ,j  ,k-1) - sol(i  ,j-1,k-1)) * dyinv;

    // On y-edges
    Real pz_hi_md_lo  = myhalf * ( sol(i+1,j,k  ) + sol(i,j,k  )
                                     -sol(i+1,j,k-1) - sol(i,j,k-1) );
         h_xi         = fourth * ( zp(i+2,j  ,k  ) - zp(i  ,j  ,k  )
                                      +zp(i+2,j+1,k  ) - zp(i  ,j+1,k  ) ) * dxinv;
         h_zeta       = fourth * ( zp(i+1,j  ,k+1) - zp(i+1,j  ,k-1)
                                      +zp(i+1,j+1,k+1) - zp(i+1,j+1,k-1) );
         pz_hi_md_lo *= h_xi / h_zeta;

    // On y-edges
    Real pz_lo_md_lo  = myhalf * ( sol(i,j,k  ) + sol(i-1,j,k  )
                                     -sol(i,j,k-1) - sol(i-1,j,k-1) );
         h_xi         = fourth * ( zp(i+1,j  ,k  ) - zp(i-1,j  ,k  )
                                      +zp(i+1,j+1,k  ) - zp(i-1,j+1,k  ) ) * dxinv;
         h_zeta       = fourth * ( zp(i,j  ,k+1) - zp(i  ,j  ,k-1)
                                      +zp(i,j+1,k+1) - zp(i  ,j+1,k-1) );
         pz_lo_md_lo *= h_xi / h_zeta;

    // On x-edges
    Real pz_md_hi_lo  = myhalf * ( sol(i,j+1,k  ) + sol(i,j,k  )
                                     -sol(i,j+1,k-1) - sol(i,j,k-1) );
         h_eta        = fourth * ( zp(i  ,j+2,k  ) - zp(i  ,j  ,k  )
                                      +zp(i+1,j+2,k  ) - zp(i+1,j  ,k  ) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j+1,k+1) - zp(i  ,j+1,k-1)
                                      +zp(i+1,j+1,k+1) - zp(i+1,j+1,k-1) );
         pz_md_hi_lo *= h_eta/ h_zeta;

    // On x-edges
    Real pz_md_lo_lo  = myhalf * ( sol(i,j,k  ) + sol(i,j-1,k  )
                                     -sol(i,j,k-1) - sol(i,j-1,k-1) );
         h_eta        = fourth * ( zp(i  ,j+1,k  ) - zp(i  ,j-1,k  )
                                      +zp(i+1,j+1,k  ) - zp(i+1,j-1,k  ) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j,k+1) - zp(i  ,j  ,k-1)
                                      +zp(i+1,j,k+1) - zp(i+1,j  ,k-1) );
         pz_md_lo_lo *= h_eta/ h_zeta;

    // On z-face
    Real h_xi_on_zlo  = myhalf * (zp(i+1,j+1,k) + zp(i+1,j,k) - zp(i,j+1,k) - zp(i,j,k)) * dxinv;
    Real h_eta_on_zlo = myhalf * (zp(i+1,j+1,k) + zp(i,j+1,k) - zp(i+1,j,k) - zp(i,j,k)) * dyinv;

    // m_x^2 on the x-faces and m_y^2 on the y-faces either side, as in OmegaFromW (grouped
    // as without them, so that unit map factors give the same answer bit for bit)
    Real mx2_hi = terrpoisson_mf2(mf_ux, i+1, j  );
    Real mx2_lo = terrpoisson_mf2(mf_ux, i  , j  );
    Real my2_hi = terrpoisson_mf2(mf_vy, i  , j+1);
    Real my2_lo = terrpoisson_mf2(mf_vy, i  , j  );

    // A masked x- or y-face of the region contributes nothing (see TerrainPoissonFaceBit)
    if ((zf & tp_face_xhi) && i == dhi.x) { mx2_hi = zero; }
    if ((zf & tp_face_xlo) && i == dlo.x) { mx2_lo = zero; }
    if ((zf & tp_face_yhi) && j == dhi.y) { my2_hi = zero; }
    if ((zf & tp_face_ylo) && j == dlo.y) { my2_lo = zero; }

    pz_lo -= myhalf * h_xi_on_zlo  * ( (mx2_hi * px_hi_md_lo + mx2_lo * px_lo_md_lo) - (mx2_hi * pz_hi_md_lo + mx2_lo * pz_lo_md_lo) );
    pz_lo -= myhalf * h_eta_on_zlo * ( (my2_hi * py_md_hi_lo + my2_lo * py_md_lo_lo) - (my2_hi * pz_md_hi_lo + my2_lo * pz_md_lo_lo) );

    if (k == 0) pz_lo = zero;

    return -pz_lo;
}

/**
 * Apply the terrain Poisson matrix to a cell-centered field.
 *
 * @tparam T Real-valued array and spacing type
 * @param i x-index of the cell
 * @param j y-index of the cell
 * @param k z-index of the cell
 * @param y Destination operator result
 * @param x Source solution field
 * @param ax Terrain metric coefficient on x-faces
 * @param ay Terrain metric coefficient on y-faces
 * @param az Terrain metric coefficient on z-faces
 * @param dJ Cell-centered Jacobian determinant
 * @param zp Node-centered physical height field
 * @param dxinv Inverse x grid spacing
 * @param dyinv Inverse y grid spacing
 * @param dzinv Inverse z grid spacing
 * @param dlo Low corner of the solve region (used with zf)
 * @param dhi High corner of the solve region (used with zf)
 * @param zf Mask (sum of TerrainPoissonFaceBit values): the faces of the region whose flux
 *        is zero, and the z-faces with an extrapolated ghost cell; 0, the default, keeps
 *        every face flux and takes h_zeta at every edge from its own nodes
 * @param mf_ux Map factor m_x on x-faces (null: one), for the z-face fluxes as in terrpoisson_flux_z
 * @param mf_vy Map factor m_y on y-faces (null: one)
 *
 * A masked face is a Neumann face of the solve region: a face of the region inside the domain
 * (a coarse/fine face of a refined level) or a Neumann (wall, inflow) face of the domain.  The
 * ghost cell that TerrainPoisson::apply_bcs fills (an even mirror on the lateral faces, linear
 * extrapolation at the bottom and at a Neumann top) does not make the whole flux through such a
 * face zero on sloping terrain, so the face would let correction through; with the face masked
 * the whole flux through it is zero, as in AMReX's MLTerrainPoisson.  Faces outside the mask
 * are untouched, bit for bit.
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void terrpoisson_adotx (int i, int j, int k, amrex::Array4<T> const& y,
                        amrex::Array4<T const> const& x,
                        amrex::Array4<T const> const& ax,
                        amrex::Array4<T const> const& ay,
                        amrex::Array4<T const> const& az,
                        amrex::Array4<T const> const& dJ,
                        amrex::Array4<T const> const& zp,
                        T dxinv, T dyinv, T dzinv,
                        amrex::Dim3 const& dlo = amrex::Dim3{0,0,0},
                        amrex::Dim3 const& dhi = amrex::Dim3{0,0,0},
                        int zf = 0,
                        amrex::Array4<T const> const& mf_ux = {},
                        amrex::Array4<T const> const& mf_vy = {}) noexcept
{
    using amrex::Real;
    Real h_xi, h_eta, h_zeta;

    // z-nodes of the edges whose h_zeta divides the slope terms: the edge itself, or the next
    // one inside where the edge lies on a face with an extrapolated ghost cell (tp_ext_*)
    const int ku = ((zf & tp_ext_zhi) && k == dhi.z) ? k   : k+1;
    const int kl = ((zf & tp_ext_zlo) && k == dlo.z) ? k+1 : k;

#if 1
    // *********************************************************
    // Hi x-face
    // *********************************************************
    // On x-face
    Real px_hi = (x(i+1,j,k) - x(i,j,k)) * dxinv;

    // On y-edges
    Real pz_hi_md_hi  = myhalf  * (  x(i+1,j  ,k+1) +  x(i  ,j  ,k+1)
                                    -x(i+1,j  ,k  ) -  x(i  ,j  ,k  ) );
         h_xi         = fourth * ( zp(i+2,j  ,k+1) - zp(i  ,j  ,k+1)
                                  +zp(i+2,j+1,k+1) - zp(i  ,j+1,k+1) ) * dxinv;
         h_zeta       = fourth * ( zp(i+1,j  ,ku+1) - zp(i+1,j  ,ku-1)
                                  +zp(i+1,j+1,ku+1) - zp(i+1,j+1,ku-1) );
         pz_hi_md_hi *= h_xi / h_zeta;

    // On y-edges
    Real pz_hi_md_lo  = myhalf  *  ( x(i+1,j  ,k  ) +  x(i  ,j  ,k  )
                                    -x(i+1,j  ,k-1) -  x(i  ,j  ,k-1) );
         h_xi         = fourth * ( zp(i+2,j  ,k  ) - zp(i  ,j  ,k  )
                                  +zp(i+2,j+1,k  ) - zp(i  ,j+1,k  ) ) * dxinv;
         h_zeta       = fourth * ( zp(i+1,j  ,kl+1) - zp(i+1,j  ,kl-1)
                                  +zp(i+1,j+1,kl+1) - zp(i+1,j+1,kl-1) );
         pz_hi_md_lo *= h_xi / h_zeta;

    // On x-face
    px_hi -= myhalf * ( pz_hi_md_hi + pz_hi_md_lo );

    // *********************************************************
    // Lo x-face
    // ********************************************************* // On x-face
    Real px_lo = (x(i,j,k) - x(i-1,j,k)) * dxinv;

    // On y-edges
    Real pz_lo_md_hi  = myhalf  * (  x(i,j,k+1) + x(i-1,j,k+1)
                                    -x(i,j,k  ) - x(i-1,j,k  ) );
         h_xi         = fourth * ( zp(i+1,j  ,k+1) - zp(i-1,j  ,k+1)
                                  +zp(i+1,j+1,k+1) - zp(i-1,j+1,k+1) ) * dxinv;
         h_zeta       = fourth * ( zp(i,j  ,ku+1) - zp(i  ,j  ,ku-1)
                                  +zp(i,j+1,ku+1) - zp(i  ,j+1,ku-1) );
         pz_lo_md_hi *= h_xi / h_zeta;

    // On y-edges
    Real pz_lo_md_lo  = myhalf  * (  x(i,j,k  ) + x(i-1,j,k  )
                                    -x(i,j,k-1) - x(i-1,j,k-1) );
         h_xi         = fourth * ( zp(i+1,j  ,k  ) - zp(i-1,j  ,k  )
                                  +zp(i+1,j+1,k  ) - zp(i-1,j+1,k  ) ) * dxinv;
         h_zeta       = fourth * ( zp(i,j  ,kl+1) - zp(i  ,j  ,kl-1)
                                  +zp(i,j+1,kl+1) - zp(i  ,j+1,kl-1) );
         pz_lo_md_lo *= h_xi / h_zeta;

    // On x-face
    px_lo -= myhalf * ( pz_lo_md_hi + pz_lo_md_lo );

    // *********************************************************
    // Hi y-face
    // *********************************************************
    // On y-face
    Real py_hi = (x(i,j+1,k) - x(i,j,k)) * dyinv;

    // On x-edges
    Real pz_md_hi_hi  = myhalf  * (  x(i,j+1,k+1) + x(i,j,k+1)
                                       -x(i,j+1,k  ) - x(i,j,k  ) );
         h_eta        = fourth * ( zp(i  ,j+2,k+1) - zp(i  ,j  ,k+1)
                                      +zp(i+1,j+2,k+1) - zp(i+1,j  ,k+1) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j+1,ku+1) - zp(i  ,j+1,ku-1)
                                      +zp(i+1,j+1,ku+1) - zp(i+1,j+1,ku-1) );
         pz_md_hi_hi *= h_eta/ h_zeta;

    // On x-edges
    Real pz_md_hi_lo  = myhalf  * (  x(i,j+1,k  ) + x(i,j,k  )
                                       -x(i,j+1,k-1) - x(i,j,k-1) );
         h_eta        = fourth * ( zp(i  ,j+2,k  ) - zp(i  ,j  ,k  )
                                      +zp(i+1,j+2,k  ) - zp(i+1,j  ,k  ) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j+1,kl+1) - zp(i  ,j+1,kl-1)
                                      +zp(i+1,j+1,kl+1) - zp(i+1,j+1,kl-1) );
         pz_md_hi_lo *= h_eta/ h_zeta;

    // On y-face
    py_hi -= myhalf * ( pz_md_hi_hi + pz_md_hi_lo );

    // *********************************************************
    // Lo y-face
    // *********************************************************
    // On y-face
    Real py_lo = (x(i,j,k) - x(i,j-1,k)) * dyinv;

    // On x-edges
    Real pz_md_lo_hi  = myhalf  * (  x(i  ,j,k+1) +  x(i  ,j-1,k+1)
                                       -x(i  ,j,k  ) -  x(i  ,j-1,k  ) );
         h_eta        = fourth * ( zp(i  ,j+1,k+1) - zp(i  ,j-1,k+1)
                                      +zp(i+1,j+1,k+1) - zp(i+1,j-1,k+1) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j,ku+1) - zp(i  ,j  ,ku-1)
                                      +zp(i+1,j,ku+1) - zp(i+1,j  ,ku-1) );
         pz_md_lo_hi *= h_eta/ h_zeta;

    // On x-edges
    Real pz_md_lo_lo  = myhalf  * (  x(i  ,j,k  ) +  x(i  ,j-1,k  )
                                       -x(i  ,j,k-1) -  x(i  ,j-1,k-1) );
         h_eta        = fourth * ( zp(i  ,j+1,k  ) - zp(i  ,j-1,k  )
                                      +zp(i+1,j+1,k  ) - zp(i+1,j-1,k  ) ) * dyinv;
         h_zeta       = fourth * ( zp(i  ,j,kl+1) - zp(i  ,j  ,kl-1)
                                      +zp(i+1,j,kl+1) - zp(i+1,j  ,kl-1) );
         pz_md_lo_lo *= h_eta/ h_zeta;

    // On y-face
    py_lo -= myhalf * ( pz_md_lo_hi + pz_md_lo_lo );

    // *********************************************************
    // Hi z-face
    // *********************************************************
    // On z-face
    Real pz_hi    = x(i,j,k+1) - x(i,j,k  );
    Real hzeta_inv_on_zhi = amrex::Real(8.0) / ( (zp(i,j,k+2) + zp(i+1,j,k+2) + zp(i,j+1,k+2) + zp(i+1,j+1,k+2))
                                   -(zp(i,j,k  ) + zp(i+1,j,k  ) + zp(i,j+1,k  ) + zp(i+1,j+1,k  )) );
    pz_hi *= hzeta_inv_on_zhi;

    // On corners
    Real px_hi_md_hi = myhalf * ( x(i+1,j,k+1) - x(i  ,j  ,k+1)
                                    +x(i+1,j,k  ) - x(i  ,j  ,k  )) * dxinv;
    Real px_lo_md_hi = myhalf * ( x(i  ,j,k+1) - x(i-1,j  ,k+1)
                                    +x(i  ,j,k  ) - x(i-1,j  ,k  )) * dxinv;
    Real py_md_hi_hi = myhalf * ( x(i,j+1,k+1) - x(i  ,j  ,k+1)
                                    +x(i,j+1,k  ) - x(i  ,j  ,k  )) * dyinv;
    Real py_md_lo_hi = myhalf * ( x(i,j  ,k+1) - x(i  ,j-1,k+1)
                                    +x(i,j  ,k  ) - x(i  ,j-1,k  )) * dyinv;

    // On z-face
    Real h_xi_on_zhi  = myhalf * ( zp(i+1,j+1,k+1) + zp(i+1,j,k+1) - zp(i,j+1,k+1) - zp(i,j,k+1) ) * dxinv;
    Real h_eta_on_zhi = myhalf * ( zp(i+1,j+1,k+1) + zp(i,j+1,k+1) - zp(i+1,j,k+1) - zp(i,j,k+1) ) * dyinv;
    //
    // Note we do not need to recalculate pz_...hi here
    //
    // m_x^2 on the x-faces and m_y^2 on the y-faces either side, as in OmegaFromW (grouped
    // as without them, so that unit map factors give the same answer bit for bit)
    Real mx2_hi = terrpoisson_mf2(mf_ux, i+1, j  );
    Real mx2_lo = terrpoisson_mf2(mf_ux, i  , j  );
    Real my2_hi = terrpoisson_mf2(mf_vy, i  , j+1);
    Real my2_lo = terrpoisson_mf2(mf_vy, i  , j  );

    // A masked x- or y-face of the region contributes nothing (see TerrainPoissonFaceBit)
    if ((zf & tp_face_xhi) && i == dhi.x) { mx2_hi = zero; }
    if ((zf & tp_face_xlo) && i == dlo.x) { mx2_lo = zero; }
    if ((zf & tp_face_yhi) && j == dhi.y) { my2_hi = zero; }
    if ((zf & tp_face_ylo) && j == dlo.y) { my2_lo = zero; }

    pz_hi -= myhalf * h_xi_on_zhi  * ( (mx2_hi * px_hi_md_hi + mx2_lo * px_lo_md_hi) - (mx2_hi * pz_hi_md_hi + mx2_lo * pz_lo_md_hi) );
    pz_hi -= myhalf * h_eta_on_zhi * ( (my2_hi * py_md_hi_hi + my2_lo * py_md_lo_hi) - (my2_hi * pz_md_hi_hi + my2_lo * pz_md_lo_hi) );

    // *********************************************************
    // Lo z-face
    // *********************************************************
    // On z-face
    Real pz_lo = x(i,j,k  ) - x(i,j,k-1);
    Real hzeta_inv_on_zlo = amrex::Real(8.0) / ( (zp(i,j,k+1) + zp(i+1,j,k+1) + zp(i,j+1,k+1) + zp(i+1,j+1,k+1))
                                   -(zp(i,j,k-1) + zp(i+1,j,k-1) + zp(i,j+1,k-1) + zp(i+1,j+1,k-1)) );
    pz_lo *= hzeta_inv_on_zlo;

    // On corners
    Real px_hi_md_lo = myhalf * ( x(i+1,j  ,k  ) - x(i  ,j  ,k  )
                                    +x(i+1,j  ,k-1) - x(i  ,j  ,k-1)) * dxinv;
    Real px_lo_md_lo = myhalf * ( x(i  ,j  ,k  ) - x(i-1,j  ,k  )
                                    +x(i  ,j  ,k-1) - x(i-1,j  ,k-1)) * dxinv;
    Real py_md_hi_lo = myhalf * ( x(i  ,j+1,k  ) - x(i  ,j  ,k  )
                                    +x(i  ,j+1,k-1) - x(i  ,j  ,k-1)) * dyinv;
    Real py_md_lo_lo = myhalf * ( x(i  ,j  ,k  ) - x(i  ,j-1,k  )
                                    +x(i  ,j  ,k-1) - x(i  ,j-1,k-1)) * dyinv;

    // On z-face
    Real h_xi_on_zlo  = myhalf * (zp(i+1,j+1,k) + zp(i+1,j,k) - zp(i,j+1,k) - zp(i,j,k)) * dxinv;
    Real h_eta_on_zlo = myhalf * (zp(i+1,j+1,k) + zp(i,j+1,k) - zp(i+1,j,k) - zp(i,j,k)) * dyinv;
    //
    // Note we do not need to recalculate pz_...lo here
    //
    // The same map factors as on the hi z-face (the faces of the same column)
    pz_lo -= myhalf * h_xi_on_zlo  * ( (mx2_hi * px_hi_md_lo + mx2_lo * px_lo_md_lo) - (mx2_hi * pz_hi_md_lo + mx2_lo * pz_lo_md_lo) );
    pz_lo -= myhalf * h_eta_on_zlo * ( (my2_hi * py_md_hi_lo + my2_lo * py_md_lo_lo) - (my2_hi * pz_md_hi_lo + my2_lo * pz_md_lo_lo) );

#else

    // *********************************************************
    // Version which calls flux routines
    // *********************************************************
    //
    // This option uses calls to the flux routines so there is
    //      some duplicated computation
    // This option should give the same answer as above
    //
        Real px_lo = -terrpoisson_flux_x(i  ,j,k,x,zp,dxinv,dlo,dhi,zf);
        Real px_hi = -terrpoisson_flux_x(i+1,j,k,x,zp,dxinv,dlo,dhi,zf);
        Real py_lo = -terrpoisson_flux_y(i,j  ,k,x,zp,dyinv,dlo,dhi,zf);
        Real py_hi = -terrpoisson_flux_y(i,j+1,k,x,zp,dyinv,dlo,dhi,zf);
        Real pz_lo = -terrpoisson_flux_z(i,j,k  ,x,zp,dxinv,dyinv,mf_ux,mf_vy,dlo,dhi,zf);
        Real pz_hi = -terrpoisson_flux_z(i,j,k+1,x,zp,dxinv,dyinv,mf_ux,mf_vy,dlo,dhi,zf);
#endif
    //
    // *********************************************************
    // Adotx
    // *********************************************************
    if (k == 0) pz_lo = zero;
    if ((zf & tp_face_xlo) && i == dlo.x) px_lo = zero;
    if ((zf & tp_face_xhi) && i == dhi.x) px_hi = zero;
    if ((zf & tp_face_ylo) && j == dlo.y) py_lo = zero;
    if ((zf & tp_face_yhi) && j == dhi.y) py_hi = zero;
    if ((zf & tp_face_zlo) && k == dlo.z) pz_lo = zero;
    if ((zf & tp_face_zhi) && k == dhi.z) pz_hi = zero;

    y(i,j,k) =  (ax(i+1,j,k)*px_hi - ax(i,j,k)*px_lo) * dxinv
               +(ay(i,j+1,k)*py_hi - ay(i,j,k)*py_lo) * dyinv
               +(az(i,j,k+1)*pz_hi - az(i,j,k)*pz_lo) * dzinv;
    y(i,j,k) /=  dJ(i,j,k);
}


#endif
