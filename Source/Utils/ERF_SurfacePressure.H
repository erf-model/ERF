#ifndef ERF_SURFACE_PRESSURE_H_
#define ERF_SURFACE_PRESSURE_H_

#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

/**
 * @file ERF_SurfacePressure.H
 * @brief The pressure at the ground of each column, as WRF's PSFC
 *
 * The lowest cell's pressure (ERF's EOS, getPgivenRTh) plus rho g times the
 * height of that cell's center above the ground, with rho the dry density
 * (erf_surface_temperature::pressure_at_surface): the surface pressure the
 * radiation and the surface layer use. The 2D plotfile field surf_pres and the
 * flood coupling's FloodForcing::surface_pressure_k0 are both filled here, so
 * they are the same numbers.
 */

/**
 * @brief Fill one component of a column field with the surface pressure [Pa]
 *
 * Every cell (i, j, k) of dst's tiles takes the surface pressure of column
 * (i, j), read from the state at k = klo, whatever its own k. cons, z_nd and
 * z_sfc_nd are read with dst's MFIter: they share its DistributionMapping and
 * each of their boxes holds the cells (i, j, klo) of the matching box of dst
 * (checked: same DistributionMapping and number of boxes; the cells in debug).
 *
 * @param[out] dst       Destination; only component dcomp is written
 * @param[in]  dcomp     Component of dst to fill
 * @param[in]  cons      Cell-centered conserved state (Rho_comp, RhoTheta_comp, RhoQ1_comp)
 * @param[in]  z_nd      Nodal height of the mesh [m], or nullptr for a flat mesh
 * @param[in]  z_sfc_nd  Nodal height of the ground [m] at k = 0; read only with z_nd
 * @param[in]  moist     The state carries water vapor in RhoQ1_comp
 * @param[in]  dz        Cell size in z [m]: the lowest center is dz/2 above the ground without z_nd
 * @param[in]  klo       The lowest k of the level's domain
 */
void fill_surface_pressure (amrex::MultiFab& dst, int dcomp,
                            const amrex::MultiFab& cons,
                            const amrex::MultiFab* z_nd,
                            const amrex::MultiFab* z_sfc_nd,
                            bool moist, amrex::Real dz, int klo);

#endif
