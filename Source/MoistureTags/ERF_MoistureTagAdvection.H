#ifndef ERF_MOISTURE_TAG_ADVECTION_H_
#define ERF_MOISTURE_TAG_ADVECTION_H_

#include <AMReX_Box.H>
#include <AMReX_BCRec.H>
#include <AMReX_Array4.H>
#include <AMReX_GpuContainers.H>

#include "ERF_MoistureTagLayout.H"
#include "ERF_Advection.H"
#include "ERF_AdvectionSrcForScalars.H"

/**
 * Keep the advective face fluxes of the tagged water species among the conserved
 * components [start, start+num), just built in flx_arr, in parent_flx (one component per
 * tagged species), before the diffusion adds to flx_arr.
 */
inline void
SaveMoistureTagParentFluxes (const amrex::Box& bx,
                             const MoistureTagLayout& layout,
                             const amrex::GpuArray<const amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_arr,
                             const amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& parent_flx,
                             const int start, const int num)
{
    for (int s = 0; s < layout.n_species; ++s) {
        const int pc = layout.parent_comp[s];
        if (pc < start || pc >= start + num) { continue; }
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            const amrex::Array4<amrex::Real> src = flx_arr[dir];
            const amrex::Array4<amrex::Real> dst = parent_flx[dir];
            amrex::ParallelFor(amrex::surroundingNodes(bx,dir),
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                dst(i,j,k,s) = src(i,j,k,pc);
            });
        }
    }
}

//! How far the widest advection stencil reaches on either side of a face, in cells (WENO7:
//! the four cells on each side)
constexpr int moisture_tag_stencil_reach = 4;

/**
 * Advective tendency of the moisture tags in the conserved components [tag_lo, tag_hi).
 *
 * The face flux of a tag is the advective face flux of its water species times the tagged
 * fraction tr/q of the cell upwind of the face (of the cell downwind when the upwind cell
 * has no water; of the water of the cells along the face's direction that the widest
 * stencil reaches when neither has, since a wide stencil can bring water across from those;
 * zero when none has). The fraction is limited to [0, 1], so the tags of
 * a species can never carry more water across a face than the species does, and tags that
 * together label all of a species add up to its flux exactly.
 *
 * The face fluxes go into flx_arr (in the component of the tag, as for every scalar, so
 * the flux registers see them) and their divergence into advectionSrc. Open lateral
 * boundaries get the same tangential operator as the other scalars.
 */
inline void
MoistureTagAdvectionSrc (const amrex::Box& bx,
                         const MoistureTagLayout& layout,
                         const int tag_lo, const int tag_hi,
                         const amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& parent_flx,
                         const amrex::Array4<const amrex::Real>& avg_xmom,
                         const amrex::Array4<const amrex::Real>& avg_ymom,
                         const amrex::Array4<const amrex::Real>& avg_zmom,
                         const amrex::Array4<const amrex::Real>& upw_x,
                         const amrex::Array4<const amrex::Real>& upw_y,
                         const amrex::Array4<const amrex::Real>& upw_z,
                         const amrex::Array4<const amrex::Real>& cell_prim,
                         const amrex::Array4<amrex::Real>& advectionSrc,
                         const amrex::Array4<const amrex::Real>& detJ,
                         const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSizeInv,
                         const amrex::Array4<const amrex::Real>& mf_mx,
                         const amrex::Array4<const amrex::Real>& mf_my,
                         const amrex::GpuArray<const amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_arr,
                         const amrex::Box& domain,
                         const amrex::BCRec* bc_ptr_h)
{
    const int ntag = tag_hi - tag_lo;
    if (ntag <= 0) { return; }
    const MoistureTagLayout L = layout;

    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        const amrex::Array4<const amrex::Real> upw = (dir == 0) ? upw_x : ((dir == 1) ? upw_y : upw_z);
        const amrex::Array4<amrex::Real> pflx = parent_flx[dir];
        const amrex::Array4<amrex::Real> flx  = flx_arr[dir];
        const int di = (dir == 0), dj = (dir == 1), dk = (dir == 2);
        amrex::ParallelFor(amrex::surroundingNodes(bx,dir), ntag,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int nn) noexcept
        {
            const int n  = tag_lo + nn;
            const int sp = (n - L.first_comp) % L.n_species;
            const int pc = L.parent_comp[sp];

            // The cell upwind of the face and the one downwind of it (primitive components
            // are stored one below their conserved ones)
            const bool from_lo = (upw(i,j,k) >= amrex::Real(0));
            const int iu = from_lo ? i-di : i, ju = from_lo ? j-dj : j, ku = from_lo ? k-dk : k;
            const int id = from_lo ? i : i-di, jd = from_lo ? j : j-dj, kd = from_lo ? k : k-dk;

            amrex::Real r = moisture_tag_fraction(cell_prim(iu,ju,ku,n-1), cell_prim(iu,ju,ku,pc-1));
            if (r < amrex::Real(0)) {
                r = moisture_tag_fraction(cell_prim(id,jd,kd,n-1), cell_prim(id,jd,kd,pc-1));
            }
            if (r < amrex::Real(0) && pflx(i,j,k,sp) != amrex::Real(0)) {
                // Neither cell has water, but a wide stencil (WENO, high-order upwind) can
                // still bring some across from the cells beyond: the tagged fraction of the
                // water of the cells along the face's direction that a stencil can reach
                amrex::Real tr_sum = amrex::Real(0), q_sum = amrex::Real(0);
                for (int m = -moisture_tag_stencil_reach; m < moisture_tag_stencil_reach; ++m) {
                    const int ii = i + m*di, jj = j + m*dj, kk = k + m*dk;
                    if (!cell_prim.contains(ii,jj,kk)) { continue; }
                    const amrex::Real q = cell_prim(ii,jj,kk,pc-1);
                    if (q > amrex::Real(0)) {
                        q_sum  += q;
                        tr_sum += cell_prim(ii,jj,kk,n-1);
                    }
                }
                r = moisture_tag_fraction(tr_sum, q_sum);
            }
            if (r < amrex::Real(0)) { r = amrex::Real(0); }

            flx(i,j,k,n) = pflx(i,j,k,sp) * r;
        });
    }

    for (int n = tag_lo; n < tag_hi; ++n) {
        ApplyScalarAdvectionFluxDivergence(bx, flx_arr, n, advectionSrc, n, detJ,
                                           cellSizeInv, mf_mx, mf_my);
    }

    // Open lateral boundaries: the same tangential operator the other scalars get there
    const bool xlo_open = (bc_ptr_h[BCVars::cons_bc].lo(0) == ERFBCType::open);
    const bool xhi_open = (bc_ptr_h[BCVars::cons_bc].hi(0) == ERFBCType::open);
    const bool ylo_open = (bc_ptr_h[BCVars::cons_bc].lo(1) == ERFBCType::open);
    const bool yhi_open = (bc_ptr_h[BCVars::cons_bc].hi(1) == ERFBCType::open);
    for (const OpenBCPatch& patch : OpenBCTangentPatches(bx, domain,
                                                         xlo_open, xhi_open, ylo_open, yhi_open))
    {
        AdvectionSrcForOpenBC_Tangent_Cons(patch.box, patch.x_side, patch.y_side,
                                           tag_lo, ntag, advectionSrc, cell_prim,
                                           avg_xmom, avg_ymom, avg_zmom,
                                           detJ, mf_mx, mf_my, cellSizeInv);
    }
}

#endif
