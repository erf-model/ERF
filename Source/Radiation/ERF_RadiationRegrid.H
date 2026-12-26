#ifndef ERF_RADIATIONREGRID_H_
#define ERF_RADIATIONREGRID_H_

#include <AMReX_BCRec.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_MultiFab.H>

/**
 * Fill the radiative heating rates or fluxes of a level on new grids from the last radiation
 * step: the coarse level's values, then the old grids' over them. RRTMGP may not run again for
 * many steps (erf.rad_freq_in_steps), and a level's arrays are zero when they are made.
 *
 * The fluxes at the top of the atmosphere sit in the ghost cell above the top layer, so the
 * ghost cells in z are kept too.
 *
 * @param[in,out] dst       values on the new grids
 * @param[in]     old_mf    values on the old grids, with at least one ghost cell in z
 * @param[in,out] crse_mf   the coarse level's values (its ghost cells are filled), nullptr on level 0
 */
inline void
fill_radiation_on_new_grids (amrex::MultiFab& dst, const amrex::MultiFab& old_mf, amrex::MultiFab* crse_mf,
                             const amrex::Geometry& crse_geom, const amrex::Geometry& fine_geom,
                             const amrex::IntVect& ratio)
{
    using amrex::IntVect;
    const int nc = dst.nComp();
    const IntVect ngz(0, 0, 1);
    if (crse_mf != nullptr) {
        amrex::Vector<amrex::BCRec> bcs(nc);
        for (auto& bc : bcs) {
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                bc.setLo(d, amrex::BCType::foextrap);
                bc.setHi(d, amrex::BCType::foextrap);
            }
        }
        crse_mf->FillBoundary(crse_geom.periodicity());
        // ngz: also above the top of the domain, from the coarse level's ghost cells there
        amrex::InterpFromCoarseLevel(dst, dst.nGrowVect(), ngz, *crse_mf, 0, 0, nc,
                                     crse_geom, fine_geom, ratio, &amrex::pc_interp, bcs, 0);
    }
    // The ghost cells in z first, then the valid cells over them, where boxes are stacked
    dst.ParallelCopy(old_mf, 0, 0, nc, ngz, ngz, fine_geom.periodicity());
    dst.ParallelCopy(old_mf, 0, 0, nc, IntVect(0), IntVect(0), fine_geom.periodicity());
    dst.FillBoundary(fine_geom.periodicity());
}

#endif
