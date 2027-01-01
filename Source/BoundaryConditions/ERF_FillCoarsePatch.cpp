#include <ERF.H>
#include <ERF_PhysBCFunct.H>
#include <ERF_IndexDefines.H>
#include <ERF_TimeInterpolatedData.H>
#include <ERF_FillPatcher.H>
#include <ERF_Utils.H>

using namespace amrex;

/**
 * Fill valid and ghost data.
 * This version fills an entire MultiFab by interpolating from the coarser level -- this is used
 * only when a new level of refinement is being created during a run (i.e not at initialization)
 * This will never be used with static refinement.
 *
 * @param[in] lev  level of refinement at which to fill the data
 * @param[in] time time at which the data should be filled
 */
void
ERF::FillCoarsePatch (int lev, double time)
{
    BL_PROFILE_VAR("FillCoarsePatch()",FillCoarsePatch);
    AMREX_ASSERT(lev > 0);

    //
    //****************************************************************************************************************
    // First fill velocities and density at the COARSE level so we can convert velocity to momenta at the COARSE level
    //****************************************************************************************************************
    //
    bool cons_only = false;
    if (lev == 1) {
        FillPatchCrseLevel(lev-1, time, {&vars_new[lev-1][Vars::cons], &vars_new[lev-1][Vars::xvel],
                           &vars_new[lev-1][Vars::yvel], &vars_new[lev-1][Vars::zvel]},
                           cons_only);
    } else {
        FillPatchFineLevel(lev-1, time, {&vars_new[lev-1][Vars::cons], &vars_new[lev-1][Vars::xvel],
                           &vars_new[lev-1][Vars::yvel], &vars_new[lev-1][Vars::zvel]},
                          {&vars_new[lev-1][Vars::cons],
                           &rU_new[lev-1], &rV_new[lev-1], &rW_new[lev-1]},
                           false, cons_only);
    }

    //
    // ************************************************
    // Convert velocity to momentum at the COARSE level
    // ************************************************
    //
    const MultiFab* c_vfrac = nullptr;
    if (solverChoice.terrain_type == TerrainType::EB) {
        c_vfrac = &((get_eb(lev-1).get_const_factory())->getVolFrac());
    }

    VelocityToMomentum(vars_new[lev-1][Vars::xvel], IntVect{0},
                       vars_new[lev-1][Vars::yvel], IntVect{0},
                       vars_new[lev-1][Vars::zvel], IntVect{0},
                       vars_new[lev-1][Vars::cons],
                         rU_new[lev-1],
                         rV_new[lev-1],
                         rW_new[lev-1],
                       Geom(lev-1).Domain(),
                       domain_bcs_type, c_vfrac);

    // Fill ghost cells of coarse momentum before interpolation to fine level.
    // VelocityToMomentum above fills only valid cells (IntVect{0} grow).  On restart
    // from a non-AMR checkpoint, init_stuff initializes rU/rV/rW_new[lev-1] with large
    // sentinel values for ALL cells including ghost cells; the checkpoint read then
    // overwrites only valid cells.  InterpFromCoarseLevel (see comments below) ASSUMES
    // ghost cells at lev-1 are already filled and uses them in its stencil near periodic
    // boundaries.  Without this FillBoundary, those sentinel ghost cells contaminate the
    // fine-level interpolation, producing unphysical velocities that blow up WENO5.
    rU_new[lev-1].FillBoundary(geom[lev-1].periodicity());
    rV_new[lev-1].FillBoundary(geom[lev-1].periodicity());
    rW_new[lev-1].FillBoundary(geom[lev-1].periodicity());

    //
    // *****************************************************************
    // Interpolate all cell-centered variables from coarse to fine level
    // *****************************************************************
    //
    Interpolater* mapper_f = &face_cons_linear_interp;

    //
    //************************************************************************************************
    // Interpolate cell-centered data from coarse to fine level
    // with InterpFromCoarseLevel which ASSUMES that all ghost cells at lev-1 have already been filled
    // ************************************************************************************************
    IntVect ngvect_cons = vars_new[lev][Vars::cons].nGrowVect();
    int      ncomp_cons = vars_new[lev][Vars::cons].nComp();

    InterpFromCoarseLevelCons(lev, vars_new[lev][Vars::cons], ngvect_cons, vars_new[lev-1][Vars::cons]);

    // Refill the valid cells so that they hold the coarse amounts (weighted by detJ, and the
    //    scalars restored); detJ is not available in all the ghost cells
    {
        MultiFab mf_v(vars_new[lev][Vars::cons].boxArray(), vars_new[lev][Vars::cons].DistributionMap(),
                      ncomp_cons, 0);
        InterpFromCoarseLevelCons(lev, mf_v, IntVect(0), vars_new[lev-1][Vars::cons], true);
        MultiFab::Copy(vars_new[lev][Vars::cons], mf_v, 0, 0, ncomp_cons, 0);
    }

    // ***************************************************************************
    // Physical bc's for cell centered variables at domain boundary
    // ***************************************************************************
    // Quantities ingested from boundary planes are not imposed by physbcs_cons; the density
    // among them is also read by MomentumToVelocity below at the ingested faces
    if (m_r2d && !solverChoice.use_real_bcs) {
        fill_from_bndryregs(lev, {&vars_new[lev][Vars::cons], &vars_new[lev][Vars::xvel],
                                  &vars_new[lev][Vars::yvel], &vars_new[lev][Vars::zvel]}, time, true);
    }
    (*physbcs_cons[lev])(vars_new[lev][Vars::cons],vars_new[lev][Vars::xvel],vars_new[lev][Vars::yvel],
                         0,ncomp_cons,ngvect_cons,time,BCVars::cons_bc,true);

    //
    //************************************************************************************************
    // Interpolate x-momentum from coarse to fine level
    // with InterpFromCoarseLevel which ASSUMES that all ghost cells at lev-1 have already been filled
    // ************************************************************************************************
    //
    InterpFromCoarseLevel(rU_new[lev], IntVect{0}, IntVect{0}, rU_new[lev-1], 0, 0, 1,
                          geom[lev-1], geom[lev],
                          refRatio(lev-1), mapper_f, domain_bcs_type, BCVars::xvel_bc);

    //
    //************************************************************************************************
    // Interpolate y-momentum from coarse to fine level
    // with InterpFromCoarseLevel which ASSUMES that all ghost cells at lev-1 have already been filled
    // ************************************************************************************************
    //
    InterpFromCoarseLevel(rV_new[lev], IntVect{0}, IntVect{0}, rV_new[lev-1], 0, 0, 1,
                          geom[lev-1], geom[lev],
                          refRatio(lev-1), mapper_f, domain_bcs_type, BCVars::yvel_bc);

    //************************************************************************************************
    // Interpolate z-momentum from coarse to fine level
    // with InterpFromCoarseLevel which ASSUMES that all ghost cells at lev-1 have already been filled
    // ************************************************************************************************
    InterpFromCoarseLevel(rW_new[lev],  IntVect{0}, IntVect{0}, rW_new[lev-1], 0, 0, 1,
                          geom[lev-1], geom[lev],
                          refRatio(lev-1), mapper_f, domain_bcs_type, BCVars::zvel_bc);
    //
    // *********************************************************
    // After interpolation of momentum, convert back to velocity
    // *********************************************************
    //
    // Only at the new fine level: the coarse velocities are already correct, and converting the
    //    coarse momenta (made from them above) back does not reproduce them bitwise -- at the
    //    domain-boundary faces in particular -- so it would change the coarse solution just
    //    because a finer level was created, even with one-way coupling.
    c_vfrac = nullptr;
    if (solverChoice.terrain_type == TerrainType::EB) {
        c_vfrac = &((get_eb(lev).get_const_factory())->getVolFrac());
    }

    MomentumToVelocity(vars_new[lev][Vars::xvel],
                       vars_new[lev][Vars::yvel],
                       vars_new[lev][Vars::zvel],
                       vars_new[lev][Vars::cons],
                         rU_new[lev],
                         rV_new[lev],
                         rW_new[lev],
                       Geom(lev).Domain(),
                       domain_bcs_type, c_vfrac, cf_fine_side(lev, vars_new[lev][Vars::cons]));

    // ***************************************************************************
    // Physical bc's at domain boundary
    // ***************************************************************************
    IntVect ngvect_vels = vars_new[lev][Vars::xvel].nGrowVect();

    if (m_r2d && !solverChoice.use_real_bcs) {
        fill_from_bndryregs(lev, {&vars_new[lev][Vars::cons], &vars_new[lev][Vars::xvel],
                                  &vars_new[lev][Vars::yvel], &vars_new[lev][Vars::zvel]}, time);
    }

    (*physbcs_u[lev])(vars_new[lev][Vars::xvel],vars_new[lev][Vars::xvel],vars_new[lev][Vars::yvel],
                      ngvect_vels,time,BCVars::xvel_bc,true);
    (*physbcs_v[lev])(vars_new[lev][Vars::yvel],vars_new[lev][Vars::xvel],vars_new[lev][Vars::yvel],
                      ngvect_vels,time,BCVars::yvel_bc,true);
    (*physbcs_w[lev])(vars_new[lev][Vars::zvel],vars_new[lev][Vars::xvel],vars_new[lev][Vars::yvel],
                      ngvect_vels,time,BCVars::zvel_bc,true);

    // ***************************************************************************
    // Since lev > 0 here we don't worry about wrfbdy data
    // ***************************************************************************
}
