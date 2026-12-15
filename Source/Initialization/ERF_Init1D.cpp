/**
 * \file ERF_Init1D.cpp
 */
#include <ERF_EOS.H>
#include "ERF_Constants.H"
#include <ERF.H>
#include <ERF_TileNoZ.H>
#include <ERF_ProbCommon.H>
#include <ERF_ParFunctions.H>
#include <ERF_Utils.H>

#include <ERF_Interpolation_1D.H>

using namespace amrex;

/**
 * Initialize density and pressure base state in hydrostatic equilibrium.
 *
 * @param lev Integer specifying the current level
 */
void
ERF::initHSE (int lev)
{
    // This integrates up through column to update p_hse, pi_hse, th_hse;
    // r_hse is not const b/c FillBoundary is called at the end for r_hse and p_hse

    MultiFab r_hse (base_state[lev], make_alias, BaseState::r0_comp, 1);
    MultiFab p_hse (base_state[lev], make_alias, BaseState::p0_comp, 1);
    MultiFab pi_hse(base_state[lev], make_alias, BaseState::pi0_comp, 1);
    MultiFab th_hse(base_state[lev], make_alias, BaseState::th0_comp, 1);
    MultiFab qv_hse(base_state[lev], make_alias, BaseState::qv0_comp, 1);

    bool all_boxes_touch_bottom = true;
    Box domain(geom[lev].Domain());

    if (lev == 0) {
        BoxArray ba(base_state[lev].boxArray());
        for (int i = 0; i < ba.size(); i++) {
            if (ba[i].smallEnd(2) != domain.smallEnd(2)) {
                all_boxes_touch_bottom = false;
            }
        }
    }
    else
    {
        //
        // Set the values of the base state inside the domain but outside of the fine region,
        // and in the fine ghost cells; the vertical integration below then overwrites only
        // the fine grids.  Over terrain, a box whose klo is in the interior reads the value
        // this leaves in klo-1 as its starting point.
        //
        interp_base_state_from_coarse(lev);
    }

    bool is_constant_dz  = (solverChoice.mesh_type == MeshType::ConstantDz);
    bool is_stretched_dz = (solverChoice.mesh_type == MeshType::StretchedDz);

    auto initialize_base_state =
        [this, lev, is_constant_dz, is_stretched_dz]
        (MultiFab& dens, MultiFab& pres, MultiFab& pi, MultiFab& theta, MultiFab& qv,
         std::unique_ptr<MultiFab>& z_phys_nd_in, std::unique_ptr<MultiFab>& z_phys_cc_in)
    {
        if (solverChoice.init_type == InitType::MoistBaseState)
        {
            prob->erf_init_dens_hse_moist(dens, z_phys_nd_in, geom[lev], zlevels_stag[lev],
                                          solverChoice.gravity);
        }
        else if (solverChoice.init_type == InitType::ConstantDensity)
        {
            prob->erf_init_const_dens_hse(dens);
        }
        else if (solverChoice.init_type == InitType::Input_Sounding &&
                 solverChoice.sounding_type == SoundingType::ConstantDensity)
        {
            // The density init_state_from_input_sounding gives the state, so that the base
            //    state matches it and nests across levels
            dens.setVal(one);
        }
        else if (solverChoice.init_type == InitType::Uniform)
        {
            AMREX_ALWAYS_ASSERT(!solverChoice.use_gravity || solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible);
            prob->erf_init_const_dens_and_th_hse(dens, pres, pi, theta, qv, solverChoice.rdOcp);
        }
        else if (solverChoice.init_type == InitType::ConstantDensityLinearTheta)
        {
            AMREX_ALWAYS_ASSERT(!solverChoice.use_gravity || solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible);
            prob->erf_init_const_dens_and_linear_th_hse(dens, pres, pi, theta, qv,
                                                        solverChoice.rdOcp, z_phys_cc_in);
        }
        else
        {
            prob->erf_init_dens_hse_dry(dens, z_phys_nd_in, z_phys_cc_in, geom[lev],
                                        stretched_dz_h[lev], is_constant_dz, is_stretched_dz,
                                        solverChoice.gravity);
        }

        if (solverChoice.init_type != InitType::Uniform &&
            solverChoice.init_type != InitType::ConstantDensityLinearTheta)
        {
            erf_enforce_hse(lev, dens, pres, pi, theta, qv, z_phys_cc_in);
        }
    };

    if (lev > 0) {

        //
        // Build on this level's boxes grown by all of the base state's lateral ghost cells:
        //    each ghost column is then built as it would be were it valid, the same in every
        //    box it is a ghost of, and the base state is one field in balance there too.
        //    (The constructions above also write the ring around the boxes they are given,
        //    hence the one lateral ghost cell of the copies, which is not copied back.)  On a
        //    flat mesh the grown boxes span the whole column and are built from the bottom of
        //    the domain, as on level 0, wherever the level's boxes start; over terrain they
        //    keep their box's vertical range, and the copy of the base state they start from
        //    gives a box whose klo is in the interior the value below it that
        //    interp_base_state_from_coarse left.
        //
        const IntVect ngb = base_state[lev].nGrowVect();
        AMREX_ALWAYS_ASSERT(ngb[0] == ngb[1]);
        const IntVect ng_g(1, 1, ngb[2]);

        MultiFab bs_g;
        std::unique_ptr<MultiFab> z_nd_g, z_cc_g;
        make_base_state_on_grown_boxes(lev, base_state[lev], ngb[0], ng_g, bs_g, z_nd_g, z_cc_g);

        MultiFab r_g (bs_g, make_alias, BaseState::r0_comp, 1);
        MultiFab p_g (bs_g, make_alias, BaseState::p0_comp, 1);
        MultiFab pi_g(bs_g, make_alias, BaseState::pi0_comp, 1);
        MultiFab th_g(bs_g, make_alias, BaseState::th0_comp, 1);
        MultiFab qv_g(bs_g, make_alias, BaseState::qv0_comp, 1);

        initialize_base_state(r_g, p_g, pi_g, th_g, qv_g, z_nd_g, z_cc_g);

        copy_base_state_from_grown_boxes(lev, base_state[lev], bs_g);

        //
        // Impose physical bc's on the base state
        //
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());

    } else if (all_boxes_touch_bottom) {

        initialize_base_state(r_hse, p_hse, pi_hse, th_hse, qv_hse,
                              z_phys_nd[lev], z_phys_cc[lev]);

        //
        // Impose physical bc's on the base state
        //
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());

    } else {

        BoxArray ba_new(domain);

        ChopGrids2D(ba_new, domain, ParallelDescriptor::NProcs());

        DistributionMapping dm_new(ba_new);

        MultiFab new_base_state(ba_new, dm_new, BaseState::num_comps, base_state[lev].nGrowVect());
        new_base_state.ParallelCopy(base_state[lev],0,0,base_state[lev].nComp(),
                                    base_state[lev].nGrowVect(),base_state[lev].nGrowVect());

        MultiFab new_r_hse (new_base_state, make_alias, BaseState::r0_comp, 1);
        MultiFab new_p_hse (new_base_state, make_alias, BaseState::p0_comp, 1);
        MultiFab new_pi_hse(new_base_state, make_alias, BaseState::pi0_comp, 1);
        MultiFab new_th_hse(new_base_state, make_alias, BaseState::th0_comp, 1);
        MultiFab new_qv_hse(new_base_state, make_alias, BaseState::qv0_comp, 1);

        std::unique_ptr<MultiFab> new_z_phys_cc;
        std::unique_ptr<MultiFab> new_z_phys_nd;
        if (solverChoice.mesh_type != MeshType::ConstantDz ||
            solverChoice.init_type == InitType::ConstantDensityLinearTheta)
        {
            new_z_phys_cc = std::make_unique<MultiFab>(ba_new,dm_new,1,1);
            new_z_phys_cc->ParallelCopy(*z_phys_cc[lev],0,0,1,1,1);
        }

        if (solverChoice.mesh_type != MeshType::ConstantDz) {
            BoxArray ba_new_nd(ba_new);
            ba_new_nd.surroundingNodes();
            new_z_phys_nd = std::make_unique<MultiFab>(ba_new_nd,dm_new,1,1);
            new_z_phys_nd->ParallelCopy(*z_phys_nd[lev],0,0,1,1,1);
        }

        initialize_base_state(new_r_hse, new_p_hse, new_pi_hse, new_th_hse, new_qv_hse,
                              new_z_phys_nd, new_z_phys_cc);

        //
        // Impose physical bc's on the base state (we must make new, temporary bcs object because the z_phys_nd is different)
        //
        ERFPhysBCFunct_base* temp_physbcs_base =
            new ERFPhysBCFunct_base(lev, geom[lev], domain_bcs_type, domain_bcs_type_d, new_z_phys_nd,
                                    (solverChoice.terrain_type == TerrainType::MovingFittedMesh),
                                    (solverChoice.mesh_type != MeshType::ConstantDz),
                                    solverChoice.rdOcp, solverChoice.gravity);
        (*temp_physbcs_base)(new_base_state,0,new_base_state.nComp(),new_base_state.nGrowVect());
        delete temp_physbcs_base;

        // Now copy back into the original arrays
        base_state[lev].ParallelCopy(new_base_state,0,0,base_state[lev].nComp(),
                                     base_state[lev].nGrowVect(),base_state[lev].nGrowVect());
    }

    // The vertical ghost cells inside the domain, in balance with the grid next to them
    continue_base_state_hse_vertical(lev, base_state[lev]);

    //
    // Below the finest level the run allows, the base state is the average of that level's,
    //   with the cell-center heights placed to hold it in balance (ERF_NestedBaseState.cpp)
    //
    if (nested_base_state(lev)) {
        build_nested_base_state(lev, base_state[lev]);
    }

    //
    // Impose physical bc's on the base state -- the values outside the fine region
    //   but inside the domain have already been filled in the call above to InterpFromCoarseLevel
    //
    (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
}

/**
 * Fill base_state[lev] by conservative interpolation from the next coarser level and then
 * apply the base-state physical boundary conditions.
 *
 * This is what gives values to the part of a fine level that lies inside the domain but
 * outside the fine grids, and to the fine ghost cells.  Any construction that writes only
 * the fine grids -- initHSE's vertical integration, or the analytic WRF profile -- must run
 * after this, not before.
 *
 * @param lev Integer specifying the current level; must be > 0
 */
void
ERF::interp_base_state_from_coarse (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0);

    int icomp = 0; int ncomp = BaseState::num_comps;

    base_state[lev-1].FillBoundary(geom[lev-1].periodicity());
    //
    // NOTE: this interpolater assumes that ALL ghost cells of the coarse MultiFab
    //       have been pre-filled - this includes ghost cells both inside and outside
    //       the domain
    //
    InterpFromCoarseLevel(base_state[lev], base_state[lev].nGrowVect(),
                          IntVect(0,0,0), // do not fill ghost cells outside the domain
                          base_state[lev-1], icomp, icomp, ncomp,
                          geom[lev-1], geom[lev],
                          refRatio(lev-1), &cell_cons_interp,
                          domain_bcs_type, BCVars::cons_bc);

    // We need to do this here because the interpolation above may leave corners unfilled
    //    when the corners need to be filled by, for example, reflection of the fine ghost
    //    cell outside the fine region but inside the domain.
    (*physbcs_base[lev])(base_state[lev],icomp,ncomp,base_state[lev].nGrowVect());
}

/**
 * Initialize density and pressure base state on every active AMR level.
 */
void
ERF::initHSE ()
{
    for (int lev = 0; lev <= finest_level; lev++)
    {
        initHSE(lev);
    }
}

/**
 * Enforces hydrostatic equilibrium when using terrain.
 *
 * @param[in]  lev  Integer specifying the current level
 * @param[out] dens MultiFab storing base state density
 * @param[out] pres MultiFab storing base state pressure
 * @param[out] pi   MultiFab storing base state Exner function
 * @param[out] th   MultiFab storing base state potential temperature
 * @param[out] qv   MultiFab storing base state water vapor mixing ratio
 * @param[in]  z_cc Pointer to MultiFab storing cell centered z-coordinates
 */
void
ERF::erf_enforce_hse (int lev,
                      MultiFab& dens, MultiFab& pres, MultiFab& pi, MultiFab& theta, MultiFab& qv,
                      std::unique_ptr<MultiFab>& z_cc)
{
    Real l_gravity = solverChoice.gravity;
    bool l_use_terrain = (solverChoice.mesh_type != MeshType::ConstantDz);

    const auto geomdata = geom[lev].data();
    const Real dz = geomdata.CellSize(2);
    const Real z_bot = geomdata.ProbLo(2);

    //
    // A box stacked on another box of this level continues from the pressure (and density) that
    //    box reached; see erf_init_dens_hse_dry.  The boxes are integrated in bands of equal lowest
    //    index, bottom up, and before each band the cells just below it are filled from the bands
    //    already done.  With a single band nothing is filled.
    //
    const Vector<int> bands = column_bands(dens.boxArray());

    for (const int klo_band : bands)
    {
        if (klo_band != bands[0]) {
            fill_below_band(dens, 0, 1, klo_band, IntVect(1,1,0), geom[lev]);
            fill_below_band(pres, 0, 1, klo_band, IntVect(1,1,0), geom[lev]);
        }

        for ( MFIter mfi(dens, TileNoZ()); mfi.isValid(); ++mfi )
        {
            // Create a flat box with same horizontal extent but only one cell in vertical
            const Box& tbz = mfi.nodaltilebox(2);
            int klo = tbz.smallEnd(2);
            int khi = tbz.bigEnd(2);

            if (klo != klo_band) { continue; }

            // Note we only grow by 1 because that is how big z_cc is.
            Box b2d = tbz; // Copy constructor
            b2d.grow(0,1);
            b2d.grow(1,1);
            b2d.setRange(2,0);

            // Intersect this box with the domain
            Box zdomain = convert(geom[lev].Domain(),tbz.ixType());
            b2d &= zdomain;

            // We integrate to the first cell (and below) by using rho in this cell
            // If gravity == 0 this is constant pressure
            // If gravity != 0, hence this is a wall, this gives gp0 = dens[0] * gravity
            // (dens_hse*gravity would also be dens[0]*gravity because we use foextrap for rho at k = -1)
            // Note ng_pres_hse = 1

           // p_0 (in ERF_Constants.H) is the pressure at z = 0 on every mesh, so the bottom
           // cell's pressure comes from its absolute height.  Over terrain, or with
           // geometry.prob_lo[2] != 0, the ground is not at z = 0 and its pressure is not p_0.
           // Note that gravity is positive

            Array4<Real>  rho_arr = dens.array(mfi);
            Array4<Real> pres_arr = pres.array(mfi);
            Array4<Real>   pi_arr =   pi.array(mfi);
            Array4<Real>   th_arr = theta.array(mfi);
            Array4<Real> zcc_arr;
            if (l_use_terrain) {
               zcc_arr = z_cc->array(mfi);
            }

            const Real rdOcp = solverChoice.rdOcp;

            ParallelFor(b2d, [=] AMREX_GPU_DEVICE (int i, int j, int)
            {
                // Set value at surface from Newton iteration for rho
                if (klo == 0)
                {
                    // Absolute heights of the centers of the bottom cell and of the ghost cell below it
                    // NOTE: the base-state BCs overwrite the ghost cell afterwards, except on moving
                    //       terrain, where this value is the one that is used.
                    Real hz, hz_below;
                    if (l_use_terrain) {
                        hz       = zcc_arr(i,j,klo);
                        hz_below = zcc_arr(i,j,klo-1);
                    } else {
                        hz       = z_bot + myhalf*dz;
                        hz_below = z_bot - myhalf*dz;
                    }

                    pres_arr(i,j,klo) = p_0 - hz * rho_arr(i,j,klo) * l_gravity;
                      pi_arr(i,j,klo) = getExnergivenP(pres_arr(i,j,klo), rdOcp);
                      th_arr(i,j,klo) = getRhoThetagivenP(pres_arr(i,j,klo)) / rho_arr(i,j,klo);

                    //
                    // Set ghost cell with dz and rho at boundary
                    // (We will set the rest of the ghost cells in the boundary condition routine)
                    //
                    pres_arr(i,j,klo-1) = p_0 - hz_below * rho_arr(i,j,klo) * l_gravity;
                      pi_arr(i,j,klo-1) = getExnergivenP(pres_arr(i,j,klo-1), rdOcp);
                      th_arr(i,j,klo-1) = getRhoThetagivenP(pres_arr(i,j,klo-1)) / rho_arr(i,j,klo-1);

                } else {

                    // If klo > 0 we use the value of pres_arr(i,j,klo-1): the pressure the box of this
                    //    level below reached or, where there is no such box, the one interpolated from
                    //    the coarser level.
                    Real dz_loc;
                    if (l_use_terrain) {
                        dz_loc = (zcc_arr(i,j,klo) - zcc_arr(i,j,klo-1));
                    } else {
                        dz_loc = dz;
                    }

                    Real dens_interp = myhalf*(rho_arr(i,j,klo) + rho_arr(i,j,klo-1));
                    pres_arr(i,j,klo) = pres_arr(i,j,klo-1) - dz_loc * dens_interp * l_gravity;

                    pi_arr(i,j,klo  ) = getExnergivenP(pres_arr(i,j,klo  ), rdOcp);
                    th_arr(i,j,klo  ) = getRhoThetagivenP(pres_arr(i,j,klo  )) / rho_arr(i,j,klo  );

                    pi_arr(i,j,klo-1) = getExnergivenP(pres_arr(i,j,klo-1), rdOcp);
                    th_arr(i,j,klo-1) = getRhoThetagivenP(pres_arr(i,j,klo-1)) / rho_arr(i,j,klo-1);
                }

                Real dens_interp;
                if (l_use_terrain) {
                    for (int k = klo+1; k <= khi; k++) {
                        Real dz_loc = (zcc_arr(i,j,k) - zcc_arr(i,j,k-1));
                        dens_interp = myhalf*(rho_arr(i,j,k) + rho_arr(i,j,k-1));
                        pres_arr(i,j,k) = pres_arr(i,j,k-1) - dz_loc * dens_interp * l_gravity;
                        pi_arr(i,j,k) = getExnergivenP(pres_arr(i,j,k), rdOcp);
                        th_arr(i,j,k) = getRhoThetagivenP(pres_arr(i,j,k)) / rho_arr(i,j,k);
                    }
                } else {
                    for (int k = klo+1; k <= khi; k++) {
                        dens_interp = myhalf*(rho_arr(i,j,k) + rho_arr(i,j,k-1));
                        pres_arr(i,j,k) = pres_arr(i,j,k-1) - dz * dens_interp * l_gravity;
                        pi_arr(i,j,k) = getExnergivenP(pres_arr(i,j,k), rdOcp);
                        th_arr(i,j,k) = getRhoThetagivenP(pres_arr(i,j,k)) / rho_arr(i,j,k);
                    }
                }
            });

        } // mfi
    } // band

     dens.FillBoundary(geom[lev].periodicity());
     pres.FillBoundary(geom[lev].periodicity());
       pi.FillBoundary(geom[lev].periodicity());
    theta.FillBoundary(geom[lev].periodicity());
       qv.FillBoundary(geom[lev].periodicity());
}
