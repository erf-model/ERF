/**
 * \file ERF_RebuildBaseState.cpp
 *
 * The base state of a level that a regrid made or remade, and the check that a level's base
 * state is in discrete hydrostatic balance (erf-model/ERF#5228, #5236).
 */

#include <ERF.H>
#include <iomanip>
#include <sstream>
#include <ERF_EOS.H>
#include <ERF_Constants.H>
#include <ERF_Utils.H>
#include <ERF_HSEUtils.H>
#include <ERF_ColumnBands.H>

using namespace amrex;

/**
 * Re-compute p_0 and pi_0 from rho_0, theta_0 and qv_0 over the valid region.
 *
 * @param[in,out] base_state_mf base state, with all BaseState components
 * @param[in]     l_rdOcp       R_d / c_p
 */
void
recompute_p_pi_hse (MultiFab& base_state_mf, const Real l_rdOcp)
{
    for (MFIter mfi(base_state_mf, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Box bx = mfi.tilebox();

        const Array4<Real>& bs = base_state_mf.array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real rhotheta = bs(i,j,k,BaseState::r0_comp) * bs(i,j,k,BaseState::th0_comp);
            bs(i,j,k,BaseState::p0_comp)  = getPgivenRTh(rhotheta, bs(i,j,k,BaseState::qv0_comp));
            bs(i,j,k,BaseState::pi0_comp) = getExnergivenRTh(rhotheta, l_rdOcp, bs(i,j,k,BaseState::qv0_comp));
        });
    }
}

/**
 * A copy of bs, a base state of level lev, on the boxes of bs's BoxArray grown laterally by
 * grow, and level lev's heights on the same boxes.
 *
 * The grown boxes overlap where bs's boxes are neighbors; a column they share is built from
 * the same heights in each.  A base state built in their valid cells and copied back from
 * those alone, base_state.ParallelCopy(bs_g, 0, 0, ncomp, IntVect(0,0,ng[2]), bs.nGrowVect()),
 * therefore holds in each of bs's lateral ghost cells (grow = bs's lateral ghost cells) the
 * column it would hold were the cell valid, the same whichever box it is a ghost cell of.
 *
 * Where the heights of a whole column are known without z_phys_nd[lev] (MeshType::ConstantDz
 * and StretchedDz, which are flat), the grown boxes span the full height of the domain, so
 * that each column is built from the bottom of the domain up, as on level 0.  The base state
 * then does not depend on where the level's boxes start: a box that starts above the bottom
 * would otherwise start its column from the coarse interpolation below it, and boxes that
 * start at different heights would build the same height differently (erf-model/ERF#5308).
 * Over terrain (MeshType::VariableDz) the heights of the level are known only on its grids,
 * and the grown boxes keep the vertical range of their box.
 *
 * The lateral ghost cells of bs_g, z_nd_g and z_cc_g are there for constructions that also
 * write the ring around the cells they are given; what lands in them is not to be used.
 * bs_g's cells that bs does not cover take the values of the nearest cell it does; where
 * z_phys_nd[lev] does not reach z_nd_g's they start from the heights of the flat mesh.
 *
 * @param[in]  lev    level of bs
 * @param[in]  bs     base state to copy, valid and ghost cells
 * @param[in]  grow   lateral growth of the boxes, at most bs's lateral ghost cells
 * @param[in]  ng     ghost cells of bs_g, z_nd_g and z_cc_g; ng[2] at most bs's vertical ones
 * @param[out] bs_g   the copy
 * @param[out] z_nd_g z_phys_nd[lev] on the grown boxes (nodal)
 * @param[out] z_cc_g the cell-center heights on the grown boxes, as make_zcc forms them
 */
void
ERF::make_base_state_on_grown_boxes (int lev, const MultiFab& bs, int grow, const IntVect& ng,
                                     MultiFab& bs_g,
                                     std::unique_ptr<MultiFab>& z_nd_g,
                                     std::unique_ptr<MultiFab>& z_cc_g)
{
    const IntVect ngb = bs.nGrowVect();
    AMREX_ALWAYS_ASSERT(grow <= ngb[0] && grow <= ngb[1] && ng[2] <= ngb[2]);
    AMREX_ALWAYS_ASSERT(z_phys_nd[lev] != nullptr);
    AMREX_ALWAYS_ASSERT(z_phys_nd[lev]->nGrowVect().allGE(IntVect(grow, grow, ng[2])));

    // The boxes grown inside the domain only: outside it the heights need not be set yet and
    //    the boundary conditions fill the base state, and across a periodic boundary the
    //    columns are the periodic images of columns inside it (which not every construction
    //    integrates where it lies outside the domain)
    const Box& dom_g = geom[lev].Domain();
    const bool full_columns = (solverChoice.mesh_type != MeshType::VariableDz);
    BoxList bl;
    for (int n = 0; n < static_cast<int>(bs.boxArray().size()); ++n) {
        Box b = bs.boxArray()[n];
        b.grow(0, grow); b.grow(1, grow);
        if (full_columns) {
            b.setRange(2, dom_g.smallEnd(2), dom_g.length(2));
        } else {
            b.setRange(2, bs.boxArray()[n].smallEnd(2), bs.boxArray()[n].length(2));
        }
        bl.push_back(b & dom_g);
    }
    const BoxArray ba_g(std::move(bl));
    const DistributionMapping& dm = bs.DistributionMap();

    //
    // Each copy takes the source's ghost cells first and then its valid cells, so that a cell
    //    some box of the source holds as valid gets that value: ParallelCopy does not order
    //    overlapping sources, and a ghost cell (or a ghost node, where nodal boxes share a
    //    face) need not agree with the valid data it overlaps.
    //
    bs_g.define(ba_g, dm, bs.nComp(), ng);
    bs_g.ParallelCopy(bs, 0, 0, bs.nComp(), ngb, ng);
    bs_g.ParallelCopy(bs, 0, 0, bs.nComp(), IntVect(0), ng);

    // The lateral ghost cells of bs_g lie beyond bs's ghost cells, and in a full column the
    //    cells above and below the box's own vertical ghost cells are not in bs either: give
    //    them the values of the nearest cell that is, so that a construction that reads them
    //    (e.g. the cell below a box that starts above the bottom) sees a value of the right size
    for (MFIter mfi(bs_g); mfi.isValid(); ++mfi) {
        const Box vb = mfi.validbox();
        const Box sb = bs.boxArray()[mfi.index()];
        const auto lo = lbound(vb);
        const auto hi = ubound(vb);
        const int klo_s = amrex::max(sb.smallEnd(2) - ngb[2], vb.smallEnd(2) - ng[2]);
        const int khi_s = amrex::min(sb.bigEnd(2)   + ngb[2], vb.bigEnd(2)   + ng[2]);
        const auto& b = bs_g.array(mfi);
        ParallelFor(mfi.fabbox(), bs_g.nComp(), [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            const int ii = amrex::min(amrex::max(i, lo.x), hi.x);
            const int jj = amrex::min(amrex::max(j, lo.y), hi.y);
            const int kk = amrex::min(amrex::max(k, klo_s), khi_s);
            if (ii != i || jj != j || kk != k) { b(i,j,k,n) = b(ii,jj,kk,n); }
        });
    }

    BoxArray ba_nd(ba_g);
    ba_nd.surroundingNodes();
    z_nd_g = std::make_unique<MultiFab>(ba_nd, dm, 1, ng);
    {
        // The heights of the flat mesh: uniform, or the stretched levels (extended past
        //    either end by the end spacing)
        const Real z_lo = geom[lev].ProbLo(2);
        const Real dz   = geom[lev].CellSize(2);
        const bool stretched = (solverChoice.mesh_type == MeshType::StretchedDz);
        const int  nzs = stretched ? static_cast<int>(zlevels_stag[lev].size()) : 0;
        Gpu::DeviceVector<Real> d_zs(nzs);
        if (stretched) {
            AMREX_ALWAYS_ASSERT(nzs >= 2);
            Gpu::copy(Gpu::hostToDevice, zlevels_stag[lev].begin(), zlevels_stag[lev].end(), d_zs.begin());
        }
        const Real* zs = d_zs.data();
        for (MFIter mfi(*z_nd_g); mfi.isValid(); ++mfi) {
            const auto& z = z_nd_g->array(mfi);
            ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (stretched) {
                    if (k < 0) {
                        z(i,j,k) = zs[0] + static_cast<Real>(k) * (zs[1] - zs[0]);
                    } else if (k > nzs-1) {
                        z(i,j,k) = zs[nzs-1] + static_cast<Real>(k-nzs+1) * (zs[nzs-1] - zs[nzs-2]);
                    } else {
                        z(i,j,k) = zs[k];
                    }
                } else {
                    z(i,j,k) = z_lo + static_cast<Real>(k) * dz;
                }
            });
        }
        Gpu::streamSynchronize();
    }
    z_nd_g->ParallelCopy(*z_phys_nd[lev], 0, 0, 1, z_phys_nd[lev]->nGrowVect(), ng);
    z_nd_g->ParallelCopy(*z_phys_nd[lev], 0, 0, 1, IntVect(0), ng);

    z_cc_g = std::make_unique<MultiFab>(ba_g, dm, 1, ng);
    make_zcc(geom[lev], *z_nd_g, *z_cc_g);
}

/**
 * Copy a base state built by make_base_state_on_grown_boxes back into bs.
 *
 * Each box's valid cells (and the cells above and below them) come from that box's own grown
 * box, and the ghost cells that lie in another box's valid region from that box: grown boxes
 * that start at different heights integrate a column they share from different cells, so they
 * need not agree there.  The other lateral ghost cells inside the domain come from the grown
 * boxes (across a periodic boundary, from the periodic image), and those outside it from the
 * nearest cell inside it, until the boundary conditions fill them.
 *
 * @param[in]     lev  level of bs
 * @param[in,out] bs   base state, with the BoxArray and DistributionMapping bs_g was made from
 * @param[in]     bs_g the base state built on the grown boxes
 */
void
ERF::copy_base_state_from_grown_boxes (int lev, MultiFab& bs, const MultiFab& bs_g)
{
    const IntVect ngb = bs.nGrowVect();
    const int     ngz = std::min(ngb[2], bs_g.nGrowVect()[2]);
    const int     nc  = bs.nComp();

    bs.ParallelCopy(bs_g, 0, 0, nc, IntVect(0,0,ngz), ngb, geom[lev].periodicity());

    for (MFIter mfi(bs); mfi.isValid(); ++mfi) {
        const Box vb = amrex::grow(mfi.validbox(), IntVect(0,0,ngz));
        const auto& d = bs.array(mfi);
        const auto& g = bs_g.const_array(mfi);
        ParallelFor(vb, nc, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            d(i,j,k,n) = g(i,j,k,n);
        });
    }

    bs.FillBoundary(geom[lev].periodicity());

    Box dom_g(geom[lev].Domain());
    for (int dir = 0; dir < 2; ++dir) {
        if (geom[lev].isPeriodic(dir)) { dom_g.grow(dir, ngb[dir]); }
    }
    const auto dlo = lbound(dom_g);
    const auto dhi = ubound(dom_g);
    for (MFIter mfi(bs); mfi.isValid(); ++mfi) {
        const auto& d = bs.array(mfi);
        ParallelFor(mfi.fabbox(), nc, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            const int ii = amrex::min(amrex::max(i, dlo.x), dhi.x);
            const int jj = amrex::min(amrex::max(j, dlo.y), dhi.y);
            if (ii != i || jj != j) { d(i,j,k,n) = d(ii,jj,k,n); }
        });
    }
}

/**
 * Rebuild base_state[lev] after a regrid made or remade level lev (> 0).
 *
 * A regrid fills a new or remade level's base state by conservative interpolation from the
 * coarser level.  Next to the bottom and top walls that interpolation has no vertical slope,
 * so p_0 in the two cells nearest each wall is out of discrete hydrostatic balance by about
 * rho_0 g dz, and the c/f ghost cells of a level whose grids changed get those values too.
 * The remade level then no longer matches one built at the same place from scratch.  Here
 * the base state is built again on the new grids, by the same construction as at
 * initialization wherever the run can repeat it, and from the coarser level otherwise.
 *
 * Called after base_state[lev] has been defined on the new grids and the terrain arrays and
 * physbcs of the level have been made.
 *
 * @param[in] lev level that was made or remade
 */
void
ERF::rebuild_base_state (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0);

    if (solverChoice.init_type == InitType::Input_Sounding &&
        solverChoice.sounding_type != SoundingType::ConstantDensity)
    {
        // The same steps as init_from_input_sounding for a fine level, so that a remade level
        // has the base state a level built from scratch on the same grids has
        base_state[lev-1].FillBoundary(geom[lev-1].periodicity());
        InterpFromCoarseLevel(base_state[lev], base_state[lev].nGrowVect(),
                              IntVect(0,0,0), // do not fill ghost cells outside the domain
                              base_state[lev-1], 0, 0, base_state[lev].nComp(),
                              geom[lev-1], geom[lev],
                              refRatio(lev-1), &cell_cons_interp,
                              domain_bcs_type, BaseBCVars::rho0_bc_comp);
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());

        rebuild_base_state_from_input_sounding(lev, base_state[lev]);
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
    }
    else if (solverChoice.init_type == InitType::WRFInput)
    {
        // RemakeLevel and MakeNewLevelFromCoarse have already rebuilt it with
        // rebuild_base_state_from_wrfinput, or read it from this level's own file
    }
    else if (solverChoice.init_type == InitType::Metgrid ||
             solverChoice.init_type == InitType::NCFile)
    {
        // Only the coarse level holds the data these were initialized from
        rebuild_base_state_from_coarse(lev);
    }
    else
    {
        // Uniform, ConstantDensity, ConstantDensityLinearTheta, Isentropic, MoistBaseState,
        // HindCast, and an input sounding of SoundingType::ConstantDensity: the hydrostatic
        // construction of initHSE, as at initialization
        initHSE(lev);
    }

    base_state[lev].FillBoundary(geom[lev].periodicity());

    check_base_state_hse(lev, "after a regrid");
}

/**
 * Rebuild base_state[lev] from the coarser level alone, in discrete hydrostatic balance.
 *
 * theta_0 and qv_0 are interpolated from the coarser level; they vary smoothly and are kept.
 * In each column of the valid region and of the lateral ghost cells, the lowest cell
 * of the level is then given the density that puts it in hydrostatic balance with the coarse
 * cell that contains it, integrating from the height of that coarse cell's center to its own,
 * and the column is integrated upward from there with rebalance_columns.  p_0 and pi_0 follow
 * from the equation of state.  Working in physical heights, this also holds where the fine
 * terrain differs from the coarse terrain.
 *
 * @param[in] lev level to rebuild (> 0)
 */
void
ERF::rebuild_base_state_from_coarse (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0);

    // Everything the construction below does not overwrite: ghost cells below a level that
    // starts above the bottom, and outside the domain
    interp_base_state_from_coarse(lev);

    if (!solverChoice.use_gravity) { return; }

    const BoxArray& ba = base_state[lev].boxArray();
    const DistributionMapping& dm = base_state[lev].DistributionMap();
    const Box& domain = geom[lev].Domain();

    // The column integration continues a box from the box below it only through
    // rebalance_columns' bands, which do not extend to the lateral ghost cells built here
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(column_bands(ba).size() == 1,
        "Rebuilding the base state of a regridded level from the coarser level requires "
        "every grid of the level to span the level's full height (no split in z)");

    // The valid region and the lateral ghost cells inside the domain, as grids of their own,
    //    so that each ghost column is built as it would be were it valid
    const IntVect ngb = base_state[lev].nGrowVect();
    BoxList bl;
    for (int n = 0; n < static_cast<int>(ba.size()); ++n) {
        Box b = ba[n];
        b.grow(0,ngb[0]); b.grow(1,ngb[1]);
        b &= domain;
        bl.push_back(b);
    }
    const BoxArray gba(std::move(bl));
    BoxArray gba_nd(gba); gba_nd.surroundingNodes();

    const int ncomp = BaseState::num_comps;
    MultiFab work(gba, dm, ncomp, 0);
    work.ParallelCopy(base_state[lev], 0, 0, ncomp, base_state[lev].nGrowVect(), IntVect(0));

    MultiFab z_nd(gba_nd, dm, 1, 0);
    z_nd.ParallelCopy(*z_phys_nd[lev], 0, 0, 1, z_phys_nd[lev]->nGrowVect(), IntVect(0));

    // The coarse cell containing each fine cell: p_0, theta_0, qv_0 and the height of its center
    enum { Pc = 0, Thc, Qvc, Zc, n_crse };
    MultiFab crse(base_state[lev-1].boxArray(), base_state[lev-1].DistributionMap(), n_crse, 1);
    base_state[lev-1].FillBoundary(geom[lev-1].periodicity());
    MultiFab::Copy(crse, base_state[lev-1], BaseState::p0_comp,  Pc,  1, 1);
    MultiFab::Copy(crse, base_state[lev-1], BaseState::th0_comp, Thc, 1, 1);
    MultiFab::Copy(crse, base_state[lev-1], BaseState::qv0_comp, Qvc, 1, 1);
    MultiFab::Copy(crse, *z_phys_cc[lev-1], 0, Zc, 1, 1);

    MultiFab seed(gba, dm, n_crse, 0);
    Vector<BCRec> bcs(n_crse, domain_bcs_type[BCVars::cons_bc]);
    InterpFromCoarseLevel(seed, IntVect(0), IntVect(0), crse, 0, 0, n_crse,
                          geom[lev-1], geom[lev], refRatio(lev-1), &pc_interp, bcs, 0);

#ifdef AMREX_USE_FLOAT
    const Real tol = Real(1.0e-6);
#else
    const Real tol = Real(1.0e-10);
#endif
    const Real grav = CONST_GRAV;

    for (MFIter mfi(work); mfi.isValid(); ++mfi)
    {
        const int klo = mfi.validbox().smallEnd(2);
        Box slab = mfi.validbox(); slab.makeSlab(2, klo);

        const Array4<Real      >& w   = work.array(mfi);
        const Array4<Real const>& s   = seed.const_array(mfi);
        const Array4<Real const>& zna = z_nd.const_array(mfi);

        ParallelFor(slab, [=,RdoCp_d=RdoCp] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // From the coarse cell center ...
            const Real P_lo  = s(i,j,k,Pc);
            const Real Th_lo = s(i,j,k,Thc);
            const Real qv_lo = s(i,j,k,Qvc);
            const Real z_lo  = s(i,j,k,Zc);

            // ... to the center of this fine cell, at the height rebalance_columns uses
            const Real z_hi = Real(0.125) * (zna(i,j,k  ) + zna(i+1,j,k  ) + zna(i,j+1,k  ) + zna(i+1,j+1,k  )
                                            +zna(i,j,k+1) + zna(i+1,j,k+1) + zna(i,j+1,k+1) + zna(i+1,j+1,k+1));
            const Real dz = z_hi - z_lo;

            const Real R_lo = getRhogivenThetaPress(Th_lo, P_lo, RdoCp_d, qv_lo);
            const Real C    = -P_lo + myhalf * R_lo * (one + qv_lo) * grav * dz;

            const Real Th_hi = w(i,j,k,BaseState::th0_comp);
            const Real qv_hi = w(i,j,k,BaseState::qv0_comp);
            Real P_hi = P_lo;
            Real T_hi = getTgivenPandTh(P_hi, Th_hi, RdoCp_d);
            Real R_hi = getRhogivenThetaPress(Th_hi, P_hi, RdoCp_d, qv_hi);
            Real F    = P_hi + myhalf * R_hi * (one + qv_hi) * grav * dz + C;

            HSEutils::Newton_Raphson_hse(tol, RdoCp_d, dz, grav, C, Th_hi, T_hi,
                                         qv_hi, qv_hi, P_hi, R_hi, F, true);

            w(i,j,k,BaseState::r0_comp) = R_hi;
        });
    }

    // Integrate each column upward from that cell, holding theta_0 and qv_0
    MultiFab r_w (work, make_alias, BaseState::r0_comp,  1);
    MultiFab th_w(work, make_alias, BaseState::th0_comp, 1);
    MultiFab qv_w(work, make_alias, BaseState::qv0_comp, 1);
    const bool maintain_Th = true;
    rebalance_columns(r_w, th_w, qv_w, qv_w, &z_nd, geom[lev], maintain_Th);

    recompute_p_pi_hse(work, solverChoice.rdOcp);

    // Back into the valid region and the lateral ghost cells
    base_state[lev].ParallelCopy(work, 0, 0, ncomp, IntVect(0), IntVect(ngb[0],ngb[1],0));

    // The vertical ghost cells inside the domain, in balance with the grid next to them
    continue_base_state_hse_vertical(lev, base_state[lev]);

    (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
}

/**
 * Continue the discrete hydrostatic balance of a refined level's base state into the cells
 * inside the domain that are next to the level's grids in z but in none of them.
 *
 * A grid that stops below the top of the domain (or starts above its bottom) has ghost cells
 * above (below) it that no grid of the level covers. The constructions of the base state
 * balance the valid cells only (rebalance_columns integrates each column from the bottom of its
 * grid to its top), and leave in those cells what the coarser level was interpolated to or the
 * sounding sampled there, which is not in discrete balance with the cell next to it: over a
 * 500 m hill the face between the top valid cell and the cell above was out by 50 Pa. The state
 * in those cells is filled as a perturbation from this base state, so a resting atmosphere
 * holds the same imbalance in its full pressure, and on a terrain-fitted mesh the horizontal
 * pressure gradient of the top cells, which reaches into those cells through the slope of the
 * coordinate surfaces, then drives a flow along them.
 *
 * Each such cell is given one value for the whole level, whichever grid holds it as a ghost
 * cell (a cell below one grid can be a lateral ghost cell of the grid next to it, which starts
 * lower): the columns are taken over the full height of the domain, and in each column a cell
 * no grid covers, within the base state's ghost cells in z of a covered cell, is integrated from
 * the nearer of the covered cells below and above it (the one below if they are as near) --
 * so that between two grids stacked in a column with a gap between them the one face that
 * cannot be in balance with both lies in the middle of the gap -- holding theta_0 and qv_0, by the same discrete relation
 * rebalance_columns uses between two cells, with the density each covered cell holds; p_0 and
 * pi_0 follow from the equation of state. Those cells only are then written into every grid
 * that holds them; every other cell is left as it was.
 *
 * Not done on level 0 (every cell inside the domain is in a grid), without gravity, on EB, and
 * for the init types whose base state is not built in hydrostatic balance.
 *
 * @param[in]     lev level of bs (nothing is done on level 0)
 * @param[in,out] bs  base state on lev's grids, its valid cells balanced
 */
void
ERF::continue_base_state_hse_vertical (int lev, MultiFab& bs)
{
    if (lev == 0 || !solverChoice.use_gravity) { return; }
    if (solverChoice.terrain_type == TerrainType::EB) { return; }
    if (solverChoice.init_type == InitType::Uniform ||
        solverChoice.init_type == InitType::ConstantDensityLinearTheta) { return; }

    const Box&    domain = geom[lev].Domain();
    const IntVect ngb    = bs.nGrowVect();
    const int     ngz    = ngb[2];
    const int     nc     = bs.nComp();
    if (ngz == 0) { return; }

    const Real grav  = CONST_GRAV;
    const Real rdOcp = solverChoice.rdOcp;
#ifdef AMREX_USE_FLOAT
    const Real tol   = Real(1.0e-6);
#else
    const Real tol   = Real(1.0e-10);
#endif

    // Every grid's ghost cells that are valid cells of another grid hold those values
    bs.FillBoundary(geom[lev].periodicity());

    // Which cells a grid of the level covers, in every grid's valid and ghost cells
    iMultiFab covered(bs.boxArray(), bs.DistributionMap(), 1, ngb);
    covered.setVal(0);
    covered.setVal(1, 0);   // the valid cells only
    covered.FillBoundary(geom[lev].periodicity());

    // The columns: the grids grown laterally by the base state's ghost cells, inside the
    //    domain, over its full height
    BoxList bl;
    for (int n = 0; n < static_cast<int>(bs.boxArray().size()); ++n) {
        Box c = bs.boxArray()[n];
        c.grow(0, ngb[0]); c.grow(1, ngb[1]);
        c.setRange(2, domain.smallEnd(2), domain.length(2));
        bl.push_back(c & domain);
    }
    BoxArray ba_col(std::move(bl));
    ba_col.removeOverlap();
    const DistributionMapping dm_col(ba_col);

    // Each grid with its lateral ghost cells inside the domain, over the grid's own range in z:
    //    the cells the constructions build as columns of the grid (the same in every grid they
    //    are a ghost cell of), which start the columns no grid covers
    BoxList bl_side;
    for (int n = 0; n < static_cast<int>(bs.boxArray().size()); ++n) {
        Box c = bs.boxArray()[n];
        c.grow(0, ngb[0]); c.grow(1, ngb[1]);
        bl_side.push_back(c & domain);
    }
    const BoxArray ba_side(std::move(bl_side));
    MultiFab  side(ba_side, bs.DistributionMap(), nc, 0);
    iMultiFab side_one(ba_side, bs.DistributionMap(), 1, 0);
    side_one.setVal(1);
    for (MFIter mfi(bs); mfi.isValid(); ++mfi) {
        const Box sb = ba_side[mfi.index()];
        side[mfi].template copy<RunOn::Device>(bs[mfi], sb, 0, sb, 0, nc);
    }

    MultiFab  col(ba_col, dm_col, nc, 0);
    iMultiFab col_cov(ba_col, dm_col, 1, 0);
    iMultiFab col_side(ba_col, dm_col, 1, 0);
    iMultiFab col_set(ba_col, dm_col, 1, 0);
    col.setVal(zero);
    col_cov.setVal(0);
    col_side.setVal(0);
    col_set.setVal(0);
    col.ParallelCopy(bs, 0, 0, nc, ngb, IntVect(0));
    col.ParallelCopy(side, 0, 0, nc, IntVect(0), IntVect(0));
    col_cov.ParallelCopy(covered, 0, 0, 1, ngb, IntVect(0));
    col_side.ParallelCopy(side_one, 0, 0, 1, IntVect(0), IntVect(0));

    // The heights of the cell centers, from the nodes as rebalance_columns forms them, or from
    //    dz on a mesh without them
    const bool use_nodes = (SolverChoice::mesh_type != MeshType::ConstantDz);
    std::unique_ptr<MultiFab> col_znd;
    if (use_nodes) {
        BoxArray ba_nd(ba_col); ba_nd.surroundingNodes();
        col_znd = std::make_unique<MultiFab>(ba_nd, dm_col, 1, 0);
        col_znd->setVal(zero);
        col_znd->ParallelCopy(*z_phys_nd[lev], 0, 0, 1, z_phys_nd[lev]->nGrowVect(), IntVect(0));
    }
    const Real z_lo = geom[lev].ProbLo(2);
    const Real dz0  = geom[lev].CellSize(2);

    for (MFIter mfi(col); mfi.isValid(); ++mfi)
    {
        const Box& cb = mfi.validbox();
        const int  dlo = cb.smallEnd(2);
        const int  dhi = cb.bigEnd(2);
        Box slab = cb; slab.setRange(2, dlo);

        const Array4<Real>        b   = col.array(mfi);
        const Array4<int const>   cov_g = col_cov.const_array(mfi);
        const Array4<int const>   sid   = col_side.const_array(mfi);
        const Array4<int>         set   = col_set.array(mfi);
        const Array4<Real const>  zn  = (use_nodes) ? col_znd->const_array(mfi) : Array4<Real const>{};

        ParallelFor(slab, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            // The cells the column starts from: those a grid covers, or in a column no grid
            //    covers (a lateral ghost column of the level) those built as a grid's columns
            bool has_valid = false;
            for (int k = dlo; k <= dhi; ++k) { if (cov_g(i,j,k)) { has_valid = true; break; } }
            auto cov = [=] (int ii, int jj, int kk) {
                return (has_valid) ? (cov_g(ii,jj,kk) != 0) : (sid(ii,jj,kk) != 0);
            };
            // In such a column those cells are made the same in every grid that holds them
            if (!has_valid) {
                for (int k = dlo; k <= dhi; ++k) { if (sid(i,j,k)) { set(i,j,k) = 1; } }
            }

            auto zcc = [=] (int k) {
                if (!zn) { return z_lo + (Real(k) + myhalf) * dz0; }
                return Real(0.125) * (zn(i,j,k  ) + zn(i+1,j,k  ) + zn(i,j+1,k  ) + zn(i+1,j+1,k  )
                                     +zn(i,j,k+1) + zn(i+1,j,k+1) + zn(i,j+1,k+1) + zn(i+1,j+1,k+1));
            };

            // Cell k from cell kn next to it, holding theta_0 and qv_0 in cell k.  The density of
            //    cell kn is the one it holds, which is what the balance is measured with (not
            //    every construction leaves it exactly the equation of state of p_0 and theta_0)
            auto balance = [=] (int k, int kn) {
                const Real qv_n = b(i,j,kn,BaseState::qv0_comp);
                const Real p_n  = b(i,j,kn,BaseState::p0_comp);
                const Real r_n  = b(i,j,kn,BaseState::r0_comp);
                const Real th   = b(i,j,k ,BaseState::th0_comp);
                const Real qv   = b(i,j,k ,BaseState::qv0_comp);
                if (!(p_n > zero) || !(r_n > zero) || !(th > zero)) { return false; }
                const Real dz   = zcc(k) - zcc(kn);
                const Real C    = -p_n + myhalf * r_n * (one + qv_n) * grav * dz;

                Real P = p_n;
                Real T = getTgivenPandTh(P, th, rdOcp);
                Real R = getRhogivenThetaPress(th, P, rdOcp, qv);
                Real F = P + myhalf * R * (one + qv) * grav * dz + C;
                HSEutils::Newton_Raphson_hse(tol, rdOcp, dz, grav, C, th, T, qv, qv, P, R, F, true);

                b(i,j,k,BaseState::r0_comp ) = R;
                b(i,j,k,BaseState::p0_comp ) = P;
                b(i,j,k,BaseState::pi0_comp) = getExnergivenP(P, rdOcp);
                return true;
            };

            // The distance from cell k to the nearest covered cell below (dir -1) or above (+1),
            //    if it is within ngz cells
            const int far = ngz + 1;
            auto dist = [=] (int k, int dir) {
                for (int m = 1; m <= ngz; ++m) {
                    const int kk = k + dir*m;
                    if (kk < dlo || kk > dhi) { break; }
                    if (cov(i,j,kk)) { return m; }
                }
                return far;
            };

            // Each cell no grid covers is integrated from the nearer of the covered cells below
            //    and above it (the one below if they are as near), so that between two grids
            //    stacked in a column the one face that cannot be in balance with both lies in
            //    the middle of the gap.  Up from below first, then down from above.
            for (int k = dlo; k <= dhi; ++k) {
                if (cov(i,j,k)) { continue; }
                const int db = dist(k,-1);
                if (db <= ngz && db <= dist(k,+1) && balance(k, k-1)) { set(i,j,k) = 1; }
            }
            for (int k = dhi; k >= dlo; --k) {
                if (cov(i,j,k) || set(i,j,k)) { continue; }
                const int da = dist(k,+1);
                if (da <= ngz && da < dist(k,-1) && balance(k, k+1)) { set(i,j,k) = 1; }
            }
        });
    }

    // Into every grid's copy of the cells set above, and nothing else
    MultiFab  tmp(bs.boxArray(), bs.DistributionMap(), nc, ngb);
    iMultiFab tmp_set(bs.boxArray(), bs.DistributionMap(), 1, ngb);
    tmp.setVal(zero);
    tmp_set.setVal(0);
    tmp.ParallelCopy(col, 0, 0, nc, IntVect(0), ngb, geom[lev].periodicity());
    tmp_set.ParallelCopy(col_set, 0, 0, 1, IntVect(0), ngb, geom[lev].periodicity());

    for (MFIter mfi(bs); mfi.isValid(); ++mfi)
    {
        const Array4<Real>       d  = bs.array(mfi);
        const Array4<Real const> t  = tmp.const_array(mfi);
        const Array4<int  const> ts = tmp_set.const_array(mfi);
        ParallelFor(mfi.fabbox(), nc, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            if (ts(i,j,k)) { d(i,j,k,n) = t(i,j,k,n); }
        });
    }
}

/**
 * Check that base_state[lev] is in discrete hydrostatic balance, and abort (or warn) if it
 * is not.
 *
 * The residual is dp_0/dz + rho_0 (1 + qv_0) |g| between vertically adjacent cells of the
 * same grid, with dz the distance between the cell centers (z_phys_cc), which is the balance
 * rebalance_columns and the initializations enforce (and, below the finest level of a nested
 * base state, build_nested_base_state).  It is checked over the valid region, as
 * compute_max_pressure_gradient_diagnostic does, and on a refined level also on the face between
 * a grid's top cell and the cell above it, and between its bottom cell and the cell below it,
 * where that cell is inside the domain, in no grid of the level, and given its base state from
 * this grid (continue_base_state_hse_vertical; the cell below is not when the cell below it is
 * covered, the cell between two grids being integrated from the lower one).  The state there is a
 * perturbation from that base state, and the top and bottom cells reach into it.  The tolerance is
 * the one compute_max_pressure_gradient_diagnostic uses.
 *
 * Not checked: runs without gravity, EB (covered cells hold no meaningful base state), and
 * the init types whose base state is not built in hydrostatic balance (Uniform and
 * ConstantDensityLinearTheta, which skip erf_enforce_hse).
 *
 * A restart only warns: a checkpoint written before the base state of a refined level was
 * rebuilt in balance (erf-model/ERF#5228, #5236) holds one that is not, and the run that
 * wrote it should still be able to continue.
 *
 * @param[in] lev           level to check
 * @param[in] when          when the check is made, for the message
 * @param[in] abort_if_fail abort if out of balance (else print a warning)
 */
void
ERF::check_base_state_hse (int lev, const std::string& when, bool abort_if_fail)
{
    if (!solverChoice.use_gravity) { return; }
    if (solverChoice.terrain_type == TerrainType::EB) { return; }
    if (solverChoice.init_type == InitType::Uniform ||
        solverChoice.init_type == InitType::ConstantDensityLinearTheta) { return; }

    const MultiFab& bs = base_state[lev];
    const MultiFab& zcc = *z_phys_cc[lev];
    const Real grav    = CONST_GRAV;

    // The residual on each face, kept per cell (the upper one) so that its largest value can
    //    be located; the ghost cells hold the faces outside the grid
    const int  ngz = bs.nGrowVect()[2];
    const Box& domain = geom[lev].Domain();
    MultiFab res(bs.boxArray(), bs.DistributionMap(), 1, ngz);
    res.setVal(zero);

    // Which cells a grid of the level covers, for the faces outside the grids
    iMultiFab covered(bs.boxArray(), bs.DistributionMap(), 1, IntVect(0,0,ngz));
    covered.setVal(0);
    covered.setVal(1, 0);
    covered.FillBoundary(geom[lev].periodicity());

    for (MFIter mfi(bs); mfi.isValid(); ++mfi)
    {
        // Faces between cells k-1 and k of this grid, and on a refined level the faces between
        //    the grid and the cells just above and below it (see above)
        const Box& vb = mfi.validbox();
        const int  klo = vb.smallEnd(2);
        const int  khi = vb.bigEnd(2);
        Box bx = vb;
        if (lev > 0) {
            if (klo   > domain.smallEnd(2)) { bx.growLo(2,1); }
            if (khi   < domain.bigEnd(2))   { bx.growHi(2,1); }
        }
        bx.growLo(2,-1);
        if (!bx.ok()) { continue; }

        const Array4<Real const>& b = bs.const_array(mfi);
        const Array4<Real const>& zc = zcc.const_array(mfi);
        const Array4<Real      >& r = res.array(mfi);
        const Array4<int  const>& cv = covered.const_array(mfi);
        const int dlo = domain.smallEnd(2);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // The face above the grid's top cell, where the cell above is in no grid
            if (k == khi+1 && cv(i,j,k)) { return; }
            // The face below its bottom cell, where the cell below is in no grid and the cell
            //    below that is not covered either (else it is integrated from there)
            if (k == klo && k-1 < klo) {
                // k == klo is the face between klo-1 and klo
                if (cv(i,j,k-1)) { return; }
                if (k-2 >= dlo && cv.contains(i,j,k-2) && cv(i,j,k-2)) { return; }
            }

            // (z_phys_cc may hold fewer ghost cells in z than the base state)
            if (!zc.contains(i,j,k) || !zc.contains(i,j,k-1)) { return; }

            // The distance between the cell centers, which the vertical pressure gradient uses:
            //    the average of the nodes, as rebalance_columns forms it, except below the
            //    finest level where the base state is nested (ERF_NestedBaseState.cpp)
            const Real dz  = zc(i,j,k) - zc(i,j,k-1);
            const Real rhi = b(i,j,k  ,BaseState::r0_comp) * (one + b(i,j,k  ,BaseState::qv0_comp));
            const Real rlo = b(i,j,k-1,BaseState::r0_comp) * (one + b(i,j,k-1,BaseState::qv0_comp));
            r(i,j,k) = std::abs((b(i,j,k,BaseState::p0_comp) - b(i,j,k-1,BaseState::p0_comp)) / dz
                                + myhalf * grav * (rhi + rlo));
        });
    }

    const Real max_res   = res.max(0, ngz);
    const IntVect loc    = res.maxIndex(0, ngz);

    // As in compute_max_pressure_gradient_diagnostic: a fixed bound, or the roundoff in p_0
    // spread over one vertical cell where that is larger (single precision)
    const Real tol_fixed    = Real(1.e-8);
    const Real p_max        = bs.max(BaseState::p0_comp);
    const Real dz_for_tol   = (lev < static_cast<int>(dz_min.size()) && dz_min[lev] > Real(0))
                            ? dz_min[lev] : geom[lev].CellSize(2);
    const Real tol_roundoff = Real(16) * std::numeric_limits<Real>::epsilon() * p_max / dz_for_tol;
    const Real tol          = std::max(tol_fixed, tol_roundoff);

    if (verbose > 0) {
        Print() << "Base state at level " << lev << " " << when
                << ": max |dp0/dz + rho0*|g|| = " << max_res << " at face " << loc
                << " (tolerance " << tol << ")" << std::endl;
    }
    if (!(max_res <= tol)) {
        std::ostringstream msg;
        msg << std::setprecision(6) << "The base state at level " << lev
            << " is out of hydrostatic balance " << when << ": max |dp0/dz + rho0*|g|| = "
            << max_res << " at face " << loc << " exceeds " << tol;
        if (abort_if_fail) {
            Abort(msg.str());
        } else {
            Print() << "WARNING: " << msg.str() << ".  The checkpoint may have been written "
                    << "before refined levels' base states were rebuilt in balance; the level "
                    << "keeps this base state until a regrid remakes it." << std::endl;
        }
    }
}
