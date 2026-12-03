#include "AMReX_PhysBCFunct.H"
#include "ERF_IndexDefines.H"
#include <ERF_PhysBCFunct.H>
#include "ERF_TileNoZ.H"

using namespace amrex;

namespace {
    // Only a terrain-fitted mesh makes the below-ground terrain correction in
    // impose_vertical_*_bcs depend on the box decomposition; for every other
    // terrain type z_phys_nd is flat and the correction is identically zero.
    bool terrain_is_fitted (const TerrainType& terrain_type)
    {
        return (terrain_type == TerrainType::StaticFittedMesh ||
                terrain_type == TerrainType::MovingFittedMesh);
    }
}

void
BelowGroundGhostSync::operator() (MultiFab& mf, int icomp, int ncomp,
                                  const IntVect& nghost, const Geometry& geom)
{
    if (nghost[2] <= 0 || geom.isPeriodic(2)) { return; }

    const IndexType typ = mf.ixType();
    const Box dom = amrex::convert(geom.Domain(), typ);
    const int klo = dom.smallEnd(2);

    // The owning slab of each box that reaches the bottom of the domain: the
    // cells below the domain under its valid columns, extended laterally over
    // the ghost columns outside a non-periodic side of the domain that the box
    // touches.  The slabs of different boxes meet only where face-centered boxes
    // share a face, and there both compute the value with a centered stencil.
    // A box that starts above the bottom (a refined level that does not reach
    // the ground) owns no cells below it and is left out.
    if (!(m_src_ba == mf.boxArray()) || !(m_src_dm == mf.DistributionMap()) || m_nghost != nghost)
    {
        const BoxArray& ba = mf.boxArray();
        const DistributionMapping& dm = mf.DistributionMap();
        BoxList bl(typ);
        Vector<int> pmap;
        m_src_index.clear();
        for (int n = 0; n < static_cast<int>(ba.size()); ++n) {
            Box b = ba[n];
            if (b.smallEnd(2) != klo) { continue; }
            for (int d = 0; d < 2; ++d) {
                if (geom.isPeriodic(d)) { continue; }
                if (b.smallEnd(d) == dom.smallEnd(d)) { b.growLo(d, nghost[d]); }
                if (b.bigEnd(d)   == dom.bigEnd(d))   { b.growHi(d, nghost[d]); }
            }
            b.setRange(2, klo - nghost[2], nghost[2]);
            bl.push_back(b);
            pmap.push_back(dm[n]);
            m_src_index.push_back(n);
        }
        m_slab_ba = BoxArray(std::move(bl));
        m_slab_dm = pmap.empty() ? DistributionMapping() : DistributionMapping(std::move(pmap));
        m_src_ba  = mf.boxArray();
        m_src_dm  = mf.DistributionMap();
        m_nghost  = nghost;
    }

    if (m_src_index.empty()) { return; }

    MultiFab slab(m_slab_ba, m_slab_dm, ncomp, 0);
    for (MFIter mfi(slab); mfi.isValid(); ++mfi) {
        const Box& sbx = mfi.validbox();
        slab[mfi].template copy<RunOn::Device>(mf[m_src_index[mfi.index()]], sbx, icomp, sbx, 0, ncomp);
    }
    mf.ParallelCopy(slab, 0, icomp, ncomp, IntVect(0), nghost, geom.periodicity());
}

/**
 * Impose physical boundary conditions at domain boundaries
 *
 * @param[in,out] mf                    MultiFab of cell-centered quantities to be filled
 * @param[in]     xvel                  x-velocity MultiFab used by upwind boundary conditions
 * @param[in]     yvel                  y-velocity MultiFab used by upwind boundary conditions
 * @param[in]     icomp                 starting component
 * @param[in]     ncomp                 number of components
 * @param[in]     nghost                number of ghost cells to be filled
 * @param[in]     time                  time at which data should be filled
 * @param[in]     bccomp                index into m_domain_bcs_type, unused here
 * @param[in]     do_fb                 whether to fill periodic/interior ghost cells first
 * @param[in]     do_terrain_adjustment whether to apply terrain-aware Neumann adjustments
 */

void ERFPhysBCFunct_cons::operator() (MultiFab& mf, MultiFab& xvel, MultiFab& yvel,
                                      int icomp, int ncomp,
                                      IntVect const& nghost, const double time, int /*bccomp*/,
                                      bool do_fb, bool do_terrain_adjustment)
{
    BL_PROFILE("ERFPhysBCFunct_cons::()");

    //
    // We fill all of the interior and periodic ghost cells first, so we can fill
    //    those directly inside the lateral and vertical calls.
    // If triply periodic this is all we do
    //
    if (do_fb) {
        mf.FillBoundary(icomp,ncomp,m_geom.periodicity());
    }

    if (m_geom.isAllPeriodic()) return;

    const auto& domain = m_geom.Domain();
    const auto dxInv   = m_geom.InvCellSizeArray();

    // Create a grown domain box containing valid + periodic cells
    Box gdomain  = domain;
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        if (m_geom.isPeriodic(i)) {
            gdomain.grow(i, nghost[i]);
        }
    }

    // On a terrain-fitted mesh the base state outside a foextrap or open lateral face is at the
    // ghost cells' own height, and the copies of the state there are made perturbations from it.
    // That needs the base state on the layout of mf, and the density in component Rho_comp of
    // mf: every caller passes a state (or, from the projection, rho and rho0 theta0, or the
    // density alone) that holds it there.
    const bool pert_extrap = m_base_state && terrain_is_fitted(m_terrain_type) &&
                             mf.boxArray()        == m_base_state->boxArray() &&
                             mf.DistributionMap() == m_base_state->DistributionMap();
    PertExtrapFaces pert_faces;
    if (pert_extrap) {
        AMREX_ALWAYS_ASSERT(mf.nComp() > Rho_comp);
        pert_faces = pert_extrap_faces(icomp, ncomp);
    }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
        for (MFIter mfi(mf,false); mfi.isValid(); ++mfi)
        {
            //
            // This is the box we pass to the different routines
            // NOTE -- this is the full grid box NOT the tile box
            //
            Box bx  = mfi.validbox();

            //
            // These are the boxes we use to test on relative to the domain
            //
            Box cbx1 = bx; cbx1.grow(IntVect(nghost[0],nghost[1],0));
            Box cbx2 = bx; cbx2.grow(nghost);

            Array4<const Real> z_nd_arr;
            if (m_z_phys_nd) {
                z_nd_arr = m_z_phys_nd->const_array(mfi);
            }

            if (!gdomain.contains(cbx2)) {
                Array4<      Real> const& cons_arr = mf.array(mfi);
                Array4<const Real> const& velx_arr = xvel.const_array(mfi);
                Array4<const Real> const& vely_arr = yvel.const_array(mfi);

                if (!m_use_real_bcs) {
                    // We send a box with ghost cells in the lateral directions only
                    impose_lateral_cons_bcs(cons_arr,velx_arr,vely_arr,cbx1,domain,icomp,ncomp,nghost,time);
                    if (pert_extrap) {
                        impose_lateral_cons_pert_extrap(cons_arr,m_base_state->const_array(mfi),
                                                        velx_arr,vely_arr,
                                                        cbx1,domain,icomp,ncomp,nghost,pert_faces);
                    }
                    impose_inflow_profile_cons(cons_arr,velx_arr,vely_arr,z_nd_arr,cbx1,domain,icomp,ncomp);
                }
            }

        } // MFIter
    } // OpenMP

    // The vertical conditions, once every box has its lateral ones: they fill the ghost cells
    // below and above the domain from the values in the bottom and top rows, the lateral ghost
    // cells among them, and the terrain adjustment differences those rows across the columns.
    // A column's fill writes only its own ghost cells below and above the domain and reads
    // only cells that no column's fill writes, so the fill of a box is shared among its tiles:
    // TileNoZ keeps each column in one tile, and growntilebox divides the box and its ghost
    // cells among them.  Each call is still given the box with its ghost cells, which sets the
    // boundary types and where the terrain adjustment takes one-sided differences.
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(mf,TileNoZ()); mfi.isValid(); ++mfi)
    {
        Box cbx2 = mfi.validbox(); cbx2.grow(nghost);
        if (gdomain.contains(cbx2)) { continue; }

        const Box work = mfi.growntilebox(nghost);

        Array4<const Real> z_nd_arr;
        Array4<const Real> mf_x_arr;
        Array4<const Real> mf_y_arr;
        if (m_z_phys_nd) {
            z_nd_arr = m_z_phys_nd->const_array(mfi);
        }
        if (m_mapfac_x) {
            mf_x_arr = m_mapfac_x->const_array(mfi);
        }
        if (m_mapfac_y) {
            mf_y_arr = m_mapfac_y->const_array(mfi);
        }

        // We send the full FAB box with ghost cells
        impose_vertical_cons_bcs(mf.array(mfi),cbx2,work,domain,z_nd_arr,mf_x_arr,mf_y_arr,dxInv,
                                 icomp,ncomp,time,do_terrain_adjustment);
    }

    // The terrain correction below the ground is computed box by box; make the
    // copies of each ghost cell agree.  Only a terrain-fitted mesh has a
    // non-zero correction -- z_phys_nd is allocated (and zeroed) for every
    // terrain type, so testing it alone would pay for the sync on flat runs.
    if (do_terrain_adjustment && m_z_phys_nd && terrain_is_fitted(m_terrain_type)) {
        m_below_ground_sync(mf, icomp, ncomp, nghost, m_geom);
    }
} // operator()

/**
 * Impose physical boundary conditions on x velocity.
 *
 * @param[in,out] mf      x-velocity MultiFab to be filled
 * @param[in]     xvel    x-velocity MultiFab used by upwind boundary conditions
 * @param[in]     yvel    y-velocity MultiFab used by upwind boundary conditions
 * @param[in]     nghost  number of ghost cells to be filled
 * @param[in]     time    time at which data should be filled
 * @param[in]     bccomp  index into m_domain_bcs_type
 * @param[in]     do_fb   whether to fill periodic/interior ghost cells first
 */
void ERFPhysBCFunct_u::operator() (MultiFab& mf, MultiFab& xvel, MultiFab& yvel,
                                   IntVect const& nghost, const double time, int bccomp,
                                   bool do_fb)
{
    BL_PROFILE("ERFPhysBCFunct_u::()");

    //
    // We fill all of the interior and periodic ghost cells first, so we can fill
    //    those directly inside the lateral and vertical calls.
    // If triply periodic this is all we do
    //
    if (do_fb) {
        mf.FillBoundary(m_geom.periodicity());
    }

    if (m_geom.isAllPeriodic()) return;

    const auto& domain = m_geom.Domain();
    const auto dxInv   = m_geom.InvCellSizeArray();

    Box gdomainx = surroundingNodes(domain,0);
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        if (m_geom.isPeriodic(i)) {
            gdomainx.grow(i, nghost[i]);
        }
    }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
        for (MFIter mfi(mf,false); mfi.isValid(); ++mfi)
        {
            //
            // This is the box we pass to the different routines
            // NOTE -- this is the full grid NOT the tile box
            //
            Box bx  = mfi.validbox();

            //
            // These are the boxes we use to test on relative to the domain
            //
            Box xbx1 = surroundingNodes(bx,0); xbx1.grow(nghost);
            if(xbx1.smallEnd(2) < domain.smallEnd(2)) xbx1.setSmall(2,domain.smallEnd(2));
            if(xbx1.bigEnd(2)   > domain.bigEnd(2))   xbx1.setBig(2,domain.bigEnd(2));

            Box xbx2 = surroundingNodes(bx,0); xbx2.grow(nghost);

            Array4<const Real> z_nd_arr;
            Array4<const Real> mf_x_arr;
            Array4<const Real> mf_y_arr;
            if (m_z_phys_nd) {
                z_nd_arr = m_z_phys_nd->const_array(mfi);
            }
            if (m_mapfac_x) {
                mf_x_arr = m_mapfac_x->const_array(mfi);
            }
            if (m_mapfac_y) {
                mf_y_arr = m_mapfac_y->const_array(mfi);
            }

            if (!gdomainx.contains(xbx2)) {
                Array4<      Real> const& dest_arr = mf.array(mfi);
                Array4<const Real> const& velx_arr = xvel.const_array(mfi);
                Array4<const Real> const& vely_arr = yvel.const_array(mfi);

                if (!gdomainx.contains(xbx1) && !m_use_real_bcs) {
                    impose_lateral_xvel_bcs(dest_arr,velx_arr,vely_arr,xbx1,domain,bccomp,time);
                    impose_inflow_profile_xvel(dest_arr,velx_arr,vely_arr,z_nd_arr,xbx1,domain,bccomp);
                }

                impose_vertical_xvel_bcs(dest_arr,xbx2,domain,z_nd_arr,mf_x_arr,mf_y_arr,dxInv,bccomp,time);
            }
        } // MFIter
    } // OpenMP

    // The terrain correction below the ground is computed box by box; make the
    // copies of each ghost cell agree.  Only a terrain-fitted mesh has a
    // non-zero correction -- z_phys_nd is allocated (and zeroed) for every
    // terrain type, so testing it alone would pay for the sync on flat runs.
    if (m_z_phys_nd && terrain_is_fitted(m_terrain_type)) {
        m_below_ground_sync(mf, 0, 1, nghost, m_geom);
    }
} // operator()

/**
 * Impose physical boundary conditions on y velocity.
 *
 * @param[in,out] mf      y-velocity MultiFab to be filled
 * @param[in]     xvel    x-velocity MultiFab used by upwind boundary conditions
 * @param[in]     yvel    y-velocity MultiFab used by upwind boundary conditions
 * @param[in]     nghost  number of ghost cells to be filled
 * @param[in]     time    time at which data should be filled
 * @param[in]     bccomp  index into m_domain_bcs_type
 * @param[in]     do_fb   whether to fill periodic/interior ghost cells first
 */
void ERFPhysBCFunct_v::operator() (MultiFab& mf, MultiFab& xvel, MultiFab& yvel,
                                   IntVect const& nghost, const double time, int bccomp,
                                   bool do_fb)
{
    BL_PROFILE("ERFPhysBCFunct_v::()");

    //
    // We fill all of the interior and periodic ghost cells first, so we can fill
    //    those directly inside the lateral and vertical calls.
    // If triply periodic this is all we do
    //
    if (do_fb) {
        mf.FillBoundary(m_geom.periodicity());
    }

    if (m_geom.isAllPeriodic()) return;

    const auto& domain = m_geom.Domain();
    const auto dxInv   = m_geom.InvCellSizeArray();

    Box gdomainy = surroundingNodes(domain,1);
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        if (m_geom.isPeriodic(i)) {
            gdomainy.grow(i, nghost[i]);
        }
    }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
        for (MFIter mfi(mf,false); mfi.isValid(); ++mfi)
        {
            //
            // This is the box we pass to the different routines
            // NOTE -- this is the full grid NOT the tile box
            //
            Box bx  = mfi.validbox();

            //
            // These are the boxes we use to test on relative to the domain
            //
            Box ybx1 = surroundingNodes(bx,1); ybx1.grow(nghost);
            if (ybx1.smallEnd(2) < domain.smallEnd(2)) ybx1.setSmall(2,domain.smallEnd(2));
            if (ybx1.bigEnd(2)   > domain.bigEnd(2))   ybx1.setBig(2,domain.bigEnd(2));

            Box ybx2 = surroundingNodes(bx,1); ybx2.grow(nghost);

            Array4<const Real> z_nd_arr;
            Array4<const Real> mf_x_arr;
            Array4<const Real> mf_y_arr;
            if (m_z_phys_nd) {
                z_nd_arr = m_z_phys_nd->const_array(mfi);
            }
            if (m_mapfac_x) {
                mf_x_arr = m_mapfac_x->const_array(mfi);
            }
            if (m_mapfac_y) {
                mf_y_arr = m_mapfac_y->const_array(mfi);
            }

            if (!gdomainy.contains(ybx2)) {
                Array4<      Real> const& dest_arr = mf.array(mfi);
                Array4<const Real> const& velx_arr = xvel.const_array(mfi);
                Array4<const Real> const& vely_arr = yvel.const_array(mfi);

                if (!m_use_real_bcs) {
                    impose_lateral_yvel_bcs(dest_arr,velx_arr,vely_arr,ybx1,domain,bccomp,time);
                    impose_inflow_profile_yvel(dest_arr,velx_arr,vely_arr,z_nd_arr,ybx1,domain,bccomp);
                }

                impose_vertical_yvel_bcs(dest_arr,ybx2,domain,z_nd_arr,mf_x_arr,mf_y_arr,dxInv,bccomp,time);
            }

        } // MFIter
    } // OpenMP

    // The terrain correction below the ground is computed box by box; make the
    // copies of each ghost cell agree.  Only a terrain-fitted mesh has a
    // non-zero correction -- z_phys_nd is allocated (and zeroed) for every
    // terrain type, so testing it alone would pay for the sync on flat runs.
    if (m_z_phys_nd && terrain_is_fitted(m_terrain_type)) {
        m_below_ground_sync(mf, 0, 1, nghost, m_geom);
    }
} // operator()

/**
 * Impose physical boundary conditions on z velocity.
 *
 * @param[in,out] mf       z-velocity MultiFab to be filled
 * @param[in]     xvel     x-velocity MultiFab used by upwind boundary conditions
 * @param[in]     yvel     y-velocity MultiFab used by upwind boundary conditions
 * @param[in]     nghost   number of ghost cells to be filled
 * @param[in]     time     time at which data should be filled
 * @param[in]     bccomp_w index into m_domain_bcs_type for z velocity
 * @param[in]     do_fb    whether to fill periodic/interior ghost cells first
 */
void ERFPhysBCFunct_w::operator() (MultiFab& mf, MultiFab& xvel, MultiFab& yvel,
                                   IntVect const& nghost, const double time,
                                   const int bccomp_w, bool do_fb)
{
    BL_PROFILE("ERFPhysBCFunct_w::()");

    //
    // We fill all of the interior and periodic ghost cells first, so we can fill
    //    those directly inside the lateral and vertical calls.
    // If triply periodic this is all we do
    //
    if (do_fb) {
        mf.FillBoundary(m_geom.periodicity());
    }

    if (m_geom.isAllPeriodic()) return;

    int bccomp_u = BCVars::xvel_bc;
    int bccomp_v = BCVars::yvel_bc;

    const auto& domain = m_geom.Domain();
    const auto dxInv   = m_geom.InvCellSizeArray();

    Box gdomainz = surroundingNodes(domain,2);
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        if (m_geom.isPeriodic(i)) {
            gdomainz.grow(i, nghost[i]);
        }
    }
    //
    // We want to make sure we impose the z-vels at k=0  if the box includes k=0,
    //    and at the top face if the box includes it.  The test box below is clipped
    //    to the domain faces in z, so without this a box that reaches the top but not
    //    the bottom would be "contained" and its top boundary condition skipped.
    //
    if (gdomainz.smallEnd(2) == 0) gdomainz.setSmall(2,1);
    if (gdomainz.bigEnd(2) == domain.bigEnd(2)+1) gdomainz.setBig(2,domain.bigEnd(2));

    // With terrain, w is converted from omega (WFromOmega), which reads the map factors
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!m_z_phys_nd || (m_mapfac_u && m_mapfac_v),
                                     "ERFPhysBCFunct_w: terrain needs the u and v map factors");

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
        for (MFIter mfi(mf,false); mfi.isValid(); ++mfi)
        {
            //
            // This is the box we pass to the different routines
            // NOTE -- this is the full grid NOT the tile box
            //
            Box bx  = mfi.validbox();

            //
            // These are the boxes we use to test on relative to the domain
            //
            Box zbx = surroundingNodes(bx,2); zbx.grow(nghost);
            if (zbx.smallEnd(2) < domain.smallEnd(2)) zbx.setSmall(2,domain.smallEnd(2));
            if (zbx.bigEnd(2)   > domain.bigEnd(2))   {
                zbx.setBig(2,domain.bigEnd(2)+1);
            } else if (zbx.bigEnd(2) > xvel[mfi].box().bigEnd(2)) {
                // We do this so if a box at level > 0 doesn't reach the top boundary, we don't go out of bounds
                // (Note xvel is chosen arbitrarily; we could have used yvel instead)
                zbx.setBig(2,xvel[mfi].box().bigEnd(2));
            }

            Array4<const Real> z_nd_arr;
            Array4<const Real> mf_u_arr;
            Array4<const Real> mf_v_arr;
            if (m_z_phys_nd) {
                z_nd_arr = m_z_phys_nd->const_array(mfi);
            }
            if (m_mapfac_u) {
                mf_u_arr = m_mapfac_u->const_array(mfi);
            }
            if (m_mapfac_v) {
                mf_v_arr = m_mapfac_v->const_array(mfi);
            }

            //
            // Recall that gdomainz.smallEnd(2) = 1 not 0!
            //
            if (!gdomainz.contains(zbx)) {
                Array4<const Real> const& velx_arr = xvel.const_array(mfi);
                Array4<const Real> const& vely_arr = yvel.const_array(mfi);
                Array4<      Real> const& velz_arr = mf.array(mfi);

                if (!gdomainz.contains(zbx) && !m_use_real_bcs) {
                    impose_lateral_zvel_bcs(velz_arr,velx_arr,vely_arr,zbx,domain,
                                            mf_u_arr,mf_v_arr,z_nd_arr,dxInv,m_terrain_type,bccomp_w,time);
                }

                impose_vertical_zvel_bcs(velz_arr,velx_arr,vely_arr,zbx,domain,mf_u_arr,mf_v_arr,
                                         z_nd_arr,dxInv,bccomp_u, bccomp_v, bccomp_w, m_terrain_type, time);
            }

            //
            // The faces beyond the bottom and top boundary faces are not set above, so
            //    give them the value on the boundary face.  Nothing else fills them: on
            //    a level > 0 FillPatchTwoLevels does not fill outside the domain, and
            //    ERF::Advance has set them to bogus_large_value.  The EB wall slopes
            //    read w at k = -1 where the EB meets the bottom boundary (issue #4876).
            //
            if (!m_geom.isPeriodic(2)) {
                Array4<Real> const& velz_arr = mf.array(mfi);
                Box gbx = mfi.fabbox() & surroundingNodes(bx,2).grow(nghost);
                const int klo = domain.smallEnd(2);
                const int khi = domain.bigEnd(2)+1;
                if (gbx.smallEnd(2) < klo) {
                    Box bx_zlo(gbx); bx_zlo.setBig(2,klo-1);
                    ParallelFor(bx_zlo, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        velz_arr(i,j,k) = velz_arr(i,j,klo);
                    });
                }
                if (gbx.bigEnd(2) > khi) {
                    Box bx_zhi(gbx); bx_zhi.setSmall(2,khi+1);
                    ParallelFor(bx_zhi, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        velz_arr(i,j,k) = velz_arr(i,j,khi);
                    });
                }
            }
        } // MFIter
    } // OpenMP
} // operator()

/**
 * Impose physical boundary conditions on the base state.
 *
 * @param[in,out] mf     base-state MultiFab to be filled
 * @param[in]     icomp  starting component, unused here
 * @param[in]     ncomp  number of components
 * @param[in]     nghost number of ghost cells to be filled
 */
void ERFPhysBCFunct_base::operator() (MultiFab& mf, int /*icomp*/, int ncomp, IntVect const& nghost)
{
    BL_PROFILE("ERFPhysBCFunct_base::()");

    if (m_geom.isAllPeriodic()) return;

    const auto& domain = m_geom.Domain();

    // Create a grown domain box containing valid + periodic cells
    Box gdomain  = domain;
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        if (m_geom.isPeriodic(i)) {
            gdomain.grow(i, nghost[i]);
        }
    }

    //
    // We fill all of the interior and periodic ghost cells first, so we can fill
    //    those directly inside the lateral and vertical calls.
    //
    mf.FillBoundary(m_geom.periodicity());

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
        for (MFIter mfi(mf,false); mfi.isValid(); ++mfi)
        {
            //
            // This is the box we pass to the different routines
            // NOTE -- this is the full grid box NOT the tile box
            //
            Box bx  = mfi.validbox();

            //
            // These are the boxes we use to test on relative to the domain
            //
            Box cbx1 = bx; cbx1.grow(IntVect(nghost[0],nghost[1],0));
            Box cbx2 = bx; cbx2.grow(nghost);

            Array4<const Real> z_nd_arr;

            if (m_z_phys_nd) {
                z_nd_arr = m_z_phys_nd->const_array(mfi);
            }

            if (!gdomain.contains(cbx2)) {
                const Array4<Real> base_arr = mf.array(mfi);

                impose_lateral_basestate_bcs(base_arr,z_nd_arr,cbx1,domain,ncomp,nghost);
                if (!m_moving_terrain) { // TODO: I don't know why the CI test fails if this is called
                    impose_vertical_basestate_bcs(base_arr,z_nd_arr,cbx2,domain,ncomp,nghost);
                }
            }

        } // MFIter
    } // OpenMP
} // operator()
