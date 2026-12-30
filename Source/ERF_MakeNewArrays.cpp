/**
 * \file ERF_MakeNewArrays.cpp
 */

/**
 * Worker routines for filling data at new levels after initialization, restart or regridding
*/

#include <memory>
#include "ERF_Constants.H"

#include "AMReX_buildInfo.H"

#include "ERF_ProbCommon.H"
#include "ERF_EOS.H"
#include "ERF.H"
#include "ERF_Utils.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_ParFunctions.H"


using namespace amrex;

namespace erf_detail_MakeNewArrays {

// MomentumToVelocity leaves faces between two covered cells untouched.
// ComputeStrain_EB can read those neighbors in its centered differences, so
// initialize only those faces to rest and keep the sentinel on fluid faces.
void
set_covered_face_velocity (MultiFab& vel_new, MultiFab& vel_old,
                           const MultiFab& volfrac, int dir)
{
    const IntVect offset = IntVect::TheDimensionVector(dir);
    const int di = offset[0], dj = offset[1], dk = offset[2];
    for (MFIter mfi(vel_new); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.fabbox();
        Box available_faces = convert(volfrac[mfi].box(), vel_new.ixType());
        available_faces.grow(dir, -1);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(available_faces.contains(bx),
            "Covered-face velocity initialization requires both adjacent cell volumes");
        const auto vf = volfrac.const_array(mfi);
        const auto vnew = vel_new.array(mfi);
        const auto vold = vel_old.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (vf(i,j,k) == zero && vf(i-di,j-dj,k-dk) == zero) {
                vnew(i,j,k) = zero;
                vold(i,j,k) = zero;
            }
        });
    }
}

// Smoothly varying test map factors, valid and ghost cells, at the MultiFab's own locations.
// NOTE: a free function, since nvcc does not allow an extended (__device__) lambda inside a
//       member function with private or protected access, such as ERF::init_stuff
void
set_test_mapfactor (MultiFab& mf, const Geometry& geom, const Real amp)
{
    const auto dx  = geom.CellSizeArray();
    const auto plo = geom.ProbLoArray();
    const auto phi = geom.ProbHiArray();
    const IntVect nodal = mf.ixType().toIntVect();
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Array4<Real> m_arr = mf.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int ii, int jj, int kk) noexcept
        {
            const Real x = plo[0] + (ii + (nodal[0] ? Real(0) : Real(0.5))) * dx[0];
            const Real y = plo[1] + (jj + (nodal[1] ? Real(0) : Real(0.5))) * dx[1];
            m_arr(ii,jj,kk) = Real(1) + amp * std::sin(Real(2)*PI*(x-plo[0])/(phi[0]-plo[0]))
                                            * std::cos(Real(2)*PI*(y-plo[1])/(phi[1]-plo[1]));
        });
    }
}

// Exclude immersed buildings near the boundary of the union of fine-grid boxes,
// not at internal FAB boundaries. Coverage ghosts are filled from neighboring
// fine boxes; uncovered ghosts (including nonperiodic domain exterior) stay zero.
void
buffer_immersed_building_edges (MultiFab& cell, MultiFab* xface, MultiFab* yface,
                                MultiFab* zface, const BoxArray& ba2d,
                                const Geometry& geom, int width)
{
    int ng = cell.nGrow();
    if (xface) { ng = std::max(ng, xface->nGrow()); }
    if (yface) { ng = std::max(ng, yface->nGrow()); }
    if (zface) { ng = std::max(ng, zface->nGrow()); }

    iMultiFab covered(ba2d, cell.DistributionMap(), 1,
                     IntVect(width + ng + 1, width + ng + 1, 0));
    covered.setVal(0);
    covered.setVal(1, 0, 1, 0);
    covered.FillBoundary(geom.periodicity());

    iMultiFab keep(ba2d, cell.DistributionMap(), 1, IntVect(ng + 1, ng + 1, 0));
    for (MFIter mfi(keep); mfi.isValid(); ++mfi) {
        const auto cov = covered.const_array(mfi);
        const auto dst = keep.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
            int active = cov(i,j,0);
            for (int d = 1; d <= width && active; ++d) {
                active = cov(i-d,j,0) && cov(i+d,j,0) &&
                         cov(i,j-d,0) && cov(i,j+d,0);
            }
            dst(i,j,0) = active;
        });
    }

    for (MFIter mfi(cell); mfi.isValid(); ++mfi) {
        const auto mask = keep.const_array(mfi);
        const auto blank = cell.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (!mask(i,j,0)) { blank(i,j,k) = 0.0; }
        });
    }
    auto clear_faces = [&] (MultiFab* face, int dir) {
        if (!face) { return; }
        for (MFIter mfi(*face); mfi.isValid(); ++mfi) {
            const auto mask = keep.const_array(mfi);
            const auto blank = face->array(mfi);
            ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                bool active = mask(i,j,0);
                if (dir == 0) { active = active && mask(i-1,j,0); }
                if (dir == 1) { active = active && mask(i,j-1,0); }
                if (!active) { blank(i,j,k) = 0.0; }
            });
        }
        face->FillBoundary(geom.periodicity());
    };
    clear_faces(xface, 0);
    clear_faces(yface, 1);
    clear_faces(zface, 2);
    cell.FillBoundary(geom.periodicity());
}

} // namespace
using namespace erf_detail_MakeNewArrays;

void
ERF::init_stuff (int lev, const BoxArray& ba, const DistributionMapping& dm,
                 Vector<MultiFab>& lev_new, Vector<MultiFab>& lev_old,
                 MultiFab& tmp_base_state,
                 std::unique_ptr<MultiFab>& tmp_zphys_nd)
{
    // ********************************************************************************************
    // Base state holds r_0, pres_0, pi_0, th_0 (in that order)
    //
    // Here is where we set the number of ghost cells for the base state!
    // ********************************************************************************************
    int ngb = ComputeGhostCells(solverChoice) + 1;
    tmp_base_state.define(ba,dm,BaseState::num_comps,ngb);
    tmp_base_state.setVal(zero);

    if (solverChoice.terrain_type == TerrainType::MovingFittedMesh) {
        base_state_new[lev].define(ba,dm,BaseState::num_comps,base_state[lev].nGrowVect());
        base_state_new[lev].setVal(zero);
    }

    // ********************************************************************************************
    // Allocate terrain arrays
    // ********************************************************************************************

    BoxArray ba_nd(ba);
    ba_nd.surroundingNodes();

    // NOTE: this is where we actually allocate z_phys_nd -- but here it's called "tmp_zphys_nd"
    // We need this to be one greater than the ghost cells to handle levels > 0

    int ngrow = ComputeGhostCells(solverChoice) + 2;
    tmp_zphys_nd = std::make_unique<MultiFab>(ba_nd,dm,1,IntVect(ngrow,ngrow,ngrow));

    // Offset z-coordinate for interpolate_1d when plane EB is used.
    Real z_offset = zero;
    if (solverChoice.terrain_type == TerrainType::EB) {
        ParmParse pp_eb2("eb2");
        std::string geometry;
        pp_eb2.queryAdd("geometry", geometry);
        if (geometry == "plane") {
            RealArray plane_point{zero, zero, zero};
            pp_eb2.queryAdd("plane_point", plane_point);
            z_offset = plane_point[2];
        }
    }

    z_phys_cc[lev] = std::make_unique<MultiFab>(ba,dm,1,2);
    init_default_zphys(lev, geom[lev], *tmp_zphys_nd, *z_phys_cc[lev], z_offset);

    if (solverChoice.terrain_type == TerrainType::MovingFittedMesh)
    {
        detJ_cc_new[lev] = std::make_unique<MultiFab>(ba,dm,1,1);
        detJ_cc_src[lev] = std::make_unique<MultiFab>(ba,dm,1,1);

        ax_src[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(1,0,0)),dm,1,1);
        ay_src[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(0,1,0)),dm,1,1);
        az_src[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(0,0,1)),dm,1,1);

        z_t_rk[lev] = std::make_unique<MultiFab>( convert(ba, IntVect(0,0,1)), dm, 1, 1 );

        z_phys_nd_new[lev] = std::make_unique<MultiFab>(ba_nd,dm,1,IntVect(ngrow,ngrow,ngrow));
        z_phys_nd_src[lev] = std::make_unique<MultiFab>(ba_nd,dm,1,IntVect(ngrow,ngrow,ngrow));
        z_phys_cc_src[lev] = std::make_unique<MultiFab>(ba,dm,1,1);
    }
    else
    {
        z_phys_nd_new[lev] = nullptr;
          detJ_cc_new[lev] = nullptr;

        z_phys_nd_src[lev] = nullptr;
        z_phys_cc_src[lev] = nullptr;
          detJ_cc_src[lev] = nullptr;

               z_t_rk[lev] = nullptr;
    }

    if (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
        solverChoice.buildings_type == BuildingsType::ImmersedForcing)
    {
        terrain_blanking[lev] = std::make_unique<MultiFab>(ba,dm,1,ngrow);
        terrain_blanking[lev]->setVal(one);

        if (use_native_fc_factories()) {
            // Face-centered terrain blanking for momentum forcing
            terrain_blanking_xface[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(1,0,0)),dm,1,ngrow);
            terrain_blanking_yface[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(0,1,0)),dm,1,ngrow);
            terrain_blanking_zface[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(0,0,1)),dm,1,ngrow);
            terrain_blanking_xface[lev]->setVal(one);
            terrain_blanking_yface[lev]->setVal(one);
            terrain_blanking_zface[lev]->setVal(one);
        } else {
            // Null face masks select the existing cell-centered average in the forcing kernels.
            terrain_blanking_xface[lev].reset();
            terrain_blanking_yface[lev].reset();
            terrain_blanking_zface[lev].reset();
        }

        // Initialize planar average storage for immersed forcing
        // Sized to match PlaneAverage output with ghost cells, using same indexing as subsidence
        Box domain = geom[lev].Domain();
        Box tdomain = domain; tdomain.grow(2, 1);  // Grow by 1 ghost cell in z-direction
        r_plane_avg[lev].resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});
        t_plane_avg[lev].resize({tdomain.smallEnd(2)}, {tdomain.bigEnd(2)});
    }

    // We use these area arrays regardless of terrain, EB or none of the above
    detJ_cc[lev] = std::make_unique<MultiFab>(ba,dm,1,1);
         ax[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(1,0,0)),dm,1,1);
         ay[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(0,1,0)),dm,1,1);
         az[lev] = std::make_unique<MultiFab>(convert(ba,IntVect(0,0,1)),dm,1,1);

    detJ_cc[lev]->setVal(one);
         ax[lev]->setVal(one);
         ay[lev]->setVal(one);
         az[lev]->setVal(one);

    // ********************************************************************************************
    // Create wall distance array for RANS modeling
    // ********************************************************************************************
    if (solverChoice.turbChoice[lev].rans_type != RANSType::None) {
        walldist[lev] = std::make_unique<MultiFab>(ba,dm,1,1);
        walldist[lev]->setVal(bogus_large_value);
    } else {
        walldist[lev] = nullptr;
    }

    // ********************************************************************************************
    // These are the persistent containers for the old and new data
    // ********************************************************************************************
    int ncomp;
    if (lev > 0) {
        ncomp = vars_new[lev-1][Vars::cons].nComp();
    } else {
        int n_qstate   = micro->Get_Qstate_Size();
        ncomp = NDRY + NSCALARS + n_qstate;
    }

    // ********************************************************************************************
    // The number of ghost cells for density must be 1 greater than that for velocity
    //     so that we can go back in forth between velocity and momentum on all faces
    // ********************************************************************************************
    int ngrow_state = ComputeGhostCells(solverChoice) + 1;
    int ngrow_vels  = ComputeGhostCells(solverChoice);

    // ********************************************************************************************
    // New solution data containers
    // ********************************************************************************************
    if (solverChoice.terrain_type != TerrainType::EB) {
        lev_new[Vars::cons].define(ba, dm, ncomp, ngrow_state);
        lev_old[Vars::cons].define(ba, dm, ncomp, ngrow_state);
    } else {
        // EB: Define the MultiFabs with the EBFactory
        lev_new[Vars::cons].define(ba, dm, ncomp, ngrow_state, MFInfo(), EBFactory(lev));
        lev_old[Vars::cons].define(ba, dm, ncomp, ngrow_state, MFInfo(), EBFactory(lev));
    }

    // Initialize all components to zero so we don't need to explicitly set
    //     scalars / moisture variables to zero in the initialization
    lev_new[Vars::cons].setVal(zero);
    lev_old[Vars::cons].setVal(zero);

    lev_new[Vars::xvel].define(convert(ba, IntVect(1,0,0)), dm, 1, ngrow_vels);
    lev_old[Vars::xvel].define(convert(ba, IntVect(1,0,0)), dm, 1, ngrow_vels);

    lev_new[Vars::yvel].define(convert(ba, IntVect(0,1,0)), dm, 1, ngrow_vels);
    lev_old[Vars::yvel].define(convert(ba, IntVect(0,1,0)), dm, 1, ngrow_vels);

    // Set these to avoid operations on uninitialized data.
    lev_new[Vars::xvel].setVal(bogus_large_value);
    lev_old[Vars::xvel].setVal(bogus_large_value);
    lev_new[Vars::yvel].setVal(bogus_large_value);
    lev_old[Vars::yvel].setVal(bogus_large_value);

    // Note that we need the ghost cells in the z-direction if we are doing any
    // kind of domain decomposition in the vertical (at level 0 or above)
    lev_new[Vars::zvel].define(convert(ba, IntVect(0,0,1)), dm, 1, ngrow_vels);
    lev_old[Vars::zvel].define(convert(ba, IntVect(0,0,1)), dm, 1, ngrow_vels);
    lev_new[Vars::zvel].setVal(bogus_large_value);
    lev_old[Vars::zvel].setVal(bogus_large_value);

    if (solverChoice.terrain_type == TerrainType::EB) {
        const MultiFab& volfrac = EBFactory(lev).getVolFrac();
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            const int var_idx = Vars::xvel + dir;
            set_covered_face_velocity(lev_new[var_idx], lev_old[var_idx], volfrac, dir);
        }
    }

    gradp[lev][GpVars::gpx].define(convert(ba, IntVect(1,0,0)), dm, 1, 1); gradp[lev][GpVars::gpx].setVal(zero);
    gradp[lev][GpVars::gpy].define(convert(ba, IntVect(0,1,0)), dm, 1, 1); gradp[lev][GpVars::gpy].setVal(zero);
    gradp[lev][GpVars::gpz].define(convert(ba, IntVect(0,0,1)), dm, 1, 1); gradp[lev][GpVars::gpz].setVal(zero);

    if ( (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) || (solverChoice.project_initial_velocity[lev] == 1) ) {
        pp_inc[lev].define(ba, dm, 1, 1);
        pp_inc[lev].setVal(zero);
    }

    // We use this in the fast substepping only
    if (solverChoice.compressibility_type[lev] == CompressibilityType::FullyCompressible) {
        lagged_delta_rt[lev].define(ba, dm, 1, 1);
        lagged_delta_rt[lev].setVal(zero);
    }

    // The lagged microphysical heating starts at zero: the first step heats impulsively
    if (mp_preview_at(lev)) {
        mp_heating[lev] = std::make_unique<MultiFab>(ba, dm, 1, 0);
        mp_heating[lev]->setVal(zero);
    }
    // The previewed heating the step's update applied, on a moist pseudo-incompressible level
    //    (recomputed at every step, so not carried through a regrid or a checkpoint)
    if (pi_mp_preview(lev)) {
        mp_preview[lev] = std::make_unique<MultiFab>(ba, dm, 1, 0);
        mp_preview[lev]->setVal(zero);
    } else {
        mp_preview[lev].reset();
    }

    // We use these for advecting the slow variables, whether anelastic, pseudo-incompressible or compressible
    avg_xmom[lev].define(convert(ba, IntVect(1,0,0)), dm, 1, 1);
    avg_ymom[lev].define(convert(ba, IntVect(0,1,0)), dm, 1, 1);
    avg_zmom[lev].define(convert(ba, IntVect(0,0,1)), dm, 1, 1);
    avg_xmom[lev].setVal(0); avg_ymom[lev].setVal(0); avg_zmom[lev].setVal(zero);

    // ********************************************************************************************
    // These are just used for scratch in the time integrator but we might as well define them here
    // ********************************************************************************************
    if (solverChoice.terrain_type != TerrainType::EB) {
        rU_old[lev].define(convert(ba, IntVect(1,0,0)), dm, 1, ngrow_vels);
        rU_new[lev].define(convert(ba, IntVect(1,0,0)), dm, 1, ngrow_vels);

        rV_old[lev].define(convert(ba, IntVect(0,1,0)), dm, 1, ngrow_vels);
        rV_new[lev].define(convert(ba, IntVect(0,1,0)), dm, 1, ngrow_vels);

        rW_old[lev].define(convert(ba, IntVect(0,0,1)), dm, 1, ngrow_vels);
        rW_new[lev].define(convert(ba, IntVect(0,0,1)), dm, 1, ngrow_vels);
    } else {
        // EB: Define the MultiFabs with the EBFactory
        rU_old[lev].define(convert(ba, IntVect(1,0,0)), dm, 1, ngrow_vels, MFInfo(), EBFactory(lev));
        rU_new[lev].define(convert(ba, IntVect(1,0,0)), dm, 1, ngrow_vels, MFInfo(), EBFactory(lev));

        rV_old[lev].define(convert(ba, IntVect(0,1,0)), dm, 1, ngrow_vels, MFInfo(), EBFactory(lev));
        rV_new[lev].define(convert(ba, IntVect(0,1,0)), dm, 1, ngrow_vels, MFInfo(), EBFactory(lev));

        rW_old[lev].define(convert(ba, IntVect(0,0,1)), dm, 1, ngrow_vels, MFInfo(), EBFactory(lev));
        rW_new[lev].define(convert(ba, IntVect(0,0,1)), dm, 1, ngrow_vels, MFInfo(), EBFactory(lev));
    }

    if (lev > 0) {
        //xmom_crse_rhs[lev].define(convert(ba, IntVect(1,0,0)), dm, 1, IntVect{0});
        //ymom_crse_rhs[lev].define(convert(ba, IntVect(0,1,0)), dm, 1, IntVect{0});
        zmom_crse_rhs[lev].define(convert(ba, IntVect(0,0,1)), dm, 1, IntVect{0});
    }

    // We do this here just so they won't be undefined in the initial FillPatch
    rU_old[lev].setVal(bogus_large_value);
    rV_old[lev].setVal(bogus_large_value);
    rW_old[lev].setVal(bogus_large_value);
    rU_new[lev].setVal(bogus_large_value);
    rV_new[lev].setVal(bogus_large_value);
    rW_new[lev].setVal(bogus_large_value);

    // ********************************************************************************************
    // These are just time averaged fields for diagnostics
    // ********************************************************************************************

    // NOTE: The time averages start empty here.  RemakeLevel and MakeNewLevelFromCoarse then
    //       fill them from the old grids and the coarse level, so a regrid keeps the averages.
    vel_t_avg[lev] = nullptr;
    if (solverChoice.time_avg_vel) {
        vel_t_avg[lev] = std::make_unique<MultiFab>(ba, dm, 4, 0); // Each vel comp and the mag
        vel_t_avg[lev]->setVal(zero);
        t_avg_cnt[lev] = zero;
    }

    // Components: u, v, w, theta, uu, vv, ww, uw, vw, wtheta.
    // The field storage is rebuilt for this level, but the time-reset state is
    // global and must survive regridding of any level.
    interval_means[lev] = nullptr;
    if (solverChoice.compute_mean_vars) {
        interval_means[lev] = std::make_unique<MultiFab>(ba, dm, 10, 0);
        interval_means[lev]->setVal(zero);
        t_mean_cnt[lev] = 0.0;
    }

    // ********************************************************************************************
    // Initialize flux registers whenever we create/re-create a level
    // ********************************************************************************************
    make_flux_register(lev);

    // ********************************************************************************************
    // Define primitive storage for physical or embedded SurfaceLayer owners
    // ********************************************************************************************
    Theta_prim[lev] = nullptr;
    Qv_prim[lev]    = nullptr;
    Qr_prim[lev]    = nullptr;

    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
        if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
            amrex::Print() << " Found MOST at face " << ori << " : Constructing primitive vars for MOST.." << std::endl;
            Theta_prim[lev] = std::make_unique<MultiFab>(ba,dm,1,IntVect(ngrow_state,ngrow_state,1));
            if (solverChoice.moisture_type != MoistureType::None) {
                Qv_prim[lev]    = std::make_unique<MultiFab>(ba,dm,1,IntVect(ngrow_state,ngrow_state,1));
                Qr_prim[lev]    = std::make_unique<MultiFab>(ba,dm,1,IntVect(ngrow_state,ngrow_state,1));
            } else {
                Qv_prim[lev]    = nullptr;
                Qr_prim[lev]    = nullptr;
            }
            // these only need to be defined once
            break;
        }
    }

    // ********************************************************************************************
    // Build 1D BA and 2D BA
    // ********************************************************************************************

    // NOTE: By design, the compressed BAs have their compressed indices set to 0
    //       MFIters that need more detailed box information should be done over 3D MFs

    // Build 2D BA
    BoxList bl2d = ba.boxList();
    for (auto& b : bl2d) {
        b.setRange(2,0);
    }
    ba2d[lev]  = BoxArray(std::move(bl2d));

    // Build 1D BA
    BoxList bl1d = ba.boxList();
    for (auto& b : bl1d) {
        b.setRange(0,0);
        b.setRange(1,0);
    }
    ba1d[lev]  = BoxArray(std::move(bl1d));

    // ********************************************************************************************
    // Vertical extent of the grid column over each (i,j) -- needed by the implicit
    //     vertical diffusion solves, which must treat a column as one tridiagonal system
    // ********************************************************************************************
    define_column_kextent(lev, ba, dm);

    // ********************************************************************************************
    // Map factors
    // ********************************************************************************************
    mapfac[lev].resize(MapFacType::num);
    mapfac[lev][MapFacType::m_x] = std::make_unique<MultiFab>(                        ba2d[lev],dm,1,IntVect(3,3,0));
    mapfac[lev][MapFacType::u_x] = std::make_unique<MultiFab>(convert(ba2d[lev],IntVect(1,0,0)),dm,1,IntVect(3,3,0));
    mapfac[lev][MapFacType::v_x] = std::make_unique<MultiFab>(convert(ba2d[lev],IntVect(0,1,0)),dm,1,IntVect(3,3,0));

#if 0
    // For now we comment this out to avoid CI failures but we will need to re-enable
    //     this if using non-conformal mappings
    if (MapFacType::m_y != MapFacType::m_x) {
        mapfac[lev][MapFacType::m_y] = std::make_unique<MultiFab>(ba2d[lev],dm,1,IntVect(3,3,0));
    }
    if (MapFacType::u_y != MapFacType::u_x) {
        mapfac[lev][MapFacType::u_y] = std::make_unique<MultiFab>(convert(ba2d[lev],IntVect(1,0,0)),dm,1,IntVect(3,3,0));
    }
    if (MapFacType::v_y != MapFacType::v_x) {
        mapfac[lev][MapFacType::v_y] = std::make_unique<MultiFab>(convert(ba2d[lev],IntVect(0,1,0)),dm,1,IntVect(3,3,0));
    }
#endif

    if (solverChoice.test_mapfactor) {
        for (int i = 0; i < 3; i++) {
            mapfac[lev][i]->setVal(myhalf);
        }
        for (int i = 3; i < mapfac[lev].size(); i++) {
            mapfac[lev][i]->setVal(fourth);
        }
    } else if (solverChoice.test_mapfactor_amp != zero && lev == 0) {
        // Smoothly varying map factors on level 0 alone, valid and ghost cells, evaluated at each
        // MultiFab's own locations (cell centers, x-faces or y-faces); finer levels interpolate them
        for (int i = 0; i < mapfac[lev].size(); i++) {
            set_test_mapfactor(*mapfac[lev][i], geom[lev], solverChoice.test_mapfactor_amp);
        }
    } else {
        for (int i = 0; i < mapfac[lev].size(); i++) {
            mapfac[lev][i]->setVal(one);
        }
    }

    if (solverChoice.lsm_type == LandSurfaceType::SLM) {
        BoxList precip_bl = ba.boxList();
        for (auto& b : precip_bl) { b.setRange(2, b.smallEnd(2)); }
        precip[lev] = std::make_unique<MultiFab>(BoxArray(std::move(precip_bl)), dm, 1, ngrow_state);
        precip[lev]->setVal(0.0);
    }

    if (solverChoice.nudging_from_input_sounding) {
        nudge_data[lev] = std::make_unique<MultiFab>(ba, dm, 4, ngrow_state);
        nudge_data[lev]->setVal(0.0);
    }

    if (solverChoice.large_scale_forcing) {
        lsf_data[lev] = std::make_unique<MultiFab>(ba, dm, 8, ngrow_state);
        lsf_data[lev]->setVal(0.0);
    }


    // ********************************************************************************************
    // Build WRF data structures
    // ********************************************************************************************
    IntVect ng  = vars_new[lev][Vars::cons].nGrowVect();

    if (lev == 0) {
        wrf_C1H  = std::make_unique<MultiFab>(ba1d[lev],dm,1,IntVect(ng[0],ng[1],ng[2]));
        wrf_C2H  = std::make_unique<MultiFab>(ba1d[lev],dm,1,IntVect(ng[0],ng[1],ng[2]));
        wrf_C1F  = std::make_unique<MultiFab>(convert(ba1d[lev],IntVect(0,0,1)),dm,1,IntVect(ng[0],ng[1],0));
        wrf_C2F  = std::make_unique<MultiFab>(convert(ba1d[lev],IntVect(0,0,1)),dm,1,IntVect(ng[0],ng[1],0));
        // Pure sigma (hybrid_opt = 0) until a wrfinput or checkpoint says otherwise
        wrf_C1F->setVal(one);
        wrf_C2F->setVal(zero);
        wrf_RDNW = std::make_unique<MultiFab>(ba1d[lev],dm,1,IntVect(ng[0],ng[1],ng[2]));
        wrf_MUB  = std::make_unique<MultiFab>(ba2d[lev],dm,1,IntVect(ng[0],ng[1],ng[2]));
        wrf_PHB  = std::make_unique<MultiFab>(convert(ba,IntVect(0,0,1)),dm,1,IntVect(ngrow+1,ngrow+1,0));
    }

    mf_PSFC[lev] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ng);

    //*********************************************************
    // Variables for Fitch model for windfarm parametrization
    //*********************************************************
#if defined(ERF_USE_WINDFARM)
    if (solverChoice.windfarm_type == WindFarmType::Fitch){
        vars_windfarm[lev].define(ba, dm, 5, ngrow_state); // V, dVabsdt, dudt, dvdt, dTKEdt
    }
    if (solverChoice.windfarm_type == WindFarmType::EWP){
        vars_windfarm[lev].define(ba, dm, 3, ngrow_state); // dudt, dvdt, dTKEdt
    }
    if (solverChoice.windfarm_type == WindFarmType::SimpleAD) {
        vars_windfarm[lev].define(ba, dm, 2, ngrow_state);// dudt, dvdt
    }
    if (solverChoice.windfarm_type == WindFarmType::GeneralAD) {
        vars_windfarm[lev].define(ba, dm, 3, ngrow_state);// dudt, dvdt, dwdt
    }
        Nturb[lev].define(ba, dm, 1, ngrow_state); // Number of turbines in a cell
        SMark[lev].define(ba, dm, 2, 1); // Free stream velocity/source term
                                                   // sampling marker in a cell - 2 components
#endif

    if (solverChoice.custom_binary_lateral_forcing) {

        int ncomp_extra = 2;
        int nvars = vars_new[lev].size();

        // Resize all containers
        forecast_state_1[lev].resize(nvars + 1);
        forecast_state_2[lev].resize(nvars + 1);
        forecast_state_interp[lev].resize(nvars + 1);

        // Define the "normal" components, with the same staggering as the state they
        //    stand for: the velocities live on faces
        for (int comp = 0; comp < nvars; ++comp) {
            const MultiFab& src = vars_new[lev][comp];
            ncomp = src.nComp();
            const BoxArray ba_comp = convert(ba, src.ixType());

            forecast_state_1[lev][comp].define(ba_comp, dm, ncomp, ng);
            forecast_state_2[lev][comp].define(ba_comp, dm, ncomp, ng);
            forecast_state_interp[lev][comp].define(ba_comp, dm, ncomp, ng);
        }

        // Define the "extra" component (last slot)
        {
            const MultiFab& src0 = vars_new[lev][0];
            ngrow = src0.nGrow();
            int idx = nvars;

            forecast_state_1[lev][idx].define(ba, dm, ncomp_extra, ngrow);
            forecast_state_2[lev][idx].define(ba, dm, ncomp_extra, ngrow);
            forecast_state_interp[lev][idx].define(ba, dm, ncomp_extra, ngrow);
        }
        bool regrid_forces_file_read = true;
        WeatherDataInterpolation(lev, t_new[0],z_phys_nd, regrid_forces_file_read);
    }


    if (solverChoice.custom_binary_surface_forcing)

    {
        const MultiFab& src = vars_new[lev][0];
        const amrex::DistributionMapping& dm_hc = src.DistributionMap();

        surface_state_1[lev].define(ba2d[lev], dm_hc, 2, src.nGrow());
        surface_state_2[lev].define(ba2d[lev], dm_hc, 2, src.nGrow());
        surface_state_interp[lev].define(ba2d[lev], dm_hc, 2, src.nGrow());

        bool regrid_forces_file_read = true;
        SurfaceDataInterpolation(lev, t_new[0], z_phys_nd, regrid_forces_file_read);
    }

    // Wave height and wavelength for erf.most.roughness_type_sea = wave_coupled, filled
    //    at level 0 by a driver (EnableDriverWaveCoupling)
    const bool make_wave_fields = m_driver_supplies_waves && lev == 0;
    if (make_wave_fields) {
        auto Hwave_new = std::make_unique<MultiFab>(ba2d[lev],dm,1,IntVect(3,3,0));
        auto Lwave_new = std::make_unique<MultiFab>(ba2d[lev],dm,1,IntVect(3,3,0));
        Hwave_new->setVal(0.);
        Lwave_new->setVal(0.);
        // A remade level keeps the values of the last exchange until the next one
        if (Hwave[lev] && Lwave[lev]) {
            Hwave_new->ParallelCopy(*Hwave[lev]);
            Lwave_new->ParallelCopy(*Lwave[lev]);
            Hwave_new->FillBoundary(geom[lev].periodicity());
            Lwave_new->FillBoundary(geom[lev].periodicity());
        }
        Hwave[lev] = std::move(Hwave_new);
        Lwave[lev] = std::move(Lwave_new);
    }



    //*********************************************************
    // Radiation heating source terms
    //*********************************************************
    // Every radiation model (RRTMGP, Simple, TwoStream) writes the same
    // 2-component (SW, LW) heating rates, so the arrays are shaped the same
    // way whichever one erf.radiation_model selects.
    if (solverChoice.rad_type != RadiationType::None)
    {
        // Allocate with 1 ghost cell for interpolation stencil (cell_cons_interp)
        // and FillBoundary operations (needed for nested patches)
        qheating_rates[lev] = std::make_unique<MultiFab>(ba, dm, 2, 1);
        // Level layout (RRTMGP's): index k holds the fluxes at the lower
        // interface of layer k, and the top-of-atmosphere interface sits in
        // the z-ghost cell above the top layer (k = khi + 1), which is why
        // the array carries one ghost cell in z. See ERF.H.
        //
        // The ghost cells in x and y are not part of that layout. They are here so that
        // this array can be the coarse source of an InterpFromCoarseLevel, exactly as
        // qheating_rates is: that overload asserts that the coarse source itself carries
        // the ghost cells the interpolation stencil reads, and its ParallelCopy then
        // reads them. See the note in ERF_AdvanceRadiation.cpp.
        rad_fluxes[lev]     = std::make_unique<MultiFab>(ba, dm, 4, IntVect(1,1,1));
        qheating_rates[lev]->setVal(zero);
        // Zeroing the ghost cells too is load-bearing, not tidiness: the ghost cells that
        // lie outside the physical domain are never written by anything else, and they are
        // read as interpolation-stencil neighbors when this level is a parent.
        rad_fluxes[lev]->setVal(zero);
    }

    if (solverChoice.topographicChoice.active()) {
        topographic_radiation.define_level(lev, ba2d[lev], dm, geom[lev]);
    }

    // Check column-layout requirements before the affected physics sees this level.
    check_ibseb_level_grid(lev, ba);
    check_rad_level_grids(lev, ba);

    // Two-stream radiation: the model owns its 2D surface property fields.
    if (solverChoice.rad_type == RadiationType::TwoStream)
    {
        two_stream_rad.define_level(lev, solverChoice.radChoice, solverChoice.rdOcp, ba2d[lev], dm,
                                    ba, geom[lev].Domain(), solverChoice.rad_feeds_lsm(),
                                    solverChoice.lsm_type == LandSurfaceType::SLM ||
                                    solverChoice.topographicChoice.active(),
                                    solverChoice.topo_shades_seb_ground());
        check_topo_ground_nest(lev, ba);
    }
    // With erf.radiation.seb_enable the force-restore ground owns its own fields, on the
    // same grids; a no-op without the balance (ForceRestoreLand::active()).
    force_restore_land.define_level(lev, solverChoice.radChoice, ba2d[lev], dm);
    // With RRTMGP driving the ground, the down fluxes it holds; unset until RRTMGP's next
    // call on this level (a no-op otherwise).
    rrtmgp_land.define_level(lev, ba2d[lev], dm);

    //*********************************************************
    // Turbulent perturbation region initialization
    //*********************************************************
    if (solverChoice.use_perturbation(lev))
    {
        turbPert.init_tpi_type(lev, solverChoice.pert_type[lev], max_level);
        turbPert.init_tpi(lev, subdomains[lev], geom[lev].CellSizeArray(),
                          ba, dm, ngrow_state, pp_prefix, refRatio(), max_level,
                          solverChoice.perturbation_auto);
    }

    //
    // Define the land mask here and set it to all land by default
    // NOTE: the logic below will BREAK if we have any grids not touching the bottom boundary
    //
    {
    lmask_lev[lev].resize(1);
    auto ngv = lev_new[Vars::cons].nGrowVect(); ngv[2] = 0;
    lmask_lev[lev][0] = std::make_unique<iMultiFab>(ba2d[lev],dm,1,ngv);
    lmask_lev[lev][0]->setVal(solverChoice.is_land[lev]);
    lmask_lev[lev][0]->FillBoundary(geom[lev].periodicity());
    if (solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
        capture_underlying_landmask(lev);
    }

    land_type_lev[lev].resize(1);
    land_type_lev[lev][0] = std::make_unique<iMultiFab>(ba2d[lev],dm,1,ngv);
    land_type_lev[lev][0]->setVal(0);
    land_type_lev[lev][0]->FillBoundary(geom[lev].periodicity());

    soil_type_lev[lev].resize(1);
    soil_type_lev[lev][0] = std::make_unique<iMultiFab>(ba2d[lev],dm,1,ngv);
    soil_type_lev[lev][0]->setVal(0);
    soil_type_lev[lev][0]->FillBoundary(geom[lev].periodicity());

    urb_frac_lev[lev].resize(1);
    urb_frac_lev[lev][0] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
    urb_frac_lev[lev][0]->setVal(one);
    urb_frac_lev[lev][0]->FillBoundary(geom[lev].periodicity());
    }

    // Read in tables needed for windfarm simulations
    // fill in Nturb multifab - number of turbines in each mesh cell
    // write out the vtk files for wind turbine location and/or
    // actuator disks
    #ifdef ERF_USE_WINDFARM
        //init_windfarm(lev);
    #endif

    if (lev > 0) {
        fine_mask[lev] = std::make_unique<MultiFab>(grids[lev-1], dmap[lev-1], 1, 0);
        build_fine_mask(lev, *fine_mask[lev].get());
    }

#ifdef ERF_USE_FFT
    if ( ( (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible)               || (solverChoice.project_initial_velocity[lev] == 1) ) &&
         ( (solverChoice.mesh_type == MeshType::ConstantDz) || (solverChoice.mesh_type == MeshType::StretchedDz) ) ) {
        build_fft_solvers(lev);
    }
#endif

    mfvec_surface_fluxes[lev].define(ba2d[lev],dm,2,0);
    mfvec_surface_fluxes[lev].setVal(0.0);
}

/**
 * Is any (i,j) column of this BoxArray covered by more than one box?
 *
 * Projecting every box onto a common z index turns "two boxes stacked in z" into
 * "two overlapping 2D boxes", so a non-disjoint projection is exactly the test for
 * a grid that has been decomposed in the vertical.
 *
 * @param[in] ba BoxArray to test
 */
bool
ERF::grids_are_split_in_z (const BoxArray& ba)
{
    BoxList bl(ba.ixType());
    for (int i(0); i < ba.size(); ++i) {
        Box b(ba[i]); b.setRange(2,0);
        bl.push_back(b);
    }
    return !(BoxArray(std::move(bl)).isDisjoint());
}

/**
 * Build the map of the vertical extent of the grid column over each (i,j).
 *
 * The implicit vertical diffusion solves invert one tridiagonal system per column, so
 * they are only well posed if each column lives in a single box.  We enforce that here,
 * then record each column's [klo,khi] on a z-slab with a one-cell halo in x and y; a box
 * can then read the vertical extent of the column on the other side of any of its faces,
 * which is what the staggered (u,v) solves need to agree with their neighbors.
 *
 * @param[in] lev level of refinement
 * @param[in] ba  BoxArray at this level
 * @param[in] dm  DistributionMapping at this level
 */
void
ERF::define_column_kextent (int lev, const BoxArray& ba, const DistributionMapping& dm)
{
    if (grids_are_split_in_z(ba))
    {
        bool implicit_var   = (solverChoice.do_implicit_thermal_diffusion(lev) ||
                               solverChoice.do_implicit_momentum_diffusion(lev));
        bool implicit_stage = false;
        if (lev < solverChoice.vert_implicit_fac.size()) {
            for (int nrk(0); nrk < solverChoice.vert_implicit_fac[lev].size(); ++nrk) {
                if (solverChoice.vert_implicit_fac[lev][nrk] > zero) { implicit_stage = true; }
            }
        }
        if (implicit_var && implicit_stage) {
            Abort("The grids at level " + std::to_string(lev) + " are decomposed in the vertical, "
                  "which cannot be combined with implicit vertical diffusion: the solve inverts one "
                  "tridiagonal system per column, and a column split across boxes would instead be "
                  "solved piecewise with spurious internal boundaries, giving an answer that depends "
                  "on the grid decomposition.  Either set erf.vert_implicit_fac = 0 0 0 (or turn off "
                  "erf.implicit_thermal_diffusion and erf.implicit_momentum_diffusion), or choose "
                  "grids that are not split in z.");
        }
    }

    column_kextent[lev] = std::make_unique<iMultiFab>(ba2d[lev], dm, 2, IntVect(1,1,0));

    // Columns that no box covers -- outside the level, or outside the domain -- keep these
    // sentinels, which drop out of the max/min that defines the solve range below.
    column_kextent[lev]->setVal(column_kextent_lo_sentinel, 0, 1, IntVect(1,1,0));
    column_kextent[lev]->setVal(column_kextent_hi_sentinel, 1, 1, IntVect(1,1,0));

    // NOTE: no ParallelFor here.  This is a private member function, and nvcc does not allow
    //       an extended (__device__) lambda inside a member function with private or protected
    //       access.  Each box contributes a single (klo,khi) pair over its whole footprint,
    //       so BaseFab::setVal fills it on the device without needing a lambda at all.
    for (MFIter mfi(*column_kextent[lev]); mfi.isValid(); ++mfi)
    {
        const Box& vbx  = mfi.validbox();
        const Box& bx3d = ba[mfi.index()];
        IArrayBox& kext_fab = (*column_kextent[lev])[mfi];
        kext_fab.setVal<RunOn::Device>(bx3d.smallEnd(2), vbx, 0, 1);
        kext_fab.setVal<RunOn::Device>(bx3d.bigEnd(2)  , vbx, 1, 1);
    }

    column_kextent[lev]->FillBoundary(geom[lev].periodicity());
}

// The flux register at lev sits on the lev-1 / lev interface, so it must be rebuilt
// whenever the grids at either lev or lev-1 change.
void
ERF::make_flux_register (int lev)
{
    if (solverChoice.coupling_type != CouplingType::TwoWay || lev == 0) {
        advflux_reg[lev].reset();
        make_sbm_flux_register(lev);
        return;
    }
    int ncomp_reflux = vars_new[0][Vars::cons].nComp();
    advflux_reg[lev] = std::make_unique<YAFluxRegister>(grids[lev], grids[lev-1],
                                                        dmap[lev] ,  dmap[lev-1],
                                                        geom[lev] ,  geom[lev-1],
                                                        ref_ratio[lev-1], lev, ncomp_reflux);
    make_sbm_flux_register(lev);
}

void
ERF::update_diffusive_arrays (int lev, const BoxArray& ba, const DistributionMapping& dm)
{
    // ********************************************************************************************
    // Diffusive terms
    // ********************************************************************************************
    bool l_use_eb = (SolverChoice::terrain_type == TerrainType::EB);
    bool l_use_terrain = (SolverChoice::terrain_type != TerrainType::None && !l_use_eb);
    bool l_use_kturb   = solverChoice.turbChoice[lev].use_kturb;
    bool l_use_diff    = ( (solverChoice.diffChoice.molec_diff_type != MolecDiffType::None) ||
                           l_use_kturb );
    bool l_need_SmnSmn = solverChoice.turbChoice[lev].use_keqn;
    bool l_use_moist   = (  solverChoice.moisture_type != MoistureType::None  );
    bool l_rotate      = (  solverChoice.use_rotate_surface_flux  );
    bool l_Surf_X      = phys_bc_type[Orientation::xlo()] == ERF_BC::surface_layer || phys_bc_type[Orientation::xhi()] == ERF_BC::surface_layer;
    bool l_Surf_Y      = phys_bc_type[Orientation::ylo()] == ERF_BC::surface_layer || phys_bc_type[Orientation::yhi()] == ERF_BC::surface_layer;


    bool l_implicit_diff = (solverChoice.vert_implicit_fac[lev][0] > 0 ||
                            solverChoice.vert_implicit_fac[lev][1] > 0 ||
                            solverChoice.vert_implicit_fac[lev][2] > 0);

    bool l_eb_surface_layer = (l_use_eb && solverChoice.ebChoice.eb_boundary_type == EBBoundaryType::SurfaceLayer);

    BoxArray ba12 = convert(ba, IntVect(1,1,0));
    BoxArray ba13 = convert(ba, IntVect(1,0,1));
    BoxArray ba23 = convert(ba, IntVect(0,1,1));

    Tau[lev].resize(9);
    Tau_corr[lev].resize(2);

    // Always resize Tau_EB structure, even if not used, because other code checks nullptr
    Tau_EB[lev].resize(2);  // tau_eb13 and tau_eb23
    for (int comp = 0; comp < 2; ++comp) {
        Tau_EB[lev][comp].resize(3);  // xface, yface, zface
    }

    if (l_use_diff) {
        //
        // NOTE: We require ghost cells in the vertical when allowing grids that don't
        //       cover the entire vertical extent of the domain at this level
        //
        Tau[lev][TauType::tau11] = std::make_unique<MultiFab>( ba  , dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau11]->setVal(zero);
        Tau[lev][TauType::tau22] = std::make_unique<MultiFab>( ba  , dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau22]->setVal(zero);
        Tau[lev][TauType::tau33] = std::make_unique<MultiFab>( ba  , dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau33]->setVal(zero);

        Tau[lev][TauType::tau12] = std::make_unique<MultiFab>( ba12, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau12]->setVal(zero);
        Tau[lev][TauType::tau13] = std::make_unique<MultiFab>( ba13, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau13]->setVal(zero);
        Tau[lev][TauType::tau23] = std::make_unique<MultiFab>( ba23, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau23]->setVal(zero);
        if (l_use_terrain || SolverChoice::mesh_type == MeshType::StretchedDz || (l_Surf_X || l_Surf_Y)) {
            Tau[lev][TauType::tau21] = std::make_unique<MultiFab>( ba12, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau21]->setVal(zero);
            Tau[lev][TauType::tau31] = std::make_unique<MultiFab>( ba13, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau31]->setVal(zero);
            Tau[lev][TauType::tau32] = std::make_unique<MultiFab>( ba23, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau32]->setVal(zero);
        } else if (l_implicit_diff) {
            Tau[lev][TauType::tau31] = std::make_unique<MultiFab>( ba13, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau31]->setVal(zero);
            Tau[lev][TauType::tau32] = std::make_unique<MultiFab>( ba23, dm, 1, IntVect(1,1,1) ); Tau[lev][TauType::tau32]->setVal(zero);
        } else {
            Tau[lev][TauType::tau21] = nullptr;
            Tau[lev][TauType::tau31] = nullptr;
            Tau[lev][TauType::tau32] = nullptr;
        }

        // EB diffusive stresses - allocate for all three staggered grids
        if (l_eb_surface_layer) {
            Tau_EB[lev][EBTauType::tau_eb13][EBGridType::xface] = std::make_unique<MultiFab>( convert(ba,IntVect(1,0,0)), dm, 1, IntVect(1,1,1) );
            Tau_EB[lev][EBTauType::tau_eb13][EBGridType::yface] = std::make_unique<MultiFab>( convert(ba,IntVect(0,1,0)), dm, 1, IntVect(1,1,1) );
            Tau_EB[lev][EBTauType::tau_eb13][EBGridType::zface] = std::make_unique<MultiFab>( convert(ba,IntVect(0,0,1)), dm, 1, IntVect(1,1,1) );
            Tau_EB[lev][EBTauType::tau_eb13][EBGridType::xface]->setVal(0.);
            Tau_EB[lev][EBTauType::tau_eb13][EBGridType::yface]->setVal(0.);
            Tau_EB[lev][EBTauType::tau_eb13][EBGridType::zface]->setVal(0.);

            Tau_EB[lev][EBTauType::tau_eb23][EBGridType::xface] = std::make_unique<MultiFab>( convert(ba,IntVect(1,0,0)), dm, 1, IntVect(1,1,1) );
            Tau_EB[lev][EBTauType::tau_eb23][EBGridType::yface] = std::make_unique<MultiFab>( convert(ba,IntVect(0,1,0)), dm, 1, IntVect(1,1,1) );
            Tau_EB[lev][EBTauType::tau_eb23][EBGridType::zface] = std::make_unique<MultiFab>( convert(ba,IntVect(0,0,1)), dm, 1, IntVect(1,1,1) );
            Tau_EB[lev][EBTauType::tau_eb23][EBGridType::xface]->setVal(0.);
            Tau_EB[lev][EBTauType::tau_eb23][EBGridType::yface]->setVal(0.);
            Tau_EB[lev][EBTauType::tau_eb23][EBGridType::zface]->setVal(0.);
        } else {
            for (int comp = 0; comp < 2; ++comp) {
                for (int grid = 0; grid < 3; ++grid) {
                    Tau_EB[lev][comp][grid] = nullptr;
                }
            }
        }

        if (l_implicit_diff && solverChoice.do_implicit_momentum_diffusion(lev))
        {
            Tau_corr[lev][0] = std::make_unique<MultiFab>( ba13, dm, 1, IntVect(1,1,1) ); // Tau31
            Tau_corr[lev][1] = std::make_unique<MultiFab>( ba23, dm, 1, IntVect(1,1,1) ); // Tau32
            Tau_corr[lev][0]->setVal(zero);
            Tau_corr[lev][1]->setVal(zero);
        } else {
            Tau_corr[lev][0] = nullptr;
            Tau_corr[lev][1] = nullptr;
        }

        SFS_hfx1_lev[lev] = std::make_unique<MultiFab>( convert(ba,IntVect(1,0,0)), dm, 1, IntVect(1,1,1) );
        SFS_hfx2_lev[lev] = std::make_unique<MultiFab>( convert(ba,IntVect(0,1,0)), dm, 1, IntVect(1,1,1) );
        SFS_hfx3_lev[lev] = std::make_unique<MultiFab>( convert(ba,IntVect(0,0,1)), dm, 1, IntVect(1,1,1) );
        SFS_diss_lev[lev] = std::make_unique<MultiFab>( ba  , dm, 1, IntVect(1,1,1) );
        SFS_hfx1_lev[lev]->setVal(zero);
        SFS_hfx2_lev[lev]->setVal(zero);
        SFS_hfx3_lev[lev]->setVal(zero);
        SFS_diss_lev[lev]->setVal(zero);

        // EB heat fluxes
        if (l_use_eb) {
            hfx3_EB[lev] = std::make_unique<MultiFab>( ba, dm, 1, IntVect(1,1,1) );
            hfx3_EB[lev]->setVal(zero);
        } else {
            hfx3_EB[lev] = nullptr;
        }

        if (l_use_moist) {
            // With moisture tags, component 1+k holds tag set k's share of the surface vapor flux
            const int ncomp_q1fx3 = 1 + (moisture_tags ? moisture_tags->n_tags() : 0);
            SFS_q1fx3_lev[lev] = std::make_unique<MultiFab>( convert(ba,IntVect(0,0,1)), dm, ncomp_q1fx3, IntVect(1,1,1) );
            SFS_q2fx3_lev[lev] = std::make_unique<MultiFab>( convert(ba,IntVect(0,0,1)), dm, 1, IntVect(1,1,1) );
            SFS_q1fx3_lev[lev]->setVal(zero);
            SFS_q2fx3_lev[lev]->setVal(zero);
            if (l_rotate || (l_Surf_X || l_Surf_Y)) {
                SFS_q1fx1_lev[lev] = std::make_unique<MultiFab>( convert(ba,IntVect(1,0,0)), dm, 1, IntVect(1,1,1) );
                SFS_q1fx2_lev[lev] = std::make_unique<MultiFab>( convert(ba,IntVect(0,1,0)), dm, 1, IntVect(1,1,1) );
                SFS_q1fx1_lev[lev]->setVal(zero);
                SFS_q1fx2_lev[lev]->setVal(zero);
            } else {
                SFS_q1fx1_lev[lev] = nullptr;
                SFS_q1fx2_lev[lev] = nullptr;
            }
        } else {
            SFS_q1fx1_lev[lev] = nullptr;
            SFS_q1fx2_lev[lev] = nullptr;
            SFS_q1fx3_lev[lev] = nullptr;
            SFS_q2fx3_lev[lev] = nullptr;
        }
    } else {
        for (int i = 0; i < 9; i++) {
            Tau[lev][i] = nullptr;
        }
        SFS_hfx1_lev[lev] = nullptr; SFS_hfx2_lev[lev] = nullptr; SFS_hfx3_lev[lev] = nullptr;
        SFS_q1fx1_lev[lev] = nullptr; SFS_q1fx2_lev[lev] = nullptr; SFS_q1fx3_lev[lev] = nullptr;
        SFS_q2fx3_lev[lev] = nullptr;
        SFS_diss_lev[lev] = nullptr;
    }

    if (l_use_kturb) {
        eddyDiffs_lev[lev] = std::make_unique<MultiFab>(ba, dm, EddyDiff::NumDiffs, 2);
        eddyDiffs_lev[lev]->setVal(zero);
        if(l_need_SmnSmn) {
            SmnSmn_lev[lev] = std::make_unique<MultiFab>( ba, dm, 1, 0 );
            SmnSmn_lev[lev]->setVal(zero);
        } else {
            SmnSmn_lev[lev] = nullptr;
        }
    } else {
        eddyDiffs_lev[lev] = nullptr;
        SmnSmn_lev[lev]    = nullptr;
    }
}

//
// Overwrite the k=0 slab of z_phys with the terrain surface at this level's resolution
//
void
ERF::fill_terrain_surface (int lev, MultiFab& z_phys, double elapsed_time)
{
    int ngrow = ComputeGhostCells(solverChoice) + 2;
    Box bx(surroundingNodes(Geom(lev).Domain())); bx.grow(ngrow);
    FArrayBox terrain_fab(makeSlab(bx,2,0),1);

    //
    // If we are using fitted mesh then we use the surface as defined above
    // If we are not using fitted mesh but are using z_levels, we still need z_phys (for now)
    //    but we need to use a flat terrain for the mesh itself (the EB data has already been made
    //    from the correct terrain)
    //
    // A flat surface sits on the lowest z level, which is geometry.prob_lo[2] on a stretched
    //    grid, so that the mesh built from the levels spans them (#4442)
    //
    if (solverChoice.terrain_type != TerrainType::StaticFittedMesh &&
        solverChoice.terrain_type != TerrainType::MovingFittedMesh) {
            terrain_fab.template setVal<RunOn::Device>(zlevels_stag[lev][0]);
    } else if (!prob->terrain_is_specified()) {
            terrain_fab.template setVal<RunOn::Device>(zlevels_stag[lev][0]);
    } else {
        //
        // Fill the values of the terrain height at k=0 only
        //
        prob->init_terrain_surface(geom[lev],terrain_fab,elapsed_time);
    }

    for (MFIter mfi(z_phys,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Box isect = terrain_fab.box() & z_phys[mfi].box();
        if (!isect.isEmpty()) {
            z_phys[mfi].template copy<RunOn::Device>(terrain_fab,isect,0,isect,0,1);
        }
    }
}

/**
 * Build the nodal heights of level lev in dst from the terrain description: interpolate from
 * the coarser level's heights crse_znd (lev > 0 only; pass nullptr at level 0), put the terrain
 * surface at this level's resolution in the k=0 slab (unless the fine terrain is interpolated),
 * and fit the mesh to it.  dst may live on any BoxArray at level lev; only its own boxes and ghost
 * nodes are filled, so a level and a temporary MultiFab on the same boxes get identical heights.
 * This is the path for terrain given by the problem (not WRFInput or Metgrid).
 *
 * @param[in]  lev       level of refinement whose resolution dst has
 * @param[in]  crse_znd  heights of level lev-1, with all their ghost nodes filled (lev > 0)
 * @param[out] dst       nodal heights at level lev
 * @param[in]  time      time at which the terrain surface is evaluated
 */
void
ERF::build_zphys_nd (int lev, const MultiFab* crse_znd, MultiFab& dst, double time)
{
    if (lev > 0) {
        AMREX_ALWAYS_ASSERT(crse_znd != nullptr);
        //
        // First interpolate from coarser level
        // NOTE: this interpolater assumes that ALL ghost cells of the coarse MultiFab
        //       have been pre-filled - this includes ghost cells both inside and outside
        //       the domain
        //
        InterpFromCoarseLevel(dst, dst.nGrowVect(),
                              IntVect(0,0,0), // do NOT fill ghost cells outside the domain
                              *crse_znd, 0, 0, 1,
                              geom[lev-1], geom[lev],
                              refRatio(lev-1), &node_bilinear_interp,
                              domain_bcs_type, BCVars::cons_bc);
    }

    //
    // The STF and Sullivan TF transformations are only defined on a level that
    // spans the full column, so on a fine level we build the mesh from the one
    // just interpolated from the coarse level instead.  "interpolate" uses that
    // mesh as-is; "transform" additionally reads the terrain at the fine
    // resolution and blends it in with a correction that decays with height.
    //
    ParmParse pp("erf");
    int terrain_smoothing = 0;
    pp.query("terrain_smoothing", terrain_smoothing);

    FineTerrain fine_terrain = (lev > 0 && terrain_smoothing != 0) ? which_fine_terrain()
                                                                  : FineTerrain::None;

    //
    // Save the interpolated mesh before the fine terrain overwrites the k=0 slab,
    // since the transform is expressed relative to it.  The ghost nodes are
    // included because the transform corrects the ghost columns as well.
    //
    MultiFab z_phys_interp;
    if (fine_terrain == FineTerrain::Transform) {
        z_phys_interp.define(dst.boxArray(), dst.DistributionMap(), 1, dst.nGrowVect());
        MultiFab::Copy(z_phys_interp, dst, 0, 0, 1, dst.nGrowVect());
    }

    if (fine_terrain != FineTerrain::Interpolate) {
        fill_terrain_surface(lev, dst, time);
    }

    // This also fills the values of dst outside the domain
    make_terrain_fitted_coords(lev,geom[lev],dst,zlevels_stag[lev],phys_bc_type,
                               fine_terrain,
                               (fine_terrain == FineTerrain::Transform) ? &z_phys_interp : nullptr,
                               (solverChoice.terrain_type == TerrainType::MovingFittedMesh));
}

void
ERF::init_zphys (int lev, double elapsed_time, bool make_immersed_geometry)
{
    // For EB, z_phys_nd was already initialized with the correct z_offset by init_default_zphys.
    // The terrain-fitting (BTF) done below is irrelevant for a flat EB mesh and would clobber
    // the offset, so return early here.
    if (solverChoice.terrain_type == TerrainType::EB) {
        Real dzmin = get_dzmin_terrain(*z_phys_nd[lev]);
        micro->Set_dzmin(lev, dzmin);
        return;
    }

    if (solverChoice.init_type != InitType::WRFInput && solverChoice.init_type != InitType::Metgrid)
    {
        build_zphys_nd(lev, (lev > 0) ? z_phys_nd[lev-1].get() : nullptr, *z_phys_nd[lev], elapsed_time);

        // Periodicity takes the period lengths, not flags; keep x/y, drop z
        IntVect xy_period = geom[lev].periodicity().intVect();
        xy_period[2] = 0;
        z_phys_nd[lev]->FillBoundary(Periodicity(xy_period));

        if (lev == 0) {
            Real zmax = z_phys_nd[0]->max(0,0,false);
            Real rel_diff = (zmax - zlevels_stag[0][zlevels_stag[0].size()-1]) / zmax;
            if (rel_diff > Real(1.e-8)) {
                amrex::Print() << "max of zphys_nd " << zmax << std::endl;
                amrex::Print() << "max of zlevels  " << zlevels_stag[0][zlevels_stag[0].size()-1] << std::endl;
                amrex::Warning("Terrain is taller than domain top!");
            }
#if 0
            // This remains commented out until we verify that the stretched and variable dz pathways
            //   in fact give the same answer when appropriate
            if (SolverChoice::mesh_type == MeshType::VariableDz)
            {
                check_mesh_type(lev);
            }
#endif
        } // lev == 0

    } else {
        // If a WRFInput / met_em file is NOT provided for a finer level, we simply
        // interpolate the terrain from the coarse level. This is necessary since we
        // average_down the terrain (see ERF_MakeNewLevel.cpp).
        //
        // If a file IS present at this level, the terrain has already been built from
        // that file's PH + PHB by init_terrain_from_wrfinput (or its metgrid analog),
        // which runs BEFORE this routine on both the from-scratch and the from-coarse
        // paths (init_only precedes init_zphys there because level 0 has to read its
        // terrain and its data in the same pass). Interpolating from the coarse level
        // here would therefore throw that away and leave the fine level running on
        // coarse-derived heights -- so we must not do it.
        //
        // NOTE: this is the behavior the comment here has always described; the guard
        //       below is what actually makes it true.
        if ( (lev > 0) && nc_init_file[lev].empty() ) {
            //
            // First interpolate from coarser level if there is one
            // NOTE: this interpolater assumes that ALL ghost cells of the coarse MultiFab
            //       have been pre-filled - this includes ghost cells both inside and outside
            //       the domain
            //
            InterpFromCoarseLevel(*z_phys_nd[lev], z_phys_nd[lev]->nGrowVect(),
                                  z_phys_nd[lev]->nGrowVect(), // DO fill ghost cells outside the domain
                                  *z_phys_nd[lev-1], 0, 0, 1,
                                  geom[lev-1], geom[lev],
                                  refRatio(lev-1), &node_bilinear_interp,
                                  domain_bcs_type, BCVars::cons_bc);
        }
    } // init_type

    if (solverChoice.flat_terrain) {
        validate_flat_terrain(lev, *z_phys_nd[lev], zlevels_stag[lev]);
    }

    if (make_immersed_geometry &&
        (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
         solverChoice.buildings_type == BuildingsType::ImmersedForcing)) {
        // Building heights over fitted terrain are physical AGL values. The EB geometry
        // therefore cannot be made in initializeEB(): invert the roof through this level's
        // completed mapped mesh first, then blank from that level-specific geometry.
        if (defer_fitted_building_eb()) { build_fitted_building_eb(lev); }
        build_immersed_building_heights(lev);
        make_terrain_blanking(lev);
        check_if_cf_mismatch(lev);
        const bool forcing_active = immersed_forcing_active(lev);

        // Keep imported WRFInput/Metgrid winds in immersed cells at startup.
        // Where active, momentum forcing relaxes the winds during time stepping
        // instead of replacing them abruptly during initialization.
        if (forcing_active &&
            solverChoice.init_type != InitType::WRFInput &&
            solverChoice.init_type != InitType::Metgrid) {
            init_immersed_forcing(lev);
        }

        // Immersed terrain has no resolution cutoff. This also restores stale
        // building landmask values if a buffered patch edge moves on regrid.
        if (forcing_active) { sync_immersed_landmask(lev); }
    }

    // Compute the min dz and pass to the micro model
    Real dzmin = get_dzmin_terrain(*z_phys_nd[lev]);
    micro->Set_dzmin(lev, dzmin);
}

void
ERF::remake_zphys (int lev, Real time, std::unique_ptr<MultiFab>& temp_zphys_nd)
{
    if (solverChoice.init_type != InitType::WRFInput && solverChoice.init_type != InitType::Metgrid)
    {
        if (lev == 0) {
            temp_zphys_nd->ParallelCopy(*z_phys_nd[lev], 0, 0, 1, z_phys_nd[lev]->nGrowVect(), z_phys_nd[lev]->nGrowVect());
        } else {
            build_zphys_nd(lev, z_phys_nd[lev-1].get(), *temp_zphys_nd, time);
        } // lev > 0

        std::swap(temp_zphys_nd, z_phys_nd[lev]);

    } else {
        if (lev == 0) {
            temp_zphys_nd->ParallelCopy(*z_phys_nd[lev], 0, 0, 1, z_phys_nd[lev]->nGrowVect(), z_phys_nd[lev]->nGrowVect());
        } else {
            //
            // First interpolate from coarser level
            // NOTE: this interpolater assumes that ALL ghost cells of the coarse MultiFab
            //       have been pre-filled - this includes ghost cells both inside and outside
            //       the domain
            //
            InterpFromCoarseLevel(*temp_zphys_nd, z_phys_nd[lev]->nGrowVect(),
                                  z_phys_nd[lev]->nGrowVect(), // DO fill ghost cells outside the domain
                                  *z_phys_nd[lev-1], 0, 0, 1,
                                  geom[lev-1], geom[lev],
                                  refRatio(lev-1), &node_bilinear_interp,
                                  domain_bcs_type, BCVars::cons_bc);

            //
            // If this level has its own wrfinput / met_em file then its terrain was built
            // from that file's PH + PHB, and the coarse interpolation above is only the
            // right answer in the parts of the NEW grids that the OLD grids did not cover.
            // ParallelCopy writes only where source and destination overlap, so this keeps
            // the file-derived terrain wherever we already had it and leaves the
            // coarse-interpolated values everywhere else.
            //
            // Without this, every regrid would quietly demote a nested level back onto
            // coarse-interpolated heights -- which is the same thing the guard in
            // init_zphys above exists to prevent at initialization.
            //
            if (has_file_maps(lev)) { copy_file_map(temp_zphys_nd.get(), file_maps[lev].z_nd.get(), lev); }
            if (!nc_init_file[lev].empty()) {
                temp_zphys_nd->ParallelCopy(*z_phys_nd[lev], 0, 0, 1,
                                            z_phys_nd[lev]->nGrowVect(), z_phys_nd[lev]->nGrowVect());
            }

        } // lev > 0

        std::swap(temp_zphys_nd, z_phys_nd[lev]);
    }

    if (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
        solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
        // Regridding changes both the level grids and, for a fileless real-data level, the
        // interpolated z_phys. Rebuild its mapped roof and EB factories before blanking.
        if (defer_fitted_building_eb()) { build_fitted_building_eb(lev); }
        build_immersed_building_heights(lev);
        make_terrain_blanking(lev);
        if (solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
            immersed_forcing_active(lev)) { sync_immersed_landmask(lev); }
        check_if_cf_mismatch(lev);
    }

    // Compute the min dz and pass to the micro model
    Real dzmin = get_dzmin_terrain(*z_phys_nd[lev]);
    micro->Set_dzmin(lev, dzmin);
}

void
ERF::capture_underlying_landmask (int lev)
{
    if (lmask_lev[lev].empty() || !lmask_lev[lev][0]) { return; }

    const auto& mask = *lmask_lev[lev][0];
    underlying_lmask_lev[lev] = std::make_unique<iMultiFab>(
        mask.boxArray(), mask.DistributionMap(), 1, mask.nGrowVect());
    iMultiFab::Copy(*underlying_lmask_lev[lev], mask, 0, 0, 1, mask.nGrowVect());
}

void
ERF::sync_immersed_landmask (int lev)
{
    if (lmask_lev[lev].empty() || !lmask_lev[lev][0]) { return; }
    const bool building = solverChoice.buildings_type == BuildingsType::ImmersedForcing;
    if (building && !underlying_lmask_lev[lev]) {
        capture_underlying_landmask(lev);
    }
    for (MFIter mfi(*lmask_lev[lev][0]); mfi.isValid(); ++mfi) {
        // Surface arrays retain one projected FAB for every three-dimensional grid.
        // When grids are stacked in z, only the projected FAB paired with the bottom
        // grid owns this surface column; an upper grid's terrain_blanking FAB does not
        // contain k=0.
        if (grids[lev][mfi.index()].smallEnd(2) != geom[lev].Domain().smallEnd(2)) { continue; }
        const auto land = lmask_lev[lev][0]->array(mfi);
        const auto blank = terrain_blanking[lev]->const_array(mfi);
        if (building) {
            const auto underlying = underlying_lmask_lev[lev]->const_array(mfi);
            ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                land(i,j,k) = (blank(i,j,0) > 0.0) ? 2 : underlying(i,j,k);
            });
        } else {
            ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (blank(i,j,0) > 0.0) { land(i,j,k) = 2; }
            });
        }
    }
    lmask_lev[lev][0]->FillBoundary(geom[lev].periodicity());
}

/**
 * The immersed terrain's (or buildings') solid fraction on level lev, one minus the EB volume
 * fraction, with fractions below eb2.small_volfrac (almost fluid cells) set to zero in the valid
 * cells and in the ghost cells FillBoundary fills; with the face-centered factories, the same on
 * the faces. A fresh start, a regrid and a restart all build it here, so a restarted run forces
 * the same cells as the run it continues. On levels coarser than the building cutoff, all
 * allocated masks are zero. On finer immersed-building levels, the configurable lateral
 * patch-edge buffer is applied after the EB-derived masks are built.
 *
 * @param lev Integer specifying the level
 */
void
ERF::make_terrain_blanking (int lev)
{
    // Keep allocated masks empty on levels where building forcing is disabled.
    // IBSEB, plotfiles, and IB-aware PBL schemes still read these masks.
    if (solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
        !immersed_forcing_active(lev)) {
        terrain_blanking[lev]->setVal(zero);
        if (terrain_blanking_xface[lev]) { terrain_blanking_xface[lev]->setVal(zero); }
        if (terrain_blanking_yface[lev]) { terrain_blanking_yface[lev]->setVal(zero); }
        if (terrain_blanking_zface[lev]) { terrain_blanking_zface[lev]->setVal(zero); }
        return;
    }

    // eb2.small_volfrac, read once in SolverChoice before the EB build, so the blanking, the EB
    // and the forcing kernels share it
    const Real small_volfrac = solverChoice.if_small_volfrac;

    // Cell-centered terrain blanking
    terrain_blanking[lev]->setVal(one);
    const int ng_sub = std::min(ComputeGhostCells(solverChoice) + 2, EBFactory(lev).getVolFrac().nGrow());
    MultiFab::Subtract(*terrain_blanking[lev], EBFactory(lev).getVolFrac(), 0, 0, 1, ng_sub);

    // Clip small terrain_blanking values (almost fluid cells) using same threshold as eb2.small_volfrac
    if (small_volfrac > zero) {
        for (MFIter mfi(*terrain_blanking[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.tilebox();
            auto const& tblank = terrain_blanking[lev]->array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                if (tblank(i,j,k) < small_volfrac) { tblank(i,j,k) = zero; }
            });
        }
    }
    terrain_blanking[lev]->FillBoundary(geom[lev].periodicity());

#if USE_FC_FACTORY
    if (use_native_fc_factories()) {

    // Face-centered terrain blanking from face-centered EB volume fractions
    terrain_blanking_xface[lev]->setVal(one);
    terrain_blanking_yface[lev]->setVal(one);
    terrain_blanking_zface[lev]->setVal(one);

    // Check if face factories are available before using them
    auto const* u_factory = eb[lev]->get_u_const_factory();
    auto const* v_factory = eb[lev]->get_v_const_factory();
    auto const* w_factory = eb[lev]->get_w_const_factory();

    if (u_factory && v_factory && w_factory) {
        MultiFab::Subtract(*terrain_blanking_xface[lev], u_factory->getVolFrac(), 0, 0, 1, ng_sub);
        MultiFab::Subtract(*terrain_blanking_yface[lev], v_factory->getVolFrac(), 0, 0, 1, ng_sub);
        MultiFab::Subtract(*terrain_blanking_zface[lev], w_factory->getVolFrac(), 0, 0, 1, ng_sub);

        // Clip small terrain_blanking values on faces (almost fluid cells) using same threshold
        if (small_volfrac > zero) {
            for (MFIter mfi(*terrain_blanking_xface[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& xbx = mfi.tilebox();
                auto const& tblank_x = terrain_blanking_xface[lev]->array(mfi);
                ParallelFor(xbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    if (tblank_x(i,j,k) < small_volfrac) { tblank_x(i,j,k) = zero; }
                });
            }
            for (MFIter mfi(*terrain_blanking_yface[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& ybx = mfi.tilebox();
                auto const& tblank_y = terrain_blanking_yface[lev]->array(mfi);
                ParallelFor(ybx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    if (tblank_y(i,j,k) < small_volfrac) { tblank_y(i,j,k) = zero; }
                });
            }
            for (MFIter mfi(*terrain_blanking_zface[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& zbx = mfi.tilebox();
                auto const& tblank_z = terrain_blanking_zface[lev]->array(mfi);
                ParallelFor(zbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    if (tblank_z(i,j,k) < small_volfrac) { tblank_z(i,j,k) = zero; }
                });
            }
        }
    }

    terrain_blanking_xface[lev]->FillBoundary(geom[lev].periodicity());
    terrain_blanking_yface[lev]->FillBoundary(geom[lev].periodicity());
    terrain_blanking_zface[lev]->FillBoundary(geom[lev].periodicity());
    }
#endif

    if (lev > 0 && solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
        solverChoice.terrain_type != TerrainType::ImmersedForcing &&
        solverChoice.if_building_edge_ncells > 0) {
        buffer_immersed_building_edges(*terrain_blanking[lev],
                                       terrain_blanking_xface[lev].get(),
                                       terrain_blanking_yface[lev].get(),
                                       terrain_blanking_zface[lev].get(),
                                       ba2d[lev], geom[lev], solverChoice.if_building_edge_ncells);
    }
}

void
ERF::update_terrain_arrays (int lev)
{
    if (SolverChoice::mesh_type == MeshType::StretchedDz ||
        SolverChoice::mesh_type == MeshType::VariableDz) {
        // Every path that builds or rebuilds z_phys_nd (new level, regrid, restart) comes here
        validate_flat_top(lev, geom[lev], *z_phys_nd[lev]);
        make_J(geom[lev],*z_phys_nd[lev],*detJ_cc[lev]);
        make_areas(geom[lev],*z_phys_nd[lev],*ax[lev],*ay[lev],*az[lev]);
        make_zcc(geom[lev],*z_phys_nd[lev],*z_phys_cc[lev]);
        if (metrics_from_finest(lev)) {
            make_metrics_from_finest(lev);
        }
    } else { // MeshType::ConstantDz
        if (SolverChoice::terrain_type == TerrainType::EB) {
            const auto& ebfact = *eb[lev]->get_const_factory();
            const MultiFab& volfrac = ebfact.getVolFrac();
            detJ_cc[lev] = std::make_unique<MultiFab>(volfrac, amrex::make_alias, 0, volfrac.nComp());
        }
    }
    update_zsfc_nd(lev);
}

/**
 * Whether the volumes (detJ_cc) and the x- and y-face areas (ax, ay) of level lev are built by
 * averaging the mesh of the finest level the run allows, rather than from lev's own nodes.
 * That needs a terrain surface that can be evaluated at the finest resolution everywhere, which
 * the problem's terrain (a function or a terrain file) is, and a fine mesh that depends only on
 * its columns, which is the case for erf.terrain_smoothing = 0 (BTF) only.
 *
 * @param[in] lev level of refinement
 */
bool
ERF::metrics_from_finest (int lev)
{
    if (lev >= max_level) { return false; }
    if (solverChoice.terrain_type != TerrainType::StaticFittedMesh) { return false; }
    if (SolverChoice::mesh_type != MeshType::VariableDz) { return false; }
    if (solverChoice.init_type == InitType::WRFInput ||
        solverChoice.init_type == InitType::Metgrid) { return false; }
    if (!prob->terrain_is_specified()) { return false; }

    // With STF or Sullivan TF a fine level is built from the coarse mesh, either interpolated
    // (which already averages to the coarse metrics) or transformed with a correction that
    // decays over the height of the fine grids, so that it depends on where they are
    ParmParse pp("erf");
    int terrain_smoothing = 0;
    pp.query("terrain_smoothing", terrain_smoothing);
    if (terrain_smoothing != 0) { return false; }

    return true;
}

/**
 * Overwrite detJ_cc[lev], ax[lev] and ay[lev] with the average of the metrics of the mesh at
 * max_level resolution over lev's boxes.  That mesh is built one level at a time with
 * build_zphys_nd, starting from z_phys_nd[lev], exactly as the finer levels themselves are
 * built, so:
 *   - a finer level that exists averages to these metrics bit for bit, which makes the volumes
 *     and the coarse/fine face areas consistent, and
 *   - these metrics depend only on lev's own nodes, not on where the finer levels are, so a
 *     regrid does not change the volume of any cell of lev.
 * The averages are taken one level at a time for the first of these.
 *
 * z_phys_nd, z_phys_cc and az (always one) are not changed: the base state and the vertical
 * metric terms keep using lev's own nodes.
 *
 * Only the valid region is averaged; ghost cells shared with another box or a periodic image
 * get the averages through FillBoundary, while the others (outside the domain, and on a level
 * above 0, beyond the level's coarse/fine boundary) keep the values from lev's own nodes.
 *
 * @param[in] lev level of refinement, below max_level
 */
void
ERF::make_metrics_from_finest (int lev)
{
    AMREX_ALWAYS_ASSERT(lev < max_level);

    const BoxArray& ba            = detJ_cc[lev]->boxArray();
    const DistributionMapping& dm = detJ_cc[lev]->DistributionMap();
    const Real time               = t_new[lev];

    //
    // Build the nodes of each finer level over lev's boxes, each from the one below it
    //
    std::unique_ptr<MultiFab> znd_crse;
    const MultiFab* crse_znd = z_phys_nd[lev].get();
    IntVect rr_total(1);
    for (int l = lev+1; l <= max_level; ++l) {
        rr_total *= refRatio(l-1);
        auto znd_fine = std::make_unique<MultiFab>(convert(amrex::refine(ba, rr_total), IntVect(1)),
                                                   dm, 1, z_phys_nd[lev]->nGrowVect());
        build_zphys_nd(l, crse_znd, *znd_fine, time);
        znd_fine->FillBoundary(geom[l].periodicity());
        znd_crse = std::move(znd_fine);
        crse_znd = znd_crse.get();
    }

    //
    // The metrics at max_level ...
    //
    const BoxArray ba_f = amrex::refine(ba, rr_total);
    auto J_f  = std::make_unique<MultiFab>(ba_f, dm, 1, detJ_cc[lev]->nGrowVect());
    auto ax_f = std::make_unique<MultiFab>(convert(ba_f, IntVect(1,0,0)), dm, 1, ax[lev]->nGrowVect());
    auto ay_f = std::make_unique<MultiFab>(convert(ba_f, IntVect(0,1,0)), dm, 1, ay[lev]->nGrowVect());
    MultiFab az_f(convert(ba_f, IntVect(0,0,1)), dm, 1, az[lev]->nGrowVect());
    make_J(geom[max_level], *znd_crse, *J_f);
    make_areas(geom[max_level], *znd_crse, *ax_f, *ay_f, az_f);
    znd_crse.reset();

    //
    // ... averaged down one level at a time to lev
    //
    for (int l = max_level; l > lev; --l) {
        const IntVect& rr = refRatio(l-1);
        rr_total /= rr;
        std::unique_ptr<MultiFab> J_c, ax_c, ay_c;
        MultiFab* J_dst  = detJ_cc[lev].get();
        MultiFab* ax_dst = ax[lev].get();
        MultiFab* ay_dst = ay[lev].get();
        if (l-1 > lev) {
            const BoxArray ba_c = amrex::refine(ba, rr_total);
            J_c  = std::make_unique<MultiFab>(ba_c, dm, 1, J_f->nGrowVect());
            ax_c = std::make_unique<MultiFab>(convert(ba_c, IntVect(1,0,0)), dm, 1, ax_f->nGrowVect());
            ay_c = std::make_unique<MultiFab>(convert(ba_c, IntVect(0,1,0)), dm, 1, ay_f->nGrowVect());
            J_dst = J_c.get(); ax_dst = ax_c.get(); ay_dst = ay_c.get();
        }
        average_down      (*J_f , *J_dst , 0, 1, rr);
        average_down_faces(*ax_f, *ax_dst, rr);
        average_down_faces(*ay_f, *ay_dst, rr);
        if (l-1 > lev) {
            J_f = std::move(J_c); ax_f = std::move(ax_c); ay_f = std::move(ay_c);
        }
    }

    detJ_cc[lev]->FillBoundary(geom[lev].periodicity());
    ax[lev]->FillBoundary(geom[lev].periodicity());
    ay[lev]->FillBoundary(geom[lev].periodicity());
}

/**
 * (Re)build z_sfc_nd[lev], the height of the bottom of the domain at each node, from
 * z_phys_nd[lev]. A box that does not reach the bottom interpolates it from the coarser
 * level, so z_sfc_nd[lev-1] must be current when this is called for lev > 0.
 *
 * @param[in] lev level of refinement
 */
void
ERF::update_zsfc_nd (int lev)
{
    BoxArray ba2d_nd(ba2d[lev]);
    ba2d_nd.surroundingNodes(0); ba2d_nd.surroundingNodes(1);
    // As many ghost cells in x and y as z_phys_nd, since the PBL schemes work on grown boxes
    const IntVect ng(z_phys_nd[lev]->nGrowVect()[0], z_phys_nd[lev]->nGrowVect()[1], 0);
    if (!z_sfc_nd[lev] || z_sfc_nd[lev]->boxArray() != ba2d_nd ||
        z_sfc_nd[lev]->DistributionMap() != dmap[lev] || z_sfc_nd[lev]->nGrowVect() != ng) {
        z_sfc_nd[lev] = std::make_unique<MultiFab>(ba2d_nd, dmap[lev], 1, ng);
    }
    if (lev > 0) {
        make_zsfc_nd(geom[lev], *z_phys_nd[lev], *z_sfc_nd[lev], z_sfc_nd[lev-1].get(), ref_ratio[lev-1]);
    } else {
        make_zsfc_nd(geom[lev], *z_phys_nd[lev], *z_sfc_nd[lev]);
    }
}

void
ERF::initialize_integrator (int lev, MultiFab& cons_mf, MultiFab& vel_mf)
{
    const BoxArray& ba(cons_mf.boxArray());
    const DistributionMapping& dm(cons_mf.DistributionMap());

    int ncomp_cons = cons_mf.nComp();

    // Initialize the integrator memory
    Vector<MultiFab> int_state; // integration state data structure example
    int_state.push_back(MultiFab(cons_mf, make_alias, 0, ncomp_cons));         // cons
    int_state.push_back(MultiFab(convert(ba,IntVect(1,0,0)), dm, 1, vel_mf.nGrow())); // xmom
    int_state.push_back(MultiFab(convert(ba,IntVect(0,1,0)), dm, 1, vel_mf.nGrow())); // ymom
    int_state.push_back(MultiFab(convert(ba,IntVect(0,0,1)), dm, 1, vel_mf.nGrow())); // zmom

    mri_integrator_mem[lev] = std::make_unique<MRISplitIntegrator<Vector<MultiFab> > >(int_state);
    mri_integrator_mem[lev]->setNoSubstepping((solverChoice.timestepping_type[lev] != TimesteppingType::RK3_ImplicitSubstep));
    mri_integrator_mem[lev]->setAnelastic(solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible);
    mri_integrator_mem[lev]->setTimesteppingType(solverChoice.timestepping_type[lev]);
    mri_integrator_mem[lev]->setNcompCons(ncomp_cons);
    mri_integrator_mem[lev]->setForceFirstStageSingleSubstep(solverChoice.force_stage1_single_substep);
}

void
ERF::make_physbcs (int lev)
{
    if (SolverChoice::mesh_type == MeshType::VariableDz) {
        AMREX_ALWAYS_ASSERT(z_phys_nd[lev] != nullptr);
    }

    // Real (wrfbdy/metgrid) boundary data only exists at level 0 -- there is no machinery
    //    to interpolate it onto a refined level.  At lev > 0 we must therefore fall back on
    //    the boundary condition types specified in the inputs file, so that the lateral
    //    ghost cells outside the domain get filled if a fine grid abuts a domain boundary.
    bool l_use_real_bcs = (solverChoice.use_real_bcs && (lev == 0));

    physbcs_cons[lev] = std::make_unique<ERFPhysBCFunct_cons> (lev, geom[lev], domain_bcs_type, domain_bcs_type_d,
                                                               m_bc_extdir_vals, m_bc_neumann_vals,
                                                               solverChoice.terrain_type, mapfac[lev],
                                                               z_phys_nd[lev], l_use_real_bcs, th_bc_data[lev].data(),
                                                               m_th_file_face);
    physbcs_u[lev]    = std::make_unique<ERFPhysBCFunct_u> (lev, geom[lev], domain_bcs_type, domain_bcs_type_d,
                                                            m_bc_extdir_vals, m_bc_neumann_vals,
                                                            solverChoice.terrain_type, mapfac[lev],
                                                            z_phys_nd[lev], l_use_real_bcs, xvel_bc_data[lev].data());
    physbcs_v[lev]    = std::make_unique<ERFPhysBCFunct_v> (lev, geom[lev], domain_bcs_type, domain_bcs_type_d,
                                                            m_bc_extdir_vals, m_bc_neumann_vals,
                                                            solverChoice.terrain_type, mapfac[lev],
                                                            z_phys_nd[lev], l_use_real_bcs, yvel_bc_data[lev].data());
    physbcs_w[lev]    = std::make_unique<ERFPhysBCFunct_w> (lev, geom[lev], domain_bcs_type, domain_bcs_type_d,
                                                            m_bc_extdir_vals, m_bc_neumann_vals,
                                                            solverChoice.terrain_type, mapfac[lev], z_phys_nd[lev],
                                                            l_use_real_bcs, zvel_bc_data[lev].data());
    // the terrain-following inflow profiles of the lateral faces (xlo.inflow_profile)
    physbcs_cons[lev]->set_inflow_profiles(&m_inflow_profiles);
    // the base state the state outside the foextrap and open lateral faces is extrapolated from:
    //    on a moving mesh the one the stages advance with the mesh (base_state_new, equal to
    //    base_state at the start of each step), so that the fill at the start of a stage uses the
    //    base state of the mesh the stage starts on, as the dycore does
    physbcs_cons[lev]->set_base_state((solverChoice.terrain_type == TerrainType::MovingFittedMesh)
                                      ? &base_state_new[lev] : &base_state[lev]);
    // the lateral inflow faces of a pseudo-incompressible level that give a primitive theta
    //    (<face>.theta, or a theta dirichlet_file read as primitive): see set_pi_inflow_faces
    {
        GpuArray<int,AMREX_SPACEDIM*2>  pi_face{};
        GpuArray<Real,AMREX_SPACEDIM*2> pi_theta{};
        if (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible) {
            for (OrientationIter oit; oit; ++oit) {
                const Orientation ori = oit();
                pi_face[ori] = pi_theta_inflow_face(ori);
                if (pi_face[ori] == 0) { continue; }
                pi_theta[ori] = m_bc_extdir_vals[BCVars::RhoTheta_bc_comp][ori];
                if (m_th_file_face[ori] != 2 && !(pi_theta[ori] > Real(0.0))) {
                    Abort("The inflow theta of a pseudo-incompressible face must be positive");
                }
            }
        }
        physbcs_cons[lev]->set_pi_inflow_faces(pi_face, pi_theta);
    }
    physbcs_u[lev]->set_inflow_profiles(&m_inflow_profiles);
    physbcs_v[lev]->set_inflow_profiles(&m_inflow_profiles);
    const bool moving_mesh = (solverChoice.terrain_type == TerrainType::MovingFittedMesh);
    auto make_base_bcs = [&] (std::unique_ptr<MultiFab>& z_nd) {
        return std::make_unique<ERFPhysBCFunct_base> (lev, geom[lev], domain_bcs_type, domain_bcs_type_d, z_nd,
                                                      moving_mesh,
                                                      (solverChoice.mesh_type != MeshType::ConstantDz),
                                                      solverChoice.rdOcp, solverChoice.gravity);
    };
    physbcs_base[lev] = make_base_bcs(z_phys_nd[lev]);
    // The base state a moving mesh advances is on the mesh at the end of the stage
    physbcs_base_new[lev] = (moving_mesh) ? make_base_bcs(z_phys_nd_new[lev]) : nullptr;
}

/**
 * Warn where a lateral coarse/fine boundary of level lev crosses the immersed surface so that the
 * two levels describe it differently (erf.if_cf_mismatch_warning): the surface on a coarse cell's
 * mid-plane leaves the coarse cell half solid over fine cells that are all solid and all fluid,
 * and the two levels then see different walls along the coarse/fine faces. Counts the coarse
 * cells along those faces whose fine solid fractions spread by at least the threshold (0 turns
 * the check off). Called once the level's blanking exists.
 *
 * @param lev Level index (nothing to check on level 0)
 */
void
ERF::check_if_cf_mismatch (int lev)
{
    const Real warn = solverChoice.if_cf_mismatch_warning;
    if (lev < 1 || !(warn > zero) || !terrain_blanking[lev]) { return; }
    const auto [nflagged, worst] = if_cf_surface_mismatch(*terrain_blanking[lev], grids[lev],
                                                          grids[lev-1], dmap[lev-1], geom[lev-1],
                                                          refRatio(lev-1), warn);
    if (nflagged > 0) {
        amrex::Print() << "WARNING: immersed forcing, level " << lev << ": " << nflagged
                       << " coarse cells along the lateral coarse/fine faces hold fine cells whose solid "
                       << "fractions spread by " << warn << " or more (largest spread " << worst
                       << "); the levels describe the surface differently there, and the coarse/fine "
                       << "fill errors are largest there (erf.if_cf_mismatch_warning, 0 turns this off)."
                       << std::endl;
    }
}
