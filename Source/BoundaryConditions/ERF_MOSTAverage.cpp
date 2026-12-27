
#include <limits>
#include <utility>
#include "ERF_Constants.H"

#include "ERF_MOSTAverage.H"
#include "ERF_TileNoZ.H"
#include "ERF_LengthScaleCellSize.H"

using namespace amrex;

namespace {

// The average fields are collapsed in the wall-normal direction. Preserve
// periodic communication in the tangential directions while leaving the
// selected wall plane non-periodic.
Periodicity
tangential_periodicity (const Geometry& geom, const int dir)
{
    IntVect period = geom.periodicity().intVect();
    period[dir] = 0;
    return Periodicity(period);
}

} // namespace

/**
 * Constructor for MOSTAverage class.
 *
 * @param[in] geom Container for geometric information at each level
 * @param[in] has_zphys Whether physical height data is available
 * @param[in] a_pp_prefix ParmParse prefix for MOST inputs
 * @param[in] mesh_type Mesh type for the simulation
 * @param[in] terrain_type Terrain type for the simulation
 * @param[in] zlevels_stag Nominal staggered z levels at each level
 * @param[in] eb_vec Embedded-boundary data at each level
 */
MOSTAverage::MOSTAverage (Orientation face,
                          Vector<Geometry> geom,
                          const bool& has_zphys,
                          std::string a_pp_prefix,
                          const MeshType& mesh_type,
                          const TerrainType& terrain_type,
                          const Vector<Vector<Real>>& zlevels_stag,
                          const Vector<const eb_*>& eb_vec)
  : m_face(face),
    m_geom(std::move(geom)),
    m_pp_prefix(a_pp_prefix),
    m_mesh_type(mesh_type),
    m_terrain_type(terrain_type),
    m_zlevels_stag(zlevels_stag),
    m_eb_vec(eb_vec)
{
    // Get basic info
    //--------------------------------------------------------
    // If using multiple faces, this prefix contains the face name (.xlo, .ylo, etc)
    ParmParse pp(m_pp_prefix);
    pp.queryAdd("most.radius",m_radius);
    pp.queryAdd("most.time_average",m_t_avg);
    pp.queryAdd("most.terrain_rotate",m_rotate);
    pp.queryAdd("most.use_interpolation",m_interp);
    pp.queryAdd("most.use_normal_vector",m_norm_vec);

    // m_time_window is normalized by the time-step "dt"
    pp.queryAdd("most.time_window", m_time_window);

    // Corrections to the mean surface velocity
    pp.queryAdd("most.include_subgrid_vel", include_subgrid_vel);

    // Probe with a negative sentinel rather than testing the queryAdd return value:
    // the return value only reports "did this key exist before this call", which is
    // the same as "did the user set it" only on the first parse of the key.  0 is a
    // legal policy (plane average), so the natural default cannot double as a sentinel.
    m_policy = -1;
    pp.queryAdd("most.average_policy",m_policy);
    const bool specified_policy = (m_policy >= 0);
    if (!specified_policy) { m_policy = 0; }
    if ((m_mesh_type == MeshType::VariableDz) && (m_policy == 0)) {
        if (specified_policy) {
            if (m_face.coordDir() != 2) {
                Warning("MOST lateral planar averaging requested with variable dz; "
                        "the x/y-wall average is cell-count weighted rather than "
                        "physically area-weighted in the stretched vertical direction.");
            } else {
                Warning("MOST planar averaging requested with variable dz -- proceed with caution");
            }
        } else {
            Print() << "Note: Switching to local averaging for MOST with defaults"
                    << std::endl;
            m_policy = 1;
            m_norm_vec = true;
            m_interp = true;
        }
    }

    if ((m_terrain_type == TerrainType::EB) && (m_policy == 0)) {
        m_policy = 2;
    }

    // With more than one level only the local average is well posed: a plane
    // average taken over a fine patch does not span the domain, so the surface
    // layer would see a different mean on either side of the level boundary.
    // NOTE: This is the number of levels allowed (amr.max_level + 1) and not the
    //       number currently in use, since the policy cannot change once the
    //       averages (and the state of their time filter) have been built.
    const int nlev = static_cast<int>(m_geom.size());
    if ((nlev > 1) && (m_policy != 1)) {
        if (m_terrain_type == TerrainType::EB) {
            Warning("MOST EB averaging requested with amr.max_level > 0 -- proceed with caution");
        } else {
            Print() << "Note: amr.max_level > 0 -- switching MOST to local averaging"
                    << " (erf.most.average_policy = 1) since a plane average over a"
                    << " fine patch does not span the domain" << std::endl;
            m_policy = 1;
        }
    }

    // For SYCL
    amrex::ignore_unused(has_zphys);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_radius<=2, "Radius must be less than nGhost=3!");
    if (m_interp) AMREX_ALWAYS_ASSERT_WITH_MESSAGE(has_zphys, "Interpolation only implemented with terrain!");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !(m_face.coordDir() != 2 && m_interp),
        "MOST interpolation is only supported on z faces.");
    if (m_rotate) AMREX_ALWAYS_ASSERT_WITH_MESSAGE(has_zphys, "Stress rotations are only valid with terrain!");
    if (m_norm_vec) AMREX_ALWAYS_ASSERT_WITH_MESSAGE(has_zphys, "Normal vector is only valid with terrain!");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !(m_face.coordDir() != 2 && m_norm_vec),
        "MOST normal-vector terrain handling is only supported on z faces.");
    if (m_interp || m_norm_vec) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_face.coordDir() == 2 && m_face.isLow(),
            "MOST terrain interpolation and normal-vector handling are supported only on the z-low face.");
    }

    // Set up fields and 2D MF/iMFs for averages
    //--------------------------------------------------------
    m_maxlev = static_cast<int>(m_geom.size());

    m_fields.resize(m_maxlev);
    m_rot_fields.resize(m_maxlev);
    m_averages.resize(m_maxlev);
    m_sample_mode.resize(m_maxlev, SampleMode::none);
    m_sample_from_plane.resize(m_maxlev, 0);
    m_samples.resize(m_maxlev);
    m_z_phys_nd.resize(m_maxlev);
    m_mapfac.resize(m_maxlev);
    m_zref.resize(m_maxlev);

    m_k_in.resize(m_maxlev);

    m_x_pos.resize(m_maxlev);
    m_y_pos.resize(m_maxlev);
    m_z_pos.resize(m_maxlev);

    m_i_indx.resize(m_maxlev);
    m_j_indx.resize(m_maxlev);
    m_k_indx.resize(m_maxlev);

    m_planar_bndry.resize(m_maxlev);

    m_Vsg.resize(m_maxlev, zero);
}

/**
 * Make MOSTAverage data structures at one level.
 *
 * @param[in] lev Current level
 * @param[in] vars_old State data used by the average calculator
 * @param[in] Theta_prim Primitive theta component at this level
 * @param[in] Qv_prim Primitive water-vapor component at this level
 * @param[in] Qr_prim Primitive rain-water component at this level
 * @param[in] z_phys_nd Nodal physical height at this level
 */
void
MOSTAverage::make_MOSTAverage_at_level (const int& lev,
                                        const Vector<MultiFab*>& vars_old,
                                        std::unique_ptr<MultiFab>& Theta_prim,
                                        std::unique_ptr<MultiFab>& Qv_prim,
                                        std::unique_ptr<MultiFab>& Qr_prim,
                                        std::unique_ptr<MultiFab>& z_phys_nd,
                                        const Vector<std::unique_ptr<MultiFab>>* mapfac)
{
    m_fields[lev].resize(m_nvar);
    m_rot_fields[lev].resize(m_nvar-1);
    m_averages[lev].resize(m_navg);
    m_z_phys_nd[lev] = z_phys_nd.get();

    // Map factors (empty means m = 1)
    m_mapfac[lev].clear();
    if (mapfac) {
        m_mapfac[lev].resize(mapfac->size());
        for (int i = 0; i < static_cast<int>(mapfac->size()); ++i) {
            m_mapfac[lev][i] = (*mapfac)[i].get();
        }
    }

    bool use_terrain_fitted_coords = ( (m_terrain_type == TerrainType::StaticFittedMesh) ||
                                       (m_terrain_type == TerrainType::MovingFittedMesh) );

    const int dir = m_face.coordDir();

    bool use_eb = (m_terrain_type == TerrainType::EB);

    { // Nodal in x
        auto& mf = *vars_old[Vars::xvel];
        // Create a 2D ba, dm, & ghost cells
        int sm_index;
        const BoxArray& ba = mf.boxArray();
        const Box dom_bx = convert(m_geom[lev].Domain(), ba.ixType());
        if (m_face.isLow()) {
            sm_index = dom_bx.smallEnd(dir);
        } else {
            sm_index = dom_bx.bigEnd(dir);
        }

        BoxList bl2d = ba.boxList();
        for (auto& b : bl2d) { b.setRange(dir, sm_index); }
        BoxArray ba2d(std::move(bl2d));
        const DistributionMapping& dm = mf.DistributionMap();
        const int ncomp = 1;
        IntVect ng = mf.nGrowVect();
        ng[dir] = 0;

        m_fields[lev][0] = vars_old[Vars::xvel];
        m_averages[lev][0] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
        m_averages[lev][0]->setVal(bogus_large_value);
        if (m_rotate) {
            m_rot_fields[lev][0] = std::make_unique<MultiFab>(ba,dm,ncomp,ng);
            MultiFab::Copy(*m_rot_fields[lev][0],mf,0,0,1,ng);
        } else {
            m_rot_fields[lev][0] = nullptr;
        }
    }
    { // Nodal in y
        auto& mf  = *vars_old[Vars::yvel];
        // Create a 2D ba, dm, & ghost cells
        int sm_index;
        const BoxArray& ba = mf.boxArray();
        const Box dom_bx = convert(m_geom[lev].Domain(), ba.ixType());

        if (m_face.isLow()) {
            sm_index = dom_bx.smallEnd(dir);
        } else {
            sm_index = dom_bx.bigEnd(dir);
        }

        BoxList bl2d = ba.boxList();
        for (auto& b : bl2d) { b.setRange(dir, sm_index); }
        BoxArray ba2d(std::move(bl2d));
        const DistributionMapping& dm = mf.DistributionMap();
        const int ncomp = 1;
        IntVect ng = mf.nGrowVect();
        ng[dir] = 0;

        m_fields[lev][1] = vars_old[Vars::yvel];
        m_averages[lev][1] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
        m_averages[lev][1]->setVal(bogus_large_value);
        if (m_rotate) {
            m_rot_fields[lev][1] = std::make_unique<MultiFab>(ba,dm,ncomp,ng);
            MultiFab::Copy(*m_rot_fields[lev][1],mf,0,0,1,ng);
        } else {
            m_rot_fields[lev][1] = nullptr;
        }
    }
    { // Nodal in z
        auto& mf  = *vars_old[Vars::zvel];
        // Create a 2D ba, dm, & ghost cells
        int sm_index;
        const BoxArray& ba = mf.boxArray();
        const Box dom_bx = convert(m_geom[lev].Domain(), ba.ixType());

        if (m_face.isLow()) {
            sm_index = dom_bx.smallEnd(dir);
        } else {
            sm_index = dom_bx.bigEnd(dir);
        }

        BoxList bl2d = ba.boxList();
        for (auto& b : bl2d) b.setRange(dir, sm_index);
        BoxArray ba2d(std::move(bl2d));
        const DistributionMapping& dm = mf.DistributionMap();
        const int ncomp = 1;
        IntVect ng = mf.nGrowVect();
        ng[dir] = 0;

        m_fields[lev][2] = vars_old[Vars::zvel];
        m_averages[lev][2] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
        m_averages[lev][2]->setVal(1.E34);
    }
    { // CC vars
        auto& mf  = *Theta_prim;
        // Create a 2D ba, dm, & ghost cells
        int sm_index;
        if (m_face.isLow()) {
            sm_index = m_geom[lev].Domain().smallEnd(dir);
        } else {
            sm_index = m_geom[lev].Domain().bigEnd(dir);
        }

        const BoxArray& ba = mf.boxArray();
        BoxList bl2d = ba.boxList();
        for (auto& b : bl2d) { b.setRange(dir, sm_index); }
        BoxArray ba2d(std::move(bl2d));
        const DistributionMapping& dm = mf.DistributionMap();
        const int ncomp  = 1;
        const int incomp = 1;
        IntVect ng = mf.nGrowVect();
        ng[dir] = 0;

        // Get field pointers
        m_fields[lev][3] = Theta_prim.get();
        m_fields[lev][4] = Qv_prim.get();
        m_fields[lev][5] = Qr_prim.get();

        if (!use_eb) {
            const int surface_index = m_face.isLow()
                ? m_geom[lev].Domain().smallEnd(dir)
                : m_geom[lev].Domain().bigEnd(dir);
            m_planar_bndry[lev].define(ba, ba2d, dm, surface_index, m_face.isLow(), dir);
        }

        // Initialize remaining multifabs
        for (int iavg(3); iavg < m_navg; ++iavg) {
            m_averages[lev][iavg] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
            m_averages[lev][iavg]->setVal(bogus_large_value);
        }

        // Default to dry
        m_averages[lev][4]->setVal(0.0); // Qv

        if (m_rotate) {
            m_rot_fields[lev][3] = std::make_unique<MultiFab>(ba,dm,ncomp,ng);
            m_rot_fields[lev][4] = std::make_unique<MultiFab>(ba,dm,ncomp,ng);
            MultiFab::Copy(*m_rot_fields[lev][3],*Theta_prim,0,0,1,ng);
            if (Qv_prim) MultiFab::Copy(*m_rot_fields[lev][4],*Qv_prim,0,0,1,ng);
        } else {
            m_rot_fields[lev][3] = nullptr;
            m_rot_fields[lev][4] = nullptr;
        }

        // Filled by the lookup routine below; the sentinel marks a column it missed
        m_zref[lev] = std::make_unique<MultiFab>(ba2d,dm,1,ng);
        m_zref[lev]->setVal(zref_sentinel);

        if (use_terrain_fitted_coords && m_norm_vec && m_interp) {
            m_x_pos[lev] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
            m_y_pos[lev] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
            m_z_pos[lev] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
        } else if (use_terrain_fitted_coords && m_interp) {
            m_x_pos[lev] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
            m_y_pos[lev] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
            m_z_pos[lev] = std::make_unique<MultiFab>(ba2d,dm,ncomp,ng);
        } else if (use_terrain_fitted_coords && m_norm_vec) {
            m_i_indx[lev] = std::make_unique<iMultiFab>(ba2d,dm,incomp,ng);
            m_j_indx[lev] = std::make_unique<iMultiFab>(ba2d,dm,incomp,ng);
            m_k_indx[lev] = std::make_unique<iMultiFab>(ba2d,dm,incomp,ng);
        } else {
            if (!use_eb) {
                m_k_indx[lev] = std::make_unique<iMultiFab>(ba2d,dm,incomp,ng);
            }
        }
    }

    // Setup auxiliary data for spatial configuration & policy
    //--------------------------------------------------------
    if (use_terrain_fitted_coords && m_norm_vec && m_interp) { // Terrain w/ norm & w/ interpolation
        set_norm_positions_T(lev);
    } else if (use_terrain_fitted_coords && m_interp) {        // Terrain w/ interpolation
        set_z_positions_T(lev);
    } else if (use_terrain_fitted_coords && m_norm_vec) {      // Terrain w/ norm & w/o interpolation
        set_norm_indices_T(lev);
    } else if (use_terrain_fitted_coords) {                    // Terrain
        set_k_indices_T(lev);
    } else if (use_eb) {                                       // EB
        set_z_positions_EB(lev);
    } else {                                                   // No Terrain
        set_k_indices_N(lev);
    }

    // Check once that the direct lateral regional path can read the reference
    // stencil from every face-owned FAB; distributed staging can replace this
    // guard in the future.
    validate_lateral_reference_stencil(lev);
    validate_vertical_reference_extent(lev);
    // Report the reference height the surface layer will use at this level
    {
        const Real zref_min = m_zref[lev]->min(0);
        const Real zref_max = m_zref[lev]->max(0);
        Print() << "MOST reference height at level " << lev << ": " << zref_min;
        if (zref_max > zref_min) { Print() << " to " << zref_max; }
        Print() << std::endl;
    }

    // The instantaneous values at the reference point (get_reference_sample()). Without
    // erf.most.zref or erf.most.k_arr_in the reference is the wall-adjacent cell, which the
    // surface layer reads directly; so it is when the requested reference falls in that
    // cell and nothing is interpolated or displaced along the surface normal. The EB policy
    // keeps its own reference and is not sampled.
    {
        ParmParse pp(m_pp_prefix);
        Real zref_probe = zref_sentinel;
        pp.queryAdd("most.zref", zref_probe);
        const bool user_ref = (zref_probe > Real(0)) || pp.contains("most.k_arr_in");
        bool at_wall_cell = true;
        if (user_ref && !use_eb) {
            if (m_interp || m_norm_vec) {
                at_wall_cell = false;
            } else {
                const int wall_index = m_face.isLow() ? m_geom[lev].Domain().smallEnd(dir)
                                                      : m_geom[lev].Domain().bigEnd(dir);
                at_wall_cell = (m_k_indx[lev]->min(0) == wall_index &&
                                m_k_indx[lev]->max(0) == wall_index);
            }
        }
        m_samples[lev].clear();
        m_sample_from_plane[lev] = 0;
        if (at_wall_cell) {
            m_sample_mode[lev] = SampleMode::none;
        } else if (m_policy == 1 && m_radius == 0 && !m_t_avg) {
            m_sample_mode[lev] = SampleMode::averages;
        } else {
            m_sample_mode[lev] = SampleMode::own;
            m_samples[lev].resize(5);
            for (int comp(0); comp < 5; ++comp) {
                const MultiFab& avg = *m_averages[lev][comp];
                m_samples[lev][comp] = std::make_unique<MultiFab>(avg.boxArray(), avg.DistributionMap(),
                                                                   1, avg.nGrowVect());
                // Dry by default, as the averages
                m_samples[lev][comp]->setVal((comp == 4) ? zero : bogus_large_value);
            }
            // The plane average accepts a reference in an upper box of a level split in z
            // (validate_vertical_reference_extent()); the samples are then copied from the
            // boxes that hold the reference plane (erf-model/ERF#5726)
            if (dir == 2 && m_face.isLow() && !m_interp && !m_norm_vec && !use_terrain_fitted_coords) {
                const int k_ref = m_k_indx[lev]->min(0);
                const int klo   = m_geom[lev].Domain().smallEnd(2);
                const BoxArray& ba = m_fields[lev][3]->boxArray();
                for (int n = 0; n < static_cast<int>(ba.size()); ++n) {
                    if (ba[n].smallEnd(2) == klo && ba[n].bigEnd(2) < k_ref) {
                        m_sample_from_plane[lev] = 1;
                    }
                }
            }
        }
    }

    // Setup normalization data for the chosen policy
    //--------------------------------------------------------
    switch(m_policy) {
    case 0: // Plane average
        set_plane_normalization(lev);
        break;
    case 1: // Local region/point
        set_region_normalization(lev);
        break;
    case 2: // EB
        set_eb_normalization(lev);
        break;
    default:
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(false, "Unknown policy for MOSTAverage!");
    }

    // Set up the exponential time filtering
    //--------------------------------------------------------
    if (m_t_avg) {
        // Exponential filter function
        m_fact_old = static_cast<amrex::Real>(std::exp(-1.0 / m_time_window));

        // Enforce discrete normalization: (mfn*val_new + mfo*val_old)
        m_fact_new = one - m_fact_old;

        // None of the averages are initialized
        m_t_init.resize(m_maxlev,0);

        // We have just (re)built the average containers at this level, so whatever
        // filter history this level held is gone: m_averages holds bogus_large_value
        // and set_plane_normalization has zeroed m_plane_average.  Note that resize
        // above does not touch existing entries, so this must be set explicitly or a
        // regrid would blend the bogus values into the filtered average.  On restart
        // ReadCheckpointFileSurfaceLayer restores the state and sets this back to 1.
        m_t_init[lev] = 0;
    }

    // Correction to the mean surface velocity at this level
    m_Vsg[lev] = zero;
    if (include_subgrid_vel) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dir == 2, "Subgrid velocity correction only for Z faces!");
        Print() << "Subgrid velocity scale correction at level : " << lev << ' ';
        // dx in place of a dy over one cell, and the reverse
        const auto dxArr = LengthScaleCellSize(m_geom[lev]);
        Real dx = std::sqrt(dxArr[0]*dxArr[1]);

        // The physical cell is dx/m_x by dy/m_y: use the mean of 1/(m_x m_y) over the level
        if (!m_mapfac[lev].empty()) {
            const MultiFab& mf_mx = *m_mapfac[lev][MapFacType::m_x];
            const MultiFab& mf_my = *m_mapfac[lev][MapFacType::m_y];
            Real inv_area_sum = ReduceSum(mf_mx, mf_my, 0,
                [=] AMREX_GPU_HOST_DEVICE (Box const& bx, Array4<Real const> const& mx,
                                                          Array4<Real const> const& my) -> Real
                {
                    Real r = zero;
                    amrex::Loop(bx, [=,&r] (int i, int j, int k) noexcept
                    {
                        r += one / (mx(i,j,k) * my(i,j,k));
                    });
                    return r;
                });
            ParallelDescriptor::ReduceRealSum(inv_area_sum);
            dx *= std::sqrt(inv_area_sum / static_cast<Real>(mf_mx.boxArray().numPts()));
        }
        if (dx > Real(5000.)) {
            m_Vsg[lev] = Real(0.32) * std::pow(dx/Real(5000.)-1, Real(0.33));
        }
        Print() << m_Vsg[lev] << std::endl;
    }
}


/**
 * Function to reset the pointers to field variables.
 *
 * @param[in] lev Current level
 * @param[in] vars_old Conserved variables at each level
 * @param[in] Theta_prim Primitive theta component at each level
 * @param[in] Qv_prim Primitive water-vapor component at each level
 * @param[in] Qr_prim Primitive rain-water component at each level
 */
void
MOSTAverage::update_field_ptrs (const int& lev,
                                Vector<Vector<MultiFab>>& vars_old,
                                Vector<std::unique_ptr<MultiFab>>& Theta_prim,
                                Vector<std::unique_ptr<MultiFab>>& Qv_prim,
                                Vector<std::unique_ptr<MultiFab>>& Qr_prim)
{
    m_fields[lev][0] = &vars_old[lev][Vars::xvel];
    m_fields[lev][1] = &vars_old[lev][Vars::yvel];
    m_fields[lev][2] = &vars_old[lev][Vars::zvel];
    m_fields[lev][3] = Theta_prim[lev].get();
    m_fields[lev][4] = Qv_prim[lev].get();
    m_fields[lev][5] = Qr_prim[lev].get();
}

/**
 * Function to return the number of ghost cells of the 2D data (averages,
 * indices and positions) that can be filled from the field data.
 *
 * With more than one level we must explicitly fill the ghost cells of the 2D
 * data: an isolated fine patch has no neighboring box for a FillBoundary to
 * communicate with, while the fields themselves do carry valid ghost data
 * (filled from the coarse level).  The 2D data are allocated with as many ghost
 * cells as the fields they are built from, but an average reads the fields over
 * radius cells in each direction and the tangential velocity magnitude (like
 * the interpolation stencil) reaches one cell beyond that.  So a ghost cell of
 * the 2D data can only be computed where the fields carry radius+1 ghost
 * cells past it.
 *
 * @param[in] lev    Current level
 * @param[in] radius Radius of the region read around each reference cell
 */
IntVect
MOSTAverage::get_ng_fill (const int& lev, int radius) const
{
    // The averages can hold no more than they were allocated with.  Keep a
    // separate limit for each direction: z is a tangential direction for
    // x/y faces, while x/y are tangential for a z face.
    IntVect ng_min = m_averages[lev][0]->nGrowVect();
    for (int iavg(0); iavg < m_navg; ++iavg) {
        const IntVect ng = m_averages[lev][iavg]->nGrowVect();
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            ng_min[idim] = min(ng_min[idim], ng[idim]);
        }
    }

    // The velocities carry one fewer ghost cell than the CC fields, so they
    // are what limits us in practice.  Apply the same per-direction limit.
    for (int imf(0); imf < m_nvar; ++imf) {
        if (!m_fields[lev][imf]) { continue; }
        const IntVect ng = m_fields[lev][imf]->nGrowVect();
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            ng_min[idim] = min(ng_min[idim], ng[idim]);
        }
    }

    IntVect ng_fill(0);
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (idim == m_face.coordDir()) { continue; }
        // A radius-r average reads r cells in either direction.  Staggered
        // velocity interpolation reaches one additional cell on the high
        // side, so that cell must also be available in the source field.
        ng_fill[idim] = max(0, ng_min[idim] - (radius + 1));
    }
    return ng_fill;
}

/**
 * Function to return the lateral bounds on the interpolation stencil in one box.
 *
 * @param[in] lev Current level
 * @param[in] mfi Iterator over the cell-centered fields
 */
MOSTAverage::InterpStencilBounds
MOSTAverage::interp_stencil_bounds (const int& lev, const MFIter& mfi) const
{
    InterpStencilBounds bounds;

    // Columns each average reads: its pbx in compute_region_averages plus the radius
    const IntVect ng_read = get_ng_fill(lev) + IntVect(m_radius,m_radius,0);
    const Box& vbx = m_fields[lev][3]->boxArray()[mfi.index()];

    for (int imf(0); imf < 5; ++imf) {
        if (!m_fields[lev][imf]) { continue; }
        // The averages read the rotated fields where they exist (not for W)
        const MultiFab* mf = (m_rotate && imf != 2 && m_rot_fields[lev][imf])
                           ? m_rot_fields[lev][imf].get() : m_fields[lev][imf];
        const IndexType ixt = m_fields[lev][imf]->ixType();
        bounds.reach[bounds.nfields] = amrex::grow(amrex::convert(vbx, ixt), ng_read);
        bounds.held [bounds.nfields] = mf->fabbox(mfi.index());
        ++bounds.nfields;
    }
    return bounds;
}

/**
 * Function to return the highest k at which the averages on the z-low face read the
 * horizontal velocities.
 *
 * It follows the reads of compute_plane_averages and compute_region_averages: the
 * columns of every box at the surface, over the faces of the U & V averages and the
 * ghost cells the averages fill (get_ng_fill). Without interpolation a column reads
 * its reference index plus the radius; with it, the upper of the two cells around
 * each sample point of its region, the highest of which is m_radius cells along the
 * normal. Without terrain the reference index is the same in every column.
 *
 * @param[in] lev Current level
 */
int
MOSTAverage::max_k_read (const int& lev) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_face.coordDir() == 2 && m_face.isLow(),
        "MOSTAverage::max_k_read is only defined on the z-low face.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_policy != 2, "MOSTAverage::max_k_read does not cover EB averages.");

    const int klo = m_geom[lev].Domain().smallEnd(2);
    const bool fitted_terrain =
        (m_terrain_type == TerrainType::StaticFittedMesh) ||
        (m_terrain_type == TerrainType::MovingFittedMesh);
    const bool use_spatial_indices = m_norm_vec || fitted_terrain;
    const int d_radius = m_radius;

    if (!m_interp && !use_spatial_indices) {
        return m_k_indx[lev]->max(0) + d_radius;
    }

    const IntVect ng_fill = get_ng_fill(lev);
    const auto plo   = m_geom[lev].ProbLoArray();
    const auto dx    = m_geom[lev].CellSizeArray();
    const auto dxInv = m_geom[lev].InvCellSizeArray();

    ReduceOps<ReduceOpMax> reduce_op;
    ReduceData<int> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(*m_fields[lev][3]); mfi.isValid(); ++mfi) {
        const Box& vbx = mfi.validbox();
        if (vbx.smallEnd(2) != klo) { continue; }

        Box bx = grow(convert(vbx, IntVect(1,1,0)), ng_fill);
        bx.makeSlab(2, klo);

        if (m_interp) {
            const auto z_phys_arr = m_z_phys_nd[lev]->const_array(mfi);
            const auto x_pos_arr  = m_x_pos[lev]->const_array(mfi);
            const auto y_pos_arr  = m_y_pos[lev]->const_array(mfi);
            const auto z_pos_arr  = m_z_pos[lev]->const_array(mfi);
            reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
            {
                const Real met_h_zeta = Compute_h_zeta_AtCellCenter(i,j,k,dxInv,z_phys_arr);
                int kmax = klo;
                for (int lj(-d_radius); lj <= d_radius; ++lj) {
                    for (int li(-d_radius); li <= d_radius; ++li) {
                        const Real zp = z_pos_arr(i+li,j+lj,k) + met_h_zeta*d_radius*dx[2];
                        Real ireal, jreal, zval;
                        if (find_interp_height_T(x_pos_arr(i+li,j+lj,k), y_pos_arr(i+li,j+lj,k), zp,
                                                 z_phys_arr, plo, dxInv, ireal, jreal, zval)) {
                            kmax = amrex::max(kmax, static_cast<int>(std::floor(zval)));
                        }
                    }
                }
                return {kmax};
            });
        } else {
            // The averages clamp the column to the reference-index box
            const auto k_arr = m_k_indx[lev]->const_array(mfi);
            const Box k_box  = m_k_indx[lev]->fabbox(mfi.index());
            reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
            {
                const int ki = amrex::max(k_box.smallEnd(0), amrex::min(k_box.bigEnd(0), i));
                const int kj = amrex::max(k_box.smallEnd(1), amrex::min(k_box.bigEnd(1), j));
                const int kk = amrex::max(k_box.smallEnd(2), amrex::min(k_box.bigEnd(2), k));
                return {k_arr(ki,kj,kk) + d_radius};
            });
        }
    }

    int kmax = amrex::max(klo, amrex::get<0>(reduce_data.value(reduce_op)));
    ParallelDescriptor::ReduceIntMax(kmax);
    return kmax;
}

/**
 * Function to set the rotated velocities.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_rotated_fields (const int& lev)
{
    // Peel back the level
    auto& fields     = m_fields[lev];
    auto& rot_fields = m_rot_fields[lev];
    auto  z_phys_nd  = m_z_phys_nd[lev];

    // Inverse grid size
    const auto dxInv = m_geom[lev].InvCellSizeArray();

    // Single MFIter over CC data
    int imf_cc = 3;

    // NOTE: The region average reads the rotated velocities out into the ghost
    //       region (see get_ng_fill) and a FillBoundary here would not help an
    //       isolated fine patch, so we rotate the ghost cells as well.  We stop
    //       one cell shy of the full ghost region since the rotation reaches one
    //       cell ahead in w (and one node ahead in z_phys).
    IntVect ngu = max(rot_fields[0]->nGrowVect() - IntVect(1,1,1), IntVect(0));
    IntVect ngv = max(rot_fields[1]->nGrowVect() - IntVect(1,1,1), IntVect(0));

    // Populate rotated U & V for terrain
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box ubx = mfi.tilebox(IntVect(1,0,0),ngu);
        Box vbx = mfi.tilebox(IntVect(0,1,0),ngv);

        const Array4<const Real>& z_phys_arr = z_phys_nd->const_array(mfi);

        // Map factors m_x at the x faces and m_y at the y faces (m = 1 if none)
        const bool has_mf = !m_mapfac[lev].empty();
        Array4<const Real> mf_ux, mf_vy;
        if (has_mf) {
            mf_ux = m_mapfac[lev][MapFacType::u_x]->const_array(mfi);
            mf_vy = m_mapfac[lev][MapFacType::v_y]->const_array(mfi);
        }

        const Array4<const Real>& u_arr = fields[0]->const_array(mfi);
        const Array4<const Real>& v_arr = fields[1]->const_array(mfi);
        const Array4<const Real>& w_arr = fields[2]->const_array(mfi);

        // Velocities cut above the planes the averages read (set_velocity_field_ptrs)
        //    are rotated only where they are held
        ubx.setBig(2, amrex::min(ubx.bigEnd(2), amrex::ubound(u_arr).z));
        vbx.setBig(2, amrex::min(vbx.bigEnd(2), amrex::ubound(v_arr).z));

        const Array4<Real>& u_rot_arr = rot_fields[0]->array(mfi);
        const Array4<Real>& v_rot_arr = rot_fields[1]->array(mfi);

        // U rotated magnitude
        ParallelFor(ubx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Elements of first tangent vector, with the physical slope m_x h_xi
            Real mfx = one;
            if (has_mf) {
                mfx = mf_ux(amrex::Clamp(i, mf_ux.begin[0], mf_ux.end[0]-1),
                            amrex::Clamp(j, mf_ux.begin[1], mf_ux.end[1]-1), 0);
            }
            Real slope_x     = mfx * Compute_h_xi_AtIface(i,j,k,dxInv,z_phys_arr);
            u_rot_arr(i,j,k) = (u_arr(i,j,k) + slope_x*w_arr(i,j,k))
                             / std::sqrt(slope_x*slope_x + one);
        });

        // V rotated magnitude
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Elements of second tangent vector, with the physical slope m_y h_eta
            Real mfy = one;
            if (has_mf) {
                mfy = mf_vy(amrex::Clamp(i, mf_vy.begin[0], mf_vy.end[0]-1),
                            amrex::Clamp(j, mf_vy.begin[1], mf_vy.end[1]-1), 0);
            }
            Real slope_y     = mfy * Compute_h_eta_AtJface(i,j,k,dxInv,z_phys_arr);
            v_rot_arr(i,j,k) = (v_arr(i,j,k) + slope_y*w_arr(i,j,k))
                             / std::sqrt(slope_y*slope_y + one);
        });
    }

    // Direct copy of other scalar variables
    MultiFab::Copy(*rot_fields[3],*fields[3],0,0,1,rot_fields[3]->nGrowVect());
    if (fields[4]) MultiFab::Copy(*rot_fields[4],*fields[4],0,0,1,rot_fields[4]->nGrowVect());
}

/**
 * Function to compute normalization for plane average.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_plane_normalization (const int& lev)
{
    // Cells per plane and temp avg storage
    m_ncell_plane.resize(m_maxlev);
    m_plane_average.resize(m_maxlev);

    // True domain not used for normalization
    Box domain = m_geom[lev].Domain();

    // NOTE: Level 0 spans the whole domain, but finer
    //       levels do not have such a restriction.
    //       For now, use the bounding box of the boxArray
    //       for normalization, consistent with avg routine.

    // Bounded box of CC data used for normalization
    Box bnd_bx = (m_fields[lev][3]->boxArray()).minimalBox();

    // NOTE: Bounding box must lie on the periodic boundaries
    //       in order to trip the is_per flag

    // Num components, plane avg, cells per plane
    Array<int,AMREX_SPACEDIM> is_per = {0,0,0};
    for (int idim(0); idim < AMREX_SPACEDIM; ++idim) {
        if ( m_geom[lev].isPeriodic(idim) &&
             bnd_bx.bigEnd(idim)==domain.bigEnd(idim) &&
             bnd_bx.smallEnd(idim)==domain.smallEnd(idim) ) { is_per[idim] = 1; }
    }

    m_ncell_plane[lev].resize(m_navg);
    m_plane_average[lev].resize(m_navg);
    for (int iavg(0); iavg < m_navg; ++iavg) {
        // Convert bnd_bx to current index type
        IndexType ixt = m_averages[lev][iavg]->boxArray().ixType();
        bnd_bx.convert(ixt);
        IntVect bnd_bx_lo(bnd_bx.loVect());
        IntVect bnd_bx_hi(bnd_bx.hiVect());

        m_plane_average[lev][iavg] = zero;

        m_ncell_plane[lev][iavg] = 1;
        for (int idim(0); idim < AMREX_SPACEDIM; ++idim) {
            if (idim != m_face.coordDir()) {
                if (ixt.nodeCentered(idim) && is_per[idim]) {
                    m_ncell_plane[lev][iavg] *= (bnd_bx_hi[idim] - bnd_bx_lo[idim]);
                } else {
                    m_ncell_plane[lev][iavg] *= (bnd_bx_hi[idim] - bnd_bx_lo[idim] + 1);
                }
            }
        } // idim
    } // iavg
}

/**
 * Function to compute normalization for average over EB.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_eb_normalization (const int& lev)
{
    AMREX_ALWAYS_ASSERT(m_eb_vec[lev] != nullptr);

    // Get EB data - need both cell-centered and face-centered flags
    const auto& cc_flags = m_eb_vec[lev]->get_const_factory()->getMultiEBCellFlagFab();

    // Get area fractions for different centerings
    auto cc_afrac = m_eb_vec[lev]->get_const_factory()->getAreaFrac();  // Cell-centered area fractions (Array of 3 MultiCutFab*)

    // Initialize storage
    m_total_bndry_area.resize(m_maxlev);
    m_total_bndry_area[lev].resize(m_navg, zero);
    m_plane_average.resize(m_maxlev);
    m_plane_average[lev].resize(m_navg, zero);

    // Compute total area for each field type based on its centering
    // iavg: 0=U(xface), 1=V(yface), 2=W(zface), 3=T(cc), 4=Qv(cc),
    //       5=Tv(cc), 6=Umag_XY(cc), 7=Umag_XZ(cc), 8=Umag_YZ(cc)

    // Get geometry for cell sizes
    auto const& dx_arr = m_geom[lev].CellSizeArray();
    Real dx = dx_arr[0];
    Real dy = dx_arr[1];
    Real dz = dx_arr[2];

    // GPU array to accumulate areas
    Gpu::DeviceVector<Real> area_vec(m_navg, zero);
    Real* area_device = area_vec.data();

    // All fields are now averaged on cell-centered grid
    // Compute total area once on cell-centered grid and use for all iavg
    Real total_area = zero;
    //
    // NOTE: deliberately not threaded.  The body is a pure reduction into the shared
    //       area_device entry, and on the host Gpu::deviceReduceSum is an unordered
    //       "#pragma omp atomic" add.  Threading it would make the cut-cell area -- which
    //       normalizes every EB surface-layer average -- depend on thread scheduling in the
    //       last bits.  See the same note in PlaneAverage::compute_averages.
    //
    //       It is not tiled either.  Tiles that split a box in x would add each of its rows
    //       in pieces, so the sums would change in their last bits with the tile size;
    //       whole boxes keep the order of an untiled run.
    //
    for (MFIter mfi(cc_flags); mfi.isValid(); ++mfi) {
        const auto& flag = cc_flags[mfi];

        // Skip boxes that are not singlevalued (MultiCutFab only has data for singlevalued boxes)
        if (flag.getType() != FabType::singlevalued) continue;

        Box bx = mfi.tilebox();
        auto const flag_arr = flag.const_array();
        auto const afrac_x = cc_afrac[0]->const_array(mfi);
        auto const afrac_y = cc_afrac[1]->const_array(mfi);
        auto const afrac_z = cc_afrac[2]->const_array(mfi);

        // Sum area only for cut cells using atomic reduction
        ParallelFor(Gpu::KernelInfo().setReduction(true), bx, [=]
        AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
        {
            Real area = zero;
            if (flag_arr(i,j,k).isSingleValued()) {
                // Compute area from face-centered area fractions
                Real axm = afrac_x(i  ,j  ,k  );
                Real axp = afrac_x(i+1,j  ,k  );
                Real aym = afrac_y(i  ,j  ,k  );
                Real ayp = afrac_y(i  ,j+1,k  );
                Real azm = afrac_z(i  ,j  ,k  );
                Real azp = afrac_z(i  ,j  ,k+1);

                Real adx = (axm - axp) * dy * dz;
                Real ady = (aym - ayp) * dx * dz;
                Real adz = (azm - azp) * dx * dy;

                area = std::sqrt(adx*adx + ady*ady + adz*adz);
            }
            // Every active thread must enter the block reduction, including
            // regular and covered cells, which contribute zero surface area.
            Gpu::deviceReduceSum(&area_device[0], area, handler);
        });
    }

    // Copy to host and sum across MPI ranks
    Gpu::copy(Gpu::deviceToHost, area_vec.begin(), area_vec.begin() + 1, &total_area);
    ParallelDescriptor::ReduceRealSum(&total_area, 1);

    // Set the same total area for all iavg
    for (int iavg = 0; iavg < m_navg; ++iavg) {
        m_total_bndry_area[lev][iavg] = total_area;
    }

    Print() << "EB surface area on cell-centerd grid at level " << lev << ": " << total_area << std::endl;
}

/**
 * Function to set K indices without terrain.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_k_indices_N (const int& lev)
{
    ParmParse pp(m_pp_prefix);
    // See zref_sentinel in ERF_MOSTAverage.H: probe with the sentinel and test the
    // value, since queryAdd's return value stops meaning "user specified" after the
    // first parse of the key and this routine runs once per level.
    Real zref_tmp = zref_sentinel;
    pp.queryAdd("most.zref",zref_tmp);
    bool read_z = (zref_tmp > Real(0));
    auto read_k = pp.queryarr("most.k_arr_in",m_k_in);
    // As in set_k_indices_T(): one of the two, not both (zref used to win without a word)
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(read_z && read_k),
                                     "Specify erf.most.zref or erf.most.k_arr_in for MOST, not both");
    // queryarr sizes m_k_in to the entries given, so a short list would be read past its end
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!read_k || lev < static_cast<int>(m_k_in.size()),
        "erf.most.k_arr_in needs one entry per level (amr.max_level + 1)");

    const int dir = m_face.coordDir();
    const bool is_lo_face = m_face.isLow();
    const bool zlo = (dir == 2 && is_lo_face);

    const bool stretched = (dir == 2 && m_mesh_type != MeshType::ConstantDz);
    if (stretched) {
        const int nz = m_geom[lev].Domain().length(2);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            lev < static_cast<int>(m_zlevels_stag.size()) &&
            static_cast<int>(m_zlevels_stag[lev].size()) == nz + 1,
            "MOSTAverage: z levels are needed for a stretched mesh without terrain!");
    }

    // Height above the wall of the default reference on zlo of a constant-dz mesh, kept
    // apart from the absolute z the input convention there uses, so that subtracting
    // prob_lo again cannot round it below the first cell center (negative when unset)
    Real zlo_default_height = -one;

    // Default behavior is to use the center of this level's own first cell, as on a
    // terrain-fitted mesh (set_k_indices_T()): on a refined level the reference is then
    // the wall-adjacent cell the fluxes read (erf-model/ERF#5707). The height in use is
    // reported per level by make_MOSTAverage_at_level().
    if (!read_z && !read_k) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_radius == 0,
            "erf.most.radius > 0 needs erf.most.zref placing the reference at least radius cells "
            "above the surface; without it the reference is the first cell");
        if (stretched) {
            const auto& zlevels = m_zlevels_stag[lev];
            zref_tmp = zlo ? cell_center_height(zlevels, 0)
                           : column_height(zlevels) - cell_center_height(zlevels, zlevels.size()-2);
        } else {
            const Real dz = m_geom[lev].CellSize(dir);
            zref_tmp = zlo ? m_geom[lev].ProbLo(dir) + myhalf * dz : myhalf * dz;
            if (zlo) { zlo_default_height = myhalf * dz; }
        }
        read_z = true;
    }

    // Specify z_ref & compute k_indx (z_ref takes precedence). The reference is the cell
    // that holds z_ref, a z_ref on a face keeping the cell nearer the wall, as on a
    // terrain-fitted mesh (set_k_indices_T()).
    if (read_z && stretched) {
        const auto& zlevels = m_zlevels_stag[lev];
        const int nz = static_cast<int>(zlevels.size()) - 1;
        const Real ztop = column_height(zlevels);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(zref_tmp > zero && zref_tmp <= ztop,
            "erf.most.zref must lie above the surface "
            "and inside the stretched mesh");
        const int lk = k_index_holding(zlevels, zref_tmp, !zlo);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE((zlo ? lk : nz - 1 - lk) >= m_radius,
            "erf.most.radius needs the reference (erf.most.zref or "
            "erf.most.k_arr_in) at least that many cells from the wall");
        m_k_indx[lev]->setVal(lk);
        m_zref[lev]->setVal(zlo ? cell_center_height(zlevels, lk)
                                : ztop - cell_center_height(zlevels, lk));
    } else if (read_z) {
        const Real m_zlo = m_geom[lev].ProbLo(dir);
        const Real m_zhi = m_geom[lev].ProbHi(dir);
        const Real m_dz  = m_geom[lev].CellSize(dir);

        const int dom_lo = m_geom[lev].Domain().smallEnd(dir);
        const int dom_hi = m_geom[lev].Domain().bigEnd(dir);

        const Real domain_length = m_zhi - m_zlo;
        const int ncell = m_geom[lev].Domain().length(dir);

        // Existing behavior: zlo input is an absolute coordinate; on every other face
        // zref is the distance from the wall. Either way the stored reference height is
        // the distance from the wall: the surface layer uses it as one, e.g. in
        // ln(zref / z0).
        const Real dist = !zlo ? zref_tmp
                               : (zlo_default_height >= zero) ? zlo_default_height
                                                              : zref_tmp - m_zlo;
        if (zlo) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dist > zero && dist <= domain_length,
                "erf.most.zref on the low z face of a constant-dz mesh is an absolute z: it must be "
                "above geometry.prob_lo[2] and at most geometry.prob_hi[2]");
        } else {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dist > zero && dist <= domain_length,
                "erf.most.zref must lie inside the domain: "
                "on this face it is a distance from the wall");
        }

        // The cell that holds the distance, one on a face keeping the cell nearer the
        // wall. A distance on a face (prob_lo + 10 typed as a z with dz = 5, say) must not
        // round into the cell above, so the cell count gets an allowance of a few
        // round-off units of the numbers it came from.
        const Real slack = Real(8) * std::numeric_limits<Real>::epsilon()
                         * ((std::abs(zref_tmp) + (zlo ? std::abs(m_zlo) : zero)) / m_dz + one);
        const int wall_offset = amrex::max(0, amrex::min(ncell - 1,
            static_cast<int>(std::ceil(dist / m_dz - slack)) - 1));

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(wall_offset >= m_radius,
            "erf.most.radius needs the reference (erf.most.zref or "
            "erf.most.k_arr_in) at least that many cells from the wall");

        m_k_indx[lev]->setVal(is_lo_face ? dom_lo + wall_offset : dom_hi - wall_offset);
        if (zlo) {
            m_zref[lev]->setVal((static_cast<Real>(wall_offset) + myhalf) * m_dz);
        } else {
            const Real zref_abs = is_lo_face
                ? m_zlo + (static_cast<Real>(wall_offset) + myhalf) * m_dz
                : m_zhi - (static_cast<Real>(wall_offset) + myhalf) * m_dz;
            m_zref[lev]->setVal(is_lo_face ? zref_abs - m_zlo : m_zhi - zref_abs);
        }
    // Specified k_indx & compute z_ref
    } else if (read_k) {
        const int dom_lo = m_geom[lev].Domain().smallEnd(dir);
        const int dom_hi = m_geom[lev].Domain().bigEnd(dir);
        const int ncell  = m_geom[lev].Domain().length(dir);

        // Preserve the established z-low convention: k_arr_in is an
        // absolute cell index on zlo. All other faces interpret k_arr_in as
        // a distance in cells from the selected wall.
        const int wall_offset = zlo
            ? m_k_in[lev] - dom_lo
            : m_k_in[lev];
        if (zlo) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                m_k_in[lev] >= dom_lo && m_k_in[lev] <= dom_hi,
                "MOST zlo reference index must lie inside the domain!");
        } else {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                wall_offset >= 0 && wall_offset < ncell,
                "MOST wall-relative reference offset must lie inside the domain!");
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(wall_offset >= m_radius,
            "erf.most.radius needs the reference (erf.most.zref or "
            "erf.most.k_arr_in) at least that many cells from the wall");
        const int ref_index = zlo
            ? m_k_in[lev]
            : (is_lo_face ? dom_lo + wall_offset : dom_hi - wall_offset);
        m_k_indx[lev]->setVal(ref_index);

        // The height of this level's own reference cell, the one whose wind is read
        if (stretched) {
            const auto& zlevels = m_zlevels_stag[lev];
            const Real zcell = cell_center_height(zlevels, ref_index - dom_lo);
            m_zref[lev]->setVal(zlo ? zcell : column_height(zlevels) - zcell);
        } else {
            const Real m_dz = m_geom[lev].CellSize(dir);
            const Real m_zlo = m_geom[lev].ProbLo(dir);
            const Real m_zhi = m_geom[lev].ProbHi(dir);
            const Real zref_abs = is_lo_face
                ? m_zlo + (static_cast<Real>(wall_offset) + myhalf) * m_dz
                : m_zhi - (static_cast<Real>(wall_offset) + myhalf) * m_dz;

            m_zref[lev]->setVal(is_lo_face ? zref_abs - m_zlo : m_zhi - zref_abs);
        }
    }
}

/**
 * Verify that lateral face-owned FABs contain the direct regional stencil.
 *
 * @param[in] lev Current level.
 *
 * The check uses the full cell-centered source field as a conservative layout
 * proxy for the staggered fields used by the regional kernels. It includes
 * ghost cells and one extra cell on each high side for staggered neighbors.
 *
 * TODO: Remove this check if a distributed reference-plane staging
 * implementation is added to the direct lateral regional path.
 */
void
MOSTAverage::validate_lateral_reference_stencil (const int& lev)
{
    const int dir = m_face.coordDir();
    if (dir == 2 || m_interp || m_norm_vec || !m_k_indx[lev]) { return; }

    const MultiFab& source = *m_fields[lev][3];
    const int face_index = m_face.isLow()
        ? m_geom[lev].Domain().smallEnd(dir)
        : m_geom[lev].Domain().bigEnd(dir);
    const int reference = m_k_indx[lev]->min(0);

    for (MFIter mfi(source, false); mfi.isValid(); ++mfi) {
        const Box& valid_box = mfi.validbox();
        const bool owns_face = m_face.isLow()
            ? valid_box.smallEnd(dir) == face_index
            : valid_box.bigEnd(dir) == face_index;
        if (!owns_face) { continue; }

        Box required = valid_box;
        required.setSmall(dir, reference - m_radius);
        required.setBig(dir, reference + m_radius);
        required.growHi(0, 1);
        required.growHi(1, 1);
        required.growHi(2, 1);

        Box available = valid_box;
        available.grow(source.nGrowVect());
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            available.contains(required),
            "MOST lateral reference plus averaging radius is outside the face-owned FAB.");
    }
}

/**
 * Verify that the boxes of a level hold its reference on the low z face.
 *
 * @param[in] lev Current level.
 *
 * Without this, a reference above the top of the wall boxes was skipped by the
 * plane average (which then averaged fewer columns than it divides by) and read
 * past the wall box by the other averages (erf-model/ERF#5718). The default
 * reference, the first cell, always lies in the wall box.
 */
void
MOSTAverage::validate_vertical_reference_extent (const int& lev)
{
    if (m_face.coordDir() != 2 || !m_face.isLow() || m_policy == 2 ||
        m_terrain_type == TerrainType::EB || !m_k_indx[lev]) { return; }

    const bool fitted_terrain =
        (m_terrain_type == TerrainType::StaticFittedMesh) ||
        (m_terrain_type == TerrainType::MovingFittedMesh);
    // The plane average of a Cartesian reference reads the plane in any box that holds it
    const bool any_box = (m_policy == 0) && !m_interp && !m_norm_vec && !fitted_terrain;

    const MultiFab& source = *m_fields[lev][3];
    const BoxArray& ba = source.boxArray();
    const int klo   = m_geom[lev].Domain().smallEnd(2);
    const int k_top = max_k_read(lev);

    bool inside = true;
    for (int n = 0; n < static_cast<int>(ba.size()); ++n) {
        const Box& valid_box = ba[n];
        if (valid_box.smallEnd(2) != klo) { continue; }
        Box required = valid_box;
        required.setBig(2, k_top);
        if (any_box) {
            inside = inside && ba.contains(required);
        } else {
            // the z-velocity of the top reference cell is read on its upper face
            required.growHi(2, 1);
            Box available = valid_box;
            available.grow(source.nGrowVect());
            inside = inside && available.contains(required);
        }
    }

    if (!inside) {
        Abort("The MOST reference on level " + std::to_string(lev) + " (up to cell " +
              std::to_string(k_top - klo) + " above the surface, averaging radius included) "
              "lies above the top of boxes of that level on the surface: lower erf.most.zref "
              "(or erf.most.k_arr_in), or make the level's boxes on the surface reach it");
    }
}

/**
 * Function to set K indices for EB.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_z_positions_EB (const int& lev)
{
    // See zref_sentinel in ERF_MOSTAverage.H: probe with the sentinel and test the
    // value, since queryAdd's return value stops meaning "user specified" after the
    // first parse of the key and this routine runs once per level.
    Real zref_tmp = zref_sentinel;
    ParmParse pp(m_pp_prefix);
    pp.queryAdd("most.zref",zref_tmp);
    bool read_z = (zref_tmp > Real(0));

    if (read_z) {
        m_zref[lev]->setVal( zref_tmp );
    // Default behavior is to use the center of this level's own first cell, as on the
    // other meshes (set_k_indices_N(), set_k_indices_T()); make_MOSTAverage_at_level()
    // reports the height per level
    } else {
        Real m_dz  = m_geom[lev].CellSize(2);
        zref_tmp = myhalf * m_dz;
        m_zref[lev]->setVal( zref_tmp );
    }
}

/**
 * Function to set K indices with terrain (w/o terrain normals or interpolation).
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_k_indices_T (const int& lev)
{
    // Terrain-fitted coordinates only deform the vertical coordinate. A
    // lateral wall therefore uses the uniform wall-normal indexing logic.
    if (m_face.coordDir() != 2) {
        set_k_indices_N(lev);
        return;
    }

    ParmParse pp(m_pp_prefix);
    // See zref_sentinel in ERF_MOSTAverage.H: probe with the sentinel and test the
    // value, since queryAdd's return value stops meaning "user specified" after the
    // first parse of the key and this routine runs once per level.
    Real zref_tmp = zref_sentinel;
    pp.queryAdd("most.zref",zref_tmp);
    const bool user_zref = (zref_tmp > Real(0));
    auto read_k = pp.queryarr("most.k_arr_in",m_k_in);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(user_zref && read_k),
                                     "Specify erf.most.zref or erf.most.k_arr_in for MOST, not both");

    // Without most.zref the reference is the center of the first cell above the
    // wall, as on every other mesh.  On a terrain-fitted mesh its height above
    // the wall varies by column, so it is filled column by column below
    // (erf-model/ERF#4935).
    const bool read_z = user_zref || !read_k;
    if (!user_zref && !read_k) {
        Print() << "erf.most.zref not set: the MOST reference is the center of the first cell above the surface"
                << std::endl;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_radius == 0,
            "erf.most.radius > 0 needs erf.most.zref placing the reference at least radius cells "
            "above the surface; without it the reference is the first cell");
    }

    // Capture for device
    Real d_zref   = zref_tmp;
    Real d_radius = static_cast<Real>(m_radius);
    const bool d_user_zref = user_zref;
    const bool is_lo_face = m_face.isLow();
    const int ng = m_k_indx[lev]->nGrow() - 1;

    // The k indices are needed everywhere an average is computed, ghost cells
    // included; the box is made nodal so that we also cover the U & V averages,
    // which are face centered
    const IntVect ng_indx = max(get_ng_fill(lev), IntVect(ng,ng,0));

    // Specify z_ref & compute k_indx (z_ref takes precedence)
    if (read_z) {
        const Box domain = m_geom[lev].Domain();
        const int zlo = domain.smallEnd(2);
        const int zhi = domain.bigEnd(2);
        const int top_node = zhi + 1;

        // Iterate the full 3-D source layout so z-split grids can be tested
        // for ownership of the selected wall before collapsing the kernel box.
        for (MFIter mfi(*m_fields[lev][3], TileNoZ()); mfi.isValid(); ++mfi) {
            Box npbx = mfi.tilebox(IntVect(1,1,0),ng_indx);
            const Box vbx = mfi.validbox();

            if (is_lo_face) {
                if (vbx.smallEnd(2) != zlo) { continue; }
                npbx.makeSlab(2,zlo);
            } else {
                if (vbx.bigEnd(2) != zhi) { continue; }
                npbx.makeSlab(2,zhi);
            }

            const Box& z_phys_fab = m_z_phys_nd[lev]->fabbox(mfi.index());
            // The z_phys FAB may cover only one slab of a vertically
            // decomposed domain.  The zlo search starts at the bottom and
            // normally finds the reference cell before leaving that FAB, so
            // it must not require the domain-wide top node.  The zhi search
            // does require the top node because that is its first interval.
            if (!is_lo_face) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                    z_phys_fab.bigEnd(2) >= top_node,
                    "Terrain FAB does not contain the top nodal plane.");
            }
            const int search_last_cell = is_lo_face
                ? min(zhi, z_phys_fab.bigEnd(2) - 1)
                : max(zlo, z_phys_fab.smallEnd(2));
            const int first_search_cell = is_lo_face ? zlo : zhi;
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                (is_lo_face && search_last_cell >= first_search_cell) ||
                (!is_lo_face && search_last_cell <= first_search_cell),
                "Terrain FAB does not contain a complete search interval.");
            const auto z_phys_arr = m_z_phys_nd[lev]->const_array(mfi);
            auto k_arr = m_k_indx[lev]->array(mfi);
            auto zref_arr = m_zref[lev]->array(mfi);
            auto z_at = [=] AMREX_GPU_DEVICE (int i, int j, int node_k) noexcept -> Real
            {
                return fourth * ( z_phys_arr(i  ,j  ,node_k) + z_phys_arr(i+1,j  ,node_k)
                                + z_phys_arr(i  ,j+1,node_k) + z_phys_arr(i+1,j+1,node_k) );
            };

            ParallelFor(npbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // Terrain heights are nodal.  Use the horizontal average of
                // the four nodes at a given vertical node for the face and
                // for every cell interval searched below.
                const int face_node = is_lo_face ? zlo : top_node;
                const Real z_face = z_at(i, j, face_node);
                const Real z_target = z_face + (is_lo_face ? d_zref : -d_zref);
                const int first_cell = is_lo_face ? zlo : zhi;
                const int cell_step = is_lo_face ? 1 : -1;
                k_arr(i,j,k) = first_cell;

                // Default: the center of this column's first cell, half its
                // thickness above the wall
                if (!d_user_zref) {
                    zref_arr(i,j,k) = myhalf * (z_at(i, j, first_cell + 1) - z_at(i, j, first_cell));
                    return;
                }

                bool found = false;
                for (int cell = first_cell; ; cell += cell_step) {
                    const Real z_lo = z_at(i, j, cell);
                    const Real z_hi = z_at(i, j, cell + 1);
                    // A requested zref on a cell face keeps the wall-adjacent cell
                    const bool in_cell = (z_target >= z_lo && z_target <= z_hi);
                    if (in_cell) {
                        const int wall_offset = is_lo_face ? cell - zlo : zhi - cell;
                        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(wall_offset >= d_radius,
                            "erf.most.radius needs the reference (erf.most.zref or "
                            "erf.most.k_arr_in) at least that many cells from the wall");
                        k_arr(i,j,k) = cell;
                        const Real z_cell = myhalf * (z_hi + z_lo);
                        zref_arr(i,j,k) = is_lo_face ? z_cell - z_face : z_face - z_cell;
                        found = true;
                        break;
                    }
                    // z_at(cell) reads both cell nodes, so stop at the last
                    // interval available in this FAB.  If the reference
                    // height is not available locally, the assertion below
                    // reports the problem instead of reading another slab.
                    if (cell == search_last_cell) { break; }
                }

                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(found,
                                                 "zref not found with terrain!");
            });
        }

        const Periodicity period = tangential_periodicity(m_geom[lev], 2);
        m_k_indx[lev]->FillBoundary(m_k_indx[lev]->nGrowVect(), period);
        fill_zref_planar(lev);

    // Specified k_indx & compute z_ref
    } else if (read_k) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(false, "Specified k-indx with terrain not implemented!");
    }
}


/**
 * Function to set I,J,K indices with terrain normals (w/o interpolation).
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_norm_indices_T (const int& lev)
{
    // Peel back the level
    auto& fields = m_fields[lev];

    // MFIter over CC data
    int imf_cc = 3;

    ParmParse pp(m_pp_prefix);
    // See zref_sentinel in ERF_MOSTAverage.H: probe with the sentinel and test the
    // value, since queryAdd's return value stops meaning "user specified" after the
    // first parse of the key and this routine runs once per level.
    Real zref_tmp = zref_sentinel;
    pp.queryAdd("most.zref",zref_tmp);
    const bool user_zref = (zref_tmp > Real(0));
    if (!user_zref) {
        // The center of each column's first cell (erf-model/ERF#4935)
        Print() << "erf.most.zref not set: the MOST reference is the center of the first cell above the surface"
                << std::endl;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_radius == 0,
            "erf.most.radius > 0 needs erf.most.zref placing the reference at least radius cells "
            "above the surface; without it the reference is the first cell");
    }

    AMREX_ALWAYS_ASSERT(m_face.coordDir() == 2);
    int klo = m_geom[lev].Domain().smallEnd(2);

    // Capture for device
    Real d_zref   = zref_tmp;
    Real d_radius = static_cast<Real>(m_radius);
    const bool d_user_zref = user_zref;

    const auto dxInv  = m_geom[lev].InvCellSizeArray();

    // The indices are needed everywhere an average is computed, ghost cells
    // included; the box is made nodal so that we also cover the U & V averages,
    // which are face centered
    const IntVect ng_indx = max(get_ng_fill(lev), IntVect(1,1,0));

    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box npbx  = mfi.tilebox(IntVect(1,1,0),IntVect(1,1,0));
        const Box vbx = mfi.validbox();
        npbx = mfi.tilebox(IntVect(1,1,0),ng_indx);

        if (vbx.smallEnd(2) != klo) { continue; }

        int kmax = npbx.bigEnd(2);

        npbx.makeSlab(2,klo);

        const auto z_phys_arr = m_z_phys_nd[lev]->const_array(mfi);
        auto i_arr = m_i_indx[lev]->array(mfi);
        auto j_arr = m_j_indx[lev]->array(mfi);
        auto k_arr = m_k_indx[lev]->array(mfi);
        auto zref_arr = m_zref[lev]->array(mfi);

        // Map factors at the cell centers (m = 1 if none)
        const bool has_mf = !m_mapfac[lev].empty();
        Array4<const Real> mf_mx, mf_my;
        if (has_mf) {
            mf_mx = m_mapfac[lev][MapFacType::m_x]->const_array(mfi);
            mf_my = m_mapfac[lev][MapFacType::m_y]->const_array(mfi);
        }

        // The displaced column (i_new, j_new) is read here from z_phys at i_new..i_new+1 and
        //    j_new..j_new+1, and later from the averaged fields at (i_new, j_new); keep it
        //    inside both FABs, so a displacement past the ghost cells uses the nearest column
        const auto zp_lo = lbound(z_phys_arr), zp_hi = ubound(z_phys_arr);
        const auto cc_lo = lbound(fields[imf_cc]->const_array(mfi));
        const auto cc_hi = ubound(fields[imf_cc]->const_array(mfi));
        const int inew_lo = amrex::max(zp_lo.x, cc_lo.x), inew_hi = amrex::min(zp_hi.x - 1, cc_hi.x);
        const int jnew_lo = amrex::max(zp_lo.y, cc_lo.y), jnew_hi = amrex::min(zp_hi.y - 1, cc_hi.y);

        ParallelFor(npbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Search for k (grid is stretched in z)
            Real z_bot_face  = fourth * ( z_phys_arr(i  ,j  ,k) + z_phys_arr(i+1,j  ,k)
                                          + z_phys_arr(i  ,j+1,k) + z_phys_arr(i+1,j+1,k) );
            Real z_top_face  = fourth * ( z_phys_arr(i  ,j  ,k+1) + z_phys_arr(i+1,j  ,k+1)
                                          + z_phys_arr(i  ,j+1,k+1) + z_phys_arr(i+1,j+1,k+1) );

            // Default: the center of this column's first cell, no displacement
            if (!d_user_zref) {
                i_arr(i,j,0)    = i;
                j_arr(i,j,0)    = j;
                k_arr(i,j,0)    = klo;
                zref_arr(i,j,0) = myhalf * (z_top_face - z_bot_face);
                return;
            }

            // Elements of normal vector, with the physical slopes m_x h_xi and m_y h_eta
            Real mfx = one, mfy = one;
            if (has_mf) {
                const int im = amrex::Clamp(i, mf_mx.begin[0], mf_mx.end[0]-1);
                const int jm = amrex::Clamp(j, mf_mx.begin[1], mf_mx.end[1]-1);
                mfx = mf_mx(im,jm,0);
                mfy = mf_my(im,jm,0);
            }
            Real slope_x = mfx * Compute_h_xi_AtCellCenter (i,j,k,dxInv,z_phys_arr);
            Real slope_y = mfy * Compute_h_eta_AtCellCenter(i,j,k,dxInv,z_phys_arr);
            Real mag = std::sqrt(slope_x*slope_x + slope_y*slope_y + one);

            // Unit-normal vector scaled by z_ref (physical displacements)
            Real delta_x = -slope_x/mag  * d_zref;
            Real delta_y = -slope_y/mag * d_zref;
            Real delta_z = one/mag * d_zref;

            // Compute i & j as displacements (no grid stretching); the physical
            // cell size is dx/m_x by dy/m_y
            int delta_i  = static_cast<int>(std::round(delta_x*mfx*dxInv[0]));
            int delta_j  = static_cast<int>(std::round(delta_y*mfy*dxInv[1]));
            int i_new    = amrex::Clamp(i + delta_i, inew_lo, inew_hi);
            int j_new    = amrex::Clamp(j + delta_j, jnew_lo, jnew_hi);
            i_arr(i,j,0) = i_new;
            j_arr(i,j,0) = j_new;

            Real z_target    = z_bot_face + delta_z;
            k_arr(i,j,0)     = klo;
            // Fallback if no cell holds the target: the first cell's center height
            zref_arr(i,j,0)  = myhalf * (z_top_face - z_bot_face);
            for (int lk(klo); lk<=kmax; ++lk) {
                Real z_lo = fourth * ( z_phys_arr(i_new,j_new  ,lk  ) + z_phys_arr(i_new+1,j_new  ,lk  )
                                     + z_phys_arr(i_new,j_new+1,lk  ) + z_phys_arr(i_new+1,j_new+1,lk  ) );
                Real z_hi = fourth * ( z_phys_arr(i_new,j_new  ,lk+1) + z_phys_arr(i_new+1,j_new  ,lk+1)
                                     + z_phys_arr(i_new,j_new+1,lk+1) + z_phys_arr(i_new+1,j_new+1,lk+1) );
                if (in_cell_z(z_target, z_lo, z_hi)) {
                    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lk >= d_radius,
                        "erf.most.radius needs the reference (erf.most.zref or "
                        "erf.most.k_arr_in) at least that many cells from the wall");
                    amrex::ignore_unused(d_radius);
                    k_arr(i,j,0) = lk;
                    zref_arr(i,j,0) = myhalf * (z_hi + z_lo) - z_bot_face;
                    break;
                }
            }
        });
    }
    fill_zref_planar(lev);
}


/**
 * Function to set positions with terrain and e_z vector (with interpolation but no terrain normals)
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_z_positions_T (const int& lev)
{
    AMREX_ALWAYS_ASSERT(m_face.coordDir() == 2);

    // Peel back the level
    auto& fields = m_fields[lev];

    // MFIter over CC data
    int imf_cc = 3;

    ParmParse pp(m_pp_prefix);
    // See zref_sentinel in ERF_MOSTAverage.H: probe with the sentinel and test the
    // value, since queryAdd's return value stops meaning "user specified" after the
    // first parse of the key and this routine runs once per level.
    Real zref_tmp = zref_sentinel;
    pp.queryAdd("most.zref",zref_tmp);
    const bool user_zref = (zref_tmp > Real(0));
    if (!user_zref) {
        // The center of each column's first cell (erf-model/ERF#4935)
        Print() << "erf.most.zref not set: the MOST reference is the center of the first cell above the surface"
                << std::endl;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_radius == 0,
            "erf.most.radius > 0 needs erf.most.zref placing the reference at least radius cells "
            "above the surface; without it the reference is the first cell");
    }
    int klo = m_geom[lev].Domain().smallEnd(2);

    // Capture for device
    Real d_zref = zref_tmp;
    const bool d_user_zref = user_zref;
    const auto plo = m_geom[lev].ProbLoArray();

    const auto dx = m_geom[lev].CellSizeArray();
    const int position_ng = (m_radius > 1) ? m_radius : 1;

    // The positions are read over the averaging stencil at every cell where an
    // average is computed, ghost cells included; the box is made nodal so that
    // we also cover the U & V averages, which are face centered
    const IntVect ng_pos = max(get_ng_fill(lev) + IntVect(m_radius,m_radius,0),
                               IntVect(position_ng,position_ng,0));

    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box npbx = mfi.tilebox(IntVect(1,1,0),ng_pos);
        Box vbx  = mfi.validbox();

        if (vbx.smallEnd(2) != klo) { continue; }

        npbx.makeSlab(2,klo);

        const auto z_phys_arr = m_z_phys_nd[lev]->const_array(mfi);
        auto x_pos_arr = m_x_pos[lev]->array(mfi);
        auto y_pos_arr = m_y_pos[lev]->array(mfi);
        auto z_pos_arr = m_z_pos[lev]->array(mfi);
        auto zref_arr  = m_zref[lev]->array(mfi);
        ParallelFor(npbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // The column's center, whose interpolation stencil get_ng_fill keeps in the data
            x_pos_arr(i,j,k) = plo[0] + ((Real) i + myhalf) * dx[0];
            y_pos_arr(i,j,k) = plo[1] + ((Real) j + myhalf) * dx[1];
            Real z_bot_face  = fourth * ( z_phys_arr(i  ,j  ,k  ) + z_phys_arr(i+1,j  ,k  )
                                        + z_phys_arr(i  ,j+1,k  ) + z_phys_arr(i+1,j+1,k  ) );
            Real z_top_face  = fourth * ( z_phys_arr(i  ,j  ,k+1) + z_phys_arr(i+1,j  ,k+1)
                                        + z_phys_arr(i  ,j+1,k+1) + z_phys_arr(i+1,j+1,k+1) );
            // Query distance: the requested height, or half of this column's first cell
            const Real zq = d_user_zref ? d_zref : myhalf * (z_top_face - z_bot_face);
            zref_arr(i,j,k)  = zq;
            z_pos_arr(i,j,k) = z_bot_face + zq;
        });
    }
    fill_zref_planar(lev);
}


/**
 * Function to set positions with terrain and normal vector (with interpolation).
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::set_norm_positions_T (const int& lev)
{
    AMREX_ALWAYS_ASSERT(m_face.coordDir() == 2);

    // Peel back the level
    auto& fields = m_fields[lev];

    // MFIter over CC data
    int imf_cc = 3;

    ParmParse pp(m_pp_prefix);
    // See zref_sentinel in ERF_MOSTAverage.H: probe with the sentinel and test the
    // value, since queryAdd's return value stops meaning "user specified" after the
    // first parse of the key and this routine runs once per level.
    Real zref_tmp = zref_sentinel;
    pp.queryAdd("most.zref",zref_tmp);
    const bool user_zref = (zref_tmp > Real(0));
    if (!user_zref) {
        // The center of each column's first cell (erf-model/ERF#4935)
        Print() << "erf.most.zref not set: the MOST reference is the center of the first cell above the surface"
                << std::endl;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_radius == 0,
            "erf.most.radius > 0 needs erf.most.zref placing the reference at least radius cells "
            "above the surface; without it the reference is the first cell");
    }
    int klo = m_geom[lev].Domain().smallEnd(2);

    // Capture for device
    Real d_zref = zref_tmp;
    const bool d_user_zref = user_zref;
    const auto plo = m_geom[lev].ProbLoArray();

    const auto dx = m_geom[lev].CellSizeArray();
    const auto dxInv  = m_geom[lev].InvCellSizeArray();
    const int position_ng = (m_radius > 1) ? m_radius : 1;

    // The positions are read over the averaging stencil at every cell where an
    // average is computed, ghost cells included; the box is made nodal so that
    // we also cover the U & V averages, which are face centered
    const IntVect ng_pos = max(get_ng_fill(lev) + IntVect(m_radius,m_radius,0),
                               IntVect(position_ng,position_ng,0));

    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box npbx = mfi.tilebox(IntVect(1,1,0),ng_pos);
        Box vbx  = mfi.validbox();

        if (vbx.smallEnd(2) != klo) { continue; }

        npbx.makeSlab(2,klo);

        // The cells each average can interpolate from
        const auto bounds = interp_stencil_bounds(lev, mfi);

        const auto z_phys_arr = m_z_phys_nd[lev]->const_array(mfi);
        auto x_pos_arr   = m_x_pos[lev]->array(mfi);
        auto y_pos_arr   = m_y_pos[lev]->array(mfi);
        auto z_pos_arr   = m_z_pos[lev]->array(mfi);
        auto zref_arr    = m_zref[lev]->array(mfi);

        // Map factors at the cell centers (m = 1 if none)
        const bool has_mf = !m_mapfac[lev].empty();
        Array4<const Real> mf_mx, mf_my;
        if (has_mf) {
            mf_mx = m_mapfac[lev][MapFacType::m_x]->const_array(mfi);
            mf_my = m_mapfac[lev][MapFacType::m_y]->const_array(mfi);
        }

        ParallelFor(npbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Position of the current node (indx:0,0,1)
            Real x0 = plo[0] + ((Real) i + myhalf) * dx[0];
            Real y0 = plo[1] + ((Real) j + myhalf) * dx[1];
            Real z_bot_face  = fourth * ( z_phys_arr(i  ,j  ,k) + z_phys_arr(i+1,j  ,k)
                                        + z_phys_arr(i  ,j+1,k) + z_phys_arr(i+1,j+1,k) );

            // Default: the center of this column's first cell, no displacement
            if (!d_user_zref) {
                Real z_top_face = fourth * ( z_phys_arr(i  ,j  ,k+1) + z_phys_arr(i+1,j  ,k+1)
                                           + z_phys_arr(i  ,j+1,k+1) + z_phys_arr(i+1,j+1,k+1) );
                x_pos_arr(i,j,0) = x0;
                y_pos_arr(i,j,0) = y0;
                z_pos_arr(i,j,0) = myhalf * (z_bot_face + z_top_face);
                zref_arr(i,j,0)  = myhalf * (z_top_face - z_bot_face);
                return;
            }

            // Elements of normal vector, with the physical slopes m_x h_xi and m_y h_eta
            Real mfx = one, mfy = one;
            if (has_mf) {
                const int im = amrex::Clamp(i, mf_mx.begin[0], mf_mx.end[0]-1);
                const int jm = amrex::Clamp(j, mf_mx.begin[1], mf_mx.end[1]-1);
                mfx = mf_mx(im,jm,0);
                mfy = mf_my(im,jm,0);
            }
            Real slope_x = mfx * Compute_h_xi_AtCellCenter (i,j,k,dxInv,z_phys_arr);
            Real slope_y = mfy * Compute_h_eta_AtCellCenter(i,j,k,dxInv,z_phys_arr);
            Real imag = one / std::sqrt(slope_x*slope_x + slope_y*slope_y + one);

            // Unit-normal vector scaled by z_ref (physical displacements)
            Real delta_x = -slope_x * imag * d_zref;
            Real delta_y = -slope_y * imag * d_zref;
            Real delta_z =            imag * d_zref;

            // Final position at end of vector; x and y are computational
            // coordinates, so the physical displacements are scaled by m_x and m_y
            x_pos_arr(i,j,0) = x0 + mfx * delta_x;
            y_pos_arr(i,j,0) = y0 + mfy * delta_y;
            z_pos_arr(i,j,0) = z_bot_face + delta_z;

            // Keep the interpolation stencil in the data of this box
            bounds.clamp_to_held(i, j, x_pos_arr(i,j,0), y_pos_arr(i,j,0), plo, dxInv);

            // NOTE: Normal vector end point can be below the surface for concave regions.
            //       Here we protect against that by augmenting the normal if needed.
            int i_new = (int) ((x_pos_arr(i,j,0) - plo[0]) / dx[0] - myhalf);
            int j_new = (int) ((y_pos_arr(i,j,0) - plo[1]) / dx[1] - myhalf);
            Real z_new_bot_face = fourth * ( z_phys_arr(i_new,j_new  ,k) + z_phys_arr(i_new+1,j_new  ,k)
                                           + z_phys_arr(i_new,j_new+1,k) + z_phys_arr(i_new+1,j_new+1,k) );
            if (z_pos_arr(i,j,0) < z_new_bot_face) {
                z_pos_arr(i,j,0) = z_new_bot_face + delta_z;
            }

            zref_arr(i,j,0) = delta_z;
        });
    }
    fill_zref_planar(lev);
}


/**
 * Function to call the type of average computation.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::compute_averages (const int& lev)
{
    if (m_rotate) set_rotated_fields(lev);

    switch(m_policy) {
    case 0: // Standard plane average
        compute_plane_averages(lev);
        break;
    case 1: // Local region/point
        compute_region_averages(lev);
        break;
    case 2: // EB Terrain average
        compute_eb_averages(lev);
        break;
    default:
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(false, "Unknown policy for MOSTAverage!");
    }

    // We have initialized the averages
    if (m_t_avg) m_t_init[lev] = 1;

    compute_reference_samples(lev);
}

/**
 * Instantaneous U, V, W, T and Qv at the reference point of each column, when the
 * surface layer needs them and the averages are not already those values (see
 * get_reference_sample()).
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::compute_reference_samples (const int& lev)
{
    if (m_sample_mode[lev] != SampleMode::own) { return; }
    if (m_sample_from_plane[lev]) {
        compute_reference_samples_from_plane(lev);
    } else {
        compute_region_fields(lev, m_samples[lev], 0, one, zero);
    }
}

/**
 * The reference samples on the z-low face when the reference plane lies above the top of
 * some boxes on the surface (a level split in z, with the plane average): the plane is
 * copied from the boxes that hold it onto the layout of the samples, shifted to the
 * reference index, and read there.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::compute_reference_samples_from_plane (const int& lev)
{
    auto& fields     = m_fields[lev];
    auto& rot_fields = m_rot_fields[lev];
    auto& samples    = m_samples[lev];

    const int klo   = m_geom[lev].Domain().smallEnd(2);
    const int k_ref = m_k_indx[lev]->min(0);
    const int shift = k_ref - klo;
    const IntVect ng_fill = get_ng_fill(lev, m_radius);

    for (int imf(0); imf < 5; ++imf) {
        if (!fields[imf]) { continue; }
        const MultiFab& src = (m_rotate && imf != 2) ? *rot_fields[imf] : *fields[imf];
        MultiFab& out = *samples[imf];

        // The planar boxes of the samples, moved up to the reference plane
        BoxArray ba_ref = out.boxArray();
        ba_ref.shift(2, shift);
        MultiFab plane(ba_ref, out.DistributionMap(), 1, ng_fill);
        plane.ParallelCopy(src, 0, 0, 1, ng_fill, ng_fill, m_geom[lev].periodicity());

        const BoxArray& src_ba = src.boxArray();
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(out, false); mfi.isValid(); ++mfi) {
            // The duplicates of the boxes above the surface are filled below
            if (src_ba[mfi.index()].smallEnd(2) != klo) { continue; }
            const Box bx = grow(mfi.validbox(), ng_fill);
            auto out_arr   = out.array(mfi);
            auto plane_arr = plane.const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                out_arr(i,j,k) = plane_arr(i,j,k+shift);
            });
        }

        extrap_ghost_cells(out, ng_fill);
        fill_planar_boundary(lev, out);
    }
}


/**
 * Function to compute average over a plane.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::compute_plane_averages (const int& lev)
{
    // Peel back the level
    auto& fields      = m_fields[lev];
    auto& rot_fields  = m_rot_fields[lev];
    auto& averages    = m_averages[lev];
    const auto & geom = m_geom[lev];

    auto& z_phys   = m_z_phys_nd[lev];
    auto& x_pos    = m_x_pos[lev];
    auto& y_pos    = m_y_pos[lev];
    auto& z_pos    = m_z_pos[lev];

    auto& i_indx   = m_i_indx[lev];
    auto& j_indx   = m_j_indx[lev];
    auto& k_indx   = m_k_indx[lev];

    auto& ncell_plane   = m_ncell_plane[lev];
    auto& plane_average = m_plane_average[lev];

    // Set factors for time averaging
    Real d_fact_new, d_fact_old;
    if (m_t_avg && m_t_init[lev]) {
        d_fact_new = m_fact_new;
        d_fact_old = m_fact_old;
    } else {
        d_fact_new = one;
        d_fact_old = zero;
    }


    // GPU array to accumulate averages into
    Gpu::DeviceVector<Real> pavg(plane_average.size(), zero);
    Real* plane_avg = pavg.data();

    // Vectors for normalization and buffer storage
    Vector<Real> denom(plane_average.size(),zero);
    Vector<Real> val_old(plane_average.size(),zero);

    //
    //----------------------------------------------------------
    // Averages over all the fields
    //----------------------------------------------------------
    //
    Box domain = geom.Domain();

    Array<int,AMREX_SPACEDIM> is_per = {0,0,0};
    for (int idim(0); idim < AMREX_SPACEDIM; ++idim) {
        if (geom.isPeriodic(idim)) is_per[idim] = 1;
    }

    const int dir = m_face.coordDir();
    // The non-terrain reference is constant on a level. Do not index the
    // cell-centered k-index FAB with an MFIter from a staggered velocity FAB;
    // distributed BoxArrays have the same box ordering but different valid
    // extents. Spatial index arrays are retained for terrain-normal cases.
    const bool fitted_terrain =
        (m_terrain_type == TerrainType::StaticFittedMesh) ||
        (m_terrain_type == TerrainType::MovingFittedMesh);
    const bool use_spatial_indices =
        m_norm_vec || (dir == 2 && fitted_terrain);
    if (!use_spatial_indices) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_k_indx[lev] != nullptr,
            "Plane averaging requires a reference-index field.");
    }
    const int wall_normal_ref = use_spatial_indices ? 0 : m_k_indx[lev]->min(0);
    // Averages for U,V,W,T,Qv (not Qc)
    for (int imf(0); imf < 5; ++imf) {

        int sm_index = 0;
        if (m_face.isLow()) {
            sm_index = m_geom[lev].Domain().smallEnd(dir);
        } else {
            sm_index = m_geom[lev].Domain().bigEnd(dir);
            if (imf < 3 && imf == dir) {
                sm_index += 1;
            }
        }

        const int normal_face_offset =
            (!m_face.isLow() && imf < 3 && imf == dir) ? 1 : 0;

        // Continue if no valid Qv pointer
        if (!fields[imf]) continue;

        denom[imf]   = one / (Real)ncell_plane[imf];
        val_old[imf] = plane_average[imf]*d_fact_old;

        //
        // NOTE: deliberately not threaded.  The body is a pure reduction into the shared
        //       plane_avg entries, and on the host Gpu::deviceReduceSum is an unordered
        //       "#pragma omp atomic" add.  Threading it would make the surface-layer averages
        //       -- and through them the surface fluxes -- depend on thread scheduling in the
        //       last bits.  See the same note in PlaneAverage::compute_averages.
        //
        //       It is not tiled either.  Tiles that split a box in x would add each of its rows
        //       in pieces, so the sums would change in their last bits with the tile size;
        //       whole boxes keep the order of an untiled run.
        //
        for (MFIter mfi(*fields[imf]); mfi.isValid(); ++mfi) {
            Box vbx = mfi.validbox(); // This is the grid
            Box pbx = mfi.tilebox();  // The same box: the loop is not tiled

            if (use_spatial_indices) {
                if (m_face.isLow()) {
                    if (vbx.smallEnd(dir) != sm_index ||
                        pbx.smallEnd(dir) != sm_index) {
                        continue;
                    }
                } else {
                    if (vbx.bigEnd(dir) != sm_index ||
                        pbx.bigEnd(dir) != sm_index) {
                        continue;
                    }
                }
            } else {
                // For Cartesian averages, the source FAB must own the
                // requested reference plane, not necessarily the boundary
                // face. A distributed high-side FAB can own the face while
                // the reference plane is in another FAB.
                Box reference_box = pbx;
                reference_box.setRange(dir, wall_normal_ref);
                if (!pbx.contains(reference_box)) {
                    continue;
                }
            }

            // Make planar since mfiter is over fields
            pbx.setRange(dir, use_spatial_indices ? sm_index : wall_normal_ref);

            // Avoid double counting nodal data by changing the high end when we are
            //     at the high side of the grid (not just of the tile)
            IndexType ixt = averages[imf]->boxArray().ixType();
            for (int idim(0); idim < AMREX_SPACEDIM; ++idim) {
                if (idim != dir && ixt.nodeCentered(idim) &&
                    pbx.bigEnd(idim) == vbx.bigEnd(idim)) {
                    int dom_hi = domain.bigEnd(idim) + 1;
                    if (pbx.bigEnd(idim) < dom_hi || is_per[idim]) {
                        pbx.growHi(idim,-1);
                    }
                }
            }

            auto mf_arr = (m_rotate && imf != 2) ? rot_fields[imf]->const_array(mfi) :
                                                       fields[imf]->const_array(mfi);

            if (m_interp) {
                const auto plo   = geom.ProbLoArray();
                const auto dxInv = geom.InvCellSizeArray();
                const auto z_phys_arr = z_phys->const_array(mfi);
                auto x_pos_arr = x_pos->array(mfi);
                auto y_pos_arr = y_pos->array(mfi);
                auto z_pos_arr = z_pos->array(mfi);
                ParallelFor(Gpu::KernelInfo().setReduction(true), pbx, [=]
                AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
                {
                    Real interp{0};
                    trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                       &interp, mf_arr, z_phys_arr, plo, dxInv, 1);
                    Real val = interp;
                    Gpu::deviceReduceSum(&plane_avg[imf], val, handler);
                });
            } else {
                auto k_arr  = use_spatial_indices
                    ? k_indx->const_array(mfi) : Array4<const int>{};
                auto j_arr  = j_indx ? j_indx->const_array(mfi) : Array4<const int> {};
                auto i_arr  = i_indx ? i_indx->const_array(mfi) : Array4<const int> {};
                // Spatial index fields are populated in their ghost cells
                // for local averaging.  Clamp to the FAB extent, not just
                // the valid box, so those terrain-dependent ghost indices
                // remain available.
                const Box k_box = use_spatial_indices
                    ? k_indx->fabbox(mfi.index()) : Box{};
                ParallelFor(Gpu::KernelInfo().setReduction(true), pbx, [=]
                AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
                {
                    const int ki = use_spatial_indices
                        ? max(k_box.smallEnd(0), min(k_box.bigEnd(0), i)) : i;
                    const int kj = use_spatial_indices
                        ? max(k_box.smallEnd(1), min(k_box.bigEnd(1), j)) : j;
                    const int kk = use_spatial_indices
                        ? max(k_box.smallEnd(2), min(k_box.bigEnd(2), k)) : k;
                    const int ref = (use_spatial_indices
                        ? k_arr(ki,kj,kk) : wall_normal_ref) + normal_face_offset;
                    int mi = i_arr ? i_arr(ki,kj,k) : i;
                    int mj = j_arr ? j_arr(ki,kj,k) : j;
                    int mk = k;
                    if (dir == 0) {
                        mi = ref;
                    } else if (dir == 1) {
                        mj = ref;
                    } else {
                        mk = ref;
                    }
                    Real val = mf_arr(mi,mj,mk);
                    Gpu::deviceReduceSum(&plane_avg[imf], val, handler);
                });
            }
        }
    }

    //
    //------------------------------------------------------------------------
    // Averages for virtual potential temperature
    // (This is cell-centered so we don't need to worry about double-counting)
    //------------------------------------------------------------------------
    //
    if (fields[4]) // We have water vapor
    {
        int sm_index = 0;
        if (m_face.isLow()) {
            sm_index = m_geom[lev].Domain().smallEnd(dir);
        } else {
            sm_index = m_geom[lev].Domain().bigEnd(dir);
        }

        int iavg = 5;
        denom[iavg]   = one / (Real)ncell_plane[iavg];
        val_old[iavg] = plane_average[iavg]*d_fact_old;

        //
        // NOTE: deliberately not threaded.  The body is a pure reduction into the shared
        //       plane_avg entries, and on the host Gpu::deviceReduceSum is an unordered
        //       "#pragma omp atomic" add.  Threading it would make the surface-layer averages
        //       -- and through them the surface fluxes -- depend on thread scheduling in the
        //       last bits.  See the same note in PlaneAverage::compute_averages.
        //
        //       It is not tiled either.  Tiles that split a box in x would add each of its rows
        //       in pieces, so the sums would change in their last bits with the tile size;
        //       whole boxes keep the order of an untiled run.
        //
        for (MFIter mfi(*fields[4]); mfi.isValid(); ++mfi)
        {
            Box pbx = mfi.tilebox();
            const Box vbx = mfi.validbox();

            if (use_spatial_indices) {
                if (m_face.isLow()) {
                    if (vbx.smallEnd(dir) != sm_index ||
                        pbx.smallEnd(dir) != sm_index) {
                        continue;
                    }
                } else {
                    if (vbx.bigEnd(dir) != sm_index ||
                        pbx.bigEnd(dir) != sm_index) {
                        continue;
                    }
                }
            } else {
                Box reference_box = pbx;
                reference_box.setRange(dir, wall_normal_ref);
                if (!pbx.contains(reference_box)) {
                    continue;
                }
            }

            pbx.setRange(dir, use_spatial_indices ? sm_index : wall_normal_ref);

            const Array4<Real const>& T_mf_arr = fields[3]->const_array(mfi);
            const Array4<Real const>& qv_mf_arr = (fields[4])? fields[4]->const_array(mfi) : Array4<const Real>{};
            const Array4<Real const>& qr_mf_arr = (fields[5])? fields[5]->const_array(mfi) : Array4<const Real>{};

            if (m_interp) {
                const auto plo   = m_geom[lev].ProbLoArray();
                const auto dxInv = m_geom[lev].InvCellSizeArray();
                const auto z_phys_arr = z_phys->const_array(mfi);
                auto x_pos_arr = x_pos->array(mfi);
                auto y_pos_arr = y_pos->array(mfi);
                auto z_pos_arr = z_pos->array(mfi);
                ParallelFor(Gpu::KernelInfo().setReduction(true), pbx, [=]
                AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
                {
                    Real T_interp{0};
                    Real qv_interp{0};
                    trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                       &T_interp, T_mf_arr, z_phys_arr, plo, dxInv, 1);
                    trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                       &qv_interp, qv_mf_arr, z_phys_arr, plo, dxInv, 1);
                    Real vfac;
                    if (qr_mf_arr) {
                        // We also have liquid water
                        Real qr_interp{0};
                        trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                           &qr_interp, qr_mf_arr, z_phys_arr, plo, dxInv, 1);
                        vfac = one + epsv*qv_interp - qr_interp;
                    } else {
                        vfac = one + epsv*qv_interp;
                    }
                    const Real val = T_interp * vfac;
                    Gpu::deviceReduceSum(&plane_avg[iavg], val, handler);
                });
            } else {
                auto k_arr = use_spatial_indices
                    ? k_indx->const_array(mfi) : Array4<const int>{};
                auto j_arr = j_indx ? j_indx->const_array(mfi) : Array4<const int> {};
                auto i_arr = i_indx ? i_indx->const_array(mfi) : Array4<const int> {};
                const Box k_box = use_spatial_indices
                    ? k_indx->fabbox(mfi.index()) : Box{};
                ParallelFor(Gpu::KernelInfo().setReduction(true), pbx, [=]
                AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
                {
                    const int ki = use_spatial_indices
                        ? max(k_box.smallEnd(0), min(k_box.bigEnd(0), i)) : i;
                    const int kj = use_spatial_indices
                        ? max(k_box.smallEnd(1), min(k_box.bigEnd(1), j)) : j;
                    const int kk = use_spatial_indices
                        ? max(k_box.smallEnd(2), min(k_box.bigEnd(2), k)) : k;
                    const int ref = use_spatial_indices
                        ? k_arr(ki,kj,kk) : wall_normal_ref;
                    int mi = i_arr ? i_arr(ki,kj,k) : i;
                    int mj = j_arr ? j_arr(ki,kj,k) : j;
                    int mk = k;
                    if (dir == 0) {
                        mi = ref;
                    } else if (dir == 1) {
                        mj = ref;
                    } else {
                        mk = ref;
                    }
                    Real vfac;
                    if (qr_mf_arr) {
                        // We also have liquid water
                        vfac = one + epsv*qv_mf_arr(mi,mj,mk) - qr_mf_arr(mi,mj,mk);
                    } else {
                        vfac = one + epsv*qv_mf_arr(mi,mj,mk);
                    }
                    const Real val = T_mf_arr(mi,mj,mk) * vfac;
                    Gpu::deviceReduceSum(&plane_avg[iavg], val, handler);
                });
            }
        }
    }
    else // copy temperature
    {
        int iavg    = m_navg - 4;
        denom[iavg] = one / (Real)ncell_plane[iavg];
        // plane_avg[iavg] = plane_avg[2]
        Gpu::copy(Gpu::deviceToDevice, pavg.begin() + 3, pavg.begin() + 4,
                  pavg.begin() + iavg);
    }

    //
    //------------------------------------------------------------------------
    // Averages for the tangential velocity magnitude
    // (This is cell-centered so we don't need to worry about double-counting)
    //------------------------------------------------------------------------
    //
    {
        int sm_index = 0;
        if (m_face.isLow()) {
            sm_index = m_geom[lev].Domain().smallEnd(dir);
        } else {
            sm_index = m_geom[lev].Domain().bigEnd(dir);
        }

        const int imf_cc  = 3;
        const int imf     = 0;
        const int iavg    = m_navg - 3;
        const int iavg_xz = m_navg - 2;
        const int iavg_yz = m_navg - 1;
        denom[iavg]      = one / (Real)ncell_plane[iavg];
        denom[iavg_xz]   = one / (Real)ncell_plane[iavg_xz];
        denom[iavg_yz]   = one / (Real)ncell_plane[iavg_yz];
        val_old[iavg]    = plane_average[iavg]*d_fact_old;
        val_old[iavg_xz] = plane_average[iavg_xz]*d_fact_old;
        val_old[iavg_yz] = plane_average[iavg_yz]*d_fact_old;

        const Real Vsg = m_Vsg[lev];

        //
        // NOTE: deliberately not threaded.  The body is a pure reduction into the shared
        //       plane_avg entries, and on the host Gpu::deviceReduceSum is an unordered
        //       "#pragma omp atomic" add.  Threading it would make the surface-layer averages
        //       -- and through them the surface fluxes -- depend on thread scheduling in the
        //       last bits.  See the same note in PlaneAverage::compute_averages.
        //
        //       It is not tiled either.  Tiles that split a box in x would add each of its rows
        //       in pieces, so the sums would change in their last bits with the tile size;
        //       whole boxes keep the order of an untiled run.
        //
        for (MFIter mfi(*fields[imf_cc]); mfi.isValid(); ++mfi)
        {
            Box pbx = mfi.tilebox();
            const Box vbx = mfi.validbox();

            if (use_spatial_indices) {
                if (m_face.isLow()) {
                    if (vbx.smallEnd(dir) != sm_index ||
                        pbx.smallEnd(dir) != sm_index) {
                        continue;
                    }
                } else {
                    if (vbx.bigEnd(dir) != sm_index ||
                        pbx.bigEnd(dir) != sm_index) {
                        continue;
                    }
                }
            } else {
                Box reference_box = pbx;
                reference_box.setRange(dir, wall_normal_ref);
                if (!pbx.contains(reference_box)) {
                    continue;
                }
            }

            pbx.setRange(dir, use_spatial_indices ? sm_index : wall_normal_ref);

            // Last element is Umag and always cell centered
            auto u_mf_arr = (m_rotate) ? rot_fields[imf  ]->const_array(mfi) :
                                             fields[imf  ]->const_array(mfi);
            auto v_mf_arr = (m_rotate) ? rot_fields[imf+1]->const_array(mfi) :
                                             fields[imf+1]->const_array(mfi);
            auto w_mf_arr = fields[imf+2]->const_array(mfi);

            if (m_interp) {
                // TODO: trilinear interp needs to be fixed for X and Y faces
                const auto plo   = m_geom[lev].ProbLoArray();
                const auto dxInv = m_geom[lev].InvCellSizeArray();
                const auto z_phys_arr = z_phys->const_array(mfi);
                auto x_pos_arr = x_pos->array(mfi);
                auto y_pos_arr = y_pos->array(mfi);
                auto z_pos_arr = z_pos->array(mfi);
                ParallelFor(Gpu::KernelInfo().setReduction(true), pbx, [=]
                AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
                {
                    Real u_interp{0};
                    Real v_interp{0};
                    trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                       &u_interp, u_mf_arr, z_phys_arr, plo, dxInv, 1);
                    trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                       &v_interp, v_mf_arr, z_phys_arr, plo, dxInv, 1);
                    const Real val = std::sqrt(u_interp*u_interp + v_interp*v_interp + Vsg*Vsg);
                    Gpu::deviceReduceSum(&plane_avg[iavg], val, handler);

                    if (dir < 2) {
                        // averages for mean velocity on XZ and YZ planes
                        Real w_interp{0};
                        trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                            &w_interp, w_mf_arr, z_phys_arr, plo, dxInv, 1);
                        const Real val_xz = std::sqrt(u_interp*u_interp + w_interp*w_interp + Vsg*Vsg);
                        const Real val_yz = std::sqrt(v_interp*v_interp + w_interp*w_interp + Vsg*Vsg);
                        Gpu::deviceReduceSum(&plane_avg[iavg_xz], val_xz, handler);
                        Gpu::deviceReduceSum(&plane_avg[iavg_yz], val_yz, handler);
                    }
                });
            } else {
                auto k_arr = use_spatial_indices
                    ? k_indx->const_array(mfi) : Array4<const int>{};
                auto j_arr = j_indx ? j_indx->const_array(mfi) : Array4<const int> {};
                auto i_arr = i_indx ? i_indx->const_array(mfi) : Array4<const int> {};
                const Box k_box = use_spatial_indices
                    ? k_indx->fabbox(mfi.index()) : Box{};
                ParallelFor(Gpu::KernelInfo().setReduction(true), pbx, [=]
                AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
                {
                    const int ki = use_spatial_indices
                        ? max(k_box.smallEnd(0), min(k_box.bigEnd(0), i)) : i;
                    const int kj = use_spatial_indices
                        ? max(k_box.smallEnd(1), min(k_box.bigEnd(1), j)) : j;
                    const int kk = use_spatial_indices
                        ? max(k_box.smallEnd(2), min(k_box.bigEnd(2), k)) : k;
                    const int ref = use_spatial_indices
                        ? k_arr(ki,kj,kk) : wall_normal_ref;
                    int mi = i_arr ? i_arr(ki,kj,k) : i;
                    int mj = j_arr ? j_arr(ki,kj,k) : j;
                    int mk = k;
                    if (dir == 0) {
                        mi = ref;
                    } else if (dir == 1) {
                        mj = ref;
                    } else {
                        mk = ref;
                    }
                    const Real u_val = myhalf * (u_mf_arr(mi,mj,mk) + u_mf_arr(mi+1,mj  ,mk));
                    const Real v_val = myhalf * (v_mf_arr(mi,mj,mk) + v_mf_arr(mi  ,mj+1,mk));
                    const Real val = std::sqrt(u_val*u_val + v_val*v_val + Vsg*Vsg);
                    Gpu::deviceReduceSum(&plane_avg[iavg], val, handler);

                     if (dir < 2) {
                        // averages for mean velocity on XZ and YZ planes
                        const Real w_val = myhalf * (w_mf_arr(mi,mj,mk) + w_mf_arr(mi,mj,mk+1));
                        const Real val_xz = std::sqrt(u_val*u_val + w_val*w_val + Vsg*Vsg);
                        const Real val_yz = std::sqrt(v_val*v_val + w_val*w_val + Vsg*Vsg);
                        Gpu::deviceReduceSum(&plane_avg[iavg_xz], val_xz, handler);
                        Gpu::deviceReduceSum(&plane_avg[iavg_yz], val_yz, handler);
                    }
                });
            }
        }
    }

    // Copy to host and sum across procs
    Gpu::copy(Gpu::deviceToHost, pavg.begin(), pavg.end(), plane_average.begin());
    ParallelDescriptor::ReduceRealSum(plane_average.data(), static_cast<int>(plane_average.size()));

    // No spatial variation with plane averages
    for (int iavg(0); iavg < m_navg; ++iavg){
        plane_average[iavg] *= denom[iavg]*d_fact_new;
        plane_average[iavg] += val_old[iavg];
        averages[iavg]->setVal(plane_average[iavg]);
    }
}


/**
 * Function to fill the ghost cells of one average that cannot be computed from
 * the field data with a zeroth-order extrapolation of the nearest computed
 * value.
 *
 * The averages hold as many ghost cells as the fields, which is more than can be
 * computed from them (see get_ng_fill), so the outermost layers are filled here
 * to leave no average undefined.  This is done before the FillBoundary, which
 * then overwrites whatever is shared with a neighboring box.
 *
 * @param[in,out] avg     The average (or another field on its layout)
 * @param[in]     ng_fill Number of ghost cells holding computed data
 */
void
MOSTAverage::extrap_ghost_cells (MultiFab& avg, const IntVect& ng_fill)
{
    // Extrapolation is performed directly in each average's own index space;
    // the source fields use different centering and are not needed here.

    IntVect ng = avg.nGrowVect();
    // Only the selected wall-normal direction is collapsed.  For x/y faces
    // the z ghosts are tangential and must be extrapolated/fillable.
    ng[m_face.coordDir()] = 0;

    // Everything we hold was computed above
    if (ng.allLE(ng_fill)) { return; }

    IntVect ng_computed = ng_fill;
    ng_computed[m_face.coordDir()] = 0;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(avg, false); mfi.isValid(); ++mfi) {
        // Use the average's index space.  The source field and the average
        // have different layouts for U/V/W and for the selected wall face.
        const Box avg_fab = avg.fabbox(mfi.index());
        Box gpbx = avg.boxArray()[mfi.index()];
        gpbx.grow(ng);
        gpbx &= avg_fab;

        // Region of this average FAB that was computed from field data.
        Box cbx = avg.boxArray()[mfi.index()];
        cbx.grow(ng_computed);
        cbx &= avg_fab;

        if (cbx.contains(gpbx)) { continue; }

        auto ma_arr = avg.array(mfi);

        int i_lo = cbx.smallEnd(0); int i_hi = cbx.bigEnd(0);
        int j_lo = cbx.smallEnd(1); int j_hi = cbx.bigEnd(1);
        int k_lo = cbx.smallEnd(2); int k_hi = cbx.bigEnd(2);
        ParallelFor(gpbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            int li, lj, lk;
            li = i  < i_lo ? i_lo : i;
            li = li > i_hi ? i_hi : li;
            lj = j  < j_lo ? j_lo : j;
            lj = lj > j_hi ? j_hi : lj;
            lk = k < k_lo ? k_lo : k;
            lk = lk > k_hi ? k_hi : lk;

            ma_arr(i,j,k) = ma_arr(li,lj,lk);
        });
    } // MFiter
}

/**
 * Function to fill the ghost cells of one planar average.
 *
 * The averages hold one box per 3D box, so a 3D BoxArray split in the face-normal
 * direction gives duplicate planar boxes, of which only the surface copy is computed
 * by compute_region_averages; a FillBoundary could then fill a ghost cell from
 * an uncomputed copy (see PlanarBoundary).  With the split, the valid region of the
 * uncomputed copies is filled as well.  With EB terrain the averages are computed on
 * every box and FillBoundary is well defined.
 *
 * @param[in]     lev Current level
 * @param[in,out] mf  Planar average to fill
 */
void
MOSTAverage::fill_planar_boundary (const int& lev, MultiFab& mf)
{
    const int dir = m_face.coordDir();
    const Periodicity period = tangential_periodicity(m_geom[lev], dir);

    if (m_terrain_type == TerrainType::EB) {
        mf.FillBoundary(mf.nGrowVect(), period);
    } else {
        m_planar_bndry[lev].fill(mf, period);
    }
}

/**
 * Copy the reference heights of the wall-owning planar boxes onto every planar box.
 *
 * @param[in] lev Current level
 *
 * The lookups fill only the planar boxes whose 3D box touches the wall.  When the
 * level is split in the wall-normal direction the planar BoxArray holds duplicates
 * of those boxes, which would otherwise keep the sentinel: a plain FillBoundary may
 * copy it into a ghost cell, and min() would report it.  No column may be left at
 * the sentinel afterwards.
 */
void
MOSTAverage::fill_zref_planar (const int& lev)
{
    fill_planar_boundary(lev, *m_zref[lev]);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_zref[lev]->min(0) > zero,
                                     "MOSTAverage: a column has no reference height");
}

/**
 * Region averages of U, V, W, T and Qv into five 2D fields on the layout of the
 * averages (see the header).
 *
 * @param[in]     lev      Current level
 * @param[in,out] out      Five 2D fields on the layout of the averages
 * @param[in]     radius   Region radius
 * @param[in]     fact_new Weight of the new region mean
 * @param[in]     fact_old Weight of the value already held
 */
void
MOSTAverage::compute_region_fields (const int& lev,
                                    Vector<std::unique_ptr<MultiFab>>& out,
                                    int radius, Real fact_new, Real fact_old)
{
    // Peel back the level
    auto& fields      = m_fields[lev];
    auto& rot_fields  = m_rot_fields[lev];
    const auto & geom = m_geom[lev];

    auto& z_phys   = m_z_phys_nd[lev];
    auto& x_pos    = m_x_pos[lev];
    auto& y_pos    = m_y_pos[lev];
    auto& z_pos    = m_z_pos[lev];

    auto& i_indx   = m_i_indx[lev];
    auto& j_indx   = m_j_indx[lev];
    auto& k_indx   = m_k_indx[lev];

    const int dir = m_face.coordDir();
    // The non-terrain reference is constant on a level. Do not index the
    // cell-centered k-index FAB with an MFIter from a staggered velocity FAB;
    // distributed BoxArrays have the same box ordering but different valid
    // extents. Spatial index arrays are retained for terrain-normal cases.
    const bool fitted_terrain =
        (m_terrain_type == TerrainType::StaticFittedMesh) ||
        (m_terrain_type == TerrainType::MovingFittedMesh);
    const bool use_spatial_indices =
        m_norm_vec || (dir == 2 && fitted_terrain);
    if (!use_spatial_indices) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_k_indx[lev] != nullptr,
            "Region averaging requires a reference-index field.");
    }
    const int wall_normal_ref = use_spatial_indices ? 0 : m_k_indx[lev]->min(0);

    // Factors for time averaging, captured for device
    const Real d_fact_new = fact_new;
    const Real d_fact_old = fact_old;

    // Number of cells contained in the local average
    const Real denom = one / (Real) ((2 * radius + 1) * (2 * radius + 1) * (2 * radius + 1));

    // Capture radius for device
    int d_radius = radius;

    // NOTE: With more than one level we must explicitly fill the ghost cells of
    //       the averages.  An isolated fine patch has no neighboring box for the
    //       FillBoundary below to communicate with, while the fields do carry
    //       valid ghost data (filled from the coarse level), so we compute the
    //       averages there as well.  Where fine boxes do abut, the FillBoundary
    //       overwrites what we compute with the neighbor's valid data.
    // The reference indices and positions are set over the ghost cells the averages
    // compute (get_ng_fill(lev)), so a smaller region reaches no further than they do.
    const IntVect ng_fill = get_ng_fill(lev, amrex::max(radius, m_radius));

    //
    //----------------------------------------------------------
    // Averages for U,V,W,T,Qv
    //----------------------------------------------------------
    //
    for (int imf(0); imf < 5; ++imf) {

        int sm_index = 0;
        if (m_face.isLow()) {
            sm_index = m_geom[lev].Domain().smallEnd(dir);
        } else {
            sm_index = m_geom[lev].Domain().bigEnd(dir);
            if (imf < 3 && imf == dir) {
                sm_index += 1;
            }
        }

        const int normal_face_offset =
            (!m_face.isLow() && imf < 3 && imf == dir) ? 1 : 0;

        // Continue if no valid Qv pointer
        if (!fields[imf]) continue;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*fields[imf], TileNoZ()); mfi.isValid(); ++mfi) {
            Box pbx = mfi.growntilebox(ng_fill);

            if (m_face.isLow()) {
                if (mfi.validbox().smallEnd(dir) != sm_index ||
                    pbx.smallEnd(dir) != sm_index) {
                    continue;
                }
            } else {
                if (mfi.validbox().bigEnd(dir) != sm_index ||
                    pbx.bigEnd(dir) != sm_index) {
                    continue;
                }
            }

            pbx.setSmall(dir, sm_index); pbx.setBig(dir, sm_index);

            auto mf_arr = (m_rotate && imf != 2) ? rot_fields[imf]->const_array(mfi) :
                                                       fields[imf]->const_array(mfi);
            auto ma_arr = out[imf]->array(mfi);

            if (m_interp) {
                const auto plo   = geom.ProbLoArray();
                const auto dx    = geom.CellSizeArray();
                const auto dxInv = geom.InvCellSizeArray();
                const auto z_phys_arr = z_phys->const_array(mfi);
                auto x_pos_arr = x_pos->array(mfi);
                auto y_pos_arr = y_pos->array(mfi);
                auto z_pos_arr = z_pos->array(mfi);
                ParallelFor(pbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    ma_arr(i,j,k) *= d_fact_old;

                    Real met_h_zeta = Compute_h_zeta_AtCellCenter(i,j,k,dxInv,z_phys_arr);
                    for (int lk(-d_radius); lk <= (d_radius); ++lk) {
                      for (int lj(-d_radius); lj <= (d_radius); ++lj) {
                        for (int li(-d_radius); li <= (d_radius); ++li) {
                            Real interp{0};
                            Real xp = x_pos_arr(i+li,j+lj,k);
                            Real yp = y_pos_arr(i+li,j+lj,k);
                            Real zp = z_pos_arr(i+li,j+lj,k) + met_h_zeta*lk*dx[2];
                            trilinear_interp_T(xp, yp, zp, &interp, mf_arr, z_phys_arr, plo, dxInv, 1);
                            Real val = denom * interp * d_fact_new;
                            ma_arr(i,j,k) += val;
                        }
                      }
                    }
                });
            } else {
                auto k_arr = use_spatial_indices
                    ? k_indx->const_array(mfi) : Array4<const int>{};
                auto j_arr = j_indx ? j_indx->const_array(mfi) : Array4<const int> {};
                auto i_arr = i_indx ? i_indx->const_array(mfi) : Array4<const int> {};
                const Box k_box = use_spatial_indices
                    ? k_indx->fabbox(mfi.index()) : Box{};
                ParallelFor(pbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    const int ki = use_spatial_indices
                        ? max(k_box.smallEnd(0), min(k_box.bigEnd(0), i)) : i;
                    const int kj = use_spatial_indices
                        ? max(k_box.smallEnd(1), min(k_box.bigEnd(1), j)) : j;
                    const int kk = use_spatial_indices
                        ? max(k_box.smallEnd(2), min(k_box.bigEnd(2), k)) : k;
                    const int ref = (use_spatial_indices
                        ? k_arr(ki,kj,kk) : wall_normal_ref) + normal_face_offset;
                    int mi = i_arr ? i_arr(ki,kj,k) : i;
                    int mj = j_arr ? j_arr(ki,kj,k) : j;
                    int mk = k;
                    if (dir == 0) {
                        mi = ref;
                    } else if (dir == 1) {
                        mj = ref;
                    } else {
                        mk = ref;
                    }

                    ma_arr(i,j,k) *= d_fact_old;
                    for (int lk(mk-d_radius); lk <= (mk+d_radius); ++lk) {
                      for (int lj(mj-d_radius); lj <= (mj+d_radius); ++lj) {
                        for (int li(mi-d_radius); li <= (mi+d_radius); ++li) {
                            Real val = denom * mf_arr(li, lj, lk) * d_fact_new;
                            ma_arr(i,j,k) += val;
                        }
                      }
                    }
                });
            }
        } // MFiter

        // Fill the ghost cells we could not compute above
        //***********************************************************************************
        extrap_ghost_cells(*out[imf], ng_fill);

        // Fill interior ghost cells and any ghost cells outside a periodic domain
        //***********************************************************************************
        fill_planar_boundary(lev, *out[imf]);
    } // imf
}

/**
 * Function to compute average over local region.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::compute_region_averages (const int& lev)
{
    // Peel back the level
    auto& fields      = m_fields[lev];
    auto& rot_fields  = m_rot_fields[lev];
    auto& averages    = m_averages[lev];
    const auto & geom = m_geom[lev];

    auto& z_phys   = m_z_phys_nd[lev];
    auto& x_pos    = m_x_pos[lev];
    auto& y_pos    = m_y_pos[lev];
    auto& z_pos    = m_z_pos[lev];

    auto& i_indx   = m_i_indx[lev];
    auto& j_indx   = m_j_indx[lev];
    auto& k_indx   = m_k_indx[lev];

    const int dir = m_face.coordDir();
    // The non-terrain reference is constant on a level. Do not index the
    // cell-centered k-index FAB with an MFIter from a staggered velocity FAB;
    // distributed BoxArrays have the same box ordering but different valid
    // extents. Spatial index arrays are retained for terrain-normal cases.
    const bool fitted_terrain =
        (m_terrain_type == TerrainType::StaticFittedMesh) ||
        (m_terrain_type == TerrainType::MovingFittedMesh);
    const bool use_spatial_indices =
        m_norm_vec || (dir == 2 && fitted_terrain);
    if (!use_spatial_indices) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_k_indx[lev] != nullptr,
            "Region averaging requires a reference-index field.");
    }
    const int wall_normal_ref = use_spatial_indices ? 0 : m_k_indx[lev]->min(0);

    // Set factors for time averaging
    Real d_fact_new, d_fact_old;
    if (m_t_avg && m_t_init[lev]) {
        d_fact_new = m_fact_new;
        d_fact_old = m_fact_old;
    } else {
        d_fact_new = one;
        d_fact_old = zero;
    }

    // Number of cells contained in the local average
    const Real denom = one / (Real) m_ncell_region;

    // Capture radius for device
    int d_radius = m_radius;

    // NOTE: With more than one level we must explicitly fill the ghost cells of
    //       the averages.  An isolated fine patch has no neighboring box for the
    //       FillBoundary below to communicate with, while the fields do carry
    //       valid ghost data (filled from the coarse level), so we compute the
    //       averages there as well.  Where fine boxes do abut, the FillBoundary
    //       overwrites what we compute with the neighbor's valid data.
    const IntVect ng_fill = get_ng_fill(lev);

    //
    //----------------------------------------------------------
    // Averages for U,V,W,T,Qv
    //----------------------------------------------------------
    //
    compute_region_fields(lev, averages, d_radius, d_fact_new, d_fact_old);

    //
    //----------------------------------------------------------
    // Averages for virtual potential temperature
    //----------------------------------------------------------
    //
    if (fields[4]) // We have water vapor
    {
        int sm_index = 0;
        if (m_face.isLow()) {
            sm_index = m_geom[lev].Domain().smallEnd(dir);
        } else {
            sm_index = m_geom[lev].Domain().bigEnd(dir);
        }

        int iavg = 5;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*fields[4], TileNoZ()); mfi.isValid(); ++mfi) {
            Box pbx = mfi.growntilebox(ng_fill);

            if (m_face.isLow()) {
                if (mfi.validbox().smallEnd(dir) != sm_index ||
                    pbx.smallEnd(dir) != sm_index) {
                    continue;
                }
            } else {
                if (mfi.validbox().bigEnd(dir) != sm_index ||
                    pbx.bigEnd(dir) != sm_index) {
                    continue;
                }
            }

            pbx.setSmall(dir, sm_index); pbx.setBig(dir, sm_index);

            const Array4<Real const>& T_mf_arr = fields[3]->const_array(mfi);
            const Array4<Real const>& qv_mf_arr = (fields[4])? fields[4]->const_array(mfi) : Array4<const Real>{};
            const Array4<Real const>& qr_mf_arr = (fields[5])? fields[5]->const_array(mfi) : Array4<const Real>{};
            auto ma_arr   = averages[iavg]->array(mfi);

            if (m_interp) {
                const auto plo   = geom.ProbLoArray();
                const auto dx    = geom.CellSizeArray();
                const auto dxInv = geom.InvCellSizeArray();
                const auto z_phys_arr = z_phys->const_array(mfi);
                auto x_pos_arr = x_pos->array(mfi);
                auto y_pos_arr = y_pos->array(mfi);
                auto z_pos_arr = z_pos->array(mfi);
                ParallelFor(pbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    ma_arr(i,j,k) *= d_fact_old;

                    Real met_h_zeta = Compute_h_zeta_AtCellCenter(i,j,k,dxInv,z_phys_arr);
                    for (int lk(-d_radius); lk <= (d_radius); ++lk) {
                      for (int lj(-d_radius); lj <= (d_radius); ++lj) {
                        for (int li(-d_radius); li <= (d_radius); ++li) {
                            Real T_interp{0};
                            Real qv_interp{0};
                            Real xp = x_pos_arr(i+li,j+lj,k);
                            Real yp = y_pos_arr(i+li,j+lj,k);
                            Real zp = z_pos_arr(i+li,j+lj,k) + met_h_zeta*lk*dx[2];
                            trilinear_interp_T(xp, yp, zp, &T_interp,  T_mf_arr,  z_phys_arr, plo, dxInv, 1);
                            trilinear_interp_T(xp, yp, zp, &qv_interp, qv_mf_arr, z_phys_arr, plo, dxInv, 1);
                            Real vfac;
                            if (qr_mf_arr) {
                                // We also have liquid water
                                Real qr_interp{0};
                                trilinear_interp_T(x_pos_arr(i,j,k), y_pos_arr(i,j,k), z_pos_arr(i,j,k),
                                                   &qr_interp, qr_mf_arr, z_phys_arr, plo, dxInv, 1);
                                vfac = one + epsv*qv_interp - qr_interp;
                            } else {
                                vfac = one + epsv*qv_interp;
                            }
                            const Real mag = T_interp * vfac;
                            const Real val = denom * mag * d_fact_new;
                            ma_arr(i,j,k) += val;
                        }
                      }
                    }
                });
            } else {
                auto k_arr = use_spatial_indices
                    ? k_indx->const_array(mfi) : Array4<const int>{};
                auto j_arr = j_indx ? j_indx->const_array(mfi) : Array4<const int> {};
                auto i_arr = i_indx ? i_indx->const_array(mfi) : Array4<const int> {};
                const Box k_box = use_spatial_indices
                    ? k_indx->fabbox(mfi.index()) : Box{};
                ParallelFor(pbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    const int ki = use_spatial_indices
                        ? max(k_box.smallEnd(0), min(k_box.bigEnd(0), i)) : i;
                    const int kj = use_spatial_indices
                        ? max(k_box.smallEnd(1), min(k_box.bigEnd(1), j)) : j;
                    const int kk = use_spatial_indices
                        ? max(k_box.smallEnd(2), min(k_box.bigEnd(2), k)) : k;
                    const int ref = use_spatial_indices
                        ? k_arr(ki,kj,kk) : wall_normal_ref;
                    int mi = i_arr ? i_arr(ki,kj,k) : i;
                    int mj = j_arr ? j_arr(ki,kj,k) : j;
                    int mk = k;
                    if (dir == 0) {
                        mi = ref;
                    } else if (dir == 1) {
                        mj = ref;
                    } else {
                        mk = ref;
                    }

                    ma_arr(i,j,k) *= d_fact_old;
                    for (int lk(mk-d_radius); lk <= (mk+d_radius); ++lk) {
                      for (int lj(mj-d_radius); lj <= (mj+d_radius); ++lj) {
                        for (int li(mi-d_radius); li <= (mi+d_radius); ++li) {
                            Real vfac;
                            if (qr_mf_arr) {
                                // We also have liquid water
                                vfac = one + epsv*qv_mf_arr(li,lj,lk) - qr_mf_arr(li,lj,lk);
                            } else {
                                vfac = one + epsv*qv_mf_arr(li,lj,lk);
                            }
                            const Real mag = T_mf_arr(li,lj,lk) * vfac;
                            const Real val = denom * mag * d_fact_new;
                            ma_arr(i,j,k) += val;
                        }
                      }
                    }
                });
            }
        } // MFiter

        // Fill the ghost cells we could not compute above
        //***********************************************************************************
        extrap_ghost_cells(lev,iavg,ng_fill);

        // Fill interior ghost cells and any ghost cells outside a periodic domain
        //***********************************************************************************
        fill_planar_boundary(lev, *averages[iavg]);

    }
    else // copy temperature
    {
        int iavg   = m_navg - 4;
        IntVect ng = averages[iavg]->nGrowVect();
        MultiFab::Copy(*(averages[iavg]),*(averages[3]),0,0,1,ng);
    }

    //
    //----------------------------------------------------------
    // Averages for the tangential velocity magnitude
    //----------------------------------------------------------
    //
    {
        int sm_index = 0;
        if (m_face.isLow()) {
            sm_index = m_geom[lev].Domain().smallEnd(dir);
        } else {
            sm_index = m_geom[lev].Domain().bigEnd(dir);
        }

        const int imf_cc  = 3;
        const int imf     = 0;
        const int iavg    = m_navg - 3;
        const int iavg_xz = m_navg - 2;
        const int iavg_yz = m_navg - 1;

        const Real Vsg = m_Vsg[lev];

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
            Box pbx = mfi.growntilebox(ng_fill);

            if (m_face.isLow()) {
                if (mfi.validbox().smallEnd(dir) != sm_index ||
                    pbx.smallEnd(dir) != sm_index) {
                    continue;
                }
            } else {
                if (mfi.validbox().bigEnd(dir) != sm_index ||
                    pbx.bigEnd(dir) != sm_index) {
                    continue;
                }
            }

            pbx.setSmall(dir, sm_index); pbx.setBig(dir, sm_index);

            auto u_mf_arr = (m_rotate) ? rot_fields[imf  ]->const_array(mfi) :
                                             fields[imf  ]->const_array(mfi);
            auto v_mf_arr = (m_rotate) ? rot_fields[imf+1]->const_array(mfi) :
                                             fields[imf+1]->const_array(mfi);
            auto w_mf_arr = fields[imf+2]->const_array(mfi);
            auto ma_arr      = averages[iavg]->array(mfi);
            auto ma_xz_arr   = averages[iavg_xz]->array(mfi);
            auto ma_yz_arr   = averages[iavg_yz]->array(mfi);


            if (m_interp) {
                const auto plo   = geom.ProbLoArray();
                const auto dx    = geom.CellSizeArray();
                const auto dxInv = geom.InvCellSizeArray();
                const auto z_phys_arr = z_phys->const_array(mfi);
                auto x_pos_arr = x_pos->array(mfi);
                auto y_pos_arr = y_pos->array(mfi);
                auto z_pos_arr = z_pos->array(mfi);
                ParallelFor(pbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    ma_arr(i,j,k) *= d_fact_old;

                    Real met_h_zeta = Compute_h_zeta_AtCellCenter(i,j,k,dxInv,z_phys_arr);
                    for (int lk(-d_radius); lk <= (d_radius); ++lk) {
                      for (int lj(-d_radius); lj <= (d_radius); ++lj) {
                        for (int li(-d_radius); li <= (d_radius); ++li) {
                            Real u_interp{0};
                            Real v_interp{0};
                            Real xp = x_pos_arr(i+li,j+lj,k);
                            Real yp = y_pos_arr(i+li,j+lj,k);
                            Real zp = z_pos_arr(i+li,j+lj,k) + met_h_zeta*lk*dx[2];
                            trilinear_interp_T(xp, yp, zp, &u_interp, u_mf_arr, z_phys_arr, plo, dxInv, 1);
                            trilinear_interp_T(xp, yp, zp, &v_interp, v_mf_arr, z_phys_arr, plo, dxInv, 1);
                            const Real mag = std::sqrt(u_interp*u_interp + v_interp*v_interp + Vsg*Vsg);
                            Real val = denom * mag * d_fact_new;
                            ma_arr(i,j,k) += val;
                        }
                      }
                    }
                });
            } else {
                auto k_arr = use_spatial_indices
                    ? k_indx->const_array(mfi) : Array4<const int>{};
                auto j_arr = j_indx ? j_indx->const_array(mfi) : Array4<const int> {};
                auto i_arr = i_indx ? i_indx->const_array(mfi) : Array4<const int> {};
                const Box k_box = use_spatial_indices
                    ? k_indx->fabbox(mfi.index()) : Box{};
                ParallelFor(pbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    const int ki = use_spatial_indices
                        ? max(k_box.smallEnd(0), min(k_box.bigEnd(0), i)) : i;
                    const int kj = use_spatial_indices
                        ? max(k_box.smallEnd(1), min(k_box.bigEnd(1), j)) : j;
                    const int kk = use_spatial_indices
                        ? max(k_box.smallEnd(2), min(k_box.bigEnd(2), k)) : k;
                    const int ref = use_spatial_indices
                        ? k_arr(ki,kj,kk) : wall_normal_ref;
                    int mi = i_arr ? i_arr(ki,kj,k) : i;
                    int mj = j_arr ? j_arr(ki,kj,k) : j;
                    int mk = k;
                    if (dir == 0) {
                        mi = ref;
                    } else if (dir == 1) {
                        mj = ref;
                    } else {
                        mk = ref;
                    }

                    ma_arr(i,j,k) *= d_fact_old;

                    if (dir < 2) {
                        ma_xz_arr(i,j,k) *= d_fact_old;
                        ma_yz_arr(i,j,k) *= d_fact_old;
                    } else {
                        ma_xz_arr(i,j,k) = 0.0;
                        ma_yz_arr(i,j,k) = 0.0;
                    }
                    for (int lk(mk-d_radius); lk <= (mk+d_radius); ++lk) {
                      for (int lj(mj-d_radius); lj <= (mj+d_radius); ++lj) {
                        for (int li(mi-d_radius); li <= (mi+d_radius); ++li) {
                            const Real u_val = myhalf * (u_mf_arr(li,lj,lk) + u_mf_arr(li+1,lj  ,lk));
                            const Real v_val = myhalf * (v_mf_arr(li,lj,lk) + v_mf_arr(li  ,lj+1,lk));
                            const Real mag   = std::sqrt(u_val*u_val + v_val*v_val + Vsg*Vsg);
                            Real val = denom * mag * d_fact_new;
                            ma_arr(i,j,k) += val;

                            if (dir < 2) {
                                // averages for mean velocity on XZ and YZ planes
                                const Real w_val = myhalf * (w_mf_arr(li,lj,lk) + w_mf_arr(li,lj,lk+1));
                                const Real val_xz = std::sqrt(u_val*u_val + w_val*w_val + Vsg*Vsg);
                                const Real val_yz = std::sqrt(v_val*v_val + w_val*w_val + Vsg*Vsg);

                                ma_xz_arr(i,j,k) += denom * val_xz * d_fact_new;
                                ma_yz_arr(i,j,k) += denom * val_yz * d_fact_new;
                             }
                        }
                      }
                    }
                });
            }
        } // MFiter

        // Fill the ghost cells we could not compute above
        //***********************************************************************************
        extrap_ghost_cells(lev,iavg,ng_fill);

        // Fill interior ghost cells and any ghost cells outside a periodic domain
        //***********************************************************************************
        fill_planar_boundary(lev, *averages[iavg]);
        if (dir < 2) {
            fill_planar_boundary(lev, *averages[iavg_xz]);
            fill_planar_boundary(lev, *averages[iavg_yz]);
        }
    }

    // NOTE: Checking periodicity with the geom structure is not
    //       sufficient at higher levels. The BA may be contained
    //       within the domain and it's exterior ghost cells filled
    //       from interpolation; yet the domain BCs are periodic.

    // Need to fill ghost cells outside the domain if not periodic
    bool not_per_x = !(geom.periodicity().isPeriodic(0));
    bool not_per_y = !(geom.periodicity().isPeriodic(1));
    const bool per_x = geom.periodicity().isPeriodic(0);
    const bool per_y = geom.periodicity().isPeriodic(1);
    const bool per_z = geom.periodicity().isPeriodic(2);
    Box cc_bnd_bx  = (m_fields[lev][3]->boxArray()).minimalBox();
    Box domain     = geom.Domain();

    if (domain.contains(cc_bnd_bx) || (not_per_x || not_per_y)) {
        for (int iavg(0); iavg < m_navg; ++iavg) {
            IntVect ng = averages[iavg]->nGrowVect();

            // NOTE:  Level 0 spans the whole domain, but finer
            //        levels do not have such a restriction.
            //        For now, use the bounding box of the boxArray.

            // NOTE: The fields and averages have different indexing.
            //       The averages are: U/V/W/T/Qv/Tv/Umag_XY/Umag_XZ/Umag_YZ
            //       The fields   are: U/V/W/T/Qv/Qr
            //       We clip iavg at 3 since all the remaining data is CC

            int imf = min(iavg,3);

            // For a z face, tangential extrapolation follows the level's
            // actual BoxArray extent. Fine patches may occupy only part of
            // the domain, and their interior ghosts must remain untouched.
            Box bnd_bx = m_fields[lev][imf]->boxArray().minimalBox();

            // Domain box in the index type of the current source field.
            // This is the physical-domain skip extent, including the
            // high-side nodal offset for velocity fields.
            Box dom_bx = convert(domain, fields[imf]->boxArray().ixType());

            int sm_index = 0;
            if (m_face.isLow()) {
                sm_index = dom_bx.smallEnd(dir);
            } else {
                sm_index = dom_bx.bigEnd(dir);
            }
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(*fields[imf], TileNoZ()); mfi.isValid(); ++mfi) {
                Box vbx = mfi.validbox();
                Box pbx = mfi.tilebox();
                Box gpbx = mfi.growntilebox(ng);

                if (dom_bx.contains(gpbx)) {
                    continue;
                }

                if (m_face.isLow()) {
                    if (vbx.smallEnd(dir) != sm_index ||
                        pbx.smallEnd(dir) != sm_index) {
                        continue;
                    }
                    gpbx.setBig(dir, sm_index);
                } else {
                    if (vbx.bigEnd(dir) != sm_index ||
                        pbx.bigEnd(dir) != sm_index) {
                        continue;
                    }
                    gpbx.setSmall(dir, sm_index);
                }

                auto ma_arr = averages[iavg]->array(mfi);

                if (dir == 0) {
                    int j_lo = dom_bx.smallEnd(1); int j_hi = dom_bx.bigEnd(1);
                    int k_lo = dom_bx.smallEnd(2); int k_hi = dom_bx.bigEnd(2);

                    ParallelFor(gpbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                    {
                        // Periodic tangential ghosts were populated by the
                        // FillBoundary above. Leave them untouched; this
                        // kernel only supplies non-periodic ghost values.
                        if ((per_y && (j < j_lo || j > j_hi)) ||
                            (per_z && (k < k_lo || k > k_hi))) {
                            return;
                        }

                        int lj, lk;
                        lj = j  < j_lo ? j_lo : j;
                        lj = lj > j_hi ? j_hi : lj;
                        lk = k  < k_lo ? k_lo : k;
                        lk = lk > k_hi ? k_hi : lk;

                        ma_arr(i,j,k) = ma_arr(sm_index,lj,lk);
                    });
                } else if (dir == 1) {
                    int i_lo = dom_bx.smallEnd(0); int i_hi = dom_bx.bigEnd(0);
                    int k_lo = dom_bx.smallEnd(2); int k_hi = dom_bx.bigEnd(2);
                    ParallelFor(gpbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                    {
                        // Periodic tangential ghosts were populated by the
                        // FillBoundary above. Leave them untouched; this
                        // kernel only supplies non-periodic ghost values.
                        if ((per_x && (i < i_lo || i > i_hi)) ||
                            (per_z && (k < k_lo || k > k_hi))) {
                            return;
                        }

                        int li, lk;
                        li = i  < i_lo ? i_lo : i;
                        li = li > i_hi ? i_hi : li;
                        lk = k  < k_lo ? k_lo : k;
                        lk = lk > k_hi ? k_hi : lk;

                        ma_arr(i,j,k) = ma_arr(li,sm_index,lk);
                    });
                } else {
                    int i_lo = bnd_bx.smallEnd(0); int i_hi = bnd_bx.bigEnd(0);
                    int j_lo = bnd_bx.smallEnd(1); int j_hi = bnd_bx.bigEnd(1);
                    ParallelFor(gpbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                    {
                        // Periodic tangential ghosts were populated by the
                        // FillBoundary above. Leave them untouched; this
                        // kernel only supplies non-periodic ghost values.
                        if ((per_x && (i < i_lo || i > i_hi)) ||
                            (per_y && (j < j_lo || j > j_hi))) {
                            return;
                        }

                        int li, lj;
                        li = i  < i_lo ? i_lo : i;
                        li = li > i_hi ? i_hi : li;
                        lj = j  < j_lo ? j_lo : j;
                        lj = lj > j_hi ? j_hi : lj;

                        ma_arr(i,j,k) = ma_arr(li,lj,sm_index);
                    });
                }
            } // MFiter
        } // iavg
    } // Not periodic
}

/**
 * Function to compute average over an EB surface.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::compute_eb_averages (const int& lev)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_face.coordDir() == 2,
        "EB MOST averaging currently supports only z faces.");
    AMREX_ALWAYS_ASSERT(m_eb_vec[lev] != nullptr);

    // Peel back the level
    auto& fields      = m_fields[lev];
    auto& averages    = m_averages[lev];
    auto& plane_average = m_plane_average[lev];

    // Get EB data
    const auto& cc_flags = m_eb_vec[lev]->get_const_factory()->getMultiEBCellFlagFab();
    auto cc_afrac = m_eb_vec[lev]->get_const_factory()->getAreaFrac();
    const auto& cc_bnorm = m_eb_vec[lev]->get_const_factory()->getBndryNormal();
    const auto& u_vfrac = m_eb_vec[lev]->get_u_const_factory()->getVolFrac();
    const auto& v_vfrac = m_eb_vec[lev]->get_v_const_factory()->getVolFrac();
    const auto& w_vfrac = m_eb_vec[lev]->get_w_const_factory()->getVolFrac();

    // Get geometry for cell sizes
    auto const& dx_arr = m_geom[lev].CellSizeArray();
    Real dx = dx_arr[0];
    Real dy = dx_arr[1];
    Real dz = dx_arr[2];

    // Set factors for time averaging
    Real d_fact_new, d_fact_old;
    if (m_t_avg && m_t_init[lev]) {
        d_fact_new = m_fact_new;
        d_fact_old = m_fact_old;
    } else {
        d_fact_new = one;
        d_fact_old = zero;
    }

    // GPU array to accumulate averages into
    Gpu::DeviceVector<Real> pavg(plane_average.size(), zero);
    Real* plane_avg = pavg.data();

    // Vectors for normalization and buffer storage
    Vector<Real> denom(plane_average.size(),zero);
    Vector<Real> val_old(plane_average.size(),zero);

    //
    //----------------------------------------------------------
    // Averages for U, V, and tangential velocity (in local coordinate)
    //----------------------------------------------------------
    //
    {
        denom[0]   = one / m_total_bndry_area[lev][0];
        val_old[0] = plane_average[0]*d_fact_old;
        denom[1]   = one / m_total_bndry_area[lev][1];
        val_old[1] = plane_average[1]*d_fact_old;

        int iavg = m_navg - 3;  // Tangential velocity magnitude
        denom[iavg]   = one / m_total_bndry_area[lev][iavg];
        val_old[iavg] = plane_average[iavg]*d_fact_old;

        const Real Vsg = m_Vsg[lev]; // Subgrid scale velocity

        //
        // NOTE: deliberately not threaded.  The body is a pure reduction into the shared
        //       plane_avg entries, and on the host Gpu::deviceReduceSum is an unordered
        //       "#pragma omp atomic" add.  Threading it would make the surface-layer averages
        //       -- and through them the surface fluxes -- depend on thread scheduling in the
        //       last bits.  See the same note in PlaneAverage::compute_averages.
        //
        //       It is not tiled either.  Tiles that split a box in x would add each of its rows
        //       in pieces, so the sums would change in their last bits with the tile size;
        //       whole boxes keep the order of an untiled run.
        //
        for (MFIter mfi(*fields[3]); mfi.isValid(); ++mfi) {
            const auto& flag = cc_flags[mfi];

            // Skip boxes that are not singlevalued (MultiCutFab only has data for singlevalued boxes)
            if (flag.getType() != FabType::singlevalued) continue;

            Box bx = mfi.tilebox();  // Full 3D box

            // Get EB arrays
            auto const flag_arr = flag.const_array();
            auto const afrac_x = cc_afrac[0]->const_array(mfi);
            auto const afrac_y = cc_afrac[1]->const_array(mfi);
            auto const afrac_z = cc_afrac[2]->const_array(mfi);
            auto const bnorm_arr = cc_bnorm.const_array(mfi);
            auto const u_vf_arr = u_vfrac.const_array(mfi);
            auto const v_vf_arr = v_vfrac.const_array(mfi);
            auto const w_vf_arr = w_vfrac.const_array(mfi);

            // Get velocity arrays
            auto const u_arr = fields[0]->const_array(mfi);
            auto const v_arr = fields[1]->const_array(mfi);
            auto const w_arr = fields[2]->const_array(mfi);

            ParallelFor(Gpu::KernelInfo().setReduction(true), bx, [=]
            AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
            {
                Real val_u = zero;
                Real val_v = zero;
                Real val_mag = zero;
                // Area-weighted averaging over cut cells at any k
                if (flag_arr(i,j,k).isSingleValued()) {
                    // Compute area from face-centered area fractions
                    Real axm = afrac_x(i  ,j  ,k  );
                    Real axp = afrac_x(i+1,j  ,k  );
                    Real aym = afrac_y(i  ,j  ,k  );
                    Real ayp = afrac_y(i  ,j+1,k  );
                    Real azm = afrac_z(i  ,j  ,k  );
                    Real azp = afrac_z(i  ,j  ,k+1);

                    Real adx = (axm - axp) * dy * dz;
                    Real ady = (aym - ayp) * dx * dz;
                    Real adz = (azm - azp) * dx * dy;

                    Real area = std::sqrt(adx*adx + ady*ady + adz*adz);

                    // Volume-weighted interpolation of velocities to cell center
                    Real vf_u_lo = u_vf_arr(i,j,k);
                    Real vf_u_hi = u_vf_arr(i+1,j,k);
                    Real sum_vf_u = vf_u_lo + vf_u_hi;
                    Real u_cc = (sum_vf_u > zero) ? (u_arr(i,j,k)*vf_u_lo + u_arr(i+1,j,k)*vf_u_hi) / sum_vf_u : zero;

                    Real vf_v_lo = v_vf_arr(i,j,k);
                    Real vf_v_hi = v_vf_arr(i,j+1,k);
                    Real sum_vf_v = vf_v_lo + vf_v_hi;
                    Real v_cc = (sum_vf_v > zero) ? (v_arr(i,j,k)*vf_v_lo + v_arr(i,j+1,k)*vf_v_hi) / sum_vf_v : zero;

                    Real vf_w_lo = w_vf_arr(i,j,k);
                    Real vf_w_hi = w_vf_arr(i,j,k+1);
                    Real sum_vf_w = vf_w_lo + vf_w_hi;
                    Real w_cc = (sum_vf_w > zero) ? (w_arr(i,j,k)*vf_w_lo + w_arr(i,j,k+1)*vf_w_hi) / sum_vf_w : zero;

                    // Get normal vector components
                    Real nx = bnorm_arr(i,j,k,0);
                    Real ny = bnorm_arr(i,j,k,1);
                    Real nz = bnorm_arr(i,j,k,2);

                    // Compute tangential velocity components
                    Real v_dot_n = u_cc*nx + v_cc*ny + w_cc*nz;
                    Real u_tangent = u_cc - v_dot_n * nx;
                    Real v_tangent = v_cc - v_dot_n * ny;
                    Real mag = std::sqrt(u_tangent*u_tangent + v_tangent*v_tangent + Vsg*Vsg);

                    // Area-weighted sum
                    val_u = u_tangent * area;
                    val_v = v_tangent * area;
                    val_mag = mag * area;
                }
                // The reduction is collective across the active GPU block.
                Gpu::deviceReduceSum(&plane_avg[0], val_u, handler);
                Gpu::deviceReduceSum(&plane_avg[1], val_v, handler);
                Gpu::deviceReduceSum(&plane_avg[iavg], val_mag, handler);
            });
        }
    }

    //
    //----------------------------------------------------------
    // Averages for T,Qv (cell-centered scalars)
    //----------------------------------------------------------
    //
    for (int imf(3); imf < 5; ++imf) {

        // Continue if no valid Qv pointer
        if (!fields[imf]) continue;

        denom[imf]   = one / m_total_bndry_area[lev][imf];
        val_old[imf] = plane_average[imf]*d_fact_old;

        //
        // NOTE: deliberately not threaded.  The body is a pure reduction into the shared
        //       plane_avg entries, and on the host Gpu::deviceReduceSum is an unordered
        //       "#pragma omp atomic" add.  Threading it would make the surface-layer averages
        //       -- and through them the surface fluxes -- depend on thread scheduling in the
        //       last bits.  See the same note in PlaneAverage::compute_averages.
        //
        //       It is not tiled either.  Tiles that split a box in x would add each of its rows
        //       in pieces, so the sums would change in their last bits with the tile size;
        //       whole boxes keep the order of an untiled run.
        //
        for (MFIter mfi(*fields[imf]); mfi.isValid(); ++mfi) {
            const auto& flag = cc_flags[mfi];

            // Skip boxes that are not singlevalued (MultiCutFab only has data for singlevalued boxes)
            if (flag.getType() != FabType::singlevalued) continue;

            Box bx = mfi.tilebox();  // Full 3D box
            auto const flag_arr = flag.const_array();
            auto const afrac_x = cc_afrac[0]->const_array(mfi);
            auto const afrac_y = cc_afrac[1]->const_array(mfi);
            auto const afrac_z = cc_afrac[2]->const_array(mfi);
            auto const mf_arr = fields[imf]->const_array(mfi);

            ParallelFor(Gpu::KernelInfo().setReduction(true), bx, [=]
            AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
            {
                Real val = zero;
                // Area-weighted averaging over cut cells at any k
                if (flag_arr(i,j,k).isSingleValued()) {
                    // Compute area from face-centered area fractions
                    Real axm = afrac_x(i  ,j  ,k  );
                    Real axp = afrac_x(i+1,j  ,k  );
                    Real aym = afrac_y(i  ,j  ,k  );
                    Real ayp = afrac_y(i  ,j+1,k  );
                    Real azm = afrac_z(i  ,j  ,k  );
                    Real azp = afrac_z(i  ,j  ,k+1);

                    Real adx = (axm - axp) * dy * dz;
                    Real ady = (aym - ayp) * dx * dz;
                    Real adz = (azm - azp) * dx * dy;

                    Real area = std::sqrt(adx*adx + ady*ady + adz*adz);

                    val = mf_arr(i,j,k) * area;
                }
                Gpu::deviceReduceSum(&plane_avg[imf], val, handler);
            });
        }
    }

    //
    //------------------------------------------------------------------------
    // Averages for virtual potential temperature
    //------------------------------------------------------------------------
    //
    if (fields[4]) // We have water vapor
    {
        int iavg = 5;
        denom[iavg]   = one / m_total_bndry_area[lev][iavg];
        val_old[iavg] = plane_average[iavg]*d_fact_old;

        //
        // NOTE: deliberately not threaded.  The body is a pure reduction into the shared
        //       plane_avg entries, and on the host Gpu::deviceReduceSum is an unordered
        //       "#pragma omp atomic" add.  Threading it would make the surface-layer averages
        //       -- and through them the surface fluxes -- depend on thread scheduling in the
        //       last bits.  See the same note in PlaneAverage::compute_averages.
        //
        //       It is not tiled either.  Tiles that split a box in x would add each of its rows
        //       in pieces, so the sums would change in their last bits with the tile size;
        //       whole boxes keep the order of an untiled run.
        //
        for (MFIter mfi(*fields[4]); mfi.isValid(); ++mfi)
        {
            const auto& flag = cc_flags[mfi];

            // Skip boxes that are not singlevalued (MultiCutFab only has data for singlevalued boxes)
            if (flag.getType() != FabType::singlevalued) continue;

            Box bx = mfi.tilebox();  // Full 3D box
            auto const flag_arr = flag.const_array();
            auto const afrac_x = cc_afrac[0]->const_array(mfi);
            auto const afrac_y = cc_afrac[1]->const_array(mfi);
            auto const afrac_z = cc_afrac[2]->const_array(mfi);

            const Array4<Real const> T_mf_arr  = fields[3]->const_array(mfi);
            const Array4<Real const> qv_mf_arr = fields[4]->const_array(mfi);
            const Array4<Real const> qr_mf_arr = (fields[5]) ? fields[5]->const_array(mfi) :
                                                                Array4<const Real> {};

            ParallelFor(Gpu::KernelInfo().setReduction(true), bx, [=]
            AMREX_GPU_DEVICE(int i, int j, int k, Gpu::Handler const& handler) noexcept
            {
                Real val = zero;
                if (flag_arr(i,j,k).isSingleValued()) {
                    // Compute area from face-centered area fractions
                    Real axm = afrac_x(i  ,j  ,k  );
                    Real axp = afrac_x(i+1,j  ,k  );
                    Real aym = afrac_y(i  ,j  ,k  );
                    Real ayp = afrac_y(i  ,j+1,k  );
                    Real azm = afrac_z(i  ,j  ,k  );
                    Real azp = afrac_z(i  ,j  ,k+1);

                    Real adx = (axm - axp) * dy * dz;
                    Real ady = (aym - ayp) * dx * dz;
                    Real adz = (azm - azp) * dx * dy;

                    Real area = std::sqrt(adx*adx + ady*ady + adz*adz);

                    Real vfac;
                    if (qr_mf_arr) {
                        // We also have liquid water
                        vfac = one + epsv*qv_mf_arr(i,j,k) - qr_mf_arr(i,j,k);
                    } else {
                        vfac = one + epsv*qv_mf_arr(i,j,k);
                    }
                    val = T_mf_arr(i,j,k) * vfac * area;
                }
                Gpu::deviceReduceSum(&plane_avg[iavg], val, handler);
            });
        }
    }
    else // copy temperature
    {
        int iavg    = m_navg - 4;
        denom[iavg] = one / m_total_bndry_area[lev][iavg];
        // Dry virtual temperature shares temperature's filtered history.
        val_old[iavg] = val_old[3];
        Gpu::copy(Gpu::deviceToDevice, pavg.begin() + 3, pavg.begin() + 4,
                  pavg.begin() + iavg);
    }

    // Copy to host and sum across procs
    Gpu::copy(Gpu::deviceToHost, pavg.begin(), pavg.end(), plane_average.begin());
    ParallelDescriptor::ReduceRealSum(plane_average.data(), plane_average.size());

    // Normalize by total area and apply time averaging
    for (int iavg(0); iavg < m_navg; ++iavg){
        plane_average[iavg] *= denom[iavg]*d_fact_new;
        plane_average[iavg] += val_old[iavg];
        averages[iavg]->setVal(plane_average[iavg]);
    }
}

/**
 * Function to write the K indices to text file.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::write_k_indices (const int& lev)
{
    // Peel back the level
    auto& fields   = m_fields[lev];
    auto& k_indx   = m_k_indx[lev];

    // MFIter on CC
    int imf_cc = 3;

    std::ofstream ofile;
    ofile.open ("MOST_k_indices_" + std::to_string(m_face) + ".txt");
    ofile << "K indices used to compute averages via MOSTAverages class:\n";

    const int dir = m_face.coordDir();
    int sm_index;
    if (m_face.isLow()) {
        sm_index = m_geom[lev].Domain().smallEnd(dir);
    } else {
        sm_index = m_geom[lev].Domain().bigEnd(dir);
    }

    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box pbx = mfi.tilebox();

        if (m_face.isLow()) {
            if (mfi.validbox().smallEnd(dir) != sm_index ||
                pbx.smallEnd(dir) != sm_index) {
                continue;
            }
        } else {
            if (mfi.validbox().bigEnd(dir) != sm_index ||
                pbx.bigEnd(dir) != sm_index) {
                continue;
            }
        }

        pbx.setSmall(dir, sm_index); pbx.setBig(dir, sm_index);

        int il = pbx.smallEnd(0); int iu = pbx.bigEnd(0);
        int jl = pbx.smallEnd(1); int ju = pbx.bigEnd(1);
        int kl = pbx.smallEnd(2); int ku = pbx.bigEnd(2);

        auto k_arr = k_indx->array(mfi);
        for (int k(kl); k <= ku; ++k) {
            for (int j(jl); j <= ju; ++j) {
                for (int i(il); i <= iu; ++i) {
                    if (dir == 0) {
                        ofile << "(J,K): " << "(" << j << "," << k << ")" << "\n";
                    } else if (dir == 1) {
                        ofile << "(I,K): " << "(" << i << "," << k << ")" << "\n";
                    } else {
                        ofile << "(I,J): " << "(" << i << "," << j << ")" << "\n";
                    }
                    ofile << "K_ind: "
                        << k_arr(i,j,k) << "\n";
                    ofile << "\n";
                }
            }
        }
    }
    ofile.close();
}


/**
 * Function to write I,J,K indices to text file.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::write_norm_indices (const int& lev)
{
    // Peel back the level
    auto& fields   = m_fields[lev];
    auto& k_indx   = m_k_indx[lev];
    auto& j_indx   = m_j_indx[lev];
    auto& i_indx   = m_i_indx[lev];

    // MFIter on CC
    int imf_cc = 3;

    std::ofstream ofile;
    ofile.open ("MOST_ijk_indices_" + std::to_string(m_face) + ".txt");
    ofile << "IJK indices used to compute averages via MOSTAverages class:\n";

    const int dir = m_face.coordDir();
    int sm_index;
    if (m_face.isLow()) {
        sm_index = m_geom[lev].Domain().smallEnd(dir);
    } else {
        sm_index = m_geom[lev].Domain().bigEnd(dir);
    }

    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box pbx = mfi.tilebox();

        if (m_face.isLow()) {
            if (mfi.validbox().smallEnd(dir) != sm_index ||
                pbx.smallEnd(dir) != sm_index) {
                continue;
            }
        } else {
            if (mfi.validbox().bigEnd(dir) != sm_index ||
                pbx.bigEnd(dir) != sm_index) {
                continue;
            }
        }

        pbx.setSmall(dir, sm_index); pbx.setBig(dir, sm_index);

       int il = pbx.smallEnd(0); int iu = pbx.bigEnd(0);
       int jl = pbx.smallEnd(1); int ju = pbx.bigEnd(1);
       int kl = pbx.smallEnd(2); int ku = pbx.bigEnd(2);

        auto k_arr = k_indx->array(mfi);
        auto j_arr = j_indx ? j_indx->array(mfi) : Array4<int> {};
        auto i_arr = i_indx ? i_indx->array(mfi) : Array4<int> {};

        for (int k(kl); k <= ku; ++k) {
            for (int j(jl); j <= ju; ++j) {
                for (int i(il); i <= iu; ++i) {
                    ofile << "(I1,J1,K1): " << "(" << i << "," << j << "," << k << ")" << "\n";

                    // This diagnostic reports the cell-centered reference used
                    // for the CC fields.  The high-face +1 adjustment applies
                    // only to the face-centered velocity normal to the wall.
                    const int ref = k_arr(i,j,k);
                    int im = i_arr ? i_arr(i,j,k) : i;
                    int jm = j_arr ? j_arr(i,j,k) : j;
                    int km = k;
                    if (dir == 0) {
                        im = ref;
                    } else if (dir == 1) {
                        jm = ref;
                    } else {
                        km = ref;
                    }

                    ofile << "(I2,J2,K2): "
                        << "(" << im << "," << jm << "," << km << ")" << "\n";
                    ofile << "\n";
                }
            }
        }
    }
    ofile.close();
}


/**
 * Function to write X & Z positions to text file.
 *
 * @param[in] lev Current level
 * @param[in] j Index in y-dir
 */
void
MOSTAverage::write_xz_positions (const int& lev,
                                 const int& j)
{
    // Peel back the level
    auto& fields   = m_fields[lev];
    auto& x_pos_mf = m_x_pos[lev];
    auto& z_pos_mf = m_z_pos[lev];

    // MFIter on CC
    int imf_cc = 3;

    int klo = m_geom[lev].Domain().smallEnd(2);

    std::ofstream ofile;
    ofile.open ("MOST_xz_positions.txt");

    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box pbx = mfi.tilebox();

        if(pbx.smallEnd(2) != klo) { continue; }

        pbx.makeSlab(2,klo);

        int il = pbx.smallEnd(0); int iu = pbx.bigEnd(0);

        auto x_pos_arr  = x_pos_mf->array(mfi);
        auto z_pos_arr  = z_pos_mf->array(mfi);

        int k = 0;
        for (int i(il); i <= iu; ++i)
            ofile << x_pos_arr(i,j,k) << ' ' << z_pos_arr(i,j,k) << "\n";
    }
    ofile.close();
}


/**
 * Function to write averages to text file.
 *
 * @param[in] lev Current level
 */
void
MOSTAverage::write_averages (const int& lev)
{
    // Peel back the level
    auto& fields   = m_fields[lev];
    auto& averages = m_averages[lev];

    // MFIter on CC
    int imf_cc = 3;


    int navg = m_navg - 1;

    std::ofstream ofile;
    ofile.open (std::string("MOST_averages_" + std::to_string(m_face) + ".txt"));
    ofile << "Averages computed via MOSTAverages class:\n";

    const int dir = m_face.coordDir();
    int sm_index;
    if (m_face.isLow()) {
        sm_index = m_geom[lev].Domain().smallEnd(dir);
    } else {
        sm_index = m_geom[lev].Domain().bigEnd(dir);
    }

    for (MFIter mfi(*fields[imf_cc], TileNoZ()); mfi.isValid(); ++mfi) {
        Box pbx = mfi.tilebox();

        if (m_face.isLow()) {
        if (mfi.validbox().smallEnd(dir) != sm_index ||
            pbx.smallEnd(dir) != sm_index) {
                continue;
            }
        } else {
        if (mfi.validbox().bigEnd(dir) != sm_index ||
            pbx.bigEnd(dir) != sm_index) {
                continue;
            }
        }

        pbx.setSmall(dir, sm_index); pbx.setBig(dir, sm_index);

        int il = pbx.smallEnd(0); int iu = pbx.bigEnd(0);
        int jl = pbx.smallEnd(1); int ju = pbx.bigEnd(1);
        int kl = pbx.smallEnd(2); int ku = pbx.bigEnd(2);

        for (int k(kl); k <= ku; ++k) {
            for (int j(jl); j <= ju; ++j) {
                for (int i(il); i <= iu; ++i) {
                    if (dir == 0) {
                        ofile << "(J,K): " << "(" << j << "," << k << ")" << "\n";
                    } else if (dir == 1) {
                        ofile << "(I,K): " << "(" << i << "," << k << ")" << "\n";
                    } else {
                        ofile << "(I,J): " << "(" << i << "," << j << ")" << "\n";
                    }

                    for (int iavg(0); iavg <= navg; ++iavg) {
                        auto mf_arr = averages[iavg]->array(mfi);
                        ofile << "iavg val: "
                            << iavg << ' '
                            << mf_arr(i,j,k) << "\n";
                    }
                    ofile << "\n";
                }
            }
        }
    }
    ofile.close();
}
