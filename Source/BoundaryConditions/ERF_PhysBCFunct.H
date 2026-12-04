#ifndef ERF_PhysBCFunct_H_
#define ERF_PhysBCFunct_H_

#include <AMReX_Config.H>

#include <AMReX_BCRec.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ArrayLim.H>
#include <AMReX_FilCC_C.H>
#include <AMReX_FilND_C.H>
#include <AMReX_FilFC_C.H>
#include "AMReX_TypeTraits.H"
#include "AMReX_Orientation.H"

#include <ERF_ReadBndryPlanes.H>
#include <ERF_TimeInterpolatedData.H>
#include <ERF_IndexDefines.H>
#include <ERF_DataStruct.H>
#include <ERF_EddyViscosity.H>
#include <ERF_TerrainMetrics.H>
#include <ERF_InflowProfile.H>

/**
 * Make the ghost cells below the bottom of the domain agree between boxes.
 *
 * On a terrain-fitted mesh the zero-gradient condition at the bottom is corrected
 * by the slope of the terrain times the lateral gradient of the variable at the
 * first cell (impose_vertical_*_bcs).  Each box computes that for its own ghost
 * cells, and in the outermost ring of its lateral ghost cells the gradient can
 * only be one-sided, so the same ghost cell below the ground holds different
 * values in different boxes.  The fill of a finer level copies ghost cells of
 * this level, taking whichever box's copy it meets, so the finer level then
 * depends on the box decomposition.
 *
 * This replaces every ghost cell below the domain with the value computed by the
 * box whose valid columns contain it (or, outside the domain laterally, the box
 * at that boundary), where the lateral stencil is always centered.  Values in the
 * owning box are unchanged.  The layout of the owning slabs is cached.
 */
struct BelowGroundGhostSync
{
    void operator() (amrex::MultiFab& mf, int icomp, int ncomp,
                     const amrex::IntVect& nghost, const amrex::Geometry& geom);

private:
    amrex::BoxArray            m_src_ba;
    amrex::DistributionMapping m_src_dm;
    amrex::IntVect             m_nghost;
    amrex::BoxArray            m_slab_ba;
    amrex::DistributionMapping m_slab_dm;
    amrex::Vector<int>         m_src_index;   // the box of mf each slab lies under
};

class ERFPhysBCFunct_cons
{
public:
    /**
     * Construct the conserved-variable physical boundary-condition functor.
     *
     * @param[in] lev level index
     * @param[in] geom geometry for the level
     * @param[in] domain_bcs_type host boundary-condition records
     * @param[in] domain_bcs_type_d device boundary-condition records
     * @param[in] bc_extdir_vals external Dirichlet values for boundary faces
     * @param[in] bc_neumann_vals Neumann values for boundary faces
     * @param[in] terrain_type terrain type for the level
     * @param[in] mapfac_lev map-factor MultiFabs for the level
     * @param[in] z_phys_nd nodal physical height MultiFab
     * @param[in] use_real_bcs whether real-data boundary conditions are active
     * @param[in] th_bc_data optional theta boundary data (one profile in z)
     * @param[in] th_file_face per face: 0 the face's theta is not th_bc_data, 1 th_bc_data
     *            holds rho*theta for that face, 2 it holds theta
     */
    ERFPhysBCFunct_cons (const int lev,
                         const amrex::Geometry& geom, const amrex::Vector<amrex::BCRec>& domain_bcs_type,
                         const amrex::Gpu::DeviceVector<amrex::BCRec>& domain_bcs_type_d,
                         amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_extdir_vals,
                         amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_neumann_vals,
                         const TerrainType& terrain_type,
                         amrex::Vector<std::unique_ptr<amrex::MultiFab>>& mapfac_lev,
                         std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                         const bool use_real_bcs,
                         amrex::Real* th_bc_data,
                         const amrex::Array<int,AMREX_SPACEDIM*2>& th_file_face)
        : m_lev(lev), m_geom(geom),
          m_domain_bcs_type(domain_bcs_type),
          m_domain_bcs_type_d(domain_bcs_type_d),
          m_bc_extdir_vals(bc_extdir_vals),
          m_bc_neumann_vals(bc_neumann_vals),
          m_terrain_type(terrain_type),
          m_z_phys_nd(z_phys_nd.get()),
          m_use_real_bcs(use_real_bcs),
          m_th_bc_data(th_bc_data)
    {
        m_mapfac_x = mapfac_lev[MapFacType::m_x].get();
        m_mapfac_y = mapfac_lev[MapFacType::m_y].get();
        for (int ori = 0; ori < 2*AMREX_SPACEDIM; ++ori) { m_th_file_face[ori] = th_file_face[ori]; }
    }

    /**
     * Destroy the conserved-variable physical boundary-condition functor.
     */
    ~ERFPhysBCFunct_cons () {}

    /** Terrain-following inflow profiles per face (xlo.inflow_profile), owned by ERF */
    void set_inflow_profiles (const amrex::Array<InflowProfile,2*AMREX_SPACEDIM>* profiles) { m_inflow_profiles = profiles; }

    /**
     * The lateral faces of a pseudo-incompressible level that give a primitive inflow theta.
     * There the constraint holds rho*theta at rho0*theta0, so the ghost cells where the flow
     * enters take rho = (rho*theta)_interior / theta_in, and every given value is made
     * conserved with that density (#5265).
     *
     * @param[in] face  per face: 0 not such a face, 1 inflow, 2 inflow_outflow
     * @param[in] theta per face: the given theta (<face>.theta), unless the face's theta comes
     *                  from th_bc_data (th_file_face 2)
     */
    void set_pi_inflow_faces (const amrex::GpuArray<int,AMREX_SPACEDIM*2>& face,
                              const amrex::GpuArray<amrex::Real,AMREX_SPACEDIM*2>& theta)
    {
        m_pi_inflow_face  = face;
        m_pi_inflow_theta = theta;
    }

    /**
     * The base state of this level. Its ghost cells outside a lateral face that extrapolates
     * (foextrap, open, hoextrap, and inflow_outflow where the flow leaves) are rebuilt at the
     * ghost cell's own height (ERFPhysBCFunct_base), and the conserved state there is
     * extrapolated as a perturbation from it: see impose_lateral_cons_pert_extrap.
     */
    void set_base_state (const amrex::MultiFab* base_state) { m_base_state = base_state; }

    /** Per component and for the density, the lateral faces (bits by orientation) to carry
     *  the perturbation across in impose_lateral_cons_pert_extrap */
    struct PertExtrapFaces {
        enum { none = 0, order0, linear, upwind };
        amrex::GpuArray<int,AMREX_SPACEDIM*2> rho_type{};  // the density's condition per face
        amrex::GpuArray<int,AMREX_SPACEDIM*2> mode{};      // the extrapolation per face
        amrex::GpuArray<int,NVAR_max> comp{};              // per component, the faces it shares
    };

    /**
     * The faces impose_lateral_cons_pert_extrap carries the perturbation across, for the
     * components icomp to icomp+ncomp-1.
     *
     * @param[in] icomp starting component
     * @param[in] ncomp number of components
     */
    PertExtrapFaces pert_extrap_faces (int icomp, int ncomp) const;

    /**
     * Make the extrapolations a foextrap, open or hoextrap lateral face (or an inflow_outflow face
     * where the flow leaves) leaves in its ghost cells perturbations from the base state there
     * rather than full values.
     *
     * @param[in,out] dest_arr cell-centered data, its lateral ghost cells already filled
     * @param[in]     base_arr base state on the same box, its lateral ghost cells filled
     * @param[in]     xvel_arr x-velocity, which decides where the flow leaves an inflow_outflow face
     * @param[in]     yvel_arr y-velocity, likewise
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     icomp    starting component
     * @param[in]     ncomp    number of components
     * @param[in]     ng       number of ghost cells
     * @param[in]     faces    the faces to carry the perturbation across (pert_extrap_faces)
     */
    void impose_lateral_cons_pert_extrap (const amrex::Array4<amrex::Real>& dest_arr,
                                          const amrex::Array4<amrex::Real const>& base_arr,
                                          const amrex::Array4<amrex::Real const>& xvel_arr,
                                          const amrex::Array4<amrex::Real const>& yvel_arr,
                                          const amrex::Box& bx, const amrex::Box& domain,
                                          int icomp, int ncomp, amrex::IntVect ng,
                                          const PertExtrapFaces& faces);

    /** Overwrite the lateral ghost cells of profiled inflow faces (theta, tke) */
    void impose_inflow_profile_cons (const amrex::Array4<amrex::Real>& dest_arr,
                                     const amrex::Array4<amrex::Real const>& xvel_arr,
                                     const amrex::Array4<amrex::Real const>& yvel_arr,
                                     const amrex::Array4<amrex::Real const>& z_nd,
                                     const amrex::Box& bx, const amrex::Box& domain,
                                     int icomp, int ncomp);

   /**
    * Impose physical boundary conditions at domain boundaries
    *
    * @param[in,out] mf                    conserved-variable MultiFab to be filled
    * @param[in]     xvel                  x-velocity MultiFab used by upwind boundary conditions
    * @param[in]     yvel                  y-velocity MultiFab used by upwind boundary conditions
    * @param[in]     icomp                 starting component for conserved variables
    * @param[in]     ncomp                 number of components for conserved variables
    * @param[in]     nghost                number of ghost cells to be filled for conserved variables
    * @param[in]     time                  time at which the data should be filled
    * @param[in]     bccomp_cons           index into m_domain_bcs_type for conserved variables
    * @param[in]     do_fb                 whether to fill periodic/interior ghost cells first
    * @param[in]     do_terrain_adjustment whether to apply terrain-aware Neumann adjustments
    */
    void operator() (amrex::MultiFab& mf, amrex::MultiFab& xvel, amrex::MultiFab& yvel,
                     int icomp, int ncomp, amrex::IntVect const& nghost,
                     const double time, int bccomp_cons, bool do_fb = true, bool do_terrain_adjustment = true);

    /**
     * Impose lateral boundary conditions on conserved variables.
     *
     * @param[in,out] dest_arr cell-centered data to be filled
     * @param[in]     xvel_arr x-velocity used to determine upwind inflow
     * @param[in]     yvel_arr y-velocity used to determine upwind inflow
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     icomp    starting component
     * @param[in]     ncomp    number of components
     * @param[in]     ng       number of ghost cells
     * @param[in]     time     time at which data should be filled
     */
    void impose_lateral_cons_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                  const amrex::Array4<amrex::Real const>& xvel_arr,
                                  const amrex::Array4<amrex::Real const>& yvel_arr,
                                  const amrex::Box& bx, const amrex::Box& domain,
                                  int icomp, int ncomp, amrex::IntVect ng,
                                  const double time);

    /**
     * Impose vertical boundary conditions on conserved variables.
     *
     * @param[in,out] dest_arr              cell-centered data to be filled
     * @param[in]     bx                    box holding data to be filled (the grid box and its
     *                                      ghost cells): it sets the boundary types and the
     *                                      one-sided differences at its edges
     * @param[in]     work                  the part of bx this call fills, so that tiles can
     *                                      share the fill of a box; bx itself fills all of it
     * @param[in]     domain                simulation domain
     * @param[in]     z_nd                  nodal physical height
     * @param[in]     mf_x                  map factor m_x at the cell centers
     * @param[in]     mf_y                  map factor m_y at the cell centers
     * @param[in]     dxInv                 inverse cell size
     * @param[in]     icomp                 starting component
     * @param[in]     ncomp                 number of components
     * @param[in]     time                  time at which data should be filled
     * @param[in]     do_terrain_adjustment whether to apply terrain-aware Neumann adjustments
     */
    void impose_vertical_cons_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                   const amrex::Box& bx, const amrex::Box& work,
                                   const amrex::Box& domain,
                                   const amrex::Array4<amrex::Real const>& z_nd,
                                   const amrex::Array4<amrex::Real const>& mf_x,
                                   const amrex::Array4<amrex::Real const>& mf_y,
                                   const amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> dxInv,
                                   int icomp, int ncomp, const double time,
                                   bool do_terrain_adjustment = true);

    /**
     * True when the face prescribes the ghost density (<face>.density on an inflow or
     * inflow_outflow face), so that a primitive value set there (a theta file, an inflow
     * profile) is converted with that density rather than the interior one.  On an
     * inflow_outflow face it holds where the flow enters, which is the only place such a
     * value is applied.
     */
    bool face_rho_is_extdir (const amrex::Orientation& ori) const {
        const int dir = ori.coordDir();
        const int t   = ori.isLow() ? m_domain_bcs_type[BCVars::Rho_bc_comp].lo(dir)
                                    : m_domain_bcs_type[BCVars::Rho_bc_comp].hi(dir);
        return (t == ERFBCType::ext_dir || t == ERFBCType::ext_dir_upwind)
               && m_bc_extdir_vals[BCVars::Rho_bc_comp][ori] > amrex::Real(0.0);
    }

private:
    int                  m_lev;
    amrex::Geometry      m_geom;
    amrex::Vector<amrex::BCRec>            m_domain_bcs_type;
    amrex::Gpu::DeviceVector<amrex::BCRec> m_domain_bcs_type_d;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_extdir_vals;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_neumann_vals;
    TerrainType      m_terrain_type;
    amrex::MultiFab* m_mapfac_x;
    amrex::MultiFab* m_mapfac_y;
    amrex::MultiFab* m_z_phys_nd;
    bool             m_use_real_bcs;
    amrex::Real*     m_th_bc_data;
    const amrex::Array<InflowProfile,2*AMREX_SPACEDIM>* m_inflow_profiles = nullptr;
    const amrex::MultiFab* m_base_state = nullptr;
    amrex::GpuArray<int,AMREX_SPACEDIM*2> m_th_file_face;
    amrex::GpuArray<int,AMREX_SPACEDIM*2> m_pi_inflow_face{};
    amrex::GpuArray<amrex::Real,AMREX_SPACEDIM*2> m_pi_inflow_theta{};
    BelowGroundGhostSync m_below_ground_sync;
};

class ERFPhysBCFunct_u
{
public:
    /**
     * Construct the x-velocity physical boundary-condition functor.
     *
     * @param[in] lev level index
     * @param[in] geom geometry for the level
     * @param[in] domain_bcs_type host boundary-condition records
     * @param[in] domain_bcs_type_d device boundary-condition records
     * @param[in] bc_extdir_vals external Dirichlet values for boundary faces
     * @param[in] bc_neumann_vals Neumann values for boundary faces
     * @param[in] terrain_type terrain type for the level
     * @param[in] mapfac_lev map-factor MultiFabs for the level
     * @param[in] z_phys_nd nodal physical height MultiFab
     * @param[in] use_real_bcs whether real-data boundary conditions are active
     * @param[in] u_bc_data optional x-velocity boundary data
     */
    ERFPhysBCFunct_u (const int lev, const amrex::Geometry& geom,
                      const amrex::Vector<amrex::BCRec>& domain_bcs_type,
                      const amrex::Gpu::DeviceVector<amrex::BCRec>& domain_bcs_type_d,
                      amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_extdir_vals,
                      amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_neumann_vals,
                      const TerrainType& terrain_type,
                      amrex::Vector<std::unique_ptr<amrex::MultiFab>>& mapfac_lev,
                      std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                      const bool use_real_bcs,
                      amrex::Real* u_bc_data)
        : m_lev(lev), m_geom(geom),
          m_domain_bcs_type(domain_bcs_type),
          m_domain_bcs_type_d(domain_bcs_type_d),
          m_bc_extdir_vals(bc_extdir_vals),
          m_bc_neumann_vals(bc_neumann_vals),
          m_terrain_type(terrain_type),
          m_z_phys_nd(z_phys_nd.get()),
          m_use_real_bcs(use_real_bcs),
          m_u_bc_data(u_bc_data)
    {
        m_mapfac_x = mapfac_lev[MapFacType::u_x].get();
        m_mapfac_y = mapfac_lev[MapFacType::u_y].get();
    }

    /**
     * Destroy the x-velocity physical boundary-condition functor.
     */
    ~ERFPhysBCFunct_u () {}

    /** Terrain-following inflow profiles per face (xlo.inflow_profile), owned by ERF */
    void set_inflow_profiles (const amrex::Array<InflowProfile,2*AMREX_SPACEDIM>* profiles) { m_inflow_profiles = profiles; }

    /** Overwrite the boundary and ghost faces of profiled inflow faces */
    void impose_inflow_profile_xvel (const amrex::Array4<amrex::Real>& dest_arr,
                                     const amrex::Array4<amrex::Real const>& xvel_arr,
                                     const amrex::Array4<amrex::Real const>& yvel_arr,
                                     const amrex::Array4<amrex::Real const>& z_nd,
                                     const amrex::Box& bx, const amrex::Box& domain,
                                     int bccomp);

   /**
    * Impose physical boundary conditions at domain boundaries
    *
    * @param[in,out] mf      x-velocity MultiFab to be filled
    * @param[in]     xvel    x-velocity MultiFab used by upwind boundary conditions
    * @param[in]     yvel    y-velocity MultiFab used by upwind boundary conditions
    * @param[in]     nghost  number of ghost cells to be filled for velocity components
    * @param[in]     time    time at which the data should be filled
    * @param[in]     bccomp  index into m_domain_bcs_type
    * @param[in]     do_fb   whether to fill periodic/interior ghost cells first
    */
    void operator() (amrex::MultiFab& mf, amrex::MultiFab& xvel, amrex::MultiFab& yvel,
                     amrex::IntVect const& nghost, const double time, int bccomp, bool do_fb);

    /**
     * Impose lateral boundary conditions on x velocity.
     *
     * @param[in,out] dest_arr x-velocity data to be filled
     * @param[in]     xvel_arr x-velocity used to determine upwind inflow
     * @param[in]     yvel_arr y-velocity used to determine upwind inflow
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     bccomp   boundary-condition component
     * @param[in]     time     time at which data should be filled
     */
    void impose_lateral_xvel_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                  const amrex::Array4<amrex::Real const>& xvel_arr,
                                  const amrex::Array4<amrex::Real const>& yvel_arr,
                                  const amrex::Box& bx, const amrex::Box& domain,
                                  int bccomp,
                                  const double time);

    /**
     * Impose vertical boundary conditions on x velocity.
     *
     * @param[in,out] dest_arr x-velocity data to be filled
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     z_nd     nodal physical height
     * @param[in]     mf_x     map factor m_x at the x faces
     * @param[in]     mf_y     map factor m_y at the x faces
     * @param[in]     dxInv    inverse cell size
     * @param[in]     bccomp   boundary-condition component
     * @param[in]     time     time at which data should be filled
     */
    void impose_vertical_xvel_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                   const amrex::Box& bx, const amrex::Box& domain,
                                   const amrex::Array4<amrex::Real const>& z_nd,
                                   const amrex::Array4<amrex::Real const>& mf_x,
                                   const amrex::Array4<amrex::Real const>& mf_y,
                                   const amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> dxInv,
                                   int bccomp,
                                   const double time);

private:
    int                  m_lev;
    amrex::Geometry      m_geom;
    amrex::Vector<amrex::BCRec>            m_domain_bcs_type;
    amrex::Gpu::DeviceVector<amrex::BCRec> m_domain_bcs_type_d;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_extdir_vals;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_neumann_vals;
    TerrainType      m_terrain_type;
    amrex::MultiFab* m_mapfac_x;
    amrex::MultiFab* m_mapfac_y;
    amrex::MultiFab* m_z_phys_nd;
    bool             m_use_real_bcs;
    amrex::Real*     m_u_bc_data;
    const amrex::Array<InflowProfile,2*AMREX_SPACEDIM>* m_inflow_profiles = nullptr;
    BelowGroundGhostSync m_below_ground_sync;
};

class ERFPhysBCFunct_v
{
public:
    /**
     * Construct the y-velocity physical boundary-condition functor.
     *
     * @param[in] lev level index
     * @param[in] geom geometry for the level
     * @param[in] domain_bcs_type host boundary-condition records
     * @param[in] domain_bcs_type_d device boundary-condition records
     * @param[in] bc_extdir_vals external Dirichlet values for boundary faces
     * @param[in] bc_neumann_vals Neumann values for boundary faces
     * @param[in] terrain_type terrain type for the level
     * @param[in] mapfac_lev map-factor MultiFabs for the level
     * @param[in] z_phys_nd nodal physical height MultiFab
     * @param[in] use_real_bcs whether real-data boundary conditions are active
     * @param[in] v_bc_data optional y-velocity boundary data
     */
    ERFPhysBCFunct_v (const int lev, const amrex::Geometry& geom,
                      const amrex::Vector<amrex::BCRec>& domain_bcs_type,
                      const amrex::Gpu::DeviceVector<amrex::BCRec>& domain_bcs_type_d,
                      amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_extdir_vals,
                      amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_neumann_vals,
                      const TerrainType& terrain_type,
                      amrex::Vector<std::unique_ptr<amrex::MultiFab>>& mapfac_lev,
                      std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                      const bool use_real_bcs,
                      amrex::Real* v_bc_data)
        : m_lev(lev),
          m_geom(geom), m_domain_bcs_type(domain_bcs_type),
          m_domain_bcs_type_d(domain_bcs_type_d),
          m_bc_extdir_vals(bc_extdir_vals),
          m_bc_neumann_vals(bc_neumann_vals),
          m_terrain_type(terrain_type),
          m_z_phys_nd(z_phys_nd.get()),
          m_use_real_bcs(use_real_bcs),
          m_v_bc_data(v_bc_data)
    {
        m_mapfac_x = mapfac_lev[MapFacType::v_x].get();
        m_mapfac_y = mapfac_lev[MapFacType::v_y].get();
    }

    /**
     * Destroy the y-velocity physical boundary-condition functor.
     */
    ~ERFPhysBCFunct_v () {}

    /** Terrain-following inflow profiles per face (xlo.inflow_profile), owned by ERF */
    void set_inflow_profiles (const amrex::Array<InflowProfile,2*AMREX_SPACEDIM>* profiles) { m_inflow_profiles = profiles; }

    /** Overwrite the boundary and ghost faces of profiled inflow faces */
    void impose_inflow_profile_yvel (const amrex::Array4<amrex::Real>& dest_arr,
                                     const amrex::Array4<amrex::Real const>& xvel_arr,
                                     const amrex::Array4<amrex::Real const>& yvel_arr,
                                     const amrex::Array4<amrex::Real const>& z_nd,
                                     const amrex::Box& bx, const amrex::Box& domain,
                                     int bccomp);

   /**
    * Impose physical boundary conditions at domain boundaries
    *
    * @param[in,out] mf      y-velocity MultiFab to be filled
    * @param[in]     xvel    x-velocity MultiFab used by upwind boundary conditions
    * @param[in]     yvel    y-velocity MultiFab used by upwind boundary conditions
    * @param[in]     nghost  number of ghost cells to be filled for velocity components
    * @param[in]     time    time at which the data should be filled
    * @param[in]     bccomp  index into m_domain_bcs_type
    * @param[in]     do_fb   whether to fill periodic/interior ghost cells first
    */
    void operator() (amrex::MultiFab& mf, amrex::MultiFab& xvel, amrex::MultiFab& yvel,
                     amrex::IntVect const& nghost, const double time, int bccomp, bool do_fb);

    /**
     * Impose lateral boundary conditions on y velocity.
     *
     * @param[in,out] dest_arr y-velocity data to be filled
     * @param[in]     xvel_arr x-velocity used to determine upwind inflow
     * @param[in]     yvel_arr y-velocity used to determine upwind inflow
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     bccomp   boundary-condition component
     * @param[in]     time     time at which data should be filled
     */
    void impose_lateral_yvel_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                  const amrex::Array4<amrex::Real const>& xvel_arr,
                                  const amrex::Array4<amrex::Real const>& yvel_arr,
                                  const amrex::Box& bx, const amrex::Box& domain,
                                  int bccomp,
                                  const double time);

    /**
     * Impose vertical boundary conditions on y velocity.
     *
     * @param[in,out] dest_arr y-velocity data to be filled
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     z_nd     nodal physical height
     * @param[in]     mf_x     map factor m_x at the y faces
     * @param[in]     mf_y     map factor m_y at the y faces
     * @param[in]     dxInv    inverse cell size
     * @param[in]     bccomp   boundary-condition component
     * @param[in]     time     time at which data should be filled
     */
    void impose_vertical_yvel_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                   const amrex::Box& bx, const amrex::Box& domain,
                                   const amrex::Array4<amrex::Real const>& z_nd,
                                   const amrex::Array4<amrex::Real const>& mf_x,
                                   const amrex::Array4<amrex::Real const>& mf_y,
                                   const amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> dxInv,
                                   int bccomp,
                                   const double time);

private:
    int                  m_lev;
    amrex::Geometry      m_geom;
    amrex::Vector<amrex::BCRec>            m_domain_bcs_type;
    amrex::Gpu::DeviceVector<amrex::BCRec> m_domain_bcs_type_d;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_extdir_vals;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_neumann_vals;
    TerrainType      m_terrain_type;
    amrex::MultiFab* m_mapfac_x;
    amrex::MultiFab* m_mapfac_y;
    amrex::MultiFab* m_z_phys_nd;
    bool             m_use_real_bcs;
    amrex::Real*     m_v_bc_data;
    const amrex::Array<InflowProfile,2*AMREX_SPACEDIM>* m_inflow_profiles = nullptr;
    BelowGroundGhostSync m_below_ground_sync;
};

class ERFPhysBCFunct_w
{
public:
    /**
     * Construct the z-velocity physical boundary-condition functor.
     *
     * @param[in] lev level index
     * @param[in] geom geometry for the level
     * @param[in] domain_bcs_type host boundary-condition records
     * @param[in] domain_bcs_type_d device boundary-condition records
     * @param[in] bc_extdir_vals external Dirichlet values for boundary faces
     * @param[in] bc_neumann_vals Neumann values for boundary faces
     * @param[in] terrain_type terrain type for the level
     * @param[in] mapfac_lev map-factor MultiFabs for the level
     * @param[in] z_phys_nd nodal physical height MultiFab
     * @param[in] use_real_bcs whether real-data boundary conditions are active
     * @param[in] w_bc_data optional z-velocity boundary data
     */
    ERFPhysBCFunct_w (const int lev, const amrex::Geometry& geom,
                      const amrex::Vector<amrex::BCRec>& domain_bcs_type,
                      const amrex::Gpu::DeviceVector<amrex::BCRec>& domain_bcs_type_d,
                      amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_extdir_vals,
                      amrex::Array<amrex::Array<amrex::Real,AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> bc_neumann_vals,
                      const TerrainType& terrain_type,
                      amrex::Vector<std::unique_ptr<amrex::MultiFab>>& mapfac_lev,
                      std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                      const bool use_real_bcs,
                      amrex::Real* w_bc_data)
        : m_lev(lev),
          m_geom(geom), m_domain_bcs_type(domain_bcs_type),
          m_domain_bcs_type_d(domain_bcs_type_d),
          m_bc_extdir_vals(bc_extdir_vals),
          m_bc_neumann_vals(bc_neumann_vals),
          m_terrain_type(terrain_type),
          m_z_phys_nd(z_phys_nd.get()),
          m_use_real_bcs(use_real_bcs),
          m_w_bc_data(w_bc_data)
    {
          m_mapfac_u = mapfac_lev[MapFacType::u_x].get();
          m_mapfac_v = mapfac_lev[MapFacType::v_y].get();
    }

    /**
     * Destroy the z-velocity physical boundary-condition functor.
     */
    ~ERFPhysBCFunct_w () {}

   /**
    * Impose physical boundary conditions at domain boundaries
    *
    * @param[in,out] mf       z-velocity MultiFab to be filled
    * @param[in]     xvel     x-velocity MultiFab used by upwind boundary conditions
    * @param[in]     yvel     y-velocity MultiFab used by upwind boundary conditions
    * @param[in]     nghost   number of ghost cells to be filled for velocity components
    * @param[in]     time     time at which the data should be filled
    * @param[in]     bccomp   index into m_domain_bcs_type for z velocity
    * @param[in]     do_fb    whether to fill periodic/interior ghost cells first
    */
    void operator() (amrex::MultiFab& mf, amrex::MultiFab& xvel, amrex::MultiFab& yvel,
                     amrex::IntVect const& nghost, const double time, int bccomp,
                     bool do_fb);

    /**
     * Impose lateral boundary conditions on z velocity.
     *
     * @param[in,out] dest_arr     z-velocity data to be filled
     * @param[in]     xvel_arr     x-velocity used to determine upwind inflow
     * @param[in]     yvel_arr     y-velocity used to determine upwind inflow
     * @param[in]     bx           box holding data to be filled
     * @param[in]     domain       simulation domain
     * @param[in]     mf_u         x map-factor field
     * @param[in]     mf_v         y map-factor field
     * @param[in]     z_nd         nodal physical height
     * @param[in]     dxInv        inverse cell size
     * @param[in]     terrain_type terrain representation
     * @param[in]     bccomp       boundary-condition component
     * @param[in]     time         time at which data should be filled
     */
    void impose_lateral_zvel_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                  const amrex::Array4<amrex::Real const>& xvel_arr,
                                  const amrex::Array4<amrex::Real const>& yvel_arr,
                                  const amrex::Box& bx, const amrex::Box& domain,
                                  const amrex::Array4<amrex::Real const>& mf_u,
                                  const amrex::Array4<amrex::Real const>& mf_v,
                                  const amrex::Array4<amrex::Real const>& z_nd,
                                  const amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> dxInv,
                                  TerrainType terrain_type, int bccomp,
                                  const double time);

    /**
     * Impose vertical boundary conditions on z velocity.
     *
     * @param[in,out] dest_arr     z-velocity data to be filled
     * @param[in]     xvel_arr     x-velocity used by terrain-aware vertical BCs
     * @param[in]     yvel_arr     y-velocity used by terrain-aware vertical BCs
     * @param[in]     bx           box holding data to be filled
     * @param[in]     domain       simulation domain
     * @param[in]     mf_u         x map-factor field
     * @param[in]     mf_v         y map-factor field
     * @param[in]     z_nd         nodal physical height
     * @param[in]     dxInv        inverse cell size
     * @param[in]     bccomp_u     x-velocity boundary-condition component
     * @param[in]     bccomp_v     y-velocity boundary-condition component
     * @param[in]     bccomp_w     z-velocity boundary-condition component
     * @param[in]     terrain_type terrain representation
     * @param[in]     time         time at which data should be filled
     */
    void impose_vertical_zvel_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                   const amrex::Array4<amrex::Real const>& xvel_arr,
                                   const amrex::Array4<amrex::Real const>& yvel_arr,
                                   const amrex::Box& bx, const amrex::Box& domain,
                                   const amrex::Array4<amrex::Real const>& mf_u,
                                   const amrex::Array4<amrex::Real const>& mf_v,
                                   const amrex::Array4<amrex::Real const>& z_nd,
                                   const amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> dxInv,
                                   int bccomp_u, int bccomp_v, int bccomp_w,
                                   TerrainType terrain_type,
                                   const double time);

private:
    int                  m_lev;
    amrex::Geometry      m_geom;
    amrex::Vector<amrex::BCRec>            m_domain_bcs_type;
    amrex::Gpu::DeviceVector<amrex::BCRec> m_domain_bcs_type_d;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_extdir_vals;
    amrex::Array<amrex::Array<amrex::Real, AMREX_SPACEDIM*2>,AMREX_SPACEDIM+NBCVAR_max> m_bc_neumann_vals;
    TerrainType      m_terrain_type;
    amrex::MultiFab* m_mapfac_u;
    amrex::MultiFab* m_mapfac_v;
    amrex::MultiFab* m_z_phys_nd;
    bool             m_use_real_bcs;
    amrex::Real*     m_w_bc_data;
};

class ERFPhysBCFunct_base
{
public:
    /**
     * Construct the base-state physical boundary-condition functor.
     *
     * @param[in] lev level index
     * @param[in] geom geometry for the level
     * @param[in] domain_bcs_type host boundary-condition records
     * @param[in] domain_bcs_type_d device boundary-condition records
     * @param[in] z_phys_nd nodal physical height MultiFab
     * @param[in] moving_terrain whether moving terrain is active
     * @param[in] use_terrain whether the mesh is terrain-fitted, so that the cell-centered
     *            height of a lateral ghost cell differs from that of the cell it copies from
     * @param[in] rdOcp ratio of R_d to c_p, used to close the EOS in the ghost cells
     * @param[in] gravity magnitude of gravity, used to transfer the base state in height
     */
    ERFPhysBCFunct_base (const int lev,
                         const amrex::Geometry& geom, const amrex::Vector<amrex::BCRec>& domain_bcs_type,
                         const amrex::Gpu::DeviceVector<amrex::BCRec>& domain_bcs_type_d,
                         std::unique_ptr<amrex::MultiFab>& z_phys_nd,
                         bool moving_terrain,
                         bool use_terrain,
                         amrex::Real rdOcp,
                         amrex::Real gravity)
        : m_lev(lev), m_geom(geom),
          m_moving_terrain(moving_terrain),
          m_use_terrain(use_terrain),
          m_rdOcp(rdOcp),
          m_gravity(gravity),
          m_domain_bcs_type(domain_bcs_type),
          m_domain_bcs_type_d(domain_bcs_type_d),
          m_z_phys_nd(z_phys_nd.get())
    {}

    /**
     * Destroy the base-state physical boundary-condition functor.
     */
    ~ERFPhysBCFunct_base () {}

   /**
    * Impose physical boundary conditions at domain boundaries
    *
    * @param[in,out] mf     base-state MultiFab to be filled
    * @param[in]     icomp  starting component for base-state variables
    * @param[in]     ncomp  number of components for base-state variables
    * @param[in]     nghost number of ghost cells to be filled
    */
    void operator() (amrex::MultiFab& mf, int icomp, int ncomp, amrex::IntVect const& nghost);

    /**
     * Impose lateral boundary conditions on base-state variables.
     *
     * @param[in,out] dest_arr base-state data to be filled
     * @param[in]     z_nd     nodal physical height
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     ncomp    number of components
     * @param[in]     nghost   number of ghost cells to be filled
     */
    void impose_lateral_basestate_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                       const amrex::Array4<amrex::Real const>& z_nd,
                                       const amrex::Box& bx, const amrex::Box& domain,
                                       int ncomp, const amrex::IntVect& nghost);

    /**
     * Impose vertical boundary conditions on base-state variables.
     *
     * @param[in,out] dest_arr base-state data to be filled
     * @param[in]     z_nd     nodal physical height
     * @param[in]     bx       box holding data to be filled
     * @param[in]     domain   simulation domain
     * @param[in]     ncomp    number of components
     * @param[in]     nghost   number of ghost cells to be filled
     */
    void impose_vertical_basestate_bcs (const amrex::Array4<amrex::Real>& dest_arr,
                                        const amrex::Array4<amrex::Real const>& z_nd,
                                        const amrex::Box& bx, const amrex::Box& domain,
                                        int ncomp, const amrex::IntVect& nghost);

private:
    int                  m_lev;
    amrex::Geometry      m_geom;
    bool                 m_moving_terrain;
    bool                 m_use_terrain;
    amrex::Real          m_rdOcp;
    amrex::Real          m_gravity;
    amrex::Vector<amrex::BCRec>            m_domain_bcs_type;
    amrex::Gpu::DeviceVector<amrex::BCRec> m_domain_bcs_type_d;
    amrex::MultiFab*     m_z_phys_nd;
};

#endif
