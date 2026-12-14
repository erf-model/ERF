/**
 * \file ERF_PoissonSolve.cpp
 */
#include "ERF.H"
#include "ERF_Utils.H"

using namespace amrex;

namespace {
/**
 * Group the regions of a level that meet across a periodic boundary.  make_subdomains bins the
 * boxes of a level by adjacency inside the domain, so a refined patch that a periodic boundary
 * cuts in two (a feature carried across it, say) becomes two regions, each of which a solver
 * working on it alone would close with a zero-flux face at the boundary.  Two regions meet when
 * a box of one, grown by a cell and shifted by a period, intersects a box of the other, the
 * adjacency test of make_subdomains carried across the boundary.
 *
 * @param lev_geom Geometry of the level
 * @param regions  The level's regions (subdomains)
 * @return The groups of region indices, in order of their smallest index; a region that meets
 *         no other is a group of its own
 */
Vector<Vector<int>>
group_regions_across_periodic (const Geometry& lev_geom, const Vector<BoxArray>& regions)
{
    const int nreg = static_cast<int>(regions.size());
    Vector<int> parent(nreg);
    for (int i = 0; i < nreg; ++i) { parent[i] = i; }
    auto find = [&parent] (int i) {
        while (parent[i] != i) { i = parent[i] = parent[parent[i]]; }
        return i;
    };

    if (lev_geom.isAnyPeriodic()) {
        const Box& domain = lev_geom.Domain();
        Vector<IntVect> pshifts;
        for (int i = 0; i < nreg; ++i) {
            for (int ib = 0; ib < static_cast<int>(regions[i].size()); ++ib) {
                const Box gbx = amrex::grow(regions[i][ib], 1);
                lev_geom.periodicShift(domain, gbx, pshifts);
                for (const auto& iv : pshifts) {
                    const Box sbx = amrex::shift(gbx, iv);
                    for (int j = 0; j < nreg; ++j) {
                        if (find(j) != find(i) && regions[j].intersects(sbx)) {
                            parent[find(j)] = find(i);
                        }
                    }
                }
            }
        }
    }

    Vector<Vector<int>> groups;
    std::map<int,int> group_of_root;
    for (int i = 0; i < nreg; ++i) {
        const int root = find(i);
        auto it = group_of_root.find(root);
        if (it == group_of_root.end()) {
            group_of_root[root] = static_cast<int>(groups.size());
            groups.push_back({i});
        } else {
            groups[it->second].push_back(i);
        }
    }
    return groups;
}
} // namespace

/**
 * Solve the Poisson equation using the MLMG solver.
 *
 * @param lev Level index.
 * @param[in] rhs Right hand side of the Poisson equation.
 * @param[out] p Solution field.
 * @param[out] fluxes Gradient fluxes.
 * @param geom Geometry used for inverse cell spacing.
 * @param ref_ratio Refinement ratios.
 * @param l_domain_bc_type Domain boundary condition names.
 * @param mg_verbose Verbosity level for the solver.
 * @param reltol Relative tolerance.
 * @param abstol Absolute tolerance.
 */
void
solve_with_mlmg    (int lev,
                    Vector<amrex::MultiFab>& rhs, Vector<MultiFab>& p,
                    Vector<amrex::Array<MultiFab,AMREX_SPACEDIM>>& fluxes,
                    const Geometry& geom,
                    const amrex::Vector<amrex::IntVect>& ref_ratio,
                    Array<std::string,2*AMREX_SPACEDIM> l_domain_bc_type,
                    int mg_verbose, Real reltol, Real abstol);
/**
 * Solve the Poisson equation with embedded boundary using the MLMG solver.
 *
 * @tparam T EB data type.
 * @param lev Level index.
 * @param[in] rhs Right hand side of the Poisson equation.
 * @param[out] p Solution field.
 * @param[out] fluxes Gradient fluxes.
 * @param ebfact EB factory.
 * @param ebfact_u EB data for x-faces.
 * @param ebfact_v EB data for y-faces.
 * @param ebfact_w EB data for z-faces.
 * @param geom Geometry used for inverse cell spacing.
 * @param ref_ratio Refinement ratios.
 * @param l_domain_bc_type Domain boundary condition names.
 * @param mg_verbose Verbosity level for the solver.
 * @param reltol Relative tolerance.
 * @param abstol Absolute tolerance.
 * @param beta Face coefficients of div(beta grad phi), or nullptr for beta = 1.
 */
template <typename T>
void
solve_with_EB_mlmg (int lev,
                    Vector<amrex::MultiFab>& rhs, Vector<MultiFab>& p,
                    Vector<amrex::Array<MultiFab,AMREX_SPACEDIM>>& fluxes,
                    EBFArrayBoxFactory const& ebfact,
                    T const& ebfact_u,
                    T const& ebfact_v,
                    T const& ebfact_w,
                    const Geometry& geom,
                    const amrex::Vector<amrex::IntVect>& ref_ratio,
                    Array<std::string,2*AMREX_SPACEDIM> l_domain_bc_type,
                    int mg_verbose, Real reltol, Real abstol,
                    const Array<MultiFab,AMREX_SPACEDIM>* beta);

/**
 * Whether any map factor at this level differs from one (valid cells only)
 *
 * @param lev Level index
 */
bool ERF::has_nonunit_mapfac (int lev) const
{
    // Local extrema and one reduction: the coarse/fine fills ask this on every fill
    int nonunit = 0;
    for (int i = 0; i < MapFacType::num && nonunit == 0; ++i) {
        const MultiFab& mf = *mapfac[lev][i];
        if (mf.local_size() > 0 && (mf.min(0, 0, true) != one || mf.max(0, 0, true) != one)) {
            nonunit = 1;
        }
    }
    ParallelAllReduce::Max(nonunit, ParallelContext::CommunicatorSub());
    return nonunit != 0;
}

/**
 * Whether the projection at this level uses the terrain Poisson solver.  The FFT and the
 * constant-coefficient MLMG solves on a flat mesh (ConstantDz or StretchedDz) leave the map
 * factors out of the operator and the gradient, so with map factors other than one a flat
 * mesh is projected with the terrain Poisson solver too, which carries them (#4903).
 * A pseudo-incompressible level always uses it: its operator div(beta grad phi) has a
 * variable coefficient, which the terrain solver takes through its face area factors.
 *
 * @param lev Level index
 */
bool ERF::projection_uses_terrain_solver (int lev) const
{
    if (solverChoice.terrain_type == TerrainType::EB) { return false; }
    if (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible) { return true; }
    return (solverChoice.mesh_type == MeshType::VariableDz) || has_nonunit_mapfac(lev);
}

/**
 * Project the single-level velocity field to enforce the level's divergence constraint
 * (anelastic or pseudo-incompressible)
 * Note that the level may or may not be level zero
 *
 * @param lev Level index for the velocity projection
 * @param time Time at which coarse data are registered
 * @param l_dt Time step used for coarse data registration
 */
void ERF::project_initial_velocity (int lev, double time, double l_dt)
{
    BL_PROFILE("ERF::project_initial_velocity()");
    // Impose FillBoundary on density since we use it in the conversion of velocity to momentum
    vars_new[lev][Vars::cons].FillBoundary(geom[lev].periodicity());

    const MultiFab* c_vfrac = nullptr;
    if (solverChoice.terrain_type == TerrainType::EB) {
        c_vfrac = &((get_eb(lev).get_const_factory())->getVolFrac());
    }

    VelocityToMomentum(vars_new[lev][Vars::xvel], IntVect{0},
                       vars_new[lev][Vars::yvel], IntVect{0},
                       vars_new[lev][Vars::zvel], IntVect{0},
                       vars_new[lev][Vars::cons],
                       rU_new[lev], rV_new[lev], rW_new[lev],
                       Geom(lev).Domain(), domain_bcs_type, c_vfrac);

    Vector<MultiFab> tmp_mom;

    tmp_mom.push_back(MultiFab(vars_new[lev][Vars::cons],make_alias,0,1));
    tmp_mom.push_back(MultiFab(rU_new[lev],make_alias,0,1));
    tmp_mom.push_back(MultiFab(rV_new[lev],make_alias,0,1));
    tmp_mom.push_back(MultiFab(rW_new[lev],make_alias,0,1));

    // If at lev > 0 we must first fill the velocities at the c/f interface -- this must
    //    be done *after* the projection at lev-1
    if (lev > 0) {
        int levc = lev-1;

        const MultiFab* c_vfrac_crse = nullptr;
        if (solverChoice.terrain_type == TerrainType::EB) {
            c_vfrac_crse = &((get_eb(levc).get_const_factory())->getVolFrac());
        }

        MultiFab& S_new_crse = vars_new[levc][Vars::cons];
        MultiFab& U_new_crse = vars_new[levc][Vars::xvel];
        MultiFab& V_new_crse = vars_new[levc][Vars::yvel];
        MultiFab& W_new_crse = vars_new[levc][Vars::zvel];

        VelocityToMomentum(U_new_crse, IntVect{0}, V_new_crse, IntVect{0}, W_new_crse, IntVect{0}, S_new_crse,
                           rU_new[levc], rV_new[levc], rW_new[levc],
                           Geom(levc).Domain(), domain_bcs_type, c_vfrac_crse);

        rU_new[levc].FillBoundary(geom[levc].periodicity());
        rV_new[levc].FillBoundary(geom[levc].periodicity());
        RegisterCoarseMomentumCF(levc, rU_new[levc], rU_new[levc], rV_new[levc], rV_new[levc], {time, time+l_dt});

        rW_new[levc].FillBoundary(geom[levc].periodicity());
        RegisterCoarseZMomentumCF(levc, rW_new[levc], rW_new[levc], {time, time+l_dt});
    }

    // Use the same time that was registered in the FillPatcher above so that the
    // FillSet assertion (time >= crse_times[0] && time <= crse_times[1]) is satisfied
    // when called at non-zero simulation time (restart or mid-run regrid).
    // The initial projection only makes the initial condition divergence free: no drag
    project_momenta(lev, time, l_dt, tmp_mom, false);

    MomentumToVelocity(vars_new[lev][Vars::xvel],
                       vars_new[lev][Vars::yvel],
                       vars_new[lev][Vars::zvel],
                       vars_new[lev][Vars::cons],
                       rU_new[lev], rV_new[lev], rW_new[lev],
                       Geom(lev).Domain(), domain_bcs_type, c_vfrac);
 }

/**
 * Define pi_upw_dir[lev] and pi_upw_dir_stage[lev] on the faces of the level's grids (set to
 * zero, the centered blend) unless they are already defined there.
 *
 * @param lev Level index
 */
void ERF::define_pi_upw_dir (int lev)
{
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        const BoxArray ba = convert(grids[lev], IntVect::TheDimensionVector(idim));
        for (auto* d : {&pi_upw_dir[lev][idim], &pi_upw_dir_stage[lev][idim]}) {
            if (!*d || (*d)->boxArray() != ba || (*d)->DistributionMap() != dmap[lev]) {
                *d = std::make_unique<MultiFab>(ba, dmap[lev], 1, 0);
                (*d)->setVal(zero);
            }
        }
    }
}

/**
 * Project the single-level momenta to enforce the level's divergence constraint
 * (anelastic or pseudo-incompressible)
 * Note that the level may or may not be level zero
 *
 * @param lev Level index for the momentum projection
 * @param l_time Time used for coarse-fine momentum fills
 * @param l_dt Time step used in the projection update
 * @param vars Conserved density and face-centered momenta to project
 * @param apply_if_drag With erf.if_implicit_projection, apply the implicit immersed drag
 */
void ERF::project_momenta (int lev, double l_time, double l_dt_d, Vector<MultiFab>& mom_mf,
                           bool apply_if_drag)
{
    BL_PROFILE("ERF::project_momenta()");
    Real l_dt = static_cast<Real>(l_dt_d);
    // Impose the velocity on the inflow faces and remake the momenta from it.  This comes before
    // the coarse/fine fill below: VelocityToMomentum rewrites every valid face, including the
    // faces on the coarse/fine boundary, and those must keep the coarse fluxes (#5267)
    // Inflow on an x-face -- note only the normal velocity is used in the projection
    if (domain_bc_type[0] == "Inflow" || domain_bc_type[3] == "Inflow") {
        (*physbcs_u[lev])(vars_new[lev][Vars::xvel],vars_new[lev][Vars::xvel],vars_new[lev][Vars::yvel],
                        IntVect{1,0,0},t_new[lev],BCVars::xvel_bc,false);
    }

    // Inflow on a  y-face -- note only the normal velocity is used in the projection
    if (domain_bc_type[1] == "Inflow" || domain_bc_type[4] == "Inflow") {
        (*physbcs_v[lev])(vars_new[lev][Vars::yvel],vars_new[lev][Vars::xvel],vars_new[lev][Vars::yvel],
                          IntVect{0,1,0},t_new[lev],BCVars::yvel_bc,false);
    }

    if (domain_bc_type[0] == "Inflow" || domain_bc_type[3] == "Inflow" ||
        domain_bc_type[1] == "Inflow" || domain_bc_type[4] == "Inflow") {

        const MultiFab* c_vfrac = nullptr;
        if (solverChoice.terrain_type == TerrainType::EB) {
            c_vfrac = &((get_eb(lev).get_const_factory())->getVolFrac());
        }

        VelocityToMomentum(vars_new[lev][Vars::xvel], IntVect{0},
                           vars_new[lev][Vars::yvel], IntVect{0},
                           vars_new[lev][Vars::zvel], IntVect{0},
                           vars_new[lev][Vars::cons],
                           mom_mf[IntVars::xmom],
                           mom_mf[IntVars::ymom],
                           mom_mf[IntVars::zmom],
                           Geom(lev).Domain(),
                           domain_bcs_type, c_vfrac);
    }

    //
    // If at lev > 0 we must first fill the momenta at the c/f interface with interpolated coarse values
    //
    if (lev > 0) {
        // The coarse/fine fill below also sets the fine faces that lie on a non-periodic domain
        // face (its band is built from the complement of the fine grids, which includes the cells
        // outside the domain).  On an inflow face the normal momentum is a boundary condition, not
        // a coarse/fine value: the projection keeps it (homogeneous Neumann for phi) and every
        // other fill puts the boundary value back, so the momentum the projection balances must be
        // that value too.  Keep it across the fill.
        // (x faces: dir 0, y faces: dir 1; domain_bc_type holds the low faces in 0-2, the high ones in 3-5)
        const Box& domain = Geom(lev).Domain();
        Array<MultiFab,2> mom_bc;
        Array<Array<bool,2>,2> is_inflow; // [dir][side], side 0 low, 1 high
        Array<bool,2> has_inflow;
        for (int dir = 0; dir < 2; ++dir) {
            is_inflow[dir][0] = (domain_bc_type[dir  ] == "Inflow");
            is_inflow[dir][1] = (domain_bc_type[dir+3] == "Inflow");
            has_inflow[dir] = (is_inflow[dir][0] || is_inflow[dir][1]);
            if (has_inflow[dir]) {
                const MultiFab& mom = mom_mf[IntVars::xmom+dir];
                mom_bc[dir].define(mom.boxArray(), mom.DistributionMap(), 1, 0);
                MultiFab::Copy(mom_bc[dir], mom, 0, 0, 1, 0);
            }
        }

        set_cf_fill_options(lev, true);
        FillSetHorizontalMomentaCF(lev, l_time, mom_mf[IntVars::xmom], mom_mf[IntVars::ymom]);
        FillSetZMomentumCF(lev, l_time, mom_mf[IntVars::zmom]);
        set_cf_fill_options(lev, false);

        for (int dir = 0; dir < 2; ++dir) {
            if (!has_inflow[dir]) { continue; }
            // The index of the domain face on each side
            const Array<int,2> dom_face = {domain.smallEnd(dir), domain.bigEnd(dir)+1};
            for (MFIter mfi(mom_mf[IntVars::xmom+dir]); mfi.isValid(); ++mfi) {
                const Box& vbx = mfi.validbox();
                const Array4<Real>& mom_arr = mom_mf[IntVars::xmom+dir].array(mfi);
                const Array4<const Real>& bc_arr = mom_bc[dir].const_array(mfi);
                for (int side = 0; side < 2; ++side) {
                    // The index of the box's own face on that side
                    const int box_face = (side == 0) ? vbx.smallEnd(dir) : vbx.bigEnd(dir);
                    if (is_inflow[dir][side] && box_face == dom_face[side]) {
                        ParallelFor(makeSlab(vbx,dir,dom_face[side]), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                            mom_arr(i,j,k) = bc_arr(i,j,k);
                        });
                    }
                }
            }
        }
    }

    // Make sure the solver only sees the levels over which we are solving
    Vector<BoxArray>            ba_tmp;   ba_tmp.push_back(mom_mf[Vars::cons].boxArray());
    Vector<DistributionMapping> dm_tmp;   dm_tmp.push_back(mom_mf[Vars::cons].DistributionMap());
    Vector<Geometry>          geom_tmp; geom_tmp.push_back(geom[lev]);

    Box domain = geom[lev].Domain();

    MultiFab r_hse(base_state[lev], make_alias, BaseState::r0_comp, 1);

    Vector<MultiFab> rhs;
    Vector<MultiFab> phi;

    if (solverChoice.terrain_type == TerrainType::EB)
    {
        rhs.resize(1); rhs[0].define(ba_tmp[0], dm_tmp[0], 1, 0, MFInfo(), EBFactory(lev));
        phi.resize(1); phi[0].define(ba_tmp[0], dm_tmp[0], 1, 1, MFInfo(), EBFactory(lev));
    } else {
        rhs.resize(1); rhs[0].define(ba_tmp[0], dm_tmp[0], 1, 0);
        phi.resize(1); phi[0].define(ba_tmp[0], dm_tmp[0], 1, 1);
    }

    MultiFab rhs_lev(rhs[0], make_alias, 0, 1);
    MultiFab phi_lev(phi[0], make_alias, 0, 1);

    auto dx    = geom[lev].CellSizeArray();
    auto dxInv = geom[lev].InvCellSizeArray();

    // ****************************************************************************
    // A pseudo-incompressible level projects m = beta (rho u) with beta = (rho0 theta0) / rho on
    // each face, so that div(m) = div(rho0 theta0 u); it never assumes rho = rho0.  Since
    // (rho u) changes by -dt grad(phi), m changes by -dt beta grad(phi), and the constraint is
    // div(beta grad phi) = div(m*) / dt.  The same face values of beta are the coefficient of
    // the operator (through the face area factors of the terrain Poisson solver, or the b
    // coefficient with EB), scale the correction to m, and convert m back to (rho u).
    // beta is made below, once the vertical momentum holds the vertical mass flux (Omega on a
    // terrain-fitted mesh), so that the w-face beta multiplies Omega(rho u), as theta does in the
    // advective flux of (rho theta).
    // ****************************************************************************
    const bool l_pi = (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible);
    Array<MultiFab,AMREX_SPACEDIM> pi_beta;
    // With erf.if_implicit_projection on a pseudo-incompressible level, the momenta, the area
    // factors and the correction carry sigma as well as pi_beta (below):
    // m = sigma (m* - pi_beta grad phi) and div(sigma pi_beta grad phi) = div(sigma m*) - S,
    // phi the pressure correction times dt; S is not multiplied by sigma (erf-model/ERF#4887)
    // If !fixed_density, we must convert (rho u) which came in
    // to (rho0 u) which is what we will project
    if (!l_pi && !solverChoice.fixed_density[lev]) {
        ConvertForProjection(mom_mf[Vars::cons], r_hse,
                             mom_mf[IntVars::xmom],
                             mom_mf[IntVars::ymom],
                             mom_mf[IntVars::zmom],
                             Geom(lev).Domain(),
                             domain_bcs_type);
    }

    //
    // ****************************************************************************
    // Now convert the rho0w MultiFab to hold Omega rather than rhow
    // ****************************************************************************
    //
    if (solverChoice.mesh_type == MeshType::VariableDz)
    {
        // OmegaFromW below averages (rho0 u) and (rho0 v) over the faces below and above
        // each w-face, so at the lowest and highest w-face of a box it reads one face in the
        // z-ghost layer. Where a box face lies inside the domain (a BoxArray split in z) that
        // ghost face must hold the neighboring box's momentum, in the same rho0 scaling as
        // the valid faces; VelocityToMomentum and ConvertForProjection both write the valid
        // faces only. Fill the z-ghost layer here, after the conversion, so no caller has to.
        // At the domain bottom the w-face k = 0 is set to zero and nothing below it is read;
        // at the domain top the ghost face is outside the domain, which FillBoundary leaves
        // to the extrapolation in VelocityToMomentum (or the boundary fill in the time step).
        AMREX_ALWAYS_ASSERT(mom_mf[IntVars::xmom].nGrowVect()[2] >= 1 &&
                            mom_mf[IntVars::ymom].nGrowVect()[2] >= 1);
        // Where the level stops inside the domain in z there is no fine box to copy from: take
        // those faces from the coarse level first, in the projected scaling, built from coarse
        // data only.  FillBoundary below then overwrites the faces that a neighboring fine box
        // does cover.  The same call returns the coarse Omega for the level's top and bottom.
        MultiFab cf_omega_t;
        Vector<int> cf_slab_box;
        if (lev > 0) {
            set_cf_zghost_projection(lev, l_time, mom_mf[IntVars::xmom], mom_mf[IntVars::ymom],
                                     cf_omega_t, cf_slab_box);
        }
        mom_mf[IntVars::xmom].FillBoundary(IntVect(0,0,1), geom[lev].periodicity());
        mom_mf[IntVars::ymom].FillBoundary(IntVect(0,0,1), geom[lev].periodicity());

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(rhs_lev,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Array4<Real const>& rho0u_arr = mom_mf[IntVars::xmom].const_array(mfi);
            const Array4<Real const>& rho0v_arr = mom_mf[IntVars::ymom].const_array(mfi);
            const Array4<Real      >& rho0w_arr = mom_mf[IntVars::zmom].array(mfi);

            const Array4<Real const>&     z_nd = z_phys_nd[lev]->const_array(mfi);
            const Array4<Real const>&     mf_u =  mapfac[lev][MapFacType::u_x]->const_array(mfi);
            const Array4<Real const>&     mf_v =  mapfac[lev][MapFacType::v_y]->const_array(mfi);

            //
            // Define Omega from (rho0 W) but store it in the same array
            //
            Box tbz = mfi.nodaltilebox(2);
            ParallelFor(tbz, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (k == 0) {
                    rho0w_arr(i,j,k) = zero;
                } else {
                    Real rho0w = rho0w_arr(i,j,k);
                    rho0w_arr(i,j,k) = OmegaFromW(i,j,k,rho0w,
                                                  rho0u_arr,rho0v_arr,
                                                  mf_u,mf_v,z_nd,dxInv);
                }
            });
        } // mfi

        // Where the level stops inside the domain in z, the flux through its top and bottom
        // faces comes from the coarse level's Omega (see ERF_CoarseFineFaces.cpp)
        if (lev > 0) {
            set_cf_zface_omega(lev, mom_mf[IntVars::zmom], cf_omega_t, cf_slab_box);
        }
    }

    // ****************************************************************************
    // Pseudo-incompressible: m = beta (rho u) on the x- and y-faces and beta Omega(rho u) on the
    // z-faces.  beta is rho0 theta0 / rho mapped onto the faces as the advection of (rho theta)
    // maps theta (its scheme and upwind fraction, upwind side from the momenta here, which is
    // recorded in pi_upw_dir for that advection), so that
    // with rho theta = rho0 theta0 the projected m is the advective flux of (rho theta) divided by
    // the face areas and map factors; with EB, beta is the face average of
    // ConvertForProjection.
    // ****************************************************************************
    if (l_pi) {
        const IntVect ng_b = base_state[lev].nGrowVect();
        MultiFab rho0_theta0(base_state[lev].boxArray(), base_state[lev].DistributionMap(), 1, ng_b);
        MultiFab::Copy    (rho0_theta0, base_state[lev], BaseState::r0_comp , 0, 1, ng_b);
        MultiFab::Multiply(rho0_theta0, base_state[lev], BaseState::th0_comp, 0, 1, ng_b);
        if (solverChoice.terrain_type == TerrainType::EB) {
            MakeProjectionWeights(mom_mf[Vars::cons], rho0_theta0,
                                  mom_mf[IntVars::xmom], mom_mf[IntVars::ymom], mom_mf[IntVars::zmom],
                                  pi_beta, Geom(lev).Domain(), domain_bcs_type);
        } else {
            // The upwind and higher-order stencils of the faces next to the domain boundary read
            // ghost cells outside the domain, where the advection reads theta = (rho theta) / rho
            // as the boundary conditions of rho and (rho theta) fill them.  So rho0 theta0 gets its
            // ghost cells there from the boundary conditions of (rho theta) (applied to a copy of
            // the state with rho0 theta0 in place of rho theta), and is divided by the ghost-cell
            // rho, so that with rho theta = rho0 theta0 the ratio is theta in those cells too.
            const IntVect ng_c = amrex::min(mom_mf[Vars::cons].nGrowVect(), ng_b);
            // (only rho, which those conditions read, and rho0 theta0: the initial projection
            // passes the density alone)
            MultiFab pi_cons(mom_mf[Vars::cons].boxArray(), mom_mf[Vars::cons].DistributionMap(),
                             RhoTheta_comp+1, ng_c);
            MultiFab::Copy(pi_cons, mom_mf[Vars::cons], Rho_comp, Rho_comp, 1, ng_c);
            MultiFab::Copy(pi_cons, rho0_theta0, 0, RhoTheta_comp, 1, ng_c);
            if (lev > 0 && !perturbational_interp) {
                // At a coarse/fine boundary theta comes from the coarse (rho theta) and rho,
                // interpolated as the fill of the state interpolates them, so rho0 theta0 gets
                // its ghost cells there from the coarse rho0 theta0 in the same way.  With
                // erf.perturbational_interpolation the fill adds the perturbation to this level's
                // own rho0 theta0, which its ghost cells already hold.
                const IntVect ng_bc = base_state[lev-1].nGrowVect();
                MultiFab crse_r0t0(base_state[lev-1].boxArray(), base_state[lev-1].DistributionMap(), 1, ng_bc);
                MultiFab::Copy    (crse_r0t0, base_state[lev-1], BaseState::r0_comp , 0, 1, ng_bc);
                MultiFab::Multiply(crse_r0t0, base_state[lev-1], BaseState::th0_comp, 0, 1, ng_bc);
                MultiFab fine_r0t0(rho0_theta0.boxArray(), rho0_theta0.DistributionMap(), 1, ng_c);
                Vector<MultiFab*> cmf = {&crse_r0t0};
                Vector<MultiFab*> fmf = {&rho0_theta0};
                Vector<Real> ctime = {zero};
                Vector<Real> ftime = {zero};
                FillPatchTwoLevels(fine_r0t0, ng_c, IntVect(0,0,0), zero,
                                   cmf, ctime, fmf, ftime, 0, 0, 1,
                                   geom[lev-1], geom[lev], refRatio(lev-1), &cell_cons_interp,
                                   domain_bcs_type, BCVars::cons_bc + RhoTheta_comp);
                // (FillPatchTwoLevels fills nothing outside the domain, which keeps rho0 theta0
                // there until the boundary conditions below)
                const Box& dom = geom[lev].Domain();
                for (MFIter mfi(pi_cons); mfi.isValid(); ++mfi) {
                    const Box gbx = mfi.growntilebox(ng_c);
                    const Array4<      Real>& pc = pi_cons.array(mfi);
                    const Array4<const Real>& fq = fine_r0t0.const_array(mfi);
                    ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        if (dom.contains(IntVect(AMREX_D_DECL(i,j,k)))) {
                            pc(i,j,k,RhoTheta_comp) = fq(i,j,k);
                        }
                    });
                }
            }
            (*physbcs_cons[lev])(pi_cons, mom_mf[IntVars::xmom], mom_mf[IntVars::ymom],
                                 Rho_comp, 2, ng_c, l_time, BCVars::cons_bc,
                                 true, (lev == 0));
            MultiFab rho0_theta0_bc(pi_cons, amrex::make_alias, RhoTheta_comp, 1);

            const auto& adv = solverChoice.advChoice;
            MakeAdvectiveProjectionWeights(pi_cons, rho0_theta0_bc,
                                           mom_mf[IntVars::xmom], mom_mf[IntVars::ymom], mom_mf[IntVars::zmom],
                                           pi_beta,
                                           adv.dycore_horiz_adv_type, adv.dycore_vert_adv_type,
                                           adv.dycore_horiz_upw_frac, adv.dycore_vert_upw_frac,
                                           geom[lev].periodicity());

            // The upwind side beta was mapped with, for the advection from the projected state
            define_pi_upw_dir(lev);
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                MultiFab& dir = *pi_upw_dir[lev][idim];
                const MultiFab& mom = mom_mf[IntVars::xmom + idim];
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(dir,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    const Box& nbx = mfi.tilebox();
                    const Array4<      Real>& d = dir.array(mfi);
                    const Array4<const Real>& m = mom.const_array(mfi);
                    ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        d(i,j,k) = (m(i,j,k) > zero) ? one : ((m(i,j,k) < zero) ? -one : zero);
                    });
                }
            }
        }
        MultiFab::Multiply(mom_mf[IntVars::xmom], pi_beta[0], 0, 0, 1, 0);
        MultiFab::Multiply(mom_mf[IntVars::ymom], pi_beta[1], 0, 0, 1, 0);
        MultiFab::Multiply(mom_mf[IntVars::zmom], pi_beta[2], 0, 0, 1, 0);
    }

    // ****************************************************************************
    // Pseudo-incompressible source: the next update of (rho theta) adds dt (Q - div(m)), with Q
    // its non-advective tendency (diffusion and sources).  So that it keeps rho theta =
    // rho0 theta0, the projection imposes div(m) = S with
    //     S = Q + c (rho theta - rho0 theta0) / dt,
    // Q from the latest stage (pi_src) and c = erf.pi_drift_factor, which pulls back a departure
    // from rho0 theta0 that the lag of Q, processes outside the dynamics (microphysics) or the
    // coarse/fine coupling leave.  dt is the level's time step.  Not on an EB mesh, and not in
    // the initial projection, which is given the density alone (S = 0).
    // ****************************************************************************
    MultiFab pi_S;
    if (l_pi && solverChoice.terrain_type != TerrainType::EB &&
        mom_mf[Vars::cons].nComp() > RhoTheta_comp)
    {
        pi_S.define(grids[lev], dmap[lev], 1, 0);
        const Real c_drift = solverChoice.pi_drift_factor;
        const Real inv_dt  = (dt[lev] > 0.0) ? static_cast<Real>(1.0 / dt[lev]) : zero;
        const bool have_Q  = pi_src[lev] && pi_src[lev]->boxArray() == grids[lev] &&
                             pi_src[lev]->DistributionMap() == dmap[lev];
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(pi_S,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.tilebox();
            const Array4<      Real>& s_arr  = pi_S.array(mfi);
            const Array4<const Real>& c_arr  = mom_mf[Vars::cons].const_array(mfi);
            const Array4<const Real>& b_arr  = base_state[lev].const_array(mfi);
            const Array4<const Real>& dJ_arr = detJ_cc[lev]->const_array(mfi);
            const Array4<const Real>  q_arr  = have_Q ? pi_src[lev]->const_array(mfi) : Array4<const Real>{};
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (dJ_arr(i,j,k) <= zero) { s_arr(i,j,k) = zero; return; }
                const Real rt0 = b_arr(i,j,k,BaseState::r0_comp) * b_arr(i,j,k,BaseState::th0_comp);
                s_arr(i,j,k) = (have_Q ? q_arr(i,j,k) : zero)
                             + c_drift * (c_arr(i,j,k,RhoTheta_comp) - rt0) * inv_dt;
            });
        }
    }

    // ****************************************************************************
    // Implicit immersed drag (erf.if_implicit_projection): m = sigma (m* - grad phi) with
    // sigma = 1 / (1 + dt rate) on each face, so the constraint is div(sigma grad phi) = div(sigma m*)
    // ****************************************************************************
    const bool l_if_implicit = solverChoice.if_implicit_projection && apply_if_drag;
    Array<MultiFab,AMREX_SPACEDIM> if_sigma;
    if (l_if_implicit) {
        make_if_projection_sigma(lev, l_dt, if_sigma);
        MultiFab::Multiply(mom_mf[IntVars::xmom], if_sigma[0], 0, 0, 1, 0);
        MultiFab::Multiply(mom_mf[IntVars::ymom], if_sigma[1], 0, 0, 1, 0);
        MultiFab::Multiply(mom_mf[IntVars::zmom], if_sigma[2], 0, 0, 1, 0);
    }

    // ****************************************************************************
    // Allocate fluxes
    // ****************************************************************************
    Vector<Array<MultiFab,AMREX_SPACEDIM> > fluxes;
    fluxes.resize(1);
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (solverChoice.terrain_type == TerrainType::EB) {
            fluxes[0][idim].define(convert(ba_tmp[0], IntVect::TheDimensionVector(idim)), dm_tmp[0], 1, 0, MFInfo(), EBFactory(lev));
        } else {
            fluxes[0][idim].define(convert(ba_tmp[0], IntVect::TheDimensionVector(idim)), dm_tmp[0], 1, 0);
        }
        //
        // A subdomain whose RHS is already below poisson_abstol is skipped below, so its
        // fluxes are never written by a solve. They are still added to the momenta after
        // the loop, so they must start at zero (FArrayBox data is uninitialized unless
        // AMREX_DEBUG is set).
        //
        fluxes[0][idim].setVal(0.0);
    }

    // ****************************************************************************
    // Initialize phi to 0
    // (It is essential that we do this in order to fill the corners; these are never
    //  used but the Saxpy requires the values to be initialized.)
    // ****************************************************************************
    phi_lev.setVal(0.0);

    // ****************************************************************************
    // Break into subdomains
    // ****************************************************************************

    std::map<int,int> index_map;

    BoxArray ba(grids[lev]);

    Vector<MultiFab> rhs_sub; rhs_sub.resize(1);
    Vector<MultiFab> phi_sub; phi_sub.resize(1);
    Vector<Array<MultiFab,AMREX_SPACEDIM>> fluxes_sub; fluxes_sub.resize(1);

    MultiFab ax_sub, ay_sub, az_sub, dJ_sub, znd_sub;
    MultiFab mfmx_sub, mfmy_sub, mfvx_sub, mfuy_sub, mfux_sub, mfvy_sub;

    Array<MultiFab,AMREX_SPACEDIM> rho0_u_sub;
    Array<MultiFab const*, AMREX_SPACEDIM> rho0_u_const;
    Array<MultiFab,AMREX_SPACEDIM> beta_sub;
    Array<MultiFab,AMREX_SPACEDIM> sigma_sub;

    // A flat mesh whose map factors are not all one, or a pseudo-incompressible level, is
    // projected with the terrain Poisson solver
    // With the implicit immersed drag a stretched mesh is projected with it too: the hybrid FFT
    // solve has no variable coefficient, and the terrain solver takes sigma through its face
    // area factors, as it takes beta on a pseudo-incompressible level (erf-model/ERF#4887).
    // The projections of that level without the drag (the initial one, and after a regrid) use
    // the same solver, so the option needs no FFT on a stretched mesh.
    const bool use_terrain_solver = projection_uses_terrain_solver(lev) ||
                                    (solverChoice.if_drag_in_projection(lev) &&
                                     solverChoice.mesh_type == MeshType::StretchedDz);
    const bool flat_terrain_solve = use_terrain_solver && (solverChoice.mesh_type != MeshType::VariableDz);
    // The area factors are scaled before the solve (beta, sigma), so they are copies.
    // A refined level of a flat mesh with map factors other than one (projected since
    // erf-model/ERF#5328) takes sigma the same way as level 0.
    const bool scaled_areas = l_pi || (l_if_implicit && use_terrain_solver);

    // The regions the level is solved on: its subdomains, with those that meet across a periodic
    // boundary joined into one.  A joined region "wraps": it is solved with multigrid on the
    // level's periodic Geometry, which carries the correction across the boundary; the FFT
    // solvers, built for single subdomains, and the terrain solvers, which need a rectangle,
    // cannot solve it.  first_sub is a region's first subdomain, whose FFT solver an unjoined
    // region uses.
    Vector<BoxArray> regions;
    Vector<int> first_sub;
    Vector<int> region_wraps;
    for (const auto& group : group_regions_across_periodic(geom[lev], subdomains[lev])) {
        BoxList bl_region;
        for (int jsub : group) { bl_region.join(subdomains[lev][jsub].boxList()); }
        regions.push_back(BoxArray(std::move(bl_region)));
        first_sub.push_back(group[0]);
        region_wraps.push_back(group.size() > 1 ? 1 : 0);
    }

    // If we are going to solve with MLMG then we do not need to break this into subdomains
    bool will_solve_with_mlmg = false;
    if (solverChoice.mesh_type == MeshType::ConstantDz && !use_terrain_solver) {
        will_solve_with_mlmg = true;
#ifdef ERF_USE_FFT
        if (use_fft) {
            bool all_boxes_ok = true;
            for (int ireg = 0; ireg < regions.size(); ++ireg) {
                Box my_region(regions[ireg].minimalBox());
                bool boxes_make_rectangle = (my_region.numPts() == regions[ireg].numPts());
                if (!boxes_make_rectangle) {
                    all_boxes_ok = false;
                }
            } // ireg
            if (all_boxes_ok) {
                will_solve_with_mlmg = false;
            }
        } // use_fft
#else
        if (use_fft) {
            amrex::Warning("You set use_fft=true but didn't build with USE_FFT = TRUE; defaulting to MLMG");
        }
#endif
    } // No terrain or grid stretching

    // The implicit immersed drag on a constant-dz mesh with map factors of one: GMRES with the
    // FFT preconditioner where every region of the level is a rectangle, otherwise (or in a
    // build without FFT) multigrid with sigma as its face coefficient (erf-model/ERF#4887).
    // A region that wraps is solved with multigrid whatever the others are.
    bool if_solve_with_mlmg = false;
    if (l_if_implicit && solverChoice.mesh_type == MeshType::ConstantDz && !use_terrain_solver) {
#ifdef ERF_USE_FFT
        for (int ireg = 0; ireg < regions.size(); ++ireg) {
            if (!region_wraps[ireg] && regions[ireg].minimalBox().numPts() != regions[ireg].numPts()) {
                if_solve_with_mlmg = true;
            }
        }
#else
        if_solve_with_mlmg = true;
#endif
    }

    for (int ireg = 0; ireg < regions.size(); ++ireg)
    {
        const BoxArray& region = regions[ireg];
        const bool wraps = (region_wraps[ireg] != 0);
#ifdef ERF_USE_FFT
        const int isub = first_sub[ireg];
#endif

        BoxList bl_sub;
        Vector<int> dm_sub;

        for (int j = 0; j < ba.size(); j++)
        {
            if (region.intersects(ba[j]))
            {
                //
                // Note that bl_sub.size() is effectively a counter which is
                // incremented above
                //
                // if (ParallelDescriptor::MyProc() == j) {
                // }
                index_map[bl_sub.size()] = j;

                bl_sub.push_back(grids[lev][j]);
                dm_sub.push_back(dmap[lev][j]);
            } // intersects
        } // loop over ba (j)

        BoxArray ba_sub(bl_sub);

        BoxList bl2d_sub = ba_sub.boxList();
        for (auto& b : bl2d_sub) {
            b.setRange(2,0);
        }
        BoxArray ba2d_sub(std::move(bl2d_sub));

        // Define MultiFabs that hold only the data in this particular subdomain
        if (solverChoice.terrain_type == TerrainType::EB) {
            if (ba_sub != ba) {
                amrex::Print() << "EB Solves with multiple regions is not yet supported" << std::endl;
            }
            rhs_sub[0].define(ba_sub, DistributionMapping(dm_sub), 1, rhs_lev.nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
            phi_sub[0].define(ba_sub, DistributionMapping(dm_sub), 1, phi_lev.nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));

            mfmx_sub.define(ba2d_sub, DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::m_x]->nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
            mfmy_sub.define(ba2d_sub, DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::m_y]->nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
            mfvx_sub.define(convert(ba2d_sub, IntVect(0,1,0)), DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::v_x]->nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
            mfuy_sub.define(convert(ba2d_sub, IntVect(1,0,0)), DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::u_y]->nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
              dJ_sub.define(ba_sub, DistributionMapping(dm_sub), 1, detJ_cc[lev]->nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));

            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                fluxes_sub[0][idim].define(convert(ba_sub, IntVect::TheDimensionVector(idim)), DistributionMapping(dm_sub), 1,
                                                   IntVect::TheZeroVector(), MFInfo{}.SetAlloc(false), EBFactory(lev));
            }
            rho0_u_sub[0].define(convert(ba_sub, IntVect::TheDimensionVector(0)), DistributionMapping(dm_sub), 1,
                                         mom_mf[IntVars::xmom].nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
            rho0_u_sub[1].define(convert(ba_sub, IntVect::TheDimensionVector(1)), DistributionMapping(dm_sub), 1,
                                         mom_mf[IntVars::ymom].nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
            rho0_u_sub[2].define(convert(ba_sub, IntVect::TheDimensionVector(2)), DistributionMapping(dm_sub), 1,
                                         mom_mf[IntVars::zmom].nGrowVect(), MFInfo{}.SetAlloc(false), EBFactory(lev));
        } else {
            rhs_sub[0].define(ba_sub, DistributionMapping(dm_sub), 1, rhs_lev.nGrowVect(), MFInfo{}.SetAlloc(false));
            phi_sub[0].define(ba_sub, DistributionMapping(dm_sub), 1, phi_lev.nGrowVect(), MFInfo{}.SetAlloc(false));

            mfmx_sub.define(ba2d_sub, DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::m_x]->nGrowVect(), MFInfo{}.SetAlloc(false));
            mfmy_sub.define(ba2d_sub, DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::m_y]->nGrowVect(), MFInfo{}.SetAlloc(false));
            mfvx_sub.define(convert(ba2d_sub, IntVect(0,1,0)), DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::v_x]->nGrowVect(), MFInfo{}.SetAlloc(false));
            mfuy_sub.define(convert(ba2d_sub, IntVect(1,0,0)), DistributionMapping(dm_sub), 1, mapfac[lev][MapFacType::u_y]->nGrowVect(), MFInfo{}.SetAlloc(false));
              dJ_sub.define(ba_sub, DistributionMapping(dm_sub), 1, detJ_cc[lev]->nGrowVect(), MFInfo{}.SetAlloc(false));

            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                fluxes_sub[0][idim].define(convert(ba_sub, IntVect::TheDimensionVector(idim)), DistributionMapping(dm_sub), 1,
                                                   IntVect::TheZeroVector(), MFInfo{}.SetAlloc(false));
            }
            rho0_u_sub[0].define(convert(ba_sub, IntVect::TheDimensionVector(0)), DistributionMapping(dm_sub), 1,
                                         mom_mf[IntVars::xmom].nGrowVect(), MFInfo{}.SetAlloc(false));
            rho0_u_sub[1].define(convert(ba_sub, IntVect::TheDimensionVector(1)), DistributionMapping(dm_sub), 1,
                                         mom_mf[IntVars::ymom].nGrowVect(), MFInfo{}.SetAlloc(false));
            rho0_u_sub[2].define(convert(ba_sub, IntVect::TheDimensionVector(2)), DistributionMapping(dm_sub), 1,
                                         mom_mf[IntVars::zmom].nGrowVect(), MFInfo{}.SetAlloc(false));
        }

        // Link the new MultiFabs to the FABs in the original MultiFabs (no copy required)
        for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi)
        {
            int orig_index = index_map[mfi.index()];
            rhs_sub[0].setFab(mfi, FArrayBox(rhs_lev[orig_index], amrex::make_alias, 0, 1));
            phi_sub[0].setFab(mfi, FArrayBox(phi_lev[orig_index], amrex::make_alias, 0, 1));

            mfmx_sub.setFab(mfi, FArrayBox((*mapfac[lev][MapFacType::m_x])[orig_index], amrex::make_alias, 0, 1));
            mfmy_sub.setFab(mfi, FArrayBox((*mapfac[lev][MapFacType::m_y])[orig_index], amrex::make_alias, 0, 1));
            mfvx_sub.setFab(mfi, FArrayBox((*mapfac[lev][MapFacType::v_x])[orig_index], amrex::make_alias, 0, 1));
            mfuy_sub.setFab(mfi, FArrayBox((*mapfac[lev][MapFacType::u_y])[orig_index], amrex::make_alias, 0, 1));

            fluxes_sub[0][0].setFab(mfi,FArrayBox(fluxes[0][0][orig_index], amrex::make_alias, 0, 1));
            fluxes_sub[0][1].setFab(mfi,FArrayBox(fluxes[0][1][orig_index], amrex::make_alias, 0, 1));
            fluxes_sub[0][2].setFab(mfi,FArrayBox(fluxes[0][2][orig_index], amrex::make_alias, 0, 1));

            rho0_u_sub[0].setFab(mfi,FArrayBox(mom_mf[IntVars::xmom][orig_index], amrex::make_alias, 0, 1));
            rho0_u_sub[1].setFab(mfi,FArrayBox(mom_mf[IntVars::ymom][orig_index], amrex::make_alias, 0, 1));
            rho0_u_sub[2].setFab(mfi,FArrayBox(mom_mf[IntVars::zmom][orig_index], amrex::make_alias, 0, 1));
        }

        rho0_u_const[0] = &rho0_u_sub[0];
        rho0_u_const[1] = &rho0_u_sub[1];
        rho0_u_const[2] = &rho0_u_sub[2];

        if (l_if_implicit) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                sigma_sub[idim].define(convert(ba_sub, IntVect::TheDimensionVector(idim)), DistributionMapping(dm_sub), 1,
                                       IntVect::TheZeroVector(), MFInfo{}.SetAlloc(false));
            }
            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi) {
                int orig_index = index_map[mfi.index()];
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    sigma_sub[idim].setFab(mfi, FArrayBox(if_sigma[idim][orig_index], amrex::make_alias, 0, 1));
                }
            }
        }

        if (l_pi && use_terrain_solver) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                beta_sub[idim].define(convert(ba_sub, IntVect::TheDimensionVector(idim)), DistributionMapping(dm_sub), 1,
                                      IntVect::TheZeroVector(), MFInfo{}.SetAlloc(false));
            }
            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi) {
                int orig_index = index_map[mfi.index()];
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    beta_sub[idim].setFab(mfi, FArrayBox(pi_beta[idim][orig_index], amrex::make_alias, 0, 1));
                }
            }
        }

        if (solverChoice.mesh_type != MeshType::ConstantDz || use_terrain_solver) {
            // On a pseudo-incompressible level the area factors are scaled by beta before the
            // solve (and by sigma with the implicit immersed drag), so they are copies rather than
            // aliases of the level's: multiplying and then dividing the level's own would not give
            // them back bit for bit
            ax_sub.define(convert(ba_sub,IntVect(1,0,0)), DistributionMapping(dm_sub), 1,
                          ax[lev]->nGrowVect(), MFInfo{}.SetAlloc(scaled_areas));
            ay_sub.define(convert(ba_sub,IntVect(0,1,0)), DistributionMapping(dm_sub), 1,
                          ay[lev]->nGrowVect(), MFInfo{}.SetAlloc(scaled_areas));
            az_sub.define(convert(ba_sub,IntVect(0,0,1)), DistributionMapping(dm_sub), 1,
                          az[lev]->nGrowVect(), MFInfo{}.SetAlloc(scaled_areas));
            znd_sub.define(convert(ba_sub,IntVect(1,1,1)), DistributionMapping(dm_sub), 1,
                           z_phys_nd[lev]->nGrowVect(), MFInfo{}.SetAlloc(false));
            // The map factors on u and v faces that only the terrain path uses.  Every array a
            // loop over this subdomain's boxes reads must be a subdomain alias: the level's own
            // MultiFabs are numbered over all of the level's boxes.
            mfux_sub.define(mfuy_sub.boxArray(), mfuy_sub.DistributionMap(), 1,
                            mapfac[lev][MapFacType::u_x]->nGrowVect(), MFInfo{}.SetAlloc(false));
            mfvy_sub.define(mfvx_sub.boxArray(), mfvx_sub.DistributionMap(), 1,
                            mapfac[lev][MapFacType::v_y]->nGrowVect(), MFInfo{}.SetAlloc(false));

            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi) {
                int orig_index = index_map[mfi.index()];
                if (scaled_areas) {
                    ax_sub[mfi].copy<RunOn::Device>((*ax[lev])[orig_index]);
                    ay_sub[mfi].copy<RunOn::Device>((*ay[lev])[orig_index]);
                    az_sub[mfi].copy<RunOn::Device>((*az[lev])[orig_index]);
                } else {
                    ax_sub.setFab(mfi, FArrayBox((*ax[lev])[orig_index], amrex::make_alias, 0, 1));
                    ay_sub.setFab(mfi, FArrayBox((*ay[lev])[orig_index], amrex::make_alias, 0, 1));
                    az_sub.setFab(mfi, FArrayBox((*az[lev])[orig_index], amrex::make_alias, 0, 1));
                }
                znd_sub.setFab(mfi, FArrayBox((*z_phys_nd[lev])[orig_index], amrex::make_alias, 0, 1));
                dJ_sub.setFab(mfi, FArrayBox((*detJ_cc[lev])[orig_index], amrex::make_alias, 0, 1));
                mfux_sub.setFab(mfi, FArrayBox((*mapfac[lev][MapFacType::u_x])[orig_index], amrex::make_alias, 0, 1));
                mfvy_sub.setFab(mfi, FArrayBox((*mapfac[lev][MapFacType::v_y])[orig_index], amrex::make_alias, 0, 1));
            }
        }

        if (solverChoice.terrain_type == TerrainType::EB) {
            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi) {
                int orig_index = index_map[mfi.index()];
                dJ_sub.setFab(mfi, FArrayBox((*detJ_cc[lev])[orig_index], amrex::make_alias, 0, 1));
            }
        }

        // ****************************************************************************
        // Compute divergence which will form RHS
        // Note that we replace "rho0w" with the contravariant momentum, Omega
        // ****************************************************************************

        compute_divergence(lev, rhs_sub[0], rho0_u_const, mfmx_sub, mfmy_sub, mfvx_sub, mfuy_sub,
                           ax_sub, ay_sub, dJ_sub, geom_tmp[0]);

        Real rhsnorm;

        // Max norm over the entire MultiFab
        rhsnorm = rhs_sub[0].norm0();

        if (mg_verbose > 0) {
            bool local = false;
            Real sum = volWgtSumMF(lev,rhs_sub[0],0,dJ_sub,mfmx_sub,mfmy_sub,false,local);
            Print() << "Max/L2 norm of divergence before solve in subdomain " << ireg << " at level " << lev << " : " << rhsnorm << " " <<
                        rhs_sub[0].norm2() << " and volume-weighted sum " << sum << std::endl;
        }

        if (lev == 0 && solverChoice.use_real_bcs)
        {
            // We always use VariableDz if use_real_bcs is true
            AMREX_ALWAYS_ASSERT(solverChoice.mesh_type == MeshType::VariableDz);

            // Note that we always impose the projections one level at a time so this will always be a vector of length 1
            Array<MultiFab*, AMREX_SPACEDIM> rho0_u_vec =
               {&mom_mf[IntVars::xmom], &mom_mf[IntVars::ymom], &mom_mf[IntVars::zmom]};
            Array<MultiFab*, AMREX_SPACEDIM> area_vec = {ax[lev].get(), ay[lev].get(), az[lev].get()};
            //
            // Modify ax,ay,ax to include the map factors as used in the divergence calculation
            // We do this here so that it is seen in the call to enforceInOutSolvability
            //
            for (MFIter mfi(rhs_lev); mfi.isValid(); ++mfi)
            {
                Box xbx = mfi.nodaltilebox(0);
                Box ybx = mfi.nodaltilebox(1);
                Box zbx = mfi.nodaltilebox(2);
                const Array4<Real      >& ax_ar = ax[lev]->array(mfi);
                const Array4<Real      >& ay_ar = ay[lev]->array(mfi);
                const Array4<Real      >& az_ar = az[lev]->array(mfi);
                const Array4<Real const>& mf_uy = mapfac[lev][MapFacType::u_y]->const_array(mfi);
                const Array4<Real const>& mf_vx = mapfac[lev][MapFacType::v_x]->const_array(mfi);
                const Array4<Real const>& mf_mx = mapfac[lev][MapFacType::m_x]->const_array(mfi);
                const Array4<Real const>& mf_my = mapfac[lev][MapFacType::m_y]->const_array(mfi);
                ParallelFor(xbx,ybx,zbx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ax_ar(i,j,k) /= mf_uy(i,j,0);
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ay_ar(i,j,k) /= mf_vx(i,j,0);
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    az_ar(i,j,k) /= (mf_mx(i,j,0)*mf_my(i,j,0));
                });
            } // mfi

            if (mg_verbose > 0) {
                Print() << "Calling enforceInOutSolvability" << std::endl;
            }
            enforceInOutSolvability(lev, rho0_u_vec, area_vec, geom[lev]);

            //
            // Return ax,ay,ax to their original definition
            //
            for (MFIter mfi(rhs_lev); mfi.isValid(); ++mfi)
            {
                Box xbx = mfi.nodaltilebox(0);
                Box ybx = mfi.nodaltilebox(1);
                Box zbx = mfi.nodaltilebox(2);
                const Array4<Real      >& ax_ar = ax[lev]->array(mfi);
                const Array4<Real      >& ay_ar = ay[lev]->array(mfi);
                const Array4<Real      >& az_ar = az[lev]->array(mfi);
                const Array4<Real const>& mf_uy = mapfac[lev][MapFacType::u_y]->const_array(mfi);
                const Array4<Real const>& mf_vx = mapfac[lev][MapFacType::v_x]->const_array(mfi);
                const Array4<Real const>& mf_mx = mapfac[lev][MapFacType::m_x]->const_array(mfi);
                const Array4<Real const>& mf_my = mapfac[lev][MapFacType::m_y]->const_array(mfi);
                ParallelFor(xbx,ybx,zbx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ax_ar(i,j,k) *= mf_uy(i,j,0);
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ay_ar(i,j,k) *= mf_vx(i,j,0);
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    az_ar(i,j,k) *= (mf_mx(i,j,0)*mf_my(i,j,0));
                });
            } // mfi

            compute_divergence(lev, rhs_lev, rho0_u_const, *mapfac[lev][MapFacType::m_x],
                               *mapfac[lev][MapFacType::m_y], *mapfac[lev][MapFacType::v_x],
                               *mapfac[lev][MapFacType::u_y], *ax[lev], *ay[lev],
                               *detJ_cc[lev], geom_tmp[0]);

            // Re-define max norm over the entire MultiFab
            rhsnorm = rhs_lev.norm0();

            if (mg_verbose > 0)
            {
                bool local = false;
                Real sum = volWgtSumMF(lev,rhs_sub[0],0,dJ_sub,mfmx_sub,mfmy_sub,false,local);
                Print() << "Max/L2 norm of divergence before solve at level " << lev << " : " << rhsnorm << " " <<
                            rhs_lev.norm2() << " and volume-weighted sum " << sum << std::endl;
            }
        } // lev 0 && use_real_bcs

        // Pseudo-incompressible: impose div(m) = S (see pi_S above)
        if (pi_S.ok()) {
            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi) {
                const int orig_index = index_map[mfi.index()];
                const Box& bx = mfi.validbox();
                const Array4<      Real>& r_arr = rhs_sub[0].array(mfi);
                const Array4<const Real>& s_arr = pi_S.const_array(orig_index);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    r_arr(i,j,k) -= s_arr(i,j,k);
                });
            }
        }

        // *******************************************************************************************
        // Enforce solvability if the problem is singular (i.e all sides Neumann or periodic)
        // Note that solves at lev > 0 are always singular because we impose Neumann bc's on all sides
        // *******************************************************************************************
        // The problem is singular unless the region reaches a Dirichlet face of the domain: an
        // Outflow or Open face, a lateral one only without real boundary conditions, as in
        // get_fft_bc.  Level 0 reaches every face; a region of a refined level only some.
        bool is_singular = true;
        {
            const Box my_region(region.minimalBox());
            for (OrientationIter oit; oit; ++oit) {
                const Orientation ori = oit();
                const int dir = ori.coordDir();
                const bool reaches = ori.isLow() ? (my_region.smallEnd(dir) == domain.smallEnd(dir))
                                                 : (my_region.bigEnd(dir)   == domain.bigEnd(dir));
                const std::string& bc_type = domain_bc_type[ori];
                if (reaches && (bc_type == "Outflow" || bc_type == "Open") &&
                    (dir == 2 || !solverChoice.use_real_bcs)) {
                    is_singular = false;
                }
            }
        }

        if (is_singular)
        {
            bool local = false;
            Real sum = volWgtSumMF(lev,rhs_sub[0],0,dJ_sub,mfmx_sub,mfmy_sub,false,local);

            Real vol;
            if (use_terrain_solver) {
                // The weight of the mean is dJ / (m_x m_y), in the sum and in the volume: the
                // equation solved below is A phi = rhs / (m_x m_y), and dJ is the left null
                // vector of A.  With map factors of one this is dJ.sum() bit for bit.
                MultiFab wgt(dJ_sub.boxArray(), dJ_sub.DistributionMap(), 1, 0);
                for (MFIter mfi(wgt); mfi.isValid(); ++mfi) {
                    const Array4<Real      >& w_arr  = wgt.array(mfi);
                    const Array4<Real const>& dJ_arr = dJ_sub.const_array(mfi);
                    const Array4<Real const>& mx_arr = mfmx_sub.const_array(mfi);
                    const Array4<Real const>& my_arr = mfmy_sub.const_array(mfi);
                    ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
                        w_arr(i,j,k) = dJ_arr(i,j,k) / (mx_arr(i,j,0) * my_arr(i,j,0));
                    });
                }
                vol = wgt.sum();
            } else if (solverChoice.mesh_type == MeshType::ConstantDz) {
                vol = rhs_sub[0].boxArray().numPts();
            } else {
                vol = dJ_sub.sum();
            }

            sum /= (vol * dx[0] * dx[1] * dx[2]);

            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi)
            {
                rhs_sub[0][mfi.index()].template minus<RunOn::Device>(sum);
            }
            if (mg_verbose > 0) {
                amrex::Print() << " Subtracting " << sum << " from rhs in subdomain " << ireg << std::endl;

                sum = volWgtSumMF(lev,rhs_sub[0],0,dJ_sub,mfmx_sub,mfmy_sub,false,local);
                Print() << "Sum after subtraction " << sum << " in subdomain " << ireg << std::endl;
            }

        } // if is_singular

        rhsnorm = rhs_sub[0].norm0();

        // ****************************************************************************
        // No need to build the solver if RHS == 0
        // ****************************************************************************
        if (rhsnorm <= solverChoice.poisson_abstol) continue; // this subdomain only

        double start_step = ParallelDescriptor::second();

        if (mg_verbose > 0) {
            amrex::Print() << " Solving in subdomain " << ireg << " of " << regions.size() << " bins at level " << lev << std::endl;
        }

        if (use_terrain_solver) {
            //
            // compute_divergence carries m_x m_y, so adding the map-factor scaled fluxes changes
            // the divergence by m_x m_y (A phi): the equation to solve is A phi = rhs / (m_x m_y)
            //
            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi)
            {
                const Array4<Real      >& rhs_arr = rhs_sub[0].array(mfi);
                const Array4<Real const>& mx_arr  = mfmx_sub.const_array(mfi);
                const Array4<Real const>& my_arr  = mfmy_sub.const_array(mfi);
                ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    rhs_arr(i,j,k) /= (mx_arr(i,j,0) * my_arr(i,j,0));
                });
            }
            //
            // Modify ax,ay,ax to include the map factors as used in the divergence calculation
            // We do this here to set the coefficients used in the stencil -- the extra factor
            // of the mapfac comes from the gradient
            //
            // On a pseudo-incompressible level they also carry beta, the coefficient of
            // div(beta grad phi), on the valid faces (the solvers read no others)
            //
            if (l_pi) {
                MultiFab::Multiply(ax_sub, beta_sub[0], 0, 0, 1, 0);
                MultiFab::Multiply(ay_sub, beta_sub[1], 0, 0, 1, 0);
                MultiFab::Multiply(az_sub, beta_sub[2], 0, 0, 1, 0);
            }
            // With the implicit immersed drag they carry sigma, the coefficient of
            // div(sigma grad phi)
            if (l_if_implicit) {
                MultiFab::Multiply(ax_sub, sigma_sub[0], 0, 0, 1, 0);
                MultiFab::Multiply(ay_sub, sigma_sub[1], 0, 0, 1, 0);
                MultiFab::Multiply(az_sub, sigma_sub[2], 0, 0, 1, 0);
            }
            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi)
            {
                Box xbx = mfi.nodaltilebox(0);
                Box ybx = mfi.nodaltilebox(1);
                Box zbx = mfi.nodaltilebox(2);
                const Array4<Real      >& ax_ar = ax_sub.array(mfi);
                const Array4<Real      >& ay_ar = ay_sub.array(mfi);
                const Array4<Real      >& az_ar = az_sub.array(mfi);
                const Array4<Real const>& mf_ux = mfux_sub.const_array(mfi);
                const Array4<Real const>& mf_uy = mfuy_sub.const_array(mfi);
                const Array4<Real const>& mf_vx = mfvx_sub.const_array(mfi);
                const Array4<Real const>& mf_vy = mfvy_sub.const_array(mfi);
                const Array4<Real const>& mf_mx = mfmx_sub.const_array(mfi);
                const Array4<Real const>& mf_my = mfmy_sub.const_array(mfi);
                ParallelFor(xbx,ybx,zbx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ax_ar(i,j,k) *= (mf_ux(i,j,0) / mf_uy(i,j,0));
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ay_ar(i,j,k) *= (mf_vy(i,j,0) / mf_vx(i,j,0));
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    az_ar(i,j,k) /= (mf_mx(i,j,0)*mf_my(i,j,0));
                });
            } // mfi
        }

        if (solverChoice.terrain_type != TerrainType::EB) {

        Box my_region(region.minimalBox());
        bool boxes_make_rectangle = (my_region.numPts() == region.numPts());

        // ****************************************************************************
        // No terrain or grid stretching
        // ****************************************************************************
        if (solverChoice.mesh_type == MeshType::ConstantDz && !use_terrain_solver) {
            // A region that wraps is solved with multigrid on the level's periodic Geometry, as
            // without the drag
            if (l_if_implicit && (if_solve_with_mlmg || wraps)) {
                solve_with_if_mlmg(lev, rhs_sub, phi_sub, fluxes_sub,
                                   {&sigma_sub[0], &sigma_sub[1], &sigma_sub[2]});
            } else if (l_if_implicit) {
                solve_with_if_gmres(lev, my_region, rhs_sub[0], phi_sub[0], fluxes_sub[0],
                                    {&sigma_sub[0], &sigma_sub[1], &sigma_sub[2]});
            } else if (will_solve_with_mlmg || wraps) {
                solve_with_mlmg(lev, rhs_sub, phi_sub, fluxes_sub, geom[lev], ref_ratio, domain_bc_type,
                                mg_verbose, solverChoice.poisson_reltol, solverChoice.poisson_abstol);
            } else {
#ifdef ERF_USE_FFT
                solve_with_fft(lev, isub, my_region, rhs_sub[0], phi_sub[0], fluxes_sub[0]);
#endif
            }
        } // No terrain or grid stretching
        // ****************************************************************************
        // Grid stretching (flat terrain)
        // ****************************************************************************
        else if (solverChoice.mesh_type == MeshType::StretchedDz && !use_terrain_solver) {
            // The hybrid FFT solver handles a stretched mesh, and it is tridiagonal in z.
            // A subdomain whose RHS is already zero was skipped above, so this stops only a
            // projection that would have to do something (issue #4281).
            if (geom[lev].isPeriodic(2)) {
                amrex::Abort("The projection (erf.compressibility_type or erf.project_initial_velocity) on a "
                             "stretched mesh (erf.grid_stretching_ratio, erf.initial_dz or "
                             "erf.terrain_z_levels) needs a non-periodic z direction");
            }
            if (!boxes_make_rectangle || wraps) {
                // The FFT needs a single rectangle; multigrid does not
                solve_with_flat_mlmg(lev, my_region, rhs_sub[0], phi_sub[0], fluxes_sub[0],
                                     ax_sub, ay_sub, az_sub, dJ_sub, znd_sub);
            } else {
#ifndef ERF_USE_FFT
                amrex::Abort("Rebuild with USE_FFT = TRUE so you can use the FFT solver");
#else
                if (!use_fft) {
                    amrex::Warning("Using FFT even though you didn't set use_fft to true; it's the best choice");
                }
                solve_with_fft(lev, isub, my_region, rhs_sub[0], phi_sub[0], fluxes_sub[0]);
#endif
            }
        } // grid stretching

        // ****************************************************************************
        // General terrain, or a flat mesh with map factors other than one
        // ****************************************************************************
        else if (use_terrain_solver) {
            // erf.terrain_poisson_solver applies to terrain-fitted meshes only; a flat mesh
            // uses MLTerrainPoisson, which needs no FFT
            if (flat_terrain_solve && (!boxes_make_rectangle || wraps)) {
                // MLTerrainPoisson needs a rectangle; on a flat mesh MLABecLaplacian solves the
                // same equation without one
                solve_with_flat_mlmg(lev, my_region, rhs_sub[0], phi_sub[0], fluxes_sub[0],
                                     ax_sub, ay_sub, az_sub, dJ_sub, znd_sub);
            } else if (wraps) {
                amrex::Abort("The projection on a terrain-fitted mesh: two refined regions of level " + std::to_string(lev) +
                             " meet across the periodic boundary, which is not supported; keep the refinement on one side of it");
            } else if (flat_terrain_solve || solverChoice.terrain_poisson_solver != TerrainPoissonSolver::gmres_fft) {
                // amrex::MLTerrainPoisson, multigrid alone or under GMRES; no FFT needed.
                // Its z-face slope terms have no m_x^2, m_y^2 (TerrainPoisson's do, see
                // terrpoisson_flux_z): the divergence is removed all the same, but on sloping
                // terrain with map factors other than one the w correction differs from
                // (1/h_zeta) d(phi)/d(zeta) by (m^2 - 1) times the slope terms
                if (!boxes_make_rectangle) {
                    amrex::Abort("erf.terrain_poisson_solver = mlmg or gmres_mlmg needs the boxes of each "
                                 "region of a level to make a rectangle");
                }
                solve_with_terrain_mlmg(lev, my_region, rhs_sub[0], phi_sub[0], fluxes_sub[0],
                                        ax_sub, ay_sub, az_sub, dJ_sub, znd_sub,
                                        !flat_terrain_solve &&
                                        solverChoice.terrain_poisson_solver == TerrainPoissonSolver::gmres_mlmg);
            } else {
#ifdef ERF_USE_FFT
                if (!boxes_make_rectangle) {
                    amrex::Abort("FFT preconditioner for GMRES won't work unless the union of boxes is rectangular");
                } else {
                    solve_with_gmres(lev, my_region, rhs_sub[0], phi_sub[0], fluxes_sub[0], ax_sub, ay_sub, az_sub, dJ_sub, znd_sub,
                                     mfux_sub, mfvy_sub);
                }
#else
                amrex::Abort("Rebuild with USE_FFT = TRUE so you can use the FFT preconditioner for GMRES, "
                             "or set erf.terrain_poisson_solver = mlmg");
#endif
            } // gmres_fft

            //
            // The lateral fluxes carry the map factor, as the divergence does
            //
            for (MFIter mfi(rhs_sub[0]); mfi.isValid(); ++mfi)
            {
                Box xbx = mfi.nodaltilebox(0);
                Box ybx = mfi.nodaltilebox(1);
                const Array4<Real      >& fx_ar = fluxes_sub[0][0].array(mfi);
                const Array4<Real      >& fy_ar = fluxes_sub[0][1].array(mfi);
                const Array4<Real const>& mf_ux = mfux_sub.const_array(mfi);
                const Array4<Real const>& mf_vy = mfvy_sub.const_array(mfi);
                ParallelFor(xbx,ybx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    fx_ar(i,j,k) *= mf_ux(i,j,0);
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    fy_ar(i,j,k) *= mf_vy(i,j,0);
                });
            } // mfi

            //
            // Restore ax,ay,ax to their original definitions (scaled by beta or sigma they are
            // copies, which are not used again)
            //
            for (MFIter mfi(rhs_sub[0]); !scaled_areas && mfi.isValid(); ++mfi)
            {
                Box xbx = mfi.nodaltilebox(0);
                Box ybx = mfi.nodaltilebox(1);
                Box zbx = mfi.nodaltilebox(2);
                const Array4<Real      >& ax_ar = ax_sub.array(mfi);
                const Array4<Real      >& ay_ar = ay_sub.array(mfi);
                const Array4<Real      >& az_ar = az_sub.array(mfi);
                const Array4<Real const>& mf_ux = mfux_sub.const_array(mfi);
                const Array4<Real const>& mf_uy = mfuy_sub.const_array(mfi);
                const Array4<Real const>& mf_vx = mfvx_sub.const_array(mfi);
                const Array4<Real const>& mf_vy = mfvy_sub.const_array(mfi);
                const Array4<Real const>& mf_mx = mfmx_sub.const_array(mfi);
                const Array4<Real const>& mf_my = mfmy_sub.const_array(mfi);
                ParallelFor(xbx,ybx,zbx,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ax_ar(i,j,k) *= (mf_uy(i,j,0) / mf_ux(i,j,0));
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    ay_ar(i,j,k) *= (mf_vx(i,j,0) / mf_vy(i,j,0));
                },
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    az_ar(i,j,k) *= (mf_mx(i,j,0)*mf_my(i,j,0));
                });
            } // mfi

        } // use_terrain_solver

        // ****************************************************************************
        // Print time in solve
        // ****************************************************************************
        double end_step = ParallelDescriptor::second();
        if (mg_verbose > 0) {
            amrex::Print() << "Time in solve " << end_step - start_step << std::endl;
        }

        } // not EB
    } // loop over regions (ireg)

    // ****************************************************************************
    // When using multigrid we can solve for all of the level at once, even if there
    //      are disjoint regions
    // ****************************************************************************
    if (solverChoice.terrain_type == TerrainType::EB) {
        double start_step_eb = ParallelDescriptor::second();
        solve_with_EB_mlmg(lev, rhs_sub, phi_sub, fluxes_sub,
                           *(get_eb(lev).get_const_factory()),
                           *(get_eb(lev).get_u_const_factory()),
                           *(get_eb(lev).get_v_const_factory()),
                           *(get_eb(lev).get_w_const_factory()),
                           geom[lev], ref_ratio, domain_bc_type,
                           mg_verbose, solverChoice.poisson_reltol, solverChoice.poisson_abstol,
                           l_pi ? &pi_beta : nullptr);
        double end_step_eb = ParallelDescriptor::second();
        if (mg_verbose > 0) {
            amrex::Print() << "Time in solve " << end_step_eb - start_step_eb << std::endl;
        }
    }

    // ****************************************************************************
    // Define gradp from fluxes -- note that fluxes is dt * change in Gp
    //   (weighted by map factor!)
    // ****************************************************************************
    MultiFab::Saxpy(gradp[lev][GpVars::gpx],-one/l_dt,fluxes[0][0],0,0,1,0);
    MultiFab::Saxpy(gradp[lev][GpVars::gpy],-one/l_dt,fluxes[0][1],0,0,1,0);
    MultiFab::Saxpy(gradp[lev][GpVars::gpz],-one/l_dt,fluxes[0][2],0,0,1,0);

    // ****************************************************************************
    // Subtract dt grad(phi) from the momenta (rho0u, rho0v, Omega); with the implicit
    // immersed drag the momenta already hold sigma m*, and the pressure part is sigma dt grad(phi)
    // (gradp above keeps the pressure gradient itself)
    // ****************************************************************************
    if (l_if_implicit) {
        MultiFab::Multiply(fluxes[0][0], if_sigma[0], 0, 0, 1, 0);
        MultiFab::Multiply(fluxes[0][1], if_sigma[1], 0, 0, 1, 0);
        MultiFab::Multiply(fluxes[0][2], if_sigma[2], 0, 0, 1, 0);
    }
    // ... and on a pseudo-incompressible level the correction to m = beta (rho u) is beta dt grad(phi)
    if (l_pi) {
        MultiFab::Multiply(fluxes[0][0], pi_beta[0], 0, 0, 1, 0);
        MultiFab::Multiply(fluxes[0][1], pi_beta[1], 0, 0, 1, 0);
        MultiFab::Multiply(fluxes[0][2], pi_beta[2], 0, 0, 1, 0);
    }
    MultiFab::Add(mom_mf[IntVars::xmom],fluxes[0][0],0,0,1,0);
    MultiFab::Add(mom_mf[IntVars::ymom],fluxes[0][1],0,0,1,0);
    MultiFab::Add(mom_mf[IntVars::zmom],fluxes[0][2],0,0,1,0);

    gradp[lev][GpVars::gpx].FillBoundary(geom_tmp[0].periodicity());
    gradp[lev][GpVars::gpy].FillBoundary(geom_tmp[0].periodicity());
    gradp[lev][GpVars::gpz].FillBoundary(geom_tmp[0].periodicity());

    //
    // This call is only to verify the divergence after the solve
    // It is important we do this before computing the rho0w_arr from Omega back to rho0w
    //
    // ****************************************************************************
    // THIS IS SIMPLY VERIFYING THE DIVERGENCE AFTER THE SOLVE
    // ****************************************************************************
    //
    if (mg_verbose > 0)
    {
        rho0_u_const[0] = &mom_mf[IntVars::xmom];
        rho0_u_const[1] = &mom_mf[IntVars::ymom];
        rho0_u_const[2] = &mom_mf[IntVars::zmom];

        compute_divergence(lev, rhs_lev, rho0_u_const, *mapfac[lev][MapFacType::m_x],
                           *mapfac[lev][MapFacType::m_y], *mapfac[lev][MapFacType::v_x],
                           *mapfac[lev][MapFacType::u_y], *ax[lev], *ay[lev],
                           *detJ_cc[lev], geom_tmp[0]);

        bool local = false;
        Real sum = volWgtSumMF(lev,rhs_lev,0,*detJ_cc[lev],*mapfac[lev][MapFacType::m_x],*mapfac[lev][MapFacType::m_y],false,local);

        if (mg_verbose > 0) {
            Print() << "Max/L2 norm of divergence after  solve at level " << lev << " : " << rhs_lev.norm0() << " " <<
                        rhs_lev.norm2() << " and volume-weighted sum " << sum << std::endl;
        }

#if 0
         // FOR DEBUGGING ONLY
         for ( MFIter mfi(rhs_lev,TilingIfNotGPU()); mfi.isValid(); ++mfi)
         {
            const Array4<Real const>& rhs_arr = rhs_lev.const_array(mfi);
            Box bx = mfi.validbox();
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                if (std::abs(rhs_arr(i,j,k)) > Real(1.e-10)) {
                    amrex::AllPrint() << "RHS after solve at " <<
                                          IntVect(i,j,k) << " " << rhs_arr(i,j,k) << std::endl;
                }
            });
         } // mfi
#endif

    } // mg_verbose

    // Convert m back to (rho u), (rho v) and Omega(rho u) on a pseudo-incompressible level, before
    // (rho w) is recovered from Omega below with the corrected (rho u) and (rho v)
    if (l_pi) {
        MultiFab::Divide(mom_mf[IntVars::xmom], pi_beta[0], 0, 0, 1, 0);
        MultiFab::Divide(mom_mf[IntVars::ymom], pi_beta[1], 0, 0, 1, 0);
        MultiFab::Divide(mom_mf[IntVars::zmom], pi_beta[2], 0, 0, 1, 0);
    }

    //
    // ****************************************************************************
    // Now convert the rho0w MultiFab back to holding (rho0w) rather than Omega
    // ****************************************************************************
    //
    if (solverChoice.mesh_type == MeshType::VariableDz)
    {
        // WFromOmega reads the same z-ghost faces of (rho0 u) and (rho0 v) as OmegaFromW above,
        // but the fluxes were added to the valid faces only. Fill the ghost faces again, or the
        // lowest and highest w-face of a box inside the domain (a BoxArray split in z) would be
        // converted back with the horizontal momenta from before the projection.
        mom_mf[IntVars::xmom].FillBoundary(IntVect(0,0,1), geom[lev].periodicity());
        mom_mf[IntVars::ymom].FillBoundary(IntVect(0,0,1), geom[lev].periodicity());

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(mom_mf[Vars::cons],TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
             Box tbz = mfi.nodaltilebox(2);
             const Array4<Real      >& rho0u_arr = mom_mf[IntVars::xmom].array(mfi);
             const Array4<Real      >& rho0v_arr = mom_mf[IntVars::ymom].array(mfi);
             const Array4<Real      >& rho0w_arr = mom_mf[IntVars::zmom].array(mfi);
             const Array4<Real const>&      z_nd = z_phys_nd[lev]->const_array(mfi);
             const Array4<Real const>&      mf_u =  mapfac[lev][MapFacType::u_x]->const_array(mfi);
             const Array4<Real const>&      mf_v =  mapfac[lev][MapFacType::v_y]->const_array(mfi);
             ParallelFor(tbz, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                 Real omega = rho0w_arr(i,j,k);
                 rho0w_arr(i,j,k) = WFromOmega(i,j,k,omega,
                                               rho0u_arr,rho0v_arr,
                                               mf_u,mf_v,z_nd,dxInv);
             });
        } // mfi
    }

    // If !fixed_density, we must convert (rho0 u) back
    // to (rho0 u) which is what we will pass back out (a pseudo-incompressible level was converted
    // back above)
    if (!l_pi && !solverChoice.fixed_density[lev]) {
        ConvertForProjection(r_hse, mom_mf[Vars::cons],
                             mom_mf[IntVars::xmom],
                             mom_mf[IntVars::ymom],
                             mom_mf[IntVars::zmom],
                             Geom(lev).Domain(),
                             domain_bcs_type);
    }

    // ****************************************************************************
    // Update pressure variable with phi -- note that phi is dt * change in pressure
    // ****************************************************************************
    MultiFab::Saxpy(pp_inc[lev], one/l_dt, phi_lev,0,0,1,1);
}
