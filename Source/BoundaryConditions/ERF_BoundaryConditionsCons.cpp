#include "AMReX_PhysBCFunct.H"
#include "ERF_PhysBCFunct.H"
#include "ERF_TerrainMetrics.H"

using namespace amrex;

/**
 * Impose lateral boundary conditions on conserved scalars (at cell centers)
 *
 * @param[in,out] dest_arr cell-centered data to be filled
 * @param[in]     xvel_arr x-velocity used to determine upwind Dirichlet inflow
 * @param[in]     yvel_arr y-velocity used to determine upwind Dirichlet inflow
 * @param[in]     bx       box holding data to be filled
 * @param[in]     domain   simulation domain
 * @param[in]     icomp    index into the MultiFab -- this can be any value from 0 to NVAR-1
 * @param[in]     ncomp    the number of components -- this can be any value from 1 to NVAR
 *                         as long as icomp+ncomp <= NVAR-one
 * @param[in]     ng       number of ghost cells in each coordinate direction
 * @param[in]     time     time at which the data should be filled
 */

void ERFPhysBCFunct_cons::impose_lateral_cons_bcs (const Array4<Real>& dest_arr,
                                                   const Array4<Real const>& xvel_arr,
                                                   const Array4<Real const>& yvel_arr,
                                                   const Box& bx, const Box& domain,
                                                   int icomp, int ncomp, IntVect ng,
                                                   const double /*time*/)
{
    BL_PROFILE_VAR("impose_lateral_cons_bcs()",impose_lateral_cons_bcs);
    const auto& dom_lo = lbound(domain);
    const auto& dom_hi = ubound(domain);

    //
    // An ext_dir_upwind face decides inflow against the face velocity, but the box we
    // loop over does not always have a face velocity at every one of its cells: the
    // state carries one more lateral ghost than the velocities do (ngrow_state =
    // ComputeGhostCells()+1 against ngrow_vels = ComputeGhostCells()), and a velocity
    // box is nodal in its own direction where the array being read is cell centered.
    // Either way the outermost ghost cells have no velocity of their own, so sample
    // the nearest one that exists. Cells already inside the velocity array are
    // unaffected; only that outermost layer changes, and it previously read out of
    // bounds.
    //
    const auto& xvel_lo = lbound(xvel_arr);
    const auto& xvel_hi = ubound(xvel_arr);
    const auto& yvel_lo = lbound(yvel_arr);
    const auto& yvel_hi = ubound(yvel_arr);

    // xlo: ori = 0
    // ylo: ori = 1
    // zlo: ori = 2
    // xhi: ori = 3
    // yhi: ori = 4
    // zhi: ori = 5

    // Based on BCRec for the domain, we need to make BCRec for this Box
    //      0 is used as starting index for bcrs
    Vector<BCRec> bcrs(ncomp);

    GpuArray<GpuArray<Real, AMREX_SPACEDIM*2>,NBCVAR_max> l_bc_extdir_vals_d;

    const int* bxlo = bx.loVect();
    const int* bxhi = bx.hiVect();
    const int* dlo  = domain.loVect();
    const int* dhi  = domain.hiVect();

    for (int nc = 0; nc < ncomp; nc++)
    {
        int bc_comp = (icomp+nc >= RhoScalar_comp && icomp+nc < RhoScalar_comp+NSCALARS) ?
                       BCVars::RhoScalar_bc_comp : icomp+nc;
        if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
        for (int dir = 0; dir < AMREX_SPACEDIM; dir++)
        {
            bcrs[nc].setLo(dir, ( bxlo[dir]<=dlo[dir]
                                 ? m_domain_bcs_type[bc_comp].lo(dir) : BCType::int_dir ));
            bcrs[nc].setHi(dir, ( bxhi[dir]>=dhi[dir]
                                 ? m_domain_bcs_type[bc_comp].hi(dir) : BCType::int_dir ));
        }

        for (int ori = 0; ori < 2*AMREX_SPACEDIM; ori++) {
            l_bc_extdir_vals_d[bc_comp][ori]  = m_bc_extdir_vals[bc_comp][ori];
        }
    }

    Gpu::DeviceVector<BCRec> bcrs_d(ncomp);
    Gpu::copyAsync(Gpu::hostToDevice, bcrs.begin(), bcrs.end(), bcrs_d.begin());
    const BCRec* bc_ptr = bcrs_d.data();

    GeometryData const& geomdata = m_geom.data();
    bool is_periodic_in_x = geomdata.isPeriodic(0);
    bool is_periodic_in_y = geomdata.isPeriodic(1);

    // The density a ghost cell on each face carries after this fill: the prescribed inflow
    // density where Rho itself is ext_dir or ext_dir_upwind on that face (<face>.density was
    // given), otherwise
    // the first interior cell's. A primitive Dirichlet value (ext_dir_prim, e.g. theta from a
    // dirichlet_file) must be multiplied by that density, not by the interior density alone:
    // otherwise the ghost holds rho_ghosterior * theta over a ghost density rho_in, and the
    // primitive theta the scheme sees is scaled by rho_ghosterior / rho_in.
    // Only the faces that read a theta file use th_bc_data, in the form they read it in
    // (one profile in z, so the lateral faces only); see ERF::m_th_file_face
    const GpuArray<int,AMREX_SPACEDIM*2> th_file = m_th_file_face;
    GpuArray<int,6>  rho_is_extdir;
    GpuArray<Real,6> rho_extdir_val;
    for (OrientationIter oit; oit; ++oit) {
        const Orientation ori = oit();
        rho_is_extdir[ori]  = face_rho_is_extdir(ori) ? 1 : 0;
        rho_extdir_val[ori] = m_bc_extdir_vals[BCVars::Rho_bc_comp][ori];
    }
    // A pseudo-incompressible face with a given primitive theta (see set_pi_inflow_faces):
    // where the flow enters, the ghost density keeps rho*theta at the interior value,
    // rho0*theta0, with that theta, and every given value is made conserved with it
    const GpuArray<int,AMREX_SPACEDIM*2>  pi_face  = m_pi_inflow_face;
    const GpuArray<Real,AMREX_SPACEDIM*2> pi_theta = m_pi_inflow_theta;
    const bool has_rhotheta = (dest_arr.nComp() > RhoTheta_comp);

    // Not covered: a density ingested from boundary planes (Rho typed ext_dir_ingested) varies
    // over the face, so a primitive theta file on that face is still converted with the first
    // interior cell's density below; the planes then carry the matching theta in practice.

    // First do all ext_dir bcs
    if (!is_periodic_in_x)
    {
        Real* th_bc_ptr = m_th_bc_data;
        Box bx_xlo(bx);  bx_xlo.setBig  (0,dom_lo.x-1);
        Box bx_xhi(bx);  bx_xhi.setSmall(0,dom_hi.x+1);
        //
        // If we are setting Dirichlet values, set them in all ghost cells on an inflow face
        // "bx" is already grown in the x- and y-directions so here we just grow it in z
        //
        bx_xlo.grow(2,ng[2]);
        bx_xhi.grow(2,ng[2]);
        ParallelFor(
            bx_xlo, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int k_profile = amrex::min(amrex::max(k, dom_lo.z), dom_hi.z) - dom_lo.z;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int l_bc_type = bc_ptr[n].lo(0);
                // the ghost density: the pseudo-incompressible one, or the interior one
                const Real rho_ghost = (pi_face[0] && has_rhotheta)
                    ? dest_arr(dom_lo.x,j,k,RhoTheta_comp) /
                      ((th_file[0] == 2 && th_bc_ptr) ? th_bc_ptr[k_profile] : pi_theta[0])
                    : dest_arr(dom_lo.x,j,k,Rho_comp);

                if ( (l_bc_type == ERFBCType::ext_dir) ||
                     (l_bc_type == ERFBCType::ext_dir_upwind && xvel_arr(dom_lo.x,Clamp(j,xvel_lo.y,xvel_hi.y),Clamp(k,xvel_lo.z,xvel_hi.z)) >= zero) )
                {
                    if ((dest_comp == Rho_comp) && !rho_is_extdir[0]) {
                        // Rho typed ext_dir with no <face>.density: a pseudo-incompressible
                        // face with a given theta (rho_ghost), or the interior density
                        dest_arr(i,j,k,dest_comp) = rho_ghost;
                    } else if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[0] != 0) {
                        // a theta profile reaches ext_dir only as rho*theta (th_file 1) or on an
                        // ext_dir_upwind face, which has no primitive variant (th_file 2):
                        // convert the latter with the ghost density here
                        const Real rho_th = (th_file[0] == 2)
                                          ? (rho_is_extdir[0] ? rho_extdir_val[0] : rho_ghost)
                                          : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_th * th_bc_ptr[k_profile];
                    } else {
                        // an ext_dir_upwind face whose density is not prescribed (anelastic or pseudo-incompressible)
                        // holds primitive values: make them conserved with the interior density
                        const Real rho_v = (l_bc_type == ERFBCType::ext_dir_upwind && !rho_is_extdir[0])
                                         ? rho_ghost : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_v * l_bc_extdir_vals_d[bc_comp][0];
                    }
                } else if (l_bc_type == ERFBCType::ext_dir_prim) {
                    Real rho = rho_is_extdir[0] ? rho_extdir_val[0] : rho_ghost;
                    if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[0] == 2) {
                        dest_arr(i,j,k,dest_comp) = rho * th_bc_ptr[k_profile];
                    } else {
                        dest_arr(i,j,k,dest_comp) = rho * l_bc_extdir_vals_d[bc_comp][0];
                    }
                } else if (l_bc_type == ERFBCType::ext_dir_upwind) {
                    // outflow part of an inflow_outflow face (inflow was taken above): foextrap
                    dest_arr(i,j,k,dest_comp) = dest_arr(dom_lo.x,j,k,dest_comp);
                }
            },
            bx_xhi, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int k_profile = amrex::min(amrex::max(k, dom_lo.z), dom_hi.z) - dom_lo.z;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int h_bc_type = bc_ptr[n].hi(0);
                // the ghost density: the pseudo-incompressible one, or the interior one
                const Real rho_ghost = (pi_face[3] && has_rhotheta)
                    ? dest_arr(dom_hi.x,j,k,RhoTheta_comp) /
                      ((th_file[3] == 2 && th_bc_ptr) ? th_bc_ptr[k_profile] : pi_theta[3])
                    : dest_arr(dom_hi.x,j,k,Rho_comp);

                if ( (h_bc_type == ERFBCType::ext_dir) ||
                     (h_bc_type == ERFBCType::ext_dir_upwind && xvel_arr(dom_hi.x+1,Clamp(j,xvel_lo.y,xvel_hi.y),Clamp(k,xvel_lo.z,xvel_hi.z)) <= zero) )
                {
                    if ((dest_comp == Rho_comp) && !rho_is_extdir[3]) {
                        // Rho typed ext_dir with no <face>.density: a pseudo-incompressible
                        // face with a given theta (rho_ghost), or the interior density
                        dest_arr(i,j,k,dest_comp) = rho_ghost;
                    } else if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[3] != 0) {
                        // a theta profile reaches ext_dir only as rho*theta (th_file 1) or on an
                        // ext_dir_upwind face, which has no primitive variant (th_file 2):
                        // convert the latter with the ghost density here
                        const Real rho_th = (th_file[3] == 2)
                                          ? (rho_is_extdir[3] ? rho_extdir_val[3] : rho_ghost)
                                          : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_th * th_bc_ptr[k_profile];
                    } else {
                        // an ext_dir_upwind face whose density is not prescribed (anelastic or pseudo-incompressible)
                        // holds primitive values: make them conserved with the interior density
                        const Real rho_v = (h_bc_type == ERFBCType::ext_dir_upwind && !rho_is_extdir[3])
                                         ? rho_ghost : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_v * l_bc_extdir_vals_d[bc_comp][3];
                    }
                } else if (h_bc_type == ERFBCType::ext_dir_prim) {
                    Real rho = rho_is_extdir[3] ? rho_extdir_val[3] : rho_ghost;
                    if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[3] == 2) {
                        dest_arr(i,j,k,dest_comp) = rho * th_bc_ptr[k_profile];
                    } else {
                        dest_arr(i,j,k,dest_comp) = rho * l_bc_extdir_vals_d[bc_comp][3];
                    }
                } else if (h_bc_type == ERFBCType::ext_dir_upwind) {
                    // outflow part of an inflow_outflow face (inflow was taken above): foextrap
                    dest_arr(i,j,k,dest_comp) = dest_arr(dom_hi.x,j,k,dest_comp);
                }
            }
        );
    }

    if (!is_periodic_in_y)
    {
        Real* th_bc_ptr = m_th_bc_data;
        Box bx_ylo(bx);  bx_ylo.setBig  (1,dom_lo.y-1);
        Box bx_yhi(bx);  bx_yhi.setSmall(1,dom_hi.y+1);
        //
        // If we are setting Dirichlet values, set them in all ghost cells on an inflow face
        // "bx" is already grown in the x- and y-directions so here we just grow it in z
        //
        bx_ylo.grow(2,ng[2]);
        bx_yhi.grow(2,ng[2]);

        ParallelFor(
            bx_ylo, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int k_profile = amrex::min(amrex::max(k, dom_lo.z), dom_hi.z) - dom_lo.z;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int l_bc_type = bc_ptr[n].lo(1);
                // the ghost density: the pseudo-incompressible one, or the interior one
                const Real rho_ghost = (pi_face[1] && has_rhotheta)
                    ? dest_arr(i,dom_lo.y,k,RhoTheta_comp) /
                      ((th_file[1] == 2 && th_bc_ptr) ? th_bc_ptr[k_profile] : pi_theta[1])
                    : dest_arr(i,dom_lo.y,k,Rho_comp);
                if ( (l_bc_type == ERFBCType::ext_dir) ||
                     (l_bc_type == ERFBCType::ext_dir_upwind && yvel_arr(Clamp(i,yvel_lo.x,yvel_hi.x),dom_lo.y,Clamp(k,yvel_lo.z,yvel_hi.z)) >= zero) )
                {
                    if ((dest_comp == Rho_comp) && !rho_is_extdir[1]) {
                        // Rho typed ext_dir with no <face>.density: a pseudo-incompressible
                        // face with a given theta (rho_ghost), or the interior density
                        dest_arr(i,j,k,dest_comp) = rho_ghost;
                    } else if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[1] != 0) {
                        // a theta profile reaches ext_dir only as rho*theta (th_file 1) or on an
                        // ext_dir_upwind face, which has no primitive variant (th_file 2):
                        // convert the latter with the ghost density here
                        const Real rho_th = (th_file[1] == 2)
                                          ? (rho_is_extdir[1] ? rho_extdir_val[1] : rho_ghost)
                                          : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_th * th_bc_ptr[k_profile];
                    } else {
                        // an ext_dir_upwind face whose density is not prescribed (anelastic or pseudo-incompressible)
                        // holds primitive values: make them conserved with the interior density
                        const Real rho_v = (l_bc_type == ERFBCType::ext_dir_upwind && !rho_is_extdir[1])
                                         ? rho_ghost : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_v * l_bc_extdir_vals_d[bc_comp][1];
                    }
                } else if (l_bc_type == ERFBCType::ext_dir_prim) {
                    Real rho = rho_is_extdir[1] ? rho_extdir_val[1] : rho_ghost;
                    if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[1] == 2) {
                        dest_arr(i,j,k,dest_comp) = rho * th_bc_ptr[k_profile];
                    } else {
                        dest_arr(i,j,k,dest_comp) = rho * l_bc_extdir_vals_d[bc_comp][1];
                    }
                } else if (l_bc_type == ERFBCType::ext_dir_upwind) {
                    // outflow part of an inflow_outflow face (inflow was taken above): foextrap
                    dest_arr(i,j,k,dest_comp) = dest_arr(i,dom_lo.y,k,dest_comp);
                }
            },
            bx_yhi, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int k_profile = amrex::min(amrex::max(k, dom_lo.z), dom_hi.z) - dom_lo.z;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int h_bc_type = bc_ptr[n].hi(1);
                // the ghost density: the pseudo-incompressible one, or the interior one
                const Real rho_ghost = (pi_face[4] && has_rhotheta)
                    ? dest_arr(i,dom_hi.y,k,RhoTheta_comp) /
                      ((th_file[4] == 2 && th_bc_ptr) ? th_bc_ptr[k_profile] : pi_theta[4])
                    : dest_arr(i,dom_hi.y,k,Rho_comp);
                if ( (h_bc_type == ERFBCType::ext_dir) ||
                     (h_bc_type == ERFBCType::ext_dir_upwind && yvel_arr(Clamp(i,yvel_lo.x,yvel_hi.x),dom_hi.y+1,Clamp(k,yvel_lo.z,yvel_hi.z)) <= zero) )
                {
                    if ((dest_comp == Rho_comp) && !rho_is_extdir[4]) {
                        // Rho typed ext_dir with no <face>.density: a pseudo-incompressible
                        // face with a given theta (rho_ghost), or the interior density
                        dest_arr(i,j,k,dest_comp) = rho_ghost;
                    } else if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[4] != 0) {
                        // a theta profile reaches ext_dir only as rho*theta (th_file 1) or on an
                        // ext_dir_upwind face, which has no primitive variant (th_file 2):
                        // convert the latter with the ghost density here
                        const Real rho_th = (th_file[4] == 2)
                                          ? (rho_is_extdir[4] ? rho_extdir_val[4] : rho_ghost)
                                          : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_th * th_bc_ptr[k_profile];
                    } else {
                        // an ext_dir_upwind face whose density is not prescribed (anelastic or pseudo-incompressible)
                        // holds primitive values: make them conserved with the interior density
                        const Real rho_v = (h_bc_type == ERFBCType::ext_dir_upwind && !rho_is_extdir[4])
                                         ? rho_ghost : Real(1.0);
                        dest_arr(i,j,k,dest_comp) = rho_v * l_bc_extdir_vals_d[bc_comp][4];
                    }
                } else if (h_bc_type == ERFBCType::ext_dir_prim) {
                    Real rho = rho_is_extdir[4] ? rho_extdir_val[4] : rho_ghost;
                    if ((dest_comp == RhoTheta_comp) && th_bc_ptr && th_file[4] == 2) {
                        dest_arr(i,j,k,dest_comp) = rho * th_bc_ptr[k_profile];
                    } else {
                        dest_arr(i,j,k,dest_comp) = rho * l_bc_extdir_vals_d[bc_comp][4];
                    }
                } else if (h_bc_type == ERFBCType::ext_dir_upwind) {
                    // outflow part of an inflow_outflow face (inflow was taken above): foextrap
                    dest_arr(i,j,k,dest_comp) = dest_arr(i,dom_hi.y,k,dest_comp);
                }
            }
        );
    }

    // Next do ghost cells in x-direction but not reaching out in y
    // The corners we miss here will be covered in the y-loop below or by periodicity
    if (!is_periodic_in_x)
    {
        // Populate ghost cells on lo-x and hi-x domain boundaries
        Box bx_xlo(bx);  bx_xlo.setBig  (0,dom_lo.x-1);
        Box bx_xhi(bx);  bx_xhi.setSmall(0,dom_hi.x+1);
        if (bx_xlo.smallEnd(2) != domain.smallEnd(2)) bx_xlo.growLo(2,ng[2]);
        if (bx_xlo.bigEnd(2)   != domain.bigEnd(2))   bx_xlo.growHi(2,ng[2]);
        if (bx_xhi.smallEnd(2) != domain.smallEnd(2)) bx_xhi.growLo(2,ng[2]);
        if (bx_xhi.bigEnd(2)   != domain.bigEnd(2))   bx_xhi.growHi(2,ng[2]);
        ParallelFor(
            bx_xlo, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int l_bc_type = bc_ptr[n].lo(0);
                int iflip = 2*dom_lo.x - 1 - i;
                if (l_bc_type == ERFBCType::foextrap) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(dom_lo.x,j,k,dest_comp);
                } else if (l_bc_type == ERFBCType::open) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(dom_lo.x,j,k,dest_comp);
                } else if (l_bc_type == ERFBCType::reflect_even) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(iflip,j,k,dest_comp);
                } else if (l_bc_type == ERFBCType::reflect_odd) {
                    dest_arr(i,j,k,dest_comp) = -dest_arr(iflip,j,k,dest_comp);
                } else if (l_bc_type == ERFBCType::hoextrap) {
                    Real delta_i = static_cast<Real>(dom_lo.x - i);
                    dest_arr(i,j,k,dest_comp) = (one + delta_i)*dest_arr(dom_lo.x,j,k,dest_comp) - delta_i*dest_arr(dom_lo.x+1,j,k,dest_comp);
                }
            },
            bx_xhi, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int h_bc_type = bc_ptr[n].hi(0);
                int iflip =  2*dom_hi.x + 1 - i;
                if (h_bc_type == ERFBCType::foextrap) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(dom_hi.x,j,k,dest_comp);
                } else if (h_bc_type == ERFBCType::open) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(dom_hi.x,j,k,dest_comp);
                } else if (h_bc_type == ERFBCType::reflect_even) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(iflip,j,k,dest_comp);
                } else if (h_bc_type == ERFBCType::reflect_odd) {
                    dest_arr(i,j,k,dest_comp) = -dest_arr(iflip,j,k,dest_comp);
                } else if (h_bc_type == ERFBCType::hoextrap) {
                    Real delta_i = static_cast<Real>(i - dom_hi.x);
                    dest_arr(i,j,k,dest_comp) = (one + delta_i)*dest_arr(dom_hi.x,j,k,dest_comp) - delta_i*dest_arr(dom_hi.x-1,j,k,dest_comp);
                }
            }
        );
    }

    if (!is_periodic_in_y)
    {
        // Populate ghost cells on lo-y and hi-y domain boundaries
        Box bx_ylo(bx);  bx_ylo.setBig  (1,dom_lo.y-1);
        Box bx_yhi(bx);  bx_yhi.setSmall(1,dom_hi.y+1);
        if (bx_ylo.smallEnd(2) != domain.smallEnd(2)) bx_ylo.growLo(2,ng[2]);
        if (bx_ylo.bigEnd(2)   != domain.bigEnd(2))   bx_ylo.growHi(2,ng[2]);
        if (bx_yhi.smallEnd(2) != domain.smallEnd(2)) bx_yhi.growLo(2,ng[2]);
        if (bx_yhi.bigEnd(2)   != domain.bigEnd(2))   bx_yhi.growHi(2,ng[2]);
        ParallelFor(
            bx_ylo, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int l_bc_type = bc_ptr[n].lo(1);
                int jflip = 2*dom_lo.y - 1 - j;
                if (l_bc_type == ERFBCType::foextrap) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,dom_lo.y,k,dest_comp);
                } else if (l_bc_type == ERFBCType::open) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,dom_lo.y,k,dest_comp);
                } else if (l_bc_type == ERFBCType::reflect_even) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,jflip,k,dest_comp);
                } else if (l_bc_type == ERFBCType::reflect_odd) {
                    dest_arr(i,j,k,dest_comp) = -dest_arr(i,jflip,k,dest_comp);
                } else if (l_bc_type == ERFBCType::hoextrap) {
                    Real delta_j = static_cast<Real>(dom_lo.y - j);
                    dest_arr(i,j,k,dest_comp) = (one + delta_j)*dest_arr(i,dom_lo.y,k,dest_comp) - delta_j*dest_arr(i,dom_lo.y+1,k,dest_comp);
                }

            },
            bx_yhi, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int h_bc_type = bc_ptr[n].hi(1);
                int jflip =  2*dom_hi.y + 1 - j;
                if (h_bc_type == ERFBCType::foextrap) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,dom_hi.y,k,dest_comp);
                } else if (h_bc_type == ERFBCType::open) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,dom_hi.y,k,dest_comp);
                } else if (h_bc_type == ERFBCType::reflect_even) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,jflip,k,dest_comp);
                } else if (h_bc_type == ERFBCType::reflect_odd) {
                    dest_arr(i,j,k,dest_comp) = -dest_arr(i,jflip,k,dest_comp);
                } else if (h_bc_type == ERFBCType::hoextrap) {
                    Real delta_j = static_cast<Real>(j - dom_hi.y);
                    dest_arr(i,j,k,dest_comp) = (one + delta_j)*dest_arr(i,dom_hi.y,k,dest_comp) - delta_j*dest_arr(i,dom_hi.y-1,k,dest_comp);
                }
            }
        );
    }
    Gpu::streamSynchronize();
}

/**
 * The lateral faces across which impose_lateral_cons_pert_extrap carries the perturbation, and
 * how: per face, the density's condition there and the extrapolation it makes (order zero on a
 * foextrap or open face and where the flow leaves through an inflow_outflow face, linear on an
 * hoextrap face); per component, a bit per face where its condition is the density's. A periodic
 * face is never one of them.
 *
 * ERFPhysBCFunct_base::impose_lateral_basestate_bcs rebuilds the base state of a ghost cell at
 * its own height outside the same faces (an inflow_outflow face takes foextrap there). Where it
 * does not, the base state in the ghost cell is that of the cell it was filled from, and the
 * correction below leaves the cell alone.
 *
 * @param[in] icomp index of the first component filled
 * @param[in] ncomp number of components filled
 */
ERFPhysBCFunct_cons::PertExtrapFaces
ERFPhysBCFunct_cons::pert_extrap_faces (int icomp, int ncomp) const
{
    AMREX_ALWAYS_ASSERT(ncomp <= NVAR_max);

    auto face_type = [&] (int bc_comp, int ori) {
        const int dir = ori % 3;
        return (ori < 3) ? m_domain_bcs_type[bc_comp].lo(dir) : m_domain_bcs_type[bc_comp].hi(dir);
    };

    PertExtrapFaces faces;
    for (int ori : {0, 1, 3, 4}) {
        if (m_geom.isPeriodic(ori % 3)) { continue; }
        const int t = face_type(BCVars::Rho_bc_comp, ori);
        faces.rho_type[ori] = t;
        faces.mode[ori] = (t == ERFBCType::foextrap || t == ERFBCType::open) ? PertExtrapFaces::order0
                        : (t == ERFBCType::hoextrap)                          ? PertExtrapFaces::linear
                        : (t == ERFBCType::ext_dir_upwind)                    ? PertExtrapFaces::upwind
                        :                                                       PertExtrapFaces::none;
        if (faces.mode[ori] == PertExtrapFaces::none) { continue; }
        for (int n = 0; n < ncomp; n++) {
            if (face_type(cons_bc_comp(icomp+n), ori) == t) { faces.comp[n] |= (1 << ori); }
        }
    }
    return faces;
}

/**
 * Extrapolate the conserved state across the lateral faces that extrapolate it -- foextrap,
 * open and hoextrap faces, and inflow_outflow faces where the flow leaves -- as a perturbation
 * from the base state, on a mesh whose ghost cells there sit at a different height than the
 * cells they are filled from (a terrain-fitted mesh with terrain that slopes at the boundary).
 *
 * ERFPhysBCFunct_base rebuilds the base state of those ghost cells at their own height, so an
 * extrapolation of rho and rho theta as full values leaves a ghost cell out of hydrostatic
 * balance with its base state by about rho g times the height offset, and a resting atmosphere
 * is pulled out through the face. Here the ghost cell takes, on its own base state, the density
 * perturbation of the cells it is filled from, extrapolated as the face extrapolates (order zero,
 * or linearly on an hoextrap face), and every other component the mixing ratio of those cells
 * extrapolated the same way -- as a perturbation from theta_0 for theta and from qv_0 for the
 * vapor. A resting state is then exactly the base state in the ghost cells, and a uniform
 * scalar stays uniform. On a foextrap or open face this keeps the interior cell's theta, vapor
 * and scalars, since the base state there carries theta_0 and qv_0 over unchanged.
 *
 * A cell outside two faces is corrected as the lateral fill last wrote it: the passes go over
 * the faces with Dirichlet-type conditions in x and then y, and then the others in x and then y,
 * each pass writing the corner cells too, so the face of the last pass that writes the cell
 * decides, from the cells that pass read.
 *
 * Wherever the base state of the ghost cell is that of the cell it is filled from (order zero),
 * or the base state is the same in the two cells it is extrapolated from (linear) -- a mesh that
 * is flat at the boundary -- the fill is left alone, bit for bit.
 *
 * The density is read from component Rho_comp of dest_arr whatever icomp is: the caller passes
 * a state that holds the density there (see operator()). When the density is not among the
 * components filled, its ghost cells are not written, and the density used for the others is
 * the one a fill of the density computes from the same cells, so the two fills agree in
 * whichever order they come.
 *
 * @param[in,out] dest_arr cell-centered data, its lateral ghost cells already filled
 * @param[in]     base_arr base state on the same box, its lateral ghost cells filled
 * @param[in]     xvel_arr x-velocity, which decides where the flow leaves an inflow_outflow face
 * @param[in]     yvel_arr y-velocity, likewise
 * @param[in]     bx       box holding data to be filled
 * @param[in]     domain   simulation domain
 * @param[in]     icomp    index of the first component filled
 * @param[in]     ncomp    number of components filled
 * @param[in]     ng       number of ghost cells in each coordinate direction
 * @param[in]     faces    the faces to carry the perturbation across (pert_extrap_faces)
 */
void ERFPhysBCFunct_cons::impose_lateral_cons_pert_extrap (const Array4<Real>& dest_arr,
                                                           const Array4<Real const>& base_arr,
                                                           const Array4<Real const>& xvel_arr,
                                                           const Array4<Real const>& yvel_arr,
                                                           const Box& bx, const Box& domain,
                                                           int icomp, int ncomp, IntVect ng,
                                                           const PertExtrapFaces& faces)
{
    BL_PROFILE("impose_lateral_cons_pert_extrap()");

    bool any = false;
    for (int ori : {0, 1, 3, 4}) { any = any || (faces.mode[ori] != PertExtrapFaces::none); }
    if (!any) { return; }

    const auto rho_type = faces.rho_type;
    const auto mode     = faces.mode;
    const auto ext_face = faces.comp;

    GeometryData const& geomdata = m_geom.data();
    const bool is_periodic_in_x = geomdata.isPeriodic(0);
    const bool is_periodic_in_y = geomdata.isPeriodic(1);

    const auto& dom_lo = lbound(domain);
    const auto& dom_hi = ubound(domain);

    // The face velocities sampled as the lateral fill samples them (see impose_lateral_cons_bcs)
    const auto& xvel_lo = lbound(xvel_arr);
    const auto& xvel_hi = ubound(xvel_arr);
    const auto& yvel_lo = lbound(yvel_arr);
    const auto& yvel_hi = ubound(yvel_arr);

    // The components with a base state of their own: theta, and the vapor where there is one
    const int nvars_dest = dest_arr.nComp();

    // The cells the lateral passes filled, as there: grown in z where the box is not at the
    // bottom or top of the domain, but not beyond it (the vertical pass fills those after us)
    Box gbx(bx);
    if (gbx.smallEnd(2) != domain.smallEnd(2)) gbx.growLo(2,ng[2]);
    if (gbx.bigEnd(2)   != domain.bigEnd(2))   gbx.growHi(2,ng[2]);
    gbx.setSmall(2, amrex::max(gbx.smallEnd(2), dom_lo.z));
    gbx.setBig  (2, amrex::min(gbx.bigEnd(2)  , dom_hi.z));

    ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
    {
        // The non-periodic faces this cell lies outside of
        const int ox = (is_periodic_in_x) ? -1 : (i < dom_lo.x) ? 0 : (i > dom_hi.x) ? 3 : -1;
        const int oy = (is_periodic_in_y) ? -1 : (j < dom_lo.y) ? 1 : (j > dom_hi.y) ? 4 : -1;
        if (ox < 0 && oy < 0) { return; }

        // The face of the last lateral pass that wrote this cell
        auto is_dirichlet = [] (int t) {
            return (t == ERFBCType::ext_dir || t == ERFBCType::ext_dir_upwind || t == ERFBCType::ext_dir_prim);
        };
        auto is_other = [] (int t) {
            return (t == ERFBCType::foextrap || t == ERFBCType::open || t == ERFBCType::hoextrap ||
                    t == ERFBCType::reflect_even || t == ERFBCType::reflect_odd);
        };
        int ori = -1;
        if      (oy >= 0 && is_other    (rho_type[oy])) { ori = oy; }
        else if (ox >= 0 && is_other    (rho_type[ox])) { ori = ox; }
        else if (oy >= 0 && is_dirichlet(rho_type[oy])) { ori = oy; }
        else if (ox >= 0 && is_dirichlet(rho_type[ox])) { ori = ox; }
        if (ori < 0 || mode[ori] == PertExtrapFaces::none) { return; }

        const int  dir = ori % 3;
        const bool lo  = (ori < 3);

        // Where the flow enters an inflow_outflow face, its ghost cells hold the inflow state
        if (mode[ori] == PertExtrapFaces::upwind) {
            const Real vn = (dir == 0)
                ? xvel_arr(lo ? dom_lo.x : dom_hi.x+1, Clamp(j,xvel_lo.y,xvel_hi.y), Clamp(k,xvel_lo.z,xvel_hi.z))
                : yvel_arr(Clamp(i,yvel_lo.x,yvel_hi.x), lo ? dom_lo.y : dom_hi.y+1, Clamp(k,yvel_lo.z,yvel_hi.z));
            if (lo ? (vn >= Real(0.0)) : (vn <= Real(0.0))) { return; }
        }
        const bool lin = (mode[ori] == PertExtrapFaces::linear);

        // The cells the pass filled this one from: the first cell inside the face, and for a
        // linear extrapolation the one next to it, delta cells past which this one lies
        int i1 = i, j1 = j, i2 = i, j2 = j;
        Real delta;
        if (dir == 0) {
            i1 = lo ? dom_lo.x : dom_hi.x;
            i2 = lo ? dom_lo.x+1 : dom_hi.x-1;
            delta = static_cast<Real>(lo ? dom_lo.x - i : i - dom_hi.x);
        } else {
            j1 = lo ? dom_lo.y : dom_hi.y;
            j2 = lo ? dom_lo.y+1 : dom_hi.y-1;
            delta = static_cast<Real>(lo ? dom_lo.y - j : j - dom_hi.y);
        }
        if (!base_arr.contains(i,j,k) || !base_arr.contains(i1,j1,k) ||
            (lin && !base_arr.contains(i2,j2,k))) { return; }

        const Real r0_g = base_arr(i ,j ,k,BaseState::r0_comp);
        const Real r0_1 = base_arr(i1,j1,k,BaseState::r0_comp);
        const Real r0_2 = (lin) ? base_arr(i2,j2,k,BaseState::r0_comp) : r0_1;

        // The base state the fill already agrees with: the copy, or the linear extrapolation of
        // a base state that does not change across the stencil. A base state not built yet
        // (zero) has nothing to carry the perturbation on.
        if (( lin && r0_1 == r0_2) || (!lin && r0_g == r0_1)) { return; }
        if (!(r0_g > Real(0.0)) || !(r0_1 > Real(0.0)) || !(r0_2 > Real(0.0))) { return; }

        const Real rho_1 = dest_arr(i1,j1,k,Rho_comp);
        const Real rho_2 = (lin) ? dest_arr(i2,j2,k,Rho_comp) : rho_1;
        if (!(rho_1 > Real(0.0)) || !(rho_2 > Real(0.0))) { return; }

        // f extrapolated from the two cells as the face extrapolates it
        auto extrap = [=] (Real f1, Real f2) {
            return (lin) ? (Real(1.0) + delta) * f1 - delta * f2 : f1;
        };

        const Real rho_g = r0_g + extrap(rho_1 - r0_1, rho_2 - r0_2);
        if (!(rho_g > Real(0.0))) { return; }

        for (int n = 0; n < ncomp; n++) {
            if ((ext_face[n] & (1 << ori)) == 0) { continue; }
            const int nc = icomp + n;
            if (nc == Rho_comp) { dest_arr(i,j,k,nc) = rho_g; continue; }

            // The base value of this component's mixing ratio, if it has one
            int bcomp = -1;
            if (nc == RhoTheta_comp) { bcomp = BaseState::th0_comp; }
            else if (nc == RhoQ1_comp && nc < nvars_dest) { bcomp = BaseState::qv0_comp; }

            const Real phi_1 = dest_arr(i1,j1,k,nc) / rho_1;
            const Real phi_2 = (lin) ? dest_arr(i2,j2,k,nc) / rho_2 : phi_1;
            Real phi_g;
            if (bcomp >= 0) {
                const Real b_g = base_arr(i ,j ,k,bcomp);
                const Real b_1 = base_arr(i1,j1,k,bcomp);
                const Real b_2 = (lin) ? base_arr(i2,j2,k,bcomp) : b_1;
                phi_g = b_g + extrap(phi_1 - b_1, phi_2 - b_2);
            } else {
                phi_g = extrap(phi_1, phi_2);
            }
            dest_arr(i,j,k,nc) = rho_g * phi_g;
        }
    });
    Gpu::streamSynchronize();
}

/**
 * Impose vertical boundary conditions on conserved scalars (at cell centers)
 *
 * @param[in,out] dest_arr              the Array4 of the quantity to be filled
 * @param[in]     bx                    the box associated with this data
 * @param[in]     domain                the computational domain
 * @param[in]     z_phys_nd             height coordinate at nodes
 * @param[in]     mf_x                  map factor m_x at the cell centers
 * @param[in]     mf_y                  map factor m_y at the cell centers
 * @param[in]     dxInv                 inverse cell size array
 * @param[in]     icomp                 the index of the first component to be filled
 * @param[in]     ncomp                 the number of components -- this can be any value from 1 to NVAR
 *                                      as long as icomp+ncomp <= NVAR-one
 * @param[in]     time                  time at which the data should be filled
 * @param[in]     do_terrain_adjustment whether to apply terrain-aware Neumann adjustments
 */

void ERFPhysBCFunct_cons::impose_vertical_cons_bcs (const Array4<Real>& dest_arr, const Box& bx, const Box& work,
                                                    const Box& domain,
                                                    const Array4<Real const>& z_phys_nd,
                                                    const Array4<Real const>& mf_x,
                                                    const Array4<Real const>& mf_y,
                                                    const GpuArray<Real,AMREX_SPACEDIM> dxInv,
                                                    int icomp, int ncomp,
                                                    const double /*time*/,
                                                    bool do_terrain_adjustment)
{
    BL_PROFILE_VAR("impose_vertical_cons_bcs()",impose_vertical_cons_bcs);
    const auto& dom_lo = lbound(domain);
    const auto& dom_hi = ubound(domain);

    Box per_grown_domain(domain);
    int growx = (m_geom.isPeriodic(0)) ? 1 : 0;
    int growy = (m_geom.isPeriodic(1)) ? 1 : 0;
    per_grown_domain.grow(IntVect(growx,growy,0));
    const auto& perdom_lo = lbound(per_grown_domain);
    const auto& perdom_hi = ubound(per_grown_domain);

    GeometryData const& geomdata = m_geom.data();

    // xlo: ori = 0
    // ylo: ori = 1
    // zlo: ori = 2
    // xhi: ori = 3
    // yhi: ori = 4
    // zhi: ori = 5

    // Based on BCRec for the domain, we need to make BCRec for this Box
    //      0 is used as starting index for bcrs
    Vector<BCRec> bcrs(ncomp);
    GpuArray<GpuArray<Real, AMREX_SPACEDIM*2>,NBCVAR_max> l_bc_extdir_vals_d;
    GpuArray<GpuArray<Real, AMREX_SPACEDIM*2>,NBCVAR_max> l_bc_neumann_vals_d;

    const int* bxlo = bx.loVect();
    const int* bxhi = bx.hiVect();
    const int* dlo  = domain.loVect();
    const int* dhi  = domain.hiVect();

    for (int nc = 0; nc < ncomp; nc++)
    {
        int bc_comp = (icomp+nc >= RhoScalar_comp && icomp+nc < RhoScalar_comp+NSCALARS) ?
                       BCVars::RhoScalar_bc_comp : icomp+nc;
        if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
        for (int dir = 0; dir < AMREX_SPACEDIM; dir++)
        {
            bcrs[nc].setLo(dir, ( bxlo[dir]<=dlo[dir]
                                 ? m_domain_bcs_type[bc_comp].lo(dir) : BCType::int_dir ));
            bcrs[nc].setHi(dir, ( bxhi[dir]>=dhi[dir]
                                 ? m_domain_bcs_type[bc_comp].hi(dir) : BCType::int_dir ));
        }

        for (int ori = 0; ori < 2*AMREX_SPACEDIM; ori++) {
            l_bc_extdir_vals_d[bc_comp][ori]  = m_bc_extdir_vals[bc_comp][ori];
            l_bc_neumann_vals_d[bc_comp][ori] = m_bc_neumann_vals[bc_comp][ori];
        }
    }

    Gpu::DeviceVector<BCRec> bcrs_d(icomp+ncomp);
    Gpu::copyAsync(Gpu::hostToDevice, bcrs.begin(), bcrs.end(), bcrs_d.begin());
    const BCRec* bc_ptr = bcrs_d.data();

    {
        Box bx_zlo(bx);  bx_zlo.setBig  (2,dom_lo.z-1);  bx_zlo &= work;
        Box bx_zhi(bx);  bx_zhi.setSmall(2,dom_hi.z+1);  bx_zhi &= work;
        ParallelFor(
            bx_zlo, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int l_bc_type = bc_ptr[n].lo(2);
                if (l_bc_type == ERFBCType::ext_dir) {
                    dest_arr(i,j,k,dest_comp) = l_bc_extdir_vals_d[bc_comp][2];
                } else if (l_bc_type == ERFBCType::ext_dir_prim) {
                    Real rho = dest_arr(i,j,dom_lo.z,Rho_comp);
                    dest_arr(i,j,k,dest_comp) = rho * l_bc_extdir_vals_d[bc_comp][2];
                }
            },
            bx_zhi, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int h_bc_type = bc_ptr[n].hi(2);
                if (h_bc_type == ERFBCType::ext_dir) {
                    dest_arr(i,j,k,dest_comp) = l_bc_extdir_vals_d[bc_comp][5];
                } else if (h_bc_type == ERFBCType::ext_dir_prim) {
                    Real rho = dest_arr(i,j,dom_hi.z,Rho_comp);
                    dest_arr(i,j,k,dest_comp) = rho * l_bc_extdir_vals_d[bc_comp][5];
                }

            }
        );
    }

    {
        Box bx_zlo(bx);  bx_zlo.setBig  (2,dom_lo.z-1);  bx_zlo &= work;
        Box bx_zhi(bx);  bx_zhi.setSmall(2,dom_hi.z+1);  bx_zhi &= work;
        // Populate ghost cells on lo-z and hi-z domain boundaries
        ParallelFor(
            bx_zlo, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int l_bc_type = bc_ptr[n].lo(2);
                int kflip = 2*dom_lo.z - 1 - k;
                if (l_bc_type == ERFBCType::foextrap) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,j,dom_lo.z,dest_comp);
                } else if (l_bc_type == ERFBCType::open) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,j,dom_lo.z,dest_comp);
                } else if (l_bc_type == ERFBCType::reflect_even) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,j,kflip,dest_comp);
                } else if (l_bc_type == ERFBCType::reflect_odd) {
                    dest_arr(i,j,k,dest_comp) = -dest_arr(i,j,kflip,dest_comp);
                } else if (l_bc_type == ERFBCType::neumann) {
                    Real delta_z = Compute_Z_AtCellCenter(i,j,dom_lo.z,z_phys_nd)
                                 - Compute_Z_AtCellCenter(i,j,k       ,z_phys_nd);
                    if( (icomp+n) == Rho_comp ) {
                        dest_arr(i,j,k,dest_comp) = dest_arr(i,j,dom_lo.z,dest_comp) -
                            delta_z*l_bc_neumann_vals_d[bc_comp][2];
                    } else {
                        dest_arr(i,j,k,dest_comp) = dest_arr(i,j,dom_lo.z,dest_comp) -
                            delta_z*l_bc_neumann_vals_d[bc_comp][2]*dest_arr(i,j,dom_lo.z,Rho_comp);
                    }
                } else if (l_bc_type == ERFBCType::hoextrap) {
                    Real delta_k = static_cast<Real>(dom_lo.z - k);
                    dest_arr(i,j,k,dest_comp) = (one + delta_k) * dest_arr(i,j,dom_lo.z  ,dest_comp) -
                                                       delta_k  * dest_arr(i,j,dom_lo.z+1,dest_comp);
                }
            },
            bx_zhi, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                int dest_comp = icomp+n;
                int bc_comp   = (dest_comp >= RhoScalar_comp && dest_comp < RhoScalar_comp+NSCALARS) ?
                                 BCVars::RhoScalar_bc_comp : dest_comp;
                if (bc_comp > BCVars::RhoScalar_bc_comp) bc_comp -= (NSCALARS-1);
                int h_bc_type = bc_ptr[n].hi(2);
                int kflip =  2*dom_hi.z + 1 - k;
                if (h_bc_type == ERFBCType::foextrap) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,j,dom_hi.z,dest_comp);
                } else if (h_bc_type == ERFBCType::open) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,j,dom_hi.z,dest_comp);
                } else if (h_bc_type == ERFBCType::reflect_even) {
                    dest_arr(i,j,k,dest_comp) =  dest_arr(i,j,kflip,dest_comp);
                } else if (h_bc_type == ERFBCType::reflect_odd) {
                    dest_arr(i,j,k,dest_comp) = -dest_arr(i,j,kflip,dest_comp);
                } else if (h_bc_type == ERFBCType::neumann) {
                    Real delta_z = Compute_Z_AtCellCenter(i,j,k       ,z_phys_nd)
                                 - Compute_Z_AtCellCenter(i,j,dom_hi.z,z_phys_nd);
                    if( (icomp+n) == Rho_comp ) {
                        dest_arr(i,j,k,dest_comp) = dest_arr(i,j,dom_hi.z,dest_comp) +
                            delta_z*l_bc_neumann_vals_d[bc_comp][5];
                    } else {
                        dest_arr(i,j,k,dest_comp) = dest_arr(i,j,dom_hi.z,dest_comp) +
                            delta_z*l_bc_neumann_vals_d[bc_comp][5]*dest_arr(i,j,dom_hi.z,Rho_comp);
                    }
                } else if (h_bc_type == ERFBCType::hoextrap){
                    Real delta_k = static_cast<Real>(k - dom_hi.z);
                    dest_arr(i,j,k,dest_comp) = (one + delta_k)*dest_arr(i,j,dom_hi.z,dest_comp) - delta_k*dest_arr(i,j,dom_hi.z-1,dest_comp);
                }
            }
        );
    }

    if (do_terrain_adjustment && m_z_phys_nd) {
        const auto&  bx_lo = lbound(bx);
        const auto&  bx_hi = ubound(bx);
        const BCRec* bc_ptr_h = bcrs.data();
        const auto& mf_lo = lbound(Box(mf_x));
        const auto& mf_hi = ubound(Box(mf_x));
        // Neumann conditions (d<var>/dn = 0) must be aware of the surface normal with terrain.
        // An additional source term arises from d<var>/dx & d<var>/dy & met_h_xi/eta/zeta.
        //=====================================================================================
        // Only modify scalars, U, or V
        // Loop over each component
        for (int n = 0; n < ncomp; n++) {
            // Hit for Neumann condition at kmin
            int dest_comp = icomp+n;
            int l_bc_type = bc_ptr_h[n].lo(2);
            if(l_bc_type == ERFBCType::foextrap)
            {
                // Loop over ghost cells in bottom XY-plane (valid box)
                Box xybx = bx;

                int k0 = dom_lo.z;
                if (xybx.smallEnd(2) < dom_lo.z)
                {
                    xybx.setBig(2,dom_lo.z-1);
                    xybx.setSmall(2,bx.smallEnd(2));
                    xybx &= work;

                    // Get the dz cell size
                    Real dz = geomdata.CellSize(2);

                    // Fill all the Neumann srcs with terrain
                    ParallelFor(xybx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        // Clip indices for ghost-cells
                        int ii = amrex::min(amrex::max(i,perdom_lo.x),perdom_hi.x);
                        int jj = amrex::min(amrex::max(j,perdom_lo.y),perdom_hi.y);

                        // Get metrics
                        Real met_h_xi   = Compute_h_xi_AtCellCenter  (ii,jj,k0,dxInv,z_phys_nd);
                        Real met_h_eta  = Compute_h_eta_AtCellCenter (ii,jj,k0,dxInv,z_phys_nd);
                        Real met_h_zeta = Compute_h_zeta_AtCellCenter(ii,jj,k0,dxInv,z_phys_nd);

                        // Map factors at the cell center, clamped to the (2D) map-factor box
                        int im = amrex::min(amrex::max(ii,mf_lo.x),mf_hi.x);
                        int jm = amrex::min(amrex::max(jj,mf_lo.y),mf_hi.y);
                        Real mfx = (mf_x) ? mf_x(im,jm,0) : one;
                        Real mfy = (mf_y) ? mf_y(im,jm,0) : one;
                        Real slope_x = mfx * met_h_xi;
                        Real slope_y = mfy * met_h_eta;

                        // GradX at IJK location inside domain -- this relies on the assumption that we have
                        // used foextrap for cell-centered quantities outside the domain to define the gradient as zero
                        Real GradVarx, GradVary;
                        if (i < dom_lo.x-1 || i > dom_hi.x+1 || (i+1 > bx_hi.x && i-1 < bx_lo.x) ) {
                            GradVarx = zero;
                        } else if (i+1 > bx_hi.x) {
                            GradVarx =       dxInv[0] * (dest_arr(i  ,j,k0,dest_comp) - dest_arr(i-1,j,k0,dest_comp));
                        } else if (i-1 < bx_lo.x) {
                            GradVarx =       dxInv[0] * (dest_arr(i+1,j,k0,dest_comp) - dest_arr(i  ,j,k0,dest_comp));
                        } else {
                            GradVarx = myhalf * dxInv[0] * (dest_arr(i+1,j,k0,dest_comp) - dest_arr(i-1,j,k0,dest_comp));
                        }

                        // GradY at IJK location inside domain -- this relies on the assumption that we have
                        // used foextrap for cell-centered quantities outside the domain to define the gradient as zero
                        if (j < dom_lo.y-1 || j > dom_hi.y+1 || (j+1 > bx_hi.y && j-1 < bx_lo.y) ) {
                            GradVary = zero;
                        } else if (j+1 > bx_hi.y) {
                            GradVary =       dxInv[1] * (dest_arr(i,j  ,k0,dest_comp) - dest_arr(i,j-1,k0,dest_comp));
                        } else if (j-1 < bx_lo.y) {
                            GradVary =       dxInv[1] * (dest_arr(i,j+1,k0,dest_comp) - dest_arr(i,j  ,k0,dest_comp));
                        } else {
                            GradVary = myhalf * dxInv[1] * (dest_arr(i,j+1,k0,dest_comp) - dest_arr(i,j-1,k0,dest_comp));
                        }

                        // Prefactor, with the physical slopes m_x h_xi and m_y h_eta
                        Real met_fac =  met_h_zeta / ( slope_x*slope_x + slope_y*slope_y + one );

                        // Accumulate in bottom ghost cell (EXTRAP already populated)
                        dest_arr(i,j,k,dest_comp) -= dz * met_fac * ( mfx * slope_x * GradVarx + mfy * slope_y * GradVary );
                    });
                } // box includes k0
            } // foextrap
        } // ncomp
    } // m_z_phys_nd
    Gpu::streamSynchronize();
}
