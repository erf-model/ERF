/**
 * \file ERF_WriteSubvolume.cpp
 */
#include <ERF_EOS.H>
#include <ERF.H>
#include <ERF_Container.H>
#include <ERF_EpochTime.H>
#include <ERF_PlotfileSelection.H>
#include <AMReX_ParmParse.H>

using namespace amrex;

void
ERF::setSubVolVariables (const std::string& pp_subvol_var_names,
                         Vector<std::string>&  subvol_var_names)
{
    ParmParse pp(pp_prefix);

    std::string nm;

    int nSubVolVars = pp.countval(pp_subvol_var_names.c_str());

    // We pre-populate the list with velocities, but allow these to be over-written
    //    by user input
    if (nSubVolVars == 0)
    {
        subvol_var_names.push_back("x_velocity");
        subvol_var_names.push_back("y_velocity");
        subvol_var_names.push_back("z_velocity");

    } else {
        for (int i = 0; i < nSubVolVars; i++)
        {
            pp.get(pp_subvol_var_names.c_str(), nm, i);

            // Add the named variable to our list of subvol variables
            // if it is not already in the list
            if (!containerHasElement(subvol_var_names, nm)) {
                subvol_var_names.push_back(nm);
            }
        }
    }

    // Get state variables in the same order as we define them,
    // since they may be in any order in the input list
    Vector<std::string> tmp_plot_names;

    // NOTE: raw state names are selected with exactly the same predicate the 3D
    //       plotfile uses, so the two output paths cannot drift.  It answers from
    //       the allocated width for the dry components and for the non-water
    //       species some schemes carry above the moist window, and from the
    //       moisture map inside that window -- a "rhoQn" the model does not carry
    //       would otherwise be read out of bounds when we ParallelCopy it below.
    const MoistureComponentIndices& mi = solverChoice.moisture_indices;

    erf_plotfile::Plot3DSelectionCapabilities capabilities;
    erf_plotfile::plot3d_set_state_capabilities(capabilities,
                                                mi,
                                                micro->Get_Qstate_Moist_Size(),
                                                micro->Get_Qstate_Size());

    for (int i = 0; i < cons_names.size(); ++i) {
        if ( containerHasElement(subvol_var_names, cons_names[i]) ) {
            if ( erf_plotfile::plot3d_fixed_variable_available(cons_names[i], capabilities) ) {
                tmp_plot_names.push_back(cons_names[i]);
            }
        }
    }

    // Check for velocity since it's not in cons_names
    if (containerHasElement(subvol_var_names, "x_velocity")) {
        tmp_plot_names.push_back("x_velocity");
    }
    if (containerHasElement(subvol_var_names, "y_velocity")) {
        tmp_plot_names.push_back("y_velocity");
    }
    if (containerHasElement(subvol_var_names, "z_velocity")) {
        tmp_plot_names.push_back("z_velocity");
    }

    // The physical height of each cell center, on any mesh: the plotfile itself holds only
    // the computational coordinates, which are not the height on a stretched or terrain-fitted
    // mesh, so there it is always written
    if (containerHasElement(subvol_var_names, "z_phys") ||
        SolverChoice::mesh_type != MeshType::ConstantDz) {
        tmp_plot_names.push_back("z_phys");
    }

    //
    // If the model we are running doesn't have the variable listed in the inputs file,
    //     just ignore it rather than aborting
    //
    // NOTE: we walk "derived_names" (not "derived_subvol_names") because the names must be
    //       pushed in the order WriteSubvolume computes them, and that order is the
    //       "derived_names" order.  "derived_subvol_names" is the unordered allow-list of
    //       the derived quantities WriteSubvolume knows how to fill.
    //
    // NOTE: there are no terrain-dependent names to gate here -- "z_phys" is handled
    //       above, and "detJ" and "terrain_IB_mask" are not in "derived_subvol_names", so
    //       WriteSubvolume cannot fill them and they never reach this loop.
    //
    for (int i = 0; i < derived_names.size(); ++i) {
        if ( containerHasElement(subvol_var_names,     derived_names[i]) &&
             containerHasElement(derived_subvol_names, derived_names[i]) ) {
            // NOTE: WriteSubvolume only computes "mucape" for a moist run, so it must not be
            //       named for a dry one even though the kernel itself is dry-safe.  The
            //       moisture map does not govern that name -- the 3D plotfile writes it for
            //       dry runs too -- so it is gated here rather than in has_derived_var().
            const bool ok_to_add = ( mi.has_moisture() || (derived_names[i] != "mucape") );
            if (ok_to_add && mi.has_derived_var(derived_names[i]))
            {
                tmp_plot_names.push_back(derived_names[i]);
            }
        } // hasElement
    }

    subvol_var_names = tmp_plot_names;
}

// Write plotfile to disk
void
ERF::WriteSubvolume (int isub,Vector<std::string> subvol_var_names)
{
    ParmParse pp("erf.subvol");

    Vector<Real> origin;
    Vector< int> ncell;
    Vector<Real> delta;

    // **************************************************************
    // Read in the origin, number of cells in each dir, and resolution
    // **************************************************************

    int lev_for_sub = 0;
    int offset = isub * AMREX_SPACEDIM;

    pp.getarr("origin",origin,offset,AMREX_SPACEDIM);
    pp.getarr("nxnynz", ncell,offset,AMREX_SPACEDIM);
    pp.getarr("dxdydz", delta,offset,AMREX_SPACEDIM);

    bool found = false;
    for (int i = 0; i <= finest_level; i++) {
        if (!found) {
            if (almostEqual(delta[offset+0],geom[i].CellSize(0)) &&
                almostEqual(delta[offset+1],geom[i].CellSize(1)) &&
                almostEqual(delta[offset+2],geom[i].CellSize(2)) ) {

                amrex::Print() << "WriteSubvolume:Resolution specified matches that of level " << i << std::endl;
                found = true;
                lev_for_sub = i;
            }
        }
    }

    if (!found) {
        amrex::Abort("Resolution specified for subvol does not match the resolution of any of the levels.");
    }


    // **************************************************************
    // Now that we know which level we're at, we can figure out which (i,j,k) the origin corresponds to
    // Note we use Real(1.0001) as a fudge factor since the division of two reals --> integer will do a floor
    // **************************************************************
    int i0 = static_cast<int>((origin[offset+0] - geom[lev_for_sub].ProbLo(0)) * Real(1.0001) / delta[offset+0]);
    int j0 = static_cast<int>((origin[offset+1] - geom[lev_for_sub].ProbLo(1)) * Real(1.0001) / delta[offset+1]);
    int k0 = static_cast<int>((origin[offset+2] - geom[lev_for_sub].ProbLo(2)) * Real(1.0001) / delta[offset+2]);

    found = false;
    if (almostEqual(geom[lev_for_sub].ProbLo(0)+i0*delta[offset+0],origin[offset+0]) &&
        almostEqual(geom[lev_for_sub].ProbLo(1)+j0*delta[offset+1],origin[offset+1]) &&
        almostEqual(geom[lev_for_sub].ProbLo(2)+k0*delta[offset+2],origin[offset+2]) )
    {
        amrex::Print() << "WriteSubvolume:Specified origin is the lower left corner of cell " << IntVect(i0,j0,k0) << std::endl;
        found = true;
    }

    if (!found) {
        amrex::Abort("Origin specified does not correspond to a node at this level.");
    }

    Box domain(geom[lev_for_sub].Domain());

    Box bx(IntVect(i0,j0,k0),IntVect(i0+ncell[offset+0]-1,j0+ncell[offset+1]-1,k0+ncell[offset+2]-1));
    amrex::Print() << "WriteSubvolume:Box requested is " << bx << std::endl;

    if (!domain.contains(bx))
    {
        amrex::Abort("WriteSubvolume:Box requested is larger than the existing domain");
    }

    // The fields are copied from the valid cells of this level, so its grids must cover the
    // box (always true at level 0; a refined level may cover only part of the domain)
    if (!grids[lev_for_sub].contains(bx))
    {
        amrex::Abort("WriteSubvolume:Box requested is not covered by the grids of level " +
                     std::to_string(lev_for_sub) + ", whose resolution it matches");
    }

    Vector<int> cs(AMREX_SPACEDIM);
    int count = pp.countval("chunk_size");
    if (count > 0) {
        pp.queryarr("chunk_size",cs,0,AMREX_SPACEDIM);
    } else {
        cs[0] = max_grid_size[0][0];
        cs[1] = max_grid_size[0][1];
        cs[2] = max_grid_size[0][2];
    }
    IntVect chunk_size(cs[0],cs[1],cs[2]);

    BoxArray ba(bx);
    ba.maxSize(chunk_size);

    amrex::Print() << "WriteSubvolume:BoxArray is " << ba << std::endl;

    Vector<std::string> varnames;
    varnames.insert(varnames.end(), subvol_var_names.begin(), subvol_var_names.end());

    int ncomp_mf = subvol_var_names.size();

    DistributionMapping dm(ba);

    MultiFab mf(ba, dm, ncomp_mf, 0);

    int mf_comp = 0;

    // *****************************************************************************************

    // First, copy any of the conserved state variables into the output plotfile
    for (int i = 0; i < cons_names.size(); ++i) {
        if (containerHasElement(subvol_var_names, cons_names[i])) {
            // the component behind the name, rather than its place in the name list
            const int cons_comp = erf_plotfile::plot3d_conserved_component_index(cons_names[i]);
            AMREX_ALWAYS_ASSERT(cons_comp >= 0 && cons_comp < vars_new[lev_for_sub][Vars::cons].nComp());
            // valid cells only: the subvolume lies inside the domain, so every output cell is a
            // valid source cell, and a ghost cell of a neighboring box may be out of date
            mf.ParallelCopy(vars_new[lev_for_sub][Vars::cons],cons_comp,mf_comp,1,0,0);
            mf_comp++;
        }
    }

    // *****************************************************************************************

    if (containerHasElement(subvol_var_names, "x_velocity") ||
        containerHasElement(subvol_var_names, "y_velocity") ||
        containerHasElement(subvol_var_names, "z_velocity"))
    {
        MultiFab mf_cc_vel(grids[lev_for_sub], dmap[lev_for_sub], AMREX_SPACEDIM, 0);
        average_face_to_cellcenter(mf_cc_vel,0,
                                   Array<const MultiFab*,3>{&vars_new[lev_for_sub][Vars::xvel],
                                                            &vars_new[lev_for_sub][Vars::yvel],
                                                            &vars_new[lev_for_sub][Vars::zvel]});
        if (containerHasElement(subvol_var_names, "x_velocity")) {
            mf.ParallelCopy(mf_cc_vel,0,mf_comp,1,0,0);
            mf_comp++;
        }
        if (containerHasElement(subvol_var_names, "y_velocity")) {
            mf.ParallelCopy(mf_cc_vel,1,mf_comp,1,0,0);
            mf_comp++;
        }
        if (containerHasElement(subvol_var_names, "z_velocity")) {
            mf.ParallelCopy(mf_cc_vel,2,mf_comp,1,0,0);
            mf_comp++;
        }
    }

    // *****************************************************************************************

    if (containerHasElement(subvol_var_names, "z_phys")) {
        mf.ParallelCopy(*z_phys_cc[lev_for_sub],0,mf_comp,1,0,0);
        mf_comp++;
    }

    // *****************************************************************************************

    // Finally, check for any derived quantities and compute them, inserting
    // them into our output multifab
    auto calculate_derived = [&](const std::string& der_name,
                                 MultiFab& src_mf,
                                 decltype(derived::erf_dernull)& der_function)
    {
        if (containerHasElement(subvol_var_names, der_name)) {
            MultiFab dmf(src_mf.boxArray(), src_mf.DistributionMap(), 1, 0);
            //
            // NOTE: we must not tile in z here because some of the derived quantities
            //       ("precipitable", "mucape") are whole-column operations and require
            //       the full column in each box
            //
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(dmf, TileNoZ()); mfi.isValid(); ++mfi)
            {
                const Box& tbx = mfi.tilebox();
                auto& dfab = dmf[mfi];
                auto& sfab = src_mf[mfi];
                auto& zfab = (*z_phys_cc[lev_for_sub])[mfi];
                der_function(tbx, dfab, 0, 1, sfab, zfab, Geom(lev_for_sub),
                             static_cast<Real>(t_new[0]), nullptr, lev_for_sub);
            }
            mf.ParallelCopy(dmf,0,mf_comp,1,0,0);
            mf_comp++;
        }
    };

    // *****************************************************************************************
    // NOTE: All derived variables computed below **MUST MATCH THE ORDER** of "derived_names"
    //       defined in ERF.H
    // *****************************************************************************************

    // NOTE: the moisture map is the authority on what moist data exists, the same
    //       test setSubVolVariables used when it selected these names.
    const MoistureComponentIndices& mi = solverChoice.moisture_indices;

    if (mi.has_moisture()) {
        calculate_derived("temp",    vars_new[lev_for_sub][Vars::cons], derived::erf_dermoisttemp);
    } else {
        calculate_derived("temp",    vars_new[lev_for_sub][Vars::cons], derived::erf_dertemp);
    }
    calculate_derived("theta",       vars_new[lev_for_sub][Vars::cons], derived::erf_dertheta);
    calculate_derived("KE",          vars_new[lev_for_sub][Vars::cons], derived::erf_derKE);
    calculate_derived("scalar",      vars_new[lev_for_sub][Vars::cons], derived::erf_derscalar);
    calculate_derived("soundspeed",  vars_new[lev_for_sub][Vars::cons], derived::erf_dersoundspeed);
    if (mi.has_moisture()) {
        calculate_derived("precipitable", vars_new[lev_for_sub][Vars::cons], derived::erf_derprecipitable);
        calculate_derived("mucape",      vars_new[lev_for_sub][Vars::cons], derived::erf_dermucape);
    }

    // *****************************************************************************************

    double time = t_new[lev_for_sub];

    std::string sf = subvol_file + "_" + std::to_string(isub);
    std::string subvol_filename;

    if (use_real_time_in_pltname) {
        const std::string dt_format = "%Y-%m-%d_%H:%M:%S"; // ISO 8601 standard
        subvol_filename = sf + getTimestamp(start_time+time, dt_format);
    } else {
       subvol_filename = Concatenate(sf + "_", istep[0], file_name_digits);
    }

    amrex::Print() <<"Writing subvolume into " << subvol_filename << std::endl;
    WriteSingleLevelPlotfile(subvol_filename,mf,varnames,geom[lev_for_sub],static_cast<amrex::Real>(time),istep[0]);

}
