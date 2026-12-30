/**
 * \file ERF_Plotfile.cpp
 */
#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_Constants.H"
#include "ERF_Container.H"
#include "ERF_EpochTime.H"
#include "ERF_NCPlotFile.H"
#include "ERF_NoahMPGitHash.H"
#include "ERF_PlotfileSelection.H"
#include "ERF_SrcHeaders.H"
#include "ERF_StormDiagnostics.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_Utils.H"
#ifdef ERF_USE_MOVING_BODIES
#include "ERF_StructureModelRegistry.H"
#endif
#include <AMReX_buildInfo.H>

#include <bit>
#include <cstdint>
#include <fstream>
#include <iomanip>

using namespace amrex;

namespace {
// Write one-component nodal MultiFabs (one per level) as VTK point data:
// dir/L<lev>_B<box>.vti per box (ImageData, raw binary Float32), indexed by <vtm_name>.vtm,
// which is written next to dir (in dir's parent directory).
// dir must not contain "plt" in its name: ParaView hands any such directory to its
// AMReX plotfile reader, which crashes on it.
// Assumes uniform spacing in every direction.
void
WriteNodalVTK (const std::string& dir, const std::string& vtm_name, const std::string& varname,
               const Vector<const MultiFab*>& mf, const Vector<Geometry>& geom)
{
    // The whole output is rewritten each time, so the old one is removed rather than kept
    UtilCreateDirectoryDestructive(dir, true);
    const std::string parent   = dir.substr(0, dir.find_last_of('/') + 1);
    const std::string dir_base = dir.substr(parent.size());

    // The sizes and values are written in the host's byte order (if constexpr, since a
    // conditional on this compile-time constant is flagged as unreachable code by clang)
    const char* byte_order = "LittleEndian";
    if constexpr (std::endian::native == std::endian::big) { byte_order = "BigEndian"; }

    auto piece_file = [] (int lev, int box) {
        return "L" + std::to_string(lev) + "_B" + std::to_string(box) + ".vti";
    };
    auto extent = [] (const Box& bx) {
        const IntVect lo = bx.smallEnd(), hi = bx.bigEnd();
        return std::to_string(lo[0]) + " " + std::to_string(hi[0]) + " " +
               std::to_string(lo[1]) + " " + std::to_string(hi[1]) + " " +
               std::to_string(lo[2]) + " " + std::to_string(hi[2]);
    };

    for (int lev = 0; lev < mf.size(); ++lev) {
        const Real* plo = geom[lev].ProbLo();
        const Real* dx  = geom[lev].CellSize();

        // Copy every box of this rank to the host, then wait once
        Vector<int> box_index;
        Vector<std::unique_ptr<FArrayBox>> hfabs;
        for (MFIter mfi(*mf[lev]); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.validbox();
            hfabs.push_back(std::make_unique<FArrayBox>(bx, 1, The_Pinned_Arena()));
            hfabs.back()->copy<RunOn::Device>((*mf[lev])[mfi], bx);
            box_index.push_back(mfi.index());
        }
        Gpu::streamSynchronize();

        for (int n = 0; n < hfabs.size(); ++n) {
            const FArrayBox& hfab = *hfabs[n];
            const Box& bx = hfab.box();
            const auto npts = static_cast<std::size_t>(bx.numPts());
            std::vector<float> data(npts);
            const Real* src = hfab.dataPtr();
            for (std::size_t m = 0; m < npts; ++m) { data[m] = static_cast<float>(src[m]); }
            const auto nbytes = static_cast<std::uint64_t>(npts * sizeof(float));

            const std::string fname = dir + "/" + piece_file(lev, box_index[n]);
            std::ofstream ofs(fname, std::ios::binary);
            if (!ofs.is_open()) { FileOpenFailed(fname); }
            ofs << std::setprecision(17)
                << "<?xml version=\"1.0\"?>\n"
                << "<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"" << byte_order
                << "\" header_type=\"UInt64\">\n"
                << "<ImageData WholeExtent=\"" << extent(bx) << "\" Origin=\""
                << plo[0] << " " << plo[1] << " " << plo[2] << "\" Spacing=\""
                << dx[0] << " " << dx[1] << " " << dx[2] << "\">\n"
                << "<Piece Extent=\"" << extent(bx) << "\">\n"
                << "<PointData Scalars=\"" << varname << "\">\n"
                << "<DataArray type=\"Float32\" Name=\"" << varname
                << "\" format=\"appended\" offset=\"0\"/>\n"
                << "</PointData>\n<CellData/>\n</Piece>\n</ImageData>\n"
                << "<AppendedData encoding=\"raw\">\n_";
            ofs.write(reinterpret_cast<const char*>(&nbytes), sizeof(nbytes));
            ofs.write(reinterpret_cast<const char*>(data.data()), static_cast<std::streamsize>(nbytes));
            ofs << "\n</AppendedData>\n</VTKFile>\n";
            ofs.close();
            if (ofs.fail()) { Abort("WriteNodalVTK: failed writing " + fname); }
        }
    }

    if (ParallelDescriptor::IOProcessor()) {
        const std::string fname = parent + vtm_name + ".vtm";
        std::ofstream ofs(fname);
        if (!ofs.is_open()) { FileOpenFailed(fname); }
        ofs << "<?xml version=\"1.0\"?>\n"
            << "<VTKFile type=\"vtkMultiBlockDataSet\" version=\"1.0\" byte_order=\"" << byte_order << "\">\n"
            << "<vtkMultiBlockDataSet>\n";
        for (int lev = 0; lev < mf.size(); ++lev) {
            ofs << "<Block index=\"" << lev << "\" name=\"Level_" << lev << "\">\n";
            for (int b = 0; b < mf[lev]->boxArray().size(); ++b) {
                ofs << "<DataSet index=\"" << b << "\" file=\"" << dir_base << "/" << piece_file(lev, b) << "\"/>\n";
            }
            ofs << "</Block>\n";
        }
        ofs << "</vtkMultiBlockDataSet>\n</VTKFile>\n";
        ofs.close();
        if (ofs.fail()) { Abort("WriteNodalVTK: failed writing " + fname); }
    }
}
} // namespace

// Write the nodal EB level set of every level that exists now, once, as eb_levelset.vtm +
// eb_levelset/L<lev>_B<box>.vti in the directory of erf.plot_file_1.
// The EB does not move, so this goes with the EB surface output (erf.write_eb_surface).
void
ERF::WriteEBLevelSet ()
{
    if (SolverChoice::mesh_type != MeshType::ConstantDz) {
        Print() << "WARNING: EB level set output assumes uniform dz (mesh_type = ConstantDz); "
                << "skipping it" << std::endl;
        return;
    }
    Vector<const MultiFab*> ls(finest_level+1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        ls[lev] = &EBFactory(lev).getLevelSet();
    }
    // The directory of the plotfiles (everything up to the last '/' of erf.plot_file_1)
    const std::string plot_dir = plot3d_file_1.substr(0, plot3d_file_1.find_last_of('/') + 1);
    WriteNodalVTK(plot_dir + "eb_levelset", "eb_levelset", "levelset", ls, geom);
}


void
ERF::setPlotVariables (const std::string& pp_plot_var_names, Vector<std::string>& plot_var_names)
{
    ParmParse pp(pp_prefix);

    if (pp.contains(pp_plot_var_names.c_str()))
    {
        std::string nm;

        int nPltVars = pp.countval(pp_plot_var_names.c_str());

        for (int i = 0; i < nPltVars; i++)
        {
            pp.get(pp_plot_var_names.c_str(), nm, i);

            // Add the named variable to our list of plot variables
            // if it is not already in the list
            if (!containerHasElement(plot_var_names, nm)) {
                plot_var_names.push_back(nm);
            }
        }
    } else {
        //
        // The default is to add none of the variables to the list
        //
        plot_var_names.clear();
    }

    canonicalizePlot3DVariables(plot_var_names);
}

//
// Reduce an arbitrary list of requested 3D variable names to the ones this run
// can actually produce, in the canonical order that FillPlot3DVars fills them.
// Split out of setPlotVariables so that consumers that do not read their
// request from erf.plot_vars_* -- the station sampler -- select variables the
// same way.
//
void
ERF::canonicalizePlot3DVariables (Vector<std::string>& plot_var_names)
{
    // Get state variables in the same order as we define them,
    // since they may be in any order in the input list.
    Vector<std::string> tmp_plot_names;
    erf_plotfile::Plot3DSelectionCapabilities capabilities;
    // This is called before vars_new is allocated, so the microphysics interface
    // is the source of truth for the conserved-state layout.
    //
    // NOTE: the allocated width bounds the dry names and the non-water species
    //       that sit above the moist window, but *not* the moist components
    //       themselves: those are selected from solverChoice.moisture_indices,
    //       because a scheme may allocate moist components it never integrates
    //       (see the MoistureComponentIndices class comment) and those must not
    //       reach a plotfile.
    erf_plotfile::plot3d_set_state_capabilities(capabilities,
                                                solverChoice.moisture_indices,
                                                micro->Get_Qstate_Moist_Size(),
                                                micro->Get_Qstate_Size());
    capabilities.time_average_storage = solverChoice.time_avg_vel;
    capabilities.interval_mean_storage = solverChoice.compute_mean_vars;
    // qsrc_sw / qsrc_lw are available whenever qheating_rates is allocated,
    // i.e. for any erf.radiation_model other than None.
    capabilities.radiation_heating_storage =
        erf_plotfile::radiation_heating_storage_available(solverChoice.rad_type);
    capabilities.eddy_diffusivity_storage = true;
    capabilities.dissipation_storage = true;
    capabilities.wall_distance_storage = true;
    for (int lev = 0; lev <= max_level; ++lev) {
        capabilities.eddy_diffusivity_storage =
            capabilities.eddy_diffusivity_storage && solverChoice.turbChoice[lev].use_kturb;
        capabilities.dissipation_storage =
            capabilities.dissipation_storage &&
            (solverChoice.diffChoice.molec_diff_type != MolecDiffType::None ||
             solverChoice.turbChoice[lev].use_kturb);
        capabilities.wall_distance_storage =
            capabilities.wall_distance_storage &&
            solverChoice.turbChoice[lev].rans_type != RANSType::None;
    }

    for (int i = 0; i < cons_names.size(); ++i) {
        if (containerHasElement(plot_var_names, cons_names[i])) {
            if (erf_plotfile::plot3d_fixed_variable_available(cons_names[i], capabilities)) {
                tmp_plot_names.push_back(cons_names[i]);
            }
        }
    }

    // check for velocity since it's not in cons_names
    // if we are asked for any velocity component, we will need them all
    if (containerHasElement(plot_var_names, "x_velocity") ||
        containerHasElement(plot_var_names, "y_velocity") ||
        containerHasElement(plot_var_names, "z_velocity")) {
        tmp_plot_names.push_back("x_velocity");
        tmp_plot_names.push_back("y_velocity");
        tmp_plot_names.push_back("z_velocity");
    }

    //
    // If the model we are running doesn't have the variable listed in the inputs file,
    //     just ignore it rather than aborting
    //
#ifdef ERF_USE_WINDFARM
    // NOTE: these mirror the conditions guarding the Nturb/SMark fills in Write3DPlotFile;
    //       if they diverge, the names and the filled components will not line up.
    const bool wf_is_AD  = (solverChoice.windfarm_type == WindFarmType::SimpleAD ||
                            solverChoice.windfarm_type == WindFarmType::GeneralAD);
    const bool wf_active = (solverChoice.windfarm_type == WindFarmType::Fitch ||
                            solverChoice.windfarm_type == WindFarmType::EWP   || wf_is_AD);
#endif

    for (int i = 0; i < derived_names.size(); ++i) {
        if ( containerHasElement(plot_var_names, derived_names[i]) ) {
            bool ok_to_add = ( (solverChoice.terrain_type == TerrainType::ImmersedForcing || solverChoice.buildings_type == BuildingsType::ImmersedForcing ) ||
                               (derived_names[i] != "terrain_IB_mask") );
            ok_to_add     &= ( ibseb_params.enable ||
                               (derived_names[i] != "ibseb_nfaces" && derived_names[i] != "ibseb_tskin" &&
                                derived_names[i] != "ibseb_sw_abs" && derived_names[i] != "ibseb_shadow" &&
                                derived_names[i] != "ibseb_lw_net" && derived_names[i] != "ibseb_f_sky" &&
                                derived_names[i] != "ibseb_H" && derived_names[i] != "ibseb_G") );
            ok_to_add     &= ( (SolverChoice::terrain_type == TerrainType::StaticFittedMesh) ||
                               (SolverChoice::terrain_type == TerrainType::MovingFittedMesh) ||
                               (derived_names[i] != "detJ") );
            ok_to_add     &= ( (SolverChoice::terrain_type == TerrainType::StaticFittedMesh) ||
                               (SolverChoice::terrain_type == TerrainType::MovingFittedMesh) ||
                               (derived_names[i] != "z_phys") );
            ok_to_add     &= ( (SolverChoice::terrain_type == TerrainType::StaticFittedMesh) ||
                               (SolverChoice::terrain_type == TerrainType::MovingFittedMesh) ||
                               (derived_names[i] != "h_xi" && derived_names[i] != "h_eta" &&
                                derived_names[i] != "h_zeta") );
#ifdef ERF_USE_WINDFARM
            // NOTE: the windfarm names must be added here, in derived_names order, since
            //       that is where Write3DPlotFile fills them (see ERF.H "MUST MATCH THE ORDER").
            ok_to_add     &= ( wf_active ||
                               (derived_names[i] != "num_turb" && derived_names[i] != "SMark0") );
            ok_to_add     &= ( wf_is_AD  || (derived_names[i] != "SMark1") );
#endif
            if (ok_to_add)
            {
                if (erf_plotfile::plot3d_fixed_variable_available(derived_names[i], capabilities)) {
                    tmp_plot_names.push_back(derived_names[i]);
                }
            } // use_terrain?
        } // hasElement
    }

#ifdef ERF_USE_PARTICLES
    Vector<std::string> configured_particle_names;
    for (const auto& name : particleData.getNamesUnalloc()) {
        configured_particle_names.push_back(name);
    }
    for (const auto& name : particleData.getNames()) {
        if (!containerHasElement(configured_particle_names, name)) {
            configured_particle_names.push_back(name);
        }
    }
    for (const auto& name : erf_plotfile::plot3d_selected_particle_count_names(
             plot_var_names, configured_particle_names)) {
        tmp_plot_names.push_back(name + "_count");
    }
#endif

    plot_var_names = tmp_plot_names;
}

void
ERF::appendPlotVariables (const std::string& pp_plot_var_names, Vector<std::string>& a_plot_var_names)
{
    ParmParse pp(pp_prefix);

    Vector<std::string> plot_var_names(0);
    if (pp.contains(pp_plot_var_names.c_str())) {
        std::string nm;
        int nPltVars = pp.countval(pp_plot_var_names.c_str());
        for (int i = 0; i < nPltVars; i++) {
            pp.get(pp_plot_var_names.c_str(), nm, i);
            // Add the named variable to our list of plot variables
            // if it is not already in the list
            if (!containerHasElement(plot_var_names, nm)) {
                plot_var_names.push_back(nm);
            }
        }
    }

    appendPlot3DVariables(plot_var_names, a_plot_var_names);

    // Finally, check to see if we found all the requested variables
    for (const auto& plot_name : plot_var_names) {
        if (!containerHasElement(a_plot_var_names, plot_name)) {
             if (amrex::ParallelDescriptor::IOProcessor()) {
                 Warning("\nWARNING: Requested to plot variable '" + plot_name + "' but it is not available");
             }
        }
    }
}

//
// Append the microphysics- and particle-provided 3D variables that appear in
// the request.  Split out of appendPlotVariables for the same reason as
// canonicalizePlot3DVariables.
//
void
ERF::appendPlot3DVariables (const Vector<std::string>& plot_var_names,
                            Vector<std::string>& a_plot_var_names)
{
    Vector<std::string> tmp_plot_names(0);
#ifdef ERF_USE_PARTICLES
    Vector<std::string> particle_mesh_plot_names;
    particleData.GetMeshPlotVarNames( particle_mesh_plot_names );
    if (particle_mesh_plot_names.size() > 0) {
        static bool first_call = true;
        if (first_call) {
            Print() << "ParticleData: the following additional Eulerian variables are available to plot:\n";
            for (int i = 0; i < particle_mesh_plot_names.size(); i++) {
                Print() << "    " << particle_mesh_plot_names[i] << "\n";
            }
            first_call = false;
        }
        for (int i = 0; i < particle_mesh_plot_names.size(); i++) {
            std::string tmp(particle_mesh_plot_names[i]);
            if (containerHasElement(plot_var_names, tmp) &&
                !containerHasElement(tmp_plot_names, tmp)) {
                tmp_plot_names.push_back(tmp);
            }
        }
    }
#endif

    {
        Vector<std::string> microphysics_plot_names;
        micro->GetPlotVarNames(microphysics_plot_names);
        if (microphysics_plot_names.size() > 0) {
            static bool first_call = true;
            if (first_call) {
                Print() << getEnumNameString(solverChoice.moisture_type)
                        << ": the following additional variables are available to plot:\n";
                for (int i = 0; i < microphysics_plot_names.size(); i++) {
                    Print() << "    " << microphysics_plot_names[i] << "\n";
                }
                first_call = false;
            }
            for (auto& plot_name : microphysics_plot_names) {
                if (containerHasElement(plot_var_names, plot_name) &&
                    !containerHasElement(tmp_plot_names, plot_name)) {
                    tmp_plot_names.push_back(plot_name);
                }
            }
        }
    }

    // The moisture tags' mixing ratios (tr_<species>_<tag>); filled after the microphysics
    // variables in FillPlot3DVars, in this order
    if (moisture_tags) {
        for (const auto& plot_name : moisture_tags->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name) &&
                !containerHasElement(tmp_plot_names, plot_name)) {
                tmp_plot_names.push_back(plot_name);
            }
        }
    }

#ifdef ERF_USE_FIRE
    // The fire engine's fields, at k = 0 of the fire grid's level; filled last
    // in FillPlot3DVars, in this order
    if (m_fire_coupler) {
        for (const auto& plot_name : m_fire_coupler->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name) &&
                !containerHasElement(tmp_plot_names, plot_name)) {
                tmp_plot_names.push_back(plot_name);
            }
        }
    }
#endif

#ifdef ERF_USE_FLOOD
    // The flood engine's fields, at k = 0 of the flood grid's level; filled
    // after the fire's in FillPlot3DVars, in this order
    if (m_flood_coupler) {
        for (const auto& plot_name : m_flood_coupler->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name) &&
                !containerHasElement(tmp_plot_names, plot_name)) {
                tmp_plot_names.push_back(plot_name);
            }
        }
    }
#endif

#ifdef ERF_USE_MOVING_BODIES
    // The structure model's fields; filled after the fire's and the flood's in FillPlot3DVars, in this order
    if (m_structure_model) {
        // Every name ERF and the other models provide, requested or not: a model name among
        // them would be dropped here and still filled there
        std::vector<std::string> taken(cons_names.begin(), cons_names.end());
        taken.insert(taken.end(), derived_names.begin(), derived_names.end());
        {
            Vector<std::string> micro_names;
            micro->GetPlotVarNames(micro_names);
            taken.insert(taken.end(), micro_names.begin(), micro_names.end());
        }
        if (moisture_tags) {
            for (const auto& n : moisture_tags->plot_var_names()) { taken.push_back(n); }
        }
#ifdef ERF_USE_PARTICLES
        taken.insert(taken.end(), particle_mesh_plot_names.begin(), particle_mesh_plot_names.end());
#endif
#ifdef ERF_USE_FIRE
        if (m_fire_coupler) {
            for (const auto& n : m_fire_coupler->plot_var_names()) { taken.push_back(n); }
        }
#endif
#ifdef ERF_USE_FLOOD
        if (m_flood_coupler) {
            for (const auto& n : m_flood_coupler->plot_var_names()) { taken.push_back(n); }
        }
#endif
        check_structure_plot_names(*m_structure_model, taken);
        for (const auto& plot_name : m_structure_model->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name) &&
                !containerHasElement(tmp_plot_names, plot_name)) {
                tmp_plot_names.push_back(plot_name);
            }
        }
    }
#endif

    for (int i = 0; i < tmp_plot_names.size(); i++) {
        if (!containerHasElement(a_plot_var_names, tmp_plot_names[i])) {
            a_plot_var_names.push_back(tmp_plot_names[i]);
        }
    }
}

// set plotfile variable names
Vector<std::string>
ERF::PlotFileVarNames (Vector<std::string> plot_var_names )
{
    Vector<std::string> names;

    names.insert(names.end(), plot_var_names.begin(), plot_var_names.end());

    return names;

}

//
// Build the per-level scratch data that filling the 3D plot variables needs:
// ghost cells on the state, cell-centered velocities, and the cell-centered
// stress and SFS flux tensors.  This is separate from FillPlot3DVars because
// it is work done once for all levels, and because the vorticity path needs
// every level filled before any level is used.
//
// Factored out of Write3DPlotFile so that every consumer of the 3D plot
// variables -- the plotfile writer and the station sampler -- computes them
// the same way.
//
void
ERF::BuildPlot3DScratch (const Vector<std::string>& plot_var_names, Plot3DScratch& scratch,
                         int max_lev, bool sync_solution)
{
    auto& mf_cc_vel = scratch.mf_cc_vel;
    auto& mf_cc_tau = scratch.mf_cc_tau;
    auto& mf_cc_fx  = scratch.mf_cc_fx;

    // The scratch is indexed by level whatever is built, so that a level the
    // caller does not read is simply an empty MultiFab rather than a shift.
    mf_cc_vel.resize(finest_level+1);
    mf_cc_tau.resize(finest_level+1);
    mf_cc_fx.resize(finest_level+1);

    const int top_lev = (max_lev < 0) ? finest_level : std::min(max_lev, finest_level);

    // Lagrangian microphysics with AMR (TwoWay): synchronize the
    // microphysics-owned storage before rebuilding the active moisture state
    // used by the plotfile diagnostics.  This modifies the coarse solution, so
    // a caller that runs at every step rather than at plotfile cadence asks not
    // to do it: turning a diagnostic on must not change the answer.
    if (sync_solution
        && Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian
        && solverChoice.coupling_type == CouplingType::TwoWay
        && finest_level >= 1) {
        micro->AverageDownMicroVars(finest_level);
        for (int flev = finest_level-1; flev >= 0; --flev) {
            AverageDownMoistStateTo(flev);
        }
    }

    // We Fillpatch here because some of the derived quantities require derivatives
    //     which require ghost cells to be filled.  We do not need to call FillPatcher
    //     because we don't need to set interior fine points.
    // NOTE: the momenta here are only used as scratch space, the momenta themselves are not fillpatched

    // Level 0 FillPatch
    FillPatchCrseLevel(0, t_new[0], {&vars_new[0][Vars::cons], &vars_new[0][Vars::xvel],
                       &vars_new[0][Vars::yvel], &vars_new[0][Vars::zvel]});

    for (int lev = 1; lev <= top_lev; ++lev) {
        bool fillset = false;
        FillPatchFineLevel(lev, t_new[lev], {&vars_new[lev][Vars::cons], &vars_new[lev][Vars::xvel],
                           &vars_new[lev][Vars::yvel], &vars_new[lev][Vars::zvel]},
                          {&vars_new[lev][Vars::cons], &rU_new[lev], &rV_new[lev], &rW_new[lev]},
                           fillset);
    }

    // Get qmoist pointers if using moisture
    for (int lev = 0; lev <= finest_level; ++lev) {
        for (int mvar(0); mvar<qmoist[lev].size(); ++mvar) {
            qmoist[lev][mvar] = micro->Get_Qmoist_Ptr(lev,mvar);
        }
    }

    // Array of MultiFabs for cell-centered velocity

    if (containerHasElement(plot_var_names, "x_velocity"    ) ||
        containerHasElement(plot_var_names, "y_velocity"    ) ||
        containerHasElement(plot_var_names, "z_velocity"    ) ||
        containerHasElement(plot_var_names, "magvel"        ) ||
        containerHasElement(plot_var_names, "helicity"      ) ||
        containerHasElement(plot_var_names, "local_helicity") ||
        containerHasElement(plot_var_names, "vort_stretching") ||
        containerHasElement(plot_var_names, "lateral_convergence") ||
        containerHasElement(plot_var_names, "vorticity_x"   ) ||
        containerHasElement(plot_var_names, "vorticity_y"   ) ||
        containerHasElement(plot_var_names, "vorticity_z"   ) ) {

        for (int lev = 0; lev <= top_lev; ++lev) {
            mf_cc_vel[lev].define(grids[lev], dmap[lev], AMREX_SPACEDIM, IntVect(1,1,1));
            mf_cc_vel[lev].setVal(bogus_large_value);
            average_face_to_cellcenter(mf_cc_vel[lev],0,
                                       Array<const MultiFab*,3>{&vars_new[lev][Vars::xvel],
                                                                &vars_new[lev][Vars::yvel],
                                                                &vars_new[lev][Vars::zvel]}, 1);
        } // lev
    } // if (vel or vort)


    if (containerHasElement(plot_var_names, "Tau11" ) ||
        containerHasElement(plot_var_names, "Tau12" ) ||
        containerHasElement(plot_var_names, "Tau13" ) ||
        containerHasElement(plot_var_names, "Tau21" ) ||
        containerHasElement(plot_var_names, "Tau22" ) ||
        containerHasElement(plot_var_names, "Tau23" ) ||
        containerHasElement(plot_var_names, "Tau31" ) ||
        containerHasElement(plot_var_names, "Tau32" ) ||
        containerHasElement(plot_var_names, "Tau33" )) {

        for (int lev = 0; lev <= top_lev; ++lev) {
            mf_cc_tau[lev].define(grids[lev], dmap[lev], 9, IntVect(1,1,1));
            mf_cc_tau[lev].setVal(bogus_large_value);

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_cc_tau[lev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                // todo - clean this up
                const Box& bxcc= mfi.tilebox();

                // Without terrain or lateral surface-layer BCs (or vertical implicit diffusion, for
                // tau31/tau32) the transposed components are not stored: the stress is symmetric
                // there and the momentum equations use tau12/tau13/tau23 in their place, so do too
                const Array4<Real>  tau12 = (Tau[lev][TauType::tau12]) ? Tau[lev][TauType::tau12]->array(mfi) : Array4<Real>{};
                const Array4<Real>  tau21 = (Tau[lev][TauType::tau21]) ? Tau[lev][TauType::tau21]->array(mfi) : tau12;

                const Array4<Real>  tau13 = (Tau[lev][TauType::tau13]) ? Tau[lev][TauType::tau13]->array(mfi) : Array4<Real>{};
                const Array4<Real>  tau31 = (Tau[lev][TauType::tau31]) ? Tau[lev][TauType::tau31]->array(mfi) : tau13;

                const Array4<Real>  tau23 = (Tau[lev][TauType::tau23]) ? Tau[lev][TauType::tau23]->array(mfi) : Array4<Real>{};
                const Array4<Real>  tau32 = (Tau[lev][TauType::tau32]) ? Tau[lev][TauType::tau32]->array(mfi) : tau23;

                const Array4<Real>& tau_cc   = mf_cc_tau[lev].array(mfi);
                ParallelFor(bxcc, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                    tau_cc(i, j, k, TauType::tau12) = (tau12) ? fourth * (tau12(i, j, k) + tau12(i, j+1, k) + tau12(i+1,j+1,k) + tau12(i+1, j, k)) : zero;
                    tau_cc(i, j, k, TauType::tau21) = (tau21) ? fourth * (tau21(i, j, k) + tau21(i, j+1, k) + tau21(i+1,j+1,k) + tau21(i+1, j, k)) : zero;
                    tau_cc(i, j, k, TauType::tau13) = (tau13) ? fourth * (tau13(i, j, k) + tau13(i, j, k+1) + tau13(i+1,j,k+1) + tau13(i+1, j, k)) : zero;
                    tau_cc(i, j, k, TauType::tau31) = (tau31) ? fourth * (tau31(i, j, k) + tau31(i, j, k+1) + tau31(i+1,j,k+1) + tau31(i+1, j, k)) : zero;
                    tau_cc(i, j, k, TauType::tau23) = (tau23) ? fourth * (tau23(i, j, k) + tau23(i, j, k+1) + tau23(i,j+1,k+1) + tau23(i, j+1, k)) : zero;
                    tau_cc(i, j, k, TauType::tau32) = (tau32) ? fourth * (tau32(i, j, k) + tau32(i, j, k+1) + tau32(i,j+1,k+1) + tau32(i, j+1, k)) : zero;
                });
            }
        }
    }

    if (containerHasElement(plot_var_names, "hfx1" ) ||
        containerHasElement(plot_var_names, "hfx2" ) ||
        containerHasElement(plot_var_names, "hfx3" ) ||
        containerHasElement(plot_var_names, "q1fx1" ) ||
        containerHasElement(plot_var_names, "q1fx2" ) ||
        containerHasElement(plot_var_names, "q1fx3" ) ||
        containerHasElement(plot_var_names, "q2fx3" ))
    {
        for (int lev = 0; lev <= top_lev; ++lev) {
            mf_cc_fx[lev].define(grids[lev], dmap[lev], 7, IntVect(1,1,1));
            mf_cc_fx[lev].setVal(bogus_large_value);

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_cc_fx[lev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bxcc= mfi.tilebox();

                const Array4<Real>& hfx1 = (SFS_hfx1_lev[lev]) ? SFS_hfx1_lev[lev]->array(mfi) : Array4<Real>{};
                const Array4<Real>& hfx2 = (SFS_hfx2_lev[lev]) ? SFS_hfx2_lev[lev]->array(mfi) : Array4<Real>{};
                const Array4<Real>& hfx3 = (SFS_hfx3_lev[lev]) ? SFS_hfx3_lev[lev]->array(mfi) : Array4<Real>{};
                const Array4<Real>& q1fx1 = (SFS_q1fx1_lev[lev]) ? SFS_q1fx1_lev[lev]->array(mfi) : Array4<Real>{};
                const Array4<Real>& q1fx2 = (SFS_q1fx2_lev[lev]) ? SFS_q1fx2_lev[lev]->array(mfi) : Array4<Real>{};
                const Array4<Real>& q1fx3 = (SFS_q1fx3_lev[lev]) ? SFS_q1fx3_lev[lev]->array(mfi) : Array4<Real>{};
                const Array4<Real>& q2fx3 = (SFS_q2fx3_lev[lev]) ? SFS_q2fx3_lev[lev]->array(mfi) : Array4<Real>{};

                const Array4<Real>& tau_fx   = mf_cc_fx[lev].array(mfi);
                ParallelFor(bxcc, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                    tau_fx(i, j, k, 0) = (hfx1) ? 0.5 * (hfx1(i, j, k) + hfx1(i+1, j  , k)) : 0.0;
                    tau_fx(i, j, k, 1) = (hfx2) ? 0.5 * (hfx2(i, j, k) + hfx2(i  , j+1, k)) : 0.0;
                    tau_fx(i, j, k, 2) = (hfx3) ? 0.5 * (hfx3(i, j, k) + hfx3(i  , j  , k+1)) : 0.0;
                    tau_fx(i, j, k, 3) = (q1fx1) ? 0.5 * (q1fx1(i, j, k) + q1fx1(i+1, j  , k)) : 0.0;
                    tau_fx(i, j, k, 4) = (q1fx2) ? 0.5 * (q1fx2(i, j, k) + q1fx2(i  , j+1, k)) : 0.0;
                    tau_fx(i, j, k, 5) = (q1fx3) ? 0.5 * (q1fx3(i, j, k) + q1fx3(i  , j  , k+1)) : 0.0;
                    tau_fx(i, j, k, 6) = (q2fx3) ? 0.5 * (q2fx3(i, j, k) + q2fx3(i  , j  , k+1)) : 0.0;
                });
            }
        }
    }

    // We need ghost cells if computing anything from the velocity gradients
    if ( containerHasElement(plot_var_names, "vorticity_x")||
         containerHasElement(plot_var_names, "vorticity_y") ||
         containerHasElement(plot_var_names, "vorticity_z") ||
         containerHasElement(plot_var_names, "helicity") ||
         containerHasElement(plot_var_names, "local_helicity") ||
         containerHasElement(plot_var_names, "vort_stretching") ||
         containerHasElement(plot_var_names, "lateral_convergence") )
    {
        amrex::Interpolater* mapper = &cell_cons_interp;
        FillBdyCCVels(mf_cc_vel[0],geom[0]);
        for (int lev = 1; lev <= top_lev; ++lev)
        {
            Real new_time = static_cast<Real>(t_new[lev]);
            Vector<MultiFab*> fmf = {&(mf_cc_vel[lev]), &(mf_cc_vel[lev])};
            Vector<Real> ftime    = {new_time,new_time};
            Vector<MultiFab*> cmf = {&mf_cc_vel[lev-1], &mf_cc_vel[lev-1]};
            Vector<Real> ctime    = {new_time,new_time};

            // Call FillPatch which ASSUMES that all ghost cells at lev-1 have already been filled
            FillPatchTwoLevels(mf_cc_vel[lev], mf_cc_vel[lev].nGrowVect(), IntVect(0,0,0),
                               static_cast<Real>(t_new[lev]), cmf, ctime, fmf, ftime,
                               0, 0, mf_cc_vel[lev].nComp(), geom[lev-1], geom[lev],
                               refRatio(lev-1), mapper, domain_bcs_type,
                               BaseBCVars::rho0_bc_comp);
            FillBdyCCVels(mf_cc_vel[lev],geom[lev]);
        } // lev
    } // if (vort)
}

//
// Fill one level of a destination MultiFab with the named 3D plot variables,
// in the canonical order given by PlotFileVarNames.  mf_dst must be laid out
// on grids[lev]/dmap[lev] and have ncomp_mf components; its ghost cells, if
// any, are left untouched (the station sampler fills them itself).
//
// scratch must have been built by BuildPlot3DScratch for the same variable
// list.
//
void
ERF::FillPlot3DVars (int lev,
                     const Vector<std::string>& plot_var_names,
                     Plot3DScratch& scratch,
                     MultiFab& mf_dst,
                     int ncomp_mf,
                     Real tnew)
{
    auto& mf_cc_vel = scratch.mf_cc_vel;
    auto& mf_cc_tau = scratch.mf_cc_tau;
    auto& mf_cc_fx  = scratch.mf_cc_fx;

    // Make sure getPgivenRTh and getTgivenRandRTh don't fail
    if (check_for_nans) {
        check_for_negative_theta(vars_new[lev][Vars::cons]);
    }

    int mf_comp = 0;
    const int ncomp_cons_lev = vars_new[lev][Vars::cons].nComp();

    // The moisture map is the authority on which moisture variables exist;
    // this only re-checks that the components it names are inside the state
    // that was actually allocated, which would be a registration bug.
    const MoistureComponentIndices& mi = solverChoice.moisture_indices;
    auto assert_comps_in_state =
        [&](const char* /*field*/, const MoistureComponentIndices::CompList& list)
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            !list.empty(), "aggregate 3D plot variable requires at least one moist species");
        for (int n = 0; n < list.size; ++n) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                list.comp[n] >= 0 && list.comp[n] < ncomp_cons_lev,
                "aggregate 3D plot variable names a moist component outside the state");
        }
    };

    // Sum a moisture component list into the next plot component as a mixing
    // ratio: the state holds rho-weighted species, so the sum is divided by
    // density on the way out.
    auto copy_moist_sum = [&](const MoistureComponentIndices::CompList& list)
    {
        MultiFab::Copy(mf_dst, vars_new[lev][Vars::cons], list.comp[0], mf_comp, 1, 0);
        for (int n = 1; n < list.size; ++n) {
            MultiFab::Add(mf_dst, vars_new[lev][Vars::cons], list.comp[n], mf_comp, 1, 0);
        }
        MultiFab::Divide(mf_dst, vars_new[lev][Vars::cons], Rho_comp, mf_comp, 1, 0);
        mf_comp += 1;
    };

    // Copy one moist species out of the state as a mixing ratio.
    auto copy_moist_species = [&](const std::string& name)
    {
        const int comp = mi.comp_for_var(name);
        if (containerHasElement(plot_var_names, name) && (comp >= 0)) {
            AMREX_ALWAYS_ASSERT(comp < ncomp_cons_lev);
            MultiFab::Copy(  mf_dst, vars_new[lev][Vars::cons], comp    , mf_comp, 1, 0);
            MultiFab::Divide(mf_dst, vars_new[lev][Vars::cons], Rho_comp, mf_comp, 1, 0);
            mf_comp += 1;
        }
    };

    // Copy one moist diagnostic out of the scheme's qmoist arrays.
    auto copy_moist_diagnostic = [&](const std::string& name)
    {
        const int idx = mi.qmoist_index_for_var(name);
        if (containerHasElement(plot_var_names, name) && (idx >= 0)) {
            AMREX_ALWAYS_ASSERT(idx < static_cast<int>(qmoist[lev].size()) &&
                                qmoist[lev][idx] != nullptr);
            MultiFab::Copy(mf_dst, *(qmoist[lev][idx]), 0, mf_comp, 1, 0);
            mf_comp += 1;
        }
    };

    BoxArray ba(vars_new[lev][Vars::cons].boxArray());
    DistributionMapping dm = vars_new[lev][Vars::cons].DistributionMap();

    // First, copy any of the conserved state variables into the output plotfile
    for (int i = 0; i < cons_names.size(); ++i) {
        if (containerHasElement(plot_var_names, cons_names[i])) {
            const int cons_comp = erf_plotfile::plot3d_conserved_component_index(cons_names[i]);
            AMREX_ALWAYS_ASSERT(cons_comp >= 0 && cons_comp < vars_new[lev][Vars::cons].nComp());
            MultiFab::Copy(mf_dst,vars_new[lev][Vars::cons],cons_comp,mf_comp,1,0);
            mf_comp++;
        }
    }

    // Next, check for velocities
    if (containerHasElement(plot_var_names, "x_velocity")) {
        MultiFab::Copy(mf_dst, mf_cc_vel[lev], 0, mf_comp, 1, 0);
        mf_comp += 1;
    }
    if (containerHasElement(plot_var_names, "y_velocity")) {
        MultiFab::Copy(mf_dst, mf_cc_vel[lev], 1, mf_comp, 1, 0);
        mf_comp += 1;
    }
    if (containerHasElement(plot_var_names, "z_velocity")) {
        MultiFab::Copy(mf_dst, mf_cc_vel[lev], 2, mf_comp, 1, 0);
        mf_comp += 1;
    }

    // Create multifabs for HSE and pressure fields used to derive other quantities
    MultiFab  r_hse(base_state[lev], make_alias, BaseState::r0_comp , 1);
    MultiFab  p_hse(base_state[lev], make_alias, BaseState::p0_comp , 1);
    MultiFab th_hse(base_state[lev], make_alias, BaseState::th0_comp, 1);
    MultiFab pi_hse(base_state[lev], make_alias, BaseState::pi0_comp, 1);
    MultiFab qv_hse(base_state[lev], make_alias, BaseState::qv0_comp, 1);

    MultiFab pressure;

    const bool needs_pressure = erf_plotfile::plot3d_needs_pressure(plot_var_names);
    if (solverChoice.compressibility_type[lev] == CompressibilityType::FullyCompressible) {
        if (needs_pressure) {
            // The EB stencils in compute_gradp_xy reach up to three cells to each side
            const bool needs_gradp = (containerHasElement(plot_var_names, "dpdx") || containerHasElement(plot_var_names, "dpdy") ||
                                      containerHasElement(plot_var_names, "dpdz"));
            int ng = (needs_gradp) ? ((solverChoice.terrain_type == TerrainType::EB) ? 3 : 1) : 0;

            // Allocate space for pressure
            pressure.define(ba,dm,1,ng);

            if (ng > 0) {
                // Default to p_hse as a way of filling ghost cells at domain boundaries
                MultiFab::Copy(pressure,p_hse,0,0,1,ng);
            }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& gbx = mfi.growntilebox(IntVect(ng,ng,0));

                const Array4<Real      >& p_arr = pressure.array(mfi);
                const Array4<Real const>& S_arr = vars_new[lev][Vars::cons].const_array(mfi);
                const int qv_comp = mi.qv;

                ParallelFor(gbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    Real qv_for_p = (qv_comp >= 0) ? S_arr(i,j,k,qv_comp)/S_arr(i,j,k,Rho_comp) : 0;
                    const Real rhotheta = S_arr(i,j,k,RhoTheta_comp);
                    p_arr(i, j, k) = getPgivenRTh(rhotheta,qv_for_p);
                });
           } // mfi
           pressure.FillBoundary(geom[lev].periodicity());
        } // compute compressible pressure
    } // FullyCompressible
    else {
        if (needs_pressure) {
            // Copy p_hse into pressure if anelastic or pseudo-incompressible, whose pressure
            // comes from the projection rather than the EOS
            pressure.define(ba,dm,1,0);
            MultiFab::Copy(pressure,p_hse,0,0,1,0);
        }
    }

    // ***************************************************************************************
    // Finally, check for any derived quantities and compute them, inserting
    // them into our output multifab
    // ***************************************************************************************
    auto calculate_derived = [&](const std::string& der_name,
                                 MultiFab& src_mf,
                                 decltype(derived::erf_dernull)& der_function)
    {
        if (containerHasElement(plot_var_names, der_name)) {
            MultiFab dmf(mf_dst, make_alias, mf_comp, 1);
            //
            // NOTE: we must not tile in z here because some of the derived quantities
            //       ("precipitable", "mucape", "helicity", "max_reflectivity") are
            //       whole-column operations and require the full column in each box
            //
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(dmf, TileNoZ()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                auto& dfab = dmf[mfi];
                auto& sfab = src_mf[mfi];
                auto& zfab = (*z_phys_cc[lev])[mfi];
                der_function(bx, dfab, 0, 1, sfab, zfab, Geom(lev), tnew, nullptr, lev);
            }

            mf_comp++;
        }
    }; // end calculate_derived

    // The same for the quantities made from the vorticity, which take the map factors as well
    auto calculate_derived_vort = [&](const std::string& der_name,
                                      MultiFab& src_mf,
                                      decltype(derived::erf_dervortz)& der_function)
    {
        if (containerHasElement(plot_var_names, der_name)) {
            MultiFab dmf(mf_dst, make_alias, mf_comp, 1);
            // As above, no tiling in z ("helicity" is a whole-column operation)
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(dmf, TileNoZ()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                auto& dfab = dmf[mfi];
                auto& sfab = src_mf[mfi];
                auto& zfab = (*z_phys_cc[lev])[mfi];
                der_function(bx, dfab, 0, 1, sfab, zfab, Geom(lev), tnew, nullptr, lev,
                             &(*mapfac[lev][MapFacType::m_x])[mfi],
                             &(*mapfac[lev][MapFacType::m_y])[mfi]);
            }

            mf_comp++;
        }
    }; // end calculate_derived_vort
    // ***************************************************************************************

    // *****************************************************************************************
    // NOTE: All derived variables computed below **MUST MATCH THE ORDER** of "derived_names"
    //       defined in ERF.H
    // *****************************************************************************************

    if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
        if (containerHasElement(plot_var_names, "temp")) {
            MultiFab dmf(mf_dst, make_alias, mf_comp, 1);
            const Real rdOcp = solverChoice.rdOcp;
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(dmf, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.tilebox();
                const auto temp = dmf.array(mfi);
                const auto state = vars_new[lev][Vars::cons].const_array(mfi);
                const auto p0 = p_hse.const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    const Real theta = state(i,j,k,RhoTheta_comp) /
                                       state(i,j,k,Rho_comp);
                    temp(i,j,k,0) = getTgivenPandTh(p0(i,j,k), theta, rdOcp);
                });
            }
            ++mf_comp;
        }
    } else if (mi.has_moisture()) {
        calculate_derived("temp",        vars_new[lev][Vars::cons], derived::erf_dermoisttemp);
    } else {
        calculate_derived("temp",        vars_new[lev][Vars::cons], derived::erf_dertemp);
    }
    calculate_derived("theta",       vars_new[lev][Vars::cons], derived::erf_dertheta);
    calculate_derived("KE",          vars_new[lev][Vars::cons], derived::erf_derKE);
    calculate_derived("scalar",      vars_new[lev][Vars::cons], derived::erf_derscalar);
    calculate_derived("soundspeed",  vars_new[lev][Vars::cons], derived::erf_dersoundspeed);
    if (containerHasElement(plot_var_names, "pert_t")) {
        // CPM stores its thermal increment cell-centered.  Keep the diagnostic
        // available at every plot time: it is zero before the first refresh and
        // outside the perturbation region, and otherwise holds the most recent
        // increment applied at each cell.
        mf_dst.setVal(zero, mf_comp, 1, 0);
        if (solverChoice.pert_type[lev] == PerturbationType::CPM) {
            MultiFab::Copy(mf_dst, turbPert.pb_last[lev], 0, mf_comp, 1, 0);
        }
        ++mf_comp;
    }

    if (containerHasElement(plot_var_names, "reflectivity"))
    {
        // NOTE: this tests the data layout the reflectivity kernel assumes rather
        //       than enumerating moisture models (see ERF_Tagging.cpp)
        if (solverChoice.moisture_indices.has_reflectivity_species()) {
            calculate_derived("reflectivity",      vars_new[lev][Vars::cons], derived::erf_derreflectivity);
        } else {
            mf_dst.setVal(zero, mf_comp, 1, 0);
            mf_comp++;
        }
    }

    if (containerHasElement(plot_var_names, "max_reflectivity"))
    {
        // NOTE: this tests the data layout the reflectivity kernel assumes rather
        //       than enumerating moisture models (see ERF_Tagging.cpp)
        if (solverChoice.moisture_indices.has_reflectivity_species()) {
            calculate_derived("max_reflectivity",  vars_new[lev][Vars::cons], derived::erf_dermaxreflectivity);
        } else {
            mf_dst.setVal(zero, mf_comp, 1, 0);
            mf_comp++;
        }
    }

    // Precipitable water is a column integral of vapor, so it needs a scheme
    // that carries vapor -- which is what has_moisture() tests.
    if (mi.has_moisture()) {
        calculate_derived("precipitable"   ,  vars_new[lev][Vars::cons], derived::erf_derprecipitable);
    }
    calculate_derived("mucape"         ,  vars_new[lev][Vars::cons], derived::erf_dermucape);

    calculate_derived_vort("vorticity_x",    mf_cc_vel[lev], derived::erf_dervortx);
    calculate_derived_vort("vorticity_y",    mf_cc_vel[lev], derived::erf_dervorty);
    calculate_derived_vort("vorticity_z",    mf_cc_vel[lev], derived::erf_dervortz);
    calculate_derived_vort("helicity",       mf_cc_vel[lev], derived::erf_derhelicity);
    calculate_derived_vort("local_helicity", mf_cc_vel[lev], derived::erf_derlocalhelicity);
    calculate_derived_vort("vort_stretching", mf_cc_vel[lev], derived::erf_dervortstretching);
    calculate_derived_vort("lateral_convergence", mf_cc_vel[lev], derived::erf_derlatconv);
    calculate_derived("magvel",         mf_cc_vel[lev], derived::erf_dermagvel);

    if (containerHasElement(plot_var_names, "divU"))
    {
        MultiFab dmf(mf_dst, make_alias, mf_comp, 1);
        Array<MultiFab const*, AMREX_SPACEDIM> u;
        u[0] = &(vars_new[lev][Vars::xvel]);
        u[1] = &(vars_new[lev][Vars::yvel]);
        u[2] = &(vars_new[lev][Vars::zvel]);
        // On a terrain-fitted mesh compute_divergence takes the contravariant vertical
        // velocity Omega in place of w. As in the dycore (and the Omega tagging), it is zero on
        // the bottom face and equal to w on the top face, which validate_flat_top makes flat.
        // NOTE: with MovingFittedMesh the mesh velocity z_t is not subtracted
        MultiFab omega;
        if (SolverChoice::mesh_type == MeshType::VariableDz) {
            const int klo = geom[lev].Domain().smallEnd(2);
            const int khi = geom[lev].Domain().bigEnd(2);
            const auto dxInv = geom[lev].InvCellSizeArray();
            omega.define(vars_new[lev][Vars::zvel].boxArray(), vars_new[lev][Vars::zvel].DistributionMap(), 1, 0);
            for (MFIter mfi(omega, TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& tbz = mfi.tilebox();
                const Array4<      Real>& om_arr = omega.array(mfi);
                const Array4<const Real>& u_arr  = vars_new[lev][Vars::xvel].const_array(mfi);
                const Array4<const Real>& v_arr  = vars_new[lev][Vars::yvel].const_array(mfi);
                const Array4<const Real>& w_arr  = vars_new[lev][Vars::zvel].const_array(mfi);
                const Array4<const Real>& z_nd   = z_phys_nd[lev]->const_array(mfi);
                const Array4<const Real>& mf_u   = mapfac[lev][MapFacType::u_x]->const_array(mfi);
                const Array4<const Real>& mf_v   = mapfac[lev][MapFacType::v_y]->const_array(mfi);
                ParallelFor(tbz, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    om_arr(i,j,k) = (k <= klo  ) ? zero :
                                    (k >= khi+1) ? w_arr(i,j,k) :
                        OmegaFromW(i,j,k,w_arr(i,j,k),u_arr,v_arr,mf_u,mf_v,z_nd,dxInv);
                });
            }
            u[2] = &omega;
        }
        compute_divergence(lev, dmf, u, *mapfac[lev][MapFacType::m_x],
                           *mapfac[lev][MapFacType::m_y], *mapfac[lev][MapFacType::v_x],
                           *mapfac[lev][MapFacType::u_y], *ax[lev], *ay[lev],
                           *detJ_cc[lev], geom[lev]);
        mf_comp += 1;
    }

    if (containerHasElement(plot_var_names, "pres_hse"))
    {
        MultiFab::Copy(mf_dst,p_hse,0,mf_comp,1,0);
        mf_comp += 1;
    }
    if (containerHasElement(plot_var_names, "dens_hse"))
    {
        MultiFab::Copy(mf_dst,r_hse,0,mf_comp,1,0);
        mf_comp += 1;
    }
    if (containerHasElement(plot_var_names, "theta_hse"))
    {
        MultiFab::Copy(mf_dst,th_hse,0,mf_comp,1,0);
        mf_comp += 1;
    }
    if (containerHasElement(plot_var_names, "pi_hse"))
    {
        MultiFab::Copy(mf_dst,pi_hse,0,mf_comp,1,0);
        mf_comp += 1;
    }
    if (containerHasElement(plot_var_names, "qv_hse"))
    {
        MultiFab::Copy(mf_dst,qv_hse,0,mf_comp,1,0);
        mf_comp += 1;
    }

    if (containerHasElement(plot_var_names, "pressure"))
    {
        if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
            MultiFab::Copy(mf_dst, p_hse, 0, mf_comp, 1, 0);
        } else {
            MultiFab::Copy(mf_dst, pressure, 0, mf_comp, 1, 0);
        }

        mf_comp += 1;
    }

    if (containerHasElement(plot_var_names, "pert_pres"))
    {
        if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
            MultiFab::Copy(mf_dst, pp_inc[lev], 0, mf_comp, 1, 0);
        } else {
            MultiFab::Copy(mf_dst, pressure, 0, mf_comp, 1, 0);
            MultiFab::Subtract(mf_dst,p_hse,0,mf_comp,1,IntVect{0});
        }
        mf_comp += 1;
    }

    if (containerHasElement(plot_var_names, "pert_dens"))
    {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real>& derdat  = mf_dst.array(mfi);
            const Array4<Real const>& S_arr = vars_new[lev][Vars::cons].const_array(mfi);
            const Array4<Real const>& r0_arr = r_hse.const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                derdat(i, j, k, mf_comp) = S_arr(i,j,k,Rho_comp) - r0_arr(i,j,k);
            });
        }
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "buoyancy"))
    {
        MultiFab     qt(mf_dst.boxArray(), mf_dst.DistributionMap(), 1, 1);
        MultiFab      b(mf_dst.boxArray(), mf_dst.DistributionMap(), 1, 0);
        MultiFab S_prim(mf_dst.boxArray(), mf_dst.DistributionMap(),
                         vars_new[lev][Vars::cons].nComp()-1, 1);

        qt.setVal(0.);
        int n_qstate_into_total = micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size();
        if (solverChoice.moisture_type != MoistureType::None) {
            make_qt(vars_new[lev][Vars::cons], qt, n_qstate_into_total);
        }
        //
        // NOTE: we must fill one ghost cell of S_prim here because make_buoyancy
        //       reads cell_prim(i,j,k-1) at the lower z face of every box -- with
        //       ng = 0 those ghost cells hold uninitialized data at the bottom of
        //       any box that doesn't touch the bottom of the domain.  (The ghost
        //       cells of vars_new[cons] are valid since we fillpatched above.)
        //
        cons_to_prim(vars_new[lev][Vars::cons], S_prim, 1);

        b.setVal(0.); // Need to initialize to zero because buoyancy not defined on faces at top and bottom of domain
        make_buoyancy(lev, vars_new[lev], S_prim, qt, b, geom[lev], solverChoice, base_state[lev], n_qstate_into_total,
                      get_eb(lev), solverChoice.compressibility_type[lev] == CompressibilityType::Anelastic);
        MultiFab::Copy(mf_dst, b, 0, mf_comp, 1, 0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "eq_pot_temp"))
    {
        // Total water mixing ratio r_t (all moisture species, not just qv + qc)
        MultiFab qt(mf_dst.boxArray(), mf_dst.DistributionMap(), 1, 0);
        qt.setVal(0.);
        int n_qstate_into_total = micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size();
        if (solverChoice.moisture_type != MoistureType::None) {
            make_qt(vars_new[lev][Vars::cons], qt, n_qstate_into_total);
        }

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real>& derdat  = mf_dst.array(mfi);
            const Array4<Real const>& S_arr = vars_new[lev][Vars::cons].const_array(mfi);
            const Array4<Real const>& p_arr = pressure.const_array(mfi);
            const Array4<Real const>& qt_arr = qt.const_array(mfi);
            const int qv_comp = mi.qv;
            const bool anelastic = solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible;
            const Real rdOcp = solverChoice.rdOcp;
            const SatMethod sat_method = SolverChoice::saturation_method;
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                Real qv = (qv_comp >= 0) ? S_arr(i,j,k,qv_comp)/S_arr(i,j,k,Rho_comp) : zero;
                Real T = anelastic ?
                    getTgivenPandTh(p_arr(i,j,k), S_arr(i,j,k,RhoTheta_comp) /
                                    S_arr(i,j,k,Rho_comp), rdOcp) :
                    getTgivenRandRTh(S_arr(i,j,k,Rho_comp), S_arr(i,j,k,RhoTheta_comp), qv);
                Real fac = Cp_d + Cp_l*qt_arr(i,j,k);
                // Dry-air partial pressure uses the actual vapor pressure, not e_sat
                Real pv = p_arr(i,j,k) * qv / (RdoRv + qv);
                // Relative-humidity factor H^(-r_v R_v / fac) of Emanuel (1994, eq. 4.5.11);
                // H is capped at 1 (supersaturation) and floored so dry air gives exactly 1
                Real e_sat = Real(100.0) * erf_esatw(T, sat_method);
                Real H = amrex::max(Real(1.e-10), amrex::min(Real(1.0), pv / e_sat));

                derdat(i, j, k, mf_comp) = T*std::pow((p_arr(i,j,k) - pv)/p_0, -R_d/fac)
                                            *std::exp(-(qv*R_v/fac)*std::log(H))
                                            *std::exp(L_v*qv/(fac*T)) ;
            });
        }
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "VPD"))
    {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real>& derdat  = mf_dst.array(mfi);
            const Array4<Real const>& S_arr = vars_new[lev][Vars::cons].const_array(mfi);
            const Array4<Real const>& p_arr = pressure.const_array(mfi);
            const int qv_comp = mi.qv;
            const bool anelastic = solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible;
            const Real rdOcp = solverChoice.rdOcp;
            const SatMethod sat_method = SolverChoice::saturation_method;
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                const Real qv       = (qv_comp >= 0) ? S_arr(i,j,k,qv_comp)/S_arr(i,j,k,Rho_comp) : zero;

                const Real T        = anelastic ?
                    getTgivenPandTh(p_arr(i,j,k), S_arr(i,j,k,RhoTheta_comp) /
                                    S_arr(i,j,k,Rho_comp), rdOcp) :
                    getTgivenRandRTh(S_arr(i,j,k,Rho_comp), S_arr(i,j,k,RhoTheta_comp), qv);
                const Real e_sat = Real(100.0) * erf_esatw(T, sat_method);

                const Real P     = p_arr(i,j,k);
                const Real e_act = P * qv / (RdoRv + qv);

                derdat(i,j,k,mf_comp) = std::max(amrex::Real(0), e_sat - e_act) * Real(0.001);
            });
        }
        mf_comp ++;
    }

#ifdef ERF_USE_WINDFARM
    if ( containerHasElement(plot_var_names, "num_turb") and
         (solverChoice.windfarm_type == WindFarmType::Fitch or solverChoice.windfarm_type == WindFarmType::EWP or
          solverChoice.windfarm_type == WindFarmType::SimpleAD or solverChoice.windfarm_type == WindFarmType::GeneralAD) )
    {
        MultiFab::Copy(mf_dst,Nturb[lev],0,mf_comp,1,0);
        mf_comp ++;
    }

    if ( containerHasElement(plot_var_names, "SMark0") and
         (solverChoice.windfarm_type == WindFarmType::Fitch or solverChoice.windfarm_type == WindFarmType::EWP or
          solverChoice.windfarm_type == WindFarmType::SimpleAD or solverChoice.windfarm_type == WindFarmType::GeneralAD) )
    {
        MultiFab::Copy(mf_dst,SMark[lev],0,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "SMark1") and
       (solverChoice.windfarm_type == WindFarmType::SimpleAD or solverChoice.windfarm_type == WindFarmType::GeneralAD))
    {
        MultiFab::Copy(mf_dst,SMark[lev],1,mf_comp,1,0);
        mf_comp ++;
    }
#endif

    // **********************************************************************************************
    // Allocate space if we are computing any pressure gradients
    // **********************************************************************************************

    Vector<MultiFab> gradp_temp;  gradp_temp.resize(AMREX_SPACEDIM);
    if (containerHasElement(plot_var_names, "dpdx")       ||
        containerHasElement(plot_var_names, "dpdy")       ||
        containerHasElement(plot_var_names, "dpdz")       ||
        containerHasElement(plot_var_names, "pres_hse_x") ||
        containerHasElement(plot_var_names, "pres_hse_y"))
    {
        gradp_temp[GpVars::gpx].define(convert(ba, IntVect(1,0,0)), dm, 1, 1); gradp_temp[GpVars::gpx].setVal(0.);
        gradp_temp[GpVars::gpy].define(convert(ba, IntVect(0,1,0)), dm, 1, 1); gradp_temp[GpVars::gpy].setVal(0.);
        gradp_temp[GpVars::gpz].define(convert(ba, IntVect(0,0,1)), dm, 1, 1); gradp_temp[GpVars::gpz].setVal(0.);
    }

    // **********************************************************************************************
    // These are based on computing gradient of full pressure
    // **********************************************************************************************

    if (solverChoice.compressibility_type[lev] == CompressibilityType::FullyCompressible) {
        if ( (containerHasElement(plot_var_names, "dpdx")) ||
             (containerHasElement(plot_var_names, "dpdy")) ||
             (containerHasElement(plot_var_names, "dpdz")) ) {
            compute_gradp(lev, pressure, geom[lev], *z_phys_cc[lev].get(), mapfac[lev],
                          get_eb(lev), gradp_temp, solverChoice);
        }
    }

    if (containerHasElement(plot_var_names, "dpdx"))
    {
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real      >&   derdat  = mf_dst.array(mfi);
            const Array4<Real const>&   gpx_arr = (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) ?
                  gradp[lev][GpVars::gpx].array(mfi) : gradp_temp[GpVars::gpx].array(mfi);
            // NOTE: gradp already carries the map factor, so we only average here
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                derdat(i ,j ,k, mf_comp) = myhalf * (gpx_arr(i+1,j,k) + gpx_arr(i,j,k));
            });
        }
        mf_comp ++;
    } // dpdx
    if (containerHasElement(plot_var_names, "dpdy"))
    {
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real      >&   derdat  = mf_dst.array(mfi);
            const Array4<Real const>&   gpy_arr = (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) ?
                  gradp[lev][GpVars::gpy].array(mfi) : gradp_temp[GpVars::gpy].array(mfi);
            // NOTE: gradp already carries the map factor, so we only average here
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                derdat(i ,j ,k, mf_comp) = myhalf * (gpy_arr(i,j+1,k) + gpy_arr(i,j,k));
            });
        }
        mf_comp ++;
    } // dpdy
    if (containerHasElement(plot_var_names, "dpdz"))
    {
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real      >&  derdat  = mf_dst.array(mfi);
            const Array4<Real const>&  gpz_arr = (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) ?
                  gradp[lev][GpVars::gpz].array(mfi) : gradp_temp[GpVars::gpz].array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                derdat(i ,j ,k, mf_comp) = myhalf * (gpz_arr(i,j,k+1) + gpz_arr(i,j,k));
            });
        }
        mf_comp ++;
    } // dpdz

    // **********************************************************************************************
    // These are based on computing gradient of basestate pressure
    // **********************************************************************************************

    if ( (containerHasElement(plot_var_names, "pres_hse_x")) ||
         (containerHasElement(plot_var_names, "pres_hse_y")) ) {
        compute_gradp(lev, p_hse, geom[lev], *z_phys_cc[lev].get(), mapfac[lev],
                      get_eb(lev), gradp_temp, solverChoice);
    }

    if (containerHasElement(plot_var_names, "pres_hse_x"))
    {
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real      >&  derdat  = mf_dst.array(mfi);
            const Array4<Real const>&  gpx_arr = gradp_temp[0].array(mfi);
            // NOTE: gradp already carries the map factor, so we only average here
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                derdat(i ,j ,k, mf_comp) = myhalf * (gpx_arr(i+1,j,k) + gpx_arr(i,j,k));
            });
        }
        mf_comp += 1;
    } // pres_hse_x

    if (containerHasElement(plot_var_names, "pres_hse_y"))
    {
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real      >&  derdat  = mf_dst.array(mfi);
            const Array4<Real const>&  gpy_arr = gradp_temp[1].array(mfi);
            // NOTE: gradp already carries the map factor, so we only average here
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                derdat(i ,j ,k, mf_comp) = myhalf * (gpy_arr(i,j+1,k) + gpy_arr(i,j,k));
            });
        }
        mf_comp += 1;
    } // pres_hse_y

    // **********************************************************************************************
    // Metric terms
    // **********************************************************************************************

    if (SolverChoice::mesh_type != MeshType::ConstantDz) {
        if (containerHasElement(plot_var_names, "z_phys"))
        {
            MultiFab::Copy(mf_dst,*z_phys_cc[lev],0,mf_comp,1,0);
            mf_comp ++;
        }

        if (containerHasElement(plot_var_names, "detJ"))
        {
            MultiFab::Copy(mf_dst,*detJ_cc[lev],0,mf_comp,1,0);
            mf_comp ++;
        }

        //
        // Cell-centered averages of the terrain metric terms h_xi, h_eta and h_zeta
        //
        for (int imet(0); imet < 3; ++imet)
        {
            const std::string met_name = (imet == 0) ? "h_xi" : ((imet == 1) ? "h_eta" : "h_zeta");

            if (containerHasElement(plot_var_names, met_name))
            {
                const GpuArray<Real, AMREX_SPACEDIM> dxInv = geom[lev].InvCellSizeArray();
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    const Array4<Real      >& derdat = mf_dst.array(mfi);
                    const Array4<Real const>& z_nd   = z_phys_nd[lev]->const_array(mfi);
                    if (imet == 0) {
                        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                            derdat(i,j,k,mf_comp) = Compute_h_xi_AtCellCenter  (i,j,k,dxInv,z_nd);
                        });
                    } else if (imet == 1) {
                        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                            derdat(i,j,k,mf_comp) = Compute_h_eta_AtCellCenter (i,j,k,dxInv,z_nd);
                        });
                    } else {
                        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                            derdat(i,j,k,mf_comp) = Compute_h_zeta_AtCellCenter(i,j,k,dxInv,z_nd);
                        });
                    }
                }
                mf_comp ++;
            }
        } // h_xi, h_eta, h_zeta
    } // use_terrain

    if (containerHasElement(plot_var_names, "mapfac")) {
        amrex::Print() << "You are plotting a 3D version of mapfac; we suggest using the 2D plotfile instead" << std::endl;
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real>& derdat = mf_dst.array(mfi);
            const Array4<Real>& mf_m   = mapfac[lev][MapFacType::m_x]->array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
               derdat(i ,j ,k, mf_comp) = mf_m(i,j,0);
            });
        }
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "lat_m")) {
        amrex::Print() << "You are plotting a 3D version of lat_m; we suggest using the 2D plotfile instead" << std::endl;
        if (lat_m[lev]) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                const Array4<Real>& derdat = mf_dst.array(mfi);
                const Array4<Real>& data   = lat_m[lev]->array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                   derdat(i, j, k, mf_comp) = data(i,j,0);
                });
            }
        } else {
            mf_dst.setVal(0.0,mf_comp,1,0);
        }
        mf_comp++;
    } // lat_m

    if (containerHasElement(plot_var_names, "lon_m")) {
        amrex::Print() << "You are plotting a 3D version of lon_m; we suggest using the 2D plotfile instead" << std::endl;
        if (lon_m[lev]) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                const Array4<Real>& derdat = mf_dst.array(mfi);
                const Array4<Real>& data   = lon_m[lev]->array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                   derdat(i, j, k, mf_comp) = data(i,j,0);
                });
            }
        } else {
            mf_dst.setVal(0.0,mf_comp,1,0);
        }
        mf_comp++;
    } // lon_m

    if (solverChoice.time_avg_vel) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            vel_t_avg[lev] != nullptr,
            "time-average plot variables require vel_t_avg storage on every AMR level");
        const Real norm = static_cast<Real>(t_avg_cnt[lev]);
        auto copy_time_average = [&](const int source_comp) {
            if (norm > Real(0.0)) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    const Array4<Real>& derdat = mf_dst.array(mfi);
                    const Array4<Real>& data   = vel_t_avg[lev]->array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                    {
                        derdat(i ,j ,k, mf_comp) = data(i,j,k,source_comp) / norm;
                    });
                }
            } else {
                // A plot requested before the first accumulation is defined as zero.
                mf_dst.setVal(Real(0.0), mf_comp, 1, 0);
            }
            ++mf_comp;
        };

        if (containerHasElement(plot_var_names, "u_t_avg")) copy_time_average(0);
        if (containerHasElement(plot_var_names, "v_t_avg")) copy_time_average(1);
        if (containerHasElement(plot_var_names, "w_t_avg")) copy_time_average(2);
        if (containerHasElement(plot_var_names, "umag_t_avg")) copy_time_average(3);
    }

    if (solverChoice.compute_mean_vars) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            interval_means[lev] != nullptr,
            "interval-mean plot variables require storage on every AMR level");

        const Real norm = static_cast<Real>(t_mean_cnt[lev]);
        const Real inv_norm = norm > Real(0.0) ? Real(1.0) / norm : Real(0.0);

        auto copy_interval_mean = [&](const int source_comp) {
            const int dest_comp = mf_comp++;
            if (norm <= Real(0.0)) {
                mf_dst.setVal(Real(0.0), dest_comp, 1, 0);
                return;
            }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(mf_dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.tilebox();
                const Array4<Real>& out = mf_dst.array(mfi);
                const Array4<const Real>& moments = interval_means[lev]->const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    out(i,j,k,dest_comp) = moments(i,j,k,source_comp) * inv_norm;
                });
            }
        };

        static constexpr const char* mean_names[] = {
            "u_mean", "v_mean", "w_mean", "theta_mean",
            "uu_mean", "vv_mean", "ww_mean", "uw_mean", "vw_mean", "wtheta_mean"
        };
        for (int source_comp = 0; source_comp < 10; ++source_comp) {
            if (containerHasElement(plot_var_names, mean_names[source_comp])) {
                copy_interval_mean(source_comp);
            }
        }

        auto copy_fluctuation = [&](const int product_comp,
                                    const int first_comp,
                                    const int second_comp) {
            const int dest_comp = mf_comp++;
            if (norm <= Real(0.0)) {
                mf_dst.setVal(Real(0.0), dest_comp, 1, 0);
                return;
            }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(mf_dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.tilebox();
                const Array4<Real>& out = mf_dst.array(mfi);
                const Array4<const Real>& moments = interval_means[lev]->const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    const Real product_mean = moments(i,j,k,product_comp) * inv_norm;
                    const Real first_mean = moments(i,j,k,first_comp) * inv_norm;
                    const Real second_mean = moments(i,j,k,second_comp) * inv_norm;
                    out(i,j,k,dest_comp) = product_mean - first_mean * second_mean;
                });
            }
        };

        if (containerHasElement(plot_var_names, "uu_fluct")) copy_fluctuation(4, 0, 0);
        if (containerHasElement(plot_var_names, "vv_fluct")) copy_fluctuation(5, 1, 1);
        if (containerHasElement(plot_var_names, "ww_fluct")) copy_fluctuation(6, 2, 2);
        if (containerHasElement(plot_var_names, "uw_fluct")) copy_fluctuation(7, 0, 2);
        if (containerHasElement(plot_var_names, "vw_fluct")) copy_fluctuation(8, 1, 2);
        if (containerHasElement(plot_var_names, "wtheta_fluct")) copy_fluctuation(9, 2, 3);

        if (containerHasElement(plot_var_names, "tke_resolved")) {
            const int dest_comp = mf_comp++;
            if (norm <= Real(0.0)) {
                mf_dst.setVal(Real(0.0), dest_comp, 1, 0);
            } else {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(mf_dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.tilebox();
                    const Array4<Real>& out = mf_dst.array(mfi);
                    const Array4<const Real>& moments = interval_means[lev]->const_array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        const Real u_mean = moments(i,j,k,0) * inv_norm;
                        const Real v_mean = moments(i,j,k,1) * inv_norm;
                        const Real w_mean = moments(i,j,k,2) * inv_norm;
                        const Real uu_fluct = moments(i,j,k,4) * inv_norm - u_mean * u_mean;
                        const Real vv_fluct = moments(i,j,k,5) * inv_norm - v_mean * v_mean;
                        const Real ww_fluct = moments(i,j,k,6) * inv_norm - w_mean * w_mean;
                        out(i,j,k,dest_comp) = Real(0.5) * (uu_fluct + vv_fluct + ww_fluct);
                    });
                }
            }
        }
    }

    const MultiFab* eta_src = nullptr;
    const bool have_native_shoc_diagnostics =
        solverChoice.turbChoice[lev].uses_native_shoc() &&
        native_shoc_driver[lev] &&
        native_shoc_driver[lev]->has_native_diagnostics();
    if (solverChoice.turbChoice[lev].use_kturb) {
        if (have_native_shoc_diagnostics) {
            eta_src = &native_shoc_driver[lev]->native_diagnostics();
        } else
        {
            eta_src = eddyDiffs_lev[lev].get();
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            eta_src != nullptr,
            "eddy-diffusivity plot variables require an eddy diagnostic source");
    }

    const MultiFab* mynn_nut_src =
        (solverChoice.turbChoice[lev].pbl_type == PBLType::MYNNEDMF &&
         solverChoice.turbChoice[lev].mynnedmf_tendencies &&
         mynnedmf_state[lev] && mynnedmf_state[lev]->initialized())
        ? &mynnedmf_state[lev]->vertical_exchange() : nullptr;

    if (containerHasElement(plot_var_names, "nut")) {
        MultiFab dmf(mf_dst, make_alias, mf_comp, 1);
        MultiFab cmf(vars_new[lev][Vars::cons], make_alias, 0, 1); // to provide rho only
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dmf, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            auto       prim = dmf[mfi].array();
            auto const cons = cmf[mfi].const_array();
            auto const diff = (eta_src) ? eta_src->const_array(mfi) :
                                          Array4<const Real>{};
            // MYNN-EDMF with tendency coupling: its own rho K_m (see mynn_vert_eddy below)
            const bool mynn_kv = mynn_nut_src != nullptr;
            auto const mynn = mynn_kv ? mynn_nut_src->const_array(mfi) : Array4<const Real>{};
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                const Real rho = cons(i, j, k, Rho_comp);
                const Real Kmv = mynn_kv ? mynn(i, j, k, 0) : diff(i, j, k, EddyDiff::Mom_v);
                prim(i,j,k) = Kmv / rho;
            });
        }

        mf_comp++;
    }

    const MultiFab* shoc_or_host_eddy = have_native_shoc_diagnostics
        ? &native_shoc_driver[lev]->native_diagnostics()
        : eddyDiffs_lev[lev].get();

    // MYNN-EDMF with tendency coupling leaves the host's vertical eddy diffusivities zero;
    // its own (rho K_m, rho K_h) are plotted instead
    MultiFab* mynn_vert_eddy = nullptr;
    if (solverChoice.turbChoice[lev].pbl_type == PBLType::MYNNEDMF &&
        solverChoice.turbChoice[lev].mynnedmf_tendencies &&
        mynnedmf_state[lev] && mynnedmf_state[lev]->initialized()) {
        mynn_vert_eddy = &mynnedmf_state[lev]->vertical_exchange();
    }

    if (containerHasElement(plot_var_names, "Kmv") ||
        containerHasElement(plot_var_names, "Kmh") ||
        containerHasElement(plot_var_names, "Khv") ||
        containerHasElement(plot_var_names, "Khh") ||
        containerHasElement(plot_var_names, "Lturb")) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            shoc_or_host_eddy != nullptr,
            "eddy diagnostic plot variables require an eddy diagnostic source");
        if (containerHasElement(plot_var_names, "Kmh") ||
            containerHasElement(plot_var_names, "Khh")) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                eddyDiffs_lev[lev] != nullptr,
                "horizontal eddy diagnostic plot variables require eddyDiffs storage");
        }
        if (!have_native_shoc_diagnostics) {
            AMREX_ALWAYS_ASSERT(eddyDiffs_lev[lev] != nullptr);
        }
    }

    if (containerHasElement(plot_var_names, "Kmv")) {
        if (mynn_vert_eddy) {
            MultiFab::Copy(mf_dst,*mynn_vert_eddy,0,mf_comp,1,0);
        } else {
            MultiFab::Copy(mf_dst,*shoc_or_host_eddy,EddyDiff::Mom_v,mf_comp,1,0);
        }
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "Kmh")) {
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::Mom_h,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "Khv")) {
        if (mynn_vert_eddy) {
            MultiFab::Copy(mf_dst,*mynn_vert_eddy,1,mf_comp,1,0);
        } else {
            MultiFab::Copy(mf_dst,*shoc_or_host_eddy,EddyDiff::Theta_v,mf_comp,1,0);
        }
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "Khh")) {
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::Theta_h,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "Lturb")) {
        MultiFab::Copy(mf_dst,*shoc_or_host_eddy,EddyDiff::Turb_lengthscale,mf_comp,1,0);
        mf_comp ++;
    }
    // k-eqn RANS diagnostics (zero unless the closure is running)
    if (containerHasElement(plot_var_names, "Rt")) {
        AMREX_ALWAYS_ASSERT(eddyDiffs_lev[lev] != nullptr);
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::RANS_Rt,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "cmu")) {
        AMREX_ALWAYS_ASSERT(eddyDiffs_lev[lev] != nullptr);
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::RANS_cmu,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "cmu_prime")) {
        AMREX_ALWAYS_ASSERT(eddyDiffs_lev[lev] != nullptr);
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::RANS_cmu_prime,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "cap_ratio")) {
        AMREX_ALWAYS_ASSERT(eddyDiffs_lev[lev] != nullptr);
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::RANS_cap_ratio,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "lt_N2")) {
        AMREX_ALWAYS_ASSERT(eddyDiffs_lev[lev] != nullptr);
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::RANS_N2,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "lt_shear")) {
        AMREX_ALWAYS_ASSERT(eddyDiffs_lev[lev] != nullptr);
        MultiFab::Copy(mf_dst,*eddyDiffs_lev[lev],EddyDiff::RANS_shear,mf_comp,1,0);
        mf_comp ++;
    }
    auto copy_native_shoc_diagnostic = [&](const MultiFab* src) {
        if (src != nullptr) {
            MultiFab::Copy(mf_dst, *src, 0, mf_comp, 1, 0);
        } else {
            mf_dst.setVal(-999, mf_comp, 1, 0);
        }
        mf_comp ++;
    };
    // The boundary layer height in meters AGL.  Native SHOC carries its own
    // column-filled diagnostic; every other scheme gets it from the surface
    // layer, which diagnoses it whenever erf.most.pblh_calc is set (MYNN25
    // computes it directly, MRF/YSU write theirs back via set_pblh).
    // That field is two-dimensional, so broadcast it down each column.
    if (containerHasElement(plot_var_names, "pblh")) {
        const auto& surf_lay_zlo = m_SurfaceLayer[Orientation(Direction::z, Orientation::low)];
        const bool have_mynn_pblh = mynnedmf_state[lev] && mynnedmf_state[lev]->initialized();
        if (have_native_shoc_diagnostics) {
            copy_native_shoc_diagnostic(&native_shoc_driver[lev]->pblh_diagnostics());
        } else if (have_mynn_pblh || (surf_lay_zlo && surf_lay_zlo->computes_pblh())) {
            // MYNN-EDMF's own hybrid theta_v / TKE height when it runs
            const MultiFab* pblh_mf = have_mynn_pblh ? &mynnedmf_state[lev]->columns()
                                                     : surf_lay_zlo->get_pblh(lev);
            const int dcomp = mf_comp;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(mf_dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.tilebox();
                auto       dst = mf_dst.array(mfi);
                auto const src = pblh_mf->const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    dst(i,j,k,dcomp) = src(i,j,0);
                });
            }
            mf_comp ++;
        } else {
            // No PBL height is being diagnosed; keep the -999 sentinel so the
            // field is not mistaken for a real value.
            copy_native_shoc_diagnostic(nullptr);
        }
    }
    if (containerHasElement(plot_var_names, "shoc_cldfrac")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->shoc_cldfrac_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "shoc_ql")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->shoc_ql_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "shoc_ql2")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->shoc_ql2_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "shoc_cond")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->shoc_cond_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "wqls_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->wqls_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "wthv_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->wthv_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "w_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->w_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "thl_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->thl_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "qw_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->qw_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "qwthl_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->qwthl_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "wthl_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->wthl_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "wqw_sec")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->wqw_sec_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "w3")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->w3_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "brunt")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->brunt_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "isotropy")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->isotropy_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "shear_prod")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->shear_prod_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "buoy_prod")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->buoy_prod_diagnostics()
                                    : nullptr);
    }
    if (containerHasElement(plot_var_names, "diss_tke")) {
        copy_native_shoc_diagnostic(have_native_shoc_diagnostics
                                    ? &native_shoc_driver[lev]->diss_tke_diagnostics()
                                    : nullptr);
    }

    // MYNN-EDMF: the subgrid clouds it carries, and (erf.mynnedmf.diagnostics) the plume
    // area, velocity, total water, theta_l and condensate and the column solve's face
    // fluxes; -999 where unavailable
    {
        mynnedmf::MYNNEDMFState* mynn = (mynnedmf_state[lev] && mynnedmf_state[lev]->initialized())
                                      ? mynnedmf_state[lev].get() : nullptr;
        MultiFab* mynn_diag = mynn ? mynn->diagnostics() : nullptr;
        auto copy_mynn = [&](const MultiFab* src, int scomp) {
            if (src) {
                MultiFab::Copy(mf_dst, *src, scomp, mf_comp, 1, 0);
            } else {
                mf_dst.setVal(-999, mf_comp, 1, 0);
            }
            mf_comp ++;
        };
        // A per-column value broadcast down the column
        auto copy_mynn_column = [&](int scomp) {
            if (!mynn) { mf_dst.setVal(-999, mf_comp, 1, 0); mf_comp ++; return; }
            const MultiFab& cols = mynn->columns();
            const int dcomp = mf_comp;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(mf_dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.tilebox();
                auto       dst = mf_dst.array(mfi);
                auto const src = cols.const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    dst(i,j,k,dcomp) = src(i,j,0,scomp);
                });
            }
            mf_comp ++;
        };
        using mynnedmf::StateComp;
        using mynnedmf::DiagComp;
        using mynnedmf::ColumnComp;
        const MultiFab* mynn_st = mynn ? &mynn->state() : nullptr;
        if (containerHasElement(plot_var_names, "mynn_cldfrac"))  { copy_mynn(mynn_st, StateComp::cldfra_bl); }
        if (containerHasElement(plot_var_names, "mynn_qc_bl"))    { copy_mynn(mynn_st, StateComp::qc_bl); }
        if (containerHasElement(plot_var_names, "mynn_qi_bl"))    { copy_mynn(mynn_st, StateComp::qi_bl); }
        if (containerHasElement(plot_var_names, "mynn_edmf_a"))   { copy_mynn(mynn_diag, DiagComp::edmf_a); }
        if (containerHasElement(plot_var_names, "mynn_edmf_w"))   { copy_mynn(mynn_diag, DiagComp::edmf_w); }
        if (containerHasElement(plot_var_names, "mynn_edmf_qt"))  { copy_mynn(mynn_diag, DiagComp::edmf_qt); }
        if (containerHasElement(plot_var_names, "mynn_edmf_thl")) { copy_mynn(mynn_diag, DiagComp::edmf_thl); }
        if (containerHasElement(plot_var_names, "mynn_edmf_qc"))  { copy_mynn(mynn_diag, DiagComp::edmf_qc); }
        // The column solve's fluxes on the bottom face of each cell (tendency coupling)
        if (containerHasElement(plot_var_names, "mynn_uw"))       { copy_mynn(mynn_diag, DiagComp::uw); }
        if (containerHasElement(plot_var_names, "mynn_vw"))       { copy_mynn(mynn_diag, DiagComp::vw); }
        if (containerHasElement(plot_var_names, "mynn_wthl"))     { copy_mynn(mynn_diag, DiagComp::wthl); }
        if (containerHasElement(plot_var_names, "mynn_wqv"))      { copy_mynn(mynn_diag, DiagComp::wqv); }
        if (containerHasElement(plot_var_names, "mynn_ztop"))     { copy_mynn_column(ColumnComp::ztop); }
        if (containerHasElement(plot_var_names, "mynn_maxmf"))    { copy_mynn_column(ColumnComp::maxmf); }
    }
    if (containerHasElement(plot_var_names, "walldist")) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            walldist[lev] != nullptr,
            "walldist plot variable requires wall-distance storage");
        MultiFab::Copy(mf_dst,*walldist[lev],0,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "diss")) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            SFS_diss_lev[lev] != nullptr,
            "diss plot variable requires dissipation storage");
        MultiFab::Copy(mf_dst,*SFS_diss_lev[lev],0,mf_comp,1,0);
        mf_comp ++;
    }

    // ***************************************************************************************
    // Moisture variables.
    //
    // Which of these exist -- and where each one's data lives -- comes entirely from
    // solverChoice.moisture_indices (see the MoistureComponentIndices class comment).
    // Nothing below tests moisture_type, and nothing below is gated on the allocated
    // state width, so a component that a scheme allocates but never integrates is
    // never published as data.
    //
    // NOTE: the order here **MUST MATCH** the moisture entries of "derived_names" in
    //       ERF.H, which is what supplies the plotfile header names.  When the two
    //       disagree, every name is paired with another field's data.
    // ***************************************************************************************
    if (mi.has_moisture()) {

        // Moist density: dry density plus vapor and the suspended condensate
        if (containerHasElement(plot_var_names, "moist_density"))
        {
            const auto list = mi.nonprecipitating_comps();
            assert_comps_in_state("moist_density", list);
            MultiFab::Copy(mf_dst, vars_new[lev][Vars::cons], Rho_comp, mf_comp, 1, 0);
            for (int n = 0; n < list.size; ++n) {
                MultiFab::Add(mf_dst, vars_new[lev][Vars::cons], list.comp[n], mf_comp, 1, 0);
            }
            mf_comp += 1;
        }

        // Mass mixing ratios of the individual species
        //--------------------------------------------------------------------------
        copy_moist_species("qv");
        copy_moist_species("qc");
        copy_moist_species("qi");
        copy_moist_species("qrain");
        copy_moist_species("qsnow");
        copy_moist_species("qgraup");

        // Total water: every mass species the scheme carries
        //--------------------------------------------------------------------------
        if (containerHasElement(plot_var_names, "qt"))
        {
            const auto list = mi.total_water_comps();
            assert_comps_in_state("qt", list);
            copy_moist_sum(list);
        }

        // Non-precipitating water: vapor plus the suspended condensate
        //--------------------------------------------------------------------------
        if (containerHasElement(plot_var_names, "qn"))
        {
            const auto list = mi.nonprecipitating_comps();
            assert_comps_in_state("qn", list);
            copy_moist_sum(list);
        }

        // Precipitating water: the falling species
        //--------------------------------------------------------------------------
        if (containerHasElement(plot_var_names, "qp"))
        {
            const auto list = mi.precipitating_comps();
            assert_comps_in_state("qp", list);
            copy_moist_sum(list);
        }

        if (containerHasElement(plot_var_names, "qsat"))
        {
            const bool anelastic = solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible;
            const Real rdOcp = solverChoice.rdOcp;
            const int qv_comp = mi.qv;
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                const Array4<Real>& derdat  = mf_dst.array(mfi);
                const Array4<Real const>& p_arr = pressure.array(mfi);
                const Array4<Real const>& S_arr = vars_new[lev][Vars::cons].const_array(mfi);
                const SatMethod sat_method = SolverChoice::saturation_method;
                ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    Real qv = S_arr(i,j,k,qv_comp) / S_arr(i,j,k,Rho_comp);
                    Real T  = anelastic ?
                        getTgivenPandTh(p_arr(i,j,k), S_arr(i,j,k,RhoTheta_comp) /
                                        S_arr(i,j,k,Rho_comp), rdOcp) :
                        getTgivenRandRTh(S_arr(i,j,k,Rho_comp), S_arr(i,j,k,RhoTheta_comp), qv);
                    Real p  = p_arr(i,j,k) * Real(0.01);
                    erf_qsatw(T, p, derdat(i,j,k,mf_comp), sat_method);
                });
            }
            mf_comp ++;
        }

        // Number concentrations
        //--------------------------------------------------------------------------
        // Note that nn, the CCN / total aerosol reservoir, may share a conserved
        // component with the cloud ice number of another scheme; the index map keeps
        // the two apart, so nothing here needs to know which scheme is running.
        copy_moist_species("nc");
        copy_moist_species("ni");
        copy_moist_species("nr");
        copy_moist_species("ns");
        copy_moist_species("ng");
        copy_moist_species("nn");

        // Surface accumulations, from the scheme's qmoist arrays
        //--------------------------------------------------------------------------
        copy_moist_diagnostic("rain_accum");
        copy_moist_diagnostic("snow_accum");
        copy_moist_diagnostic("graupel_accum");
        copy_moist_diagnostic("precip_accum");

        // Relative humidity.  A scheme either publishes it in a qmoist array or, as
        // SatAdj does, publishes no qmoist arrays at all and leaves it to be
        // recovered here from the conserved state.
        if (mi.rel_hum == MoistureComponentIndices::computed_from_state)
        {
            if (containerHasElement(plot_var_names, "rel_humidity"))
            {
                const Real rdOcp = solverChoice.rdOcp;
                const bool anelastic = solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible;
                const int qv_comp = mi.qv;
                for (MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.tilebox();
                    const auto derdat = mf_dst.array(mfi);
                    const auto state = vars_new[lev][Vars::cons].const_array(mfi);
                    const auto p0 = p_hse.const_array(mfi);
                    const auto pfield = pressure.const_array(mfi);
                    const SatMethod sat_method = SolverChoice::saturation_method;
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        const Real rho = state(i,j,k,Rho_comp);
                        const Real qv = state(i,j,k,qv_comp) / rho;
                        const Real theta = state(i,j,k,RhoTheta_comp) / rho;
                        const Real p = anelastic ? p0(i,j,k) : pfield(i,j,k);
                        const Real T = anelastic ?
                            getTgivenPandTh(p0(i,j,k), theta, rdOcp) :
                            getTgivenRandRTh(rho, state(i,j,k,RhoTheta_comp), qv);
                        const Real vapor_pressure = p * qv / (RdoRv + qv);
                        derdat(i,j,k,mf_comp) = vapor_pressure /
                            (Real(100.0) * erf_esatw(T, sat_method));
                    });
                }
                ++mf_comp;
            }
        } else {
            copy_moist_diagnostic("rel_humidity");
        }

        copy_moist_diagnostic("condensation_rate");

    } // if has_moisture

    if (containerHasElement(plot_var_names, "terrain_IB_mask"))
    {
        MultiFab* terrain_blank = terrain_blanking[lev].get();
        MultiFab::Copy(mf_dst,*terrain_blank,0,mf_comp,1,0);
        mf_comp ++;
    }

    // Immersed-boundary surface energy balance: faces per cell and their mean skin temperature
    if (containerHasElement(plot_var_names, "ibseb_nfaces") ||
        containerHasElement(plot_var_names, "ibseb_tskin"))
    {
        MultiFab nfaces(grids[lev], dmap[lev], 1, 0);
        MultiFab tskin (grids[lev], dmap[lev], 1, 0);
        if (ibseb_params.enable && lev < static_cast<int>(m_ibseb.size()) && m_ibseb[lev]) {
            m_ibseb[lev]->scatter_diagnostics(nfaces, tskin);
        } else {
            nfaces.setVal(0.0);
            tskin.setVal(0.0);
        }
        if (containerHasElement(plot_var_names, "ibseb_nfaces")) {
            MultiFab::Copy(mf_dst, nfaces, 0, mf_comp, 1, 0);
            mf_comp++;
        }
        if (containerHasElement(plot_var_names, "ibseb_tskin")) {
            MultiFab::Copy(mf_dst, tskin, 0, mf_comp, 1, 0);
            mf_comp++;
        }
    }
    // Radiation on the faces, per-cell means: absorbed shortwave, shadow
    // flag, net longwave, sky view fraction
    for (const char* nm : {"ibseb_sw_abs", "ibseb_shadow", "ibseb_lw_net", "ibseb_f_sky", "ibseb_H", "ibseb_G"}) {
        if (!containerHasElement(plot_var_names, nm)) { continue; }
        MultiFab tmp(grids[lev], dmap[lev], 1, 0);
        if (ibseb_params.enable && lev < static_cast<int>(m_ibseb.size()) && m_ibseb[lev]) {
            const std::string s(nm);
            const auto& v = (s == "ibseb_sw_abs") ? m_ibseb[lev]->d_SW_abs
                          : (s == "ibseb_shadow") ? m_ibseb[lev]->d_shadow
                          : (s == "ibseb_lw_net") ? m_ibseb[lev]->d_LW_net
                          : (s == "ibseb_H")      ? m_ibseb[lev]->d_H
                          : (s == "ibseb_G")      ? m_ibseb[lev]->d_G
                          :                         m_ibseb[lev]->d_f_sky;
            m_ibseb[lev]->scatter_field(v, tmp);
        } else {
            tmp.setVal(0.0);
        }
        MultiFab::Copy(mf_dst, tmp, 0, mf_comp, 1, 0);
        mf_comp++;
    }

    if (containerHasElement(plot_var_names, "volfrac")) {
        if ( solverChoice.terrain_type == TerrainType::EB ||
             solverChoice.terrain_type == TerrainType::ImmersedForcing)
        {
            MultiFab::Copy(mf_dst, EBFactory(lev).getVolFrac(), 0, mf_comp, 1, 0);
        } else {
            mf_dst.setVal(1.0, mf_comp, 1, 0);
        }
        mf_comp += 1;
    }

    if (solverChoice.rad_type != RadiationType::None) {
        if (containerHasElement(plot_var_names, "qsrc_sw") ||
            containerHasElement(plot_var_names, "qsrc_lw")) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                qheating_rates[lev] != nullptr,
                "radiation source plot variables require qheating_rates storage");
        }
        if (containerHasElement(plot_var_names, "qsrc_sw")) {
            MultiFab::Copy(mf_dst, *(qheating_rates[lev]), 0, mf_comp, 1, 0);
            mf_comp += 1;
        }
        if (containerHasElement(plot_var_names, "qsrc_lw")) {
            MultiFab::Copy(mf_dst, *(qheating_rates[lev]), 1, mf_comp, 1, 0);
            mf_comp += 1;
        }
    }

    const bool plot_tau =
        containerHasElement(plot_var_names, "Tau11") ||
        containerHasElement(plot_var_names, "Tau12") ||
        containerHasElement(plot_var_names, "Tau13") ||
        containerHasElement(plot_var_names, "Tau21") ||
        containerHasElement(plot_var_names, "Tau22") ||
        containerHasElement(plot_var_names, "Tau23") ||
        containerHasElement(plot_var_names, "Tau31") ||
        containerHasElement(plot_var_names, "Tau32") ||
        containerHasElement(plot_var_names, "Tau33");
    if (plot_tau) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            Tau[lev][TauType::tau11] != nullptr,
            "Tau plot variables require diffusion to be enabled");
    }

    if (containerHasElement(plot_var_names, "Tau11")) {
        MultiFab::Copy(mf_dst,*Tau[lev][TauType::tau11],0,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau12")) {
        MultiFab::Copy(mf_dst,mf_cc_tau[lev],TauType::tau12,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau13")) {
        MultiFab::Copy(mf_dst,mf_cc_tau[lev],TauType::tau13,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau21")) {
        MultiFab::Copy(mf_dst,mf_cc_tau[lev],TauType::tau21,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau22")) {
        MultiFab::Copy(mf_dst,*Tau[lev][TauType::tau22],0,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau23")) {
        MultiFab::Copy(mf_dst,mf_cc_tau[lev],TauType::tau23,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau31")) {
        MultiFab::Copy(mf_dst,mf_cc_tau[lev],TauType::tau31,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau32")) {
        MultiFab::Copy(mf_dst,mf_cc_tau[lev],TauType::tau32,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "Tau33")) {
        MultiFab::Copy(mf_dst,*Tau[lev][TauType::tau33],0,mf_comp,1,0);
        mf_comp ++;
    }

    if (containerHasElement(plot_var_names, "hfx1")) {
        MultiFab::Copy(mf_dst,mf_cc_fx[lev],0,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "hfx2")) {
        MultiFab::Copy(mf_dst,mf_cc_fx[lev],1,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "hfx3")) {
        MultiFab::Copy(mf_dst,mf_cc_fx[lev],2,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "q1fx1")) {
        MultiFab::Copy(mf_dst,mf_cc_fx[lev],3,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "q1fx2")) {
        MultiFab::Copy(mf_dst,mf_cc_fx[lev],4,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "q1fx3")) {
        MultiFab::Copy(mf_dst,mf_cc_fx[lev],5,mf_comp,1,0);
        mf_comp ++;
    }
    if (containerHasElement(plot_var_names, "q2fx3")) {
        MultiFab::Copy(mf_dst,mf_cc_fx[lev],6,mf_comp,1,0);
        mf_comp ++;
    }

    // *****************************************************************************************
    // End of derived variables corresponding to "derived_names" in ERF.H
    //
    // Particles and microphysics can provide additional outputs, which are handled below.
    // *****************************************************************************************

#ifdef ERF_USE_PARTICLES
    Vector<std::string> configured_particle_names;
    for (const auto& name : particleData.getNamesUnalloc()) {
        configured_particle_names.push_back(name);
    }
    for (const auto& name : particleData.getNames()) {
        if (!containerHasElement(configured_particle_names, name)) {
            configured_particle_names.push_back(name);
        }
    }

    const Vector<std::string> requested_particle_counts =
        erf_plotfile::plot3d_selected_particle_count_names(plot_var_names,
                                                            configured_particle_names);
    for (const auto& name : requested_particle_counts) {
        MultiFab temp_dat(mf_dst.boxArray(), mf_dst.DistributionMap(), 1, 0);
        temp_dat.setVal(0);
        if (particleData.HasSpecies(name)) {
            particleData[name]->Increment(temp_dat, lev);
        }
        MultiFab::Copy(mf_dst, temp_dat, 0, mf_comp, 1, 0);
        mf_comp += 1;
    }

    Vector<std::string> particle_mesh_plot_names(0);
    particleData.GetMeshPlotVarNames( particle_mesh_plot_names );

    for (int i = 0; i < particle_mesh_plot_names.size(); i++) {
        std::string plot_var_name(particle_mesh_plot_names[i]);
        if (containerHasElement(plot_var_names, plot_var_name) ) {
            MultiFab temp_dat(mf_dst.boxArray(), mf_dst.DistributionMap(), 1, 1);
            temp_dat.setVal(0);
            particleData.GetMeshPlotVar(plot_var_name, temp_dat, *z_phys_nd[lev], lev);
            MultiFab::Copy(mf_dst, temp_dat, 0, mf_comp, 1, 0);
            mf_comp += 1;
        }
    }
#endif

    {
        Vector<std::string> microphysics_plot_names;
        micro->GetPlotVarNames(microphysics_plot_names);
        for (auto& plot_name : microphysics_plot_names) {
            if (containerHasElement(plot_var_names, plot_name)) {
                MultiFab temp_dat(mf_dst.boxArray(), mf_dst.DistributionMap(), 1, 1);
                temp_dat.setVal(0);
                micro->GetPlotVar(plot_name, temp_dat, lev);
                MultiFab::Copy(mf_dst, temp_dat, 0, mf_comp, 1, 0);
                mf_comp += 1;
            }
        }
    }

    // Must match the order of appendPlot3DVariables (after microphysics)
    if (moisture_tags) {
        for (const auto& plot_name : moisture_tags->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name)) {
                // A tag set's share of a surface accumulation, kept by the scheme with its own
                int kind = -1, tag = -1;
                if (moisture_tags->accum_plot_var(plot_name, kind, tag)) {
                    const int idx = micro->Get_Moisture_Tag_Accum_Index(lev, kind, tag);
                    AMREX_ALWAYS_ASSERT(idx >= 0 && idx < static_cast<int>(qmoist[lev].size()) &&
                                        qmoist[lev][idx] != nullptr);
                    MultiFab::Copy(mf_dst, *(qmoist[lev][idx]), 0, mf_comp, 1, 0);
                } else {
                    moisture_tags->fill_plot_var(plot_name, vars_new[lev][Vars::cons], mf_dst, mf_comp);
                }
                mf_comp += 1;
            }
        }
    }

#ifdef ERF_USE_FIRE
    // Must match the order of appendPlot3DVariables (after microphysics)
    if (m_fire_coupler) {
        for (const auto& plot_name : m_fire_coupler->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name)) {
                m_fire_coupler->fill_plot_var(plot_name, mf_dst, mf_comp, lev);
                mf_comp += 1;
            }
        }
    }
#endif

#ifdef ERF_USE_FLOOD
    // Must match the order of appendPlot3DVariables (after the fire)
    if (m_flood_coupler) {
        for (const auto& plot_name : m_flood_coupler->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name)) {
                m_flood_coupler->fill_plot_var(plot_name, mf_dst, mf_comp, lev);
                mf_comp += 1;
            }
        }
    }
#endif

#ifdef ERF_USE_MOVING_BODIES
    // Must match the order of appendPlot3DVariables (after the fire and the flood)
    if (m_structure_model) {
        for (const auto& plot_name : m_structure_model->plot_var_names()) {
            if (containerHasElement(plot_var_names, plot_name)) {
                m_structure_model->fill_plot_var(plot_name, lev, mf_dst, mf_comp);
                mf_comp += 1;
            }
        }
    }
#endif

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        mf_comp == ncomp_mf,
        "3D plotfile component assembly does not match selected variable names");
}

// Write plotfile to disk
bool
ERF::Write3DPlotFile (int which, PlotFileType plotfile_type, Vector<std::string> plot_var_names)
{
    auto dPlotTime0 = amrex::second();

    // Station rows are buffered, and a run that aborts never reaches the next
    // flush: flushing here keeps the station series as far along as the plotfiles.
    flush_stations();

    Real tnew = static_cast<Real>(t_new[0]);

    const Vector<std::string> varnames = PlotFileVarNames(plot_var_names);
    const int ncomp_mf = static_cast<int>(varnames.size());

    if (ncomp_mf == 0) return false;

    Plot3DScratch scratch;
    BuildPlot3DScratch(plot_var_names, scratch);

    // Vector of MultiFabs for cell-centered data
    Vector<MultiFab> mf(finest_level+1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        mf[lev].define(grids[lev], dmap[lev], ncomp_mf, 0);
    }

    // Vector of MultiFabs for nodal data
    Vector<MultiFab> mf_nd(finest_level+1);
    if ( SolverChoice::mesh_type != MeshType::ConstantDz) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            BoxArray nodal_grids(grids[lev]); nodal_grids.surroundingNodes();
            mf_nd[lev].define(nodal_grids, dmap[lev], 3, 0);
            mf_nd[lev].setVal(0.);
        }
    }

    // Vector of MultiFabs for face-centered velocity
    Vector<MultiFab> mf_u(finest_level+1);
    Vector<MultiFab> mf_v(finest_level+1);
    Vector<MultiFab> mf_w(finest_level+1);
    if (m_plot_face_vels) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            BoxArray grid_stag_u(grids[lev]); grid_stag_u.surroundingNodes(0);
            BoxArray grid_stag_v(grids[lev]); grid_stag_v.surroundingNodes(1);
            BoxArray grid_stag_w(grids[lev]); grid_stag_w.surroundingNodes(2);
            mf_u[lev].define(grid_stag_u, dmap[lev], 1, 0);
            mf_v[lev].define(grid_stag_v, dmap[lev], 1, 0);
            mf_w[lev].define(grid_stag_w, dmap[lev], m_plot_face_perturbations ? 2 : 1, 0);
            MultiFab::Copy(mf_u[lev],vars_new[lev][Vars::xvel],0,0,1,0);
            MultiFab::Copy(mf_v[lev],vars_new[lev][Vars::yvel],0,0,1,0);
            MultiFab::Copy(mf_w[lev],vars_new[lev][Vars::zvel],0,0,1,0);
            if (m_plot_face_perturbations) {
                mf_w[lev].setVal(zero, 1, 1, 0);
                if (solverChoice.use_wvel_perturbation(lev)) {
                    MultiFab::Copy(mf_w[lev], turbPert.pb_last[lev], 0, 1, 1, 0);
                }
            }
        }
    }

    for (int lev = 0; lev <= finest_level; ++lev) {
        FillPlot3DVars(lev, plot_var_names, scratch, mf[lev], ncomp_mf, tnew);
    }

    if (solverChoice.terrain_type == TerrainType::EB)
    {
        for (int lev = 0; lev <= finest_level; ++lev) {
            EB_set_covered(mf[lev], zero);
        }
    }

    // Fill terrain distortion MF (nu_nd)
    if (SolverChoice::mesh_type != MeshType::ConstantDz) {
        for (int lev(0); lev <= finest_level; ++lev) {
            MultiFab::Copy(mf_nd[lev],*z_phys_nd[lev],0,2,1,0);
            Real dz = Geom()[lev].CellSizeArray()[2];
            for (MFIter mfi(mf_nd[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.tilebox();
                Array4<Real> mf_arr = mf_nd[lev].array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    mf_arr(i,j,k,2) -= k * dz;
                });
            }
        }
    }

    std::string plotfilename;
    std::string plotfilenameU;
    std::string plotfilenameV;
    std::string plotfilenameW;
    Vector<std::string> w_plot_names = {"z_velocity_stag"};
    if (m_plot_face_perturbations) { w_plot_names.push_back("pert_w_stag"); }

    if (which == 1) {
       if (use_real_time_in_pltname) {
           const std::string dt_format = "%Y-%m-%d_%H:%M:%S"; // ISO 8601 standard
           plotfilename = plot3d_file_1+"_"+getTimestamp(start_time+tnew, dt_format,false);
       } else {
           plotfilename  = Concatenate(plot3d_file_1, istep[0], file_name_digits);
       }
       plotfilenameU = Concatenate(plot3d_file_1+"U", istep[0], file_name_digits);
       plotfilenameV = Concatenate(plot3d_file_1+"V", istep[0], file_name_digits);
       plotfilenameW = Concatenate(plot3d_file_1+"W", istep[0], file_name_digits);
    } else if (which == 2) {
       if (use_real_time_in_pltname) {
           const std::string dt_format = "%Y-%m-%d_%H:%M:%S"; // ISO 8601 standard
           plotfilename = plot3d_file_2+"_"+getTimestamp(start_time+tnew, dt_format,false);
       } else {
           plotfilename  = Concatenate(plot3d_file_2, istep[0], file_name_digits);
       }
       plotfilenameU = Concatenate(plot3d_file_2+"U", istep[0], file_name_digits);
       plotfilenameV = Concatenate(plot3d_file_2+"V", istep[0], file_name_digits);
       plotfilenameW = Concatenate(plot3d_file_2+"W", istep[0], file_name_digits);
    }

    // LSM writes it's own data
    if (which==1 && plot_lsm) {
        lsm.Plot_Lsm_Data(plotfile_type, tnew, istep, refRatio(), finest_level);
    }

    if (which==1 && plot_surfmodel && m_SurfaceModel) {
        m_SurfaceModel->write_output(finest_level, tnew, "plt_surf_", istep, refRatio());
    }

#ifdef ERF_USE_NETCDF
    /*
    // write additional RRTMGP data
    // TODO: currently single level only
    if (which==1 && plot_rad) {
        rad[0]->writePlotfile(plot_file_1, tnew, istep[0]);
    }
    */
#endif

    // Single level
    if (finest_level == 0)
    {
        if (plotfile_type == PlotFileType::Amrex)
        {
            Print() << "Writing native 3D plotfile " << plotfilename << "\n";
            if (SolverChoice::mesh_type != MeshType::ConstantDz) {
                WriteMultiLevelPlotfileWithTerrain(plotfilename, finest_level+1,
                                                   GetVecOfConstPtrs(mf),
                                                   GetVecOfConstPtrs(mf_nd),
                                                   varnames,
                                                   Geom(), tnew, istep, refRatio());
            } else {
                WriteMultiLevelPlotfile(plotfilename, finest_level+1,
                                        GetVecOfConstPtrs(mf),
                                        varnames,
                                        Geom(), tnew, istep, refRatio());
            }
            writeJobInfo(plotfilename, erf_provenance::ArtifactType::Plotfile3D,
                         istep[0], t_new[0]);

            if (m_plot_face_vels) {
                Print() << "Writing face velocities" << std::endl;
                WriteMultiLevelPlotfile(plotfilenameU, finest_level+1,
                                        GetVecOfConstPtrs(mf_u),
                                        {"x_velocity_stag"},
                                        Geom(), tnew, istep, refRatio());
                WriteMultiLevelPlotfile(plotfilenameV, finest_level+1,
                                        GetVecOfConstPtrs(mf_v),
                                        {"y_velocity_stag"},
                                        Geom(), tnew, istep, refRatio());
                WriteMultiLevelPlotfile(plotfilenameW, finest_level+1,
                                        GetVecOfConstPtrs(mf_w),
                                        w_plot_names,
                                        Geom(), tnew, istep, refRatio());
            }

            if (m_plot_face_terrain_blanking &&
                (solverChoice.terrain_type == TerrainType::ImmersedForcing ||
                 solverChoice.buildings_type == BuildingsType::ImmersedForcing) &&
                terrain_blanking_xface[0]) {  // Check if face arrays are allocated
                Print() << "Writing face terrain blanking" << std::endl;
                std::string plotfilenameTBX = plotfilename; plotfilenameTBX += "_terrain_blank_xface";
                std::string plotfilenameTBY = plotfilename; plotfilenameTBY += "_terrain_blank_yface";
                std::string plotfilenameTBZ = plotfilename; plotfilenameTBZ += "_terrain_blank_zface";
                WriteMultiLevelPlotfile(plotfilenameTBX, finest_level+1,
                                        GetVecOfConstPtrs(terrain_blanking_xface),
                                        {"terrain_blank_xface"},
                                        Geom(), tnew, istep, refRatio());
                WriteMultiLevelPlotfile(plotfilenameTBY, finest_level+1,
                                        GetVecOfConstPtrs(terrain_blanking_yface),
                                        {"terrain_blank_yface"},
                                        Geom(), tnew, istep, refRatio());
                WriteMultiLevelPlotfile(plotfilenameTBZ, finest_level+1,
                                        GetVecOfConstPtrs(terrain_blanking_zface),
                                        {"terrain_blank_zface"},
                                        Geom(), tnew, istep, refRatio());
            }

#ifdef ERF_USE_PARTICLES
            particleData.writePlotFile(plotfilename, z_phys_nd);
#endif
#ifdef ERF_USE_NETCDF
        } else if (plotfile_type == PlotFileType::Netcdf) {
             AMREX_ALWAYS_ASSERT(solverChoice.mesh_type != MeshType::VariableDz);
             int lev   = 0;
             int file_number = 1;
             const Real* p_lo = geom[lev].ProbLo();
             const Real* p_hi = geom[lev].ProbHi();
             const auto dx    = geom[lev].CellSize();
             const NCProvenance nc_provenance{buildInfoGetGitHash(1), buildInfoGetGitHash(2), NoahMPGitHash()};
             writeNCPlotFile(lev, file_number, plotfilename, GetVecOfConstPtrs(mf), varnames, istep,
                             {p_lo[0],p_lo[1],p_lo[2]},{p_hi[0],p_hi[1],p_hi[2]}, {dx[0],dx[1],dx[2]},
                             geom[lev].Domain(), tnew, start_bdy_time, solverChoice, zlevels_stag[lev],
                             nc_provenance);
#endif
        } else {
            // Here we assume the plotfile_type is PlotFileType::None
            Print() << "Writing no 3D plotfile since plotfile_type is none" << std::endl;
        }

    } else { // Multilevel

        if (plotfile_type == PlotFileType::Amrex) {

            if (SolverChoice::mesh_type != MeshType::ConstantDz) {
                WriteMultiLevelPlotfileWithTerrain(plotfilename, finest_level+1,
                                                   GetVecOfConstPtrs(mf),
                                                   GetVecOfConstPtrs(mf_nd),
                                                   varnames,
                                                   geom, tnew, istep, ref_ratio);
            } else {
                WriteMultiLevelPlotfile(plotfilename, finest_level+1,
                                        GetVecOfConstPtrs(mf), varnames,
                                        geom, tnew, istep, ref_ratio);
            }
            if (m_plot_face_vels) {
                Print() << "Writing face velocities" << std::endl;
                WriteMultiLevelPlotfile(plotfilenameU, finest_level+1,
                                        GetVecOfConstPtrs(mf_u),
                                        {"x_velocity_stag"},
                                        geom, tnew, istep, ref_ratio);
                WriteMultiLevelPlotfile(plotfilenameV, finest_level+1,
                                        GetVecOfConstPtrs(mf_v),
                                        {"y_velocity_stag"},
                                        geom, tnew, istep, ref_ratio);
                WriteMultiLevelPlotfile(plotfilenameW, finest_level+1,
                                        GetVecOfConstPtrs(mf_w),
                                        w_plot_names,
                                        geom, tnew, istep, ref_ratio);
            }

            writeJobInfo(plotfilename, erf_provenance::ArtifactType::Plotfile3D,
                         istep[0], t_new[0]);

#ifdef ERF_USE_PARTICLES
            particleData.writePlotFile(plotfilename, z_phys_nd);
#endif

#ifdef ERF_USE_NETCDF
        } else if (plotfile_type == PlotFileType::Netcdf) {
             AMREX_ALWAYS_ASSERT(solverChoice.mesh_type != MeshType::VariableDz);
             // One file per region, numbered _d01 (level 0), _d02, ... across all the levels, so that
             //    two regions at one level do not write the same file as a region at the next level.
             //    The regions of level lev start at _d<lev+1> or after the last file of the levels
             //    below, whichever is later, so a level that has no region does not move the names
             //    of the finer levels
             int file_number = 0;
             for (int lev = 0; lev <= finest_level; ++lev) {
                 file_number = std::max(file_number, lev);
                 for (int which_box = 0; which_box < num_boxes_at_level[lev]; which_box++) {
                     ++file_number;
                     Box bounding_region = (lev == 0)  ? geom[lev].Domain() : boxes_at_level[lev][which_box];
                     const Real* p_lo = geom[lev].ProbLo();
                     const Real* p_hi = geom[lev].ProbHi();
                     const auto dx    = geom[lev].CellSizeArray();
                     const NCProvenance nc_provenance{buildInfoGetGitHash(1), buildInfoGetGitHash(2), NoahMPGitHash()};
                     writeNCPlotFile(lev, file_number, plotfilename, GetVecOfConstPtrs(mf), varnames, istep,
                                     {p_lo[0],p_lo[1],p_lo[2]},{p_hi[0],p_hi[1],p_hi[2]}, {dx[0],dx[1],dx[2]},
                                     bounding_region, tnew, start_bdy_time, solverChoice, zlevels_stag[lev],
                                     nc_provenance);
                 }
             }
#endif
        }
    } // end multi-level

    if (verbose > 0)
    {
        auto dPlotTime = amrex::second() - dPlotTime0;
        ParallelDescriptor::ReduceRealMax(dPlotTime,ParallelDescriptor::IOProcessorNumber());
        amrex::Print() << "3DPlotfile write time = " << dPlotTime << " seconds." << '\n';
    }

    return true;

}

void
ERF::WriteMultiLevelPlotfileWithTerrain (const std::string& plotfilename, int nlevels,
                                         const Vector<const MultiFab*>& mf,
                                         const Vector<const MultiFab*>& mf_nd,
                                         const Vector<std::string>& varnames,
                                         const Vector<Geometry>& my_geom,
                                         double time,
                                         const Vector<int>& level_steps,
                                         const Vector<IntVect>& rr,
                                         const std::string &versionName,
                                         const std::string &levelPrefix,
                                         const std::string &mfPrefix,
                                         const Vector<std::string>& extra_dirs) const
{
    BL_PROFILE("WriteMultiLevelPlotfileWithTerrain()");

    AMREX_ALWAYS_ASSERT(nlevels <= mf.size());
    AMREX_ALWAYS_ASSERT(nlevels <= rr.size()+1);
    AMREX_ALWAYS_ASSERT(nlevels <= level_steps.size());
    AMREX_ALWAYS_ASSERT(mf[0]->nComp() == varnames.size());

    bool callBarrier(false);
    PreBuildDirectorHierarchy(plotfilename, levelPrefix, nlevels, callBarrier);
    if (!extra_dirs.empty()) {
        for (const auto& d : extra_dirs) {
            const std::string ed = plotfilename+"/"+d;
            PreBuildDirectorHierarchy(ed, levelPrefix, nlevels, callBarrier);
        }
    }
    ParallelDescriptor::Barrier();

    if (ParallelDescriptor::MyProc() == ParallelDescriptor::NProcs()-1) {
        Vector<BoxArray> boxArrays(nlevels);
        for(int level(0); level < boxArrays.size(); ++level) {
            boxArrays[level] = mf[level]->boxArray();
        }

        auto f = [=,this]() {
            VisMF::IO_Buffer io_buffer(VisMF::IO_Buffer_Size);
            std::string HeaderFileName(plotfilename + "/Header");
            std::ofstream HeaderFile;
            HeaderFile.rdbuf()->pubsetbuf(io_buffer.dataPtr(), io_buffer.size());
            HeaderFile.open(HeaderFileName.c_str(), std::ofstream::out   |
                                                    std::ofstream::trunc |
                                                    std::ofstream::binary);
            if( ! HeaderFile.good()) FileOpenFailed(HeaderFileName);
            WriteGenericPlotfileHeaderWithTerrain(HeaderFile, nlevels, boxArrays, varnames,
                                                  my_geom, time, level_steps, rr, versionName,
                                                  levelPrefix, mfPrefix);
        };

        if (AsyncOut::UseAsyncOut()) {
            AsyncOut::Submit(std::move(f));
        } else {
            f();
        }
    }

    std::string mf_nodal_prefix = "Nu_nd";
    for (int level = 0; level <= finest_level; ++level)
    {
        if (AsyncOut::UseAsyncOut()) {
            VisMF::AsyncWrite(*mf[level],
                              MultiFabFileFullPrefix(level, plotfilename, levelPrefix, mfPrefix),
                              true);
            VisMF::AsyncWrite(*mf_nd[level],
                              MultiFabFileFullPrefix(level, plotfilename, levelPrefix, mf_nodal_prefix),
                              true);
        } else {
            const MultiFab* data;
            std::unique_ptr<MultiFab> mf_tmp;
            if (mf[level]->nGrowVect() != 0) {
                mf_tmp = std::make_unique<MultiFab>(mf[level]->boxArray(),
                                                    mf[level]->DistributionMap(),
                                                    mf[level]->nComp(), 0, MFInfo(),
                                                    mf[level]->Factory());
                MultiFab::Copy(*mf_tmp, *mf[level], 0, 0, mf[level]->nComp(), 0);
                data = mf_tmp.get();
            } else {
                data = mf[level];
            }
            VisMF::Write(*data        , MultiFabFileFullPrefix(level, plotfilename, levelPrefix, mfPrefix));
            VisMF::Write(*mf_nd[level], MultiFabFileFullPrefix(level, plotfilename, levelPrefix, mf_nodal_prefix));
        }
    }
}

void
ERF::WriteGenericPlotfileHeaderWithTerrain (std::ostream &HeaderFile,
                                            int nlevels,
                                            const Vector<BoxArray> &bArray,
                                            const Vector<std::string> &varnames,
                                            const Vector<Geometry>& my_geom,
                                            double my_time,
                                            const Vector<int>& level_steps,
                                            const Vector<IntVect>& my_ref_ratio,
                                            const std::string &versionName,
                                            const std::string &levelPrefix,
                                            const std::string &mfPrefix) const
{
    AMREX_ALWAYS_ASSERT(nlevels <= bArray.size());
    AMREX_ALWAYS_ASSERT(nlevels <= my_ref_ratio.size()+1);
    AMREX_ALWAYS_ASSERT(nlevels <= level_steps.size());

    HeaderFile.precision(17);

    // ---- this is the generic plot file type name
    HeaderFile << versionName << '\n';

    HeaderFile << varnames.size() << '\n';

    for (int ivar = 0; ivar < varnames.size(); ++ivar) {
        HeaderFile << varnames[ivar] << "\n";
    }
    HeaderFile << AMREX_SPACEDIM << '\n';
    HeaderFile << my_time << '\n';
    HeaderFile << finest_level << '\n';
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        HeaderFile << my_geom[0].ProbLo(i) << ' ';
    }
    HeaderFile << '\n';
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        HeaderFile << my_geom[0].ProbHi(i) << ' ';
    }
    HeaderFile << '\n';
    for (int i = 0; i < finest_level; ++i) {
        HeaderFile << my_ref_ratio[i][0] << ' ';
    }
    HeaderFile << '\n';
    for (int i = 0; i <= finest_level; ++i) {
        HeaderFile << my_geom[i].Domain() << ' ';
    }
    HeaderFile << '\n';
    for (int i = 0; i <= finest_level; ++i) {
        HeaderFile << level_steps[i] << ' ';
    }
    HeaderFile << '\n';
    for (int i = 0; i <= finest_level; ++i) {
        for (int k = 0; k < AMREX_SPACEDIM; ++k) {
            HeaderFile << my_geom[i].CellSize()[k] << ' ';
        }
        HeaderFile << '\n';
    }
    HeaderFile << (int) my_geom[0].Coord() << '\n';
    HeaderFile << "0\n";

    for (int level = 0; level <= finest_level; ++level) {
        HeaderFile << level << ' ' << bArray[level].size() << ' ' << my_time << '\n';
        HeaderFile << level_steps[level] << '\n';

        const IntVect& domain_lo = my_geom[level].Domain().smallEnd();
        for (int i = 0; i < bArray[level].size(); ++i)
        {
            // Need to shift because the RealBox ctor we call takes the
            // physical location of index (0,0,0).  This does not affect
            // the usual cases where the domain index starts with zero
            const Box& b = shift(bArray[level][i], -domain_lo);
            RealBox loc = RealBox(b, my_geom[level].CellSize(), my_geom[level].ProbLo());
            for (int n = 0; n < AMREX_SPACEDIM; ++n) {
                HeaderFile << loc.lo(n) << ' ' << loc.hi(n) << '\n';
            }
        }

        HeaderFile << MultiFabHeaderPath(level, levelPrefix, mfPrefix) << '\n';
    }
    HeaderFile << "1" << "\n";
    HeaderFile << "3" << "\n";
    HeaderFile << "amrexvec_nu_x" << "\n";
    HeaderFile << "amrexvec_nu_y" << "\n";
    HeaderFile << "amrexvec_nu_z" << "\n";
    std::string mf_nodal_prefix = "Nu_nd";
    for (int level = 0; level <= finest_level; ++level) {
        HeaderFile << MultiFabHeaderPath(level, levelPrefix, mf_nodal_prefix) << '\n';
    }
}
