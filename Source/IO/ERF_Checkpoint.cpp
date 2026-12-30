/**
 * \file ERF_Checkpoint.cpp
 */

#include <iostream>
#include "ERF_Constants.H"
#include <fstream>
#include <iterator>
#include <cmath>
#include <sstream>
#include <vector>
#include <string>

#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_ReadFromWRFInput.H"
#include "AMReX_ParmParse.H"
#include "AMReX_PlotFileUtil.H"
#include "ERF_ReadFromERFBdy.H"
#include "ERF_Provenance.H"
#include "ERF_IntervalMeansCheckpoint.H"
#include "ERF_CheckpointSurfaceTemperature.H"
#include "ERF_CheckpointLsmData.H"
#include "ERF_CheckpointLandmask.H"
#include "ERF_PlanarBoundary.H"
#include "ERF_ReadCheckpointMF.H"
#include "ERF_SBMAMRFluxRegister.H"
#include "ERF_SBMAMRTime.H"
#include "ERF_SBMStateManager.H"
#include "ERF_SBMRestart.H"
#include "ERF_SBMTransport.H"
#include "ERF_SurfaceTemperature.H"
#include "ERF_TerrainMetrics.H"

using namespace amrex;

namespace
{

bool provenance_warning_emitted = false;

void
write_surface_temperature_contract (const std::string& checkpointname)
{
    const std::string filename = checkpointname + "/" +
                                 erf_checkpoint_surface_temperature::contract_file_name;
    std::ofstream output(filename, std::ofstream::out |
                                   std::ofstream::trunc |
                                   std::ofstream::binary);
    if (!output.good()) {
        amrex::FileOpenFailed(filename);
    }
    erf_checkpoint_surface_temperature::write_contract_version(output);
}

} // namespace

/**
 * Utility to skip to next line in Header file input stream.
 */
void
ERF::GotoNextLine (std::istream& is)
{
    constexpr std::streamsize bl_ignore_max { 100000 };
    is.ignore(bl_ignore_max, '\n');
}

/**
 * ERF function for writing a checkpoint file.
 */
void
ERF::WriteCheckpointFile () const
{
    auto dCheckTime0 = amrex::second();

    // Station rows are buffered, and a restart from this checkpoint appends to
    // the station files: without this the rows between the last flush and the
    // checkpoint would be missing from the series the restart continues.
    flush_stations();

    // chk00010            write a checkpoint file with this root directory
    // chk00010/Header     this contains information you need to save (e.g., finest_level, t_new, etc.) and also
    //                     the BoxArrays at each level
    // chk00010/Level_0/
    // chk00010/Level_1/
    // etc.                these subdirectories will hold the MultiFab data at each level of refinement

    // checkpoint file name, e.g., chk00010
    const std::string& checkpointname = Concatenate(check_file,istep[0],file_name_digits);

    Print() << "Writing native checkpoint " << checkpointname << "\n";

    const int nlevels = finest_level+1;

    // ---- prebuild a hierarchy of directories
    // ---- dirName is built first.  if dirName exists, it is renamed.  then build
    // ---- dirName/subDirPrefix_0 .. dirName/subDirPrefix_nlevels-1
    // ---- if callBarrier is true, call ParallelDescriptor::Barrier()
    // ---- after all directories are built
    // ---- ParallelDescriptor::IOProcessor() creates the directories
    PreBuildDirectorHierarchy(checkpointname, "Level_", nlevels, true);

    if (sbm_state_manager) {
        // A checkpoint holds one accepted spectrum per level, so it may only be
        // written at a synchronized instant with no partial step or reflux.
        for (int lev = 0; lev <= finest_level; ++lev) {
            const bool at_level_time = sbm_state_manager->is_defined(lev) &&
                sbm_state_manager->new_valid(lev) &&
                erf_sbm::level_time_matches(sbm_state_manager->new_time(lev),
                                            t_new[lev], dt[lev]);
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                at_level_time && !sbm_state_manager->step_active(lev),
                "SBM checkpoint requires a synchronized accepted spectrum on every level");
        }
        for (const auto& flux_register : sbm_amr_flux_regs) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                !flux_register || !flux_register->has_outstanding_amount(),
                "SBM checkpoint requires every interface reflux amount to be consumed");
        }
        const std::string schema_file = checkpointname + "/SBM_Schema";
        const auto& boundaries = sbm_transport->physical_boundaries();
        if (ParallelDescriptor::IOProcessor()) {
            std::ofstream schema(schema_file, std::ofstream::out |
                                              std::ofstream::trunc |
                                              std::ofstream::binary);
            if (!schema.good()) FileOpenFailed(schema_file);
            schema << erf_sbm::restart_schema(sbm_state_manager->layout(),
                                              boundaries.identity(),
                                              erf_sbm::particle_mixing_schema(
                                                  sbm_transport->particle_mixing(), boundaries,
                                                  sbm_transport->mixing_mesh()));
            if (!schema.good()) FileOpenFailed(schema_file);
            if (!boundaries.all_periodic()) {
                const std::string ledger_file = checkpointname + "/SBM_BoundaryLedger";
                std::ofstream ledger(ledger_file, std::ofstream::out |
                                                  std::ofstream::trunc |
                                                  std::ofstream::binary);
                if (!ledger.good()) FileOpenFailed(ledger_file);
                ledger << sbm_transport->boundary_ledger().serialize();
                if (!ledger.good()) FileOpenFailed(ledger_file);
            }
        }
        ParallelDescriptor::Barrier();
    }

    if (ParallelDescriptor::IOProcessor()) {
        write_surface_temperature_contract(checkpointname);
    }

    int ncomp_cons = vars_new[0][Vars::cons].nComp();

    // write Header file
    if (ParallelDescriptor::IOProcessor()) {

       std::string HeaderFileName(checkpointname + "/Header");
       VisMF::IO_Buffer io_buffer(VisMF::IO_Buffer_Size);
       std::ofstream HeaderFile;
       HeaderFile.rdbuf()->pubsetbuf(io_buffer.dataPtr(), io_buffer.size());
       HeaderFile.open(HeaderFileName.c_str(), std::ofstream::out   |
                                               std::ofstream::trunc |
                                               std::ofstream::binary);
       if(! HeaderFile.good()) {
           FileOpenFailed(HeaderFileName);
       }

       HeaderFile.precision(17);

       // write out title line
       HeaderFile << "Checkpoint file for ERF\n";

       // write out finest_level
       HeaderFile << finest_level << "\n";

       // write the number of components
       // for each variable we store

       // conservative, cell-centered vars
       HeaderFile << ncomp_cons << "\n";

       // The passive-scalar block is compile-time (NSCALARS: the base scalar,
       // plus the dust scalars with ERF_ENABLE_DUST, plus smoke with
       // ERF_USE_FIRE), so record it next to the header: a
       // reader built differently would otherwise shift every component after
       // it (and with a difference of one take the QKE backward-compatibility
       // path below).
       {
           std::ofstream layout(checkpointname + "/ScalarLayout");
           layout << "nscalars " << NSCALARS << "\n";
       }

       // The moisture tags follow the moisture model's components: record which tag sets
       // they are, so that a restart with other tags stops instead of reading them shifted
       if (moisture_tags) { moisture_tags->write_checkpoint_layout(checkpointname); }

       // x-velocity on faces
       HeaderFile << 1 << "\n";

       // y-velocity on faces
       HeaderFile << 1 << "\n";

       // z-velocity on faces
       HeaderFile << 1 << "\n";

       // write out array of istep
       for (int i = 0; i < istep.size(); ++i) {
           HeaderFile << istep[i] << " ";
       }
       HeaderFile << "\n";

       // write out array of dt
       for (int i = 0; i < dt.size(); ++i) {
           HeaderFile << dt[i] << " ";
       }
       HeaderFile << "\n";

       // write out array of t_new
       for (int i = 0; i < t_new.size(); ++i) {
           HeaderFile << t_new[i] << " ";
       }
       HeaderFile << "\n";

       // write the BoxArray at each level
       for (int lev = 0; lev <= finest_level; ++lev) {
           boxArray(lev).writeOn(HeaderFile);
           HeaderFile << '\n';
       }

       // write out array of t_avg_cnt, the normalizer for the time-averaged velocity
       //
       // NOTE: this is written *after* the BoxArrays, i.e. last, on purpose.  Nothing
       //       else is parsed out of the header past that point, so a reader that does
       //       not know about this line simply ignores it, and a reader that does can
       //       treat its absence (a checkpoint from before issue 3654 was fixed) as
       //       "restart the average", which is the behavior those files already had.
       for (int i = 0; i < t_avg_cnt.size(); ++i) {
           HeaderFile << t_avg_cnt[i] << " ";
       }
       HeaderFile << "\n";

       // Write separate file that tells how many components we have of the base state
       std::string BaseStateFileName(checkpointname + "/num_base_state_comps");
       std::ofstream BaseStateFile;
       BaseStateFile.open(BaseStateFileName.c_str(), std::ofstream::out   |
                                                     std::ofstream::trunc |
                                                     std::ofstream::binary);
       if(! BaseStateFile.good()) {
           FileOpenFailed(BaseStateFileName);
       } else {
           // write out number of components in base state
           BaseStateFile << BaseState::num_comps      << "\n";
           BaseStateFile << base_state[0].nGrowVect() << "\n";
       }

       // Persist the LSM scalar step counter (e.g. NoahMP itimestep). Without
       // this, restart resets the substep schedule, which changes the LSM->MOST
       // flux firing times and produces a non-bitwise trajectory vs. cold start.
       if (solverChoice.lsm_type != LandSurfaceType::None) {
           std::string LsmStepFileName(checkpointname + "/lsm_step");
           std::ofstream LsmStepFile;
           LsmStepFile.open(LsmStepFileName.c_str(), std::ofstream::out   |
                                                     std::ofstream::trunc |
                                                     std::ofstream::binary);
           if(! LsmStepFile.good()) {
               FileOpenFailed(LsmStepFileName);
           } else {
               for (int lev = 0; lev <= finest_level; ++lev) {
                   LsmStepFile << lsm.Get_LSM_Step(lev) << " ";
               }
               LsmStepFile << "\n";
           }
       }

       // The CFL limit of erf.fixed_dt (ERF::CheckFixedDtCFLLimit): erf.cfl, and per level the
       // fixed dt and fixed fast dt given in the inputs and those the run reached (lower if the
       // limit lowered them), so a restart with the same inputs continues with exactly the
       // same dt and does not check the restored grids again
       // With erf.advance_atmosphere = false the fixed dt was not checked: write nothing, so a
       // restart that advances the atmosphere checks it
       if (fixed_dt_cfl_limit && fixed_dt_input[0] > 0.0 && solverChoice.advance_atmosphere) {
           std::string FixedDtFileName(checkpointname + "/fixed_dt_cfl_limit");
           std::ofstream FixedDtFile;
           FixedDtFile.open(FixedDtFileName.c_str(), std::ofstream::out   |
                                                     std::ofstream::trunc |
                                                     std::ofstream::binary);
           if(! FixedDtFile.good()) {
               FileOpenFailed(FixedDtFileName);
           } else {
               FixedDtFile.precision(17);
               FixedDtFile << static_cast<double>(cfl) << " " << max_level+1 << "\n";
               for (int lev = 0; lev <= max_level; ++lev) {
                   FixedDtFile << fixed_dt_input[lev] << " " << fixed_fast_dt_input[lev] << " "
                               << fixed_dt[lev]       << " " << fixed_fast_dt[lev]       << "\n";
               }
           }
       }

       // erf.beta_s raised during the run to the stability limit of the terrain
       // (ERF::CheckBetaSStability).  The level that needed it may no longer exist on restart, and
       // a moving terrain may since have flattened, so the raised value itself is kept, with the
       // inputs it was raised from
       if (solverChoice.auto_raise_beta_s && solverChoice.beta_s > solverChoice.beta_s_input) {
           std::string BetaSFileName(checkpointname + "/raised_beta_s");
           std::ofstream BetaSFile;
           BetaSFile.open(BetaSFileName.c_str(), std::ofstream::out   |
                                                 std::ofstream::trunc |
                                                 std::ofstream::binary);
           if(! BetaSFile.good()) {
               FileOpenFailed(BetaSFileName);
           } else {
               BetaSFile.precision(17);
               BetaSFile << static_cast<double>(solverChoice.beta_s_input)  << " "
                         << static_cast<double>(solverChoice.beta_s_lambda) << " "
                         << static_cast<double>(solverChoice.beta_s)        << "\n";
           }
       }

       // Persist the state of the exponential time filter used by the surface layer
       // when erf.most.time_average is on.  The plane and EB averaging policies hold
       // that state in the plane averages below; every policy needs the per-level
       // "is the filter initialized" flag, since restoring an average that was never
       // filled would blend bogus_large_value into the next average.  Without this
       // file the filter simply starts over on restart, which is what checkpoints
       // written before this was added already did.
       int n_faces = 0;
       for (OrientationIter oit; oit; ++oit) {
           Orientation ori = oit();
           const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
           if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
               n_faces += 1;
           }
       }
       for (OrientationIter oit; oit; ++oit) {
           Orientation ori = oit();
           if (m_SurfaceLayer[ori] && m_SurfaceLayer[ori]->mac_avg_is_time_averaged()) {
               std::string face = "_" + std::to_string(ori);
               if (n_faces == 1 && static_cast<int>(ori) == Orientation::zlo()) {
                   face = "";
               }

               std::string MostAvgFileName(checkpointname + "/most_time_average" + face);
               std::ofstream MostAvgFile;
               MostAvgFile.open(MostAvgFileName.c_str(), std::ofstream::out   |
                                                         std::ofstream::trunc |
                                                         std::ofstream::binary);
               if(! MostAvgFile.good()) {
                   FileOpenFailed(MostAvgFileName);
               } else {
                   // Number of average components, then one line per level holding the
                   // initialization flag, how many plane averages follow (zero for the
                   // region policy, which keeps no plane averages), and those averages
                   MostAvgFile << m_SurfaceLayer[ori]->get_num_mac_avg() << "\n";
                   MostAvgFile.precision(17);
                   for (int lev = 0; lev <= finest_level; ++lev) {
                       const Vector<Real> pavg = m_SurfaceLayer[ori]->get_mac_plane_avg(lev);
                       MostAvgFile << (m_SurfaceLayer[ori]->mac_avg_is_initialized(lev) ? 1 : 0)
                                   << " " << pavg.size();
                       for (int iavg(0); iavg < static_cast<int>(pavg.size()); ++iavg) {
                           MostAvgFile << " " << pavg[iavg];
                       }
                       MostAvgFile << "\n";
                   }
               }
           }
       }
   }

    // Interval means are stored separately from the legacy Header so older
    // readers continue to parse that file unchanged.  The metadata records
    // the level/component layout; the v1 processor map is retained only for
    // format compatibility and is not a restart constraint.
    if (solverChoice.compute_mean_vars && ParallelDescriptor::IOProcessor()) {
        const std::string metadata_name(checkpointname + "/IntervalMeansHeader");
        std::ofstream metadata(metadata_name, std::ofstream::out |
                                            std::ofstream::trunc |
                                            std::ofstream::binary);
        if (!metadata.good()) {
            FileOpenFailed(metadata_name);
        }
        metadata.precision(17);
        metadata << "ERF interval means checkpoint v1\n";
        metadata << finest_level + 1 << " " << 10 << "\n";
        for (int lev = 0; lev <= finest_level; ++lev) {
            metadata << lev << " " << t_mean_cnt[lev] << " "
                     << mean_vars_time_reset_done << "\n";
            boxArray(lev).writeOn(metadata);
            metadata << '\n';
            const auto& pmap = dmap[lev].ProcessorMap();
            metadata << pmap.size();
            for (const int proc : pmap) {
                metadata << " " << proc;
            }
            metadata << '\n';
        }
    }

    // write the MultiFab data to, e.g., chk00010/Level_0/
    // Here we make copies of the MultiFab with no ghost cells
    for (int lev = 0; lev <= finest_level; ++lev)
    {
        MultiFab cons(grids[lev],dmap[lev],ncomp_cons,0);
        MultiFab::Copy(cons,vars_new[lev][Vars::cons],0,0,ncomp_cons,0);
        VisMF::Write(cons, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Cell"));

        if (sbm_state_manager) {
            VisMF::Write(sbm_state_manager->new_state(lev),
                         MultiFabFileFullPrefix(lev, checkpointname, "Level_", "SBMSpectrum"));
        }

        MultiFab xvel(convert(grids[lev],IntVect(1,0,0)),dmap[lev],1,0);
        MultiFab::Copy(xvel,vars_new[lev][Vars::xvel],0,0,1,0);
        VisMF::Write(xvel, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "XFace"));

        MultiFab yvel(convert(grids[lev],IntVect(0,1,0)),dmap[lev],1,0);
        MultiFab::Copy(yvel,vars_new[lev][Vars::yvel],0,0,1,0);
        VisMF::Write(yvel, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "YFace"));

        MultiFab zvel(convert(grids[lev],IntVect(0,0,1)),dmap[lev],1,0);
        MultiFab::Copy(zvel,vars_new[lev][Vars::zvel],0,0,1,0);
        VisMF::Write(zvel, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "ZFace"));

        if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
            MultiFab ppinc(grids[lev],dmap[lev],1,0);
            MultiFab::Copy(ppinc,pp_inc[lev],0,0,1,0);
            VisMF::Write(ppinc, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "PP_Inc"));

            MultiFab gpx(convert(grids[lev],IntVect(1,0,0)),dmap[lev],1,0);
            MultiFab::Copy(gpx,gradp[lev][GpVars::gpx],0,0,1,0);
            VisMF::Write(gpx, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Gpx"));

            MultiFab gpy(convert(grids[lev],IntVect(0,1,0)),dmap[lev],1,0);
            MultiFab::Copy(gpy,gradp[lev][GpVars::gpy],0,0,1,0);
            VisMF::Write(gpy, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Gpy"));

            MultiFab gpz(convert(grids[lev],IntVect(0,0,1)),dmap[lev],1,0);
            MultiFab::Copy(gpz,gradp[lev][GpVars::gpz],0,0,1,0);
            VisMF::Write(gpz, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Gpz"));
        }

        // Pseudo-incompressible: the upwind direction of the latest projection, with which the
        // first stage after the restart advects the cell-centered scalars
        if (pi_upw_dir[lev][0]) {
            const char* names[AMREX_SPACEDIM] = {"PiUpwDirX", "PiUpwDirY", "PiUpwDirZ"};
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                VisMF::Write(*pi_upw_dir[lev][idim],
                             MultiFabFileFullPrefix(lev, checkpointname, "Level_", names[idim]));
            }
        }
        // ... and the non-advective tendency of (rho theta) of the latest stage, the Q of the
        // constraint of the first projection after the restart
        if (pi_src[lev]) {
            VisMF::Write(*pi_src[lev], MultiFabFileFullPrefix(lev, checkpointname, "Level_", "PiSrc"));
        }

        // Surface momentum and scalar fluxes handed to an ocean model in
        // flux-passing mode. These are computed inside a timestep's RHS rather
        // than carried as state, so after a restart they hold zero until the
        // first advance -- but the coupler packs them for the ocean *before*
        // that advance, which delivers zero wind stress and zero heat flux for a
        // whole ocean step with no diagnostic. They are part of the coupled
        // interface and have to survive the checkpoint.
        //
        // Written only when a coupling driver is attached, so standalone
        // checkpoints are byte-for-byte unchanged. Each field is written
        // separately because diffusion and moisture settings decide which exist;
        // the read side probes for each rather than assuming.
        if (m_driver_has_atm2ocn_coupling) {
            if (!Tau.empty() && Tau[lev][TauType::tau13]) {
                MultiFab tau13(convert(grids[lev],IntVect(1,0,1)),dmap[lev],1,0);
                MultiFab::Copy(tau13,*Tau[lev][TauType::tau13],0,0,1,0);
                VisMF::Write(tau13, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Tau13"));
            }
            if (!Tau.empty() && Tau[lev][TauType::tau23]) {
                MultiFab tau23(convert(grids[lev],IntVect(0,1,1)),dmap[lev],1,0);
                MultiFab::Copy(tau23,*Tau[lev][TauType::tau23],0,0,1,0);
                VisMF::Write(tau23, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Tau23"));
            }
            if (!SFS_hfx3_lev.empty() && SFS_hfx3_lev[lev]) {
                MultiFab hfx3(convert(grids[lev],IntVect(0,0,1)),dmap[lev],1,0);
                MultiFab::Copy(hfx3,*SFS_hfx3_lev[lev],0,0,1,0);
                VisMF::Write(hfx3, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "SFS_hfx3"));
            }
            if (!SFS_q1fx3_lev.empty() && SFS_q1fx3_lev[lev]) {
                MultiFab q1fx3(convert(grids[lev],IntVect(0,0,1)),dmap[lev],1,0);
                MultiFab::Copy(q1fx3,*SFS_q1fx3_lev[lev],0,0,1,0);
                VisMF::Write(q1fx3, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "SFS_q1fx3"));
            }
        }

        // The running sum of the time-averaged velocity.  Its normalizer, t_avg_cnt,
        // goes in the header above; both are needed or the average silently restarts
        // from zero across a checkpoint/restart (issue 3654).
        // NOTE: no ghost cells to strip here, so this is written in place.
        if (solverChoice.time_avg_vel) {
            AMREX_ALWAYS_ASSERT(vel_t_avg[lev] != nullptr);
            VisMF::Write(*vel_t_avg[lev], MultiFabFileFullPrefix(lev, checkpointname, "Level_", "VelTimeAvg"));
        }

        // Face state of the immersed-boundary surface energy balance (no-op unless enabled);
        // read back in init_ibseb() once the face list has been rebuilt from the blanking.
        ibseb_write_checkpoint(checkpointname, lev);

        if (solverChoice.compute_mean_vars) {
            AMREX_ALWAYS_ASSERT(interval_means[lev] != nullptr);
            VisMF::Write(*interval_means[lev],
                         MultiFabFileFullPrefix(lev, checkpointname, "Level_", "IntervalMeans"));
        }

        // Note that we write the ghost cells of the base state (unlike above)
        IntVect ng_base = base_state[lev].nGrowVect();
        int  ncomp_base = base_state[lev].nComp();
        MultiFab base(grids[lev],dmap[lev],ncomp_base,ng_base);
        MultiFab::Copy(base,base_state[lev],0,0,ncomp_base,ng_base);
        VisMF::Write(base, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "BaseState"));

        if (SolverChoice::mesh_type != MeshType::ConstantDz)  {
            // Note that we also write the ghost cells of z_phys_nd
            IntVect ng = z_phys_nd[lev]->nGrowVect();
            MultiFab z_height(convert(grids[lev],IntVect(1,1,1)),dmap[lev],1,ng);
            MultiFab::Copy(z_height,*z_phys_nd[lev],0,0,1,ng);
            VisMF::Write(z_height, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Z_Phys_nd"));
        }

        // We must read and write qmoist with ghost cells because we don't directly impose BCs on these vars
        // Write the moisture model restart variables
        std::vector<int> qmoist_indices;
        std::vector<std::string> qmoist_names;
        micro->Get_Qmoist_Restart_Vars(lev, solverChoice, qmoist_indices, qmoist_names);
        int qmoist_nvar = static_cast<int>(qmoist_indices.size());
        for (int var = 0; var < qmoist_nvar; var++) {
            const int ncomp  = 1;
            IntVect ng_moist = qmoist[lev][qmoist_indices[var]]->nGrowVect();
            MultiFab moist_vars(grids[lev],dmap[lev],ncomp,ng_moist);
            MultiFab::Copy(moist_vars,*(qmoist[lev][qmoist_indices[var]]),0,0,ncomp,ng_moist);
            VisMF::Write(moist_vars, amrex::MultiFabFileFullPrefix(lev, checkpointname, "Level_", qmoist_names[var]));
        }

#if defined(ERF_USE_WINDFARM)
        if(solverChoice.windfarm_type == WindFarmType::Fitch or
           solverChoice.windfarm_type == WindFarmType::EWP or
           solverChoice.windfarm_type == WindFarmType::SimpleAD){
            IntVect ng_turb = Nturb[lev].nGrowVect();
            MultiFab mf_Nturb(grids[lev],dmap[lev],1,ng_turb);
            MultiFab::Copy(mf_Nturb,Nturb[lev],0,0,1,ng_turb);
            VisMF::Write(mf_Nturb, amrex::MultiFabFileFullPrefix(lev, checkpointname, "Level_", "NumTurb"));
        }
#endif

        // The force-restore ground of the surface energy balance
        if (force_restore_land.active()) {
            force_restore_land.write_checkpoint(lev, checkpointname);
        }
        // With RRTMGP driving it, the down fluxes held since RRTMGP's last call
        rrtmgp_land.write_checkpoint(lev, checkpointname);

        // Write the LSM data
        if (solverChoice.lsm_type != LandSurfaceType::None) {
            for (int ivar(0); ivar<lsm_data[lev].size(); ++ivar) {
                BoxArray ba = lsm_data[lev][ivar]->boxArray();
                DistributionMapping dm = lsm_data[lev][ivar]->DistributionMap();
                IntVect ng = lsm_data[lev][ivar]->nGrowVect();
                int nvar   = lsm_data[lev][ivar]->nComp();
                MultiFab lsm_vars(ba,dm,nvar,ng);
                MultiFab::Copy(lsm_vars,*(lsm_data[lev][ivar]),0,0,nvar,ng);
                VisMF::Write(lsm_vars, MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                             erf_checkpoint_lsm_data::file_stem(lsm_data_name, ivar)));
            }
            for (int iflux(0); iflux<lsm_flux[lev].size(); ++iflux) {
                BoxArray ba = lsm_flux[lev][iflux]->boxArray();
                DistributionMapping dm = lsm_flux[lev][iflux]->DistributionMap();
                IntVect ng = lsm_flux[lev][iflux]->nGrowVect();
                int nvar   = lsm_flux[lev][iflux]->nComp();
                MultiFab lsm_vars(ba,dm,nvar,ng);
                MultiFab::Copy(lsm_vars,*(lsm_flux[lev][iflux]),0,0,nvar,ng);
                VisMF::Write(lsm_vars, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "LsmFlux" + std::to_string(iflux)));
            }

            if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                VisMF::Write(*precip[lev],
                             MultiFabFileFullPrefix(lev, checkpointname, "Level_", "SlmPrecip"));
            }

            if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                lsm.WriteCheckpoint(lev, checkpointname);
            } else if (solverChoice.lsm_type == LandSurfaceType::NOAHMP) {
                // Write the full LSM prognostic state (e.g. NoahMP soil/snow/canopy)
                // to chk*/noahmp_restart/Level_<lev>.nc so a restart reproduces a
                // cold-start trajectory bitwise (issue #3255). The LSM model writes
                // its blocks collectively; no-op for models without such state.
                // Create the subdir on rank 0 and barrier before the collective open
                // so no rank races ahead of the directory existing.
                std::string LsmRestartDir(checkpointname + "/noahmp_restart");
                if (ParallelDescriptor::IOProcessor()) {
                    amrex::UtilCreateDirectory(LsmRestartDir, 0755);
                }
                ParallelDescriptor::Barrier();
                lsm.Write_Lsm_Restart(lev, LsmRestartDir);
            }
        }

        // Write the radiation heating rates
        if ((solverChoice.rad_type != RadiationType::None) && (qheating_rates[lev])) {
            int nrad = qheating_rates[lev]->nComp();
            MultiFab mf_rad(grids[lev],dmap[lev],nrad,0);
            MultiFab::Copy(mf_rad,*qheating_rates[lev],0,0,nrad,0);
            VisMF::Write(mf_rad, amrex::MultiFabFileFullPrefix(lev, checkpointname, "Level_", "Qrad"));
        }

        // The lagged microphysical heating (erf.lagged_mp_heating)
        if (mp_preview_at(lev) && mp_heating[lev]) {
            VisMF::Write(*mp_heating[lev], amrex::MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MPHeating"));
        }

        // SHOC's carried state: its turbulence and buoyancy flux from its last call, and the
        // cloud fraction radiation reads before its next one
        if (native_shoc_driver[lev] && native_shoc_driver[lev]->has_carried_state()) {
            MultiFab shoc_carried(grids[lev],dmap[lev],ShocDriver::NumCarried,0);
            ShocDriver::set_carried_state_unknown(shoc_carried);
            native_shoc_driver[lev]->get_carried_state(shoc_carried);
            VisMF::Write(shoc_carried, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "ShocCarried"));
        }

        IntVect ng = mapfac[lev][MapFacType::m_x]->nGrowVect();
        MultiFab mf_m(ba2d[lev],dmap[lev],1,ng);
        MultiFab::Copy(mf_m,*mapfac[lev][MapFacType::m_x],0,0,1,ng);
        VisMF::Write(mf_m, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MapFactor_mx"));

#if 0
        if (MapFacType::m_x != MapFacType::m_y) {
            MultiFab::Copy(mf_m,*mapfac[lev][MapFacType::m_y],0,0,1,ng);
            VisMF::Write(mf_m, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MapFactor_my"));
        }
#endif

        ng = mapfac[lev][MapFacType::u_x]->nGrowVect();
        MultiFab mf_u(convert(ba2d[lev],IntVect(1,0,0)),dmap[lev],1,ng);
        MultiFab::Copy(mf_u,*mapfac[lev][MapFacType::u_x],0,0,1,ng);
        VisMF::Write(mf_u, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MapFactor_ux"));

#if 0
        if (MapFacType::m_x != MapFacType::m_y) {
            MultiFab::Copy(mf_u,*mapfac[lev][MapFacType::u_y],0,0,1,ng);
            VisMF::Write(mf_u, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MapFactor_uy"));
        }
#endif

        ng = mapfac[lev][MapFacType::v_x]->nGrowVect();
        MultiFab mf_v(convert(ba2d[lev],IntVect(0,1,0)),dmap[lev],1,ng);
        MultiFab::Copy(mf_v,*mapfac[lev][MapFacType::v_x],0,0,1,ng);
        VisMF::Write(mf_v, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MapFactor_vx"));

#if 0
        if (MapFacType::m_x != MapFacType::m_y) {
            MultiFab::Copy(mf_v,*mapfac[lev][MapFacType::v_y],0,0,1,ng);
            VisMF::Write(mf_v, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MapFactor_vy"));
        }
#endif

        // Count SurfaceLayer owners (including EB) to determine the state-file prefix
        int n_faces = 0;
        for (OrientationIter oit; oit; ++oit) {
            Orientation ori = oit();
            const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
            if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
                n_faces += 1;
            }
        }

        for (OrientationIter oit; oit; ++oit) {
            Orientation ori = oit();
            if (m_SurfaceLayer[ori])  {
                amrex::Print() << "Writing SurfaceLayer variables at level " << lev << " for face " << ori << std::endl;
                std::string face = "_" + std::to_string(ori);
                // if we only use a single surface layer, don't add the face prefix
                if (n_faces == 1 && static_cast<int>(ori) == Orientation::zlo()) {
                    face = "";
                }

                // These MultiFabs live on a 2D BoxArray for planar terrain but on the full 3D
                // BoxArray (with a z ghost cell) for EB terrain, so we write each one on its own
                // BoxArray -- copying into a hard-wired 2D MultiFab would silently drop everything
                // above k=0 for EB (issue #3560)
                auto write_sl_var = [&] (MultiFab* src, const std::string& name) {
                    VisMF::Write(*src, MultiFabFileFullPrefix(lev, checkpointname, "Level_", name));
                };

                write_sl_var(m_SurfaceLayer[ori]->get_u_star(lev), "Ustar" + face);
                write_sl_var(m_SurfaceLayer[ori]->get_w_star(lev), "Wstar" + face);
                write_sl_var(m_SurfaceLayer[ori]->get_t_star(lev), "Tstar" + face);
                write_sl_var(m_SurfaceLayer[ori]->get_q_star(lev), "Qstar" + face);
                write_sl_var(m_SurfaceLayer[ori]->get_olen(lev)  , "Olen"  + face);
                write_sl_var(m_SurfaceLayer[ori]->get_q_surf(lev), "Qsurf" + face);
                write_sl_var(m_SurfaceLayer[ori]->get_t_surf(lev), "Tsurf" + face);
                write_sl_var(m_SurfaceLayer[ori]->get_pblh(lev)  , "PBLH"  + face);
                write_sl_var(m_SurfaceLayer[ori]->get_z0(lev)    , "Z0"    + face);
                // The exponentially filtered averages behind erf.most.time_average. The
                // region policy carries the filter state in these MultiFabs (the plane and
                // EB policies carry it in the plane averages written to the
                // most_time_average file above), so without them the filter history is lost
                // across a restart and the first update falls back to the instantaneous
                // average.
                //
                // NOTE: we only write these once the filter has been initialized; before
                //       that they hold bogus_large_value, which must never be blended in.
                if (m_SurfaceLayer[ori]->mac_avg_is_initialized(lev)) {
                    for (int iavg(0); iavg < m_SurfaceLayer[ori]->get_num_mac_avg(); ++iavg) {
                        write_sl_var(m_SurfaceLayer[ori]->get_mac_avg_ptr(lev,iavg),
                                     "MOSTAvg" + std::to_string(iavg) + face);
                    }
                }
            }
        }

        // MYNN-EDMF carries el, sh, sm, tsq, qsq, cov and its subgrid clouds between
        // steps, and the PBL height and plume summary per column (the TKE is in cons)
        if (mynnedmf_state[lev] && mynnedmf_state[lev]->initialized()) {
            VisMF::Write(mynnedmf_state[lev]->state(),
                         MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MYNNEDMF_State"));
            VisMF::Write(mynnedmf_state[lev]->columns(),
                         MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MYNNEDMF_Columns"));
        }

        if (sst_lev[lev][0]) {
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab sst_at_t(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                MultiFab::Copy(sst_at_t,*sst_lev[lev][nt],0,0,1,ng);
                VisMF::Write(sst_at_t, MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                                                             "SST_" + std::to_string(nt)));
            }
        }

        if (tsk_lev[lev][0]) {
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab tsk_at_t(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                MultiFab::Copy(tsk_at_t,*tsk_lev[lev][nt],0,0,1,ng);
                VisMF::Write(tsk_at_t, MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                                                             "TSK_" + std::to_string(nt)));
            }
        }

        {
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab lmask_at_t(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                for (MFIter mfi(lmask_at_t); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.growntilebox();
                    Array4<int>  const& src_arr = lmask_lev[lev][nt]->array(mfi);
                    Array4<Real> const& dst_arr = lmask_at_t.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        dst_arr(i,j,k) = Real(src_arr(i,j,k));
                    });
                }
                VisMF::Write(lmask_at_t, MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                                                              "LMASK_" + std::to_string(nt)));

                if (land_type_lev[lev][nt]) {
                    MultiFab ltype_at_t = amrex::ToMultiFab(*land_type_lev[lev][nt]);
                    VisMF::Write(ltype_at_t, MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                                                                    "LANDTYPE_" + std::to_string(nt)));
                }

                if (soil_type_lev[lev][nt]) {
                    MultiFab stype_at_t = amrex::ToMultiFab(*soil_type_lev[lev][nt].get());
                    VisMF::Write(stype_at_t, MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                                                                    "SOILTYPE_" + std::to_string(nt)));
                }
            }

            if (underlying_lmask_lev[lev]) {
                MultiFab underlying_at_t(ba2d[lev], dmap[lev], 1, ng);
                for (MFIter mfi(underlying_at_t); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.growntilebox();
                    Array4<int>  const& src_arr = underlying_lmask_lev[lev]->array(mfi);
                    Array4<Real> const& dst_arr = underlying_at_t.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        dst_arr(i,j,k) = Real(src_arr(i,j,k));
                    });
                }
                VisMF::Write(underlying_at_t,
                             MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                                                    "LMASK_UNDERLYING_0"));
            }
        }

        if (urb_frac_lev[lev][0]) {
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab urbfrac_at_t(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                MultiFab::Copy(urbfrac_at_t,*urb_frac_lev[lev][nt],0,0,1,ng);
                VisMF::Write(urbfrac_at_t, MultiFabFileFullPrefix(lev, checkpointname, "Level_",
                                                                  "URBAN_FRAC_" + std::to_string(nt)));
            }
        }

        IntVect ngv = ng; ngv[2] = 0;

        // Write lat/lon if it exists
        if (lat_m[lev] && lon_m[lev]) {
            amrex::Print() << "Writing Lat/Lon variables at level " << lev << std::endl;
            MultiFab lat(ba2d[lev],dmap[lev],1,ngv);
            MultiFab lon(ba2d[lev],dmap[lev],1,ngv);
            MultiFab::Copy(lat,*lat_m[lev],0,0,1,ngv);
            MultiFab::Copy(lon,*lon_m[lev],0,0,1,ngv);
            VisMF::Write(lat, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "LAT"));
            VisMF::Write(lon, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "LON"));
        }

        // Write sinPhi and cosPhi if it exists (a CustomBinary run has them without NetCDF)
        if (cosPhi_m[lev] && sinPhi_m[lev] && solverChoice.variable_coriolis) {
            amrex::Print() << "Writing Coriolis factors at level " << lev << std::endl;
            MultiFab sphi(ba2d[lev],dmap[lev],1,ngv);
            MultiFab cphi(ba2d[lev],dmap[lev],1,ngv);
            MultiFab::Copy(sphi,*sinPhi_m[lev],0,0,1,ngv);
            MultiFab::Copy(cphi,*cosPhi_m[lev],0,0,1,ngv);
            VisMF::Write(sphi, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "SinPhi"));
            VisMF::Write(cphi, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "CosPhi"));
        }

#ifdef ERF_USE_NETCDF
        if (solverChoice.use_real_bcs && solverChoice.init_type == InitType::WRFInput) {
            if (lev == 0) {
                amrex::Print() << "Writing C1H/C2H/C1F/C2F/RDNW/MUB/PHB variables at level " << lev << std::endl;
                MultiFab tmp1d(ba1d[0],dmap[0],1,0);

                MultiFab::Copy(tmp1d,*wrf_C1H,0,0,1,0);
                VisMF::Write(tmp1d, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "C1H"));

                MultiFab::Copy(tmp1d,*wrf_C2H,0,0,1,0);
                VisMF::Write(tmp1d, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "C2H"));

                MultiFab tmp1d_nd(convert(ba1d[0],IntVect(0,0,1)),dmap[0],1,0);

                MultiFab::Copy(tmp1d_nd,*wrf_C1F,0,0,1,0);
                VisMF::Write(tmp1d_nd, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "C1F"));

                MultiFab::Copy(tmp1d_nd,*wrf_C2F,0,0,1,0);
                VisMF::Write(tmp1d_nd, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "C2F"));

                MultiFab::Copy(tmp1d,*wrf_RDNW,0,0,1,0);
                VisMF::Write(tmp1d, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "RDNW"));

                MultiFab tmp2d(ba2d[0],dmap[0],1,wrf_MUB->nGrowVect());

                MultiFab::Copy(tmp2d,*wrf_MUB,0,0,1,wrf_MUB->nGrowVect());
                VisMF::Write(tmp2d, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "MUB"));

                MultiFab tmp3d(convert(grids[0],IntVect(0,0,1)),dmap[0],1,wrf_PHB->nGrowVect());

                MultiFab::Copy(tmp3d,*wrf_PHB,0,0,1,wrf_PHB->nGrowVect());
                VisMF::Write(tmp3d, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "PHB"));
            }
        }
#endif
    } // for lev

    if (solverChoice.lsm_type == LandSurfaceType::NOAHMP) {
        // Ensure all ranks have finished collective NetCDF writes before rank 0
        // stamps per-payload identity attributes and writes noahmp_restart/Manifest.
        ParallelDescriptor::Barrier();
        std::vector<erf_wrf_nest::NoahmpRestartEntry> manifest_entries;
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (!lsm.Runs_Own_Land_Driver(lev)) { continue; }
            auto lev_entries = lsm.Get_Lsm_Restart_Entries(lev);
            manifest_entries.insert(manifest_entries.end(), lev_entries.begin(), lev_entries.end());
        }
        if (ParallelDescriptor::IOProcessor() && !manifest_entries.empty()) {
            const std::string LsmRestartDir(checkpointname + "/noahmp_restart");
            amrex::UtilCreateDirectory(LsmRestartDir, 0755);
#ifdef ERF_USE_NETCDF
            for (const auto& entry : manifest_entries) {
                const std::string nc_path = LsmRestartDir + "/" + entry.file;
                std::string stamp_err;
                if (!write_noahmp_restart_nc_identity(nc_path, entry, stamp_err)) {
                    amrex::Abort(stamp_err);
                }
            }
#endif
            const std::string ManifestFile(LsmRestartDir + "/Manifest");
            std::ofstream mout(ManifestFile, std::ios::out | std::ios::trunc);
            if (!mout) {
                amrex::Abort("Failed to write Noah-MP restart manifest '" + ManifestFile + "'.");
            }
            mout << erf_wrf_nest::format_noahmp_restart_manifest(manifest_entries);
            mout.close();
        }
        ParallelDescriptor::Barrier();
    }

     // The wrfinput land and soil fields that no land model takes (none for most runs)
     wrf_surface_fields.write_checkpoint(checkpointname, finest_level+1);

    // The maps a level that follows the fire takes its new cells from (erf.regrid_keep_file_maps)
    for (int lev = 1; lev <= finest_level; ++lev) { write_file_maps(lev, checkpointname); }

#ifdef ERF_USE_FIRE
    // The fire: the engine's state (FireEngine::write_checkpoint), then the
    // coupling's lagged fluxes, on the level the fire grid refines
    if (m_fire_coupler) {
        m_fire_coupler->write_checkpoint(checkpointname);
    }
#endif

#ifdef ERF_USE_FLOOD
    // The flood: the engine's state (FloodEngine::write_checkpoint), then the
    // flood grid it belongs to (Level_<lev>/FloodGrid)
    if (m_flood_coupler) {
        m_flood_coupler->write_checkpoint(checkpointname);
    }
#endif

#ifdef ERF_USE_DUST
    // The dust model's own state (DustModel::write_checkpoint), which
    // DustModel::initialize reads back on a restart
    if (m_dust_model) {
        m_dust_model->write_checkpoint(checkpointname);
    }
#endif

#ifdef ERF_USE_MOVING_BODIES
    // The structure model's own state, under checkpointname/<model name>
    if (m_structure_model) {
        m_structure_model->write_checkpoint(checkpointname);
        // and its source on its level, which the coarser levels take at their first step after a restart
        write_structure_coarse_source_checkpoint(checkpointname);
    }
#endif

    if (m_SurfaceModel) {
        m_SurfaceModel->WriteCheckpoint(checkpointname);
    }

    if (solverChoice.if_momentum_ramp_delay > zero || solverChoice.if_momentum_ramp_duration > zero) {
        if (ParallelDescriptor::IOProcessor()) {
            const std::string filename = checkpointname + "/IFMomentumLevelCreationTime";
            std::ofstream output(filename);
            if (!output.good()) { FileOpenFailed(filename); }
            output.precision(17);
            output << if_level_creation_time.size() << '\n';
            for (double creation_time : if_level_creation_time) { output << creation_time << '\n'; }
        }
    }

    // Write zlevels to its own directory and read it as well, similar to bdy data
    if (ParallelDescriptor::IOProcessor()) {
        std::string ZLevelsFileName(checkpointname + "/zlevels");
        std::ofstream ZLevelsFile;
        ZLevelsFile.open(ZLevelsFileName.c_str(), std::ofstream::out   |
                                                  std::ofstream::trunc |
                                                  std::ofstream::binary);
        if(! ZLevelsFile.good()) {
            FileOpenFailed(ZLevelsFileName);
        } else {
            ZLevelsFile.precision(17);

            // Write every level we hold (max_level+1) rather than finest_level+1, so
            // that levels which are not currently active are still restored.
            ZLevelsFile << zlevels_stag.size() << "\n";

            for (int lev = 0; lev < static_cast<int>(zlevels_stag.size()); ++lev) {
                ZLevelsFile << zlevels_stag[lev].size();
                for (int k = 0; k < static_cast<int>(zlevels_stag[lev].size()); ++k) {
                    ZLevelsFile << " " << zlevels_stag[lev][k];
                }
                ZLevelsFile << "\n";
            }

#ifdef ERF_USE_NETCDF
            //
            // The height of the top of the domain that the wrfinput path derived from PH/PHB
            // at level 0.  zlevels_stag does not carry it: with erf.terrain_reconstruction = Average
            // the vertical grid is never rebuilt from z_top, so the two differ there.  A level
            // created from a wrfinput file AFTER a restart -- a nest whose start time has not
            // been reached yet when the checkpoint was written -- builds its terrain from this
            // value, so it has to survive the restart.  Written last so that a checkpoint from
            // before this line simply ends after the per-level data.
            //
            ZLevelsFile << z_top << "\n";

            // The method that built that terrain, so that a restart can say when a level it
            // builds from a file later would be built differently
            ZLevelsFile << amrex::getEnumNameString(solverChoice.terrain_reconstruction) << "\n";
#endif
        }
    }

#ifdef ERF_USE_PARTICLES
   particleData.Checkpoint(checkpointname);
#endif

#if 0
#ifdef ERF_USE_NETCDF
   // Write bdy_data files
   if ( ParallelDescriptor::IOProcessor() &&
        ((solverChoice.init_type==InitType::WRFInput) || (solverChoice.init_type==InitType::Metgrid)) &&
         solverChoice.use_real_bcs )
   {
       // Vector dimensions
       int num_time = bdy_data_xlo.size();
       int num_var  = bdy_data_xlo[0].size();

       // Open header file and write to it
       std::ofstream bdy_h_file(MultiFabFileFullPrefix(0, checkpointname, "Level_", "bdy_H"));
       bdy_h_file << std::setprecision(1) << std::fixed;
       bdy_h_file << num_time << "\n";
       bdy_h_file << num_var  << "\n";
       bdy_h_file << start_bdy_time << "\n";
       bdy_h_file << bdy_time_interval << "\n";
       bdy_h_file << real_width << "\n";
       for (int ivar(0); ivar<num_var; ++ivar) {
           bdy_h_file << bdy_data_xlo[0][ivar].box() << "\n";
           bdy_h_file << bdy_data_xhi[0][ivar].box() << "\n";
           bdy_h_file << bdy_data_ylo[0][ivar].box() << "\n";
           bdy_h_file << bdy_data_yhi[0][ivar].box() << "\n";
       }

       // Open data file and write to it
       std::ofstream bdy_d_file(MultiFabFileFullPrefix(0, checkpointname, "Level_", "bdy_D"));
       for (int itime(0); itime<num_time; ++itime) {
           if (bdy_data_xlo[itime].size() > 0) {
               for (int ivar(0); ivar<num_var; ++ivar) {
                   bdy_data_xlo[itime][ivar].writeOn(bdy_d_file,0,1);
                   bdy_data_xhi[itime][ivar].writeOn(bdy_d_file,0,1);
                   bdy_data_ylo[itime][ivar].writeOn(bdy_d_file,0,1);
                   bdy_data_yhi[itime][ivar].writeOn(bdy_d_file,0,1);
               }
           }
       }
   }
#endif
#endif

    // Write job_info after checkpoint state so the provenance record describes
    // the completed output attempt and can seed a later restart lineage.
    writeJobInfo(checkpointname, erf_provenance::ArtifactType::Checkpoint,
                 istep[0], t_new[0]);

    if (verbose > 0)
    {
        auto dCheckTime = amrex::second() - dCheckTime0;
        ParallelDescriptor::ReduceRealMax(dCheckTime,ParallelDescriptor::IOProcessorNumber());
        amrex::Print() << "Checkpoint write time = " << dCheckTime << " seconds." << '\n';
    }
}

//
// Read one checkpoint MultiFab and deposit it into dst, which may live on different grids.
// See erf_checkpoint::read_checkpoint_multifab for why the source's ghost cells are withheld
// by default; this is that, with the periodicity of level lev.
//
void
ERF::read_checkpoint_mf (MultiFab& dst,
                         const std::string& mf_name,
                         int lev,
                         int scomp, int dcomp, int ncomp,
                         const IntVect& dst_ghosts,
                         bool src_ghosts)
{
    erf_checkpoint::read_checkpoint_multifab(dst, mf_name, scomp, dcomp, ncomp,
                                             dst_ghosts, src_ghosts, geom[lev].periodicity());
}

bool
ERF::read_checkpoint_mf_if_present (MultiFab& dst,
                                    const std::string& mf_name,
                                    int lev,
                                    int scomp, int dcomp, int ncomp,
                                    const IntVect& dst_ghosts,
                                    bool src_ghosts)
{
    if (!erf_checkpoint::file_exists_on_io(mf_name + "_H")) { return false; }
    read_checkpoint_mf(dst, mf_name, lev, scomp, dcomp, ncomp, dst_ghosts, src_ghosts);
    return true;
}

/**
 * Rebuild the precipitation accumulations of a level read from a checkpoint
 * written before precip_accum existed.
 *
 * Such a checkpoint holds rain_accum, snow_accum and graupel_accum but no total.
 * For SAM its rain_accum is rain alone, so the total is the sum of the three.
 * For Morrison, WSM6 and WDM6 its rain_accum is the total, so that becomes
 * precip_accum and rain_accum is what remains of it once the snow and graupel
 * are taken out -- which still holds any cloud water and cloud ice that fell,
 * as the old snow_accum of those schemes still holds the cloud ice.  The sums
 * are taken in liquid-water depth, through each accumulation's own conversion.
 *
 * @param lev AMR level whose qmoist accumulations were just read.
 */
void
ERF::convert_legacy_precip_accumulations (int lev)
{
    const MoistureComponentIndices& mi = solverChoice.moisture_indices;
    if (mi.precip_accum < 0 || mi.rain_accum < 0 || mi.precip_accum == mi.rain_accum) { return; }

    const SurfacePrecipAccumulationSources sources = micro->Get_Surface_Precip_Accumulation_Ptrs(lev);
    // precip_accum is in mm of liquid water, i.e. kg/m^2, where the scheme does not
    // hand it out as a source with its own conversion
    const Real f_total   = surface_precip_has_source(sources.total) ? sources.total.native_to_kg_m2 : Real(1);
    const Real f_rain    = sources.rain.native_to_kg_m2;
    const Real f_snow    = sources.snow.native_to_kg_m2;
    const Real f_graupel = sources.graupel.native_to_kg_m2;

    const MoistureType mtype = solverChoice.moisture_type;
    const bool rain_held_total = (mtype == MoistureType::Morrison) ||
                                 (mtype == MoistureType::Morrison_NoIce) ||
                                 (mtype == MoistureType::WSM6) ||
                                 (mtype == MoistureType::WDM6);

    Warning("Restart checkpoint " + restart_chkfile + " predates precip_accum; rebuilding it at level "
            + std::to_string(lev) + (rain_held_total
            ? " from the old rain_accum, which held the total, and taking the snow and graupel out of rain_accum"
            : " as the sum of rain_accum, snow_accum and graupel_accum"));

    MultiFab& precip_mf = *qmoist[lev][mi.precip_accum];
    MultiFab& rain      = *qmoist[lev][mi.rain_accum];
    const MultiFab* snow    = (mi.snow_accum    >= 0) ? qmoist[lev][mi.snow_accum]    : nullptr;
    const MultiFab* graupel = (mi.graupel_accum >= 0) ? qmoist[lev][mi.graupel_accum] : nullptr;

    for (MFIter mfi(precip_mf); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.fabbox();
        const auto p_arr = precip_mf.array(mfi);
        const auto r_arr = rain.array(mfi);
        const auto s_arr = (snow)    ? snow->const_array(mfi)    : Array4<const Real>{};
        const auto g_arr = (graupel) ? graupel->const_array(mfi) : Array4<const Real>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real frozen = ((s_arr) ? s_arr(i,j,k) * f_snow    : Real(0))
                              + ((g_arr) ? g_arr(i,j,k) * f_graupel : Real(0));
            if (rain_held_total) {
                p_arr(i,j,k) = r_arr(i,j,k);
                r_arr(i,j,k) = amrex::max(Real(0), r_arr(i,j,k) * f_total - frozen) / f_rain;
            } else {
                p_arr(i,j,k) = (r_arr(i,j,k) * f_rain + frozen) / f_total;
            }
        });
    }
}

/**
 * Convert the SST and TSK of a level read from a checkpoint that holds them as potential
 * temperature (contract version 1, or WRFInput without a contract marker) to the absolute
 * temperature they are now kept as, as plan_surface_temperature_migration decided from the
 * provenance of the checkpoint (not from the init type of the restart).
 *
 * InputPressure, for a checkpoint written by a WRFInput run, uses the first init file's PSFC
 * at level 0 and the own-file/parent pressure mapping in legacy_wrfinput_pressure_source at
 * finer levels. mf_PSFC is allocated but not filled on restart; it is filled here so finer
 * levels can inherit pressure and a level whose required pressure cannot be recovered aborts.
 * Fine-level conversion is approximate if RemakeLevel replaced checkpoint temperatures with
 * parent-interpolated potential temperature; the checkpoint carries no per-cell provenance.
 *
 * RestartPressure, for a checkpoint written by a Metgrid run, is approximate: the input
 * pressure is absent. Ground-touching boxes use pressure diagnosed from their ground-state
 * cells; aloft-only boxes use the parent level's ground pressure rather than an elevated
 * stand-in. If the level is later regridded to the ground, its migrated kelvin field is kept
 * and converted by the surface layer at the new local ground pressure.
 *
 * Either way, every cell that holds a finite, positive potential temperature is converted.
 * The land mask, restored before this, decides where the surface layer takes each field, at
 * a level with an SST; at one without, it takes neither (see
 * cst::restart_surface_temperature_use).  A cell where it does not take the field, and that
 * holds no temperature, such as a zero SST over land, is a placeholder, kept as it is.  The
 * restart aborts on a valid cell where the surface layer takes the field that holds no
 * finite, positive potential temperature, and on one that holds such a temperature but has
 * no finite, positive surface pressure to convert it with.
 *
 * @param lev            AMR level whose SST and TSK were just read
 * @param plan           how the SST and TSK of the checkpoint are migrated
 * @param legacy_psfc_ready per level, whether pressure for legacy migration has been populated
 *                          and validated
 */
void
ERF::convert_legacy_surface_temperature (
    int lev,
    const erf_checkpoint_surface_temperature::SurfaceTemperatureMigrationPlan& plan,
    Vector<int>& legacy_psfc_ready)
{
    namespace cst = erf_checkpoint_surface_temperature;

    MultiFab* sst = (!sst_lev[lev].empty()) ? sst_lev[lev][0].get() : nullptr;
    MultiFab* tsk = (!tsk_lev[lev].empty()) ? tsk_lev[lev][0].get() : nullptr;
    const Real rdOcp = solverChoice.rdOcp;
    const Periodicity period = geom[lev].periodicity();
    const std::string level = std::to_string(lev);
    const std::string recorded_by =
        (plan.provenance.origin == cst::ProvenanceOrigin::JobInfo)
            ? "its job_info records that "
            : "erf." + std::string(cst::legacy_init_type_key) + " asserts that ";

    // The surface pressure to convert them with
    const MultiFab* p_sfc = nullptr;

    if (plan.method == cst::SurfaceTemperatureMigration::InputPressure) {
#ifdef ERF_USE_NETCDF
        AMREX_ALWAYS_ASSERT(mf_PSFC[lev]);
        const int num_own_init_files =
            has_own_init_file(lev) ? static_cast<int>(nc_init_file[lev].size()) : 0;

        // Whether an init file after the first, of a finer level that reads its own, had
        // started by the time of the checkpoint, as the binary that wrote the checkpoint timed
        // it: ErrorEst then measured it from the first init file of the coarser level, not from
        // level 0 as it does now, which differs for a level of 2 or more whose parent started
        // late. Without the coarser level's file, it may have
        bool later_init_file_started = false;
        std::string started_file;
        if (lev > 0 && num_own_init_files > 1 && (nc_low_file.empty() || has_own_low_file(lev))) {
            later_init_file_started = true;
            if (has_own_init_file(lev-1) &&
                static_cast<int>(nc_init_file_start[lev].size()) == num_own_init_files &&
                (lev-1 == 0 || !nc_init_file_start[lev-1].empty()))
            {
                // Both measured from the start of level 0 (set_nest_start_times)
                const std::vector<double> start_times(nc_init_file_start[lev].begin(),
                                                      nc_init_file_start[lev].end());
                const double coarser_start = (lev-1 == 0) ? 0.0 : nc_init_file_start[lev-1][0];
                const int started =
                    cst::first_started_later_init_file(start_times, coarser_start, t_new[lev-1]);
                later_init_file_started = (started > 0);
                if (later_init_file_started) {
                    std::ostringstream os;
                    os << nc_init_file[lev][started] << ", after the first, had started by "
                       << "the time of the checkpoint (it starts at t = "
                       << start_times[started] - coarser_start << " s at level " << lev-1
                       << ", and the checkpoint is at t = " << t_new[lev-1] << " s)";
                    started_file = os.str();
                }
            }
        }
        const auto source = cst::legacy_wrfinput_pressure_source(
            lev, num_own_init_files, later_init_file_started, !nc_low_file.empty(),
            has_own_low_file(lev), lev > 0 && legacy_psfc_ready[lev-1] != 0);

        // Seed newly regridded cells and ghost regions from an available parent pressure.
        // The file read below overlays its footprint, as init_from_wrfinput does for fields
        // that were initialized partly from a parent and partly from a level's own file.
        mf_PSFC[lev]->setVal(zero);
        const bool parent_pressure_available = lev > 0 && legacy_psfc_ready[lev-1] != 0;
        if (parent_pressure_available) {
            interp_psfc_from_coarse(lev);
        }
        std::string from;
        if (source == cst::LegacySurfacePressureSource::OwnInitFile) {
            const bool used_p0_fallback =
                read_psfc_from_own_init_file(lev, parent_pressure_available);
            mf_PSFC[lev]->FillBoundary(period);
            from = "the PSFC of " + nc_init_file[lev][0];
            if (used_p0_fallback) {
                from += " (all covered valid PSFC samples read for the level were zero; "
                        "covered cells were replaced by p_0)";
            }
            if (lev > 0 && num_own_init_files > 1) {
                from += ", the first of its " + std::to_string(num_own_init_files) +
                        " init files: none of the others had started by the time of the "
                        "checkpoint, so the run that wrote it read no other";
            }
        } else if (source == cst::LegacySurfacePressureSource::CoarserLevel) {
            from = "the PSFC of level " + std::to_string(lev-1) +
                   ", interpolated, as the level took its SST and TSK from that level";
        }
        if (source != cst::LegacySurfacePressureSource::Unavailable) {
            cst::fill_outside_domain_from_nearest(*mf_PSFC[lev], geom[lev]);
            legacy_psfc_ready[lev] = 1;
        }

        if (!sst && !tsk) { return; }
        if (source == cst::LegacySurfacePressureSource::Unavailable) {
            const std::string why =
                (lev == 0) ? "erf.nc_init_file_0 names no file" :
                !started_file.empty()
                    ? "the level lists " + std::to_string(num_own_init_files) + " init files "
                      "(erf.nc_init_file_" + level + "), and " + started_file + ": the "
                      "run that wrote it may have read that file as well, or regridded the "
                      "level for it, and the checkpoint does not record where the level's "
                      "SST and TSK came from" :
                later_init_file_started
                    ? "the level lists " + std::to_string(num_own_init_files) + " init files "
                      "(erf.nc_init_file_" + level + "), and level " + std::to_string(lev-1) +
                      ", which lists none, cannot tell when they start"
                    : "the level took them from level " + std::to_string(lev-1) +
                      ", whose wrfinput surface pressure was not recovered";
            Abort("Restart checkpoint " + restart_chkfile + " holds the SST and TSK as "
                  "potential temperature, converted by a WRFInput run, but the surface "
                  "pressure they were converted with at level " + level + " cannot be "
                  "recovered: " + why + ". Restart from a checkpoint that holds them as "
                  "absolute temperature (surface-temperature contract version 2), or start "
                  "again from the wrfinput files.");
        }
        p_sfc = mf_PSFC[lev].get();
        if (lev > 0) {
            Warning("Restart checkpoint " + restart_chkfile + " has legacy WRFInput surface "
                    "temperatures at level " + level + ". APPROXIMATE migration: " + from +
                    " is the best available pressure source, but the checkpoint does not "
                    "record whether RemakeLevel replaced some fine values with parent-interpolated "
                    "potential temperature. Pressure-dependent conversion and spatial "
                    "interpolation do not commute, so those cells cannot be recovered exactly.");
        }
        Print() << "Restart checkpoint " << restart_chkfile << " holds the SST and TSK as "
                << "potential temperature, and " << recorded_by << "a WRFInput run converted "
                << "them: pressure recovery at level " << lev << " with " << from << "\n";
#else
        amrex::ignore_unused(legacy_psfc_ready);
        Abort("convert_legacy_surface_temperature: recovering the SST and TSK with the "
              "wrfinput surface pressure needs a build with NetCDF");
#endif
    } else if (plan.method == cst::SurfaceTemperatureMigration::RestartPressure) {
        AMREX_ALWAYS_ASSERT(mf_PSFC[lev]);

        // Diagnose pressure only in boxes that contain the domain's ground plane.  Boxes
        // aloft keep the pressure interpolated from the coarser level; their lowest cell is
        // not a surface-pressure sample.
        const int klo = geom[lev].Domain().smallEnd(2);
        const Real dz = geom[lev].CellSize(2);
        const MultiFab& cons = vars_new[lev][Vars::cons];
        const bool moist = solverChoice.moisture_type != MoistureType::None;
        const bool have_rho_qv = cons.nComp() > RhoQ1_comp;

        mf_PSFC[lev]->setVal(zero);
        if (lev > 0) {
            if (legacy_psfc_ready[lev-1] == 0) {
                Abort("Cannot prepare legacy Metgrid surface pressure at level " + level +
                      ": pressure at parent level " + std::to_string(lev-1) +
                      " was not populated. The restart cannot safely migrate the SST/TSK "
                      "or prepare pressure for this aloft level.");
            }
            IntVect ng = mf_PSFC[lev]->nGrowVect(); ng[2] = 0;
            const IntVect rr2d(refRatio(lev-1)[0], refRatio(lev-1)[1], 1);
            InterpFromCoarseLevel(*mf_PSFC[lev], ng, IntVect(0,0,0),
                                  *mf_PSFC[lev-1], 0, 0, 1,
                                  geom[lev-1], geom[lev], rr2d, &cell_cons_interp,
                                  domain_bcs_type, BCVars::cons_bc);
        }

        BoxList ground_box_list;
        Vector<int> ground_processors;
        Vector<int> ground_source_indices;
        const BoxArray& cons_ba = cons.boxArray();
        Gpu::DeviceScalar<erf_surface_temperature::ConversionFailure>
            d_pressure_fail(erf_surface_temperature::ConversionFailure{});
        auto* pressure_fail = d_pressure_fail.dataPtr();
        for (int ib = 0; ib < cons_ba.size(); ++ib) {
            if (cons_ba[ib].smallEnd(2) != klo) { continue; }
            Box ground_box = ba2d[lev][ib];
            ground_box_list.push_back(ground_box);
            ground_processors.push_back(cons.DistributionMap()[ib]);
            ground_source_indices.push_back(ib);
        }

        if (!ground_box_list.isEmpty()) {
            BoxArray ground_ba(std::move(ground_box_list));
            DistributionMapping ground_dm(std::move(ground_processors));
            MultiFab ground_pressure(ground_ba, ground_dm, 1, 0);
            for (MFIter mfi(ground_pressure); mfi.isValid(); ++mfi) {
                const int source_index = ground_source_indices[mfi.index()];
                const auto p_arr    = ground_pressure.array(mfi);
                const auto cons_arr = cons.const_array(source_index);
                const auto z_arr    = (z_phys_nd[lev])
                    ? z_phys_nd[lev]->const_array(source_index) : Array4<const Real>{};
                const Box bx = mfi.validbox();
                const int source_klo = klo;
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const Real rho = cons_arr(i,j,source_klo,Rho_comp);
                    const Real rho_theta = cons_arr(i,j,source_klo,RhoTheta_comp);
                    const Real rho_qv = (moist && have_rho_qv)
                        ? cons_arr(i,j,source_klo,RhoQ1_comp) : Real(0.0);
                    const Real delta_z = (z_arr)
                        ? Compute_Z_AtCellCenter(i,j,source_klo,z_arr) -
                          Compute_Z_AtWFace(i,j,source_klo,z_arr)
                        : myhalf*dz;
                    const auto ground_pressure =
                        erf_surface_temperature::diagnose_surface_pressure(
                            rho, rho_theta, rho_qv, moist, have_rho_qv, delta_z);
                    if (ground_pressure.error !=
                        erf_surface_temperature::SurfacePressureError::none) {
                        erf_surface_temperature::record_conversion_failure(
                            pressure_fail, true,
                            erf_surface_temperature::conversion_error(ground_pressure.error),
                            i, j, source_klo, rho, rho_theta, rho_qv, Real(0.0),
                            ground_pressure.pressure, delta_z);
                    } else {
                        p_arr(i,j,k) = cst::restart_surface_pressure(
                            true, ground_pressure.pressure, Real(0.0));
                    }
                });
            }
            mf_PSFC[lev]->ParallelCopy(ground_pressure, 0, 0, 1,
                                       IntVect(0), IntVect(0), period);
        }
        Gpu::streamSynchronize();
        erf_surface_temperature::abort_on_conversion_failure(
            "legacy checkpoint surface-pressure recovery", lev,
            d_pressure_fail.dataValue());
        mf_PSFC[lev]->FillBoundary(period);
        cst::fill_outside_domain_from_nearest(*mf_PSFC[lev], geom[lev]);

        // Allocation alone does not make a pressure field ready. Check every valid cell
        // after parent interpolation and any ground-state overwrite, before a descendant
        // is allowed to interpolate from this level.
        Gpu::DeviceScalar<int> d_bad_pressure(0);
        auto* bad_pressure = d_bad_pressure.dataPtr();
        for (MFIter mfi(*mf_PSFC[lev], false); mfi.isValid(); ++mfi) {
            const auto pressure = mf_PSFC[lev]->const_array(mfi);
            ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                if (!amrex::Math::isfinite(pressure(i,j,k)) || pressure(i,j,k) <= Real(0.0)) {
                    Gpu::Atomic::Exch(bad_pressure, 1);
                }
            });
        }
        int any_bad_pressure = d_bad_pressure.dataValue();
        ParallelDescriptor::ReduceIntMax(any_bad_pressure);
        if (any_bad_pressure != 0) {
            Abort("Cannot prepare legacy Metgrid surface pressure at level " + level +
                  ": one or more valid cells have no finite, positive parent or diagnosed "
                  "ground pressure. The restart cannot safely migrate the SST/TSK.");
        }
        legacy_psfc_ready[lev] = 1;

        // A level with no surface arrays still has to prepare pressure for an aloft child.
        if (!sst && !tsk) { return; }

        Warning("Restart checkpoint " + restart_chkfile + " holds the SST and TSK as potential "
                "temperature, and " + recorded_by + "a Metgrid run converted them with the "
                "surface pressure of its input, which a restart does not read. APPROXIMATE "
                "migration at level " + level + ": where this level reaches the ground, use "
                "the restarted ground-state pressure; where it is refined aloft, use the "
                "coarser level's ground pressure. This is the best available pressure "
                "policy, but the input pressure and any regrid history are absent from the "
                "checkpoint, so the original absolute temperature cannot be recovered "
                "exactly.");

        p_sfc = mf_PSFC[lev].get();
    } else {
        return;
    }

    // Where the surface layer takes each of them, by the land mask restored before them.  It
    // takes either only at a level with an SST (SurfaceLayer::update_fluxes).  A finer level
    // without an SST of its own is given its parent's once the levels are restored
    // (Interp2DArrays), so this level has one if it or any coarser level has one in the
    // checkpoint.  With a wrflow file, a restart past its first interval may leave such a
    // level without one (Interp2DArrays makes only the slices from then on); its TSK is then
    // judged as taken, which it is not.
    bool have_sst = false;
    for (int l = 0; l <= lev; ++l) {
        have_sst = have_sst || (!sst_lev[l].empty() && sst_lev[l][0]);
    }
    const iMultiFab* lmask = (!lmask_lev[lev].empty()) ? lmask_lev[lev][0].get() : nullptr;
    const auto use = cst::restart_surface_temperature_use(lmask, have_sst, tsk != nullptr);
    using Source = erf_surface_temperature::SurfaceTemperatureSource;
    for (const auto& [field, source] : {std::pair<MultiFab*, Source>{sst, Source::sst},
                                        std::pair<MultiFab*, Source>{tsk, Source::tsk}}) {
        if (field) {
            const auto fail = cst::potential_to_absolute_temperature(*field, source, use,
                                                                     *p_sfc, rdOcp, period);
            cst::abort_on_legacy_conversion_failure(
                fail, source, "Restart checkpoint " + restart_chkfile + ": converting the " +
                              cst::surface_field_name(source) + " at level " + level +
                              " to absolute temperature");
        }
    }
}

/**
 * ERF function for reading data from a checkpoint file during restart.
 */
void
ERF::ReadCheckpointFile ()
{
    Print() << "Restart from native checkpoint " << restart_chkfile << "\n";

    if (sbm_state_manager) {
        const std::string schema_file = restart_chkfile + "/SBM_Schema";
        if (!erf_checkpoint::file_exists_on_io(schema_file)) {
            Abort("SBM restart is missing required exact-schema file '" + schema_file + "'");
        }
        Vector<char> schema_chars;
        ParallelDescriptor::ReadAndBcastFile(schema_file, schema_chars);
        const std::string persisted_schema(schema_chars.dataPtr());
        const auto& boundaries = sbm_transport->physical_boundaries();
        if (!erf_sbm::restart_schema_matches(sbm_state_manager->layout(), persisted_schema,
                                             boundaries.identity(),
                                             erf_sbm::particle_mixing_schema(
                                                 sbm_transport->particle_mixing(), boundaries,
                                                 sbm_transport->mixing_mesh()))) {
            Abort("SBM restart schema does not exactly match the active spectral layout, "
                  "M3 transport, physical boundary identity and particle mixing");
        }
        if (!boundaries.all_periodic()) {
            const std::string ledger_file = restart_chkfile + "/SBM_BoundaryLedger";
            if (!erf_checkpoint::file_exists_on_io(ledger_file)) {
                Abort("SBM restart is missing its boundary ledger '" + ledger_file + "'");
            }
            Vector<char> ledger_chars;
            ParallelDescriptor::ReadAndBcastFile(ledger_file, ledger_chars);
            erf_sbm::SBMBoundaryLedger ledger;
            std::string reason;
            if (!erf_sbm::SBMBoundaryLedger::parse(std::string(ledger_chars.dataPtr()),
                                                   sbm_state_manager->layout().ncomp(),
                                                   ledger, reason)) {
                Abort("SBM restart boundary ledger is invalid: " + reason);
            }
            sbm_transport->restore_boundary_ledger(ledger);
        }
    }

    const auto provenance_result =
        erf_provenance::read_job_info_file(restart_chkfile + "/job_info");
    if (provenance_result.valid() &&
        provenance_result.record.artifact.artifact_type == erf_provenance::ArtifactType::Checkpoint) {
        execution_provenance = erf_provenance::make_restart_provenance(
            execution_provenance, provenance_result.record, restart_chkfile);
    } else {
        // Provenance is auxiliary metadata. A missing or invalid record must not make
        // a valid physical checkpoint unreadable.
        if (ParallelDescriptor::IOProcessor() && !provenance_warning_emitted) {
            provenance_warning_emitted = true;
            const std::string reason = provenance_result.valid()
                ? "the provenance record has artifact_type=" +
                  std::string(erf_provenance::artifact_type_token(
                      provenance_result.record.artifact.artifact_type)) +
                  ", not checkpoint"
                : provenance_result.diagnostic;
            Warning("Cannot recover provenance from native checkpoint '" +
                    restart_chkfile + "': " + reason +
                    ". ERF will continue with incomplete provenance.");
        }
        const auto failure_status = provenance_result.valid()
            ? erf_provenance::ProvenanceReadStatus::ArtifactTypeMismatch
            : provenance_result.status;
        execution_provenance = erf_provenance::make_incomplete_restart_provenance(
            execution_provenance, failure_status, restart_chkfile);
    }

    // Header
    std::string File(restart_chkfile + "/Header");

    VisMF::IO_Buffer io_buffer(VisMF::GetIOBufferSize());

    Vector<char> fileCharPtr;
    ParallelDescriptor::ReadAndBcastFile(File, fileCharPtr);
    std::string fileCharPtrString(fileCharPtr.dataPtr());
    std::istringstream is(fileCharPtrString, std::istringstream::in);

    std::string line, word;

    int chk_ncomp_cons, chk_ncomp;

    // read in title line
    std::getline(is, line);

    // read in finest_level
    is >> finest_level;
    GotoNextLine(is);

    // How the SST and TSK of the checkpoint are brought to the absolute temperature they are
    // now kept as, from what they hold and the init type that wrote them; decided before any
    // data are read, so that a checkpoint that cannot be migrated is rejected at once
#ifdef ERF_USE_NETCDF
    const bool restart_reads_wrfinput = (solverChoice.init_type == InitType::WRFInput);
#else
    const bool restart_reads_wrfinput = false;
#endif
    const auto surface_temperature_plan =
        erf_checkpoint_surface_temperature::plan_surface_temperature_migration(
            erf_checkpoint_surface_temperature::read_surface_temperature_provenance(
                restart_chkfile, finest_level),
            restart_reads_wrfinput, restart_chkfile);
    if (surface_temperature_plan.method ==
        erf_checkpoint_surface_temperature::SurfaceTemperatureMigration::Reject) {
        Abort(surface_temperature_plan.reason);
    }
    // Per level, whether pressure for legacy migration has been populated and validated.
    // A Metgrid level without surface fields still prepares pressure for its descendants.
    Vector<int> legacy_psfc_ready(finest_level+1, 0);

    // read the number of components
    // for each variable we store

    // conservative, cell-centered vars
    is >> chk_ncomp_cons;
    GotoNextLine(is);

    // x-velocity on faces
    is >> chk_ncomp;
    GotoNextLine(is);
    AMREX_ASSERT(chk_ncomp == 1);

    // y-velocity on faces
    is >> chk_ncomp;
    GotoNextLine(is);
    AMREX_ASSERT(chk_ncomp == 1);

    // z-velocity on faces
    is >> chk_ncomp;
    GotoNextLine(is);
    AMREX_ASSERT(chk_ncomp == 1);

    // read in array of istep
    std::getline(is, line);
    {
        std::istringstream lis(line);
        int i = 0;
        while (lis >> word) {
            istep[i++] = std::stoi(word);
        }
    }
    m_restart_step = istep[0];

    // read in array of dt
    std::getline(is, line);
    {
        std::istringstream lis(line);
        int i = 0;
        while (lis >> word) {
            dt[i++] = std::stod(word);
        }
    }

    // read in array of t_new
    std::getline(is, line);
    {
        std::istringstream lis(line);
        int i = 0;
        while (lis >> word) {
            t_new[i++] = std::stod(word);
        }
    }

    // Read zlevels from its own directory
    // NOTE: This read should occur before MakeNewLevelFromScratch
    {
        std::string ZLevelsFile(restart_chkfile + "/zlevels");
        if (erf_checkpoint::file_exists_on_io(ZLevelsFile)) {
            Vector<char> ZLevelsfileCharPtr;
            ParallelDescriptor::ReadAndBcastFile(ZLevelsFile, ZLevelsfileCharPtr);
            std::string ZLevelsfileCharPtrString(ZLevelsfileCharPtr.dataPtr());
            std::istringstream isz(ZLevelsfileCharPtrString, std::istringstream::in);

            int nlevs_in_chk = 0;
            isz >> nlevs_in_chk;

            for (int lev = 0; lev < nlevs_in_chk; ++lev) {
                int nz_stag = 0;
                isz >> nz_stag;

                Vector<Real> zlevels_from_chk(nz_stag);
                for (int k = 0; k < nz_stag; ++k) {
                    isz >> zlevels_from_chk[k];
                }

                // A checkpoint from a run with more levels than we hold: read past it
                if (lev >= static_cast<int>(zlevels_stag.size())) { continue; }

                if (static_cast<int>(zlevels_stag[lev].size()) != nz_stag) {
                    Print() << "Checkpoint holds " << nz_stag << " staggered z levels at level "
                            << lev << " but this run expects "
                            << zlevels_stag[lev].size() << std::endl;
                    Abort("Cannot restart with a different number of cells in z");
                }

                // A constant-dz checkpoint written before the levels started at
                // geometry.prob_lo[2] holds levels that start at 0; z_phys is rebuilt from
                // the levels on this mesh, so shifting them is all the update it needs
                if (SolverChoice::mesh_type == MeshType::ConstantDz) {
                    const Real shift = geom[lev].ProbLo(2) - zlevels_from_chk[0];
                    if (shift != zero) {
                        Print() << "Shifting the z levels read from the checkpoint at level " << lev
                                << " by " << shift << " so that they start at geometry.prob_lo[2]"
                                << std::endl;
                        for (auto& z : zlevels_from_chk) { z += shift; }
                    }
                }

                zlevels_stag[lev] = zlevels_from_chk;

                // Keep the cell heights consistent with the levels we just read in
                update_stretched_dz(lev, zlevels_stag, stretched_dz_h, stretched_dz_d);
            }

#ifdef ERF_USE_NETCDF
            isz >> z_top;

            // Absent from a checkpoint written before it was stored
            std::string chk_reconstruction;
            if (isz >> chk_reconstruction) {
                std::string const inputs_reconstruction =
                    amrex::getEnumNameString(solverChoice.terrain_reconstruction);
                bool const from_file = solverChoice.init_type == InitType::WRFInput ||
                                       solverChoice.init_type == InitType::Metgrid;
                if (from_file && amrex::toLower(chk_reconstruction) != amrex::toLower(inputs_reconstruction)) {
                    Print() << "WARNING: the terrain in this checkpoint was built with "
                               "erf.terrain_reconstruction = " << amrex::toLower(chk_reconstruction)
                            << ", but the inputs ask for " << amrex::toLower(inputs_reconstruction)
                            << ".  A level built from a file after this restart uses "
                            << amrex::toLower(inputs_reconstruction)
                            << ", so its terrain will not match the levels read from the checkpoint.\n";
                }
            }
#endif
        } // zlevels file exists

#ifdef ERF_USE_NETCDF
        //
        // z_top is only ever computed when level 0 is built from a wrfinput file, which a
        // restart does not do, so without the value just read it would stay at zero and any
        // level created from a wrfinput file later in the run would build a degenerate
        // vertical grid.  Fall back to the top of the level-0 grid for a checkpoint written
        // before z_top was stored; that is exactly z_top unless terrain_reconstruction is
        // Average, in which case the vertical grid was never rebuilt from it and we cannot know.
        //
        if (z_top == zero && !zlevels_stag.empty() && !zlevels_stag[0].empty()) {
            z_top = zlevels_stag[0].back();
            if (solverChoice.init_type == InitType::WRFInput &&
                solverChoice.terrain_reconstruction == NodalTerrainReconstruction::Average) {
                Print() << "WARNING: this checkpoint does not store z_top; falling back to the top "
                           "of the level-0 grid (" << z_top << " m), which with "
                           "erf.terrain_reconstruction = average is not the value the original run used.\n";
            }
        }
#endif
    }

    //
    // Decide the level-0 grids BEFORE building the levels, so the checkpoint is read straight
    // onto the grids this run will use.
    //
    // The alternative -- building the levels on the checkpoint's grids, reading onto those and
    // re-making level 0 afterwards -- is what ERF::restart used to do, and it loses everything
    // the checkpoint carries that RemakeLevel does not explicitly retain, because RemakeLevel
    // rebuilds the level through init_stuff and init_stuff knows nothing about a checkpoint
    // (issue 4225). Landing the data on the final grids removes that whole class of bug: there
    // is no list of fields to keep in step with what the checkpoint holds, because every field
    // is simply read onto the grids it will be used on.
    //
    // The level-0 grids move for two reasons: because the user asked
    // (erf.regrid_level_0_on_restart), or because the checkpoint has fewer level-0 boxes than
    // this run has ranks. A fresh start gives level 0 exactly NProcs() boxes, so the second
    // case is "continued on more ranks than it was written with" -- which is a supported way
    // to restart, not an accident.
    //
    regrid_level_0_on_restart_in_effect = false;
    ba_chkfile.resize(finest_level+1);
    dm_chkfile.resize(finest_level+1);

    for (int lev = 0; lev <= finest_level; ++lev) {
        // read in level 'lev' BoxArray from Header
        BoxArray ba;
        ba.readFrom(is);
        GotoNextLine(is);

        // create a distribution mapping
        DistributionMapping dm { ba, ParallelDescriptor::NProcs() };

        //
        // The grids the checkpoint was written on. Every read below happens on these and is
        // then redistributed onto the grids the level was actually built with, which for
        // lev > 0 and for an unchanged level 0 are the same thing and the copy is local.
        //
        ba_chkfile[lev] = ba;
        dm_chkfile[lev] = dm;

        BoxArray            ba_target = ba;
        DistributionMapping dm_target = dm;

        if (lev == 0 &&
            (regrid_level_0_on_restart || ba.size() < ParallelDescriptor::NProcs()))
        {
            //
            // The grids a fresh start would build.  MakeBaseGrids keeps every box inside the
            // domain when a direction has an odd number of cells (it then does not coarsen
            // that direction before splitting), and it honors amr.no_box_split_dir.
            //
            BoxArray new_ba = MakeBaseGrids();

            if (new_ba != ba) {
                ba_target = new_ba;
                dm_target = DistributionMapping(new_ba);
                regrid_level_0_on_restart_in_effect = true;
                //
                // Not behind verbose: the grids a run continues on are not the grids it was
                // written on, which is worth one line whether or not anyone asked for it --
                // particularly on the automatic branch, where nobody did.
                //
                Print() << "RESTART: reading level 0 onto new grids -- the checkpoint has "
                        << ba.size() << " boxes at level 0 and this run uses "
                        << new_ba.size() << std::endl;
            }
        }

        MakeNewLevelFromScratch (lev, static_cast<Real>(t_new[lev]), ba_target, dm_target);
    }

    //
    // Every component's state is read on the grids in the file and redistributed onto these,
    // including the ones that do their own checkpoint I/O: the land-surface models (the mapped
    // fields below, SLM's own reader, and NoahMP's restart file, which is indexed by global
    // column), two-stream radiation's force-restore state and the SBM spectrum. So a restart
    // whose level-0 grids moved needs nothing refused here (issue 4225), except the fire model.
    //
    if (regrid_level_0_on_restart_in_effect) {
        Vector<std::string> unsupported;

#ifdef ERF_USE_FIRE
        // The fire grid is built from the level's boxes (which must divide by
        // erf.fire.grid_ratio) and its state is read onto them; re-made boxes
        // would trip the grid-ratio check or VisMF's BoxArray check instead.
        // Refused whichever level the fire grid is on: only level 0 is re-made,
        // but no restart of a fire on a finer level with level 0 re-made has
        // been tested. With erf.fire.region the fire grid has boxes of its own,
        // which do not depend on the level's, and the lagged fluxes on the
        // level's boxes are copied onto the new ones (FireCoupler::read_checkpoint).
        if (m_fire_coupler && m_fire_coupler->params().region.empty()) {
            unsupported.push_back("the fire model without erf.fire.region (its fire grid is built "
                                  "from the run's level boxes and its state is still read onto them; "
                                  "refused whichever level the fire grid is on)");
        }
#endif
#ifdef ERF_USE_FLOOD
        // As for the fire: the flood grid is built from the level's boxes and
        // the engine's state is read onto them.
        if (m_flood_coupler) {
            unsupported.push_back("the flood coupling (its flood grid is built from the run's level "
                                  "boxes and the engine's state is read onto them; refused whichever "
                                  "level the flood grid is on)");
        }
#endif

        if (!unsupported.empty()) {
            std::string msg("Restarting with the level-0 grids re-made -- which happens when "
                            "erf.regrid_level_0_on_restart is set, or when the restart runs on "
                            "more ranks than the checkpoint has level-0 boxes -- is not yet "
                            "supported together with:");
            for (const auto& item : unsupported) { msg += "\n  - " + item; }
            msg += "\n\nRestart on the same number of ranks the checkpoint was written with, "
                   "so that level 0 keeps its grids";
            if (regrid_level_0_on_restart) {
                msg += ", or drop erf.regrid_level_0_on_restart";
            }
            msg += ". See ERF issue 4225.";
            Abort(msg);
        }
    }

    if (solverChoice.if_momentum_ramp_delay > zero || solverChoice.if_momentum_ramp_duration > zero) {
        const std::string filename = restart_chkfile + "/IFMomentumLevelCreationTime";
        if (FileExists(filename)) {
            Vector<char> chars;
            ParallelDescriptor::ReadAndBcastFile(filename, chars);
            std::istringstream input(std::string(chars.dataPtr()));
            int count = 0;
            input >> count;
            if (count != static_cast<int>(if_level_creation_time.size())) {
                Abort("Invalid level count in " + filename);
            }
            for (double& creation_time : if_level_creation_time) {
                if (!(input >> creation_time)) { Abort("Invalid creation time in " + filename); }
            }
        } else {
            // Older checkpoints have no ramp state. Their existing levels have already
            // been running without this ramp; keep their drag fully active.
            for (int lev = 0; lev <= finest_level; ++lev) {
                if_level_creation_time[lev] = t_new[lev] -
                    solverChoice.if_momentum_ramp_delay - solverChoice.if_momentum_ramp_duration;
            }
            Print() << "NOTE: restart checkpoint has no immersed momentum ramp state; "
                       "existing levels retain full building drag.\n";
        }
    }

    // read in array of t_avg_cnt
    //
    // NOTE: this must come after the loop above, because MakeNewLevelFromScratch ->
    //       init_stuff zeroes the time-averaging state for each level it builds.
    //       An older checkpoint has nothing here, in which case we leave those zeros
    //       in place and the average simply starts over.
    if (solverChoice.time_avg_vel) {
        std::getline(is, line);
        std::istringstream lis(line);
        int i = 0;
        while ((i < t_avg_cnt.size()) && (lis >> word)) {
            t_avg_cnt[i++] = std::stod(word);
        }
        if (i == 0) {
            amrex::Print() << "NOTE: this checkpoint predates time-averaged velocity being "
                              "checkpointed; the running average of velocity will start over"
                           << std::endl;
        }
    }

    if (solverChoice.compute_mean_vars) {
        const std::string metadata_name(restart_chkfile + "/IntervalMeansHeader");
        if (!erf_checkpoint::file_exists_on_io(metadata_name)) {
            for (int lev = 0; lev <= finest_level; ++lev) {
                AMREX_ALWAYS_ASSERT(interval_means[lev] != nullptr);
                interval_means[lev]->setVal(zero);
                t_mean_cnt[lev] = 0.0;
            }
            // A legacy checkpoint has no interval-mean metadata.  Keep the
            // safe empty-window fallback, but do not schedule a time reset a
            // second time when the checkpoint was written after its threshold.
            mean_vars_time_reset_done = erf_interval_means::legacy_reset_done(
                solverChoice.mean_vars_reset_mode == "time", t_new[0],
                static_cast<double>(solverChoice.mean_vars_reset_time));
            if (ParallelDescriptor::IOProcessor()) {
                amrex::Print() << "WARNING: legacy checkpoint without interval-mean state; "
                                  "the averaging window starts empty.\n";
            }
        } else {
            Vector<char> metadata_chars;
            ParallelDescriptor::ReadAndBcastFile(metadata_name, metadata_chars);
            std::istringstream metadata(std::string(metadata_chars.dataPtr()),
                                        std::istringstream::in);
            erf_interval_means::Metadata parsed_metadata;
            std::string metadata_error;
            if (!erf_interval_means::parse_metadata(
                    metadata, parsed_metadata, metadata_error)) {
                Abort("Invalid interval-mean checkpoint metadata in '" + metadata_name +
                      "': " + metadata_error);
            }
            //
            // Validate against the grids the checkpoint was WRITTEN on, not the ones this run
            // will use: level 0's may have been re-decomposed when the levels were built, and
            // the metadata records what was written.
            //
            const std::string validation_error = erf_interval_means::validate_metadata(
                parsed_metadata, finest_level + 1, 10, ba_chkfile);
            if (!validation_error.empty()) {
                Abort(validation_error + " in '" + metadata_name + "'");
            }

            mean_vars_time_reset_done = erf_interval_means::global_reset_done(parsed_metadata);
            for (int lev = 0; lev <= finest_level; ++lev) {
                const auto& level_metadata = parsed_metadata.level[lev];

                const std::string mf_name =
                    MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "IntervalMeans");
                if (!erf_checkpoint::file_exists_on_io(mf_name + "_H")) {
                    Abort("Interval-mean metadata exists but data is missing for level " +
                          std::to_string(lev));
                }
                AMREX_ALWAYS_ASSERT(interval_means[lev] != nullptr);
                read_checkpoint_mf(*interval_means[lev], mf_name, lev,
                                   0, 0, interval_means[lev]->nComp(), IntVect(0));
                t_mean_cnt[lev] = level_metadata.accumulation_count;
            }
        }
    }

    // ncomp is only valid after we MakeNewLevelFromScratch (asks micro how many vars)
    // NOTE: Data is written over ncomp, so check that we match the header file
    int ncomp_cons = vars_new[0][Vars::cons].nComp();

    if (sbm_state_manager) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(chk_ncomp_cons == ncomp_cons,
            "SBM restart requires an exact compact core component count");
    }

    // The passive-scalar block of the writer (ScalarLayout): a different
    // NSCALARS means a build with or without the fire coupling's smoke scalar,
    // or with another number of dust scalars, whose components would be read
    // shifted. Read on the IO rank and
    // broadcast, so every rank takes the same decision. A checkpoint without
    // the file was written before it was recorded, so with one passive scalar.
    {
        int nsc = -1;
        if (ParallelDescriptor::IOProcessor()) {
            std::ifstream layout(restart_chkfile + "/ScalarLayout");
            std::string key; int n = -1;
            if (layout >> key >> n && key == "nscalars") { nsc = n; }
        }
        ParallelDescriptor::Bcast(&nsc, 1, ParallelDescriptor::IOProcessorNumber());
        const bool recorded = (nsc >= 0);
        if (!recorded) { nsc = 1; }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nsc == NSCALARS,
            ("Checkpoint " + restart_chkfile + " was written with " + std::to_string(nsc)
             + " passive scalar(s)" + (recorded ? "" : " (it records no scalar layout, so it predates the"
             " fire coupling's smoke scalar)") + " but this build has " + std::to_string(NSCALARS)
             + " (ERF_USE_FIRE adds the smoke scalar, ERF_ENABLE_DUST adds ERF_NUM_DUST_SCALARS dust scalars);"
             " restart with a build configured like the one that wrote it").c_str());
    }

    // The moisture tag sets of the writer (MoistureTagLayout, absent without tags) must be ours
    MoistureTags::check_checkpoint_layout(restart_chkfile, moisture_tags.get());

    // NOTE: QKE was removed so this is for backward compatibility
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE((chk_ncomp_cons==ncomp_cons) || ((chk_ncomp_cons-1)==ncomp_cons),
        ("Checkpoint has " + std::to_string(chk_ncomp_cons) + " conserved components, this build "
         + std::to_string(ncomp_cons) + ": was it written by a build with other modules (fire, dust, moisture)?").c_str());
    //
    // See if we have a written separate file that tells how many components and how many ghost cells
    // we have of the base state
    //
    // If we can't find the file, then set the number of components to the original number = 3
    //
    int ncomp_base_to_read = 3;
    IntVect ng_base = IntVect{1};
    {
         std::string BaseStateFile(restart_chkfile + "/num_base_state_comps");

         if (erf_checkpoint::file_exists_on_io(BaseStateFile))
         {
             Vector<char> BaseStatefileCharPtr;
             ParallelDescriptor::ReadAndBcastFile(BaseStateFile, BaseStatefileCharPtr);
             std::string BaseStatefileCharPtrString(BaseStatefileCharPtr.dataPtr());

             // We set this to the default value of 3 but allow it be larger if th0 and qv0 were written
             std::istringstream isb(BaseStatefileCharPtrString, std::istringstream::in);
             isb >> ncomp_base_to_read;
             isb >> ng_base;
         }
    }

    // read in the MultiFab data
    for (int lev = 0; lev <= finest_level; ++lev)
    {
        // NOTE: For backward compatibility (chk file has QKE)
        if ((chk_ncomp_cons-1)==ncomp_cons) {
            MultiFab cons(ba_chkfile[lev],dm_chkfile[lev],chk_ncomp_cons,0);
            VisMF::Read(cons, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Cell"));

            // Copy up to RhoKE_comp
            vars_new[lev][Vars::cons].ParallelCopy(cons,0,0,(RhoKE_comp+1),IntVect(0),IntVect(0));

            // Only if we have a PBL model do we need to copy QKE is src to KE in dst
            if ( (solverChoice.turbChoice[lev].pbl_type == PBLType::MYNN25) ||
                 (solverChoice.turbChoice[lev].pbl_type == PBLType::MYNNEDMF) ) {
                vars_new[lev][Vars::cons].ParallelCopy(cons,(RhoKE_comp+1),RhoKE_comp,1,IntVect(0),IntVect(0));
                vars_new[lev][Vars::cons].mult(myhalf,RhoKE_comp,1,0);
            }

            // Copy other components
            int ncomp_remainder = ncomp_cons - (RhoKE_comp + 1);
            vars_new[lev][Vars::cons].ParallelCopy(cons,(RhoKE_comp+2),(RhoKE_comp+1),ncomp_remainder,IntVect(0),IntVect(0));

            vars_new[lev][Vars::cons].setBndry(bogus_large_value);
        } else {
            MultiFab cons(ba_chkfile[lev],dm_chkfile[lev],ncomp_cons,0);
            VisMF::Read(cons, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Cell"));
            vars_new[lev][Vars::cons].ParallelCopy(cons,0,0,ncomp_cons,IntVect(0),IntVect(0));
            vars_new[lev][Vars::cons].setBndry(bogus_large_value);
        }

        if (mynnedmf_state[lev]) {
            const std::string st_file  = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MYNNEDMF_State");
            const std::string col_file = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MYNNEDMF_Columns");
            if (FileExists(st_file + "_H") && FileExists(col_file + "_H")) {
                MultiFab st_chk, col_chk;
                VisMF::Read(st_chk, st_file);
                VisMF::Read(col_chk, col_file);
                mynnedmf_state[lev]->restore(vars_new[lev][Vars::cons].boxArray(),
                                             vars_new[lev][Vars::cons].DistributionMap(),
                                             st_chk, col_chk);
            } else {
                amrex::Print() << "NOTE: this checkpoint does not carry the MYNN-EDMF state at level "
                               << lev << "; it will be initialized afresh" << std::endl;
            }
        }

        if (sbm_state_manager) {
            const std::string spectrum_file =
                MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "SBMSpectrum");
            if (!erf_checkpoint::file_exists_on_io(spectrum_file + "_H")) {
                Abort("SBM restart is missing authoritative spectrum for level " + std::to_string(lev));
            }
            auto& spectrum = sbm_state_manager->new_state_for_initialization(lev);
            // Read on the grids in the file and redistributed onto the grids the run uses.
            // The checkpoint writes the spectrum with its ghost cells and an ordinary restart
            // has always restored those, so the halo is offered too.
            read_checkpoint_mf(spectrum, spectrum_file, lev, 0, 0, spectrum.nComp(),
                               spectrum.nGrowVect(), /*src_ghosts=*/true);
            std::string state_diagnostic;
            if (!erf_sbm::authoritative_state_admissible(
                    spectrum, sbm_state_manager->layout(), lev, &state_diagnostic)) {
                Abort(state_diagnostic);
            }
            const int qc = solverChoice.moisture_indices.qc;
            const int qr = solverChoice.moisture_indices.qr;
            const erf_sbm::SBMBulkProjection projection(sbm_state_manager->layout());
            if (!erf_sbm::restart_projection_matches(
                    spectrum, vars_new[lev][Vars::cons], projection, qc, qr)) {
                Abort("SBM restart compact qc/qr do not match the persisted authoritative spectrum");
            }
            // Compact fields are overwritten only after their persisted values
            // have passed the consistency check above.
            sbm_state_manager->project_to_core(lev, vars_new[lev][Vars::cons], qc, qr);
        }

        MultiFab xvel(convert(ba_chkfile[lev],IntVect(1,0,0)),dm_chkfile[lev],1,0);
        VisMF::Read(xvel, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "XFace"));
        vars_new[lev][Vars::xvel].ParallelCopy(xvel,0,0,1,IntVect(0),IntVect(0));
        vars_new[lev][Vars::xvel].setBndry(bogus_large_value);

        MultiFab yvel(convert(ba_chkfile[lev],IntVect(0,1,0)),dm_chkfile[lev],1,0);
        VisMF::Read(yvel, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "YFace"));
        vars_new[lev][Vars::yvel].ParallelCopy(yvel,0,0,1,IntVect(0),IntVect(0));
        vars_new[lev][Vars::yvel].setBndry(bogus_large_value);

        MultiFab zvel(convert(ba_chkfile[lev],IntVect(0,0,1)),dm_chkfile[lev],1,0);
        VisMF::Read(zvel, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "ZFace"));
        vars_new[lev][Vars::zvel].ParallelCopy(zvel,0,0,1,IntVect(0),IntVect(0));
        vars_new[lev][Vars::zvel].setBndry(bogus_large_value);

        if (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) {
            MultiFab ppinc(ba_chkfile[lev],dm_chkfile[lev],1,0);
            VisMF::Read(ppinc, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "PP_Inc"));
            pp_inc[lev].ParallelCopy(ppinc,0,0,1,IntVect(0),IntVect(0));
            pp_inc[lev].FillBoundary(geom[lev].periodicity());

            MultiFab gpx(convert(ba_chkfile[lev],IntVect(1,0,0)),dm_chkfile[lev],1,0);
            VisMF::Read(gpx, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Gpx"));
            gradp[lev][GpVars::gpx].ParallelCopy(gpx,0,0,1,IntVect(0),IntVect(0));
            gradp[lev][GpVars::gpx].FillBoundary(geom[lev].periodicity());

            MultiFab gpy(convert(ba_chkfile[lev],IntVect(0,1,0)),dm_chkfile[lev],1,0);
            VisMF::Read(gpy, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Gpy"));
            gradp[lev][GpVars::gpy].ParallelCopy(gpy,0,0,1,IntVect(0),IntVect(0));
            gradp[lev][GpVars::gpy].FillBoundary(geom[lev].periodicity());

            MultiFab gpz(convert(ba_chkfile[lev],IntVect(0,0,1)),dm_chkfile[lev],1,0);
            VisMF::Read(gpz, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Gpz"));
            gradp[lev][GpVars::gpz].ParallelCopy(gpz,0,0,1,IntVect(0),IntVect(0));
            gradp[lev][GpVars::gpz].FillBoundary(geom[lev].periodicity());
        }

        // Pseudo-incompressible: the upwind direction of the latest projection (see the write
        // above).  A checkpoint without it leaves the direction zero, the centered blend, for the
        // first stage, so (rho theta) can depart from rho0 theta0 by the upwind correction there.
        if (solverChoice.compressibility_type[lev] == CompressibilityType::PseudoIncompressible &&
            solverChoice.terrain_type != TerrainType::EB) {
            define_pi_upw_dir(lev);
            const char* names[AMREX_SPACEDIM] = {"PiUpwDirX", "PiUpwDirY", "PiUpwDirZ"};
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                if (!read_checkpoint_mf_if_present(*pi_upw_dir[lev][idim],
                                                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", names[idim]),
                                                   lev, 0, 0, 1, IntVect(0), false)) {
                    amrex::Print() << "WARNING: checkpoint has no " << names[idim] << " at level " << lev
                                   << "; the pseudo-incompressible upwind direction starts centered" << std::endl;
                }
            }
            pi_src[lev] = std::make_unique<MultiFab>(grids[lev], dmap[lev], 1, 0);
            pi_src[lev]->setVal(zero);
            if (!read_checkpoint_mf_if_present(*pi_src[lev],
                                               MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "PiSrc"),
                                               lev, 0, 0, 1, IntVect(0), false)) {
                amrex::Print() << "WARNING: checkpoint has no PiSrc at level " << lev
                               << "; the first pseudo-incompressible projection takes Q = 0" << std::endl;
            }
        }

        // Restore the surface fluxes an ocean model is driven by in flux-passing
        // mode. Without this they are zero until the first advance, and the
        // coupler packs them before that happens. See the matching write above.
        //
        // Absent from checkpoints written before this landed, and from any
        // written by an uncoupled run, so each is probed rather than assumed.
        // Missing means the ocean gets zero forcing for its first step, which is
        // silent and wrong, so say so rather than leaving it to be discovered in
        // the results.
        if (m_driver_has_atm2ocn_coupling) {
            bool restored_any = false;
            bool missing_any  = false;

            auto read_if_present = [&] (MultiFab* dst, const char* tag, const IntVect& ixtype)
            {
                if (dst == nullptr) { return; }
                const std::string name =
                    MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", tag);
                if (erf_checkpoint::file_exists_on_io(name + "_H")) {
                    MultiFab tmp(convert(ba_chkfile[lev],ixtype),dm_chkfile[lev],1,0);
                    VisMF::Read(tmp, name);
                    dst->ParallelCopy(tmp,0,0,1,IntVect(0),IntVect(0));
                    dst->FillBoundary(geom[lev].periodicity());
                    restored_any = true;
                } else {
                    missing_any = true;
                }
            };

            read_if_present(Tau.empty() ? nullptr : Tau[lev][TauType::tau13].get(),
                            "Tau13", IntVect(1,0,1));
            read_if_present(Tau.empty() ? nullptr : Tau[lev][TauType::tau23].get(),
                            "Tau23", IntVect(0,1,1));
            read_if_present(SFS_hfx3_lev.empty() ? nullptr : SFS_hfx3_lev[lev].get(),
                            "SFS_hfx3", IntVect(0,0,1));
            read_if_present(SFS_q1fx3_lev.empty() ? nullptr : SFS_q1fx3_lev[lev].get(),
                            "SFS_q1fx3", IntVect(0,0,1));

            if (missing_any && !restored_any) {
                amrex::Print() << "WARNING: restart checkpoint carries no surface fluxes "
                               << "for level " << lev << ". In flux-passing coupled mode "
                               << "the ocean will be driven by zero wind stress and zero "
                               << "heat flux until the first atmosphere advance. Re-run "
                               << "from a checkpoint written with flux output, or expect "
                               << "the first ocean step to be unforced." << std::endl;
            }
        }

        // Restore the running sum of the time-averaged velocity (issue 3654).  Older
        // checkpoints do not carry it; in that case keep the zeros that init_stuff set
        // and drop this level's counter to match, so the average restarts consistently.
        if (solverChoice.time_avg_vel) {
            AMREX_ALWAYS_ASSERT(vel_t_avg[lev] != nullptr);
            const std::string vta_name =
                MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "VelTimeAvg");
            if (read_checkpoint_mf_if_present(*vel_t_avg[lev], vta_name, lev,
                                              0, 0, vel_t_avg[lev]->nComp(), IntVect(0))) {
                // restored
            } else {
                vel_t_avg[lev]->setVal(0.0);
                t_avg_cnt[lev] = 0.0;
            }
        }

        // Note that we read the ghost cells of the base state (unlike above)

        // The original base state only had 3 components and 1 ghost cell -- we read this
        // here to be consistent with the old style
        //
        // src_ghosts: the base state is written WITH its halo and FillBoundary'd before the
        // write, so those cells are real data rather than the stale values a state array's
        // halo holds. The exterior halo in particular cannot be rebuilt from valid cells.
        //
        read_checkpoint_mf(base_state[lev],
                           MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "BaseState"),
                           lev, 0, 0, ncomp_base_to_read, ng_base, /*src_ghosts=*/true);

        // Create theta0 from p0, rh0
        if (ncomp_base_to_read < 4) {
            for (MFIter mfi(base_state[lev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                // We only compute theta_0 on valid cells since we will impose domain BC's after restart
                const Box& bx = mfi.tilebox();
                Array4<Real> const& fab = base_state[lev].array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    fab(i,j,k,BaseState::th0_comp) = getRhoThetagivenP(fab(i,j,k,BaseState::p0_comp))
                                                     / fab(i,j,k,BaseState::r0_comp);
                });
            }
        }
        // Default theta0 to 0
        if (ncomp_base_to_read < 5) {
            for (MFIter mfi(base_state[lev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                // We only compute theta_0 on valid cells since we will impose domain BC's after restart
                const Box& bx = mfi.tilebox();
                Array4<Real> const& fab = base_state[lev].array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    fab(i,j,k,BaseState::qv0_comp) = zero;
                });
            }
        }
        base_state[lev].FillBoundary(geom[lev].periodicity());

        if (SolverChoice::mesh_type != MeshType::ConstantDz)  {
            // Note that we also read the ghost cells of z_phys_nd
            //
            // src_ghosts: the terrain heights are written with their halo and the halo is
            // meaningful -- below the ground and outside the lateral boundaries it is what
            // make_terrain_fitted_coords put there, and nothing downstream rebuilds it from
            // the valid cells. Boxes must agree about those cells or a refined level, which
            // interpolates from them, depends on the decomposition
            // (see Terrain2Lev_Hill_BoxParity).
            //
            // Only the lateral periodicity, as make_terrain_fitted_coords syncs them: in a
            // domain also periodic in z, the top node of a column is the image of the bottom
            // one but its height is not, and where the grids moved a periodic copy would give
            // the top node the bottom's height and the top cell a negative thickness.
            //
            IntVect ng = z_phys_nd[lev]->nGrowVect();
            erf_checkpoint::read_checkpoint_multifab(
                *z_phys_nd[lev], MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Z_Phys_nd"),
                0, 0, 1, ng, /*src_ghosts=*/true, erf_checkpoint::lateral_periodicity(geom[lev]));
            update_terrain_arrays(lev);

            // update_terrain_arrays made z_phys_cc from the nodes; a nested base state needs the
            //    heights that hold it in balance.  They are placed by rebuilding it, which gives
            //    the base state the checkpoint holds (it depends only on the level's columns)
            if (nested_base_state(lev)) {
                build_nested_base_state(lev, base_state[lev]);
            }

#if 0
            if ( (solverChoice.init_type != InitType::WRFInput) && (solverChoice.init_type != InitType::Metgrid) ) {
                check_mesh_type(lev);
            }
#endif
        } else {
            // z_phys_nd keeps the heights init_stuff gave it, but z_sfc_nd is made from it only here
            update_zsfc_nd(lev);

            // As above, for a nested base state on a flat ConstantDz mesh
            if (nested_base_state(lev)) {
                build_nested_base_state(lev, base_state[lev]);
            }
        }

        // Level creation may initially see placeholder metric fields. Rebuild
        // M3's cached cell measure only after this level's
        // checkpoint geometry and terrain arrays have been restored.
        if (sbm_transport) {
            AMREX_ALWAYS_ASSERT(sbm_transport->is_defined(lev));
            AMREX_ALWAYS_ASSERT(detJ_cc[lev] != nullptr);
            AMREX_ALWAYS_ASSERT(mapfac[lev][MapFacType::m_x] != nullptr);
            AMREX_ALWAYS_ASSERT(mapfac[lev][MapFacType::m_y] != nullptr);
            std::string diagnostic;
            if (!sbm_transport->rebuild_static_measure(
                    lev, *detJ_cc[lev], *mapfac[lev][MapFacType::m_x],
                    *mapfac[lev][MapFacType::m_y], diagnostic)) {
                amrex::Abort("SBM M3 restart mapped measure: " + diagnostic);
            }
            if (!sbm_transport->admit_terrain_geometry(lev, *z_phys_nd[lev], diagnostic)) {
                amrex::Abort(diagnostic);
            }
        }

        // The min dz the microphysics sizes its sedimentation substeps with, for
        // every mesh type as init_zphys does on a fresh start. Set only on fitted
        // meshes before, so a restart on a constant-dz mesh left Kessler's (and
        // SAM's, Morrison's) dzmin uninitialized and the substep count unbounded:
        // the first restarted step of a raining run never finished.
        {
            Real dzmin = get_dzmin_terrain(*z_phys_nd[lev]);
            micro->Set_dzmin(lev, dzmin);
        }

        // Read in the moisture model restart variables
        std::vector<int> qmoist_indices;
        std::vector<std::string> qmoist_names;
        micro->Get_Qmoist_Restart_Vars(lev, solverChoice, qmoist_indices, qmoist_names);
        int qmoist_nvar = static_cast<int>(qmoist_indices.size());
        // a super-droplet checkpoint written before the accumulators were kept lacks them
        const bool sdm = (solverChoice.moisture_type == MoistureType::SuperDroplets);
        bool precip_accum_missing = false;
        for (int var = 0; var < qmoist_nvar; var++) {
            const int ncomp  = 1;
            IntVect ng_moist = qmoist[lev][qmoist_indices[var]]->nGrowVect();
            const std::string qmoist_file =
                amrex::MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", qmoist_names[var]);
            if (sdm) {
                if (!read_checkpoint_mf_if_present(*(qmoist[lev][qmoist_indices[var]]), qmoist_file,
                                                   lev, 0, 0, ncomp, ng_moist, /*src_ghosts=*/true)) {
                    Warning("Restart checkpoint " + restart_chkfile + " has no " + qmoist_names[var]
                            + " at level " + std::to_string(lev) + "; it starts from zero");
                }
            } else if (qmoist_names[var] == "PrecipAccum") {
                // Checkpoints written before the precipitation total was kept separately
                // have no such file; it is rebuilt from the others below
                precip_accum_missing = !read_checkpoint_mf_if_present(*(qmoist[lev][qmoist_indices[var]]),
                                                                      qmoist_file, lev, 0, 0, ncomp,
                                                                      ng_moist, /*src_ghosts=*/true);
            } else {
                read_checkpoint_mf(*(qmoist[lev][qmoist_indices[var]]), qmoist_file,
                                   lev, 0, 0, ncomp, ng_moist, /*src_ghosts=*/true);
            }
        }
        if (precip_accum_missing) {
            convert_legacy_precip_accumulations(lev);
        }

#if defined(ERF_USE_WINDFARM)
        if(solverChoice.windfarm_type == WindFarmType::Fitch or
           solverChoice.windfarm_type == WindFarmType::EWP or
           solverChoice.windfarm_type == WindFarmType::SimpleAD){
            IntVect ng = Nturb[lev].nGrowVect();
            read_checkpoint_mf(Nturb[lev],
                               amrex::MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "NumTurb"),
                               lev, 0, 0, 1, ng, /*src_ghosts=*/true);
        }
#endif

        // Read the LSM data
        if (solverChoice.lsm_type != LandSurfaceType::None) {
            amrex::Print() << "Reading LSM variables" << std::endl;
            //
            // Each of these is read on the grids in the file and redistributed onto the grids
            // the run uses. The checkpoint writes them with their ghost cells and an ordinary
            // restart has always restored those, so the halo is offered too (the valid cells
            // are laid over it where the grids moved).
            //
            for (int ivar(0); ivar<lsm_data[lev].size(); ++ivar) {
                MultiFab& dst = *(lsm_data[lev][ivar]);
                const std::string lsm_file = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                    erf_checkpoint_lsm_data::file_stem(lsm_data_name, ivar));
                if (erf_checkpoint_lsm_data::may_be_absent(lsm_data_name, ivar)) {
                    // Absent from a checkpoint that predates the field: keep its initial values.
                    read_checkpoint_mf_if_present(dst, lsm_file, lev, 0, 0, dst.nComp(),
                                                  dst.nGrowVect(), /*src_ghosts=*/true);
                } else {
                    read_checkpoint_mf(dst, lsm_file, lev, 0, 0, dst.nComp(),
                                       dst.nGrowVect(), /*src_ghosts=*/true);
                }
            }
            for (int iflux(0); iflux<lsm_flux[lev].size(); ++iflux) {
                MultiFab& dst = *(lsm_flux[lev][iflux]);
                read_checkpoint_mf(dst, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "LsmFlux" + std::to_string(iflux)),
                                   lev, 0, 0, dst.nComp(), dst.nGrowVect(), /*src_ghosts=*/true);
            }

            if (solverChoice.lsm_type == LandSurfaceType::SLM) {
                const std::string precip_file =
                    MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "SlmPrecip");
                if (erf_checkpoint::file_exists_on_io(precip_file + "_H")) {
                    read_checkpoint_mf(*precip[lev], precip_file, lev, 0, 0, precip[lev]->nComp(),
                                       precip[lev]->nGrowVect(), /*src_ghosts=*/true);
                } else {
                    amrex::Warning("Checkpoint has no SLM precipitation baseline; "
                                   "seeding it from the cumulative precipitation field");
                    precip[lev]->setVal(0.0);
                    const auto precip_sources = micro
                        ? micro->Get_Surface_Precip_Accumulation_Ptrs(lev)
                        : SurfacePrecipAccumulationSources{};
                    const bool use_total = surface_precip_has_total_source(precip_sources);
                    for (MFIter mfi(*precip[lev], TileNoZ()); mfi.isValid(); ++mfi) {
                        const Box& box2d = mfi.tilebox();
                        auto precip_arr = precip[lev]->array(mfi);
                        const MultiFab* source = use_total ? precip_sources.total.accum
                                                           : precip_sources.rain.accum;
                        auto source_arr = source ? source->const_array(mfi) : Array4<const Real>{};
                        const Real factor = use_total ? precip_sources.total.native_to_kg_m2
                                                      : precip_sources.rain.native_to_kg_m2;
                        ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                        {
                            precip_arr(i,j,k) = source_arr ? source_arr(i,j,k) * factor : Real(0.0);
                        });
                    }
                }
            }

            lsm.ReadCheckpoint(lev, restart_chkfile);
        }

        // The force-restore ground of the surface energy balance
        if (force_restore_land.active()) {
            // Its fields are planar: periodic laterally as the level is, never in z
            force_restore_land.read_checkpoint(lev, restart_chkfile,
                                               erf_checkpoint::lateral_periodicity(geom[lev]));
        }
        rrtmgp_land.read_checkpoint(lev, restart_chkfile,
                                    erf_checkpoint::lateral_periodicity(geom[lev]));

        // Read the radiation heating rates
        std::string RadFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Qrad_H");
        if ((solverChoice.rad_type != RadiationType::None) && erf_checkpoint::file_exists_on_io(RadFileName)) {
            amrex::Print() << "Reading radiation heating rates" << std::endl;
            int nrad = qheating_rates[lev]->nComp();
            read_checkpoint_mf(*qheating_rates[lev],
                               MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "Qrad"),
                               lev, 0, 0, nrad, IntVect(0));
        }

        // The lagged microphysical heating. Without it (a checkpoint from a run without
        // erf.lagged_mp_heating) it stays zero, and the first step heats impulsively.
        if (mp_preview_at(lev)) {
            if (!read_checkpoint_mf_if_present(*mp_heating[lev],
                    MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MPHeating"),
                    lev, 0, 0, 1, IntVect(0))) {
                amrex::Print() << "Checkpoint has no lagged microphysical heating on level " << lev
                               << "; it starts from zero" << std::endl;
            }
        }

        // SHOC's carried state. Without it (a checkpoint from before it was written, or from a
        // run without SHOC on this level) SHOC starts afresh, as on a new level.
        if (native_shoc_driver[lev]) {
            MultiFab shoc_carried(grids[lev],dmap[lev],ShocDriver::NumCarried,0);
            if (read_checkpoint_mf_if_present(shoc_carried,
                    MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "ShocCarried"),
                    lev, 0, 0, ShocDriver::NumCarried, IntVect(0))) {
                native_shoc_driver[lev]->set_carried_state(shoc_carried);
            }
        }

        IntVect ng = mapfac[lev][MapFacType::m_x]->nGrowVect();
        //
        // src_ghosts: the map factors are written with their halo and FillBoundary'd, and off
        // the WRF pathway nothing recomputes them, so the file's halo is the only copy there is.
        //
        std::string MapFacMFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MapFactor_mx_H");
        read_checkpoint_mf(*mapfac[lev][MapFacType::m_x],
                           MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                  erf_checkpoint::file_exists_on_io(MapFacMFileName) ? "MapFactor_mx" : "MapFactor_m"),
                           lev, 0, 0, 1, ng, /*src_ghosts=*/true);

#if 0
        if (MapFacType::m_x != MapFacType::m_y) {
            VisMF::Read(mf_m, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MapFactor_my"));
            MultiFab::Copy(*mapfac[lev][MapFacType::m_y],mf_m,0,0,1,ng);
        }
#endif

        ng = mapfac[lev][MapFacType::u_x]->nGrowVect();
        //
        // src_ghosts: the map factors are written with their halo and FillBoundary'd, and off
        // the WRF pathway nothing recomputes them, so the file's halo is the only copy there is.
        //
        std::string MapFacUFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MapFactor_ux_H");
        read_checkpoint_mf(*mapfac[lev][MapFacType::u_x],
                           MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                  erf_checkpoint::file_exists_on_io(MapFacUFileName) ? "MapFactor_ux" : "MapFactor_u"),
                           lev, 0, 0, 1, ng, /*src_ghosts=*/true);

#if 0
        if (MapFacType::u_x != MapFacType::u_y) {
            VisMF::Read(mf_u, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MapFactor_uy"));
            MultiFab::Copy(*mapfac[lev][MapFacType::u_y],mf_u,0,0,1,ng);
        }
#endif

        ng = mapfac[lev][MapFacType::v_x]->nGrowVect();
        //
        // src_ghosts: the map factors are written with their halo and FillBoundary'd, and off
        // the WRF pathway nothing recomputes them, so the file's halo is the only copy there is.
        //
        std::string MapFacVFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MapFactor_vx_H");
        read_checkpoint_mf(*mapfac[lev][MapFacType::v_x],
                           MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                  erf_checkpoint::file_exists_on_io(MapFacVFileName) ? "MapFactor_vx" : "MapFactor_v"),
                           lev, 0, 0, 1, ng, /*src_ghosts=*/true);

#if 0
        if (MapFacType::v_x != MapFacType::v_y) {
            VisMF::Read(mf_v, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MapFactor_vy"));
            MultiFab::Copy(*mapfac[lev][MapFacType::v_y],mf_v,0,0,1,ng);
        }
#endif


        // NOTE: We read MOST data in ReadCheckpointFileMOST (see below)!

        // See if we wrote out LMASK data.  It is restored before the SST and TSK, as it
        // decides where the surface layer takes each of them.
        std::string LMaskFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "LMASK_0_H");
        if (erf_checkpoint::file_exists_on_io(LMaskFileName))
        {
            amrex::Print() << "Reading LMASK data" << std::endl;
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab lmask_at_t(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                //
                // Read onto the checkpoint's grids and redistribute into this temporary, which
                // is on the grids the run uses, so the conversion loop below can iterate over
                // source and destination together.
                //
                read_checkpoint_mf(lmask_at_t,
                                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                          "LMASK_" + std::to_string(nt)),
                                   lev, 0, 0, 1, ng, /*src_ghosts=*/true);
                for (MFIter mfi(lmask_at_t); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.growntilebox();
                    Array4<int>  const& dst_arr = lmask_lev[lev][nt]->array(mfi);
                    Array4<Real> const& src_arr = lmask_at_t.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        dst_arr(i,j,k) = int(src_arr(i,j,k));
                    });
                }
            }
        } else {
            lmask_lev[lev][0]->setVal(solverChoice.is_land[lev]);
            lmask_lev[lev][0]->FillBoundary(geom[lev].periodicity());
        }

        std::string UnderlyingLMaskFileName = MultiFabFileFullPrefix(
            lev, restart_chkfile, "Level_", "LMASK_UNDERLYING_0_H");
        if (erf_checkpoint::file_exists_on_io(UnderlyingLMaskFileName))
        {
            amrex::Print() << "Reading underlying LMASK data" << std::endl;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab underlying_at_t(ba2d[lev], dmap[lev], 1, ng);
            read_checkpoint_mf(underlying_at_t,
                               MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                      "LMASK_UNDERLYING_0"),
                               lev, 0, 0, 1, ng, /*src_ghosts=*/true);
            underlying_lmask_lev[lev] = std::make_unique<iMultiFab>(ba2d[lev], dmap[lev], 1, ng);
            for (MFIter mfi(underlying_at_t); mfi.isValid(); ++mfi) {
                const Box& bx = mfi.growntilebox();
                Array4<int>  const& dst_arr = underlying_lmask_lev[lev]->array(mfi);
                Array4<Real> const& src_arr = underlying_at_t.array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    dst_arr(i,j,k) = int(src_arr(i,j,k));
                });
            }
        } else if (solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
            // A checkpoint predating LMASK_UNDERLYING_0 cannot tell whether an old
            // immersed footprint covered land or water.  Retain the historical
            // land fallback before taking its baseline copy.
            erf_checkpoint_landmask::restore_coarse_building_landmask(*lmask_lev[lev][0]);
            capture_underlying_landmask(lev);
        }

        if (solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
            if (immersed_forcing_active(lev)) {
                // The checkpoint may predate the buffer or have a different fine patch.
                sync_immersed_landmask(lev);
            } else if (underlying_lmask_lev[lev]) {
                // The checkpoint may have been written while buildings were active on this
                // level.  Disabling them restores the original land/water classification.
                iMultiFab::Copy(*lmask_lev[lev][0], *underlying_lmask_lev[lev],
                                0, 0, 1, lmask_lev[lev][0]->nGrowVect());
                lmask_lev[lev][0]->FillBoundary(geom[lev].periodicity());
            }
        }

        // See if we wrote out SST data
        std::string FirstSSTFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "SST_0_H");
        if (erf_checkpoint::file_exists_on_io(FirstSSTFileName))
        {
            amrex::Print() << "Reading SST data" << std::endl;
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            sst_lev[lev][0] = std::make_unique<MultiFab>(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                read_checkpoint_mf(*sst_lev[lev][nt],
                                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                          "SST_" + std::to_string(nt)),
                                   lev, 0, 0, 1, ng, /*src_ghosts=*/true);
            }
        }

        // See if we wrote out TSK data
        std::string FirstTSKFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TSK_0_H");
        if (erf_checkpoint::file_exists_on_io(FirstTSKFileName))
        {
            amrex::Print() << "Reading TSK data" << std::endl;
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            tsk_lev[lev][0] = std::make_unique<MultiFab>(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                read_checkpoint_mf(*tsk_lev[lev][nt],
                                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                          "TSK_" + std::to_string(nt)),
                                   lev, 0, 0, 1, ng, /*src_ghosts=*/true);
            }
        }

        // SST and TSK are kept as absolute temperature; an older checkpoint may hold them as
        // potential temperature.  The land mask, restored above, decides where the surface
        // layer takes each of them.
        if (surface_temperature_plan.method !=
            erf_checkpoint_surface_temperature::SurfaceTemperatureMigration::None) {
            convert_legacy_surface_temperature(lev, surface_temperature_plan,
                                               legacy_psfc_ready);
        }

        std::string LTypeFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "LANDTYPE_0_H");
        if (erf_checkpoint::file_exists_on_io(LTypeFileName))
        {
            amrex::Print() << "Reading LANDTYPE data" << std::endl;
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab ltype_at_t(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                //
                // Read onto the checkpoint's grids and redistribute into this temporary, which
                // is on the grids the run uses, so the conversion loop below can iterate over
                // source and destination together.
                //
                read_checkpoint_mf(ltype_at_t,
                                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                          "LANDTYPE_" + std::to_string(nt)),
                                   lev, 0, 0, 1, ng, /*src_ghosts=*/true);
                for (MFIter mfi(ltype_at_t); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.growntilebox();
                    Array4<int>  const& dst_arr = land_type_lev[lev][nt]->array(mfi);
                    Array4<Real> const& src_arr = ltype_at_t.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        dst_arr(i,j,k) = int(src_arr(i,j,k));
                    });
                }
            }
        }

        std::string STypeFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "SOILTYPE_0_H");
        if (erf_checkpoint::file_exists_on_io(STypeFileName))
        {
            amrex::Print() << "Reading SOILTYPE data" << std::endl;
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            MultiFab stype_at_t(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                //
                // Read onto the checkpoint's grids and redistribute into this temporary, which
                // is on the grids the run uses, so the conversion loop below can iterate over
                // source and destination together.
                //
                read_checkpoint_mf(stype_at_t,
                                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                          "SOILTYPE_" + std::to_string(nt)),
                                   lev, 0, 0, 1, ng, /*src_ghosts=*/true);
                for (MFIter mfi(stype_at_t); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.growntilebox();
                    Array4<int>  const& dst_arr = soil_type_lev[lev][nt]->array(mfi);
                    Array4<Real> const& src_arr = stype_at_t.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        dst_arr(i,j,k) = int(src_arr(i,j,k));
                    });
                }
            }
        }

        std::string FirstUrbanFracFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "URBAN_FRAC_0_H");
        if (erf_checkpoint::file_exists_on_io(FirstUrbanFracFileName))
        {
            amrex::Print() << "Reading Urban fraction" << std::endl;
            int ntimes = 1;
            ng = vars_new[lev][Vars::cons].nGrowVect(); ng[2]=0;
            urb_frac_lev[lev][0] = std::make_unique<MultiFab>(ba2d[lev],dmap[lev],1,ng);
            for (int nt(0); nt<ntimes; ++nt) {
                read_checkpoint_mf(*urb_frac_lev[lev][nt],
                                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_",
                                                          "URBAN_FRAC_" + std::to_string(nt)),
                                   lev, 0, 0, 1, ng, /*src_ghosts=*/true);
            }
        }

        IntVect ngv = vars_new[lev][Vars::cons].nGrowVect(); ngv[2] = 0;

        // Read lat/lon if it exists
        std::string LatFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "LAT_H");
        if (erf_checkpoint::file_exists_on_io(LatFileName)) {
            amrex::Print() << "Reading Lat/Lon variables" << std::endl;
            lat_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dmap[lev],1,ngv);
            lon_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dmap[lev],1,ngv);
            read_checkpoint_mf(*lat_m[lev], MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "LAT"),
                               lev, 0, 0, 1, ngv, /*src_ghosts=*/true);
            read_checkpoint_mf(*lon_m[lev], MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "LON"),
                               lev, 0, 0, 1, ngv, /*src_ghosts=*/true);
        }

        // Read sinPhi and cosPhi if it exists
        std::string VarCorFileName = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "SinPhi_H");
        if (erf_checkpoint::file_exists_on_io(VarCorFileName)) {
            amrex::Print() << "Reading Coriolis factors" << std::endl;
            sinPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dmap[lev],1,ngv);
            cosPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dmap[lev],1,ngv);
            read_checkpoint_mf(*sinPhi_m[lev], MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "SinPhi"),
                               lev, 0, 0, 1, ngv, /*src_ghosts=*/true);
            read_checkpoint_mf(*cosPhi_m[lev], MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "CosPhi"),
                               lev, 0, 0, 1, ngv, /*src_ghosts=*/true);
        }

#ifdef ERF_USE_NETCDF

        if (solverChoice.use_real_bcs && solverChoice.init_type == InitType::WRFInput) {
            if (lev == 0) {
                amrex::Print() << "Reading C1H/C2H/C1F/C2F/RDNW/MUB/PHB variables at level " << lev << std::endl;
                //
                // These are 1-D columns and 2-D/3-D fields on the level-0 grids; all of them
                // are redistributed the same way, so a changed level-0 decomposition carries
                // them rather than leaving them uninitialized.
                //
                read_checkpoint_mf(*wrf_C1H,  MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "C1H"),
                                   lev, 0, 0, 1, IntVect(0), /*src_ghosts=*/true);
                read_checkpoint_mf(*wrf_C2H,  MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "C2H"),
                                   lev, 0, 0, 1, IntVect(0), /*src_ghosts=*/true);
                // Checkpoints written before C1F/C2F were stored keep the c1f = 1, c2f = 0
                // set when the arrays were made; C1H/C2H cannot rebuild them
                bool has_cf = read_checkpoint_mf_if_present(*wrf_C1F, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "C1F"),
                                                            lev, 0, 0, 1, IntVect(0), /*src_ghosts=*/true);
                has_cf = read_checkpoint_mf_if_present(*wrf_C2F, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "C2F"),
                                                       lev, 0, 0, 1, IntVect(0), /*src_ghosts=*/true) && has_cf;
                if (!has_cf) {
                    wrf_C1F->setVal(one);
                    wrf_C2F->setVal(zero);
                    amrex::Warning("Checkpoint has no C1F/C2F; using c1f = 1, c2f = 0 to decouple the wrfbdy "
                                   "geopotential, which is right only for hybrid_opt = 0");
                }
                read_checkpoint_mf(*wrf_RDNW, MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "RDNW"),
                                   lev, 0, 0, 1, IntVect(0), /*src_ghosts=*/true);
                read_checkpoint_mf(*wrf_MUB,  MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "MUB"),
                                   lev, 0, 0, 1, wrf_MUB->nGrowVect(), /*src_ghosts=*/true);
                read_checkpoint_mf(*wrf_PHB,  MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "PHB"),
                                   lev, 0, 0, 1, wrf_PHB->nGrowVect(), /*src_ghosts=*/true);
            }
        }
#endif
    } // for lev

    // The wrfinput land, building and soil fields that no land model takes: data of the initial time,
    // restored onto this run's grids. Every restart restores what the checkpoint holds,
    // also one that does not use the fields (the balance off, or a land model): they then
    // reach the next checkpoint, and a later restart with the balance still finds them.
    // A checkpoint written before they were stored, or by a run that held none, leaves
    // the holder empty; where this run would read them at a start (reads_wrf_surface_fields,
    // from a wrfinput file) a NOTE says so, since the erf.radiation.seb_*_from_file inputs
    // that are applied again on a restart need the fields.
    {
        IntVect ng_sfc = vars_new[0][Vars::cons].nGrowVect(); ng_sfc[2] = 0;
        Vector<Periodicity> period(finest_level+1);
        for (int lev = 0; lev <= finest_level; ++lev) { period[lev] = geom[lev].periodicity(); }
        wrf_surface_fields.read_checkpoint(restart_chkfile, finest_level+1, ba2d, dmap,
                                           ng_sfc, period, refRatio());
        bool any_field = false;
        for (const auto& d : WRFSurfaceFields::catalog()) {
            any_field = any_field || (wrf_surface_fields.get(0, d.id) != nullptr);
        }
        if (!any_field && reads_wrf_surface_fields() &&
            solverChoice.init_type == InitType::WRFInput) {
            Print() << "NOTE: the checkpoint holds no wrfinput land and soil field at level 0: "
                       "it was written without the prognostic two-stream balance, with a land "
                       "model, from a wrfinput file that gave none, or before these fields "
                       "were stored. None is restored, and the wrfinput file is not read again "
                       "on a restart.\n";
        }
    }

    // Rebuild the resolved AGL height field after the WRF surface fields are restored above,
    // including for flat building-only cases. Deferred fitted geometry additionally needs each
    // level's restored z_phys. Reconstruct coarse to fine so a fileless level can inherit the
    // closest coarser WRF source.
    const bool fitted_buildings = defer_fitted_building_eb();
    if (solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
        for (int lev = 0; lev <= finest_level; ++lev) {
            if (fitted_buildings) { build_fitted_building_eb(lev); }
            build_immersed_building_heights(lev);
            if (fitted_buildings) {
                make_terrain_blanking(lev);
                check_if_cf_mismatch(lev);
                if (immersed_forcing_active(lev)) { sync_immersed_landmask(lev); }
            }
        }
    }

    // The fixed dt of the run that wrote the checkpoint, if the inputs still give the same fixed
    // dt on every level: restored exactly (lowered if the CFL limit lowered it).  With the same
    // erf.cfl the restored grids are taken as checked, so the restart continues exactly as the
    // run would have; with a different erf.cfl, ComputeDt checks them again.  With
    // erf.advance_atmosphere = false the fixed dt of the inputs is kept: no limit applies to it
    if (fixed_dt_cfl_limit && fixed_dt[0] > zero && solverChoice.advance_atmosphere &&
        erf_checkpoint::file_exists_on_io(restart_chkfile + "/fixed_dt_cfl_limit")) {
        Vector<char> FixedDtCharPtr;
        ParallelDescriptor::ReadAndBcastFile(restart_chkfile + "/fixed_dt_cfl_limit", FixedDtCharPtr);
        std::istringstream fixed_dt_is(std::string(FixedDtCharPtr.dataPtr()), std::istringstream::in);
        double chk_cfl = -1.0;
        int chk_nlevs = 0;
        fixed_dt_is >> chk_cfl >> chk_nlevs;
        bool same_inputs = (chk_nlevs == max_level+1);
        Vector<double> chk_dt(max_level+1), chk_fast_dt(max_level+1);
        for (int lev = 0; same_inputs && lev <= max_level; ++lev) {
            double given_dt = 0.0, given_fast_dt = 0.0;
            fixed_dt_is >> given_dt >> given_fast_dt >> chk_dt[lev] >> chk_fast_dt[lev];
            same_inputs = !fixed_dt_is.fail() && given_dt == fixed_dt[lev] && given_fast_dt == fixed_fast_dt[lev] &&
                          chk_dt[lev] > 0.0 && chk_dt[lev] <= fixed_dt[lev];
        }
        if (same_inputs) {
            if (chk_dt[0] < fixed_dt[0]) {
                fixed_dt      = chk_dt;
                fixed_fast_dt = chk_fast_dt;
                Print() << "Restored the fixed dt lowered to the CFL limit from the checkpoint: "
                        << fixed_dt[0] << " at level 0" << std::endl;
            }
            if (chk_cfl == static_cast<double>(cfl)) {
                fixed_dt_check_grids.resize(finest_level+1);
                for (int lev = 0; lev <= finest_level; ++lev) {
                    fixed_dt_check_grids[lev] = grids[lev];
                }
            } else {
                Print() << "erf.cfl = " << cfl << " differs from the " << chk_cfl
                        << " of the checkpoint; checking the fixed dt against it again" << std::endl;
            }
        }
    }

    // erf.beta_s, if it was raised to the stability limit of the terrain during the run that
    // wrote the checkpoint and the inputs still leave erf.use_variable_beta_s unset and give the
    // same erf.beta_s and erf.beta_s_lambda
    if (solverChoice.auto_raise_beta_s &&
        erf_checkpoint::file_exists_on_io(restart_chkfile + "/raised_beta_s")) {
        Vector<char> BetaSCharPtr;
        ParallelDescriptor::ReadAndBcastFile(restart_chkfile + "/raised_beta_s", BetaSCharPtr);
        std::istringstream beta_s_is(std::string(BetaSCharPtr.dataPtr()), std::istringstream::in);
        double chk_beta_s_input = 0.0, chk_lambda = 0.0, chk_beta_s = 0.0;
        beta_s_is >> chk_beta_s_input >> chk_lambda >> chk_beta_s;
        if (!beta_s_is.fail() &&
            chk_beta_s_input == static_cast<double>(solverChoice.beta_s_input) &&
            chk_lambda       == static_cast<double>(solverChoice.beta_s_lambda) &&
            chk_beta_s > static_cast<double>(solverChoice.beta_s)) {
            solverChoice.beta_s = static_cast<Real>(chk_beta_s);
            Print() << "Restored erf.beta_s raised to the stability limit from the checkpoint: "
                    << solverChoice.beta_s << std::endl;
        }
    }

    // A checkpoint written before erf.beta_s was raised to the stability limit may instead record
    // that erf.use_variable_beta_s was turned on during the run.  That switch is no longer
    // restored, so say so: the restarted run raises the constant erf.beta_s instead
    if (solverChoice.auto_raise_beta_s &&
        erf_checkpoint::file_exists_on_io(restart_chkfile + "/variable_beta_s")) {
        Print() << "WARNING: the checkpoint turned on erf.use_variable_beta_s during the run; this is "
                << "no longer restored, and erf.beta_s is raised to the stability limit of the terrain "
                << "instead. Set erf.use_variable_beta_s = true to keep the variable beta_s" << std::endl;
    }

    // Restore the LSM scalar step counter (e.g. NoahMP itimestep) so the
    // substepping schedule survives restart. lsm.Init() during
    // MakeNewLevelFromScratch has already reset itimestep to 0 (NoahmpIOVarInit);
    // override it here from the checkpoint. Older checkpoints without this file
    // restart with the legacy reset-to-zero behavior.
    if (solverChoice.lsm_type == LandSurfaceType::NOAHMP) {
        std::string LsmStepFileName(restart_chkfile + "/lsm_step");
        if (erf_checkpoint::file_exists_on_io(LsmStepFileName)) {
            Vector<char> LsmStepCharPtr;
            ParallelDescriptor::ReadAndBcastFile(LsmStepFileName, LsmStepCharPtr);
            std::string LsmStepStr(LsmStepCharPtr.dataPtr());
            std::istringstream lsm_is(LsmStepStr, std::istringstream::in);
            int step_val = 0;
            for (int lev = 0; lev <= finest_level; ++lev) {
                if (lsm_is >> step_val) {
                    lsm.Set_LSM_Step(lev, step_val);
                    // A level that takes its land state from level 0 never advances
                    // the counter, so its restored 0 is not worth reporting.
                    if (lsm.Runs_Own_Land_Driver(lev)) {
                        Print() << "Restored LSM step counter at level " << lev
                                << " to " << step_val << std::endl;
                    }
                }
            }
        } else {
            Print() << "Warning: legacy checkpoint without lsm_step file; "
                    << "LSM substep schedule will reset (may break bitwise reproducibility)."
                    << std::endl;
        }

        if (solverChoice.lsm_type == LandSurfaceType::NOAHMP) {
            // Restore the full LSM prognostic state (e.g. NoahMP soil/snow/canopy)
            // from chk*/noahmp_restart. lsm.Init() during MakeNewLevelFromScratch
            // has already cold-initialized this state from wrfinput/tables; this
            // overwrites it with the checkpoint, and NoahMP's per-step In-transfer
            // pulls it into the physics state on the first Advance (issue #3255).
            //
            // Validation runs across ALL active driver-owned levels before ANY file
            // is read, matching each nest by stable identity from noahmp_restart/Manifest
            // (independent of input file list order or MPI rank count).
            const std::string LsmRestartDir(restart_chkfile + "/noahmp_restart");
            const std::string ManifestFile(LsmRestartDir + "/Manifest");

            int restart_mode = 0; // 0 = legacy absent dir (cold-init), 1 = manifest, 2 = legacy single-nest
            std::string validation_error;
            Vector<Vector<int>> resolved_slots(finest_level + 1);
            Vector<Vector<std::string>> resolved_files(finest_level + 1);
            Vector<int> used_legacy_v1_crop(finest_level + 1, 0);

            if (ParallelDescriptor::IOProcessor()) {
                const bool dir_exists = amrex::FileSystem::Exists(LsmRestartDir);
                const bool manifest_exists = dir_exists && amrex::FileExists(ManifestFile);

                if (!dir_exists) {
                    restart_mode = 0;
                } else if (manifest_exists) {
                    restart_mode = 1;
                    std::ifstream min(ManifestFile);
                    std::string mtext((std::istreambuf_iterator<char>(min)),
                                      std::istreambuf_iterator<char>());
                    std::vector<erf_wrf_nest::NoahmpRestartEntry> manifest_entries;
                    if (!erf_wrf_nest::parse_noahmp_restart_manifest(mtext, manifest_entries, validation_error)) {
                        restart_mode = -1;
                    } else {
                        // Reject unexpected manifest levels that are no longer active driver-owned levels.
                        for (const auto& me : manifest_entries) {
                            if (me.level < 0 || me.level > finest_level || !lsm.Runs_Own_Land_Driver(me.level)) {
                                validation_error = "Noah-MP restart manifest contains entry '" + me.file +
                                                   "' for level " + std::to_string(me.level) +
                                                   ", which does not run its own Noah-MP driver in this restart.";
                                restart_mode = -1;
                                break;
                            }
                        }
                    }

                    if (restart_mode == 1) {
                        for (int lev = 0; lev <= finest_level; ++lev) {
                            if (!lsm.Runs_Own_Land_Driver(lev)) { continue; }
                            const auto expected = lsm.Get_Lsm_Restart_Entries(lev);
                            std::vector<int> slots_vec;
                            std::vector<std::string> files_vec;
                            std::vector<bool> legacy_full_vec;
                            if (!erf_wrf_nest::match_noahmp_restart_level(
                                    lev, expected, manifest_entries, slots_vec, files_vec,
                                    validation_error, &legacy_full_vec)) {
                                restart_mode = -1;
                                break;
                            }

                            std::string missing_files;
                            for (std::size_t n = 0; n < files_vec.size(); ++n) {
                                const std::string full_path = LsmRestartDir + "/" + files_vec[n];
                                if (!amrex::FileExists(full_path)) {
                                    if (!missing_files.empty()) { missing_files += ", "; }
                                    missing_files += full_path;
                                }
                            }
                            if (!missing_files.empty()) {
                                validation_error = "Incomplete NoahMP restart checkpoint at level " +
                                                   std::to_string(lev) + ": missing " + missing_files;
                                restart_mode = -1;
                                break;
                            }

#ifdef ERF_USE_NETCDF
                            for (std::size_t n = 0; n < files_vec.size(); ++n) {
                                const std::string full_path = LsmRestartDir + "/" + files_vec[n];
                                const bool is_legacy_full = (n < legacy_full_vec.size() && legacy_full_vec[n]);
                                erf_wrf_nest::NoahmpRestartNcMeta nc_meta;
                                if (!read_noahmp_restart_nc_meta(full_path, nc_meta, validation_error) ||
                                    !erf_wrf_nest::validate_noahmp_restart_nc_meta(
                                        expected[n], nc_meta, full_path, validation_error, is_legacy_full)) {
                                    restart_mode = -1;
                                    break;
                                }
                                if (is_legacy_full) {
                                    if (!verify_noahmp_restart_nc_active_cells(
                                            full_path, expected[n], grids[lev], validation_error)) {
                                        restart_mode = -1;
                                        break;
                                    }
                                    used_legacy_v1_crop[lev] = 1;
                                }
                            }
                            if (restart_mode == -1) { break; }
#endif

                            resolved_slots[lev].assign(slots_vec.begin(), slots_vec.end());
                            resolved_files[lev].assign(files_vec.begin(), files_vec.end());
                        }
                    }
                } else {
                    // Legacy pre-manifest checkpoint: noahmp_restart/ exists without Manifest.
                    restart_mode = 2;
                    for (int lev = 0; lev <= finest_level; ++lev) {
                        if (!lsm.Runs_Own_Land_Driver(lev)) { continue; }
                        const auto expected = lsm.Get_Lsm_Restart_Entries(lev);
                        if (expected.size() > 1) {
                            std::string missing_files;
                            int found = 0;
                            for (std::size_t n = 0; n < expected.size(); ++n) {
                                const std::string f = LsmRestartDir + "/Level_" + std::to_string(lev) +
                                                      "_" + std::to_string(n) + ".nc";
                                if (amrex::FileExists(f)) {
                                    ++found;
                                } else {
                                    if (!missing_files.empty()) { missing_files += ", "; }
                                    missing_files += f;
                                }
                            }
                            if (found < static_cast<int>(expected.size())) {
                                validation_error = "Incomplete NoahMP multi-nest restart checkpoint at level " +
                                                   std::to_string(lev) + ": missing " + missing_files +
                                                   " (and no noahmp_restart/Manifest is present).";
                            } else {
                                validation_error = "Legacy positional NoahMP multi-nest checkpoint at level " +
                                                   std::to_string(lev) + " lacks '" + ManifestFile +
                                                   "' and cannot safely verify sibling nest identity or file "
                                                   "ordering. Regenerate the checkpoint with the current ERF version.";
                            }
                            restart_mode = -1;
                            break;
                        }

                        const std::string single_file = LsmRestartDir + "/Level_" + std::to_string(lev) + ".nc";
                        if (!amrex::FileExists(single_file)) {
                            validation_error = "Incomplete NoahMP restart checkpoint: '" + LsmRestartDir +
                                               "' exists, but active driver-owned level " + std::to_string(lev) +
                                               " is missing '" + single_file + "'.";
                            restart_mode = -1;
                            break;
                        }
#ifdef ERF_USE_NETCDF
                        if (!expected.empty()) {
                            erf_wrf_nest::NoahmpRestartNcMeta nc_meta;
                            if (!read_noahmp_restart_nc_meta(single_file, nc_meta, validation_error) ||
                                !erf_wrf_nest::validate_noahmp_restart_nc_meta(
                                    expected[0], nc_meta, single_file, validation_error)) {
                                restart_mode = -1;
                                break;
                            }
                        }
#endif
                        resolved_slots[lev] = {-1};
                        resolved_files[lev] = {"Level_" + std::to_string(lev) + ".nc"};
                    }
                }
            }

            ParallelDescriptor::Bcast(&restart_mode, 1, ParallelDescriptor::IOProcessorNumber());
            if (restart_mode < 0) {
                int err_len = static_cast<int>(validation_error.size());
                ParallelDescriptor::Bcast(&err_len, 1, ParallelDescriptor::IOProcessorNumber());
                if (!ParallelDescriptor::IOProcessor()) {
                    validation_error.resize(static_cast<std::size_t>(err_len));
                }
                if (err_len > 0) {
                    ParallelDescriptor::Bcast(validation_error.data(), err_len,
                                              ParallelDescriptor::IOProcessorNumber());
                }
                amrex::Abort(validation_error);
            }

            if (restart_mode == 0) {
                Print() << "WARNING: Legacy checkpoint " << restart_chkfile
                        << " has no noahmp_restart directory; NoahMP will cold-initialize "
                           "from land setup files on all driver-owned levels." << std::endl;
            } else {
                // Broadcast resolved slot mappings so every rank reads the exact validated file per nest.
                for (int lev = 0; lev <= finest_level; ++lev) {
                    if (!lsm.Runs_Own_Land_Driver(lev)) { continue; }
                    int nslots = static_cast<int>(resolved_slots[lev].size());
                    ParallelDescriptor::Bcast(&nslots, 1, ParallelDescriptor::IOProcessorNumber());
                    if (!ParallelDescriptor::IOProcessor()) {
                        resolved_slots[lev].resize(static_cast<std::size_t>(nslots));
                    }
                    if (nslots > 0) {
                        ParallelDescriptor::Bcast(resolved_slots[lev].data(), nslots,
                                                  ParallelDescriptor::IOProcessorNumber());
                    }

                    lsm.Read_Lsm_Restart(lev, LsmRestartDir, resolved_slots[lev]);

                    if (ParallelDescriptor::IOProcessor()) {
                        if (resolved_files[lev].size() > 1) {
                            std::ostringstream flist;
                            for (int k = 0; k < static_cast<int>(resolved_files[lev].size()); ++k) {
                                if (k > 0) { flist << ", "; }
                                flist << resolved_files[lev][k];
                            }
                            Print() << "Restored full NoahMP prognostic state from "
                                    << resolved_files[lev].size() << " sibling nest files ("
                                    << flist.str() << ") by nest identity"
                                    << (used_legacy_v1_crop[lev] ? " (legacy pre-stamp V1 full-footprint manifest)" : "")
                                    << " at level " << lev << std::endl;
                        } else if (resolved_files[lev].size() == 1) {
                            Print() << "Restored full NoahMP prognostic state from "
                                    << LsmRestartDir << "/" << resolved_files[lev][0]
                                    << (restart_mode == 2 ? " (legacy single-nest checkpoint)" : "")
                                    << (used_legacy_v1_crop[lev] ? " (legacy pre-stamp V1 full-footprint manifest)" : "")
                                    << " at level " << lev << std::endl;
                        }
                    }
                }
            }
        } // NoahMP
    } // has LSM

#ifdef ERF_USE_PARTICLES
    restartTracers((ParGDBBase*)GetParGDB(),restart_chkfile);
    if (Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
        dynamic_cast<LagrangianMicrophysics&>(*micro).restartParticles((ParGDBBase*)GetParGDB(),restart_chkfile);
    }
#endif

#if 0
#ifdef ERF_USE_NETCDF
    // Read bdy_data files
    if ( ((solverChoice.init_type==InitType::WRFInput) || (solverChoice.init_type==InitType::Metgrid)) &&
         solverChoice.use_real_bcs )
    {
        int ioproc = ParallelDescriptor::IOProcessorNumber();  // I/O rank
        int num_time;
        int num_var;
        Vector<Box> bx_v;
        if (ParallelDescriptor::IOProcessor()) {
            // Open header file and read from it
            std::ifstream bdy_h_file(MultiFabFileFullPrefix(0, restart_chkfile, "Level_", "bdy_H"));
            bdy_h_file >> num_time;
            bdy_h_file >> num_var;
            bdy_h_file >> start_bdy_time;
            bdy_h_file >> bdy_time_interval;
            bdy_h_file >> real_width;
            bx_v.resize(4*num_var);
            for (int ivar(0); ivar<num_var; ++ivar) {
                bdy_h_file >> bx_v[4*ivar  ];
                bdy_h_file >> bx_v[4*ivar+1];
                bdy_h_file >> bx_v[4*ivar+2];
                bdy_h_file >> bx_v[4*ivar+3];
            }

            // IO size the FABs
            bdy_data_xlo.resize(num_time);
            bdy_data_xhi.resize(num_time);
            bdy_data_ylo.resize(num_time);
            bdy_data_yhi.resize(num_time);
            for (int itime(0); itime<num_time; ++itime) {
                bdy_data_xlo[itime].resize(num_var);
                bdy_data_xhi[itime].resize(num_var);
                bdy_data_ylo[itime].resize(num_var);
                bdy_data_yhi[itime].resize(num_var);
                for (int ivar(0); ivar<num_var; ++ivar) {
                    bdy_data_xlo[itime][ivar].resize(bx_v[4*ivar  ]);
                    bdy_data_xhi[itime][ivar].resize(bx_v[4*ivar+1]);
                    bdy_data_ylo[itime][ivar].resize(bx_v[4*ivar+2]);
                    bdy_data_yhi[itime][ivar].resize(bx_v[4*ivar+3]);
                }
            }

            // Open data file and read from it
            std::ifstream bdy_d_file(MultiFabFileFullPrefix(0, restart_chkfile, "Level_", "bdy_D"));
            for (int itime(0); itime<num_time; ++itime) {
                for (int ivar(0); ivar<num_var; ++ivar) {
                    bdy_data_xlo[itime][ivar].readFrom(bdy_d_file);
                    bdy_data_xhi[itime][ivar].readFrom(bdy_d_file);
                    bdy_data_ylo[itime][ivar].readFrom(bdy_d_file);
                    bdy_data_yhi[itime][ivar].readFrom(bdy_d_file);
                }
            }
        } // IO

        // Broadcast the data
        ParallelDescriptor::Barrier();
        ParallelDescriptor::Bcast(&start_bdy_time,1,ioproc);
        ParallelDescriptor::Bcast(&bdy_time_interval,1,ioproc);
        ParallelDescriptor::Bcast(&real_width,1,ioproc);
        ParallelDescriptor::Bcast(&num_time,1,ioproc);
        ParallelDescriptor::Bcast(&num_var,1,ioproc);

        // Everyone size their boxes
        bx_v.resize(4*num_var);

        ParallelDescriptor::Bcast(bx_v.dataPtr(),bx_v.size(),ioproc);

        // Everyone but IO size their FABs
        if (!ParallelDescriptor::IOProcessor()) {
          bdy_data_xlo.resize(num_time);
          bdy_data_xhi.resize(num_time);
          bdy_data_ylo.resize(num_time);
          bdy_data_yhi.resize(num_time);
          for (int itime(0); itime<num_time; ++itime) {
            bdy_data_xlo[itime].resize(num_var);
            bdy_data_xhi[itime].resize(num_var);
            bdy_data_ylo[itime].resize(num_var);
            bdy_data_yhi[itime].resize(num_var);
            for (int ivar(0); ivar<num_var; ++ivar) {
              bdy_data_xlo[itime][ivar].resize(bx_v[4*ivar  ]);
              bdy_data_xhi[itime][ivar].resize(bx_v[4*ivar+1]);
              bdy_data_ylo[itime][ivar].resize(bx_v[4*ivar+2]);
              bdy_data_yhi[itime][ivar].resize(bx_v[4*ivar+3]);
            }
          }
        }

        for (int itime(0); itime<num_time; ++itime) {
            for (int ivar(0); ivar<num_var; ++ivar) {
                ParallelDescriptor::Bcast(bdy_data_xlo[itime][ivar].dataPtr(),bdy_data_xlo[itime][ivar].box().numPts(),ioproc);
                ParallelDescriptor::Bcast(bdy_data_xhi[itime][ivar].dataPtr(),bdy_data_xhi[itime][ivar].box().numPts(),ioproc);
                ParallelDescriptor::Bcast(bdy_data_ylo[itime][ivar].dataPtr(),bdy_data_ylo[itime][ivar].box().numPts(),ioproc);
                ParallelDescriptor::Bcast(bdy_data_yhi[itime][ivar].dataPtr(),bdy_data_yhi[itime][ivar].box().numPts(),ioproc);
            }
        }
    } // init_type == WRFInput or Metgrid
#endif
#endif

#ifdef ERF_USE_NETCDF
    // Load boundary data from erfbdy during restart for metgrid or wrfinput.
    if (((solverChoice.init_type == InitType::WRFInput) || (solverChoice.init_type == InitType::Metgrid)) &&
        solverChoice.use_real_bcs) {

        // Check for erfbdy file.
        std::string erfbdy_header = erfbdy_file + "/Header";

        // For now we disable this for InitType::WRFInput because it failed the WPS_Test_restart regression test
        use_erfbdy = ( (solverChoice.init_type == InitType::Metgrid) && FileSystem::Exists(erfbdy_header) );

        if (solverChoice.init_type == InitType::Metgrid) {
            if (!use_erfbdy) {
                Abort("Restart with init_type=metgrid requires erfbdy file: " + erfbdy_file);
            }
        }

        // Load from erfbdy if it exists.
        if (use_erfbdy) {
            Print() << "Restart: Loading boundary data from erfbdy file: " << erfbdy_file << std::endl;

            int ntimes_erfbdy;
            Vector<double> bdy_times;
            bdy_time_interval = read_times_from_erfbdy(erfbdy_file, geom[0].Domain(),
                                                       ntimes_erfbdy, nvars_erfbdy, real_width,
                                                       bdy_times, start_bdy_time, final_bdy_time);

            Print() << "Restart: erfbdy file contains " << ntimes_erfbdy << " times" << std::endl;

            bdy_data_xlo.resize(ntimes_erfbdy);
            bdy_data_xhi.resize(ntimes_erfbdy);
            bdy_data_ylo.resize(ntimes_erfbdy);
            bdy_data_yhi.resize(ntimes_erfbdy);

            // Determine which times we need based on current simulation time.
            double time_since_start_bdy = t_new[0] + (start_time - start_bdy_time);
            int n_time_old = std::min(static_cast<int>(time_since_start_bdy / bdy_time_interval), ntimes_erfbdy-1);
            int n_time_new = n_time_old + 1;

            // Read the necessary times into memory.
            for (int itime = n_time_old; itime <= std::min(n_time_new + 1, ntimes_erfbdy - 1); ++itime) {
                read_from_erfbdy(itime, erfbdy_file,
                                 bdy_data_xlo, bdy_data_xhi,
                                 bdy_data_ylo, bdy_data_yhi,
                                 nvars_erfbdy, real_width);
                Print() << "Restart: Loaded erfbdy time index " << itime << std::endl;
            }
        }
    }
#endif
}

/**
 * ERF function for reading data from a checkpoint file during restart.
 */
void
ERF::ReadVelsOnlyFromCheckpointFile (int lev_to_fill, std::string& chkfile_for_vels)
{
    Print() << "Reading vels only from native checkpoint " << chkfile_for_vels << " at level " << lev_to_fill << "\n";

    AMREX_ALWAYS_ASSERT(lev_to_fill >= 0 && lev_to_fill <= finest_level);

    int lev = lev_to_fill;

    // The checkpoint may have been written on other grids (other ranks, max_grid_size or
    // regridding), so each velocity is read on the grids stored with it, then copied onto
    // this level's grids. The checkpoint's grids must cover this level's.
    const int ivel[3] = {Vars::xvel, Vars::yvel, Vars::zvel};
    const char* face_name[3] = {"XFace", "YFace", "ZFace"};
    for (int idir = 0; idir < 3; ++idir) {
        const std::string mf_name = MultiFabFileFullPrefix(lev, chkfile_for_vels, "Level_", face_name[idir]);
        if (!erf_checkpoint::file_exists_on_io(mf_name + "_H")) {
            Abort("erf.init_vels_from_checkpoint: " + mf_name + "_H not found; does " + chkfile_for_vels +
                  " have level " + std::to_string(lev) + "?");
        }

        MultiFab vel;
        VisMF::Read(vel, mf_name);

        MultiFab& dst = vars_new[lev][ivel[idir]];
        if (!vel.boxArray().contains(dst.boxArray())) {
            Abort("erf.init_vels_from_checkpoint: the level " + std::to_string(lev) + " grids in " +
                  chkfile_for_vels + " do not cover the level " + std::to_string(lev) + " grids of this run");
        }
        dst.ParallelCopy(vel,0,0,1,IntVect(0),IntVect(0));
        dst.setBndry(bogus_large_value);
    }
}

/**
 * ERF function for reading additional data for MOST from a checkpoint file during restart.
 *
 * This is called after the ABLMost object is instantiated.
 */
void
ERF::ReadCheckpointFileSurfaceLayer ()
{
    // Count SurfaceLayer owners (including EB) to determine the state-file prefix
    int n_faces = 0;
    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        const bool eb_surface_layer = static_cast<int>(ori) == Orientation::zlo() && use_eb_surface_layer();
        if ((phys_bc_type[ori] == ERF_BC::surface_layer) || eb_surface_layer) {
            n_faces += 1;
        }
    }

    for (OrientationIter oit; oit; ++oit) {
        Orientation ori = oit();
        if (m_SurfaceLayer[ori])  {
            std::string face = "_" + std::to_string(ori);
            // if we only use a single surface layer, don't add the face prefix
            if (n_faces == 1 && static_cast<int>(ori) == Orientation::zlo()) {
                face = "";
            }

            //
            // State of the exponential time filter (erf.most.time_average), if this run uses it.
            // A checkpoint written before this was persisted has no such file, in which case we
            // leave the filter uninitialized and it starts over -- the behavior those files
            // already had.  Anything unexpected in the file is likewise treated as "start over"
            // rather than blending stale state into the average.
            //
            const bool most_time_avg = m_SurfaceLayer[ori]->mac_avg_is_time_averaged();
            Vector<int>          most_avg_init;
            Vector<Vector<Real>> most_plane_avg;
            if (most_time_avg) {
                const std::string MostAvgFile(restart_chkfile + "/most_time_average" + face);
                if (erf_checkpoint::file_exists_on_io(MostAvgFile)) {
                    Vector<char> fileCharPtr;
                    ParallelDescriptor::ReadAndBcastFile(MostAvgFile, fileCharPtr);
                    std::string fileCharPtrString(fileCharPtr.dataPtr());
                    std::istringstream ism(fileCharPtrString, std::istringstream::in);

                    int navg_chk = 0;
                    ism >> navg_chk;
                    if (navg_chk == m_SurfaceLayer[ori]->get_num_mac_avg()) {
                        for (int lev = 0; lev <= finest_level; ++lev) {
                            int is_init = 0, n_pavg = 0;
                            if (!(ism >> is_init >> n_pavg)) { break; }
                            Vector<Real> pavg(n_pavg);
                            bool line_ok = true;
                            for (int iavg(0); iavg < n_pavg; ++iavg) {
                                if (!(ism >> pavg[iavg])) { line_ok = false; break; }
                            }
                            if (!line_ok) { break; }
                            most_avg_init.push_back(is_init);
                            most_plane_avg.push_back(pavg);
                        }
                    } else {
                        amrex::Print() << "NOTE: checkpoint holds " << navg_chk << " surface-layer "
                                          "averages but this run expects "
                                       << m_SurfaceLayer[ori]->get_num_mac_avg()
                                       << "; the time filter will start over" << std::endl;
                    }
                } else {
                    amrex::Print() << "NOTE: this checkpoint does not carry the surface-layer time "
                                      "filter state; the filtered averages will start over"
                                   << std::endl;
                }
            }

            for (int lev = 0; lev <= finest_level; ++lev)
            {
                amrex::Print() << "Reading MOST variables for face " << ori << std::endl;

                auto read_most_var = [&] (const std::string& name, MultiFab* dst) {
                    const std::string mf_name = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", name);
                    if (erf_checkpoint::file_exists_on_io(mf_name + "_H")) {
                        MultiFab m_var;
                        VisMF::Read(m_var, mf_name);
                        // The number of ghost cells depends on whether these live on a 2D or a 3D
                        // BoxArray (see WriteCheckpointFile), and a checkpoint written before the
                        // fix for issue #3560 may have fewer than the destination holds, so only
                        // fill as many ghost cells as both sides have
                        IntVect ng = amrex::min(m_var.nGrowVect(), dst->nGrowVect());
                        dst->ParallelCopy(m_var, 0, 0, 1, ng, ng, geom[lev].periodicity());
                        // The file's ghost cells may be stale (never filled before the
                        // write). As copy sources they reach valid cells through periodic
                        // images, so copy again from the valid cells alone; only
                        // domain-boundary ghosts keep the file's values.
                        dst->ParallelCopy(m_var, 0, 0, 1, IntVect(0), ng, geom[lev].periodicity());
                        return true;
                    }
                    return false;
                };

                // U*
                read_most_var("Ustar" + face, m_SurfaceLayer[ori]->get_u_star(lev));

                // W*
                read_most_var("Wstar" + face, m_SurfaceLayer[ori]->get_w_star(lev));

                // T*
                read_most_var("Tstar" + face, m_SurfaceLayer[ori]->get_t_star(lev));

                // Q*
                read_most_var("Qstar" + face, m_SurfaceLayer[ori]->get_q_star(lev));

                // Olen
                read_most_var("Olen" + face, m_SurfaceLayer[ori]->get_olen(lev));

                // T*
                read_most_var("Tsurf" + face, m_SurfaceLayer[ori]->get_t_surf(lev));

                // Qsurf
                read_most_var("Qsurf" + face, m_SurfaceLayer[ori]->get_q_surf(lev));

                // PBLH
                read_most_var("PBLH" + face, m_SurfaceLayer[ori]->get_pblh(lev));

                // Z0
                read_most_var("Z0" + face, m_SurfaceLayer[ori]->get_z0(lev));
                if (solverChoice.terrain_type == TerrainType::EB) {
                    // Periodic copies of checkpoint ghosts can disagree at the
                    // physical z boundaries, where no valid source overwrites
                    // them. EB roughness is a horizontal map: restore its
                    // vertical ghosts from the now-restored interior columns.
                    MultiFab& z0 = *m_SurfaceLayer[ori]->get_z0(lev);
                    for (MFIter mfi(z0); mfi.isValid(); ++mfi) {
                        const int klo = mfi.validbox().smallEnd(2);
                        const int khi = mfi.validbox().bigEnd(2);
                        const auto a = z0.array(mfi);
                        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                            if (k < klo || k > khi) {
                                a(i,j,k) = a(i,j,amrex::Clamp(k,klo,khi));
                            }
                        });
                    }
                }

                // Older checkpoints can contain initialization sentinels in
                // immersed columns, which skip the usual MOST/LSM updates.
                m_SurfaceLayer[ori]->set_immersed_surface_params(lev);

                // The exponentially filtered averages.  We only mark the filter as initialized
                // if every piece of its state came back, so that a partial restore degrades to
                // "start the average over" instead of blending in whatever the containers hold.
                if (most_time_avg && (lev < static_cast<int>(most_avg_init.size())) && most_avg_init[lev]) {
                    bool restored_all = m_SurfaceLayer[ori]->set_mac_plane_avg(lev, most_plane_avg[lev]);
                    for (int iavg(0); iavg < m_SurfaceLayer[ori]->get_num_mac_avg(); ++iavg) {
                        restored_all = read_most_var("MOSTAvg" + std::to_string(iavg) + face,
                                                     m_SurfaceLayer[ori]->get_mac_avg_ptr(lev,iavg)) && restored_all;
                    }
                    if (restored_all) {
                        m_SurfaceLayer[ori]->set_mac_avg_initialized(lev);
                    } else {
                        amrex::Print() << "NOTE: the surface-layer time filter state at level " << lev
                                       << " is incomplete in this checkpoint; the filtered averages "
                                          "will start over" << std::endl;
                    }
                }
            }
        }
    }
}
