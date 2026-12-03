#include <iostream>
#include <AMReX.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_ParallelDescriptor.H>
#include "ERF.H"
#include <filesystem>

std::string inputs_name;

using namespace amrex;
namespace fs = std::filesystem;

/**
 * Function to set the refine_grid_layout flags to (1,1,0) by default
 * since the ERF default is different from the amrex default (1,1,1)
 * Also set max_grid_size to very large since the only reason for
 * chopping grids is if Nprocs > Ngrids
*/
void add_par () {
   ParmParse pp("amr");

   pp.add("refine_grid_layout_x",1);
   pp.add("refine_grid_layout_y",1);
   pp.add("refine_grid_layout_z",0);

   pp.add("n_proper",2);

   int max_grid_size = 2048;
   pp.queryAdd("max_grid_size",max_grid_size);

   int blocking_factor = 1;
   pp.queryAdd("blocking_factor",blocking_factor);

   int n_error_buf = 0;
   pp.queryAdd("n_error_buf",n_error_buf);
}

/**
 * Main driver -- ensemble wrapper around ERF
*/
int main (int argc, char* argv[])
{

#ifdef AMREX_USE_MPI
    MPI_Init(&argc, &argv);
#endif

    if (argc < 2) {
        ERF::print_usage(MPI_COMM_WORLD, std::cout);
        ERF::print_error(
            MPI_COMM_WORLD, "No input file provided. Exiting!!");
        return 1;
    }

    for (int i = 1; i < argc; i++) {
        const std::string param(argv[i]);
        if ((param == "--help") || (param == "-h") || (param == "--usage")) {
            ERF::print_banner(MPI_COMM_WORLD, std::cout);
            ERF::print_usage(MPI_COMM_WORLD, std::cout);
            return 0;
        }
    }

    if (!amrex::FileSystem::Exists(std::string(argv[1]))) {
        ERF::print_usage(MPI_COMM_WORLD, std::cout);
        ERF::print_error(
            MPI_COMM_WORLD,
            "Input file does not exist = " + std::string(argv[1]) + ". Exiting!!");
        return 1;
    }

    for (int i = 1; i < argc; i++) {
        if (std::string(argv[i]) == "--describe") {
            ERF::writeBuildInfo(std::cout);
            return 0;
        }
    }

    amrex::Initialize(argc,argv,true,MPI_COMM_WORLD,add_par);

    if (!strchr(argv[1], '=')) {
        inputs_name = argv[1];
    }

    BL_PROFILE_VAR("main()", pmain);

    const Real strt_total = amrex::second();

    // ------------------------------------------------------------
    // Ensemble control
    // ------------------------------------------------------------

    ParmParse pp_erf("erf");
    bool is_init_for_ensemble = false;
    pp_erf.query("is_init_for_ensemble", is_init_for_ensemble);

    ParmParse pp_ens("ensemble");

    int num_da_cycles = -1;
    pp_erf.query("num_da_cycles", num_da_cycles);

    if(num_da_cycles != -1 and !is_init_for_ensemble) {
        Abort("You are trying to run data assimilation by using the erf.num_da_cycles option. For this, you also "
              "have to specify erf.is_init_for_ensemble=true, as ensembles have to be run for data assimilation");
    }

    if(!is_init_for_ensemble) {
        num_da_cycles = 1;
    }

    int n_ens = 1;
    pp_ens.query("n_members", n_ens);

    Print() << "Doing data assimilation cycle 0 (initialization)" <<std::endl;

    // Check for spread-skill consistency

    // First create all ensemble members and write them as plotfiles
    // into separate subdirectories    
    for (int ens_no = 0; ens_no < n_ens; ++ens_no)
    {
        ERF erf;
        if(is_init_for_ensemble) {
            erf.SetDirsForPlotfilesAndCheckpointsForDA(0, ens_no);
        }
        // InitData already writes the plotfile plt00000 in the corresponding directory
        erf.InitData();
        
        ParallelDescriptor::Barrier();
        // Call the 
    }
    
    // Now all the ensembles are built and the spread-skill consistency check
    // can be done.

    {
        ERF tmp_erf_spread_skill;
        if(is_init_for_ensemble and num_da_cycles > 0) {
            tmp_erf_spread_skill.SpreadSkillConsistencyCheck_Idealized();
        }
    }
        ParallelDescriptor::Barrier();
    exit(0);

    // Perform data assimilation at initialization

    for (int ens_no = 0; ens_no < n_ens; ++ens_no)
    {
        ERF erf;

        if(is_init_for_ensemble) {
            erf.SetDirsForPlotfilesAndCheckpointsForDA(0, ens_no);
        }
        erf.InitData();
        ParallelDescriptor::Barrier();
    }

    ERF tmp_erf_init;
    if(is_init_for_ensemble and num_da_cycles > 0) {
        tmp_erf_init.PerformDataAssimilation(0);
    }

    Print() << "Data assimilation cycle 0 complete" << std::endl;

    // Data assimilation cycle loop
    for (int da_iter = 0; da_iter < num_da_cycles; ++da_iter) {
        Print() << "Doing data assimilation cycle " << da_iter <<std::endl;
        // Ensemble run loop
        for (int ens_no = 0; ens_no < n_ens; ++ens_no)
        {
            // --------------------------------------------------------
            // Fresh ERF instance per ensemble
            // --------------------------------------------------------
            ERF erf;

            if(is_init_for_ensemble) {
                erf.SetDirsForPlotfilesAndCheckpointsForDA(da_iter, ens_no);
            }
            // InitData() handles all the initialization including when doing a
            // restart. But in the inputs file, for DA runs, we do not specify a
            // erf.restart. So, the ERF class does not know it is a restart.
            // So, whenever InitData() is called, it just does the from-scratch
            // initialization, if restart_chkfile is not speficied.
            // So, for InitData () to do the restart pathway, the restart has
            // to be explicitly handled by specifying the restart_chkfile variable
            // for the corresponding ensemble.

            // So, for da_iter=0, ie. the first DA cycle, the simulation starts from scratch
            // for all ensembles, and for iteration da_iter>=1,
            // there has to be a erf.restart_chkfile specified (for each ensemble),
            // which is the checkpoint file which contains the latest updated ensemble after
            // data assimilation for that ensemble. The InitData then reads that checkpoint file
            // and continues the simulation from that.

            // This call will fill the restart_chkfile string
            if(da_iter > 0){
                erf.GetEnsembleCheckpointName(da_iter-1, ens_no);
            }
            erf.InitData();
            erf.Evolve();

            Real end_total = amrex::second() - strt_total;
            ParallelDescriptor::ReduceRealMax(
                end_total, ParallelDescriptor::IOProcessorNumber());

            if (erf.Verbose()) {
                amrex::Print() << "Ensemble " << ens_no
                              << " wallclock time: "
                               << end_total << '\n';
            }

            // --------------------------------------------------------
            // MPI barrier to ensure all ranks finish Evolve
            // --------------------------------------------------------
            ParallelDescriptor::Barrier();
        } // Ensemble run loop complete

        ERF tmp_erf;
        // This is only a post-processing step for visualization
        //tmp_erf.ComputeAndWriteEnsemblePerturbations(da_iter);

        // After all ensemble runs are complete, perform data assimilation
        if(is_init_for_ensemble and num_da_cycles > 0) {
            tmp_erf.PerformDataAssimilation(da_iter);
        }


    }

    BL_PROFILE_VAR_STOP(pmain);

    amrex::Finalize();

#ifdef AMREX_USE_MPI
    MPI_Finalize();
#endif

    return 0;
}
