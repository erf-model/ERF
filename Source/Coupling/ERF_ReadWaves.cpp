#ifdef ERF_USE_WW3_COUPLING

#include <ERF.H>
#include <ERF_Utils.H>
#include <mpi.h>
#include <AMReX_MPMD.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Geometry.H>
#include <AMReX_Box.H>
#include <cmath>
#include <time.h>
#include <iostream>

using namespace amrex;


void
ERF::read_waves (int lev)
{
         double clkStart, timedif;
         clkStart = (double) clock() / CLOCKS_PER_SEC;

    int rank_offset = amrex::MPMD::MyProc() - amrex::ParallelDescriptor::MyProc();
    int this_root, other_root;
    if (rank_offset == 0) { // First program
        this_root = 0;
        other_root = amrex::ParallelDescriptor::NProcs();
    } else {
        this_root = rank_offset;
        other_root = 0;
    }

    int nx=2147483647;
    int ny=2147483647; // sanity check

    //
    // JUST RECEIVED -- only the root of this program receives the dimensions from WW3.
    //
    // NOTE: the broadcast of those dimensions must happen outside this test *and* outside
    //       the MFIter below, because it is a collective over this program's communicator
    //       while both the test and the MFIter (whose MultiFab has a single box, owned by
    //       rank 0) are entered by exactly one rank.
    //
    if (amrex::MPMD::MyProc() == this_root) {
        if (rank_offset == 0) // First program
        {
            MPI_Recv(&nx, 1, MPI_INT, other_root, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(&ny, 1, MPI_INT, other_root, 7, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
        else // Second program
        {
            MPI_Recv(&nx, 1, MPI_INT, other_root, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Recv(&ny, 1, MPI_INT, other_root, 6, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }

    // The receives above are done by the root of this program, which is rank 0 of this
    //    program's communicator, so that is the root of the broadcast
    ParallelDescriptor::Bcast(&nx, 1, ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&ny, 1, ParallelDescriptor::IOProcessorNumber());

    for ( MFIter mfi(*Hwave_onegrid[lev],false); mfi.isValid(); ++mfi)
    {
        const auto & bx = mfi.validbox();

        amrex::Print() <<  " Just called ERF::read_waves to receive from WW3 " << bx << std::endl;
        amrex::Array4<Real> my_H_arr = Hwave_onegrid[lev]->array(mfi);
        amrex::Array4<Real> my_L_arr = Lwave_onegrid[lev]->array(mfi);

        Real* my_H_ptr = my_H_arr.dataPtr();
        Real* my_L_ptr = my_L_arr.dataPtr();

        if((nx)*(ny) > 0) {
            int nsealm = (nx)*ny;

            // MPI_Recv writes nsealm values straight into the FAB storage, so they must fit
            const Long fab_npts = (*Hwave_onegrid[lev])[mfi].box().numPts();
            if (static_cast<Long>(nx)*static_cast<Long>(ny) > fab_npts ||
                static_cast<Long>(nx)*static_cast<Long>(ny) > (*Lwave_onegrid[lev])[mfi].box().numPts()) {
                Abort("read_waves: WW3 sent nx*ny = " + std::to_string(static_cast<Long>(nx)*ny) +
                      " wave values, more than the " + std::to_string(fab_npts) +
                      " the Hwave/Lwave storage holds");
            }

            if (amrex::MPMD::MyProc() == this_root) {
                if (rank_offset == 0) // the first program
                {
                    MPI_Recv(my_H_ptr, nsealm, MPI_DOUBLE, other_root, 3, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    MPI_Recv(my_L_ptr, nsealm, MPI_DOUBLE, other_root, 5, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                }
                else // the second program
                {
                    MPI_Recv(my_H_ptr, nsealm, MPI_DOUBLE, other_root, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                    MPI_Recv(my_L_ptr, nsealm, MPI_DOUBLE, other_root, 4, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                }
            }

            amrex::AllPrintToFile("output_HS_cpp.txt")<<FArrayBox(my_H_arr)<<std::endl;
            amrex::AllPrintToFile("output_L_cpp.txt")<<FArrayBox(my_L_arr)<<std::endl;
        }
    }

    amrex::Print() <<  " Just called received HS and LM from WW3 "  << std::endl;

    copy_wave_fields(lev, *Hwave_onegrid[lev], *Lwave_onegrid[lev]);

    for (MFIter mfi(*Hwave[lev],TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Box bx = mfi.tilebox();
        const Array4<Real const>& Hwave_arr = Hwave[lev]->const_array(mfi);
        const Array4<int>& Lmask_arr = lmask_lev[lev][0]->array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (Hwave_arr(i,j,k)<0) {
                Lmask_arr(i,j,k) = 1;
            } else {
                Lmask_arr(i,j,k) = 0;
            }
        });
    }
    // The surface layer reads the mask in its halo too (the SST producers)
    lmask_lev[lev][0]->FillBoundary(geom[lev].periodicity());

    //    amrex::Real myclock = ParallelDescriptor::second();
    //     amrex::AllPrintToFile("timer.txt") << "At " << myclock << " seconds, I reached the end of read_waves" << std::endl;

    timedif = ( ((double) clock()) / CLOCKS_PER_SEC) - clkStart;

     amrex::AllPrintToFile("timer.txt") << "It took " << timedif
                                        << " seconds to reach the end of read_waves"
                                        << std::endl;
}

void
ERF::send_to_ww3 (int lev)
{
    double clkStart, timedif;
    clkStart = (double) clock() / CLOCKS_PER_SEC;

    // The wind speed and direction at 10 m, gathered onto the single box on rank 0 that
    //    the wave fields arrive on
    MultiFab wind_speed, wind_dir;
    wave_forcing_wind(lev, wind_speed, wind_dir);

    MultiFab speed_onegrid(Hwave_onegrid[lev]->boxArray(), Hwave_onegrid[lev]->DistributionMap(), 1, 0);
    MultiFab dir_onegrid  (Hwave_onegrid[lev]->boxArray(), Hwave_onegrid[lev]->DistributionMap(), 1, 0);
    speed_onegrid.ParallelCopy(wind_speed);
    dir_onegrid.ParallelCopy(wind_dir);

    int rank_offset = amrex::MPMD::MyProc() - amrex::ParallelDescriptor::MyProc();
    int this_root, other_root;
    if (rank_offset == 0) { // First program
        this_root = 0;
        other_root = amrex::ParallelDescriptor::NProcs();
    } else {
        this_root = rank_offset;
        other_root = 0;
    }

    // Only rank 0 of this program owns the box, and it is the root that sends
    for (MFIter mfi(speed_onegrid); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        int n_elements = static_cast<int>(bx.numPts());

        // The kernels wrote the wind in device memory: copy it to the host, and wait
        //    for the copy, before reading it here
        FArrayBox magnitude_h(bx, 1, The_Pinned_Arena());
        FArrayBox theta_h    (bx, 1, The_Pinned_Arena());
        magnitude_h.template copy<RunOn::Device>(speed_onegrid[mfi], bx, 0, bx, 0, 1);
        theta_h.template    copy<RunOn::Device>(dir_onegrid[mfi],   bx, 0, bx, 0, 1);
        Gpu::streamSynchronize();
        const auto magnitude_h_arr = magnitude_h.const_array();
        const auto theta_h_arr     = theta_h.const_array();

        std::vector<Real> magnitude_values(n_elements);
        std::vector<Real> theta_values(n_elements);
        int counter = 0;
        for (BoxIterator bi(bx); bi.ok(); ++bi) {
            const IntVect iv = bi();
            magnitude_values[counter] = magnitude_h_arr(iv);
            theta_values[counter] = theta_h_arr(iv);
            amrex::AllPrintToFile("debug_send.txt")
                << "Index: " << counter
                << ", IntVect: (" << iv[0] << ", " << iv[1] << ", " << iv[2] << ")"
                << ", Magnitude: " << magnitude_values[counter]
                << ", Theta: " << theta_values[counter]
                << std::endl;
            ++counter;
        }

        amrex::Print()<< "Sending " << n_elements << " from ERF::send_to_ww3 now" << std::endl;

        if (amrex::MPMD::MyProc() == this_root) {
            if (rank_offset == 0) { // First program
                MPI_Send(&n_elements, 1, MPI_INT, other_root, 11, MPI_COMM_WORLD);
                MPI_Send(magnitude_values.data(), n_elements, MPI_DOUBLE, other_root, 13, MPI_COMM_WORLD);
                MPI_Send(theta_values.data(), n_elements, MPI_DOUBLE, other_root, 15, MPI_COMM_WORLD);
            }
            else // Second program
            {
                MPI_Send(&n_elements, 1, MPI_INT, other_root, 10, MPI_COMM_WORLD);
                MPI_Send(magnitude_values.data(), n_elements, MPI_DOUBLE, other_root, 12, MPI_COMM_WORLD);
                MPI_Send(theta_values.data(), n_elements, MPI_DOUBLE, other_root, 14, MPI_COMM_WORLD);
            }
        }
    } // mfi

    timedif = ( ((double) clock()) / CLOCKS_PER_SEC) - clkStart;
    amrex::AllPrintToFile("timer.txt") << "It took " << timedif
                                       << " seconds to reach the end of send_to_WW3"
                                       << std::endl;
}
#endif
