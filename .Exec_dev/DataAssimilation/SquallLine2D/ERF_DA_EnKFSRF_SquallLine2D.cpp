#include <vector>
#include <stdexcept>
#include <cassert>
#include <algorithm>
#include <filesystem>

#include <ERF.H>
#include <ERF_DataStruct.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include "ERF_DA_EnKFSRF.H"

using namespace amrex;
namespace fs = std::filesystem;

// The observations are the x and y velocities
void
Apply_H(const amrex::MultiFab& x_mf,
        amrex::MultiFab& y_mf,
        const Vector<std::string>& varnames_obs)
{
    // Define y_mf with 2 velocity components
    y_mf.define(x_mf.boxArray(),
                x_mf.DistributionMap(),
                varnames_obs.size(),
                x_mf.nGrowVect());

    for (amrex::MFIter mfi(y_mf); mfi.isValid(); ++mfi)
    {
        const amrex::Box& bx = mfi.validbox();

        auto const& x = x_mf.const_array(mfi);
        auto const& y = y_mf.array(mfi);

        amrex::ParallelFor(bx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            y(i,j,k,0) = x(i,j,k,1); // density
            /*y(i,j,k,1) = x(i,j,k,1); // theta
            y(i,j,k,2) = x(i,j,k,2); // x velocity
            y(i,j,k,3) = x(i,j,k,3); // y velocity
            y(i,j,k,4) = x(i,j,k,4); // z velocity
            y(i,j,k,5) = x(i,j,k,5); // qv
            y(i,j,k,6) = x(i,j,k,6); // qc
            y(i,j,k,7) = x(i,j,k,7); // qrain*/
        });
    }
}

void
read_in_observations(const int& da_iter,
                     const Vector<std::string>& varnames_ens,
                     const Vector<std::string>& varnames_obs,
                     MultiFab& y_obs)
{
    const std::string obs_dir = "Observations";

    // Collect all files/directories
    std::vector<std::string> obs_files;

    for (const auto& entry : fs::directory_iterator(obs_dir))
    {
        obs_files.push_back(entry.path().string());
    }

    // Sort alphabetically
    std::sort(obs_files.begin(), obs_files.end());

    // Check bounds
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        da_iter >= 0 && da_iter < obs_files.size(),
        "da_iter exceeds number of observation files");

    // Select file
    const std::string& pf_path = obs_files[da_iter];

    amrex::Print() << "Reading observation file: "
                   << pf_path << "\n";

    PlotFileData pf(pf_path);

    const BoxArray& ba = pf.boxArray(0);
    const DistributionMapping& dm = pf.DistributionMap(0);

    int ncomp = varnames_ens.size();

    MultiFab mf_ens;
    mf_ens.define(ba, dm, ncomp, 0);

    read_plot_file(pf, varnames_ens, mf_ens);

    Apply_H(mf_ens, y_obs, varnames_obs);
}

void compute_R_diag_vals(Vector<Real>& R_diag)
{
    // Set the size to 2
    R_diag.resize(1,0.01);

    R_diag[0] = 1.0; //density
    /*R_diag[1] = 1.0; // theta
    R_diag[2] = 1.0; // x_velocity
    R_diag[3] = 1.0; // y_velocity
    R_diag[4] = 0.25; // z_velocity
    R_diag[5] = 2.5e-7; // qv
    R_diag[6] = 1e-8; // qc
    R_diag[7] = 1e-8; // qrain*/
}
