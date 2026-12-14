#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>

namespace {

using amrex::Box;
using amrex::BoxArray;
using amrex::DistributionMapping;
using amrex::MFIter;
using amrex::MultiFab;
using amrex::ParallelFor;
using amrex::PlotFileData;
using amrex::Real;

bool has_variable (const PlotFileData& plotfile, const std::string& name)
{
    const auto& names = plotfile.varNames();
    return std::find(names.begin(), names.end(), name) != names.end();
}

Real scaled_tolerance (Real scale, Real factor)
{
    return factor * std::numeric_limits<Real>::epsilon() *
           std::max(Real(1.0), std::abs(scale));
}

int fail (const std::string& message)
{
    std::cerr << "TriplyPeriodicAnelasticCheck: " << message << "\n";
    return 1;
}

} // namespace

int main (int argc, char** argv)
{
    if (argc != 7 && argc != 8) {
        std::cerr << "usage: checker plotfile_a plotfile_b shift_x shift_y shift_z tol [compressible]\n";
        return 2;
    }

    amrex::Initialize(argc, argv, false);
    int exit_code = 0;
    {
        const std::string plt_a_name(argv[1]);
        const std::string plt_b_name(argv[2]);
        const int shift_x = std::atoi(argv[3]);
        const int shift_y = std::atoi(argv[4]);
        const int shift_z = std::atoi(argv[5]);
        const Real user_tol = static_cast<Real>(std::atof(argv[6]));
        // A fully compressible run is not divergence-free, so it skips the divU check
        const bool compressible = (argc == 8 && std::string(argv[7]) == "compressible");

        PlotFileData plt_a(plt_a_name);
        PlotFileData plt_b(plt_b_name);

        const std::string required[] = {
            "density", "theta", "scalar",
            "x_velocity", "y_velocity", "z_velocity", "divU"
        };
        for (const auto& name : required) {
            if (!has_variable(plt_a, name) || !has_variable(plt_b, name)) {
                exit_code = fail("missing required plot variable " + name);
                break;
            }
        }

        const Box domain_a = plt_a.probDomain(0);
        const Box domain_b = plt_b.probDomain(0);
        if (exit_code == 0 && domain_a != domain_b) {
            exit_code = fail("plotfile domains do not match");
        }

        if (exit_code == 0) {
            MultiFab divu_a = plt_a.get(0, "divU");
            MultiFab divu_b = plt_b.get(0, "divU");
            MultiFab zvel_a = plt_a.get(0, "z_velocity");
            MultiFab rho_a  = plt_a.get(0, "density");
            MultiFab rho_b  = plt_b.get(0, "density");

            if (!divu_a.is_finite() || !divu_b.is_finite() ||
                !zvel_a.is_finite() || !rho_a.is_finite() || !rho_b.is_finite()) {
                exit_code = fail("non-finite diagnostic or density field");
            } else {
                const Real max_divu_a = divu_a.norm0(0, 0, false);
                const Real max_divu_b = divu_b.norm0(0, 0, false);
                const Real max_w_a    = zvel_a.norm0(0, 0, false);
                const Real npts       = static_cast<Real>(domain_a.d_numPts());
                const Real mean_rho_a = rho_a.sum(0) / npts;
                const Real mean_rho_b = rho_b.sum(0) / npts;
                const Real rho_drift  = std::abs(mean_rho_a - mean_rho_b);
                const Real div_limit  = std::max(user_tol, scaled_tolerance(Real(1.0), Real(512.0)));

                if (max_w_a <= Real(1.0e-4)) {
                    exit_code = fail("z_velocity remained near zero; vertical periodic transport was not exercised");
                } else if (!compressible && (max_divu_a > div_limit || max_divu_b > div_limit)) {
                    std::cerr << "max_divu_a=" << max_divu_a << " max_divu_b=" << max_divu_b
                              << " div_limit=" << div_limit << "\n";
                    exit_code = fail("divU exceeded tolerance");
                } else if (rho_drift > scaled_tolerance(mean_rho_a, Real(128.0))) {
                    std::cerr << "rho_drift=" << rho_drift << "\n";
                    exit_code = fail("mean density drifted between runs");
                }
            }
        }

        if (exit_code == 0) {
            BoxArray single_ba(domain_a);
            DistributionMapping single_dm(single_ba);

            const int dom_lo_x = domain_a.smallEnd(0);
            const int dom_lo_y = domain_a.smallEnd(1);
            const int dom_lo_z = domain_a.smallEnd(2);
            const int nx = domain_a.length(0);
            const int ny = domain_a.length(1);
            const int nz = domain_a.length(2);

            const std::string compared_vars[] = {
                "density", "theta", "scalar",
                "x_velocity", "y_velocity", "z_velocity"
            };

            for (const auto& var : compared_vars) {
                MultiFab src_a = plt_a.get(0, var);
                MultiFab src_b = plt_b.get(0, var);
                if (!src_a.is_finite() || !src_b.is_finite()) {
                    exit_code = fail("non-finite field " + var);
                    break;
                }

                const Real scale = std::max(Real(1.0), src_a.norm0(0, 0, false));
                const Real tol   = std::max(user_tol * scale, scaled_tolerance(scale, Real(512.0)));

                MultiFab full_a(single_ba, single_dm, 1, 0);
                MultiFab full_b(single_ba, single_dm, 1, 0);
                MultiFab diff_mf(single_ba, single_dm, 1, 0);
                full_a.ParallelCopy(src_a, 0, 0, 1, 0, 0);
                full_b.ParallelCopy(src_b, 0, 0, 1, 0, 0);

                for (MFIter mfi(diff_mf); mfi.isValid(); ++mfi) {
                    const Box& bx = mfi.validbox();
                    const auto arr_a = full_a.const_array(mfi);
                    const auto arr_b = full_b.const_array(mfi);
                    const auto err   = diff_mf.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                        const int ia = dom_lo_x + (((i - dom_lo_x + shift_x) % nx + nx) % nx);
                        const int ja = dom_lo_y + (((j - dom_lo_y + shift_y) % ny + ny) % ny);
                        const int ka = dom_lo_z + (((k - dom_lo_z + shift_z) % nz + nz) % nz);
                        err(i, j, k) = std::abs(arr_b(i, j, k) - arr_a(ia, ja, ka));
                    });
                }
                amrex::Gpu::streamSynchronize();

                const Real max_err = diff_mf.norm0(0, 0, false);
                std::cout << "var=" << var << " max_err=" << max_err << " tol=" << tol << "\n";
                if (max_err > tol) {
                    exit_code = fail("periodic shift/solver comparison failed for " + var);
                    break;
                }
            }
        }
    }
    amrex::Finalize();
    return exit_code;
}
