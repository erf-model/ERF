#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>

int main (int argc, char** argv)
{
    if (argc != 3) {
        std::cerr << "usage: erf_immersed_cutoff_check plotfile active|coarse|active_native|coarse_native|coarse_ibseb|disabled_ibseb|buffered\n";
        return 2;
    }

    amrex::Initialize(argc, argv, false);
    const std::string mode(argv[2]);
    amrex::PlotFileData plotfile(argv[1]);
    amrex::MultiFab mask = plotfile.get(mode == "buffered" ? 1 : 0, "terrain_IB_mask");
    amrex::MultiFab xvel = plotfile.get(0, "x_velocity");

    const auto mask_min = mask.min(0);
    const auto mask_max = mask.max(0);
    const auto u_min = xvel.min(0);
    const auto u_max = xvel.max(0);
    bool passed = false;
    const bool active = mode == "active" || mode == "active_native";
    const bool coarse = mode == "coarse" || mode == "coarse_native" ||
                        mode == "coarse_ibseb" || mode == "disabled_ibseb";
    const bool native = mode == "active_native" || mode == "coarse_native" ||
                        mode == "coarse_ibseb" || mode == "disabled_ibseb";
    if (active) {
        passed = mask_min < 0.01 && mask_max > 0.99;
    } else if (coarse) {
        passed = mask_min == 0.0 && mask_max == 0.0 &&
                 std::abs(u_min - 3.0) < 1.e-6 && std::abs(u_max - 3.0) < 1.e-6;
    } else if (mode == "buffered") {
        // The box geometry fills the fine patch at k=0. Only the two-cell
        // outer strip is empty; interior FAB seams must remain solid.
        const amrex::Box patch = mask.boxArray().minimalBox();
        passed = true;
        bool saw_interior = false;
        for (amrex::MFIter mfi(mask); mfi.isValid(); ++mfi) {
            const auto arr = mask.const_array(mfi);
            const amrex::Box bx = mfi.validbox();
            for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                    const int dist = std::min({i - patch.smallEnd(0), patch.bigEnd(0) - i,
                                               j - patch.smallEnd(1), patch.bigEnd(1) - j});
                    const bool interior = dist >= 2;
                    saw_interior = saw_interior || interior;
                    if (interior ? arr(i,j,0) < 0.99 : arr(i,j,0) != 0.0) {
                        passed = false;
                    }
                }
            }
        }
        passed = passed && saw_interior;
    }
    if (!passed) {
        std::cerr << "Immersed building cutoff (" << mode << "): mask=["
                  << mask_min << ", " << mask_max << "], x_velocity=["
                  << u_min << ", " << u_max << "]\n";
    }
    if (native) {
        constexpr std::array<const char*, 3> directions = {"x", "y", "z"};
        for (const char* dir : directions) {
            const std::string name = std::string("terrain_blank_") + dir + "face";
            amrex::PlotFileData face_plotfile(std::string(argv[1]) + "_terrain_blank_" + dir + "face");
            amrex::MultiFab face_mask = face_plotfile.get(0, name);
            const auto face_min = face_mask.min(0);
            const auto face_max = face_mask.max(0);
            const bool face_ok = active ? (face_min < 0.01 && face_max > 0.99)
                                        : (face_min == 0.0 && face_max == 0.0);
            if (!face_ok) {
                passed = false;
                std::cerr << name << "=[" << face_min << ", " << face_max << "]\n";
            }
        }
    }
    amrex::Finalize();
    return passed ? 0 : 1;
}
