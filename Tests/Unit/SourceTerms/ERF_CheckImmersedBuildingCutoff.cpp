#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>

int main (int argc, char** argv)
{
    if (argc != 3) {
        std::cerr << "usage: erf_immersed_cutoff_check plotfile active|coarse|active_native|coarse_native|coarse_ibseb|disabled_ibseb|buffered|fitted_split_z|water_active|water_restored|building_height\n";
        return 2;
    }

    amrex::Initialize(argc, argv, false);
    const std::string mode(argv[2]);
    amrex::PlotFileData plotfile(argv[1]);
    if (mode == "building_height") {
        amrex::MultiFab height = plotfile.get(0, "building_heights");
        const auto height_min = height.min(0);
        const auto height_max = height.max(0);
        const bool passed = height_min == 0.0 && height_max == 40.0;
        if (!passed) {
            std::cerr << "Resolved building_heights=[" << height_min << ", "
                      << height_max << "]\n";
        }
        amrex::Finalize();
        return passed ? 0 : 1;
    }
    if (mode == "water_active" || mode == "water_restored") {
        amrex::MultiFab landmask = plotfile.get(0, "landmask");
        const auto land_min = landmask.min(0);
        const auto land_max = landmask.max(0);
        const bool passed = mode == "water_active"
            ? (land_min == 0.0 && land_max == 2.0)
            : (land_min == 0.0 && land_max == 0.0);
        if (!passed) {
            std::cerr << "Immersed building " << mode << " landmask=["
                      << land_min << ", " << land_max << "]\n";
        }
        amrex::Finalize();
        return passed ? 0 : 1;
    }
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
    } else if (mode == "fitted_split_z") {
        // The building roof is well above the first 16-cell z tile.  A one-FAB search used
        // to truncate it there; a full-column search must retain solid cells above k = 20.
        int highest_solid = -1;
        bool split_in_z = false;
        const amrex::Box level_box = mask.boxArray().minimalBox();
        for (int ibox = 0; ibox < mask.boxArray().size(); ++ibox) {
            const amrex::Box& bx = mask.boxArray()[ibox];
            split_in_z = split_in_z || bx.smallEnd(2) > level_box.smallEnd(2);
        }
        for (amrex::MFIter mfi(mask); mfi.isValid(); ++mfi) {
            const auto arr = mask.const_array(mfi);
            const amrex::Box bx = mfi.validbox();
            for (int k = bx.smallEnd(2); k <= bx.bigEnd(2); ++k) {
                for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
                    for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                        if (arr(i,j,k) > 0.5) { highest_solid = std::max(highest_solid, k); }
                    }
                }
            }
        }
        amrex::ParallelDescriptor::ReduceIntMax(highest_solid);
        passed = split_in_z && highest_solid > 20;
        if (!passed) {
            std::cerr << "Fitted immersed-building split-z check: highest solid k = "
                      << highest_solid << ", split in z = " << split_in_z << "\n";
        }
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
