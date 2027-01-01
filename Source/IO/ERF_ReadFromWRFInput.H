/**
 * \file ERF_ReadFromWRFInput.H
 */
#ifndef ERF_READ_FROM_WRFINPUT_H_
#define ERF_READ_FROM_WRFINPUT_H_

#include <AMReX_Box.H>
#include <AMReX_IntVect.H>
#include <AMReX_Vector.H>

#include <string>

namespace erf_wrfinput {

/**
 * Shift horizontal WRF file coordinates into the ERF index space used by
 * init_from_wrfinput.  Keep k unchanged: WRF nests carry the parent's eta
 * column, while their horizontal origins may be cropped or offset.
 */
inline amrex::IntVect
file_to_erf_shift (const amrex::Box& erf_file_box,
                   const amrex::Box& file_subdomain)
{
    amrex::IntVect shift(0);
    shift[0] = erf_file_box.smallEnd(0) - file_subdomain.smallEnd(0);
    shift[1] = erf_file_box.smallEnd(1) - file_subdomain.smallEnd(1);
    return shift;
}

/** Map one file-coordinate box into the ERF index space used by init_from_wrfinput. */
inline amrex::Box
file_box_to_erf (amrex::Box file_box, const amrex::IntVect& shift)
{
    file_box.shift(shift);
    return file_box;
}

/**
 * Restrict a MultiFab box's fill region \p gbx (valid + ghosts) to the horizontal
 * footprint of one wrfinput file's \p sub_typed (sharing its x,y index type).
 *
 * Returns an empty Box when \p vbx does not intersect \p sub_typed horizontally
 * (i.e., the box belongs to a different sibling nest). When \p vbx lies inside
 * \p sub_typed (single-nest or disjoint sibling nests), returns \p gbx unchanged
 * so lateral ghosts clamp to the nest edge. When \p vbx spans touching sibling
 * nests, clips only the interior seam so adjacent nests are not overwritten.
 */
inline amrex::Box
subdomain_fill_box (const amrex::Box& gbx,
                    const amrex::Box& vbx,
                    const amrex::Box& sub_typed)
{
    amrex::Box vbx2d(vbx);
    amrex::Box sub2d(sub_typed);
    vbx2d.setRange(2, 0);
    sub2d.setRange(2, 0);
    if (!(vbx2d & sub2d).ok()) {
        return amrex::Box();
    }

    amrex::Box fill_bx = gbx;
    for (int d = 0; d < 2; ++d) {
        if (vbx.smallEnd(d) < sub_typed.smallEnd(d)) {
            fill_bx.setSmall(d, amrex::max(fill_bx.smallEnd(d), sub_typed.smallEnd(d)));
        }
        if (vbx.bigEnd(d) > sub_typed.bigEnd(d)) {
            fill_bx.setBig(d, amrex::min(fill_bx.bigEnd(d), sub_typed.bigEnd(d)));
        }
    }
    return fill_bx;
}

} // namespace erf_wrfinput

#ifdef ERF_USE_NETCDF
#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>
#include <ERF_TerrainReconstruction.H>
#include <ERF_WRFNestHierarchy.H>

void
read_wrfinput_hierarchy (const amrex::Vector<amrex::Vector<std::string>>& nc_init_file,
                         const amrex::Vector<amrex::IntVect>& ref_ratios,
                         int level0_dom_nz,
                         erf_wrf_nest::WRFNestHierarchy& out);

bool
read_noahmp_restart_nc_meta (const std::string& path,
                             erf_wrf_nest::NoahmpRestartNcMeta& meta_out,
                             std::string& error);

bool
write_noahmp_restart_nc_identity (const std::string& path,
                                  const erf_wrf_nest::NoahmpRestartEntry& entry,
                                  std::string& error);

bool
verify_noahmp_restart_nc_active_cells (const std::string& path,
                                       const erf_wrf_nest::NoahmpRestartEntry& entry,
                                       const amrex::BoxArray& active_grids,
                                       std::string& error);

void
init_terrain_from_wrfinput (int lev,
                            amrex::Geometry& geom,
                            const amrex::Real& z_top,
                            const amrex::Box& subdomain,
                            amrex::MultiFab* z_phys_nd,
                            const amrex::MultiFab& NC_PH_fab,
                            const amrex::MultiFab& NC_PHB_fab,
                            NodalTerrainReconstruction terrain_reconstruction);
void
read_from_wrfinput (int lev,
                    const amrex::Box& subdomain,
                    const std::string& fname,
                    amrex::FArrayBox& NC_fab,
                    const std::string& NC_name,
                    amrex::Geometry& geom,
                    int& use_theta_m,
                    int& success);

void
read_domain_from_wrfinput (const std::string& fname,
                           amrex::Vector<int>& n_cell,
                           amrex::Real& len_x,
                           amrex::Real& len_y,
                           amrex::Real& z_top);

void
check_wrfinput_geometry (int lev,
                         const std::string& fname,
                         const amrex::Geometry& geom,
                         int& use_theta_m);

int
wrfinput_var_box (const amrex::Box& subdomain_to_read,
                  const std::string& fname,
                  const std::string& NC_name,
                  amrex::Box& var_box);

void
read_region_from_wrfinput (const std::string& fname,
                           const std::string& NC_name,
                           const amrex::Box& var_box,
                           const amrex::Box& region,
                           amrex::FArrayBox& fab,
                           int max_readers);
#endif

#endif
