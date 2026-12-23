#include <ERF_FireGrid.H>

using namespace amrex;

FireGrid
create_fire_grid(const BoxArray& ba_atm,
                 const DistributionMapping& dm_atm,
                 const Geometry& geom_atm,
                 int C)
{
    FireGrid fg;
    static_cast<SurfaceGrid&>(fg) = create_surface_grid(ba_atm, dm_atm, geom_atm, C, fire_coupling_names());
    return fg;
}

FireGridOverFinerLevel
create_fire_grid_over_finer_level (const FireGrid& anchor, const FireFinerLevel& level)
{
    if (level.ratio < 1 || anchor.C % level.ratio != 0) {
        Abort("[FIRE] erf.fire.finest_level_coupling: erf.fire.grid_ratio = " + std::to_string(anchor.C)
              + " must be a multiple of the refinement ratio " + std::to_string(level.ratio)
              + " between the fire grid's level and level " + std::to_string(level.lev)
              + ", so that each column of that level holds whole fire cells");
    }
    FireGridOverFinerLevel out;
    const int C = anchor.C / level.ratio;
    out.fg     = create_fire_grid(level.ba, level.xvel->DistributionMap(), level.geom, C);
    out.fg.lev = level.lev;
    out.offset = IntVect(out.fg.atm_lo[0]*C - anchor.atm_lo[0]*anchor.C,
                         out.fg.atm_lo[1]*C - anchor.atm_lo[1]*anchor.C, 0);
    return out;
}
