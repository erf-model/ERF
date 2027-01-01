#ifndef ERF_TOPOGRAPHIC_SHADING_H_
#define ERF_TOPOGRAPHIC_SHADING_H_

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <ERF_RadStruct.H>
#include <memory>

/** Surface-only correction of the radiation supplied to land models.
 * The atmospheric fluxes and heating remain the column solver's outputs.
 * Raw forcing is retained separately, including across radiation intervals,
 * so a refined level never interpolates an already corrected parent flux.
 */
class TopographicShading
{
public:
    // Same order as SurfaceModel's canonical radiation outputs.
    enum RadiationField { CosZen, Shortwave, DirectVis, DirectNir, DiffuseVis, DiffuseNir, Longwave, NRad };
    enum Diagnostic {
        Shadow,
        TerrainDirectFactor,
        BuildingDirectFactor,
        SurfaceDirectFactor,
        Incidence,
        UnshadedSW,
        TerrainSW,
        BuildingSW,
        SurfaceSW,
        BuildingShadow,
        NDiag
    };
    // Keep the AGL building height separate from terrain so vertical walls do
    // not enter the terrain-slope correction.
    enum GeometryField { Height, BuildingHeight, MapX, MapY, Latitude, Longitude, CosAlpha, SinAlpha, NGeom };

    void define_level (int lev, const amrex::BoxArray& ba2d,
                       const amrex::DistributionMapping& dm, const amrex::Geometry& geom);
    bool geometry_ready (int lev) const;
    bool forcing_ready (int lev) const;
    void initialize_geometry (int lev, const TopographicShadingChoice& choice,
                              const amrex::MultiFab& z_nd,
                              const amrex::MultiFab& map_x, const amrex::MultiFab& map_y,
                              const amrex::MultiFab* lat, const amrex::MultiFab* lon,
                              const amrex::MultiFab* building_height = nullptr);
    amrex::Vector<amrex::MultiFab*> raw_fields (int lev);
    amrex::MultiFab* raw (int lev);
    void set_raw_from_two_stream (int lev, const amrex::MultiFab& shortwave,
                                  const amrex::MultiFab& direct_shortwave,
                                  const amrex::MultiFab& longwave,
                                  const amrex::MultiFab& cos_zenith,
                                  amrex::Real visible_fraction);
    const amrex::MultiFab* diagnostics (int lev) const;
    void set_sun (int lev, double calday, double declin);
    void interpolate_from_coarse (int lev);
    // A cached nighttime mask is not valid when a TwoStream sweep first has a
    // direct beam.  This is level-wide because the search cache is refreshed
    // as a level-wide operation; with per-column lat/lon, a later local
    // sunrise waits for the next scheduled refresh.
    bool has_direct_sun (int lev) const;
    bool shadows_need_update (int lev, double time, amrex::Real interval,
                              bool level_has_direct_sun) const;
    void mark_shadows_updated (int lev, double time, bool level_has_direct_sun);
    void apply (int lev, const TopographicShadingChoice& choice,
                const amrex::Vector<amrex::MultiFab*>& destinations,
                bool update_shadows = true);

private:
    struct Level {
        amrex::Geometry geom;
        amrex::MultiFab ground, patch, raw, shadow, diagnostic;
        amrex::Vector<std::unique_ptr<amrex::MultiFab>> aliases;
        bool geometry_ready = false;
        bool forcing_ready = false;
        bool shadows_ready = false;
        bool shadows_had_direct_sun = false;
        double calday = 0, declin = 0;
        double shadow_update_time = 0;
    };
    amrex::Vector<std::unique_ptr<Level>> m_levels;
};
#endif
