#ifndef ERF_TWO_STREAM_RADIATION_H_
#define ERF_TWO_STREAM_RADIATION_H_

#include <memory>
#include <string>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <ERF_RadStruct.H>
#include <ERF_LandSurface.H>
#include <ERF_RadiationDiagnostics.H>
#include <ERF_TwoStreamCanopyForcing.H>
#include <ERF_ForceRestoreLand.H>
#include <ERF_SEBSurfaceMaps.H>

struct TwoStreamParams;

/**
 * @brief The two-stream radiation model (erf.radiation_model = TwoStream).
 *
 * Owns everything the model keeps between steps: the per-level surface
 * property fields it falls back on when no land-surface model and no
 * force-restore balance supply them, and the domain-mean flux diagnostics of
 * the last column sweep. With erf.radiation.seb_enable the ground is the
 * force-restore balance (ForceRestoreLand), which ERF owns and attaches
 * (attach_land): the sweep reads its albedo, emissivity and skin and writes the
 * net shortwave and longwave it absorbs, and advance() calls its forcing fill
 * before the dycore and its step after. ERF holds one instance and calls it
 * only after testing `solverChoice.rad_type == RadiationType::TwoStream`;
 * every method here checks the same predicate and returns without acting
 * otherwise.
 *
 * Lifecycle:
 *  - resize(nlevs) once at construction (before the inputs are read);
 *  - define_level(lev, radChoice, rdOcp, ba2d, dm, ba, domain, supply_land_forcing)
 *    whenever a level is (re)built;
 *  - advance(...) twice per step: "pre_dycore" runs the column sweep on the
 *    old state and writes the heating rates, "post_dycore" reuses that
 *    sweep's flux diagnostics and has the balance advance its state by dt_step;
 *  - write_land_forcing(...) after a sweep, when a land-surface model integrates
 *    on the radiation this model computes (see supply_land_forcing);
 *  - supply_canopy_forcing(...) once, when the building faces of the
 *    immersed-boundary balance take their radiation from the sweep
 *    (erf.ibseb.radiation = two_stream), and canopy_forcing(...) after each sweep;
 *  - set_building_cover(...) once, when the columns are to see the buildings of the
 *    immersed-boundary balance (erf.ibseb.two_stream_buildings), and
 *    ground_shadow_for_step(...) every step, for the balance to fill with the
 *    buildings' shadow on the ground;
 *  - the force-restore state, its checkpoint and its hydrology are ForceRestoreLand's.
 *
 * The heating-rate MultiFab itself stays in ERF, since RRTMGP writes the
 * same 2-component (SW, LW) array and the RhoTheta source term and the
 * plotfile read it without caring which model filled it.
 */
class TwoStreamRadiation
{
public:
    TwoStreamRadiation () = default;

    /** @brief Size the per-level containers; no allocation happens here. */
    void resize (int nlevs_max);

    /** @brief True once a level has been defined with the model selected. */
    [[nodiscard]] bool active () const {
        return (m_rad != nullptr) && m_rad->enabled;
    }

    /**
     * @brief Read-only view of the per-level surface temperature the sweep falls back on:
     * the force-restore skin (ForceRestoreLand::seb_t_sfc) when the balance is on, the
     * model's own field (erf.rad_t_sfc) otherwise.
     */
    [[nodiscard]] const amrex::MultiFab* prognostic_surface_temperature_state (int lev) const noexcept {
        if (land_on()) { return m_land->seb_t_sfc(lev); }
        return (lev >= 0 && lev < static_cast<int>(m_t_sfc.size()))
            ? m_t_sfc[lev].get() : nullptr;
    }

    /**
     * @brief Hand the model the force-restore ground it drives (erf.radiation.seb_enable).
     * ERF owns the object and attaches it once, before any level is defined; with the
     * balance on, the sweep reads the ground's albedo, emissivity and skin from it and
     * writes the net shortwave and longwave it absorbs into it.
     */
    void attach_land (ForceRestoreLand* land) noexcept { m_land = land; }


    /**
     * @brief Allocate the 2D surface fields of one level on the given
     * horizontal BoxArray and fill them with the scalar defaults. A no-op
     * unless rad_choice.rad_type == TwoStream.
     *
     * The column sweep needs every box of @p ba to span @p domain in z,
     * because it applies the top-of-atmosphere and surface boundary
     * conditions at the ends of a box. A fine level that does not takes its
     * fields from its parent; a level 0 that does not is rejected before this
     * is called (ERF::check_rad_level_grids), and is only asserted here.
     *
     * @param lev        level
     * @param rad_choice the model's inputs
     * @param ba2d       horizontal BoxArray the 2D surface fields live on
     * @param dm         distribution mapping shared with the level's state
     * @param ba         the level's 3D BoxArray (z span asserted on level 0)
     * @param domain     the level's domain Box
     * @param supply_land_forcing allocate the downwelling SW, downwelling LW and
     *                   cos(zenith) fields the sweep fills for a land-surface model
     *                   (SolverChoice::rad_feeds_lsm()); off, the sweep does no
     *                   extra work and the fields do not exist
     * @param retain_direct_shortwave retain the surface direct beam so SLM can
     *                   receive direct/diffuse VIS/NIR forcing and terrain or
     *                   building shading can separate direct from diffuse SW
     * @param ground_shading the topographic correction shades the force-restore ground
     *                   (SolverChoice::topo_shades_seb_ground()): the surface forcing
     *                   fields are made for it as for a land model, and on a level that
     *                   sweeps its columns with the ground on the sweep's shortwave the
     *                   absorbed beam and the direct factor (set_ground_direct_factor())
     *                   are kept
     */
    void define_level (int lev,
                       const RadChoice& rad_choice,
                       amrex::Real rdOcp,
                       const amrex::BoxArray& ba2d,
                       const amrex::DistributionMapping& dm,
                       const amrex::BoxArray& ba,
                       const amrex::Box& domain,
                       bool supply_land_forcing = false,
                       bool retain_direct_shortwave = false,
                       bool ground_shading = false);

    /**
     * @brief One radiation call at one level.
     *
     * @param lev        level
     * @param nstep      step number, used as the diagnostics row index
     * @param time       time logged with the diagnostics row [s]
     * @param dt_step    step size, used by the SEB Euler update [s]
     * @param call_site  "pre_dycore" (column sweep + diagnostics) or
     *                   "post_dycore" (cached diagnostics + SEB update)
     * @param cons_old   old-state conserved variables of this level
     * @param z_phys_nd  nodal heights (layer interfaces), or nullptr on a uniform grid
     * @param geom       geometry of this level
     * @param lsm        land-surface model (queried for per-column fields)
     * @param radiation_inputs canonical surface-property inputs, in fixed order
     * @param noahmp_active whether Noah-MP diagnostics may be queried
     * @param qheating   2-component (SW, LW) heating-rate MultiFab of this
     *                   level, written at the pre-dycore call; may be nullptr
     * @param rad_fluxes 4-component (SW up, SW down, LW up, LW down) interface
     *                   fluxes of this level in RRTMGP's level layout (index k
     *                   the lower interface of layer k, the top of the
     *                   atmosphere in the z-ghost cell above the top layer),
     *                   written at the pre-dycore call; may be nullptr
     * @param t_surf     the surface layer's surface temperature, or nullptr;
     *                   used as the longwave boundary condition where no
     *                   land-surface field exists, as RRTMGP does
     * @param sfc_sens_flux the conservative heat flux (rho w'theta', z faces)
     *                   the zlo surface layer applies to this level, or
     *                   nullptr when it applies none; the surface energy
     *                   balance's H where no land-surface model supplies one
     *                   (see ERF_SEBTurbulentFlux.H)
     * @param sfc_laten_flux the moisture flux (rho w'qv', z faces) likewise,
     *                   for LE; nullptr without a moisture model
     * @param lat_m      per-column latitude [degrees], or nullptr (then
     *                   erf.rad_cons_lat); only the WRF/metgrid inits fill it
     * @param lon_m      per-column longitude [degrees], likewise
     * @param epoch_time seconds since 1970-01-01 00:00 UTC of this call
     *                   (start_time + time), the RRTMGP time base; double, as
     *                   RRTMGP keeps it, since a float cannot resolve a time
     *                   of day at ~1.7e9 s
     * @param have_datetime true when start_datetime (or a WRF/metgrid start
     *                   date) fixed the calendar; without it a dynamic sun
     *                   cannot be placed and the call aborts
     * @param land_mask  the level's land mask (ERF::lmask_lev: 0 water, 1 land, 2 a
     *                   building's column), one 2D box at k = 0 for each box of the
     *                   state, or nullptr (every column is land). The force-restore
     *                   balance is a model of soil, so a water column (mask 0) is not
     *                   its ground: its state is held (the snow layer's water is set to
     *                   zero), it is left out of the balance's
     *                   means and of the hydrology, and the sweep takes its surface
     *                   temperature from @p t_surf (the surface layer's sea surface
     *                   temperature) and not from the balance's skin.
     */
    void advance (int lev,
                  int nstep,
                  amrex::Real time,
                  amrex::Real dt_step,
                  const std::string& call_site,
                  const amrex::MultiFab& cons_old,
                  const amrex::MultiFab* z_phys_nd,
                  const amrex::Geometry& geom,
                  LandSurface& lsm,
                  const amrex::Vector<const amrex::MultiFab*>& radiation_inputs,
                  bool noahmp_active,
                  amrex::MultiFab* qheating,
                  amrex::MultiFab* rad_fluxes,
                  const amrex::MultiFab* t_surf,
                  const amrex::MultiFab* sfc_sens_flux,
                  const amrex::MultiFab* sfc_laten_flux,
                  const amrex::MultiFab* lat_m,
                  const amrex::MultiFab* lon_m,
                  double epoch_time,
                  bool have_datetime,
                  const amrex::iMultiFab* land_mask = nullptr,
                  const SEBSurfaceMaps& surface_maps = {});


    /**
     * @brief True when the ground balance of @p lev runs although the level takes its
     * radiation from its parent: a level above 0 whose boxes do not span the column
     * (rad_boxes_span_column() false) but all start on the ground (rad_boxes_on_ground()),
     * with the balance evolving its state (seb_prognostic_active()), no building cover and
     * no land-surface model forcing on the level. The balance there forms its net surface
     * fluxes from the parent's downwelling radiation (nest_downwelling()) and the level's
     * own albedo, emissivity and skin. @p ba and @p dom are the level's grids and domain.
     */
    [[nodiscard]] bool balance_on_nest (int lev, const amrex::BoxArray& ba, const amrex::Box& dom) const;

    /**
     * @brief Marks the net radiation of nest @p lev as not formed for this step, so the
     * balance step after the dycore does not run on that of an earlier step. ERF calls it
     * when it has no parent downwelling to hand the nest (ERF::fill_seb_nest_forcing()).
     */
    void invalidate_nest_radiation (int lev) {
        if (lev >= 0 && lev < static_cast<int>(m_flux_diag.size())) { m_flux_diag[lev] = FluxDiag{}; }
    }

    /**
     * @brief The topographic correction's direct factor of this level's last sweep
     * (TopographicShading::SurfaceDirectFactor, component @p comp of @p src): the update
     * after the dycore takes (1 - factor) of the ground's absorbed beam off its net
     * shortwave, once per sweep. Called between the sweep and that update; a no-op on a
     * level that does not shade its ground (shades_ground()).
     */
    void set_ground_direct_factor (int lev, const amrex::MultiFab& src, int comp);

    /** @brief True when define_level kept the ground's beam and direct factor on @p lev. */
    [[nodiscard]] bool shades_ground (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_ground_direct_factor.size()) &&
               m_ground_direct_factor[lev] != nullptr;
    }

    /** @brief True when define_level allocated the land-model forcing fields on @p lev. */
    [[nodiscard]] bool supplies_land_forcing (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_sw_dn_sfc.size()) && m_sw_dn_sfc[lev] != nullptr;
    }

    /**
     * @brief The surface forcing of the last sweep on @p lev (2D: i,j), or nullptr when
     * the level does not supply it: total downwelling shortwave [W/m^2], downwelling
     * longwave [W/m^2] and the cosine of the solar zenith angle floored at zero [1].
     * lsm_undefined until a sweep has run on the level, so a copy made before one is
     * caught by the land model's missing-input check instead of reading as zero.
     */
    [[nodiscard]] const amrex::MultiFab* land_forcing_sw_dn (int lev) const noexcept {
        return supplies_land_forcing(lev) ? m_sw_dn_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* land_forcing_lw_dn (int lev) const noexcept {
        return supplies_land_forcing(lev) ? m_lw_dn_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* land_forcing_cos_zenith (int lev) const noexcept {
        return supplies_land_forcing(lev) ? m_cos_zenith[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* land_forcing_direct_sw (int lev) const noexcept {
        return supplies_land_forcing(lev) ? m_sw_dir_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] double solar_calday (int lev) const noexcept { return m_solar_calday[lev]; }
    [[nodiscard]] double solar_declination (int lev) const noexcept { return m_solar_declin[lev]; }

    /**
     * @brief Copy the surface forcing of the last sweep on @p lev into a land-surface
     * model's radiation inputs. SLM additionally receives the four approximate
     * direct/diffuse VIS/NIR fields. A null destination is skipped. Each destination
     * must lie on this level's horizontal grids; see copy_surface_plane. Before the
     * level's first sweep this copies the lsm_undefined sentinel, not zero.
     */
    void write_land_forcing (int lev,
                             amrex::MultiFab* sw_flux_dn,
                             amrex::MultiFab* lw_flux_dn,
                             amrex::MultiFab* cos_zenith_angle,
                             amrex::MultiFab* sw_dir_vis = nullptr,
                             amrex::MultiFab* sw_dir_nir = nullptr,
                             amrex::MultiFab* sw_dif_vis = nullptr,
                             amrex::MultiFab* sw_dif_nir = nullptr) const;

    /**
     * @brief Have every later sweep on @p lev write what the building faces need
     * besides the interface fluxes (erf.ibseb.radiation = two_stream;
     * ERF_TwoStreamCanopyForcing.H): the direct beam on a horizontal surface at the
     * interfaces 0 .. @p m_top of each column, counted from the surface, and the
     * cosine of the zenith. Allocates one field on the level's horizontal grids given
     * those interfaces in z and one 2D field. Call after define_level(); a later
     * define_level() of the level (a regrid) drops the request.
     *
     * @param lev   level, which must have been defined; its sweep asserts that the
     *              columns reach @p m_top
     * @param m_top highest interface the faces read (IBFaceSet::top_sample_interface()),
     *              in [0, number of cells in z]
     * @param ground_albedo also keep the direct-beam albedo the sweep gives each column's
     *              ground (one more 2D field, TwoStreamCanopyView::ground_albedo_dir), for
     *              the faces of erf.ibseb.ground_view_shadow; without it that pointer is null
     */
    void supply_canopy_forcing (int lev, int m_top, bool ground_albedo = false);

    /** @brief True when supply_canopy_forcing() was called for @p lev since its last define_level(). */
    [[nodiscard]] bool supplies_canopy_forcing (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_canopy.size()) && m_canopy[lev] != nullptr;
    }

    /** Destinations for ERF's parent-to-child interpolation on a shallow level. */
    [[nodiscard]] amrex::MultiFab* canopy_beam_for_interpolation (int lev) noexcept {
        return supplies_canopy_forcing(lev) ? m_canopy[lev].get() : nullptr;
    }
    [[nodiscard]] amrex::MultiFab* canopy_cosine_for_interpolation (int lev) noexcept {
        return supplies_canopy_forcing(lev) ? m_canopy_cosz[lev].get() : nullptr;
    }
    [[nodiscard]] amrex::MultiFab* canopy_albedo_for_interpolation (int lev) noexcept {
        return supplies_canopy_forcing(lev) ? m_canopy_alb[lev].get() : nullptr;
    }
    void mark_canopy_interpolated (int lev, int nstep, double source_epoch_time) {
        AMREX_ALWAYS_ASSERT(supplies_canopy_forcing(lev));
        m_canopy_step[lev] = nstep;
        m_canopy_epoch_time[lev] = source_epoch_time;
    }

    /** UTC time of the sweep that produced this step's canopy, including through parent interpolation. */
    [[nodiscard]] double canopy_source_epoch_time (int lev, int nstep) const {
        AMREX_ALWAYS_ASSERT(supplies_canopy_forcing(lev) && m_canopy_step[lev] == nstep);
        return m_canopy_epoch_time[lev];
    }

    /**
     * @brief The beam and solar cosine supplied for @p nstep, by a sweep or
     * parent interpolation (the caller owns rad_fluxes), or an empty view
     * before this step's fields are ready.
     */
    [[nodiscard]] TwoStreamCanopyView canopy_forcing (int lev, int nstep) const noexcept {
        TwoStreamCanopyView v;
        if (supplies_canopy_forcing(lev) && m_canopy_step[lev] == nstep) {
            v.beam = m_canopy[lev].get();
            v.cos_zenith = m_canopy_cosz[lev].get();
            v.ground_albedo_dir = m_canopy_alb[lev].get();
        }
        return v;
    }

    /**
     * @brief Have the columns of @p lev see the buildings of the immersed-boundary
     * balance (erf.ibseb.two_stream_buildings). From now on, on this level:
     *  - the sweep writes no heating rate in a solid cell (blanking at or above 0.5):
     *    the light a building's cells would absorb is the roof's and the walls',
     *    which the balance takes at their own heights;
     *  - the ground balance (seb_enable) leaves a column whose bottom cell is solid,
     *    a building's footprint, alone: its state is held, it absorbs no shortwave and
     *    it is left out of the balance's means;
     *  - with the shortwave from the sweep (seb_use_radiation_fluxes, shortwave on) on a
     *    level that sweeps its own columns, the open ground loses the direct beam where
     *    the field of ground_shadow_for_step() says a building shades it, at the update
     *    after the dycore.
     * Copies what it needs from @p blanking (the solid cells up to the tallest building,
     * 4 bytes a cell, and the footprints), so the field may change or go afterwards.
     * Call after define_level(); a later define_level() of the level drops it.
     *
     * @param lev      level, which must have been defined
     * @param blanking the level's cell-centered blanking (ERF::terrain_blanking), on the
     *                 state's grids: 0 in the air, 1 inside a building
     * @param domain   the level's domain Box; its bottom cell is the ground's
     * @param take_ground_walls also take, at the update after the dycore, what the walls
     *                 send to the open ground (erf.ibseb.ground_sky_view, the field of
     *                 ground_walls_for_step()): only where the ground takes the shadow
     *                 and the longwave is on (takes_ground_walls())
     */
    void set_building_cover (int lev, const amrex::MultiFab& blanking, const amrex::Box& domain,
                             bool take_ground_walls = false, bool start_on_roofs = false);

    /// Components of the field of roofs_for_step().
    enum Roof : int { ROOF_SET = 0, ROOF_ALBEDO = 1, ROOF_EMISSIVITY = 2, ROOF_TEMPERATURE = 3, ROOF_LIT = 4, ROOF_NCOMP = 5 };

    /**
     * @brief True when the columns of @p lev under a building start on its roof
     * (erf.ibseb.two_stream_roofs; set_building_cover() with start_on_roofs, on a level
     * that sweeps its own columns): the one condition for the fields and for the sweep.
     */
    [[nodiscard]] bool starts_on_roofs (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_roof.size()) && m_roof[lev] != nullptr;
    }

    /**
     * @brief For each column of @p lev, the first cell above the building that stands on
     * its ground (the cell on the roof), or the bottom cell on open ground (2D: i,j);
     * nullptr unless starts_on_roofs(). A cell above the level's top means the building
     * fills the column. Solid cells above an air gap (an overhang) are not a roof here:
     * under an overhang above open ground the cell is the bottom cell, and under an
     * overhang above a lower roof it is the cell on that lower roof.
     */
    [[nodiscard]] const amrex::iMultiFab* roof_cell (int lev) const noexcept {
        return starts_on_roofs(lev) ? m_roof_k[lev].get() : nullptr;
    }

    /**
     * @brief The field the immersed-boundary balance fills, before the sweep of step
     * @p nstep, with the roof face of each column under a building (2D: i,j; ROOF_SET 1
     * where a roof face stands on roof_cell(), then its albedo, emissivity, skin
     * temperature and the share of the beam that reaches it), or nullptr unless
     * starts_on_roofs(). Marks the field as that step's:
     * the sweep stops unless the roofs are of its own step. Where ROOF_SET is 0 the
     * column keeps the ground as its lower boundary.
     */
    [[nodiscard]] amrex::MultiFab* roofs_for_step (int lev, int nstep);

    /** @brief True once roofs_for_step() has been called for @p lev since its building cover was set. */
    [[nodiscard]] bool roofs_given (int lev) const noexcept {
        return starts_on_roofs(lev) && m_roof_step[lev] >= 0;
    }

    /** @brief True when the ground balance of @p lev takes what the walls send it (see set_building_cover()): the one condition for the field, what the sweep keeps for it, and the shortwave and longwave terms. */
    [[nodiscard]] bool takes_ground_walls (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_ground_walls.size()) && m_ground_walls[lev] != nullptr;
    }

    /** @brief True when set_building_cover() was called for @p lev since its last define_level(). */
    [[nodiscard]] bool has_building_cover (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_has_cover.size()) && m_has_cover[lev] != 0;
    }

    /**
     * @brief The field the immersed-boundary balance fills with the buildings' shadow
     * on the ground of @p lev for step @p nstep (1 where the ray from the ground toward
     * the sun meets a building, 0 where the sun reaches it; 2D: i,j), or nullptr when the
     * level's ground balance takes no shadow (no building cover; no balance on the sweep's
     * shortwave, or the shortwave off; or a level whose rates come from its parent). Marks
     * the field as that step's: the update after the dycore stops unless the shadow is of
     * the step its sweep ran in.
     */
    [[nodiscard]] amrex::MultiFab* ground_shadow_for_step (int lev, int nstep);

    /**
     * @brief The field the immersed-boundary balance fills with what the walls send to
     * the ground of @p lev for step @p nstep (IBFaceSet::compute_ground_walls(): the
     * walls' share of the ground's view, their reflected shortwave and their longwave
     * arriving on the ground, W/m^2), or nullptr when the level's ground balance takes
     * none (takes_ground_walls()). Marks the
     * field as that step's. At the update after the dycore the open ground then keeps
     * its absorbed diffuse shortwave and the sky's longwave through the part of its
     * view the walls leave open, and takes the walls' through the rest:
     *   SW += (1 - alb_dif) SW_walls - v (SW - SW_beam),   LW += emis (LW_walls - v LW_down),
     * with v the walls' share (two_stream_ground_wall_terms()).
     */
    [[nodiscard]] amrex::MultiFab* ground_walls_for_step (int lev, int nstep);

    /** @brief What the walls sent to the ground of @p lev last (see ground_walls_for_step()), or nullptr before any or when the level takes none. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* ground_walls (int lev) const noexcept {
        return (lev >= 0 && lev < static_cast<int>(m_ground_walls.size()) && m_walls_step[lev] >= 0)
             ? m_ground_walls[lev].get() : nullptr;
    }


    /** @brief The building footprints of @p lev (2D: 1 where the bottom cell is solid) when it has a building cover (see set_building_cover()), or nullptr. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* building_footprint (int lev) const noexcept {
        return has_building_cover(lev) && lev < static_cast<int>(m_footprint.size())
             ? m_footprint[lev].get() : nullptr;
    }

    /** @brief The ground's shadow last given for @p lev (see ground_shadow_for_step()), or nullptr before one is given or when the level takes none. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* ground_shadow (int lev) const noexcept {
        return (lev >= 0 && lev < static_cast<int>(m_ground_shadow.size()) && m_shadow_step[lev] >= 0)
             ? m_ground_shadow[lev].get() : nullptr;
    }

    /**
     * @brief Set the heating rates of @p lev to zero in the solid cells of its building
     * cover (a no-op without one): for a level whose rates come from its parent by
     * interpolation, where no sweep of its own masks them.
     */
    void mask_building_heating (int lev, amrex::MultiFab& qheating) const;


    // Orbital elements of the current year (Berger 1978, or the erf.rad_orbital_*
    // overrides), computed once per year rather than every step, and the
    // one-time note about an unscaled irradiance. Public so the file-local
    // solar-state helper and two_stream_sun_date() can fill it.
    struct OrbitalCache {
        int year = -9999;
        double eccen = 0.0;
        double obliqr = 0.0;
        double lambm0 = 0.0;
        double mvelpp = 0.0;
        bool noted_unscaled = false;
    };

private:
    // Domain-mean flux diagnostics of the last column sweep, per level, so the
    // post-dycore call can report them without sweeping again.
    struct FluxDiag {
        // False until a column sweep has filled this level's entry. The post-dycore call
        // reports the cached values rather than sweeping again, and a level whose
        // pre-dycore sweep was skipped -- the interp-from-coarse-pending path, which
        // returns before the sweep -- would otherwise report the zero-initialized struct
        // as though the fluxes really were zero.
        bool valid = false;
        amrex::Real SW_surface = 0.0;
        amrex::Real SW_TOA = 0.0;      // domain-mean incident SW at the top
        amrex::Real SW_up_TOA = 0.0;
        amrex::Real LW_net_surface = 0.0;
        amrex::Real LW_up_TOA = 0.0;
        amrex::Real heating_rate_max = 0.0;
    };

    const RadChoice* m_rad = nullptr;
    amrex::Real m_rdOcp = RdoCp;
    OrbitalCache m_orbit;

    // CSV / console diagnostics writer, one per level, created on that level's
    // first advance() so its header and duplicate-row state persist across
    // calls. Per level because every level of a hierarchy reports the same
    // step, call_site and time, and a shared duplicate guard would suppress
    // all but the first to report.
    amrex::Vector<std::unique_ptr<RadiationDiagnostics>> m_diag;

    // Fallback surface properties when no LSM and no force-restore balance supply them
    // (2D: i,j). With the balance on they are not allocated: the sweep reads the
    // balance's own (albedo_field(), emissivity_field(), skin_field()).
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_alb_sw;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_emiss_lw;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_t_sfc;

    // The force-restore ground (attach_land), not owned; nullptr without it.
    ForceRestoreLand* m_land = nullptr;
    /** True when the balance is on and attached. */
    [[nodiscard]] bool land_on () const noexcept { return m_land != nullptr && m_land->active(); }
    /** The albedo, emissivity and skin fields the sweep reads on @p lev: the balance's when on, else the fallbacks. */
    [[nodiscard]] amrex::MultiFab* albedo_field (int lev) const {
        return land_on() ? m_land->albedo_field(lev) : m_alb_sw[lev].get();
    }
    [[nodiscard]] amrex::MultiFab* emissivity_field (int lev) const {
        return land_on() ? m_land->emissivity_field(lev) : m_emiss_lw[lev].get();
    }
    [[nodiscard]] amrex::MultiFab* skin_field (int lev) const {
        return land_on() ? m_land->seb_t_sfc(lev) : m_t_sfc[lev].get();
    }

    // What the sweep hands to a land-surface model (2D: i,j), allocated when
    // define_level is asked to supply it. These are the DOWNWELLING fluxes, as opposed to
    // the net fluxes above that the SEB consumes: a land model applies its own albedo
    // and emissivity, so they cannot be recovered from the net fields.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_dn_sfc;   // downwelling shortwave at the surface [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_dir_sfc;  // direct horizontal beam at the surface [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_lw_dn_sfc;   // downwelling longwave at the surface [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_cos_zenith;  // cosine of the solar zenith angle, >= 0 [1]
    amrex::Vector<double> m_solar_calday;
    amrex::Vector<double> m_solar_declin;

    // The canopy forcing of the building faces (see supply_canopy_forcing), its top
    // interface counted from the surface, the step at which it was supplied,
    // and the UTC time of its source sweep (propagated through interpolation).
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_canopy;       // the beam, interfaces 0 .. m_top
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_canopy_cosz;  // cos z, floored at zero (2D)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_canopy_alb;   // the ground's direct-beam albedo of the sweep (2D)
    amrex::Vector<int> m_canopy_m;
    amrex::Vector<int> m_canopy_step;
    amrex::Vector<double> m_canopy_epoch_time;

    // The buildings as the columns see them (see set_building_cover): whether the level
    // has them, the solid cells (the state's boxes cut at the tallest building, no ghost
    // cells), the footprints (2D: 1 where the bottom cell is solid), the shadow on the
    // ground the balance gave for step
    // m_shadow_step, and the absorbed direct beam at the ground of the sweep of step
    // m_sweep_step (2D, written only with a ground balance taking the sweep's
    // shortwave). m_shaded_step is the sweep whose beam the update after the dycore
    // has already taken off the shaded ground, so a second call cannot take it twice.
    amrex::Vector<std::unique_ptr<amrex::iMultiFab>> m_solid;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>  m_footprint;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>  m_ground_shadow;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>  m_sw_beam_sfc;
    // erf.ibseb.ground_sky_view: what the walls send to the ground (ground_walls_for_step(),
    // three components) of step m_walls_step, and what the sweep keeps for it per column
    // (2D): the longwave down at the ground, the ground's diffuse absorptance 1 - alb_dif,
    // and its longwave emissivity.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>  m_ground_walls;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>  m_ground_keep;
    amrex::Vector<int> m_walls_step;
    // erf.ibseb.two_stream_roofs: the cell on the roof of each column (roof_cell()) and the
    // roof faces the balance gave for step m_roof_step (roofs_for_step()).
    amrex::Vector<std::unique_ptr<amrex::iMultiFab>> m_roof_k;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>>  m_roof;
    amrex::Vector<int> m_roof_step;
    amrex::Vector<int> m_shadow_step;
    amrex::Vector<int> m_sweep_step;
    amrex::Vector<int> m_shaded_step;
    // The topographic correction on the force-restore ground (define_level's ground_shading):
    // the direct factor of the sweep of step m_factor_step (2D; 1 until set), and whether a
    // land-surface model takes the surface forcing (define_level's supply_land_forcing;
    // the fields also exist for the ground's correction, so supplies_land_forcing() alone
    // does not say).
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_ground_direct_factor;
    amrex::Vector<int> m_factor_step;
    amrex::Vector<int> m_feeds_land;
    amrex::Vector<int> m_has_cover;
    // Whether advance() has looked at the level's land mask for its one message about
    // water columns: 1 water was found and reported, 0 none was found, -1 not looked at
    // yet (set by define_level(): the level may have new grids). A message only: every
    // decision reads the mask itself (ERF_SEBLandMask.H).
    amrex::Vector<int> m_water_message;

    amrex::Vector<FluxDiag> m_flux_diag;
};

/**
 * @brief Copy a 2D field (k = 0 only) into the k = 0 plane of a surface-model field.
 *
 * Surface-model fields keep their surface values in the k = 0 plane, which may lie in
 * the field's z ghost region (SLM stores soil layers at k < 0), and carry x/y ghost cells
 * the source need not have. Only the i,j extent of each destination VALID box is
 * written, so ghost columns and every other k are left alone. The two fields must share
 * a horizontal layout: the destination's boxes flattened to k = 0 equal the source's,
 * on the same DistributionMapping -- which holds for ERF's ba2d and a land model's
 * data built from the same level grids, and is asserted rather than assumed.
 */
void copy_surface_plane (const amrex::MultiFab& src2d, amrex::MultiFab& dst);

/**
 * @brief Partition gray direct and diffuse shortwave into SLM's VIS/NIR fields.
 *
 * The four destinations may independently be null. Their valid horizontal cells at
 * k = 0 are written; other cells are left alone. The direct beam is clamped to the
 * total downwelling shortwave so the four outputs preserve broadband flux closure.
 */
void write_slm_shortwave_plane (const amrex::MultiFab& sw2d,
                                const amrex::MultiFab& beam2d,
                                amrex::Real visible_fraction,
                                amrex::MultiFab* dir_vis,
                                amrex::MultiFab* dir_nir,
                                amrex::MultiFab* dif_vis,
                                amrex::MultiFab* dif_nir);

/**
 * @brief Write into @p cosz the cosine of the solar zenith angle over each column
 * (two_stream_cos_zenith) for the sun in @p params, with the columns' latitude and longitude
 * [degrees] where both are given. Valid cells.
 */
void fill_two_stream_cos_zenith (amrex::MultiFab& cosz, const TwoStreamParams& params,
                                 const amrex::MultiFab* lat_m, const amrex::MultiFab* lon_m);

/** @brief RRTMGP's reference total solar irradiance [W/m^2], scaled by the date's Earth-Sun distance factor. */
inline constexpr amrex::Real two_stream_tsi_reference = 1360.9;

/** @brief The calendar sun of the two-stream model at one time (see two_stream_sun_date()). */
struct TwoStreamSunDate {
    double calday = 1.0;   ///< Day of the year (1 = 1 January), UTC time of day as the fraction
    double declin = 0.0;   ///< Solar declination [rad]
    double eccf   = 1.0;   ///< Earth-Sun distance factor (d0/d)^2
};

/**
 * @brief The calendar sun of the two-stream model at a UTC epoch time (start_time + t).
 *
 * The date as the RRTMGP interface forms it, the orbit of the year (or the
 * erf.rad_orbital_* overrides) cached in @p orbit, and the declination and distance
 * factor of ERF_OrbCosZenith.H. The two-stream sweep places its sun from this, with the
 * column's position, and so does the immersed-boundary balance with
 * erf.ibseb.sun_mode = two_stream.
 */
TwoStreamSunDate two_stream_sun_date (const RadChoice& rc, TwoStreamRadiation::OrbitalCache& orbit,
                                      double epoch_time);

#endif // ERF_TWO_STREAM_RADIATION_H_
