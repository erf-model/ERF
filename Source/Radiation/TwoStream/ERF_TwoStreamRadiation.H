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
#include <ERF_ForceRestoreHydrologyState.H>
#include <ERF_ForceRestoreSnowState.H>
#include <ERF_SEBSurfaceMaps.H>
#include <ERF_SEBTypeMaps.H>
#include <ERF_SurfacePrecipitation.H>

/**
 * @brief The two-stream radiation model (erf.radiation_model = TwoStream).
 *
 * Owns everything the model keeps between steps: the per-level surface
 * property fields it falls back on when no land-surface model supplies
 * them, the surface-energy-balance (SEB) fields and force-restore state,
 * and the domain-mean flux diagnostics of the last column sweep. ERF holds
 * one instance and calls it only after testing
 * `solverChoice.rad_type == RadiationType::TwoStream`; every method
 * here checks the same predicate and returns without acting otherwise.
 *
 * Lifecycle:
 *  - resize(nlevs) once at construction (before the inputs are read);
 *  - define_level(lev, radChoice, rdOcp, ba2d, dm, ba, domain, supply_land_forcing)
 *    whenever a level is (re)built;
 *  - advance(...) twice per step: "pre_dycore" runs the column sweep on the
 *    old state and writes the heating rates, "post_dycore" reuses that
 *    sweep's flux diagnostics and advances the SEB state by dt_step;
 *  - write_land_forcing(...) after a sweep, when a land-surface model integrates
 *    on the radiation this model computes (see supply_land_forcing);
 *  - supply_canopy_forcing(...) once, when the building faces of the
 *    immersed-boundary balance take their radiation from the sweep
 *    (erf.ibseb.radiation = two_stream), and canopy_forcing(...) after each sweep;
 *  - set_building_cover(...) once, when the columns are to see the buildings of the
 *    immersed-boundary balance (erf.ibseb.two_stream_buildings), and
 *    ground_shadow_for_step(...) every step, for the balance to fill with the
 *    buildings' shadow on the ground;
 *  - write_checkpoint / read_checkpoint for the prognostic surface state;
 *  - with the force-restore hydrology (RadChoice::seb_hydrology_enabled()),
 *    hydrology_begin_step(...) at the start of each step of a level and
 *    hydrology_end_step(...) before its post-dycore call, which give the rain of the step.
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

    /** @brief Read-only view of the per-level prognostic surface-temperature state. */
    [[nodiscard]] const amrex::MultiFab* prognostic_surface_temperature_state (int lev) const noexcept {
        return (lev >= 0 && lev < static_cast<int>(m_t_sfc.size()))
            ? m_t_sfc[lev].get() : nullptr;
    }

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
     * @param split_shortwave_for_slm retain the surface direct beam so SLM can
     *                   receive direct/diffuse VIS/NIR forcing from the gray sweep
     */
    void define_level (int lev,
                       const RadChoice& rad_choice,
                       amrex::Real rdOcp,
                       const amrex::BoxArray& ba2d,
                       const amrex::DistributionMapping& dm,
                       const amrex::BoxArray& ba,
                       const amrex::Box& domain,
                       bool supply_land_forcing = false,
                       bool split_shortwave_for_slm = false);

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
     * @brief Copy the maps of @p lev over the ground's albedo and emissivity
     * (erf.radiation.seb_albedo_from_file, erf.radiation.seb_emissivity_from_file).
     *
     * advance() does this each time it fills the two fields, from the maps it is handed,
     * so the fields follow a regrid and a restart with no state of their own. ERF calls
     * this as well at the start and after a regrid made or moved the level, where
     * define_level has just written the one value of the inputs: the fields then hold the
     * maps before the next sweep (the output of step 0, the surface layer's read after a
     * regrid, a level that takes its radiation from its parent). A null map leaves that
     * field as it is.
     */
    void apply_surface_maps (int lev, const SEBSurfaceMaps& surface_maps);

    /**
     * @brief The ground's shortwave albedo [1] and longwave emissivity [1] of @p lev as
     * the two-stream model holds them, or nullptr without the balance. Read-only: for
     * output. Before the first sweep of a level: the one domain value or the file's map;
     * after it, with erf.radiation.seb_snow_enable, the albedo includes the snow.
     */
    [[nodiscard]] const amrex::MultiFab* seb_albedo (int lev) const {
        return (active() && m_rad->seb_enable && lev < static_cast<int>(m_alb_sw.size())) ? m_alb_sw[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* seb_emissivity (int lev) const {
        return (active() && m_rad->seb_enable && lev < static_cast<int>(m_emiss_lw.size())) ? m_emiss_lw[lev].get() : nullptr;
    }

    /**
     * @brief The prognostic surface state of one level, or nullptr when the SEB is
     * off or the level has not been built.
     *
     * Exposed so ERF can average t_sfc and q_sfc down after the finer levels have
     * advanced. Every level evolves its own copy, and without that transfer the two
     * estimates of one surface drift apart -- which would give the longwave boundary
     * condition two different values for the same ground. ERF owns refRatio and the
     * level geometries; this class does not, and should not grow them for one call.
     */
    [[nodiscard]] amrex::MultiFab* seb_t_sfc (int lev) {
        return (active() && m_rad->seb_enable && lev < m_t_sfc.size()) ? m_t_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] amrex::MultiFab* seb_q_sfc (int lev) {
        return (active() && m_rad->seb_enable && lev < m_q_sfc.size()) ? m_q_sfc[lev].get() : nullptr;
    }

    /**
     * @brief The sensible and latent heat fluxes [W/m^2] the surface energy balance
     * of one level last used, or nullptr when the SEB is off or the level has not
     * been built. Read-only: for output.
     */
    [[nodiscard]] const amrex::MultiFab* seb_hfx (int lev) const {
        return (active() && m_rad->seb_enable && lev < m_hfx_sfc.size()) ? m_hfx_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* seb_lh (int lev) const {
        return (active() && m_rad->seb_enable && lev < m_lh_sfc.size()) ? m_lh_sfc[lev].get() : nullptr;
    }

    /**
     * @brief What level lev's surface hands the surface layer for its surface mixing ratio
     * (erf.radiation.seb_surface_layer_uses_moisture), per column, in the components of
     * erf_surface_moisture::Component: the soil-water factor (seb_moisture_availability
     * of the current q_s); with erf.radiation.seb_soil_type, the bare-soil resistance and
     * the relative humidity of its pore air at the skin temperature; and
     * with erf.radiation.seb_vegetation_type as well, the vegetated fraction, the canopy
     * resistance without its vapor-deficit factor (from the net shortwave the balance
     * holds divided by (1 - surface albedo) -- the sweep's with seb_use_radiation_fluxes,
     * seb_sw_flux_default otherwise -- and the skin temperature) and the canopy's
     * vapor-deficit parameter HS. Absent pieces are a fraction of 0, resistances of
     * 1e6 s/m and an HS of 0. nullptr
     * when the option is off or the level has not been built. Recomputed on every call,
     * on the valid cells; the halo is not filled.
     *
     * @param lev  level
     * @param maps with erf.radiation.seb_soil_type_from_file and
     *             seb_vegetation_type_from_file, the level's soil and land-use categories:
     *             a column of a usable soil category takes that category's soil
     *             parameters, and a column of a land-use category takes its canopy
     *             parameters, or no vegetation for 13, 15, 16, 17 and 20 (ERF_SEBTypeMaps.H);
     *             other columns (water) keep the one category of the inputs. Null
     *             pointers: every column keeps the one category.
     */
    [[nodiscard]] const amrex::MultiFab* seb_surface_moisture (int lev,
                                                               const SEBTypeMaps& maps = SEBTypeMaps{});

    /**
     * @brief The field seb_surface_moisture last computed for level lev, for the output;
     * nullptr when the option is off or the level has not been built. Before the first
     * call it holds zeros.
     */
    [[nodiscard]] const amrex::MultiFab* seb_surface_moisture_field (int lev) const
    {
        if (!active() || !m_rad->seb_enable || !m_rad->seb_surface_layer_uses_moisture ||
            lev >= static_cast<int>(m_moisture.size())) {
            return nullptr;
        }
        return m_moisture[lev].get();
    }

    /**
     * @brief Every field of the force-restore state of @p lev that evolves and so must
     * survive a regrid, be filled from the coarse level on a new level and be averaged
     * down: t_sfc and q_sfc; with erf.radiation.seb_deep_prognostic_enable, t_deep and
     * q_deep; with erf.radiation.seb_init_t_deep_from_file, t_deep (it does not evolve
     * then, but it differs from column to column); with the hydrology, its running totals
     * (several components); with the snow layer, its water equivalent and totals. Empty
     * when the state is not evolved. Each is a 2D field (k = 0) on the level's horizontal
     * grids.
     */
    [[nodiscard]] amrex::Vector<amrex::MultiFab*> seb_prognostic_fields (int lev);

    /**
     * @brief Store the surface precipitation accumulation of @p lev at the start of its
     * step (ERF::Advance, before the dycore and microphysics). A no-op without
     * erf.radiation.seb_precipitation_source = microphysics.
     */
    void hydrology_begin_step (int lev, const SurfacePrecipAccumulationSources& sources, int klo);

    /**
     * @brief The rain rate of the step of @p lev just taken, from the accumulation now and
     * the one hydrology_begin_step stored; called before the post-dycore advance. A no-op
     * without erf.radiation.seb_precipitation_source = microphysics.
     */
    void hydrology_end_step (int lev, const SurfacePrecipAccumulationSources& sources, int klo,
                             amrex::Real dt);

    /**
     * @brief The force-restore soil of @p lev, read-only (see ForceRestoreSoil), or an empty
     * view (every pointer nullptr) when the force-restore state is not evolved there.
     */
    [[nodiscard]] ForceRestoreSoil force_restore_soil (int lev) const;

    /**
     * @brief True when the deep temperature is part of the state: it evolves
     * (erf.radiation.seb_deep_prognostic_enable) or it was set per column from the initial
     * file (erf.radiation.seb_init_t_deep_from_file). It is then not reset to
     * erf.radiation.seb_t_deep_default at a radiation step, it is one of
     * seb_prognostic_fields and it is written to the checkpoint and read back.
     */
    /** @brief True when seb_surface_moisture forms a canopy resistance, which reads the
     *  shortwave down at the surface: erf.radiation.seb_surface_layer_uses_moisture with a
     *  soil and a vegetation type (RadChoice::init_params requires the soil type then). */
    [[nodiscard]] bool canopy_reads_shortwave () const {
        return m_rad && m_rad->seb_enable && m_rad->seb_surface_layer_uses_moisture &&
               m_rad->seb_vegetation_type != 0 && m_rad->seb_soil_type != 0;
    }

    [[nodiscard]] bool seb_t_deep_is_state () const {
        return active() && m_rad->seb_enable &&
               (m_rad->seb_deep_prognostic_enable ||
                (m_rad->seb_prognostic_enable && m_rad->seb_init_t_deep_from_file));
    }

    /**
     * @brief The deep temperature [K] of @p lev for ERF::init_seb_t_deep_from_file to
     * write, or nullptr when it is not part of the state (seb_t_deep_is_state) or the
     * level has not been built.
     */
    [[nodiscard]] amrex::MultiFab* seb_t_deep_state (int lev) {
        return (seb_t_deep_is_state() && lev >= 0 && lev < static_cast<int>(m_t_deep.size()))
               ? m_t_deep[lev].get() : nullptr;
    }

    /**
     * @brief True when the deep water content is part of the state: it evolves
     * (erf.radiation.seb_deep_prognostic_enable) or it was set per column from the initial
     * file (erf.radiation.seb_init_soil_moisture_from_file). It is then not reset to
     * erf.radiation.seb_q_deep_default at a radiation step, it is one of
     * seb_prognostic_fields and it is written to the checkpoint and read back.
     */
    [[nodiscard]] bool seb_q_deep_is_state () const {
        return active() && m_rad->seb_enable &&
               (m_rad->seb_deep_prognostic_enable ||
                (m_rad->seb_prognostic_enable && m_rad->seb_init_soil_moisture_from_file));
    }

    /**
     * @brief The surface water content q_s [m^3/m^3] of @p lev for
     * ERF::init_seb_soil_moisture_from_file to write, or nullptr when the prognostic
     * balance does not run or the level has not been built.
     */
    [[nodiscard]] amrex::MultiFab* seb_q_sfc_state (int lev) {
        return (seb_prognostic_active() && lev >= 0 && lev < static_cast<int>(m_q_sfc.size()))
               ? m_q_sfc[lev].get() : nullptr;
    }

    /**
     * @brief The deep water content [m^3/m^3] of @p lev for
     * ERF::init_seb_soil_moisture_from_file to write, or nullptr when it is not part of
     * the state (seb_q_deep_is_state) or the level has not been built.
     */
    [[nodiscard]] amrex::MultiFab* seb_q_deep_state (int lev) {
        return (seb_q_deep_is_state() && lev >= 0 && lev < static_cast<int>(m_q_deep.size()))
               ? m_q_deep[lev].get() : nullptr;
    }

    /** @brief The deep temperature [K] and column water content of @p lev, or nullptr. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* seb_t_deep (int lev) const {
        return (active() && m_rad->seb_enable && lev < static_cast<int>(m_t_deep.size())) ? m_t_deep[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* seb_q_deep (int lev) const {
        return (active() && m_rad->seb_enable && lev < static_cast<int>(m_q_deep.size())) ? m_q_deep[lev].get() : nullptr;
    }

    /** @brief The hydrology's rain rate of the last step [kg/m^2/s], in component 0 (nullptr without seb_precipitation_source) and running totals [kg/m^2] (nullptr without the hydrology). Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* hydrology_rain_rate (int lev) const {
        return m_precip.rate(lev);
    }
    [[nodiscard]] const amrex::MultiFab* hydrology_totals (int lev) {
        return m_hydro.totals(lev);
    }

    /** @brief The snow water equivalent [kg/m^2] and the snow layer's running totals (ForceRestoreSnow::Total components) [kg/m^2]; nullptr without erf.radiation.seb_snow_enable. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* snow_swe (int lev) { return m_snow.swe(lev); }
    [[nodiscard]] const amrex::MultiFab* snow_totals (int lev) { return m_snow.totals(lev); }

    /** @brief True when the force-restore state is being evolved and so needs transferring. */
    [[nodiscard]] bool seb_prognostic_active () const {
        return active() && m_rad->seb_enable && m_rad->seb_prognostic_enable;
    }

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
     * @brief The downwelling radiation at the ground of @p lev (2D: i,j; components
     * SFC_DOWN_BEAM, SFC_DOWN_DIFFUSE, SFC_DOWN_LW, W/m^2), or nullptr when the level keeps
     * none (no prognostic balance on the sweep's fluxes) or has not yet had a sweep or, on a
     * nest (balance_on_nest()), a balance step. On a level that sweeps it is the last
     * sweep's; on a nest, what its parent last handed it. ERF interpolates it from a
     * parent to a nest (ERF::fill_seb_nest_forcing()). Read-only.
     */
    [[nodiscard]] const amrex::MultiFab* surface_downwelling (int lev) const noexcept {
        return (lev >= 0 && lev < static_cast<int>(m_sfc_down.size()) && m_sfc_down[lev] &&
                m_sfc_down_set[lev] != 0) ? m_sfc_down[lev].get() : nullptr;
    }

    /**
     * @brief The field ERF fills with the parent's downwelling radiation before the
     * balance step of a nest (balance_on_nest()); nullptr when the level keeps none.
     */
    [[nodiscard]] amrex::MultiFab* nest_downwelling (int lev) noexcept {
        return (lev >= 0 && lev < static_cast<int>(m_sfc_down.size())) ? m_sfc_down[lev].get()
                                                                         : nullptr;
    }

    //! Components of surface_downwelling(): the direct beam, the diffuse shortwave and
    //! the longwave reaching the ground [W/m^2].
    static constexpr int SFC_DOWN_BEAM = 0;
    static constexpr int SFC_DOWN_DIFFUSE = 1;
    static constexpr int SFC_DOWN_LW = 2;
    static constexpr int SFC_DOWN_NCOMP = 3;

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

    /**
     * @brief The beam and the cosine of the zenith of @p lev as the sweep of step
     * @p nstep wrote them (the view's fluxes are left for the caller, who owns
     * rad_fluxes), or an empty view when the level does not supply them or has not
     * swept at that step: the faces must not take a previous step's radiation, nor
     * the zeros of a level whose radiation came from its parent.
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

    /**
     * @brief The net longwave [W/m^2] the ground balance of @p lev used at its last update
     * after the dycore (with the walls' longwave of erf.ibseb.ground_sky_view); nullptr as
     * for seb_sw_net(). Read-only: for output.
     */
    [[nodiscard]] const amrex::MultiFab* seb_lw_net (int lev) const {
        return (active() && m_rad->seb_enable && lev < static_cast<int>(m_lw_flux_sfc.size()) && m_seb_updated[lev] != 0)
             ? m_lw_flux_sfc[lev].get() : nullptr;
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

    /**
     * @brief The net shortwave [W/m^2] the ground balance of @p lev used at its last update
     * after the dycore, with the building cover's footprints and shadow applied; nullptr
     * when the SEB is off, before the level's first such update after a sweep (the initial
     * plotfile, the one a restart writes), or on a level that does not sweep. Read-only: for output.
     */
    [[nodiscard]] const amrex::MultiFab* seb_sw_net (int lev) const {
        return (active() && m_rad->seb_enable && lev < static_cast<int>(m_sw_flux_sfc.size()) && m_seb_updated[lev] != 0)
             ? m_sw_flux_sfc[lev].get() : nullptr;
    }

    /** @brief Write the prognostic surface state of one level (SEB on). */
    void write_checkpoint (int lev, const std::string& checkpointname) const;

    /** @brief Read it back when the checkpoint carries it; else keep defaults. */
    void read_checkpoint (int lev, const std::string& restart_chkfile,
                          const amrex::Periodicity& period);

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

    // Fallback surface properties when no LSM supplies them (2D: i,j).
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_alb_sw;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_emiss_lw;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_t_sfc;      // prognostic when the SEB evolves it

    // Surface-energy-balance fields (2D: i,j), allocated when seb_enable.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_flux_sfc; // net absorbed shortwave [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_lw_flux_sfc; // net absorbed longwave [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_hfx_sfc;     // sensible heat flux [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_lh_sfc;      // latent heat flux [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_grdflx_sfc;  // ground heat flux [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_q_sfc;       // surface moisture, prognostic (see RadChoice::seb_q_sfc_default)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_t_deep;      // deep-soil temperature [K]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_q_deep;      // deep-soil moisture q_s restores to
    // (both constant at their defaults unless erf.radiation.seb_deep_prognostic_enable; the
    // deep temperature is also kept per column with erf.radiation.seb_init_t_deep_from_file)
    ForceRestorePrecipRate m_precip;                                // rain and snowfall of the step (ERF_ForceRestorePrecipRate.H)
    ForceRestoreHydrology m_hydro;                                  // rain, runoff, drainage (ERF_ForceRestoreHydrologyState.H)
    ForceRestoreSnow m_snow;                                        // snow water equivalent (ERF_ForceRestoreSnowState.H)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_moisture;    // seb_surface_moisture (seb_surface_layer_uses_moisture)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_down_restart; // shortwave down of the checkpoint, until the first advance (read_checkpoint)
    std::unique_ptr<SEBTypeTablesOnDevice> m_type_tables;            // the category tables of seb_surface_moisture, in device memory

    // What the sweep hands to a land-surface model (2D: i,j), allocated when
    // define_level is asked to supply it. These are the DOWNWELLING fluxes, as opposed to
    // the net fluxes above that the SEB consumes: a land model applies its own albedo
    // and emissivity, so they cannot be recovered from the net fields.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_dn_sfc;   // downwelling shortwave at the surface [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_dir_sfc;  // direct horizontal beam at the surface [W/m^2], SLM only
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_lw_dn_sfc;   // downwelling longwave at the surface [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_cos_zenith;  // cosine of the solar zenith angle, >= 0 [1]

    // The downwelling radiation at the ground (surface_downwelling(), SFC_DOWN_NCOMP
    // components, 2D: i,j), allocated with a prognostic balance on the sweep's fluxes: on a
    // level that sweeps the sweep writes it, on a nest (balance_on_nest()) ERF fills it from
    // the parent. Formed again every step, so no checkpoint holds it.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sfc_down;
    amrex::Vector<int> m_sfc_down_set;   // 1 once a sweep or, on a nest, a balance step has filled it

    // The canopy forcing of the building faces (see supply_canopy_forcing), its top
    // interface counted from the surface, and the step of the sweep that last wrote it
    // (-1 before any).
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_canopy;       // the beam, interfaces 0 .. m_top
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_canopy_cosz;  // cos z, floored at zero (2D)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_canopy_alb;   // the ground's direct-beam albedo of the sweep (2D)
    amrex::Vector<int> m_canopy_m;
    amrex::Vector<int> m_canopy_step;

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
    amrex::Vector<int> m_has_cover;
    // Whether the ground balance of the level has updated after a sweep (seb_sw_net()).
    amrex::Vector<int> m_seb_updated;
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
