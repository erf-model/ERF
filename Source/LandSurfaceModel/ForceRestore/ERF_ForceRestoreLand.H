#ifndef ERF_FORCE_RESTORE_LAND_H_
#define ERF_FORCE_RESTORE_LAND_H_

#include <functional>
#include <limits>
#include <memory>
#include <string>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <ERF_RadStruct.H>
#include <ERF_LandSurface.H>
#include <ERF_ForceRestoreCanopyWaterState.H>
#include <ERF_ForceRestoreHydrologyState.H>
#include <ERF_ForceRestorePrecipRate.H>
#include <ERF_ForceRestoreSnowState.H>
#include <ERF_ForceRestoreSoilIceState.H>
#include <ERF_SEBSurfaceAlbedo.H>
#include <ERF_SEBSurfaceMaps.H>
#include <ERF_SEBTypeMaps.H>
#include <ERF_SurfacePrecipitation.H>

/**
 * @brief The force-restore ground of the surface energy balance
 * (erf.radiation.seb_enable): its per-level state, the forcing it is integrated on, the
 * force-restore step, its diagnostics and its checkpoint files.
 *
 * The radiation model that drives it writes the net shortwave and longwave the ground
 * absorbs into sw_net_field() and lw_net_field() (or leaves the inputs' defaults there)
 * and reads the ground's albedo, emissivity and skin back for its lower boundary. ERF
 * holds one instance and calls it whatever the radiation model. Without the balance
 * (active() false) every method returns without acting, and every accessor returns
 * nullptr (or an empty view).
 *
 * Lifecycle:
 *  - resize(nlevs, rad_choice) once at construction;
 *  - define_level(lev, rad_choice, ba2d, dm) whenever a level is (re)built, after the
 *    radiation model's own define_level;
 *  - fill_forcing(...) before the dycore, before the radiation sweep writes the net
 *    fluxes it computes;
 *  - residual(...) and step(...) after the dycore; step() advances the state by dt;
 *  - write_checkpoint / read_checkpoint for the prognostic state;
 *  - with the hydrology (RadChoice::seb_hydrology_enabled()), hydrology_begin_step(...)
 *    at the start of each step of a level and hydrology_end_step(...) before its
 *    post-dycore call, which give the rain of the step.
 *
 * The inputs keep their erf.radiation.seb_* names, and the checkpoint files their
 * TwoStream_* names, so decks and checkpoints written before this class existed still
 * work. The balance runs where RadChoice::seb_radiation_selected() is true: with the two-stream
 * model, or with RRTMGP through ForceRestoreRRTMGP.
 */
class ForceRestoreLand
{
public:
    ForceRestoreLand () = default;

    /**
     * @brief Size the per-level containers and keep @p rad_choice, which must outlive this
     * object; no allocation happens here.
     */
    void resize (int nlevs_max, const RadChoice& rad_choice);

    /** @brief True when the balance is on: erf.radiation.seb_enable with the radiation that drives it. */
    [[nodiscard]] bool active () const {
        return (m_rad != nullptr) && m_rad->seb_radiation_selected() && m_rad->seb_enable;
    }

    /**
     * @brief Allocate the 2D fields of one level on the horizontal BoxArray @p ba2d and
     * fill them with the scalar defaults. A no-op unless the balance is on.
     */
    void define_level (int lev,
                       const RadChoice& rad_choice,
                       const amrex::BoxArray& ba2d,
                       const amrex::DistributionMapping& dm);

    /** @brief True when define_level allocated the fields of @p lev. */
    [[nodiscard]] bool defined (int lev) const noexcept {
        return active() && lev >= 0 && lev < static_cast<int>(m_alb_sw.size()) && m_alb_sw[lev] != nullptr;
    }

    /**
     * @brief Fill the forcing of @p lev before the dycore: the albedo and emissivity
     * (a land-surface model's fields where it has them, else the inputs' values, then
     * the file's maps and the snow), the net shortwave and longwave unless the radiation
     * fills them (@p sw_flux_from_rad, @p lw_flux_from_rad), H and LE (ERF_SEBTurbulentFlux.H),
     * G, and the deep values when they are not part of the state.
     *
     * @param lsm            land-surface model (queried for per-column fields)
     * @param radiation_inputs canonical surface-property inputs, in fixed order
     * @param noahmp_active  whether Noah-MP fields may be queried
     * @param sfc_sens_flux  the surface layer's heat flux (rho w'theta', z faces), or nullptr
     * @param sfc_laten_flux the surface layer's moisture flux (rho w'qv', z faces), or nullptr
     * @param surface_k      the bottom cell of the level's domain
     * @param surface_maps   the file's albedo and emissivity maps, or null pointers
     * @param footprint      the building footprints (1 where the bottom cell is solid), or nullptr
     * @param land_mask      the level's land mask, or nullptr (every column is land)
     */
    void fill_forcing (int lev,
                       LandSurface& lsm,
                       const amrex::Vector<const amrex::MultiFab*>& radiation_inputs,
                       bool noahmp_active,
                       bool sw_flux_from_rad,
                       bool lw_flux_from_rad,
                       const amrex::MultiFab* sfc_sens_flux,
                       const amrex::MultiFab* sfc_laten_flux,
                       int surface_k,
                       const SEBSurfaceMaps& surface_maps,
                       const amrex::MultiFab* footprint,
                       const amrex::iMultiFab* land_mask);

    /** @brief The mean and the largest magnitude of the balance's residual over its columns [W/m^2]. */
    struct Residual {
        amrex::Real sum = 0.0;
        amrex::Real max = 0.0;
        amrex::Long columns = 0;
    };

    /**
     * @brief The residual of the balance on the land columns of @p lev that are not a
     * building's footprint (erf.radiation.seb_diagnostic_enable), reduced over the ranks.
     */
    [[nodiscard]] Residual residual (int lev, const amrex::MultiFab* footprint,
                                     const amrex::iMultiFab* land_mask) const;

    /** @brief The skin temperature and surface water content after a step: means and largest values over the columns, NaN when none was advanced. */
    struct StepStats {
        amrex::Real t_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
        amrex::Real t_s_max  = std::numeric_limits<amrex::Real>::quiet_NaN();
        amrex::Real q_s_mean = std::numeric_limits<amrex::Real>::quiet_NaN();
        amrex::Real q_s_max  = std::numeric_limits<amrex::Real>::quiet_NaN();
    };

    /**
     * @brief Advance the force-restore state of @p lev by @p dt_step: the balance, then
     * the snow layer and the hydrology when they are on. A no-op that returns NaN
     * statistics when an external provider owns the surface temperature
     * (@p has_external_surface_temperature); it stops then if the hydrology is on, since
     * the rain would be dropped.
     *
     * @param footprint building footprints held at their state, or nullptr
     * @param land_mask the level's land mask, or nullptr; a water column is held
     */
    StepStats step (int lev, int nstep, amrex::Real dt_step,
                    bool has_external_surface_temperature,
                    const amrex::MultiFab* footprint,
                    const amrex::iMultiFab* land_mask);

    /**
     * @brief Copy the maps of @p lev over the ground's albedo and emissivity
     * (erf.radiation.seb_albedo_from_file, erf.radiation.seb_emissivity_from_file).
     *
     * fill_forcing() does this each time it fills the two fields, from the maps it is
     * handed, so the fields follow a regrid and a restart with no state of their own. ERF
     * calls this as well at the start and after a regrid made or moved the level, where
     * define_level has just written the one value of the inputs: the fields then hold the
     * maps before the next sweep (the output of step 0, the surface layer's read after a
     * regrid, a level that takes its radiation from its parent). A null map leaves that
     * field as it is.
     */
    void apply_surface_maps (int lev, const SEBSurfaceMaps& surface_maps);

    /**
     * @brief The ground's shortwave albedo [1] and longwave emissivity [1] of @p lev, or
     * nullptr without the balance. Read-only: for output. Before the first fill of a
     * level: the one domain value or the file's map; after it, with
     * erf.radiation.seb_snow_enable, the albedo includes the snow.
     */
    [[nodiscard]] const amrex::MultiFab* seb_albedo (int lev) const {
        return defined(lev) ? m_alb_sw[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* seb_emissivity (int lev) const {
        return defined(lev) ? m_emiss_lw[lev].get() : nullptr;
    }

    /** @brief The albedo, emissivity and skin fields of @p lev the radiation reads and fill_forcing() writes, or nullptr without the balance. */
    [[nodiscard]] amrex::MultiFab* albedo_field (int lev) { return defined(lev) ? m_alb_sw[lev].get() : nullptr; }
    /**
     * @brief With erf.radiation.seb_albedo_sun_angle, the albedo of @p lev for the direct
     * beam (albedo_field() is then that for the diffuse light), or nullptr: one albedo.
     */
    [[nodiscard]] const amrex::MultiFab* direct_albedo_field (int lev) const {
        return defined(lev) ? m_alb_dir[lev].get() : nullptr;
    }
    /**
     * @brief The cosine of the solar zenith angle of @p lev that fill_forcing() forms
     * direct_albedo_field() with, or nullptr without erf.radiation.seb_albedo_sun_angle. The
     * radiation writes it before its fill_forcing() call; 0 (no beam) until it does.
     */
    [[nodiscard]] amrex::MultiFab* cos_zenith_field (int lev) { return defined(lev) ? m_cosz[lev].get() : nullptr; }
    [[nodiscard]] amrex::MultiFab* emissivity_field (int lev) { return defined(lev) ? m_emiss_lw[lev].get() : nullptr; }

    /**
     * @brief The net shortwave and longwave the ground absorbs [W/m^2] of @p lev, which
     * the radiation writes where it supplies them, or nullptr without the balance.
     */
    [[nodiscard]] amrex::MultiFab* sw_net_field (int lev) { return defined(lev) ? m_sw_flux_sfc[lev].get() : nullptr; }
    [[nodiscard]] amrex::MultiFab* lw_net_field (int lev) { return defined(lev) ? m_lw_flux_sfc[lev].get() : nullptr; }

    /**
     * @brief The prognostic surface state of one level, or nullptr when the balance is
     * off or the level has not been built.
     *
     * Exposed so ERF can average t_sfc and q_sfc down after the finer levels have
     * advanced. Every level evolves its own copy, and without that transfer the two
     * estimates of one surface drift apart -- which would give the longwave boundary
     * condition two different values for the same ground.
     */
    [[nodiscard]] amrex::MultiFab* seb_t_sfc (int lev) {
        return defined(lev) ? m_t_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] amrex::MultiFab* seb_q_sfc (int lev) {
        return defined(lev) ? m_q_sfc[lev].get() : nullptr;
    }

    /**
     * @brief The sensible and latent heat fluxes [W/m^2] the balance of one level last
     * used, or nullptr when the balance is off or the level has not been built.
     * Read-only: for output.
     */
    [[nodiscard]] const amrex::MultiFab* seb_hfx (int lev) const {
        return defined(lev) ? m_hfx_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* seb_lh (int lev) const {
        return defined(lev) ? m_lh_sfc[lev].get() : nullptr;
    }

    /**
     * @brief Write the ground heat flux [W/m^2] the balance of @p lev last used, positive
     * into the ground, into component @p dst_comp of @p dst (valid cells; @p dst is on
     * the level's 2D grids):
     *
     *   G + C_s (2 pi / tau) (T_s - T_deep),
     *
     * where G is the ground heat flux term of the balance's residual R_net - H - LE - G
     * (erf.radiation.seb_grdflx_default, or a land model's value) and the second term is
     * the heat the last force-restore update conducted into the deep soil
     * (force_restore_ground_heat_flux() in ERF_SimplifiedSEB.H), with the T_s and T_deep
     * that update started from. The second term is zero without
     * erf.radiation.seb_prognostic_enable, on a water column or a building footprint the
     * update holds, and where a land-surface model owns the surface temperature. A
     * diagnostic for output: the update does not read it, and it is not checkpointed.
     * Building footprints (@p footprint) and water columns (@p land_mask), when given,
     * take -999.
     *
     * @return false, with @p dst untouched, when the balance is off, the level has not been
     *         built, or, with erf.radiation.seb_prognostic_enable, before the level's first
     *         update since it was made (the initial plotfile, a restart, a regrid).
     */
    [[nodiscard]] bool fill_ground_heat_flux (int lev, amrex::MultiFab& dst, int dst_comp,
                                              const amrex::MultiFab* footprint = nullptr,
                                              const amrex::iMultiFab* land_mask = nullptr) const;

    /**
     * @brief Where step() and fill_surface_heat_capacity() ask for the soil categories of a
     * level (ERF::seb_type_maps), with erf.radiation.seb_heat_capacity_from_soil_water
     * and erf.radiation.seb_soil_type_from_file. Asked at each call, since ERF carries the
     * categories through a regrid. Unset, every column takes the one category.
     */
    void set_type_maps_source (std::function<SEBTypeMaps(int)> source) {
        m_type_maps_source = std::move(source);
    }

    /**
     * @brief Write into component @p dst_comp of @p dst (on the level's 2D grids) the
     * surface heat capacity [J/m^2/K] the balance takes in its next step: with
     * erf.radiation.seb_heat_capacity_from_soil_water that of each column's soil at
     * its current deep water q_deep (seb_soil_surface_heat_capacity in ERF_SimplifiedSEB.H;
     * a water column, which the balance does not update, takes that of the one soil
     * category; a building footprint, which it does not update either, that of its
     * column's category), and otherwise erf.radiation.seb_surface_heat_capacity everywhere. Without
     * the snow layer, which seb_heat_capacity_from_soil_water excludes, this is the
     * heat capacity of the balance.
     *
     * @return false, with @p dst untouched, when the prognostic balance is off or the level
     *         has not been built. Where a land-surface model gives the surface temperature,
     *         step() does not run the balance, and the value is not used.
     *
     * When @p footprint (1 on a building footprint) or @p land_mask (0 on water) is given,
     * the columns the balance does not update take -999 instead (the 2D output passes them;
     * step() does not, and does not read those columns).
     */
    [[nodiscard]] bool fill_surface_heat_capacity (int lev, amrex::MultiFab& dst, int dst_comp,
                                                   const amrex::MultiFab* footprint = nullptr,
                                                   const amrex::iMultiFab* land_mask = nullptr) const;

    /**
     * @brief Write into component @p dst_comp of @p dst (on the level's 2D grids) the
     * coefficient C1 of the surface soil-water equation at each column's current surface
     * water q_s: with erf.radiation.seb_moisture_c1_from_soil that of its soil
     * (SEBMoistureC1::at, seb_surface_moisture_c1 in ERF_SimplifiedSEB.H; with
     * erf.radiation.seb_soil_type_from_file the category of each land column, and C1 = 1 in a
     * land column whose category has no texture in Noilhan and Planton's Table 2), and
     * otherwise 1 everywhere.
     *
     * @return false, with @p dst untouched, when the prognostic balance is off or the level
     *         has not been built.
     *
     * When @p footprint (1 on a building footprint) or @p land_mask (0 on water) is given,
     * the columns the balance does not update take -999 instead (the 2D output passes them;
     * step() does not).
     */
    [[nodiscard]] bool fill_moisture_c1 (int lev, amrex::MultiFab& dst, int dst_comp,
                                         const amrex::MultiFab* footprint = nullptr,
                                         const amrex::iMultiFab* land_mask = nullptr) const;

    /**
     * @brief With erf.radiation.seb_moisture_c1_from_soil, write the C1 term of each column
     * (SEBMoistureC1, in its components) into @p dst, on the level's 2D grids: that of its
     * soil (seb_soil_type, or with erf.radiation.seb_soil_type_from_file the category of each
     * land column), and C1 = 1 (k = 0) in a land column whose category has no texture in
     * Noilhan and Planton's Table 2. step() forms it once per level layout and integrates it
     * over each step; public because it launches a device lambda.
     */
    void fill_moisture_c1_terms (int lev, amrex::MultiFab& dst) const;

    /**
     * @brief Write into component @p dst_comp of @p dst the soil's share of the latent
     * heat that the surface layer formed the surface mixing ratio with
     * (fill_qsurf_with_skin_moisture), the bare soil's and with seb_soil_under_canopy that of
     * the soil under the canopy, which C1 takes in step(): 1 without a canopy; -999
     * where @p footprint or @p land_mask leave the column out, and in every column before
     * the level's first step since define_level (the share is not part of the checkpoint).
     *
     * @return false, with @p dst untouched, with neither erf.radiation.seb_moisture_c1_from_soil
     *         nor erf.radiation.seb_soil_under_canopy, without
     *         erf.radiation.seb_surface_layer_uses_moisture, or before the level is built.
     */
    [[nodiscard]] bool fill_ground_evaporation_share (int lev, amrex::MultiFab& dst, int dst_comp,
                                                      const amrex::MultiFab* footprint = nullptr,
                                                      const amrex::iMultiFab* land_mask = nullptr) const;

    /**
     * @brief The field the surface layer writes the soil's share of the latent heat into
     * (on the layout of seb_surface_moisture), or nullptr when neither C1 nor the output of
     * erf.radiation.seb_soil_under_canopy needs it. The owner
     * keeps it alive; ERF hands it to SurfaceLayer::set_skin_moisture.
     */
    [[nodiscard]] amrex::MultiFab* seb_ground_evaporation_share (int lev) noexcept;

    /**
     * @brief With erf.radiation.seb_canopy_interception, the field the surface layer writes
     * the wet leaves' share of the latent heat into (ForceRestoreCanopyWater::share, on the
     * layout of seb_surface_moisture); nullptr without the reservoir. Handing it to
     * SurfaceLayer::set_skin_moisture turns on the wet leaves there.
     */
    [[nodiscard]] amrex::MultiFab* seb_canopy_water_share (int lev) noexcept {
        return active() ? m_canopy_water.share(lev) : nullptr;
    }

    /**
     * @brief With erf.radiation.seb_snow_direct_sublimation, the field the surface layer
     * writes the snow's share of the latent heat into (ForceRestoreSnow::share, on the
     * layout of seb_surface_moisture); nullptr without the input. Handing it to
     * SurfaceLayer::set_skin_moisture turns on the snow's own flux there.
     */
    [[nodiscard]] amrex::MultiFab* seb_snow_share (int lev) noexcept {
        return active() ? m_snow.share(lev) : nullptr;
    }

    /**
     * @brief With erf.radiation.seb_moisture_c1_from_soil and the soil map, print how many
     * land columns of level @p lev have a category without a texture in Noilhan and
     * Planton's Table 2 and so keep C1 = 1. step() calls it once per level. Public because
     * it launches a device lambda (CUDA does not allow one in a private member).
     */
    void note_columns_without_c1 (int lev, const amrex::iMultiFab* land_mask) const;

    /**
     * @brief Set the model time of level @p lev, as seconds since 1970-01-01 00:00 UTC
     * (start_time plus the level's time). With
     * erf.radiation.seb_leaf_area_index_follows_date the leaf area index of the level
     * becomes the land-use category's table value at that date (noahmp_leaf_area_index);
     * otherwise nothing changes. ERF calls it at the start and at the end of each step of
     * the level (the end's value is the next step's, which the outputs show) and at
     * start-up and restart, so no checkpoint holds the value.
     */
    void set_model_time (int lev, double epoch_time);

    /**
     * @brief The leaf area index level @p lev's balance takes [m^2/m^2]:
     * erf.radiation.seb_leaf_area_index, or with seb_leaf_area_index_follows_date its value
     * at the last set_model_time: during a step, at the step's start; between steps, the
     * value the next step takes. Without a vegetation type it is not used.
     */
    [[nodiscard]] amrex::Real leaf_area_index (int lev) const;

    /**
     * @brief The stem area index level @p lev's balance takes [m^2/m^2] with
     * erf.radiation.seb_soil_under_canopy: erf.radiation.seb_stem_area_index, or with
     * seb_leaf_area_index_follows_date its value at the date of leaf_area_index(lev).
     */
    [[nodiscard]] amrex::Real stem_area_index (int lev) const;

    /**
     * @brief Write into component @p dst_comp of @p dst (on the level's 2D grids) the leaf
     * area index the balance takes: leaf_area_index(lev) on the vegetated land columns (with
     * erf.radiation.seb_vegetation_type_from_file those whose category has vegetation), 0 on
     * the columns without vegetation, and -999 where @p footprint or @p land_mask, when
     * given, mark a column the balance does not update.
     *
     * @return false, with @p dst untouched, when the level has not been built or no
     *         vegetation type is set.
     */
    [[nodiscard]] bool fill_leaf_area_index (int lev, amrex::MultiFab& dst, int dst_comp,
                                             const amrex::MultiFab* footprint = nullptr,
                                             const amrex::iMultiFab* land_mask = nullptr) const;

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
     * vapor-deficit parameter HS; with erf.radiation.seb_soil_under_canopy, the resistance
     * between the soil and the canopy air times u* (ERF_CanopyAir.H). Absent pieces are a fraction of 0, resistances of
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
     * @param leaves with erf.radiation.seb_canopy_interception, the columns without
     *             leaves and the step (SEBLeafColumns): a building footprint and a water
     *             column get WetLeafFraction = no_wet_leaves, as a column without a canopy
     *             or leaf area does, and WetLeafWaterRate is the water on the leaves over
     *             the step (no_wet_leaf_limit without a step).
     */
    [[nodiscard]] const amrex::MultiFab* seb_surface_moisture (int lev,
                                                               const SEBTypeMaps& maps = SEBTypeMaps{},
                                                               const SEBLeafColumns& leaves = SEBLeafColumns{});

    /**
     * @brief With erf.radiation.seb_stomatal_resistance = ball_berry, the field of
     * seb_surface_moisture, into whose CanopyResistanceWithoutVPD the surface layer writes
     * the canopy resistance it forms (SurfaceLayer::set_skin_moisture); nullptr with the
     * Jarvis form or without a canopy. seb_surface_moisture itself leaves 1e6 s/m there.
     */
    [[nodiscard]] amrex::MultiFab* seb_ball_berry_resistance (int lev) noexcept;

    /**
     * @brief The field seb_surface_moisture last computed for level lev, for the output;
     * nullptr when the option is off or the level has not been built. Before the first
     * call it holds zeros.
     */
    [[nodiscard]] const amrex::MultiFab* seb_surface_moisture_field (int lev) const
    {
        if (!active() || !m_rad->seb_surface_layer_uses_moisture ||
            lev < 0 || lev >= static_cast<int>(m_moisture.size())) {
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

    /** @brief True when seb_surface_moisture forms a canopy resistance, which reads the
     *  shortwave down at the surface: erf.radiation.seb_surface_layer_uses_moisture with a
     *  soil and a vegetation type (RadChoice::init_params requires the soil type then). */
    [[nodiscard]] bool canopy_reads_shortwave () const {
        return m_rad && m_rad->seb_enable && m_rad->seb_surface_layer_uses_moisture &&
               m_rad->seb_vegetation_type != 0 && m_rad->seb_soil_type != 0;
    }

    /**
     * @brief True when the deep temperature is part of the state: it evolves
     * (erf.radiation.seb_deep_prognostic_enable) or it was set per column from the initial
     * file (erf.radiation.seb_init_t_deep_from_file). It is then not reset to
     * erf.radiation.seb_t_deep_default at a radiation step, it is one of
     * seb_prognostic_fields and it is written to the checkpoint and read back.
     */
    [[nodiscard]] bool seb_t_deep_is_state () const {
        return active() &&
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
        return active() &&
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
        return defined(lev) ? m_t_deep[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* seb_q_deep (int lev) const {
        return defined(lev) ? m_q_deep[lev].get() : nullptr;
    }

    /** @brief The hydrology's rain rate of the last step [kg/m^2/s], in component 0 (nullptr without seb_precipitation_source) and running totals [kg/m^2] (nullptr without the hydrology). Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* hydrology_rain_rate (int lev) const {
        return active() ? m_precip.rate(lev) : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* hydrology_totals (int lev) {
        return active() ? m_hydro.totals(lev) : nullptr;
    }

    /** @brief The snow water equivalent [kg/m^2] and the snow layer's running totals (ForceRestoreSnow::Total components) [kg/m^2]; nullptr without erf.radiation.seb_snow_enable. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* snow_swe (int lev) { return active() ? m_snow.swe(lev) : nullptr; }
    [[nodiscard]] const amrex::MultiFab* snow_totals (int lev) { return active() ? m_snow.totals(lev) : nullptr; }
    /** @brief The snow density [kg/m^3], the snow albedo [-] and the snowfall since the last albedo refresh [kg/m^2] (ForceRestoreSnow::Age components); nullptr without erf.radiation.seb_snow_ageing_enable. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* snow_age (int lev) { return active() ? m_snow.age(lev) : nullptr; }

    /** @brief The soil ice content [m^3/m^3] (ForceRestoreSoilIce::Layer components) and its running totals (ForceRestoreSoilIce::Total components) [kg/m^2]; nullptr without erf.radiation.seb_soil_freezing_enable. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* soil_ice (int lev) { return active() ? m_soil_ice.ice(lev) : nullptr; }
    [[nodiscard]] const amrex::MultiFab* soil_ice_totals (int lev) { return active() ? m_soil_ice.totals(lev) : nullptr; }

    /** @brief The water on the leaves [kg/m^2] and its running totals (ForceRestoreCanopyWater::Total components) [kg/m^2]; nullptr without erf.radiation.seb_canopy_interception. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* canopy_water (int lev) { return active() ? m_canopy_water.water(lev) : nullptr; }
    [[nodiscard]] const amrex::MultiFab* canopy_water_totals (int lev) { return active() ? m_canopy_water.totals(lev) : nullptr; }

    /**
     * @brief With erf.radiation.seb_snow_roughness, write the roughness length with snow
     * into @p z0 (ForceRestoreSnow::apply_roughness): it holds the snow-free roughness
     * length [m] of each land column on the layout of snow_swe(lev), and a value <= 0 in
     * each water column, which is left as it is. A no-op for a level without the snow layer.
     */
    void apply_snow_roughness (int lev, amrex::MultiFab& z0, const RadChoice& rad_choice) const {
        if (active()) { m_snow.apply_roughness(lev, z0, ForceRestoreSnow::params(rad_choice)); }
    }

    /** @brief True when the force-restore state is being evolved and so needs transferring. */
    [[nodiscard]] bool seb_prognostic_active () const {
        return active() && m_rad->seb_prognostic_enable;
    }

    /**
     * @brief The downwelling radiation at the ground of @p lev (2D: i,j; components
     * SFC_DOWN_BEAM, SFC_DOWN_DIFFUSE, SFC_DOWN_LW, W/m^2), or nullptr when the level keeps
     * none (no prognostic balance on the radiation's fluxes) or has not yet had a sweep or,
     * on a nest, a balance step. On a level that sweeps it is the last
     * sweep's, and with erf.radiation.seb_albedo_sun_angle, from the update after the dycore
     * on, its beam and diffuse light as buildings and the topographic correction left them;
     * on a nest, what its parent last handed it. ERF interpolates it from a
     * parent to a nest (ERF::fill_seb_nest_forcing()). Read-only.
     */
    [[nodiscard]] const amrex::MultiFab* surface_downwelling (int lev) const noexcept {
        return (active() && lev >= 0 && lev < static_cast<int>(m_sfc_down.size()) &&
                m_sfc_down[lev] && m_sfc_down_set[lev] != 0) ? m_sfc_down[lev].get() : nullptr;
    }

    /**
     * @brief The field the radiation fills with the downwelling at the ground (on a level
     * that sweeps) or ERF with the parent's (on a nest); nullptr when the level keeps none.
     */
    [[nodiscard]] amrex::MultiFab* nest_downwelling (int lev) noexcept {
        return (active() && lev >= 0 && lev < static_cast<int>(m_sfc_down.size()))
               ? m_sfc_down[lev].get() : nullptr;
    }

    /** @brief Mark the downwelling of @p lev as filled (by a sweep or, on a nest, a balance step). */
    void mark_downwelling_set (int lev) {
        if (lev >= 0 && lev < static_cast<int>(m_sfc_down.size()) && m_sfc_down[lev]) { m_sfc_down_set[lev] = 1; }
    }

    //! Components of surface_downwelling(): the direct beam, the diffuse shortwave and
    //! the longwave reaching the ground [W/m^2].
    static constexpr int SFC_DOWN_BEAM = 0;
    static constexpr int SFC_DOWN_DIFFUSE = 1;
    static constexpr int SFC_DOWN_LW = 2;
    static constexpr int SFC_DOWN_NCOMP = 3;

    /** @brief Mark the balance of @p lev as updated after a radiation call (seb_sw_net()). */
    void mark_updated (int lev) {
        if (lev >= 0 && lev < static_cast<int>(m_seb_updated.size())) { m_seb_updated[lev] = 1; }
    }

    /**
     * @brief The net shortwave and longwave [W/m^2] the balance of @p lev used at its last
     * update after the dycore (with a building cover's footprints, shadow and walls
     * applied); nullptr when the balance is off, before the level's first such update
     * after a radiation call (the initial plotfile, the one a restart writes), or on a
     * level that takes no radiation of its own. Read-only: for output.
     */
    [[nodiscard]] const amrex::MultiFab* seb_sw_net (int lev) const {
        return (defined(lev) && m_seb_updated[lev] != 0) ? m_sw_flux_sfc[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* seb_lw_net (int lev) const {
        return (defined(lev) && m_seb_updated[lev] != 0) ? m_lw_flux_sfc[lev].get() : nullptr;
    }

    /**
     * @brief Drop the shortwave down of the checkpoint of @p lev: from the first radiation
     * call on, the net shortwave and the albedo take over (see read_checkpoint). The
     * radiation that drives the balance calls it at the top of each of its calls, on every
     * level, including a level that takes its radiation from its parent and so never
     * reaches fill_forcing().
     */
    void drop_restart_shortwave (int lev) {
        if (lev >= 0 && lev < static_cast<int>(m_sw_down_restart.size())) { m_sw_down_restart[lev].reset(); }
    }

    /** @brief Write the prognostic surface state of one level. */
    void write_checkpoint (int lev, const std::string& checkpointname) const;

    /** @brief Read it back when the checkpoint carries it; else keep defaults. */
    void read_checkpoint (int lev, const std::string& restart_chkfile,
                          const amrex::Periodicity& period);

private:
    const RadChoice* m_rad = nullptr;

    // The ground's properties and skin (2D: i,j).
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_alb_sw;      // for the diffuse light, and without m_alb_dir for the beam too
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_alb_dir;     // for the direct beam (seb_albedo_sun_angle)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_cosz;        // cosine of the zenith angle m_alb_dir is formed with
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_emiss_lw;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_t_sfc;       // prognostic with seb_prognostic_enable

    // The balance's fields (2D: i,j).
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_flux_sfc; // net absorbed shortwave [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_lw_flux_sfc; // net absorbed longwave [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_hfx_sfc;     // sensible heat flux [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_lh_sfc;      // latent heat flux [W/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_grdflx_sfc;  // ground heat flux [W/m^2]
    /// Heat the last force-restore update conducted into the deep soil [W/m^2]; output only
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_restore_flux;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_q_sfc;       // surface moisture, prognostic (see RadChoice::seb_q_sfc_default)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_t_deep;      // deep-soil temperature [K]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_q_deep;      // deep-soil moisture q_s restores to
    // (both constant at their defaults unless erf.radiation.seb_deep_prognostic_enable; the
    // deep temperature is also kept per column with erf.radiation.seb_init_t_deep_from_file)
    ForceRestorePrecipRate m_precip;                                // rain and snowfall of the step (ERF_ForceRestorePrecipRate.H)
    ForceRestoreHydrology m_hydro;                                  // rain, runoff, drainage (ERF_ForceRestoreHydrologyState.H)
    bool m_snow_step_warned = false;                                // the step warning of seb_snow_ageing_enable was considered
    ForceRestoreSnow m_snow;                                        // snow water equivalent (ERF_ForceRestoreSnowState.H)
    ForceRestoreSoilIce m_soil_ice;                                 // frozen soil water (ERF_ForceRestoreSoilIceState.H)
    ForceRestoreCanopyWater m_canopy_water;                         // water on the leaves (ERF_ForceRestoreCanopyWaterState.H)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_moisture;    // seb_surface_moisture (seb_surface_layer_uses_moisture)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sw_down_restart; // shortwave down of the checkpoint, until the first radiation call (read_checkpoint)
    mutable std::unique_ptr<SEBTypeTablesOnDevice> m_type_tables;    // the category tables of seb_surface_moisture, the heat capacity and C1 from the soil and the leaf area index output, in device memory (a cache, made on first use)
    std::function<SEBTypeMaps(int)> m_type_maps_source;             // the soil categories of a level (set_type_maps_source)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_c_from_soil; // heat capacity of the step (seb_heat_capacity_from_soil_water)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_c1;          // C1 terms of each column (seb_moisture_c1_from_soil; SEBMoistureC1 components), formed once per level layout
    amrex::Vector<int> m_c1_ready;                                  // m_c1 holds the terms of the level's soil (formed at its first step after define_level)
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_ground_share; // the soil's share of the latent heat, written by the surface layer (seb_moisture_c1_from_soil, seb_soil_under_canopy)
    amrex::Vector<int> m_restore_formed;                            // step() has run on the level since define_level, so m_restore_flux holds its update's term
    amrex::Vector<int> m_share_formed;                              // a step has run on the level since define_level, so the surface layer has written m_ground_share
    amrex::Vector<amrex::Real> m_lai;                               // leaf area index of each level (set_model_time)
    amrex::Vector<amrex::Real> m_sai;                               // stem area index of each level (set_model_time)
    amrex::Vector<double> m_lai_time;                               // the model time of m_lai and m_sai (set_model_time); NaN before the first
    amrex::Vector<int> m_c1_noted;                                  // the count of columns without a Table 2 texture was printed

    // The downwelling radiation at the ground (surface_downwelling(), SFC_DOWN_NCOMP
    // components, 2D: i,j), allocated with a prognostic balance on the radiation's fluxes:
    // on a level that sweeps the sweep writes it, on a nest ERF fills it from the parent.
    // Formed again every step, so no checkpoint holds it.
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_sfc_down;
    amrex::Vector<int> m_sfc_down_set;   // 1 once a sweep or, on a nest, a balance step has filled it

    // Whether the balance of the level has updated after a radiation call (seb_sw_net()).
    amrex::Vector<int> m_seb_updated;
};

#endif // ERF_FORCE_RESTORE_LAND_H_
