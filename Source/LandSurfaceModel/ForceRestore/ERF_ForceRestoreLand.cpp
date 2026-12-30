#include <ERF_ForceRestoreLand.H>
#include <ERF_ForceRestoreLSMFields.H>
#include <ERF_Constants.H>
#include <ERF_ReadCheckpointMF.H>
#include <ERF_SimplifiedSEB.H>
#include <ERF_SurfaceMoisture.H>
#include <ERF_BallBerry.H>
#include <ERF_CanopyAir.H>
#include <ERF_SEBTurbulentFlux.H>
#include <ERF_SEBLandMask.H>
#include <AMReX_VisMF.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Utility.H>
#include <AMReX_Print.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Gpu.H>
#include <cmath>
#include <limits>
#include <string>

using namespace amrex;

namespace {
/**
 * @brief Stop when @p footprint is given and is not on the grids of @p field: step() and
 * residual() index it with the MFIter of the land's own 2D fields.
 * @param who the caller, named in the message
 */
void
assert_footprint_layout (const MultiFab* footprint, const FabArrayBase& field, const char* who)
{
    if (footprint == nullptr) { return; }
    if (footprint->boxArray() != field.boxArray() ||
        footprint->DistributionMap() != field.DistributionMap()) {
        Abort(std::string(who) + ": the building footprints are not on the level's 2D grids");
    }
}
} // namespace

/**
 * @file ERF_ForceRestoreLand.cpp
 * @brief ForceRestoreLand: the force-restore ground of the surface energy balance.
 *
 * The state (skin temperature, surface and deep water, deep temperature, snow, the
 * hydrology's totals), the forcing it is integrated on (net shortwave and longwave, H, LE,
 * G), the explicit force-restore step (ERF_SimplifiedSEB.H) with the snow layer and the
 * hydrology after it, the residual diagnostic and the checkpoint files. Every field is 2D
 * (k = 0) on the level's horizontal grids, with one ghost cell in x and y.
 */

void
ForceRestoreLand::resize (int nlevs_max, const RadChoice& rad_choice)
{
    m_rad = &rad_choice;
    m_alb_sw.resize(nlevs_max);
    m_alb_dir.resize(nlevs_max);
    m_cosz.resize(nlevs_max);
    m_emiss_lw.resize(nlevs_max);
    m_t_sfc.resize(nlevs_max);
    m_sw_flux_sfc.resize(nlevs_max);
    m_lw_flux_sfc.resize(nlevs_max);
    m_hfx_sfc.resize(nlevs_max);
    m_lh_sfc.resize(nlevs_max);
    m_grdflx_sfc.resize(nlevs_max);
    m_restore_flux.resize(nlevs_max);
    m_c_from_soil.resize(nlevs_max);
    m_c1.resize(nlevs_max);
    m_ground_share.resize(nlevs_max);
    m_c1_noted.resize(nlevs_max, 0);
    m_c1_ready.resize(nlevs_max, 0);
    m_share_formed.resize(nlevs_max, 0);
    m_restore_formed.resize(nlevs_max, 0);
    m_lai.resize(nlevs_max, std::numeric_limits<Real>::quiet_NaN());
    m_sai.resize(nlevs_max, std::numeric_limits<Real>::quiet_NaN());
    m_lai_time.resize(nlevs_max, std::numeric_limits<double>::quiet_NaN());
    m_q_sfc.resize(nlevs_max);
    m_t_deep.resize(nlevs_max);
    m_q_deep.resize(nlevs_max);
    m_moisture.resize(nlevs_max);
    m_sw_down_restart.resize(nlevs_max);
    m_sfc_down.resize(nlevs_max);
    m_sfc_down_set.resize(nlevs_max, 0);
    m_seb_updated.resize(nlevs_max, 0);
    m_precip.resize(nlevs_max);
    m_hydro.resize(nlevs_max);
    m_snow.resize(nlevs_max);
    m_soil_ice.resize(nlevs_max);
    m_canopy_water.resize(nlevs_max);
}

void
ForceRestoreLand::define_level (int lev,
                                const RadChoice& rad_choice,
                                const BoxArray& ba2d,
                                const DistributionMapping& dm)
{
    m_rad = &rad_choice;
    if (!active()) { return; }

    // 2D surface fields on the horizontal BoxArray, one ghost cell in x and y
    const IntVect ng_sfc{1,1,0};
    m_alb_sw[lev]   = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_emiss_lw[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_t_sfc[lev]    = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_alb_sw[lev]->setVal(rad_choice.surface_albedo_sw);
    // The albedo for the direct beam and the sun it is formed with. Until the first
    // fill_forcing there is no sun, and the two albedos are the same. No ghost columns:
    // fill_forcing forms it on the valid ones, and nothing reads it beyond them.
    if (rad_choice.seb_albedo_sun_angle) {
        m_alb_dir[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_alb_dir[lev]->setVal(rad_choice.surface_albedo_sw);
        m_cosz[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_cosz[lev]->setVal(Real(0.0));
    } else {
        m_alb_dir[lev].reset();
        m_cosz[lev].reset();
    }
    m_emiss_lw[lev]->setVal(rad_choice.surface_emissivity_lw);
    m_t_sfc[lev]->setVal(rad_choice.rad_t_sfc);

    m_sw_flux_sfc[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_lw_flux_sfc[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_hfx_sfc[lev]     = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_lh_sfc[lev]      = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_grdflx_sfc[lev]  = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_restore_flux[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
    m_q_sfc[lev]       = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_t_deep[lev]      = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_q_deep[lev]      = std::make_unique<MultiFab>(ba2d, dm, 1, ng_sfc);
    m_sw_flux_sfc[lev]->setVal(rad_choice.seb_sw_flux_default);
    m_lw_flux_sfc[lev]->setVal(rad_choice.seb_lw_flux_default);
    m_hfx_sfc[lev]->setVal(rad_choice.seb_hfx_default);
    m_lh_sfc[lev]->setVal(rad_choice.seb_lh_default);
    m_grdflx_sfc[lev]->setVal(rad_choice.seb_grdflx_default);
    // No update has run on the level yet: no heat has been conducted to the deep soil, and
    // fill_ground_heat_flux writes -999 until one does.
    m_restore_flux[lev]->setVal(Real(0.0));
    if (lev < static_cast<int>(m_restore_formed.size())) { m_restore_formed[lev] = 0; }
    m_q_sfc[lev]->setVal(rad_choice.seb_q_sfc_default);
    m_t_deep[lev]->setVal(rad_choice.seb_t_deep_default);
    m_q_deep[lev]->setVal(rad_choice.seb_q_deep_default);
    if (rad_choice.seb_surface_layer_uses_moisture) {
        m_moisture[lev] = std::make_unique<MultiFab>(ba2d, dm,
                                                     erf_surface_moisture::NumComponents, ng_sfc);
        m_moisture[lev]->setVal(0.0);
    } else {
        m_moisture[lev].reset();
    }
    // The category tables the heat capacity from the soil reads (fill_surface_heat_capacity),
    // and the level's heat capacity of the step, formed again at every step.
    if (rad_choice.seb_heat_capacity_from_soil_water) {
        if (!m_type_tables) {
            m_type_tables = std::make_unique<SEBTypeTablesOnDevice>();
        }
        m_c_from_soil[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
    } else {
        m_c_from_soil[lev].reset();
    }
    // The same for C1 of the surface water (fill_moisture_c1).
    if (rad_choice.seb_moisture_c1_from_soil) {
        if (!m_type_tables) {
            m_type_tables = std::make_unique<SEBTypeTablesOnDevice>();
        }
        m_c1[lev] = std::make_unique<MultiFab>(ba2d, dm, SEBMoistureC1::NumComponents, 0);
    } else {
        m_c1[lev].reset();
    }
    // The terms depend only on the soil map and d_s: step() forms them once on this layout,
    // after ERF has filled the level's soil categories. A regrid can bring columns of a
    // category without a Table 2 texture: count them again.
    if (lev < static_cast<int>(m_c1_ready.size())) { m_c1_ready[lev] = 0; }
    if (lev < static_cast<int>(m_c1_noted.size())) { m_c1_noted[lev] = 0; }
    // The soil's share of the latent heat, which the surface layer writes when it forms
    // the surface mixing ratio from its sources (fill_qsurf_with_skin_moisture), on the
    // layout of the moisture field it reads. 1 until it does: all of it. C1 takes it; with
    // soil under the canopy it is an output only, unless C1 is on too.
    if ((rad_choice.seb_moisture_c1_from_soil || rad_choice.seb_soil_under_canopy) &&
        rad_choice.seb_surface_layer_uses_moisture) {
        m_ground_share[lev] = std::make_unique<MultiFab>(ba2d, dm, 1, 0);
        m_ground_share[lev]->setVal(Real(1.0));
    } else {
        m_ground_share[lev].reset();
    }
    // Not formed until the level's first step (fill_ground_evaporation_share writes -999).
    if (lev < static_cast<int>(m_share_formed.size())) { m_share_formed[lev] = 0; }
    // The leaf area index of the level at the current model time: a level made by a regrid
    // takes the date of the level below it (or, for level 0, its own last date), which is the
    // time of the regrid; before the first set_model_time, the start-date value.
    {
        double t = std::numeric_limits<double>::quiet_NaN();
        if (lev > 0 && lev - 1 < static_cast<int>(m_lai_time.size())) { t = m_lai_time[lev - 1]; }
        if (lev == 0) { t = m_lai_time[0]; }
        if (!std::isnan(t)) {
            set_model_time(lev, t);
        } else {
            m_lai[lev] = rad_choice.seb_leaf_area_index;
            m_sai[lev] = rad_choice.seb_stem_area_index;
        }
    }
    // Made again only by read_checkpoint; a level defined anew starts without it.
    m_sw_down_restart[lev].reset();
    // The precipitation rate of the step, and the hydrology's running totals (each a
    // no-op when it is off).
    m_precip.define_level(lev, rad_choice, ba2d, dm);
    m_hydro.define_level(lev, rad_choice, ba2d, dm, ng_sfc);
    // The snow water equivalent and its running totals (a no-op when it is off).
    m_snow.define_level(lev, rad_choice, ba2d, dm, ng_sfc);
    // The soil ice and its running totals (a no-op when it is off).
    m_soil_ice.define_level(lev, rad_choice, ba2d, dm, ng_sfc);
    // The water on the leaves and its running totals (a no-op when it is off).
    m_canopy_water.define_level(lev, rad_choice, ba2d, dm, ng_sfc);

    // The downwelling radiation at the ground (surface_downwelling()): on a level that
    // sweeps, for a nest below it; on a nest, what the parent hands it. One ghost column:
    // when a level is the parent of a nest, ERF::fill_seb_nest_forcing() refreshes it
    // (seb_extend_halo()) before the interpolation reads it.
    if (rad_choice.seb_prognostic_enable && rad_choice.seb_use_radiation_fluxes) {
        m_sfc_down[lev] = std::make_unique<MultiFab>(ba2d, dm, SFC_DOWN_NCOMP, ng_sfc);
        m_sfc_down[lev]->setVal(0.0);
    } else {
        m_sfc_down[lev].reset();
    }
    m_sfc_down_set[lev] = 0;
    m_seb_updated[lev] = 0;
}

void
ForceRestoreLand::fill_forcing (int lev,
                                LandSurface& lsm,
                                const Vector<const MultiFab*>& radiation_inputs,
                                bool noahmp_active,
                                bool sw_flux_from_rad,
                                bool lw_flux_from_rad,
                                const MultiFab* sfc_sens_flux,
                                const MultiFab* sfc_laten_flux,
                                int surface_k,
                                const SEBSurfaceMaps& surface_maps,
                                const MultiFab* footprint,
                                const iMultiFab* land_mask)
{
    if (!active()) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(defined(lev),
        "ForceRestoreLand::fill_forcing called on a level define_level has not built");
    const RadChoice& rad_choice = *m_rad;
    using namespace force_restore_lsm;

    fill_or_copy(m_alb_sw[lev].get(), lsm, lev, broadband_albedo_name, rad_choice.surface_albedo_sw);
    // With erf.radiation.seb_albedo_from_file the file's albedo of each column
    // replaces the one domain value just written. With the snow layer it is the
    // snow-free ALBBCK (ERF requires it then), and the snow below blends onto it;
    // without, it can be ALBEDO. ERF refuses the input with a land-surface model.
    if (surface_maps.albedo) {
        seb_apply_surface_map(*m_alb_sw[lev], *surface_maps.albedo, "albedo");
    }
    // The soil water and the sun act on the ground's own albedo; a land-surface model's is
    // the sweep's first choice and already holds them.
    if ((rad_choice.seb_albedo_saturated >= 0.0 || rad_choice.seb_albedo_sun_angle) &&
        ((noahmp_active && has_field(lsm, lev, broadband_albedo_name)) ||
         (radiation_inputs.size() > 2 && radiation_inputs[2] != nullptr))) {
        amrex::Abort(std::string("erf.radiation.") +
                     (rad_choice.seb_albedo_sun_angle ? "seb_albedo_sun_angle" : "seb_albedo_saturated") +
                     " acts on the albedo of the force-restore ground, but a land-surface model "
                     "supplies the albedo here; leave it out with a land-surface model");
    }
    // With erf.radiation.seb_albedo_saturated, the bare soil darkens with the water of its
    // surface layer, liquid and frozen, at the start of the step. The vegetated fraction is
    // the one the surface layer last formed (seb_surface_moisture, called before the
    // radiation each step), as for the snow below. Where a canopy masks the snow (DRM95
    // Eq. 22) the ground and the canopy enter with weights of their own: the field then holds
    // the bare soil's albedo until the snow below adds the canopy's.
    const bool canopy_apart = rad_choice.seb_albedo_saturated >= 0.0 && rad_choice.seb_snow_enable &&
                              rad_choice.seb_snow_canopy_masking && m_snow.defined(lev);
    if (rad_choice.seb_albedo_saturated >= 0.0) {
        seb_apply_soil_wetness(*m_alb_sw[lev], rad_choice.seb_albedo_saturated, *m_q_sfc[lev],
                               m_soil_ice.ice(lev), ForceRestoreSoilIce::Surface,
                               (rad_choice.seb_vegetation_type != 0 && !canopy_apart)
                                   ? m_moisture[lev].get() : nullptr,
                               erf_surface_moisture::VegetationFraction,
                               footprint, land_mask);
    }
    // With erf.radiation.seb_albedo_sun_angle, the snow-free albedo for the direct beam. The
    // call after the dycore finds the sun and the soil water of the call before it.
    if (m_alb_dir[lev]) {
        seb_fill_direct_albedo(*m_alb_dir[lev], *m_alb_sw[lev], *m_cosz[lev], footprint, land_mask);
    }
    // With the snow layer, the albedo of each column is the blend of the snow-free
    // value just written and the snow albedo (Douville et al. 1995, Eq. 8).
    if (rad_choice.seb_snow_enable && m_snow.defined(lev)) {
        // The sweep takes a land-surface model's albedo before this field;
        // the snow would then melt under an albedo that does not see it.
        if ((noahmp_active && has_field(lsm, lev, broadband_albedo_name)) ||
            (radiation_inputs.size() > 2 && radiation_inputs[2] != nullptr)) {
            amrex::Abort("erf.radiation.seb_snow_enable acts on the two-stream surface "
                         "albedo, but a land-surface model supplies the albedo here; turn "
                         "it off with a land-surface model");
        }
        // No snow lies on a building footprint, or on water.
        // With erf.radiation.seb_snow_canopy_masking, the canopy masks the snow (DRM95
        // Eq. 22) with the vegetation fraction and roughness length the surface layer last
        // formed (seb_surface_moisture, called before the radiation each step). The input
        // needs seb_vegetation_type, so the field exists; apply_albedo asserts it, as step does.
        const bool masking = rad_choice.seb_snow_canopy_masking;
        // The snow's own albedo is one value for the beam and the diffuse light (DRM95).
        const Real alb_canopy = canopy_apart ? rad_choice.surface_albedo_sw : Real(-1.0);
        for (MultiFab* alb : {m_alb_sw[lev].get(), m_alb_dir[lev].get()}) {
            if (alb == nullptr) { continue; }
            // The canopy's albedo for the beam takes the column's sun, as the soil's did above.
            const MultiFab* canopy_sun = (canopy_apart && alb == m_alb_dir[lev].get())
                                       ? m_cosz[lev].get() : nullptr;
            m_snow.apply_albedo(lev, *alb, ForceRestoreSnow::params(rad_choice),
                                footprint, land_mask, masking ? m_moisture[lev].get() : nullptr,
                                erf_surface_moisture::VegetationFraction,
                                erf_surface_moisture::VegetationRoughness, alb_canopy, canopy_sun);
        }
    }
    fill_or_copy(m_emiss_lw[lev].get(), lsm, lev, "sfc_emis", rad_choice.surface_emissivity_lw);
    // With erf.radiation.seb_emissivity_from_file, the file's emissivity of each column.
    if (surface_maps.emissivity) {
        seb_apply_surface_map(*m_emiss_lw[lev], *surface_maps.emissivity, "emissivity");
    }

    // In prognostic mode, do not seed this state from an LSM field.
    // The radiation applies external-provider precedence directly,
    // and the post-dycore update advances this state only when
    // the balance owns the surface-temperature boundary.
    if (!rad_choice.seb_prognostic_enable) {
        fill_or_copy(m_t_sfc[lev].get(), lsm, lev, "t_sfc", rad_choice.rad_t_sfc);
    }

    // Net absorbed shortwave: Noah-MP splits it into the canopy (sav)
    // and ground (sag) parts. Net longwave: Noah-MP's fira is the
    // net flux to the atmosphere (positive up); the SEB wants the
    // absorbed flux, so the sign flips.
    if (!sw_flux_from_rad) {
        fill_or_copy(m_sw_flux_sfc[lev].get(), lsm, lev, "sav",
                     rad_choice.seb_sw_flux_default, 1.0, "sag");
    }
    if (!lw_flux_from_rad) {
        fill_or_copy(m_lw_flux_sfc[lev].get(), lsm, lev, "fira",
                     rad_choice.seb_lw_flux_default, -1.0);
    }
    // H and LE: a land-surface field of that name, else the flux the
    // surface layer applies to the air (so the ground loses what the air
    // receives), else the scalar defaults; see ERF_SEBTurbulentFlux.H.
    // No land model exposes "hfx" or "lh" today, so without one the
    // surface layer is the source. G is Noah-MP's grdflx when present.
    //
    // At the post-dycore call, the one the force-restore update uses, the
    // surface layer's flux is the one it applied during this step. At the
    // pre-dycore call it is the previous step's, which only the residual
    // diagnostic reads.
    fill_seb_turbulent_flux(*m_hfx_sfc[lev], SEBTurbulentFlux::Sensible,
                            field(lsm, lev, "hfx"), sfc_sens_flux, surface_k,
                            rad_choice.seb_turbulent_flux_source,
                            rad_choice.seb_hfx_default);
    fill_seb_turbulent_flux(*m_lh_sfc[lev], SEBTurbulentFlux::Latent,
                            field(lsm, lev, "lh"), sfc_laten_flux, surface_k,
                            rad_choice.seb_turbulent_flux_source,
                            rad_choice.seb_lh_default);
    fill_or_copy(m_grdflx_sfc[lev].get(), lsm, lev, "grdflx", rad_choice.seb_grdflx_default);

    // Gate q_sfc fill on prognostic mode: same reasoning as t_sfc.
    if (!rad_choice.seb_prognostic_enable) {
        fill_or_copy(m_q_sfc[lev].get(), lsm, lev, "noahmp_water_vapor_mixing_ratio_2m_vegetated", rad_choice.seb_q_sfc_default);
    }
    // No LSM exposes a deep-soil temperature or moisture in kg/kg by
    // name (Noah-MP's smstav / smstot are soil-moisture availability
    // and total column water), so the reservoir values are the
    // scalar defaults. With erf.radiation.seb_deep_prognostic_enable they evolve
    // (ERF_ForceRestoreHydrology.H) and are left alone here. So is the deep
    // temperature that erf.radiation.seb_init_t_deep_from_file set per column and
    // the deep moisture that erf.radiation.seb_init_soil_moisture_from_file set.
    if (!seb_t_deep_is_state()) {
        m_t_deep[lev]->setVal(rad_choice.seb_t_deep_default);
    }
    if (!seb_q_deep_is_state()) {
        m_q_deep[lev]->setVal(rad_choice.seb_q_deep_default);
    }
}

ForceRestoreLand::Residual
ForceRestoreLand::residual (int lev, const MultiFab* footprint, const iMultiFab* land_mask) const
{
    Residual out;
    if (!defined(lev)) { return out; }
    seb_assert_land_mask_layout(land_mask, *m_sw_flux_sfc[lev], "ForceRestoreLand::residual");
    assert_footprint_layout(footprint, *m_sw_flux_sfc[lev], "ForceRestoreLand::residual");
    // GPU-safe reduction for SEB residuals: sum, abs(max) and column count
    ReduceOps<ReduceOpSum, ReduceOpMax, ReduceOpSum> seb_reduce_ops;
    ReduceData<amrex::Real, amrex::Real, amrex::Long> seb_reduce_data(seb_reduce_ops);
    using SEBReduceTuple = typename decltype(seb_reduce_data)::Type;

    // Tiled: the work below is per surface column, and the tiles partition the valid
    // boxes. The boxes are the state's, flattened.
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_sw_flux_sfc[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto& lo = bx.loVect();
        const auto& hi = bx.hiVect();
        Box xy_box(IntVect(lo[0], lo[1], 0), IntVect(hi[0], hi[1], 0));

        // Get SEB field arrays
        Array4<const amrex::Real> sw_flux_arr = m_sw_flux_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> lw_flux_arr = m_lw_flux_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> hfx_arr = m_hfx_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> lh_arr = m_lh_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> grdflx_arr = m_grdflx_sfc[lev]->const_array(mfi);
        // A building's footprint is not ground the balance runs on.
        const bool skip_footprints = (footprint != nullptr);
        Array4<const amrex::Real> foot_arr;
        if (skip_footprints) { foot_arr = footprint->const_array(mfi); }
        // Nor is a water column (land mask 0).
        const SEBLandMaskView lmask = seb_land_mask_view(land_mask, mfi);

        seb_reduce_ops.eval(xy_box, seb_reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int /*k_unused*/) -> SEBReduceTuple {
                if ((skip_footprints && foot_arr(i, j, 0) > amrex::Real(0.5)) ||
                    lmask.water(i, j)) {
                    return {amrex::Real(0.0), amrex::Real(0.0), amrex::Long(0)};
                }
                amrex::Real sw_net = sw_flux_arr(i, j, 0);
                amrex::Real lw_net = lw_flux_arr(i, j, 0);
                amrex::Real hfx = hfx_arr(i, j, 0);
                amrex::Real lh = lh_arr(i, j, 0);
                amrex::Real grdflx = grdflx_arr(i, j, 0);

                // Compute residual using helper function
                amrex::Real res = diagnose_seb_residual(sw_net, lw_net, hfx, lh, grdflx);

                // Return sum and abs(max) of residual, and the column count
                return {res, std::abs(res), amrex::Long(1)};
            }
        );
    }

    // Copy results from device to host
    auto seb_reduce_tuple = seb_reduce_data.value(seb_reduce_ops);
    out.sum = amrex::get<0>(seb_reduce_tuple);
    out.max = std::max(out.max, amrex::get<1>(seb_reduce_tuple));
    out.columns = amrex::get<2>(seb_reduce_tuple);
    ParallelDescriptor::ReduceRealSum(out.sum);
    ParallelDescriptor::ReduceRealMax(out.max);
    ParallelDescriptor::ReduceLongSum(out.columns);
    return out;
}

bool
ForceRestoreLand::fill_ground_heat_flux (int lev, MultiFab& dst, int dst_comp,
                                         const MultiFab* footprint,
                                         const iMultiFab* land_mask) const
{
    if (!defined(lev)) { return false; }
    // With the prognostic update, its term is not known before the level's first step (the
    // initial plotfile, a restart, a regrid): not checkpointed, so the caller writes -999.
    if (seb_prognostic_active() && m_restore_formed[lev] == 0) { return false; }
    // As the other 2D outputs (plotfile2d::fill_component_from_klevel): the destination
    // defines the layout and is on the level's 2D grids.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        dst.boxArray() == m_grdflx_sfc[lev]->boxArray() &&
        dst.DistributionMap() == m_grdflx_sfc[lev]->DistributionMap(),
        "ForceRestoreLand::fill_ground_heat_flux: the destination is not on the level's 2D grids");
    seb_assert_land_mask_layout(land_mask, dst, "ForceRestoreLand::fill_ground_heat_flux");
    assert_footprint_layout(footprint, dst, "ForceRestoreLand::fill_ground_heat_flux");
    const bool skip_footprints = (footprint != nullptr);
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> out = dst.array(mfi);
        const Array4<const Real> g = m_grdflx_sfc[lev]->const_array(mfi);
        const Array4<const Real> r = m_restore_flux[lev]->const_array(mfi);
        const auto foot_arr = skip_footprints ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView lmask = seb_land_mask_view(land_mask, mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            // A column the balance does not update (a building footprint or water, when
            // given) takes the missing value, as the other per-column outputs do.
            if ((skip_footprints && foot_arr(i, j, 0) > Real(0.5)) || lmask.water(i, j)) {
                out(i, j, k, dst_comp) = Real(-999.0);
                return;
            }
            out(i, j, k, dst_comp) = g(i, j, 0) + r(i, j, 0);
        });
    }
    return true;
}

bool
ForceRestoreLand::fill_surface_heat_capacity (int lev, MultiFab& dst, int dst_comp,
                                              const MultiFab* footprint,
                                              const iMultiFab* land_mask) const
{
    if (!defined(lev) || !seb_prognostic_active()) { return false; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        dst.boxArray() == m_q_deep[lev]->boxArray() &&
        dst.DistributionMap() == m_q_deep[lev]->DistributionMap(),
        "ForceRestoreLand::fill_surface_heat_capacity: the destination is not on the level's 2D grids");
    seb_assert_land_mask_layout(land_mask, dst, "ForceRestoreLand::fill_surface_heat_capacity");
    assert_footprint_layout(footprint, dst, "ForceRestoreLand::fill_surface_heat_capacity");
    const RadChoice& rc = *m_rad;
    const bool from_soil = rc.seb_heat_capacity_from_soil_water;
    // The one soil category (RadChoice::init_params checked that seb_soil_type is set), and
    // with erf.radiation.seb_soil_type_from_file the category of each land column, where the
    // tables have it: the rule of seb_surface_moisture.
    const NoahMPSoilParams* soil = from_soil ? noahmp_soil_params(rc.seb_soil_type) : nullptr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!from_soil || (soil != nullptr && m_type_tables != nullptr),
        "ForceRestoreLand::fill_surface_heat_capacity: no soil category or no category tables");
    const Real c_fixed = rc.seb_surface_heat_capacity;
    const Real smc_max = from_soil ? soil->smc_max : Real(0.0);
    const Real quartz = from_soil ? soil->quartz : Real(0.0);
    const Real c_solid = noahmp_soil_heat_capacity;
    const Real tau = rc.seb_restore_timescale_s;
    const SEBTypeMaps maps = (from_soil && rc.seb_soil_type_from_file && m_type_maps_source)
                           ? m_type_maps_source(lev) : SEBTypeMaps{};
    const bool soil_map = (maps.soil != nullptr);
    const bool use_mask = soil_map && (maps.land_mask != nullptr);
    for (const iMultiFab* m : {maps.soil, use_mask ? maps.land_mask : nullptr}) {
        if (m && (m->boxArray() != dst.boxArray() || m->DistributionMap() != dst.DistributionMap())) {
            Abort("ForceRestoreLand::fill_surface_heat_capacity: the soil categories or the land "
                  "mask of level " + std::to_string(lev) + " are not on the grids of the surface fields");
        }
    }
    const SEBTypeTables* const tables = from_soil ? m_type_tables->data() : nullptr;
    const bool skip_footprints = (footprint != nullptr);
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> out = dst.array(mfi);
        const Array4<const Real> q_deep = m_q_deep[lev]->const_array(mfi);
        const auto soil_arr = soil_map ? maps.soil->const_array(mfi) : Array4<const int>{};
        const auto mask_arr = use_mask ? maps.land_mask->const_array(mfi) : Array4<const int>{};
        const auto foot_arr = skip_footprints ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView lmask = seb_land_mask_view(land_mask, mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            // A column the balance does not update (a building footprint or water, when
            // given) takes the missing value.
            if ((skip_footprints && foot_arr(i, j, 0) > Real(0.5)) || lmask.water(i, j)) {
                out(i, j, k, dst_comp) = Real(-999.0);
                return;
            }
            if (!from_soil) {
                out(i, j, k, dst_comp) = c_fixed;
                return;
            }
            Real c_smc_max = smc_max;
            Real c_quartz = quartz;
            if (soil_map && (!use_mask || mask_arr(i, j, k) >= 1)) {
                const SEBSoilColumnParams& sp = tables->soil_of(soil_arr(i, j, k));
                if (sp.usable) {
                    c_smc_max = sp.smc_max;
                    c_quartz = sp.quartz;
                }
            }
            out(i, j, k, dst_comp) = seb_soil_surface_heat_capacity(q_deep(i, j, k), c_smc_max,
                                                                    c_quartz, c_solid, tau);
        });
    }
    return true;
}

void
ForceRestoreLand::fill_moisture_c1_terms (int lev, MultiFab& dst) const
{
    const RadChoice& rc = *m_rad;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        rc.seb_moisture_c1_from_soil && defined(lev) &&
        dst.nComp() == SEBMoistureC1::NumComponents &&
        dst.boxArray() == m_q_sfc[lev]->boxArray() &&
        dst.DistributionMap() == m_q_sfc[lev]->DistributionMap(),
        "ForceRestoreLand::fill_moisture_c1_terms: no C1 from the soil, or the destination is "
        "not the C1 terms on the level's 2D grids");
    // The one soil category (RadChoice::init_params checked that it has a Table 2 texture),
    // and with erf.radiation.seb_soil_type_from_file the category of each land column, where
    // the tables have a usable one: the rule of seb_surface_moisture.
    const NoahMPSoilParams* soil = noahmp_soil_params(rc.seb_soil_type);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(soil != nullptr && m_type_tables != nullptr,
        "ForceRestoreLand::fill_moisture_c1_terms: no soil category or no category tables");
    const Real smc_max = soil->smc_max;
    const Real wilt = soil->smc_wilt;
    const Real bb = soil->bb;
    const Real c1_sat = seb_np89_c1_sat(rc.seb_soil_type);
    const Real d_s = rc.seb_moisture_layer_depth_m;
    const SEBTypeMaps maps = (rc.seb_soil_type_from_file && m_type_maps_source)
                           ? m_type_maps_source(lev) : SEBTypeMaps{};
    const bool soil_map = (maps.soil != nullptr);
    const bool use_mask = soil_map && (maps.land_mask != nullptr);
    for (const iMultiFab* m : {maps.soil, use_mask ? maps.land_mask : nullptr}) {
        if (m && (m->boxArray() != dst.boxArray() || m->DistributionMap() != dst.DistributionMap())) {
            Abort("ForceRestoreLand::fill_moisture_c1_terms: the soil categories or the land mask "
                  "of level " + std::to_string(lev) + " are not on the grids of the surface fields");
        }
    }
    const SEBTypeTables* const tables = m_type_tables->data();
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> out = dst.array(mfi);
        const auto soil_arr = soil_map ? maps.soil->const_array(mfi) : Array4<const int>{};
        const auto mask_arr = use_mask ? maps.land_mask->const_array(mfi) : Array4<const int>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            Real c_smc_max = smc_max, c_wilt = wilt, c_bb = bb, c_c1_sat = c1_sat;
            if (soil_map && (!use_mask || mask_arr(i, j, k) >= 1)) {
                const SEBSoilColumnParams& sp = tables->soil_of(soil_arr(i, j, k));
                if (sp.usable) {
                    // A category without a Table 2 texture has c1_sat = 0: C1 = 1.
                    c_smc_max = sp.smc_max;
                    c_wilt = sp.wilt;
                    c_bb = sp.bb;
                    c_c1_sat = sp.c1_sat;
                }
            }
            const SEBMoistureC1 c = SEBMoistureC1::of_soil(c_smc_max, c_wilt, c_bb, c_c1_sat, d_s);
            out(i, j, k, SEBMoistureC1::K) = c.k;
            out(i, j, k, SEBMoistureC1::N) = c.n;
            out(i, j, k, SEBMoistureC1::WWilt) = c.w_wilt;
            out(i, j, k, SEBMoistureC1::WSat) = c.w_sat;
        });
    }
}

bool
ForceRestoreLand::fill_moisture_c1 (int lev, MultiFab& dst, int dst_comp,
                                    const MultiFab* footprint,
                                    const iMultiFab* land_mask) const
{
    if (!defined(lev) || !seb_prognostic_active()) { return false; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        dst.boxArray() == m_q_sfc[lev]->boxArray() &&
        dst.DistributionMap() == m_q_sfc[lev]->DistributionMap(),
        "ForceRestoreLand::fill_moisture_c1: the destination is not on the level's 2D grids");
    seb_assert_land_mask_layout(land_mask, dst, "ForceRestoreLand::fill_moisture_c1");
    assert_footprint_layout(footprint, dst, "ForceRestoreLand::fill_moisture_c1");
    const bool from_soil = m_rad->seb_moisture_c1_from_soil;
    // The terms step() integrates; before the level's first step (a 2D output at the start or
    // at a restart) they are formed here on a copy.
    std::unique_ptr<MultiFab> formed_here;
    const MultiFab* terms = nullptr;
    if (from_soil && m_c1_ready[lev]) {
        terms = m_c1[lev].get();
    } else if (from_soil) {
        formed_here = std::make_unique<MultiFab>(dst.boxArray(), dst.DistributionMap(),
                                                 SEBMoistureC1::NumComponents, 0);
        fill_moisture_c1_terms(lev, *formed_here);
        terms = formed_here.get();
    }
    const bool skip_footprints = (footprint != nullptr);
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> out = dst.array(mfi);
        const Array4<const Real> q_s = m_q_sfc[lev]->const_array(mfi);
        const auto t_arr = from_soil ? terms->const_array(mfi) : Array4<const Real>{};
        const auto foot_arr = skip_footprints ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView lmask = seb_land_mask_view(land_mask, mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if ((skip_footprints && foot_arr(i, j, 0) > Real(0.5)) || lmask.water(i, j)) {
                out(i, j, k, dst_comp) = Real(-999.0);
                return;
            }
            out(i, j, k, dst_comp) = t_arr ? SEBMoistureC1::of_field(t_arr, i, j, k).at(q_s(i, j, k))
                                           : Real(1.0);
        });
    }
    return true;
}

bool
ForceRestoreLand::fill_ground_evaporation_share (int lev, MultiFab& dst, int dst_comp,
                                                 const MultiFab* footprint,
                                                 const iMultiFab* land_mask) const
{
    if (!defined(lev) || lev >= static_cast<int>(m_ground_share.size()) ||
        !m_ground_share[lev]) { return false; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        dst.boxArray() == m_ground_share[lev]->boxArray() &&
        dst.DistributionMap() == m_ground_share[lev]->DistributionMap(),
        "ForceRestoreLand::fill_ground_evaporation_share: the destination is not on the level's "
        "2D grids");
    seb_assert_land_mask_layout(land_mask, dst, "ForceRestoreLand::fill_ground_evaporation_share");
    assert_footprint_layout(footprint, dst, "ForceRestoreLand::fill_ground_evaporation_share");
    const MultiFab& share = *m_ground_share[lev];
    // Before the level's first step the surface layer has not formed the share (it is not
    // part of the checkpoint): every column holds -999.
    const bool formed = m_share_formed[lev] != 0;
    const bool skip_footprints = (footprint != nullptr);
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> out = dst.array(mfi);
        const auto s = share.const_array(mfi);
        const auto foot_arr = skip_footprints ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView lmask = seb_land_mask_view(land_mask, mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const bool skip = (skip_footprints && foot_arr(i, j, 0) > Real(0.5)) || lmask.water(i, j);
            out(i, j, k, dst_comp) = (skip || !formed) ? Real(-999.0) : s(i, j, k);
        });
    }
    return true;
}

MultiFab*
ForceRestoreLand::seb_ground_evaporation_share (int lev) noexcept
{
    return (lev >= 0 && lev < static_cast<int>(m_ground_share.size()))
           ? m_ground_share[lev].get() : nullptr;
}

void
ForceRestoreLand::note_columns_without_c1 (int lev, const iMultiFab* land_mask) const
{
    // With the soil map, how many land columns of the level have a category without a
    // texture in Noilhan and Planton's Table 2, and so keep C1 = 1 (fill_moisture_c1).
    const RadChoice& rc = *m_rad;
    if (!rc.seb_soil_type_from_file || !m_type_maps_source || !m_type_tables) { return; }
    const SEBTypeMaps maps = m_type_maps_source(lev);
    if (maps.soil == nullptr) { return; }
    // The rule of fill_moisture_c1_terms: the map applies on the land of its own mask, or on
    // every column without one; the step's land mask then leaves out the water columns.
    const iMultiFab* mask = (maps.land_mask != nullptr) ? maps.land_mask : land_mask;
    if (mask && (mask->boxArray() != maps.soil->boxArray() ||
                 mask->DistributionMap() != maps.soil->DistributionMap())) { mask = nullptr; }
    const SEBTypeTables* const tables = m_type_tables->data();
    ReduceOps<ReduceOpSum> op;
    ReduceData<Long> data(op);
    for (MFIter mfi(*maps.soil); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        const auto soil = maps.soil->const_array(mfi);
        const auto m = mask ? mask->const_array(mfi) : Array4<const int>{};
        op.eval(bx, data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Long> {
            if (m && m(i, j, k) < 1) { return {Long(0)}; }
            const SEBSoilColumnParams& sp = tables->soil_of(soil(i, j, k));
            return {(sp.usable && !(sp.c1_sat > Real(0.0))) ? Long(1) : Long(0)};
        });
    }
    Long n = amrex::get<0>(data.value(op));
    ParallelDescriptor::ReduceLongSum(n);
    if (n > 0 && ParallelDescriptor::IOProcessor()) {
        Print() << "NOTE: erf.radiation.seb_moisture_c1_from_soil: " << n << " land columns of "
                << "level " << lev << " have a soil category without a texture in Noilhan and "
                << "Planton (1989), Table 2 (5, 13, 15-19) and keep C1 = 1.\n";
    }
}

void
ForceRestoreLand::set_model_time (int lev, double epoch_time)
{
    const RadChoice& rc = *m_rad;
    if (!rc.seb_leaf_area_index_follows_date || rc.seb_vegetation_type == 0) { return; }
    AMREX_ALWAYS_ASSERT(lev >= 0 && lev < static_cast<int>(m_lai.size()));
    const NoahMPVegetationParams* veg = noahmp_vegetation_params(rc.seb_vegetation_type);
    AMREX_ALWAYS_ASSERT(veg != nullptr);
    // The date as start_datetime reads it, so at the start time the value is the start-date
    // value of RadChoice::init_params, bit for bit.
    std::string date;
    if (!noahmp_leaf_area_index_at(*veg, epoch_time, rc.rad_cons_lat < 0.0, m_lai[lev], date)) {
        Abort("erf.radiation.seb_leaf_area_index_follows_date: the model date " + date +
              " of level " + std::to_string(lev) + " cannot be read");
    }
    if (rc.seb_soil_under_canopy &&
        !noahmp_stem_area_index_at(*veg, epoch_time, rc.rad_cons_lat < 0.0, m_sai[lev], date)) {
        Abort("erf.radiation.seb_soil_under_canopy: the model date " + date +
              " of level " + std::to_string(lev) +
              " cannot be read for the stem area index");
    }
    m_lai_time[lev] = epoch_time;
}

Real
ForceRestoreLand::leaf_area_index (int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(m_lai.size()) || std::isnan(m_lai[lev])) {
        return m_rad->seb_leaf_area_index;
    }
    return m_lai[lev];
}

Real
ForceRestoreLand::stem_area_index (int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(m_sai.size()) || std::isnan(m_sai[lev])) {
        return m_rad->seb_stem_area_index;
    }
    return m_sai[lev];
}

bool
ForceRestoreLand::fill_leaf_area_index (int lev, MultiFab& dst, int dst_comp,
                                        const MultiFab* footprint,
                                        const iMultiFab* land_mask) const
{
    const RadChoice& rc = *m_rad;
    if (!defined(lev) || rc.seb_vegetation_type == 0) { return false; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        dst.boxArray() == m_q_sfc[lev]->boxArray() &&
        dst.DistributionMap() == m_q_sfc[lev]->DistributionMap(),
        "ForceRestoreLand::fill_leaf_area_index: the destination is not on the level's 2D grids");
    seb_assert_land_mask_layout(land_mask, dst, "ForceRestoreLand::fill_leaf_area_index");
    assert_footprint_layout(footprint, dst, "ForceRestoreLand::fill_leaf_area_index");
    // The rule of seb_surface_moisture: the one category is vegetated (RadChoice checked it,
    // and it needs a soil type to be used); with the land-use map a land column of a
    // category without vegetation has none.
    const bool vegetated = (rc.seb_soil_type != 0);
    const SEBTypeMaps maps = (rc.seb_vegetation_type_from_file && m_type_maps_source)
                           ? m_type_maps_source(lev) : SEBTypeMaps{};
    const bool veg_map = (maps.vegetation != nullptr) && vegetated;
    const bool use_mask = veg_map && (maps.land_mask != nullptr);
    for (const iMultiFab* m : {veg_map ? maps.vegetation : nullptr, use_mask ? maps.land_mask : nullptr}) {
        if (m && (m->boxArray() != dst.boxArray() || m->DistributionMap() != dst.DistributionMap())) {
            Abort("ForceRestoreLand::fill_leaf_area_index: the land-use categories or the land "
                  "mask of level " + std::to_string(lev) + " are not on the grids of the surface fields");
        }
    }
    if (veg_map && !m_type_tables) { m_type_tables = std::make_unique<SEBTypeTablesOnDevice>(); }
    const SEBTypeTables* const tables = veg_map ? m_type_tables->data() : nullptr;
    const Real lai = leaf_area_index(lev);
    const bool skip_footprints = (footprint != nullptr);
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> out = dst.array(mfi);
        const auto veg_arr = veg_map ? maps.vegetation->const_array(mfi) : Array4<const int>{};
        const auto mask_arr = use_mask ? maps.land_mask->const_array(mfi) : Array4<const int>{};
        const auto foot_arr = skip_footprints ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView lmask = seb_land_mask_view(land_mask, mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if ((skip_footprints && foot_arr(i, j, 0) > Real(0.5)) || lmask.water(i, j)) {
                out(i, j, k, dst_comp) = Real(-999.0);
                return;
            }
            bool c_vegetated = vegetated;
            if (veg_map && (!use_mask || mask_arr(i, j, k) >= 1)) {
                const SEBVegetationColumnParams& vp = tables->veg_of(veg_arr(i, j, k));
                if (vp.valid) { c_vegetated = (vp.vegetated != 0); }
            }
            out(i, j, k, dst_comp) = c_vegetated ? lai : Real(0.0);
        });
    }
    return true;
}

ForceRestoreLand::StepStats
ForceRestoreLand::step (int lev, int nstep, Real dt_step,
                        bool has_external_surface_temperature,
                        const MultiFab* footprint,
                        const iMultiFab* land_mask)
{
    StepStats stats;
    if (!seb_prognostic_active()) { return stats; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(defined(lev),
        "ForceRestoreLand::step called on a level define_level has not built");
    seb_assert_land_mask_layout(land_mask, *m_t_sfc[lev], "ForceRestoreLand::step");
    assert_footprint_layout(footprint, *m_t_sfc[lev], "ForceRestoreLand::step");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt_step > 0.0 && std::isfinite(dt_step),
        "ForceRestoreLand: the force-restore update needs a positive, finite dt_step");
    const RadChoice& rad_choice = *m_rad;
    // Every path below sets m_restore_flux (zero where a land-surface model owns T_s).
    m_restore_formed[lev] = 1;

    // Once, at the coarsest level (the longest step): new snow lowers the heat capacity of
    // the surface, and with it the largest step the explicit balance takes without
    // oscillating. An estimate, so a warning.
    if (lev == 0 && !m_snow_step_warned && rad_choice.seb_snow_enable &&
        rad_choice.seb_snow_ageing_enable) {
        m_snow_step_warned = true;
        const ForceRestoreSnowParams step_prm = ForceRestoreSnow::params(rad_choice);
        const amrex::Real dt_limit = force_restore_snow_step_limit(step_prm);
        if (dt_step > dt_limit) {
            amrex::Print() << "WARNING: erf.radiation.seb_snow_ageing_enable: the level-0 step of "
                           << dt_step << " s is above " << dt_limit << " s, the step above which "
                           << "the explicit surface balance can oscillate under new snow (heat "
                           << "capacity of the surface with "
                           << rad_choice.seb_snow_thermal_swe_kg_m2 << " kg/m^2 of snow of density "
                           << rad_choice.seb_snow_density_min_kg_m3 << " kg/m^3, and a change of "
                           << "the surface heating of " << force_restore_snow_step_lambda(step_prm)
                           << " W/m^2/K" << (step_prm.direct_sublimation
                                  ? ", the snow's own vapor flux of erf.radiation.seb_snow_direct_sublimation included"
                                  : "")
                           << "). Check seb_t_sfc for a step-to-step oscillation, or use "
                           << "a shorter step.\n";
        }
    }

    if (has_external_surface_temperature) {
        // The hydrology acts on the balance's own state, which an external provider
        // leaves unused: stop rather than silently drop the rain.
        if (rad_choice.seb_hydrology_enabled()) {
            amrex::Abort("erf.radiation.seb_precipitation_source and "
                         "seb_deep_prognostic_enable act on the two-stream force-restore "
                         "state, but a land-surface model supplies the surface temperature "
                         "here; turn them off with a land-surface model");
        }
        // An external provider owns the boundary; leave the unused
        // state untouched and do not report it as active. Nothing restores T_s here.
        m_restore_flux[lev]->setVal(Real(0.0));
        return stats;
    }

    // With the snow in the heat capacity of the surface and the soil ice, the heat capacity
    // the balance uses in each column, for the latent heat of the surface ice (Boone et al.
    // 2000, Eq. 1; ERF_ForceRestoreSoilIce.H). Formed here, from the snow at the start of
    // the step, because the snow step below changes the snow. One flag says whether the
    // snow is in the heat capacity: the balance below forms its C from it, and the field
    // exists exactly when it is set and the soil ice runs (checked before the soil ice step).
    const bool snow_in_heat = rad_choice.seb_snow_enable && m_snow.defined(lev) &&
                              rad_choice.seb_snow_ageing_enable && m_snow.age(lev) != nullptr;
    std::unique_ptr<MultiFab> c_surface;
    if (snow_in_heat && rad_choice.seb_soil_freezing_enable && m_soil_ice.defined(lev)) {
        c_surface = std::make_unique<MultiFab>(m_t_sfc[lev]->boxArray(),
                                               m_t_sfc[lev]->DistributionMap(), 1, 0);
        c_surface->setVal(rad_choice.seb_surface_heat_capacity);
    }
    // The snow water at the start of the step, for the snow-free fraction 1 - p_ng of the
    // soil ice (Boone et al. 2000, Eq. 8; erf-model/ERF#5636). The snow step below changes
    // the snow; the soil ice takes p_ng from the same snow as the balance's heat capacity
    // and albedo, so a pack that melts out or a fall of new snow in the step acts from
    // the next step on.
    // Whether the snow layer and the soil ice run in this step (both below, after the balance).
    const bool snow_on = rad_choice.seb_snow_enable && m_snow.defined(lev);
    const bool ice_on = rad_choice.seb_soil_freezing_enable && m_soil_ice.defined(lev);
    std::unique_ptr<MultiFab> swe_start;
    if (snow_on && ice_on) {
        const MultiFab& swe = *m_snow.swe(lev);
        swe_start = std::make_unique<MultiFab>(swe.boxArray(), swe.DistributionMap(), 1, 0);
        MultiFab::Copy(*swe_start, swe, 0, 0, 1, 0);
    }

    // With erf.radiation.seb_heat_capacity_from_soil_water, the heat capacity of
    // each column from its soil and its deep water at the start of the step (the hydrology
    // below changes q_deep); the one value of the inputs otherwise.
    const MultiFab* c_from_soil = nullptr;
    if (rad_choice.seb_heat_capacity_from_soil_water) {
        AMREX_ALWAYS_ASSERT(m_c_from_soil[lev] != nullptr);
        const bool filled = fill_surface_heat_capacity(lev, *m_c_from_soil[lev], 0);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(filled,
            "ForceRestoreLand::step: the surface heat capacity of the level was not formed");
        c_from_soil = m_c_from_soil[lev].get();
    }

    // With erf.radiation.seb_moisture_c1_from_soil, the C1 term of each column from its soil
    // (SEBMoistureC1), integrated over the step for the soil's evaporation below and the
    // water the hydrology adds after it; C1 = 1 otherwise.
    const MultiFab* c1_field = nullptr;
    const MultiFab* share_field = nullptr;
    if (m_ground_share[lev]) { m_share_formed[lev] = 1; }
    if (rad_choice.seb_moisture_c1_from_soil) {
        AMREX_ALWAYS_ASSERT(m_c1[lev] != nullptr);
        if (!m_c1_ready[lev]) {
            fill_moisture_c1_terms(lev, *m_c1[lev]);
            m_c1_ready[lev] = 1;
        }
        c1_field = m_c1[lev].get();
        share_field = m_ground_share[lev].get();
        if (!m_c1_noted[lev]) {
            m_c1_noted[lev] = 1;
            note_columns_without_c1(lev, land_mask);
        }
    }

    // The water on the leaves (ERF_ForceRestoreCanopyWater.H), before the balance: it takes
    // the step's rain and the leaves' share of the latent heat, and says what reaches the
    // soil and what vapor the leaves gave, which the soil water below does not lose.
    const MultiFab* leaves_water = nullptr;
    if (rad_choice.seb_canopy_interception && m_canopy_water.defined(lev)) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_moisture[lev] != nullptr,
            "ForceRestoreLand::step: the canopy water needs the field of seb_surface_moisture");
        const ForceRestoreCanopyWater::StepSums cs = m_canopy_water.step(
            lev, *m_lh_sfc[lev], *m_moisture[lev], erf_surface_moisture::VegetationFraction,
            leaf_area_index(lev), footprint, dt_step,
            ForceRestoreCanopyWater::params(rad_choice), m_precip.rain(lev, dt_step), land_mask,
            rad_choice.verbosity >= 2);
        if (cs.bad_columns > 0) {
            amrex::Abort("ForceRestoreLand: non-finite or negative canopy water at the "
                         "force-restore canopy water step at level " + std::to_string(lev) +
                         ", step " + std::to_string(nstep));
        }
        if (rad_choice.verbosity >= 2 && cs.columns > 0) {
            const amrex::Real inv_n = amrex::Real(1.0) / static_cast<amrex::Real>(cs.columns);
            amrex::Print() << "Force-restore canopy water at level " << lev << ", step " << nstep
                           << " (column means, kg/m^2 this step): intercepted = " << cs.intercepted * inv_n
                           << ", dew = " << cs.dew * inv_n
                           << ", evaporated = " << cs.evaporated * inv_n
                           << ", drip = " << cs.drip * inv_n
                           << ", asked of dry leaves = " << cs.shortfall * inv_n
                           << ", canopy water = " << cs.water * inv_n
                           << "; max column budget residual = " << cs.max_residual
                           << " kg/m^2\n";
        }
        leaves_water = m_canopy_water.soil_water(lev);
    }

    // GPU-safe update for prognostic T_s and q_s with reductions
    ReduceOps<ReduceOpSum, ReduceOpMax, ReduceOpSum, ReduceOpMax, ReduceOpSum> prog_reduce_ops;
    ReduceData<amrex::Real, amrex::Real, amrex::Real, amrex::Real, amrex::Long> prog_reduce_data(prog_reduce_ops);
    using ProgReduceTuple = typename decltype(prog_reduce_data)::Type;

    // The force-restore update is applied in place, so each column must be visited
    // once: the tiles partition the valid boxes (never grown ones), and the kernel
    // reads no neighbor column. The boxes are the state's, flattened.
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_t_sfc[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto& lo = bx.loVect();
        const auto& hi = bx.hiVect();
        Box xy_box(IntVect(lo[0], lo[1], 0), IntVect(hi[0], hi[1], 0));

        // Get SEB field arrays (read-only)
        Array4<const amrex::Real> sw_flux_arr = m_sw_flux_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> lw_flux_arr = m_lw_flux_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> hfx_arr = m_hfx_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> lh_arr = m_lh_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> grdflx_arr = m_grdflx_sfc[lev]->const_array(mfi);
        Array4<const amrex::Real> t_deep_arr = m_t_deep[lev]->const_array(mfi);
        Array4<const amrex::Real> q_deep_arr = m_q_deep[lev]->const_array(mfi);
        Array4<const amrex::Real> c_soil_arr;
        if (c_from_soil) { c_soil_arr = c_from_soil->const_array(mfi); }
        Array4<const amrex::Real> c1_arr;
        if (c1_field) { c1_arr = c1_field->const_array(mfi); }
        Array4<const amrex::Real> share_arr;
        if (share_field) { share_arr = share_field->const_array(mfi); }
        Array4<const amrex::Real> leaves_arr;
        if (leaves_water) { leaves_arr = leaves_water->const_array(mfi); }

        // Get SEB state arrays (read-write for prognostic update)
        Array4<amrex::Real> t_s_arr = m_t_sfc[lev]->array(mfi);
        Array4<amrex::Real> q_s_arr = m_q_sfc[lev]->array(mfi);
        // The heat this update conducts into the deep soil, for the seb_ground_heat_flux
        // output: zero where the update does not run.
        Array4<amrex::Real> restore_arr = m_restore_flux[lev]->array(mfi);
        // A building's footprint keeps its state (see TwoStreamRadiation::set_building_cover).
        const bool hold_footprints = (footprint != nullptr);
        Array4<const amrex::Real> foot_arr;
        if (hold_footprints) { foot_arr = footprint->const_array(mfi); }
        // Under snow the upper bound of T_s waits for the snow step below: the
        // heat above it melts snow first (ERF_ForceRestoreSnow.H).
        const bool melt_first = rad_choice.seb_snow_enable && m_snow.defined(lev);
        Array4<const amrex::Real> swe_arr;
        if (melt_first) { swe_arr = m_snow.swe(lev)->const_array(mfi); }
        // With erf.radiation.seb_snow_ageing_enable the snow is part of the heat capacity
        // of the surface (Douville et al. 1995, Eq. 16; ERF_ForceRestoreSnow.H), with the
        // snow water equivalent, the density and the vegetation fraction of each column.
        const bool snow_heat = snow_in_heat;
        Array4<const amrex::Real> age_arr;
        if (snow_heat) { age_arr = m_snow.age(lev)->const_array(mfi); }
        const bool snow_veg = snow_heat && rad_choice.seb_vegetation_type != 0 &&
                              m_moisture[lev] != nullptr;
        Array4<const amrex::Real> veg_arr;
        if (snow_veg) {
            AMREX_ALWAYS_ASSERT(m_moisture[lev]->boxArray() == m_snow.age(lev)->boxArray() &&
                                m_moisture[lev]->DistributionMap() == m_snow.age(lev)->DistributionMap());
            veg_arr = m_moisture[lev]->const_array(mfi);
        }
        const ForceRestoreSnowParams snow_prm = ForceRestoreSnow::params(rad_choice);
        // Set only with snow_in_heat (above), so the balance fills every open column of it.
        const bool keep_c = c_surface != nullptr;
        Array4<amrex::Real> c_arr;
        if (keep_c) { c_arr = c_surface->array(mfi); }
        // So does a water column (land mask 0): the update is a soil's.
        const SEBLandMaskView lmask = seb_land_mask_view(land_mask, mfi);

        prog_reduce_ops.eval(xy_box, prog_reduce_data,
                [=,  C_soil=rad_choice.seb_surface_heat_capacity,
                tau=rad_choice.seb_restore_timescale_s,
                d_s=rad_choice.seb_moisture_layer_depth_m,
                tau_q=rad_choice.seb_moisture_restore_timescale_s,
                t_min=rad_choice.seb_prognostic_t_min_k,
                t_max=rad_choice.seb_prognostic_t_max_k,
                q_min=rad_choice.seb_prognostic_q_min,
                q_max=rad_choice.seb_prognostic_q_max]
                AMREX_GPU_DEVICE (int i, int j, int /*k_unused*/) -> ProgReduceTuple {
                if ((hold_footprints && foot_arr(i, j, 0) > amrex::Real(0.5)) ||
                    lmask.water(i, j)) {
                    restore_arr(i, j, 0) = amrex::Real(0.0);
                    constexpr amrex::Real lowest = std::numeric_limits<amrex::Real>::lowest();
                    return {amrex::Real(0.0), lowest, amrex::Real(0.0), lowest, amrex::Long(0)};
                }
                amrex::Real t_s_old = t_s_arr(i, j, 0);
                amrex::Real q_s_old = q_s_arr(i, j, 0);

                // Read forcing data
                amrex::Real sw_net = sw_flux_arr(i, j, 0);
                amrex::Real lw_net = lw_flux_arr(i, j, 0);
                amrex::Real hfx = hfx_arr(i, j, 0);
                amrex::Real lh = lh_arr(i, j, 0);
                amrex::Real grdflx = grdflx_arr(i, j, 0);
                amrex::Real t_deep_val = t_deep_arr(i, j, 0);
                amrex::Real q_deep_val = q_deep_arr(i, j, 0);

                // The heat capacity of the surface: the input, or the column's from its
                // soil and deep water, or with the snow layer the snow's.
                amrex::Real C_s = c_soil_arr ? c_soil_arr(i, j, 0) : C_soil;
                if (snow_heat) {
                    const amrex::Real w_n = swe_arr(i, j, 0);
                    const amrex::Real rho_n = age_arr(i, j, 0, ForceRestoreSnow::Density);
                    // With erf.radiation.seb_snow_canopy_masking the apparent fraction of
                    // DRM95 Eq. 21, as the snow step forms it from the same state.
                    const amrex::Real veg = snow_veg
                        ? force_restore_snow_vegetation(
                              veg_arr(i, j, 0, erf_surface_moisture::VegetationFraction), w_n, rho_n,
                              veg_arr(i, j, 0, erf_surface_moisture::VegetationRoughness), snow_prm)
                        : amrex::Real(0.0);
                    C_s = force_restore_snow_surface_heat_capacity(w_n, rho_n, veg, snow_prm);
                    if (keep_c) { c_arr(i, j, 0) = C_s; }
                }

                // Compute SEB residual
                amrex::Real seb_res = diagnose_seb_residual(sw_net, lw_net, hfx, lh, grdflx);

                // Compute tendencies
                amrex::Real dT_s_dt = prognostic_dTs_dt(seb_res, t_s_old, t_deep_val,
                                                         C_s, tau);
                // The vapor the leaves gave did not come from the soil water, and the dew
                // they took did not enter it (NP89 Eq. 23): the soil water loses E - E_r.
                const amrex::Real lh_soil = leaves_arr
                    ? lh - L_v * leaves_arr(i, j, 0, ForceRestoreCanopyWater::FromLeaves) / dt_step
                    : lh;
                const SEBMoistureTendency dq_soil = prognostic_dqs_parts(lh_soil, q_s_old, q_deep_val,
                                                                         d_s, tau_q);
                amrex::Real dq_s_dt = dq_soil.evaporation - dq_soil.restore;
                // A diagnostic of the restoring term above; the update does not read it.
                restore_arr(i, j, 0) = force_restore_ground_heat_flux(t_s_old, t_deep_val,
                                                                      C_s, tau);

                // Explicit Euler update over the step size
                amrex::Real t_s_new = t_s_old + dt_step * dT_s_dt;
                amrex::Real q_s_new = q_s_old + dt_step * dq_s_dt;
                const SEBMoistureC1 c1 = c1_arr ? SEBMoistureC1::of_field(c1_arr, i, j, 0)
                                                : SEBMoistureC1{};
                // C1 takes the soil's share of the whole flux E, so it needs the tendency of
                // E itself: the one above without the leaves, formed again only with them.
                const SEBMoistureTendency dq_parts = (leaves_arr && c1.active())
                    ? prognostic_dqs_parts(lh, q_s_old, q_deep_val, d_s, tau_q) : dq_soil;
                // A column without a Table 2 texture (C1 = 1) keeps the update above bit for
                // bit, and so does one whose inputs prognostic_dqs_parts takes as no tendency
                // (a non-finite flux or state).
                if (c1.active() && dq_parts.valid) {
                    // NP89 Eq. (11): the surface layer gains the rain (the hydrology, after this
                    // update) and loses the soil's evaporation E_g, both through C1, which is
                    // integrated over the step; E_g is the surface layer's share of the latent
                    // heat (1 without a canopy). The transpiration does not enter Eq. (11): the
                    // paper takes it from the column, Eq. (12) (with
                    // erf.radiation.seb_deep_prognostic_enable, the hydrology's q_deep).
                    amrex::Real share = share_arr ? share_arr(i, j, 0) : amrex::Real(1.0);
                    if (!amrex::Math::isfinite(share)) { share = amrex::Real(1.0); }
                    q_s_new = c1.advance(q_s_old, share * dq_parts.evaporation * dt_step)
                            - dt_step * dq_parts.restore;
                }

                // Clamp to valid ranges
                const bool under_snow = melt_first && swe_arr(i, j, 0) > amrex::Real(0.0);
                t_s_new = amrex::max(t_min, under_snow ? t_s_new : amrex::min(t_max, t_s_new));
                q_s_new = amrex::max(q_min, amrex::min(q_max, q_s_new));

                // Write back updated values (this modifies the device array)
                t_s_arr(i, j, 0) = t_s_new;
                q_s_arr(i, j, 0) = q_s_new;

                // Return for reduction: sum T_s, max T_s, sum q_s, max q_s, one column
                return {t_s_new, std::abs(t_s_new), q_s_new, std::abs(q_s_new), amrex::Long(1)};
            });
    }

    // Copy results from device to host: the diagnostics for T_s and q_s
    auto prog_reduce_tuple = prog_reduce_data.value(prog_reduce_ops);
    amrex::Real t_s_sum = amrex::get<0>(prog_reduce_tuple);
    amrex::Real t_s_max_val = amrex::get<1>(prog_reduce_tuple);
    amrex::Real q_s_sum = amrex::get<2>(prog_reduce_tuple);
    amrex::Real q_s_max_val = amrex::get<3>(prog_reduce_tuple);
    amrex::Long n_prog_columns = amrex::get<4>(prog_reduce_tuple);

    // The force-restore kernels return a zero tendency on any
    // non-finite input, so a NaN here means the state itself was
    // corrupted (a bad restart file, or an overwrite elsewhere).
    if (m_t_sfc[lev]->contains_nan(0, 1, 0) || m_q_sfc[lev]->contains_nan(0, 1, 0)) {
        amrex::Abort("ForceRestoreLand: non-finite surface temperature or moisture "
                     "after the force-restore update at level " + std::to_string(lev) +
                     ", step " + std::to_string(nstep));
    }

    // The force-restore hydrology (ERF_ForceRestoreHydrology.H): rain, runoff,
    // the deep reservoir, drainage and the deep temperature, after the balance
    // and on the same columns. A second pass so that with it off the balance's
    // kernel and its answers are unchanged.
    // The snow layer (ERF_ForceRestoreSnow.H), between the balance and the
    // hydrology: it takes the frozen precipitation, lowers T_s where snow melts
    // and leaves the melt water for the hydrology step below.
    if (snow_on) {
        amrex::Real t_s_sum_snow = 0.0;
        amrex::Real t_s_max_snow = -std::numeric_limits<amrex::Real>::max();
        const ForceRestoreSnow::StepSums ss = m_snow.step(
            lev, *m_t_sfc[lev], *m_lh_sfc[lev],
            footprint, dt_step,
            ForceRestoreSnow::params(rad_choice), m_precip.frozen(lev, dt_step),
            t_s_sum_snow, t_s_max_snow, land_mask,
            (rad_choice.seb_vegetation_type != 0 && m_moisture[lev] != nullptr)
                ? m_moisture[lev].get() : nullptr,
            erf_surface_moisture::VegetationFraction,
            // With erf.radiation.seb_snow_canopy_masking: DRM95 Eqs. 20 and 23. T_p of Eq. 23
            // is the deep temperature at the start of the step only because this snow step
            // runs before m_hydro.step below, which relaxes m_t_deep toward T_s; keep the order.
            erf_surface_moisture::VegetationRoughness, m_t_deep[lev].get());
        // The melt changed T_s: the step's T_s statistics are those after it.
        t_s_sum = t_s_sum_snow;
        t_s_max_val = t_s_max_snow;
        // Counted in the step's own reduction.
        if (ss.bad_columns > 0) {
            amrex::Abort("ForceRestoreLand: non-finite surface temperature, or "
                         "non-finite or negative snow water equivalent, after the force-restore snow step at level " +
                         std::to_string(lev) + ", step " + std::to_string(nstep) +
                         (rad_choice.seb_snow_ageing_enable
                          ? "; or, with erf.radiation.seb_snow_ageing_enable, a snow density outside "
                            "[seb_snow_density_min_kg_m3, seb_snow_density_max_kg_m3], a snow albedo "
                            "outside [seb_snow_albedo_min, seb_snow_albedo_max] (a restart with other "
                            "bounds than the checkpoint was written with), or a non-finite one"
                          : ""));
        }
        if (rad_choice.verbosity >= 2 && ss.columns > 0) {
            const amrex::Real inv_n = amrex::Real(1.0) / static_cast<amrex::Real>(ss.columns);
            amrex::Print() << "Force-restore snow at level " << lev << ", step " << nstep
                           << " (column means, kg/m^2): snowfall = " << ss.snowfall * inv_n
                           << ", sublimation = " << ss.sublimation * inv_n
                           << ", melt = " << ss.melt * inv_n
                           << ", snow water equivalent = " << ss.swe * inv_n
                           << "; max column budget residual = " << ss.max_residual
                           << " kg/m^2\n";
        }
    }

    // The soil ice (ERF_ForceRestoreSoilIce.H), after the snow and before the hydrology:
    // water freezes or ice melts at the temperatures the balance and the snow left, the
    // latent heat changes T_s and T_deep, and the hydrology below sees the pore space the
    // ice leaves.
    if (ice_on) {
        // The surface ice takes the balance's heat capacity: with the snow in it there must
        // be a field of it, and without, none (the soil ice then uses C_s, as the balance).
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE((c_surface != nullptr) == snow_in_heat,
            "ForceRestoreLand: the heat capacity of the surface for the soil ice does not "
            "match the balance's (snow in the heat capacity or not)");
        amrex::Real t_s_sum_ice = 0.0;
        amrex::Real t_s_max_ice = -std::numeric_limits<amrex::Real>::max();
        amrex::Real q_s_sum_ice = 0.0;
        amrex::Real q_s_max_ice = -std::numeric_limits<amrex::Real>::max();
        // The vegetation fraction of each column, as the surface layer last formed it
        // (seb_surface_moisture); bare ground without it.
        const bool vegetated = rad_choice.seb_vegetation_type != 0 && m_moisture[lev] != nullptr;
        // The level's leaf area index (with erf.radiation.seb_leaf_area_index_follows_date
        // that of the model date) in the canopy factor.
        ForceRestoreSoilIceParams ice_prm = ForceRestoreSoilIce::params(rad_choice);
        if (rad_choice.seb_vegetation_type != 0) { ice_prm.lai = leaf_area_index(lev); }
        const ForceRestoreSoilIce::StepSums is = m_soil_ice.step(
            lev, *m_t_sfc[lev], *m_t_deep[lev], *m_q_sfc[lev], *m_q_deep[lev],
            swe_start.get(),
            vegetated ? m_moisture[lev].get() : nullptr, erf_surface_moisture::VegetationFraction,
            footprint, c_surface.get(), dt_step, ice_prm,
            t_s_sum_ice, t_s_max_ice, q_s_sum_ice, q_s_max_ice, land_mask);
        // The latent heat changed T_s and the phase change q_s: the step's T_s and q_s
        // statistics are those after it (and before the hydrology, as without the ice).
        t_s_sum = t_s_sum_ice;
        t_s_max_val = t_s_max_ice;
        q_s_sum = q_s_sum_ice;
        q_s_max_val = q_s_max_ice;
        if (is.bad_columns > 0) {
            amrex::Abort("ForceRestoreLand: non-finite temperature or soil water, or "
                         "non-finite or negative soil ice, at the force-restore soil ice step at level " +
                         std::to_string(lev) + ", step " + std::to_string(nstep));
        }
        if (rad_choice.verbosity >= 2 && is.columns > 0) {
            const amrex::Real inv_n = amrex::Real(1.0) / static_cast<amrex::Real>(is.columns);
            amrex::Print() << "Force-restore soil ice at level " << lev << ", step " << nstep
                           << " (column means, kg/m^2): surface freeze = " << is.sfc_freeze * inv_n
                           << ", surface melt = " << is.sfc_melt * inv_n
                           << ", deep freeze = " << is.deep_freeze * inv_n
                           << ", deep melt = " << is.deep_melt * inv_n
                           << ", surface ice = " << is.sfc_ice * inv_n
                           << ", deep ice = " << is.deep_ice * inv_n
                           << "; max layer water budget residual = " << is.max_water_residual
                           << " kg/m^2, heat = " << is.max_heat_residual << " J/m^2\n";
        }
    }

    if (rad_choice.seb_hydrology_enabled()) {
        const ForceRestoreHydrology::StepSums hs = m_hydro.step(
            lev, *m_t_sfc[lev], *m_q_sfc[lev], *m_q_deep[lev], *m_t_deep[lev],
            *m_lh_sfc[lev], footprint,
            dt_step, ForceRestoreHydrology::params(rad_choice),
            m_precip.rain(lev, dt_step),
            snow_on ? m_snow.soil_water(lev) : nullptr,
            land_mask, ice_on ? m_soil_ice.ice(lev) : nullptr, c1_field,
            snow_on ? share_field : nullptr, leaves_water,
            snow_on && rad_choice.seb_snow_direct_sublimation);
        if (m_q_sfc[lev]->contains_nan(0, 1, 0) || m_q_deep[lev]->contains_nan(0, 1, 0) ||
            m_t_deep[lev]->contains_nan(0, 1, 0)) {
            amrex::Abort("ForceRestoreLand: non-finite soil water or deep temperature "
                         "after the force-restore hydrology at level " + std::to_string(lev) +
                         ", step " + std::to_string(nstep));
        }
        if (rad_choice.verbosity >= 2 && hs.columns > 0) {
            const amrex::Real inv_n = amrex::Real(1.0) / static_cast<amrex::Real>(hs.columns);
            amrex::Print() << "Force-restore hydrology at level " << lev << ", step " << nstep
                           << " (column means, kg/m^2 this step): rain = " << hs.rain * inv_n
                           << ", evaporation = " << hs.evaporation * inv_n
                           << ", runoff = " << hs.runoff * inv_n
                           << ", drainage = " << hs.drainage * inv_n
                           << ", deficit = " << hs.deficit * inv_n
                           << "; max column budget residual = " << hs.max_residual
                           << " kg/m^2\n";
        }
    }
    // The steps above took the precipitation rate of this step: a step that
    // follows without a new rate takes none.
    m_precip.mark_used(lev);

    {
        amrex::Real sums[2] = {t_s_sum, q_s_sum};
        ParallelDescriptor::ReduceRealSum(sums, 2);
        t_s_sum = sums[0]; q_s_sum = sums[1];
        ParallelDescriptor::ReduceRealMax(t_s_max_val);
        ParallelDescriptor::ReduceRealMax(q_s_max_val);
        ParallelDescriptor::ReduceLongSum(n_prog_columns);
    }

    // Compute mean values from sums
    if (n_prog_columns > 0) {
        stats.t_s_mean = t_s_sum / static_cast<amrex::Real>(n_prog_columns);
        stats.t_s_max = t_s_max_val;
        stats.q_s_mean = q_s_sum / static_cast<amrex::Real>(n_prog_columns);
        stats.q_s_max = q_s_max_val;
    }
    return stats;
}

const MultiFab*
ForceRestoreLand::seb_surface_moisture (int lev, const SEBTypeMaps& maps,
                                        const SEBLeafColumns& leaf_columns)
{
    if (!active() || !m_rad->seb_surface_layer_uses_moisture ||
        lev >= static_cast<int>(m_moisture.size()) || !m_moisture[lev] || !m_q_sfc[lev]) {
        return nullptr;
    }
    using namespace erf_surface_moisture;
    const Real q_wilt = m_rad->seb_soil_moisture_wilt;
    const Real q_fc = m_rad->seb_soil_moisture_fc;

    // With a soil type: the soil's parameters for the bare-soil resistance of the top
    // seb_moisture_layer_depth_m, vegetation or not. With a vegetation type as well (which
    // needs a soil type): Noah-MP's canopy parameters. RadChoice::init_params checked both
    // categories.
    const NoahMPVegetationParams* veg = (m_rad->seb_vegetation_type != 0)
                                      ? noahmp_vegetation_params(m_rad->seb_vegetation_type) : nullptr;
    const NoahMPSoilParams* soil = (m_rad->seb_soil_type != 0)
                                 ? noahmp_soil_params(m_rad->seb_soil_type) : nullptr;
    const bool has_soil = (soil != nullptr);
    const bool vegetated = (veg != nullptr && has_soil);
    const Real f_veg = vegetated ? m_rad->seb_vegetation_fraction : Real(0.0);
    const Real lai = leaf_area_index(lev);
    const Real rs_min = vegetated ? veg->rs_min : Real(0.0);
    const Real rs_max = vegetated ? veg->rs_max : Real(0.0);
    const Real rgl = vegetated ? veg->rgl : Real(0.0);
    const Real t_opt = vegetated ? veg->t_opt : Real(0.0);
    const Real hs = vegetated ? veg->hs : Real(0.0);
    const Real z0_veg = vegetated ? veg->z0 : Real(0.0);
    // The Ball-Berry form is finished by the surface layer, which has the air's humidity.
    const bool ball_berry = vegetated &&
        m_rad->seb_stomatal_resistance == SEBStomatalResistance::BallBerry;
    const Real vcmax25 = ball_berry ? veg->vcmax25 : Real(0.0);
    const Real leaf_slope = ball_berry ? veg->slope : Real(0.0);
    const Real leaf_t_min = ball_berry ? veg->t_min : Real(0.0);
    // The soil under the canopy (erf.radiation.seb_soil_under_canopy).
    const bool under_canopy = vegetated && m_rad->seb_soil_under_canopy;
    const Real canopy_height = under_canopy ? veg->height : Real(0.0);
    const Real wind_absorption = under_canopy ? veg->wind_absorption : Real(0.0);
    const Real vegetation_area = under_canopy ? lai + stem_area_index(lev) : Real(0.0);
    const Real z0_soil = noahmp_soil_roughness;
    const Real smc_max = has_soil ? soil->smc_max : Real(0.0);
    const Real bb = has_soil ? soil->bb : Real(0.0);
    const Real psi_sat = has_soil ? soil->psi_sat : Real(0.0);
    const Real d1 = m_rad->seb_moisture_layer_depth_m;
    const Real resistance_exponent = noahmp_soil_resistance_exponent;

    MultiFab& out = *m_moisture[lev];

    // The categories of the file (erf.radiation.seb_soil_type_from_file and
    // seb_vegetation_type_from_file). Each needs the one category of its kind, which
    // RadChoice::init_params checked; a map without it is not used.
    const bool soil_map = (maps.soil != nullptr) && has_soil;
    const bool veg_map = (maps.vegetation != nullptr) && vegetated;
    const bool use_mask = (soil_map || veg_map) && (maps.land_mask != nullptr);
    for (const iMultiFab* m : {soil_map ? maps.soil : nullptr, veg_map ? maps.vegetation : nullptr,
                               use_mask ? maps.land_mask : nullptr}) {
        if (m && (m->boxArray() != out.boxArray() || m->DistributionMap() != out.DistributionMap())) {
            Abort("ForceRestoreLand::seb_surface_moisture: the soil or land-use categories or "
                  "the land mask of "
                  "level " + std::to_string(lev) + " are not on the grids of the surface fields");
        }
    }
    // The tables in device memory, made once; the kernel reads them through a pointer.
    if (!m_type_tables) { m_type_tables = std::make_unique<SEBTypeTablesOnDevice>(); }
    const SEBTypeTables* const tables = m_type_tables->data();

    const MultiFab& q_s = *m_q_sfc[lev];
    const MultiFab& t_s = *m_t_sfc[lev];
    // The ice of the surface layer (erf.radiation.seb_soil_freezing_enable), or nullptr. It
    // takes pore space from the liquid water: the porosity, field capacity and wilting
    // point of the column fall in proportion (Boone et al. 2000, Eqs. 16-17).
    const MultiFab* soil_ice = m_soil_ice.ice(lev);
    // The water on the leaves (erf.radiation.seb_canopy_interception), or nullptr.
    const MultiFab* leaves = vegetated ? m_canopy_water.water(lev) : nullptr;
    const Real leaf_capacity = m_rad->seb_canopy_water_capacity_kg_m2;
    // The columns the canopy water step holds no water in: the same two tests as
    // ForceRestoreCanopyWater::step, on the fields ForceRestoreLand::step is handed.
    const MultiFab* leaf_footprint = leaves ? leaf_columns.footprint : nullptr;
    const iMultiFab* leaf_mask = leaves ? leaf_columns.land_mask : nullptr;
    seb_assert_land_mask_layout(leaf_mask, out, "ForceRestoreLand::seb_surface_moisture");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        leaf_footprint == nullptr || (leaf_footprint->boxArray() == out.boxArray() &&
                                      leaf_footprint->DistributionMap() == out.DistributionMap()),
        "ForceRestoreLand::seb_surface_moisture: the footprints are not on the grids of the surface fields");
    // The leaves give at most the water they hold over the step.
    const Real leaf_dt = leaf_columns.dt;
    const bool limit_leaves = std::isfinite(leaf_dt) && leaf_dt > Real(0.0);
    // The snow's own vapor flux (erf.radiation.seb_snow_direct_sublimation): the snow water
    // equivalent and, for the snow on a canopy that masks it, the snow density, or nullptr.
    // They are those the next snow step starts from, so the surface layer and that step
    // use one cover fraction. The columns the snow step holds no snow in are the canopy
    // water's: the same two tests, on the same two fields, and the same step.
    const bool snow_direct = m_rad->seb_snow_enable && m_rad->seb_snow_direct_sublimation &&
                             m_snow.defined(lev);
    const MultiFab* snow_swe = snow_direct ? m_snow.swe(lev) : nullptr;
    const MultiFab* snow_age = snow_direct ? m_snow.age(lev) : nullptr;
    const ForceRestoreSnowParams snow_prm = ForceRestoreSnow::params(*m_rad);
    const MultiFab* snow_footprint = snow_direct ? leaf_columns.footprint : nullptr;
    const iMultiFab* snow_mask = snow_direct ? leaf_columns.land_mask : nullptr;
    seb_assert_land_mask_layout(snow_mask, out, "ForceRestoreLand::seb_surface_moisture");
    for (const MultiFab* mf : {snow_swe, snow_age, snow_footprint}) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            mf == nullptr || (mf->boxArray() == out.boxArray() &&
                              mf->DistributionMap() == out.DistributionMap()),
            "ForceRestoreLand::seb_surface_moisture: the snow or the footprints are not on the grids of the surface fields");
    }
    // The porosity of a column without a soil category (set with the deep reservoir).
    const Real porosity_input = m_rad->seb_soil_porosity;
    // The shortwave down at the surface, from the net the balance holds and the albedo.
    const MultiFab* sw_net = m_sw_flux_sfc[lev].get();
    const MultiFab* albedo = m_alb_sw[lev].get();
    // With erf.radiation.seb_albedo_sun_angle, whose two albedos do not allow that, the beam
    // and the diffuse light themselves, with what buildings and terrain changed of them
    // (TwoStreamRadiation::advance). Before the level's first sweep, after a start or a
    // regrid, there are none: define_level left the default net shortwave and the same value
    // in the two albedos, so the net over 1 - albedo is exact then.
    const MultiFab* down = m_alb_dir[lev] ? surface_downwelling(lev) : nullptr;
    // Right after a restart, until the first radiation call (drop_restart_shortwave):
    // the shortwave down of the checkpoint (see write_checkpoint).
    const MultiFab* sw_down_chk = (lev < static_cast<int>(m_sw_down_restart.size()))
                                ? m_sw_down_restart[lev].get() : nullptr;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto out_arr = out.array(mfi);
        const auto q_arr = q_s.const_array(mfi);
        const auto t_arr = t_s.const_array(mfi);
        const auto sw_arr = (vegetated && sw_net) ? sw_net->const_array(mfi) : Array4<const Real>{};
        const auto alb_arr = (vegetated && albedo) ? albedo->const_array(mfi) : Array4<const Real>{};
        const bool split = vegetated && down != nullptr;
        const auto down_arr = split ? down->const_array(mfi) : Array4<const Real>{};
        const auto chk_arr = (vegetated && sw_down_chk) ? sw_down_chk->const_array(mfi) : Array4<const Real>{};
        const auto soil_arr = soil_map ? maps.soil->const_array(mfi) : Array4<const int>{};
        const auto veg_arr = veg_map ? maps.vegetation->const_array(mfi) : Array4<const int>{};
        const auto mask_arr = use_mask ? maps.land_mask->const_array(mfi) : Array4<const int>{};
        const auto ice_arr = soil_ice ? soil_ice->const_array(mfi) : Array4<const Real>{};
        const auto leaves_arr = leaves ? leaves->const_array(mfi) : Array4<const Real>{};
        const auto leaf_foot_arr = leaf_footprint ? leaf_footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView leaf_mask_view = seb_land_mask_view(leaf_mask, mfi);
        const auto swe_arr = snow_swe ? snow_swe->const_array(mfi) : Array4<const Real>{};
        const auto age_arr = snow_age ? snow_age->const_array(mfi) : Array4<const Real>{};
        const auto snow_foot_arr = snow_footprint ? snow_footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView snow_mask_view = seb_land_mask_view(snow_mask, mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // The maps apply on land (land mask >= 1); a water column keeps the inputs'.
            const bool land = !use_mask || mask_arr(i, j, k) >= 1;
            // The column's soil: its category's where the map holds a usable one, the one
            // category of the inputs elsewhere.
            Real c_wilt = q_wilt, c_fc = q_fc, c_smc_max = smc_max, c_bb = bb, c_psi_sat = psi_sat;
            if (soil_map && land) {
                const SEBSoilColumnParams& sp = tables->soil_of(soil_arr(i, j, k));
                if (sp.usable) {
                    c_wilt = sp.wilt;
                    c_fc = sp.fc;
                    c_smc_max = sp.smc_max;
                    c_bb = sp.bb;
                    c_psi_sat = sp.psi_sat;
                }
            }
            // The column's canopy: its category's where the map holds one, with no
            // vegetation for a category without (13, 15, 16, 17, 20).
            bool c_vegetated = vegetated;
            Real c_rs_min = rs_min, c_rs_max = rs_max, c_rgl = rgl, c_t_opt = t_opt, c_hs = hs;
            Real c_z0 = z0_veg;
            Real c_vcmax25 = vcmax25, c_slope = leaf_slope, c_t_min = leaf_t_min;
            Real c_height = canopy_height, c_wind_absorption = wind_absorption;
            if (veg_map && land) {
                const SEBVegetationColumnParams& vp = tables->veg_of(veg_arr(i, j, k));
                if (vp.valid) {
                    c_vegetated = (vp.vegetated != 0);
                    c_rs_min = vp.rs_min;
                    c_rs_max = vp.rs_max;
                    c_rgl = vp.rgl;
                    c_t_opt = vp.t_opt;
                    c_hs = c_vegetated ? vp.hs : Real(0.0);
                    c_z0 = vp.z0;
                    c_vcmax25 = vp.vcmax25;
                    c_slope = vp.slope;
                    c_t_min = vp.t_min;
                    c_height = vp.height;
                    c_wind_absorption = vp.wind_absorption;
                }
            }

            if (ice_arr) {
                const Real w_sf = ice_arr(i, j, k, ForceRestoreSoilIce::Surface);
                const Real w_sat = has_soil ? c_smc_max : porosity_input;
                if (w_sf > Real(0.0) && w_sat > Real(0.0)) {
                    const Real ratio = force_restore_soil_ice_porosity(w_sat, w_sf) / w_sat;
                    c_wilt *= ratio;
                    c_fc *= ratio;
                    c_smc_max *= ratio;
                }
            }

            const Real soil_factor = seb_moisture_availability(q_arr(i, j, k), c_wilt, c_fc);
            out_arr(i, j, k, SoilFactor) = soil_factor;
            out_arr(i, j, k, VegetationFraction) = c_vegetated ? f_veg : Real(0.0);
            Real r_c = no_flux_resistance;
            Real r_soil = no_flux_resistance;
            const bool c_ball_berry = ball_berry && c_vegetated;
            Real leaf_par = Real(0.0);
            if (c_vegetated) {
                const Real a = (alb_arr) ? alb_arr(i, j, k) : Real(0.0);
                const Real sw_down = chk_arr ? chk_arr(i, j, k)
                                   : (!sw_arr ? Real(0.0)
                                   : (split ? down_arr(i, j, k, SFC_DOWN_BEAM) + down_arr(i, j, k, SFC_DOWN_DIFFUSE)
                                            : seb_shortwave_down(sw_arr(i, j, k), a)));
                if (c_ball_berry) {
                    leaf_par = erf_ball_berry::leaf_light(sw_down, lai);
                } else {
                    r_c = seb_canopy_resistance_without_vpd(c_rs_min, c_rs_max, c_rgl, c_t_opt, lai,
                                                            sw_down, t_arr(i, j, k), soil_factor);
                }
            }
            Real rh_ground = Real(1.0);
            if (has_soil) {
                r_soil = seb_soil_evaporation_resistance(q_arr(i, j, k), c_smc_max, c_wilt, c_bb, d1,
                                                         resistance_exponent);
                rh_ground = seb_soil_surface_relative_humidity(q_arr(i, j, k), c_smc_max, c_psi_sat,
                                                               c_bb, t_arr(i, j, k));
            }
            out_arr(i, j, k, CanopyResistanceWithoutVPD) = r_c;
            out_arr(i, j, k, SoilResistance) = r_soil;
            out_arr(i, j, k, GroundRelativeHumidity) = rh_ground;
            out_arr(i, j, k, VaporDeficitParameter) = (c_vegetated && !c_ball_berry) ? c_hs : Real(0.0);
            out_arr(i, j, k, VegetationRoughness) = c_vegetated ? c_z0 : Real(0.0);
            out_arr(i, j, k, LeafCapacity) = c_ball_berry
                ? erf_ball_berry::leaf_capacity(c_vcmax25, soil_factor) : Real(0.0);
            out_arr(i, j, k, LeafSlope) = c_ball_berry ? c_slope : Real(0.0);
            out_arr(i, j, k, LeafLight) = leaf_par;
            out_arr(i, j, k, LeafAreaIndex) = c_ball_berry ? lai : Real(0.0);
            out_arr(i, j, k, LeafMinTemperature) = c_ball_berry ? c_t_min : Real(0.0);
            // Every category with vegetation has HVT > 0.
            out_arr(i, j, k, UnderCanopyResistance) = (under_canopy && c_vegetated)
                ? erf_canopy_air::under_canopy_resistance_times_ustar(
                      c_height, c_wind_absorption, vegetation_area, c_z0, z0_soil, KAPPA)
                : Real(0.0);
            // The fraction of the leaves under water (NP89 Eqs. 24 and 32). A column whose
            // leaves can hold none (no canopy, no leaf area, water, a building footprint)
            // is marked with no_wet_leaves: the surface layer keeps the dry-leaf form
            // there, and the canopy water step holds no water there.
            Real wet_leaves = Real(0.0);
            Real leaf_rate = no_wet_leaf_limit;
            if (leaves_arr) {
                const bool no_leaves = (leaf_foot_arr && leaf_foot_arr(i, j, k) > Real(0.5)) ||
                                       leaf_mask_view.water(i, j);
                const Real w_max = (c_vegetated && land && !no_leaves)
                    ? force_restore_canopy_water_capacity(leaf_capacity, f_veg, lai) : Real(0.0);
                wet_leaves = (w_max > Real(0.0))
                    ? force_restore_wet_leaf_fraction(leaves_arr(i, j, k), w_max)
                    : no_wet_leaves;
                if (limit_leaves && w_max > Real(0.0)) {
                    const Real w = leaves_arr(i, j, k);
                    leaf_rate = (amrex::Math::isfinite(w) && w > Real(0.0)) ? w / leaf_dt : Real(0.0);
                }
            }
            out_arr(i, j, k, WetLeafFraction) = wet_leaves;
            out_arr(i, j, k, WetLeafWaterRate) = leaf_rate;
            // The snow-covered part of the column and the vegetated fraction of the rest
            // (force_restore_snow_areas), from the fraction, the roughness length and the
            // snow the snow step takes. A building footprint and a water column hold no
            // snow, as in ForceRestoreSnow::step.
            Real snow_fraction = Real(0.0);
            Real veg_snow_free = c_vegetated ? f_veg : Real(0.0);
            Real snow_rate = no_snow_limit;
            if (swe_arr) {
                const bool no_snow = (snow_foot_arr && snow_foot_arr(i, j, k) > Real(0.5)) ||
                                     snow_mask_view.water(i, j);
                if (!no_snow) {
                    const Real w_n = swe_arr(i, j, k);
                    const Real rho_n = age_arr ? age_arr(i, j, k, ForceRestoreSnow::Density) : Real(0.0);
                    const ForceRestoreSnowAreas areas = force_restore_snow_areas(
                        veg_snow_free, w_n, rho_n, c_vegetated ? c_z0 : Real(0.0), snow_prm);
                    snow_fraction = areas.snow;
                    veg_snow_free = areas.veg_snow_free;
                    // The snow gives at most what there is of it over the step.
                    if (limit_leaves) {
                        snow_rate = (amrex::Math::isfinite(w_n) && w_n > Real(0.0)) ? w_n / leaf_dt : Real(0.0);
                    }
                }
            }
            out_arr(i, j, k, SnowFraction) = snow_fraction;
            out_arr(i, j, k, SnowFreeVegetationFraction) = veg_snow_free;
            out_arr(i, j, k, SnowWaterRate) = snow_rate;
        });
    }
    return m_moisture[lev].get();
}

MultiFab*
ForceRestoreLand::seb_ball_berry_resistance (int lev) noexcept
{
    if (!active() || !m_rad->seb_surface_layer_uses_moisture || m_rad->seb_vegetation_type == 0 ||
        m_rad->seb_stomatal_resistance != SEBStomatalResistance::BallBerry ||
        lev >= static_cast<int>(m_moisture.size())) {
        return nullptr;
    }
    return m_moisture[lev].get();
}

void
ForceRestoreLand::write_checkpoint (int lev, const std::string& checkpointname) const
{
    // The force-restore state is the only part of the balance a restart must
    // carry; without it T_s and q_s restart from the scalar defaults.
    //
    // Every level: each one evolves its own force-restore state, so each has
    // state worth restoring. A coarse level's values where a finer level covers it
    // are the average of that finer level's, restored on both sides.
    //
    // The files keep the TwoStream_ names they had when the two-stream model held the
    // balance, so checkpoints written before and after read the same way.
    if (!active()) { return; }
    if (m_t_sfc[lev]) {
        VisMF::Write(*m_t_sfc[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_TSfc"));
    }
    if (m_q_sfc[lev]) {
        VisMF::Write(*m_q_sfc[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_QSfc"));
    }
    // The deep state evolves only with erf.radiation.seb_deep_prognostic_enable. The deep
    // temperature is also written when erf.radiation.seb_init_t_deep_from_file set it per
    // column, and the deep moisture when erf.radiation.seb_init_soil_moisture_from_file
    // did: the restart does not read the initial file again.
    if (seb_t_deep_is_state() && m_t_deep[lev]) {
        VisMF::Write(*m_t_deep[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_TDeep"));
    }
    if (seb_q_deep_is_state() && m_q_deep[lev]) {
        VisMF::Write(*m_q_deep[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_QDeep"));
    }
    // The shortwave down at the surface that the canopy resistance reads
    // (seb_surface_moisture). The surface layer forms the resistance before the step's sweep,
    // from the net shortwave and the albedo of the previous step, and neither is part of the
    // state above; without this a restarted run would take seb_sw_flux_default for one step.
    // The down flux is written, not the albedo, since the albedo maps are applied again at
    // the start of a run (ERF::init_seb_surface_maps) and would replace a snow-covered one.
    if (canopy_reads_shortwave() && m_sw_flux_sfc[lev] && m_alb_sw[lev]) {
        const MultiFab& net = *m_sw_flux_sfc[lev];
        const MultiFab& alb = *m_alb_sw[lev];
        MultiFab down(net.boxArray(), net.DistributionMap(), 1, 0);
        const MultiFab* restored = m_sw_down_restart[lev].get();
        const MultiFab* sfc_down = m_alb_dir[lev] ? surface_downwelling(lev) : nullptr;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(down, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.tilebox();
            const auto d = down.array(mfi);
            const auto n = net.const_array(mfi);
            const auto a = alb.const_array(mfi);
            const auto r = restored ? restored->const_array(mfi) : Array4<const Real>{};
            const bool split = sfc_down != nullptr;
            const auto sd = split ? sfc_down->const_array(mfi) : Array4<const Real>{};
            // The same expression as seb_surface_moisture, so a restart reads the same value,
            // also before the first sweep, when the two albedos are the same.
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                d(i, j, k) = r ? r(i, j, k)
                           : (split ? sd(i, j, k, SFC_DOWN_BEAM) + sd(i, j, k, SFC_DOWN_DIFFUSE)
                                    : seb_shortwave_down(n(i, j, k), a(i, j, k)));
            });
        }
        VisMF::Write(down, MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_SWDown"));
    }
    m_hydro.write_checkpoint(lev, checkpointname);
    m_snow.write_checkpoint(lev, checkpointname);
    m_soil_ice.write_checkpoint(lev, checkpointname);
    m_canopy_water.write_checkpoint(lev, checkpointname);
}

void
ForceRestoreLand::read_checkpoint (int lev, const std::string& restart_chkfile,
                                   const amrex::Periodicity& period)
{
    // Older checkpoints do not carry the state; then the defaults set by
    // define_level stand. Every level, matching write_checkpoint. A checkpoint
    // written before the SEB ran on fine levels simply has no file for them, which
    // the file test below already handles.
    //
    // Each field is read on the grids in the file and redistributed onto the grids the
    // run uses, which differ when the restart re-made level 0 (issue 4225). The fields
    // are written with their ghost cells and an ordinary restart has always restored
    // those, so the halo is offered too.
    if (!active()) { return; }
    const std::string tsfc_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_TSfc");
    if (m_t_sfc[lev] && erf_checkpoint::file_exists_on_io(tsfc_name + "_H")) {
        erf_checkpoint::read_checkpoint_multifab(*m_t_sfc[lev], tsfc_name, 0, 0, 1,
                                                 m_t_sfc[lev]->nGrowVect(), true, period);
    }
    const std::string qsfc_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_QSfc");
    if (m_q_sfc[lev] && erf_checkpoint::file_exists_on_io(qsfc_name + "_H")) {
        erf_checkpoint::read_checkpoint_multifab(*m_q_sfc[lev], qsfc_name, 0, 0, 1,
                                                 m_q_sfc[lev]->nGrowVect(), true, period);
    }
    // A checkpoint written without the deep reservoir has no deep state: the defaults stand.
    // With erf.radiation.seb_init_t_deep_from_file and no deep reservoir only the deep
    // temperature is read. A checkpoint without it was written by a run whose deep
    // temperature was erf.radiation.seb_t_deep_default in every column, so that value, set
    // by define_level, continues that run; the initial file is not read on a restart.
    if (seb_t_deep_is_state()) {
        const bool reservoir = m_rad->seb_deep_prognostic_enable;
        const bool from_file = m_rad->seb_init_t_deep_from_file;
        bool t_deep_read = false;
        MultiFab* deep[] = {m_t_deep[lev].get(), m_q_deep[lev].get()};
        const char* deep_names[] = {"TwoStream_TDeep", "TwoStream_QDeep"};
        for (int n = 0; n < (reservoir ? 2 : 1); ++n) {
            const std::string name =
                MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", deep_names[n]);
            if (deep[n] && erf_checkpoint::file_exists_on_io(name + "_H")) {
                erf_checkpoint::read_checkpoint_multifab(*deep[n], name, 0, 0, 1,
                                                         deep[n]->nGrowVect(), true, period);
                if (n == 0) { t_deep_read = true; }
            } else if (deep[n] && lev == 0 && n == 0 && from_file) {
                // Written by a run without the input and without the reservoir
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << ": erf.radiation.seb_init_t_deep_from_file is not used on "
                                  "this restart and the deep temperature "
                               << (reservoir ? "starts from " : "is ")
                               << "erf.radiation.seb_t_deep_default = "
                               << m_rad->seb_t_deep_default << " K in every column\n";
            } else if (deep[n] && lev == 0 && n == 1 && t_deep_read) {
                // Written with seb_init_t_deep_from_file and without the reservoir
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << "; the deep temperature is the checkpoint's and "
                                  "erf.radiation.seb_q_deep_default starts the deep moisture\n";
            } else if (deep[n] && lev == 0 && n == 0 && erf_checkpoint::file_exists_on_io(
                           MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", deep_names[1]) + "_H")) {
                // Written with seb_init_soil_moisture_from_file and without the reservoir
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << "; erf.radiation.seb_t_deep_default starts the deep "
                                  "temperature and the deep moisture is the checkpoint's\n";
            } else if (deep[n] && lev == 0) {
                amrex::Print() << "NOTE: the checkpoint has no " << deep_names[n]
                               << "; erf.radiation.seb_t_deep_default and seb_q_deep_default "
                                  "start the deep reservoir\n";
            }
        }
    } else if (lev == 0 && erf_checkpoint::file_exists_on_io(
                   MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_TDeep") + "_H")) {
        amrex::Print() << "NOTE: the checkpoint holds TwoStream_TDeep, which is not read: "
                          "neither erf.radiation.seb_deep_prognostic_enable nor "
                          "erf.radiation.seb_init_t_deep_from_file is set, and the deep "
                          "temperature is erf.radiation.seb_t_deep_default in every column\n";
    }
    // The deep moisture that erf.radiation.seb_init_soil_moisture_from_file set per column,
    // without the deep reservoir (with it the loop above read the field). A checkpoint
    // without it was written by a run whose deep moisture was
    // erf.radiation.seb_q_deep_default in every column, so that value continues that run.
    const std::string qdeep_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_QDeep");
    if (seb_q_deep_is_state() && !m_rad->seb_deep_prognostic_enable) {
        if (m_q_deep[lev] && erf_checkpoint::file_exists_on_io(qdeep_name + "_H")) {
            erf_checkpoint::read_checkpoint_multifab(*m_q_deep[lev], qdeep_name, 0, 0, 1,
                                                     m_q_deep[lev]->nGrowVect(), true, period);
        } else if (m_q_deep[lev] && lev == 0) {
            amrex::Print() << "NOTE: the checkpoint has no TwoStream_QDeep: "
                              "erf.radiation.seb_init_soil_moisture_from_file is not used on "
                              "this restart and the deep moisture is "
                              "erf.radiation.seb_q_deep_default = "
                           << m_rad->seb_q_deep_default << " in every column\n";
        }
    } else if (!seb_q_deep_is_state() && lev == 0 && erf_checkpoint::file_exists_on_io(qdeep_name + "_H")) {
        amrex::Print() << "NOTE: the checkpoint holds TwoStream_QDeep, which is not read: "
                          "neither erf.radiation.seb_deep_prognostic_enable nor "
                          "erf.radiation.seb_init_soil_moisture_from_file is set, and the "
                          "deep moisture is erf.radiation.seb_q_deep_default in every column\n";
        // The deep temperature beside it is read when it is part of this run's state. If the
        // checkpoint was written with the deep reservoir, that temperature had evolved, and
        // without the reservoir it is now the fixed restoring temperature.
        if (seb_t_deep_is_state() && erf_checkpoint::file_exists_on_io(
                MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_TDeep") + "_H")) {
            amrex::Print() << "NOTE: the deep temperature of the checkpoint is read and does "
                              "not evolve in this run. If the checkpoint was written with "
                              "erf.radiation.seb_deep_prognostic_enable, it is the reservoir's "
                              "evolved temperature, kept fixed from here on\n";
        }
    }
    // The shortwave down the canopy resistance read in the step before the checkpoint
    // (see write_checkpoint). It is used until the first radiation call; a checkpoint
    // without it leaves the net shortwave and the albedo of define_level, as before.
    const std::string swdown_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_SWDown");
    m_sw_down_restart[lev].reset();
    if (canopy_reads_shortwave() && m_sw_flux_sfc[lev] && erf_checkpoint::file_exists_on_io(swdown_name + "_H")) {
        m_sw_down_restart[lev] = std::make_unique<MultiFab>(m_sw_flux_sfc[lev]->boxArray(),
                                                            m_sw_flux_sfc[lev]->DistributionMap(), 1, 0);
        erf_checkpoint::read_checkpoint_multifab(*m_sw_down_restart[lev], swdown_name, 0, 0, 1,
                                                 IntVect(0), false, period);
    } else if (canopy_reads_shortwave() && m_sw_flux_sfc[lev] && lev == 0) {
        amrex::Print() << "NOTE: the checkpoint has no TwoStream_SWDown: until the first "
                          "radiation step the canopy resistance reads "
                          "erf.radiation.seb_sw_flux_default = " << m_rad->seb_sw_flux_default
                       << " W/m^2, so this restart does not continue the run bit for bit\n";
    }
    m_hydro.read_checkpoint(lev, restart_chkfile, period);
    m_snow.read_checkpoint(lev, restart_chkfile, period);
    m_soil_ice.read_checkpoint(lev, restart_chkfile, period);
    m_canopy_water.read_checkpoint(lev, restart_chkfile, period);
}

Vector<MultiFab*>
ForceRestoreLand::seb_prognostic_fields (int lev)
{
    Vector<MultiFab*> out;
    if (!seb_prognostic_active() || lev >= static_cast<int>(m_t_sfc.size())) { return out; }
    out.push_back(m_t_sfc[lev].get());
    out.push_back(m_q_sfc[lev].get());
    // The deep temperature is carried when it evolves and when it was set per column from
    // the initial file (seb_t_deep_is_state); so is the deep moisture (seb_q_deep_is_state).
    if (seb_t_deep_is_state()) { out.push_back(m_t_deep[lev].get()); }
    if (seb_q_deep_is_state()) { out.push_back(m_q_deep[lev].get()); }
    if (m_hydro.totals(lev)) { out.push_back(m_hydro.totals(lev)); }
    if (m_snow.defined(lev)) {
        out.push_back(m_snow.swe(lev));
        out.push_back(m_snow.totals(lev));
        if (m_snow.age(lev)) { out.push_back(m_snow.age(lev)); }
    }
    if (m_soil_ice.defined(lev)) {
        out.push_back(m_soil_ice.ice(lev));
        out.push_back(m_soil_ice.totals(lev));
    }
    if (m_canopy_water.defined(lev)) {
        out.push_back(m_canopy_water.water(lev));
        out.push_back(m_canopy_water.totals(lev));
    }
    return out;
}

void
ForceRestoreLand::hydrology_begin_step (int lev, const SurfacePrecipAccumulationSources& sources,
                                        int klo)
{
    if (!active() || m_rad->seb_precipitation_source == SEBPrecipitationSource::None) { return; }
    m_precip.begin_step(lev, sources, klo);
}

void
ForceRestoreLand::hydrology_end_step (int lev, const SurfacePrecipAccumulationSources& sources,
                                      int klo, Real dt)
{
    if (!active() || m_rad->seb_precipitation_source == SEBPrecipitationSource::None) { return; }
    m_precip.end_step(lev, sources, klo, dt);
}

ForceRestoreSoil
ForceRestoreLand::force_restore_soil (int lev) const
{
    ForceRestoreSoil v;
    if (!seb_prognostic_active() || lev < 0 || lev >= static_cast<int>(m_t_sfc.size()) ||
        !m_q_sfc[lev]) {
        return v;
    }
    const RadChoice& rc = *m_rad;
    v.q_sfc  = m_q_sfc[lev].get();
    v.q_deep = m_q_deep[lev].get();
    v.t_sfc  = m_t_sfc[lev].get();
    v.rain_rate = m_precip.rate(lev);
    v.d_s  = rc.seb_moisture_layer_depth_m;
    v.deep = rc.seb_deep_prognostic_enable;
    v.d_2  = v.deep ? rc.seb_deep_layer_depth_m : Real(0.0);  // 0 also when the depth only averages the file's SMOIS
    v.porosity = (rc.seb_soil_porosity > 0.0) ? rc.seb_soil_porosity
               : (rc.seb_soil_type != 0 ? noahmp_soil_params(rc.seb_soil_type)->smc_max : Real(-1.0));
    v.fc   = rc.seb_soil_moisture_fc;
    v.wilt = rc.seb_soil_moisture_wilt;
    return v;
}

void
ForceRestoreLand::apply_surface_maps (int lev, const SEBSurfaceMaps& surface_maps)
{
    if (!active()) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(defined(lev),
        "ForceRestoreLand::apply_surface_maps called on a level define_level has not built");
    if (surface_maps.albedo) {
        seb_apply_surface_map(*m_alb_sw[lev], *surface_maps.albedo, "albedo");
        if (m_alb_dir[lev]) { seb_apply_surface_map(*m_alb_dir[lev], *surface_maps.albedo, "albedo"); }
    }
    if (surface_maps.emissivity) {
        seb_apply_surface_map(*m_emiss_lw[lev], *surface_maps.emissivity, "emissivity");
    }
}
