#include <ERF_ForceRestoreSnowState.H>

#include <limits>

#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Reduce.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>
#include <AMReX_MultiFabUtil.H>  // amrex::cast, used by ERF_ReadCheckpointMF.H
#include <AMReX_iMultiFab.H>

#include <ERF_Constants.H>               // L_v
#include <ERF_RadStruct.H>
#include <ERF_SEBLandMask.H>
#include <ERF_SEBSurfaceAlbedo.H>        // seb_direct_albedo
#include <ERF_ReadCheckpointMF.H>

using namespace amrex;

ForceRestoreSnowParams
ForceRestoreSnow::params (const RadChoice& rc)
{
    ForceRestoreSnowParams p;
    p.w_crn  = rc.seb_snow_critical_swe_kg_m2;
    p.albedo = rc.seb_snow_albedo;
    p.c_s    = rc.seb_surface_heat_capacity;
    p.t_max  = rc.seb_prognostic_t_max_k;
    p.t_min  = rc.seb_prognostic_t_min_k;
    p.z0n    = rc.seb_snow_roughness_length_m;
    p.ageing    = rc.seb_snow_ageing_enable;
    p.rho_min   = rc.seb_snow_density_min_kg_m3;
    p.rho_max   = rc.seb_snow_density_max_kg_m3;
    p.alb_min   = rc.seb_snow_albedo_min;
    p.alb_max   = rc.seb_snow_albedo_max;
    p.w_refresh = rc.seb_snow_refresh_swe_kg_m2;
    p.w_1       = rc.seb_snow_thermal_swe_kg_m2;
    p.tau       = rc.seb_restore_timescale_s;
    p.canopy_masking = rc.seb_snow_canopy_masking;
    p.direct_sublimation = rc.seb_snow_direct_sublimation;
    return p;
}

void
ForceRestoreSnow::resize (int nlevs_max)
{
    m_swe.resize(nlevs_max);
    m_totals.resize(nlevs_max);
    m_soil_water.resize(nlevs_max);
    m_age.resize(nlevs_max);
    m_share.resize(nlevs_max);
}

void
ForceRestoreSnow::define_level (int lev, const RadChoice& rc, const BoxArray& ba2d,
                                const DistributionMapping& dm, const IntVect& ng)
{
    if (!rc.seb_snow_enable) { return; }
    m_swe[lev]         = std::make_unique<MultiFab>(ba2d, dm, 1, ng);
    m_totals[lev]      = std::make_unique<MultiFab>(ba2d, dm, NumTotals, ng);
    m_soil_water[lev]  = std::make_unique<MultiFab>(ba2d, dm, NumSoilWater, 0);
    m_swe[lev]->setVal(rc.seb_snow_initial_swe_kg_m2);
    m_totals[lev]->setVal(0.0);
    m_soil_water[lev]->setVal(0.0);
    if (rc.seb_snow_direct_sublimation) {
        // No sublimation until the surface layer has formed the snow's flux on these grids.
        m_share[lev] = std::make_unique<MultiFab>(ba2d, dm, erf_surface_moisture::NumSnowFlux, 0);
        m_share[lev]->setVal(0.0);
    } else {
        m_share[lev].reset();
    }
    if (rc.seb_snow_ageing_enable) {
        // The snow of the start has the density and the albedo of the input; a start
        // without snow has those of new snow.
        const bool snow_at_start = rc.seb_snow_initial_swe_kg_m2 > 0.0;
        // What the snow of a checkpoint written without these fields takes on a restart.
        m_restart_density = rc.seb_snow_initial_density_kg_m3;
        m_restart_albedo = rc.seb_snow_albedo;
        m_age[lev] = std::make_unique<MultiFab>(ba2d, dm, NumAge, ng);
        m_age[lev]->setVal(snow_at_start ? rc.seb_snow_initial_density_kg_m3
                                         : rc.seb_snow_density_min_kg_m3, Density, 1, ng);
        m_age[lev]->setVal(snow_at_start ? rc.seb_snow_albedo : rc.seb_snow_albedo_max,
                           Albedo, 1, ng);
        m_age[lev]->setVal(0.0, FreshSnow, 1, ng);
    } else {
        m_age[lev].reset();
    }
}

ForceRestoreSnow::StepSums
ForceRestoreSnow::step (int lev, MultiFab& t_s, const MultiFab& lh, const MultiFab* footprint,
                        Real dt, const ForceRestoreSnowParams& prm,
                        const ForceRestorePrecipInput& snowfall,
                        Real& t_s_sum_local, Real& t_s_max_local,
                        const iMultiFab* land_mask, const MultiFab* veg, int veg_comp,
                        int z0_comp, const MultiFab* t_deep)
{
    StepSums sums;
    t_s_sum_local = Real(0.0);
    t_s_max_local = std::numeric_limits<Real>::lowest();
    if (!defined(lev)) { return sums; }
    seb_assert_land_mask_layout(land_mask, t_s, "ForceRestoreSnow::step");
    const bool ageing = prm.ageing && m_age[lev] != nullptr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(prm.ageing == (m_age[lev] != nullptr),
        "ForceRestoreSnow::step: erf.radiation.seb_snow_ageing_enable does not match the level's fields");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(veg == nullptr ||
        (veg->boxArray() == t_s.boxArray() && veg->DistributionMap() == t_s.DistributionMap() &&
         veg_comp >= 0 && veg_comp < veg->nComp()),
        "ForceRestoreSnow::step: the vegetation fraction is not on the layout of T_s");
    // DRM95 Eqs. 20-23 (seb_snow_canopy_masking) need the roughness length of the vegetation
    // beside its fraction and the deep temperature. RadChoice requires a vegetation type with
    // the input, so a missing field is a call that does not match the inputs.
    const bool masking = ageing && prm.canopy_masking;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!masking ||
        (veg != nullptr && z0_comp >= 0 && z0_comp < veg->nComp() && t_deep != nullptr &&
         t_deep->boxArray() == t_s.boxArray() && t_deep->DistributionMap() == t_s.DistributionMap()),
        "ForceRestoreSnow::step: erf.radiation.seb_snow_canopy_masking needs the vegetation "
        "fraction, its roughness length and the deep temperature on the layout of T_s");

    // With erf.radiation.seb_snow_direct_sublimation the snow's own vapor flux, as the
    // share of the step's flux the surface layer formed (ERF_SurfaceMoisture.H).
    const bool direct = prm.direct_sublimation;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(direct == (m_share[lev] != nullptr),
        "ForceRestoreSnow::step: erf.radiation.seb_snow_direct_sublimation does not match the level's fields");

    // The snowfall of the step: the rate times its scale (ERF_ForceRestorePrecipRate.H).
    const bool has_snowfall = snowfall.rate != nullptr;
    const Real snow_scale = snowfall.scale;
    const int snow_comp = snowfall.comp;

    // The last sum counts the columns the step left in a state the caller refuses.
    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpMax, ReduceOpSum,
              ReduceOpSum, ReduceOpMax, ReduceOpSum> reduce_op;
    ReduceData<Real, Real, Real, Real, Real, Long, Real, Real, Long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    // The update is in place and pointwise in (i, j): the tiles partition the valid
    // boxes, so each column is visited once.
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_swe[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        Array4<Real>       ts  = t_s.array(mfi);
        Array4<Real>       wn  = m_swe[lev]->array(mfi);
        Array4<Real>       tot = m_totals[lev]->array(mfi);
        Array4<Real>       out = m_soil_water[lev]->array(mfi);
        Array4<const Real> le  = lh.const_array(mfi);
        Array4<const Real> pn  = has_snowfall ? snowfall.rate->const_array(mfi)
                                              : Array4<const Real>{};
        const bool has_foot = footprint != nullptr;
        Array4<const Real> foot = has_foot ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);
        Array4<Real> ag = ageing ? m_age[lev]->array(mfi) : Array4<Real>{};
        const bool has_veg = ageing && veg != nullptr;
        Array4<const Real> vg = has_veg ? veg->const_array(mfi) : Array4<const Real>{};
        Array4<const Real> td = masking ? t_deep->const_array(mfi) : Array4<const Real>{};
        Array4<const Real> sh = direct ? m_share[lev]->const_array(mfi) : Array4<const Real>{};

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            if ((has_foot && foot(i, j, k) > Real(0.5)) || mask.water(i, j)) {
                // No snow lies on a building footprint, and the layer is not kept on water
                // (the balance does not run there): the initial cover is taken off.
                wn(i, j, k) = Real(0.0);
                out(i, j, k, SoilWaterTotal) = Real(0.0);
                out(i, j, k, SoilWaterSublimation) = Real(0.0);
                if (ageing) {
                    ag(i, j, k, Density) = prm.rho_min;
                    ag(i, j, k, Albedo) = prm.alb_max;
                    ag(i, j, k, FreshSnow) = Real(0.0);
                }
                return {Real(0.), Real(0.), Real(0.), Real(0.), Real(0.), Long(0), Real(0.),
                        std::numeric_limits<Real>::lowest(), Long(0)};
            }
            const Real p = has_snowfall ? pn(i, j, k, snow_comp) * snow_scale : Real(0.0);
            Real e = le(i, j, k) / L_v;
            if (direct) {
                // E_n: the snow's share of the vapor flux the balance holds, and the part
                // of its flux the share does not carry (where it cancels the soil's). Frost
                // (E_n < 0) is not added to the snow: the step takes no negative rate.
                Real snow_share = sh(i, j, k, erf_surface_moisture::SnowShare);
                if (!amrex::Math::isfinite(snow_share)) { snow_share = Real(0.0); }
                Real snow_rest = sh(i, j, k, erf_surface_moisture::SnowRemainder);
                if (!amrex::Math::isfinite(snow_rest)) { snow_rest = Real(0.0); }
                e = snow_share * e + snow_rest;
            }

            const Real w_old = wn(i, j, k);
            const Real t_old = ts(i, j, k);
            Real w_c = w_old, t_c = t_old;
            ForceRestoreSnowFluxes f;
            bool bad_age = false;
            if (ageing) {
                ForceRestoreSnowAge a;
                a.rho = ag(i, j, k, Density);
                a.alb = ag(i, j, k, Albedo);
                a.fresh = ag(i, j, k, FreshSnow);
                // The snow of a column came in outside the bounds of the inputs by more than
                // the rounding of a mean over fine columns (a restart with other bounds, or
                // a non-finite value). A column without snow takes the values of new snow.
                const Real tol = Real(100.0) * std::numeric_limits<Real>::epsilon();
                bad_age = w_old > Real(0.0) &&
                          (!(a.rho >= prm.rho_min * (Real(1.0) - tol) &&
                             a.rho <= prm.rho_max * (Real(1.0) + tol)) ||
                           !(a.alb >= prm.alb_min - tol && a.alb <= prm.alb_max + tol) ||
                           !(a.fresh >= Real(0.0) && amrex::Math::isfinite(a.fresh)));
                const Real v = has_veg ? vg(i, j, k, veg_comp) : Real(0.0);
                const Real z0 = masking ? vg(i, j, k, z0_comp) : Real(0.0);
                const Real t_p = masking ? td(i, j, k) : Real(0.0);
                f = force_restore_snow_step_ageing(w_c, t_c, a, p, e, v, dt, prm, z0, t_p);
                ag(i, j, k, Density) = a.rho;
                ag(i, j, k, Albedo) = a.alb;
                ag(i, j, k, FreshSnow) = a.fresh;
            } else {
                f = force_restore_snow_step(w_c, t_c, p, e, dt, prm);
            }
            wn(i, j, k) = w_c;
            ts(i, j, k) = t_c;
            out(i, j, k, SoilWaterTotal) = f.melt + f.sublimation;
            out(i, j, k, SoilWaterSublimation) = f.sublimation;

            tot(i, j, k, Snowfall)    += f.snowfall;
            tot(i, j, k, Sublimation) += f.sublimation;
            tot(i, j, k, Melt)        += f.melt;

            // The column's snow budget, DRM95 Eq. (6), which closes to round-off.
            const Real residual = amrex::Math::abs((w_c - w_old)
                                                   - (f.snowfall - f.sublimation - f.melt));
            // A column is refused on what the step was given as well as on what it leaves: the
            // bounds of the step (the melt, the upper bound of T_s) can hide a bad input.
            const bool bad = !amrex::Math::isfinite(t_old) || !amrex::Math::isfinite(w_old) ||
                             w_old < Real(0.0) ||
                             !amrex::Math::isfinite(t_c) || !amrex::Math::isfinite(w_c) ||
                             w_c < Real(0.0) || bad_age;
            return {f.snowfall, f.sublimation, f.melt, w_c, residual, Long(1), t_c,
                    amrex::Math::abs(t_c), bad ? Long(1) : Long(0)};
        });
    }

    ReduceTuple h = reduce_data.value(reduce_op);
    Real s[4] = {amrex::get<0>(h), amrex::get<1>(h), amrex::get<2>(h), amrex::get<3>(h)};
    Real rmax = amrex::get<4>(h);
    // The two counts go through one collective.
    Long counts[2] = {amrex::get<5>(h), amrex::get<8>(h)};
    t_s_sum_local = amrex::get<6>(h);
    t_s_max_local = amrex::get<7>(h);
    ParallelDescriptor::ReduceRealSum(s, 4);
    ParallelDescriptor::ReduceRealMax(rmax);
    ParallelDescriptor::ReduceLongSum(counts, 2);
    sums.snowfall = s[0]; sums.sublimation = s[1]; sums.melt = s[2]; sums.swe = s[3];
    sums.max_residual = rmax; sums.columns = counts[0]; sums.bad_columns = counts[1];
    return sums;
}

void
ForceRestoreSnow::apply_albedo (int lev, MultiFab& alb_sw, const ForceRestoreSnowParams& prm,
                                const MultiFab* footprint, const iMultiFab* land_mask,
                                const MultiFab* veg, int veg_comp, int z0_comp,
                                Real alb_canopy, const MultiFab* canopy_sun) const
{
    if (!defined(lev)) { return; }
    seb_assert_land_mask_layout(land_mask, alb_sw, "ForceRestoreSnow::apply_albedo");
    // DRM95 Eq. 22 (seb_snow_canopy_masking): the apparent vegetation fraction of each column.
    const bool masking = prm.ageing && prm.canopy_masking && m_age[lev] != nullptr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!masking ||
        (veg != nullptr && veg->boxArray() == alb_sw.boxArray() &&
         veg->DistributionMap() == alb_sw.DistributionMap() &&
         veg_comp >= 0 && veg_comp < veg->nComp() && z0_comp >= 0 && z0_comp < veg->nComp()),
        "ForceRestoreSnow::apply_albedo: erf.radiation.seb_snow_canopy_masking needs the "
        "vegetation fraction and its roughness length on the layout of the albedo");
    const bool has_canopy = alb_canopy >= Real(0.0);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!has_canopy || masking,
        "ForceRestoreSnow::apply_albedo: a canopy albedo of its own is used only with "
        "erf.radiation.seb_snow_canopy_masking");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(canopy_sun == nullptr ||
        (has_canopy && canopy_sun->boxArray() == alb_sw.boxArray() &&
         canopy_sun->DistributionMap() == alb_sw.DistributionMap()),
        "ForceRestoreSnow::apply_albedo: the sun is that of the canopy's own albedo, on the "
        "layout of the albedo");
    // Valid cells only: step() does not refresh the ghost cells of W_n, and the sweep reads
    // the albedo on valid cells.
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(alb_sw, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        Array4<Real> a = alb_sw.array(mfi);
        Array4<const Real> wn = m_swe[lev]->const_array(mfi);
        const bool has_foot = footprint != nullptr;
        Array4<const Real> foot = has_foot ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);
        const bool ageing = prm.ageing && m_age[lev] != nullptr;
        Array4<const Real> ag = ageing ? m_age[lev]->const_array(mfi) : Array4<const Real>{};
        Array4<const Real> vg = masking ? veg->const_array(mfi) : Array4<const Real>{};
        Array4<const Real> mu = canopy_sun ? canopy_sun->const_array(mfi) : Array4<const Real>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // step() takes the snow off a footprint, but W_n there still holds the initial
            // value before the first step (at the start, and after a restart from a
            // checkpoint without the snow layer).
            if (has_foot && foot(i, j, k) > Real(0.5)) { return; }
            // Nor on a water column, the same columns step() leaves out.
            if (mask.water(i, j)) { return; }
            if (masking) {
                // The state at the start of the step, as the balance and step() see it.
                const Real v = force_restore_snow_vegetation(vg(i, j, k, veg_comp), wn(i, j, k),
                                                             ag(i, j, k, Density), vg(i, j, k, z0_comp), prm);
                const Real alb_v = !has_canopy ? a(i, j, k)
                                 : (mu ? seb_direct_albedo(alb_canopy, mu(i, j, k)) : alb_canopy);
                a(i, j, k) = force_restore_snow_albedo_masked(a(i, j, k), alb_v, wn(i, j, k),
                                                              ag(i, j, k, Albedo), v, prm);
                return;
            }
            a(i, j, k) = ageing
                ? force_restore_snow_albedo(a(i, j, k), wn(i, j, k), ag(i, j, k, Albedo), prm)
                : force_restore_snow_albedo(a(i, j, k), wn(i, j, k), prm);
        });
    }
}

void
ForceRestoreSnow::apply_roughness (int lev, MultiFab& z0, const ForceRestoreSnowParams& prm) const
{
    if (!defined(lev)) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(z0.boxArray() == m_swe[lev]->boxArray() &&
                                     z0.DistributionMap() == m_swe[lev]->DistributionMap(),
        "ForceRestoreSnow::apply_roughness: the roughness is not on the layout of the snow");
    // Valid cells only: step() does not refresh the ghost cells of W_n.
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(z0, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        Array4<Real> z = z0.array(mfi);
        Array4<const Real> wn = m_swe[lev]->const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // A water column (value <= 0) keeps its marker; the snow is not kept there.
            if (z(i, j, k) > Real(0.0)) {
                z(i, j, k) = force_restore_snow_roughness(z(i, j, k), wn(i, j, k), prm);
            }
        });
    }
}

void
ForceRestoreSnow::write_checkpoint (int lev, const std::string& checkpointname) const
{
    if (!defined(lev)) { return; }
    VisMF::Write(*m_swe[lev],
                 MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_SnowSWE"));
    VisMF::Write(*m_totals[lev],
                 MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_SnowTotals"));
    if (m_age[lev]) {
        VisMF::Write(*m_age[lev],
                     MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_SnowAge"));
    }
}

void
ForceRestoreSnow::read_checkpoint (int lev, const std::string& restart_chkfile,
                                   const Periodicity& period)
{
    if (!defined(lev)) { return; }
    const std::string swe_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_SnowSWE");
    const std::string totals_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_SnowTotals");
    const bool has_swe = erf_checkpoint::file_exists_on_io(swe_name + "_H");
    const bool has_totals = erf_checkpoint::file_exists_on_io(totals_name + "_H");
    const std::string age_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_SnowAge");
    const bool has_age = erf_checkpoint::file_exists_on_io(age_name + "_H");
    // The density and the albedo belong to the snow of the other two files.
    if (has_age && !(has_swe && has_totals)) {
        amrex::Abort("The checkpoint " + restart_chkfile + " holds the force-restore snow file " +
                     age_name + " but not " + (has_swe ? totals_name : swe_name) +
                     ": the checkpoint is incomplete");
    }
    // A checkpoint written without the snow layer has no snow: it starts from the input.
    if (!has_swe && !has_totals) {
        // Once, not per level.
        if (lev == 0) {
            amrex::Print() << "NOTE: the checkpoint has no force-restore snow; seb_snow_swe "
                           << "starts from erf.radiation.seb_snow_initial_swe_kg_m2 and the "
                           << "snow totals restart from zero.\n";
        }
        return;
    }
    // One file without the other is not a checkpoint without the snow layer: starting the
    // snow from the input here would drop the snow the run had.
    if (has_swe != has_totals) {
        amrex::Abort("The checkpoint " + restart_chkfile + " holds the force-restore snow file " +
                     (has_swe ? swe_name : totals_name) + " but not " +
                     (has_swe ? totals_name : swe_name) + ": the checkpoint is incomplete");
    }
    erf_checkpoint::read_checkpoint_multifab(*m_swe[lev], swe_name, 0, 0, 1,
                                             m_swe[lev]->nGrowVect(), true, period);
    erf_checkpoint::read_checkpoint_multifab(*m_totals[lev], totals_name, 0, 0, NumTotals,
                                             m_totals[lev]->nGrowVect(), true, period);
    if (!m_age[lev]) {
        // A restart without seb_snow_ageing_enable from a run that had it: the snow keeps its
        // water and takes the albedo of the inputs (as the soil ice says when it is dropped).
        if (lev == 0 && has_age) {
            amrex::Print() << "NOTE: the checkpoint holds force-restore snow density and "
                           << "albedo, and this run has erf.radiation.seb_snow_ageing_enable = "
                           << "false: they are dropped, and the snow takes "
                           << "erf.radiation.seb_snow_albedo.\n";
        }
        return;
    }
    if (!has_age) {
        // Written without erf.radiation.seb_snow_ageing_enable: the snow it holds takes the
        // density and the albedo of the inputs, whatever seb_snow_initial_swe_kg_m2 is (a
        // column without snow returns to the values of new snow at its first step).
        m_age[lev]->setVal(m_restart_density, Density, 1, m_age[lev]->nGrowVect());
        m_age[lev]->setVal(m_restart_albedo, Albedo, 1, m_age[lev]->nGrowVect());
        m_age[lev]->setVal(0.0, FreshSnow, 1, m_age[lev]->nGrowVect());
        if (lev == 0) {
            amrex::Print() << "NOTE: the checkpoint has no force-restore snow density and albedo; "
                           << "its snow starts from erf.radiation.seb_snow_initial_density_kg_m3 = "
                           << m_restart_density << " kg/m^3 and erf.radiation.seb_snow_albedo = "
                           << m_restart_albedo << ".\n";
        }
        return;
    }
    erf_checkpoint::read_checkpoint_multifab(*m_age[lev], age_name, 0, 0, NumAge,
                                             m_age[lev]->nGrowVect(), true, period);
}
