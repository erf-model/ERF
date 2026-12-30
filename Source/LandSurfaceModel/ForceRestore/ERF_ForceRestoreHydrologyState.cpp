#include <ERF_ForceRestoreHydrologyState.H>

#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Reduce.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>
#include <AMReX_MultiFabUtil.H>  // amrex::cast, used by ERF_ReadCheckpointMF.H
#include <AMReX_iMultiFab.H>

#include <ERF_Constants.H>          // L_v
#include <ERF_RadStruct.H>
#include <ERF_SEBLandMask.H>
#include <ERF_ForceRestoreSnowState.H>  // ForceRestoreSnow::SoilWater
#include <ERF_ForceRestoreCanopyWaterState.H>  // ForceRestoreCanopyWater::SoilWater
#include <ERF_ReadCheckpointMF.H>

using namespace amrex;

ForceRestoreHydrologyParams
ForceRestoreHydrology::params (const RadChoice& rc)
{
    ForceRestoreHydrologyParams p;
    p.rain  = rc.seb_precipitation_source != SEBPrecipitationSource::None;
    p.deep  = rc.seb_deep_prognostic_enable;
    p.drain = rc.seb_drainage_enable;
    p.d_s   = rc.seb_moisture_layer_depth_m;
    p.d_2   = rc.seb_deep_layer_depth_m;
    p.tau   = rc.seb_restore_timescale_s;
    p.w_fc  = rc.seb_soil_moisture_fc;
    p.w_sat = rc.seb_soil_porosity;
    // MN96 Eq. (16): C_3 scales as 1/d_2; Table 1 gives C_3 d_2 [m].
    p.c3    = p.drain ? rc.seb_drainage_c3_m / rc.seb_deep_layer_depth_m : Real(0.0);
    p.q_min = rc.seb_prognostic_q_min;
    p.q_max = rc.seb_prognostic_q_max;
    return p;
}

void
ForceRestoreHydrology::resize (int nlevs_max)
{
    m_totals.resize(nlevs_max);
}

void
ForceRestoreHydrology::define_level (int lev, const RadChoice& rc, const BoxArray& ba2d,
                                     const DistributionMapping& dm, const IntVect& ng)
{
    if (!rc.seb_hydrology_enabled()) { return; }
    m_totals[lev] = std::make_unique<MultiFab>(ba2d, dm, NumTotals, ng);
    m_totals[lev]->setVal(0.0);
}

ForceRestoreHydrology::StepSums
ForceRestoreHydrology::step (int lev, const MultiFab& t_s, MultiFab& q_s,
                             MultiFab& q_deep, MultiFab& t_deep,
                             const MultiFab& lh, const MultiFab* footprint,
                             Real dt, const ForceRestoreHydrologyParams& prm,
                             const ForceRestorePrecipInput& rain,
                             const MultiFab* snow_water,
                             const iMultiFab* land_mask,
                             const MultiFab* soil_ice,
                             const MultiFab* c1,
                             const MultiFab* ground_share,
                             const MultiFab* canopy_water,
                             const bool snow_direct)
{
    StepSums sums;
    if (!defined(lev)) { return sums; }
    seb_assert_land_mask_layout(land_mask, q_s, "ForceRestoreHydrology::step");

    // The soil takes water only with prm.rain: the snow layer's water would otherwise leave
    // the column unseen.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(snow_water == nullptr || prm.rain,
        "ForceRestoreHydrology::step: the snow layer's water (snow_water) needs "
        "erf.radiation.seb_precipitation_source, which lets the soil take water");

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        soil_ice == nullptr || (soil_ice->nComp() >= 2 &&
                                soil_ice->boxArray() == q_s.boxArray() &&
                                soil_ice->DistributionMap() == q_s.DistributionMap()),
        "ForceRestoreHydrology::step: the soil ice is not two components on the layout of q_s");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        c1 == nullptr || (c1->nComp() == SEBMoistureC1::NumComponents &&
                          c1->boxArray() == q_s.boxArray() &&
                          c1->DistributionMap() == q_s.DistributionMap()),
        "ForceRestoreHydrology::step: the C1 terms are not on the layout of q_s");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        snow_water == nullptr || (snow_water->nComp() == ForceRestoreSnow::NumSoilWater &&
                                  snow_water->boxArray() == q_s.boxArray() &&
                                  snow_water->DistributionMap() == q_s.DistributionMap()),
        "ForceRestoreHydrology::step: the snow layer's water is not on the layout of q_s");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        ground_share == nullptr || (c1 != nullptr &&
                                    ground_share->boxArray() == q_s.boxArray() &&
                                    ground_share->DistributionMap() == q_s.DistributionMap()),
        "ForceRestoreHydrology::step: the ground share needs the C1 terms and the layout of q_s");

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        canopy_water == nullptr ||
        (prm.rain && canopy_water->nComp() == ForceRestoreCanopyWater::NumSoilWater &&
         canopy_water->boxArray() == q_s.boxArray() &&
         canopy_water->DistributionMap() == q_s.DistributionMap()),
        "ForceRestoreHydrology::step: the water from the leaves (canopy_water) needs "
        "erf.radiation.seb_precipitation_source and the layout of q_s");

    // The rain of the step: the rate times its scale (ERF_ForceRestorePrecipRate.H).
    const bool has_rain = prm.rain && rain.rate != nullptr;
    const Real rain_scale = rain.scale;
    const int rain_comp = rain.comp;

    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpMax,
              ReduceOpSum> reduce_op;
    ReduceData<Real, Real, Real, Real, Real, Real, Long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    // The update is in place and pointwise in (i, j): the tiles partition the valid
    // boxes, so each column is visited once.
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(q_s, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        Array4<const Real> ts  = t_s.const_array(mfi);
        Array4<Real>       qs  = q_s.array(mfi);
        Array4<Real>       qd  = q_deep.array(mfi);
        Array4<Real>       td  = t_deep.array(mfi);
        Array4<const Real> le  = lh.const_array(mfi);
        Array4<const Real> pr  = has_rain ? rain.rate->const_array(mfi) : Array4<const Real>{};
        Array4<Real>       tot = m_totals[lev]->array(mfi);
        const bool has_foot = footprint != nullptr;
        Array4<const Real> foot = has_foot ? footprint->const_array(mfi) : Array4<const Real>{};
        const bool has_snow = snow_water != nullptr;
        Array4<const Real> sw = has_snow ? snow_water->const_array(mfi) : Array4<const Real>{};
        const bool has_ice = soil_ice != nullptr;
        Array4<const Real> ice = has_ice ? soil_ice->const_array(mfi) : Array4<const Real>{};
        const bool has_c1 = c1 != nullptr;
        Array4<const Real> c1_arr = has_c1 ? c1->const_array(mfi) : Array4<const Real>{};
        const bool has_canopy = canopy_water != nullptr;
        Array4<const Real> cw = has_canopy ? canopy_water->const_array(mfi) : Array4<const Real>{};
        const bool has_share = has_snow && ground_share != nullptr;
        Array4<const Real> sh = has_share ? ground_share->const_array(mfi) : Array4<const Real>{};
        // A water column is not soil: no rain, runoff or drainage is booked on it.
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            if ((has_foot && foot(i, j, k) > Real(0.5)) || mask.water(i, j)) {
                return {Real(0.), Real(0.), Real(0.), Real(0.), Real(0.), Real(0.), Long(0)};
            }
            Real p = has_rain ? pr(i, j, k, rain_comp) * rain_scale : Real(0.0);
            if (!amrex::Math::isfinite(p)) { p = Real(0.0); }
            Real e = le(i, j, k) / L_v;
            if (!amrex::Math::isfinite(e)) { e = Real(0.0); }

            const Real qd_old = qd(i, j, k);
            Real qs_c = qs(i, j, k), qd_c = qd_old, td_c = td(i, j, k);
            // The snow layer's water (melt, and the sublimation the balance took from the
            // soil) enters as rain does; the Rain total keeps the rain alone.
            const Real p_rain = p;
            // Under leaves that hold water the soil receives their throughfall in place
            // of the rain, and does not lose the vapor they gave (NP89 Eq. 23).
            if (has_canopy) {
                p = cw(i, j, k, ForceRestoreCanopyWater::Throughfall) / dt;
                e -= cw(i, j, k, ForceRestoreCanopyWater::FromLeaves) / dt;
            }
            if (has_snow) { p += sw(i, j, k, ForceRestoreSnow::SoilWaterTotal) / dt; }
            // The ice of each layer takes pore space from the water (B00 Eqs. 16-17).
            const Real w_sf = has_ice ? ice(i, j, k, 0) : Real(0.0);
            const Real w_pf = has_ice ? ice(i, j, k, 1) : Real(0.0);
            const SEBMoistureC1 c1_col = has_c1 ? SEBMoistureC1::of_field(c1_arr, i, j, k)
                                                : SEBMoistureC1{};
            // With C1 the balance took the soil's share of E from q_s, and the snow's
            // sublimation is part of E: q_s gets back that share of it, the column all of it.
            Real p_column_only = Real(0.0);
            if (has_snow && c1_col.active() && (has_share || snow_direct)) {
                // With the snow's own flux (erf.radiation.seb_snow_direct_sublimation) the
                // soil's share leaves the sublimation out: the balance took none of it
                // from q_s, and all of it returns to the column alone.
                Real share = snow_direct ? Real(0.0) : sh(i, j, k);
                if (!amrex::Math::isfinite(share)) { share = Real(1.0); }
                // A share outside [0, 1] (dew on the soil beside a transpiring canopy) is
                // taken at its bound here: the water withheld from q_s stays between none
                // and all of the sublimation. The balance uses it as it is.
                share = amrex::max(Real(0.0), amrex::min(Real(1.0), share));
                p_column_only = (Real(1.0) - share) *
                                sw(i, j, k, ForceRestoreSnow::SoilWaterSublimation) / dt;
            }
            const ForceRestoreHydrologyFluxes f =
                force_restore_hydrology_step(qs_c, qd_c, td_c, ts(i, j, k), p, e, dt, prm,
                                             w_sf, w_pf, c1_col, p_column_only);
            qs(i, j, k) = qs_c;
            if (prm.deep) { qd(i, j, k) = qd_c; td(i, j, k) = td_c; }

            tot(i, j, k, Rain)     += p_rain * dt;
            tot(i, j, k, Runoff)   += f.runoff;
            tot(i, j, k, Drainage) += f.drainage;
            tot(i, j, k, Deficit)  += f.deficit;

            // The column's water budget, which closes to round-off with the deep reservoir.
            Real residual = Real(0.0);
            if (prm.deep) {
                residual = amrex::Math::abs(rhor * prm.d_2 * (qd_c - qd_old)
                                            - ((p - e) * dt - f.drainage - f.runoff + f.deficit));
            }
            return {p_rain * dt, e * dt, f.runoff, f.drainage, f.deficit, residual, Long(1)};
        });
    }

    ReduceTuple h = reduce_data.value(reduce_op);
    Real s[5] = {amrex::get<0>(h), amrex::get<1>(h), amrex::get<2>(h), amrex::get<3>(h),
                 amrex::get<4>(h)};
    Real rmax = amrex::get<5>(h);
    Long n = amrex::get<6>(h);
    ParallelDescriptor::ReduceRealSum(s, 5);
    ParallelDescriptor::ReduceRealMax(rmax);
    ParallelDescriptor::ReduceLongSum(n);
    sums.rain = s[0]; sums.evaporation = s[1]; sums.runoff = s[2];
    sums.drainage = s[3]; sums.deficit = s[4]; sums.max_residual = rmax; sums.columns = n;
    return sums;
}

void
ForceRestoreHydrology::write_checkpoint (int lev, const std::string& checkpointname) const
{
    if (!defined(lev)) { return; }
    VisMF::Write(*m_totals[lev],
                 MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_HydrologyTotals"));
}

void
ForceRestoreHydrology::read_checkpoint (int lev, const std::string& restart_chkfile,
                                        const Periodicity& period)
{
    if (!defined(lev)) { return; }
    const std::string name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_HydrologyTotals");
    // A checkpoint written without the hydrology has no totals: they restart from zero.
    if (!erf_checkpoint::file_exists_on_io(name + "_H")) {
        // Once, not per level.
        if (lev == 0) {
            amrex::Print() << "NOTE: the checkpoint has no force-restore hydrology totals; "
                           << "seb_rain_total, seb_runoff_total, seb_drainage_total and "
                           << "seb_deficit_total restart from zero.\n";
        }
        return;
    }
    erf_checkpoint::read_checkpoint_multifab(*m_totals[lev], name, 0, 0, NumTotals,
                                             m_totals[lev]->nGrowVect(), true, period);
}
