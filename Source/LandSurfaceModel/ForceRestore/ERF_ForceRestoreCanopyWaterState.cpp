#include <ERF_ForceRestoreCanopyWaterState.H>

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
#include <ERF_SurfaceMoisture.H>     // LeavesFlux
#include <ERF_ReadCheckpointMF.H>

using namespace amrex;

ForceRestoreCanopyWaterParams
ForceRestoreCanopyWater::params (const RadChoice& rc)
{
    ForceRestoreCanopyWaterParams p;
    p.capacity = rc.seb_canopy_water_capacity_kg_m2;
    return p;
}

void
ForceRestoreCanopyWater::resize (int nlevs_max)
{
    m_water.resize(nlevs_max);
    m_totals.resize(nlevs_max);
    m_share.resize(nlevs_max);
    m_soil_water.resize(nlevs_max);
}

void
ForceRestoreCanopyWater::define_level (int lev, const RadChoice& rc, const BoxArray& ba2d,
                                       const DistributionMapping& dm, const IntVect& ng)
{
    if (!rc.seb_canopy_interception) { return; }
    m_water[lev]      = std::make_unique<MultiFab>(ba2d, dm, 1, ng);
    m_totals[lev]     = std::make_unique<MultiFab>(ba2d, dm, NumTotals, ng);
    m_share[lev]      = std::make_unique<MultiFab>(ba2d, dm, erf_surface_moisture::NumLeavesFlux, 0);
    m_soil_water[lev] = std::make_unique<MultiFab>(ba2d, dm, NumSoilWater, 0);
    m_water[lev]->setVal(rc.seb_canopy_water_initial_kg_m2);
    m_totals[lev]->setVal(0.0);
    m_share[lev]->setVal(0.0);
    m_soil_water[lev]->setVal(0.0);
}

ForceRestoreCanopyWater::StepSums
ForceRestoreCanopyWater::step (int lev, const MultiFab& lh, const MultiFab& veg, int veg_comp,
                               Real lai, const MultiFab* footprint, Real dt,
                               const ForceRestoreCanopyWaterParams& prm,
                               const ForceRestorePrecipInput& rain,
                               const iMultiFab* land_mask, const bool with_sums)
{
    StepSums sums;
    if (!defined(lev)) { return sums; }
    seb_assert_land_mask_layout(land_mask, *m_water[lev], "ForceRestoreCanopyWater::step");
    for (const MultiFab* mf : {&lh, &veg, footprint, rain.rate}) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            mf == nullptr || (mf->boxArray() == m_water[lev]->boxArray() &&
                              mf->DistributionMap() == m_water[lev]->DistributionMap()),
            "ForceRestoreCanopyWater::step: a field is not on the layout of the canopy water");
    }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(veg_comp >= 0 && veg_comp < veg.nComp(),
        "ForceRestoreCanopyWater::step: the vegetated fraction is not a component of its field");

    // The rain of the step: the rate times its scale (ERF_ForceRestorePrecipRate.H).
    const bool has_rain = rain.rate != nullptr;
    const Real rain_scale = rain.scale;
    const int rain_comp = rain.comp;
    const Real capacity = prm.capacity;

    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum,
              ReduceOpMax, ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<Real, Real, Real, Real, Real, Real, Real, Long, Long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    // The update is in place and pointwise in (i, j): the tiles partition the valid
    // boxes, so each column is visited once.
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_water[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        Array4<Real>       wr  = m_water[lev]->array(mfi);
        Array4<Real>       tot = m_totals[lev]->array(mfi);
        Array4<Real>       out = m_soil_water[lev]->array(mfi);
        Array4<const Real> sh  = m_share[lev]->const_array(mfi);
        Array4<const Real> le  = lh.const_array(mfi);
        Array4<const Real> vg  = veg.const_array(mfi);
        Array4<const Real> pr  = has_rain ? rain.rate->const_array(mfi) : Array4<const Real>{};
        const bool has_foot = footprint != nullptr;
        Array4<const Real> foot = has_foot ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            const bool on_water = mask.water(i, j);
            if ((has_foot && foot(i, j, k) > Real(0.5)) || on_water) {
                // A building's footprint and a water column have no leaves: the water the
                // start gave them is dropped. Neither hands the soil anything: the balance
                // and the hydrology skip both.
                wr(i, j, k) = Real(0.0);
                out(i, j, k, Throughfall) = Real(0.0);
                out(i, j, k, FromLeaves) = Real(0.0);
                return {Real(0.), Real(0.), Real(0.), Real(0.), Real(0.), Real(0.), Real(0.),
                        Long(0), Long(0)};
            }
            Real p = has_rain ? pr(i, j, k, rain_comp) * rain_scale : Real(0.0);
            if (!amrex::Math::isfinite(p)) { p = Real(0.0); }
            // E_r: the leaves' share of the vapor flux the balance holds, and the part
            // of their flux the share does not carry (where it cancels the soil's).
            Real leaf_share = sh(i, j, k, erf_surface_moisture::LeavesShare);
            if (!amrex::Math::isfinite(leaf_share)) { leaf_share = Real(0.0); }
            Real leaf_rest = sh(i, j, k, erf_surface_moisture::LeavesRemainder);
            if (!amrex::Math::isfinite(leaf_rest)) { leaf_rest = Real(0.0); }
            Real e_r = leaf_share * le(i, j, k) / L_v + leaf_rest;
            if (!amrex::Math::isfinite(e_r)) { e_r = Real(0.0); }

            const Real f_veg = vg(i, j, k, veg_comp);
            const Real w_max = force_restore_canopy_water_capacity(capacity, f_veg, lai);
            const Real w_old = wr(i, j, k);
            const bool bad_in = !amrex::Math::isfinite(w_old) || w_old < Real(0.0);
            Real w = w_old;
            const ForceRestoreCanopyWaterFluxes f =
                force_restore_canopy_water_step(w, w_max, f_veg, p, e_r, dt);
            wr(i, j, k) = w;
            out(i, j, k, Throughfall) = f.throughfall;
            out(i, j, k, FromLeaves) = f.evaporated - f.dew;

            tot(i, j, k, Intercepted) += f.intercepted;
            tot(i, j, k, Dew)         += f.dew;
            tot(i, j, k, Evaporated)  += f.evaporated;
            tot(i, j, k, Drip)        += f.drip;

            const Real residual = bad_in ? Real(0.0)
                : amrex::Math::abs((w - w_old) - (f.intercepted + f.dew - f.evaporated - f.drip));
            const bool bad = bad_in || !amrex::Math::isfinite(w) || w < Real(0.0);
            return {f.intercepted, f.dew, f.evaporated, f.drip, f.shortfall, w, residual,
                    Long(1), bad ? Long(1) : Long(0)};
        });
    }

    ReduceTuple h = reduce_data.value(reduce_op);
    Real s[6] = {amrex::get<0>(h), amrex::get<1>(h), amrex::get<2>(h), amrex::get<3>(h),
                 amrex::get<4>(h), amrex::get<5>(h)};
    Real rmax = amrex::get<6>(h);
    Long n[2] = {amrex::get<7>(h), amrex::get<8>(h)};
    // Only the count of bad columns decides anything (the caller stops on it): without
    // the log it is the one collective of the step.
    if (with_sums) {
        ParallelDescriptor::ReduceRealSum(s, 6);
        ParallelDescriptor::ReduceRealMax(rmax);
        ParallelDescriptor::ReduceLongSum(n, 2);
    } else {
        ParallelDescriptor::ReduceLongSum(n[1]);
    }
    sums.intercepted = s[0]; sums.dew = s[1]; sums.evaporated = s[2]; sums.drip = s[3];
    sums.shortfall = s[4]; sums.water = s[5]; sums.max_residual = rmax;
    sums.columns = n[0]; sums.bad_columns = n[1];
    return sums;
}

void
ForceRestoreCanopyWater::write_checkpoint (int lev, const std::string& checkpointname) const
{
    if (!defined(lev)) { return; }
    VisMF::Write(*m_water[lev],
                 MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_CanopyWater"));
    VisMF::Write(*m_totals[lev],
                 MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_CanopyWaterTotals"));
}

void
ForceRestoreCanopyWater::read_checkpoint (int lev, const std::string& restart_chkfile,
                                          const Periodicity& period)
{
    const std::string water_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_CanopyWater");
    if (!defined(lev)) {
        // A restart without the reservoir from a run that had it: its water is not carried.
        // Said once, at the first level that holds the file.
        if (!m_noted_dropped && erf_checkpoint::file_exists_on_io(water_name + "_H")) {
            m_noted_dropped = true;
            amrex::Print() << "NOTE: the checkpoint holds force-restore canopy water, and this "
                           << "run has erf.radiation.seb_canopy_interception = false: the "
                           << "water on the leaves is dropped.\n";
        }
        return;
    }
    const std::string totals_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_CanopyWaterTotals");
    const bool has_water = erf_checkpoint::file_exists_on_io(water_name + "_H");
    const bool has_totals = erf_checkpoint::file_exists_on_io(totals_name + "_H");
    // A checkpoint written without the reservoir: the leaves start from the input.
    if (!has_water && !has_totals) {
        // Once, at the first level without them: level 0 of a checkpoint written
        // without the reservoir, or a finer level the checkpoint's run did not hold them on.
        if (!m_noted_missing) {
            m_noted_missing = true;
            amrex::Print() << "NOTE: the checkpoint has no force-restore canopy water at level "
                           << lev << "; from that level on the leaves start from "
                           << "erf.radiation.seb_canopy_water_initial_kg_m2, and the "
                           << "canopy water totals restart from zero.\n";
        }
        return;
    }
    // One file without the other is not a checkpoint without the reservoir: starting the
    // leaves from the input here would drop the water the run had.
    if (has_water != has_totals) {
        amrex::Abort("The checkpoint " + restart_chkfile + " holds the force-restore canopy water file " +
                     (has_water ? water_name : totals_name) + " but not " +
                     (has_water ? totals_name : water_name) + ": the checkpoint is incomplete");
    }
    erf_checkpoint::read_checkpoint_multifab(*m_water[lev], water_name, 0, 0, 1,
                                             m_water[lev]->nGrowVect(), true, period);
    erf_checkpoint::read_checkpoint_multifab(*m_totals[lev], totals_name, 0, 0, NumTotals,
                                             m_totals[lev]->nGrowVect(), true, period);
}
