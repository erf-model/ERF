#include <ERF_ForceRestoreSoilIceState.H>

#include <limits>

#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Reduce.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>
#include <AMReX_MultiFabUtil.H>  // amrex::cast, used by ERF_ReadCheckpointMF.H
#include <AMReX_iMultiFab.H>

#include <ERF_NoahMPSoilTable.H>         // noahmp_soil_heat_capacity
#include <ERF_RadStruct.H>
#include <ERF_SEBLandMask.H>
#include <ERF_ReadCheckpointMF.H>

using namespace amrex;

ForceRestoreSoilIceParams
ForceRestoreSoilIce::params (const RadChoice& rc)
{
    ForceRestoreSoilIceParams p;
    p.d_s    = rc.seb_moisture_layer_depth_m;
    p.d_2    = rc.seb_deep_layer_depth_m;
    p.w_sat  = rc.seb_soil_porosity;
    p.c_s    = rc.seb_surface_heat_capacity;
    p.c_ice  = force_restore_soil_ice_inertia(rc.seb_restore_timescale_s);
    p.c_soil = noahmp_soil_heat_capacity;
    p.lai    = (rc.seb_vegetation_type != 0) ? rc.seb_leaf_area_index : Real(0.0);
    p.w_crn  = rc.seb_snow_critical_swe_kg_m2;
    return p;
}

void
ForceRestoreSoilIce::resize (int nlevs_max)
{
    m_ice.resize(nlevs_max);
    m_totals.resize(nlevs_max);
}

void
ForceRestoreSoilIce::define_level (int lev, const RadChoice& rc, const BoxArray& ba2d,
                                   const DistributionMapping& dm, const IntVect& ng)
{
    if (!rc.seb_soil_freezing_enable) { return; }
    m_ice[lev]    = std::make_unique<MultiFab>(ba2d, dm, NumLayers, ng);
    m_totals[lev] = std::make_unique<MultiFab>(ba2d, dm, NumTotals, ng);
    m_ice[lev]->setVal(rc.seb_soil_ice_sfc_default, Surface, 1, ng);
    m_ice[lev]->setVal(rc.seb_soil_ice_deep_default, Deep, 1, ng);
    m_totals[lev]->setVal(0.0);
}

ForceRestoreSoilIce::StepSums
ForceRestoreSoilIce::step (int lev, MultiFab& t_s, MultiFab& t_deep, MultiFab& q_s,
                           MultiFab& q_deep, const MultiFab* swe, const MultiFab* veg,
                           int veg_comp, const MultiFab* footprint,
                           const MultiFab* c_surface, Real dt,
                           const ForceRestoreSoilIceParams& prm,
                           Real& t_s_sum_local, Real& t_s_max_local,
                           Real& q_s_sum_local, Real& q_s_max_local,
                           const iMultiFab* land_mask)
{
    StepSums sums;
    t_s_sum_local = Real(0.0);
    t_s_max_local = std::numeric_limits<Real>::lowest();
    q_s_sum_local = Real(0.0);
    q_s_max_local = std::numeric_limits<Real>::lowest();
    if (!defined(lev)) { return sums; }
    seb_assert_land_mask_layout(land_mask, t_s, "ForceRestoreSoilIce::step");
    for (const MultiFab* mf : {static_cast<const MultiFab*>(&t_s),
                               static_cast<const MultiFab*>(&t_deep),
                               static_cast<const MultiFab*>(&q_s),
                               static_cast<const MultiFab*>(&q_deep), swe, veg, footprint,
                               c_surface}) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            mf == nullptr || (mf->boxArray() == m_ice[lev]->boxArray() &&
                              mf->DistributionMap() == m_ice[lev]->DistributionMap()),
            "ForceRestoreSoilIce::step: a field is not on the layout of the soil ice");
    }

    const Real mass_s = rhor * prm.d_s;                 // kg/m^2 per unit of w_sf and q_s
    const Real mass_p = rhor * (prm.d_2 - prm.d_s);     // kg/m^2 per unit of w_pf
    const Real mass_2 = rhor * prm.d_2;                 // kg/m^2 per unit of q_deep

    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum,
              ReduceOpMax, ReduceOpMax, ReduceOpSum, ReduceOpSum,
              ReduceOpSum, ReduceOpMax, ReduceOpSum, ReduceOpMax> reduce_op;
    ReduceData<Real, Real, Real, Real, Real, Real, Real, Real, Long, Long,
               Real, Real, Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    // The update is in place and pointwise in (i, j): the tiles partition the valid
    // boxes, so each column is visited once.
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_ice[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        Array4<Real> ts  = t_s.array(mfi);
        Array4<Real> td  = t_deep.array(mfi);
        Array4<Real> qs  = q_s.array(mfi);
        Array4<Real> qd  = q_deep.array(mfi);
        Array4<Real> wf  = m_ice[lev]->array(mfi);
        Array4<Real> tot = m_totals[lev]->array(mfi);
        const bool has_swe = swe != nullptr;
        Array4<const Real> wn = has_swe ? swe->const_array(mfi) : Array4<const Real>{};
        const bool has_veg = veg != nullptr;
        Array4<const Real> vg = has_veg ? veg->const_array(mfi) : Array4<const Real>{};
        const bool has_foot = footprint != nullptr;
        Array4<const Real> foot = has_foot ? footprint->const_array(mfi) : Array4<const Real>{};
        // The heat capacity of the surface the balance used (B00 Eq. 1), or C_s.
        const bool has_c = c_surface != nullptr;
        Array4<const Real> cs = has_c ? c_surface->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            constexpr Real lowest = std::numeric_limits<Real>::lowest();
            const bool on_water = mask.water(i, j);
            if ((has_foot && foot(i, j, k) > Real(0.5)) || on_water) {
                // A building's footprint keeps its state, as in the balance. A water column
                // holds no soil: the initial ice is taken off.
                if (on_water) {
                    wf(i, j, k, Surface) = Real(0.0);
                    wf(i, j, k, Deep) = Real(0.0);
                }
                return {Real(0.), Real(0.), Real(0.), Real(0.), Real(0.), Real(0.),
                        Real(0.), Real(0.), Long(0), Long(0), Real(0.), lowest,
                        Real(0.), lowest};
            }
            const Real t_s_old = ts(i, j, k), t_d_old = td(i, j, k);
            const Real q_s_old = qs(i, j, k), q_d_old = qd(i, j, k);
            const Real w_sf_old = wf(i, j, k, Surface), w_pf_old = wf(i, j, k, Deep);
            Real t_s_c = t_s_old, t_d_c = t_d_old, q_s_c = q_s_old, q_d_c = q_d_old;
            Real w_sf_c = w_sf_old, w_pf_c = w_pf_old;
            const Real w_n = has_swe ? wn(i, j, k) : Real(0.0);
            const Real veg_c = has_veg ? vg(i, j, k, veg_comp) : Real(0.0);
            const Real c_t = has_c ? cs(i, j, k) : prm.c_s;
            const ForceRestoreSoilIceFluxes f = force_restore_soil_ice_step(
                t_s_c, t_d_c, q_s_c, q_d_c, w_sf_c, w_pf_c, w_n, veg_c, c_t, dt, prm);
            ts(i, j, k) = t_s_c;
            td(i, j, k) = t_d_c;
            qs(i, j, k) = q_s_c;
            qd(i, j, k) = q_d_c;
            wf(i, j, k, Surface) = w_sf_c;
            wf(i, j, k, Deep) = w_pf_c;

            tot(i, j, k, SurfaceFreeze) += f.sfc_freeze;
            tot(i, j, k, SurfaceMelt)   += f.sfc_melt;
            tot(i, j, k, DeepFreeze)    += f.deep_freeze;
            tot(i, j, k, DeepMelt)      += f.deep_melt;

            // Each layer's water and heat budget, which close to round-off.
            const Real net_s = f.sfc_freeze - f.sfc_melt;
            const Real net_p = f.deep_freeze - f.deep_melt;
            const Real res_w = amrex::max(
                amrex::max(amrex::Math::abs(mass_s * (w_sf_c - w_sf_old) - net_s),
                           amrex::Math::abs(mass_s * (q_s_c - q_s_old) + net_s)),
                amrex::max(amrex::Math::abs(mass_p * (w_pf_c - w_pf_old) - net_p),
                           amrex::Math::abs(mass_2 * (q_d_c - q_d_old) + net_p)));
            const Real res_h = amrex::max(
                amrex::Math::abs(c_t * (t_s_c - t_s_old) - lat_ice * net_s),
                amrex::Math::abs(prm.c_s * (t_d_c - t_d_old) - lat_ice * net_p));
            const bool bad = !amrex::Math::isfinite(t_s_old) || !amrex::Math::isfinite(t_d_old) ||
                             !amrex::Math::isfinite(q_s_old) || !amrex::Math::isfinite(q_d_old) ||
                             !amrex::Math::isfinite(w_sf_old) || !amrex::Math::isfinite(w_pf_old) ||
                             !amrex::Math::isfinite(c_t) || !(c_t > Real(0.0)) ||
                             w_sf_old < Real(0.0) || w_pf_old < Real(0.0) ||
                             !amrex::Math::isfinite(t_s_c) || !amrex::Math::isfinite(t_d_c) ||
                             !amrex::Math::isfinite(q_s_c) || !amrex::Math::isfinite(q_d_c) ||
                             !amrex::Math::isfinite(w_sf_c) || !amrex::Math::isfinite(w_pf_c) ||
                             w_sf_c < Real(0.0) || w_pf_c < Real(0.0);
            return {f.sfc_freeze, f.sfc_melt, f.deep_freeze, f.deep_melt,
                    mass_s * w_sf_c, mass_p * w_pf_c, res_w, res_h, Long(1),
                    bad ? Long(1) : Long(0), t_s_c, amrex::Math::abs(t_s_c),
                    q_s_c, amrex::Math::abs(q_s_c)};
        });
    }

    ReduceTuple h = reduce_data.value(reduce_op);
    Real s[6] = {amrex::get<0>(h), amrex::get<1>(h), amrex::get<2>(h), amrex::get<3>(h),
                 amrex::get<4>(h), amrex::get<5>(h)};
    Real r[2] = {amrex::get<6>(h), amrex::get<7>(h)};
    Long counts[2] = {amrex::get<8>(h), amrex::get<9>(h)};
    t_s_sum_local = amrex::get<10>(h);
    t_s_max_local = amrex::get<11>(h);
    q_s_sum_local = amrex::get<12>(h);
    q_s_max_local = amrex::get<13>(h);
    ParallelDescriptor::ReduceRealSum(s, 6);
    ParallelDescriptor::ReduceRealMax(r, 2);
    ParallelDescriptor::ReduceLongSum(counts, 2);
    sums.sfc_freeze = s[0]; sums.sfc_melt = s[1]; sums.deep_freeze = s[2]; sums.deep_melt = s[3];
    sums.sfc_ice = s[4]; sums.deep_ice = s[5];
    sums.max_water_residual = r[0]; sums.max_heat_residual = r[1];
    sums.columns = counts[0]; sums.bad_columns = counts[1];
    return sums;
}

void
ForceRestoreSoilIce::write_checkpoint (int lev, const std::string& checkpointname) const
{
    if (!defined(lev)) { return; }
    VisMF::Write(*m_ice[lev],
                 MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_SoilIce"));
    VisMF::Write(*m_totals[lev],
                 MultiFabFileFullPrefix(lev, checkpointname, "Level_", "TwoStream_SoilIceTotals"));
}

void
ForceRestoreSoilIce::read_checkpoint (int lev, const std::string& restart_chkfile,
                                      const Periodicity& period)
{
    const std::string ice_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_SoilIce");
    if (!defined(lev)) {
        // A restart without soil freezing from a run that had it: the ice is not carried.
        if (lev == 0 && erf_checkpoint::file_exists_on_io(ice_name + "_H")) {
            amrex::Print() << "NOTE: the checkpoint holds force-restore soil ice, and this run "
                           << "has erf.radiation.seb_soil_freezing_enable = false: the ice is "
                           << "dropped, with the water it held.\n";
        }
        return;
    }
    const std::string totals_name =
        MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "TwoStream_SoilIceTotals");
    const bool has_ice = erf_checkpoint::file_exists_on_io(ice_name + "_H");
    const bool has_totals = erf_checkpoint::file_exists_on_io(totals_name + "_H");
    // A checkpoint written without soil freezing has no soil ice: it starts from the inputs.
    if (!has_ice && !has_totals) {
        // Once, not per level.
        if (lev == 0) {
            amrex::Print() << "NOTE: the checkpoint has no force-restore soil ice; it starts "
                           << "from erf.radiation.seb_soil_ice_sfc_default and "
                           << "seb_soil_ice_deep_default, and the soil ice totals restart "
                           << "from zero.\n";
        }
        return;
    }
    // One file without the other is not a checkpoint without soil freezing: starting the
    // ice from the inputs here would drop the ice the run had.
    if (has_ice != has_totals) {
        amrex::Abort("The checkpoint " + restart_chkfile + " holds the force-restore soil ice file " +
                     (has_ice ? ice_name : totals_name) + " but not " +
                     (has_ice ? totals_name : ice_name) + ": the checkpoint is incomplete");
    }
    erf_checkpoint::read_checkpoint_multifab(*m_ice[lev], ice_name, 0, 0, NumLayers,
                                             m_ice[lev]->nGrowVect(), true, period);
    erf_checkpoint::read_checkpoint_multifab(*m_totals[lev], totals_name, 0, 0, NumTotals,
                                             m_totals[lev]->nGrowVect(), true, period);
}
