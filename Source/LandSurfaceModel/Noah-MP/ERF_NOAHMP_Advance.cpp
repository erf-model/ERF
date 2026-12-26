/*
 * Per-step ERF <-> Noah-MP state exchange: Advance_With_State drives the box loop
 * via interp_from_lev0/time_to_fire/stage_forcing/read_results. Mechanical
 * host<->NoahmpIO copies come from the X-macros in ERF_NOAHMP_Fields.H.
 */

#include <algorithm>
#include <atomic>
#include <iostream>
#include <cmath>
#include <limits>
#include <thread>
#include <vector>

#include <AMReX_BLProfiler.H>
#include <AMReX_Print.H>

#include "ERF_NOAHMP.H"
#include "ERF_Constants.H"
#include "ERF_EOS.H"
#include "ERF_NOAHMP_LevelDriver.H"
#include "ERF_NOAHMP_ResultPolicy.H"
#include "ERF_TypedInterp.H"
#include "ERF_TerrainMetrics.H"

using namespace amrex;

namespace {
// The cell types Noah-MP interpolates by (interp_by_type_packed): a cell holds a valid value
// or the lsm_undefined sentinel. Only their being distinct matters.
namespace NoahInterpType {
    constexpr Real valid     = 0.0;
    constexpr Real undefined = 1.0;
}

// Run f(0) ... f(n-1), each once, on up to nthreads host threads (this one included).
// Host work only: f must not touch the GPU, MPI or AMReX's memory arenas.
template <typename F>
void
run_on_host_threads (const int n, const int nthreads, const F& f)
{
    std::atomic<int> next{0};
    auto work = [&] () { for (int m = next++; m < n; m = next++) { f(m); } };
    std::vector<std::thread> helpers;
    for (int t = 1; t < std::min(n, nthreads); ++t) { helpers.emplace_back(work); }
    work();
    for (auto& h : helpers) { h.join(); }
}
} // namespace

// ---------------------------------------------------------------------------
//  Fine-level interpolation (no per-level NetCDF land file)
// ---------------------------------------------------------------------------
void
NOAHMP::interp_from_lev0 (const int& lev,
                          MultiFab& cons_in,
                          const int& nstep)
{
    amrex::ignore_unused(cons_in);

    Print () << "Noah-MP interpolation at level " << lev << " started at time step: " << nstep+1 << std::endl;
    m_updated = true;

    //
    // These fields have no vertical extent: Init collapses them to a single z index at
    // every level and carries the soil profile in components rather than in cells, so
    // there is nothing in the vertical for the interpolation to do.  It must therefore be
    // handed a ratio of 1 in z even when the levels really are refined in the vertical --
    // a ratio greater than 1 makes the interpolater ask for a layer of coarse ghost cells
    // in z that these MultiFabs do not, and cannot, carry.
    //
    // NOTE: m_refRatio is the ratio between level 0 and this level, which is what we need
    //       since we interpolate from level 0 (m_geom0) rather than from the parent.
    //
    const IntVect rr2d(m_refRatio[0], m_refRatio[1], 1);

    // Noah-MP leaves the lsm_undefined sentinel in the cells it does not process (water) --
    // in its results and soil profile and, through SurfaceLayer (#3446), in the level-0 flux.
    // Interpolate valid values from valid neighbors only and the sentinel from sentinel
    // cells only (#4390), as WRF's masked nest interpolation keeps land and water apart: a
    // coastal land cell then takes no slope toward the water, and the sentinel comes through
    // exactly, so consumers keep rejecting it with is_valid_lsm_value. Fields that are valid
    // everywhere (the radiation forcing) are interpolated exactly as cell_cons_interp does.
    //
    // The data and fluxes are packed into one MultiFab per level (data first, then fluxes)
    // so the coarse-to-fine ParallelCopy inside the interpolation runs once, not once per
    // field.  Every field of a level shares one BoxArray and DistributionMapping (Init).
    const int ndata = m_lsm_data_size;
    const int nflux = m_lsm_flux_size;
    const int ntot  = ndata + nflux;

    auto fine_mf = [&] (int n) -> MultiFab& {
        return (n < ndata) ? *lsm_fab_data[n] : *lsm_fab_flux[n-ndata];
    };
    auto lev0_mf = [&] (int n) -> const MultiFab& {
        return (n < ndata) ? *lsm_lev0_data[n] : *lsm_lev0_flux[n-ndata];
    };

    // Each pack holds the ntot fields and then their ntot types (interp_by_type_packed)
    const MultiFab& f0 = fine_mf(0);
    const MultiFab& c0 = lev0_mf(0);
    MultiFab fine_pack(f0.boxArray(), f0.DistributionMap(), 2*ntot, f0.nGrowVect());
    MultiFab lev0_pack(c0.boxArray(), c0.DistributionMap(), 2*ntot, c0.nGrowVect());
    for (int n(0); n<ntot; ++n) {
        AMREX_ALWAYS_ASSERT(fine_mf(n).boxArray() == f0.boxArray() &&
                            fine_mf(n).DistributionMap() == f0.DistributionMap() &&
                            fine_mf(n).nGrowVect() == f0.nGrowVect());
        AMREX_ALWAYS_ASSERT(lev0_mf(n).boxArray() == c0.boxArray() &&
                            lev0_mf(n).DistributionMap() == c0.DistributionMap() &&
                            lev0_mf(n).nGrowVect() == c0.nGrowVect());
        // The fine ghost cells outside the domain are not interpolated and keep these values
        MultiFab::Copy(fine_pack, fine_mf(n), 0, n, 1, f0.nGrowVect());
        MultiFab::Copy(lev0_pack, lev0_mf(n), 0, n, 1, c0.nGrowVect());
    }

    // The interpolation reads the coarse ghost cells, and level 0 fills only its fluxes'
    // (and only after its driver fires): its data still hold the lsm_undefined of Init
    // there, which would read as water along every level-0 box boundary.  Fill them all
    // here, in one exchange, without touching level 0's own fields.
    lev0_pack.FillBoundary(0, ntot, m_geom0.periodicity());

    // The type of field n, per cell
    for (MFIter mfi(lev0_pack, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& gbx = mfi.growntilebox();
        const auto p = lev0_pack.array(mfi);
        ParallelFor(gbx, ntot, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            p(i,j,k,ntot+n) = is_valid_lsm_value(p(i,j,k,n)) ? NoahInterpType::valid
                                                             : NoahInterpType::undefined;
        });
    }

    interp_by_type_packed(fine_pack, lev0_pack, ntot, m_geom0, m_geom, rr2d,
                             m_domain_bcs_type[BCVars::cons_bc]);

    for (int n(0); n<ntot; ++n) {
        MultiFab::Copy(fine_mf(n), fine_pack, n, 0, 1, f0.nGrowVect());
    }
    Print () << "Noah-MP interpolation at level " << lev << " completed" << std::endl;
}

// ---------------------------------------------------------------------------
//  Subcycling gate. Uses the broadcast class members so every rank (including
//  land-free ones) decides identically and enters FillBoundary collectively.
//  The counter is advanced by the caller once the blocks have consumed it.
// ---------------------------------------------------------------------------
bool
NOAHMP::time_to_fire (const Real& elapsed_time)
{
    // ITIMESTEP starts at one when this level is made from its WRF input file.
    // Convert ERF's global elapsed clock to time since that file's timestamp.
    if (!noahmp_land_step_due(static_cast<double>(elapsed_time), m_time_origin,
                              m_itimestep, static_cast<double>(m_dtbl))) {
        m_updated = false;
        return false;
    }

    m_updated = true;
    return true;
}

// ---------------------------------------------------------------------------
//  Steps 1-3: ERF forcing -> pinned input buffer -> NoahmpIO arrays
// ---------------------------------------------------------------------------
void
NOAHMP::stage_forcing (const MFIter& mfi,
                       const erf_noahmp::NoahmpBlockViews& blk,
                       const Box& bx,
                       const int& klo,
                       const int& lev,
                       const bool is_moist,
                       MultiFab& cons_in,
                       MultiFab& xvel_in,
                       MultiFab& yvel_in,
                       MultiFab* z_nd,
                       const erf_noahmp::PrecipSlots& precip,
                       Vector<erf_noahmp::ClampedPrecipCell>& clamped_cells,
                       Vector<erf_noahmp::InvariantPrecipCell>& invariant_cells)
{
    NoahmpIO_type* noahmpio = blk.io;

    const Array4<const Real>& U_PHY  = xvel_in.const_array(mfi);
    const Array4<const Real>& V_PHY  = yvel_in.const_array(mfi);
    const Array4<const Real>& CONS   = cons_in.const_array(mfi);

    const Array4<const Real> z_nd_arr = (z_nd) ? z_nd->const_array(mfi) :
                                                 Array4<const Real> {};

    // Forcing pulled from the coupling data fields
    const Array4<const Real>& SWDOWN = lsm_fab_data[LsmData_NOAHMP::sw_flux_dn]->const_array(mfi);
    const Array4<const Real>& GLW    = lsm_fab_data[LsmData_NOAHMP::lw_flux_dn]->const_array(mfi);
    const Array4<const Real>& COSZEN = lsm_fab_data[LsmData_NOAHMP::cos_zenith_angle]->const_array(mfi);

    // Pinned (host-accessible, GPU-usable) staging buffer
    Array4<Real> noah_input_arr = blk.input;

    // Per-slot precip views (current + previous snapshot) and their native->kg/m^2
    // factors. Read only inside the device kernel; absent slots guarded by slot_present.
    const bool hp = precip.have_any;
    GpuArray<Array4<const Real>, NoahmpPrecipSlot::NumSlots> accum_now, accum_prv;
    GpuArray<Real, NoahmpPrecipSlot::NumSlots> accum_fac;
    GpuArray<int,  NoahmpPrecipSlot::NumSlots> slot_present;
    for (int s(0); s < NoahmpPrecipSlot::NumSlots; ++s) {
        slot_present[s] = (hp && precip.has[s]) ? 1 : 0;
        accum_fac[s]    = precip.factor[s];
        if (slot_present[s]) {
            accum_now[s] = precip.accum[s]->const_array(mfi);
            accum_prv[s] = m_precip_accum_prev[lev][s]->const_array(mfi);
        }
    }
    const int kklo = klo;

    // Only boxes at the ground get here, so z_nd_arr also serves as the ground heights

    // (1) Stage ERF forcing into the pinned buffer (device).
    Real zref_default = noahmpio->ZLVL;
    ParallelFor(bx, [=,zero_d=zero] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real qv = (is_moist) ? CONS(i,j,k,RhoQ1_comp)/CONS(i,j,k,Rho_comp) : zero_d;
        noah_input_arr(i,j,0,NoahmpInputComp::u_phy)   = myhalf*(U_PHY(i,j,k)+U_PHY(i+1,j,k));
        noah_input_arr(i,j,0,NoahmpInputComp::v_phy)   = myhalf*(V_PHY(i,j,k)+V_PHY(i  ,j+1,k));
        noah_input_arr(i,j,0,NoahmpInputComp::t_phy)   = getTgivenRandRTh(CONS(i,j,k,Rho_comp),CONS(i,j,k,RhoTheta_comp),qv);
        noah_input_arr(i,j,0,NoahmpInputComp::qv_curr) = qv;
        noah_input_arr(i,j,0,NoahmpInputComp::p8w)     = getPgivenRTh(CONS(i,j,k,RhoTheta_comp),qv);
        noah_input_arr(i,j,0,NoahmpInputComp::dz8w)    = two * ((z_nd_arr) ? Compute_Zrel_AtCellCenter(i,j,kklo,z_nd_arr,z_nd_arr) : zref_default);
        // The radiation inputs come from whichever radiation model writes them, and
        // NOAHMP::Init setVal'd every lsm_fab_data to lsm_undefined (1e150 in double,
        // 1e18 in single). A model that does not write them -- erf.radiation_model unset,
        // or a model whose radiation -> land direction is not wired -- therefore leaves
        // the sentinel here, and taking it raw had Noah-MP integrating on ~2e149 W/m^2 of
        // shortwave while the run exited 0.
        //
        // Apply the shared validity test (is_valid_lsm_value in ERF_Constants.H, the
        // same test RRTMGP applies to its own LSM inputs) and fall back to zero, which
        // is what "no radiation reaching the surface" physically means.
        {
            const Real sw_in = SWDOWN(i,j,0);
            const Real lw_in = GLW(i,j,0);
            const Real cz_in = COSZEN(i,j,0);
            noah_input_arr(i,j,0,NoahmpInputComp::swdown) = is_valid_lsm_value(sw_in) ? sw_in : zero_d;
            noah_input_arr(i,j,0,NoahmpInputComp::glw)    = is_valid_lsm_value(lw_in) ? lw_in : zero_d;
            noah_input_arr(i,j,0,NoahmpInputComp::coszen) = is_valid_lsm_value(cz_in) ? cz_in : zero_d;
        }

        // RAW water-equivalent interval precip [mm]: per slot d = max(0, (now-prev)
        // * native_to_kg_m2). Host applies the guard and derives SR / MP_RAINNC.
        Real drain = zero_d, dsnow = zero_d, dgraup = zero_d;
        if (hp) {
            Real dd[NoahmpPrecipSlot::NumSlots];
            for (int s(0); s < NoahmpPrecipSlot::NumSlots; ++s) {
                dd[s] = slot_present[s]
                    ? amrex::max(zero_d, (accum_now[s](i,j,kklo) - accum_prv[s](i,j,kklo)) * accum_fac[s])
                    : zero_d;
            }
            // Hail is folded into MP_GRAUP (no ERF scheme fills the hail slot
            // today); to feed it separately, stage dd[hail] into MP_HAIL instead.
            dsnow  = dd[NoahmpPrecipSlot::snow];
            dgraup = dd[NoahmpPrecipSlot::graupel] + dd[NoahmpPrecipSlot::hail];
            const Real dfroz = dsnow + dgraup;
            // Total: scheme's `total` slot, else rain + frozen.
            drain = slot_present[NoahmpPrecipSlot::total]
                  ? dd[NoahmpPrecipSlot::total]
                  : (dd[NoahmpPrecipSlot::rain] + dfroz);
        }
        noah_input_arr(i,j,0,NoahmpInputComp::rainbl)   = drain;
        noah_input_arr(i,j,0,NoahmpInputComp::mp_snow)  = dsnow;
        noah_input_arr(i,j,0,NoahmpInputComp::mp_graup) = dgraup;
    });

    // (2) Wait for the kernel before host access.
    Gpu::streamSynchronize();

    // (3) Copy pinned staged data to NoahmpIO on the host (3D members take the k/j
    // transpose (i,1,j), 2D take (i,j)); precip is derived below.
    LoopOnCpu(bx, [&,zero_d=zero,one_d=one,lsm_max_precip_interval_d=lsm_max_precip_interval]
                      (int i, int j, int ) noexcept
    {
#define NOAHMP_STAGE_IN_3D(comp,member) noahmpio->member(i,1,j) = noah_input_arr(i,j,0,NoahmpInputComp::comp);
#define NOAHMP_STAGE_IN_2D(comp,member) noahmpio->member(i,j)   = noah_input_arr(i,j,0,NoahmpInputComp::comp);
        NOAHMP_INPUT_3D_FIELDS(NOAHMP_STAGE_IN_3D)
        NOAHMP_INPUT_2D_FIELDS(NOAHMP_STAGE_IN_2D)
#undef NOAHMP_STAGE_IN_3D
#undef NOAHMP_STAGE_IN_2D
        // Guard the RAW total, then derive SR / MP_RAINNC. Clamped cells are
        // reported after the box loop (never silent).
        Real dsnow_h  = noah_input_arr(i,j,0,NoahmpInputComp::mp_snow);
        Real dgraup_h = noah_input_arr(i,j,0,NoahmpInputComp::mp_graup);
        Real drain_h  = noah_input_arr(i,j,0,NoahmpInputComp::rainbl);
        if (drain_h > lsm_max_precip_interval_d) {
            clamped_cells.push_back(erf_noahmp::ClampedPrecipCell{i, j, drain_h});
            drain_h = lsm_max_precip_interval_d;
        }
        // Frozen/total invariant: MP_SNOW+MP_GRAUP are subsets of MP_RAINNC; if
        // their sum exceeds it, rescale the frozen components down and record the cell.
        Real dfroz_h = dsnow_h + dgraup_h;
        const Real inv_tol = Real(1.0e-6) * (one_d + drain_h);
        if (dfroz_h > drain_h + inv_tol) {
            invariant_cells.push_back(erf_noahmp::InvariantPrecipCell{i, j, dfroz_h, drain_h});
            if (dfroz_h > zero_d) {
                const Real scale = drain_h / dfroz_h;   // <= 1
                dsnow_h  *= scale;
                dgraup_h *= scale;
                dfroz_h   = dsnow_h + dgraup_h;         // == drain_h (to round-off)
            }
        }
        noahmpio->RAINBL(i,j)    = drain_h;                                       // [mm]
        noahmpio->SR(i,j)        = (drain_h > zero_d) ? amrex::min(one_d, dfroz_h/drain_h) : zero_d; // [-]
        noahmpio->MP_RAINNC(i,j) = drain_h;                                       // [mm]
        noahmpio->MP_SNOW(i,j)   = dsnow_h;                                       // [mm]
        noahmpio->MP_GRAUP(i,j)  = dgraup_h;                                      // [mm] (includes folded hail)
        // 0 = "no hail" (a real value, not a sentinel; lsm_undefined would corrupt opt_snf=4)
        noahmpio->MP_HAIL(i,j)   = zero_d;                                        // [mm]
    });
}

// ---------------------------------------------------------------------------
//  Steps 5-6: NoahmpIO results -> pinned output buffer -> ERF coupling fields
// ---------------------------------------------------------------------------
void
NOAHMP::read_results (const MFIter& mfi,
                      const erf_noahmp::NoahmpBlockViews& blk,
                      const Box& bx,
                      const Box& gbx,
                      MultiFab& cons_in)
{
    NoahmpIO_type* noahmpio = blk.io;

    // For limiting when populating ghost cells
    int i_lo = bx.smallEnd(0); int i_hi = bx.bigEnd(0);
    int j_lo = bx.smallEnd(1); int j_hi = bx.bigEnd(1);

    const Array4<const Real>& CONS = cons_in.const_array(mfi);

    // Mechanical result destinations (RRTMGP coupling + return-term diagnostics),
    // bound from NOAHMP_RESULT_FIELDS to stay in sync with the scatter below.
#define NOAHMP_BIND_RESULT(alias,lsm,out) Array4<Real> alias = lsm_fab_data[LsmData_NOAHMP::lsm]->array(mfi);
    NOAHMP_RESULT_FIELDS(NOAHMP_BIND_RESULT)
#undef NOAHMP_BIND_RESULT
    // Sentinels (this core does not compute them; always lsm_undefined below).
    Array4<Real> SMSTAV_o    = lsm_fab_data[LsmData_NOAHMP::smstav]->array(mfi);
    Array4<Real> SMSTOT_o    = lsm_fab_data[LsmData_NOAHMP::smstot]->array(mfi);

    // Per-layer soil output fabs (3 groups x m_nsoil) in a device-visible vector so
    // the scatter loops over any NSOIL. Layout: g in {0:smois,1:sh2o,2:tslb}, k in [0,nsoil).
    const int nsoil = m_nsoil;
    const int n_soil_fld = m_num_soil_groups*nsoil;
    Gpu::DeviceVector<Array4<Real>> soil_arr_d(n_soil_fld);
    {
        Vector<Array4<Real>> soil_arr_h(n_soil_fld);
        for (int g(0); g < 3; ++g) {
            for (int k(0); k < nsoil; ++k) {
                soil_arr_h[g*nsoil+k] = lsm_fab_data[soil_data_idx(g,k)]->array(mfi);
            }
        }
        Gpu::copyAsync(Gpu::hostToDevice, soil_arr_h.begin(), soil_arr_h.end(), soil_arr_d.begin());
        Gpu::streamSynchronize();
    }
    Array4<Real>* soil_arr = soil_arr_d.data();
    const int soil_out_base = NoahmpOutputComp::NumComps; // soil outputs start here

    // SurfaceLayer flux destinations
    Array4<Real> q_flux_arr    = lsm_fab_flux[LsmFlux_NOAHMP::q_flux]->array(mfi);
    Array4<Real> t_flux_arr    = lsm_fab_flux[LsmFlux_NOAHMP::t_flux]->array(mfi);
    Array4<Real> tau13_arr     = lsm_fab_flux[LsmFlux_NOAHMP::tau13]->array(mfi);
    Array4<Real> tau23_arr     = lsm_fab_flux[LsmFlux_NOAHMP::tau23]->array(mfi);

    Array4<Real> noah_output_arr = blk.output;

    // (5) Copy NoahmpIO results into the pinned output buffer; banded albedos and
    // the soil profile are read explicitly. SMSTAV/SMSTOT are emitted lsm_undefined.
    LoopOnCpu(bx, [&] (int i, int j, int ) noexcept
    {
#define NOAHMP_READ_OUT_2D(comp,member) noah_output_arr(i,j,0,NoahmpOutputComp::comp) = noahmpio->member(i,j);
        NOAHMP_OUTPUT_2D_FIELDS(NOAHMP_READ_OUT_2D)
#undef NOAHMP_READ_OUT_2D
        // Banded radiation reads (VIS=1, NIR=2)
        noah_output_arr(i,j,0,NoahmpOutputComp::albsfcdir_vis) = noahmpio->ALBSFCDIRXY(i,1,j);
        noah_output_arr(i,j,0,NoahmpOutputComp::albsfcdir_nir) = noahmpio->ALBSFCDIRXY(i,2,j);
        noah_output_arr(i,j,0,NoahmpOutputComp::albsfcdif_vis) = noahmpio->ALBSFCDIFXY(i,1,j);
        noah_output_arr(i,j,0,NoahmpOutputComp::albsfcdif_nir) = noahmpio->ALBSFCDIFXY(i,2,j);
        // Soil profile, one 2D component per layer (Fortran layer index is 1-based).
        for (int k(0); k < nsoil; ++k) {
            noah_output_arr(i,j,0,soil_out_base + 0*nsoil + k) = noahmpio->SMOIS(i,k+1,j);
            noah_output_arr(i,j,0,soil_out_base + 1*nsoil + k) = noahmpio->SH2O (i,k+1,j);
            noah_output_arr(i,j,0,soil_out_base + 2*nsoil + k) = noahmpio->TSLB (i,k+1,j);
        }
    });

    // (6) Copy Noahmp results to ERF (device; from pinned buffer): per-field math
    // (flux ÷rho, -9999 fill guard, sentinels, soil loop), deliberately not table-driven.
    ParallelFor(gbx, [=,Cp_d_d=Cp_d,L_v_d=L_v,lsm_undefined_d=lsm_undefined]
                         AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        // Limit indices to the valid box. FillBoundary will pick these up below.
        int ii = std::min(std::max(i,i_lo),i_hi);
        int jj = std::min(std::max(j,j_lo),j_hi);

        // Noah-MP returns -9999 for cells it does not process (sea-ice/open-water);
        // HFX is Noah-MP's processed-cell gate; it is not a statement that
        // every physical output is valid. tau13/tau23 are nodal in xz/yz;
        // the 2D MFs carry 1 ghost cell for averaging.
        const Real hfx_lsm = noah_output_arr(ii,jj,0,NoahmpOutputComp::hfx);
        const noahmp_result_policy::CellPolicy cell_policy(hfx_lsm);
        // Noah-MP returns HFX,LH [W/m2] and TAU [N/m2] (rho included); divide by
        // rho for the kinematic MOST form ERF stores. Exner factor on t_flux is
        // omitted to match WRF (<~1% error near surface, ~6-7% at p~800 hPa).
        const Real rho_l = CONS(ii,jj,k,Rho_comp);
        const auto fluxes = cell_policy.select_fluxes(
            noah_output_arr(ii,jj,0,NoahmpOutputComp::lh),
            noah_output_arr(ii,jj,0,NoahmpOutputComp::tau_ew),
            noah_output_arr(ii,jj,0,NoahmpOutputComp::tau_ns),
            rho_l, Cp_d_d, L_v_d, lsm_undefined_d);
        t_flux_arr(i,j,k) = fluxes.temperature;
        q_flux_arr(i,j,k) = fluxes.mixing_ratio;
        tau13_arr(i,j,k)  = fluxes.tau_ew;
        tau23_arr(i,j,k)  = fluxes.tau_ns;

        // Processed cells retain field-specific validity checks. Unprocessed
        // cells invalidate the complete provider result set.
        if (cell_policy.processed) {
#define NOAHMP_COPY_RESULT(alias,lsm,out)                                      \
        {                                                                       \
            const Real value = noah_output_arr(ii,jj,0,NoahmpOutputComp::out);  \
            alias(i,j,0) = cell_policy.select(                                  \
                value, lsm_undefined_d, NoahmpOutputComp::out);                \
        }
        NOAHMP_RESULT_FIELDS(NOAHMP_COPY_RESULT)
#undef NOAHMP_COPY_RESULT
            // Not computed by this core -> sentinel, not a misleading 0.
            SMSTAV_o(i,j,0) = lsm_undefined_d;
            SMSTOT_o(i,j,0) = lsm_undefined_d;
            for (int s(0); s < n_soil_fld; ++s) {
                const Real value = noah_output_arr(ii,jj,0,soil_out_base + s);
                soil_arr[s](i,j,0) = cell_policy.select(value, lsm_undefined_d, -1);
            }
        } else {
#define NOAHMP_UNDEF_RESULT(alias,lsm,out) alias(i,j,0) = lsm_undefined_d;
            NOAHMP_RESULT_FIELDS(NOAHMP_UNDEF_RESULT)
#undef NOAHMP_UNDEF_RESULT
            SMSTAV_o(i,j,0) = lsm_undefined_d;
            SMSTOT_o(i,j,0) = lsm_undefined_d;
            for (int s(0); s < n_soil_fld; ++s) {
                soil_arr[s](i,j,0) = lsm_undefined_d;
            }
        }
    });
    // The scatter kernel reads soil_arr_d; sync before it is destroyed.
    Gpu::streamSynchronize();
}

// ---------------------------------------------------------------------------
//  The orchestrator
// ---------------------------------------------------------------------------
void
NOAHMP::Advance_With_State (const int& lev,
                            MultiFab& cons_in,
                            MultiFab& xvel_in,
                            MultiFab& yvel_in,
                            MultiFab* /*hfx3_out*/,
                            MultiFab* /*qfx3_out*/,
                            const SurfacePrecipAccumulationSources& precip_sources,
                            const Real& elapsed_time,
                            const Real& dt,
                            const int& nstep,
                            const bool updated_lev0,
                            MultiFab* z_nd)
{
    // The ERF step this level's first Advance call saw: 0 on a run started from
    // scratch, the restart step on a restarted run. The radiation-input check below
    // uses it to tell a coupling that never fires from one that has not fired yet.
    if (m_first_advance_nstep < 0) { m_first_advance_nstep = nstep; }

    if (!m_has_nc_file) {
        // Level 0's data and fluxes change only when its driver fires, which it does in
        // its own advance, before this level's substeps of the same step (nstep is level
        // 0's step).  So interpolate once per such step, and whenever this level's fields
        // or its level-0 pointers have been (re)built.  Radiation also writes its forcing
        // fields at every level; between level-0 land steps this level keeps what its own
        // radiation wrote there, and the next interpolation replaces it with level 0's.
        if (m_interp_pending || (updated_lev0 && nstep != m_interp_nstep)) {
            interp_from_lev0(lev, cons_in, nstep);
            m_interp_pending = false;
            m_interp_nstep   = nstep;
        } else {
            m_updated = false;
        }
    } else {
        // time_to_fire lets Noah-MP advance one NOAH_TIMESTEP per call and fires at most
        // once per ERF step, so an ERF step longer than NOAH_TIMESTEP leaves the land clock
        // further behind the atmosphere's every step: with dt = 7200 s against a 3600 s
        // land step the run completes normally while the land surface advances half as
        // fast. Checked here because this is the first place the real step is known --
        // Init receives a dummy dt of zero.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt <= m_dtbl,
            "Noah-MP: the ERF timestep exceeds the Noah-MP timestep (NOAH_TIMESTEP in "
            "namelist.erf). Noah-MP advances at most one NOAH_TIMESTEP per ERF step, so the "
            "land surface would fall behind the atmosphere; raise NOAH_TIMESTEP or reduce the "
            "ERF timestep.");

        // Gate on the subcycling schedule (identical on every rank).
        if (!time_to_fire(elapsed_time)) { return; }

        Box domain = m_geom.Domain();

        Print () << "Noah-MP driver at level " << lev << " started at time step: " << nstep+1 << std::endl;

        // stage_forcing replaces a radiation input that is not is_valid_lsm_value (still
        // the lsm_undefined sentinel, or non-finite) with zero. Look at what is actually
        // there before the land model integrates on it. On a run started from scratch the
        // radiation model runs before the land model within a step (pre-dycore vs
        // post-step) and RRTMGP always computes on step 0, so the first land step already
        // sees whatever the radiation model is going to supply. On a restarted run that is
        // not so: the fields are part of the LSM checkpoint data, but a regrid at restart
        // rebuilds the level and NOAHMP::Init re-installs the sentinel, and RRTMGP
        // recomputes only on its erf.rad_freq_in_steps schedule -- the sentinel can be
        // legitimate and transient. So keep checking each land step until valid values
        // arrive, and reserve the abort for the case that is certainly broken.
        //
        // What a missing input means depends on the radiation model. RRTMGP writes these
        // fields, and so does TwoStream (every step, for Noah-MP), so with either an input
        // still missing on a run started from scratch is a coupling that never reaches this
        // level, and running on zero would be a 0 K sky (on an idealized grassland patch
        // t_sfc falls about 48 K in one land hour): abort. On a restarted run, warn and
        // integrate on zero until the next radiation update fills the fields. Any other
        // radiation model does not write them, the start-up warning in
        // SolverChoice::init_params has already said so, and zero is the intended
        // fallback: say it once more here, at the level concerned.
        if (!m_checked_radiation_inputs) {
            const std::pair<int, const char*> rad_inputs[] = {
                {LsmData_NOAHMP::sw_flux_dn,       "downwelling shortwave (SWDOWN)"},
                {LsmData_NOAHMP::lw_flux_dn,       "downwelling longwave (GLW)"},
                {LsmData_NOAHMP::cos_zenith_angle, "solar zenith angle (COSZEN)"}};
            std::string invalid;
            for (const auto& [idx, what] : rad_inputs) {
                const MultiFab& mf = *lsm_fab_data[idx];
                // The complement of is_valid_lsm_value over the whole field: max catches
                // the sentinel and +inf, contains_inf catches -inf (which a max test alone
                // passes while stage_forcing zeroes every cell), contains_nan the rest.
                // All three reduce over ranks, so the verdict below is identical on every
                // rank.
                if (mf.max(0) >= lsm_undefined || mf.contains_nan(0, 1) || mf.contains_inf(0, 1)) {
                    invalid += std::string(invalid.empty() ? "" : ", ") + what;
                }
            }
            if (invalid.empty()) {
                m_checked_radiation_inputs = true;
            } else if (m_radiation_feeds_lsm) {
                if (m_first_advance_nstep == 0) {
                    amrex::Abort("Noah-MP at level " + std::to_string(lev) + " found no valid "
                                 + invalid + " although erf.radiation_model = "
                                 + m_radiation_model_name + ", which should supply them before "
                                 "the first land step. Check that the radiation model updates "
                                 "at all (for RRTMGP, erf.rad_freq_in_steps > 0) and that its "
                                 "coupling to the land model reaches this level; running on "
                                 "zero radiation would be a 0 K sky.");
                }
                if (!m_warned_radiation_inputs) {
                    m_warned_radiation_inputs = true;
                    amrex::Print() << "WARNING: Noah-MP at level " << lev << " found no valid "
                                   << invalid << " on its first land step after a restart or "
                                      "regrid and is using zero in its place until the next "
                                   << m_radiation_model_name << " update writes them (for "
                                      "RRTMGP, every erf.rad_freq_in_steps steps). This warning "
                                      "is printed once; the run aborts only when the inputs are "
                                      "already missing on a run started from scratch.\n";
                }
            } else {
                m_checked_radiation_inputs = true;
                amrex::Print() << "WARNING: Noah-MP at level " << lev << " found no valid "
                               << invalid << " from the radiation model and is using zero in "
                                  "its place; the land surface will receive no radiative "
                                  "forcing there. This warning is printed once.\n";
            }
        }

        bool is_moist = (cons_in.nComp() > RhoQ1_comp);

        int klo = domain.smallEnd(2);

        // Collect the typed precip slots, then seed the per-level previous-accumulation
        // snapshots the delta kernel differences against (ERF_NOAHMP_Precip.cpp).
        const erf_noahmp::PrecipSlots precip = collect_precip_sources(precip_sources);
        prepare_precip_snapshots(lev, precip);

        // Cells the guards touched this call; reported after the box loop.
        Vector<erf_noahmp::ClampedPrecipCell>   clamped_cells;
        Vector<erf_noahmp::InvariantPrecipCell> invariant_cells;

        // The ground blocks of this rank: ERF -> Noahmp for all of them, then the land
        // model, then Noahmp -> ERF. Each block owns its NoahmpIO object and buffers and
        // each column is computed on its own, so the middle stage may run the blocks at the
        // same time (erf.noahmp_host_threads). The other two use the GPU and stay serial.
        struct GroundBlock { int idb; Box bx, gbx; erf_noahmp::NoahmpBlockViews views; };
        std::vector<GroundBlock> blocks;

        int idb = 0;
        for (MFIter mfi(cons_in); mfi.isValid(); ++mfi, ++idb) {

            Box bx  = mfi.tilebox();
            Box gbx = mfi.tilebox(IntVect(0,0,0),IntVect(1,1,0));

            // Only tiles at the lower z boundary
            if (bx.smallEnd(2) != klo) { continue; }

            bx.makeSlab(2,klo);
            gbx.makeSlab(2,klo);

            // The NoahmpIO block and its pinned staging buffers for this box,
            // all co-indexed by idb, bundled into one handle.
            const erf_noahmp::NoahmpBlockViews blk {
                &noahmpio_vect[idb],
                noahmp_input_tmp[idb]->array(),
                noahmp_output_tmp[idb]->array()
            };

            // (1-3) ERF forcing -> pinned input -> NoahmpIO arrays.
            stage_forcing(mfi, blk, bx, klo, lev, is_moist,
                          cons_in, xvel_in, yvel_in, z_nd,
                          precip, clamped_cells, invariant_cells);

            // Mirror the authoritative counter into the block.
            blk.io->itimestep = m_itimestep;

            blocks.push_back({idb, bx, gbx, blk});
        }

        // (4) Drive Noah-MP. The first firing writes start-up messages: keep it serial.
        const int nblocks  = static_cast<int>(blocks.size());
        const int nthreads = (m_itimestep <= 1) ? 1 : std::max(1, std::min(nblocks, m_host_threads));
        {
            BL_PROFILE("NOAHMP::DriverMain()");
            run_on_host_threads(nblocks, nthreads,
                                [&blocks] (int m) { blocks[m].views.io->DriverMain(); });
        }

        // (5-6) NoahmpIO results -> pinned output -> ERF coupling fields.
        idb = 0;
        std::size_t next_block = 0;
        for (MFIter mfi(cons_in); mfi.isValid(); ++mfi, ++idb) {
            if (next_block == blocks.size() || blocks[next_block].idb != idb) { continue; }
            const GroundBlock& b = blocks[next_block++];
            read_results(mfi, b.views, b.bx, b.gbx, cons_in);
        }

        // Retire the firing index only after every block has consumed it, so the first
        // firing reports ITIMESTEP == 1 and reaches Noah-MP's first-call init (#3618).
        m_itimestep += 1;   // once per firing, in lockstep on every rank

        // Advance the snapshots now that this call's RAINBL/SR have been consumed.
        advance_precip_snapshots(lev, precip);

        // Report any cells the guards clamped / rescaled (never silent).
        report_precip_diagnostics(lev, clamped_cells, invariant_cells);

        for (auto ivar = 0; ivar < LsmFlux_NOAHMP::NumVars; ++ivar) {
            lsm_fab_flux[ivar]->FillBoundary(m_geom.periodicity());
        }
        Print () << "Noah-MP driver at level " << lev << " completed";
        if (nthreads > 1) { Print() << " (" << nblocks << " blocks on " << nthreads << " host threads)"; }
        Print () << std::endl;
    }
}
