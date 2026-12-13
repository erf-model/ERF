#include <ERF.H>
#include "ERF_SBMStateManager.H"
#include "ERF_GroundAverageDown.H"

using namespace amrex;

namespace erf_detail_AdvanceMicrophysics {

/**
 * The inflow through the top of a fine level's patches for one Advance of length dt_fine
 * (see ERF_SedimentationFlux.H), from the sedimentation flux crse its parent recorded over
 * its own, enclosing, step. A patch-top face is a z-face at the top of a fine box with no
 * fine cell above it and below the domain top; it gets the coarse flux through the coarse
 * face it lies in, piecewise constant in x and y, in proportion dt_fine / crse.dt.
 *
 * Returns false, leaving inflow alone, when every box reaches the domain top.
 */
bool
make_sed_inflow (const BoxArray& ba, const DistributionMapping& dm, const Box& domain,
                 const IntVect& rr, const SedimentationFlux& crse, Real dt_fine,
                 MultiFab& inflow)
{
    bool any_short = false;
    for (int ib = 0; ib < ba.size() && !any_short; ++ib) {
        any_short = (ba[ib].bigEnd(2) < domain.bigEnd(2));
    }
    if (!any_short) { return false; }

    AMREX_ALWAYS_ASSERT(crse.down && crse.dt > Real(0));
    const int ncomp = crse.down->nComp();

    // The coarse faces over the top face of each fine box, on the fine distribution
    BoxList bl(IndexType(IntVect(0,0,1)));
    for (int ib = 0; ib < ba.size(); ++ib) {
        const Box& b = ba[ib];
        const Box top(IntVect(b.smallEnd(0), b.smallEnd(1), b.bigEnd(2)+1),
                      IntVect(b.bigEnd(0),   b.bigEnd(1),   b.bigEnd(2)+1),
                      IndexType(IntVect(0,0,1)));
        bl.push_back(coarsen(top, rr));
    }
    MultiFab crse_top(BoxArray(std::move(bl)), dm, ncomp, 0);
    crse_top.ParallelCopy(*crse.down);

    inflow.define(convert(ba, IntVect(0,0,1)), dm, ncomp+1, 0);
    inflow.setVal(0.0);

    const Real frac = dt_fine / crse.dt;
    for (MFIter mfi(inflow); mfi.isValid(); ++mfi) {
        const Box& b = ba[mfi.index()];
        if (b.bigEnd(2) >= domain.bigEnd(2)) { continue; }

        Box above(b);
        above.setRange(2, b.bigEnd(2)+1);
        const auto ct = crse_top.const_array(mfi);
        const auto in = inflow.array(mfi);
        // Cells above this box that no fine box covers: their bottom faces are patch tops
        for (const Box& ub : ba.complementIn(above)) {
            ParallelFor(ub, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const int ic = amrex::coarsen(i, rr[0]);
                const int jc = amrex::coarsen(j, rr[1]);
                const int kc = amrex::coarsen(k, rr[2]);
                for (int n = 0; n < ncomp; ++n) {
                    in(i,j,k,n) = ct(ic,jc,kc,n) * frac;
                }
                in(i,j,k,ncomp) = Real(1);
            });
        }
    }
    return true;
}

/**
 * Add a level's sedimentation fluxes to a flux register, as the coarse level (as_crse) or
 * the fine one, so that Reflux replaces the flux a coarse cell next to a fine patch saw
 * through their shared z-face with the fine level's. Below a patch that stops short of the
 * ground, that hands the patch's outflow to the coarse cell under it; at a patch top the
 * fine flux is the coarse one (make_sed_inflow), so nothing changes there.
 *
 * The register works with the advective form d(rho q)/dt = -(m^2/detJ) dF_z/dz on the
 * computational grid, so the downward amount D per unit area over sf.dt is registered as
 * F_z = -D / (sf.dt m_x m_y). Sedimentation has no x or y flux.
 */
void
register_sed_fluxes (YAFluxRegister& fr, bool as_crse, const SedimentationFlux& sf,
                     const MultiFab& cons, const MultiFab& mfx, const MultiFab& mfy,
                     const Geometry& geom)
{
    const int ncomp = sf.down->nComp();
    const Real inv_dt = Real(1) / sf.dt;
    for (MFIter mfi(cons); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        FArrayBox fx(surroundingNodes(bx,0), ncomp, The_Async_Arena());
        FArrayBox fy(surroundingNodes(bx,1), ncomp, The_Async_Arena());
        FArrayBox fz(surroundingNodes(bx,2), ncomp, The_Async_Arena());
        fx.setVal<RunOn::Device>(0.0);
        fy.setVal<RunOn::Device>(0.0);

        const auto down = sf.down->const_array(mfi);
        const auto mx = mfx.const_array(mfi);
        const auto my = mfy.const_array(mfi);
        const auto f = fz.array();
        ParallelFor(fz.box(), ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            f(i,j,k,n) = -down(i,j,k,n) * inv_dt / (mx(i,j,0) * my(i,j,0));
        });

        const std::array<FArrayBox const*, AMREX_SPACEDIM> flux{{&fx, &fy, &fz}};
        for (int n = 0; n < ncomp; ++n) {
            if (as_crse) {
                fr.CrseAdd(mfi, flux, geom.CellSize(), sf.dt, n, sf.cons_comp[n], 1, RunOn::Device);
            } else {
                fr.FineAdd(mfi, flux, geom.CellSize(), sf.dt, n, sf.cons_comp[n], 1, RunOn::Device);
            }
        }
        // The fluxes live in temporaries: finish with them before the next box
        Gpu::streamSynchronize();
    }
}

} // namespace
using namespace erf_detail_AdvanceMicrophysics;

void ERF::advance_microphysics (int lev,
                                MultiFab& cons,
                                const double& dt_advance,
                                const int& iteration,
                                const double& time )
{
    BL_PROFILE("ERF::advance_microphysics()");
    if (solverChoice.moisture_type != MoistureType::None) {
        if (lev > 0) {
            MultiFab& U_new = vars_new[lev][Vars::xvel];
            MultiFab& V_new = vars_new[lev][Vars::yvel];
            MultiFab& W_new = vars_new[lev][Vars::zvel];
            FillPatchFineLevel(lev, time + dt_advance,
                               {&cons, &U_new, &V_new, &W_new},
                               {&cons, &rU_new[lev], &rV_new[lev], &rW_new[lev]});
        } else {
            cons.FillBoundary(geom[lev].periodicity());
        }
        const auto micro_state_before = cloud_chamber_budget ?
            cloud_chamber_budget->state_integrals(cons, geom[lev]) :
            std::array<Real, CloudChamberBudget::NumScalars>{};
        const amrex::MultiFab* base = solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible ? &base_state[lev] : nullptr;
        micro->Update_Micro_Vars_Lev(lev, cons, base);

        // A fine patch short of the domain top receives its parent's sedimentation flux
        // through its top face. The parent has already advanced over the step that
        // encloses this one, so its recorded flux is the one to use.
        MultiFab sed_inflow;
        const SedimentationFlux* crse_sed = (lev > 0) ? micro->Get_Sed_Flux(lev-1) : nullptr;
        const bool has_inflow = crse_sed && crse_sed->down &&
            make_sed_inflow(grids[lev], dmap[lev], geom[lev].Domain(), ref_ratio[lev-1],
                            *crse_sed, static_cast<Real>(dt_advance), sed_inflow);
        if (has_inflow) {
            // Inside the RK stages the calls overlap in time and do not add up to one step
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!solverChoice.moisture_tight_coupling,
                "erf.moisture_tight_coupling is not supported with refined levels that stop short of the domain top");
            micro->Set_Sed_Inflow(lev, &sed_inflow);
        }

        {
            // The scheme alone, apart from the halo fills and copies around it, so a
            // profile separates the microphysics work, which follows the clouds, from
            // the communication.
            BL_PROFILE("ERF::advance_microphysics()::scheme");
            micro->Advance(lev, static_cast<Real>(dt_advance), iteration,
                           static_cast<Real>(time), solverChoice, vars_new, z_phys_nd, phys_bc_type);
        }

        if (has_inflow) { micro->Set_Sed_Inflow(lev, nullptr); }

        // Under TwoWay coupling, hand the sedimentation fluxes to the flux registers, so
        // that the coarse level gets the outflow from the bottom of a fine patch that stops
        // short of the ground (see register_sed_fluxes)
        const SedimentationFlux* sed = micro->Get_Sed_Flux(lev);
        if (sed && sed->down && solverChoice.coupling_type == CouplingType::TwoWay && finest_level > 0) {
            if (lev > 0) {
                // Inside the RK stages the calls overlap in time and do not add up to one step
                bool any_above_ground = false;
                for (int ib = 0; ib < grids[lev].size(); ++ib) {
                    any_above_ground = any_above_ground ||
                        (grids[lev][ib].smallEnd(2) > geom[lev].Domain().smallEnd(2));
                }
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(solverChoice.moisture_tight_coupling && any_above_ground),
                    "erf.moisture_tight_coupling is not supported with refined levels that stop short of the ground");
            }
            if (lev < finest_level) {
                register_sed_fluxes(*getAdvFluxReg(lev+1), true, *sed, cons,
                                    *mapfac[lev][MapFacType::m_x], *mapfac[lev][MapFacType::m_y], geom[lev]);
            }
            if (lev > 0) {
                register_sed_fluxes(*getAdvFluxReg(lev), false, *sed, cons,
                                    *mapfac[lev][MapFacType::m_x], *mapfac[lev][MapFacType::m_y], geom[lev]);
            }
        }
        micro->Update_State_Vars_Lev(lev, cons, *z_phys_nd[lev]);
        if (sbm_state_manager) {
            // The adapter is intentionally a no-op for compact liquid state;
            // refresh the compatibility lanes only from authoritative bins.
            sbm_state_manager->project_to_core(lev, cons,
                                               solverChoice.moisture_indices.qc,
                                               solverChoice.moisture_indices.qr);
        }
        if (cloud_chamber_budget) {
            cloud_chamber_budget->record_internal_source(
                micro_state_before, cloud_chamber_budget->state_integrals(cons, geom[lev]));
        }

        // Sync cons[lev-1] covered cells with the moist state just written
        // to cons[lev].  Without this, the next sub-cycle's FillPatchFineLevel
        // for level lev would pull stale (latent-heat-less) values from
        // cons[lev-1]'s coarse cells via cell-conservative interpolation,
        // causing an artificial outward heat/q flux across the lev/(lev-1)
        // boundary that drains the bubble interior.
        if (lev > 0 && solverChoice.coupling_type == CouplingType::TwoWay &&
            Microphysics::modelType(solverChoice.moisture_type) == MoistureModelType::Lagrangian) {
            AverageDownMoistStateTo(lev - 1);
        }
    }
}

void
ERF::average_down_precip_accumulators (int lev)
{
    // Only the sedimenting schemes; their Qmoist variables are exactly their surface
    // precipitation accumulators (Kessler: rain; SAM, Morrison, WSM6, WDM6: rain, snow,
    // graupel and the precipitation total), each holding its running total in the cell
    // on the ground.
    if (!micro || !micro->Get_Sed_Flux(lev+1)) { return; }

    const IntVect rr = ref_ratio[lev];
    GroundAverageDown ground(grids[lev+1], dmap[lev+1], rr,
                             geom[lev+1].Domain().smallEnd(2), geom[lev].Domain().smallEnd(2));

    const Real inv_area = Real(1) / static_cast<Real>(rr[0] * rr[1]);
    for (int n = 0; n < micro->Get_Qmoist_Size(lev+1); ++n) {
        const MultiFab* fine = micro->Get_Qmoist_Ptr(lev+1, n);
        MultiFab* crse = micro->Get_Qmoist_Ptr(lev, n);
        if (!fine || !crse) { continue; }
        ground.apply(*fine, *crse, inv_area);
    }
}

/**
 * With erf.lagged_mp_heating, take dt * a, which the dycore added to (rho theta) over the
 * step, back out of cons, and keep rho theta_m = rho theta (1 + R_v/R_d q_v) as the
 * microphysics will find it, for set_lagged_mp_heating.
 *
 * Over one step, with a = c0 h^n + c1 h^{n-1} (erf.lagged_mp_heating_weights; 1 0 is WRF's),
 * h^n and h^{n-1} the heating of the last two steps,
 *
 *    theta*      = theta^n + dt F_dyn + dt a   (the dycore)
 *    theta**     = theta*  - dt a              (here)
 *    theta^{n+1} = theta** + dt h^{n+1}        (the microphysics)
 *
 * so the total heating is the microphysics' own, and the jump at fixed rho after the
 * dycore, theta^{n+1} - theta*, is dt (h^{n+1} - a) instead of dt h^{n+1}. With c0 + c1 = 1
 * it vanishes for steady heating.
 *
 * @param[in   ] lev            level
 * @param[inout] cons           conserved state after the dycore
 * @param[in   ] dt_advance     time step of this level
 * @param[  out] theta_m_before rho theta_m of cons once the lagged heating is out
 */
void
ERF::remove_lagged_mp_heating (int lev, MultiFab& cons, const double& dt_advance,
                               MultiFab& theta_m_before)
{
    BL_PROFILE("ERF::remove_lagged_mp_heating()");
    const Real dt       = static_cast<Real>(dt_advance);
    const int  qv_comp  = solverChoice.moisture_indices.qv;
    const bool has_qv   = (qv_comp >= 0);
    const Real RvOverRd = R_v / R_d;
    const Real c0       = solverChoice.lagged_mp_heating_weights[0];
    const Real c1       = solverChoice.lagged_mp_heating_weights[1];

    theta_m_before.define(cons.boxArray(), cons.DistributionMap(), 1, 0);

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(cons, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const auto& cons_arr = cons.array(mfi);
        const auto& h_arr    = mp_heating[lev]->const_array(mfi);
        const auto& thm_arr  = theta_m_before.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real a = c0 * h_arr(i,j,k,0) + c1 * h_arr(i,j,k,1);
            cons_arr(i,j,k,RhoTheta_comp) -= dt * a;
            const Real qv = (has_qv) ? cons_arr(i,j,k,qv_comp) / cons_arr(i,j,k,Rho_comp) : zero;
            thm_arr(i,j,k) = cons_arr(i,j,k,RhoTheta_comp) * (one + RvOverRd * qv);
        });
    }
}

/**
 * With erf.lagged_mp_heating, set mp_heating to the heating the microphysics just applied,
 * for the dycore to spread over the next step (WRF's h_diabatic), keeping the one before.
 *
 * The pressure follows rho theta_m = rho theta (1 + R_v/R_d q_v), and the acoustic substeps
 * hold q_v at its value at the start of the stage. So the heating is the change in
 * rho theta_m, as a (rho theta) tendency at the new q_v,
 *
 *    mp_heating = [ (rho theta_m)^after - (rho theta_m)^before ] / [ (1 + R_v/R_d q_v^after) dt ]
 *
 * which includes the vapor that condensed or evaporated; the dycore adds and removes the same
 * dt * mp_heating, so the choice does not change the total heating.
 *
 * @param[in] lev            level
 * @param[in] cons           conserved state after the microphysics
 * @param[in] dt_advance     time step of this level
 * @param[in] theta_m_before rho theta_m before the microphysics (remove_lagged_mp_heating)
 */
void
ERF::set_lagged_mp_heating (int lev, const MultiFab& cons, const double& dt_advance,
                            const MultiFab& theta_m_before)
{
    BL_PROFILE("ERF::set_lagged_mp_heating()");
    const Real inv_dt   = one / static_cast<Real>(dt_advance);
    const int  qv_comp  = solverChoice.moisture_indices.qv;
    const bool has_qv   = (qv_comp >= 0);
    const Real RvOverRd = R_v / R_d;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(cons, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const auto& cons_arr = cons.const_array(mfi);
        const auto& thm_arr  = theta_m_before.const_array(mfi);
        const auto& h_arr    = mp_heating[lev]->array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real qv  = (has_qv) ? cons_arr(i,j,k,qv_comp) / cons_arr(i,j,k,Rho_comp) : zero;
            const Real fac = one + RvOverRd * qv;
            h_arr(i,j,k,1) = h_arr(i,j,k,0);
            h_arr(i,j,k,0) = (cons_arr(i,j,k,RhoTheta_comp) * fac - thm_arr(i,j,k)) * inv_dt / fac;
        });
    }
}
