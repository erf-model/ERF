#include <ERF_ForceRestoreRRTMGP.H>
#include <ERF_ReadCheckpointMF.H>
#include <ERF_SEBNestForcing.H>
#include <ERF_TwoStreamLW.H>

#include <AMReX_Gpu.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <cmath>
#include <limits>
#include <string>

using namespace amrex;

void
ForceRestoreRRTMGP::resize (int nlevs_max, ForceRestoreLand& land, const RadChoice& rad_choice)
{
    m_land = &land;
    m_rad = &rad_choice;
    m_down.resize(nlevs_max);
    m_down_set.resize(nlevs_max, 0);
    m_pre_done.resize(nlevs_max, 0);
}

void
ForceRestoreRRTMGP::define_level (int lev, const BoxArray& ba2d, const DistributionMapping& dm)
{
    if (lev < 0 || lev >= static_cast<int>(m_down.size())) { return; }
    m_down_set[lev] = 0;
    m_pre_done[lev] = 0;
    if (!takes_radiation()) {
        m_down[lev].reset();
        return;
    }
    // Unset until RRTMGP's next call on this level: on a new or regridded level the fluxes
    // in rad_fluxes were interpolated from the parent or zeroed (init_stuff), and are not
    // this level's own.
    m_down[lev] = std::make_unique<MultiFab>(ba2d, dm, NCOMP, 0);
    m_down[lev]->setVal(0.0);
}

bool
ForceRestoreRRTMGP::needs_radiation (int lev) const
{
    return takes_radiation() && held(lev) && !m_down_set[lev];
}

Vector<const MultiFab*>
ForceRestoreRRTMGP::radiation_inputs (int lev)
{
    Vector<const MultiFab*> inputs(6, nullptr);
    if (!active() || !m_land->defined(lev)) { return inputs; }
    const MultiFab* alb = m_land->albedo_field(lev);
    inputs[0] = m_land->seb_t_sfc(lev);
    inputs[1] = m_land->emissivity_field(lev);
    // One broadband albedo for the direct and the diffuse light of both bands, as the net
    // shortwave below takes it (RadChoice refuses erf.radiation.surface_albedo_sw_diffuse
    // with RRTMGP).
    for (int n = 2; n < 6; ++n) { inputs[n] = alb; }
    return inputs;
}

void
ForceRestoreRRTMGP::capture (int lev, const MultiFab& rad_fluxes, int k_sfc,
                             const MultiFab* sw_down, int sw_comp)
{
    if (!held(lev)) { return; }
    MultiFab& dst = *m_down[lev];
    if (sw_down != nullptr) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(sw_down->boxArray() == dst.boxArray() &&
                                         sw_down->DistributionMap() == dst.DistributionMap() &&
                                         sw_comp >= 0 && sw_comp < sw_down->nComp(),
            "ForceRestoreRRTMGP::capture: the corrected shortwave of level " + std::to_string(lev) +
            " is laid out differently from the ground's fields");
    }
    // The ground's 2D fields are indexed with the MFIter of the 3D state (ForceRestoreLand
    // keeps them on the same boxes and ranks), so the two must be laid out alike.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(rad_fluxes.nComp() >= 4 &&
                                     rad_fluxes.boxArray().size() == dst.boxArray().size() &&
                                     rad_fluxes.DistributionMap() == dst.DistributionMap(),
        "ForceRestoreRRTMGP::capture: rad_fluxes and the ground's fields of level " +
        std::to_string(lev) + " are laid out differently");
    // An internal check, not an input check: the ground runs only on a level whose every box
    // spans the column (seb_balance_runs: no interpolated radiation), and a level 0 split in z
    // stops at setup (ERF::check_rad_level_grids, which names amr.no_box_split_dir).
    for (int b = 0; b < rad_fluxes.boxArray().size(); ++b) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(rad_fluxes.boxArray()[b].smallEnd(2) == k_sfc,
            "ForceRestoreRRTMGP::capture: a box of rad_fluxes on level " + std::to_string(lev) +
            " does not start at the ground; the ground needs every box to span the column "
            "(amr.no_box_split_dir = 2, the default)");
    }
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto d = dst.array(mfi);
        const auto f = rad_fluxes.const_array(mfi);
        const bool corrected = sw_down != nullptr;
        const auto c = corrected ? sw_down->const_array(mfi, sw_comp) : Array4<const Real>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            d(i, j, k, SW_DOWN) = corrected ? c(i, j, k) : f(i, j, k_sfc, 1);
            d(i, j, k, LW_DOWN) = f(i, j, k_sfc, 3);
        });
    }
    m_down_set[lev] = 1;
}

void
ForceRestoreRRTMGP::fill_forcing (int lev, LandSurface& lsm,
                                  const MultiFab* sfc_sens_flux,
                                  const MultiFab* sfc_laten_flux,
                                  int surface_k,
                                  const SEBSurfaceMaps& surface_maps,
                                  const iMultiFab* land_mask)
{
    if (!active()) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_land->defined(lev),
        "ForceRestoreRRTMGP: the force-restore ground of level " + std::to_string(lev) +
        " was not defined");
    // The checkpoint's shortwave down served the surface layer until now; from here the net
    // shortwave of form_net_radiation and the albedo take over (ForceRestoreLand::read_checkpoint).
    m_land->drop_restart_shortwave(lev);

    // No land-surface or surface model runs with this ground (ERF::check_seb_surface_layer),
    // so no field of one is handed in.
    const Vector<const MultiFab*> no_inputs(6, nullptr);
    const bool from_rad = takes_radiation();
    m_land->fill_forcing(lev, lsm, no_inputs, false, from_rad, from_rad,
                         sfc_sens_flux, sfc_laten_flux, surface_k, surface_maps,
                         nullptr, land_mask);
    m_pre_done[lev] = 1;
}

void
ForceRestoreRRTMGP::form_net_radiation (int lev)
{
    if (!takes_radiation() || !held(lev) || !m_down_set[lev]) { return; }

    const MultiFab& dn = *m_down[lev];
    MultiFab& sw_net = *m_land->sw_net_field(lev);
    MultiFab& lw_net = *m_land->lw_net_field(lev);
    const MultiFab& alb = *m_land->albedo_field(lev);
    const MultiFab& emis = *m_land->emissivity_field(lev);
    const MultiFab& t_s = *m_land->seb_t_sfc(lev);
    const Real sigma = stefan_boltzmann;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dn, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto d = dn.const_array(mfi);
        const auto sw = sw_net.array(mfi);
        const auto lw = lw_net.array(mfi);
        const auto a = alb.const_array(mfi);
        const auto e = emis.const_array(mfi);
        const auto t = t_s.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real sw_n = 0.0;
            Real lw_n = 0.0;
            seb_nest_net_radiation(d(i, j, k, SW_DOWN), Real(0.0), d(i, j, k, LW_DOWN),
                                   a(i, j, k), a(i, j, k), e(i, j, k), t(i, j, k), sigma,
                                   sw_n, lw_n);
            sw(i, j, k) = sw_n;
            lw(i, j, k) = lw_n;
        });
    }
}

void
ForceRestoreRRTMGP::post_dycore (int lev, int nstep, Real dt_step, LandSurface& lsm,
                                 const MultiFab* sfc_sens_flux,
                                 const MultiFab* sfc_laten_flux,
                                 int surface_k,
                                 const SEBSurfaceMaps& surface_maps,
                                 const iMultiFab* land_mask)
{
    if (!active() || lev < 0 || lev >= static_cast<int>(m_pre_done.size())) { return; }
    if (!m_pre_done[lev]) { return; }
    m_pre_done[lev] = 0;
    // A ground that takes the radiation waits for its level's first RRTMGP call: until
    // then its net fluxes hold the defaults define_level wrote.
    if (takes_radiation() && !m_down_set[lev]) { return; }

    // H and LE of this step: the surface layer's flux applied during the dycore. The net
    // radiation is left as form_net_radiation wrote it (from_rad).
    const Vector<const MultiFab*> no_inputs(6, nullptr);
    const bool from_rad = takes_radiation();
    m_land->fill_forcing(lev, lsm, no_inputs, false, from_rad, from_rad,
                         sfc_sens_flux, sfc_laten_flux, surface_k, surface_maps,
                         nullptr, land_mask);

    m_land->mark_updated(lev);
    const RadChoice& rc = *m_rad;
    ForceRestoreLand::Residual r;
    if (rc.seb_diagnostic_enable) {
        r = m_land->residual(lev, nullptr, land_mask);
    }
    ForceRestoreLand::StepStats st;
    if (rc.seb_prognostic_enable) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dt_step > 0.0 && std::isfinite(dt_step),
            "ForceRestoreRRTMGP: the force-restore update needs a positive, finite dt_step");
        st = m_land->step(lev, nstep, dt_step, false, nullptr, land_mask);
    }
    if (rc.seb_diagnostic_enable && rc.diag_stdout_enable && ParallelDescriptor::IOProcessor()) {
        const Real mean = (r.columns > 0) ? r.sum / static_cast<Real>(r.columns)
                                          : std::numeric_limits<Real>::quiet_NaN();
        Print() << "RRTMGP ground balance: level " << lev << " step " << nstep
                << " residual mean " << mean << " max " << r.max << " W/m^2 over "
                << r.columns << " columns; T_s mean " << st.t_s_mean << " max "
                << st.t_s_max << " K\n";
    }
}

const MultiFab*
ForceRestoreRRTMGP::down (int lev) const
{
    return (held(lev) && m_down_set[lev]) ? m_down[lev].get() : nullptr;
}

void
ForceRestoreRRTMGP::write_checkpoint (int lev, const std::string& checkpointname) const
{
    if (!held(lev) || !m_down_set[lev]) { return; }
    VisMF::Write(*m_down[lev], MultiFabFileFullPrefix(lev, checkpointname, "Level_", "RRTMGP_Land_Down"));
}

void
ForceRestoreRRTMGP::read_checkpoint (int lev, const std::string& restart_chkfile,
                                     const Periodicity& period)
{
    if (!held(lev)) { return; }
    const std::string name = MultiFabFileFullPrefix(lev, restart_chkfile, "Level_", "RRTMGP_Land_Down");
    if (!erf_checkpoint::file_exists_on_io(name + "_H")) {
        // A checkpoint written without this ground, or before RRTMGP's first call on the
        // level: RRTMGP runs at the restart's first step instead (needs_radiation).
        Print() << "NOTE: the checkpoint has no RRTMGP_Land_Down for level " << lev
                << ": RRTMGP runs at the first step to give the ground its radiation.\n";
        return;
    }
    erf_checkpoint::read_checkpoint_multifab(*m_down[lev], name, 0, 0, NCOMP,
                                             m_down[lev]->nGrowVect(), true, period);
    m_down_set[lev] = 1;
}
