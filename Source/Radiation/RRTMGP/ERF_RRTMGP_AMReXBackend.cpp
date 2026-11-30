#include "ERF_RRTMGP_Backend.H"
#include "ERF_RRTMGP_AMReXLoad.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_CArena.H>

/*
 * The AMReX backend (erf.rrtmgp_backend = amrex): the drivers of
 * ERF_RRTMGP_AMReXSWDriver.H and ERF_RRTMGP_AMReXLWDriver.H on the tables that
 * ERF_RRTMGP_AMReXLoad.H reads from the netCDF files. Nothing here uses Kokkos.
 */

using amrex::Real;
namespace ap = rrtmgp::amrex_port;

namespace rrtmgp::amrex_backend {

namespace {
std::unique_ptr<ap::RadTables<Real>> sw_tables;
std::unique_ptr<ap::RadTables<Real>> lw_tables;

#ifndef AMREX_USE_GPU
// The scratch memory on CPU, kept between calls (see set_scratch_arena)
std::unique_ptr<amrex::CArena> scratch_arena;
#endif

// The constants of get_col_dry, the defaults of RRTMGP's rrtmgp_constants, which ERF
// does not change
void
set_constants (ap::RadTables<Real>& t)
{
    t.grav   = Real(9.80665);
    t.m_dry  = Real(0.028964);
    t.m_h2o  = Real(0.018016);
    t.avogad = Real(6.02214076e23);
}
} // namespace

void
initialize (Setup const& setup)
{
    BL_PROFILE("rrtmgp::amrex_backend::initialize");
    sw_tables = ap::load_tables(setup.kdist_file_sw, setup.cloud_file_sw, setup.gas_names, false);
    lw_tables = ap::load_tables(setup.kdist_file_lw, setup.cloud_file_lw, setup.gas_names, true);
    set_constants(*sw_tables);
    set_constants(*lw_tables);
#ifndef AMREX_USE_GPU
    scratch_arena = std::make_unique<amrex::CArena>();
    ap::set_scratch_arena(scratch_arena.get());
#endif
}

void
finalize ()
{
    sw_tables = nullptr;
    lw_tables = nullptr;
#ifndef AMREX_USE_GPU
    ap::set_scratch_arena(nullptr);
    scratch_arena = nullptr;
#endif
}

ap::RadTables<Real> const&
tables (bool lw)
{
    return lw ? *lw_tables : *sw_tables;
}

void
sw (Columns const& c, SWOutputs const& out)
{
    BL_PROFILE("rrtmgp::amrex_backend::sw");
    const int ncol = c.ncol;
    const int nlay = c.nlay;
    const int nbnd = sw_tables->nband;
    auto const& band_lims_wvn = sw_tables->band_lims_wvn.array();

    // Expand the surface albedos along the bands
    ap::band_by_band_surface_albedos<Real>(ncol, nbnd, band_lims_wvn,
                                           c.sfc_alb_dir_vis, c.sfc_alb_dir_nir,
                                           c.sfc_alb_dif_vis, c.sfc_alb_dif_nir,
                                           out.sfc_alb_dir, out.sfc_alb_dif);

    ap::rrtmgp_sw<Real>(*sw_tables, ncol, nlay, c.p_lay, c.t_lay, c.p_lev, c.t_lev,
                        c.vmr, c.gas_names, out.sfc_alb_dir, out.sfc_alb_dif, c.mu0,
                        c.lwp, c.iwp, c.rel, c.rei, c.cldfrac, c.do_subcol_sampling, c.tsi_scaling,
                        out.fluxes, c.extra_clnclrsky_diag, c.extra_clnsky_diag);

    ap::compute_heating_rate<Real>(out.fluxes.flux_up, out.fluxes.flux_dn, c.r_lay, c.z_del, out.heating);

    // Diffuse fluxes by band
    const int nlev = nlay+1;
    auto const& dn  = out.fluxes.bnd_flux_dn;
    auto const& dir = out.fluxes.bnd_flux_dn_dir;
    auto const& dif = out.bnd_flux_dif;
    ap::flat_for(ncol, nlev, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilev, int ibnd) noexcept
    {
        dif(icol,ilev,ibnd) = dn(icol,ilev,ibnd) - dir(icol,ilev,ibnd);
    });

    // Visible and near-infrared surface fluxes
    const int kbot = 0;
    ap::broadband_surface_fluxes<Real>(ncol, kbot, nbnd, band_lims_wvn, dir, dif,
                                       out.sfc_flux_dir_vis, out.sfc_flux_dir_nir,
                                       out.sfc_flux_dif_vis, out.sfc_flux_dif_nir);
    amrex::Gpu::streamSynchronize();
}

void
lw (Columns const& c, LWOutputs const& out)
{
    BL_PROFILE("rrtmgp::amrex_backend::lw");
    ap::rrtmgp_lw<Real>(*lw_tables, c.ncol, c.nlay, c.p_lay, c.t_lay, c.p_lev, c.t_lev,
                        c.t_sfc, c.sfc_emis, c.vmr, c.gas_names,
                        c.lwp, c.iwp, c.rel, c.rei, c.cldfrac, c.do_subcol_sampling,
                        out.fluxes, c.extra_clnclrsky_diag, c.extra_clnsky_diag);

    ap::compute_heating_rate<Real>(out.fluxes.flux_up, out.fluxes.flux_dn, c.r_lay, c.z_del, out.heating);
    amrex::Gpu::streamSynchronize();
}

void
heating_rate (ap::Array<Real const, 2> const& flux_up, ap::Array<Real const, 2> const& flux_dn,
              ap::Array<Real const, 2> const& rho, ap::Array<Real const, 2> const& dz,
              ap::Array<Real, 2> const& heating)
{
    ap::compute_heating_rate<Real>(flux_up, flux_dn, rho, dz, heating);
    amrex::Gpu::streamSynchronize();
}

} // namespace rrtmgp::amrex_backend
