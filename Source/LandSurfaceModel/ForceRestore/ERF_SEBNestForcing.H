#ifndef ERF_SEB_NEST_FORCING_H_
#define ERF_SEB_NEST_FORCING_H_

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include "ERF_TwoStreamColumn.H"

/**
 * @brief The net radiation a ground balance takes on a nest whose radiation comes from its
 * parent (TwoStreamRadiation::balance_on_nest()).
 *
 * The parent's sweep hands down what reaches the ground: the direct beam @p beam, the
 * diffuse shortwave @p diffuse and the longwave @p lw_down [W/m^2]. The nest's column then
 * absorbs them with its own surface, as the sweep's lower boundary does
 * (vertical_two_stream_sweep()):
 *
 *   SW_net = (1 - alb_dir) beam + (1 - alb_dif) diffuse,
 *   LW_net = lw_down - [emis sigma T_s^4 + (1 - emis) lw_down]   (grey_surface_lw_up()),
 *
 * both positive into the ground. On a column whose surface is the parent's, these are the
 * parent's own net fluxes to rounding. The diffuse light and the longwave down are the
 * parent's: what the nest's own albedo and skin would send back down through the air is
 * left out (the nest has no column above it to sweep).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void seb_nest_net_radiation (amrex::Real beam, amrex::Real diffuse, amrex::Real lw_down,
                             amrex::Real alb_dir, amrex::Real alb_dif,
                             amrex::Real emissivity, amrex::Real t_skin, amrex::Real sigma,
                             amrex::Real& sw_net, amrex::Real& lw_net) noexcept
{
    sw_net = (amrex::Real(1.0) - alb_dir) * beam + (amrex::Real(1.0) - alb_dif) * diffuse;
    lw_net = lw_down - grey_surface_lw_up(emissivity, t_skin, lw_down, sigma);
}

#endif
