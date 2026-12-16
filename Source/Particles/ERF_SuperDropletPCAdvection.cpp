#include "ERF_SuperDropletPC.H"

#ifdef ERF_USE_PARTICLES

#include <AMReX_TracerParticle_mod_K.H>
#include "ERF_IndexDefines.H"
#include "ERF_TerminalVelocity.H"
#include "ERF_InterpolationUtils.H"
#include "ERF_TerrainConversion.H"

using namespace amrex;
using namespace SDPCDefn;

/*! \brief Field indices for advection interpolation */
AMREX_ENUM(InterpFieldsAdv, density, pressure, temperature, NUM_FIELDS);

/*! \brief Advect superdroplet particles for one time step
 * \param[in] a_lev AMR level
 * \param[in] a_time Current simulation time
 * \param[in] a_dt Timestep size for advection
 * \param[in] a_flow_vel Array of face-based velocities
 * \param[in] a_density Density field
 * \param[in] a_pressure Pressure field
 * \param[in] a_temperature Temperature field
 * \param[in] a_z_phys_nd Array of terrain heights
 * \param[in] a_bctypes Array of boundary condition types
 * \param[in] a_recycle Flag to enable particle recycling
 */
void SuperDropletPC::AdvectParticles ( int                   a_lev,
                                       double                 a_time,
                                       double                               a_dt,
                                       const MultiFab* const a_flow_vel,
                                       const MultiFab&       a_density,
                                       const MultiFab&       a_pressure,
                                       const MultiFab&       a_temperature,
                                       const Vector<MFPtr>&  a_z_phys_nd,
                                       const BCTypeArr&      a_bctypes,
                                       const bool            a_recycle )
{
    BL_PROFILE("SuperDropletPC::AdvectParticles()");
    AMREX_ALWAYS_ASSERT((a_lev >= 0) && (a_lev <= finestLevel()));

    const MFPtr& z_height = a_z_phys_nd[a_lev];

    AMREX_ASSERT(OK(a_lev, a_lev, a_flow_vel[0].nGrow()-1));
    AMREX_D_TERM(AMREX_ASSERT(a_flow_vel[0].nGrow() >= 1);,
                 AMREX_ASSERT(a_flow_vel[1].nGrow() >= 1);,
                 AMREX_ASSERT(a_flow_vel[2].nGrow() >= 1););
    AMREX_D_TERM(AMREX_ASSERT(!a_flow_vel[0].contains_nan());,
                 AMREX_ASSERT(!a_flow_vel[1].contains_nan());,
                 AMREX_ASSERT(!a_flow_vel[2].contains_nan()););

    const auto proc_ctx = buildProcessContext(a_lev);
    const Geometry& geom = m_gdb->Geom(a_lev);
    const Box dom = geom.Domain();
    const int k_max = dom.bigEnd(AMREX_SPACEDIM-1) - dom.smallEnd(AMREX_SPACEDIM-1);
    const GpuArray<bool, AMREX_SPACEDIM> is_per {{
        AMREX_D_DECL(geom.isPeriodic(0), geom.isPeriodic(1), geom.isPeriodic(2))
    }};

    const bool advect_w_flow = m_advect_w_flow;
    const bool advect_w_gravity = m_advect_w_gravity;
    const bool prescribed_advection = m_prescribed_advection;
    const Real prescribed_w = m_prescribed_w;
    const SDWallNormalInterp wall_norm_interp = m_wall_normal_interp;
    const SDWallTangentialInterp wall_tang_interp = m_wall_tangential_interp;
    const SDAdvectionIntegrator adv_integrator = m_advection_integrator;

    const auto vterm_type_w = m_term_vel_type_w;
    const auto vterm_type_i = m_term_vel_type_i;

    Real rho_i = std::numeric_limits<Real>::max();
    if (proc_ctx.idx_ice >= 0) { rho_i = m_species_mat[m_idx_i]->m_density; }

    // Terminal velocity calculator (shared across tiles)
    TerminalVelocity<ParticleReal> term_vel { ParticleReal(proc_ctx.rho_water), ParticleReal(rho_i) };

    forEachParticleTile(a_lev, proc_ctx,
        [&](ParIterType& /*pti*/, int grid, ParticleType* p_pbox,
            const SDProcess::ParticlePointers& ptrs,
            const SDProcess::ProcessContext& ctx)
    {
        auto zheight = (*z_height)[grid].array();

        const FArrayBox* fab[AMREX_SPACEDIM] = { AMREX_D_DECL(&(a_flow_vel[0][grid]),
                                                              &(a_flow_vel[1][grid]),
                                                              &(a_flow_vel[2][grid])) };
        amrex::GpuArray<amrex::Array4<const Real>, AMREX_SPACEDIM>
            const umacarr {{AMREX_D_DECL((*fab[0]).array(),
                                         (*fab[1]).array(),
                                         (*fab[2]).array() )}};

        const auto& density_arr = a_density[grid].array();
        const auto& temperature_arr = a_temperature[grid].array();
        const auto& pressure_arr = a_pressure[grid].array();

        ParallelFor(ptrs.num_particles, [=] AMREX_GPU_DEVICE (int i)
        {
            ParticleType& p = p_pbox[i];
            if (p.id() <= 0) { return; }
            if (ptrs.active_ptr[i] == 0) { return; }

            ParticleReal v[AMREX_SPACEDIM];
            v[0] = v[1] = v[2] = zero;

            SDAdvection::sd_mac_interpolate(
                p, ctx.plo, ctx.dxi, umacarr, v,
                dom, is_per, a_bctypes, wall_norm_interp, wall_tang_interp);
            if (amrex::isnan(v[0]) || amrex::isnan(v[1]) || amrex::isnan(v[2])) {
                v[0] = zero; v[1] = zero; v[2] = zero;
            }

            // Interpolate density, pressure, temperature at particle position
            constexpr int nf = static_cast<int>(InterpFieldsAdv::NUM_FIELDS);
            ParticleReal fv[nf];
            const Array4<const Real> fa[nf] = {
                density_arr, pressure_arr, temperature_arr
            };
            ERF::Interpolation::interpolateFields(
                p, ctx.plo, ctx.dxi, fa, fv, nf
            );
            const auto density     = fv[static_cast<int>(InterpFieldsAdv::density)];
            const auto pressure    = fv[static_cast<int>(InterpFieldsAdv::pressure)];
            const auto temperature = fv[static_cast<int>(InterpFieldsAdv::temperature)];

            if (prescribed_advection) {
               if (prescribed_w != Real(0.0)) {
                   v[2] = static_cast<ParticleReal>(prescribed_w);   // steady prescribed updraft
               } else if (a_time < 600) {
                   v[2] = two*sin(PI*a_time/600)/density;
               } else {
                   v[2] = zero;
               }
            }

            // compute effective radius
            auto r_eff = SD_effective_radius( i, ctx.idx_water,
                                              ctx.rho_water,
                                              ctx.num_species, ctx.num_aerosols,
                                              ptrs.sp_sol_arr, ptrs.ae_sol_arr,
                                              ptrs.sp_mass_ptrs, ptrs.ae_mass_ptrs,
                                              ptrs.sp_rho_arr, ptrs.ae_rho_arr );

            ParticleReal terminal_vel = zero;
            auto par_phase = SD_phase(i, ctx.idx_water, ctx.idx_ice, ptrs.sp_mass_ptrs);
            if (par_phase == SDPhase::water) {
                if (vterm_type_w == SDTerminalVelocityType::AtlasUlbrich) {
                    terminal_vel = term_vel.AtlasUlbrich( r_eff );
                } else if (vterm_type_w == SDTerminalVelocityType::RogersYau) {
                    terminal_vel = term_vel.RogersYau( r_eff );
                } else if (vterm_type_w == SDTerminalVelocityType::CloudRainShima) {
                    terminal_vel = term_vel.CloudRainShima( r_eff,
                                                            density,
                                                            pressure,
                                                            temperature );
                } else {
                    amrex::Abort("Invalid option for water droplet terminal velocity model");
                }
            } else if ((par_phase == SDPhase::ice) || (par_phase == SDPhase::mixed)) {
                AMREX_ALWAYS_ASSERT(ctx.idx_ice >= 0);
                if (vterm_type_i == SDTerminalVelocityType::AtlasUlbrich) {
                    terminal_vel = term_vel.AtlasUlbrich( r_eff );
                } else if (vterm_type_i == SDTerminalVelocityType::RogersYau) {
                    terminal_vel = term_vel.RogersYau( r_eff );
                } else if (vterm_type_i == SDTerminalVelocityType::IceBohm) {
                    // Melting (mixed) ice: blend the dry-ice speed (Bohm on the ice-core
                    // mass) toward the equivalent raindrop speed by liquid water fraction
                    // (Frick, Seifert & Wernli 2013, GMD, Eq. 14-15).
                    auto m_ice   = ptrs.sp_mass_ptrs[ctx.idx_ice][i];
                    auto m_water = ptrs.sp_mass_ptrs[ctx.idx_water][i];
                    auto m_total = SD_total_mass( i, ctx.num_species, ctx.num_aerosols,
                                                  ptrs.sp_mass_ptrs, ptrs.ae_mass_ptrs);
                    auto v_ice = term_vel.IceBohm( m_total - m_water,
                                                   ptrs.a_ptr[i], ptrs.c_ptr[i],
                                                   ice_rho(ptrs.a_ptr[i], ptrs.c_ptr[i], m_ice),
                                                   density, temperature );
                    if (m_water > zero) {
                        auto m_w    = m_ice + m_water;
                        auto r_eq   = std::cbrt( m_w / (four_thirds_pi * ctx.rho_water) );
                        auto v_rain = term_vel.CloudRainShima( r_eq, density, pressure, temperature );
                        auto ell    = m_water / m_w;
                        terminal_vel = term_vel.MixedPhaseVterm( v_ice, v_rain, ell );
                    } else {
                        terminal_vel = v_ice;
                    }
                } else {
                    amrex::Abort("Invalid option for ice particle terminal velocity model");
                }
            } else {
                amrex::Abort("Unknown value for particle phase (must be ice or water)");
            }

            for (int dim=0; dim < AMREX_SPACEDIM; dim++) {
                ptrs.v_ptr[dim][i] = v[dim];
            }
            ptrs.vterm_ptr[i] = terminal_vel;

            // Advance in physical (x, y, z); pos(2) is zeta on disk so go
            // through z_from_zeta / zeta_from_z around the update.
            if (advect_w_flow || advect_w_gravity) {
                const Real x0 = static_cast<Real>(p.pos(0));
                const Real y0 = static_cast<Real>(p.pos(1));
                const Real z_phys0 = static_cast<Real>(ERF::ParticlePos::z_from_zeta(
                    x0, y0, p.pos(AMREX_SPACEDIM-1), ctx.plo, ctx.dxi, zheight));

                ParticleReal v_adv[AMREX_SPACEDIM] = { v[0], v[1], v[AMREX_SPACEDIM-1] };

                if (adv_integrator == SDAdvectionIntegrator::rk2 && advect_w_flow) {
                    // Explicit 2-stage midpoint step on the frozen velocity field at t^n
                    // (second-order accurate for steady/frozen flows; first-order in time
                    // for unsteady flows since a_flow_vel is at t^n rather than t^n + dt/2).
                    const Real half_dt = Real(0.5) * static_cast<Real>(a_dt);
                    Real x_h = x0 + half_dt * static_cast<Real>(v[0]);
                    Real y_h = y0 + half_dt * static_cast<Real>(v[1]);
                    Real z_h = z_phys0 + half_dt * static_cast<Real>(v[AMREX_SPACEDIM-1]);
                    if (advect_w_gravity) {
                        z_h -= half_dt * static_cast<Real>(terminal_vel);
                    }

                    ParticleType p_h = p;
                    p_h.pos(0) = static_cast<ParticleReal>(x_h);
                    p_h.pos(1) = static_cast<ParticleReal>(y_h);
                    p_h.pos(AMREX_SPACEDIM-1) = static_cast<ParticleReal>(
                        ERF::ParticlePos::zeta_from_z(x_h, y_h, z_h, ctx.plo, ctx.dxi, zheight, k_max));
                    SDAdvection::clampProbePositionForVel(
                        p_h, ctx.plo, ctx.dxi, dom, is_per, umacarr);

                    ParticleReal v_mid[AMREX_SPACEDIM] = { zero, zero, zero };
                    SDAdvection::sd_mac_interpolate(
                        p_h, ctx.plo, ctx.dxi, umacarr, v_mid,
                        dom, is_per, a_bctypes, wall_norm_interp, wall_tang_interp);
                    if (amrex::isnan(v_mid[0]) || amrex::isnan(v_mid[1]) || amrex::isnan(v_mid[2])) {
                        v_mid[0] = v[0];
                        v_mid[1] = v[1];
                        v_mid[2] = v[2];
                    }

                    if (prescribed_advection) {
                        const double t_mid = a_time + 0.5 * a_dt;
                        if (prescribed_w != Real(0.0)) {
                            v_mid[2] = static_cast<ParticleReal>(prescribed_w);
                        } else if (t_mid < 600.0) {
                            ParticleReal rho_mid = density;
                            if (!ERF::Interpolation::stencilOutOfBoundsZ(p_h, ctx.plo, ctx.dxi, density_arr)) {
                                cic_interpolate(p_h, ctx.plo, ctx.dxi, density_arr, &rho_mid, 1);
                            }
                            v_mid[2] = two * sin(PI * t_mid / 600.0) / rho_mid;
                        } else {
                            v_mid[2] = zero;
                        }
                    }

                    for (int dim = 0; dim < AMREX_SPACEDIM; ++dim) {
                        v_adv[dim] = v_mid[dim];
                    }
                }

                Real x_n = x0;
                Real y_n = y0;
                Real z_n = z_phys0;
                if (advect_w_flow) {
                    x_n += static_cast<Real>(a_dt * v_adv[0]);
                    y_n += static_cast<Real>(a_dt * v_adv[1]);
                    z_n += static_cast<Real>(a_dt * v_adv[AMREX_SPACEDIM-1]);
                }
                if (advect_w_gravity) {
                    z_n -= static_cast<Real>(a_dt * terminal_vel);
                }
                AMREX_ASSERT(amrex::Math::isfinite(x_n) && amrex::Math::isfinite(y_n) && amrex::Math::isfinite(z_n));
                p.pos(0) = static_cast<ParticleReal>(x_n);
                p.pos(1) = static_cast<ParticleReal>(y_n);
                p.pos(AMREX_SPACEDIM-1) = static_cast<ParticleReal>(
                    ERF::ParticlePos::zeta_from_z(x_n, y_n, z_n, ctx.plo, ctx.dxi, zheight, k_max));

                // Keep v_ptr consistent with the local fluid velocity at the particle's
                // own position (rather than storing the midpoint velocity).  Only re-sample
                // when the updated position lies safely inside the domain and tile ghost
                // stencil; particles that crossed a boundary are handled next by
                // applyBoundaryTreatment().
                if (adv_integrator == SDAdvectionIntegrator::rk2 && advect_w_flow) {
                    ParticleType p_chk = p;
                    SDAdvection::clampProbePositionForVel(
                        p_chk, ctx.plo, ctx.dxi, dom, is_per, umacarr);
                    if (p_chk.pos(0) == p.pos(0) &&
                        p_chk.pos(1) == p.pos(1) &&
                        p_chk.pos(AMREX_SPACEDIM-1) == p.pos(AMREX_SPACEDIM-1))
                    {
                        ParticleReal v_end[AMREX_SPACEDIM] = { zero, zero, zero };
                        SDAdvection::sd_mac_interpolate(
                            p, ctx.plo, ctx.dxi, umacarr, v_end,
                            dom, is_per, a_bctypes, wall_norm_interp, wall_tang_interp);
                        if (!amrex::isnan(v_end[0]) && !amrex::isnan(v_end[1]) && !amrex::isnan(v_end[2])) {
                            if (prescribed_advection) {
                                v_end[2] = v[2];
                            }
                            for (int dim = 0; dim < AMREX_SPACEDIM; ++dim) {
                                ptrs.v_ptr[dim][i] = v_end[dim];
                            }
                        }
                    }
                }
            }
        });
        Gpu::synchronize();
    }); // end forEachParticleTile

    applyBoundaryTreatment(a_lev, a_z_phys_nd, a_bctypes, a_recycle);
}

#endif
