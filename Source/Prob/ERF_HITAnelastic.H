#ifndef ERF_HIT_ANELASTIC_H_
#define ERF_HIT_ANELASTIC_H_

#include <algorithm>
#include <cmath>
#include <string>

#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Reduce.H>

#include "ERF_Constants.H"
#include "ERF_DataStruct.H"
#include "ERF_EOS.H"
#include "ERF_IndexDefines.H"

namespace erf_hit_anelastic {

struct Config
{
    bool active = false;
    bool is_forced_hit = false;

    amrex::Real p_amb = amrex::Real(98000.0);
    amrex::Real T_amb = amrex::Real(288.15);
    amrex::Real rho_0 = amrex::Real(1.0);
    amrex::Real theta_0 = amrex::Real(300.0);

    amrex::Real V_0 = amrex::Real(0.25);
    amrex::Real high_k_init_frac = amrex::Real(0.35);
    amrex::Real theta_pert_amp = amrex::Real(0.10);
    amrex::Real scalar_pert_amp = amrex::Real(0.10);
    amrex::Real qv_mean = amrex::Real(0.0);
    amrex::Real qc_mean = amrex::Real(0.0);
    amrex::Real qt_pert_amp = amrex::Real(0.0);

    amrex::Real phase_x = amrex::Real(0.0);
    amrex::Real phase_y = amrex::Real(0.0);
    amrex::Real phase_z = amrex::Real(0.0);

    amrex::Real eps_target = amrex::Real(3.2e-4);
    amrex::Real max_force_gain = amrex::Real(50.0);
    amrex::Real source_std_theta = amrex::Real(0.0);
    amrex::Real source_std_scalar = amrex::Real(0.0);
    amrex::Real source_std_qt = amrex::Real(0.0);
    amrex::Real corr_target = amrex::Real(0.5);
};

inline Config
parse_config ()
{
    Config cfg;
    amrex::ParmParse pp_erf("erf");
    std::string prob_name;
    pp_erf.query("prob_name", prob_name);
    const std::string prob_ci = amrex::toLower(prob_name);
    if (prob_ci != "hit_anelastic") {
        return cfg;
    }
    cfg.active = true;

    amrex::ParmParse pp("prob");
    std::string case_type = "tgv";
    pp.query("case_type", case_type);
    cfg.is_forced_hit = (amrex::toLower(case_type) == "forced_hit");

    pp.query("p_amb", cfg.p_amb);
    pp.query("T_amb", cfg.T_amb);

    // Exact dry-EOS base state matching p_amb and T_amb under ERF's Uniform HSE initialization
    cfg.rho_0 = cfg.p_amb / (R_d * cfg.T_amb);
    cfg.theta_0 = cfg.T_amb * std::pow(p_0 / cfg.p_amb, RdoCp);
    pp.query("rho_0", cfg.rho_0);
    pp.query("theta_0", cfg.theta_0);

    pp.query("V_0", cfg.V_0);
    pp.query("high_k_init_frac", cfg.high_k_init_frac);
    pp.query("theta_pert_amp", cfg.theta_pert_amp);
    pp.query("scalar_pert_amp", cfg.scalar_pert_amp);
    pp.query("qv_mean", cfg.qv_mean);
    pp.query("qc_mean", cfg.qc_mean);
    pp.query("qt_pert_amp", cfg.qt_pert_amp);

    pp.query("phase_x", cfg.phase_x);
    pp.query("phase_y", cfg.phase_y);
    pp.query("phase_z", cfg.phase_z);

    pp.query("eps_target", cfg.eps_target);
    pp.query("max_force_gain", cfg.max_force_gain);
    pp.query("source_std_theta", cfg.source_std_theta);
    pp.query("source_std_scalar", cfg.source_std_scalar);
    pp.query("source_std_qt", cfg.source_std_qt);
    pp.query("corr_target", cfg.corr_target);
    cfg.corr_target = amrex::max(amrex::Real(-0.995), amrex::min(amrex::Real(0.995), cfg.corr_target));

    return cfg;
}

// Deterministic k in [sqrt(2), 2]*k0 vector potential (Psi_x, Psi_y, Psi_z), cyclic-isotropic in (x,y,z)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
psi_low_x (amrex::Real x, amrex::Real y, amrex::Real z, amrex::Real k0) noexcept
{
    const amrex::Real xi = k0 * x;
    const amrex::Real eta = k0 * y;
    const amrex::Real zeta = k0 * z;
    return ( std::sin(eta + zeta + amrex::Real(0.3))
           + std::cos(eta - zeta + amrex::Real(1.1))
           + amrex::Real(0.6) * std::sin(amrex::Real(2.0) * eta + amrex::Real(2.0))
           + amrex::Real(0.6) * std::cos(amrex::Real(2.0) * zeta + amrex::Real(0.7))
           + amrex::Real(0.5) * std::sin(xi + eta + zeta + amrex::Real(1.7)) ) / k0;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
psi_low_y (amrex::Real x, amrex::Real y, amrex::Real z, amrex::Real k0) noexcept
{
    const amrex::Real xi = k0 * x;
    const amrex::Real eta = k0 * y;
    const amrex::Real zeta = k0 * z;
    return ( std::sin(zeta + xi + amrex::Real(0.9))
           + std::cos(zeta - xi + amrex::Real(2.3))
           + amrex::Real(0.6) * std::sin(amrex::Real(2.0) * zeta + amrex::Real(0.4))
           + amrex::Real(0.6) * std::cos(amrex::Real(2.0) * xi + amrex::Real(1.9))
           + amrex::Real(0.5) * std::sin(xi - eta + zeta + amrex::Real(2.8)) ) / k0;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
psi_low_z (amrex::Real x, amrex::Real y, amrex::Real z, amrex::Real k0) noexcept
{
    const amrex::Real xi = k0 * x;
    const amrex::Real eta = k0 * y;
    const amrex::Real zeta = k0 * z;
    return ( std::sin(xi + eta + amrex::Real(1.5))
           + std::cos(xi - eta + amrex::Real(0.5))
           + amrex::Real(0.6) * std::sin(amrex::Real(2.0) * xi + amrex::Real(1.3))
           + amrex::Real(0.6) * std::cos(amrex::Real(2.0) * eta + amrex::Real(2.6))
           + amrex::Real(0.5) * std::sin(xi + eta - zeta + amrex::Real(0.2)) ) / k0;
}

// Secondary k in [3, 4]*k0 vector potential to seed nonlinear triadic cascade at t = 0
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
psi_high_x (amrex::Real x, amrex::Real y, amrex::Real z, amrex::Real k0) noexcept
{
    const amrex::Real xi = k0 * x;
    const amrex::Real eta = k0 * y;
    const amrex::Real zeta = k0 * z;
    return ( std::sin(amrex::Real(2.0) * xi + amrex::Real(2.0) * eta + zeta + amrex::Real(0.6))
           + std::cos(xi - amrex::Real(3.0) * zeta + amrex::Real(2.1)) ) / (amrex::Real(3.0) * k0);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
psi_high_y (amrex::Real x, amrex::Real y, amrex::Real z, amrex::Real k0) noexcept
{
    const amrex::Real xi = k0 * x;
    const amrex::Real eta = k0 * y;
    const amrex::Real zeta = k0 * z;
    return ( std::sin(amrex::Real(2.0) * eta + amrex::Real(2.0) * zeta + xi + amrex::Real(1.4))
           + std::cos(eta - amrex::Real(3.0) * xi + amrex::Real(0.8)) ) / (amrex::Real(3.0) * k0);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
psi_high_z (amrex::Real x, amrex::Real y, amrex::Real z, amrex::Real k0) noexcept
{
    const amrex::Real xi = k0 * x;
    const amrex::Real eta = k0 * y;
    const amrex::Real zeta = k0 * z;
    return ( std::sin(amrex::Real(2.0) * zeta + amrex::Real(2.0) * xi + eta + amrex::Real(2.5))
           + std::cos(zeta - amrex::Real(3.0) * eta + amrex::Real(1.2)) ) / (amrex::Real(3.0) * k0);
}

// Discretely divergence-free MAC face curl f0 = curl_h(Psi_low) at x-, y-, z-faces
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
force_pattern_u (int i, int j, int k,
                 const amrex::Real* prob_lo, const amrex::Real* dx, amrex::Real k0) noexcept
{
    const amrex::Real x  = prob_lo[0] + static_cast<amrex::Real>(i) * dx[0];
    const amrex::Real y0 = prob_lo[1] + static_cast<amrex::Real>(j) * dx[1];
    const amrex::Real y1 = prob_lo[1] + static_cast<amrex::Real>(j + 1) * dx[1];
    const amrex::Real yc = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
    const amrex::Real z0 = prob_lo[2] + static_cast<amrex::Real>(k) * dx[2];
    const amrex::Real z1 = prob_lo[2] + static_cast<amrex::Real>(k + 1) * dx[2];
    const amrex::Real zc = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];

    const amrex::Real dpsi_z_dy = (psi_low_z(x, y1, zc, k0) - psi_low_z(x, y0, zc, k0)) / dx[1];
    const amrex::Real dpsi_y_dz = (psi_low_y(x, yc, z1, k0) - psi_low_y(x, yc, z0, k0)) / dx[2];
    return dpsi_z_dy - dpsi_y_dz;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
force_pattern_v (int i, int j, int k,
                 const amrex::Real* prob_lo, const amrex::Real* dx, amrex::Real k0) noexcept
{
    const amrex::Real x0 = prob_lo[0] + static_cast<amrex::Real>(i) * dx[0];
    const amrex::Real x1 = prob_lo[0] + static_cast<amrex::Real>(i + 1) * dx[0];
    const amrex::Real xc = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
    const amrex::Real y  = prob_lo[1] + static_cast<amrex::Real>(j) * dx[1];
    const amrex::Real z0 = prob_lo[2] + static_cast<amrex::Real>(k) * dx[2];
    const amrex::Real z1 = prob_lo[2] + static_cast<amrex::Real>(k + 1) * dx[2];
    const amrex::Real zc = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];

    const amrex::Real dpsi_x_dz = (psi_low_x(xc, y, z1, k0) - psi_low_x(xc, y, z0, k0)) / dx[2];
    const amrex::Real dpsi_z_dx = (psi_low_z(x1, y, zc, k0) - psi_low_z(x0, y, zc, k0)) / dx[0];
    return dpsi_x_dz - dpsi_z_dx;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
force_pattern_w (int i, int j, int k,
                 const amrex::Real* prob_lo, const amrex::Real* dx, amrex::Real k0) noexcept
{
    const amrex::Real x0 = prob_lo[0] + static_cast<amrex::Real>(i) * dx[0];
    const amrex::Real x1 = prob_lo[0] + static_cast<amrex::Real>(i + 1) * dx[0];
    const amrex::Real xc = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
    const amrex::Real y0 = prob_lo[1] + static_cast<amrex::Real>(j) * dx[1];
    const amrex::Real y1 = prob_lo[1] + static_cast<amrex::Real>(j + 1) * dx[1];
    const amrex::Real yc = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
    const amrex::Real z  = prob_lo[2] + static_cast<amrex::Real>(k) * dx[2];

    const amrex::Real dpsi_y_dx = (psi_low_y(x1, yc, z, k0) - psi_low_y(x0, yc, z, k0)) / dx[0];
    const amrex::Real dpsi_x_dy = (psi_low_x(xc, y1, z, k0) - psi_low_x(xc, y0, z, k0)) / dx[1];
    return dpsi_y_dx - dpsi_x_dy;
}

// Orthogonal zero-mean unit-variance scalar modes (the same modes as the pseudo-spectral
// reference used to verify this setup)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
scalar_modes_ab (amrex::Real x, amrex::Real y, amrex::Real z, amrex::Real k0,
                 amrex::Real& mode_a, amrex::Real& mode_b) noexcept
{
    constexpr amrex::Real ph0 = amrex::Real(0.7123889803846898);
    constexpr amrex::Real ph1 = amrex::Real(4.1887902047863905);
    constexpr amrex::Real ph2 = amrex::Real(2.3561944901923450);
    constexpr amrex::Real ph3 = amrex::Real(5.4977871437821380);
    constexpr amrex::Real ph4 = amrex::Real(1.2566370614359172);
    // Exact RMS of mode_a and mode_b = sqrt((1 + 0.64 + 0.64 + 0.1225)/2) = 1.55 / sqrt(2)
    constexpr amrex::Real inv_std = amrex::Real(0.9123958476762812);

    const amrex::Real raw_a = std::sin(k0 * z + ph0)
                            + amrex::Real(0.8) * std::cos(k0 * x + ph1)
                            + amrex::Real(0.8) * std::sin(k0 * y + ph2)
                            + amrex::Real(0.35) * std::cos(k0 * (x + z) + ph3);
    const amrex::Real raw_b = std::cos(k0 * z + ph0)
                            - amrex::Real(0.8) * std::sin(k0 * x + ph1)
                            + amrex::Real(0.8) * std::cos(k0 * y + ph2)
                            - amrex::Real(0.35) * std::sin(k0 * (y - z) + ph4);
    mode_a = raw_a * inv_std;
    mode_b = raw_b * inv_std;
}

// The setup assumes a cubic, triply periodic, anelastic domain on a flat mesh with uniform dz
// and without gravity: k0 is taken from
// the x extent alone, the forcing patterns are periodic in all three directions, and only the
// anelastic dycore treats z as periodic.  The erf.add_custom_*_forcing flags switch each forcing
// on or off; a theta or qt source that is on also needs a three-dimensional source array and
// primitive-variable units, or it would be applied as a single column or with the wrong units.
inline void
validate (const Config& cfg, const SolverChoice& sc, const amrex::GeometryData& geomdata)
{
    const amrex::Real Lx = geomdata.ProbHi(0) - geomdata.ProbLo(0);
    const amrex::Real Ly = geomdata.ProbHi(1) - geomdata.ProbLo(1);
    const amrex::Real Lz = geomdata.ProbHi(2) - geomdata.ProbLo(2);
    const amrex::Real tol = amrex::Real(1.e-6) * Lx;
    if (std::abs(Ly - Lx) > tol || std::abs(Lz - Lx) > tol) {
        amrex::Abort("hit_anelastic: the domain must be a cube (equal x, y and z extents)");
    }
    if (!geomdata.isPeriodic(0) || !geomdata.isPeriodic(1) || !geomdata.isPeriodic(2)) {
        amrex::Abort("hit_anelastic: the domain must be periodic in x, y and z (geometry.is_periodic = 1 1 1)");
    }
    // A stretched mesh sets terrain_type = StaticFittedMesh, so this also excludes it; gravity,
    //    which a domain periodic in z cannot have, is stopped earlier by ERF::init_phys_bcs
    if (sc.terrain_type != TerrainType::None) {
        amrex::Abort("hit_anelastic: needs a flat mesh with uniform dz (erf.terrain_type = None)");
    }

    for (const auto& ct : sc.compressibility_type) {
        if (ct != CompressibilityType::Anelastic) {
            amrex::Abort("hit_anelastic: needs erf.compressibility_type = Anelastic on every level");
        }
    }
    if (!cfg.is_forced_hit) { return; }

    if (sc.custom_rhotheta_forcing && cfg.source_std_theta != zero &&
        (!sc.spatial_rhotheta_forcing || !sc.custom_forcing_prim_vars)) {
        amrex::Abort("hit_anelastic: a theta source (erf.add_custom_rhotheta_forcing with prob.source_std_theta) "
                     "needs erf.spatial_rhotheta_forcing and erf.custom_forcing_uses_primitive_vars = true");
    }
    if (sc.custom_moisture_forcing && cfg.source_std_qt != zero &&
        (!sc.spatial_moisture_forcing || !sc.custom_forcing_prim_vars)) {
        amrex::Abort("hit_anelastic: a qt source (erf.add_custom_moisture_forcing with prob.source_std_qt) "
                     "needs erf.spatial_moisture_forcing and erf.custom_forcing_uses_primitive_vars = true");
    }
}

inline void
init_custom_pert (const Config& cfg,
                  const amrex::Box& bx,
                  const amrex::Array4<amrex::Real>& state_pert,
                  const amrex::Array4<const amrex::Real>& r_hse,
                  const amrex::GeometryData& geomdata,
                  const SolverChoice& sc)
{
    validate(cfg, sc, geomdata);

    const amrex::Real Lx = geomdata.ProbHi(0) - geomdata.ProbLo(0);
    const amrex::Real k0 = amrex::Real(2.0) * PI / Lx;
    const bool has_moisture = (sc.moisture_type != MoistureType::None);

    amrex::ParallelFor(bx, [=,zero_d=zero,one_d=one] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const amrex::Real* prob_lo = geomdata.ProbLo();
        const amrex::Real* dx = geomdata.CellSize();
        const amrex::Real x = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
        const amrex::Real y = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
        const amrex::Real z = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];
        const amrex::Real rho0 = r_hse(i, j, k);

        if (!cfg.is_forced_hit) {
            const amrex::Real xs = k0 * x + cfg.phase_x;
            const amrex::Real ys = k0 * y + cfg.phase_y;
            const amrex::Real zs = k0 * z + cfg.phase_z;
            const amrex::Real th_p = cfg.theta_pert_amp * std::sin(xs) * std::sin(ys) * std::cos(zs);
            const amrex::Real sc_p = cfg.scalar_pert_amp * std::cos(xs) * std::sin(ys) * std::sin(zs);
            state_pert(i, j, k, RhoTheta_comp)  = rho0 * th_p;
            state_pert(i, j, k, RhoScalar_comp) = rho0 * sc_p;
            if (has_moisture) {
                state_pert(i, j, k, RhoQ1_comp) = rho0 * (cfg.qv_mean + cfg.qt_pert_amp * sc_p);
                state_pert(i, j, k, RhoQ2_comp) = rho0 * cfg.qc_mean;
            }
        } else {
            amrex::Real mode_a = zero, mode_b = zero;
            scalar_modes_ab(x, y, z, k0, mode_a, mode_b);
            const amrex::Real rc = cfg.corr_target;
            const amrex::Real orth = std::sqrt(amrex::max(zero_d, one_d - rc * rc));
            const amrex::Real mode_q = rc * mode_a + orth * mode_b;

            state_pert(i, j, k, RhoTheta_comp)  = rho0 * (cfg.theta_pert_amp * mode_a);
            state_pert(i, j, k, RhoScalar_comp) = rho0 * (cfg.scalar_pert_amp * mode_q);
            if (has_moisture) {
                const amrex::Real qv_loc = amrex::max(zero_d, cfg.qv_mean + cfg.qt_pert_amp * mode_q);
                state_pert(i, j, k, RhoQ1_comp) = rho0 * qv_loc;
                state_pert(i, j, k, RhoQ2_comp) = rho0 * cfg.qc_mean;
            }
        }
    });
}

inline void
init_custom_pert_vels (const Config& cfg,
                       const amrex::Box& xbx,
                       const amrex::Box& ybx,
                       const amrex::Box& zbx,
                       const amrex::Array4<amrex::Real>& x_vel_pert,
                       const amrex::Array4<amrex::Real>& y_vel_pert,
                       const amrex::Array4<amrex::Real>& z_vel_pert,
                       const amrex::GeometryData& geomdata)
{
    const amrex::Real Lx = geomdata.ProbHi(0) - geomdata.ProbLo(0);
    const amrex::Real k0 = amrex::Real(2.0) * PI / Lx;

    if (!cfg.is_forced_hit) {
        amrex::ParallelFor(xbx, ybx, zbx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real xs = k0 * (prob_lo[0] + static_cast<amrex::Real>(i) * dx[0]) + cfg.phase_x;
            const amrex::Real ys = k0 * (prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1]) + cfg.phase_y;
            const amrex::Real zs = k0 * (prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2]) + cfg.phase_z;
            x_vel_pert(i, j, k) = cfg.V_0 * std::sin(xs) * std::cos(ys) * std::cos(zs);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real xs = k0 * (prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0]) + cfg.phase_x;
            const amrex::Real ys = k0 * (prob_lo[1] + static_cast<amrex::Real>(j) * dx[1]) + cfg.phase_y;
            const amrex::Real zs = k0 * (prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2]) + cfg.phase_z;
            y_vel_pert(i, j, k) = -cfg.V_0 * std::cos(xs) * std::sin(ys) * std::cos(zs);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            z_vel_pert(i, j, k) = zero;
        });
    } else {
        // Forced HIT initial velocity: V_0 * (curl_h Psi_low + high_k_init_frac * curl_h Psi_high)
        // Normalized by analytical single-component RMS of curl(Psi_low) ~ 2.094039
        constexpr amrex::Real inv_rms_u0 = amrex::Real(1.0 / 2.0940391591371923);
        const amrex::Real amp_low  = cfg.V_0 * inv_rms_u0;
        const amrex::Real amp_high = cfg.V_0 * cfg.high_k_init_frac * inv_rms_u0;

        amrex::ParallelFor(xbx, ybx, zbx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real x  = prob_lo[0] + static_cast<amrex::Real>(i) * dx[0];
            const amrex::Real y0 = prob_lo[1] + static_cast<amrex::Real>(j) * dx[1];
            const amrex::Real y1 = prob_lo[1] + static_cast<amrex::Real>(j + 1) * dx[1];
            const amrex::Real yc = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
            const amrex::Real z0 = prob_lo[2] + static_cast<amrex::Real>(k) * dx[2];
            const amrex::Real z1 = prob_lo[2] + static_cast<amrex::Real>(k + 1) * dx[2];
            const amrex::Real zc = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];

            const amrex::Real u_low = force_pattern_u(i, j, k, prob_lo, dx, k0);
            const amrex::Real u_high =
                (psi_high_z(x, y1, zc, k0) - psi_high_z(x, y0, zc, k0)) / dx[1]
              - (psi_high_y(x, yc, z1, k0) - psi_high_y(x, yc, z0, k0)) / dx[2];
            x_vel_pert(i, j, k) = amp_low * u_low + amp_high * u_high;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real x0 = prob_lo[0] + static_cast<amrex::Real>(i) * dx[0];
            const amrex::Real x1 = prob_lo[0] + static_cast<amrex::Real>(i + 1) * dx[0];
            const amrex::Real xc = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
            const amrex::Real y  = prob_lo[1] + static_cast<amrex::Real>(j) * dx[1];
            const amrex::Real z0 = prob_lo[2] + static_cast<amrex::Real>(k) * dx[2];
            const amrex::Real z1 = prob_lo[2] + static_cast<amrex::Real>(k + 1) * dx[2];
            const amrex::Real zc = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];

            const amrex::Real v_low = force_pattern_v(i, j, k, prob_lo, dx, k0);
            const amrex::Real v_high =
                (psi_high_x(xc, y, z1, k0) - psi_high_x(xc, y, z0, k0)) / dx[2]
              - (psi_high_z(x1, y, zc, k0) - psi_high_z(x0, y, zc, k0)) / dx[0];
            y_vel_pert(i, j, k) = amp_low * v_low + amp_high * v_high;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real x0 = prob_lo[0] + static_cast<amrex::Real>(i) * dx[0];
            const amrex::Real x1 = prob_lo[0] + static_cast<amrex::Real>(i + 1) * dx[0];
            const amrex::Real xc = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
            const amrex::Real y0 = prob_lo[1] + static_cast<amrex::Real>(j) * dx[1];
            const amrex::Real y1 = prob_lo[1] + static_cast<amrex::Real>(j + 1) * dx[1];
            const amrex::Real yc = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
            const amrex::Real z  = prob_lo[2] + static_cast<amrex::Real>(k) * dx[2];

            const amrex::Real w_low = force_pattern_w(i, j, k, prob_lo, dx, k0);
            const amrex::Real w_high =
                (psi_high_y(x1, yc, z, k0) - psi_high_y(x0, yc, z, k0)) / dx[0]
              - (psi_high_x(xc, y1, z, k0) - psi_high_x(xc, y0, z, k0)) / dx[1];
            z_vel_pert(i, j, k) = amp_low * w_low + amp_high * w_high;
        });
    }
}

inline void
update_theta_source (const Config& cfg,
                     amrex::MultiFab* src,
                     const amrex::Geometry& geom)
{
    if (!cfg.active || !cfg.is_forced_hit || src == nullptr || src->empty()) { return; }
    const amrex::Real Lx = geom.ProbHi(0) - geom.ProbLo(0);
    const amrex::Real k0 = amrex::Real(2.0) * PI / Lx;
    const auto geomdata = geom.data();

    for (amrex::MFIter mfi(*src, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        const amrex::Array4<amrex::Real>& src_arr = src->array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real x = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
            const amrex::Real y = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
            const amrex::Real z = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];
            amrex::Real mode_a = zero, mode_b = zero;
            scalar_modes_ab(x, y, z, k0, mode_a, mode_b);
            src_arr(i, j, k) = cfg.source_std_theta * mode_a;
        });
    }
}

inline void
update_qt_source (const Config& cfg,
                  amrex::MultiFab* qsrc,
                  const amrex::Geometry& geom)
{
    if (!cfg.active || !cfg.is_forced_hit || qsrc == nullptr || qsrc->empty()) { return; }
    const amrex::Real Lx = geom.ProbHi(0) - geom.ProbLo(0);
    const amrex::Real k0 = amrex::Real(2.0) * PI / Lx;
    const amrex::Real rc = cfg.corr_target;
    const amrex::Real orth = std::sqrt(amrex::max(zero, one - rc * rc));
    const auto geomdata = geom.data();

    for (amrex::MFIter mfi(*qsrc, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        const amrex::Array4<amrex::Real>& qsrc_arr = qsrc->array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real x = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
            const amrex::Real y = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
            const amrex::Real z = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];
            amrex::Real mode_a = zero, mode_b = zero;
            scalar_modes_ab(x, y, z, k0, mode_a, mode_b);
            qsrc_arr(i, j, k) = cfg.source_std_qt * (rc * mode_a + orth * mode_b);
        });
    }
}

inline void
add_passive_scalar_source (const Config& cfg,
                           const amrex::MultiFab& cons_state,
                           amrex::MultiFab& cc_src,
                           const amrex::Geometry& geom)
{
    if (!cfg.active || !cfg.is_forced_hit || cfg.source_std_scalar == zero) { return; }
    const amrex::Real Lx = geom.ProbHi(0) - geom.ProbLo(0);
    const amrex::Real k0 = amrex::Real(2.0) * PI / Lx;
    const amrex::Real rc = cfg.corr_target;
    const amrex::Real orth = std::sqrt(amrex::max(zero, one - rc * rc));
    const auto geomdata = geom.data();

    for (amrex::MFIter mfi(cc_src, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        const amrex::Array4<const amrex::Real>& state_arr = cons_state.const_array(mfi);
        const amrex::Array4<amrex::Real>& src_arr = cc_src.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real x = prob_lo[0] + (static_cast<amrex::Real>(i) + myhalf) * dx[0];
            const amrex::Real y = prob_lo[1] + (static_cast<amrex::Real>(j) + myhalf) * dx[1];
            const amrex::Real z = prob_lo[2] + (static_cast<amrex::Real>(k) + myhalf) * dx[2];
            amrex::Real mode_a = zero, mode_b = zero;
            scalar_modes_ab(x, y, z, k0, mode_a, mode_b);
            const amrex::Real s_q = cfg.source_std_scalar * (rc * mode_a + orth * mode_b);
            src_arr(i, j, k, RhoScalar_comp) += state_arr(i, j, k, Rho_comp) * s_q;
        });
    }
}

inline void
add_constant_power_momentum_forcing (const Config& cfg,
                                     const amrex::MultiFab& cons_state,
                                     const amrex::MultiFab& xvel,
                                     const amrex::MultiFab& yvel,
                                     const amrex::MultiFab& zvel,
                                     amrex::MultiFab& xmom_src,
                                     amrex::MultiFab& ymom_src,
                                     amrex::MultiFab& zmom_src,
                                     const amrex::Geometry& geom)
{
    if (!cfg.active || !cfg.is_forced_hit || cfg.eps_target <= zero) { return; }

    // The mean power below divides by the number of cells in the level's domain, so the level's
    // grids must cover all of it
    if (cons_state.boxArray().numPts() != geom.Domain().numPts()) {
        amrex::Abort("hit_anelastic: the constant-power forcing needs a level that covers the whole domain");
    }

    const amrex::Real Lx = geom.ProbHi(0) - geom.ProbLo(0);
    const amrex::Real k0 = amrex::Real(2.0) * PI / Lx;
    const auto geomdata = geom.data();

    // 1. Global volume-averaged mechanical power <u . f0> over unique periodic faces (valid cell box)
    amrex::ReduceOps<amrex::ReduceOpSum> reduce_op;
    amrex::ReduceData<amrex::Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (amrex::MFIter mfi(cons_state, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        const amrex::Array4<const amrex::Real>& u = xvel.const_array(mfi);
        const amrex::Array4<const amrex::Real>& v = yvel.const_array(mfi);
        const amrex::Array4<const amrex::Real>& w = zvel.const_array(mfi);

        reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real f0x = force_pattern_u(i, j, k, prob_lo, dx, k0);
            const amrex::Real f0y = force_pattern_v(i, j, k, prob_lo, dx, k0);
            const amrex::Real f0z = force_pattern_w(i, j, k, prob_lo, dx, k0);
            return {u(i, j, k) * f0x + v(i, j, k) * f0y + w(i, j, k) * f0z};
        });
    }

    amrex::Real dot_sum = amrex::get<0>(reduce_data.value(reduce_op));
    amrex::ParallelDescriptor::ReduceRealSum(dot_sum);

    const amrex::Real n_pts = static_cast<amrex::Real>(geom.Domain().d_numPts());
    const amrex::Real power_raw = dot_sum / n_pts;

    amrex::Real alpha = zero;
    if (std::abs(power_raw) > amrex::Real(1.0e-14)) {
        alpha = cfg.eps_target / power_raw;
        alpha = amrex::max(-cfg.max_force_gain, amrex::min(cfg.max_force_gain, alpha));
    } else {
        alpha = amrex::Real(0.05);
    }

    // 2. Apply rho_face * alpha * f0 on all valid nodal faces (including shared periodic faces)
    for (amrex::MFIter mfi(cons_state, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box tbx = mfi.nodaltilebox(0);
        const amrex::Box tby = mfi.nodaltilebox(1);
        const amrex::Box tbz = mfi.nodaltilebox(2);

        const amrex::Array4<const amrex::Real>& cell_data = cons_state.const_array(mfi);
        const amrex::Array4<amrex::Real>& xsrc = xmom_src.array(mfi);
        const amrex::Array4<amrex::Real>& ysrc = ymom_src.array(mfi);
        const amrex::Array4<amrex::Real>& zsrc = zmom_src.array(mfi);

        amrex::ParallelFor(tbx, tby, tbz,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real rho_face = myhalf * (cell_data(i, j, k, Rho_comp) + cell_data(i - 1, j, k, Rho_comp));
            xsrc(i, j, k) += rho_face * alpha * force_pattern_u(i, j, k, prob_lo, dx, k0);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real rho_face = myhalf * (cell_data(i, j, k, Rho_comp) + cell_data(i, j - 1, k, Rho_comp));
            ysrc(i, j, k) += rho_face * alpha * force_pattern_v(i, j, k, prob_lo, dx, k0);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const amrex::Real* prob_lo = geomdata.ProbLo();
            const amrex::Real* dx = geomdata.CellSize();
            const amrex::Real rho_face = myhalf * (cell_data(i, j, k, Rho_comp) + cell_data(i, j, k - 1, Rho_comp));
            zsrc(i, j, k) += rho_face * alpha * force_pattern_w(i, j, k, prob_lo, dx, k0);
        });
    }
}

} // namespace erf_hit_anelastic

#endif
