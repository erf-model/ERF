#ifndef ERF_HIT_ANELASTIC_H_
#define ERF_HIT_ANELASTIC_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <type_traits>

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
    bool transport_scalar = true;
    bool has_moisture = false;
    std::uint32_t anelastic_level_mask = 0u;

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

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool is_level_anelastic (int lev) const noexcept
    {
        return (lev >= 0 && lev < 32) && (((anelastic_level_mask >> lev) & 1u) != 0u);
    }
};

static_assert(std::is_trivially_copyable_v<Config>,
              "erf_hit_anelastic::Config must remain trivially copyable for GPU kernels");

struct StageGain
{
    double time = 0.0;
    amrex::Real alpha = amrex::Real(0.0);
};

struct RuntimeState
{
    std::array<StageGain, 4> l0_stages{};
    int num_l0_stages = 0;
    bool fine_seen_since_l0 = false;
    std::uint32_t warned_fine_mask = 0u;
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

    bool legacy_rhotheta_forcing = false;
    bool legacy_moisture_forcing = false;
    pp_erf.query("add_custom_rhotheta_forcing", legacy_rhotheta_forcing);
    pp_erf.query("add_custom_moisture_forcing", legacy_moisture_forcing);
    if (legacy_rhotheta_forcing) {
        amrex::Abort("hit_anelastic: erf.add_custom_rhotheta_forcing is not used by hit_anelastic; "
                     "enable erf.add_custom_scalar_forcing = true with prob.source_std_theta instead");
    }
    if (legacy_moisture_forcing) {
        amrex::Abort("hit_anelastic: erf.add_custom_moisture_forcing is not used by hit_anelastic; "
                     "enable erf.add_custom_scalar_forcing = true with prob.source_std_qt instead");
    }

    pp_erf.query("transport_scalar", cfg.transport_scalar);
    MoistureType moisture_model = MoistureType::None;
    pp_erf.query_enum_case_insensitive("moisture_model", moisture_model);
    cfg.has_moisture = (moisture_model != MoistureType::None);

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
    if (!std::isfinite(cfg.max_force_gain) || cfg.max_force_gain < zero) {
        amrex::Abort("hit_anelastic: prob.max_force_gain must be finite and >= 0");
    }
    pp.query("source_std_theta", cfg.source_std_theta);
    pp.query("source_std_scalar", cfg.source_std_scalar);
    pp.query("source_std_qt", cfg.source_std_qt);
    pp.query("corr_target", cfg.corr_target);
    cfg.corr_target = amrex::max(amrex::Real(-0.995), amrex::min(amrex::Real(0.995), cfg.corr_target));

    int max_level = 0;
    amrex::ParmParse pp_amr("amr");
    pp_amr.query("max_level", max_level);
    amrex::Vector<std::string> ct_strs;
    pp_erf.queryarr("compressibility_type", ct_strs);
    int anelastic_Deprecated = 0;
    const bool has_dep_anelastic = pp_erf.query("anelastic", anelastic_Deprecated);
    const int nlev_mask = amrex::min(max_level + 1, 32);
    for (int lev = 0; lev < nlev_mask; ++lev) {
        bool is_anel = false;
        if (!ct_strs.empty()) {
            const std::string& s = (static_cast<int>(ct_strs.size()) == 1)
                                 ? ct_strs[0]
                                 : ct_strs[amrex::min(lev, static_cast<int>(ct_strs.size()) - 1)];
            is_anel = (amrex::toLower(s) == "anelastic");
        } else if (has_dep_anelastic) {
            is_anel = (anelastic_Deprecated != 0);
        }
        if (is_anel) {
            cfg.anelastic_level_mask |= (std::uint32_t(1u) << lev);
        }
    }

    if (cfg.is_forced_hit) {
        bool custom_scalar_forcing = false;
        pp_erf.query("add_custom_scalar_forcing", custom_scalar_forcing);
        if (custom_scalar_forcing) {
            if (cfg.source_std_scalar != zero && !cfg.transport_scalar) {
                amrex::Abort("hit_anelastic: nonzero prob.source_std_scalar with erf.add_custom_scalar_forcing "
                             "requires erf.transport_scalar = true");
            }
            if (cfg.source_std_qt != zero && !cfg.has_moisture) {
                amrex::Abort("hit_anelastic: nonzero prob.source_std_qt with erf.add_custom_scalar_forcing "
                             "requires an active erf.moisture_model (not None)");
            }
        }

        bool custom_momentum_forcing = false;
        pp_erf.query("add_custom_momentum_forcing", custom_momentum_forcing);
        if (custom_momentum_forcing && cfg.eps_target > zero && max_level > 0) {
            if (amrex::ParallelDescriptor::IOProcessor()) {
                amrex::Warning("[hit_anelastic] amr.max_level > 0 with constant-power momentum forcing: "
                               "box-wide forcing gain alpha(t) is computed on level 0 and reused/interpolated "
                               "on refined levels > 0 for coarse/fine forcing continuity.");
            }
        }
    }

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

// The setup assumes a cubic, triply periodic domain on a flat mesh with uniform dz and without
// gravity, where every level's dycore treats z as periodic (SolverChoice::dycore_periodic_z): k0
// is taken from the x extent alone and the forcing patterns are periodic in all three directions.
// Scalar, theta and qt tendencies are applied together as conserved 3-D cell-centered sources
// through erf.add_custom_scalar_forcing.
inline void
validate (const Config& /*cfg*/, const SolverChoice& sc, const amrex::GeometryData& geomdata)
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

    for (int lev = 0; lev < static_cast<int>(sc.compressibility_type.size()); ++lev) {
        if (!sc.dycore_periodic_z(geomdata.isPeriodic(2), lev)) {
            amrex::Abort("hit_anelastic: every level needs a z-periodic dycore configuration "
                         "(flat mesh with Anelastic, or FullyCompressible with RK3_NoSubstepping)");
        }
    }
}

inline void
validate_amr_level_boxes (const Config& cfg,
                          int level,
                          const amrex::BoxArray& ba,
                          const amrex::Geometry& geom)
{
    if (level <= 0 || !cfg.is_level_anelastic(level)) { return; }
    const amrex::Box& dom = geom.Domain();
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (!geom.isPeriodic(d)) { continue; }
        bool touches_periodic_bdy = false;
        for (int ib = 0; ib < static_cast<int>(ba.size()); ++ib) {
            if (ba[ib].smallEnd(d) == dom.smallEnd(d) ||
                ba[ib].bigEnd(d)   == dom.bigEnd(d)) {
                touches_periodic_bdy = true;
                break;
            }
        }
        if (!touches_periodic_bdy) { continue; }
        for (int ib = 0; ib < static_cast<int>(ba.size()); ++ib) {
            amrex::Box full_span(ba[ib]);
            full_span.setSmall(d, dom.smallEnd(d));
            full_span.setBig(d, dom.bigEnd(d));
            if (!ba.contains(full_span)) {
                amrex::Abort("hit_anelastic: on an anelastic refined level (level > 0), refined patches "
                             "may not touch or straddle a periodic domain boundary unless they span that "
                             "periodic direction completely; keep refined patches strictly inside [prob_lo, prob_hi]");
            }
        }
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
record_l0_stage_gain (RuntimeState& rt, double time, amrex::Real alpha) noexcept
{
    if (rt.fine_seen_since_l0) {
        rt.num_l0_stages = 0;
        rt.fine_seen_since_l0 = false;
    }
    constexpr double tol = 1.0e-12;
    for (int m = 0; m < rt.num_l0_stages; ++m) {
        if (std::abs(rt.l0_stages[m].time - time) <= tol) {
            rt.l0_stages[m].alpha = alpha;
            return;
        }
    }
    if (rt.num_l0_stages == static_cast<int>(rt.l0_stages.size())) {
        for (int m = 1; m < rt.num_l0_stages; ++m) {
            rt.l0_stages[m - 1] = rt.l0_stages[m];
        }
        rt.l0_stages[rt.num_l0_stages - 1] = StageGain{time, alpha};
    } else {
        rt.l0_stages[rt.num_l0_stages++] = StageGain{time, alpha};
    }
}

inline amrex::Real
lookup_l0_stage_gain (const RuntimeState& rt, double time)
{
    if (rt.num_l0_stages <= 0) {
        amrex::Abort("hit_anelastic: refined-level momentum forcing requires level-0 stage gain history");
    }
    constexpr double tol = 1.0e-12;
    int lo_idx = -1;
    int hi_idx = -1;
    double best_lo_t = -std::numeric_limits<double>::infinity();
    double best_hi_t =  std::numeric_limits<double>::infinity();
    int nearest_idx = 0;
    double nearest_dt = std::abs(rt.l0_stages[0].time - time);

    for (int m = 0; m < rt.num_l0_stages; ++m) {
        const double tm = rt.l0_stages[m].time;
        const double dt_abs = std::abs(tm - time);
        if (dt_abs <= tol) {
            return rt.l0_stages[m].alpha;
        }
        if (dt_abs < nearest_dt) {
            nearest_dt = dt_abs;
            nearest_idx = m;
        }
        if (tm <= time && tm > best_lo_t) {
            best_lo_t = tm;
            lo_idx = m;
        }
        if (tm >= time && tm < best_hi_t) {
            best_hi_t = tm;
            hi_idx = m;
        }
    }

    if (lo_idx >= 0 && hi_idx >= 0 && (best_hi_t - best_lo_t) > tol) {
        const amrex::Real w = static_cast<amrex::Real>((time - best_lo_t) / (best_hi_t - best_lo_t));
        return (one - w) * rt.l0_stages[lo_idx].alpha + w * rt.l0_stages[hi_idx].alpha;
    }
    return rt.l0_stages[nearest_idx].alpha;
}

inline void
add_scalar_sources (const Config& cfg,
                    int level,
                    const amrex::MultiFab& cons_state,
                    amrex::MultiFab& cc_src,
                    const amrex::Geometry& geom)
{
    if (!cfg.active) { return; }
    validate_amr_level_boxes(cfg, level, cons_state.boxArray(), geom);
    if (!cfg.is_forced_hit) { return; }

    const bool do_theta  = (cfg.source_std_theta != zero);
    const bool do_scalar = (cfg.source_std_scalar != zero && cfg.transport_scalar &&
                            cc_src.nComp() > RhoScalar_comp);
    const bool do_qt     = (cfg.source_std_qt != zero && cfg.has_moisture &&
                            cc_src.nComp() > RhoQ1_comp);
    if (!do_theta && !do_scalar && !do_qt) { return; }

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
            const amrex::Real mode_q = rc * mode_a + orth * mode_b;
            const amrex::Real rho = state_arr(i, j, k, Rho_comp);
            if (do_theta) {
                src_arr(i, j, k, RhoTheta_comp) += rho * (cfg.source_std_theta * mode_a);
            }
            if (do_scalar) {
                src_arr(i, j, k, RhoScalar_comp) += rho * (cfg.source_std_scalar * mode_q);
            }
            if (do_qt) {
                src_arr(i, j, k, RhoQ1_comp) += rho * (cfg.source_std_qt * mode_q);
            }
        });
    }
}

inline void
add_constant_power_momentum_forcing (const Config& cfg,
                                     RuntimeState& rt,
                                     int level,
                                     const double& time,
                                     const amrex::MultiFab& cons_state,
                                     const amrex::MultiFab& xvel,
                                     const amrex::MultiFab& yvel,
                                     const amrex::MultiFab& zvel,
                                     amrex::MultiFab& xmom_src,
                                     amrex::MultiFab& ymom_src,
                                     amrex::MultiFab& zmom_src,
                                     const amrex::Geometry& geom)
{
    if (!cfg.active) { return; }
    validate_amr_level_boxes(cfg, level, cons_state.boxArray(), geom);
    if (!cfg.is_forced_hit || cfg.eps_target <= zero) { return; }

    const amrex::Real Lx = geom.ProbHi(0) - geom.ProbLo(0);
    const amrex::Real k0 = amrex::Real(2.0) * PI / Lx;
    const auto geomdata = geom.data();

    amrex::Real alpha = zero;
    if (level == 0) {
        if (cons_state.boxArray().numPts() != geom.Domain().numPts()) {
            amrex::Abort("hit_anelastic: level 0 must cover the whole domain for constant-power forcing");
        }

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

        if (std::abs(power_raw) > amrex::Real(1.0e-14)) {
            alpha = cfg.eps_target / power_raw;
        } else {
            alpha = amrex::Real(0.05);
        }
        alpha = amrex::max(-cfg.max_force_gain, amrex::min(cfg.max_force_gain, alpha));
        record_l0_stage_gain(rt, time, alpha);
    } else {
        rt.fine_seen_since_l0 = true;
        alpha = lookup_l0_stage_gain(rt, time);
        if (level < 32 && ((rt.warned_fine_mask >> level) & 1u) == 0u) {
            rt.warned_fine_mask |= (std::uint32_t(1u) << level);
            if (amrex::ParallelDescriptor::IOProcessor()) {
                amrex::Warning("[hit_anelastic] Reusing/interpolating level-0 box-wide forcing gain alpha(t) "
                               "on refined level " + std::to_string(level) +
                               " for coarse/fine forcing continuity.");
            }
        }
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
