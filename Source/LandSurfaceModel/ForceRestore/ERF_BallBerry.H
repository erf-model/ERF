#ifndef ERF_BALL_BERRY_H_
#define ERF_BALL_BERRY_H_

/**
 * @file ERF_BallBerry.H
 * @brief Ball-Berry canopy resistance of the force-restore balance
 * (erf.radiation.seb_stomatal_resistance = ball_berry), beside the Jarvis form of
 * ERF_SimplifiedSEB.H.
 *
 * The leaf model is that of Noah-MP's canopy-resistance option 1, its default
 * (Submodules/Noah-MP/src/ResistanceCanopyStomataBallBerryMod.F90), for C3 plants: every
 * vegetated category of the MODIS table is C3. The stomata open with photosynthesis and the
 * relative humidity at the leaf, and close as either falls:
 *
 *   1 / r_s = m A p h / c_s + b,
 *
 * A the photosynthesis, h the relative humidity in the leaf's boundary layer, c_s the CO2
 * pressure at the leaf surface, and m and b the slope and least conductance (MP, BP).
 *
 * Noah-MP solves it for a sunlit and a shaded leaf, with the light its canopy radiation
 * gives each and the humidity of the canopy air. Here one leaf stands for the canopy, as in
 * the Jarvis form: it takes the mean light of the leaves, the skin temperature and the
 * humidity of the air at the surface layer's reference height, or with
 * erf.radiation.seb_soil_under_canopy of the canopy air (ERF_CanopyAir.H).
 */

#include <AMReX_Algorithm.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <cmath>

#include "ERF_NoahMPVegetationTable.H"

namespace erf_ball_berry {

/**
 * The leaf's boundary-layer resistance [s/m]. Noah-MP forms it from the wind in the canopy
 * and holds it within 5-50 s/m (ResistanceLeafToGroundMod); the balance has no canopy wind,
 * so it takes one value inside those limits.
 */
inline constexpr amrex::Real leaf_boundary_resistance = amrex::Real(30.0);

/** What the leaf model takes from its surroundings and from the land-use category. */
struct Leaf
{
    amrex::Real par;         ///< absorbed photosynthetically active light per leaf area [W/m^2]
    amrex::Real t_leaf;      ///< leaf temperature [K]
    amrex::Real t_air;       ///< air temperature [K]
    amrex::Real pressure;    ///< air pressure [Pa]
    amrex::Real rel_hum;     ///< vapor pressure of the air over saturation at t_leaf [1]
    amrex::Real vcmax25;     ///< carboxylation rate at 25 C, with leaf_capacity's factors [umol/m^2/s]
    amrex::Real slope;       ///< MP slope of conductance to photosynthesis [1]
    amrex::Real t_min;       ///< TMIN least temperature for photosynthesis [K]
};

/**
 * Mean light absorbed per leaf area [W/m^2]: the photosynthetically active 0.55 of the
 * shortwave, shared by the leaves, as in seb_canopy_resistance_without_vpd. A canopy of less
 * than one leaf layer does not absorb more than falls on it.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real leaf_light (const amrex::Real sw_down, const amrex::Real lai)
{
    return amrex::Real(0.55) * amrex::max(amrex::Real(0.0), sw_down) /
           amrex::max(amrex::Real(1.0), lai);
}

/**
 * Carboxylation rate at 25 C [umol CO2/m^2/s] of a leaf short of nitrogen and water:
 * VCMX25 * min(N / FOLNMX, 1) * max(1e-6, soil_factor), Noah-MP's.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real leaf_capacity (const amrex::Real vcmax25, const amrex::Real soil_factor)
{
    const amrex::Real nitrogen = noahmp_foliage_nitrogen / noahmp_foliage_nitrogen_max;
    return vcmax25 * amrex::min(nitrogen, amrex::Real(1.0)) *
           amrex::max(amrex::Real(1.0e-6), soil_factor);
}

/**
 * Relative humidity of air of mixing ratio @p q_air against saturation at the leaf, whose
 * mixing ratio at the same pressure is @p q_sat: the ratio of the vapor pressures.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real leaf_relative_humidity (const amrex::Real q_air, const amrex::Real q_sat,
                                    const amrex::Real rd_on_rv)
{
    if (!(q_sat > amrex::Real(0.0))) { return amrex::Real(1.0); }
    const amrex::Real q = amrex::max(amrex::Real(0.0), q_air);
    return q * (rd_on_rv + q_sat) / (q_sat * (rd_on_rv + q));
}

/**
 * Stomatal resistance of one leaf [s/m], Noah-MP's three iterations on the CO2 pressure
 * inside the leaf. Without light it is that of the least conductance. With MP = 6 (needleleaf
 * forests) near the humidity floor the iterates alternate rather than converge; the third is
 * kept, as Noah-MP does.
 *
 * @param[in] leaf the leaf and its surroundings
 * @param[in] r_b  leaf boundary-layer resistance [s/m]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real leaf_resistance (const Leaf& leaf, const amrex::Real r_b)
{
    using amrex::Real;
    const Real p = leaf.pressure;
    // Noah-MP's gas constant 8.314 J/mol/K and freezing point 273.16 K.
    const Real mol = p / (Real(8.314) * leaf.t_air) * Real(1.0e6);  // s m^2/umol -> s/m
    const Real g_min = noahmp_leaf_conductance_min;
    if (!(leaf.par > Real(0.0))) { return mol / g_min; }

    const Real tenths = (leaf.t_leaf - Real(273.16) - Real(25.0)) / Real(10.0);
    const Real inhibition = Real(1.0) + std::exp((Real(-2.2e5) + Real(710.0) * leaf.t_leaf) /
                                                 (Real(8.314) * leaf.t_leaf));
    const Real electrons = Real(4.6) * leaf.par * noahmp_quantum_efficiency;
    const Real kc = noahmp_co2_mm_const * std::pow(noahmp_co2_mm_q10, tenths);
    const Real ko = noahmp_o2_mm_const * std::pow(noahmp_o2_mm_q10, tenths);
    const Real o2 = noahmp_o2_fraction * p;
    const Real co2 = noahmp_co2_fraction * p;
    const Real awc = kc * (Real(1.0) + o2 / ko);
    const Real cp = Real(0.5) * kc / ko * o2 * Real(0.21);  // CO2 compensation point
    const Real vcmax = leaf.vcmax25 / inhibition * std::pow(noahmp_carboxylation_q10, tenths);
    const Real grows = (leaf.t_leaf > leaf.t_min) ? Real(1.0) : Real(0.0);
    // Noah-MP's lower bound of the humidity.
    const Real h = amrex::max(Real(0.25), amrex::min(Real(1.0), leaf.rel_hum));
    const Real rlb = r_b / mol;

    Real ci = Real(0.7) * co2;
    Real rs = Real(0.0);
    for (int iter = 0; iter < 3; ++iter) {
        const Real excess = amrex::max(ci - cp, Real(0.0));
        const Real light_limited = excess * electrons / (ci + Real(2.0) * cp);
        const Real rubisco_limited = excess * vcmax / (ci + awc);
        const Real export_limited = Real(0.5) * vcmax;
        const Real a_leaf = grows * amrex::min(light_limited,
                                               amrex::min(rubisco_limited, export_limited));
        const Real cs = amrex::max(co2 - Real(1.37) * rlb * p * a_leaf, Real(1.0e-6));
        const Real g_leaf = leaf.slope * a_leaf * p / cs;
        // The positive root of a rs^2 + b rs + c = 0 (a > 0, c <= 0).
        const Real a = g_leaf * h + g_min;
        const Real b = (g_leaf + g_min) * rlb - Real(1.0);
        const Real c = -rlb;
        const Real root = std::sqrt(b * b - Real(4.0) * a * c);
        const Real q = Real(-0.5) * ((b >= Real(0.0)) ? b + root : b - root);
        rs = amrex::max(q / a, c / q);
        ci = amrex::max(cs - a_leaf * p * Real(1.65) * rs, Real(0.0));
    }
    return rs * mol;
}

/**
 * Canopy resistance to transpiration [s/m]: the leaf's stomatal and boundary-layer
 * resistances in series, over the leaf area. @p r_max without leaves, for a non-finite input,
 * and at most.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real canopy_resistance (const Leaf& leaf, const amrex::Real lai, const amrex::Real r_max)
{
    if (!(lai > amrex::Real(0.0))) { return r_max; }
    const amrex::Real r_b = leaf_boundary_resistance;
    const amrex::Real r = (r_b + leaf_resistance(leaf, r_b)) / lai;
    return amrex::Math::isfinite(r) ? amrex::min(r_max, r) : r_max;
}

} // namespace erf_ball_berry

#endif
