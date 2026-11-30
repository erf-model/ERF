/*
 * Saturation vapor pressure correlations and saturation mixing ratios
 *
 */
#ifndef ERF_SATURATION_UTILS_H_
#define ERF_SATURATION_UTILS_H_

#include <algorithm>
#include <cmath>
#include <AMReX_REAL.H>
#include <AMReX_Enum.H>
#include <AMReX_GpuQualifiers.H>
#include <ERF_Constants.H>

// Saturation vapor pressure correlations, selected with erf.saturation_method.
//
//   Flatau     -- Flatau et al. (1992), J. Appl. Meteorol. (default)
//   MurphyKoop -- Murphy & Koop (2005), Q. J. R. Meteorol. Soc.
//   GoffGratch -- Goff & Gratch (1946), as listed by List (1951)
//   Bolton     -- Bolton (1980), Mon. Weather Rev.; water only
//   Huang      -- Huang (2018), J. Appl. Meteorol. Climatol.
//
// Every correlation returns hPa (mbar). Each one is used over its own fit range
// and, colder than that, falls back to Murphy & Koop, which is fit down to
// 123 K over water and 110 K over ice and is extrapolated unchanged below those
// limits. Bolton has no ice formula, so its ice branch is Murphy & Koop
// throughout. Above freezing (273.16 K) every ice saturation pressure is 0.
AMREX_ENUM(SatMethod, Flatau, MurphyKoop, GoffGratch, Bolton, Huang);

// A saturation vapor pressure [hPa] and its temperature derivative [hPa / K].
// The correlations return both so that callers needing qsat and dqsat/dT
// evaluate the correlation once; value-only callers inline away the derivative.
struct SatVaporPressure {
    amrex::Real esat;
    amrex::Real dtesat;
};

// Coldest temperature any correlation is fit to: the Murphy & Koop ice fit [K].
// The correlations extrapolate below it, but a moist run that gets this cold
// has left the range of every fit, so ERF::check_for_low_temp aborts there.
constexpr amrex::Real sat_min_fit_t      = amrex::Real(110.0);
// Colder than this a moist run is likely going unstable rather than resolving
// real atmosphere, so ERF::check_for_low_temp warns (once) below it [K]
constexpr amrex::Real sat_warn_t         = amrex::Real(160.0);
// Freezing point that separates the ice branch (0 above it) [K]
constexpr amrex::Real sat_ice_max_t      = amrex::Real(273.16);
// Flatau fit ranges in dtt = T - 273.16 [C]
constexpr amrex::Real flatau_water_min_dtt = -amrex::Real(70.0);
constexpr amrex::Real flatau_water_max_dtt = amrex::Real(70.0);
// The Flatau ice fit is published down to -90 C, but it runs up to ~28% low
// there; ERF switches to Murphy & Koop at -60 C, where the two cross (they
// differ by <0.01% in value and ~0.1% in derivative), so there is no step.
constexpr amrex::Real flatau_ice_min_dtt   = -amrex::Real(60.0);
// Coldest temperature of the other fits before the Murphy & Koop fallback [K]
constexpr amrex::Real goff_gratch_water_min_t = amrex::Real(203.15);
constexpr amrex::Real goff_gratch_ice_min_t   = amrex::Real(173.15);
constexpr amrex::Real bolton_min_t            = amrex::Real(238.15);
// Huang's water fit is published for T > 0 C; ERF extends it into supercooled
// water, as its legacy empirical branch (prob.use_empirical_psat) always has,
// but only to -80 C: the fit is singular at -105 C and its slope turns
// negative below about -97 C.
constexpr amrex::Real huang_water_min_t       = amrex::Real(193.15);
constexpr amrex::Real huang_ice_min_t         = amrex::Real(173.15);

// Flatau et al. (1992), Table 4: water saturation pressure fit in dtt = T - 273.16.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_esatw_flatau_poly (amrex::Real dtt)
{
    amrex::Real const a0 = amrex::Real(6.11239921);
    amrex::Real const a1 = amrex::Real(0.443987641);
    amrex::Real const a2 = amrex::Real(0.142986287e-1);
    amrex::Real const a3 = amrex::Real(0.264847430e-3);
    amrex::Real const a4 = amrex::Real(0.302950461e-5);
    amrex::Real const a5 = amrex::Real(0.206739458e-7);
    amrex::Real const a6 = amrex::Real(0.640689451e-10);
    amrex::Real const a7 = -amrex::Real(0.952447341e-13);
    amrex::Real const a8 = -amrex::Real(0.976195544e-15);

    return a0 + dtt*(a1+dtt*(a2+dtt*(a3+dtt*(a4+dtt*(a5+dtt*(a6+dtt*(a7+a8*dtt)))))));
}

// Flatau et al. (1992), Table 4: fit to the water saturation pressure derivative.
// This is an independent least-squares fit to de/dT, not the analytic derivative
// of erf_esatw_flatau_poly, so the two disagree by up to ~10% near -70 C.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_dtesatw_flatau_poly (amrex::Real dtt)
{
    amrex::Real const a0 = amrex::Real(0.443956472);
    amrex::Real const a1 = amrex::Real(0.285976452e-1);
    amrex::Real const a2 = amrex::Real(0.794747212e-3);
    amrex::Real const a3 = amrex::Real(0.121167162e-4);
    amrex::Real const a4 = amrex::Real(0.103167413e-6);
    amrex::Real const a5 = amrex::Real(0.385208005e-9);
    amrex::Real const a6 = -amrex::Real(0.604119582e-12);
    amrex::Real const a7 = -amrex::Real(0.792933209e-14);
    amrex::Real const a8 = -amrex::Real(0.599634321e-17);

    return a0 + dtt*(a1+dtt*(a2+dtt*(a3+dtt*(a4+dtt*(a5+dtt*(a6+dtt*(a7+a8*dtt)))))));
}

// Flatau et al. (1992), Table 4: ice saturation pressure fit, valid over [-90, 0] C.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_esati_flatau_poly (amrex::Real dtt)
{
    amrex::Real const a0 = amrex::Real(6.11147274);
    amrex::Real const a1 = amrex::Real(0.503160820);
    amrex::Real const a2 = amrex::Real(0.188439774e-1);
    amrex::Real const a3 = amrex::Real(0.420895665e-3);
    amrex::Real const a4 = amrex::Real(0.615021634e-5);
    amrex::Real const a5 = amrex::Real(0.602588177e-7);
    amrex::Real const a6 = amrex::Real(0.385852041e-9);
    amrex::Real const a7 = amrex::Real(0.146898966e-11);
    amrex::Real const a8 = amrex::Real(0.252751365e-14);

    return a0 + dtt*(a1+dtt*(a2+dtt*(a3+dtt*(a4+dtt*(a5+dtt*(a6+dtt*(a7+a8*dtt)))))));
}

// Flatau et al. (1992), Table 4: fit to the ice saturation pressure derivative,
// stated valid over [-85, 0] C. Like the water derivative this is an independent
// fit, not the analytic derivative of erf_esati_flatau_poly.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_dtesati_flatau_poly (amrex::Real dtt)
{
    amrex::Real const a0 = amrex::Real(0.503223089);
    amrex::Real const a1 = amrex::Real(0.377174432e-1);
    amrex::Real const a2 = amrex::Real(0.126710138e-2);
    amrex::Real const a3 = amrex::Real(0.249065913e-4);
    amrex::Real const a4 = amrex::Real(0.312668753e-6);
    amrex::Real const a5 = amrex::Real(0.255653718e-8);
    amrex::Real const a6 = amrex::Real(0.132073448e-10);
    amrex::Real const a7 = amrex::Real(0.390204672e-13);
    amrex::Real const a8 = amrex::Real(0.497275778e-16);

    return a0 + dtt*(a1+dtt*(a2+dtt*(a3+dtt*(a4+dtt*(a5+dtt*(a6+dtt*(a7+a8*dtt)))))));
}

// Murphy & Koop (2005), eq. 10: water (liquid and supercooled), fit over 123-332 K.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esatw_murphy_koop (amrex::Real t)
{
    amrex::Real const log_t = std::log(t);
    amrex::Real const th    = std::tanh(amrex::Real(0.0415) * (t - amrex::Real(218.8)));
    amrex::Real const g     = amrex::Real(53.878) - amrex::Real(1331.22)/t
                            - amrex::Real(9.44523)*log_t + amrex::Real(0.014025)*t;
    amrex::Real const dgdt  = amrex::Real(1331.22)/(t*t) - amrex::Real(9.44523)/t + amrex::Real(0.014025);

    amrex::Real const ln_e  = amrex::Real(54.842763) - amrex::Real(6763.22)/t
                            - amrex::Real(4.210)*log_t + amrex::Real(0.000367)*t + th*g;
    amrex::Real const dln_e = amrex::Real(6763.22)/(t*t) - amrex::Real(4.210)/t + amrex::Real(0.000367)
                            + amrex::Real(0.0415)*(amrex::Real(1) - th*th)*g + th*dgdt;

    amrex::Real const esat = amrex::Real(0.01) * std::exp(ln_e); // Pa to hPa
    return {esat, esat * dln_e};
}

// Murphy & Koop (2005), eq. 7: ice, fit down to 110 K.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esati_murphy_koop (amrex::Real t)
{
    amrex::Real const ln_e  = amrex::Real(9.550426) - amrex::Real(5723.265)/t
                            + amrex::Real(3.53068)*std::log(t) - amrex::Real(0.00728332)*t;
    amrex::Real const dln_e = amrex::Real(5723.265)/(t*t) + amrex::Real(3.53068)/t - amrex::Real(0.00728332);

    amrex::Real const esat = amrex::Real(0.01) * std::exp(ln_e); // Pa to hPa
    return {esat, esat * dln_e};
}

// Goff & Gratch (1946): water, referenced to the steam point.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esatw_goff_gratch (amrex::Real t)
{
    amrex::Real const ts   = amrex::Real(373.16);
    amrex::Real const ln10 = std::log(amrex::Real(10.0));
    amrex::Real const pa   = std::pow(amrex::Real(10.0), amrex::Real(11.344)*(amrex::Real(1) - t/ts));
    amrex::Real const pb   = std::pow(amrex::Real(10.0), -amrex::Real(3.49149)*(ts/t - amrex::Real(1)));

    amrex::Real const log10_e = -amrex::Real(7.90298)*(ts/t - amrex::Real(1))
                              + amrex::Real(5.02808)*std::log10(ts/t)
                              - amrex::Real(1.3816e-7)*(pa - amrex::Real(1))
                              + amrex::Real(8.1328e-3)*(pb - amrex::Real(1))
                              + std::log10(amrex::Real(1013.246));
    amrex::Real const dlog10_e = amrex::Real(7.90298)*ts/(t*t)
                               - amrex::Real(5.02808)/(t*ln10)
                               + amrex::Real(1.3816e-7)*pa*ln10*amrex::Real(11.344)/ts
                               + amrex::Real(8.1328e-3)*pb*ln10*amrex::Real(3.49149)*ts/(t*t);

    amrex::Real const esat = std::pow(amrex::Real(10.0), log10_e);
    return {esat, esat * ln10 * dlog10_e};
}

// Goff & Gratch (1946): ice, referenced to the triple point.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esati_goff_gratch (amrex::Real t)
{
    amrex::Real const t0   = amrex::Real(273.16);
    amrex::Real const ln10 = std::log(amrex::Real(10.0));

    amrex::Real const log10_e = -amrex::Real(9.09718)*(t0/t - amrex::Real(1))
                              - amrex::Real(3.56654)*std::log10(t0/t)
                              + amrex::Real(0.876793)*(amrex::Real(1) - t/t0)
                              + std::log10(amrex::Real(6.1071));
    amrex::Real const dlog10_e = amrex::Real(9.09718)*t0/(t*t)
                               + amrex::Real(3.56654)/(t*ln10)
                               - amrex::Real(0.876793)/t0;

    amrex::Real const esat = std::pow(amrex::Real(10.0), log10_e);
    return {esat, esat * ln10 * dlog10_e};
}

// Bolton (1980), eq. 10: water, stated accurate over [-35, 35] C.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esatw_bolton (amrex::Real t)
{
    constexpr amrex::Real svp1  = amrex::Real(0.6112);
    constexpr amrex::Real svp2  = amrex::Real(17.67);
    constexpr amrex::Real svp3  = amrex::Real(29.65);
    constexpr amrex::Real svpt0 = amrex::Real(273.15);
    amrex::Real const esat = amrex::Real(10.0) * svp1 * std::exp(svp2 * (t - svpt0) / (t - svp3));
    amrex::Real const dtesat = amrex::Real(10.0) * svp1 * svp2 * std::exp(svp2 * (t - svpt0) / (t - svp3))
                             * (svpt0 - svp3) / ((t - svp3) * (t - svp3));
    return {esat, dtesat};
}

// Huang (2018), eqs. 17 and 18. The published fits are in Pa with T in C.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esat_huang (amrex::Real t, amrex::Real a, amrex::Real b,
                                 amrex::Real c, amrex::Real d, amrex::Real n)
{
    amrex::Real const tc = t - amrex::Real(273.15);
    amrex::Real const esat = amrex::Real(0.01) * std::exp(a - b/(tc + c)) / std::pow(tc + d, n);
    return {esat, esat * (b/((tc + c)*(tc + c)) - n/(tc + d))};
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esatw_huang (amrex::Real t)
{
    return erf_esat_huang(t, amrex::Real(34.494), amrex::Real(4924.99), amrex::Real(237.1),
                          amrex::Real(105.0), amrex::Real(1.57));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esati_huang (amrex::Real t)
{
    return erf_esat_huang(t, amrex::Real(43.494), amrex::Real(6545.8), amrex::Real(278.0),
                          amrex::Real(868.0), amrex::Real(2.0));
}

// Flatau water: the polynomial over (-70, 70) C wherever it is positive,
// Murphy & Koop colder than that and Bolton hotter.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esatw_flatau (amrex::Real t)
{
    amrex::Real const dtt = t - amrex::Real(273.16);
    if (dtt > flatau_water_min_dtt && dtt < flatau_water_max_dtt) {
        amrex::Real const esat = erf_esatw_flatau_poly(dtt);
        if (esat > amrex::Real(0.0)) {
            return {esat, erf_dtesatw_flatau_poly(dtt)};
        }
    }
    return (dtt < amrex::Real(0.0)) ? erf_esatw_murphy_koop(t) : erf_esatw_bolton(t);
}

// Flatau ice: the polynomials over [-60, 0] C, Murphy & Koop colder than that
// (see flatau_ice_min_dtt).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esati_flatau (amrex::Real t)
{
    amrex::Real const dtt = t - amrex::Real(273.16);
    if (dtt < flatau_ice_min_dtt) {
        return erf_esati_murphy_koop(t);
    }
    return {erf_esati_flatau_poly(dtt), erf_dtesati_flatau_poly(dtt)};
}

// Saturation vapor pressure of water [hPa] and its temperature derivative [hPa / K].
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esatw_and_dt (amrex::Real t, SatMethod method = SatMethod::Flatau)
{
    switch (method) {
    case SatMethod::MurphyKoop:
        return erf_esatw_murphy_koop(t);
    case SatMethod::GoffGratch:
        return (t >= goff_gratch_water_min_t) ? erf_esatw_goff_gratch(t)
                                              : erf_esatw_murphy_koop(t);
    case SatMethod::Bolton:
        return (t >= bolton_min_t) ? erf_esatw_bolton(t)
                                   : erf_esatw_murphy_koop(t);
    case SatMethod::Huang:
        return (t >= huang_water_min_t) ? erf_esatw_huang(t)
                                  : erf_esatw_murphy_koop(t);
    default:
        return erf_esatw_flatau(t);
    }
}

// Saturation vapor pressure of ice [hPa] and its temperature derivative
// [hPa / K]; both are 0 above freezing.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
SatVaporPressure erf_esati_and_dt (amrex::Real t, SatMethod method = SatMethod::Flatau)
{
    if (t > sat_ice_max_t) {
        return {amrex::Real(0), amrex::Real(0)};
    }
    switch (method) {
    case SatMethod::MurphyKoop:
    case SatMethod::Bolton:
        return erf_esati_murphy_koop(t);
    case SatMethod::GoffGratch:
        return (t >= goff_gratch_ice_min_t) ? erf_esati_goff_gratch(t)
                                            : erf_esati_murphy_koop(t);
    case SatMethod::Huang:
        return (t >= huang_ice_min_t) ? erf_esati_huang(t)
                                  : erf_esati_murphy_koop(t);
    default:
        return erf_esati_flatau(t);
    }
}

// Saturation vapor pressure of water [hPa].
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_esatw (amrex::Real t, SatMethod method = SatMethod::Flatau)
{
    return erf_esatw_and_dt(t, method).esat;
}

// Saturation vapor pressure of ice [hPa]; 0 above freezing.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_esati (amrex::Real t, SatMethod method = SatMethod::Flatau)
{
    return erf_esati_and_dt(t, method).esat;
}

// Temperature derivative of erf_esatw [hPa / K].
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_dtesatw (amrex::Real t, SatMethod method = SatMethod::Flatau)
{
    return erf_esatw_and_dt(t, method).dtesat;
}

// Temperature derivative of erf_esati [hPa / K]; 0 above freezing.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_dtesati (amrex::Real t, SatMethod method = SatMethod::Flatau)
{
    return erf_esati_and_dt(t, method).dtesat;
}

// Saturation vapor pressure of ice [hPa] that follows the water curve above
// freezing instead of returning 0. This is the convention of the WRF-derived
// schemes (Morrison, WSM6, WDM6) when they use a shared correlation.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_esati_or_esatw (amrex::Real t, SatMethod method = SatMethod::Flatau)
{
    return (t > sat_ice_max_t) ? erf_esatw(t, method) : erf_esati(t, method);
}

// Saturation mixing-ratio helper for a precomputed saturation pressure. qsat is
// capped at RdoRv whenever esat > p/2, i.e. when max(esat, p - esat) = esat.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_qsat_from_esat (amrex::Real esat, amrex::Real p)
{
    return RdoRv * esat / std::max(esat, p - esat);
}

// Temperature derivative of the capped saturation-mixing-ratio helper. The
// derivative is zero on the capped branch where qsat == RdoRv.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real erf_dtqsat_from_esat (amrex::Real esat, amrex::Real dtesat, amrex::Real p)
{
    if ((p - esat) >= esat) {
        amrex::Real const denom = p - esat;
        return RdoRv * dtesat * p / (denom * denom);
    }

    return amrex::Real(0);
}

// Saturated ice vapor mixing ratio [-]. Input temperature is in K and input
// pressure is in mbar. The result is capped at RdoRv when esat > p/2.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void erf_qsati (amrex::Real t, amrex::Real p, amrex::Real &qsati,
                SatMethod method = SatMethod::Flatau)
{
    qsati = erf_qsat_from_esat(erf_esati(t, method), p);
}

/* saturated water vapor mixing ratio
 * t: temperature [K]
 * p: pressure [mbar]
 * return value is capped at RdoRv when esat > p/2.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void erf_qsatw (amrex::Real t, amrex::Real p, amrex::Real &qsatw,
                SatMethod method = SatMethod::Flatau)
{
    qsatw = erf_qsat_from_esat(erf_esatw(t, method), p);
}

// Temperature derivative of the capped erf_qsati relation. This is zero on the
// capped branch where qsat == RdoRv.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void erf_dtqsati (amrex::Real t, amrex::Real p, amrex::Real &dtqsati,
                  SatMethod method = SatMethod::Flatau)
{
    SatVaporPressure const es = erf_esati_and_dt(t, method);
    dtqsati = erf_dtqsat_from_esat(es.esat, es.dtesat, p);
}

// Temperature derivative of the capped erf_qsatw relation. This is zero on the
// capped branch where qsat == RdoRv.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void erf_dtqsatw (amrex::Real t, amrex::Real p, amrex::Real &dtqsatw,
                  SatMethod method = SatMethod::Flatau)
{
    SatVaporPressure const es = erf_esatw_and_dt(t, method);
    dtqsatw = erf_dtqsat_from_esat(es.esat, es.dtesat, p);
}

// erf_qsati and erf_dtqsati from a single correlation evaluation.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void erf_qsati_dtqsati (amrex::Real t, amrex::Real p, amrex::Real &qsati, amrex::Real &dtqsati,
                        SatMethod method = SatMethod::Flatau)
{
    SatVaporPressure const es = erf_esati_and_dt(t, method);
    qsati   = erf_qsat_from_esat(es.esat, p);
    dtqsati = erf_dtqsat_from_esat(es.esat, es.dtesat, p);
}

// erf_qsatw and erf_dtqsatw from a single correlation evaluation.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void erf_qsatw_dtqsatw (amrex::Real t, amrex::Real p, amrex::Real &qsatw, amrex::Real &dtqsatw,
                        SatMethod method = SatMethod::Flatau)
{
    SatVaporPressure const es = erf_esatw_and_dt(t, method);
    qsatw   = erf_qsat_from_esat(es.esat, p);
    dtqsatw = erf_dtqsat_from_esat(es.esat, es.dtesat, p);
}
#endif
