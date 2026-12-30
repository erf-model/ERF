#include "ERF_WSM6.H"
#include "ERF_WSM6_Fortran_Interface.H"
#include "ERF_MicrophysicsConstants.H"
#include "ERF_WSMIceNumber.H"
#include "ERF_Constants.H"
#include "ERF_MoistureTagMicrophysics.H"
#include <AMReX_Reduce.H>
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdio>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

using namespace amrex;


// ---------------------------------------------------------------
// WSM6 device-callable free functions (Rule 16, Rule 18)
// Statement functions from mp_wsm6_run declaration section
// ---------------------------------------------------------------

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_cpmcal (Real x, Real qmin_arg, Real cpd_arg, Real cpv_arg) {
    return cpd_arg*(Real(1.0)-amrex::max(x,qmin_arg))
          +amrex::max(x,qmin_arg)*cpv_arg;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_xlcal (Real x, Real xlv0_arg, Real xlv1_arg, Real t0c_arg) {
    return xlv0_arg - xlv1_arg*(x - t0c_arg);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_diffus (Real x, Real y) {
    return Real(8.794e-5)*std::exp(std::log(x)*Real(1.81))/y;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_viscos (Real x, Real y) {
    return Real(1.496e-6)*(x*std::sqrt(x))/(x+Real(120.0))/y;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_xka (Real x, Real y) {
    return Real(1.414e3)*wsm6_viscos(x,y)*y;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_diffac (Real a, Real b, Real c, Real d, Real e,
                   Real rv_arg) {
    return d*a*a/(wsm6_xka(c,d)*rv_arg*c*c)
          +Real(1.0)/(e*wsm6_diffus(c,b));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_venfac (Real a, Real b, Real c, Real den0_arg) {
    return std::exp(std::log(wsm6_viscos(b,c)/wsm6_diffus(b,a))
                   *Real(0.3333333))
          /std::sqrt(wsm6_viscos(b,c))
          *std::sqrt(std::sqrt(den0_arg/c));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_conden (Real a, Real b, Real c, Real d, Real e,
                   Real qmin_arg, Real rv_arg) {
    return (amrex::max(b,qmin_arg)-c)
          /(Real(1.0)+d*d/(rv_arg*e)*c/(a*a));
}

// ---------------------------------------------------------------
// Slope parameter lambda functions (statement functions from
// slope_wsm6, slope_rain, slope_snow, slope_graup)
// pidn0r, pidn0s, pidn0g are class constexpr members from ERF_WSM6.H
// ---------------------------------------------------------------

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_lamdar (Real x, Real y, Real pidn0r_arg) {
    return std::sqrt(std::sqrt(pidn0r_arg/(x*y)));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_lamdas (Real x, Real y, Real z, Real pidn0s_arg) {
    return std::sqrt(std::sqrt(pidn0s_arg*z/(x*y)));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_lamdag (Real x, Real y, Real pidn0g_arg) {
    return std::sqrt(std::sqrt(pidn0g_arg/(x*y)));
}

// ---------------------------------------------------------------
// Full slope subroutine device functions (Rule 18)
// Each takes single-cell scalar inputs, returns slope params
// by reference — loop over (i,j,k) is provided by ParallelFor
// ---------------------------------------------------------------

namespace WSM6SedCellScratch {
    enum {
        wd = 0,
        wa,
        wa2,
        qn,
        qn2,
        dz,
        ww,
        qq,
        qq2,
        was,
        den,
        denfac,
        tk,
        qr,
        qr2,
        tmp,
        tmp1,
        tmp2,
        tmp3,
        workr_col,
        worka_col,
        denqrs1_col,
        denqrs2_col,
        denqrs3_col,
        qsum_col,
        work1c_col,
        denqci_col,
        NumComps
    };
}

namespace WSM6SedNodeScratch {
    enum {
        wi = 0,
        zi,
        za,
        dza,
        qa,
        qa2,
        qmi,
        qpi,
        NumComps
    };
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void wsm6_slope_rain_cell (Real qr, Real den, Real denfac,
                            Real pidn0r_arg,
                            Real qcrmin_arg, Real rslopermax_arg,
                            Real rsloperbmax_arg, Real rsloper2max_arg,
                            Real rsloper3max_arg, Real bvtr_arg,
                            Real pvtr_arg,
                            Real& rslope, Real& rslopeb,
                            Real& rslope2, Real& rslope3, Real& vt)
{
    if (qr <= qcrmin_arg) {
        rslope  = rslopermax_arg;
        rslopeb = rsloperbmax_arg;
        rslope2 = rsloper2max_arg;
        rslope3 = rsloper3max_arg;
    } else {
        rslope  = Real(1.0)/wsm6_lamdar(qr,den,pidn0r_arg);
        rslopeb = std::pow(rslope,bvtr_arg);
        rslope2 = rslope*rslope;
        rslope3 = rslope2*rslope;
    }
    vt = pvtr_arg*rslopeb*denfac;
    if (qr <= Real(0.0)) vt = Real(0.0);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void wsm6_slope_snow_cell (Real qs, Real den, Real denfac, Real t,
                            Real pidn0s_arg, Real alpha_arg,
                            Real n0smax_arg, Real n0s_arg,
                            Real t0c_arg, Real qcrmin_arg,
                            Real rslopesmax_arg, Real rslopesbmax_arg,
                            Real rslopes2max_arg, Real rslopes3max_arg,
                            Real bvts_arg, Real pvts_arg,
                            Real& rslope, Real& rslopeb,
                            Real& rslope2, Real& rslope3, Real& vt,
                            Real& n0sfac)
{
    Real supcol = t0c_arg - t;
    n0sfac = amrex::max(amrex::min(std::exp(alpha_arg*supcol),
                                    n0smax_arg/n0s_arg), Real(1.0));
    if (qs <= qcrmin_arg) {
        rslope  = rslopesmax_arg;
        rslopeb = rslopesbmax_arg;
        rslope2 = rslopes2max_arg;
        rslope3 = rslopes3max_arg;
    } else {
        rslope  = Real(1.0)/wsm6_lamdas(qs,den,n0sfac,pidn0s_arg);
        rslopeb = std::pow(rslope,bvts_arg);
        rslope2 = rslope*rslope;
        rslope3 = rslope2*rslope;
    }
    vt = pvts_arg*rslopeb*denfac;
    if (qs <= Real(0.0)) vt = Real(0.0);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void wsm6_slope_graup_cell (Real qg, Real den, Real denfac,
                             Real pidn0g_arg, Real qcrmin_arg,
                             Real rslopegmax_arg, Real rslopegbmax_arg,
                             Real rslopeg2max_arg, Real rslopeg3max_arg,
                             Real bvtg_arg, Real pvtg_arg,
                             Real& rslope, Real& rslopeb,
                             Real& rslope2, Real& rslope3, Real& vt)
{
    if (qg <= qcrmin_arg) {
        rslope  = rslopegmax_arg;
        rslopeb = rslopegbmax_arg;
        rslope2 = rslopeg2max_arg;
        rslope3 = rslopeg3max_arg;
    } else {
        rslope  = Real(1.0)/wsm6_lamdag(qg,den,pidn0g_arg);
        rslopeb = std::pow(rslope,bvtg_arg);
        rslope2 = rslope*rslope;
        rslope3 = rslope2*rslope;
    }
    vt = pvtg_arg*rslopeb*denfac;
    if (qg <= Real(0.0)) vt = Real(0.0);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void wsm6_nislfv_rain_plm_scratch (int km,
                                   int ww_comp,
                                   int rq_comp,
                                   Real* precip, Real dt,
                                   int iter,
                                   Array4<Real> const& sed_cell,
                                   Array4<Real> const& sed_node,
                                   int i_s, int j_s, int klo_s)
{
    auto DZ = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::dz);
    };
    auto WW = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::ww);
    };
    auto QQ = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qq);
    };
    auto WD = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::wd);
    };
    auto WA = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::wa);
    };
    auto WAS = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::was);
    };
    auto DEN = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::den);
    };
    auto DENFAC = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::denfac);
    };
    auto QN = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qn);
    };
    auto QR = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qr);
    };
    auto TMP = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp);
    };
    auto TMP1 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp1);
    };
    auto TMP2 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp2);
    };
    auto TMP3 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp3);
    };

    auto WI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::wi);
    };
    auto ZI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::zi);
    };
    auto ZA = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::za);
    };
    auto DZA = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::dza);
    };
    auto QA = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::qa);
    };
    auto QMI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::qmi);
    };
    auto QPI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::qpi);
    };

    constexpr Real pi = Real(3.141592653589793238462643383279502884);
    auto rgmma = [](Real x) -> Real {
        if (x == Real(1.0)) return Real(0.0);
        constexpr Real euler = Real(0.577215664901532);
        Real rg = x * std::exp(euler * x);
        for (int ii = 1; ii <= 10000; ++ii) {
            const Real y = static_cast<Real>(ii);
            rg = rg * (Real(1.0) + x / y) * std::exp(-x / y);
        }
        return Real(1.0) / rg;
    };

    const Real pidn0r = pi * Real(rhoh2o) * WSM6::n0r;
    const Real rslopermax = Real(1.0) / WSM6::lamdarmax;
    const Real rsloperbmax = std::pow(rslopermax, WSM6::bvtr);
    const Real rsloper2max = rslopermax * rslopermax;
    const Real rsloper3max = rsloper2max * rslopermax;
    const Real pvtr = WSM6::avtr * rgmma(Real(4.0) + WSM6::bvtr) / Real(6.0);

    Real allold = Real(0.0);
    for (int k = 0; k < km; ++k) {
        QQ(k) = sed_cell(i_s, j_s, klo_s + k, rq_comp);
        WW(k) = sed_cell(i_s, j_s, klo_s + k, ww_comp);
        WD(k) = WW(k);
        allold += QQ(k);
    }

    precip[0] = Real(0.0);
    if (allold <= Real(0.0)) {
        return;
    }

    ZI(0) = Real(0.0);
    for (int k = 0; k < km; ++k) {
        ZI(k + 1) = ZI(k) + DZ(k);
    }

    auto update_wind_and_state = [&](void) {
        WI(0) = WW(0);
        WI(km) = WW(km - 1);
        for (int k = 1; k < km; ++k) {
            WI(k) = (WW(k) * DZ(k - 1) + WW(k - 1) * DZ(k)) / (DZ(k - 1) + DZ(k));
        }

        WI(0) = WW(0);
        WI(1) = Real(0.5) * (WW(1) + WW(0));
        for (int k = 2; k < km - 1; ++k) {
            WI(k) = Real(9.0) / Real(16.0) * (WW(k) + WW(k - 1))
                  - Real(1.0) / Real(16.0) * (WW(k + 1) + WW(k - 2));
        }
        if (km > 1) {
            WI(km - 1) = Real(0.5) * (WW(km - 1) + WW(km - 2));
            WI(km) = WW(km - 1);
        }

        for (int k = 1; k < km; ++k) {
            if (WW(k) == Real(0.0)) WI(k) = WW(k - 1);
        }

        const Real con1 = Real(0.05);
        for (int k = km - 1; k >= 0; --k) {
            const Real decfl = (WI(k + 1) - WI(k)) * dt / DZ(k);
            if (decfl > con1) {
                WI(k) = WI(k + 1) - con1 * DZ(k) / dt;
            }
        }

        for (int k = 0; k <= km; ++k) {
            ZA(k) = ZI(k) - WI(k) * dt;
        }

        for (int k = 0; k < km; ++k) {
            DZA(k) = ZA(k + 1) - ZA(k);
            if (DZA(k) <= Real(0.0)) DZA(k) = DZ(k);
        }
        DZA(km) = ZI(km) - ZA(km);
        if (DZA(km) <= Real(0.0)) DZA(km) = DZ(km > 0 ? km - 1 : 0);
        for (int k = 0; k < km; ++k) {
            QA(k) = QQ(k) * DZ(k) / DZA(k);
            QR(k) = QA(k) / DEN(k);
        }
        QA(km) = Real(0.0);
    };

    update_wind_and_state();

    if (iter > 0) {
        for (int k = 0; k < km; ++k) {
            wsm6_slope_rain_cell(QR(k), DEN(k), DENFAC(k), pidn0r,
                                 WSM6::qcrmin,
                                 rslopermax, rsloperbmax, rsloper2max,
                                 rsloper3max, WSM6::bvtr, pvtr,
                                 TMP(k), TMP1(k), TMP2(k), TMP3(k), WA(k));
        }
        for (int k = 0; k < km; ++k) {
            WW(k) = Real(0.5) * (WD(k) + WA(k));
            WAS(k) = WA(k);
        }
        update_wind_and_state();
    }

    for (int k = 1; k < km; ++k) {
        const Real dip = (QA(k + 1) - QA(k)) / (DZA(k + 1) + DZA(k));
        const Real dim = (QA(k) - QA(k - 1)) / (DZA(k - 1) + DZA(k));
        if (dip * dim <= Real(0.0)) {
            QMI(k) = QA(k);
            QPI(k) = QA(k);
        } else {
            QPI(k) = QA(k) + Real(0.5) * (dip + dim) * DZA(k);
            QMI(k) = Real(2.0) * QA(k) - QPI(k);
            if (QPI(k) < Real(0.0) || QMI(k) < Real(0.0)) {
                QPI(k) = QA(k);
                QMI(k) = QA(k);
            }
        }
    }
    QPI(0) = QA(0);
    QMI(0) = QA(0);
    QMI(km) = QA(km);
    QPI(km) = QA(km);

    for (int k = 0; k < km; ++k) {
        QN(k) = Real(0.0);
    }

    int kb = 0;
    int kt = 0;
    for (int k = 0; k < km; ++k) {
        kb = amrex::max(kb - 1, 0);
        kt = amrex::max(kt - 1, 0);

        if (ZI(k) >= ZA(km)) {
            break;
        }

        for (int kk = kb; kk < km; ++kk) {
            if (ZI(k) <= ZA(kk + 1)) {
                kb = kk;
                break;
            }
        }

        // Unlike the WRF original, also try the departure point of the column top, and when
        // the cell top lies above even that, take the rest from the empty region above it
        // (QA(km) = 0). Otherwise the search fails for the top cells of the column, which
        // then come out empty and lose what they held: harmless at the model top, where
        // there is nothing, but not at the top of a refined patch.
        bool kt_found = false;
        for (int kk = kt; kk <= km; ++kk) {
            if (ZI(k + 1) <= ZA(kk)) {
                kt = kk;
                kt_found = true;
                break;
            }
        }
        if (!kt_found) { kt = km + 1; }
        kt = amrex::max(kt - 1, 0);

        if (kt == kb) {
            const Real tl = (ZI(k) - ZA(kb)) / DZA(kb);
            const Real th = (ZI(k + 1) - ZA(kb)) / DZA(kb);
            const Real tl2 = tl * tl;
            const Real th2 = th * th;
            const Real qqd = Real(0.5) * (QPI(kb) - QMI(kb));
            const Real qqh = qqd * th2 + QMI(kb) * th;
            const Real qql = qqd * tl2 + QMI(kb) * tl;
            QN(k) = (qqh - qql) / (th - tl);
        } else if (kt > kb) {
            const Real tl = (ZI(k) - ZA(kb)) / DZA(kb);
            const Real tl2 = tl * tl;
            const Real qqd = Real(0.5) * (QPI(kb) - QMI(kb));
            const Real qql = qqd * tl2 + QMI(kb) * tl;
            const Real dql = QA(kb) - qql;
            Real zsum = (Real(1.0) - tl) * DZA(kb);
            Real qsum = dql * DZA(kb);
            if (kt - kb > 1) {
                for (int m = kb + 1; m < kt; ++m) {
                    zsum += DZA(m);
                    qsum += QA(m) * DZA(m);
                }
            }
            const Real th = (ZI(k + 1) - ZA(kt)) / DZA(kt);
            const Real th2 = th * th;
            const Real dqh = Real(0.5) * (QPI(kt) - QMI(kt)) * th2 + QMI(kt) * th;
            zsum += th * DZA(kt);
            qsum += dqh * DZA(kt);
            QN(k) = qsum / zsum;
        }
    }

    for (int k = 0; k < km; ++k) {
        if (ZA(k) < Real(0.0) && ZA(k + 1) < Real(0.0)) {
            precip[0] += QA(k) * DZA(k);
        } else if (ZA(k) < Real(0.0) && ZA(k + 1) >= Real(0.0)) {
            precip[0] += QA(k) * (Real(0.0) - ZA(k));
            break;
        } else {
            break;
        }
    }

    for (int k = 0; k < km; ++k) {
        sed_cell(i_s, j_s, klo_s + k, rq_comp) = QN(k);
        sed_cell(i_s, j_s, klo_s + k, ww_comp) = WW(k);
    }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void wsm6_nislfv_rain_plm6_scratch (int km,
                                    int ww_comp,
                                    int rq_comp,
                                    int rq2_comp,
                                    Real* precip1, Real* precip2, Real dt,
                                    int iter,
                                    Array4<Real> const& sed_cell,
                                    Array4<Real> const& sed_node,
                                    int i_s, int j_s, int klo_s)
{
    auto DZ = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::dz);
    };
    auto WW = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::ww);
    };
    auto QQ = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qq);
    };
    auto QQ2 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qq2);
    };
    auto WD = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::wd);
    };
    auto WA = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::wa);
    };
    auto WA2 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::wa2);
    };
    auto WAS = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::was);
    };
    auto DEN = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::den);
    };
    auto DENFAC = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::denfac);
    };
    auto TK = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tk);
    };
    auto QN = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qn);
    };
    auto QN2 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qn2);
    };
    auto QR = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qr);
    };
    auto QR2 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::qr2);
    };
    auto TMP = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp);
    };
    auto TMP1 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp1);
    };
    auto TMP2 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp2);
    };
    auto TMP3 = [&](int k) -> amrex::Real& {
        return sed_cell(i_s, j_s, klo_s + k, WSM6SedCellScratch::tmp3);
    };

    auto WI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::wi);
    };
    auto ZI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::zi);
    };
    auto ZA = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::za);
    };
    auto DZA = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::dza);
    };
    auto QA = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::qa);
    };
    auto QA2 = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::qa2);
    };
    auto QMI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::qmi);
    };
    auto QPI = [&](int k) -> amrex::Real& {
        return sed_node(i_s, j_s, klo_s + k, WSM6SedNodeScratch::qpi);
    };

    constexpr Real pi = Real(3.141592653589793238462643383279502884);
    auto rgmma = [](Real x) -> Real {
        if (x == Real(1.0)) return Real(0.0);
        constexpr Real euler = Real(0.577215664901532);
        Real rg = x * std::exp(euler * x);
        for (int ii = 1; ii <= 10000; ++ii) {
            const Real y = static_cast<Real>(ii);
            rg = rg * (Real(1.0) + x / y) * std::exp(-x / y);
        }
        return Real(1.0) / rg;
    };

    const Real dens = WSM6::dens_snow;
    const Real n0g = Real(4.0e6);
    const Real deng = Real(500.0);
    const Real avtg = Real(330.0);
    const Real bvtg = Real(0.8);
    const Real lamdagmax = Real(6.0e4);

    const Real pidn0s = pi * dens * WSM6::n0s;
    const Real pidn0g = pi * deng * n0g;
    const Real rslopesmax = Real(1.0) / WSM6::lamdasmax;
    const Real rslopesbmax = std::pow(rslopesmax, WSM6::bvts);
    const Real rslopes2max = rslopesmax * rslopesmax;
    const Real rslopes3max = rslopes2max * rslopesmax;
    const Real rslopegmax = Real(1.0) / lamdagmax;
    const Real rslopegbmax = std::pow(rslopegmax, bvtg);
    const Real rslopeg2max = rslopegmax * rslopegmax;
    const Real rslopeg3max = rslopeg2max * rslopegmax;
    const Real pvts = WSM6::avts * rgmma(Real(4.0) + WSM6::bvts) / Real(6.0);
    const Real pvtg = avtg * rgmma(Real(4.0) + bvtg) / Real(6.0);

    Real allold = Real(0.0);
    for (int k = 0; k < km; ++k) {
        QQ(k) = sed_cell(i_s, j_s, klo_s + k, rq_comp);
        QQ2(k) = sed_cell(i_s, j_s, klo_s + k, rq2_comp);
        WW(k) = sed_cell(i_s, j_s, klo_s + k, ww_comp);
        WD(k) = WW(k);
        allold += QQ(k) + QQ2(k);
    }

    precip1[0] = Real(0.0);
    precip2[0] = Real(0.0);
    if (allold <= Real(0.0)) {
        return;
    }

    ZI(0) = Real(0.0);
    for (int k = 0; k < km; ++k) {
        ZI(k + 1) = ZI(k) + DZ(k);
    }

    auto update_wind_and_state = [&](void) {
        WI(0) = WW(0);
        WI(km) = WW(km - 1);
        for (int k = 1; k < km; ++k) {
            WI(k) = (WW(k) * DZ(k - 1) + WW(k - 1) * DZ(k)) / (DZ(k - 1) + DZ(k));
        }

        WI(0) = WW(0);
        WI(1) = Real(0.5) * (WW(1) + WW(0));
        for (int k = 2; k < km - 1; ++k) {
            WI(k) = Real(9.0) / Real(16.0) * (WW(k) + WW(k - 1))
                  - Real(1.0) / Real(16.0) * (WW(k + 1) + WW(k - 2));
        }
        if (km > 1) {
            WI(km - 1) = Real(0.5) * (WW(km - 1) + WW(km - 2));
            WI(km) = WW(km - 1);
        }

        for (int k = 1; k < km; ++k) {
            if (WW(k) == Real(0.0)) WI(k) = WW(k - 1);
        }

        const Real con1 = Real(0.05);
        for (int k = km - 1; k >= 0; --k) {
            const Real decfl = (WI(k + 1) - WI(k)) * dt / DZ(k);
            if (decfl > con1) {
                WI(k) = WI(k + 1) - con1 * DZ(k) / dt;
            }
        }

        for (int k = 0; k <= km; ++k) {
            ZA(k) = ZI(k) - WI(k) * dt;
        }

        for (int k = 0; k < km; ++k) {
            DZA(k) = ZA(k + 1) - ZA(k);
            if (DZA(k) <= Real(0.0)) DZA(k) = DZ(k);
        }
        DZA(km) = ZI(km) - ZA(km);
        if (DZA(km) <= Real(0.0)) DZA(km) = DZ(km > 0 ? km - 1 : 0);
        for (int k = 0; k < km; ++k) {
            QA(k) = QQ(k) * DZ(k) / DZA(k);
            QA2(k) = QQ2(k) * DZ(k) / DZA(k);
            QR(k) = QA(k) / DEN(k);
            QR2(k) = QA2(k) / DEN(k);
        }
        QA(km) = Real(0.0);
        QA2(km) = Real(0.0);
    };

    update_wind_and_state();

    if (iter > 0) {
        Real n0sfac_dummy;
        for (int k = 0; k < km; ++k) {
            wsm6_slope_snow_cell(QR(k), DEN(k), DENFAC(k), TK(k), pidn0s,
                                 Real(0.12), Real(1.0e11), Real(2.0e6),
                                 Real(273.15), Real(WSM6::qcrmin),
                                 rslopesmax, rslopesbmax, rslopes2max,
                                 rslopes3max, WSM6::bvts, pvts,
                                 TMP(k), TMP1(k), TMP2(k), TMP3(k),
                                 WA(k), n0sfac_dummy);
            wsm6_slope_graup_cell(QR2(k), DEN(k), DENFAC(k), pidn0g,
                                  Real(WSM6::qcrmin), rslopegmax,
                                  rslopegbmax, rslopeg2max, rslopeg3max,
                                  Real(0.8), pvtg,
                                  TMP(k), TMP1(k), TMP2(k), TMP3(k),
                                  WA2(k));
        }
        for (int k = 0; k < km; ++k) {
            const Real tmpq = amrex::max(QR(k) + QR2(k), Real(1.0e-15));
            if (tmpq > Real(1.0e-15)) {
                WA(k) = (WA(k) * QR(k) + WA2(k) * QR2(k)) / tmpq;
            } else {
                WA(k) = Real(0.0);
            }
        }
        for (int k = 0; k < km; ++k) {
            WW(k) = Real(0.5) * (WD(k) + WA(k));
            WAS(k) = WA(k);
        }
        update_wind_and_state();
    }

    for (int ist = 0; ist < 2; ++ist) {
        const int qn_comp = (ist == 0)
            ? WSM6SedCellScratch::qn
            : WSM6SedCellScratch::qn2;
        const int qa_comp = (ist == 0)
            ? WSM6SedNodeScratch::qa
            : WSM6SedNodeScratch::qa2;
        auto QN_DST = [&](int k) -> Real& {
            return sed_cell(i_s,j_s,klo_s+k,qn_comp);
        };
        auto QA_SRC = [&](int k) -> Real& {
            return sed_node(i_s,j_s,klo_s+k,qa_comp);
        };
        Real* precip_dst = (ist == 0) ? &precip1[0] : &precip2[0];

        for (int k = 1; k < km; ++k) {
            const Real dip = (QA_SRC(k + 1) - QA_SRC(k)) / (DZA(k + 1) + DZA(k));
            const Real dim = (QA_SRC(k) - QA_SRC(k - 1)) / (DZA(k - 1) + DZA(k));
            if (dip * dim <= Real(0.0)) {
                QMI(k) = QA_SRC(k);
                QPI(k) = QA_SRC(k);
            } else {
                QPI(k) = QA_SRC(k) + Real(0.5) * (dip + dim) * DZA(k);
                QMI(k) = Real(2.0) * QA_SRC(k) - QPI(k);
                if (QPI(k) < Real(0.0) || QMI(k) < Real(0.0)) {
                    QPI(k) = QA_SRC(k);
                    QMI(k) = QA_SRC(k);
                }
            }
        }
        QPI(0) = QA_SRC(0);
        QMI(0) = QA_SRC(0);
        QMI(km) = QA_SRC(km);
        QPI(km) = QA_SRC(km);

        for (int k = 0; k < km; ++k) {
            QN_DST(k) = Real(0.0);
        }

        int kb = 0;
        int kt = 0;
        for (int k = 0; k < km; ++k) {
            if (ZI(k) >= ZA(km)) {
                break;
            }

            for (int kk = kb; kk < km; ++kk) {
                if (ZI(k) <= ZA(kk + 1)) {
                    kb = kk;
                    break;
                }
            }

            // Unlike the WRF original, also try the departure point of the column top, and when
            // the cell top lies above even that, take the rest from the empty region above it
            // (QA(km) = 0). Otherwise the search fails for the top cells of the column, which
            // then come out empty and lose what they held: harmless at the model top, where
            // there is nothing, but not at the top of a refined patch.
            bool kt_found = false;
            for (int kk = kt; kk <= km; ++kk) {
                if (ZI(k + 1) <= ZA(kk)) {
                    kt = kk;
                    kt_found = true;
                    break;
                }
            }
            if (!kt_found) { kt = km + 1; }
            kt = amrex::max(kt - 1, 0);

            if (kt == kb) {
                const Real tl = (ZI(k) - ZA(kb)) / DZA(kb);
                const Real th = (ZI(k + 1) - ZA(kb)) / DZA(kb);
                const Real tl2 = tl * tl;
                const Real th2 = th * th;
                const Real qqd = Real(0.5) * (QPI(kb) - QMI(kb));
                const Real qqh = qqd * th2 + QMI(kb) * th;
                const Real qql = qqd * tl2 + QMI(kb) * tl;
                QN_DST(k) = (qqh - qql) / (th - tl);
            } else if (kt > kb) {
                const Real tl = (ZI(k) - ZA(kb)) / DZA(kb);
                const Real tl2 = tl * tl;
                const Real qqd = Real(0.5) * (QPI(kb) - QMI(kb));
                const Real qql = qqd * tl2 + QMI(kb) * tl;
                const Real dql = QA_SRC(kb) - qql;
                Real zsum = (Real(1.0) - tl) * DZA(kb);
                Real qsum = dql * DZA(kb);
                if (kt - kb > 1) {
                    for (int m = kb + 1; m < kt; ++m) {
                        zsum += DZA(m);
                        qsum += QA_SRC(m) * DZA(m);
                    }
                }
                const Real th = (ZI(k + 1) - ZA(kt)) / DZA(kt);
                const Real th2 = th * th;
                const Real dqh = Real(0.5) * (QPI(kt) - QMI(kt)) * th2 + QMI(kt) * th;
                zsum += th * DZA(kt);
                qsum += dqh * DZA(kt);
                QN_DST(k) = qsum / zsum;
            }
        }

        Real precip = Real(0.0);
        for (int k = 0; k < km; ++k) {
            if (ZA(k) < Real(0.0) && ZA(k + 1) < Real(0.0)) {
                precip += QA_SRC(k) * DZA(k);
            } else if (ZA(k) < Real(0.0) && ZA(k + 1) >= Real(0.0)) {
                precip += QA_SRC(k) * (Real(0.0) - ZA(k));
                break;
            } else {
                break;
            }
        }
        *precip_dst = precip;
    }

    for (int k = 0; k < km; ++k) {
        sed_cell(i_s, j_s, klo_s + k, rq_comp) = QN(k);
        sed_cell(i_s, j_s, klo_s + k, rq2_comp) = QN2(k);
        sed_cell(i_s, j_s, klo_s + k, ww_comp) = WW(k);
    }
}

namespace {

// The arrays the moisture tags of one box need inside WSM6::AdvanceColumns
struct WSM6TagArrays
{
    // Component of the snapshot that holds the temperature (the species come first, in
    // the order of WSM6Tag)
    static constexpr int snap_t = WSM6Tag::NumSpecies;

    bool on = false;
    Array4<Real> tag;
    Array4<Real> snap;
    int n = 0;
    int nsp = 0;
    GpuArray<int,WSM6Tag::NumSpecies> sp{};
    GpuArray<Array4<Real>,WSM6Tag::NumSpecies> q{};
    Array4<Real> t;
};

// Record the water and temperature at the start of a stage
void wsm6_tag_snapshot (const Box& box, const WSM6TagArrays& a)
{
    if (!a.on) { return; }
    const auto snap = a.snap;
    const auto q = a.q;
    const auto t = a.t;
    ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
        for (int m = 0; m < WSM6Tag::NumSpecies; ++m) { snap(i,j,k,m) = q[m](i,j,k); }
        snap(i,j,k,WSM6TagArrays::snap_t) = t(i,j,k);
    });
}

// Keep the tags within the water after a stage that may have clipped it
void wsm6_tag_limit (const Box& box, const WSM6TagArrays& a)
{
    if (!a.on) { return; }
    const auto tag = a.tag;
    const auto q = a.q;
    const auto sp = a.sp;
    const int n = a.n;
    const int nsp = a.nsp;
    ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
        for (int m = 0; m < WSM6Tag::NumSpecies; ++m) {
            if (sp[m] >= 0) { moisture_tag_limit_cell(tag, i, j, k, n, nsp, sp[m], q[m](i,j,k)); }
        }
    });
}

// Move the tags with the transfers of a stage, transfers(move, i, j, k) with move a
// MoistureTagMove, from the snapshot taken at its start; then keep them within the water
template <typename F>
void wsm6_tag_apply (const Box& box, const WSM6TagArrays& a, F transfers)
{
    if (!a.on) { return; }
    const auto tag = a.tag;
    const auto snap = a.snap;
    const auto sp = a.sp;
    const int n = a.n;
    const int nsp = a.nsp;
    ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
        Real q0[WSM6Tag::NumSpecies];
        for (int m = 0; m < WSM6Tag::NumSpecies; ++m) { q0[m] = snap(i,j,k,m); }
        int spl[WSM6Tag::NumSpecies];
        for (int m = 0; m < WSM6Tag::NumSpecies; ++m) { spl[m] = sp[m]; }
        moisture_tag_transfers(tag, i, j, k, n, nsp, spl, q0, WSM6Tag::NumSpecies,
                               [&] (const MoistureTagMove& move) { transfers(move, i, j, k); });
    });
    wsm6_tag_limit(box, a);
}

} // namespace

void
WSM6::Advance (const Real& dt_advance,
               const SolverChoice& sc)
{
    m_sed.reset(dt_advance);

    if (!m_columns.needs_gather()) {
        AdvanceColumns(dt_advance, sc);
        return;
    }

    // Some column is split between boxes stacked in z. Sedimentation treats each box's
    // k range as the whole column, so run on a copy of the fields in which every column
    // lies in one box, then copy the result back.
    amrex::Array<FabPtr, MicVar_WSM6::NumVars> saved;
    m_columns.gather(mic_fab_vars, saved);
    MultiFab* z_phys_nd_saved = m_z_phys_nd;
    auto z_phys_nd_col = m_columns.gather_nodal(m_z_phys_nd);
    m_z_phys_nd = z_phys_nd_col.get();
    auto sed_saved = m_sed.down;
    m_sed.down = m_columns.gather_one(*sed_saved);
    const MultiFab* inflow_saved = m_sed_inflow;
    auto inflow_col = (m_sed_inflow) ? m_columns.gather_one(*m_sed_inflow) : nullptr;
    m_sed_inflow = inflow_col.get();
    auto tag_saved = m_tag_q;
    if (tag_saved) { m_tag_q = m_columns.gather_one(*tag_saved); }
    auto tag_accum_saved = m_tag_accum;
    if (tag_accum_saved) { m_tag_accum = m_columns.gather_one(*tag_accum_saved); }

    AdvanceColumns(dt_advance, sc);

    if (tag_saved) {
        tag_saved->ParallelCopy(*m_tag_q, 0, 0, m_tag_q->nComp());
        m_tag_q = tag_saved;
    }
    if (tag_accum_saved) {
        tag_accum_saved->ParallelCopy(*m_tag_accum, 0, 0, m_tag_accum->nComp());
        m_tag_accum = tag_accum_saved;
    }
    m_sed_inflow = inflow_saved;
    sed_saved->ParallelCopy(*m_sed.down);
    m_sed.down = sed_saved;
    m_z_phys_nd = z_phys_nd_saved;
    m_columns.scatter(mic_fab_vars, saved);
}

void
WSM6::AdvanceColumns (const Real& dt_advance,
                      const SolverChoice& solverChoice)
{
    dt = dt_advance;

    int microphysics_debug = 0;
    std::string micro_diag_mode = "canonical";
    std::vector<std::string> micro_diag_tags = {"standing"};
    std::vector<std::string> micro_diag_expr = {"standing"};
    std::vector<std::string> micro_diag_store = {"standing"};
    std::vector<int> micro_diag_target_column;
    {
      amrex::ParmParse pp("erf");
      pp.queryAdd("microphysics_debug", microphysics_debug);
      pp.queryAdd("micro_diag_mode", micro_diag_mode);
      pp.queryarr("micro_diag_tags", micro_diag_tags);
      pp.queryarr("micro_diag_expr", micro_diag_expr);
      pp.queryarr("micro_diag_store", micro_diag_store);
      pp.queryarr("micro_diag_target_column", micro_diag_target_column);
    }
    microphysics_debug = std::max(0, std::min(2, microphysics_debug));
#ifdef ERF_USE_WSM6_FORT
    const std::string micro_diag_mode_lower = [&]{ std::string m = micro_diag_mode; std::transform(m.begin(), m.end(), m.begin(), [](unsigned char c){ return static_cast<char>(std::tolower(c)); }); return m; }();
    const bool micro_diag_forensic = (micro_diag_mode_lower == "forensic" || micro_diag_mode_lower == "both");
    const int microphysics_debug_bridge = micro_diag_forensic
        ? microphysics_debug
        : std::min(microphysics_debug, 1);
    bool use_wsm6_cpp_answer = false;
    { amrex::ParmParse pp("erf");
      pp.queryAdd("use_wsm6_cpp_answer", use_wsm6_cpp_answer); }
    bool run_wsm6_fort = !use_wsm6_cpp_answer;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!run_wsm6_fort || !m_tag_q,
        "WSM6: erf.moisture_tags needs the C++ scheme (erf.use_wsm6_cpp_answer = true); "
        "the Fortran bridge does not move tagged water between species");

    // The Fortran bridge takes each box's k range as the whole column (the box top as the
    // model top, its bottom as the ground), so it needs boxes that do span it.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!run_wsm6_fort || m_columns.boxes_span_domain(),
        "WSM6: the Fortran bridge (erf.use_wsm6_cpp_answer = false) requires every box to span "
        "the domain in z (no grids split in z, and no refined levels short of the domain top or bottom)");

    static bool wsm6_inited = false;

    // Minimal phase-1 initialization for single-moment WSM6.
    if (!wsm6_inited) {
        constexpr double den0 = 1.28;                 // Standard dry-air density (kg/m^3)
        constexpr double denr = static_cast<double>(rhoh2o);
        constexpr double dens = static_cast<double>(rhos);
        constexpr double cl = static_cast<double>(Cp_l);
        constexpr double cpv = static_cast<double>(Cp_v);
        constexpr int hail_opt = 0;                   // Graupel mode
        mp_wsm6_init_c(den0, denr, dens, cl, cpv, hail_opt);
        wsm6_inited = true;
    }
#endif

    // The shared saturation correlation replaces the native Clausius-Clapeyron form
    // only on request, so the default C++ answer stays bit-for-bit with the Fortran
    // scheme. Above freezing its ice value follows the water curve, as the native one does.
    const bool use_shared_sat = solverChoice.override_native_saturation;
    const SatMethod sat_method = solverChoice.saturation_method;
#ifdef ERF_USE_WSM6_FORT
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(use_shared_sat && run_wsm6_fort),
        "WSM6: erf.override_native_saturation = true requires erf.use_wsm6_cpp_answer = true; "
        "the Fortran scheme always uses its own saturation pressure");
#endif

    constexpr double g = static_cast<double>(CONST_GRAV);
    constexpr double cpd = static_cast<double>(Cp_d);
    constexpr double cpv = static_cast<double>(Cp_v);
    constexpr double rd = static_cast<double>(R_d);
    constexpr double rv = static_cast<double>(R_v);
    constexpr double t0c = 273.15;
    constexpr double ep1 = static_cast<double>(R_v / R_d - one);
    amrex::ignore_unused(g, rd, ep1);
    constexpr double ep2 = static_cast<double>(R_d / R_v);
    constexpr double qmin = 1.0e-12;
    constexpr double xls = static_cast<double>(lsub);
    constexpr double xlv0 = static_cast<double>(lat_vap);
    constexpr double xlf0 = static_cast<double>(lat_ice);
    constexpr double den0 = 1.28;
    constexpr double denr = static_cast<double>(rhoh2o);
    constexpr double cliq = static_cast<double>(Cp_l);
    constexpr double cice = 2106.0;
    constexpr double psat = 610.78;
    for (MFIter mfi(*mic_fab_vars[MicVar_WSM6::qv], TileNoZ()); mfi.isValid(); ++mfi) {
        const Box box = mfi.tilebox();
        const Box fab_box = mfi.fabbox();

        auto const& t_arr = mic_fab_vars[MicVar_WSM6::tabs]->array(mfi);
        auto const& qv_arr = mic_fab_vars[MicVar_WSM6::qv]->array(mfi);
        auto const& qc_arr = mic_fab_vars[MicVar_WSM6::qc]->array(mfi);
        auto const& qi_arr = mic_fab_vars[MicVar_WSM6::qi]->array(mfi);
        auto const& qr_arr = mic_fab_vars[MicVar_WSM6::qr]->array(mfi);
        auto const& qs_arr = mic_fab_vars[MicVar_WSM6::qs]->array(mfi);
        auto const& qg_arr = mic_fab_vars[MicVar_WSM6::qg]->array(mfi);
        auto const& den_arr = mic_fab_vars[MicVar_WSM6::rho]->array(mfi);
        auto const& p_arr = mic_fab_vars[MicVar_WSM6::pres]->array(mfi);
        auto rain_arr = mic_fab_vars[MicVar_WSM6::rain_accum]->array(mfi);
        auto snow_arr = mic_fab_vars[MicVar_WSM6::snow_accum]->array(mfi);
        auto graupel_arr = mic_fab_vars[MicVar_WSM6::graupel_accum]->array(mfi);
        auto precip_arr = mic_fab_vars[MicVar_WSM6::precip_accum]->array(mfi);
        auto const& sed_arr = m_sed.down->array(mfi);

        const int ilo = box.smallEnd(0);
        const int ihi = box.bigEnd(0);
        const int jlo = box.smallEnd(1);
        const int jhi = box.bigEnd(1);
        const int klo = box.smallEnd(2);
        const int khi = box.bigEnd(2);
        const bool has_target_override = (micro_diag_target_column.size() == 2);
        const int diag_i = has_target_override ? micro_diag_target_column[0] : ilo;
        const int diag_j = has_target_override ? micro_diag_target_column[1] : jlo;

        const int imlo = fab_box.smallEnd(0);
        const int imhi = fab_box.bigEnd(0);
        const int jmlo = fab_box.smallEnd(1);
        const int jmhi = fab_box.bigEnd(1);
        const int kmlo = fab_box.smallEnd(2);
        const int kmhi = fab_box.bigEnd(2);
        amrex::ignore_unused(ihi, jhi, diag_i, diag_j, imlo, imhi, jmlo, jmhi, kmlo, kmhi);

#if defined(ERF_USE_WSM6_FORT) && defined(AMREX_USE_GPU)
        Arena* Arena_Used = (run_wsm6_fort) ? The_Pinned_Arena() : The_Async_Arena();
#else
        Arena* Arena_Used = The_Async_Arena();
#endif

        const Real dz_val = m_geom.CellSize(2);
        FArrayBox delz_fab(fab_box, 1, Arena_Used);
        auto const& delz_arr = delz_fab.array();
        ParallelFor(fab_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            delz_arr(i,j,k) = dz_val;
        });

        const Array4<const Real> z_arr = (m_z_phys_nd) ? m_z_phys_nd->const_array(mfi) : Array4<const Real> {};
        ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            delz_arr(i,j,k) = (z_arr) ? Real(0.25) * ( (z_arr(i  ,j  ,k+1) - z_arr(i  ,j  ,k))
                                                     + (z_arr(i+1,j  ,k+1) - z_arr(i+1,j  ,k))
                                                     + (z_arr(i  ,j+1,k+1) - z_arr(i  ,j+1,k))
                                                     + (z_arr(i+1,j+1,k+1) - z_arr(i+1,j+1,k)) ) : dz_val;
        });

        Box box2d(box);
        box2d.makeSlab(2, 0);
        Box fab_box2d(fab_box);
        fab_box2d.makeSlab(2, 0);

        // Fortran bridge uses ims:ime, jms:jme storage bounds; these buffers must
        // therefore be allocated on fab_box extents even if C++ kernels only
        // update the valid tile slab (box2d).
        FArrayBox rainncv_fab(fab_box2d, 1, Arena_Used);
        FArrayBox sr_fab(fab_box2d, 1, Arena_Used);
        FArrayBox snowncv_fab(fab_box2d, 1, Arena_Used);
        FArrayBox graupelncv_fab(fab_box2d, 1, Arena_Used);
        FArrayBox rainacc_fab(fab_box2d, 1, Arena_Used);
        FArrayBox snowacc_fab(fab_box2d, 1, Arena_Used);
        FArrayBox graupacc_fab(fab_box2d, 1, Arena_Used);
        FArrayBox rainonly_fab(fab_box2d, 1, Arena_Used);
        FArrayBox snowonly_fab(fab_box2d, 1, Arena_Used);

        auto const& rainncv_arr = rainncv_fab.array();
        auto const& sr_arr = sr_fab.array();
        auto const& snowncv_arr = snowncv_fab.array();
        auto const& graupelncv_arr = graupelncv_fab.array();
        auto const& rainacc_arr = rainacc_fab.array();
        auto const& snowacc_arr = snowacc_fab.array();
        auto const& graupacc_arr = graupacc_fab.array();
        auto const& rainonly_arr = rainonly_fab.array();
        auto const& snowonly_arr = snowonly_fab.array();
        ParallelFor(fab_box2d, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            rainncv_arr(i,j,k) = Real(0.0);
            sr_arr(i,j,k) = Real(0.0);
            snowncv_arr(i,j,k) = Real(0.0);
            graupelncv_arr(i,j,k) = Real(0.0);
            rainacc_arr(i,j,k) = Real(0.0);
            snowacc_arr(i,j,k) = Real(0.0);
            graupacc_arr(i,j,k) = Real(0.0);
            rainonly_arr(i,j,k) = Real(0.0);
            snowonly_arr(i,j,k) = Real(0.0);
        });
        // The WRF-style accumulators start this step at zero, so afterwards they hold
        // what fell during it: rainacc the total, snowacc the snow and cloud ice,
        // graupacc the graupel, and rainonly and snowonly the rain and snow alone.
        // They are added to the running accumulations at the end.

#ifdef ERF_USE_WSM6_FORT
        if (run_wsm6_fort) {
            // Host-only Fortran reads mic_fab_vars via dataPtr(), so GPU writes
            // must complete before crossing the language boundary.
            Gpu::streamSynchronize();
            mp_wsm6_run_c(
                t_arr.dataPtr(),
                qv_arr.dataPtr(), qc_arr.dataPtr(), qi_arr.dataPtr(),
                qr_arr.dataPtr(), qs_arr.dataPtr(), qg_arr.dataPtr(),
                den_arr.dataPtr(), p_arr.dataPtr(), delz_arr.dataPtr(),
                static_cast<double>(dt), g, cpd, cpv, rd, rv, t0c, ep1, ep2, qmin,
                xls, xlv0, xlf0, den0, denr, cliq, cice, psat,
                rainacc_arr.dataPtr(), rainncv_arr.dataPtr(), sr_arr.dataPtr(),
                snowacc_arr.dataPtr(), snowncv_arr.dataPtr(),
                graupacc_arr.dataPtr(), graupelncv_arr.dataPtr(),
                rainonly_arr.dataPtr(), snowonly_arr.dataPtr(),
                imlo, imhi, jmlo, jmhi, kmlo, kmhi,
                ilo, ihi, jlo, jhi, klo, khi, microphysics_debug_bridge, diag_i, diag_j);
        } else {
#endif
        // --- Phase 4 native C++ kernel ---

        // box2d for 1D per-column arrays (already defined above)
        // delqrs1/2/3, delqi: surface precipitation flux accumulators
        FArrayBox delqrs1_fab(box2d,1, Arena_Used);
        FArrayBox delqrs2_fab(box2d,1, Arena_Used);
        FArrayBox delqrs3_fab(box2d,1, Arena_Used);
        FArrayBox delqi_fab(box2d,1, Arena_Used);
        FArrayBox tstepsnow_fab(box2d,1, Arena_Used);
        FArrayBox tstepgraup_fab(box2d,1, Arena_Used);
        auto const& delqrs1_arr    = delqrs1_fab.array();
        auto const& delqrs2_arr    = delqrs2_fab.array();
        auto const& delqrs3_arr    = delqrs3_fab.array();
        auto const& delqi_arr      = delqi_fab.array();
        auto const& tstepsnow_arr   = tstepsnow_fab.array();
        auto const& tstepgraup_arr  = tstepgraup_fab.array();

        ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            delqrs1_arr(i,j,k) = Real(0.0);
            delqrs2_arr(i,j,k) = Real(0.0);
            delqrs3_arr(i,j,k) = Real(0.0);
            delqi_arr(i,j,k) = Real(0.0);
            tstepsnow_arr(i,j,k) = Real(0.0);
            tstepgraup_arr(i,j,k) = Real(0.0);
        });
        // 3D working FABs
        FArrayBox denfac_fab(fab_box,1, Arena_Used);  FArrayBox xni_fab(fab_box,1, Arena_Used);
        FArrayBox cpm_fab(fab_box,1, Arena_Used);     FArrayBox xl_fab(fab_box,1, Arena_Used);
        FArrayBox qsatw_fab(fab_box,1, Arena_Used);   FArrayBox qsati_fab(fab_box,1, Arena_Used);
        FArrayBox rhw_fab(fab_box,1, Arena_Used);     FArrayBox rhi_fab(fab_box,1, Arena_Used);
        FArrayBox den_tmp_fab(fab_box,1, Arena_Used); FArrayBox delz_tmp_fab(fab_box,1, Arena_Used);
        FArrayBox n0sfac_fab(fab_box,1, Arena_Used);
        FArrayBox qrs_tmp_r_fab(fab_box,1, Arena_Used); FArrayBox qrs_tmp_s_fab(fab_box,1, Arena_Used);
        FArrayBox qrs_tmp_g_fab(fab_box,1, Arena_Used);
        FArrayBox rslope_r_fab(fab_box,1, Arena_Used);  FArrayBox rslope_s_fab(fab_box,1, Arena_Used);
        FArrayBox rslope_g_fab(fab_box,1, Arena_Used);
        FArrayBox rslope2_r_fab(fab_box,1, Arena_Used); FArrayBox rslope2_s_fab(fab_box,1, Arena_Used);
        FArrayBox rslope2_g_fab(fab_box,1, Arena_Used);
        FArrayBox rslope3_r_fab(fab_box,1, Arena_Used); FArrayBox rslope3_s_fab(fab_box,1, Arena_Used);
        FArrayBox rslope3_g_fab(fab_box,1, Arena_Used);
        FArrayBox rslopeb_r_fab(fab_box,1, Arena_Used); FArrayBox rslopeb_s_fab(fab_box,1, Arena_Used);
        FArrayBox rslopeb_g_fab(fab_box,1, Arena_Used);
        FArrayBox work1_r_fab(fab_box,1, Arena_Used);   FArrayBox work1_s_fab(fab_box,1, Arena_Used);
        FArrayBox work1_g_fab(fab_box,1, Arena_Used);
        FArrayBox work2_fab(fab_box,1, Arena_Used);     FArrayBox workdiffw_fab(fab_box,1, Arena_Used);
        FArrayBox workdiffi_fab(fab_box,1, Arena_Used);
        FArrayBox workr_fab(fab_box,1, Arena_Used);     FArrayBox worka_fab(fab_box,1, Arena_Used);
        FArrayBox work1c_fab(fab_box,1, Arena_Used);
        FArrayBox denqrs1_fab(fab_box,1, Arena_Used);   FArrayBox denqrs2_fab(fab_box,1, Arena_Used);
        FArrayBox denqrs3_fab(fab_box,1, Arena_Used);   FArrayBox denqci_fab(fab_box,1, Arena_Used);
        FArrayBox fall_r_fab(fab_box,1, Arena_Used);    FArrayBox fall_s_fab(fab_box,1, Arena_Used);
        FArrayBox fall_g_fab(fab_box,1, Arena_Used);    FArrayBox fallc_fab(fab_box,1, Arena_Used);
        FArrayBox qsum_fab(fab_box,1, Arena_Used);
        FArrayBox nislfv_r_diag_fab(fab_box,6, Arena_Used);
        FArrayBox nislfv_sg_diag_fab(fab_box,6, Arena_Used);
        FArrayBox sed_cell_scratch_fab(fab_box, WSM6SedCellScratch::NumComps, Arena_Used);
        Box sed_node_box = amrex::surroundingNodes(fab_box, 2);
        FArrayBox sed_node_scratch_fab(sed_node_box, WSM6SedNodeScratch::NumComps, Arena_Used);
        // process rates
        FArrayBox praut_fab(fab_box,1, Arena_Used); FArrayBox pracw_fab(fab_box,1, Arena_Used);
        FArrayBox prevp_fab(fab_box,1, Arena_Used); FArrayBox psdep_fab(fab_box,1, Arena_Used);
        FArrayBox pgdep_fab(fab_box,1, Arena_Used); FArrayBox psaut_fab(fab_box,1, Arena_Used);
        FArrayBox pgaut_fab(fab_box,1, Arena_Used); FArrayBox praci_fab(fab_box,1, Arena_Used);
        FArrayBox piacr_fab(fab_box,1, Arena_Used); FArrayBox psaci_fab(fab_box,1, Arena_Used);
        FArrayBox psacw_fab(fab_box,1, Arena_Used); FArrayBox pgacw_fab(fab_box,1, Arena_Used);
        FArrayBox pgaci_fab(fab_box,1, Arena_Used); FArrayBox paacw_fab(fab_box,1, Arena_Used);
        FArrayBox pracs_fab(fab_box,1, Arena_Used); FArrayBox psacr_fab(fab_box,1, Arena_Used);
        FArrayBox pgacr_fab(fab_box,1, Arena_Used); FArrayBox pgacs_fab(fab_box,1, Arena_Used);
        FArrayBox pigen_fab(fab_box,1, Arena_Used); FArrayBox pidep_fab(fab_box,1, Arena_Used);
        FArrayBox pcond_fab(fab_box,1, Arena_Used); FArrayBox psmlt_fab(fab_box,1, Arena_Used);
        FArrayBox pgmlt_fab(fab_box,1, Arena_Used); FArrayBox pseml_fab(fab_box,1, Arena_Used);
        FArrayBox pgeml_fab(fab_box,1, Arena_Used); FArrayBox psevp_fab(fab_box,1, Arena_Used);
        FArrayBox pgevp_fab(fab_box,1, Arena_Used);
        FArrayBox pimlt_fab(fab_box,1, Arena_Used); FArrayBox pihmf_fab(fab_box,1, Arena_Used);
        FArrayBox pihtf_fab(fab_box,1, Arena_Used); FArrayBox pgfrz_fab(fab_box,1, Arena_Used);

        auto const& denfac_arr    = denfac_fab.array();
        auto const& xni_arr       = xni_fab.array();
        auto const& cpm_arr       = cpm_fab.array();
        auto const& xl_arr        = xl_fab.array();
        auto const& qsatw_arr     = qsatw_fab.array();
        auto const& qsati_arr     = qsati_fab.array();
        auto const& rhw_arr       = rhw_fab.array();
        auto const& rhi_arr       = rhi_fab.array();
        auto const& den_tmp_arr   = den_tmp_fab.array();
        auto const& delz_tmp_arr  = delz_tmp_fab.array();
        auto const& n0sfac_arr    = n0sfac_fab.array();
        auto const& qrs_tmp_r_arr = qrs_tmp_r_fab.array();
        auto const& qrs_tmp_s_arr = qrs_tmp_s_fab.array();
        auto const& qrs_tmp_g_arr = qrs_tmp_g_fab.array();
        auto const& rslope_r_arr  = rslope_r_fab.array();
        auto const& rslope_s_arr  = rslope_s_fab.array();
        auto const& rslope_g_arr  = rslope_g_fab.array();
        auto const& rslope2_r_arr = rslope2_r_fab.array();
        auto const& rslope2_s_arr = rslope2_s_fab.array();
        auto const& rslope2_g_arr = rslope2_g_fab.array();
        auto const& rslope3_r_arr = rslope3_r_fab.array();
        auto const& rslope3_s_arr = rslope3_s_fab.array();
        auto const& rslope3_g_arr = rslope3_g_fab.array();
        auto const& rslopeb_r_arr = rslopeb_r_fab.array();
        auto const& rslopeb_s_arr = rslopeb_s_fab.array();
        auto const& rslopeb_g_arr = rslopeb_g_fab.array();
        auto const& work1_r_arr   = work1_r_fab.array();
        auto const& work1_s_arr   = work1_s_fab.array();
        auto const& work1_g_arr   = work1_g_fab.array();
        auto const& work2_arr     = work2_fab.array();
        auto const& workdiffw_arr = workdiffw_fab.array();
        auto const& workdiffi_arr = workdiffi_fab.array();
        auto const& workr_arr     = workr_fab.array();
        auto const& worka_arr     = worka_fab.array();
        auto const& work1c_arr    = work1c_fab.array();
        auto const& denqrs1_arr   = denqrs1_fab.array();
        auto const& denqrs2_arr   = denqrs2_fab.array();
        auto const& denqrs3_arr   = denqrs3_fab.array();
        auto const& denqci_arr    = denqci_fab.array();
        auto const& fall_r_arr    = fall_r_fab.array();
        auto const& fall_s_arr    = fall_s_fab.array();
        auto const& fall_g_arr    = fall_g_fab.array();
        auto const& fallc_arr     = fallc_fab.array();
        auto const& qsum_arr      = qsum_fab.array();
        auto const& nislfv_r_diag_arr = nislfv_r_diag_fab.array();
        auto const& nislfv_sg_diag_arr = nislfv_sg_diag_fab.array();
        auto const& sed_cell_scratch_arr = sed_cell_scratch_fab.array();
        auto const& sed_node_scratch_arr = sed_node_scratch_fab.array();

        ParallelFor(fab_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            work1c_arr(i,j,k) = Real(0.0);
        });
        ParallelFor(fab_box, nislfv_r_diag_fab.nComp(), [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) {
            nislfv_r_diag_arr(i,j,k,n) = Real(0.0);
            nislfv_sg_diag_arr(i,j,k,n) = Real(0.0);
        });
        auto const& praut_arr     = praut_fab.array();
        auto const& pracw_arr     = pracw_fab.array();
        auto const& prevp_arr     = prevp_fab.array();
        auto const& psdep_arr     = psdep_fab.array();
        auto const& pgdep_arr     = pgdep_fab.array();
        auto const& psaut_arr     = psaut_fab.array();
        auto const& pgaut_arr     = pgaut_fab.array();
        auto const& praci_arr     = praci_fab.array();
        auto const& piacr_arr     = piacr_fab.array();
        auto const& psaci_arr     = psaci_fab.array();
        auto const& psacw_arr     = psacw_fab.array();
        auto const& pgacw_arr     = pgacw_fab.array();
        auto const& pgaci_arr     = pgaci_fab.array();
        auto const& paacw_arr     = paacw_fab.array();
        auto const& pracs_arr     = pracs_fab.array();
        auto const& psacr_arr     = psacr_fab.array();
        auto const& pgacr_arr     = pgacr_fab.array();
        auto const& pgacs_arr     = pgacs_fab.array();
        auto const& pigen_arr     = pigen_fab.array();
        auto const& pidep_arr     = pidep_fab.array();
        auto const& pcond_arr     = pcond_fab.array();
        auto const& psmlt_arr     = psmlt_fab.array();
        auto const& pgmlt_arr     = pgmlt_fab.array();
        auto const& pseml_arr     = pseml_fab.array();
        auto const& pgeml_arr     = pgeml_fab.array();
        auto const& psevp_arr     = psevp_fab.array();
        auto const& pgevp_arr     = pgevp_fab.array();
        auto const& pimlt_arr     = pimlt_fab.array();
        auto const& pihmf_arr     = pihmf_fab.array();
        auto const& pihtf_arr     = pihtf_fab.array();
        auto const& pgfrz_arr     = pgfrz_fab.array();

        // Moisture tags (erf.moisture_tags): each stage below that moves water between
        // species is followed by a kernel that moves the tags with it, every transfer taking
        // the tagged fraction of the species it draws on when the stage starts (a snapshot
        // of the water, tag_snap). The sedimentation hands the tags down each column
        // (moisture_tag_sediment_column), from the masses before (tag_mold) and after.
        const bool has_tags = static_cast<bool>(m_tag_q);
        const auto tag_arr  = (has_tags) ? m_tag_q->array(mfi) : Array4<Real>{};
        const int tg_n   = m_tags.n_tags;
        const int tg_nsp = m_tags.n_species;
        GpuArray<int,WSM6Tag::NumSpecies> tg_sp;
        for (int m = 0; m < WSM6Tag::NumSpecies; ++m) { tg_sp[m] = m_tag_sp[m]; }
        // Snapshot: the six species, in the order of WSM6Tag, then the temperature
        FArrayBox tag_snap_fab;
        FArrayBox tag_mold_fab;
        if (has_tags) {
            tag_snap_fab.resize(box, WSM6Tag::NumSpecies + 1, Arena_Used);
            tag_mold_fab.resize(box, WSM6Sed::NumComps, Arena_Used);
        }
        const auto tag_snap = (has_tags) ? tag_snap_fab.array() : Array4<Real>{};
        const auto tag_mold = (has_tags) ? tag_mold_fab.array() : Array4<Real>{};
        constexpr int snap_t = WSM6TagArrays::snap_t;
        WSM6TagArrays tags;
        tags.on   = has_tags;
        tags.tag  = tag_arr;
        tags.snap = tag_snap;
        tags.n    = tg_n;
        tags.nsp  = tg_nsp;
        tags.sp   = tg_sp;
        tags.q    = {qv_arr, qc_arr, qi_arr, qr_arr, qs_arr, qg_arr};
        tags.t    = t_arr;

        // Groups A-E: pre-loop setup
        // Clamp negative values (Group A)
        ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            qc_arr(i,j,k) = amrex::max(qc_arr(i,j,k), Real(0.0));
            qr_arr(i,j,k) = amrex::max(qr_arr(i,j,k), Real(0.0));
            qi_arr(i,j,k) = amrex::max(qi_arr(i,j,k), Real(0.0));
            qs_arr(i,j,k) = amrex::max(qs_arr(i,j,k), Real(0.0));
            qg_arr(i,j,k) = amrex::max(qg_arr(i,j,k), Real(0.0));
            den_tmp_arr(i,j,k)  = den_arr(i,j,k);
            delz_tmp_arr(i,j,k) = delz_arr(i,j,k);
        });
        wsm6_tag_limit(box, tags);

        // Group B: cpm, xl — computed once from initial state [lines 455-460]
        const Real xlv1_loc = m_xlv1;
        ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            cpm_arr(i,j,k) = wsm6_cpmcal(qv_arr(i,j,k), Real(qmin), Real(cpd), Real(cpv));
            xl_arr(i,j,k)  = wsm6_xlcal(t_arr(i,j,k), Real(xlv0), xlv1_loc, Real(t0c));
        });

        // Outer minor timestep loop (Rule 29)
        const int wsm6_loops = std::max(
            static_cast<int>(std::round(dt / dtcldcr)), 1);
        const Real dtcld = dt / static_cast<Real>(wsm6_loops);
        const Real qc0    = m_qc0;
        const Real qck1   = m_qck1;
        const Real pvtr   = m_pvtr;
        const Real pacrr  = m_pacrr;
        const Real precr1 = m_precr1;
        const Real precr2 = m_precr2;
        const Real roqimax= m_roqimax;
        const Real pvts   = m_pvts;
        const Real pacrc  = m_pacrc;
        const Real precs1 = m_precs1;
        const Real precs2 = m_precs2;
        const Real g6pbr  = m_g6pbr;
        const Real pvtg   = m_pvtg;
        const Real pacrg  = m_pacrg;
        const Real precg1 = m_precg1;
        const Real precg2 = m_precg2;

        // At the top of a fine patch, rain, snow, ... come in from the coarse level: add
        // each minor step's share of it to the top cell before that step, so it falls with
        // what is already there, and record it on the top face.
        const auto inflow_arr = (m_sed_inflow) ? m_sed_inflow->const_array(mfi)
                                               : Array4<const Real>{};
        const Real inflow_share = Real(1) / static_cast<Real>(wsm6_loops);

        for (int loop = 0; loop < wsm6_loops; ++loop) {
            if (inflow_arr) {
                const int inflow_flag = m_sed.inflow_flag_comp();
                ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int) {
                    if (inflow_arr(i,j,khi+1,inflow_flag) < Real(0.5)) { return; }
                    const Real fac = inflow_share / (den_arr(i,j,khi) * delz_arr(i,j,khi));
                    qi_arr(i,j,khi) += inflow_arr(i,j,khi+1,WSM6Sed::qi) * fac;
                    qr_arr(i,j,khi) += inflow_arr(i,j,khi+1,WSM6Sed::qr) * fac;
                    qs_arr(i,j,khi) += inflow_arr(i,j,khi+1,WSM6Sed::qs) * fac;
                    qg_arr(i,j,khi) += inflow_arr(i,j,khi+1,WSM6Sed::qg) * fac;
                    for (int n = 0; n < WSM6Sed::NumComps; ++n) {
                        sed_arr(i,j,khi+1,n) += inflow_arr(i,j,khi+1,n) * inflow_share;
                    }
                    // The tagged ice, rain, snow and graupel that come in with them
                    if (has_tags) {
                        const int falling[WSM6Sed::NumComps] = {WSM6Tag::i, WSM6Tag::r, WSM6Tag::s, WSM6Tag::g};
                        for (int t = 0; t < tg_n; ++t) {
                            for (int n = 0; n < WSM6Sed::NumComps; ++n) {
                                const int c = WSM6Sed::NumComps * (1 + t) + n;
                                tag_arr(i,j,khi,t*tg_nsp+tg_sp[falling[n]]) += inflow_arr(i,j,khi+1,c) * fac;
                                sed_arr(i,j,khi+1,c) += inflow_arr(i,j,khi+1,c) * inflow_share;
                            }
                        }
                    }
                });
            }
            // G1b: denfac = sqrt(den0/den)  [lines 503-515]
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                const Real invden = Real(1.0) / den_arr(i,j,k);
                denfac_arr(i,j,k) = std::sqrt(invden * Real(den0));
            });
            // G1c: qsatw, qsati, rhw, rhi  [lines 517-549]
            {
                const Real ttp  = Real(t0c) + Real(0.01);
                const Real dldt = Real(cpv) - Real(cliq);
                const Real xa   = -dldt / Real(rv);
                const Real xb   =  xa + Real(xlv0) / (Real(rv)*ttp);
                const Real dldti= Real(cpv) - Real(cice);
                const Real xai  = -dldti / Real(rv);
                const Real xbi  =  xai + Real(xls) / (Real(rv)*ttp);
                ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    const Real tr = ttp / t_arr(i,j,k);
                    Real qsw = use_shared_sat
                        ? Real(100.0)*erf_esatw(t_arr(i,j,k), sat_method)
                        : Real(psat)*std::exp(std::log(tr)*xa)*std::exp(xb*(Real(1.0)-tr));
                    qsw = amrex::min(qsw, Real(0.99)*p_arr(i,j,k));
                    qsw = Real(ep2)*qsw / (p_arr(i,j,k) - qsw);
                    qsw = amrex::max(qsw, Real(qmin));
                    qsatw_arr(i,j,k) = qsw;
                    rhw_arr(i,j,k)   = amrex::max(qv_arr(i,j,k)/qsw, Real(qmin));
                    Real qsi = use_shared_sat
                        ? Real(100.0)*erf_esati_or_esatw(t_arr(i,j,k), sat_method)
                        : (t_arr(i,j,k) < ttp)
                        ? Real(psat)*std::exp(std::log(tr)*xai)*std::exp(xbi*(Real(1.0)-tr))
                        : Real(psat)*std::exp(std::log(tr)*xa )*std::exp(xb *(Real(1.0)-tr));
                    qsi = amrex::min(qsi, Real(0.99)*p_arr(i,j,k));
                    qsi = Real(ep2)*qsi / (p_arr(i,j,k) - qsi);
                    qsi = amrex::max(qsi, Real(qmin));
                    qsati_arr(i,j,k) = qsi;
                    rhi_arr(i,j,k)   = amrex::max(qv_arr(i,j,k)/qsi, Real(qmin));
                });
            }
            // G2: zero all process rates each sub-step  [lines 555-594]
            // WSM6-CPP TAG: RATES_ZERO
            //   legacy_group: G2
            //   process: Zero all process rates each sub-step
            //   compare_vars: prevp, psdep, pgdep, praut, psaut, pgaut, pracw, praci, psaci, pracs, pidep, pcond, psmlt, pgmlt, pseml, psevp, fall_r, fall_s, fall_g, fallc
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                prevp_arr(i,j,k) = Real(0.0); psdep_arr(i,j,k) = Real(0.0);
                pgdep_arr(i,j,k) = Real(0.0); praut_arr(i,j,k) = Real(0.0);
                psaut_arr(i,j,k) = Real(0.0); pgaut_arr(i,j,k) = Real(0.0);
                pracw_arr(i,j,k) = Real(0.0); praci_arr(i,j,k) = Real(0.0);
                piacr_arr(i,j,k) = Real(0.0); psaci_arr(i,j,k) = Real(0.0);
                psacw_arr(i,j,k) = Real(0.0); pracs_arr(i,j,k) = Real(0.0);
                psacr_arr(i,j,k) = Real(0.0); pgacw_arr(i,j,k) = Real(0.0);
                paacw_arr(i,j,k) = Real(0.0); pgaci_arr(i,j,k) = Real(0.0);
                pgacr_arr(i,j,k) = Real(0.0); pgacs_arr(i,j,k) = Real(0.0);
                pigen_arr(i,j,k) = Real(0.0); pidep_arr(i,j,k) = Real(0.0);
                pcond_arr(i,j,k) = Real(0.0); psmlt_arr(i,j,k) = Real(0.0);
                pgmlt_arr(i,j,k) = Real(0.0); pseml_arr(i,j,k) = Real(0.0);
                pgeml_arr(i,j,k) = Real(0.0); psevp_arr(i,j,k) = Real(0.0);
                pgevp_arr(i,j,k) = Real(0.0);
                fall_r_arr(i,j,k) = Real(0.0); fall_s_arr(i,j,k) = Real(0.0);
                fall_g_arr(i,j,k) = Real(0.0); fallc_arr(i,j,k) = Real(0.0);
            });

            // G3: xni ice crystal number concentration  [lines 598-604]
            // WSM6-CPP TAG: XNI
            //   legacy_group: G3
            //   process: Ice crystal number concentration
            //   compare_vars: xni, qi, den
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                xni_arr(i,j,k) = wsm_ice_number(qi_arr(i,j,k), den_arr(i,j,k), Real(qmin));
            });

            // G4: pack qrs_tmp, first slope_wsm6 [lines 610-618]
            // WSM6-CPP TAG: SLOPE1
            //   legacy_group: G4
            //   process: First slope calculation
            //   compare_vars: rslope, rslope2, rslope3, rslopeb, falk, fall, work1
            const Real pidn0r_loc      = m_pidn0r;
            const Real rslopermax_loc  = m_rslopermax;
            const Real rsloperbmax_loc = m_rsloperbmax;
            const Real rsloper2max_loc = m_rsloper2max;
            const Real rsloper3max_loc = m_rsloper3max;
            const Real pidn0s_loc      = m_pidn0s;
            const Real rslopesmax_loc  = m_rslopesmax;
            const Real rslopesbmax_loc = m_rslopesbmax;
            const Real rslopes2max_loc = m_rslopes2max;
            const Real rslopes3max_loc = m_rslopes3max;
            const Real pidn0g_loc      = m_pidn0g;
            const Real rslopegmax_loc  = m_rslopegmax;
            const Real rslopegbmax_loc = m_rslopegbmax;
            const Real rslopeg2max_loc = m_rslopeg2max;
            const Real rslopeg3max_loc = m_rslopeg3max;
            const Real bvtg_loc        = m_bvtg;
            const Real pi_wsm6_loc     = m_pi_wsm6;
            const Real n0g_loc         = m_n0g;

            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                qrs_tmp_r_arr(i,j,k) = qr_arr(i,j,k);
                qrs_tmp_s_arr(i,j,k) = qs_arr(i,j,k);
                qrs_tmp_g_arr(i,j,k) = qg_arr(i,j,k);
                Real dummy_n0sfac;
                wsm6_slope_rain_cell(
                    qrs_tmp_r_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    pidn0r_loc, Real(qcrmin), rslopermax_loc, rsloperbmax_loc,
                    rsloper2max_loc, rsloper3max_loc, Real(bvtr), Real(pvtr),
                    rslope_r_arr(i,j,k), rslopeb_r_arr(i,j,k),
                    rslope2_r_arr(i,j,k), rslope3_r_arr(i,j,k),
                    work1_r_arr(i,j,k));
                wsm6_slope_snow_cell(
                    qrs_tmp_s_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    t_arr(i,j,k), pidn0s_loc, Real(alpha_wsm6),
                    Real(n0smax), Real(n0s), Real(t0c), Real(qcrmin),
                    rslopesmax_loc, rslopesbmax_loc,
                    rslopes2max_loc, rslopes3max_loc,
                    Real(bvts), Real(pvts),
                    rslope_s_arr(i,j,k), rslopeb_s_arr(i,j,k),
                    rslope2_s_arr(i,j,k), rslope3_s_arr(i,j,k),
                    work1_s_arr(i,j,k), dummy_n0sfac);
            wsm6_slope_graup_cell(
                    qrs_tmp_g_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    pidn0g_loc, Real(qcrmin),
                    rslopegmax_loc, rslopegbmax_loc,
                    rslopeg2max_loc, rslopeg3max_loc,
                    bvtg_loc, Real(pvtg),
                    rslope_g_arr(i,j,k), rslopeb_g_arr(i,j,k),
                    rslope2_g_arr(i,j,k), rslope3_g_arr(i,j,k),
                    work1_g_arr(i,j,k));
                n0sfac_arr(i,j,k) = dummy_n0sfac;
            });
            // G5a-G5e: sedimentation setup, nislfv calls, and flux updates
            ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int) {
                const int km_local = khi - klo + 1;

                constexpr Real qsum_min = Real(1.0e-15);
                auto den_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::den);
                };
                auto denfac_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::denfac);
                };
                auto t_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::tk);
                };
                auto dz_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::dz);
                };
                auto workr_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::workr_col);
                };
                auto worka_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::worka_col);
                };
                auto denqrs1_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::denqrs1_col);
                };
                auto denqrs2_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::denqrs2_col);
                };
                auto denqrs3_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::denqrs3_col);
                };
                auto qsum_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::qsum_col);
                };
                Real delqrs1_col = Real(0.0);
                Real delqrs2_col = Real(0.0);
                Real delqrs3_col = Real(0.0);

                // G5a: pack sedimentation work arrays
                for (int k = klo; k <= khi; ++k) {
                    const int kk = k - klo;
                    den_col(kk)    = den_arr(i,j,k);
                    denfac_col(kk) = denfac_arr(i,j,k);
                    t_col(kk)      = t_arr(i,j,k);
                    dz_col(kk)     = delz_tmp_arr(i,j,k);
                    workr_col(kk)  = work1_r_arr(i,j,k);
                    qsum_col(kk)   = amrex::max(qs_arr(i,j,k) + qg_arr(i,j,k), qsum_min);
                    if (qsum_col(kk) > qsum_min) {
                        worka_col(kk) = (work1_s_arr(i,j,k) * qs_arr(i,j,k)
                                       + work1_g_arr(i,j,k) * qg_arr(i,j,k))
                                      / qsum_col(kk);
                    } else {
                        worka_col(kk) = Real(0.0);
                    }
                    denqrs1_col(kk) = den_col(kk) * qr_arr(i,j,k);
                    denqrs2_col(kk) = den_col(kk) * qs_arr(i,j,k);
                    denqrs3_col(kk) = den_col(kk) * qg_arr(i,j,k);
                    if (qr_arr(i,j,k) <= Real(0.0)) {
                        workr_col(kk) = Real(0.0);
                    }
                }

                if (has_tags) {
                    for (int k = klo; k <= khi; ++k) {
                        const Real w = den_arr(i,j,k) * delz_arr(i,j,k);
                        tag_mold(i,j,k,WSM6Sed::qr) = w * qr_arr(i,j,k);
                        tag_mold(i,j,k,WSM6Sed::qs) = w * qs_arr(i,j,k);
                        tag_mold(i,j,k,WSM6Sed::qg) = w * qg_arr(i,j,k);
                    }
                }

                // The face fluxes are what the cells above each face lose: add the
                // top-down sums of rho*q*dz now, and subtract them after G5d.
                sedimentation_add_column_sums(sed_arr, WSM6Sed::qr, i, j, klo, khi, Real(1.0),
                    [&](int k) { return den_arr(i,j,k) * qr_arr(i,j,k) * delz_arr(i,j,k); });
                sedimentation_add_column_sums(sed_arr, WSM6Sed::qs, i, j, klo, khi, Real(1.0),
                    [&](int k) { return den_arr(i,j,k) * qs_arr(i,j,k) * delz_arr(i,j,k); });
                sedimentation_add_column_sums(sed_arr, WSM6Sed::qg, i, j, klo, khi, Real(1.0),
                    [&](int k) { return den_arr(i,j,k) * qg_arr(i,j,k) * delz_arr(i,j,k); });

                // G5b: rain sedimentation
                wsm6_nislfv_rain_plm_scratch(
                    km_local,
                    WSM6SedCellScratch::workr_col,
                    WSM6SedCellScratch::denqrs1_col,
                    &delqrs1_col, dtcld, 1,
                    sed_cell_scratch_arr, sed_node_scratch_arr, i, j, klo);
                // Strict Rule 30 snapshot: immediately after G5b
                for (int k = klo; k <= khi; ++k) {
                    const int kk = k - klo;
                    nislfv_r_diag_arr(i,j,k,0) = amrex::max(denqrs1_col(kk) / den_col(kk), Real(0.0));
                    nislfv_r_diag_arr(i,j,k,1) = denqrs1_col(kk) * workr_col(kk) / delz_arr(i,j,k);
                    nislfv_r_diag_arr(i,j,k,2) = workr_col(kk);
                    nislfv_r_diag_arr(i,j,k,3) = denqrs1_col(kk);
                    nislfv_r_diag_arr(i,j,k,4) = den_col(kk);
                    nislfv_r_diag_arr(i,j,k,5) = denfac_col(kk);
                }

                // G5c: snow + graupel sedimentation
                wsm6_nislfv_rain_plm6_scratch(
                    km_local,
                    WSM6SedCellScratch::worka_col,
                    WSM6SedCellScratch::denqrs2_col,
                    WSM6SedCellScratch::denqrs3_col,
                    &delqrs2_col, &delqrs3_col, dtcld, 1,
                    sed_cell_scratch_arr, sed_node_scratch_arr, i, j, klo);
                // Strict Rule 30 snapshot: immediately after G5c
                for (int k = klo; k <= khi; ++k) {
                    const int kk = k - klo;
                    nislfv_sg_diag_arr(i,j,k,0) = amrex::max(denqrs2_col(kk) / den_col(kk), Real(0.0));
                    nislfv_sg_diag_arr(i,j,k,1) = amrex::max(denqrs3_col(kk) / den_col(kk), Real(0.0));
                    nislfv_sg_diag_arr(i,j,k,2) = denqrs2_col(kk) * worka_col(kk) / delz_arr(i,j,k);
                    nislfv_sg_diag_arr(i,j,k,3) = denqrs3_col(kk) * worka_col(kk) / delz_arr(i,j,k);
                    nislfv_sg_diag_arr(i,j,k,4) = denqrs2_col(kk);
                    nislfv_sg_diag_arr(i,j,k,5) = denqrs3_col(kk);
                }

                // G5d: update species and fall speeds
                for (int k = klo; k <= khi; ++k) {
                    const int kk = k - klo;
                    qsum_arr(i,j,k) = qsum_col(kk);
                    workr_arr(i,j,k) = workr_col(kk);
                    worka_arr(i,j,k) = worka_col(kk);
                    denqrs1_arr(i,j,k) = denqrs1_col(kk);
                    denqrs2_arr(i,j,k) = denqrs2_col(kk);
                    denqrs3_arr(i,j,k) = denqrs3_col(kk);
                    qr_arr(i,j,k) = amrex::max(denqrs1_col(kk) / den_col(kk), Real(0.0));
                    qs_arr(i,j,k) = amrex::max(denqrs2_col(kk) / den_col(kk), Real(0.0));
                    qg_arr(i,j,k) = amrex::max(denqrs3_col(kk) / den_col(kk), Real(0.0));
                    fall_r_arr(i,j,k) = denqrs1_col(kk) * workr_col(kk) / delz_arr(i,j,k);
                    fall_s_arr(i,j,k) = denqrs2_col(kk) * worka_col(kk) / delz_arr(i,j,k);
                    fall_g_arr(i,j,k) = denqrs3_col(kk) * worka_col(kk) / delz_arr(i,j,k);
                }

                sedimentation_add_column_sums(sed_arr, WSM6Sed::qr, i, j, klo, khi, Real(-1.0),
                    [&](int k) { return den_arr(i,j,k) * qr_arr(i,j,k) * delz_arr(i,j,k); });
                sedimentation_add_column_sums(sed_arr, WSM6Sed::qs, i, j, klo, khi, Real(-1.0),
                    [&](int k) { return den_arr(i,j,k) * qs_arr(i,j,k) * delz_arr(i,j,k); });
                sedimentation_add_column_sums(sed_arr, WSM6Sed::qg, i, j, klo, khi, Real(-1.0),
                    [&](int k) { return den_arr(i,j,k) * qg_arr(i,j,k) * delz_arr(i,j,k); });

                if (has_tags) {
                    auto w = [&] (int k) { return den_arr(i,j,k) * delz_arr(i,j,k); };
                    moisture_tag_sediment_column(tag_arr, i, j, klo, khi, tg_n, tg_nsp, tg_sp[WSM6Tag::r],
                        [&] (int k) { return tag_mold(i,j,k,WSM6Sed::qr); },
                        [&] (int k) { return w(k) * qr_arr(i,j,k); }, w,
                        sed_arr, WSM6Sed::NumComps + WSM6Sed::qr, WSM6Sed::NumComps);
                    moisture_tag_sediment_column(tag_arr, i, j, klo, khi, tg_n, tg_nsp, tg_sp[WSM6Tag::s],
                        [&] (int k) { return tag_mold(i,j,k,WSM6Sed::qs); },
                        [&] (int k) { return w(k) * qs_arr(i,j,k); }, w,
                        sed_arr, WSM6Sed::NumComps + WSM6Sed::qs, WSM6Sed::NumComps);
                    moisture_tag_sediment_column(tag_arr, i, j, klo, khi, tg_n, tg_nsp, tg_sp[WSM6Tag::g],
                        [&] (int k) { return tag_mold(i,j,k,WSM6Sed::qg); },
                        [&] (int k) { return w(k) * qg_arr(i,j,k); }, w,
                        sed_arr, WSM6Sed::NumComps + WSM6Sed::qg, WSM6Sed::NumComps);
                }

                // G5e: slab fall fluxes at the lower boundary
                delqrs1_arr(i,j,0) = delqrs1_col / delz_arr(i,j,klo) / dtcld;
                delqrs2_arr(i,j,0) = delqrs2_col / delz_arr(i,j,klo) / dtcld;
                delqrs3_arr(i,j,0) = delqrs3_col / delz_arr(i,j,klo) / dtcld;
                fall_r_arr(i,j,klo) = delqrs1_arr(i,j,0);
                fall_s_arr(i,j,klo) = delqrs2_arr(i,j,0);
                fall_g_arr(i,j,klo) = delqrs3_arr(i,j,0);
            });

            // G6: repack qrs_tmp, second slope_wsm6 [lines 655-663]
            // slope params updated after sedimentation moved mass
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                qrs_tmp_r_arr(i,j,k) = qr_arr(i,j,k);
                qrs_tmp_s_arr(i,j,k) = qs_arr(i,j,k);
                qrs_tmp_g_arr(i,j,k) = qg_arr(i,j,k);
                Real dummy_n0sfac;
                wsm6_slope_rain_cell(
                    qrs_tmp_r_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    pidn0r_loc, Real(qcrmin), rslopermax_loc, rsloperbmax_loc,
                    rsloper2max_loc, rsloper3max_loc, Real(bvtr), Real(pvtr),
                    rslope_r_arr(i,j,k), rslopeb_r_arr(i,j,k),
                    rslope2_r_arr(i,j,k), rslope3_r_arr(i,j,k),
                    work1_r_arr(i,j,k));
                wsm6_slope_snow_cell(
                    qrs_tmp_s_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    t_arr(i,j,k), pidn0s_loc, Real(alpha_wsm6),
                    Real(n0smax), Real(n0s), Real(t0c), Real(qcrmin),
                    rslopesmax_loc, rslopesbmax_loc,
                    rslopes2max_loc, rslopes3max_loc,
                    Real(bvts), Real(pvts),
                    rslope_s_arr(i,j,k), rslopeb_s_arr(i,j,k),
                    rslope2_s_arr(i,j,k), rslope3_s_arr(i,j,k),
                    work1_s_arr(i,j,k), dummy_n0sfac);
                wsm6_slope_graup_cell(
                    qrs_tmp_g_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    pidn0g_loc, Real(qcrmin),
                    rslopegmax_loc, rslopegbmax_loc,
                    rslopeg2max_loc, rslopeg3max_loc,
                    bvtg_loc, Real(pvtg),
                    rslope_g_arr(i,j,k), rslopeb_g_arr(i,j,k),
                    rslope2_g_arr(i,j,k), rslope3_g_arr(i,j,k),
                    work1_g_arr(i,j,k));
            });

            wsm6_tag_snapshot(box, tags);
            // G7: melting (T>T0 only) [lines 665-704]
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                const Real supcol = Real(t0c) - t_arr(i,j,k);
                n0sfac_arr(i,j,k) = amrex::max(
                    amrex::min(std::exp(Real(alpha_wsm6) * supcol),
                               Real(n0smax) / Real(n0s)),
                    Real(1.0));

                if (t_arr(i,j,k) > Real(t0c)) {
                    const Real xlf = Real(xlf0);
                    work2_arr(i,j,k) = wsm6_venfac(
                        p_arr(i,j,k), t_arr(i,j,k), den_arr(i,j,k), Real(den0));

                    if (qs_arr(i,j,k) > Real(0.0)) {
                        const Real coeres =
                            rslope2_s_arr(i,j,k) *
                            std::sqrt(rslope_s_arr(i,j,k) * rslopeb_s_arr(i,j,k));
                        psmlt_arr(i,j,k) =
                            wsm6_xka(t_arr(i,j,k), den_arr(i,j,k)) / xlf *
                            (Real(t0c) - t_arr(i,j,k)) * pi_wsm6_loc * Real(0.5) *
                            n0sfac_arr(i,j,k) *
                            (Real(precs1) * rslope2_s_arr(i,j,k) +
                             Real(precs2) * work2_arr(i,j,k) * coeres) /
                            den_arr(i,j,k);
                        psmlt_arr(i,j,k) = amrex::min(
                            amrex::max(psmlt_arr(i,j,k) * dtcld,
                                       -qs_arr(i,j,k)),
                            Real(0.0));
                        qs_arr(i,j,k) = qs_arr(i,j,k) + psmlt_arr(i,j,k);
                        qr_arr(i,j,k) = qr_arr(i,j,k) - psmlt_arr(i,j,k);
                        t_arr(i,j,k) = t_arr(i,j,k) + xlf / cpm_arr(i,j,k) * psmlt_arr(i,j,k);
                    }

                    if (qg_arr(i,j,k) > Real(0.0)) {
                        const Real coeres =
                            rslope2_g_arr(i,j,k) *
                            std::sqrt(rslope_g_arr(i,j,k) * rslopeb_g_arr(i,j,k));
                        pgmlt_arr(i,j,k) =
                            wsm6_xka(t_arr(i,j,k), den_arr(i,j,k)) / xlf *
                            (Real(t0c) - t_arr(i,j,k)) *
                            (Real(precg1) * rslope2_g_arr(i,j,k) +
                             Real(precg2) * work2_arr(i,j,k) * coeres) /
                            den_arr(i,j,k);
                        pgmlt_arr(i,j,k) = amrex::min(
                            amrex::max(pgmlt_arr(i,j,k) * dtcld,
                                       -qg_arr(i,j,k)),
                            Real(0.0));
                        qg_arr(i,j,k) = qg_arr(i,j,k) + pgmlt_arr(i,j,k);
                        qr_arr(i,j,k) = qr_arr(i,j,k) - pgmlt_arr(i,j,k);
                        t_arr(i,j,k) = t_arr(i,j,k) + xlf / cpm_arr(i,j,k) * pgmlt_arr(i,j,k);
                    }
                }
            });

            wsm6_tag_apply(box, tags, [=] AMREX_GPU_DEVICE (const MoistureTagMove& move, int i, int j, int k) {
                move(-psmlt_arr(i,j,k), WSM6Tag::s, WSM6Tag::r);
                move(-pgmlt_arr(i,j,k), WSM6Tag::g, WSM6Tag::r);
            });

            // G8: cloud ice sedimentation/fallout [lines 708-735]
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                if (qi_arr(i,j,k) <= Real(0.0)) {
                    work1c_arr(i,j,k) = Real(0.0);
                } else {
                    const Real xni = wsm_ice_number(qi_arr(i,j,k), den_arr(i,j,k), Real(qmin));
                    const Real xmi = den_arr(i,j,k) * qi_arr(i,j,k) / xni;
                    const Real diameter = amrex::max(
                        amrex::min(Real(dicon) * std::sqrt(xmi), Real(dimax)),
                        Real(1.0e-25));
                    work1c_arr(i,j,k) = Real(1.49e4) *
                        std::exp(std::log(diameter) * Real(1.31));
                }
                denqci_arr(i,j,k) = den_arr(i,j,k) * qi_arr(i,j,k);
            });

            ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int) {
                const int km_local = khi - klo + 1;
                auto den_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::den);
                };
                auto denfac_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::denfac);
                };
                auto t_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::tk);
                };
                auto dz_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::dz);
                };
                auto work1c_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::work1c_col);
                };
                auto denqci_col = [&](int k) -> amrex::Real& {
                    return sed_cell_scratch_arr(i, j, klo + k, WSM6SedCellScratch::denqci_col);
                };
                Real delqi_col = Real(0.0);

                for (int k = klo; k <= khi; ++k) {
                    const int kk = k - klo;
                    den_col(kk)    = den_arr(i,j,k);
                    denfac_col(kk) = denfac_arr(i,j,k);
                    t_col(kk)      = t_arr(i,j,k);
                    dz_col(kk)     = delz_tmp_arr(i,j,k);
                    work1c_col(kk) = work1c_arr(i,j,k);
                    denqci_col(kk) = denqci_arr(i,j,k);
                }

                if (has_tags) {
                    for (int k = klo; k <= khi; ++k) {
                        tag_mold(i,j,k,WSM6Sed::qi) = den_arr(i,j,k) * delz_arr(i,j,k) * qi_arr(i,j,k);
                    }
                }

                // Face fluxes, as for G5: the top-down sums before, minus those after
                sedimentation_add_column_sums(sed_arr, WSM6Sed::qi, i, j, klo, khi, Real(1.0),
                    [&](int k) { return den_arr(i,j,k) * qi_arr(i,j,k) * delz_arr(i,j,k); });

                wsm6_nislfv_rain_plm_scratch(
                    km_local,
                    WSM6SedCellScratch::work1c_col,
                    WSM6SedCellScratch::denqci_col,
                    &delqi_col, dtcld, 0,
                    sed_cell_scratch_arr, sed_node_scratch_arr, i, j, klo);

                for (int k = klo; k <= khi; ++k) {
                    const int kk = k - klo;
                    work1c_arr(i,j,k) = work1c_col(kk);
                    denqci_arr(i,j,k) = denqci_col(kk);
                    qi_arr(i,j,k) = amrex::max(
                        denqci_col(kk) / den_col(kk), Real(0.0));
                }
                sedimentation_add_column_sums(sed_arr, WSM6Sed::qi, i, j, klo, khi, Real(-1.0),
                    [&](int k) { return den_arr(i,j,k) * qi_arr(i,j,k) * delz_arr(i,j,k); });

                if (has_tags) {
                    auto w = [&] (int k) { return den_arr(i,j,k) * delz_arr(i,j,k); };
                    moisture_tag_sediment_column(tag_arr, i, j, klo, khi, tg_n, tg_nsp, tg_sp[WSM6Tag::i],
                        [&] (int k) { return tag_mold(i,j,k,WSM6Sed::qi); },
                        [&] (int k) { return w(k) * qi_arr(i,j,k); }, w,
                        sed_arr, WSM6Sed::NumComps + WSM6Sed::qi, WSM6Sed::NumComps);
                }

                delqi_arr(i,j,0) = delqi_col / delz_arr(i,j,klo) / dtcld;
                fallc_arr(i,j,klo) = delqi_arr(i,j,0);
            });

            // G9: surface precipitation accumulation [lines 741-770]
            ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int) {
                const Real fallsum =
                    fall_r_arr(i,j,klo) + fall_s_arr(i,j,klo) +
                    fall_g_arr(i,j,klo) + fallc_arr(i,j,klo);
                const Real fallsum_qsi = fall_s_arr(i,j,klo) + fallc_arr(i,j,klo);
                const Real fallsum_qg = fall_g_arr(i,j,klo);
                const Real precip = delz_arr(i,j,klo) / denr * dtcld * Real(1000.0);

                if (fallsum > Real(0.0)) {
                    rainncv_arr(i,j,0) += fallsum * precip;
                    rainacc_arr(i,j,0) += fallsum * precip;
                }
                if (fallsum_qsi > Real(0.0)) {
                    tstepsnow_arr(i,j,0) += fallsum_qsi * precip;
                    snowncv_arr(i,j,0) += fallsum_qsi * precip;
                    snowacc_arr(i,j,0) += fallsum_qsi * precip;
                }
                if (fallsum_qg > Real(0.0)) {
                    tstepgraup_arr(i,j,0) += fallsum_qg * precip;
                    graupelncv_arr(i,j,0) += fallsum_qg * precip;
                    graupacc_arr(i,j,0) += fallsum_qg * precip;
                }
                rainonly_arr(i,j,0) += fall_r_arr(i,j,klo) * precip;
                snowonly_arr(i,j,0) += fall_s_arr(i,j,klo) * precip;
                if (fallsum > Real(0.0)) {
                    sr_arr(i,j,0) =
                        (snowncv_arr(i,j,0) + graupelncv_arr(i,j,0)) /
                        (rainncv_arr(i,j,0) + Real(1.0e-12));
                }
            });

            constexpr Real pi = Real(3.141592653589793238462643383279502884);

            wsm6_tag_limit(box, tags);
            wsm6_tag_snapshot(box, tags);
            // G10: instantaneous phase changes [lines 774-830]
            // WSM6-CPP TAG: PHASE
            //   legacy_group: G10
            //   process: Instantaneous phase changes
            //   compare_vars: t, q, qci, qrs
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                const Real supcol = Real(t0c) - t_arr(i,j,k);
                const Real xlf = (supcol < Real(0.0))
                    ? Real(xlf0)
                    : Real(xls) - xl_arr(i,j,k);
                pimlt_arr(i,j,k) = Real(0.0);
                pihmf_arr(i,j,k) = Real(0.0);
                pihtf_arr(i,j,k) = Real(0.0);
                pgfrz_arr(i,j,k) = Real(0.0);

                if (supcol < Real(0.0) && qi_arr(i,j,k) > Real(0.0)) {
                    pimlt_arr(i,j,k) = qi_arr(i,j,k);
                    qc_arr(i,j,k) = qc_arr(i,j,k) + qi_arr(i,j,k);
                    t_arr(i,j,k) = t_arr(i,j,k) - xlf / cpm_arr(i,j,k) * qi_arr(i,j,k);
                    qi_arr(i,j,k) = Real(0.0);
                }

                if (supcol > Real(40.0) && qc_arr(i,j,k) > Real(0.0)) {
                    pihmf_arr(i,j,k) = qc_arr(i,j,k);
                    qi_arr(i,j,k) = qi_arr(i,j,k) + qc_arr(i,j,k);
                    t_arr(i,j,k) = t_arr(i,j,k) + xlf / cpm_arr(i,j,k) * qc_arr(i,j,k);
                    qc_arr(i,j,k) = Real(0.0);
                }

                if (supcol > Real(0.0) && qc_arr(i,j,k) > Real(qmin)) {
                    const Real supcolt = amrex::min(supcol, Real(50.0));
                    const Real pfrzdtc = amrex::min(
                        Real(pfrz1) *
                        (std::exp(Real(pfrz2) * supcolt) - Real(1.0)) *
                        den_arr(i,j,k) / Real(denr) / Real(WSM6::xncr) *
                        qc_arr(i,j,k) * qc_arr(i,j,k) * dtcld,
                        qc_arr(i,j,k));
                    pihtf_arr(i,j,k) = pfrzdtc;
                    qi_arr(i,j,k) = qi_arr(i,j,k) + pfrzdtc;
                    t_arr(i,j,k) = t_arr(i,j,k) + xlf / cpm_arr(i,j,k) * pfrzdtc;
                    qc_arr(i,j,k) = qc_arr(i,j,k) - pfrzdtc;
                }

                if (supcol > Real(0.0) && qr_arr(i,j,k) > Real(0.0)) {
                    Real temp = rslope3_r_arr(i,j,k);
                    temp = temp * temp * rslope_r_arr(i,j,k);
                    const Real supcolt = amrex::min(supcol, Real(50.0));
                    const Real pfrzdtr = amrex::min(
                        Real(20.0) * pi * pi * Real(pfrz1) * Real(WSM6::n0r) *
                        Real(denr) / den_arr(i,j,k) *
                        (std::exp(Real(pfrz2) * supcolt) - Real(1.0)) *
                        temp * dtcld,
                        qr_arr(i,j,k));
                    pgfrz_arr(i,j,k) = pfrzdtr;
                    qg_arr(i,j,k) = qg_arr(i,j,k) + pfrzdtr;
                    t_arr(i,j,k) = t_arr(i,j,k) + xlf / cpm_arr(i,j,k) * pfrzdtr;
                    qr_arr(i,j,k) = qr_arr(i,j,k) - pfrzdtr;
                }
            });
            wsm6_tag_apply(box, tags, [=] AMREX_GPU_DEVICE (const MoistureTagMove& move, int i, int j, int k) {
                move(pimlt_arr(i,j,k), WSM6Tag::i, WSM6Tag::c);
                move(pihmf_arr(i,j,k), WSM6Tag::c, WSM6Tag::i);
                move(pihtf_arr(i,j,k), WSM6Tag::c, WSM6Tag::i);
                move(pgfrz_arr(i,j,k), WSM6Tag::r, WSM6Tag::g);
            });

            // G11: third slope_wsm6 call [lines 836-844]
            // WSM6-CPP TAG: SLOPE3
            //   legacy_group: G11
            //   process: Third slope calculation
            //   compare_vars: rslope, rslope2, rslope3, rslopeb, falk, fall, work1
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                qrs_tmp_r_arr(i,j,k) = qr_arr(i,j,k);
                qrs_tmp_s_arr(i,j,k) = qs_arr(i,j,k);
                qrs_tmp_g_arr(i,j,k) = qg_arr(i,j,k);
                Real dummy_n0sfac;
                wsm6_slope_rain_cell(
                    qrs_tmp_r_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    pidn0r_loc, Real(qcrmin), rslopermax_loc, rsloperbmax_loc,
                    rsloper2max_loc, rsloper3max_loc, Real(bvtr), Real(pvtr),
                    rslope_r_arr(i,j,k), rslopeb_r_arr(i,j,k),
                    rslope2_r_arr(i,j,k), rslope3_r_arr(i,j,k),
                    work1_r_arr(i,j,k));
                wsm6_slope_snow_cell(
                    qrs_tmp_s_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    t_arr(i,j,k), pidn0s_loc, Real(alpha_wsm6),
                    Real(n0smax), Real(n0s), Real(t0c), Real(qcrmin),
                    rslopesmax_loc, rslopesbmax_loc,
                    rslopes2max_loc, rslopes3max_loc,
                    Real(bvts), Real(pvts),
                    rslope_s_arr(i,j,k), rslopeb_s_arr(i,j,k),
                    rslope2_s_arr(i,j,k), rslope3_s_arr(i,j,k),
                    work1_s_arr(i,j,k), dummy_n0sfac);
                wsm6_slope_graup_cell(
                    qrs_tmp_g_arr(i,j,k), den_arr(i,j,k), denfac_arr(i,j,k),
                    pidn0g_loc, Real(qcrmin),
                    rslopegmax_loc, rslopegbmax_loc,
                    rslopeg2max_loc, rslopeg3max_loc,
                    bvtg_loc, Real(pvtg),
                    rslope_g_arr(i,j,k), rslopeb_g_arr(i,j,k),
                    rslope2_g_arr(i,j,k), rslope3_g_arr(i,j,k),
                    work1_g_arr(i,j,k));
                n0sfac_arr(i,j,k) = dummy_n0sfac;
            });
            // G12: workdiffw, workdiffi, work2 [lines 851-857]
            // WSM6-CPP TAG: DIFF_PREP
            //   legacy_group: G12
            //   process: Prepare diffusion/work terms
            //   compare_vars: workdiffw, workdiffi, work2
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                workdiffw_arr(i,j,k) = wsm6_diffac(
                    xl_arr(i,j,k), p_arr(i,j,k), t_arr(i,j,k),
                    den_arr(i,j,k), qsatw_arr(i,j,k), Real(rv));
                workdiffi_arr(i,j,k) = wsm6_diffac(
                    Real(xls), p_arr(i,j,k), t_arr(i,j,k),
                    den_arr(i,j,k), qsati_arr(i,j,k), Real(rv));
                work2_arr(i,j,k) = wsm6_venfac(
                    p_arr(i,j,k), t_arr(i,j,k), den_arr(i,j,k), Real(den0));
            });

            // G13a: warm rain — praut, pracw, prevp [lines 867-903]
            {
                const Real dtcld_l = dtcld;
                const Real qmin_l  = Real(qmin);
                const Real qcrmin_l= Real(qcrmin);
                ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    Real supsat = amrex::max(qv_arr(i,j,k), qmin_l)
                                - qsatw_arr(i,j,k);
                    Real satdt  = supsat / dtcld_l;
                    // praut: C->R autoconversion
                    if (qc_arr(i,j,k) > Real(qc0)) {
                        praut_arr(i,j,k) = amrex::min(
                            Real(qck1)*std::pow(qc_arr(i,j,k), Real(7.0/3.0)),
                            qc_arr(i,j,k)/dtcld_l);
                    }
                    // pracw: C->R accretion by rain
                    if (qr_arr(i,j,k) > qcrmin_l && qc_arr(i,j,k) > qmin_l) {
                        pracw_arr(i,j,k) = amrex::min(
                            Real(pacrr)*rslope3_r_arr(i,j,k)
                            *rslopeb_r_arr(i,j,k)
                            *qc_arr(i,j,k)*denfac_arr(i,j,k),
                            qc_arr(i,j,k)/dtcld_l);
                    }
                    // prevp: R evaporation/condensation
                    if (qr_arr(i,j,k) > Real(0.0)) {
                        Real coeres = rslope2_r_arr(i,j,k)*std::sqrt(
                            rslope_r_arr(i,j,k)*rslopeb_r_arr(i,j,k));
                        Real rate = (rhw_arr(i,j,k)-Real(1.0))
                            *(Real(precr1)*rslope2_r_arr(i,j,k)
                            + Real(precr2)*work2_arr(i,j,k)*coeres)
                            / workdiffw_arr(i,j,k);
                        if (rate < Real(0.0)) {
                            rate = amrex::max(rate, -qr_arr(i,j,k)/dtcld_l);
                            rate = amrex::max(rate, satdt/Real(2.0));
                        } else {
                            rate = amrex::min(rate, satdt/Real(2.0));
                        }
                        prevp_arr(i,j,k) = rate;
                    }
                });
            }
            // G13b: cold-rain, mixed-phase, and ice deposition/nucleation
            // [lines 904-1062, 1075-1192]
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                const Real supcol = Real(t0c) - t_arr(i,j,k);
                n0sfac_arr(i,j,k) = amrex::max(
                    amrex::min(std::exp(Real(alpha_wsm6) * supcol),
                               Real(n0smax) / Real(n0s)),
                    Real(1.0));

                const Real supsat = amrex::max(qv_arr(i,j,k), Real(qmin))
                                  - qsati_arr(i,j,k);
                const Real satdt = supsat / dtcld;
                int ifsat = 0;

                xni_arr(i,j,k) = wsm_ice_number(qi_arr(i,j,k), den_arr(i,j,k), Real(qmin));

                const Real xni = xni_arr(i,j,k);
                const Real eacrs = std::exp(Real(0.07) * (-supcol));

                const Real xmi = den_arr(i,j,k) * qi_arr(i,j,k) / xni;
                const Real diameter = amrex::min(
                    Real(dicon) * std::sqrt(xmi), Real(dimax));
                const Real vt2i = Real(1.49e4) * std::pow(diameter, Real(1.31));
                const Real vt2r = Real(pvtr) * rslopeb_r_arr(i,j,k)
                                * denfac_arr(i,j,k);
                const Real vt2s = Real(pvts) * rslopeb_s_arr(i,j,k)
                                * denfac_arr(i,j,k);
                const Real vt2g = Real(pvtg) * rslopeb_g_arr(i,j,k)
                                * denfac_arr(i,j,k);

                // Recompute qsum from the current qs/qg (they have changed since
                // qsum_arr was set in G5a) -- mirrors ERF_module_mp_wsm6.F90 l.1008
                const Real qsum = amrex::max(qs_arr(i,j,k) + qg_arr(i,j,k), Real(1.0e-15));
                qsum_arr(i,j,k) = qsum;
                const Real vt2ave = (qsum > Real(1.0e-15))
                    ? (vt2s * qs_arr(i,j,k) + vt2g * qg_arr(i,j,k)) / qsum
                    : Real(0.0);

                if (supcol > Real(0.0) && qi_arr(i,j,k) > Real(qmin)) {
                    if (qr_arr(i,j,k) > Real(qcrmin)) {
                        const Real acrfac =
                            Real(2.0) * rslope3_r_arr(i,j,k)
                          + Real(2.0) * diameter * rslope2_r_arr(i,j,k)
                          + diameter * diameter * rslope_r_arr(i,j,k);

                        // WSM6-CPP TAG: PRACI
                        //   legacy_group: G13b
                        //   process: Accretion of cloud ice by rain
                        //   compare_vars: praci, qi, qr, den
                        praci_arr(i,j,k) = Real(pi) * qi_arr(i,j,k) * Real(n0r)
                            * std::abs(vt2r - vt2i) * acrfac / Real(4.0);
                        praci_arr(i,j,k) *= std::pow(
                            amrex::min(
                                amrex::max(Real(0.0), qr_arr(i,j,k) / qi_arr(i,j,k)),
                                Real(1.0)),
                            Real(2.0));
                        praci_arr(i,j,k) = amrex::min(
                            praci_arr(i,j,k), qi_arr(i,j,k) / dtcld);

                        piacr_arr(i,j,k) = Real(pi) * Real(pi) * Real(avtr)
                            * Real(n0r) * Real(denr) * xni * denfac_arr(i,j,k)
                            * Real(g6pbr) * rslope3_r_arr(i,j,k)
                            * rslope3_r_arr(i,j,k) * rslopeb_r_arr(i,j,k)
                            / Real(24.0) / den_arr(i,j,k);
                        piacr_arr(i,j,k) *= std::pow(
                            amrex::min(
                                amrex::max(Real(0.0), qi_arr(i,j,k) / qr_arr(i,j,k)),
                                Real(1.0)),
                            Real(2.0));
                        piacr_arr(i,j,k) = amrex::min(
                            piacr_arr(i,j,k), qr_arr(i,j,k) / dtcld);
                    }

                    if (qs_arr(i,j,k) > Real(qcrmin)) {
                        const Real acrfac =
                            Real(2.0) * rslope3_s_arr(i,j,k)
                          + Real(2.0) * diameter * rslope2_s_arr(i,j,k)
                          + diameter * diameter * rslope_s_arr(i,j,k);
                        // WSM6-CPP TAG: PSACI
                        //   legacy_group: G13e
                        //   process: Accretion of cloud ice by snow
                        //   compare_vars: psaci, qi, qs, den
                        psaci_arr(i,j,k) = Real(pi) * qi_arr(i,j,k) * eacrs
                            * Real(n0s) * n0sfac_arr(i,j,k)
                            * std::abs(vt2ave - vt2i) * acrfac / Real(4.0);
                        psaci_arr(i,j,k) = amrex::min(
                            psaci_arr(i,j,k), qi_arr(i,j,k) / dtcld);
                    }

                    if (qg_arr(i,j,k) > Real(qcrmin)) {
                        const Real egi = std::exp(Real(0.07) * (-supcol));
                        const Real acrfac =
                            Real(2.0) * rslope3_g_arr(i,j,k)
                          + Real(2.0) * diameter * rslope2_g_arr(i,j,k)
                          + diameter * diameter * rslope_g_arr(i,j,k);
                        pgaci_arr(i,j,k) = Real(pi) * egi * qi_arr(i,j,k)
                              * n0g_loc * std::abs(vt2ave - vt2i) * acrfac
                             / Real(4.0);
                        pgaci_arr(i,j,k) = amrex::min(
                            pgaci_arr(i,j,k), qi_arr(i,j,k) / dtcld);
                    }
                }

                if (qs_arr(i,j,k) > Real(qcrmin) && qc_arr(i,j,k) > Real(qmin)) {
                    psacw_arr(i,j,k) = amrex::min(
                        Real(pacrc) * n0sfac_arr(i,j,k) * rslope3_s_arr(i,j,k)
                        * rslopeb_s_arr(i,j,k)
                        * std::pow(
                            amrex::min(
                                amrex::max(Real(0.0), qs_arr(i,j,k) / qc_arr(i,j,k)),
                                Real(1.0)),
                            Real(2.0))
                        * qc_arr(i,j,k) * denfac_arr(i,j,k),
                        qc_arr(i,j,k) / dtcld);
                }

                if (qg_arr(i,j,k) > Real(qcrmin) && qc_arr(i,j,k) > Real(qmin)) {
                    pgacw_arr(i,j,k) = amrex::min(
                        Real(pacrg) * rslope3_g_arr(i,j,k) * rslopeb_g_arr(i,j,k)
                        * std::pow(
                            amrex::min(
                                amrex::max(Real(0.0), qg_arr(i,j,k) / qc_arr(i,j,k)),
                                Real(1.0)),
                            Real(2.0))
                        * qc_arr(i,j,k) * denfac_arr(i,j,k),
                        qc_arr(i,j,k) / dtcld);
                }

                if (qsum > Real(1.0e-15)) {
                    paacw_arr(i,j,k) = (qs_arr(i,j,k) * psacw_arr(i,j,k)
                                      + qg_arr(i,j,k) * pgacw_arr(i,j,k))
                                     / qsum;
                }

                if (qs_arr(i,j,k) > Real(qcrmin) && qr_arr(i,j,k) > Real(qcrmin)) {
                    if (supcol > Real(0.0)) {
                        const Real acrfac =
                            Real(5.0) * rslope3_s_arr(i,j,k) * rslope3_s_arr(i,j,k)
                                * rslope_r_arr(i,j,k)
                          + Real(2.0) * rslope3_s_arr(i,j,k) * rslope2_s_arr(i,j,k)
                                * rslope2_r_arr(i,j,k)
                          + Real(0.5) * rslope2_s_arr(i,j,k) * rslope2_s_arr(i,j,k)
                                * rslope3_r_arr(i,j,k);
                        // WSM6-CPP TAG: PRACS
                        //   legacy_group: G13f
                        //   process: Accretion of snow by rain / rain-snow interaction
                        //   compare_vars: pracs, qr, qs, den
                        pracs_arr(i,j,k) = Real(pi) * Real(pi) * Real(n0r)
                            * Real(n0s) * n0sfac_arr(i,j,k)
                            * std::abs(vt2r - vt2ave) * (Real(dens_snow) / den_arr(i,j,k))
                            * acrfac;
                        pracs_arr(i,j,k) *= std::pow(
                            amrex::min(
                                amrex::max(Real(0.0), qr_arr(i,j,k) / qs_arr(i,j,k)),
                                Real(1.0)),
                            Real(2.0));
                        pracs_arr(i,j,k) = amrex::min(
                            pracs_arr(i,j,k), qs_arr(i,j,k) / dtcld);
                    }

                    {
                        const Real acrfac =
                            Real(5.0) * rslope3_r_arr(i,j,k) * rslope3_r_arr(i,j,k)
                                * rslope_s_arr(i,j,k)
                          + Real(2.0) * rslope3_r_arr(i,j,k) * rslope2_r_arr(i,j,k)
                                * rslope2_s_arr(i,j,k)
                          + Real(0.5) * rslope2_r_arr(i,j,k) * rslope2_r_arr(i,j,k)
                                * rslope3_s_arr(i,j,k);
                        psacr_arr(i,j,k) = Real(pi) * Real(pi) * Real(n0r)
                            * Real(n0s) * n0sfac_arr(i,j,k)
                            * std::abs(vt2ave - vt2r) * (Real(denr) / den_arr(i,j,k))
                            * acrfac;
                        psacr_arr(i,j,k) *= std::pow(
                            amrex::min(
                                amrex::max(Real(0.0), qs_arr(i,j,k) / qr_arr(i,j,k)),
                                Real(1.0)),
                            Real(2.0));
                        psacr_arr(i,j,k) = amrex::min(
                            psacr_arr(i,j,k), qr_arr(i,j,k) / dtcld);
                    }
                }

                // pgacr: accretion of rain by graupel [HL A12] [LFO 42]
                //        (T<T0: R->G) (T>=T0: enhance melting of graupel)
                // This depends only on graupel and rain, so it must not be nested inside
                //     the (qs,qr) test above -- otherwise a rain/graupel column with
                //     negligible snow would never accrete rain onto graupel
                if (qg_arr(i,j,k) > Real(qcrmin) && qr_arr(i,j,k) > Real(qcrmin)) {
                    const Real acrfac =
                        Real(5.0) * rslope3_r_arr(i,j,k) * rslope3_r_arr(i,j,k)
                            * rslope_g_arr(i,j,k)
                      + Real(2.0) * rslope3_r_arr(i,j,k) * rslope2_r_arr(i,j,k)
                            * rslope2_g_arr(i,j,k)
                      + Real(0.5) * rslope2_r_arr(i,j,k) * rslope2_r_arr(i,j,k)
                            * rslope3_g_arr(i,j,k);
                    pgacr_arr(i,j,k) = Real(pi) * Real(pi) * Real(n0r)
                        * n0g_loc * std::abs(vt2ave - vt2r)
                        * (Real(denr) / den_arr(i,j,k)) * acrfac;
                    pgacr_arr(i,j,k) *= std::pow(
                        amrex::min(
                            amrex::max(Real(0.0), qg_arr(i,j,k) / qr_arr(i,j,k)),
                            Real(1.0)),
                        Real(2.0));
                    pgacr_arr(i,j,k) = amrex::min(
                        pgacr_arr(i,j,k), qr_arr(i,j,k) / dtcld);
                }

                if (qg_arr(i,j,k) > Real(qcrmin) && qs_arr(i,j,k) > Real(qcrmin)) {
                    pgacs_arr(i,j,k) = Real(0.0);
                }

                if (supcol <= Real(0.0)) {
                    const Real xlf = Real(xlf0);
                    if (qs_arr(i,j,k) > Real(0.0)) {
                        // WSM6-CPP TAG: PSEML
                        //   legacy_group: G13g
                        //   process: Snow evaporation/sublimation
                        //   compare_vars: pseml, qs, qv, qsat, den
                        pseml_arr(i,j,k) = amrex::min(
                            amrex::max(
                                Real(cliq) * supcol
                                * (paacw_arr(i,j,k) + psacr_arr(i,j,k)) / xlf,
                                -qs_arr(i,j,k) / dtcld),
                            Real(0.0));
                    }
                    if (qg_arr(i,j,k) > Real(0.0)) {
                        pgeml_arr(i,j,k) = amrex::min(
                            amrex::max(
                                Real(cliq) * supcol
                                * (paacw_arr(i,j,k) + pgacr_arr(i,j,k)) / xlf,
                                -qg_arr(i,j,k) / dtcld),
                            Real(0.0));
                    }
                }

                if (supcol > Real(0.0)) {
                    if (qi_arr(i,j,k) > Real(0.0) && ifsat != 1) {
                        // WSM6-CPP TAG: PIDEP
                        //   legacy_group: G13h
                        //   process: Ice deposition/sublimation
                        //   compare_vars: pidep, qi, qv, qsat, den, t
                        pidep_arr(i,j,k) = Real(4.0) * diameter * xni
                            * (rhi_arr(i,j,k) - Real(1.0))
                            / workdiffi_arr(i,j,k);
                        Real supice = satdt - prevp_arr(i,j,k);
                        if (pidep_arr(i,j,k) < Real(0.0)) {
                            pidep_arr(i,j,k) = amrex::max(
                                amrex::max(pidep_arr(i,j,k), satdt / Real(2.0)),
                                supice);
                            pidep_arr(i,j,k) = amrex::max(
                                pidep_arr(i,j,k), -qi_arr(i,j,k) / dtcld);
                        } else {
                            pidep_arr(i,j,k) = amrex::min(
                                amrex::min(pidep_arr(i,j,k), satdt / Real(2.0)),
                                supice);
                        }
                        if (std::abs(prevp_arr(i,j,k) + pidep_arr(i,j,k))
                            >= std::abs(satdt)) {
                            ifsat = 1;
                        }
                    }

                    if (qs_arr(i,j,k) > Real(0.0) && ifsat != 1) {
                        const Real coeres = rslope2_s_arr(i,j,k)
                                          * std::sqrt(rslope_s_arr(i,j,k)
                                                      * rslopeb_s_arr(i,j,k));
                        psdep_arr(i,j,k) = (rhi_arr(i,j,k) - Real(1.0))
                            * n0sfac_arr(i,j,k)
                            * (Real(precs1) * rslope2_s_arr(i,j,k)
                               + Real(precs2) * work2_arr(i,j,k) * coeres)
                            / workdiffi_arr(i,j,k);
                        Real supice = satdt - prevp_arr(i,j,k) - pidep_arr(i,j,k);
                        if (psdep_arr(i,j,k) < Real(0.0)) {
                            psdep_arr(i,j,k) = amrex::max(
                                psdep_arr(i,j,k), -qs_arr(i,j,k) / dtcld);
                            psdep_arr(i,j,k) = amrex::max(
                                amrex::max(psdep_arr(i,j,k), satdt / Real(2.0)),
                                supice);
                        } else {
                            psdep_arr(i,j,k) = amrex::min(
                                amrex::min(psdep_arr(i,j,k), satdt / Real(2.0)),
                                supice);
                        }
                        if (std::abs(prevp_arr(i,j,k) + pidep_arr(i,j,k)
                                     + psdep_arr(i,j,k))
                            >= std::abs(satdt)) {
                            ifsat = 1;
                        }
                    }

                    if (qg_arr(i,j,k) > Real(0.0) && ifsat != 1) {
                        const Real coeres = rslope2_g_arr(i,j,k)
                                          * std::sqrt(rslope_g_arr(i,j,k)
                                                      * rslopeb_g_arr(i,j,k));
                        pgdep_arr(i,j,k) = (rhi_arr(i,j,k) - Real(1.0))
                            * (Real(precg1) * rslope2_g_arr(i,j,k)
                               + Real(precg2) * work2_arr(i,j,k) * coeres)
                            / workdiffi_arr(i,j,k);
                        Real supice = satdt - prevp_arr(i,j,k)
                                    - pidep_arr(i,j,k) - psdep_arr(i,j,k);
                        if (pgdep_arr(i,j,k) < Real(0.0)) {
                            pgdep_arr(i,j,k) = amrex::max(
                                pgdep_arr(i,j,k), -qg_arr(i,j,k) / dtcld);
                            pgdep_arr(i,j,k) = amrex::max(
                                amrex::max(pgdep_arr(i,j,k), satdt / Real(2.0)),
                                supice);
                        } else {
                            pgdep_arr(i,j,k) = amrex::min(
                                amrex::min(pgdep_arr(i,j,k), satdt / Real(2.0)),
                                supice);
                        }
                        if (std::abs(prevp_arr(i,j,k) + pidep_arr(i,j,k)
                                     + psdep_arr(i,j,k) + pgdep_arr(i,j,k))
                            >= std::abs(satdt)) {
                            ifsat = 1;
                        }
                    }

                    if (supsat > Real(0.0) && ifsat != 1) {
                        const Real supice = satdt - prevp_arr(i,j,k)
                                           - pidep_arr(i,j,k)
                                           - psdep_arr(i,j,k)
                                           - pgdep_arr(i,j,k);
                        const Real xni0 = Real(1.0e3) * std::exp(Real(0.1) * supcol);
                        const Real roqi0 = Real(4.92e-11) * std::pow(xni0, Real(1.33));
                        pigen_arr(i,j,k) = amrex::max(
                            Real(0.0),
                            (roqi0 / den_arr(i,j,k)
                             - amrex::max(qi_arr(i,j,k), Real(0.0))) / dtcld);
                        pigen_arr(i,j,k) = amrex::min(
                            amrex::min(pigen_arr(i,j,k), satdt), supice);
                    }

                    if (qi_arr(i,j,k) > Real(0.0)) {
                        const Real qimax = Real(roqimax) / den_arr(i,j,k);
                        // WSM6-CPP TAG: PSAUT
                        //   legacy_group: G13i
                        //   process: Autoconversion to snow
                        //   compare_vars: psaut, qi, qs, den
                        psaut_arr(i,j,k) = amrex::max(
                            Real(0.0), (qi_arr(i,j,k) - qimax) / dtcld);
                    }

                    if (qs_arr(i,j,k) > Real(0.0)) {
                        const Real alpha2 = Real(1.0e-3)
                            * std::exp(Real(0.09) * (-supcol));
                        pgaut_arr(i,j,k) = amrex::min(
                            amrex::max(
                                Real(0.0), alpha2 * (qs_arr(i,j,k) - Real(qs0))),
                            qs_arr(i,j,k) / dtcld);
                    }
                }

                if (supcol < Real(0.0)) {
                    if (qs_arr(i,j,k) > Real(0.0)
                        && rhw_arr(i,j,k) < Real(1.0)) {
                        const Real coeres = rslope2_s_arr(i,j,k)
                                          * std::sqrt(rslope_s_arr(i,j,k)
                                                      * rslopeb_s_arr(i,j,k));
                        // WSM6-CPP TAG: PSEVP
                        //   legacy_group: G13j
                        //   process: Graupel evaporation/sublimation
                        //   compare_vars: psevp, qg, qv, qsat, den
                        psevp_arr(i,j,k) = (rhw_arr(i,j,k) - Real(1.0))
                            * n0sfac_arr(i,j,k)
                            * (Real(precs1) * rslope2_s_arr(i,j,k)
                               + Real(precs2) * work2_arr(i,j,k) * coeres)
                            / workdiffw_arr(i,j,k);
                        psevp_arr(i,j,k) = amrex::min(
                            amrex::max(psevp_arr(i,j,k),
                                       -qs_arr(i,j,k) / dtcld),
                            Real(0.0));
                    }

                    if (qg_arr(i,j,k) > Real(0.0)
                        && rhw_arr(i,j,k) < Real(1.0)) {
                        const Real coeres = rslope2_g_arr(i,j,k)
                                          * std::sqrt(rslope_g_arr(i,j,k)
                                                      * rslopeb_g_arr(i,j,k));
                        pgevp_arr(i,j,k) = (rhw_arr(i,j,k) - Real(1.0))
                            * (Real(precg1) * rslope2_g_arr(i,j,k)
                               + Real(precg2) * work2_arr(i,j,k) * coeres)
                            / workdiffw_arr(i,j,k);
                        pgevp_arr(i,j,k) = amrex::min(
                            amrex::max(pgevp_arr(i,j,k),
                                       -qg_arr(i,j,k) / dtcld),
                            Real(0.0));
                    }
                }
            });
            wsm6_tag_snapshot(box, tags);
            // G14: mass conservation check and state update [lines 1200-1388]
            // WSM6-CPP TAG: UPDATE
            //   legacy_group: G14
            //   process: Mass conservation and state update
            //   compare_vars: t, q, qci, qrs, qv
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                const Real qmin_l  = Real(qmin);
                const Real qcrmin_l= Real(qcrmin);
                const Real t0c_l   = Real(t0c);

                const Real delta2 =
                    (qr_arr(i,j,k) < Real(1.0e-4) && qs_arr(i,j,k) < Real(1.0e-4))
                    ? Real(1.0) : Real(0.0);
                const Real delta3 =
                    (qr_arr(i,j,k) < Real(1.0e-4)) ? Real(1.0) : Real(0.0);

                if (t_arr(i,j,k) <= t0c_l) {
                    Real value, source, factor, xlf, xlwork2;

                    value = amrex::max(qmin_l, qc_arr(i,j,k));
                    source = (praut_arr(i,j,k) + pracw_arr(i,j,k)
                            + paacw_arr(i,j,k) + paacw_arr(i,j,k)) * dtcld;
//                            + paacw_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        praut_arr(i,j,k) = praut_arr(i,j,k) * factor;
                        pracw_arr(i,j,k) = pracw_arr(i,j,k) * factor;
                        paacw_arr(i,j,k) = paacw_arr(i,j,k) * factor;
                    }

                    value = amrex::max(qmin_l, qi_arr(i,j,k));
                    source = (psaut_arr(i,j,k) - pigen_arr(i,j,k)
                            - pidep_arr(i,j,k) + praci_arr(i,j,k)
                            + psaci_arr(i,j,k) + pgaci_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        psaut_arr(i,j,k) = psaut_arr(i,j,k) * factor;
                        pigen_arr(i,j,k) = pigen_arr(i,j,k) * factor;
                        pidep_arr(i,j,k) = pidep_arr(i,j,k) * factor;
                        praci_arr(i,j,k) = praci_arr(i,j,k) * factor;
                        psaci_arr(i,j,k) = psaci_arr(i,j,k) * factor;
                        pgaci_arr(i,j,k) = pgaci_arr(i,j,k) * factor;
                    }

                    value = amrex::max(qmin_l, qr_arr(i,j,k));
                    source = (-praut_arr(i,j,k) - prevp_arr(i,j,k)
                            - pracw_arr(i,j,k) + piacr_arr(i,j,k)
                            + psacr_arr(i,j,k) + pgacr_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        praut_arr(i,j,k) = praut_arr(i,j,k) * factor;
                        prevp_arr(i,j,k) = prevp_arr(i,j,k) * factor;
                        pracw_arr(i,j,k) = pracw_arr(i,j,k) * factor;
                        piacr_arr(i,j,k) = piacr_arr(i,j,k) * factor;
                        psacr_arr(i,j,k) = psacr_arr(i,j,k) * factor;
                        pgacr_arr(i,j,k) = pgacr_arr(i,j,k) * factor;
                    }

                    value = amrex::max(qmin_l, qs_arr(i,j,k));
                    source = -(psdep_arr(i,j,k) + psaut_arr(i,j,k)
                             - pgaut_arr(i,j,k) + paacw_arr(i,j,k)
                             + piacr_arr(i,j,k) * delta3
                             + praci_arr(i,j,k) * delta3
                             - pracs_arr(i,j,k) * (Real(1.0) - delta2)
                             + psacr_arr(i,j,k) * delta2
                             + psaci_arr(i,j,k) - pgacs_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        psdep_arr(i,j,k) = psdep_arr(i,j,k) * factor;
                        psaut_arr(i,j,k) = psaut_arr(i,j,k) * factor;
                        pgaut_arr(i,j,k) = pgaut_arr(i,j,k) * factor;
                        paacw_arr(i,j,k) = paacw_arr(i,j,k) * factor;
                        piacr_arr(i,j,k) = piacr_arr(i,j,k) * factor;
                        praci_arr(i,j,k) = praci_arr(i,j,k) * factor;
                        psaci_arr(i,j,k) = psaci_arr(i,j,k) * factor;
                        pracs_arr(i,j,k) = pracs_arr(i,j,k) * factor;
                        psacr_arr(i,j,k) = psacr_arr(i,j,k) * factor;
                        pgacs_arr(i,j,k) = pgacs_arr(i,j,k) * factor;
                    }

                    value = amrex::max(qmin_l, qg_arr(i,j,k));
                    source = -(pgdep_arr(i,j,k) + pgaut_arr(i,j,k)
                             + piacr_arr(i,j,k) * (Real(1.0) - delta3)
                             + praci_arr(i,j,k) * (Real(1.0) - delta3)
                             + psacr_arr(i,j,k) * (Real(1.0) - delta2)
                             + pracs_arr(i,j,k) * (Real(1.0) - delta2)
                             + pgaci_arr(i,j,k) + paacw_arr(i,j,k)
                             + pgacr_arr(i,j,k) + pgacs_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        pgdep_arr(i,j,k) = pgdep_arr(i,j,k) * factor;
                        pgaut_arr(i,j,k) = pgaut_arr(i,j,k) * factor;
                        piacr_arr(i,j,k) = piacr_arr(i,j,k) * factor;
                        praci_arr(i,j,k) = praci_arr(i,j,k) * factor;
                        psacr_arr(i,j,k) = psacr_arr(i,j,k) * factor;
                        pracs_arr(i,j,k) = pracs_arr(i,j,k) * factor;
                        paacw_arr(i,j,k) = paacw_arr(i,j,k) * factor;
                        pgaci_arr(i,j,k) = pgaci_arr(i,j,k) * factor;
                        pgacr_arr(i,j,k) = pgacr_arr(i,j,k) * factor;
                        pgacs_arr(i,j,k) = pgacs_arr(i,j,k) * factor;
                    }

                    work2_arr(i,j,k) = -(prevp_arr(i,j,k) + psdep_arr(i,j,k)
                                       + pgdep_arr(i,j,k) + pigen_arr(i,j,k)
                                       + pidep_arr(i,j,k));
                    qv_arr(i,j,k) = qv_arr(i,j,k) + work2_arr(i,j,k) * dtcld;
//                                       + paacw_arr(i,j,k))
                    qc_arr(i,j,k) = amrex::max(
                        qc_arr(i,j,k) - (praut_arr(i,j,k) + pracw_arr(i,j,k)
                                       + paacw_arr(i,j,k) + paacw_arr(i,j,k))
                                       * dtcld,
                        Real(0.0));
                    qr_arr(i,j,k) = amrex::max(
                        qr_arr(i,j,k) + (praut_arr(i,j,k) + pracw_arr(i,j,k)
                                       + prevp_arr(i,j,k) - piacr_arr(i,j,k)
                                       - pgacr_arr(i,j,k) - psacr_arr(i,j,k))
                                       * dtcld,
                        Real(0.0));
                    qi_arr(i,j,k) = amrex::max(
                        qi_arr(i,j,k) - (psaut_arr(i,j,k) + praci_arr(i,j,k)
                                       + psaci_arr(i,j,k) + pgaci_arr(i,j,k)
                                       - pigen_arr(i,j,k) - pidep_arr(i,j,k))
                                       * dtcld,
                        Real(0.0));
                    qs_arr(i,j,k) = amrex::max(
                        qs_arr(i,j,k) + (psdep_arr(i,j,k) + psaut_arr(i,j,k)
                                       + paacw_arr(i,j,k) - pgaut_arr(i,j,k)
                                       + piacr_arr(i,j,k) * delta3
                                       + praci_arr(i,j,k) * delta3
                                       + psaci_arr(i,j,k) - pgacs_arr(i,j,k)
                                       - pracs_arr(i,j,k) * (Real(1.0) - delta2)
                                       + psacr_arr(i,j,k) * delta2) * dtcld,
                        Real(0.0));
                    qg_arr(i,j,k) = amrex::max(
                        qg_arr(i,j,k) + (pgdep_arr(i,j,k) + pgaut_arr(i,j,k)
                                       + piacr_arr(i,j,k) * (Real(1.0) - delta3)
                                       + praci_arr(i,j,k) * (Real(1.0) - delta3)
                                       + psacr_arr(i,j,k) * (Real(1.0) - delta2)
                                       + pracs_arr(i,j,k) * (Real(1.0) - delta2)
                                       + pgaci_arr(i,j,k) + paacw_arr(i,j,k)
                                       + pgacr_arr(i,j,k) + pgacs_arr(i,j,k))
                                       * dtcld,
                        Real(0.0));
                    xlf = Real(xls) - xl_arr(i,j,k);
                    xlwork2 = -Real(xls) * (psdep_arr(i,j,k) + pgdep_arr(i,j,k)
                                          + pidep_arr(i,j,k) + pigen_arr(i,j,k))
                            - xl_arr(i,j,k) * prevp_arr(i,j,k)
                            - xlf * (piacr_arr(i,j,k) + paacw_arr(i,j,k)
                                   + paacw_arr(i,j,k) + pgacr_arr(i,j,k)
                                   + psacr_arr(i,j,k));
                    t_arr(i,j,k) = t_arr(i,j,k) - xlwork2 / cpm_arr(i,j,k) * dtcld;
                } else {
                    Real value, source, factor, xlf, xlwork2;

                    value = amrex::max(qmin_l, qc_arr(i,j,k));
                    source = (praut_arr(i,j,k) + pracw_arr(i,j,k)
                            + paacw_arr(i,j,k) + paacw_arr(i,j,k)) * dtcld;
//                            + paacw_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        praut_arr(i,j,k) = praut_arr(i,j,k) * factor;
                        pracw_arr(i,j,k) = pracw_arr(i,j,k) * factor;
                        paacw_arr(i,j,k) = paacw_arr(i,j,k) * factor;
                    }

                    value = amrex::max(qmin_l, qr_arr(i,j,k));
                    source = (-paacw_arr(i,j,k) - praut_arr(i,j,k)
                            + pseml_arr(i,j,k) + pgeml_arr(i,j,k)
                            - pracw_arr(i,j,k) - paacw_arr(i,j,k)
                            - prevp_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        praut_arr(i,j,k) = praut_arr(i,j,k) * factor;
                        prevp_arr(i,j,k) = prevp_arr(i,j,k) * factor;
                        pracw_arr(i,j,k) = pracw_arr(i,j,k) * factor;
                        paacw_arr(i,j,k) = paacw_arr(i,j,k) * factor;
                        pseml_arr(i,j,k) = pseml_arr(i,j,k) * factor;
                        pgeml_arr(i,j,k) = pgeml_arr(i,j,k) * factor;
                    }

                    value = amrex::max(qcrmin_l, qs_arr(i,j,k));
                    source = (pgacs_arr(i,j,k) - pseml_arr(i,j,k)
                            - psevp_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        pgacs_arr(i,j,k) = pgacs_arr(i,j,k) * factor;
                        psevp_arr(i,j,k) = psevp_arr(i,j,k) * factor;
                        pseml_arr(i,j,k) = pseml_arr(i,j,k) * factor;
                    }

                    value = amrex::max(qcrmin_l, qg_arr(i,j,k));
                    source = -(pgacs_arr(i,j,k) + pgevp_arr(i,j,k)
                             + pgeml_arr(i,j,k)) * dtcld;
                    if (source > value) {
                        factor = value / source;
                        pgacs_arr(i,j,k) = pgacs_arr(i,j,k) * factor;
                        pgevp_arr(i,j,k) = pgevp_arr(i,j,k) * factor;
                        pgeml_arr(i,j,k) = pgeml_arr(i,j,k) * factor;
                    }

                    work2_arr(i,j,k) = -(prevp_arr(i,j,k) + psevp_arr(i,j,k)
                                       + pgevp_arr(i,j,k));
                    qv_arr(i,j,k) = qv_arr(i,j,k) + work2_arr(i,j,k) * dtcld;
//                                       + paacw_arr(i,j,k))
                    qc_arr(i,j,k) = amrex::max(
                        qc_arr(i,j,k) - (praut_arr(i,j,k) + pracw_arr(i,j,k)
                                       + paacw_arr(i,j,k) + paacw_arr(i,j,k))
                                       * dtcld,
                        Real(0.0));
                    qr_arr(i,j,k) = amrex::max(
                        qr_arr(i,j,k) + (praut_arr(i,j,k) + pracw_arr(i,j,k)
                                       + prevp_arr(i,j,k) + paacw_arr(i,j,k)
                                       + paacw_arr(i,j,k) - pseml_arr(i,j,k)
                                       - pgeml_arr(i,j,k)) * dtcld,
                        Real(0.0));
                    qs_arr(i,j,k) = amrex::max(
                        qs_arr(i,j,k) + (psevp_arr(i,j,k) - pgacs_arr(i,j,k)
                                       + pseml_arr(i,j,k)) * dtcld,
                        Real(0.0));
                    qg_arr(i,j,k) = amrex::max(
                        qg_arr(i,j,k) + (pgacs_arr(i,j,k) + pgevp_arr(i,j,k)
                                       + pgeml_arr(i,j,k)) * dtcld,
                        Real(0.0));
                    xlf = Real(xls) - xl_arr(i,j,k);
                    xlwork2 = -xl_arr(i,j,k) * (prevp_arr(i,j,k)
                                              + psevp_arr(i,j,k)
                                              + pgevp_arr(i,j,k))
                            - xlf * (pseml_arr(i,j,k) + pgeml_arr(i,j,k));
                    t_arr(i,j,k) = t_arr(i,j,k) - xlwork2 / cpm_arr(i,j,k) * dtcld;
                }
            });
            // The transfers of G14, with its rates as scaled there, its branch and its
            // delta2 and delta3 from the water and temperature it started with
            {
                const Real dtcld_l = dtcld;
                wsm6_tag_apply(box, tags, [=] AMREX_GPU_DEVICE (const MoistureTagMove& move, int i, int j, int k) {
                    const Real qr0 = tag_snap(i,j,k,WSM6Tag::r);
                    const Real qs0 = tag_snap(i,j,k,WSM6Tag::s);
                    const Real d2 = (qr0 < Real(1.0e-4) && qs0 < Real(1.0e-4)) ? Real(1.0) : Real(0.0);
                    const Real d3 = (qr0 < Real(1.0e-4)) ? Real(1.0) : Real(0.0);
                    const Real dt_l = dtcld_l;
                    move(praut_arr(i,j,k)*dt_l, WSM6Tag::c, WSM6Tag::r);
                    move(pracw_arr(i,j,k)*dt_l, WSM6Tag::c, WSM6Tag::r);
                    move(prevp_arr(i,j,k)*dt_l, WSM6Tag::v, WSM6Tag::r);
                    if (tag_snap(i,j,k,snap_t) <= Real(t0c)) {
                        move(paacw_arr(i,j,k)*dt_l, WSM6Tag::c, WSM6Tag::s);
                        move(paacw_arr(i,j,k)*dt_l, WSM6Tag::c, WSM6Tag::g);
                        move(piacr_arr(i,j,k)*d3*dt_l, WSM6Tag::r, WSM6Tag::s);
                        move(piacr_arr(i,j,k)*(Real(1.0)-d3)*dt_l, WSM6Tag::r, WSM6Tag::g);
                        move(pgacr_arr(i,j,k)*dt_l, WSM6Tag::r, WSM6Tag::g);
                        move(psacr_arr(i,j,k)*d2*dt_l, WSM6Tag::r, WSM6Tag::s);
                        move(psacr_arr(i,j,k)*(Real(1.0)-d2)*dt_l, WSM6Tag::r, WSM6Tag::g);
                        move(psaut_arr(i,j,k)*dt_l, WSM6Tag::i, WSM6Tag::s);
                        move(pigen_arr(i,j,k)*dt_l, WSM6Tag::v, WSM6Tag::i);
                        move(pidep_arr(i,j,k)*dt_l, WSM6Tag::v, WSM6Tag::i);
                        move(praci_arr(i,j,k)*d3*dt_l, WSM6Tag::i, WSM6Tag::s);
                        move(praci_arr(i,j,k)*(Real(1.0)-d3)*dt_l, WSM6Tag::i, WSM6Tag::g);
                        move(psaci_arr(i,j,k)*dt_l, WSM6Tag::i, WSM6Tag::s);
                        move(pgaci_arr(i,j,k)*dt_l, WSM6Tag::i, WSM6Tag::g);
                        move(psdep_arr(i,j,k)*dt_l, WSM6Tag::v, WSM6Tag::s);
                        move(pgdep_arr(i,j,k)*dt_l, WSM6Tag::v, WSM6Tag::g);
                        move(pgaut_arr(i,j,k)*dt_l, WSM6Tag::s, WSM6Tag::g);
                        move(pracs_arr(i,j,k)*(Real(1.0)-d2)*dt_l, WSM6Tag::s, WSM6Tag::g);
                        move(pgacs_arr(i,j,k)*dt_l, WSM6Tag::s, WSM6Tag::g);
                    } else {
                        move(Real(2.0)*paacw_arr(i,j,k)*dt_l, WSM6Tag::c, WSM6Tag::r);
                        move(pseml_arr(i,j,k)*dt_l, WSM6Tag::r, WSM6Tag::s);
                        move(pgeml_arr(i,j,k)*dt_l, WSM6Tag::r, WSM6Tag::g);
                        move(psevp_arr(i,j,k)*dt_l, WSM6Tag::v, WSM6Tag::s);
                        move(pgevp_arr(i,j,k)*dt_l, WSM6Tag::v, WSM6Tag::g);
                        move(pgacs_arr(i,j,k)*dt_l, WSM6Tag::s, WSM6Tag::g);
                    }
                });
            }

            // G15: second qsat computation [lines 1390-1420]
            // WSM6-CPP TAG: QSAT2
            //   legacy_group: G15
            //   process: Second saturation mixing ratio computation
            //   compare_vars: qs, qvs, den, denfac, t, p
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                const Real ttp   = Real(t0c) + Real(0.01);
                const Real dldt  = Real(cpv) - Real(cliq);
                const Real xa    = -dldt / Real(rv);
                const Real xb    = xa + Real(xlv0) / (Real(rv) * ttp);

                Real tr = ttp / t_arr(i,j,k);
                Real qsw = use_shared_sat
                         ? Real(100.0) * erf_esatw(t_arr(i,j,k), sat_method)
                         : Real(psat) * std::exp(std::log(tr) * xa)
                                     * std::exp(xb * (Real(1.0) - tr));
                qsw = amrex::min(qsw, Real(0.99) * p_arr(i,j,k));
                qsatw_arr(i,j,k) = Real(ep2) * qsw / (p_arr(i,j,k) - qsw);
                qsatw_arr(i,j,k) = amrex::max(qsatw_arr(i,j,k), Real(qmin));
            });
            // G16: pcond condensational/evaporational update [lines 1427-1437]
            // WSM6-CPP TAG: PCOND
            //   legacy_group: G16
            //   process: Condensation/evaporation update
            //   compare_vars: pcond, t, qv, qc, qsat
            if (m_do_cond) {
                wsm6_tag_snapshot(box, tags);
                ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    const Real workcond = wsm6_conden(
                        t_arr(i,j,k), qv_arr(i,j,k), qsatw_arr(i,j,k),
                        xl_arr(i,j,k), cpm_arr(i,j,k), Real(qmin), Real(rv));
                    const Real work2loc = qc_arr(i,j,k) + workcond;
                    static_cast<void>(work2loc);
                    pcond_arr(i,j,k) = amrex::min(
                        amrex::max(workcond / dtcld, Real(0.0)),
                        amrex::max(qv_arr(i,j,k), Real(0.0)) / dtcld);
                    if (qc_arr(i,j,k) > Real(0.0) && workcond < Real(0.0)) {
                        pcond_arr(i,j,k) = amrex::max(workcond, -qc_arr(i,j,k)) / dtcld;
                    }
                    qv_arr(i,j,k) = qv_arr(i,j,k) - pcond_arr(i,j,k) * dtcld;
                    qc_arr(i,j,k) = amrex::max(
                        qc_arr(i,j,k) + pcond_arr(i,j,k) * dtcld,
                        Real(0.0));
                    t_arr(i,j,k) = t_arr(i,j,k)
                                 + pcond_arr(i,j,k) * xl_arr(i,j,k)
                                 / cpm_arr(i,j,k) * dtcld;
                });
            }

            if (m_do_cond) {
                const Real dtcld_l = dtcld;
                wsm6_tag_apply(box, tags, [=] AMREX_GPU_DEVICE (const MoistureTagMove& move, int i, int j, int k) {
                    move(pcond_arr(i,j,k)*dtcld_l, WSM6Tag::v, WSM6Tag::c);
                });
            }

            // G17: padding for small values [lines 1444-1449]
            // WSM6-CPP TAG: CLIP
            //   legacy_group: G17
            //   process: Padding/clipping for small values
            //   compare_vars: qv, qc, qr, qi, qs, qg
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                if (qc_arr(i,j,k) <= Real(qmin)) qc_arr(i,j,k) = Real(0.0);
                if (qi_arr(i,j,k) <= Real(qmin)) qi_arr(i,j,k) = Real(0.0);
            });
            wsm6_tag_limit(box, tags);

        }
#ifdef ERF_USE_WSM6_FORT
        }
#endif
        // Only a column standing on the domain bottom has a ground to accumulate precipitation on
        if (klo == m_geom.Domain().smallEnd(2)) {
            ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int) {
                rain_arr(i,j,klo)    += rainonly_arr(i,j,0);
                snow_arr(i,j,klo)    += snowonly_arr(i,j,0);
                graupel_arr(i,j,klo) += graupacc_arr(i,j,0);
                precip_arr(i,j,klo)  += rainacc_arr(i,j,0);
            });

            // Each tag set's share of what fell: the tagged fraction of the amount of each
            // species through the ground (recorded with the sedimentation), so that the tag
            // sets' shares add up to the scheme's own accumulations where the tags label all
            // the water
            if (m_tag_accum) {
                const auto& tag_acc = m_tag_accum->array(mfi);
                const int n_tags = m_tags.n_tags;
                ParallelFor(box2d, [=] AMREX_GPU_DEVICE (int i, int j, int) {
                    using namespace MoistureTagAccum;
                    const Real d_i = sed_arr(i,j,klo,WSM6Sed::qi);
                    const Real d_r = sed_arr(i,j,klo,WSM6Sed::qr);
                    const Real d_s = sed_arr(i,j,klo,WSM6Sed::qs);
                    const Real d_g = sed_arr(i,j,klo,WSM6Sed::qg);
                    for (int t = 0; t < n_tags; ++t) {
                        const int c = WSM6Sed::NumComps * (1 + t);
                        const int a = t * NumKinds;
                        const Real t_i = sed_arr(i,j,klo,c + WSM6Sed::qi);
                        const Real t_r = sed_arr(i,j,klo,c + WSM6Sed::qr);
                        const Real t_s = sed_arr(i,j,klo,c + WSM6Sed::qs);
                        const Real t_g = sed_arr(i,j,klo,c + WSM6Sed::qg);
                        tag_acc(i,j,klo,a + rain)    += rainonly_arr(i,j,0) * moisture_tag_share(t_r, d_r);
                        tag_acc(i,j,klo,a + snow)    += snowonly_arr(i,j,0) * moisture_tag_share(t_s, d_s);
                        tag_acc(i,j,klo,a + graupel) += graupacc_arr(i,j,0) * moisture_tag_share(t_g, d_g);
                        tag_acc(i,j,klo,a + precip)  += rainacc_arr(i,j,0)
                            * moisture_tag_share(t_i + t_r + t_s + t_g, d_i + d_r + d_s + d_g);
                    }
                });
            }
        }
    }
}
