#include <cmath>
#include "ERF_Constants.H"
#include "ERF_MoistPreview.H"

#include <gtest/gtest.h>

namespace {

using amrex::Real;

constexpr Real kFacCond = L_v / Cp_d;
constexpr Real kRdOcp   = R_d / Cp_d;

Real qsat (Real T, Real p)
{
    Real qs;
    erf_qsatw(T, Real(0.01) * p, qs);
    return qs;
}

// The cloud water a saturated parcel at (T, p) with vapor qv and cloud qc holds once lifted at
// fixed theta to p_new and adjusted to saturation at constant pressure, as the saturation
// adjustment schemes do: T_new = T_lift + (L/c_p) (qv - q_s(T_new, p_new)).
Real lifted_cloud (Real T, Real p, Real qv, Real qc, Real p_new)
{
    const Real T_lift = T * std::pow(p_new / p, kRdOcp);
    Real Tn = T_lift;
    for (int it = 0; it < 50; ++it) {
        Real qs, dqs;
        erf_qsatw_dtqsatw(Tn, Real(0.01) * p_new, qs, dqs);
        const Real F = -Tn + T_lift + kFacCond * (qv - qs);
        Tn -= F / (-Real(1) - kFacCond * dqs);
    }
    return qc + qv - qsat(Tn, p_new);
}

} // namespace

// Motivation: the condensation a saturated parcel undergoes as it rises must match a saturation
// adjustment of the lifted parcel to first order in the time step, so that the preview the
// pseudo-incompressible constraint takes is the heating the microphysics then applies.
TEST(MoistPreview, RisingSaturatedParcelMatchesSaturationAdjustment)
{
    const Real T  = Real(285.0);
    const Real p  = Real(85000.0);
    const Real qv = qsat(T, p);
    const Real qc = Real(1.0e-3);
    const Real rho  = p / (R_d * T * (Real(1) + R_v / R_d * qv));
    const Real dpdz = -CONST_GRAV * rho * (Real(1) + qv);
    const Real w    = Real(3.0);

    Real err_prev = Real(0);
    for (const Real dt : {Real(4.0), Real(2.0), Real(1.0)}) {
        const Real C = saturated_condensation_rate(T, p, dpdz, w, qc, dt, kFacCond, kRdOcp,
                                                   SatMethod::Flatau);
        EXPECT_GT(C, Real(0)) << "a rising saturated parcel condenses";
        const Real dqc = lifted_cloud(T, p, qv, qc, p + dpdz * w * dt) - qc;
        const Real err = std::abs(C * dt - dqc);
        EXPECT_LT(err, Real(1.0e-2) * dqc) << "dt = " << dt;
        if (err_prev > Real(0)) {
            // second order in dt: halving dt divides the difference by about 4
            EXPECT_GT(err_prev / err, Real(3.0)) << "dt = " << dt;
            EXPECT_LT(err_prev / err, Real(5.0)) << "dt = " << dt;
        }
        err_prev = err;
    }
}

// Motivation: a sinking saturated parcel evaporates cloud water, but no more than it holds over
// the step, and a parcel at rest neither condenses nor evaporates.
TEST(MoistPreview, SinkingParcelEvaporatesAtMostItsCloud)
{
    const Real T  = Real(285.0);
    const Real p  = Real(85000.0);
    const Real qv = qsat(T, p);
    const Real rho  = p / (R_d * T * (Real(1) + R_v / R_d * qv));
    const Real dpdz = -CONST_GRAV * rho * (Real(1) + qv);

    const Real C_down = saturated_condensation_rate(T, p, dpdz, Real(-3.0), Real(1.0e-3), Real(1.0),
                                                    kFacCond, kRdOcp, SatMethod::Flatau);
    EXPECT_LT(C_down, Real(0));

    const Real qc_small = Real(1.0e-8);
    const Real dt       = Real(10.0);
    const Real C_clip = saturated_condensation_rate(T, p, dpdz, Real(-3.0), qc_small, dt,
                                                    kFacCond, kRdOcp, SatMethod::Flatau);
    EXPECT_EQ(C_clip, -qc_small / dt);

    EXPECT_EQ(saturated_condensation_rate(T, p, dpdz, Real(0.0), Real(1.0e-3), Real(1.0),
                                          kFacCond, kRdOcp, SatMethod::Flatau), Real(0));
}
