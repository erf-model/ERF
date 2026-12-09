#include <cmath>
#include <limits>
#include <string>

#include <gtest/gtest.h>

#include <ERF_RRTMGP_AMReXSWKernels.H>

// RRTMGP SW layer kernel (sw_two_stream, AMReX backend) unit-test contract
// ------------------------------------------------------------------------
// sw_two_stream is templated on its real type, so these tests run the float
// kernel in every build, whatever ERF_PRECISION is:
//   1. Near conservative scattering (k -> 0) the float kernel agrees with the
//      double kernel (erf-model/ERF#5491). With the floor k^2 >= 1e-12 used
//      before, the float errors at w0 = 1 were 9e-4 to 6e-3 and gave negative
//      SW fluxes; the floor k >= 1e-3/(1 + gamma1 tau) gives at most 5e-6.
//   2. The direct-beam reflectance and transmittance are clamped to
//      0 <= Rdir, 0 <= Tdir, Rdir + Tdir <= 1 - Tnoscat, in both precisions.
//   3. The clamp passes a NaN through rather than replacing it by a bound.

namespace {

struct Layer { double Rdif, Tdif, Rdir, Tdir, Tnoscat; };

template <typename RealT>
Layer
run_sw_two_stream (double tau, double w0, double g, double mu0)
{
    RealT Rdif, Tdif, Rdir, Tdir, Tnoscat;
    rrtmgp::amrex_port::sw_two_stream<RealT>(RealT(mu0), RealT(1) / RealT(mu0), RealT(tau), RealT(w0), RealT(g),
                                             Rdif, Tdif, Rdir, Tdir, Tnoscat);
    return {double(Rdif), double(Tdif), double(Rdir), double(Tdir), double(Tnoscat)};
}

} // namespace

TEST(RRTMGPSWTwoStream, FloatMatchesDoubleNearConservativeScattering)
{
    // The inputs are exact in float, so both kernels see the same layer
    const double g = 0.75, mu0 = 0.5;
    const double tol = 5.0e-5;
    for (double w0 : {1.0, 1.0 - std::ldexp(1.0, -24)}) {
        for (double tau : {0.125, 1.0, 16.0}) {
            SCOPED_TRACE("w0 = 1 - " + std::to_string(1.0 - w0) + " tau=" + std::to_string(tau));
            const Layer f = run_sw_two_stream<float >(tau, w0, g, mu0);
            const Layer d = run_sw_two_stream<double>(tau, w0, g, mu0);
            EXPECT_NEAR(f.Rdif, d.Rdif, tol);
            EXPECT_NEAR(f.Tdif, d.Tdif, tol);
            EXPECT_NEAR(f.Rdir, d.Rdir, tol);
            EXPECT_NEAR(f.Tdir, d.Tdir, tol);
            EXPECT_NEAR(f.Tnoscat, d.Tnoscat, tol);
        }
    }
}

TEST(RRTMGPSWTwoStream, DirectBeamTermsStayWithinPhysicalBounds)
{
    // tau = 1e-10 is where the unclamped double kernel gave Rdir = -0.075, Tdir = -0.6
    for (double tau : {1.0e-10, 1.0e-4, 0.5, 20.0}) {
        for (double w0 : {0.3, 0.6, 0.99, 1.0}) {
            for (double g : {0.0, 0.5, 0.85}) {
                for (double mu0 : {0.05, 0.5, 1.0}) {
                    SCOPED_TRACE("tau=" + std::to_string(tau) + " w0=" + std::to_string(w0) +
                                 " g=" + std::to_string(g) + " mu0=" + std::to_string(mu0));
                    for (const Layer& L : {run_sw_two_stream<float >(tau, w0, g, mu0),
                                           run_sw_two_stream<double>(tau, w0, g, mu0)}) {
                        EXPECT_GE(L.Rdir, 0.0);
                        EXPECT_GE(L.Tdir, 0.0);
                        EXPECT_LE(L.Rdir + L.Tdir, (1.0 - L.Tnoscat) * (1.0 + 1.0e-6));
                    }
                }
            }
        }
    }
}

TEST(RRTMGPSWTwoStream, ClampPassesNaNThrough)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const Layer& L : {run_sw_two_stream<float >(1.0, nan, 0.75, 0.5),
                           run_sw_two_stream<double>(1.0, nan, 0.75, 0.5)}) {
        EXPECT_TRUE(std::isnan(L.Rdir));
        EXPECT_TRUE(std::isnan(L.Tdir));
    }
}
