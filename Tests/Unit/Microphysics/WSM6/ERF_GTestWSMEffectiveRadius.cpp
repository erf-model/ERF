// Motivation (#5560): RRTMGP gave WSM6 and WDM6 clouds fixed 10/25 um radii; WRF hands
// RRTMG the radii of mp_wsm6_effectRad and effectRad_wdm6, which these reproduce.
#include <algorithm>
#include <cmath>

#include <AMReX_Gpu.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <gtest/gtest.h>

#include "ERF_WSMEffectiveRadius.H"

using amrex::Real;

namespace {

Real rel_tol ()
{
#ifdef AMREX_USE_FLOAT
    return Real(1.0e-5);
#else
    return Real(1.0e-12);
#endif
}

// WRF's formulas, in double, in meters
double wrf_rei (double qi, double rho)
{
    const double rqi = std::max(1.e-12, qi * rho);
    double temp = rho * std::max(qi, 1.e-12);
    temp = std::sqrt(std::sqrt(temp * temp * temp));
    const double ni = std::min(std::max(5.38e7 * temp, 1.e3), 1.e6);
    const double diai = 11.9 * std::sqrt(rqi / ni);
    return std::max(10.01e-6, std::min(0.75 * 0.163 * diai, 125.e-6));
}

double wrf_rel_wsm6 (double qc, double rho)
{
    const double pidnc = amrex::Math::pi<double>() * 1000.0 / 6.0;
    const double lamdac = std::cbrt(pidnc * 3.e8 / (qc * rho));
    return std::max(2.51e-6, std::min(1.5 / lamdac, 50.e-6));
}

double wrf_rel_wdm6 (double qc, double nc, double rho)
{
    const double pidnc = amrex::Math::pi<double>() * 1000.0 / 6.0;
    const double lamc = 2. * std::tgamma(5. / 3.) * std::cbrt(pidnc * nc / (qc * rho));
    return std::max(2.51e-6, std::min(1. / lamc, 50.e-6));
}

// The device lambda lives here, not in a TEST body: nvcc rejects extended lambdas
// in the private TestBody member that the TEST macro generates
void device_radii (amrex::Gpu::DeviceVector<Real>& out)
{
    Real* o = out.data();
    amrex::ParallelFor(1, [=] AMREX_GPU_DEVICE (int)
    {
        o[0] = WSMRadius::ice_effective_radius(Real(1.0e-4), Real(0.4));
        o[1] = WSMRadius::wsm6_cloud_effective_radius(Real(1.0e-3), Real(1.1));
        o[2] = WSMRadius::wdm6_cloud_effective_radius(Real(1.0e-3), Real(1.0e8), Real(1.1));
    });
}

} // namespace

TEST(WSMEffectiveRadius, IceMatchesWRF)
{
    for (Real rho : {Real(0.3), Real(0.7)}) {
        for (Real qi : {Real(1.0e-7), Real(1.0e-5), Real(1.0e-4), Real(1.0e-3)}) {
            const Real expected = Real(1.0e6 * wrf_rei(qi, rho));
            EXPECT_NEAR(WSMRadius::ice_effective_radius(qi, rho), expected, rel_tol() * expected)
                << "qi = " << qi << ", rho = " << rho;
        }
    }
    // Cirrus-like ice comes out well above the old fixed 25 um
    EXPECT_GT(WSMRadius::ice_effective_radius(Real(1.0e-4), Real(0.4)), Real(40.0));
    // and the bounds hold
    EXPECT_EQ(WSMRadius::ice_effective_radius(Real(1.0e-9), Real(0.4)), WSMRadius::rei_min);
    EXPECT_EQ(WSMRadius::ice_effective_radius(Real(1.0e-1), Real(1.0)), WSMRadius::rei_max);
}

TEST(WSMEffectiveRadius, CloudMatchesWRF)
{
    const Real rho = Real(1.1);
    for (Real qc : {Real(1.0e-6), Real(1.0e-4), Real(1.0e-3), Real(5.0e-3)}) {
        const Real e6 = Real(1.0e6 * wrf_rel_wsm6(qc, rho));
        EXPECT_NEAR(WSMRadius::wsm6_cloud_effective_radius(qc, rho), e6, rel_tol() * e6) << "qc = " << qc;
        for (Real nc : {Real(1.0e7), Real(1.0e8), Real(1.0e9)}) {
            const Real e = Real(1.0e6 * wrf_rel_wdm6(qc, nc, rho));
            EXPECT_NEAR(WSMRadius::wdm6_cloud_effective_radius(qc, nc, rho), e, rel_tol() * e)
                << "qc = " << qc << ", nc = " << nc;
        }
    }
    // More droplets for the same water are smaller
    EXPECT_LT(WSMRadius::wdm6_cloud_effective_radius(Real(1.0e-3), Real(1.0e9), rho),
              WSMRadius::wdm6_cloud_effective_radius(Real(1.0e-3), Real(1.0e8), rho));
}

TEST(WSMEffectiveRadius, BackgroundWithoutMassOrNumber)
{
    EXPECT_EQ(WSMRadius::ice_effective_radius(Real(0.0), Real(1.0)), WSMRadius::rei_bg);
    EXPECT_EQ(WSMRadius::wsm6_cloud_effective_radius(Real(0.0), Real(1.0)), WSMRadius::rel_bg);
    EXPECT_EQ(WSMRadius::wdm6_cloud_effective_radius(Real(1.0e-3), Real(0.0), Real(1.0)), WSMRadius::rel_bg);
}

TEST(WSMEffectiveRadius, CallableOnDevice)
{
    amrex::Gpu::DeviceVector<Real> out(3);
    device_radii(out);
    amrex::Vector<Real> h(3);
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, out.begin(), out.end(), h.begin());
    EXPECT_NEAR(h[0], WSMRadius::ice_effective_radius(Real(1.0e-4), Real(0.4)), rel_tol() * h[0]);
    EXPECT_NEAR(h[1], WSMRadius::wsm6_cloud_effective_radius(Real(1.0e-3), Real(1.1)), rel_tol() * h[1]);
    EXPECT_NEAR(h[2], WSMRadius::wdm6_cloud_effective_radius(Real(1.0e-3), Real(1.0e8), Real(1.1)), rel_tol() * h[2]);
}
