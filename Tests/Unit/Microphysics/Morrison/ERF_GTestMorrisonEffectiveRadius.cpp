// Motivation (#5560): RRTMGP gave Morrison clouds a fixed 25 um ice radius although the
// scheme predicts ice number; these check the radii Morrison's size distributions imply.
#include <cmath>
#include <limits>

#include <AMReX_Gpu.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <gtest/gtest.h>

#include "ERF_MorrisonEffectiveRadius.H"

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

// Cloud-droplet radius written out with the gamma functions, as the scheme has it
Real cloud_radius_reference (Real qc, Real nc, Real p, Real t)
{
    const double dum  = double(p) / (287.15 * double(t));
    double pgam = 0.0005714 * (double(nc) / 1.0e6 * dum) + 0.2714;
    pgam = std::min(std::max(1.0 / (pgam * pgam) - 1.0, 2.0), 10.0);
    const double cons26 = amrex::Math::pi<double>() / 6.0 * 997.0;
    double lamc = std::cbrt(cons26 * double(nc) * std::tgamma(pgam + 4.0)
                            / (double(qc) * std::tgamma(pgam + 1.0)));
    lamc = std::min(std::max(lamc, (pgam + 1.0) / 60.0e-6), (pgam + 1.0) / 1.0e-6);
    return Real(std::tgamma(pgam + 4.0) / std::tgamma(pgam + 3.0) / lamc / 2.0 * 1.0e6);
}

// The device lambda lives here, not in a TEST body: nvcc rejects extended lambdas
// in the private TestBody member that the TEST macro generates
void device_radii (amrex::Gpu::DeviceVector<Real>& out)
{
    Real* o = out.data();
    amrex::ParallelFor(1, [=] AMREX_GPU_DEVICE (int)
    {
        o[0] = MorrisonRadius::ice_effective_radius(Real(1.0e-5), Real(1.0e5));
        o[1] = MorrisonRadius::cloud_effective_radius(Real(5.0e-4), Real(2.5e8), Real(9.0e4), Real(285.0));
    });
}

} // namespace

TEST(MorrisonEffectiveRadius, IceRadiusFollowsIceNumber)
{
    // Cirrus-like: qi = 1e-5 kg/kg, ni = 1e5 /kg
    const Real qi = Real(1.0e-5);
    const Real ni = Real(1.0e5);
    const double lam = std::cbrt(500.0 * amrex::Math::pi<double>() * double(ni) / double(qi));
    const Real expected = Real(1.5e6 / lam);
    const Real rei = MorrisonRadius::ice_effective_radius(qi, ni);
    EXPECT_NEAR(rei, expected, rel_tol() * expected);
    EXPECT_GT(rei, Real(50.0));
    EXPECT_LT(rei, Real(70.0));

    // Fewer crystals for the same mass are larger
    EXPECT_GT(MorrisonRadius::ice_effective_radius(qi, Real(1.0e4)), rei);
}

TEST(MorrisonEffectiveRadius, IceSlopeBoundedAsInScheme)
{
    const Real qi = Real(1.0e-4);
    // Very few crystals: the slope sits at lammini = 1/(2 dcs + 100 um)
    EXPECT_NEAR(MorrisonRadius::ice_effective_radius(qi, Real(1.0e-6)),
                Real(1.5e6) * (Real(2) * Real(125.0e-6) + Real(100.0e-6)), rel_tol() * Real(525.0));
    // Very many crystals: the slope sits at lammax = 1/(1 um)
    EXPECT_NEAR(MorrisonRadius::ice_effective_radius(qi, Real(1.0e20)), Real(1.5), rel_tol() * Real(1.5));
}

TEST(MorrisonEffectiveRadius, DefaultsWithoutMassOrNumber)
{
    EXPECT_EQ(MorrisonRadius::ice_effective_radius(Real(1.0e-15), Real(1.0e5)), MorrisonRadius::default_rei);
    EXPECT_EQ(MorrisonRadius::ice_effective_radius(Real(1.0e-5), Real(0.0)), MorrisonRadius::default_rei);
    EXPECT_EQ(MorrisonRadius::cloud_effective_radius(Real(1.0e-15), Real(2.5e8), Real(9.0e4), Real(285.0)),
              MorrisonRadius::default_rel);
    EXPECT_EQ(MorrisonRadius::cloud_effective_radius(Real(1.0e-3), Real(0.0), Real(9.0e4), Real(285.0)),
              MorrisonRadius::default_rel);
}

TEST(MorrisonEffectiveRadius, CloudRadiusMatchesGammaForm)
{
    const Real p = Real(9.0e4);
    const Real t = Real(285.0);
    const Real rho = p / (Real(287.15) * t);
    // Default constant droplet number, 250 cm^-3, as a number mixing ratio
    const Real nc = MorrisonRadius::default_ndcnst * Real(1.0e6) / rho;
    for (Real qc : {Real(1.0e-5), Real(1.0e-4), Real(5.0e-4), Real(2.0e-3)}) {
        const Real expected = cloud_radius_reference(qc, nc, p, t);
        EXPECT_NEAR(MorrisonRadius::cloud_effective_radius(qc, nc, p, t), expected, rel_tol() * expected)
            << "qc = " << qc;
    }
    // More droplets for the same water are smaller
    EXPECT_LT(MorrisonRadius::cloud_effective_radius(Real(5.0e-4), Real(4.0) * nc, p, t),
              MorrisonRadius::cloud_effective_radius(Real(5.0e-4), nc, p, t));
    // Bounded to mean diameters of at most 60 um: few droplets for much water
    const Real big = MorrisonRadius::cloud_effective_radius(Real(1.0e-2), Real(1.0), p, t);
    EXPECT_NEAR(big, cloud_radius_reference(Real(1.0e-2), Real(1.0), p, t), rel_tol() * big);
}

TEST(MorrisonEffectiveRadius, CallableOnDevice)
{
    amrex::Gpu::DeviceVector<Real> out(2);
    device_radii(out);
    amrex::Vector<Real> h(2);
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, out.begin(), out.end(), h.begin());
    EXPECT_NEAR(h[0], MorrisonRadius::ice_effective_radius(Real(1.0e-5), Real(1.0e5)), rel_tol() * h[0]);
    EXPECT_NEAR(h[1], MorrisonRadius::cloud_effective_radius(Real(5.0e-4), Real(2.5e8), Real(9.0e4), Real(285.0)),
                rel_tol() * h[1]);
}
