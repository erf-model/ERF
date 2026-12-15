#include <cmath>
#include <string>

#include <gtest/gtest.h>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <ERF_SDMacInterpolate.H>
#include <ERF_SuperDropletPC.H>

using namespace amrex;
using namespace SDAdvection;

// Keep device lambdas in public/free functions outside GoogleTest's private TestBody (NVCC).
struct SDMacChamberFixture {
    using PType = SuperDropletPC::ParticleType;

    Box dom{IntVect(0, 0, 0), IntVect(7, 7, 7)};
    RealBox rb{{0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}};
    Array<int, AMREX_SPACEDIM> is_per_int{{0, 0, 0}};
    Geometry geom{dom, rb, CoordSys::cartesian, is_per_int};
    BoxArray ba{dom};
    DistributionMapping dm{ba};
    Array<MultiFab, AMREX_SPACEDIM> umac;
    GpuArray<Real, AMREX_SPACEDIM> plo;
    GpuArray<Real, AMREX_SPACEDIM> dxi;
    GpuArray<bool, AMREX_SPACEDIM> is_per{{false, false, false}};
    GpuArray<ERF_BC, AMREX_SPACEDIM * 2> bcs{{
        ERF_BC::no_slip_wall, ERF_BC::no_slip_wall,
        ERF_BC::no_slip_wall, ERF_BC::no_slip_wall,
        ERF_BC::no_slip_wall, ERF_BC::no_slip_wall
    }};

    SDMacChamberFixture ()
    {
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            BoxArray fba = ba;
            fba.surroundingNodes(d);
            umac[d].define(fba, dm, 1, 1);
            // Allocate in managed/host-accessible arena if GPU is enabled so host-side
            // point checks and device ParallelFor fills both work cleanly.
            umac[d].setVal(0.0);
            plo[d] = geom.ProbLo(d);
            dxi[d] = geom.InvCellSize(d);
        }
    }

    GpuArray<Array4<const Real>, AMREX_SPACEDIM> constArrays () const
    {
        return {{
            umac[0].const_array(0),
            umac[1].const_array(0),
            umac[2].const_array(0)
        }};
    }

    GpuArray<Array4<Real>, AMREX_SPACEDIM> arrays ()
    {
        return {{
            umac[0].array(0),
            umac[1].array(0),
            umac[2].array(0)
        }};
    }

    static PType makeParticleAt (Real x, Real y, Real z)
    {
        PType p;
        p.id() = 1;
        p.cpu() = 0;
        p.pos(0) = static_cast<ParticleReal>(x);
        p.pos(1) = static_cast<ParticleReal>(y);
        p.pos(2) = static_cast<ParticleReal>(z);
        return p;
    }

    // Evaluate sd_mac_interpolate on device (or host when GPU disabled) for a single probe point
    void evalAt (Real x, Real y, Real z,
                 SDWallNormalInterp norm_mode,
                 SDWallTangentialInterp tang_mode,
                 ParticleReal out[AMREX_SPACEDIM]) const
    {
        const PType p = makeParticleAt(x, y, z);
        const auto carrs = constArrays();
        const auto l_plo = plo;
        const auto l_dxi = dxi;
        const auto l_dom = dom;
        const auto l_per = is_per;
        const auto l_bcs = bcs;
        Gpu::DeviceVector<ParticleReal> d_out(AMREX_SPACEDIM, ParticleReal(0));
        auto* p_out = d_out.data();
        ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept {
            sd_mac_interpolate(p, l_plo, l_dxi, carrs, p_out,
                               l_dom, l_per, l_bcs, norm_mode, tang_mode);
        });
        Gpu::copy(Gpu::deviceToHost, d_out.begin(), d_out.end(), out);
    }

    void evalAmrexAt (Real x, Real y, Real z, ParticleReal out[AMREX_SPACEDIM]) const
    {
        const PType p = makeParticleAt(x, y, z);
        const auto carrs = constArrays();
        const auto l_plo = plo;
        const auto l_dxi = dxi;
        Gpu::DeviceVector<ParticleReal> d_out(AMREX_SPACEDIM, ParticleReal(0));
        auto* p_out = d_out.data();
        ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept {
            amrex::mac_interpolate(p, l_plo, l_dxi, carrs, p_out);
        });
        Gpu::copy(Gpu::deviceToHost, d_out.begin(), d_out.end(), out);
    }
};

void sdmac_fill_linear_test (SDMacChamberFixture& f)
{
    auto arrs = f.arrays();
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        const Box& bx = f.umac[d].box(0);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            arrs[d](i, j, k) = Real(0.13) * (i + 1) - Real(0.07) * (j + 2) + Real(0.19) * (k + 3) + Real(0.05) * d;
        });
    }
    Gpu::streamSynchronize();
}

void sdmac_fill_quadratic_wall_normal (SDMacChamberFixture& f, Real c)
{
    auto arrs = f.arrays();
    const Real dx = f.geom.CellSize(0);
    const Real dz = f.geom.CellSize(2);
    ParallelFor(f.umac[2].box(0), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real z = k * dz;
        arrs[2](i, j, k) = -c * z * z;
    });
    ParallelFor(f.umac[0].box(0), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real x = i * dx;
        const Real dist = Real(1.0) - x;
        arrs[0](i, j, k) = c * dist * dist;
    });
    Gpu::streamSynchronize();
}

void sdmac_fill_tangential_halfcell (SDMacChamberFixture& f)
{
    auto arrs = f.arrays();
    ParallelFor(f.umac[0].box(0), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        arrs[0](i, j, k) = (k < 0) ? Real(99.0) : Real(2.0);
    });
    Gpu::streamSynchronize();
}

void sdmac_fill_solenoidal_curl (SDMacChamberFixture& f)
{
    auto arrs = f.arrays();
    const Real dx = f.geom.CellSize(0);
    const Real dy = f.geom.CellSize(1);
    const Real dz = f.geom.CellSize(2);
    const Real pi = Real(3.14159265358979323846);

    auto Ax = [=] AMREX_GPU_HOST_DEVICE (Real x, Real y, Real z) noexcept -> Real {
        return std::sin(pi * x) * std::sin(Real(2.0) * pi * y) * std::sin(pi * z)
             + Real(0.37) * std::sin(Real(2.0) * pi * x) * std::sin(pi * y) * std::sin(Real(3.0) * pi * z);
    };
    auto Ay = [=] AMREX_GPU_HOST_DEVICE (Real x, Real y, Real z) noexcept -> Real {
        return Real(-0.73) * std::sin(Real(2.0) * pi * x) * std::sin(pi * y) * std::sin(Real(2.0) * pi * z)
             + Real(0.29) * std::sin(pi * x) * std::sin(Real(3.0) * pi * y) * std::sin(pi * z);
    };
    auto Az = [=] AMREX_GPU_HOST_DEVICE (Real x, Real y, Real z) noexcept -> Real {
        return Real(0.51) * std::sin(pi * x) * std::sin(pi * y) * std::sin(Real(2.0) * pi * z);
    };

    ParallelFor(Box(IntVect(0, 0, 0), IntVect(8, 7, 7)), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real x  = i * dx;
        const Real y0 = j * dy,       y1 = (j + 1) * dy, yc = (j + Real(0.5)) * dy;
        const Real z0 = k * dz,       z1 = (k + 1) * dz, zc = (k + Real(0.5)) * dz;
        arrs[0](i, j, k) = (Az(x, y1, zc) - Az(x, y0, zc)) / dy
                         - (Ay(x, yc, z1) - Ay(x, yc, z0)) / dz;
    });
    ParallelFor(Box(IntVect(0, 0, 0), IntVect(7, 8, 7)), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real y  = j * dy;
        const Real x0 = i * dx,       x1 = (i + 1) * dx, xc = (i + Real(0.5)) * dx;
        const Real z0 = k * dz,       z1 = (k + 1) * dz, zc = (k + Real(0.5)) * dz;
        arrs[1](i, j, k) = (Ax(xc, y, z1) - Ax(xc, y, z0)) / dz
                         - (Az(x1, y, zc) - Az(x0, y, zc)) / dx;
    });
    ParallelFor(Box(IntVect(0, 0, 0), IntVect(7, 7, 8)), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real z  = k * dz;
        const Real x0 = i * dx,       x1 = (i + 1) * dx, xc = (i + Real(0.5)) * dx;
        const Real y0 = j * dy,       y1 = (j + 1) * dy, yc = (j + Real(0.5)) * dy;
        arrs[2](i, j, k) = (Ay(x1, yc, z) - Ay(x0, yc, z)) / dx
                         - (Ax(xc, y1, z) - Ax(xc, y0, z)) / dy;
    });
    Gpu::streamSynchronize();
}

TEST(SDMacInterpolate, OptionParsingAndValidation)
{
    SDWallNormalInterp norm = SDWallNormalInterp::linear;
    EXPECT_TRUE(parseWallNormalInterp("linear", norm));
    EXPECT_EQ(norm, SDWallNormalInterp::linear);
    EXPECT_TRUE(parseWallNormalInterp("lagrange_3node_noslip", norm));
    EXPECT_EQ(norm, SDWallNormalInterp::lagrange_3node_noslip);
    EXPECT_TRUE(parseWallNormalInterp("lagrange_3node_onesided", norm));
    EXPECT_EQ(norm, SDWallNormalInterp::lagrange_3node_onesided);
    EXPECT_TRUE(parseWallNormalInterp("divfree_consistent", norm));
    EXPECT_EQ(norm, SDWallNormalInterp::divfree_consistent);
    EXPECT_FALSE(parseWallNormalInterp("unknown_mode", norm));

    SDWallTangentialInterp tang = SDWallTangentialInterp::ext_dir;
    EXPECT_TRUE(parseWallTangentialInterp("ext_dir", tang));
    EXPECT_EQ(tang, SDWallTangentialInterp::ext_dir);
    EXPECT_TRUE(parseWallTangentialInterp("foextrap", tang));
    EXPECT_EQ(tang, SDWallTangentialInterp::foextrap);
    EXPECT_TRUE(parseWallTangentialInterp("reflect_odd", tang));
    EXPECT_EQ(tang, SDWallTangentialInterp::reflect_odd);
    EXPECT_TRUE(parseWallTangentialInterp("divfree_noslip", tang));
    EXPECT_EQ(tang, SDWallTangentialInterp::divfree_noslip);
    EXPECT_FALSE(parseWallTangentialInterp("bad_tang", tang));

    SDAdvectionIntegrator adv = SDAdvectionIntegrator::forward_euler;
    EXPECT_TRUE(parseAdvectionIntegrator("forward_euler", adv));
    EXPECT_EQ(adv, SDAdvectionIntegrator::forward_euler);
    EXPECT_TRUE(parseAdvectionIntegrator("euler", adv));
    EXPECT_EQ(adv, SDAdvectionIntegrator::forward_euler);
    EXPECT_TRUE(parseAdvectionIntegrator("rk2", adv));
    EXPECT_EQ(adv, SDAdvectionIntegrator::rk2);
    EXPECT_TRUE(parseAdvectionIntegrator("midpoint", adv));
    EXPECT_EQ(adv, SDAdvectionIntegrator::rk2);
    EXPECT_FALSE(parseAdvectionIntegrator("rk99", adv));

    // Default resolution: divfree_consistent defaults to divfree_noslip when omitted
    std::string err;
    tang = SDWallTangentialInterp::ext_dir;
    EXPECT_TRUE(resolveAndValidateWallInterp(
        SDWallNormalInterp::divfree_consistent, tang, false, err));
    EXPECT_EQ(tang, SDWallTangentialInterp::divfree_noslip);

    // Explicit incompatible pairings with divfree_consistent are rejected
    tang = SDWallTangentialInterp::ext_dir;
    EXPECT_FALSE(resolveAndValidateWallInterp(
        SDWallNormalInterp::divfree_consistent, tang, true, err));
    tang = SDWallTangentialInterp::reflect_odd;
    EXPECT_FALSE(resolveAndValidateWallInterp(
        SDWallNormalInterp::divfree_consistent, tang, true, err));

    // Explicit foextrap and divfree_noslip are allowed with divfree_consistent
    tang = SDWallTangentialInterp::foextrap;
    EXPECT_TRUE(resolveAndValidateWallInterp(
        SDWallNormalInterp::divfree_consistent, tang, true, err));
    tang = SDWallTangentialInterp::divfree_noslip;
    EXPECT_TRUE(resolveAndValidateWallInterp(
        SDWallNormalInterp::divfree_consistent, tang, true, err));
}

TEST(SDMacInterpolate, LinearExtDirMatchesAmrexMacInterpolate)
{
    SDMacChamberFixture f;
    sdmac_fill_linear_test(f);

    const Real coords[5] = {0.02, 0.08, 0.25, 0.73, 0.97};
    const Real tol = (sizeof(ParticleReal) == sizeof(float)) ? Real(1e-5) : Real(1e-13);

    for (Real x : coords) {
        for (Real y : coords) {
            for (Real z : coords) {
                ParticleReal v_ref[AMREX_SPACEDIM] = {0, 0, 0};
                ParticleReal v_sd[AMREX_SPACEDIM]  = {0, 0, 0};
                f.evalAmrexAt(x, y, z, v_ref);
                f.evalAt(x, y, z,
                         SDWallNormalInterp::linear,
                         SDWallTangentialInterp::ext_dir, v_sd);
                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                    EXPECT_NEAR(static_cast<Real>(v_sd[d]), static_cast<Real>(v_ref[d]), tol);
                }
            }
        }
    }
}

TEST(SDMacInterpolate, WallNormalQuadraticReproductionNearNoSlipWalls)
{
    SDMacChamberFixture f;
    const Real dx = f.geom.CellSize(0);
    const Real dz = f.geom.CellSize(2);
    const Real c = Real(2.4);
    sdmac_fill_quadratic_wall_normal(f, c);

    const Real tol = (sizeof(ParticleReal) == sizeof(float)) ? Real(1e-5) : Real(1e-13);

    for (Real eta : {Real(0.05), Real(0.25), Real(0.5), Real(0.85), Real(1.0)}) {
        const Real z = eta * dz;
        const Real w_exact = -c * z * z;
        for (auto mode : {SDWallNormalInterp::lagrange_3node_noslip,
                          SDWallNormalInterp::lagrange_3node_onesided})
        {
            ParticleReal v[AMREX_SPACEDIM] = {0, 0, 0};
            f.evalAt(0.5, 0.5, z, mode, SDWallTangentialInterp::foextrap, v);
            EXPECT_NEAR(static_cast<Real>(v[2]), w_exact, tol);
        }

        const Real x = Real(1.0) - eta * dx;
        const Real u_exact = c * (eta * dx) * (eta * dx);
        for (auto mode : {SDWallNormalInterp::lagrange_3node_noslip,
                          SDWallNormalInterp::lagrange_3node_onesided})
        {
            ParticleReal v[AMREX_SPACEDIM] = {0, 0, 0};
            f.evalAt(x, 0.5, 0.5, mode, SDWallTangentialInterp::foextrap, v);
            EXPECT_NEAR(static_cast<Real>(v[0]), u_exact, tol);
        }
    }

    ParticleReal v_lin[AMREX_SPACEDIM] = {0, 0, 0};
    f.evalAt(0.5, 0.5, Real(0.25) * dz,
             SDWallNormalInterp::linear,
             SDWallTangentialInterp::foextrap, v_lin);
    EXPECT_NEAR(static_cast<Real>(v_lin[2]), Real(-0.25) * c * dz * dz, tol);
}

TEST(SDMacInterpolate, WallTangentialProfilesInHalfCell)
{
    SDMacChamberFixture f;
    const Real dz = f.geom.CellSize(2);
    sdmac_fill_tangential_halfcell(f);

    const Real tol = (sizeof(ParticleReal) == sizeof(float)) ? Real(1e-5) : Real(1e-13);
    const Real eta = Real(0.25);
    ParticleReal v[AMREX_SPACEDIM] = {0, 0, 0};

    f.evalAt(0.5, 0.5, eta * dz,
             SDWallNormalInterp::lagrange_3node_noslip,
             SDWallTangentialInterp::foextrap, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), Real(2.0), tol);

    f.evalAt(0.5, 0.5, eta * dz,
             SDWallNormalInterp::lagrange_3node_noslip,
             SDWallTangentialInterp::reflect_odd, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), Real(2.0) * eta * Real(2.0), tol);

    f.evalAt(0.5, 0.5, Real(0.0),
             SDWallNormalInterp::lagrange_3node_noslip,
             SDWallTangentialInterp::reflect_odd, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), Real(0.0), tol);

    f.evalAt(0.5, 0.5, eta * dz,
             SDWallNormalInterp::divfree_consistent,
             SDWallTangentialInterp::divfree_noslip, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), (Real(8.0) * eta - Real(12.0) * eta * eta) * Real(2.0), tol);

    f.evalAt(0.5, 0.5, Real(0.0),
             SDWallNormalInterp::divfree_consistent,
             SDWallTangentialInterp::divfree_noslip, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), Real(0.0), tol);
}

TEST(SDMacInterpolate, DivFreeConsistentExact3DSolenoidalEverywhere)
{
    SDMacChamberFixture f;
    const Real dx = f.geom.CellSize(0);
    sdmac_fill_solenoidal_curl(f);

    if constexpr (sizeof(ParticleReal) == sizeof(float)) {
        GTEST_SKIP() << "Centered finite-difference check of exact solenoidal property requires double precision ParticleReal";
    }

    const Real pts[6] = {
        Real(0.21) * dx,
        Real(0.79) * dx,
        Real(2.33) * dx,
        Real(5.67) * dx,
        Real(1.0) - Real(0.79) * dx,
        Real(1.0) - Real(0.21) * dx
    };
    const Real h = Real(1e-7);

    for (auto tang_mode : {SDWallTangentialInterp::divfree_noslip,
                           SDWallTangentialInterp::foextrap})
    {
        Real max_div = Real(0.0);
        for (Real x : pts) {
            for (Real y : pts) {
                for (Real z : pts) {
                    ParticleReal vxp[3], vxm[3], vyp[3], vym[3], vzp[3], vzm[3];
                    f.evalAt(x + h, y, z, SDWallNormalInterp::divfree_consistent, tang_mode, vxp);
                    f.evalAt(x - h, y, z, SDWallNormalInterp::divfree_consistent, tang_mode, vxm);
                    f.evalAt(x, y + h, z, SDWallNormalInterp::divfree_consistent, tang_mode, vyp);
                    f.evalAt(x, y - h, z, SDWallNormalInterp::divfree_consistent, tang_mode, vym);
                    f.evalAt(x, y, z + h, SDWallNormalInterp::divfree_consistent, tang_mode, vzp);
                    f.evalAt(x, y, z - h, SDWallNormalInterp::divfree_consistent, tang_mode, vzm);

                    const Real dudx = static_cast<Real>(vxp[0] - vxm[0]) / (Real(2.0) * h);
                    const Real dvdy = static_cast<Real>(vyp[1] - vym[1]) / (Real(2.0) * h);
                    const Real dwdz = static_cast<Real>(vzp[2] - vzm[2]) / (Real(2.0) * h);
                    max_div = amrex::max(max_div, std::abs(dudx + dvdy + dwdz));
                }
            }
        }
        EXPECT_LT(max_div, Real(1e-7));
    }
}
