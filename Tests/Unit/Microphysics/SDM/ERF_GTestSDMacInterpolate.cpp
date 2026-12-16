#include <cmath>
#include <string>

#include <gtest/gtest.h>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParGDB.H>
#include <AMReX_ParmParse.H>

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

void sdmac_fill_moving_noslip_walls (SDMacChamberFixture& f, Real u_wall_lo, Real u_int_lo,
                                     Real u_int_hi, Real u_wall_hi)
{
    auto arrs = f.arrays();
    const int k_lo = f.dom.smallEnd(2);
    const int k_hi = f.dom.bigEnd(2);
    ParallelFor(f.umac[0].fabbox(0), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        if (k < k_lo) {
            arrs[0](i, j, k) = u_wall_lo;
        } else if (k == k_lo) {
            arrs[0](i, j, k) = u_int_lo;
        } else if (k == k_hi) {
            arrs[0](i, j, k) = u_int_hi;
        } else if (k > k_hi) {
            arrs[0](i, j, k) = u_wall_hi;
        } else {
            arrs[0](i, j, k) = Real(0.5) * (u_int_lo + u_int_hi);
        }
    });
    Gpu::streamSynchronize();
}

void sdmac_fill_surface_layer_hoextrap (SDMacChamberFixture& f, Real u0, Real u1, Real c_norm)
{
    auto arrs = f.arrays();
    const Real dz = f.geom.CellSize(2);
    ParallelFor(f.umac[0].fabbox(0), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        if (k < 0) {
            arrs[0](i, j, k) = Real(2.0) * u0 - u1; // hoextrap ghost cell: reverses sign when u1 > 3*u0
        } else if (k == 0) {
            arrs[0](i, j, k) = u0;
        } else {
            arrs[0](i, j, k) = u1;
        }
    });
    ParallelFor(f.umac[2].fabbox(0), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real z = k * dz;
        arrs[2](i, j, k) = -c_norm * z * z;
    });
    Gpu::streamSynchronize();
}

void sdmac_run_moving_noslip_wall_checks ()
{
    SDMacChamberFixture f;
    const Real dz = f.geom.CellSize(2);
    const Real u_wall_lo = Real(-1.5);
    const Real u_int_lo  = Real(2.5);
    const Real u_int_hi  = Real(0.8);
    const Real u_wall_hi = Real(3.2);
    sdmac_fill_moving_noslip_walls(f, u_wall_lo, u_int_lo, u_int_hi, u_wall_hi);

    const Real tol = (sizeof(ParticleReal) == sizeof(float)) ? Real(1e-5) : Real(1e-13);

    // Low moving wall (eta in [0, 1/2])
    for (Real eta : {Real(0.0), Real(0.25), Real(0.5)}) {
        ParticleReal v[AMREX_SPACEDIM] = {0, 0, 0};
        f.evalAt(0.5, 0.5, eta * dz,
                 SDWallNormalInterp::lagrange_3node_noslip,
                 SDWallTangentialInterp::reflect_odd, v);
        const Real expected_lin = (Real(1.0) - Real(2.0) * eta) * u_wall_lo + (Real(2.0) * eta) * u_int_lo;
        EXPECT_NEAR(static_cast<Real>(v[0]), expected_lin, tol);

        f.evalAt(0.5, 0.5, eta * dz,
                 SDWallNormalInterp::divfree_consistent,
                 SDWallTangentialInterp::divfree_noslip, v);
        const Real phi = eta * (Real(8.0) - Real(12.0) * eta);
        const Real expected_quad = (Real(1.0) - phi) * u_wall_lo + phi * u_int_lo;
        EXPECT_NEAR(static_cast<Real>(v[0]), expected_quad, tol);
    }

    // High moving wall (eta in [0, 1/2] measured from z = 1)
    for (Real eta : {Real(0.0), Real(0.25), Real(0.5)}) {
        ParticleReal v[AMREX_SPACEDIM] = {0, 0, 0};
        f.evalAt(0.5, 0.5, Real(1.0) - eta * dz,
                 SDWallNormalInterp::lagrange_3node_noslip,
                 SDWallTangentialInterp::reflect_odd, v);
        const Real expected_lin = (Real(1.0) - Real(2.0) * eta) * u_wall_hi + (Real(2.0) * eta) * u_int_hi;
        EXPECT_NEAR(static_cast<Real>(v[0]), expected_lin, tol);

        f.evalAt(0.5, 0.5, Real(1.0) - eta * dz,
                 SDWallNormalInterp::divfree_consistent,
                 SDWallTangentialInterp::divfree_noslip, v);
        const Real phi = eta * (Real(8.0) - Real(12.0) * eta);
        const Real expected_quad = (Real(1.0) - phi) * u_wall_hi + phi * u_int_hi;
        EXPECT_NEAR(static_cast<Real>(v[0]), expected_quad, tol);
    }

    // Moving wall with uniform tangential velocity preserves 3D divergence-free property
    sdmac_fill_solenoidal_curl(f);
    auto arrs = f.arrays();
    ParallelFor(Box(IntVect(0, -1, -1), IntVect(8, 8, -1)), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        arrs[0](i, j, k) = u_wall_lo;
    });
    Gpu::streamSynchronize();

    if constexpr (sizeof(ParticleReal) == sizeof(double)) {
        const Real h = Real(1e-7);
        const Real x = Real(0.37), y = Real(0.61), z = Real(0.21) * dz;
        ParticleReal vxp[3], vxm[3], vyp[3], vym[3], vzp[3], vzm[3];
        f.evalAt(x + h, y, z, SDWallNormalInterp::divfree_consistent, SDWallTangentialInterp::divfree_noslip, vxp);
        f.evalAt(x - h, y, z, SDWallNormalInterp::divfree_consistent, SDWallTangentialInterp::divfree_noslip, vxm);
        f.evalAt(x, y + h, z, SDWallNormalInterp::divfree_consistent, SDWallTangentialInterp::divfree_noslip, vyp);
        f.evalAt(x, y - h, z, SDWallNormalInterp::divfree_consistent, SDWallTangentialInterp::divfree_noslip, vym);
        f.evalAt(x, y, z + h, SDWallNormalInterp::divfree_consistent, SDWallTangentialInterp::divfree_noslip, vzp);
        f.evalAt(x, y, z - h, SDWallNormalInterp::divfree_consistent, SDWallTangentialInterp::divfree_noslip, vzm);
        const Real div = static_cast<Real>(vxp[0] - vxm[0] + vyp[1] - vym[1] + vzp[2] - vzm[2]) / (Real(2.0) * h);
        EXPECT_LT(std::abs(div), Real(1e-7));
    }
}

TEST(SDMacInterpolate, MovingNoSlipWallUsesGhostWallVelocity)
{
    sdmac_run_moving_noslip_wall_checks();
}

TEST(SDMacInterpolate, SurfaceLayerIgnoresHoextrapSignReversal)
{
    SDMacChamberFixture f;
    f.bcs[Orientation(Direction::z, Orientation::low)] = ERF_BC::surface_layer;
    const Real dz = f.geom.CellSize(2);
    // u1 = 4.0 > 3 * u0 = 3.0 => standard hoextrap linear interpolation gives
    // 1.5*u0 - 0.5*u1 = -0.5 < 0 near z = 0!
    const Real u0 = Real(1.0);
    const Real u1 = Real(4.0);
    const Real c_norm = Real(1.8);
    sdmac_fill_surface_layer_hoextrap(f, u0, u1, c_norm);

    const Real tol = (sizeof(ParticleReal) == sizeof(float)) ? Real(1e-5) : Real(1e-13);
    ParticleReal v[AMREX_SPACEDIM] = {0, 0, 0};

    // Baseline linear+ext_dir exhibits the hoextrap sign reversal at z -> 0
    f.evalAt(0.5, 0.5, Real(0.0),
             SDWallNormalInterp::linear,
             SDWallTangentialInterp::ext_dir, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), Real(1.5) * u0 - Real(0.5) * u1, tol);
    EXPECT_LT(static_cast<Real>(v[0]), Real(0.0));

    // Near-wall tangential modes ignore the hoextrap ghost cell on surface_layer (stationary surface u_w = 0)
    const Real eta = Real(0.25);
    f.evalAt(0.5, 0.5, eta * dz,
             SDWallNormalInterp::lagrange_3node_noslip,
             SDWallTangentialInterp::foextrap, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), u0, tol);
    EXPECT_NEAR(static_cast<Real>(v[2]), -c_norm * (eta * dz) * (eta * dz), tol);

    f.evalAt(0.5, 0.5, eta * dz,
             SDWallNormalInterp::lagrange_3node_noslip,
             SDWallTangentialInterp::reflect_odd, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), Real(2.0) * eta * u0, tol);

    f.evalAt(0.5, 0.5, eta * dz,
             SDWallNormalInterp::divfree_consistent,
             SDWallTangentialInterp::divfree_noslip, v);
    EXPECT_NEAR(static_cast<Real>(v[0]), eta * (Real(8.0) - Real(12.0) * eta) * u0, tol);
}

void sdmac_run_clamp_probe_checks ()
{
    SDMacChamberFixture f;
    // Also test periodic x alongside non-periodic y, z
    f.is_per[0] = true;
    sdmac_fill_linear_test(f);

    const auto carrs = f.constArrays();
    const Real dx = f.geom.CellSize(0);
    const Real eps = Real(1.0e-6) * dx;

    // 1. Out-of-domain negative & >1 coordinates on non-periodic y, z and out-of-FAB-ghost on periodic x
    auto p_lo = SDMacChamberFixture::makeParticleAt(Real(-5.0), Real(-0.3), Real(-0.2));
    auto p_hi = SDMacChamberFixture::makeParticleAt(Real(5.0),  Real(1.4),  Real(1.7));

    Gpu::DeviceVector<SuperDropletPC::ParticleType> d_p(2);
    SuperDropletPC::ParticleType h_p[2] = {p_lo, p_hi};
    Gpu::copy(Gpu::hostToDevice, h_p, h_p + 2, d_p.begin());

    auto* p_ptr = d_p.data();
    const auto l_plo = f.plo;
    const auto l_dxi = f.dxi;
    const auto l_dom = f.dom;
    const auto l_per = f.is_per;
    const auto l_bcs = f.bcs;
    Gpu::DeviceVector<ParticleReal> d_vel(6, ParticleReal(0));
    auto* v_ptr = d_vel.data();

    ParallelFor(2, [=] AMREX_GPU_DEVICE (int idx) noexcept {
        clampProbePositionForVel(p_ptr[idx], l_plo, l_dxi, l_dom, l_per, carrs);
        sd_mac_interpolate(p_ptr[idx], l_plo, l_dxi, carrs, v_ptr + 3 * idx,
                           l_dom, l_per, l_bcs,
                           SDWallNormalInterp::divfree_consistent,
                           SDWallTangentialInterp::divfree_noslip);
    });
    Gpu::copy(Gpu::deviceToHost, d_p.begin(), d_p.end(), h_p);
    ParticleReal h_vel[6] = {};
    Gpu::copy(Gpu::deviceToHost, d_vel.begin(), d_vel.end(), h_vel);

    const Real pos_tol = (sizeof(ParticleReal) == sizeof(float)) ? Real(1e-6) : Real(1e-12);

    // Non-periodic y, z must be clamped into [0 + eps, 1 - eps]
    EXPECT_NEAR(static_cast<Real>(h_p[0].pos(1)), eps, pos_tol);
    EXPECT_NEAR(static_cast<Real>(h_p[0].pos(2)), eps, pos_tol);
    EXPECT_NEAR(static_cast<Real>(h_p[1].pos(1)), Real(1.0) - eps, pos_tol);
    EXPECT_NEAR(static_cast<Real>(h_p[1].pos(2)), Real(1.0) - eps, pos_tol);

    // Periodic x allows ghost excursion up to safe FAB stencil bounds [-0.5*dx + eps, 1.0 + 0.5*dx - eps]
    EXPECT_NEAR(static_cast<Real>(h_p[0].pos(0)), Real(-0.5) * dx + eps, pos_tol);
    EXPECT_NEAR(static_cast<Real>(h_p[1].pos(0)), Real(1.0) + Real(0.5) * dx - eps, pos_tol);

    for (int m = 0; m < 6; ++m) {
        EXPECT_TRUE(std::isfinite(static_cast<double>(h_vel[m])));
    }
}

TEST(SDMacInterpolate, ClampProbePositionForVelBoundsAndSafeInterpolation)
{
    sdmac_run_clamp_probe_checks();
}

struct SDAdvectSingleParticleResult {
    Real x = 0.0;
    Real y = 0.0;
    Real z = 0.0;
    Real vx = 0.0;
    Real vy = 0.0;
    Real vz = 0.0;
    int active = 0;
    Long num_deactivated = 0;
};

SDAdvectSingleParticleResult run_single_particle_advect (
    const std::string& tag,
    const std::string& integrator_name,
    const std::string& norm_name,
    const std::string& tang_name,
    Real x0, Real y0, Real z0,
    double dt, int nsteps,
    int flow_pattern)
{
    const Box domain(IntVect(0, 0, 0), IntVect(7, 7, 7));
    const RealBox rb({0.0, 0.0, 0.0}, {1.0, 1.0, 1.0});
    Vector<Geometry> geom{Geometry(domain, rb, CoordSys::cartesian, {0, 0, 0})};
    Vector<BoxArray> ba{BoxArray(domain)};
    Vector<DistributionMapping> dm{DistributionMapping(ba[0])};
    ParGDB gdb(geom, dm, ba, Vector<IntVect>{});

    const std::string name = "sd_adv_unit_" + tag;
    ParmParse pp(name);
    pp.add("num_initializations", 0);
    pp.add("num_injections", 0);
    pp.add("advect_with_flow", true);
    pp.add("advect_with_gravity", false);
    pp.add("save_inactive", true);
    pp.add("write_inactive_plt", true);
    pp.add("wall_normal_interp", norm_name);
    pp.add("wall_tangential_interp", tang_name);
    pp.add("advection_integrator", integrator_name);

    BoxArray nba = ba[0];
    nba.surroundingNodes();
    Vector<std::unique_ptr<MultiFab>> z_phys_nd(1);
    z_phys_nd[0] = std::make_unique<MultiFab>(nba, dm[0], 1, 2);
    const Real dz = geom[0].CellSize(2);
    for (MFIter mfi(*z_phys_nd[0]); mfi.isValid(); ++mfi) {
        const auto zh = z_phys_nd[0]->array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            zh(i, j, k) = static_cast<Real>(k) * dz;
        });
    }

    SuperDropletPC pc(&gdb, {Species::Name::H2O}, {Species::Name::NaCl}, dt, name);
    pc.InitRandom(1, 42, {});
    for (SuperDropletPC::ParIterType pti(pc, 0); pti.isValid(); ++pti) {
        const auto data = pti.GetParticleTile().getParticleTileData();
        ParallelFor(pti.numParticles(), [=] AMREX_GPU_DEVICE (int i) noexcept {
            data.m_aos[i].pos(0) = static_cast<ParticleReal>(x0);
            data.m_aos[i].pos(1) = static_cast<ParticleReal>(y0);
            data.m_aos[i].pos(2) = static_cast<ParticleReal>(z0);
            for (int c = 0; c < data.m_num_runtime_real; ++c) {
                data.m_runtime_rdata[c][i] = ParticleReal(0.0);
            }
            data.m_rdata[SDPCDefn::SuperDropletsRealIdx::vx][i] = ParticleReal(0.0);
            data.m_rdata[SDPCDefn::SuperDropletsRealIdx::vy][i] = ParticleReal(0.0);
            data.m_rdata[SDPCDefn::SuperDropletsRealIdx::vz][i] = ParticleReal(0.0);
            data.m_rdata[SDPCDefn::SuperDropletsRealIdx::mass][i] = ParticleReal(1.0e-19);
            data.m_runtime_rdata[SDPCDefn::SuperDropletsRealIdxSoA_RT::multiplicity][i] = ParticleReal(1.0);
            data.m_runtime_rdata[SDPCDefn::SuperDropletsRealIdxSoA_RT::radius][i] = ParticleReal(1.0e-7);
            data.m_runtime_idata[SDPCDefn::SuperDropletsIntIdxSoA_RT::active][i] = 1;
        });
    }
    pc.Redistribute();

    Array<MultiFab, AMREX_SPACEDIM> umac;
    const Real dx = geom[0].CellSize(0);
    const Real dy = geom[0].CellSize(1);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        BoxArray fba = ba[0];
        fba.surroundingNodes(d);
        umac[d].define(fba, dm[0], 1, 1);
        umac[d].setVal(0.0);
    }

    for (MFIter mfi(umac[0]); mfi.isValid(); ++mfi) {
        const auto u = umac[0].array(mfi);
        const auto v = umac[1].array(mfi);
        const auto w = umac[2].array(mfi);
        if (flow_pattern == 0) {
            // Solid-body rotation around (0.5, 0.5): u = -(y - 0.5), v = +(x - 0.5), w = 0.
            // Linear in space => linear+ext_dir MAC interpolation is exact everywhere!
            ParallelFor(umac[0].fabbox(mfi.index()), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const Real yc = (static_cast<Real>(j) + Real(0.5)) * dy;
                u(i, j, k) = -(yc - Real(0.5));
            });
            ParallelFor(umac[1].fabbox(mfi.index()), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const Real xc = (static_cast<Real>(i) + Real(0.5)) * dx;
                v(i, j, k) = (xc - Real(0.5));
            });
        } else {
            // Strong downward flow w = -2.0 driving particle across z = 0 within a single step
            ParallelFor(umac[2].fabbox(mfi.index()), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                w(i, j, k) = Real(-2.0);
            });
        }
    }
    Gpu::streamSynchronize();

    MultiFab rho(ba[0], dm[0], 1, 1);
    MultiFab pres(ba[0], dm[0], 1, 1);
    MultiFab temp(ba[0], dm[0], 1, 1);
    rho.setVal(1.2);
    pres.setVal(100000.0);
    temp.setVal(293.15);

    GpuArray<ERF_BC, AMREX_SPACEDIM * 2> bcs{{
        ERF_BC::no_slip_wall, ERF_BC::no_slip_wall,
        ERF_BC::no_slip_wall, ERF_BC::no_slip_wall,
        ERF_BC::no_slip_wall, ERF_BC::no_slip_wall
    }};

    for (int step = 0; step < nsteps; ++step) {
        pc.AdvectParticles(0, step * dt, dt, umac.data(), rho, pres, temp, z_phys_nd, bcs, false);
    }

    SDAdvectSingleParticleResult res;
    res.num_deactivated = pc.NumSDDeactivated();

    for (SuperDropletPC::ParIterType pti(pc, 0); pti.isValid(); ++pti) {
        const int np = pti.numParticles();
        if (np == 0) { continue; }
        const auto* p_aos = pti.GetArrayOfStructs().dataPtr();
        const auto& soa = pti.GetStructOfArrays();
        const int idx_active = static_cast<int>(SDPCDefn::SuperDropletsIntIdx::ncomps)
                             + static_cast<int>(SDPCDefn::SuperDropletsIntIdxSoA_RT::active);
        const auto* vx_d  = soa.GetRealData(SDPCDefn::SuperDropletsRealIdx::vx).data();
        const auto* vy_d  = soa.GetRealData(SDPCDefn::SuperDropletsRealIdx::vy).data();
        const auto* vz_d  = soa.GetRealData(SDPCDefn::SuperDropletsRealIdx::vz).data();
        const auto* act_d = soa.GetIntData(idx_active).data();

        Gpu::DeviceVector<Real> d_vals(6, Real(0));
        Gpu::DeviceVector<int> d_act(1, 0);
        auto* p_vals = d_vals.data();
        auto* p_act = d_act.data();
        ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept {
            p_vals[0] = static_cast<Real>(p_aos[0].pos(0));
            p_vals[1] = static_cast<Real>(p_aos[0].pos(1));
            p_vals[2] = static_cast<Real>(p_aos[0].pos(2));
            p_vals[3] = static_cast<Real>(vx_d[0]);
            p_vals[4] = static_cast<Real>(vy_d[0]);
            p_vals[5] = static_cast<Real>(vz_d[0]);
            p_act[0]  = act_d[0];
        });
        Real h_vals[6] = {};
        int h_act = 0;
        Gpu::copy(Gpu::deviceToHost, d_vals.begin(), d_vals.end(), h_vals);
        Gpu::copy(Gpu::deviceToHost, d_act.begin(), d_act.end(), &h_act);
        res.x = h_vals[0];
        res.y = h_vals[1];
        res.z = h_vals[2];
        res.vx = h_vals[3];
        res.vy = h_vals[4];
        res.vz = h_vals[5];
        res.active = h_act;
    }
    return res;
}

TEST(SDMacInterpolate, AdvectParticlesRK2FrozenFieldAccuracyStoredVelocityAndWallCrossing)
{
    if constexpr (sizeof(ParticleReal) == sizeof(float)) {
        GTEST_SKIP() << "RK2 convergence order check requires double precision ParticleReal";
    }

    // 1. Solid-body rotation around (0.5, 0.5) over T = 0.5:
    //    exact solution rotates initial offset (r0, 0) = (0.2, 0.0) by angle T = 0.5 rad.
    const Real x0 = Real(0.7), y0 = Real(0.5), z0 = Real(0.5);
    const double T_end = 0.5;
    const Real x_exact = Real(0.5) + Real(0.2) * std::cos(Real(T_end));
    const Real y_exact = Real(0.5) + Real(0.2) * std::sin(Real(T_end));

    const auto euler_coarse = run_single_particle_advect(
        "euler_dt4", "forward_euler", "linear", "ext_dir", x0, y0, z0, 0.125, 4, 0);
    const auto rk2_coarse = run_single_particle_advect(
        "rk2_dt4", "rk2", "linear", "ext_dir", x0, y0, z0, 0.125, 4, 0);
    const auto rk2_fine = run_single_particle_advect(
        "rk2_dt8", "rk2", "linear", "ext_dir", x0, y0, z0, 0.0625, 8, 0);

    const Real err_euler_coarse = std::hypot(euler_coarse.x - x_exact, euler_coarse.y - y_exact);
    const Real err_rk2_coarse   = std::hypot(rk2_coarse.x - x_exact,   rk2_coarse.y - y_exact);
    const Real err_rk2_fine     = std::hypot(rk2_fine.x - x_exact,     rk2_fine.y - y_exact);

    // RK2 is much more accurate than Forward Euler and exhibits ~4x error reduction when halving dt
    EXPECT_LT(err_rk2_coarse, Real(0.15) * err_euler_coarse);
    const Real ratio = err_rk2_coarse / err_rk2_fine;
    EXPECT_GT(ratio, Real(3.7));
    EXPECT_LT(ratio, Real(4.3));

    // Stored particle velocity v_ptr after RK2 is the fluid velocity sampled at the particle's
    // starting position (-(y0 - 0.5), +(x0 - 0.5), 0), as with forward_euler, NOT the midpoint velocity.
    const auto rk2_one = run_single_particle_advect(
        "rk2_vptr", "rk2", "linear", "ext_dir", x0, y0, z0, 0.25, 1, 0);
    const Real vx_local = -(static_cast<Real>(y0) - Real(0.5));
    const Real vy_local =  (static_cast<Real>(x0) - Real(0.5));
    // Midpoint position was (0.7, 0.5 + 0.125 * 0.2) = (0.7, 0.525) => vx_mid = -0.025 != vx_local
    EXPECT_GT(std::abs(vx_local - Real(-0.025)), Real(1.0e-3));
    EXPECT_NEAR(rk2_one.vx, vx_local, Real(1.0e-13));
    EXPECT_NEAR(rk2_one.vy, vy_local, Real(1.0e-13));
    EXPECT_NEAR(rk2_one.vz, Real(0.0), Real(1.0e-13));

    // 2. Boundary crossing with RK2: probe is safely clamped to z > 0 at mid-step (no OOB read),
    //    while unclamped final update crosses z = 0 and applyBoundaryTreatment deactivates the droplet
    //    and zeroes its stored velocity.
    const auto rk2_cross = run_single_particle_advect(
        "rk2_wall_cross", "rk2", "divfree_consistent", "divfree_noslip",
        Real(0.5), Real(0.5), Real(0.04), 0.1, 1, 1);
    EXPECT_EQ(rk2_cross.num_deactivated, Long(1));
    EXPECT_EQ(rk2_cross.active, 0);
    EXPECT_EQ(rk2_cross.vx, Real(0.0));
    EXPECT_EQ(rk2_cross.vy, Real(0.0));
    EXPECT_EQ(rk2_cross.vz, Real(0.0));
}
