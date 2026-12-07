#include <cmath>
#include <vector>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <gtest/gtest.h>

#include "ERF_IBFaceSet.H"
#include "ERF_IBSEBParams.H"

namespace {

template <class T>
std::vector<T> host (const amrex::Gpu::DeviceVector<T>& device)
{
    std::vector<T> result(device.size());
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, device.begin(), device.end(), result.begin());
    amrex::Gpu::streamSynchronize();
    return result;
}

} // namespace

// A one-cell building on terrain z(x,y,k) = 0.2 x + 10 k. The roof follows
// the terrain plane: its center, area, normal, wall distance and ground height
// must all come from the physical nodal heights, not geometry.prob_lo and dz.
TEST(IBSEBTerrainGeometry, RoofUsesPhysicalNodalHeights)
{
    using namespace amrex;

    const Box domain(IntVect(0, 0, 0), IntVect(3, 2, 2));
    const RealBox real_box({0.0, 0.0, 0.0}, {40.0, 30.0, 30.0});
    const Geometry geom(domain, real_box, 0, {0, 0, 0});
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);

    MultiFab blanking(ba, dm, 1, 1);
    blanking.setVal(0.0);
    for (MFIter mfi(blanking); mfi.isValid(); ++mfi) {
        auto b = blanking.array(mfi);
        ParallelFor(Box(IntVect(1, 1, 0), IntVect(1, 1, 0)),
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { b(i, j, k) = 1.0; });
    }
    blanking.FillBoundary(geom.periodicity());

    const BoxArray nba = amrex::convert(ba, IntVect(1, 1, 1));
    MultiFab z_phys_nd(nba, dm, 1, 0);
    for (MFIter mfi(z_phys_nd); mfi.isValid(); ++mfi) {
        const Box box = mfi.validbox();
        auto z = z_phys_nd.array(mfi);
        ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            z(i, j, k) = Real(0.2) * Real(10 * i) + Real(10 * k);
        });
    }

    IBSEBParams params;
    IBFaceSet faces(params, 0);
    faces.build(blanking, geom, &z_phys_nd);

    const auto dir = host(faces.d_dir);
    const auto side = host(faces.d_side);
    const auto area = host(faces.d_area);
    const auto xf = host(faces.d_xf);
    const auto yf = host(faces.d_yf);
    const auto zf = host(faces.d_zf);
    const auto delta = host(faces.d_delta);
    const auto ground = host(faces.d_z_ground);
    const auto nx = host(faces.d_nx);
    const auto ny = host(faces.d_ny);
    const auto nz = host(faces.d_nz);

    ASSERT_EQ(dir.size(), 5U); // four walls and the roof; the bottom is the domain boundary
    int roof = -1;
    for (int n = 0; n < static_cast<int>(dir.size()); ++n) {
        if (dir[n] == 2 && side[n] == -1) { roof = n; }
    }
    ASSERT_GE(roof, 0);

    const Real norm = std::sqrt(Real(1.0) + Real(0.2) * Real(0.2));
    const Real tol = sizeof(Real) == 8 ? Real(1.e-12) : Real(1.e-5);
    EXPECT_NEAR(xf[roof], Real(15.0), tol);
    EXPECT_NEAR(yf[roof], Real(15.0), tol);
    EXPECT_NEAR(zf[roof], Real(13.0), tol);
    EXPECT_NEAR(area[roof], Real(100.0) * norm, tol * Real(100.0));
    EXPECT_NEAR(nx[roof], Real(-0.2) / norm, tol);
    EXPECT_NEAR(ny[roof], Real(0.0), tol);
    EXPECT_NEAR(nz[roof], Real(1.0) / norm, tol);
    EXPECT_NEAR(delta[roof], Real(5.0) / norm, tol);
    EXPECT_NEAR(ground[roof], Real(3.0), tol);
}

// Regridding may change box ownership and face order. Prognostic state is
// matched by the face key, not by its old vector index.
TEST(IBSEBRegridState, SurvivesAChangedBoxDecomposition)
{
    using namespace amrex;

    const Box domain(IntVect(0, 0, 0), IntVect(5, 5, 2));
    const RealBox real_box({0.0, 0.0, 0.0}, {60.0, 60.0, 30.0});
    const Geometry geom(domain, real_box, 0, {1, 1, 0});

    auto make_blanking = [&] (BoxArray ba) {
        const DistributionMapping dm(ba);
        MultiFab result(ba, dm, 1, 1);
        result.setVal(0.0);
        const Box solid(IntVect(2, 2, 0), IntVect(3, 3, 1));
        for (MFIter mfi(result); mfi.isValid(); ++mfi) {
            const Box overlap = mfi.validbox() & solid;
            if (overlap.isEmpty()) { continue; }
            auto b = result.array(mfi);
            ParallelFor(overlap, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                b(i, j, k) = 1.0;
            });
        }
        result.FillBoundary(geom.periodicity());
        return result;
    };

    IBSEBParams params;
    params.n_slab_layers = 3;
    MultiFab old_blanking = make_blanking(BoxArray(domain));
    IBFaceSet old_faces(params, 0);
    old_faces.build(old_blanking, geom);

    const auto oi = host(old_faces.d_i);
    const auto oj = host(old_faces.d_j);
    const auto ok = host(old_faces.d_k);
    const auto od = host(old_faces.d_dir);
    const auto os = host(old_faces.d_side);
    std::vector<Real> temperature(oi.size()), sensible(oi.size());
    std::vector<Real> slab(oi.size() * params.n_slab_layers);
    for (int n = 0; n < static_cast<int>(oi.size()); ++n) {
        const Real key_value = Real(1000 * oi[n] + 100 * oj[n] + 10 * ok[n] + 2 * od[n] + (os[n] > 0));
        temperature[n] = Real(250.0) + key_value;
        sensible[n] = Real(-50.0) + key_value;
        for (int l = 0; l < params.n_slab_layers; ++l) {
            slab[static_cast<size_t>(n) * params.n_slab_layers + l] = Real(200.0 + l) + key_value;
        }
    }
    Gpu::copy(Gpu::hostToDevice, temperature.begin(), temperature.end(), old_faces.d_T_skin.begin());
    Gpu::copy(Gpu::hostToDevice, sensible.begin(), sensible.end(), old_faces.d_H.begin());
    Gpu::copy(Gpu::hostToDevice, slab.begin(), slab.end(), old_faces.d_T_slab.begin());
    Gpu::streamSynchronize();
    const IBFaceSet::RegridState state = old_faces.capture_regrid_state();

    BoxArray split(domain);
    split.maxSize(IntVect(3, 2, 3));
    MultiFab new_blanking = make_blanking(split);
    IBFaceSet new_faces(params, 0);
    new_faces.build(new_blanking, geom);
    new_faces.restore_regrid_state(state);

    const auto ni = host(new_faces.d_i);
    const auto nj = host(new_faces.d_j);
    const auto nk = host(new_faces.d_k);
    const auto nd = host(new_faces.d_dir);
    const auto ns = host(new_faces.d_side);
    const auto nt = host(new_faces.d_T_skin);
    const auto nh = host(new_faces.d_H);
    const auto nslab = host(new_faces.d_T_slab);
    ASSERT_EQ(nt.size(), temperature.size());
    for (int n = 0; n < static_cast<int>(ni.size()); ++n) {
        const Real key_value = Real(1000 * ni[n] + 100 * nj[n] + 10 * nk[n] + 2 * nd[n] + (ns[n] > 0));
        EXPECT_EQ(nt[n], Real(250.0) + key_value);
        EXPECT_EQ(nh[n], Real(-50.0) + key_value);
        for (int l = 0; l < params.n_slab_layers; ++l) {
            EXPECT_EQ(nslab[static_cast<size_t>(n) * params.n_slab_layers + l], Real(200.0 + l) + key_value);
        }
    }
}
