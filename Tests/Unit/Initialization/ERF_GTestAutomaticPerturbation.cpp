#include "ERF_DataStruct.H"
#include "ERF_PBLHeight.H"
#include "ERF_PerturbationWind.H"

#include <AMReX_Gpu.H>
#include <AMReX_ParmParse.H>
#include <gtest/gtest.h>
#include <algorithm>

using namespace amrex;

namespace {

void fill_test_heights (MultiFab& cc, MultiFab& nd)
{
    for (MFIter mfi(cc); mfi.isValid(); ++mfi) {
        const auto a = cc.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            a(i,j,k) = Real(1000) + k + myhalf;
        });
    }
    for (MFIter mfi(nd); mfi.isValid(); ++mfi) {
        const auto a = nd.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            a(i,j,k) = Real(1000) + k;
        });
    }
}

// Check both the stored mask and its application: a shared corner must receive
// exactly one increment. Copy to pinned memory for the same checks on CPU/GPU.
void check_region (TurbulentPerturbation& pert, bool w_faces, bool reversed, Real height)
{
    auto& field = pert.pb_cell[1];
    MultiFab applied(field.boxArray(), field.DistributionMap(), 1, 0);
    applied.setVal(zero);
    for (MFIter mfi(applied); mfi.isValid(); ++mfi) {
        pert.apply_tpi(1, mfi.validbox(), w_faces ? -1 : 0, applied.ixType(),
                       applied.array(mfi), field.const_array(mfi));
    }
    MultiFab host(field.boxArray(), field.DistributionMap(), 2, 0,
                  MFInfo().SetArena(The_Pinned_Arena()));
    MultiFab::Copy(host, field, 0, 0, 1, 0);
    MultiFab::Copy(host, applied, 0, 1, 1, 0);
    Gpu::streamSynchronize();
    int nonzero = 0;
    for (MFIter mfi(host); mfi.isValid(); ++mfi) {
        const auto a = host.const_array(mfi);
        const auto lo = lbound(mfi.validbox());
        const auto hi = ubound(mfi.validbox());
        for (int k = lo.z; k <= hi.z; ++k) {
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    const Real z = Real(k) + (w_faces ? zero : myhalf);
                    const bool edge = reversed ? (i >= 9 || j >= 9) : (i < 3 || j < 3);
                    const bool active = edge && z > zero && z <= height;
                    if (!active) { EXPECT_EQ(a(i,j,k,0), zero) << i << ',' << j << ',' << k; }
                    EXPECT_EQ(a(i,j,k,0), a(i,j,k,1)) << "Perturbation applied more than once";
                    if (a(i,j,k,0) != zero) { ++nonzero; }
                }
            }
        }
    }
    ParallelDescriptor::ReduceIntSum(nonzero);
    EXPECT_GT(nonzero, 0);
}

void fill_pbl_column (MultiFab& state, MultiFab& zcc, Real elevation)
{
    state.setVal(zero);
    for (MFIter mfi(state); mfi.isValid(); ++mfi) {
        const auto s = state.array(mfi);
        const auto z = zcc.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            s(i,j,k,Rho_comp) = one;
            s(i,j,k,RhoTheta_comp) = (k < 4) ? Real(300) : Real(302);
            z(i,j,k) = elevation + k + myhalf;
        });
    }
}

void fill_sampling_profile (MultiFab& u, MultiFab& v, MultiFab& zcc, MultiFab& znd,
                            int klo, bool terrain)
{
    for (MFIter mfi(zcc); mfi.isValid(); ++mfi) {
        const auto a = zcc.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const Real n = k-klo;
            const Real z = terrain ? myhalf*(n*n+(n+1)*(n+1)) : two*(n+myhalf);
            a(i,j,k) = Real(1000) + myhalf*(i+myhalf) + fourth*(j+myhalf) + z;
        });
    }
    for (MFIter mfi(znd); mfi.isValid(); ++mfi) {
        const auto a = znd.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const Real n = k-klo;
            a(i,j,k) = Real(1000) + myhalf*i + fourth*j + (terrain ? n*n : two*n);
        });
    }
    for (int component = 0; component < 2; ++component) {
        auto& velocity = component == 0 ? u : v;
        for (MFIter mfi(velocity); mfi.isValid(); ++mfi) {
            const auto a = velocity.array(mfi);
            ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                const Real n = k-klo;
                const Real z = terrain ? myhalf*(n*n+(n+1)*(n+1)) : two*(n+myhalf);
                a(i,j,k) = component == 0 ? two + Real(0.1)*z + Real(0.01)*(i-myhalf)
                                         : -one + Real(0.05)*z + Real(0.02)*(j-myhalf);
            });
        }
    }
}

TEST(AutomaticPerturbationWind, SamplesAGLAcrossStackedBoxesAndRejectsShallowCoverage)
{
    const Box domain(IntVect(-4,2,3), IntVect(7,13,14));
    const RealBox physical({0.,0.,1000.}, {12.,12.,1024.});
    const int periodic[3] = {0,0,0};
    const Geometry geom(domain, &physical, 0, periodic);
    Box edge = domain;
    edge.setRange(0, domain.smallEnd(0));
    for (const bool terrain : {false, true}) {
        for (const bool split : {false, true}) {
            for (const bool shallow : {false, true}) {
                Box covered = domain;
                if (shallow) { covered.setBig(2, domain.smallEnd(2)+3); }
                BoxArray ba(covered);
                if (split) { ba.maxSize(6); }
                const DistributionMapping dm(ba);
                MultiFab state(ba, dm, 1, 0);
                MultiFab u(convert(ba, IntVect(1,0,0)), dm, 1, 0);
                MultiFab v(convert(ba, IntVect(0,1,0)), dm, 1, 0);
                MultiFab zcc(ba, dm, 1, 0);
                MultiFab znd(convert(ba, IntVect::TheNodeVector()), dm, 1, 0);
                fill_sampling_profile(u, v, zcc, znd, domain.smallEnd(2), terrain);
                // Both targets bracket centers on opposite sides of the z-box split.
                const Real target = terrain ? Real(36) : Real(12);
                const auto wind = sample_perturbation_wind(edge, target, geom, state, u, v,
                                                          terrain ? &zcc : nullptr, terrain ? &znd : nullptr);
                EXPECT_EQ(wind.complete, !shallow);
                if (wind.complete) {
                    const Real tolerance = Real(256)*real_eps*target;
                    EXPECT_NEAR(wind.u, two+Real(0.1)*target-Real(0.04), tolerance);
                    EXPECT_NEAR(wind.v, -one+Real(0.05)*target+Real(0.15), tolerance);
                }
                const Real above_top = terrain ? Real(145) : Real(25);
                EXPECT_FALSE(sample_perturbation_wind(edge, above_top, geom, state, u, v,
                    terrain ? &zcc : nullptr, terrain ? &znd : nullptr).complete);
            }
        }
    }
}

TEST(AutomaticPerturbationWind, SamplesComputationalPlanesOnTerrain)
{
    const Box domain(IntVect(-4,2,3), IntVect(7,13,14));
    const RealBox physical({0.,0.,1000.}, {12.,12.,1024.});
    const int periodic[3] = {0,0,0};
    const Geometry geom(domain, &physical, 0, periodic);
    Box edge = domain;
    edge.setRange(0, domain.smallEnd(0));
    BoxArray ba(domain);
    ba.maxSize(IntVect(5,7,4));
    const DistributionMapping dm(ba);
    MultiFab state(ba, dm, 1, 0);
    MultiFab u(convert(ba, IntVect(1,0,0)), dm, 1, 0);
    MultiFab v(convert(ba, IntVect(0,1,0)), dm, 1, 0);
    MultiFab zcc(ba, dm, 1, 0);
    MultiFab znd(convert(ba, IntVect::TheNodeVector()), dm, 1, 0);
    fill_sampling_profile(u, v, zcc, znd, domain.smallEnd(2), true);
    const Real tolerance = Real(256)*real_eps*Real(10);

    const auto cell = sample_perturbation_plane(edge, 6, false, geom, state, u, v);
    ASSERT_TRUE(cell.complete);
    EXPECT_NEAR(cell.u, two + Real(1.25) - Real(0.04), tolerance);
    EXPECT_NEAR(cell.v, -one + Real(0.625) + Real(0.15), tolerance);

    const auto face = sample_perturbation_plane(edge, 6, true, geom, state, u, v);
    ASSERT_TRUE(face.complete);
    EXPECT_NEAR(face.u, two + Real(0.95) - Real(0.04), tolerance);
    EXPECT_NEAR(face.v, -one + Real(0.475) + Real(0.15), tolerance);
}

TEST(AutomaticPerturbationWind, CPMAmplitudeUsesAbovePBLWindIndependentlyOfAdvection)
{
    const Box domain(IntVect(0), IntVect(11));
    const RealBox physical({0.,0.,0.}, {12.,12.,12.});
    const int periodic[3] = {0,0,0};
    const Geometry geom(domain, &physical, 0, periodic);
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    MultiFab state(ba, dm, 1, 0);
    MultiFab u(convert(ba, IntVect(1,0,0)), dm, 1, 0);
    MultiFab v(convert(ba, IntVect(0,1,0)), dm, 1, 0);
    state.setVal(zero); u.setVal(zero); v.setVal(zero);
    const std::string prefix = "test_auto_cpm_Ug";
    ParmParse pp(prefix);
    pp.add("perturbation_uniform_refresh", false);
    pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
    pp.add("perturbation_layers", 1);
    pp.add("perturbation_offset", 0);
    Vector<MultiFab> fields(3);
    const Real speeds[3] = {Real(5), Real(10), zero};
    for (int n = 0; n < 3; ++n) {
        TurbulentPerturbation pert;
        pert.init_tpi_type(1, PerturbationType::CPM, 1);
        pert.init_tpi(1, Vector<BoxArray>{ba}, geom.CellSizeArray(), ba, dm, 0, prefix,
                      Vector<IntVect>{IntVect(2)}, 1, true);
        Vector<AutomaticPerturbationFace> controls(1);
        controls[0].region = pert.automatic_face_box(domain, 0);
        controls[0].u = two;
        controls[0].height = Real(8);
        controls[0].Ug = speeds[n];
        pert.configure_automatic(1, 0., 600., controls, geom, nullptr, nullptr, nullptr);
        pert.calc_tpi_update(1, 1., u, v, state);
        for (const Real speed : pert.pb_mag[1]) {
            EXPECT_TRUE(speed == zero || speed == two);
        }
        fields[n].define(ba, dm, 1, 0);
        MultiFab::Copy(fields[n], pert.pb_cell[1], 0, 0, 1, 0);
    }
    EXPECT_GT(fields[0].norm0(), zero);
    EXPECT_EQ(fields[2].norm0(), zero);
    fields[0].mult(four);
    const Real tolerance = Real(64)*real_eps*std::max(one, fields[0].norm0());
    MultiFab::Subtract(fields[1], fields[0], 0, 0, 1, 0);
    EXPECT_LE(fields[1].norm0(), tolerance);
}

TEST(AutomaticPerturbationHeight, LESAncestorsSupplyHeightWithoutDisplacingPBLSchemes)
{
    SolverChoice solver;
    solver.turbChoice.resize(3);
    for (const auto les : {LESType::Smagorinsky, LESType::Deardorff}) {
        for (auto& tc : solver.turbChoice) {
            tc.les_type = les;
            tc.pbl_type = PBLType::None;
        }
        EXPECT_EQ(solver.perturbation_pblh_level(0), -1);
        EXPECT_EQ(solver.perturbation_pblh_level(1), 0);
        EXPECT_EQ(solver.perturbation_pblh_level(2), 1);

        solver.turbChoice[0].les_type = LESType::None;
        solver.turbChoice[0].pbl_type = PBLType::YSU;
        EXPECT_EQ(solver.perturbation_pblh_level(2), 0);
        solver.turbChoice[1].les_type = LESType::None;
        solver.turbChoice[1].pbl_type = PBLType::MYNN25;
        EXPECT_EQ(solver.perturbation_pblh_level(2), 1);
    }

    for (auto& tc : solver.turbChoice) {
        tc.les_type = LESType::None;
        tc.pbl_type = PBLType::None;
    }
    EXPECT_EQ(solver.perturbation_pblh_level(1), -1);
    solver.turbChoice[0].les_type = LESType::Smagorinsky;
    solver.turbChoice[0].smag2d = true;
    EXPECT_EQ(solver.perturbation_pblh_level(1), -1);
}

TEST(AutomaticPerturbationHeight, MYNNIsIndependentOfTerrainElevation)
{
    const Box domain(IntVect(0), IntVect(11));
    const RealBox physical({0.,0.,0.}, {12.,12.,12.});
    const int periodic[3] = {0,0,0};
    const Geometry geom(domain, &physical, 0, periodic);
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    MultiFab state(ba, dm, RhoKE_comp+1, 1);
    MultiFab zcc(ba, dm, 1, 1);
    Box slab = domain;
    slab.setRange(2, 0);
    MultiFab height(BoxArray(slab), dm, 1, 0);
    MYNNPBLH estimator;
    for (const Real elevation : {zero, Real(1000)}) {
        fill_pbl_column(state, zcc, elevation);
        estimator.compute_pblh(geom, &zcc, &height, state, nullptr, MoistureComponentIndices{});
        // Land threshold is 1.25 K: interpolate from z=3.5 to 4.5 m AGL.
        const Real tolerance = Real(64)*real_eps;
        EXPECT_NEAR(height.min(0), Real(4.125), tolerance);
        EXPECT_NEAR(height.max(0), Real(4.125), tolerance);
    }
}

class AutomaticPerturbation : public ::testing::TestWithParam<PerturbationType> {};

TEST_P(AutomaticPerturbation, UpdatesEdgesHeightAndCalmWinds)
{
    const auto type = GetParam();
    const bool w_faces = (type == PerturbationType::CPM_W);
    const Box domain(IntVect(0), IntVect(11));
    const RealBox physical({0.,0.,0.}, {12.,12.,12.});
    const int periodic[3] = {0,0,0};
    const Geometry geom(domain, &physical, 0, periodic);
    const Vector<BoxArray> subdomains{BoxArray(domain)};
    const std::string prefix = "test_auto_perturbation_" + std::to_string(static_cast<int>(type));
    ParmParse pp(prefix);
    pp.add("perturbation_uniform_refresh", false);
    pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
    pp.add("perturbation_layers", 1);
    pp.add("perturbation_offset", 0);
    pp.add("perturbation_nondimensional", Real(0.042));
    pp.add("perturbation_w_amp", Real(0.2));
    // No direction, Ug, or k bounds: all are resolved by automatic controls.

    for (const bool split : {false, true}) {
        BoxArray ba(domain);
        if (split) { ba.maxSize(6); }
        DistributionMapping dm(ba);
        MultiFab state(ba, dm, 1, 0);
        MultiFab u(convert(ba, IntVect(1,0,0)), dm, 1, 0);
        MultiFab v(convert(ba, IntVect(0,1,0)), dm, 1, 0);
        state.setVal(zero); u.setVal(zero); v.setVal(zero);
        MultiFab zcc(ba, dm, 1, 0);
        MultiFab znd(convert(ba, IntVect::TheNodeVector()), dm, 1, 0);
        BoxArray ground_ba = znd.boxArray();
        // The ground slab must not change the shared 3D state/height layout.
        ground_ba.uniqify();
        for (int b = 0; b < ground_ba.size(); ++b) {
            Box bx = ground_ba[b]; bx.setRange(2, 0); ground_ba.set(b, bx);
        }
        MultiFab ground(ground_ba, dm, 1, 0);
        ground.setVal(Real(1000));
        fill_test_heights(zcc, znd);

        TurbulentPerturbation pert;
        pert.init_tpi_type(1, type, 1);
        pert.init_tpi(1, subdomains, geom.CellSizeArray(), ba, dm, 0, prefix,
                      Vector<IntVect>{IntVect(2)}, 1, true);
        EXPECT_TRUE(pert.automatic_update_due(1, 0.));
        EXPECT_TRUE(pert.pb_ba[1].isDisjoint());

        Vector<AutomaticPerturbationFace> controls(4);
        for (int f = 0; f < 4; ++f) {
            controls[f].region = pert.automatic_face_box(domain, f);
            controls[f].face = f;
            controls[f].u = two;
            controls[f].v = Real(1);
            controls[f].Ug = Real(5);
            controls[f].height = Real(8); // 80% of a 10 m PBL
        }
        pert.configure_automatic(1, 0., 600., controls, geom, &zcc, &znd, &ground);
        EXPECT_FALSE(pert.automatic_update_due(1, 599.));
        EXPECT_TRUE(pert.automatic_update_due(1, 600.));
        pert.calc_tpi_update(1, 1., u, v, state);
        check_region(pert, w_faces, false, Real(8));

        for (auto& c : controls) { c.u = zero; c.v = zero; }
        pert.configure_automatic(1, 600., 600., controls, geom, &zcc, &znd, &ground);
        pert.calc_tpi_update(1, 1., u, v, state);
        EXPECT_EQ(pert.pb_cell[1].norm0(), zero);

        for (auto& c : controls) { c.u = Real(-2); c.v = Real(-1); c.height = two; }
        pert.configure_automatic(1, 1200., 600., controls, geom, &zcc, &znd, &ground);
        pert.calc_tpi_update(1, 1., u, v, state);
        check_region(pert, w_faces, true, two);
        if (type == PerturbationType::Source || type == PerturbationType::Direct) {
            const Real tolerance = Real(256)*real_eps
                                 * std::max(one, pert.pb_cell[1].norm1());
            EXPECT_NEAR(pert.pb_cell[1].sum(0), zero, tolerance);
        }
    }
}

void check_uniform_application (TurbulentPerturbation& pert, int lev, bool active)
{
    const auto& stored = pert.pb_cell[lev];
    MultiFab applied(stored.boxArray(), stored.DistributionMap(), 1, 0);
    applied.setVal(zero);
    for (MFIter mfi(applied); mfi.isValid(); ++mfi) {
        pert.apply_tpi(lev, mfi.validbox(), pert.pt_type[lev] == 3 ? -1 : 0,
                       applied.ixType(), applied.array(mfi), stored.const_array(mfi));
    }
    if (active) { MultiFab::Subtract(applied, stored, 0, 0, 1, 0); }
    EXPECT_EQ(applied.norm0(), zero);
}

TEST(CPMAmplitude, EckertNumberInputScalesThermalPerturbations)
{
    const Box domain(IntVect(0), IntVect(5));
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    const Vector<BoxArray> subdomains{ba};
    const GpuArray<Real,3> dx{one, one, one};
    const auto configure = [&](const std::string& prefix, bool specify_Ec, Real Ec) {
        ParmParse pp(prefix);
        pp.addarr("perturbation_box_dims", Vector<int>{3, 3, 3});
        pp.addarr("perturbation_direction", Vector<int>{1, 0, 0, 0, 0, 0});
        pp.add("perturbation_layers", 1);
        pp.add("perturbation_offset", 0);
        pp.add("perturbation_Ug", Real(10));
        if (specify_Ec) { pp.add("perturbation_Ec", Ec); }
        TurbulentPerturbation pert;
        pert.init_tpi_type(0, PerturbationType::CPM, 0);
        pert.init_tpi(0, subdomains, dx, ba, dm, 0, prefix, Vector<IntVect>{}, 0);
        pert.calc_tpi_amp(0, 0, 1.);
        return pert.perturbation_amplitude(0, 0);
    };

    const Real default_Ec_amplitude = configure("test_cpm_eckert_default", false, zero);
    const Real half_Ec_amplitude = configure("test_cpm_eckert_half", true, Real(0.1));
    EXPECT_NEAR(default_Ec_amplitude, Real(100) / (Real(0.2) * Real(1004)),
                Real(64) * real_eps);
    EXPECT_NEAR(half_Ec_amplitude, two * default_Ec_amplitude,
                Real(64) * real_eps * half_Ec_amplitude);
}

TEST(UniformCPMRefresh, DelayedStartIdleStepsCalmRecoveryAndRegrid)
{
    const Box domain(IntVect(0), IntVect(11));
    const RealBox physical({0.,0.,0.}, {24.,24.,24.});
    const int periodic[3] = {0,0,0};
    const Geometry geom(domain, &physical, 0, periodic);
    BoxArray ba(domain); ba.maxSize(6);
    const DistributionMapping dm(ba);
    for (const auto type : {PerturbationType::CPM, PerturbationType::CPM_W}) {
        for (const bool automatic : {false, true}) {
            SCOPED_TRACE(::testing::Message() << "type=" << static_cast<int>(type)
                                             << " automatic=" << automatic);
            const int lev = automatic ? 1 : 0;
            const std::string prefix = "test_uniform_" + std::to_string(static_cast<int>(type))
                                     + "_" + std::to_string(automatic);
            ParmParse pp(prefix);
            // Deliberately omit the flag: uniform refresh must be the default.
            pp.add("perturbation_refresh_vertical_mode", "level");
            pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
            pp.addarr("perturbation_direction", Vector<int>{1,0,0,0,0,0});
            pp.add("perturbation_layers", 2);
            pp.add("perturbation_offset", 0);
            pp.add("perturbation_Ug", Real(10));
            pp.add("perturbation_w_amp", one);
            TurbulentPerturbation pert;
            pert.init_tpi_type(lev, type, 1);
            const auto initialize = [&](double time) {
                pert.init_tpi(lev, Vector<BoxArray>{BoxArray(domain)}, geom.CellSizeArray(),
                              ba, dm, 0, prefix, Vector<IntVect>{IntVect(2)}, 1, automatic);
                if (automatic) {
                    Vector<AutomaticPerturbationFace> faces(1);
                    faces[0].region = pert.automatic_face_box(domain, 0);
                    faces[0].u = two;
                    faces[0].Ug = Real(10);
                    faces[0].height = Real(16);
                    pert.configure_automatic(lev, time, 600., faces, geom, nullptr, nullptr, nullptr);
                }
            };
            initialize(3700.);
            EXPECT_TRUE(pert.uniform_refresh_enabled(lev));
            EXPECT_EQ(pert.uniform_sampling_height(), Real(20));
            EXPECT_TRUE(pert.uniform_wind_update_due(lev, 3700.));
            // Two 6 m boxes at an advection speed of 2 m/s take 6 seconds.
            pert.set_uniform_advection(lev, 3700., two, 600.);
            EXPECT_EQ(pert.uniform_refresh_interval(lev), 6.);
            EXPECT_TRUE(pert.calc_tpi_uniform_update(lev, 3700.));
            EXPECT_GT(pert.pb_cell[lev].norm0(), zero);
            check_uniform_application(pert, lev, true);
            MultiFab previous(pert.pb_cell[lev].boxArray(), dm, 1, 0);
            MultiFab::Copy(previous, pert.pb_cell[lev], 0, 0, 1, 0);
            for (const double time : {3700.25, 3701., 3705.875}) {
                EXPECT_FALSE(pert.calc_tpi_uniform_update(lev, time));
                // Nonzero stored increments must not be applied again.
                EXPECT_GT(pert.pb_cell[lev].norm0(), zero);
                check_uniform_application(pert, lev, false);
            }
            EXPECT_TRUE(pert.calc_tpi_uniform_update(lev, 3706.));
            check_uniform_application(pert, lev, true);
            MultiFab::Subtract(previous, pert.pb_cell[lev], 0, 0, 1, 0);
            EXPECT_GT(previous.norm0(), zero);
            EXPECT_FALSE(pert.uniform_wind_update_due(lev, 4299.));
            EXPECT_TRUE(pert.uniform_wind_update_due(lev, 4300.));
            pert.set_uniform_advection(lev, 4300., zero, 600.);
            EXPECT_FALSE(pert.calc_tpi_uniform_update(lev, 4300.));
            check_uniform_application(pert, lev, false);
            EXPECT_TRUE(pert.uniform_wind_update_due(lev, 4900.));
            pert.set_uniform_advection(lev, 4900., four, 600.);
            EXPECT_EQ(pert.uniform_refresh_interval(lev), 3.);
            EXPECT_TRUE(pert.calc_tpi_uniform_update(lev, 4900.));
            check_uniform_application(pert, lev, true);
            // Same-size regrids must discard the old shared clock too.
            initialize(4901.);
            EXPECT_TRUE(pert.uniform_wind_update_due(lev, 4901.));
            EXPECT_FALSE(pert.calc_tpi_uniform_update(lev, 4901.));
            pert.set_uniform_advection(lev, 4901., two, 600.);
            EXPECT_TRUE(pert.calc_tpi_uniform_update(lev, 4901.));
        }
    }
}

TEST(UniformCPMRefresh, LevelsKeepIndependentClocks)
{
    const Box domain(IntVect(0), IntVect(11));
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    const std::string prefix = "test_uniform_level_clocks";
    ParmParse pp(prefix);
    pp.add("perturbation_refresh_vertical_mode", "level");
    pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
    pp.addarr("perturbation_direction", Vector<int>{1,0,0,0,0,0});
    pp.add("perturbation_layers", 1);
    pp.add("perturbation_offset", 0);
    pp.add("perturbation_w_amp", one);
    TurbulentPerturbation pert;
    for (int lev = 0; lev < 2; ++lev) {
        pert.init_tpi_type(lev, PerturbationType::CPM_W, 1);
        const Real dx = lev == 0 ? one : myhalf;
        pert.init_tpi(lev, Vector<BoxArray>{ba}, GpuArray<Real,3>{dx,dx,dx},
                      ba, dm, 0, prefix, Vector<IntVect>{IntVect(2)}, 1);
        pert.set_uniform_advection(lev, 3600. + lev, one, 600.);
        EXPECT_TRUE(pert.calc_tpi_uniform_update(lev, 3600. + lev));
    }
    EXPECT_EQ(pert.uniform_refresh_interval(0), 3.);
    EXPECT_EQ(pert.uniform_refresh_interval(1), 1.5);
    EXPECT_FALSE(pert.calc_tpi_uniform_update(0, 3602.5));
    EXPECT_TRUE(pert.calc_tpi_uniform_update(1, 3602.5));
    EXPECT_TRUE(pert.calc_tpi_uniform_update(0, 3603.));
    EXPECT_FALSE(pert.calc_tpi_uniform_update(1, 3603.));
}

TEST(UniformCPMRefresh, KModeUsesOneClockPerPerturbationCellLayer)
{
    const Box domain(IntVect(0), IntVect(11));
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    const std::string prefix = "test_uniform_k_clocks";
    ParmParse pp(prefix);
    pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
    pp.addarr("perturbation_direction", Vector<int>{1,0,0,0,0,0});
    pp.add("perturbation_layers", 1);
    pp.add("perturbation_offset", 0);
    pp.add("perturbation_Ug", Real(10));
    TurbulentPerturbation pert;
    pert.init_tpi_type(0, PerturbationType::CPM, 0);
    pert.init_tpi(0, Vector<BoxArray>{ba}, GpuArray<Real,3>{one,one,one},
                  ba, dm, 0, prefix, {}, 0);
    ASSERT_TRUE(pert.uniform_k_refresh_enabled(0));
    const int nk = pert.uniform_k_count(0);
    ASSERT_EQ(nk, 12);
    Vector<Real> speeds(nk, one);
    // A 3-cell-high perturbation layer uses the conservative wind from its
    // top plane, so the first three computational planes share this clock.
    speeds[2] = two;
    pert.set_uniform_k_advection(0, 0., speeds, 600.);
    EXPECT_EQ(pert.uniform_k_refresh_interval(0, 0), Real(1.5));
    EXPECT_EQ(pert.uniform_k_refresh_interval(0, 1), Real(1.5));
    EXPECT_EQ(pert.uniform_k_refresh_interval(0, 2), Real(1.5));
    EXPECT_EQ(pert.uniform_k_refresh_interval(0, 3), Real(3));
    EXPECT_TRUE(pert.calc_tpi_uniform_update(0, 0.));
    MultiFab previous(ba, dm, 1, 0);
    MultiFab::Copy(previous, pert.pb_cell[0], 0, 0, 1, 0);
    EXPECT_TRUE(pert.calc_tpi_uniform_update(0, 1.5));
    MultiFab::Subtract(previous, pert.pb_cell[0], 0, 0, 1, 0);
    EXPECT_GT(previous.norm0(), zero); // The fast perturbation layer must draw new values.
    MultiFab applied(ba, dm, 1, 0);
    applied.setVal(zero);
    for (MFIter mfi(applied); mfi.isValid(); ++mfi) {
        pert.apply_tpi(0, mfi.validbox(), 0, applied.ixType(), applied.array(mfi),
                       pert.pb_cell[0].const_array(mfi));
    }
    MultiFab host(applied.boxArray(), applied.DistributionMap(), 1, 0,
                  MFInfo().SetArena(The_Pinned_Arena()));
    MultiFab::Copy(host, applied, 0, 0, 1, 0);
    Gpu::streamSynchronize();
    EXPECT_GT(applied.norm0(), zero); // The due plane must actually be applied.
    for (MFIter mfi(host); mfi.isValid(); ++mfi) {
        const auto a = host.const_array(mfi);
        const auto lo = lbound(mfi.validbox());
        const auto hi = ubound(mfi.validbox());
        for (int k = lo.z; k <= hi.z; ++k) {
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    if (i < 3 && k <= 2) {
                        EXPECT_NE(a(i,j,k), zero);
                        // One CPM perturbation box spans all three planes, so
                        // its stochastic amplitude must be vertically constant.
                        EXPECT_EQ(a(i,j,k), a(i,j,0));
                    } else {
                        EXPECT_EQ(a(i,j,k), zero);
                    }
                }
            }
        }
    }
    EXPECT_FALSE(pert.calc_tpi_uniform_update(0, 1.75));
    check_uniform_application(pert, 0, false);
    EXPECT_TRUE(pert.calc_tpi_uniform_update(0, 3.));
    check_uniform_application(pert, 0, true);
}

TEST(UniformCPMRefresh, KModeKeepsCPMWBoxVerticalValuesUniform)
{
    const Box domain(IntVect(0), IntVect(11));
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    const std::string prefix = "test_uniform_k_cpmw_values";
    ParmParse pp(prefix);
    pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
    pp.addarr("perturbation_direction", Vector<int>{1,0,0,0,0,0});
    pp.add("perturbation_layers", 1);
    pp.add("perturbation_offset", 0);
    pp.add("perturbation_w_amp", one);
    TurbulentPerturbation pert;
    pert.init_tpi_type(0, PerturbationType::CPM_W, 0);
    pert.init_tpi(0, Vector<BoxArray>{ba}, GpuArray<Real,3>{one,one,one},
                  ba, dm, 0, prefix, {}, 0);
    Vector<Real> speeds(pert.uniform_k_count(0), one);
    pert.set_uniform_k_advection(0, 0., speeds, 600.);
    ASSERT_TRUE(pert.calc_tpi_uniform_update(0, 0.));

    MultiFab host(pert.pb_cell[0].boxArray(), pert.pb_cell[0].DistributionMap(), 1, 0,
                  MFInfo().SetArena(The_Pinned_Arena()));
    MultiFab::Copy(host, pert.pb_cell[0], 0, 0, 1, 0);
    Gpu::streamSynchronize();
    for (MFIter mfi(host); mfi.isValid(); ++mfi) {
        const auto a = host.const_array(mfi);
        const auto lo = lbound(mfi.validbox());
        const auto hi = ubound(mfi.validbox());
        for (int k = lo.z; k <= std::min(hi.z, 2); ++k) {
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= std::min(hi.x, 2); ++i) {
                    EXPECT_NE(a(i,j,k), zero);
                    EXPECT_EQ(a(i,j,k), a(i,j,0));
                }
            }
        }
    }
}

TEST(UniformCPMRefresh, PhysicalBoundsResolveAndClipPerLevel)
{
    const Box domain(IntVect(0), IntVect(11));
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    ParmParse pp("test_physical_bounds");
    pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
    pp.addarr("perturbation_direction", Vector<int>{1,0,0,0,0,0});
    pp.add("perturbation_layers", 1);
    pp.add("perturbation_offset", 0);
    pp.add("perturbation_Ug", Real(10));
    pp.add("perturbation_zlo", Real(5));
    pp.add("perturbation_zhi", Real(800));
    TurbulentPerturbation pert;
    pert.init_tpi_type(0, PerturbationType::CPM, 0);
    pert.init_tpi(0, Vector<BoxArray>{ba}, GpuArray<Real,3>{one,one,one},
                  ba, dm, 0, "test_physical_bounds", {}, 0);
    ASSERT_TRUE(pert.height_bounds_pending(0));
    Vector<Real> agl(12);
    for (int k = 0; k < 12; ++k) { agl[k] = Real(k) + myhalf; }
    pert.resolve_height_bounds(0, agl);
    EXPECT_EQ(pert.active_klo_index(0), 4);
    EXPECT_EQ(pert.active_khi_index(0), 11);
}

TEST(UniformCPMRefresh, PerBoxDiagnosticSurvivesIdleSteps)
{
    const Box domain(IntVect(0), IntVect(11));
    BoxArray ba(domain);
    ba.maxSize(IntVect(5,7,4)); // Unequal splits, including z.
    const DistributionMapping dm(ba);
    for (const auto type : {PerturbationType::CPM, PerturbationType::CPM_W}) {
        const std::string prefix = type == PerturbationType::CPM
            ? "test_cpm_last_thermal" : "test_cpm_last_w";
        ParmParse pp(prefix);
        pp.add("perturbation_uniform_refresh", false);
        pp.addarr("perturbation_box_dims", Vector<int>{3,3,3});
        pp.addarr("perturbation_direction", Vector<int>{1,0,0,0,0,0});
        pp.add("perturbation_layers", 1);
        pp.add("perturbation_offset", 0);
        pp.add("perturbation_Ug", Real(10));
        pp.add("perturbation_w_amp", one);
        TurbulentPerturbation pert;
        pert.init_tpi_type(0, type, 0);
        pert.init_tpi(0, Vector<BoxArray>{BoxArray(domain)}, GpuArray<Real,3>{one,one,one},
                      ba, dm, 0, prefix, {}, 0);
        MultiFab state(ba, dm, 1, 0);
        MultiFab u(convert(ba, IntVect(1,0,0)), dm, 1, 0);
        MultiFab v(convert(ba, IntVect(0,1,0)), dm, 1, 0);
        state.setVal(one);
        u.setVal(two);
        v.setVal(one);
        EXPECT_EQ(pert.pb_last[0].norm0(), zero);
        pert.calc_tpi_update(0, 0.01, u, v, state);
        EXPECT_GT(pert.pb_last[0].norm0(), zero);
        MultiFab snapshot(pert.pb_last[0].boxArray(), dm, 1, 0);
        MultiFab::Copy(snapshot, pert.pb_last[0], 0, 0, 1, 0);
        pert.calc_tpi_update(0, 0.01, u, v, state);
        EXPECT_EQ(pert.pb_cell[0].norm0(), zero); // Idle forcing is cleared.
        EXPECT_GT(pert.pb_last[0].norm0(), zero); // Diagnostic retains the event.
        MultiFab::Subtract(snapshot, pert.pb_last[0], 0, 0, 1, 0);
        EXPECT_EQ(snapshot.norm0(), zero);
    }
}

TEST(AutomaticPerturbationWind, SamplesTwentyMetersOnEveryEdge)
{
    const Box domain(IntVect(0), IntVect(11));
    const RealBox physical({0.,0.,0.}, {24.,24.,24.});
    const int periodic[3] = {0,0,0};
    const Geometry geom(domain, &physical, 0, periodic);
    BoxArray ba(domain); ba.maxSize(6);
    const DistributionMapping dm(ba);
    MultiFab state(ba, dm, 1, 0);
    MultiFab u(convert(ba, IntVect(1,0,0)), dm, 1, 0);
    MultiFab v(convert(ba, IntVect(0,1,0)), dm, 1, 0);
    MultiFab zcc(ba, dm, 1, 0);
    MultiFab znd(convert(ba, IntVect::TheNodeVector()), dm, 1, 0);
    for (const bool terrain : {false, true}) {
        fill_sampling_profile(u, v, zcc, znd, 0, terrain);
        for (int face = 0; face < 4; ++face) {
            SCOPED_TRACE(::testing::Message() << "terrain=" << terrain << " face=" << face);
            Box edge = domain;
            edge.setRange(face%2, face < 2 ? 0 : 11);
            const auto wind = sample_perturbation_wind(edge, Real(20), geom, state, u, v,
                                                      terrain ? &zcc : nullptr, terrain ? &znd : nullptr);
            EXPECT_TRUE(wind.complete);
            const Real mean_i = myhalf * (edge.smallEnd(0) + edge.bigEnd(0));
            const Real mean_j = myhalf * (edge.smallEnd(1) + edge.bigEnd(1));
            const Real tolerance = Real(256)*real_eps*Real(20);
            EXPECT_NEAR(wind.u, four + Real(0.01)*mean_i, tolerance);
            EXPECT_NEAR(wind.v, Real(0.02)*mean_j, tolerance);
        }
    }
}

INSTANTIATE_TEST_SUITE_P(AllMethods, AutomaticPerturbation,
                        ::testing::Values(PerturbationType::Source, PerturbationType::Direct,
                                          PerturbationType::CPM, PerturbationType::CPM_W));

} // namespace
