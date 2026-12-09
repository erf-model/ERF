#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>
#include <AMReX_Utility.H>

#include <gtest/gtest.h>

#include <ERF_ForceRestoreLand.H>
#include <ERF_ForceRestoreRRTMGP.H>
#include <ERF_LandSurface.H>
#include <ERF_RadStruct.H>
#include <ERF_SEBSurfaceMaps.H>
#include <ERF_TwoStreamLW.H>

// RRTMGP as the radiation of the force-restore ground (ForceRestoreRRTMGP): the down
// fluxes it keeps from an RRTMGP call (rad_fluxes components 1 and 3 at the bottom face),
// the net radiation formed from them with the ground's current albedo, emissivity and skin,
//   SW_net = (1 - alpha) SW_dn,   LW_net = eps (LW_dn - sigma T_s^4),
// the wait for the first call, and the checkpoint of the held values. A 4 x 4 level of
// four columns per box, two boxes, four layers.

namespace {

using namespace amrex;

constexpr Real t_skin0 = Real(300.0);
constexpr Real albedo = Real(0.2);
constexpr Real emissivity = Real(0.9);

RadChoice rrtmgp_choice ()
{
    RadChoice rad;
    rad.rrtmgp_drives_seb = true;
    rad.surface_albedo_sw = albedo;
    rad.surface_emissivity_lw = emissivity;
    rad.rad_t_sfc = t_skin0;
    rad.seb_enable = true;
    rad.seb_use_radiation_fluxes = true;
    rad.seb_prognostic_enable = true;
    rad.seb_hfx_default = Real(0.0);
    rad.seb_lh_default = Real(0.0);
    rad.seb_grdflx_default = Real(0.0);
    rad.seb_t_deep_default = t_skin0;
    rad.seb_surface_heat_capacity = Real(20000.0);
    rad.seb_turbulent_flux_source = SEBTurbulentFluxSource::Defaults;
    return rad;
}

struct Level
{
    Box domain{IntVect(0, 0, 0), IntVect(3, 3, 3)};
    BoxArray ba;
    BoxArray ba2d;
    DistributionMapping dm;
    Level ()
    {
        BoxList boxes;
        boxes.push_back(Box(IntVect(0, 0, 0), IntVect(1, 3, 3)));
        boxes.push_back(Box(IntVect(2, 0, 0), IntVect(3, 3, 3)));
        ba = BoxArray(std::move(boxes));
        BoxList flat = ba.boxList();
        for (auto& b : flat) { b.setRange(2, 0); }
        ba2d = BoxArray(std::move(flat));
        dm = DistributionMapping(ba);
    }
};

// The ground and its RRTMGP driver, held and joined as ERF holds them.
struct Ground
{
    RadChoice rad = rrtmgp_choice();
    ForceRestoreLand land;
    ForceRestoreRRTMGP drv;
    LandSurface lsm;
    explicit Ground (const Level& L, bool rrtmgp = true)
    {
        rad.rrtmgp_drives_seb = rrtmgp;
        // With the two-stream model instead: the same ground, driven by the sweep
        if (!rrtmgp) { rad.enabled = true; }
        land.resize(1, rad);
        drv.resize(1, land, rad);
        land.define_level(0, rad, L.ba2d, L.dm);
        drv.define_level(0, L.ba2d, L.dm);
        lsm.ReSize(1);
        lsm.SetModel<NullSurf>();
    }
    void pre (const MultiFab* sens = nullptr)
    {
        drv.fill_forcing(0, lsm, sens, nullptr, 0, SEBSurfaceMaps{}, nullptr);
        drv.form_net_radiation(0);
    }
    void post (int nstep, Real dt, const MultiFab* sens = nullptr)
    {
        drv.post_dycore(0, nstep, dt, lsm, sens, nullptr, 0, SEBSurfaceMaps{}, nullptr);
    }
};

// RRTMGP's fluxes: SW down 600 + 10 i + j and LW down 350 + i + 2 j at the ground (k = 0),
// and other values above it, which the ground must not take.
void fill_fluxes (MultiFab& f, Real offset)
{
    for (MFIter mfi(f); mfi.isValid(); ++mfi) {
        const auto a = f.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const bool sfc = (k == 0);
            a(i, j, k, 0) = Real(-1.0);
            a(i, j, k, 1) = sfc ? offset + Real(600.0 + 10 * i + j) : Real(-2.0);
            a(i, j, k, 2) = Real(-3.0);
            a(i, j, k, 3) = sfc ? offset + Real(350.0 + i + 2 * j) : Real(-4.0);
        });
    }
    Gpu::streamSynchronize();
}

// The largest |field - (scale (a + b i + c j) + offset)| over the level's columns, reduced
// over the ranks. A plain function, not a template taking a callable: nvcc refuses a device
// lambda inside a template instantiated with a caller's local lambda.
Real worst (const MultiFab& mf, int comp, Real scale, Real a, Real b, Real c, Real offset)
{
    ReduceOps<ReduceOpMax> op;
    ReduceData<Real> data(op);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto v = mf.const_array(mfi);
        op.eval(mfi.validbox(), data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real> {
            return {std::abs(v(i, j, k, comp) - (scale * (a + b * Real(i) + c * Real(j)) + offset))};
        });
    }
    Real w = amrex::get<0>(data.value());
    ParallelDescriptor::ReduceRealMax(w);
    return w;
}

// The two patterns fill_fluxes writes at the ground, times scale, plus offset
Real worst_sw (const MultiFab& mf, int comp, Real scale = 1.0, Real offset = 0.0)
{
    return worst(mf, comp, scale, Real(600.0), Real(10.0), Real(1.0), offset);
}
Real worst_lw (const MultiFab& mf, int comp, Real scale = 1.0, Real offset = 0.0)
{
    return worst(mf, comp, scale, Real(350.0), Real(1.0), Real(2.0), offset);
}
Real worst_const (const MultiFab& mf, Real value)
{
    return worst(mf, 0, Real(0.0), Real(0.0), Real(0.0), Real(0.0), value);
}

} // namespace

// The held values are RRTMGP's of its call, at the ground; the net shortwave is
// (1 - alpha) SW_dn and the net longwave eps (LW_dn - sigma T_s^4) with the current skin.
// Between calls the held values stay as they were while the net longwave follows the skin.
TEST(ForceRestoreRRTMGP, NetRadiationFromTheHeldDownFluxes)
{
    Level L;
    Ground g(L);
    MultiFab fluxes(L.ba, L.dm, 4, IntVect(1, 1, 1));
    fill_fluxes(fluxes, Real(0.0));

    EXPECT_TRUE(g.drv.needs_radiation(0));
    EXPECT_EQ(g.drv.down(0), nullptr);
    g.drv.capture(0, fluxes, 0);
    EXPECT_FALSE(g.drv.needs_radiation(0));
    ASSERT_NE(g.drv.down(0), nullptr);
    EXPECT_EQ(worst_sw(*g.drv.down(0), ForceRestoreRRTMGP::SW_DOWN), 0.0);
    EXPECT_EQ(worst_lw(*g.drv.down(0), ForceRestoreRRTMGP::LW_DOWN), 0.0);

    const Real sigma = stefan_boltzmann;
    // 1e-10 in double; in single precision a few ulp of the largest net longwave below (310 K)
    const Real tol = std::max(Real(1e-10), Real(8.0) * std::numeric_limits<Real>::epsilon() * sigma *
                              Real(310.0) * Real(310.0) * Real(310.0) * Real(310.0));
    const Real t4 = t_skin0 * t_skin0 * t_skin0 * t_skin0;
    g.pre();
    EXPECT_LT(worst_sw(*g.land.sw_net_field(0), 0, Real(1.0) - albedo), tol);
    EXPECT_LT(worst_lw(*g.land.lw_net_field(0), 0, emissivity, -emissivity * sigma * t4), tol);

    // A later step without an RRTMGP call: new fluxes in rad_fluxes are not taken, and a
    // warmer skin lowers the net longwave.
    fill_fluxes(fluxes, Real(100.0));
    const Real t_new = Real(310.0);
    const Real t4_new = t_new * t_new * t_new * t_new;
    g.land.seb_t_sfc(0)->setVal(t_new);
    g.pre();
    EXPECT_LT(worst_sw(*g.land.sw_net_field(0), 0, Real(1.0) - albedo), tol);
    EXPECT_LT(worst_lw(*g.land.lw_net_field(0), 0, emissivity, -emissivity * sigma * t4_new), tol);
}

// RRTMGP's lower boundary is the ground: its skin, its emissivity, and its albedo for the
// direct and diffuse light of both bands. With another radiation model nothing is handed.
TEST(ForceRestoreRRTMGP, RadiationInputsAreTheGround)
{
    Level L;
    Ground g(L);
    const auto in = g.drv.radiation_inputs(0);
    ASSERT_EQ(in.size(), 6u);
    EXPECT_EQ(in[0], g.land.seb_t_sfc(0));
    EXPECT_EQ(in[1], g.land.emissivity_field(0));
    for (int n = 2; n < 6; ++n) { EXPECT_EQ(in[n], g.land.albedo_field(0)); }

    Ground other(L, false);
    EXPECT_FALSE(other.drv.active());
    EXPECT_FALSE(other.drv.needs_radiation(0));
    for (const auto* p : other.drv.radiation_inputs(0)) { EXPECT_EQ(p, nullptr); }
}

// Until the level's first RRTMGP call the ground does not step: its net fluxes would be
// the defaults define_level wrote. After the call it does.
TEST(ForceRestoreRRTMGP, GroundWaitsForTheFirstCall)
{
    Level L;
    Ground g(L);
    const Real dt = Real(10.0);
    g.pre();
    g.post(0, dt);
    EXPECT_EQ(worst_const(*g.land.seb_t_sfc(0), t_skin0), 0.0);

    MultiFab fluxes(L.ba, L.dm, 4, IntVect(1, 1, 1));
    fill_fluxes(fluxes, Real(0.0));
    g.drv.capture(0, fluxes, 0);
    g.pre();
    g.post(1, dt);
    // One explicit step of C dT/dt = SW_net + LW_net (+ the restore toward the deep
    // temperature, zero here since T_deep = T_s): the skin rises.
    EXPECT_GT(worst_const(*g.land.seb_t_sfc(0), t_skin0), 1e-3);

    // post_dycore without a fill_forcing in the step does nothing.
    const Real before = g.land.seb_t_sfc(0)->max(0);
    g.post(2, dt);
    EXPECT_EQ(g.land.seb_t_sfc(0)->max(0), before);
}

// With erf.radiation.seb_turbulent_flux_source = surface_layer, the ground steps with the
// sensible heat flux of the step's dycore, not with the one it saw before the dycore (as the
// two-stream path does). Ground a sees the surface layer's flux change during the dycore;
// ground b sees the new flux before and after it. Both step to the same skin, and both
// differ from a ground c that never sees the new flux.
TEST(ForceRestoreRRTMGP, StepTakesTheHeatFluxOfTheDycore)
{
    Level L;
    MultiFab fluxes(L.ba, L.dm, 4, IntVect(1, 1, 1));
    fill_fluxes(fluxes, Real(0.0));
    MultiFab sens_before(L.ba, L.dm, 1, IntVect(0));
    MultiFab sens_after(L.ba, L.dm, 1, IntVect(0));
    sens_before.setVal(Real(0.0));
    sens_after.setVal(Real(0.2));  // rho w'theta' [kg K/(m^2 s)], about 200 W/m^2

    const Real dt = Real(10.0);
    auto run = [&] (Ground& g, const MultiFab& pre_sens, const MultiFab& post_sens) {
        g.rad.seb_turbulent_flux_source = SEBTurbulentFluxSource::SurfaceLayer;
        g.drv.capture(0, fluxes, 0);
        g.pre(&pre_sens);
        g.post(0, dt, &post_sens);
    };
    Ground a(L), b(L), c(L);
    run(a, sens_before, sens_after);
    run(b, sens_after, sens_after);
    run(c, sens_before, sens_before);

    MultiFab diff(L.ba2d, L.dm, 1, IntVect(0));
    MultiFab::Copy(diff, *a.land.seb_t_sfc(0), 0, 0, 1, 0);
    MultiFab::Subtract(diff, *b.land.seb_t_sfc(0), 0, 0, 1, 0);
    EXPECT_EQ(diff.norminf(0), 0.0);
    MultiFab::Copy(diff, *a.land.seb_hfx(0), 0, 0, 1, 0);
    MultiFab::Subtract(diff, *b.land.seb_hfx(0), 0, 0, 1, 0);
    EXPECT_EQ(diff.norminf(0), 0.0);

    // The new flux cools the skin by dt dH / C_s (the restore and the radiation are the same)
    MultiFab::Copy(diff, *c.land.seb_t_sfc(0), 0, 0, 1, 0);
    MultiFab::Subtract(diff, *a.land.seb_t_sfc(0), 0, 0, 1, 0);
    const Real dH = a.land.seb_hfx(0)->min(0) - c.land.seb_hfx(0)->max(0);
    ASSERT_GT(dH, Real(100.0));
    const Real expected = dt * dH / a.rad.seb_surface_heat_capacity;
    // The difference of two skins near t_skin0: in single precision it is good only to a few
    //    ulp of t_skin0
    const Real t_tol = std::max(Real(1e-10) * expected,
                                Real(8.0) * std::numeric_limits<Real>::epsilon() * t_skin0);
    EXPECT_NEAR(diff.min(0), expected, t_tol);
    EXPECT_NEAR(diff.max(0), expected, t_tol);
}

// The held values survive a checkpoint; a checkpoint without them leaves the level asking
// for an RRTMGP call.
TEST(ForceRestoreRRTMGP, HeldDownFluxesAreCheckpointed)
{
    Level L;
    const std::string chk = "ForceRestoreRRTMGP_chk";
    const std::string empty = "ForceRestoreRRTMGP_empty";
    if (ParallelDescriptor::IOProcessor()) {
        UtilCreateCleanDirectory(chk, false);
        UtilCreateCleanDirectory(chk + "/Level_0", false);
        UtilCreateCleanDirectory(empty, false);
        UtilCreateCleanDirectory(empty + "/Level_0", false);
    }
    ParallelDescriptor::Barrier();
    {
        Ground g(L);
        MultiFab fluxes(L.ba, L.dm, 4, IntVect(1, 1, 1));
        fill_fluxes(fluxes, Real(0.0));
        g.drv.capture(0, fluxes, 0);
        g.drv.write_checkpoint(0, chk);
    }
    ParallelDescriptor::Barrier();
    const Periodicity period(IntVect(4, 4, 0));
    Ground restored(L);
    EXPECT_TRUE(restored.drv.needs_radiation(0));
    restored.drv.read_checkpoint(0, chk, period);
    EXPECT_FALSE(restored.drv.needs_radiation(0));
    ASSERT_NE(restored.drv.down(0), nullptr);
    EXPECT_EQ(worst_sw(*restored.drv.down(0), ForceRestoreRRTMGP::SW_DOWN), 0.0);
    EXPECT_EQ(worst_lw(*restored.drv.down(0), ForceRestoreRRTMGP::LW_DOWN), 0.0);

    Ground none(L);
    none.drv.read_checkpoint(0, empty, period);
    EXPECT_TRUE(none.drv.needs_radiation(0));
}
