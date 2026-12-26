/**
 * @file ERF_GTestFireCouplerRestart.cpp
 * @brief FireCoupler with a stand-in engine: the start time the engine is
 * handed, and the levels a restart searches for the lagged fire fluxes
 *
 * - ERF keeps its time in double; the engine gets the start of the step in
 *   double too, so a time that single precision cannot hold reaches it
 *   unchanged (in a double-precision build Real is double and the check
 *   holds either way; the single-precision build is the one that tells).
 * - A restart searches every level the checkpoint holds for the lagged
 *   fluxes, not only the levels of this run's amr.max_level. A checkpoint
 *   with the fluxes on level 1, read by a run with max_level = 0, is refused
 *   with the mismatch instead of starting the fire with no lagged fluxes, and
 *   the engine is asked to search the same levels.
 * - A finer level around the fire: which level the fire steps with, the box
 *   that follows it, and the heat both levels take.
 */

#include <ERF_FireCoupler.H>
#include <ERF_FireCouplingParams.H>
#include <ERF_FireEngine.H>
#include <ERF_FireGrid.H>
#include <ERF_IndexDefines.H>
#include <ERF_EOS.H>
#include "../ERF_GTestTempDir.H"
#include "../MovingBodies/ERF_GTestThrowOnAbort.H"

#include <AMReX_FileSystem.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <gtest/gtest.h>

#include <fstream>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

using namespace amrex;

namespace {

constexpr int NX = 4, NY = 4, NZ = 8, C = 2;

/// Records what the coupler hands it; reports no flux.
class StandInEngine : public FireEngine
{
public:
    const char* name () const override { return "stand-in"; }
    void verify_prerequisites (const ERF&, int) override {}
    void initialize (const ERF&, int, const FireGrid&, const SurfaceLayer*, const MultiFab*) override {}
    void advance (const FireForcing& forcing) override { start_time = forcing.time; }
    void fill_fluxes (FireFluxes& fluxes) override { fluxes.sensible = nullptr; fluxes.latent = nullptr; }
    Real smoke_heat_per_kg () const override { return Real(1.0e7); }
    void read_checkpoint (const std::string&, int max_level, int) override { searched_to = max_level; }

    double start_time = -1.0;
    int searched_to = -1;
};

/// Burned and heating where a cell's center lies in a rectangle of fire cells
class BurningEngine : public StandInEngine
{
public:
    BurningEngine (const FireGrid& fg, const Box& burned)
        : phi(fg.ba, fg.dm, 1, 0), heat(fg.ba, fg.dm, 1, 0)
    {
        phi.setVal(Real(1.0));
        heat.setVal(Real(0.0));
        phi.setVal(Real(-1.0), burned, 0, 1, 0);
        heat.setVal(Real(1000.0), burned, 0, 1, 0);
    }
    const MultiFab* level_set () const override { return &phi; }
    void fill_fluxes (FireFluxes& fluxes) override { fluxes.sensible = &heat; fluxes.latent = nullptr; }
    MultiFab phi, heat;
};

/// A periodic NX x NY x NZ level in two boxes, its k = 0 slabs and its state
struct Level
{
    BoxArray ba, ba2d;
    DistributionMapping dm;
    Geometry geom;
    MultiFab S, xvel, yvel, zcc;
};

std::unique_ptr<Level> make_level ()
{
    auto L = std::make_unique<Level>();
    const Box domain(IntVect(0, 0, 0), IntVect(NX - 1, NY - 1, NZ - 1));
    BoxList bl;
    bl.push_back(Box(IntVect(0, 0, 0), IntVect(1, NY - 1, NZ - 1)));
    bl.push_back(Box(IntVect(2, 0, 0), IntVect(NX - 1, NY - 1, NZ - 1)));
    L->ba = BoxArray(bl);
    L->dm = DistributionMapping(L->ba);
    L->geom = Geometry(domain, RealBox(0.0, 0.0, 0.0, NX * 100.0, NY * 100.0, NZ * 10.0),
                       CoordSys::cartesian, {1, 1, 0});
    L->ba2d = L->ba;
    L->ba2d.coarsen(IntVect(1, 1, NZ));
    L->S.define(L->ba, L->dm, NVAR_max, 1);
    L->S.setVal(Real(0.0));
    L->S.setVal(Real(1.15), Rho_comp, 1, 1);
    L->S.setVal(getRhoThetagivenP(Real(9.0e4)), RhoTheta_comp, 1, 1);
    L->xvel.define(convert(L->ba, IntVect(1, 0, 0)), L->dm, 1, 1); L->xvel.setVal(Real(1.0));
    L->yvel.define(convert(L->ba, IntVect(0, 1, 0)), L->dm, 1, 1); L->yvel.setVal(Real(1.0));
    L->zcc.define(L->ba, L->dm, 1, 1);
    L->zcc.setVal(Real(5.0));
    return L;
}

std::unique_ptr<FireCoupler> make_coupler (const Level& lev, StandInEngine*& engine)
{
    FireCouplingParams p;
    p.grid_ratio    = C;
    p.coupling_type = "lagged";
    auto eng = std::make_unique<StandInEngine>();
    engine = eng.get();
    auto cpl = std::make_unique<FireCoupler>(p, std::move(eng));
    cpl->set_fire_grid(0, create_fire_grid(lev.ba, lev.dm, lev.geom, C), lev.ba, lev.dm, lev.geom);
    return cpl;
}

} // namespace

// The start of the step reaches the engine in double: 1e8 + 1/8 s is held
// exactly by a double and rounds to 1e8 s in single precision
TEST(FireCoupler, TheEngineGetsTheStartTimeInDouble)
{
    static_assert(std::is_same_v<decltype(FireForcing::time), double>,
                  "FireForcing::time is the double ERF keeps its time in");
    auto lev = make_level();
    StandInEngine* eng = nullptr;
    auto cpl = make_coupler(*lev, eng);
    const double t = 1.0e8 + 0.125;
    ASSERT_NE(static_cast<double>(static_cast<float>(t)), t) << "the test time must not fit a float";
    cpl->advance(t, 0.5, lev->S, lev->xvel, lev->yvel, lev->xvel, lev->yvel, lev->zcc,
                 lev->ba2d, lev->geom, SurfacePrecipAccumulationSources{});
    EXPECT_EQ(eng->start_time, t);
}

// A checkpoint with the lagged fluxes on level 1, read by a run with
// amr.max_level = 0 and the fire on level 0, is refused with the mismatch
TEST(FireCoupler, ACheckpointWithTheFireAboveThisRunsLevelsIsRefused)
{
    auto lev = make_level();
    const std::string chk = erf_gtest_temp_path("fire_coupler_chk_finer").string();
    if (ParallelDescriptor::IOProcessor()) {
        UtilCreateDirectory(chk + "/Level_0", 0755);
        UtilCreateDirectory(chk + "/Level_1", 0755);
    }
    ParallelDescriptor::Barrier();
    // the lagged fluxes of a fire on level 1 (refinement ratio 2, the whole domain)
    BoxArray ba1 = lev->ba2d;
    ba1.refine(IntVect(2, 2, 1));
    MultiFab q1(ba1, lev->dm, 1, 0);
    q1.setVal(Real(1.0));
    VisMF::Write(q1, MultiFabFileFullPrefix(1, chk, "Level_", "FireQAtmPrev"));
    ParallelDescriptor::Barrier();

    StandInEngine* eng = nullptr;
    auto cpl = make_coupler(*lev, eng);
    const std::string msg = erf_gtest::abort_message([&] { cpl->read_checkpoint(chk, 0, 0); });
    EXPECT_NE(msg.find("holds the lagged fire fluxes on level 1"), std::string::npos) << msg;
    EXPECT_EQ(eng->searched_to, 1) << "the engine searches every level the checkpoint holds";

    // the same checkpoint without Level_1: nothing on this run's levels, the fluxes stay zero
    if (ParallelDescriptor::IOProcessor()) { FileSystem::RemoveAll(chk + "/Level_1"); }
    ParallelDescriptor::Barrier();
    StandInEngine* eng2 = nullptr;
    auto cpl2 = make_coupler(*lev, eng2);
    EXPECT_EQ(erf_gtest::abort_message([&] { cpl2->read_checkpoint(chk, 0, 0); }), "");
    EXPECT_EQ(eng2->searched_to, 0);
    EXPECT_EQ(cpl2->get_Q_atm_prev()->norm0(0, 1, cpl2->get_Q_atm_prev()->nGrowVect()), Real(0.0));

    if (ParallelDescriptor::IOProcessor()) { FileSystem::RemoveAll(chk); }
    ParallelDescriptor::Barrier();
}

// With erf.fire.advance_with_finer_level the fire steps with its own level until the finer one
// exists: otherwise a delayed ignition never happens, and nothing makes the finer level
TEST(FireCoupler, TheFireStepsWithItsOwnLevelWhileTheFinerOneIsAbsent)
{
    for (const bool with_finer : {false, true}) {
        FireCouplingParams p;
        p.advance_with_finer_level = with_finer;
        const FireCoupler cpl(p, std::make_unique<StandInEngine>());
        EXPECT_EQ(cpl.step_level(0), 0);
        EXPECT_EQ(cpl.step_level(1), with_finer ? 1 : 0);
    }
}

// The box keeps its margins, holds still, and stays inside the finer level's file; a new run
// starts the log afresh
TEST(FireCoupler, TheBoxFollowsTheFireInsideItsRegion)
{
    const Box domain(IntVect(0, 0, 0), IntVect(31, 31, 7));
    const Geometry geom(domain, RealBox(0.0, 0.0, 0.0, 3200.0, 3200.0, 80.0), CoordSys::cartesian, {0, 0, 0});
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    const FireGrid fg = create_fire_grid(ba, dm, geom, C);

    FireCouplingParams p;
    p.grid_ratio = C;
    p.coupling_type = "lagged";
    p.finest_level_coupling = true;
    p.refine_margin = {Real(200.0), Real(300.0), Real(0.0), Real(400.0)};   // x low, x high, y low, y high
    p.refine_snap = 1;
    const std::string log = erf_gtest_temp_path("fire_coupler_box").string() + ".csv";
    p.refine_log_file = log;
    if (ParallelDescriptor::IOProcessor()) { std::ofstream(log) << "an older run\n"; }
    ParallelDescriptor::Barrier();

    // columns 10 to 12 in x, 14 to 15 in y
    const Box burned(IntVect(20, 28, 0), IntVect(25, 31, 0));
    FireCoupler cpl(p, std::make_unique<BurningEngine>(fg, burned));
    cpl.set_fire_grid(0, fg, ba, dm, geom);

    const Box free = cpl.refined_box(Box(), geom, Real(0.0), domain);
    EXPECT_EQ(free, Box(IntVect(8, 14, 0), IntVect(15, 19, 7)));
    EXPECT_EQ(cpl.refined_box(free, geom, Real(1.0), domain), free);

    const Box region(IntVect(9, 0, 0), IntVect(31, 17, 7));
    const Box cut = cpl.refined_box(Box(), geom, Real(2.0), region);
    EXPECT_EQ(cut, Box(IntVect(9, 14, 0), IntVect(15, 17, 7)));
    EXPECT_EQ(cpl.refined_box(cut, geom, Real(3.0), region), cut) << "a cut box holds still too";

    const Box elsewhere(IntVect(25, 25, 0), IntVect(31, 31, 7));
    const std::string msg = erf_gtest::abort_message([&] { cpl.refined_box(Box(), geom, Real(4.0), elsewhere); });
    EXPECT_NE(msg.find("outside the region"), std::string::npos) << msg;

    ParallelDescriptor::Barrier();
    if (ParallelDescriptor::IOProcessor()) {
        std::ifstream f(log);
        std::string line, changed;
        std::getline(f, line);
        EXPECT_EQ(line.substr(0, 15), "time_s,changed,");
        while (std::getline(f, line)) { changed += line.substr(line.find(',') + 1, 1); }
        EXPECT_EQ(changed, "1010");
        f.close();
        FileSystem::Remove(log);
    }
    ParallelDescriptor::Barrier();
}

// Both levels take the same heat [W], and the mean over the substeps is what the fire's level gets
TEST(FireCoupler, TheFinerLevelTakesTheSameHeat)
{
    auto lev = make_level();
    const FireGrid fg = create_fire_grid(lev->ba, lev->dm, lev->geom, C);
    FireCouplingParams p;
    p.grid_ratio = C;
    p.coupling_type = "lagged";
    p.finest_level_coupling = true;
    auto eng = std::make_unique<BurningEngine>(fg, Box(IntVect(3, 2, 0), IntVect(5, 4, 0)));   // 9 cells of 50 m
    BurningEngine* engine = eng.get();
    FireCoupler cpl(p, std::move(eng));
    cpl.set_fire_grid(0, fg, lev->ba, lev->dm, lev->geom);

    // level 1 over the whole of level 0, refined 2 x 2 x 1, in one box
    const IntVect rr(2, 2, 1);
    const Geometry geom1 = amrex::refine(lev->geom, rr);
    const BoxArray ba1(geom1.Domain());
    const DistributionMapping dm1(ba1);
    MultiFab u1(convert(ba1, IntVect(1, 0, 0)), dm1, 1, 1), v1(convert(ba1, IntVect(0, 1, 0)), dm1, 1, 1);
    MultiFab zcc1(ba1, dm1, 1, 1), znd1(convert(ba1, IntVect(1, 1, 1)), dm1, 1, 1);
    u1.setVal(Real(1.0)); v1.setVal(Real(1.0)); zcc1.setVal(Real(5.0)); znd1.setVal(Real(0.0));
    const std::vector<FireFinerLevel> finer{FireFinerLevel{1, 2, &u1, &v1, &zcc1, &znd1, ba1, geom1, true}};

    auto step = [&] (int substep, int num) {
        cpl.advance(0.0, 0.5, lev->S, lev->xvel, lev->yvel, lev->xvel, lev->yvel, lev->zcc,
                    lev->ba2d, lev->geom, SurfacePrecipAccumulationSources{}, &finer, substep, num);
    };
    auto watts = [] (const MultiFab& q, const Geometry& g) { return q.sum(0) * g.CellSize(0) * g.CellSize(1); };
    const double fire = 1000.0 * 9 * 50.0 * 50.0;
    step(1, 2);
    ASSERT_NE(cpl.get_Q_atm_prev(1), nullptr);
    EXPECT_NEAR(watts(*cpl.get_Q_atm_prev(0), lev->geom), fire, 1.0e-5 * fire);
    EXPECT_NEAR(watts(*cpl.get_Q_atm_prev(1), geom1), fire, 1.0e-5 * fire);
    engine->heat.mult(Real(3.0));
    step(2, 2);
    EXPECT_NEAR(watts(*cpl.get_Q_atm_prev(0), lev->geom), 2.0 * fire, 1.0e-5 * fire) << "the mean of 1 and 3";
    EXPECT_NEAR(watts(*cpl.get_Q_atm_prev(1), geom1), 3.0 * fire, 1.0e-5 * fire) << "its own substep's";
}

// A regrid between two fire steps: the last fluxes go onto the finer level's new boxes, with the
// same heat, and nothing is made again while the boxes stay
TEST(FireCoupler, TheFinerFluxesFollowARegrid)
{
    auto lev = make_level();
    const FireGrid fg = create_fire_grid(lev->ba, lev->dm, lev->geom, C);
    FireCouplingParams p;
    p.grid_ratio = C;
    p.coupling_type = "lagged";
    p.finest_level_coupling = true;
    FireCoupler cpl(p, std::make_unique<BurningEngine>(fg, Box(IntVect(3, 2, 0), IntVect(5, 4, 0))));
    cpl.set_fire_grid(0, fg, lev->ba, lev->dm, lev->geom);

    const Geometry geom1 = amrex::refine(lev->geom, IntVect(2, 2, 1));
    struct Fine { BoxArray ba; DistributionMapping dm; MultiFab u, v, zcc, znd; };
    auto make = [] (const BoxArray& ba) {
        auto f = std::make_unique<Fine>();
        f->ba = ba; f->dm = DistributionMapping(ba);
        f->u.define(convert(ba, IntVect(1, 0, 0)), f->dm, 1, 1); f->u.setVal(Real(1.0));
        f->v.define(convert(ba, IntVect(0, 1, 0)), f->dm, 1, 1); f->v.setVal(Real(1.0));
        f->zcc.define(ba, f->dm, 1, 1); f->zcc.setVal(Real(5.0));
        f->znd.define(convert(ba, IntVect(1, 1, 1)), f->dm, 1, 1); f->znd.setVal(Real(0.0));
        return f;
    };
    auto levels = [&] (const Fine& f) {
        return std::vector<FireFinerLevel>{FireFinerLevel{1, 2, &f.u, &f.v, &f.zcc, &f.znd, f.ba, geom1, true}};
    };
    const auto before = make(BoxArray(geom1.Domain()));
    BoxList halves;
    halves.push_back(Box(IntVect(0, 0, 0), IntVect(3, 2*NY - 1, NZ - 1)));
    halves.push_back(Box(IntVect(4, 0, 0), IntVect(2*NX - 1, 2*NY - 1, NZ - 1)));
    const auto after = make(BoxArray(halves));

    const auto finer = levels(*before);
    auto step = [&] (const std::vector<FireFinerLevel>& f) {
        cpl.advance(0.0, 1.0, lev->S, lev->xvel, lev->yvel, lev->xvel, lev->yvel, lev->zcc,
                    lev->ba2d, lev->geom, SurfacePrecipAccumulationSources{}, &f, 1, 1);
    };
    step(finer);
    const MultiFab* first = cpl.get_Q_atm_prev(1);
    ASSERT_NE(first, nullptr);
    const Real heat = first->sum(0);
    EXPECT_GT(heat, Real(0.0));
    step(finer);
    cpl.refresh_finer_fluxes(finer);
    EXPECT_EQ(cpl.get_Q_atm_prev(1), first) << "the arrays are kept while the boxes stay";
    EXPECT_NEAR(first->sum(0), heat, Real(1.0e-5) * heat) << "and refilled, not added to";

    cpl.refresh_finer_fluxes(levels(*after));
    ASSERT_NE(cpl.get_Q_atm_prev(1), nullptr);
    EXPECT_EQ(cpl.get_Q_atm_prev(1)->size(), 2);
    EXPECT_NEAR(cpl.get_Q_atm_prev(1)->sum(0), heat, Real(1.0e-5) * heat);
}

// erf.fire.region refuses erf.fire.heat_open_fraction = true, not the key set to false
TEST(FireCoupler, ARegionAcceptsTheOpenFractionSetToFalse)
{
    erf_gtest::ThrowOnAbort throw_on_abort;
    for (bool open : {false, true}) {
        ParmParse pp("erf.fire");
        pp.addarr("region", std::vector<Real>{Real(0.0), Real(0.0), Real(100.0), Real(100.0)});
        pp.add("heat_open_fraction", open);
        if (open) { EXPECT_ANY_THROW(FireCouplingParams::read()); }
        else      { EXPECT_NO_THROW(FireCouplingParams::read()); }
        pp.remove("region");
        pp.remove("heat_open_fraction");
    }
}

// A height or a step that cannot be used is refused also without erf.fire.refine_margin
TEST(FireCoupler, TheRefinementInputsAreCheckedWithoutAMargin)
{
    erf_gtest::ThrowOnAbort throw_on_abort;
    ParmParse pp("erf.fire");
    EXPECT_NO_THROW(FireCouplingParams::read());
    for (const auto& [key, value] : {std::pair<const char*, int>{"refine_top_cells", -1}, {"refine_snap", 0}}) {
        pp.add(key, value);
        EXPECT_ANY_THROW(FireCouplingParams::read()) << key;
        pp.remove(key);
    }
}
