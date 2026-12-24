#include <AMReX_FabArrayBase.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>

#include "ERF_GTestMOSTAverageCommon.H"

#include <ERF_Constants.H>
#include <ERF_MOSTAverage.H>

#include <gtest/gtest.h>

#include "../ERF_GTestAssertions.H"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

using namespace amrex;

using erf_most_average_test::expected_average_values;
using erf_most_average_test::tolerance;
using erf_most_average_test::test_qv;
using erf_most_average_test::test_theta;
using erf_most_average_test::test_u;
using erf_most_average_test::test_v;
using erf_most_average_test::test_w;

namespace {

class ScopedMOSTParams
{
public:
    explicit ScopedMOSTParams (const char* prefix,
                               const int policy = 0,
                               const int radius = 0)
        : m_pp(prefix)
    {
        m_pp.add("most.average_policy", policy);
        m_pp.add("most.radius", radius);
    }

    void add_zref (const Real zref)
    {
        m_pp.add("most.zref", zref);
    }

    void add_k_index (const int k_index)
    {
        m_pp.addarr("most.k_arr_in", Vector<int>{k_index});
    }

    ~ScopedMOSTParams ()
    {
        for (const auto* name : m_names) {
            m_pp.remove(name);
        }
    }

private:
    ParmParse m_pp;
    const std::array<const char*, 10> m_names{{
        "most.radius",
        "most.time_average",
        "most.terrain_rotate",
        "most.use_interpolation",
        "most.use_normal_vector",
        "most.time_window",
        "most.include_subgrid_vel",
        "most.average_policy",
        "most.zref",
        "most.k_arr_in"
    }};
};

class ScopedMFIterTileSize
{
public:
    explicit ScopedMFIterTileSize (const IntVect& tile_size)
        : m_saved(FabArrayBase::mfiter_tile_size)
    {
        FabArrayBase::mfiter_tile_size = tile_size;
    }

    ~ScopedMFIterTileSize ()
    {
        FabArrayBase::mfiter_tile_size = m_saved;
    }

private:
    IntVect m_saved;
};

Geometry
make_geometry ()
{
    const Box domain(IntVect(3, 5, 7), IntVect(5, 8, 11));
    const RealBox real_box({AMREX_D_DECL(10.0, 20.0, 30.0)},
                           {AMREX_D_DECL(16.0, 32.0, 50.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(0, 0, 0)};
    return Geometry(domain, &real_box, 0, is_periodic.data());
}

Geometry
make_terrain_geometry ()
{
    const Box domain(IntVect(0), IntVect(2, 3, 4));
    const RealBox real_box({AMREX_D_DECL(10.0, 20.0, 30.0)},
                           {AMREX_D_DECL(13.0, 24.0, 35.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(0, 0, 0)};
    return Geometry(domain, &real_box, 0, is_periodic.data());
}

Geometry
make_tangential_periodic_geometry (const int normal_dir)
{
    const Box domain(IntVect(0), IntVect(3, 3, 1));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(4.0, 4.0, 2.0)});
    Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(1, 1, 0)};
    is_periodic[normal_dir] = 0;
    return Geometry(domain, &real_box, 0, is_periodic.data());
}

Real
point_value (const MultiFab& mf, const IntVect& point)
{
    const Box point_box(point, point);
    ReduceOps<ReduceOpMin> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    for (MFIter mfi(mf, false); mfi.isValid(); ++mfi) {
        const Box overlap = point_box & mfi.fabbox();
        if (overlap.isEmpty()) { continue; }
        const auto array = mf.const_array(mfi);
        reduce_op.eval(overlap, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real>
            {
                return {array(i,j,k,0)};
            });
    }
    Gpu::streamSynchronize();
    return get<0>(reduce_data.value());
}

void
expect_periodic_copy (const MultiFab& mf,
                      const Geometry& geom,
                      const Orientation face,
                      const int tangent_dir,
                      const std::string& name)
{
    const Box& domain = geom.Domain();
    const int dir = face.coordDir();
    const int normal_index = face.isLow()
        ? domain.smallEnd(dir) : domain.bigEnd(dir);

    // Keep every coordinate other than the selected tangential direction
    // fixed. A periodic copy changes only the coordinate that crosses the
    // boundary; for z-faces, changing both tangential coordinates would test
    // a diagonal corner copy instead of the requested one-dimensional wrap.
    IntVect low_valid(domain.smallEnd());
    IntVect high_valid(low_valid);
    low_valid[dir] = normal_index;
    high_valid[dir] = normal_index;
    low_valid[tangent_dir] = domain.smallEnd(tangent_dir);
    high_valid[tangent_dir] = domain.bigEnd(tangent_dir);

    IntVect low_ghost(low_valid);
    IntVect high_ghost(high_valid);
    low_ghost[tangent_dir] -= 1;
    high_ghost[tangent_dir] += 1;

    const Real low_reference = point_value(mf, high_valid);
    const Real high_reference = point_value(mf, low_valid);
    ERF_EXPECT_NEAR(point_value(mf, low_ghost), low_reference,
                    tolerance(low_reference))
        << name << ": low ghost";
    ERF_EXPECT_NEAR(point_value(mf, high_ghost), high_reference,
                    tolerance(high_reference))
        << name << ": high ghost";
}

Geometry
make_tiled_geometry ()
{
    // The default CPU MFIter tile is eight cells wide in y.  This deliberately
    // creates more than one y tile so a lateral plane cannot be counted once
    // per tile.
    const Box domain(IntVect(0, 0, 0), IntVect(2, 15, 3));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(3.0, 16.0, 4.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(0, 0, 0)};
    return Geometry(domain, &real_box, 0, is_periodic.data());
}

void
initialize_uniform_terrain_height (MultiFab& z_phys_nd, const Geometry& geom)
{
    const Real zlo = geom.ProbLo(2);
    const Real dz = geom.CellSize(2);
    for (MFIter mfi(z_phys_nd, false); mfi.isValid(); ++mfi) {
        Box zbox = z_phys_nd.boxArray()[mfi.index()];
        zbox.grow(z_phys_nd.nGrowVect());
        auto z_arr = z_phys_nd.array(mfi);
        ParallelFor(zbox, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            z_arr(i,j,k) = zlo + static_cast<Real>(k) * dz;
        });
    }
    Gpu::streamSynchronize();
}

void
initialize_periodic_test_fields (MultiFab& theta, MultiFab& qv)
{
    for (MFIter mfi(theta, false); mfi.isValid(); ++mfi) {
        const Box box = mfi.fabbox();
        auto theta_arr = theta.array(mfi);
        auto qv_arr = qv.array(mfi);
        ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            theta_arr(i,j,k) = test_theta +
                Real(0.25) * static_cast<Real>(i) +
                Real(0.5) * static_cast<Real>(j);
            qv_arr(i,j,k) = test_qv +
                Real(0.0001) * static_cast<Real>(i) +
                Real(0.0002) * static_cast<Real>(j);
        });
    }
    Gpu::streamSynchronize();
}

void
initialize_terrain_test_field (MultiFab& theta, const int normal_dir)
{
    for (MFIter mfi(theta, false); mfi.isValid(); ++mfi) {
        auto theta_arr = theta.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int normal_index = (normal_dir == 0) ? i
                : ((normal_dir == 1) ? j : k);
            theta_arr(i,j,k) = Real(100.0) + Real(10.0) * normal_index;
        });
    }
    Gpu::streamSynchronize();
}

std::array<Orientation, 6>
all_faces ()
{
    return {{
        Orientation(Direction::x, Orientation::low),
        Orientation(Direction::x, Orientation::high),
        Orientation(Direction::y, Orientation::low),
        Orientation(Direction::y, Orientation::high),
        Orientation(Direction::z, Orientation::low),
        Orientation(Direction::z, Orientation::high)
    }};
}

struct MOSTAverageFields
{
    Geometry geom;
    Box domain;
    BoxArray ba;
    DistributionMapping dm;
    MultiFab cons;
    MultiFab xvel;
    MultiFab yvel;
    MultiFab zvel;
    std::unique_ptr<MultiFab> theta;
    std::unique_ptr<MultiFab> qv;
    std::unique_ptr<MultiFab> qr;
    std::unique_ptr<MultiFab> z_phys_nd;
    Vector<MultiFab*> vars_old;

    // ba is the domain, or the boxes given (a partial-depth level, or boxes chopped in z)
    explicit MOSTAverageFields (const Geometry& geometry = make_geometry(),
                                const BoxArray& boxes = BoxArray())
        : geom(geometry),
          domain(geom.Domain()),
          ba(boxes.empty() ? BoxArray(domain) : boxes),
          dm(ba),
          cons(ba, dm, 1, 1),
          xvel(convert(ba, IntVect::TheDimensionVector(0)), dm, 1, 1),
          yvel(convert(ba, IntVect::TheDimensionVector(1)), dm, 1, 1),
          zvel(convert(ba, IntVect::TheDimensionVector(2)), dm, 1, 1),
          theta(std::make_unique<MultiFab>(ba, dm, 1, 1)),
          qv(std::make_unique<MultiFab>(ba, dm, 1, 1))
    {
        cons.setVal(Real(1.0));
        xvel.setVal(test_u);
        yvel.setVal(test_v);
        zvel.setVal(test_w);
        theta->setVal(test_theta);
        qv->setVal(test_qv);

        vars_old = {&cons, &xvel, &yvel, &zvel};
    }
};

// base + slope * k over the grown boxes, so that a reference sample tells which cell it read
void
set_field_by_k (MultiFab& mf, const Real base, const Real slope)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        ParallelFor(mfi.growntilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            amrex::ignore_unused(i, j);
            a(i,j,k) = base + slope * static_cast<Real>(k);
        });
    }
}

// A field that varies in every direction, periodic in x and y with period 4 (i & 3), so that a
// nodal face on the periodic boundary and its image agree
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real
periodic_ijk_value (const Real base, const int i, const int j, const int k)
{
    return base + Real(0.25) * static_cast<Real>(i & 3)
                + Real(0.5)  * static_cast<Real>(j & 3)
                + Real(1.0)  * static_cast<Real>(k);
}

void
set_field_periodic_ijk (MultiFab& mf, const Real base)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto a = mf.array(mfi);
        ParallelFor(mfi.growntilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            a(i,j,k) = periodic_ijk_value(base, i, j, k);
        });
    }
}

// Largest difference over the valid cells of every planar box of a reference sample from
// periodic_ijk_value() at the reference cell k_ref of the column
Real
max_error_from_periodic_ij (const MultiFab& sample, const Real base, const int k_ref)
{
    const auto arrs = sample.const_arrays();
    return ParReduce(TypeList<ReduceOpMax>{}, TypeList<Real>{}, sample, IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> GpuTuple<Real>
        {
            return { std::abs(arrs[b](i,j,k) - periodic_ijk_value(base, i, j, k_ref)) };
        });
}

} // namespace

// Motivation: Plane MOST averages must use the interior high cell for the
// default reference. The stored reference height is the distance from the wall
// on every face, also on z-low of this mesh, which starts at z = 30 (it used to
// be the absolute z there, and the surface layer took ln(30.5 / z0)). Tangential and
// cell-centered fields must still select the high cell plane, while only a
// normal nodal field extends to the exterior high node.
TEST(MOSTAverage, PlanarDefaultReferenceWorksOnEveryWall)
{
    MOSTAverageFields fields;
    const auto& geom = fields.geom;
    const auto& domain = fields.domain;

    ScopedMOSTParams params("unit_most_planar_default_reference");
    const auto faces = all_faces();

    for (const auto& face : faces) {
        MOSTAverage averages(face, Vector<Geometry>{geom}, false,
                            "unit_most_planar_default_reference",
                            MeshType::ConstantDz, TerrainType::None,
                            Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);

        const int dir = face.coordDir();
        const int expected_index = face.isLow()
            ? domain.smallEnd(dir) : domain.bigEnd(dir);
        const Real expected_zref = Real(0.5) * geom.CellSize(dir);
        EXPECT_EQ(averages.get_k_indices(0)->min(0), expected_index);
        EXPECT_EQ(averages.get_k_indices(0)->max(0), expected_index);
        EXPECT_NEAR(averages.get_zref(0)->min(0), expected_zref,
                    tolerance(expected_zref));
        EXPECT_NEAR(averages.get_zref(0)->max(0), expected_zref,
                    tolerance(expected_zref));

        averages.compute_averages(0);
        Gpu::streamSynchronize();
        const auto plane_average = averages.get_plane_average(0);
        ASSERT_EQ(plane_average.size(), static_cast<std::size_t>(averages.get_navg()));

        const auto expected = expected_average_values();
        for (std::size_t comp = 0; comp < 7; ++comp) {
            EXPECT_NEAR(plane_average[comp], expected[comp], tolerance(expected[comp]))
                << "direction=" << dir << ", high=" << !face.isLow()
                << ", component=" << comp;
        }

        if (dir < 2) {
            const Real expected_xz =
                std::sqrt(test_u*test_u + test_w*test_w);
            const Real expected_yz =
                std::sqrt(test_v*test_v + test_w*test_w);
            EXPECT_NEAR(plane_average[7], expected_xz, tolerance(expected_xz));
            EXPECT_NEAR(plane_average[8], expected_yz, tolerance(expected_yz));
        }
    }
}

// Motivation: on a stretched mesh the reference height is the distance from the
// wall on both z faces. The z levels here start at z = 30 (uniform spacing, read as a
// stretched column): the high face measured its distance from the absolute top,
// 30 m too far, while the low face was already right.
TEST(MOSTAverage, StretchedDefaultReferenceIsWallRelativeOnBothZFaces)
{
    MOSTAverageFields fields(make_terrain_geometry());
    const auto& geom = fields.geom;
    const int nz = geom.Domain().length(2);
    const Real dz = geom.CellSize(2);
    Vector<Real> zlevels(nz + 1);
    for (int k = 0; k <= nz; ++k) {
        zlevels[k] = geom.ProbLo(2) + static_cast<Real>(k) * dz;
    }
    ScopedMOSTParams params("unit_most_stretched_raised");

    for (const auto& face : {Orientation(Direction::z, Orientation::low),
                             Orientation(Direction::z, Orientation::high)}) {
        MOSTAverage averages(face, Vector<Geometry>{geom}, false,
                             "unit_most_stretched_raised",
                             MeshType::StretchedDz, TerrainType::None,
                             Vector<Vector<Real>>{zlevels});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        const Real expected_zref = Real(0.5) * dz;
        EXPECT_NEAR(averages.get_zref(0)->min(0), expected_zref, tolerance(expected_zref))
            << "high=" << !face.isLow();
        EXPECT_NEAR(averages.get_zref(0)->max(0), expected_zref, tolerance(expected_zref))
            << "high=" << !face.isLow();
    }
}

// Motivation: on the low z face of a constant-dz mesh erf.most.zref is an absolute z.
// With the bottom at 300 m and dz = 1000/96 m, prob_lo + (m + 1/2) dz minus prob_lo
// can round below the cell center; each cell center typed as a z must still select
// its own cell (development took the cell below, or stopped for m = 0), and the stored
// reference height is the height above the wall.
TEST(MOSTAverage, ZloGivenZrefOnRaisedBaseSelectsItsCell)
{
    const Box domain(IntVect(0), IntVect(AMREX_D_DECL(1, 1, 95)));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 300.0)},
                           {AMREX_D_DECL(2.0, 2.0, 1300.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(1, 1, 0)};
    MOSTAverageFields fields(Geometry(domain, &real_box, 0, is_periodic.data()));
    const auto& geom = fields.geom;
    const Real dz = geom.CellSize(2);
    const Orientation zlo(Direction::z, Orientation::low);

    for (int m = 0; m < 6; ++m) {
        const std::string prefix = "unit_most_raised_zref_" + std::to_string(m);
        ScopedMOSTParams params(prefix.c_str());
        params.add_zref(geom.ProbLo(2) + (static_cast<Real>(m) + myhalf) * dz);
        MOSTAverage averages(zlo, Vector<Geometry>{geom}, false, prefix,
                             MeshType::ConstantDz, TerrainType::None,
                             Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        const Real expected_zref = (static_cast<Real>(m) + myhalf) * dz;
        EXPECT_EQ(averages.get_k_indices(0)->min(0), m) << "m=" << m;
        EXPECT_EQ(averages.get_k_indices(0)->max(0), m) << "m=" << m;
        EXPECT_NEAR(averages.get_zref(0)->min(0), expected_zref, tolerance(expected_zref))
            << "m=" << m;
    }
}

// Motivation: a cell face typed as an absolute z on a raised base (prob_lo + m dz, with
// dz = 1000/96) belongs to the cell below it, m - 1, also where subtracting prob_lo rounds
// it just above the face.
TEST(MOSTAverage, ZloGivenZrefOnARaisedBaseFaceSelectsTheCellBelow)
{
    const Box domain(IntVect(0), IntVect(AMREX_D_DECL(1, 1, 95)));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 300.0)},
                           {AMREX_D_DECL(2.0, 2.0, 1300.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(1, 1, 0)};
    MOSTAverageFields fields(Geometry(domain, &real_box, 0, is_periodic.data()));
    const auto& geom = fields.geom;
    const Real dz = geom.CellSize(2);
    const Orientation zlo(Direction::z, Orientation::low);

    for (int m = 1; m < 8; ++m) {
        const std::string prefix = "unit_most_raised_face_" + std::to_string(m);
        ScopedMOSTParams params(prefix.c_str());
        params.add_zref(geom.ProbLo(2) + static_cast<Real>(m) * dz);
        MOSTAverage averages(zlo, Vector<Geometry>{geom}, false, prefix,
                             MeshType::ConstantDz, TerrainType::None,
                             Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        const Real expected_zref = (static_cast<Real>(m) - myhalf) * dz;
        EXPECT_EQ(averages.get_k_indices(0)->min(0), m - 1) << "m=" << m;
        EXPECT_EQ(averages.get_k_indices(0)->max(0), m - 1) << "m=" << m;
        EXPECT_NEAR(averages.get_zref(0)->min(0), expected_zref, tolerance(expected_zref))
            << "m=" << m;
    }
}

// Motivation: on a refined level the default reference and the height of a given
// erf.most.k_arr_in are this level's own cells, as on a terrain-fitted mesh; level 0's
// first-cell height on every level made the fluxes mix two heights (#5707). Level 1 is
// refined by 4, where level 0's first-cell center (2 dz1) is a face of level 1 and took its
// second cell; with a ratio of 2 it lands in the first cell either way. Level 1 must store
// a quarter of level 0's heights, on constant-dz and stretched meshes alike.
TEST(MOSTAverage, RefinedLevelUsesItsOwnCells)
{
    const Box domain0(IntVect(0), IntVect(AMREX_D_DECL(1, 1, 7)));
    const Box domain1(IntVect(0), IntVect(AMREX_D_DECL(7, 7, 31)));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(8.0, 8.0, 32.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(1, 1, 0)};
    const Geometry geom0(domain0, &real_box, 0, is_periodic.data());
    const Geometry geom1(domain1, &real_box, 0, is_periodic.data());
    MOSTAverageFields fields0(geom0);
    MOSTAverageFields fields1(geom1);
    const Real dz0 = geom0.CellSize(2);
    const Real dz1 = geom1.CellSize(2);
    Vector<Vector<Real>> zlevels(2);
    for (int lev = 0; lev < 2; ++lev) {
        const int nz = (lev == 0 ? geom0 : geom1).Domain().length(2);
        const Real dz = (lev == 0) ? dz0 : dz1;
        zlevels[lev].resize(nz + 1);
        for (int k = 0; k <= nz; ++k) { zlevels[lev][k] = static_cast<Real>(k) * dz; }
    }
    const Orientation zlo(Direction::z, Orientation::low);

    for (const bool stretched : {false, true}) {
        for (const bool use_k : {false, true}) {
            const std::string prefix = std::string("unit_most_refined_") +
                (stretched ? "stretched_" : "uniform_") + (use_k ? "k" : "default");
            ScopedMOSTParams params(prefix.c_str());
            if (use_k) {
                ParmParse pp(prefix);
                pp.addarr("most.k_arr_in", Vector<int>{1, 1});
            }
            MOSTAverage averages(zlo, Vector<Geometry>{geom0, geom1}, false, prefix,
                                 stretched ? MeshType::StretchedDz : MeshType::ConstantDz,
                                 TerrainType::None,
                                 stretched ? zlevels : Vector<Vector<Real>>{});
            averages.make_MOSTAverage_at_level(
                0, fields0.vars_old, fields0.theta, fields0.qv,
                fields0.qr, fields0.z_phys_nd);
            averages.make_MOSTAverage_at_level(
                1, fields1.vars_old, fields1.theta, fields1.qv,
                fields1.qr, fields1.z_phys_nd);
            const int k = use_k ? 1 : 0;
            for (int lev = 0; lev < 2; ++lev) {
                const Real expected_zref = (static_cast<Real>(k) + myhalf) * (lev == 0 ? dz0 : dz1);
                EXPECT_EQ(averages.get_k_indices(lev)->min(0), k)
                    << prefix << ", level " << lev;
                EXPECT_NEAR(averages.get_zref(lev)->min(0), expected_zref, tolerance(expected_zref))
                    << prefix << ", level " << lev;
                EXPECT_NEAR(averages.get_zref(lev)->max(0), expected_zref, tolerance(expected_zref))
                    << prefix << ", level " << lev;
            }
        }
    }
}

// Motivation: erf.most.zref and erf.most.k_arr_in together stop on a terrain-fitted mesh;
// a constant-dz or stretched mesh used zref and dropped k_arr_in without a word (#5717).
TEST(MOSTAverage, ZrefAndKArrInTogetherStop)
{
    MOSTAverageFields fields(make_terrain_geometry());
    const auto& geom = fields.geom;
    const int nz = geom.Domain().length(2);
    Vector<Real> zlevels(nz + 1);
    for (int k = 0; k <= nz; ++k) {
        zlevels[k] = geom.ProbLo(2) + static_cast<Real>(k) * geom.CellSize(2);
    }
    const bool saved = amrex::system::throw_exception;
    amrex::system::throw_exception = true;
    for (const bool stretched : {false, true}) {
        const std::string prefix = std::string("unit_most_zref_and_k_") + (stretched ? "stretched" : "uniform");
        ScopedMOSTParams params(prefix.c_str());
        params.add_zref(geom.ProbLo(2) + Real(1.5) * geom.CellSize(2));
        params.add_k_index(1);
        MOSTAverage averages(Orientation(Direction::z, Orientation::low), Vector<Geometry>{geom}, false,
                             prefix, stretched ? MeshType::StretchedDz : MeshType::ConstantDz,
                             TerrainType::None,
                             stretched ? Vector<Vector<Real>>{zlevels} : Vector<Vector<Real>>{});
        std::string message;
        try {
            averages.make_MOSTAverage_at_level(0, fields.vars_old, fields.theta, fields.qv,
                                               fields.qr, fields.z_phys_nd);
        } catch (const std::runtime_error& e) {
            message = e.what();
        }
        EXPECT_NE(message.find("not both"), std::string::npos) << prefix << ": " << message;
    }
    amrex::system::throw_exception = saved;
}

// Motivation: a reference above the top of the boxes on the surface was skipped by the
// plane average, which then averaged fewer columns than it divides by, and read past the
// wall box by the region average (#5718). It must stop at start-up, while a reference the
// boxes hold, also in an upper box of boxes chopped in z for the plane average, and the
// default first cell must not.
TEST(MOSTAverage, ReferenceAboveTheSurfaceBoxesStops)
{
    const Box domain(IntVect(0), IntVect(AMREX_D_DECL(1, 1, 7)));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(2.0, 2.0, 8.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(1, 1, 0)};
    const Geometry geom(domain, &real_box, 0, is_periodic.data());
    const Orientation zlo(Direction::z, Orientation::low);

    BoxList chopped;
    chopped.push_back(Box(IntVect(0), IntVect(AMREX_D_DECL(1, 1, 3))));
    chopped.push_back(Box(IntVect(AMREX_D_DECL(0, 0, 4)), IntVect(AMREX_D_DECL(1, 1, 7))));
    const BoxArray chopped_ba(chopped);
    const BoxArray partial_ba(Box(IntVect(0), IntVect(AMREX_D_DECL(1, 1, 3))));

    struct Case { const char* name; const BoxArray* ba; int policy; Real zref; bool stops; };
    const std::array<Case, 6> cases{{
        {"plane_chopped_upper_box", &chopped_ba, 0, Real(5.5), false},
        {"region_chopped_upper_box", &chopped_ba, 1, Real(6.5), true},
        {"region_chopped_ghost_cell", &chopped_ba, 1, Real(3.5), false},
        {"plane_partial_above", &partial_ba, 0, Real(5.5), true},
        {"plane_partial_inside", &partial_ba, 0, Real(2.5), false},
        {"plane_partial_default", &partial_ba, 0, Real(-1.0), false}
    }};

    const bool saved = amrex::system::throw_exception;
    amrex::system::throw_exception = true;
    for (const auto& c : cases) {
        const std::string prefix = std::string("unit_most_extent_") + c.name;
        ScopedMOSTParams params(prefix.c_str(), c.policy);
        if (c.zref > zero) { params.add_zref(c.zref); }
        MOSTAverageFields fields(geom, *c.ba);
        MOSTAverage averages(zlo, Vector<Geometry>{geom}, false, prefix,
                             MeshType::ConstantDz, TerrainType::None,
                             Vector<Vector<Real>>{});
        if (c.stops) {
            std::string message;
            try {
                averages.make_MOSTAverage_at_level(0, fields.vars_old, fields.theta, fields.qv,
                                                   fields.qr, fields.z_phys_nd);
            } catch (const std::runtime_error& e) {
                message = e.what();
            }
            EXPECT_NE(message.find("lies above the top of boxes"), std::string::npos)
                << c.name << ": " << message;
        } else {
            EXPECT_NO_THROW(averages.make_MOSTAverage_at_level(
                                0, fields.vars_old, fields.theta, fields.qv,
                                fields.qr, fields.z_phys_nd)) << c.name;
        }
    }
    amrex::system::throw_exception = saved;
}

// Motivation: the high z face of a stretched mesh measures a given erf.most.zref and
// erf.most.k_arr_in from the top of the column. With the levels starting at z = 30 the
// distances were taken from the absolute top, 30 m too far (zref 1.5 m was out of the
// mesh; k_arr_in = 1 stored 31.5 m).
TEST(MOSTAverage, StretchedZhiGivenZrefAndKAreWallRelative)
{
    MOSTAverageFields fields(make_terrain_geometry());
    const auto& geom = fields.geom;
    const int nz = geom.Domain().length(2);
    const Real dz = geom.CellSize(2);
    Vector<Real> zlevels(nz + 1);
    for (int k = 0; k <= nz; ++k) {
        zlevels[k] = geom.ProbLo(2) + static_cast<Real>(k) * dz;
    }
    const Orientation zhi(Direction::z, Orientation::high);

    for (const bool use_zref : {true, false}) {
        const std::string prefix = std::string("unit_most_stretched_zhi_") + (use_zref ? "zref" : "k");
        ScopedMOSTParams params(prefix.c_str());
        if (use_zref) {
            params.add_zref(Real(1.5) * dz);
        } else {
            params.add_k_index(1);
        }
        MOSTAverage averages(zhi, Vector<Geometry>{geom}, false, prefix,
                             MeshType::StretchedDz, TerrainType::None,
                             Vector<Vector<Real>>{zlevels});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        const Real expected_zref = Real(1.5) * dz;
        EXPECT_NEAR(averages.get_zref(0)->min(0), expected_zref, tolerance(expected_zref))
            << "zref=" << use_zref;
        EXPECT_EQ(averages.get_k_indices(0)->min(0), nz - 2) << "zref=" << use_zref;
    }
}

// Motivation: a lateral plane must be selected per tile.  Testing a grid
// deeper than the default y tile size catches summing the same plane once for
// every y tile in the grid.
TEST(MOSTAverage, PlaneAverageIsIndependentOfLateralTiling)
{
    ScopedMFIterTileSize tile_size(IntVect(AMREX_D_DECL(1024, 4, 1024)));
    MOSTAverageFields fields(make_tiled_geometry());
    const auto& geom = fields.geom;
    const auto expected = expected_average_values();

    for (const auto face : {
             Orientation(Direction::y, Orientation::low),
             Orientation(Direction::y, Orientation::high)}) {
        const std::string prefix = face.isLow()
            ? "unit_most_tiled_plane_ylo"
            : "unit_most_tiled_plane_yhi";
        ScopedMOSTParams params(prefix.c_str());
        MOSTAverage averages(face, Vector<Geometry>{geom}, false, prefix,
                              MeshType::ConstantDz, TerrainType::None,
                              Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        averages.compute_averages(0);
        Gpu::streamSynchronize();

        const auto plane_average = averages.get_plane_average(0);
        ASSERT_GE(plane_average.size(), expected.size());
        for (std::size_t comp = 0; comp < expected.size(); ++comp) {
            EXPECT_NEAR(plane_average[comp], expected[comp], tolerance(expected[comp]))
                << "high=" << !face.isLow() << ", component=" << comp;
        }
    }
}

// Motivation: region averages consume periodic tangential ghost values on all
// face orientations. The collapsed wall-normal periodicity must not suppress
// copies in the remaining periodic directions.
TEST(MOSTAverage, PeriodicTangentialGhostsAreFilledForRegionAverages)
{
    for (const auto& face : all_faces()) {
        SCOPED_TRACE(std::string("direction=") +
                     std::to_string(face.coordDir()) +
                     ", high=" + std::to_string(!face.isLow()));
        MOSTAverageFields fields(make_tangential_periodic_geometry(face.coordDir()));
        const auto& geom = fields.geom;
        initialize_periodic_test_fields(*fields.theta, *fields.qv);

        const std::string prefix = "unit_most_periodic_tangential_" +
            std::to_string(face.coordDir()) + (face.isLow() ? "_lo" : "_hi");
        ScopedMOSTParams params(prefix.c_str(), 1, 0);
        MOSTAverage averages(face, Vector<Geometry>{geom}, false, prefix,
                              MeshType::ConstantDz, TerrainType::None,
                              Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        averages.compute_averages(0);
        Gpu::streamSynchronize();

        const std::array<int, 2> tangent_dirs = face.coordDir() == 2
            ? std::array<int, 2>{0, 1}
            : (face.coordDir() == 0
                ? std::array<int, 2>{1, -1}
                : std::array<int, 2>{0, -1});
        const int n_tangential = face.coordDir() == 2 ? 2 : 1;
        for (int n = 0; n < n_tangential; ++n) {
            const int tangent_dir = tangent_dirs[n];
            expect_periodic_copy(*averages.get_average(0, 3), geom, face,
                                 tangent_dir, "temperature");
            expect_periodic_copy(*averages.get_average(0, 5), geom, face,
                                 tangent_dir, "virtual temperature");
            expect_periodic_copy(*averages.get_average(0, 6), geom, face,
                                 tangent_dir, "tangential speed");
        }
    }
}

// Motivation: both averaging policies must use the same face-aware reference
// setup. Exercise the explicit zref and k_arr_in branches for every Cartesian
// low/high face.
TEST(MOSTAverage, BothPoliciesSupportKAndZrefOnEveryWall)
{
    const Real requested_distance = Real(4.0);
    const auto faces = all_faces();

    for (const int policy : {0, 1}) {
        for (const bool use_zref : {true, false}) {
            for (std::size_t face_index = 0; face_index < faces.size(); ++face_index) {
                MOSTAverageFields fields;
                const auto& geom = fields.geom;
                const auto& domain = fields.domain;
                const auto& face = faces[face_index];
                const int dir = face.coordDir();
                const Real dz = geom.CellSize(dir);
                const bool zlo_absolute = (dir == 2 && face.isLow());
                const Real requested_zref = zlo_absolute
                    ? geom.ProbLo(dir) + requested_distance
                    : requested_distance;
                // k_arr_in is wall-relative except for the intentional zlo
                // absolute-index convention.
                const int requested_k = zlo_absolute
                    ? domain.smallEnd(dir) + 1
                    : 1;
                const std::string prefix =
                    "unit_most_policy_" + std::to_string(policy) + "_" +
                    (use_zref ? "zref_" : "k_") +
                    std::to_string(face_index);
                ScopedMOSTParams params(prefix.c_str(), policy, 0);
                if (use_zref) {
                    params.add_zref(requested_zref);
                } else {
                    params.add_k_index(requested_k);
                }

                MOSTAverage averages(face, Vector<Geometry>{geom}, false,
                                      prefix, MeshType::ConstantDz,
                                      TerrainType::None,
                                      Vector<Vector<Real>>{});
                averages.make_MOSTAverage_at_level(
                    0, fields.vars_old, fields.theta, fields.qv,
                    fields.qr, fields.z_phys_nd);

                int wall_offset;
                int expected_index;
                if (use_zref) {
                    // The cell that holds the requested distance, as on a
                    // terrain-fitted mesh; on a face (x and z here) ceil() - 1 keeps the
                    // cell nearer the wall
                    wall_offset = static_cast<int>(
                        std::ceil((zlo_absolute
                            ? requested_zref - geom.ProbLo(dir)
                            : requested_zref) / dz)) - 1;
                    expected_index = face.isLow()
                        ? domain.smallEnd(dir) + wall_offset
                        : domain.bigEnd(dir) - wall_offset;
                } else {
                    wall_offset = zlo_absolute
                        ? requested_k - domain.smallEnd(dir)
                        : requested_k;
                    expected_index = zlo_absolute
                        ? requested_k
                        : (face.isLow()
                            ? domain.smallEnd(dir) + wall_offset
                            : domain.bigEnd(dir) - wall_offset);
                }
                const Real expected_wall_distance =
                    (static_cast<Real>(wall_offset) + myhalf) * dz;
                // Inputs on z-low are absolute (zref a z, k_arr_in an index), but the
                // stored reference height is the distance from the wall on every face
                const Real expected_zref = expected_wall_distance;
                EXPECT_EQ(averages.get_k_indices(0)->min(0), expected_index)
                    << "policy=" << policy << ", zref=" << use_zref
                    << ", direction=" << dir << ", high=" << !face.isLow();
                EXPECT_EQ(averages.get_k_indices(0)->max(0), expected_index)
                    << "policy=" << policy << ", zref=" << use_zref
                    << ", direction=" << dir << ", high=" << !face.isLow();
                EXPECT_NEAR(averages.get_zref(0)->min(0), expected_zref,
                            tolerance(expected_zref))
                    << "policy=" << policy << ", zref=" << use_zref
                    << ", direction=" << dir << ", high=" << !face.isLow();
                EXPECT_NEAR(averages.get_zref(0)->max(0), expected_zref,
                            tolerance(expected_zref))
                    << "policy=" << policy << ", zref=" << use_zref
                    << ", direction=" << dir << ", high=" << !face.isLow();

                averages.compute_averages(0);
                Gpu::streamSynchronize();
                const auto expected = expected_average_values();
                for (std::size_t comp = 0; comp < 7; ++comp) {
                    const Real actual =
                        averages.get_average(0, static_cast<int>(comp))->min(0);
                    EXPECT_NEAR(actual, expected[comp], tolerance(expected[comp]))
                        << "policy=" << policy << ", zref=" << use_zref
                        << ", direction=" << dir << ", high=" << !face.isLow()
                        << ", component=" << comp;
                }

                if (dir < 2) {
                    const Real expected_xz =
                        std::sqrt(test_u*test_u + test_w*test_w);
                    const Real expected_yz =
                        std::sqrt(test_v*test_v + test_w*test_w);
                    EXPECT_NEAR(averages.get_average(0, 7)->min(0),
                                expected_xz, tolerance(expected_xz))
                        << "policy=" << policy << ", zref=" << use_zref
                        << ", direction=" << dir << ", high=" << !face.isLow();
                    EXPECT_NEAR(averages.get_average(0, 8)->min(0),
                                expected_yz, tolerance(expected_yz))
                        << "policy=" << policy << ", zref=" << use_zref
                        << ", direction=" << dir << ", high=" << !face.isLow();
                }
            }
        }
    }
}

// Motivation: set_k_indices_N is the fallback path for non-terrain meshes and
// must apply the same low/high wall conventions on every Cartesian face.
TEST(MOSTAverage, NonTerrainKIndicesAreSetOnEveryWall)
{
    MOSTAverageFields fields;
    const auto& geom = fields.geom;
    const auto& domain = fields.domain;
    const Real requested_distance = Real(4.0);
    const auto faces = all_faces();

    for (std::size_t face_index = 0; face_index < faces.size(); ++face_index) {
        const auto& face = faces[face_index];
        const int dir = face.coordDir();
        const Real dz = geom.CellSize(dir);
        const bool zlo_absolute = (dir == 2 && face.isLow());
        const Real requested_zref = zlo_absolute
            ? geom.ProbLo(dir) + requested_distance
            : requested_distance;
        const std::string prefix =
            "unit_most_nonterrain_k_indices_" + std::to_string(face_index);
        ScopedMOSTParams params(prefix.c_str());
        params.add_zref(requested_zref);

        MOSTAverage averages(face, Vector<Geometry>{geom}, false, prefix,
                             MeshType::ConstantDz, TerrainType::None,
                             Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        Gpu::streamSynchronize();

        // The cell that holds the requested distance, as on a terrain-fitted
        // mesh (TerrainKIndicesAreSetOnEveryWall); on a face (x and z here)
        // ceil() - 1 keeps the cell nearer the wall
        const int wall_offset = static_cast<int>(
            std::ceil(requested_distance / dz)) - 1;
        const int expected_index = face.isLow()
            ? domain.smallEnd(dir) + wall_offset
            : domain.bigEnd(dir) - wall_offset;
        // The z-low input is an absolute z, the stored height is above the wall
        const Real expected_zref =
            (static_cast<Real>(wall_offset) + myhalf) * dz;

        const auto* k_indices = averages.get_k_indices(0);
        EXPECT_EQ(k_indices->min(0), expected_index)
            << "direction=" << dir << ", high=" << !face.isLow();
        EXPECT_EQ(k_indices->max(0), expected_index)
            << "direction=" << dir << ", high=" << !face.isLow();

        const auto* zref = averages.get_zref(0);
        EXPECT_NEAR(zref->min(0), expected_zref, tolerance(expected_zref))
            << "direction=" << dir << ", high=" << !face.isLow();
        EXPECT_NEAR(zref->max(0), expected_zref, tolerance(expected_zref))
            << "direction=" << dir << ", high=" << !face.isLow();
    }
}

// Motivation: set_k_indices_T must select the cell containing the requested
// wall-relative reference point on every Cartesian face.  Lateral terrain
// faces use the wall-normal path, while the z faces search the nodal terrain
// heights directly.
TEST(MOSTAverage, TerrainKIndicesAreSetOnEveryWall)
{
    const Geometry geom = make_terrain_geometry();
    const Box domain = geom.Domain();
    const Real requested_distance = Real(1.5);
    const auto faces = all_faces();

    for (std::size_t face_index = 0; face_index < faces.size(); ++face_index) {
        MOSTAverageFields fields(geom);
        const auto& face = faces[face_index];
        const std::string prefix =
            "unit_most_terrain_k_indices_" + std::to_string(face_index);
        ScopedMOSTParams params(prefix.c_str(), 0, 0);
        params.add_zref(requested_distance);

        BoxArray ba_nd(fields.ba);
        ba_nd.surroundingNodes();
        auto z_phys_nd = std::make_unique<MultiFab>(ba_nd, fields.dm, 1, 1);
        initialize_uniform_terrain_height(*z_phys_nd, geom);

        MOSTAverage averages(face, Vector<Geometry>{geom}, false, prefix,
                              MeshType::ConstantDz,
                              TerrainType::StaticFittedMesh,
                              Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, z_phys_nd);
        Gpu::streamSynchronize();

        const int dir = face.coordDir();
        const int wall_offset = static_cast<int>(
            std::floor(requested_distance / geom.CellSize(dir) - myhalf));
        const int expected_index = face.isLow()
            ? domain.smallEnd(dir) + wall_offset
            : domain.bigEnd(dir) - wall_offset;
        const auto* k_indices = averages.get_k_indices(0);
        EXPECT_EQ(k_indices->min(0), expected_index)
            << "direction=" << dir << ", high=" << !face.isLow();
        EXPECT_EQ(k_indices->max(0), expected_index)
            << "direction=" << dir << ", high=" << !face.isLow();

        const auto* zref = averages.get_zref(0);
        EXPECT_NEAR(zref->min(0), requested_distance,
                    tolerance(requested_distance))
            << "direction=" << dir << ", high=" << !face.isLow();
        EXPECT_NEAR(zref->max(0), requested_distance,
                    tolerance(requested_distance))
            << "direction=" << dir << ", high=" << !face.isLow();
    }
}

// Motivation: terrain k-indices are consumed by both averaging policies on
// every face.  Vary the scalar along the face normal so sampling a neighboring
// cell is observable for x, y, and z low/high faces.
TEST(MOSTAverage, TerrainKIndexDrivesBothAveragingPoliciesOnEveryWall)
{
    const Geometry geom = make_terrain_geometry();
    const Box domain = geom.Domain();
    const Real requested_distance = Real(1.5);
    const auto faces = all_faces();

    for (std::size_t face_index = 0; face_index < faces.size(); ++face_index) {
        const auto& face = faces[face_index];
        const int dir = face.coordDir();
        const int wall_offset = static_cast<int>(
            std::floor(requested_distance / geom.CellSize(dir) - myhalf));
        const int expected_index = face.isLow()
            ? domain.smallEnd(dir) + wall_offset
            : domain.bigEnd(dir) - wall_offset;
        const Real expected_theta = Real(100.0) + Real(10.0) * expected_index;

        for (const int policy : {0, 1}) {
            MOSTAverageFields fields(geom);
            initialize_terrain_test_field(*fields.theta, dir);

            const std::string prefix =
                "unit_most_terrain_average_" + std::to_string(face_index) +
                "_" + std::to_string(policy);
            ScopedMOSTParams params(prefix.c_str(), policy, 0);
            params.add_zref(requested_distance);

            BoxArray ba_nd(fields.ba);
            ba_nd.surroundingNodes();
            auto z_phys_nd = std::make_unique<MultiFab>(ba_nd, fields.dm, 1, 1);
            initialize_uniform_terrain_height(*z_phys_nd, geom);

            MOSTAverage averages(face, Vector<Geometry>{geom}, false, prefix,
                                  MeshType::ConstantDz,
                                  TerrainType::StaticFittedMesh,
                                  Vector<Vector<Real>>{});
            averages.make_MOSTAverage_at_level(
                0, fields.vars_old, fields.theta, fields.qv,
                fields.qr, z_phys_nd);
            Gpu::streamSynchronize();

            const auto* k_indices = averages.get_k_indices(0);
            EXPECT_EQ(k_indices->min(0), expected_index)
                << "policy=" << policy << ", direction=" << dir
                << ", high=" << !face.isLow();
            EXPECT_EQ(k_indices->max(0), expected_index)
                << "policy=" << policy << ", direction=" << dir
                << ", high=" << !face.isLow();

            averages.compute_averages(0);
            Gpu::streamSynchronize();
            if (policy == 0) {
                const auto plane_average = averages.get_plane_average(0);
                ASSERT_GE(plane_average.size(), static_cast<std::size_t>(4));
                EXPECT_NEAR(plane_average[3], expected_theta,
                            tolerance(expected_theta))
                    << "direction=" << dir << ", high=" << !face.isLow();
            } else {
                EXPECT_NEAR(averages.get_average(0, 3)->min(0), expected_theta,
                            tolerance(expected_theta))
                    << "direction=" << dir << ", high=" << !face.isLow();
            }
        }
    }
}

// Motivation: with erf.most.zref above the first cell the surface layer reads the
// instantaneous wind and theta at the reference cell (get_reference_sample()), so that the
// Moeng fluxes take every input at one height (erf-model/ERF#5707). Without zref the
// reference is the wall-adjacent cell and no sample is made. With the local policy, radius
// 0 and no time filter the averages already are the samples; with the plane policy the
// samples are their own fields.
TEST(MOSTAverage, ReferenceSampleIsTheReferenceCell)
{
    MOSTAverageFields fields;
    const auto& geom = fields.geom;
    const auto& domain = fields.domain;
    // Fields that vary with k, so that the sample tells which cell it read
    set_field_by_k(fields.xvel, test_u, Real(1.0));
    set_field_by_k(fields.yvel, test_v, Real(0.5));
    set_field_by_k(*fields.theta, test_theta, Real(10.0));
    Gpu::streamSynchronize();

    const Orientation zlo(Direction::z, Orientation::low);
    const Real dz = geom.CellSize(2);
    // An absolute z on zlo: 2.5 cells above the ground, in the third cell
    const Real zref = geom.ProbLo(2) + Real(2.5) * dz;
    const int k_ref = domain.smallEnd(2) + 2;

    struct Case { const char* prefix; int policy; bool use_zref; };
    for (const Case& c : {Case{"unit_most_sample_default", 1, false},
                          Case{"unit_most_sample_local",   1, true},
                          Case{"unit_most_sample_plane",   0, true}}) {
        SCOPED_TRACE(c.prefix);
        ScopedMOSTParams params(c.prefix, c.policy, 0);
        if (c.use_zref) { params.add_zref(zref); }
        MOSTAverage averages(zlo, Vector<Geometry>{geom}, false, c.prefix,
                             MeshType::ConstantDz, TerrainType::None,
                             Vector<Vector<Real>>{});
        averages.make_MOSTAverage_at_level(
            0, fields.vars_old, fields.theta, fields.qv,
            fields.qr, fields.z_phys_nd);
        averages.compute_averages(0);
        Gpu::streamSynchronize();

        if (!c.use_zref) {
            EXPECT_EQ(averages.get_reference_sample(0, 0), nullptr);
            continue;
        }
        EXPECT_EQ(averages.get_k_indices(0)->min(0), k_ref);
        ASSERT_NE(averages.get_reference_sample(0, 0), nullptr);
        if (c.policy == 1) {
            EXPECT_EQ(averages.get_reference_sample(0, 3), averages.get_average(0, 3));
        } else {
            EXPECT_NE(averages.get_reference_sample(0, 3), averages.get_average(0, 3));
        }
        const Real u_ref = test_u + static_cast<Real>(k_ref);
        const Real v_ref = test_v + Real(0.5) * static_cast<Real>(k_ref);
        const Real t_ref = test_theta + Real(10.0) * static_cast<Real>(k_ref);
        const std::array<std::pair<int, Real>, 3> checks{{{0, u_ref}, {1, v_ref}, {3, t_ref}}};
        for (const auto& [comp, expected] : checks) {
            const MultiFab& sample = *averages.get_reference_sample(0, comp);
            EXPECT_NEAR(sample.min(0), expected, tolerance(expected)) << "component=" << comp;
            EXPECT_NEAR(sample.max(0), expected, tolerance(expected)) << "component=" << comp;
        }
    }
}

// Motivation: with the plane policy and the level split in z, a reference above the boxes on
// the surface is allowed (validate_vertical_reference_extent()), but the samples were read in
// the surface boxes, past their top: the result depended on the box layout
// (erf-model/ERF#5726). The samples must be the values at the reference cell of each column.
TEST(MOSTAverage, ReferenceSampleInAnUpperBoxIsTheReferenceCell)
{
    const Box domain(IntVect(0), IntVect(AMREX_D_DECL(3, 3, 7)));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(4.0, 4.0, 8.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(1, 1, 0)};
    const Geometry geom(domain, &real_box, 0, is_periodic.data());
    const Orientation zlo(Direction::z, Orientation::low);

    // Four columns of boxes, each split in z at k = 4
    BoxList chopped;
    for (int jb = 0; jb < 2; ++jb) {
        for (int ib = 0; ib < 2; ++ib) {
            for (int kb = 0; kb < 2; ++kb) {
                chopped.push_back(Box(IntVect(AMREX_D_DECL(2*ib, 2*jb, 4*kb)),
                                      IntVect(AMREX_D_DECL(2*ib+1, 2*jb+1, 4*kb+3))));
            }
        }
    }
    MOSTAverageFields fields(geom, BoxArray(chopped));

    // Fields that vary in every direction, so that the sample tells which cell it read
    set_field_periodic_ijk(fields.xvel, test_u);
    set_field_periodic_ijk(fields.yvel, test_v);
    set_field_periodic_ijk(*fields.theta, test_theta);
    Gpu::streamSynchronize();

    const char* prefix = "unit_most_sample_plane_upper_box";
    ScopedMOSTParams params(prefix, 0);
    params.add_zref(Real(5.5));
    const int k_ref = 5;
    MOSTAverage averages(zlo, Vector<Geometry>{geom}, false, prefix,
                         MeshType::ConstantDz, TerrainType::None,
                         Vector<Vector<Real>>{});
    averages.make_MOSTAverage_at_level(0, fields.vars_old, fields.theta, fields.qv,
                                       fields.qr, fields.z_phys_nd);
    averages.compute_averages(0);
    Gpu::streamSynchronize();

    EXPECT_EQ(averages.get_k_indices(0)->min(0), k_ref);
    const std::array<std::pair<int, Real>, 3> checks{{{0, test_u}, {1, test_v}, {3, test_theta}}};
    for (const auto& [comp, base] : checks) {
        const MultiFab* sample = averages.get_reference_sample(0, comp);
        ASSERT_NE(sample, nullptr);
        EXPECT_LE(max_error_from_periodic_ij(*sample, base, k_ref), tolerance(base))
            << "component=" << comp;
    }
}
