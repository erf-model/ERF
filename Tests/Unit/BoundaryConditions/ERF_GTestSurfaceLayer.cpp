#include "AMReX_Gpu.H"
#include "AMReX_iMultiFab.H"
#include "AMReX_MultiFab.H"
#include "AMReX_ParmParse.H"
#include "AMReX_Reduce.H"

#include "ERF_SurfaceLayer.H"
#include "ERF_SurfaceMoisture.H"
#include "ERF_BallBerry.H"
#include "ERF_CanopyAir.H"
#include "ERF_SkinMoistureFlux.H"
#include "ERF_Wstar.H"
#include "ERF_GTestSurfaceLayerCommon.H"

#include <gtest/gtest.h>

#include "../ERF_GTestAssertions.H"
#include "../ERF_GTestTempDir.H"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <initializer_list>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace amrex;
using erf_surface_layer_test::expected_qsat;
using erf_surface_layer_test::expected_surface_pressure;
using erf_surface_layer_test::qsat_tolerance;
using erf_surface_layer_test::stress_has_expected_sign;
using erf_surface_layer_test::stress_is_antisymmetric;
using erf_surface_layer_test::tau_sentinel;
using erf_surface_layer_test::test_rho;
using erf_surface_layer_test::test_rho_theta;
using erf_surface_layer_test::test_qv;
using erf_surface_layer_test::test_primitive_z_ng;
using erf_surface_layer_test::test_surface_temperature;
using erf_surface_layer_test::test_state_ng;
using erf_surface_layer_test::test_u;
using erf_surface_layer_test::test_v;
using erf_surface_layer_test::test_w;
using erf_surface_layer_test::test_velocity_ng;

namespace {

Geometry
make_geometry ()
{
    const Box domain(IntVect(2, 2, 2), IntVect(4, 4, 4));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(3.0, 3.0, 3.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(0, 0, 0)};
    return Geometry(domain, &real_box, 0, is_periodic.data());
}

Geometry
make_qsurf_geometry ()
{
    const Box domain(IntVect(0), IntVect(2));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(3.0, 3.0, 3.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(0, 0, 0)};
    return Geometry(domain, &real_box, 0, is_periodic.data());
}

BoxArray
make_qsurf_box_array (const Box& domain)
{
    BoxArray ba(domain);
    // Keep complete vertical columns while creating non-face FABs in both
    // lateral directions for the ownership contract.
    ba.maxSize(IntVect(AMREX_D_DECL(1, 1, 1024)));
    return ba;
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

BoxArray
collapse_z (const BoxArray& ba)
{
    BoxList boxes = ba.boxList();
    for (auto& box : boxes) {
        box.setRange(2, 0);
    }
    return BoxArray(std::move(boxes));
}

Real
mf_value (const MultiFab& mf, const IntVect& point)
{
    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    const Box point_box(point, point, mf.boxArray().ixType());
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box overlap = point_box & mfi.validbox();
        if (overlap.isEmpty()) { continue; }
        const auto array = mf.const_array(mfi);
        reduce_op.eval(overlap, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real>
            {
                return {array(i,j,k)};
            });
    }
    Gpu::streamSynchronize();
    return get<0>(reduce_data.value());
}

Real
single_value (const MultiFab& mf, const Box& box, int comp)
{
    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box overlap = box & mfi.validbox();
        if (overlap.isEmpty()) { continue; }
        const auto array = mf.const_array(mfi);
        reduce_op.eval(overlap, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real>
            {
                return {array(i,j,k,comp)};
            });
    }
    Gpu::streamSynchronize();
    return get<0>(reduce_data.value());
}

struct ScopedTestFile
{
    explicit ScopedTestFile (std::filesystem::path path_in)
        : path(std::move(path_in)) {}

    ~ScopedTestFile ()
    {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }

    std::filesystem::path path;
};

bool
is_changed (const Real value)
{
    return std::isfinite(value) && value != tau_sentinel;
}

struct MoengStressValues
{
    std::array<Real, AMREX_SPACEDIM> low_u{};
    std::array<Real, AMREX_SPACEDIM> high_u{};
    std::array<Real, AMREX_SPACEDIM> low_v{};
    std::array<Real, AMREX_SPACEDIM> high_v{};
};

MoengStressValues compute_moeng_stress_values ()
{
    const Geometry geom = make_geometry();
    const Box domain = geom.Domain();
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    constexpr int ng = 2;

    MultiFab cons(ba, dm, 3, ng);
    MultiFab xvel(BoxArray(surroundingNodes(domain, 0)), dm, 1, ng);
    MultiFab yvel(BoxArray(surroundingNodes(domain, 1)), dm, 1, ng);
    MultiFab zvel(BoxArray(surroundingNodes(domain, 2)), dm, 1, ng);
    MultiFab um(ba, dm, 1, ng);
    MultiFab vm(ba, dm, 1, ng);
    MultiFab wm(ba, dm, 1, ng);
    MultiFab umm(ba, dm, 1, ng);
    MultiFab ustar(ba, dm, 1, ng);
    MultiFab stress(ba, dm, 2, 0);

    cons.setVal(Real(1.0));
    xvel.setVal(Real(3.0));
    yvel.setVal(Real(4.0));
    zvel.setVal(Real(5.0));
    um.setVal(Real(3.0));
    vm.setVal(Real(4.0));
    wm.setVal(Real(5.0));
    umm.setVal(Real(6.4));
    ustar.setVal(Real(0.8));

    MoengStressValues values;
    for (const auto& face : all_faces()) {
        const moeng_flux flux(Real(0.1), face.isLow(),
                              domain.smallEnd(2), domain.bigEnd(2));
        const int dir = face.coordDir();
        int i = domain.smallEnd(0) + 1;
        int j = domain.smallEnd(1) + 1;
        int k = domain.smallEnd(2) + 1;
        const int normal_index = face.isLow()
            ? domain.smallEnd(dir) : domain.bigEnd(dir) + 1;
        if (dir == 0) { i = normal_index; }
        else if (dir == 1) { j = normal_index; }
        else { k = normal_index; }

        const auto cons_arr = cons[0].const_array();
        const auto xvel_arr = xvel[0].const_array();
        const auto yvel_arr = yvel[0].const_array();
        const auto zvel_arr = zvel[0].const_array();
        const auto um_arr = um[0].const_array();
        const auto vm_arr = vm[0].const_array();
        const auto wm_arr = wm[0].const_array();
        const auto umm_arr = umm[0].const_array();
        const auto ustar_arr = ustar[0].const_array();
        auto stress_arr = stress[0].array();
        const Box output_box(domain.smallEnd(), domain.smallEnd());
        ParallelFor(output_box, [=] AMREX_GPU_DEVICE (int oi, int oj, int ok)
        {
            stress_arr(oi,oj,ok,0) = flux.compute_u_flux(
                i, j, k, dir, cons_arr, xvel_arr, yvel_arr, zvel_arr,
                umm_arr, um_arr, vm_arr, wm_arr, ustar_arr);
            stress_arr(oi,oj,ok,1) = flux.compute_v_flux(
                i, j, k, dir, cons_arr, xvel_arr, yvel_arr, zvel_arr,
                umm_arr, um_arr, vm_arr, wm_arr, ustar_arr);
        });
        Gpu::streamSynchronize();
        const Real stress_u = single_value(stress, output_box, 0);
        const Real stress_v = single_value(stress, output_box, 1);
        if (face.isLow()) {
            values.low_u[dir] = stress_u;
            values.low_v[dir] = stress_v;
        } else {
            values.high_u[dir] = stress_u;
            values.high_v[dir] = stress_v;
        }
    }
    return values;
}

class ScopedSurfaceLayerParams
{
public:
    explicit ScopedSurfaceLayerParams (const char* prefix,
                                       std::string temp_key = "most.pot_surf_temp",
                                       const Real temp = Real(300.0))
        : m_pp(prefix), m_temp_key(std::move(temp_key))
    {
        m_pp.add("most.average_policy", 0);
        m_pp.add("most.z0", Real(0.1));
        m_pp.add(m_temp_key.c_str(), temp);
    }

    ~ScopedSurfaceLayerParams ()
    {
        m_pp.remove("most.average_policy");
        m_pp.remove("most.z0");
        m_pp.remove(m_temp_key.c_str());
    }

private:
    ParmParse m_pp;
    std::string m_temp_key;
};

// Makes amrex::Abort and the AMREX_ALWAYS_ASSERT family throw amrex::RuntimeError
// for the life of the object, so that a test can check a configuration is rejected.
class ScopedThrowOnAbort
{
public:
    ScopedThrowOnAbort () : m_saved(amrex::system::throw_exception)
    {
        amrex::system::throw_exception = true;
    }
    ~ScopedThrowOnAbort () { amrex::system::throw_exception = m_saved; }
    ScopedThrowOnAbort (const ScopedThrowOnAbort&) = delete;
    ScopedThrowOnAbort& operator= (const ScopedThrowOnAbort&) = delete;

private:
    bool m_saved;
};

// Expects f to abort with a message containing text, so that a configuration is shown
// to be rejected for the reason under test and not for some other one.
template <typename F>
void
expect_abort_mentioning (F&& f, const std::string& text)
{
    ScopedThrowOnAbort throw_on_abort;
    try {
        f();
        ADD_FAILURE() << "expected an abort mentioning \"" << text << "\"";
    } catch (const amrex::RuntimeError& e) {
        EXPECT_NE(std::string(e.what()).find(text), std::string::npos) << e.what();
    }
}

struct SurfaceLayerFields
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
    // The primitive qv of a moist layer, which keeps a pointer to it
    Vector<std::unique_ptr<MultiFab>> qv_prim = Vector<std::unique_ptr<MultiFab>>(1);
    std::unique_ptr<MultiFab> lsm_tsurf;
    std::unique_ptr<MultiFab> coupled_sst;
    std::unique_ptr<iMultiFab> coupled_valid;
    // Lower-boundary SST and TSK by time, passed to make_SurfaceLayer_at_level; empty
    // unless a test fills them
    Vector<std::unique_ptr<MultiFab>> sst_data;
    Vector<std::unique_ptr<MultiFab>> tsk_data;
    // Time of the last lower-boundary slice and the interval between slices [s]
    double final_low_time = 0.0;
    double low_time_interval = 0.0;
    // LSM fluxes by name (t_flux, q_flux, tau13, tau23), passed to
    // make_SurfaceLayer_at_level; empty unless a test fills them
    Vector<std::unique_ptr<MultiFab>> lsm_flux_data;
    Vector<std::string> lsm_flux_names;

    Vector<std::unique_ptr<iMultiFab>> lmask;
    std::unique_ptr<MultiFab> no_walldist;

    Vector<std::unique_ptr<MultiFab>> tau;
    MultiFab xheat_flux;
    MultiFab yheat_flux;
    MultiFab zheat_flux;

    Vector<MultiFab*> state;

    // grids, when given, need not cover the domain, as on a refined level
    explicit SurfaceLayerFields (const Geometry& geometry = make_geometry(),
                                 const bool split_lateral = false,
                                 const int ncons = RhoQ1_comp + 1,
                                 const BoxArray& grids = BoxArray())
        : geom(geometry),
          domain(geom.Domain()),
          ba(!grids.empty() ? grids
             : (split_lateral ? make_qsurf_box_array(domain) : BoxArray(domain))),
          dm(ba),
          cons(ba, dm, ncons, test_state_ng),
          xvel(convert(ba, IntVect(AMREX_D_DECL(1, 0, 0))), dm, 1,
               test_velocity_ng),
          yvel(convert(ba, IntVect(AMREX_D_DECL(0, 1, 0))), dm, 1,
               test_velocity_ng),
          zvel(convert(ba, IntVect(AMREX_D_DECL(0, 0, 1))), dm, 1,
               test_velocity_ng),
          theta(std::make_unique<MultiFab>(
              ba, dm, 1,
              IntVect(AMREX_D_DECL(test_state_ng, test_state_ng,
                                   test_primitive_z_ng)))),
          xheat_flux(convert(ba, IntVect(AMREX_D_DECL(1, 0, 0))), dm, 1, 1),
          yheat_flux(convert(ba, IntVect(AMREX_D_DECL(0, 1, 0))), dm, 1, 1),
          zheat_flux(convert(ba, IntVect(AMREX_D_DECL(0, 0, 1))), dm, 1, 1)
    {
        cons.setVal(Real(0.0));
        cons.setVal(test_rho, Rho_comp, 1);
        cons.setVal(test_rho_theta, RhoTheta_comp, 1);
        if (cons.nComp() > RhoQ1_comp) {
            cons.setVal(test_rho * test_qv, RhoQ1_comp, 1);
        }
        xvel.setVal(test_u);
        yvel.setVal(test_v);
        zvel.setVal(test_w);
        theta->setVal(test_surface_temperature);

        lmask.emplace_back(std::make_unique<iMultiFab>(
            collapse_z(ba), dm, 1,
            IntVect(AMREX_D_DECL(test_state_ng, test_state_ng, 0))));
        lmask[0]->setVal(1);

        tau.resize(9);
        const BoxArray ba12 = convert(ba, IntVect(1, 1, 0));
        const BoxArray ba13 = convert(ba, IntVect(1, 0, 1));
        const BoxArray ba23 = convert(ba, IntVect(0, 1, 1));
        tau[TauType::tau11] = std::make_unique<MultiFab>(ba, dm, 1, 1);
        tau[TauType::tau22] = std::make_unique<MultiFab>(ba, dm, 1, 1);
        tau[TauType::tau33] = std::make_unique<MultiFab>(ba, dm, 1, 1);
        tau[TauType::tau12] = std::make_unique<MultiFab>(ba12, dm, 1, 1);
        tau[TauType::tau13] = std::make_unique<MultiFab>(ba13, dm, 1, 1);
        tau[TauType::tau23] = std::make_unique<MultiFab>(ba23, dm, 1, 1);
        tau[TauType::tau21] = std::make_unique<MultiFab>(ba12, dm, 1, 1);
        tau[TauType::tau31] = std::make_unique<MultiFab>(ba13, dm, 1, 1);
        tau[TauType::tau32] = std::make_unique<MultiFab>(ba23, dm, 1, 1);

        state = {&cons, &xvel, &yvel, &zvel};
        reset_outputs();
    }

    void reset_outputs ()
    {
        for (auto& stress : tau) {
            stress->setVal(tau_sentinel);
        }
        xheat_flux.setVal(tau_sentinel);
        yheat_flux.setVal(tau_sentinel);
        zheat_flux.setVal(tau_sentinel);
        Gpu::streamSynchronize();
    }

    void set_varying_surface_temperature ()
    {
        for (MFIter mfi(*theta, false); mfi.isValid(); ++mfi) {
            const Box box = mfi.fabbox();
            auto theta_arr = theta->array(mfi);
            ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                theta_arr(i,j,k) = test_surface_temperature
                    + Real(0.25) * static_cast<Real>(i)
                    + Real(0.5) * static_cast<Real>(j);
            });
        }
        Gpu::streamSynchronize();
    }

    void set_surface_cell_pressure (const Real pressure, const Real qv = Real(0.0))
    {
        const Real rho_theta = (p_0 / R_d) *
            std::pow(pressure / p_0, Real(1.0) / Gamma) /
            (Real(1.0) + RvoRd * qv);
        for (MFIter mfi(cons, false); mfi.isValid(); ++mfi) {
            auto& fab = cons[mfi];
            fab.setVal<RunOn::Device>(test_rho, fab.box(), Rho_comp, 1);
            fab.setVal<RunOn::Device>(rho_theta, fab.box(), RhoTheta_comp, 1);
            if (fab.nComp() > RhoQ1_comp) {
                fab.setVal<RunOn::Device>(test_rho * qv, fab.box(), RhoQ1_comp, 1);
            }
        }
        Gpu::streamSynchronize();
    }

    std::unique_ptr<SurfaceLayer>
    prepare_layer (const Orientation face,
                   const GpuArray<int, AMREX_SPACEDIM*2>& active_faces,
                   const std::string& prefix,
                   const bool with_moisture = false,
                   const bool update_fluxes = true,
                   const std::string& lsm_name = "",
                   const Real lsm_value = Real(0.0),
                   const bool coupled_active = false,
                   const Real rdOcp = RdoCp,
                   const bool has_immersed_buildings = false,
                   const bool coupled_current = false)
    {
        bool rotate = false;
        Vector<Geometry> geoms{geom};
        Vector<std::unique_ptr<MultiFab>> no_qv(1);
        Vector<std::unique_ptr<MultiFab>> z_phys_nd(1);
        if (with_moisture) {
            qv_prim[0] = std::make_unique<MultiFab>(
                ba, dm, 1,
                IntVect(AMREX_D_DECL(test_state_ng, test_state_ng,
                                     test_primitive_z_ng)));
            qv_prim[0]->setVal(test_qv);
        }
        auto& qv = with_moisture ? qv_prim : no_qv;
        auto layer = std::make_unique<SurfaceLayer>(
            face, geoms, rotate, prefix, qv, z_phys_nd,
            Vector<Vector<Real>>{},
            MeshType::ConstantDz, TerrainType::None, TurbChoice{}, rdOcp,
            0.0, final_low_time, low_time_interval, Vector<const eb_*>{}, nullptr,
            has_immersed_buildings);
        layer->set_surface_layer_faces(active_faces);
        layer->set_coupled_current_active(coupled_current);
        if (coupled_active) {
            layer->set_coupled_sst_active(true);
            coupled_sst = std::make_unique<MultiFab>(
                collapse_z(ba), dm, 1,
                IntVect(AMREX_D_DECL(0, 0, 0)));
            coupled_sst->setVal(Real(290.0));
            coupled_valid = std::make_unique<iMultiFab>(
                collapse_z(ba), dm, 1,
                IntVect(AMREX_D_DECL(0, 0, 0)));
            coupled_valid->setVal(0);
        }

        std::unique_ptr<MultiFab> qr_prim;
        Vector<MultiFab*> lsm_data;
        Vector<std::string> lsm_names;
        if (!lsm_name.empty()) {
            lsm_tsurf = std::make_unique<MultiFab>(
                collapse_z(ba), dm, 1,
                IntVect(AMREX_D_DECL(test_state_ng, test_state_ng, 0)));
            lsm_tsurf->setVal(lsm_value);
            lsm_data.push_back(lsm_tsurf.get());
            lsm_names.push_back(lsm_name);
        }
        Vector<MultiFab*> lsm_flux;
        for (auto& mf : lsm_flux_data) { lsm_flux.push_back(mf.get()); }
        layer->make_SurfaceLayer_at_level(
            0, 1, state, theta, qv[0], qr_prim, z_phys_nd[0],
            nullptr, nullptr, nullptr, lsm_data, lsm_names,
            lsm_flux, lsm_flux_names, sst_data, tsk_data, lmask);
        if (coupled_active) {
            layer->update_coupled_sst_ptr(0, coupled_sst.get(), coupled_valid.get());
        }
        if (with_moisture) {
            layer->get_q_surf(0)->setVal(tau_sentinel);
        }
        if (update_fluxes) {
            layer->update_fluxes(0, 0.0, 0.0, cons, z_phys_nd[0],
                                 no_walldist, 20);
        }
        return layer;
    }

    void impose (SurfaceLayer& layer)
    {
        Vector<const MultiFab*> const_state{&cons, &xvel, &yvel, &zvel};
        layer.impose_SurfaceLayer_bcs(
            0, const_state, tau, &xheat_flux, &yheat_flux, &zheat_flux,
            nullptr, nullptr, nullptr, nullptr);
        Gpu::streamSynchronize();
    }
};

GpuArray<int, AMREX_SPACEDIM*2>
active_faces (std::initializer_list<Orientation> faces)
{
    GpuArray<int, AMREX_SPACEDIM*2> result{};
    for (const auto face : faces) {
        result[static_cast<int>(face)] = 1;
    }
    return result;
}

IntVect
face_point (const Box& domain, const Orientation face)
{
    IntVect point(domain.smallEnd());
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        if (dir == face.coordDir()) {
            point[dir] = face.isLow() ? domain.smallEnd(dir)
                                      : domain.bigEnd(dir) + 1;
        } else {
            point[dir] = domain.smallEnd(dir) + 1;
        }
    }
    return point;
}

Long check_qsurf_values (const SurfaceLayerFields& fields,
                         const MultiFab& qsurf,
                         const Orientation face,
                         const Real expected)
{
    Long selected_count = 0;
    for (MFIter mfi(qsurf, false); mfi.isValid(); ++mfi) {
        const Box& source = fields.ba[mfi.index()];
        const int dir = face.coordDir();
        const bool selected = face.isLow()
            ? source.smallEnd(dir) == fields.domain.smallEnd(dir)
            : source.bigEnd(dir) == fields.domain.bigEnd(dir);
        const Box& valid = mfi.validbox();
        const auto qsurf_arr = qsurf.const_array(mfi);
        ReduceOps<ReduceOpMin, ReduceOpMax> reduce_op;
        ReduceData<Real, Real> reduce_data(reduce_op);
        reduce_op.eval(valid, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k)
                -> GpuTuple<Real, Real>
            {
                const Real value = qsurf_arr(i,j,k);
                return {value, value};
            });
        Gpu::streamSynchronize();
        const auto qsurf_range = reduce_data.value();
        const Real qsurf_min = get<0>(qsurf_range);
        const Real qsurf_max = get<1>(qsurf_range);
        if (selected) {
            selected_count += static_cast<Long>(valid.numPts());
            ERF_EXPECT_NEAR(qsurf_min, expected, qsat_tolerance(expected));
            ERF_EXPECT_NEAR(qsurf_max, expected, qsat_tolerance(expected));
        } else {
            EXPECT_EQ(qsurf_min, tau_sentinel);
            EXPECT_EQ(qsurf_max, tau_sentinel);
        }
    }
    return selected_count;
}

// nvcc rejects an extended __device__ lambda whose enclosing function has
// private access, and gtest generates TestBody() as a private member, so the
// device kernels below live here rather than inside the TEST bodies.
void set_quadratic_node_heights (MultiFab& z_phys_nd)
{
    for (MFIter mfi(z_phys_nd, false); mfi.isValid(); ++mfi) {
        auto z_arr = z_phys_nd.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            z_arr(i,j,k) = static_cast<Real>(k * k);
        });
    }
    Gpu::streamSynchronize();
}

// The PBL height a scheme hands to set_pblh in the tests below: a different value in every
// column of the domain
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
test_pblh (int i, int j)
{
    return Real(100.0) + Real(i) + Real(10.0) * Real(j);
}

void set_test_pblh (MultiFab& pblh_in)
{
    for (MFIter mfi(pblh_in, false); mfi.isValid(); ++mfi) {
        auto arr = pblh_in.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            arr(i,j,k) = test_pblh(i,j);
        });
    }
    Gpu::streamSynchronize();
}

// The largest difference, over every cell of pblh (ghost cells included), from the height of
// the nearest column of the domain, and the number of cells that hold no diagnosed height
std::pair<Real, Long>
pblh_ghost_error (const MultiFab& pblh, const Box& domain)
{
    const int ilo = domain.smallEnd(0); const int ihi = domain.bigEnd(0);
    const int jlo = domain.smallEnd(1); const int jhi = domain.bigEnd(1);
    Real max_err = Real(0.0);
    Long n_undiagnosed = 0;
    for (MFIter mfi(pblh, false); mfi.isValid(); ++mfi) {
        const auto arr = pblh.const_array(mfi);
        ReduceOps<ReduceOpMax, ReduceOpSum> reduce_op;
        ReduceData<Real, Long> reduce_data(reduce_op);
        reduce_op.eval(mfi.fabbox(), reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real, Long>
            {
                const Real h = arr(i,j,k);
                if (!pblh_is_diagnosed(h) || !amrex::Math::isfinite(h)) {
                    return {Real(0.0), Long(1)};
                }
                const Real expected = test_pblh(amrex::min(amrex::max(i,ilo),ihi),
                                                amrex::min(amrex::max(j,jlo),jhi));
                return {amrex::Math::abs(h - expected), Long(0)};
            });
        const auto r = reduce_data.value();
        max_err = std::max(max_err, get<0>(r));
        n_undiagnosed += get<1>(r);
    }
    return {max_err, n_undiagnosed};
}

// LSM flux scale * (1 + i/4 + j/8) in the valid cells, a value that varies by column
void set_lsm_flux_columns (MultiFab& mf, const Real scale)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const auto arr = mf.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            arr(i,j,k) = scale * (Real(1.0) + Real(0.25) * static_cast<Real>(i)
                                            + Real(0.125) * static_cast<Real>(j));
        });
    }
    Gpu::streamSynchronize();
}

// Value at a point of the grown box of the FAB holding it, ghost cells included
Real
mf_grown_value (const MultiFab& mf, const IntVect& p)
{
    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    const Box point_box(p, p, mf.boxArray().ixType());
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box overlap = point_box & mfi.fabbox();
        if (overlap.isEmpty()) { continue; }
        const auto arr = mf.const_array(mfi);
        reduce_op.eval(overlap, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<Real>
            { return {arr(i,j,k)}; });
    }
    return get<0>(reduce_data.value());
}

void set_clamped_landmask (iMultiFab& lmask, int ilo)
{
    for (MFIter mfi(lmask); mfi.isValid(); ++mfi) {
        const auto mask = lmask.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            mask(i,j,k) = amrex::min(amrex::max(i - ilo, 0), 2);
        });
    }
}

int count_parameter_mismatches (const MultiFab& parameter, int immersed_ilo,
                                Real active_value, Real inactive_value)
{
    ReduceOps<ReduceOpSum> op;
    ReduceData<int> data(op);
    for (MFIter mfi(parameter); mfi.isValid(); ++mfi) {
        const auto arr = parameter.const_array(mfi);
        op.eval(mfi.fabbox(), data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<int> {
                return {arr(i,j,k) != ((i >= immersed_ilo) ? inactive_value : active_value)};
            });
    }
    return get<0>(data.value());
}

void set_immersed_landmask (iMultiFab& lmask, int ib)
{
    for (MFIter mfi(lmask); mfi.isValid(); ++mfi) {
        const auto mask = lmask.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            mask(i,j,k) = (i >= ib) ? 2 : 1;
        });
    }
}

void set_test_tau13 (MultiFab& tau13, int ib)
{
    for (MFIter mfi(tau13); mfi.isValid(); ++mfi) {
        const auto arr = tau13.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            arr(i,j,k) = (i < ib) ? Real(0.04) : Real(0);
        });
    }
}

void set_stale_immersed_values (MultiFab& parameter, int ib)
{
    for (MFIter mfi(parameter); mfi.isValid(); ++mfi) {
        const auto arr = parameter.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (i >= ib) { arr(i,j,k) = bogus_large_value; }
        });
    }
}

void set_linear_node_heights (MultiFab& z_phys_nd)
{
    for (MFIter mfi(z_phys_nd); mfi.isValid(); ++mfi) {
        const auto z = z_phys_nd.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            z(i,j,k) = Real(k);
        });
    }
}

// One time slice of lower-boundary SST or TSK [K], laid out as ERF reads it: on the
// planar boxes of the state, with its lateral ghost cells
std::unique_ptr<MultiFab>
make_surface_slice (const BoxArray& ba, const DistributionMapping& dm, const Real value)
{
    auto slice = std::make_unique<MultiFab>(
        collapse_z(ba), dm, 1, IntVect(AMREX_D_DECL(test_state_ng, test_state_ng, 0)));
    slice->setVal(value);
    return slice;
}

// The Moeng u, v and theta fluxes at cell (i,j,k) of the z-low wall, into components 0-2 of
// out over output_box (one cell)
void
compute_moeng_fluxes_at (const moeng_flux& flux, const int i, const int j, const int k,
                         const MultiFab& cons, const MultiFab& xvel, const MultiFab& yvel,
                         const MultiFab& zvel, const MultiFab& umm, const MultiFab& um,
                         const MultiFab& vm, const MultiFab& wm, const MultiFab& tm,
                         const MultiFab& ustar, const MultiFab& tstar, const MultiFab& tsurf,
                         MultiFab& out, const Box& output_box)
{
    const auto cons_arr = cons[0].const_array();
    const auto xvel_arr = xvel[0].const_array();
    const auto yvel_arr = yvel[0].const_array();
    const auto zvel_arr = zvel[0].const_array();
    const auto um_arr = um[0].const_array();
    const auto vm_arr = vm[0].const_array();
    const auto wm_arr = wm[0].const_array();
    const auto tm_arr = tm[0].const_array();
    const auto umm_arr = umm[0].const_array();
    const auto ustar_arr = ustar[0].const_array();
    const auto tstar_arr = tstar[0].const_array();
    const auto tsurf_arr = tsurf[0].const_array();
    auto out_arr = out[0].array();
    ParallelFor(output_box, [=] AMREX_GPU_DEVICE (int oi, int oj, int ok)
    {
        out_arr(oi,oj,ok,0) = flux.compute_u_flux(i, j, k, 2, cons_arr, xvel_arr, yvel_arr, zvel_arr,
                                                  umm_arr, um_arr, vm_arr, wm_arr, ustar_arr);
        out_arr(oi,oj,ok,1) = flux.compute_v_flux(i, j, k, 2, cons_arr, xvel_arr, yvel_arr, zvel_arr,
                                                  umm_arr, um_arr, vm_arr, wm_arr, ustar_arr);
        out_arr(oi,oj,ok,2) = flux.compute_t_flux(i, j, k, 2, cons_arr, xvel_arr, yvel_arr, zvel_arr,
                                                  umm_arr, tm_arr, ustar_arr, tstar_arr, tsurf_arr);
    });
}

} // namespace

TEST(SurfaceLayerCompatibility, EBAllowsCustomRoughnessWithoutPlanarProviders)
{
    // Custom roughness is not an unsupported planar provider.
    EXPECT_TRUE(erf_surface_layer::planar_sources_supported_for_terrain(
        TerrainType::EB, false, false, false, false, false));
}

TEST(SurfaceLayerCompatibility, EBRejectsPlanarSurfaceProviders)
{
    const std::array<std::array<bool, 5>, 5> providers{{
        {{true, false, false, false, false}},
        {{false, true, false, false, false}},
        {{false, false, true, false, false}},
        {{false, false, false, true, false}},
        {{false, false, false, false, true}}}};
    for (const auto& provider : providers) {
        EXPECT_FALSE(erf_surface_layer::planar_sources_supported_for_terrain(
            TerrainType::EB, provider[0], provider[1], provider[2], provider[3], provider[4]));
    }
}

TEST(SurfaceLayerCompatibility, NonEBAllowsPlanarSurfaceProviders)
{
    const std::array<TerrainType, 3> terrain_types{
        TerrainType::None, TerrainType::StaticFittedMesh, TerrainType::MovingFittedMesh};
    for (const auto terrain_type : terrain_types) {
        EXPECT_TRUE(erf_surface_layer::planar_sources_supported_for_terrain(
            terrain_type, true, true, true, true, true));
    }
}

// Motivation: the Moeng stress functor has separate x-, y-, and z-wall
// interpolation paths.  Exercise each path at both wall orientations so the
// SurfaceLayer caller can rely on the normal high-face index being mapped back
// to the adjacent interior cell.
// Motivation: with a MOST reference above the wall-adjacent cell, the Moeng fluxes must
// read the instantaneous wind and theta at the reference point (the samples), not in the
// wall-adjacent cell, so that every input is taken at one height (erf-model/ERF#5707).
// With the samples equal to the averages the Moeng factor is exactly the direction of
// the mean wind: tau13 = -rho u*^2 um / |U|, and the heat flux is -rho u* theta*.
TEST(SurfaceLayer, MoengReadsTheReferenceSampleNotTheWallCell)
{
    const Geometry geom = make_geometry();
    const Box domain = geom.Domain();
    const BoxArray ba(domain);
    const DistributionMapping dm(ba);
    constexpr int ng = 2;

    MultiFab cons(ba, dm, 2, ng);
    MultiFab xvel(BoxArray(surroundingNodes(domain, 0)), dm, 1, ng);
    MultiFab yvel(BoxArray(surroundingNodes(domain, 1)), dm, 1, ng);
    MultiFab zvel(BoxArray(surroundingNodes(domain, 2)), dm, 1, ng);
    MultiFab um(ba, dm, 1, ng), vm(ba, dm, 1, ng), wm(ba, dm, 1, ng);
    MultiFab tm(ba, dm, 1, ng), umm(ba, dm, 1, ng);
    MultiFab ustar(ba, dm, 1, ng), tstar(ba, dm, 1, ng), tsurf(ba, dm, 1, ng);
    MultiFab us(ba, dm, 1, ng), vs(ba, dm, 1, ng), ws(ba, dm, 1, ng), ts(ba, dm, 1, ng), qs(ba, dm, 1, ng);
    MultiFab out(ba, dm, 4, 0);

    // The wall-adjacent cell holds another wind and theta than the reference point
    cons.setVal(Real(1.0), Rho_comp, 1, ng);
    cons.setVal(Real(290.0), RhoTheta_comp, 1, ng);
    xvel.setVal(Real(10.0));
    yvel.setVal(Real(-7.0));
    zvel.setVal(Real(0.0));
    um.setVal(Real(3.0)); vm.setVal(Real(4.0)); wm.setVal(Real(0.0));
    umm.setVal(Real(5.0)); tm.setVal(Real(300.0));
    ustar.setVal(Real(0.8)); tstar.setVal(Real(0.1)); tsurf.setVal(Real(299.0));
    us.setVal(Real(3.0)); vs.setVal(Real(4.0)); ws.setVal(Real(0.0));
    ts.setVal(Real(300.0)); qs.setVal(Real(0.0));

    const int i = domain.smallEnd(0) + 1;
    const int j = domain.smallEnd(1) + 1;
    const int k = domain.smallEnd(2);
    const Box output_box(domain.smallEnd(), domain.smallEnd());
    for (const bool with_sample : {true, false}) {
        moeng_flux flux(Real(0.1), true, domain.smallEnd(2), domain.bigEnd(2));
        if (with_sample) {
            flux.set_reference_sample(us[0].const_array(), vs[0].const_array(), ws[0].const_array(),
                                      ts[0].const_array(), qs[0].const_array());
        }
        compute_moeng_fluxes_at(flux, i, j, k, cons, xvel, yvel, zvel, umm, um, vm, wm, tm,
                                ustar, tstar, tsurf, out, output_box);
        Gpu::streamSynchronize();
        const Real tau13 = single_value(out, output_box, 0);
        const Real tau23 = single_value(out, output_box, 1);
        const Real hflux = single_value(out, output_box, 2);
        if (with_sample) {
            EXPECT_NEAR(tau13, Real(-0.64) * Real(0.6), Real(1.e-12));
            EXPECT_NEAR(tau23, Real(-0.64) * Real(0.8), Real(1.e-12));
            EXPECT_NEAR(hflux, Real(-0.08), Real(1.e-12));
        } else {
            // The wall-adjacent cell's wind and theta: a different stress and heat flux
            EXPECT_GT(std::abs(tau13 - Real(-0.64) * Real(0.6)), Real(0.1));
            EXPECT_GT(std::abs(hflux - Real(-0.08)), Real(0.1));
        }
    }
}

TEST(SurfaceLayer, MoengDirectionalFluxesAreFiniteOnEveryWall)
{
    const auto values = compute_moeng_stress_values();
    const auto& low_u = values.low_u;
    const auto& high_u = values.high_u;
    const auto& low_v = values.low_v;
    const auto& high_v = values.high_v;

    for (const auto& face : all_faces()) {
        const int dir = face.coordDir();
        EXPECT_TRUE(std::isfinite(face.isLow() ? low_u[dir] : high_u[dir]))
            << "direction=" << dir << ", high=" << !face.isLow();
        EXPECT_TRUE(std::isfinite(face.isLow() ? low_v[dir] : high_v[dir]))
            << "direction=" << dir << ", high=" << !face.isLow();
    }

    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        EXPECT_TRUE(stress_has_expected_sign(low_u[dir], true))
            << "direction=" << dir;
        EXPECT_TRUE(stress_has_expected_sign(low_v[dir], true))
            << "direction=" << dir;
        EXPECT_TRUE(stress_is_antisymmetric(low_u[dir], high_u[dir], Real(1.e-12)))
            << "direction=" << dir;
        EXPECT_TRUE(stress_is_antisymmetric(low_v[dir], high_v[dir], Real(1.e-12)))
            << "direction=" << dir;
    }
}

// Motivation: each Cartesian face owns two normal momentum-stress components,
// while an isolated face must still populate the equivalent transpose
// components with the same computed Moeng flux.
TEST(SurfaceLayer, FaceStressIsConsistentForNonconstantInputs)
{
    ScopedSurfaceLayerParams params("unit_surface_layer_faces");
    const auto faces = all_faces();

    for (const auto face : faces) {
        SurfaceLayerFields fields;
        fields.set_varying_surface_temperature();
        auto layer = fields.prepare_layer(
            face, active_faces({face}), "unit_surface_layer_faces");
        fields.impose(*layer);

        const IntVect point = face_point(fields.domain, face);
        const int dir = face.coordDir();
        const MultiFab* required_a = nullptr;
        const MultiFab* required_b = nullptr;
        const MultiFab* transpose_a = nullptr;
        const MultiFab* transpose_b = nullptr;
        if (dir == 0) {
            required_a = fields.tau[TauType::tau21].get();
            required_b = fields.tau[TauType::tau31].get();
            transpose_a = fields.tau[TauType::tau12].get();
            transpose_b = fields.tau[TauType::tau13].get();
        } else if (dir == 1) {
            required_a = fields.tau[TauType::tau12].get();
            required_b = fields.tau[TauType::tau32].get();
            transpose_a = fields.tau[TauType::tau21].get();
            transpose_b = fields.tau[TauType::tau23].get();
        } else {
            required_a = fields.tau[TauType::tau13].get();
            required_b = fields.tau[TauType::tau23].get();
            transpose_a = fields.tau[TauType::tau31].get();
            transpose_b = fields.tau[TauType::tau32].get();
        }

        const Real required_a_value = mf_value(*required_a, point);
        const Real required_b_value = mf_value(*required_b, point);
        const Real transpose_a_value = mf_value(*transpose_a, point);
        const Real transpose_b_value = mf_value(*transpose_b, point);
        EXPECT_TRUE(is_changed(required_a_value))
            << "required component A, direction=" << dir
            << ", high=" << !face.isLow();
        EXPECT_TRUE(is_changed(required_b_value))
            << "required component B, direction=" << dir
            << ", high=" << !face.isLow();
        EXPECT_NEAR(required_a_value, transpose_a_value, Real(1.e-10));
        EXPECT_NEAR(required_b_value, transpose_b_value, Real(1.e-10));
    }
}

// Motivation: the water path must match the saturation oracle on the
// selected face and preserve the land sentinel on every other output box.
// This is the serial counterpart of the distributed qsurf ownership test.
TEST(SurfaceLayer, QsurfMatchesReferenceOnSelectedFace)
{
    const std::string prefix = "unit_surface_layer_qsurf_serial";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.roughness_type_sea", std::string("constant"));

    for (const auto& face : all_faces()) {
        SCOPED_TRACE(std::string("direction=") +
                     std::to_string(face.coordDir()) +
                     ", high=" + std::to_string(!face.isLow()));
        SurfaceLayerFields fields(make_qsurf_geometry(), true);
        auto layer = fields.prepare_layer(
            face, active_faces({face}), "unit_surface_layer_qsurf_serial",
            true, false);
        fields.lmask[0]->setVal(0);
        const Real pressure = expected_surface_pressure(fields.geom, face);
        const Real surface_theta = test_surface_temperature *
            std::pow(p_0 / pressure, RdoCp);
        layer->get_t_surf(0)->setVal(surface_theta);
        std::unique_ptr<MultiFab> z_phys_nd;
        // The qsurf boundary fill intentionally visits vertical state ghosts;
        // initialize those cells so this test exercises qsat rather than an
        // unrelated invalid-density path.
        for (MFIter mfi(fields.cons, false); mfi.isValid(); ++mfi) {
            auto& fab = fields.cons[mfi];
            fab.setVal<RunOn::Device>(test_rho, fab.box(), Rho_comp, 1);
            fab.setVal<RunOn::Device>(test_rho_theta, fab.box(), RhoTheta_comp, 1);
            fab.setVal<RunOn::Device>(test_rho * test_qv, fab.box(), RhoQ1_comp, 1);
        }
        Gpu::streamSynchronize();
        layer->fill_qsurf_with_qsat(0, fields.cons, z_phys_nd);
        const MultiFab* qsurf = layer->get_q_surf(0);
        const Real expected = expected_qsat(fields.geom, face);
        const Long selected_count = check_qsurf_values(
            fields, *qsurf, face, expected);
        EXPECT_GT(selected_count, 0);
    }
    pp.remove("most.roughness_type_sea");
}

namespace {

// The aerodynamic resistance and u* of the surface layer's state, as its kernel applies them.
erf_skin_moisture::Transfer
layer_transfer (SurfaceLayer& layer)
{
    const Real z_ref = layer.get_zref(0)->max(0);
    const Real c = std::log(z_ref / layer.get_z0(0)->max(0));
    const Real u_star = layer.get_u_star(0)->max(0);
    const Real psi_h = similarity_funs{}.calc_psi_h2(z_ref / layer.get_olen(0)->max(0));
    return {most_bracket(c, psi_h) / (KAPPA * u_star), u_star};
}

} // namespace

// Motivation: how the skin's surface mixing ratio is formed (the resistances or the
// soil-water factor alone) belongs to each level. The two-stream coupling clears a level
// it cannot couple with set_skin_moisture(lev, nullptr); doing that to another level
// between this level's set_skin_moisture and its flux must not switch this level to the
// soil-water factor.
TEST(SurfaceLayer, SkinMoistureFormIsPerLevel)
{
    using namespace erf_surface_moisture;
    const std::string prefix = "unit_surface_layer_skin_moisture_per_level";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(make_qsurf_geometry(), true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    constexpr Real q_air = Real(0.005);
    fields.set_surface_cell_pressure(Real(1.0e5), q_air);

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(Real(300.0));
    // A saturated soil factor (1), but bare soil behind a no-flux resistance: the
    // resistance form gives q_air, the soil-water factor q_sat.
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    moisture.setVal(Real(1.0), SoilFactor, 1);
    moisture.setVal(Real(0.0), VegetationFraction, 1);
    moisture.setVal(no_flux_resistance, CanopyResistanceWithoutVPD, 1);
    moisture.setVal(no_flux_resistance, SoilResistance, 1);
    moisture.setVal(Real(1.0), GroundRelativeHumidity, 1);
    moisture.setVal(Real(0.0), VaporDeficitParameter, 1);
    layer->get_mac_avg_ptr(0, 4)->setVal(q_air);      // reference-height mixing ratio
    layer->get_mac_avg_ptr(0, 6)->setVal(Real(5.0));  // wind speed
    layer->get_u_star(0)->setVal(Real(0.3));
    layer->get_olen(0)->setVal(Real(1.0e30));
    std::unique_ptr<MultiFab> z_phys_nd;

    layer->set_skin_temperature(0, &skin);
    layer->set_skin_moisture(0, &moisture, true);
    layer->set_skin_moisture(1, nullptr);
    qsurf->setVal(Real(-1.0));
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    const Real q_resistances = qsurf->max(0);
    EXPECT_GE(q_resistances, q_air);
    EXPECT_LT(q_resistances, q_air + Real(1.0e-4));

    // The same field through the soil-water factor: q_sat, far from q_air.
    layer->set_skin_moisture(0, &moisture, false);
    qsurf->setVal(Real(-1.0));
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    EXPECT_GT(qsurf->max(0), Real(0.02));
}

// Motivation: with Ball-Berry stomata the surface layer forms the canopy resistance itself,
// from the leaf components and its own temperature, pressure and humidity, uses it in the
// surface mixing ratio and writes it back. The Jarvis component must then not matter.
TEST(SurfaceLayer, BallBerryCanopyResistanceIsFormedAndWrittenBack)
{
    using namespace erf_surface_moisture;
    const std::string prefix = "unit_surface_layer_ball_berry";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(make_qsurf_geometry(), true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    constexpr Real q_air = Real(0.012);
    const Real t_skin = Real(300.0);
    fields.set_surface_cell_pressure(Real(1.0e5), q_air);

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(t_skin);
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    moisture.setVal(Real(1.0));
    moisture.setVal(Real(1.0), VegetationFraction, 1);
    moisture.setVal(no_flux_resistance, CanopyResistanceWithoutVPD, 1);
    moisture.setVal(no_flux_resistance, SoilResistance, 1);
    moisture.setVal(Real(0.0), VaporDeficitParameter, 1);
    moisture.setVal(Real(20.0), LeafCapacity, 1);
    moisture.setVal(Real(9.0), LeafSlope, 1);
    moisture.setVal(Real(200.0), LeafLight, 1);
    moisture.setVal(Real(2.0), LeafAreaIndex, 1);
    moisture.setVal(Real(273.0), LeafMinTemperature, 1);
    moisture.setVal(Real(0.0), UnderCanopyResistance, 1);
    layer->get_mac_avg_ptr(0, 4)->setVal(q_air);      // reference-height mixing ratio
    layer->get_mac_avg_ptr(0, 6)->setVal(Real(5.0));  // wind speed
    layer->get_u_star(0)->setVal(Real(0.3));
    layer->get_olen(0)->setVal(Real(1.0e30));
    std::unique_ptr<MultiFab> z_phys_nd;

    layer->set_skin_temperature(0, &skin);
    layer->set_skin_moisture(0, &moisture, true, nullptr, &moisture);
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    const Real r_c = moisture.max(CanopyResistanceWithoutVPD);
    EXPECT_EQ(moisture.min(CanopyResistanceWithoutVPD), r_c);

    // The same leaf in air at the cell's temperature and about its pressure. The surface
    // pressure adds the weight of half a cell, so the match is to 1 %.
    Real q_sat = Real(0.0);
    erf_qsatw(t_skin, Real(1000.0), q_sat, SolverChoice::saturation_method);
    const Real rho = fields.cons.max(Rho_comp);
    const Real t_air = getTgivenRandRTh(rho, fields.cons.max(RhoTheta_comp), q_air);
    const erf_ball_berry::Leaf leaf{Real(200.0), t_skin, t_air, Real(1.0e5),
                                    erf_ball_berry::leaf_relative_humidity(q_air, q_sat, RdoRv),
                                    Real(20.0), Real(9.0), Real(273.0)};
    const Real expected = erf_ball_berry::canopy_resistance(leaf, Real(2.0), no_flux_resistance);
    EXPECT_NEAR(r_c, expected, Real(0.01) * expected);

    // The mixing ratio is that of a Jarvis canopy with the resistance written back and no
    // vapor-deficit parameter.
    const Real q_ball_berry = qsurf->max(0);
    EXPECT_GT(q_ball_berry, q_air + Real(1.0e-4));
    layer->set_skin_moisture(0, &moisture, true);
    qsurf->setVal(Real(-1.0));
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    EXPECT_NEAR(qsurf->max(0), q_ball_berry, Real(1.0e-5) * q_ball_berry);
}

// Motivation: with soil under the canopy (erf.radiation.seb_soil_under_canopy) the surface
// layer must turn the column's resistance times u* into one with its own u*, solve the canopy
// air with either stomatal model, and write the soil's share back.
TEST(SurfaceLayer, SoilUnderCanopyEntersTheSurfaceMixingRatio)
{
    using namespace erf_surface_moisture;
    const std::string prefix = "unit_surface_layer_soil_under_canopy";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(make_qsurf_geometry(), true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    constexpr Real q_air = Real(0.012);
    const Real t_skin = Real(300.0);
    fields.set_surface_cell_pressure(Real(1.0e5), q_air);

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(t_skin);
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    const Real f_veg = Real(0.7), r_soil = Real(400.0), rh = Real(0.9), hs = Real(36.0);
    const Real r_c0 = Real(120.0), r_u_ustar = Real(60.0);
    moisture.setVal(Real(1.0));
    moisture.setVal(f_veg, VegetationFraction, 1);
    moisture.setVal(r_c0, CanopyResistanceWithoutVPD, 1);
    moisture.setVal(r_soil, SoilResistance, 1);
    moisture.setVal(rh, GroundRelativeHumidity, 1);
    moisture.setVal(hs, VaporDeficitParameter, 1);
    moisture.setVal(Real(20.0), LeafCapacity, 1);
    moisture.setVal(Real(9.0), LeafSlope, 1);
    moisture.setVal(Real(200.0), LeafLight, 1);
    moisture.setVal(Real(2.0), LeafAreaIndex, 1);
    moisture.setVal(Real(273.0), LeafMinTemperature, 1);
    moisture.setVal(Real(0.0), UnderCanopyResistance, 1);
    MultiFab share(moisture.boxArray(), moisture.DistributionMap(), 1, 0);
    share.setVal(Real(-1.0));
    layer->get_mac_avg_ptr(0, 4)->setVal(q_air);      // reference-height mixing ratio
    layer->get_mac_avg_ptr(0, 6)->setVal(Real(5.0));  // wind speed
    layer->get_u_star(0)->setVal(Real(0.3));
    layer->get_olen(0)->setVal(Real(1.0e30));
    std::unique_ptr<MultiFab> z_phys_nd;
    layer->set_skin_temperature(0, &skin);

    // Without it: the two-source form, which gives the surface layer's r_a.
    layer->set_skin_moisture(0, &moisture, true, &share);
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    const Real q_two_source = qsurf->max(0);
    const Real share_two_source = share.max(0);
    const Real r_a = layer_transfer(*layer).r_a;
    // The surface pressure is not the cell's: take q_sat from the two-source form itself.
    Real q_sat = Real(0.0);
    erf_qsatw(t_skin, Real(1000.0), q_sat, SolverChoice::saturation_method);
    for (int n = 0; n < 2000; ++n) {
        const Real r_c = canopy_resistance(r_c0, hs, q_sat, q_air);
        const Real got = two_source_surface_mixing_ratio(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air);
        q_sat *= (q_two_source / got);
    }

    const Real tol = sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-5);
    moisture.setVal(r_u_ustar, UnderCanopyResistance, 1);
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    const auto t_jarvis = layer_transfer(*layer);
    const auto jarvis = erf_canopy_air::surface_with_soil_under_canopy(
        t_jarvis.r_a, r_u_ustar / t_jarvis.u_star, r_soil, f_veg, q_sat, rh, q_air, q_air,
        erf_canopy_air::JarvisCanopy{r_c0, hs, q_sat});
    EXPECT_NEAR(qsurf->max(0), jarvis.q_surf, tol);
    EXPECT_NEAR(share.max(0), jarvis.ground_share, Real(10.0) * tol);
    EXPECT_GT(qsurf->max(0), q_two_source + Real(1.0e-4));
    EXPECT_GT(share.max(0), share_two_source + Real(0.01));
    // The Jarvis component is not written.
    EXPECT_EQ(moisture.max(CanopyResistanceWithoutVPD), r_c0);

    // Ball-Berry: the resistance written back is the one at the canopy air's humidity.
    layer->set_skin_moisture(0, &moisture, true, &share, &moisture);
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    const Real r_c = moisture.max(CanopyResistanceWithoutVPD);
    const Real rho = fields.cons.max(Rho_comp);
    const erf_ball_berry::Leaf leaf{Real(200.0), t_skin,
                                    getTgivenRandRTh(rho, fields.cons.max(RhoTheta_comp), q_air),
                                    Real(1.0e5), Real(0.0), Real(20.0), Real(9.0), Real(273.0)};
    const auto t_ball_berry = layer_transfer(*layer);
    const auto ball_berry = erf_canopy_air::surface_with_soil_under_canopy(
        t_ball_berry.r_a, r_u_ustar / t_ball_berry.u_star, r_soil, f_veg, q_sat, rh, q_air, q_air,
        erf_canopy_air::BallBerryCanopy{leaf, Real(2.0), q_sat, RdoRv});
    // The leaf's pressure is the cell's here, half a cell's weight off: to 1 %.
    EXPECT_NEAR(r_c, ball_berry.r_c, Real(0.01) * ball_berry.r_c);
    EXPECT_NEAR(qsurf->max(0) - q_air, ball_berry.q_surf - q_air,
                Real(0.01) * (ball_berry.q_surf - q_air));
    EXPECT_NEAR(share.max(0), ball_berry.ground_share, Real(0.01));

    // Before the first flux u* is unset: the solve starts near neutral and finds the same flux.
    layer->get_u_star(0)->setVal(bogus_large_value);
    layer->set_skin_moisture(0, &moisture, true, &share);
    moisture.setVal(r_c0, CanopyResistanceWithoutVPD, 1);
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    const auto t_first = layer_transfer(*layer);
    EXPECT_NEAR(t_first.u_star, t_jarvis.u_star, Real(1.0e-4) * t_jarvis.u_star);
    const auto first = erf_canopy_air::surface_with_soil_under_canopy(
        t_first.r_a, r_u_ustar / t_first.u_star, r_soil, f_veg, q_sat, rh, q_air, q_air,
        erf_canopy_air::JarvisCanopy{r_c0, hs, q_sat});
    EXPECT_NEAR(qsurf->max(0), first.q_surf, tol);
    EXPECT_NEAR(share.max(0), first.ground_share, Real(10.0) * tol);
}

// Motivation: with water on the leaves (erf.radiation.seb_canopy_interception) the surface
// layer must take the wet fraction from the moisture field, evaporate that part at the
// potential rate (Noilhan and Planton 1989, Eqs. 29-30), take dew at the potential rate, and
// write back the shares of the flux that the soil and the water on the leaves give. Without
// the share field for the leaves the wet fraction in the field must not be read.
TEST(SurfaceLayer, WetLeavesEnterTheSurfaceMixingRatio)
{
    using namespace erf_surface_moisture;
    const std::string prefix = "unit_surface_layer_wet_leaves";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(make_qsurf_geometry(), true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    constexpr Real q_air = Real(0.012);
    const Real t_skin = Real(300.0);
    const Real u_star = Real(0.3);
    fields.set_surface_cell_pressure(Real(1.0e5), q_air);

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(t_skin);
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    const Real f_veg = Real(0.7), r_soil = Real(400.0), rh = Real(0.9);
    const Real r_c = Real(120.0), wet = Real(0.4);
    moisture.setVal(Real(1.0));
    moisture.setVal(f_veg, VegetationFraction, 1);
    moisture.setVal(r_c, CanopyResistanceWithoutVPD, 1);
    moisture.setVal(r_soil, SoilResistance, 1);
    moisture.setVal(rh, GroundRelativeHumidity, 1);
    moisture.setVal(Real(0.0), VaporDeficitParameter, 1);
    moisture.setVal(Real(0.0), UnderCanopyResistance, 1);
    moisture.setVal(wet, WetLeafFraction, 1);
    MultiFab ground(moisture.boxArray(), moisture.DistributionMap(), 1, 0);
    MultiFab leaves(moisture.boxArray(), moisture.DistributionMap(), NumLeavesFlux, 0);
    ground.setVal(Real(-1.0));
    leaves.setVal(Real(-1.0));
    // The water on the leaves over the step: more than any flux here, so no limit acts
    // until the test sets one.
    moisture.setVal(Real(1.0), WetLeafWaterRate, 1);
    layer->get_mac_avg_ptr(0, 4)->setVal(q_air);      // reference-height mixing ratio
    layer->get_mac_avg_ptr(0, 6)->setVal(Real(5.0));  // wind speed
    layer->get_u_star(0)->setVal(u_star);
    layer->get_olen(0)->setVal(Real(1.0e30));
    std::unique_ptr<MultiFab> z_phys_nd;
    layer->set_skin_temperature(0, &skin);

    // Each call starts the solve for z/L from the same state, so that calls with the same
    // inputs agree to the bit; it returns the r_a the solve found.
    const auto fill = [&] () {
        layer->get_u_star(0)->setVal(u_star);
        layer->get_olen(0)->setVal(Real(1.0e30));
        layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
        return layer_transfer(*layer).r_a;
    };

    // Without the leaves' share field: the two-source form, whatever the wet fraction is.
    layer->set_skin_moisture(0, &moisture, true, &ground);
    const Real r_a = fill();
    const Real q_dry = qsurf->max(0);
    const Real share_dry = ground.max(0);
    // The surface pressure is not the cell's: take q_sat from the two-source form itself.
    Real q_sat = Real(0.0);
    erf_qsatw(t_skin, Real(1000.0), q_sat, SolverChoice::saturation_method);
    for (int n = 0; n < 2000; ++n) {
        const Real got = two_source_surface_mixing_ratio(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air);
        q_sat *= (q_dry / got);
    }
    ASSERT_GT(q_sat, q_air);

    const Real tol = sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-5);
    // With it and dry leaves: the same mixing ratio and soil share to the bit, and no flux
    // from the leaves' water.
    moisture.setVal(Real(0.0), WetLeafFraction, 1);
    layer->set_skin_moisture(0, &moisture, true, &ground, nullptr, &leaves);
    fill();
    EXPECT_EQ(qsurf->max(0), q_dry);
    EXPECT_EQ(qsurf->min(0), q_dry);
    EXPECT_EQ(ground.max(0), share_dry);
    EXPECT_NEAR(leaves.max(0), Real(0.0), Real(1.0e-5));

    // A column whose leaves can hold no water keeps the dry-leaf form, also for dew, and
    // gives the reservoir nothing.
    moisture.setVal(no_wet_leaves, WetLeafFraction, 1);
    leaves.setVal(Real(-1.0));
    fill();
    EXPECT_EQ(qsurf->max(0), q_dry);
    EXPECT_EQ(ground.max(0), share_dry);
    EXPECT_EQ(leaves.max(0), Real(0.0));
    EXPECT_EQ(leaves.min(0), Real(0.0));
    EXPECT_EQ(leaves.max(LeavesRemainder), Real(0.0));
    EXPECT_EQ(leaves.min(LeavesRemainder), Real(0.0));
    // Without a canopy the soil's share is 1, as without the reservoir.
    moisture.setVal(Real(0.0), VegetationFraction, 1);
    fill();
    EXPECT_EQ(ground.max(0), Real(1.0));
    EXPECT_EQ(ground.min(0), Real(1.0));
    moisture.setVal(f_veg, VegetationFraction, 1);

    // Wet leaves: Eqs. 29-30, in closed form here.
    moisture.setVal(wet, WetLeafFraction, 1);
    const Real r_w = fill();
    const Real e_ground = (Real(1.0) - f_veg) * (rh * q_sat - q_air) / (r_w + r_soil);
    const Real e_dry = f_veg * (Real(1.0) - wet) * (q_sat - q_air) / (r_w + r_c);
    const Real e_wet = f_veg * wet * (q_sat - q_air) / r_w;
    const Real e_all = e_ground + e_dry + e_wet;
    EXPECT_NEAR(qsurf->max(0), q_air + r_w * e_all, tol);
    EXPECT_EQ(qsurf->min(0), qsurf->max(0));
    EXPECT_GT(qsurf->max(0), q_dry + Real(1.0e-4));
    EXPECT_NEAR(leaves.max(0), e_wet / e_all, Real(1.0e-5));
    EXPECT_NEAR(leaves.min(0), e_wet / e_all, Real(1.0e-5));
    EXPECT_NEAR(ground.max(0), e_ground / e_all, Real(1.0e-5));
    EXPECT_GT(leaves.max(0), Real(0.25));
    // The share times the flux plus the remainder is the leaves' flux [kg/m^2/s].
    const Real rho_cell = fields.cons.max(Rho_comp);
    ASSERT_EQ(fields.cons.min(Rho_comp), rho_cell);
    EXPECT_GT(leaves.min(LeavesRemainder), Real(0.0));
    EXPECT_NEAR(leaves.max(LeavesShare) * rho_cell * e_all + leaves.max(LeavesRemainder),
                rho_cell * e_wet, Real(1.0e-5) * rho_cell * e_wet);

    // Leaves that hold less than the potential rate takes over the step give what they
    // hold: the wet flux is the limit, and the rest of the column is unchanged.
    {
        const Real rate = Real(0.25) * rho_cell * e_wet;
        moisture.setVal(rate, WetLeafWaterRate, 1);
        // Less vapor makes the layer a little more stable: the fluxes at this call's r_a
        const Real r_h = fill();
        const Real e_held = rate / rho_cell;
        const Real e_sum = (Real(1.0) - f_veg) * (rh * q_sat - q_air) / (r_h + r_soil)
                         + f_veg * (Real(1.0) - wet) * (q_sat - q_air) / (r_h + r_c) + e_held;
        EXPECT_NEAR(qsurf->max(0), q_air + r_h * e_sum, tol);
        EXPECT_NEAR(leaves.max(LeavesShare) * rho_cell * e_sum + leaves.max(LeavesRemainder),
                    rate, Real(1.0e-5) * rate);
        // Dry leaves in the reservoir: no wet flux at all.
        moisture.setVal(Real(0.0), WetLeafWaterRate, 1);
        const Real r_0 = fill();
        EXPECT_NEAR(qsurf->max(0), q_air + r_0 * ((Real(1.0) - f_veg) * (rh * q_sat - q_air) / (r_0 + r_soil)
                                                 + f_veg * (Real(1.0) - wet) * (q_sat - q_air) / (r_0 + r_c)),
                    tol);
        EXPECT_EQ(leaves.max(LeavesShare), Real(0.0));
        EXPECT_EQ(leaves.max(LeavesRemainder), Real(0.0));
        // No step known: the potential rate.
        moisture.setVal(no_wet_leaf_limit, WetLeafWaterRate, 1);
        fill();
        EXPECT_NEAR(qsurf->max(0), q_air + r_w * e_all, tol);
        moisture.setVal(Real(1.0), WetLeafWaterRate, 1);
    }

    // A column that leaves the kernel before the fluxes are formed (water under the
    // surface layer's land mask here) must not keep the last call's share: the canopy
    // water would multiply it by this step's latent heat.
    {
        fill();
        ASSERT_GT(leaves.min(LeavesShare), Real(0.25));
        fields.lmask[0]->setVal(0);
        fill();
        EXPECT_EQ(leaves.max(LeavesShare), Real(0.0));
        EXPECT_EQ(leaves.min(LeavesShare), Real(0.0));
        EXPECT_EQ(leaves.max(LeavesRemainder), Real(0.0));
        EXPECT_EQ(leaves.min(LeavesRemainder), Real(0.0));
        fields.lmask[0]->setVal(1);
        fill();
    }

    // Dew: air moister than the saturated skin. All leaves take it at the potential rate,
    // whatever the wet fraction, and the stomata pass none.
    const Real q_moist = q_sat + Real(0.004);
    layer->get_mac_avg_ptr(0, 4)->setVal(q_moist);
    const Real r_d = fill();
    // The cell's vapor did not change, so the surface pressure and q_sat did not.
    const Real d_ground = (Real(1.0) - f_veg) * (rh * q_sat - q_moist) / (r_d + r_soil);
    const Real d_leaves = f_veg * (q_sat - q_moist) / r_d;
    EXPECT_NEAR(qsurf->max(0), q_moist + r_d * (d_ground + d_leaves), tol);
    EXPECT_NEAR(leaves.max(0), d_leaves / (d_ground + d_leaves), Real(1.0e-5));
    EXPECT_NEAR(ground.max(0), d_ground / (d_ground + d_leaves), Real(1.0e-5));
    const Real q_dew = qsurf->max(0);
    moisture.setVal(Real(0.0), WetLeafFraction, 1);
    fill();
    EXPECT_EQ(qsurf->max(0), q_dew);
    // Leaves that can hold none take the dew through the stomata: less of it.
    moisture.setVal(no_wet_leaves, WetLeafFraction, 1);
    fill();
    EXPECT_GT(qsurf->max(0), q_dew + Real(1.0e-4));
    EXPECT_EQ(leaves.max(0), Real(0.0));
}

// Motivation: with erf.radiation.seb_snow_direct_sublimation the snow-covered part of a
// column must give vapor at the potential rate, through the aerodynamic resistance alone:
// a closed canopy over a dry soil then still sublimates its snow. The soil and the canopy
// act on the rest of the column, with the vegetated fraction of that rest, and the surface
// layer writes back the snow's part of the flux. Without the snow's share field the snow
// components of the moisture field must not be read.
TEST(SurfaceLayer, SnowGivesItsOwnFluxAtThePotentialRate)
{
    using namespace erf_surface_moisture;
    const std::string prefix = "unit_surface_layer_snow_flux";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(make_qsurf_geometry(), true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    constexpr Real q_air = Real(0.012);
    const Real t_skin = Real(300.0);
    const Real u_star = Real(0.3);
    fields.set_surface_cell_pressure(Real(1.0e5), q_air);

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(t_skin);
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    const Real f_veg = Real(0.7), r_soil = Real(400.0), rh = Real(0.9);
    const Real r_c = Real(120.0), p_n = Real(0.6), f_rest = Real(0.3);
    // Every component 1: a snow fraction of 1 that must not be read without the share field.
    moisture.setVal(Real(1.0));
    moisture.setVal(f_veg, VegetationFraction, 1);
    moisture.setVal(r_c, CanopyResistanceWithoutVPD, 1);
    moisture.setVal(r_soil, SoilResistance, 1);
    moisture.setVal(rh, GroundRelativeHumidity, 1);
    moisture.setVal(Real(0.0), VaporDeficitParameter, 1);
    moisture.setVal(Real(0.0), UnderCanopyResistance, 1);
    MultiFab ground(moisture.boxArray(), moisture.DistributionMap(), 1, 0);
    MultiFab snow(moisture.boxArray(), moisture.DistributionMap(), NumSnowFlux, 0);
    ground.setVal(Real(-1.0));
    snow.setVal(Real(-1.0));
    layer->get_mac_avg_ptr(0, 4)->setVal(q_air);      // reference-height mixing ratio
    layer->get_mac_avg_ptr(0, 6)->setVal(Real(5.0));  // wind speed
    std::unique_ptr<MultiFab> z_phys_nd;
    layer->set_skin_temperature(0, &skin);

    // Each call starts the solve for z/L from the same state; it returns the r_a found.
    const auto fill = [&] () {
        layer->get_u_star(0)->setVal(u_star);
        layer->get_olen(0)->setVal(Real(1.0e30));
        layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
        return layer_transfer(*layer).r_a;
    };

    // Without the snow's share field: the two-source form, whatever the snow fraction is.
    layer->set_skin_moisture(0, &moisture, true, &ground);
    const Real r_a = fill();
    const Real q_free = qsurf->max(0);
    const Real share_free = ground.max(0);
    // The surface pressure is not the cell's: take q_sat from the two-source form itself.
    Real q_sat = Real(0.0);
    erf_qsatw(t_skin, Real(1000.0), q_sat, SolverChoice::saturation_method);
    for (int n = 0; n < 2000; ++n) {
        const Real got = two_source_surface_mixing_ratio(r_a, r_c, r_soil, f_veg, q_sat, rh, q_air);
        q_sat *= (q_free / got);
    }
    ASSERT_GT(q_sat, q_air);
    const Real deficit = q_sat - q_air;

    const Real tol = sizeof(Real) == 8 ? Real(1.0e-10) : Real(1.0e-5);
    // With the field and no snow: the same mixing ratio and soil share to the bit, whatever
    // the other two snow components hold, and no flux from the snow.
    moisture.setVal(Real(0.0), SnowFraction, 1);
    moisture.setVal(f_rest, SnowFreeVegetationFraction, 1);
    moisture.setVal(Real(0.0), SnowWaterRate, 1);
    layer->set_skin_moisture(0, &moisture, true, &ground, nullptr, nullptr, &snow);
    fill();
    EXPECT_EQ(qsurf->max(0), q_free);
    EXPECT_EQ(qsurf->min(0), q_free);
    EXPECT_EQ(ground.max(0), share_free);
    EXPECT_EQ(snow.max(SnowShare), Real(0.0));
    EXPECT_EQ(snow.min(SnowShare), Real(0.0));
    EXPECT_EQ(snow.max(SnowRemainder), Real(0.0));
    EXPECT_EQ(snow.min(SnowRemainder), Real(0.0));

    // Snow on the part p_n: in closed form. The rest of the column has the vegetated
    // fraction of the SnowFreeVegetationFraction component, not of VegetationFraction.
    const Real rho_cell = fields.cons.max(Rho_comp);
    ASSERT_EQ(fields.cons.min(Rho_comp), rho_cell);
    moisture.setVal(p_n, SnowFraction, 1);
    moisture.setVal(no_snow_limit, SnowWaterRate, 1);
    const Real r_s = fill();
    const Real e_ground = (Real(1.0) - p_n) * (Real(1.0) - f_rest) * (rh * q_sat - q_air) / (r_s + r_soil);
    const Real e_canopy = (Real(1.0) - p_n) * f_rest * deficit / (r_s + r_c);
    const Real e_snow = p_n * deficit / r_s;
    const Real e_all = e_ground + e_canopy + e_snow;
    EXPECT_NEAR(qsurf->max(0), q_air + r_s * e_all, tol);
    EXPECT_EQ(qsurf->min(0), qsurf->max(0));
    EXPECT_GT(qsurf->max(0), q_free + Real(1.0e-4));
    EXPECT_NEAR(snow.max(SnowShare), e_snow / e_all, Real(1.0e-5));
    EXPECT_NEAR(snow.min(SnowShare), e_snow / e_all, Real(1.0e-5));
    EXPECT_GT(snow.max(SnowShare), Real(0.5));
    EXPECT_NEAR(ground.max(0), e_ground / e_all, Real(1.0e-5));
    // The vegetated fraction of the rest matters: with that of the whole column the canopy's
    // part would differ by more than the tolerance.
    ASSERT_GT(std::abs((Real(1.0) - p_n) * (f_veg - f_rest) * deficit * (Real(1.0) / (r_s + r_c) -
                       rh / (r_s + r_soil))) * r_s, Real(1.0e-5));
    // The share times the flux plus the remainder is the snow's flux [kg/m^2/s].
    EXPECT_GT(snow.min(SnowRemainder), Real(0.0));
    EXPECT_NEAR(snow.max(SnowShare) * rho_cell * e_all + snow.max(SnowRemainder),
                rho_cell * e_snow, Real(1.0e-5) * rho_cell * e_snow);

    // A closed canopy over a dry soil: without the snow's own flux the column gives
    // nothing; with it the snow sublimates at the potential rate of its part.
    {
        moisture.setVal(no_flux_resistance, CanopyResistanceWithoutVPD, 1);
        moisture.setVal(no_flux_resistance, SoilResistance, 1);
        layer->set_skin_moisture(0, &moisture, true, &ground);
        fill();
        EXPECT_LT(qsurf->max(0) - q_air, Real(1.0e-3) * deficit);
        layer->set_skin_moisture(0, &moisture, true, &ground, nullptr, nullptr, &snow);
        const Real r_d = fill();
        EXPECT_NEAR(qsurf->max(0) - q_air, p_n * deficit, Real(1.0e-3) * deficit);
        EXPECT_NEAR(snow.max(SnowShare) * rho_cell * (qsurf->max(0) - q_air) / r_d + snow.max(SnowRemainder),
                    rho_cell * p_n * deficit / r_d, Real(1.0e-5) * rho_cell * p_n * deficit / r_d);
        EXPECT_GT(snow.max(SnowShare), Real(0.99));
        moisture.setVal(r_c, CanopyResistanceWithoutVPD, 1);
        moisture.setVal(r_soil, SoilResistance, 1);
    }

    // Snow that holds less than the potential rate takes over the step gives what it holds:
    // its flux is the limit, and the rest of the column is unchanged.
    {
        const Real rate = Real(0.25) * rho_cell * e_snow;
        moisture.setVal(rate, SnowWaterRate, 1);
        const Real r_h = fill();
        const Real e_sum = (Real(1.0) - p_n) * ((Real(1.0) - f_rest) * (rh * q_sat - q_air) / (r_h + r_soil)
                                                + f_rest * deficit / (r_h + r_c)) + rate / rho_cell;
        EXPECT_NEAR(qsurf->max(0), q_air + r_h * e_sum, tol);
        EXPECT_NEAR(snow.max(SnowShare) * rho_cell * e_sum + snow.max(SnowRemainder),
                    rate, Real(1.0e-5) * rate);
        // No snow left over the step: no flux of the snow, and its part of the column
        // still gives nothing else.
        moisture.setVal(Real(0.0), SnowWaterRate, 1);
        const Real r_0 = fill();
        EXPECT_NEAR(qsurf->max(0), q_air + r_0 * (Real(1.0) - p_n) *
                    ((Real(1.0) - f_rest) * (rh * q_sat - q_air) / (r_0 + r_soil) + f_rest * deficit / (r_0 + r_c)),
                    tol);
        EXPECT_EQ(snow.max(SnowShare), Real(0.0));
        EXPECT_EQ(snow.max(SnowRemainder), Real(0.0));
        moisture.setVal(no_snow_limit, SnowWaterRate, 1);
    }

    // A column that leaves the kernel before the fluxes are formed (water under the surface
    // layer's land mask here) must not keep the last call's share: the snow step would
    // multiply it by this step's latent heat.
    {
        fill();
        ASSERT_GT(snow.min(SnowShare), Real(0.5));
        fields.lmask[0]->setVal(0);
        fill();
        EXPECT_EQ(snow.max(SnowShare), Real(0.0));
        EXPECT_EQ(snow.min(SnowShare), Real(0.0));
        EXPECT_EQ(snow.max(SnowRemainder), Real(0.0));
        EXPECT_EQ(snow.min(SnowRemainder), Real(0.0));
        fields.lmask[0]->setVal(1);
        fill();
    }

    // Soil under the canopy: the canopy air's solve acts on the rest of the column, from
    // the mixing ratio of that rest in the step before.
    {
        const Real r_u_ustar = Real(60.0);
        moisture.setVal(r_u_ustar, UnderCanopyResistance, 1);
        fill();
        const auto t = layer_transfer(*layer);
        const auto rest = erf_canopy_air::surface_with_soil_under_canopy(
            t.r_a, r_u_ustar / t.u_star, r_soil, f_rest, q_sat, rh, q_air, q_air,
            erf_canopy_air::JarvisCanopy{r_c, Real(0.0), q_sat});
        EXPECT_NEAR(qsurf->max(0), q_air + (Real(1.0) - p_n) * (rest.q_surf - q_air) + p_n * deficit, tol);
        EXPECT_NEAR(ground.max(0), (Real(1.0) - p_n) * rest.ground_share * (rest.q_surf - q_air) /
                                   (qsurf->max(0) - q_air), Real(1.0e-5));
        EXPECT_NEAR(snow.max(SnowShare), p_n * deficit / (qsurf->max(0) - q_air), Real(1.0e-5));
        moisture.setVal(Real(0.0), UnderCanopyResistance, 1);
    }

    // Frost: air moister than the saturated skin. The snow takes it at the potential rate,
    // also with no snow left over the step, and its share of the downward flux is positive.
    const Real q_moist = q_sat + Real(0.004);
    layer->get_mac_avg_ptr(0, 4)->setVal(q_moist);
    moisture.setVal(Real(0.0), SnowWaterRate, 1);
    const Real r_f = fill();
    // The cell's vapor did not change, so the surface pressure and q_sat did not.
    const Real d_rest = (Real(1.0) - p_n) * ((Real(1.0) - f_rest) * (rh * q_sat - q_moist) / (r_f + r_soil)
                                             + f_rest * (q_sat - q_moist) / (r_f + r_c));
    const Real d_snow = p_n * (q_sat - q_moist) / r_f;
    EXPECT_NEAR(qsurf->max(0), q_moist + r_f * (d_rest + d_snow), tol);
    EXPECT_NEAR(snow.max(SnowShare), d_snow / (d_rest + d_snow), Real(1.0e-5));
    EXPECT_LT(snow.max(SnowShare) * rho_cell * (d_rest + d_snow) + snow.max(SnowRemainder), Real(0.0));
}

// Motivation: a Ball-Berry column can have more than one canopy air that balances (the column
// of CanopyAir.FollowsOneOfSeveralSolutions). The surface layer must hand the solver the last
// step's surface mixing ratio, so that the column keeps the solution it had.
TEST(SurfaceLayer, SoilUnderCanopyKeepsTheLastSolution)
{
    using namespace erf_surface_moisture;
    const std::string prefix = "unit_surface_layer_canopy_last_solution";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(make_qsurf_geometry(), true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    constexpr Real q_air = Real(0.0026);
    fields.set_surface_cell_pressure(Real(1.0e5), q_air);
    // The density of air at 300 K, the leaf's surroundings in the reference column.
    const Real rho = Real(1.0e5) / (R_d * Real(300.0) * (Real(1.0) + RvoRd * q_air));
    fields.cons.setVal(rho, Rho_comp, 1, fields.cons.nGrowVect());
    fields.cons.setVal(rho * q_air, RhoQ1_comp, 1, fields.cons.nGrowVect());

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(Real(300.0));
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    moisture.setVal(Real(1.0));
    moisture.setVal(Real(4.0e4), SoilResistance, 1);
    moisture.setVal(Real(0.0), VaporDeficitParameter, 1);
    moisture.setVal(Real(25.0), LeafCapacity, 1);
    moisture.setVal(Real(6.0), LeafSlope, 1);
    moisture.setVal(Real(150.0), LeafLight, 1);
    moisture.setVal(Real(2.0), LeafAreaIndex, 1);
    moisture.setVal(Real(273.0), LeafMinTemperature, 1);
    // r_a = 300 s/m and r_u = 6e4 s/m, at a wind whose smooth log law keeps them within a few
    // per cent whichever the canopy air is.
    layer->get_z0(0)->setVal(Real(1.0e-6));
    const Real c = std::log(layer->get_zref(0)->max(0) / Real(1.0e-6));
    const Real wind = c * c / (KAPPA * KAPPA * Real(300.0));
    const Real u_star = KAPPA * wind / c;
    moisture.setVal(Real(6.0e4) * u_star, UnderCanopyResistance, 1);
    layer->get_mac_avg_ptr(0, 4)->setVal(q_air);
    layer->get_mac_avg_ptr(0, 6)->setVal(wind);
    layer->get_mac_avg_ptr(0, 3)->setVal(layer->get_t_surf(0)->max(0));
    layer->get_u_star(0)->setVal(u_star);
    layer->get_olen(0)->setVal(Real(1.0e30));
    std::unique_ptr<MultiFab> z_phys_nd;
    layer->set_skin_temperature(0, &skin);
    layer->set_skin_moisture(0, &moisture, true, nullptr, &moisture);

    // All of the column is vegetated, so the surface mixing ratio is the canopy air's.
    const auto after = [&] (const Real before) {
        qsurf->setVal(before);
        layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
        layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
        EXPECT_EQ(qsurf->min(0), qsurf->max(0));
        return qsurf->max(0);
    };
    // The moister canopy air makes the layer less stable, and r_a a little smaller than 300.
    EXPECT_NEAR(after(Real(0.0067)), Real(0.0067), Real(1.0e-3));
    EXPECT_NEAR(after(Real(0.0108)), Real(0.0108), Real(1.0e-3));
}

namespace {

// One column of bare soil behind a resistance, taken through the surface layer's update for a
// few steps with the air and the skin held: the surface mixing ratio from the soil, then the
// flux kernel (surface_temp).
struct SoilResistanceColumn
{
    Real wind, theta_air, theta_skin, t_skin, q_air, z0, r_soil;
    bool include_wstar = false;
};

// What the kernel applied in one step.
struct AppliedFlux
{
    Real flux;     // u* q* upward [kg/kg m/s]
    Real source;   // (q_sat - q_air) / (r_a + r_soil) with the kernel's own r_a
    Real zeta;     // z_ref / L
    Real bracket;  // the kernel's ln(z_ref / z0) - psi_h, limited
    Real u_star;   // friction velocity [m/s]
};

std::vector<AppliedFlux>
steps_of_soil_resistance_column (const SoilResistanceColumn& col, const std::string& prefix,
                                 const int nsteps)
{
    using namespace erf_surface_moisture;
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    if (col.include_wstar) {
        pp.add("most.include_wstar", true);
        pp.add("most.pblh_calc", std::string("MYNN25"));
    }
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(make_qsurf_geometry(), true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    fields.set_surface_cell_pressure(Real(1.0e5), col.q_air);

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(col.t_skin);
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    moisture.setVal(Real(0.0));
    moisture.setVal(Real(1.0), SoilFactor, 1);
    moisture.setVal(no_flux_resistance, CanopyResistanceWithoutVPD, 1);
    moisture.setVal(col.r_soil, SoilResistance, 1);
    moisture.setVal(Real(1.0), GroundRelativeHumidity, 1);
    layer->get_mac_avg_ptr(0, 3)->setVal(col.theta_air);
    layer->get_mac_avg_ptr(0, 4)->setVal(col.q_air);
    layer->get_mac_avg_ptr(0, 5)->setVal(col.theta_air * (Real(1.0) + epsv * col.q_air));
    layer->get_mac_avg_ptr(0, 6)->setVal(col.wind);
    layer->get_t_surf(0)->setVal(col.theta_skin);
    layer->get_z0(0)->setVal(col.z0);
    if (col.include_wstar) { layer->get_pblh(0)->setVal(Real(1000.0)); }
    std::unique_ptr<MultiFab> z_phys_nd;
    layer->set_skin_temperature(0, &skin);

    // The soil-water factor of 1 gives the saturation mixing ratio at the skin.
    layer->set_skin_moisture(0, &moisture, false);
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    const Real q_sat = qsurf->max(0);
    layer->set_skin_moisture(0, &moisture, true);

    const surface_temp kernel(Real(0.0), Real(0.0), false, 2, true);
    std::vector<AppliedFlux> steps;
    for (int n = 0; n < nsteps; ++n) {
        layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
        layer->compute_fluxes(0, 25, fields.cons, kernel, true);
        const Real u_star = layer->get_u_star(0)->max(0);
        const Real flux = -u_star * layer->get_q_star(0)->max(0);
        const Real r_a = (qsurf->max(0) - col.q_air) / flux;
        steps.push_back({flux, (q_sat - col.q_air) / (r_a + col.r_soil),
                         layer->get_zref(0)->max(0) / layer->get_olen(0)->max(0),
                         r_a * KAPPA * u_star, u_star});
    }
    if (col.include_wstar) {
        pp.remove("most.include_wstar");
        pp.remove("most.pblh_calc");
    }
    return steps;
}

} // namespace

// Motivation: the surface mixing ratio of a column behind resistances is formed with an
// aerodynamic resistance, and the kernel divides by its own. With the resistance of the step
// before, moist ground cooler than hot dry air in light wind alternated each step between a
// stable layer with almost no flux and a windy one with ten times the soil's flux. The
// flux must be the soil's, and with the air and the skin held it must stay.
TEST(SurfaceLayer, FluxBehindResistancesIsItsSourcesAndSteady)
{
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-3);
    int stable = 0, unstable = 0;
    for (const Real wind : {Real(1.0), Real(2.0), Real(3.0), Real(8.0)}) {
        for (const Real cooler : {Real(-3.0), Real(0.0), Real(1.0), Real(2.0), Real(3.0), Real(4.0), Real(6.0)}) {
            for (const Real r_soil : {Real(30.0), Real(100.0), Real(400.0)}) {
                SCOPED_TRACE("wind " + std::to_string(wind) + ", skin cooler by " +
                             std::to_string(cooler) + " K, r_soil " + std::to_string(r_soil));
                const SoilResistanceColumn col{wind, Real(310.8), Real(310.8) - cooler,
                                               Real(310.8) - cooler, Real(0.0063), Real(0.05),
                                               r_soil};
                const auto steps = steps_of_soil_resistance_column(
                    col, "unit_surface_layer_steady_flux", 8);
                for (std::size_t n = 0; n < steps.size(); ++n) {
                    EXPECT_NEAR(steps[n].flux, steps[n].source, rtol * steps[n].source)
                        << "step " << n;
                }
                for (std::size_t n = 2; n < steps.size(); ++n) {
                    EXPECT_NEAR(steps[n].flux, steps[n-1].flux, Real(2.0e-3) * steps[n].flux)
                        << "step " << n;
                }
                (steps.back().zeta > Real(0.0) ? stable : unstable) += 1;
            }
        }
    }
    // Both stratifications were covered.
    EXPECT_GT(stable, 10);
    EXPECT_GT(unstable, 10);
}

// Motivation: where Ball-Berry leaves share the canopy air with the soil, one solution of that
// air can end as z/L changes, and no z/L then balances the sources. The surface mixing ratio
// must still be one with which the kernel keeps the z/L found; it moved far away otherwise, and
// the flux alternated.
TEST(SurfaceLayer, FluxOfACanopyBetweenTwoSolutionsIsSteady)
{
    using namespace erf_skin_moisture;
    const similarity_funs sfuns{};
    Sources src{};
    src.q_sat = Real(0.047203);
    src.q_air = Real(0.00677996);
    src.q_surf_before = src.q_air;
    src.f_veg = Real(0.75987);
    src.r_soil = Real(718.928);
    src.rh_ground = Real(0.827274);
    src.r_u_ustar = Real(194.886);
    src.use_ball_berry = true;
    src.leaf_area_index = Real(1.48033);
    src.leaf = erf_ball_berry::Leaf{
        Real(78.831), Real(312.273), Real(314.587), Real(1.0e5),
        erf_ball_berry::leaf_relative_humidity(src.q_air, src.q_sat, RdoRv),
        Real(76.2539), Real(6.0), Real(268.0)};
    src.set_canopy_resistance();
    const Air air{Real(28.0), Real(0.165219), Real(2.39456), Real(314.587),
                  Real(314.587) * (Real(1.0) + epsv * src.q_air), Real(312.273), src.q_air,
                  false, bogus_large_value};
    const Real c = std::log(air.z_ref / air.z0);

    // From a first call (0) and from a last step far away: the search ends less closely then
    for (const Real start : {Real(0.0), Real(20.0), Real(50.0), Real(90.0), Real(-20.0), Real(-60.0)}) {
        SCOPED_TRACE("start z/L " + std::to_string(start));
        Real u_star = (start == Real(0.0)) ? bogus_large_value : Real(0.2);
        Real olen = (start == Real(0.0)) ? bogus_large_value : air.z_ref / start;
        src.q_surf_before = src.q_air;
        Real flux_before = Real(0.0);
        bool between = false;
        for (int n = 0; n < 12; ++n) {
            const Solution sol = solve(sfuns, src, air, u_star, olen);
            // The two solutions, on either side of the jump. What is applied lies between them, and
            // the soil's share and the canopy resistance are those of the applied flux: the soil's
            // and the leaves' fluxes are the two solutions' in the same proportion.
            const Residual resid{sfuns, src, air, c, air.wind};
            const Real dz = sizeof(Real) == 8 ? Real(1.0e-6) : Real(1.0e-4);
            const erf_canopy_air::Surface a = resid.at(sol.zeta - dz).surface;
            const erf_canopy_air::Surface b = resid.at(sol.zeta + dz).surface;
            const Real dq = b.q_surf - a.q_surf;
            if (std::abs(dq) > Real(0.05) * src.q_air) {
                between = true;
                const Real w = (sol.surface.q_surf - a.q_surf) / dq;
                EXPECT_GE(w, Real(0.0));
                EXPECT_LE(w, Real(1.0));
                const auto soil = [&] (const erf_canopy_air::Surface& x) {
                    return x.ground_share * (x.q_surf - src.q_air);
                };
                const auto leaves = [&] (const erf_canopy_air::Surface& x) {
                    return (Real(1.0) - x.ground_share) * (x.q_surf - src.q_air);
                };
                const Real tol = Real(1.0e-3) * (sol.surface.q_surf - src.q_air);
                EXPECT_NEAR(soil(sol.surface), (Real(1.0) - w) * soil(a) + w * soil(b), tol);
                // The leaves' flux times r_c is f_veg (q_sat - q_c) r_a, linear in q_c
                EXPECT_NEAR(leaves(sol.surface) * sol.surface.r_c,
                            (Real(1.0) - w) * leaves(a) * a.r_c + w * leaves(b) * b.r_c,
                            tol * sol.surface.r_c);
            }
            // The kernel's equation with this mixing ratio: it stays within its tolerance, 1e-3.
            const Real thv_s = air.theta_surf * (Real(1.0) + epsv * sol.surface.q_surf);
            const Real rib = CONST_GRAV * air.z_ref / air.theta * (air.theta_v - thv_s) /
                             (air.wind * air.wind);
            EXPECT_LT(std::abs(most_rib_resid(sfuns, c, rib, sol.zeta)), Real(2.0e-3)) << "step " << n;
            const Real flux = (sol.surface.q_surf - src.q_air) /
                              transfer_at(sfuns, c, air.wind, sol.zeta).r_a;
            if (n > 1) { EXPECT_NEAR(flux, flux_before, Real(0.02) * flux) << "step " << n; }
            flux_before = flux;
            u_star = sol.u_star;
            olen = air.z_ref / sol.zeta;
            src.q_surf_before = sol.surface.q_surf;
        }
        EXPECT_TRUE(between);
    }
}

// Motivation: the kernel limits its Richardson number to +-4. A mixing ratio formed from its
// equation without that limit would give the kernel another number than the one it was formed
// with, and the kernel would leave the z/L.
TEST(SurfaceLayer, MixingRatioOfTheKernelKeepsItsRichardsonLimit)
{
    using namespace erf_skin_moisture;
    const similarity_funs sfuns{};
    const Sources src{};
    const Air air{Real(20.0), Real(1.0), Real(0.2), Real(300.0),
                  Real(300.0) * (Real(1.0) + epsv * Real(0.01)), Real(300.0), Real(0.01),
                  false, bogus_large_value};
    const Real c = std::log(air.z_ref / air.z0);
    const Residual resid{sfuns, src, air, c, air.wind};
    for (const Real zeta : {Real(-60.0), Real(-0.5), Real(0.5)}) {
        const Real thv_s = air.theta_surf * (Real(1.0) + epsv * resid.q_surf_of_kernel(zeta));
        const Real rib = CONST_GRAV * air.z_ref / air.theta * (air.theta_v - thv_s) /
                         (air.wind * air.wind);
        EXPECT_LE(std::abs(rib), Real(4.0) * Real(1.001)) << zeta;
        const Real cm = most_bracket(c, sfuns.calc_psi_m2(zeta));
        const Real exact = zeta * most_bracket(c, sfuns.calc_psi_h2(zeta)) / (cm * cm);
        const Real limited = std::max(Real(-4.0), std::min(Real(4.0), exact));
        EXPECT_NEAR(rib, limited, Real(1.0e-2)) << zeta;
    }
}

// Motivation: the kernel visits a ghost column by the ghost's own land mask. Next to a coast on
// a domain edge a water ghost beside a land column must keep its own u* and L, from which its
// water kernel starts; a land ghost takes the land column's. And a neutral column gets a finite L
// (the 10 m wind and 2 m diagnostics refuse an infinite one), not the value that marks a column
// without a flux yet.
TEST(SurfaceLayer, SkinMoistureLeavesTheFluxStateOfWaterGhostsAlone)
{
    using namespace erf_surface_moisture;
    const std::string prefix = "unit_surface_layer_water_ghost";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.roughness_type_sea", std::string("constant"));
    const Orientation face(Direction::z, Orientation::low);
    // One grid: a ghost column of a second one would be a valid column of the first
    SurfaceLayerFields fields(make_qsurf_geometry(), false);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
    const Real q_air = Real(0.01);
    fields.set_surface_cell_pressure(Real(1.0e5), q_air);

    // Water in every ghost column with j below the domain
    const int jlo = fields.domain.smallEnd(1);
    iMultiFab& mask = *fields.lmask[0];
    for (MFIter mfi(mask); mfi.isValid(); ++mfi) {
        Box water = mfi.fabbox();
        water.setBig(1, jlo - 1);
        mask[mfi].template setVal<RunOn::Device>(0, water & mfi.fabbox(), 0, 1);
    }

    MultiFab* qsurf = layer->get_q_surf(0);
    MultiFab skin(qsurf->boxArray(), qsurf->DistributionMap(), 1, qsurf->nGrowVect());
    skin.setVal(Real(300.0));
    MultiFab moisture(qsurf->boxArray(), qsurf->DistributionMap(), NumComponents,
                      qsurf->nGrowVect());
    moisture.setVal(Real(0.0));
    moisture.setVal(Real(1.0), SoilFactor, 1);
    moisture.setVal(no_flux_resistance, CanopyResistanceWithoutVPD, 1);
    // No flux from the soil at all: with equal temperatures the layer is neutral
    moisture.setVal(no_flux_resistance, SoilResistance, 1);
    moisture.setVal(Real(1.0), GroundRelativeHumidity, 1);
    layer->get_mac_avg_ptr(0, 3)->setVal(Real(300.0));
    layer->get_mac_avg_ptr(0, 4)->setVal(q_air);
    layer->get_mac_avg_ptr(0, 5)->setVal(Real(300.0) * (Real(1.0) + epsv * q_air));
    layer->get_mac_avg_ptr(0, 6)->setVal(Real(5.0));
    layer->get_t_surf(0)->setVal(Real(300.0));
    layer->get_z0(0)->setVal(Real(0.1));
    const Real u_before = Real(0.123), l_before = Real(-45.0);
    layer->get_u_star(0)->setVal(u_before);
    layer->get_olen(0)->setVal(l_before);
    std::unique_ptr<MultiFab> z_phys_nd;
    layer->set_skin_temperature(0, &skin);
    layer->set_skin_moisture(0, &moisture, true);
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);

    const int ihi = fields.domain.bigEnd(0);
    for (int i = fields.domain.smallEnd(0); i <= ihi; ++i) {
        SCOPED_TRACE(i);
        const IntVect land(AMREX_D_DECL(i, jlo, 0));
        const IntVect water(AMREX_D_DECL(i, jlo - 1, 0));
        EXPECT_NE(mf_grown_value(*layer->get_u_star(0), land), u_before);
        EXPECT_GT(std::abs(mf_grown_value(*layer->get_olen(0), land)), Real(1.0e6));
        EXPECT_EQ(mf_grown_value(*layer->get_u_star(0), water), u_before);
        EXPECT_EQ(mf_grown_value(*layer->get_olen(0), water), l_before);
    }
    // A land ghost beyond the other edge takes its land neighbor's
    const int jhi = fields.domain.bigEnd(1);
    const IntVect land(AMREX_D_DECL(ihi, jhi, 0));
    const IntVect ghost(AMREX_D_DECL(ihi, jhi + 1, 0));
    EXPECT_EQ(mf_grown_value(*layer->get_u_star(0), ghost), mf_grown_value(*layer->get_u_star(0), land));

    // From an exactly neutral column the result is exactly neutral
    layer->get_olen(0)->setVal(std::numeric_limits<Real>::infinity());
    layer->fill_qsurf_with_skin_moisture(0, fields.cons, z_phys_nd);
    EXPECT_EQ(mf_grown_value(*layer->get_olen(0), land), immersed_neutral_obukhov_length);
    pp.remove("most.roughness_type_sea");
}

// Motivation: where z_ref is only a few roughness lengths the kernel limits its log-law
// bracket at half the neutral one, down to 1/2 (most_bracket). A resistance limited at 1
// instead gave the air up to twice the soil's flux in light unstable wind.
TEST(SurfaceLayer, FluxBehindResistancesIsItsSourcesOverHighRoughness)
{
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-9) : Real(1.0e-3);
    for (const Real z0 : {Real(0.15), Real(0.2), Real(0.25)}) {
        SCOPED_TRACE("z0 " + std::to_string(z0));
        const SoilResistanceColumn col{Real(0.5), Real(300.0), Real(312.0), Real(312.0),
                                       Real(0.006), z0, Real(50.0)};
        const auto steps = steps_of_soil_resistance_column(
            col, "unit_surface_layer_rough_flux", 6);
        for (std::size_t n = 0; n < steps.size(); ++n) {
            EXPECT_NEAR(steps[n].flux, steps[n].source, rtol * steps[n].source) << "step " << n;
        }
        // The kernel's bracket is below the old limit, so the check means something.
        EXPECT_LT(steps.back().bracket, Real(0.98));
    }
}

// Motivation: with most.include_wstar the kernel adds a convective velocity to the wind, from
// the flux itself, so the wind of its aerodynamic resistance is not the averaged one.
TEST(SurfaceLayer, FluxBehindResistancesIsItsSourcesWithWstar)
{
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-6) : Real(1.0e-3);
    for (const Real warmer : {Real(-2.0), Real(-0.3), Real(0.2), Real(1.0), Real(6.0)}) {
        SCOPED_TRACE("skin warmer by " + std::to_string(warmer) + " K");
        SoilResistanceColumn col{Real(0.5), Real(300.0), Real(300.0) + warmer,
                                 Real(300.0) + warmer, Real(0.006), Real(0.01), Real(100.0)};
        const auto without = steps_of_soil_resistance_column(
            col, "unit_surface_layer_no_wstar_flux", 6);
        col.include_wstar = true;
        const auto steps = steps_of_soil_resistance_column(
            col, "unit_surface_layer_wstar_flux", 6);
        for (std::size_t n = 0; n < steps.size(); ++n) {
            EXPECT_NEAR(steps[n].flux, steps[n].source, rtol * steps[n].source) << "step " << n;
        }
        // Over warm ground w* raises u*, so the check means something
        if (warmer > Real(0.0)) {
            EXPECT_GT(steps.back().u_star, Real(1.05) * without.back().u_star);
        }
    }
}

// Motivation: w* goes as the cube root of the virtual heat flux, so where that flux is near zero
// (a skin a little cooler than the air, the vapor making up for it) a plain iteration on the
// wind can cycle between two values and leave a flux that is not its sources'.
TEST(SurfaceLayer, FluxBehindResistancesIsItsSourcesWithWstarNearZeroHeatFlux)
{
    const Real rtol = sizeof(Real) == 8 ? Real(1.0e-3) : Real(3.0e-2);
    for (const Real wind : {Real(0.1), Real(0.3)}) {
        for (const Real r_soil : {Real(20.0), Real(100.0)}) {
            for (int n = 0; n <= 60; ++n) {
                const Real cooler = Real(0.05) * Real(n);
                SCOPED_TRACE("wind " + std::to_string(wind) + ", r_soil " +
                             std::to_string(r_soil) + ", cooler by " + std::to_string(cooler));
                const SoilResistanceColumn col{wind, Real(300.0), Real(300.0) - cooler,
                                               Real(300.0) - cooler, Real(0.003), Real(0.01),
                                               r_soil, true};
                const auto steps = steps_of_soil_resistance_column(
                    col, "unit_surface_layer_wstar_zero_flux", 3);
                for (const auto& step : steps) {
                    EXPECT_NEAR(step.flux, step.source, rtol * step.source);
                }
            }
        }
    }
}

// Motivation: a terrain-following z-high boundary must use the local upper
// W-face height with a negative signed offset. This independent oracle makes
// the upper-face pressure differ materially from both p_cc and the old
// ground-relative Compute_Zrel_AtCellCenter path.
TEST(SurfaceLayer, QsurfUsesLocalSignedZHighFacePressure)
{
    const std::string prefix = "unit_surface_layer_qsurf_zhigh_geometry";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.roughness_type_sea", std::string("constant"));
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::high);
    SurfaceLayerFields fields(geom, true);
    fields.lmask[0]->setVal(0);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), "unit_surface_layer_qsurf_zhigh_geometry",
        true, false);

    BoxArray node_ba(fields.ba);
    node_ba.convert(IntVect::TheNodeVector());
    auto z_phys_nd = std::make_unique<MultiFab>(node_ba, fields.dm, 1, 0);
    set_quadratic_node_heights(*z_phys_nd);

    // For the three-cell fixture, z_cc(k=2)-z_upper_face(k=3) = 6.5-9 = -2.5.
    constexpr Real local_delta_z = Real(-2.5);
    const Real pressure = expected_surface_pressure(geom, face, local_delta_z);
    const Real surface_theta = test_surface_temperature *
        std::pow(p_0 / pressure, RdoCp);
    layer->get_t_surf(0)->setVal(surface_theta);
    layer->fill_qsurf_with_qsat(0, fields.cons, z_phys_nd);

    const Real expected = expected_qsat(geom, face, local_delta_z);
    EXPECT_GT(check_qsurf_values(
        fields, *layer->get_q_surf(0), face, expected), Long(0));
    pp.remove("most.roughness_type_sea");
}

// Motivation: lateral and tangential ghost cells are not authoritative
// physical surface state. An invalid halo must be ignored without raising the
// collective fatal flag, while the valid physical z-high slab still receives
// qsat values.
TEST(SurfaceLayer, QsurfInvalidHaloIsNonfatal)
{
    const std::string prefix = "unit_surface_layer_qsurf_invalid_halo";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.roughness_type_sea", std::string("constant"));
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::high);
    SurfaceLayerFields fields(geom, true);
    fields.lmask[0]->setVal(0);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), "unit_surface_layer_qsurf_invalid_halo",
        true, false);
    const Real pressure = expected_surface_pressure(geom, face);
    const Real surface_theta = test_surface_temperature *
        std::pow(p_0 / pressure, RdoCp);
    layer->get_t_surf(0)->setVal(surface_theta);

    bool injected = false;
    for (MFIter mfi(fields.cons, false); mfi.isValid() && !injected; ++mfi) {
        Box ghost = mfi.validbox();
        ghost.grow(1);
        const IntVect point(ghost.bigEnd(0), ghost.smallEnd(1), mfi.validbox().bigEnd(2));
        if (mfi.fabbox().contains(point) && !mfi.validbox().contains(point)) {
            fields.cons[mfi].setVal<RunOn::Device>(
                Real(0.0), Box(point, point), Rho_comp, 1);
            injected = true;
        }
    }
    ASSERT_TRUE(injected);
    layer->fill_qsurf_with_qsat(0, fields.cons, nullptr);

    const Real expected = expected_qsat(geom, face);
    EXPECT_GT(check_qsurf_values(
        fields, *layer->get_q_surf(0), face, expected), Long(0));
    pp.remove("most.roughness_type_sea");
}

// Motivation: lateral-face qsat uses a grown tangential halo, so an invalid
// state value just outside the physical face must be ignored rather than
// treated as an authoritative conversion failure. This direct x-low case
// complements the z-high halo regression and verifies that the physical slab
// still receives the independent p_cc pressure oracle.
TEST(SurfaceLayer, QsurfLateralInvalidHaloIsNonfatal)
{
    const std::string prefix = "unit_surface_layer_qsurf_lateral_invalid_halo";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.roughness_type_sea", std::string("constant"));
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::x, Orientation::low);
    SurfaceLayerFields fields(geom, true);
    fields.lmask[0]->setVal(0);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), prefix, true, false);
    const Real pressure = expected_surface_pressure(geom, face);
    const Real surface_theta = test_surface_temperature *
        std::pow(p_0 / pressure, RdoCp);
    layer->get_t_surf(0)->setVal(surface_theta);

    bool injected = false;
    for (MFIter mfi(fields.cons, false); mfi.isValid() && !injected; ++mfi) {
        const Box& source = mfi.validbox();
        if (source.smallEnd(0) != geom.Domain().smallEnd(0)) { continue; }
        const IntVect point(source.smallEnd(0), source.smallEnd(1) - 1,
                            source.smallEnd(2));
        if (mfi.fabbox().contains(point) && !source.contains(point)) {
            fields.cons[mfi].setVal<RunOn::Device>(
                Real(0.0), Box(point, point), Rho_comp, 1);
            injected = true;
        }
    }
    ASSERT_TRUE(injected);

    layer->fill_qsurf_with_qsat(0, fields.cons, nullptr);
    EXPECT_GT(check_qsurf_values(
        fields, *layer->get_q_surf(0), face, expected_qsat(geom, face)), Long(0));
    pp.remove("most.roughness_type_sea");
}

// Motivation: MOST's prescribed surface value is already potential
// temperature. A pressure-dependent conversion at this producer would change
// the long-standing MOST flux contract.
TEST(SurfaceLayer, PrescribedMostSurfaceTemperatureRemainsPotentialTemperature)
{
    ScopedSurfaceLayerParams params("unit_surface_layer_most_theta");
    SurfaceLayerFields fields;
    const Orientation face(Direction::z, Orientation::low);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), "unit_surface_layer_most_theta");

    const IntVect point = face_point(fields.domain, face);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), point), test_surface_temperature);
}

// Motivation: the prescribed MOST heating rate is a tendency of the stored
// potential temperature, so it must not be Exner-converted either.
TEST(SurfaceLayer, PrescribedMostHeatingRateRemainsPotentialTemperatureTendency)
{
    const std::string prefix = "unit_surface_layer_most_heating";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.surf_heating_rate", Real(3600.0));

    SurfaceLayerFields fields;
    const Orientation face(Direction::z, Orientation::low);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix);
    layer->update_fluxes(0, 2.0, 2.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const IntVect point = face_point(fields.domain, face);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), point), test_surface_temperature + Real(2.0));
    pp.remove("most.surf_heating_rate");
}

// Motivation: the heating rate is applied from the start of the simulation.  The time
// since the start of the lower-boundary data includes start_time, which with a dated
// start and no wrflowinp file is an epoch time, so it must not be what is used.
TEST(SurfaceLayer, PrescribedMostHeatingRateUsesElapsedSimulationTime)
{
    const std::string prefix = "unit_surface_layer_most_heating_dated";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.surf_heating_rate", Real(3600.0));

    SurfaceLayerFields fields;
    const Orientation face(Direction::z, Orientation::low);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix);
    // 2 s into a run that started 2026-10-22 00:00 UTC
    layer->update_fluxes(0, 2.0, 1792627200.0 + 2.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const IntVect point = face_point(fields.domain, face);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), point), test_surface_temperature + Real(2.0));
    pp.remove("most.surf_heating_rate");
}

// Motivation: most.abs_surf_temp is an absolute temperature, which MOST needs as the
// potential temperature at the pressure of the surface.  The expected value is
// T (p_0/p)^(R_d/c_p) at the surface pressure set below, not ERF's own conversion.
TEST(SurfaceLayer, AbsoluteSurfaceTemperatureIsConvertedWithSurfacePressure)
{
    const std::string prefix = "unit_surface_layer_abs_surf_temp";
    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));

    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix);

    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    const IntVect point = face_point(fields.domain, face);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);
}

// Motivation: with most.abs_surf_temp the heating rate changes the absolute
// temperature, from the start of the simulation, and the result follows the
// surface pressure of the step it is converted on.
TEST(SurfaceLayer, AbsoluteSurfaceHeatingRateUsesElapsedTimeAndCurrentPressure)
{
    const std::string prefix = "unit_surface_layer_abs_heating";
    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));
    ParmParse pp(prefix);
    pp.add("most.surf_heating_rate", Real(3600.0));

    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    const Real dz_half = myhalf * geom.CellSize(2);
    fields.set_surface_cell_pressure(Real(0.9) * p_0 - test_rho * CONST_GRAV * dz_half);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix);

    const Real pressure = Real(0.8) * p_0;
    fields.set_surface_cell_pressure(pressure - test_rho * CONST_GRAV * dz_half);
    // 2 s into a run that started 2026-10-22 00:00 UTC
    layer->update_fluxes(0, 2.0, 1792627200.0 + 2.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const Real expected_theta = Real(292.0) * std::pow(p_0 / pressure, RdoCp);
    const IntVect point = face_point(fields.domain, face);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);
    pp.remove("most.surf_heating_rate");
}

// Motivation: bulk_coeff fluxes read t_surf without selecting the surface-temperature
// formulation, so most.abs_surf_temp used to be rejected for them.  A fixed absolute
// temperature (a fixed SST) must give a surface potential temperature that follows the
// surface pressure of the step it is converted on.
TEST(SurfaceLayer, BulkCoeffAbsoluteSurfaceTemperatureFollowsCurrentPressure)
{
    const std::string prefix = "unit_surface_layer_bulk_abs_surf_temp";
    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));
    ParmParse pp(prefix);
    pp.add("surface_layer.flux_type", std::string("bulk_coeff"));
    pp.add("most.Cd", Real(0.0014));
    pp.add("most.Ch", Real(0.0012));
    pp.add("most.Cq", Real(0.0012));
    pp.add("most.surf_moist", Real(0.008));

    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    const Real dz_half = myhalf * geom.CellSize(2);
    const IntVect point = face_point(fields.domain, face);

    const Real p_init = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(p_init - test_rho * CONST_GRAV * dz_half);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix);
    const Real theta_init = Real(290.0) * std::pow(p_0 / p_init, RdoCp);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), theta_init,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * theta_init);

    const Real pressure = Real(0.8) * p_0;
    fields.set_surface_cell_pressure(pressure - test_rho * CONST_GRAV * dz_half);
    layer->update_fluxes(0, 2.0, 2.0, fields.cons, nullptr, fields.no_walldist, 20);

    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);

    pp.remove("surface_layer.flux_type");
    pp.remove("most.Cd");
    pp.remove("most.Ch");
    pp.remove("most.Cq");
    pp.remove("most.surf_moist");
}

// Motivation: bulk_coeff converts most.abs_surf_temp even though it uses an adiabatic
// theta calculation. A dry update must still validate that conversion before calculating
// fluxes, and a later failed update must not consume the previous update's t_surf value.
TEST(SurfaceLayer, DryBulkCoeffAbsoluteTemperatureChecksConversionBeforeFlux)
{
    const std::string prefix = "unit_surface_layer_bulk_abs_bad_state";
    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));
    ParmParse pp(prefix);
    pp.add("surface_layer.flux_type", std::string("bulk_coeff"));
    pp.add("most.Cd", Real(0.0014));
    pp.add("most.Ch", Real(0.0012));
    pp.add("most.Cq", Real(0.0012));
    pp.add("most.surf_moist", Real(0.008));

    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    const Real dz_half = myhalf * geom.CellSize(2);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(pressure - test_rho * CONST_GRAV * dz_half);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false);

    // A successful update leaves a valid converted temperature for a second update.
    layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                         fields.no_walldist, 20);
    const IntVect point = face_point(fields.domain, face);
    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);

    // If this update gets past the conversion check, bulk_coeff will change u_star and
    // use the stale t_surf from the previous successful update.
    constexpr Real untouched_ustar = Real(-91.0);
    layer->get_u_star(0)->setVal(untouched_ustar);
    Gpu::streamSynchronize();
    fields.cons.setVal(Real(0.0), RhoTheta_comp, 1);

    testing::internal::CaptureStdout();
    {
        ScopedThrowOnAbort throw_on_abort;
        EXPECT_THROW(layer->update_fluxes(0, 1.0, 1.0, fields.cons, nullptr,
                                          fields.no_walldist, 20),
                     amrex::RuntimeError);
    }
    const std::string report = testing::internal::GetCapturedStdout();
    EXPECT_NE(report.find("SurfaceLayer temperature update"), std::string::npos) << report;
    EXPECT_NE(report.find("(rho theta) of the state cell is not usable"),
              std::string::npos) << report;
    EXPECT_EQ(mf_value(*layer->get_u_star(0), point), untouched_ustar);

    pp.remove("surface_layer.flux_type");
    pp.remove("most.Cd");
    pp.remove("most.Ch");
    pp.remove("most.Cq");
    pp.remove("most.surf_moist");
}

// Motivation: a surface temperature that is given must select the boundary condition
// or stop the run.  A non-positive value used to be treated as not given, so it was
// silently ignored, and alongside another key it bypassed the one-key check.
TEST(SurfaceLayer, SurfaceTemperatureKeysAreRejectedWhenInvalidOrRepeated)
{
    const Orientation face(Direction::z, Orientation::low);
    struct Case { const char* name; const char* key; Real value; bool with_pot; const char* why; };
    const char* positive = "must be positive";
    const char* only_one = "Specify only one";
    const Case cases[] = {
        {"abs_zero",          "most.abs_surf_temp", Real( 0.0),  false, positive},
        {"abs_negative",      "most.abs_surf_temp", Real(-5.0),  false, positive},
        {"pot_zero",          "most.pot_surf_temp", Real( 0.0),  false, positive},
        {"abs_zero_with_pot", "most.abs_surf_temp", Real( 0.0),  true,  only_one},
        {"abs_with_pot",      "most.abs_surf_temp", Real(290.0), true,  only_one},
        {"old_with_pot",      "most.surf_temp",     Real(300.0), true,  only_one},
    };
    for (const auto& c : cases) {
        SCOPED_TRACE(c.name);
        const std::string prefix = std::string("unit_surface_layer_bad_st_") + c.name;
        ParmParse pp(prefix);
        pp.add("most.average_policy", 0);
        pp.add("most.z0", Real(0.1));
        pp.add(c.key, c.value);
        if (c.with_pot) { pp.add("most.pot_surf_temp", Real(300.0)); }

        SurfaceLayerFields fields;
        expect_abort_mentioning([&] {
            static_cast<void>(fields.prepare_layer(face, active_faces({face}), prefix));
        }, c.why);

        pp.remove("most.average_policy");
        pp.remove("most.z0");
        pp.remove(c.key);
        if (c.with_pot) { pp.remove("most.pot_surf_temp"); }
    }
}

// Motivation: most.use_sfc_fluxes turns the fluxes custom after the constructor has
// checked most.abs_surf_temp against most.flux_type, and the file then supplies the
// heat flux, so the prescribed temperature would be ignored.
TEST(SurfaceLayer, AbsoluteSurfaceTemperatureRejectsSurfaceFluxFile)
{
    const std::string prefix = "unit_surface_layer_abs_sfc_fluxes";
    const auto file = std::filesystem::path(
        erf_gtest_temp_path("erf_surface_layer_abs_sfc_fluxes_" + std::to_string(sizeof(Real))).string() + ".txt");
    ScopedTestFile cleanup(file);
    {
        std::ofstream out(file);
        ASSERT_TRUE(out.good());
        out << "day sst(K) H LE TAU\n0.0 290.0 10.0 20.0 0.1\n1.0 290.0 10.0 20.0 0.1\n";
    }

    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));
    ParmParse pp(prefix);
    pp.add("most.use_sfc_fluxes", true);
    pp.add("most.sfc_file", file.string());

    SurfaceLayerFields fields;
    const Orientation face(Direction::z, Orientation::low);
    expect_abort_mentioning([&] {
        static_cast<void>(fields.prepare_layer(face, active_faces({face}), prefix));
    }, "most.abs_surf_temp cannot be combined with most.use_sfc_fluxes");

    pp.remove("most.use_sfc_fluxes");
    pp.remove("most.sfc_file");
}

// Motivation: the file's H and LE already carry the density, so most.rhosurf would
// multiply them by the density a second time.
TEST(SurfaceLayer, SurfaceFluxFileRejectsRhoSurf)
{
    const std::string prefix = "unit_surface_layer_sfc_fluxes_rhosurf";
    const auto file = std::filesystem::path(
        erf_gtest_temp_path("erf_surface_layer_sfc_fluxes_rhosurf_" + std::to_string(sizeof(Real))).string() + ".txt");
    ScopedTestFile cleanup(file);
    {
        std::ofstream out(file);
        ASSERT_TRUE(out.good());
        out << "day sst(K) H LE TAU\n0.0 290.0 10.0 20.0 0.1\n1.0 290.0 10.0 20.0 0.1\n";
    }

    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.use_sfc_fluxes", true);
    pp.add("most.sfc_file", file.string());
    pp.add("most.rhosurf", Real(1.2));

    SurfaceLayerFields fields;
    const Orientation face(Direction::z, Orientation::low);
    expect_abort_mentioning([&] {
        static_cast<void>(fields.prepare_layer(face, active_faces({face}), prefix));
    }, "most.rhosurf cannot be combined with most.use_sfc_fluxes");

    pp.remove("most.use_sfc_fluxes");
    pp.remove("most.sfc_file");
    pp.remove("most.rhosurf");
}

// Motivation: the sfc-file SST fill writes the SST over water and uses the prescribed
// value over land as a potential temperature, so an absolute one would be misread.
TEST(SurfaceLayer, AbsoluteSurfaceTemperatureRejectsSfcFileSst)
{
    const std::string prefix = "unit_surface_layer_abs_sfc_sst";
    const auto file = std::filesystem::path(
        erf_gtest_temp_path("erf_surface_layer_abs_sfc_sst_" + std::to_string(sizeof(Real))).string() + ".txt");
    ScopedTestFile cleanup(file);
    {
        std::ofstream out(file);
        ASSERT_TRUE(out.good());
        out << "day sst(K)\n0.0 290.0\n1.0 290.0\n";
    }

    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));
    ParmParse pp(prefix);
    pp.add("most.use_sfc_sst", true);
    pp.add("most.sfc_file", file.string());

    SurfaceLayerFields fields;
    const Orientation face(Direction::z, Orientation::low);
    expect_abort_mentioning([&] {
        static_cast<void>(fields.prepare_layer(face, active_faces({face}), prefix));
    }, "most.abs_surf_temp cannot be combined with SST/TSK or sfc-file SST input");

    pp.remove("most.use_sfc_sst");
    pp.remove("most.sfc_file");
}

// Motivation: the lower-boundary SST/TSK fill uses the prescribed value as its land
// temperature, which is a potential temperature there.  The combination is rejected
// at level setup, before any step uses it.
TEST(SurfaceLayer, AbsoluteSurfaceTemperatureRejectsLowerBoundarySst)
{
    const std::string prefix = "unit_surface_layer_abs_lowbdy_sst";
    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));

    SurfaceLayerFields fields;
    fields.sst_data.push_back(std::make_unique<MultiFab>(
        collapse_z(fields.ba), fields.dm, 1, 0));
    fields.sst_data[0]->setVal(Real(290.0));
    const Orientation face(Direction::z, Orientation::low);
    expect_abort_mentioning([&] {
        static_cast<void>(fields.prepare_layer(face, active_faces({face}), prefix,
                                               false, false));
    }, "most.abs_surf_temp cannot be combined with SST/TSK or sfc-file SST input");
}

// Motivation: the conversion divides by the density of the lowest cell.  A state that
// cannot give a pressure must reach the conversion diagnostic, as on the SST paths,
// rather than a floating-point trap or a surface temperature built from it.
TEST(SurfaceLayer, AbsoluteSurfaceTemperatureReportsUnusableState)
{
    const std::string prefix = "unit_surface_layer_abs_bad_state";
    ScopedSurfaceLayerParams params(prefix.c_str(), "most.abs_surf_temp", Real(290.0));

    const Orientation face(Direction::z, Orientation::low);
    for (const Real bad_rho : {Real(0.0), Real(-1.0),
                               std::numeric_limits<Real>::quiet_NaN()}) {
        SCOPED_TRACE(bad_rho);
        SurfaceLayerFields fields(make_qsurf_geometry());
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix,
                                          true, false);
        fields.cons.setVal(bad_rho, Rho_comp, 1);

        testing::internal::CaptureStdout();
        {
            ScopedThrowOnAbort throw_on_abort;
            EXPECT_THROW(layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                                              fields.no_walldist, 20),
                         amrex::RuntimeError);
        }
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("SurfaceLayer surface humidity update"), std::string::npos)
            << report;
        EXPECT_NE(report.find("density of the state cell"), std::string::npos) << report;
    }
}

// Motivation: by default Noah-MP's t_sfc, an absolute radiative temperature
// owned by the radiation path, is not adopted as MOST's thermal boundary; the
// configured MOST theta remains the fallback.
TEST(SurfaceLayer, NoahRadiativeSurfaceTemperatureIsNotAdoptedByDefault)
{
    const Orientation face(Direction::z, Orientation::low);
    ScopedSurfaceLayerParams params("unit_surface_layer_noah_t_sfc");
    SurfaceLayerFields fields;
    auto layer = fields.prepare_layer(
        face, active_faces({face}), "unit_surface_layer_noah_t_sfc",
        false, true, "t_sfc", Real(290.0));

    const IntVect point = face_point(fields.domain, face);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), point), test_surface_temperature);
}

// Motivation: by default an LSM tsurf field is copied into t_surf as it is,
// with no pressure conversion.
TEST(SurfaceLayer, LsmTsurfFieldIsCopiedUnchangedByDefault)
{
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    ScopedSurfaceLayerParams params("unit_surface_layer_lsm_tsurf_default");
    SurfaceLayerFields fields(geom);
    fields.set_surface_cell_pressure(Real(0.9) * p_0);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), "unit_surface_layer_lsm_tsurf_default",
        false, true, "tsurf", Real(290.0));

    const IntVect point = face_point(fields.domain, face);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), point), Real(290.0));
}

// Motivation: with most.use_lsm_skin_temperature, Noah-MP publishes its skin
// temperature as the absolute field t_sfc and SLM publishes tsurf the same way.
// The SurfaceLayer adopts them and converts to potential temperature at the
// surface pressure, so the value MOST sees is theta, as for every other thermal
// boundary.
TEST(SurfaceLayer, AbsoluteLsmSkinTemperatureIsConvertedWhenEnabled)
{
    for (const std::string name : {"t_sfc", "tsurf"}) {
        const std::string prefix = "unit_surface_layer_lsm_abs_" + name;
        const Geometry geom = make_qsurf_geometry();
        const Orientation face(Direction::z, Orientation::low);
        ScopedSurfaceLayerParams params(prefix.c_str());
        ParmParse pp(prefix);
        pp.add("most.use_lsm_skin_temperature", true);
        SurfaceLayerFields fields(geom);
        const Real pressure = Real(0.9) * p_0;
        fields.set_surface_cell_pressure(
            pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
        auto layer = fields.prepare_layer(
            face, active_faces({face}), prefix, false, true, name, Real(290.0));

        const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
        const IntVect point = face_point(fields.domain, face);
        EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                    Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta)
            << name;
        pp.remove("most.use_lsm_skin_temperature");
    }
}

// Motivation (#4301): with LSM fluxes, u*, t*, q* and L come from the LSM in the valid
// columns, but compute_fluxes writes MOST values over the grown box and the planar fill
// refills only interior and periodic ghosts.  A ghost column at a coarse/fine boundary
// (here the grids cover only part of the domain) or at a non-periodic domain edge must
// hold the LSM-derived values of the nearest valid column, not MOST values.  The LSM
// fluxes have no ghost cells and vary by column, so a ghost read from the wrong column,
// or from outside the flux arrays, also fails.
TEST(SurfaceLayer, LsmDerivedParametersFillCoarseFineAndEdgeGhostColumns)
{
    const std::string prefix = "unit_surface_layer_lsm_flux_ghosts";
    ScopedSurfaceLayerParams params(prefix.c_str());

    const Box domain(IntVect(0), IntVect(AMREX_D_DECL(7, 7, 3)));
    const RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                           {AMREX_D_DECL(8.0, 8.0, 4.0)});
    const Array<int, AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(0, 0, 0)};
    const Geometry geom(domain, &real_box, 0, is_periodic.data());
    // The fine grids stop at i = 3, so i = 4 is a coarse/fine ghost column
    const BoxArray grids(Box(IntVect(0), IntVect(AMREX_D_DECL(3, 7, 3))));
    SurfaceLayerFields fields(geom, false, RhoQ1_comp + 1, grids);
    // The fixture sets the state in the valid cells only; a run fills the ghost cells
    // from the coarse level or the boundary conditions, and they are read here
    const IntVect ng = fields.cons.nGrowVect();
    fields.cons.setVal(test_rho, Rho_comp, 1, ng);
    fields.cons.setVal(test_rho_theta, RhoTheta_comp, 1, ng);
    fields.cons.setVal(test_rho * test_qv, RhoQ1_comp, 1, ng);

    // Each flux is its scale times a factor that varies by column
    const char* names[] = {"t_flux", "q_flux", "tau13", "tau23"};
    const Real scales[] = {Real(0.01), Real(1.0e-5), Real(0.04), Real(-0.02)};
    auto column_factor = [] (const int i, const int j) {
        return Real(1.0) + Real(0.25) * static_cast<Real>(i)
                         + Real(0.125) * static_cast<Real>(j);
    };
    for (int n = 0; n < 4; ++n) {
        // No ghost cells, as for the land models
        auto mf = std::make_unique<MultiFab>(collapse_z(fields.ba), fields.dm, 1, 0);
        set_lsm_flux_columns(*mf, scales[n]);
        fields.lsm_flux_data.push_back(std::move(mf));
        fields.lsm_flux_names.push_back(names[n]);
    }

    const Orientation face(Direction::z, Orientation::low);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false);
    // compute_sfc_params_from_lsm_fluxes runs only once the LSM has advanced
    layer->update_fluxes(0, 1.0, 1.0, fields.cons, nullptr, fields.no_walldist, 20);

    const Real eps = std::numeric_limits<Real>::epsilon();
    for (int j = 0; j <= 7; ++j) {
        SCOPED_TRACE(j);
        // The valid column takes u* from the LSM stress
        const Real tau = std::sqrt(scales[2] * scales[2] + scales[3] * scales[3]) *
                         column_factor(3, j);
        EXPECT_NEAR(mf_grown_value(*layer->get_u_star(0), IntVect(AMREX_D_DECL(3, j, 0))),
                    std::sqrt(tau), Real(16.0) * eps * std::sqrt(tau));

        // The coarse/fine ghost (i = 4) and the domain-edge ghost (i = -1) hold the
        // values of their nearest valid columns (i = 3 and i = 0); the atmospheric
        // state is uniform, so they agree exactly
        for (const auto& [ghost, valid] : {std::pair{4, 3}, std::pair{-1, 0}}) {
            const IntVect pg(AMREX_D_DECL(ghost, j, 0));
            const IntVect pv(AMREX_D_DECL(valid, j, 0));
            EXPECT_EQ(mf_grown_value(*layer->get_u_star(0), pg), mf_grown_value(*layer->get_u_star(0), pv)) << ghost;
            EXPECT_EQ(mf_grown_value(*layer->get_t_star(0), pg), mf_grown_value(*layer->get_t_star(0), pv)) << ghost;
            EXPECT_EQ(mf_grown_value(*layer->get_q_star(0), pg), mf_grown_value(*layer->get_q_star(0), pv)) << ghost;
            EXPECT_EQ(mf_grown_value(*layer->get_olen(0),   pg), mf_grown_value(*layer->get_olen(0),   pv)) << ghost;
        }
    }
}

// Immersed columns skip MOST. Their initial values must be safe even in
// neighboring FABs' ghost cells, without losing the land/water first-call sentinel.
TEST(SurfaceLayer, ImmersedColumnsHaveBenignInitialParameters)
{
    const std::string prefix = "unit_surface_layer_immersed_init";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    // Water on lateral faces requires constant roughness.
    pp.add("most.roughness_type_sea", std::string("constant"));
    for (const auto face : all_faces()) {
        SCOPED_TRACE(static_cast<int>(face));
        SurfaceLayerFields fields(make_geometry(), true);
        const int ilo = fields.domain.smallEnd(0);
        set_clamped_landmask(*fields.lmask[0], ilo);
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false,
                                          "", Real(0), false, RdoCp, true);
        const std::array<MultiFab*, 9> parameters = {
            layer->get_u_star(0), layer->get_w_star(0), layer->get_t_star(0),
            layer->get_q_star(0), layer->get_olen(0), layer->get_pblh(0),
            layer->get_z0(0), layer->get_t_surf(0), layer->get_q_surf(0)};
        const std::array<Real, 9> ordinary = {
            bogus_large_value, bogus_large_value, Real(0), Real(0),
            bogus_large_value, bogus_large_value, Real(0.1), Real(300), Real(0)};
        const std::array<Real, 9> immersed = {
            Real(0), Real(0), Real(0), Real(0), immersed_neutral_obukhov_length,
            bogus_large_value, Real(0.1), Real(300), Real(0)};
        for (int n = 0; n < 9; ++n) {
            SCOPED_TRACE(n);
            // A ground-column mask must not clear the full height of a lateral wall.
            const Real wall_or_immersed = face.coordDir() == 2 ? immersed[n] : ordinary[n];
            EXPECT_EQ(count_parameter_mismatches(*parameters[n], ilo + 2,
                                                 ordinary[n], wall_or_immersed), 0);
        }
    }
    pp.remove("most.roughness_type_sea");
}

// Exercise the normal update with and without LSM fluxes, including stale
// building values, and the downstream TKE initialization that squares u*.
TEST(SurfaceLayer, ImmersedColumnsRemainBenignThroughFluxAndTkeUpdates)
{
    const std::string prefix = "unit_surface_layer_immersed_update";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    for (const bool with_lsm : {false, true}) {
        SCOPED_TRACE(with_lsm);
        SurfaceLayerFields fields(make_qsurf_geometry());
        // The density too, in the ghost cells: the LSM-flux update also sets the ghost
        // columns from their own state, and a zero ghost density there made theta and z0
        // non-finite
        fields.cons.setVal(test_rho, Rho_comp, 1, fields.cons.nGrowVect());
        fields.cons.setVal(test_rho * test_surface_temperature, RhoTheta_comp, 1,
                           fields.cons.nGrowVect());
        const int ib = fields.domain.bigEnd(0);
        set_immersed_landmask(*fields.lmask[0], ib);
        if (with_lsm) {
            for (const char* name : {"t_flux", "q_flux", "tau13", "tau23"}) {
                auto mf = std::make_unique<MultiFab>(collapse_z(fields.ba), fields.dm, 1, 0);
                mf->setVal(Real(0));
                if (std::string(name) == "tau13") {
                    set_test_tau13(*mf, ib);
                }
                fields.lsm_flux_data.push_back(std::move(mf));
                fields.lsm_flux_names.push_back(name);
            }
        }
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false,
                                          "", Real(0), false, RdoCp, true);
        const std::array<MultiFab*, 5> parameters = {
            layer->get_u_star(0), layer->get_w_star(0), layer->get_t_star(0),
            layer->get_q_star(0), layer->get_olen(0)};
        const std::array<Real, 5> expected = {Real(0), Real(0), Real(0), Real(0),
                                              immersed_neutral_obukhov_length};
        // A diagnosed height must survive the inactive-column reset.
        layer->get_pblh(0)->setVal(Real(500));
        for (const bool stale_values : {false, true}) {
            SCOPED_TRACE(stale_values);
            if (stale_values) {
                for (auto* mf : parameters) {
                    set_stale_immersed_values(*mf, ib);
                }
            }
            layer->update_fluxes(0, 1.0, 1.0, fields.cons, nullptr, fields.no_walldist, 20);
            for (const int i : {ib, ib + 1}) {
                const IntVect p(AMREX_D_DECL(i, 1, 0));
                for (int n = 0; n < 5; ++n) {
                    EXPECT_EQ(mf_grown_value(*parameters[n], p), expected[n]) << n;
                }
                EXPECT_EQ(mf_grown_value(*layer->get_pblh(0), p), Real(500));
            }
            EXPECT_GT(mf_value(*layer->get_u_star(0), IntVect(1, 1, 0)), Real(0));
        }

        auto z_phys_nd = std::make_unique<MultiFab>(
            convert(fields.ba, IntVect(1)), fields.dm, 1, 1);
        set_linear_node_heights(*z_phys_nd);
        layer->init_tke_from_ustar(0, fields.cons, z_phys_nd, Real(1));
        for (int k = 0; k <= fields.domain.bigEnd(2); ++k) {
            const IntVect p(AMREX_D_DECL(ib, 1, k));
            EXPECT_EQ(single_value(fields.cons, Box(p, p), RhoKE_comp), Real(0));
        }
    }
}

// Motivation (#4486): SLM leaves zero fluxes in building columns (mask 2).
// Those finite values must not overwrite the existing surface parameters;
// zero fluxes remain valid for ordinary land (mask 1).
TEST(SurfaceLayer, LsmDerivedParametersPreserveWaterAndBuildingColumns)
{
    const std::string prefix = "unit_surface_layer_lsm_flux_mask";
    ScopedSurfaceLayerParams params(prefix.c_str(), "most.pot_surf_temp",
                                   test_surface_temperature + Real(1.0));
    SurfaceLayerFields fields(make_qsurf_geometry());
    const IntVect ng = fields.cons.nGrowVect();
    fields.cons.setVal(test_rho, Rho_comp, 1, ng);
    fields.cons.setVal(test_rho * test_surface_temperature, RhoTheta_comp, 1, ng);
    fields.cons.setVal(test_rho * test_qv, RhoQ1_comp, 1, ng);

    for (const char* name : {"t_flux", "q_flux", "tau13", "tau23"}) {
        // Undefined fluxes make the time-zero update iterate MOST in every column.
        auto mf = std::make_unique<MultiFab>(collapse_z(fields.ba), fields.dm, 1, 0);
        mf->setVal(lsm_undefined);
        fields.lsm_flux_data.push_back(std::move(mf));
        fields.lsm_flux_names.push_back(name);
    }

    const Orientation face(Direction::z, Orientation::low);
    // Initialize the reference values with MOST, then assign water, land, and
    // building columns to the same state and supply valid zero LSM fluxes.
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true);
    const std::array<MultiFab*, 5> parameters = {
        layer->get_u_star(0), layer->get_t_star(0), layer->get_q_star(0),
        layer->get_olen(0), layer->get_z0(0)};
    const int ilo = fields.domain.smallEnd(0);
    const int j = fields.domain.smallEnd(1);
    std::array<std::array<Real, 5>, 3> before;
    for (int mask = 0; mask < 3; ++mask) {
        const IntVect p(AMREX_D_DECL(ilo + mask, j, 0));
        for (int n = 0; n < 5; ++n) {
            before[mask][n] = mf_value(*parameters[n], p);
            ASSERT_TRUE(std::isfinite(before[mask][n]));
        }
    }
    set_clamped_landmask(*fields.lmask[0], ilo);
    for (auto& mf : fields.lsm_flux_data) {
        mf->setVal(Real(0.0));
    }

    layer->compute_sfc_params_from_lsm_fluxes(0, fields.cons);
    Gpu::streamSynchronize();

    for (int mask : {0, 2}) {
        SCOPED_TRACE(mask);
        const IntVect p(AMREX_D_DECL(ilo + mask, j, 0));
        for (int n = 0; n < 5; ++n) {
            // Excluded columns receive no writes, so preservation is exact.
            EXPECT_EQ(mf_value(*parameters[n], p), before[mask][n]) << n;
        }
    }
    const Real eps = std::numeric_limits<Real>::epsilon();
    const IntVect land(AMREX_D_DECL(ilo + 1, j, 0));
    EXPECT_GT(before[1][0], eps);
    EXPECT_EQ(mf_value(*layer->get_u_star(0), land), eps);
}

// Motivation: SLM exposes its surface field as theta. The SurfaceLayer must
// preserve that canonical value, rather than treating every LSM temperature
// field as an absolute-temperature Noah-MP field.
TEST(SurfaceLayer, PotentialTemperatureLsmFieldRemainsUnchanged)
{
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    ScopedSurfaceLayerParams params("unit_surface_layer_lsm_theta");
    SurfaceLayerFields fields(geom);
    fields.set_surface_cell_pressure(Real(0.9) * p_0);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), "unit_surface_layer_lsm_theta",
        false, true, "theta", Real(275.0));

    const IntVect point = face_point(fields.domain, face);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), point), Real(275.0));
}

// Motivation: the text-file SST contract is absolute temperature, while the
// SurfaceLayer field consumed by MOST is theta. This exercises the actual
// z-low forcing path at reduced pressure rather than only testing the EOS
// helper in isolation.
TEST(SurfaceLayer, TextSstIsConvertedToPotentialTemperature)
{
    const std::string prefix = "unit_surface_layer_text_sst";
    const auto file = std::filesystem::path(
        erf_gtest_temp_path("erf_surface_layer_text_sst_" + std::to_string(sizeof(Real))).string() + ".txt");
    ScopedTestFile cleanup(file);
    {
        std::ofstream out(file);
        ASSERT_TRUE(out.good());
        out << "day sst(K)\n0.0 290.0\n1.0 290.0\n";
    }

    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.use_sfc_sst", true);
    pp.add("most.sfc_file", file.string());

    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix);

    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    const IntVect point = face_point(fields.domain, face);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);

    pp.remove("most.use_sfc_sst");
    pp.remove("most.sfc_file");
}

// Motivation: production dry conserved state has four components and no
// moisture density. The text-SST conversion must therefore obtain qv=0
// without reading the out-of-range RhoQ1_comp slot.
TEST(SurfaceLayer, DryTextSstDoesNotReadMoistureComponent)
{
    const std::string prefix = "unit_surface_layer_dry_text_sst";
    const auto file = std::filesystem::path(
        erf_gtest_temp_path("erf_surface_layer_dry_text_sst_" + std::to_string(sizeof(Real))).string() + ".txt");
    ScopedTestFile cleanup(file);
    {
        std::ofstream out(file);
        ASSERT_TRUE(out.good());
        out << "day sst(K)\n0.0 290.0\n1.0 290.0\n";
    }

    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.use_sfc_sst", true);
    pp.add("most.sfc_file", file.string());

    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom, false, RhoQ1_comp);
    ASSERT_EQ(fields.cons.nComp(), RhoQ1_comp);
    fields.lmask[0]->setVal(0);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix);

    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    const IntVect point = face_point(fields.domain, face);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);

    pp.remove("most.use_sfc_sst");
    pp.remove("most.sfc_file");
}

// Motivation: the SST and TSK of wrfinput, wrflowinp and Metgrid are absolute
// temperature.  They used to be turned into potential temperature once, with the
// surface pressure of the input, so the surface potential temperature stayed put while
// the surface pressure of the run moved away from it.  It must follow the current
// pressure: the same SST under a lower surface pressure is a higher potential
// temperature.
TEST(SurfaceLayer, LowerBoundarySstFollowsCurrentSurfacePressure)
{
    const std::string prefix = "unit_surface_layer_lowbdy_sst_pressure";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(290.0)));
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false);

    const Real gdz = test_rho * CONST_GRAV * myhalf * geom.CellSize(2);
    const IntVect point = face_point(fields.domain, face);
    for (const Real pressure : {p_0, Real(0.95) * p_0, Real(0.9) * p_0}) {
        SCOPED_TRACE(pressure);
        fields.set_surface_cell_pressure(pressure - gdz);
        layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                             fields.no_walldist, 20);
        const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
        EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                    Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);
    }
}

// Motivation: the slices are interpolated in time as absolute temperature and the
// result is converted.  TSK, when present, is used for every cell; otherwise water
// takes the SST, and land keeps the prescribed most.pot_surf_temp, a potential
// temperature already, which must not be converted.
TEST(SurfaceLayer, LowerBoundarySurfaceTemperatureIsInterpolatedThenConverted)
{
    const std::string prefix = "unit_surface_layer_lowbdy_interp";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    const Real pressure = Real(0.9) * p_0;
    const Real factor = std::pow(p_0 / pressure, RdoCp);
    const Real tol = Real(64.0) * std::numeric_limits<Real>::epsilon() *
                     test_surface_temperature * factor;
    const IntVect water(0, 0, 0);
    const IntVect land = face_point(geom.Domain(), face);

    for (const bool with_tsk : {false, true}) {
        SCOPED_TRACE(with_tsk ? "with TSK" : "without TSK");
        SurfaceLayerFields fields(geom);
        fields.lmask[0]->setVal(0);
        fields.lmask[0]->setVal(1, Box(land, land), 0, 1);
        fields.final_low_time = 3600.0;
        fields.low_time_interval = 3600.0;
        fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(290.0)));
        fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(294.0)));
        if (with_tsk) {
            fields.tsk_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(280.0)));
            fields.tsk_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(284.0)));
        }
        fields.set_surface_cell_pressure(
            pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix,
                                          false, false);

        // A quarter of the way from the first slice to the second
        layer->update_fluxes(0, 900.0, 900.0, fields.cons, nullptr,
                             fields.no_walldist, 20);

        const MultiFab& t_surf = *layer->get_t_surf(0);
        if (with_tsk) {
            EXPECT_NEAR(mf_value(t_surf, water), Real(281.0) * factor, tol);
            EXPECT_NEAR(mf_value(t_surf, land), Real(281.0) * factor, tol);
        } else {
            EXPECT_NEAR(mf_value(t_surf, water), Real(291.0) * factor, tol);
            EXPECT_EQ(mf_value(t_surf, land), test_surface_temperature);
        }
    }
}

// Motivation: over land the SST is a placeholder, often zero, and so is the SST everywhere
// at a level with TSK, which supplies every cell.  A restart keeps such placeholders as they
// are, so the lower boundary must never take them: it fills from the field the shared
// selection (erf_surface_temperature::surface_temperature_source) names at each cell, and
// reports nothing.
TEST(SurfaceLayer, LowerBoundaryNeverTakesUnusedSstPlaceholders)
{
    const std::string prefix = "unit_surface_layer_lowbdy_sst_placeholder";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    const Real pressure = Real(0.9) * p_0;
    const Real factor = std::pow(p_0 / pressure, RdoCp);
    const Real tol = Real(64.0) * std::numeric_limits<Real>::epsilon() * Real(300.0) * factor;
    const IntVect water(0, 0, 0);
    const IntVect land = face_point(geom.Domain(), face);

    for (const bool with_tsk : {false, true}) {
        SCOPED_TRACE(with_tsk ? "with TSK" : "without TSK");
        SurfaceLayerFields fields(geom);
        fields.lmask[0]->setVal(0);
        fields.lmask[0]->setVal(1, Box(land, land), 0, 1);
        if (with_tsk) {
            fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(0.0)));
            fields.tsk_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(280.0)));
        } else {
            fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(290.0)));
            fields.sst_data[0]->setVal(Real(0.0), Box(land, land), 0, 1);
        }
        fields.set_surface_cell_pressure(
            pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix,
                                          false, false);

        layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                             fields.no_walldist, 20);

        const MultiFab& t_surf = *layer->get_t_surf(0);
        if (with_tsk) {
            EXPECT_NEAR(mf_value(t_surf, water), Real(280.0) * factor, tol);
            EXPECT_NEAR(mf_value(t_surf, land), Real(280.0) * factor, tol);
        } else {
            EXPECT_NEAR(mf_value(t_surf, water), Real(290.0) * factor, tol);
            EXPECT_EQ(mf_value(t_surf, land), test_surface_temperature);
        }
    }
}

// Motivation: over water q_surf is the saturation mixing ratio at the SST.  It is
// computed from t_surf with the current surface pressure, so the SST must have been
// converted with that same pressure for q_surf to come out at the SST.
TEST(SurfaceLayer, LowerBoundarySstGivesSaturationAtTheSst)
{
    const std::string prefix = "unit_surface_layer_lowbdy_sst_qsat";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(290.0)));
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2), test_qv);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true);

    Real expected = Real(0.0);
    erf_qsatw(Real(290.0), pressure * Real(0.01), expected);
    const IntVect point = face_point(fields.domain, face);
    EXPECT_NEAR(mf_value(*layer->get_q_surf(0), point), expected,
                qsat_tolerance(expected));
}

// A finite advection undershoot in rho_qv is diagnostic-only dry air. The pressure
// and qsat path must match a zero-vapor state without modifying the prognostic field.
TEST(SurfaceLayer, LowerBoundaryQsatClampsFiniteNegativeLowestVapor)
{
    const std::string prefix = "unit_surface_layer_lowbdy_sst_negative_qv";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, Real(290.0)));
    const Real pressure = Real(0.92) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2), Real(0.0));
    fields.cons.setVal(Real(-0.001) * test_rho, RhoQ1_comp, 1);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);

    layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const IntVect point = face_point(fields.domain, face);
    Real expected = Real(0.0);
    erf_qsatw(Real(290.0), pressure * Real(0.01), expected);
    EXPECT_NEAR(mf_value(*layer->get_q_surf(0), point), expected,
                qsat_tolerance(expected));
    EXPECT_EQ(fields.cons.min(RhoQ1_comp), Real(-0.001) * test_rho);
}

// Motivation: through a run the SST follows the lower-boundary slices while the surface
// pressure follows the flow, each on its own.  At every update the surface potential
// temperature must be the SST of that time at the surface pressure of that time,
// theta_s(t) = T_s(t) (p0/p_s(t))^(R_d/c_p), and q_surf over water q_sat(T_s(t), p_s(t)).
// Converting the SST once, or with the pressure of another time, fails this.
TEST(SurfaceLayer, LowerBoundarySstAndSurfacePressureVaryIndependently)
{
    const std::string prefix = "unit_surface_layer_lowbdy_sst_pressure_time";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    fields.final_low_time = 7200.0;
    fields.low_time_interval = 3600.0;
    for (const Real sst : {Real(288.0), Real(292.0), Real(290.0)}) {
        fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, sst));
    }
    const Real gdz = test_rho * CONST_GRAV * myhalf * geom.CellSize(2);
    fields.set_surface_cell_pressure(p_0 - gdz, test_qv);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);

    struct Sample {
        double time;  // [s]
        Real sst;     // SST interpolated to the time [K]
        Real pressure;
    };
    const IntVect point = face_point(fields.domain, face);
    // The SST rises, then falls; the pressure falls, rises, falls, then rises above p0
    for (const Sample& sample : {Sample{0.0, Real(288.0), p_0},
                                 Sample{900.0, Real(289.0), Real(0.93) * p_0},
                                 Sample{3600.0, Real(292.0), Real(0.97) * p_0},
                                 Sample{5400.0, Real(291.0), Real(0.90) * p_0},
                                 Sample{7200.0, Real(290.0), Real(1.02) * p_0}}) {
        SCOPED_TRACE("t = " + std::to_string(sample.time) + " s");
        fields.set_surface_cell_pressure(sample.pressure - gdz, test_qv);
        layer->get_q_surf(0)->setVal(tau_sentinel);
        layer->update_fluxes(0, sample.time, sample.time, fields.cons, nullptr,
                             fields.no_walldist, 20);

        const Real expected_theta = sample.sst * std::pow(p_0 / sample.pressure, RdoCp);
        EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                    Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);
        Real expected_q = Real(0.0);
        erf_qsatw(sample.sst, sample.pressure * Real(0.01), expected_q);
        EXPECT_NEAR(mf_value(*layer->get_q_surf(0), point), expected_q,
                    qsat_tolerance(expected_q));
    }
}

// Motivation: an SST that cannot be converted -- missing data read as zero, or a NaN --
// must stop the run with the conversion report rather than reach MOST.
TEST(SurfaceLayer, LowerBoundarySstReportsUnusableTemperature)
{
    const std::string prefix = "unit_surface_layer_lowbdy_sst_bad";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Orientation face(Direction::z, Orientation::low);
    for (const Real bad_sst : {Real(0.0), Real(-1.0),
                               std::numeric_limits<Real>::quiet_NaN()}) {
        SCOPED_TRACE(bad_sst);
        SurfaceLayerFields fields(make_qsurf_geometry());
        fields.lmask[0]->setVal(0);
        fields.sst_data.push_back(make_surface_slice(fields.ba, fields.dm, bad_sst));
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix,
                                          false, false);

        testing::internal::CaptureStdout();
        {
            ScopedThrowOnAbort throw_on_abort;
            EXPECT_THROW(layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                                              fields.no_walldist, 20),
                         amrex::RuntimeError);
        }
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("SurfaceLayer temperature update"), std::string::npos) << report;
        EXPECT_NE(report.find("could not be converted to potential temperature"),
                  std::string::npos) << report;
    }
}

// Moist updates retain temperature failures for the one final collective check. qsat
// skips unsafe temperatures, while later independent humidity producers still contribute
// to the shared record without replacing its first diagnostic.
TEST(SurfaceLayer, MoistUpdateChecksTemperatureAndHumidityFailuresOnce)
{
    const std::string prefix = "unit_surface_layer_moist_shared_failure";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    const IntVect water(2, 1, 0);
    const IntVect land = face_point(geom.Domain(), face);

    // A temperature-only error in a moist update reaches the final humidity check;
    // qsat must not consume the failed t_surf value.
    {
        SurfaceLayerFields fields(geom);
        fields.lmask[0]->setVal(0);
        fields.sst_data.push_back(make_surface_slice(
            fields.ba, fields.dm, std::numeric_limits<Real>::quiet_NaN()));
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
        testing::internal::CaptureStdout();
        {
            ScopedThrowOnAbort throw_on_abort;
            EXPECT_THROW(layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                                              fields.no_walldist, 20),
                         amrex::RuntimeError);
        }
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("SurfaceLayer surface humidity update"), std::string::npos)
            << report;
        EXPECT_NE(report.find("surface temperature could not be converted to potential temperature"),
                  std::string::npos) << report;
    }

    // A humidity-only error with no temperature producer is also reported at that same
    // final check.
    {
        SurfaceLayerFields fields(geom);
        fields.lmask[0]->setVal(0);
        fields.cons.setVal(Real(0.0), Rho_comp, 1);
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);
        testing::internal::CaptureStdout();
        {
            ScopedThrowOnAbort throw_on_abort;
            EXPECT_THROW(layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                                              fields.no_walldist, 20),
                         amrex::RuntimeError);
        }
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("SurfaceLayer surface humidity update"), std::string::npos)
            << report;
        EXPECT_NE(report.find("the density of the state cell is not usable"),
                  std::string::npos) << report;
    }

    // The temperature error is recorded first. A skin-humidity failure from a separate
    // reference-height vapor field later in the same update must not replace that
    // diagnostic or clear its failure state.
    {
        using namespace erf_surface_moisture;
        SurfaceLayerFields fields(geom);
        fields.lmask[0]->setVal(0);
        fields.lmask[0]->setVal(1, Box(land, land), 0, 1);
        auto sst = make_surface_slice(fields.ba, fields.dm, Real(290.0));
        sst->setVal(std::numeric_limits<Real>::quiet_NaN(), Box(water, water), 0, 1);
        fields.sst_data.push_back(std::move(sst));
        fields.set_surface_cell_pressure(
            Real(0.9) * p_0 - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
        auto layer = fields.prepare_layer(face, active_faces({face}), prefix, true, false);

        MultiFab skin(layer->get_t_surf(0)->boxArray(),
                      layer->get_t_surf(0)->DistributionMap(), 1,
                      layer->get_t_surf(0)->nGrowVect());
        skin.setVal(Real(300.0));
        MultiFab moisture(layer->get_q_surf(0)->boxArray(),
                          layer->get_q_surf(0)->DistributionMap(), NumComponents,
                          layer->get_q_surf(0)->nGrowVect());
        moisture.setVal(Real(1.0), SoilFactor, 1);
        fields.qv_prim[0]->setVal(std::numeric_limits<Real>::quiet_NaN(),
                                  Box(land, land), 0, 1);
        layer->set_skin_temperature(0, &skin);
        layer->set_skin_moisture(0, &moisture, false);

        testing::internal::CaptureStdout();
        {
            ScopedThrowOnAbort throw_on_abort;
            EXPECT_THROW(layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                                              fields.no_walldist, 20),
                         amrex::RuntimeError);
        }
        const std::string report = testing::internal::GetCapturedStdout();
        EXPECT_NE(report.find("SurfaceLayer surface humidity update"), std::string::npos)
            << report;
        EXPECT_NE(report.find("surface temperature could not be converted to potential temperature"),
                  std::string::npos) << report;
        EXPECT_EQ(report.find("surface mixing ratio came out non-finite"),
                  std::string::npos) << report;
    }
}

// Motivation: coupled SST is an absolute-temperature producer with partial
// water coverage. Only covered cells should be converted into theta; an
// uncovered water cell must retain the existing SurfaceLayer fallback.
TEST(SurfaceLayer, CoupledSstConvertsOnlyCoveredWaterCells)
{
    const std::string prefix = "unit_surface_layer_coupled_sst";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
    auto layer = fields.prepare_layer(
        face, active_faces({face}), prefix, false, false, "", Real(0.0), true);

    const IntVect covered = face_point(fields.domain, face);
    fields.coupled_valid->setVal(1, Box(covered, covered), 0, 1);
    layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), covered), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);
    const IntVect uncovered(0, 0, 0);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), uncovered), test_surface_temperature);
}

// Motivation: production dry coupled-SST state has no RhoQ1_comp component.
// The covered conversion must use qv=0 without reading beyond the four
// conserved components while still applying the pressure-dependent oracle.
TEST(SurfaceLayer, DryCoupledSstDoesNotReadMoistureComponent)
{
    const std::string prefix = "unit_surface_layer_dry_coupled_sst";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom, false, RhoQ1_comp);
    ASSERT_EQ(fields.cons.nComp(), RhoQ1_comp);
    fields.lmask[0]->setVal(0);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
    auto layer = fields.prepare_layer(
        face, active_faces({face}), prefix, false, false, "", Real(0.0), true);
    fields.coupled_valid->setVal(1);
    layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    const IntVect point = face_point(fields.domain, face);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);
}

// Motivation: fill_qsurf_with_qsat is public and must remain safe when called
// directly in a dry run, even though its production caller normally skips it.
TEST(SurfaceLayer, DryQsurfDoesNotReadMoistureComponent)
{
    const std::string prefix = "unit_surface_layer_dry_qsurf";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom, false, RhoQ1_comp);
    ASSERT_EQ(fields.cons.nComp(), RhoQ1_comp);
    fields.lmask[0]->setVal(0);

    const Real expected_surface_temperature = Real(300.0);
    const Real expected_surface_pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        expected_surface_pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2),
        Real(0.0));
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix,
                                      false, false);
    const Real surface_theta = expected_surface_temperature *
        std::pow(p_0 / expected_surface_pressure, RdoCp);
    layer->get_t_surf(0)->setVal(surface_theta);

    layer->fill_qsurf_with_qsat(0, fields.cons, fields.no_walldist);

    // Independent dry oracle: recover p from the dry conserved theta and add
    // the half-cell hydrostatic correction, then evaluate qsat at the surface T.
    const IntVect point = face_point(fields.domain, face);
    const Box surface_cell(point, point);
    const Real rho_theta = single_value(fields.cons, surface_cell, RhoTheta_comp);
    const Real cell_pressure = getPgivenRTh(rho_theta, Real(0.0));
    const Real surface_pressure = cell_pressure + test_rho * CONST_GRAV *
        myhalf * geom.CellSize(2);
    Real expected_qsat_dry = Real(0.0);
    erf_qsatw(expected_surface_temperature, surface_pressure * Real(0.01),
              expected_qsat_dry);
    const Real actual_qsat = mf_value(*layer->get_q_surf(0), point);
    EXPECT_TRUE(std::isfinite(actual_qsat));
    EXPECT_NEAR(actual_qsat, expected_qsat_dry, qsat_tolerance(expected_qsat_dry));
}

// Motivation: production coupled-SST donors have no lateral ghost cells, but
// the SurfaceLayer destination carries a one-cell grown halo. A covered
// nonperiodic edge must therefore sample the clamped physical donor rather
// than be dropped when the target is grown. Repeating the update without
// coverage also verifies that the edge retains the existing fallback.
TEST(SurfaceLayer, CoupledSstZeroGhostDonorClampsNonperiodicEdge)
{
    const std::string prefix = "unit_surface_layer_coupled_sst_zero_ghost_edge";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
    auto layer = fields.prepare_layer(
        face, active_faces({face}), prefix, false, false, "", Real(0.0), true);
    fields.coupled_valid->setVal(1);
    layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const Real expected_theta = Real(290.0) * std::pow(p_0 / pressure, RdoCp);
    const MultiFab* t_surf = layer->get_t_surf(0);
    bool checked_edge = false;
    for (int ibox = 0; ibox < fields.ba.size(); ++ibox) {
        const Box& source = fields.ba[ibox];
        if (source.smallEnd(0) != geom.Domain().smallEnd(0)) { continue; }
        const Box target = t_surf->boxArray()[ibox];
        const IntVect interior = target.smallEnd();
        IntVect edge = interior;
        edge[0] -= 1;
        ASSERT_TRUE((*t_surf)[ibox].box().contains(edge));
        const auto t_arr = (*t_surf)[ibox].const_array();
        EXPECT_NEAR(t_arr(interior[0], interior[1], interior[2]),
                    expected_theta, Real(64.0) * std::numeric_limits<Real>::epsilon() *
                    expected_theta);
        EXPECT_NEAR(t_arr(edge[0], edge[1], edge[2]),
                    expected_theta, Real(64.0) * std::numeric_limits<Real>::epsilon() *
                    expected_theta);
        checked_edge = true;
    }
    ASSERT_TRUE(checked_edge);

    fields.coupled_valid->setVal(0);
    layer->get_t_surf(0)->setVal(test_surface_temperature);
    layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                         fields.no_walldist, 20);
    for (int ibox = 0; ibox < fields.ba.size(); ++ibox) {
        const Box& source = fields.ba[ibox];
        if (source.smallEnd(0) != geom.Domain().smallEnd(0)) { continue; }
        const Box target = t_surf->boxArray()[ibox];
        const IntVect edge(target.smallEnd(0) - 1,
                           target.smallEnd(1), target.smallEnd(2));
        const auto t_arr = (*t_surf)[ibox].const_array();
        const Real fallback = t_arr(edge[0], edge[1], edge[2]);
        EXPECT_EQ(fallback, test_surface_temperature);
    }
}

// Motivation: a coupled SST pointer without a coverage mask carries no
// evidence that any cell has an ocean donor. The SurfaceLayer fallback must
// therefore remain untouched instead of treating the null mask as all-valid.
TEST(SurfaceLayer, CoupledSstWithoutCoverageMaskLeavesFallbackUnchanged)
{
    const std::string prefix = "unit_surface_layer_coupled_sst_no_mask";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), prefix, false, false, "", Real(0.0), true);

    layer->update_coupled_sst_ptr(0, fields.coupled_sst.get(), nullptr);
    layer->update_fluxes(0, 0.0, 0.0, fields.cons, nullptr,
                         fields.no_walldist, 20);

    const IntVect point = face_point(fields.domain, face);
    EXPECT_EQ(mf_value(*layer->get_t_surf(0), point), test_surface_temperature);
}

// Motivation: the atmospheric thermodynamic exponent is solver configuration,
// so the actual text-SST producer path must use a non-default cp rather than
// silently reverting to the hard-coded dry-air exponent.
TEST(SurfaceLayer, ConfiguredRdOcpControlsTextSstConversion)
{
    const std::string prefix = "unit_surface_layer_text_sst_custom_rdOcp";
    const auto file = std::filesystem::path(
        erf_gtest_temp_path("erf_surface_layer_text_sst_custom_rdOcp_" + std::to_string(sizeof(Real))).string() + ".txt");
    ScopedTestFile cleanup(file);
    {
        std::ofstream out(file);
        ASSERT_TRUE(out.good());
        out << "day sst(K)\n0.0 290.0\n1.0 290.0\n";
    }

    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.add("most.use_sfc_sst", true);
    pp.add("most.sfc_file", file.string());

    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom);
    fields.lmask[0]->setVal(0);
    const Real pressure = Real(0.9) * p_0;
    fields.set_surface_cell_pressure(
        pressure - test_rho * CONST_GRAV * myhalf * geom.CellSize(2));
    const Real rdOcp = R_d / Real(1100.0);
    auto layer = fields.prepare_layer(
        face, active_faces({face}), prefix, false, true, "", Real(0.0), false, rdOcp);

    const Real expected_theta = Real(290.0) * std::pow(pressure / p_0, -rdOcp);
    const IntVect point = face_point(fields.domain, face);
    EXPECT_NEAR(mf_value(*layer->get_t_surf(0), point), expected_theta,
                Real(64.0) * std::numeric_limits<Real>::epsilon() * expected_theta);
}

// Motivation: tau31 and tau32 are optional away from their corresponding
// lateral faces.  The optional paths must not dereference absent outputs.
TEST(SurfaceLayer, OptionalTransposeStressCanBeAbsent)
{
    ScopedSurfaceLayerParams params("unit_surface_layer_missing_tau");

    const auto exercise = [] (const Orientation face,
                              const bool omit_tau31,
                              const bool omit_tau32) {
        SCOPED_TRACE(std::string("direction=") +
                     std::to_string(face.coordDir()) +
                     ", high=" + std::to_string(!face.isLow()));
        SurfaceLayerFields fields;
        auto layer = fields.prepare_layer(
            face, active_faces({face}), "unit_surface_layer_missing_tau");
        if (omit_tau31) { fields.tau[TauType::tau31].reset(); }
        if (omit_tau32) { fields.tau[TauType::tau32].reset(); }
        fields.impose(*layer);

        const IntVect point = face_point(fields.domain, face);
        const MultiFab* required_a = nullptr;
        const MultiFab* required_b = nullptr;
        if (face.coordDir() == 0) {
            required_a = fields.tau[TauType::tau21].get();
            required_b = fields.tau[TauType::tau31].get();
        } else if (face.coordDir() == 1) {
            required_a = fields.tau[TauType::tau12].get();
            required_b = fields.tau[TauType::tau32].get();
        } else {
            required_a = fields.tau[TauType::tau13].get();
            required_b = fields.tau[TauType::tau23].get();
        }
        ASSERT_NE(required_a, nullptr);
        ASSERT_NE(required_b, nullptr);
        EXPECT_TRUE(is_changed(mf_value(*required_a, point)));
        EXPECT_TRUE(is_changed(mf_value(*required_b, point)));
    };

    exercise(Orientation(Direction::x, Orientation::low), false, true);
    exercise(Orientation(Direction::y, Orientation::low), true, false);
    exercise(Orientation(Direction::z, Orientation::low), true, true);
}

// Motivation: when multiple surface-layer faces meet, transpose writes at
// shared corners must not overwrite the stress component owned by the
// neighboring face; both normal components must remain available.
TEST(SurfaceLayer, MoengPreservesRequiredStressAtMixedFaceCorners)
{
    ScopedSurfaceLayerParams params("unit_surface_layer_corners");
    const std::array<std::array<Orientation, 2>, 3> direction_pairs{{
        {{Orientation(Direction::x, Orientation::low),
          Orientation(Direction::y, Orientation::low)}},
        {{Orientation(Direction::x, Orientation::high),
          Orientation(Direction::z, Orientation::high)}},
        {{Orientation(Direction::y, Orientation::high),
          Orientation(Direction::z, Orientation::low)}}
    }};

    for (const auto& pair : direction_pairs) {
        SurfaceLayerFields fields;
        const auto active = active_faces({pair[0], pair[1]});
        auto first = fields.prepare_layer(
            pair[0], active, "unit_surface_layer_corners");
        fields.impose(*first);

        const Orientation first_face = pair[0];
        const Orientation second_face = pair[1];
        const int first_dir = first_face.coordDir();
        const int second_dir = second_face.coordDir();
        const int corner_dir0 = std::min(first_dir, second_dir);
        const int corner_dir1 = std::max(first_dir, second_dir);
        IntVect corner(fields.domain.smallEnd());
        corner[corner_dir0] = first_dir == corner_dir0
            ? (first_face.isLow() ? fields.domain.smallEnd(corner_dir0)
                                  : fields.domain.bigEnd(corner_dir0) + 1)
            : (second_face.isLow() ? fields.domain.smallEnd(corner_dir0)
                                   : fields.domain.bigEnd(corner_dir0) + 1);
        corner[corner_dir1] = first_dir == corner_dir1
            ? (first_face.isLow() ? fields.domain.smallEnd(corner_dir1)
                                  : fields.domain.bigEnd(corner_dir1) + 1)
            : (second_face.isLow() ? fields.domain.smallEnd(corner_dir1)
                                   : fields.domain.bigEnd(corner_dir1) + 1);
        const int cell_dir = 3 - corner_dir0 - corner_dir1;
        corner[cell_dir] = fields.domain.smallEnd(cell_dir) + 1;

        const MultiFab* first_required = nullptr;
        const MultiFab* first_transpose = nullptr;
        const MultiFab* second_required = nullptr;
        const MultiFab* second_transpose = nullptr;
        if (first_dir == 0) {
            first_required = (second_dir == 1)
                ? fields.tau[TauType::tau21].get()
                : fields.tau[TauType::tau31].get();
            first_transpose = (second_dir == 1)
                ? fields.tau[TauType::tau12].get()
                : fields.tau[TauType::tau13].get();
        } else if (first_dir == 1) {
            first_required = (second_dir == 0)
                ? fields.tau[TauType::tau12].get()
                : fields.tau[TauType::tau32].get();
            first_transpose = (second_dir == 0)
                ? fields.tau[TauType::tau21].get()
                : fields.tau[TauType::tau23].get();
        } else {
            first_required = (second_dir == 0)
                ? fields.tau[TauType::tau13].get()
                : fields.tau[TauType::tau23].get();
            first_transpose = (second_dir == 0)
                ? fields.tau[TauType::tau31].get()
                : fields.tau[TauType::tau32].get();
        }

        if (second_dir == 0) {
            second_required = (first_dir == 1)
                ? fields.tau[TauType::tau21].get()
                : fields.tau[TauType::tau31].get();
            second_transpose = (first_dir == 1)
                ? fields.tau[TauType::tau12].get()
                : fields.tau[TauType::tau13].get();
        } else if (second_dir == 1) {
            second_required = (first_dir == 0)
                ? fields.tau[TauType::tau12].get()
                : fields.tau[TauType::tau32].get();
            second_transpose = (first_dir == 0)
                ? fields.tau[TauType::tau21].get()
                : fields.tau[TauType::tau23].get();
        } else {
            second_required = (first_dir == 0)
                ? fields.tau[TauType::tau13].get()
                : fields.tau[TauType::tau23].get();
            second_transpose = (first_dir == 0)
                ? fields.tau[TauType::tau31].get()
                : fields.tau[TauType::tau32].get();
        }

        const Real first_value = mf_value(*first_required, corner);
        const Real first_transpose_before = mf_value(*first_transpose, corner);
        EXPECT_TRUE(is_changed(first_value));
        EXPECT_EQ(first_transpose_before, tau_sentinel);

        auto second = fields.prepare_layer(
            second_face, active, "unit_surface_layer_corners");
        fields.impose(*second);

        const Real second_value = mf_value(*second_required, corner);
        const Real second_transpose_after = mf_value(*second_transpose, corner);
        EXPECT_TRUE(is_changed(second_value));
        EXPECT_NEAR(second_transpose_after, first_value, Real(1.e-10));
        EXPECT_NEAR(first_value, mf_value(*first_required, corner), Real(1.e-10));
    }
}

// Motivation (#4295): until a PBL scheme has written one, the PBL height is the placeholder
// bogus_large_value -- on the first step, on a level just made by a regrid, and in any cell
// no scheme reaches.  The w* correction must ignore it rather than build w* ~ 1e50 from it.
TEST(SurfaceLayer, WstarIgnoresUndiagnosedPblh)
{
    const Real thv = Real(300.0);
    EXPECT_FALSE(pblh_is_diagnosed(bogus_large_value));
    EXPECT_TRUE(pblh_is_diagnosed(Real(1000.0)));

    EXPECT_EQ(calc_wstar(Real(0.1), bogus_large_value, thv), Real(0.0));
    EXPECT_EQ(calc_wstar(Real(0.3), Real(-0.3), Real(0.0), bogus_large_value, thv, thv), Real(0.0));

    // A diagnosed height still gives the usual w*
    const Real wstar = calc_wstar(Real(0.1), Real(1000.0), thv);
    ERF_EXPECT_NEAR(wstar, std::cbrt(CONST_GRAV / thv * Real(1000.0) * Real(0.1)),
                    Real(64.0) * std::numeric_limits<Real>::epsilon() * wstar);
}

// Motivation (#4295): the PBL schemes hand over their height without ghost cells, and a
// lateral ghost cell left at the placeholder gave w* ~ 1e50 in the column next to it.  Every
// ghost cell must end up with a diagnosed height: the neighboring grid's where there is one,
// and the edge of the domain's outside it.
TEST(SurfaceLayer, SetPblhFillsEveryGhostCell)
{
    const std::string prefix = "unit_surface_layer_set_pblh_ghosts";
    ScopedSurfaceLayerParams params(prefix.c_str());
    const Geometry geom = make_qsurf_geometry();
    const Orientation face(Direction::z, Orientation::low);
    SurfaceLayerFields fields(geom, true);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false);

    MultiFab* pblh = layer->get_pblh(0);
    ASSERT_NE(pblh, nullptr);
    ASSERT_GT(pblh->nGrowVect()[0], 0);
    ASSERT_GT(fields.ba.size(), 1);
    pblh->setVal(bogus_large_value);

    MultiFab pblh_in(fields.ba, fields.dm, 1, 0);
    set_test_pblh(pblh_in);
    layer->set_pblh(0, pblh_in);

    const auto [max_err, n_undiagnosed] = pblh_ghost_error(*pblh, geom.Domain());
    EXPECT_EQ(n_undiagnosed, 0);
    EXPECT_EQ(max_err, Real(0.0));
}

namespace {

// Compute_roughness for one set of inputs, next to the expression without the
// overflow guard (zref / exp(arg), bounded the same way), evaluated on the
// device. A free function so the device lambda is not inside a TEST body.
// The unguarded form is skipped where exp(arg) would overflow in this precision.
std::array<Real, 2>
roughness_new_and_old (const Real zref, const Real olen, const Real umm, const Real ustar)
{
    Gpu::DeviceVector<Real> out(2, Real(0.0));
    Real* o = out.data();
    const Box cell(IntVect(0), IntVect(0));
    ParallelFor(cell, [=] AMREX_GPU_DEVICE (int, int, int)
    {
        o[0] = Compute_roughness(zref, olen, umm, ustar);
        similarity_funs sfuns;
        const Real arg = KAPPA*umm/ustar + sfuns.calc_psi_m2(zref / olen);
        constexpr Real exp_max = std::numeric_limits<Real>::max();
        o[1] = (arg < std::log(exp_max)) ? bound_inverted_roughness(zref / std::exp(arg), zref) : Real(-1.0);
    });
    std::array<Real, 2> h{};
    Gpu::copy(Gpu::deviceToHost, out.begin(), out.end(), h.begin());
    Gpu::streamSynchronize();
    return h;
}

} // namespace

// Compute_roughness inverts the log law, z0 = zref / exp(kappa U / u* + psi_m).
// With no drag (bulk_coeff with most.Cd = 0, or an LSM that returns zero stress)
// u* is the floor eps, and exp(kappa 5 / 2e-16) overflowed: a run with
// amrex.fpe_trap_overflow = 1 stopped in compute_SurfaceLayer_bcs at step 1.
// The floor z0 = 1e-7 is now returned before exp is evaluated. Every input at
// or below the guard takes the old path and gives the same z0 to the bit; past
// it the old code gave the floor too (zref / inf = 0, raised to 1e-7). On GPU
// builds only the value is checked: the overflow flag of a device exp is not
// observable from the host, so the CPU build is the one that fails on the old code.
TEST(SurfaceLayer, ComputeRoughnessNoOverflowWithoutDrag)
{
    const Real eps = std::numeric_limits<Real>::epsilon();
#ifndef AMREX_USE_GPU
    std::feclearexcept(FE_ALL_EXCEPT);
#endif
    const auto none = roughness_new_and_old(Real(24.6), Real(1.0e6), Real(5.0), eps);
#ifndef AMREX_USE_GPU
    EXPECT_FALSE(std::fetestexcept(FE_OVERFLOW)) << "exp overflowed for u* = eps";
#endif
    EXPECT_EQ(none[0], Real(1.0e-7));

    // The Obukhov length a zero-drag bulk_coeff cell reaches: u* = t* = eps gives
    // L = eps theta / (kappa g), about 1.6e-14 m, so the stable arm of psi_m sees
    // zeta ~ 1e15 as well
#ifndef AMREX_USE_GPU
    std::feclearexcept(FE_ALL_EXCEPT);
#endif
    const Real olen_nodrag = eps * Real(300.0) / (KAPPA * CONST_GRAV);
    const auto nodrag = roughness_new_and_old(Real(32.0), olen_nodrag, Real(10.0), eps);
#ifndef AMREX_USE_GPU
    EXPECT_FALSE(std::fetestexcept(FE_OVERFLOW)) << "overflow at the no-drag Obukhov length";
#endif
    EXPECT_EQ(nodrag[0], Real(1.0e-7));

    // Just below the guard: exp(arg) is finite, z0 sits just above the floor,
    // and the guarded and unguarded forms agree to the bit
    {
        const Real zref = Real(10.0);
        const Real arg  = std::log(zref / Real(1.0e-7)) - Real(1.0e-3);
        const Real ustar = KAPPA * Real(5.0) / arg;   // L -> infinity, psi_m = 0
        const auto z = roughness_new_and_old(zref, Real(1.0e30), Real(5.0), ustar);
        EXPECT_EQ(z[0], z[1]);
        EXPECT_GT(z[0], Real(1.0e-7));
        EXPECT_LT(z[0], Real(1.01e-7));
    }

    // Ordinary inputs: unchanged to the bit
    for (const auto& c : {std::array<Real, 4>{Real(10.0), Real(1.0e6), Real(5.0), Real(0.4)},
                          std::array<Real, 4>{Real(24.6), Real(-50.0), Real(3.79), Real(0.3)},
                          std::array<Real, 4>{Real(5.0), Real(200.0), Real(8.0), Real(0.25)},
                          std::array<Real, 4>{Real(2.0), Real(50.0), Real(0.5), Real(0.3)}}) {
        const auto z = roughness_new_and_old(c[0], c[1], c[2], c[3]);
        EXPECT_EQ(z[0], z[1]) << "zref " << c[0] << " L " << c[1] << " U " << c[2] << " u* " << c[3];
    }
}

namespace {

// Land everywhere in the fixture's mask, ghost cells included, except the surface cells
// inside the domain off the column i = land_i, which are water. A face on the domain edge
// then reads land beyond it unless it takes the nearest column inside.
void
set_water_except_column (SurfaceLayerFields& fields, const int land_i)
{
    const Box domain = fields.domain;
    for (MFIter mfi(*fields.lmask[0]); mfi.isValid(); ++mfi) {
        const auto m = fields.lmask[0]->array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const bool inside = i >= domain.smallEnd(0) && i <= domain.bigEnd(0) &&
                                j >= domain.smallEnd(1) && j <= domain.bigEnd(1);
            m(i,j,k) = (inside && i != land_i) ? 0 : 1;
        });
    }
    Gpu::streamSynchronize();
}

// Coverage flag set everywhere except on the row j = uncovered_j. A free function rather
// than inline in the test, because nvcc rejects a device lambda in a TEST body (private).
void
set_covered_except_row (iMultiFab& covered, const int uncovered_j)
{
    for (MFIter mfi(covered); mfi.isValid(); ++mfi) {
        const auto c = covered.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            c(i,j,k) = (j == uncovered_j) ? 0 : 1;
        });
    }
    Gpu::streamSynchronize();
}

} // namespace

// Only water moves: a face of the lowest cells takes most.surface_current where the cells on
// both sides of it are water, and outside the domain the nearest column inside counts.
TEST(SurfaceLayer, ConstantSurfaceCurrentMovesOnlyWater)
{
    const std::string prefix = "unit_surface_layer_constant_current";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.addarr("most.surface_current", std::vector<Real>{Real(2.0), Real(1.0)});
    SurfaceLayerFields fields;
    const Box& d = fields.domain;   // cells 2..4 in each direction
    set_water_except_column(fields, d.bigEnd(0));
    const Orientation face(Direction::z, Orientation::low);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false);
    pp.remove("most.surface_current");

    const MultiFab& cx = *layer->get_surface_current(0, 0);
    const MultiFab& cy = *layer->get_surface_current(0, 1);
    const int k = d.smallEnd(2);
    const int j = d.smallEnd(1) + 1;
    EXPECT_EQ(mf_value(cx, IntVect(2, j, k)), Real(2.0));   // edge face beside water
    EXPECT_EQ(mf_value(cx, IntVect(3, j, k)), Real(2.0));   // water on both sides
    EXPECT_EQ(mf_value(cx, IntVect(4, j, k)), Real(0.0));   // land on one side
    EXPECT_EQ(mf_value(cx, IntVect(5, j, k)), Real(0.0));   // edge face beside land
    EXPECT_EQ(mf_value(cy, IntVect(3, 2, k)), Real(1.0));   // edge face over water
    EXPECT_EQ(mf_value(cy, IntVect(3, 5, k)), Real(1.0));
    EXPECT_EQ(mf_value(cy, IntVect(4, 3, k)), Real(0.0));   // over land
}

// A coupled current arrives as east and north components at the cell centers; the faces take
// it on the grid axes where the cells on both sides are water and covered by the ocean.
TEST(SurfaceLayer, CoupledSurfaceCurrentIsTurnedToTheGridOverCoveredWater)
{
    const std::string prefix = "unit_surface_layer_coupled_current";
    ScopedSurfaceLayerParams params(prefix.c_str());
    SurfaceLayerFields fields;
    const Box& d = fields.domain;   // cells 2..4 in each direction
    set_water_except_column(fields, d.bigEnd(0));
    const Orientation face(Direction::z, Orientation::low);
    auto layer = fields.prepare_layer(face, active_faces({face}), prefix, false, false, "",
                                      Real(0.0), false, RdoCp, false, true);
    const MultiFab& cx = *layer->get_surface_current(0, 0);
    const MultiFab& cy = *layer->get_surface_current(0, 1);
    const int k = d.smallEnd(2);
    EXPECT_EQ(mf_value(cx, IntVect(3, 3, k)), Real(0.0));   // at rest until the coupler calls

    // Uniform east and north components, on the 2D layout a coupler hands over; the row
    // j = 2 has no ocean donor
    const BoxArray ba2d = collapse_z(fields.ba);
    MultiFab east(ba2d, fields.dm, 1, 0), north(ba2d, fields.dm, 1, 0);
    MultiFab cos_alpha(ba2d, fields.dm, 1, 0), sin_alpha(ba2d, fields.dm, 1, 0);
    iMultiFab covered(ba2d, fields.dm, 1, 0);
    const Real e = Real(3.0), n = Real(1.0), alpha = Real(0.5);
    east.setVal(e);
    north.setVal(n);
    cos_alpha.setVal(std::cos(alpha));
    sin_alpha.setVal(std::sin(alpha));
    set_covered_except_row(covered, d.smallEnd(1));
    layer->update_coupled_surface_current(0, east, north, &covered, &cos_alpha, &sin_alpha);

    // The grid axes are turned by alpha from east and north
    const Real u = e * std::cos(alpha) + n * std::sin(alpha);
    const Real v = -e * std::sin(alpha) + n * std::cos(alpha);
    const Real tol = Real(1.0e-14);
    EXPECT_NEAR(mf_value(cx, IntVect(3, 3, k)), u, tol);       // covered water on both sides
    EXPECT_NEAR(mf_value(cx, IntVect(2, 3, k)), u, tol);       // edge face beside water
    EXPECT_EQ(mf_value(cx, IntVect(3, 2, k)), Real(0.0));      // row without an ocean donor
    EXPECT_EQ(mf_value(cx, IntVect(4, 3, k)), Real(0.0));      // land on one side
    EXPECT_NEAR(mf_value(cy, IntVect(3, 4, k)), v, tol);       // covered water on both sides
    EXPECT_NEAR(mf_value(cy, IntVect(3, 5, k)), v, tol);       // edge face over water
    EXPECT_EQ(mf_value(cy, IntVect(3, 3, k)), Real(0.0));      // beside the row without a donor

    // No coverage means no cell is covered, as for the coupled SST
    layer->update_coupled_surface_current(0, east, north, nullptr, &cos_alpha, &sin_alpha);
    EXPECT_EQ(mf_value(cx, IntVect(3, 3, k)), Real(0.0));
}

TEST(SurfaceLayer, ConstantAndCoupledSurfaceCurrentsAreRejectedTogether)
{
    const std::string prefix = "unit_surface_layer_both_currents";
    ScopedSurfaceLayerParams params(prefix.c_str());
    ParmParse pp(prefix);
    pp.addarr("most.surface_current", std::vector<Real>{Real(2.0), Real(1.0)});
    SurfaceLayerFields fields;
    set_water_except_column(fields, fields.domain.bigEnd(0));
    const Orientation face(Direction::z, Orientation::low);
    expect_abort_mentioning([&] {
        fields.prepare_layer(face, active_faces({face}), prefix, false, false, "",
                             Real(0.0), false, RdoCp, false, true);
    }, "cannot be combined");
    pp.remove("most.surface_current");
}

// Motivation: with erf.noahmp_land_from_level0 a finer level keeps its roughness, but a regrid
// interpolated it from level 0's z0, which the land model's stress has replaced by then, so the
// drag of the whole level changed. It must be the file's roughness every time.
TEST(SurfaceLayer, FinerLevelKeepsTheFilesRoughnessWhenItIsMadeAgain)
{
    using namespace erf_surface_layer_test;
    SurfaceLayerFields coarse;
    const IntVect rr(2, 2, 1);
    SurfaceLayerFields fine(amrex::refine(coarse.geom, rr), false, RhoQ1_comp + 1,
                            BoxArray(amrex::refine(coarse.domain, rr)));

    const std::string fname =
        erf_gtest_temp_path("erf_surface_layer_finer_z0_" + std::to_string(sizeof(Real))).string() + ".txt";
    if (ParallelDescriptor::IOProcessor()) {
        std::ofstream f(fname);
        f << std::setprecision(17);
        // enough points for a domain whose indices do not start at 0, as this one's
        for (int j = 0; j <= coarse.domain.bigEnd(1) + 1; ++j) {
            for (int i = 0; i <= coarse.domain.bigEnd(0) + 1; ++i) {
                f << coarse.geom.ProbLo(0) + i*coarse.geom.CellSize(0) << " "
                  << coarse.geom.ProbLo(1) + j*coarse.geom.CellSize(1) << " 0.2\n";
            }
        }
    }
    ParallelDescriptor::Barrier();

    const std::string prefix = "surface_layer_finer_z0_test";
    ParmParse pp(prefix);
    pp.add("most.surf_temp", test_surface_temperature);
    pp.add("most.zref", Real(0.5) * coarse.geom.CellSize(2));
    pp.add("most.roughness_file_name", fname);

    for (const bool land_from_level0 : {true, false}) {
        ParmParse("erf").add("noahmp_land_from_level0", land_from_level0);
        Vector<Geometry> geoms{coarse.geom, fine.geom};
        Vector<std::unique_ptr<MultiFab>> no_qv(2), z_phys_nd(2);
        bool rotate = false;
        const Orientation zlo(Direction::z, Orientation::low);
        SurfaceLayer layer(zlo, geoms, rotate, prefix, no_qv, z_phys_nd, Vector<Vector<Real>>{},
                           MeshType::ConstantDz, TerrainType::None, TurbChoice{}, RdoCp,
                           0.0, 0.0, 0.0, Vector<const eb_*>{}, nullptr, false);
        layer.set_surface_layer_faces(active_faces({zlo}));
        std::unique_ptr<MultiFab> no_qr;
        auto make = [&] (int lev, SurfaceLayerFields& f) {
            layer.make_SurfaceLayer_at_level(lev, 2, f.state, f.theta, no_qv[lev], no_qr, z_phys_nd[lev],
                                             nullptr, nullptr, nullptr, {}, {}, {}, {}, f.sst_data, f.tsk_data, f.lmask);
        };
        make(0, coarse);
        make(1, fine);
        EXPECT_NEAR(layer.get_z0(1)->min(0), 0.2, 1.0e-6);
        layer.get_z0(0)->setVal(Real(0.3));   // what the land model's stress gives on level 0
        make(1, fine);                        // a regrid
        const double expected = land_from_level0 ? 0.2 : 0.3;   // off: as before, level 0's own z0
        EXPECT_NEAR(layer.get_z0(1)->min(0), expected, 1.0e-6);
        EXPECT_NEAR(layer.get_z0(1)->max(0), expected, 1.0e-6);
        ParmParse("erf").remove("noahmp_land_from_level0");
    }
    ParallelDescriptor::Barrier();
    if (ParallelDescriptor::IOProcessor()) { std::remove(fname.c_str()); }
}
