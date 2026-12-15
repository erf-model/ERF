#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Gpu.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <gtest/gtest.h>

#include "ERF_Constants.H"
#include "ERF_DataStruct.H"
#include "ERF_EOS.H"
#include "ERF_IndexDefines.H"
#include "ERF_Plotfile2DCatalog.H"
#include "ERF_Plotfile2DCloudyPBL.H"
#include "ERF_Plotfile2DUtils.H"
#include "ERF_Plotfile2DWaterPath.H"
#include "ERF_ShocConstants.H"

using namespace amrex;
using namespace plotfile2d;

namespace
{

constexpr int kNlev = 8;

Box make_column_domain ()
{
    return Box(IntVect(0, 0, 0), IntVect(1, 0, kNlev - 1));
}

BoxArray make_column_ba ()
{
    BoxArray ba(make_column_domain());
    ba.maxSize(16);
    return ba;
}

BoxArray make_slab_ba (const BoxArray& ba3d)
{
    BoxList bl = ba3d.boxList();
    for (auto& b : bl) {
        b.setRange(2, 0);
    }
    return BoxArray(std::move(bl));
}

void fill_flat_z_coords (MultiFab& z_phys_nd,
                         MultiFab& z_sfc_nd,
                         Real dz,
                         Real z0)
{
    for (MFIter mfi(z_phys_nd); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto z_arr = z_phys_nd.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            z_arr(i, j, k) = z0 + Real(k) * dz;
        });
    }
    for (MFIter mfi(z_sfc_nd); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto zs_arr = z_sfc_nd.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            zs_arr(i, j, k) = z0;
        });
    }
    Gpu::streamSynchronize();
}

void fill_column_profile (MultiFab& cons,
                          MultiFab& p_hse,
                          int target_i,
                          const GpuArray<Real, kNlev>& theta_prof,
                          const GpuArray<Real, kNlev>& qc_prof,
                          const GpuArray<Real, kNlev>& qi_prof,
                          const GpuArray<Real, kNlev>& tke_prof,
                          const GpuArray<Real, kNlev>& pres_prof,
                          const MoistureComponentIndices& mi)
{
    for (MFIter mfi(cons); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto c_arr = cons.array(mfi);
        auto p_arr = p_hse.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (i != target_i) {
                return;
            }
            const Real rho = Real(1.1);
            c_arr(i, j, k, Rho_comp) = rho;
            c_arr(i, j, k, RhoTheta_comp) = rho * theta_prof[k];
            c_arr(i, j, k, RhoKE_comp) = rho * tke_prof[k];
            if (mi.qv >= 0) {
                c_arr(i, j, k, mi.qv) = rho * Real(0.01);
            }
            if (mi.qc >= 0) {
                c_arr(i, j, k, mi.qc) = rho * qc_prof[k];
            }
            if (mi.qi >= 0) {
                c_arr(i, j, k, mi.qi) = rho * qi_prof[k];
            }
            p_arr(i, j, k) = pres_prof[k];
        });
    }
    Gpu::streamSynchronize();
}

void poison_cell_rho (MultiFab& cons, int target_i, int target_k)
{
    const Real nan_val = std::numeric_limits<Real>::quiet_NaN();
    for (MFIter mfi(cons); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        auto c_arr = cons.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (i == target_i && k == target_k) {
                c_arr(i, j, k, Rho_comp) = nan_val;
            }
        });
    }
    Gpu::streamSynchronize();
}

Real read_slab_value (const MultiFab& dst, int target_i, int comp)
{
    Gpu::streamSynchronize();
    Real result = std::numeric_limits<Real>::max();
    for (MFIter mfi(dst); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.validbox();
        if (bx.contains(IntVect(target_i, 0, 0))) {
            FArrayBox host_fab(bx, dst.nComp(), The_Pinned_Arena());
            Gpu::copy(Gpu::deviceToHost, dst[mfi].dataPtr(),
                      dst[mfi].dataPtr() + bx.numPts() * dst.nComp(),
                      host_fab.dataPtr());
            Gpu::streamSynchronize();
            result = host_fab(IntVect(target_i, 0, 0), comp);
        }
    }
    ParallelDescriptor::ReduceRealMin(result);
    return result;
}

bool has_name (const Vector<std::string>& names, const std::string& target)
{
    return std::find(names.begin(), names.end(), target) != names.end();
}

} // namespace

TEST(CloudyPBL, CatalogAndAvailability)
{
    for (const char* name : {"z_inv_thetal", "pblh_tke", "cloud_top_height", "cloud_base_height"}) {
        const auto* desc = find_diagnostic(name);
        ASSERT_NE(desc, nullptr) << name;
        EXPECT_STREQ(desc->units, "m");
        EXPECT_EQ(desc->category, DiagnosticCategory::PBL);
        EXPECT_EQ(desc->missing_policy, MissingPolicy::FillMinus999WhenUnavailable);
    }

    SolverChoice dry;
    dry.moisture_type = MoistureType::None;
    dry.moisture_indices = MoistureComponentIndices{};
    const auto dry_names = available_diagnostic_names(dry);
    EXPECT_TRUE(has_name(dry_names, "z_inv_thetal"));
    EXPECT_FALSE(has_name(dry_names, "pblh_tke"));
    EXPECT_FALSE(has_name(dry_names, "cloud_top_height"));
    EXPECT_FALSE(has_name(dry_names, "cloud_base_height"));

    SolverChoice tke_moist;
    tke_moist.moisture_type = MoistureType::Kessler;
    tke_moist.moisture_indices.qv = RhoQ1_comp;
    tke_moist.moisture_indices.qc = RhoQ2_comp;
    tke_moist.turbChoice.resize(1);
    tke_moist.turbChoice[0].use_tke = true;
    const auto moist_names = available_diagnostic_names(tke_moist);
    EXPECT_TRUE(has_name(moist_names, "z_inv_thetal"));
    EXPECT_TRUE(has_name(moist_names, "pblh_tke"));
    EXPECT_TRUE(has_name(moist_names, "cloud_top_height"));
    EXPECT_TRUE(has_name(moist_names, "cloud_base_height"));
}

// Motivation: FillPlot2DVars assigns cloudy-PBL components ahead of the
// LandSurface / NearSurface / dynamic-soil loop; canonical selection order must
// keep all four cloudy-PBL fields before LandSurface, NearSurface, and dynamic
// soil layers so component indices and plotfile variable names stay aligned.
TEST(CloudyPBL, CanonicalOrderPrecedesLandSurfaceAndDynamicSoilFields)
{
    SolverChoice sc;
    sc.moisture_type = MoistureType::Kessler;
    sc.moisture_indices.qv = RhoQ1_comp;
    sc.moisture_indices.qc = RhoQ2_comp;
    sc.turbChoice.resize(1);
    sc.turbChoice[0].use_tke = true;

    const Vector<std::string> active_lsm{"t_sfc", "smois_1", "tslb_1", "smois_2"};
    const auto available = available_diagnostic_names(sc, true, active_lsm);

    const Vector<std::string> requested{
        "smois_2", "cloud_base_height", "temperature_2m", "t_sfc",
        "z_inv_thetal", "smois_1", "pblh_tke", "cloud_top_height", "tslb_1"
    };
    const auto selection = select_requested_plot_variables(requested, available);
    EXPECT_TRUE(selection.unavailable.empty());

    const Vector<std::string> expected{
        "z_inv_thetal", "pblh_tke", "cloud_top_height", "cloud_base_height",
        "t_sfc", "temperature_2m", "smois_1", "tslb_1", "smois_2"
    };
    EXPECT_EQ(selection.accepted, expected);
}

TEST(CloudyPBL, ParameterValidation)
{
    CloudyPBLParameters ok;
    EXPECT_TRUE(cloudy_pbl_parameter_error(ok).empty());

    CloudyPBLParameters bad_bounds = ok;
    bad_bounds.inv_max_z = bad_bounds.inv_min_z;
    EXPECT_FALSE(cloudy_pbl_parameter_error(bad_bounds).empty());

    CloudyPBLParameters bad_tke = ok;
    bad_tke.tke_threshold = Real(0.0);
    EXPECT_FALSE(cloudy_pbl_parameter_error(bad_tke).empty());

    CloudyPBLParameters bad_q = ok;
    bad_q.cloud_q_threshold = Real(-1.0e-5);
    EXPECT_FALSE(cloudy_pbl_parameter_error(bad_q).empty());
}

TEST(CloudyPBL, AnalyticCloudyInversionDecoupledTkeAndCloudBounds)
{
    const BoxArray ba3d = make_column_ba();
    const BoxArray ba2d = make_slab_ba(ba3d);
    const DistributionMapping dm(ba3d);

    MoistureComponentIndices mi;
    mi.qv = RhoQ1_comp;
    mi.qc = RhoQ2_comp;
    mi.qi = RhoQ3_comp;

    const int ncomp_cons = RhoQ3_comp + 1;
    MultiFab cons(ba3d, dm, ncomp_cons, 0);
    MultiFab p_hse(ba3d, dm, 1, 0);
    MultiFab z_phys_nd(convert(ba3d, IntVect(1, 1, 1)), dm, 1, 0);
    MultiFab z_sfc_nd(convert(ba2d, IntVect(1, 1, 0)), dm, 1, 0);
    MultiFab dst(ba2d, dm, 4, 0);

    // Uniform dz = 200 m above z0 = 350 m terrain -> cell centers AGL are:
    // k = 0..7 -> z_agl = 100, 300, 500, 700, 900, 1100, 1300, 1500 m.
    const Real dz = Real(200.0);
    const Real z0 = Real(350.0);
    fill_flat_z_coords(z_phys_nd, z_sfc_nd, dz, z0);

    const GpuArray<Real, kNlev> pres_prof{{
        Real(100000.0), Real(98000.0), Real(96000.0), Real(94000.0),
        Real(92000.0),  Real(90000.0), Real(88000.0), Real(86000.0)
    }};

    // Column i = 0:
    //   - Constant theta_l = 295 K in k = 0..4, even though a cloud in k = 3..4
    //     has qc = 0.001 kg/kg (raising dry theta by ~2.5 K at cloud base k=3!).
    //   - Sharp inversion jump in theta_l from 295 K (k=4) to 301 K (k=5):
    //     midpoint AGL between z=900 and z=1100 is 1000 m.
    //   - Decoupled TKE: 0.20 (k=0,1), dips to 0.02 (k=2), rises to 0.15 (k=3,4),
    //     drops to 0.01 (k=5). Top-down threshold 0.05 interpolates between
    //     z=900 (0.15) and z=1100 (0.01) -> 900 + (0.10/0.14)*200 = 1042.857 m.
    //   - Cloud condensate in k=3 (z=700 m) and k=4 (z=900 m), plus thin ice at
    //     k=6 (z=1300 m, qi = 2e-5) -> cloud_base = 700 m, cloud_top = 1300 m.
    GpuArray<Real, kNlev> th0{};
    const GpuArray<Real, kNlev> qc0{{
        Real(0.0), Real(0.0), Real(0.0), Real(1.0e-3),
        Real(1.0e-3), Real(0.0), Real(0.0), Real(0.0)
    }};
    const GpuArray<Real, kNlev> qi0{{
        Real(0.0), Real(0.0), Real(0.0), Real(0.0),
        Real(0.0), Real(0.0), Real(2.0e-5), Real(0.0)
    }};
    const GpuArray<Real, kNlev> thl0{{
        Real(295.0), Real(295.0), Real(295.0), Real(295.0),
        Real(295.0), Real(301.0), Real(302.0), Real(303.0)
    }};
    const Real L_s = L_v + shoc::constants::latent_ice();
    for (int k = 0; k < kNlev; ++k) {
        const Real exner = getExnergivenP(pres_prof[k], RdoCp);
        th0[k] = thl0[k] + (L_v * qc0[k] + L_s * qi0[k]) / (Cp_d * exner);
    }
    const GpuArray<Real, kNlev> tke0{{
        Real(0.20), Real(0.20), Real(0.02), Real(0.15),
        Real(0.15), Real(0.01), Real(0.001), Real(0.001)
    }};
    fill_column_profile(cons, p_hse, 0, th0, qc0, qi0, tke0, pres_prof, mi);

    // Column i = 1: neutral dry clear-sky quiescent column -> all four return -999.
    const GpuArray<Real, kNlev> th1{{
        Real(295.0), Real(295.0), Real(295.0), Real(295.0),
        Real(295.0), Real(295.0), Real(295.0), Real(295.0)
    }};
    const GpuArray<Real, kNlev> zero_prof{};
    const GpuArray<Real, kNlev> tke1{{
        Real(0.001), Real(0.001), Real(0.001), Real(0.001),
        Real(0.001), Real(0.001), Real(0.001), Real(0.001)
    }};
    fill_column_profile(cons, p_hse, 1, th1, zero_prof, zero_prof, tke1, pres_prof, mi);

    CloudyPBLParameters params;
    fill_cloudy_pbl(dst, 0, 1, 2, 3, cons, z_phys_nd, z_sfc_nd,
                    mi, params, 0, kNlev - 1, &p_hse);

    EXPECT_NEAR(read_slab_value(dst, 0, 0), Real(1000.0), Real(1.0e-4));
    EXPECT_NEAR(read_slab_value(dst, 0, 1),
                Real(900.0) + (Real(0.10) / Real(0.14)) * Real(200.0),
                Real(1.0e-3));
    EXPECT_NEAR(read_slab_value(dst, 0, 2), Real(1300.0), Real(1.0e-4));
    EXPECT_NEAR(read_slab_value(dst, 0, 3), Real(700.0), Real(1.0e-4));

    EXPECT_EQ(read_slab_value(dst, 1, 0), cloudy_pbl_missing);
    EXPECT_EQ(read_slab_value(dst, 1, 1), cloudy_pbl_missing);
    EXPECT_EQ(read_slab_value(dst, 1, 2), cloudy_pbl_missing);
    EXPECT_EQ(read_slab_value(dst, 1, 3), cloudy_pbl_missing);

    // Nonfinite density anywhere in column 0 forces missing outputs.
    poison_cell_rho(cons, 0, 2);
    fill_cloudy_pbl(dst, 0, 1, 2, 3, cons, z_phys_nd, z_sfc_nd,
                    mi, params, 0, kNlev - 1, &p_hse);
    for (int comp = 0; comp < 4; ++comp) {
        EXPECT_EQ(read_slab_value(dst, 0, comp), cloudy_pbl_missing);
    }
}
