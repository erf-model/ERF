/**
 * \file ERF_Plotfile2DCloudyPBL.cpp
 */
#include "ERF_Plotfile2DCloudyPBL.H"
#include "ERF_Constants.H"
#include "ERF_EOS.H"
#include "ERF_IndexDefines.H"
#include "ERF_ShocConstants.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_TileNoZ.H"

#include <AMReX_Math.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <cmath>
#include <limits>

using namespace amrex;

namespace plotfile2d {
namespace {

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool
eval_cell_thetal (int i, int j, int k,
                  const Array4<const Real>& cons_arr,
                  const Array4<const Real>& p_hse_arr,
                  bool use_hse_pressure,
                  const MoistureComponentIndices& mi,
                  Real& thetal_out) noexcept
{
    const Real rho = cons_arr(i, j, k, Rho_comp);
    const Real rhotheta = cons_arr(i, j, k, RhoTheta_comp);
    if (!Math::isfinite(rho) || rho <= zero || !Math::isfinite(rhotheta)) {
        return false;
    }

    Real qv = zero;
    if (mi.qv >= 0) {
        const Real rhoqv = cons_arr(i, j, k, mi.qv);
        if (!Math::isfinite(rhoqv)) {
            return false;
        }
        qv = amrex::max(Real(zero), rhoqv / rho);
    }

    Real qc = zero;
    if (mi.qc >= 0) {
        const Real rhoqc = cons_arr(i, j, k, mi.qc);
        if (!Math::isfinite(rhoqc)) {
            return false;
        }
        qc = amrex::max(Real(zero), rhoqc / rho);
    }

    Real qi = zero;
    if (mi.qi >= 0) {
        const Real rhoqi = cons_arr(i, j, k, mi.qi);
        if (!Math::isfinite(rhoqi)) {
            return false;
        }
        qi = amrex::max(Real(zero), rhoqi / rho);
    }

    const Real theta = rhotheta / rho;
    if (qc == zero && qi == zero) {
        thetal_out = theta;
        return Math::isfinite(thetal_out);
    }

    const Real pres = use_hse_pressure
        ? p_hse_arr(i, j, k)
        : getPgivenRTh(rhotheta, qv);
    if (!Math::isfinite(pres) || pres <= zero) {
        return false;
    }

    const Real exner = getExnergivenP(pres, RdoCp);
    if (!Math::isfinite(exner) || exner <= Real(1.0e-12)) {
        return false;
    }

    const Real L_s = L_v + shoc::constants::latent_ice();
    thetal_out = theta - (L_v * qc + L_s * qi) / (Cp_d * exner);
    return Math::isfinite(thetal_out);
}

} // namespace

std::string
cloudy_pbl_parameter_error (const CloudyPBLParameters& parameters)
{
    if (!std::isfinite(parameters.inv_min_z) || parameters.inv_min_z < zero) {
        return "erf.plot2d.cloudy_pbl.inv_min_z must be finite and nonnegative";
    }
    if (!std::isfinite(parameters.inv_max_z) || parameters.inv_max_z <= parameters.inv_min_z) {
        return "erf.plot2d.cloudy_pbl.inv_max_z must be finite and greater than inv_min_z";
    }
    if (!std::isfinite(parameters.inv_min_grad) || parameters.inv_min_grad < zero) {
        return "erf.plot2d.cloudy_pbl.inv_min_grad must be finite and nonnegative";
    }
    if (!std::isfinite(parameters.tke_threshold) || parameters.tke_threshold <= zero) {
        return "erf.plot2d.cloudy_pbl.tke_threshold must be finite and positive";
    }
    if (!std::isfinite(parameters.tke_max_z) || parameters.tke_max_z <= zero) {
        return "erf.plot2d.cloudy_pbl.tke_max_z must be finite and positive";
    }
    if (!std::isfinite(parameters.cloud_q_threshold) || parameters.cloud_q_threshold <= zero) {
        return "erf.plot2d.cloudy_pbl.cloud_q_threshold must be finite and positive";
    }
    return {};
}

CloudyPBLParameters
parse_cloudy_pbl_parameters ()
{
    CloudyPBLParameters parameters;
    ParmParse pp("erf.plot2d.cloudy_pbl");
    // Literal keys so that the inputs schema and documentation checker see each one.
    pp.query("inv_min_z", parameters.inv_min_z);
    pp.query("inv_max_z", parameters.inv_max_z);
    pp.query("inv_min_grad", parameters.inv_min_grad);
    pp.query("tke_threshold", parameters.tke_threshold);
    pp.query("tke_max_z", parameters.tke_max_z);
    pp.query("cloud_q_threshold", parameters.cloud_q_threshold);
    const auto error = cloudy_pbl_parameter_error(parameters);
    if (!error.empty()) {
        Abort(error);
    }
    return parameters;
}

void
print_cloudy_pbl_parameters (const CloudyPBLParameters& parameters)
{
    amrex::Print output;
    output.SetPrecision(std::numeric_limits<Real>::max_digits10);
    output << "Plot2D cloudy PBL: inv_min_z=" << parameters.inv_min_z
           << " inv_max_z=" << parameters.inv_max_z
           << " inv_min_grad=" << parameters.inv_min_grad
           << " tke_threshold=" << parameters.tke_threshold
           << " tke_max_z=" << parameters.tke_max_z
           << " cloud_q_threshold=" << parameters.cloud_q_threshold << "\n";
}

bool
pblh_tke_available (const SolverChoice& solver_choice) noexcept
{
    for (const auto& tc : solver_choice.turbChoice) {
        if (tc.use_tke) {
            return true;
        }
    }
    return false;
}

bool
cloud_heights_available (const MoistureComponentIndices& indices) noexcept
{
    return (indices.qc >= 0) || (indices.qi >= 0);
}

void
fill_cloudy_pbl (MultiFab& dst,
                 int z_inv_thetal_comp,
                 int pblh_tke_comp,
                 int cloud_top_comp,
                 int cloud_base_comp,
                 const MultiFab& cons,
                 const MultiFab& z_phys_nd,
                 const MultiFab& z_sfc_nd,
                 const MoistureComponentIndices& indices,
                 const CloudyPBLParameters& parameters,
                 int klo,
                 int khi,
                 const MultiFab* p_hse)
{
    if (z_inv_thetal_comp < 0 && pblh_tke_comp < 0 &&
        cloud_top_comp < 0 && cloud_base_comp < 0) {
        return;
    }

    const auto error = cloudy_pbl_parameter_error(parameters);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(error.empty(), error);
    AMREX_ALWAYS_ASSERT(z_inv_thetal_comp < dst.nComp());
    AMREX_ALWAYS_ASSERT(pblh_tke_comp < dst.nComp());
    AMREX_ALWAYS_ASSERT(cloud_top_comp < dst.nComp());
    AMREX_ALWAYS_ASSERT(cloud_base_comp < dst.nComp());

    const bool do_inv = (z_inv_thetal_comp >= 0);
    const bool has_ke = (cons.nComp() > RhoKE_comp);
    const bool do_tke = (pblh_tke_comp >= 0) && has_ke;
    const bool have_clouds = cloud_heights_available(indices);
    const bool do_cloud = (cloud_top_comp >= 0 || cloud_base_comp >= 0) && have_clouds;

    if (pblh_tke_comp >= 0 && !has_ke) {
        dst.setVal(cloudy_pbl_missing, pblh_tke_comp, 1, 0);
    }
    if (!have_clouds) {
        if (cloud_top_comp >= 0) {
            dst.setVal(cloudy_pbl_missing, cloud_top_comp, 1, 0);
        }
        if (cloud_base_comp >= 0) {
            dst.setVal(cloudy_pbl_missing, cloud_base_comp, 1, 0);
        }
    }
    if (!do_inv && !do_tke && !do_cloud) {
        return;
    }

    const bool use_hse_pressure = (p_hse != nullptr);
    const Real inv_min_z = parameters.inv_min_z;
    const Real inv_max_z = parameters.inv_max_z;
    const Real inv_min_grad = parameters.inv_min_grad;
    const Real tke_threshold = parameters.tke_threshold;
    const Real tke_max_z = parameters.tke_max_z;
    const Real cloud_q_threshold = parameters.cloud_q_threshold;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TileNoZ()); mfi.isValid(); ++mfi) {
        const Box& xy_bx = mfi.tilebox();
        const auto dst_arr = dst.array(mfi);
        const auto cons_arr = cons.const_array(mfi);
        const auto z_nd_arr = z_phys_nd.const_array(mfi);
        const auto z_sfc_arr = z_sfc_nd.const_array(mfi);
        const auto p_hse_arr = use_hse_pressure
            ? p_hse->const_array(mfi)
            : Array4<const Real>{};

        ParallelFor(xy_bx, [=] AMREX_GPU_DEVICE(int i, int j, int k_dst) noexcept {
            // 1. z_inv_thetal: midpoint AGL of the pair (k, k+1) with largest
            //    d(theta_l)/dz inside [inv_min_z, inv_max_z].
            if (do_inv) {
                Real best_grad = inv_min_grad;
                Real best_z = cloudy_pbl_missing;
                bool found_inv = false;
                bool inv_ok = (khi > klo);

                Real z_prev = zero;
                Real thl_prev = zero;
                if (inv_ok) {
                    z_prev = Compute_Zrel_AtCellCenter(i, j, klo, z_sfc_arr, z_nd_arr);
                    inv_ok = Math::isfinite(z_prev) &&
                             eval_cell_thetal(i, j, klo, cons_arr, p_hse_arr,
                                              use_hse_pressure, indices, thl_prev);
                }

                for (int k = klo; k < khi && inv_ok; ++k) {
                    const Real z_next = Compute_Zrel_AtCellCenter(i, j, k + 1, z_sfc_arr, z_nd_arr);
                    Real thl_next = zero;
                    if (!Math::isfinite(z_next) ||
                        !eval_cell_thetal(i, j, k + 1, cons_arr, p_hse_arr,
                                          use_hse_pressure, indices, thl_next)) {
                        inv_ok = false;
                        break;
                    }
                    const Real dz = z_next - z_prev;
                    if (!(dz > zero)) {
                        inv_ok = false;
                        break;
                    }
                    const Real z_mid = Real(0.5) * (z_prev + z_next);
                    if (z_mid >= inv_min_z && z_mid <= inv_max_z) {
                        const Real grad = (thl_next - thl_prev) / dz;
                        if (grad > best_grad) {
                            best_grad = grad;
                            best_z = z_mid;
                            found_inv = true;
                        }
                    }
                    z_prev = z_next;
                    thl_prev = thl_next;
                }

                dst_arr(i, j, k_dst, z_inv_thetal_comp) =
                    (inv_ok && found_inv) ? best_z : cloudy_pbl_missing;
            }

            // 2. pblh_tke: top-down search below tke_max_z for the highest cell
            //    with TKE >= tke_threshold, linearly interpolated across (k, k+1).
            if (do_tke) {
                Real z_tke = cloudy_pbl_missing;
                bool tke_ok = (khi >= klo);
                bool found_tke = false;
                Real z_above = zero;
                Real tke_above = zero;
                bool have_above = false;

                for (int k = khi; k >= klo && tke_ok; --k) {
                    const Real rho = cons_arr(i, j, k, Rho_comp);
                    const Real rhoke = cons_arr(i, j, k, RhoKE_comp);
                    const Real z_k = Compute_Zrel_AtCellCenter(i, j, k, z_sfc_arr, z_nd_arr);
                    if (!Math::isfinite(rho) || rho <= zero ||
                        !Math::isfinite(rhoke) || !Math::isfinite(z_k)) {
                        tke_ok = false;
                        break;
                    }
                    if (!found_tke) {
                        const Real tke_k = rhoke / rho;
                        if (z_k <= tke_max_z && tke_k >= tke_threshold) {
                            if (have_above && tke_above < tke_threshold &&
                                tke_k > tke_above && z_above > z_k) {
                                z_tke = z_k + (tke_k - tke_threshold) / (tke_k - tke_above) *
                                              (z_above - z_k);
                            } else {
                                z_tke = z_k;
                            }
                            if (!Math::isfinite(z_tke)) {
                                tke_ok = false;
                                break;
                            }
                            found_tke = true;
                        }
                        z_above = z_k;
                        tke_above = tke_k;
                        have_above = true;
                    }
                }

                dst_arr(i, j, k_dst, pblh_tke_comp) =
                    (tke_ok && found_tke) ? z_tke : cloudy_pbl_missing;
            }

            // 3. cloud_base_height and cloud_top_height: lowest and highest cell
            //    centers AGL with (qc + qi) >= cloud_q_threshold.
            if (do_cloud) {
                Real z_base = cloudy_pbl_missing;
                Real z_top = cloudy_pbl_missing;
                bool found_cloud = false;
                bool cloud_ok = (khi >= klo);

                for (int k = klo; k <= khi && cloud_ok; ++k) {
                    const Real rho = cons_arr(i, j, k, Rho_comp);
                    const Real z_k = Compute_Zrel_AtCellCenter(i, j, k, z_sfc_arr, z_nd_arr);
                    if (!Math::isfinite(rho) || rho <= zero || !Math::isfinite(z_k)) {
                        cloud_ok = false;
                        break;
                    }
                    Real q_cld = zero;
                    if (indices.qc >= 0) {
                        const Real rhoqc = cons_arr(i, j, k, indices.qc);
                        if (!Math::isfinite(rhoqc)) {
                            cloud_ok = false;
                            break;
                        }
                        q_cld += amrex::max(Real(zero), rhoqc / rho);
                    }
                    if (indices.qi >= 0) {
                        const Real rhoqi = cons_arr(i, j, k, indices.qi);
                        if (!Math::isfinite(rhoqi)) {
                            cloud_ok = false;
                            break;
                        }
                        q_cld += amrex::max(Real(zero), rhoqi / rho);
                    }
                    if (q_cld >= cloud_q_threshold) {
                        if (!found_cloud) {
                            z_base = z_k;
                            found_cloud = true;
                        }
                        z_top = z_k;
                    }
                }

                if (cloud_top_comp >= 0) {
                    dst_arr(i, j, k_dst, cloud_top_comp) =
                        (cloud_ok && found_cloud) ? z_top : cloudy_pbl_missing;
                }
                if (cloud_base_comp >= 0) {
                    dst_arr(i, j, k_dst, cloud_base_comp) =
                        (cloud_ok && found_cloud) ? z_base : cloudy_pbl_missing;
                }
            }
        });
    }
}

} // namespace plotfile2d
