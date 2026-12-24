#include <AMReX_BCRec.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include <ERF_DataStruct.H>
#include <ERF_Diffusion.H>
#include <ERF_IndexDefines.H>
#include <ERF_SurfaceLayer.H>

#include "ERF_GTestTridiagReference.H"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace amrex;

// ComputeDiffusivityYSU populates EddyDiff::HGAMT_v (HGAMT / h) alongside HGAMU_v and HGAMV_v
// whenever erf.enable_ysu_countergradient is enabled (matching WRF module_bl_ysu.F, where HGAMQ
// enters only VPERT for the PBL height diagnosis and not the moisture diffusion equation).
// ERF applies the full nonlocal countergradient flux (+rhoAlpha * gamma) in explicit vertical
// diffusion (AddScalarCountergradientVerticalFlux) across every vert_implicit_fac, closing
// immersed wall faces (wall_face33 == 0) without scaling partial-cell faces above them.
// TurbChoice::uses_theta_countergradient() enables HGAMT_v for both MRF and YSU, while
// uses_moisture_countergradient() keeps HGAMQ_v MRF-only and uses_momentum_countergradient()
// enables HGAMU_v/HGAMV_v for YSU.

namespace {

using erf_gtest_diffusion::thomas;

Real
tol_for_scale (const Real scale)
{
  return scale * (sizeof(Real) == 8 ? Real(1.e-12) : Real(2.e-5));
}

constexpr int NZ   = 8;
constexpr Real DZ  = Real(0.25);
constexpr Real RHO = Real(1.2);
constexpr Real KH  = Real(0.65);
constexpr Real KQ  = Real(0.55);
constexpr Real DT  = Real(0.3);
constexpr Real HFX_SFC = Real(0.18); // scalar_zflux > 0 adds upward surface heating to row 0

double gamma_theta_cell (int k) { return 0.24 - 0.015 * double(k); }
double gamma_q_cell     (int k) { return 0.012 - 0.0008 * double(k); }

void
fill_terrain (const std::vector<Real>& znd, FArrayBox& z_nd, FArrayBox& detJ)
{
  Gpu::DeviceVector<Real> zv(znd.size());
  Gpu::copy(Gpu::hostToDevice, znd.begin(), znd.end(), zv.begin());
  const Real* zp = zv.data();
  const Real dzb = znd[1] - znd[0], dzt = znd[NZ] - znd[NZ-1], ztop = znd[NZ];
  auto zn = z_nd.array();
  ParallelFor(z_nd.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
    amrex::ignore_unused(i, j);
    zn(i,j,k) = (k < 0) ? Real(k)*dzb : ((k > NZ) ? ztop + Real(k-NZ)*dzt : zp[k]);
  });
  auto dj = detJ.array();
  ParallelFor(detJ.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
    dj(i,j,k) = (zn(i,j,k+1) - zn(i,j,k)) / DZ;
  });
  Gpu::streamSynchronize();
}

// Full-height column (0 .. NZ-1), matching ERF_RefineBox.cpp's full-column requirement for PBL
// levels.
struct ScalarColumn
{
  Box cells{IntVect(0), IntVect(0, 0, NZ-1)};
  Box domain{IntVect(0), IntVect(0, 0, NZ-1)};
  std::vector<Real> znd;
  FArrayBox cons, z_nd, detJ, mf_mx, mf_my, mu_turb, sfc_zflux;
  std::vector<BCRec> bcs;
  GpuArray<Real, AMREX_SPACEDIM*2> bc_neumann{Real(0.0), Real(0.0), Real(0.0),
                                              Real(0.0), Real(0.0), Real(0.0)};
  SolverChoice solver;
  GpuArray<Real, AMREX_SPACEDIM> dxInv{Real(1.0), Real(1.0), Real(1.0)/DZ};

  explicit ScalarColumn (const std::vector<Real>& z_nodes)
    : znd(z_nodes)
  {
    const Box g = grow(cells, 2);
    cons.resize(g, RhoQ1_comp + 1);
    z_nd.resize(grow(convert(cells, IntVect(1)), 2), 1);
    detJ.resize(g, 1);
    mf_mx.resize(g, 1);
    mf_my.resize(g, 1);
    mu_turb.resize(g, EddyDiff::NumDiffs);
    sfc_zflux.resize(surroundingNodes(cells, 2), 1);

    cons.setVal<RunOn::Device>(Real(0.0));
    cons.setVal<RunOn::Device>(RHO, cons.box(), Rho_comp, 1);
    mf_mx.setVal<RunOn::Device>(Real(1.0));
    mf_my.setVal<RunOn::Device>(Real(1.0));
    sfc_zflux.setVal<RunOn::Device>(Real(0.0));
    sfc_zflux.setVal<RunOn::Device>(HFX_SFC, Box(IntVect(0,0,0), IntVect(0,0,0)), 0, 1);
    fill_terrain(znd, z_nd, detJ);

    mu_turb.setVal<RunOn::Device>(Real(0.0));
    mu_turb.setVal<RunOn::Device>(KH, mu_turb.box(), EddyDiff::Theta_v, 1);
    mu_turb.setVal<RunOn::Device>(KQ, mu_turb.box(), EddyDiff::Q_v, 1);
    {
      FArrayBox ht(mu_turb.box(), 1, The_Pinned_Arena());
      FArrayBox hq(mu_turb.box(), 1, The_Pinned_Arena());
      auto hta = ht.array();
      auto hqa = hq.array();
      for (int k = ht.box().smallEnd(2); k <= ht.box().bigEnd(2); ++k) {
        for (int j = ht.box().smallEnd(1); j <= ht.box().bigEnd(1); ++j) {
          for (int i = ht.box().smallEnd(0); i <= ht.box().bigEnd(0); ++i) {
            hta(i,j,k) = Real(gamma_theta_cell(k));
            hqa(i,j,k) = Real(gamma_q_cell(k));
          }
        }
      }
      Gpu::copy(Gpu::hostToDevice, ht.dataPtr(0), ht.dataPtr(0) + ht.size(),
                mu_turb.dataPtr(EddyDiff::HGAMT_v));
      Gpu::copy(Gpu::hostToDevice, hq.dataPtr(0), hq.dataPtr(0) + hq.size(),
                mu_turb.dataPtr(EddyDiff::HGAMQ_v));
      Gpu::streamSynchronize();
    }

    bcs.resize(BCVars::NumTypes);
    for (auto& bc : bcs) {
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        bc.setLo(d, (d < 2) ? ERFBCType::int_dir : ERFBCType::foextrap);
        bc.setHi(d, (d < 2) ? ERFBCType::int_dir : ERFBCType::foextrap);
      }
    }

    solver.diffChoice.molec_diff_type = MolecDiffType::None;
    solver.turbChoice.resize(1);
    solver.turbChoice[0].use_kturb = true;
    solver.turbChoice[0].pbl_type = PBLType::YSU;
    solver.turbChoice[0].enable_ysu_countergradient = true;
    solver.turbChoice[0].enable_mrf_countergradient = false;
  }

  double zc (int k) const { return 0.5 * (double(znd[k]) + double(znd[k+1])); }
  double dz (int k) const { return double(znd[k+1]) - double(znd[k]); }

  void set_scalar (int comp, const std::vector<double>& phi)
  {
    FArrayBox h(cons.box(), 1, The_Pinned_Arena());
    auto ha = h.array();
    for (int k = cons.box().smallEnd(2); k <= cons.box().bigEnd(2); ++k) {
      const int kc = (k < 0) ? 0 : ((k >= NZ) ? NZ - 1 : k);
      const double v = double(RHO) * phi[kc];
      for (int j = cons.box().smallEnd(1); j <= cons.box().bigEnd(1); ++j) {
        for (int i = cons.box().smallEnd(0); i <= cons.box().bigEnd(0); ++i) {
          ha(i,j,k) = Real(v);
        }
      }
    }
    Gpu::copy(Gpu::hostToDevice, h.dataPtr(0), h.dataPtr(0) + h.size(), cons.dataPtr(comp));
    Gpu::streamSynchronize();
  }

  std::vector<double> scalar (int comp) const
  {
    FArrayBox h(cons.box(), 1, The_Pinned_Arena());
    Gpu::copy(Gpu::deviceToHost, cons.dataPtr(comp), cons.dataPtr(comp) + cons.box().numPts(),
              h.dataPtr(0));
    Gpu::streamSynchronize();
    const auto ha = h.const_array();
    std::vector<double> phi(NZ, 0.0);
    for (int k = 0; k < NZ; ++k) { phi[k] = double(ha(0,0,k)) / double(RHO); }
    return phi;
  }

  double integral (const std::vector<double>& phi) const
  {
    double s = 0.0;
    for (int k = 0; k < NZ; ++k) { s += dz(k) * double(RHO) * phi[k]; }
    return s;
  }

  void solve (int comp, int form, bool use_sfc_flux = false, Real implicit_fac = Real(1.0))
  {
    step_split(comp, form, implicit_fac, DT, nullptr,
               Real(0.0), Real(0.0), Real(1.0), Real(1.0),
               use_sfc_flux);
  }

  // Full explicit + implicit vertical diffusion step on one conserved scalar component:
  // explicit downgradient (1 - implicit_fac) + full countergradient (factor 1) in
  // DiffusionSrcForState_{N,S,T}, followed by implicit downgradient (implicit_fac) in
  // ImplicitDiffForStateLU_{N,S,T}, and total vertical reflux register accumulation when requested.
  void step_split (int comp, int form, Real implicit_fac, Real dt_step,
                   std::vector<double>* reflux_fz_out = nullptr,
                   Real slope_x = Real(0.0), Real slope_y = Real(0.0),
                   Real map_x = Real(1.0), Real map_y = Real(1.0),
                   bool use_sfc_flux = false,
                   const Array4<const Real>& wall_face33 = {})
  {
    const Box g = cons.box();
    mf_mx.setVal<RunOn::Device>(map_x);
    mf_my.setVal<RunOn::Device>(map_y);

    // Populate tilted terrain if requested (form == 2): h_zeta and detJ stay unchanged
    if (form == 2 && (slope_x != Real(0.0) || slope_y != Real(0.0))) {
      Gpu::DeviceVector<Real> zv(znd.size());
      Gpu::copy(Gpu::hostToDevice, znd.begin(), znd.end(), zv.begin());
      const Real* zp = zv.data();
      const Real dzb = znd[1] - znd[0], dzt = znd[NZ] - znd[NZ-1], ztop = znd[NZ];
      auto zn = z_nd.array();
      ParallelFor(z_nd.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real zb = (k < 0) ? Real(k)*dzb : ((k > NZ) ? ztop + Real(k-NZ)*dzt : zp[k]);
        zn(i,j,k) = zb + slope_x * Real(i) + slope_y * Real(j);
      });
      auto dj = detJ.array();
      ParallelFor(detJ.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        dj(i,j,k) = (zn(i,j,k+1) - zn(i,j,k)) / DZ;
      });
      Gpu::streamSynchronize();
    }

    FArrayBox prim(g, RhoQ1_comp);
    prim.setVal<RunOn::Device>(Real(0.0));
    {
      const auto ca = cons.const_array();
      const auto pa = prim.array();
      const int pcomp = comp - 1;
      ParallelFor(g, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        pa(i,j,k,pcomp) = ca(i,j,k,comp) / ca(i,j,k,Rho_comp);
      });
    }

    FArrayBox rhs(cells, RhoQ1_comp + 1);
    rhs.setVal<RunOn::Device>(Real(0.0));

    FArrayBox xflux(grow(surroundingNodes(cells, 0), IntVect(0,0,1)), 1);
    FArrayBox yflux(grow(surroundingNodes(cells, 1), IntVect(0,0,1)), 1);
    FArrayBox zflux(surroundingNodes(cells, 2), 1);
    xflux.setVal<RunOn::Device>(Real(0.0));
    yflux.setVal<RunOn::Device>(Real(0.0));
    zflux.setVal<RunOn::Device>(Real(0.0));

    FArrayBox u(grow(surroundingNodes(cells, 0), 1), 1);
    FArrayBox v(grow(surroundingNodes(cells, 1), 1), 1);
    u.setVal<RunOn::Device>(Real(0.0));
    v.setVal<RunOn::Device>(Real(0.0));

    FArrayBox mf_ux(grow(surroundingNodes(cells, 0), 2), 1);
    FArrayBox mf_uy(grow(surroundingNodes(cells, 0), 2), 1);
    FArrayBox mf_vx(grow(surroundingNodes(cells, 1), 2), 1);
    FArrayBox mf_vy(grow(surroundingNodes(cells, 1), 2), 1);
    mf_ux.setVal<RunOn::Device>(map_x);
    mf_uy.setVal<RunOn::Device>(map_y);
    mf_vx.setVal<RunOn::Device>(map_x);
    mf_vy.setVal<RunOn::Device>(map_y);

    FArrayBox z_cc(g, 1);
    FArrayBox ax(grow(surroundingNodes(cells, 0), 1), 1);
    FArrayBox ay(grow(surroundingNodes(cells, 1), 1), 1);
    FArrayBox az(grow(surroundingNodes(cells, 2), 1), 1);
    ax.setVal<RunOn::Device>(Real(1.0));
    ay.setVal<RunOn::Device>(Real(1.0));
    az.setVal<RunOn::Device>(Real(1.0));
    {
      const auto zn = z_nd.const_array();
      const auto zc_arr = z_cc.array();
      ParallelFor(g, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        zc_arr(i,j,k) = Real(0.125) * (
          zn(i,j,k) + zn(i+1,j,k) + zn(i,j+1,k) + zn(i+1,j+1,k) +
          zn(i,j,k+1) + zn(i+1,j,k+1) + zn(i,j+1,k+1) + zn(i+1,j+1,k+1));
      });
      const auto axa = ax.array();
      ParallelFor(ax.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        axa(i,j,k) = Real(0.5) * ((zn(i,j,k+1) - zn(i,j,k)) + (zn(i,j+1,k+1) - zn(i,j+1,k))) / DZ;
      });
      const auto aya = ay.array();
      ParallelFor(ay.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        aya(i,j,k) = Real(0.5) * ((zn(i,j,k+1) - zn(i,j,k)) + (zn(i+1,j,k+1) - zn(i+1,j,k))) / DZ;
      });
    }

    FArrayBox hfx_x(xflux.box(), 1), hfx_y(yflux.box(), 1), hfx_z(zflux.box(), 1);
    FArrayBox qfx1_x(xflux.box(), 1), qfx1_y(yflux.box(), 1), qfx1_z(zflux.box(), 1);
    FArrayBox qfx2_z(zflux.box(), 1);
    hfx_x.setVal<RunOn::Device>(Real(0.0)); hfx_y.setVal<RunOn::Device>(Real(0.0)); hfx_z.setVal<RunOn::Device>(Real(0.0));
    qfx1_x.setVal<RunOn::Device>(Real(0.0)); qfx1_y.setVal<RunOn::Device>(Real(0.0)); qfx1_z.setVal<RunOn::Device>(Real(0.0));
    qfx2_z.setVal<RunOn::Device>(Real(0.0));

    FArrayBox rflx_x(surroundingNodes(cells, 0), RhoQ1_comp + 1);
    FArrayBox rflx_y(surroundingNodes(cells, 1), RhoQ1_comp + 1);
    FArrayBox rflx_z(surroundingNodes(cells, 2), RhoQ1_comp + 1);
    rflx_x.setVal<RunOn::Device>(Real(0.0));
    rflx_y.setVal<RunOn::Device>(Real(0.0));
    rflx_z.setVal<RunOn::Device>(Real(0.0));
    const ScalarDiffusionRefluxViews reflux_views{
      rflx_x.array(), rflx_y.array(), rflx_z.array()
    };

    Gpu::DeviceVector<BCRec> bcs_d(bcs.size());
    Gpu::copy(Gpu::hostToDevice, bcs.begin(), bcs.end(), bcs_d.begin());
    Vector<std::unique_ptr<SurfaceLayer>> empty_sl(6);

    std::vector<Real> dzh(NZ);
    for (int k = 0; k < NZ; ++k) { dzh[k] = znd[k+1] - znd[k]; }
    Gpu::DeviceVector<Real> dzd(NZ);
    Gpu::copy(Gpu::hostToDevice, dzh.begin(), dzh.end(), dzd.begin());

    Array4<Real> hx = hfx_x.array(), hy = hfx_y.array(), hz = hfx_z.array();
    Array4<Real> q1x = qfx1_x.array(), q1y = qfx1_y.array(), q1z = qfx1_z.array();
    Array4<Real> q2z = qfx2_z.array();

    if (form == 0) {
      DiffusionSrcForState_N(
        cells, domain, comp, 1, u.const_array(), v.const_array(),
        cons.const_array(), prim.const_array(), rhs.array(),
        xflux.array(), yflux.array(), zflux.array(), dxInv,
        mf_mx.const_array(), mf_ux.const_array(), mf_vx.const_array(),
        mf_my.const_array(), mf_uy.const_array(), mf_vy.const_array(),
        hx, hy, hz, q1x, q1y, q1z, q2z,
        mu_turb.const_array(), solver, 0, bcs_d.data(), false, empty_sl,
        implicit_fac, &reflux_views, wall_face33);
    } else if (form == 1) {
      DiffusionSrcForState_S(
        cells, domain, comp, 1, u.const_array(), v.const_array(),
        cons.const_array(), prim.const_array(), rhs.array(),
        xflux.array(), yflux.array(), zflux.array(), dzd, dxInv,
        mf_mx.const_array(), mf_ux.const_array(), mf_vx.const_array(),
        mf_my.const_array(), mf_uy.const_array(), mf_vy.const_array(),
        hx, hy, hz, q1x, q1y, q1z, q2z,
        mu_turb.const_array(), solver, 0, bcs_d.data(), false, empty_sl,
        implicit_fac, &reflux_views);
    } else {
      DiffusionSrcForState_T(
        cells, domain, comp, 1, false, u.const_array(), v.const_array(),
        cons.const_array(), prim.const_array(), rhs.array(),
        xflux.array(), yflux.array(), zflux.array(),
        z_nd.const_array(), z_cc.const_array(),
        ax.const_array(), ay.const_array(), az.const_array(), detJ.const_array(),
        dxInv,
        mf_mx.const_array(), mf_ux.const_array(), mf_vx.const_array(),
        mf_my.const_array(), mf_uy.const_array(), mf_vy.const_array(),
        hx, hy, hz, q1x, q1y, q1z, q2z,
        mu_turb.const_array(), solver, 0, bcs_d.data(), bcs.data(), false, empty_sl,
        implicit_fac, &reflux_views);
    }

    // Advance explicit tendency
    {
      const auto ca = cons.array();
      const auto ra = rhs.const_array();
      ParallelFor(cells, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        ca(i,j,k,comp) += dt_step * ra(i,j,k,comp);
      });
    }

    if (implicit_fac > Real(0.0)) {
      const Array4<const Real> flx = use_sfc_flux ? sfc_zflux.const_array() : Array4<const Real>{};
      if (form == 0) {
        ImplicitDiffForStateLU_N(cells, domain, 0, comp, double(dt_step), bc_neumann,
                                 cons.array(), dxInv, flx,
                                 mu_turb.const_array(), solver, bcs.data(),
                                 use_sfc_flux, implicit_fac, wall_face33);
      } else if (form == 1) {
        ImplicitDiffForStateLU_S(cells, domain, 0, comp, double(dt_step), bc_neumann,
                                 cons.array(), dzd, flx,
                                 mu_turb.const_array(), solver, bcs.data(),
                                 use_sfc_flux, implicit_fac);
      } else {
        ImplicitDiffForStateLU_T(cells, domain, 0, comp, double(dt_step), bc_neumann,
                                 cons.array(), z_nd.const_array(), detJ.const_array(),
                                 dxInv, flx, mu_turb.const_array(),
                                 solver, bcs.data(), use_sfc_flux, implicit_fac,
                                 mf_mx.const_array(), mf_my.const_array(), false);
      }

      if (reflux_fz_out != nullptr) {
        FArrayBox imp_fz(surroundingNodes(cells, 2), 1);
        imp_fz.setVal<RunOn::Device>(Real(0.0));
        if (form == 0) {
          ImplicitVerticalFluxForReflux_N(
            cells, domain, 0, comp, implicit_fac, cons.const_array(), dxInv,
            mu_turb.const_array(), solver, mf_mx.const_array(), mf_my.const_array(),
            imp_fz.array());
        } else if (form == 1) {
          ImplicitVerticalFluxForReflux_S(
            cells, domain, 0, comp, implicit_fac, cons.const_array(), dzd,
            mu_turb.const_array(), solver, mf_mx.const_array(), mf_my.const_array(),
            imp_fz.array());
        } else {
          ImplicitVerticalFluxForReflux_T(
            cells, domain, 0, comp, implicit_fac, cons.const_array(),
            z_nd.const_array(), dxInv, mu_turb.const_array(), solver,
            mf_mx.const_array(), mf_my.const_array(), false, imp_fz.array());
        }
        const auto rza = rflx_z.array();
        const auto iza = imp_fz.const_array();
        ParallelFor(imp_fz.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
          rza(i,j,k,comp) += iza(i,j,k,0);
        });
      }
    }

    Gpu::streamSynchronize();

    if (reflux_fz_out != nullptr) {
      FArrayBox hz_host(rflx_z.box(), 1, The_Pinned_Arena());
      Gpu::copy(Gpu::deviceToHost, rflx_z.dataPtr(comp),
                rflx_z.dataPtr(comp) + rflx_z.box().numPts(), hz_host.dataPtr(0));
      Gpu::streamSynchronize();
      const auto ha = hz_host.const_array();
      reflux_fz_out->assign(NZ + 1, 0.0);
      for (int k = 0; k <= NZ; ++k) { (*reflux_fz_out)[k] = double(ha(0,0,k)); }
    }
  }

  std::vector<double> reference (int comp, const std::vector<double>& phi,
                                 bool with_cg, bool use_sfc_flux = false,
                                 double implicit_fac = 1.0,
                                 double dt = double(DT)) const
  {
    const double mol = (solver.diffChoice.molec_diff_type == MolecDiffType::ConstantAlpha)
                     ? double(RHO) * double((comp == RhoTheta_comp) ? solver.diffChoice.alpha_T
                                                                    : solver.diffChoice.alpha_C)
                     : ((solver.diffChoice.molec_diff_type == MolecDiffType::Constant)
                        ? double((comp == RhoTheta_comp) ? solver.diffChoice.rhoAlpha_T
                                                         : solver.diffChoice.rhoAlpha_C)
                        : 0.0);
    const double kv  = mol + ((comp == RhoTheta_comp) ? double(KH) : double(KQ));
    const double rho = double(RHO);
    const double exp_fac = 1.0 - implicit_fac;
    auto gam = [comp] (int k) {
      return (comp == RhoTheta_comp) ? gamma_theta_cell(k) : gamma_q_cell(k);
    };
    std::vector<double> a(NZ, 0.0), b(NZ), c(NZ, 0.0), r(NZ);
    for (int k = 0; k < NZ; ++k) {
      b[k] = rho * dz(k);
      r[k] = rho * dz(k) * phi[k];
      if (k == 0 && use_sfc_flux) {
        r[0] += dt * double(HFX_SFC);
      }
      if (k > 0) {
        const double g_tot = dt * kv / (zc(k) - zc(k-1));
        const double g_imp = implicit_fac * g_tot;
        const double g_exp = exp_fac * g_tot;
        b[k] += g_imp;
        a[k] -= g_imp;
        r[k] += g_exp * (phi[k-1] - phi[k]);
        if (with_cg) {
          // (1 - fac) explicit + fac implicit = 1 * dt * kv * gam_face
          r[k] += (exp_fac + implicit_fac) * dt * kv * 0.5 * (gam(k) + gam(k-1));
        }
      }
      if (k < NZ-1) {
        const double g_tot = dt * kv / (zc(k+1) - zc(k));
        const double g_imp = implicit_fac * g_tot;
        const double g_exp = exp_fac * g_tot;
        b[k] += g_imp;
        c[k] -= g_imp;
        r[k] += g_exp * (phi[k+1] - phi[k]);
        if (with_cg) {
          r[k] -= (exp_fac + implicit_fac) * dt * kv * 0.5 * (gam(k) + gam(k+1));
        }
      }
    }
    return thomas(a, b, c, r);
  }
};

std::vector<Real>
uniform_levels ()
{
  std::vector<Real> z(NZ+1);
  for (int k = 0; k <= NZ; ++k) { z[k] = Real(k) * DZ; }
  return z;
}

std::vector<Real>
stretched_levels ()
{
  std::vector<Real> z(NZ+1);
  Real h = Real(0.1);
  z[0] = Real(0.0);
  for (int k = 1; k <= NZ; ++k) { z[k] = z[k-1] + h; h *= Real(1.3); }
  return z;
}

std::vector<double>
initial_theta ()
{
  std::vector<double> th(NZ);
  for (int k = 0; k < NZ; ++k) { th[k] = 300.0 + 0.05 * double(k) - 0.01 * double(k*k); }
  return th;
}

std::vector<double>
initial_qv ()
{
  std::vector<double> qv(NZ);
  for (int k = 0; k < NZ; ++k) { qv[k] = 0.012 - 0.0005 * double(k) + 0.00003 * double(k*k); }
  return qv;
}

const char* form_name (int form) { return (form == 0) ? "N" : ((form == 1) ? "S" : "T"); }

} // namespace

TEST(ImplicitScalarCountergradient, SelectorsMatchWRFAndMRFConventions)
{
  TurbChoice tc;
  // Default YSU enables theta and momentum countergradient, but not moisture (WRF module_bl_ysu.F)
  tc.pbl_type = PBLType::YSU;
  EXPECT_TRUE(tc.uses_theta_countergradient());
  EXPECT_FALSE(tc.uses_moisture_countergradient());
  EXPECT_TRUE(tc.uses_momentum_countergradient());

  tc.enable_ysu_countergradient = false;
  EXPECT_FALSE(tc.uses_theta_countergradient());
  EXPECT_FALSE(tc.uses_moisture_countergradient());
  EXPECT_FALSE(tc.uses_momentum_countergradient());

  // MRF enables theta and moisture countergradient when enable_mrf_countergradient is true
  tc.pbl_type = PBLType::MRF;
  tc.enable_ysu_countergradient = true;
  EXPECT_FALSE(tc.uses_theta_countergradient());
  EXPECT_FALSE(tc.uses_moisture_countergradient());
  EXPECT_FALSE(tc.uses_momentum_countergradient());

  tc.enable_mrf_countergradient = true;
  EXPECT_TRUE(tc.uses_theta_countergradient());
  EXPECT_TRUE(tc.uses_moisture_countergradient());
  EXPECT_FALSE(tc.uses_momentum_countergradient());

  // Non-MRF/YSU closures never enable countergradient fluxes
  tc.pbl_type = PBLType::MYNN25;
  EXPECT_FALSE(tc.uses_theta_countergradient());
  EXPECT_FALSE(tc.uses_moisture_countergradient());
  EXPECT_FALSE(tc.uses_momentum_countergradient());
}

TEST(ImplicitScalarCountergradient, YSUThetaConservesAndMatchesReferenceOnFullColumns)
{
  const auto th0   = initial_theta();
  const Real scale = Real(350.0);
  for (bool use_sfc_flux : {false, true}) {
    for (int form = 0; form < 3; ++form) {
      ScalarColumn c((form == 0) ? uniform_levels() : stretched_levels());
      c.set_scalar(RhoTheta_comp, th0);
      c.solve(RhoTheta_comp, form, use_sfc_flux);
      const auto th_new = c.scalar(RhoTheta_comp);
      const auto ref_cg = c.reference(RhoTheta_comp, th0, true, use_sfc_flux);
      const auto ref_no = c.reference(RhoTheta_comp, th0, false, use_sfc_flux);

      const double expected_budget = c.integral(th0) + (use_sfc_flux ? double(DT) * double(HFX_SFC) : 0.0);
      EXPECT_NEAR(c.integral(th_new), expected_budget, double(tol_for_scale(scale)))
        << "sfc " << use_sfc_flux << " form " << form_name(form);

      for (int k = 0; k < NZ; ++k) {
        EXPECT_NEAR(th_new[k], ref_cg[k], double(tol_for_scale(scale)))
          << "sfc " << use_sfc_flux << " form " << form_name(form) << " k " << k;
      }
      // Positive gamma_theta moves heat upward out of the lowest cell relative to pure downgradient
      EXPECT_LT(th_new[0], ref_no[0]) << "sfc " << use_sfc_flux << " form " << form_name(form);
      EXPECT_GT(th_new[NZ-1], ref_no[NZ-1]) << "sfc " << use_sfc_flux << " form " << form_name(form);
    }
  }
}

TEST(ImplicitScalarCountergradient, YSUMoistureExcludesCountergradientWhileMRFIncludesIt)
{
  const auto qv0   = initial_qv();
  const Real scale = Real(0.02);
  for (int form = 0; form < 3; ++form) {
    // YSU: moisture solve is pure downgradient even if HGAMQ_v is populated
    ScalarColumn c_ysu((form == 0) ? uniform_levels() : stretched_levels());
    c_ysu.set_scalar(RhoQ1_comp, qv0);
    c_ysu.solve(RhoQ1_comp, form);
    const auto qv_ysu = c_ysu.scalar(RhoQ1_comp);
    const auto ref_no = c_ysu.reference(RhoQ1_comp, qv0, false);
    for (int k = 0; k < NZ; ++k) {
      EXPECT_NEAR(qv_ysu[k], ref_no[k], double(tol_for_scale(scale)))
        << "YSU qv form " << form_name(form) << " k " << k;
    }

    // MRF with enable_mrf_countergradient: moisture solve includes HGAMQ_v
    ScalarColumn c_mrf((form == 0) ? uniform_levels() : stretched_levels());
    c_mrf.solver.turbChoice[0].pbl_type = PBLType::MRF;
    c_mrf.solver.turbChoice[0].enable_mrf_countergradient = true;
    c_mrf.set_scalar(RhoQ1_comp, qv0);
    c_mrf.solve(RhoQ1_comp, form);
    const auto qv_mrf = c_mrf.scalar(RhoQ1_comp);
    const auto ref_cg = c_mrf.reference(RhoQ1_comp, qv0, true);
    for (int k = 0; k < NZ; ++k) {
      EXPECT_NEAR(qv_mrf[k], ref_cg[k], double(tol_for_scale(scale)))
        << "MRF qv form " << form_name(form) << " k " << k;
    }
  }
}

// Motivation: explicit vertical diffusion must carry the (1 - vert_implicit_fac) share of the
// nonlocal countergradient flux across N, S, and T meshes so that every stage applies the full
// countergradient flux and conserves column mass/heat for any vert_implicit_fac in [0, 1]
// (erf-model/ERF#5586).
TEST(ImplicitScalarCountergradient, ExplicitAndSemiImplicitThetaMatchReferenceAndConserve)
{
  const auto th0   = initial_theta();
  const Real scale = Real(350.0);
  const Real dt_s  = Real(0.02);
  for (Real fac : {Real(0.0), Real(0.35), Real(0.5), Real(1.0)}) {
    for (bool use_consA : {false, true}) {
      for (int form = 0; form < 3; ++form) {
        ScalarColumn c((form == 0) ? uniform_levels() : stretched_levels());
        if (use_consA) {
          c.solver.diffChoice.molec_diff_type = MolecDiffType::ConstantAlpha;
          c.solver.diffChoice.alpha_T = Real(0.05);
        }
        c.set_scalar(RhoTheta_comp, th0);
        c.step_split(RhoTheta_comp, form, fac, dt_s, nullptr,
                     Real(0.0), Real(0.0), Real(1.15), Real(0.85));
        const auto th_new = c.scalar(RhoTheta_comp);
        const auto ref_cg = c.reference(RhoTheta_comp, th0, true, false, double(fac), double(dt_s));
        const auto ref_no = c.reference(RhoTheta_comp, th0, false, false, double(fac), double(dt_s));

        EXPECT_NEAR(c.integral(th_new), c.integral(th0), double(tol_for_scale(scale)))
          << "fac " << fac << " consA " << use_consA << " form " << form_name(form);

        for (int k = 0; k < NZ; ++k) {
          EXPECT_NEAR(th_new[k], ref_cg[k], double(tol_for_scale(scale)))
            << "fac " << fac << " consA " << use_consA << " form " << form_name(form) << " k " << k;
        }
        EXPECT_LT(th_new[0], ref_no[0])
          << "fac " << fac << " consA " << use_consA << " form " << form_name(form);
        EXPECT_GT(th_new[NZ-1], ref_no[NZ-1])
          << "fac " << fac << " consA " << use_consA << " form " << form_name(form);
      }
    }
  }
}

// Motivation: on a uniform scalar state (zero downgradient flux everywhere, even on sloped terrain
// with nonzero horizontal diffusivity and map factors != 1), the total vertical reflux register
// flux (AddScalarDiffusionRefluxFluxes_{N,S,T} + ImplicitVerticalFluxForReflux_{N,S,T}) must equal
// +rhoAlpha * gamma_face / (mx * my) on interior faces and 0 on domain bottom/top faces,
// independent of vert_implicit_fac (erf-model/ERF#5586).
TEST(ImplicitScalarCountergradient, RefluxVerticalFluxIncludesExplicitAndImplicitShares)
{
  const std::vector<double> th_uniform(NZ, 300.0);
  const std::vector<double> qv_uniform(NZ, 0.010);
  const Real mx = Real(1.15), my = Real(0.85);
  const Real dt_s = Real(0.01);

  for (Real fac : {Real(0.0), Real(0.35), Real(0.5), Real(1.0)}) {
    for (int form = 0; form < 3; ++form) {
      // YSU theta on uniform, stretched, and sloped terrain (form == 2)
      ScalarColumn c_th((form == 0) ? uniform_levels() : stretched_levels());
      c_th.mu_turb.setVal<RunOn::Device>(Real(0.4), c_th.mu_turb.box(), EddyDiff::Theta_h, 1);
      c_th.solver.diffChoice.molec_diff_type = MolecDiffType::ConstantAlpha;
      c_th.solver.diffChoice.alpha_T = Real(0.05);
      c_th.set_scalar(RhoTheta_comp, th_uniform);
      std::vector<double> fz_th;
      c_th.step_split(RhoTheta_comp, form, fac, dt_s, &fz_th,
                      Real(0.25), Real(-0.15), mx, my);
      const auto th_new = c_th.scalar(RhoTheta_comp);
      const auto th_ref = c_th.reference(RhoTheta_comp, th_uniform, true, false, double(fac), double(dt_s));

      const double rho_alpha_th = double(RHO) * 0.05 + double(KH);
      const double mfsq = double(mx) * double(my);
      EXPECT_NEAR(fz_th[0],  0.0, double(tol_for_scale(Real(1.0)))) << "fac " << fac << " form " << form_name(form);
      EXPECT_NEAR(fz_th[NZ], 0.0, double(tol_for_scale(Real(1.0)))) << "fac " << fac << " form " << form_name(form);
      for (int k = 1; k < NZ; ++k) {
        const double imp_dg = -double(fac) * rho_alpha_th * (th_ref[k] - th_ref[k-1]) / (c_th.zc(k) - c_th.zc(k-1));
        const double cg_flx = rho_alpha_th * 0.5 * (gamma_theta_cell(k) + gamma_theta_cell(k-1));
        const double expected = (imp_dg + cg_flx) / mfsq;
        // In float the implicit share differences two theta ~ 300 that each carry the rounding of
        // the solve and of rhotheta / rho (~2 eps 300): fac rhoAlpha 4 eps 300 / (dz mx my), up
        // to 9e-4 at fac = 1 on the 0.115 face of the stretched column (seen: 1.75 eps 300 at most);
        // the implicit share is 5e-4 to 5e-2 on the faces next to the ends (8-77 times this) and
        // the countergradient share ~0.17.
        const double imp_round = (sizeof(Real) == 4)
          ? double(fac) * rho_alpha_th * 4.0 * double(std::numeric_limits<Real>::epsilon()) * 300.0
            / ((c_th.zc(k) - c_th.zc(k-1)) * mfsq)
          : 0.0;
        EXPECT_NEAR(fz_th[k], expected, std::max(double(tol_for_scale(Real(1.0))), imp_round))
          << "theta reflux fac " << fac << " form " << form_name(form) << " face " << k;
      }
      for (int k = 0; k < NZ; ++k) {
        const double dcons = double(RHO) * c_th.dz(k) * (th_new[k] - th_uniform[k]);
        const double div_f = -double(dt_s) * mfsq * (fz_th[k+1] - fz_th[k]);
        EXPECT_NEAR(dcons, div_f, double(tol_for_scale(Real(350.0))))
          << "theta cell-reflux conservation fac " << fac << " form " << form_name(form) << " k " << k;
      }

      // YSU moisture: no countergradient reflux on any stage
      ScalarColumn c_ysu_q((form == 0) ? uniform_levels() : stretched_levels());
      c_ysu_q.set_scalar(RhoQ1_comp, qv_uniform);
      std::vector<double> fz_ysu_q;
      c_ysu_q.step_split(RhoQ1_comp, form, fac, dt_s, &fz_ysu_q,
                         Real(0.2), Real(-0.1), mx, my);
      for (int k = 0; k <= NZ; ++k) {
        EXPECT_NEAR(fz_ysu_q[k], 0.0, double(tol_for_scale(Real(1.0e-2))))
          << "YSU qv reflux fac " << fac << " form " << form_name(form) << " face " << k;
      }

      // MRF moisture: full countergradient reflux across explicit + implicit shares
      ScalarColumn c_mrf_q((form == 0) ? uniform_levels() : stretched_levels());
      c_mrf_q.solver.turbChoice[0].pbl_type = PBLType::MRF;
      c_mrf_q.solver.turbChoice[0].enable_mrf_countergradient = true;
      c_mrf_q.set_scalar(RhoQ1_comp, qv_uniform);
      std::vector<double> fz_mrf_q;
      c_mrf_q.step_split(RhoQ1_comp, form, fac, dt_s, &fz_mrf_q,
                         Real(0.2), Real(-0.1), mx, my);
      const auto qv_new = c_mrf_q.scalar(RhoQ1_comp);
      const auto qv_ref = c_mrf_q.reference(RhoQ1_comp, qv_uniform, true, false, double(fac), double(dt_s));
      for (int k = 0; k < NZ; ++k) {
        EXPECT_NEAR(qv_new[k], qv_ref[k], double(tol_for_scale(Real(0.02))))
          << "MRF qv state fac " << fac << " form " << form_name(form) << " k " << k;
      }
      EXPECT_NEAR(fz_mrf_q[0],  0.0, double(tol_for_scale(Real(1.0e-2)))) << "fac " << fac << " form " << form_name(form);
      EXPECT_NEAR(fz_mrf_q[NZ], 0.0, double(tol_for_scale(Real(1.0e-2)))) << "fac " << fac << " form " << form_name(form);
      for (int k = 1; k < NZ; ++k) {
        const double imp_dg = -double(fac) * double(KQ) * (qv_ref[k] - qv_ref[k-1]) / (c_mrf_q.zc(k) - c_mrf_q.zc(k-1));
        const double cg_flx = double(KQ) * 0.5 * (gamma_q_cell(k) + gamma_q_cell(k-1));
        const double expected = (imp_dg + cg_flx) / mfsq;
        EXPECT_NEAR(fz_mrf_q[k], expected, double(tol_for_scale(Real(1.0e-2))))
          << "MRF qv reflux fac " << fac << " form " << form_name(form) << " face " << k;
      }
      for (int k = 0; k < NZ; ++k) {
        const double dcons = double(RHO) * c_mrf_q.dz(k) * (qv_new[k] - qv_uniform[k]);
        const double div_f = -double(dt_s) * mfsq * (fz_mrf_q[k+1] - fz_mrf_q[k]);
        EXPECT_NEAR(dcons, div_f, double(tol_for_scale(Real(0.02))))
          << "MRF qv cell-reflux conservation fac " << fac << " form " << form_name(form) << " k " << k;
      }
    }
  }
}

// Motivation: with the fraction-stress immersed wall law (erf.if_wall_form = fraction_stress /
// erf.pbl_ib_aware), ib_wall_face33 is 0 on the closed bottom face of an immersed wall cell
// (kwall) and g = dz / dz_eff on the face above a partial wall cell (kwall + 1).  A closed wall
// face must carry zero countergradient flux so heat and moisture do not leak between solid and
// fluid cells, while the partial-cell derivative factor g > 0 on kwall + 1 must not scale the
// non-derivative countergradient flux +rhoAlpha * gamma_face.
TEST(ImplicitScalarCountergradient, ImmersedWallFaceClosesCountergradientFluxWithoutScalingAboveFace)
{
  constexpr int kwall = 3;
  const Real g_above = Real(1.75); // dz / dz_eff > 1 on the face above a partial wall cell
  const Real mx = Real(1.1), my = Real(0.9);
  const double mfsq = double(mx) * double(my);
  const Real dt_s = Real(0.02);

  auto make_wall_face = [&] (const Box& cells) {
    FArrayBox wf(grow(surroundingNodes(cells, 2), 1), 1);
    FArrayBox hwf(wf.box(), 1, The_Pinned_Arena());
    hwf.setVal<RunOn::Host>(Real(1.0));
    auto wa = hwf.array();
    for (int j = wf.box().smallEnd(1); j <= wf.box().bigEnd(1); ++j) {
      for (int i = wf.box().smallEnd(0); i <= wf.box().bigEnd(0); ++i) {
        wa(i, j, kwall)     = Real(0.0);
        wa(i, j, kwall + 1) = g_above;
      }
    }
    Gpu::copy(Gpu::hostToDevice, hwf.dataPtr(0), hwf.dataPtr(0) + hwf.size(), wf.dataPtr(0));
    Gpu::streamSynchronize();
    return wf;
  };

  // 1) Uniform scalar state with fac = 0: downgradient flux is identically zero everywhere, so
  //    reflux_fz directly isolates the explicit countergradient face flux on every z face.
  {
    ScalarColumn c_th(uniform_levels());
    const FArrayBox wf = make_wall_face(c_th.cells);
    const std::vector<double> th_uniform(NZ, 300.0);
    c_th.set_scalar(RhoTheta_comp, th_uniform);
    std::vector<double> fz_th;
    c_th.step_split(RhoTheta_comp, 0, Real(0.0), dt_s, &fz_th,
                    Real(0.0), Real(0.0), mx, my, false, wf.const_array());

    EXPECT_NEAR(fz_th[0],     0.0, double(tol_for_scale(Real(1.0))));
    EXPECT_NEAR(fz_th[kwall], 0.0, double(tol_for_scale(Real(1.0))));
    EXPECT_NEAR(fz_th[NZ],    0.0, double(tol_for_scale(Real(1.0))));
    for (int k = 1; k < NZ; ++k) {
      if (k == kwall) { continue; }
      const double expected = double(KH) * 0.5 * (gamma_theta_cell(k) + gamma_theta_cell(k - 1)) / mfsq;
      EXPECT_NEAR(fz_th[k], expected, double(tol_for_scale(Real(1.0)))) << "theta face " << k;
    }

    ScalarColumn c_q(uniform_levels());
    c_q.solver.turbChoice[0].pbl_type = PBLType::MRF;
    c_q.solver.turbChoice[0].enable_mrf_countergradient = true;
    const std::vector<double> qv_uniform(NZ, 0.010);
    c_q.set_scalar(RhoQ1_comp, qv_uniform);
    std::vector<double> fz_q;
    c_q.step_split(RhoQ1_comp, 0, Real(0.0), dt_s, &fz_q,
                   Real(0.0), Real(0.0), mx, my, false, wf.const_array());

    EXPECT_NEAR(fz_q[0],     0.0, double(tol_for_scale(Real(1.0e-2))));
    EXPECT_NEAR(fz_q[kwall], 0.0, double(tol_for_scale(Real(1.0e-2))));
    EXPECT_NEAR(fz_q[NZ],    0.0, double(tol_for_scale(Real(1.0e-2))));
    for (int k = 1; k < NZ; ++k) {
      if (k == kwall) { continue; }
      const double expected = double(KQ) * 0.5 * (gamma_q_cell(k) + gamma_q_cell(k - 1)) / mfsq;
      EXPECT_NEAR(fz_q[k], expected, double(tol_for_scale(Real(1.0e-2)))) << "qv face " << k;
    }
  }

  // 2) Non-uniform theta (YSU) and qv (MRF) across fac in {0, 0.6, 1}: solid (0 .. kwall-1) and
  //    fluid (kwall .. NZ-1) sub-columns are completely decoupled across kwall and each conserves
  //    its own column integral.
  const auto th0 = initial_theta();
  const auto qv0 = initial_qv();
  for (Real fac : {Real(0.0), Real(0.6), Real(1.0)}) {
    ScalarColumn c_th(uniform_levels());
    const FArrayBox wf = make_wall_face(c_th.cells);
    c_th.set_scalar(RhoTheta_comp, th0);
    c_th.step_split(RhoTheta_comp, 0, fac, dt_s, nullptr,
                    Real(0.0), Real(0.0), Real(1.0), Real(1.0), false, wf.const_array());
    const auto th_new = c_th.scalar(RhoTheta_comp);
    double solid0 = 0.0, solid1 = 0.0, fluid0 = 0.0, fluid1 = 0.0;
    for (int k = 0; k < NZ; ++k) {
      if (k < kwall) {
        solid0 += c_th.dz(k) * double(RHO) * th0[k];
        solid1 += c_th.dz(k) * double(RHO) * th_new[k];
      } else {
        fluid0 += c_th.dz(k) * double(RHO) * th0[k];
        fluid1 += c_th.dz(k) * double(RHO) * th_new[k];
      }
    }
    EXPECT_NEAR(solid1, solid0, double(tol_for_scale(Real(350.0)))) << "theta solid fac " << fac;
    EXPECT_NEAR(fluid1, fluid0, double(tol_for_scale(Real(350.0)))) << "theta fluid fac " << fac;

    ScalarColumn c_q(uniform_levels());
    c_q.solver.turbChoice[0].pbl_type = PBLType::MRF;
    c_q.solver.turbChoice[0].enable_mrf_countergradient = true;
    c_q.set_scalar(RhoQ1_comp, qv0);
    c_q.step_split(RhoQ1_comp, 0, fac, dt_s, nullptr,
                   Real(0.0), Real(0.0), Real(1.0), Real(1.0), false, wf.const_array());
    const auto qv_new = c_q.scalar(RhoQ1_comp);
    double qsolid0 = 0.0, qsolid1 = 0.0, qfluid0 = 0.0, qfluid1 = 0.0;
    for (int k = 0; k < NZ; ++k) {
      if (k < kwall) {
        qsolid0 += c_q.dz(k) * double(RHO) * qv0[k];
        qsolid1 += c_q.dz(k) * double(RHO) * qv_new[k];
      } else {
        qfluid0 += c_q.dz(k) * double(RHO) * qv0[k];
        qfluid1 += c_q.dz(k) * double(RHO) * qv_new[k];
      }
    }
    EXPECT_NEAR(qsolid1, qsolid0, double(tol_for_scale(Real(0.02)))) << "qv solid fac " << fac;
    EXPECT_NEAR(qfluid1, qfluid0, double(tol_for_scale(Real(0.02)))) << "qv fluid fac " << fac;
  }
}
