#include <AMReX_BCRec.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include <ERF_DataStruct.H>
#include <ERF_Diffusion.H>
#include <ERF_IndexDefines.H>

#include "ERF_GTestTridiagReference.H"

#include <gtest/gtest.h>

#include <cmath>
#include <vector>

using namespace amrex;

// ComputeDiffusivityYSU populates EddyDiff::HGAMT_v (HGAMT / h) alongside HGAMU_v and HGAMV_v
// whenever erf.enable_ysu_countergradient is enabled (matching WRF module_bl_ysu.F, where HGAMQ
// enters only VPERT for the PBL height diagnosis and not the moisture diffusion equation).
// Previously, ERF_ImplicitPre.H gated the theta countergradient flag only on MRF, leaving YSU's
// nonlocal heat countergradient flux inactive.  TurbChoice::uses_theta_countergradient() enables
// HGAMT_v for both MRF and YSU, while uses_moisture_countergradient() keeps HGAMQ_v MRF-only and
// uses_momentum_countergradient() enables HGAMU_v/HGAMV_v for YSU.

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

  void solve (int comp, int form, bool use_sfc_flux = false)
  {
    const bool use_cg = (comp == RhoTheta_comp)
                      ? solver.turbChoice[0].uses_theta_countergradient()
                      : ((comp == RhoQ1_comp) && solver.turbChoice[0].uses_moisture_countergradient());
    const Array4<const Real> flx = use_sfc_flux ? sfc_zflux.const_array() : Array4<const Real>{};
    if (form == 0) {
      ImplicitDiffForStateLU_N(cells, domain, 0, comp, double(DT), bc_neumann,
                               cons.array(), dxInv, flx,
                               mu_turb.const_array(), solver, bcs.data(),
                               use_sfc_flux, Real(1.0), use_cg);
    } else if (form == 1) {
      std::vector<Real> dzh(NZ);
      for (int k = 0; k < NZ; ++k) { dzh[k] = znd[k+1] - znd[k]; }
      Gpu::DeviceVector<Real> dzd(NZ);
      Gpu::copy(Gpu::hostToDevice, dzh.begin(), dzh.end(), dzd.begin());
      ImplicitDiffForStateLU_S(cells, domain, 0, comp, double(DT), bc_neumann,
                               cons.array(), dzd, flx,
                               mu_turb.const_array(), solver, bcs.data(),
                               use_sfc_flux, Real(1.0), use_cg);
    } else {
      ImplicitDiffForStateLU_T(cells, domain, 0, comp, double(DT), bc_neumann,
                               cons.array(), z_nd.const_array(), detJ.const_array(),
                               dxInv, flx, mu_turb.const_array(),
                               solver, bcs.data(), use_sfc_flux, Real(1.0), use_cg,
                               mf_mx.const_array(), mf_my.const_array(), false);
    }
    Gpu::streamSynchronize();
  }

  std::vector<double> reference (int comp, const std::vector<double>& phi,
                                 bool with_cg, bool use_sfc_flux = false) const
  {
    const double kv  = (comp == RhoTheta_comp) ? double(KH) : double(KQ);
    const double dt  = double(DT);
    const double rho = double(RHO);
    auto gam = [comp] (int k) {
      return (comp == RhoTheta_comp) ? gamma_theta_cell(k) : gamma_q_cell(k);
    };
    std::vector<double> a(NZ, 0.0), b(NZ), c(NZ, 0.0), r(NZ);
    for (int k = 0; k < NZ; ++k) {
      b[k] = rho * dz(k);
      r[k] = rho * dz(k) * phi[k];
      if (k == 0 && use_sfc_flux) {
        // ImplicitDiffForStateLU adds +Fact * scalar_zflux(0,0,klo) to row klo
        r[0] += dt * double(HFX_SFC);
      }
      if (k > 0) {
        const double g = dt * kv / (zc(k) - zc(k-1));
        b[k] += g;
        a[k] -= g;
        if (with_cg) {
          r[k] += dt * kv * 0.5 * (gam(k) + gam(k-1));
        }
      }
      if (k < NZ-1) {
        const double g = dt * kv / (zc(k+1) - zc(k));
        b[k] += g;
        c[k] -= g;
        if (with_cg) {
          r[k] -= dt * kv * 0.5 * (gam(k) + gam(k+1));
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
