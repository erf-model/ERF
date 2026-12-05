#include <AMReX_BCRec.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include <ERF_DataStruct.H>
#include <ERF_Diffusion.H>
#include <ERF_IndexDefines.H>

#include <gtest/gtest.h>

#include <cmath>
#include <vector>

using namespace amrex;

// ComputeDiffusivityYSU populates EddyDiff::HGAMT_v (HGAMT / h) and EddyDiff::HGAMQ_v (HGAMQ / h)
// alongside EddyDiff::HGAMU_v and EddyDiff::HGAMV_v whenever erf.enable_ysu_countergradient is
// enabled.  Previously, ERF_ImplicitPre.H, ERF_ImplicitPost.H, and ERF_TI_slow_rhs_post.H gated
// the scalar countergradient flag only on (enable_mrf_countergradient && pbl_type == PBLType::MRF),
// silently omitting the YSU nonlocal heat and moisture countergradient fluxes from the implicit
// vertical scalar solves and coarse/fine reflux registers.  TurbChoice::uses_scalar_countergradient
// now enables them for both MRF and YSU.

namespace {

Real
tol_for_scale (const Real scale)
{
  return scale * (sizeof(Real) == 8 ? Real(1.e-12) : Real(2.e-5));
}

std::vector<double>
thomas (std::vector<double> a, std::vector<double> b, std::vector<double> c, std::vector<double> r)
{
  const int n = static_cast<int>(b.size());
  for (int k = 1; k < n; ++k) {
    const double m = a[k] / b[k-1];
    b[k] -= m * c[k-1];
    r[k] -= m * r[k-1];
  }
  std::vector<double> x(n);
  x[n-1] = r[n-1] / b[n-1];
  for (int k = n-2; k >= 0; --k) { x[k] = (r[k] - c[k] * x[k+1]) / b[k]; }
  return x;
}

constexpr int NZ = 8;
constexpr Real DZ   = Real(0.25);
constexpr Real RHO  = Real(1.2);
constexpr Real KH   = Real(0.65);
constexpr Real KQ   = Real(0.55);
constexpr Real DT   = Real(0.3);
constexpr Real MFX  = Real(1.2);
constexpr Real MFY  = Real(1.1);

double gamma_theta_cell (int k) { return 0.24 - 0.015 * double(k); }
double gamma_q_cell     (int k) { return 0.012 - 0.0008 * double(k); }

double phi_ghost (int comp, int k)
{
  if (comp == RhoTheta_comp) {
    return (k < 0) ? 301.2 : 299.4;
  }
  return (k < 0) ? 0.014 : 0.006;
}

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

struct ScalarColumn
{
  Box cells{IntVect(0), IntVect(0, 0, NZ-1)};
  Box domain{IntVect(0), IntVect(0, 0, NZ-1)};
  int klo, khi;
  Box col;
  std::vector<Real> znd;
  FArrayBox cons, z_nd, detJ, mf_mx, mf_my, mu_turb, zflux;
  std::vector<BCRec> bcs;
  GpuArray<Real, AMREX_SPACEDIM*2> bc_neumann{Real(0.0), Real(0.0), Real(0.0),
                                              Real(0.0), Real(0.0), Real(0.0)};
  SolverChoice solver;
  GpuArray<Real, AMREX_SPACEDIM> dxInv{Real(1.0), Real(1.0), Real(1.0)/DZ};

  ScalarColumn (const std::vector<Real>& z_nodes, int k_lo, int k_hi)
    : klo(k_lo), khi(k_hi), col(IntVect(0, 0, k_lo), IntVect(0, 0, k_hi)), znd(z_nodes)
  {
    const Box g = grow(cells, 2);
    cons.resize(g, RhoQ1_comp + 1);
    z_nd.resize(grow(convert(cells, IntVect(1)), 2), 1);
    detJ.resize(g, 1);
    mf_mx.resize(g, 1);
    mf_my.resize(g, 1);
    mu_turb.resize(g, EddyDiff::NumDiffs);
    zflux.resize(surroundingNodes(col, 2), 1);

    cons.setVal<RunOn::Device>(Real(0.0));
    cons.setVal<RunOn::Device>(RHO, cons.box(), Rho_comp, 1);
    mf_mx.setVal<RunOn::Device>(MFX);
    mf_my.setVal<RunOn::Device>(MFY);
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
      const double v = (k < klo) ? double(RHO) * phi_ghost(comp, -1)
                     : (k > khi) ? double(RHO) * phi_ghost(comp, NZ)
                     : double(RHO) * phi[k];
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
    for (int k = klo; k <= khi; ++k) { phi[k] = double(ha(0,0,k)) / double(RHO); }
    return phi;
  }

  double integral (const std::vector<double>& phi) const
  {
    double s = 0.0;
    for (int k = klo; k <= khi; ++k) { s += dz(k) * double(RHO) * phi[k]; }
    return s;
  }

  void solve_and_reflux (int comp, int form)
  {
    const bool use_cg = solver.turbChoice[0].uses_scalar_countergradient() &&
                        (comp == RhoTheta_comp || comp == RhoQ1_comp);
    zflux.setVal<RunOn::Device>(Real(0.0));
    if (form == 0) {
      ImplicitDiffForStateLU_N(col, domain, 0, comp, double(DT), bc_neumann,
                               cons.array(), dxInv, Array4<const Real>{},
                               mu_turb.const_array(), solver, bcs.data(),
                               false, Real(1.0), use_cg);
      ImplicitVerticalFluxForReflux_N(col, domain, 0, comp, Real(1.0),
                                      cons.const_array(), dxInv, mu_turb.const_array(),
                                      solver, mf_mx.const_array(), mf_my.const_array(),
                                      use_cg, zflux.array());
    } else if (form == 1) {
      std::vector<Real> dzh(NZ);
      for (int k = 0; k < NZ; ++k) { dzh[k] = znd[k+1] - znd[k]; }
      Gpu::DeviceVector<Real> dzd(NZ);
      Gpu::copy(Gpu::hostToDevice, dzh.begin(), dzh.end(), dzd.begin());
      ImplicitDiffForStateLU_S(col, domain, 0, comp, double(DT), bc_neumann,
                               cons.array(), dzd, Array4<const Real>{},
                               mu_turb.const_array(), solver, bcs.data(),
                               false, Real(1.0), use_cg);
      ImplicitVerticalFluxForReflux_S(col, domain, 0, comp, Real(1.0),
                                      cons.const_array(), dzd, mu_turb.const_array(),
                                      solver, mf_mx.const_array(), mf_my.const_array(),
                                      use_cg, zflux.array());
    } else {
      ImplicitDiffForStateLU_T(col, domain, 0, comp, double(DT), bc_neumann,
                               cons.array(), z_nd.const_array(), detJ.const_array(),
                               dxInv, Array4<const Real>{}, mu_turb.const_array(),
                               solver, bcs.data(), false, Real(1.0), use_cg,
                               mf_mx.const_array(), mf_my.const_array(), false);
      ImplicitVerticalFluxForReflux_T(col, domain, 0, comp, Real(1.0),
                                      cons.const_array(), z_nd.const_array(), dxInv,
                                      mu_turb.const_array(), solver,
                                      mf_mx.const_array(), mf_my.const_array(),
                                      false, use_cg, zflux.array());
    }
    Gpu::streamSynchronize();
  }

  std::vector<double> reflux_faces () const
  {
    FArrayBox h(zflux.box(), 1, The_Pinned_Arena());
    Gpu::copy(Gpu::deviceToHost, zflux.dataPtr(0), zflux.dataPtr(0) + zflux.size(), h.dataPtr(0));
    Gpu::streamSynchronize();
    const auto ha = h.const_array();
    std::vector<double> f(NZ + 1, 0.0);
    for (int k = klo; k <= khi + 1; ++k) { f[k] = double(ha(0,0,k)); }
    return f;
  }

  std::vector<double> reference (int comp, const std::vector<double>& phi, bool with_cg) const
  {
    const double kv  = (comp == RhoTheta_comp) ? double(KH) : double(KQ);
    const double dt  = double(DT);
    const double rho = double(RHO);
    auto gam = [comp] (int k) {
      return (comp == RhoTheta_comp) ? gamma_theta_cell(k) : gamma_q_cell(k);
    };
    const int n = khi - klo + 1;
    std::vector<double> a(n, 0.0), b(n), c(n, 0.0), r(n);
    for (int k = klo; k <= khi; ++k) {
      const int m = k - klo;
      b[m] = rho * dz(k);
      r[m] = rho * dz(k) * phi[k];
      if (k > 0) {
        const double g = dt * kv / (zc(k) - zc(k-1));
        b[m] += g;
        if (k > klo) { a[m] -= g; } else { r[m] += g * phi_ghost(comp, -1); }
        if (with_cg) {
          r[m] += dt * kv * 0.5 * (gam(k) + gam(k-1));
        }
      }
      if (k < NZ-1) {
        const double g = dt * kv / (zc(k+1) - zc(k));
        b[m] += g;
        if (k < khi) { c[m] -= g; } else { r[m] += g * phi_ghost(comp, NZ); }
        if (with_cg) {
          r[m] -= dt * kv * 0.5 * (gam(k) + gam(k+1));
        }
      }
    }
    const auto x = thomas(a, b, c, r);
    std::vector<double> ref(NZ, 0.0);
    for (int k = klo; k <= khi; ++k) { ref[k] = x[k-klo]; }
    return ref;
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

TEST(ImplicitScalarCountergradient, SelectorMatchesPBLTypeAndSwitch)
{
  TurbChoice tc;
  // Default YSU enables countergradient
  tc.pbl_type = PBLType::YSU;
  EXPECT_TRUE(tc.uses_scalar_countergradient());
  tc.enable_ysu_countergradient = false;
  EXPECT_FALSE(tc.uses_scalar_countergradient());

  // Default MRF disables countergradient until explicitly enabled
  tc.pbl_type = PBLType::MRF;
  tc.enable_ysu_countergradient = true;
  EXPECT_FALSE(tc.uses_scalar_countergradient());
  tc.enable_mrf_countergradient = true;
  EXPECT_TRUE(tc.uses_scalar_countergradient());

  // Non-MRF/YSU closures never enable scalar countergradient
  tc.pbl_type = PBLType::MYNN25;
  EXPECT_FALSE(tc.uses_scalar_countergradient());
  tc.pbl_type = PBLType::None;
  EXPECT_FALSE(tc.uses_scalar_countergradient());
}

TEST(ImplicitScalarCountergradient, YSUDomainColumnConservesAndMatchesReference)
{
  const int comps[2] = {RhoTheta_comp, RhoQ1_comp};
  for (int comp : comps) {
    const auto phi0  = (comp == RhoTheta_comp) ? initial_theta() : initial_qv();
    const Real scale = (comp == RhoTheta_comp) ? Real(350.0) : Real(0.02);
    for (int form = 0; form < 3; ++form) {
      ScalarColumn c((form == 0) ? uniform_levels() : stretched_levels(), 0, NZ-1);
      c.set_scalar(comp, phi0);
      c.solve_and_reflux(comp, form);
      const auto phin   = c.scalar(comp);
      const auto ref_cg = c.reference(comp, phi0, true);
      const auto ref_no = c.reference(comp, phi0, false);

      EXPECT_NEAR(c.integral(phin), c.integral(phi0), double(tol_for_scale(scale)))
        << "comp " << comp << " form " << form_name(form);

      for (int k = 0; k < NZ; ++k) {
        EXPECT_NEAR(phin[k], ref_cg[k], double(tol_for_scale(scale)))
          << "comp " << comp << " form " << form_name(form) << " k " << k;
      }
      // Positive gamma moves scalar upward out of the bottom cell relative to pure downgradient
      EXPECT_LT(phin[0], ref_no[0]) << "comp " << comp << " form " << form_name(form);
      EXPECT_GT(phin[NZ-1], ref_no[NZ-1]) << "comp " << comp << " form " << form_name(form);
    }
  }
}

TEST(ImplicitScalarCountergradient, YSUCoarseFineColumnAndRefluxMatchReference)
{
  const int comps[2] = {RhoTheta_comp, RhoQ1_comp};
  for (int comp : comps) {
    const auto phi0  = (comp == RhoTheta_comp) ? initial_theta() : initial_qv();
    const Real scale = (comp == RhoTheta_comp) ? Real(350.0) : Real(0.02);
    for (int form = 0; form < 3; ++form) {
      ScalarColumn c((form == 0) ? uniform_levels() : stretched_levels(), 1, NZ-2);
      c.set_scalar(comp, phi0);
      c.solve_and_reflux(comp, form);
      const auto phin = c.scalar(comp);
      const auto ref  = c.reference(comp, phi0, true);
      const auto flx  = c.reflux_faces();

      for (int k = c.klo; k <= c.khi; ++k) {
        EXPECT_NEAR(phin[k], ref[k], double(tol_for_scale(scale)))
          << "comp " << comp << " form " << form_name(form) << " k " << k;

        // Every cell update must equal -DT * m_x * m_y * (zflux_{k+1/2} - zflux_{k-1/2})
        const double lhs = c.dz(k) * double(RHO) * (phin[k] - phi0[k]);
        const double rhs = -double(DT) * double(MFX) * double(MFY) * (flx[k+1] - flx[k]);
        EXPECT_NEAR(lhs, rhs, double(tol_for_scale(scale)))
          << "reflux mismatch comp " << comp << " form " << form_name(form) << " k " << k;
      }
    }
  }
}
