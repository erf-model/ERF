#include <AMReX_BCRec.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_IArrayBox.H>
#include <AMReX_Gpu.H>

#include <ERF_DataStruct.H>
#include <ERF_Diffusion.H>
#include <ERF_IndexDefines.H>

#include "ERF_GTestTridiagReference.H"

#include <gtest/gtest.h>

#include <cmath>
#include <vector>

using namespace amrex;

// AddMomCountergradientSrc applies the full YSU momentum countergradient flux rho K gamma in
// flux-difference form before the implicit vertical momentum solve: row k takes
// -(F_{k+1/2} - F_{k-1/2}) with F = rho K gamma on each open interior face (dom_klo < k <= dom_khi,
// closing immersed wall faces where wall_face13/23 == 0).  Row khi-1 removes F_{khi-1/2} from the
// cell below the top row, and row khi puts the same flux back through its lower face for the
// column to conserve momentum; coarse/fine sub-columns carry F through both interior end faces
// (erf-model/ERF#4822, #5586).

namespace {

Real
tol_for_scale (const Real scale)
{
  return scale * (sizeof(Real) == 8 ? Real(1.e-12) : Real(2.e-5));
}

using erf_gtest_diffusion::thomas;

constexpr int NZ = 8;
constexpr Real DZ  = Real(0.25);   // nominal (computational) spacing
constexpr Real RHO = Real(1.2);
constexpr Real KM  = Real(0.7);    // constant vertical eddy viscosity: rhoAlpha = KM on every face
constexpr Real DT  = Real(0.3);

// A countergradient gradient that is nonzero in every cell, ghosts included, so that every
// face of the column, the top one included, carries countergradient flux
double gamma_cell (int k) { return 0.3 - 0.02 * double(k); }

double u_ghost (int k) { return (k < 0) ? 0.9 : -0.6; }

// Set the column extent of every cell to the whole domain, 0 to NZ-1
void
fill_col_kext (IArrayBox& col_kext)
{
  auto ck = col_kext.array();
  ParallelFor(col_kext.box(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
    amrex::ignore_unused(i, j, k);
    ck(i,j,k,0) = 0;
    ck(i,j,k,1) = NZ-1;
  });
}

// Flat terrain with the given levels, extended linearly into the ghost nodes; the cell
// Jacobian is the cell height over the nominal spacing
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
  // zv is freed on return
  Gpu::streamSynchronize();
}

// Two cell columns in x (the u face between them is solved), one in y, NZ cells in z.  The
// solve runs over the face rows klo..khi of the column; with klo > 0 or khi < NZ-1 those rows
// end at an interior (coarse/fine) face and the solve closes the system with the known face
// momentum outside the range.
struct Column
{
  Box cells{IntVect(0), IntVect(1, 0, NZ-1)};
  Box domain{IntVect(0), IntVect(1, 0, NZ-1)};
  int klo, khi;
  Box col;
  std::vector<Real> znd;                     // z of the NZ+1 nodes, 0 at the bottom
  FArrayBox cons, rho_u, zero_tau, z_nd, detJ, mf, mu_turb;
  IArrayBox col_kext;
  std::vector<BCRec> bcs;
  SolverChoice solver;
  GpuArray<Real, AMREX_SPACEDIM> dxInv{Real(1.0), Real(1.0), Real(1.0)/DZ};

  Column (const std::vector<Real>& z_nodes, int k_lo, int k_hi)
    : klo(k_lo), khi(k_hi), col(IntVect(1, 0, k_lo), IntVect(1, 0, k_hi)), znd(z_nodes)
  {
    const Box g = grow(cells, 2);
    cons.resize(g, 2);
    rho_u.resize(grow(surroundingNodes(cells, 0), 2), 1);
    zero_tau.resize(grow(convert(cells, IntVect(1,0,1)), 2), 1);
    z_nd.resize(grow(convert(cells, IntVect(1)), 2), 1);
    detJ.resize(g, 1);
    mf.resize(grow(surroundingNodes(cells, 0), 2), 1);
    mu_turb.resize(g, EddyDiff::NumDiffs);
    col_kext.resize(g, 2);

    cons.setVal<RunOn::Device>(RHO, cons.box(), Rho_comp, 1);
    cons.setVal<RunOn::Device>(RHO * Real(300.0), cons.box(), RhoTheta_comp, 1);
    zero_tau.setVal<RunOn::Device>(Real(0.0));
    mf.setVal<RunOn::Device>(Real(1.0));
    fill_col_kext(col_kext);
    fill_terrain(znd, z_nd, detJ);

    // Constant eddy viscosity and the countergradient gradient of gamma_cell in every cell
    mu_turb.setVal<RunOn::Device>(Real(0.0));
    mu_turb.setVal<RunOn::Device>(KM, mu_turb.box(), EddyDiff::Mom_v, 1);
    {
      FArrayBox h(mu_turb.box(), 1, The_Pinned_Arena());
      auto ha = h.array();
      for (int k = h.box().smallEnd(2); k <= h.box().bigEnd(2); ++k) {
        for (int j = h.box().smallEnd(1); j <= h.box().bigEnd(1); ++j) {
          for (int i = h.box().smallEnd(0); i <= h.box().bigEnd(0); ++i) {
            ha(i,j,k) = Real(gamma_cell(k));
          }
        }
      }
      Gpu::copy(Gpu::hostToDevice, h.dataPtr(0), h.dataPtr(0) + h.size(),
                mu_turb.dataPtr(EddyDiff::HGAMU_v));
      Gpu::streamSynchronize();
    }

    // Zero-flux (foextrap) z boundaries: the domain faces carry no stress
    bcs.resize(BCVars::NumTypes);
    for (auto& bc : bcs) {
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        bc.setLo(d, (d < 2) ? ERFBCType::int_dir : ERFBCType::foextrap);
        bc.setHi(d, (d < 2) ? ERFBCType::int_dir : ERFBCType::foextrap);
      }
    }
    solver.diffChoice.molec_diff_type = MolecDiffType::None;
    solver.diffChoice.dynamic_viscosity = Real(0.0);
    solver.turbChoice.resize(1);
    solver.turbChoice[0].use_kturb = true;
    solver.turbChoice[0].pbl_type = PBLType::YSU;
    solver.turbChoice[0].enable_ysu_countergradient = true;
  }

  double zc (int k) const { return 0.5 * (double(znd[k]) + double(znd[k+1])); }
  double dz (int k) const { return double(znd[k+1]) - double(znd[k]); }

  // rho_u = RHO * u_k in the column and RHO * u_ghost outside the solved rows
  void set_state (const std::vector<double>& u)
  {
    FArrayBox h(rho_u.box(), 1, The_Pinned_Arena());
    auto ha = h.array();
    for (int k = rho_u.box().smallEnd(2); k <= rho_u.box().bigEnd(2); ++k) {
      const double v = (k < klo) ? RHO * u_ghost(-1)
                     : (k > khi) ? RHO * u_ghost(NZ)
                     : RHO * u[k];
      for (int i = rho_u.box().smallEnd(0); i <= rho_u.box().bigEnd(0); ++i) {
        for (int j = rho_u.box().smallEnd(1); j <= rho_u.box().bigEnd(1); ++j) {
          ha(i,j,k) = Real(v);
        }
      }
    }
    Gpu::copy(Gpu::hostToDevice, h.dataPtr(0), h.dataPtr(0) + h.size(), rho_u.dataPtr(0));
    Gpu::streamSynchronize();
  }

  std::vector<double> velocity () const
  {
    FArrayBox h(rho_u.box(), 1, The_Pinned_Arena());
    Gpu::copy(Gpu::deviceToHost, rho_u.dataPtr(0), rho_u.dataPtr(0) + rho_u.size(), h.dataPtr(0));
    Gpu::streamSynchronize();
    const auto ha = h.const_array();
    std::vector<double> u(NZ, 0.0);
    for (int k = klo; k <= khi; ++k) { u[k] = double(ha(1,0,k)) / double(RHO); }
    return u;
  }

  // Column momentum sum_k h_k rho u_k over the solved rows
  double momentum (const std::vector<double>& u) const
  {
    double m = 0.0;
    for (int k = klo; k <= khi; ++k) { m += dz(k) * double(RHO) * u[k]; }
    return m;
  }

  void apply_explicit_cg (const Gpu::DeviceVector<Real>& dzd, bool l_stretched, bool l_variable)
  {
    FArrayBox ru_rhs(rho_u.box(), 1), rv_rhs(Box(IntVect(0), IntVect(0)), 1);
    ru_rhs.setVal<RunOn::Device>(Real(0.0));
    rv_rhs.setVal<RunOn::Device>(Real(0.0));
    const Box empty_bxy(IntVect(1, 1, 1), IntVect(0, 0, 0));
    AddMomCountergradientSrc(
      col, empty_bxy, domain, 0,
      ru_rhs.array(), rv_rhs.array(),
      cons.const_array(), mu_turb.const_array(), detJ.const_array(),
      dzd, dxInv, solver, l_stretched, l_variable);
    const auto rua = rho_u.array();
    const auto rur = ru_rhs.const_array();
    const Real dt_r = DT;
    ParallelFor(col, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
      rua(i,j,k) += dt_r * rur(i,j,k);
    });
  }

  void solve_N ()
  {
    Gpu::DeviceVector<Real> empty_dz;
    apply_explicit_cg(empty_dz, false, false);
    ImplicitDiffForMomLU_N<0>(col, domain, 0, double(DT), col_kext.const_array(),
                              cons.const_array(), rho_u.array(),
                              zero_tau.const_array(), zero_tau.const_array(), dxInv,
                              mu_turb.const_array(), solver, bcs.data(), false, Real(1.0));
    Gpu::streamSynchronize();
  }

  void solve_S ()
  {
    std::vector<Real> dzh(NZ);
    for (int k = 0; k < NZ; ++k) { dzh[k] = znd[k+1] - znd[k]; }
    Gpu::DeviceVector<Real> dzd(NZ);
    Gpu::copy(Gpu::hostToDevice, dzh.begin(), dzh.end(), dzd.begin());
    apply_explicit_cg(dzd, true, false);
    ImplicitDiffForMomLU_S<0>(col, domain, 0, double(DT), col_kext.const_array(),
                              cons.const_array(), rho_u.array(),
                              zero_tau.const_array(), zero_tau.const_array(), dzd,
                              mu_turb.const_array(), solver, bcs.data(), false, Real(1.0));
    Gpu::streamSynchronize();
  }

  void solve_T ()
  {
    Gpu::DeviceVector<Real> empty_dz;
    apply_explicit_cg(empty_dz, false, true);
    ImplicitDiffForMomLU_T<0>(col, domain, 0, double(DT), col_kext.const_array(),
                              cons.const_array(), rho_u.array(),
                              zero_tau.const_array(), zero_tau.const_array(),
                              z_nd.const_array(), detJ.const_array(), dxInv,
                              mu_turb.const_array(), solver, bcs.data(), false, Real(1.0),
                              mf.const_array(), mf.const_array(), false);
    Gpu::streamSynchronize();
  }

  // The tridiagonal system the solve should build, written out independently:
  //   h_k rho u_k - DT (D_{k+1/2} - D_{k-1/2}) = h_k rho u*_k - DT (F_{k+1/2} - F_{k-1/2})
  // with the diffusive flux D = KM du/dz centered between cell centers and the countergradient
  // flux F = KM gamma, gamma averaged to the face.  A domain face carries neither; an interior
  // (coarse/fine) face at the end of the solved range carries both, with the known ghost value.
  std::vector<double> reference (const std::vector<double>& u) const
  {
    const double km = double(KM), dt = double(DT), rho = double(RHO);
    const int n = khi - klo + 1;
    std::vector<double> a(n, 0.0), b(n), c(n, 0.0), r(n);
    for (int k = klo; k <= khi; ++k) {
      const int m = k - klo;
      b[m] = rho * dz(k);
      r[m] = rho * dz(k) * u[k];
      if (k > 0) {
        const double g = dt * km / (zc(k) - zc(k-1));
        b[m] += g;
        if (k > klo) { a[m] -= g; } else { r[m] += g * u_ghost(-1); }
        r[m] += dt * km * 0.5 * (gamma_cell(k) + gamma_cell(k-1));
      }
      if (k < NZ-1) {
        const double g = dt * km / (zc(k+1) - zc(k));
        b[m] += g;
        if (k < khi) { c[m] -= g; } else { r[m] += g * u_ghost(NZ); }
        r[m] -= dt * km * 0.5 * (gamma_cell(k) + gamma_cell(k+1));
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
initial_velocity ()
{
  std::vector<double> u(NZ);
  for (int k = 0; k < NZ; ++k) { u[k] = 0.2 + 0.1 * double(k) - 0.03 * double(k*k); }
  return u;
}

void
run_solve (Column& c, int form)
{
  if (form == 0) { c.solve_N(); } else if (form == 1) { c.solve_S(); } else { c.solve_T(); }
}

const char* form_name (int form) { return (form == 0) ? "N" : ((form == 1) ? "S" : "T"); }

} // namespace

// Motivation: with zero stress on both domain faces, one implicit step must leave the column
// momentum unchanged, because the countergradient flux only moves momentum between cells.
// Without the lower-face term in the top row the column lost DT KM gamma_{khi-1/2} (0.036
// here) per step on every mesh.
TEST(ImplicitMomCountergradient, DomainColumnConservesMomentum)
{
  const auto u = initial_velocity();
  for (int form = 0; form < 3; ++form) {
    Column c((form == 0) ? uniform_levels() : stretched_levels(), 0, NZ-1);
    c.set_state(u);
    run_solve(c, form);
    const auto un = c.velocity();
    EXPECT_NEAR(c.momentum(un), c.momentum(u), double(tol_for_scale(Real(2.0)))) << form_name(form);
  }
}

// Motivation: on every mesh the solve must build the tridiagonal system with the countergradient
// flux on every interior face and none on the domain faces, written out here independently.
TEST(ImplicitMomCountergradient, DomainColumnMatchesTheReference)
{
  const auto u = initial_velocity();
  for (int form = 0; form < 3; ++form) {
    Column c((form == 0) ? uniform_levels() : stretched_levels(), 0, NZ-1);
    c.set_state(u);
    run_solve(c, form);
    const auto un  = c.velocity();
    const auto ref = c.reference(u);
    for (int k = 0; k < NZ; ++k) {
      EXPECT_NEAR(un[k], ref[k], double(tol_for_scale(Real(2.0)))) << form_name(form) << " k " << k;
    }
  }
}

// Motivation: a column that ends at a coarse/fine boundary at either end closes the system
// with the known momentum outside it, and the countergradient flux passes through both of its
// end faces, as it does on every interior face.  Both the bottom row (lower face) and the top
// row (both faces) left it out.
TEST(ImplicitMomCountergradient, CoarseFineColumnMatchesTheReference)
{
  const auto u = initial_velocity();
  for (int form = 0; form < 3; ++form) {
    Column c((form == 0) ? uniform_levels() : stretched_levels(), 1, NZ-2);
    c.set_state(u);
    run_solve(c, form);
    const auto un  = c.velocity();
    const auto ref = c.reference(u);
    for (int k = c.klo; k <= c.khi; ++k) {
      EXPECT_NEAR(un[k], ref[k], double(tol_for_scale(Real(2.0)))) << form_name(form) << " k " << k;
    }
  }
}

namespace {

double gamma_v_cell (int k) { return -0.18 + 0.015 * double(k); }

// Semi-implicit reference for horizontal momentum (u or v) over rows klo..khi with explicit
// fraction (1 - implicit_fac) and implicit fraction implicit_fac, molecular + turbulent viscosity
// kv, and optional countergradient profile gam(k).
std::vector<double>
semi_implicit_mom_reference (const Column& col, const std::vector<double>& vel,
                             double kv, double dt, double implicit_fac,
                             bool with_cg, bool is_v)
{
  const double rho = double(RHO);
  const double exp_fac = 1.0 - implicit_fac;
  const int n = col.khi - col.klo + 1;
  auto gam = [is_v] (int k) { return is_v ? gamma_v_cell(k) : gamma_cell(k); };
  std::vector<double> a(n, 0.0), b(n), c(n, 0.0), r(n);
  for (int k = col.klo; k <= col.khi; ++k) {
    const int m = k - col.klo;
    b[m] = rho * col.dz(k);
    r[m] = rho * col.dz(k) * vel[k];
    if (k > 0) {
      const double g_tot = dt * kv / (col.zc(k) - col.zc(k-1));
      const double g_imp = implicit_fac * g_tot;
      const double g_exp = exp_fac * g_tot;
      const double v_lo  = (k > col.klo) ? vel[k-1] : u_ghost(-1);
      b[m] += g_imp;
      if (k > col.klo) { a[m] -= g_imp; } else { r[m] += g_imp * v_lo; }
      r[m] += g_exp * (v_lo - vel[k]);
      if (with_cg) {
        r[m] += (exp_fac + implicit_fac) * dt * kv * 0.5 * (gam(k) + gam(k-1));
      }
    }
    if (k < NZ-1) {
      const double g_tot = dt * kv / (col.zc(k+1) - col.zc(k));
      const double g_imp = implicit_fac * g_tot;
      const double g_exp = exp_fac * g_tot;
      const double v_hi  = (k < col.khi) ? vel[k+1] : u_ghost(NZ);
      b[m] += g_imp;
      if (k < col.khi) { c[m] -= g_imp; } else { r[m] += g_imp * v_hi; }
      r[m] += g_exp * (v_hi - vel[k]);
      if (with_cg) {
        r[m] -= (exp_fac + implicit_fac) * dt * kv * 0.5 * (gam(k) + gam(k+1));
      }
    }
  }
  const auto x = thomas(a, b, c, r);
  std::vector<double> ref(NZ, 0.0);
  for (int k = col.klo; k <= col.khi; ++k) { ref[k] = x[k - col.klo]; }
  return ref;
}

// Run a full DiffusionSrcForMom + AddMomCountergradientSrc + ImplicitDiffForMomLU step on both
// x-momentum (col u at (1,0,k)) and y-momentum (col v at (0,1,k)) over rows klo..khi.
void
run_mom_split_step (int form, int klo, int khi, Real implicit_fac, Real dt_step,
                    bool use_consA, PBLType pbl_type,
                    std::vector<double>& u_out, std::vector<double>& v_out,
                    double& max_abs_rw_rhs)
{
  // Build a 2x2xNZ domain so both an interior u-face (1,0,k) and an interior v-face (0,1,k) exist
  const Box cells(IntVect(0), IntVect(1, 1, NZ-1));
  const Box domain = cells;
  const Box g = grow(cells, 2);
  const std::vector<Real> znd = (form == 0) ? uniform_levels() : stretched_levels();

  FArrayBox cons(g, 2);
  cons.setVal<RunOn::Device>(RHO, cons.box(), Rho_comp, 1);
  cons.setVal<RunOn::Device>(RHO * Real(300.0), cons.box(), RhoTheta_comp, 1);

  FArrayBox z_nd(grow(convert(cells, IntVect(1)), 2), 1);
  FArrayBox detJ(g, 1);
  fill_terrain(znd, z_nd, detJ);

  IArrayBox col_kext(g, 2);
  fill_col_kext(col_kext);

  FArrayBox mu_turb(g, EddyDiff::NumDiffs);
  mu_turb.setVal<RunOn::Device>(Real(0.0));
  mu_turb.setVal<RunOn::Device>(KM, mu_turb.box(), EddyDiff::Mom_v, 1);
  {
    FArrayBox hu(g, 1, The_Pinned_Arena());
    FArrayBox hv(g, 1, The_Pinned_Arena());
    auto hua = hu.array();
    auto hva = hv.array();
    for (int k = g.smallEnd(2); k <= g.bigEnd(2); ++k) {
      for (int j = g.smallEnd(1); j <= g.bigEnd(1); ++j) {
        for (int i = g.smallEnd(0); i <= g.bigEnd(0); ++i) {
          hua(i,j,k) = Real(gamma_cell(k));
          hva(i,j,k) = Real(gamma_v_cell(k));
        }
      }
    }
    Gpu::copy(Gpu::hostToDevice, hu.dataPtr(0), hu.dataPtr(0) + hu.size(),
              mu_turb.dataPtr(EddyDiff::HGAMU_v));
    Gpu::copy(Gpu::hostToDevice, hv.dataPtr(0), hv.dataPtr(0) + hv.size(),
              mu_turb.dataPtr(EddyDiff::HGAMV_v));
  }

  SolverChoice solver;
  solver.diffChoice.molec_diff_type = use_consA ? MolecDiffType::ConstantAlpha : MolecDiffType::None;
  solver.diffChoice.dynamic_viscosity = use_consA ? Real(0.06) : Real(0.0);
  solver.diffChoice.rho0_trans = Real(1.5);
  solver.turbChoice.resize(1);
  solver.turbChoice[0].use_kturb = true;
  solver.turbChoice[0].pbl_type = pbl_type;
  solver.turbChoice[0].enable_ysu_countergradient = true;
  solver.turbChoice[0].enable_mrf_countergradient = true;

  std::vector<BCRec> bcs(BCVars::NumTypes);
  for (auto& bc : bcs) {
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      bc.setLo(d, (d < 2) ? ERFBCType::int_dir : ERFBCType::foextrap);
      bc.setHi(d, (d < 2) ? ERFBCType::int_dir : ERFBCType::foextrap);
    }
  }

  const auto u_init = initial_velocity();
  std::vector<double> v_init(NZ);
  for (int k = 0; k < NZ; ++k) { v_init[k] = -0.3 + 0.08 * double(k) - 0.015 * double(k*k); }

  FArrayBox rho_u(grow(surroundingNodes(cells, 0), 2), 1);
  FArrayBox rho_v(grow(surroundingNodes(cells, 1), 2), 1);
  {
    FArrayBox hu(rho_u.box(), 1, The_Pinned_Arena());
    FArrayBox hv(rho_v.box(), 1, The_Pinned_Arena());
    auto hua = hu.array();
    auto hva = hv.array();
    for (int k = rho_u.box().smallEnd(2); k <= rho_u.box().bigEnd(2); ++k) {
      const double vu = (k < klo) ? u_ghost(-1) : ((k > khi) ? u_ghost(NZ) : u_init[k]);
      for (int j = rho_u.box().smallEnd(1); j <= rho_u.box().bigEnd(1); ++j) {
        for (int i = rho_u.box().smallEnd(0); i <= rho_u.box().bigEnd(0); ++i) {
          hua(i,j,k) = Real(double(RHO) * vu);
        }
      }
    }
    for (int k = rho_v.box().smallEnd(2); k <= rho_v.box().bigEnd(2); ++k) {
      const double vv = (k < klo) ? u_ghost(-1) : ((k > khi) ? u_ghost(NZ) : v_init[k]);
      for (int j = rho_v.box().smallEnd(1); j <= rho_v.box().bigEnd(1); ++j) {
        for (int i = rho_v.box().smallEnd(0); i <= rho_v.box().bigEnd(0); ++i) {
          hva(i,j,k) = Real(double(RHO) * vv);
        }
      }
    }
    Gpu::copy(Gpu::hostToDevice, hu.dataPtr(0), hu.dataPtr(0) + hu.size(), rho_u.dataPtr(0));
    Gpu::copy(Gpu::hostToDevice, hv.dataPtr(0), hv.dataPtr(0) + hv.size(), rho_v.dataPtr(0));
  }

  // Exact unscaled vertical shear stresses tau13 = tau13_corr = -kv * du/dz, tau23 = -kv * dv/dz
  const double mu_mol = use_consA ? double(RHO) * (0.06 / 1.5) : 0.0;
  const double kv = mu_mol + double(KM);
  auto zc = [&] (int k) { return 0.5 * (double(znd[k]) + double(znd[k+1])); };

  FArrayBox tau13(grow(convert(cells, IntVect(1,0,1)), 2), 1);
  FArrayBox tau23(grow(convert(cells, IntVect(0,1,1)), 2), 1);
  tau13.setVal<RunOn::Device>(Real(0.0));
  tau23.setVal<RunOn::Device>(Real(0.0));
  {
    FArrayBox ht13(tau13.box(), 1, The_Pinned_Arena());
    FArrayBox ht23(tau23.box(), 1, The_Pinned_Arena());
    ht13.setVal<RunOn::Host>(Real(0.0));
    ht23.setVal<RunOn::Host>(Real(0.0));
    auto t13a = ht13.array();
    auto t23a = ht23.array();
    for (int k = 1; k < NZ; ++k) {
      const double u_hi = (k > khi) ? u_ghost(NZ) : ((k < klo) ? u_ghost(-1) : u_init[k]);
      const double u_lo = (k-1 < klo) ? u_ghost(-1) : ((k-1 > khi) ? u_ghost(NZ) : u_init[k-1]);
      const double v_hi = (k > khi) ? u_ghost(NZ) : ((k < klo) ? u_ghost(-1) : v_init[k]);
      const double v_lo = (k-1 < klo) ? u_ghost(-1) : ((k-1 > khi) ? u_ghost(NZ) : v_init[k-1]);
      const Real s13 = Real(-kv * (u_hi - u_lo) / (zc(k) - zc(k-1)));
      const Real s23 = Real(-kv * (v_hi - v_lo) / (zc(k) - zc(k-1)));
      for (int j = tau13.box().smallEnd(1); j <= tau13.box().bigEnd(1); ++j) {
        for (int i = tau13.box().smallEnd(0); i <= tau13.box().bigEnd(0); ++i) {
          t13a(i,j,k) = s13;
        }
      }
      for (int j = tau23.box().smallEnd(1); j <= tau23.box().bigEnd(1); ++j) {
        for (int i = tau23.box().smallEnd(0); i <= tau23.box().bigEnd(0); ++i) {
          t23a(i,j,k) = s23;
        }
      }
    }
    Gpu::copy(Gpu::hostToDevice, ht13.dataPtr(0), ht13.dataPtr(0) + ht13.size(), tau13.dataPtr(0));
    Gpu::copy(Gpu::hostToDevice, ht23.dataPtr(0), ht23.dataPtr(0) + ht23.size(), tau23.dataPtr(0));
  }

  FArrayBox zero_fab(grow(convert(cells, IntVect(1,1,1)), 3), 1);
  zero_fab.setVal<RunOn::Device>(Real(0.0));
  FArrayBox mf(grow(convert(cells, IntVect(1,1,0)), 2), 1);
  mf.setVal<RunOn::Device>(Real(1.0));

  const Box bxx(IntVect(1, 0, klo), IntVect(1, 0, khi));
  const Box bxy(IntVect(0, 1, klo), IntVect(0, 1, khi));
  const Box bxz(IntVect(0, 0, 1),   IntVect(1, 1, NZ-1));

  FArrayBox ru_rhs(rho_u.box(), 1), rv_rhs(rho_v.box(), 1), rw_rhs(grow(surroundingNodes(cells, 2), 1), 1);
  ru_rhs.setVal<RunOn::Device>(Real(0.0));
  rv_rhs.setVal<RunOn::Device>(Real(0.0));
  rw_rhs.setVal<RunOn::Device>(Real(0.0));

  std::vector<Real> dzh(NZ);
  for (int k = 0; k < NZ; ++k) { dzh[k] = znd[k+1] - znd[k]; }
  Gpu::DeviceVector<Real> dzd(NZ);
  Gpu::copy(Gpu::hostToDevice, dzh.begin(), dzh.end(), dzd.begin());
  const GpuArray<Real, AMREX_SPACEDIM> dxInv{Real(1.0), Real(1.0), Real(1.0)/DZ};

  const bool l_stretched = (form == 1);
  const bool l_variable  = (form == 2);

  DiffusionSrcForMom(
    bxx, bxy, bxz,
    ru_rhs.array(), rv_rhs.array(), rw_rhs.array(),
    zero_fab.const_array(), zero_fab.const_array(), zero_fab.const_array(),
    zero_fab.const_array(), zero_fab.const_array(),
    tau13.const_array(), zero_fab.const_array(),
    tau23.const_array(), zero_fab.const_array(),
    detJ.const_array(), dzd, dxInv,
    mf.const_array(), mf.const_array(), mf.const_array(),
    mf.const_array(), mf.const_array(), mf.const_array(),
    l_stretched, l_variable);

  AddMomCountergradientSrc(
    bxx, bxy, domain, 0,
    ru_rhs.array(), rv_rhs.array(),
    cons.const_array(), mu_turb.const_array(), detJ.const_array(),
    dzd, dxInv, solver, l_stretched, l_variable);

  {
    const auto rua = rho_u.array();
    const auto rva = rho_v.array();
    const auto rur = ru_rhs.const_array();
    const auto rvr = rv_rhs.const_array();
    ParallelFor(bxx, bxy,
      [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { rua(i,j,k) += dt_step * rur(i,j,k); },
      [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { rva(i,j,k) += dt_step * rvr(i,j,k); });
  }

  if (implicit_fac > Real(0.0)) {
    if (form == 0) {
      ImplicitDiffForMomLU_N<0>(bxx, domain, 0, double(dt_step), col_kext.const_array(),
                                cons.const_array(), rho_u.array(),
                                tau13.const_array(), tau13.const_array(), dxInv,
                                mu_turb.const_array(), solver, bcs.data(), false, implicit_fac);
      ImplicitDiffForMomLU_N<1>(bxy, domain, 0, double(dt_step), col_kext.const_array(),
                                cons.const_array(), rho_v.array(),
                                tau23.const_array(), tau23.const_array(), dxInv,
                                mu_turb.const_array(), solver, bcs.data(), false, implicit_fac);
    } else if (form == 1) {
      ImplicitDiffForMomLU_S<0>(bxx, domain, 0, double(dt_step), col_kext.const_array(),
                                cons.const_array(), rho_u.array(),
                                tau13.const_array(), tau13.const_array(), dzd,
                                mu_turb.const_array(), solver, bcs.data(), false, implicit_fac);
      ImplicitDiffForMomLU_S<1>(bxy, domain, 0, double(dt_step), col_kext.const_array(),
                                cons.const_array(), rho_v.array(),
                                tau23.const_array(), tau23.const_array(), dzd,
                                mu_turb.const_array(), solver, bcs.data(), false, implicit_fac);
    } else {
      ImplicitDiffForMomLU_T<0>(bxx, domain, 0, double(dt_step), col_kext.const_array(),
                                cons.const_array(), rho_u.array(),
                                tau13.const_array(), tau13.const_array(),
                                z_nd.const_array(), detJ.const_array(), dxInv,
                                mu_turb.const_array(), solver, bcs.data(), false, implicit_fac,
                                mf.const_array(), mf.const_array(), false);
      ImplicitDiffForMomLU_T<1>(bxy, domain, 0, double(dt_step), col_kext.const_array(),
                                cons.const_array(), rho_v.array(),
                                tau23.const_array(), tau23.const_array(),
                                z_nd.const_array(), detJ.const_array(), dxInv,
                                mu_turb.const_array(), solver, bcs.data(), false, implicit_fac,
                                mf.const_array(), mf.const_array(), false);
    }
  }
  Gpu::streamSynchronize();

  FArrayBox hu(rho_u.box(), 1, The_Pinned_Arena());
  FArrayBox hv(rho_v.box(), 1, The_Pinned_Arena());
  FArrayBox hw(rw_rhs.box(), 1, The_Pinned_Arena());
  Gpu::copy(Gpu::deviceToHost, rho_u.dataPtr(0), rho_u.dataPtr(0) + rho_u.size(), hu.dataPtr(0));
  Gpu::copy(Gpu::deviceToHost, rho_v.dataPtr(0), rho_v.dataPtr(0) + rho_v.size(), hv.dataPtr(0));
  Gpu::copy(Gpu::deviceToHost, rw_rhs.dataPtr(0), rw_rhs.dataPtr(0) + rw_rhs.size(), hw.dataPtr(0));
  Gpu::streamSynchronize();

  u_out.assign(NZ, 0.0);
  v_out.assign(NZ, 0.0);
  const auto hua = hu.const_array();
  const auto hva = hv.const_array();
  const auto hwa = hw.const_array();
  for (int k = klo; k <= khi; ++k) {
    u_out[k] = double(hua(1,0,k)) / double(RHO);
    v_out[k] = double(hva(0,1,k)) / double(RHO);
  }
  max_abs_rw_rhs = 0.0;
  for (int k = bxz.smallEnd(2); k <= bxz.bigEnd(2); ++k) {
    for (int j = bxz.smallEnd(1); j <= bxz.bigEnd(1); ++j) {
      for (int i = bxz.smallEnd(0); i <= bxz.bigEnd(0); ++i) {
        max_abs_rw_rhs = std::max(max_abs_rw_rhs, std::abs(double(hwa(i,j,k))));
      }
    }
  }
}

} // namespace

// Motivation: AddMomCountergradientSrc must supply the (1 - vert_implicit_fac) share of both
// HGAMU_v and HGAMV_v across N, S, and T meshes on full columns and coarse/fine sub-columns,
// conserve column momentum, leave rho_w_rhs untouched on ConstantDz, and remain inactive for MRF
// (erf-model/ERF#5586).
TEST(ImplicitMomCountergradient, ExplicitAndSemiImplicitSplitMatchReferenceForUAndV)
{
  const auto u_init = initial_velocity();
  std::vector<double> v_init(NZ);
  for (int k = 0; k < NZ; ++k) { v_init[k] = -0.3 + 0.08 * double(k) - 0.015 * double(k*k); }
  const Real dt_s = Real(0.02);

  for (auto [klo, khi] : {std::pair<int,int>{0, NZ-1}, std::pair<int,int>{1, NZ-2}}) {
    for (Real fac : {Real(0.0), Real(0.35), Real(0.5), Real(1.0)}) {
      for (bool use_consA : {false, true}) {
        const double kv = (use_consA ? double(RHO) * (0.06 / 1.5) : 0.0) + double(KM);
        for (int form = 0; form < 3; ++form) {
          Column col_geom((form == 0) ? uniform_levels() : stretched_levels(), klo, khi);

          // YSU: includes HGAMU_v and HGAMV_v
          std::vector<double> un, vn;
          double max_rw = 0.0;
          run_mom_split_step(form, klo, khi, fac, dt_s, use_consA, PBLType::YSU, un, vn, max_rw);
          const auto ref_u = semi_implicit_mom_reference(col_geom, u_init, kv, double(dt_s), double(fac), true, false);
          const auto ref_v = semi_implicit_mom_reference(col_geom, v_init, kv, double(dt_s), double(fac), true, true);

          EXPECT_NEAR(max_rw, 0.0, double(tol_for_scale(Real(1.0))))
            << "rho_w_rhs polluted on form " << form_name(form) << " fac " << fac;

          if (klo == 0 && khi == NZ-1) {
            EXPECT_NEAR(col_geom.momentum(un), col_geom.momentum(u_init), double(tol_for_scale(Real(2.0))))
              << "u conservation form " << form_name(form) << " fac " << fac;
            EXPECT_NEAR(col_geom.momentum(vn), col_geom.momentum(v_init), double(tol_for_scale(Real(2.0))))
              << "v conservation form " << form_name(form) << " fac " << fac;
          }

          for (int k = klo; k <= khi; ++k) {
            EXPECT_NEAR(un[k], ref_u[k], double(tol_for_scale(Real(2.0))))
              << "YSU u form " << form_name(form) << " fac " << fac << " consA " << use_consA << " k " << k;
            EXPECT_NEAR(vn[k], ref_v[k], double(tol_for_scale(Real(2.0))))
              << "YSU v form " << form_name(form) << " fac " << fac << " consA " << use_consA << " k " << k;
          }

          // MRF: momentum countergradient stays off even when HGAMU_v/HGAMV_v are populated
          if (!use_consA && klo == 0 && khi == NZ-1) {
            std::vector<double> un_mrf, vn_mrf;
            double max_rw_mrf = 0.0;
            run_mom_split_step(form, klo, khi, fac, dt_s, false, PBLType::MRF, un_mrf, vn_mrf, max_rw_mrf);
            const auto ref_u_no = semi_implicit_mom_reference(col_geom, u_init, kv, double(dt_s), double(fac), false, false);
            const auto ref_v_no = semi_implicit_mom_reference(col_geom, v_init, kv, double(dt_s), double(fac), false, true);
            for (int k = klo; k <= khi; ++k) {
              EXPECT_NEAR(un_mrf[k], ref_u_no[k], double(tol_for_scale(Real(2.0))))
                << "MRF u form " << form_name(form) << " fac " << fac << " k " << k;
              EXPECT_NEAR(vn_mrf[k], ref_v_no[k], double(tol_for_scale(Real(2.0))))
                << "MRF v form " << form_name(form) << " fac " << fac << " k " << k;
            }
          }
        }
      }
    }
  }
}

// Motivation: closed immersed wall faces (wall_face13 == 0, wall_face23 == 0) must carry zero
// YSU momentum countergradient flux so solid and fluid cells do not exchange momentum across the
// wall face, while the partial-cell derivative spacing factor g = dz / dz_eff on kwall + 1 must
// not scale the non-derivative countergradient flux there.
TEST(ImplicitMomCountergradient, ImmersedWallFaceClosesMomentumCountergradientForUAndV)
{
  constexpr int kwall = 3;
  const Real g_above = Real(1.65);

  const Box cells(IntVect(0), IntVect(1, 1, NZ-1));
  const Box domain = cells;
  const Box g = grow(cells, 2);
  const GpuArray<Real, AMREX_SPACEDIM> dxInv{Real(1.0), Real(1.0), Real(1.0)/DZ};
  Gpu::DeviceVector<Real> empty_dz;

  FArrayBox cons(g, 2);
  cons.setVal<RunOn::Device>(RHO, cons.box(), Rho_comp, 1);
  cons.setVal<RunOn::Device>(RHO * Real(300.0), cons.box(), RhoTheta_comp, 1);

  FArrayBox detJ(g, 1);
  detJ.setVal<RunOn::Device>(Real(1.0));

  FArrayBox mu_turb(g, EddyDiff::NumDiffs);
  mu_turb.setVal<RunOn::Device>(Real(0.0));
  mu_turb.setVal<RunOn::Device>(KM, mu_turb.box(), EddyDiff::Mom_v, 1);
  {
    FArrayBox hu(g, 1, The_Pinned_Arena()), hv(g, 1, The_Pinned_Arena());
    auto hua = hu.array(), hva = hv.array();
    for (int k = g.smallEnd(2); k <= g.bigEnd(2); ++k) {
      for (int j = g.smallEnd(1); j <= g.bigEnd(1); ++j) {
        for (int i = g.smallEnd(0); i <= g.bigEnd(0); ++i) {
          hua(i,j,k) = Real(gamma_cell(k));
          hva(i,j,k) = Real(gamma_v_cell(k));
        }
      }
    }
    Gpu::copy(Gpu::hostToDevice, hu.dataPtr(0), hu.dataPtr(0) + hu.size(),
              mu_turb.dataPtr(EddyDiff::HGAMU_v));
    Gpu::copy(Gpu::hostToDevice, hv.dataPtr(0), hv.dataPtr(0) + hv.size(),
              mu_turb.dataPtr(EddyDiff::HGAMV_v));
  }

  FArrayBox wf13(grow(convert(cells, IntVect(1,0,1)), 1), 1);
  FArrayBox wf23(grow(convert(cells, IntVect(0,1,1)), 1), 1);
  {
    FArrayBox h13(wf13.box(), 1, The_Pinned_Arena()), h23(wf23.box(), 1, The_Pinned_Arena());
    h13.setVal<RunOn::Host>(Real(1.0));
    h23.setVal<RunOn::Host>(Real(1.0));
    auto a13 = h13.array(), a23 = h23.array();
    for (int j = wf13.box().smallEnd(1); j <= wf13.box().bigEnd(1); ++j) {
      for (int i = wf13.box().smallEnd(0); i <= wf13.box().bigEnd(0); ++i) {
        a13(i, j, kwall)     = Real(0.0);
        a13(i, j, kwall + 1) = g_above;
      }
    }
    for (int j = wf23.box().smallEnd(1); j <= wf23.box().bigEnd(1); ++j) {
      for (int i = wf23.box().smallEnd(0); i <= wf23.box().bigEnd(0); ++i) {
        a23(i, j, kwall)     = Real(0.0);
        a23(i, j, kwall + 1) = g_above;
      }
    }
    Gpu::copy(Gpu::hostToDevice, h13.dataPtr(0), h13.dataPtr(0) + h13.size(), wf13.dataPtr(0));
    Gpu::copy(Gpu::hostToDevice, h23.dataPtr(0), h23.dataPtr(0) + h23.size(), wf23.dataPtr(0));
  }

  SolverChoice solver;
  solver.diffChoice.molec_diff_type = MolecDiffType::None;
  solver.diffChoice.dynamic_viscosity = Real(0.0);
  solver.turbChoice.resize(1);
  solver.turbChoice[0].use_kturb = true;
  solver.turbChoice[0].pbl_type = PBLType::YSU;
  solver.turbChoice[0].enable_ysu_countergradient = true;

  const Box bxx(IntVect(1, 0, 0), IntVect(1, 0, NZ-1));
  const Box bxy(IntVect(0, 1, 0), IntVect(0, 1, NZ-1));
  FArrayBox ru_rhs(bxx, 1), rv_rhs(bxy, 1);
  ru_rhs.setVal<RunOn::Device>(Real(0.0));
  rv_rhs.setVal<RunOn::Device>(Real(0.0));

  AddMomCountergradientSrc(
    bxx, bxy, domain, 0,
    ru_rhs.array(), rv_rhs.array(),
    cons.const_array(), mu_turb.const_array(), detJ.const_array(),
    empty_dz, dxInv, solver, false, false,
    wf13.const_array(), wf23.const_array());
  Gpu::streamSynchronize();

  FArrayBox hru(bxx, 1, The_Pinned_Arena()), hrv(bxy, 1, The_Pinned_Arena());
  Gpu::copy(Gpu::deviceToHost, ru_rhs.dataPtr(0), ru_rhs.dataPtr(0) + ru_rhs.size(), hru.dataPtr(0));
  Gpu::copy(Gpu::deviceToHost, rv_rhs.dataPtr(0), rv_rhs.dataPtr(0) + rv_rhs.size(), hrv.dataPtr(0));
  Gpu::streamSynchronize();

  const auto rua = hru.const_array();
  const auto rva = hrv.const_array();

  // Check exact tendency in every row k (including kwall - 1 and kwall, and unscaled kwall + 1)
  double sum_u_solid = 0.0, sum_u_fluid = 0.0;
  double sum_v_solid = 0.0, sum_v_fluid = 0.0;
  for (int k = 0; k < NZ; ++k) {
    const double flx_u_lo = (k > 0 && k != kwall)
                          ? double(KM) * 0.5 * (gamma_cell(k) + gamma_cell(k - 1)) : 0.0;
    const double flx_u_hi = (k < NZ - 1 && k + 1 != kwall)
                          ? double(KM) * 0.5 * (gamma_cell(k) + gamma_cell(k + 1)) : 0.0;
    const double exp_ru = -(flx_u_hi - flx_u_lo) / double(DZ);

    const double flx_v_lo = (k > 0 && k != kwall)
                          ? double(KM) * 0.5 * (gamma_v_cell(k) + gamma_v_cell(k - 1)) : 0.0;
    const double flx_v_hi = (k < NZ - 1 && k + 1 != kwall)
                          ? double(KM) * 0.5 * (gamma_v_cell(k) + gamma_v_cell(k + 1)) : 0.0;
    const double exp_rv = -(flx_v_hi - flx_v_lo) / double(DZ);

    EXPECT_NEAR(double(rua(1, 0, k)), exp_ru, double(tol_for_scale(Real(2.0)))) << "ru_rhs k " << k;
    EXPECT_NEAR(double(rva(0, 1, k)), exp_rv, double(tol_for_scale(Real(2.0)))) << "rv_rhs k " << k;

    if (k < kwall) {
      sum_u_solid += double(DZ) * double(rua(1, 0, k));
      sum_v_solid += double(DZ) * double(rva(0, 1, k));
    } else {
      sum_u_fluid += double(DZ) * double(rua(1, 0, k));
      sum_v_fluid += double(DZ) * double(rva(0, 1, k));
    }
  }
  EXPECT_NEAR(sum_u_solid, 0.0, double(tol_for_scale(Real(2.0))));
  EXPECT_NEAR(sum_u_fluid, 0.0, double(tol_for_scale(Real(2.0))));
  EXPECT_NEAR(sum_v_solid, 0.0, double(tol_for_scale(Real(2.0))));
  EXPECT_NEAR(sum_v_fluid, 0.0, double(tol_for_scale(Real(2.0))));
}
