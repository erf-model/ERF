#include <cmath>
#include <string>

#include <AMReX_ParmParse.H>

#include <ERF_DataStruct.H>
#include <ERF_PBLScaleAwareBlending.H>

#include <gtest/gtest.h>

using namespace amrex;

namespace {

Real
tol_rel (Real scale = Real(1.0))
{
  return scale * (sizeof(Real) == 8 ? Real(1.e-12) : Real(2.e-5));
}

} // namespace

TEST(PBLScaleAwareBlending, ShinHongCoherentStructureFactor)
{
  // Calm convective limit (w* -> 0) returns 1.0 without dividing by zero
  EXPECT_EQ(shinhong_c_cs(Real(0.3), Real(0.0)), Real(1.0));
  EXPECT_EQ(shinhong_c_cs(Real(0.0), Real(0.0)), Real(1.0));

  // Pure cellular convection (u*/w* << 0.25) -> C_cs approaches 1.0
  EXPECT_NEAR(shinhong_c_cs(Real(0.05), Real(2.0)), Real(1.0), 1.0e-4);

  // Shear-convective roll regime (u*/w* = 0.5) -> 0.5 * (tanh(8) + 3) ~ 2.0
  const Real c_roll = shinhong_c_cs(Real(0.5), Real(1.0));
  EXPECT_GT(c_roll, Real(1.999));
  EXPECT_LE(c_roll, Real(2.0));

  // Strong shear streak regime (u*/w* >= 1.0) -> C_cs approaches 1.0
  EXPECT_NEAR(shinhong_c_cs(Real(1.2), Real(1.0)), Real(1.0), 1.0e-4);
}

TEST(PBLScaleAwareBlending, ShinHongNonlocalPartitionLimitsAndMonotonicity)
{
  const Real h = Real(1000.0);
  const Real c = Real(1.0);

  // LES limit (dx << h): nonlocal subgrid transport vanishes
  EXPECT_EQ(shinhong_p_nl(Real(0.0), h, c), Real(0.0));
  EXPECT_LT(shinhong_p_nl(Real(50.0), h, c), Real(0.05));

  // Mesoscale limit (dx >> h): full nonlocal subgrid transport
  EXPECT_GT(shinhong_p_nl(Real(25000.0), h, c), Real(0.99));
  EXPECT_LE(shinhong_p_nl(Real(100000.0), h, c), Real(1.0));

  // Strictly non-decreasing across the gray zone and bounded in [0, 1]
  const Real dxs[] = {Real(50.0), Real(200.0), Real(500.0), Real(1000.0), Real(2000.0), Real(5000.0)};
  Real prev = shinhong_p_nl(dxs[0], h, c);
  for (int i = 1; i < 6; ++i) {
    const Real cur = shinhong_p_nl(dxs[i], h, c);
    EXPECT_GE(cur, Real(0.0));
    EXPECT_LE(cur, Real(1.0));
    EXPECT_GE(cur, prev);
    prev = cur;
  }

  // Wider roll structures (C_cs = 2) shift gray-zone attenuation to coarser dx
  const Real pnl_cell = shinhong_p_nl(Real(1000.0), h, Real(1.0));
  const Real pnl_roll = shinhong_p_nl(Real(1000.0), h, Real(2.0));
  EXPECT_LT(pnl_roll, pnl_cell);
}

TEST(PBLScaleAwareBlending, ShinHongLocalPartitionAndSurfaceLayerGuard)
{
  const Real h = Real(1000.0);

  // LES and mesoscale limits in the mixed layer (z = 0.5 * h)
  EXPECT_EQ(shinhong_p_local(Real(0.0), h, Real(500.0)), Real(0.0));
  EXPECT_GT(shinhong_p_local(Real(25000.0), h, Real(500.0)), Real(0.99));

  // Surface-layer guard (z < 0.2 * h uses h_eff = max(5*z, 1)): near the ground
  // at dx = 500 m, z = 10 m gives dx / (5*z) = 10 >> dx / h = 0.5, preserving
  // near-surface subgrid eddy diffusivity relative to mid-PBL
  const Real pl_sfc = shinhong_p_local(Real(500.0), h, Real(10.0));
  const Real pl_mid = shinhong_p_local(Real(500.0), h, Real(500.0));
  EXPECT_GT(pl_sfc, Real(0.95));
  EXPECT_GT(pl_sfc, pl_mid);
}

TEST(PBLScaleAwareBlending, BoutleBlendGateAndFormulas)
{
  // L_blend <= 0 is an exact no-op
  const Real K0 = Real(42.5);
  EXPECT_EQ(pbl_blend_factor(Real(500.0), Real(0.0)), Real(1.0));
  EXPECT_EQ(pbl_kh_blend_and_cap(K0, Real(500.0), Real(0.0), Real(0.17), Real(0.1), Real(-1.0), false), K0);

  // At dx = L_blend / 2, f_blend = 0.25 / 1.25 = 0.2
  EXPECT_NEAR(pbl_blend_factor(Real(375.0), Real(750.0)), Real(0.2), double(tol_rel()));

  // Power-law cap limits K_blend when K_blend exceeds c_max * dx^(4/3)
  const Real dx   = Real(100.0);
  const Real cmax = Real(0.1);
  const Real cap  = cmax * std::pow(dx, Real(4.0) / Real(3.0));
  const Real K_hi = Real(1.0e5);
  EXPECT_NEAR(pbl_kh_blend_and_cap(K_hi, dx, Real(50.0), Real(0.17), cmax, Real(-1.0), true),
              cap, double(tol_rel(cap)));
}

TEST(PBLScaleAwareBlending, YSUParmParseDefaultsAndOverrides)
{
  std::string zlo_type = "surface_layer";
  ParmParse("zlo").queryAdd("type", zlo_type);

  {
    const std::string prefix = "ysu_grayzone_gtest_defaults";
    ParmParse pp(prefix);
    pp.add("pbl_type", std::string("YSU"));
    TurbChoice tc;
    tc.init_params(0, 0, prefix);
    EXPECT_EQ(tc.pbl_type, PBLType::YSU);
    EXPECT_FALSE(tc.enable_ysu_shinhong);
    EXPECT_TRUE(tc.enable_ysu_shinhong_entrainment);
    EXPECT_EQ(tc.pbl_blend_length, Real(0.0));
  }

  {
    const std::string prefix = "ysu_grayzone_gtest_overrides";
    ParmParse pp(prefix);
    pp.add("pbl_type", std::string("YSU"));
    pp.add("enable_ysu_shinhong", true);
    pp.add("enable_ysu_shinhong_entrainment", false);
    pp.add("pbl_blend_length", Real(750.0));
    pp.add("pbl_blend_cs", Real(0.20));
    pp.add("pbl_blend_c_max", Real(0.15));
    pp.add("pbl_blend_use_smag", false);
    TurbChoice tc;
    tc.init_params(0, 0, prefix);
    EXPECT_TRUE(tc.enable_ysu_shinhong);
    EXPECT_FALSE(tc.enable_ysu_shinhong_entrainment);
    EXPECT_NEAR(tc.pbl_blend_length, Real(750.0), double(tol_rel(Real(750.0))));
    EXPECT_NEAR(tc.pbl_blend_cs, Real(0.20), double(tol_rel()));
    EXPECT_NEAR(tc.pbl_blend_c_max, Real(0.15), double(tol_rel()));
    EXPECT_FALSE(tc.pbl_blend_use_smag);
  }
}
