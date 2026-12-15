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

TEST(PBLScaleAwareBlending, PhysDxHelper)
{
  EXPECT_NEAR(pbl_phys_dx(Real(1000.0), Real(1.0), Real(1.0)), Real(1000.0), double(tol_rel(Real(1000.0))));
  EXPECT_NEAR(pbl_phys_dx(Real(1000.0), Real(2.0), Real(2.0)), Real(500.0),  double(tol_rel(Real(500.0))));
}

TEST(PBLScaleAwareBlending, ShinHongCoherentStructureFactor)
{
  // Calm convective limit (w* -> 0) returns 1.0 without dividing by zero
  EXPECT_EQ(shinhong_c_cs(Real(0.3), Real(0.0)), Real(1.0));
  EXPECT_EQ(shinhong_c_cs(Real(0.0), Real(0.0)), Real(1.0));

  // Pure cellular convection (u*/w* << 0.25) -> C_cs approaches 1.0
  EXPECT_NEAR(shinhong_c_cs(Real(0.05), Real(2.0)), Real(1.0), 1.0e-5);

  // Exact transition midpoints of WRF csfac = 0.5 * (tanh(-80*|u*/w* - 0.5| + 14) + 3):
  // |u*/w* - 0.5| = 14/80 = 0.175 -> tanh(0) = 0 -> C_cs = 1.5
  EXPECT_NEAR(shinhong_c_cs(Real(0.325), Real(1.0)), Real(1.5), double(tol_rel(Real(1.5))));
  EXPECT_NEAR(shinhong_c_cs(Real(0.675), Real(1.0)), Real(1.5), double(tol_rel(Real(1.5))));

  // Shear-convective roll regime (u*/w* = 0.5) -> 0.5 * (tanh(14) + 3) ~ 2.0
  const Real c_roll_ref = Real(0.5) * (std::tanh(Real(14.0)) + Real(3.0));
  EXPECT_NEAR(shinhong_c_cs(Real(0.5), Real(1.0)), c_roll_ref, double(tol_rel(Real(2.0))));

  // Strong shear streak regime (u*/w* >= 1.0) -> C_cs approaches 1.0
  EXPECT_NEAR(shinhong_c_cs(Real(1.2), Real(1.0)), Real(1.0), 1.0e-5);
}

TEST(PBLScaleAwareBlending, ShinHongNonlocalHeatValuesLimitsAndMonotonicity)
{
  const Real h = Real(1000.0);

  // LES limit (d << h) and mesoscale limit (d >> h)
  EXPECT_EQ(shinhong_p_thnl(Real(0.0), h), Real(0.0));
  EXPECT_LT(shinhong_p_thnl(Real(50.0), h), Real(0.05));
  EXPECT_GT(shinhong_p_thnl(Real(25000.0), h), Real(0.99));
  EXPECT_LE(shinhong_p_thnl(Real(100000.0), h), Real(1.0));

  // Closed-form / tabulated Shin & Hong (2015) Eq. 6 (WRF pthnl) values:
  // At d/h = 1.0: 0.243 * (0.826 / 1.641) + 0.757 = 0.8793022547...
  const Real ref_1p0 = Real(0.243) * (Real(0.826) / Real(1.641)) + Real(0.757);
  EXPECT_NEAR(shinhong_p_thnl(Real(1000.0), h), ref_1p0, double(tol_rel()));

  // At d/h = 0.5: 0.243 * ((0.25 + 0.936*0.5^0.875 - 1.110) / (0.25 + 0.312*0.5^0.875 + 0.329)) + 0.757
  const Real p05_875 = std::pow(Real(0.5), Real(0.875));
  const Real ref_0p5 = Real(0.243) * ((Real(0.25) + Real(0.936) * p05_875 - Real(1.110))
                                    / (Real(0.25) + Real(0.312) * p05_875 + Real(0.329))) + Real(0.757);
  EXPECT_NEAR(shinhong_p_thnl(Real(500.0), h), ref_0p5, double(tol_rel()));
  EXPECT_NEAR(shinhong_p_thnl(Real(500.0), h), Real(0.643582), 1.0e-5);

  // Strictly non-decreasing across the gray zone and bounded in [0, 1]
  const Real dxs[] = {Real(50.0), Real(200.0), Real(500.0), Real(1000.0), Real(2000.0), Real(5000.0)};
  Real prev = shinhong_p_thnl(dxs[0], h);
  for (int i = 1; i < 6; ++i) {
    const Real cur = shinhong_p_thnl(dxs[i], h);
    EXPECT_GE(cur, Real(0.0));
    EXPECT_LE(cur, Real(1.0));
    EXPECT_GE(cur, prev);
    prev = cur;
  }

  // Wider roll structures (cslen = 2 * h) shift gray-zone attenuation to coarser dx
  const Real pnl_cell = shinhong_p_thnl(Real(1000.0), h);
  const Real pnl_roll = shinhong_p_thnl(Real(1000.0), Real(2.0) * h);
  EXPECT_LT(pnl_roll, pnl_cell);
}

TEST(PBLScaleAwareBlending, ShinHongLocalHeatMoistureAndMomentumPartitions)
{
  const Real h = Real(1000.0);

  // Closed-form WRF v4.5 module_bl_shinhong.F (lines 2297-2399) pthl, pq, pu values at d/h = 1.0 and 0.5:
  //   pu(d,h)   = (x^2 + 0.070 x^(2/3)) / (x^2 + 0.142 x^(2/3) + 0.071)
  //   pq(d,h)   = 0.5 * (x^2 - 0.098) / (x^2 + 0.106) + 0.5
  //   pthl(d,h) = 0.280 * (x^2 + 0.870 x^0.5 - 0.913) / (x^2 + 0.153 x^0.5 + 0.278) + 0.720
  const Real ref_thl_1p0 = Real(0.280) * (Real(0.957) / Real(1.431)) + Real(0.720);
  const Real ref_q_1p0   = Real(0.5)   * (Real(0.902) / Real(1.106)) + Real(0.5);
  const Real ref_u_1p0   = Real(1.070) / Real(1.213);
  EXPECT_NEAR(shinhong_p_thl(Real(1000.0), h), ref_thl_1p0, double(tol_rel()));
  EXPECT_NEAR(shinhong_p_q(Real(1000.0), h),   ref_q_1p0,   double(tol_rel()));
  EXPECT_NEAR(shinhong_p_u(Real(1000.0), h),   ref_u_1p0,   double(tol_rel()));

  const Real p05_05      = std::sqrt(Real(0.5));
  const Real p05_23      = std::pow(Real(0.5), Real(2.0) / Real(3.0));
  const Real ref_thl_0p5 = Real(0.280) * ((Real(0.25) + Real(0.870) * p05_05 - Real(0.913))
                                        / (Real(0.25) + Real(0.153) * p05_05 + Real(0.278))) + Real(0.720);
  const Real ref_q_0p5   = Real(0.5) * (Real(0.152) / Real(0.356)) + Real(0.5);
  const Real ref_u_0p5   = (Real(0.25) + Real(0.070) * p05_23)
                         / (Real(0.25) + Real(0.142) * p05_23 + Real(0.071));
  EXPECT_NEAR(shinhong_p_thl(Real(500.0), h), ref_thl_0p5, double(tol_rel()));
  EXPECT_NEAR(shinhong_p_q(Real(500.0), h),   ref_q_0p5,   double(tol_rel()));
  EXPECT_NEAR(shinhong_p_u(Real(500.0), h),   ref_u_0p5,   double(tol_rel()));
  EXPECT_EQ(shinhong_p_u(Real(0.0), h), Real(0.0));

  // Surface-layer guard (z < 0.2 * h amplifies dx by 0.2 * h / z): near the ground
  // at dx = 500 m, z = 10 m gives dx_loc = 10000 m >> 500 m in mid-PBL
  const Real dx_sfc = shinhong_local_dx(Real(500.0), h, Real(10.0));
  const Real dx_mid = shinhong_local_dx(Real(500.0), h, Real(500.0));
  EXPECT_NEAR(dx_sfc, Real(10000.0), double(tol_rel(Real(10000.0))));
  EXPECT_NEAR(dx_mid, Real(500.0),   double(tol_rel(Real(500.0))));
  EXPECT_GT(shinhong_p_thl(dx_sfc, h), Real(0.99));
  EXPECT_GT(shinhong_p_thl(dx_sfc, h), shinhong_p_thl(dx_mid, h));

  // Nonlocal partition stays <= local partition across the gray zone (for C_cs >= 1),
  // confirming nonlocal large eddies resolve before local eddies
  for (Real dx : {Real(20.0), Real(50.0), Real(100.0), Real(250.0), Real(500.0), Real(1000.0)}) {
    const Real dloc = shinhong_local_dx(dx, h, Real(500.0));
    EXPECT_LE(shinhong_p_thnl(dx, h), shinhong_p_thl(dloc, h));
    EXPECT_LE(shinhong_p_q(dx, h),    shinhong_p_q(dloc, h));
    EXPECT_LE(shinhong_p_u(dx, h),    shinhong_p_u(dloc, h));
  }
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
  EXPECT_NEAR(pbl_kh_blend_and_cap(K_hi, dx, Real(50.0), Real(0.0), cmax, Real(-1.0), false),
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
    EXPECT_NEAR(tc.pbl_blend_c_max, Real(0.1), double(tol_rel()));
  }

  {
    const std::string prefix = "ysu_grayzone_gtest_shinhong";
    ParmParse pp(prefix);
    pp.add("pbl_type", std::string("YSU"));
    pp.add("enable_ysu_shinhong", true);
    pp.add("enable_ysu_shinhong_entrainment", false);
    TurbChoice tc;
    tc.init_params(0, 0, prefix);
    EXPECT_TRUE(tc.enable_ysu_shinhong);
    EXPECT_FALSE(tc.enable_ysu_shinhong_entrainment);
    EXPECT_EQ(tc.pbl_blend_length, Real(0.0));
  }

  {
    const std::string prefix = "ysu_grayzone_gtest_boutle";
    ParmParse pp(prefix);
    pp.add("pbl_type", std::string("YSU"));
    pp.add("pbl_blend_length", Real(750.0));
    pp.add("pbl_blend_c_max", Real(0.15));
    TurbChoice tc;
    tc.init_params(0, 0, prefix);
    EXPECT_FALSE(tc.enable_ysu_shinhong);
    EXPECT_NEAR(tc.pbl_blend_length, Real(750.0), double(tol_rel(Real(750.0))));
    EXPECT_NEAR(tc.pbl_blend_c_max, Real(0.15), double(tol_rel()));
  }
}
