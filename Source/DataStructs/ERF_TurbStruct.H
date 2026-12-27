#ifndef ERF_TURB_STRUCT_H_
#define ERF_TURB_STRUCT_H_

#include <string>

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <ERF_IndexDefines.H>
#include <ERF_MYNNStruct.H>


/**
 * @brief Large-eddy simulation closure type.
 */
AMREX_ENUM(LESType, None, Smagorinsky, Smagorinsky2D, Deardorff);

/**
 * @brief Reynolds-averaged turbulence closure type.
 */
AMREX_ENUM(RANSType, None, kEqn);

// Vertical shear in the strain invariant of the k-eqn RANS closure (erf.rans_shear_stencil):
// central (average of the face strains) or log_law (exact for a logarithmic profile)
AMREX_ENUM(RANSShearStencil,
    central, log_law
);

/**
 * @brief Planetary boundary-layer closure type.
 *
 * YSUNew, SHOC and EAMXX_SHOC are input names only: TurbChoice::init_params maps YSUNew to
 * YSU and SHOC to NATIVE_SHOC, and stops for EAMXX_SHOC, which is no longer available, so no
 * other code sees them.
 */
AMREX_ENUM(PBLType, None, MYJ, MYNN25, MYNNEDMF, YSU, YSUNew, MRF, SHOC, EAMXX_SHOC, NATIVE_SHOC);

/**
 * @brief Thermodynamic variable used for stability stratification.
 */
AMREX_ENUM(StratType, theta, thetav, thetal);

/**
 * @brief Query a scalar or per-level input value.
 * @tparam T Value type accepted by ParmParse::query.
 * @param pp ParmParse object to query.
 * @param query_string Input key to query.
 * @param query_var Destination value for the requested level.
 * @param lev AMR level index.
 * @param maxlev Maximum AMR level configured for the run.
 * @return ParmParse query result, or zero if the key is absent.
 */
template <typename T>
int
query_one_or_per_level (
  const amrex::ParmParse& pp,
  const char* query_string,
  T& query_var,
  const int lev,
  const int maxlev)
{
  int count = pp.countval(query_string);
  if (count == 0) {
    return 0; // nothing to do
  } else if (count == 1) {
    // In this case, we assume the same value is used at every level
    return pp.query(query_string, query_var);
  } else if (count >= maxlev + 1) {
    // In this case, there may be more values than levels so we
    // will just read the number of values we need and ignore the
    // extra levels
    return pp.query(query_string, query_var, lev);
  } else {
    // In this case, there is more than one value AND there
    // are more levels than values; as an example, if max_level = 2
    // but count = 2 so we have three levels but only two values --
    // it is not clear how to interpret this so we abort
    amrex::Error(
      "For parmparse variable " + pp.prefixedName(query_string) +
      ": if specified, specify once total or at least once for each level");
    return 0; // avoid compiler warning
  }
}

/**
 * @brief Query a scalar or per-level enum input value using case-insensitive matching.
 * @tparam T Enum type accepted by ParmParse::query_enum_case_insensitive.
 * @param pp ParmParse object to query.
 * @param query_string Input key to query.
 * @param query_var Destination enum value for the requested level.
 * @param lev AMR level index.
 * @param maxlev Maximum AMR level configured for the run.
 * @return ParmParse query result, or zero if the key is absent.
 */
template <typename T>
int
query_one_or_per_level_enum_case_insensitive (
  const amrex::ParmParse& pp,
  const char* query_string,
  T& query_var,
  const int lev,
  const int maxlev)
{
  int count = pp.countval(query_string);
  if (count == 0) {
    return 0; // nothing to do
  } else if (count == 1) {
    // In this case, we assume the same value is used at every level
    return pp.query_enum_case_insensitive(query_string, query_var);
  } else if (count >= maxlev + 1) {
    // In this case, there may be more values than levels so we
    // will just read the number of values we need and ignore the
    // extra levels
    return pp.query_enum_case_insensitive(query_string, query_var, lev);
  } else {
    // In this case, there is more than one value AND there
    // are more levels than values; as an example, if max_level = 2
    // but count = 2 so we have three levels but only two values --
    // it is not clear how to interpret this so we abort
    amrex::Error(
      "For parmparse variable " + pp.prefixedName(query_string) +
      ": if specified, specify once total or at least once for each level");
    return 0; // avoid compiler warning
  }
}

/**
 * Container holding quantities related to turbulence parametrizations
 */
struct TurbChoice
{
public:
  /**
   * @brief Read turbulence options for one AMR level from the input parameter database.
   * @param lev AMR level index.
   * @param max_level Maximum AMR level configured for the run.
   * @param pp_prefix ParmParse prefix for the ERF input namespace.
   */
  void init_params (int lev, int max_level, std::string pp_prefix);

  /**
   * @brief Validate turbulence options against physical boundary conditions.
   * @param phys_bc_type Physical boundary-condition types.
   */
  void check_params (amrex::GpuArray<ERF_BC, AMREX_SPACEDIM*2>& phys_bc_type);

  /**
   * @brief Print turbulence settings for one AMR level.
   * @param lev AMR level index.
   */
  void display (int lev);

  // LES model
  LESType les_type = LESType::None;

  // Turbulent Prandtl number
  amrex::Real Pr_t = one / three;
  amrex::Real Pr_t_inv = three;

  // Turbulent Schmidt number
  amrex::Real Sc_t = one;
  amrex::Real Sc_t_inv = one;

  // Smagorinsky
  amrex::Real Cs = zero;
  bool smag2d = false;
  // WRF smag2d_km limits (opt-in): slope limiter K_h /= alpha or alpha^2 on terrain-fitted
  // meshes, and the cap K_h <= smag2d_kh_cap * Delta_h (m/s; 0 = no cap)
  bool smag2d_slope_limiter = false;
  amrex::Real smag2d_kh_cap = zero;
  // whether either limit was given as on for this level, before a single value is
  // dropped at a level without Smagorinsky2D
  bool smag2d_limits_requested = false;

  // Deardorff
  amrex::Real Ce = amrex::Real(0.93);
  amrex::Real Ce_wall = zero; // if > 0, then set Ce to this at k=0
  amrex::Real Ck = amrex::Real(0.1);

  // k-eqn RANS coefficients (Axell & Liungman 2001)
  amrex::Real Cmu0 = amrex::Real(0.5562);
  amrex::Real Cb = amrex::Real(0.35);
  amrex::Real Rt_crit = -one;
  amrex::Real Rt_min = -three;
  amrex::Real l_g_max = amrex::Real(30.0); // ~ kappa * (amrex::Real(0.1) * zi)

  // Deardorff or k-eqn RANS
  // - diffusivity of tke is 1/sigma_k times the eddy viscosity
  amrex::Real sigma_k = amrex::Real(0.5);
  // - reference potential temperature used to quantify the stratification in
  //   a stable region
  amrex::Real theta_ref = zero;
  // - how to quantify stratification effects
  StratType strat_type = StratType::theta;
  // Stratification variable used by the PBL schemes; see init_params.
  StratType pbl_strat_type = StratType::thetav;

  // Anisotropic length scales
  bool mix_isotropic = true;

  bool use_Ri_correction = true;
  amrex::Real Ri_crit = fourth;

  // RANS type
  RANSType rans_type = RANSType::None;

  bool dirichlet_k = false;

  // Runtime floor on the turbulent kinetic energy [m2/s2] in the k-equation
  // update and the RANS closure; 0 means machine epsilon on rho*k (the
  // historical floor). Distinct from tke_min, the initial TKE value.
  amrex::Real tke_floor = zero;

  // Treat the TKE dissipation implicitly: eps = (Cmu0^3 sqrt(k_old)/L) * k_new
  // folded into the update (Deardorff and k-eqn RANS)
  bool implicit_tke_dissipation = false;

  // k-eqn RANS: horizontal heat, scalar and moisture diffusivities follow the
  // AL01 scalar stability function (cmu') like the vertical heat diffusivity,
  // instead of Pr_t and Sc_t times the eddy viscosity
  bool rans_consistent_diffusivities = false;

  // k-eqn RANS: cap the geometric length at kappa * 0.1 * PBL height (from
  // erf.most.pblh_calc), clamped to [rans_lscale_min, max_geom_lscale],
  // instead of the fixed max_geom_lscale
  bool rans_lscale_from_pblh = false;
  amrex::Real rans_lscale_min = one;

  // k-eqn RANS: realizability cap nu_t <= C_r k / S on the eddy viscosity
  // (and every eddy diffusivity through the same ratio), 0 = off.  C_r = Cmu0^2
  // leaves a neutral equilibrium surface layer untouched and limits the
  // viscosity in the shear layer that leaves a crest (AL01 Eqs. 11 and 19;
  // the SST limiter form).
  amrex::Real rans_realizability = zero;

  // k-eqn RANS: long-tail stable mixing (ERF_LongTailMixing.H), the asymptotic mixing length
  // lambda in m, 0 = off. In stable cells nu_t and nu_t' are raised to at least the K_m and K_h
  // of the ECMWF long-tail stability functions (Beljaars and Viterbo 1998), which, unlike the
  // k-l closure, do not vanish where k does.
  amrex::Real rans_long_tail_length = zero;

  // k-eqn RANS: vertical gradients of u and v in S_mn S_mn (shear production of k and the S of
  // the realizability cap): central keeps the average of the face strains, log_law uses the
  // difference that is exact for a logarithmic profile over the ground (ERF_LogShear.H)
  RANSShearStencil rans_shear_stencil = RANSShearStencil::central;

  // k-eqn RANS: moist TKE buoyancy production (erf.rans_moist_buoyancy),
  //   B = g / theta_v0 [(1 + epsv qv) <w'theta'> + epsv theta <w'qv'>],
  // water vapor only (no cloud-water flux, no saturated form); false keeps the
  // dry production g / theta_0 <w'theta'>
  bool rans_moist_buoyancy = false;

  // PBL model
  PBLType pbl_type = PBLType::None;

  /**
   * @brief Query whether this level uses the native SHOC PBL scheme.
   * @return True if PBLType::NATIVE_SHOC is selected.
   */
  bool uses_native_shoc () const noexcept
  {
      return pbl_type == PBLType::NATIVE_SHOC;
  }

  /**
   * @brief Query whether this level uses any SHOC-family PBL scheme.
   * @return True if native SHOC is selected (the only SHOC since the EAMxx one was removed).
   */
  bool uses_shoc_family () const noexcept
  {
      return uses_native_shoc();
  }

  /**
   * @brief Query whether the PBL scheme mixes vertically itself, updating the state with
   *        its own column solve (native SHOC; MYNN-EDMF with erf.mynnedmf.coupling =
   *        tendency), so that ERF's vertical diffusion and surface fluxes are off.
   */
  bool pbl_owns_vertical_mixing () const noexcept
  {
      return uses_native_shoc() || (pbl_type == PBLType::MYNNEDMF && mynnedmf_tendencies);
  }

  /**
   * @brief Query whether the horizontal and vertical eddy viscosities can differ on this level.
   * @return True for Smagorinsky-2D, anisotropic Smagorinsky or Deardorff, and any PBL scheme
   *         (which sets the vertical diffusivities on its own).
   */
  bool kh_kv_can_differ () const noexcept
  {
      return ( (les_type == LESType::Smagorinsky && (smag2d || !mix_isotropic)) ||
               (les_type == LESType::Deardorff   && !mix_isotropic) ||
               (pbl_type != PBLType::None) );
  }

  /**
   * @brief Query whether the selected PBL scheme requires surface-layer boundary conditions.
   * @return True if the PBL scheme requires a lower surface-layer boundary.
   */
  bool pbl_requires_surface_layer () const noexcept
  {
      return (pbl_type == PBLType::MYNN25)   ||
             (pbl_type == PBLType::MYNNEDMF) ||
             (pbl_type == PBLType::YSU)      ||
             (pbl_type == PBLType::MRF)       ||
             uses_shoc_family();
  }

  /**
   * @brief Query whether the selected PBL scheme suppresses microphysics condensation.
   * @return True when the PBL scheme owns condensation handling.
   */
  bool pbl_suppresses_microphysics_condensation () const noexcept
  {
      return uses_shoc_family();
  }

  bool mynnedmf_tendencies = false; // erf.mynnedmf.coupling = tendency

  /**
   * @brief Query whether the selected PBL scheme adds nonlocal countergradient
   *        heat fluxes (HGAMT_v) to vertical theta diffusion.
   * @return True when MRF or YSU is selected with its countergradient switch enabled.
   */
  bool uses_theta_countergradient () const noexcept
  {
      return (enable_mrf_countergradient && (pbl_type == PBLType::MRF)) ||
             (enable_ysu_countergradient && (pbl_type == PBLType::YSU));
  }

  /**
   * @brief Query whether the selected PBL scheme adds nonlocal countergradient
   *        moisture fluxes (HGAMQ_v) to vertical water-vapor diffusion.
   * @return True when MRF is selected with enable_mrf_countergradient (WRF's YSU
   *         uses HGAMQ only in VPERT for PBL height diagnosis, not in qv diffusion).
   */
  bool uses_moisture_countergradient () const noexcept
  {
      return enable_mrf_countergradient && (pbl_type == PBLType::MRF);
  }

  /**
   * @brief Query whether the selected PBL scheme adds nonlocal countergradient
   *        momentum fluxes (HGAMU_v, HGAMV_v) to vertical horizontal-momentum diffusion.
   * @return True when YSU is selected with enable_ysu_countergradient.
   */
  bool uses_momentum_countergradient () const noexcept
  {
      return enable_ysu_countergradient && (pbl_type == PBLType::YSU);
  }

  MYNNLevel25 pbl_mynn;
  MYNNLevel2 pbl_mynn_level2; // limiting in the decaying turbulence regime

  // Common Flags
  bool use_kturb = false; // Any turbulence modeling?
  bool use_keqn =
    false; // Any microscale turbulence modeling (LES, RANS) with TKE closure?
           // Then need to populate SmnSmn_lev for production term.
  bool use_pbl_tke =
    false; // Any mesoscale turbulence modeling (PBL) with TKE closure?
  bool use_tke = false; // Any TKE closure (meso or microscale)?

  // Initialize TKE/QKE with linear profiles whose surface values are a
  // function of the friction velocity calculated by the surface layer scheme
  // (e.g., as done in MYNN-EDMF)
  bool init_tke_from_ustar = false;

  // This is the value of tke_min in WRF 4.5
  amrex::Real tke_min = amrex::Real(1.e-6);

  // Model coefficients - YSU
  // TODO: Add parmparse for all of these above
  amrex::Real pbl_ysu_coriolis_freq =
    amrex::Real(1.0e-4); // 1e-4 is hardcoded in WRF, we let the user specify or take the
            // value from ERF coriolis forcing
  bool pbl_ysu_use_consistent_coriolis =
    false; // ignore input pbl_ysu_coriolis_freq, take value from ERF coriolis
           // forcing instead
  amrex::Real pbl_ysu_land_Ribcr =
    fourth; // Critical Bulk Richardson number of Land for stable conditions
  bool enable_ysu_countergradient =
    true; // if true, apply YSU HGAMT/HGAMU/HGAMV countergradient fluxes (and HGAMQ in VPERT)
  bool enable_ysu_sat_limiter =
    false; // if true, apply near-saturation limiter to HGAMQ in VPERT
  bool enable_ysu_topdown =
    true; // if true, enable top-down mixing for cloud-topped boundary layers
  bool enable_ysu_entrainment =
    true; // if true, enable entrainment layer parameterization
  bool enable_ysu_cloud_pblh =
    true; // if true, raise the PBL-top cell index by one where that cell is cloudy;
          // independent of enable_ysu_entrainment
  amrex::Real ysu_qcloud_threshold =
    amrex::Real(1.0e-4); // Cloud water plus cloud ice threshold for YSU (kg/kg)
  bool ysu_moistvars = false; // if true, adds turbulence to moisture
  bool pbl_ysunew_highres_bounds = false; // if true, apply high-resolution grid-dependent diffusivity bounds
  bool enable_ysu_shinhong =
    false; // if true, apply Shin & Hong (2015, MWR) scale-aware gray-zone partitioning
  bool enable_ysu_shinhong_entrainment =
    true; // if true (with enable_ysu_shinhong), scale PBL-top entrainment diffusivity by species P_NL
  // Radiative tendency limiter (YSU only)
  bool enable_ysu_rad_tend_limiter = false; // if true, guard and bound the qheating_rates top-down forcing
  amrex::Real ysu_rad_tend_limiter_magnitude = amrex::Real(1.0); // Bound on the limited radiative tendency (K/s)
  // Vogelezang & Holtslag (1996) shear correction and PBLH smoothing for YSU
  bool enable_vh96_shear_correction = false; // if true, use VH96 shear correction term instead of ad-hoc floor
  amrex::Real vh96_shear_const_b = amrex::Real(100.0); // VH96 shear correction constant b
  bool enable_pblh_smoothing = false; // if true, apply spatial smoothing to diagnosed PBLH
  int pblh_smoothing_passes = 1; // number of smoothing iterations
  amrex::Real pblh_smoothing_weight = amrex::Real(0.5); // center-cell weight in smoothing stencil
  // Model coefficients - MRF
  amrex::Real pbl_mrf_coriolis_freq = amrex::Real(1.0e-4);
  amrex::Real pbl_mrf_Ribcr   = amrex::Real(0.5); // Critical Bulk Richardson number for MRF PBL model
  amrex::Real pbl_mrf_const_b = amrex::Real(7.8); // Constant b in MRF PBL model, used to compute the PBL height
  amrex::Real pbl_mrf_sf      = amrex::Real(0.1); // MRF surface flux, used to compute the PBL height
  // Scale-aware PBL-LES blending parameters.
  // Boutle et al. (2014): https://doi.org/10.1175/MWR-D-13-00229.1
  // Set pbl_blend_length = 0 to disable (default). Recovers original behavior.
  amrex::Real pbl_blend_length   = amrex::Real(0.0);   ///< Boutle blending length L [m]. 0 = off.
  amrex::Real pbl_blend_cs       = amrex::Real(0.17);  ///< Smagorinsky coeff for K_h ceiling.
  amrex::Real pbl_blend_c_max    = amrex::Real(0.1);   ///< Power-law ceiling coeff [m^(2/3)/s].
  bool        pbl_blend_use_smag = true;               ///< Use Smagorinsky ceiling (else power-law).
  bool enable_mrf_countergradient = false; // if true, apply WRF-style HGAMT/HGAMQ correction to PBL height
  bool        pbl_ib_aware = false;              // MRF / YSU: measure heights from the top of immersed solid columns
  amrex::Real pbl_ib_z0    = amrex::Real(0.01);  // roughness [m] of the neutral log law at the top of an immersed column
  bool enable_mrf_cloud_adjustment = false; // if true, apply cloud-aware stability function adjustments in MRF scheme
  bool pbl_mrf_highres_bounds = false; // if true, apply high-resolution grid-dependent diffusivity bounds instead of global forecast bounds
  amrex::Real pbl_mrf_Sc_t = amrex::Real(0); // MRF: the passive scalars' Schmidt number; Scalar_v = Theta_v * Pr_t / Sc_t, and 0 gives Scalar_v = Theta_v
  bool enable_mrf_unbounded_vpert = false; // if true, does not limit VPERT to GAMCRT
  bool pbl_mrf_use_zero_ri_extent = false; // if true, use Ri=0 (pbli_zero_arr) for K-profile extent; default false uses Ri=0.5 corrector (pbli_arr) for WRF compatibility
  bool mrf_fire_thermal_excess = false; // MRF with fire: raise w* in columns where the lagged fire heat flux exceeds mrf_fire_q_threshold
  amrex::Real mrf_fire_q_threshold = amrex::Real(50.0); // fire heat flux [W/m2] above which a column counts as burning
  // QNSE (Quasi-Normal Scale Elimination) spectral stable stability functions
  // Sukoriansky, S., B. Galperin, and V. Perov, 2005: Application of a New Spectral
  // Theory of Stably Stratified Turbulence to the Atmospheric Boundary Layer over
  // Sea Ice. Boundary-Layer Meteorology, 117, 231–257.
  // https://doi.org/10.1007/s10546-004-6848-4
  bool enable_qnse_stable_functions = false; // if true, use QNSE spectral stability functions
                                              // instead of linear Businger-Dyer form for stable conditions
  amrex::Real qnse_am = amrex::Real(2.5);    // QNSE momentum stability function coefficient (dimensionless)
  amrex::Real qnse_bm = amrex::Real(0.2);    // QNSE momentum stability function coefficient (dimensionless)
  amrex::Real qnse_ah = amrex::Real(2.5);    // QNSE heat stability function coefficient (dimensionless)
  amrex::Real qnse_bh = amrex::Real(0.2);    // QNSE heat stability function coefficient (dimensionless)
  // MYNN2.5 PBL model
  // TKE/QKE stuff
  bool advect_tke = true; // if MYNN2.5 PBL is used default is turb transport in
                          // Z-direction only
  bool diffuse_tke_3D = true; // if numerical diffusion is turned on
};

/**
 * @var TurbChoice::les_type
 * @brief Selected LES closure.
 * @var TurbChoice::Pr_t
 * @brief Turbulent Prandtl number.
 * @var TurbChoice::Pr_t_inv
 * @brief Inverse turbulent Prandtl number.
 * @var TurbChoice::Sc_t
 * @brief Turbulent Schmidt number.
 * @var TurbChoice::Sc_t_inv
 * @brief Inverse turbulent Schmidt number.
 * @var TurbChoice::Cs
 * @brief Smagorinsky model coefficient.
 * @var TurbChoice::smag2d
 * @brief Whether the 2-D Smagorinsky formulation is used.
 * @var TurbChoice::smag2d_slope_limiter
 * @brief Apply WRF's Smagorinsky-2D slope limiter (K_h / alpha or / alpha^2) on terrain-fitted meshes.
 * @var TurbChoice::smag2d_kh_cap
 * @brief Cap K_h <= smag2d_kh_cap * Delta_h for Smagorinsky-2D (m/s); 0 means no cap.
 * @var TurbChoice::smag2d_limits_requested
 * @brief Whether either Smagorinsky-2D limit was given as on for this level.
 * @var TurbChoice::Ce
 * @brief Deardorff dissipation coefficient.
 * @var TurbChoice::Ce_wall
 * @brief Wall value for the Deardorff dissipation coefficient.
 * @var TurbChoice::Ck
 * @brief Deardorff eddy-viscosity coefficient.
 * @var TurbChoice::Cmu0
 * @brief One-equation RANS Cmu0 coefficient.
 * @var TurbChoice::Cb
 * @brief One-equation RANS buoyancy coefficient.
 * @var TurbChoice::Rt_crit
 * @brief Critical turbulent Reynolds number.
 * @var TurbChoice::Rt_min
 * @brief Minimum turbulent Reynolds number.
 * @var TurbChoice::l_g_max
 * @brief Maximum geometric length scale.
 * @var TurbChoice::sigma_k
 * @brief TKE diffusivity coefficient denominator.
 * @var TurbChoice::theta_ref
 * @brief Reference potential temperature for stable stratification.
 * @var TurbChoice::strat_type
 * @brief Thermodynamic variable used for stability stratification.
 * @var TurbChoice::mix_isotropic
 * @brief Whether subgrid mixing uses isotropic length scales.
 * @var TurbChoice::use_Ri_correction
 * @brief Whether Richardson-number correction is applied.
 * @var TurbChoice::Ri_crit
 * @brief Critical Richardson number for stability correction.
 * @var TurbChoice::rans_type
 * @brief Selected RANS closure.
 * @var TurbChoice::dirichlet_k
 * @brief Whether TKE uses Dirichlet boundary treatment.
 * @var TurbChoice::pbl_type
 * @brief Selected PBL closure.
 * @var TurbChoice::pbl_mynn
 * @brief MYNN level-2.5 closure coefficients.
 * @var TurbChoice::pbl_mynn_level2
 * @brief MYNN level-2 closure coefficients for limiting.
 * @var TurbChoice::use_kturb
 * @brief Whether any turbulence model is active.
 * @var TurbChoice::use_keqn
 * @brief Whether a microscale TKE closure is active.
 * @var TurbChoice::use_pbl_tke
 * @brief Whether a mesoscale PBL TKE closure is active.
 * @var TurbChoice::use_tke
 * @brief Whether any TKE or QKE closure is active.
 * @var TurbChoice::init_tke_from_ustar
 * @brief Whether initial TKE/QKE profiles are based on surface friction velocity.
 * @var TurbChoice::tke_min
 * @brief Minimum TKE/QKE value.
 * @var TurbChoice::pbl_ysu_coriolis_freq
 * @brief Coriolis frequency used by YSU-family PBL schemes.
 * @var TurbChoice::pbl_ysu_use_consistent_coriolis
 * @brief Whether YSU uses the ERF Coriolis frequency.
 * @var TurbChoice::pbl_ysu_land_Ribcr
 * @brief Critical bulk Richardson number over land for stable YSU conditions.
 * @var TurbChoice::enable_ysu_countergradient
 * @brief Whether YSU countergradient corrections are enabled.
 * @var TurbChoice::enable_ysu_sat_limiter
 * @brief Whether YSU applies a near-saturation limiter to HGAMQ in VPERT.
 * @var TurbChoice::enable_ysu_topdown
 * @brief Whether YSU top-down mixing is enabled.
 * @var TurbChoice::enable_ysu_entrainment
 * @brief Whether YSU entrainment-layer parameterization is enabled.
 * @var TurbChoice::enable_ysu_cloud_pblh
 * @brief Whether the YSU PBL-top cell index is raised by one where that cell is cloudy.
 * @var TurbChoice::ysu_qcloud_threshold
 * @brief Cloud water plus cloud ice threshold for YSU [kg/kg].
 * @var TurbChoice::ysu_moistvars
 * @brief Whether YSU applies turbulence to moisture variables.
 * @var TurbChoice::pbl_ysunew_highres_bounds
 * @brief Whether YSU applies high-resolution grid-dependent diffusivity bounds.
 * @var TurbChoice::enable_ysu_shinhong
 * @brief Whether YSU applies Shin & Hong (2015) scale-aware gray-zone partitioning.
 * @var TurbChoice::enable_ysu_shinhong_entrainment
 * @brief Whether YSU scales PBL-top entrainment diffusivity by species P_NL when enable_ysu_shinhong is active.
 * @var TurbChoice::enable_vh96_shear_correction
 * @brief Whether Vogelezang & Holtslag (1996) shear-correction term is enabled.
 * @var TurbChoice::vh96_shear_const_b
 * @brief Vogelezang & Holtslag (1996) shear-correction constant b.
 * @var TurbChoice::enable_pblh_smoothing
 * @brief Whether spatial smoothing of diagnosed PBLH is enabled.
 * @var TurbChoice::pblh_smoothing_passes
 * @brief Number of PBLH smoothing iterations to apply.
 * @var TurbChoice::pblh_smoothing_weight
 * @brief Center-cell weight in PBLH smoothing stencil (must be in [0,1]).
 * @var TurbChoice::pbl_mrf_coriolis_freq
 * @brief Coriolis frequency used by the MRF PBL scheme.
 * @var TurbChoice::pbl_mrf_Ribcr
 * @brief Critical bulk Richardson number for the MRF PBL scheme.
 * @var TurbChoice::pbl_mrf_const_b
 * @brief MRF constant used to compute PBL height.
 * @var TurbChoice::pbl_mrf_sf
 * @brief MRF surface flux value used to compute PBL height.
 * @var TurbChoice::enable_mrf_countergradient
 * @brief Whether MRF countergradient corrections are enabled.
 * @var TurbChoice::pbl_ib_aware
 * When true, the MRF and YSU schemes treat the first fluid cell above the
 * immersed solid of a column (buildings or terrain by immersed forcing) as
 * that column's surface: the bulk Richardson heights, the boundary-layer
 * depth and the K profile are measured from it, the diffusivities vanish
 * inside the solid, and the surface scales of such a column are a neutral
 * log law at its top (u* from the wind there and pbl_ib_z0, theta* = 0). The
 * boundary-layer height both schemes store (pblh, Lturb) stays the absolute
 * height above the domain bottom; with enable_pblh_smoothing the stencil runs
 * on that absolute height, and the smoothed value is kept at or above each
 * column's own floor (YSU: the top face of its first fluid cell, at least 10 m). Off by
 * default; without immersed cells the results are identical. Not supported
 * with terrain-fitted coordinates.
 * @var TurbChoice::pbl_ib_z0
 * Roughness length [m] of that log law.
 * @var TurbChoice::enable_mrf_cloud_adjustment
 * @brief Whether MRF cloud-aware stability adjustments are enabled.
 * @var TurbChoice::pbl_mrf_highres_bounds
 * @brief Whether MRF applies high-resolution grid-dependent diffusivity bounds.
 * @var TurbChoice::pbl_mrf_Sc_t
 * @brief MRF turbulent Schmidt number of the passive scalars (erf.pbl_mrf_Sc_t): their
 *        vertical diffusivity is the heat one times erf.Pr_t / Sc_t; 0 (the default)
 *        leaves it equal to the heat one.
 * @var TurbChoice::enable_mrf_unbounded_vpert
 * @brief Whether MRF leaves VPERT unlimited by GAMCRT.
 * @var TurbChoice::pbl_mrf_use_zero_ri_extent
 * @brief Whether MRF uses the Ri=0 K-profile extent.
 * @var TurbChoice::advect_tke
 * @brief Whether TKE/QKE is advected.
 * @var TurbChoice::diffuse_tke_3D
 * @brief Whether three-dimensional numerical diffusion is applied to TKE/QKE.
 */
#endif
