#ifndef ERF_MYNNEDMF_COLUMN_H_
#define ERF_MYNNEDMF_COLUMN_H_

/**
 * Column infrastructure for the native MYNN-EDMF port.
 *
 * The scheme is ported from WRF v4.6.1 phys/module_bl_mynn.F, which is written one
 * column at a time with automatic (stack) work arrays.  Here every column routine is a
 * host/device function that runs on one thread, so
 *
 *   - a column is a strided view (MYNNCol) into an Array4, a FArrayBox or a host vector:
 *     with the column index k varying slowest, neighboring threads (neighboring i) read
 *     neighboring addresses;
 *   - the Fortran automatic arrays come out of a per-column MYNNWorkspace, a stack of
 *     columns in a scratch FArrayBox that each routine pushes on entry and pops on exit.
 *     Like Fortran's, they start uninitialized (get); get_zeroed is for the few that must
 *     start at zero.
 *
 * Index convention: k = 0 is the lowest cell (Fortran kts), k = nz-1 the highest (kte);
 * face (w-level) arrays such as zw run 0..nz.  Every work column holds nz+1 values.
 */

#include <AMReX_REAL.H>
#include <AMReX_INT.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Extension.H>
#include <AMReX_Algorithm.H>
#include <AMReX_BLassert.H>

#include "ERF_SaturationUtils.H"
#include "ERF_MOSTUtils.H"

#include <cmath>
#include <limits>

namespace mynnedmf {

using amrex::Real;

/** Strided view of one column of values */
struct MYNNCol
{
    Real* p = nullptr;
    amrex::Long s = 1;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real& operator() (int k) const noexcept { return p[k*s]; }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool valid () const noexcept { return p != nullptr; }
};

/**
 * Stack of work columns for one column of the scheme.
 *
 * Each routine opens a MYNNWorkspaceScope and takes its work columns with get(); the
 * scope returns them when it ends, so the depth needed is the deepest call chain, not
 * the sum over routines.  The driver sizes the scratch FArrayBox with
 * mynn_workspace_ncomp.
 */
struct MYNNWorkspace
{
    Real* base = nullptr;
    amrex::Long kstride = 1;   // between k in a column
    amrex::Long cstride = 0;   // between work columns
    int nz   = 0;
    int ncol = 0;              // work columns available
    int next = 0;              // first free work column

    /**
     * A work column of nz+1 values, uninitialized like a Fortran automatic array: the
     * routine writes every value it reads.  (The harness poisons these with NaN, see
     * MYNN_WORKSPACE_POISON, to check that.)
     */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    MYNNCol get () noexcept
    {
        AMREX_ASSERT(next < ncol);
        MYNNCol c{base + next*cstride, kstride};
        ++next;
#ifdef MYNN_WORKSPACE_POISON
        for (int k = 0; k <= nz; ++k) { c(k) = std::numeric_limits<Real>::quiet_NaN(); }
#endif
        return c;
    }

    /** A work column of nz+1 zeros, for the ones WRF zeroes or that stand for zero */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    MYNNCol get_zeroed () noexcept
    {
        MYNNCol c = get();
        for (int k = 0; k <= nz; ++k) { c(k) = Real(0.0); }
        return c;
    }
};

/**
 * A block of n work columns, for the Fortran (k, n) arrays such as the plume arrays of
 * DMP_mf: element (k, m) of work column m
 */
struct MYNNBlock
{
    Real* p = nullptr;
    amrex::Long s  = 1;  // between k
    amrex::Long cs = 0;  // between columns of the block

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real& operator() (int k, int m) const noexcept { return p[k*s + m*cs]; }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    MYNNCol column (int m) const noexcept { return MYNNCol{p + m*cs, s}; }
};

/** n work columns as one block (uninitialized, like get) */
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
MYNNBlock get_block (MYNNWorkspace& ws, int n) noexcept
{
    MYNNBlock b{ws.base + ws.next*ws.cstride, ws.kstride, ws.cstride};
    for (int m = 0; m < n; ++m) { (void) ws.get(); }
    return b;
}

struct MYNNWorkspaceScope
{
    MYNNWorkspace& ws;
    int saved;

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    explicit MYNNWorkspaceScope (MYNNWorkspace& w) noexcept : ws(w), saved(w.next) {}

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    ~MYNNWorkspaceScope () noexcept { ws.next = saved; }

    MYNNWorkspaceScope (const MYNNWorkspaceScope&) = delete;
    MYNNWorkspaceScope& operator= (const MYNNWorkspaceScope&) = delete;
};

/**
 * Source of the saturation vapor pressure and of the surface-layer gradient functions:
 * WRF's own fits (module_bl_mynn.F esat_blend/qsat_blend, phim/phih), which reproduce WRF
 * exactly, or ERF's (ERF_SaturationUtils.H with SolverChoice::saturation_method, and the
 * gradient functions of ERF's surface layer, MYNNConstants::sfuns), which keep the scheme
 * consistent with the rest of ERF.  The saturation fits differ by up to ~0.2%.
 */
enum struct MYNNThermo { WRF, ERF };

/**
 * Physical constants, with the WRF values (share/module_model_constants.F and
 * phys/module_bl_mynn_common.F) by default so that the scheme reproduces WRF.  Several
 * differ from ERF_Constants.H (karman 0.4 vs 0.41, r_v 461.6 vs 461.505, cpv, cliq).
 */
struct MYNNConstants
{
    MYNNThermo thermo = MYNNThermo::WRF;
    SatMethod sat_method = SatMethod::Flatau;  // with thermo = ERF
    similarity_funs sfuns{};                   // with thermo = ERF: the surface layer's

    // mym_condensation keeps no subgrid clouds above the tropopause; in a column without
    // one (shallower than 4 km, or without a stable layer) WRF falls back to cutting them
    // off above the second level.  False: no cutoff in such a column.
    bool wrf_tropopause_fallback = true;

    Real grav    = Real(9.81);
    Real karman  = Real(0.4);
    Real r_d     = Real(287.0);
    Real r_v     = Real(461.6);
    Real cp      = Real(7.0)*Real(287.0)/Real(2.0);
    Real cpv     = Real(4.0)*Real(461.6);
    Real cliq    = Real(4190.0);
    Real cice    = Real(2106.0);
    Real xlv     = Real(2.5e6);
    Real xlf     = Real(3.50e5);
    Real xls     = Real(2.85e6);
    Real p1000mb = Real(100000.0);
    Real svp1    = Real(0.6112);
    Real svp2    = Real(17.67);
    Real svp3    = Real(29.65);
    Real svpt0   = Real(273.15);
    Real tref    = Real(300.0);
    Real tkmin   = Real(253.0);
    Real tice    = Real(240.0);

    /**
     * ERF's values where ERF_Constants.H has them (von Karman constant, r_v, cpv, cliq;
     * r_d, cp, cice, grav and xlv agree), so the scheme matches ERF's thermodynamics and
     * surface layer; xls and xlf stay WRF's, which ERF does not define
     */
    void use_erf_values () noexcept
    {
        karman = KAPPA;
        r_v    = R_v;
        cpv    = Cp_v;
        cliq   = Cp_l;
    }

    // Derived, as in module_bl_mynn_common
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real rcp    () const noexcept { return r_d/cp; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real rvovrd () const noexcept { return r_v/r_d; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real p608   () const noexcept { return r_v/r_d - Real(1.0); }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real ep_2   () const noexcept { return r_d/r_v; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real ep_3   () const noexcept { return Real(1.0) - r_d/r_v; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real gtr    () const noexcept { return grav/tref; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real tv0    () const noexcept { return p608()*tref; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real tv1    () const noexcept { return (Real(1.0) + p608())*tref; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real xlvcp  () const noexcept { return xlv/cp; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real xlscp  () const noexcept { return (xlv + xlf)/cp; }
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real t0c    () const noexcept { return svpt0; }
};

/** Runtime options, named after the WRF namelist entries; defaults follow WRF v4.6.1 */
struct MYNNOptions
{
    Real closure      = Real(2.6);  // bl_mynn_closure: 2.5, 2.6 or 3.0
    int mixlength     = 1;          // bl_mynn_mixlength: 0, 1 or 2
    int cloudpdf      = 2;          // bl_mynn_cloudpdf: 0, 1 or 2
    int edmf          = 1;          // bl_mynn_edmf: 0 off, 1 dynamic multiplume (DMP)
    int edmf_mom      = 1;          // bl_mynn_edmf_mom: mass-flux transport of momentum
    int edmf_tke      = 0;          // bl_mynn_edmf_tke: mass-flux transport of TKE
    int mixscalars    = 0;          // bl_mynn_mixscalars
    int cloudmix      = 1;          // bl_mynn_cloudmix
    int mixqt         = 0;          // bl_mynn_mixqt
    int tke_budget    = 0;          // tke_budget
    int icloud_bl     = 1;          // icloud_bl: keep the subgrid clouds between steps
    int topdown       = 0;          // bl_mynn_topdown: cloud-top radiatively driven mixing
    int spp_pbl       = 0;          // stochastic parameter perturbations (not ported)
    bool scaleaware   = true;       // scaleaware > 0 in WRF
};

// Closure constants from module_bl_mynn.F, evaluated in full precision.  (The original
// C++ translation used the single-precision values WRF computes at build time.)
// These have no device copy: wrap one in Real(...) when passing it by reference
// (amrex::min/max etc.), or nvcc reports it as undefined in device code.
namespace closure {
    constexpr Real pr  = Real(0.74);
    constexpr Real g1  = Real(0.235);
    constexpr Real b1  = Real(24.0);
    constexpr Real b2  = Real(15.0);
    constexpr Real c2  = Real(0.729);
    constexpr Real c3  = Real(0.340);
    constexpr Real c4  = Real(0.0);
    constexpr Real c5  = Real(0.2);
    constexpr Real a1  = b1*(Real(1.0) - Real(3.0)*g1)/Real(6.0);
    constexpr Real c1  = g1 - Real(1.0)/(Real(3.0)*a1*Real(2.88449914061481660));
    constexpr Real a2  = a1*(g1 - c1)/(g1*pr);
    constexpr Real g2  = b2/b1*(Real(1.0) - c3) + Real(2.0)*a1/b1*(Real(3.0) - Real(2.0)*c2);

    constexpr Real cc2 = Real(1.0) - c2;
    constexpr Real cc3 = Real(1.0) - c3;
    constexpr Real e1c = Real(3.0)*a2*b2*cc3;
    constexpr Real e2c = Real(9.0)*a1*a2*cc2;
    constexpr Real e3c = Real(9.0)*a2*a2*cc2*(Real(1.0) - c5);
    constexpr Real e4c = Real(12.0)*a1*a2*cc2;
    constexpr Real e5c = Real(6.0)*a1*a1;

    constexpr Real qmin   = Real(0.0);
    constexpr Real zmax   = Real(1.0);
    constexpr Real sqfac  = Real(3.0);
    constexpr Real qkemin = Real(1.e-3);
    constexpr Real tliq   = Real(269.0);  // all hydrometeors are liquid when T > tliq
    constexpr Real rr2    = Real(0.7071068);
    constexpr Real rrp    = Real(0.3989423);
    constexpr Real ckmod  = Real(1.0);

    constexpr Real cphm_st   = Real(5.0);
    constexpr Real cphm_unst = Real(16.0);
    constexpr Real cphh_st   = Real(5.0);
    constexpr Real cphh_unst = Real(16.0);

    // Compile-time switches in module_bl_mynn.F
    constexpr int  bl_mynn_topdown = 0;
    constexpr int  bl_mynn_edmf_dd = 0;
    constexpr int  dheat_opt       = 1;
    constexpr bool env_subs        = false;
    constexpr int  bl_mynn_stfunc  = 1;
}

} // namespace mynnedmf

#endif
