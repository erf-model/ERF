#ifndef ERF_RRTMGP_BACKEND_H
#define ERF_RRTMGP_BACKEND_H

/**
 * The implementations of RRTMGP radiation that the Radiation class runs, chosen by
 * erf.rrtmgp_backend:
 *  - amrex: the AMReX port in the ERF_RRTMGP_AMReX* files, which uses neither
 *    Kokkos nor the RRTMGP library, so it is in every build with netCDF;
 *  - kokkos: the RRTMGP library's Kokkos classes, through ERF_RRTMGP_Interface.*,
 *    built only with USE_RRTMGP=TRUE (ERF_USE_RRTMGP). Kokkos is initialized only
 *    when this backend, or both, is chosen;
 *  - both: runs the two on the same columns, keeps the answer of kokkos, and
 *    reports the largest relative difference of every output.
 * The two compute the same answers bit for bit.
 *
 * This header, the dispatch in ERF_RRTMGP_Backend.cpp and the AMReX backend do not
 * include Kokkos; only the Kokkos backend (ERF_RRTMGP_KokkosBackend.cpp and
 * ERF_RRTMGP_Interface.*) does. The two backends have the same functions, below, in
 * the namespaces amrex_backend and kokkos_backend. Each returns with its outputs
 * written and with no work left on any stream, so callers need no fences.
 */

#include "ERF_RRTMGP_AMReXLWDriver.H"
#include "ERF_RRTMGP_AMReXSWDriver.H"

#include <AMReX_REAL.H>

#include <memory>
#include <string>
#include <vector>

namespace rrtmgp {

enum struct Backend { AMReX, Kokkos, Both };

/** The backend chosen by erf.rrtmgp_backend */
extern Backend backend;

/** Whether erf.rrtmgp_timing asked for the time each update spends in the SW and LW */
extern bool report_timing;

/** Whether a backend can run in this build */
constexpr bool
have_kokkos_backend ()
{
#ifdef ERF_USE_RRTMGP
    return true;
#else
    return false;
#endif
}

/**
 * Whether the Kokkos backend gives usable answers in this precision. In single
 * precision the RRTMGP library's minor-gas scaling overflows (tau = inf, NaN
 * fluxes; issue #5470), and the library is not ERF's to change, so single-precision
 * builds must use the AMReX backend.
 */
constexpr bool
kokkos_backend_supports_precision ()
{
#ifdef AMREX_USE_FLOAT
    return false;
#else
    return true;
#endif
}

/** The data files and sizes the backends are initialized with */
struct Setup
{
    std::string kdist_file_sw, kdist_file_lw;
    std::string cloud_file_sw, cloud_file_lw;
    std::vector<std::string> gas_names;
    int ncol = 0;   // the most columns per call
    int nlay = 0;
    int nvar = 0;   // the size of RRTMGP's memory pool, in units of ncol*nlay*ngpt
};

/**
 * The inputs of one chunk of ncol columns of nlay layers: (ncol,nlay) unless noted.
 * They are non-owning views of the Radiation class's buffers.
 */
struct Columns
{
    template <int N> using In = amrex_port::Array<amrex::Real const, N>;

    int ncol = 0;
    int nlay = 0;

    In<2> p_lay, t_lay, r_lay, z_del;
    In<2> p_lev, t_lev;                  // (ncol,nlay+1)
    In<3> vmr;                           // (ncol,nlay,ngas), of gas_names
    std::vector<std::string> gas_names;
    In<2> lwp, iwp, rel, rei, cldfrac;
    In<1> mu0, t_sfc, sfc_emis, lw_src;  // (ncol)
    In<1> sfc_alb_dir_vis, sfc_alb_dir_nir, sfc_alb_dif_vis, sfc_alb_dif_nir;

    amrex::Real tsi_scaling = 1;
    bool do_subcol_sampling = true;
    bool extra_clnclrsky_diag = false;
    bool extra_clnsky_diag = false;
};

/**
 * The outputs of the SW: the surface albedos by band (ncol,nswbands); the fluxes, of
 * which the clean-clear-sky and clean-sky ones are only written when asked for; the
 * diffuse fluxes by band (ncol,nlay+1,nswbands); the visible and near-infrared
 * surface fluxes (ncol); and the heating rate (ncol,nlay)
 */
struct SWOutputs
{
    template <int N> using Out = amrex_port::Array<amrex::Real, N>;

    Out<2> sfc_alb_dir, sfc_alb_dif;
    amrex_port::SWFluxes<amrex::Real> fluxes;
    Out<3> bnd_flux_dif;
    Out<1> sfc_flux_dir_vis, sfc_flux_dir_nir, sfc_flux_dif_vis, sfc_flux_dif_nir;
    Out<2> heating;
};

/** The outputs of the LW: the fluxes, as for the SW, and the heating rate (ncol,nlay) */
struct LWOutputs
{
    amrex_port::LWFluxes<amrex::Real> fluxes;
    amrex_port::Array<amrex::Real, 2> heating;
};

/** Rows [start, start+n) of the first dimension of a */
template <typename T, int N>
amrex_port::Array<T, N>
rows (amrex_port::Array<T, N> const& a, int start, int n)
{
    long stride = 1;
    for (int d = 1; d < N; ++d) { stride *= a.n[d]; }
    amrex_port::Array<T, N> r = a;
    r.p = a.p + start * stride;
    r.n[0] = n;
    return r;
}

// The backend chosen by erf.rrtmgp_backend, which the Radiation class calls

/** Load the tables of the chosen backend(s); with both, check that they are the same */
void initialize (Setup const& setup);

/** Release them */
void finalize ();

/** Whether initialize was called since the last finalize */
bool is_initialized ();

/** The SW of a chunk of columns */
void sw (Columns const& c, SWOutputs const& out);

/** The LW of a chunk of columns */
void lw (Columns const& c, LWOutputs const& out);

/**
 * The heating rate (ncol,nlay) from the net flux (ncol,nlay+1) into each layer of
 * density rho and thickness dz (ncol,nlay)
 */
void heating_rate (amrex_port::Array<amrex::Real const, 2> const& flux_up,
                   amrex_port::Array<amrex::Real const, 2> const& flux_dn,
                   amrex_port::Array<amrex::Real const, 2> const& rho,
                   amrex_port::Array<amrex::Real const, 2> const& dz,
                   amrex_port::Array<amrex::Real, 2> const& heating);

/** Print the timing and, with both, the differences since the last call; then reset them */
void report_stats ();

namespace amrex_backend {
void initialize (Setup const& setup);
void finalize ();
void sw (Columns const& c, SWOutputs const& out);
void lw (Columns const& c, LWOutputs const& out);
void heating_rate (amrex_port::Array<amrex::Real const, 2> const& flux_up,
                   amrex_port::Array<amrex::Real const, 2> const& flux_dn,
                   amrex_port::Array<amrex::Real const, 2> const& rho,
                   amrex_port::Array<amrex::Real const, 2> const& dz,
                   amrex_port::Array<amrex::Real, 2> const& heating);

/** The SW (lw false) or LW tables */
amrex_port::RadTables<amrex::Real> const& tables (bool lw);
} // namespace amrex_backend

#ifdef ERF_USE_RRTMGP
namespace kokkos_backend {
/** This also initializes Kokkos, on the device AMReX uses, if it is not yet */
void initialize (Setup const& setup);
void finalize ();
void sw (Columns const& c, SWOutputs const& out);
void lw (Columns const& c, LWOutputs const& out);
void heating_rate (amrex_port::Array<amrex::Real const, 2> const& flux_up,
                   amrex_port::Array<amrex::Real const, 2> const& flux_dn,
                   amrex_port::Array<amrex::Real const, 2> const& rho,
                   amrex_port::Array<amrex::Real const, 2> const& dz,
                   amrex_port::Array<amrex::Real, 2> const& heating);

/** A copy of the SW (lw false) or LW tables of the RRTMGP library's loaded classes */
std::unique_ptr<amrex_port::RadTables<amrex::Real>> tables (bool lw);
} // namespace kokkos_backend
#endif

} // namespace rrtmgp
#endif
