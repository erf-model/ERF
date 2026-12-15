#include "ERF_RRTMGP_Backend.H"
#include "ERF_RRTMGP_AMReXLoad.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <deque>

/*
 * The choice between the backends of ERF_RRTMGP_Backend.H, and with "both" the
 * comparison of their outputs. Nothing here uses Kokkos; the Kokkos backend is only
 * called, and only in builds that have it.
 */

using amrex::Real;
namespace ap = rrtmgp::amrex_port;

namespace rrtmgp {

Backend backend = (have_kokkos_backend() && kokkos_backend_supports_precision())
                ? Backend::Kokkos : Backend::AMReX;
bool report_timing = false;

namespace {

bool initialized = false;

// The time spent in each backend over one radiation update, and with "both" the
// largest relative difference of their outputs
struct Stats
{
    long ncalls = 0;
    double t_kokkos = 0;
    double t_amrex  = 0;
    Real max_rel_diff = 0;
};

Stats sw_stats;
Stats lw_stats;
Stats heating_stats;

bool
timing_on ()
{
    return report_timing || backend == Backend::Both;
}

// The time f takes, when timing is on; the backends return with no work queued
template <typename F>
double
timed (F&& f)
{
    if (!timing_on()) {
        f();
        return 0.;
    }
    const double t0 = amrex::second();
    f();
    return amrex::second() - t0;
}

// Arrays of the same shapes as given ones, in new device memory
class Scratch
{
public:
    template <int N>
    ap::Array<Real, N> like (ap::Array<Real, N> const& a)
    {
        m_mem.emplace_back(a.size());
        ap::Array<Real, N> s = a;
        s.p = m_mem.back().data();
        return s;
    }

private:
    // A deque, so that adding to it does not move the memory of the earlier arrays
    std::deque<amrex::Gpu::DeviceVector<Real>> m_mem;
};

template <int N>
Real
diff (ap::Array<Real, N> const& a, ap::Array<Real, N> const& b)
{
    return ap::max_rel_diff<Real, N>(a, b, a.n[0]);
}

SWOutputs
scratch_outputs (SWOutputs const& o, Scratch& s)
{
    SWOutputs r;
    r.sfc_alb_dir = s.like(o.sfc_alb_dir);
    r.sfc_alb_dif = s.like(o.sfc_alb_dif);
    auto const& f = o.fluxes;
    r.fluxes = {s.like(f.flux_up), s.like(f.flux_dn), s.like(f.flux_dn_dir),
                s.like(f.bnd_flux_up), s.like(f.bnd_flux_dn), s.like(f.bnd_flux_dn_dir),
                s.like(f.clrsky_flux_up), s.like(f.clrsky_flux_dn), s.like(f.clrsky_flux_dn_dir),
                s.like(f.clnclrsky_flux_up), s.like(f.clnclrsky_flux_dn), s.like(f.clnclrsky_flux_dn_dir),
                s.like(f.clnsky_flux_up), s.like(f.clnsky_flux_dn), s.like(f.clnsky_flux_dn_dir)};
    r.bnd_flux_dif     = s.like(o.bnd_flux_dif);
    r.sfc_flux_dir_vis = s.like(o.sfc_flux_dir_vis);
    r.sfc_flux_dir_nir = s.like(o.sfc_flux_dir_nir);
    r.sfc_flux_dif_vis = s.like(o.sfc_flux_dif_vis);
    r.sfc_flux_dif_nir = s.like(o.sfc_flux_dif_nir);
    r.heating          = s.like(o.heating);
    return r;
}

LWOutputs
scratch_outputs (LWOutputs const& o, Scratch& s)
{
    LWOutputs r;
    auto const& f = o.fluxes;
    r.fluxes = {s.like(f.flux_up), s.like(f.flux_dn), s.like(f.bnd_flux_up), s.like(f.bnd_flux_dn),
                s.like(f.clrsky_flux_up), s.like(f.clrsky_flux_dn),
                s.like(f.clnclrsky_flux_up), s.like(f.clnclrsky_flux_dn),
                s.like(f.clnsky_flux_up), s.like(f.clnsky_flux_dn)};
    r.heating = s.like(o.heating);
    return r;
}

// The largest relative difference of the outputs that c asks for
Real
max_rel_diff (SWOutputs const& a, SWOutputs const& b, Columns const& c)
{
    auto const& fa = a.fluxes;
    auto const& fb = b.fluxes;
    Real d = std::max({diff(a.sfc_alb_dir, b.sfc_alb_dir), diff(a.sfc_alb_dif, b.sfc_alb_dif),
                       diff(fa.flux_up, fb.flux_up), diff(fa.flux_dn, fb.flux_dn),
                       diff(fa.flux_dn_dir, fb.flux_dn_dir),
                       diff(fa.bnd_flux_up, fb.bnd_flux_up), diff(fa.bnd_flux_dn, fb.bnd_flux_dn),
                       diff(fa.bnd_flux_dn_dir, fb.bnd_flux_dn_dir),
                       diff(fa.clrsky_flux_up, fb.clrsky_flux_up), diff(fa.clrsky_flux_dn, fb.clrsky_flux_dn),
                       diff(fa.clrsky_flux_dn_dir, fb.clrsky_flux_dn_dir),
                       diff(a.bnd_flux_dif, b.bnd_flux_dif),
                       diff(a.sfc_flux_dir_vis, b.sfc_flux_dir_vis), diff(a.sfc_flux_dir_nir, b.sfc_flux_dir_nir),
                       diff(a.sfc_flux_dif_vis, b.sfc_flux_dif_vis), diff(a.sfc_flux_dif_nir, b.sfc_flux_dif_nir),
                       diff(a.heating, b.heating)});
    if (c.extra_clnclrsky_diag) {
        d = std::max({d, diff(fa.clnclrsky_flux_up, fb.clnclrsky_flux_up),
                         diff(fa.clnclrsky_flux_dn, fb.clnclrsky_flux_dn),
                         diff(fa.clnclrsky_flux_dn_dir, fb.clnclrsky_flux_dn_dir)});
    }
    if (c.extra_clnsky_diag) {
        d = std::max({d, diff(fa.clnsky_flux_up, fb.clnsky_flux_up),
                         diff(fa.clnsky_flux_dn, fb.clnsky_flux_dn),
                         diff(fa.clnsky_flux_dn_dir, fb.clnsky_flux_dn_dir)});
    }
    return d;
}

Real
max_rel_diff (LWOutputs const& a, LWOutputs const& b, Columns const& c)
{
    auto const& fa = a.fluxes;
    auto const& fb = b.fluxes;
    Real d = std::max({diff(fa.flux_up, fb.flux_up), diff(fa.flux_dn, fb.flux_dn),
                       diff(fa.bnd_flux_up, fb.bnd_flux_up), diff(fa.bnd_flux_dn, fb.bnd_flux_dn),
                       diff(fa.clrsky_flux_up, fb.clrsky_flux_up), diff(fa.clrsky_flux_dn, fb.clrsky_flux_dn),
                       diff(a.heating, b.heating)});
    if (c.extra_clnclrsky_diag) {
        d = std::max({d, diff(fa.clnclrsky_flux_up, fb.clnclrsky_flux_up),
                         diff(fa.clnclrsky_flux_dn, fb.clnclrsky_flux_dn)});
    }
    if (c.extra_clnsky_diag) {
        d = std::max({d, diff(fa.clnsky_flux_up, fb.clnsky_flux_up),
                         diff(fa.clnsky_flux_dn, fb.clnsky_flux_dn)});
    }
    return d;
}

/*
 * Run the chosen backend on (c, out), or with "both" the Kokkos backend on it and
 * the AMReX backend on c and scratch outputs, which are then compared with out
 */
template <typename Outputs, typename FK, typename FA>
void
run (Stats& stats, Columns const& c, Outputs const& out, FK&& kokkos_f, FA&& amrex_f)
{
    if (backend == Backend::AMReX) {
        stats.t_amrex += timed([&] () { amrex_f(c, out); });
    } else {
        stats.t_kokkos += timed([&] () { kokkos_f(c, out); });
        if (backend == Backend::Both) {
            Scratch s;
            Outputs const out_amrex = scratch_outputs(out, s);
            stats.t_amrex += timed([&] () { amrex_f(c, out_amrex); });
            stats.max_rel_diff = std::max(stats.max_rel_diff, max_rel_diff(out, out_amrex, c));
        }
    }
    ++stats.ncalls;
}

void
report (const char* what, Stats& stats)
{
    if (timing_on() && stats.ncalls > 0) {
        amrex::Print() << "RRTMGP " << what << " timing on rank 0: " << stats.ncalls << " calls";
        if (backend != Backend::AMReX) {
            amrex::Print() << ", Kokkos " << stats.t_kokkos << " s";
        }
        if (backend != Backend::Kokkos) {
            amrex::Print() << ", AMReX " << stats.t_amrex << " s";
        }
        if (backend == Backend::Both) {
            amrex::Print() << ", max relative difference " << stats.max_rel_diff;
        }
        amrex::Print() << "\n";
    }
    stats = Stats{};
}

} // namespace

void
initialize (Setup const& setup)
{
    BL_PROFILE("rrtmgp::initialize");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(backend == Backend::AMReX || have_kokkos_backend(),
                                     "rrtmgp: the Kokkos backend needs ERF built with USE_RRTMGP=TRUE");
#ifdef ERF_USE_RRTMGP
    if (backend != Backend::AMReX) { kokkos_backend::initialize(setup); }
#endif
    if (backend != Backend::Kokkos) { amrex_backend::initialize(setup); }

#ifdef ERF_USE_RRTMGP
    // With "both", check that the two backends' tables are the same, bit for bit
    if (backend == Backend::Both) {
        for (bool lw : {false, true}) {
            auto const diffs = ap::diff_tables(amrex_backend::tables(lw), *kokkos_backend::tables(lw));
            const std::string name = lw ? "LW" : "SW";
            if (diffs.empty()) {
                amrex::Print() << "rrtmgp: the AMReX " << name << " tables are the same as RRTMGP's\n";
            } else {
                amrex::Print() << "rrtmgp: WARNING: the AMReX " << name << " tables differ from RRTMGP's in";
                for (auto const& d : diffs) { amrex::Print() << " " << d; }
                amrex::Print() << "\n";
            }
        }
    }
#endif

    initialized = true;
}

void
finalize ()
{
#ifdef ERF_USE_RRTMGP
    if (backend != Backend::AMReX) { kokkos_backend::finalize(); }
#endif
    if (backend != Backend::Kokkos) { amrex_backend::finalize(); }
    initialized = false;
}

bool
is_initialized ()
{
    return initialized;
}

void
sw (Columns const& c, SWOutputs const& out)
{
    run(sw_stats, c, out,
        [] ([[maybe_unused]] Columns const& cc, [[maybe_unused]] SWOutputs const& o) {
#ifdef ERF_USE_RRTMGP
            kokkos_backend::sw(cc, o);
#endif
        },
        [] (Columns const& cc, SWOutputs const& o) { amrex_backend::sw(cc, o); });
}

void
lw (Columns const& c, LWOutputs const& out)
{
    run(lw_stats, c, out,
        [] ([[maybe_unused]] Columns const& cc, [[maybe_unused]] LWOutputs const& o) {
#ifdef ERF_USE_RRTMGP
            kokkos_backend::lw(cc, o);
#endif
        },
        [] (Columns const& cc, LWOutputs const& o) { amrex_backend::lw(cc, o); });
}

void
heating_rate (ap::Array<Real const, 2> const& flux_up, ap::Array<Real const, 2> const& flux_dn,
              ap::Array<Real const, 2> const& rho, ap::Array<Real const, 2> const& dz,
              ap::Array<Real, 2> const& heating)
{
    if (backend == Backend::AMReX) {
        heating_stats.t_amrex += timed([&] () { amrex_backend::heating_rate(flux_up, flux_dn, rho, dz, heating); });
    } else {
#ifdef ERF_USE_RRTMGP
        heating_stats.t_kokkos += timed([&] () { kokkos_backend::heating_rate(flux_up, flux_dn, rho, dz, heating); });
        if (backend == Backend::Both) {
            Scratch s;
            auto const heating_amrex = s.like(heating);
            heating_stats.t_amrex += timed([&] () { amrex_backend::heating_rate(flux_up, flux_dn, rho, dz, heating_amrex); });
            heating_stats.max_rel_diff = std::max(heating_stats.max_rel_diff, diff(heating, heating_amrex));
        }
#endif
    }
    ++heating_stats.ncalls;
}

void
report_stats ()
{
    report("SW", sw_stats);
    report("LW", lw_stats);
    report("clear-sky heating", heating_stats);
}

} // namespace rrtmgp
