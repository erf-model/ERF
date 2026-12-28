#include <ERF_FireCoupler.H>
#include <ERF_FireEngineTemplate.H>
#include <ERF_FireAtmCoupling.H>
#include <ERF_FirePrerequisites.H>
#include <ERF_FirePrecip.H>
#include <ERF_FireSmokeEmission.H>
#include <ERF_FireUtils.H>
#include <ERF_IndexDefines.H>
#include <ERF.H>
#include <AMReX_Print.H>
#include <AMReX_VisMF.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Utility.H>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <type_traits>
#include <utility>

using namespace amrex;

// The template for new engines declares every method FireEngine requires: a pure
// virtual method added to the interface and missing there makes the template
// abstract. Optional methods (with a default body) are not caught here; the
// interface asks for them to be added to the template by hand. Compile time
// only; no FireEngineTemplate is ever created.
static_assert(!std::is_abstract_v<FireEngineTemplate>,
              "ERF_FireEngineTemplate.H must declare every pure virtual method of FireEngine");

namespace {

// Where the fire grid sits, printed once at start-up, and the warning when a
// finer level covers part of it: the fire then reads that level's coarser wind,
// and its heat on this level is replaced by the finer level's average-down.
void report_fire_region(const ERF& erf, int lev, const FireGrid& fg, bool finest_level_coupling)
{
    const Geometry& g = fg.geom;
    amrex::Print() << "[FIRE] Fire grid on level " << lev << " of 0-" << erf.finestLevel()
                   << ": x " << g.ProbLo(0) << " to " << g.ProbHi(0)
                   << " m, y " << g.ProbLo(1) << " to " << g.ProbHi(1) << " m, "
                   << g.Domain().length(0) << " x " << g.Domain().length(1) << " fire cells of "
                   << g.CellSize(0) << " x " << g.CellSize(1) << " m\n";

    if (lev >= erf.finestLevel()) { return; }

    // Share of the fire region that level lev + 1 covers, in columns of level lev.
    const Box region(IntVect(fg.atm_lo[0], fg.atm_lo[1], 0),
                     IntVect(fg.atm_lo[0] + g.Domain().length(0) / fg.C - 1,
                             fg.atm_lo[1] + g.Domain().length(1) / fg.C - 1, 0));
    BoxArray fine = erf.boxArray(lev + 1);
    fine.coarsen(erf.refRatio(lev));
    amrex::Long covered = 0;
    for (int n = 0; n < fine.size(); ++n) {
        Box b = fine[n];
        b.setSmall(2, 0);
        b.setBig(2, 0);
        b &= region;
        if (b.ok()) { covered += b.numPts(); }
    }
    const amrex::Real share = amrex::Real(covered) / amrex::Real(region.numPts());
    if (finest_level_coupling) {
        amrex::Print() << "[FIRE] erf.fire.finest_level_coupling: level " << lev + 1 << " covers " << 100.0 * share
                       << " % of the fire grid; there the fire reads the wind of the finest level over each fire"
                       << " cell, and its fluxes go into every level under it\n";
        return;
    }
    amrex::Print() << "[FIRE] WARNING: the fire grid is on level " << lev << " but the finest level is "
                   << erf.finestLevel() << " (erf.fire.anchor_level = " << lev << "), and level " << lev + 1
                   << " covers " << 100.0 * share << " % of the fire grid. The fire reads the wind of level "
                   << lev << " and its heat, moisture and smoke go into level " << lev << " only: with "
                   << "erf.coupling_type = TwoWay the average-down from the finer level replaces the heated cells "
                   << "under it, so that heat is lost, and with OneWay the finer level never sees the fire. "
                   << "Leave erf.fire.anchor_level unset to put the fire grid on the finest level.\n";
}

} // namespace

FireCoupler::FireCoupler (const FireCouplingParams& params, std::unique_ptr<FireEngine> engine)
    : m_params(params), m_engine(std::move(engine))
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_engine != nullptr, "[FIRE] FireCoupler needs a fire engine");
    m_plot_var_names = m_engine->plot_var_names();
    if (!m_plot_var_names.empty()) {
        amrex::Print() << "[FIRE] " << m_engine->name()
                       << ": the following additional variables are available to plot:\n";
        for (const auto& n : m_plot_var_names) { amrex::Print() << "    " << n << "\n"; }
    }
}

void
FireCoupler::initialize (const ERF& erf,
                         int lev,
                         const SurfaceLayer* surface_layer,
                         const MultiFab* z_phys_nd_atm)
{
    // The ERF configuration a fire grid needs, then the engine's own inputs
    // (with erf.fire.region the fire grid has boxes of its own, whole columns by construction,
    // so the level's box sizes need not be multiples of the ratio)
    const bool own_columns = !m_params.region.empty();
    verify_fire_prerequisites(erf, lev, surface_layer, own_columns ? 1 : m_params.grid_ratio,
                              m_engine->needs_surface_layer());
    m_engine->verify_prerequisites(erf, lev);

    DistributionMapping dm_cols = erf.DistributionMap(lev);
    if (own_columns) {
        const Geometry& g = erf.Geom(lev);
        Box cols = erf.boxArray(lev).minimalBox();
        const Box level_box = cols;
        for (int d = 0; d < 2; ++d) {
            const double lo = (double(m_params.region[d])   - double(g.ProbLo(d))) / double(g.CellSize(d));
            const double hi = (double(m_params.region[d+2]) - double(g.ProbLo(d))) / double(g.CellSize(d));
            if (std::abs(lo - std::round(lo)) > 1.0e-2 || std::abs(hi - std::round(hi)) > 1.0e-2) {
                amrex::Abort("[FIRE] erf.fire.region must lie on cell faces of level " + std::to_string(lev)
                             + " (cells of " + std::to_string(g.CellSize(d)) + " m)");
            }
            cols.setSmall(d, static_cast<int>(std::lround(lo)));
            cols.setBig(d, static_cast<int>(std::lround(hi)) - 1);
        }
        if (!level_box.contains(cols)) {
            amrex::Abort("[FIRE] erf.fire.region reaches outside level " + std::to_string(lev));
        }
        // Whole columns, chopped by the level's max_grid_size in x and y. The boxes must not depend
        // on the number of ranks: the engine reads its state from a checkpoint onto them, so a
        // restart on another number of ranks needs the boxes the checkpoint was written on.
        IntVect max_size = erf.maxGridSize(lev);
        max_size[2] = cols.length(2);
        m_ba_cols = BoxArray(cols);
        m_ba_cols.maxSize(max_size);
        dm_cols   = DistributionMapping(m_ba_cols);
    }

    FireGrid fg = create_fire_grid(own_columns ? m_ba_cols : erf.boxArray(lev), dm_cols,
                                   erf.Geom(lev), m_params.grid_ratio);
    fg.lev = lev;
    report_fire_region(erf, lev, fg, m_params.finest_level_coupling);
    set_fire_grid(lev, fg, erf.boxArray(lev), erf.DistributionMap(lev), erf.Geom(lev));

    if (own_columns && z_phys_nd_atm) {
        const MultiFab z_nd_cols = on_fire_columns(*z_phys_nd_atm);
        m_engine->initialize(erf, lev, m_fg, surface_layer, &z_nd_cols);
    } else {
        m_engine->initialize(erf, lev, m_fg, surface_layer, z_phys_nd_atm);
    }

    // erf.fire.heat_open_fraction places the heat by the open fraction the
    // engine reports; without one the heat is placed as if every column were open
    if (m_params.heat_open_fraction && m_params.injects_flux() &&
        (!m_engine->heat_open_fraction_atm() || !m_engine->roof_height_atm())) {
        amrex::Print() << "[FIRE] WARNING: erf.fire.heat_open_fraction = true, but the fire engine ("
                       << m_engine->name() << ") reports no open fraction;"
                       << " the heat is placed as if every column were open\n";
    }
}

void
FireCoupler::set_fire_grid (int lev, const FireGrid& fg,
                            const BoxArray& ba_atm,
                            const DistributionMapping& dm_atm,
                            const Geometry& geom_atm)
{
    m_lev      = lev;
    m_fg       = fg;
    m_geom_atm = geom_atm;
    const int nz = geom_atm.Domain().length(2);

    // The lagged fluxes live on the k = 0 slabs of the level's boxes, with the
    // level's owners. Ghost columns for a reader that samples the fluxes in the
    // halo around every tile: 5, the most ERF's state carries
    // (ComputeGhostCells() + 1); update_flux_buffer() fills them.
    BoxArray ba_atm_2d = ba_atm;
    ba_atm_2d.coarsen(IntVect(1, 1, nz));
    const IntVect ng_flux(5, 5, 0);
    m_Q_atm_prev     = std::make_unique<MultiFab>(ba_atm_2d, dm_atm, 1, ng_flux);
    m_Q_lat_atm_prev = std::make_unique<MultiFab>(ba_atm_2d, dm_atm, 1, ng_flux);
    m_Q_atm_prev->setVal(0.0_rt);
    m_Q_lat_atm_prev->setVal(0.0_rt);
}

MultiFab
FireCoupler::on_fire_columns (const MultiFab& src) const
{
    MultiFab dst(amrex::convert(m_ba_cols, src.ixType()), m_fg.dm, src.nComp(), src.nGrowVect());
    dst.setVal(0.0_rt);
    dst.ParallelCopy(src, 0, 0, src.nComp(), src.nGrowVect(), src.nGrowVect());   // ghosts first,
    dst.ParallelCopy(src, 0, 0, src.nComp(), IntVect(0), src.nGrowVect());        // valid cells over them
    return dst;
}

void
FireCoupler::average_to_level (MultiFab& dst, const MultiFab& fire_field) const
{
    if (m_ba_cols.empty()) {
        coarsen_fire_flux_to_atm(dst, fire_field, m_geom_atm, m_fg);
        return;
    }
    MultiFab cols(fire_column_slabs(m_fg), m_fg.dm, 1, 0);
    coarsen_fire_flux_to_atm(cols, fire_field, m_geom_atm, m_fg);
    dst.setVal(0.0_rt);
    dst.ParallelCopy(cols, 0, 0, 1);
}

Box
FireCoupler::refined_box (const Box& current, const Geometry& geom, Real time, const Box& within) const
{
    if (m_params.refine_margin.empty() || !m_Q_atm_prev) { return Box(); }

    const MultiFab* level_set = m_engine->level_set();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(level_set != nullptr,
        "[FIRE] erf.fire.refine_margin needs a fire engine with a level set");
    const auto& phi = level_set->const_arrays();
    const int big = std::numeric_limits<int>::max();
    const int C = m_fg.C, lo_x = m_fg.atm_lo[0], lo_y = m_fg.atm_lo[1];
    // Extent of the burned cells, in columns of the fire grid's level
    auto r = ParReduce(TypeList<ReduceOpMin,ReduceOpMin,ReduceOpMax,ReduceOpMax>{}, TypeList<int,int,int,int>{},
                       *level_set, IntVect(0),
        [=] AMREX_GPU_DEVICE (int n, int i, int j, int k) noexcept -> GpuTuple<int,int,int,int>
        {
            if (phi[n](i,j,k) < Real(0.0)) {
                const int ic = i / C + lo_x, jc = j / C + lo_y;
                return {ic, jc, ic, jc};
            }
            return {big, big, -big, -big};
        });
    int ilo = amrex::get<0>(r), jlo = amrex::get<1>(r), ihi = amrex::get<2>(r), jhi = amrex::get<3>(r);
    ParallelDescriptor::ReduceIntMin(ilo);
    ParallelDescriptor::ReduceIntMin(jlo);
    ParallelDescriptor::ReduceIntMax(ihi);
    ParallelDescriptor::ReduceIntMax(jhi);

    const Box& domain = geom.Domain();
    Box box = current;
    const bool burned = (ihi >= ilo) && (jhi >= jlo);
    if (burned) {
        const int snap = m_params.refine_snap;
        Box needed(IntVect(ilo, jlo, domain.smallEnd(2)), IntVect(ihi, jhi, domain.bigEnd(2)));
        for (int d = 0; d < 2; ++d) {
            const auto cells = [&](Real m) { return static_cast<int>(std::ceil(m / geom.CellSize(d) - Real(1.0e-4))); };
            needed.growLo(d, cells(m_params.refine_margin[2*d]));
            needed.growHi(d, cells(m_params.refine_margin[2*d+1]));
        }
        needed &= (domain & within);
        if (!needed.ok()) {
            amrex::Abort("[FIRE] erf.fire.refine_margin: the burned area and its margins lie outside the region of"
                         " the finer level's init file, so there is no box to refine");
        }
        // erf.fire.refine_top_cells: the box stops below the top of the domain
        if (m_params.refine_top_cells > 0) {
            needed.setBig(2, amrex::min(domain.bigEnd(2), domain.smallEnd(2) + m_params.refine_top_cells - 1));
        }
        bool keep = current.ok() && current.contains(needed) && current.bigEnd(2) == needed.bigEnd(2);
        for (int d = 0; keep && d < 2; ++d) {
            keep = (needed.smallEnd(d) - current.smallEnd(d) <= 2*snap) &&
                   (current.bigEnd(d) - needed.bigEnd(d) <= 2*snap);
        }
        if (!keep) {
            const IntVect s(snap, snap, 1);
            box = amrex::refine(amrex::coarsen(needed, s), s) & domain & within;
        }
    }

    if (ParallelDescriptor::IOProcessor()) {
        // A new run starts the file afresh; a restart adds to the one it finds
        const bool first = !m_refine_log_started && !(m_restarted && FileSystem::Exists(m_params.refine_log_file));
        std::ofstream f(m_params.refine_log_file, first ? std::ios::trunc : std::ios::app);
        if (first) {
            f << "time_s,changed,box_x0_m,box_x1_m,box_y0_m,box_y1_m,"
                 "burned_x0_m,burned_x1_m,burned_y0_m,burned_y1_m\n";
        }
        const auto edges = [&](const Box& b) {
            std::ostringstream o;
            for (int d = 0; d < 2; ++d) {
                if (b.ok()) {
                    o << "," << geom.ProbLo(d) + b.smallEnd(d) * geom.CellSize(d)
                      << "," << geom.ProbLo(d) + (b.bigEnd(d) + 1) * geom.CellSize(d);
                } else { o << ",,"; }
            }
            return o.str();
        };
        const Box extent = burned ? Box(IntVect(ilo, jlo, 0), IntVect(ihi, jhi, 0)) : Box();
        f << std::setprecision(10) << time << "," << (box != current ? 1 : 0) << edges(box) << edges(extent) << "\n";
        m_refine_log_started = true;
    }
    return box;
}

void
FireCoupler::advance (double time_d, double dt_d,
                      const MultiFab& S_old,
                      const MultiFab& xvel_old, const MultiFab& yvel_old,
                      const MultiFab& xvel_new, const MultiFab& yvel_new,
                      const MultiFab& z_phys_cc,
                      const BoxArray& ba2d,
                      const Geometry& geom,
                      const SurfacePrecipAccumulationSources& precip_sources,
                      const std::vector<FireFinerLevel>* finer_levels,
                      int substep, int num_substeps)
{
    AMREX_ALWAYS_ASSERT(substep >= 1 && substep <= num_substeps);
    // ERF keeps its time and step in double. The engine gets the time in
    // double too, as the flood engine does (in single precision a float time
    // stops resolving a 0.5 s step after about 48 days), and the step in Real
    const double time = time_d;
    const Real dt     = static_cast<Real>(dt_d);

    // Air temperature and RH at k=0 (an engine may drive a fuel moisture
    // model with them), derived from the pre-dycore state. This is used in both lagged and synchronous
    // modes: the moisture ODE uses time-averaged T, and the change in T from
    // fire heating within one atmospheric step is small relative to the
    // moisture time lag. The temperature is theta * Exner(p) (the moisture
    // curves, Balbi's T_a and the threshold ignition take an air
    // temperature); the plain k = 0 potential temperature used here before
    // was 14-16 K too warm at 840 hPa.
    const bool own_columns = !m_ba_cols.empty();
    MultiFab T_atm_k0(ba2d, S_old.DistributionMap(), 1, 0);
    compute_t_from_conservative(T_atm_k0, S_old);
    MultiFab RH_atm_k0(ba2d, S_old.DistributionMap(), 1, 0);
    compute_rh_from_conservative(RH_atm_k0, S_old, geom);
    if (own_columns) {
        for (MultiFab* mf : {&T_atm_k0, &RH_atm_k0}) {
            MultiFab cols(fire_column_slabs(m_fg), m_fg.dm, 1, 0);
            cols.ParallelCopy(*mf, 0, 0, 1);
            *mf = std::move(cols);
        }
    }

    // Surface precipitation accumulation of every column after this step's
    // microphysics, for an engine that takes the rain per column
    // (FireEngine::wants_surface_precip); the engine differences it against the
    // accumulation it saw at its previous step.
    std::unique_ptr<MultiFab> precip_accum_k0;
    if (m_engine->wants_surface_precip()) {
        precip_accum_k0 = std::make_unique<MultiFab>(ba2d, S_old.DistributionMap(), 1, 0);
        fire_surface_precip_accum_k0(*precip_accum_k0, precip_sources, geom.Domain().smallEnd(2));
        if (own_columns) {
            auto cols = std::make_unique<MultiFab>(fire_column_slabs(m_fg), m_fg.dm, 1, 0);
            cols->ParallelCopy(*precip_accum_k0, 0, 0, 1);
            precip_accum_k0 = std::move(cols);
        }
    }

    // In passive and lagged modes, fire uses pre-dycore wind (vars_old).
    // In synchronous mode, fire uses post-dycore wind (vars_new) so that
    // the fire spread rate at step n+1 reflects the atmospheric momentum
    // response to fire heating from step n.
    const bool post_dycore = m_params.is_synchronous();
    if (m_params.fire_debug) {
        const char* mode = m_params.is_synchronous() ? "SYNCHRONOUS coupling with POST-dycore"
                         : m_params.is_lagged()      ? "LAGGED coupling with PRE-dycore"
                                                     : "PASSIVE coupling with PRE-dycore";
        amrex::Print() << "[FIRE DEBUG] Fire advance using " << mode << " wind at t="
                       << time << ", dt=" << dt << std::endl;
    }
    const MultiFab& xvel = post_dycore ? xvel_new : xvel_old;
    const MultiFab& yvel = post_dycore ? yvel_new : yvel_old;
    MultiFab xvel_cols, yvel_cols, z_cc_cols;
    if (own_columns) {
        xvel_cols = on_fire_columns(xvel);
        yvel_cols = on_fire_columns(yvel);
        z_cc_cols = on_fire_columns(z_phys_cc);
    }
    const FireForcing forcing{time, dt,
                              own_columns ? xvel_cols : xvel,
                              own_columns ? yvel_cols : yvel,
                              own_columns ? z_cc_cols : z_phys_cc, T_atm_k0, RH_atm_k0, precip_accum_k0.get(), finer_levels};
    m_engine->advance(forcing);
    ++m_num_steps;
    // time + dt[lev] in double, as ERF::timeStep sets t_new[lev]
    m_fields_time = time_d + dt_d;
    if (m_params.fire_debug) {
        const Real area = m_engine->burned_area();   // every rank: it may reduce over the fire grid
        if (area >= 0.0_rt) {
            amrex::Print() << "[FIRE DEBUG] Burned area at t=" << time + dt << ": " << area << " m2" << std::endl;
        }
    }

    // Store the fire flux of this step for injection at the next step via the
    // Runge-Kutta source term (add_sources). This applies in both lagged and
    // synchronous modes; in passive mode the buffer keeps its zero unless the
    // smoke tracer needs it.
    update_flux_buffer(geom, finer_levels, substep);
}

void
FireCoupler::fill_plot_var (const std::string& name, MultiFab& dst, int dcomp, int lev) const
{
    dst.setVal(0.0_rt, dcomp, 1, 0);
    if (lev != m_lev || !m_Q_atm_prev) { return; }
    const MultiFab* fire_field = m_engine->plot_var(name);
    if (!fire_field) { return; }

    // The column means, on the k = 0 slabs the lagged fluxes use
    MultiFab col(m_Q_atm_prev->boxArray(), m_Q_atm_prev->DistributionMap(), 1, 0);
    col.setVal(0.0_rt);
    average_to_level(col, *fire_field);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(surface_same_columns(dst.boxArray(), col.boxArray()) &&
                                     dst.DistributionMap() == col.DistributionMap(),
                                     "[FIRE] fill_plot_var: the plotfile MultiFab is not on the fire grid's level");
    const int k0 = m_geom_atm.Domain().smallEnd(2);
    for (MFIter mfi(dst); mfi.isValid(); ++mfi) {
        Box bx = mfi.validbox();
        if (bx.smallEnd(2) > k0) { continue; }
        bx.setSmall(2, k0);
        bx.setBig(2, k0);
        const auto d = dst.array(mfi);
        const auto c = col.const_array(mfi);
        const int kc = col.boxArray()[mfi.index()].smallEnd(2);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            d(i, j, k, dcomp) = c(i, j, kc);
        });
    }
}

bool
FireCoupler::finer_fluxes_fit (const std::vector<FireFinerLevel>& finer_levels) const
{
    if (m_finer.size() != finer_levels.size()) { return false; }
    for (std::size_t n = 0; n < finer_levels.size(); ++n) {
        if (m_finer[n].lev != finer_levels[n].lev || m_finer[n].ba != finer_levels[n].ba ||
            m_finer[n].over.fg.dm != finer_levels[n].xvel->DistributionMap()) { return false; }
    }
    return true;
}

void
FireCoupler::refresh_finer_fluxes (const std::vector<FireFinerLevel>& finer_levels)
{
    if (!m_Q_atm_prev || (!m_params.injects_flux() && !m_params.smoke_enable)) { return; }
    if (finer_fluxes_fit(finer_levels)) { return; }
    FireFluxes fluxes;
    m_engine->fill_fluxes(fluxes);
    update_finer_fluxes(fluxes, finer_levels);
}

void
FireCoupler::update_flux_buffer (const Geometry& geom_atm, const std::vector<FireFinerLevel>* finer_levels,
                                 int substep)
{
    if (!finer_levels) { m_finer.clear(); }
    if (!m_params.injects_flux() && !m_params.smoke_enable) {
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Skipping flux buffer update: coupling_type is passive (injects_flux=false) and smoke_enable=false" << std::endl;
        }
        return;
    }

    if (!m_Q_atm_prev) { return; }
    // The mean over the substeps before this one (erf.fire.advance_with_finer_level)
    MultiFab sensible_before, latent_before;
    if (substep > 1) {
        for (auto [mean, now] : {std::pair<MultiFab*, const MultiFab*>{&sensible_before, m_Q_atm_prev.get()},
                                 std::pair<MultiFab*, const MultiFab*>{&latent_before, m_Q_lat_atm_prev.get()}}) {
            mean->define(now->boxArray(), now->DistributionMap(), 1, 0);
            MultiFab::Copy(*mean, *now, 0, 0, 1, 0);
        }
    }
    FireFluxes fluxes;
    m_engine->fill_fluxes(fluxes);
    if (fluxes.sensible) {
        average_to_level(*m_Q_atm_prev, *fluxes.sensible);
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Sensible flux to the atmosphere: max " << m_Q_atm_prev->max(0)
                           << " W/m2" << fluxes.debug_note << std::endl;
        }
    } else {
        // Clear the stale sensible flux without discarding independent latent
        // feedback reported by the engine during this same step.
        m_Q_atm_prev->setVal(0.0_rt);
    }

    if (m_params.inject_latent && fluxes.latent) {
        average_to_level(*m_Q_lat_atm_prev, *fluxes.latent);
    } else {
        if (m_params.fire_debug && m_params.injects_flux()) {
            amrex::Print() << "[FIRE DEBUG] Skipping latent heat injection (inject_latent=false or the engine reports no latent flux)" << std::endl;
        }
        m_Q_lat_atm_prev->setVal(0.0_rt);
    }

    if (substep > 1) {
        const Real w = Real(1.0) / static_cast<Real>(substep);
        MultiFab::LinComb(*m_Q_atm_prev, w, *m_Q_atm_prev, 0, Real(1.0) - w, sensible_before, 0, 0, 1, 0);
        MultiFab::LinComb(*m_Q_lat_atm_prev, w, *m_Q_lat_atm_prev, 0, Real(1.0) - w, latent_before, 0, 0, 1, 0);
    }

    // A reader may sample these fluxes in the halo columns around every tile;
    // give them the neighboring box's value (and the edge column's
    // outside a non-periodic face), so a column sees the same flux whichever box
    // holds it. On a finer level the columns outside the refined region have no
    // fire grid and keep the zero they were allocated with.
    fire_fill_boundary(*m_Q_atm_prev, geom_atm);
    fire_fill_boundary(*m_Q_lat_atm_prev, geom_atm);

    // The same fluxes on the columns of every finer level, each averaged from its own fire cells
    if (finer_levels) { update_finer_fluxes(fluxes, *finer_levels); }
}

void
FireCoupler::update_finer_fluxes (const FireFluxes& fluxes, const std::vector<FireFinerLevel>& finer_levels)
{
    // The arrays are made again only after a regrid
    if (!finer_fluxes_fit(finer_levels)) {
        m_finer.clear();
        for (const FireFinerLevel& level : finer_levels) {
            FinerFlux flux{level.lev, level.ba, create_fire_grid_over_finer_level(m_fg, level), nullptr, nullptr, nullptr};
            BoxArray ba2d = level.ba;
            ba2d.coarsen(IntVect(1, 1, level.geom.Domain().length(2)));
            flux.sensible = std::make_unique<MultiFab>(ba2d, flux.over.fg.dm, 1, m_Q_atm_prev->nGrowVect());
            flux.latent   = std::make_unique<MultiFab>(ba2d, flux.over.fg.dm, 1, m_Q_atm_prev->nGrowVect());
            flux.on_fire_cells = std::make_unique<MultiFab>(flux.over.fg.ba, flux.over.fg.dm, 1, 0);
            m_finer.push_back(std::move(flux));
        }
    }
    for (std::size_t n = 0; n < finer_levels.size(); ++n) {
        const FireFinerLevel& level = finer_levels[n];
        FinerFlux& flux = m_finer[n];
        const FireGridOverFinerLevel& over = flux.over;
        MultiFab& on_fire_cells = *flux.on_fire_cells;
        const bool use_latent = m_params.inject_latent && fluxes.latent;
        for (const auto& [src, dst] : {std::pair<const MultiFab*, MultiFab*>{fluxes.sensible, flux.sensible.get()},
                                       std::pair<const MultiFab*, MultiFab*>{use_latent ? fluxes.latent : nullptr,
                                                                             flux.latent.get()}}) {
            dst->setVal(0.0_rt);
            if (!src) { continue; }
            on_fire_cells.setVal(0.0_rt);   // the level may reach beyond erf.fire.region
            on_fire_cells.shift(over.offset);
            on_fire_cells.ParallelCopy(*src, 0, 0, 1);
            on_fire_cells.shift(-over.offset);
            coarsen_fire_flux_to_atm(*dst, on_fire_cells, level.geom, over.fg);
            // columns outside the level's boxes keep zero, as on a refined fire level
            fire_fill_boundary(*dst, level.geom);
        }
    }
}

void
FireCoupler::add_sources (MultiFab& cc_source,
                          const MultiFab& S_old,
                          const MultiFab& z_phys_cc,
                          const MultiFab* z_phys_nd,
                          const Geometry& geom,
                          bool has_moisture,
                          int step,
                          int lev)
{
    // The fluxes on this level's columns: the fire grid's level, or a finer one
    const int nf = finer_index(lev);
    const bool on_fire_level = (nf < 0);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!on_fire_level || lev < 0 || lev == m_lev,
                                     "[FIRE] add_sources: this level holds no fire fluxes");
    const MultiFab* Q_atm     = on_fire_level ? m_Q_atm_prev.get()     : m_finer[nf].sensible.get();
    const MultiFab* Q_lat_atm = on_fire_level ? m_Q_lat_atm_prev.get() : m_finer[nf].latent.get();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(on_fire_level ||
        (surface_same_columns(cc_source.boxArray(), Q_atm->boxArray()) &&
         cc_source.DistributionMap() == Q_atm->DistributionMap()),
        "[FIRE] erf.fire.finest_level_coupling: a finer level was regridded after the fire's step");

    // Heat and vapor, with the WRF-Fire profile (ERF_FireAtmCoupling.H)
    if (m_params.injects_flux() && Q_atm && m_params.fire_atm_feedback > 0.0_rt) {
        if (m_params.fire_debug) {
            amrex::Print() << "[FIRE DEBUG] Applying fire coupling to atmosphere (coupling_type="
                           << m_params.coupling_type << ", feedback=" << m_params.fire_atm_feedback
                           << ", max_Q_prev=" << Q_atm->max(0) << " W/m2)" << std::endl;
        }

        const MultiFab* Q_lat_ptr = (m_params.inject_latent && has_moisture)
            ? Q_lat_atm : nullptr;

        // Pass fire_debug so apply_fire_tendency_to_cc_source prints tendency diagnostics.
        // With fire_debug=true you will see per-RK-stage output:
        //   [FIRE COUPLING] Q_atm_max=...  alfg=...
        //   [FIRE COUPLING] RhoTheta tendency sum=...  max=...  expected_surface_max=...
        apply_fire_tendency_to_cc_source(
            cc_source,
            *Q_atm,
            Q_lat_ptr,
            z_phys_cc,
            z_phys_nd,
            S_old,
            geom,
            m_params.heat_flux_alfg,
            m_params.fire_atm_feedback,
            has_moisture,
            m_params.fire_debug,
            m_params.source_mode == "add",
            on_fire_level ? m_engine->heat_open_fraction_atm() : nullptr,
            on_fire_level ? m_engine->roof_height_atm() : nullptr,
            m_params.heat_open_fraction,
            m_params.heat_tendency_density,
            m_params.heat_tendency_exner,
            m_params.heat_in_bottom_cell());
    }

    // The smoke tracer, after the heat: proportional to the fuel burnt, which
    // the engine's heat per kilogram recovers from the lagged sensible flux
    if (m_params.smoke_enable && Q_atm) {
        inject_smoke_from_fire(
            cc_source,
            *Q_atm,
            z_phys_nd,
            geom,
            m_params.smoke_emission_factor,
            m_engine->smoke_heat_per_kg(),
            RhoSmoke_comp,
            m_params.fire_debug,
            step);
    }
}

void
FireCoupler::write_checkpoint (const std::string& checkpointname) const
{
    // The engine's own state first, as read_checkpoint restores it
    m_engine->write_checkpoint(checkpointname);

    // The fire's own step count: with erf.fire.advance_with_finer_level no level's step number gives it
    // when the finer level was made during the run
    if (m_params.advance_with_finer_level && ParallelDescriptor::IOProcessor()) {
        std::ofstream f(checkpointname + "/FireSteps");
        f << m_num_steps << "\n";
        if (!f.good()) { amrex::Abort("[FIRE] could not write " + checkpointname + "/FireSteps"); }
    }

    // The lagged fluxes injected into the atmosphere on the next step. Without
    // them the first step after a restart injects no fire heat at all.
    if (m_Q_atm_prev) {
        amrex::Print() << "Writing fire atmosphere flux buffer to checkpoint" << std::endl;
        VisMF::Write(*m_Q_atm_prev, MultiFabFileFullPrefix(m_lev, checkpointname, "Level_", "FireQAtmPrev"));
    }
    if (m_Q_lat_atm_prev) {
        VisMF::Write(*m_Q_lat_atm_prev, MultiFabFileFullPrefix(m_lev, checkpointname, "Level_", "FireQLatAtmPrev"));
    }
}

std::string
FireCoupler::checkpoint_mismatch (int chk_lev, const Box& chk_region) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_Q_atm_prev, "[FIRE] FireCoupler: set_fire_grid() before the checkpoint");
    // The fluxes cover the columns of the level's boxes, which form the fire
    // region (verify_fire_prerequisites, check 7b)
    const Box run_region = m_Q_atm_prev->boxArray().minimalBox();
    if (chk_lev == m_lev && chk_region == run_region) { return {}; }
    std::ostringstream msg;
    msg << "holds the lagged fire fluxes on level " << chk_lev << " over the columns " << chk_region
        << ", but this run's fire grid covers the columns " << run_region << " of level " << m_lev
        << ". Restart with the erf.fire.anchor_level and the refinement the checkpoint was written with.";
    return msg.str();
}

void
FireCoupler::read_checkpoint (const std::string& restart_chkfile, int max_level, int step)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_Q_atm_prev, "[FIRE] FireCoupler: set_fire_grid() before the checkpoint");
    m_restarted = true;
    // The fire's step count, when the checkpoint has one; otherwise the level's
    if (m_params.advance_with_finer_level && ParallelDescriptor::IOProcessor()) {
        std::ifstream f(restart_chkfile + "/FireSteps");
        int n = 0;
        if (f >> n) { step = n; }
    }
    ParallelDescriptor::Bcast(&step, 1, ParallelDescriptor::IOProcessorNumber());
    m_num_steps = step;

    // Every level the checkpoint holds is searched, not only those of this
    // run's amr.max_level, so a restart onto fewer levels stops on the
    // mismatch instead of starting the fire without its state. The number of
    // levels is found on the I/O rank and broadcast.
    int chk_finest = -1;
    if (ParallelDescriptor::IOProcessor()) {
        while (amrex::FileExists(restart_chkfile + "/Level_" + std::to_string(chk_finest + 1))) { ++chk_finest; }
    }
    ParallelDescriptor::Bcast(&chk_finest, 1, ParallelDescriptor::IOProcessorNumber());
    const int search_level = std::max(max_level, chk_finest);

    // The engine first: it may check, naming its own fields, that the
    // checkpoint's fire grid sits on this level and region
    m_engine->read_checkpoint(restart_chkfile, search_level, step);

    // The lagged fluxes, on the level of the fire grid. A checkpoint without them
    // (written with no fire running): the buffers keep their zero, said once.
    // Decided on the I/O rank and broadcast, so every rank takes the same branch
    // into the collective reads below
    int chk_lev = -1;
    if (ParallelDescriptor::IOProcessor()) {
        for (int l = 0; l <= search_level; ++l) {
            if (amrex::FileExists(restart_chkfile + "/Level_" + std::to_string(l) + "/FireQAtmPrev_H")) {
                chk_lev = l;
                break;
            }
        }
    }
    ParallelDescriptor::Bcast(&chk_lev, 1, ParallelDescriptor::IOProcessorNumber());
    if (chk_lev < 0) {
        amrex::Print() << "[FIRE] Checkpoint has no lagged fire fluxes; the first restarted step injects none.\n";
        return;
    }
    // Whatever the engine: the fluxes belong to this run's fire grid, on its
    // level and over its region (an engine may have checked its own fields
    // already; this check holds whatever the engine)
    const Box chk_region = VisMF(MultiFabFileFullPrefix(chk_lev, restart_chkfile, "Level_", "FireQAtmPrev"))
                               .boxArray().minimalBox();
    if (const std::string why = checkpoint_mismatch(chk_lev, chk_region); !why.empty()) {
        amrex::Abort("[FIRE] The checkpoint " + restart_chkfile + " " + why);
    }
    for (const auto& [mf, name] : {std::pair<MultiFab*, const char*>{m_Q_atm_prev.get(), "FireQAtmPrev"},
                                   std::pair<MultiFab*, const char*>{m_Q_lat_atm_prev.get(), "FireQLatAtmPrev"}}) {
        if (mf == nullptr) { continue; }
        // decided on one rank and broadcast, so every rank takes the same
        // path into the collective read below
        const std::string header = restart_chkfile + "/Level_" + std::to_string(m_lev) + "/" + name + "_H";
        int has_field = 0;
        if (ParallelDescriptor::IOProcessor()) { has_field = amrex::FileExists(header) ? 1 : 0; }
        ParallelDescriptor::Bcast(&has_field, 1, ParallelDescriptor::IOProcessorNumber());
        if (has_field == 0) {
            amrex::Print() << "[FIRE] Checkpoint has no " << name << "; keeping the initialized values.\n";
            continue;
        }
        // Read on the boxes the checkpoint was written on and copy onto the level's: they differ
        // when level 0 was re-made on a restart with more ranks (allowed with erf.fire.region)
        MultiFab chk;
        VisMF::Read(chk, MultiFabFileFullPrefix(m_lev, restart_chkfile, "Level_", name));
        mf->setVal(0.0_rt);
        mf->ParallelCopy(chk, 0, 0, 1);
        // Only the valid cells are copied (a checkpoint may hold no ghost
        // columns), so refill the ghosts the way update_flux_buffer() does.
        fire_fill_boundary(*mf, m_geom_atm);
    }
}
