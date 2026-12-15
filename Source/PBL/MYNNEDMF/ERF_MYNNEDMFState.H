#ifndef ERF_MYNNEDMF_STATE_H_
#define ERF_MYNNEDMF_STATE_H_

/**
 * Per-level state of the native MYNN-EDMF scheme: the fields WRF keeps between steps
 * (el_pbl, sh3d, sm3d, tsq, qsq, cov, qc_bl, qi_bl, cldfra_bl), the column diagnostics
 * (pblh, kpbl, the plume summary) and the runtime options.
 *
 * Storage is defined on the first call and again whenever the grids change, carrying the
 * state over where the grids overlap; a column with no state yet is initialized (WRF's
 * initflag) from the TKE ERF carries.  The state is checkpointed.
 */

#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_String.H>

#include "ERF_MYNNEDMFColumn.H"

namespace mynnedmf {

/** Components of the 3-D state */
struct StateComp {
    enum { el = 0, sh, sm, tsq, qsq, cov, qc_bl, qi_bl, cldfra_bl, NumComps };
};

/** Components of the 2-D column diagnostics */
struct ColumnComp {
    // initialized: 1 once the column has been initialized (WRF's initflag), 0 before
    enum { pblh = 0, kpbl, rmol, maxmf, ktop, ztop, maxwidth, initialized, NumComps };
};

/** Components of the optional 3-D diagnostics */
struct DiagComp {
    // uw, vw, wthl, wqv: the column solve's fluxes on the bottom face of each cell
    // (tendency coupling; -999 with diffusivity coupling)
    enum { exch_m = 0, exch_h, edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_qc,
           uw, vw, wthl, wqv, NumComps };
};

class MYNNEDMFState
{
public:
    MYNNEDMFState (int lev, SatMethod sat_method)
        : m_lev(lev)
    {
        amrex::ParmParse pp("erf.mynnedmf");

        // ERF's saturation correlation and similarity functions by default, so that the
        // scheme agrees with the microphysics; "wrf" keeps WRF's own fits
        std::string thermo = "erf";
        pp.query("thermo", thermo);
        thermo = amrex::toLower(thermo);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(thermo == "erf" || thermo == "wrf",
                                         "erf.mynnedmf.thermo must be erf or wrf");
        m_const.thermo = (thermo == "wrf") ? MYNNThermo::WRF : MYNNThermo::ERF;
        m_const.sat_method = sat_method;
        if (m_const.thermo == MYNNThermo::ERF) { m_const.use_erf_values(); }
        // ERF's domains are often shallower than the troposphere (BOMEX: 4 km)
        m_const.wrf_tropopause_fallback = false;

        pp.query("closure",    m_opt.closure);
        pp.query("mixlength",  m_opt.mixlength);
        pp.query("cloudpdf",   m_opt.cloudpdf);
        pp.query("edmf",       m_opt.edmf);
        pp.query("edmf_mom",   m_opt.edmf_mom);
        pp.query("edmf_tke",   m_opt.edmf_tke);
        // ERF mixes the number concentrations by default (WRF's default, 0, leaves them
        // unmixed; with tendency coupling ERF would not mix them either)
        m_opt.mixscalars = 1;
        pp.query("mixscalars", m_opt.mixscalars);
        pp.query("mix_tracers", m_mix_tracers);
        pp.query("cloudmix",   m_opt.cloudmix);
        pp.query("mixqt",      m_opt.mixqt);
        pp.query("icloud_bl",  m_opt.icloud_bl);
        pp.query("topdown",    m_opt.topdown);
        pp.query("scaleaware", m_opt.scaleaware);
        pp.query("max_columns_per_chunk", m_max_columns_per_chunk);
        pp.query("diagnostics", m_with_diagnostics);
        pp.query("v", m_verbose);

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_opt.closure == amrex::Real(2.5) ||
                                         m_opt.closure == amrex::Real(2.6) ||
                                         m_opt.closure == amrex::Real(3.0),
                                         "erf.mynnedmf.closure must be 2.5, 2.6 or 3.0");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_opt.mixlength >= 0 && m_opt.mixlength <= 2,
                                         "erf.mynnedmf.mixlength must be 0, 1 or 2");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_opt.cloudpdf >= -2 && m_opt.cloudpdf <= 2,
                                         "erf.mynnedmf.cloudpdf must be between -2 and 2");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_opt.edmf == 0 || m_opt.edmf == 1,
                                         "erf.mynnedmf.edmf must be 0 or 1 (DMP mass flux)");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_max_columns_per_chunk > 0,
                                         "erf.mynnedmf.max_columns_per_chunk must be positive");
    }

    /**
     * Define the storage on the grids of cons (whose boxes must span the column).  When
     * the grids change (regrid, load balancing) the state is carried over wherever the old
     * and new grids overlap; the columns outside the old grids are marked for
     * initialization (ColumnComp::initialized = 0), which run_columns does column by
     * column, from the TKE ERF has interpolated there.
     */
    void ensure_storage (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm)
    {
        if (m_state.ok() && m_state.boxArray() == ba && m_state.DistributionMap() == dm) {
            return;
        }
        amrex::MultiFab state(ba, dm, StateComp::NumComps, 0);
        amrex::BoxList bl2d = ba.boxList();
        for (auto& b : bl2d) { b.setRange(2, 0); }
        amrex::MultiFab columns(amrex::BoxArray(std::move(bl2d)), dm, ColumnComp::NumComps, 0);
        amrex::MultiFab exch(ba, dm, 2, 0);
        state.setVal(0.0);
        columns.setVal(0.0);
        exch.setVal(0.0);
        if (m_state.ok()) {
            state.ParallelCopy(m_state, 0, 0, StateComp::NumComps);
            columns.ParallelCopy(m_columns, 0, 0, ColumnComp::NumComps);
            exch.ParallelCopy(m_exch, 0, 0, 2);
        }
        m_state   = std::move(state);
        m_columns = std::move(columns);
        m_exch    = std::move(exch);
        if (m_with_diagnostics) {
            m_diag.define(ba, dm, DiagComp::NumComps, 0);
            m_diag.setVal(0.0);
        }
    }

    /** Drop the state (ERF::ClearLevel): a level made again starts afresh */
    void clear ()
    {
        m_state.clear();
        m_columns.clear();
        m_exch.clear();
        m_diag.clear();
    }

    /** Whether there is a state (worth checkpointing and plotting) */
    [[nodiscard]] bool initialized () const { return m_state.ok(); }

    /**
     * Restore the state from a checkpoint onto the grids of cons (ba, dm); the columns
     * then continue from it instead of being initialized afresh
     */
    void restore (const amrex::BoxArray& ba, const amrex::DistributionMapping& dm,
                  const amrex::MultiFab& state_chk, const amrex::MultiFab& columns_chk)
    {
        // Checkpoints written before the initialized flag carry one component fewer;
        // every column in them had been initialized
        const bool has_flag = columns_chk.nComp() == ColumnComp::NumComps;
        AMREX_ALWAYS_ASSERT(state_chk.nComp() == StateComp::NumComps &&
                            (has_flag || columns_chk.nComp() == ColumnComp::NumComps - 1));
        clear();
        ensure_storage(ba, dm);
        m_state.ParallelCopy(state_chk, 0, 0, StateComp::NumComps);
        m_columns.ParallelCopy(columns_chk, 0, 0, columns_chk.nComp());
        if (!has_flag) { m_columns.setVal(1.0, ColumnComp::initialized, 1); }
    }

    [[nodiscard]] int level () const { return m_lev; }
    [[nodiscard]] const MYNNOptions& options () const { return m_opt; }
    [[nodiscard]] const MYNNConstants& constants () const { return m_const; }
    [[nodiscard]] int max_columns_per_chunk () const { return m_max_columns_per_chunk; }
    [[nodiscard]] bool with_diagnostics () const { return m_with_diagnostics; }
    [[nodiscard]] int verbose () const { return m_verbose; }
    [[nodiscard]] bool mix_tracers () const { return m_mix_tracers; }

    amrex::MultiFab& state () { return m_state; }
    amrex::MultiFab& columns () { return m_columns; }
    amrex::MultiFab* diagnostics () { return m_with_diagnostics ? &m_diag : nullptr; }

    /**
     * The scheme's eddy diffusivities rho K_m (comp 0) and rho K_h (comp 1) on cells, as
     * ERF's eddyDiffs holds them; with tendency coupling the host's vertical ones are zero,
     * so the plotfile reads these instead
     */
    amrex::MultiFab& vertical_exchange () { return m_exch; }

    int m_lev;
    MYNNOptions m_opt;
    MYNNConstants m_const;
#ifdef AMREX_USE_GPU
    int m_max_columns_per_chunk = 4096;   // ~100 kB of scratch per column at nz = 100
#else
    int m_max_columns_per_chunk = 256;    // per OpenMP thread
#endif
    bool m_with_diagnostics = false;
    int m_verbose = 0;
    bool m_mix_tracers = true;

    amrex::MultiFab m_state;
    amrex::MultiFab m_columns;
    amrex::MultiFab m_diag;
    amrex::MultiFab m_exch;
};

} // namespace mynnedmf

#endif
