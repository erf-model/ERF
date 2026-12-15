#ifndef ERF_RADIATION_INTERFACE_H
#define ERF_RADIATION_INTERFACE_H

#include <memory>
#include <iostream>

#include <AMReX_BoxArray.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>

// True when every box of ba spans dom in z. The radiation column sweeps need a whole column
// inside ONE box, so this tests each box rather than the level's bounding box: a level with a
// full-column box and a box aloft elsewhere has a bounding box reaching both domain ends while
// not every box holds a column. The one definition of the test, shared by every radiation model
// and by ERF::rad_level_needs_interpolation, so they cannot disagree about a level.
inline bool
rad_boxes_span_column (const amrex::BoxArray& ba, const amrex::Box& dom)
{
    for (int ib = 0; ib < ba.size(); ++ib) {
        if (ba[ib].smallEnd(2) != dom.smallEnd(2) || ba[ib].bigEnd(2) != dom.bigEnd(2)) {
            return false;
        }
    }
    return true;
}

// True when every box of ba starts at the bottom of dom in z. On such a level each column of
// the level's 2D surface fields lies in exactly one box, so a surface balance can run there
// even when the boxes stop below the top (a shallow nest); boxes stacked in z would give the
// same column twice.
inline bool
rad_boxes_on_ground (const amrex::BoxArray& ba, const amrex::Box& dom)
{
    for (int ib = 0; ib < ba.size(); ++ib) {
        if (ba[ib].smallEnd(2) != dom.smallEnd(2)) {
            return false;
        }
    }
    return true;
}

// Basic interface class for wrapping different radiation models
/**
 * Subgrid clouds of a PBL scheme for radiation: a MultiFab on the grids of cons holding the
 * cloud fraction and the grid-mean cloud liquid and ice as specific contents (kg/kg of
 * moist air, as MYNN-EDMF carries them).
 */
struct SubgridClouds
{
    const amrex::MultiFab* mf = nullptr;
    int cf_comp = -1;
    int qc_comp = -1;
    int qi_comp = -1;

    [[nodiscard]] bool active () const { return mf != nullptr; }
};

/**
 * Merge the subgrid clouds into the grid-scale ones as WRF's radiation driver does with
 * icloud_bl > 0: the subgrid liquid (ice) is added where the grid holds almost none
 * (qc < 1e-6, qi < 1e-8) and the subgrid cloud fraction exceeds 1e-3.  qv, qc, qi are
 * mixing ratios; the subgrid contents are specific and are converted.  Returns whether the
 * subgrid clouds are present here.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool merge_subgrid_cloud (amrex::Real qv, amrex::Real& qc, amrex::Real& qi,
                          amrex::Real cf_bl, amrex::Real qc_bl, amrex::Real qi_bl) noexcept
{
    if (cf_bl <= amrex::Real(0.001)) { return false; }
    const amrex::Real sqv   = qv/(amrex::Real(1.) + qv);
    const amrex::Real to_mr = amrex::Real(1.)/(amrex::Real(1.) - sqv);
    if (qc < amrex::Real(1.e-6)) { qc += amrex::max(qc_bl, amrex::Real(0.))*to_mr; }
    if (qi < amrex::Real(1.e-8)) { qi += amrex::max(qi_bl, amrex::Real(0.))*to_mr; }
    return true;
}

class IRadiation
{
public:
    virtual ~IRadiation () = default;

    virtual
    void
    Init (const amrex::Geometry& geom,
          const amrex::BoxArray& ba,
          amrex::MultiFab* cons_in) = 0;

    virtual
    void
    Run (int& level,
         int& step,
         double& time,
         const double& dt,
         const amrex::BoxArray& ba,
         amrex::Geometry& geom,
         amrex::MultiFab* cons_in,
         amrex::iMultiFab* lmask,
         amrex::MultiFab*  t_surf,
         const amrex::Vector<const amrex::MultiFab*>& lsm_input_ptrs,
         const amrex::Vector<amrex::MultiFab*>& lsm_output_ptrs,
         amrex::MultiFab* qheating_rates,
         amrex::MultiFab* rad_fluxes,
         amrex::MultiFab* z_phys,
         amrex::MultiFab* z_sfc,
         amrex::MultiFab* lat,
         amrex::MultiFab* lon,
         const bool force_update,
         amrex::Real& declin,
         amrex::Real& calday) = 0;

    /**
     * @brief Hand the radiation the subgrid clouds a PBL scheme diagnoses (WRF's
     *        icloud_bl), or none (a default SubgridClouds).  Models that do not use
     *        clouds ignore it.
     */
    virtual void set_subgrid_clouds (const SubgridClouds& clouds) { m_subgrid_clouds = clouds; }

    /**
     * @brief Reports whether the last radiation call updated its outputs.
     * @return True when the radiation kernel wrote output fields.
     */
    virtual bool radiation_updated () const { return true; }

    /**
     * @brief Hands the model a subgrid cloud fraction for the next Run, or nullptr when
     *        there is none for the current grids. Only RRTMGP uses it.
     */
    virtual void set_subgrid_cloud_fraction (const amrex::MultiFab* /*cldfrac*/) {}

    virtual
    void
    WriteDataLog (const double& time) = 0;

    // Get names input varnames for lsm
    virtual
    amrex::Vector<std::string>
    get_lsm_input_varnames ()
    {
        amrex::Vector<std::string> empty = {" "};
        return empty;
    }

    // Get names output varnames for lsm
    virtual
    amrex::Vector<std::string>
    get_lsm_output_varnames ()
    {
        amrex::Vector<std::string> empty = {" "};
        return empty;
    }

    void
    setupDataLog ()
    {
        amrex::ParmParse pp("erf.rad");
        if (pp.contains("datalog")) {
            pp.queryAdd("datalog", datalogname);

            setRecordDataInfo(datalogname);
        }
    }

    void
    setDataLogFrequency (const int nstep) {
        datalog_int = nstep;
    }

    bool
    hasDatalog () { return (datalog != nullptr && datalog->good()); }

protected:
    std::unique_ptr<std::fstream> datalog = nullptr;
    std::string datalogname;

    int datalog_int = -1; // datalog frequency in steps

    // Subgrid clouds of the PBL scheme, if any (set_subgrid_clouds)
    SubgridClouds m_subgrid_clouds;

    // Formatting of the datalog columns, shared by every radiation model
    static constexpr int datalog_width          = 14;
    static constexpr int datalog_precision      = 9;
    static constexpr int datalog_time_precision = 13;

private:
    void
    setRecordDataInfo (const std::string& filename)
    {
        datalog = std::make_unique<std::fstream>();
        if (amrex::ParallelDescriptor::IOProcessor())
        {
            datalog->open(filename.c_str(),std::ios::out|std::ios::app);
            if (!datalog->good()) {
                amrex::FileOpenFailed(filename);
            }
            datalogname = filename;
        }
        amrex::ParallelDescriptor::Barrier("ERF::Radiation::setRecordDataInfo");
    }
};

#endif
