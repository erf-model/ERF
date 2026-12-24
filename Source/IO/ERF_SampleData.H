/**
 * \file ERF_SampleData.H
 */
#ifndef ERF_SAMPLEDATA_H
#define ERF_SAMPLEDATA_H

#include <fstream>
#include <memory>
#include <string>

#include <AMReX_ParmParse.H>
#include <AMReX_MultiFab.H>
#include <AMReX_RealVect.H>

#include <ERF_IndexDefines.H>
#include <ERF_DataStruct.H>

class LatLonMap;

/**
 * The value line and plane sampling write at cells covered by immersed terrain
 * (erf.sampling_covered_value)
 */
inline amrex::Real
sampling_covered_value ()
{
    amrex::Real value = amrex::Real(-9999.0);
    amrex::ParmParse pp("erf");
    pp.queryAdd("sampling_covered_value", value);
    return value;
}

/**
 * The number of levels that exist, counted from level 0: vars_new holds a slot for every
 * level up to amr.max_level, but the state of a level that has not been made is undefined
 */
inline int
sampling_num_levels (const amrex::Vector<amrex::Vector<amrex::MultiFab>>& vars_new)
{
    int nlev = 0;
    while (nlev < static_cast<int>(vars_new.size()) &&
           static_cast<int>(vars_new[nlev].size()) > Vars::cons &&
           vars_new[nlev][Vars::cons].ok()) {
        ++nlev;
    }
    return nlev;
}

struct LineSampler
{
    LineSampler ();

    /**
     * Sample the full-depth vertical column through each cell on level 0, with the
     * variables erf.sample_line writes: every conserved component, the cell-centered
     * velocities and the six stresses at cell centers.  Each column is written to its own
     * log, one row per sample: the time, then each variable over the column, bottom to top.
     *
     * @param[in] cells     a cell in each column; its k is ignored
     * @param[in] log_names the log file of each column
     * @param[in] domain    the level-0 domain
     */
    LineSampler (const amrex::Vector<amrex::IntVect>& cells,
                 const amrex::Vector<std::string>& log_names,
                 const amrex::Box& domain);

    /**
     * Sample single cells with every conserved component, as erf.sample_point does: each
     * point is written to its own log, one row per sample, the time and then each component.
     * A point given by a cell (erf.sample_point) is that cell of level 0.  A point given by
     * real coordinates (erf.sample_point_real, or erf.sample_point_latlon once placed) is a
     * line of one cell, sampled on the finest level that holds it; on a stretched or
     * terrain-fitted mesh its cell is found from the heights of its column, and with z_agl
     * its z is the height above the ground under it.
     *
     * @param[in] cells     the cell of each point given by indices, or empty
     * @param[in] points    the (x,y,z) of each point given by real coordinates, or empty
     * @param[in] log_names the log file of each point
     * @param[in] z_agl     whether the z of points are heights above the ground
     */
    LineSampler (const amrex::Vector<amrex::IntVect>& cells,
                 const amrex::Vector<amrex::RealVect>& points,
                 const amrex::Vector<std::string>& log_names,
                 bool z_agl);

    //! Open one log per line, appended to, on the I/O rank
    void
    open_logs (const amrex::Vector<std::string>& log_names);

    //! The variables that may be sampled, in the order they are stored and written
    static const amrex::Vector<std::string>&
    line_sampling_var_order ()
    {
        static const amrex::Vector<std::string> order = {
            "conserved", "z", "volfrac", "density", "x_velocity", "y_velocity", "z_velocity", "magvel", "theta",
            "qv", "qc", "pressure", "sgs_tke",
            "sgs_tau11", "sgs_tau12", "sgs_tau13", "sgs_tau22", "sgs_tau23", "sgs_tau33", "sgs_hfx3"};
        return order;
    }

    //! Replace "conserved" by one name per component of the conserved state, cons_0, cons_1, ...
    void
    expand_conserved (int ncons);

    void
    open_ascii_streams ();

    //! Whether the lines are given by latitude and longitude (erf.sample_line_lo/hi_latlon)
    [[nodiscard]] bool
    uses_latlon () const
    {
        return m_use_latlon;
    }

    /**
     * Turn the ends of the lines given by latitude and longitude into domain coordinates,
     * with the level-0 latitude/longitude map of the run, and check them.  A vertical line
     * gives one lat/lon at both ends.  The two ends of a horizontal line are in general not
     * on one row of cells: they must lie within one cell of each other across the line,
     * which is then sampled along the line of cells through its lo end.  Collective.
     */
    void
    resolve_latlon (const LatLonMap& latlon_map, const amrex::Geometry& geom0);

    //! Whether the sampler needs the ground under its lines (erf.sample_line_z_agl, or
    //! erf.sample_line_interp, which writes the samples below the ground as missing)
    [[nodiscard]] bool
    needs_ground () const
    {
        return m_use_real_bx && (m_z_agl || m_interp);
    }

    //! Abort unless the number of heights of line iline suits its ends (erf.sample_line_interp)
    void
    check_interp_heights (int iline) const;

    //! The requested heights of line iline (erf.sample_line_interp): erf.sample_line_npts evenly
    //! spaced from lo z to hi z for a vertical line, its one z for a horizontal line
    [[nodiscard]] amrex::Vector<amrex::Real>
    interp_heights (int iline) const;

    //! The samples of line iline, along its direction: its heights (vertical) or its columns (horizontal)
    [[nodiscard]] amrex::Box
    interp_sample_box (int iline, const amrex::Box& cols) const
    {
        if (m_dir[iline] != 2) { return cols; }
        amrex::IntVect lo(cols.smallEnd()); lo[2] = 0;
        amrex::IntVect hi(cols.smallEnd()); hi[2] = m_npts[iline] - 1;
        return amrex::Box(lo, hi);
    }

    /**
     * Components scomp .. scomp+ncomp-1 of src over the cells (or nodes) of bx, in the order of
     * a FArrayBox on bx, on the I/O rank, and on every rank with to_all.  Collective.
     */
    static amrex::Vector<amrex::Real>
    gather_box (const amrex::MultiFab& src, int scomp, int ncomp, const amrex::Box& bx, bool to_all);

    /**
     * Where the samples of a line with erf.sample_line_interp come from on one level, with the
     * grids that was found on
     */
    struct InterpPlan
    {
        amrex::BoxArray ba;                 //!< the grids of the level
        bool holds{false};                  //!< the level holds every cell the samples read
        amrex::Box cols;                    //!< the columns of the line on the level (k = the domain's bottom)
        amrex::Box cells;                   //!< the cells the samples read (empty if none)
        amrex::Vector<amrex::Real> zt;      //!< the height of each sample above sea level
        amrex::Vector<int> col, k0, k1;     //!< per sample: its column along the line, the cells it reads
        amrex::Vector<amrex::Real> w;       //!< the weight of k1
        amrex::Vector<char> missing;        //!< the sample is below the ground or above the top, or no fluid brackets it
    };

    /**
     * The samples of line iline on a level (erf.sample_line_interp).  Each sample is in a column of
     * cells of the level: the one that holds the line (vertical), or each one it crosses
     * (horizontal).  Its height is the requested one, above sea level or, with
     * erf.sample_line_z_agl, above the ground under the column.  The ground and the top of a
     * column are those of the level, the means of the four nodes under and over it, where the
     * level holds the column's bottom or top cell; elsewhere the ground is the level-0 ground,
     * bilinear at the column's center (a level that stops above the ground).  Its value is
     * linear in height between the two cell centers of the column that bracket it; between the
     * ground and the lowest cell center with fluid it is that cell's, and between the top cell
     * center and the top the top cell's.  A sample below the ground or above the top is
     * missing.  The level holds the line if it holds every cell the samples read; level 0
     * always does.  Collective: every rank gets the same plan.
     *
     * @param[in] z_nd     the nodal heights of the level, or nullptr (the top is then prob_hi)
     * @param[in] volfrac  the volume fraction of the level with immersed terrain, or nullptr
     * @param[in] ground   the ground of the level (z_nd, or the immersed terrain surface), or nullptr
     * @param[in] ground0  the ground of level 0, or nullptr (the ground is then prob_lo)
     */
    InterpPlan
    make_interp_plan (int iline, int lev, const amrex::Geometry& geom, const amrex::Geometry& geom0,
                      const amrex::MultiFab& z_cc, const amrex::MultiFab* z_nd,
                      const amrex::MultiFab* volfrac, const amrex::MultiFab* ground,
                      const amrex::MultiFab* ground0) const;

    //! The entry of level lev, or nullptr past the end
    static const amrex::MultiFab*
    level_ptr (const amrex::Vector<const amrex::MultiFab*>& v, int lev)
    {
        return lev < static_cast<int>(v.size()) ? v[lev] : nullptr;
    }

    //! make_interp_plan, kept until the grids of the level change
    const InterpPlan&
    cachedInterpPlan (int iline, int lev, const amrex::Geometry& geom, const amrex::Geometry& geom0,
                      const amrex::MultiFab& z_cc, const amrex::MultiFab* z_nd,
                      const amrex::MultiFab* volfrac, const amrex::MultiFab* ground,
                      const amrex::MultiFab* ground0);

    /**
     * The samples of an interpolated line from the variables data of its level, as a MultiFab of
     * one box (interp_sample_box) on the I/O rank.  z is the height of each sample above sea
     * level; a missing sample has volume fraction 0 and erf.sampling_covered_value elsewhere.
     * Collective.
     */
    amrex::MultiFab
    interp_line_data (int iline, const InterpPlan& plan, const amrex::MultiFab& data, int z_comp, int vf_comp) const;

    //! Whether the z of a line given by real coordinates is found from the heights of a
    //! column: on a stretched or terrain-fitted mesh, or for a height above ground
    [[nodiscard]] bool
    use_column_heights () const
    {
        return m_z_agl || SolverChoice::mesh_type != MeshType::ConstantDz;
    }

    /**
     * The heights of the faces of the column through cell (i,j) on a level, from the nodal
     * heights z_nd: the lower face of each cell, its upper face, and 1 where the level holds
     * the cell (0 where it does not).  Each is indexed from the bottom of the domain.
     */
    static amrex::Vector<amrex::Gpu::HostVector<amrex::Real>>
    column_face_heights (const amrex::MultiFab& z_nd, const amrex::Geometry& geom,
                         const amrex::IntVect& cell);

    /**
     * The height of the ground under cell (i,j) of level 0: the mean of the four nodes at the
     * bottom of its column in ground_nd, which is z_phys_nd or, with immersed terrain, the
     * terrain surface (ERF::station_ground)
     */
    static amrex::Real
    column_ground (const amrex::MultiFab& ground_nd, const amrex::Geometry& geom,
                   const amrex::IntVect& cell);

    //! The ground under line iline, found once: level 0 and the terrain do not change
    amrex::Real
    line_ground (int iline, const amrex::Geometry& geom0, const amrex::MultiFab* ground_nd);

    /**
     * lineIndexBox, found once per level and kept until the grids of the level change: the
     * mesh does not move, so only which cells the level holds can change
     */
    const amrex::Box&
    cachedLineIndexBox (int iline, int lev, const amrex::Geometry& geom,
                        const amrex::MultiFab& z_nd, amrex::Real ground);

    /**
     * The cells of a line given by real coordinates on a level, from the face heights of the
     * column through its first point.  A vertical line runs from the cell that holds the lower
     * z to the cell that holds the upper z (each clamped to the column); a horizontal line is
     * the row of cells at the level of cells that holds z in that column, so it follows the
     * terrain-fitted mesh.  With erf.sample_line_z_agl, ground is added to z.  The box is
     * empty if the level does not hold these cells of the column.
     */
    amrex::Box
    lineIndexBox (int iline, const amrex::Geometry& geom, const amrex::MultiFab& z_nd,
                  amrex::Real ground);

    //! The cells of a real box in x and y on a level, with k = 0: its k comes from heights
    static amrex::Box
    lineIndexBoxXY (const amrex::RealBox& rb, const amrex::Geometry& geom);

    amrex::Box
    getIndexBox (const amrex::RealBox& real_box,
                 const amrex::Geometry& geom);

    void
    write_coords (amrex::Vector<std::unique_ptr<amrex::MultiFab> >& z_phys_cc,
                  amrex::Vector<std::unique_ptr<amrex::MultiFab> >& z_phys_nd,
                  amrex::Vector<amrex::Geometry>& geom,
                  const amrex::MultiFab* ground_nd = nullptr,
                  const amrex::Vector<const amrex::MultiFab*>& ground_lev = {},
                  const amrex::Vector<const amrex::MultiFab*>& volfrac_lev = {});

    void
    get_sample_data (amrex::Vector<amrex::Geometry>& geom,
                     amrex::Vector<amrex::Vector<amrex::MultiFab>>& vars_new,
                     const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& tau_lev = {},
                     const amrex::Vector<amrex::MultiFab*>& hfx3_lev = {},
                     const amrex::Vector<int>& prognostic_tke_available = {},
                     const amrex::Vector<amrex::MultiFab*>& z_cc_lev = {},
                     const amrex::Vector<amrex::MultiFab*>& z_nd_lev = {},
                     const amrex::MultiFab* ground_nd = nullptr,
                     const amrex::Vector<const amrex::MultiFab*>& volfrac_lev = {},
                     const amrex::Vector<const amrex::MultiFab*>& ground_lev = {});

    void
    write_sample_data (amrex::Vector<double>& time,
                       amrex::Vector<int>& level_steps,
                       amrex::Vector<amrex::IntVect>& ref_ratio,
                       amrex::Vector<amrex::Geometry>& geom);

    //! One row per line in its log: the time, then each variable along the line
    void
    write_line_log (amrex::Vector<double>& time);

    void
    write_line_ascii (amrex::Vector<double>& time);

    void
    write_line_plotfile (amrex::Vector<double>& time,
                         amrex::Vector<int>& level_steps,
                         amrex::Vector<amrex::IntVect>& ref_ratio,
                         amrex::Vector<amrex::Geometry>& geom);

    amrex::Vector<int> m_dir;
    amrex::Vector<int> m_lev;
    amrex::Vector<amrex::Box> m_bnd_bx;
    amrex::Vector<amrex::RealBox> m_bnd_rbx;
    amrex::Vector<amrex::MultiFab> m_ls_mf;
    amrex::Vector<std::string> m_name;

    bool m_use_real_bx{false};
    bool m_use_latlon{false};   // erf.sample_line_lo/hi_latlon
    amrex::Vector<amrex::Real> m_latlon_lo, m_latlon_hi; // lat, long, z of each line's ends
    bool m_write_ascii{false};
    bool m_write_log{false};
    bool m_z_agl{false};   // erf.sample_line_z_agl
    bool m_interp{false};  // erf.sample_line_interp
    amrex::Vector<int> m_npts;   // erf.sample_line_npts: the heights of each vertical line (0 for a horizontal one)
    amrex::Real m_covered_value{sampling_covered_value()}; // erf.sampling_covered_value
    int  m_max_level{-1};  // finest level to sample; -1 for all
    int  m_ncons{-1};      // components "conserved" expands into; -1 until the first sample
    amrex::Vector<std::string> m_varnames {"magvel","theta"};
    amrex::Vector<std::unique_ptr<std::fstream> > m_datastream;
    amrex::Vector<std::unique_ptr<std::fstream> > m_logstream;

    // The ground under each line, and the cells of each line on each level with the grids
    // they were found on (lines given by real coordinates on a stretched or terrain-fitted mesh)
    amrex::Vector<amrex::Real> m_ground;
    amrex::Vector<amrex::Vector<amrex::Box>> m_box_cache;
    amrex::Vector<amrex::Vector<int>> m_box_cache_found;
    amrex::Vector<amrex::BoxArray> m_box_cache_ba;
    // The grids of each level when its line coordinates were last written (write_coords)
    amrex::Vector<amrex::BoxArray> m_zcc_ba;
    // The samples of each interpolated line on each level (erf.sample_line_interp)
    amrex::Vector<amrex::Vector<InterpPlan>> m_interp_plan;
};


struct PlaneSampler
{
    PlaneSampler ();

    // This must match what is in AMReX_MultiFabUtil.H
    amrex::Box
    getIndexBox (const amrex::RealBox& real_box,
                 const amrex::Geometry& geom);

    void
    get_sample_data (amrex::Vector<amrex::Geometry>& geom,
                     amrex::Vector<amrex::Vector<amrex::MultiFab>>& vars_new,
                     const amrex::Vector<std::unique_ptr<amrex::MultiFab>>& z_phys_cc,
                     const amrex::Vector<const amrex::MultiFab*>& volfrac_lev = {});

    void
    write_sample_data (amrex::Vector<double>& time,
                       amrex::Vector<int>& level_steps,
                       amrex::Vector<amrex::IntVect>& ref_ratio,
                       amrex::Vector<amrex::Geometry>& geom);

    int m_max_level = -1;
    amrex::Vector<int> m_dir;
    amrex::Vector<amrex::RealBox> m_bnd_rbx;
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> m_ps_mf;
    amrex::Vector<std::string> m_name;

    amrex::Vector<std::string> m_varnames {"magvel","theta"};
    amrex::Real m_covered_value{sampling_covered_value()}; // erf.sampling_covered_value
};
#endif
