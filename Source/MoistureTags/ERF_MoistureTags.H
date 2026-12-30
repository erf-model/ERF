#ifndef ERF_MOISTURE_TAGS_H_
#define ERF_MOISTURE_TAGS_H_

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_RealBox.H>
#include <AMReX_Vector.H>

#include <memory>
#include <string>

#include "ERF_DataStruct.H"
#include "ERF_MoistureTagLayout.H"

/**
 * Moisture tags: water tagged by where it came from (erf.moisture_tags), after the water
 * vapor tracers of WRF-WVT (Insua-Costa and Miguez-Macho, Earth Syst. Dynam. 9, 2018).
 *
 * Each tag set carries one tagged copy of every water species of the moisture scheme. A
 * label is given to water in three ways: all the water at the start (initial), the water
 * that comes in through the lateral boundaries (boundary_inflow), and the water inside a
 * set of boxes (source_boxes), which takes the label at every step; inside sink_boxes the
 * label is removed. Everything else moves the tags with their water species: advection
 * with the species' face flux times the tagged fraction of the upwind cell, diffusion as
 * the species, and the transfers of the microphysics between species with the tagged
 * fraction of the species each draws on (in the schemes themselves, e.g. Kessler).
 *
 * The tags partition the water: in each cell the tags of a species add up to at most the
 * species, and the rest is untagged. A box that gives water one label takes it from the
 * others.
 */
class MoistureTags
{
public:
    //! The tag sets requested in the inputs (erf.moisture_tags.names), or null when there are none
    static std::unique_ptr<MoistureTags> create_from_inputs ();

    //! Number of tag sets
    [[nodiscard]] int n_tags () const { return static_cast<int>(m_tags.size()); }

    //! Name of tag set k
    [[nodiscard]] const std::string& name (int k) const { return m_tags[k].name; }

    /**
     * Place the tags in the conserved state, after component first_comp - 1, and tag every
     * water species of the moisture map mi that is a mass mixing ratio.
     */
    MoistureTagLayout make_layout (const MoistureComponentIndices& mi, int first_comp);

    //! The layout made by make_layout
    [[nodiscard]] const MoistureTagLayout& layout () const { return m_layout; }

    //! Stop on a setup the tags do not support yet
    void check_supported (const SolverChoice& sc) const;

    /**
     * Note the moisture model, which decides the surface precipitation accumulations each
     * tag set gets a share of (those the scheme keeps itself: rain for Kessler; rain, snow,
     * graupel and precip for WSM6).
     */
    void set_moisture_model (MoistureType a_type);

    //! The surface accumulations (MoistureTagAccum) each tag set gets a share of
    [[nodiscard]] const amrex::Vector<int>& accum_kinds () const { return m_accum_kinds; }

    //! Stop on surface layers the tags do not support: zlo whether there is one, other whether
    //! any other face has one
    void check_surface_layers (bool zlo, bool other) const;

    //! The tag set that labels the water coming in through the lateral boundaries, or -1
    [[nodiscard]] int boundary_tag () const { return m_boundary_tag; }

    /**
     * Width, in level-0 cells, of the band along the non-periodic lateral boundaries whose
     * water takes the boundary tag at every step (the relaxation zone of a real-data run).
     * Set from erf.moisture_tags.<name>.boundary_width, or from default_width when that is
     * not given.
     */
    void set_boundary_width (int default_width);

    //! Write the tag sets, one per line, to the log
    void print_summary () const;

    /**
     * Tags of a fresh start, once the water of the level is set: the initial tag takes all
     * the water, the others none, then the sources and sinks apply.
     */
    void initialize (amrex::MultiFab& cons, const amrex::Geometry& geom,
                     const amrex::Geometry& geom0, const amrex::MultiFab* z_cc) const;

    //! Label the water of the boundary band and the source boxes, unlabel the sink boxes
    void apply_sources_and_sinks (amrex::MultiFab& cons, const amrex::Geometry& geom,
                                  const amrex::Geometry& geom0, const amrex::MultiFab* z_cc) const;

    //! Whether any tag set labels the water evaporated from the surface
    [[nodiscard]] bool has_surface_source () const { return !m_surface_regions.empty(); }

    /**
     * Split the water vapor flux through the bottom surface, component 0 of the face
     * fluxes q1fx3 (as the surface layer writes it), between the tag sets: component 1+k
     * gets tag set k's share. An upward flux (evaporation) goes to the tag set whose surface
     * region holds the column, if any; a downward flux (dew) takes from each tag set its
     * share of the vapor of the lowest cell. lmask (1 over land, 0 over water) is on the
     * 2D layout of the level, box for box with cons; it may be null when no tag set needs it.
     */
    void split_surface_moisture_flux (amrex::MultiFab& q1fx3, const amrex::MultiFab& cons,
                                      const amrex::iMultiFab* lmask,
                                      const amrex::Geometry& geom) const;

    /**
     * Names of the tag variables that can be plotted: the mixing ratios tr_<species>_<tag>,
     * then the shares of the surface accumulations tr_<kind>_accum_<tag> (accum_kinds)
     */
    [[nodiscard]] amrex::Vector<std::string> plot_var_names () const;

    /**
     * Whether a_name is the plot name of a tag set's share of a surface accumulation
     * (tr_<kind>_accum_<tag>); if so, which (a_kind, MoistureTagAccum) and whose (a_tag)
     */
    bool accum_plot_var (const std::string& a_name, int& a_kind, int& a_tag) const;

    //! Fill component dcomp of dst with the tag mixing ratio a_name; false if it is not one
    bool fill_plot_var (const std::string& a_name, const amrex::MultiFab& cons,
                        amrex::MultiFab& dst, int dcomp) const;

    //! Record the tag sets in a checkpoint
    void write_checkpoint_layout (const std::string& checkpoint_dir) const;

    //! Stop unless the checkpoint was written with the same tag sets as tags (null: none)
    static void check_checkpoint_layout (const std::string& checkpoint_dir, const MoistureTags* tags);

private:
    struct TagSet {
        std::string name;
        bool initial = false;
        bool boundary_inflow = false;
        int boundary_width = -1;
        amrex::Vector<amrex::RealBox> source_boxes;
        amrex::Vector<amrex::RealBox> sink_boxes;
        // The surface whose evaporation takes this tag: none, all, land or water, within
        // surface_boxes (x and y only) when they are given
        int surface = 0;
        amrex::Vector<amrex::RealBox> surface_boxes;
    };

public:
    //! Which surface columns a tag set's evaporation comes from (held in device kernels)
    struct SurfaceRegion {
        int tag = -1;
        int kind = 0;               // MoistureTags::surface_all, _land or _water
        bool box = false;           // limited to [lo, hi] in x and y
        amrex::Real lo[2] = {0,0};
        amrex::Real hi[2] = {0,0};
    };
    static constexpr int surface_none  = 0;
    static constexpr int surface_all   = 1;
    static constexpr int surface_land  = 2;
    static constexpr int surface_water = 3;

private:
    amrex::Gpu::DeviceVector<SurfaceRegion> m_surface_regions;
    bool m_surface_needs_lmask = false;

    amrex::Vector<TagSet> m_tags;
    int m_initial_tag  = -1;
    int m_boundary_tag = -1;
    int m_boundary_width = 0;

    MoistureTagLayout m_layout;
    amrex::Vector<std::string> m_species_names;
    amrex::Vector<int> m_accum_kinds;
};

/**
 * Keep each tag within its water species: clip it to [0, q], and scale the tags of a
 * species down where together they exceed it.
 */
void LimitMoistureTags (amrex::MultiFab& cons, const MoistureTagLayout& layout);

#endif
