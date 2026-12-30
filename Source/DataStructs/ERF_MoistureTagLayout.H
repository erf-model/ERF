#ifndef ERF_MOISTURE_TAG_LAYOUT_H_
#define ERF_MOISTURE_TAG_LAYOUT_H_

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Extension.H>

#include "ERF_IndexDefines.H"

/**
 * Where the moisture tags (water tagged by source region, erf.moisture_tags) sit in the
 * conserved state.
 *
 * A tag set is one copy of each tagged water species (the mass mixing ratios of the
 * moisture scheme, not its number concentrations). The tag sets follow the microphysics
 * components, set after set:
 *
 *     RhoQ1_comp ... (water species, non-water species) | set 0: s_0 .. s_{n-1} | set 1: ...
 *
 * Tag component tag_comp(k,s) holds rho times the part of the water species
 * parent_comp[s] that carries the label of tag set k. The layout is captured by value in
 * device kernels, so it holds no pointers.
 */
struct MoistureTagLayout
{
    //! Number of tag sets (0 when tagging is off)
    int n_tags = 0;
    //! Number of tagged water species in each set
    int n_species = 0;
    //! Conserved component of tag set 0, species 0
    int first_comp = -1;
    //! Conserved component of each tagged water species
    int parent_comp[NMOIST_max] = {};

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool active () const noexcept { return n_tags > 0; }

    //! Number of conserved components the tags take
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int n_comps () const noexcept { return n_tags * n_species; }

    //! Conserved component of species s in tag set k
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int tag_comp (int k, int s) const noexcept { return first_comp + k * n_species + s; }

    //! Whether conserved component n is a tag
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool is_tag (int n) const noexcept { return n_tags > 0 && n >= first_comp && n < first_comp + n_comps(); }

    //! The tagged species whose conserved component is comp, or -1 if it is not tagged
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int species_of (int comp) const noexcept
    {
        for (int s = 0; s < n_species; ++s) { if (parent_comp[s] == comp) { return s; } }
        return -1;
    }
};

/**
 * The surface precipitation a tag set accumulates, as the scheme's own accumulators do:
 * the rain, the snow and the graupel that reached the ground, and everything that did
 * (precip, cloud ice included where the scheme lets it fall).
 */
namespace MoistureTagAccum {
    enum { rain = 0, snow, graupel, precip, NumKinds };
}

/**
 * The fraction of a water species that carries a tag, from the cell's tagged and total
 * mixing ratios: tr / q limited to [0, 1], or -1 when q is not positive and the cell
 * cannot say.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
moisture_tag_fraction (const amrex::Real tr, const amrex::Real q) noexcept
{
    if (!(q > amrex::Real(0))) { return amrex::Real(-1); }
    const amrex::Real r = tr / q;
    return (r < amrex::Real(0)) ? amrex::Real(0) : ((r > amrex::Real(1)) ? amrex::Real(1) : r);
}

/**
 * The share of a microphysical transfer out of a water species that a tag takes: the
 * tagged fraction of the species (moisture_tag_fraction), or 0 where the species has no
 * water (then the transfer is 0 as well).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
moisture_tag_share (const amrex::Real tr, const amrex::Real q) noexcept
{
    const amrex::Real r = moisture_tag_fraction(tr, q);
    return (r < amrex::Real(0)) ? amrex::Real(0) : r;
}

/**
 * Keep the tags of one water species within it at one cell: clip each to [0, q], and scale
 * them down where together they exceed q. The tags are mixing ratios in t, tag set k of the
 * species at component k * n_species + s (the order of MoistureTagLayout).
 */
template <typename A>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
moisture_tag_limit_cell (const A& t, const int i, const int j, const int k,
                         const int n_tags, const int n_species, const int s,
                         const amrex::Real q) noexcept
{
    const amrex::Real qq = (q > amrex::Real(0)) ? q : amrex::Real(0);
    amrex::Real sum = amrex::Real(0);
    for (int kk = 0; kk < n_tags; ++kk) {
        amrex::Real& v = t(i,j,k,kk*n_species+s);
        v = (v < amrex::Real(0)) ? amrex::Real(0) : ((v > qq) ? qq : v);
        sum += v;
    }
    if (sum > qq) {
        const amrex::Real scale = qq / sum;
        for (int kk = 0; kk < n_tags; ++kk) { t(i,j,k,kk*n_species+s) *= scale; }
    }
}

#endif
