#ifndef ERF_MOISTURE_TAG_INTERP_H_
#define ERF_MOISTURE_TAG_INTERP_H_

#include <AMReX_MultiFab.H>
#include <AMReX_IntVect.H>

#include <memory>

#include "ERF_MoistureTagLayout.H"

/**
 * Coarse-to-fine filling of the moisture tags in ratio form.
 *
 * Interpolating each tag as a scalar of its own, with slopes limited component by
 * component (and the water vapor filled as a perturbation from the base state), leaves the
 * fine tags of a species adding up to something other than the fine species. Instead the
 * tagged fractions r = tag / q of each coarse cell are kept before the interpolation, and
 * after it every fine cell the interpolation filled takes tag = q * r of the coarse cell
 * over it, with q the fine water species however it was filled. The tags then stay within
 * [0, q], tags that label all of a species add up to it exactly, and a tag is conserved
 * wherever its species is.
 *
 * Used around the interpolation of the conserved components [scomp, scomp+ncomp): call
 * save() on the coarse patch before the interpolation changes it (in the pre-interpolation
 * hook, first), and apply() on the fine patch once its water species are final.
 */
class MoistureTagInterp
{
public:
    MoistureTagInterp (const MoistureTagLayout& layout, int scomp, int ncomp,
                       const amrex::IntVect& ratio);

    //! Whether the components hold tags to fill (each with its water species)
    [[nodiscard]] bool active () const { return m_active; }

    //! Whether conserved component n is one of the tags filled here
    [[nodiscard]] bool fills (int n) const;

    //! Keep the tagged fractions of the coarse patch (components from scomp, as stored)
    void save (const amrex::MultiFab& crse_patch);

    //! Set the tags of the fine patch, in its boxes grown by ng and cut by region
    void apply (amrex::MultiFab& fine_patch, const amrex::IntVect& ng, const amrex::Box& region);

private:
    MoistureTagLayout m_layout;
    int m_scomp;
    int m_ncomp;
    amrex::IntVect m_ratio;
    bool m_active = false;
    std::unique_ptr<amrex::MultiFab> m_crse_ratio;
};

#endif
