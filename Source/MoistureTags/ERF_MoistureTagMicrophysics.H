#ifndef ERF_MOISTURE_TAG_MICROPHYSICS_H_
#define ERF_MOISTURE_TAG_MICROPHYSICS_H_

#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include "ERF_MoistureTagLayout.H"

/**
 * Helpers for moving the moisture tags (erf.moisture_tags) with the water inside a
 * microphysics scheme. The tags are mixing ratios in an Array4 t whose component
 * k * n_species + s holds species s of tag set k (the order of MoistureTagLayout).
 */

//! Most water species a scheme hands to moisture_tag_transfers
constexpr int moisture_tag_max_micro_species = 6;

/**
 * One tag set's water species at one cell while a set of transfers moves them
 * (moisture_tag_transfers): tr the tagged mixing ratios, f the tagged fractions at the start.
 * move(a, from, to) moves the tagged share of an amount a (a mixing ratio) of water from
 * species from to species to, or, when a is negative, of -a from to to from.
 */
struct MoistureTagMove
{
    amrex::Real* tr;
    const amrex::Real* f;

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void operator() (const amrex::Real a, const int from, const int to) const noexcept
    {
        if (a > amrex::Real(0)) {
            const amrex::Real d = a * f[from];
            tr[from] -= d;
            tr[to]   += d;
        } else if (a < amrex::Real(0)) {
            const amrex::Real d = -a * f[to];
            tr[to]   -= d;
            tr[from] += d;
        }
    }
};

/**
 * Move every tag set's share of a set of transfers between water species at one cell.
 *
 * The scheme's species are numbered 0 .. n-1 here; sp[m] is the tagged species (of the
 * layout) of scheme species m, or -1 if it is not tagged. q0[m] is the mixing ratio of
 * scheme species m when the transfers start. transfers(move) calls move(a, from, to)
 * (MoistureTagMove) for each transfer. Each tag set moves the tagged fraction, at the
 * start, of the species the water leaves.
 */
template <typename A, typename F>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
moisture_tag_transfers (const A& t, const int i, const int j, const int k,
                        const int n_tags, const int n_species,
                        const int* sp, const amrex::Real* q0, const int n, F&& transfers) noexcept
{
    for (int kk = 0; kk < n_tags; ++kk) {
        amrex::Real tr[moisture_tag_max_micro_species];
        amrex::Real f [moisture_tag_max_micro_species];
        for (int m = 0; m < n; ++m) {
            tr[m] = (sp[m] >= 0) ? t(i,j,k,kk*n_species+sp[m]) : amrex::Real(0);
            f[m]  = moisture_tag_share(tr[m], q0[m]);
        }
        transfers(MoistureTagMove{tr, f});
        for (int m = 0; m < n; ++m) {
            if (sp[m] >= 0) { t(i,j,k,kk*n_species+sp[m]) = tr[m]; }
        }
    }
}

/**
 * Move the tags of one falling species down a column (cells klo .. khi of column i, j) with
 * a sedimentation that gives no face fluxes of its own (a semi-Lagrangian one, say).
 *
 * m_old(k) and m_new(k) are the species' mass per unit area in cell k (rho q dz) before and
 * after the sedimentation, and w(k) = rho dz turns a tag's mixing ratio into the same units.
 * The amount D_f that crossed face f (the bottom face of cell f) downward is what the cells
 * from f up lost. It is taken from the bottom of the column above the face, cell f first,
 * then f+1, and so on, and carries the tagged fraction of each cell it comes from: the
 * water nearest the face falls through it first. So the tags stay non-negative, and where
 * they label all of the species they add up to it after the fall. The tagged amount that
 * crossed each face is added to sed(i,j,f, sed_comp + kk * sed_stride) for tag set kk.
 */
template <typename A, typename S, typename MO, typename MN, typename W>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
moisture_tag_sediment_column (const A& t, const int i, const int j, const int klo, const int khi,
                              const int n_tags, const int n_species, const int sp,
                              MO&& m_old, MN&& m_new, W&& w,
                              const S& sed, const int sed_comp, const int sed_stride) noexcept
{
    if (sp < 0) { return; }

    // The amount through the bottom face: all the column lost
    amrex::Real d_klo = amrex::Real(0);
    for (int k = klo; k <= khi; ++k) { d_klo += m_old(k) - m_new(k); }

    for (int kk = 0; kk < n_tags; ++kk) {
        const int c = kk * n_species + sp;

        // The tagged amount through face f, from the old (not yet updated) cells f and up
        auto tagged_through = [&] (const int f, const amrex::Real d) noexcept -> amrex::Real
        {
            amrex::Real left = d;
            amrex::Real g = amrex::Real(0);
            for (int m = f; m <= khi && left > amrex::Real(0); ++m) {
                const amrex::Real mo = amrex::max(m_old(m), amrex::Real(0));
                const amrex::Real take = amrex::min(left, mo);
                g    += take * moisture_tag_share(t(i,j,m,c) * w(m), mo);
                left -= take;
            }
            return g;
        };

        // From the bottom up: cell k changes by what comes in through its top face less
        // what leaves through its bottom one, both found while the cells above are old
        amrex::Real d_lo = d_klo;
        amrex::Real g_lo = tagged_through(klo, amrex::max(d_lo, amrex::Real(0)));
        for (int k = klo; k <= khi; ++k) {
            const amrex::Real d_hi = d_lo - (m_old(k) - m_new(k));
            const amrex::Real g_hi = (k < khi) ? tagged_through(k+1, amrex::max(d_hi, amrex::Real(0)))
                                               : amrex::Real(0);
            sed(i,j,k,sed_comp + kk*sed_stride) += g_lo;
            const amrex::Real wk = w(k);
            if (wk > amrex::Real(0)) { t(i,j,k,c) += (g_hi - g_lo) / wk; }
            d_lo = d_hi;
            g_lo = g_hi;
        }
    }
}

#endif
