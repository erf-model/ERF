#ifndef ERF_ACTIVE_COLUMNS_H_
#define ERF_ACTIVE_COLUMNS_H_

#include <AMReX_Box.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_Scan.H>

#include <limits>

/**
 * A list of the cells of a box that need work, for launching several kernels over them.
 *
 * Worth it when the kernels are expensive and few cells need them. find makes the list, in the
 * order of the box, and ParallelFor launches one thread for each cell on it. The list does not
 * follow later changes to the state.
 */
class ActiveCells
{
public:
    /**
     * \param[in] box       cells to consider
     * \param[in] is_active device callable (int i, int j, int k) -> bool; called twice per cell
     *                      on a GPU, so it should only look up or compare a few values
     *
     * On a GPU this waits for the kernels launched before it, to get the length of the list.
     */
    template <typename P>
    void find (const amrex::Box& box, P const& is_active)
    {
        m_nactive = 0;
        if (box.isEmpty()) { return; }

        const int ilo = m_ilo = box.smallEnd(0);
        const int jlo = m_jlo = box.smallEnd(1);
        const int klo = m_klo = box.smallEnd(2);
        m_nx = box.length(0);
        m_ny = box.length(1);
        AMREX_ASSERT(box.numPts() <= amrex::Long(std::numeric_limits<int>::max()));
        const int ncell = static_cast<int>(box.numPts());

        m_cells.resize(ncell);
        int* const p_cells = m_cells.data();

#ifdef AMREX_USE_GPU
        const int nx = m_nx;
        const int ny = m_ny;
        auto const active = [=] AMREX_GPU_DEVICE (int n) noexcept -> bool
        {
            return is_active(ilo + n % nx, jlo + (n / nx) % ny, klo + n / nx / ny);
        };

        m_nactive = amrex::Scan::PrefixSum<int>(ncell,
            [=] AMREX_GPU_DEVICE (int n) -> int { return active(n) ? 1 : 0; },
            [=] AMREX_GPU_DEVICE (int n, int const& m) { if (active(n)) { p_cells[m] = n; } },
            amrex::Scan::Type::exclusive, amrex::Scan::retSum);
#else
        int n = 0;
        for (int k = klo; k <= box.bigEnd(2); ++k) {
            for (int j = jlo; j <= box.bigEnd(1); ++j) {
                for (int i = ilo; i <= box.bigEnd(0); ++i) {
                    if (is_active(i,j,k)) { p_cells[m_nactive++] = n; }
                    ++n;
                }
            }
        }
#endif
    }

    /** \param[in] f device callable (int i, int j, int k) */
    template <typename F>
    void ParallelFor (F const& f) const
    {
        const int ilo = m_ilo;
        const int jlo = m_jlo;
        const int klo = m_klo;
        const int nx  = m_nx;
        const int ny  = m_ny;
        int const* const p_cells = m_cells.data();
        amrex::ParallelFor(m_nactive, [=] AMREX_GPU_DEVICE (int m) noexcept
        {
            const int n = p_cells[m];
            f(ilo + n % nx, jlo + (n / nx) % ny, klo + n / nx / ny);
        });
    }

private:
    // Async: this is freed when the list goes out of scope, which may be before the kernels have run
    amrex::Gpu::AsyncVector<int> m_cells;
    int m_nactive = 0;
    int m_ilo = 0;
    int m_jlo = 0;
    int m_klo = 0;
    int m_nx  = 1;
    int m_ny  = 1;
};

/**
 * ParallelFor over only those cells of box for which is_active(i,j,k) is true: an ActiveCells
 * list used for one kernel.
 *
 * On a CPU no list is made: is_active is called right before f in each cell, so it must not
 * depend on what f changes in other cells.
 */
template <typename P, typename F>
void
ParallelForActiveCells (const amrex::Box& box, P const& is_active, F const& f)
{
#ifdef AMREX_USE_GPU
    ActiveCells cells;
    cells.find(box, is_active);
    cells.ParallelFor(f);
#else
    amrex::ParallelFor(box, [=] (int i, int j, int k) noexcept
    {
        if (is_active(i,j,k)) { f(i,j,k); }
    });
#endif
}

/**
 * ParallelFor over only those columns of box2d for which is_active(i,j) is true.
 *
 * On a GPU a column kernel runs one thread per column, and a group of threads is held until
 * its longest column is done. When most columns have nothing to do (no precipitation, say),
 * launching over all of them leaves most of the GPU idle. This makes a list of the active
 * columns first and launches one thread for each, in the order of box2d.
 *
 * The caller must make sure that skipping f in an inactive column changes nothing. For several
 * kernels over the same columns, use one ActiveCells list of box2d.
 *
 * \param[in] box2d     box one cell thick in z; its (i,j) are the columns
 * \param[in] is_active device callable (int i, int j) -> bool
 * \param[in] f         device callable (int i, int j, int k), with k that of box2d
 */
template <typename P, typename F>
void
ParallelForActiveColumns (const amrex::Box& box2d, P const& is_active, F const& f)
{
    AMREX_ASSERT(box2d.length(2) == 1);
    ParallelForActiveCells(box2d,
        [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept -> bool { return is_active(i,j); }, f);
}

#endif
