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
     * \param[in] is_active device callable (int i, int j, int k) -> bool; called twice per cell,
     *                      so it should only look up or compare a few values
     */
    template <typename P>
    void find (const amrex::Box& box, P const& is_active)
    {
        m_nactive = 0;
        if (box.isEmpty()) { return; }

        const int ilo = m_ilo = box.smallEnd(0);
        const int jlo = m_jlo = box.smallEnd(1);
        const int klo = m_klo = box.smallEnd(2);
        const int nx  = m_nx  = box.length(0);
        const int ny  = m_ny  = box.length(1);
        AMREX_ASSERT(box.numPts() <= amrex::Long(std::numeric_limits<int>::max()));
        const int ncell = static_cast<int>(box.numPts());

        m_cells.resize(ncell);
        int* const p_cells = m_cells.data();

        auto const active = [=] AMREX_GPU_DEVICE (int n) noexcept -> bool
        {
            return is_active(ilo + n % nx, jlo + (n / nx) % ny, klo + n / nx / ny);
        };

        m_nactive = amrex::Scan::PrefixSum<int>(ncell,
            [=] AMREX_GPU_DEVICE (int n) -> int { return active(n) ? 1 : 0; },
            [=] AMREX_GPU_DEVICE (int n, int const& m) { if (active(n)) { p_cells[m] = n; } },
            amrex::Scan::Type::exclusive, amrex::Scan::retSum);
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
 */
template <typename P, typename F>
void
ParallelForActiveCells (const amrex::Box& box, P const& is_active, F const& f)
{
    ActiveCells cells;
    cells.find(box, is_active);
    cells.ParallelFor(f);
}

/**
 * ParallelFor over only those columns of box2d for which is_active(i,j) is true.
 *
 * On a GPU a column kernel runs one thread per column, and a group of threads is held until
 * its longest column is done. When most columns have nothing to do (no precipitation, say),
 * launching over all of them leaves most of the GPU idle. This makes a list of the active
 * columns first and launches one thread for each, in the order of box2d.
 *
 * The caller must make sure that skipping f in an inactive column changes nothing.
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

    const int ilo = box2d.smallEnd(0);
    const int jlo = box2d.smallEnd(1);
    const int klo = box2d.smallEnd(2);
    const int nx  = box2d.length(0);
    const int ncol = static_cast<int>(box2d.numPts());
    if (ncol <= 0) { return; }

    // Async: these are freed when this function returns, which may be before f has run
    amrex::Gpu::AsyncVector<int> active(ncol);
    amrex::Gpu::AsyncVector<int> columns(ncol);
    int* const p_active  = active.data();
    int* const p_columns = columns.data();

    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int n) noexcept
    {
        p_active[n] = is_active(ilo + n % nx, jlo + n / nx) ? 1 : 0;
    });

    const int nactive = amrex::Scan::PrefixSum<int>(ncol,
        [=] AMREX_GPU_DEVICE (int n) -> int { return p_active[n]; },
        [=] AMREX_GPU_DEVICE (int n, int const& m) { if (p_active[n]) { p_columns[m] = n; } },
        amrex::Scan::Type::exclusive, amrex::Scan::retSum);

    amrex::ParallelFor(nactive, [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        const int n = p_columns[m];
        f(ilo + n % nx, jlo + n / nx, klo);
    });
}

#endif
