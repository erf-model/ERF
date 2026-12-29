#ifndef ERF_ACTIVE_COLUMNS_H_
#define ERF_ACTIVE_COLUMNS_H_

#include <AMReX_Box.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_Scan.H>

#include <limits>

/**
 * ParallelFor over only those cells of box for which is_active(i,j,k) is true.
 *
 * Makes a list of the active cells first and launches one thread for each, in the order of
 * box. Worth it when the kernel is expensive and few cells need it.
 *
 * \param[in] box       cells to consider
 * \param[in] is_active device callable (int i, int j, int k) -> bool; called twice per cell, so
 *                      it should only look up a flag
 * \param[in] f         device callable (int i, int j, int k)
 */
template <typename P, typename F>
void
ParallelForActiveCells (const amrex::Box& box, P const& is_active, F const& f)
{
    if (box.isEmpty()) { return; }

    const int ilo = box.smallEnd(0);
    const int jlo = box.smallEnd(1);
    const int klo = box.smallEnd(2);
    const int nx  = box.length(0);
    const int ny  = box.length(1);
    AMREX_ASSERT(box.numPts() <= amrex::Long(std::numeric_limits<int>::max()));
    const int ncell = static_cast<int>(box.numPts());

    // Async: this is freed when this function returns, which may be before f has run
    amrex::Gpu::AsyncVector<int> cells(ncell);
    int* const p_cells = cells.data();

    auto const active = [=] AMREX_GPU_DEVICE (int n) noexcept -> bool
    {
        return is_active(ilo + n % nx, jlo + (n / nx) % ny, klo + n / nx / ny);
    };

    const int nactive = amrex::Scan::PrefixSum<int>(ncell,
        [=] AMREX_GPU_DEVICE (int n) -> int { return active(n) ? 1 : 0; },
        [=] AMREX_GPU_DEVICE (int n, int const& m) { if (active(n)) { p_cells[m] = n; } },
        amrex::Scan::Type::exclusive, amrex::Scan::retSum);

    amrex::ParallelFor(nactive, [=] AMREX_GPU_DEVICE (int m) noexcept
    {
        const int n = p_cells[m];
        f(ilo + n % nx, jlo + (n / nx) % ny, klo + n / nx / ny);
    });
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
