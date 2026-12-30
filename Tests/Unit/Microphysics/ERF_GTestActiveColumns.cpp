#include <AMReX_BaseFab.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_IArrayBox.H>
#include <AMReX_Loop.H>

#include <gtest/gtest.h>

#include "ERF_ActiveColumns.H"

// Motivation: Morrison, WSM6 and WDM6 launch their expensive kernels over a list of the active
// cells or columns instead of the whole box. A cell missed by the list silently gets no
// microphysics, and one listed twice gets it twice, so the kernels must run exactly once in
// each active cell, with its own indices, and nowhere else.

using namespace amrex;

namespace {

enum class Pattern { None, All, Sparse, Dense, First, Last };

constexpr Pattern all_patterns[] = {Pattern::None, Pattern::All, Pattern::Sparse,
                                    Pattern::Dense, Pattern::First, Pattern::Last};

const char*
name (Pattern p)
{
    switch (p) {
        case Pattern::None:   return "None";
        case Pattern::All:    return "All";
        case Pattern::Sparse: return "Sparse";
        case Pattern::Dense:  return "Dense";
        case Pattern::First:  return "First";
        default:              return "Last";
    }
}

// Which cells of a box are active: depends on all three indices, with no period in common
// with the boxes below
struct IsActive
{
    Pattern pattern;
    Box box;

    AMREX_GPU_HOST_DEVICE
    bool operator() (int i, int j, int k) const noexcept
    {
        const int h = 7*(i - box.smallEnd(0)) + 31*(j - box.smallEnd(1)) + 101*(k - box.smallEnd(2));
        switch (pattern) {
            case Pattern::None:   return false;
            case Pattern::All:    return true;
            case Pattern::Sparse: return h % 53 == 0;
            case Pattern::Dense:  return h % 5 != 0;
            case Pattern::First:  return IntVect(i,j,k) == box.smallEnd();
            default:              return IntVect(i,j,k) == box.bigEnd();
        }
    }
};

struct IsActiveColumn
{
    IsActive cell;
    int k;

    AMREX_GPU_HOST_DEVICE
    bool operator() (int i, int j) const noexcept { return cell(i,j,k); }
};

// Count the visits to each cell. Atomic, so that two threads on one cell count as two.
struct CountVisit
{
    Array4<int> count;

    AMREX_GPU_HOST_DEVICE
    void operator() (int i, int j, int k) const noexcept
    {
        if (count.contains(i,j,k)) { Gpu::Atomic::Add(count.ptr(i,j,k), 1); }
    }
};

// Counts on the box and the cells around it, so that a kernel run just outside shows up
IArrayBox
make_counts (const Box& box)
{
    IArrayBox count(amrex::grow(box, 2), 1);
    count.setVal<RunOn::Device>(0);
    return count;
}

// Every active cell of box has been visited nvisit times, and all other cells never
void
expect_visits (const IArrayBox& count, const Box& box, const IsActive& is_active, int nvisit)
{
    IArrayBox host(count.box(), 1, The_Pinned_Arena());
    host.copy<RunOn::Device>(count);
    Gpu::streamSynchronize();

    int nwrong = 0;
    IntVect where(0);
    auto const& h = host.const_array();
    amrex::LoopOnCpu(count.box(), [&] (int i, int j, int k)
    {
        const bool active = box.contains(i,j,k) && is_active(i,j,k);
        if (h(i,j,k) != (active ? nvisit : 0)) {
            if (nwrong++ == 0) { where = IntVect(i,j,k); }
        }
    });
    EXPECT_EQ(nwrong, 0) << "first wrong cell " << where << ": visited " << host(where) << " times";
}

// Three different lengths and a lower corner away from zero, so that a mixed-up index is seen
Box
test_box ()
{
    return Box(IntVect(-3, 5, 2), IntVect(13, 15, 24));
}

// Set state to 1 in the active cells, list them, then clear the state in a first kernel over
// the list and count in a second one
void
clear_then_count (IArrayBox& state, IArrayBox& count, const Box& box, const IsActive& is_active)
{
    auto const& s = state.array();
    ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        s(i,j,k) = is_active(i,j,k) ? 1 : 0;
    });

    ActiveCells cells;
    cells.find(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> bool
    {
        return s(i,j,k) == 1;
    });
    cells.ParallelFor([=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { s(i,j,k) = 0; });
    cells.ParallelFor(CountVisit{count.array()});
}

} // namespace

TEST(ActiveCells, KernelRunsOnceInEachActiveCell)
{
    const Box one_cell(IntVect(4, -2, 9), IntVect(4, -2, 9));
    for (const Box& box : {test_box(), one_cell}) {
        for (Pattern p : all_patterns) {
            SCOPED_TRACE(name(p));
            const IsActive is_active{p, box};
            IArrayBox count = make_counts(box);
            ParallelForActiveCells(box, is_active, CountVisit{count.array()});
            expect_visits(count, box, is_active, 1);
        }
    }
}

// The rates change the state the list was made from; the kernels after them must still run in
// the same cells.
TEST(ActiveCells, ListDoesNotFollowTheState)
{
    const Box box = test_box();
    const IsActive is_active{Pattern::Sparse, box};
    IArrayBox state(box, 1);
    IArrayBox count = make_counts(box);
    clear_then_count(state, count, box, is_active);
    expect_visits(count, box, is_active, 1);
}

// A second find, on another and smaller box, leaves nothing of the first list; an empty box
// leaves an empty list.
TEST(ActiveCells, FindReplacesTheList)
{
    const Box box = test_box();
    const Box small(IntVect(0, 7, 3), IntVect(4, 9, 10));
    const IsActive dense{Pattern::Dense, small};

    ActiveCells cells;
    cells.find(box, IsActive{Pattern::All, box});
    cells.find(small, dense);
    IArrayBox count = make_counts(box);
    cells.ParallelFor(CountVisit{count.array()});
    expect_visits(count, small, dense, 1);

    cells.find(Box(), IsActive{Pattern::All, box});
    IArrayBox none = make_counts(box);
    cells.ParallelFor(CountVisit{none.array()});
    expect_visits(none, box, IsActive{Pattern::None, box}, 0);
}

// Each call frees its list when it returns, which on a GPU may be before its kernel has run;
// the next call must not reuse that memory too early.
TEST(ActiveCells, ListsOutliveTheirKernels)
{
    const Box box = test_box();
    const IsActive sparse{Pattern::Sparse, box};
    IArrayBox count = make_counts(box);
    IArrayBox other = make_counts(box);
    constexpr int ncall = 20;
    for (int n = 0; n < ncall; ++n) {
        ParallelForActiveCells(box, sparse, CountVisit{count.array()});
        ParallelForActiveCells(box, IsActive{Pattern::Dense, box}, CountVisit{other.array()});
    }
    expect_visits(count, box, sparse, ncall);
    expect_visits(other, box, IsActive{Pattern::Dense, box}, ncall);
}

TEST(ActiveColumns, KernelRunsOnceInEachActiveColumn)
{
    // One cell thick, away from k = 0: the kernel gets the k of the box
    const Box box2d(IntVect(-3, 5, 7), IntVect(27, 15, 7));
    const Box one_column(IntVect(4, -2, 9), IntVect(4, -2, 9));
    for (const Box& box : {box2d, one_column}) {
        for (Pattern p : all_patterns) {
            SCOPED_TRACE(name(p));
            const IsActive is_active{p, box};
            IArrayBox count = make_counts(box);
            ParallelForActiveColumns(box, IsActiveColumn{is_active, box.smallEnd(2)},
                                     CountVisit{count.array()});
            expect_visits(count, box, is_active, 1);
        }
    }
}
