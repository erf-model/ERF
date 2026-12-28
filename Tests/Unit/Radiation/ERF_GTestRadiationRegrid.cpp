/**
 * @file ERF_GTestRadiationRegrid.cpp
 * @brief The radiative fluxes of a level on new grids (fill_radiation_on_new_grids): the old
 * grids' values where they cover the new ones, the coarse level's elsewhere, and the same for the
 * ghost cell above the top layer, which holds the fluxes at the top of the atmosphere
 */

#include <ERF_RadiationRegrid.H>

#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>

#include <gtest/gtest.h>

using namespace amrex;

namespace {

constexpr int NZ = 8;

/// comp + 10 k, plus 1000 on the coarse level: tells the source, the layer and the component
void set_values (MultiFab& mf, Real offset)
{
    auto const& a = mf.arrays();
    ParallelFor(mf, IntVect(0, 0, 1), mf.nComp(), [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
    {
        a[b](i,j,k,n) = offset + Real(10.0) * k + n;
    });
    Gpu::streamSynchronize();
}

void check (const BoxArray& ba_old, const BoxArray& ba_new, const Box& covered)
{
    const Geometry crse(Box(IntVect(0), IntVect(7, 7, NZ-1)), RealBox(0., 0., 0., 800., 800., 800.),
                        CoordSys::cartesian, {0, 0, 0});
    const IntVect rr(2, 2, 1);
    const Geometry fine = amrex::refine(crse, rr);
    const BoxArray ba_crse(crse.Domain());
    MultiFab mf_crse(ba_crse, DistributionMapping(ba_crse), 4, 1);
    MultiFab mf_old(ba_old, DistributionMapping(ba_old), 4, 1);
    MultiFab mf_new(ba_new, DistributionMapping(ba_new), 4, 1);
    mf_crse.setVal(Real(0.0)); mf_old.setVal(Real(0.0)); mf_new.setVal(Real(0.0));
    set_values(mf_crse, Real(1000.0));
    set_values(mf_old, Real(0.0));

    fill_radiation_on_new_grids(mf_new, mf_old, &mf_crse, crse, fine, rr);

    Long wrong = 0;
    for (MFIter mfi(mf_new); mfi.isValid(); ++mfi) {
        const Box layers = amrex::growHi(mfi.validbox(), 2, 1);   // with the top of the atmosphere
        FArrayBox host(layers, 4, The_Pinned_Arena());
        host.copy<RunOn::Device>(mf_new[mfi], layers);
        Gpu::streamSynchronize();
        auto const& h = host.const_array();
        LoopOnCpu(layers, 4, [&] (int i, int j, int k, int n)
        {
            const Real source = covered.contains(IntVect(i, j, 0)) ? Real(0.0) : Real(1000.0);
            if (h(i,j,k,n) != source + Real(10.0) * k + n) {
                if (wrong++ < 5) {
                    ADD_FAILURE() << "cell (" << i << ", " << j << ", " << k << ") component " << n << ": " << h(i,j,k,n)
                                  << ", expected " << source + Real(10.0) * k + n;
                }
            }
        });
    }
    ParallelDescriptor::ReduceLongSum(wrong);
    EXPECT_EQ(wrong, 0);
}

} // namespace

TEST(RadiationRegrid, KeepsTheOldGridsAndTheTopOfTheAtmosphere)
{
    check(BoxArray(Box(IntVect(0, 0, 0), IntVect(7, 15, NZ-1))), BoxArray(Box(IntVect(4, 0, 0), IntVect(11, 15, NZ-1))),
          Box(IntVect(0, 0, 0), IntVect(7, 15, 0)));
}

// Boxes stacked in z: a layer comes from the box that holds it
TEST(RadiationRegrid, WorksWithStackedBoxes)
{
    BoxArray stacked(Box(IntVect(4, 0, 0), IntVect(11, 15, NZ-1)));
    stacked.maxSize(IntVect(16, 16, 4));
    check(BoxArray(Box(IntVect(0, 0, 0), IntVect(7, 15, NZ-1))), stacked, Box(IntVect(0, 0, 0), IntVect(7, 15, 0)));
}
