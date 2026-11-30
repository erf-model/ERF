#include "ERF_SurfacePressure.H"

#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>

#include "ERF_Constants.H"
#include "ERF_IndexDefines.H"
#include "ERF_SurfaceTemperature.H"
#include "ERF_TerrainMetrics.H"

using namespace amrex;

void
fill_surface_pressure (MultiFab& dst, int dcomp,
                       const MultiFab& cons,
                       const MultiFab* z_nd,
                       const MultiFab* z_sfc_nd,
                       bool moist, Real dz, int klo)
{
    AMREX_ALWAYS_ASSERT(dcomp >= 0 && dcomp < dst.nComp());
    AMREX_ALWAYS_ASSERT(cons.nComp() > RhoTheta_comp);
    AMREX_ALWAYS_ASSERT(!moist || cons.nComp() > RhoQ1_comp);
    AMREX_ALWAYS_ASSERT(!z_nd || z_sfc_nd);
    // Box n of every input holds the cells (i, j, klo) of box n of dst
    AMREX_ALWAYS_ASSERT(cons.size() == dst.size() && cons.DistributionMap() == dst.DistributionMap());
    AMREX_ALWAYS_ASSERT(!z_nd || (z_nd->size()     == dst.size() && z_nd->DistributionMap()     == dst.DistributionMap()));
    AMREX_ALWAYS_ASSERT(!z_nd || (z_sfc_nd->size() == dst.size() && z_sfc_nd->DistributionMap() == dst.DistributionMap()));
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        AMREX_ASSERT(cons.box(mfi.index()).contains(IntVect(AMREX_D_DECL(bx.smallEnd(0), bx.smallEnd(1), klo))) &&
                     cons.box(mfi.index()).contains(IntVect(AMREX_D_DECL(bx.bigEnd(0),   bx.bigEnd(1),   klo))));
        const auto& d        = dst.array(mfi);
        const auto& cons_arr = cons.const_array(mfi);
        const auto& z_arr    = (z_nd) ? z_nd->const_array(mfi)     : Array4<const Real>{};
        const auto& zsfc_arr = (z_nd) ? z_sfc_nd->const_array(mfi) : Array4<const Real>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real rho = cons_arr(i,j,klo,Rho_comp);
            const Real qv  = (moist) ? cons_arr(i,j,klo,RhoQ1_comp)/rho : zero;
            const Real z_cc_agl = (z_arr) ? Compute_Zrel_AtCellCenter(i,j,klo,zsfc_arr,z_arr)
                                          : myhalf*dz;
            d(i, j, k, dcomp) = erf_surface_temperature::pressure_at_surface(
                rho, cons_arr(i,j,klo,RhoTheta_comp), qv, z_cc_agl);
        });
    }
}
