#include <string>

#include <AMReX.H>
#include <AMReX_MFIter.H>
#include <AMReX_Reduce.H>

#include "ERF_SEBSurfaceMaps.H"

using namespace amrex;

void
seb_apply_surface_map (MultiFab& field, const MultiFab& map, const char* what)
{
    if (field.boxArray() != map.boxArray() ||
        field.DistributionMap() != map.DistributionMap() || map.nComp() != 1) {
        Abort(std::string("seb_apply_surface_map: the file's ") + what +
              " is not one component on the grids of the two-stream surface fields");
    }
    // The ghost columns both fields hold are copied too. Nothing reads the ghost columns
    // of the two fields today; the copy keeps them from holding the one domain value next
    // to valid columns that hold the file's.
    const IntVect ng = amrex::min(field.nGrowVect(), map.nGrowVect());
    MultiFab::Copy(field, map, 0, 0, 1, ng);
}

SEBSurfaceMapRange
seb_surface_map_range (const MultiFab& map)
{
    ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_op;
    ReduceData<Long, Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(map, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<const Real>& a = map.const_array(mfi);
        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            const Real v = a(i, j, k);
            return {Long(1), v, v};
        });
    }

    const ReduceTuple result = reduce_data.value(reduce_op);
    SEBSurfaceMapRange range;
    range.n_columns = amrex::get<0>(result);
    range.v_min = amrex::get<1>(result);
    range.v_max = amrex::get<2>(result);
    return range;
}
