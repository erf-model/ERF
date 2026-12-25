#include <ERF_SEBSurfaceAlbedo.H>
#include <ERF_SEBLandMask.H>

#include <AMReX_Gpu.H>
#include <AMReX_Reduce.H>

using namespace amrex;

void
seb_apply_soil_wetness (MultiFab& alb, Real alb_sat, const MultiFab& q_s,
                        const MultiFab* ice, int ice_comp,
                        const MultiFab* veg, int veg_comp,
                        const MultiFab* footprint, const iMultiFab* land_mask)
{
    seb_assert_land_mask_layout(land_mask, alb, "seb_apply_soil_wetness");
    for (const MultiFab* m : {&q_s, ice, veg, footprint}) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m == nullptr ||
            (m->boxArray() == alb.boxArray() && m->DistributionMap() == alb.DistributionMap()),
            "seb_apply_soil_wetness: a field is not on the layout of the albedo");
    }
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(alb, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto a = alb.array(mfi);
        const auto q = q_s.const_array(mfi);
        const auto w_ice = ice ? ice->const_array(mfi, ice_comp) : Array4<const Real>{};
        const auto f_veg = veg ? veg->const_array(mfi, veg_comp) : Array4<const Real>{};
        const auto foot = footprint ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if ((foot && foot(i, j, k) > Real(0.5)) || mask.water(i, j)) { return; }
            const Real theta = q(i, j, k) + (w_ice ? w_ice(i, j, k) : Real(0.0));
            const Real f = f_veg ? f_veg(i, j, k) : Real(0.0);
            const Real dry = a(i, j, k);
            a(i, j, k) = f * dry + (Real(1.0) - f) * seb_soil_albedo(dry, alb_sat, theta);
        });
    }
}

void
seb_fill_direct_albedo (MultiFab& alb_dir, const MultiFab& alb_dif, const MultiFab& mu,
                        const MultiFab* footprint, const iMultiFab* land_mask)
{
    seb_assert_land_mask_layout(land_mask, alb_dir, "seb_fill_direct_albedo");
    for (const MultiFab* m : {&alb_dif, &mu, footprint}) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m == nullptr ||
            (m->boxArray() == alb_dir.boxArray() && m->DistributionMap() == alb_dir.DistributionMap()),
            "seb_fill_direct_albedo: a field is not on the layout of the albedo");
    }
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(alb_dir, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto d = alb_dir.array(mfi);
        const auto a = alb_dif.const_array(mfi);
        const auto m = mu.const_array(mfi);
        const auto foot = footprint ? footprint->const_array(mfi) : Array4<const Real>{};
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const bool soil = !((foot && foot(i, j, k) > Real(0.5)) || mask.water(i, j));
            d(i, j, k) = soil ? seb_direct_albedo(a(i, j, k), m(i, j, k)) : a(i, j, k);
        });
    }
}

Long
seb_count_capped_columns (const MultiFab& alb_dif, const iMultiFab* land_mask)
{
    seb_assert_land_mask_layout(land_mask, alb_dif, "seb_count_capped_columns");
    ReduceOps<ReduceOpSum> reduce_op;
    ReduceData<Long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(alb_dif, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto a = alb_dif.const_array(mfi);
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);
        reduce_op.eval(mfi.tilebox(), reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            const bool capped = !mask.water(i, j) && a(i, j, k) * seb_sun_angle_ratio_max > Real(1.0);
            return {capped ? Long(1) : Long(0)};
        });
    }
    return amrex::get<0>(reduce_data.value(reduce_op));
}
