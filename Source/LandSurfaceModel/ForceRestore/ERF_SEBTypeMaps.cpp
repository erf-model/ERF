#include <AMReX.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_MFIter.H>
#include <AMReX_Reduce.H>

#include "ERF_SEBTypeMaps.H"
#include "ERF_SimplifiedSEB.H"

using namespace amrex;

SEBTypeTables
make_seb_type_tables ()
{
    SEBTypeTables t;
    for (int c = 1; c < SEBTypeTables::n_soil; ++c) {
        const NoahMPSoilParams* p = noahmp_soil_params(c);
        SEBSoilColumnParams& s = t.soil[c];
        s.wilt = p->smc_wilt;
        s.fc = p->smc_ref;
        s.smc_max = p->smc_max;
        s.bb = p->bb;
        s.psi_sat = p->psi_sat;
        s.quartz = p->quartz;
        s.c1_sat = seb_np89_c1_sat(c);
        // The rule of erf.radiation.seb_soil_type: water (14) has no field capacity above
        // its wilting point, so the soil-water factor has no range.
        s.usable = (p->smc_ref > p->smc_wilt) ? 1 : 0;
    }
    for (int c = 1; c < SEBTypeTables::n_veg; ++c) {
        const NoahMPVegetationParams* p = noahmp_vegetation_params(c);
        SEBVegetationColumnParams& v = t.veg[c];
        v.rs_min = p->rs_min;
        v.rs_max = p->rs_max;
        v.rgl = p->rgl;
        v.t_opt = p->t_opt;
        v.hs = p->hs;
        v.z0 = p->z0;
        v.vcmax25 = p->vcmax25;
        v.slope = p->slope;
        v.t_min = p->t_min;
        v.height = p->height;
        v.wind_absorption = p->wind_absorption;
        v.valid = 1;
        // The rule of erf.radiation.seb_vegetation_type: urban (13), snow and ice (15),
        // barren (16), water (17) and barren tundra (20) have LAI 0 all year in the table.
        v.vegetated = noahmp_has_vegetation(*p) ? 1 : 0;
    }
    return t;
}

SEBTypeTablesOnDevice::SEBTypeTablesOnDevice ()
    : m_tables(1)
{
    const SEBTypeTables host = make_seb_type_tables();
    Gpu::copy(Gpu::hostToDevice, &host, &host + 1, m_tables.begin());
}

SEBTypeCounts
seb_type_counts (const iMultiFab* soil, const iMultiFab* vegetation, const iMultiFab& land_mask)
{
    constexpr int ns = SEBTypeTables::n_soil;
    constexpr int nv = SEBTypeTables::n_veg;
    // One array for both: soil categories first, then the land-use ones.
    Gpu::DeviceVector<Long> counts(ns + nv, Long(0));
    Long* const p = counts.data();
    for (const iMultiFab* m : {soil, vegetation}) {
        AMREX_ALWAYS_ASSERT(!m || (m->boxArray() == land_mask.boxArray() &&
                                   m->DistributionMap() == land_mask.DistributionMap()));
    }

    // The threads share the counts: HostDevice::Atomic::Add is an OpenMP atomic on the host.
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(land_mask, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto mask = land_mask.const_array(mfi);
        const auto s = soil ? soil->const_array(mfi) : Array4<const int>{};
        const auto v = vegetation ? vegetation->const_array(mfi) : Array4<const int>{};
        const bool has_s = (soil != nullptr);
        const bool has_v = (vegetation != nullptr);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask(i, j, k) < 1) { return; }
            if (has_s) {
                const int c = s(i, j, k);
                HostDevice::Atomic::Add(p + ((c >= 1 && c < ns) ? c : 0), Long(1));
            }
            if (has_v) {
                const int c = v(i, j, k);
                HostDevice::Atomic::Add(p + ns + ((c >= 1 && c < nv) ? c : 0), Long(1));
            }
        });
    }

    Vector<Long> host(ns + nv);
    Gpu::copyAsync(Gpu::deviceToHost, counts.begin(), counts.end(), host.begin());
    Gpu::streamSynchronize();
    SEBTypeCounts out;
    for (int c = 0; c < ns; ++c) { out.soil[c] = host[c]; }
    for (int c = 0; c < nv; ++c) { out.veg[c] = host[ns + c]; }
    return out;
}

SEBAbovePorosity
seb_above_porosity (const MultiFab& q, const iMultiFab& soil, const iMultiFab* land_mask)
{
    // The kernel reads the tables through a pointer; reduce_data.value() below waits for
    // it before the tables go.
    const SEBTypeTablesOnDevice device_tables;
    const SEBTypeTables* const tables = device_tables.data();
    ReduceOps<ReduceOpSum, ReduceOpMax> reduce_op;
    ReduceData<Long, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    AMREX_ALWAYS_ASSERT(soil.boxArray() == q.boxArray() && soil.DistributionMap() == q.DistributionMap());
    AMREX_ALWAYS_ASSERT(!land_mask || (land_mask->boxArray() == q.boxArray() &&
                                       land_mask->DistributionMap() == q.DistributionMap()));
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(q, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const auto q_arr = q.const_array(mfi);
        const auto s_arr = soil.const_array(mfi);
        const auto m_arr = land_mask ? land_mask->const_array(mfi) : Array4<const int>{};
        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            if (m_arr && m_arr(i, j, k) < 1) { return {Long(0), Real(0.0)}; }
            const SEBSoilColumnParams& sp = tables->soil_of(s_arr(i, j, k));
            const Real excess = q_arr(i, j, k) - sp.smc_max;
            if (!sp.usable || !(excess > Real(0.0))) { return {Long(0), Real(0.0)}; }
            return {Long(1), excess};
        });
    }
    const ReduceTuple result = reduce_data.value(reduce_op);
    SEBAbovePorosity out;
    out.n_columns = amrex::get<0>(result);
    out.max_excess = amrex::get<1>(result);
    return out;
}

MultiFab
seb_roughness_map (const iMultiFab& vegetation, const iMultiFab& land_mask, Real f_veg)
{
    AMREX_ALWAYS_ASSERT(vegetation.boxArray() == land_mask.boxArray() &&
                        vegetation.DistributionMap() == land_mask.DistributionMap());
    // The ghost columns too, where both maps hold them (coarse/fine and periodic ghosts
    // of a level's land maps are filled): the surface layer iterates on its grown boxes.
    const IntVect ng = amrex::min(vegetation.nGrowVect(), land_mask.nGrowVect());
    MultiFab z0(vegetation.boxArray(), vegetation.DistributionMap(), 1, ng);
    // The kernels read the tables through a pointer: the synchronize below waits for them
    // before the tables go.
    const SEBTypeTablesOnDevice device_tables;
    const SEBTypeTables* const tables = device_tables.data();
    const Real z0_soil = noahmp_soil_roughness;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(z0, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.growntilebox(ng);
        const auto v = vegetation.const_array(mfi);
        const auto m = land_mask.const_array(mfi);
        const auto out = z0.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            out(i, j, k) = (m(i, j, k) < 1)
                ? Real(-1.0)
                : seb_column_roughness(tables->veg_of(v(i, j, k)), f_veg, z0_soil);
        });
    }
    Gpu::streamSynchronize();
    return z0;
}
