#include <ERF.H>
#include <ERF_EarthRelativeWind.H>
#include <ERF_EOS.H>
#include <ERF_IndexDefines.H>
#include <ERF_LatLonMap.H>
#include <ERF_SaturationUtils.H>
#include <Diagnostics/ERF_SurfaceFluxDiagnostics.H>
#include <ERF_SurfacePrecipitation.H>

#include <AMReX_Box.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <limits>

namespace erf_detail_to_REMORA {
// Contract slot indices, in driver active-view order (mirrors
// ERFRemoraCouplingContract.H; repeated to avoid a driver->submodule include).
constexpr int iUwind = 0, iVwind = 1, iPatm = 2, iRH = 3, iTair = 4;
constexpr int iCloud = 5, iRain  = 6, iSWrad = 7, iLWrad = 8;
constexpr int nStateLanes = 9;

constexpr int iTauX = 0, iTauY = 1, iSHflux = 2, iLHflux = 3;
constexpr int iFluxSWrad = 4, iFluxLWrad = 5, iFluxRain = 6, iFluxEvap = 7;
constexpr int nFluxLanes = 8;

void
PrintFluxLaneStats (const char* label, const amrex::MultiFab& mf, int comp = 0)
{
    amrex::Print() << "ERF flux-pack " << label
                   << ": min=" << mf.min(comp)
                   << " max=" << mf.max(comp) << "\n";
}

// The eastward and northward components (0 and 1 of en, on the 2D layout of the
// level) at the cell centers of plane k of a vector whose x and y components fx and fy
// are on the x and y faces: the faces either side averaged, then turned from the grid
// axes with the grid orientation cos_alpha/sin_alpha (on en's layout), or left along
// them when that is null.
void
FillEastNorth (amrex::MultiFab& en, const amrex::MultiFab& fx, const amrex::MultiFab& fy,
               int k, const amrex::MultiFab* cos_alpha, const amrex::MultiFab* sin_alpha)
{
    using namespace amrex;
    const bool rotate = cos_alpha != nullptr && sin_alpha != nullptr;
    if (rotate) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            cos_alpha->boxArray() == en.boxArray() &&
            cos_alpha->DistributionMap() == en.DistributionMap(),
            "The coupler's grid orientation is not on the level-0 2D layout");
    }
    for (MFIter mfi(en, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        // The 2D boxes index the 3D ones: each 3D box is the 2D one over the whole height,
        // so it holds plane k. ERF doesn't split in z by default (amr.no_box_split_dir = 2);
        // this says so when it is told to.
        const Box& b3 = fx.box(mfi.index());
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(b3.smallEnd(2) <= k && b3.bigEnd(2) >= k,
            "FillEastNorth needs each level-0 box to span the surface plane.");
        const Box bx = mfi.tilebox();
        auto const& ux = fx.const_array(mfi);
        auto const& vy = fy.const_array(mfi);
        auto const& e  = en.array(mfi);
        if (rotate) {
            auto const& ca = cos_alpha->const_array(mfi);
            auto const& sa = sin_alpha->const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int n) {
                const Real u = Real(0.5) * (ux(i,j,k) + ux(i+1,j,k));
                const Real v = Real(0.5) * (vy(i,j,k) + vy(i,j+1,k));
                erf_earth_wind::grid_to_earth(u, v, ca(i,j,n), sa(i,j,n), e(i,j,n,0), e(i,j,n,1));
            });
        } else {
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int n) {
                e(i,j,n,0) = Real(0.5) * (ux(i,j,k) + ux(i+1,j,k));
                e(i,j,n,1) = Real(0.5) * (vy(i,j,k) + vy(i,j+1,k));
            });
        }
    }
}

// Turns components 0 and 1 of v from the grid axes to east and north in place, with the
// grid orientation cos_alpha/sin_alpha (on v's layout); a no-op when that is null
void
RotateGridToEarth (amrex::MultiFab& v, const amrex::MultiFab* cos_alpha,
                   const amrex::MultiFab* sin_alpha)
{
    using namespace amrex;
    if (cos_alpha == nullptr || sin_alpha == nullptr) { return; }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        cos_alpha->boxArray() == v.boxArray() &&
        cos_alpha->DistributionMap() == v.DistributionMap(),
        "The coupler's grid orientation is not on the level-0 2D layout");
    for (MFIter mfi(v, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box bx = mfi.tilebox();
        auto const& e  = v.array(mfi);
        auto const& ca = cos_alpha->const_array(mfi);
        auto const& sa = sin_alpha->const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int n) {
            const Real u = e(i,j,n,0);
            const Real w = e(i,j,n,1);
            erf_earth_wind::grid_to_earth(u, w, ca(i,j,n), sa(i,j,n), e(i,j,n,0), e(i,j,n,1));
        });
    }
}

// -------------------------------------------------------------------------
// NEW: Conservative Sparse Matrix Remap Engine
// -------------------------------------------------------------------------

// Source index region each destination box's stencils actually reference.
//
// The entries in index_mf are *source* indices. For non-conformal grids they
// routinely fall far outside the destination box's own index range: 637 ERF cells
// against 563 REMORA cells in x puts the high-corner stencil roughly 70 cells
// past the destination box, so staging the source on `dst.boxArray()` plus a
// fixed ghost halo leaves those reads outside the valid region entirely - zero at
// best, out of bounds at worst. Deriving the staged region from the indices in
// hand is what makes this correct for an arbitrary grid pair.
//
// The result becomes a BoxArray, which must be globally consistent, hence the
// reduction. Recomputed per call rather than cached: the scan is one pass over the
// index arrays, small next to a solver step, and a cache would need invalidating
// on every regrid and weight rebuild.
amrex::BoxArray
StagedSourceBoxArray (const amrex::MultiFab& src,
                      const amrex::MultiFab& dst,
                      const amrex::iMultiFab& index_mf,
                      int max_stencil_size)
{
    using namespace amrex;

    const Box src_domain = src.boxArray().minimalBox();
    const int nboxes = static_cast<int>(dst.boxArray().size());
    constexpr int int_big = std::numeric_limits<int>::max();

    Vector<int> lo(2 * nboxes,  int_big);
    Vector<int> hi(2 * nboxes, -int_big);

    for (MFIter mfi(dst); mfi.isValid(); ++mfi) {
        const int b = mfi.index();
        const Box bx = mfi.validbox();
        auto const& idx = index_mf.const_array(mfi);

        ReduceOps<ReduceOpMin, ReduceOpMin, ReduceOpMax, ReduceOpMax> reduce_op;
        ReduceData<int, int, int, int> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            int i_min = int_big, j_min = int_big, i_max = -int_big, j_max = -int_big;
            for (int m = 0; m < max_stencil_size; ++m) {
                const int si = idx(i, j, k, m * 3);
                const int sj = idx(i, j, k, m * 3 + 1);
                if (si < 0 || sj < 0) { continue; }   // -1 marks an unused slot
                i_min = amrex::min(i_min, si); i_max = amrex::max(i_max, si);
                j_min = amrex::min(j_min, sj); j_max = amrex::max(j_max, sj);
            }
            return {i_min, j_min, i_max, j_max};
        });

        auto const& hv = reduce_data.value(reduce_op);
        lo[2*b  ] = amrex::get<0>(hv); lo[2*b+1] = amrex::get<1>(hv);
        hi[2*b  ] = amrex::get<2>(hv); hi[2*b+1] = amrex::get<3>(hv);
    }

    ParallelDescriptor::ReduceIntMin(lo.dataPtr(), static_cast<int>(lo.size()));
    ParallelDescriptor::ReduceIntMax(hi.dataPtr(), static_cast<int>(hi.size()));

    // The staged boxes carry the source's index type, so that intersecting them with
    // the source's boxes cannot trip Box::operator&='s sameType assertion. Every
    // source is cell-centered today.
    const IndexType src_ixtype = src.boxArray().ixType();

    BoxList bl(src_ixtype);
    for (int b = 0; b < nboxes; ++b) {
        Box need;
        if (lo[2*b] > hi[2*b] || lo[2*b+1] > hi[2*b+1]) {
            // No stencil anywhere in this destination box. A BoxArray cannot hold
            // an empty box, so stage a single cell; nothing reads it.
            need = Box(src_domain.smallEnd(), src_domain.smallEnd(), src_ixtype);
        } else {
            need = Box(IntVect(lo[2*b], lo[2*b+1], src_domain.smallEnd(2)),
                       IntVect(hi[2*b], hi[2*b+1], src_domain.bigEnd(2)),
                       src_ixtype);
            // The intersection below silently drops any index outside the source
            // domain, but the stencil kernel dereferences it regardless - so a
            // weight generator that emitted an out-of-domain index would turn into
            // an out-of-bounds read instead of a diagnosable failure. Assert first.
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                src_domain.contains(need),
                "StagedSourceBoxArray: a remap stencil references a source index outside the source domain.");
            need &= src_domain;
        }
        bl.push_back(need);
    }
    return BoxArray(std::move(bl));
}

// fallback_val fills destination cells that no source cell overlaps.
//
// Zero is the wrong default for a physical field: the receiving model cannot tell
// "no data here" from "the atmosphere says zero", and for an intensive quantity
// zero is not merely inaccurate, it drives the receiver's flux formulas outside
// their valid domain. A lane of 0 Pa / 0 K arrives in REMORA as PairM = 0 mb and
// (after the K->C conversion) TairK = 0.01 K, which poisons the bulk-flux chain -
// candidates include sqrt(vap_p) at REMORA_bulk_flux.cpp:145 and
// pow(Bf*blk_Zabl, 1/3) at :314 - and any NaN produced there survives every
// subsequent land-mask multiplication. Uncovered cells are
// unavoidable wherever the two land masks disagree along a coastline or the ocean
// grid reaches past the atmosphere's footprint, so every lane carrying an
// intensive field needs a physically admissible value here.
void
ApplyConservativeRemap (const amrex::MultiFab& src,
                        amrex::MultiFab& dst,
                        const amrex::MultiFab& weight_mf,
                        const amrex::iMultiFab& index_mf,
                        int max_stencil_size,
                        const amrex::MultiFab* dst_mask = nullptr,
                        amrex::Real fallback_val = amrex::Real(0.0))
{
    using namespace amrex;

    // 1. Data Routing: Get the ERF source data onto the REMORA destination layout,
    // staging exactly the source region the stencils reference so every indexed
    // read below lands in valid data.
    MultiFab src_on_dst(StagedSourceBoxArray(src, dst, index_mf, max_stencil_size),
                        dst.DistributionMap(), src.nComp(), 0);
    src_on_dst.setVal(0.0);
    src_on_dst.ParallelCopy(src);

    // Ensure the destination is zeroed out before accumulating the weighted sum
    dst.setVal(0.0);

    // 2. Stencil Application: Execute the local sparse dot product
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Box bx = mfi.tilebox();

        auto const& w_arr   = weight_mf.const_array(mfi);
        auto const& idx_arr = index_mf.const_array(mfi);
        auto const& src_arr = src_on_dst.const_array(mfi);
        auto        dst_arr = dst.array(mfi);
        const bool has_mask = (dst_mask != nullptr);
        auto const& mask_arr = has_mask ? dst_mask->const_array(mfi) : Array4<const Real>{};

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            // No stencil entry at all means no source cell overlapped this
            // destination cell. Hand back the fallback rather than an accumulated
            // zero, and do not apply the mask to it: a masked-out cell still gets
            // evaluated by the receiving model's flux formulas before the mask is
            // applied, so it too must hold an admissible value.
            if (idx_arr(i, j, k, 0) < 0) {
                dst_arr(i, j, k) = fallback_val;
                return;
            }

            Real sum = 0.0;
            for (int m = 0; m < max_stencil_size; ++m) {
                Real w = w_arr(i, j, k, m);
                if (w > 0.0) {
                    int src_i = idx_arr(i, j, k, m * 3);
                    int src_j = idx_arr(i, j, k, m * 3 + 1);
                    int src_k = idx_arr(i, j, k, m * 3 + 2);

                    sum += w * src_arr(src_i, src_j, src_k);
                }
            }
            // Blend toward the fallback rather than multiplying by the mask.
            //
            // Multiplying drives masked cells to exactly zero, which is right for
            // a flux lane (fallback_val = 0, so this reduces to sum *= mask and is
            // bit-identical) but destructive for an intensive state lane: a land
            // cell would hold 0 Pa and 0 K, and the receiving model evaluates its
            // bulk formulas over land before applying its own mask, so those
            // zeros become NaN and the NaN outlives the masking. Land cells still
            // receive no coupled information either way; they just stay
            // physically admissible.
            if (has_mask) {
                const Real mask = mask_arr(i, j, k);
                sum = mask * sum + (Real(1.0) - mask) * fallback_val;
            }
            dst_arr(i, j, k) = sum;
        });
    }
}

// mf, made on (ba, dm) with one component and no ghost cells unless it is there already
template <class MF>
MF&
DefineOnSurfaceLayout (std::unique_ptr<MF>& mf, const amrex::BoxArray& ba,
                       const amrex::DistributionMapping& dm)
{
    if (mf == nullptr || mf->boxArray() != ba || mf->DistributionMap() != dm) {
        mf = std::make_unique<MF>(ba, dm, 1, 0);
    }
    return *mf;
}

// Fills every cell of fine (on a 2D layout of one level) with the value of the cell of
// crse (on the 2D layout of the level below) that contains it. Piecewise constant, so a
// coverage flag stays a flag and a field keeps its coarse cell means.
template <class MF>
void
FillFromCoarser (MF& fine, const MF& crse, const amrex::IntVect& ratio)
{
    using namespace amrex;
    const IntVect rr(AMREX_D_DECL(ratio[0], ratio[1], 1));
    const int ncomp = fine.nComp();
    MF crse_on_fine(amrex::coarsen(fine.boxArray(), rr), fine.DistributionMap(), ncomp, 0);
    crse_on_fine.ParallelCopy(crse, 0, 0, ncomp);
    for (MFIter mfi(fine, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box bx = mfi.tilebox();
        auto const& f = fine.array(mfi);
        auto const& c = crse_on_fine.const_array(mfi);
        const int rx = rr[0];
        const int ry = rr[1];
        ParallelFor(bx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) {
            const int ic = (i >= 0) ? i / rx : -((-i - 1) / rx) - 1;
            const int jc = (j >= 0) ? j / ry : -((-j - 1) / ry) - 1;
            f(i,j,k,n) = c(ic,jc,k,n);
        });
    }
}

// Puts a level's own remapped ocean values over the ones it took from the level below.
// A cell the remap fully covers is simply replaced. A cell at the edge of the ocean's
// refined patch is only partly covered, so it takes the area-weighted average
//     cover * remapped + (1 - cover) * from below.
// If the level below had no ocean value there, the cell takes the remapped value whole and
// becomes valid. Cells with no valid remapped value (in_valid = 0) are unchanged.
//
// fields are the components sharing the flag valid; in, in_valid and cover are on any 2D
// layout of the level.
void
ApplyFinerOceanFields (const amrex::Vector<amrex::MultiFab*>& fields, amrex::iMultiFab& valid,
                       const amrex::Vector<const amrex::MultiFab*>& in,
                       const amrex::iMultiFab& in_valid, const amrex::MultiFab& cover)
{
    using namespace amrex;
    const BoxArray& ba = valid.boxArray();
    const DistributionMapping& dm = valid.DistributionMap();
    const int n = static_cast<int>(fields.size());
    MultiFab in_here(ba, dm, n, 0);
    for (int m = 0; m < n; ++m) { in_here.ParallelCopy(*in[m], 0, m, 1); }
    iMultiFab in_valid_here(ba, dm, 1, 0);
    in_valid_here.ParallelCopy(in_valid, 0, 0, 1);
    MultiFab cover_here(ba, dm, 1, 0);
    cover_here.ParallelCopy(cover, 0, 0, 1);
    for (int m = 0; m < n; ++m) {
        AMREX_ALWAYS_ASSERT(fields[m]->boxArray() == ba && fields[m]->DistributionMap() == dm);
    }
    for (MFIter mfi(valid, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box bx = mfi.tilebox();
        auto const& v  = valid.array(mfi);
        auto const& r  = in_here.const_array(mfi);
        auto const& rv = in_valid_here.const_array(mfi);
        auto const& c  = cover_here.const_array(mfi);
        Array4<Real> f[3];
        AMREX_ALWAYS_ASSERT(n <= 3);
        for (int m = 0; m < n; ++m) { f[m] = fields[m]->array(mfi); }
        const Array4<Real> f0 = f[0], f1 = (n > 1) ? f[1] : f[0], f2 = (n > 2) ? f[2] : f[0];
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (rv(i,j,k) == 0) { return; }
            const Real frac = amrex::min(Real(1.0), amrex::max(Real(0.0), c(i,j,k)));
            if (v(i,j,k) != 0) {
                f0(i,j,k) = frac * r(i,j,k,0) + (Real(1.0) - frac) * f0(i,j,k);
                if (n > 1) { f1(i,j,k) = frac * r(i,j,k,1) + (Real(1.0) - frac) * f1(i,j,k); }
                if (n > 2) { f2(i,j,k) = frac * r(i,j,k,2) + (Real(1.0) - frac) * f2(i,j,k); }
            } else {
                f0(i,j,k) = r(i,j,k,0);
                if (n > 1) { f1(i,j,k) = r(i,j,k,1); }
                if (n > 2) { f2(i,j,k) = r(i,j,k,2); }
                v(i,j,k) = 1;
            }
        });
    }
}
}
using namespace erf_detail_to_REMORA;

ERF::CoupledSurfaceFieldsOnLevel&
ERF::CoupledFieldsOnLevel (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0 && lev <= finest_level);
    if (static_cast<int>(m_coupled_fine.size()) <= finest_level) {
        m_coupled_fine.resize(finest_level + 1);
    }
    return m_coupled_fine[lev];
}

// Each finer level takes the current, its coverage and the grid orientation of the level-0
// cell it lies in, so it turns that current onto its axes as level 0 does. Where finer
// gives the level its own current, that goes over it (ApplyFinerOceanFields) before the
// next level takes it. Levels below lev_min keep what they were last given. Nothing to do
// before the first exchange.
void
ERF::FillCoupledCurrentOnFinerLevels (int lev_min, const FinerOceanState* finer)
{
    lev_min = std::max(lev_min, 1);
    SurfaceLayer* surface_layer = m_SurfaceLayer[amrex::Orientation::zlo()].get();
    if (m_coupled_current_east == nullptr || surface_layer == nullptr || lev_min > finest_level) { return; }
    const bool rotate = m_coupler_cos_alpha != nullptr && m_coupler_sin_alpha != nullptr;
    const amrex::MultiFab*  east  = m_coupled_current_east.get();
    const amrex::MultiFab*  north = m_coupled_current_north.get();
    const amrex::iMultiFab* valid = m_coupled_current_valid.get();
    const amrex::MultiFab*  cos_a = m_coupler_cos_alpha.get();
    const amrex::MultiFab*  sin_a = m_coupler_sin_alpha.get();
    if (lev_min > 1) {
        auto& c = CoupledFieldsOnLevel(lev_min - 1);
        east  = c.current_east.get();
        north = c.current_north.get();
        valid = c.current_valid.get();
        cos_a = c.cos_alpha.get();
        sin_a = c.sin_alpha.get();
    }
    for (int lev = lev_min; lev <= finest_level; ++lev) {
        auto& f = CoupledFieldsOnLevel(lev);
        const amrex::IntVect rr = refRatio(lev - 1);
        FillFromCoarser(DefineOnSurfaceLayout(f.current_east, ba2d[lev], dmap[lev]), *east, rr);
        FillFromCoarser(DefineOnSurfaceLayout(f.current_north, ba2d[lev], dmap[lev]), *north, rr);
        FillFromCoarser(DefineOnSurfaceLayout(f.current_valid, ba2d[lev], dmap[lev]), *valid, rr);
        if (finer != nullptr && finer->has_current(lev)) {
            ApplyFinerOceanFields({f.current_east.get(), f.current_north.get()}, *f.current_valid,
                                  {finer->east[lev], finer->north[lev]}, *finer->valid[lev],
                                  *finer->cover[lev]);
        }
        if (rotate) {
            FillFromCoarser(DefineOnSurfaceLayout(f.cos_alpha, ba2d[lev], dmap[lev]), *cos_a, rr);
            FillFromCoarser(DefineOnSurfaceLayout(f.sin_alpha, ba2d[lev], dmap[lev]), *sin_a, rr);
            cos_a = f.cos_alpha.get();
            sin_a = f.sin_alpha.get();
        }
        surface_layer->update_coupled_surface_current(lev, *f.current_east, *f.current_north,
                                                      f.current_valid.get(),
                                                      rotate ? f.cos_alpha.get() : nullptr,
                                                      rotate ? f.sin_alpha.get() : nullptr);
        east  = f.current_east.get();
        north = f.current_north.get();
        valid = f.current_valid.get();
    }
}

// Each finer level takes the SST and coverage of the level-0 cell it lies in, then its own
// SST where finer gives one (ApplyFinerOceanFields). Levels below lev_min keep what
// they were last given. Nothing to do before the first exchange.
void
ERF::FillCoupledSSTOnFinerLevels (int lev_min, const FinerOceanState* finer)
{
    lev_min = std::max(lev_min, 1);
    SurfaceLayer* surface_layer = m_SurfaceLayer[amrex::Orientation::zlo()].get();
    if (m_coupled_sst == nullptr || surface_layer == nullptr || lev_min > finest_level) { return; }
    const amrex::MultiFab*  sst   = m_coupled_sst.get();
    const amrex::iMultiFab* valid = m_coupled_sst_valid.get();
    if (lev_min > 1) {
        auto& c = CoupledFieldsOnLevel(lev_min - 1);
        sst   = c.sst.get();
        valid = c.sst_valid.get();
    }
    for (int lev = lev_min; lev <= finest_level; ++lev) {
        auto& f = CoupledFieldsOnLevel(lev);
        const amrex::IntVect rr = refRatio(lev - 1);
        FillFromCoarser(DefineOnSurfaceLayout(f.sst, ba2d[lev], dmap[lev]), *sst, rr);
        FillFromCoarser(DefineOnSurfaceLayout(f.sst_valid, ba2d[lev], dmap[lev]), *valid, rr);
        if (finer != nullptr && finer->has_sst(lev)) {
            ApplyFinerOceanFields({f.sst.get()}, *f.sst_valid, {finer->sst[lev]},
                                  *finer->valid[lev], *finer->cover[lev]);
        }
        surface_layer->update_coupled_sst_ptr(lev, f.sst.get(), f.sst_valid.get());
        sst   = f.sst.get();
        valid = f.sst_valid.get();
    }
}

double
ERF::EvolveOneStep (double /*time*/, double /*dt_request*/)
{
    double cur_time = t_new[0];
    const int step = istep[0];

    if (start_time + cur_time >= stop_time) {
        return 0.0;
    }

    // The accumulation the first rain rate is differenced against: the
    // accumulators' state at the start of this run (zero on a cold start, the
    // checkpointed totals on a restart).
    if (m_a2o_precip_accum == nullptr && HasA2OPrecipSource()) {
        m_a2o_precip_accum = std::make_unique<amrex::MultiFab>(ba2d[0], dmap[0], 1, 0);
        m_a2o_precip_rate  = std::make_unique<amrex::MultiFab>(ba2d[0], dmap[0], 1, 0);
        SampleA2OPrecipAccumulation(*m_a2o_precip_accum);
        m_a2o_precip_rate->setVal(amrex::Real(0.0));
        m_a2o_precip_time = t_new[0];
    }
    // The same for each finer level, which the coupler may also take rain from
    if (m_a2o_precip_accum != nullptr) {
        if (static_cast<int>(m_a2o_precip_finer.size()) <= finest_level) {
            m_a2o_precip_finer.resize(finest_level + 1);
        }
        for (int lev = 1; lev <= finest_level; ++lev) {
            auto& p = m_a2o_precip_finer[lev];
            if (p.accum != nullptr || !HasA2OPrecipSource(lev)) { continue; }
            p.accum = std::make_unique<amrex::MultiFab>(ba2d[lev], dmap[lev], 1, 0);
            p.rate  = std::make_unique<amrex::MultiFab>(ba2d[lev], dmap[lev], 1, 0);
            SampleA2OPrecipAccumulation(*p.accum, lev);
            p.rate->setVal(amrex::Real(0.0));
            p.time = t_new[lev];
        }
    }

    ComputeDt(step);

    int iteration = 1;
    timeStep(0, cur_time, iteration);
    cur_time += dt[0];

    post_timestep(step, cur_time, dt[0]);

    // ****************************************************************************************
    // Write plotfiles at intermediate times
    // ****************************************************************************************
    WriteAtIntermediateTime(step, cur_time);

    return dt[0];
}

void
ERF::ConfigureDriverAtmosToOceanCoupling (bool use_coupling_driver,
                                          bool use_two_way_coupling,
                                          bool use_state_contract)
{
    m_driver_has_atm2ocn_coupling = use_coupling_driver;
    m_driver_uses_two_way_coupling = use_two_way_coupling;
    m_driver_atm2ocn_uses_state_contract = use_state_contract;
}

void
ERF::SetDriverAtmosToOceanStateContract (bool use_state_contract)
{
    m_driver_atm2ocn_uses_state_contract = use_state_contract;
}

void
ERF::GetOceanToAtmosSurfaceLayout (amrex::BoxArray& ba,
                                   amrex::DistributionMapping& dm, int lev)
{
    // The level's flattened cell layout.
    // We take ba2d[lev] directly and assert the shape the driver depends on.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        lev >= 0 && lev < static_cast<int>(ba2d.size()) && ba2d[lev].size() == grids[lev].size(),
        "ERF::GetOceanToAtmosSurfaceLayout requires the level's 2D layout after InitData.");
    ba = ba2d[lev];
    dm = dmap[lev];
}

void
ERF::GetOceanToAtmosCellCenterLonLat (const amrex::MultiFab*& lon_cc,
                                      const amrex::MultiFab*& lat_cc, int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(lon_m.size()) || lev >= static_cast<int>(lat_m.size()) ||
        lon_m[lev] == nullptr || lat_m[lev] == nullptr) {
        lon_cc = nullptr;
        lat_cc = nullptr;
        return;
    }
    lon_cc = lon_m[lev].get();
    lat_cc = lat_m[lev].get();
}

void
ERF::GetLandMask (const amrex::iMultiFab*& lmask, int lev) const
{
    if (lev < 0 || lev >= static_cast<int>(lmask_lev.size()) || lmask_lev[lev].empty() ||
        lmask_lev[lev][0] == nullptr) {
        lmask = nullptr;
        return;
    }
    lmask = lmask_lev[lev][0].get();
}

bool
ERF::HasA2OPrecipSource (int lev) const
{
    return micro != nullptr &&
           surface_precip_has_any_source(micro->Get_Surface_Precip_Accumulation_Ptrs(lev));
}

void
ERF::SampleA2OPrecipAccumulation (amrex::MultiFab& accum_2d, int lev) const
{
    // Rain, snow, graupel and hail together, as liquid water: all of it reaches
    // the ocean as fresh water. A scheme's total is taken when it has one, else
    // the sum of its species, so nothing is counted twice (the rule of the 2D
    // plotfile precipitation fields). The accumulators live in the k = klo plane
    // of the level's 3D boxes; box n of accum_2d is box n of them.
    using namespace amrex;
    const SurfacePrecipAccumulationSources src = micro->Get_Surface_Precip_Accumulation_Ptrs(lev);
    const bool has_total   = surface_precip_has_source(src.total);
    const bool has_rain    = surface_precip_has_source(src.rain);
    const bool has_snow    = surface_precip_has_source(src.snow);
    const bool has_graupel = surface_precip_has_source(src.graupel);
    const bool has_hail    = surface_precip_has_source(src.hail);
    const Real f_total   = src.total.native_to_kg_m2;
    const Real f_rain    = src.rain.native_to_kg_m2;
    const Real f_snow    = src.snow.native_to_kg_m2;
    const Real f_graupel = src.graupel.native_to_kg_m2;
    const Real f_hail    = src.hail.native_to_kg_m2;
    const int klo = geom[lev].Domain().smallEnd(2);

    for (MFIter mfi(accum_2d, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box bx = mfi.tilebox();
        auto a = accum_2d.array(mfi);
        const auto total   = has_total   ? src.total.accum->const_array(mfi)   : Array4<const Real>{};
        const auto rain    = has_rain    ? src.rain.accum->const_array(mfi)    : Array4<const Real>{};
        const auto snow    = has_snow    ? src.snow.accum->const_array(mfi)    : Array4<const Real>{};
        const auto graupel = has_graupel ? src.graupel.accum->const_array(mfi) : Array4<const Real>{};
        const auto hail    = has_hail    ? src.hail.accum->const_array(mfi)    : Array4<const Real>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real v = Real(0.0);
            if (has_total) {
                v = total(i,j,klo) * f_total;
            } else {
                if (has_rain)    { v += rain(i,j,klo)    * f_rain; }
                if (has_snow)    { v += snow(i,j,klo)    * f_snow; }
                if (has_graupel) { v += graupel(i,j,klo) * f_graupel; }
                if (has_hail)    { v += hail(i,j,klo)    * f_hail; }
            }
            a(i,j,k) = v;
        });
    }
}

void
ERF::GetFillableAtmosToOceanLanes (bool state_contract,
                                   amrex::Vector<int>& can_fill) const
{
    // Each entry restates PackAtmosphericStates' own gate for that lane, which
    // is why this lives beside it: changing a pack gate - re-enabling an #if 0
    // block included - means changing the matching line here. Report false and
    // the driver withholds the lane; report true wrongly and the ocean reads the
    // driver's prefill as an atmospheric value.
    //
    // A configuration predicate, like HasRadiation()/HasCloudWater(): the lane
    // will be written, not that any physics step has run.
    const int lev = 0;
    const bool has_moisture  = (solverChoice.moisture_type != MoistureType::None);
    const bool has_radiation = HasRadiation();
    const bool has_sfs_heat  = (!SFS_hfx3_lev.empty()  && SFS_hfx3_lev[lev]  != nullptr);
    const bool has_sfs_moist = (!SFS_q1fx3_lev.empty() && SFS_q1fx3_lev[lev] != nullptr);
    const bool has_precip    = HasA2OPrecipSource();

    if (state_contract) {
        can_fill.resize(nStateLanes, 0);
        can_fill[iUwind] = 1;                       // always packed from Vars::xvel
        can_fill[iVwind] = 1;                       // always packed from Vars::yvel
        can_fill[iPatm]  = 1;                       // always packed via getPgivenRTh
        can_fill[iTair]  = 1;                       // always packed via getTgivenRandRTh
        // #if 0 below, pending Qair (RH vs specific humidity) semantics.
        can_fill[iRH]    = 0;
        can_fill[iRain]  = has_precip ? 1 : 0;
        can_fill[iCloud] = (has_moisture &&
                            (solverChoice.moisture_indices.qc != -1 ||
                             solverChoice.moisture_indices.qi != -1)) ? 1 : 0;
        can_fill[iSWrad] = has_radiation ? 1 : 0;
        can_fill[iLWrad] = has_radiation ? 1 : 0;
    } else {
        can_fill.resize(nFluxLanes, 0);
        // tau_x/tau_y assert rather than skip, so gate on what they assert on: both
        // components, which are turned to east and north together.
        const bool has_tau = Tau[lev][TauType::tau13] != nullptr &&
                             Tau[lev][TauType::tau23] != nullptr;
        can_fill[iTauX]      = has_tau ? 1 : 0;
        can_fill[iTauY]      = has_tau ? 1 : 0;
        can_fill[iSHflux]    = has_sfs_heat  ? 1 : 0;
        can_fill[iLHflux]    = has_sfs_moist ? 1 : 0;
        can_fill[iFluxSWrad] = has_radiation ? 1 : 0;
        can_fill[iFluxLWrad] = has_radiation ? 1 : 0;
        can_fill[iFluxRain]  = has_precip ? 1 : 0;
        can_fill[iFluxEvap]  = has_sfs_moist ? 1 : 0;
    }
}

/*
  Coupling reference context (implementation-side):

  1) Legacy state-passing contract:
     Warner et al. (2010), COAWST, Fig. 5 / Block B.
     Atmosphere -> ocean fields are passed as states
     (Uwind, Vwind, Patm, RH, Tair, cloud, rain, SWrad, LWrad), while
     ocean -> atmosphere provides SST.

  2) Future direct flux-passing roadmap:
     COAWST's ATM2OCN_FLUXES pathway (documented in COAWST manuals/workshops
     and exercised in Zambon et al., 2014) motivates a direct
     stress/heat/moisture flux mode.
     COAWST code anchors:
       - Master/mct_roms_wrf.h
       - ROMS/Nonlinear/atm2ocn_flux.F
       - ROMS/Nonlinear/bulk_flux.F
     This file uses one pack entrypoint for both contract modes. The driver
     passes either the 9-lane state view or the 8-lane flux view; this routine
     branches on the active view shape so the coupling boundary keeps one
     stable solver-facing API.
*/

void
ERF::PackAtmosphericStates (amrex::Vector<amrex::MultiFab*>& states,
                            double /*time*/,
                            const amrex::MultiFab& weight_mf,
                            const amrex::iMultiFab& index_mf,
                            int max_stencil_size,
                            const amrex::MultiFab* dst_mskr,
                            int lev)
{
    using namespace amrex;

    // The stencil loops read max_stencil_size weights and 3*max_stencil_size index
    // components. Nothing else checks that the driver allocated that many, so a
    // driver/submodule version skew would read past the component count and silently
    // return garbage rather than failing.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        weight_mf.nComp() >= max_stencil_size &&
        index_mf.nComp() >= 3 * max_stencil_size,
        "PackAtmosphericStates: driver remap stencil arrays have too few components for max_stencil_size.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        weight_mf.boxArray() == index_mf.boxArray() &&
        weight_mf.DistributionMap() == index_mf.DistributionMap(),
        "PackAtmosphericStates: the weight and index arrays disagree on layout.");

    // Values for destination cells no source cell overlaps (see
    // ApplyConservativeRemap). These are standard-atmosphere placeholders, not
    // physics: they exist so the receiving model's flux formulas stay in their
    // valid domain over cells the atmosphere grid never covered. Wind is the one
    // field where zero is genuinely meaningful (calm), so it needs no special
    // value. Units are the driver contract's: Pa and K, converted downstream.
    constexpr Real fallback_pressure_pa = Real(101325.0);   // sea-level standard
    constexpr Real fallback_temp_k      = Real(288.15);     // 15 C, standard
    constexpr Real fallback_wind_ms     = Real(0.0);        // calm

    auto& cons = vars_new[lev][Vars::cons];
    auto& xvel = vars_new[lev][Vars::xvel]; // XFace
    auto& yvel = vars_new[lev][Vars::yvel]; // YFace

    const bool has_moisture  = (solverChoice.moisture_type != MoistureType::None);
    // Configured on level 0 (HasRadiation) and made on this level
    const bool has_radiation = HasRadiation() && lev < static_cast<int>(rad_fluxes.size()) &&
                               rad_fluxes[lev] != nullptr;

    amrex::ignore_unused(has_moisture, has_radiation);

    const auto& ba = cons.boxArray();
    const auto& dm = cons.DistributionMap();
    const auto& ba2d_lev = ba2d[lev];
    const int klo = ba.minimalBox().smallEnd(2);

    // Rain [kg m^-2 s^-1]: the accumulation gained since the previous pack,
    // divided by ERF time elapsed since then, then the snapshot moves here. So a
    // driver that packs once per exchange gets that exchange's mean rate exactly,
    // and one that packs after every step gets each step's. A pack at the time of
    // the previous one (nothing elapsed) repeats that pack's rate. Negative
    // differences are clamped: REMORA reads negative rain as snow.
    // Each level keeps its own snapshot (EvolveOneStep makes them).
    const bool finer_snapshot = lev > 0 && lev < static_cast<int>(m_a2o_precip_finer.size());
    MultiFab* precip_accum = (lev == 0) ? m_a2o_precip_accum.get()
                           : (finer_snapshot ? m_a2o_precip_finer[lev].accum.get() : nullptr);
    MultiFab* precip_rate_mf = (lev == 0) ? m_a2o_precip_rate.get()
                             : (finer_snapshot ? m_a2o_precip_finer[lev].rate.get() : nullptr);
    Real& precip_time = (lev == 0 || !finer_snapshot) ? m_a2o_precip_time
                                                      : m_a2o_precip_finer[lev].time;
    const MultiFab* precip_rate = precip_rate_mf;
    if (precip_rate != nullptr && t_new[lev] > precip_time) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(precip_accum->boxArray() == ba2d_lev &&
                                         precip_accum->DistributionMap() == dm,
            "PackAtmosphericStates: the level's layout changed under the precipitation snapshot.");
        MultiFab accum_now(ba2d_lev, dm, 1, 0);
        SampleA2OPrecipAccumulation(accum_now, lev);
        const Real inv_elapsed = Real(1.0) / (t_new[lev] - precip_time);
        for (MFIter mfi(accum_now, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box bx = mfi.tilebox();
            auto const& now  = accum_now.const_array(mfi);
            auto        prev = precip_accum->array(mfi);
            auto        rate = precip_rate_mf->array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                rate(i,j,k) = amrex::max(Real(0.0), now(i,j,k) - prev(i,j,k)) * inv_elapsed;
                prev(i,j,k) = now(i,j,k);
            });
        }
        precip_time = t_new[lev];
    }

    // The orientation of this level's grid, for the vectors: level 0's is kept for the
    // surface layer (SetCouplerGridRotation), a finer level's is made from its own lat/lon
    const MultiFab* cos_alpha = nullptr;
    const MultiFab* sin_alpha = nullptr;
    MultiFab cos_alpha_lev, sin_alpha_lev;
    auto set_rotation = [&] () {
        if (lev == 0) {
            SetCouplerGridRotation();
            cos_alpha = m_coupler_cos_alpha.get();
            sin_alpha = m_coupler_sin_alpha.get();
        } else if (lev < static_cast<int>(lat_m.size()) && lev < static_cast<int>(lon_m.size()) &&
                   lat_m[lev] != nullptr && lon_m[lev] != nullptr) {
            cos_alpha_lev.define(ba2d_lev, dm, 1, 0);
            sin_alpha_lev.define(ba2d_lev, dm, 1, 0);
            fill_grid_rotation(cos_alpha_lev, sin_alpha_lev, *lat_m[lev], *lon_m[lev], geom[lev]);
            cos_alpha = &cos_alpha_lev;
            sin_alpha = &sin_alpha_lev;
        }
    };

    const bool flux_mode = (states.size() == nFluxLanes);
    if (flux_mode) {
        if (verbose) {
            amrex::Print() << "ERF flux-pack: states.size()=" << states.size()
                           << " has_radiation=" << has_radiation
                           << " tau13_ptr=" << (Tau[lev][TauType::tau13] != nullptr)
                           << " tau23_ptr=" << (Tau[lev][TauType::tau23] != nullptr)
                           << " sfs_hfx3_ptr="
                           << (!SFS_hfx3_lev.empty() && SFS_hfx3_lev[lev] != nullptr)
                           << " sfs_q1fx3_ptr="
                           << (!SFS_q1fx3_lev.empty() && SFS_q1fx3_lev[lev] != nullptr)
                           << " rad_fluxes_ptr="
                           << (!rad_fluxes.empty() && rad_fluxes[lev] != nullptr)
                           << "\n";
            if (Tau[lev][TauType::tau13] != nullptr) {
                PrintFluxLaneStats("tau13_src", *Tau[lev][TauType::tau13]);
            }
            if (Tau[lev][TauType::tau23] != nullptr) {
                PrintFluxLaneStats("tau23_src", *Tau[lev][TauType::tau23]);
            }
            if (!SFS_hfx3_lev.empty() && SFS_hfx3_lev[lev] != nullptr) {
                PrintFluxLaneStats("SFS_hfx3_src", *SFS_hfx3_lev[lev]);
            }
            if (!SFS_q1fx3_lev.empty() && SFS_q1fx3_lev[lev] != nullptr) {
                PrintFluxLaneStats("SFS_q1fx3_src", *SFS_q1fx3_lev[lev]);
            }
            if (has_radiation) {
                PrintFluxLaneStats("rad_fluxes_swup_src", *rad_fluxes[lev], 0);
                PrintFluxLaneStats("rad_fluxes_swdn_src", *rad_fluxes[lev], 1);
                PrintFluxLaneStats("rad_fluxes_lwup_src", *rad_fluxes[lev], 2);
                PrintFluxLaneStats("rad_fluxes_lwdn_src", *rad_fluxes[lev], 3);
            }
        }

        //
        // NOTE: Tau tau13/tau23 already hold CONSERVATIVE stress in [N m-2] --
        //       compute_u_flux in ERF_MOSTStress.H returns rho*<u'w'>, and
        //       ComputeStress_*_N/T scale the strain by rho_bar*mu_eff or by
        //       mu_turb (= rho*K).  They must therefore be exported as-is,
        //       without another factor of density.  This also matches the
        //       SH/LH lanes below, which apply only Cp_d / L_v.
        //
        // NOTE: Tau is only allocated when diffusion is active, so the pointers
        //       have to be checked before they are dereferenced.
        //

        // The stress goes east and north at the cell centers, like the wind. A vector can
        // only be turned where both of its components are, so tau13 and tau23 are averaged
        // from the faces to the centers first; REMORA turns the stress to its own axes at
        // its rho points and averages it to its u and v points, as ROMS does with the
        // stress COAWST sends it from WRF.
        // A surface flux at this level's cells: made on it and each finer level by
        // fill(l, out) and averaged down from the levels above, so that under a finer level
        // this one holds the mean of that level's fluxes rather than its own coarse estimate
        // of them. has(l) says whether level l has the field; this level must.
        auto level_composite = [&] (int ncomp, auto&& has, auto&& fill) {
            Vector<MultiFab> per_level(finest_level + 1);
            for (int l = lev; l <= finest_level; ++l) {
                if (has(l)) {
                    per_level[l].define(ba2d[l], dmap[l], ncomp, 0);
                    fill(l, per_level[l]);
                }
            }
            for (int l = finest_level; l > lev; --l) {
                if (per_level[l].ok() && per_level[l-1].ok()) {
                    const IntVect rr = refRatio(l - 1);
                    amrex::average_down(per_level[l], per_level[l-1], 0, ncomp,
                                        IntVect(AMREX_D_DECL(rr[0], rr[1], 1)));
                }
            }
            return std::move(per_level[lev]);
        };

        const bool want_taux = iTauX < static_cast<int>(states.size()) && states[iTauX] != nullptr;
        const bool want_tauy = iTauY < static_cast<int>(states.size()) && states[iTauY] != nullptr;
        if (want_taux || want_tauy) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                Tau[lev][TauType::tau13] != nullptr && Tau[lev][TauType::tau23] != nullptr,
                "Flux-mode coupling of the surface stress requires Tau; enable diffusion or a surface_layer bc");
            set_rotation();
            // Along the grid axes on every level, then turned east and north on this one
            MultiFab tau_en = level_composite(2,
                [&] (int l) { return Tau[l][TauType::tau13] != nullptr &&
                                     Tau[l][TauType::tau23] != nullptr; },
                [&] (int l, MultiFab& out) {
                    FillEastNorth(out, *Tau[l][TauType::tau13], *Tau[l][TauType::tau23], klo,
                                  nullptr, nullptr);
                });
            RotateGridToEarth(tau_en, cos_alpha, sin_alpha);
            if (want_taux) {
                MultiFab tau_east(tau_en, amrex::make_alias, 0, 1);
                ApplyConservativeRemap(tau_east, *states[iTauX], weight_mf, index_mf,
                                       max_stencil_size, dst_mskr);
                if (verbose) { PrintFluxLaneStats("tau_east_lane", *states[iTauX]); }
            }
            if (want_tauy) {
                MultiFab tau_north(tau_en, amrex::make_alias, 1, 1);
                ApplyConservativeRemap(tau_north, *states[iTauY], weight_mf, index_mf,
                                       max_stencil_size, dst_mskr);
                if (verbose) { PrintFluxLaneStats("tau_north_lane", *states[iTauY]); }
            }
        }

        auto has_hfx = [&] (int l) {
            return l < static_cast<int>(SFS_hfx3_lev.size()) && SFS_hfx3_lev[l] != nullptr;
        };
        auto has_qfx = [&] (int l) {
            return l < static_cast<int>(SFS_q1fx3_lev.size()) && SFS_q1fx3_lev[l] != nullptr;
        };

        if (iSHflux < static_cast<int>(states.size()) && states[iSHflux] != nullptr &&
            has_hfx(lev)) {
            MultiFab tmp = level_composite(1, has_hfx, [&] (int l, MultiFab& out) {
                for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    Box bx = mfi.tilebox();
                    auto const& hfx = SFS_hfx3_lev[l]->const_array(mfi);
                    auto t = out.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        t(i,j,k) = surface_flux_diagnostics::sensible_heat_flux_wm2_from_rhotheta_flux(
                            hfx(i,j,klo));
                    });
                }
            });
            ApplyConservativeRemap(tmp, *states[iSHflux], weight_mf, index_mf, max_stencil_size, dst_mskr);
            if (verbose) { PrintFluxLaneStats("SHflux_lane", *states[iSHflux]); }
        }

        if (iLHflux < static_cast<int>(states.size()) && states[iLHflux] != nullptr &&
            has_qfx(lev)) {
            MultiFab tmp = level_composite(1, has_qfx, [&] (int l, MultiFab& out) {
                for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    Box bx = mfi.tilebox();
                    auto const& qfx = SFS_q1fx3_lev[l]->const_array(mfi);
                    auto t = out.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        t(i,j,k) = surface_flux_diagnostics::latent_heat_flux_wm2_from_rhoqv_flux(
                            qfx(i,j,klo));
                    });
                }
            });
            ApplyConservativeRemap(tmp, *states[iLHflux], weight_mf, index_mf, max_stencil_size, dst_mskr);
            if (verbose) { PrintFluxLaneStats("LHflux_lane", *states[iLHflux]); }
        }

        if (has_radiation) {
            if (iFluxSWrad < static_cast<int>(states.size()) && states[iFluxSWrad] != nullptr) {
                MultiFab tmp(ba2d_lev, dm, 1, 0);
                // REMORA applies no albedo: srflx enters its surface heat flux as the
                // net shortwave, so export SW down minus the reflected SW up
                for (MFIter mfi(tmp, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    Box bx = mfi.tilebox();
                    auto const& rad_flux = rad_fluxes[lev]->const_array(mfi);
                    auto t = tmp.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        t(i,j,k) = rad_flux(i,j,k,1) - rad_flux(i,j,k,0);
                    });
                }
                ApplyConservativeRemap(tmp, *states[iFluxSWrad], weight_mf, index_mf, max_stencil_size, dst_mskr);
                if (verbose) { PrintFluxLaneStats("SWrad_lane", *states[iFluxSWrad]); }
            }
            if (iFluxLWrad < static_cast<int>(states.size()) && states[iFluxLWrad] != nullptr) {
                MultiFab tmp(ba2d_lev, dm, 1, 0);
                for (MFIter mfi(tmp, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    Box bx = mfi.tilebox();
                    auto const& rad_flux = rad_fluxes[lev]->const_array(mfi);
                    auto t = tmp.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        t(i,j,k) = rad_flux(i,j,k,3) - rad_flux(i,j,k,2);
                    });
                }
                ApplyConservativeRemap(tmp, *states[iFluxLWrad], weight_mf, index_mf, max_stencil_size, dst_mskr);
                if (verbose) { PrintFluxLaneStats("LWrad_lane", *states[iFluxLWrad]); }
            }
        }

        if (iFluxEvap < static_cast<int>(states.size()) && states[iFluxEvap] != nullptr &&
            has_qfx(lev)) {
            MultiFab tmp = level_composite(1, has_qfx, [&] (int l, MultiFab& out) {
                for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    Box bx = mfi.tilebox();
                    auto const& qfx = SFS_q1fx3_lev[l]->const_array(mfi);
                    auto t = out.array(mfi);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        t(i,j,k) = qfx(i,j,klo);
                    });
                }
            });
            ApplyConservativeRemap(tmp, *states[iFluxEvap], weight_mf, index_mf, max_stencil_size, dst_mskr);
            if (verbose) { PrintFluxLaneStats("evap_lane", *states[iFluxEvap]); }
        }

        if (precip_rate != nullptr && states[iFluxRain] != nullptr) {
            ApplyConservativeRemap(*precip_rate, *states[iFluxRain], weight_mf, index_mf, max_stencil_size, dst_mskr);
            if (verbose) { PrintFluxLaneStats("rain_lane", *states[iFluxRain]); }
        }
        return;
    }

    // --- Uwind + Vwind, east and north at the cell centers of the lowest level ---
    if ((iUwind < static_cast<int>(states.size()) && states[iUwind] != nullptr) ||
        (iVwind < static_cast<int>(states.size()) && states[iVwind] != nullptr)) {

        set_rotation();
        MultiFab wind_en(ba2d_lev, dm, 2, 0);  // comp0 = east, comp1 = north
        FillEastNorth(wind_en, xvel, yvel, klo, cos_alpha, sin_alpha);

        if (iUwind < static_cast<int>(states.size()) && states[iUwind] != nullptr) {
            MultiFab u_east(wind_en, amrex::make_alias, 0, 1);
            ApplyConservativeRemap(u_east, *states[iUwind], weight_mf, index_mf,
                                   max_stencil_size, nullptr, fallback_wind_ms);
        }

        if (iVwind < static_cast<int>(states.size()) && states[iVwind] != nullptr) {
            MultiFab v_north(wind_en, amrex::make_alias, 1, 1);
            ApplyConservativeRemap(v_north, *states[iVwind], weight_mf, index_mf,
                                   max_stencil_size, nullptr, fallback_wind_ms);
        }
    }

    // --- Patm ---
    if (iPatm < static_cast<int>(states.size()) && states[iPatm] != nullptr) {
        MultiFab tmp(ba2d_lev, dm, 1, 0);
        for (MFIter mfi(tmp, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box bx = mfi.tilebox();
            auto const& c = cons.const_array(mfi);
            auto         t = tmp.array(mfi);
            if (has_moisture) {
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    const Real qv = c(i,j,k,RhoQ1_comp) / c(i,j,k,Rho_comp);
                    t(i,j,k) = getPgivenRTh(c(i,j,k,RhoTheta_comp), qv);
                });
            } else {
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    t(i,j,k) = getPgivenRTh(c(i,j,k,RhoTheta_comp));
                });
            }
        }
        ApplyConservativeRemap(tmp, *states[iPatm], weight_mf, index_mf, max_stencil_size, dst_mskr,
                               fallback_pressure_pa);
    }

    // --- Tair ---
    if (iTair < static_cast<int>(states.size()) && states[iTair] != nullptr) {
        MultiFab tmp(ba2d_lev, dm, 1, 0);
        for (MFIter mfi(tmp, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box bx = mfi.tilebox();
            auto const& c = cons.const_array(mfi);
            auto         t = tmp.array(mfi);
            if (has_moisture) {
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    const Real qv = c(i,j,k,RhoQ1_comp) / c(i,j,k,Rho_comp);
                    t(i,j,k) = getTgivenRandRTh(c(i,j,k,Rho_comp), c(i,j,k,RhoTheta_comp), qv);
                });
            } else {
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    t(i,j,k) = getTgivenRandRTh(c(i,j,k,Rho_comp), c(i,j,k,RhoTheta_comp));
                });
            }
        }
        ApplyConservativeRemap(tmp, *states[iTair], weight_mf, index_mf, max_stencil_size, dst_mskr,
                               fallback_temp_k);
    }

    // --- Humidity/Cloud/Rain ---
    if (has_moisture) {
#if 0
        if (iRH < static_cast<int>(states.size()) && states[iRH] != nullptr) {
            MultiFab tmp(ba2d_lev, dm, 1, 0);
            for (MFIter mfi(tmp, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                Box bx = mfi.tilebox();
                auto const& c = cons.const_array(mfi);
                auto         t = tmp.array(mfi);
                const SatMethod sat_method = SolverChoice::saturation_method;
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    const Real qv = c(i,j,k,RhoQ1_comp) / c(i,j,k,Rho_comp);
                    const Real p_pa = getPgivenRTh(c(i,j,k,RhoTheta_comp), qv);
                    const Real temp = getTgivenRandRTh(c(i,j,k,Rho_comp), c(i,j,k,RhoTheta_comp), qv);
                    Real qsat = Real(0.0);
                    erf_qsatw(temp, p_pa * Real(0.01), qsat, sat_method);
                    t(i,j,k) = amrex::max(Real(0.0), amrex::min(Real(1.0),
                                                                 qv / amrex::max(qsat, Real(1.0e-12))));
                });
            }
            IntVect ratio = ba2d_lev.minimalBox().length() / states[iRH]->boxArray().minimalBox().length();
            amrex::average_down(tmp, *states[iRH], 0, 1, ratio);
        }
#else
        amrex::ignore_unused(iRH);
        // Avoiding unexercised moist assumptions: retain the driver-prefilled
        // humidity lane until live ERF->REMORA Qair semantics are made explicit.
#endif
        if (iCloud < static_cast<int>(states.size()) && states[iCloud] != nullptr) {
            const int qc_idx = solverChoice.moisture_indices.qc;
            const int qi_idx = solverChoice.moisture_indices.qi;
            if (qc_idx != -1 || qi_idx != -1) {
                MultiFab tmp(ba2d_lev, dm, 1, 0);
                const Real cf = amrex::max(Real(0.0), amrex::min(Real(1.0), cloud_fraction(0.0)));
                amrex::ignore_unused(cf); // keep diagnostic computation active for consistency with ERF scalar stats
                for (MFIter mfi(tmp, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    Box bx = mfi.tilebox();
                    auto const& c = cons.const_array(mfi);
                    auto t = tmp.array(mfi);
                    const int khi = ba.minimalBox().bigEnd(2);
                    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                        int cloudy = 0;
                        for (int kk = klo; kk <= khi; ++kk) {
                            const Real rho = c(i,j,kk,Rho_comp);
                            const Real qc = (qc_idx != -1) ? c(i,j,kk,qc_idx) / rho : Real(0.0);
                            const Real qi = (qi_idx != -1) ? c(i,j,kk,qi_idx) / rho : Real(0.0);
                            if (qc + qi > Real(0.0)) { cloudy = 1; break; }
                        }
                        t(i,j,k) = static_cast<Real>(cloudy);
                    });
                }
                ApplyConservativeRemap(tmp, *states[iCloud], weight_mf, index_mf, max_stencil_size, dst_mskr);
            }
        }
    }
    // No moisture: leave the RH and Cloud slabs at their driver-pre-filled values.

    // --- Rain ---
    // Without a precipitating microphysics scheme the slab keeps its prefill.
    if (precip_rate != nullptr && iRain < static_cast<int>(states.size()) && states[iRain] != nullptr) {
        ApplyConservativeRemap(*precip_rate, *states[iRain], weight_mf, index_mf, max_stencil_size, dst_mskr);
    }

    // --- Radiation ---
    if (has_radiation) {
        if (iSWrad < static_cast<int>(states.size()) && states[iSWrad] != nullptr) {
            MultiFab tmp(ba2d_lev, dm, 1, 0);
            // REMORA applies no albedo: srflx enters its surface heat flux as the
            // net shortwave, so export SW down minus the reflected SW up
            for (MFIter mfi(tmp, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                Box bx = mfi.tilebox();
                auto const& rad_flux = rad_fluxes[lev]->const_array(mfi);
                auto t = tmp.array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
                    t(i,j,k) = rad_flux(i,j,k,1) - rad_flux(i,j,k,0);
                });
            }
            ApplyConservativeRemap(tmp, *states[iSWrad], weight_mf, index_mf, max_stencil_size, dst_mskr);
        }
        if (iLWrad < static_cast<int>(states.size()) && states[iLWrad] != nullptr) {
            MultiFab tmp(ba2d_lev, dm, 1, 0);
            tmp.ParallelCopy(*rad_fluxes[lev], 3, 0, 1);
            ApplyConservativeRemap(tmp, *states[iLWrad], weight_mf, index_mf, max_stencil_size, dst_mskr);
        }
    }
}

void
ERF::SetCouplerGridRotation ()
{
    // From lat/lon when ERF has them; made again whenever level 0's layout has changed
    if (!lat_m.empty() && !lon_m.empty() && lat_m[0] != nullptr && lon_m[0] != nullptr) {
        if (m_coupler_cos_alpha == nullptr) {
            m_coupler_cos_alpha = std::make_unique<amrex::MultiFab>();
            m_coupler_sin_alpha = std::make_unique<amrex::MultiFab>();
        }
        // Remade in place, so the surface layer, which borrows them, never holds a freed one
        if (!m_coupler_cos_alpha->ok() || m_coupler_cos_alpha->boxArray() != ba2d[0] ||
            m_coupler_cos_alpha->DistributionMap() != dmap[0]) {
            for (auto* mf : {m_coupler_cos_alpha.get(), m_coupler_sin_alpha.get()}) {
                mf->clear();
                mf->define(ba2d[0], dmap[0], 1, 0);
            }
            fill_grid_rotation(*m_coupler_cos_alpha, *m_coupler_sin_alpha,
                               *lat_m[0], *lon_m[0], geom[0]);
        }
        return;
    }
    // Without lat/lon ERF cannot know its orientation, and takes its grid axes as east and
    // north, which an idealized Cartesian case means anyway; said once
    if (!m_warned_coupler_no_latlon) {
        m_warned_coupler_no_latlon = true;
        amrex::Print() << "ERF has no latitude and longitude, so it takes its grid axes as east "
                       << "and north for the vectors it exchanges with the ocean coupler."
                       << std::endl;
    }
}

void
ERF::ApplyOceanSurfaceStateOnLevels (const amrex::Vector<amrex::Vector<amrex::MultiFab*>>& state,
                                     const amrex::Vector<const amrex::iMultiFab*>& erf_coverage,
                                     const amrex::Vector<const amrex::MultiFab*>& cover_fraction,
                                     double time)
{
    if (state.empty()) { return; }
    const int nlev = static_cast<int>(state.size());
    FinerOceanState finer;
    finer.sst.assign(nlev, nullptr);
    finer.east.assign(nlev, nullptr);
    finer.north.assign(nlev, nullptr);
    finer.valid.assign(nlev, nullptr);
    finer.cover.assign(nlev, nullptr);
    for (int lev = 1; lev < nlev; ++lev) {
        const auto& s = state[lev];
        if (s.empty() || lev >= static_cast<int>(erf_coverage.size()) || erf_coverage[lev] == nullptr ||
            lev >= static_cast<int>(cover_fraction.size()) || cover_fraction[lev] == nullptr) {
            continue;
        }
        finer.valid[lev] = erf_coverage[lev];
        finer.cover[lev] = cover_fraction[lev];
        finer.sst[lev] = s[0];
        if (s.size() > 2) {
            finer.east[lev]  = s[1];
            finer.north[lev] = s[2];
        }
    }
    ApplyOceanSurfaceState(state[0], time, erf_coverage.empty() ? nullptr : erf_coverage[0], &finer);
}

void
ERF::ApplyOceanSurfaceState (const amrex::Vector<amrex::MultiFab*>& state,
                             double time,
                             const amrex::iMultiFab* erf_coverage,
                             const FinerOceanState* finer)
{
    // The surface current (state[1], state[2]), on every call: the coupler hands over the
    // current of its last exchange, and turning it to the grid faces is cheap
    if (solverChoice.use_coupled_currents) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            state.size() > 2 && state[1] != nullptr && state[2] != nullptr,
            "erf.use_coupled_currents is set, but the coupler supplied no surface current.");
        SurfaceLayer* surface_layer = m_SurfaceLayer[amrex::Orientation::zlo()].get();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(surface_layer && surface_layer->use_surface_current(),
            "erf.use_coupled_currents needs a surface layer at the z-low face.");
        SetCouplerGridRotation();
        // ERF's own copies, which the surface layer keeps to set the current again on a
        // regrid; on the layout the coupler is told to use, made again if that changes
        amrex::BoxArray ba;
        amrex::DistributionMapping dm;
        GetOceanToAtmosSurfaceLayout(ba, dm);
        if (m_coupled_current_east == nullptr || m_coupled_current_east->boxArray() != ba ||
            m_coupled_current_east->DistributionMap() != dm) {
            m_coupled_current_east  = std::make_unique<amrex::MultiFab>(ba, dm, 1, 0);
            m_coupled_current_north = std::make_unique<amrex::MultiFab>(ba, dm, 1, 0);
            m_coupled_current_valid = std::make_unique<amrex::iMultiFab>(ba, dm, 1, 0);
        }
        // A plain copy when the coupler uses that layout, as it should; else a parallel one
        auto copy_in = [&] (auto& dst, const auto& src) {
            if (src.boxArray() == dst.boxArray() && src.DistributionMap() == dst.DistributionMap()) {
                amrex::Copy(dst, src, 0, 0, 1, 0);
            } else {
                dst.ParallelCopy(src, 0, 0, 1);
            }
        };
        copy_in(*m_coupled_current_east, *state[1]);
        copy_in(*m_coupled_current_north, *state[2]);
        // No coverage means no cell is covered, as for the SST
        m_coupled_current_valid->setVal(0);
        if (erf_coverage != nullptr) {
            copy_in(*m_coupled_current_valid, *erf_coverage);
        }
        surface_layer->update_coupled_surface_current(0, *m_coupled_current_east,
                                                      *m_coupled_current_north,
                                                      m_coupled_current_valid.get(),
                                                      m_coupler_cos_alpha.get(),
                                                      m_coupler_sin_alpha.get());
        FillCoupledCurrentOnFinerLevels(1, finer);
    } else if (state.size() > 2 && state[1] != nullptr && state[2] != nullptr &&
               !m_warned_coupled_current_declined) {
        m_warned_coupled_current_declined = true;
        amrex::Print() << "ERF::ApplyOceanSurfaceState was given a surface current but "
                       << "erf.use_coupled_currents is not set; the current is being "
                       << "discarded and the surface stress uses the absolute wind."
                       << std::endl;
    }

    // The gate is "is coupled SST configured"
    if (!solverChoice.use_coupled_sst) {
        if (!m_warned_coupled_sst_declined) {
            m_warned_coupled_sst_declined = true;
            amrex::Print() << "ERF::ApplyOceanSurfaceState was called but "
                           << "erf.use_coupled_sst is not set; the ocean SST is "
                           << "being discarded. Set erf.use_coupled_sst = 1."
                           << std::endl;
        }
        return;
    }

    if (state.empty() || state[0] == nullptr) { return; }

    if (m_coupled_sst == nullptr) {
        amrex::BoxArray ba;
        amrex::DistributionMapping dm;
        GetOceanToAtmosSurfaceLayout(ba, dm);
        // No ghost cells: SurfaceLayer::fill_tsurf_with_coupled_sst copies the SST and its
        // coverage into temporaries with the halo of t_surf, filled from the valid cells
        // that own it, so ghosts here would never be read.
        m_coupled_sst       = std::make_unique<amrex::MultiFab> (ba, dm, 1, 0);
        m_coupled_sst_valid = std::make_unique<amrex::iMultiFab>(ba, dm, 1, 0);
    }

    // Zero coverage first: a cell the driver does not write this call must not
    // inherit the previous call's coverage flag.
    m_coupled_sst_valid->setVal(0);
    m_coupled_sst->ParallelCopy(*state[0], 0, 0, 1);
    if (erf_coverage != nullptr) {
        m_coupled_sst_valid->ParallelCopy(*erf_coverage, 0, 0, 1);
    }

    // Coupled SST is only consumed by the bottom z face.
    if (m_SurfaceLayer[amrex::Orientation::zlo()]) {
        m_SurfaceLayer[amrex::Orientation::zlo()]->update_coupled_sst_ptr(
            0, m_coupled_sst.get(), m_coupled_sst_valid.get());
        FillCoupledSSTOnFinerLevels(1, finer);
    }

    // Diagnostics only from here on. The driver calls this once per exchange with
    // that exchange's SST, which REMORA has already checked on its wet cells when
    // it packed it, so run this on the first call and at erf.v >= 2 only.
    // verbose is a ParmParse value, so every rank returns together.
    if (m_checked_coupled_sst && verbose < 2) { return; }
    m_checked_coupled_sst = true;

    // One pass over the covered cells: the driver's flag, ERF water with a wet
    // ocean donor (it reports the others, and why, when it builds its weights).
    // Count, min/max, and the cells outside the range, NaN included, with one of
    // them named: the smallest flat (i,j) index, the same cell under any
    // decomposition. The range test is !(lo <= v <= hi) because every comparison
    // with NaN is false, and a min/max reduction cannot be trusted to carry a NaN.
    // In the driver path this can only fire after REMORA's own wet-cell check
    // has: the O2A SST is a weighted mean of wet REMORA values.
    constexpr amrex::Real sst_lo = amrex::Real(260.0);
    constexpr amrex::Real sst_hi = amrex::Real(320.0);
    constexpr amrex::Real min_sentinel = std::numeric_limits<amrex::Real>::max();
    constexpr amrex::Real max_sentinel = std::numeric_limits<amrex::Real>::lowest();
    constexpr amrex::Long no_cell = std::numeric_limits<amrex::Long>::max();
    const amrex::Box domain = m_coupled_sst->boxArray().minimalBox();
    const amrex::Long nx = domain.length(0);

    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpSum,
                     amrex::ReduceOpMin, amrex::ReduceOpMax, amrex::ReduceOpMin> ops;
    amrex::ReduceData<amrex::Long, amrex::Long, amrex::Long,
                      amrex::Real, amrex::Real, amrex::Long> data(ops);
    using Tuple = typename decltype(data)::Type;
    for (amrex::MFIter mfi(*m_coupled_sst); mfi.isValid(); ++mfi) {
        const auto sst_arr   = m_coupled_sst->const_array(mfi);
        const auto valid_arr = m_coupled_sst_valid->const_array(mfi);
        const auto lo = amrex::lbound(domain);
        ops.eval(mfi.validbox(), data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> Tuple
            {
                const amrex::Real v = sst_arr(i,j,k);
                const bool covered = valid_arr(i,j,k) != 0;
                const bool bad = covered && !(v >= sst_lo && v <= sst_hi);
                const bool nan = covered && (v != v);
                const amrex::Long flat = amrex::Long(j - lo.y) * nx + amrex::Long(i - lo.x);
                return { covered ? amrex::Long(1) : amrex::Long(0),
                         bad ? amrex::Long(1) : amrex::Long(0),
                         nan ? amrex::Long(1) : amrex::Long(0),
                         covered ? v : min_sentinel,
                         covered ? v : max_sentinel,
                         bad ? flat : no_cell };
            });
    }
    auto r = data.value(ops);
    amrex::Long counts[3] = {amrex::get<0>(r), amrex::get<1>(r), amrex::get<2>(r)};
    amrex::Real cov_min = amrex::get<3>(r);
    amrex::Real cov_max = amrex::get<4>(r);
    amrex::Long first   = amrex::get<5>(r);
    amrex::ParallelDescriptor::ReduceLongSum(counts, 3);
    amrex::ParallelDescriptor::ReduceRealMin(cov_min);
    amrex::ParallelDescriptor::ReduceRealMax(cov_max);
    amrex::ParallelDescriptor::ReduceLongMin(first);
    const amrex::Long n_valid = counts[0];
    const amrex::Long n_bad   = counts[1];
    const amrex::Long n_nan   = counts[2];

    if (n_valid == 0) {
        amrex::Print() << "Coupled SST apply at t=" << time
                       << " s: no ERF cell has an ocean donor; the lower-boundary "
                       << "SST/TSK data stands everywhere." << std::endl;
        return;
    }
    amrex::Print() << "Coupled SST apply at t=" << time
                   << " s: covered " << n_valid << " of " << m_coupled_sst->boxArray().numPts()
                   << " surface cells, min/max over covered = "
                   << cov_min << " / " << cov_max << " K" << std::endl;

    // Warn the first time, and at erf.v >= 2 again only when it gets worse: a new
    // extreme past the last one reported, or more NaN cells. All inputs are
    // reduced, so every rank takes the branch together.
    const bool worse = cov_min < m_warned_coupled_sst_min || cov_max > m_warned_coupled_sst_max ||
                       n_nan > m_warned_coupled_sst_nan;
    if (n_bad > 0 && worse) {
        m_warned_coupled_sst_min = std::min(m_warned_coupled_sst_min, cov_min);
        m_warned_coupled_sst_max = std::max(m_warned_coupled_sst_max, cov_max);
        m_warned_coupled_sst_nan = std::max(m_warned_coupled_sst_nan, n_nan);

        const amrex::IntVect ex(domain.smallEnd(0) + static_cast<int>(first % nx),
                                domain.smallEnd(1) + static_cast<int>(first / nx), 0);
        const auto here = amrex::get_cell_data(*m_coupled_sst, ex);  // empty off the owner
        amrex::Real ex_value = here.empty() ? std::numeric_limits<amrex::Real>::max() : here[0];
        amrex::ParallelDescriptor::ReduceRealMin(ex_value);

        amrex::Print() << "WARNING: coupled SST at t=" << time << " s outside [" << sst_lo
                       << ", " << sst_hi << "] K on " << n_bad << " of " << n_valid
                       << " covered cells (" << n_nan << " NaN; min/max " << cov_min << " / "
                       << cov_max << " K; e.g. ERF (" << ex[0] << "," << ex[1] << ") = "
                       << ex_value << " K)." << std::endl;
    }
}
