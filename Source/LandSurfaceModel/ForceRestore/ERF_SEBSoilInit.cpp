#include <algorithm>
#include <cmath>
#include <limits>

#include <AMReX.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_MFIter.H>
#include <AMReX_Math.H>
#include <AMReX_Reduce.H>

#include "ERF_SEBLandMask.H"
#include "ERF_SEBSoilInit.H"

using namespace amrex;

bool
seb_soil_layer_weights (const Vector<Real>& thickness, const Real depth, Vector<Real>& weights)
{
    weights.clear();
    if (thickness.empty() || !(std::isfinite(depth) && depth > Real(0.0))) { return false; }

    Vector<Real> overlap(thickness.size(), Real(0.0));
    Real top = Real(0.0);     // depth of the top of layer n
    Real covered = Real(0.0); // sum of the overlaps
    for (int n = 0; n < static_cast<int>(thickness.size()); ++n) {
        if (!(std::isfinite(thickness[n]) && thickness[n] > Real(0.0))) { return false; }
        const Real bottom = top + thickness[n];
        overlap[n] = std::max(Real(0.0), std::min(bottom, depth) - top);
        covered += overlap[n];
        top = bottom;
    }
    if (covered < depth * (Real(1.0) - seb_soil_depth_rel_tol)) { return false; }

    weights.resize(thickness.size());
    for (int n = 0; n < static_cast<int>(thickness.size()); ++n) {
        weights[n] = overlap[n] / covered;
    }
    return true;
}

SEBSoilInitReport
seb_init_soil_moisture_from_file (MultiFab& q, const MultiFab& file_moisture,
                                  const Vector<Real>& weights, const iMultiFab* land_mask,
                                  const Real q_lo, const Real q_hi)
{
    if (q.boxArray() != file_moisture.boxArray() ||
        q.DistributionMap() != file_moisture.DistributionMap()) {
        Abort("seb_init_soil_moisture_from_file: the file's soil moisture is not on the grids "
              "of the balance's soil water");
    }
    const int nlayers = static_cast<int>(weights.size());
    if (nlayers < 1 || nlayers != file_moisture.nComp()) {
        Abort("seb_init_soil_moisture_from_file: " + std::to_string(nlayers) +
              " layer weight(s) for a soil moisture field of " +
              std::to_string(file_moisture.nComp()) + " layer(s)");
    }
    seb_assert_land_mask_layout(land_mask, q, "seb_init_soil_moisture_from_file");

    // The weights on the device; the vector outlives the kernels below.
    Gpu::DeviceVector<Real> weights_d(nlayers);
    Gpu::copy(Gpu::hostToDevice, weights.begin(), weights.end(), weights_d.begin());
    const Real* w = weights_d.data();

    // One pass: the mean, the copy and the counts. A refused column is left as it was, so
    // the caller's message is the only effect of a bad value.
    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpMin, ReduceOpMax, ReduceOpMax> reduce_op;
    ReduceData<Long, Long, Real, Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;
    const Real huge = std::numeric_limits<Real>::max();
    // The single-precision allowance at the two bounds (seb_soil_value_rel_tol)
    const Real q_lo_ok = q_lo - seb_soil_value_rel_tol * std::abs(q_lo);
    const Real q_hi_ok = q_hi + seb_soil_value_rel_tol * std::abs(q_hi);

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(q, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real>& dst = q.array(mfi);
        const Array4<const Real>& file = file_moisture.const_array(mfi);
        const SEBLandMaskView mask = seb_land_mask_view(land_mask, mfi);
        reduce_op.eval(bx, reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            if (mask.water(i, j)) { return {Long(0), Long(0), huge, -huge, -huge}; }
            Real mean = Real(0.0);
            Real lowest = huge;    // of the layers the mean is made of
            Real highest = -huge;
            for (int n = 0; n < nlayers; ++n) {
                // A layer below the depth has no weight and is not read
                if (w[n] > Real(0.0)) {
                    const Real value = file(i, j, k, n);
                    mean += w[n] * value;
                    lowest = amrex::min(lowest, value);
                    highest = amrex::max(highest, value);
                }
            }
            if (!amrex::Math::isfinite(mean)) { return {Long(0), Long(1), huge, -huge, -huge}; }
            // The weights sum to one only to rounding, so the sum of a uniform profile can
            // be one unit in the last place off the layer value. A mean lies between the
            // lowest and the highest of its layers: a profile that sits on a bound of the
            // usable range (water content 1, or the porosity, in every layer) is then on it.
            mean = amrex::min(amrex::max(mean, lowest), highest);
            if (mean < q_lo_ok || mean > q_hi_ok) { return {Long(0), Long(1), huge, -huge, mean}; }
            // Inside the allowance: the bound itself, so no column starts outside the range
            mean = amrex::min(amrex::max(mean, q_lo), q_hi);
            dst(i, j, k) = mean;
            return {Long(1), Long(0), mean, mean, -huge};
        });
    }

    // The reduction is read here, before weights_d goes out of scope; value() synchronizes
    const ReduceTuple result = reduce_data.value(reduce_op);
    SEBSoilInitReport report;
    report.n_set = amrex::get<0>(result);
    report.n_refused = amrex::get<1>(result);
    report.q_min = amrex::get<2>(result);
    report.q_max = amrex::get<3>(result);
    report.q_refused_max = amrex::get<4>(result);
    return report;
}
