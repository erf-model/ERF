#include <AMReX.H>
#include <AMReX_Arena.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// TwoStream column-physics regression checker.
//
// Reads a plotfile written after at least one slow step of a TwoStream
// radiation run and verifies the vertical structure of the per-level
// heating rates that the two-stream sweep wrote into qsrc_sw / qsrc_lw:
//
//   1. both fields exist and are finite everywhere;
//   2. shortwave heating is non-negative in every cell (the direct beam
//      only loses energy on the way down) and strictly positive somewhere;
//   3. shortwave heating in the top layer exceeds that in the bottom layer:
//      the beam is strongest at the top and the air densest at the bottom,
//      so a sweep that entered the column at k = 0 would invert this;
//   4. the top layer is the strongest longwave cooling layer in the column
//      (cooling to space) and it cools, i.e. qsrc_lw < 0 there;
//   5. the column-integrated longwave tendency is a net cooling.
//
// When given SLM's 3D and 2D plotfiles as two extra arguments, it also
// verifies that the four physical direct/diffuse VIS/NIR fields SLM received
// reconstruct its nonzero total downwelling shortwave in every column.
//
// Checks 3 and 4 fail if the sweep runs upside down; check 4 also fails if
// the LW heating-rate sign is flipped. The domain is expected to be a
// single box in the vertical (amr.max_grid_size_z >= n_cell_z).

namespace {

using amrex::MultiFab;
using amrex::PlotFileData;
using amrex::Real;

int fail (const std::string& message)
{
    std::cerr << "TwoStreamRadiationCheck: FAIL: " << message << "\n";
    return 1;
}

bool has_variable (const PlotFileData& plotfile, const std::string& name)
{
    const auto& names = plotfile.varNames();
    return std::find(names.begin(), names.end(), name) != names.end();
}

// PlotFileData::get() hands back a MultiFab in The_Arena, which is device
// memory in a GPU build, so the host scans below cannot read it directly.
MultiFab to_host (const MultiFab& mf)
{
    MultiFab host_mf(mf.boxArray(), mf.DistributionMap(), mf.nComp(), 0,
                     amrex::MFInfo().SetArena(amrex::The_Pinned_Arena()));
    amrex::Copy(host_mf, mf, 0, 0, mf.nComp(), 0);
    amrex::Gpu::streamSynchronize();
    return host_mf;
}

// Horizontal mean of a field at each k of the level-0 domain.
std::vector<Real> horizontal_mean_profile (const MultiFab& mf_in, const amrex::Box& domain)
{
    const MultiFab mf = to_host(mf_in);
    const int kmin = domain.smallEnd(2);
    const int kmax = domain.bigEnd(2);
    const int nz = kmax - kmin + 1;
    std::vector<Real> sum(nz, Real(0.0));
    std::vector<Real> count(nz, Real(0.0));

    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        const auto& arr = mf.const_array(mfi);
        const auto lo = amrex::lbound(bx);
        const auto hi = amrex::ubound(bx);
        for (int k = lo.z; k <= hi.z; ++k) {
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    sum[k - kmin] += arr(i, j, k);
                    count[k - kmin] += Real(1.0);
                }
            }
        }
    }
    amrex::ParallelDescriptor::ReduceRealSum(sum.data(), nz);
    amrex::ParallelDescriptor::ReduceRealSum(count.data(), nz);
    for (int k = 0; k < nz; ++k) {
        sum[k] = (count[k] > Real(0.0)) ? sum[k] / count[k] : Real(0.0);
    }
    return sum;
}

// Returns an empty string when every valid cell is finite, and otherwise a
// description of the first offending cell. CI only sees this message, so it
// has to say where the bad value is, not just that one exists.
std::string first_nonfinite (const MultiFab& mf_in)
{
    // Device-side test first, if inf/nan found pull the field to the host to
    // locate the culprit.
    if (!mf_in.contains_nan(0, mf_in.nComp(), 0) &&
        !mf_in.contains_inf(0, mf_in.nComp(), 0)) {
        return std::string();
    }

    const MultiFab mf = to_host(mf_in);
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        const auto& arr = mf.const_array(mfi);
        const auto lo = amrex::lbound(bx);
        const auto hi = amrex::ubound(bx);
        for (int k = lo.z; k <= hi.z; ++k) {
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    const Real v = arr(i, j, k);
                    if (!std::isfinite(v)) {
                        return "value " + std::to_string(v) + " at (i,j,k) = (" +
                               std::to_string(i) + "," + std::to_string(j) + "," +
                               std::to_string(k) + ")";
                    }
                }
            }
        }
    }
    return std::string();
}

// The four fields are what TwoStream actually handed SLM; net_swdn1 is what
// SLM formed from them. Besides checking conservation, require physical values
// so four copies of lsm_undefined cannot satisfy the sum accidentally.
int check_slm_shortwave (const std::string& component_plotfile_path,
                         const std::string& total_plotfile_path, int lev)
{
    if (!amrex::FileExists(component_plotfile_path + "/Header")) {
        return fail("no SLM component plotfile at " + component_plotfile_path);
    }
    if (!amrex::FileExists(total_plotfile_path + "/Header")) {
        return fail("no SLM surface plotfile at " + total_plotfile_path);
    }
    PlotFileData components_plotfile(component_plotfile_path);
    PlotFileData total_plotfile(total_plotfile_path);
    if (lev < 0 || lev > components_plotfile.finestLevel() ||
        lev > total_plotfile.finestLevel()) {
        return fail("SLM shortwave plotfiles do not both have level " + std::to_string(lev));
    }

    constexpr std::array<const char*, 4> component_names = {
        "SW_dw_dir_vis", "SW_dw_dir_nir", "SW_dw_dif_vis", "SW_dw_dif_nir"};
    for (const char* name : component_names) {
        if (!has_variable(components_plotfile, name)) {
            return fail("SLM component plotfile has no " + std::string(name));
        }
    }
    if (!has_variable(total_plotfile, "net_swdn1")) {
        return fail("SLM surface plotfile has no net_swdn1");
    }

    std::array<MultiFab, 4> component_fields;
    for (int n = 0; n < static_cast<int>(component_names.size()); ++n) {
        component_fields[n] = to_host(components_plotfile.get(lev, component_names[n]));
        const std::string bad = first_nonfinite(component_fields[n]);
        if (!bad.empty()) {
            return fail(std::string(component_names[n]) + " is not finite: " + bad);
        }
    }
    MultiFab total = to_host(total_plotfile.get(lev, "net_swdn1"));
    const std::string total_bad = first_nonfinite(total);
    if (!total_bad.empty()) { return fail("net_swdn1 is not finite: " + total_bad); }

    const int component_k = components_plotfile.probDomain(lev).bigEnd(2);
    const int total_k = total_plotfile.probDomain(lev).smallEnd(2);
    amrex::BoxList flat = component_fields[0].boxArray().boxList();
    for (amrex::Box& b : flat) { b.setRange(2, total_k); }
    if (amrex::BoxArray(std::move(flat)) != total.boxArray() ||
        component_fields[0].DistributionMap() != total.DistributionMap()) {
        return fail("SLM shortwave component and surface plotfiles have different horizontal grids");
    }

    bool saw_positive_total = false;
    for (amrex::MFIter mfi(component_fields[0]); mfi.isValid(); ++mfi) {
        const amrex::Box plane = amrex::makeSlab(mfi.validbox(), 2, component_k);
        std::array<amrex::Array4<const Real>, 4> values;
        for (int n = 0; n < static_cast<int>(component_fields.size()); ++n) {
            values[n] = component_fields[n].const_array(mfi);
        }
        const auto total_values = total.const_array(mfi);
        const auto lo = amrex::lbound(plane);
        const auto hi = amrex::ubound(plane);
        for (int j = lo.y; j <= hi.y; ++j) {
            for (int i = lo.x; i <= hi.x; ++i) {
                Real sum = Real(0.0);
                for (int n = 0; n < static_cast<int>(values.size()); ++n) {
                    const Real value = values[n](i, j, component_k);
                    if (value < Real(0.0)) {
                        return fail(std::string(component_names[n]) + " is negative at (i,j) = (" +
                                    std::to_string(i) + "," + std::to_string(j) + "): " +
                                    std::to_string(value));
                    }
                    sum += value;
                }
                const Real expected = total_values(i, j, total_k);
                if (expected < Real(0.0)) {
                    return fail("net_swdn1 is negative at (i,j) = (" + std::to_string(i) + "," +
                                std::to_string(j) + "): " + std::to_string(expected));
                }
                saw_positive_total = saw_positive_total || expected > Real(0.0);
                const Real scale = std::max({Real(1.0), std::abs(sum), std::abs(expected)});
                const Real tolerance = Real(64.0) * std::numeric_limits<Real>::epsilon() * scale;
                if (std::abs(sum - expected) > tolerance) {
                    return fail("SLM shortwave components sum to " + std::to_string(sum) +
                                " but net_swdn1 is " + std::to_string(expected) +
                                " at (i,j) = (" + std::to_string(i) + "," +
                                std::to_string(j) + ")");
                }
            }
        }
    }
    if (!saw_positive_total) {
        return fail("SLM net_swdn1 is zero everywhere; the shortwave check is vacuous");
    }
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::cout << "TwoStreamRadiationCheck: SLM shortwave partition PASS\n";
    }
    return 0;
}

int run_checks (const std::string& plotfile_path, int lev)
{
    PlotFileData plotfile(plotfile_path);
    if (lev < 0 || lev > plotfile.finestLevel()) {
        return fail("plotfile has no level " + std::to_string(lev) +
                    " (finest level is " + std::to_string(plotfile.finestLevel()) +
                    "); the run did not refine as the deck asked");
    }
    if (!has_variable(plotfile, "qsrc_sw")) {
        return fail("plotfile has no qsrc_sw (TwoStream heating not written)");
    }
    if (!has_variable(plotfile, "qsrc_lw")) {
        return fail("plotfile has no qsrc_lw (TwoStream heating not written)");
    }

    MultiFab qsrc_sw = plotfile.get(lev, "qsrc_sw");
    MultiFab qsrc_lw = plotfile.get(lev, "qsrc_lw");
    const std::string sw_bad = first_nonfinite(qsrc_sw);
    if (!sw_bad.empty()) { return fail("qsrc_sw is not finite: " + sw_bad); }
    const std::string lw_bad = first_nonfinite(qsrc_lw);
    if (!lw_bad.empty()) { return fail("qsrc_lw is not finite: " + lw_bad); }

    const amrex::Box domain = plotfile.probDomain(lev);

    // A level on which no box holds a whole column is interpolated from its parent rather
    // than swept. The structural assertions below are about where a *column* puts its
    // strongest heating and cooling, and such a level has no such layer to point at, so
    // assert only what stays meaningful there: finite, non-negative shortwave, and not
    // identically zero -- exactly what fails if the interpolation never happened and the
    // arrays keep the zeros they were allocated with.
    //
    // Per box, matching ERF::advance_radiation's level_needs_interpolation and the guard in
    // TwoStreamRadiation::advance. A bounding-box test would disagree with the model on a
    // level tagged at different heights in different horizontal regions: its bounding box
    // reaches both domain ends, so the box test calls it a full column while the model
    // interpolates it. horizontal_mean_profile leaves a mean of zero at every k the level
    // does not cover, so checks 3-5 would then fail on a layout the model handles correctly.
    const amrex::BoxArray& lev_ba = plotfile.boxArray(lev);
    bool nested_patch = false;
    for (int ibox = 0; ibox < lev_ba.size(); ++ibox) {
        const amrex::Box& b = lev_ba[ibox];
        if (b.smallEnd(2) != domain.smallEnd(2) || b.bigEnd(2) != domain.bigEnd(2)) {
            nested_patch = true;
            break;
        }
    }

    const std::vector<Real> sw = horizontal_mean_profile(qsrc_sw, domain);
    const std::vector<Real> lw = horizontal_mean_profile(qsrc_lw, domain);
    const int nz = static_cast<int>(sw.size());
    if (nz < 3) { return fail("need at least 3 vertical levels"); }

    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::cout << "level " << lev << " of " << plotfile.finestLevel()
                  << (nested_patch ? "  (nested patch: interpolated from the parent,"
                                     " column-structure checks skipped)" : "") << "\n";
        std::cout << "k  <qsrc_sw> [K/s]  <qsrc_lw> [K/s]\n";
        for (int k = 0; k < nz; ++k) {
            std::cout << k << "  " << sw[k] << "  " << lw[k] << "\n";
        }
    }

    // 2. SW heating non-negative everywhere, positive somewhere.
    const Real sw_min = qsrc_sw.min(0);
    const Real sw_max = qsrc_sw.max(0);
    if (sw_min < Real(0.0)) {
        return fail("qsrc_sw has a negative value: " + std::to_string(sw_min));
    }
    if (!(sw_max > Real(0.0))) {
        return fail("qsrc_sw is zero everywhere; radiation heating was not applied");
    }

    if (nested_patch) {
        // Everything below this point asks where the column's top is. Done.
        if (amrex::ParallelDescriptor::IOProcessor()) {
            std::cout << "TwoStreamRadiationCheck: level " << lev
                      << " is a nested patch; finite, non-negative and non-zero heating"
                         " verified, column-structure checks skipped\n";
        }
        return 0;
    }

    // 3. Orientation: SW heating at the top layer exceeds the bottom layer.
    if (!(sw[nz - 1] > sw[0])) {
        return fail("qsrc_sw at the top layer (" + std::to_string(sw[nz - 1]) +
                    ") does not exceed the bottom layer (" + std::to_string(sw[0]) +
                    "); the sweep appears to run upside down");
    }

    // 4. Top layer is the strongest LW cooling layer and it cools.
    const int k_min_lw = static_cast<int>(std::min_element(lw.begin(), lw.end()) - lw.begin());
    if (!(lw[nz - 1] < Real(0.0))) {
        return fail("qsrc_lw at the top layer is not negative (" + std::to_string(lw[nz - 1]) +
                    "); no cooling to space, check orientation and heating sign");
    }
    if (k_min_lw != nz - 1) {
        return fail("strongest LW cooling is at k = " + std::to_string(k_min_lw) +
                    " rather than the top layer k = " + std::to_string(nz - 1));
    }

    // 5. Column-integrated LW tendency is a net cooling.
    Real lw_sum = Real(0.0);
    for (Real v : lw) { lw_sum += v; }
    if (!(lw_sum < Real(0.0))) {
        return fail("column-integrated qsrc_lw is not a net cooling: " + std::to_string(lw_sum));
    }

    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::cout << "TwoStreamRadiationCheck: PASS\n";
    }
    return 0;
}

} // namespace

int main (int argc, char** argv)
{
    if (argc != 2 && argc != 3 && argc != 5) {
        std::cerr << "usage: " << argv[0]
                  << " <plotfile> [level [slm-component-plotfile slm-surface-plotfile]]\n";
        return 2;
    }
    const std::string plotfile_path(argv[1]);

    // Optional AMR level to check; default 0. The same vertical-structure
    // assertions hold on every level, because every level runs its own column
    // sweep -- so a fine level whose heating was never written (left at the
    // allocation's zeros) fails the "zero everywhere" assertion below.
    int lev = 0;
    if (argc >= 3) {
        try {
            lev = std::stoi(argv[2]);
        } catch (const std::exception&) {
            std::cerr << "usage: " << argv[0] << " <plotfile> [level]"
                      << "  (level must be an integer, got \"" << argv[2] << "\")\n";
            return 2;
        }
    }

    // build_parm_parse = false: the plotfile path is a directory, and letting
    // AMReX treat argv[1] as an inputs file makes it read that directory as
    // if it were text. Whether that is harmless or fatal is platform-dependent.
    amrex::Initialize(argc, argv, false);
    int result = 0;
    {
        if (!amrex::FileExists(plotfile_path + "/Header")) {
            result = fail("no plotfile at " + plotfile_path +
                          " (the simulation did not write one)");
        } else {
            result = run_checks(plotfile_path, lev);
            if (result == 0 && argc >= 5) {
                result = check_slm_shortwave(argv[3], argv[4], lev);
            }
        }
    }
    amrex::Finalize();
    return result;
}
