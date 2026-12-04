/**
 * \file ERF_WRFNestHierarchy.H
 *
 * Shared, pure-C++ WRF nest hierarchy resolution, validation, vertical
 * index-space mapping, and Noah-MP checkpoint identity matching.
 *
 * Kept header-only with zero NetCDF dependency so it can be shared directly
 * across tagging, WRFInput initialization, Noah-MP setup, checkpoint/restart,
 * and standalone unit tests.
 */
#ifndef ERF_WRF_NEST_HIERARCHY_H_
#define ERF_WRF_NEST_HIERARCHY_H_

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <AMReX_Box.H>
#include <AMReX_IntVect.H>

namespace erf_wrf_nest {

/** Raw metadata extracted from one wrfinput file header. */
struct WRFNestFileMeta {
    std::string path;
    int level = 0;
    int file_index = 0;

    int nx = 0;
    int ny = 0;
    int nz = 0;

    int i_parent_start = 0; // 0-based (I_PARENT_START - 1)
    int j_parent_start = 0; // 0-based (J_PARENT_START - 1)
    int parent_grid_ratio = 1;

    double dx = 0.0;
    double dy = 0.0;

    bool has_grid_id = false;
    int grid_id = -1;

    bool has_parent_id = false;
    int parent_id = -1;

    bool has_start_time = false;
    double start_time = 0.0;
    std::string start_date;
};

/** Validated, globally placed node in the WRF nest hierarchy. */
struct WRFNestNode {
    WRFNestFileMeta meta;
    int parent_index = -1; // index into levels[level - 1], -1 at level 0
    int lo_x = 0;
    int lo_y = 0;
    int hi_x = -1;
    int hi_y = -1;
    std::string ancestry; // canonical GRID_ID chain e.g. "1->2->4", empty if IDs absent

    [[nodiscard]] amrex::Box global_box_source_z () const noexcept
    {
        return amrex::Box(amrex::IntVect(lo_x, lo_y, 0),
                          amrex::IntVect(hi_x, hi_y, meta.nz - 1));
    }

    [[nodiscard]] amrex::Box local_box_source_z () const noexcept
    {
        const int r = meta.parent_grid_ratio;
        const int x0 = r * meta.i_parent_start;
        const int y0 = r * meta.j_parent_start;
        return amrex::Box(amrex::IntVect(x0, y0, 0),
                          amrex::IntVect(x0 + meta.nx - 1, y0 + meta.ny - 1, meta.nz - 1));
    }

    [[nodiscard]] amrex::Box footprint_2d () const noexcept
    {
        return amrex::Box(amrex::IntVect(lo_x, lo_y, 0),
                          amrex::IntVect(hi_x, hi_y, 0));
    }
};

/** Validated WRF nest hierarchy indexed as levels[lev][file_index]. */
struct WRFNestHierarchy {
    std::vector<std::vector<WRFNestNode>> levels;

    [[nodiscard]] bool empty () const noexcept { return levels.empty(); }

    [[nodiscard]] bool has_level (int lev) const noexcept
    {
        return lev >= 0 && lev < static_cast<int>(levels.size()) && !levels[lev].empty();
    }
};

enum class SiblingContact {
    Separated,
    CornerTouching,
    FaceTouching,
    Overlapping
};

/**
 * Classify the horizontal geometric relationship between two inclusive 2D cell footprints.
 *
 * Independently initialized WRF sibling nests must be strictly Separated so that
 * staggered faces (U, V, MAPFAC_U, MAPFAC_V) and terrain nodes (z_phys_nd) belong
 * unambiguously to at most one nest regardless of input file order.
 */
[[nodiscard]] inline SiblingContact
classify_sibling_contact (int a_lo_x, int a_lo_y, int a_hi_x, int a_hi_y,
                          int b_lo_x, int b_lo_y, int b_hi_x, int b_hi_y) noexcept
{
    const bool overlap_x = (a_lo_x <= b_hi_x && b_lo_x <= a_hi_x);
    const bool overlap_y = (a_lo_y <= b_hi_y && b_lo_y <= a_hi_y);
    if (overlap_x && overlap_y) {
        return SiblingContact::Overlapping;
    }
    const bool touch_or_overlap_x = (a_lo_x <= b_hi_x + 1 && b_lo_x <= a_hi_x + 1);
    const bool touch_or_overlap_y = (a_lo_y <= b_hi_y + 1 && b_lo_y <= a_hi_y + 1);
    if (touch_or_overlap_x && touch_or_overlap_y) {
        if (overlap_x || overlap_y) {
            return SiblingContact::FaceTouching;
        }
        return SiblingContact::CornerTouching;
    }
    return SiblingContact::Separated;
}

inline std::string
format_footprint (int lo_x, int lo_y, int hi_x, int hi_y)
{
    std::ostringstream os;
    os << "(" << lo_x << "," << lo_y << ")..(" << hi_x << "," << hi_y << ")";
    return os.str();
}

/**
 * Validate raw WRF file metadata across levels 0..max_level and build a single
 * globally consistent WRFNestHierarchy.
 *
 * Returns true on success; on failure returns false and populates \p error with
 * an actionable message naming the offending level(s) and file(s).
 */
inline bool
build_wrf_nest_hierarchy (const std::vector<std::vector<WRFNestFileMeta>>& raw_levels,
                          const std::vector<amrex::IntVect>& ref_ratios,
                          int level0_dom_nz,
                          WRFNestHierarchy& out,
                          std::string& error)
{
    out.levels.clear();
    error.clear();

    if (raw_levels.empty() || raw_levels[0].empty()) {
        error = "WRFInput hierarchy requires at least one wrfinput file at level 0 (erf.nc_init_file_0).";
        return false;
    }

    const int nlev = static_cast<int>(raw_levels.size());
    out.levels.resize(nlev);

    // Track global GRID_ID uniqueness across the root and all refined levels.
    std::map<int, std::string> seen_grid_ids;

    // Level 0 root (entry 0 is the primary parent; additional level-0 entries share domain 0)
    for (std::size_t k0 = 0; k0 < raw_levels[0].size(); ++k0) {
        const WRFNestFileMeta& m0 = raw_levels[0][k0];
        if (m0.nx <= 0 || m0.ny <= 0 || m0.nz <= 0) {
            error = "WRFInput file '" + m0.path + "' at level 0 has non-positive grid dimensions (" +
                    std::to_string(m0.nx) + " x " + std::to_string(m0.ny) + " x " +
                    std::to_string(m0.nz) + ").";
            return false;
        }
        if (level0_dom_nz > 0 && m0.nz < level0_dom_nz) {
            error = "WRFInput file '" + m0.path + "' at level 0 has " + std::to_string(m0.nz) +
                    " vertical layers, fewer than ERF domain amr.n_cell[2] = " +
                    std::to_string(level0_dom_nz) + ".";
            return false;
        }
        WRFNestNode root;
        root.meta = m0;
        root.parent_index = -1;
        root.lo_x = 0;
        root.lo_y = 0;
        root.hi_x = m0.nx - 1;
        root.hi_y = m0.ny - 1;
        if (m0.has_grid_id) {
            if (k0 == 0) {
                seen_grid_ids[m0.grid_id] = m0.path;
            }
            root.ancestry = std::to_string(m0.grid_id);
        }
        out.levels[0].push_back(std::move(root));
    }

    const int root_nz = out.levels[0][0].meta.nz;

    for (int lev = 1; lev < nlev; ++lev) {
        if (raw_levels[lev].empty()) {
            continue;
        }

        if (out.levels[lev - 1].empty()) {
            error = "WRFInput level " + std::to_string(lev) + " (file '" + raw_levels[lev][0].path +
                    "') requires parent level " + std::to_string(lev - 1) +
                    " to also be initialized from wrfinput (erf.nc_init_file_" +
                    std::to_string(lev - 1) + "); ERF-only levels are only supported finer than "
                    "WRF-initialized levels.";
            return false;
        }

        if (lev - 1 >= static_cast<int>(ref_ratios.size())) {
            error = "WRFInput level " + std::to_string(lev) +
                    " has no corresponding refinement ratio entry in amr.ref_ratio_vect.";
            return false;
        }

        const amrex::IntVect& expected_rr = ref_ratios[lev - 1];
        const auto& parents = out.levels[lev - 1];
        // Level 0 always represents a single coarse domain (entry 0 is the parent root);
        // multi-parent sibling resolution applies when lev - 1 >= 1 has > 1 sibling nests.
        const bool multi_parent = (lev > 1 && parents.size() > 1);

        // If parent level has multiple sibling files, every parent must have a GRID_ID.
        std::map<int, int> parent_id_to_idx;
        for (int p = 0; p < static_cast<int>(parents.size()); ++p) {
            if (parents[p].meta.has_grid_id) {
                parent_id_to_idx[parents[p].meta.grid_id] = p;
            } else if (multi_parent) {
                error = "WRFInput file '" + parents[p].meta.path + "' at level " +
                        std::to_string(lev - 1) +
                        " is missing global attribute GRID_ID, which is required to resolve "
                        "children at level " + std::to_string(lev) + " among multiple sibling parents.";
                return false;
            }
        }

        out.levels[lev].reserve(raw_levels[lev].size());

        for (int idx = 0; idx < static_cast<int>(raw_levels[lev].size()); ++idx) {
            const WRFNestFileMeta& m = raw_levels[lev][idx];

            if (m.nx <= 0 || m.ny <= 0 || m.nz <= 0) {
                error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                        " has non-positive grid dimensions (" + std::to_string(m.nx) + " x " +
                        std::to_string(m.ny) + " x " + std::to_string(m.nz) + ").";
                return false;
            }

            // Vertical coordinate assumption: every WRF nest carries level 0's eta column.
            if (level0_dom_nz > 0 && m.nz < level0_dom_nz) {
                error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                        " has " + std::to_string(m.nz) +
                        " vertical layers, fewer than ERF level-0 amr.n_cell[2] = " +
                        std::to_string(level0_dom_nz) + ".";
                return false;
            }
            if (m.nz != root_nz) {
                error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                        " has BOTTOM-TOP_GRID_DIMENSION-1 = " + std::to_string(m.nz) +
                        ", which does not match level-0 file '" + out.levels[0][0].meta.path +
                        "' (" + std::to_string(root_nz) +
                        "). ERF expects every nested wrfinput file to carry the same eta layers "
                        "as level 0; vertical refinement is controlled solely by amr.ref_ratio_vect.";
                return false;
            }

            // Global GRID_ID uniqueness
            if (m.has_grid_id) {
                auto it = seen_grid_ids.find(m.grid_id);
                if (it != seen_grid_ids.end()) {
                    error = "Duplicate WRF GRID_ID = " + std::to_string(m.grid_id) +
                            " in level-" + std::to_string(lev) + " file '" + m.path +
                            "' (already used by '" + it->second + "').";
                    return false;
                }
                seen_grid_ids[m.grid_id] = m.path;
            }

            // Refinement ratio consistency
            if (m.parent_grid_ratio <= 0 ||
                m.parent_grid_ratio != expected_rr[0] ||
                m.parent_grid_ratio != expected_rr[1]) {
                error = "WRF input file '" + m.path + "' at level " + std::to_string(lev) +
                        " has PARENT_GRID_RATIO = " + std::to_string(m.parent_grid_ratio) +
                        ", but ERF expects horizontal refinement ratios x=" +
                        std::to_string(expected_rr[0]) + ", y=" +
                        std::to_string(expected_rr[1]) +
                        ". Update amr.ref_ratio or amr.ref_ratio_vect to match the file.";
                return false;
            }

            if ((m.nx % m.parent_grid_ratio != 0) || (m.ny % m.parent_grid_ratio != 0)) {
                error = "WRF input file '" + m.path + "' at level " + std::to_string(lev) +
                        " has horizontal cell counts " + std::to_string(m.nx) + " x " +
                        std::to_string(m.ny) + ", which must both be divisible by "
                        "PARENT_GRID_RATIO = " + std::to_string(m.parent_grid_ratio) + ".";
                return false;
            }

            // Resolve parent on level lev - 1 via GRID_ID / PARENT_ID
            int parent_idx = -1;
            if (multi_parent) {
                if (!m.has_parent_id) {
                    error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                            " is missing global attribute PARENT_ID, which is required when "
                            "level " + std::to_string(lev - 1) + " has " +
                            std::to_string(parents.size()) + " sibling parent files.";
                    return false;
                }
                auto pit = parent_id_to_idx.find(m.parent_id);
                if (pit == parent_id_to_idx.end()) {
                    std::ostringstream avail;
                    for (std::size_t p = 0; p < parents.size(); ++p) {
                        if (p > 0) { avail << ", "; }
                        avail << parents[p].meta.grid_id << " ('" << parents[p].meta.path << "')";
                    }
                    error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                            " has PARENT_ID = " + std::to_string(m.parent_id) +
                            ", which does not match any parent GRID_ID at level " +
                            std::to_string(lev - 1) + " (available: " + avail.str() + ").";
                    return false;
                }
                parent_idx = pit->second;
            } else {
                // Single parent at lev - 1: validate if both sides declare IDs;
                // otherwise fall back to parent 0 for legacy minimal synthetic files.
                const WRFNestNode& sole_parent = parents[0];
                if (m.has_parent_id && sole_parent.meta.has_grid_id &&
                    m.parent_id != sole_parent.meta.grid_id) {
                    error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                            " has PARENT_ID = " + std::to_string(m.parent_id) +
                            ", but the only supplied level-" + std::to_string(lev - 1) +
                            " parent file '" + sole_parent.meta.path + "' has GRID_ID = " +
                            std::to_string(sole_parent.meta.grid_id) + ".";
                    return false;
                }
                parent_idx = 0;
            }

            const WRFNestNode& parent = parents[parent_idx];

            // Grid spacing consistency with resolved parent (when DX/DY are positive)
            const double r = static_cast<double>(m.parent_grid_ratio);
            if (parent.meta.dx > 0.0 && m.dx > 0.0) {
                const double rel_dx = std::fabs(m.dx * r - parent.meta.dx) / parent.meta.dx;
                if (rel_dx > 1.0e-3) {
                    error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                            " has DX = " + std::to_string(m.dx) +
                            ", which is inconsistent with parent '" + parent.meta.path +
                            "' DX = " + std::to_string(parent.meta.dx) +
                            " and PARENT_GRID_RATIO = " + std::to_string(m.parent_grid_ratio) + ".";
                    return false;
                }
            }
            if (parent.meta.dy > 0.0 && m.dy > 0.0) {
                const double rel_dy = std::fabs(m.dy * r - parent.meta.dy) / parent.meta.dy;
                if (rel_dy > 1.0e-3) {
                    error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                            " has DY = " + std::to_string(m.dy) +
                            ", which is inconsistent with parent '" + parent.meta.path +
                            "' DY = " + std::to_string(parent.meta.dy) +
                            " and PARENT_GRID_RATIO = " + std::to_string(m.parent_grid_ratio) + ".";
                    return false;
                }
            }

            // Containment inside resolved parent file footprint
            const int parent_span_x = m.nx / m.parent_grid_ratio;
            const int parent_span_y = m.ny / m.parent_grid_ratio;
            if (m.i_parent_start < 0 || m.j_parent_start < 0 ||
                m.i_parent_start + parent_span_x > parent.meta.nx ||
                m.j_parent_start + parent_span_y > parent.meta.ny) {
                error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                        " spans parent-relative cells " +
                        format_footprint(m.i_parent_start, m.j_parent_start,
                                         m.i_parent_start + parent_span_x - 1,
                                         m.j_parent_start + parent_span_y - 1) +
                        ", which exceeds resolved parent '" + parent.meta.path +
                        "' dimensions (" + std::to_string(parent.meta.nx) + " x " +
                        std::to_string(parent.meta.ny) + ").";
                return false;
            }

            // Start time monotonicity along ancestry
            if (m.has_start_time && parent.meta.has_start_time &&
                m.start_time + 1.0e-6 < parent.meta.start_time) {
                error = "WRFInput file '" + m.path + "' at level " + std::to_string(lev) +
                        " starts at " + m.start_date +
                        ", before its resolved parent '" + parent.meta.path + "' (" +
                        parent.meta.start_date + ").";
                return false;
            }

            WRFNestNode node;
            node.meta = m;
            node.parent_index = parent_idx;
            node.lo_x = m.parent_grid_ratio * (parent.lo_x + m.i_parent_start);
            node.lo_y = m.parent_grid_ratio * (parent.lo_y + m.j_parent_start);
            node.hi_x = node.lo_x + m.nx - 1;
            node.hi_y = node.lo_y + m.ny - 1;
            if (m.has_grid_id) {
                node.ancestry = parent.ancestry.empty()
                                    ? std::to_string(m.grid_id)
                                    : (parent.ancestry + "->" + std::to_string(m.grid_id));
            }
            out.levels[lev].push_back(std::move(node));
        }

        // Validate pairwise sibling separation at level lev: reject overlapping,
        // face-touching, and corner-touching independently initialized WRF nests.
        const auto& sibs = out.levels[lev];
        for (std::size_t a = 0; a < sibs.size(); ++a) {
            for (std::size_t b = a + 1; b < sibs.size(); ++b) {
                const SiblingContact contact = classify_sibling_contact(
                    sibs[a].lo_x, sibs[a].lo_y, sibs[a].hi_x, sibs[a].hi_y,
                    sibs[b].lo_x, sibs[b].lo_y, sibs[b].hi_x, sibs[b].hi_y);
                if (contact != SiblingContact::Separated) {
                    const char* kind =
                        (contact == SiblingContact::Overlapping)    ? "overlap" :
                        (contact == SiblingContact::FaceTouching)   ? "touch along a shared face" :
                                                                      "touch at a shared corner node";
                    error = "WRFInput sibling nests at level " + std::to_string(lev) + " " + kind +
                            ": '" + sibs[a].meta.path + "' footprint " +
                            format_footprint(sibs[a].lo_x, sibs[a].lo_y, sibs[a].hi_x, sibs[a].hi_y) +
                            " and '" + sibs[b].meta.path + "' footprint " +
                            format_footprint(sibs[b].lo_x, sibs[b].lo_y, sibs[b].hi_x, sibs[b].hi_y) +
                            ". Independently initialized sibling WRF nests must be separated by at "
                            "least one fine cell (no shared cells, staggered faces, or terrain nodes) "
                            "so initialization is independent of input file ordering.";
                    return false;
                }
            }
        }
    }

    return true;
}

// ============================================================================
// Vertical refinement index-space conversions (Issue 3)
// ============================================================================

/** Cumulative vertical refinement ratio from level 0 (wrfinput eta grid) to \p lev. */
[[nodiscard]] inline int
cumulative_vertical_ref_ratio (const std::vector<amrex::IntVect>& ref_ratios, int lev) noexcept
{
    int rr_z = 1;
    for (int l = 0; l < lev && l < static_cast<int>(ref_ratios.size()); ++l) {
        rr_z *= ref_ratios[l][2];
    }
    return rr_z;
}

/**
 * Map a wrfinput source vertical cell range [source_klo, source_khi] (in level-0
 * eta index space) onto the immediate parent level \p levc (refined by \p rr_z_parent
 * relative to level 0), clipped to the parent domain [parent_dom_klo, parent_dom_khi].
 */
[[nodiscard]] inline std::pair<int, int>
wrf_source_z_to_parent_z (int source_klo, int source_khi,
                          int rr_z_parent,
                          int parent_dom_klo, int parent_dom_khi) noexcept
{
    const int mapped_lo = source_klo * rr_z_parent;
    const int mapped_hi = (source_khi + 1) * rr_z_parent - 1;
    return {std::max(mapped_lo, parent_dom_klo), std::min(mapped_hi, parent_dom_khi)};
}

/** Map a parent-level vertical cell range [parent_klo, parent_khi] onto child level levc+1. */
[[nodiscard]] inline std::pair<int, int>
wrf_parent_z_to_child_z (int parent_klo, int parent_khi, int rr_z_step) noexcept
{
    return {parent_klo * rr_z_step, (parent_khi + 1) * rr_z_step - 1};
}

// ============================================================================
// Noah-MP sibling delayed-start validation (Issue 5B)
// ============================================================================

/**
 * Validate that sibling WRF nests sharing a Noah-MP-owned level have coincident
 * start times (either all starting at t = 0 or all activating simultaneously on
 * a delayed first activation). Staggered starts would later trigger RemakeLevel
 * on an active Noah-MP level, where live per-box NoahmpIO_type redistribution is
 * unsupported.
 */
inline bool
validate_noahmp_sibling_start_times (const WRFNestHierarchy& h, std::string& error)
{
    error.clear();
    for (int lev = 1; lev < static_cast<int>(h.levels.size()); ++lev) {
        const auto& sibs = h.levels[lev];
        if (sibs.size() <= 1) { continue; }
        if (!sibs[0].meta.has_start_time) { continue; }

        const double t0 = sibs[0].meta.start_time;
        for (std::size_t i = 1; i < sibs.size(); ++i) {
            if (!sibs[i].meta.has_start_time) { continue; }
            if (std::fabs(sibs[i].meta.start_time - t0) > 1.0e-6) {
                std::ostringstream os;
                os << "Noah-MP does not support staggered start times for sibling WRF nests on "
                   << "level " << lev << ": ";
                for (std::size_t k = 0; k < sibs.size(); ++k) {
                    if (k > 0) { os << ", "; }
                    os << "'" << sibs[k].meta.path << "' starts at " << sibs[k].meta.start_date
                       << " (" << std::fixed << std::setprecision(1) << sibs[k].meta.start_time << " s)";
                }
                os << ". Activating an additional sibling after level " << lev
                   << " has begun integrating requires RemakeLevel, which cannot redistribute "
                      "live per-box Noah-MP soil/snow state. Use coincident start times for all "
                      "siblings on level " << lev
                   << " (either all at t=0 or all delayed to the same activation time).";
                error = os.str();
                return false;
            }
        }
    }
    return true;
}

// ============================================================================
// Noah-MP checkpoint manifest & identity matching (Issue 1)
// ============================================================================

/** Canonical identity of one active Noah-MP nest persisted in noahmp_restart/Manifest. */
struct NoahmpRestartEntry {
    int level = 0;
    int slot = -1; // -1 for single-nest Level_<lev>.nc, >= 0 for Level_<lev>_<slot>.nc
    std::string file;
    // Active ERF cell footprint [lo_x..hi_x, lo_y..hi_y] at this level.
    // May be smaller than the on-disk payload (nx x ny) for cropped patches.
    int lo_x = 0;
    int lo_y = 0;
    int hi_x = -1;
    int hi_y = -1;
    // On-disk NetCDF payload dimensions (NoahmpIO xsglobal x ysglobal).
    int nx = 0;
    int ny = 0;
    // On-disk NetCDF payload origin offset in global level index space (xoffset, yoffset).
    int xoffset = 0;
    int yoffset = 0;
    int grid_id = -1;
    std::string ancestry; // "-" when serialized if empty
    double dx = 0.0;
    double dy = 0.0;
    int nsoil = 4;
    int nsnow = 4;
};

/** Metadata read directly from an on-disk Noah-MP restart NetCDF payload. */
struct NoahmpRestartNcMeta {
    int nx = 0;
    int ny = 0;
    bool has_nsoil = false;
    int nsoil = 0;
    bool has_nsnow = false;
    int nsnow = 0;
    // Optional ERF-stamped nest identity attributes (present on checkpoints written
    // with identity stamping; absent on legacy single-nest or pre-stamp checkpoints).
    bool has_identity = false;
    int lo_x = 0;
    int lo_y = 0;
    int hi_x = -1;
    int hi_y = -1;
    bool has_offsets = false;
    int xoffset = 0;
    int yoffset = 0;
    int grid_id = -1;
    std::string ancestry;
};

/**
 * Validate on-disk NetCDF payload metadata against the expected active nest identity
 * BEFORE any level's Noah-MP state is restored.
 */
inline bool
validate_noahmp_restart_nc_meta (const NoahmpRestartEntry& expected,
                                 const NoahmpRestartNcMeta& actual,
                                 const std::string& path,
                                 std::string& error,
                                 bool legacy_full_footprint_match = false)
{
    error.clear();
    if (actual.nx != expected.nx || actual.ny != expected.ny) {
        error = "NoahMP restart NetCDF payload '" + path +
                "' has dimensions (" + std::to_string(actual.nx) + " x " +
                std::to_string(actual.ny) + "), expected (" +
                std::to_string(expected.nx) + " x " +
                std::to_string(expected.ny) + ") for level " +
                std::to_string(expected.level) + ".";
        return false;
    }
    if (!actual.has_nsoil || !actual.has_nsnow) {
        error = "NoahMP restart NetCDF payload '" + path +
                "' is missing required NSOIL/NSNOW global attributes for level " +
                std::to_string(expected.level) + ".";
        return false;
    }
    if (actual.nsoil != expected.nsoil || actual.nsnow != expected.nsnow) {
        error = "NoahMP restart NetCDF payload '" + path +
                "' has layer counts (NSOIL=" + std::to_string(actual.nsoil) +
                ", NSNOW=" + std::to_string(actual.nsnow) +
                "), expected (NSOIL=" + std::to_string(expected.nsoil) +
                ", NSNOW=" + std::to_string(expected.nsnow) +
                ") for level " + std::to_string(expected.level) + ".";
        return false;
    }
    if (legacy_full_footprint_match && actual.has_identity) {
        error = "NoahMP restart NetCDF payload '" + path +
                "' carries stamped ERF_NEST_* identity attributes, which is inconsistent with "
                "a legacy pre-stamp V1 full-setup-file manifest footprint for cropped active "
                "footprint " +
                format_footprint(expected.lo_x, expected.lo_y, expected.hi_x, expected.hi_y) +
                " at level " + std::to_string(expected.level) + ".";
        return false;
    }
    if (actual.has_identity) {
        if (actual.lo_x != expected.lo_x || actual.lo_y != expected.lo_y ||
            actual.hi_x != expected.hi_x || actual.hi_y != expected.hi_y) {
            error = "NoahMP restart NetCDF payload '" + path +
                    "' carries embedded nest footprint " +
                    format_footprint(actual.lo_x, actual.lo_y, actual.hi_x, actual.hi_y) +
                    ", expected " +
                    format_footprint(expected.lo_x, expected.lo_y, expected.hi_x, expected.hi_y) +
                    " for level " + std::to_string(expected.level) +
                    " (possible swapped or mislabeled restart file).";
            return false;
        }
        if (actual.has_offsets &&
            (actual.xoffset != expected.xoffset || actual.yoffset != expected.yoffset)) {
            error = "NoahMP restart NetCDF payload '" + path +
                    "' carries embedded payload offset (" +
                    std::to_string(actual.xoffset) + "," + std::to_string(actual.yoffset) +
                    "), expected (" +
                    std::to_string(expected.xoffset) + "," + std::to_string(expected.yoffset) +
                    ") for level " + std::to_string(expected.level) + ".";
            return false;
        }
        if (expected.grid_id >= 0 && actual.grid_id >= 0 && actual.grid_id != expected.grid_id) {
            error = "NoahMP restart NetCDF payload '" + path +
                    "' carries embedded GRID_ID=" + std::to_string(actual.grid_id) +
                    ", expected GRID_ID=" + std::to_string(expected.grid_id) +
                    " for level " + std::to_string(expected.level) +
                    " (possible swapped or mislabeled restart file).";
            return false;
        }
        if (!expected.ancestry.empty() && !actual.ancestry.empty() &&
            actual.ancestry != expected.ancestry) {
            error = "NoahMP restart NetCDF payload '" + path +
                    "' carries embedded ancestry '" + actual.ancestry +
                    "', expected '" + expected.ancestry +
                    "' for level " + std::to_string(expected.level) +
                    " (possible swapped or mislabeled restart file).";
            return false;
        }
    }
    return true;
}

inline std::string
format_noahmp_restart_manifest (const std::vector<NoahmpRestartEntry>& entries)
{
    std::ostringstream os;
    os << "NOAHMP_RESTART_MANIFEST_V1\n";
    os << "COUNT " << entries.size() << "\n";
    os << std::setprecision(17);
    for (const auto& e : entries) {
        const std::string ancestry_str = e.ancestry.empty() ? "-" : e.ancestry;
        os << "NEST"
           << " " << e.level
           << " " << e.slot
           << " " << e.file
           << " " << e.lo_x
           << " " << e.lo_y
           << " " << e.hi_x
           << " " << e.hi_y
           << " " << e.nx
           << " " << e.ny
           << " " << e.grid_id
           << " " << ancestry_str
           << " " << e.dx
           << " " << e.dy
           << " " << e.nsoil
           << " " << e.nsnow
           << "\n";
    }
    return os.str();
}

inline bool
parse_noahmp_restart_manifest (const std::string& text,
                               std::vector<NoahmpRestartEntry>& entries,
                               std::string& error)
{
    entries.clear();
    error.clear();

    std::istringstream in(text);
    std::string header;
    if (!std::getline(in, header) || header != "NOAHMP_RESTART_MANIFEST_V1") {
        error = "Unrecognized or corrupt noahmp_restart/Manifest header '" + header + "'.";
        return false;
    }

    std::string count_kw;
    std::size_t expected_count = 0;
    if (!(in >> count_kw >> expected_count) || count_kw != "COUNT") {
        error = "Corrupt noahmp_restart/Manifest: missing valid COUNT line.";
        return false;
    }

    std::string line;
    std::getline(in, line); // consume remainder of COUNT line
    while (std::getline(in, line)) {
        if (line.empty()) { continue; }
        std::istringstream ls(line);
        std::string kw;
        NoahmpRestartEntry e;
        if (!(ls >> kw >> e.level >> e.slot >> e.file
                 >> e.lo_x >> e.lo_y >> e.hi_x >> e.hi_y
                 >> e.nx >> e.ny >> e.grid_id >> e.ancestry
                 >> e.dx >> e.dy >> e.nsoil >> e.nsnow) || kw != "NEST") {
            error = "Corrupt noahmp_restart/Manifest record: '" + line + "'.";
            return false;
        }
        if (e.ancestry == "-") { e.ancestry.clear(); }
        const int active_nx = e.hi_x - e.lo_x + 1;
        const int active_ny = e.hi_y - e.lo_y + 1;
        if (e.lo_x > e.hi_x || e.lo_y > e.hi_y ||
            e.nx <= 0 || e.ny <= 0 ||
            active_nx > e.nx || active_ny > e.ny) {
            error = "Inconsistent footprint/dimensions in noahmp_restart/Manifest for '" +
                    e.file + "' at level " + std::to_string(e.level) + ".";
            return false;
        }
        entries.push_back(std::move(e));
    }

    if (entries.size() != expected_count) {
        error = "Corrupt noahmp_restart/Manifest: COUNT declared " +
                std::to_string(expected_count) + " entries, found " +
                std::to_string(entries.size()) + ".";
        return false;
    }
    return true;
}

/**
 * Match all active Noah-MP nests at \p lev against manifest entries by stable
 * identity (global footprint, dimensions, grid spacing, layer counts, and
 * GRID_ID/ancestry when present on both sides).
 *
 * For backward compatibility with pre-stamp V1 cropped WRF checkpoints (which
 * recorded the full setup-file footprint in Manifest rather than the cropped
 * active footprint), a cropped active nest that has no exact footprint match may
 * fall back to a unique manifest record matching its full setup-file footprint
 * [xoffset..xoffset+nx-1, yoffset..yoffset+ny-1]. When this occurs, the matching
 * entry is flagged in \p used_legacy_full_footprint so the caller can enforce
 * that the on-disk NetCDF payload is un-stamped and populated over the saved
 * checkpoint grids.
 *
 * Returns true and fills \p resolved_slots (parallel to \p expected_nests, holding
 * the recorded slot to read from disk, -1 for Level_<lev>.nc or >=0 for Level_<lev>_<slot>.nc)
 * and \p resolved_files (relative filenames). Returns false with a diagnostic \p error
 * on any missing, extra, duplicate, mismatched, or ambiguous payload.
 */
inline bool
match_noahmp_restart_level (int lev,
                            const std::vector<NoahmpRestartEntry>& expected_nests,
                            const std::vector<NoahmpRestartEntry>& all_manifest_entries,
                            std::vector<int>& resolved_slots,
                            std::vector<std::string>& resolved_files,
                            std::string& error,
                            std::vector<bool>* used_legacy_full_footprint = nullptr)
{
    resolved_slots.clear();
    resolved_files.clear();
    if (used_legacy_full_footprint) { used_legacy_full_footprint->clear(); }
    error.clear();

    std::vector<NoahmpRestartEntry> recorded;
    for (const auto& e : all_manifest_entries) {
        if (e.level == lev) { recorded.push_back(e); }
    }

    if (recorded.size() != expected_nests.size()) {
        error = "Noah-MP restart manifest mismatch at level " + std::to_string(lev) +
                ": run expects " + std::to_string(expected_nests.size()) +
                " nest(s), but checkpoint manifest records " +
                std::to_string(recorded.size()) + ".";
        return false;
    }

    // Reject duplicate files, slots, or footprints within the recorded level entries.
    std::set<std::string> seen_files;
    std::set<int> seen_slots;
    std::set<std::string> seen_footprints;
    for (const auto& r : recorded) {
        const std::string fp_key = format_footprint(r.lo_x, r.lo_y, r.hi_x, r.hi_y);
        if (!seen_files.insert(r.file).second) {
            error = "Duplicate checkpoint filename '" + r.file + "' at level " +
                    std::to_string(lev) + " in noahmp_restart/Manifest.";
            return false;
        }
        if (!seen_slots.insert(r.slot).second) {
            error = "Duplicate checkpoint slot " + std::to_string(r.slot) + " at level " +
                    std::to_string(lev) + " in noahmp_restart/Manifest.";
            return false;
        }
        if (!seen_footprints.insert(fp_key).second) {
            error = "Duplicate nest footprint " + fp_key + " at level " +
                    std::to_string(lev) + " in noahmp_restart/Manifest.";
            return false;
        }
    }

    std::vector<bool> used(recorded.size(), false);
    resolved_slots.resize(expected_nests.size(), -1);
    resolved_files.resize(expected_nests.size());
    std::vector<bool> legacy_flags(expected_nests.size(), false);

    for (std::size_t i = 0; i < expected_nests.size(); ++i) {
        const auto& exp = expected_nests[i];
        int match_idx = -1;
        bool matched_via_legacy_full = false;
        for (std::size_t j = 0; j < recorded.size(); ++j) {
            const auto& rec = recorded[j];
            if (rec.lo_x == exp.lo_x && rec.lo_y == exp.lo_y &&
                rec.hi_x == exp.hi_x && rec.hi_y == exp.hi_y) {
                if (match_idx >= 0) {
                    error = "Ambiguous Noah-MP restart match at level " + std::to_string(lev) +
                            " for footprint " + format_footprint(exp.lo_x, exp.lo_y, exp.hi_x, exp.hi_y) + ".";
                    return false;
                }
                match_idx = static_cast<int>(j);
            }
        }
        if (match_idx < 0 && exp.nx > 0 && exp.ny > 0) {
            const int full_lo_x = exp.xoffset;
            const int full_lo_y = exp.yoffset;
            const int full_hi_x = exp.xoffset + exp.nx - 1;
            const int full_hi_y = exp.yoffset + exp.ny - 1;
            const bool is_cropped_subset =
                (exp.lo_x >= full_lo_x && exp.hi_x <= full_hi_x &&
                 exp.lo_y >= full_lo_y && exp.hi_y <= full_hi_y) &&
                (exp.lo_x > full_lo_x || exp.hi_x < full_hi_x ||
                 exp.lo_y > full_lo_y || exp.hi_y < full_hi_y);
            if (is_cropped_subset) {
                for (std::size_t j = 0; j < recorded.size(); ++j) {
                    const auto& rec = recorded[j];
                    if (rec.lo_x == full_lo_x && rec.lo_y == full_lo_y &&
                        rec.hi_x == full_hi_x && rec.hi_y == full_hi_y) {
                        if (match_idx >= 0) {
                            error = "Ambiguous legacy V1 Noah-MP restart match at level " +
                                    std::to_string(lev) + " for cropped footprint " +
                                    format_footprint(exp.lo_x, exp.lo_y, exp.hi_x, exp.hi_y) + ".";
                            return false;
                        }
                        match_idx = static_cast<int>(j);
                        matched_via_legacy_full = true;
                    }
                }
            }
        }
        if (match_idx < 0) {
            error = "Noah-MP restart checkpoint at level " + std::to_string(lev) +
                    " has no payload matching active nest footprint " +
                    format_footprint(exp.lo_x, exp.lo_y, exp.hi_x, exp.hi_y) +
                    (exp.ancestry.empty() ? "" : (" (ancestry " + exp.ancestry + ")")) + ".";
            return false;
        }
        if (used[match_idx]) {
            error = "Duplicate active nest footprint " +
                    format_footprint(exp.lo_x, exp.lo_y, exp.hi_x, exp.hi_y) +
                    " at level " + std::to_string(lev) + ".";
            return false;
        }
        legacy_flags[i] = matched_via_legacy_full;

        const auto& rec = recorded[match_idx];
        if (rec.nx != exp.nx || rec.ny != exp.ny) {
            error = "Noah-MP restart dimension mismatch for footprint " +
                    format_footprint(exp.lo_x, exp.lo_y, exp.hi_x, exp.hi_y) +
                    " at level " + std::to_string(lev) + ".";
            return false;
        }
        if (rec.nsoil != exp.nsoil || rec.nsnow != exp.nsnow) {
            error = "Noah-MP restart soil/snow layer mismatch for '" + rec.file + "' at level " +
                    std::to_string(lev) + ": checkpoint has NSOIL=" + std::to_string(rec.nsoil) +
                    ", NSNOW=" + std::to_string(rec.nsnow) + "; run expects NSOIL=" +
                    std::to_string(exp.nsoil) + ", NSNOW=" + std::to_string(exp.nsnow) + ".";
            return false;
        }
        if (rec.dx > 0.0 && exp.dx > 0.0 && std::fabs(rec.dx - exp.dx) > 1.0e-3 * exp.dx) {
            error = "Noah-MP restart DX mismatch for '" + rec.file + "' at level " +
                    std::to_string(lev) + ": checkpoint DX=" + std::to_string(rec.dx) +
                    ", run DX=" + std::to_string(exp.dx) + ".";
            return false;
        }
        if (rec.dy > 0.0 && exp.dy > 0.0 && std::fabs(rec.dy - exp.dy) > 1.0e-3 * exp.dy) {
            error = "Noah-MP restart DY mismatch for '" + rec.file + "' at level " +
                    std::to_string(lev) + ": checkpoint DY=" + std::to_string(rec.dy) +
                    ", run DY=" + std::to_string(exp.dy) + ".";
            return false;
        }
        if (rec.grid_id >= 0 && exp.grid_id >= 0 && rec.grid_id != exp.grid_id) {
            error = "Noah-MP restart GRID_ID mismatch for footprint " +
                    format_footprint(exp.lo_x, exp.lo_y, exp.hi_x, exp.hi_y) +
                    " at level " + std::to_string(lev) + ": checkpoint GRID_ID=" +
                    std::to_string(rec.grid_id) + ", run GRID_ID=" +
                    std::to_string(exp.grid_id) + ".";
            return false;
        }
        if (!rec.ancestry.empty() && !exp.ancestry.empty() && rec.ancestry != exp.ancestry) {
            error = "Noah-MP restart WRF ancestry mismatch for footprint " +
                    format_footprint(exp.lo_x, exp.lo_y, exp.hi_x, exp.hi_y) +
                    " at level " + std::to_string(lev) + ": checkpoint ancestry='" +
                    rec.ancestry + "', run ancestry='" + exp.ancestry + "'.";
            return false;
        }

        used[match_idx] = true;
        resolved_slots[i] = rec.slot;
        resolved_files[i] = rec.file;
    }

    if (used_legacy_full_footprint) {
        *used_legacy_full_footprint = std::move(legacy_flags);
    }
    return true;
}

} // namespace erf_wrf_nest

#endif
