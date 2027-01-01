#include "ERF_SurfaceLayer.H"
#include <AMReX_Algorithm.H>
#include <AMReX_Math.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_PhysBCFunct.H>
#include "ERF_Constants.H"
#include "ERF_EarthRelativeWind.H"
#include "ERF_SurfaceLayerStress.H"
#include "ERF_SurfaceTemperature.H"
#include "ERF_SurfaceMoisture.H"
#include "ERF_BallBerry.H"
#include "ERF_CanopyAir.H"
#include "ERF_SkinMoistureFlux.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_Wstar.H"
#include <array>
#include <cerrno>
#include <cfenv>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <type_traits>

using namespace amrex;

namespace erf_detail_SurfaceLayer {

/**
 * The column of a box nearest (i,j).  A planar surface field whose source carries no
 * lateral ghost cells fills its own ghost cells from the edge of its grid with this, and
 * then lets fill_planar_boundary replace the ones that another grid or a periodic image
 * holds.
 */
struct NearestColumn
{
    int ilo, ihi, jlo, jhi;

    explicit NearestColumn (const Box& b)
        : ilo(b.smallEnd(0)), ihi(b.bigEnd(0)), jlo(b.smallEnd(1)), jhi(b.bigEnd(1)) {}

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int i (int ii) const noexcept { return amrex::min(amrex::max(ii, ilo), ihi); }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int j (int jj) const noexcept { return amrex::min(amrex::max(jj, jlo), jhi); }
};

/**
 * Read and check a roughness file of (x, y, z0) lines on the host, and return the grid's
 * horizontal values in x-fastest order. The optional upper node row/column is not consumed
 * by MOST. The lines may come in any order: each belongs to the grid point it lies within a
 * quarter of the spacing of, so rounded and single-precision coordinates are accepted (at
 * 160 km from the origin neighboring single-precision numbers are 0.016 m apart), and a
 * line can never be taken for a neighboring point's.
 */
Gpu::HostVector<Real>
read_roughness_file (std::istream& file, const std::string& fname,
                     const Geometry& geom, int lev)
{
    const std::string context = "MOST roughness file \"" + fname + "\" at level " +
                                std::to_string(lev);
    const Box& dom = geom.Domain();
    const int nx = dom.length(0), ny = dom.length(1);
    const Long nvalues = Long(nx) * Long(ny);
    if (nvalues > std::numeric_limits<int>::max()) {
        Abort(context + ": horizontal grid is too large for the roughness broadcast");
    }
    Gpu::HostVector<Real> values(nvalues);
    Vector<Long> source_line((Long(nx)+1) * (Long(ny)+1), -1);
    const auto dx = geom.CellSizeArray();
    const auto prob_lo = geom.ProbLoArray();
    constexpr double match = 0.25; // of the grid spacing
    const std::array<const char*, 3> names{"x", "y", "z0"};
    auto location = [] (Real x, Real y) {
        std::ostringstream os;
        os << std::setprecision(std::numeric_limits<Real>::max_digits10)
           << "(" << x << ", " << y << ")";
        return os.str();
    };

    std::string line;
    Long lineno = 0, nrecords = 0;
    while (std::getline(file, line)) {
        ++lineno;
        if (line.find_first_not_of(" \t\r") == std::string::npos) { continue; }
        auto line_error = [&] (const std::string& problem) {
            Abort(context + ": line " + std::to_string(lineno) + ": " + problem);
        };
        std::istringstream record(line);
        std::array<std::string, 3> tokens;
        std::string extra;
        if (!(record >> tokens[0] >> tokens[1] >> tokens[2]) || record >> extra) {
            line_error("expected exactly three numbers: x y z0");
        }
        std::array<double, 3> point{};
        for (int c = 0; c < 3; ++c) {
            const char* first = tokens[c].c_str();
            char* end = nullptr;
            // strtod is available on older standard libraries. Suppress conversion
            // exceptions so out-of-range input reports an error even with FPE traps.
            std::fenv_t saved_env;
            if (std::feholdexcept(&saved_env) != 0) {
                line_error("could not suspend floating-point exceptions for input validation");
            }
            errno = 0;
            const double parsed = std::strtod(first, &end);
            const int parse_errno = errno;
            std::fesetenv(&saved_env);
            if (end == first || *end != '\0') {
                line_error(std::string("invalid number for ") + names[c]);
            }
            // Keep representable subnormal values; strtod may set ERANGE for them.
            if (parse_errno == ERANGE && (parsed == 0.0 || !std::isfinite(parsed))) {
                line_error(std::string("number out of range for ") + names[c]);
            }
            if (!std::isfinite(parsed) || (c == 2 && parsed <= 0.0)) {
                line_error(std::string(names[c]) +
                           (c == 2 ? " must be finite and strictly positive" : " must be finite"));
            }
            if (std::abs(parsed) > double(std::numeric_limits<Real>::max())) {
                line_error(std::string("number out of range for ") + names[c]);
            }
            point[c] = parsed;
            if (c == 2 && Real(parsed) <= zero) {
                line_error("z0 must be finite and strictly positive at the model precision");
            }
        }
        ++nrecords;
        // Extra samples outside the model grid or between its points remain allowed, but
        // every record above is checked even when it will not be used. The distances are
        // taken in double precision, whatever the model's.
        const double ri = (point[0] - double(prob_lo[0])) / double(dx[0]);
        const double rj = (point[1] - double(prob_lo[1])) / double(dx[1]);
        const double ni = std::round(ri), nj = std::round(rj);
        if (!(ni >= 0.0 && ni <= nx && nj >= 0.0 && nj <= ny)) { continue; }
        if (std::abs(ri-ni) >= match || std::abs(rj-nj) >= match) { continue; }
        const int i = static_cast<int>(ni), j = static_cast<int>(nj);
        const Long node = Long(i) + Long(j)*(Long(nx)+1);
        if (source_line[node] >= 0) {
            line_error("duplicate grid location " + location(prob_lo[0]+i*dx[0], prob_lo[1]+j*dx[1]) +
                       ", already supplied on line " + std::to_string(source_line[node]));
        }
        source_line[node] = lineno;
        if (i < nx && j < ny) { values[Long(i)+Long(j)*nx] = Real(point[2]); }
    }
    if (file.bad()) { Abort(context + ": could not read the complete file"); }
    if (nrecords == 0) { Abort(context + ": holds no (x, y, z0) triples"); }
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            if (source_line[Long(i)+Long(j)*(Long(nx)+1)] < 0) {
                Abort(context + ": missing horizontal model coordinate " +
                      location(prob_lo[0]+i*dx[0], prob_lo[1]+j*dx[1]) +
                      "; domain-wide horizontal coverage is required, with each point"
                      " within a quarter of the grid spacing -- is this file written for this grid?");
            }
        }
    }
    return values;
}

/**
 * The column whose LSM fluxes a face stress reads for cell (ii,jj), at most one cell beyond
 * the grid.  A column that another grid of the level or a periodic image holds is read
 * where it is (in_domain only maps it into the domain or its periodic images).  Any other
 * column beyond the grid, at a coarse/fine boundary or outside a non-periodic domain,
 * holds no current LSM flux, and compute_fluxes and compute_sfc_params_from_lsm_fluxes
 * set its u* from the grid's nearest column, so it reads that column.  Without a held
 * mask, every column inside the domain counts as held.
 */
struct LsmFluxColumn
{
    NearestColumn in_domain;
    NearestColumn in_grid;
    Array4<const int> held; ///< 1 where a grid of the level holds the column

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool from_grid (int ii, int jj) const noexcept { return held && held(ii,jj,0) == 0; }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int i (int ii, int jj) const noexcept { return from_grid(ii,jj) ? in_grid.i(ii) : in_domain.i(ii); }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int j (int ii, int jj) const noexcept { return from_grid(ii,jj) ? in_grid.j(jj) : in_domain.j(jj); }
};

/**
 * Whether a planar field covers the columns of b laterally; a null field covers nothing
 * and is not tested.
 */
bool
covers_columns (const Array4<const Real>& a, const Box& b)
{
    return !a || (a.begin[0] <= b.smallEnd(0) && a.end[0] > b.bigEnd(0) &&
                  a.begin[1] <= b.smallEnd(1) && a.end[1] > b.bigEnd(1));
}

/**
 * The cell a face of the surface current reads for a cell beside it: the cell itself, or
 * outside a non-periodic domain the nearest one inside it, since the surface fields' ghost
 * cells there hold no data. The periodic ghost cells, ng deep, hold their images.
 *
 * It also picks the column whose lowest state cell gives the surface pressure of a cell of
 * a planar surface field, halo included.  The choice depends on the domain only, never on
 * the box holding the cell, and the cell read lies in the domain or its periodic image: a
 * valid cell of the box or a ghost cell of the state, filled by FillBoundary from another
 * grid of the level or a periodic image, or at a coarse/fine boundary by FillPatch from the
 * coarser level.
 *
 * @param[in] geom geometry of the level
 * @param[in] ng   lateral ghost cells of the surface fields read
 */
NearestColumn
surface_columns (const Geometry& geom, const IntVect& ng)
{
    Box columns = geom.Domain();
    for (int d = 0; d < 2; ++d) {
        if (geom.isPeriodic(d)) { columns.grow(d, ng[d]); }
    }
    return NearestColumn(columns);
}

/**
 * An ocean coupler's current at the cells of the surface: the eastward and northward
 * components, the cosine and sine of the angle of the grid x axis from east, and the ocean's
 * coverage, each on one 2D box at k = 0 for each box of the current, with one more lateral
 * ghost cell than the current.
 */
struct CoupledCurrentCells
{
    const MultiFab* east_north;
    const MultiFab* rotation;
    const iMultiFab* covered;
};

/**
 * Set one component of the surface current on the faces normal to dir, ghost cells
 * included. Only water moves: a face takes the current where the cells on both sides of it
 * are water (land mask 0) and, with a coupler, covered by the ocean; it is at rest elsewhere.
 * Without a coupler the current is uniform; with one it is the average over the two cells of
 * the coupler's current turned to the grid axes.
 *
 * @param[out] current   one component of the current, on 2D boxes at k = klo
 * @param[in]  dir       0 for the x-component on x-faces, 1 for the y-component on y-faces
 * @param[in]  lmask     land mask on one 2D box for each box of the current, or null
 * @param[in]  in_domain the cells a face reads (surface_columns)
 * @param[in]  speed     uniform current [m/s], used without a coupler
 * @param[in]  coupled   the coupler's current at the cells, or null without a coupler
 */
void
fill_face_current (MultiFab& current, int dir, const iMultiFab* lmask,
                   const NearestColumn& in_domain, Real speed,
                   const CoupledCurrentCells* coupled)
{
    const bool has_mask = (lmask != nullptr);
    const bool is_coupled = (coupled != nullptr);
    const int di = (dir == 0) ? 1 : 0;
    const int dj = (dir == 1) ? 1 : 0;
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(current, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto c = current.array(mfi);
        const auto m = has_mask ? lmask->const_array(mfi) : Array4<const int>{};
        const int km = has_mask ? amrex::lbound(m).z : 0;
        const auto en  = is_coupled ? coupled->east_north->const_array(mfi) : Array4<const Real>{};
        const auto rot = is_coupled ? coupled->rotation->const_array(mfi) : Array4<const Real>{};
        const auto cov = is_coupled ? coupled->covered->const_array(mfi) : Array4<const int>{};
        ParallelFor(mfi.growntilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            bool moves = true;
            Real sum = zero;
            for (int side = 0; side < 2; ++side) {
                const int ii = in_domain.i(i - di * (1 - side));
                const int jj = in_domain.j(j - dj * (1 - side));
                moves = moves && (!has_mask || m(ii,jj,km) == 0) &&
                        (!is_coupled || cov(ii,jj,0) != 0);
                if (is_coupled) {
                    Real u_grid, v_grid;
                    erf_earth_wind::earth_to_grid(en(ii,jj,0,0), en(ii,jj,0,1),
                                                  rot(ii,jj,0,0), rot(ii,jj,0,1),
                                                  u_grid, v_grid);
                    sum += (dir == 0) ? u_grid : v_grid;
                }
            }
            c(i,j,k) = !moves ? zero : (is_coupled ? myhalf * sum : speed);
        });
    }
}

} // namespace
using namespace erf_detail_SurfaceLayer;

void
SurfaceLayer::set_immersed_surface_params (const int& lev)
{
    // The land mask describes ground columns, not the full height of a lateral wall.
    if (m_face.coordDir() != 2 ||
        (m_terrain_type != TerrainType::ImmersedForcing && !m_has_immersed_buildings)) {
        return;
    }
    const auto& surface_mask = *m_lmask_lev[lev][0];
    for (MFIter mfi(*u_star[lev]); mfi.isValid(); ++mfi) {
        Box bx = mfi.fabbox();
        // Limit the halo to the mask's available ghost cells.
        Box mask_columns = surface_mask.fabbox(mfi.index());
        mask_columns.setRange(2, bx.smallEnd(2), bx.length(2));
        bx &= mask_columns;

        const auto mask_arr = surface_mask.const_array(mfi);
        const auto u_star_arr = u_star[lev]->array(mfi);
        const auto w_star_arr = w_star[lev]->array(mfi);
        const auto t_star_arr = t_star[lev]->array(mfi);
        const auto q_star_arr = q_star[lev]->array(mfi);
        const auto olen_arr = olen[lev]->array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (mask_arr(i,j,0) == 2) {
                // MOST and LSM updates skip immersed columns. Finite, inactive
                // scales keep their initialization sentinels out of stress/TKE
                // calculations; immersed forcing handles roof and wall physics.
                u_star_arr(i,j,k) = zero;
                w_star_arr(i,j,k) = zero;
                t_star_arr(i,j,k) = zero;
                q_star_arr(i,j,k) = zero;
                olen_arr(i,j,k) = immersed_neutral_obukhov_length;
            }
        });
    }
}

void
SurfaceLayer::define_surface_current (const int& lev, const MultiFab& xvel, const MultiFab& yvel)
{
    const int klo = m_geom[lev].Domain().smallEnd(2);

    for (int dir = 0; dir < 2; ++dir) {
        const MultiFab& vel = (dir == 0) ? xvel : yvel;
        auto& current = (dir == 0) ? m_surface_current_x[lev] : m_surface_current_y[lev];

        // One 2D box at k = klo for each box of the velocity, on its faces and with its
        // lateral ghost cells
        BoxList bl = vel.boxArray().boxList();
        for (auto& b : bl) { b.setRange(2, klo); }
        const IntVect ng(vel.nGrowVect()[0], vel.nGrowVect()[1], 0);
        current = std::make_unique<MultiFab>(BoxArray(std::move(bl)), vel.DistributionMap(), 1, ng);
    }
    // From the coupler's last current, if it has sent one, so a remade level does not lose it
    fill_surface_current(lev);

    define_relative_velocities(lev, xvel, yvel, m_ma.max_k_read(lev));
}

void
SurfaceLayer::fill_surface_current (const int& lev)
{
    MultiFab& current_x = *m_surface_current_x[lev];
    MultiFab& current_y = *m_surface_current_y[lev];

    // The land mask, on one 2D box for each box of the current, carries one more lateral
    // ghost cell than the current, so both cells beside every face are in it
    const iMultiFab* lmask = (lev < static_cast<int>(m_lmask_lev.size()) &&
                              !m_lmask_lev[lev].empty()) ? m_lmask_lev[lev][0] : nullptr;
    const IntVect ng = current_x.nGrowVect() + IntVect(1, 1, 0);
    const NearestColumn in_domain = surface_columns(m_geom[lev], ng);

    // The coupler's current at the cells of the surface, laid out like the land mask; ghost
    // cells inside the domain or its periodic images take the coupler's values
    const bool coupled = lev < static_cast<int>(m_coupled_current_east_lev.size()) &&
                         m_coupled_current_east_lev[lev] && m_coupled_current_north_lev[lev];
    MultiFab east_north;
    iMultiFab cover;
    CoupledCurrentCells cells{&east_north, nullptr, &cover};
    if (coupled) {
        BoxList bl = convert(current_x.boxArray(), IntVect(0)).boxList();
        for (auto& b : bl) { b.setRange(2, 0); }
        const BoxArray ba(std::move(bl));
        const DistributionMapping& dm = current_x.DistributionMap();
        const Periodicity period = m_geom[lev].periodicity();

        east_north.define(ba, dm, 2, ng);
        east_north.setVal(zero);
        east_north.ParallelCopy(*m_coupled_current_east_lev[lev],  0, 0, 1, IntVect(0), ng, period);
        east_north.ParallelCopy(*m_coupled_current_north_lev[lev], 0, 1, 1, IntVect(0), ng, period);
        // The orientation does not change between calls, so its copy is kept
        auto& rotation = m_coupled_rotation_lev[lev];
        const MultiFab* cos_src = (m_coupled_current_cos_lev[lev] && m_coupled_current_sin_lev[lev])
                                  ? m_coupled_current_cos_lev[lev] : nullptr;
        // Remade when the orientation is another array, or the same one remade on another
        // layout, or the surface's own layout has changed
        if (!rotation || rotation->boxArray() != ba || rotation->DistributionMap() != dm ||
            m_coupled_rotation_src_lev[lev] != cos_src ||
            (cos_src && (cos_src->boxArray() != m_coupled_rotation_src_ba_lev[lev] ||
                         cos_src->DistributionMap() != m_coupled_rotation_src_dm_lev[lev]))) {
            rotation = std::make_unique<MultiFab>(ba, dm, 2, ng);
            rotation->setVal(one, 0, 1, ng);
            rotation->setVal(zero, 1, 1, ng);
            if (cos_src) {
                rotation->ParallelCopy(*m_coupled_current_cos_lev[lev], 0, 0, 1, IntVect(0), ng, period);
                rotation->ParallelCopy(*m_coupled_current_sin_lev[lev], 0, 1, 1, IntVect(0), ng, period);
            }
            m_coupled_rotation_src_lev[lev] = cos_src;
            if (cos_src) {
                m_coupled_rotation_src_ba_lev[lev] = cos_src->boxArray();
                m_coupled_rotation_src_dm_lev[lev] = cos_src->DistributionMap();
            }
        }
        cells.rotation = rotation.get();
        cover.define(ba, dm, 1, ng);
        cover.setVal(0);
        if (m_coupled_current_covered_lev[lev]) {
            cover.ParallelCopy(*m_coupled_current_covered_lev[lev], 0, 0, 1, IntVect(0), ng, period);
        }
    }

    fill_face_current(current_x, 0, lmask, in_domain, m_surface_current_const[0],
                      coupled ? &cells : nullptr);
    fill_face_current(current_y, 1, lmask, in_domain, m_surface_current_const[1],
                      coupled ? &cells : nullptr);
}

void
SurfaceLayer::define_relative_velocities (const int& lev, const MultiFab& xvel,
                                          const MultiFab& yvel, int k_top)
{
    // The averages read the velocities only up to k_top (MOSTAverage::max_k_read), so
    // each box of the velocities is held from its lower end to k_top, with its ghost
    // cells; a box wholly above k_top keeps a single plane, which is never read
    m_rel_k_top[lev] = k_top;
    for (int dir = 0; dir < 2; ++dir) {
        const MultiFab& vel = (dir == 0) ? xvel : yvel;
        auto& rel = (dir == 0) ? m_rel_xvel[lev] : m_rel_yvel[lev];
        BoxList bl = vel.boxArray().boxList();
        for (auto& b : bl) { b.setBig(2, amrex::max(b.smallEnd(2), amrex::min(b.bigEnd(2), k_top))); }
        rel = std::make_unique<MultiFab>(BoxArray(std::move(bl)), vel.DistributionMap(), 1,
                                         vel.nGrowVect());
    }
    m_rel_src_ba[lev] = xvel.boxArray();
}

void
SurfaceLayer::build_relative_velocities (const int& lev, const MultiFab& xvel,
                                         const MultiFab& yvel)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_rel_xvel[lev] && m_rel_src_ba[lev] == xvel.boxArray() &&
        m_rel_xvel[lev]->DistributionMap() == xvel.DistributionMap(),
        "The surface current was defined for another layout of this level's velocities.");

    // On a moving mesh the planes the averages read can rise
    if (m_ma.max_k_read_can_change()) {
        const int k_top = m_ma.max_k_read(lev);
        if (k_top > m_rel_k_top[lev]) { define_relative_velocities(lev, xvel, yvel, k_top); }
    }

    const int klo = m_geom[lev].Domain().smallEnd(2);

    // Each component less the current of the plane k = klo, over the planes held,
    // ghost cells included
    for (int dir = 0; dir < 2; ++dir) {
        const MultiFab& vel     = (dir == 0) ? xvel : yvel;
        const MultiFab& current = (dir == 0) ? *m_surface_current_x[lev] : *m_surface_current_y[lev];
        MultiFab&       rel     = (dir == 0) ? *m_rel_xvel[lev] : *m_rel_yvel[lev];
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(rel, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const auto v = vel.const_array(mfi);
            const auto c = current.const_array(mfi);
            const auto r = rel.array(mfi);
            ParallelFor(mfi.growntilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                r(i,j,k) = v(i,j,k) - c(i,j,klo);
            });
        }
    }
}

void
SurfaceLayer::update_coupled_surface_current (const int& lev,
                                              const MultiFab& east,
                                              const MultiFab& north,
                                              const iMultiFab* covered,
                                              const MultiFab* cos_alpha,
                                              const MultiFab* sin_alpha)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_use_surface_current && lev < static_cast<int>(m_surface_current_x.size()) &&
        m_surface_current_x[lev],
        "The coupled surface current was set on a level made before set_coupled_current_active.");

    // Kept, so a remade level takes the current again (define_surface_current)
    m_coupled_current_east_lev[lev]    = &east;
    m_coupled_current_north_lev[lev]   = &north;
    m_coupled_current_covered_lev[lev] = covered;
    m_coupled_current_cos_lev[lev]     = cos_alpha;
    m_coupled_current_sin_lev[lev]     = sin_alpha;
    fill_surface_current(lev);
}

/**
 * Wrapper to update ustar and tstar for Monin Obukhov similarity theory.
 *
 * @param[in] lev Current level
 * @param[in] elapsed_time Current simulation time
 * @param[in] elapsed_time_since_start_low Time since the start of the lower-boundary data
 * @param[in,out] cons_in Conserved state, updated when RANS TKE is initialized from surface-layer data
 * @param[in] z_phys_nd Nodal physical height used by terrain-aware surface calculations
 * @param[in] walldist Wall distance used when updating boundary TKE
 * @param[in] max_iters Maximum iterations to use in the MOST flux solve
 */
void
SurfaceLayer::update_fluxes (const int& lev,
                             const double& elapsed_time,
                             const double& elapsed_time_since_start_low,
                             MultiFab& cons_in,
                             const std::unique_ptr<MultiFab>& z_phys_nd,
                             const std::unique_ptr<MultiFab>& walldist,
                             int max_iters)
{
    BL_PROFILE("SurfaceLayer::update_fluxes()");
    auto reset_failure = [this] () {
        auto* failure = m_surface_conversion_failure.dataPtr();
        ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept
        {
            *failure = erf_surface_temperature::ConversionFailure{};
        });
    };
    auto* conversion_fail = m_surface_conversion_failure.dataPtr();

    const bool zlo = (int) m_face == Orientation::zlo();
    const bool has_sst_tsk = zlo && !m_sst_lev[lev].empty() && m_sst_lev[lev][0];
    const bool has_sfc_sst = zlo && m_use_sfc_sst;
    // Keep this predicate aligned with the absolute-temperature producer below: the
    // bulk-coefficient path consumes t_surf without selecting SURFACE_TEMPERATURE.
    const bool has_absolute_temperature = surf_temp_is_absolute &&
        (theta_type == ThetaCalcType::SURFACE_TEMPERATURE ||
         flux_type == FluxCalcType::BULK_COEFF);
    const bool has_coupled_sst = zlo && lev < static_cast<int>(m_coupled_sst_lev.size()) &&
                                 m_coupled_sst_lev[lev];
    const bool has_lsm_temperature_conversion =
        zlo && m_has_lsm_tsurf && m_use_lsm_skin_temperature;
    const bool has_skin_temperature = zlo && lev < static_cast<int>(m_skin_tsurf_lev.size()) &&
                                     m_skin_tsurf_lev[lev];
    const bool check_surface_temperature = has_sst_tsk || has_sfc_sst ||
        has_absolute_temperature || has_coupled_sst || has_lsm_temperature_conversion ||
        has_skin_temperature;
    const bool check_surface_humidity = use_moisture;
    if (check_surface_temperature || check_surface_humidity) {
        reset_failure();
    }
    // Update with SST/TSK data if we have a valid pointer.
    //
    // This runs even when an ocean coupler is active: it is the only writer of
    // t_surf over land, and it is the fallback for the water cells the coupler
    // does not cover. Coupled SST is applied below and only where the coupler
    // actually supplied a value, so the lower-boundary data is the base layer
    // rather than an alternative to it.
    //
    // Without an SST at the level, neither the SST nor the TSK is taken; the restart of
    // an older checkpoint judges its fields by the same condition
    // (erf_checkpoint_surface_temperature::restart_surface_temperature_use).
    if (has_sst_tsk) {
        fill_tsurf_with_sst_and_tsk(lev, elapsed_time_since_start_low, cons_in, z_phys_nd,
                                    conversion_fail);
    }
    if (has_sfc_sst) {
        // Set tsurf to time varying SST from sfc file
        fill_tsurf_with_sfc_sst(lev, elapsed_time, cons_in, z_phys_nd, conversion_fail);
    }

    // Apply heating rate if needed.  The rate is applied from the start of the
    // simulation, so it is given the elapsed simulation time, not the time since the
    // start of the lower-boundary data: that includes start_time, which with
    // erf.start_datetime and no wrflowinp file is the epoch time of the start.
    if (theta_type == ThetaCalcType::SURFACE_TEMPERATURE) {
        update_surf_temp(elapsed_time);
    }
    if (has_absolute_temperature) {
        // bulk_coeff reads t_surf without selecting the surface-temperature formulation;
        // its absolute temperature is converted with the current surface pressure too.
        // Heating-rate updates remain exclusive to SURFACE_TEMPERATURE above.
        fill_tsurf_with_abs_surf_temp(lev, elapsed_time, cons_in, z_phys_nd,
                                      conversion_fail);
    }

    // Overwrite the covered water cells with coupled ocean SST. This must come
    // after update_surf_temp, which is a whole-domain setVal, and before
    // fill_qsurf_with_qsat, which derives sea-surface humidity from t_surf.
    if (zlo) {
        fill_tsurf_with_coupled_sst(lev, cons_in, z_phys_nd, conversion_fail);
    }

    // Update land surface temp if we have a valid pointer
    if (zlo && m_has_lsm_tsurf) {
        get_lsm_tsurf(lev, cons_in, z_phys_nd, conversion_fail);
    }

    // An external skin temperature (the two-stream surface energy balance's) owns
    // the land surface temperature; last, so it replaces what was written above.
    if (has_skin_temperature) {
        fill_tsurf_with_skin_temperature(lev, cons_in, z_phys_nd, conversion_fail);
    }

    // Dry updates have no later humidity check, so validate their temperature conversions
    // here before a flux kernel can consume them. Moist updates keep the record for qsat and
    // validate once at the end, after the humidity producers have finished.
    if (!check_surface_humidity && check_surface_temperature) {
        erf_surface_temperature::abort_on_conversion_failure(
            "SurfaceLayer temperature update", lev, m_surface_conversion_failure.dataValue());
    }

    // Update qsurf with qsat over sea
    if (check_surface_humidity) {
        fill_qsurf_with_qsat(lev, cons_in, z_phys_nd, conversion_fail);
    }

    // Fill interior ghost cells
    fill_planar_boundary(lev, *t_surf[lev]);

    // Over a moving surface the averages must read the velocities relative to it, which
    // update_mac_ptrs points them at; anything that points them back at the level's own
    // velocities in between would silently average the absolute wind
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!m_use_surface_current ||
        (m_ma.get_field_ptr(lev, 0) == m_rel_xvel[lev].get() &&
         m_ma.get_field_ptr(lev, 1) == m_rel_yvel[lev].get()),
        "The surface-layer averages do not read the wind relative to the surface current: "
        "call update_mac_ptrs before update_fluxes.");

    // Compute plane averages for all vars (regardless of flux type)
    m_ma.compute_averages(lev);

    // The skin's surface mixing ratio over land (the two-stream balance's), relative to the
    // reference-height mixing ratio just averaged, which the moisture flux then uses.
    if (zlo && use_moisture &&
        lev < static_cast<int>(m_skin_tsurf_lev.size()) && m_skin_tsurf_lev[lev] &&
        lev < static_cast<int>(m_skin_moisture_lev.size()) && m_skin_moisture_lev[lev]) {
        fill_qsurf_with_skin_moisture(lev, cons_in, z_phys_nd, conversion_fail);
        fill_planar_boundary(lev, *q_surf[lev]);
    }

    // The averaging work between qsat and the optional skin-moisture fill reads atmospheric
    // fields, not q_surf. Check their shared failure record before any surface-flux kernel.
    if (check_surface_humidity) {
        erf_surface_temperature::abort_on_conversion_failure(
            "SurfaceLayer surface humidity update", lev, m_surface_conversion_failure.dataValue());
    }

    // NOTE: Over land, iterate only where the LSM flux is invalid; the LSM-valid
    //       columns are filled by compute_sfc_params_from_lsm_fluxes below.
    // ***************************************************************
    // Iterate the fluxes if moeng type
    // First iterate over land -- the only model for surface roughness
    // over land is fixed: RoughCalcType::CONSTANT, or VEGETATION_TABLE (per column, planar only)
    // ***************************************************************
    if (flux_type == FluxCalcType::MOENG ||
        flux_type == FluxCalcType::ROTATE) {
        bool is_land = true;
        // Do we have a constant flux for moisture over land?
        bool cons_qflux = ( (moist_type == MoistCalcType::MOISTURE_FLUX) ||
                            (moist_type == MoistCalcType::ADIABATIC) );
        if (m_terrain_type != TerrainType::EB) {
            if (theta_type == ThetaCalcType::HEAT_FLUX) {
                if (land_roughness_is_fixed()) {
                    surface_flux most_flux(surf_temp_flux, surf_moist_flux, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_land");
                }
            } else if (theta_type == ThetaCalcType::SURFACE_TEMPERATURE) {
                if (land_roughness_is_fixed()) {
                    surface_temp most_flux(surf_temp_flux, surf_moist_flux, cons_qflux,
                                           m_face.coordDir(), m_face.isLow());
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_land");
                }
            } else if ((theta_type == ThetaCalcType::ADIABATIC) &&
                       (moist_type == MoistCalcType::ADIABATIC)) {
                if (land_roughness_is_fixed()) {
                    adiabatic most_flux(surf_temp_flux, surf_moist_flux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_land");
                }
            } else {
                amrex::Abort("Unknown value for theta_type");
            }
        // EB
        } else {
            if (theta_type == ThetaCalcType::HEAT_FLUX) {
                if (rough_type_land == RoughCalcType::CONSTANT) {
                    surface_flux_eb most_flux(surf_temp_flux, surf_moist_flux, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_land");
                }
            } else if (theta_type == ThetaCalcType::SURFACE_TEMPERATURE) {
                if (rough_type_land == RoughCalcType::CONSTANT) {
                    surface_temp_eb most_flux(surf_temp_flux, surf_moist_flux, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_land");
                }
            } else if ((theta_type == ThetaCalcType::ADIABATIC) &&
                       (moist_type == MoistCalcType::ADIABATIC)) {
                if (rough_type_land == RoughCalcType::CONSTANT) {
                    adiabatic_eb most_flux(surf_temp_flux, surf_moist_flux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_land");
                }
            } else {
                amrex::Abort("Unknown value for theta_type");
            }
        } // EB
    } // MOENG -- LAND

    // Update u*/T*/q*/L over land (iterations or from LSM fluxes)
    if (m_has_lsm_fluxes) {
        compute_sfc_params_from_lsm_fluxes(lev, cons_in);
    }

    // ***************************************************************
    // Iterate the fluxes if moeng type
    // Next iterate over sea -- the models for surface roughness
    // over sea are CONSTANT (z0_const), CHARNOCK, DONELAN, MODIFIED_CHARNOCK or WAVE_COUPLED
    // NOTE: Sea surface fluxes are not supported for EB terrain
    // ***************************************************************
    if ((flux_type == FluxCalcType::MOENG ||
         flux_type == FluxCalcType::ROTATE) &&
        m_terrain_type != TerrainType::EB) {
        bool is_land = false;
        // NOTE: Do not allow default to adiabatic over sea (we have Qvs at surface)
        // Do we have a constant flux for moisture over sea?
        bool cons_qflux = (moist_type == MoistCalcType::MOISTURE_FLUX);
        // The wave fields come from a wave model, through a driver at level 0 only
        if (rough_type_sea == RoughCalcType::WAVE_COUPLED &&
            (!m_Hwave_lev[lev] || !m_Lwave_lev[lev])) {
            amrex::Abort("erf.most.roughness_type_sea = wave_coupled needs the wave height and "
                         "wavelength from a wave model, which nothing supplies at level " +
                         std::to_string(lev) + ": run ERF coupled to WW3 through COASTER, "
                         "which supplies them at level 0 only");
        }
            if (theta_type == ThetaCalcType::HEAT_FLUX) {
                if (rough_type_sea == RoughCalcType::CONSTANT) {
                    surface_flux most_flux(surf_temp_flux, surf_moist_flux, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::CHARNOCK) {
                    surface_flux_charnock most_flux(surf_temp_flux, surf_moist_flux,
                                                    cnk_a, smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::MODIFIED_CHARNOCK) {
                    surface_flux_mod_charnock most_flux(surf_temp_flux, surf_moist_flux,
                                                        depth, smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::DONELAN) {
                    surface_flux_donelan most_flux(surf_temp_flux, surf_moist_flux,
                                                   smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::WAVE_COUPLED) {
                    surface_flux_wave_coupled most_flux(surf_temp_flux, surf_moist_flux,
                                                        smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_sea");
                }

            } else if (theta_type == ThetaCalcType::SURFACE_TEMPERATURE) {
                if (rough_type_sea == RoughCalcType::CONSTANT) {
                    surface_temp most_flux(surf_temp_flux, surf_moist_flux, cons_qflux,
                                           m_face.coordDir(), m_face.isLow());
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::CHARNOCK) {
                    surface_temp_charnock most_flux(surf_temp_flux, surf_moist_flux,
                                                    cnk_a, smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::MODIFIED_CHARNOCK) {
                    surface_temp_mod_charnock most_flux(surf_temp_flux, surf_moist_flux,
                                                        depth, smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::DONELAN) {
                    surface_temp_donelan most_flux(surf_temp_flux, surf_moist_flux,
                                                   smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::WAVE_COUPLED) {
                    surface_temp_wave_coupled most_flux(surf_temp_flux, surf_moist_flux,
                                                        smooth_flow_visc, cons_qflux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_sea");
                }

            } else if ((theta_type == ThetaCalcType::ADIABATIC) &&
                    (moist_type == MoistCalcType::ADIABATIC)) {
                if (rough_type_sea == RoughCalcType::CONSTANT) {
                    adiabatic most_flux(surf_temp_flux, surf_moist_flux);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::CHARNOCK) {
                    adiabatic_charnock most_flux(surf_temp_flux, surf_moist_flux,
                                                 cnk_a, smooth_flow_visc);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::MODIFIED_CHARNOCK) {
                    adiabatic_mod_charnock most_flux(surf_temp_flux, surf_moist_flux,
                                                     depth, smooth_flow_visc);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::DONELAN) {
                    adiabatic_donelan most_flux(surf_temp_flux, surf_moist_flux, smooth_flow_visc);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else if (rough_type_sea == RoughCalcType::WAVE_COUPLED) {
                    adiabatic_wave_coupled most_flux(surf_temp_flux, surf_moist_flux, smooth_flow_visc);
                    compute_fluxes(lev, max_iters, cons_in, most_flux, is_land);
                } else {
                    amrex::Abort("Unknown value for rough_type_sea");
                }
            } else {
                amrex::Abort("Unknown value for theta_type");
            }
    } // MOENG -- SEA

    if (flux_type == FluxCalcType::CUSTOM || flux_type == FluxCalcType::RICO) {
        if (m_use_sfc_fluxes) {
            // update custom surface fluxes interpolated from file
            update_sfc_time_index(elapsed_time);
            sfc_tflux = interpolate_sfc_column(elapsed_time, 2);
            sfc_qflux = interpolate_sfc_column(elapsed_time, 3);
            sfc_ustar = interpolate_sfc_column(elapsed_time, 4);

            amrex::Print() << " ABLMOST: Interpolating SHF and LHF at time "
                        << elapsed_time
                        << ": SHF = " << sfc_tflux
                        << " (W/m^2) LHF = " << sfc_qflux
                        << " (W/m^2) TAU = " << sfc_ustar
                        << " (m^2/s^2)" << std::endl;

            set_sfc_params_from_file_fluxes(lev, cons_in, sfc_tflux, sfc_qflux, sfc_ustar);
        } else if (custom_rhosurf > 0) {
            specified_rho_surf = true;
            u_star[lev]->setVal(std::sqrt(custom_rhosurf) * custom_ustar);
            t_star[lev]->setVal(custom_rhosurf * custom_tstar);
            q_star[lev]->setVal(custom_rhosurf * custom_qstar);
        } else {
            u_star[lev]->setVal(custom_ustar);
            t_star[lev]->setVal(custom_tstar);
            q_star[lev]->setVal(custom_qstar);
        }
    }

    // Custom fluxes can write whole fields; reset immersed columns before
    // the RANS boundary TKE calculation or any subsequent stress calculation.
    set_immersed_surface_params(lev);

    if (m_update_k_rans) {
        // Clamped divisor: the select is if-converted, so 1/theta_ref runs even
        //   when theta_ref = 0 and would trip fpe_trap_zero (see ERF_SetupDiff.H)
        const bool use_ref_theta = (theta_ref > 0);
        const Real inv_theta_ref = one / amrex::max(theta_ref, std::numeric_limits<Real>::min());
        const Real l_inv_theta0  = (use_ref_theta) ? inv_theta_ref : one;
        const Real l_inv_Cmu2    = inv_Cmu2;
        const bool l_moist_buoy  = m_k_moist_buoyancy;
        const int klo = m_geom[lev].Domain().smallEnd(2);
        IntVect ng = u_star[lev]->nGrowVect(); ng[2] = 0;

        for (MFIter mfi(cons_in); mfi.isValid(); ++mfi)
        {
            Box gpbx = mfi.tilebox(IntVect(0),ng);

            if (gpbx.smallEnd(2) != klo) { continue; }

            gpbx.makeSlab(2,klo);
            gpbx &= cons_in.fabbox(mfi.index());
            gpbx &= walldist->fabbox(mfi.index());
            if (gpbx.isEmpty()) { continue; }

            auto cons_arr = cons_in.array(mfi);
            const auto& u_star_arr = u_star[lev]->const_array(mfi);
            const auto& t_star_arr = t_star[lev]->const_array(mfi);
            const auto& q_star_arr = q_star[lev]->const_array(mfi);
            const auto& dist_arr   = walldist->const_array(mfi);

            ParallelFor(gpbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                Real rho = cons_arr(i,j,k,Rho_comp);
                // the buoyancy scale: theta*, or with erf.rans_moist_buoyancy the virtual
                // theta_v* = theta* (1 + epsv qv) + epsv theta q* over theta_v (the scale the
                // TKE buoyancy source and the immersed wall law use)
                Real bstar  = t_star_arr(i,j,0);
                Real btheta = cons_arr(i,j,k,RhoTheta_comp) / rho;
                if (l_moist_buoy) {
                    const Real qv = cons_arr(i,j,k,RhoQ1_comp) / rho;
                    bstar  = t_star_arr(i,j,0) * (one + epsv * qv) + epsv * btheta * q_star_arr(i,j,0);
                    btheta = btheta * (one + epsv * qv);
                }
                if (bstar < -1e-8) {
                    // Only destabilizing buoyancy flux affects the boundary k
                    // tstar < 0 ==> B > 0
                    Real B = -CONST_GRAV * l_inv_theta0 * u_star_arr(i,j,0) * bstar;
                    if (!use_ref_theta) {
                        // the dry form keeps its arithmetic (bit for bit)
                        if (l_moist_buoy) { B /= btheta; }
                        else { B *= cons_arr(i,j,k,Rho_comp) / cons_arr(i,j,k,RhoTheta_comp); }
                    }

                    // Axell & Liungman 2001, Eqn. 16
                    cons_arr(i,j,k,RhoKE_comp) = rho * l_inv_Cmu2 *
                        std::pow(
                            u_star_arr(i,j,0) * u_star_arr(i,j,0) * u_star_arr(i,j,0)
                            + KAPPA * B * dist_arr(i,j,k),
                        two/three);
                } else {
                    cons_arr(i,j,k,RhoKE_comp) = rho * l_inv_Cmu2 * u_star_arr(i,j,0) * u_star_arr(i,j,0);
                }
            });
        }
    }

    // If using Land and/or Urban models, then overwrite u_star and t_star with values calculated from the surface models
    //
    // Gate on whether the surface models have actually advanced, not on the lower-boundary-data
    // clock: elapsed_time_since_start_low is offset by (start_time - start_low_time), so it is
    // already positive at step 0 when the wrflowinp series starts before erf.start_time (which
    // would let the still-uninitialized u*/t*/q* overwrite the MOST values), and it never becomes
    // positive at all when the series starts after it.
    if (use_surface_model && !surf_model_fluxes && m_surf_model->fields_are_valid()) {
        for (MFIter mfi(*u_star[lev]); mfi.isValid(); ++mfi)
        {
            Box gtbx = mfi.growntilebox();
            // The surface-model fields need not carry lateral ghost cells, so a ghost
            // column takes the nearest valid column's values, as in
            // compute_sfc_params_from_lsm_fluxes; fill_planar_boundary below then fills
            // the interior and periodic ghosts.
            const NearestColumn col(mfi.validbox());

            auto u_star_arr = u_star[lev]->array(mfi);
            auto t_star_arr = t_star[lev]->array(mfi);
            auto q_star_arr = q_star[lev]->array(mfi);
            auto olen_arr   = olen[lev]->array(mfi);

            // Land mask array if it exists
            auto lmask_arr = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                     Array4<int> {};

            auto lsm_tstar_arr = Array4<Real> {};
            auto lsm_qstar_arr = Array4<Real> {};
            auto lsm_ustar_arr = Array4<Real> {};
            auto lsm_olen_arr  = Array4<Real> {};
            if (use_surface_model) {
                auto mf = m_surf_model->get_field("tstar", lev);
                lsm_tstar_arr = (mf) ? mf->array(mfi) : Array4<Real> {};
                mf = m_surf_model->get_field("qstar", lev);
                lsm_qstar_arr = (mf) ? mf->array(mfi) : Array4<Real> {};
                mf = m_surf_model->get_field("ustar", lev);
                lsm_ustar_arr = (mf) ? mf->array(mfi) : Array4<Real> {};
                mf = m_surf_model->get_field("olen", lev);
                lsm_olen_arr = (mf) ? mf->array(mfi) : Array4<Real> {};
            }

            ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                // Overwrite ustar, tstar, qstar, and olen computed above with LSM values
                if (lmask_arr(i,j,0) == 1) {
                    const int li = col.i(i);
                    const int lj = col.j(j);
                    if (lsm_tstar_arr) t_star_arr(i,j,k) = lsm_tstar_arr(li,lj,0);
                    if (lsm_qstar_arr) q_star_arr(i,j,k) = lsm_qstar_arr(li,lj,0);
                    if (lsm_ustar_arr) u_star_arr(i,j,k) = lsm_ustar_arr(li,lj,0);
                    if (lsm_olen_arr)  olen_arr(i,j,k)   = lsm_olen_arr(li,lj,0);
                }
            });
        }

    }

    if (m_terrain_type == TerrainType::EB || m_face.coordDir() == 2) {
        fill_planar_boundary(lev, *u_star[lev]);
        if (m_include_wstar) { fill_planar_boundary(lev, *w_star[lev]); }
        fill_planar_boundary(lev, *t_star[lev]);
        fill_planar_boundary(lev, *q_star[lev]);
        fill_planar_boundary(lev, *olen[lev]);
        // The flux iterations also write the surface values on the grown box: t_surf with a
        // heat flux and q_surf with a moisture flux (most_flux_outputs, and the spec_qflux
        // branches of the kernels).  A ghost column decides from its own grid's nearest
        // column whether it takes the LSM flux, so at a seam it can be iterated while the
        // grid owning it is not; without a refill its ghost kept that value (issue #5257).
        fill_planar_boundary(lev, *t_surf[lev]);
        fill_planar_boundary(lev, *q_surf[lev]);
        // A Charnock, Donelan or wave-coupled roughness is iterated on the grown box, from
        // the z0 stored there; without this its ghost cells kept each box's own value, which
        // a restart (that refills them from the valid cells) does not reproduce.  The LSM
        // and bulk-coefficient paths also recover z0 on the grown box (Compute_roughness).
        // A constant or file roughness is not rewritten, and needs no fill here
        // (read_custom_roughness fills a file roughness once).
        if (m_var_z0 || m_has_lsm_fluxes || flux_type == FluxCalcType::BULK_COEFF) {
            fill_planar_boundary(lev, z_0[lev]);
        }
    } else {
        // The ordinary FillBoundary is unsafe for lateral walls: the
        // collapsed layout contains FABs from interior grids whose surface
        // parameters were never computed. Exchange only after all flux
        // iterations have written the selected face FABs, and copy the
        // communicated values back only to those FABs.  z0 is not among them:
        // a variable sea roughness is allowed on the z-low face only (see
        // make_SurfaceLayer_at_level), so z0 is never iterated on a lateral face.
        fill_lateral_surface_parameter_ghosts(lev);
    }
}

/**
 * Fill the ghost cells of a planar surface-layer MultiFab.
 *
 * The planar MultiFabs hold one box per 3D box, so a 3D BoxArray split in z gives
 * duplicate planar boxes of which only the surface copy is computed; a FillBoundary
 * could then fill a ghost cell from an uncomputed copy (see PlanarBoundary).  With
 * the split, the valid region of the uncomputed copies is filled as well.  With EB
 * terrain the fields are 3D and FillBoundary is well defined.
 *
 * On a z face, the ghost cells beyond a non-periodic lateral edge are then given one value
 * per cell, that of the grid holding the column they face (reconcile_outside_domain): next
 * to a box seam two grids hold such a cell, and each producer fills its own copy from its
 * own grid.  So these fields do not depend on the decomposition there, and a checkpoint,
 * which keeps one copy, restarts from the same values.
 *
 * @param[in]     lev Current level
 * @param[in,out] mf  Planar MultiFab to fill
 */
void
SurfaceLayer::fill_planar_boundary (const int& lev, MultiFab& mf)
{
    // PlanarBoundary handles both z-low and z-high z-collapsed arrays split
    // in z. EB fields use ordinary FillBoundary because their 3-D layout has
    // no duplicate collapsed surface boxes. Lateral planar fields need a
    // selective exchange so an interior grid cannot provide wall data.
    if (m_terrain_type == TerrainType::EB) {
        mf.FillBoundary(m_geom[lev].periodicity());
    } else if (m_face.coordDir() != 2) {
        fill_lateral_surface_parameter_ghosts(lev, &mf);
    } else {
        m_planar_bndry[lev].fill(mf, m_geom[lev].periodicity());
        m_planar_bndry[lev].reconcile_outside_domain(mf, m_geom[lev]);
    }
}

void
SurfaceLayer::set_land_roughness (int lev, const MultiFab& z0_columns)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(land_roughness_is_fixed(),
        "SurfaceLayer::set_land_roughness needs most.roughness_type_land = constant or "
        "vegetation_table");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_face.coordDir() == 2 && m_face.isLow() &&
                                     m_terrain_type != TerrainType::EB,
        "SurfaceLayer::set_land_roughness is defined for the planar z-low face only");
    AMREX_ALWAYS_ASSERT(lev < static_cast<int>(z_0.size()) && z_0[lev].ok());
    AMREX_ALWAYS_ASSERT(z0_columns.nComp() == 1 && z0_columns.boxArray().ixType().cellCentered());

    // The map's 2D grids hold one box per column region; the planar z0 may hold several
    // copies of a box (a grid split in z). Every copy receives the map's values, its ghost
    // columns included: fill_planar_boundary below fills the interior, periodic and
    // outside-domain ghosts again, but not those at a coarse/fine boundary, which the
    // fluxes on the grown boxes read.
    const IntVect ng = z_0[lev].nGrowVect();
    MultiFab z0_new(z_0[lev].boxArray(), z_0[lev].DistributionMap(), 1, ng);
    z0_new.setVal(Real(-1.0));
    z0_new.ParallelCopy(z0_columns, 0, 0, 1, z0_columns.nGrowVect(), ng);

    for (MFIter mfi(z_0[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.growntilebox(ng);
        const auto src = z0_new.const_array(mfi);
        const auto dst = z_0[lev].array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // A water column (value <= 0) keeps its roughness (sea, or z0_const).
            if (src(i, j, k) > Real(0.0)) { dst(i, j, k) = src(i, j, k); }
        });
    }
    fill_planar_boundary(lev, z_0[lev]);
    check_zref_above_z0(lev);
}

Real
SurfaceLayer::surface_sum (const int& lev, const MultiFab& mf, int comp) const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_face.coordDir() == 2,
        "SurfaceLayer::surface_sum is only defined for a surface layer on a z face");
    if (m_terrain_type == TerrainType::EB) {
        // EB fields live on the full 3D BoxArray without duplicates: sum the lowest plane
        return sumToLine(mf, comp, 1, m_geom[lev].Domain(), 2)[0];
    }
    // A face-centered planar field (the MOST velocity averages) shares the planar BoxArray
    // but not its index type, and neighboring surface boxes would then share a face, which
    // this sum would count twice
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(mf.boxArray().ixType().cellCentered(),
        "SurfaceLayer::surface_sum is only defined for a cell-centered planar MultiFab");
    const PlanarBoundary& pb = m_planar_bndry[lev];
    MultiFab surface_copy(pb.surface_boxes(), pb.surface_dm(), 1, 0);
    pb.gather_surface(mf, surface_copy, comp, 0, 1);
    return surface_copy.sum(0);
}

void
SurfaceLayer::update_sfc_time_index (const Real& elapsed_time)
{
    if (sfc.empty() || sfc[0].size() < 2) { return; }

    Real t1 = sfc[0][sfc_time_ind+1];
    while (elapsed_time >= t1)
    {
        int prev_index = sfc_time_ind;
        sfc_time_ind = std::min(sfc_time_ind + 1, int(sfc[0].size() - 2));
        t1 = sfc[0][sfc_time_ind+1];
        if (prev_index == sfc_time_ind) {
            break;
        }
    }
}

Real
SurfaceLayer::interpolate_sfc_column (const Real& elapsed_time,
                                      int col) const
{
    if (sfc.empty() || sfc[0].empty()) { return zero; }
    if (sfc[0].size() == 1) { return sfc[col][0]; }

    const Real t0 = sfc[0][sfc_time_ind];
    const Real t1 = sfc[0][sfc_time_ind+1];
    const Real x0 = sfc[col][sfc_time_ind];
    const Real x1 = sfc[col][sfc_time_ind+1];

    if (elapsed_time < t0) {
        return x0;
    }

    if (t0 == t1 || elapsed_time > t1) {
        return x1;
    }

    const Real dt = (elapsed_time - t0) / (t1 - t0);
    return x0 + (x1 - x0) * dt;
}

/**
 * Function to compute the fluxes (u^star and t^star) for Monin Obukhov similarity theory
 *
 * @param[in] lev Current level
 * @param[in] max_iters Maximum iterations to use
 * @param[in] cons_in Conserved state whose grids define the surface iteration
 * @param[in] most_flux Flux-iteration functor used to compute ustar, tstar, qstar, and related fields
 * @param[in] is_land Selects whether land or sea cells are updated
 */
template <typename FluxIter>
void
SurfaceLayer::compute_fluxes (const int& lev,
                              const int& max_iters,
                              MultiFab& /*cons_in*/,
                              const FluxIter& most_flux,
                              bool is_land)
{
    // The kernel with this surface layer's similarity functions (most.stable_functions)
    FluxIter flux_iter = most_flux;
    flux_iter.set_similarity_funs(m_sfuns);

    // Pointers to the computed averages
    const auto *const tm_ptr      = m_ma.get_average(lev,3); // potential temperature
    const auto *const qvm_ptr     = m_ma.get_average(lev,4); // water vapor mixing ratio
    const auto *const tvm_ptr     = m_ma.get_average(lev,5); // virtual potential temperature
    const auto *const umm_ptr     = m_ma.get_average(lev,6); // horizontal velocity magnitude
    const auto *const uw_mag_mean = m_ma.get_average(lev,7); // x/z velocity magnitude
    const auto *const vw_mag_mean = m_ma.get_average(lev,8); // y/z velocity magnitude
    const auto *const zref_ptr    = m_ma.get_zref(lev);      // reference height
    const bool l_use_eb = (m_terrain_type == TerrainType::EB);

    const int dir = m_face.coordDir();
    // The source fields and Taus use the same BoxArray ordering and
    // DistributionMapping. Full-state fields follow cons_in, while the
    // collapsed SurfaceLayer/MOSTAverage fields follow u_star.
    int sm_index = 0;
    if (m_face.isLow()) {
        sm_index = m_geom[lev].Domain().smallEnd(dir);
    } else {
        sm_index = m_geom[lev].Domain().bigEnd(dir);
    }

    // Use the 2-D surface mask as the iterator so ranks participate only when
    // their grids coincide with the selected face.
    for (MFIter mfi(*m_lmask_lev[lev][0]); mfi.isValid(); ++mfi)
    {
        // Face ownership is a property of the full grid, not an individual
        // tile. Keep the tile box for the kernel below, but test the valid
        // box so all tiles of a face-owning grid are processed.
        Box vbx = mfi.validbox();
        const Box tbx = mfi.tilebox();
        Box gtbx = mfi.growntilebox();

        // Since lmask is used in the MFIter, its z extent is collapsed.  The
        // lateral kernels need the full z column; z-face ownership is instead
        // determined from the original 3-D surface-copy mapping.
        if (dir != 2 || l_use_eb) {
            gtbx.setSmall(2, m_geom[lev].Domain().smallEnd(2));
            gtbx.setBig(2, m_geom[lev].Domain().bigEnd(2));
        }

        const bool owns_surface = l_use_eb || dir != 2 ||
            m_planar_bndry[lev].is_surface_copy(mfi.index());
        if (!owns_surface) {
            continue;
        }

        if (dir != 2) {
            if (m_face.isLow()) {
                if (vbx.smallEnd(dir) != sm_index ||
                    tbx.smallEnd(dir) != sm_index) {
                    continue;
                }
            } else {
                if (vbx.bigEnd(dir) != sm_index ||
                    tbx.bigEnd(dir) != sm_index) {
                    continue;
                }
            }
        }

        if (m_face.isLow()) {
            gtbx.setSmall(dir, sm_index);
            gtbx.setBig(dir, sm_index);
        } else {
            gtbx.setSmall(dir, sm_index);
            gtbx.setBig(dir, sm_index);
        }

        // X/Y faces still need the full valid z column
        if (!l_use_eb && dir == 2) {
            gtbx.makeSlab(2, sm_index);
        } else {
            gtbx.setBig(2, m_geom[lev].Domain().bigEnd(2));
        }

        // The mask iterator can have more lateral ghost cells than the
        // surface-layer fields, and an EB FAB may be decomposed in z. Keep
        // the face selection above, but never launch outside the target FAB.
        gtbx &= u_star[lev]->fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        // Land columns with a valid LSM flux are skipped here and filled instead by
        // compute_sfc_params_from_lsm_fluxes.  The decision for a ghost column is made from
        // the nearest valid column, as that routine makes it; fill_planar_boundary then
        // replaces the interior and periodic ghosts with the owning grid's values.  (The
        // face stresses in compute_SurfaceLayer_bcs read one lateral ghost of the fluxes
        // where a grid of the level holds it, and the nearest column elsewhere.)
        // Both take the fluxes from get_lsm_flux_view and test them with
        // SurfaceFluxView::valid, so a column with lmask == 1 gets exactly one of the two.
        // (compute_sfc_params_from_lsm_fluxes also treats a missing lmask as land.)
        // Every field written here on the grown box must be refilled at the end of update_fluxes.
        const NearestColumn col(vbx);

        auto u_star_arr = u_star[lev]->array(mfi);
        auto t_star_arr = t_star[lev]->array(mfi);
        auto q_star_arr = q_star[lev]->array(mfi);
        auto t_surf_arr = t_surf[lev]->array(mfi);
        auto q_surf_arr = q_surf[lev]->array(mfi);
        auto olen_arr   = olen[lev]->array(mfi);

        const auto tm_arr   = tm_ptr->array(mfi);
        const auto tvm_arr  = tvm_ptr->array(mfi);
        const auto qvm_arr  = qvm_ptr->array(mfi);
        const auto umm_arr  = umm_ptr->array(mfi);
        const auto vwmm_arr = (dir == 0) ? vw_mag_mean->array(mfi) : Array4<Real>{};
        const auto uwmm_arr = (dir == 1) ? uw_mag_mean->array(mfi) : Array4<Real>{};
        const auto zref_arr = zref_ptr->array(mfi);

        // umm depending on face direction (YZ, XZ, XY)
        const auto dir_umm_arr = ((dir == 0) ? vwmm_arr : ((dir == 1) ? uwmm_arr : umm_arr));
        const auto z0_arr   = z_0[lev].array(mfi);

        // PBL height if we need to calculate wstar for the Beljaars correction
        // TODO: can/should we apply this in LES mode?
        const auto w_star_arr = (m_include_wstar) ? w_star[lev].get()->array(mfi) : Array4<Real> {};
        const auto pblh_arr   = (m_include_wstar) ? pblh[lev].get()->array(mfi) : Array4<Real> {};

        // Wave properties if they exist
        const auto Hwave_arr = (m_Hwave_lev[lev]) ? m_Hwave_lev[lev]->array(mfi) : Array4<Real> {};
        const auto Lwave_arr = (m_Lwave_lev[lev]) ? m_Lwave_lev[lev]->array(mfi) : Array4<Real> {};
        const auto eta_arr   = (m_eddyDiffs_lev[lev]) ? m_eddyDiffs_lev[lev]->array(mfi) : Array4<Real> {};

        // Land mask array if it exists
        auto lmask_arr    = (m_lmask_lev[lev][0])    ? m_lmask_lev[lev][0]->array(mfi) :
                                                       Array4<int> {};

        // Get EB flags if needed
        const auto flag_arr = (l_use_eb) ? m_eb_vec[lev]->get_const_factory()->getMultiEBCellFlagFab()[mfi].const_array() : Array4<const EBCellFlag>{};

        // Get LSM flux arrays (z-low face only; the other faces never use them)
        const bool use_lsm_fluxes = is_land && m_has_lsm_fluxes &&
                                    dir == 2 && m_face.isLow();
        const SurfaceFluxView lsm_flux = (use_lsm_fluxes) ? get_lsm_flux_view(lev, mfi)
                                                          : SurfaceFluxView{};

        if (!l_use_eb) {
            ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                // always check for land mask at k=0 even if on other faces
                const bool iterate_land = ( is_land && lmask_arr(i,j,0) == 1 &&
                                           !(use_lsm_fluxes && lsm_flux.valid(col.i(i), col.j(j))) );
                const bool iterate_sea  = (!is_land && lmask_arr(i,j,0) == 0 );
                if (iterate_land || iterate_sea)
                {
                    // NOTE: All 2D MFs so k index is always 0 from ba2d definition
                    flux_iter.iterate_flux(i, j, k, max_iters,
                                           zref_arr,                            // set in most average
                                           z0_arr,                              // updated if(!is_land)
                                           dir_umm_arr, tm_arr, tvm_arr, qvm_arr,
                                           u_star_arr,                          // updated
                                           w_star_arr,                          // updated if(m_include_wstar)
                                           t_star_arr, q_star_arr,              // updated
                                           t_surf_arr, q_surf_arr, olen_arr,    // updated
                                           pblh_arr,                            // updated if(m_include_wstar)
                                           Hwave_arr, Lwave_arr, eta_arr);
                }
            });
        // EB
        } else {
            if (std::is_same<FluxIter, adiabatic_eb>::value ||
                std::is_same<FluxIter, surface_temp_eb>::value ||
                std::is_same<FluxIter, surface_flux_eb>::value) {
                ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    const bool iterate_land = ( is_land && lmask_arr(i,j,0) == 1 &&
                                               !(use_lsm_fluxes && lsm_flux.valid(col.i(i), col.j(j))) );
                    const bool iterate_sea  = (!is_land && lmask_arr(i,j,0) == 0 );
                    if (iterate_land || iterate_sea)
                    {
                        if (flag_arr(i,j,k).isSingleValued()) {
                            flux_iter.iterate_flux(i, j, k, max_iters,
                                                   zref_arr,                            // set in most average
                                                   z0_arr,                              // updated if(!is_land)
                                                   umm_arr, tm_arr, tvm_arr, qvm_arr,
                                                   u_star_arr,                          // updated
                                                   w_star_arr,                          // updated if(m_include_wstar)
                                                   t_star_arr, q_star_arr,              // updated
                                                   t_surf_arr, q_surf_arr, olen_arr,    // updated
                                                   pblh_arr,                            // updated if(m_include_wstar)
                                                   Hwave_arr, Lwave_arr, eta_arr);
                        }
                    }
                });
            } else {
                amrex::Abort("FluxIter type not supported for EB");
            }
        }
    }
}

// Defined here for the unit tests, which run this kernel by itself.
template void SurfaceLayer::compute_fluxes<surface_temp> (const int&, const int&, MultiFab&,
                                                          const surface_temp&, bool);

void
SurfaceLayer::fill_lateral_surface_parameter_ghosts (const int& lev,
                                                     MultiFab* selected_field)
{
    const int dir = m_face.coordDir();
    AMREX_ALWAYS_ASSERT(dir < 2);

    const iMultiFab& surface_mask = *m_lmask_lev[lev][0];
    const int face_index = m_face.isLow()
        ? m_geom[lev].Domain().smallEnd(dir)
        : m_geom[lev].Domain().bigEnd(dir);
    const auto& mask_ba = surface_mask.boxArray();

    IntVect period = m_geom[lev].periodicity().intVect();
    period[dir] = 0; // The selected wall is not a periodic source plane.
    const Periodicity tangential_periodicity(period);

    Vector<MultiFab*> fields;
    if (selected_field) {
        fields.push_back(selected_field);
    } else {
        const Vector<MultiFab*> all_fields{
            u_star[lev].get(), t_star[lev].get(), q_star[lev].get(), olen[lev].get(),
            t_surf[lev].get(), q_surf[lev].get(), pblh[lev].get(),
            surface_diagnostic_source[lev].get()};
        for (MultiFab* field : all_fields) {
            if (field) { fields.push_back(field); }
        }
        if (m_include_wstar && w_star[lev]) { fields.push_back(w_star[lev].get()); }
    }

    for (MultiFab* field : fields) {
        // Each parameter field owns its own index type and BoxArray. Build
        // the compact layout from that field rather than reusing u_star's
        // layout for all parameters.
        BoxList face_boxes;
        Vector<int> face_pmap;
        Vector<int> source_indices;
        const auto& source_ba = field->boxArray();
        const auto& source_pmap = field->DistributionMap().ProcessorMap();
        for (int ibox = 0; ibox < mask_ba.size(); ++ibox) {
            const Box& mask_box = mask_ba[ibox];
            const bool owns_face = m_face.isLow()
                ? mask_box.smallEnd(dir) == face_index
                : mask_box.bigEnd(dir) == face_index;
            if (!owns_face) { continue; }

            face_boxes.push_back(source_ba[ibox]);
            face_pmap.push_back(source_pmap[ibox]);
            source_indices.push_back(ibox);
        }
        if (face_boxes.isEmpty()) { continue; }

        BoxArray face_ba(std::move(face_boxes));
        DistributionMapping face_dm(std::move(face_pmap));
        MultiFab face_values(face_ba, face_dm, 1, field->nGrowVect());

        // Selectively gather only face-owned FABs. A direct FillBoundary on
        // field would also treat interior-grid FABs as valid sources because
        // all lateral FABs collapse onto the same wall plane.
        for (MFIter fmfi(face_values, false); fmfi.isValid(); ++fmfi) {
            const int compact_index = fmfi.index();
            const int source_index = source_indices[compact_index];
            const auto src = field->const_array(source_index);
            const auto dst = face_values.array(fmfi);
            // Preserve the source FAB's existing ghosts.  A nonperiodic
            // physical ghost has no FillBoundary source, so leaving the
            // temporary FAB uninitialized would replace a valid local value
            // with garbage at mixed-face corners.
            Box source_fab = field->boxArray()[source_index];
            source_fab.grow(field->nGrowVect());
            const Box copy_box = fmfi.fabbox() & source_fab;
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                !copy_box.isEmpty(),
                "Temporary surface-layer source copy has no valid overlap.");
            ParallelFor(copy_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                dst(i,j,k) = src(i,j,k);
            });
        }
        Gpu::streamSynchronize();

        face_values.FillBoundary(tangential_periodicity);

        for (MFIter fmfi(face_values, false); fmfi.isValid(); ++fmfi) {
            const int compact_index = fmfi.index();
            const int source_index = source_indices[compact_index];
            const auto src = face_values.const_array(fmfi);
            const auto dst = field->array(source_index);
            Box source_fab = field->boxArray()[source_index];
            source_fab.grow(field->nGrowVect());
            const Box copy_box = fmfi.fabbox() & source_fab;
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                !copy_box.isEmpty(),
                "Mapped surface-layer ghost copy has no valid overlap with its source FAB.");
            ParallelFor(copy_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                dst(i,j,k) = src(i,j,k);
            });
        }
    }
    Gpu::streamSynchronize();
}


/**
 * Wrapper to impose Monin Obukhov similarity theory fluxes by populating ghost cells.
 *
 * @param[in] lev Current level
 * @param[in] mfs State MultiFabs used to compute the boundary fluxes
 * @param[in,out] Tau_lev Diffusive stress MultiFabs populated with surface stresses
 * @param[in,out] xheat_flux x-face heat-flux MultiFab, used when rotated fluxes are enabled
 * @param[in,out] yheat_flux y-face heat-flux MultiFab, used when rotated fluxes are enabled
 * @param[in,out] zheat_flux z-face heat-flux MultiFab populated with vertical surface heat flux
 * @param[in,out] xqv_flux x-face moisture-flux MultiFab, used when rotated fluxes and moisture are enabled
 * @param[in,out] yqv_flux y-face moisture-flux MultiFab, used when rotated fluxes and moisture are enabled
 * @param[in,out] zqv_flux z-face moisture-flux MultiFab populated when moisture is enabled
 * @param[in] z_phys Nodal physical height used to rotate terrain-following fluxes
 */
void
SurfaceLayer::impose_SurfaceLayer_bcs (const int& lev,
                                       Vector<const MultiFab*> mfs,
                                       Vector<std::unique_ptr<MultiFab>>& Tau_lev,
                                       MultiFab* xheat_flux,
                                       MultiFab* yheat_flux,
                                       MultiFab* zheat_flux,
                                       MultiFab* xqv_flux,
                                       MultiFab* yqv_flux,
                                       MultiFab* zqv_flux,
                                       const MultiFab* z_phys,
                                       MultiFab* mf_surface_fluxes)
{
    if (flux_type == FluxCalcType::MOENG) {
        amrex::Real wsmin = most_min_wind_speed; // TODO: change for different faces
        const Box& domain = m_geom[lev].Domain();
        moeng_flux flux_comp(wsmin, m_face.isLow(),
                             domain.smallEnd(2), domain.bigEnd(2));
        compute_SurfaceLayer_bcs(lev, mfs, Tau_lev,
                                 xheat_flux, yheat_flux, zheat_flux,
                                 xqv_flux, yqv_flux, zqv_flux,
                                 z_phys, flux_comp, mf_surface_fluxes);
    } else if (flux_type == FluxCalcType::ROTATE) {
        rotate_flux flux_comp;
        compute_SurfaceLayer_bcs(lev, mfs, Tau_lev,
                                 xheat_flux, yheat_flux, zheat_flux,
                                 xqv_flux, yqv_flux, zqv_flux,
                                 z_phys, flux_comp, mf_surface_fluxes);
    } else if (flux_type == FluxCalcType::RICO) {
        rico_flux flux_comp(rico_theta_z0, rico_qsat_z0);
        compute_SurfaceLayer_bcs(lev, mfs, Tau_lev,
                                 xheat_flux, yheat_flux, zheat_flux,
                                 xqv_flux, yqv_flux, zqv_flux,
                                 z_phys, flux_comp, mf_surface_fluxes);
    } else if (flux_type == FluxCalcType::BULK_COEFF) {
        bulk_coeff_flux flux_comp(m_Cd, m_Ch, m_Cq, m_bulk_use_fixed_tflux, m_bulk_fixed_tflux);
        compute_SurfaceLayer_bcs(lev, mfs, Tau_lev,
                                 xheat_flux, yheat_flux, zheat_flux,
                                 xqv_flux, yqv_flux, zqv_flux,
                                 z_phys, flux_comp, mf_surface_fluxes);
    } else if (flux_type == FluxCalcType::CUSTOM) {
        custom_flux flux_comp(specified_rho_surf);
        compute_SurfaceLayer_bcs(lev, mfs, Tau_lev,
                                 xheat_flux, yheat_flux, zheat_flux,
                                 xqv_flux, yqv_flux, zqv_flux,
                                 z_phys, flux_comp, mf_surface_fluxes);
    } else {
        amrex::Abort("Unknown surface layer flux calculation type");
    }
}

/**
 * Wrapper to impose Monin Obukhov similarity theory fluxes by populating ghost cells.
 *
 * @param[in] lev Current level
 * @param[in] mfs State MultiFabs used to compute the EB boundary fluxes
 * @param[in,out] Tau_EB EB diffusive stress MultiFabs populated with surface stresses
 * @param[in,out] xheat_flux x-face EB heat-flux MultiFab, currently unused
 * @param[in,out] yheat_flux y-face EB heat-flux MultiFab, currently unused
 * @param[in,out] Hfx3_EB EB heat-flux MultiFab populated with scalar surface flux
 * @param[in,out] xqv_flux x-face EB moisture-flux MultiFab, currently unused
 * @param[in,out] yqv_flux y-face EB moisture-flux MultiFab, currently unused
 * @param[in,out] zqv_flux z-face EB moisture-flux MultiFab, currently unused
 */
void
SurfaceLayer::impose_SurfaceLayer_bcs_EB (const int& lev,
                                       Vector<const MultiFab*> mfs,
                                       Vector<Vector<std::unique_ptr<MultiFab>>>& Tau_EB,
                                       MultiFab* xheat_flux,
                                       MultiFab* yheat_flux,
                                       MultiFab* Hfx3_EB,
                                       MultiFab* xqv_flux,
                                       MultiFab* yqv_flux,
                                       MultiFab* zqv_flux)
{
    if (flux_type == FluxCalcType::MOENG) {
        moeng_flux_eb flux_comp;
        compute_SurfaceLayer_bcs_EB(lev, mfs, Tau_EB,
                                 xheat_flux, yheat_flux, Hfx3_EB,
                                 xqv_flux, yqv_flux, zqv_flux,
                                 flux_comp);
    } else {
        amrex::Abort("Not implemented surface layer flux calculation type for EB");
    }
}

/**
 * Function to calculate MOST fluxes for populating ghost cells.
 *
 * @param[in] lev Current level
 * @param[in] mfs State MultiFabs used to compute the boundary fluxes
 * @param[in,out] Tau_lev Diffusive stress MultiFabs populated with surface stresses
 * @param[in,out] xheat_flux x-face heat-flux MultiFab, used when rotated fluxes are enabled
 * @param[in,out] yheat_flux y-face heat-flux MultiFab, used when rotated fluxes are enabled
 * @param[in,out] zheat_flux z-face heat-flux MultiFab populated with vertical surface heat flux
 * @param[in,out] xqv_flux x-face moisture-flux MultiFab, used when rotated fluxes and moisture are enabled
 * @param[in,out] yqv_flux y-face moisture-flux MultiFab, used when rotated fluxes and moisture are enabled
 * @param[in,out] zqv_flux z-face moisture-flux MultiFab populated when moisture is enabled
 * @param[in] z_phys Nodal physical height used to rotate terrain-following fluxes
 * @param[in] flux_comp_in Flux-calculation functor used to compute scalar and momentum fluxes
 */
template <typename FluxCalc>
void
SurfaceLayer::compute_SurfaceLayer_bcs (const int& lev,
                                        Vector<const MultiFab*> mfs,
                                        Vector<std::unique_ptr<MultiFab>>& Tau_lev,
                                        MultiFab* xheat_flux,
                                        MultiFab* yheat_flux,
                                        MultiFab* zheat_flux,
                                        MultiFab* xqv_flux,
                                        MultiFab* yqv_flux,
                                        MultiFab* zqv_flux,
                                        const MultiFab* z_phys,
                                        const FluxCalc& flux_comp_in,
                                        MultiFab* mf_surface_fluxes)
{
    bool rotate = m_rotate;

    const int dir = m_face.coordDir();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !mfs.empty() && mfs[0] != nullptr,
        "Surface-layer stress computation requires a conserved-state MultiFab.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        Tau_lev[TauType::tau13] != nullptr && Tau_lev[TauType::tau23] != nullptr,
        "tau13 and tau23 are required by surface-layer stress computation.");
    int sm_index = 0;
    if (m_face.isLow()) {
        sm_index = m_geom[lev].Domain().smallEnd(dir);
    } else {
        sm_index = m_geom[lev].Domain().bigEnd(dir);
    }

    // These requirements are invariant over the loop below. Check them once
    // before acquiring per-tile array views.
    if (dir == 0) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            Tau_lev[TauType::tau31] != nullptr,
            "tau31 is required when imposing an x-face surface layer.");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            Tau_lev[TauType::tau21] != nullptr,
            "tau21 is required when imposing an x-face surface layer.");
    } else if (dir == 1) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            Tau_lev[TauType::tau32] != nullptr,
            "tau32 is required when imposing a y-face surface layer.");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            Tau_lev[TauType::tau12] != nullptr,
            "tau12 is required when imposing a y-face surface layer.");
    }

    const int klo = sm_index;
    const auto& dxInv = m_geom[lev].InvCellSizeArray();
    const Box domain = m_geom[lev].Domain();
    const int xlo_node = domain.smallEnd(0);
    const int xhi_node = domain.bigEnd(0) + 1;
    const int ylo_node = domain.smallEnd(1);
    const int yhi_node = domain.bigEnd(1) + 1;
    const int zlo_node = domain.smallEnd(2);
    const int zhi_node = domain.bigEnd(2) + 1;
    const bool xlo_surface = m_surface_layer_faces[Orientation::xlo()];
    const bool xhi_surface = m_surface_layer_faces[Orientation::xhi()];
    const bool ylo_surface = m_surface_layer_faces[Orientation::ylo()];
    const bool yhi_surface = m_surface_layer_faces[Orientation::yhi()];
    const bool zlo_surface = m_surface_layer_faces[Orientation::zlo()];
    const bool zhi_surface = m_surface_layer_faces[Orientation::zhi()];

    // The face stresses read the LSM fluxes of the cells on both sides of a face, one cell
    // beyond the grid.  Beside another grid or a periodic image that cell holds the
    // neighbor's own fluxes, so both grids compute the face from the same values.  Outside
    // a non-periodic domain it holds no LSM value, and the column there was set by
    // compute_fluxes and compute_sfc_params_from_lsm_fluxes from the nearest column of the
    // grid, so it reads that column, as set_pblh does.  The face-normal direction of a
    // lateral face is not clamped: its outer cells lie outside the domain by construction.
    Box lsm_flux_columns = domain;
    for (int d = 0; d < 2; ++d) {
        if (m_geom[lev].isPeriodic(d) || d == dir) { lsm_flux_columns.grow(d, 1); }
    }
    const NearestColumn in_domain(lsm_flux_columns);

    // On a refined level a ghost column at a coarse/fine boundary also holds no current LSM
    // flux: the LSMs refill only the ghost cells that a grid of the level holds (SLM calls
    // just FillBoundary), so it keeps what the last regrid left there.  The columns a grid
    // touching the surface holds are marked in m_lsm_held_columns, so such a column reads
    // the grid's nearest column too (LsmFluxColumn).  Level 0 has no coarse/fine boundary,
    // and in_domain alone suffices.
    // The level's own wind sets the stress: only heat and moisture come from the land model
    const bool own_drag = m_fine_levels_own_drag && lev > 0;
    const bool has_lsm_flux_source = m_has_lsm_fluxes || (use_surface_model && surf_model_fluxes);
    const iMultiFab* held_columns =
        (has_lsm_flux_source && lev < m_lsm_held_columns.size() && !m_lsm_held_columns[lev].empty())
        ? &m_lsm_held_columns[lev] : nullptr;

    // Over a moving surface the stresses and fluxes take the wind relative to it. They read
    // the velocities only in the plane k = klo, so only that plane is made relative.
    const bool use_current = m_use_surface_current && dir == 2 && m_face.isLow();
    const MultiFab* current_x = use_current ? get_surface_current(lev, 0) : nullptr;
    const MultiFab* current_y = use_current ? get_surface_current(lev, 1) : nullptr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!use_current || (current_x && current_y),
        "The surface current has not been defined on this level.");

    for (MFIter mfi(*mfs[0]); mfi.isValid(); ++mfi)
    {
        // Skip boxes that do not own the selected face before acquiring any
        // arrays from collapsed or staggered layouts.  Interior boxes may
        // share the same collapsed coordinates but do not contain surface
        // data for this boundary.
        Box bx = mfi.tilebox();
        const Box valid_bx = mfi.validbox();
        if (m_face.isLow()) {
            if (valid_bx.smallEnd(dir) != klo ||
                bx.smallEnd(dir) != klo) {
                continue;
            }
            bx.setBig(dir, bx.smallEnd(dir));
        } else {
            if (valid_bx.bigEnd(dir) != klo ||
                bx.bigEnd(dir) != klo) {
                continue;
            }
            bx.setSmall(dir, bx.bigEnd(dir));
        }

        // Get field arrays
        const auto cons_arr = mfs[Vars::cons]->array(mfi);
        auto       velx_arr = mfs[Vars::xvel]->const_array(mfi);
        auto       vely_arr = mfs[Vars::yvel]->const_array(mfi);
        const auto velz_arr = mfs[Vars::zvel]->array(mfi);
        FArrayBox rel_xvel, rel_yvel;
        if (use_current) {
            // The plane k = klo less the current, ghost cells included: all the kernels read
            for (int vdir = 0; vdir < 2; ++vdir) {
                const MultiFab& vel = *mfs[(vdir == 0) ? Vars::xvel : Vars::yvel];
                FArrayBox&      rel = (vdir == 0) ? rel_xvel : rel_yvel;
                const Box plane = makeSlab(vel.fabbox(mfi.index()), 2, klo);
                rel.resize(plane, 1, The_Async_Arena());
                const auto v = vel.const_array(mfi);
                const auto c = ((vdir == 0) ? current_x : current_y)->const_array(mfi);
                const auto r = rel.array();
                ParallelFor(plane, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    r(i,j,k) = v(i,j,k) - c(i,j,k);
                });
            }
            velx_arr = rel_xvel.const_array();
            vely_arr = rel_yvel.const_array();
        }

        // Output stresses:
        //            T     Q      U     V
        // X-faces: hfx1   qfx1   t21   t31
        // Y-faces: hfx2   qfx2   t12   t32
        // Z-faces: hfx3   qfx3   t13   t23

        // Output stresses nodal locations:
        //            T     Q
        // X-faces: hfx1   qfx1(1,0,0)   t21(V)(1,1,0)   t31(W)(1,0,1)
        // Y-faces: hfx2   qfx2(0,1,0)   t12(U)(1,1,0)   t32(W)(0,1,1)
        // Z-faces: hfx3   qfx3(0,0,1)   t13(U)(1,0,1)   t23(V)(0,1,1)

        // Diffusive stress vars
        auto t13_arr =  Tau_lev[TauType::tau13]->array(mfi);
        auto t31_arr = Tau_lev[TauType::tau31]
                     ? Tau_lev[TauType::tau31]->array(mfi) : Array4<Real>{};

        auto t23_arr =  Tau_lev[TauType::tau23]->array(mfi);
        auto t32_arr = Tau_lev[TauType::tau32]
                     ? Tau_lev[TauType::tau32]->array(mfi) : Array4<Real>{};


        auto hfx3_arr = zheat_flux->array(mfi);
        auto qfx3_arr = (zqv_flux)  ? zqv_flux->array(mfi)   : Array4<Real>{};

        auto olen_arr   = olen[lev]->array(mfi);

        // Rotated stress vars
        auto t11_arr = (m_rotate) ? Tau_lev[TauType::tau11]->array(mfi) : Array4<Real>{};
        auto t22_arr = (m_rotate) ? Tau_lev[TauType::tau22]->array(mfi) : Array4<Real>{};
        auto t33_arr = (m_rotate) ? Tau_lev[TauType::tau33]->array(mfi) : Array4<Real>{};
        auto t12_arr = Tau_lev[TauType::tau12]
                     ? Tau_lev[TauType::tau12]->array(mfi) : Array4<Real>{};
        auto t21_arr = Tau_lev[TauType::tau21]
                     ? Tau_lev[TauType::tau21]->array(mfi) : Array4<Real>{};

        auto hfx1_arr = (m_rotate || dir == 0) ? xheat_flux->array(mfi) : Array4<Real>{};
        auto hfx2_arr = (m_rotate || dir == 1) ? yheat_flux->array(mfi) : Array4<Real>{};
        auto qfx1_arr = (xqv_flux && (m_rotate || dir == 0)) ? xqv_flux->array(mfi) : Array4<Real>{};
        auto qfx2_arr = (yqv_flux && (m_rotate || dir == 1)) ? yqv_flux->array(mfi) : Array4<Real>{};

        // Terrain
        const auto zphys_arr = (z_phys) ? z_phys->const_array(mfi) : Array4<const Real>{};

        // Get average arrays
        const auto *const u_mean      = m_ma.get_average(lev,0);
        const auto *const v_mean      = m_ma.get_average(lev,1);
        const auto *const w_mean      = m_ma.get_average(lev,2);
        const auto *const t_mean      = m_ma.get_average(lev,3);
        const auto *const q_mean      = m_ma.get_average(lev,4);
        const auto *const u_mag_mean  = m_ma.get_average(lev,6);
        const auto *const uw_mag_mean = m_ma.get_average(lev,7);
        const auto *const vw_mag_mean = m_ma.get_average(lev,8);
        const auto *const zref_ptr   = m_ma.get_zref(lev);

        const auto um_arr  = u_mean->array(mfi);
        const auto vm_arr  = v_mean->array(mfi);
        const auto wm_arr  = w_mean->array(mfi);
        const auto tm_arr  = t_mean->array(mfi);
        const auto qm_arr  = q_mean->array(mfi);
        const auto umm_arr = u_mag_mean->array(mfi);
        const auto vwmm_arr = (dir == 0) ? vw_mag_mean->array(mfi) : Array4<Real>{};
        const auto uwmm_arr = (dir == 1) ? uw_mag_mean->array(mfi) : Array4<Real>{};

        // umm depending on face direction (YZ, XZ, XY)
        const auto dir_umm_arr = ((dir == 0) ? vwmm_arr : ((dir == 1) ? uwmm_arr : umm_arr));

        const auto zref_arr = zref_ptr->array(mfi);
        const auto z0_arr   = z_0[lev].array(mfi);

        // The Moeng fluxes compare the instantaneous wind, theta and qv with their averages;
        // with a reference above the wall-adjacent cell they read them at the reference
        // point too, so that every input of the flux is taken at one height
        // (erf-model/ERF#5707). The other formulas are defined on the wall-adjacent cell.
        FluxCalc flux_comp = flux_comp_in;
        if constexpr (std::is_same_v<FluxCalc, moeng_flux>) {
            if (m_ma.get_reference_sample(lev, 0) != nullptr) {
                flux_comp.set_reference_sample(m_ma.get_reference_sample(lev, 0)->const_array(mfi),
                                               m_ma.get_reference_sample(lev, 1)->const_array(mfi),
                                               m_ma.get_reference_sample(lev, 2)->const_array(mfi),
                                               m_ma.get_reference_sample(lev, 3)->const_array(mfi),
                                               m_ma.get_reference_sample(lev, 4)->const_array(mfi));
            }
        }

        // Get derived arrays
        const auto u_star_arr = u_star[lev]->array(mfi);
        const auto t_star_arr = t_star[lev]->array(mfi);
        const auto q_star_arr = q_star[lev]->array(mfi);
        const auto t_surf_arr = t_surf[lev]->array(mfi);
        const auto q_surf_arr = q_surf[lev]->array(mfi);
        auto surface_source_arr = surface_diagnostic_source[lev]->array(mfi);

        // Get LSM fluxes
        auto lmask_arr      = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                      Array4<int> {};
        auto soil_t_flux_arr = Array4<Real> {};
        for (int n(0); n<m_lsm_flux_lev[lev].size(); ++n) {
            if (m_lsm_flux_lev[lev][n] && toLower(m_lsm_flux_name[n]) == "soil_t_flux") {
                soil_t_flux_arr = m_lsm_flux_lev[lev][n]->array(mfi);
            }
        }

        // Provider, weight-averaged LSM+Urban or registered LSM fluxes.  A column uses the
        // LSM fluxes only where SurfaceFluxView::valid holds for all four, the same test
        // compute_fluxes and compute_sfc_params_from_lsm_fluxes make, so the applied fluxes
        // come from the same source as that column's u*/t*/q*.
        // LSM tau fields are cell-centered kinematic stresses [m2 s-2].
        // Tau_lev tau13/tau23 are face-centered conservative stresses [N m-2].
        const SurfaceFluxView lsm_flux = get_lsm_flux_view(lev, mfi);
        const auto t_flux_arr = lsm_flux.t_flux;
        const auto q_flux_arr = lsm_flux.q_flux;
        const auto surface_tau13_arr = lsm_flux.tau13;
        const auto surface_tau23_arr = lsm_flux.tau23;
        const bool has_lsm_t_flux = static_cast<bool>(t_flux_arr);
        const LsmFluxColumn flux_col{in_domain, NearestColumn(valid_bx),
                                     held_columns ? held_columns->const_array(mfi)
                                                  : Array4<const int>{}};
        {
            Box flux_columns = amrex::grow(valid_bx, IntVect(AMREX_D_DECL(1, 1, 0)));
            flux_columns &= lsm_flux_columns;
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                covers_columns(t_flux_arr, flux_columns) &&
                covers_columns(q_flux_arr, flux_columns) &&
                covers_columns(surface_tau13_arr, flux_columns) &&
                covers_columns(surface_tau23_arr, flux_columns),
                "SurfaceLayer: the LSM fluxes must carry one filled lateral ghost cell "
                "for the surface stresses");
        }
        const bool is_custom = (flux_type == FluxCalcType::CUSTOM);
        const bool is_rico   = (flux_type == FluxCalcType::RICO);


        // Rho*Theta flux
        //============================================================================
        const bool is_low_face = m_face.isLow();

        amrex::Array4<amrex::Real> surface_flux_arr;
        if (mf_surface_fluxes != nullptr) {
            surface_flux_arr = mf_surface_fluxes->array(mfi);
        }

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            // Valid theta flux from LSM and over land. The LSM writes the
            // lsm_undefined sentinel for cells it did not process (sea-ice /
            // open water); fall back to MOST there instead of applying garbage.
            Real Tflux;
            int is_land = (lmask_arr) ? lmask_arr(i,j,0) : 1;
            const bool lsm_flux_is_valid = lsm_flux.valid(i,j);
            const bool has_land_and_flux = (is_land == 1 && lsm_flux_is_valid);
            if (has_land_and_flux) {
                // LSM flux MultiFabs store kinematic fluxes for MOST parameter
                // updates. The applied hfx array stores the conservative RHS flux.
                Tflux = cons_arr(i,j,k,Rho_comp) * t_flux_arr(i,j,0);
                if(surface_flux_arr) {
                    surface_flux_arr(i,j,0,0) = Tflux;
                }
            } else if (is_land == 2) { // no temperature flux within buildings
                Tflux = zero;
                if(surface_flux_arr) {
                    surface_flux_arr(i,j,0,0) = Tflux;
                }
            } else {
                Tflux = flux_comp.compute_t_flux(i, j, k, dir,
                                                 cons_arr, velx_arr, vely_arr, velz_arr,
                                                 dir_umm_arr, tm_arr, u_star_arr,
                                                 t_star_arr, t_surf_arr);
                // NOTE: do NOT write the MOST-fallback flux back into lsm_t_flux_arr.
                // Doing so flips a sentinel (water/unprocessed) cell to "valid LSM"
                // on the next step, so a MOST-derived value is re-read as an LSM flux
                // Only Noah-MP should populate the LSM cache.
                if (surface_flux_arr) {
                    surface_flux_arr(i,j,0,0) = Tflux;
                }
            }

            if (soil_t_flux_arr && is_land == 1) {
                soil_t_flux_arr(i,j,k) = Tflux / cons_arr(i,j,k,Rho_comp);
            }

            surface_source_arr(i,j,k) = surface_diagnostics::to_plot_value(
                surface_diagnostics::classify_scalar_source(
                    is_custom, is_rico, is_land, has_lsm_t_flux, lsm_flux_is_valid));

            // Do scalar flux rotations?
            if (rotate) {
                rotate_scalar_flux(i, j, k, dir, Tflux, dxInv, zphys_arr,
                                   hfx1_arr, hfx2_arr, hfx3_arr);
            } else {
                // swap sign for upward faces
                if (!is_low_face && dir != 2) {
                    Tflux = -Tflux;
                }

                // write out to corresponding face
                if (dir == 0) {
                    if (!is_low_face) {
                        hfx1_arr(i+1,j,k) = Tflux;
                    } else {
                        hfx1_arr(i,j,k) = Tflux;
                    }
                } else if (dir == 1) {
                    if (!is_low_face) {
                        hfx2_arr(i,j+1,k) = Tflux;
                    } else {
                        hfx2_arr(i,j,k) = Tflux;
                    }
                } else {
                    if (!is_low_face) {
                        hfx3_arr(i,j,k+1) = Tflux;
                    } else {
                        hfx3_arr(i,j,k) = Tflux;
                    }
                }
            }
        });

        // Rho*Qv flux
        //============================================================================
        if (use_moisture) {
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                // Valid qv flux from LSM and over land (sentinel -> fall back to MOST)
                Real Qflux;
                int is_land = (lmask_arr) ? lmask_arr(i,j,0) : 1;
                const bool lsm_flux_is_valid = lsm_flux.valid(i,j);
                const bool has_land_and_flux = (is_land == 1 && lsm_flux_is_valid);
                if (has_land_and_flux) {
                    // LSM flux MultiFabs store kinematic fluxes for MOST parameter
                    // updates. The applied qfx array stores the conservative RHS flux.
                    Qflux = cons_arr(i,j,k,Rho_comp) * q_flux_arr(i,j,0);
                    if(surface_flux_arr) {
                        surface_flux_arr(i,j,0,1) = Qflux;
                    }
                } else if (is_land == 2) { // no moisture flux within buildings
                    Qflux = zero;
                    if(surface_flux_arr) {
                        surface_flux_arr(i,j,0,1) = Qflux;
                    }
                } else {
                    Qflux = flux_comp.compute_q_flux(i, j, k, dir,
                                                     cons_arr, velx_arr, vely_arr, velz_arr,
                                                     dir_umm_arr, qm_arr, u_star_arr,
                                                     q_star_arr, q_surf_arr);
                    // NOTE: no writeback into lsm_q_flux_arr -- see the matching
                    // t_flux note above.
                    if (surface_flux_arr) {
                        surface_flux_arr(i,j,0,1) = Qflux;
                    }
                }

                // Do scalar flux rotations?
                if (rotate) {
                    rotate_scalar_flux(i, j, k, dir, Qflux, dxInv, zphys_arr,
                                       qfx1_arr, qfx2_arr, qfx3_arr);
                } else {
                    // swap sign for upward faces
                    if (!is_low_face && dir != 2) {
                        Qflux = -Qflux;
                    }

                    // write out to corresponding face
                    if (dir == 0) {
                        if (!is_low_face) {
                            qfx1_arr(i+1,j,k) = Qflux;
                        } else {
                            qfx1_arr(i,j,k) = Qflux;
                        }
                    } else if (dir == 1) {
                        if (!is_low_face) {
                            qfx2_arr(i,j+1,k) = Qflux;
                        } else {
                            qfx2_arr(i,j,k) = Qflux;
                        }
                    } else {
                        if (!is_low_face) {
                            qfx3_arr(i,j,k+1) = Qflux;
                        } else {
                            qfx3_arr(i,j,k) = Qflux;
                        }
                    }
                }
            });
        } // custom

        if (!rotate) {
            // Rho*u flux
            //============================================================================
            const IntVect stressx_nodal = (dir == 2) ? IntVect(1,0,1) : IntVect(1,1,0);
            Box bxx = convert(bx, stressx_nodal);
            const int stressx_face_index = is_low_face
                                         ? m_geom[lev].Domain().smallEnd(dir)
                                         : m_geom[lev].Domain().bigEnd(dir) + 1;
            bxx.setRange(dir, stressx_face_index);
            ParallelFor(bxx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                // Valid tau13 from LSM and over land. A side that is land but
                // whose LSM flux is the sentinel (sea-ice / open water) is treated
                // as non-LSM so that side uses the MOST stress instead.
                Real stressx;
                int is_land_hi = (lmask_arr) ? lmask_arr(i  ,j,0) : 1;
                int is_land_lo = (lmask_arr) ? lmask_arr(i-1,j,0) : 1;
                const int ihi = flux_col.i(i  ,j), jhi = flux_col.j(i  ,j);
                const int ilo = flux_col.i(i-1,j), jlo = flux_col.j(i-1,j);
                const bool has_land_and_flux_hi = (!own_drag && is_land_hi == 1 && lsm_flux.valid(ihi,jhi));
                const bool has_land_and_flux_lo = (!own_drag && is_land_lo == 1 && lsm_flux.valid(ilo,jlo));
                if (has_land_and_flux_hi || has_land_and_flux_lo) {
                    const Real rho_hi = cons_arr(i  ,j,k,Rho_comp);
                    const Real rho_lo = cons_arr(i-1,j,k,Rho_comp);
                    const Real most_stress = (!has_land_and_flux_hi || !has_land_and_flux_lo) ?
                        flux_comp.compute_u_flux(i, j, k, dir,
                                                 cons_arr, velx_arr, vely_arr, velz_arr,
                                                 dir_umm_arr, um_arr, vm_arr, wm_arr, u_star_arr) : zero;
                    const auto result = surface_layer_stress::combine_lsm_and_most_stress(
                        rho_lo, rho_hi, surface_tau13_arr(ilo,jlo,0), surface_tau13_arr(ihi,jhi,0),
                        has_land_and_flux_lo, has_land_and_flux_hi, most_stress);
                    stressx = result.face_stress;
                    // NOTE: do NOT write the MOST-fallback stress back into the
                    // cell-centered lsm_tau13_arr. This face-indexed ParallelFor
                    // touches cells (i) and (i-1), so each cell is written by two
                    // adjacent face threads in the same launch -> nondeterministic
                    // write-write race on GPU (ERF #3446). It also spuriously flips
                    // a sentinel (water/unprocessed) cell to "valid LSM" for the
                    // next step. The face stress is fully determined here; the LSM
                    // cache is (re)filled only by Noah-MP. Matches baseline 3ab899d3.
                } else if (is_land_hi == 2 || is_land_lo == 2) { // no stress within buildings
                    stressx = zero;
                } else {
                    stressx = flux_comp.compute_u_flux(i, j, k, dir,
                                                       cons_arr, velx_arr, vely_arr, velz_arr,
                                                       dir_umm_arr, um_arr, vm_arr, wm_arr, u_star_arr);
                }

                // write out to corresponding face
                if (dir == 0) {
                    t21_arr(i,j,k) = stressx;
                    if (t12_arr &&
                        (!ylo_surface || j != ylo_node) &&
                        (!yhi_surface || j != yhi_node)) {
                        t12_arr(i,j,k) = stressx;
                    }
                } else if (dir == 1) {
                    t12_arr(i,j,k) = stressx;
                    if (t21_arr &&
                        (!xlo_surface || i != xlo_node) &&
                        (!xhi_surface || i != xhi_node)) {
                        t21_arr(i,j,k) = stressx;
                    }
                } else {
                    t13_arr(i,j,k) = stressx;
                    if (t31_arr &&
                        (!xlo_surface || i != xlo_node) &&
                        (!xhi_surface || i != xhi_node)) {
                        t31_arr(i,j,k) = stressx;
                    }
                }
            });

            // Rho*v flux
            //============================================================================
            const IntVect stressy_nodal = (dir == 0) ? IntVect(1,0,1) : IntVect(0,1,1);
            Box bxy = convert(bx, stressy_nodal);
            const int stressy_face_index = is_low_face
                                         ? m_geom[lev].Domain().smallEnd(dir)
                                         : m_geom[lev].Domain().bigEnd(dir) + 1;
            bxy.setRange(dir, stressy_face_index);
            ParallelFor(bxy, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                // Valid tau23 from LSM and over land (sentinel side -> MOST stress)
                Real stressy;
                int is_land_hi = (lmask_arr) ? lmask_arr(i,j  ,0) : 1;
                int is_land_lo = (lmask_arr) ? lmask_arr(i,j-1,0) : 1;
                const int ihi = flux_col.i(i,j  ), jhi = flux_col.j(i,j  );
                const int ilo = flux_col.i(i,j-1), jlo = flux_col.j(i,j-1);
                const bool has_land_and_flux_hi = (!own_drag && is_land_hi == 1 && lsm_flux.valid(ihi,jhi));
                const bool has_land_and_flux_lo = (!own_drag && is_land_lo == 1 && lsm_flux.valid(ilo,jlo));
                if (has_land_and_flux_hi || has_land_and_flux_lo) {
                    const Real rho_hi = cons_arr(i,j  ,k,Rho_comp);
                    const Real rho_lo = cons_arr(i,j-1,k,Rho_comp);
                    const Real most_stress = (!has_land_and_flux_hi || !has_land_and_flux_lo) ?
                        flux_comp.compute_v_flux(i, j, k, dir,
                                                 cons_arr, velx_arr, vely_arr, velz_arr,
                                                 dir_umm_arr, um_arr, vm_arr, wm_arr, u_star_arr) : zero;
                    const auto result = surface_layer_stress::combine_lsm_and_most_stress(
                        rho_lo, rho_hi, surface_tau23_arr(ilo,jlo,0), surface_tau23_arr(ihi,jhi,0),
                        has_land_and_flux_lo, has_land_and_flux_hi, most_stress);
                    stressy = result.face_stress;
                    // NOTE: no writeback into cell-centered lsm_tau23_arr -- see the
                    // matching tau13 note above (ERF #3446 write-write race + stale
                    // sentinel-becomes-valid). Face stress is complete here.
                } else if (is_land_hi == 2 || is_land_lo == 2) { // no stress within buildings
                    stressy = zero;
                } else {
                    stressy = flux_comp.compute_v_flux(i, j, k, dir,
                                                       cons_arr, velx_arr, vely_arr, velz_arr,
                                                       dir_umm_arr, um_arr, vm_arr, wm_arr, u_star_arr);
                }

                // write out to corresponding face
                if (dir == 0) {
                    t31_arr(i,j,k) = stressy;
                    if (t13_arr &&
                        (!zlo_surface || k != zlo_node) &&
                        (!zhi_surface || k != zhi_node)) {
                        t13_arr(i,j,k) = stressy;
                    }
                } else if (dir == 1) {
                    t32_arr(i,j,k) = stressy;
                    if (t23_arr &&
                        (!zlo_surface || k != zlo_node) &&
                        (!zhi_surface || k != zhi_node)) {
                        t23_arr(i,j,k) = stressy;
                    }
                } else {
                    t23_arr(i,j,k) = stressy;
                    if (t32_arr &&
                        (!ylo_surface || j != ylo_node) &&
                        (!yhi_surface || j != yhi_node)) {
                        t32_arr(i,j,k) = stressy;
                    }
                }
            });
        } else {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dir == 2 && m_face.isLow(), "Stress rotation only supported for zlo face");
            // All fluxes with rotation
            //============================================================================
            Box bxxy = convert(bx, IntVect(1,1,0));
            ParallelFor(bxxy, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                Real stresst = flux_comp.compute_u_flux(i, j, k, dir,
                                                        cons_arr, velx_arr, vely_arr, velz_arr,
                                                        dir_umm_arr, um_arr, vm_arr, wm_arr, u_star_arr);
                rotate_stress_tensor(i, j, k, dir, stresst, dxInv, zphys_arr,
                                     velx_arr, vely_arr, velz_arr,
                                     t11_arr, t22_arr, t33_arr,
                                     t12_arr, t21_arr,
                                     t13_arr, t31_arr,
                                     t23_arr, t32_arr);
                });
        }

        // For models that do not do iterations to yield u*/T*/q*,
        // fill these values from the fluxes that were computed.

        // NOTE: For LSM, this has been handled in "compute_sfc_params_from_lsm_fluxes"
        // NOTE: Fluxes here are for conserved quantities, we divide by rho
        if (flux_type == FluxCalcType::BULK_COEFF) {
            constexpr Real eps  = std::numeric_limits<Real>::epsilon();
            bool l_use_moisture = use_moisture;
            // With an imposed heat flux (most.surf_temp_flux) the flux stays on in calm
            // air, where u* -> 0: t*, q* and the Obukhov length then use u* floored at
            // 0.001 m/s, the floor of the MOST imposed-flux path (ERF_MOSTStress.H
            // USTARMIN), so they stay finite (t* = -F / 0.001 rather than -F / 2e-16).
            // The Ch form's flux vanishes with the wind and keeps the plain u*.
            const Real ustar_min = m_bulk_use_fixed_tflux ? Real(0.001) : eps;
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int /*k*/)
            {
                Real rho = cons_arr(i,j,klo,Rho_comp);
                Real Thd = cons_arr(i,j,klo,RhoTheta_comp) / rho;
                Real qv  = (l_use_moisture) ? cons_arr(i,j,klo,RhoQ1_comp) / rho : zero;
                Real Thv = Thd * (one + epsv*qv);

                Real tau = std::sqrt( t13_arr(i,j,klo)/rho * t13_arr(i,j,klo)/rho
                                    + t23_arr(i,j,klo)/rho * t23_arr(i,j,klo)/rho );
                u_star_arr(i,j,0) = amrex::max(std::sqrt(tau),eps);
                const Real ustar_d = amrex::max(u_star_arr(i,j,0), ustar_min);

                if (hfx3_arr(i,j,klo)>=zero) {
                    t_star_arr(i,j,0) = amrex::min(-hfx3_arr(i,j,klo) / (rho * ustar_d),-eps);
                } else {
                    t_star_arr(i,j,0) = amrex::max(-hfx3_arr(i,j,klo) / (rho * ustar_d),eps);
                }
                if (!l_use_moisture) {
                    q_star_arr(i,j,0) = zero;
                } else if (qfx3_arr(i,j,klo)>=zero) {
                    q_star_arr(i,j,0) = amrex::min(-qfx3_arr(i,j,klo) / (rho * ustar_d),-eps);
                } else {
                    q_star_arr(i,j,0) = amrex::max(-qfx3_arr(i,j,klo) / ( rho * ustar_d),eps);
                }
                Real tstv = t_star_arr(i,j,0)*(one + epsv*qv) + epsv*Thd*q_star_arr(i,j,0);
                tstv = (tstv >= zero) ? amrex::max(tstv, eps) : amrex::min(tstv, -eps);
                olen_arr(i,j,0) = ( ustar_d * ustar_d * Thv ) /
                                  ( KAPPA * CONST_GRAV * tstv );
                z0_arr(i,j,0)  = Compute_roughness(zref_arr(i,j,0),   olen_arr(i,j,0),
                                                    umm_arr(i,j,0), u_star_arr(i,j,0));
            });
        }

    } // mfiter

    fill_planar_boundary(lev, *surface_diagnostic_source[lev]);
}

/**
 * Function to calculate MOST fluxes for EB.
 *
 * @param[in] lev Current level
 * @param[in] mfs State MultiFabs used to compute the EB boundary fluxes
 * @param[in,out] Tau_EB EB diffusive stress MultiFabs populated with surface stresses
 * @param[in,out] xheat_flux x-face EB heat-flux MultiFab, currently unused
 * @param[in,out] yheat_flux y-face EB heat-flux MultiFab, currently unused
 * @param[in,out] Hfx3_EB EB heat-flux MultiFab populated with scalar surface flux
 * @param[in,out] xqv_flux x-face EB moisture-flux MultiFab, currently unused
 * @param[in,out] yqv_flux y-face EB moisture-flux MultiFab, currently unused
 * @param[in,out] zqv_flux z-face EB moisture-flux MultiFab, currently unused
 * @param[in] flux_comp EB flux-calculation functor used to compute scalar and momentum fluxes
 */
template <typename FluxCalc>
void
SurfaceLayer::compute_SurfaceLayer_bcs_EB (const int& lev,
                                        Vector<const MultiFab*> mfs,
                                        Vector<Vector<std::unique_ptr<MultiFab>>>& Tau_EB,
                                        [[maybe_unused]] MultiFab* xheat_flux,
                                        [[maybe_unused]] MultiFab* yheat_flux,
                                        MultiFab* Hfx3_EB,
                                        [[maybe_unused]] MultiFab* xqv_flux,
                                        [[maybe_unused]] MultiFab* yqv_flux,
                                        [[maybe_unused]] MultiFab* zqv_flux,
                                        const FluxCalc& flux_comp)
{
    const int dir = m_face.coordDir();
    // Get EB flags for all centerings
    const auto& cc_factory = m_eb_vec[lev]->get_const_factory();
    const auto& cc_flags = cc_factory->getMultiEBCellFlagFab();
    const auto& cc_vfrac = cc_factory->getVolFrac();

    const auto& u_factory = m_eb_vec[lev]->get_u_const_factory();
    const auto& u_flags = u_factory->getMultiEBCellFlagFab();
    const auto& u_vfrac = u_factory->getVolFrac();

    const auto& v_factory = m_eb_vec[lev]->get_v_const_factory();
    const auto& v_flags = v_factory->getMultiEBCellFlagFab();
    const auto& v_vfrac = v_factory->getVolFrac();

    const auto& w_factory = m_eb_vec[lev]->get_w_const_factory();
    const auto& w_flags = w_factory->getMultiEBCellFlagFab();
    const auto& w_vfrac = w_factory->getVolFrac();

    // EB does not currently have a cell-centered scalar-source classification.
    // Keep the provenance mask missing rather than inventing face-aware
    // semantics for the staggered stress path.
    surface_diagnostic_source[lev]->setVal(
        surface_diagnostics::to_plot_value(surface_diagnostics::SurfaceDiagnosticSource::Missing));

    for (MFIter mfi(*mfs[0]); mfi.isValid(); ++mfi)
    {
        // Get flags for this box (all centerings)
        const auto& cc_flag = cc_flags[mfi];
        const auto& u_flag = u_flags[mfi];
        const auto& v_flag = v_flags[mfi];
        const auto& w_flag = w_flags[mfi];

        // Skip boxes that have no cut cells at any centering
        if (cc_flag.getType() != FabType::singlevalued &&
            u_flag.getType() != FabType::singlevalued &&
            v_flag.getType() != FabType::singlevalued &&
            w_flag.getType() != FabType::singlevalued
        ) continue;

        // Get EB flag and volfrac arrays
        auto const cc_flag_arr = cc_flag.const_array();
        auto const u_flag_arr = u_flag.const_array();
        auto const v_flag_arr = v_flag.const_array();
        auto const w_flag_arr = w_flag.const_array();

        auto const cc_vfrac_arr = cc_vfrac.const_array(mfi);
        auto const u_vfrac_arr = u_vfrac.const_array(mfi);
        auto const v_vfrac_arr = v_vfrac.const_array(mfi);
        auto const w_vfrac_arr = w_vfrac.const_array(mfi);

        // Get boundary normals only if cut cells exist
        auto const bnorm_arr = (cc_flag.getType() == FabType::singlevalued) ?
            cc_factory->getBndryNormal().const_array(mfi) : Array4<const Real>{};
        auto const u_bnorm_arr = (u_flag.getType() == FabType::singlevalued) ?
            u_factory->getBndryNormal().const_array(mfi) : Array4<const Real>{};
        auto const v_bnorm_arr = (v_flag.getType() == FabType::singlevalued) ?
            v_factory->getBndryNormal().const_array(mfi) : Array4<const Real>{};
        auto const w_bnorm_arr = (w_flag.getType() == FabType::singlevalued) ?
            w_factory->getBndryNormal().const_array(mfi) : Array4<const Real>{};

        // Get field arrays
        const auto cons_arr  = mfs[Vars::cons]->array(mfi);
        const auto velx_arr  = mfs[Vars::xvel]->array(mfi);
        const auto vely_arr  = mfs[Vars::yvel]->array(mfi);
        const auto velz_arr  = mfs[Vars::zvel]->array(mfi);

        // Diffusive stress vars - t13 and t23 components for all grid types
        auto u_t13_arr = Tau_EB[EBTauType::tau_eb13][EBGridType::xface]->array(mfi);
        auto v_t13_arr = Tau_EB[EBTauType::tau_eb13][EBGridType::yface]->array(mfi);
        auto w_t13_arr = Tau_EB[EBTauType::tau_eb13][EBGridType::zface]->array(mfi);

        auto u_t23_arr = Tau_EB[EBTauType::tau_eb23][EBGridType::xface]->array(mfi);
        auto v_t23_arr = Tau_EB[EBTauType::tau_eb23][EBGridType::yface]->array(mfi);
        auto w_t23_arr = Tau_EB[EBTauType::tau_eb23][EBGridType::zface]->array(mfi);

        auto hfx3_arr = Hfx3_EB->array(mfi);

        // Get average arrays
        const auto *const u_mean     = m_ma.get_average(lev,0);
        const auto *const v_mean     = m_ma.get_average(lev,1);
        // const auto *const w_mean     = m_ma.get_average(lev,2);

        const auto *const t_mean     = m_ma.get_average(lev,3);
        // const auto *const q_mean     = m_ma.get_average(lev,4);
        const auto *const u_mag_mean = m_ma.get_average(lev,6);
        const auto *const uw_mag_mean = m_ma.get_average(lev,7);
        const auto *const vw_mag_mean = m_ma.get_average(lev,8);

        const auto um_arr  = u_mean->array(mfi);
        const auto vm_arr  = v_mean->array(mfi);
        // const auto wm_arr  = w_mean->array(mfi);
        const auto tm_arr  = t_mean->array(mfi);
        // const auto qm_arr  = q_mean->array(mfi);
        const auto umm_arr = u_mag_mean->array(mfi);
        const auto vwmm_arr = (dir == 0) ? vw_mag_mean->array(mfi) : Array4<Real>{};
        const auto uwmm_arr = (dir == 1) ? uw_mag_mean->array(mfi) : Array4<Real>{};

        // umm depending on face direction (YZ, XZ, XY)
        const auto dir_umm_arr = ((dir == 0) ? vwmm_arr : ((dir == 1) ? uwmm_arr : umm_arr));

        // Get derived arrays
        const auto u_star_arr = u_star[lev]->array(mfi);
        const auto t_star_arr = t_star[lev]->array(mfi);
        const auto t_surf_arr = t_surf[lev]->array(mfi);

        // Rho*Theta flux
        //============================================================================
        Box bx = mfi.tilebox();
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (cc_flag_arr(i,j,k).isSingleValued()) {
                Real Tflux = flux_comp.compute_t_flux(i, j, k,
                                                    cons_arr, velx_arr, vely_arr, velz_arr,
                                                    dir_umm_arr, tm_arr, u_star_arr,
                                                    t_star_arr, t_surf_arr,
                                                    u_vfrac_arr, v_vfrac_arr, w_vfrac_arr,
                                                    bnorm_arr);
                hfx3_arr(i,j,k) = Tflux;
            }
        });

        // Rho*u flux
        //============================================================================
        Box bxx = surroundingNodes(bx,0);
        Box bxy = surroundingNodes(bx,1);
        Box bxz = surroundingNodes(bx,2);
        ParallelFor(bxx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (u_flag_arr(i,j,k).isSingleValued()) {
                Real stressx = flux_comp.compute_u_flux(i, j, k,
                                                        cons_arr, velx_arr, vely_arr, velz_arr,
                                                        dir_umm_arr, um_arr, u_star_arr,
                                                        u_vfrac_arr, v_vfrac_arr, w_vfrac_arr,
                                                        cc_vfrac_arr, cc_flag_arr,
                                                        u_bnorm_arr, 0);
                u_t13_arr(i,j,k) = stressx;
            }
        });
        ParallelFor(bxy, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (v_flag_arr(i,j,k).isSingleValued()) {
                Real stressx = flux_comp.compute_u_flux(i, j, k,
                                                        cons_arr, velx_arr, vely_arr, velz_arr,
                                                        dir_umm_arr, um_arr, u_star_arr,
                                                        u_vfrac_arr, v_vfrac_arr, w_vfrac_arr,
                                                        cc_vfrac_arr, cc_flag_arr,
                                                        v_bnorm_arr, 1);
                v_t13_arr(i,j,k) = stressx;
            }
        });
        ParallelFor(bxz, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (w_flag_arr(i,j,k).isSingleValued()) {
                Real stressx = flux_comp.compute_u_flux(i, j, k,
                                                        cons_arr, velx_arr, vely_arr, velz_arr,
                                                        dir_umm_arr, um_arr, u_star_arr,
                                                        u_vfrac_arr, v_vfrac_arr, w_vfrac_arr,
                                                        cc_vfrac_arr, cc_flag_arr,
                                                        w_bnorm_arr, 2);
                w_t13_arr(i,j,k) = stressx;
            }
        });

        // Rho*v flux
        //============================================================================
        ParallelFor(bxx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (u_flag_arr(i,j,k).isSingleValued()) {
                Real stressy = flux_comp.compute_v_flux(i, j, k,
                                                        cons_arr, velx_arr, vely_arr, velz_arr,
                                                        dir_umm_arr, vm_arr, u_star_arr,
                                                        u_vfrac_arr, v_vfrac_arr, w_vfrac_arr,
                                                        cc_vfrac_arr, cc_flag_arr, u_bnorm_arr, 0);
                u_t23_arr(i,j,k) = stressy;
            }
        });
        ParallelFor(bxy, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (v_flag_arr(i,j,k).isSingleValued()) {
                Real stressy = flux_comp.compute_v_flux(i, j, k,
                                                        cons_arr, velx_arr, vely_arr, velz_arr,
                                                        dir_umm_arr, vm_arr, u_star_arr,
                                                        u_vfrac_arr, v_vfrac_arr, w_vfrac_arr,
                                                        cc_vfrac_arr, cc_flag_arr, v_bnorm_arr, 1);
                v_t23_arr(i,j,k) = stressy;
            }
        });
        ParallelFor(bxz, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (w_flag_arr(i,j,k).isSingleValued()) {
                Real stressy = flux_comp.compute_v_flux(i, j, k,
                                                        cons_arr, velx_arr, vely_arr, velz_arr,
                                                        dir_umm_arr, vm_arr, u_star_arr,
                                                        u_vfrac_arr, v_vfrac_arr, w_vfrac_arr,
                                                        cc_vfrac_arr, cc_flag_arr, w_bnorm_arr, 2);
                w_t23_arr(i,j,k) = stressy;
            }
        });
    } // mfiter

}

/**
 * The four LSM fluxes on one grid, from the surface model when it supplies fluxes and
 * from the registered LSM fluxes otherwise.
 *
 * @param[in] lev Current level
 * @param[in] mfi Iterator over a MultiFab with the cons BoxArray and DistributionMapping
 */
SurfaceFluxView
SurfaceLayer::get_lsm_flux_view (const int& lev,
                                 const MFIter& mfi) const
{
    if (use_surface_model && surf_model_fluxes) {
        return m_surf_model->get_surface_flux_view(lev, mfi);
    }
    SurfaceFluxView flux;
    for (int n(0); n<m_lsm_flux_lev[lev].size(); ++n) {
        if (!m_lsm_flux_lev[lev][n]) { continue; }
        if (toLower(m_lsm_flux_name[n]) == "t_flux") { flux.t_flux = m_lsm_flux_lev[lev][n]->const_array(mfi); }
        if (toLower(m_lsm_flux_name[n]) == "q_flux") { flux.q_flux = m_lsm_flux_lev[lev][n]->const_array(mfi); }
        if (toLower(m_lsm_flux_name[n]) == "tau13")  { flux.tau13  = m_lsm_flux_lev[lev][n]->const_array(mfi); }
        if (toLower(m_lsm_flux_name[n]) == "tau23")  { flux.tau23  = m_lsm_flux_lev[lev][n]->const_array(mfi); }
    }
    return flux;
}

/**
 * Set u*, t*, and q* from the fluxes interpolated from most.sfc_file.
 *
 * The file's H and LE [W/m2] are dynamic fluxes, but its TAU [m2/s2] is kinematic.
 * All three are stored kinematic, as most.ustar/tstar/qstar are without most.rhosurf,
 * and custom_flux multiplies each by the local density: H/Cp_d and LE/L_v are divided
 * here by the first-cell density that custom_flux multiplies back, so they are applied
 * unchanged, and the applied stress is rho*TAU.
 *
 * @param[in] lev       Current level
 * @param[in] cons_in   Conserved state supplying the first-cell density
 * @param[in] tflux_in  Sensible heat flux H [W/m2]
 * @param[in] qflux_in  Latent heat flux LE [W/m2]
 * @param[in] sfc_tau   Kinematic surface stress TAU [m2/s2]
 */
void
SurfaceLayer::set_sfc_params_from_file_fluxes (const int& lev,
                                               const MultiFab& cons_in,
                                               const Real& tflux_in,
                                               const Real& qflux_in,
                                               const Real& sfc_tau)
{
    u_star[lev]->setVal(std::sqrt(sfc_tau));

    const int klo = m_geom[lev].Domain().smallEnd(2);
    const Real rho_tflux = tflux_in / Cp_d;
    const Real rho_qflux = qflux_in / L_v;

    for (MFIter mfi(*t_star[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();

        // Only the copy of a z-split planar field on the z-low face reads the 3-D
        // state; fill_planar_boundary at the end of update_fluxes fills the others.
        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }
        gtbx &= cons_in.fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        const auto cons_arr   = cons_in.const_array(mfi);
        const auto t_star_arr = t_star[lev]->array(mfi);
        const auto q_star_arr = q_star[lev]->array(mfi);

        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const Real rho = cons_arr(i,j,klo,Rho_comp);
            t_star_arr(i,j,k) = rho_tflux / rho;
            q_star_arr(i,j,k) = rho_qflux / rho;
        });
    }
}

/**
 * Compute surface-layer parameters from land-surface-model fluxes.
 *
 * @param[in] lev Current level
 * @param[in] cons_in Conserved state used to derive density, theta, and moisture at the surface
 */
void
SurfaceLayer::compute_sfc_params_from_lsm_fluxes (const int& lev,
                                                  MultiFab& cons_in)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        static_cast<int>(m_face) == Orientation::zlo(),
        "LSM surface-layer parameters are supported only on the z-low face.");

    Real eps = std::numeric_limits<amrex::Real>::epsilon();
    bool has_moisture = use_moisture;
    const bool own_drag = m_fine_levels_own_drag && lev > 0;
    const similarity_funs sfuns = m_sfuns;
    const int klo = m_geom[lev].Domain().smallEnd(2);
    const auto *const umm_ptr  = m_ma.get_average(lev,6); // horizontal velocity magnitude
    const auto *const zref_ptr = m_ma.get_zref(lev);     // reference height
    for (MFIter mfi(cons_in); mfi.isValid(); ++mfi) {

        Box vbx = mfi.validbox();
        if (vbx.smallEnd(2) != klo) { continue; }
        vbx.makeSlab(2,0);

        // The ghost columns are set too, so that they hold the same kind of value as the
        // valid columns: compute_fluxes writes MOST values over the grown box, and
        // fill_planar_boundary below refills only the interior and periodic ghosts, so a
        // coarse/fine or domain-edge ghost would otherwise keep a MOST value next to
        // LSM values.  The LSM fluxes do not carry lateral ghost cells, so a ghost column
        // takes the fluxes of the nearest valid column, as in get_lsm_tsurf, with its own
        // atmospheric state.
        const NearestColumn col(vbx);
        const int idx = mfi.index();
        Box gbx = amrex::grow(vbx, IntVect(AMREX_D_DECL(u_star[lev]->nGrow(0),
                                                        u_star[lev]->nGrow(1), 0)));
        Box cons_slab = cons_in.fabbox(idx);
        cons_slab.setRange(2, 0);
        gbx &= u_star[lev]->fabbox(idx);
        gbx &= z_0[lev].fabbox(idx);
        gbx &= umm_ptr->fabbox(idx);
        gbx &= zref_ptr->fabbox(idx);
        gbx &= cons_slab;
        if (m_lmask_lev[lev][0]) { gbx &= m_lmask_lev[lev][0]->fabbox(idx); }

        // Get CC state
        const Array4<const Real> cons_arr = cons_in.const_array(mfi);

        // Get SL params
        const auto u_star_arr = u_star[lev]->array(mfi);
        const auto t_star_arr = t_star[lev]->array(mfi);
        const auto q_star_arr = q_star[lev]->array(mfi);
        const auto olen_arr   = olen[lev]->array(mfi);

        const auto umm_arr  = umm_ptr->array(mfi);
        const auto zref_arr = zref_ptr->array(mfi);
        const auto z0_arr   = z_0[lev].array(mfi);

        // compute_fluxes does not iterate the columns set here, so w* is set here too
        const auto w_star_arr = (m_include_wstar) ? w_star[lev]->array(mfi) : Array4<Real> {};
        const auto pblh_arr   = (m_include_wstar) ? pblh[lev]->const_array(mfi) : Array4<const Real> {};

        // Get LSM fluxes
        auto lmask_arr      = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                      Array4<int> {};
        // compute_sfc_params_from_lsm_fluxes consumes signed kinematic stress
        // components; their vector magnitude determines u_star^2.
        const SurfaceFluxView lsm_flux = get_lsm_flux_view(lev, mfi);
        const auto lsm_t_flux_arr = lsm_flux.t_flux;
        const auto lsm_q_flux_arr = lsm_flux.q_flux;
        const auto lsm_tau13_arr  = lsm_flux.tau13;
        const auto lsm_tau23_arr  = lsm_flux.tau23;

        ParallelFor(gbx, [=] AMREX_GPU_DEVICE(int i, int j, int /*k*/) noexcept
        {
            int is_land = (lmask_arr) ? lmask_arr(i,j,0) : 1;
            const int li = col.i(i);
            const int lj = col.j(j);
            // Only ordinary land (mask 1) uses LSM fluxes. Immersed buildings and
            // terrain (mask 2) retain their existing surface-layer parameters.
            // Skip cells where the LSM does not have a valid value (finite and below
            // lsm_undefined) for every one of the four fluxes; these keep the MOST values.
            if (is_land == 1 && lsm_flux.valid(li,lj)) {
                const Real t_flux = lsm_t_flux_arr(li,lj,0);
                const Real q_flux = lsm_q_flux_arr(li,lj,0);
                Real rho = cons_arr(i,j,klo,Rho_comp);
                Real Thd = cons_arr(i,j,klo,RhoTheta_comp) / rho;
                Real qv  = (has_moisture) ? cons_arr(i,j,klo,RhoQ1_comp) / rho : zero;
                Real Thv = Thd * (one + epsv*qv);
                Real tau = std::sqrt( lsm_tau13_arr(li,lj,0)*lsm_tau13_arr(li,lj,0)
                                    + lsm_tau23_arr(li,lj,0)*lsm_tau23_arr(li,lj,0) );
                u_star_arr(i,j,0) = amrex::max(std::sqrt(tau),eps);
                if (own_drag) {
                    // u* of the log law with this level's wind and roughness, for the given fluxes
                    u_star_arr(i,j,0) = ustar_from_fluxes(sfuns, zref_arr(i,j,0), z0_arr(i,j,0), umm_arr(i,j,0),
                                                          Thv, t_flux*(one + epsv*qv) + epsv*Thd*q_flux);
                }
                if (t_flux>=zero) {
                    t_star_arr(i,j,0) = amrex::min(-t_flux / u_star_arr(i,j,0),-eps);
                } else {
                    t_star_arr(i,j,0) = amrex::max(-t_flux / u_star_arr(i,j,0),eps);
                }
                if (q_flux>=zero) {
                    q_star_arr(i,j,0) = amrex::min(-q_flux / u_star_arr(i,j,0),-eps);
                } else {
                    q_star_arr(i,j,0) = amrex::max(-q_flux / u_star_arr(i,j,0),eps);
                }
                Real tstv = t_star_arr(i,j,0)*(one + epsv*qv) + epsv*Thd*q_star_arr(i,j,0);
                tstv = (tstv >= zero) ? amrex::max(tstv, eps) : amrex::min(tstv, -eps);
                olen_arr(i,j,0) = ( u_star_arr(i,j,0) * u_star_arr(i,j,0) * Thv ) /
                                  ( KAPPA * CONST_GRAV * tstv );
                if (!own_drag) {
                    z0_arr(i,j,0)   = Compute_roughness(zref_arr(i,j,0),   olen_arr(i,j,0),
                                                        umm_arr(i,j,0), u_star_arr(i,j,0));
                }
                if (w_star_arr) {
                    w_star_arr(i,j,0) = calc_wstar(u_star_arr(i,j,0), t_star_arr(i,j,0),
                                                   q_star_arr(i,j,0), pblh_arr(i,j,0),
                                                   Thd, Thv, qv);
                }
            }
        });
    } // mfi
}

/**
 * Fill surface temperature from SST/TSK lower-boundary data.
 *
 * The SST and TSK slices hold absolute temperature [K].  They are interpolated in time
 * and then converted to the potential temperature t_surf holds at the surface pressure
 * of the current state, the pressure the consumers of t_surf (q_sat, the radiation)
 * convert it back with.  A land cell without TSK takes the prescribed land temperature,
 * which is a potential temperature already.
 *
 * @param[in] lev       Current level
 * @param[in] elapsed_time_since_start_low Time since the start of the lower-boundary data
 * @param[in] cons_in   Conserved state (surface pressure from the lowest cell)
 * @param[in] z_phys_nd Nodal heights, or nullptr on a flat mesh
 */
void
SurfaceLayer::fill_tsurf_with_sst_and_tsk (const int& lev,
                                           const double& elapsed_time_since_start_low,
                                           const MultiFab& cons_in,
                                           const std::unique_ptr<MultiFab>& z_phys_nd,
                                           erf_surface_temperature::ConversionFailure* fail)
{
    int n_times_in_sst = static_cast<int>(m_sst_lev[lev].size());

    double dT = m_low_time_interval;

    int n_time_lo, n_time_hi;
    Real alpha;

    if (n_times_in_sst > 1) {
        n_time_lo = static_cast<int>( elapsed_time_since_start_low /  dT);
        alpha = static_cast<Real>((elapsed_time_since_start_low - n_time_lo * dT) / dT);

        AMREX_ALWAYS_ASSERT( alpha >= zero && alpha <= one);

        n_time_hi = n_time_lo + 1;

        // Do not over run the last sst file
        if (elapsed_time_since_start_low >= m_final_low_time - m_start_low_time) {
            n_time_lo = static_cast<int>(m_sst_lev[lev].size())-1;
            n_time_hi = n_time_lo;
            alpha     = zero;
        }

        AMREX_ALWAYS_ASSERT( (n_time_lo >= 0) && (n_time_hi < m_sst_lev[lev].size()));
    } else {
        n_time_lo = 0;
        n_time_hi = 0;
        alpha     = one;
    }
    AMREX_ALWAYS_ASSERT( alpha >= zero && alpha <= one);

    Real oma   = one - alpha;

    // Define a default land surface temperature if we don't read in tsk.  It is the
    // prescribed potential temperature (most.pot_surf_temp), so it is not converted.
    Real lst = default_land_surf_temp;

    bool use_tsk = (!m_tsk_lev[lev].empty() && m_tsk_lev[lev][0]);
    bool ignore_sst = m_ignore_sst;

    const int klo = m_geom[lev].Domain().smallEnd(2);
    const Real dz = m_geom[lev].CellSize(2);
    const bool moist = use_moisture;
    // As in fill_tsurf_with_coupled_sst: a moist run whose state lacks the vapor
    // component aborts below rather than reading past the components.
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;
    const Real rdOcp = m_rdOcp;
    const NearestColumn column = surface_columns(m_geom[lev], t_surf[lev]->nGrowVect());

    // Populate t_surf
    for (MFIter mfi(*t_surf[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();

        // Only the surface copy of a z-split planar field may read the lowest cell of
        // the state; fill_planar_boundary below copies its values to the other copies.
        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }

        // The halo takes the surface pressure of the column surface_columns picks,
        // which does not depend on the box.  Its SST and TSK are its own: they are filled
        // on the grown box, as the valid cells are.
        const Box source_box = cons_in.boxArray()[mfi.index()];
        const int i_lo = source_box.smallEnd(0); const int i_hi = source_box.bigEnd(0);
        const int j_lo = source_box.smallEnd(1); const int j_hi = source_box.bigEnd(1);
        gtbx &= t_surf[lev]->fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        auto t_surf_arr = t_surf[lev]->array(mfi);

        const auto sst_lo_arr = m_sst_lev[lev][n_time_lo]->const_array(mfi);
        const auto sst_hi_arr = m_sst_lev[lev][n_time_hi]->const_array(mfi);

        // TSK carries the SST from the low file over water (update_sst_tsk), so it is
        // interpolated in time between the same two slices as the SST.
        const auto tsk_lo_arr = (use_tsk) ? m_tsk_lev[lev][n_time_lo]->const_array(mfi) :
                                            Array4<const Real> {};
        const auto tsk_hi_arr = (use_tsk && m_tsk_lev[lev][n_time_hi]) ?
                                m_tsk_lev[lev][n_time_hi]->const_array(mfi) : tsk_lo_arr;

        auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                  Array4<int> {};
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};

        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const bool is_land = (lmask_arr) ? (lmask_arr(i,j,k) != 0) : true;
            const auto source = erf_surface_temperature::surface_temperature_source(
                is_land, use_tsk, ignore_sst);

            // The absolute surface temperature now.  TSK is written as
            // lo + alpha * (hi - lo) so that a cell whose TSK is the same in both
            // slices, as it is over land, keeps exactly that value.
            Real t_abs;
            if (source == erf_surface_temperature::SurfaceTemperatureSource::tsk) {
                t_abs = tsk_lo_arr(i,j,k) + alpha * (tsk_hi_arr(i,j,k) - tsk_lo_arr(i,j,k));
            } else if (source == erf_surface_temperature::SurfaceTemperatureSource::sst) {
                t_abs = oma * sst_lo_arr(i,j,k) + alpha * sst_hi_arr(i,j,k);
            } else {
                t_surf_arr(i,j,k) = lst;
                return;
            }

            const int li = column.i(i);
            const int lj = column.j(j);
            // A halo cell reads the state of a column some box owns, so only its own SST or
            // TSK can fail where the valid cells do not: report it, but do not abort for it.
            const bool authoritative = (i >= i_lo) && (i <= i_hi) && (j >= j_lo) && (j <= j_hi);

            // The state is checked before it is divided by, so that a bad state reaches
            // the diagnostic rather than a floating-point trap.
            const Real rho = cons_arr(li,lj,klo,Rho_comp);
            const Real rho_theta = cons_arr(li,lj,klo,RhoTheta_comp);
            const Real rho_qv = (moist && have_rho_qv)
                ? cons_arr(li,lj,klo,RhoQ1_comp) : Real(0.0);
            const Real delta_z = z_arr
                ? Compute_Z_AtCellCenter(li,lj,klo,z_arr) -
                  Compute_Z_AtWFace(li,lj,klo,z_arr)
                : myhalf*dz;
            const auto pressure = erf_surface_temperature::diagnose_surface_pressure(
                rho, rho_theta, rho_qv, moist, have_rho_qv, delta_z);
            if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                erf_surface_temperature::record_conversion_failure(
                    fail, authoritative,
                    erf_surface_temperature::conversion_error(pressure.error),
                    li, lj, klo, rho, rho_theta, rho_qv, t_abs,
                    pressure.pressure, delta_z);
                return;
            }
            Real theta = t_surf_arr(i,j,k);
            if (erf_surface_temperature::temperature_to_theta(
                    t_abs, pressure.pressure, rdOcp, theta)) {
                t_surf_arr(i,j,k) = theta;
            } else {
                erf_surface_temperature::record_conversion_failure(fail, authoritative, erf_surface_temperature::ConversionError::bad_temperature_to_theta,
                    li, lj, klo, rho, rho_theta, rho_qv, t_abs,
                    pressure.pressure, delta_z);
            }
        });
    }
    fill_planar_boundary(lev, *t_surf[lev]);
}

void
SurfaceLayer::fill_tsurf_with_sfc_sst (const int& lev,
                                       const double& elapsed_time,
                                       const MultiFab& cons_in,
                                       const std::unique_ptr<MultiFab>& z_phys_nd,
                                       erf_surface_temperature::ConversionFailure* fail)
{
    update_sfc_time_index(elapsed_time);
    const Real sfc_sst = interpolate_sfc_column(elapsed_time, 1);
    const int klo = m_geom[lev].Domain().smallEnd(2);
    const Real dz = m_geom[lev].CellSize(2);
    const bool moist = use_moisture;
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;
    const Real rdOcp = m_rdOcp;
    const NearestColumn column = surface_columns(m_geom[lev], t_surf[lev]->nGrowVect());

    for (MFIter mfi(*t_surf[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();

        // A z-split planar field has one copy for every stacked 3-D box. Only
        // the copy whose source box touches the physical z-low face owns the
        // text-SST conversion and may read the 3-D state or terrain.
        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }

        gtbx &= t_surf[lev]->fabbox(mfi.index());
        gtbx &= cons_in.fabbox(mfi.index());
        if (z_phys_nd) {
            gtbx &= amrex::convert(z_phys_nd->fabbox(mfi.index()), IntVect::TheCellVector());
        }
        if (m_lmask_lev[lev][0]) {
            gtbx &= m_lmask_lev[lev][0]->fabbox(mfi.index());
        }
        if (gtbx.isEmpty()) { continue; }

        auto t_surf_arr = t_surf[lev]->array(mfi);
        auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                  Array4<int> {};
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};

        // Only a cell of this box decides whether a conversion failure aborts; a halo
        // cell, which reads the state of a column another box owns, is only reported.
        // Nothing is lost where that column is valid on this level: its own box reads the
        // same column and aborts.  A halo cell whose column lies in a coarse/fine ghost
        // region has no such box, and on a failure keeps whatever an earlier producer
        // wrote there (as in fill_tsurf_with_sst_and_tsk).
        const Box vbx = mfi.validbox();
        const int i_lo = vbx.smallEnd(0); const int i_hi = vbx.bigEnd(0);
        const int j_lo = vbx.smallEnd(1); const int j_hi = vbx.bigEnd(1);

        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const bool authoritative = (i >= i_lo) && (i <= i_hi) && (j >= j_lo) && (j <= j_hi);
            const int li = column.i(i);
            const int lj = column.j(j);
            int is_land = (lmask_arr) ? lmask_arr(li,lj,0) : 0;
            if (!is_land) {
                const Real rho = cons_arr(li,lj,klo,Rho_comp);
                const Real rho_theta = cons_arr(li,lj,klo,RhoTheta_comp);
                const Real rho_qv = (moist && have_rho_qv)
                    ? cons_arr(li,lj,klo,RhoQ1_comp) : Real(0.0);
                const Real delta_z = z_arr
                    ? Compute_Z_AtCellCenter(li,lj,klo,z_arr) -
                      Compute_Z_AtWFace(li,lj,klo,z_arr)
                    : myhalf*dz;
                const auto pressure = erf_surface_temperature::diagnose_and_record_surface_pressure(
                    fail, authoritative, li, lj, klo, rho, rho_theta, rho_qv,
                    moist, have_rho_qv, delta_z, sfc_sst);
                if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                    return;
                }
                Real theta = t_surf_arr(i,j,k);
                if (erf_surface_temperature::temperature_to_theta(
                        sfc_sst, pressure.pressure, rdOcp, theta)) {
                    t_surf_arr(i,j,k) = theta;
                } else {
                    erf_surface_temperature::record_conversion_failure(fail, authoritative, erf_surface_temperature::ConversionError::bad_temperature_to_theta,
                        li, lj, klo, rho, rho_theta, rho_qv, sfc_sst,
                        pressure.pressure, delta_z);
                }
            }
        });
    }

    fill_planar_boundary(lev, *t_surf[lev]);
}

/**
 * Fill sea-surface moisture with saturation specific humidity.
 *
 * @param[in] lev Current level
 * @param[in] cons_in Conserved state used to derive pressure at the surface
 * @param[in] z_phys_nd Nodal physical height used to compute terrain-relative surface height
 */
void
SurfaceLayer::fill_qsurf_with_qsat (const int& lev,
                                    const MultiFab& cons_in,
                                    const std::unique_ptr<MultiFab>& z_phys_nd)
{
    amrex::Gpu::DeviceScalar<erf_surface_temperature::ConversionFailure> failure(
        erf_surface_temperature::ConversionFailure{});
    fill_qsurf_with_qsat(lev, cons_in, z_phys_nd, failure.dataPtr());
    erf_surface_temperature::abort_on_conversion_failure(
        "SurfaceLayer fill_qsurf_with_qsat", lev, failure.dataValue());
}

void
SurfaceLayer::fill_qsurf_with_qsat (const int& lev,
                                    const MultiFab& cons_in,
                                    const std::unique_ptr<MultiFab>& z_phys_nd,
                                    erf_surface_temperature::ConversionFailure* fail)
{
    // Temperature producers run before this routine on the same AMReX stream. Snapshot
    // their failure state once so qsat cannot consume invalid t_surf values, while qsat's
    // own failures do not suppress diagnostics from its remaining cells.
    ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept
    {
        fail->skip_qsat =
            (fail->code != static_cast<int>(erf_surface_temperature::ConversionError::none));
    });

    const int dir = m_face.coordDir();
    int sm_index;
    if (m_face.isLow()) {
        sm_index = m_geom[lev].Domain().smallEnd(dir);
    } else {
        sm_index = m_geom[lev].Domain().bigEnd(dir);
    }

    // Populate q_surf with qsat over water. The selected face is the only
    // authoritative slab; state/terrain ghosts are useful when valid, but a
    // bad halo must not turn into a collective conversion failure.
    const Real dz = m_geom[lev].CellSize(2);
    const int ng_z = amrex::min(cons_in.nGrowVect()[2],
                                amrex::min(t_surf[lev]->nGrowVect()[2],
                                           q_surf[lev]->nGrowVect()[2]));
    const bool moist = use_moisture;
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;
    const Real rdOcp = m_rdOcp;
    // Use the 2-D surface mask as the iterator so ranks participate only when
    // their grids coincide with the selected face.
    for (MFIter mfi(*m_lmask_lev[lev][0]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();
        Box tbx = mfi.validbox();
        const Box tilebx = mfi.tilebox();

        // Since lmask is used in the MFIter, its Z dimension is 0. These are
        // temporary geometry boxes, so use the physical domain's Z range for
        // indexing the 3-D surface/state arrays.
        tbx.setSmall(2, m_geom[lev].Domain().smallEnd(2));
        tbx.setBig(2, m_geom[lev].Domain().bigEnd(2));
        gtbx.setSmall(2, m_geom[lev].Domain().smallEnd(2));
        gtbx.setBig(2, m_geom[lev].Domain().bigEnd(2));

        if (dir == 2) {
            gtbx.makeSlab(2, sm_index);
        } else {
            gtbx.grow(2, ng_z);
            gtbx.setSmall(dir, sm_index);
            gtbx.setBig(dir, sm_index);
        }

        if (dir == 2) {
            if (m_terrain_type != TerrainType::EB &&
                !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
                continue;
            }
        } else {
            if (tbx[m_face] != sm_index || tilebx[m_face] != sm_index) {
                continue;
            }
        }

        // The mask iterator can have more ghosts than the surface fields.
        // Limit every array accessed by the kernel to its corresponding FAB.
        gtbx &= t_surf[lev]->fabbox(mfi.index());
        gtbx &= q_surf[lev]->fabbox(mfi.index());
        gtbx &= cons_in.fabbox(mfi.index());
        if (z_phys_nd) {
            // z_phys_nd is nodal; the cell box whose corner nodes all lie in its FAB
            // is the nodal box converted to cells (one fewer cell on the high side).
            gtbx &= amrex::convert(z_phys_nd->fabbox(mfi.index()), IntVect::TheCellVector());
        }
        if (gtbx.isEmpty()) { continue; }

        auto t_surf_arr = t_surf[lev]->array(mfi);
        auto q_surf_arr = q_surf[lev]->array(mfi);
        auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                  Array4<int> {};
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};
        const Box source_box = cons_in.boxArray()[mfi.index()];
        const int src_i_lo = source_box.smallEnd(0);
        const int src_i_hi = source_box.bigEnd(0);
        const int src_j_lo = source_box.smallEnd(1);
        const int src_j_hi = source_box.bigEnd(1);
        const int src_k_lo = source_box.smallEnd(2);
        const int src_k_hi = source_box.bigEnd(2);
        const bool z_face = (dir == 2);
        const bool low_face = m_face.isLow();

        const SatMethod sat_method = SolverChoice::saturation_method;
        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            if (fail->skip_qsat) { return; }
            int is_land = (lmask_arr) ? lmask_arr(i,j,0) : 1;
            if (!is_land) {
                const bool authoritative = i >= src_i_lo && i <= src_i_hi &&
                                           j >= src_j_lo && j <= src_j_hi &&
                                           k >= src_k_lo && k <= src_k_hi;
                const Real rho = cons_arr(i,j,k,Rho_comp);
                const Real rho_theta = cons_arr(i,j,k,RhoTheta_comp);
                const Real rho_qv = (moist && have_rho_qv)
                    ? cons_arr(i,j,k,RhoQ1_comp) : Real(0.0);
                Real delta_z = Real(0.0);
                if (z_face) {
                    if (z_arr) {
                        const Real z_cc = Compute_Z_AtCellCenter(i,j,k,z_arr);
                        const Real z_face_local = low_face
                            ? Compute_Z_AtWFace(i,j,k,z_arr)
                            : Compute_Z_AtWFace(i,j,k+1,z_arr);
                        delta_z = z_cc - z_face_local;
                    } else {
                        delta_z = low_face ? myhalf*dz : -myhalf*dz;
                    }
                }
                const Real t_surface = t_surf_arr(i,j,k);
                const auto pressure = erf_surface_temperature::diagnose_and_record_surface_pressure(
                    fail, authoritative, i, j, k, rho, rho_theta, rho_qv,
                    moist, have_rho_qv, delta_z, t_surface);
                if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                    return;
                }
                Real t_absolute = t_surface;
                if (erf_surface_temperature::theta_to_temperature(
                        t_surface, pressure.pressure, rdOcp, t_absolute)) {
                    erf_qsatw(t_absolute, pressure.pressure * Real(0.01), q_surf_arr(i,j,k), sat_method);
                } else {
                    erf_surface_temperature::record_conversion_failure(fail, authoritative, erf_surface_temperature::ConversionError::bad_theta_to_temperature,
                        i, j, k, rho, rho_theta, rho_qv, t_surface,
                        pressure.pressure, delta_z);
                }
            }
        });
    }
    fill_planar_boundary(lev, *q_surf[lev]);
}

/**
 * Fill surface temperature from land-surface-model data.
 *
 * By default the LSM field is copied into t_surf unchanged.  With
 * most.use_lsm_skin_temperature, t_surf is a potential temperature: an LSM skin
 * temperature that is an absolute temperature (m_lsm_tsurf_is_theta false) is
 * converted at the surface pressure, as
 * fill_tsurf_with_skin_temperature does.  When the LSM also supplies the surface
 * fluxes, t_surf follows the skin only where all four fluxes are valid: those are
 * the cells whose fluxes and u*, t*, q*, L come from the LSM, so the MOST fluxes of
 * the remaining cells keep the surface temperature they had.
 *
 * @param[in] lev       Current level
 * @param[in] cons_in   Conserved state (surface pressure from the lowest cell)
 * @param[in] z_phys_nd Nodal heights, or nullptr on a flat mesh
 */
void
SurfaceLayer::get_lsm_tsurf (const int& lev,
                             const MultiFab& cons_in,
                             const std::unique_ptr<MultiFab>& z_phys_nd,
                             erf_surface_temperature::ConversionFailure* fail)
{
    const int klo = m_geom[lev].Domain().smallEnd(2);

    if (!m_use_lsm_skin_temperature) {
        // Default: the LSM field is copied into t_surf as it is.
        for (MFIter mfi(*t_surf[lev]); mfi.isValid(); ++mfi)
        {
            Box gtbx = mfi.growntilebox();

            if (gtbx.smallEnd(2) != klo) { continue; }

            // NOTE: LSM does not carry lateral ghost cells.
            //       This copies the valid box into the ghost cells.
            //       Fillboundary is called after this to pick up the
            //       interior ghost and periodic directions.
            const NearestColumn col(mfi.validbox());

            auto t_surf_arr = t_surf[lev]->array(mfi);
            auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                      Array4<int> {};
            const auto& lsm_tsurf = *m_lsm_data_lev[lev][m_lsm_tsurf_indx];
            // get the top-most index of the LSM to use as the surface temperature
            const auto& lsm_box = lsm_tsurf.box(mfi.index());
            const int lsm_khi = lsm_box.bigEnd(2);
            const auto lsm_arr = lsm_tsurf.const_array(mfi);

            ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                int is_land = (lmask_arr) ? lmask_arr(i,j,k) : 1;
                if (is_land) {
                    const Real lsm_value = lsm_arr(col.i(i),col.j(j),lsm_khi);
                    if (amrex::Math::isfinite(lsm_value) && lsm_value > Real(0.0) &&
                        lsm_value < lsm_undefined) {
                        t_surf_arr(i,j,k) = lsm_value;
                    }
                }
            });
        }
        return;
    }

    const Real dz = m_geom[lev].CellSize(2);
    const bool moist = use_moisture;
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;
    const Real rdOcp = m_rdOcp;
    const bool convert = !m_lsm_tsurf_is_theta;
    const bool gate_on_fluxes = m_has_lsm_fluxes;

    for (MFIter mfi(*t_surf[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();

        // Only the copy whose source box touches the z-low face may read the
        // state there; fill_planar_boundary in update_fluxes fills the others.
        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }
        gtbx &= t_surf[lev]->fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        // NOTE: LSM does not carry lateral ghost cells.
        //       This copies the valid box into the ghost cells.
        //       Fillboundary is called after this to pick up the
        //       interior ghost and periodic directions.
        const NearestColumn col(mfi.validbox());

        auto t_surf_arr = t_surf[lev]->array(mfi);
        auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                  Array4<int> {};
        const auto& lsm_tsurf = *m_lsm_data_lev[lev][m_lsm_tsurf_indx];
        // get the top-most index of the LSM to use as the surface temperature
        // this is -1 for SLM, but could be different for other models?
        const auto& lsm_box = lsm_tsurf.box(mfi.index());
        const int lsm_khi = lsm_box.bigEnd(2);
        const auto lsm_arr = lsm_tsurf.const_array(mfi);
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};

        // The same four fluxes, and the same validity test, as
        // compute_sfc_params_from_lsm_fluxes
        const SurfaceFluxView lsm_flux = (gate_on_fluxes) ? get_lsm_flux_view(lev, mfi)
                                                          : SurfaceFluxView{};

        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const int li = col.i(i);
            const int lj = col.j(j);
            int is_land = (lmask_arr) ? lmask_arr(i,j,k) : 1;
            if (!is_land) { return; }

            const Real lsm_value = lsm_arr(li,lj,lsm_khi);
            if (!amrex::Math::isfinite(lsm_value) || lsm_value <= Real(0.0) ||
                lsm_value >= lsm_undefined) {
                return;
            }

            if (gate_on_fluxes && !lsm_flux.valid(li,lj)) {
                return;
            }

            if (!convert) {
                t_surf_arr(i,j,k) = lsm_value;
                return;
            }

            const Real rho = cons_arr(li,lj,klo,Rho_comp);
            const Real rho_theta = cons_arr(li,lj,klo,RhoTheta_comp);
            const Real rho_qv = (moist && have_rho_qv)
                ? cons_arr(li,lj,klo,RhoQ1_comp) : Real(0.0);
            const Real delta_z = z_arr
                ? Compute_Z_AtCellCenter(li,lj,klo,z_arr) -
                  Compute_Z_AtWFace(li,lj,klo,z_arr)
                : myhalf*dz;
            const auto pressure = erf_surface_temperature::diagnose_and_record_surface_pressure(
                fail, true, li, lj, klo, rho, rho_theta, rho_qv,
                moist, have_rho_qv, delta_z, lsm_value);
            if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                return;
            }
            Real theta = t_surf_arr(i,j,k);
            if (erf_surface_temperature::temperature_to_theta(
                    lsm_value, pressure.pressure, rdOcp, theta)) {
                t_surf_arr(i,j,k) = theta;
            } else {
                erf_surface_temperature::record_conversion_failure(fail, true, erf_surface_temperature::ConversionError::bad_temperature_to_theta,
                    li, lj, klo, rho, rho_theta, rho_qv, lsm_value,
                    pressure.pressure, delta_z);
            }
        });
    }
}

/**
 * Overwrite surface temperature with coupled ocean SST where covered.
 *
 * @param[in] lev Current level
 */
void
SurfaceLayer::fill_tsurf_with_coupled_sst (const int& lev,
                                           const MultiFab& cons_in,
                                           const std::unique_ptr<MultiFab>& z_phys_nd,
                                           erf_surface_temperature::ConversionFailure* fail)
{
    // No coupler has handed us anything yet. Whatever fill_tsurf_with_sst_and_tsk
    // wrote stands, which is the correct answer for one-way and uncoupled runs.
    if (m_coupled_sst_lev.empty() || !m_coupled_sst_lev[lev]) { return; }

    // The loop below iterates t_surf and indexes the coupled arrays with the
    // same MFIter, so the layouts must agree. They do for planar terrain, where
    // t_surf is grids[lev] flattened with setRange(2,0) -- the same construction
    // GetOceanToAtmosSurfaceLayout reports. Under EB terrain t_surf keeps the
    // full 3D BoxArray and they would not, so fail loudly rather than read the
    // wrong fab.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        m_coupled_sst_lev[lev]->boxArray()       == t_surf[lev]->boxArray() &&
        m_coupled_sst_lev[lev]->DistributionMap() == t_surf[lev]->DistributionMap(),
        "Coupled SST layout does not match the surface-layer layout.");

    const int klo = m_geom[lev].Domain().smallEnd(2);
    const Real dz = m_geom[lev].CellSize(2);
    const bool moist = use_moisture;
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;
    const Real rdOcp = m_rdOcp;
    const NearestColumn column = surface_columns(m_geom[lev], t_surf[lev]->nGrowVect());

    // Absent coverage information we must assume nothing is covered: silently
    // treating the whole field as valid is how an uncovered cell ends up holding
    // the remap's zero fill.  Every cell then keeps what the earlier producers wrote.
    if (m_coupled_sst_valid_lev[lev] == nullptr) { return; }

    // The coupled lane does not carry lateral ghost cells.  Give the SST and its coverage
    // the halo of t_surf, filled from the valid cells that own it (interior and periodic
    // images), so that the halo, like the valid region, reads the column that
    // surface_columns picks and not one that depends on the box.  Ghost cells
    // outside a non-periodic domain edge are left unfilled: that column is clamped into
    // the domain and never reads them.
    const IntVect ng_halo = t_surf[lev]->nGrowVect();
    MultiFab sst_halo(t_surf[lev]->boxArray(), t_surf[lev]->DistributionMap(), 1, ng_halo);
    iMultiFab valid_halo(t_surf[lev]->boxArray(), t_surf[lev]->DistributionMap(), 1, ng_halo);
    sst_halo.setVal(zero);
    valid_halo.setVal(0);
    sst_halo.ParallelCopy(*m_coupled_sst_lev[lev], 0, 0, 1, IntVect(0), ng_halo,
                          m_geom[lev].periodicity());
    valid_halo.ParallelCopy(*m_coupled_sst_valid_lev[lev], 0, 0, 1, IntVect(0), ng_halo,
                            m_geom[lev].periodicity());

    for (MFIter mfi(*t_surf[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();

        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }

        const int donor_k = t_surf[lev]->boxArray()[mfi.index()].smallEnd(2);
        gtbx &= t_surf[lev]->fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        auto t_surf_arr = t_surf[lev]->array(mfi);
        auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                  Array4<int> {};
        const auto coupled_sst_arr = sst_halo.const_array(mfi);
        const auto valid_arr       = valid_halo.const_array(mfi);
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};

        // Only a cell of this box decides whether a conversion failure aborts; a halo
        // cell, which reads the state of a column another box owns, is only reported.
        // Nothing is lost where that column is valid on this level: its own box reads the
        // same column and aborts.  A halo cell whose column lies in a coarse/fine ghost
        // region has no such box, and on a failure keeps whatever an earlier producer
        // wrote there (as in fill_tsurf_with_sst_and_tsk).
        const Box vbx = mfi.validbox();
        const int i_lo = vbx.smallEnd(0); const int i_hi = vbx.bigEnd(0);
        const int j_lo = vbx.smallEnd(1); const int j_hi = vbx.bigEnd(1);

        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const bool authoritative = (i >= i_lo) && (i <= i_hi) && (j >= j_lo) && (j <= j_hi);
            const int li = column.i(i);
            const int lj = column.j(j);
            int is_land = (lmask_arr) ? lmask_arr(li,lj,0) : 1;
            if (is_land) { return; }

            if (valid_arr(li,lj,donor_k) == 0) { return; }

            const Real rho = cons_arr(li,lj,klo,Rho_comp);
            const Real rho_theta = cons_arr(li,lj,klo,RhoTheta_comp);
            const Real rho_qv = (moist && have_rho_qv)
                ? cons_arr(li,lj,klo,RhoQ1_comp) : Real(0.0);
            const Real delta_z = z_arr
                ? Compute_Z_AtCellCenter(li,lj,klo,z_arr) -
                  Compute_Z_AtWFace(li,lj,klo,z_arr)
                : myhalf*dz;
            const Real t_abs = coupled_sst_arr(li,lj,donor_k);
            const auto pressure = erf_surface_temperature::diagnose_and_record_surface_pressure(
                fail, authoritative, li, lj, klo, rho, rho_theta, rho_qv,
                moist, have_rho_qv, delta_z, t_abs);
            if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                return;
            }
            Real theta = t_surf_arr(i,j,k);
            if (erf_surface_temperature::temperature_to_theta(
                    t_abs, pressure.pressure, rdOcp, theta)) {
                t_surf_arr(i,j,k) = theta;
            } else {
                erf_surface_temperature::record_conversion_failure(fail, authoritative, erf_surface_temperature::ConversionError::bad_temperature_to_theta,
                    li, lj, klo, rho, rho_theta, rho_qv, t_abs,
                    pressure.pressure, delta_z);
            }
        });
    }
}

/**
 * Set t_surf from the prescribed absolute surface temperature, converted to potential
 * temperature at the surface pressure.
 *
 * @param[in] lev       Current level
 * @param[in] time      Elapsed time, for the heating rate
 * @param[in] cons_in   Conserved state (surface pressure from the lowest cell)
 * @param[in] z_phys_nd Nodal heights, or nullptr on a flat mesh
 */
void
SurfaceLayer::fill_tsurf_with_abs_surf_temp (const int& lev,
                                             const double& time,
                                             const MultiFab& cons_in,
                                             const std::unique_ptr<MultiFab>& z_phys_nd,
                                             erf_surface_temperature::ConversionFailure* fail)
{
    const Real t_abs = surf_temp + surf_heating_rate * static_cast<Real>(time);
    if (surf_heating_rate != 0) {
        amrex::Print() << "Surface temp (absolute) at t=" << time << ": " << t_abs << std::endl;
    }

    const int klo = m_geom[lev].Domain().smallEnd(2);
    const Real dz = m_geom[lev].CellSize(2);
    const bool moist = use_moisture;
    const Real rdOcp = m_rdOcp;
    // As in fill_tsurf_with_coupled_sst: a moist run whose state lacks the vapor
    // component aborts below rather than reading past the components.
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;

    for (MFIter mfi(*t_surf[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();
        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }
        gtbx &= t_surf[lev]->fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        // The halo takes the pressure of the nearest valid column; fill_planar_boundary
        // in update_fluxes then fills the interior and periodic ghosts.
        const Box vbx = mfi.validbox();
        const int i_lo = vbx.smallEnd(0); const int i_hi = vbx.bigEnd(0);
        const int j_lo = vbx.smallEnd(1); const int j_hi = vbx.bigEnd(1);

        auto t_surf_arr = t_surf[lev]->array(mfi);
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};

        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const int li = amrex::min(amrex::max(i, i_lo), i_hi);
            const int lj = amrex::min(amrex::max(j, j_lo), j_hi);

            // The state is checked before it is divided by, as in fill_tsurf_with_coupled_sst,
            // so that a bad state reaches the diagnostic rather than a floating-point trap.
            const Real rho = cons_arr(li,lj,klo,Rho_comp);
            const Real rho_theta = cons_arr(li,lj,klo,RhoTheta_comp);
            const Real rho_qv = (moist && have_rho_qv)
                ? cons_arr(li,lj,klo,RhoQ1_comp) : Real(0.0);
            const Real delta_z = z_arr
                ? Compute_Z_AtCellCenter(li,lj,klo,z_arr) -
                  Compute_Z_AtWFace(li,lj,klo,z_arr)
                : myhalf*dz;
            const auto pressure = erf_surface_temperature::diagnose_and_record_surface_pressure(
                fail, true, li, lj, klo, rho, rho_theta, rho_qv,
                moist, have_rho_qv, delta_z, t_abs);
            if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                return;
            }
            Real theta = t_surf_arr(i,j,k);
            if (erf_surface_temperature::temperature_to_theta(
                    t_abs, pressure.pressure, rdOcp, theta)) {
                t_surf_arr(i,j,k) = theta;
            } else {
                erf_surface_temperature::record_conversion_failure(fail, true, erf_surface_temperature::ConversionError::bad_temperature_to_theta,
                    li, lj, klo, rho, rho_theta, rho_qv, t_abs,
                    pressure.pressure, delta_z);
            }
        });
    }
}

/**
 * Overwrite the land surface temperature with an external absolute skin
 * temperature, converted to potential temperature at the surface pressure.
 *
 * @param[in] lev       Current level
 * @param[in] cons_in   Conserved state (surface pressure from the lowest cell)
 * @param[in] z_phys_nd Nodal heights, or nullptr on a flat mesh
 */
void
SurfaceLayer::fill_tsurf_with_skin_temperature (const int& lev,
                                                const MultiFab& cons_in,
                                                const std::unique_ptr<MultiFab>& z_phys_nd,
                                                erf_surface_temperature::ConversionFailure* fail)
{
    const MultiFab& skin = *m_skin_tsurf_lev[lev];
    // Indexed with the MFIter of t_surf, so the layouts must agree: both are the
    // level's grids flattened to the surface for planar terrain.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        skin.boxArray() == t_surf[lev]->boxArray() &&
        skin.DistributionMap() == t_surf[lev]->DistributionMap(),
        "Skin temperature layout does not match the surface-layer layout.");

    const int klo = m_geom[lev].Domain().smallEnd(2);
    const Real dz = m_geom[lev].CellSize(2);
    const bool moist = use_moisture;
    const Real rdOcp = m_rdOcp;
    // As in fill_tsurf_with_coupled_sst: a moist run whose state lacks the vapor
    // component aborts below rather than reading past the components.
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;

    for (MFIter mfi(*t_surf[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();
        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }
        gtbx &= t_surf[lev]->fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        // The skin is written on valid cells only, so the halo takes the nearest
        // valid column; fill_planar_boundary in update_fluxes then fills the
        // interior and periodic ghosts.
        const Box vbx = mfi.validbox();
        const int i_lo = vbx.smallEnd(0); const int i_hi = vbx.bigEnd(0);
        const int j_lo = vbx.smallEnd(1); const int j_hi = vbx.bigEnd(1);

        auto t_surf_arr = t_surf[lev]->array(mfi);
        auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                  Array4<int> {};
        const auto skin_arr = skin.const_array(mfi);
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};

        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const int li = amrex::min(amrex::max(i, i_lo), i_hi);
            const int lj = amrex::min(amrex::max(j, j_lo), j_hi);
            const int is_land = (lmask_arr) ? lmask_arr(li,lj,0) : 1;
            if (!is_land) { return; }

            const Real rho = cons_arr(li,lj,klo,Rho_comp);
            const Real rho_theta = cons_arr(li,lj,klo,RhoTheta_comp);
            const Real rho_qv = (moist && have_rho_qv)
                ? cons_arr(li,lj,klo,RhoQ1_comp) : Real(0.0);
            const Real delta_z = z_arr
                ? Compute_Z_AtCellCenter(li,lj,klo,z_arr) -
                  Compute_Z_AtWFace(li,lj,klo,z_arr)
                : myhalf*dz;
            const Real t_skin = skin_arr(li,lj,k);
            const auto pressure = erf_surface_temperature::diagnose_and_record_surface_pressure(
                fail, true, li, lj, klo, rho, rho_theta, rho_qv,
                moist, have_rho_qv, delta_z, t_skin);
            if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                return;
            }
            Real theta = t_surf_arr(i,j,k);
            if (erf_surface_temperature::temperature_to_theta(
                    t_skin, pressure.pressure, rdOcp, theta)) {
                t_surf_arr(i,j,k) = theta;
            } else {
                erf_surface_temperature::record_conversion_failure(fail, true, erf_surface_temperature::ConversionError::bad_temperature_to_theta,
                    li, lj, klo, rho, rho_theta, rho_qv, t_skin,
                    pressure.pressure, delta_z);
            }
        });
    }
}

/**
 * Overwrite the land surface mixing ratio with that of a surface of moisture availability
 * beta at the external skin temperature (see the declaration). Like the skin temperature,
 * written on the land cells of the surface slab, the halo taking the nearest valid column.
 *
 * @param[in] lev       Current level
 * @param[in] cons_in   Conserved state (surface pressure and q_air from the lowest cell)
 * @param[in] z_phys_nd Nodal heights, or nullptr on a flat mesh
 */
void
SurfaceLayer::fill_qsurf_with_skin_moisture (const int& lev,
                                             const MultiFab& cons_in,
                                             const std::unique_ptr<MultiFab>& z_phys_nd)
{
    amrex::Gpu::DeviceScalar<erf_surface_temperature::ConversionFailure> failure(
        erf_surface_temperature::ConversionFailure{});
    fill_qsurf_with_skin_moisture(lev, cons_in, z_phys_nd, failure.dataPtr());
    erf_surface_temperature::abort_on_conversion_failure(
        "SurfaceLayer fill_qsurf_with_skin_moisture", lev, failure.dataValue());
}

void
SurfaceLayer::fill_qsurf_with_skin_moisture (const int& lev,
                                             const MultiFab& cons_in,
                                             const std::unique_ptr<MultiFab>& z_phys_nd,
                                             erf_surface_temperature::ConversionFailure* fail)
{
    using namespace erf_surface_moisture;
    const MultiFab& skin = *m_skin_tsurf_lev[lev];
    const MultiFab& moisture = *m_skin_moisture_lev[lev];
    // Indexed with the MFIter of q_surf, so the layouts must agree.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        skin.boxArray() == q_surf[lev]->boxArray() &&
        skin.DistributionMap() == q_surf[lev]->DistributionMap() &&
        moisture.boxArray() == q_surf[lev]->boxArray() &&
        moisture.DistributionMap() == q_surf[lev]->DistributionMap() &&
        moisture.nComp() >= NumComponents,
        "Skin temperature or moisture layout does not match the surface-layer layout.");

    const int klo = m_geom[lev].Domain().smallEnd(2);
    const Real dz = m_geom[lev].CellSize(2);
    const bool have_rho_qv = cons_in.nComp() > RhoQ1_comp;
    const bool use_resistances = m_skin_moisture_resistances_lev[lev] != 0;
    // With the two-stream balance's C1 from the soil or soil under the canopy, the soil's
    // share of the flux, on the layout of the moisture field
    // (erf.radiation.seb_moisture_c1_from_soil, erf.radiation.seb_soil_under_canopy).
    MultiFab* ground_share = (use_resistances && lev < static_cast<int>(m_skin_ground_share_lev.size()))
                           ? m_skin_ground_share_lev[lev] : nullptr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        ground_share == nullptr || (ground_share->boxArray() == moisture.boxArray() &&
                                    ground_share->DistributionMap() == moisture.DistributionMap()),
        "The soil's share of the latent heat is not on the layout of the skin moisture.");
    // With the water on the leaves (erf.radiation.seb_canopy_interception), the share of
    // the flux that leaves or enters it, on the same layout.
    MultiFab* wet_share = (use_resistances && lev < static_cast<int>(m_skin_wet_share_lev.size()))
                        ? m_skin_wet_share_lev[lev] : nullptr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        wet_share == nullptr || (wet_share->boxArray() == moisture.boxArray() &&
                                 wet_share->DistributionMap() == moisture.DistributionMap() &&
                                 wet_share->nComp() >= NumLeavesFlux),
        "The wet leaves' share of the latent heat is not on the layout of the skin moisture.");
    // With the snow's own flux (erf.radiation.seb_snow_direct_sublimation), the share of
    // the flux that leaves the snow, on the same layout.
    MultiFab* snow_share = (use_resistances && lev < static_cast<int>(m_skin_snow_share_lev.size()))
                         ? m_skin_snow_share_lev[lev] : nullptr;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        snow_share == nullptr || (snow_share->boxArray() == moisture.boxArray() &&
                                  snow_share->DistributionMap() == moisture.DistributionMap() &&
                                  snow_share->nComp() >= NumSnowFlux),
        "The snow's share of the latent heat is not on the layout of the skin moisture.");
    // The canopy resistance by Ball-Berry, written back for the output
    // (erf.radiation.seb_stomatal_resistance).
    MultiFab* ball_berry = (use_resistances && lev < static_cast<int>(m_skin_ball_berry_lev.size()))
                         ? m_skin_ball_berry_lev[lev] : nullptr;
    const auto *const tm_ptr   = m_ma.get_average(lev, 3); // reference-height theta
    const auto *const tvm_ptr  = m_ma.get_average(lev, 5); // reference-height virtual theta
    const auto *const qvm_ptr  = m_ma.get_average(lev, 4); // reference-height mixing ratio
    const auto *const umm_ptr  = m_ma.get_average(lev, 6); // horizontal velocity magnitude
    const auto *const zref_ptr = m_ma.get_zref(lev);       // reference height
    const similarity_funs sfuns = m_sfuns;

    for (MFIter mfi(*q_surf[lev]); mfi.isValid(); ++mfi)
    {
        Box gtbx = mfi.growntilebox();
        if (gtbx.smallEnd(2) != klo ||
            !m_planar_bndry[lev].is_surface_copy(mfi.index())) {
            continue;
        }
        gtbx &= q_surf[lev]->fabbox(mfi.index());
        if (gtbx.isEmpty()) { continue; }

        const Box vbx = mfi.validbox();
        const NearestColumn col(vbx);

        auto q_surf_arr = q_surf[lev]->array(mfi);
        auto lmask_arr  = (m_lmask_lev[lev][0]) ? m_lmask_lev[lev][0]->array(mfi) :
                                                  Array4<int> {};
        const auto skin_arr = skin.const_array(mfi);
        const auto moist_arr = moisture.const_array(mfi);
        const auto r_c_arr = ball_berry ? ball_berry->array(mfi) : Array4<Real>{};
        const auto share_arr = ground_share ? ground_share->array(mfi) : Array4<Real>{};
        const auto wet_share_arr = wet_share ? wet_share->array(mfi) : Array4<Real>{};
        const auto snow_share_arr = snow_share ? snow_share->array(mfi) : Array4<Real>{};
        const auto cons_arr = cons_in.const_array(mfi);
        const auto z_arr    = (z_phys_nd) ? z_phys_nd->const_array(mfi) :
                                            Array4<const Real> {};
        const auto tm_arr   = tm_ptr->const_array(mfi);
        const auto tvm_arr  = tvm_ptr->const_array(mfi);
        const auto qvm_arr  = qvm_ptr->const_array(mfi);
        const auto umm_arr  = umm_ptr->const_array(mfi);
        const auto zref_arr = zref_ptr->const_array(mfi);
        const auto z0_arr   = z_0[lev].const_array(mfi);
        const auto t_surf_arr = t_surf[lev]->const_array(mfi);
        const auto ustar_arr = u_star[lev]->array(mfi);
        const auto olen_arr = olen[lev]->array(mfi);
        // Present when the kernel adds w* to the wind
        const auto pblh_arr = (m_include_wstar) ? pblh[lev]->const_array(mfi) : Array4<const Real> {};

        const SatMethod sat_method = SolverChoice::saturation_method;
        ParallelFor(gtbx & vbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            // The leaves' part of the flux is this call's or none: a column that leaves the
            // kernel early (water, a failed conversion) must not keep the last step's, which
            // the canopy water would multiply by this step's latent heat.
            if (wet_share_arr) {
                wet_share_arr(i,j,k,LeavesShare) = Real(0.0);
                wet_share_arr(i,j,k,LeavesRemainder) = Real(0.0);
            }
            // So is the snow's part, which the snow step would take from the snow.
            if (snow_share_arr) {
                snow_share_arr(i,j,k,SnowShare) = Real(0.0);
                snow_share_arr(i,j,k,SnowRemainder) = Real(0.0);
            }
            const int is_land = (lmask_arr) ? lmask_arr(i,j,0) : 1;
            if (!is_land) { return; }
            if (!have_rho_qv) {
                erf_surface_temperature::record_conversion_failure(fail, true, erf_surface_temperature::ConversionError::no_moisture_comp, i, j, klo);
                return;
            }

            // Surface pressure from the lowest cell, as for the skin temperature.
            const Real rho = cons_arr(i,j,klo,Rho_comp);
            const Real rho_theta = cons_arr(i,j,klo,RhoTheta_comp);
            const Real rho_qv = cons_arr(i,j,klo,RhoQ1_comp);
            const Real delta_z = z_arr
                ? Compute_Z_AtCellCenter(i,j,klo,z_arr) -
                  Compute_Z_AtWFace(i,j,klo,z_arr)
                : myhalf*dz;
            const Real t_skin = skin_arr(i,j,k);
            const Real q_air = qvm_arr(i,j,k);
            const auto pressure = erf_surface_temperature::diagnose_and_record_surface_pressure(
                fail, true, i, j, klo, rho, rho_theta, rho_qv,
                true, have_rho_qv, delta_z, t_skin);
            if (pressure.error != erf_surface_temperature::SurfacePressureError::none) {
                return;
            }
            if (!amrex::Math::isfinite(q_air)) {
                erf_surface_temperature::record_conversion_failure(fail, true, erf_surface_temperature::ConversionError::bad_q_air, i, j, klo,
                    rho, rho_theta, rho_qv, t_skin, pressure.pressure, delta_z, q_air);
                return;
            }
            if (!erf_surface_temperature::valid_temperature(t_skin)) {
                erf_surface_temperature::record_conversion_failure(fail, true, erf_surface_temperature::ConversionError::bad_skin_temperature, i, j, klo,
                    rho, rho_theta, rho_qv, t_skin, pressure.pressure, delta_z);
                return;
            }
            Real q_sat = Real(0.0);
            erf_qsatw(t_skin, pressure.pressure * Real(0.01), q_sat, sat_method);

            Real q_surf_value = Real(0.0);
            if (use_resistances) {
                // The kernel's z/L depends on q_surf, and q_surf through the resistances on
                // z/L: solve for both, and start the kernel (surface_temp) at that z/L
                // (ERF_SkinMoistureFlux.H). Where several humidities of the canopy air
                // balance, the search starts from the last step's, from q_surf, which the
                // checkpoint holds. A level that a regrid makes again starts from the
                // initial q_surf.
                erf_skin_moisture::Sources src{};
                src.q_sat = q_sat;
                src.q_air = q_air;
                src.q_surf_before = q_surf_arr(i,j,k);
                src.f_veg = moist_arr(i,j,k,VegetationFraction);
                src.r_soil = moist_arr(i,j,k,SoilResistance);
                src.rh_ground = moist_arr(i,j,k,GroundRelativeHumidity);
                src.r_u_ustar = moist_arr(i,j,k,UnderCanopyResistance);
                src.r_c_without_vpd = moist_arr(i,j,k,CanopyResistanceWithoutVPD);
                src.hs = moist_arr(i,j,k,VaporDeficitParameter);
                src.use_ball_berry = static_cast<bool>(r_c_arr);
                src.leaf_area_index = moist_arr(i,j,k,LeafAreaIndex);
                if (r_c_arr && src.f_veg > Real(0.0)) {
                    src.leaf = erf_ball_berry::Leaf{
                        moist_arr(i,j,k,LeafLight), t_skin,
                        getTgivenRandRTh(rho, rho_theta, rho_qv / rho), pressure.pressure,
                        erf_ball_berry::leaf_relative_humidity(q_air, q_sat, RdoRv),
                        moist_arr(i,j,k,LeafCapacity), moist_arr(i,j,k,LeafSlope),
                        moist_arr(i,j,k,LeafMinTemperature)};
                }
                // With erf.radiation.seb_canopy_interception the leaves hold water: the wet
                // part evaporates at the potential rate, and dew forms at it (NP89
                // Eqs. 29-31). The reservoir's share field says that it is on. Not with soil
                // under the canopy (RadChoice stops that pair), and not in a column whose
                // leaves can hold no water (no_wet_leaves), which keeps the dry-leaf form.
                const Real wet_fraction = moist_arr(i,j,k,WetLeafFraction);
                if (wet_share_arr && wet_fraction >= Real(0.0)) {
                    src.wet_leaves = wet_fraction;
                    // The leaves give at most the water they hold over the step.
                    const Real water_rate = moist_arr(i,j,k,WetLeafWaterRate);
                    src.wet_limit = (water_rate >= Real(0.0) && rho > Real(0.0))
                                  ? water_rate / rho : no_wet_leaf_limit;
                }
                // With erf.radiation.seb_snow_direct_sublimation the snow-covered part of
                // the column gives vapor at the potential rate, and the soil and the canopy
                // act on the rest (ERF_SkinMoistureFlux.H). The snow's share field says
                // that it is on.
                const Real snow_fraction = snow_share_arr ? moist_arr(i,j,k,SnowFraction) : Real(0.0);
                if (snow_fraction > Real(0.0)) {
                    src.snow_fraction = snow_fraction;
                    src.f_veg = moist_arr(i,j,k,SnowFreeVegetationFraction);
                    // The snow gives at most what there is of it over the step.
                    const Real snow_rate = moist_arr(i,j,k,SnowWaterRate);
                    src.snow_limit = (snow_rate >= Real(0.0) && rho > Real(0.0))
                                   ? snow_rate / rho : no_snow_limit;
                }
                src.set_canopy_resistance();
                const erf_skin_moisture::Air air{
                    zref_arr(i,j,k), z0_arr(i,j,k), umm_arr(i,j,k), tm_arr(i,j,k),
                    tvm_arr(i,j,k), t_surf_arr(i,j,k), q_air, static_cast<bool>(pblh_arr),
                    pblh_arr ? pblh_arr(i,j,k) : Real(bogus_large_value)};
                const auto sol = erf_skin_moisture::solve(sfuns, src, air, ustar_arr(i,j,k),
                                                          olen_arr(i,j,k));
                q_surf_value = sol.surface.q_surf;
                if (r_c_arr) { r_c_arr(i,j,k,CanopyResistanceWithoutVPD) = sol.surface.r_c; }
                if (share_arr) { share_arr(i,j,k) = sol.surface.ground_share; }
                if (wet_share_arr) {
                    // E_r = share E + remainder: the second term carries the leaves' flux
                    // where it and the rest of the column's nearly cancel.
                    wet_share_arr(i,j,k,LeavesShare) = sol.surface.wet_share;
                    wet_share_arr(i,j,k,LeavesRemainder) = rho * sol.surface.wet_remainder;
                }
                if (snow_share_arr) {
                    // E_n = share E + remainder, as for the leaves.
                    snow_share_arr(i,j,k,SnowShare) = sol.surface.snow_share;
                    snow_share_arr(i,j,k,SnowRemainder) = rho * sol.surface.snow_remainder;
                }
                // The kernel does not visit immersed columns (mask 2)
                if (is_land == 1) {
                    ustar_arr(i,j,k) = sol.u_star;
                    // Finite where neutral: the near-surface diagnostics refuse an infinite L
                    const Real l_neutral = immersed_neutral_obukhov_length;
                    olen_arr(i,j,k) = (std::abs(sol.zeta) * l_neutral > zref_arr(i,j,k))
                                    ? zref_arr(i,j,k) / sol.zeta : l_neutral;
                }
            } else {
                q_surf_value = surface_mixing_ratio(moist_arr(i,j,k,SoilFactor), q_sat, q_air);
            }
            if (!amrex::Math::isfinite(q_surf_value)) {
                erf_surface_temperature::record_conversion_failure(fail, true, erf_surface_temperature::ConversionError::bad_q_surf, i, j, klo,
                    rho, cons_arr(i,j,klo,RhoTheta_comp), cons_arr(i,j,klo,RhoQ1_comp),
                    t_skin, pressure.pressure, delta_z, q_air);
                return;
            }
            q_surf_arr(i,j,k) = q_surf_value;
        });

        // The halo takes the nearest valid column, after the loop that writes those
        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const int li = col.i(i);
            const int lj = col.j(j);
            const int is_land = (lmask_arr) ? lmask_arr(li,lj,0) : 1;
            if ((li == i && lj == j) || !is_land) { return; }
            q_surf_arr(i,j,k) = q_surf_arr(li,lj,k);
            // The kernel visits the halo by the halo's own mask: water keeps its u* and L
            const int halo_land = (lmask_arr) ? lmask_arr(i,j,0) : 1;
            if (use_resistances && is_land == 1 && halo_land == 1) {
                ustar_arr(i,j,k) = ustar_arr(li,lj,k);
                olen_arr(i,j,k) = olen_arr(li,lj,k);
            }
        });
    }
}

/**
 * Update PBL height using the configured estimator.
 *
 * @param[in] lev Current level
 * @param[in] vars Level-indexed state MultiFabs passed to the PBL height estimator
 * @param[in] z_phys_cc Cell-centered physical height used by the PBL height estimator
 * @param[in] moisture_indices Moisture component indices used by the PBL height estimator
 */
void
SurfaceLayer::update_pblh (const int& lev,
                           Vector<Vector<MultiFab>>& vars,
                           MultiFab* z_phys_cc,
                           const MoistureComponentIndices& moisture_indices)
{
    BL_PROFILE("SurfaceLayer::update_pblh()");
    if (pblh_type == PBLHeightCalcType::MYNN25) {
        MYNNPBLH estimator;
        compute_pblh(lev, vars, z_phys_cc, estimator, moisture_indices);
    } else if (pblh_type == PBLHeightCalcType::MYNNEDMF ||
               pblh_type == PBLHeightCalcType::YSU || pblh_type == PBLHeightCalcType::MRF)
    {
        // PBLH for MYNNEDMF/MRF/YSU is computed by that PBL scheme
        // and written back via set_pblh(). Nothing to do here.
    }
}

/**
 * Store the PBL height a PBL scheme (MRF, YSU) has diagnosed.
 *
 * pblh_in has no ghost cells, so the ghost cells of pblh are filled here: those that
 * another grid of this level or a periodic image holds by fill_planar_boundary; those at a
 * coarse/fine boundary from the next coarser level (the same injection as
 * fill_pblh_from_coarser), so that they agree with the coarse state the other surface
 * fields there are computed from; those outside a non-periodic domain from the nearest
 * column of the domain (by fill_planar_boundary, or with EB after it, so that a corner
 * beside another grid takes that grid's height); and the rest -- where the coarser level has no height yet --
 * from the nearest column of their own grid.
 *
 * @param[in] lev     Current level
 * @param[in] pblh_in PBL height, on the grids of the eddy diffusivities (3D, no ghost cells)
 */
void
SurfaceLayer::set_pblh (const int& lev, const amrex::MultiFab& pblh_in)
{
    // NOTE: pblh[lev] is a 2D MF (except with EB)
    //       pblh_in   is a 3D MF built off the eddydiffs BA
    AMREX_ALWAYS_ASSERT(pblh[lev]);
    MultiFab& dst = *pblh[lev];

    // The boxes of the two are paired by index below
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        pblh_in.size() == dst.size() && pblh_in.DistributionMap() == dst.DistributionMap(),
        "SurfaceLayer::set_pblh: the PBL height must be on the grids of the surface layer");

    std::unique_ptr<MultiFab> crse;
    if (lev > 0 && pblh[lev-1]) {
        crse = std::make_unique<MultiFab>(dst.boxArray(), dst.DistributionMap(), 1, dst.nGrowVect());
        inject_pblh_from_coarser(lev, *crse);
    }
    // Only the columns inside the domain (or a periodic image of it) take the coarse height
    const Geometry& geom = m_geom[lev];
    const NearestColumn in_domain(geom.Domain());
    const bool per_x = geom.isPeriodic(0);
    const bool per_y = geom.isPeriodic(1);

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box gtbx = mfi.growntilebox();
        const Box& vbx = mfi.validbox();
        const Box& sbx = pblh_in.box(mfi.index());
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            sbx.smallEnd(0) == vbx.smallEnd(0) && sbx.bigEnd(0) == vbx.bigEnd(0) &&
            sbx.smallEnd(1) == vbx.smallEnd(1) && sbx.bigEnd(1) == vbx.bigEnd(1),
            "SurfaceLayer::set_pblh: the PBL height must be on the grids of the surface layer");

        // Clamp to the source box, which is the one we read
        const NearestColumn col(sbx);
        const int klo = sbx.smallEnd(2);
        const int khi = sbx.bigEnd(2);

        const Array4<      Real> pblh_dst = dst.array(mfi);
        const Array4<const Real> pblh_src = pblh_in.const_array(mfi);
        const Array4<const Real> pblh_crse = (crse) ? crse->const_array(mfi) : Array4<const Real>{};
        ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int li = col.i(i);
            const int lj = col.j(j);
            const int lk = amrex::min(amrex::max(k, klo), khi);
            Real h = pblh_src(li,lj,lk);
            const bool inside = (per_x || in_domain.i(i) == i) && (per_y || in_domain.j(j) == j);
            if (pblh_crse && inside && (li != i || lj != j) && pblh_is_diagnosed(pblh_crse(i,j,k))) {
                h = pblh_crse(i,j,k);
            }
            pblh_dst(i,j,k) = h;
        });
    }
    fill_planar_boundary(lev, dst);

    // With EB, a ghost cell outside a non-periodic domain but beside another grid of this level
    // (a corner) was left above with the nearest column of its own grid, which the FillBoundary
    // in fill_planar_boundary does not overwrite; give it the nearest column of the domain,
    // which is inside this fab and now holds the height of the grid that owns it.  On a planar
    // layout fill_planar_boundary has already given such a cell that value.
    if (m_terrain_type == TerrainType::EB && (!per_x || !per_y)) {
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box gtbx = mfi.growntilebox();
            const Array4<Real> pblh_dst = dst.array(mfi);
            ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const int ci = (per_x) ? i : in_domain.i(i);
                const int cj = (per_y) ? j : in_domain.j(j);
                if (ci != i || cj != j) {
                    pblh_dst(i,j,k) = pblh_dst(ci,cj,k);
                }
            });
        }
    }
}

/**
 * Compute PBL height with the supplied estimator.
 *
 * @param[in] lev Current level
 * @param[in] vars Level-indexed state MultiFabs passed to the estimator
 * @param[in] z_phys_cc Cell-centered physical height used by the estimator
 * @param[in] est PBL height estimator functor
 * @param[in] moisture_indices Moisture component indices used by the estimator
 */
template <typename PBLHeightEstimator>
void
SurfaceLayer::compute_pblh (const int& lev,
                            Vector<Vector<MultiFab>>& vars,
                            MultiFab* z_phys_cc,
                            const PBLHeightEstimator& est,
                            const MoistureComponentIndices& moisture_indices)
{
    const MultiFab& cons = vars[lev][Vars::cons];
    const iMultiFab* lmask = m_lmask_lev[lev][0];

    // The estimator scans each box from its lowest cell to its highest and writes the planar
    // pblh of that box, so every box it is given must start at the ground.  Grids that hold
    // such boxes only -- full height or not -- go straight to it.  Any other grids (boxes
    // stacked in z, or boxes aloft) go through columns: the runs of cells that start at the
    // ground, each as one box (see define_pblh_columns).
    if (static_cast<int>(m_pblh_columns.size()) <= lev) { m_pblh_columns.resize(lev+1); }
    if (m_pblh_columns[lev].ba != cons.boxArray() ||
        m_pblh_columns[lev].dm != cons.DistributionMap()) {
        define_pblh_columns(lev, cons.boxArray(), cons.DistributionMap());
    }
    const PBLHColumns& cols = m_pblh_columns[lev];

    // A refined level whose grids do not run from the ground to the top of the domain in every
    // column cannot diagnose the boundary layer there: a level that ends below the top would
    // return a height capped by its grids, and a level that does not reach the ground has no
    // column to scan (it was left at zero).  Such a level takes the PBL height of the next
    // coarser level at each of its columns.  Levels are updated coarse to fine, so that height
    // is the one set at the start of the enclosing coarse step: with subcycling, the later fine
    // substeps read a coarse height up to one coarse step old.  A refined level that spans the
    // full height diagnoses its own.
    if (lev > 0 && !cols.full_height && m_face.coordDir() == 2 && m_face.isLow() &&
        m_terrain_type != TerrainType::EB) {
        fill_pblh_from_coarser(lev);
        return;
    }

    if (!cols.needed) {
        est.compute_pblh(m_geom[lev], z_phys_cc, pblh[lev].get(), cons, lmask, moisture_indices);
        return;
    }

    // Zero is the estimator's own value for a height it did not find.  It stays on the planar
    // boxes over which no box of this level reaches the ground: all of them on a level that
    // lies entirely aloft.
    pblh[lev]->setVal(zero);
    if (cols.ba_col.empty()) { return; }

    const Periodicity period = m_geom[lev].periodicity();

    // The estimator reads the density, the potential temperature, the TKE and the moisture
    // species that enter theta_v.  Those live in [0, RhoKE_comp] and in the moist window, so
    // the columns carry the state up to the highest of them and no further: the species above
    // it (the number concentrations of a two-moment scheme, the non-water species) are the
    // bulk of a moist state and are never read here.  The span is contiguous rather than the
    // two pieces it is made of, so that every component of cons_col is filled by the copies
    // below -- a component the estimator reads must never be one this routine left unset --
    // and the components keep their place, since the estimator indexes the state by
    // component number.
    int q_hi = -1;
    for (const int q : {moisture_indices.qv, moisture_indices.qc, moisture_indices.qi,
                        moisture_indices.qr, moisture_indices.qs, moisture_indices.qg}) {
        AMREX_ALWAYS_ASSERT((q < 0) || ((q > RhoKE_comp) && (q < cons.nComp())));
        q_hi = std::max(q_hi, q);
    }
    const int ncomp_col = std::max(RhoKE_comp+1, q_hi+1);

    // The halo the columns need: in x and y the ghost cells of pblh, which the estimator
    // writes and so reads the state over, and in z the one cell above the top of each column
    // that the scan's k+1 reads end in.  The state must hold that halo for the copies below
    // to have anything to take it from.
    const IntVect ng_pblh = pblh[lev]->nGrowVect();
    const IntVect ng_col = elemwiseMax(ng_pblh, IntVect(AMREX_D_DECL(0,0,1)));
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(cons.nGrowVect().allGE(ng_col),
        "erf.most.pblh_calc = MYNN25 on grids that do not all start at the ground needs the "
        "state to carry at least the ghost cells of the surface-layer fields, and one in z.");

    // Every valid cell of a column is a valid cell of this level, and every ghost cell of a
    // column is a valid or a ghost cell of the box that holds the cell next to it, so the two
    // passes below leave no cell of the columns unset.  Ghost cells go first (they hold the
    // physical boundary values and, next to a coarser level, the values interpolated from
    // it), then the valid cells, so that every cell this level owns comes from the box that
    // owns it and not from a neighbor's ghost cell.
    MultiFab cons_col(cols.ba_col, cols.dm_col, ncomp_col, ng_col);
    for (const IntVect& ng_src : {ng_col, IntVect(0)}) {
        cons_col.ParallelCopy(cons, 0, 0, ncomp_col, ng_src, ng_col, period);
    }

    std::unique_ptr<MultiFab> zcc_col;
    if (z_phys_cc) {
        const IntVect ng_z = z_phys_cc->nGrowVect();
        zcc_col = std::make_unique<MultiFab>(cols.ba_col, cols.dm_col, 1, ng_z);
        zcc_col->ParallelCopy(*z_phys_cc, 0, 0, 1, ng_z, ng_z, period);
        zcc_col->ParallelCopy(*z_phys_cc, 0, 0, 1, IntVect(0), ng_z, period);
    }

    std::unique_ptr<iMultiFab> lmask_col;
    if (lmask) {
        lmask_col = std::make_unique<iMultiFab>(cols.ba_col2d, cols.dm_col, 1, ng_pblh);
        lmask_col->setVal(1);
        lmask_col->ParallelCopy(*lmask, 0, 0, 1, elemwiseMin(lmask->nGrowVect(), ng_pblh), ng_pblh, period);
        lmask_col->ParallelCopy(*lmask, 0, 0, 1, IntVect(0), ng_pblh, period);
    }

    MultiFab pblh_col(cols.ba_col2d, cols.dm_col, 1, ng_pblh);
    est.compute_pblh(m_geom[lev], zcc_col.get(), &pblh_col, cons_col, lmask_col.get(), moisture_indices);

    // Onto every planar box.  The ghost cells of the columns go first, for the ghost cells of
    // pblh outside the domain.  They also reach valid cells of pblh over which no box of this
    // level starts at the ground (the estimator fills the ghost cells of a column next to such
    // a gap from ghost data), so those are set back to zero before the valid cells of the
    // columns are copied.  Every planar copy of a cell then holds the same value, which makes
    // the FillBoundary that ends this well defined despite the duplicate boxes.
    pblh[lev]->ParallelCopy(pblh_col, 0, 0, 1, ng_pblh, ng_pblh, period);
    pblh[lev]->setVal(zero, 0, 1, 0);
    pblh[lev]->ParallelCopy(pblh_col, 0, 0, 1, IntVect(0), IntVect(0), period);
    pblh[lev]->FillBoundary(period);
}

/**
 * Build the columns on which compute_pblh runs the PBL-height estimator when the grids of a
 * level do not all start at the ground (see PBLHColumns).  Called when the grids change.
 *
 * @param[in] lev Current level
 * @param[in] ba  BoxArray of the state at this level
 * @param[in] dm  DistributionMapping of the state at this level
 */
void
SurfaceLayer::define_pblh_columns (const int& lev,
                                   const BoxArray& ba,
                                   const DistributionMapping& dm)
{
    PBLHColumns& cols = m_pblh_columns[lev];
    cols = PBLHColumns{};
    cols.ba = ba;
    cols.dm = dm;

    const int k_ground = m_geom[lev].Domain().smallEnd(2);
    const int k_top    = m_geom[lev].Domain().bigEnd(2);
    for (int ib = 0; ib < ba.size(); ++ib) {
        if (ba[ib].smallEnd(2) != k_ground) { cols.needed = true; }
    }

    // The runs of cells in z, each as one box
    const BoxArray ba_joined = join_boxes_stacked_in_z(ba);
    for (int ib = 0; ib < ba_joined.size(); ++ib) {
        if (ba_joined[ib].smallEnd(2) != k_ground || ba_joined[ib].bigEnd(2) != k_top) { cols.full_height = false; }
    }
    if (!cols.needed) { return; }

    // With EB the surface-layer fields live on the 3D grids and the estimator writes their
    // k = 0 plane, which a box that does not start at the ground does not hold
    if (m_terrain_type == TerrainType::EB) {
        Abort("erf.most.pblh_calc = MYNN25 with EB needs every grid at level " + std::to_string(lev) +
              " to start at the bottom of the domain: the PBL height is written into the lowest "
              "plane of each grid.  Choose grids that are not decomposed in z "
              "(amr.max_grid_size_z) and refined regions that reach the ground.");
    }

    // Those of the runs of cells in z that start at the ground are the columns.  A column goes
    // to the rank that owns its lowest corner cell, which keeps most of the copies to and from
    // the columns on the rank.
    BoxList bl_col(IndexType::TheCellType());
    BoxList bl_col2d(IndexType::TheCellType());
    Vector<int> pmap;
    for (int ib = 0; ib < ba_joined.size(); ++ib) {
        const Box& b = ba_joined[ib];
        if (b.smallEnd(2) != k_ground) { continue; }
        const auto& owners = ba.intersections(Box(b.smallEnd(), b.smallEnd()));
        AMREX_ALWAYS_ASSERT(!owners.empty());
        Box b2d(b);
        b2d.setRange(2, k_ground);
        bl_col.push_back(b);
        bl_col2d.push_back(b2d);
        pmap.push_back(dm[owners[0].first]);
    }
    if (bl_col.isEmpty()) { return; }

    cols.ba_col   = BoxArray(std::move(bl_col));
    cols.ba_col2d = BoxArray(std::move(bl_col2d));
    cols.dm_col   = DistributionMapping(std::move(pmap));

    // These hold no data.  AMReX drops the communication metadata of a BoxArray and
    // DistributionMapping pair with the last FabArray built on it, and the MultiFabs that
    // compute_pblh builds on the columns are temporaries.
    cols.hold_col.define(cols.ba_col, cols.dm_col, 1, 0, MFInfo().SetAlloc(false));
    cols.hold_col2d.define(cols.ba_col2d, cols.dm_col, 1, 0, MFInfo().SetAlloc(false));
}

/**
 * Set the PBL height of a refined level from the next coarser level: each column of this
 * level takes the height of the coarse column that holds it.  Used for a level whose grids do
 * not run from the ground to the top of the domain in every column (see compute_pblh).
 *
 * @param[in] lev Current level (> 0)
 */
void
SurfaceLayer::fill_pblh_from_coarser (const int& lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0 && pblh[lev]);
    inject_pblh_from_coarser(lev, *pblh[lev]);
    fill_planar_boundary(lev, *pblh[lev]);
}

/**
 * Write into fine, a MultiFab on the grids of pblh[lev], the PBL height of the next coarser
 * level over all of its cells, ghost cells included (see fill_pblh_from_coarser).
 *
 * @param[in]  lev  Current level (> 0)
 * @param[out] fine PBL height of level lev-1, injected onto the grids of level lev
 */
void
SurfaceLayer::inject_pblh_from_coarser (const int& lev, MultiFab& fine) const
{
    AMREX_ALWAYS_ASSERT(lev > 0 && pblh[lev-1]);
    const Geometry& geom_f = m_geom[lev];
    const Geometry& geom_c = m_geom[lev-1];
    const IntVect rr(AMREX_D_DECL(static_cast<int>(std::lround(geom_c.CellSize(0) / geom_f.CellSize(0))),
                                  static_cast<int>(std::lround(geom_c.CellSize(1) / geom_f.CellSize(1))),
                                  1));

    const MultiFab& crse = *pblh[lev-1];

    // Each fine column takes the height of the coarse column that holds it (injection, no
    // interpolation): the fine height is then exactly the coarse diagnostic, and independent of
    // the decomposition, at the price of being constant over each block of rr x rr fine columns.
    // The coarse level's own height varies at that resolution too.  Interpolating would reach
    // further into the coarse halo than these planar fields hold: a bilinear stencil for a fine
    // ghost cell at a non-periodic domain boundary wants a second coarse cell outside the
    // domain, and pblh carries one ghost cell.  A smooth cap would need a wider halo there, or
    // a one-sided stencil.
    //
    // The coarse heights over the boxes of this level, with enough ghost cells to cover theirs.
    // Ghost cells go first, then the valid cells, so every cell the coarse level owns comes
    // from the box that owns it.  The estimator writes pblh over its grown box (it clips only
    // in z), so the coarse ghost cells the first copy reads hold a diagnosed height, outside a
    // non-periodic domain too.
    const IntVect ng_f = fine.nGrowVect();
    const IntVect ng_c(AMREX_D_DECL((ng_f[0] + rr[0] - 1) / rr[0], (ng_f[1] + rr[1] - 1) / rr[1], ng_f[2]));
    MultiFab crse_on_fine(amrex::coarsen(fine.boxArray(), rr), fine.DistributionMap(), 1, ng_c);
    crse_on_fine.setVal(zero);
    for (const IntVect& ng_src : {crse.nGrowVect(), IntVect(0)}) {
        crse_on_fine.ParallelCopy(crse, 0, 0, 1, elemwiseMin(ng_src, ng_c), ng_c, geom_c.periodicity());
    }

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(fine, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box bx = mfi.growntilebox();
        const Array4<Real> f = fine.array(mfi);
        const Array4<Real const> c = crse_on_fine.const_array(mfi);
        const int rx = rr[0];
        const int ry = rr[1];
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            f(i,j,k) = c(amrex::coarsen(i,rx), amrex::coarsen(j,ry), k);
        });
    }
}

/**
 * Initialize TKE from surface-layer friction velocity.
 *
 * @param[in] lev Current level
 * @param[in,out] cons Conserved state whose RhoKE component is initialized
 * @param[in] z_phys_nd Nodal physical height used to compute height above ground
 * @param[in] tkefac Factor multiplying ustar squared for the surface TKE value
 * @param[in] zscale Scale factor used to taper TKE with height
 */
void
SurfaceLayer::init_tke_from_ustar (const int& lev,
                                   MultiFab& cons,
                                   const std::unique_ptr<MultiFab>& z_phys_nd,
                                   const Real tkefac,
                                   const Real zscale)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        static_cast<int>(m_face) == Orientation::zlo(),
        "TKE initialization from surface-layer ustar is supported only on the z-low face.");

    Print() << "Initializing TKE from surface layer ustar on level " << lev << std::endl;

    // Handle vertical decomposition by selectively copying into
    // a FArrayBox section on each rank. Then doing a reduce real sum
    // and broadcasting to each rank. No mask since all CC data
    //
    // Pinned so the reduction below can read them on the host; the device
    // still reaches pinned memory, so the loops here are unaffected.
    const int klo = m_geom[lev].Domain().smallEnd(2);
    Box bx_lo = u_star[lev]->boxArray().minimalBox();
    FArrayBox u_star_lo(bx_lo, 1, The_Pinned_Arena()); u_star_lo.setVal<RunOn::Host>(0);
    FArrayBox z_surf_lo(bx_lo, 1, The_Pinned_Arena()); z_surf_lo.setVal<RunOn::Host>(0);
    Real* ustar_ptr = u_star_lo.dataPtr();
    Real* zsurf_ptr = z_surf_lo.dataPtr();
    for (MFIter mfi(cons); mfi.isValid(); ++mfi)
    {
        Box vbx = mfi.validbox();
        if (vbx.smallEnd(2) != klo) { continue; }
        vbx.makeSlab(2,0);

        auto const& u_star_arr = u_star[lev]->const_array(mfi);
        auto        u_star_all = u_star_lo.array();

        auto const& z_phys_arr = z_phys_nd->const_array(mfi);
        auto        z_surf_all = z_surf_lo.array();

        ParallelFor(vbx, [=] AMREX_GPU_DEVICE(int i, int j, int ) noexcept
        {
            u_star_all(i,j,0) = u_star_arr(i,j,0);
            z_surf_all(i,j,0) = fourth * ( z_phys_arr(i  ,j  ,klo) + z_phys_arr(i+1,j  ,klo)
                                       + z_phys_arr(i  ,j+1,klo) + z_phys_arr(i+1,j+1,klo) );
        });
    }
    Gpu::streamSynchronize(); // the fills above are async, the reduction is not
    ParallelDescriptor::ReduceRealSum(ustar_ptr, static_cast<int>(bx_lo.numPts()));
    ParallelDescriptor::ReduceRealSum(zsurf_ptr, static_cast<int>(bx_lo.numPts()));

    // Now work on all boxes (ustar has been filled above)
    constexpr Real small = Real(0.01);
    for (MFIter mfi(cons); mfi.isValid(); ++mfi)
    {
        Box vbx  = mfi.validbox();

        auto const& u_star_arr = u_star_lo.const_array();
        auto const& z_surf_arr = z_surf_lo.const_array();
        auto const& z_phys_arr = z_phys_nd->const_array(mfi);

        auto const& cons_arr   = cons.array(mfi);

        ParallelFor(vbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            Real rho  = cons_arr(i, j, k, Rho_comp);
            Real ust  = u_star_arr(i, j, 0);
            Real tke0 = tkefac * ust * ust; // surface value
            Real zagl = Compute_Z_AtCellCenter(i, j, k, z_phys_arr) - z_surf_arr(i,j,0);

            // linearly tapering profile --  following WRF, approximate top of
            // PBL as ustar * zscale
            cons_arr(i, j, k, RhoKE_comp) = rho * tke0 * std::max(
                (ust * zscale - zagl) / (std::max(ust, small) * zscale),
                small);
        });
    }
}


/**
 * Read or interpolate custom roughness length data.
 * EB maps the horizontal values through every vertical cell and ghost cell;
 * non-EB terrain retains its surface slab.
 *
 * @param[in] lev Current level
 * @param[in] fname Roughness file name; an empty name interpolates from level 0
 */
void
SurfaceLayer::read_custom_roughness (const int& lev,
                                     const std::string& fname)
{
    const bool is_eb = m_terrain_type == TerrainType::EB;
    // Read the file if we have it
    if (!fname.empty()) {
        // Only the ioproc reads the file
        Gpu::HostVector<Real> h_z0;
        if (ParallelDescriptor::IOProcessor()) {
            Print()<<"Reading MOST roughness file at level " << lev << " : " << fname << std::endl;
            std::ifstream file(fname);
            if (!file.is_open()) {
                Abort("Could not open the MOST roughness file \"" + fname + "\" given as "
                      "erf.most.roughness_file_name -- please check the file name in the inputs file");
            }
            h_z0 = read_roughness_file(file, fname, m_geom[lev], lev);
        }

        // Broadcast the whole domain to every rank
        int ioproc = ParallelDescriptor::IOProcessorNumber();
        const Box& dom = m_geom[lev].Domain();
        const int nx = dom.length(0);
        const int nvalues = nx * dom.length(1);
        h_z0.resize(nvalues);
        ParallelDescriptor::Bcast(h_z0.data(), nvalues, ioproc);

        // Copy data to the GPU
        Gpu::DeviceVector<Real> d_z0(nvalues);
        Gpu::copy(Gpu::hostToDevice, h_z0.begin(), h_z0.end(), d_z0.begin());
        const Real* z0p = d_z0.data();

        // Each rank populates its z_0[lev] MultiFab.
        const int klo = dom.smallEnd(2);
        const int ilo = dom.smallEnd(0), ihi = dom.bigEnd(0);
        const int jlo = dom.smallEnd(1), jhi = dom.bigEnd(1);
        for (MFIter mfi(z_0[lev]); mfi.isValid(); ++mfi)
        {
            // EB roughness extends through the entire FAB, including vertical ghosts.
            // The shared domain lookup gives overlapping FAB ghosts identical values.
            Box gtbx = is_eb ? mfi.fabbox() : mfi.growntilebox();

            if (!is_eb && gtbx.smallEnd(2) != klo) { continue; }

            Array4<Real> const& z0_arr = z_0[lev].array(mfi);
            ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // Clip indices for ghost-cells
                const int ii = amrex::Clamp(i,ilo,ihi) - ilo;
                const int jj = amrex::Clamp(j,jlo,jhi) - jlo;
                z0_arr(i,j,(is_eb ? k : klo)) = z0p[ii + jj*nx];
            });
        } // mfi
        Gpu::streamSynchronize(); // d_z0 is freed here
    } else {
        AMREX_ALWAYS_ASSERT(lev > 0);

        Print()<<"Interpolating MOST roughness at level " << lev << std::endl;

        // Create a BC mapper that uses FOEXTRAP at domain bndry
        Vector<int> bc_lo(3,ERFBCType::foextrap);
        Vector<int> bc_hi(3,ERFBCType::foextrap);
        Vector<BCRec> bcr; bcr.push_back(BCRec(bc_lo.data(),bc_hi.data()));

        // Create ref ratio
        IntVect ratio;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            ratio[idim] = m_geom[lev].Domain().length(idim) / m_geom[0].Domain().length(idim);
        }
        // Non-EB roughness is a single surface slab at klo on both levels, so map it
        // horizontally only; a z ratio would pull unfilled cells above the slab into the
        // coarse patch and its z slopes.
        if (!is_eb) { ratio[2] = 1; }

        // With erf.noahmp_land_from_level0 a finer level keeps its roughness, while level 0's
        // follows its land model: take the file's own values, or a level remade during the run
        // would get another roughness than it had
        const MultiFab& z0_crse = m_z0_file.ok() ? m_z0_file : z_0[0];

        // Interpolate from the coarsest grid. InterpFromCoarseLevel copies z_0[0] onto
        // coarse patches laid out like the fine boxes and fills the physical ghosts; a raw
        // MFInterpolater::interp call would need z_0[0] to share z_0[lev]'s box ownership,
        // which it does not.
        MFInterpolater* interp = &mf_cell_cons_interp;
        GpuBndryFuncFab<FabFillNoOp> bndry_func(FabFillNoOp{});
        PhysBCFunct<GpuBndryFuncFab<FabFillNoOp>>
            cbc(m_geom[0], bcr, bndry_func), fbc(m_geom[lev], bcr, bndry_func);
        InterpFromCoarseLevel(z_0[lev], z_0[lev].nGrowVect(), Real(0.0),
                             z0_crse, 0, 0, 1, m_geom[0], m_geom[lev],
                             cbc, 0, fbc, 0, ratio, interp, bcr, 0);
    }

    // The file is written only to the boxes that touch the surface; the copies of the boxes
    // above it (a grid split in z) are read too (ComputeTurbulentViscosity), and update_fluxes
    // does not fill a roughness that is never rewritten, so fill them here once
    if (m_terrain_type == TerrainType::EB || m_face.coordDir() == 2) {
        fill_planar_boundary(lev, z_0[lev]);
    }

    if (lev == 0 && m_fine_levels_own_drag) {
        m_z0_file.define(z_0[0].boxArray(), z_0[0].DistributionMap(), 1, z_0[0].nGrowVect());
        MultiFab::Copy(m_z0_file, z_0[0], 0, 0, 1, z_0[0].nGrowVect());
    }
}

/**
 * Reads columns of data from a text file, returning each column in a vector.
 *
 * @param[in] fname       path to text file
 * @param[in] skip_nlines number of lines to skip before reading data (e.g, header lines)
 * @return Vector containing each column in the file as a vector
 */
amrex::Vector<amrex::Vector<amrex::Real>>
SurfaceLayer::read_cols (const std::string &fname, const int skip_nlines)
{
    std::ifstream ifs(fname);
    if (!ifs.is_open())
    {
        amrex::Error("Error opening input file " + fname);
    }

    amrex::Vector<amrex::Vector<amrex::Real>> col_data;
    std::string line;
    int nlines = 0;
    int ncols = -1;

    const auto print_err = [](const std::string &err_fname, int lineno, int cols, int expected_cols) {
        amrex::Error("Error reading file '" + err_fname + "': expected line " +
                     std::to_string(lineno) + " to have " + std::to_string(expected_cols) +
                     " columns, but got " + std::to_string(cols));
    };

    while (std::getline(ifs, line))
    {
        nlines++;
        if (nlines <= skip_nlines) continue;
        if (line.empty()) continue;

        std::istringstream iss(line);

        amrex::Real tmp;
        // Get the number of columns in the file
        if (ncols == -1) {
            int j = 0;
            while (iss >> tmp) {
                col_data.push_back(amrex::Vector<amrex::Real>());
                j+= 1;
            }

            ncols = j;
            iss = std::istringstream(line);
        }

        int j = 0;
        while (iss >> tmp) {
            // verify each line has the same number of columns
            if (j >= ncols) {
                print_err(fname, nlines, j+1, ncols);
            }
            col_data[j].push_back(tmp);
            j+= 1;
        }

        // throw error if there are fewer columns in the line than expected
        if (j != ncols) {
            print_err(fname, nlines, j, ncols);
        }
    }

    ifs.close();

    return col_data;
}
