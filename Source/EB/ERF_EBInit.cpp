/**
 * \file ERF_EBInit.cpp
 *
 * Construction of the embedded boundary (EB) geometry used by ERF, including
 * the terrain, plane, box and sphere implicit functions as well as the
 * STL-based building geometry.
 */

#include "ERF.H"

#include "AMReX_EB2_IF_Box.H"
#include "AMReX_EB2_IF_AllRegular.H"
#include "AMReX_EB2_IF_Sphere.H"
#include "AMReX_EB2_IF_Plane.H"
#include "AMReX_EB2_IF_Union.H"

#include "ERF_EBIFTerrain.H"
#include "ERF_EBIFBuildings.H"

#include <AMReX_ParallelDescriptor.H>

#include <limits>

using namespace amrex;

namespace {

std::pair<int,int>
building_table_range (const Vector<Real>& coordinates, Real lo, Real spacing,
                      int available_lo, int available_hi)
{
    // A one-coordinate table is constant in this direction, so it spans whatever part
    // of the level is available. Otherwise retain one zero-height node around the data.
    if (coordinates.size() == 1) { return {available_lo, available_hi}; }
    const int small = static_cast<int>(std::floor((coordinates.front()-lo)/spacing))-1;
    const int big   = static_cast<int>(std::ceil ((coordinates.back ()-lo)/spacing))+1;
    return {amrex::max(small,available_lo), amrex::min(big,available_hi)};
}

// Piecewise-constant prolongation of a WRF mass-grid surface field onto level lev.
std::unique_ptr<MultiFab>
prolong_surface_field (const MultiFab& coarse, int source_lev, int lev,
                       const BoxArray& fine_ba, const DistributionMapping& fine_dm,
                       const Vector<IntVect>& ratios)
{
    IntVect ratio(1);
    for (int l = source_lev; l < lev; ++l) { ratio *= ratios[l]; }
    BoxArray fine_2d(fine_ba);
    for (int ib = 0; ib < fine_2d.size(); ++ib) {
        fine_2d.set(ib, makeSlab(fine_2d[ib], 2, coarse.boxArray().minimalBox().smallEnd(2)));
    }
    auto fine = std::make_unique<MultiFab>(fine_2d, fine_dm, 1, 1);
    BoxArray cba(fine_2d); cba.coarsen(IntVect(ratio[0], ratio[1], 1));
    MultiFab ctmp(cba, fine_dm, 1, 1);
    // The nodal average below can reach one mass cell beyond a fine valid box. Copy
    // the coarse field's already-filled ghosts as well, including clamped physical
    // boundary values, so prolonged fine ghosts never read uninitialized storage.
    ctmp.ParallelCopy(coarse, 0, 0, 1, IntVect(1,1,0), IntVect(1,1,0));
    for (MFIter mfi(*fine); mfi.isValid(); ++mfi) {
        const auto f = fine->array(mfi);
        const auto c = ctmp.const_array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            f(i,j,k) = c(amrex::coarsen(i,ratio[0]), amrex::coarsen(j,ratio[1]), k);
        });
    }
    return fine;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real
wrf_building_node_height (const Array4<const Real>& h, const Dim3& hlo, const Dim3& hhi,
                          int hk, int i, int j) noexcept
{
    const int i0 = amrex::min(amrex::max(i-1,hlo.x),hhi.x);
    const int i1 = amrex::min(amrex::max(i,  hlo.x),hhi.x);
    const int j0 = amrex::min(amrex::max(j-1,hlo.y),hhi.y);
    const int j1 = amrex::min(amrex::max(j,  hlo.y),hhi.y);
    return Real(0.25) * (h(i0,j0,hk) + h(i1,j0,hk) + h(i0,j1,hk) + h(i1,j1,hk));
}

} // namespace

/**
 * Keep AMReX's implicit coarse/fine interpolation independent of the per-level EB geometry.
 *
 * FillPatchTwoLevels uses the top EB2 index space to construct temporary coarse and fine patch
 * factories.  Deferred fitted-mesh buildings need a distinct index space at every level because
 * their physical heights map through that level's z_phys; none of those spaces contains both
 * domains.  Immersed forcing treats the state as regular across the building and applies the
 * solid through blanking/source terms, so an all-regular multilevel space is the appropriate
 * interpolation description.  It is deliberately pushed last while the actual per-level spaces
 * remain alive for the persistent factories that reference them.
 */
void
ERF::rebuild_fitted_building_fillpatch_index_space ()
{
    if (!defer_fitted_building_eb()) { return; }

    if (fitted_building_fillpatch_index_space != nullptr) {
        EB2::IndexSpace::erase(
            const_cast<EB2::IndexSpace*>(fitted_building_fillpatch_index_space));
        fitted_building_fillpatch_index_space = nullptr;
    }

    auto shop = EB2::makeShop(EB2::AllRegularIF());
    EB2::Build(shop, this->Geom(), 0);
    fitted_building_fillpatch_index_space = &EB2::IndexSpace::top();
}

void
ERF::build_immersed_building_heights (int lev)
{
    if (lev >= static_cast<int>(immersed_building_heights.size())) {
        immersed_building_heights.resize(lev+1);
    }
    auto& out = immersed_building_heights[lev];
    out = std::make_unique<MultiFab>(ba2d[lev], dmap[lev], 1, 0);
    out->setVal(zero);

    ParmParse pp_eb2("eb2");
    std::string geometry = "terrain";
    pp_eb2.query("geometry", geometry);
    if (!building_immersed_forcing_active(lev) || geometry != "terrain") { return; }

    ParmParse pp_erf("erf");
    std::string text_file;
    const bool use_text = pp_erf.query("buildings_file_name", text_file);
    const bool use_wrf_height = solverChoice.init_type == InitType::WRFInput && !use_text;
    if (use_wrf_height) {
        const MultiFab* wrf_height = nullptr;
        int source_lev = lev;
        for (int l = lev; l >= 0 && wrf_height == nullptr; --l) {
            wrf_height = wrf_surface_fields.get(l, WRFSurfaceFields::Field::BuildingHeights);
            if (wrf_height != nullptr) { source_lev = l; }
        }
        if (wrf_height == nullptr) { return; }
        std::unique_ptr<MultiFab> prolonged;
        if (source_lev < lev) {
            prolonged = prolong_surface_field(*wrf_height, source_lev, lev,
                                              grids[lev], dmap[lev], refRatio());
            wrf_height = prolonged.get();
        }
        // WRF heights are cell-centered.  The fitted TerrainIF first averages
        // the four touching mass points to every roof node and then linearly
        // interpolates those nodes.  Store that same resolved AGL height at
        // the mass point used by the radiation ray, rather than the raw WRF
        // field, so the diagnostic and shadow geometry agree with the EB.
        for (MFIter mfi(*out); mfi.isValid(); ++mfi) {
            const auto dst = out->array(mfi);
            const auto h = wrf_height->const_array(mfi);
            const Dim3 hlo = lbound((*wrf_height)[mfi].box());
            const Dim3 hhi = ubound((*wrf_height)[mfi].box());
            const int hk = (*wrf_height)[mfi].box().smallEnd(2);
            const Real zero_local = zero;
            ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                dst(i,j,k) = amrex::max(zero_local, Real(0.25) *
                    (wrf_building_node_height(h,hlo,hhi,hk,i,j) +
                     wrf_building_node_height(h,hlo,hhi,hk,i+1,j) +
                     wrf_building_node_height(h,hlo,hhi,hk,i,j+1) +
                     wrf_building_node_height(h,hlo,hhi,hk,i+1,j+1)));
            });
        }
        return;
    }

    const int k0 = geom[lev].Domain().smallEnd(2);
    BoxArray node_ba = ba2d[lev];
    node_ba.convert(IntVect(1,1,0));
    MultiFab nodal_heights(node_ba, dmap[lev], 1, 0);
    nodal_heights.setVal(zero);
    for (MFIter mfi(nodal_heights); mfi.isValid(); ++mfi) {
        // Each rank initializes only its nodal boxes. OverrideSync below owns
        // shared and periodic seam nodes consistently across the hierarchy.
        prob->init_buildings_surface(geom[lev], nodal_heights[mfi], 0.0,
                                     /*synchronize_periodic_nodes=*/false);
    }
    nodal_heights.OverrideSync(geom[lev].periodicity());
    const Real zero_local = zero;
    for (MFIter mfi(*out); mfi.isValid(); ++mfi) {
        const auto h = nodal_heights.const_array(mfi);
        const auto dst = out->array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            // TerrainIF linearly interpolates nodal heights, hence this is its
            // height at the mass point and is the field ray tracing should use.
            dst(i,j,k) = amrex::max(zero_local, Real(0.25) *
                (h(i,j,k0) + h(i+1,j,k0) + h(i,j+1,k0) + h(i+1,j+1,k0)));
        });
    }
}

// Initialize embedded boundary geometries
void
ERF::initializeEB ()
{
    //
    // Construct the EB data structures and store in a separate class
    //
    std::string geometry ="terrain";
    ParmParse pp_eb2("eb2");
    pp_eb2.queryAdd("geometry", geometry);
#if !USE_FC_FACTORY
    if (solverChoice.buildings_fc_factories_set &&
        solverChoice.buildings_fc_factories &&
        solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
        (solverChoice.terrain_type == TerrainType::StaticFittedMesh ||
         solverChoice.terrain_type == TerrainType::None)) {
        Abort("erf.buildings_fc_factories=true requires USE_FC_FACTORY=1");
    }
#endif
    if ( solverChoice.terrain_type == TerrainType::EB ||
         solverChoice.terrain_type == TerrainType::ImmersedForcing)
    {
        constexpr int ngrow_for_eb = 4;  // This is the default in amrex but we need to explicitly pass it here since
                               // we want to also pass the build_coarse_level_by_coarsening argument
        const bool build_eb_for_multigrid = (solverChoice.terrain_type == TerrainType::EB &&
                                            ((solverChoice.project_initial_velocity[0] == 1) ||
                                            solverChoice.compressibility_type[0] != CompressibilityType::FullyCompressible));
        // Let AMReX build the coarser EB levels supported by the geometry for MLMG.
        const int max_coarsening_level = (build_eb_for_multigrid) ? 100 : 0;
        const bool build_coarse_level_by_coarsening(false);

        // AMReX builds each coarser EB level by coarsening the one above, and stops at the first
        // level it cannot coarsen (a face cut more than once, e.g. a gap between two buildings
        // narrower than the coarse cell), which leaves MLMG with the finest level only.
        // The first erf.eb_required_coarsening_level coarsenings below the finest level are
        // instead required: where coarsening fails, AMReX builds that level from the implicit
        // function at the coarse resolution (build_coarse_level_by_coarsening is false), so
        // MLMG has those levels; eb2.cover_multiple_cuts = 1 lets it cover the cells it would
        // cut more than once. Only the multigrid hierarchy sees these levels.
        int eb_required_coarsening_level = 0;
        ParmParse pp_erf_eb("erf");
        pp_erf_eb.queryAdd("eb_required_coarsening_level", eb_required_coarsening_level);
        if (eb_required_coarsening_level < 0) {
            Abort("erf.eb_required_coarsening_level must be >= 0");
        }
        const int required_coarsening_level = max_level + eb_required_coarsening_level;

        // Define GeometryShop using the implicit function
        if (geometry == "terrain") {
            // Query building STL parameters upfront
            //
            // Note these live under the "erf" prefix, not "eb2", because "eb2" is amrex's own
            // namespace and amrex already reads eb2.stl_* for its own eb2.geometry = stl path.
            ParmParse pp_erf("erf");
            std::string buildings_stl_file;
            bool has_buildings_stl = pp_erf.query("buildings_stl_file", buildings_stl_file);

            Real stl_scale = 1.0;
            Array<Real,3> stl_center = {zero, zero, zero};
            int stl_reverse_normal = 0;

            if (has_buildings_stl) {
                pp_erf.query("buildings_stl_scale", stl_scale);
                pp_erf.query("buildings_stl_center", stl_center);
                pp_erf.query("buildings_stl_reverse_normal", stl_reverse_normal);
            }

            // Decide whether the terrain surface is part of the implicit function.  By default
            // we include it whenever the user has specified terrain by any of the means that
            // init_terrain_surface understands -- not just erf.terrain_file_name -- but the
            // user may also state the choice outright with erf.buildings_only.
            bool buildings_only = (has_buildings_stl && !prob->terrain_is_specified());

            bool buildings_only_in = false;
            if (pp_erf.query("buildings_only", buildings_only_in)) {
                if (buildings_only_in && !has_buildings_stl) {
                    Abort("erf.buildings_only is true but no erf.buildings_stl_file was given");
                }
                buildings_only = buildings_only_in;
            }

            // Determine geometry mode and log configuration
            std::string mode_description;
            if (buildings_only) {
                mode_description = "Buildings-only mode (no terrain)";
            } else if (has_buildings_stl) {
                mode_description = "Terrain + 3D buildings";
            } else {
                mode_description = "Terrain-only mode (no buildings)";
            }

            Print() << "Building EB geometry: " << mode_description << "\n";
            if (has_buildings_stl) {
                Print() << "  STL file: " << buildings_stl_file << "\n";
                Print() << "  STL scale: " << stl_scale << "\n";
                Print() << "  STL center: " << stl_center[0] << " " << stl_center[1] << " " << stl_center[2] << "\n";
                Print() << "  Reverse normals: " << stl_reverse_normal << "\n";
            }

            // Lambda to build EB geometry from shop
            auto build_eb = [&](auto const& gshop) {
                if (build_eb_for_multigrid) {
                    EB2::Build(gshop, geom[max_level], required_coarsening_level, max_coarsening_level,
                                ngrow_for_eb, build_coarse_level_by_coarsening);
                } else {
                    EB2::Build(gshop, this->Geom(), ngrow_for_eb);
                }
#if USE_FC_FACTORY
                // Build while the terrain/building data referenced by gshop are alive.
                if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
            };

            // Build the appropriate implicit function and geometry
            if (buildings_only) {
                // Buildings-only
                BuildingsIF buildings_if(buildings_stl_file, stl_scale, stl_center,
                                        stl_reverse_normal, geom[max_level]);
                auto gshop = EB2::makeShop(buildings_if.getIF());
                build_eb(gshop);

            } else {
                // Load terrain (from file or custom init_my_custom_terrain)
                Box terrain_bx(surroundingNodes(geom[max_level].Domain()));
                terrain_bx.grow(3);
                FArrayBox terrain_fab(makeSlab(terrain_bx,2,0),1);
                double dummy_time = 0.0;
                prob->init_terrain_surface(geom[max_level], terrain_fab, dummy_time);
                TerrainIF terrain_if(terrain_fab, geom[max_level], stretched_dz_d[max_level],
                                     /*a_periodic_wrap=*/true);

                if (has_buildings_stl) {
                    // Terrain + Buildings
                    BuildingsIF buildings_if(buildings_stl_file, stl_scale, stl_center,
                                            stl_reverse_normal, geom[max_level]);
                    auto combined_if = EB2::makeUnion(terrain_if, buildings_if.getIF());
                    auto gshop = EB2::makeShop(combined_if);
                    build_eb(gshop);
                } else {
                    // Terrain-only
                    auto gshop = EB2::makeShop(terrain_if);
                    build_eb(gshop);
                }
            }

            Print() << "EB geometry built successfully: " << mode_description << ".\n";
        } else if (geometry == "plane") {
            RealArray plane_point{zero, zero, zero};
            RealArray plane_normal{zero, zero, -one}; // pointing into the solid region
            pp_eb2.queryAdd("plane_point", plane_point);
            pp_eb2.queryAdd("plane_normal", plane_normal);
            EB2::PlaneIF implicit_fun(plane_point, plane_normal, true);
            auto gshop = EB2::makeShop(implicit_fun);
            if (build_eb_for_multigrid) {
                EB2::Build(gshop, geom[max_level], required_coarsening_level, max_coarsening_level,
                            ngrow_for_eb, build_coarse_level_by_coarsening);
            } else {
                EB2::Build(gshop, this->Geom(), ngrow_for_eb);
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "box") {
            RealArray box_lo{zero, zero, zero};
            RealArray box_hi{zero, zero, zero};
            pp_eb2.queryAdd("box_lo", box_lo);
            pp_eb2.queryAdd("box_hi", box_hi);
            EB2::BoxIF implicit_fun(box_lo, box_hi, false);
            auto gshop = EB2::makeShop(implicit_fun);
            if (build_eb_for_multigrid) {
                EB2::Build(gshop, geom[max_level], required_coarsening_level, max_coarsening_level,
                            ngrow_for_eb, build_coarse_level_by_coarsening);
            } else {
                EB2::Build(gshop, this->Geom(), ngrow_for_eb);
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "sphere") {
            auto ProbLoArr = geom[max_level].ProbLoArray();
            auto ProbHiArr = geom[max_level].ProbHiArray();
            const Real xcen = myhalf * (ProbLoArr[0] + ProbHiArr[0]);
            const Real ycen = myhalf * (ProbLoArr[1] + ProbHiArr[1]);
            RealArray sphere_center = {xcen, ycen, zero};
            EB2::SphereIF implicit_fun(myhalf, sphere_center, false);
            auto gshop = EB2::makeShop(implicit_fun);
            if (build_eb_for_multigrid) {
                EB2::Build(gshop, geom[max_level], required_coarsening_level, max_coarsening_level,
                            ngrow_for_eb, build_coarse_level_by_coarsening);
            } else {
                EB2::Build(gshop, this->Geom(), ngrow_for_eb);
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        }
    }

    if ( solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
        constexpr int ngrow_for_eb = 4;
        Print() << "Building EB factories: "
                << (use_native_fc_factories() ? "native face-centered" : "cell-centered")
                << "\n";
        if (geometry == "terrain") {
            if (defer_fitted_building_eb()) {
                Print() << "Building EB geometry: deferred until level z_phys is available\n";
                return;
            }
            Box full_buildings_bx(surroundingNodes(geom[max_level].Domain()));
            full_buildings_bx.grow(3);
            FArrayBox buildings_fab(makeSlab(full_buildings_bx,2,0),1);
            double dummy_time = 0.0;
            prob->init_buildings_surface(geom[max_level], buildings_fab, dummy_time);
            // This slab covers the whole domain, so zero heights stay on the bottom face.
            // Moving exact zeros below the domain is asymmetric here: the table is sampled
            // 1e-3 m past each node, which leaves a small positive height on the nodes
            // just past a building's low sides but exactly zero past its high sides.
            TerrainIF implicit_fun(buildings_fab, geom[max_level], stretched_dz_d[max_level],
                                   /*a_periodic_wrap=*/false,
                                   /*a_zero_outside_data=*/false,
                                   /*a_height_is_computational=*/false,
                                   /*a_zero_height_is_regular=*/false);
            auto gshop = EB2::makeShop(implicit_fun);
            EB2::Build(gshop, this->Geom(), ngrow_for_eb);
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "plane") {
            amrex::Abort("plane geometry is not supported with ImmersedForcing for buildings");
        } else if (geometry == "box") {
            RealArray box_lo{zero, zero, zero};
            RealArray box_hi{zero, zero, zero};
            pp_eb2.queryAdd("box_lo", box_lo);
            pp_eb2.queryAdd("box_hi", box_hi);
            EB2::BoxIF implicit_fun(box_lo, box_hi, false);
            auto gshop = EB2::makeShop(implicit_fun);
            EB2::Build(gshop, this->Geom(), ngrow_for_eb);
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "sphere") {
            amrex::Abort("sphere geometry is not supported with ImmersedForcing for buildings");
        }
    }

    if (!EB2::IndexSpace::empty()) {
        for (int lev = 0; lev <= max_level; ++lev) {
            eb_index_space[lev] = &EB2::IndexSpace::top();
        }
    }
}

/**
 * Build immersed-building EB geometry after a level's mapped nodal heights exist.
 * Physical AGL building heights are inverted through each z_phys column into computational z;
 * the resulting compact two-dimensional roof is what EB2 evaluates.
 */
void
ERF::build_fitted_building_eb (int lev)
{
    if (!defer_fitted_building_eb()) { return; }
    AMREX_ALWAYS_ASSERT(z_phys_nd[lev] != nullptr);

    // A previous life of this level (regrid) may own another mapped index space.
    eb[lev]->clear_factories();
    if (eb_index_space[lev] != nullptr) {
        EB2::IndexSpace::erase(const_cast<EB2::IndexSpace*>(eb_index_space[lev]));
        eb_index_space[lev] = nullptr;
        mapped_building_roof[lev].reset();
    }

    constexpr int ngrow_for_eb = 4;
    const bool active = building_immersed_forcing_active(lev);

    ParmParse pp_erf("erf");
    std::string text_file;
    const bool use_text = pp_erf.query("buildings_file_name", text_file);

    // WRF source at this level, or the closest coarser supplied WRF source for a fileless
    // or variable-less finer level. Piecewise-constant prolongation keeps building edges sharp.
    // Every other fitted-mesh path, including an explicit text file with WRFInput, continues
    // to obtain its heights through the problem's existing init_buildings_surface hook.
    const bool use_wrf_height = solverChoice.init_type == InitType::WRFInput && !use_text;
    const MultiFab* wrf_height = nullptr;
    int source_lev = lev;
    std::unique_ptr<MultiFab> prolonged_height;
    if (use_wrf_height) {
        for (int l = lev; l >= 0 && wrf_height == nullptr; --l) {
            wrf_height = wrf_surface_fields.get(l, WRFSurfaceFields::Field::BuildingHeights);
            if (wrf_height != nullptr) { source_lev = l; }
        }
        if (wrf_height != nullptr && source_lev < lev) {
            prolonged_height = prolong_surface_field(*wrf_height, source_lev, lev,
                                                      grids[lev], dmap[lev], refRatio());
            wrf_height = prolonged_height.get();
        }
    }

    if (!active || (use_wrf_height && wrf_height == nullptr)) {
        if (active) {
            Abort("Immersed buildings are active at level " + std::to_string(lev) +
                  ", but neither erf.buildings_file_name nor building_heights in this or a "
                  "coarser eligible wrfinput file supplies their heights");
        }
        auto shop = EB2::makeShop(EB2::AllRegularIF());
        EB2::Build(shop, geom[lev], 0, 0, ngrow_for_eb, false);
#if USE_FC_FACTORY
        if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        eb_index_space[lev] = &EB2::IndexSpace::top();
    } else {
        Box roof_box = surroundingNodes(grids[lev].minimalBox());
        roof_box.grow(1);
        Box allowed = surroundingNodes(geom[lev].Domain()); allowed.grow(3);
        roof_box &= allowed;
        roof_box.makeSlab(2, geom[lev].Domain().smallEnd(2));

        // Keep explicit text and WRF sources cropped to their building footprints.
        // A problem initializer may prescribe a height anywhere on this level, so it
        // retains the full level footprint below.
        if (use_text) {
            // The table lives in ReadHeightTable's cache. Named arguments, not temporaries,
            // keep GCC 13's -Wdangling-reference from taking the reference for one into them.
            const auto prob_lo = geom[lev].ProbLoArray();
            const auto prob_hi = geom[lev].ProbHiArray();
            const amrex::Array<bool,2> periodic{false, false};
            const auto& table = erf_terrain_file::ReadHeightTable(
                text_file, false, prob_lo, prob_hi,
                /*require_domain_coverage=*/false, periodic);
            const auto dx = geom[lev].CellSizeArray();
            const auto xr = building_table_range(table.x, prob_lo[0], dx[0],
                                                 roof_box.smallEnd(0), roof_box.bigEnd(0));
            const auto yr = building_table_range(table.y, prob_lo[1], dx[1],
                                                 roof_box.smallEnd(1), roof_box.bigEnd(1));
            if (xr.first <= xr.second && yr.first <= yr.second) {
                roof_box.setSmall(0, xr.first); roof_box.setBig(0, xr.second);
                roof_box.setSmall(1, yr.first); roof_box.setBig(1, yr.second);
            } else {
                // This level does not touch the table. A single zero-height node plus
                // TerrainIF's zero-outside behavior represents an all-regular level.
                const IntVect p(grids[lev].minimalBox().smallEnd(0),
                                grids[lev].minimalBox().smallEnd(1),
                                geom[lev].Domain().smallEnd(2));
                roof_box = Box(p, p);
            }
        } else if (use_wrf_height) {
            // The WRF field itself follows this level's distributed grids.  TerrainIF holds
            // one compact slab, however, so retain only the footprint of its nonzero building
            // cells (and one zero-height nodal ring around it), not the bounding box of every
            // fine grid.  The latter can be enormous for scattered AMR patches and is otherwise
            // replicated in managed memory on every rank below.
            const int sentinel_lo = std::numeric_limits<int>::max();
            const int sentinel_hi = std::numeric_limits<int>::lowest();
            Gpu::DeviceScalar<int> d_ilo(sentinel_lo), d_ihi(sentinel_hi);
            Gpu::DeviceScalar<int> d_jlo(sentinel_lo), d_jhi(sentinel_hi);
            int* const ilo = d_ilo.dataPtr();
            int* const ihi = d_ihi.dataPtr();
            int* const jlo = d_jlo.dataPtr();
            int* const jhi = d_jhi.dataPtr();
            for (MFIter mfi(*wrf_height); mfi.isValid(); ++mfi) {
                const auto h = wrf_height->const_array(mfi);
                ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    if (h(i,j,k) > zero) {
                        Gpu::Atomic::Min(ilo, i); Gpu::Atomic::Max(ihi, i);
                        Gpu::Atomic::Min(jlo, j); Gpu::Atomic::Max(jhi, j);
                    }
                });
            }
            Gpu::streamSynchronize();
            int i_lo = d_ilo.dataValue(), i_hi = d_ihi.dataValue();
            int j_lo = d_jlo.dataValue(), j_hi = d_jhi.dataValue();
            ParallelDescriptor::ReduceIntMin(i_lo); ParallelDescriptor::ReduceIntMax(i_hi);
            ParallelDescriptor::ReduceIntMin(j_lo); ParallelDescriptor::ReduceIntMax(j_hi);
            if (i_lo <= i_hi && j_lo <= j_hi) {
                roof_box.setSmall(0, amrex::max(roof_box.smallEnd(0), i_lo-1));
                roof_box.setBig  (0, amrex::min(roof_box.bigEnd(0),   i_hi+2));
                roof_box.setSmall(1, amrex::max(roof_box.smallEnd(1), j_lo-1));
                roof_box.setBig  (1, amrex::min(roof_box.bigEnd(1),   j_hi+2));
            } else {
                // A valid all-zero WRF field describes no buildings.  One zero node is
                // sufficient for TerrainIF's zero-outside-data representation.
                const IntVect p(grids[lev].minimalBox().smallEnd(0),
                                grids[lev].minimalBox().smallEnd(1),
                                geom[lev].Domain().smallEnd(2));
                roof_box = Box(p, p);
            }
        }

        // Problem/text heights are evaluated directly at this level's nodes. WRF values remain
        // on the mass grid and are averaged over the cells touching each node below.
        std::unique_ptr<FArrayBox> problem_height;
        if (!use_wrf_height) {
            problem_height = std::make_unique<FArrayBox>(roof_box, 1);
            prob->init_buildings_surface(geom[lev], *problem_height, 0.0);
        }

        mapped_building_roof[lev] =
            std::make_unique<FArrayBox>(roof_box, 1, The_Managed_Arena());
        const Real missing = -std::numeric_limits<Real>::max();
        mapped_building_roof[lev]->setVal<RunOn::Device>(missing);
        // The physical roof target is assembled from the bottom FAB, then every vertically
        // split z_phys FAB gets a chance to locate it.  Keep it separate from the mapped roof:
        // the latter is filled only by the FAB that brackets the target and is reduced below.
        // Component 1 holds the highest available mapped node in the column, used when a
        // building continues above a partial-depth refined level.
        FArrayBox roof_target(roof_box, 2, The_Managed_Arena());
        roof_target.setVal<RunOn::Device>(missing);
        const auto roof = mapped_building_roof[lev]->array();
        const auto target_roof = roof_target.array();
        const auto problem_h = problem_height ? problem_height->const_array() : Array4<const Real>{};
        const Box hdom = wrf_height ? wrf_height->boxArray().minimalBox() : Box();
        const int h_k = wrf_height ? hdom.smallEnd(2) : 0;
        const int dom_klo = geom[lev].Domain().smallEnd(2);
        const Real comp_lo = geom[lev].ProbLo(2);
        const Real comp_dz = geom[lev].CellSize(2);

        // Each building height is AGL, so form its physical target from the mapped ground
        // height.  Only the FAB at the bottom of a column can do this; the resulting targets
        // are shared among ranks before the full-column search below.
        for (MFIter mfi(*z_phys_nd[lev]); mfi.isValid(); ++mfi) {
            Box nbx = mfi.validbox() & surroundingNodes(grids[lev].minimalBox()) & roof_box;
            if (nbx.isEmpty() || !mfi.validbox().contains(IntVect(nbx.smallEnd(0),
                                                                  nbx.smallEnd(1),dom_klo))) {
                continue;
            }
            nbx.makeSlab(2, dom_klo);
            const auto z = z_phys_nd[lev]->const_array(mfi);
            const auto h = wrf_height ? wrf_height->const_array(mfi) : Array4<const Real>{};
            const Dim3 hlo = wrf_height ? lbound((*wrf_height)[mfi].box()) : Dim3{};
            const Dim3 hhi = wrf_height ? ubound((*wrf_height)[mfi].box()) : Dim3{};

            ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                Real bh = zero;
                if (!use_wrf_height) {
                    bh = problem_h(i,j,dom_klo);
                } else {
                    const int i0 = amrex::min(amrex::max(i-1,hlo.x),hhi.x);
                    const int i1 = amrex::min(amrex::max(i,  hlo.x),hhi.x);
                    const int j0 = amrex::min(amrex::max(j-1,hlo.y),hhi.y);
                    const int j1 = amrex::min(amrex::max(j,  hlo.y),hhi.y);
                    bh = Real(0.25) * (h(i0,j0,h_k) + h(i1,j0,h_k) +
                                       h(i0,j1,h_k) + h(i1,j1,h_k));
                }
                if (bh > zero) { target_roof(i,j,dom_klo,0) = z(i,j,dom_klo) + bh; }
            });
        }
        Gpu::streamSynchronize();
        ParallelAllReduce::Max(roof_target.dataPtr(), roof_target.size(),
                               ParallelContext::CommunicatorAll());

        // A level may be a cuboid below the coarse domain top, but its grids may also be split
        // into several FABs in z. Search every available vertical segment instead of clamping a
        // roof to the top of the bottom FAB.
        for (MFIter mfi(*z_phys_nd[lev]); mfi.isValid(); ++mfi) {
            Box search_bx = roof_box;
            search_bx.setSmall(2, mfi.validbox().smallEnd(2));
            search_bx.setBig  (2, mfi.validbox().bigEnd(2));
            Box nbx = mfi.validbox() & search_bx;
            if (nbx.isEmpty()) { continue; }
            const int k_lo = nbx.smallEnd(2);
            const int k_hi = nbx.bigEnd(2);
            if (k_lo >= k_hi) { continue; }
            nbx.makeSlab(2, k_lo);
            const auto z = z_phys_nd[lev]->const_array(mfi);
            ParallelFor(nbx, [=,zero_d=zero,one_d=one] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                const Real target = target_roof(i,j,dom_klo,0);
                if (target == missing) { return; }
                const Real column_top = comp_lo + Real(k_hi-dom_klo)*comp_dz;
                target_roof(i,j,dom_klo,1) =
                    amrex::max(target_roof(i,j,dom_klo,1), column_top);
                for (int k = k_lo; k < k_hi; ++k) {
                    const Real z0 = z(i,j,k);
                    const Real z1 = z(i,j,k+1);
                    if (target >= z0 && target <= z1) {
                        const Real f = (z1 > z0) ?
                            amrex::Clamp((target-z0)/(z1-z0),zero_d,one_d) : zero_d;
                        roof(i,j,dom_klo) =
                            comp_lo + (Real(k-dom_klo)+f)*comp_dz;
                        break;
                    }
                }
            });
        }
        Gpu::streamSynchronize();
        ParallelAllReduce::Max(roof_target.dataPtr(), roof_target.size(),
                               ParallelContext::CommunicatorAll());
        ParallelAllReduce::Max(mapped_building_roof[lev]->dataPtr(),
                               mapped_building_roof[lev]->size(),
                               ParallelContext::CommunicatorAll());
        ParallelFor(roof_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (roof(i,j,k) == missing) {
                // A partial-depth fine cuboid does not need to contain a building's actual
                // roof.  Keep its available column solid to its highest node; a coarser level
                // that reaches higher maps and represents the remaining part of the building.
                roof(i,j,k) = target_roof(i,j,k,0) == missing ? comp_lo :
                              target_roof(i,j,k,1);
            }
        });
        Gpu::streamSynchronize();

        TerrainIF mapped_if(*mapped_building_roof[lev], geom[lev], stretched_dz_d[lev],
                            geom[lev].isAnyPeriodic(), true, true, true);
        auto shop = EB2::makeShop(mapped_if);
        EB2::Build(shop, geom[lev], 0, 0, ngrow_for_eb, false);
#if USE_FC_FACTORY
        if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        eb_index_space[lev] = &EB2::IndexSpace::top();
        Print() << "Mapped building roof at level " << lev << " from "
                << (!use_wrf_height ?
                    (use_text ? "erf.buildings_file_name" : "the problem building initializer") :
                    (source_lev == lev ? "this level's building_heights" :
                     "level " + std::to_string(source_lev) + " building_heights"))
                << " through z_phys on " << roof_box.length(0) << " x "
                << roof_box.length(1) << " nodes\n";
    }

    const EB2::Level& eb_level = eb_index_space[lev]->getLevel(geom[lev]);
    if (use_native_fc_factories()) {
        eb[lev]->make_all_factories(lev, geom[lev], grids[lev], dmap[lev], eb_level);
    } else {
        eb[lev]->make_cc_factory(lev, geom[lev], grids[lev], dmap[lev], eb_level);
    }

    // The build above left this level's one-domain space on top. Restore the multilevel
    // all-regular interpolation space before any AMReX coarse/fine fill is attempted.
    rebuild_fitted_building_fillpatch_index_space();
}
