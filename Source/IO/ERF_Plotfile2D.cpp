/**
 * \file ERF_Plotfile2D.cpp
 */
#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_Container.H"
#include "ERF_Plotfile2DCatalog.H"
#include "ERF_SurfaceMoisture.H"
#include "ERF_Plotfile2DFill.H"
#include "ERF_Plotfile2DMetadata.H"
#include "ERF_Plotfile2DInterpolator.H"
#include "ERF_Plotfile2DPrecip.H"
#include "ERF_Plotfile2DWaterPath.H"
#include "ERF_Plotfile2DCloudOptics.H"
#include "ERF_Plotfile2DCloudyPBL.H"
#include "ERF_NCPlotFile.H"
#include "ERF_NoahMPGitHash.H"
#include "ERF_Plotfile2DUtils.H"
#include "Diagnostics/ERF_NearSurfaceDiagnostics.H"
#include "ERF_EpochTime.H"
#include "ERF_LatLonMap.H"
#include "ERF_PlanarBoundary.H"
#include "ERF_SrcHeaders.H"
#include "ERF_StormDiagnostics.H"
#include "ERF_SurfacePressure.H"
#include "ERF_SurfaceTemperature.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_Utils.H"
#include <AMReX_buildInfo.H>
#include "Diagnostics/ERF_SeaLevelPressure.H"

using namespace amrex;

namespace
{

// ERF's 2D plotfile path is intentionally an output assembly layer: it
// validates the requested names, assembles the slab geometry, fills existing
// diagnostics, and dispatches to AMReX or NetCDF output. Nontrivial science
// diagnostics should live in dedicated modules and be called from here.
// The assembly path should stay explicit about three diagnostic shapes:
// surface/single-level fields, column reductions, and future interpolated
// horizontal surfaces.
// Keep the fill order below synchronized with plotfile2d::diagnostic_catalog()
// until the fill blocks move into dedicated diagnostic modules.

std::string make_2d_plotfile_name (int which,
                                   int plot_step,
                                   const std::string& plot2d_file_1,
                                   const std::string& plot2d_file_2,
                                   int file_name_digits)
{
    if (which == 1) {
        return Concatenate(plot2d_file_1, plot_step, file_name_digits);
    }

    if (which == 2) {
        return Concatenate(plot2d_file_2, plot_step, file_name_digits);
    }

    Abort(plotfile2d::format_invalid_2d_stream_error(which));
    return {};
}

bool is_land_surface_diagnostic (const plotfile2d::DiagnosticDescriptor* descriptor) noexcept
{
    return descriptor && descriptor->category == plotfile2d::DiagnosticCategory::LandSurface;
}

// The unified 2 m fields: Noah-MP's native 2 m fields when present, otherwise
//    the surface layer's MOST profile, otherwise -999
bool is_near_surface_diagnostic (const plotfile2d::DiagnosticDescriptor* descriptor) noexcept
{
    return descriptor && descriptor->category == plotfile2d::DiagnosticCategory::NearSurface;
}

Vector<Geometry> make_2d_plot_geometries (const Vector<Geometry>& geom,
                                          int finest_level)
{
    Vector<Geometry> my_geom(finest_level+1);

    Array<int,AMREX_SPACEDIM> is_per;
    is_per[0] = 0;
    is_per[1] = 0;
    is_per[2] = 0;
    if (geom[0].isPeriodic(0)) { is_per[0] = 1; }
    if (geom[0].isPeriodic(1)) { is_per[1] = 1; }

    int coord_sys = 0;

    for (int lev = 0; lev <= finest_level; ++lev)
    {
        Box slab = makeSlab(geom[lev].Domain(), 2, 0);
        auto const slab_lo = lbound(slab);
        auto const slab_hi = ubound(slab);

        // The 2D slab uses the same horizontal geometry as the 3D domain but
        // collapses the vertical interval to the single slab that is written.
        Real dz = geom[lev].CellSize(2);
        RealBox rb = geom[lev].ProbDomain();
        rb.setLo(2,  slab_lo.z   * dz);
        rb.setHi(2, (slab_hi.z+1) * dz);
        my_geom[lev].define(slab, rb, coord_sys, is_per);
    }

    return my_geom;
}

void warn_for_unavailable_2d_plot_vars (const std::string& parameter_name,
                                        const Vector<std::string>& unavailable_names,
                                        const Vector<std::string>& available_names)
{
    if (unavailable_names.empty() || !ParallelDescriptor::IOProcessor()) {
        return;
    }

    for (const auto& name : unavailable_names) {
        Warning(plotfile2d::format_unavailable_2d_plot_var_warning(parameter_name, name, available_names));
    }
}

} // namespace
void
ERF::setPlotVariables2D (const std::string& pp_plot_var_names, Vector<std::string>& plot_var_names)
{
    ParmParse pp(pp_prefix);

    if (!pp.contains(pp_plot_var_names.c_str())) {
        //
        // The default is to add none of the variables to the list
        //
        plot_var_names.clear();
        return;
    }

    Vector<std::string> requested_plot_names;
    std::string nm;
    const int nPltVars = pp.countval(pp_plot_var_names.c_str());
    for (int i = 0; i < nPltVars; ++i) {
        pp.get(pp_plot_var_names.c_str(), nm, i);
        requested_plot_names.push_back(nm);
    }

    const bool has_surface_layer =
        (phys_bc_type[Orientation::zlo()] == ERF_BC::surface_layer) || use_eb_surface_layer();
    const auto active_lsm_names = lsm.Get_DataNames();
    const auto available_names = plotfile2d::available_diagnostic_names(solverChoice,
                                                                         has_surface_layer,
                                                                         active_lsm_names);

    // Keep the canonical built-in 2D ordering so the plotfile component layout
    // stays stable even if the input request order changes.
    const auto selection = plotfile2d::select_requested_plot_variables(requested_plot_names,
                                                                        available_names);
    plot_var_names = selection.accepted;

    // Unknown 2D names are skipped rather than aborting because the 2D plot
    // list is intentionally user-configurable and may include names that are not
    // compiled into a given build. The warning is still explicit so the user
    // can correct the input deck.
    warn_for_unavailable_2d_plot_vars(plotfile2d::format_plot2d_parameter_name(pp_prefix, pp_plot_var_names),
                                      selection.unavailable, available_names);
}

//
// The conservative surface heat and moisture fluxes (z faces; the surface is the
// domain's lowest k) applied to level lev: the SFS fluxes, or native SHOC's
// snapshots of them where SHOC consumed and cleared those. nullptr where a field
// does not exist (the moisture flux without a moisture model, both without
// diffusion or a closure).
//
// Native SHOC state_update clears the host SFS arrays after consuming them. Use
// SHOC's preserved snapshots only for flux components whose corresponding host
// SFS field existed; otherwise keep the source null so the 2D writer emits the
// documented -999 missing value.
//
// The sensible_heat_flux/latent_heat_flux outputs and the two-stream surface
// energy balance (TwoStreamRadiation::advance) both take their fluxes from here,
// so the balance removes from the ground exactly what the outputs report.
//
void
ERF::surface_flux_sources (int lev,
                           const MultiFab*& sens_flux,
                           const MultiFab*& laten_flux) const
{
    sens_flux = SFS_hfx3_lev[lev].get();
    laten_flux = SFS_q1fx3_lev[lev].get();
    const ShocDriver* native_shoc = native_shoc_driver[lev].get();
    const bool native_shoc_owns_scalar_fluxes =
        native_shoc && native_shoc->owns_scalar_surface_fluxes();
    const bool native_shoc_has_consumed_flux_diagnostics =
        native_shoc && native_shoc->has_consumed_surface_flux_diagnostics();
    if (plotfile2d::use_native_shoc_consumed_flux_source(
            native_shoc_owns_scalar_fluxes,
            native_shoc_has_consumed_flux_diagnostics,
            SFS_hfx3_lev[lev] != nullptr)) {
        sens_flux = &native_shoc->consumed_sens_flux_diagnostics();
    }
    if (plotfile2d::use_native_shoc_consumed_flux_source(
            native_shoc_owns_scalar_fluxes,
            native_shoc_has_consumed_flux_diagnostics,
            SFS_q1fx3_lev[lev] != nullptr)) {
        laten_flux = &native_shoc->consumed_laten_flux_diagnostics();
    }
}

//
// Fill one level of a destination MultiFab with the named 2D diagnostics, in
// the order given by output_descriptors.  mf_dst must be laid out on
// ba2d[lev]/dmap[lev] and have ncomp_mf components.
//
// Factored out of Write2DPlotFile so that every consumer of the 2D
// diagnostics -- the plotfile writer and the station sampler -- computes them
// the same way.  Callers that do not want the sampled-level variables pass an
// output_descriptors list with one entry per name in plot_var_names, which
// leaves the sampled-level tail of this routine with nothing to do.
//
void
ERF::FillPlot2DVars (int lev,
                     const Vector<std::string>& plot_var_names,
                     const Vector<std::string>& varnames,
                     const Vector<plotfile2d::Plotfile2DOutputDescriptor>& output_descriptors,
                     MultiFab& mf_dst,
                     int ncomp_mf)
{
    // Make sure getPgivenRTh and getTgivenRandRTh don't fail
    if (check_for_nans) {
        check_for_negative_theta(vars_new[lev][Vars::cons]);
    }

    int mf_comp = 0;

    // Set all components to zero in case they aren't defined below
    mf_dst.setVal(0.0);

    // Expose domain khi and klo at each level
    int klo = geom[lev].Domain().smallEnd(2);
    int khi = geom[lev].Domain().bigEnd(2);

    // The boxes of ba2d[lev] are the footprints of the level's 3D boxes, one for one.  When
    //    some 3D box does not run from the ground to the top of the domain (a BoxArray split
    //    in z, a refined level that does not span the domain in z), several 2D boxes can
    //    cover one column, and the 3D box of some of them does not hold the ground or the top.
    //    The fields read at the ground or the top are then read from copies of that plane laid
    //    out on ba2d[lev], which every 2D box can read, and once every component is filled the
    //    boxes whose 3D box does not reach the ground are given the values of the one that
    //    does (see the end of this routine).  A level whose grids all span the domain in z
    //    reads the fields themselves, as before.
    bool spans_z = true;
    bool starts_at_ground = true;
    for (int ib = 0; ib < static_cast<int>(grids[lev].size()); ++ib) {
        if (grids[lev][ib].smallEnd(2) != klo) {
            starts_at_ground = false;
        }
        if (grids[lev][ib].smallEnd(2) != klo || grids[lev][ib].bigEnd(2) != khi) {
            spans_z = false;
        }
    }
    Vector<std::unique_ptr<MultiFab>> planes;
    // The ground plane of a field on the level's 3D grids; a field on ba2d[lev] (the surface
    //    layer, the land surface) is read as it is
    auto at_ground = [&] (const MultiFab* src) -> const MultiFab* {
        if (spans_z || !src || !src->boxArray().CellEqual(grids[lev])) { return src; }
        planes.push_back(copy_ground_plane(*src, klo));
        return planes.back().get();
    };
    // The plane k = khi+1 (a z ghost cell) of a cell-centered field on the level's 3D grids,
    //    -999 over the columns in which no box reaches the top
    auto above_top = [&] (const MultiFab* src) -> const MultiFab* {
        if (spans_z || !src) { return src; }
        BoxList bl;
        for (int ib = 0; ib < static_cast<int>(grids[lev].size()); ++ib) {
            Box b = grids[lev][ib];
            b.setRange(2, khi+1);
            bl.push_back(b);
        }
        planes.push_back(std::make_unique<MultiFab>(BoxArray(std::move(bl)), dmap[lev], src->nComp(), 0));
        planes.back()->setVal(-999);
        planes.back()->ParallelCopy(*src, 0, 0, src->nComp(), IntVect(0,0,1), IntVect(0));
        return planes.back().get();
    };
    const MultiFab* pblh_source = nullptr;
    const MultiFab* sens_flux_source = nullptr;
    const MultiFab* laten_flux_source = nullptr;
    surface_flux_sources(lev, sens_flux_source, laten_flux_source);
    const MultiFab* shoc_ustar_source = nullptr;
    const MultiFab* shoc_olen_source = nullptr;
    const MultiFab* shoc_wthv_source = nullptr;
    const ShocDriver* native_shoc = native_shoc_driver[lev].get();
    SurfaceLayer* surf_layer = m_SurfaceLayer[Orientation(Direction::z,Orientation::low)].get();
    if (native_shoc && native_shoc->has_native_diagnostics()) {
        pblh_source = &native_shoc->pblh_diagnostics();
    }
    if (native_shoc && native_shoc->has_native_diagnostics()) {
        shoc_ustar_source = &native_shoc->shoc_ustar_diagnostics();
        shoc_olen_source = &native_shoc->shoc_olen_diagnostics();
        shoc_wthv_source = &native_shoc->wthv_sec_diagnostics();
    }
    // pblh should follow the active PBL diagnostic provider. Native SHOC
    // diagnoses its own PBL height in state_update mode; SurfaceLayer
    // remains the fallback for non-SHOC configurations.
    //
    // NOTE: the SurfaceLayer pblh holds only the bogus value it was initialized
    //       with unless erf.most.pblh_calc was set (the default is "none"), so we
    //       leave the source null in that case and emit the missing value.
    // The surface layer's PBL height is set in every column of the level, including the
    //    columns in which no box reaches the ground: a level that does not reach the domain
    //    top takes the coarser level's there (SurfaceLayer::fill_pblh_from_coarser)
    bool pblh_in_every_column = false;
    if (!pblh_source && surf_layer && surf_layer->computes_pblh()) {
        pblh_source = surf_layer->get_pblh(lev);
        pblh_in_every_column = true;
    }
    int pblh_comp = -1;
    pblh_source       = at_ground(pblh_source);
    sens_flux_source  = at_ground(sens_flux_source);
    laten_flux_source = at_ground(laten_flux_source);
    shoc_ustar_source = at_ground(shoc_ustar_source);
    shoc_olen_source  = at_ground(shoc_olen_source);
    shoc_wthv_source  = at_ground(shoc_wthv_source);

    if (containerHasElement(plot_var_names, "z_surf")) {
        const MultiFab* z_ground = at_ground(z_phys_nd[lev].get());
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real>& derdat = mf_dst.array(mfi);
            const Array4<const Real>& z_phys_arr = z_ground->const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
               derdat(i, j, k, mf_comp) = Compute_Z_AtWFace(i, j, 0, z_phys_arr);
            });
        }
        mf_comp++;
    }

    if (containerHasElement(plot_var_names, "building_heights")) {
        const MultiFab* heights = lev < static_cast<int>(immersed_building_heights.size()) ?
                                  immersed_building_heights[lev].get() : nullptr;
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, heights, 0, -999, 0);
        mf_comp++;
    }

    if (containerHasElement(plot_var_names, "landmask")) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real>& derdat = mf_dst.array(mfi);
            const Array4<const int>& lmask_arr = lmask_lev[lev][0]->const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
               derdat(i, j, k, mf_comp) = static_cast<Real>(lmask_arr(i, j, 0));
            });
        }
        mf_comp++;
    }

    if (containerHasElement(plot_var_names, "mapfac")) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const Array4<Real>& derdat = mf_dst.array(mfi);
            const Array4<Real>& mf_m   = mapfac[lev][MapFacType::m_x]->array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
               derdat(i ,j ,k, mf_comp) = mf_m(i,j,0);
            });
        }
        mf_comp++;
    }

    if (containerHasElement(plot_var_names, "lat_m")) {
        if (lat_m[lev]) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                const Array4<Real>& derdat = mf_dst.array(mfi);
                const Array4<Real>& data   = lat_m[lev]->array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                   derdat(i, j, k, mf_comp) = data(i,j,0);
                });
            }
        }
        mf_comp++;
    } // lat_m

    if (containerHasElement(plot_var_names, "lon_m")) {
        if (lon_m[lev]) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(mf_dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                const Array4<Real>& derdat = mf_dst.array(mfi);
                const Array4<Real>& data   = lon_m[lev]->array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                   derdat(i, j, k, mf_comp) = data(i,j,0);
                });
            }
        } else {
            mf_dst.setVal(0.0,mf_comp,1,0);
        }

        mf_comp++;

    } // lon_m

    ///////////////////////////////////////////////////////////////////////
    // Surface and single-level diagnostics use the fill helpers below.
    // Column reductions and future interpolated surfaces keep explicit
    // assembly paths until their contracts are isolated in dedicated
    // helpers.
    if (containerHasElement(plot_var_names, "u_star")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, surf_layer ? surf_layer->get_u_star(lev) : nullptr,
            0, -999);
        mf_comp++;
    } // u_star

    if (containerHasElement(plot_var_names, "w_star")) {
        // NOTE: w_star holds only the bogus value it was initialized with unless
        //       erf.most.include_wstar is on (it is off by default), so we must
        //       pass a null source in that case and emit the missing value
        const MultiFab* w_star_source = (surf_layer && surf_layer->computes_w_star())
                                      ? surf_layer->get_w_star(lev) : nullptr;
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, w_star_source, 0, -999);
        mf_comp++;
    } // w_star

    if (containerHasElement(plot_var_names, "t_star")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, surf_layer ? surf_layer->get_t_star(lev) : nullptr,
            0, -999);
        mf_comp++;
    } // t_star

    if (containerHasElement(plot_var_names, "q_star")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, surf_layer ? surf_layer->get_q_star(lev) : nullptr,
            0, -999);
        mf_comp++;
    } // q_star

    if (containerHasElement(plot_var_names, "Olen")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, surf_layer ? surf_layer->get_olen(lev) : nullptr,
            0, -999);
        mf_comp++;
    } // Olen

    if (containerHasElement(plot_var_names, "pblh")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, pblh_source, 0, -999);
        if (pblh_in_every_column) { pblh_comp = mf_comp; }
        mf_comp++;
    } // pblh

    if (containerHasElement(plot_var_names, "t_surf")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, surf_layer ? surf_layer->get_t_surf(lev) : nullptr,
            0, -999);
        mf_comp++;
    } // t_surf

    if (containerHasElement(plot_var_names, "q_surf")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, surf_layer ? surf_layer->get_q_surf(lev) : nullptr,
            0, -999);
        mf_comp++;
    } // q_surf

    if (containerHasElement(plot_var_names, "z0")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, surf_layer ? surf_layer->get_z0(lev) : nullptr,
            0, -999);
        mf_comp++;
    } // z0

    // 10 m winds from the surface-layer momentum profile, in the direction of the
    //    first-cell wind; -999 without a surface layer
    {
        const bool want_u10  = containerHasElement(plot_var_names, "u_10m");
        const bool want_v10  = containerHasElement(plot_var_names, "v_10m");
        const bool want_ue10 = containerHasElement(plot_var_names, "u_east_10m");
        const bool want_vn10 = containerHasElement(plot_var_names, "v_north_10m");
        const int u10_comp  = want_u10  ? mf_comp++ : -1;
        const int v10_comp  = want_v10  ? mf_comp++ : -1;
        const int ue10_comp = want_ue10 ? mf_comp++ : -1;
        const int vn10_comp = want_vn10 ? mf_comp++ : -1;
        if (want_u10 || want_v10 || want_ue10 || want_vn10) {
            near_surface_diagnostics::WindSources wind10;
            wind10.u_star           = surf_layer ? surf_layer->get_u_star(lev) : nullptr;
            wind10.roughness_height = surf_layer ? surf_layer->get_z0(lev)     : nullptr;
            wind10.obukhov_length   = surf_layer ? surf_layer->get_olen(lev)   : nullptr;
            wind10.sfuns            = surf_layer ? surf_layer->similarity_functions() : similarity_funs{};
            wind10.xvel = at_ground(&vars_new[lev][Vars::xvel]);
            wind10.yvel = at_ground(&vars_new[lev][Vars::yvel]);
            wind10.current_x = surf_layer ? surf_layer->get_surface_current(lev, 0) : nullptr;
            wind10.current_y = surf_layer ? surf_layer->get_surface_current(lev, 1) : nullptr;
            wind10.klo  = klo;
            // The grid orientation for the earth-relative components, as for the
            //    sampled u_east and v_north; without lat/lon the grid is aligned with east
            MultiFab cos_alpha_10m, sin_alpha_10m;
            const bool latlon = (lev < static_cast<int>(lat_m.size())) &&
                                lat_m[lev] != nullptr && lon_m[lev] != nullptr;
            if ((want_ue10 || want_vn10) && latlon) {
                cos_alpha_10m.define(ba2d[lev], dmap[lev], 1, 0);
                sin_alpha_10m.define(ba2d[lev], dmap[lev], 1, 0);
                fill_grid_rotation(cos_alpha_10m, sin_alpha_10m, *lat_m[lev], *lon_m[lev], geom[lev]);
                wind10.cos_alpha = &cos_alpha_10m;
                wind10.sin_alpha = &sin_alpha_10m;
            }
            near_surface_diagnostics::fill_wind_10m(mf_dst, u10_comp, v10_comp,
                                                    ue10_comp, vn10_comp, wind10);
        }
    } // u_10m, v_10m, u_east_10m, v_north_10m

    if (containerHasElement(plot_var_names, "OLR")) {
        // Outgoing longwave: the upward LW at the top-of-atmosphere
        // interface, which rad_fluxes keeps in the z-ghost cell above the
        // top layer (index khi holds the lower interface of the top layer).
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, above_top(rad_fluxes[lev].get()), khi + 1, -999, 2);
        mf_comp++;
    } // OLR

    const Vector<std::pair<std::string, int>> topo_fields = {
        {"topographic_shadow", TopographicShading::Shadow},
        {"building_shadow", TopographicShading::BuildingShadow},
        {"terrain_direct_factor", TopographicShading::TerrainDirectFactor},
        {"building_direct_factor", TopographicShading::BuildingDirectFactor},
        {"surface_direct_factor", TopographicShading::SurfaceDirectFactor},
        {"terrain_incidence", TopographicShading::Incidence},
        {"unshaded_sw_flux_dn", TopographicShading::UnshadedSW},
        {"terrain_sw_flux_dn", TopographicShading::TerrainSW},
        {"building_sw_flux_dn", TopographicShading::BuildingSW},
        {"surface_sw_flux_dn", TopographicShading::SurfaceSW}};
    for (const auto& [name, component] : topo_fields) {
        if (containerHasElement(plot_var_names, name)) {
            plotfile2d::fill_component_from_klevel_or_value(mf_dst, mf_comp,
                topographic_radiation.diagnostics(lev), 0, -999, component);
            ++mf_comp;
        }
    }

    // The force-restore surface energy balance carries its own prognostic
    // surface state, distinct from the Noah-MP "t_sfc" above and from the
    // surface layer's "t_surf".  Its accessors return nullptr without the
    // balance (ForceRestoreLand::active()); the component is then -999.
    if (containerHasElement(plot_var_names, "seb_t_sfc")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            force_restore_land.seb_t_sfc(lev),
            0, -999);
        mf_comp++;
    } // seb_t_sfc

    if (containerHasElement(plot_var_names, "seb_q_sfc")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            force_restore_land.seb_q_sfc(lev),
            0, -999);
        mf_comp++;
    } // seb_q_sfc

    // The turbulent fluxes the surface energy balance used at its last update:
    // with erf.radiation.seb_turbulent_flux_source = surface_layer these are the
    // sensible_heat_flux and latent_heat_flux below, cell for cell.
    if (containerHasElement(plot_var_names, "seb_hfx")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            force_restore_land.seb_hfx(lev),
            0, -999);
        mf_comp++;
    } // seb_hfx

    if (containerHasElement(plot_var_names, "seb_lh")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            force_restore_land.seb_lh(lev),
            0, -999);
        mf_comp++;
    } // seb_lh

    // The heat the balance passed to the ground at its last update, positive into the
    // ground: the heat the force-restore update conducted into the deep soil,
    // C_s (2 pi / tau) (T_s - T_deep), added to the balance's ground heat flux term
    // (ForceRestoreLand::fill_ground_heat_flux). -999 before the level's first update, on
    // building footprints and water columns, and on a level whose balance does not run.
    if (containerHasElement(plot_var_names, "seb_ground_heat_flux")) {
        const MultiFab* footprint = (solverChoice.rad_type == RadiationType::TwoStream)
                                  ? two_stream_rad.building_footprint(lev) : nullptr;
        const iMultiFab* land_mask = (lev < static_cast<int>(lmask_lev.size()) && !lmask_lev[lev].empty())
                                   ? lmask_lev[lev][0].get() : nullptr;
        if (!seb_balance_runs(lev) ||
            !force_restore_land.fill_ground_heat_flux(lev, mf_dst, mf_comp, footprint, land_mask)) {
            plotfile2d::fill_component_with_value(mf_dst, mf_comp, -999);
        }
        mf_comp++;
    } // seb_ground_heat_flux

    // The surface heat capacity the balance takes in its next step: with
    // erf.radiation.seb_heat_capacity_from_soil_water each column's from its soil and
    // its current deep water (ForceRestoreLand::fill_surface_heat_capacity). Building
    // footprints and water columns, which the balance does not update, take -999.
    if (containerHasElement(plot_var_names, "seb_surface_heat_capacity")) {
        const MultiFab* footprint = (solverChoice.rad_type == RadiationType::TwoStream)
                                  ? two_stream_rad.building_footprint(lev) : nullptr;
        const iMultiFab* land_mask = (lev < static_cast<int>(lmask_lev.size()) && !lmask_lev[lev].empty())
                                   ? lmask_lev[lev][0].get() : nullptr;
        if (!seb_balance_runs(lev) ||
            !force_restore_land.fill_surface_heat_capacity(lev, mf_dst, mf_comp, footprint, land_mask)) {
            plotfile2d::fill_component_with_value(mf_dst, mf_comp, -999);
        }
        mf_comp++;
    } // seb_surface_heat_capacity

    // C1 of the surface soil water the balance takes in its next step
    // (ForceRestoreLand::fill_moisture_c1), the soil's share of the latent heat C1 takes
    // (fill_ground_evaporation_share), and the leaf area index it takes
    // (ForceRestoreLand::fill_leaf_area_index); -999 where the balance does not run.
    for (const char* name : {"seb_moisture_c1", "seb_ground_evaporation_share", "seb_leaf_area_index"}) {
        if (!containerHasElement(plot_var_names, name)) { continue; }
        const MultiFab* footprint = (solverChoice.rad_type == RadiationType::TwoStream)
                                  ? two_stream_rad.building_footprint(lev) : nullptr;
        const iMultiFab* land_mask = (lev < static_cast<int>(lmask_lev.size()) && !lmask_lev[lev].empty())
                                   ? lmask_lev[lev][0].get() : nullptr;
        const std::string n(name);
        // A level whose balance does not run (a nest aloft, a building cover) has none.
        const bool filled = !seb_balance_runs(lev) ? false
            : (n == "seb_moisture_c1")
            ? force_restore_land.fill_moisture_c1(lev, mf_dst, mf_comp, footprint, land_mask)
            : (n == "seb_ground_evaporation_share")
            ? force_restore_land.fill_ground_evaporation_share(lev, mf_dst, mf_comp, footprint, land_mask)
            : force_restore_land.fill_leaf_area_index(lev, mf_dst, mf_comp, footprint, land_mask);
        if (!filled) {
            plotfile2d::fill_component_with_value(mf_dst, mf_comp, -999);
        }
        mf_comp++;
    } // seb_moisture_c1, seb_ground_evaporation_share, seb_leaf_area_index

    // The net shortwave the balance used at its last update after the dycore: with
    // erf.ibseb.two_stream_buildings, zero under the buildings and without the direct
    // beam where they shade the ground; -999 before the level's first update (the
    // initial plotfile and the one a restart writes).
    if (containerHasElement(plot_var_names, "seb_sw_net")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            force_restore_land.seb_sw_net(lev),
            0, -999);
        mf_comp++;
    } // seb_sw_net

    // The buildings' shadow on the ground, for the ground balance (erf.ibseb.two_stream_buildings
    // with a two-stream ground balance on the sweep's shortwave, on a level that sweeps its own
    // columns; -999 otherwise).
    if (containerHasElement(plot_var_names, "ibseb_ground_shadow")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            (solverChoice.rad_type == RadiationType::TwoStream) ? two_stream_rad.ground_shadow(lev)
                                                                : nullptr,
            0, -999);
        mf_comp++;
    } // ibseb_ground_shadow

    // The net longwave the balance used at its last update after the dycore (-999 before it).
    if (containerHasElement(plot_var_names, "seb_lw_net")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            force_restore_land.seb_lw_net(lev),
            0, -999);
        mf_comp++;
    } // seb_lw_net

    // The walls' share of the ground's view (erf.ibseb.ground_sky_view; -999 otherwise).
    if (containerHasElement(plot_var_names, "ibseb_ground_wall_view")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            (solverChoice.rad_type == RadiationType::TwoStream) ? two_stream_rad.ground_walls(lev)
                                                                : nullptr,
            0, -999);
        mf_comp++;
    } // ibseb_ground_wall_view

    // The force-restore deep state and hydrology (ERF_ForceRestoreHydrology.H); -999 where
    // the state does not exist (the deep state is the constant default unless
    // erf.radiation.seb_deep_prognostic_enable; the hydrology fields need it on).
    {
        const MultiFab* totals = force_restore_land.hydrology_totals(lev);
        // The snow layer (ERF_ForceRestoreSnow.H): -999 without erf.radiation.seb_snow_enable.
        const MultiFab* snow_swe = force_restore_land.snow_swe(lev);
        const MultiFab* snow_totals = force_restore_land.snow_totals(lev);
        // Its density and albedo: -999 without erf.radiation.seb_snow_ageing_enable.
        const MultiFab* snow_age = force_restore_land.snow_age(lev);
        // The soil ice (ERF_ForceRestoreSoilIce.H): -999 without
        // erf.radiation.seb_soil_freezing_enable.
        const MultiFab* soil_ice = force_restore_land.soil_ice(lev);
        const MultiFab* soil_ice_totals = force_restore_land.soil_ice_totals(lev);
        // The surface moisture of the balance (erf.radiation.seb_surface_layer_uses_moisture),
        // as last handed to the surface layer.
        const MultiFab* moisture = force_restore_land.seb_surface_moisture_field(lev);
        // The water on the leaves (ERF_ForceRestoreCanopyWater.H): -999 without
        // erf.radiation.seb_canopy_interception.
        const MultiFab* canopy_water = force_restore_land.canopy_water(lev);
        const MultiFab* canopy_water_totals = force_restore_land.canopy_water_totals(lev);
        const struct { const char* name; const MultiFab* src; int comp; } hydro_vars[] = {
            {"seb_t_deep",         force_restore_land.seb_t_deep(lev), 0},
            {"seb_q_deep",         force_restore_land.seb_q_deep(lev), 0},
            {"seb_albedo",         force_restore_land.seb_albedo(lev), 0},
            {"seb_albedo_dir",     force_restore_land.direct_albedo_field(lev), 0},
            {"seb_emissivity",     force_restore_land.seb_emissivity(lev), 0},
            {"seb_rain_rate",      force_restore_land.hydrology_rain_rate(lev), 0},
            {"seb_rain_total",     totals, ForceRestoreHydrology::Rain},
            {"seb_runoff_total",   totals, ForceRestoreHydrology::Runoff},
            {"seb_drainage_total", totals, ForceRestoreHydrology::Drainage},
            {"seb_deficit_total",  totals, ForceRestoreHydrology::Deficit},
            {"seb_snow_swe",       snow_swe, 0},
            {"seb_snowfall_total", snow_totals, ForceRestoreSnow::Snowfall},
            {"seb_snow_sublimation_total", snow_totals, ForceRestoreSnow::Sublimation},
            {"seb_snow_melt_total", snow_totals, ForceRestoreSnow::Melt},
            {"seb_snow_density", snow_age, ForceRestoreSnow::Density},
            {"seb_snow_albedo", snow_age, ForceRestoreSnow::Albedo},
            {"seb_soil_ice_sfc", soil_ice, ForceRestoreSoilIce::Surface},
            {"seb_soil_ice_deep", soil_ice, ForceRestoreSoilIce::Deep},
            {"seb_soil_freeze_sfc_total", soil_ice_totals, ForceRestoreSoilIce::SurfaceFreeze},
            {"seb_soil_melt_sfc_total", soil_ice_totals, ForceRestoreSoilIce::SurfaceMelt},
            {"seb_soil_freeze_deep_total", soil_ice_totals, ForceRestoreSoilIce::DeepFreeze},
            {"seb_soil_melt_deep_total", soil_ice_totals, ForceRestoreSoilIce::DeepMelt},
            {"seb_canopy_water", canopy_water, 0},
            {"seb_wet_leaf_fraction", canopy_water ? moisture : nullptr, erf_surface_moisture::WetLeafFraction},
            {"seb_canopy_intercepted_total", canopy_water_totals, ForceRestoreCanopyWater::Intercepted},
            {"seb_canopy_dew_total", canopy_water_totals, ForceRestoreCanopyWater::Dew},
            {"seb_canopy_evaporation_total", canopy_water_totals, ForceRestoreCanopyWater::Evaporated},
            {"seb_canopy_drip_total", canopy_water_totals, ForceRestoreCanopyWater::Drip},
            {"seb_soil_factor", moisture, erf_surface_moisture::SoilFactor},
            {"seb_veg_fraction", moisture, erf_surface_moisture::VegetationFraction},
            {"seb_canopy_resistance", moisture, erf_surface_moisture::CanopyResistanceWithoutVPD},
            {"seb_soil_resistance", moisture, erf_surface_moisture::SoilResistance},
            {"seb_ground_rh", moisture, erf_surface_moisture::GroundRelativeHumidity},
            {"seb_canopy_hs", moisture, erf_surface_moisture::VaporDeficitParameter},
            // The down fluxes RRTMGP's last call left at the ground (ForceRestoreRRTMGP);
            // -999 with another radiation model, and on a level before its first call.
            {"seb_sw_down", rrtmgp_land.down(lev), ForceRestoreRRTMGP::SW_DOWN},
            {"seb_lw_down", rrtmgp_land.down(lev), ForceRestoreRRTMGP::LW_DOWN},
        };
        for (const auto& v : hydro_vars) {
            if (containerHasElement(plot_var_names, v.name)) {
                plotfile2d::fill_component_from_klevel_or_value(mf_dst, mf_comp, v.src, 0, -999, v.comp);
                mf_comp++;
            }
        }
    }

    if (containerHasElement(plot_var_names, "sens_flux")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, sens_flux_source, klo, -999);
        mf_comp++;
    } // sens_flux

    // Keep the legacy output name "laten_flux"; it maps to the vertical
    // water-vapor surface flux field.
    if (containerHasElement(plot_var_names, "laten_flux")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, laten_flux_source, klo, -999);
        mf_comp++;
    } // laten_flux

    if (containerHasElement(plot_var_names, "surf_pres")) {
        // The pressure at the ground, as WRF's PSFC: the lowest cell's pressure plus
        //    rho g times the height of that cell's center above the ground, the same
        //    surface pressure the radiation and surface layer use
        //    (fill_surface_pressure, also the flood coupling's surface pressure)
        const bool moist = (solverChoice.moisture_type != MoistureType::None);
        const MultiFab* z_ground = at_ground(z_phys_nd[lev].get());
        fill_surface_pressure(mf_dst, mf_comp, *at_ground(&vars_new[lev][Vars::cons]),
                              z_ground, (z_ground) ? z_sfc_nd[lev].get() : nullptr,
                              moist, geom[lev].CellSize(2), klo);
        mf_comp++;
    } // surf_pres

    if (containerHasElement(plot_var_names, "sea_level_pressure")) {
        sea_level_pressure_diagnostics::fill_sea_level_pressure(
            mf_dst, mf_comp, *at_ground(&vars_new[lev][Vars::cons]),
            *at_ground(z_phys_nd[lev].get()), solverChoice.moisture_indices.qv, klo);
        mf_comp++;
    } // sea_level_pressure

    const auto precip_sources =
        micro ? micro->Get_Surface_Precip_Accumulation_Ptrs(lev)
              : SurfacePrecipAccumulationSources{};
    const auto selected_precipitation =
        plotfile2d::selected_precipitation_accumulation_components(varnames,
                                                                   precip_sources);
    if (selected_precipitation.n > 0) {
        plotfile2d::fill_precipitation_accumulations(mf_dst,
                                                     precip_sources,
                                                     selected_precipitation,
                                                     klo);
    }

    if (containerHasElement(plot_var_names, "precip_total_accum"))   { mf_comp++; }
    if (containerHasElement(plot_var_names, "precip_rain_accum"))    { mf_comp++; }
    if (containerHasElement(plot_var_names, "precip_snow_accum"))    { mf_comp++; }
    if (containerHasElement(plot_var_names, "precip_graupel_accum")) { mf_comp++; }
    if (containerHasElement(plot_var_names, "precip_hail_accum"))    { mf_comp++; }
    if (containerHasElement(plot_var_names, "precip_frozen_accum"))  { mf_comp++; }

    if (containerHasElement(plot_var_names, "integrated_qv")) {
        // integrated_qv remains the legacy column-reduction example.
        // Scheme-aware condensed water paths use a dedicated helper below
        // rather than the single-k copy helpers.
        MultiFab mf_qv_int(mf_dst,make_alias,mf_comp,1);
        if (solverChoice.moisture_type != MoistureType::None) {
            volWgtColumnSum(lev, vars_new[lev][Vars::cons], RhoQ1_comp, mf_qv_int, *detJ_cc[lev]);
        } else {
            mf_qv_int.setVal(0.);
        }
        mf_comp++;
    }

    const auto selected_water_paths =
        plotfile2d::selected_condensed_water_path_components(varnames, solverChoice);
    if (selected_water_paths.n > 0) {
        // Condensed water paths are scheme-aware column reductions. Their
        // availability comes from solverChoice.moisture_indices, and the
        // reduction uses the same metric convention as integrated_qv.
        plotfile2d::fill_condensed_water_paths(mf_dst,
                                               vars_new[lev][Vars::cons],
                                               selected_water_paths,
                                               geom[lev],
                                               *detJ_cc[lev]);
        // On grids split in z each 2D box holds only its own box's part of the column
        for (int n = 0; n < selected_water_paths.n; ++n) {
            sum_over_stacked_boxes(mf_dst, selected_water_paths.dst_comp[n], 1);
        }
    }

    if (containerHasElement(plot_var_names, "integrated_qc")) { mf_comp++; }
    if (containerHasElement(plot_var_names, "integrated_qi")) { mf_comp++; }
    if (containerHasElement(plot_var_names, "integrated_qr")) { mf_comp++; }
    if (containerHasElement(plot_var_names, "integrated_qs")) { mf_comp++; }
    if (containerHasElement(plot_var_names, "integrated_qg")) { mf_comp++; }

    // Catalog order follows the condensed water paths, independently of input order.
    const int cloud_tau_comp = containerHasElement(plot_var_names, "cloud_optical_depth_sw")
        ? mf_comp++ : -1;
    const int cloud_albedo_comp = containerHasElement(plot_var_names, "cloud_albedo_est")
        ? mf_comp++ : -1;
    if (cloud_tau_comp >= 0 || cloud_albedo_comp >= 0) {
        if (!cloud_optics_parameters_printed) {
            plotfile2d::print_cloud_optics_parameters(cloud_optics_parameters);
            cloud_optics_parameters_printed = true;
        }
        plotfile2d::fill_cloud_optics(mf_dst, cloud_tau_comp, cloud_albedo_comp,
            vars_new[lev][Vars::cons], solverChoice.moisture_indices,
            cloud_optics_parameters, geom[lev], *detJ_cc[lev]);
    }

    if (containerHasElement(plot_var_names, "surface_diagnostic_source")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp,
            surf_layer ? surf_layer->get_surface_diagnostic_source(lev) : nullptr,
            0, 0);
        mf_comp++;
    } // surface_diagnostic_source

    if (containerHasElement(plot_var_names, "sensible_heat_flux")) {
        plotfile2d::fill_sensible_heat_flux_from_klevel_or_missing(
            mf_dst, mf_comp, sens_flux_source, klo, -999);
        mf_comp++;
    } // sensible_heat_flux

    if (containerHasElement(plot_var_names, "latent_heat_flux")) {
        plotfile2d::fill_latent_heat_flux_from_klevel_or_missing(
            mf_dst, mf_comp, laten_flux_source, klo, -999);
        mf_comp++;
    } // latent_heat_flux

    if (containerHasElement(plot_var_names, "shoc_u_star")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, shoc_ustar_source, klo, -999);
        mf_comp++;
    } // shoc_u_star

    if (containerHasElement(plot_var_names, "shoc_Olen")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, shoc_olen_source, klo, -999);
        mf_comp++;
    } // shoc_Olen

    if (containerHasElement(plot_var_names, "shoc_wthv_sfc")) {
        plotfile2d::fill_component_from_klevel_or_value(
            mf_dst, mf_comp, shoc_wthv_source, klo, -999);
        mf_comp++;
    } // shoc_wthv_sfc

    // If this level is anelastic or pseudo-incompressible then the base state pressure -- not the compressible
    //    EOS -- defines the pressure, both for thermodynamic diagnostics and for sampled levels.
    //    This matches the 3-D plotfile path.
    MultiFab p_hse(base_state[lev], make_alias, BaseState::p0_comp, 1);
    const MultiFab* p_hse_ptr = (solverChoice.compressibility_type[lev] != CompressibilityType::FullyCompressible) ? &p_hse : nullptr;

    // Catalog order places the cloudy-BL column height diagnostics right after
    // shoc_wthv_sfc and before the LandSurface / NearSurface / dynamic-soil block.
    const int z_inv_thetal_comp = containerHasElement(plot_var_names, "z_inv_thetal")
        ? mf_comp++ : -1;
    const int pblh_tke_comp = containerHasElement(plot_var_names, "pblh_tke")
        ? mf_comp++ : -1;
    const int cloud_top_comp = containerHasElement(plot_var_names, "cloud_top_height")
        ? mf_comp++ : -1;
    const int cloud_base_comp = containerHasElement(plot_var_names, "cloud_base_height")
        ? mf_comp++ : -1;
    const bool any_cloudy_pbl = (z_inv_thetal_comp >= 0 || pblh_tke_comp >= 0 ||
                                 cloud_top_comp >= 0 || cloud_base_comp >= 0);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!any_cloudy_pbl || spans_z,
        "2D plotfile: the cloudy-PBL height diagnostics need every grid at level " + std::to_string(lev) +
        " to run from the bottom to the top of the domain.  Choose grids that are not decomposed "
        "in z (amr.max_grid_size_z) and refined regions that span the domain in z.");
    if (any_cloudy_pbl) {
        if (!cloudy_pbl_parameters_printed) {
            plotfile2d::print_cloudy_pbl_parameters(cloudy_pbl_parameters);
            cloudy_pbl_parameters_printed = true;
        }
        plotfile2d::fill_cloudy_pbl(mf_dst,
            z_inv_thetal_comp, pblh_tke_comp, cloud_top_comp, cloud_base_comp,
            vars_new[lev][Vars::cons], *z_phys_nd[lev], *z_sfc_nd[lev],
            solverChoice.moisture_indices, cloudy_pbl_parameters,
            klo, khi, p_hse_ptr);
    }

    // Land-surface provider fields use the generic LandSurface name/index
    // interface. The catalog supplies metadata; this block only assembles
    // stored values and translates provider sentinels. The NearSurface 2 m
    // fields are only given their components here and are filled below, from
    // Noah-MP's native 2 m fields or from the surface layer.
    int temperature_2m_comp = -1;
    int mixing_ratio_2m_comp = -1;
    int near_surface_source_comp = -1;
    for (const auto& name : plot_var_names) {
        const auto* descriptor = plotfile2d::find_diagnostic(name);
        if (!descriptor) {
            descriptor = plotfile2d::find_dynamic_soil_diagnostic(name);
        }
        if (is_near_surface_diagnostic(descriptor)) {
            if (descriptor->id == plotfile2d::DiagnosticID::Temperature2m) {
                temperature_2m_comp = mf_comp;
            } else if (descriptor->id == plotfile2d::DiagnosticID::WaterVaporMixingRatio2m) {
                mixing_ratio_2m_comp = mf_comp;
            } else {
                near_surface_source_comp = mf_comp;
            }
            ++mf_comp;
            continue;
        }
        if (!is_land_surface_diagnostic(descriptor)) {
            continue;
        }

        plotfile2d::fill_land_surface_component_from_klevel_or_missing(
            mf_dst, mf_comp, lsm.Get_Data_Ptr(lev, name), 0, -999);
        ++mf_comp;
    }

    if (temperature_2m_comp >= 0 || mixing_ratio_2m_comp >= 0 ||
        near_surface_source_comp >= 0) {
        near_surface_diagnostics::Sources near_surface_sources;
        near_surface_sources.native_temperature_vegetated =
            lsm.Get_Data_Ptr(lev, "noahmp_temperature_2m_vegetated");
        near_surface_sources.native_temperature_bare =
            lsm.Get_Data_Ptr(lev, "noahmp_temperature_2m_bare");
        near_surface_sources.native_mixing_ratio_vegetated =
            lsm.Get_Data_Ptr(lev, "noahmp_water_vapor_mixing_ratio_2m_vegetated");
        near_surface_sources.native_mixing_ratio_bare =
            lsm.Get_Data_Ptr(lev, "noahmp_water_vapor_mixing_ratio_2m_bare");
        near_surface_sources.native_vegetation_fraction =
            lsm.Get_Data_Ptr(lev, "noahmp_vegetation_fraction");
        near_surface_sources.theta_surface =
            surf_layer ? surf_layer->get_t_surf(lev) : nullptr;
        near_surface_sources.theta_star =
            surf_layer ? surf_layer->get_t_star(lev) : nullptr;
        near_surface_sources.mixing_ratio_surface =
            surf_layer ? surf_layer->get_q_surf(lev) : nullptr;
        near_surface_sources.mixing_ratio_star =
            surf_layer ? surf_layer->get_q_star(lev) : nullptr;
        near_surface_sources.roughness_height =
            surf_layer ? surf_layer->get_z0(lev) : nullptr;
        near_surface_sources.obukhov_length =
            surf_layer ? surf_layer->get_olen(lev) : nullptr;
        near_surface_sources.sfuns =
            surf_layer ? surf_layer->similarity_functions() : similarity_funs{};
        near_surface_sources.source_mask =
            surf_layer ? surf_layer->get_surface_diagnostic_source(lev) : nullptr;
        near_surface_sources.land_mask =
            (lmask_lev[lev].empty()) ? nullptr : lmask_lev[lev][0].get();
        near_surface_sources.cons = at_ground(&vars_new[lev][Vars::cons]);
        near_surface_sources.z_phys_nd = at_ground(z_phys_nd[lev].get());
        near_surface_sources.z_sfc_nd = z_sfc_nd[lev].get();
        near_surface_sources.dz = geom[lev].CellSize(2);
        near_surface_sources.klo = klo;
        near_surface_sources.moist = solverChoice.moisture_type != MoistureType::None;
        near_surface_sources.has_lsm =
            near_surface_sources.native_temperature_vegetated != nullptr &&
            near_surface_sources.native_temperature_bare != nullptr &&
            near_surface_sources.native_mixing_ratio_vegetated != nullptr &&
            near_surface_sources.native_mixing_ratio_bare != nullptr &&
            near_surface_sources.native_vegetation_fraction != nullptr;
        near_surface_diagnostics::fill(mf_dst, temperature_2m_comp,
                                       mixing_ratio_2m_comp,
                                       near_surface_source_comp,
                                       near_surface_sources);
    }

    const int static_output_count = static_cast<int>(plot_var_names.size());
    // The grid orientation, for the earth-relative u_east, v_north and wind_dir:
    //    from this level's lat/lon when the run has them (a WRF or metgrid
    //    initialization), otherwise the grid is taken to be aligned with east
    const bool have_latlon = (lev < static_cast<int>(lat_m.size())) &&
                             lat_m[lev] != nullptr && lon_m[lev] != nullptr;
    // Every level is given lat/lon when level 0 has them (interpolated from the
    //    coarser level, or read from the checkpoint). A level without them would
    //    write grid-relative winds beside earth-relative ones in one plotfile.
    const bool any_sampled = static_output_count < static_cast<int>(output_descriptors.size());
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!any_sampled || have_latlon || lat_m.empty() || lat_m[0] == nullptr,
        "2D plotfile: level 0 has latitude/longitude arrays but this level does not, so its "
        "sampled u_east, v_north and wind_dir could not be rotated to earth-relative");
    // The sampled-level fields search each grid's own column. Stacked grids in z
    // cannot be assembled into one sampled column by the 2D surface-plane copy.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!any_sampled || starts_at_ground,
        "2D plotfile: sampled-level fields need every grid at level " + std::to_string(lev) +
        " to start at the bottom of the domain. Choose grids that are not decomposed "
        "in z (amr.max_grid_size_z) and refined regions that start at the bottom.");
    MultiFab cos_alpha, sin_alpha;
    if (have_latlon && any_sampled) {
        cos_alpha.define(ba2d[lev], dmap[lev], 1, 0);
        sin_alpha.define(ba2d[lev], dmap[lev], 1, 0);
        fill_grid_rotation(cos_alpha, sin_alpha, *lat_m[lev], *lon_m[lev], geom[lev]);
    }
    plotfile2d::SampledImmersedSources immersed_sources;
    immersed_sources.terrain_ib_mask = terrain_blanking[lev].get();
    bool want_ibseb_faces = false;
    bool want_ibseb_H = false;
    for (int out_idx = static_output_count; out_idx < static_cast<int>(output_descriptors.size()); ++out_idx) {
        const auto& sampled = output_descriptors[out_idx].sampled_level;
        if (!sampled) { continue; }
        want_ibseb_faces |= sampled->source_field == "ibseb_nfaces" ||
                            sampled->source_field == "ibseb_tskin";
        want_ibseb_H |= sampled->source_field == "ibseb_H";
    }
    // Without IBSEB the sources stay null and the sampled fields take the
    //    missing value, so a disabled run is not read as zero faces or flux
    MultiFab sampled_nfaces, sampled_tskin, sampled_H;
    const bool have_ibseb = ibseb_params.enable &&
        lev < static_cast<int>(m_ibseb.size()) && m_ibseb[lev] != nullptr;
    if (have_ibseb && want_ibseb_faces) {
        sampled_nfaces.define(grids[lev], dmap[lev], 1, 0);
        sampled_tskin.define(grids[lev], dmap[lev], 1, 0);
        m_ibseb[lev]->scatter_diagnostics(sampled_nfaces, sampled_tskin);
        immersed_sources.ibseb_nfaces = &sampled_nfaces;
        immersed_sources.ibseb_tskin = &sampled_tskin;
    }
    if (have_ibseb && want_ibseb_H) {
        sampled_H.define(grids[lev], dmap[lev], 1, 0);
        m_ibseb[lev]->scatter_field(m_ibseb[lev]->d_H, sampled_H);
        immersed_sources.ibseb_H = &sampled_H;
    }
    for (int out_idx = static_output_count; out_idx < static_cast<int>(output_descriptors.size()); ++out_idx) {
        const auto& descriptor = output_descriptors[out_idx];
        // Sampled-level descriptors are dynamic. The interpolator owns
        // their vertical sampling so the writer remains an output
        // assembly layer.
        plotfile2d::SampledWindSources wind_sources;
        wind_sources.xvel = &vars_new[lev][Vars::xvel];
        wind_sources.yvel = &vars_new[lev][Vars::yvel];
        wind_sources.zvel = &vars_new[lev][Vars::zvel];
        if (have_latlon) {
            wind_sources.cos_alpha = &cos_alpha;
            wind_sources.sin_alpha = &sin_alpha;
        }
        plotfile2d::fill_sampled_level_component(
            mf_dst, mf_comp, descriptor,
            vars_new[lev][Vars::cons],
            z_phys_cc[lev].get(),
            *z_phys_nd[lev],
            *z_sfc_nd[lev],
            z_phys_cc[lev] != nullptr,
            solverChoice.moisture_indices,
            klo, khi,
            wind_sources,
            p_hse_ptr,
            immersed_sources);
        mf_comp++;
    }

    // A level whose grids do not all span the domain in z: give every 2D box the values of
    //    the one whose 3D box holds the ground, so that the boxes stacked over a column agree
    if (!spans_z) {
        PlanarBoundary planar;
        planar.define(grids[lev], ba2d[lev], dmap[lev], klo);

        // Columns in which no box reaches the ground have no ground values: -999 there,
        //    except the PBL height, which the surface layer sets in those columns too.
        //    Elsewhere the copy below overwrites these boxes with the one that reaches the ground.
        for (MFIter mfi(mf_dst); mfi.isValid(); ++mfi) {
            if (!planar.is_surface_copy(mfi.index())) {
                for (int n = 0; n < mf_dst.nComp(); ++n) {
                    if (n != pblh_comp) {
                        mf_dst[mfi].setVal<RunOn::Device>(-999, mf_dst[mfi].box(), n, 1);
                    }
                }
            }
        }
        planar.fill(mf_dst, geom[lev].periodicity());
    }

    if (mf_comp != ncomp_mf) {
        Abort(plotfile2d::format_2d_component_count_error(lev, mf_comp, ncomp_mf));
    }
}

void
ERF::Write2DPlotFile (int which, PlotFileType plotfile_type, Vector<std::string> plot_var_names)
{
    // Station rows are buffered, and a run that aborts never reaches the next
    // flush: flushing here keeps the station series as far along as the plotfiles.
    flush_stations();

    const int plot_step = istep[0];
    const std::string plotfilename = make_2d_plotfile_name(which, plot_step,
                                                           plot2d_file_1, plot2d_file_2,
                                                           file_name_digits);

    const auto output_descriptors =
        plotfile2d::build_sampled_level_output_descriptors(pp_prefix, which,
                                                           plot_var_names, solverChoice);

    Vector<std::string> varnames;
    varnames.reserve(output_descriptors.size());
    for (const auto& descriptor : output_descriptors) {
        varnames.push_back(descriptor.name);
    }
    const int ncomp_mf = static_cast<int>(varnames.size());

    if (ncomp_mf == 0) return;

    // Vector of MultiFabs for cell-centered data
    Vector<MultiFab> mf(finest_level+1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        mf[lev].define(ba2d[lev], dmap[lev], ncomp_mf, 0);
    }


    // **********************************************************************************************
    // (Effectively) 2D arrays
    // **********************************************************************************************
    for (int lev = 0; lev <= finest_level; ++lev) {
        FillPlot2DVars(lev, plot_var_names, varnames, output_descriptors, mf[lev], ncomp_mf);
    }

    Vector<Geometry> my_geom = make_2d_plot_geometries(geom, finest_level);

    if (plotfile_type == PlotFileType::Amrex)
    {
        Print() << "Writing 2D native plotfile " << plotfilename << "\n";
        WriteMultiLevelPlotfile(plotfilename, finest_level+1,
                                GetVecOfConstPtrs(mf),
                                varnames, my_geom, static_cast<Real>(t_new[0]), istep, refRatio());
        // Native AMReX 2D plotfiles write a JSON sidecar with catalog
        // metadata for the selected output variables only.
        plotfile2d::write_2d_metadata_json(plotfilename, output_descriptors);
        writeJobInfo(plotfilename, erf_provenance::ArtifactType::Plotfile2D,
                     istep[0], t_new[0]);

#ifdef ERF_USE_NETCDF
    } else if (plotfile_type == PlotFileType::Netcdf) {
         int lev   = 0;
         int file_number = 1;
         const Real* p_lo = my_geom[lev].ProbLo();
         const Real* p_hi = my_geom[lev].ProbHi();
         const auto dx    = my_geom[lev].CellSize();
         const NCProvenance nc_provenance{buildInfoGetGitHash(1), buildInfoGetGitHash(2), NoahMPGitHash()};
         writeNCPlotFile(lev, file_number, plotfilename, GetVecOfConstPtrs(mf), varnames, istep,
                         {p_lo[0],p_lo[1],p_lo[2]},{p_hi[0],p_hi[1],dx[2]}, {dx[0],dx[1],dx[2]},
                         my_geom[lev].Domain(), static_cast<Real>(t_new[0]),
                         static_cast<Real>(start_bdy_time), solverChoice, zlevels_stag[lev],
                         nc_provenance);
#endif
    } else {
        // Here we assume the plotfile_type is PlotFileType::None
        Print() << "Writing no 2D plotfile since plotfile_type is none" << std::endl;
    }
}
