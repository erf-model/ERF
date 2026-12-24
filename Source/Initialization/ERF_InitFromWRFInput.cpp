/**
 * \file ERF_InitFromWRFInput.cpp
 */

#include "ERF.H"
#include "ERF_SurfaceLayer.H"
#include "ERF_EOS.H"
#include "ERF_Constants.H"
#include "ERF_Utils.H"
#include "ERF_ProbCommon.H"
#include "ERF_DataStruct.H"
#include "ERF_TerrainMetrics.H"
#include "ERF_GridUtils.H"

#include "ERF_ReadFromWRFInput.H"
#include "ERF_ReadFromWRFBdy.H"
#include "ERF_WriteERFBdy.H"
#include "ERF_ReadFromERFBdy.H"

#include "ERF_NodalReconstruction.H"

using namespace amrex;

#ifdef ERF_USE_NETCDF

#include "ERF_NCWpsFile.H"

/**
 * Determine which WRF density variables are available in a NetCDF file.
 *
 * @param fname Path to the WRF input file
 * @return 1 when ALT density should be used, 0 when ALB plus AL should be used
 */
bool CheckForDensity (const std::string& fname)
{
    int failed = false;
    int use_alt_density = 0;
    if (ParallelDescriptor::IOProcessor())
    {
        auto ncf = ncutils::NCFile::open(fname, NC_CLOBBER | NC_NETCDF4);
        int success_al  = ncf.has_var("AL");
        int success_alb = ncf.has_var("ALB");
        int success_alt = ncf.has_var("ALT");

        if (success_al && success_alb && !success_alt) {
            Print() << " Will read density from ALB + AL variables" << std::endl;
        } else if (!success_al && !success_alb && success_alt) {
            Print() << " Will read density from ALT variable" << std::endl;
            use_alt_density = 1;
        } else if ((success_al != success_alb) && !success_alt) {
            Print() << " Density must be read through both ALB and AL when ALT is absent" << std::endl;
            failed = true;
        } else if (!success_al && !success_alb && !success_alt) {
            Print() << " Density is not defined in the netcdf file!" << std::endl;
            failed = true;
        } else if ( (success_al || success_alb) && success_alt) {
            Print() << " Density must be read either through ALB/AL or through ALT, not both" << std::endl;
            failed = true;
        }
    }
    int ioproc = ParallelDescriptor::IOProcessorNumber();  // I/O rank
    ParallelDescriptor::Bcast(&failed, 1, ioproc);
    if (failed) amrex::Abort();

    ParallelDescriptor::Bcast(&use_alt_density, 1, ioproc);
    return use_alt_density;
}

/**
 * Read the subdomain index space from a WRF input file.
 *
 * @param lev Current level (unused).
 * @param fname Path to the WRF input file.
 * @param[out] ratio Grid ratio read from the file.
 * @return Box specifying the subdomain index space.
 */
Box
read_subdomain_from_wrfinput (int /*lev*/,
                              const std::string& fname,
                              int& ratio);

/**
 * Compute the top height of the domain from WRF geopotential data.
 *
 * @param[in] mf_PH MultiFab storing WRF perturbation geopotential data.
 * @param[in] mf_PHB MultiFab storing WRF base-state geopotential data.
 * @param[in] domain Box holding the index space of the computational domain.
 * @return Height assigned to the top of the ERF domain.
 */
Real
compute_terrain_top_and_bottom (const MultiFab& mf_PH,
                                const MultiFab& mf_PHB,
                                const Box& domain);

/**
 * Initialize nodal terrain coordinates from WRF input data.
 *
 * @param lev Current level.
 * @param[in,out] geom Geometry object defining the domain.
 * @param[in] z_top Height assigned to the top of the ERF domain.
 * @param[in] subdomain Box specifying the index space to initialize.
 * @param[out] z_phys MultiFab specifying the node-centered z coordinates.
 * @param[in] NC_PH_fab MultiFab storing WRF perturbation geopotential data.
 * @param[in] NC_PHB_fab MultiFab storing WRF base-state geopotential data.
 * @param[in] terrain_reconstruction Average the wrfinput heights onto the nodes, or
 *                                  reconstruct the nodal surface from them (Exact or Lim4).
 */
void
init_terrain_from_wrfinput (int lev,
                            Geometry& geom,
                            const Real& z_top,
                            const Box& subdomain,
                            MultiFab* z_phys_nd,
                            const MultiFab& NC_PH_fab,
                            const MultiFab& NC_PHB_fab,
                            NodalTerrainReconstruction terrain_reconstruction);

/**
 * Interpolate a field read from a wrfinput file onto a vertical grid that is refined
 * relative to the one the file is written on.
 *
 * @param[in] crse_fab Fab holding the data on the file's vertical grid.
 * @param[out] fine_fab Fab to fill on this level's (vertically refined) grid.
 * @param[in] rr_z Vertical refinement ratio between the two.
 */
void
refine_fab_in_z (const FArrayBox& crse_fab,
                 FArrayBox& fine_fab,
                 int rr_z);

/**
 * Initialize hydrostatic base state data from a WRF dataset.
 *
 * The profile is built analytically from the six WRF reference-state parameters
 * and the ERF cell-centered heights; PB and ALB from the file are not used.
 *
 * @param[in] subdomain Box specifying the index space to initialize.
 * @param[in] l_rdOcp Constant $R_d/c_p$ (currently unused; the constexpr RdoCp is used instead).
 * @param[out] p_hse MultiFab holding the hydrostatic base state pressure.
 * @param[out] pi_hse MultiFab holding the hydrostatic base state Exner pressure.
 * @param[out] th_hse MultiFab holding the hydrostatic base state potential temperature.
 * @param[out] qv_hse MultiFab holding the hydrostatic base state qv.
 * @param[out] r_hse MultiFab holding the hydrostatic base state density.
 * @param[in] mf_PB MultiFab holding WRF data specifying base state pressure (currently unused).
 * @param[in] mf_ALB MultiFab holding inverse density perturbation data (currently unused).
 * @param[in] z_phys_cc Cell-centered z-coordinate MultiFab; required, must not be null.
 * @param[in] bsp Reference-state parameters and the layer interfaces derived from them;
 *                set_layer_interfaces() must already have been called on it.
 */
void
init_base_state_from_wrfinput (const Box& subdomain,
                               const Real& l_rdOcp,
                               MultiFab& p_hse,
                               MultiFab& pi_hse,
                               MultiFab& th_hse,
                               MultiFab& qv_hse,
                               MultiFab& r_hse,
                               MultiFab& mf_PB,
                               MultiFab* mf_ALB,
                               MultiFab* z_phys_cc,
                               const BaseStateParams& bsp);

/**
 * Read start_time from the first WRF input file.
 *
 * @param lev Integer specifying the current level
 * @param fname Path to the WRF input file
 * @return Epoch time read from the file
 */
double
read_start_time_from_wrfinput (int lev, const std::string& fname)
{
    double NC_epochTime = 0.0;
    const std::string dateTimeFormat = "%Y-%m-%d_%H:%M:%S";

    if (ParallelDescriptor::IOProcessor()) {
        // Read the time stamps
        using CharArray = NDArray<char>;
        Vector<CharArray> array_ts(1);
        Vector<int> success(1);
        ReadNetCDFFile(fname, {"Times"}, array_ts, success);

        auto dateStrLen = array_ts[0].get_vshape()[1];
        const char* time_stamp_data = array_ts[0].get_data();

        std::string date(time_stamp_data, time_stamp_data + dateStrLen);

        auto epochTime = getEpochTime(date, dateTimeFormat);
        Print() << "  wrfinput datetime 0 : " << date << " " << epochTime << std::endl;
        NC_epochTime = static_cast<double>(epochTime);

        Print() << "Have read start_time string at level "<< lev << " is " << date << std::endl;
        Print() << "Have read start_time number at level "<< lev << " is " << NC_epochTime << std::endl;
    }

    ParallelDescriptor::Bcast(&NC_epochTime,1,ParallelDescriptor::IOProcessorNumber());

    return NC_epochTime;
}

/**
 * Read WRF base-state thermodynamic parameters from a NetCDF file.
 *
 * @param fname Path to the WRF input file
 * @param bsp Reference-state parameters to fill; any value the file does not supply
 *            (or supplies as invalid) keeps the value bsp already held.
 */
void
read_base_state_params_from_wrfinput (const std::string& fname,
                                      BaseStateParams& bsp)
{
    Real& T00       = bsp.T00;
    Real& P00       = bsp.P00;
    Real& TLP       = bsp.TLP;
    Real& TISO      = bsp.TISO;
    Real& TLP_STRAT = bsp.TLP_STRAT;
    Real& P_STRAT   = bsp.P_STRAT;

    if (ParallelDescriptor::IOProcessor()) {
        auto ncf = ncutils::NCFile::open(fname, NC_CLOBBER | NC_NETCDF4);

        // Remember what was passed in so we can fall back to it below
        const Real T00_def = T00;
        const Real P00_def = P00;
        const Real TLP_def = TLP;
        const Real TISO_def = TISO;
        const Real TLP_STRAT_def = TLP_STRAT;
        const Real P_STRAT_def   = P_STRAT;

        std::vector<size_t> shape;
        std::vector<size_t> start;
        auto read_scalar = [&] (const std::string& name, Real& val)
        {
            if (!ncf.has_var(name)) return;
            Print() << "Reading " << name << " from wrfinput\n";
            shape = ncf.var(name).shape();
            start.clear();
            start.resize(shape.size(), 0);
            ncf.var(name).get(&val, start, shape);
        };

        read_scalar("T00"      , T00);
        read_scalar("P00"      , P00);
        read_scalar("TLP"      , TLP);
        read_scalar("TISO"     , TISO);
        read_scalar("TLP_STRAT", TLP_STRAT);
        read_scalar("P_STRAT"  , P_STRAT);

        ncf.close();

        // Idealized WRF cases (and some hand-built wrfinput files) declare these
        // variables but leave them zero-filled.  T00 and P00 are an absolute
        // temperature and pressure, and TLP is the lapse rate that the closed-form
        // p(z) inversion in init_base_state_from_wrfinput divides by, so a
        // non-positive value of any of the three leaves us with no usable
        // reference profile: TLP == 0 makes the inversion NaN and TLP < 0 flips the
        // sign of the quadratic root it takes.  If any of them is bad we discard
        // the whole group and keep the defaults.  (TLP_STRAT and P_STRAT may
        // legitimately be zero -- that just disables the stratospheric layer -- so
        // they are only reset alongside a bad T00/P00/TLP.)
        const bool params_ok = std::isfinite(T00)  && (T00  > Real(0)) &&
                               std::isfinite(P00)  && (P00  > Real(0)) &&
                               std::isfinite(TLP)  && (TLP  > Real(0)) &&
                               std::isfinite(TISO) && std::isfinite(TLP_STRAT) &&
                               std::isfinite(P_STRAT);

        if (!params_ok) {
            Print() << "WARNING: WRF base state parameters read from " << fname
                    << " are invalid: (T00, P00, TLP, TISO, TLP_STRAT, P_STRAT) = ("
                    << T00 << ", " << P00 << ", " << TLP << ", " << TISO << ", "
                    << TLP_STRAT << ", " << P_STRAT << ")\n";
            Print() << "         T00, P00 and TLP must all be positive and finite; "
                       "reverting to ERF defaults.\n";
            Print() << "         NOTE: the base state is built entirely from these six "
                       "parameters -- PB and ALB in the file are not used -- so the "
                       "resulting base state is synthetic and may be inconsistent with "
                       "the state read from " << fname << ".\n";
            T00 = T00_def;   P00 = P00_def;   TLP = TLP_def;
            TISO = TISO_def; TLP_STRAT = TLP_STRAT_def; P_STRAT = P_STRAT_def;
        }

        // WRF evaluates the reference temperature as max(TISO, T00 + TLP*ln(p/P00)),
        // so iso_temp == 0 there simply means "no isothermal cap".  ERF instead
        // inverts each layer analytically and divides by TISO inside the isothermal
        // layer, so a non-positive TISO would be a division by zero (and, taken
        // literally, a profile running down to 0 K).  The tropospheric parameters
        // this file supplies are still good, so keep them and cap with the ERF
        // default rather than discarding the whole group.
        if (params_ok && (TISO <= Real(0))) {
            Print() << "WARNING: TISO read from " << fname << " is " << TISO
                    << "; using the ERF default isothermal cap of " << TISO_def
                    << " K and keeping T00, P00 and TLP from the file.\n";
            TISO = TISO_def;
        }

        Print() << "WRF base state parameters (T00, P00, TLP, TISO, TLP_STRAT, P_STRAT) are: ("
                << T00 << ", " << P00 << ", " << TLP << ", " << TISO << ", " << TLP_STRAT << ", "
                << P_STRAT << ") \n";
    }

    ParallelDescriptor::Bcast(&T00,1,ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&P00,1,ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&TLP,1,ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&TISO,1,ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&TLP_STRAT,1,ParallelDescriptor::IOProcessorNumber());
    ParallelDescriptor::Bcast(&P_STRAT,1,ParallelDescriptor::IOProcessorNumber());
}

namespace erf_detail_InitFromWRFInput {

/**
 * @brief Domain-mean layer thickness of the file's vertical grid, level by level.
 *
 * The returned profile is what the ERF vertical grid is built from.  Averaging over the
 * horizontal is the point, not an approximation: a wrfinput column's layer thicknesses vary by
 * tens of percent from column to column aloft -- 63% at k = 100 on the WPS test case -- because
 * the coordinate is pressure-based, and that horizontal raggedness is exactly what ERF does not
 * want in its mesh.  The mean over the domain is smooth in k, so taking it keeps the file's
 * vertical *distribution* while discarding its horizontal *raggedness*.
 *
 * The average is over the columns this level actually has, not over the columns the domain
 * would have.  A level whose grids cover only part of the domain -- a nest, which is exactly
 * the lev > 0 wrfinput case -- would otherwise have every thickness scaled down by the
 * fraction of the domain it covers, which is not a vertical grid at all.  Averaging over the
 * nest's own columns instead gives the nest's own vertical distribution, which is the right
 * profile for the nest's own mesh.
 *
 * ncol_min is how many columns the thinnest-sampled layer saw.  A nest that stops below the
 * domain top leaves the layers above it with no columns whatsoever, and ncol_min is zero:
 * there is no profile to be had there and the caller has to build the grid another way.
 *
 * mf_PH and mf_PHB are z-face MultiFabs whose valid boxes share faces with their vertical
 * neighbors, so the sum is accumulated over the cells each box bounds rather than over its
 * faces, which tile the domain exactly.
 *
 * @param[in]  mf_PH    perturbation geopotential on z-faces
 * @param[in]  mf_PHB   base-state geopotential on z-faces
 * @param[in]  geom     geometry of the level
 * @param[out] ncol_min fewest columns any one layer was averaged over
 * @return mean thickness of each of the domain's layers, length Domain().length(2)
 */
amrex::Vector<amrex::Real>
wrf_mean_layer_thickness (const MultiFab& mf_PH,
                          const MultiFab& mf_PHB,
                          const Geometry& geom,
                          Long& ncol_min)
{
    const Box& domain = geom.Domain();
    const int  klo    = domain.smallEnd(2);
    const int  nlay   = domain.length(2);

    Gpu::DeviceVector<Real> d_sum(nlay, zero);
    Real* dptr = d_sum.dataPtr();

    Vector<Long> ncol(nlay, 0);

    for (MFIter mfi(mf_PH); mfi.isValid(); ++mfi)
    {
        Box bx = mfi.validbox();
        bx.setBig(2, bx.bigEnd(2)-1);   // the cells this z-face box bounds
        if (!bx.ok()) { continue; }

        // Count the columns this box contributes to each of the layers it spans.  Boxes
        // stacked in z share an (i,j) footprint, so the count has to be per layer: for any
        // one layer exactly one box of each vertical stack contributes.
        const Long nxy = static_cast<Long>(bx.length(0)) * static_cast<Long>(bx.length(1));
        for (int k(bx.smallEnd(2)); k<=bx.bigEnd(2); ++k) { ncol[k-klo] += nxy; }

        const Array4<const Real>&  ph_arr = mf_PH.const_array(mfi);
        const Array4<const Real>& phb_arr = mf_PHB.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real dz = ( (ph_arr(i,j,k+1) + phb_arr(i,j,k+1))
                            - (ph_arr(i,j,k  ) + phb_arr(i,j,k  )) ) / CONST_GRAV;
            Gpu::Atomic::AddNoRet(&dptr[k-klo], dz);
        });
    }
    Gpu::streamSynchronize();

    Vector<Real> prof(nlay);
    Gpu::copy(Gpu::deviceToHost, d_sum.begin(), d_sum.end(), prof.begin());
    ParallelDescriptor::ReduceRealSum(prof.dataPtr(), nlay);
    ParallelDescriptor::ReduceLongSum(ncol.dataPtr(), nlay);

    ncol_min = std::numeric_limits<Long>::max();
    for (int k(0); k<nlay; ++k) {
        ncol_min = std::min(ncol_min, ncol[k]);
        prof[k]  = (ncol[k] > 0) ? prof[k] / static_cast<Real>(ncol[k]) : zero;
    }

    return prof;
}

/**
 * @brief Thickest first layer of the file's vertical grid over the columns this level holds.
 *
 * Only the geometric-stretch construction of zlevels_stag needs it, as its dz0.
 *
 * @param[in] mf_PH  perturbation geopotential on z-faces
 * @param[in] mf_PHB base-state geopotential on z-faces
 * @param[in] klo    index of the surface z-face
 * @return the largest z(klo+1) - z(klo) over every column
 */
Real
wrf_max_first_layer_thickness (const MultiFab& mf_PH,
                               const MultiFab& mf_PHB,
                               int klo)
{
    ReduceOps<ReduceOpMax> reduce_op;
    ReduceData<Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(mf_PH); mfi.isValid(); ++mfi)
    {
        const Box& vbx = mfi.validbox();
        if (klo < vbx.smallEnd(2) || klo+1 > vbx.bigEnd(2)) { continue; }

        const Array4<const Real>&  ph_arr = mf_PH.const_array(mfi);
        const Array4<const Real>& phb_arr = mf_PHB.const_array(mfi);
        reduce_op.eval(makeSlab(vbx,2,klo), reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            return { ( (ph_arr(i,j,k+1) + phb_arr(i,j,k+1))
                     - (ph_arr(i,j,k  ) + phb_arr(i,j,k  )) ) / CONST_GRAV };
        });
    }

    Real dz0_max = amrex::get<0>(reduce_data.value(reduce_op));
    ParallelAllReduce::Max(dz0_max, ParallelContext::CommunicatorAll());
    return dz0_max;
}

/** Replace PSFC values in the requested covered region with the reference pressure. */
void
replace_covered_psfc_with_p0 (MultiFab& mf_PSFC, const Box& region, Real p0)
{
    for (MFIter mfi(mf_PSFC, false); mfi.isValid(); ++mfi) {
        const Box covered = mfi.fabbox() & region;
        if (covered.ok()) {
            const auto psfc_arr = mf_PSFC.array(mfi);
            ParallelFor(covered, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                psfc_arr(i,j,k) = p0;
            });
        }
    }
    Gpu::streamSynchronize();
}

} // namespace
using namespace erf_detail_InitFromWRFInput;

/**
 * ERF function that initializes data from a WRF dataset
 *
 * @param lev Integer specifying the current level
 * @param mf_PSFC MultiFab storing surface pressure for this level
 * @param read_atmos_state If true, read and remap the atmospheric state, build the base
 *                         state and read the boundary data as well as the surface fields.
 *                         If false, read only the surface fields and build the terrain from
 *                         them, leaving the atmospheric state for the caller to fill by
 *                         interpolation from the coarse level.
 */
void
ERF::init_from_wrfinput (int lev, MultiFab& mf_PSFC_lev, bool read_atmos_state)
{
    if (nc_init_file.empty()) {
        amrex::Error("NetCDF initialization file name must be provided via input");
    }

    // Leaving the atmospheric state to the caller only makes sense at a level that has a
    // coarser level to interpolate from; at level 0 there would be nothing to fill it with.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(read_atmos_state || lev > 0,
        "init_from_wrfinput: the atmospheric state can only be left to the caller at lev > 0");

    // The vertical remap below starts each column search at the domain bottom, so in a
    // level 0 split in z it would read outside the fabs of every box above the bottom one
    // (the base-state rebalance would then abort on the same boxes).  The wrfbdy conversion
    // makes the same assumption.  Fail before anything is read.
    if (lev == 0) {
        const Box& dom = geom[0].Domain();
        const BoxArray& ba = vars_new[0][Vars::cons].boxArray();
        for (int ib = 0; ib < ba.size(); ++ib) {
            if (ba[ib].smallEnd(2) != dom.smallEnd(2) || ba[ib].bigEnd(2) != dom.bigEnd(2)) {
                Abort("init_from_wrfinput requires every level-0 grid to span the full domain "
                      "height; keep amr.no_box_split_dir = 2 (the ERF default) instead of " +
                      std::to_string(no_box_split_dir) + ", or set amr.max_grid_size_z >= the "
                      "full vertical domain extent.");
            }
        }
    }

    bool use_moist = (solverChoice.moisture_type != MoistureType::None) && read_atmos_state;
    bool use_lsm   = (solverChoice.lsm_type != LandSurfaceType::None);

    // *** FArrayBox's at this level for holding the INITIAL data
    //
    // The atmospheric fields are read only when we are filling the atmospheric state here.
    // On the interp_atmos_from_coarse path they are supplied by FillCoarsePatch instead, so
    // reading them would cost a NetCDF read and a MultiFab per field and then throw the
    // result away.  The surface fields below are read on both paths.
    Vector<std::string> NC_names;
    if (read_atmos_state) {
        NC_names.push_back("ALB");   // DO RHO FIRST
        NC_names.push_back("AL");    // DO RHO FIRST
        NC_names.push_back("ALT");   // DO RHO FIRST
        NC_names.push_back("U");
        NC_names.push_back("V");
        NC_names.push_back("W");
        NC_names.push_back("THM");
    }
    NC_names.push_back("PH");
    NC_names.push_back("PHB");
    if (read_atmos_state) {
        NC_names.push_back("PB");
        NC_names.push_back("P");
    }
    NC_names.push_back("PSFC");
    NC_names.push_back("MUB");
    NC_names.push_back("MAPFAC_U");
    NC_names.push_back("MAPFAC_V");
    NC_names.push_back("MAPFAC_M");
    NC_names.push_back("SST");
    NC_names.push_back("TSK");
    NC_names.push_back("LANDMASK");
    NC_names.push_back("C1H");
    NC_names.push_back("C2H");
    // The full-level hybrid coefficients are needed only to decouple the level-0 wrfbdy data
    if (lev == 0) {
        NC_names.push_back("C1F");
        NC_names.push_back("C2F");
    }
    NC_names.push_back("RDNW");
    NC_names.push_back("XLAT");
    NC_names.push_back("XLONG");
    if (use_moist) {
        NC_names.push_back("QVAPOR");
        NC_names.push_back("QCLOUD");
        if (solverChoice.moisture_indices.qi >= 0) {
            NC_names.push_back("QICE");
        }
        if (solverChoice.moisture_indices.qr >= 0) {
            NC_names.push_back("QRAIN");   // 26
        }
        if (solverChoice.moisture_indices.qs >= 0) {
            NC_names.push_back("QSNOW");
        }
        if (solverChoice.moisture_indices.qg >= 0) {
            NC_names.push_back("QGRAUP");
        }
    }
    NC_names.push_back("IVGTYP");
    NC_names.push_back("ISLTYP");     // 28
    if (use_lsm) {
        NC_names.push_back("TSLB");   // 29
        NC_names.push_back("SMOIS");  // 30
        NC_names.push_back("SH2O");   // 31
        NC_names.push_back("LAI");    // 32
        NC_names.push_back("ZS");     // 33
        NC_names.push_back("DZS");    // 34
        NC_names.push_back("VEGFRA"); // 35
        NC_names.push_back("TMN");    // 36
        NC_names.push_back("SHDMIN"); // 37
        NC_names.push_back("SHDMAX"); // 38

        // --- debugging ---
        // print LSM varname->WRF input name map
        auto &lsm_wrfmap = lsm.Get_WRFInputNames();
        for (const auto &[wrfname, lsmname] : lsm_wrfmap) {
            amrex::Print() << " LSM input for WRF name '" << wrfname << "' -> '" << lsmname << "'" << std::endl;
        }
        // ---

        if (lsm_wrfmap.size() == 0) {
            amrex::Print() << "Warning: LSM model is being used, but no mapping is defined to fill its variables from WRFinput!" << std::endl;
        }
    }

    // The land and soil fields that no land model takes. They are asked for when the
    // two-stream force-restore balance evolves the surface without a land model, each of
    // them is optional, and they go to wrf_surface_fields as the file gives them.
    // A level put together from several files takes each file's part; a field that the
    // files do not give on every column of the level is reported and not held.
    const bool read_surface_fields = reads_wrf_surface_fields();
    const bool read_building_heights = reads_wrf_building_heights(lev);
    const bool read_any_surface_fields = read_surface_fields || read_building_heights;
    wrf_surface_fields.clear(lev);
    if (read_any_surface_fields) {
        for (const auto& d : WRFSurfaceFields::catalog()) {
            const bool building = (d.id == WRFSurfaceFields::Field::BuildingHeights);
            if ((building && read_building_heights) || (!building && read_surface_fields)) {
                NC_names.push_back(d.nc_name);
            }
        }
    }
    int nvar = NC_names.size();

    auto& lev_new = vars_new[lev];

    // NOTE: These temporaries keep us from overwriting the lev==0 wrf data that is
    //       stored for the BDY operations.
    // Each is set when the matching variable is read below; the code that uses
    // them is guarded by the flag that the read sets, so start them at null
    // rather than leaving them indeterminate.
    MultiFab* mf_C1H  = nullptr;
    MultiFab* mf_C2H  = nullptr;
    MultiFab* mf_RDNW = nullptr;
    MultiFab* mf_MUB  = nullptr;
    MultiFab* mf_PHB  = nullptr;
    MultiFab  C1H_tmp;
    MultiFab  C2H_tmp;
    MultiFab  RDNW_tmp;
    MultiFab  MUB_tmp;
    MultiFab  PHB_tmp;

    MultiFab mf_PH, mf_PB, mf_P;      // For geopotential and base state
    std::unique_ptr<MultiFab> mf_ALB; // For density

    // **************************************************************************
    // Read the six parameters that define the analytic reference profile.
    //
    // These are read from the LEVEL 0 file only, and every finer level then uses the
    // level-0 values.  The whole base state is built from these six numbers, so two
    // levels that disagree about them cannot have base states that agree across the
    // coarse/fine interface -- and a nested wrfinput file very often does disagree,
    // because idealized and hand-built files routinely declare T00/P00/TLP but leave
    // them zero-filled, in which case read_base_state_params_from_wrfinput falls back
    // to the ERF defaults.  Previously each level read its own file and could silently
    // end up on a different profile than its parent.
    //
    // If the file at this level does carry its own values and they differ from level
    // zero's, say so rather than picking one silently.
    // **************************************************************************
    if (lev == 0) {
        read_base_state_params_from_wrfinput(nc_init_file[lev][0], wrf_bsp);
        wrf_bsp.set_layer_interfaces();
    } else {
        for (int idx = 0; idx < num_boxes_at_level[lev]; ++idx) {
            BaseStateParams lev_bsp;
            read_base_state_params_from_wrfinput(nc_init_file[lev][idx], lev_bsp);
            if (!lev_bsp.same_params_as(wrf_bsp)) {
                Print() << "WARNING: the base state parameters in " << nc_init_file[lev][idx]
                        << " differ from those at level 0:\n";
                Print() << "         level " << lev << " file: (T00, P00, TLP, TISO, TLP_STRAT, P_STRAT) = ("
                        << lev_bsp.T00 << ", " << lev_bsp.P00 << ", " << lev_bsp.TLP << ", "
                        << lev_bsp.TISO << ", " << lev_bsp.TLP_STRAT << ", " << lev_bsp.P_STRAT << ")\n";
                Print() << "         level 0     : (T00, P00, TLP, TISO, TLP_STRAT, P_STRAT) = ("
                        << wrf_bsp.T00 << ", " << wrf_bsp.P00 << ", " << wrf_bsp.TLP << ", "
                        << wrf_bsp.TISO << ", " << wrf_bsp.TLP_STRAT << ", " << wrf_bsp.P_STRAT << ")\n";
                Print() << "         Using the level 0 values at every level, so that the base states "
                           "of the two levels are built from one reference profile.\n";
            }
        }
    }
    AMREX_ALWAYS_ASSERT(wrf_bsp.is_set);

    // **************************************************************************
    // Vertical refinement of this level's grid relative to the wrfinput files.
    //
    // A WRF nest is refined in the horizontal only: wrfinput_d02 carries exactly the
    // eta levels of wrfinput_d01, so every file in the set is written on level 0's
    // vertical grid.  If the ref_ratio in the inputs file asks for refinement in z as
    // well, then this level's grid has rr_z times as many layers as the file we are
    // about to read, and each field has to be interpolated onto that finer grid as it
    // is read in.  The ratio to undo is therefore the cumulative one from level 0 up
    // to this level, not just the ratio across the last coarse/fine interface.
    // **************************************************************************
    int rr_z = 1;
    for (int l = 0; l < lev; ++l) { rr_z *= ref_ratio[l][2]; }
    if (rr_z > 1) {
        Print() << "Level " << lev << " is refined by " << rr_z << " in the vertical relative to "
                << "the wrfinput files; each field read from the file will be interpolated onto "
                << "the refined vertical grid, and the terrain, the state and the base state will "
                << "all be built there.\n";
    }

    // Temporary MFs for derived quantities
    auto& ba    = lev_new[Vars::cons].boxArray();
    auto& dm    = lev_new[Vars::cons].DistributionMap();
    IntVect ng  = lev_new[Vars::cons].nGrowVect();
    IntVect ngz = (z_phys_nd[lev]) ? z_phys_nd[lev]->nGrowVect() : IntVect(0); ngz[0] +=1; ngz[1] += 1;
    IntVect ngv = ng; ngv[2] = 0;

    bool compute_terrain_here = true;

    // **************************************************************************
    // Each rank reads from the file only the part of each field that its own grids
    // need, so that no rank (not even the I/O rank) ever holds a whole field.  The
    // consumers below fill the valid and ghost cells of this level's MultiFabs, in
    // places clamping the index to the domain, so a rank needs the cells covered by
    // its own boxes grown by the largest ghost width any of those MultiFabs carries.
    // **************************************************************************
    IntVect ng_read(0);
    for (int d = 0; d < 2; ++d) {
        ng_read[d] = amrex::max(ng[d], ngz[d], mapfac[lev][MapFacType::m_x]->nGrowVect()[d]) + 1;
    }
    const int myproc = ParallelDescriptor::MyProc();

    // The part of typed_fill (a box with the index type of the variable being read)
    // that this rank needs.  A rank with no boxes here still gets a single column, so
    // that every rank reads (and holds) something.
    auto local_region = [&] (const Box& typed_fill) -> Box
    {
        Box region;
        for (int i = 0; i < ba.size(); ++i) {
            if (dm[i] != myproc) { continue; }
            Box b = amrex::grow(ba[i], ng_read);
            b = amrex::convert(b, typed_fill.ixType());
            b.setRange(2, typed_fill.smallEnd(2), typed_fill.length(2));
            b &= typed_fill;
            if (b.ok()) { region = (region.ok()) ? region.minBox(b) : b; }
        }
        if (!region.ok()) {
            region = typed_fill;
            region.setBig(0, region.smallEnd(0));
            region.setBig(1, region.smallEnd(1));
        }
        return region;
    };

    // How many ranks may read the file at the same time
    int wrfinput_max_readers = 256;
    {
        ParmParse pp("erf");
        pp.query("wrfinput_max_readers", wrfinput_max_readers);
    }

    // Zero-initialize PSFC before reading sibling files so the post-loop all-zero
    // fallback never inspects uninitialized boxes.
    mf_PSFC_lev.setVal(zero);

    Print() << (read_atmos_state ? "Loading initial data" : "Loading surface data")
            << " from NetCDF file at level " << lev << "\n";
    for (int idx = 0; idx < num_boxes_at_level[lev]; idx++) {
        Print() << "Reading from file " << nc_init_file[lev][idx] << "\n";

        // Check if the density variable is available and uniquely defined
        // for this specific input file.
        int use_alt_density = CheckForDensity(nc_init_file[lev][idx]);

        // The file's box as the file gives it, and in the global ERF index space
        Box subdomain_to_read;
        const Box global_file_box = wrfinput_file_box(lev, idx, nullptr, &subdomain_to_read);
        Print() << "Box in file " << subdomain_to_read << "\n";
        // WRF parent starts are relative to the full parent file, whereas an ERF refinement
        // patch may cover only part of that file, so each variable is shifted by the file's
        // global origin rather than aligned with the patch.  wrfinput_var_box keeps this
        // horizontal low corner for every variable, including staggered and one-dimensional
        // fields.  A WRF nest carries the full eta column of its parent, so its k indices are
        // already those of the domain: there is no vertical shift at any level, also when
        // the refined region does not start at the bottom of the domain.
        const IntVect shift_by = erf_wrfinput::file_to_erf_shift(
            global_file_box, subdomain_to_read);

        Box subdomain_to_fill = boxes_at_level[lev][idx];
        Print() << "Box to fill " << subdomain_to_fill << "\n";

        int use_theta_m;
        check_wrfinput_geometry(lev, nc_init_file[lev][idx], geom[lev], use_theta_m);

        for (int ivar = 0; ivar < nvar; ++ ivar) {
            auto var_name = NC_names[ivar];

            // Once the density mode is selected, skip the unused path entirely.
            // This avoids trying to read optional density variables that are absent.
            bool skip_density_var =
                (use_alt_density == 1 && (var_name == "ALB" || var_name == "AL")) ||
                (use_alt_density == 0 &&  var_name == "ALT");
            if (skip_density_var) { continue; }

            Print() << "Checking for " << var_name << " ...";

            // Only the box the variable covers in the file is found here; the data is
            // read below, each rank reading just the part its own grids need.
            Box file_box;
            int success = wrfinput_var_box(subdomain_to_read, nc_init_file[lev][idx], var_name, file_box);
            Print() << (success ? " Reading  " : " Skipping ") << var_name << std::endl;

            // Holds this rank's part of the variable as read from the file; it is
            // released at the end of this iteration once its data has been copied into
            // this level's MultiFabs.
            FArrayBox var_fab_from_file;

            bool has_fallback_behavior =
                (var_name == "U")       || (var_name == "V")       || (var_name == "W")      ||
                (var_name == "THM")     || (var_name == "QVAPOR")  || (var_name == "QCLOUD") ||
                (var_name == "QICE")    || (var_name == "QRAIN")   || (var_name == "QSNOW")  ||
                (var_name == "QGRAUP")  || (var_name == "PH")      || (var_name == "PHB")    ||
                (var_name == "C1F")     || (var_name == "C2F");
            // With a land model these names are its required inputs; without one they
            // are the optional fields of wrf_surface_fields.
            const WRFSurfaceFields::Descriptor* sfc_desc =
                read_any_surface_fields ? WRFSurfaceFields::find(var_name) : nullptr;
            if (sfc_desc != nullptr) {
                const bool building =
                    (sfc_desc->id == WRFSurfaceFields::Field::BuildingHeights);
                if ((building && !read_building_heights) ||
                    (!building && !read_surface_fields)) {
                    sfc_desc = nullptr;
                }
            }
            const bool is_surface_field = (sfc_desc != nullptr);
            has_fallback_behavior = has_fallback_behavior || is_surface_field;
            if (!success && !has_fallback_behavior) {
                amrex::Abort(std::string("ERF::init_from_wrfinput: failed to read required variable " + var_name).c_str());
            }

            FArrayBox var_fab;
            FArrayBox var_fab_crse;

            // Number of z indices of the variable in the file (the soil layers of a soil
            // variable); the file's metadata, the same on every rank
            int file_nz = 1;

            if (success) {
                // The box the whole variable covers, in this level's index space
                Box var_box = erf_wrfinput::file_box_to_erf(file_box, shift_by);
                file_nz = var_box.length(2);


                // In the case where the array is 1D in the z-direction, the destination box needs to also
                //    be 1D in the z-direction, but with (i,j) corresponding to the low corner of the box
                //    to be filled
                int nx = var_box.length(0);
                int ny = var_box.length(1);
                int nz = var_box.length(2);
                const bool is_soil_var = WRFSurfaceFields::has_soil_layers(var_name) ||
                                         (var_name == "SH2O");
                Box subdomain_tmp(subdomain_to_fill);
                if (nx == 1 and ny == 1) {
                    subdomain_tmp.setBig(0,subdomain_tmp.smallEnd(0));
                    subdomain_tmp.setBig(1,subdomain_tmp.smallEnd(1));
                }
                // For 2D variables like MAPFAC_U, MAPFAC_V, PSFC, MUB, etc.: they sit at k = 0
                //    in the file, and in ba2d and every 2D field they are copied into, also
                //    when this level's region does not start at the bottom of the domain
                if (nz == 1) {
                    subdomain_tmp.setRange(2, var_box.smallEnd(2));
                }

                Box subdomain_to_fill_typed(convert(subdomain_tmp,var_box.ixType()));
                if (is_soil_var) {
                    // Soil k is independent of the atmospheric grid. In particular, a
                    // vertically refined atmospheric patch can have many more levels
                    // than the DZS/ZS soil column.
                    subdomain_to_fill_typed.setRange(2, var_box.smallEnd(2), nz);
                }

                // Only the part of the box to fill that this rank's own grids need
                Box local_to_fill = local_region(subdomain_to_fill_typed);

                // *********************************************************************
                // Decide whether this particular field has to be interpolated in the
                // vertical as it is read.
                //
                // Two kinds of field are read on the file's z indexing but must NOT be
                // refined: the surface fields, which carry a single z index, and the soil
                // fields, whose third index is a soil layer rather than an atmospheric
                // level even though their fab is staggered in z.
                // *********************************************************************
                const bool refine_in_z = (rr_z > 1) && (nz > 1) && !is_soil_var;

                Box subdomain_crse(local_to_fill);
                if (refine_in_z) {
                    subdomain_crse.coarsen(IntVect(1,1,rr_z));
                    //
                    // Grow by one layer of the file's grid at each end so that the fine
                    // cells at the bottom and at the top of the patch have both of the
                    // source values that bracket them.  This matters for a nest whose
                    // patch stops partway up the column -- the normal way to nest an LES
                    // region inside a mesoscale parent -- since without it the topmost
                    // fine cells would have to fall back on a one-sided value.  Clipping
                    // to the file's own z extent keeps us from asking for layers the file
                    // does not carry.
                    //
                    subdomain_crse.grow(2,1);
                    subdomain_crse.setSmall(2, amrex::max(subdomain_crse.smallEnd(2),
                                                          var_box.smallEnd(2)));
                    subdomain_crse.setBig  (2, amrex::min(subdomain_crse.bigEnd(2),
                                                          var_box.bigEnd(2)));
                }

#ifdef AMREX_USE_GPU
                var_fab.resize(local_to_fill, 1, amrex::The_Pinned_Arena());
                if (refine_in_z) { var_fab_crse.resize(subdomain_crse, 1, amrex::The_Pinned_Arena()); }
#else
                var_fab.resize(local_to_fill, 1);
                if (refine_in_z) { var_fab_crse.resize(subdomain_crse, 1); }
#endif

                // The file data lands in the coarse-in-z fab when this level's vertical
                // grid is refined relative to the file, and straight into the destination
                // otherwise.
                FArrayBox& read_fab = (refine_in_z) ? var_fab_crse : var_fab;

                // Read the columns of the file under read_fab, over the file's whole
                // vertical extent.  A field that is a single column in the file is read
                // whole, since it is spread over every (i,j) below.
                Box region_to_read(var_box);
                if (nx > 1 || ny > 1) {
                    for (int d = 0; d < 2; ++d) {
                        region_to_read.setRange(d, read_fab.box().smallEnd(d), read_fab.box().length(d));
                    }
                }
                region_to_read.shift(-shift_by);
                read_region_from_wrfinput(nc_init_file[lev][idx], var_name, file_box, region_to_read,
                                          var_fab_from_file, wrfinput_max_readers);
                if (var_fab_from_file.box().ok()) { var_fab_from_file.shift(shift_by); }

                Box intersection = read_fab.box() & var_fab_from_file.box();
                if (intersection.ok()) {
                    // When we are about to interpolate in the vertical, every cell of the
                    // coarse-in-z fab has to have come from the file: the interpolation
                    // clamps at the ends of that fab, so a plane left uninitialized here
                    // would be smeared into the refined data rather than simply dropped.
                    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!refine_in_z || intersection.contains(read_fab.box()),
                                                     "ERF::init_from_wrfinput: the wrfinput file does not "
                                                     "cover the region needed to refine this level in the vertical");
                    read_fab.template copy<RunOn::Device>(var_fab_from_file,intersection,0,intersection,0,1);
                } else if (nx == 1 and ny == 1) {
                    //
                    // A column that the file holds at (0,0) but that we hold at this box's
                    // (i,j).  Shift the source onto the destination column and copy the z
                    // range the two have in common; when this level's patch spans the whole
                    // column that is the entire fab, and when it stops partway up it is the
                    // part of the file that the patch actually covers.
                    //
                    Print() << " Copying 1D FAB from " << var_fab_from_file.box()
                            << " to " << read_fab.box() << std::endl;
                    IntVect shift_ij(AMREX_D_DECL(read_fab.box().smallEnd(0) - var_fab_from_file.box().smallEnd(0),
                                                  read_fab.box().smallEnd(1) - var_fab_from_file.box().smallEnd(1),
                                                  0));
                    var_fab_from_file.shift(shift_ij);
                    Box isect_1d = read_fab.box() & var_fab_from_file.box();
                    if (isect_1d.ok()) {
                        read_fab.template copy<RunOn::Device>(var_fab_from_file,isect_1d,0,isect_1d,0,1);
                    }
                    var_fab_from_file.shift(-shift_ij);
                } else {
                    Print() <<"read_fab.box()          " << read_fab.box() << std::endl;
                    Print() <<"var_fab_from_file.box() " << var_fab_from_file.box() << std::endl;
                    amrex::Error("ERF::init_from_wrfinput: Region we want not contained in region we have");
                }

                if (refine_in_z) {
                    refine_fab_in_z(var_fab_crse, var_fab, rr_z);
                }
            }

            // Initialize rho =  1/(ALB + AL)
            if ( (use_alt_density == 0) && (var_name == "ALB") ) {
                if (!mf_ALB) {
                    mf_ALB = std::make_unique<MultiFab>(ba,dm,1,ng);
                }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi )
                {
                    FArrayBox &cons_fab = lev_new[Vars::cons][mfi];
                    const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                        cons_fab.box(), mfi.validbox(), subdomain_to_fill);
                    const Box isect = fill_bx & var_fab.box();
                    if (!isect.ok()) { continue; }
                    cons_fab.template copy<RunOn::Device>(var_fab, isect, 0, isect, Rho_comp, 1);
                    FArrayBox &ALB_fab = (*mf_ALB)[mfi];
                    ALB_fab.template copy<RunOn::Device>(var_fab, isect, 0, isect, 0, 1);
                }

            } if ( (use_alt_density == 0) && (var_name == "AL") ) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi )
                {
                    FArrayBox &cons_fab = lev_new[Vars::cons][mfi];

                    // Invert exactly the region that received data from this file: the copy
                    // of "ALB" and the plus of "AL" both act on fill_bx & var_fab.box(),
                    // which includes the ghost cells lying inside the region read from this file
                    // while leaving sibling-nest boxes untouched.
                    const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                        cons_fab.box(), mfi.validbox(), subdomain_to_fill);
                    Box vbx = fill_bx & var_fab.box();
                    if (!vbx.ok()) { continue; }

                    // Add "AL" to "ALB" before inverting
                    cons_fab.template   plus<RunOn::Device>(var_fab, vbx, vbx, 0, Rho_comp, 1);
                    cons_fab.template invert<RunOn::Device>(one, vbx, Rho_comp, 1);
                }
            }

            // OR Initialize rho =  1/ALT
            if ( (use_alt_density == 1) && (var_name == "ALT") ) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi )
                {
                    FArrayBox &cons_fab = lev_new[Vars::cons][mfi];

                    // See the note in the ALB/AL branch above: invert exactly the region
                    // the copy below writes, so the in-domain ghost cells hold density
                    // rather than specific volume, and sibling-nest boxes are skipped.
                    const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                        cons_fab.box(), mfi.validbox(), subdomain_to_fill);
                    Box vbx = fill_bx & var_fab.box();
                    if (!vbx.ok()) { continue; }

                    // "ALT" holds the full 1/density so we can invert here
                    cons_fab.template copy<RunOn::Device>(var_fab, vbx, 0, vbx, Rho_comp, 1);
                    cons_fab.template invert<RunOn::Device>(one, vbx, Rho_comp, 1);
                }
            }

            if ( var_name == "THM") {
                const Real wrf_theta_ref = Real(300.0);
                var_fab.template plus<RunOn::Device>(wrf_theta_ref);
            }

            // Initialize velocities
            if ( var_name == "U"      ||
                 var_name == "V"      ||
                 var_name == "W")
            {
                const IndexType vel_type = (var_name == "U") ? IndexType(IntVect(1,0,0)) :
                                           (var_name == "V") ? IndexType(IntVect(0,1,0)) :
                                                               IndexType(IntVect(0,0,1));
                const Box sub_vel = convert(subdomain_to_fill, vel_type);
                for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi )
                {
                    // The enclosing test admits only U, V and W, so the last
                    // case is W and cur_fab is always set.
                    FArrayBox* cur_fab = (var_name == "U") ? &lev_new[Vars::xvel][mfi] :
                                         (var_name == "V") ? &lev_new[Vars::yvel][mfi] :
                                                             &lev_new[Vars::zvel][mfi];
                    const Box vel_vbx = convert(mfi.validbox(), vel_type);
                    const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                        cur_fab->box(), vel_vbx, sub_vel);
                    if (!fill_bx.ok()) { continue; }

                    if (success) {
                        const Box isect = fill_bx & var_fab.box();
                        if (isect.ok()) {
                            cur_fab->template copy<RunOn::Device>(var_fab, isect, 0, isect, 0, 1);
                        }
                    } else {
                        amrex::Print() << "Setting " << var_name << " to 0 since we couldn't read it in ... DONE" << std::endl;
                        cur_fab->template setVal<RunOn::Device>(0, fill_bx, 0, 1);
                    }
                } // mfi
            }

            // Initialize cell-centered variables that need to be density-weighted
            if ( var_name == "THM"     ||
                 var_name == "QVAPOR"  ||
                 var_name == "QCLOUD"  ||
                 var_name == "QICE"    ||
                 var_name == "QRAIN"   ||
                 var_name == "QSNOW"   ||
                 var_name == "QGRAUP" )
            {
                AMREX_ALWAYS_ASSERT(micro->Get_Qstate_NonMoist_Size() == 0);

                int icomp = -1;
                if (var_name == "THM") {
                    icomp    = RhoTheta_comp;
                } else if (var_name == "QVAPOR") {
                    icomp    = solverChoice.moisture_indices.qv;
                } else if (var_name == "QCLOUD") {
                    icomp    = solverChoice.moisture_indices.qc;
                } else if (var_name == "QICE") {
                    icomp    = solverChoice.moisture_indices.qi;
                } else if (var_name == "QRAIN") {
                    icomp    = solverChoice.moisture_indices.qr;
                } else if (var_name == "QSNOW") {
                    icomp    = solverChoice.moisture_indices.qs;
                } else if (var_name == "QGRAUP") {
                    icomp    = solverChoice.moisture_indices.qg;
                }
                // Note: RhoQ7-RhoQ9 (nc, nn, nr for WDM6) or RhoQ7-RhoQ11 (nc, ni, nr, ns, ng for Morrison)
                // start at zero and are diagnosed/initialized by the microphysics scheme

                // INITIAL DATA common for "ideal" as well as "real" simulation
                // Don't tile this since we are operating on full FABs in this routine
                if (success)
                {
                    for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi )
                    {
                        FArrayBox& cons_fab = lev_new[Vars::cons][mfi];
                        const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                            cons_fab.box(), mfi.validbox(), subdomain_to_fill);
                        const Box isect = fill_bx & var_fab.box();
                        if (!isect.ok()) { continue; }
                        cons_fab.template copy<RunOn::Device>(var_fab, isect, 0, isect, icomp, 1);
                        // Multiply by density only on the cells filled by this file so
                        // earlier sibling nests are never multiplied twice.
                        cons_fab.template mult<RunOn::Device>(cons_fab, isect, isect, Rho_comp, icomp, 1);
                    }

                    if (use_theta_m && (var_name == "QVAPOR")) {
                        // Now, we can calculate theta = thm / (1 + R_v/R_d * Qv)
                        var_fab.template mult<RunOn::Device>(RvoRd);
                        var_fab.template plus<RunOn::Device>(one);
                        var_fab.template invert<RunOn::Device>(one);
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                        for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi )
                        {
                            FArrayBox& cons_fab = lev_new[Vars::cons][mfi];
                            const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                                cons_fab.box(), mfi.validbox(), subdomain_to_fill);
                            const Box isect = fill_bx & var_fab.box();
                            if (!isect.ok()) { continue; }
                            cons_fab.template mult<RunOn::Device>(var_fab, isect, isect, 0, RhoTheta_comp, 1);
                        }
                    } // use_theta_m

                } else {
                    if (icomp >= 0 && icomp < lev_new[Vars::cons].nComp()) {
                        amrex::Print() << "Setting " << var_name << " to 0 since we couldn't read it in ... DONE" << std::endl;
                        for ( MFIter mfi(lev_new[Vars::cons], false); mfi.isValid(); ++mfi )
                        {
                            FArrayBox& cons_fab = lev_new[Vars::cons][mfi];
                            const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                                cons_fab.box(), mfi.validbox(), subdomain_to_fill);
                            if (fill_bx.ok()) {
                                cons_fab.template setVal<RunOn::Device>(0, fill_bx, icomp, 1);
                            }
                        }
                    } else {
                        amrex::Print() << "Ignoring " << var_name << " since we aren't using it ... DONE" << std::endl;
                    }
                }

                var_fab.clear();
            } // valid var (not rho)

          bool lat_periodic = (geom[lev].isPeriodic(0) && geom[lev].isPeriodic(1));
          const Box sub2d = makeSlab(subdomain_to_fill, 2, 0);
          const int src_ilo = var_fab.box().ok() ? var_fab.box().smallEnd(0) : subdomain_to_fill.smallEnd(0);
          const int src_ihi = var_fab.box().ok() ? var_fab.box().bigEnd(0)   : subdomain_to_fill.bigEnd(0);
          const int src_jlo = var_fab.box().ok() ? var_fab.box().smallEnd(1) : subdomain_to_fill.smallEnd(1);
          const int src_jhi = var_fab.box().ok() ? var_fab.box().bigEnd(1)   : subdomain_to_fill.bigEnd(1);

          if ( var_name == "PH" ) {
              if (success) {
                  // NOTE: We call FillBoundary on mf_PH after all files are read
                  auto& ba_w = lev_new[Vars::zvel].boxArray();
                  if (mf_PH.empty()) {
                      mf_PH.define(ba_w, dm, 1, IntVect(ngz[0],ngz[1],0));
                  }
                  const Box sub_w = convert(subdomain_to_fill, IntVect(0,0,1));
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                  for ( MFIter mfi(mf_PH, false); mfi.isValid(); ++mfi )
                  {
                      const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                          mfi.growntilebox(), mfi.validbox(), sub_w);
                      if (!fill_bx.ok()) { continue; }
                      const Array4<      Real>& dst_arr = mf_PH.array(mfi);
                      const Array4<const Real>& src_arr = var_fab.const_array();
                      ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                      {
                          int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                          int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                          dst_arr(i,j,k) = src_arr(li,lj,k);
                      });
                  }
                  var_fab.clear();
              } else {
                  amrex::Print() << "Ignoring " << var_name << " since we aren't using it ... DONE" << std::endl;
                  compute_terrain_here = false;
              }
          } else if ( var_name == "PHB" ) {
              if (success) {
                  // NOTE: We call FillBoundary on mf_PHB after all files are read
                  auto& ba_w = lev_new[Vars::zvel].boxArray();
                  if (lev == 0) {
                      mf_PHB = wrf_PHB.get();
                  } else {
                      if (PHB_tmp.empty()) {
                          PHB_tmp.define(ba_w, dm, 1, IntVect(ngz[0],ngz[1],0));
                      }
                      mf_PHB = &PHB_tmp;
                  }
                  const Box sub_w = convert(subdomain_to_fill, IntVect(0,0,1));
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                  for ( MFIter mfi(*mf_PHB, false); mfi.isValid(); ++mfi )
                  {
                      const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                          mfi.growntilebox(), mfi.validbox(), sub_w);
                      if (!fill_bx.ok()) { continue; }
                      const Array4<      Real>& dst_arr = mf_PHB->array(mfi);
                      const Array4<const Real>& src_arr = var_fab.const_array();
                      ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                      {
                          int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                          int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                          dst_arr(i,j,k) = src_arr(li,lj,k);
                      });
                  }
                  var_fab.clear();
              } else {
                  amrex::Print() << "Ignoring " << var_name << " since we aren't using it ... DONE" << std::endl;
                  compute_terrain_here = false;
              }
          } else if ( var_name == "PB" ) {
              if (mf_PB.empty()) {
                  mf_PB.define(ba, dm, 1, ng);
              }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(mf_PB, false); mfi.isValid(); ++mfi )
              {
                FArrayBox &cur_fab = mf_PB[mfi];
                const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                    cur_fab.box(), mfi.validbox(), subdomain_to_fill);
                const Box isect = fill_bx & var_fab.box();
                if (isect.ok()) {
                    cur_fab.template copy<RunOn::Device>(var_fab, isect, 0, isect, 0, 1);
                }
              }
              var_fab.clear();
          } else if ( var_name == "P" ) {
              if (mf_P.empty()) {
                  mf_P.define(ba, dm, 1, ng);
              }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(mf_P, false); mfi.isValid(); ++mfi )
              {
                FArrayBox &cur_fab = mf_P[mfi];
                const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                    cur_fab.box(), mfi.validbox(), subdomain_to_fill);
                const Box isect = fill_bx & var_fab.box();
                if (isect.ok()) {
                    cur_fab.template copy<RunOn::Device>(var_fab, isect, 0, isect, 0, 1);
                }
              }
              var_fab.clear();
          } else if ( var_name == "PSFC" ) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(mf_PSFC_lev, false); mfi.isValid(); ++mfi )
              {
                FArrayBox &cur_fab = mf_PSFC_lev[mfi];
                const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                    cur_fab.box(), mfi.validbox(), sub2d);
                const Box isect = fill_bx & var_fab.box();
                if (isect.ok()) {
                    cur_fab.template copy<RunOn::Device>(var_fab, isect, 0, isect, 0, 1);
                }
              }
              var_fab.clear();
          } else if ( var_name == "MUB" ) {
              if (lev == 0) {
                  mf_MUB = wrf_MUB.get();
              } else {
                  if (MUB_tmp.empty()) {
                      MUB_tmp.define(ba2d[lev], dm, 1, IntVect(ngz[0],ngz[1],0));
                  }
                  mf_MUB = &MUB_tmp;
              }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(*mf_MUB, false); mfi.isValid(); ++mfi )
              {
                FArrayBox &cur_fab = (*mf_MUB)[mfi];
                const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                    cur_fab.box(), mfi.validbox(), sub2d);
                const Box isect = fill_bx & var_fab.box();
                if (isect.ok()) {
                    cur_fab.template copy<RunOn::Device>(var_fab, isect, 0, isect, 0, 1);
                }
              }
              var_fab.clear();
          } else if ( var_name == "C1H" ) {
              if (lev == 0) {
                  mf_C1H = wrf_C1H.get();
              } else {
                  if (C1H_tmp.empty()) {
                      C1H_tmp.define(ba1d[lev], dm, 1, IntVect(ngz[0],ngz[1],0));
                  }
                  mf_C1H = &C1H_tmp;
              }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(*mf_C1H, false); mfi.isValid(); ++mfi )
              {
                FArrayBox &cur_fab = (*mf_C1H)[mfi];
                cur_fab.template copy<RunOn::Device>(var_fab, 0, 0, 1);
              }
              var_fab.clear();
          } else if ( var_name == "C2H" ) {
              if (lev == 0) {
                  mf_C2H = wrf_C2H.get();
              } else {
                  if (C2H_tmp.empty()) {
                      C2H_tmp.define(ba1d[lev], dm, 1, IntVect(ngz[0],ngz[1],0));
                  }
                  mf_C2H = &C2H_tmp;
              }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(*mf_C2H, false); mfi.isValid(); ++mfi )
              {
                FArrayBox &cur_fab = (*mf_C2H)[mfi];
                cur_fab.template copy<RunOn::Device>(var_fab, 0, 0, 1);
              }
              var_fab.clear();
          } else if ( var_name == "C1F" || var_name == "C2F" ) {
              // Only read at level 0 (see NC_names above)
              MultiFab* mf_CF = (var_name == "C1F") ? wrf_C1F.get() : wrf_C2F.get();
              if (success) {
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
                  for ( MFIter mfi(*mf_CF, false); mfi.isValid(); ++mfi )
                  {
                    FArrayBox &cur_fab = (*mf_CF)[mfi];
                    cur_fab.template copy<RunOn::Device>(var_fab, 0, 0, 1);
                  }
                  var_fab.clear();
              } else if (var_name == "C1F") {
                  // Files written before WRF v4 have no hybrid coordinate; keep the
                  // c1f = 1, c2f = 0 set when the arrays were made
                  Print() << "WARNING: wrfinput has no C1F/C2F; using c1f = 1, c2f = 0 to decouple the wrfbdy "
                          << "geopotential, which is right only for hybrid_opt = 0\n";
              }
          } else if ( var_name == "RDNW" ) {
              if (lev == 0) {
                  mf_RDNW = wrf_RDNW.get();
              } else {
                  if (RDNW_tmp.empty()) {
                      RDNW_tmp.define(ba1d[lev], dm, 1, IntVect(ngz[0],ngz[1],0));
                  }
                  mf_RDNW = &RDNW_tmp;
              }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(*mf_RDNW, false); mfi.isValid(); ++mfi )
              {
                  FArrayBox &cur_fab = (*mf_RDNW)[mfi];
                cur_fab.template copy<RunOn::Device>(var_fab, 0, 0, 1);
              }
              var_fab.clear();
          }

          // Initialize Latitude & Coriolis factors
          if ( var_name == "XLAT" ) {
              // XLAT is cell centered, so a consumer that wants the mass point
              // can use it directly.
              if (idx == 0) {
                  lat_m[lev]    = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
                  sinPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
                  cosPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
              }
              for ( MFIter mfi(*(lat_m[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<      Real>& sin_arr = (sinPhi_m[lev])->array(mfi);
                  const Array4<      Real>& cos_arr = (cosPhi_m[lev])->array(mfi);
                  const Array4<      Real>& dst_arr = (lat_m[lev])->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = src_arr(li,lj,0);

                      Real lat_rad = src_arr(li,lj,0) * (PI/Real(180.));
                      sin_arr(i,j,0) = std::sin(lat_rad);
                      cos_arr(i,j,0) = std::cos(lat_rad);
                  });
              }
          }

          // Initialize Longitude
          if ( var_name == "XLONG" ) {
              // XLONG is cell centered too; see the comment on XLAT above
              if (idx == 0) {
                  lon_m[lev] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
              }
              for ( MFIter mfi(*(lon_m[lev]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<      Real>& dst_arr = (lon_m[lev])->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = src_arr(li,lj,0);
                  });
              }
          }

          // Initialize SST.  Kept as the absolute temperature [K] of the file: the
          // surface layer converts it to potential temperature with the current
          // surface pressure each time it fills t_surf.
          if ( var_name == "SST" ) {
              if (idx == 0) {
                  sst_lev[lev][0] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
              }
              for ( MFIter mfi(*(sst_lev[lev][0]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<      Real>& dst_arr = sst_lev[lev][0]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = src_arr(li,lj,0);
                  });
              }
          }

          // Initialize TSK, as the SST above: absolute temperature [K]
          if ( var_name == "TSK" ) {
              if (idx == 0) {
                  tsk_lev[lev][0] = std::make_unique<MultiFab>(ba2d[lev],dm,1,ngv);
              }
              for ( MFIter mfi(*(tsk_lev[lev][0]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<      Real>& dst_arr = tsk_lev[lev][0]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = src_arr(li,lj,0);
                  });
              }
          }

          // Initialize Landmask
          if ( var_name == "LANDMASK" ) {
              for ( MFIter mfi(*(lmask_lev[lev][0]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<       int>& dst_arr = lmask_lev[lev][0]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = static_cast<int>(src_arr(li,lj,0));
                  });
              }
          }

          // Initialize Landtype
          if ( var_name == "IVGTYP" ) {
              for ( MFIter mfi(*(land_type_lev[lev][0]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<       int>& dst_arr = land_type_lev[lev][0]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = static_cast<int>(src_arr(li,lj,0));
                  });
              }
          }

          // Initialize Soil type
          if ( var_name == "ISLTYP" ) {
              for ( MFIter mfi(*(soil_type_lev[lev][0]), TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<       int>& dst_arr = soil_type_lev[lev][0]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = static_cast<int>(src_arr(li,lj,0));
                  });
              }
          }

          // The optional land and soil fields, taken as read from the file, like the
          // land model's inputs below: the third index of a soil field is the soil
          // layer. Each file gives the part of the level it covers; the checks and the
          // ghost cells follow the last file (finish_level).
          if (is_surface_field && success) {
              if (sfc_desc->kind == WRFSurfaceFields::Kind::LayerColumn) {
                  wrf_surface_fields.set_soil_layers(lev, sfc_desc->id, var_fab_from_file);
              } else {
                  wrf_surface_fields.fill(lev, sfc_desc->id, ba2d[lev], dm, ngv, file_nz,
                                          var_fab_from_file, subdomain_to_fill);
              }
          }

          // Initialize any LSM variables
          if (use_lsm) {
              auto &lsm_wrfmap = lsm.Get_WRFInputNames();
              for (auto &var : lsm_wrfmap) {
                  if (var_name == var.first) {
                      bool is_3d = var_fab_from_file.box().length(2) > 1;
                      amrex::Print() << "   Reading " << ((is_3d) ? "3D" : "2D") << " LSM variable '" << var.first << "' (" << var.second << ")" << std::endl;
                      int lsm_idx = lsm.Get_DataIdx(lev, var.second);
                      AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lsm_idx != -1, "LSM variable mapping invalid!");
                      AMREX_ALWAYS_ASSERT(lsm_data[lev][lsm_idx]);

                      int lsm_nsoil = lsm.Get_Lsm_Geom(lev).Domain().length(2);
                      amrex::Print() << " LSM NZ = " << lsm_nsoil << " WRFINPUT NZ = " << var_fab_from_file.box().length(2) << std::endl;
                      if (is_3d) {
                        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lsm_nsoil == var_fab_from_file.box().length(2), "Number of soil layers must match!");
                      }

                      // check for special case of single column data (such as soil thickness ZS, DZS)
                      //  the single column is duplicated across all grid points
                      bool is_column = var_fab_from_file.box().length(0) == 1 && var_fab_from_file.box().length(1) == 1;
                      // The file column can be outside this rank's cropped patch. The read
                      // path has already copied it to var_fab at the patch origin in that case.
                      const FArrayBox& lsm_src = is_column ? var_fab : var_fab_from_file;
                      const int col_i = lsm_src.box().smallEnd(0);
                      const int col_j = lsm_src.box().smallEnd(1);
                      AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!is_column ||
                          (lsm_src.box().length(0) == 1 && lsm_src.box().length(1) == 1 &&
                           lsm_src.box().smallEnd(2) == 0 &&
                           lsm_src.box().length(2) == var_fab_from_file.box().length(2)),
                          "WRFInput LSM column was not copied into the local patch");

                      const int file_ilo = lsm_src.box().smallEnd(0);
                      const int file_ihi = lsm_src.box().bigEnd(0);
                      const int file_jlo = lsm_src.box().smallEnd(1);
                      const int file_jhi = lsm_src.box().bigEnd(1);

                      for ( MFIter mfi(*lsm_data[lev][lsm_idx], TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
                          Box gtbx = erf_wrfinput::subdomain_fill_box(
                              mfi.tilebox(), mfi.validbox(), sub2d);
                          if (!gtbx.ok()) { continue; }
                          int lsm_khi = gtbx.bigEnd(2);
                          gtbx.setRange(2, 0, var_fab_from_file.box().length(2));
                          const Array4<      Real>& dst_arr = lsm_data[lev][lsm_idx]->array(mfi);
                          const Array4<const Real>& src_arr = lsm_src.const_array();
                          ParallelFor(gtbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                          {
                              int li = amrex::min(amrex::max(i, file_ilo), file_ihi);
                              int lj = amrex::min(amrex::max(j, file_jlo), file_jhi);
                              if (is_column) {
                                // single column src input is copied to all i,j in dst
                                li = col_i;
                                lj = col_j;
                              }
                              // Note: LSM z levels are at negative k below surface
                              //  map [0, nsoil-1] to [-1, -nsoil]
                              const int lsm_k = lsm_khi - k;
                              dst_arr(i,j,lsm_k) = src_arr(li,lj,k);
                          });
                      }
                      (lsm_data[lev][lsm_idx])->FillBoundary(geom[lev].periodicity());
                  }
              }
          }

          // Initialize MapFac U
          if ( var_name == "MAPFAC_U" ) {
              // Each rank holds only its own part of the field, so the test is made on the whole of it
              Real max_val = var_fab.template max<RunOn::Device>();
              ParallelDescriptor::ReduceRealMax(max_val);
              if (std::fabs(max_val) < std::numeric_limits<Real>::epsilon()) {
                  Print() << "MAPFAC_U cannot be 0, resetting to 1!\n";
                  var_fab.template setVal<RunOn::Device>(1);
              }
              if (lat_periodic) {
                  Print() << "MAPFAC_U resetting to 1 with lateral periodic BCs!\n";
                  var_fab.template setVal<RunOn::Device>(1);
              }
              const Box sub_u = convert(sub2d, IntVect(1,0,0));
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(*mapfac[lev][MapFacType::u_x], TilingIfNotGPU()); mfi.isValid(); ++mfi )
              {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub_u);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<      Real>& dst_arr = mapfac[lev][MapFacType::u_x]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = src_arr(li,lj,0);
                  });
              }
          }

          // Initialize MapFac V
          if ( var_name == "MAPFAC_V" ) {
              // Each rank holds only its own part of the field, so the test is made on the whole of it
              Real max_val = var_fab.template max<RunOn::Device>();
              ParallelDescriptor::ReduceRealMax(max_val);
              if (std::fabs(max_val) < std::numeric_limits<Real>::epsilon()) {
                  Print() << "MAPFAC_V cannot be 0, resetting to 1!\n";
                  var_fab.template setVal<RunOn::Device>(1);
              }
              if (lat_periodic) {
                  Print() << "MAPFAC_V resetting to 1 with lateral periodic BCs!\n";
                  var_fab.template setVal<RunOn::Device>(1);
              }
              const Box sub_v = convert(sub2d, IntVect(0,1,0));
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(*mapfac[lev][MapFacType::v_x], TilingIfNotGPU()); mfi.isValid(); ++mfi )
              {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub_v);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<      Real>& dst_arr = mapfac[lev][MapFacType::v_x]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = src_arr(li,lj,0);
                  });
              }
          }

          // Initialize MapFac M
          if ( var_name == "MAPFAC_M" ) {
              // Each rank holds only its own part of the field, so the test is made on the whole of it
              Real max_val = var_fab.template max<RunOn::Device>();
              ParallelDescriptor::ReduceRealMax(max_val);
              if (std::fabs(max_val) < std::numeric_limits<Real>::epsilon()) {
                  Print() << "MAPFAC_M cannot be 0, resetting to 1!\n";
                  var_fab.template setVal<RunOn::Device>(1);
              }
              if (lat_periodic) {
                  Print() << "MAPFAC_M resetting to 1 with lateral periodic BCs!\n";
                  var_fab.template setVal<RunOn::Device>(1);
              }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
              for ( MFIter mfi(*mapfac[lev][MapFacType::m_x], TilingIfNotGPU()); mfi.isValid(); ++mfi )
              {
                  const Box fill_bx = erf_wrfinput::subdomain_fill_box(
                      mfi.growntilebox(), mfi.validbox(), sub2d);
                  if (!fill_bx.ok()) { continue; }
                  const Array4<      Real>& dst_arr = mapfac[lev][MapFacType::m_x]->array(mfi);
                  const Array4<const Real>& src_arr = var_fab.const_array();
                  ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                  {
                      int li = amrex::min(amrex::max(i, src_ilo), src_ihi);
                      int lj = amrex::min(amrex::max(j, src_jlo), src_jhi);
                      dst_arr(i,j,0) = src_arr(li,lj,0);
                  });
              }
          }

          if (success) {
              Gpu::streamSynchronize();
              var_fab.clear();
          }
        } // ivar

        Print() << "\n";
        have_read_nc_init_file[lev][idx] = 1;
    } // idx

    // Finalize level-wide PSFC fallback and ghost cells once all files at this level have been read.
    {
        Real pmax = mf_PSFC_lev.max(0);
        if (pmax == zero) {
            amrex::Print() << " PSFC read in had max of 0; replacing it by 1e5 everywhere" << std::endl;
            mf_PSFC_lev.setVal(p_0);
        }
        mf_PSFC_lev.FillBoundary(geom[lev].periodicity());
    }
    if (compute_terrain_here) {
        if (!mf_PH.empty()) { mf_PH.FillBoundary(geom[lev].periodicity()); }
        if (mf_PHB != nullptr) { mf_PHB->FillBoundary(geom[lev].periodicity()); }
    }
    if (lat_m[lev]) {
        lat_m[lev]->FillBoundary(geom[lev].periodicity());
        sinPhi_m[lev]->FillBoundary(geom[lev].periodicity());
        cosPhi_m[lev]->FillBoundary(geom[lev].periodicity());
    }
    if (lon_m[lev]) { lon_m[lev]->FillBoundary(geom[lev].periodicity()); }
    if (sst_lev[lev][0]) { sst_lev[lev][0]->FillBoundary(geom[lev].periodicity()); }
    if (tsk_lev[lev][0]) { tsk_lev[lev][0]->FillBoundary(geom[lev].periodicity()); }
    if (lmask_lev[lev][0]) {
        lmask_lev[lev][0]->FillBoundary(geom[lev].periodicity());
        if (solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
            capture_underlying_landmask(lev);
        }
    }
    if (land_type_lev[lev][0]) { land_type_lev[lev][0]->FillBoundary(geom[lev].periodicity()); }
    if (soil_type_lev[lev][0]) { soil_type_lev[lev][0]->FillBoundary(geom[lev].periodicity()); }
    mapfac[lev][MapFacType::u_x]->FillBoundary(geom[lev].periodicity());
    mapfac[lev][MapFacType::v_x]->FillBoundary(geom[lev].periodicity());
    mapfac[lev][MapFacType::m_x]->FillBoundary(geom[lev].periodicity());

    // After the last file: reduce the checks over the ranks, report, fill the ghost cells
    if (read_any_surface_fields) { wrf_surface_fields.finish_level(lev, geom[lev].periodicity()); }

    // NOTE: wrfinput carries the physical velocities (WRF's coupled momenta are
    //       mu u / m_y, mu v / m_x and mu w / m_y), and ERF holds the physical velocities
    //       too, so no map factor is applied here.

    // **************************************************************************
    // Compute min and max of terrain
    // **************************************************************************
    if (compute_terrain_here) {
        // compute_terrain_here is only left true when PHB was read, which is
        // what sets mf_PHB; everything below dereferences it.
        AMREX_ALWAYS_ASSERT(mf_PHB != nullptr);
        if (lev == 0) {
            AMREX_ALWAYS_ASSERT(solverChoice.terrain_type == TerrainType::StaticFittedMesh);
            z_top = compute_terrain_top_and_bottom(mf_PH, *mf_PHB, geom[lev].Domain());
        } else {
            //
            // z_top comes from level 0's own PH/PHB and is held across the run.  If it is still
            // zero here then level 0 was never built from a wrfinput file in this process and the
            // value was not recovered from the checkpoint either; every height below would then be
            // zero and the grid degenerate, so say so rather than building it.
            //
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(z_top > zero,
                "Top of domain from level 0 is not set, so the terrain at this level cannot be "
                "built; a checkpoint written before z_top was stored cannot create a new level "
                "from a wrfinput file on restart");
            amrex::Print() << "Warning: using top of domain set at level 0 which is " << z_top << std::endl;
        }

        // **************************************************************************
        // Initialize the terrain itself
        // **************************************************************************

        // Determine if we need the fine terrain pathway for STF/Sullivan on lev > 0
        ParmParse pp("erf");
        int terrain_smoothing = 0;
        pp.query("terrain_smoothing", terrain_smoothing);

        FineTerrain fine_terrain = FineTerrain::None;
        MultiFab z_phys_interp;

        if (lev > 0 && terrain_smoothing != 0 &&
            solverChoice.terrain_reconstruction != NodalTerrainReconstruction::Average) {
            // Determine fine terrain mode
            fine_terrain = which_fine_terrain();

            // When reading terrain from wrfinput files, we must use Transform mode to blend
            // the fine terrain detail onto the interpolated coarse mesh. Interpolate mode
            // would leave a mismatch between the fine terrain surface (from wrfinput_d0N) and
            // the interpolated coarse mesh above it, causing grid inconsistencies and NaNs.
            // NOTE: This transform requirement does not apply when terrain_reconstruction = Average,
            //       which uses a different terrain handling path.
            if (fine_terrain != FineTerrain::Transform) {
                Abort("terrain_smoothing = " + std::to_string(terrain_smoothing) +
                      " with wrfinput initialization on level > 0 requires "
                      "erf.amr_terrain_refinement = transform (not interpolate)");
            }

            // Interpolate coarse mesh to fine level first
            InterpFromCoarseLevel(*z_phys_nd[lev], z_phys_nd[lev]->nGrowVect(),
                                  IntVect(0,0,0),
                                  *z_phys_nd[lev-1], 0, 0, 1,
                                  geom[lev-1], geom[lev],
                                  refRatio(lev-1), &node_bilinear_interp,
                                  domain_bcs_type, BCVars::cons_bc);

            // Save interpolated mesh before terrain overwrites k=0 slab.
            //
            // Copy the ghost nodes as well: the Transform construction corrects the
            // ghost columns too (a fine level's lateral ghosts lie inside the domain
            // but outside its grids, so nothing refills them), and it differences the
            // fine surface against this mesh node by node.
            z_phys_interp.define(z_phys_nd[lev]->boxArray(), z_phys_nd[lev]->DistributionMap(),
                                 1, z_phys_nd[lev]->nGrowVect());
            MultiFab::Copy(z_phys_interp, *z_phys_nd[lev], 0, 0, 1, z_phys_nd[lev]->nGrowVect());
        }

        for (int idx = 0; idx < num_boxes_at_level[lev]; ++idx) {
            init_terrain_from_wrfinput(lev, geom[lev], z_top, boxes_at_level[lev][idx], z_phys_nd[lev].get(),
                                       mf_PH, *mf_PHB, solverChoice.terrain_reconstruction);
        }
        z_phys_nd[lev]->FillBoundary(geom[lev].periodicity());
        if (solverChoice.terrain_reconstruction != NodalTerrainReconstruction::Average) {
#ifdef AMREX_USE_FLOAT
            const Real tol = Real(1.e-4);
#else
            const Real tol = Real(1.e-8);
#endif
            const int nlay = static_cast<int>(zlevels_stag[lev].size()) - 1;

            //
            // Two constructions are available, chosen by erf.wrfinput_zlevels_from_file.
            //
            // The default takes the file's own domain-mean layer thicknesses and rescales them
            //    to reach z_top.  The alternative, which is what ERF did before and what
            //    erf_grid_utils::geometric_stretch still provides for the idealized case in
            //    which dz0 and the domain height are what is known a priori, anchors dz0 to the
            //    *maximum* over columns of the file's first layer thickness and applies one
            //    geometric stretch.  A wrfinput first layer is deliberately thicker than the
            //    layers just above it -- 17.78 m over 9.09 m in the domain mean on the WPS test
            //    case -- so anchoring to it and only growing makes every ERF layer through the
            //    boundary layer about 2.2x thicker than the file's, discarding over half the
            //    vertical resolution the file provided exactly where an atmospheric model wants
            //    it, while ending up finer than the file aloft.  A single geometric stretch
            //    cannot do better: the file's own stretch ratio rises to ~1.031 in
            //    mid-troposphere and relaxes to ~1.004 near the top, which one constant factor
            //    cannot represent.
            //
            // Either way the result is a single 1-D array draped by make_terrain_fitted_coords,
            //    so the mesh is exactly as smooth in the horizontal as it has always been; what
            //    the default changes is the vertical distribution.
            //
            bool use_file_profile = solverChoice.wrfinput_zlevels_from_file;

            Vector<Real> dz_prof;
            if (use_file_profile) {
                Long ncol_min = 0;
                dz_prof = wrf_mean_layer_thickness(mf_PH, *mf_PHB, geom[lev], ncol_min);
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(static_cast<int>(dz_prof.size()) == nlay,
                    "The mean layer-thickness profile does not match the number of ERF layers");

                const Long ncol_domain = static_cast<Long>(geom[lev].Domain().length(0)) *
                                         static_cast<Long>(geom[lev].Domain().length(1));

                // A nest that stops below the domain top has no columns at all in the layers
                //    above it, so there is no profile to build a grid from up there and this
                //    level falls back to geometric stretching, which needs only its own dz0.
                if (ncol_min == 0) {
                    Print() << "NOTE: the grids at level " << lev << " do not reach the top of the "
                               "domain, so the file's layer-thickness profile is undefined over "
                               "part of the column; building this level's vertical grid by "
                               "geometric stretching instead.\n";
                    use_file_profile = false;
                } else if (ncol_min < ncol_domain) {
                    Print() << "NOTE: the grids at level " << lev << " cover " << ncol_min << " of "
                            << ncol_domain << " columns, so this level's layer-thickness profile is "
                               "the mean over its own region rather than over the whole domain.\n";
                }
            }

            if (use_file_profile) {
                Real dz_tot = zero;
                for (int k(0); k<nlay; ++k) {
                    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dz_prof[k] > zero,
                        "Non-positive mean layer thickness in the wrfinput vertical grid");
                    dz_tot += dz_prof[k];
                }

                //
                // z_top and the mean depth of the file's column are not the same number, so the
                //    profile has to be stretched to fit.  Absorb that difference ALOFT rather than
                //    spreading it uniformly, so the near-surface layers keep the thicknesses the file
                //    actually has: the weight w(k) = 1 + a*s(k) is unity at the surface and grows
                //    linearly with the height fraction s, chosen so the column closes exactly.
                //
                // This leaves the profile as smooth as the file's own.  w multiplies the stretch
                //    ratio by w(k+1)/w(k), and since s advances by at most dz_top/depth ~ 0.012 per
                //    layer the perturbation is order a*ds ~ 1e-3, far below the ratio's own variation.
                //
                Vector<Real> sfrac(nlay, zero);
                {
                    Real c = zero;
                    for (int k(0); k<nlay; ++k) { sfrac[k] = c/dz_tot; c += dz_prof[k]; }
                }
                Real wsum = zero;
                for (int k(0); k<nlay; ++k) { wsum += sfrac[k]*dz_prof[k]; }

                Real a_ramp     = (wsum > zero) ? (z_top - dz_tot)/wsum : zero;
                bool ramp_closes = true;

                // The weight has to stay positive.  It is smallest at the top, where s is largest,
                //    so this only bites when z_top is far below the file's own column depth.
                if (one + a_ramp*sfrac[nlay-1] < Real(0.1)) {
                    Print() << "WARNING: z_top (" << z_top << " m) is far below the mean depth of the "
                               "wrfinput column (" << dz_tot << " m); the profile cannot be closed by "
                               "stretching aloft alone, so it is rescaled uniformly instead and the "
                               "near-surface layers will not match the file.\n";
                    a_ramp      = zero;
                    ramp_closes = false;
                }
                const Real zscale = ramp_closes ? one : z_top/dz_tot;

                zlevels_stag[lev][0] = zero;
                for (int k(1); k<=nlay; ++k) {
                    const Real w = zscale * (one + a_ramp*sfrac[k-1]);
                    zlevels_stag[lev][k] = zlevels_stag[lev][k-1] + w*dz_prof[k-1];
                }
                zlevels_stag[lev][nlay] = z_top;

                // Report the grid that was actually built, and how smooth it is.  The mean over the
                //    domain is smooth in k even though individual columns are not, so a ratio far
                //    from 1 above the surface layer would mean this file is unlike the ones this has
                //    been exercised on and the mesh deserves a look.
                // A column of fewer than three layers has no ratio above the surface layer
                //    to report, so leave the range at unity rather than printing the
                //    sentinels the loop would otherwise leave behind.
                Real r_min = one;
                Real r_max = one;
                for (int k(1); k<nlay-1; ++k) {
                    const Real r = (zlevels_stag[lev][k+2] - zlevels_stag[lev][k+1])
                                 / (zlevels_stag[lev][k+1] - zlevels_stag[lev][k  ]);
                    if (k == 1) {
                        r_min = r;
                        r_max = r;
                    } else {
                        r_min = std::min(r_min,r);
                        r_max = std::max(r_max,r);
                    }
                }
                const Real built_dz0 = zlevels_stag[lev][1]      - zlevels_stag[lev][0];
                const Real built_dzt = zlevels_stag[lev][nlay]   - zlevels_stag[lev][nlay-1];
                Print() << "Building an ERF grid from the mean wrfinput layer profile: dz0 "
                        << built_dz0 << " m (file's own " << dz_prof[0] << " m), dz_top "
                        << built_dzt << " m (file's own " << dz_prof[nlay-1] << " m)\n";
                Print() << "    the " << (z_top - dz_tot) << " m by which z_top exceeds the file's mean"
                        << " column depth is absorbed aloft: layers are stretched by 0% at the surface"
                        << " and " << Real(100)*a_ramp*sfrac[nlay-1] << "% at the top\n";
                Print() << "    layer-to-layer stretch ratio above the surface layer is in ["
                        << r_min << ", " << r_max << "]\n";
                if (r_min < Real(0.5) || r_max > Real(2.0)) {
                    Print() << "WARNING: the mean vertical profile of this file is not smooth in k "
                               "(stretch ratio outside [0.5, 2]); the ERF mesh inherits that.\n";
                }

            } else {
                //
                // Solve for the geometric stretch factor that fills the domain with nlay layers
                //    whose first is dz0_max thick.  The solve lives in Source/Utils so that an
                //    idealized case, where dz0 and the domain height are the knowns, can use it
                //    without going through the wrfinput path.
                //
                const Real dz0_max = wrf_max_first_layer_thickness(mf_PH, *mf_PHB,
                                                                   mf_PH.boxArray().minimalBox().smallEnd(2));
                const erf_grid_utils::GeometricStretch gs =
                    erf_grid_utils::build_geometric_zlevels(zlevels_stag[lev], dz0_max, z_top, tol);
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(gs.converged,
                    "Newton iterations to determine the grid stretching factor failed!\n");
                Print() << "Building an ERF grid with dz0: " << gs.dz0 <<
                    " and stretching factor: " << gs.ratio << "\n";
            }

            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::fabs(zlevels_stag[lev].back() - z_top) <= tol,
                "Top of zlevels_stag does not match z_top!\n");

            // Update stretched dz and build terrain fitted coords
            update_stretched_dz(lev, zlevels_stag, stretched_dz_h, stretched_dz_d);
            make_terrain_fitted_coords(lev, geom[lev], *z_phys_nd[lev], zlevels_stag[lev], phys_bc_type,
                                       fine_terrain,
                                       (fine_terrain == FineTerrain::Transform) ? &z_phys_interp : nullptr);

            //
            // Verify the mesh before it is handed to make_J.
            //
            // The reconstruction only fits the surface, and is free to over- or undershoot
            //    the file where the terrain is under resolved; it is the first layer of the
            //    mesh built on top of it that has to be positive, so that is what we check.
            //    This mirrors the check init_from_metgrid makes on its mesh.
            //
            {
                Print() << "Verifying grid integrity" << std::endl;

                const int klo_nd = z_phys_nd[lev]->boxArray().minimalBox().smallEnd(2);

                ReduceOps<ReduceOpMin, ReduceOpMax> reduce_op;
                ReduceData<Real, Real> reduce_data(reduce_op);
                using ReduceTuple = typename decltype(reduce_data)::Type;

                for ( MFIter mfi(*z_phys_nd[lev]); mfi.isValid(); ++mfi ) {
                    const Box& vbx = mfi.validbox();
                    if (klo_nd < vbx.smallEnd(2) || klo_nd >= vbx.bigEnd(2)) { continue; }

                    const Array4<const Real>& z_arr = z_phys_nd[lev]->const_array(mfi);
                    reduce_op.eval(makeSlab(vbx,2,klo_nd), reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                    {
                        return {z_arr(i,j,k+1) - z_arr(i,j,k), std::fabs(z_arr(i,j,k))};
                    });
                } // mfi

                ReduceTuple hv  = reduce_data.value(reduce_op);
                Real min_dz     = amrex::get<0>(hv);
                Real max_abs_z  = amrex::get<1>(hv);
                ParallelAllReduce::Min(min_dz   , ParallelContext::CommunicatorAll());
                ParallelAllReduce::Max(max_abs_z, ParallelContext::CommunicatorAll());

                Print() << "Min nodal thickness of the first layer: " << min_dz << " m" << std::endl;

                if (!std::isfinite(min_dz) || !std::isfinite(max_abs_z)) {
                    Error("Non-finite nodal heights in the mesh built from the wrfinput terrain");
                }
                if (min_dz <= zero) {
                    Error("The mesh built from the wrfinput terrain has a non-positive first "
                          "layer thickness; the WRF terrain is too rough to represent on the "
                          "ERF nodal mesh.  Consider running with erf.terrain_reconstruction = average.");
                }
            }
        }

        // **************************************************************************
        // Initialize the metric quantities
        // **************************************************************************
        make_J    (geom[lev],*z_phys_nd[lev],*detJ_cc[lev]);
        make_areas(geom[lev],*z_phys_nd[lev],*ax[lev],*ay[lev],*az[lev]);
        make_zcc  (geom[lev],*z_phys_nd[lev],*z_phys_cc[lev]);
    }

    // **************************************************************************
    // Interpolate the data to the grid
    //
    // NOTE: This remaps the atmospheric state from WRF's vertical grid onto ERF's, so it
    //       runs only when we read that state above.  On the interp_atmos_from_coarse path
    //       there is nothing here to remap -- the state arrives from the coarse level, on
    //       ERF's grid already, after this function returns.
    // **************************************************************************
    if (compute_terrain_here && read_atmos_state) {
        // Set together with compute_terrain_here when PHB was read; the remap
        // below dereferences it.
        AMREX_ALWAYS_ASSERT(mf_PHB != nullptr);

        // **************************************************************************
        // NOTE: When keeping the WRF grid, we really only need to interpolate
        //       the highest level values, due to enforcing z_top. When using
        //       the ERF grid, interpolation is required everywhere.
        //
        // NOTE: z_cc must be averaged to the destination location when interpolating.
        //        This is due to the fact that z_cc is conserved WRT WRF heights.
        //
        // NOTE: W is intentionally *not* remapped below, unlike the cell-centered state
        //       and the horizontal velocities.  ERF initializes from wrfinput files
        //       produced by real.exe / ideal.exe (see Docs/sphinx_doc/Initialization.rst),
        //       and those preprocessors leave W identically zero -- they carry no vertical
        //       velocity from the driving analysis.  If a file
        //       carrying a non-zero W were ever fed in here (a WRF history or restart file
        //       rather than a preprocessor wrfinput), W would need a zvel_tmp remap onto
        //       the z-faces exactly as xvel and yvel get below, or it would be left at
        //       WRF's z-face heights while everything else moved to ERF's.
        // **************************************************************************
#ifdef AMREX_DEBUG
        // Hold the assumption stated in the note above to account.  A non-zero W here
        // means the input is not a real.exe/ideal.exe wrfinput, and silently skipping
        // its remap would leave the velocity field inconsistent at initialization.
        // W is copied verbatim from the file and only ever divided by the map factor,
        // so a genuinely zero W stays exactly zero and the exact test is safe.
        {
            const Real w_norm = lev_new[Vars::zvel].norm0();
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(w_norm == Real(0),
                "init_from_wrfinput: the input file carries a non-zero W, which is not "
                "remapped onto the ERF grid (see issue 3655).  A zvel_tmp remap onto the "
                "z-faces must be added before such a file can be used here.");
        }
#endif

        int ncons = lev_new[Vars::cons].nComp();
        int imin  = mf_PH.boxArray().minimalBox().smallEnd(0);
        int imax  = mf_PH.boxArray().minimalBox().bigEnd(0);
        int jmin  = mf_PH.boxArray().minimalBox().smallEnd(1);
        int jmax  = mf_PH.boxArray().minimalBox().bigEnd(1);

        int klo   = geom[lev].Domain().smallEnd(2);
        int khi   = geom[lev].Domain().bigEnd(2);

        //
        // KNOWN LIMITATION for a level whose grids do not reach the top of the domain
        // (a nest refined over only the lower part of the column).
        //
        // The remap below searches the wrfinput column (mf_PH + mf_PHB) for the interval
        // bracketing each ERF cell-centered height, and interpolates cons_tmp between the
        // two bracketing source cells.  All three of those MultiFabs live on this level's
        // grids with no ghost cells in z, so above the top of a grid there is no source
        // geopotential AND no source state to interpolate from.  The cells near the top of
        // such a grid therefore keep the values read straight from the file rather than the
        // remapped ones.  (Before the box bound was introduced, the search instead ran to
        // the top of the domain and read past the end of those FABs.)
        //
        // Fixing this properly means reading PH, PHB and the state over a box grown upward
        // in z beyond the grid, remapping, and then discarding the extra planes.
        //
        {
            int max_grid_khi = -1;
            for (int i = 0; i < lev_new[Vars::cons].boxArray().size(); ++i) {
                max_grid_khi = std::max(max_grid_khi, lev_new[Vars::cons].boxArray()[i].bigEnd(2));
            }
            if (max_grid_khi < khi) {
                Print() << "WARNING: the grids at level " << lev << " reach only k = " << max_grid_khi
                        << " of a domain whose top is k = " << khi << ".\n";
                Print() << "         The vertical remap of the wrfinput state onto the ERF grid "
                           "cannot be completed in the cells near the top of those grids, because "
                           "neither the source geopotential nor the source state is available "
                           "above them; those cells retain the values read from the file.\n";
                Print() << "         The BASE STATE is not affected -- it is an analytic function "
                           "of height and is built (and rebalanced) correctly over the whole patch.\n";
            }
        }

        MultiFab cons_tmp(lev_new[Vars::cons].boxArray(), lev_new[Vars::cons].DistributionMap(), ncons, 0);
        MultiFab xvel_tmp(lev_new[Vars::xvel].boxArray(), lev_new[Vars::xvel].DistributionMap(), 1    , 0);
        MultiFab yvel_tmp(lev_new[Vars::yvel].boxArray(), lev_new[Vars::yvel].DistributionMap(), 1    , 0);

        MultiFab::Copy(cons_tmp, lev_new[Vars::cons], 0, 0, ncons, 0);
        MultiFab::Copy(xvel_tmp, lev_new[Vars::xvel], 0, 0, 1    , 0);
        MultiFab::Copy(yvel_tmp, lev_new[Vars::yvel], 0, 0, 1    , 0);

        //
        // The cell-centered remap below only assigns a value when it finds a wrfinput
        //    interval bracketing the destination height.  A cell whose z_cc falls outside
        //    the source column keeps whatever the read left there, which is WRF's value at
        //    the same *index* rather than at the same height.  Record where that happens:
        //      1  below the source column, in the bottom plane (expected: ERF's lowest
        //         z_cc sits below WRF's first mass level, half a layer above the terrain)
        //      3  below the source column, above the bottom plane (not expected)
        //      2  above the source column
        //      4  outside the source column with fewer than two source levels in the box,
        //         so not even extrapolated (not expected)
        //
        MultiFab remap_flag(lev_new[Vars::cons].boxArray(), lev_new[Vars::cons].DistributionMap(), 1, 0);
        remap_flag.setVal(0.);

        // Local copy of the water vapor component for the device lambda (absent if dry)
        const int qv_comp = solverChoice.moisture_indices.qv;

        for (MFIter mfi(lev_new[Vars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& bx  = mfi.tilebox();
            const Array4<Real>& remap_flag_arr = remap_flag.array(mfi);
            const Box& bxx = mfi.tilebox(IntVect(1,0,0));
            const Box& bxy = mfi.tilebox(IntVect(0,1,0));

            //
            // mf_PH and mf_PHB are defined on the zvel BoxArray with ZERO ghost cells in
            // z (see their define() calls above), so within this box they only hold the
            // nodes [vbx.smallEnd(2), vbx.bigEnd(2)+1].  The bracket searches below read
            // ph_arr(...,lk+1), so lk must stop at vbx.bigEnd(2).  Bounding those searches
            // by the *domain* top instead would walk off the end of the FAB for any box
            // that does not reach the top of the domain -- which is precisely the case on
            // a refined level whose patch covers only the lower part of the domain.
            //
            // For a box that does span the domain in z this is exactly the old bound, so
            // full-height runs are unaffected.
            //
            const Box& vbx     = mfi.validbox();
            const int  khi_src = amrex::min(khi, vbx.bigEnd(2));

            //
            // Likewise the searches start at the bottom of this box, not of the domain: a
            // nest may start above k = 0 (a shallow nest whose grids start at k = 2), and
            // below its grids mf_PH, mf_PHB and cons_tmp hold nothing, so a search from
            // the domain bottom read outside their FABs.  A WRF nest carries the full eta
            // column, so layer k of the file is cell k here and the column from klo_src up
            // is the one the remap needs.  For a box that starts at k = 0 this is klo.
            //
            const int  klo_src = vbx.smallEnd(2);

            int box_imin = imin;
            int box_imax = imax;
            int box_jmin = jmin;
            int box_jmax = jmax;
            for (int n = 0; n < num_boxes_at_level[lev]; ++n) {
                if (boxes_at_level[lev][n].contains(vbx)) {
                    box_imin = boxes_at_level[lev][n].smallEnd(0);
                    box_imax = boxes_at_level[lev][n].bigEnd(0);
                    box_jmin = boxes_at_level[lev][n].smallEnd(1);
                    box_jmax = boxes_at_level[lev][n].bigEnd(1);
                    break;
                }
            }

            const Array4<      Real>& cons_arr = lev_new[Vars::cons].array(mfi);
            const Array4<      Real>& xvel_arr = lev_new[Vars::xvel].array(mfi);
            const Array4<      Real>& yvel_arr = lev_new[Vars::yvel].array(mfi);

            const Array4<const Real>& cons_tmp_arr = cons_tmp.array(mfi);
            const Array4<const Real>& xvel_tmp_arr = xvel_tmp.array(mfi);
            const Array4<const Real>& yvel_tmp_arr = yvel_tmp.array(mfi);

            const Array4<const Real>&   ph_arr = mf_PH.const_array(mfi);
            const Array4<const Real>&  phb_arr = mf_PHB->const_array(mfi);

            const Array4<const Real>& z_cc_arr = z_phys_cc[lev]->const_array(mfi);
            const Array4<const Real>& z_nd_arr = z_phys_nd[lev]->const_array(mfi);

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                int kstart = klo_src;
                Real z_dst = z_cc_arr(i,j,k);
                Real z_lo_src = Real(0.5) *
                    ( ph_arr(i,j,kstart  ) + phb_arr(i,j,kstart  ) +
                      ph_arr(i,j,kstart+1) + phb_arr(i,j,kstart+1)) / CONST_GRAV;

                // The loop below walks z_lo_src up the column, so keep the bottom of the
                //    source column now; it is what tells the end policy which end it is at.
                const Real z_first = z_lo_src;

                bool found = false;
                int kend   = kstart;
                for (int lk(kstart+1); lk<=khi_src; ++lk) {
                    Real z_hi_src = Real(0.5) *
                        ( ph_arr(i,j,lk  ) + phb_arr(i,j,lk  ) +
                          ph_arr(i,j,lk+1) + phb_arr(i,j,lk+1)) / CONST_GRAV;
                    if (z_dst >= z_lo_src && z_dst < z_hi_src) {
                        found = true;
                        kend  = lk;
                        break;
                    }
                    z_lo_src = z_hi_src;
                    kstart   = lk;
                }

                if (found) {
                    Real z_hi_src = Real(0.5) *
                        (ph_arr(i,j,kend  ) + phb_arr(i,j,kend  ) +
                         ph_arr(i,j,kend+1) + phb_arr(i,j,kend+1)) / CONST_GRAV;
                    Real dz_rat = (z_dst - z_lo_src) / (z_hi_src - z_lo_src);
                    for (int icons(Rho_comp); icons<ncons; ++icons) {
                        Real cons_hi = cons_tmp_arr(i,j,kend  ,icons);
                        Real cons_lo = cons_tmp_arr(i,j,kstart,icons);
                        cons_arr(i,j,k,icons) = ( cons_hi - cons_lo ) * dz_rat + cons_lo;
                    }

                    // The rebalance keeps theta and re-derives rho, so interpolate theta itself
                    //    rather than rho*theta, as the wrfbdy remap and the end policy below do.
                    //    The ratio of two linear fits differs from the linear fit of the ratio
                    //    at second order in the layer thickness, which left the initial and
                    //    boundary states a few 1e-6 apart in density after the rebalance.
                    {
                        const Real rho_lo = cons_tmp_arr(i,j,kstart,Rho_comp);
                        const Real rho_hi = cons_tmp_arr(i,j,kend  ,Rho_comp);
                        const Real th_lo  = cons_tmp_arr(i,j,kstart,RhoTheta_comp) / rho_lo;
                        const Real th_hi  = cons_tmp_arr(i,j,kend  ,RhoTheta_comp) / rho_hi;
                        cons_arr(i,j,k,RhoTheta_comp) = cons_arr(i,j,k,Rho_comp) * ((th_hi - th_lo) * dz_rat + th_lo);
                    }

                    // Water vapor falls off roughly exponentially with height, and WRF's upper
                    //    levels can be kilometers apart, so a linear fit in rho*qv overstates
                    //    qv between them.  Interpolate the mixing ratio log-linearly instead
                    //    when both source values are positive and linearly otherwise, as the
                    //    wrfbdy remap does, and re-weight with the interpolated density.  The
                    //    switch is deliberate: as one source value goes to zero the log-linear
                    //    value goes to zero, but at zero the linear value is used.
                    if (qv_comp >= 0) {
                        const Real rho_lo = cons_tmp_arr(i,j,kstart,Rho_comp);
                        const Real rho_hi = cons_tmp_arr(i,j,kend  ,Rho_comp);
                        if (rho_lo > zero && rho_hi > zero) {
                            const Real q_lo  = cons_tmp_arr(i,j,kstart,qv_comp) / rho_lo;
                            const Real q_hi  = cons_tmp_arr(i,j,kend  ,qv_comp) / rho_hi;
                            const Real q_int = (q_lo > zero && q_hi > zero) ? q_lo * std::pow(q_hi/q_lo, dz_rat)
                                                                            : ( q_hi - q_lo ) * dz_rat + q_lo;
                            cons_arr(i,j,k,qv_comp) = cons_arr(i,j,k,Rho_comp) * q_int;
                        }
                    }
                } else {
                    //
                    // The destination height lies outside the wrfinput column.  Extrapolate
                    //    from the two nearest source levels rather than leaving the cell
                    //    holding whatever the read put at this index, which belongs to a
                    //    different height entirely.
                    //
                    // What gets extrapolated are the PRIMITIVES, not the conserved products.
                    //    theta rises smoothly through the stratosphere and is well fitted by a
                    //    straight line, whereas rho*theta carries the density's exponential
                    //    decay and is not.  Every other primitive is held at the nearest source
                    //    level: moisture up there is ~0 and its vertical gradient is noise, so a
                    //    linear fit manufactures negatives more readily than it captures
                    //    structure, and a zeroth-order hold preserves the sign of whatever it
                    //    copies without needing a clamp.
                    //
                    // Density is extrapolated linearly, which is accurate to a few tenths of a
                    //    percent over the ~250 m involved at the top of this grid, and is in any
                    //    case only a seed: rebalance_columns re-derives rho from theta and a
                    //    marched pressure, which is what makes these cells hydrostatic.
                    //
                    const bool below = (z_dst < z_first);

                    // Two nearest source levels, and which of them is nearest to z_dst
                    const int ks = (below) ? klo_src     : khi_src - 1;
                    const int ke = (below) ? klo_src + 1 : khi_src;
                    const int kn = (below) ? ks         : ke;

                    if (ke > ks && ks >= klo_src && ke <= khi_src) {
                        remap_flag_arr(i,j,k) = (below) ? ((k == klo) ? one : three) : two;

                        const Real z_s = Real(0.5) * ( ph_arr(i,j,ks  ) + phb_arr(i,j,ks  ) +
                                                       ph_arr(i,j,ks+1) + phb_arr(i,j,ks+1) ) / CONST_GRAV;
                        const Real z_e = Real(0.5) * ( ph_arr(i,j,ke  ) + phb_arr(i,j,ke  ) +
                                                       ph_arr(i,j,ke+1) + phb_arr(i,j,ke+1) ) / CONST_GRAV;
                        const Real dz_rat = (z_dst - z_s) / (z_e - z_s);

                        const Real rho_s = cons_tmp_arr(i,j,ks,Rho_comp);
                        const Real rho_e = cons_tmp_arr(i,j,ke,Rho_comp);
                        const Real rho_n = cons_tmp_arr(i,j,kn,Rho_comp);

                        // Linear in rho, floored well below either source value so that a long
                        //    extrapolation can never drive it non-positive.
                        Real rho_x = (rho_e - rho_s) * dz_rat + rho_s;
                        rho_x = amrex::max(rho_x, Real(0.1) * amrex::min(rho_s, rho_e));
                        cons_arr(i,j,k,Rho_comp) = rho_x;

                        // Linear in theta
                        const Real th_s = cons_tmp_arr(i,j,ks,RhoTheta_comp) / rho_s;
                        const Real th_e = cons_tmp_arr(i,j,ke,RhoTheta_comp) / rho_e;
                        cons_arr(i,j,k,RhoTheta_comp) = rho_x * ((th_e - th_s) * dz_rat + th_s);

                        // Zeroth order in every other primitive
                        for (int icons(RhoTheta_comp+1); icons<ncons; ++icons) {
                            cons_arr(i,j,k,icons) = rho_x * (cons_tmp_arr(i,j,kn,icons) / rho_n);
                        }
                    } else {
                        // This box holds fewer than two source levels, so there is nothing
                        //    to extrapolate from and the cell keeps whatever the read left.
                        //    Flag it separately rather than counting it as extrapolated,
                        //    which would report work that did not happen.
                        remap_flag_arr(i,j,k) = four;
                    }
                }
            });


            ParallelFor(bxx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // Prevent averaging outside this nest's subdomain
                int ii  = std::max(std::min(i  ,box_imax),box_imin);
                int iim = std::max(std::min(i-1,box_imax),box_imin);

                int kstart = klo_src;
                Real z_dst = Real(0.25) * ( z_nd_arr(i,j,k  ) + z_nd_arr(i,j+1,k  )
                                          + z_nd_arr(i,j,k+1) + z_nd_arr(i,j+1,k+1) );
                Real z_lo_src = Real(0.25) *
                    ( ph_arr(ii ,j,kstart  ) + phb_arr(ii ,j,kstart  ) +
                      ph_arr(ii ,j,kstart+1) + phb_arr(ii ,j,kstart+1) +
                      ph_arr(iim,j,kstart  ) + phb_arr(iim,j,kstart  ) +
                      ph_arr(iim,j,kstart+1) + phb_arr(iim,j,kstart+1) ) / CONST_GRAV;

                const Real z_first = z_lo_src;

                bool found = false;
                int kend   = kstart;
                for (int lk(kstart+1); lk<=khi_src; ++lk) {
                    Real z_hi_src = Real(0.25) *
                    ( ph_arr(ii ,j,lk  ) + phb_arr(ii ,j,lk  ) +
                      ph_arr(ii ,j,lk+1) + phb_arr(ii ,j,lk+1) +
                      ph_arr(iim,j,lk  ) + phb_arr(iim,j,lk  ) +
                      ph_arr(iim,j,lk+1) + phb_arr(iim,j,lk+1) ) / CONST_GRAV;
                    if (z_dst >= z_lo_src && z_dst < z_hi_src) {
                        found = true;
                        kend  = lk;
                        break;
                    }
                    z_lo_src = z_hi_src;
                    kstart   = lk;
                }

                if (found) {
                    Real z_hi_src = Real(0.25) *
                    ( ph_arr(ii ,j,kend  ) + phb_arr(ii ,j,kend  ) +
                      ph_arr(ii ,j,kend+1) + phb_arr(ii ,j,kend+1) +
                      ph_arr(iim,j,kend  ) + phb_arr(iim,j,kend  ) +
                      ph_arr(iim,j,kend+1) + phb_arr(iim,j,kend+1) ) / CONST_GRAV;
                    Real dz_rat = (z_dst - z_lo_src) / (z_hi_src - z_lo_src);
                    Real xvel_hi = xvel_tmp_arr(i,j,kend  );
                    Real xvel_lo = xvel_tmp_arr(i,j,kstart);
                    xvel_arr(i,j,k) = ( xvel_hi - xvel_lo ) * dz_rat + xvel_lo;
                } else {
                    //
                    // Outside the source column, hold the nearest source level -- the same
                    //    end policy the cell-centered remap above applies to every primitive
                    //    but theta.  Theta is extrapolated there because it is smooth and
                    //    nearly linear through the stratosphere; a wind component is neither,
                    //    so a linear fit off the end of the column is as likely to invent
                    //    shear as to capture it, and a hold cannot.
                    //
                    // Leaving this to the implicit behavior of the read would be *almost* the
                    //    same thing -- at k = klo and at the top of the column the value left
                    //    at this index happens to be the nearest level -- but only almost, and
                    //    only by coincidence of the indexing.  Say what is meant instead.
                    //
                    // The nearest level below is this box's own bottom, klo_src: a nest
                    //    that starts above k = 0 holds nothing at klo in xvel_tmp.
                    xvel_arr(i,j,k) = (z_dst < z_first) ? xvel_tmp_arr(i,j,klo_src)
                                                        : xvel_tmp_arr(i,j,khi_src);
                }
            });

            ParallelFor(bxy, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // Prevent averaging outside this nest's subdomain
                int jj  = std::max(std::min(j  ,box_jmax),box_jmin);
                int jjm = std::max(std::min(j-1,box_jmax),box_jmin);

                int kstart = klo_src;
                Real z_dst = Real(0.25) * ( z_nd_arr(i,j,k  ) + z_nd_arr(i+1,j,k  )
                                          + z_nd_arr(i,j,k+1) + z_nd_arr(i+1,j,k+1) );
                Real z_lo_src = Real(0.25) *
                    ( ph_arr(i,jj ,kstart  ) + phb_arr(i,jj ,kstart  ) +
                      ph_arr(i,jj ,kstart+1) + phb_arr(i,jj ,kstart+1) +
                      ph_arr(i,jjm,kstart  ) + phb_arr(i,jjm,kstart  ) +
                      ph_arr(i,jjm,kstart+1) + phb_arr(i,jjm,kstart+1) ) / CONST_GRAV;

                const Real z_first = z_lo_src;

                bool found = false;
                int kend   = kstart;
                for (int lk(kstart+1); lk<=khi_src; ++lk) {
                    Real z_hi_src = Real(0.25) *
                    ( ph_arr(i,jj ,lk  ) + phb_arr(i,jj ,lk  ) +
                      ph_arr(i,jj ,lk+1) + phb_arr(i,jj ,lk+1) +
                      ph_arr(i,jjm,lk  ) + phb_arr(i,jjm,lk  ) +
                      ph_arr(i,jjm,lk+1) + phb_arr(i,jjm,lk+1) ) / CONST_GRAV;
                    if (z_dst >= z_lo_src && z_dst < z_hi_src) {
                        found = true;
                        kend  = lk;
                        break;
                    }
                    z_lo_src = z_hi_src;
                    kstart   = lk;
                }

                if (found) {
                    Real z_hi_src = Real(0.25) *
                    ( ph_arr(i,jj ,kend  ) + phb_arr(i,jj ,kend  ) +
                      ph_arr(i,jj ,kend+1) + phb_arr(i,jj ,kend+1) +
                      ph_arr(i,jjm,kend  ) + phb_arr(i,jjm,kend  ) +
                      ph_arr(i,jjm,kend+1) + phb_arr(i,jjm,kend+1) ) / CONST_GRAV;
                    Real dz_rat = (z_dst - z_lo_src) / (z_hi_src - z_lo_src);
                    Real yvel_hi = yvel_tmp_arr(i,j,kend  );
                    Real yvel_lo = yvel_tmp_arr(i,j,kstart);
                    yvel_arr(i,j,k) = ( yvel_hi - yvel_lo ) * dz_rat + yvel_lo;
                } else {
                    // Outside the source column: hold the nearest source level, as xvel does
                    //    above and as the cell-centered remap does for every primitive but
                    //    theta.
                    yvel_arr(i,j,k) = (z_dst < z_first) ? yvel_tmp_arr(i,j,klo_src)
                                                        : yvel_tmp_arr(i,j,khi_src);
                }
            });

        } // mfi

        if (verbose > 0) {
            auto count_flag = [&] (Real target) -> Real {
                return ReduceSum(remap_flag, 0,
                    [=] AMREX_GPU_HOST_DEVICE (Box const& tbx, Array4<Real const> const& f) -> Real
                    {
                        Real sum = zero;
                        amrex::Loop(tbx, [=,&sum] (int i, int j, int k) noexcept
                        {
                            if (f(i,j,k) == target) { sum += one; }
                        });
                        return sum;
                    });
            };
            Real n_below_klo = count_flag(one);
            Real n_above     = count_flag(two);
            Real n_below_int = count_flag(three);
            Real n_unhandled = count_flag(four);
            ParallelDescriptor::ReduceRealSum(n_below_klo);
            ParallelDescriptor::ReduceRealSum(n_above);
            ParallelDescriptor::ReduceRealSum(n_below_int);
            ParallelDescriptor::ReduceRealSum(n_unhandled);

            const Real n_tot = static_cast<Real>(geom[lev].Domain().numPts());
            const Real n_pln = static_cast<Real>(geom[lev].Domain().length(0)) *
                               static_cast<Real>(geom[lev].Domain().length(1));

            Print() << " " << std::endl;
            Print() << "Cells whose height lies outside the wrfinput column, and are"
                    << " therefore extrapolated rather than interpolated:" << std::endl;
            Print() << "  below the source column, bottom plane : " << n_below_klo
                    << " of " << n_pln << " (" << Real(100)*n_below_klo/n_pln << "% of that plane)"
                    << std::endl;
            Print() << "  below the source column, interior     : " << n_below_int << std::endl;
            Print() << "  above the source column               : " << n_above << std::endl;
            const Real n_extrap = n_below_klo + n_below_int + n_above;
            Print() << "  total                                 : " << n_extrap
                    << " of " << n_tot << std::endl;
            Print() << "  (these are extrapolated from the two nearest source levels; theta"
                    << " linearly, every other primitive held)" << std::endl;

            if (n_unhandled > zero) {
                Print() << " " << std::endl;
                Print() << "WARNING: " << n_unhandled << " cells lie outside the wrfinput column "
                           "in a box that holds fewer than two source levels, so there was "
                           "nothing to extrapolate from and they keep the value the read left "
                           "at their index, which belongs to a different height.  This is not "
                           "expected; it means a grid is only one cell deep in z.\n";
            }

            Print() << " " << std::endl;
        }
    }

    // **************************************************************************
    // Rebalance the WRF state
    // **************************************************************************
    if (read_atmos_state) {
        Print() << "The state read from WRF is being rebalanced!\n";

        MultiFab rho (lev_new[Vars::cons], make_alias, Rho_comp, 1);

        MultiFab theta(rho.boxArray(), rho.DistributionMap(), 1, 0);
        MultiFab::Copy(theta, lev_new[Vars::cons], RhoTheta_comp, 0, 1, 0);
        MultiFab::Divide(theta, lev_new[Vars::cons], Rho_comp , 0, 1, 0);

        MultiFab qv(rho.boxArray(), rho.DistributionMap(), 1, 0);
        MultiFab::Copy(qv, lev_new[Vars::cons], RhoQ1_comp, 0, 1, 0);
        MultiFab::Divide(qv, lev_new[Vars::cons], Rho_comp , 0, 1, 0);

        MultiFab qt(lev_new[Vars::cons].boxArray(), lev_new[Vars::cons].DistributionMap(), 1, 0);
        int n_qstate_into_total = micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size();
        make_qt(lev_new[Vars::cons], qt, n_qstate_into_total);

        bool maintain_Th = true;
        rebalance_columns(rho, theta, qv, qt, z_phys_nd[lev].get(), geom[lev], maintain_Th);

        // Update (rho qv) in the state
        MultiFab::Multiply(qv, rho, 0, 0, 1, 0);
        MultiFab::Copy(lev_new[Vars::cons], qv, 0, RhoQ1_comp, 1, 0);

        // Update (rho theta) in the state
        MultiFab::Multiply(theta, rho, 0, 0, 1, 0);
        MultiFab::Copy(lev_new[Vars::cons], theta, 0, RhoTheta_comp, 1, 0);
    }

    // **************************************************************************
    // Initialize the base state
    //
    // NOTE: On the interp_atmos_from_coarse path the caller rebuilds the base state
    //       itself, after this level's terrain has been finalized by init_zphys and
    //       before it interpolates the atmospheric state from the coarse level.
    //       See MakeNewLevelFromCoarse.
    // **************************************************************************
    if (!read_atmos_state) {
        // The SST/TSK time slices, as at the end of this routine
        if (!nc_low_file.empty()) {
            init_fine_low_slices(lev, /*restarting=*/ false);
        }
        Print() << "Surface-only initialization from wrfinput complete at level " << lev << ".\n";
        Print() << "The atmospheric state and the base state will be built by the caller.\n";
        return;
    }

    rebuild_base_state_from_wrfinput(lev, base_state[lev]);

    // rho0 is consumed below by read_and_convert_from_wrfbdy (via scale_bdy_normal_by_rho0),
    // including one cell outside the domain -- which is why the routine above fills the
    // base state's ghost cells as well as its valid region.
    MultiFab r_hse (base_state[lev], make_alias, BaseState::r0_comp, 1);

    // *******************************************************************************************
    // Initialize the bdy data
    // *******************************************************************************************
    if (solverChoice.use_real_bcs && (lev == 0))
    {
        if (geom[0].isPeriodic(0) || geom[0].isPeriodic(1) ) {
             amrex::Error("Cannot set periodic lateral boundary conditions when reading in real boundary values");
        }

        if (nc_bdy_file.empty()) {
            amrex::Error("NetCDF boundary file name must be provided via input");
        }

        // The wrfbdy file named in the inputs file is authoritative on this pathway, so an
        // erfbdy file is read only if the user has explicitly asked for one with
        // erf.use_erfbdy.  If it was asked for but isn't there we simply read wrfbdy, which
        // gives the same boundary data; the erfbdy file is only a faster way to get it.
        std::string erfbdy_header = erfbdy_file + "/Header";
        if (use_erfbdy && !FileSystem::Exists(erfbdy_header)) {
            Print() << "erf.use_erfbdy is true but there is no file " << erfbdy_header
                    << " -- reading the boundary data from " << nc_bdy_file << " instead" << std::endl;
            use_erfbdy = false;
        }
        if (write_erfbdy) {
            nvars_erfbdy = WRFBdyVars::NumTypes;
        }

        // Path 1: Load from existing erfbdy file.
        if (use_erfbdy) {
            Print() << "Loading boundary data from erfbdy file: " << erfbdy_file << std::endl;

            // Read metadata and times from erfbdy.
            int ntimes_erfbdy;
            Vector<double> bdy_times;
            bdy_time_interval = read_times_from_erfbdy(erfbdy_file, geom[lev].Domain(),
                                                       ntimes_erfbdy, nvars_erfbdy, real_width,
                                                       bdy_times, start_bdy_time, final_bdy_time);

            if (nvars_erfbdy != WRFBdyVars::NumTypes) {
                amrex::Error("ERFBdy cache has an unsupported boundary-variable layout; regenerate it from wrfbdy");
            }

            Print() << "erfbdy file contains " << ntimes_erfbdy << " time slices" << std::endl;
            Print() << "start_bdy_time = " << start_bdy_time << std::endl;
            Print() << "final_bdy_time = " << final_bdy_time << std::endl;
            Print() << "bdy_time_interval = " << bdy_time_interval << std::endl;

            bdy_data_xlo.resize(ntimes_erfbdy);
            bdy_data_xhi.resize(ntimes_erfbdy);
            bdy_data_ylo.resize(ntimes_erfbdy);
            bdy_data_yhi.resize(ntimes_erfbdy);

            // Load the first 2 times for simulation initialization.
            for (int itime = 0; itime < std::min(2, ntimes_erfbdy); ++itime) {
                read_from_erfbdy(itime, erfbdy_file,
                                 bdy_data_xlo, bdy_data_xhi,
                                 bdy_data_ylo, bdy_data_yhi,
                                 nvars_erfbdy, real_width);
                Print() << "Loaded erfbdy time slice " << itime << std::endl;
            }

            Print() << "Read in boundary data with width "  << real_width << std::endl;
            Print() << "Running with relaxation width: " << real_width << std::endl;
        }
        // Path 2: Load from wrfbdy and optionally write to erfbdy.
        else {
            if (nc_bdy_file.empty()) {
                amrex::Error("NetCDF boundary file name must be provided via input");
            }

            bdy_time_interval = read_times_from_wrfbdy(nc_bdy_file,
                                                       bdy_data_xlo, bdy_data_xhi, bdy_data_ylo, bdy_data_yhi,
                                                       start_bdy_time, final_bdy_time, use_theta_m_bdy);

            int ntimes_total = bdy_data_xlo.size();
            Vector<double> bdy_times(ntimes_total);

            // Initialize erfbdy file.
            if (write_erfbdy) {
                for (int itime = 0; itime < ntimes_total; ++itime) {
                    bdy_times[itime] = start_bdy_time + itime * bdy_time_interval;
                }

                InitERFBdyFile(erfbdy_file, ntimes_total, bdy_times,
                               geom[lev].Domain(), nvars_erfbdy, real_width);
                Print() << "Initialized erfbdy file: " << erfbdy_file << std::endl;
            }

            // *******************************************************************************************
            // We intentionally only read in the first three slices here ... we will read the rest in
            // as needed during the time stepping procedure
            // *******************************************************************************************
            int ntimes = bdy_data_xlo.size(); ntimes = amrex::min(ntimes, 3);
            Array<MultiFab*, AMREX_SPACEDIM> area_vec = {ax[lev].get(), ay[lev].get(), az[lev].get()};
            bool is_anelastic = (solverChoice.compressibility_type[0] != CompressibilityType::FullyCompressible);
            for (int itime = 0; itime < ntimes; itime++)
            {
                read_and_convert_from_wrfbdy(itime, nc_bdy_file,
                                             bdy_data_xlo, bdy_data_xhi, bdy_data_ylo, bdy_data_yhi,
                                             wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                             mapfac[lev],
                                             z_phys_cc[lev], z_phys_nd[lev],
                                             lev_new[Vars::xvel], lev_new[Vars::yvel], lev_new[Vars::cons],
                                             r_hse, area_vec, geom[lev], use_moist, use_theta_m_bdy,
                                             domain_bcs_type,
                                             real_width, bdy_time_interval, is_anelastic);

                // Write this time to erfbdy.
                if (write_erfbdy) {
                    WriteERFBdyTimeSlice(erfbdy_file, itime,
                                         bdy_data_xlo[itime], bdy_data_xhi[itime],
                                         bdy_data_ylo[itime], bdy_data_yhi[itime],
                                         nvars_erfbdy);
                    Print() << "Wrote erfbdy time index " << itime << " of " << ntimes_total-1 << std::endl;
                }
            } // itime

            // If writing erfbdy and we have more than 3 times, then process the remaining times.
            if (write_erfbdy && ntimes_total > 3) {
                Print() << "Processing remaining " << ntimes_total - 3 << " boundary times..." << std::endl;
                for (int itime = 3; itime < ntimes_total; ++itime) {
                    read_and_convert_from_wrfbdy(itime, nc_bdy_file,
                                                 bdy_data_xlo, bdy_data_xhi, bdy_data_ylo, bdy_data_yhi,
                                                 wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                                 mapfac[lev],
                                                 z_phys_cc[lev], z_phys_nd[lev],
                                                 lev_new[Vars::xvel], lev_new[Vars::yvel], lev_new[Vars::cons],
                                                 r_hse, area_vec, geom[lev], use_moist, use_theta_m_bdy,
                                                 domain_bcs_type,
                                                 real_width, bdy_time_interval, is_anelastic);

                    WriteERFBdyTimeSlice(erfbdy_file, itime,
                                         bdy_data_xlo[itime], bdy_data_xhi[itime],
                                         bdy_data_ylo[itime], bdy_data_yhi[itime],
                                         nvars_erfbdy);
                    Print() << "Wrote erfbdy time index " << itime << " of " << ntimes_total-1 << std::endl;

                    bdy_data_xlo[itime].clear();
                    bdy_data_xhi[itime].clear();
                    bdy_data_ylo[itime].clear();
                    bdy_data_yhi[itime].clear();
                }
                Print() << "Completed writing erfbdy times" << std::endl;
            } // itime
        } // use_erfbdy

        //
        // Start at the earliest time (read_from_wrfbdy)
        // Note we only have start_bdy_time if at level 0 and init_type == InitType::WRFInput or InitType::Metgrid
        //
        // Note that t_new and t_old carry *elapsed* time, not total time
        //
        if (lev == 0) {
            Print() << "start_bdy_time is " << std::setprecision(timeprecision) << start_bdy_time
                    << " from wrfbdy but note that time variable in simulation is elapsed time" << std::endl;
            t_new[lev] = zero;
            t_old[lev] = -bogus_large_value;
        } else {
            t_new[lev] = t_new[0];
            t_old[lev] = t_old[0];
        }
    } // use_real_bcs && (lev == 0)

    // *******************************************************************************************
    // Initialize the low data if available
    // *******************************************************************************************
    if ((lev == 0) && !nc_low_file.empty())
    {
        low_time_interval = read_times_from_wrflow(nc_low_file, low_data_zlo, start_low_time, final_low_time);

        int ntimes = low_data_zlo.size();
        sst_lev[lev].resize(ntimes);
        tsk_lev[lev].resize(ntimes);

        // We can possibly run out of memory if we load all of wrfbdy and all of wrflow
        // Thus we only load the first two time slices here and load more only if needed
        ntimes = amrex::min(ntimes, 3);

        for (int itime(0); itime < ntimes; ++itime) {
            read_from_wrflow(itime, nc_low_file, geom[0].Domain(), low_data_zlo);

            update_sst_tsk(lev, itime, geom[lev], ba2d[lev],
                           sst_lev[lev], tsk_lev[lev],
                           m_SurfaceLayer[Orientation(Direction::z, Orientation::low)], low_data_zlo,
                           lev_new[Vars::cons], lmask_lev[lev][0], use_moist);
        }
    } // lev == 0 && nc_low_file exists

    // A finer level that read its own init file: its SST/TSK time slices come from its own
    // wrflow file if it has one and otherwise, all of them, from its parent
    if ((lev > 0) && !nc_low_file.empty()) {
        init_fine_low_slices(lev, /*restarting=*/ false);
    }
}


/**
 * Helper function to initialize hydrostatic base state data from WRF dataset
 *
 * The profile is built analytically from the six WRF reference-state parameters
 * and the ERF cell-centered heights; PB and ALB from the file are not used.
 *
 * @param subdomain        Box specifying the index space we are to initialize
 * @param l_rdOcp          Real constant specifying Rydberg constant ($R_d$) divided by specific heat at constant pressure ($c_p$); currently unused, the constexpr RdoCp is used instead
 * @param p_hse            MultiFab holding the hydrostatic base state pressure to be initialized
 * @param pi_hse           MultiFab holding the hydrostatic base state Exner pressure to be initialized
 * @param th_hse           MultiFab holding the hydrostatic base state potential temperature to be initialized
 * @param qv_hse           MultiFab holding the hydrostatic base state qv to be initialized
 * @param r_hse            MultiFab holding the hydrostatic base state density to be initialized
 * @param mf_PB            MultiFab holding WRF data specifying base state pressure; currently unused
 * @param mf_ALB           MultiFab holding inverse density perturbation data; currently unused
 * @param z_phys_cc        Cell-centered z-coordinate MultiFab; required, must not be null
 * @param bsp              Reference-state parameters and the layer interfaces derived from
 *                         them; set_layer_interfaces() must already have been called
 */
void
init_base_state_from_wrfinput (const Box& subdomain,
                               const Real& /*l_rdOcp*/,
                               MultiFab& p_hse,
                               MultiFab& pi_hse,
                               MultiFab& th_hse,
                               MultiFab& qv_hse,
                               MultiFab& r_hse,
                               MultiFab& /*mf_PB*/,
                               MultiFab* /*mf_ALB*/,
                               MultiFab* z_phys_cc,
                               const BaseStateParams& bsp)
{
    const auto& dom_lo = lbound(subdomain);

    // The analytic inversion below is a function of the true cell-centered
    // height, so z_phys_cc is required here -- it is dereferenced unconditionally
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(z_phys_cc != nullptr,
                                     "init_base_state_from_wrfinput requires z_phys_cc");

    // **************************************************************************
    // The WRF reference state is piecewise in log-pressure:
    //   (1) troposphere      T = T00  + TLP       * ln(p/P00)         p >  P_iso
    //   (2) isothermal layer T = TISO                       P_STRAT < p <= P_iso
    //   (3) stratosphere     T = TISO + TLP_STRAT * ln(p/P_STRAT)     p <= P_STRAT
    // Each piece inverts to p(z) in closed form under dp/dz = -rho g.  The two
    // interface heights were precomputed once by bsp.set_layer_interfaces(), which
    // is also where the parameters were validated and reported; here we only need
    // to copy them into locals that the device kernel can capture.
    // **************************************************************************
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bsp.is_set,
                                     "init_base_state_from_wrfinput requires that "
                                     "set_layer_interfaces() has been called on bsp");

    const Real T00        = bsp.T00;
    const Real P00        = bsp.P00;
    const Real TLP        = bsp.TLP;
    const Real TISO       = bsp.TISO;
    const Real TLP_STRAT  = bsp.TLP_STRAT;
    const Real P_STRAT    = bsp.P_STRAT;
    const Real P_iso      = bsp.P_iso;
    const Real z_iso      = bsp.z_iso;
    const Real z_strat    = bsp.z_strat;
    const bool use_strat  = bsp.use_strat;

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(p_hse,TilingIfNotGPU()); mfi.isValid(); ++mfi) {

        // The base state must be valid in its ghost cells as well: physbcs_base is
        // not applied until after init_from_wrfinput returns, but r_hse is consumed
        // before that (read_and_convert_from_wrfbdy -> scale_bdy_normal_by_rho0
        // reads rho0 one cell outside the domain).  Leaving the ghost cells at the
        // setVal(0) from ERF_MakeNewArrays would divide by zero there, so fill the
        // grown box here just as the pre-analytic version of this routine did.
        Box gtbx = mfi.growntilebox();

        // z_phys_cc carries fewer ghost cells than the base state, so clamp the
        // height lookup into the region where it is FILLED; that gives the outer
        // ghost cells a zeroth-order extrapolation of the profile.
        //
        // "Filled" is not the same as "allocated", which is what this used to clamp
        // to.  At this point in the initialization make_terrain_fitted_coords has not
        // run yet -- init_zphys follows init_only on the branch that reads a wrfinput
        // file -- so z_phys_nd still holds its initial poison outside the domain, and
        // make_zcc averages eight of those nodes into each z_phys_cc halo cell.  Across
        // a non-periodic face FillBoundary cannot replace them.
        //
        // Intersecting with the domain keeps the halo cells that lie inside it, which
        // FillBoundary does fill from a neighboring box, and clamps only the ones
        // outside it onto the nearest real column.
        const Box  zbx  = amrex::grow(mfi.validbox(), z_phys_cc->nGrowVect()) & subdomain;
        const auto z_lo = lbound(zbx);
        const auto z_hi = ubound(zbx);

        const Array4<Real      >&  p_hse_arr =  p_hse.array(mfi);
        const Array4<Real      >& th_hse_arr = th_hse.array(mfi);
        const Array4<Real      >& qv_hse_arr = qv_hse.array(mfi);
        const Array4<Real      >&  r_hse_arr =  r_hse.array(mfi);
        const Array4<Real      >& pi_hse_arr = pi_hse.array(mfi);

        const Array4<const Real>& z_cc_arr   = z_phys_cc->const_array(mfi);

        ParallelFor(gtbx, [=,zero_d=zero,RdoCp_d=RdoCp]
                    AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            const int ii = amrex::min(amrex::max(i, z_lo.x), z_hi.x);
            const int jj = amrex::min(amrex::max(j, z_lo.y), z_hi.y);
            const int kk = amrex::min(amrex::max(k, z_lo.z), z_hi.z);

            // Analytical inversion with true CC heights, branching on the layer
            Real Pd, Td;
            const Real z = z_cc_arr(ii,jj,kk);
            if (z <= z_iso) {
                // Troposphere: z = -(R_d/g) * (T00*x + TLP*x^2/2), x = ln(p/P00)
                const Real ToA  = T00 / TLP;
                const Real disc = amrex::max(ToA*ToA - two*CONST_GRAV*z/(TLP*R_d), zero_d);
                Pd = P00 * std::exp(-ToA + std::sqrt(disc));
                Td = T00 + TLP * std::log(Pd/P00);
            }
            else if (!use_strat || z <= z_strat) {
                // Isothermal layer: exponential decay with scale height R_d*TISO/g
                Pd = P_iso * std::exp(-CONST_GRAV*(z - z_iso)/(R_d*TISO));
                Td = TISO;
            }
            else {
                // Upper stratosphere. Same quadratic as the troposphere with
                // (TISO, TLP_STRAT, P_STRAT, z_strat) in place of (T00, TLP, P00, 0).
                // NOTE: TLP_STRAT is negative, so the root must NOT be folded as
                // sqrt(X)/TLP_STRAT -> sqrt(X/TLP_STRAT^2); that drops the sign.
                const Real disc = amrex::max(TISO*TISO
                                  - two*TLP_STRAT*CONST_GRAV*(z - z_strat)/R_d, zero_d);
                Pd = P_STRAT * std::exp((-TISO + std::sqrt(disc))/TLP_STRAT);
                Td = TISO + TLP_STRAT * std::log(Pd/P_STRAT);
            }

            // Fill HSE arrays for balancing
             p_hse_arr(i,j,k) = Pd;
            th_hse_arr(i,j,k) = getThgivenTandP(Td, Pd, RdoCp_d);
            qv_hse_arr(i,j,k) = zero;
             r_hse_arr(i,j,k) = getRhogivenThetaPress(th_hse_arr(i,j,k), Pd, RdoCp_d);
            pi_hse_arr(i,j,k) = getExnergivenP(Pd, RdoCp_d);
        });
    }

    // **************************************************************************
    // Rebalance the base state since state from WRFInput since it does not
    // discretely satisfy dp0/dz = -rho0 g on the ERF grid
    // **************************************************************************
    int k_dom_lo = dom_lo.z;

    // The vertical integration below is seeded with the analytic profile in the
    // lowest cell of each column, z_cc(i,j,klo) and p_hse(i,j,klo), not with
    // (P00,T00); read_base_state_params_from_wrfinput has already guaranteed that
    // the parameters those were built from are positive and finite.


    Real grav = CONST_GRAV;

    for (MFIter mfi(th_hse,TileNoZ()); mfi.isValid(); ++mfi)
    {
            Box bx  = mfi.tilebox();
            int klo = bx.smallEnd(2);
            int khi = bx.bigEnd(2);

            //
            // The integration below is bottom-up: the value in cell k depends only on
            // cells at or below k.  A box that stops below the top of the region is
            // therefore perfectly well defined -- it produces exactly the values the
            // full-height column would have had in the cells it does contain -- so we
            // deliberately do NOT require khi to reach the top.  That is what lets a
            // refined level cover only the lower part of the domain, which is the normal
            // way to nest an LES patch inside a mesoscale parent.  Cells above such a
            // patch simply do not exist at this level; they are covered by the parent.
            //
            // klo is a different matter: each column is seeded from the analytic profile
            // in the lowest cell of the region and then marched upward, so every box must
            // start there.  A box that starts higher is either stacked on another box of
            // this level (grids split in z; amr.no_box_split_dir = 2, the default, rules
            // that out) or a separate patch that starts at a different k from the lowest
            // one on this level.
            //
            // NOTE: TileNoZ() above guarantees that klo/khi are the *box's* z extent
            //       rather than a tile's, so each column is integrated exactly once.
            //
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(klo == k_dom_lo,
                                             "init_base_state_from_wrfinput requires every grid "
                                             "of a level to start at the same k, the lowest on "
                                             "that level: each column is seeded there and "
                                             "integrated upward.  A grid starting higher is "
                                             "either split from one below it in z (keep "
                                             "amr.no_box_split_dir = 2, the default) or a patch "
                                             "that starts at a different k from another patch "
                                             "on the level (start them at the same k).");
            bx.makeSlab(2,klo);

            const Array4<Real>&  r_hse_arr = r_hse.array(mfi);
            const Array4<Real>&  p_hse_arr = p_hse.array(mfi);
            const Array4<Real>& pi_hse_arr = pi_hse.array(mfi);

            const Array4<const Real>& th_hse_arr = th_hse.const_array(mfi);
            const Array4<const Real>& z_cc_arr   = z_phys_cc->const_array(mfi);

            ParallelFor(bx, [=,RdoCp_d=RdoCp]
                        AMREX_GPU_DEVICE(int i, int j, int /*k*/) noexcept
            {
                // Integrate from surface to domain top
                Real T_hi;
                Real z_lo, z_hi;
                Real R_lo, R_hi;
                Real Th_lo, Th_hi;
                Real P_lo, P_hi;
                Real rho_tot_hi, rho_tot_lo;

                Real dz, F, C;

                Real qv_lo = zero;
                Real qv_hi = zero;

                z_lo =  z_cc_arr(i,j,klo);
                P_lo = p_hse_arr(i,j,klo);
                for (int k(klo+1); k<=khi; ++k) {
                    z_hi = z_cc_arr(i,j,k);
                    dz   = z_hi - z_lo;

                    // Establish known constant
                    Th_lo = th_hse_arr(i,j,k-1);
                    R_lo  = getRhogivenThetaPress(Th_lo, P_lo, RdoCp_d, qv_lo);
                    rho_tot_lo = R_lo;
                    C  = -P_lo + myhalf*rho_tot_lo*grav*dz;

                    // Initial guess and residual
                    P_hi  =  p_hse_arr(i,j,k);
                    Th_hi = th_hse_arr(i,j,k);
                    T_hi  = getTgivenPandTh(P_hi, Th_hi, RdoCp_d);
                    R_hi  = getRhogivenThetaPress(Th_hi, P_hi, RdoCp_d, qv_hi);
                    rho_tot_hi = R_hi;
                    F = P_hi + myhalf*rho_tot_hi*grav*dz + C;

                    // Do iterations
                    bool maintain_Th = true;
                    HSEutils::Newton_Raphson_hse(RdoCp_d, dz,
                                                 grav, C, Th_hi, T_hi,
                                                 qv_hi, qv_hi,
                                                 P_hi, R_hi, F, maintain_Th);

                    // Assign data
                     r_hse_arr(i,j,k) = R_hi;
                     p_hse_arr(i,j,k) = P_hi;
                    pi_hse_arr(i,j,k) = getExnergivenP(P_hi, RdoCp_d);

                    P_lo = P_hi;
                    z_lo = z_hi;
                }
            });
    } // mfi
}

/**
 * Re-read the WRF reference-state parameters after a restart.
 *
 * wrf_bsp is filled by init_from_wrfinput at level 0, which only runs on a cold start.
 * The six parameters it holds are not written to the checkpoint, so after a restart
 * wrf_bsp still holds its constructed defaults with is_set == false.  Level 0 does not
 * notice, because its base state is read back from the checkpoint -- but the first
 * regrid that creates or remakes a refined level calls rebuild_base_state_from_wrfinput,
 * and that aborts on the is_set assertion in init_base_state_from_wrfinput.
 *
 * The wrfinput file is still the authoritative source for these parameters and is still
 * available, so simply read them again rather than carrying them in the checkpoint.
 */
void
ERF::restore_base_state_params_on_restart ()
{
    if (solverChoice.init_type != InitType::WRFInput) { return; }
    if (nc_init_file.empty() || nc_init_file[0].empty()) { return; }

    // Same construction as the lev == 0 branch of init_from_wrfinput: read the level-0
    // file's values on top of the defaults, then derive the layer interfaces from them.
    read_base_state_params_from_wrfinput(nc_init_file[0][0], wrf_bsp);
    wrf_bsp.set_layer_interfaces();

    AMREX_ALWAYS_ASSERT(wrf_bsp.is_set);
}

/**
 * Build the WRF base state on the grids of base_state_mf at this level.
 *
 * This is the construction init_from_wrfinput performs at initialization, factored out so
 * that a level remade by a regrid can run exactly the same procedure rather than inheriting
 * a base state interpolated from its parent.  Every level uses the SAME reference
 * parameters (wrf_bsp, read from the level-0 file), evaluated at this level's own
 * cell-centered heights -- that is what makes the base states of the levels consistent
 * with one another.
 *
 * @param lev            Level to build the base state at
 * @param base_state_mf  Base state MultiFab to fill (base_state[lev], or a temporary
 *                       standing in for it during a regrid)
 */
void
ERF::rebuild_base_state_from_wrfinput (int lev, MultiFab& base_state_mf)
{
    AMREX_ALWAYS_ASSERT(z_phys_cc[lev] != nullptr);

    MultiFab r_hse (base_state_mf, make_alias, BaseState::r0_comp, 1);
    MultiFab p_hse (base_state_mf, make_alias, BaseState::p0_comp, 1);
    MultiFab pi_hse(base_state_mf, make_alias, BaseState::pi0_comp, 1);
    MultiFab th_hse(base_state_mf, make_alias, BaseState::th0_comp, 1);
    MultiFab qv_hse(base_state_mf, make_alias, BaseState::qv0_comp, 1);

    // mf_PB / mf_ALB are unused by the routine (the base state is built entirely from the
    // six reference parameters and z_phys_cc), so there is nothing to hand it here.
    //
    // The routine takes two things from the region box.  One is the k index at which each
    // column starts: it seeds the column from the analytic profile in that cell and
    // integrates upward.  That is the bottom of this level's grids, not of its Domain: a
    // nest may start above k = 0 (e.g. a shallow nest whose grids start at k = 2), and
    // its columns are then seeded in their own lowest cell.  The routine still requires
    // every grid to reach that bottom, i.e. that the grids are not split in z.  The other
    // is the clamp on the height lookup for the ghost cells (z_phys_cc is not filled
    // outside the region), so the ghost cells below such a nest get the profile at the
    // height of its lowest cell; they are replaced below.
    const Box& domain = geom[lev].Domain();
    Box region = domain;
    region.setSmall(2, base_state_mf.boxArray().minimalBox().smallEnd(2));
    MultiFab dummy_PB;
    if (lev == 0) {
        init_base_state_from_wrfinput(region, solverChoice.rdOcp,
                                      p_hse, pi_hse, th_hse, qv_hse, r_hse,
                                      dummy_PB, nullptr, z_phys_cc[lev].get(),
                                      wrf_bsp);
    } else {
        //
        // The routine rebalances the valid cells only.  On a refined level, build on the
        //    boxes grown by all of the base state's lateral ghost cells, so that each ghost
        //    column is built and rebalanced as it would be were it valid, the same in every
        //    box it is a ghost of.  (Not on level 0, whose heights outside the domain are not
        //    yet set when this is first called, and which has no coarse/fine boundary.)
        //
        const IntVect ngb = base_state_mf.nGrowVect();
        AMREX_ALWAYS_ASSERT(ngb[0] == ngb[1]);
        const IntVect ng_g(0, 0, ngb[2]);

        MultiFab bs_g;
        std::unique_ptr<MultiFab> z_nd_g, z_cc_g;
        make_base_state_on_grown_boxes(lev, base_state_mf, ngb[0], ng_g, bs_g, z_nd_g, z_cc_g);

        MultiFab r_g (bs_g, make_alias, BaseState::r0_comp, 1);
        MultiFab p_g (bs_g, make_alias, BaseState::p0_comp, 1);
        MultiFab pi_g(bs_g, make_alias, BaseState::pi0_comp, 1);
        MultiFab th_g(bs_g, make_alias, BaseState::th0_comp, 1);
        MultiFab qv_g(bs_g, make_alias, BaseState::qv0_comp, 1);

        init_base_state_from_wrfinput(region, solverChoice.rdOcp,
                                      p_g, pi_g, th_g, qv_g, r_g,
                                      dummy_PB, nullptr, z_cc_g.get(),
                                      wrf_bsp);

        copy_base_state_from_grown_boxes(lev, base_state_mf, bs_g);
    }

    //
    // Below a nest that starts above k = 0, the ghost cells lie inside the domain, so
    // physbcs_base does not fill them, and the profile above put them at the height of the
    // nest's lowest cell: p_0 there is off by about rho_0 g dz.  make_gradp_pert reads them
    // (p(k-1) at the nest's lowest cell, where that is not the domain bottom).  Give them
    // the parent's base state, interpolated as interp_base_state_from_coarse does for a
    // level without a file of its own.  A nest that starts at k = 0 is untouched.
    //
    const int klo_region = region.smallEnd(2);
    if (lev > 0 && klo_region > domain.smallEnd(2))
    {
        const int ncomp = base_state_mf.nComp();
        MultiFab crse_fill(base_state_mf.boxArray(), base_state_mf.DistributionMap(),
                           ncomp, base_state_mf.nGrowVect());
        base_state[lev-1].FillBoundary(geom[lev-1].periodicity());
        InterpFromCoarseLevel(crse_fill, crse_fill.nGrowVect(),
                              IntVect(0,0,0), // only cells inside the domain are wanted
                              base_state[lev-1], 0, 0, ncomp,
                              geom[lev-1], geom[lev],
                              refRatio(lev-1), &cell_cons_interp,
                              domain_bcs_type, BCVars::cons_bc);

        for (MFIter mfi(base_state_mf); mfi.isValid(); ++mfi) {
            Box below = amrex::grow(mfi.validbox(), base_state_mf.nGrowVect()) & domain;
            below.setBig(2, klo_region-1);
            if (!below.ok()) { continue; }
            const Array4<Real      >& dst = base_state_mf.array(mfi);
            const Array4<Real const>& src = crse_fill.const_array(mfi);
            ParallelFor(below, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
            {
                dst(i,j,k,n) = src(i,j,k,n);
            });
        }
    }

    // FillBoundary to populate the internal ghost cells (no averaging in above call)
     r_hse.FillBoundary(geom[lev].periodicity());
     p_hse.FillBoundary(geom[lev].periodicity());
    pi_hse.FillBoundary(geom[lev].periodicity());
    th_hse.FillBoundary(geom[lev].periodicity());
    qv_hse.FillBoundary(geom[lev].periodicity());

    // The vertical ghost cells inside the domain, in balance with the grid next to them
    continue_base_state_hse_vertical(lev, base_state_mf);
}

/**
 * Helper function for verifying the top boundary is valid and computing the bottom boundary.
 *
 * @param mf_PH  MultiFab storing WRF terrain coordinate data (PH)
 * @param mf_PHB MultiFab storing WRF terrain coordinate data (PHB)
 * @param domain Box holding index space of computational domain
 * @return Height assigned to the top of the ERF domain
 */
Real
compute_terrain_top_and_bottom (const MultiFab& mf_PH,
                                const MultiFab& mf_PHB,
                                const Box& domain)
{
    Real z_top;

    //
    // Reductions for the bottom/top boundary (in that order)
    //
    // NOTE: These must use the ReduceOps machinery rather than hand-rolled
    //       Gpu::Atomic::Min/Max calls.  The Gpu::Atomic operations are *not*
    //       atomic when running on the host, so they lose updates as soon as
    //       this loop is threaded with OpenMP.  ReduceData holds one
    //       accumulator per thread as long as it is constructed (and read)
    //       outside of the OpenMP parallel region, as it is here.
    //
    ReduceOps<ReduceOpMin, ReduceOpMax> reduce_op_bot;
    ReduceOps<ReduceOpMin, ReduceOpMax> reduce_op_top;
    ReduceOps<ReduceOpMax>              reduce_op_km1;

    ReduceData<Real, Real> reduce_data_bot(reduce_op_bot);
    ReduceData<Real, Real> reduce_data_top(reduce_op_top);
    ReduceData<Real>       reduce_data_km1(reduce_op_km1);

    using ReduceTupleMinMax = typename decltype(reduce_data_bot)::Type;
    using ReduceTupleMax    = typename decltype(reduce_data_km1)::Type;

    //
    // ********************************************************************************
    //

    // Index type of (0,0,1)
    int klo = domain.smallEnd()[2];
    int khi = domain.bigEnd()[2]+1;

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(mf_PH, TilingIfNotGPU()); mfi.isValid(); ++mfi ) {
        //
        // NOTE: The slabs below must be built from the *tilebox* so that each
        //       (i,j) is visited exactly once.  Using the validbox here made
        //       every tile of a box revisit the entire slab.
        //
        // NOTE: The clamping bounds must still come from the validbox since
        //       they exist to keep the stencil inside this box's data.
        //
        Box vbx = mfi.validbox();
        Box tbx = mfi.tilebox();

        Box nodal_box = amrex::surroundingNodes(vbx);
        int ilo = nodal_box.smallEnd()[0];
        int ihi = nodal_box.bigEnd()[0];
        int jlo = nodal_box.smallEnd()[1];
        int jhi = nodal_box.bigEnd()[1];

        // For the top boundary
        Box Fab2dBox_hi, Fab2dBox_hi_m1;
        if (tbx.bigEnd(2) == khi) {
            Fab2dBox_hi    = makeSlab(tbx,2,khi  );
            Fab2dBox_hi_m1 = makeSlab(tbx,2,khi-1);
        }

        // For the bottom boundary
        Box Fab2dBox_lo;
        if (tbx.smallEnd(2) == klo) {
            Fab2dBox_lo = makeSlab(tbx,2,klo);
        }

        auto const& phb = mf_PHB.const_array(mfi);
        auto const& ph  = mf_PH.const_array(mfi);

        //
        // This loop computes the min and max values of the bottom surface
        //
        if (Fab2dBox_lo.ok()) {
            reduce_op_bot.eval(Fab2dBox_lo, reduce_data_bot,
            [=] AMREX_GPU_DEVICE(int i, int j, int /*k*/) noexcept -> ReduceTupleMinMax
            {
                int ii = std::max(std::min(i,ihi-1),ilo+1);
                int jj = std::max(std::min(j,jhi-1),jlo+1);
                Real z_calc_lo = Real(0.25) * ( ph (ii,jj  ,klo) + ph (ii-1,jj  ,klo) +
                                                ph (ii,jj-1,klo) + ph (ii-1,jj-1,klo) +
                                                phb(ii,jj  ,klo) + phb(ii-1,jj  ,klo) +
                                                phb(ii,jj-1,klo) + phb(ii-1,jj-1,klo) ) / CONST_GRAV;
                return {z_calc_lo, z_calc_lo};
            });
        }

        //
        // This loop computes the max value of the top surface
        //
        if (Fab2dBox_hi.ok()) {
            reduce_op_top.eval(Fab2dBox_hi, reduce_data_top,
            [=] AMREX_GPU_DEVICE(int i, int j, int /*k*/) noexcept -> ReduceTupleMinMax
            {
                int ii = std::max(std::min(i,ihi-1),ilo+1);
                int jj = std::max(std::min(j,jhi-1),jlo+1);
                Real z_calc_hi = Real(0.25) * ( ph (ii,jj  ,khi) + ph (ii-1,jj  ,khi) +
                                                ph (ii,jj-1,khi) + ph (ii-1,jj-1,khi) +
                                                phb(ii,jj  ,khi) + phb(ii-1,jj  ,khi) +
                                                phb(ii,jj-1,khi) + phb(ii-1,jj-1,khi) ) / CONST_GRAV;
                return {z_calc_hi, z_calc_hi};
            });
        }

        //
        // This loop computes the max value of the layer just below the top surface
        //
        if (Fab2dBox_hi_m1.ok()) {
            reduce_op_km1.eval(Fab2dBox_hi_m1, reduce_data_km1,
            [=] AMREX_GPU_DEVICE(int i, int j, int /*k*/) noexcept -> ReduceTupleMax
            {
                int ii = std::max(std::min(i,ihi-1),ilo+1);
                int jj = std::max(std::min(j,jhi-1),jlo+1);
                Real z_calc_hi = Real(0.25) * ( ph (ii,jj  ,khi-1) + ph (ii-1,jj  ,khi-1) +
                                                ph (ii,jj-1,khi-1) + ph (ii-1,jj-1,khi-1) +
                                                phb(ii,jj  ,khi-1) + phb(ii-1,jj  ,khi-1) +
                                                phb(ii,jj-1,khi-1) + phb(ii-1,jj-1,khi-1) ) / CONST_GRAV;
                return {z_calc_hi};
            });
        }
    } // mfi

    ReduceTupleMinMax hv_bot = reduce_data_bot.value(reduce_op_bot);
    ReduceTupleMinMax hv_top = reduce_data_top.value(reduce_op_top);
    ReduceTupleMax    hv_km1 = reduce_data_km1.value(reduce_op_km1);

    Real terrain_bottom_min = amrex::get<0>(hv_bot);
    Real terrain_bottom_max = amrex::get<1>(hv_bot);
    Real terrain_top_min    = amrex::get<0>(hv_top);
    Real terrain_top_max    = amrex::get<1>(hv_top);
    Real terrain_km1_max    = amrex::get<0>(hv_km1);

    ParallelDescriptor::ReduceRealMin(terrain_bottom_min);
    ParallelDescriptor::ReduceRealMin(terrain_top_min);

    ParallelDescriptor::ReduceRealMax(terrain_bottom_max);
    ParallelDescriptor::ReduceRealMax(terrain_top_max);
    ParallelDescriptor::ReduceRealMax(terrain_km1_max);

    Print() << "Terrain     has min value    = " << terrain_bottom_min << " and max value = " << terrain_bottom_max << std::endl;
    Print() << "Top of mesh has min value    = " << terrain_top_min    << " and max value = " << terrain_top_max << std::endl;

    // Average the top nodes to define a flat surface at the top
    z_top = myhalf * (terrain_top_min + terrain_top_max);

    // If this creates a case where z_k < z_{k-1} then we do what we used to do
    if (terrain_km1_max > z_top) {
        amrex::Print() << "Max of second-to-highest row = " << terrain_km1_max <<
                          " which is greater than average of top row so defaulting to alternate approach " << std::endl;
        z_top = myhalf * (terrain_km1_max + terrain_top_max);
    }

    amrex::Print() << "Warning: ProbHi(2) will be ignored; we are setting top of domain to " << z_top << std::endl;

    return z_top;
}

/**
 * Interpolate a field read from a wrfinput file onto a vertical grid that is refined
 * by rr_z relative to the grid the file is written on.
 *
 * A WRF nest shares its parent's eta levels, so a wrfinput file for a level that ERF
 * refines in the vertical carries only every rr_z-th layer of that level's grid.  The
 * interpolation here is linear in the vertical index -- that is, in the eta coordinate
 * the file is discretized on -- and it is applied in the same way to the geopotential
 * (PH and PHB) as to the state.  That is what keeps the two collocated: the nodal
 * heights built from the refined PH + PHB split each WRF layer into rr_z sublayers of
 * equal eta thickness, and the state is interpolated onto the centers of exactly those
 * sublayers.  The vertical remap that follows in init_from_wrfinput therefore has
 * essentially nothing left to move, rather than smoothing the profile a second time.
 *
 * Fine points whose bracketing coarse values lie outside the fab we were given fall
 * back on the nearest value we do have.  That happens only at the top of a patch that
 * stops below the top of the domain and is high enough that the file cannot supply the
 * layer above it.
 *
 * @param[in] crse_fab Fab holding the data on the file's vertical grid
 * @param[out] fine_fab Fab to fill on this level's vertical grid
 * @param[in] rr_z Vertical refinement ratio between the two
 */
void
refine_fab_in_z (const FArrayBox& crse_fab,
                 FArrayBox& fine_fab,
                 int rr_z)
{
    AMREX_ALWAYS_ASSERT(rr_z > 1);

    const Box& cbx = crse_fab.box();
    const Box& fbx = fine_fab.box();

    // The two fabs must agree in the horizontal; only the vertical is being changed
    AMREX_ALWAYS_ASSERT(cbx.smallEnd(0) == fbx.smallEnd(0) && cbx.bigEnd(0) == fbx.bigEnd(0));
    AMREX_ALWAYS_ASSERT(cbx.smallEnd(1) == fbx.smallEnd(1) && cbx.bigEnd(1) == fbx.bigEnd(1));

    const int clo = cbx.smallEnd(2);
    const int chi = cbx.bigEnd(2);

    //
    // A field that is staggered in z (PH, PHB, W) lives on the layer interfaces, where
    // every rr_z-th fine point coincides exactly with a coarse one.  A field that is
    // cell-centered in z lives at the layer midpoints, where the fine and the coarse
    // points interleave; the half-cell offsets below are what account for that.
    //
    const bool z_nodal = fbx.ixType().nodeCentered(2);

    const Array4<const Real>& crse_arr = crse_fab.const_array();
    const Array4<      Real>& fine_arr = fine_fab.array();

    const Real rr = static_cast<Real>(rr_z);

    ParallelFor(fbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        // Position of this fine point in the file's vertical index coordinate
        const Real xi = (z_nodal) ? static_cast<Real>(k) / rr
                                  : (static_cast<Real>(k) + myhalf) / rr - myhalf;

        const Real xi_lo = std::floor(xi);
        const int  kc    = static_cast<int>(xi_lo);
        const Real frac  = xi - xi_lo;

        const int kc_lo = amrex::min(amrex::max(kc  , clo), chi);
        const int kc_hi = amrex::min(amrex::max(kc+1, clo), chi);

        fine_arr(i,j,k) = (one - frac) * crse_arr(i,j,kc_lo) + frac * crse_arr(i,j,kc_hi);
    });
    Gpu::streamSynchronize();
}

/**
 * Helper function for initializing terrain coordinates from a WRF dataset.
 *
 * With terrain_reconstruction = Average every nodal height is averaged from the file.  Otherwise
 * only the surface is reconstructed, and the caller builds the rest of the column with
 * make_terrain_fitted_coords.
 *
 * The unused level argument is retained for interface compatibility.
 *
 * @param z_top Height assigned to the top of the ERF domain
 * @param subdomain Box specifying the index space we are initializing
 * @param z_phys MultiFab specifying the node-centered z coordinates of the terrain
 * @param mf_PH MultiFab storing WRF perturbation geopotential data
 * @param mf_PHB MultiFab storing WRF base-state geopotential data
 * @param terrain_reconstruction Average the file's heights onto the nodes, or reconstruct
 *                               the surface from them (Exact or Lim4)
 */
void
init_terrain_from_wrfinput (int /*lev*/,
                            Geometry& geom,
                            const Real& z_top,
                            const Box& subdomain,
                            MultiFab* z_phys_nd,
                            const MultiFab& mf_PH,
                            const MultiFab& mf_PHB,
                            NodalTerrainReconstruction terrain_reconstruction)
{
    Print() << "Constructing nodal heights (z_phys_nd)" << std::endl;

    if (terrain_reconstruction == NodalTerrainReconstruction::Average) {
        // PHB and PH are on z-faces (half dx / half dy ahead of zphys)
        Box z_face_box = convert(subdomain,IntVect(0,0,1));
        Box nodal_sub  = surroundingNodes(subdomain);

        for ( MFIter mfi(*z_phys_nd); mfi.isValid(); ++mfi )
        {
            Box gtbx = mfi.growntilebox();
            const Box fill_bx = erf_wrfinput::subdomain_fill_box(gtbx, mfi.validbox(), nodal_sub);
            if (!fill_bx.ok()) { continue; }

            // This copies from NC_zphys on z-faces to z_phys_nd on nodes
            const Array4<Real      >&      z_arr = z_phys_nd->array(mfi);
            const Array4<Real const>& nc_phb_arr = mf_PHB.const_array(mfi);
            const Array4<Real const>& nc_ph_arr  = mf_PH.const_array(mfi);

            // Prevent averaging from going into ghost cells
            int ilo = z_face_box.smallEnd()[0];
            int ihi = z_face_box.bigEnd()[0];
            int jlo = z_face_box.smallEnd()[1];
            int jhi = z_face_box.bigEnd()[1];
            int klo = z_face_box.smallEnd()[2];
            int khi = z_face_box.bigEnd()[2];

            //
            // z_top is the height of the top of the *domain*, so it is only the correct
            // value for the node at the top of the domain.  khi above is the top node of
            // `subdomain`, which for a refined level is boxes_at_level[lev][idx] -- and that
            // box need not reach the domain top: a nested LES patch is routinely refined
            // over only the lower part of the column.  Forcing z_top at khi in that case
            // would stretch the fine column all the way to the model top and produce a
            // terrain mapping that has nothing to do with the parent's.  So only pin the
            // top node to z_top when this really is the top of the domain; otherwise keep
            // the height averaged from the file, and extrapolate above it from that.
            //
            const int  khi_dom    = surroundingNodes(geom.Domain(),2).bigEnd(2);
            const bool box_at_top = (khi == khi_dom);

            ParallelFor(fill_bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                int ii = std::max(std::min(i,ihi),ilo);
                int jj = std::max(std::min(j,jhi),jlo);

                int im = std::max(std::min(i-1,ihi),ilo);
                int jm = std::max(std::min(j-1,jhi),jlo);

                if (k < klo) {
                    Real z_klo   = Real(0.25) * ( nc_ph_arr (ii,jj,klo  ) + nc_ph_arr (im,jj,klo  ) +
                                                  nc_ph_arr (ii,jm,klo  ) + nc_ph_arr (im,jm,klo) +
                                                  nc_phb_arr(ii,jj,klo  ) + nc_phb_arr(im,jj,klo  ) +
                                                  nc_phb_arr(ii,jm,klo  ) + nc_phb_arr(im,jm,klo) ) / CONST_GRAV;
                    Real z_klop1 = Real(0.25) * ( nc_ph_arr (ii,jj,klo+1) + nc_ph_arr (im,jj,klo+1) +
                                                  nc_ph_arr (ii,jm,klo+1) + nc_ph_arr (im,jm,klo+1) +
                                                  nc_phb_arr(ii,jj,klo+1) + nc_phb_arr(im,jj,klo+1) +
                                                  nc_phb_arr(ii,jm,klo+1) + nc_phb_arr(im,jm,klo+1) ) / CONST_GRAV;
                    // Extrapolate linearly below the surface -- note that z_phys_nd
                    // has more than one ghost node in the vertical, so this must
                    // depend on k rather than filling every ghost node with one value
                    z_arr(i, j, k) = z_klo - static_cast<Real>(klo-k) * (z_klop1 - z_klo);
                } else if (k > khi) {
                    Real z_khim1 = Real(0.25) * ( nc_ph_arr (ii,jj,khi-1) + nc_ph_arr (im,jj,khi-1) +
                                                  nc_ph_arr (ii,jm,khi-1) + nc_ph_arr (im,jm,khi-1) +
                                                  nc_phb_arr(ii,jj,khi-1) + nc_phb_arr(im,jj,khi-1) +
                                                  nc_phb_arr(ii,jm,khi-1) + nc_phb_arr(im,jm,khi-1) ) / CONST_GRAV;
                    Real z_khi   = Real(0.25) * ( nc_ph_arr (ii,jj,khi  ) + nc_ph_arr (im,jj,khi  ) +
                                                  nc_ph_arr (ii,jm,khi  ) + nc_ph_arr (im,jm,khi  ) +
                                                  nc_phb_arr(ii,jj,khi  ) + nc_phb_arr(im,jj,khi  ) +
                                                  nc_phb_arr(ii,jm,khi  ) + nc_phb_arr(im,jm,khi  ) ) / CONST_GRAV;
                    // Extrapolate linearly above the top node -- note that z_phys_nd has
                    // more than one ghost node in the vertical, so this must depend on k
                    // rather than filling every ghost node with one value.  The reference
                    // is z_top only if this box reaches the top of the domain; for a patch
                    // that stops lower down it is that patch's own top height.
                    Real z_ref = (box_at_top) ? z_top : z_khi;
                    z_arr(i, j, k) = z_ref + static_cast<Real>(k-khi) * (z_ref - z_khim1);
                } else if (k == khi) {
                    Real z_khi = Real(0.25) * ( nc_ph_arr (ii,jj,k) + nc_ph_arr (im,jj,k) +
                                                nc_ph_arr (ii,jm,k) + nc_ph_arr (im,jm,k) +
                                                nc_phb_arr(ii,jj,k) + nc_phb_arr(im,jj,k) +
                                                nc_phb_arr(ii,jm,k) + nc_phb_arr(im,jm,k) ) / CONST_GRAV;
                    z_arr(i, j, k) = (box_at_top) ? z_top : z_khi;
                } else {
                    // Note: wrfinput geopotentials ph, phb are only staggered in the vertical, i.e.,
                    //       they have dims (bottom_top_stag, south_north, west_east). On k==klo, we
                    //       will end up smoothing the terrain as we average from surface face centers
                    //       to nodes.
                    z_arr(i, j, k) = Real(0.25) * ( nc_ph_arr (ii,jj,k) + nc_ph_arr (im,jj,k) +
                                                    nc_ph_arr (ii,jm,k) + nc_ph_arr (im,jm,k) +
                                                    nc_phb_arr(ii,jj,k) + nc_phb_arr(im,jj,k) +
                                                    nc_phb_arr(ii,jm,k) + nc_phb_arr(im,jm,k) ) / CONST_GRAV;
                }
            });

            // Sanity check
            Print() << "Verifying grid integrity" << std::endl;
            const Box& vbox = mfi.validbox();
            if (vbox.smallEnd(2) == klo) {
                Box z_surf_faces = makeSlab(vbox, 2, klo) & makeSlab(nodal_sub, 2, klo);
                if (z_surf_faces.ok()) {
                    ParallelFor(z_surf_faces, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                    {
                        if (z_arr(i,j,k+1) < z_arr(i,j,k)) {
#ifdef AMREX_USE_GPU
                            AMREX_DEVICE_PRINTF("z values at (%d,%d,%d) and k+1 are %f, %f\n",
                                                i,j,k, z_arr(i,j,k), z_arr(i,j,k+1));
#else
                            printf("z values at (%d,%d,%d) and k+1 are %f, %f\n",
                                   i,j,k, z_arr(i,j,k), z_arr(i,j,k+1));
#endif
                            Error("Grid integrity issue detected");
                        }
                    });
                }
            } // tile includes zlo
        } // mfi
    } else {

        //
        // Only the surface is reconstructed.  make_terrain_fitted_coords, which the caller
        // runs next, builds every node above the surface -- and the ghost node below it --
        // from the surface and the 1-D zlevels_stag alone, so nodal heights reconstructed
        // at any higher level would simply be overwritten.  The checks on the mesh that is
        // actually used are made by the caller once that mesh has been built.
        //

        // PHB and PH are on z-faces
        Box z_face_dom = convert(subdomain,IntVect(0,0,1));

        // Z-face FAB for the surface slice of the WRF heights
        Box z_face_dom_slice = makeSlab(z_face_dom, 2, 0);
        FArrayBox z_slice_wrf(z_face_dom_slice, 1, The_Managed_Arena());
        z_slice_wrf.setVal<RunOn::Device>(zero);

        // Z_phys is nodal
        const int klo = convert(subdomain, IntVect(1,1,1)).smallEnd(2);

        // Fill the z-face fab with wrf heights -- each rank fills only the boxes it
        // owns, so the AllReduce below gathers the global slice.  A box stacked above
        // the surface does not hold it, and must not add to the sum.
        const Array4<Real>& z_slice_wrf_arr = z_slice_wrf.array();
        for ( MFIter mfi(mf_PH); mfi.isValid(); ++mfi ) {

            Box vbx = mfi.validbox();
            if (klo < vbx.smallEnd(2) || klo > vbx.bigEnd(2)) { continue; }
            vbx.makeSlab(2,0);
            vbx &= z_face_dom_slice;
            if (!vbx.ok()) { continue; }

            const Array4<const Real>& nc_phb_arr = mf_PHB.const_array(mfi);
            const Array4<const Real>& nc_ph_arr  = mf_PH.const_array(mfi);

            ParallelFor(vbx, [=] AMREX_GPU_DEVICE(int i, int j, int /*k*/) noexcept
            {
                z_slice_wrf_arr(i,j,0) = ( nc_ph_arr(i,j,klo) + nc_phb_arr(i,j,klo) ) / CONST_GRAV;
            });
        }

        // Get global slice of WRF heights
        Gpu::streamSynchronize();
        ParallelAllReduce::Sum(z_slice_wrf.dataPtr(),
                               z_slice_wrf.size(),
                               ParallelContext::CommunicatorAll());

        // Solve for the nodal heights of the surface
        FArrayBox z_slice_erf = reconstruct_nodal_height_slice(z_face_dom_slice, geom,
                                                               z_slice_wrf, klo, "WRF z-faces",
                                                               terrain_reconstruction);

        // Copy back to z_phys, filling the lateral ghost nodes
        fill_nodal_level_from_slice(*z_phys_nd, klo, z_slice_erf);

        // Sanity check.
        //
        // The nodal heights are a regularized least-squares fit to the WRF
        // z-face heights, not an exact de-averaging of them.  The four-node average
        // therefore no longer reproduces WRF to round-off, and the size of the
        // mismatch is a genuine diagnostic of how much grid-scale terrain the
        // WRF field carries.  We report it, and abort only if the surface is not finite.
        Print() << "Verifying reconstructed nodal surface heights" << std::endl;
        {
            ReduceOps<ReduceOpMax> reduce_op;
            ReduceData<Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

            Box sub_klo = z_face_dom_slice;
            sub_klo.setRange(2, klo);
            for ( MFIter mfi(mf_PHB); mfi.isValid(); ++mfi ) {
                const Box& vbx = mfi.validbox();
                if (klo < vbx.smallEnd(2) || klo > vbx.bigEnd(2)) { continue; }
                const Box sbx = makeSlab(vbx, 2, klo) & sub_klo;
                if (!sbx.ok()) { continue; }

                const Array4<const Real>& nc_phb_arr = mf_PHB.const_array(mfi);
                const Array4<const Real>& nc_ph_arr  = mf_PH.const_array(mfi);
                const Array4<const Real>& z_arr      = z_phys_nd->const_array(mfi);

                reduce_op.eval(sbx, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                {
                    Real z_face_wrf = ( nc_ph_arr(i,j,k) + nc_phb_arr(i,j,k) ) / CONST_GRAV;
                    Real z_face_erf = fourth * ( z_arr(i, j  , k) + z_arr(i+1, j  , k)
                                               + z_arr(i, j+1, k) + z_arr(i+1, j+1, k) );
                    return { std::fabs(z_face_erf-z_face_wrf) };
                });
            } // mfi

            Real max_avg_err = amrex::max(amrex::get<0>(reduce_data.value(reduce_op)), zero);
            ParallelAllReduce::Max(max_avg_err, ParallelContext::CommunicatorAll());

            Print() << "Max |avg4(nodal z) - WRF z-face| on the surface: "
                    << max_avg_err << " m" << std::endl;

            if (!std::isfinite(max_avg_err)) {
                Error("Non-finite nodal heights produced by the terrain reconstruction");
            }
        }
    } // terrain_reconstruction
}

/**
 * Give a level > 0 that read its own init file (erf.nc_init_file_<lev>) the SST and TSK
 * time slices it needs now, when level 0 reads a wrflow file (erf.nc_low_file).
 *
 * If the level has a wrflow file of its own (erf.nc_low_file_<lev>), the slices are read from
 * it, on the level's nest box; its times must be those of level 0's file, so that the surface
 * layer interpolates both levels in time between the same slices.  Otherwise every slice,
 * including the first, which the level read from its init file, is replaced by interpolation
 * from the parent, so that the level follows level 0's wrflow file from the start of the run.
 * Later slices are filled as level 0 reads them (see ERF::timeStep).
 *
 * A level made by refinement, with no init file of its own, is left to Interp2DArrays.
 *
 * @param[in] lev        level (> 0)
 * @param[in] restarting true when restarting from a checkpoint; slice 0 was read from it
 */
void
ERF::init_fine_low_slices (int lev, bool restarting)
{
    AMREX_ALWAYS_ASSERT(lev > 0 && !nc_low_file.empty());
    if (!has_own_init_file(lev)) { return; }

    const int ntimes = static_cast<int>(low_data_zlo.size());
    const double time_since_start_low = t_new[0] + (start_time - start_low_time);
    const int n_time_old = std::min(static_cast<int>(time_since_start_low / low_time_interval), ntimes-1);
    const int n_time_end = std::min(n_time_old+3, ntimes);

    if (has_own_low_file(lev))
    {
        check_own_low_file_times(lev);
        sst_lev[lev].resize(ntimes);
        tsk_lev[lev].resize(ntimes);

        // After a regrid the slices were remade from the parent from n_time_old on only, but
        // update_sst_tsk takes TSK over land at the later slices from slice 0
        const auto& dm = vars_new[lev][Vars::cons].DistributionMap();
        for (auto* field_lev : {&sst_lev, &tsk_lev}) {
            if (!(*field_lev)[lev][0]) { Interp2DTimeSlice(lev, 0, *field_lev, ba2d[lev], dm); }
        }

        // The surface layer takes this level's pointers when the level is added to it
        std::unique_ptr<SurfaceLayer> no_surface_layer;
        for (int itime = n_time_old; itime < n_time_end; ++itime) {
            read_own_low_slice(lev, itime, no_surface_layer);
        }
    }
    else if (!restarting)
    {
        // Every slice from the parent, including slice 0 (which the surface layer also uses
        // for TSK over land) in place of the one read from this level's init file.  On a
        // restart slice 0 comes from the checkpoint and Interp2DArrays fills the rest.
        const auto& dm = vars_new[lev][Vars::cons].DistributionMap();
        for (auto* field_lev : {&sst_lev, &tsk_lev}) {
            for (auto& slice : (*field_lev)[lev]) { slice.reset(); }
            Interp2DTimeSlice(lev, 0, *field_lev, ba2d[lev], dm);
            for (int itime = std::max(n_time_old,1); itime < n_time_end; ++itime) {
                Interp2DTimeSlice(lev, itime, *field_lev, ba2d[lev], dm);
            }
        }
    }
}

/**
 * Read time slice itime of this level's own wrflow file (erf.nc_low_file_<lev>) and make the
 * SST and TSK at that time from it, as update_sst_tsk does at level 0.
 *
 * @param[in] lev       level (> 0) with a wrflow file of its own
 * @param[in] itime     time slice
 * @param[in] SurfLayer surface layer to point at a newly made slice, or null
 */
void
ERF::read_own_low_slice (int lev, int itime, std::unique_ptr<SurfaceLayer>& SurfLayer)
{
    AMREX_ALWAYS_ASSERT(has_own_low_file(lev));
    AMREX_ALWAYS_ASSERT(itime < static_cast<int>(sst_lev[lev].size()));

    // The file covers this level's nest box (checked when the slice is read)
    const Box box2d = nest_box_from_own_init_file(lev);

    Vector<Vector<FArrayBox>> low_data(sst_lev[lev].size());
    read_from_wrflow(itime, nc_low_file_at_level[lev], box2d, low_data);

    const bool use_moist = (solverChoice.moisture_type != MoistureType::None);
    update_sst_tsk(lev, itime, geom[lev], ba2d[lev],
                   sst_lev[lev], tsk_lev[lev], SurfLayer, low_data,
                   vars_new[lev][Vars::cons], lmask_lev[lev][0], use_moist);
}

/**
 * Check that this level's wrflow file has the same times as level 0's: the surface layer
 * interpolates every level in time with level 0's start time and interval.
 *
 * @param[in] lev level (> 0) with a wrflow file of its own
 */
void
ERF::check_own_low_file_times (int lev)
{
    Vector<Vector<FArrayBox>> times_only;
    double start_lev, final_lev;
    const double interval_lev = read_times_from_wrflow(nc_low_file_at_level[lev], times_only,
                                                       start_lev, final_lev);
    if (times_only.size() != low_data_zlo.size() || start_lev != start_low_time ||
        final_lev != final_low_time || interval_lev != low_time_interval)
    {
        Abort("erf.nc_low_file_" + std::to_string(lev) + " (" + nc_low_file_at_level[lev] + ") has " +
              std::to_string(times_only.size()) + " times every " + std::to_string(interval_lev) +
              " s, but erf.nc_low_file (" + nc_low_file + ") has " + std::to_string(low_data_zlo.size()) +
              " times every " + std::to_string(low_time_interval) + " s; the wrflow files for all " +
              "levels must have the same times");
    }
}

/**
 * Read only the local PSFC region needed on this rank, with the same file-to-ERF mapping and
 * local-region read used by init_from_wrfinput.  If a recovered parent pressure already fills
 * part of a regridded fine level, this file overlays the cells in its footprint; cells outside
 * it retain the parent value.  Without that parent, every valid cell must be covered by the file.
 *
 * @param[in] lev level with an init file of its own
 * @return whether every covered valid PSFC value from the file was zero and replaced by p_0
 */
bool
ERF::read_psfc_from_own_init_file (int lev, bool allow_uncovered)
{
    AMREX_ALWAYS_ASSERT(!nc_init_file[lev].empty());
    AMREX_ALWAYS_ASSERT(mf_PSFC[lev]);

    Box subdomain_to_read;
    const Box erf_file_box = wrfinput_file_box(lev, 0, nullptr, &subdomain_to_read);
    Box psfc_file_box;
    if (!wrfinput_var_box(subdomain_to_read, nc_init_file[lev][0], "PSFC", psfc_file_box)) {
        Abort("read_psfc_from_own_init_file: " + nc_init_file[lev][0] +
              " has no PSFC variable");
    }

    const IntVect shift = erf_wrfinput::file_to_erf_shift(erf_file_box, subdomain_to_read);
    const Box psfc_erf_box = erf_wrfinput::file_box_to_erf(psfc_file_box, shift);

    IntVect ng = mf_PSFC[lev]->nGrowVect();
    ng[2] = 0;
    Vector<Box> local_erf_regions;
    Vector<Box> local_valid_regions;
    Vector<int> local_fab_indices;
    for (MFIter mfi(*mf_PSFC[lev], false); mfi.isValid(); ++mfi) {
        const Box valid = mfi.validbox();
        if (!allow_uncovered && !psfc_erf_box.contains(valid)) {
            std::ostringstream os;
            os << "read_psfc_from_own_init_file: required PSFC region " << valid
               << " at level " << lev << " is outside the file footprint " << psfc_erf_box
               << " in " << nc_init_file[lev][0];
            Abort(os.str());
        }
        const Box valid_from_file = valid & psfc_erf_box;
        Box needed = amrex::grow(valid, ng) & psfc_erf_box;
        if (needed.ok()) {
            local_erf_regions.push_back(needed);
            local_valid_regions.push_back(valid_from_file);
            local_fab_indices.push_back(mfi.index());
        }
    }

    int max_readers = 256;
    ParmParse pp("erf");
    pp.query("wrfinput_max_readers", max_readers);
    int max_regions = static_cast<int>(local_erf_regions.size());
    ParallelDescriptor::ReduceIntMax(max_regions);
    int local_has_valid_file_data = 0;
    int local_has_nonzero_file_data = 0;
    for (int iregion = 0; iregion < max_regions; ++iregion) {
        // All ranks make the same number of calls because read_region_from_wrfinput has
        // collective reader throttling. Ranks without a region in this slot pass an empty
        // box, and each rank reads only the region of one of its own grids.
        Box file_region = psfc_file_box;
        if (iregion < static_cast<int>(local_erf_regions.size())) {
            file_region = local_erf_regions[iregion];
            file_region.shift(-shift);
        } else {
            file_region.setBig(0, file_region.smallEnd(0)-1);
        }
        FArrayBox psfc_from_file;
        read_region_from_wrfinput(nc_init_file[lev][0], "PSFC", psfc_file_box,
                                  file_region, psfc_from_file, max_readers);
        if (psfc_from_file.box().ok()) {
            Box valid_file_region;
            if (iregion < static_cast<int>(local_valid_regions.size())) {
                valid_file_region = local_valid_regions[iregion];
                valid_file_region.shift(-shift);
            }
            if (valid_file_region.ok()) {
                local_has_valid_file_data = 1;
                const auto file_arr = psfc_from_file.const_array();
                for (BoxIterator bit(valid_file_region); bit.ok(); ++bit) {
                    if (file_arr(bit(), 0) != zero) {
                        // Negative, NaN and infinite values also prevent the exact all-zero
                        // fallback; the normal pressure validation must reject them.
                        local_has_nonzero_file_data = 1;
                    }
                }
            }
            psfc_from_file.shift(shift);
            FArrayBox& psfc_fab = (*mf_PSFC[lev])[local_fab_indices[iregion]];
            const Box copy_box = psfc_fab.box() & psfc_from_file.box();
            if (copy_box.ok()) {
                psfc_fab.template copy<RunOn::Device>(
                    psfc_from_file, copy_box, 0, copy_box, 0, 1);
                // read_region_from_wrfinput allocates this source in the pinned host arena
                // on GPU builds. Keep it alive until the asynchronous host-to-device copy
                // has consumed it, before this FArrayBox is destroyed or the arena reuses it.
                Gpu::streamSynchronize();
            }
        }
    }

    // Apply one fallback decision across all covered valid PSFC samples for this model
    // level, excluding uncovered parent-seeded cells and avoiding a per-grid fallback.
    // This deliberately requires every covered sample to be exactly zero; unlike the
    // cold-start max==0 check, negative or non-finite samples cannot be masked by it.
    ParallelDescriptor::ReduceIntMax(local_has_valid_file_data);
    ParallelDescriptor::ReduceIntMax(local_has_nonzero_file_data);
    const bool all_zero_psfc = local_has_valid_file_data != 0 &&
                               local_has_nonzero_file_data == 0;
    if (all_zero_psfc) {
        replace_covered_psfc_with_p0(*mf_PSFC[lev], psfc_erf_box, p_0);
        Print() << "PSFC in " << nc_init_file[lev][0]
                << " is all zero on the covered level-" << lev
                << " domain; replacing its covered cells with p_0\n";
    }
    return all_zero_psfc;
}

void
ERF::init_wrf_nest_hierarchy ()
{
    active_wrf_boxes_at_level.resize(max_level + 1);
    read_wrfinput_hierarchy(nc_init_file, refRatio(), geom[0].Domain().length(2), wrf_nest_hierarchy);

    if (solverChoice.lsm_type == LandSurfaceType::NOAHMP) {
        std::string err;
        if (!erf_wrf_nest::validate_noahmp_sibling_start_times(wrf_nest_hierarchy, err)) {
            amrex::Abort(err);
        }
    }
}

/** Return a WRF file's box in the global ERF index space.  WRF's I/J_PARENT_START
 * are relative to the complete parent file, not to the smaller ERF patch on it.
 * file_local_box, if given, is set to the box as the file itself gives it. */
Box
ERF::wrfinput_file_box (int lev, int file_index, int* ratio_out, Box* file_local_box) const
{
    AMREX_ALWAYS_ASSERT(lev >= 0 && file_index >= 0 &&
                        file_index < static_cast<int>(nc_init_file[lev].size()));
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(wrf_nest_hierarchy.has_level(lev) &&
                                     file_index < static_cast<int>(wrf_nest_hierarchy.levels[lev].size()),
                                     "wrfinput_file_box: WRF nest hierarchy has not been initialized for this level");

    const auto& node = wrf_nest_hierarchy.levels[lev][file_index];
    if (ratio_out != nullptr) { *ratio_out = node.meta.parent_grid_ratio; }
    if (file_local_box != nullptr) { *file_local_box = node.local_box_source_z(); }
    if (lev == 0) {
        return geom[0].Domain();
    }
    return node.global_box_source_z();
}

/** The surface slice of this level's only WRF input file, also available on restart. */
Box
ERF::nest_box_from_own_init_file (int lev)
{
    AMREX_ALWAYS_ASSERT(lev > 0 && nc_init_file[lev].size() == 1);
    Box box2d = wrfinput_file_box(lev, 0);
    box2d.setRange(2, 0);
    return box2d;
}
#endif // ERF_USE_NETCDF
