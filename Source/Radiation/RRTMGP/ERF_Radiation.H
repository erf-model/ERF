#ifndef ERF_RADIATION_H
#define ERF_RADIATION_H

/*
 * RTE-RRTMGP radiation model interface to ERF
 * The original code is developed by RobertPincus, and the code is open source available at:
 *                        https://github.com/earth-system-radiation/rte-rrtmgp
 * Please reference to the following paper,
 *                        https://agupubs.onlinelibrary.wiley.com/doi/amrex::Real(10.1029)/2019MS001621
 * NOTE: ERF runs either the C++ version of RTE-RRTMGP, which is the implementation of the original
 * Fortran code using C++ KOKKOS for CUDA, HiP and SYCL application by E3SM ECP team, located at:
 *                       https://github.com/E3SM-Project/rte-rrtmgp
 * or ERF's AMReX port of it, as erf.rrtmgp_backend chooses (see ERF_RRTMGP_Backend.H). This
 * class does not use Kokkos, so that the AMReX port can be built without it.
 * The RTE-RRTMGP uses BSD-3-Clause Open Source License, if you want to make changes,
 * and modifications to the code, please refer to BSD-3-Clause Open Source License.
 */

#include <ctime>
#include <string>
#include <vector>
#include <memory>

#include <AMReX_ParmParse.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Geometry.H>
#include <AMReX_TableData.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_PlotFileUtil.H>

#include <ERF_RadiationInterface.H>
#include <ERF_RRTMGP_Backend.H>
#include <ERF_OrbCosZenith.H>
#include <ERF_IndexDefines.H>
#include <ERF_DataStruct.H>
#include <ERF_EOS.H>
#include <ERF_MorrisonEffectiveRadius.H>
#include <ERF_WSMEffectiveRadius.H>

#include <ERF_LandSurface.H>

class Radiation : public IRadiation {
public:

    // Whose effective radii RRTMGP sees: Morrison's (MorrisonRadius, from its droplet and
    // ice numbers), WSM6's or WDM6's (WSMRadius, as WRF hands them to RRTMG), or fixed ones.
    // Public because a copy is captured in a device lambda, which nvcc forbids for a
    // private type.
    enum struct EffectiveRadii { Fixed, Morrison, WSM6, WDM6 };

    // Constructor
    Radiation (const int& lev,
               SolverChoice& sc);

    // Destructor
    ~Radiation ()
    {
        // Release the lookup tables (and RRTMGP's memory pool)
        if (rrtmgp::is_initialized()) {
            rrtmgp::finalize();
        }
        // Note that Kokkos, if the Kokkos backend initialized it, is finalized in main.cpp
    }

    virtual
    void
    Init (const amrex::Geometry& geom,
          const amrex::BoxArray& ba,
          amrex::MultiFab* cons_in) override
    {
        // Detect nested patches: a fine level on which some box does not span the domain
        // vertically, so no sweep is possible and the heating is interpolated from the parent.
        // rad_boxes_span_column is the same test ERF::rad_level_needs_interpolation applies.
        // A level 0 that fails it is rejected when its grids are built
        // (ERF::check_rad_level_grids), since it has no parent to interpolate from.
        bool is_nested_patch = !rad_boxes_span_column(ba, geom.Domain());

        // Update the nested patch flag - must be set/cleared on every Init call
        // so that levels that stop being nested after regrid will resume radiation computation
        m_is_nested_patch = is_nested_patch;

        // Nothing handed over for earlier grids may be read on these
        m_subgrid_cldfrac = nullptr;

        // Skip radiation on nested patches - heating rates will be interpolated from coarser level.
        // Clear the column layout first, so nothing left from an earlier grid indexes this one.
        if (is_nested_patch) {
            m_nlay = 0;
            m_ncol = 0;
            m_ncol_chunk = 0;
            m_col_offsets.clear();
            return;
        }

        // Reset vector of offsets for columnar data
        m_nlay = geom.Domain().length(2);

        // Check the O3 profile here, where nlay is first known for this level,
        // rather than at the first radiation update
        if (m_o3vmr.size() != 1 && int(m_o3vmr.size()) != m_nlay) {
            amrex::Abort("erf.o3vmr has " + std::to_string(m_o3vmr.size()) +
                         " values, but level " + std::to_string(m_lev) + " has " +
                         std::to_string(m_nlay) + " vertical cells: give one value, or one" +
                         " value per vertical cell of every level that runs radiation.");
        }

        m_ncol = 0;
        m_col_offsets.clear();
        m_col_offsets.resize(int(ba.size()));
        for (amrex::MFIter mfi(*cons_in); mfi.isValid(); ++mfi) {
            const amrex::Box& vbx = mfi.validbox();
            // Every box spans the column: a level where one does not returned above
            AMREX_ASSERT(vbx.smallEnd(2) == geom.Domain().smallEnd(2) &&
                         vbx.bigEnd(2)   == geom.Domain().bigEnd(2));
            int nx = vbx.length(0);
            int ny = vbx.length(1);
            m_col_offsets[mfi.index()] = m_ncol;
            m_ncol += nx * ny;
        }

        // Recompute the effective chunk size from the user's request rather than
        // clamping the stored value in place. Init() is called again for every
        // MakeNewLevelFromScratch / MakeNewLevelFromCoarse / RemakeLevel on the same
        // Radiation object, so an in-place clamp could only ever shrink: a rank that
        // owned no boxes at some Init (m_ncol == 0) would pin the chunk size at zero
        // and then spin forever in the run_impl chunk loop once a regrid handed it
        // real boxes. Deriving from the immutable request instead lets the chunk size
        // grow back. It is zero only when m_ncol is zero, and a rank with no columns
        // does no radiation work.
        m_ncol_chunk = amrex::min(m_ncol, m_ncol_chunk_requested);

        // NOTE: the buffers are deliberately NOT allocated here.  set_grids() allocates them
        //       at the top of every Run() that actually updates radiation, and finalize_impl()
        //       frees them again at the end of it, which is what keeps only one level's worth
        //       of RRTMGP working memory resident at a time (see RRTMGP_Memory_Reduction.md).
        //       Allocating here as well would hold every level's buffers from the moment that
        //       level is created until its first Run, so the whole hierarchy would be live
        //       simultaneously at startup -- the peak the chunking exists to avoid.
    };

    virtual
    void
    Run (int& level,
         int& step,
         double& time,
         const double& dt,
         const amrex::BoxArray& ba,
         amrex::Geometry& geom,
         amrex::MultiFab* cons_in,
         amrex::iMultiFab* lmask,
         amrex::MultiFab*  t_surf,
         const amrex::Vector<const amrex::MultiFab*>& lsm_input_ptrs,
         const amrex::Vector<amrex::MultiFab*>& lsm_output_ptrs,
         amrex::MultiFab* qheating_rates,
         amrex::MultiFab* rad_fluxes,
         amrex::MultiFab* z_phys,
         amrex::MultiFab* z_sfc,
         amrex::MultiFab* lat_ptr,
         amrex::MultiFab* lon_ptr,
         const bool force_update,
         amrex::Real& declin,
         amrex::Real& calday) override
    {
        // Skip radiation computation on nested patches - heating rates will be
        // filled via interpolation from coarser level in ERF::FillPatch
        if (m_is_nested_patch) {
            return;
        }

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_nlay == geom.Domain().length(2),
            "Radiation: m_nlay (" + std::to_string(m_nlay) +
            ") doesn't match domain vertical extent (" +
            std::to_string(geom.Domain().length(2)) + ")");

        set_grids(level, step, time, dt, ba, geom,
                  cons_in, lmask, t_surf,
                  lsm_input_ptrs, qheating_rates,
                  rad_fluxes, z_phys, z_sfc, lat_ptr, lon_ptr,
                  force_update);
        rad_run_impl(lsm_output_ptrs);
        declin = m_declin;
        calday = m_calday;
    }

    bool radiation_updated () const override { return m_update_rad && !m_is_nested_patch; }

    // SHOC's cloud fraction for the next Run (see erf.rad_cloud_fraction)
    void set_subgrid_cloud_fraction (const amrex::MultiFab* cldfrac) override { m_subgrid_cldfrac = cldfrac; }

    // Set the grid info for the column buffers
    void
    set_grids (int& level,
               int& step,
               double& time,
               const double& dt,
               const amrex::BoxArray& ba,
               amrex::Geometry& geom,
               amrex::MultiFab* cons_in,
               amrex::iMultiFab* lmask,
               amrex::MultiFab*  t_surf,
               const amrex::Vector<const amrex::MultiFab*>& lsm_input_ptrs,
               amrex::MultiFab* qheating_rates,
               amrex::MultiFab* rad_fluxes,
               amrex::MultiFab* z_phys,
               amrex::MultiFab* z_sfc,
               amrex::MultiFab* lat,
               amrex::MultiFab* lon,
               const bool force_update);

    // Initialize the temporary variables
    void
    alloc_buffers ();

    // Clear the temporary variables
    void
    dealloc_buffers ();

    // Fill the column buffers from AMReX MultiFabs
    void
    mf_to_buffers (amrex::iMultiFab* lmask,
                         amrex::MultiFab*  t_surf,
                         const amrex::Vector<const amrex::MultiFab*>& lsm_input_ptrs);

    // Fill AMReX MultiFabs from the column buffers
    void
    buffers_to_mf (const amrex::Vector<amrex::MultiFab*>& lsm_output_ptrs);

    // Write the rrtmgp fluxes
    void
    write_rrtmgp_fluxes ();

    // Initialize the implementation
    void
    initialize_impl ();

    // Run the implementation
    void
    run_impl ();

    // Finalize the implementation
    void
    finalize_impl (const amrex::Vector<amrex::MultiFab*>& lsm_output_ptrs);

    // Wrapper for implementation steps
    void
    rad_run_impl (const amrex::Vector<amrex::MultiFab*>& lsm_output_ptrs)
    {
        if (m_update_rad) {
            amrex::Print() << "Radiation advancing level " << m_lev << " at (YY-MM-DD SS) " << m_orbital_year << '-'
                << m_orbital_mon << '-' << m_orbital_day << ' ' << m_orbital_sec << " ...";
            this->initialize_impl();
            this->run_impl();
            this->finalize_impl(lsm_output_ptrs);
            amrex::Print() << "DONE\n";
            rrtmgp::report_stats();
        }
    }

    // Get names input varnames for lsm
    virtual
    amrex::Vector<std::string>
    get_lsm_input_varnames () override
    {
        return m_lsm_input_names;
    }

    // Get names output varnames for lsm
    virtual
    amrex::Vector<std::string>
    get_lsm_output_varnames () override
    {
        return m_lsm_output_names;
    }

    // Populate datalog structures
    void
    populateDatalogMF ();

    // Write datalog
    virtual
    void
    WriteDataLog (const double &time) override;

private:

    // Process interface vars from ERF/AMReX
    //===================================================================================

    // True if this level is a nested patch that doesn't reach model top
    bool m_is_nested_patch = false;

    // Grid level
    int m_lev = -1;

    // Step number
    int m_step;

    // Current time
    double m_time;

    // Timestep at given level
    double m_dt;

    // Geometry at given level
    amrex::Geometry m_geom;

    // BoxArray at given level
    amrex::BoxArray m_ba;

    // Are we updating radiation?
    bool m_update_rad = false;

    // Are we writing out the fluxes?
    bool m_rad_write_fluxes = false;

    // Do we have moisture and cold comps?
    bool m_moist = false;
    bool m_ice   = false;
    int  m_qi_comp = -1;

    EffectiveRadii m_eff_radii = EffectiveRadii::Fixed;
    int  m_nc_comp = -1;
    int  m_ni_comp = -1;
    amrex::Real m_morrison_ndcnst = MorrisonRadius::default_ndcnst;

    // Cloud fraction RRTMGP sees (erf.rad_cloud_fraction): binary (1 where there is
    // condensate) or shoc (SHOC's liquid fraction, 1 where there is ice), the default
    // when SHOC is the level's PBL scheme
    enum struct CloudFraction { Binary, Shoc };
    CloudFraction m_cloud_fraction = CloudFraction::Binary;

    // SHOC's cloud fraction from its last call on this level's current grids, or nullptr
    // (set_subgrid_cloud_fraction); without it a shoc run uses the binary fraction
    const amrex::MultiFab* m_subgrid_cldfrac = nullptr;
    bool m_warned_no_subgrid_cldfrac = false;

    // Do we have a land surface model?
    bool m_lsm   = false;

    // List of input parameter names
    amrex::Vector<std::string> m_lsm_input_names = {"t_sfc"          , "sfc_emis"       ,
                                                    "sfc_alb_dir_vis", "sfc_alb_dir_nir",
                                                    "sfc_alb_dif_vis", "sfc_alb_dif_nir"};

    // List of output parameter names
    amrex::Vector<std::string> m_lsm_output_names = {"cos_zenith_angle"  , "sw_flux_dn"        ,
                                                     "sw_flux_dn_dir_vis", "sw_flux_dn_dir_nir",
                                                     "sw_flux_dn_dif_vis", "sw_flux_dn_dif_nir",
                                                     "lw_flux_dn"};

    // T surf if no LSM is available
    amrex::Real m_rad_t_sfc = -1;
    amrex::Real m_rdOcp = RdoCp;

    // Pointer to the CC conserved vars
    amrex::MultiFab* m_cons_in = nullptr;

    // Pointer to the radiation source terms
    amrex::MultiFab* m_qheating_rates = nullptr;

    // Pointer to the radiation fluxes
    amrex::MultiFab* m_rad_fluxes = nullptr;

    // Pointer to the terrain heights
    amrex::MultiFab* m_z_phys = nullptr;

    // Pointer to the heights of the ground at the nodes, given with m_z_phys
    amrex::MultiFab* m_z_sfc = nullptr;

    // Pointer to latitude and longitude
    amrex::MultiFab* m_lat = nullptr;
    amrex::MultiFab* m_lon = nullptr;

    // Constant lat/lon if the above MFs are not valid
    amrex::Real m_lat_cons;
    amrex::Real m_lon_cons;

    // Holds output from the column buffers used in the datalog: cell-centered profiles, and the
    // fluxes on the surface and top-of-atmosphere faces (one cell thick in z)
    amrex::MultiFab datalog_mf;
    amrex::MultiFab datalog_bdy_mf;

    // Datalog layout. Fluxes come in sets of sw up, sw dn, sw dn dir, lw up and lw dn: the
    // all-sky and clear-sky sets are always written, the clean-sky and clean-clear-sky sets
    // only when enabled. Every count below derives from these, so nDatalogFluxComp() can
    // never exceed max_datalog_flux, which sizes the per-cell flux arrays in populateDatalogMF.
    static constexpr int n_flux_per_set       = 5;
    static constexpr int n_flux_sets_base     = 2;
    static constexpr int n_flux_sets_optional = 2;
    static constexpr int max_datalog_flux     = n_flux_per_set * (n_flux_sets_base + n_flux_sets_optional);

    // Cell-centered components that are not fluxes: height, heating rates (4) and mu0
    static constexpr int n_datalog_nonflux = 6;

    // Number of flux fields in the datalog for the enabled diagnostics
    int nDatalogFluxComp () const
    {
        const int n_opt = (m_extra_clnsky_diag ? 1 : 0) + (m_extra_clnclrsky_diag ? 1 : 0);
        return n_flux_per_set * (n_flux_sets_base + n_opt);
    }

    // Cell-centered datalog components: the non-flux fields and the fluxes
    int nDatalogComp () const { return n_datalog_nonflux + nDatalogFluxComp(); }

    // Layout of datalog_bdy_mf: fluxes on the surface face, fluxes on the top face, then the
    // top-face height. Usable in device code.
    AMREX_GPU_HOST_DEVICE static constexpr int bdySfcComp  (int n)            { return n; }
    AMREX_GPU_HOST_DEVICE static constexpr int bdyToaComp  (int n, int nflux) { return nflux + n; }
    AMREX_GPU_HOST_DEVICE static constexpr int bdyZtopComp (int nflux)        { return 2*nflux; }

    int nDatalogBdyComp () const { return bdyZtopComp(nDatalogFluxComp()) + 1; }

    // Path, data file, and coefficient file for K-distribution
    std::string rrtmgp_file_path       = ".";
    std::string rrtmgp_coeffs_sw       = "rrtmgp-data-sw-g224-2018-12-04.nc";
    std::string rrtmgp_coeffs_lw       = "rrtmgp-data-lw-g256-2018-12-04.nc";
    std::string rrtmgp_cloud_optics_sw = "rrtmgp-cloud-optics-coeffs-sw.nc";
    std::string rrtmgp_cloud_optics_lw = "rrtmgp-cloud-optics-coeffs-lw.nc";
    std::string rrtmgp_coeffs_file_sw;
    std::string rrtmgp_coeffs_file_lw;
    std::string rrtmgp_cloud_optics_file_sw;
    std::string rrtmgp_cloud_optics_file_lw;

    // Active gases
    int m_ngas = 8;
    const std::vector<std::string> m_gas_names = {"H2O", "CO2", "O3", "N2O",
                                                  "CO" , "CH4", "O2", "N2" };
    const std::vector<amrex::Real> m_mol_weight_gas = {amrex::Real(18.01528), amrex::Real(44.00950), amrex::Real(47.9982), amrex::Real(44.0128),
                                                       amrex::Real(28.01010), amrex::Real(16.04246), amrex::Real(31.9980), amrex::Real(28.0134)}; // g/mol

    // Prescribed greenhouse gas surface concentrations in moles / moles air
    amrex::Real m_co2vmr = amrex::Real(388.717e-6);
    // One value applies to the whole column; otherwise one value per layer (nlay)
    amrex::Vector<amrex::Real> m_o3vmr{amrex::Real(3.0e-8)};
    amrex::Real m_n2ovmr = amrex::Real(323.141e-9);
    amrex::Real m_covmr  = amrex::Real(1.0e-7);
    amrex::Real m_ch4vmr = amrex::Real(1807.851e-9);
    amrex::Real m_o2vmr  = amrex::Real(0.209448);
    amrex::Real m_n2vmr  = amrex::Real(0.7906);
    //amrex::Real m_f11vmr = amrex::Real(768.7644e-12);
    //amrex::Real m_f12vmr = amrex::Real(531.2820e-12);

    int m_o3_size;
    std::vector<std::string> gas_names_offset;

    // Process interface vars modeled after EAMXX
    //===================================================================================

    // Keep track of number of columns and levels
    int m_ncol;
    int m_nlay;

    // Offsets for MultiFab <-> column buffer transfer
    amrex::Vector<int> m_col_offsets;

    // Whether we use aerosol forcing in radiation.
    // Aerosol plumbing is currently not implemented; this hook is retained so a
    // future aerosol scheme can wire in without reintroducing the parameter.
    // Setting it true today triggers an abort in the Radiation constructor.
    bool m_do_aerosol_rad = false;

    // Whether we do extra aerosol forcing calls
    bool m_extra_clnsky_diag    = false;
    bool m_extra_clnclrsky_diag = false;

    // The orbital year, used for zenith angle calculations:
    // If >= 0, use constant orbital year for duration of simulation
    // If <  0, use year from timestamp for orbital parameters
    int m_orbital_year = -9999;
    int m_orbital_mon  = -9999;
    int m_orbital_day  = -9999;
    int m_orbital_sec  = -9999;

    // Orbital parameters, used for zenith angle calculations.  Each is honored
    // independently of the others:
    // If >= 0, bypass computation based on orbital year and use the given value
    // If <  0, compute based on orbital year, specified above
    bool m_fixed_orbital_year   = false;
    amrex::Real m_orbital_eccen = -amrex::Real(9999.);  // Eccentricity
    amrex::Real m_orbital_obliq = -amrex::Real(9999.);  // Obliquity
    amrex::Real m_orbital_mvelp = -amrex::Real(9999.);  // Vernal Equinox Mean Longitude of Perihelion

    // Value for prescribing an invariant solar constant (i.e. total solar irradiance
    // at TOA).  Used for idealized experiments such as RCE. This is only used when a
    // positive value is supplied.
    amrex::Real m_fixed_total_solar_irradiance = -amrex::Real(9999.);

    // Fixed solar zenith angle to use for shortwave calculations
    // This is only used if a positive value is supplied
    amrex::Real m_fixed_solar_zenith_angle;

    amrex::Real m_declin = 0.0;
    amrex::Real m_calday = 0.0;

    // Dimensions to be read from lookup data
    int m_nswbands;
    int m_nlwbands;
    int m_nswgpts;
    int m_nlwgpts;

    // Rad frequency in number of steps
    int m_rad_freq_in_steps;

    // Number of columns to process per RRTMGP chunk (controls peak memory).
    // m_ncol_chunk_requested is the user's erf.rad_ncol_chunk; it is set once in the
    // constructor and never modified thereafter, so it is a valid upper bound on the
    // chunk size for every level and every regrid. m_ncol_chunk is the effective chunk
    // size for the current grids and is recomputed from the request in each Init();
    // it is zero exactly when this rank owns no columns.
    int m_ncol_chunk_requested = 1024;
    int m_ncol_chunk           = 1024;

    // Number of vars for s_mem allocation
    int m_rad_nvar = 12;

    // Whether or not to do subcolumn sampling of cloud state for MCICA
    bool m_do_subcol_sampling = true;

    // The column buffers below are N-dimensional row-major views of memory that
    // AMReX owns, in m_buffer_mem; the backends take views of their chunks
    template <int N>
    using Buffer = rrtmgp::amrex_port::Array<amrex::Real, N>;

    amrex::Vector<amrex::Gpu::DeviceVector<amrex::Real>> m_buffer_mem;

    // A buffer of extents n, set to zero, in new memory in m_buffer_mem
    template <int N, typename... Ints>
    Buffer<N>
    make_buffer (Ints... n)
    {
        const long size = (static_cast<long>(n) * ...);
        m_buffer_mem.emplace_back(size, amrex::Real(0));
        return Buffer<N>(m_buffer_mem.back().data(), n...);
    }

    // 1d size (1 or nlay)
    Buffer<1> o3_lay;

    // 1d size (ncol)
    Buffer<1> mu0;
    Buffer<1> sfc_alb_dir_vis;
    Buffer<1> sfc_alb_dir_nir;
    Buffer<1> sfc_alb_dif_vis;
    Buffer<1> sfc_alb_dif_nir;
    Buffer<1> sfc_flux_dir_vis;
    Buffer<1> sfc_flux_dir_nir;
    Buffer<1> sfc_flux_dif_vis;
    Buffer<1> sfc_flux_dif_nir;
    Buffer<1> lat;
    Buffer<1> lon;
    Buffer<1> sfc_emis;
    Buffer<1> t_sfc;
    Buffer<1> lw_src;

    // 2d size (ncol, nlay)
    Buffer<2> r_lay;
    Buffer<2> p_lay;
    Buffer<2> t_lay;
    Buffer<2> z_del;
    Buffer<2> qv_lay;
    Buffer<2> qc_lay;
    Buffer<2> qi_lay;
    Buffer<2> cldfrac_tot;
    Buffer<2> eff_radius_qc;
    Buffer<2> eff_radius_qi;
    Buffer<2> lwp;
    Buffer<2> iwp;
    Buffer<2> sw_heating;
    Buffer<2> lw_heating;
    Buffer<2> sw_clrsky_heating;
    Buffer<2> lw_clrsky_heating;

    // 2d size (ncol, nlay+1)
    Buffer<2> d_tint;
    Buffer<2> p_lev;
    Buffer<2> t_lev;
    Buffer<2> sw_flux_up;
    Buffer<2> sw_flux_dn;
    Buffer<2> sw_flux_dn_dir;
    Buffer<2> lw_flux_up;
    Buffer<2> lw_flux_dn;
    Buffer<2> sw_clnclrsky_flux_up;
    Buffer<2> sw_clnclrsky_flux_dn;
    Buffer<2> sw_clnclrsky_flux_dn_dir;
    Buffer<2> sw_clrsky_flux_up;
    Buffer<2> sw_clrsky_flux_dn;
    Buffer<2> sw_clrsky_flux_dn_dir;
    Buffer<2> sw_clnsky_flux_up;
    Buffer<2> sw_clnsky_flux_dn;
    Buffer<2> sw_clnsky_flux_dn_dir;
    Buffer<2> lw_clnclrsky_flux_up;
    Buffer<2> lw_clnclrsky_flux_dn;
    Buffer<2> lw_clrsky_flux_up;
    Buffer<2> lw_clrsky_flux_dn;
    Buffer<2> lw_clnsky_flux_up;
    Buffer<2> lw_clnsky_flux_dn;

    // 3d size (ncol, nlay+1, nswbands)
    Buffer<3> sw_bnd_flux_up;
    Buffer<3> sw_bnd_flux_dn;
    Buffer<3> sw_bnd_flux_dir;
    Buffer<3> sw_bnd_flux_dif;

    // 3d size (ncol, nlay+1, nlwbands)
    Buffer<3> lw_bnd_flux_up;
    Buffer<3> lw_bnd_flux_dn;

    // 2d size (ncol, nswbands)
    Buffer<2> sfc_alb_dir;
    Buffer<2> sfc_alb_dif;

    // 3d size (ncol, nlay, ngas): the volume mixing ratios of m_gas_names
    Buffer<3> vmr_lay;

    // Aerosol optical properties. Dormant scaffolding kept so a future aerosol
    // coupling (e.g. SPA, prescribed aerosol climatology) can populate these
    // without re-adding members. Only allocated when m_do_aerosol_rad is true,
    // which currently aborts in the constructor; when aerosol coupling is
    // wired in, remove the abort and pass these into rrtmgp_main.
    //
    // 3d size (ncol, nlay, n[sw,lw]bands)
    Buffer<3> aero_tau_sw;
    Buffer<3> aero_ssa_sw;
    Buffer<3> aero_g_sw;
    Buffer<3> aero_tau_lw;
};
#endif
