#ifndef ERF_TURB_PERT_STRUCT_H_
#define ERF_TURB_PERT_STRUCT_H_

#include <ERF_DataStruct.H>
#include "ERF_Constants.H"
#include <AMReX_MultiFabUtil.H>
#include <ERF_TileNoZ.H>
#include <ERF_HashRNG.H>
#include <algorithm>
#include <vector>
#include <cstdint>
#include <limits>
/**
 * Container holding quantities related to turbulent perturbation parameters
 */

/*  The general rule of thumb is to create a perturbation box size of 1/8th of the boundary layer height.
    The boundary layer height can't be the height of the domain. The length and width of the box should
    be twice the height of the box. If meandering flow is present, the width of the box should be take
    the angle of the inflow into consideration.
*/

AMREX_ENUM(PerturbationType,
    Source, Direct, CPM, CPM_W, None
);

// CPM refreshes can either share one clock through the full perturbation
// depth, or synchronize horizontally within each perturbation-cell layer.
AMREX_ENUM(PerturbationRefreshVerticalMode, K, Level);

// One lateral edge of a rectangular nest. Faces are xlo, ylo, xhi, yhi.
struct AutomaticPerturbationFace {
    amrex::Box region;
    int face = 0;
    amrex::Real u = zero;
    amrex::Real v = zero;
    amrex::Real Ug = zero; // CPM wind scale sampled above the PBL
    amrex::Real height = zero; // perturbation ceiling, meters above local terrain

    bool inflow () const {
        const amrex::Real normal = (face % 2 == 0) ? u : v;
        return height > zero && ((face < 2) ? normal > zero : normal < zero);
    }
};

/**
 * @brief Runtime state and operations for turbulent perturbation forcing.
 */
struct TurbulentPerturbation {

  public:

    /**
     * @brief Destroy turbulent perturbation state.
     */
    ~TurbulentPerturbation () {}

    /**
     * @brief Store the integer perturbation-type selector for one AMR level.
     * @param lev AMR level index.
     * @param pert_type Perturbation type selected for this level.
     * @param max_level Maximum AMR level configured for the run.
     */
    void init_tpi_type (const int lev,
                        const PerturbationType& pert_type,
                        const int max_level);

    /**
     * @brief Initialize turbulent perturbation regions and per-box storage.
     * @param lev AMR level index.
     * @param subdomains_lev Rectangular level subdomains used to define perturbation regions.
     * @param dx Cell spacing for this level.
     * @param ba State BoxArray used for perturbation-cell storage.
     * @param dm DistributionMapping for perturbation-cell storage.
     * @param ngrow_state Number of ghost cells for perturbation-cell storage.
     * @param pp_prefix ParmParse prefix for the ERF input namespace.
     * @param refRatio Refinement ratios between AMR levels.
     * @param max_level Maximum AMR level configured for the run.
     * @param automatic Select runtime inflow/height masks driven by the parent.
     */
    void init_tpi (const int lev,
                   const amrex::Vector<amrex::BoxArray>& subdomains_lev,
                   const amrex::GpuArray<amrex::Real,3> dx,
                   const amrex::BoxArray& ba,
                   const amrex::DistributionMapping& dm,
                   const int ngrow_state,
                   std::string pp_prefix,
                   const amrex::Vector<amrex::IntVect> refRatio,
                   const int max_level,
                   const bool automatic = false);


    // Geometry of a candidate edge strip, clipped to the nest interior.
    amrex::Box automatic_face_box (const amrex::Box& subdomain, int face) const
    {
        amrex::Box region = subdomain;
        region.grow(0, -tpi_offset);
        region.grow(1, -tpi_offset);
        const int dir = face % 2;
        const int width = tpi_layers * tpi_boxDim[dir];
        if (face < 2) {
            region.setBig(dir, std::min(region.bigEnd(dir), region.smallEnd(dir)+width-1));
        } else {
            region.setSmall(dir, std::max(region.smallEnd(dir), region.bigEnd(dir)-width+1));
        }
        return region;
    }

    bool automatic_update_due (int lev, double time) const
    {
        return !auto_ready[lev] || time >= auto_next_update[lev];
    }

    bool uniform_refresh_enabled (int lev) const
    {
        return uniform_mode && (pt_type[lev] == 2 || pt_type[lev] == 3);
    }

    bool uniform_k_refresh_enabled (int lev) const
    {
        return uniform_refresh_enabled(lev) &&
               refresh_vertical_mode == PerturbationRefreshVerticalMode::K;
    }

    PerturbationRefreshVerticalMode uniform_refresh_vertical_mode () const
    {
        return refresh_vertical_mode;
    }

    int uniform_klo_index (int lev) const { return uniform_klo[lev]; }
    int uniform_khi_index (int lev) const { return uniform_khi[lev]; }
    int uniform_k_count (int lev) const { return uniform_khi[lev] - uniform_klo[lev] + 1; }
    int uniform_k_layer_bottom (int lev, int k) const
    {
        const int layer = (k - uniform_klo[lev]) / tpi_boxDim[2];
        return uniform_klo[lev] + layer * tpi_boxDim[2];
    }
    int uniform_k_layer_top (int lev, int k) const
    {
        return std::min(uniform_k_layer_bottom(lev, k) + tpi_boxDim[2] - 1,
                        uniform_khi[lev]);
    }
    bool uniform_k_layer_sample (int lev, int k) const
    {
        return k == uniform_k_layer_top(lev, k);
    }
    // For the layer whose top index is k, return the planes it perturbs after
    // clipping to any active height bounds. The layer's timing speed, clock and
    // refresh count stay keyed on k even when the bounds clip its top plane.
    bool uniform_k_active_layer (int lev, int k, int& layer_lo, int& layer_hi) const
    {
        if (!uniform_k_layer_sample(lev, k)) { return false; }
        layer_lo = std::max(uniform_k_layer_bottom(lev, k),
                            height_bounds_active(lev) ? active_klo[lev] : uniform_klo[lev]);
        layer_hi = std::min(k, height_bounds_active(lev) ? active_khi[lev] : uniform_khi[lev]);
        return layer_lo <= layer_hi;
    }
    int active_klo_index (int lev) const { return active_klo[lev]; }
    int active_khi_index (int lev) const { return active_khi[lev]; }
    bool height_bounds_pending (int lev) const { return z_bounds_pending[lev] != 0; }
    bool height_bounds_active (int lev) const { return z_bounds_active[lev] != 0; }

    void resolve_height_bounds (int lev, const amrex::Vector<amrex::Real>& heights)
    {
        if (!height_bounds_pending(lev)) { return; }
        AMREX_ALWAYS_ASSERT(static_cast<int>(heights.size()) == uniform_k_count(lev));
        auto nearest = [&] (amrex::Real target) {
            int best = active_klo[lev];
            amrex::Real distance = std::abs(heights[best-uniform_klo[lev]] - target);
            for (int k = active_klo[lev] + 1; k <= active_khi[lev]; ++k) {
                const amrex::Real candidate = std::abs(heights[k-uniform_klo[lev]] - target);
                if (candidate < distance) { best = k; distance = candidate; }
            }
            return best;
        };
        active_klo[lev] = nearest(zlo_request[lev]);
        active_khi[lev] = nearest(zhi_request[lev]);
        if (active_klo[lev] > active_khi[lev]) { std::swap(active_klo[lev], active_khi[lev]); }
        z_bounds_pending[lev] = 0;
        z_bounds_active[lev] = 1;
    }

    bool uniform_wind_update_due (int lev, double time) const
    {
        if (uniform_k_refresh_enabled(lev)) {
            return uniform_k_clock[lev].empty() || time >= uniform_k_clock[lev].front().next_wind_update;
        }
        return time >= uniform_clock[lev].next_wind_update;
    }

    amrex::Real uniform_sampling_height () const { return uniform_height; }
    amrex::Real uniform_sampling_period () const { return uniform_wind_period; }

    bool uniform_sampling_face (int face) const
    {
        return tpi_direction[face < 2 ? face : face+1] != 0;
    }

    // speed is max(|mean u|, |mean v|) over the sampled edges. This is the
    // existing CPM speed*cos(angle) correction, with one clock for the level.
    void set_uniform_advection (int lev, double time, amrex::Real speed, double wind_period)
    {
        AMREX_ALWAYS_ASSERT(uniform_refresh_enabled(lev));
        AMREX_ALWAYS_ASSERT(!uniform_k_refresh_enabled(lev));
        AMREX_ALWAYS_ASSERT(speed >= zero && std::isfinite(speed));
        auto& clock = uniform_clock[lev];
        clock.interval = speed > zero
            ? double(tpi_layers) * double(std::min(tpi_Lpb[lev], tpi_Wpb[lev])) / double(speed)
            : 0.0;
        clock.next_refresh = time;
        clock.next_wind_update = time + wind_period;
        clock.apply = false;
    }

    void set_uniform_k_advection (int lev, double time,
                                  const amrex::Vector<amrex::Real>& speeds,
                                  double wind_period)
    {
        AMREX_ALWAYS_ASSERT(uniform_k_refresh_enabled(lev));
        AMREX_ALWAYS_ASSERT(speeds.size() == uniform_k_count(lev));
        for (int n = 0; n < speeds.size(); ++n) {
            const int k = uniform_klo[lev] + n;
            const auto speed = speeds[uniform_k_layer_top(lev, k) - uniform_klo[lev]];
            AMREX_ALWAYS_ASSERT(speed >= zero && std::isfinite(speed));
            auto& clock = uniform_k_clock[lev][n];
            clock.interval = speed > zero
                ? double(tpi_layers) * double(std::min(tpi_Lpb[lev], tpi_Wpb[lev])) / double(speed)
                : 0.0;
            clock.next_refresh = time;
            clock.next_wind_update = time + wind_period;
            clock.apply = false;
        }
    }

    double uniform_refresh_interval (int lev) const { return uniform_clock[lev].interval; }

    double uniform_k_refresh_interval (int lev, int k) const
    {
        return uniform_k_clock[lev][k-uniform_klo[lev]].interval;
    }

    // Called once per level step. No box scans or field clears between events;
    // apply_tpi also checks this step's flag so stored increments cannot repeat.
    bool calc_tpi_uniform_update (int lev, double time);

    // Refresh the parent controls without changing the perturbation boxes or
    // their random refresh counts. z_ground is a nodal bottom slab per grid box.
    void configure_automatic (int lev, double time, double period,
                              const amrex::Vector<AutomaticPerturbationFace>& faces,
                              const amrex::Geometry& geom,
                              const amrex::MultiFab* z_cc,
                              const amrex::MultiFab* z_nd,
                              const amrex::MultiFab* z_ground);

    /**
     * @brief Update perturbation amplitudes and intervals when each box is ready.
     * @param lev AMR level index.
     * @param dt Time step for elapsed-time accumulation.
     * @param mf_xvel X-velocity field used to compute box mean velocities.
     * @param mf_yvel Y-velocity field used to compute box mean velocities.
     * @param mf_cons Conserved state used for iteration layout.
     */
    void calc_tpi_update (const int lev,
                          const double dt,
                          amrex::MultiFab& mf_xvel,
                          amrex::MultiFab& mf_yvel,
                          amrex::MultiFab& mf_cons);

    /**
     * @brief Apply stored turbulent perturbations to a source or state array.
     * @param lev AMR level index.
     * @param vbx Valid box over which perturbations may be applied.
     * @param comp Component to modify, or -1 for vertical velocity perturbations.
     * @param m_ixtype Index type of the destination array.
     * @param src_arr Destination array receiving perturbation increments.
     * @param pert_cell Stored perturbation amplitudes.
     * @param scale Factor applied to the stored amplitudes (the time step for the direct
     *              perturbation, whose stored amplitudes are rates).
     */
    void apply_tpi (const int& lev,
                    const amrex::Box& vbx,                      // box union from upper level
                    const int& comp,                            // Component to modify
                    const amrex::IndexType& m_ixtype,           // IntVect type of src_arr
                    const amrex::Array4<amrex::Real>& src_arr,  // Array to apply perturbation
                    const amrex::Array4<amrex::Real const>& pert_cell,
                    const amrex::Real scale = one);

    /**
     * @brief Compute the perturbation amplitude for one perturbation box.
     * @param lev AMR level index.
     * @param boxIdx Perturbation-box index on the level.
     * @param interval Current perturbation update interval [s].
     */
    void calc_tpi_amp (const int& lev,
                       const int& boxIdx,
                       const double& interval);

    /**
     * @brief Assign pseudo-random perturbations to cells in one perturbation box.
     * @param boxIdx Perturbation-box index on the level.
     * @param lev AMR level index.
     * @param m_ixtype Index type used to align perturbation storage.
     * @param layer_klo Inclusive lower bound of a k-refresh layer, or the
     *                  sentinel for the whole perturbation box.
     * @param layer_khi Inclusive upper bound of a k-refresh layer.
     * @param layer_seed_k Top k index used to key the layer random value.
     */
    void pseudoRandomPert (const int& boxIdx,
                           const int& lev,
                           const amrex::IndexType& m_ixtype,
                           const int layer_klo = std::numeric_limits<int>::min(),
                           const int layer_khi = std::numeric_limits<int>::min(),
                           const int layer_seed_k = std::numeric_limits<int>::min());

    /**
     * @brief Reset CPM perturbation amplitudes in one perturbation box to zero.
     * @param boxIdx Perturbation-box index on the level.
     * @param lev AMR level index.
     * @param m_ixtype Index type used to align perturbation storage.
     */
    void zero_amp (const int& boxIdx,
                   const int& lev,
                   const amrex::IndexType& m_ixtype);

    /**
     * @brief Remove the mean of the box-perturbation field, so the net buoyant forcing is zero.
     *
     * Each perturbation box's mean is summed over every grid box it overlaps and over all
     * ranks, so the correction does not depend on the domain decomposition.
     * @param lev AMR level index.
     */
    void netZeroBuoyant (const int& lev);

    /**
     * @brief Compute the mean horizontal velocity magnitude and direction of the refreshing perturbation boxes.
     *
     * The velocities are summed over every grid box a perturbation box overlaps, each face once,
     * and over all ranks, so every rank gets the same mean whatever the domain decomposition.
     * @param lev AMR level index.
     * @param update_box Nonzero for the perturbation boxes that refresh this step.
     * @param mf_cons Conserved state used for iteration layout.
     * @param mf_xvel X-velocity field.
     * @param mf_yvel Y-velocity field.
     */
    void calc_tpi_meanMag (const int& lev,
                           const amrex::Vector<int>& update_box,
                           amrex::MultiFab& mf_cons,
                           amrex::MultiFab& mf_xvel,
                           amrex::MultiFab& mf_yvel);

    /**
     * @brief Sum an array over a box.
     * @param arr Array to sum.
     * @param bx Box to sum over.
     * @return Sum of arr over bx.
     */
    static amrex::Real box_sum (const amrex::Array4<const amrex::Real>& arr, const amrex::Box& bx)
    {
        amrex::ReduceOps<amrex::ReduceOpSum> reduce_op;
        amrex::ReduceData<amrex::Real> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;
        reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
        {
            return {arr(i,j,k)};
        });
        return amrex::get<0>(reduce_data.value(reduce_op));
    }

    /**
     * @brief Write perturbation debug information when debug output is enabled.
     */
    void debug (double /*time*/);

    amrex::Vector<int> pt_type;

    // Public data members
    amrex::Vector<amrex::BoxArray>                 pb_ba;  // PB box array
    amrex::Vector<amrex::Vector<amrex::Real>>      pb_mag; // BP mean magnitude [m/s]
    amrex::Vector<amrex::Vector<amrex::Real>>      pb_dir; // BP mean direction [deg]

    // Perturbation amplitude cell storage
    // This is after random assignment of equation (10) in Ma and Senocak 2023
    amrex::Vector<amrex::MultiFab>  pb_cell;
    // Last CPM increment, retained when per-box forcing is cleared on idle steps.
    // Valid cells/faces only; regrids and automatic mask updates reset it.
    amrex::Vector<amrex::MultiFab>  pb_last;

    /**
     * @brief Return the current amplitude of one perturbation box.
     */
    amrex::Real perturbation_amplitude (int lev, int box_idx) const
    {
        return pb_amp[lev][box_idx];
    }

  private:

    struct UniformClock {
        double interval = 0.0;
        double next_refresh = -1.0;
        double next_wind_update = -1.0;
        bool apply = false;
    };
    bool uniform_mode{true};
    PerturbationRefreshVerticalMode refresh_vertical_mode{PerturbationRefreshVerticalMode::K};
    amrex::Real uniform_height{amrex::Real(20)};
    amrex::Real uniform_wind_period{amrex::Real(600)};
    amrex::Vector<UniformClock> uniform_clock;
    amrex::Vector<amrex::Vector<UniformClock>> uniform_k_clock;
    amrex::Vector<int> uniform_klo;
    amrex::Vector<int> uniform_khi;
    amrex::Vector<int> active_klo;
    amrex::Vector<int> active_khi;
    amrex::Vector<int> z_bounds_pending;
    amrex::Vector<int> z_bounds_active;
    amrex::Vector<amrex::Real> zlo_request;
    amrex::Vector<amrex::Real> zhi_request;

    bool auto_mode{false};
    amrex::Vector<amrex::Vector<amrex::Real>> pb_Ug; // CPM amplitude scale; independent of refresh winds
    amrex::Vector<amrex::MultiFab> auto_mask;
    amrex::Vector<double> auto_next_update;
    // Integer flags avoid std::vector<bool>'s proxy references in amrex::Vector.
    amrex::Vector<int> auto_ready;

    // Private data members
    int tpi_layers;                   // Number of layers of perturbation boxes
    int tpi_offset;                   // Cells to offset the start of the perturbation region

    amrex::Vector<int> tpi_boxDim;    // Dimensions of each perturbation box
    amrex::Vector<int> tpi_direction; // Direction of the perturbation

    // Richardson Formulation
    amrex::Real tpi_nonDim;           // Richardson number
    amrex::Real tpi_Ti;               // Temperature intensity value
    amrex::Real tpi_Tinf;             // Reference temperature [K]

    // Physical dimensions
    amrex::Vector<amrex::Real> tpi_Hpb;              // PB height [m]
    amrex::Vector<amrex::Real> tpi_Lpb;              // PB length [m]
    amrex::Vector<amrex::Real> tpi_Wpb;              // PB width  [m]
    amrex::Vector<amrex::Real> tpi_lref;             // PB reference length [m]

    amrex::Real tpi_net_buoyant;      // Perturbation net-zero calculation storage
    amrex::Real tpi_pert_adjust;      // Perturbation adjust for net-zero per cell adjustment

    amrex::Vector<amrex::IntVect> ref_ratio;  // ref_ratio for multilevel run
    amrex::Real input_Ug;                     // input geostrophic wind speed to scale perturbations when using CPM
    amrex::Real input_Ec;                     // Eckert number used to scale CPM thermal perturbations
    amrex::Real input_w_amp;                  // input vertical velocity amplitude for w
    int         perturbation_klo;             // upper bound in Nz for perturbations
    int         perturbation_khi;             // lower bound in Nz for perturbations
    amrex::Real perturbation_zlo = -one;      // requested lower AGL bound [m]
    amrex::Real perturbation_zhi = -one;      // requested upper AGL bound [m]

    // Perturbation data arrays
    amrex::Vector<amrex::Vector<double>> pb_interval;         // PB update time [s]
    amrex::Vector<amrex::Vector<double>> pb_local_etime;      // PB local elapsed time [s]
    amrex::Vector<amrex::Vector<amrex::Real>> pb_amp;         // PB perturbation amplitude Ri:[K]
    amrex::Vector<amrex::Vector<amrex::Real>> pb_netZero;     // PB array used for net zero sum calculation
    amrex::Vector<amrex::Vector<int>>         pb_nupdate;     // PB number of refreshes so far
    amrex::Vector<amrex::Vector<amrex::Vector<int>>> pb_k_nupdate; // CPM K-mode refreshes by PB and k

    // Random numbers
    std::uint64_t tpi_seed = 0;                // seed of the hashed random numbers
    static constexpr int hash_comp_cell     = 0; // hash salts of the three uses
    static constexpr int hash_comp_cpm      = 1;
    static constexpr int hash_comp_interval = 2;

};

/**
 * @var TurbulentPerturbation::pt_type
 * @brief Integer perturbation type for each AMR level.
 * @var TurbulentPerturbation::pb_ba
 * @brief Perturbation-box BoxArray for each AMR level.
 * @var TurbulentPerturbation::pb_mag
 * @brief Mean velocity magnitude for each perturbation box [m/s].
 * @var TurbulentPerturbation::pb_dir
 * @brief Mean velocity direction for each perturbation box.
 * @var TurbulentPerturbation::pb_cell
 * @brief Per-cell perturbation amplitude storage.
 * @var TurbulentPerturbation::tpi_layers
 * @brief Number of layers of perturbation boxes.
 * @var TurbulentPerturbation::tpi_offset
 * @brief Cell offset for the start of the perturbation region.
 * @var TurbulentPerturbation::tpi_boxDim
 * @brief Dimensions of each perturbation box.
 * @var TurbulentPerturbation::tpi_direction
 * @brief Boundary directions where perturbations are applied.
 * @var TurbulentPerturbation::tpi_nonDim
 * @brief Nondimensional number used by the perturbation formulation.
 * @var TurbulentPerturbation::tpi_Ti
 * @brief Temperature intensity used by the perturbation formulation.
 * @var TurbulentPerturbation::tpi_Tinf
 * @brief Reference temperature used by the perturbation formulation [K].
 * @var TurbulentPerturbation::tpi_Hpb
 * @brief Perturbation-box height for each AMR level [m].
 * @var TurbulentPerturbation::tpi_Lpb
 * @brief Perturbation-box length for each AMR level [m].
 * @var TurbulentPerturbation::tpi_Wpb
 * @brief Perturbation-box width for each AMR level [m].
 * @var TurbulentPerturbation::tpi_lref
 * @brief Perturbation-box reference length for each AMR level [m].
 * @var TurbulentPerturbation::tpi_net_buoyant
 * @brief Accumulated net buoyant perturbation used for correction.
 * @var TurbulentPerturbation::tpi_pert_adjust
 * @brief Per-cell perturbation adjustment used for net-zero buoyancy.
 * @var TurbulentPerturbation::ref_ratio
 * @brief Refinement ratios used by multilevel perturbation scaling.
 * @var TurbulentPerturbation::input_Ug
 * @brief Input geostrophic wind speed used to scale CPM perturbations.
 * @var TurbulentPerturbation::input_Ec
 * @brief Input Eckert number used to scale CPM thermal perturbations.
 * @var TurbulentPerturbation::input_w_amp
 * @brief Input vertical velocity perturbation amplitude.
 * @var TurbulentPerturbation::perturbation_klo
 * @brief Lower vertical index bound for perturbations.
 * @var TurbulentPerturbation::perturbation_khi
 * @brief Upper vertical index bound for perturbations.
 * @var TurbulentPerturbation::pb_interval
 * @brief Perturbation update interval for each box [s].
 * @var TurbulentPerturbation::pb_local_etime
 * @brief Local elapsed time for each perturbation box [s].
 * @var TurbulentPerturbation::pb_amp
 * @brief Perturbation amplitude for each perturbation box.
 * @var TurbulentPerturbation::pb_netZero
 * @brief Per-box storage used for net-zero buoyancy calculation.
 * @var TurbulentPerturbation::pb_nupdate
 * @brief Number of times each perturbation box has been refreshed; keys its random numbers.
 * @var TurbulentPerturbation::tpi_seed
 * @brief Seed of the hashed random numbers (1024 with erf.fix_random_seed, else erf.random_seed, else 0).
 * @var TurbulentPerturbation::hash_comp_cell
 * @brief Hash salt of the per-cell perturbation values.
 * @var TurbulentPerturbation::hash_comp_cpm
 * @brief Hash salt of the per-box CPM values.
 * @var TurbulentPerturbation::hash_comp_interval
 * @brief Hash salt of the refresh-interval variation.
 */
#endif
