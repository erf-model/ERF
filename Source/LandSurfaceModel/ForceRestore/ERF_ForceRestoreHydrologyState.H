#ifndef ERF_FORCE_RESTORE_HYDROLOGY_STATE_H_
#define ERF_FORCE_RESTORE_HYDROLOGY_STATE_H_

#include <memory>
#include <string>

#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_Periodicity.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <ERF_ForceRestoreHydrology.H>
#include <ERF_ForceRestorePrecipRate.H>

struct RadChoice;

/**
 * @brief The force-restore soil of one level, read-only, for a model that reads the ground
 *        (the dust coupling's DustStep::soil). Every pointer is to a 2D field (i, j, k = 0)
 *        on the level's horizontal grids, valid for the duration of the call it is handed to.
 */
struct ForceRestoreSoil
{
    const amrex::MultiFab* q_sfc     = nullptr;  ///< surface-layer water content [m^3/m^3]
    const amrex::MultiFab* q_deep    = nullptr;  ///< column water content [m^3/m^3]; constant in time without the deep reservoir (per column with seb_init_soil_moisture_from_file)
    const amrex::MultiFab* t_sfc     = nullptr;  ///< surface temperature [K]
    const amrex::MultiFab* rain_rate = nullptr;  ///< rain of the last step [kg/m^2/s], component 0; nullptr without seb_precipitation_source
    amrex::Real d_s      = 0.0;    ///< surface layer depth [m] (seb_moisture_layer_depth_m)
    amrex::Real d_2      = 0.0;    ///< column depth [m] (seb_deep_layer_depth_m); 0 without the deep reservoir
    amrex::Real porosity = -1.0;   ///< [m^3/m^3]; -1 when neither seb_soil_porosity nor seb_soil_type gives one
    amrex::Real fc       = 0.0;    ///< field capacity [m^3/m^3] (seb_soil_moisture_fc)
    amrex::Real wilt     = 0.0;    ///< wilting point [m^3/m^3] (seb_soil_moisture_wilt)
    bool deep = false;             ///< seb_deep_prognostic_enable
};

/**
 * @brief The per-level state of the force-restore hydrology (ERF_ForceRestoreHydrology.H):
 *        the running totals that close each column's water budget.
 *
 * Owned by TwoStreamRadiation, which keeps the force-restore state itself (q_s, q_deep,
 * T_deep) and the rain rate of the step (ERF_ForceRestorePrecipRate.H). step(...) at the
 * force-restore update after the dycore applies one hydrology step to every open column
 * and adds to the running totals. The totals are checkpointed, and TwoStreamRadiation lists
 * them with its prognostic fields for regrid, coarse-fine filling and averaging down.
 */
class ForceRestoreHydrology
{
public:
    /** @brief Components of totals(lev), each a running total [kg/m^2] since the start. */
    enum Total : int { Rain = 0, Runoff, Drainage, Deficit, NumTotals };

    /** @brief Domain sums of one step on one level (rank-reduced), for the log. */
    struct StepSums {
        amrex::Real rain = 0.0;          ///< sum of P dt [kg/m^2]
        amrex::Real evaporation = 0.0;   ///< sum of E dt [kg/m^2]
        amrex::Real runoff = 0.0;        ///< [kg/m^2]
        amrex::Real drainage = 0.0;      ///< [kg/m^2]
        amrex::Real deficit = 0.0;       ///< [kg/m^2]
        amrex::Real max_residual = 0.0;  ///< max |column budget residual| [kg/m^2]
        amrex::Long columns = 0;         ///< open columns updated
    };

    /** @brief The parameters of one step, from the erf.radiation.seb_* inputs. */
    [[nodiscard]] static ForceRestoreHydrologyParams params (const RadChoice& rc);

    void resize (int nlevs_max);

    /** @brief Allocate the level's fields; a no-op unless the hydrology is enabled. */
    void define_level (int lev, const RadChoice& rc, const amrex::BoxArray& ba2d,
                       const amrex::DistributionMapping& dm, const amrex::IntVect& ng);

    /** @brief True once define_level allocated @p lev. */
    [[nodiscard]] bool defined (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_totals.size()) && m_totals[lev] != nullptr;
    }

    /**
     * @brief One hydrology step on every open column of @p lev, after the balance has
     * updated T_s and q_s. A footprint cell (footprint > 0.5) and a water column
     * (land_mask 0) keep their state and are left out of the sums.
     *
     * @param t_s       surface temperature after the update [K]
     * @param q_s       surface water content [m^3/m^3], updated
     * @param q_deep    column water content [m^3/m^3], updated with the deep reservoir
     * @param t_deep    deep temperature [K], updated with the deep reservoir
     * @param lh        latent heat flux the balance used [W/m^2]; E = LH / L_v
     * @param footprint building footprints, or nullptr
     * @param dt        the step [s]
     * @param prm       params(rc)
     * @param rain      the rain of the step (ForceRestorePrecipRate::rain); used only with
     *                  prm.rain
     * @param snow_water water the snow layer hands the soil this step [kg/m^2], or nullptr
     *                  (ERF_ForceRestoreSnowState.H): it enters as rain does, and is not
     *                  part of the Rain total. It needs prm.rain (the soil takes no water
     *                  otherwise), which the step asserts
     * @param land_mask the level's land mask (0 water), or nullptr: every column is land
     * @param soil_ice  ice content of the surface layer (component 0) and of the layer
     *                  below it (component 1) [m^3/m^3], or nullptr
     *                  (ERF_ForceRestoreSoilIceState.H): it takes pore space from the water
     * @param c1        the C1 term of the water into the surface layer, per column, in the
     *                  components of SEBMoistureC1 (erf.radiation.seb_moisture_c1_from_soil;
     *                  ForceRestoreLand::fill_moisture_c1_terms), or nullptr: C1 = 1
     * @param ground_share the soil's share of the evaporation the balance took from q_s
     *                  with C1 (ForceRestoreLand), or nullptr: 1. Where C1 is active, the
     *                  snow layer's sublimation enters q_s at this share and q_deep in full;
     *                  the balance took the rest of that water from the column alone.
     *                  Not read with @p snow_direct
     * @param canopy_water what the water on the leaves hands the soil this step [kg/m^2],
     *                  in the components of ForceRestoreCanopyWater::SoilWater, or nullptr
     *                  (ERF_ForceRestoreCanopyWaterState.H): its throughfall enters in
     *                  place of the rain, and the soil's evaporation is E less the vapor
     *                  the leaves gave. The Rain total keeps the rain above the leaves. It
     *                  needs prm.rain, which the step asserts
     * @param snow_direct with erf.radiation.seb_snow_direct_sublimation the snow's
     *                  sublimation is no part of the soil's share of the evaporation, so
     *                  where C1 is active none of it enters q_s and all of it q_deep
     * @return the step's domain sums, reduced over ranks; with @p canopy_water the
     *         evaporation is the soil's
     */
    StepSums step (int lev, const amrex::MultiFab& t_s, amrex::MultiFab& q_s,
                   amrex::MultiFab& q_deep, amrex::MultiFab& t_deep,
                   const amrex::MultiFab& lh, const amrex::MultiFab* footprint,
                   amrex::Real dt, const ForceRestoreHydrologyParams& prm,
                   const ForceRestorePrecipInput& rain,
                   const amrex::MultiFab* snow_water = nullptr,
                   const amrex::iMultiFab* land_mask = nullptr,
                   const amrex::MultiFab* soil_ice = nullptr,
                   const amrex::MultiFab* c1 = nullptr,
                   const amrex::MultiFab* ground_share = nullptr,
                   const amrex::MultiFab* canopy_water = nullptr,
                   bool snow_direct = false);

    /** @brief The running totals (Total components) [kg/m^2], or nullptr. */
    [[nodiscard]] amrex::MultiFab* totals (int lev) noexcept {
        return defined(lev) ? m_totals[lev].get() : nullptr;
    }

    void write_checkpoint (int lev, const std::string& checkpointname) const;
    void read_checkpoint (int lev, const std::string& restart_chkfile,
                          const amrex::Periodicity& period);

private:
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_totals;       ///< Total components
};

#endif // ERF_FORCE_RESTORE_HYDROLOGY_STATE_H_
