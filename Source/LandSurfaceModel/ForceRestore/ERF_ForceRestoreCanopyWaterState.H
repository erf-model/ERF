#ifndef ERF_FORCE_RESTORE_CANOPY_WATER_STATE_H_
#define ERF_FORCE_RESTORE_CANOPY_WATER_STATE_H_

#include <memory>
#include <string>

#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_Periodicity.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <ERF_ForceRestoreCanopyWater.H>
#include <ERF_ForceRestorePrecipRate.H>

struct RadChoice;

/**
 * @brief The per-level state of the water on the leaves of the force-restore surface
 *        (ERF_ForceRestoreCanopyWater.H, erf.radiation.seb_canopy_interception): the
 *        reservoir W_r, the running totals that close its budget, the share of the
 *        latent heat the surface layer last took from it, and the water it hands the
 *        soil each step.
 *
 * Owned by ForceRestoreLand, beside the hydrology (ERF_ForceRestoreHydrologyState.H), the
 * snow layer and the soil ice. step(...) runs before the balance's update of the soil
 * water: it takes the step's rain and the leaves' part of the latent heat, and leaves in
 * soil_water(lev) the water that reaches the soil and the vapor that came from the leaves,
 * which the balance and the hydrology then leave out of the soil's evaporation. The
 * reservoir and the totals are checkpointed, and ForceRestoreLand lists them with its
 * prognostic fields for regrid, coarse-fine filling and averaging down. The share is
 * written by the surface layer before each step and is not state.
 */
class ForceRestoreCanopyWater
{
public:
    /** @brief Components of totals(lev), each a running total [kg/m^2] since the start. */
    enum Total : int { Intercepted = 0, Dew, Evaporated, Drip, NumTotals };

    /** @brief Components of soil_water(lev) [kg/m^2], of the last step. */
    enum SoilWater : int {
        Throughfall = 0,   ///< water to the soil: (1 - veg) P dt + drip
        FromLeaves,        ///< net vapor the leaves gave: evaporated - dew (negative for dew)
        NumSoilWater
    };

    /** @brief Domain sums of one step on one level (rank-reduced), for the log. */
    struct StepSums {
        amrex::Real intercepted = 0.0;   ///< [kg/m^2]
        amrex::Real dew = 0.0;           ///< [kg/m^2]
        amrex::Real evaporated = 0.0;    ///< [kg/m^2]
        amrex::Real drip = 0.0;          ///< [kg/m^2]
        amrex::Real shortfall = 0.0;     ///< evaporation asked of dry leaves, left to the soil [kg/m^2]
        amrex::Real water = 0.0;         ///< sum of W_r after the step [kg/m^2]
        amrex::Real max_residual = 0.0;  ///< max |column budget residual| [kg/m^2]
        amrex::Long columns = 0;         ///< open land columns updated
        /// open land columns left with a non-finite or negative reservoir
        amrex::Long bad_columns = 0;
    };

    /** @brief The parameters of one step, from the erf.radiation.seb_* inputs. */
    [[nodiscard]] static ForceRestoreCanopyWaterParams params (const RadChoice& rc);

    void resize (int nlevs_max);

    /**
     * @brief Allocate the level's fields, with the water of
     * erf.radiation.seb_canopy_water_initial_kg_m2 on the leaves (0 by default); a no-op
     * unless erf.radiation.seb_canopy_interception.
     */
    void define_level (int lev, const RadChoice& rc, const amrex::BoxArray& ba2d,
                       const amrex::DistributionMapping& dm, const amrex::IntVect& ng);

    /** @brief True once define_level allocated @p lev. */
    [[nodiscard]] bool defined (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_water.size()) && m_water[lev] != nullptr;
    }

    /**
     * @brief One canopy water step on every open land column of @p lev. A footprint cell
     * (footprint > 0.5) and a water column (land_mask 0) have no leaves: they drop the water
     * they hold, counted in no total, and hand the soil nothing.
     *
     * @param lh        latent heat flux of the step [W/m^2]; E = LH / L_v
     * @param veg       per-column field holding the vegetated fraction (component
     *                  @p veg_comp), as the surface layer last read it
     * @param lai       leaf area index of the level [m^2/m^2]
     * @param footprint building footprints, or nullptr
     * @param dt        the step [s]
     * @param prm       params(rc)
     * @param rain      the rain of the step (ForceRestorePrecipRate::rain)
     * @param land_mask the level's land mask (0 water), or nullptr: every column is land
     * @param with_sums false: only bad_columns of the result is reduced over the ranks
     *                  (one collective); the other members are this rank's and are for no
     *                  use. true: every member is reduced, for the log.
     * @return the step's domain sums
     */
    StepSums step (int lev, const amrex::MultiFab& lh, const amrex::MultiFab& veg, int veg_comp,
                   amrex::Real lai, const amrex::MultiFab* footprint, amrex::Real dt,
                   const ForceRestoreCanopyWaterParams& prm,
                   const ForceRestorePrecipInput& rain,
                   const amrex::iMultiFab* land_mask = nullptr,
                   bool with_sums = true);

    /** @brief The water on the leaves W_r [kg/m^2], or nullptr. */
    [[nodiscard]] amrex::MultiFab* water (int lev) noexcept {
        return defined(lev) ? m_water[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* water (int lev) const noexcept {
        return defined(lev) ? m_water[lev].get() : nullptr;
    }

    /** @brief The running totals (Total components) [kg/m^2], or nullptr. */
    [[nodiscard]] amrex::MultiFab* totals (int lev) noexcept {
        return defined(lev) ? m_totals[lev].get() : nullptr;
    }

    /**
     * @brief What the surface layer writes about E_r, the evaporation of the water on the
     * leaves or the dew onto them, when it forms the surface mixing ratio
     * (erf_surface_moisture::two_source_fluxes_with_wet_leaves), in the components of
     * erf_surface_moisture::LeavesFlux: E_r = LeavesShare E + LeavesRemainder, with E the
     * vapor flux of the step. Both 0 until it does. nullptr without the reservoir.
     */
    [[nodiscard]] amrex::MultiFab* share (int lev) noexcept {
        return defined(lev) ? m_share[lev].get() : nullptr;
    }

    /** @brief What the last step hands the soil (SoilWater components) [kg/m^2], or nullptr. */
    [[nodiscard]] const amrex::MultiFab* soil_water (int lev) const noexcept {
        return defined(lev) ? m_soil_water[lev].get() : nullptr;
    }

    void write_checkpoint (int lev, const std::string& checkpointname) const;
    /**
     * @brief Read the reservoir and the totals. A checkpoint with neither file was written
     * without the reservoir: the leaves start from the input (noted once, at the first level without them). One file without the other
     * is an incomplete checkpoint and stops the run, naming the missing file. A run without
     * the reservoir that reads a checkpoint with it says that the water is dropped.
     */
    void read_checkpoint (int lev, const std::string& restart_chkfile,
                          const amrex::Periodicity& period);

private:
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_water;       ///< W_r [kg/m^2]
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_totals;      ///< Total components
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_share;       ///< LeavesFlux components of the surface layer's last flux
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_soil_water;  ///< SoilWater components
    bool m_noted_missing = false;  ///< the "no canopy water in the checkpoint" NOTE is out
    bool m_noted_dropped = false;  ///< the "canopy water is dropped" NOTE is out
};

#endif // ERF_FORCE_RESTORE_CANOPY_WATER_STATE_H_
