#ifndef ERF_FORCE_RESTORE_SOIL_ICE_STATE_H_
#define ERF_FORCE_RESTORE_SOIL_ICE_STATE_H_

#include <memory>
#include <string>

#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_Periodicity.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <ERF_ForceRestoreSoilIce.H>

struct RadChoice;

/**
 * @brief The per-level state of the force-restore soil ice (ERF_ForceRestoreSoilIce.H,
 *        erf.radiation.seb_soil_freezing_enable): the ice content of the surface and the
 *        deep layer, and the running totals that close each layer's water budget.
 *
 * Owned by ForceRestoreLand, beside the snow layer (ERF_ForceRestoreSnowState.H) and the
 * hydrology (ERF_ForceRestoreHydrologyState.H). step(...) after the balance and the snow
 * step, and before the hydrology step, applies one soil ice step to every open land
 * column: it moves water between q_s, q_deep and the ice, and changes T_s and T_deep by
 * the latent heat. The hydrology then reads the ice for the porosity left to liquid water.
 * The ice and the totals are checkpointed, and ForceRestoreLand lists them with its
 * prognostic fields for regrid, coarse-fine filling and averaging down.
 */
class ForceRestoreSoilIce
{
public:
    /** @brief Components of ice(lev) [m^3/m^3]: the surface layer and the layer below it. */
    enum Layer : int { Surface = 0, Deep, NumLayers };

    /** @brief Components of totals(lev), each a running total [kg/m^2] since the start. */
    enum Total : int { SurfaceFreeze = 0, SurfaceMelt, DeepFreeze, DeepMelt, NumTotals };

    /** @brief Domain sums of one step on one level (rank-reduced), for the log. */
    struct StepSums {
        amrex::Real sfc_freeze = 0.0;        ///< [kg/m^2]
        amrex::Real sfc_melt = 0.0;          ///< [kg/m^2]
        amrex::Real deep_freeze = 0.0;       ///< [kg/m^2]
        amrex::Real deep_melt = 0.0;         ///< [kg/m^2]
        amrex::Real sfc_ice = 0.0;           ///< sum of rho_w d_s w_sf after the step [kg/m^2]
        amrex::Real deep_ice = 0.0;          ///< sum of rho_w (d_2 - d_s) w_pf after the step [kg/m^2]
        amrex::Real max_water_residual = 0.0; ///< max |layer water budget residual| [kg/m^2]
        amrex::Real max_heat_residual = 0.0;  ///< max |layer heat budget residual| [J/m^2]
        amrex::Long columns = 0;             ///< open land columns updated
        /// open land columns given or left with a non-finite state or a negative ice content
        amrex::Long bad_columns = 0;
    };

    /** @brief The parameters of one step, from the erf.radiation.seb_* inputs. */
    [[nodiscard]] static ForceRestoreSoilIceParams params (const RadChoice& rc);

    void resize (int nlevs_max);

    /**
     * @brief Allocate the level's fields, with the ice at
     * erf.radiation.seb_soil_ice_sfc_default and seb_soil_ice_deep_default; a no-op unless
     * seb_soil_freezing_enable.
     */
    void define_level (int lev, const RadChoice& rc, const amrex::BoxArray& ba2d,
                       const amrex::DistributionMapping& dm, const amrex::IntVect& ng);

    /** @brief True once define_level allocated @p lev. */
    [[nodiscard]] bool defined (int lev) const noexcept {
        return lev >= 0 && lev < static_cast<int>(m_ice.size()) && m_ice[lev] != nullptr;
    }

    /**
     * @brief One soil ice step on every open land column of @p lev. A footprint cell
     * (footprint > 0.5) keeps its state; a water column (land_mask 0) holds no soil ice.
     *
     * @param t_s       surface temperature [K], changed by the latent heat
     * @param t_deep    deep temperature [K], changed by the latent heat
     * @param q_s       surface layer liquid water content [m^3/m^3], updated
     * @param q_deep    column liquid water content [m^3/m^3], updated
     * @param swe       snow water equivalent [kg/m^2] at the start of the step (before the snow step), or nullptr
     * @param veg       vegetation fraction of each column, or nullptr for bare ground
     * @param veg_comp  component of @p veg
     * @param footprint building footprints, or nullptr
     * @param c_surface heat capacity of the surface [J/m^2/K] the balance used in this step
     *                  (with erf.radiation.seb_snow_ageing_enable), or nullptr: prm.c_s
     * @param dt        the step [s]
     * @param prm       params(rc)
     * @param[out] t_s_sum_local sum of T_s over this rank's open columns after the step
     * @param[out] t_s_max_local max |T_s| over this rank's open columns after the step
     * @param[out] q_s_sum_local sum of q_s over this rank's open columns after the step
     * @param[out] q_s_max_local max |q_s| over this rank's open columns after the step
     * @param land_mask the level's land mask (0 water), or nullptr: every column is land
     * @return the step's domain sums, reduced over ranks
     */
    StepSums step (int lev, amrex::MultiFab& t_s, amrex::MultiFab& t_deep,
                   amrex::MultiFab& q_s, amrex::MultiFab& q_deep,
                   const amrex::MultiFab* swe, const amrex::MultiFab* veg, int veg_comp,
                   const amrex::MultiFab* footprint, const amrex::MultiFab* c_surface,
                   amrex::Real dt,
                   const ForceRestoreSoilIceParams& prm,
                   amrex::Real& t_s_sum_local, amrex::Real& t_s_max_local,
                   amrex::Real& q_s_sum_local, amrex::Real& q_s_max_local,
                   const amrex::iMultiFab* land_mask = nullptr);

    /** @brief The ice content (Layer components) [m^3/m^3], or nullptr. */
    [[nodiscard]] amrex::MultiFab* ice (int lev) noexcept {
        return defined(lev) ? m_ice[lev].get() : nullptr;
    }
    [[nodiscard]] const amrex::MultiFab* ice (int lev) const noexcept {
        return defined(lev) ? m_ice[lev].get() : nullptr;
    }

    /** @brief The running totals (Total components) [kg/m^2], or nullptr. */
    [[nodiscard]] amrex::MultiFab* totals (int lev) noexcept {
        return defined(lev) ? m_totals[lev].get() : nullptr;
    }

    void write_checkpoint (int lev, const std::string& checkpointname) const;
    /**
     * @brief Read the ice and the totals. A checkpoint with neither file was written
     * without soil freezing: the ice starts from the inputs (noted once). One file without
     * the other is an incomplete checkpoint and stops the run, naming the missing file.
     */
    void read_checkpoint (int lev, const std::string& restart_chkfile,
                          const amrex::Periodicity& period);

private:
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_ice;      ///< Layer components
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_totals;   ///< Total components
};

#endif // ERF_FORCE_RESTORE_SOIL_ICE_STATE_H_
