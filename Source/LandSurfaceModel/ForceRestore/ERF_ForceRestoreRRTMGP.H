#ifndef ERF_FORCE_RESTORE_RRTMGP_H_
#define ERF_FORCE_RESTORE_RRTMGP_H_

#include <memory>
#include <string>

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Periodicity.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <ERF_ForceRestoreLand.H>
#include <ERF_LandSurface.H>
#include <ERF_RadStruct.H>
#include <ERF_SEBSurfaceMaps.H>

/**
 * @brief RRTMGP as the radiation of the force-restore ground (erf.radiation_model = RRTMGP
 * with erf.radiation.seb_enable).
 *
 * RRTMGP runs every erf.rad_freq_in_steps steps. At each of its calls this class keeps the
 * shortwave and longwave that reach the ground, SW_dn and LW_dn [W/m^2] (rad_fluxes
 * components 1 and 3 at the bottom face). Before the dycore of every step it forms the net
 * radiation the ground absorbs from them, with the ground's current albedo alpha,
 * emissivity eps and skin temperature T_s:
 *
 *   SW_net = (1 - alpha) SW_dn,
 *   LW_net = LW_dn - [eps sigma T_s^4 + (1 - eps) LW_dn] = eps (LW_dn - sigma T_s^4),
 *
 * the expressions of the two-stream ground (seb_nest_net_radiation with no diffuse part).
 * The down fluxes are held between RRTMGP calls; the net longwave follows the skin at every
 * step. After the dycore it advances the ground (ForceRestoreLand::step).
 *
 * RRTMGP reads the ground back as its lower boundary (radiation_inputs): the skin, the
 * emissivity, and the albedo for all four of its bands. At an RRTMGP call, on land columns,
 * SW_net is then RRTMGP's own net shortwave at the ground to rounding, and LW_net its net
 * longwave to the
 * accuracy of RRTMGP's band-integrated Planck source.
 *
 * The held down fluxes are written to the checkpoint (RRTMGP_Land_Down), since RRTMGP does
 * not write its fluxes there: a restart between two RRTMGP calls continues with the same
 * values. A level whose held values are not set (a level that is new or was regridded, or
 * a checkpoint without the file) asks for an RRTMGP call at its next step
 * (needs_radiation), and its ground waits for that call before it steps.
 *
 * Without the balance, with another radiation model, or with
 * erf.radiation.seb_use_radiation_fluxes = false, nothing is held: the ground then takes the
 * scalar defaults of the inputs (ForceRestoreLand::fill_forcing).
 */
class ForceRestoreRRTMGP
{
public:
    /** @brief The components of the held field. */
    static constexpr int SW_DOWN = 0;
    static constexpr int LW_DOWN = 1;
    static constexpr int NCOMP = 2;

    ForceRestoreRRTMGP () = default;

    /**
     * @brief Size the per-level containers and keep @p land and @p rad_choice, which must
     * outlive this object. ERF calls this before it reads its inputs, so whether RRTMGP
     * drives the ground is asked of @p rad_choice when needed (RadChoice::rrtmgp_drives_seb).
     */
    void resize (int nlevs_max, ForceRestoreLand& land, const RadChoice& rad_choice);

    /** @brief True when RRTMGP drives the force-restore ground. */
    [[nodiscard]] bool active () const {
        return m_rad != nullptr && m_rad->rrtmgp_drives_seb && m_land != nullptr && m_land->active();
    }

    /** @brief True when the ground takes its radiation from RRTMGP (erf.radiation.seb_use_radiation_fluxes). */
    [[nodiscard]] bool takes_radiation () const {
        return active() && m_rad->seb_use_radiation_fluxes;
    }

    /**
     * @brief Allocate the held down fluxes of @p lev on the horizontal grids @p ba2d (those
     * of the ground's own fields) and mark them unset. A no-op unless takes_radiation().
     */
    void define_level (int lev, const amrex::BoxArray& ba2d, const amrex::DistributionMapping& dm);

    /** @brief True when the held down fluxes of @p lev are not set and RRTMGP must run at its next step. */
    [[nodiscard]] bool needs_radiation (int lev) const;

    /**
     * @brief The ground's skin, emissivity and albedo of @p lev in the order RRTMGP takes its
     * lower boundary (t_sfc, sfc_emis, alb_dir_vis, alb_dir_nir, alb_dif_vis, alb_dif_nir).
     * Six null pointers when inactive.
     */
    [[nodiscard]] amrex::Vector<const amrex::MultiFab*> radiation_inputs (int lev);

    /**
     * @brief After an RRTMGP call that computed fluxes on @p lev: keep its SW_dn and LW_dn
     * at the bottom face @p k_sfc of @p rad_fluxes (4 components: SW up, SW down, LW up,
     * LW down, on the state's grids). With @p sw_down the shortwave down is component
     * @p sw_comp of that 2D field instead (the topographic correction's corrected shortwave,
     * TopographicShading::SurfaceSW, on the ground's grids).
     */
    void capture (int lev, const amrex::MultiFab& rad_fluxes, int k_sfc,
                  const amrex::MultiFab* sw_down = nullptr, int sw_comp = 0);

    /**
     * @brief Before the RRTMGP call of the step: fill the ground's forcing
     * (ForceRestoreLand::fill_forcing), so that RRTMGP's lower boundary is this step's
     * albedo and emissivity (with the snow), as the two-stream sweep's is.
     */
    void fill_forcing (int lev, LandSurface& lsm,
                       const amrex::MultiFab* sfc_sens_flux,
                       const amrex::MultiFab* sfc_laten_flux,
                       int surface_k,
                       const SEBSurfaceMaps& surface_maps,
                       const amrex::iMultiFab* land_mask);

    /**
     * @brief After the RRTMGP call (and capture) of the step, before the dycore: the net
     * shortwave and longwave from the held down fluxes and the current albedo, emissivity
     * and skin. The net fluxes are left at the inputs' defaults when the ground does not
     * take the radiation, and until the held values are set. Over water (land mask 0) the
     * values are written too but not used: the ground's step and residual skip water.
     */
    void form_net_radiation (int lev);

    /**
     * @brief After the dycore: the forcing again, so that H and LE are the surface layer's
     * fluxes of this step (as the two-stream path does; the net radiation formed before
     * the dycore is kept), then the residual (erf.radiation.seb_diagnostic_enable) and the
     * force-restore step by @p dt_step (erf.radiation.seb_prognostic_enable). Nothing when
     * fill_forcing did not run in this step, or the ground takes the radiation and the held
     * values are not set. The arguments are those of fill_forcing.
     */
    void post_dycore (int lev, int nstep, amrex::Real dt_step, LandSurface& lsm,
                      const amrex::MultiFab* sfc_sens_flux,
                      const amrex::MultiFab* sfc_laten_flux,
                      int surface_k,
                      const SEBSurfaceMaps& surface_maps,
                      const amrex::iMultiFab* land_mask);

    /** @brief The held down fluxes of @p lev (SW_DOWN, LW_DOWN), or nullptr when unset or inactive. Read-only: for output. */
    [[nodiscard]] const amrex::MultiFab* down (int lev) const;

    /** @brief Write the held down fluxes of @p lev when they are set. */
    void write_checkpoint (int lev, const std::string& checkpointname) const;

    /** @brief Read the held down fluxes of @p lev; without the file they stay unset. */
    void read_checkpoint (int lev, const std::string& restart_chkfile,
                          const amrex::Periodicity& period);

private:
    [[nodiscard]] bool held (int lev) const {
        return lev >= 0 && lev < static_cast<int>(m_down.size()) && m_down[lev] != nullptr;
    }

    ForceRestoreLand* m_land = nullptr;
    const RadChoice* m_rad = nullptr;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_down; // SW_dn, LW_dn at the ground
    amrex::Vector<int> m_down_set;                          // 1 once m_down holds an RRTMGP call's values
    amrex::Vector<int> m_pre_done;                          // 1 between fill_forcing and post_dycore of a step
};

#endif
