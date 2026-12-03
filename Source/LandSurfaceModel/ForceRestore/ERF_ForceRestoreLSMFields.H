#ifndef ERF_FORCE_RESTORE_LSM_FIELDS_H_
#define ERF_FORCE_RESTORE_LSM_FIELDS_H_

#include <string>

#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include <ERF_LandSurface.H>
#include <ERF_SEBTurbulentFlux.H>

/**
 * @file ERF_ForceRestoreLSMFields.H
 * @brief The land-surface model's fields as the force-restore balance and the two-stream
 * sweep read them: by name, per level, nullptr when the model has none.
 */
namespace force_restore_lsm {

// The LSM field of the given name on this level, or nullptr when the LSM has
// none.
inline const amrex::MultiFab* field (LandSurface& lsm, int lev, const char* field_name)
{
    std::string varname(field_name);
    const int lsm_idx = lsm.Get_DataIdx(lev, varname);
    return (lsm_idx >= 0) ? lsm.Get_Data_Ptr(lev, lsm_idx) : nullptr;
}

inline bool has_field (LandSurface& lsm, int lev, const char* field_name)
{
    return field(lsm, lev, field_name) != nullptr;
}

// Fill a 2D surface-energy-balance field from the LSM field of the given
// name, scaled by `scale` (Noah-MP's fira is positive upward, the SEB wants
// absorbed fluxes positive), plus an optional second field added on top
// (Noah-MP splits absorbed shortwave into sav and sag). Cell by cell: where the
// LSM holds no valid value -- the lsm_undefined placeholder Noah-MP leaves over
// water and sea ice, and everywhere before its first step -- and where the LSM
// does not expose the field at all, the scalar default stands.
inline void fill_or_copy (
    amrex::MultiFab* seb_mf,
    LandSurface& lsm,
    int lev,
    const char* field_name,
    amrex::Real fallback_value,
    amrex::Real scale = 1.0,
    const char* add_field_name = nullptr)
{
    if (seb_mf == nullptr) {
        return;
    }
    const amrex::MultiFab* f = field(lsm, lev, field_name);
    const amrex::MultiFab* add_field = (add_field_name != nullptr)
                                     ? field(lsm, lev, add_field_name) : nullptr;
    fill_seb_field_from_land_surface(*seb_mf, f, fallback_value, scale, add_field);
}

// The land-surface model's broadband shortwave albedo. The two-stream model has one
// shortwave band, so it takes Noah-MP's total surface albedo (ALBEDO = reflected over
// incident shortwave), which makes the shortwave it reflects at the ground the shortwave
// Noah-MP reflects. sfc_alb_dir_vis, the visible direct-beam albedo, is one of RRTMGP's
// four bands and can be several times smaller than the broadband value over vegetation.
constexpr const char* broadband_albedo_name = "albedo";

} // namespace force_restore_lsm

#endif // ERF_FORCE_RESTORE_LSM_FIELDS_H_
