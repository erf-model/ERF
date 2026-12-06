/**
 * \file ERF_Plotfile2DCloudyPBL.H
 */
#ifndef ERF_PLOTFILE2DCLOUDYPBL_H_
#define ERF_PLOTFILE2DCLOUDYPBL_H_

#include <string>

#include <AMReX_MultiFab.H>
#include "ERF_DataStruct.H"
#include "ERF_NumericalConstants.H"

namespace plotfile2d {

// Configurable thresholds and vertical search bounds for the cloudy-BL 2D
// height diagnostics: z_inv_thetal, pblh_tke, cloud_top_height, and
// cloud_base_height. All reported heights are meters above local ground (AGL).
struct CloudyPBLParameters
{
    amrex::Real inv_min_z         = amrex::Real(50.0);
    amrex::Real inv_max_z         = amrex::Real(5000.0);
    amrex::Real inv_min_grad      = amrex::Real(0.0);
    amrex::Real tke_threshold     = amrex::Real(0.05);
    amrex::Real tke_max_z         = amrex::Real(5000.0);
    amrex::Real cloud_q_threshold = amrex::Real(1.0e-5);
};

//! Value written when a cloudy-PBL diagnostic is absent, clear-sky, or invalid
constexpr amrex::Real cloudy_pbl_missing = amrex::Real(-999.0);

std::string
cloudy_pbl_parameter_error (const CloudyPBLParameters& parameters);

// Reads and validates erf.plot2d.cloudy_pbl.*, aborting on an invalid value.
CloudyPBLParameters parse_cloudy_pbl_parameters ();

// Prints the resolved settings as one "Plot2D cloudy PBL:" line.
void print_cloudy_pbl_parameters (const CloudyPBLParameters& parameters);

// TKE-threshold PBL height requires an active TKE closure on at least one level.
bool pblh_tke_available (const SolverChoice& solver_choice) noexcept;

// Cloud base/top heights require at least one cloud condensate species (qc or qi).
bool cloud_heights_available (const MoistureComponentIndices& indices) noexcept;

// dst is the collapsed 2D slab of cons with matching box ordering and mapping.
// Explicit destination components may be -1 for unrequested outputs.
// Requires every box at this level to span klo..khi in z.
void fill_cloudy_pbl (amrex::MultiFab& dst,
                      int z_inv_thetal_comp,
                      int pblh_tke_comp,
                      int cloud_top_comp,
                      int cloud_base_comp,
                      const amrex::MultiFab& cons,
                      const amrex::MultiFab& z_phys_nd,
                      const amrex::MultiFab& z_sfc_nd,
                      const MoistureComponentIndices& indices,
                      const CloudyPBLParameters& parameters,
                      int klo,
                      int khi,
                      const amrex::MultiFab* p_hse = nullptr);

} // namespace plotfile2d
#endif
