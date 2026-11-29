#ifndef ERF_RRTMGP_AMREX_LW_LOAD_H
#define ERF_RRTMGP_AMREX_LW_LOAD_H

/**
 * Kokkos-free loading of the tables of the AMReX LW and SW drivers from RRTMGP's
 * netCDF files. It does what RRTMGP's load_and_init with GasOpticsRRTMGPK::load (for
 * an internal- or external-source k-distribution) and load_cld_lutcoeff with
 * CloudOpticsK::load do, with the same arithmetic, so the tables are the same bit
 * for bit.
 */

#include "ERF_RRTMGP_AMReXLWDriver.H"

#include <AMReX_REAL.H>

#include <memory>
#include <string>
#include <vector>

namespace rrtmgp::amrex_port {

/**
 * The LW (lw true) or SW tables from the k-distribution file kdist_file and the
 * cloud-optics lookup table file cloud_file, keeping only the gases of the
 * k-distribution that are in available_gases. The constants of get_col_dry (grav,
 * m_dry, m_h2o, avogad) are left for the caller to set. The ice roughness is 2, as
 * ERF's cloud optics sets.
 */
std::unique_ptr<RadTables<amrex::Real>>
load_tables (std::string const& kdist_file, std::string const& cloud_file,
             std::vector<std::string> const& available_gases, bool lw);

/**
 * The names of the tables in which a and b differ, in shape or in any bit; empty if
 * they are the same
 */
std::vector<std::string>
diff_tables (RadTables<amrex::Real> const& a, RadTables<amrex::Real> const& b);

} // namespace rrtmgp::amrex_port
#endif
