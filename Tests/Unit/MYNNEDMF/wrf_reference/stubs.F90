! Stand-ins for the WRF/CCPP modules module_bl_mynn_common needs (values from
! WRF v4.6.1 share/module_model_constants.F). Built with -fdefault-real-8.
module ccpp_kind_types
  implicit none
  integer, parameter :: kind_phys = kind(1.0)
end module ccpp_kind_types

module module_model_constants
  implicit none
  real, parameter :: g = 9.81, r_d = 287., cp = 7.*r_d/2., r_v = 461.6
  real, parameter :: cpv = 4.*r_v, cliq = 4190., cice = 2106., rcp = r_d/cp
  real, parameter :: p1000mb = 100000., rvovrd = r_v/r_d
  real, parameter :: xls = 2.85e6, xlv = 2.5e6, xlf = 3.50e5
  real, parameter :: svp1 = 0.6112, svp2 = 17.67, svp3 = 29.65, svpt0 = 273.15
  real, parameter :: ep_2 = r_d/r_v, karman = 0.4, p608 = rvovrd - 1.
end module module_model_constants
