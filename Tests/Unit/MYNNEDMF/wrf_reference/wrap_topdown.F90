! bind(C) wrapper around WRF v4.6.1 topdown_cloudrad for one column (kts = 1, kte = nz);
! kpbl is WRF's 1-based index
module mynn_wrap_topdown
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains
  subroutine f_topdown_cloudrad(nz, dz1, zw, fltv, xland, kpbl, pblh, sqc, sqi, sqw, thl, th1, &
       ex1, p1, rho1, thetav, cldfra, rthraten, maxkh, khtopdown, tkeprodtd) bind(C, name="f_topdown_cloudrad")
    integer(c_int), value :: nz, kpbl
    real(c_double), value :: fltv, xland, pblh
    real(c_double), dimension(nz) :: dz1, sqc, sqi, sqw, thl, th1, ex1, p1, rho1, thetav, cldfra, rthraten
    real(c_double), dimension(nz+1) :: zw
    real(c_double) :: maxkh
    real(c_double), dimension(nz) :: khtopdown, tkeprodtd
    call topdown_cloudrad(1, nz, dz1, zw, fltv, xland, kpbl, pblh, sqc, sqi, sqw, thl, th1, &
         ex1, p1, rho1, thetav, cldfra, rthraten, maxkh, khtopdown, tkeprodtd)
  end subroutine
end module mynn_wrap_topdown
