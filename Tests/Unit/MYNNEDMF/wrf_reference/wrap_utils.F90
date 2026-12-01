! bind(C) wrappers around WRF v4.6.1 module_bl_mynn routines, one column of nz cells
! (Fortran kts = 1, kte = nz).  Face arrays such as zw have nz+1 values.
module mynn_wrap_utils
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains

  real(c_double) function f_esat_blend(t) bind(C, name="f_esat_blend")
    real(c_double), value :: t
    f_esat_blend = esat_blend(t)
  end function

  real(c_double) function f_qsat_blend(t, p) bind(C, name="f_qsat_blend")
    real(c_double), value :: t, p
    f_qsat_blend = qsat_blend(t, p)
  end function

  real(c_double) function f_xl_blend(t) bind(C, name="f_xl_blend")
    real(c_double), value :: t
    f_xl_blend = xl_blend(t)
  end function

  real(c_double) function f_phim(z) bind(C, name="f_phim")
    real(c_double), value :: z
    f_phim = phim(z)
  end function

  real(c_double) function f_phih(z) bind(C, name="f_phih")
    real(c_double), value :: z
    f_phih = phih(z)
  end function

  subroutine f_condensation_edmf(qt, thl, p, zagl, thv, qc) bind(C, name="f_condensation_edmf")
    real(c_double), value :: qt, thl, p, zagl
    real(c_double) :: thv, qc
    call condensation_edmf(qt, thl, p, zagl, thv, qc)
  end subroutine

  subroutine f_scale_aware(dx, pbl1, psig_bl, psig_shcu) bind(C, name="f_scale_aware")
    real(c_double), value :: dx, pbl1
    real(c_double) :: psig_bl, psig_shcu
    call scale_aware(dx, pbl1, psig_bl, psig_shcu)
  end subroutine

  subroutine f_tridiag2(n, a, b, c, d, x) bind(C, name="f_tridiag2")
    integer(c_int), value :: n
    real(c_double), dimension(n) :: a, b, c, d, x
    call tridiag2(n, a, b, c, d, x)
  end subroutine

  subroutine f_get_pblh(nz, zi, thetav, qke, zw, dz, landsea, kzi) bind(C, name="f_get_pblh")
    integer(c_int), value :: nz
    real(c_double) :: zi
    real(c_double), value :: landsea
    real(c_double), dimension(nz) :: thetav, qke, dz
    real(c_double), dimension(nz+1) :: zw
    integer(c_int) :: kzi
    integer :: kzi_f
    call get_pblh(1, nz, zi, thetav, qke, zw, dz, landsea, kzi_f)
    kzi = kzi_f
  end subroutine

  subroutine f_mym_level2(nz, dz, u, v, thl, thetav, qw, ql, vt, vq, &
                          dtl, dqw, dtv, gm, gh, sm, sh) bind(C, name="f_mym_level2")
    integer(c_int), value :: nz
    real(c_double), dimension(nz) :: dz, u, v, thl, thetav, qw, ql, vt, vq
    real(c_double), dimension(nz) :: dtl, dqw, dtv, gm, gh, sm, sh
    call mym_level2(1, nz, dz, u, v, thl, thetav, qw, ql, vt, vq, &
                    dtl, dqw, dtv, gm, gh, sm, sh)
  end subroutine

end module mynn_wrap_utils
