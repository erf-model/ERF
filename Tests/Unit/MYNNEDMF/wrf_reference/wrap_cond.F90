module mynn_wrap_cond
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains
  subroutine f_mym_condensation(nz, dx, dz, zw, xland, thl, qw, qv, qc, qi, qs, p, exner, &
       tsq, qsq, cov, sh, el, cloudpdf, qc_bl1d, qi_bl1d, cldfra_bl1d, pblh1, hfx1, &
       vt, vq, th, sgm, rmo, spp_pbl, rstoch_col) bind(C, name="f_mym_condensation")
    integer(c_int), value :: nz, cloudpdf, spp_pbl
    real(c_double), value :: dx, xland, pblh1, hfx1, rmo
    real(c_double), dimension(nz) :: dz, thl, qw, qv, qc, qi, qs, p, exner, tsq, qsq, cov, &
         sh, el, qc_bl1d, qi_bl1d, cldfra_bl1d, vt, vq, th, sgm, rstoch_col
    real(c_double), dimension(nz+1) :: zw
    call mym_condensation(1, nz, dx, dz, zw, xland, thl, qw, qv, qc, qi, qs, p, exner, &
         tsq, qsq, cov, sh, el, cloudpdf, qc_bl1d, qi_bl1d, cldfra_bl1d, pblh1, hfx1, &
         vt, vq, th, sgm, rmo, spp_pbl, rstoch_col)
  end subroutine
end module mynn_wrap_cond
