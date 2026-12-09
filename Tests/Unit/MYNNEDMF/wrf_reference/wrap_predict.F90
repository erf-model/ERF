module mynn_wrap_predict
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains
  subroutine f_mym_predict(nz, closure, delt, dz, ust, flt, flq, pmz, phh, el, dfq, rho, &
                           pdk, pdt, pdq, pdc, qke, tsq, qsq, cov, s_aw, s_awqke, edmf_tke, &
                           qwt, qdiss, tke_budget) bind(C, name="f_mym_predict")
    integer(c_int), value :: nz, edmf_tke, tke_budget
    real(c_double), value :: closure, delt, ust, flt, flq, pmz, phh
    real(c_double), dimension(nz) :: dz, el, dfq, rho, pdk, pdt, pdq, pdc, qke, tsq, qsq, cov, qwt, qdiss
    real(c_double), dimension(nz+1) :: s_aw, s_awqke
    call mym_predict(1, nz, closure, delt, dz, ust, flt, flq, pmz, phh, el, dfq, rho, &
                     pdk, pdt, pdq, pdc, qke, tsq, qsq, cov, s_aw, s_awqke, edmf_tke, &
                     qwt, qdiss, tke_budget)
  end subroutine
end module mynn_wrap_predict
