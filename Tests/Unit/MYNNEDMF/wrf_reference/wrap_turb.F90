! bind(C) wrappers for boulac_length, mym_length, mym_initialize, mym_turbulence
module mynn_wrap_turb
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains

  subroutine f_boulac_length(nz, zw, dz, qtke, theta, lb1, lb2) bind(C, name="f_boulac_length")
    integer(c_int), value :: nz
    real(c_double), dimension(nz+1) :: zw
    real(c_double), dimension(nz) :: dz, qtke, theta, lb1, lb2
    call boulac_length(1, nz, zw, dz, qtke, theta, lb1, lb2)
  end subroutine

  subroutine f_mym_length(nz, xland, dz, dx, zw, rmo, flt, fltv, flq, vt, vq, u1, v1, qke, &
                          dtv, el, zi, theta, qkw, psig_bl, cldfra, mixlength, edmf_w1, edmf_a1) &
                          bind(C, name="f_mym_length")
    integer(c_int), value :: nz, mixlength
    real(c_double), value :: xland, dx, rmo, flt, fltv, flq, zi, psig_bl
    real(c_double), dimension(nz+1) :: zw
    real(c_double), dimension(nz) :: dz, vt, vq, u1, v1, qke, dtv, el, theta, qkw, cldfra, &
                                     edmf_w1, edmf_a1
    call mym_length(1, nz, xland, dz, dx, zw, rmo, flt, fltv, flq, vt, vq, u1, v1, qke, &
                    dtv, el, zi, theta, qkw, psig_bl, cldfra, mixlength, edmf_w1, edmf_a1)
  end subroutine

  subroutine f_mym_initialize(nz, xland, dz, dx, zw, u, v, thl, qw, zi, theta, thetav, sh, sm, &
                              ust, rmo, el, qke, tsq, qsq, cov, psig_bl, cldfra, mixlength, &
                              edmf_w1, edmf_a1, init_qke, spp_pbl, rstoch) &
                              bind(C, name="f_mym_initialize")
    integer(c_int), value :: nz, mixlength, init_qke, spp_pbl
    real(c_double), value :: xland, dx, zi, ust, rmo, psig_bl
    real(c_double), dimension(nz+1) :: zw
    real(c_double), dimension(nz) :: dz, u, v, thl, qw, theta, thetav, sh, sm, el, qke, &
                                     tsq, qsq, cov, cldfra, edmf_w1, edmf_a1, rstoch
    logical :: initq
    initq = (init_qke /= 0)
    call mym_initialize(1, nz, xland, dz, dx, zw, u, v, thl, qw, zi, theta, thetav, sh, sm, &
                        ust, rmo, el, qke, tsq, qsq, cov, psig_bl, cldfra, mixlength, &
                        edmf_w1, edmf_a1, initq, spp_pbl, rstoch)
  end subroutine

  subroutine f_mym_turbulence(nz, xland, closure, dz, dx, zw, u, v, thl, thetav, ql, qw, &
                              qke, tsq, qsq, cov, vt, vq, rmo, flt, fltv, flq, zi, theta, &
                              sh, sm, el, dfm, dfh, dfq, tcd, qcd, pdk, pdt, pdq, pdc, &
                              qwt1d, qshear1d, qbuoy1d, qdiss1d, tke_budget, &
                              psig_bl, psig_shcu, cldfra, mixlength, edmf_w1, edmf_a1, &
                              tkeprodtd, spp_pbl, rstoch) bind(C, name="f_mym_turbulence")
    integer(c_int), value :: nz, tke_budget, mixlength, spp_pbl
    real(c_double), value :: xland, closure, dx, rmo, flt, fltv, flq, zi, psig_bl, psig_shcu
    real(c_double), dimension(nz+1) :: zw
    real(c_double), dimension(nz) :: dz, u, v, thl, thetav, ql, qw, qke, tsq, qsq, cov, vt, vq, &
                                     theta, sh, sm, el, dfm, dfh, dfq, tcd, qcd, pdk, pdt, pdq, pdc, &
                                     qwt1d, qshear1d, qbuoy1d, qdiss1d, cldfra, edmf_w1, edmf_a1, &
                                     tkeprodtd, rstoch
    call mym_turbulence(1, nz, xland, closure, dz, dx, zw, u, v, thl, thetav, ql, qw, &
                        qke, tsq, qsq, cov, vt, vq, rmo, flt, fltv, flq, zi, theta, &
                        sh, sm, el, dfm, dfh, dfq, tcd, qcd, pdk, pdt, pdq, pdc, &
                        qwt1d, qshear1d, qbuoy1d, qdiss1d, tke_budget, &
                        psig_bl, psig_shcu, cldfra, mixlength, edmf_w1, edmf_a1, &
                        tkeprodtd, spp_pbl, rstoch)
  end subroutine

end module mynn_wrap_turb
