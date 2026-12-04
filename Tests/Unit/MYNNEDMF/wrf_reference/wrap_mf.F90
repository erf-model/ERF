! bind(C) wrapper around WRF v4.6.1 DMP_mf.  Columns are packed in col(nz+1, ncol):
!  inputs   1 zw 2 dz 3 p 4 rho 5 u 6 v 7 w 8 th 9 thl 10 thv 11 tk 12 qt 13 qv 14 qc
!          15 qke 16 qnc 17 qni 18 qnwfa 19 qnifa 20 qnbca 21 exner 22 rstoch
!  inout   23 vt 24 vq 25 qc_bl 26 cldfra_bl
!  outputs 27-32 edmf_a w qt thl ent qc
!          33-45 s_aw thl qt qv qc u v qke qnc qni qnwfa qnifa qnbca  (nz+1 values)
!          46-49 sub_thl sqv u v   50-54 det_thl sqv sqc u v
! scalars sc: 1 dt 2 ust 3 flt 4 fltv 5 flq 6 flqv 7 pblh 8 dx 9 landsea 10 ts 11 psig_shcu
!         out: 12 maxwidth 13 maxmf 14 ztop ; iopt: mom tke scalar kpbl ; ktop out
module mynn_wrap_mf
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains
  subroutine f_dmp_mf(nz, col, sc, iopt, ktop) bind(C, name="f_dmp_mf")
    integer(c_int), value :: nz
    real(c_double) :: col(nz+1, 54), sc(14)
    integer(c_int) :: iopt(4), ktop
    real(kind_phys) :: chem1(nz, 1), s_awchem(nz+1, 0)
    real(kind_phys), dimension(nz) :: qc_old, cf_old, vt, vq, qcbl, cfbl, rst, sgm
    real(kind_phys), dimension(nz+1) :: zw
    real(kind_phys), dimension(nz+1, 13) :: saw
    integer :: kt
    chem1 = 0.; sgm = 0.
    zw = col(1:nz+1, 1)
    vt = col(1:nz, 23); vq = col(1:nz, 24); qcbl = col(1:nz, 25); cfbl = col(1:nz, 26)
    qc_old = qcbl; cf_old = cfbl
    rst = col(1:nz, 22)
    saw = 0.
    call DMP_mf(1, nz, sc(1), zw, col(1:nz,2), col(1:nz,3), col(1:nz,4), &
         iopt(1), iopt(2), iopt(3), &
         col(1:nz,5), col(1:nz,6), col(1:nz,7), col(1:nz,8), col(1:nz,9), col(1:nz,10), col(1:nz,11), &
         col(1:nz,12), col(1:nz,13), col(1:nz,14), col(1:nz,15), &
         col(1:nz,16), col(1:nz,17), col(1:nz,18), col(1:nz,19), col(1:nz,20), &
         col(1:nz,21), vt, vq, sgm, &
         sc(2), sc(3), sc(4), sc(5), sc(6), &
         sc(7), iopt(4), sc(8), sc(9), sc(10), &
         col(1:nz,27), col(1:nz,28), col(1:nz,29), col(1:nz,30), col(1:nz,31), col(1:nz,32), &
         saw(:,1), saw(:,2), saw(:,3), saw(:,4), saw(:,5), saw(:,6), saw(:,7), saw(:,8), &
         saw(:,9), saw(:,10), saw(:,11), saw(:,12), saw(:,13), &
         col(1:nz,46), col(1:nz,47), col(1:nz,48), col(1:nz,49), &
         col(1:nz,50), col(1:nz,51), col(1:nz,52), col(1:nz,53), col(1:nz,54), &
         0, chem1, s_awchem, .false., &
         qcbl, cfbl, qc_old, cf_old, &
         .true., .true., .true., .true., .true., .true., .true., &
         sc(11), sc(12), kt, sc(13), sc(14), 0, rst)
    col(1:nz, 23) = vt; col(1:nz, 24) = vq; col(1:nz, 25) = qcbl; col(1:nz, 26) = cfbl
    col(1:nz+1, 33:45) = saw
    ktop = kt
  end subroutine
end module mynn_wrap_mf
