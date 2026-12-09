! bind(C) wrapper for mynn_tendencies (WRF v4.6.1).  Cell arrays nz, face arrays nz+1.
! Profiles packed: prof(nz, NPROF) in the order listed below; mass flux faces
! mff(nz+1, 19); mass-flux cell terms mfc(nz, 9); outputs tend(nz, 13).
module mynn_wrap_tend
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains

  subroutine f_mynn_tendencies(nz, delt, prof, sfcv, mff, mfc, iflag, iopt, tend) &
       bind(C, name="f_mynn_tendencies")
    integer(c_int), value :: nz
    real(c_double), value :: delt
    ! prof columns: 1 dz 2 rho 3 p 4 exner 5 u 6 v 7 th 8 tk 9 qv 10 qc 11 qi 12 qs
    ! 13 qnc 14 qni 15 thl(inout) 16 sqv 17 sqc 18 sqi 19 sqs 20 sqw 21 qnwfa 22 qnifa
    ! 23 qnbca 24 ozone 25 tsq 26 qsq 27 cov 28 tcd 29 qcd 30 dfm 31 dfh 32 dfq
    ! 33 diss_heat 34 cldfra_bl
    real(c_double), dimension(nz, 34) :: prof
    ! sfcv: psfc ust flt flq flqv flqc wspd uoce voce
    real(c_double), dimension(9) :: sfcv
    ! mff: s_aw s_awthl s_awqt s_awqv s_awqc s_awu s_awv s_awqnc s_awqni s_awqnwfa
    ! s_awqnifa s_awqnbca sd_aw sd_awthl sd_awqt sd_awqv sd_awqc sd_awu sd_awv
    real(c_double), dimension(nz+1, 19) :: mff
    ! mfc: sub_thl sub_sqv sub_u sub_v det_thl det_sqv det_sqc det_u det_v
    real(c_double), dimension(nz, 9) :: mfc
    ! iflag: qc qi qnc qni qs qnwfa qnifa qnbca ozone
    integer(c_int), dimension(9) :: iflag
    ! iopt: cloudmix mixqt edmf edmf_mom mixscalars
    integer(c_int), dimension(5) :: iopt
    ! tend: du dv dth dqv dqc dqi dqs dqnc dqni dqnwfa dqnifa dqnbca dozone
    real(c_double), dimension(nz, 13) :: tend
    logical :: fl(9)
    integer :: n
    do n = 1, 9
       fl(n) = iflag(n) /= 0
    enddo
    tend = 0.
    call mynn_tendencies(1, nz, 1, delt, prof(:,1), prof(:,2), &
         prof(:,5), prof(:,6), prof(:,7), prof(:,8), prof(:,9), prof(:,10), prof(:,11), &
         prof(:,12), prof(:,13), prof(:,14), &
         sfcv(1), prof(:,3), prof(:,4), &
         prof(:,15), prof(:,16), prof(:,17), prof(:,18), prof(:,19), prof(:,20), &
         prof(:,21), prof(:,22), prof(:,23), prof(:,24), &
         sfcv(2), sfcv(3), sfcv(4), sfcv(5), sfcv(6), sfcv(7), &
         sfcv(8), sfcv(9), &
         prof(:,25), prof(:,26), prof(:,27), &
         prof(:,28), prof(:,29), &
         prof(:,30), prof(:,31), prof(:,32), &
         tend(:,1), tend(:,2), tend(:,3), tend(:,4), tend(:,5), tend(:,6), tend(:,7), &
         tend(:,8), tend(:,9), tend(:,10), tend(:,11), tend(:,12), tend(:,13), &
         prof(:,33), &
         mff(:,1), mff(:,2), mff(:,3), mff(:,4), mff(:,5), &
         mff(:,6), mff(:,7), &
         mff(:,8), mff(:,9), &
         mff(:,10), mff(:,11), mff(:,12), &
         mff(:,13), mff(:,14), mff(:,15), mff(:,16), &
         mff(:,17), mff(:,18), mff(:,19), &
         mfc(:,1), mfc(:,2), mfc(:,3), mfc(:,4), &
         mfc(:,5), mfc(:,6), mfc(:,7), mfc(:,8), mfc(:,9), &
         fl(1), fl(2), fl(3), fl(4), fl(5), fl(6), fl(7), fl(8), fl(9), &
         prof(:,34), &
         iopt(1), iopt(2), iopt(3), iopt(4), iopt(5))
  end subroutine

  subroutine f_moisture_check(nz, delt, dp, exner, qv, qc, qi, qs, th, &
       dqv, dqc, dqi, dqs, dth) bind(C, name="f_moisture_check")
    integer(c_int), value :: nz
    real(c_double), value :: delt
    real(c_double), dimension(nz) :: dp, exner, qv, qc, qi, qs, th, dqv, dqc, dqi, dqs, dth
    call moisture_check(nz, delt, dp, exner, qv, qc, qi, qs, th, dqv, dqc, dqi, dqs, dth)
  end subroutine

end module mynn_wrap_tend
