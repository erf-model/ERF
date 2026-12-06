! bind(C) wrapper around WRF v4.6.1 mynn_bl_driver for a single column (i = 1, kts = 1,
! kte = nz).  Profiles are packed in arrays of nz values; flags/options as C ints.
module mynn_wrap_driver
  use iso_c_binding
  use module_bl_mynn
  implicit none
contains

  subroutine f_mynn_driver(nz, initflag, delt, dx, xland, ust, hfx, qfx, ts, ps, wspd, uoce, voce, &
       dz, u, v, w, th, sqv, sqc, sqi, sqs, qnc, qni, qnwfa, qnifa, qnbca, ozone, p, exner, rho, tk, &
       qke, tsq, qsq, cov, el, sh, sm, qc_bl, qi_bl, cldfra_bl, rmol, pblh, kpbl, &
       exch_m, exch_h, du, dv, dth, dqv, dqc, dqi, dqs, dqnc, dqni, dqnwfa, dqnifa, dqnbca, dozone, &
       edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, sub_thl, sub_sqv, det_thl, det_sqv, &
       maxwidth, maxmf, ztop, ktop, iopt, closure, iflag, rth) bind(C, name="f_mynn_driver")
    integer(c_int), value :: nz, initflag
    real(c_double), value :: delt, dx, xland, ust, hfx, qfx, ts, ps, wspd, uoce, voce, closure
    real(c_double), dimension(1,nz) :: dz, u, v, w, th, sqv, sqc, sqi, sqs, qnc, qni, &
         qnwfa, qnifa, qnbca, ozone, p, exner, rho, tk
    real(c_double), dimension(1,nz) :: qke, tsq, qsq, cov, el, sh, sm, qc_bl, qi_bl, cldfra_bl
    real(c_double) :: rmol, pblh
    integer(c_int) :: kpbl
    real(c_double), dimension(1,nz) :: exch_m, exch_h, du, dv, dth, dqv, dqc, dqi, dqs, &
         dqnc, dqni, dqnwfa, dqnifa, dqnbca, dozone
    real(c_double), dimension(1,nz) :: edmf_a, edmf_w, edmf_qt, edmf_thl, edmf_ent, edmf_qc, &
         sub_thl, sub_sqv, det_thl, det_sqv
    real(c_double) :: maxwidth, maxmf, ztop
    integer(c_int) :: ktop
    integer(c_int), dimension(10) :: iopt  ! cloudpdf, mixlength, icloud_bl, edmf, edmf_mom,
                                           ! edmf_tke, mixscalars, cloudmix, mixqt, tke_budget
    integer(c_int), dimension(9) :: iflag  ! qc, qi, qnc, qni, qs, qnwfa, qnifa, qnbca, ozone
    real(c_double), dimension(1,nz) :: rth  ! radiative theta tendency (K/s), for top-down mixing

    real(kind_phys), dimension(1) :: a_dx, a_xland, a_ust, a_hfx, a_qfx, a_ts, a_ps, a_wspd, &
         a_uoce, a_voce, a_znt, a_ch, a_qsfc, a_rmol, a_pblh, a_maxwidth, a_maxmf, a_ztop
    integer, dimension(1) :: a_kpbl, a_ktop
    real(kind_phys), dimension(1,nz) :: qke_adv, rthraten, pattern, dqke, qwt, qshear, qbuoy, qdiss
    real(kind_phys), dimension(1,nz,1) :: chem3d
    real(kind_phys), dimension(1,1) :: vdep
    real(kind_phys), dimension(1) :: frp, emis

    a_dx = dx; a_xland = xland; a_ust = ust; a_hfx = hfx; a_qfx = qfx; a_ts = ts; a_ps = ps
    a_wspd = wspd; a_uoce = uoce; a_voce = voce; a_znt = 0.1; a_ch = 0.; a_qsfc = 0.
    a_rmol = rmol; a_pblh = pblh; a_kpbl = kpbl
    qke_adv = qke; rthraten = rth; pattern = 0.; dqke = 0.; qwt = 0.; qshear = 0.; qbuoy = 0.
    qdiss = 0.; chem3d = 0.; vdep = 0.; frp = 0.; emis = 0.

    call mynn_bl_driver( &
         initflag=initflag, restart=.false., cycling=.false., &
         delt=delt, dz=dz, dx=a_dx, znt=a_znt, &
         u=u, v=v, w=w, th=th, sqv3d=sqv, sqc3d=sqc, sqi3d=sqi, sqs3d=sqs, qnc=qnc, qni=qni, &
         qnwfa=qnwfa, qnifa=qnifa, qnbca=qnbca, ozone=ozone, &
         p=p, exner=exner, rho=rho, t3d=tk, &
         xland=a_xland, ts=a_ts, qsfc=a_qsfc, ps=a_ps, &
         ust=a_ust, ch=a_ch, hfx=a_hfx, qfx=a_qfx, rmol=a_rmol, wspd=a_wspd, &
         uoce=a_uoce, voce=a_voce, qke=qke, qke_adv=qke_adv, sh3d=sh, sm3d=sm, &
         nchem=1, kdvel=1, ndvel=1, chem3d=chem3d, vdep=vdep, frp=frp, emis_ant_no=emis, &
         mix_chem=.false., enh_mix=.false., rrfs_sd=.false., smoke_dbg=.false., &
         tsq=tsq, qsq=qsq, cov=cov, &
         rublten=du, rvblten=dv, rthblten=dth, rqvblten=dqv, rqcblten=dqc, rqiblten=dqi, &
         rqncblten=dqnc, rqniblten=dqni, rqsblten=dqs, rqnwfablten=dqnwfa, rqnifablten=dqnifa, &
         rqnbcablten=dqnbca, dozone=dozone, exch_h=exch_h, exch_m=exch_m, &
         pblh=a_pblh, kpbl=a_kpbl, el_pbl=el, &
         dqke=dqke, qwt=qwt, qshear=qshear, qbuoy=qbuoy, qdiss=qdiss, &
         qc_bl=qc_bl, qi_bl=qi_bl, cldfra_bl=cldfra_bl, &
         bl_mynn_tkeadvect=.false., tke_budget=iopt(10), bl_mynn_cloudpdf=iopt(1), &
         bl_mynn_mixlength=iopt(2), icloud_bl=iopt(3), closure=closure, &
         bl_mynn_edmf=iopt(4), bl_mynn_edmf_mom=iopt(5), bl_mynn_edmf_tke=iopt(6), &
         bl_mynn_mixscalars=iopt(7), bl_mynn_output=1, bl_mynn_cloudmix=iopt(8), &
         bl_mynn_mixqt=iopt(9), &
         edmf_a=edmf_a, edmf_w=edmf_w, edmf_qt=edmf_qt, edmf_thl=edmf_thl, edmf_ent=edmf_ent, &
         edmf_qc=edmf_qc, sub_thl3d=sub_thl, sub_sqv3d=sub_sqv, det_thl3d=det_thl, det_sqv3d=det_sqv, &
         maxwidth=a_maxwidth, maxmf=a_maxmf, ztop_plume=a_ztop, ktop_plume=a_ktop, &
         spp_pbl=0, pattern_spp_pbl=pattern, rthraten=rthraten, &
         flag_qc=(iflag(1)/=0), flag_qi=(iflag(2)/=0), flag_qnc=(iflag(3)/=0), &
         flag_qni=(iflag(4)/=0), flag_qs=(iflag(5)/=0), flag_qnwfa=(iflag(6)/=0), &
         flag_qnifa=(iflag(7)/=0), flag_qnbca=(iflag(8)/=0), flag_ozone=(iflag(9)/=0), &
         ids=1, ide=1, jds=1, jde=1, kds=1, kde=nz, &
         ims=1, ime=1, jms=1, jme=1, kms=1, kme=nz, &
         its=1, ite=1, jts=1, jte=1, kts=1, kte=nz)

    rmol = a_rmol(1); pblh = a_pblh(1); kpbl = a_kpbl(1)
    maxwidth = a_maxwidth(1); maxmf = a_maxmf(1); ztop = a_ztop(1); ktop = a_ktop(1)
  end subroutine

end module mynn_wrap_driver
