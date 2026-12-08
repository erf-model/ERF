/**
 * ERF coupling of the native MYNN-EDMF scheme (erf.mynnedmf.coupling):
 *
 *  - "diffusivity" (stage 1): the scheme diagnoses the vertical eddy diffusivities and the
 *    master length scale, and ERF mixes with them (vertical diffusion of momentum, theta,
 *    moisture and TKE; TKE production and dissipation from ComputeQKESourceTerms).  The
 *    mass flux shapes the diffusivities through the plume statistics in mym_length only.
 *
 *  - "tendency" (stage 2): once per step, before the dycore, the scheme's own implicit
 *    column solve (mynn_tendencies, mass-flux transport included) and TKE prediction
 *    (mym_predict) update the state, as in WRF; ERF's vertical diffusion, surface fluxes
 *    and TKE sources are off (TurbChoice::pbl_owns_vertical_mixing).
 *
 * The scheme runs column by column (ERF_MYNNEDMFDriver.H): a box is processed in chunks
 * of at most erf.mynnedmf.max_columns_per_chunk columns, each with scratch FArrayBoxes
 * holding the column inputs and the work columns.
 */

#include <AMReX_MultiFab.H>

#include "ERF_SurfaceLayer.H"
#include "ERF_IndexDefines.H"
#include "ERF_EOS.H"
#include "ERF_Constants.H"
#include "ERF_TurbStruct.H"
#include "ERF_PBLModels.H"

#include "ERF_MYNNEDMFDriver.H"
#include "ERF_MYNNEDMFState.H"

#include <cmath>

using namespace amrex;
using namespace mynnedmf;

namespace {

// Components of the column-input scratch box
struct InComp {
    enum { dz = 0, u, v, w, th, tk, p, exner, rho, sqv, sqc, sqi, qke, qnc, qni, rthraten, NumComps };
};

// Components of the exchange-coefficient scratch box
struct ExchComp {
    enum { m = 0, h, q, NumComps };
};

// Components of the tendency scratch box
struct TendComp {
    enum { du = 0, dv, dth, dqv, dqc, dqi, dqnc, dqni, NumComps };
};

/**
 * Run the scheme on every column of cons.  With eddyViscosity the diffusivities and the
 * length scale are written there; with cons_out (tendency coupling) theta, the water
 * species and the TKE of cons_out are updated over dt and the momentum tendencies are
 * returned in du_cc, dv_cc (cell centers).
 */
void
run_columns (Real dt,
             const MultiFab& xvel, const MultiFab& yvel, const MultiFab* zvel,
             const MultiFab& cons_in, MultiFab* eddyViscosity,
             MultiFab* cons_out, MultiFab* du_cc, MultiFab* dv_cc,
             const Geometry& geom, SurfaceLayer& SurfLayer,
             bool use_moisture, int level,
             const MultiFab* z_phys_nd,
             const MoistureComponentIndices& moisture_indices,
             const MultiFab* qheating_rates,
             MYNNEDMFState& mynn)
{
    const bool tendencies = (cons_out != nullptr);
    AMREX_ALWAYS_ASSERT(tendencies ? (du_cc && dv_cc) : (eddyViscosity != nullptr));

    mynn.ensure_storage(cons_in.boxArray(), cons_in.DistributionMap());
    const MYNNOptions opt  = mynn.options();
    MYNNConstants c        = mynn.constants();
    // With ERF's thermodynamics, the surface layer's gradient functions too
    if (c.thermo == MYNNThermo::ERF) { c.sfuns = SurfLayer.similarity_functions(); }

    const Box& domain = geom.Domain();
    const int klo = domain.smallEnd(2);
    const int nz  = domain.length(2);
    // The column routines index up to three cells deep (zw(kte-2) in mym_length)
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nz >= 3, "erf.pbl_type = MYNNEDMF needs at least 3 cells in z");
    const Real dz_uniform = geom.CellSize(2);
    const Real dx_grid = std::sqrt(geom.CellSize(0)*geom.CellSize(1));  // WRF dx
    const bool has_z_nd = (z_phys_nd != nullptr);
    const bool has_w    = (zvel != nullptr);
    // Radiative tendency of theta for top-down mixing: the shortwave and longwave heating
    // rates (theta tendencies, K/s) radiation left in qheating_rates
    const bool has_rad  = (opt.topdown > 0) && (qheating_rates != nullptr);

    // Water species: ERF carries rho*q mixing ratios
    const int iqv = use_moisture ? moisture_indices.qv : MoistureComponentIndices::absent;
    const int iqc = use_moisture ? moisture_indices.qc : MoistureComponentIndices::absent;
    const int iqi = use_moisture ? moisture_indices.qi : MoistureComponentIndices::absent;
    // Number concentrations (rho * number per kg): mixed, plumes included, with
    // bl_mynn_mixscalars, as WRF mixes qnc and qni
    const int inc = use_moisture ? moisture_indices.nc : MoistureComponentIndices::absent;
    const int ini = use_moisture ? moisture_indices.ni : MoistureComponentIndices::absent;
    const bool mix_condensate = opt.cloudmix > 0;
    const bool mix_numbers    = mix_condensate && opt.mixscalars > 0;

    MYNNTendFlags flag;
    flag.qc  = (iqc >= 0);
    flag.qi  = (iqi >= 0);
    flag.qnc = (inc >= 0);
    flag.qni = (ini >= 0);

    // Fields the column solve does not carry but that ERF no longer diffuses vertically with
    // tendency coupling: the passive scalars and the aerosol number, eddy-diffused with K_h
    // (mynn_mix_scalar).  The precipitating species and their numbers are not mixed, as in WRF.
    constexpr int max_tracers = NSCALARS + 1;
    amrex::GpuArray<int, max_tracers> tracer_comp{};
    int ntracer = 0;
    if (tendencies && mynn.mix_tracers()) {
        for (int n = 0; n < NSCALARS; ++n) { tracer_comp[ntracer++] = RhoScalar_comp + n; }
        if (use_moisture && moisture_indices.nn >= 0) { tracer_comp[ntracer++] = moisture_indices.nn; }
    }

    // Surface layer: fluxes, the Obukhov length and the reference-height average of theta
    MultiFab* u_star_mf = SurfLayer.get_u_star(level);
    MultiFab* t_star_mf = SurfLayer.get_t_star(level);
    MultiFab* q_star_mf = SurfLayer.get_q_star(level);
    MultiFab* olen_mf   = SurfLayer.get_olen(level);
    MultiFab* zref_mf   = SurfLayer.get_zref(level);
    const MultiFab* z0_mf       = SurfLayer.get_z0(level);
    const MultiFab* th_mean     = SurfLayer.get_mac_avg(level, 3);
    iMultiFab* lmask_mf         = SurfLayer.get_lmask(level);
    const similarity_funs sfuns = SurfLayer.similarity_functions();
    const bool moist_flux = use_moisture && (q_star_mf != nullptr);

    const int nstep = tendencies ? mynn_column_step_nwork : mynn_column_step_k_only_nwork;
    const int nwork = amrex::max(amrex::max(nstep, mynn_column_init_nwork), 2 + mynn_mix_scalar_nwork);
    const int side  = amrex::max(1, int(std::sqrt(Real(mynn.max_columns_per_chunk()))));

    MultiFab& state_mf  = mynn.state();
    MultiFab& column_mf = mynn.columns();
    MultiFab* diag_mf   = mynn.diagnostics();
    MultiFab& exch_mf   = mynn.vertical_exchange();

    // The column solve's face fluxes exist only with tendency coupling; with diffusivity
    // coupling ERF applies its own diffusion
    if (diag_mf && !tendencies) {
        diag_mf->setVal(Real(-999), DiagComp::uw, DiagComp::wqv - DiagComp::uw + 1);
    }

    // Columns still to be initialized (the first step; outside the old grids after a regrid)
    if (mynn.verbose() > 0) {
        const Real ncol = Real(column_mf.boxArray().numPts());
        const Real ndone = column_mf.sum(ColumnComp::initialized);
        if (ndone < ncol) {
            amrex::Print() << "MYNN-EDMF level " << level << ": initializing "
                           << static_cast<long>(ncol - ndone) << " of " << static_cast<long>(ncol)
                           << " columns" << std::endl;
        }
    }

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(cons_in, TileNoZ()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bx.smallEnd(2) == domain.smallEnd(2) &&
                                         bx.bigEnd(2)   == domain.bigEnd(2),
            "erf.pbl_type = MYNNEDMF needs boxes (and tiles) that span the whole column");

        const Array4<Real const> cons = cons_in.const_array(mfi);
        const Array4<Real const> uarr = xvel.const_array(mfi);
        const Array4<Real const> varr = yvel.const_array(mfi);
        const Array4<Real const> warr = has_w ? zvel->const_array(mfi) : Array4<Real const>{};
        const Array4<Real> K_turb     = eddyViscosity ? eddyViscosity->array(mfi) : Array4<Real>{};
        const Array4<Real> cons_new   = tendencies ? cons_out->array(mfi) : Array4<Real>{};
        const Array4<Real> du_arr     = tendencies ? du_cc->array(mfi) : Array4<Real>{};
        const Array4<Real> dv_arr     = tendencies ? dv_cc->array(mfi) : Array4<Real>{};
        const Array4<Real const> z_nd = has_z_nd ? z_phys_nd->const_array(mfi) : Array4<Real const>{};
        const Array4<Real const> qrad = has_rad ? qheating_rates->const_array(mfi) : Array4<Real const>{};

        const Array4<Real const> ustar = u_star_mf->const_array(mfi);
        const Array4<Real const> tstar = t_star_mf->const_array(mfi);
        const Array4<Real const> qstar = moist_flux ? q_star_mf->const_array(mfi) : Array4<Real const>{};
        const Array4<Real const> olen  = olen_mf->const_array(mfi);
        const Array4<Real const> zref  = zref_mf->const_array(mfi);
        const Array4<Real const> z0    = z0_mf->const_array(mfi);
        const Array4<Real const> thm   = th_mean->const_array(mfi);
        const Array4<int const> lmask  = lmask_mf ? lmask_mf->const_array(mfi) : Array4<int const>{};

        const Array4<Real> st  = state_mf.array(mfi);
        const Array4<Real> col = column_mf.array(mfi);
        const Array4<Real> dg  = diag_mf ? diag_mf->array(mfi) : Array4<Real>{};
        const Array4<Real> kx  = exch_mf.array(mfi);
        const bool with_diag = (diag_mf != nullptr);

        // Chunks of the horizontal plane of this tile
        Box xybx = bx; xybx.setRange(2, klo);
        BoxList chunks(xybx);
        chunks.maxSize(IntVect(AMREX_D_DECL(side, side, 1)));

        for (const Box& cbx : chunks)
        {
            Box cbx3 = cbx; cbx3.setRange(2, klo, nz + 1);   // nz cells and the top face
            Box cells = cbx; cells.setRange(2, klo, nz);

            FArrayBox in_fab(cbx3, InComp::NumComps, The_Async_Arena());
            FArrayBox ex_fab(cbx3, ExchComp::NumComps, The_Async_Arena());
            FArrayBox td_fab(cbx3, tendencies ? int(TendComp::NumComps) : 1, The_Async_Arena());
            FArrayBox wk_fab(cbx3, nwork, The_Async_Arena());
            const Array4<Real> in = in_fab.array();
            const Array4<Real> ex = ex_fab.array();
            const Array4<Real> td = td_fab.array();
            const Array4<Real> wk = wk_fab.array();

            // Column inputs in WRF's conventions
            ParallelFor(cells, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const Real rho = cons(i,j,k,Rho_comp);
                const Real qv  = (iqv >= 0) ? amrex::max(cons(i,j,k,iqv)/rho, Real(0)) : Real(0);
                const Real qc  = (iqc >= 0) ? amrex::max(cons(i,j,k,iqc)/rho, Real(0)) : Real(0);
                const Real qi  = (iqi >= 0) ? amrex::max(cons(i,j,k,iqi)/rho, Real(0)) : Real(0);
                const Real th  = cons(i,j,k,RhoTheta_comp)/rho;
                const Real p   = getPgivenRTh(cons(i,j,k,RhoTheta_comp), qv);
                const Real exner = std::pow(p/p_0, R_d/Cp_d);

                Real dz = dz_uniform;
                if (has_z_nd) {
                    dz = fourth*( (z_nd(i,j,k+1) + z_nd(i+1,j,k+1) + z_nd(i,j+1,k+1) + z_nd(i+1,j+1,k+1))
                                - (z_nd(i,j,k  ) + z_nd(i+1,j,k  ) + z_nd(i,j+1,k  ) + z_nd(i+1,j+1,k  )) );
                }

                in(i,j,k,InComp::dz)    = dz;
                in(i,j,k,InComp::u)     = myhalf*(uarr(i,j,k) + uarr(i+1,j,k));
                in(i,j,k,InComp::v)     = myhalf*(varr(i,j,k) + varr(i,j+1,k));
                // Resolved w reduces the plumes (DMP_mf); not passed in with diffusivity coupling
                in(i,j,k,InComp::w)     = has_w ? myhalf*(warr(i,j,k) + warr(i,j,k+1)) : Real(0);
                in(i,j,k,InComp::th)    = th;
                in(i,j,k,InComp::tk)    = th*exner;
                in(i,j,k,InComp::p)     = p;
                in(i,j,k,InComp::exner) = exner;
                in(i,j,k,InComp::rho)   = rho;
                // Specific contents, as WRF's MYNN wrapper passes them: q/(1 + qv)
                in(i,j,k,InComp::sqv)   = qv/(one + qv);
                in(i,j,k,InComp::sqc)   = qc/(one + qv);
                in(i,j,k,InComp::sqi)   = qi/(one + qv);
                // ERF carries TKE = q^2/2; MYNN's qke is q^2
                in(i,j,k,InComp::qke)   = amrex::max(two*cons(i,j,k,RhoKE_comp)/rho, Real(closure::qkemin));
                // Number concentrations per kg, as WRF passes qnc and qni
                in(i,j,k,InComp::qnc)   = (inc >= 0) ? amrex::max(cons(i,j,k,inc)/rho, Real(0)) : Real(0);
                in(i,j,k,InComp::qni)   = (ini >= 0) ? amrex::max(cons(i,j,k,ini)/rho, Real(0)) : Real(0);
                in(i,j,k,InComp::rthraten) = has_rad ? qrad(i,j,k,0) + qrad(i,j,k,1) : Real(0);
            });

            ParallelFor(cbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                // In, MYNN state, exchange, tendency
                auto icol = [&](int n) { return MYNNCol{&in(i,j,klo,n), in.get_stride<2>()}; };
                auto scol = [&](int n) { return MYNNCol{&st(i,j,klo,n), st.get_stride<2>()}; };
                auto ecol = [&](int n) { return MYNNCol{&ex(i,j,klo,n), ex.get_stride<2>()}; };
                auto tcol = [&](int n) { return MYNNCol{&td(i,j,klo,n), td.get_stride<2>()}; };

                MYNNColumnInput cin;
                cin.dz  = icol(InComp::dz);  cin.u     = icol(InComp::u);     cin.v   = icol(InComp::v);
                cin.w   = icol(InComp::w);   cin.th    = icol(InComp::th);    cin.tk  = icol(InComp::tk);
                cin.p   = icol(InComp::p);   cin.exner = icol(InComp::exner); cin.rho = icol(InComp::rho);
                cin.sqv = icol(InComp::sqv); cin.sqc   = icol(InComp::sqc);   cin.sqi = icol(InComp::sqi);
                cin.qnc = icol(InComp::qnc); cin.qni   = icol(InComp::qni);
                if (has_rad) { cin.rthraten = icol(InComp::rthraten); }

                // Surface forcing from the surface layer's fluxes: hfx and qfx are formed so
                // that the scheme's kinematic fluxes are -u* theta* and -u* q* exactly.
                // (ERF stops at setup when a PBL scheme other than SHOC meets
                // surface_layer.flux_type = custom or rico, whose stars are not
                // similarity scales: see ERF::InitData_post.)
                const Real rho0  = cin.rho(0);
                const Real us    = ustar(i,j,0);
                const Real flt   = -us*tstar(i,j,0);
                const Real flq   = moist_flux ? -us*qstar(i,j,0) : Real(0);
                const Real qv1   = cin.sqv(0)/(one - cin.sqv(0));
                const Real cpm   = c.cp*(one + Real(0.84)*qv1);

                // Surface potential temperature from the surface layer's profile,
                // theta(zref) - theta*/kappa (ln(zref/z0) - psi_h(zref/L)); the plume
                // trigger compares the lowest theta_v with it
                const Real L     = olen(i,j,0);
                const Real zr    = zref(i,j,0);
                const Real zeta  = (std::abs(L) < Real(1.e30)) ? zr/L : Real(0);
                const Real th_s  = thm(i,j,0) - tstar(i,j,0)/KAPPA
                                 * (std::log(zr/z0(i,j,0)) - sfuns.calc_psi_h(zeta));

                cin.dx    = dx_grid;
                cin.xland = (lmask && lmask(i,j,0) == 0) ? Real(2) : Real(1);
                cin.ust   = us;
                cin.hfx   = flt*rho0*cpm;
                cin.qfx   = flq*rho0;
                cin.ts    = th_s*cin.exner(0);
                cin.ps    = cin.p(0) + rho0*c.grav*myhalf*cin.dz(0);
                cin.wspd  = amrex::max(std::sqrt(cin.u(0)*cin.u(0) + cin.v(0)*cin.v(0)), Real(0.1));

                MYNNColumnState cst;
                cst.qke = icol(InComp::qke);

                cst.el = scol(StateComp::el); cst.sh = scol(StateComp::sh); cst.sm = scol(StateComp::sm);
                cst.tsq = scol(StateComp::tsq); cst.qsq = scol(StateComp::qsq); cst.cov = scol(StateComp::cov);
                cst.qc_bl = scol(StateComp::qc_bl); cst.qi_bl = scol(StateComp::qi_bl);
                cst.cldfra_bl = scol(StateComp::cldfra_bl);

                cst.pblh = col(i,j,0,ColumnComp::pblh);
                cst.kpbl = int(col(i,j,0,ColumnComp::kpbl));
                cst.rmol = (std::abs(L) < Real(1.e30)) ? one/L : Real(0);

                MYNNColumnOutput out;
                out.exch_m = ecol(ExchComp::m); out.exch_h = ecol(ExchComp::h); out.exch_q = ecol(ExchComp::q);
                if (tendencies) {
                    out.du  = tcol(TendComp::du);  out.dv  = tcol(TendComp::dv);
                    out.dth = tcol(TendComp::dth); out.dqv = tcol(TendComp::dqv);
                    out.dqc = tcol(TendComp::dqc); out.dqi = tcol(TendComp::dqi);
                    out.dqnc = tcol(TendComp::dqnc); out.dqni = tcol(TendComp::dqni);
                }
                if (with_diag && tendencies) {
                    out.uw   = MYNNCol{&dg(i,j,klo,DiagComp::uw),   dg.get_stride<2>()};
                    out.vw   = MYNNCol{&dg(i,j,klo,DiagComp::vw),   dg.get_stride<2>()};
                    out.wthl = MYNNCol{&dg(i,j,klo,DiagComp::wthl), dg.get_stride<2>()};
                    out.wqv  = MYNNCol{&dg(i,j,klo,DiagComp::wqv),  dg.get_stride<2>()};
                }
                if (with_diag) {
                    out.edmf_a   = MYNNCol{&dg(i,j,klo,DiagComp::edmf_a),   dg.get_stride<2>()};
                    out.edmf_w   = MYNNCol{&dg(i,j,klo,DiagComp::edmf_w),   dg.get_stride<2>()};
                    out.edmf_qt  = MYNNCol{&dg(i,j,klo,DiagComp::edmf_qt),  dg.get_stride<2>()};
                    out.edmf_thl = MYNNCol{&dg(i,j,klo,DiagComp::edmf_thl), dg.get_stride<2>()};
                    out.edmf_qc  = MYNNCol{&dg(i,j,klo,DiagComp::edmf_qc),  dg.get_stride<2>()};
                }

                MYNNWorkspace ws;
                ws.base = &wk(i,j,klo,0); ws.kstride = wk.get_stride<2>(); ws.cstride = wk.get_stride<3>();
                ws.nz = nz; ws.ncol = nwork;

                // A column with no state yet is initialized (WRF's initflag); ERF carries
                // the TKE, so that is not reinitialized (WRF's INITIALIZE_QKE)
                if (col(i,j,0,ColumnComp::initialized) == Real(0)) {
                    mynn_column_init(nz, cin, cst, opt, flag.qi, false, ws, c);
                    col(i,j,0,ColumnComp::initialized) = Real(1);
                }
                mynn_column_step(nz, dt, cin, cst, out, flag, opt, tendencies, ws, c);

                const auto exm = ecol(ExchComp::m), exh = ecol(ExchComp::h), exq = ecol(ExchComp::q);
                for (int kk = 0; kk < nz; ++kk) {
                    // Diffusivities on cells from WRF's face values (face k is below cell k;
                    // face 0 is the surface, whose flux the surface layer supplies): the
                    // mean of the two faces, or the one interior face at the bottom and top
                    Real km, kh, kq;
                    if (kk == 0) {
                        km = exm(1); kh = exh(1); kq = exq(1);
                    } else if (kk == nz-1) {
                        km = exm(nz-1); kh = exh(nz-1); kq = exq(nz-1);
                    } else {
                        km = myhalf*(exm(kk) + exm(kk+1));
                        kh = myhalf*(exh(kk) + exh(kk+1));
                        kq = myhalf*(exq(kk) + exq(kk+1));
                    }
                    const int k = klo + kk;
                    const Real rho = cin.rho(kk);
                    if (K_turb) {
                        K_turb(i,j,k,EddyDiff::Mom_v)   = rho*km;
                        K_turb(i,j,k,EddyDiff::Theta_v) = rho*kh;
                        K_turb(i,j,k,EddyDiff::Q_v)     = rho*kh;
                        K_turb(i,j,k,EddyDiff::Scalar_v) = rho*kh;  // passive scalars
                        // WRF diffuses qke with sqfac*dfq (mym_predict)
                        K_turb(i,j,k,EddyDiff::KE_v)    = rho*closure::sqfac*kq;
                        // el is on faces (el(0) = 0 at the ground), as WRF pairs it with
                        // cell values: the mean of the cell's two faces
                        K_turb(i,j,k,EddyDiff::Turb_lengthscale) =
                            (kk < nz-1) ? myhalf*(cst.el(kk) + cst.el(kk+1)) : cst.el(kk);
                    }
                    kx(i,j,k,0) = rho*km;
                    kx(i,j,k,1) = rho*kh;
                    if (with_diag) {
                        dg(i,j,k,DiagComp::exch_m) = km;
                        dg(i,j,k,DiagComp::exch_h) = kh;
                    }
                    if (tendencies) {
                        // WRF's wrapper: mixing-ratio tendency = specific-content tendency/(1 - sqv)
                        const Real to_mr = one/(one - cin.sqv(kk));
                        cons_new(i,j,k,RhoTheta_comp) += rho*dt*out.dth(kk);
                        if (iqv >= 0) {
                            cons_new(i,j,k,iqv) = amrex::max(cons_new(i,j,k,iqv) + rho*dt*out.dqv(kk)*to_mr, Real(0));
                        }
                        if (mix_condensate && iqc >= 0) {
                            cons_new(i,j,k,iqc) = amrex::max(cons_new(i,j,k,iqc) + rho*dt*out.dqc(kk)*to_mr, Real(0));
                        }
                        if (mix_condensate && iqi >= 0) {
                            cons_new(i,j,k,iqi) = amrex::max(cons_new(i,j,k,iqi) + rho*dt*out.dqi(kk)*to_mr, Real(0));
                        }
                        // Numbers per kg: WRF's wrapper applies these unconverted
                        if (mix_numbers && inc >= 0) {
                            cons_new(i,j,k,inc) = amrex::max(cons_new(i,j,k,inc) + rho*dt*out.dqnc(kk), Real(0));
                        }
                        if (mix_numbers && ini >= 0) {
                            cons_new(i,j,k,ini) = amrex::max(cons_new(i,j,k,ini) + rho*dt*out.dqni(kk), Real(0));
                        }
                        // The TKE as mym_predict left it (production, dissipation, vertical
                        // diffusion and, with edmf_tke, mass-flux transport)
                        cons_new(i,j,k,RhoKE_comp) = rho*myhalf*cst.qke(kk);
                        du_arr(i,j,k) = out.du(kk);
                        dv_arr(i,j,k) = out.dv(kk);
                    }
                }

                // Tracers: eddy diffusion with the step's K_h
                for (int n = 0; n < ntracer; ++n) {
                    const int comp = tracer_comp[n];
                    MYNNWorkspaceScope tscope(ws);
                    MYNNCol phi  = ws.get();
                    MYNNCol dphi = ws.get();
                    for (int kk = 0; kk < nz; ++kk) { phi(kk) = cons_new(i,j,klo+kk,comp)/cin.rho(kk); }
                    mynn_mix_scalar(nz, dt, cin.dz, cin.rho, exh, phi, dphi, ws);
                    for (int kk = 0; kk < nz; ++kk) {
                        cons_new(i,j,klo+kk,comp) += cin.rho(kk)*dt*dphi(kk);
                    }
                }

                col(i,j,0,ColumnComp::pblh)     = cst.pblh;
                col(i,j,0,ColumnComp::kpbl)     = Real(cst.kpbl);
                col(i,j,0,ColumnComp::rmol)     = cst.rmol;
                col(i,j,0,ColumnComp::maxmf)    = out.maxmf;
                col(i,j,0,ColumnComp::ktop)     = Real(out.ktop);
                col(i,j,0,ColumnComp::ztop)     = out.ztop;
                col(i,j,0,ColumnComp::maxwidth) = out.maxwidth;
            });
        }
    }

    // With erf.most.pblh_calc = MYNNEDMF the surface layer's w* correction uses the
    // scheme's own hybrid theta_v / TKE height (ColumnComp::pblh is component 0)
    if (SurfLayer.pblh_type == SurfaceLayer::PBLHeightCalcType::MYNNEDMF) {
        SurfLayer.set_pblh(level, column_mf);
    }
}

// Neighbor cell of a face, clamped to the domain along a non-periodic direction
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int face_neighbor (int i, int lo, int hi, bool periodic) noexcept
{
    return periodic ? i : amrex::min(amrex::max(i, lo), hi);
}

} // namespace

void
ComputeDiffusivityMYNNEDMF (Real dt,
                            const MultiFab& xvel,
                            const MultiFab& yvel,
                            const MultiFab& cons_in,
                            MultiFab& eddyViscosity,
                            const Geometry& geom,
                            const TurbChoice& turbChoice,
                            std::unique_ptr<SurfaceLayer>& SurfLayer,
                            bool /*use_terrain_fitted_coords*/,
                            bool use_moisture,
                            int level,
                            const BCRec* /*bc_ptr*/,
                            bool /*vert_only*/,
                            const std::unique_ptr<MultiFab>& z_phys_nd,
                            const std::unique_ptr<MultiFab>& /*z_sfc_nd*/,
                            const std::unique_ptr<MultiFab>& /*z_phys_cc*/,
                            const MoistureComponentIndices& moisture_indices,
                            const MultiFab* qheating_rates,
                            MYNNEDMFState* mynn)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(mynn != nullptr,
        "erf.pbl_type = MYNNEDMF needs the per-level MYNN-EDMF state");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(SurfLayer != nullptr,
        "erf.pbl_type = MYNNEDMF needs zlo.type = surface_layer");

    if (turbChoice.mynnedmf_tendencies) {
        // The scheme mixed the column itself this step (ApplyMYNNEDMFTendencies): no
        // vertical diffusion by ERF; the length scale is kept for output
        // ApplyMYNNEDMFTendencies ran this step, on these grids
        const bool have_state = mynn->initialized() &&
                                mynn->state().boxArray() == eddyViscosity.boxArray() &&
                                mynn->state().DistributionMap() == eddyViscosity.DistributionMap();
        for (MFIter mfi(eddyViscosity, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box& bx = mfi.tilebox();
            const Array4<Real> K_turb = eddyViscosity.array(mfi);
            const Array4<Real const> st = have_state ? mynn->state().const_array(mfi) : Array4<Real const>{};
            const int khi = cons_in.boxArray().minimalBox().bigEnd(2);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                K_turb(i,j,k,EddyDiff::Mom_v)   = Real(0);
                K_turb(i,j,k,EddyDiff::Theta_v) = Real(0);
                K_turb(i,j,k,EddyDiff::Q_v)     = Real(0);
                K_turb(i,j,k,EddyDiff::KE_v)    = Real(0);
                K_turb(i,j,k,EddyDiff::Scalar_v) = Real(0);
                // el is on faces: the mean of the cell's two faces (see run_columns)
                K_turb(i,j,k,EddyDiff::Turb_lengthscale) = !st ? Real(0) :
                    (k < khi) ? myhalf*(st(i,j,k,StateComp::el) + st(i,j,k+1,StateComp::el))
                              : st(i,j,k,StateComp::el);
            });
        }
        return;
    }

    run_columns(dt, xvel, yvel, nullptr, cons_in, &eddyViscosity, nullptr, nullptr, nullptr,
                geom, *SurfLayer, use_moisture, level, z_phys_nd.get(), moisture_indices,
                qheating_rates, *mynn);
}

void
ApplyMYNNEDMFTendencies (Real dt,
                         MultiFab& cons,
                         MultiFab& xvel,
                         MultiFab& yvel,
                         const MultiFab& zvel,
                         const Geometry& geom,
                         SurfaceLayer& SurfLayer,
                         bool use_moisture,
                         int level,
                         const MultiFab* z_phys_nd,
                         const MoistureComponentIndices& moisture_indices,
                         const MultiFab* qheating_rates,
                         MYNNEDMFState& mynn)
{
    BL_PROFILE("ApplyMYNNEDMFTendencies()");

    // Momentum tendencies at cell centers, with a ghost cell for the averages to faces
    MultiFab du_cc(cons.boxArray(), cons.DistributionMap(), 1, 1);
    MultiFab dv_cc(cons.boxArray(), cons.DistributionMap(), 1, 1);
    du_cc.setVal(0.0);
    dv_cc.setVal(0.0);

    // The columns read the state before any of it is updated: cons is both input and
    // output, but each column reads and writes only itself
    run_columns(dt, xvel, yvel, &zvel, cons, nullptr, &cons, &du_cc, &dv_cc,
                geom, SurfLayer, use_moisture, level, z_phys_nd, moisture_indices,
                qheating_rates, mynn);

    du_cc.FillBoundary(geom.periodicity());
    dv_cc.FillBoundary(geom.periodicity());

    const Box& dom = geom.Domain();
    const int ilo = dom.smallEnd(0), ihi = dom.bigEnd(0);
    const int jlo = dom.smallEnd(1), jhi = dom.bigEnd(1);
    const bool xper = geom.isPeriodic(0), yper = geom.isPeriodic(1);

    for (MFIter mfi(cons, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box xbx = mfi.nodaltilebox(0);
        const Box ybx = mfi.nodaltilebox(1);
        const Array4<Real const> du = du_cc.const_array(mfi);
        const Array4<Real const> dv = dv_cc.const_array(mfi);
        const Array4<Real> u = xvel.array(mfi);
        const Array4<Real> v = yvel.array(mfi);
        ParallelFor(xbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int il = face_neighbor(i-1, ilo, ihi, xper);
            const int ir = face_neighbor(i,   ilo, ihi, xper);
            u(i,j,k) += dt*myhalf*(du(il,j,k) + du(ir,j,k));
        });
        ParallelFor(ybx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const int jb = face_neighbor(j-1, jlo, jhi, yper);
            const int jt = face_neighbor(j,   jlo, jhi, yper);
            v(i,j,k) += dt*myhalf*(dv(i,jb,k) + dv(i,jt,k));
        });
    }
    // Faces shared by two boxes get the same value from both
    xvel.OverrideSync(geom.periodicity());
    yvel.OverrideSync(geom.periodicity());
}
