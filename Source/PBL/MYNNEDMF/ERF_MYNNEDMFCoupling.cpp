/**
 * ERF coupling of the native MYNN-EDMF scheme, stage 1: the scheme diagnoses the vertical
 * eddy diffusivities and the master length scale, and ERF mixes with them (vertical
 * diffusion of momentum, theta, moisture and TKE; TKE production and dissipation from
 * ComputeQKESourceTerms).  The mass flux shapes the diffusivities through the plume
 * area and velocity in mym_length but is not yet applied as transport.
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
    enum { dz = 0, u, v, w, th, tk, p, exner, rho, sqv, sqc, sqi, qke, NumComps };
};

// Components of the exchange-coefficient scratch box
struct ExchComp {
    enum { m = 0, h, q, NumComps };
};

} // namespace

void
ComputeDiffusivityMYNNEDMF (Real dt,
                            const MultiFab& xvel,
                            const MultiFab& yvel,
                            const MultiFab& cons_in,
                            MultiFab& eddyViscosity,
                            const Geometry& geom,
                            const TurbChoice& /*turbChoice*/,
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
                            MYNNEDMFState* mynn)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(mynn != nullptr,
        "erf.pbl_type = MYNNEDMF needs the per-level MYNN-EDMF state");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(SurfLayer != nullptr,
        "erf.pbl_type = MYNNEDMF needs zlo.type = surface_layer");

    const bool initialize = mynn->ensure_storage(cons_in.boxArray(), cons_in.DistributionMap());
    const MYNNOptions opt  = mynn->options();
    const MYNNConstants c  = mynn->constants();

    const Box& domain = geom.Domain();
    const int klo = domain.smallEnd(2);
    const int nz  = domain.length(2);
    const Real dz_uniform = geom.CellSize(2);
    const Real dx_grid = std::sqrt(geom.CellSize(0)*geom.CellSize(1));  // WRF dx
    const bool has_z_nd = (z_phys_nd != nullptr);

    // Water species: ERF carries rho*q mixing ratios
    const int iqv = use_moisture ? moisture_indices.qv : MoistureComponentIndices::absent;
    const int iqc = use_moisture ? moisture_indices.qc : MoistureComponentIndices::absent;
    const int iqi = use_moisture ? moisture_indices.qi : MoistureComponentIndices::absent;

    MYNNTendFlags flag;
    flag.qc = (iqc >= 0);
    flag.qi = (iqi >= 0);

    // Surface layer: fluxes, the Obukhov length and the reference-height average of theta
    MultiFab* u_star_mf = SurfLayer->get_u_star(level);
    MultiFab* t_star_mf = SurfLayer->get_t_star(level);
    MultiFab* q_star_mf = SurfLayer->get_q_star(level);
    MultiFab* olen_mf   = SurfLayer->get_olen(level);
    MultiFab* zref_mf   = SurfLayer->get_zref(level);
    const MultiFab* z0_mf    = SurfLayer->get_z0(level);
    const MultiFab* th_mean  = SurfLayer->get_mac_avg(level, 3);
    iMultiFab* lmask_mf = SurfLayer->get_lmask(level);
    const similarity_funs sfuns = SurfLayer->similarity_functions();
    const bool moist_flux = use_moisture && (q_star_mf != nullptr);

    const int nwork = initialize ? amrex::max(mynn_column_step_k_only_nwork, mynn_column_init_nwork)
                                 : mynn_column_step_k_only_nwork;
    const int side  = amrex::max(1, int(std::sqrt(Real(mynn->max_columns_per_chunk()))));

    MultiFab& state_mf  = mynn->state();
    MultiFab& column_mf = mynn->columns();
    MultiFab* diag_mf   = mynn->diagnostics();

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
        const Array4<Real> K_turb = eddyViscosity.array(mfi);
        const Array4<Real const> z_nd = has_z_nd ? z_phys_nd->const_array(mfi) : Array4<Real const>{};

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
            FArrayBox wk_fab(cbx3, nwork, The_Async_Arena());
            const Array4<Real> in = in_fab.array();
            const Array4<Real> ex = ex_fab.array();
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
                in(i,j,k,InComp::w)     = Real(0);   // resolved w (reduces the plumes) not passed in yet
                in(i,j,k,InComp::th)    = th;
                in(i,j,k,InComp::tk)    = th*exner;
                in(i,j,k,InComp::p)     = p;
                in(i,j,k,InComp::exner) = exner;
                in(i,j,k,InComp::rho)   = rho;
                // Specific contents, as WRF's PBL driver passes them: q/(1 + qv)
                in(i,j,k,InComp::sqv)   = qv/(one + qv);
                in(i,j,k,InComp::sqc)   = qc/(one + qv);
                in(i,j,k,InComp::sqi)   = qi/(one + qv);
                // ERF carries TKE = q^2/2; MYNN's qke is q^2.  A copy: stage 1 leaves the
                // TKE to ERF's own equation.
                in(i,j,k,InComp::qke)   = amrex::max(two*cons(i,j,k,RhoKE_comp)/rho, closure::qkemin);
            });

            ParallelFor(cbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                auto icol = [&](int n) { return MYNNCol{&in(i,j,klo,n), in.get_stride<2>()}; };
                auto scol = [&](int n) { return MYNNCol{&st(i,j,klo,n), st.get_stride<2>()}; };
                auto ecol = [&](int n) { return MYNNCol{&ex(i,j,klo,n), ex.get_stride<2>()}; };

                MYNNColumnInput cin;
                cin.dz = icol(InComp::dz); cin.u = icol(InComp::u); cin.v = icol(InComp::v);
                cin.w = icol(InComp::w); cin.th = icol(InComp::th); cin.tk = icol(InComp::tk);
                cin.p = icol(InComp::p); cin.exner = icol(InComp::exner); cin.rho = icol(InComp::rho);
                cin.sqv = icol(InComp::sqv); cin.sqc = icol(InComp::sqc); cin.sqi = icol(InComp::sqi);

                // Surface forcing from the surface layer's fluxes: hfx and qfx are formed so
                // that the scheme's kinematic fluxes are -u* theta* and -u* q* exactly
                const Real us    = ustar(i,j,0);
                const Real flt   = -us*tstar(i,j,0);
                const Real flq   = moist_flux ? -us*qstar(i,j,0) : Real(0);
                const Real rho0  = cin.rho(0);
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

                // ERF carries the TKE, so it is not reinitialized (WRF's INITIALIZE_QKE)
                if (initialize) { mynn_column_init(nz, cin, cst, opt, flag.qi, false, ws, c); }
                mynn_column_step(nz, dt, cin, cst, out, flag, opt, false, ws, c);

                // Diffusivities on cells from WRF's face values (face k is below cell k;
                // face 0 is the surface, whose flux the surface layer supplies): the mean of
                // the two faces, or the one interior face at the bottom and top
                const auto exm = ecol(ExchComp::m), exh = ecol(ExchComp::h), exq = ecol(ExchComp::q);
                for (int kk = 0; kk < nz; ++kk) {
                    Real km, kh, kq;
                    if (nz == 1) {
                        km = kh = kq = Real(0);
                    } else if (kk == 0) {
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
                    K_turb(i,j,k,EddyDiff::Mom_v)   = rho*km;
                    K_turb(i,j,k,EddyDiff::Theta_v) = rho*kh;
                    K_turb(i,j,k,EddyDiff::Q_v)     = rho*kh;
                    // WRF diffuses qke with sqfac*dfq (mym_predict)
                    K_turb(i,j,k,EddyDiff::KE_v)    = rho*closure::sqfac*kq;
                    K_turb(i,j,k,EddyDiff::Turb_lengthscale) = cst.el(kk);
                    if (with_diag) {
                        dg(i,j,k,DiagComp::exch_m) = km;
                        dg(i,j,k,DiagComp::exch_h) = kh;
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

    if (initialize) { mynn->set_initialized(); }
}
