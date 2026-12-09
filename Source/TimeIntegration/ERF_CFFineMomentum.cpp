/**
 * \file ERF_CFFineMomentum.cpp
 *
 * The normal momentum on the x- and y- coarse/fine faces of a refined level, owned by the fine
 * level.
 *
 * Under two-way coupling the composite solution is the fine level where there is one and the
 * coarse level elsewhere.  The control volume of a coarse/fine face then runs from the center of
 * the uncovered coarse cell I-1 beside it to the center of the first fine cell f1, a width
 * h = (dx_c + dx_f)/2.  The composite divergence, which takes the mass and (rho theta) fluxes
 * through the face into I-1 and f1, has as its negative adjoint the gradient over that volume,
 *
 *     d(rho u)/dt = - (p_f1 - p_c,I-1) / h   (fine level on the high side of the face).
 *
 * The discrete acoustic energy, the sum of the kinetic energy of the faces and the potential
 * energy of the cells over their volumes, is then conserved by the semi-discrete acoustic system
 * across the interface, as it is inside each level.  If the face is advanced with any other
 * gradient -- the coarse level's, from I-1 to the covered cell I over dx_c, which the fine level
 * once took through its fluxes (ERF_CFFluxHistory.cpp) -- the gradient and divergence are not
 * adjoint, and the interface is a source of acoustic energy.
 *
 * So the fine level advances these faces itself, in every RK stage, with this gradient, in both
 * of the parts the substeps split the pressure into: the stage pressure p' of the slow RHS
 * (cf_fine_momentum_gradp, in gradp) and the change of (rho theta) since the stage in the acoustic
 * substeps (cf_fine_momentum_targets, in CFFaceFluxes::cmp).  The coarse pressure is taken from
 * the coarse level's own acoustic substeps of its last RK stage, or from the start and end of
 * that stage without substeps (cf_fine_momentum_record), interpolated linearly between them in
 * time.  Each level's p' is taken from its own base state, so that where the level is refined in
 * z the coarse cell's hydrostatic pressure does not enter the gradient.
 *
 * After each step of the coarse level the coarse level takes the momentum on these faces from
 * the fine level by averaging down (AverageDownTo), so that the two levels agree on the one
 * composite momentum there.  The coarse level advanced rho and (rho theta) in I-1 with its own
 * momentum on these faces, which is not the one the fine level moved mass and (rho theta) with, so
 * both are refluxed onto the uncovered coarse cells (ERF::synchronize_with_finer): the composite
 * mass and (rho theta) are conserved.  The z coarse/fine faces of a level that stops inside the
 * domain in z keep the coarse flux history.
 *
 * This is done under two-way coupling on flat meshes (ConstantDz or StretchedDz) without EB, for
 * each pair of fully compressible levels (SolverChoice::cf_fine_momentum), with or without
 * acoustic substeps.  Under one-way coupling there is no composite solution, and the fine level
 * takes the coarse fluxes on these faces (ERF_CFFluxHistory.cpp).
 *
 * The interior faces take the gradient of the full pressure (use_pert_pres_gradient = false),
 * these the gradient of p' of each level: the two agree where p0 is the same function of height
 * on both levels and does not vary horizontally across the interface.  The map factor is applied
 * at the face, over h in the computational coordinates, as in the interior.
 */
#include "ERF.H"
#include "ERF_Constants.H"
#include "ERF_EOS.H"

using namespace amrex;

namespace {

/**
 * The recorded time interval [times[m], times[m+1]] that holds t, and the fraction f of the
 * way through it
 *
 * @param times the recorded times, increasing
 * @param t     the time
 * @param m     the start of the interval
 * @param f     the fraction
 */
void
bracket_time (const Vector<double>& times, double t, int& m, Real& f)
{
    const int n = static_cast<int>(times.size()) - 1;
    const double tol = 1.e-6 * (times[n] - times[0]);
    if (t < times[0] - tol || t > times[n] + tol) {
        Abort("cf_fine_momentum: the time is not inside the coarse level's last stage");
    }
    m = 0;
    while (m < n-1 && times[m+1] < t) { ++m; }
    // In double, as the times are: in single precision the fraction would be coarse at large t
    const double fd = (t - times[m]) / (times[m+1] - times[m]);
    f = static_cast<Real>(amrex::min(amrex::max(fd, 0.0), 1.0));
}

} // namespace

/**
 * Whether level lev (> 0) advances the momentum on its x- and y- coarse/fine faces itself: on a
 * flat mesh without EB, with the level and the one under it fully compressible
 * (SolverChoice::cf_fine_momentum)
 *
 * @param lev the fine level
 */
bool
ERF::cf_fine_momentum_active (int lev) const
{
    return lev > 0 && lev <= finest_level && solverChoice.cf_fine_momentum(lev);
}

/**
 * The side of level lev on its x- and y- coarse/fine faces (+1 high, -1 low, 0 elsewhere), where
 * it owns them: the conversions between velocity and momentum use the density of the fine cell
 * alone there, so that the momentum the level advanced does not change with the coarse ghost
 * density when the coarse level is refluxed and averaged down.  None for a state that is not on
 * the level's grids (one being made for new grids while the level is remade)
 *
 * @param lev  the level
 * @param cons the state whose density the conversion uses
 */
std::array<const MultiFab*,2>
ERF::cf_fine_side (int lev, const MultiFab& cons)
{
    if (!cf_fine_momentum_active(lev) ||
        cons.DistributionMap() != dmap[lev] || !cons.boxArray().CellEqual(grids[lev])) {
        return {nullptr, nullptr};
    }
    CFFluxHistory& H = cf_flux_history(lev);
    return {&H.cmp[0], &H.cmp[1]};
}

/**
 * The p', (rho theta) and qv of level crse_lev in the cells cba
 *
 * @param crse_lev the coarse level
 * @param cba      the coarse cells
 * @param sdm      their distribution
 * @param out      the three of them
 * @param cons     the coarse conserved state
 */
void
ERF::cf_fine_momentum_store (int crse_lev, const BoxArray& cba, const DistributionMapping& sdm,
                             MultiFab& out, const MultiFab& cons)
{
    const Periodicity& period = geom[crse_lev].periodicity();
    const bool moist = (solverChoice.moisture_type != MoistureType::None);

    MultiFab tmp(cba, sdm, 4, 0);
    tmp.setVal(zero);
    tmp.ParallelCopy(cons, Rho_comp, 0, 2, IntVect(0), IntVect(0), period);
    if (moist) {
        tmp.ParallelCopy(cons, RhoQ1_comp, 2, 1, IntVect(0), IntVect(0), period);
    }
    tmp.ParallelCopy(base_state[crse_lev], BaseState::p0_comp, 3, 1, IntVect(0), IntVect(0), period);

    out.define(cba, sdm, 3, 0);
    for (MFIter mfi(out); mfi.isValid(); ++mfi) {
        const Array4<const Real> t = tmp.const_array(mfi);
        const Array4<      Real> o = out.array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real qv = (moist) ? t(i,j,k,2) / t(i,j,k,0) : zero;
            o(i,j,k,0) = getPgivenRTh(t(i,j,k,1), qv) - t(i,j,k,3);
            o(i,j,k,1) = t(i,j,k,1);
            o(i,j,k,2) = qv;
        });
    }
}

/**
 * Record, over the acoustic substeps of the last RK stage of level crse_lev, the coarse cells just
 * outside the x- and y- coarse/fine faces of level crse_lev+1: their p', (rho theta) and qv at
 * the start of the stage and at the end of each substep
 *
 * @param crse_lev the coarse level
 * @param fast_step the substep, from 0
 * @param n_sub    the number of substeps in the stage
 * @param t_beg    the time at the start of the substep
 * @param t_end    the time at its end
 * @param cons_old the conserved state at the start of the substep
 * @param cons_new the conserved state at its end
 * @param substeps whether these are acoustic substeps (not the start and end of a stage without)
 */
void
ERF::cf_fine_momentum_record (int crse_lev, int fast_step, int n_sub, double t_beg, double t_end,
                              const MultiFab& cons_old, const MultiFab& cons_new, bool substeps)
{
    CFFluxHistory& H = cf_flux_history(crse_lev+1);
    H.cell_substeps = substeps;

    if (fast_step == 0) {
        for (int dir = 0; dir < 2; ++dir) {
            H.cell[dir].clear();
            H.cell[dir].resize(n_sub+1);
        }
        H.cell_time.assign(n_sub+1, 0.0);
        H.cell_time[0] = t_beg;
        for (int dir = 0; dir < 2; ++dir) {
            if (H.cba[dir].empty()) { continue; }
            cf_fine_momentum_store(crse_lev, H.cba[dir], H.sdm[dir], H.cell[dir][0], cons_old);
        }
    }
    H.cell_complete = false;
    if (static_cast<int>(H.cell_time.size()) != n_sub+1) { return; }

    for (int dir = 0; dir < 2; ++dir) {
        if (H.cba[dir].empty()) { continue; }
        cf_fine_momentum_store(crse_lev, H.cba[dir], H.sdm[dir], H.cell[dir][fast_step+1], cons_new);
    }
    H.cell_time[fast_step+1] = t_end;
    H.cell_complete = (fast_step == n_sub-1);
}

/**
 * The gradient of the stage pressure p' on the x- and y- coarse/fine faces of level lev, from
 * the first fine cell to the coarse cell outside over (dx_c + dx_f)/2, in place of the one
 * make_gradp_pert formed there with the ghost cell.  Each level's p' is taken from its own base
 * state, so that, where the level is refined in z, the coarse cell's hydrostatic pressure does not
 * enter the gradient.
 *
 * @param lev     the fine level (> 0)
 * @param t_stage the time of the stage
 * @param cons    the fine stage state
 * @param base    the fine base state
 * @param gradp   the fine pressure gradient, its x and y components set on these faces
 */
void
ERF::cf_fine_momentum_gradp (int lev, double t_stage, const MultiFab& cons, const MultiFab& base,
                             Vector<MultiFab>& gradp)
{
    CFFluxHistory& H = cf_flux_history(lev);
    if (!H.cell_complete) {
        Abort("cf_fine_momentum_gradp: the coarse level has not recorded its substeps");
    }

    int m;
    Real f;
    bracket_time(H.cell_time, t_stage, m, f);

    const IntVect rr = refRatio(lev-1);
    const GpuArray<Real, AMREX_SPACEDIM> dxInv = geom[lev].InvCellSizeArray();
    const bool moist = (solverChoice.moisture_type != MoistureType::None);

    for (int dir = 0; dir < 2; ++dir) {
        if (H.cba[dir].empty()) { continue; }
        const Real inv_h = dxInv[dir] * Real(2) / Real(rr[dir] + 1);
        MultiFab& gp_mf = gradp[(dir == 0) ? GpVars::gpx : GpVars::gpy];
        const MultiFab& mf_mf = *mapfac[lev][(dir == 0) ? MapFacType::u_x : MapFacType::v_y];

        for (MFIter mfi(H.cell[dir][0]); mfi.isValid(); ++mfi) {
            const int n    = H.slab_box[dir][mfi.index()];
            const int side = H.slab_side[dir][mfi.index()];
            const Array4<const Real> c0 = H.cell[dir][m  ].const_array(mfi);
            const Array4<const Real> c1 = H.cell[dir][m+1].const_array(mfi);
            const Array4<      Real> gp = gp_mf.array(n);
            const Array4<const Real> cs = cons.const_array(n);
            const Array4<const Real> b  = base.const_array(n);
            const Array4<const Real> mf = mf_mf.const_array(n);

            ParallelFor(H.slab_faces[dir][mfi.index()], [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // The coarse cell outside the face, and the fine cell inside it
                IntVect ci(amrex::coarsen(i, rr[0]), amrex::coarsen(j, rr[1]), amrex::coarsen(k, rr[2]));
                IntVect fc(i, j, k);
                if (side == 0) { ci[dir] -= 1; } else { fc[dir] -= 1; }

                const Real qv = (moist) ? cs(fc,RhoQ1_comp) / cs(fc,Rho_comp) : zero;
                const Real pf = getPgivenRTh(cs(fc,RhoTheta_comp), qv) - b(fc,BaseState::p0_comp);
                const Real pc = (one - f) * c0(ci,0) + f * c1(ci,0);

                gp(i,j,k) = ((side == 0) ? (pf - pc) : (pc - pf)) * inv_h * mf(i,j,0);
            });
        }
    }
}

/**
 * Fill CFFluxHistory::cmp of level lev for one of its acoustic substeps: on its x- and y-
 * coarse/fine faces, the coarse (rho theta)'' outside the face.  The side of the face the level is
 * on (+1 high, -1 low, 0 elsewhere), the second component, is set with the layout
 * (ERF::cf_flux_history)
 *
 * The pressure of the coarse cell I-1 outside the face pushes on two sides: on its coarse face
 * away from the fine level, which the coarse level advances, and on the fine coarse/fine faces.
 * The composite momentum is conserved only if both see the same impulse of it.  In its substep
 * [T_k, T_k+1] the coarse level applies one value, the forward-backward
 *
 *     A_k = (rho theta)(T_k) - (rho theta)_stage + beta_d ((rho theta)(T_k) - (rho theta)(T_k-1))
 *
 * (without the beta_d term in the first substep of the stage), so the pressure it applies is
 * constant over each of its substeps.  The fine level takes the mean of that over its own substep
 * [t_sub, t_sub + dtau], and does not extrapolate it again: summed over the fine substeps, the
 * impulse is the one the coarse level applied, also where the substeps do not nest.  (An
 * interpolation of the coarse states to the fine substep times, with the fine level's own
 * extrapolation, differs from it by about (dtau_c/4) times the change of the pressure, and the
 * composite momentum then oscillates with the pressure at the interface.)
 *
 * The (rho theta)'' is taken from the coarse (rho theta) at the time of the fine stage, the
 * stage whose p' cf_fine_momentum_gradp takes for the slow part, so that the two add up to the
 * pressure the coarse level applied, to the linearization of pi.
 *
 * Where the coarse level has no acoustic substeps its stage applies the stage pressure p' alone,
 * which the record of the start and the end of the stage does not hold: there the coarse
 * (rho theta) is interpolated to the fine substep times, and extrapolated as the fine substeps
 * extrapolate their own.
 *
 * @param lev     the fine level (> 0)
 * @param t_stage the time of the stage
 * @param t_sub   the time at the start of the substep
 * @param dtau    the substep
 * @param extrap  whether the substep extrapolates (not on the first substep of a stage)
 * @param beta_d  the extrapolation coefficient
 */
void
ERF::cf_fine_momentum_targets (int lev, double t_stage, double t_sub, double dtau, bool extrap, Real beta_d)
{
    CFFluxHistory& H = cf_flux_history(lev);
    if (!H.cell_complete) {
        Abort("cf_fine_momentum_targets: the coarse level has not recorded its substeps");
    }

    int ms;
    Real fs;
    bracket_time(H.cell_time, t_stage, ms, fs);

    // The terms of the (rho theta) outside the face: the coarse record m, its weight, and the
    // weight of the record before it (the beta_d extrapolation)
    struct Term { int m; Real w; Real w_lag; };
    Vector<Term> terms;
    if (H.cell_substeps) {
        // The mean of A_k over [t_sub, t_sub + dtau]: A_k from record k, and from k-1 for k > 0
        const int n_sub = static_cast<int>(H.cell_time.size()) - 1;
        const double t0 = t_sub;
        const double t1 = t_sub + dtau;
        const double tol = 1.e-6 * (H.cell_time[n_sub] - H.cell_time[0]);
        if (t0 < H.cell_time[0] - tol || t1 > H.cell_time[n_sub] + tol) {
            Abort("cf_fine_momentum_targets: the substep is not inside the coarse level's last stage");
        }
        for (int k = 0; k < n_sub; ++k) {
            const double ov = amrex::min(t1, H.cell_time[k+1]) - amrex::max(t0, H.cell_time[k]);
            if (ov <= 0.0) { continue; }
            const Real w = static_cast<Real>(ov / dtau);
            if (k == 0) {
                terms.push_back({k, w, Real(0)});
            } else {
                terms.push_back({k, w * (one + beta_d), -w * beta_d});
            }
        }
    } else {
        int m1, m0 = 0;
        Real f1, f0 = Real(0);
        bracket_time(H.cell_time, t_sub, m1, f1);
        const Real e = (extrap) ? beta_d : Real(0);
        // (1 + e) rt(t_sub) - e rt(t_sub - dtau), each linear between two records
        terms.push_back({m1+1, (one + e) * f1, Real(0)});
        terms.push_back({m1,   (one + e) * (one - f1), Real(0)});
        if (extrap) {
            bracket_time(H.cell_time, t_sub - dtau, m0, f0);
            terms.push_back({m0+1, -e * f0, Real(0)});
            terms.push_back({m0,   -e * (one - f0), Real(0)});
        }
    }

    const IntVect rr = refRatio(lev-1);

    for (int dir = 0; dir < 2; ++dir) {
        if (H.cba[dir].empty()) { continue; }

        for (MFIter mfi(H.cell[dir][0]); mfi.isValid(); ++mfi) {
            const int n    = H.slab_box[dir][mfi.index()];
            const int side = H.slab_side[dir][mfi.index()];
            const Box& faces = H.slab_faces[dir][mfi.index()];
            const Array4<const Real> s0 = H.cell[dir][ms  ].const_array(mfi);
            const Array4<const Real> s1 = H.cell[dir][ms+1].const_array(mfi);
            const Array4<      Real> cmp = H.cmp[dir].array(n);

            // The change of (rho theta) since the stage, starting from minus its value there
            ParallelFor(faces, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                IntVect ci(amrex::coarsen(i, rr[0]), amrex::coarsen(j, rr[1]), amrex::coarsen(k, rr[2]));
                if (side == 0) { ci[dir] -= 1; }
                cmp(i,j,k,0) = -((one - fs) * s0(ci,1) + fs * s1(ci,1));
            });

            for (const Term& t : terms) {
                const Array4<const Real> a = H.cell[dir][t.m].const_array(mfi);
                const Array4<const Real> l = H.cell[dir][(t.m > 0) ? t.m-1 : 0].const_array(mfi);
                const Real w = t.w;
                const Real w_lag = t.w_lag;
                ParallelFor(faces, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    IntVect ci(amrex::coarsen(i, rr[0]), amrex::coarsen(j, rr[1]), amrex::coarsen(k, rr[2]));
                    if (side == 0) { ci[dir] -= 1; }
                    cmp(i,j,k,0) += w * a(ci,1) + w_lag * l(ci,1);
                });
            }

            // qv does not change over the substeps; the stage's, as the substeps take it
            ParallelFor(faces, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                IntVect ci(amrex::coarsen(i, rr[0]), amrex::coarsen(j, rr[1]), amrex::coarsen(k, rr[2]));
                if (side == 0) { ci[dir] -= 1; }
                const Real qv = (one - fs) * s0(ci,2) + fs * s1(ci,2);
                cmp(i,j,k,0) *= (one + RvoRd * qv);
            });
        }
    }
}
