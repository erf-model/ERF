/**
 * \file ERF_SolveWithEBMLMG.cpp
 */
#include "ERF.H"
#include "ERF_EB.H"
#include "ERF_Utils.H"
#include "ERF_SolverUtils.H"

#include <AMReX_MLMG.H>
#include <AMReX_MLEBABecLap.H>

using namespace amrex;

/**
 * Compute phi gradients where the area of the face is zero.
 *
 * @tparam T EB factory or auxiliary EB data type for face-centered grids
 * @param[in] phi Cell-centered solution used to compute gradients
 * @param[out] fluxes Face-centered gradient fluxes to fill
 * @param[in] geom Geometry used for inverse cell spacing
 * @param[in] ebfact Cell-centered embedded-boundary factory
 * @param[in] ebfact_u Embedded-boundary data on x-faces
 * @param[in] ebfact_v Embedded-boundary data on y-faces
 * @param[in] ebfact_w Embedded-boundary data on z-faces
 */
template <typename T>
void
FillZeroAreaFaceFluxes (MultiFab& phi,
                        Array<MultiFab,AMREX_SPACEDIM>& fluxes,
                        const Geometry& geom,
                        EBFArrayBoxFactory const& ebfact,
                        T const& ebfact_u,
                        T const& ebfact_v,
                        T const& ebfact_w);

/**
 * Solve the Poisson equation using EB_enabled MLMG
 * Note that the level may or may not be level zero
 *
 * Important: we solve on the whole level even if there are disjoint regions
 *
 * @tparam T EB factory or auxiliary EB data type for face-centered grids
 * @param lev Level index for the solve
 * @param rhs Right-hand side MultiFab vector
 * @param phi Solution MultiFab vector to fill
 * @param fluxes Face-centered gradient fluxes to fill
 * @param ebfact Cell-centered embedded-boundary factory
 * @param ebfact_u Embedded-boundary data on x-faces
 * @param ebfact_v Embedded-boundary data on y-faces
 * @param ebfact_w Embedded-boundary data on z-faces
 * @param geom Geometry for the solve level
 * @param ref_ratio Coarse-fine refinement ratios
 * @param domain_bc_type Domain boundary-condition names
 * @param mg_verbose MLMG verbosity level
 * @param reltol Relative solver tolerance
 * @param abstol Absolute solver tolerance
 * @param beta Face coefficients of div(beta grad phi), or nullptr for beta = 1
 */
template <typename T>
void
solve_with_EB_mlmg (int lev, Vector<MultiFab>& rhs, Vector<MultiFab>& phi,
                    Vector<Array<MultiFab,AMREX_SPACEDIM>>& fluxes,
                    EBFArrayBoxFactory const& ebfact,
                    T const& ebfact_u,
                    T const& ebfact_v,
                    T const& ebfact_w,
                    const Geometry& geom, const Vector<amrex::IntVect>& ref_ratio,
                    Array<std::string,2*AMREX_SPACEDIM> domain_bc_type,
                    int mg_verbose, Real reltol, Real abstol,
                    const Array<MultiFab,AMREX_SPACEDIM>* beta)

{
    BL_PROFILE("ERF::solve_with_EB_mlmg()");

    auto const dom_lo = lbound(geom.Domain());
    auto const dom_hi = ubound(geom.Domain());

    LPInfo info;
    // Allow a hidden direction if the domain is one cell wide in any lateral direction
    if (dom_lo.x == dom_hi.x) {
        info.setHiddenDirection(0);
    } else if (dom_lo.y == dom_hi.y) {
        info.setHiddenDirection(1);
    }

    // Make sure the solver only sees the levels over which we are solving
    Vector<BoxArray>            ba_tmp;   ba_tmp.push_back(rhs[0].boxArray());
    Vector<DistributionMapping> dm_tmp;   dm_tmp.push_back(rhs[0].DistributionMap());
    Vector<Geometry>          geom_tmp; geom_tmp.push_back(geom);

    auto bclo = get_lo_projection_bc(geom,domain_bc_type);
    auto bchi = get_hi_projection_bc(geom,domain_bc_type);

    amrex::Print() << "BCLO " << bclo[0] << " " << bclo[1] << " " << bclo[2] << std::endl;
    amrex::Print() << "BCHI " << bchi[0] << " " << bchi[1] << " " << bchi[2] << std::endl;

    // ****************************************************************************
    // Multigrid solve
    // ****************************************************************************

    MLEBABecLap mleb (geom_tmp, ba_tmp, dm_tmp, info, {&ebfact});

    mleb.setMaxOrder(2);
    mleb.setDomainBC(bclo, bchi);
    if (lev > 0) {
        mleb.setCoarseFineBC(nullptr, ref_ratio[lev-1], LinOpBCType::Neumann);
    }
    mleb.setLevelBC(0, nullptr);

    //
    // This sets A = 0, B = 1 so that
    // the operator A alpha - b del dot beta grad to b
    // becomes  - del dot beta grad
    //
    mleb.setScalars(zero, one);

    // b = -1, or -beta on a pseudo-incompressible level, whose operator is div(beta grad phi)
    Array<MultiFab,AMREX_SPACEDIM> bcoef;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        bcoef[idim].define(convert(ba_tmp[0],IntVect::TheDimensionVector(idim)),
                            dm_tmp[0], 1, 0, MFInfo(), ebfact);
        if (beta) {
            MultiFab::Copy(bcoef[idim], (*beta)[idim], 0, 0, 1, 0);
            bcoef[idim].mult(-one);
        } else {
            bcoef[idim].setVal(-1.0);
        }
    }
    mleb.setBCoeffs(0, amrex::GetArrOfConstPtrs(bcoef));

    MLMG mlmg(mleb);

    int max_iter = 100;
    mlmg.setMaxIter(max_iter);
    mlmg.setVerbose(mg_verbose);
    mlmg.setBottomVerbose(0);

    // The bottom solve has only a relative tolerance by default (1e-4 of its initial residual).
    // On a refined level every boundary is Neumann (walls and the coarse/fine boundary), so the
    // problem is singular, and once the residual of the bottom level is near roundoff BiCGStab
    // breaks down on it; what the failed solve hands back can then stall MLMG at a fixed
    // residual. Whether it does depends on roundoff, so on the number of ranks (#4970;
    // CTest EB_SquareCylinder_AnelasticAMR_NarrowPatch).
    // Stop the bottom solve well below the tolerance of the solve itself instead.
    mlmg.setBottomToleranceAbs(Real(1.e-4) * abstol);

    // Options for EB geometries that the geometric hierarchy cannot coarsen (e.g. gaps between
    // buildings narrower than a coarse cell leave MLMG with the finest level only, so the
    // bottom solver does all of the work):
    //   erf.eb_mg_bottom_maxiter : iteration limit of the bottom solver (AMReX default 200)
    //   erf.eb_mg_type           : geometric (default), algebraic (AlgMG on the whole level,
    //                              built from the matrix, so independent of the EB coarsening)
    //                              or hybrid (geometric, switching to algebraic if it stalls)
    //   erf.eb_mg_bottom_solver  : default, bicgstab, cg, smoother, algmg or hypre
    {
        ParmParse pp("erf");
        int bottom_maxiter = 0;
        if (pp.query("eb_mg_bottom_maxiter", bottom_maxiter) && bottom_maxiter > 0) {
            mlmg.setBottomMaxIter(bottom_maxiter);
        }
        std::string mg_type;
        if (pp.query("eb_mg_type", mg_type)) {
            if      (mg_type == "geometric") { mlmg.setMultigridType(MultigridType::geometric); }
            else if (mg_type == "algebraic") { mlmg.setMultigridType(MultigridType::algebraic); }
            else if (mg_type == "hybrid")    { mlmg.setMultigridType(MultigridType::hybrid); }
            else { Abort("erf.eb_mg_type must be geometric, algebraic or hybrid"); }
        }
        std::string bottom;
        if (pp.query("eb_mg_bottom_solver", bottom)) {
            if      (bottom == "default")  { mlmg.setBottomSolver(BottomSolver::Default); }
            else if (bottom == "bicgstab") { mlmg.setBottomSolver(BottomSolver::bicgstab); }
            else if (bottom == "cg")       { mlmg.setBottomSolver(BottomSolver::cg); }
            else if (bottom == "smoother") { mlmg.setBottomSolver(BottomSolver::smoother); }
            else if (bottom == "algmg")    { mlmg.setBottomSolver(BottomSolver::algmg); }
#ifdef AMREX_USE_HYPRE
            else if (bottom == "hypre")    { mlmg.setBottomSolver(BottomSolver::hypre); }
#endif
            else { Abort("erf.eb_mg_bottom_solver: unknown or unavailable bottom solver " + bottom); }
        }
    }

    mlmg.solve(GetVecOfPtrs(phi), GetVecOfConstPtrs(rhs), reltol, abstol);

    // The operator (MLEBABecLap) takes the gradient on a cut face at the face centroid, and
    // compute_divergence treats the face values as centroid values (already_on_centroids).
    // The correction must use the same gradient, or div(u) is not removed in cut cells.
    // erf.eb_proj_flux_at_centroid = 0 restores the old face-center gradient.
    {
        int flux_at_centroid = 1;
        ParmParse pp("erf");
        pp.query("eb_proj_flux_at_centroid", flux_at_centroid);
        mlmg.getFluxes(GetVecOfArrOfPtrs(fluxes),
                       flux_at_centroid ? MLMG::Location::FaceCentroid : MLMG::Location::FaceCenter);
    }

    // The fluxes carry b = -beta: divide it out, so that they are the gradient of phi on every
    // face as with b = -1 (FillZeroAreaFaceFluxes below fills the gradient itself)
    if (beta) {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            MultiFab::Divide(fluxes[0][idim], (*beta)[idim], 0, 0, 1, 0);
        }
    }

    // Add the flux values (gradient phi) to the face-centered cell with zero area fraction
    // (mlmg.getFluxes does not fill gradient phi at faces with zero area fraction)
    //
    // That routine extrapolates the gradient onto a zero-area face from three cells on the
    // uncovered side, and at a face on the edge of a box the stencil reaches three cells
    // past the box -- well beyond the single ghost cell phi carries, and beyond whatever
    // the solve happened to leave in it (issue #3699). Do the extrapolation out of a
    // three-ghost-cell scratch copy instead of widening phi itself, which would cost MLMG
    // its alias fast path for the solution. Ghost cells outside the domain in a
    // non-periodic direction are still unfilled; FillZeroAreaFaceFluxes detects that and
    // drops to a lower order one-sided form there.
    MultiFab phi_ext(phi[0].boxArray(), phi[0].DistributionMap(), 1, 3);
    MultiFab::Copy(phi_ext, phi[0], 0, 0, 1, 0);
    phi_ext.FillBoundary(geom.periodicity());

    FillZeroAreaFaceFluxes(phi_ext, fluxes[0], geom, ebfact, ebfact_u, ebfact_v, ebfact_w);

    // ImposeBCsOnPhi(lev,phi[0], geom[lev].Domain());

    //
    // This arises because we solve MINUS del dot beta grad phi = div (rho u)
    //
    fluxes[0][0].mult(-one);
    fluxes[0][1].mult(-one);
    fluxes[0][2].mult(-one);
}

// Explicit template instantiations for the types we use
// When USE_FC_FACTORY=1, all are EBFArrayBoxFactory
template void solve_with_EB_mlmg (int, Vector<MultiFab>&, Vector<MultiFab>&,
                                 Vector<Array<MultiFab,AMREX_SPACEDIM>>&,
                                 EBFArrayBoxFactory const&,
                                 EBFArrayBoxFactory const&,
                                 EBFArrayBoxFactory const&,
                                 EBFArrayBoxFactory const&,
                                 const Geometry&, const Vector<amrex::IntVect>&,
                                 Array<std::string,2*AMREX_SPACEDIM>, int, Real, Real,
                                 const Array<MultiFab,AMREX_SPACEDIM>*);
// When USE_FC_FACTORY=0, u/v/w are eb_aux_
template void solve_with_EB_mlmg (int, Vector<MultiFab>&, Vector<MultiFab>&,
                                 Vector<Array<MultiFab,AMREX_SPACEDIM>>&,
                                 EBFArrayBoxFactory const&,
                                 eb_aux_ const&,
                                 eb_aux_ const&,
                                 eb_aux_ const&,
                                 const Geometry&, const Vector<amrex::IntVect>&,
                                 Array<std::string,2*AMREX_SPACEDIM>, int, Real, Real,
                                 const Array<MultiFab,AMREX_SPACEDIM>*);
