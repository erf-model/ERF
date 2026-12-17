#ifndef ERF_NODAL_RECONSTRUCTION_H_
#define ERF_NODAL_RECONSTRUCTION_H_

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "AMReX.H"
#include "AMReX_Array4.H"
#include "AMReX_BLassert.H"
#include "AMReX_Box.H"
#include "AMReX_FArrayBox.H"
#include "AMReX_GpuDevice.H"
#include "AMReX_Geometry.H"
#include "AMReX_MultiFab.H"
#include "AMReX_ParallelDescriptor.H"
#include "AMReX_Print.H"
#include "AMReX_REAL.H"

#include "ERF_TerrainReconstruction.H"
#include "ERF_NumericalConstants.H"

enum class VariationOperator
{
    FirstDeriv,
    Laplacian
};

/**
 * @brief Convergence and diagnostic information for the reconstruction solve.
 */
struct SolveInfo {
    int  iterations           = 0;     //!< total CG iterations, summed over attempts
    amrex::Real final_residual = zero; //!< CG residual of the accepted solve
    bool converged            = false;
    int  refinements          = 0;     //!< times the regularization had to be raised
    amrex::Real regularization = zero; //!< accepted value of mu

    // Diagnostics on the reconstructed field
    amrex::Real deviation            = zero; //!< max |S - S_ref|
    amrex::Real deviation_cap        = zero; //!< bound imposed on the above
    amrex::Real max_average_error    = zero; //!< max |avg4(S) - T|
    amrex::Real interp_average_error = zero; //!< max |avg4(S_ref) - T|, for comparison
    amrex::Real min_value            = zero; //!< min over nodes of S
    amrex::Real max_value            = zero; //!< max over nodes of S

    // lim4 only: where the limiter acted
    int  n_nodes              = 0;     //!< nodes in the slice
    int  n_clamped            = 0;     //!< nodes clamped to the range of their four cells
    amrex::Real max_clamp      = zero; //!< max |S - s| over those, s the unlimited value
    int  n_extrema            = 0;     //!< nodes kept as smooth extrema beyond that range
    amrex::Real max_extremum   = zero; //!< max distance of those beyond the range
};

/**
 * Reconstruct a nodal field S from data T that lives at w-faces, such that the
 * four-node average of S matches T as closely as a *bounded*, smooth nodal
 * field can.
 *
 * ---------------------------------------------------------------------------
 * Why we do not simply invert the averaging operator
 * ---------------------------------------------------------------------------
 * The four-node averaging operator A,
 *
 *     (A S)(i,j) = 1/4 [ S(i,j) + S(i+1,j) + S(i,j+1) + S(i+1,j+1) ] ,
 *
 * has symbol cos(kx/2) cos(ky/2), which vanishes at the grid Nyquist mode.
 * Inverting A exactly -- e.g. with the back substitution
 *
 *     S(i+1,j+1) = 4 T(i,j) - S(i,j) - S(i+1,j) - S(i,j+1)
 *
 * -- therefore amplifies grid-scale content of T without bound.  The Green's
 * function of that recursion is 4 / [(1+x)(1+y)], a doubly alternating
 * cumulative sum, so a checkerboard component of T of amplitude a produces a
 * nodal response of amplitude a*i*j.  On a 128^2 grid an O(10 m) grid-scale
 * roughness in the WRF terrain thus yields nodal heights that are kilometers
 * away from the WRF terrain, including physically impossible negative
 * elevations (ERF issue #3709).  Adding a free homogeneous solution cannot
 * repair this: the null space of A is spanned by (-1)^i f(j) + (-1)^j g(i),
 * which cannot represent the (-1)^(i+j) i j growth of the particular solution.
 * The failure is silent, because checking that avg4(S) reproduces T is then
 * satisfied by construction.
 *
 * ---------------------------------------------------------------------------
 * What we do instead
 * ---------------------------------------------------------------------------
 * Let S_ref be the direct interpolation of T to the nodes (makeReference) and
 * R = T - A S_ref the part of T that interpolation fails to reproduce.  We
 * solve for a *correction* E to the interpolant,
 *
 *     min_E  || A E - R ||^2 + lambda || V E ||^2 + mu || E ||^2 ,   S = S_ref + E,
 *
 * where V is a roughness operator (first derivative or Laplacian).  The normal
 * equations
 *
 *     ( A^T A + lambda V^T V + mu I ) E = A^T R
 *
 * are symmetric positive definite for any mu > 0, so E exists, is unique, and
 * -- unlike the exact inverse -- is bounded.  Specifically, writing
 * ( A^T A + lambda V^T V + mu I ) E = A^T R and pairing with E gives
 *
 *     || A E ||^2 + lambda || V E ||^2 + mu || E ||^2 <= || A E || || R || ,
 *
 * and since 2 sqrt(mu) ||A E|| ||E|| <= ||A E||^2 + mu ||E||^2, we get the
 * a priori bound
 *
 *     || E || <= || R || / ( 2 sqrt(mu) ) .
 *
 * The correction is therefore controlled by how badly interpolation already
 * fails, never by the conditioning of A.
 *
 * ---------------------------------------------------------------------------
 * Choosing mu
 * ---------------------------------------------------------------------------
 * A single fixed mu cannot serve both smooth and rough terrain: small mu
 * recovers well-resolved features almost exactly but lets rough fields drift
 * far from the interpolant, and large mu does the reverse.  We therefore start
 * from a small mu and raise it until the correction satisfies the pointwise cap
 *
 *     max |E| <= min( 2 max|R| , 1/4 (max T - min T) ) ,
 *
 * i.e. the nodes may not move away from the direct interpolation by more than
 * twice the interpolation misfit, nor by more than a quarter of the relief of
 * the data.  Because ||E|| -> 0 as mu -> infinity the loop always terminates,
 * and on failure we fall back to the interpolant itself.  Smooth terrain keeps
 * the smallest mu and is reproduced to well below the interpolation error;
 * rough terrain is pulled back toward the interpolant instead of blowing up.
 *
 * The averaging error max |avg4(S) - T| returned in SolveInfo is now a genuine
 * diagnostic -- it is no longer satisfied by construction -- and is reported
 * alongside the same quantity for the plain interpolant and the range of S, so
 * callers can sanity check the result.
 */
class NodalReconstruction
{
public:
    using Real = amrex::Real;

    /**
     * @brief Construct a nodal reconstruction object for one horizontal slice.
     *
     * The operator that is inverted is the purely horizontal four-node average,
     * so the only thing that matters about the input is that it carries the
     * w-face staggering; whether the heights come from the wrfinput geopotential
     * at a z-face or from the metgrid surface field HGT_M is irrelevant here.
     *
     * @param w_face_slice_box Box specifying the data region: w-face staggered,
     *                         a single slab at k = 0.
     * @param geom Geometry used for grid spacing and anisotropy weights.
     */
    explicit NodalReconstruction (amrex::Box const& w_face_slice_box,
                                  amrex::Geometry const& geom)
        : m_w_face_slice_box(w_face_slice_box),
          m_ilo(w_face_slice_box.smallEnd(0)),
          m_ihi(w_face_slice_box.bigEnd(0)),
          m_jlo(w_face_slice_box.smallEnd(1)),
          m_jhi(w_face_slice_box.bigEnd(1))
    {
        // These are amrex::Abort rather than throw: an uncaught exception under
        // MPI is std::terminate, which tells the user nothing about what failed.
        if (!w_face_slice_box.ok()) {
            amrex::Abort("NodalReconstruction: w_face_slice_box is empty; the input "
                         "heights were probably never read.");
        }
        if (w_face_slice_box.length(2) != 1) {
            amrex::Abort("NodalReconstruction: w_face_slice_box must contain exactly one z cell.");
        }
        if (w_face_slice_box.smallEnd(2) != 0) {
            amrex::Abort("NodalReconstruction: w_face_slice_box must be a slab at k = 0; "
                         "all fabs are indexed at k = 0.");
        }

        m_nodal_box = amrex::surroundingNodes(w_face_slice_box);
        m_nodal_box.setSmall(2, 0);
        m_nodal_box.setBig(2, 0);

        // Scratch for the operators applied once per CG iteration, sized once
        // here rather than allocated inside every matrix-vector product.
        m_x_edge_box = m_nodal_box; m_x_edge_box.growHi(0,-1);
        m_y_edge_box = m_nodal_box; m_y_edge_box.growHi(1,-1);
        m_interior_nodal_box = m_nodal_box;
        m_interior_nodal_box.grow(0,-1);
        m_interior_nodal_box.grow(1,-1);

        Real const dx = geom.CellSizeArray()[0];
        Real const dy = geom.CellSizeArray()[1];
        if (!(dx > zero) || !(dy > zero)) {
            amrex::Abort("NodalReconstruction: cell sizes must be positive.");
        }

        // Non-dimensional, O(1) stencil weights that respect grid anisotropy.
        // They are unity on an isotropic grid, so the smoothing weight has the
        // same meaning regardless of the mesh spacing.
        Real const h = std::min(dx,dy);
        m_gx  = h / dx;
        m_gy  = h / dy;
        m_gxx = m_gx * m_gx;
        m_gyy = m_gy * m_gy;
    }

    [[nodiscard]] amrex::Box const& nodalBox () const noexcept {
        return m_nodal_box;
    }

    /**
     * Direct interpolation of the w-face data to the nodes: the average of the
     * (up to four) w-faces that touch each node, with edge and corner nodes
     * taking the average of the w-faces that exist.  This is the field the
     * solve corrects, and the field it falls back to.
     */
    [[nodiscard]] amrex::FArrayBox makeReference (amrex::FArrayBox const& T) const
    {
        /**
         * @brief Local storage for the reference nodal field.
         */
        amrex::FArrayBox R(m_nodal_box,1,amrex::The_Managed_Arena());
        auto const T_arr = T.const_array();
        auto const R_arr = R.array();

        for (int j=m_jlo; j<=m_jhi+1; ++j) {
            int const jm = std::max(m_jlo, std::min(j-1, m_jhi));
            int const jp = std::max(m_jlo, std::min(j  , m_jhi));
            for (int i=m_ilo; i<=m_ihi+1; ++i) {
                int const im = std::max(m_ilo, std::min(i-1, m_ihi));
                int const ip = std::max(m_ilo, std::min(i  , m_ihi));
                R_arr(i,j,0) = fourth * ( T_arr(im,jm,0) + T_arr(ip,jm,0)
                                        + T_arr(im,jp,0) + T_arr(ip,jp,0) );
            }
        }
        return R;
    }

    /**
     * Solve the regularized least-squares problem described above.
     *
     * \param T                  w-face data to be matched
     * \param reference          the interpolant to correct (see makeReference)
     * \param var_op             roughness operator used as the smoothness prior
     * \param relative_tolerance CG stopping tolerance
     * \param smoothing          lambda; weight of the roughness penalty
     * \param min_regularization smallest mu tried; raised by factors of four
     *                           until the correction respects its cap
     * \param max_iterations     CG iteration cap per attempt
     */
    [[nodiscard]] std::pair<amrex::FArrayBox,SolveInfo>
    solve (amrex::FArrayBox const& T,
           amrex::FArrayBox const& reference,
           VariationOperator var_op,
           Real relative_tolerance  = Real(1.e-10),
           Real smoothing           = Real(1.e-2),
           Real min_regularization  = Real(2.5e-4),
           int  max_iterations      = 1000)
    {
        if (!(smoothing > zero)) {
            amrex::Abort("NodalReconstruction: smoothing weight must be positive.");
        }
        if (!(min_regularization > zero)) {
            // With mu == 0 the operator can be singular: the roughness penalty
            // alone does not control every mode (the Laplacian penalty, for
            // instance, is blind to bilinear and discrete-harmonic fields).
            amrex::Abort("NodalReconstruction: regularization must be positive.");
        }

        m_var_op = var_op;
        m_lambda = smoothing;

        m_w_face_scratch.resize(m_w_face_slice_box ,1,amrex::The_Managed_Arena());
        m_nd_scratch.resize(m_nodal_box,1,amrex::The_Managed_Arena());
        m_difx.resize(m_x_edge_box,1,amrex::The_Managed_Arena());
        m_dify.resize(m_y_edge_box,1,amrex::The_Managed_Arena());
        if (m_interior_nodal_box.ok()) {
            m_lap.resize(m_interior_nodal_box,1,amrex::The_Managed_Arena());
        }

        SolveInfo info;

        // Misfit of the plain interpolation, and the cap it earns the solve.
        /**
         * @brief Local storage for the interpolation misfit.
         */
        amrex::FArrayBox misfit(m_w_face_slice_box,1,amrex::The_Managed_Arena());
        Real misfit_max = zero;
        Real t_min      =  std::numeric_limits<Real>::max();
        Real t_max      = -std::numeric_limits<Real>::max();
        {
            applyA(reference,misfit);
            auto const T_arr = T.const_array();
            auto const m_arr = misfit.array();
            for (int j=m_jlo; j<=m_jhi; ++j) {
                for (int i=m_ilo; i<=m_ihi; ++i) {
                    m_arr(i,j,0) = T_arr(i,j,0) - m_arr(i,j,0);
                    misfit_max = std::max(misfit_max, std::abs(m_arr(i,j,0)));
                    t_min      = std::min(t_min, T_arr(i,j,0));
                    t_max      = std::max(t_max, T_arr(i,j,0));
                }
            }
        }
        info.interp_average_error = misfit_max;
        info.deviation_cap = std::min(deviation_factor * misfit_max,
                                      relief_factor * (t_max - t_min));

        // rhs = A^T (T - A S_ref); the correction solves M E = rhs from E = 0.
        /**
         * @brief Local storage for the right-hand side of the normal equations.
         */
        amrex::FArrayBox rhs(m_nodal_box,1,amrex::The_Managed_Arena());
        applyAT(misfit,rhs);

        /**
         * @brief Local storage for the nodal correction.
         */
        amrex::FArrayBox E(m_nodal_box,1,amrex::The_Managed_Arena());
        /**
         * @brief Local storage for the reconstructed nodal field.
         */
        amrex::FArrayBox S(m_nodal_box,1,amrex::The_Managed_Arena());

        m_mu = min_regularization;
        bool accepted = false;
        for (int attempt=0; attempt<max_attempts; ++attempt) {
            SolveInfo attempt_info = conjugateGradient(rhs,E,relative_tolerance,max_iterations);
            info.iterations += attempt_info.iterations;
            info.final_residual = attempt_info.final_residual;
            info.converged      = attempt_info.converged;

            info.deviation = maxAbs(E);
            if (info.deviation <= info.deviation_cap) { accepted = true; break; }

            m_mu *= mu_growth;
            ++info.refinements;
        }

        if (accepted) {
            auto const S_arr = S.array();
            auto const r_arr = reference.const_array();
            auto const E_arr = E.const_array();
            for (int j=m_jlo; j<=m_jhi+1; ++j) {
                for (int i=m_ilo; i<=m_ihi+1; ++i) {
                    S_arr(i,j,0) = r_arr(i,j,0) + E_arr(i,j,0);
                }
            }
        } else {
            // Should not happen -- ||E|| -> 0 as mu -> infinity -- but if it
            // does, the interpolant is a safe, bounded answer.
            S.copy<amrex::RunOn::Host>(reference,0,0,1);
            info.deviation = zero;
        }
        info.regularization = m_mu;

        computeDiagnostics(T,S,info);
        return {std::move(S),info};
    }

    //! max_ij | avg4(S) - T |
    [[nodiscard]] Real maxAverageError (amrex::FArrayBox const& T,
                                        amrex::FArrayBox const& S) const
    {
        auto const T_arr = T.const_array();
        auto const S_arr = S.const_array();
        Real err = zero;
        for (int j=m_jlo; j<=m_jhi; ++j) {
            for (int i=m_ilo; i<=m_ihi; ++i) {
                Real const avg = fourth * ( S_arr(i  ,j  ,0) + S_arr(i+1,j  ,0)
                                          + S_arr(i  ,j+1,0) + S_arr(i+1,j+1,0) );
                err = std::max(err, std::abs(avg - T_arr(i,j,0)));
            }
        }
        return err;
    }

    [[nodiscard]] Real totalSquaredVariation (amrex::FArrayBox const& S) const
    {
        auto const S_arr = S.const_array();
        Real value = zero;

        for (int j=m_jlo; j<=m_jhi+1; ++j) {
            for (int i=m_ilo; i<=m_ihi; ++i) {
                Real const d = S_arr(i+1,j,0) - S_arr(i,j,0);
                value += d*d;
            }
        }
        for (int j=m_jlo; j<=m_jhi; ++j) {
            for (int i=m_ilo; i<=m_ihi+1; ++i) {
                Real const d = S_arr(i,j+1,0) - S_arr(i,j,0);
                value += d*d;
            }
        }
        return value;
    }

private:
    //! The correction may not move a node further from the direct interpolation
    //! than this multiple of the interpolation misfit ...
    static constexpr amrex::Real deviation_factor = amrex::Real(2.0);
    //! ... nor than this fraction of the relief of the data.
    static constexpr amrex::Real relief_factor    = amrex::Real(0.25);
    //! Factor by which mu is raised when the cap is violated, and the number of
    //! times we are willing to do so.
    static constexpr amrex::Real mu_growth        = amrex::Real(4.0);
    static constexpr int         max_attempts     = 24;

    amrex::Box m_w_face_slice_box;
    amrex::Box m_nodal_box;
    amrex::Box m_x_edge_box;
    amrex::Box m_y_edge_box;
    amrex::Box m_interior_nodal_box;
    int m_ilo=0;
    int m_ihi=-1;
    int m_jlo=0;
    int m_jhi=-1;
    amrex::Real m_gx  = one;
    amrex::Real m_gy  = one;
    amrex::Real m_gxx = one;
    amrex::Real m_gyy = one;
    amrex::Real m_lambda = zero;
    amrex::Real m_mu     = zero;
    VariationOperator m_var_op = VariationOperator::FirstDeriv;

    mutable amrex::FArrayBox m_w_face_scratch;
    mutable amrex::FArrayBox m_nd_scratch;
    //! Scratch for the roughness operators, which are applied once per CG
    //! iteration; sized in solve() so the iteration itself never allocates.
    mutable amrex::FArrayBox m_difx;
    mutable amrex::FArrayBox m_dify;
    mutable amrex::FArrayBox m_lap;

    //! (A S)(i,j) = 1/4 [ S(i,j) + S(i+1,j) + S(i,j+1) + S(i+1,j+1) ]
    /**
     * @brief Apply the four-node averaging operator A.
     * @param[in] S Nodal field to be averaged.
     * @param[out] T Resulting w-face field.
     */
    void applyA (amrex::FArrayBox const& S,
                 amrex::FArrayBox& T) const
    {
        auto const S_arr = S.const_array();
        auto const T_arr = T.array();
        for (int j=m_jlo; j<=m_jhi; ++j) {
            for (int i=m_ilo; i<=m_ihi; ++i) {
                T_arr(i,j,0) = fourth * ( S_arr(i  ,j  ,0) + S_arr(i+1,j  ,0)
                                        + S_arr(i  ,j+1,0) + S_arr(i+1,j+1,0) );
            }
        }
    }

    //! Adjoint of applyA: scatter each w-face value to its four nodes.
    /**
     * @brief Apply the adjoint of the averaging operator A.
     * @param[in] T W-face field to be scattered.
     * @param[out] R Resulting nodal field.
     */
    void applyAT (amrex::FArrayBox const& T,
                  amrex::FArrayBox& R) const
    {
        R.setVal<amrex::RunOn::Host>(zero);
        auto const T_arr = T.const_array();
        auto const R_arr = R.array();
        for (int j=m_jlo; j<=m_jhi; ++j) {
            for (int i=m_ilo; i<=m_ihi; ++i) {
                Real const q = fourth * T_arr(i,j,0);
                R_arr(i  ,j  ,0) += q;
                R_arr(i+1,j  ,0) += q;
                R_arr(i  ,j+1,0) += q;
                R_arr(i+1,j+1,0) += q;
            }
        }
    }

    /**
     * @brief Compute the first derivatives of the nodal field.
     * @param[in] S Nodal field.
     * @param[out] difx Resulting x-derivatives.
     * @param[out] dify Resulting y-derivatives.
     */
    void applyD (amrex::FArrayBox const& S,
                 amrex::FArrayBox& difx,
                 amrex::FArrayBox& dify) const
    {
        difx.setVal<amrex::RunOn::Host>(zero);
        dify.setVal<amrex::RunOn::Host>(zero);

        auto const S_arr    = S.const_array();
        auto const difx_arr = difx.array();
        auto const dify_arr = dify.array();

        for (int j = m_jlo; j <= m_jhi + 1; ++j) {
            for (int i = m_ilo; i <= m_ihi; ++i) {
                difx_arr(i, j, 0) = m_gx * ( S_arr(i+1, j, 0) - S_arr(i, j, 0) );
            }
        }

        for (int j = m_jlo; j <= m_jhi; ++j) {
            for (int i = m_ilo; i <= m_ihi + 1; ++i) {
                dify_arr(i, j, 0) = m_gy * ( S_arr(i, j+1, 0) - S_arr(i, j, 0) );
            }
        }
    }

    /**
     * @brief Apply the adjoint of the derivative operator.
     * @param[in] difx X-derivatives.
     * @param[in] dify Y-derivatives.
     * @param[out] R Resulting nodal field.
     */
    void applyDT (amrex::FArrayBox const& difx,
                  amrex::FArrayBox const& dify,
                  amrex::FArrayBox& R) const
    {
        R.setVal<amrex::RunOn::Host>(zero);

        auto const qx_arr = difx.const_array();
        auto const qy_arr = dify.const_array();
        auto const R_arr  = R.array();

        for (int j = m_jlo; j <= m_jhi + 1; ++j) {
            for (int i = m_ilo; i <= m_ihi; ++i) {
                R_arr(i  , j, 0) -= m_gx * qx_arr(i, j, 0);
                R_arr(i+1, j, 0) += m_gx * qx_arr(i, j, 0);
            }
        }

        for (int j = m_jlo; j <= m_jhi; ++j) {
            for (int i = m_ilo; i <= m_ihi + 1; ++i) {
                R_arr(i, j  , 0) -= m_gy * qy_arr(i, j, 0);
                R_arr(i, j+1, 0) += m_gy * qy_arr(i, j, 0);
            }
        }
    }

    /**
     * @brief Apply the product of the derivative operator and its adjoint.
     * @param[in] S Nodal field.
     * @param[out] R Resulting nodal field.
     */
    void applyDTD (amrex::FArrayBox const& S,
                   amrex::FArrayBox& R) const
    {
        // m_difx/m_dify are sized once in solve(); this routine runs once per CG
        // iteration, so allocating here would allocate O(iterations) times.
        applyD(S, m_difx, m_dify);
        applyDT(m_difx, m_dify, R);
    }

    /**
     * @brief Apply the Laplacian operator to a nodal field.
     * @param[in] S Nodal field.
     * @param[out] lap Resulting Laplacian field.
     */
    void applyL (amrex::FArrayBox const& S,
                 amrex::FArrayBox& lap) const
    {
        lap.setVal<amrex::RunOn::Host>(zero);

        auto const S_arr   = S.const_array();
        auto const lap_arr = lap.array();

        for (int j = m_jlo + 1; j <= m_jhi; ++j) {
            for (int i = m_ilo + 1; i <= m_ihi; ++i) {
                lap_arr(i, j, 0) = m_gxx * (         S_arr(i+1, j  , 0)
                                            - two *  S_arr(i  , j  , 0)
                                                   + S_arr(i-1, j  , 0) )
                                 + m_gyy * (         S_arr(i  , j+1, 0)
                                            - two *  S_arr(i  , j  , 0)
                                                   + S_arr(i  , j-1, 0) );
            }
        }
    }

    /**
     * @brief Apply the adjoint of the Laplacian operator.
     * @param[in] lap Laplacian field.
     * @param[out] R Resulting nodal field.
     */
    void applyLT (amrex::FArrayBox const& lap,
                  amrex::FArrayBox& R) const
    {
        R.setVal<amrex::RunOn::Host>(zero);

        auto const q_arr = lap.const_array();
        auto const R_arr = R.array();

        for (int j = m_jlo + 1; j <= m_jhi; ++j) {
            for (int i = m_ilo + 1; i <= m_ihi; ++i) {
                const amrex::Real val = q_arr(i, j, 0);
                R_arr(i-1, j  , 0) += m_gxx * val;
                R_arr(i+1, j  , 0) += m_gxx * val;
                R_arr(i  , j-1, 0) += m_gyy * val;
                R_arr(i  , j+1, 0) += m_gyy * val;
                R_arr(i  , j  , 0) -= two * (m_gxx + m_gyy) * val;
            }
        }
    }

    /**
     * @brief Apply the product of the Laplacian operator and its adjoint.
     * @param[in] S Nodal field.
     * @param[out] R Resulting nodal field.
     */
    void applyLTL (amrex::FArrayBox const& S,
                   amrex::FArrayBox& R) const
    {
        if (!m_interior_nodal_box.ok()) {
            // Fewer than two cells in a direction: there is no interior node to
            // evaluate the Laplacian at.  mu keeps the operator definite.
            R.setVal<amrex::RunOn::Host>(zero);
            return;
        }
        // m_lap is sized once in solve(); see the note in applyDTD.
        applyL(S, m_lap);
        applyLT(m_lap, R);
    }

    /**
     * @brief Apply the selected variation operator (first derivative or Laplacian).
     * @param[in] S Nodal field.
     * @param[out] R Resulting nodal field.
     */
    void applyVariationOperator (amrex::FArrayBox const& S,
                                 amrex::FArrayBox& R) const
    {
        switch (m_var_op) {
        case VariationOperator::FirstDeriv:
            applyDTD(S, R);
            break;

        case VariationOperator::Laplacian:
            applyLTL(S, R);
            break;

        default:
            amrex::Abort("NodalReconstruction: unsupported variation operator.");
        }
    }

    //! R = ( A^T A + lambda V^T V + mu I ) S
    /**
     * @brief Apply the full system operator M = A^T A + lambda V^T V + mu I.
     * @param[in] S Nodal field.
     * @param[out] R Resulting nodal field.
     */
    void applyM (amrex::FArrayBox const& S,
                 amrex::FArrayBox& R) const
    {
        applyA(S,m_w_face_scratch);
        applyAT(m_w_face_scratch,R);
        applyVariationOperator(S,m_nd_scratch);

        auto const R_arr = R.array();
        auto const v_arr = m_nd_scratch.const_array();
        auto const S_arr = S.const_array();
        for (int j=m_jlo; j<=m_jhi+1; ++j) {
            for (int i=m_ilo; i<=m_ihi+1; ++i) {
                R_arr(i,j,0) += m_lambda * v_arr(i,j,0) + m_mu * S_arr(i,j,0);
            }
        }
    }

    /**
     * Diagonal of M, assembled by accumulating the square of every stencil
     * coefficient that touches a node.  Used as a Jacobi preconditioner.
     */
    void computeDiagonal (amrex::FArrayBox& diag) const
    {
        diag.setVal<amrex::RunOn::Host>(m_mu);
        auto const d_arr = diag.array();

        // A^T A: each incident cell contributes (1/4)^2
        Real const qa = fourth * fourth;
        for (int j=m_jlo; j<=m_jhi; ++j) {
            for (int i=m_ilo; i<=m_ihi; ++i) {
                d_arr(i  ,j  ,0) += qa;
                d_arr(i+1,j  ,0) += qa;
                d_arr(i  ,j+1,0) += qa;
                d_arr(i+1,j+1,0) += qa;
            }
        }

        // lambda V^T V
        if (m_var_op == VariationOperator::FirstDeriv) {
            Real const qx = m_lambda * m_gx * m_gx;
            Real const qy = m_lambda * m_gy * m_gy;
            for (int j=m_jlo; j<=m_jhi+1; ++j) {
                for (int i=m_ilo; i<=m_ihi; ++i) {
                    d_arr(i  ,j,0) += qx;
                    d_arr(i+1,j,0) += qx;
                }
            }
            for (int j=m_jlo; j<=m_jhi; ++j) {
                for (int i=m_ilo; i<=m_ihi+1; ++i) {
                    d_arr(i,j  ,0) += qy;
                    d_arr(i,j+1,0) += qy;
                }
            }
        } else {
            Real const qx = m_lambda * m_gxx * m_gxx;
            Real const qy = m_lambda * m_gyy * m_gyy;
            Real const qc = m_lambda * four * (m_gxx + m_gyy) * (m_gxx + m_gyy);
            for (int j=m_jlo+1; j<=m_jhi; ++j) {
                for (int i=m_ilo+1; i<=m_ihi; ++i) {
                    d_arr(i-1,j  ,0) += qx;
                    d_arr(i+1,j  ,0) += qx;
                    d_arr(i  ,j-1,0) += qy;
                    d_arr(i  ,j+1,0) += qy;
                    d_arr(i  ,j  ,0) += qc;
                }
            }
        }
    }

    /**
     * @brief Compute diagnostic metrics for the reconstructed nodal field.
     * @param[in] T W-face data.
     * @param[in] S Reconstructed nodal field.
     * @param[in,out] info Structure to store diagnostics.
     */
    void computeDiagnostics (amrex::FArrayBox const& T,
                             amrex::FArrayBox const& S,
                             SolveInfo& info) const
    {
        auto const S_arr = S.const_array();
        Real smin =  std::numeric_limits<Real>::max();
        Real smax = -std::numeric_limits<Real>::max();
        for (int j=m_jlo; j<=m_jhi+1; ++j) {
            for (int i=m_ilo; i<=m_ihi+1; ++i) {
                smin = std::min(smin, S_arr(i,j,0));
                smax = std::max(smax, S_arr(i,j,0));
            }
        }
        info.min_value = smin;
        info.max_value = smax;
        info.max_average_error = maxAverageError(T,S);
    }

    [[nodiscard]] Real maxAbs (amrex::FArrayBox const& F) const
    {
        auto const F_arr = F.const_array();
        Real v = zero;
        for (int j=m_jlo; j<=m_jhi+1; ++j) {
            for (int i=m_ilo; i<=m_ihi+1; ++i) {
                v = std::max(v, std::abs(F_arr(i,j,0)));
            }
        }
        return v;
    }

    //! Jacobi-preconditioned conjugate gradient on the SPD operator M.
    //! x is both the initial guess and the result; it is reset to zero here
    //! because every attempt restarts the correction from the interpolant.
    [[nodiscard]] SolveInfo conjugateGradient (amrex::FArrayBox const& rhs,
                                               amrex::FArrayBox& x,
                                               Real relative_tolerance,
                                               int max_iterations) const
    {
        /**
         * @brief Local storage for the operator diagonal.
         */
        amrex::FArrayBox diag(m_nodal_box,1,amrex::The_Managed_Arena());
        computeDiagonal(diag);

        /**
         * @brief Local storage for the residual.
         */
        amrex::FArrayBox r (m_nodal_box,1,amrex::The_Managed_Arena());
        /**
         * @brief Local storage for the preconditioned residual.
         */
        amrex::FArrayBox z (m_nodal_box,1,amrex::The_Managed_Arena());
        /**
         * @brief Local storage for the search direction.
         */
        amrex::FArrayBox p (m_nodal_box,1,amrex::The_Managed_Arena());
        /**
         * @brief Local storage for the product of the operator and the search direction.
         */
        amrex::FArrayBox Mp(m_nodal_box,1,amrex::The_Managed_Arena());

        x.setVal<amrex::RunOn::Host>(zero);
        r.copy<amrex::RunOn::Host>(rhs,0,0,1);   // r = rhs - M*0
        applyJacobi(diag,r,z);
        p.copy<amrex::RunOn::Host>(z,0,0,1);

        Real rz = dot(r,z);
        Real const initial = std::sqrt(dot(r,r));
        Real const tol = relative_tolerance * std::max({initial,one});

        SolveInfo info;
        info.final_residual = initial;
        if (initial <= tol) {
            info.converged = true;
            return info;
        }

        for (int it=0; it<max_iterations; ++it) {
            applyM(p,Mp);
            Real const pMp = dot(p,Mp);
            if (!(pMp > zero) || !std::isfinite(pMp)) {
                amrex::Abort("NodalReconstruction: CG curvature failure.");
            }

            Real const alpha = rz/pMp;
            {
                auto const x_arr  = x.array();
                auto const r_arr  = r.array();
                auto const p_arr  = p.const_array();
                auto const Mp_arr = Mp.const_array();
                for (int j=m_jlo; j<=m_jhi+1; ++j) {
                    for (int i=m_ilo; i<=m_ihi+1; ++i) {
                        x_arr(i,j,0) += alpha * p_arr(i,j,0);
                        r_arr(i,j,0) -= alpha * Mp_arr(i,j,0);
                    }
                }
            }

            info.iterations = it+1;
            info.final_residual = std::sqrt(dot(r,r));
            if (info.final_residual <= tol) {
                info.converged = true;
                return info;
            }

            applyJacobi(diag,r,z);
            Real const rz_new = dot(r,z);
            Real const beta = rz_new/rz;
            {
                auto const p_arr = p.array();
                auto const z_arr = z.const_array();
                for (int j=m_jlo; j<=m_jhi+1; ++j) {
                    for (int i=m_ilo; i<=m_ihi+1; ++i) {
                        p_arr(i,j,0) = z_arr(i,j,0) + beta * p_arr(i,j,0);
                    }
                }
            }
            rz = rz_new;
        }
        return info;
    }

    /**
     * @brief Apply the Jacobi preconditioner.
     * @param[in] diag Operator diagonal.
     * @param[in] r Residual field.
     * @param[out] z Preconditioned residual field.
     */
    void applyJacobi (amrex::FArrayBox const& diag,
                      amrex::FArrayBox const& r,
                      amrex::FArrayBox& z) const
    {
        auto const d_arr = diag.const_array();
        auto const r_arr = r.const_array();
        auto const z_arr = z.array();
        for (int j=m_jlo; j<=m_jhi+1; ++j) {
            for (int i=m_ilo; i<=m_ihi+1; ++i) {
                z_arr(i,j,0) = r_arr(i,j,0) / d_arr(i,j,0);
            }
        }
    }

    [[nodiscard]] Real dot (amrex::FArrayBox const& a,
                            amrex::FArrayBox const& b) const
    {
        auto const a_arr = a.const_array();
        auto const b_arr = b.const_array();
        Real v = zero;
        for (int j=m_jlo; j<=m_jhi+1; ++j) {
            for (int i=m_ilo; i<=m_ihi+1; ++i) {
                v += a_arr(i,j,0) * b_arr(i,j,0);
            }
        }
        return v;
    }
};

/**
 * Exactly de-average one line.
 *
 * Given cell values t(0..n-1), produce node values s(0..n) satisfying
 *
 *     1/2 ( s(k) + s(k+1) ) = t(k),    k = 0 .. n-1
 *
 * exactly.  The system is underdetermined by exactly one degree of freedom: the
 * recursion s(k+1) = 2 t(k) - s(k) solves it for any seed, and changing the seed
 * adds the sawtooth (-1)^k, which the averaging operator annihilates.  So the
 * seed is free, and it is chosen here in closed form to minimize the
 * first-difference energy sum_k ( s(k+1) - s(k) )^2 along the line, i.e. to leave
 * as little of that sawtooth in the answer as the constraint permits.
 *
 * \param[in]  t cell values, length n
 * \param[in]  n number of cells
 * \param[out] s node values, length n+1
 */
inline void
deaverage_line (amrex::Real const* t, int n, amrex::Real* s)
{
    using amrex::Real;

    // Particular solution, seeded at zero.
    s[0] = zero;
    for (int k(0); k<n; ++k) { s[k+1] = two*t[k] - s[k]; }

    // With s(k) = (-1)^k s0 + p(k) we have s(k+1) - s(k) = -2 (-1)^k s0 + dp(k),
    //    and minimizing the sum of squares of that over s0 gives the closed form
    //    s0 = sum_k (-1)^k dp(k) / (2n).
    Real acc(zero), sgn(one);
    for (int k(0); k<n; ++k) { acc += sgn * (s[k+1] - s[k]); sgn = -sgn; }
    Real const s0 = acc / (two * static_cast<Real>(n));

    sgn = one;
    for (int k(0); k<=n; ++k) { s[k] += sgn * s0; sgn = -sgn; }
}

/**
 * Exactly de-average one horizontal slice: find nodal S with avg4(S) = T to
 * round-off, rather than the closest such field a smoothness prior will allow.
 *
 * The four-node averaging operator is a tensor product of two one-dimensional
 * two-point averages, A = Ax (x) Ay.  Each of those is surjective -- the line
 * recursion above always solves -- so A is surjective and an exact solution
 * always exists; the system is underdetermined, not inconsistent, with
 * (nx+1)(ny+1) unknowns against nx*ny equations.  Separability means it can be
 * solved in two sweeps: first Ay U = T for U (cell-centered in x, nodal in y),
 * then Ax S = U.  Both are O(N) and non-iterative.
 *
 * What cannot be removed is grid-scale structure.  The null space is spanned by
 * (-1)^i a(j) + (-1)^j b(i), in which a does not vary with i, so the amplitude of
 * the sawtooth cannot be varied along a line; rough terrain anywhere on a line
 * leaves a signature everywhere on it.  Minimizing the first-difference energy
 * line by line, as deaverage_line does, exhausts that freedom -- a globally
 * coupled optimization over the whole null space was measured to give no further
 * improvement.  The caller is therefore responsible for deciding whether the
 * result is usable as terrain, and for falling back if it is not.
 *
 * \param[in] w_face_box box of the w-face slice
 * \param[in] z_w_face   w-face heights on \p w_face_box
 * \param[in] z_ref      direct interpolation of \p z_w_face to the nodes, for diagnostics only
 * \return the nodal heights and the diagnostics describing them
 */
inline std::pair<amrex::FArrayBox,SolveInfo>
deaverage_nodal_slice (amrex::Box const& w_face_box,
                       amrex::FArrayBox const& z_w_face,
                       amrex::FArrayBox const& z_ref)
{
    using amrex::Real;

    amrex::Box nd_box = amrex::surroundingNodes(w_face_box);
    nd_box.setSmall(2,0);
    nd_box.setBig(2,0);

    amrex::FArrayBox S(nd_box, 1, amrex::The_Managed_Arena());

    int const ilo = w_face_box.smallEnd(0), ihi = w_face_box.bigEnd(0);
    int const jlo = w_face_box.smallEnd(1), jhi = w_face_box.bigEnd(1);
    int const nx  = ihi - ilo + 1;
    int const ny  = jhi - jlo + 1;

    auto const T_arr = z_w_face.const_array();
    auto const R_arr = z_ref.const_array();
    auto const S_arr = S.array();

    // U is the x-average of S, so it is cell-centered in x and nodal in y.
    std::vector<Real> U(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny+1));
    std::vector<Real> tline(static_cast<std::size_t>(std::max(nx,ny)));
    std::vector<Real> sline(static_cast<std::size_t>(std::max(nx,ny)+1));

    // Sweep 1: Ay U = T, one line in y per x-cell.
    for (int i(0); i<nx; ++i) {
        for (int j(0); j<ny; ++j) { tline[static_cast<std::size_t>(j)] = T_arr(ilo+i,jlo+j,0); }
        deaverage_line(tline.data(), ny, sline.data());
        for (int j(0); j<=ny; ++j) {
            U[static_cast<std::size_t>(i)*static_cast<std::size_t>(ny+1) +
              static_cast<std::size_t>(j)] = sline[static_cast<std::size_t>(j)];
        }
    }

    // Sweep 2: Ax S = U, one line in x per y-node.
    for (int j(0); j<=ny; ++j) {
        for (int i(0); i<nx; ++i) {
            tline[static_cast<std::size_t>(i)] =
                U[static_cast<std::size_t>(i)*static_cast<std::size_t>(ny+1) +
                  static_cast<std::size_t>(j)];
        }
        deaverage_line(tline.data(), nx, sline.data());
        for (int i(0); i<=nx; ++i) { S_arr(ilo+i,jlo+j,0) = sline[static_cast<std::size_t>(i)]; }
    }

    SolveInfo info;
    info.converged      = true;
    info.iterations     = 0;
    info.refinements    = 0;
    info.regularization = zero;
    info.deviation_cap  = zero;
    info.min_value      =  std::numeric_limits<Real>::max();
    info.max_value      = -std::numeric_limits<Real>::max();

    for (int j(jlo); j<=jhi+1; ++j) {
        for (int i(ilo); i<=ihi+1; ++i) {
            Real const v = S_arr(i,j,0);
            info.min_value = std::min(info.min_value, v);
            info.max_value = std::max(info.max_value, v);
            info.deviation = std::max(info.deviation, std::abs(v - R_arr(i,j,0)));
        }
    }
    for (int j(jlo); j<=jhi; ++j) {
        for (int i(ilo); i<=ihi; ++i) {
            Real const a4 = fourth * ( S_arr(i,j,0) + S_arr(i+1,j,0)
                                     + S_arr(i,j+1,0) + S_arr(i+1,j+1,0) );
            Real const r4 = fourth * ( R_arr(i,j,0) + R_arr(i+1,j,0)
                                     + R_arr(i,j+1,0) + R_arr(i+1,j+1,0) );
            info.max_average_error    = std::max(info.max_average_error,
                                                 std::abs(a4 - T_arr(i,j,0)));
            info.interp_average_error = std::max(info.interp_average_error,
                                                 std::abs(r4 - T_arr(i,j,0)));
        }
    }
    info.final_residual = info.max_average_error;

    return {std::move(S), info};
}

/**
 * The fourth-order value at the interface between cells a[2] and a[3], from the six
 * cells a[0..5] around it, limited so that it is a new extremum only where the data
 * resolve one.
 *
 * Inside the range of a[2] and a[3] the value is used as it is.  Outside that range it
 * is kept only at a smooth extremum: the second differences of the six cells and the
 * one implied by the value itself all have the same sign, and the four cell second
 * differences agree to within a factor of 1.5.  It is then bounded by 1.25 times the
 * smallest of them, as in Colella & Sekora (2008), extended to six cells as in
 * McCorquodale & Colella (2011).  Otherwise it is clamped to the range of a[2] and a[3].
 *
 * The six-cell sign test is what keeps a two-cell ocean inlet at sea level: over
 * four cells its averages look like a valley whose floor is below them.  The factor
 * of 1.5 does the same when the inlet's walls themselves curve upward.  Extrema
 * narrower than about five cells fail it and are clamped.
 */
inline amrex::Real
lim4_interface (amrex::Real const* a) noexcept
{
    using amrex::Real;

    Real const s  = ( Real(7.0) * (a[2] + a[3]) - (a[1] + a[4]) ) / Real(12.0);
    Real const lo = std::min(a[2], a[3]);
    Real const hi = std::max(a[2], a[3]);
    if (s >= lo && s <= hi) { return s; }

    // Outside [lo, hi] means s != (a[2] + a[3])/2, so d2s is not zero
    Real const d2s = Real(3.0) * (a[2] - Real(2.0) * s + a[3]);
    bool same_sign = true;
    Real d2_min = std::numeric_limits<Real>::max();
    Real d2_max = zero;
    for (int k(1); k<=4; ++k) {
        Real const d2 = a[k-1] - Real(2.0) * a[k] + a[k+1];
        same_sign = same_sign && (d2 * d2s > zero);
        d2_min = std::min(d2_min, std::abs(d2));
        d2_max = std::max(d2_max, std::abs(d2));
    }
    if (same_sign && d2_max <= Real(1.5) * d2_min) {
        Real const d2_lim = std::min(Real(1.25) * d2_min, std::abs(d2s));
        return Real(0.5) * (a[2] + a[3]) - std::copysign(d2_lim, d2s) / Real(6.0);
    }
    return std::min(std::max(s, lo), hi);
}

/**
 * Reconstruct one horizontal slice of nodal heights by treating each w-face height
 * as the average of the terrain over its cell, rather than as the four-node average
 * that the nodes must reproduce.
 *
 * Each node takes the tensor product of the fourth-order interface formula
 *
 *     z(i+1/2) = 7/12 ( T(i) + T(i+1) ) - 1/12 ( T(i-1) + T(i+2) ) ,
 *
 * i.e. weights w = (-1, 7, 7, -1)/12 in each direction over the 4 x 4 cells
 * around it, and is then clamped to the range of the four cells that touch it.
 * The formula is exact when T holds the cell averages of a cubic in each direction.
 * The clamp removes the overshoot that its negative weights produce next to a sharp
 * change, and a node surrounded by flat cells takes their value exactly.  Cells
 * beyond the domain edge are copies of the edge cells.
 *
 * A clamp on its own would also cut off a resolved summit, ridge or valley floor on
 * a node, whose true height lies beyond every cell average around it.  So each node
 * is also built one direction at a time with lim4_interface, which keeps a smooth
 * extremum, and where that gives a value outside the range of the four cells the
 * node takes it.  Everywhere else the node is the clamped value above.
 *
 * Because nothing is inverted there is no null space to excite, so the result has
 * no grid-scale sawtooth.  The price is that avg4(S) no longer reproduces T: on
 * smooth terrain the mismatch is about dx^2/12 times the Laplacian of the terrain,
 * which the true point values of a smooth surface share, and it is larger where
 * the clamp acts.  It is reported, not imposed.
 *
 * \param[in] w_face_box box of the w-face slice
 * \param[in] z_w_face   w-face heights on \p w_face_box
 * \param[in] z_ref      direct interpolation of \p z_w_face to the nodes, for diagnostics only
 * \return the nodal heights and the diagnostics describing them
 */
inline std::pair<amrex::FArrayBox,SolveInfo>
lim4_nodal_slice (amrex::Box const& w_face_box,
                  amrex::FArrayBox const& z_w_face,
                  amrex::FArrayBox const& z_ref)
{
    using amrex::Real;

    amrex::Box nd_box = amrex::surroundingNodes(w_face_box);
    nd_box.setSmall(2,0);
    nd_box.setBig(2,0);

    amrex::FArrayBox S(nd_box, 1, amrex::The_Managed_Arena());

    int const ilo = w_face_box.smallEnd(0), ihi = w_face_box.bigEnd(0);
    int const jlo = w_face_box.smallEnd(1), jhi = w_face_box.bigEnd(1);

    auto const T_arr = z_w_face.const_array();
    auto const R_arr = z_ref.const_array();
    auto const S_arr = S.array();

    SolveInfo info;

    // Weights on cells i-2 .. i+1 of node i
    Real const w[4] = { -one/Real(12.0), Real(7.0)/Real(12.0),
                        Real(7.0)/Real(12.0), -one/Real(12.0) };

    for (int j(jlo); j<=jhi+1; ++j) {
        for (int i(ilo); i<=ihi+1; ++i) {
            Real s(zero);
            for (int b(0); b<4; ++b) {
                int const jj = std::max(std::min(j-2+b,jhi),jlo);
                for (int a(0); a<4; ++a) {
                    int const ii = std::max(std::min(i-2+a,ihi),ilo);
                    s += w[a] * w[b] * T_arr(ii,jj,0);
                }
            }

            int const im = std::max(i-1,ilo), ip = std::min(i,ihi);
            int const jm = std::max(j-1,jlo), jp = std::min(j,jhi);
            Real const tmin = std::min(std::min(T_arr(im,jm,0), T_arr(ip,jm,0)),
                                       std::min(T_arr(im,jp,0), T_arr(ip,jp,0)));
            Real const tmax = std::max(std::max(T_arr(im,jm,0), T_arr(ip,jm,0)),
                                       std::max(T_arr(im,jp,0), T_arr(ip,jp,0)));

            Real const clamped = std::min(std::max(s, tmin), tmax);
            S_arr(i,j,0) = clamped;

            // The same reconstruction one direction at a time, keeping smooth extrema:
            // y-interface values in the six columns around the node, then x
            Real q[6];
            for (int a(0); a<6; ++a) {
                int const ii = std::max(std::min(i-3+a,ihi),ilo);
                Real col[6];
                for (int b(0); b<6; ++b) {
                    int const jj = std::max(std::min(j-3+b,jhi),jlo);
                    col[b] = T_arr(ii,jj,0);
                }
                q[a] = lim4_interface(col);
            }
            Real const e = lim4_interface(q);
            if (e < tmin || e > tmax) {
                S_arr(i,j,0) = e;
                ++info.n_extrema;
                info.max_extremum = std::max(info.max_extremum, std::abs(e - clamped));
            } else if (clamped != s) {
                ++info.n_clamped;
                info.max_clamp = std::max(info.max_clamp, std::abs(s - clamped));
            }
        }
    }
    info.n_nodes = static_cast<int>(nd_box.numPts());

    info.converged      = true;
    info.iterations     = 0;
    info.refinements    = 0;
    info.regularization = zero;
    info.deviation_cap  = zero;
    info.min_value      =  std::numeric_limits<Real>::max();
    info.max_value      = -std::numeric_limits<Real>::max();

    for (int j(jlo); j<=jhi+1; ++j) {
        for (int i(ilo); i<=ihi+1; ++i) {
            Real const v = S_arr(i,j,0);
            info.min_value = std::min(info.min_value, v);
            info.max_value = std::max(info.max_value, v);
            info.deviation = std::max(info.deviation, std::abs(v - R_arr(i,j,0)));
        }
    }
    for (int j(jlo); j<=jhi; ++j) {
        for (int i(ilo); i<=ihi; ++i) {
            Real const a4 = fourth * ( S_arr(i,j,0) + S_arr(i+1,j,0)
                                     + S_arr(i,j+1,0) + S_arr(i+1,j+1,0) );
            Real const r4 = fourth * ( R_arr(i,j,0) + R_arr(i+1,j,0)
                                     + R_arr(i,j+1,0) + R_arr(i+1,j+1,0) );
            info.max_average_error    = std::max(info.max_average_error,
                                                 std::abs(a4 - T_arr(i,j,0)));
            info.interp_average_error = std::max(info.interp_average_error,
                                                 std::abs(r4 - T_arr(i,j,0)));
        }
    }
    info.final_residual = info.max_average_error;

    return {std::move(S), info};
}

/**
 * Reconstruct one horizontal slice of nodal heights from heights that live at
 * w-faces, reporting diagnostics and aborting if the result is unusable as
 * terrain.
 *
 * Both NetCDF initialization paths need exactly this operation and differ only
 * in how the w-face slice is assembled (geopotential from PH + PHB for
 * wrfinput, HGT_M for metgrid) and in what they do with the answer, so the
 * solve and its checks live here and are called from both.
 *
 * The solve is serial and covers the whole domain, so it runs on the I/O rank
 * only and the resulting nodal slice is broadcast.  Running it redundantly on
 * every rank would cost a full-domain CG solve and several full-domain managed
 * allocations *per rank*, i.e. a startup stall and a memory spike that grow with
 * the rank count rather than with the decomposition.  \p z_w_face_slice must be
 * host-accessible and must hold the *global* slice on the I/O rank.
 *
 * This is collective: every rank must call it.
 *
 * @param[in] w_face_slice_box Box covering the domain at the w-face staggering, a single k = 0 slab.
 * @param[in] geom Geometry of the level, used for the grid spacing.
 * @param[in] z_w_face_slice Heights on \p w_face_slice_box.
 * @param[in] klev Vertical index of the slice; used only in messages.
 * @param[in] src_name Name of the source data; used only in messages.
 * @param[in] method Exact (exact de-averaging, with its regularized fallback) or Lim4;
 *                   the callers handle Average themselves.
 * @return The nodal heights on surroundingNodes(w_face_slice_box), indexed at k = 0.
 */
inline amrex::FArrayBox
reconstruct_nodal_height_slice (amrex::Box const& w_face_slice_box,
                                amrex::Geometry const& geom,
                                amrex::FArrayBox const& z_w_face_slice,
                                int klev,
                                std::string const& src_name,
                                NodalTerrainReconstruction method)
{
    // Fail here, with a message naming the data, rather than deep inside the
    // solver: an empty box means the source heights were never read, and the
    // degenerate loop bounds it produces would otherwise read out of bounds.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(w_face_slice_box.ok() && w_face_slice_box.length(2) == 1,
                                     "reconstruct_nodal_height_slice: the input slice is empty "
                                     "or spans more than one z level -- check that the source "
                                     "heights were read successfully.");

    // The slice is typically filled by a device kernel, and everything below
    // reads it from the host.
    amrex::Gpu::streamSynchronize();

    amrex::Box nd_box = amrex::surroundingNodes(w_face_slice_box);
    nd_box.setSmall(2, 0);
    nd_box.setBig(2, 0);

    // Broadcast target; also the return value, so it must be device-readable.
    amrex::FArrayBox z_nd_slice(nd_box, 1, amrex::The_Managed_Arena());

    int const ioproc = amrex::ParallelDescriptor::IOProcessorNumber();

    // Non-zero if the reconstruction is unusable; decided on the I/O rank and
    // broadcast so that every rank aborts together rather than one rank calling
    // MPI_Abort out from under the others.
    int bad_reconstruction = 0;

    if (amrex::ParallelDescriptor::IOProcessor())
    {
        // Range of the source data, used to decide whether a reconstruction is
        // usable as terrain.  Nodes may legitimately over/undershoot the w-face
        // values where the terrain is under-resolved, but only by a fraction of the
        // relief of the layer itself.
        amrex::Real src_min =  std::numeric_limits<amrex::Real>::max();
        amrex::Real src_max = -std::numeric_limits<amrex::Real>::max();
        {
            auto const src_arr = z_w_face_slice.const_array();
            amrex::LoopOnCpu(w_face_slice_box, [=,&src_min,&src_max] (int i, int j, int /*k*/) noexcept
            {
                src_min = std::min(src_min, src_arr(i,j,0));
                src_max = std::max(src_max, src_arr(i,j,0));
            });
        }
        amrex::Real const relief = std::max(src_max - src_min, amrex::Real(1.0));
        amrex::Real const slack  = std::max(amrex::Real(0.5) * relief, amrex::Real(10.0));

        auto in_range = [=] (SolveInfo const& si) noexcept -> bool
        {
            return std::isfinite(si.min_value) && std::isfinite(si.max_value) &&
                   (si.min_value >= src_min - slack) && (si.max_value <= src_max + slack);
        };

        NodalReconstruction NR_solver(w_face_slice_box, geom);
        amrex::FArrayBox z_ref = NR_solver.makeReference(z_w_face_slice);

        if (method == NodalTerrainReconstruction::Lim4) {
            // Clamped to the range of the cells around each node except at smooth
            // extrema, which go beyond it by a fraction of the local curvature, so it
            // is always in range and needs no fallback.  See lim4_nodal_slice.
            std::pair<amrex::FArrayBox,SolveInfo> result = lim4_nodal_slice(w_face_slice_box,
                                                                           z_w_face_slice, z_ref);
            SolveInfo const& info = result.second;
            amrex::Print() << "Nodal reconstruction at k = " << klev << ": limited fourth order (lim4)"
                           << "\n    nodal heights in [" << info.min_value << ", " << info.max_value
                           << "] m vs " << src_name << " in [" << src_min << ", " << src_max << "] m"
                           << "\n    max |avg4(nodal) - " << src_name << "| = " << info.max_average_error
                           << " m (direct interpolation gives " << info.interp_average_error << " m)"
                           << "\n    max deviation from direct interpolation = " << info.deviation
                           << " m"
                           << "\n    " << info.n_clamped << " of " << info.n_nodes
                           << " nodes clamped to the range of their four cells (largest change "
                           << info.max_clamp << " m); " << info.n_extrema
                           << " kept as smooth extrema beyond it (by up to " << info.max_extremum
                           << " m)" << std::endl;

            if (!in_range(info)) { bad_reconstruction = 1; }

            z_nd_slice.copy<amrex::RunOn::Host>(result.first, nd_box, 0, nd_box, 0, 1);
        } else {
            // Invert the four-node averaging operator exactly.  The operator is
            // surjective, so this is always possible; what it costs is grid-scale
            // structure in the nodal field, because the sawtooth it cannot control is
            // the operator's own null space.  See deaverage_nodal_slice.
            //
            // Exactness is what this choice buys.  Each w-face height is the
            // average of the four nodes around it, and each cell-centered height is in
            // turn the average of the two w-faces bracketing it, so avg4(S) = T makes
            // both of them -- and hence what the vertical remap of the atmospheric state
            // searches against, and what the lateral pressure-gradient metric
            // differences -- agree with the source to round-off rather than to within a
            // regularization-dependent error.
            std::pair<amrex::FArrayBox,SolveInfo> result = deaverage_nodal_slice(w_face_slice_box,
                                                                                z_w_face_slice, z_ref);
            SolveInfo info = result.second;
            bool const exact_usable = in_range(info);

            if (exact_usable) {
                amrex::Print() << "Nodal reconstruction at k = " << klev << ": exact de-averaging"
                               << "\n    nodal heights in [" << info.min_value << ", " << info.max_value
                               << "] m vs " << src_name << " in [" << src_min << ", " << src_max << "] m"
                               << "\n    max |avg4(nodal) - " << src_name << "| = " << info.max_average_error
                               << " m (direct interpolation gives " << info.interp_average_error << " m)"
                               << "\n    max deviation from direct interpolation = " << info.deviation
                               << " m" << std::endl;
            } else {
                // Rough enough terrain can force an exact solution whose nodal heights are
                // nowhere near the source.  Fall back to the regularized least-squares fit,
                // which stays bounded but no longer reproduces the source exactly, and say so.
                amrex::Print() << "WARNING: exact de-averaging at k = " << klev
                               << " gives nodal heights in [" << info.min_value << ", " << info.max_value
                               << "] m, outside the range of the " << src_name << " ["
                               << src_min << ", " << src_max << "] m.\n"
                               << "         Falling back to the regularized least-squares fit, which "
                                  "does NOT reproduce the " << src_name << " exactly; the w-face "
                                  "heights will differ from the source by the error reported below.\n";

                amrex::Real const tol = amrex::Real(1.e-10);
                result = NR_solver.solve(z_w_face_slice, z_ref, VariationOperator::FirstDeriv, tol);
                info   = result.second;

                if (!info.converged) {
                    amrex::Print() << "WARNING: Nodal reconstruction did not converge at k = " << klev
                                   << "; residual is: " << info.final_residual
                                   << " and requested tolerance was: " << tol << "\n";
                }

                amrex::Print() << "Nodal reconstruction at k = " << klev << ": "
                               << info.iterations << " CG iterations, " << info.refinements
                               << " refinements, regularization " << info.regularization
                               << "\n    nodal heights in [" << info.min_value << ", " << info.max_value
                               << "] m vs " << src_name << " in [" << src_min << ", " << src_max << "] m"
                               << "\n    max |avg4(nodal) - " << src_name << "| = " << info.max_average_error
                               << " m (direct interpolation gives " << info.interp_average_error << " m)"
                               << "\n    max deviation from direct interpolation = " << info.deviation
                               << " m (cap " << info.deviation_cap << " m)" << std::endl;

                if (!in_range(info)) { bad_reconstruction = 1; }
            }

            z_nd_slice.copy<amrex::RunOn::Host>(result.first, nd_box, 0, nd_box, 0, 1);
        }
    }

    amrex::ParallelDescriptor::Bcast(&bad_reconstruction, 1, ioproc);
    if (bad_reconstruction) {
        amrex::Abort("Nodal reconstruction produced heights far outside the range of the "
                     + src_name + "; the reconstruction is not usable as terrain.");
    }

    amrex::ParallelDescriptor::Bcast(z_nd_slice.dataPtr(), z_nd_slice.size(), ioproc);

    return z_nd_slice;
}

/**
 * Copy one reconstructed nodal slice into level \p klev of a nodal MultiFab,
 * filling the lateral ghost nodes by clamping to the nearest valid node.
 *
 * @param[in,out] z_phys_nd Nodal MultiFab of physical heights.
 * @param[in] klev Vertical node index to fill.
 * @param[in] z_nd_slice Nodal slice, indexed at k = 0, spanning the whole domain in (x,y).
 */
inline void
fill_nodal_level_from_slice (amrex::MultiFab& z_phys_nd,
                             int klev,
                             amrex::FArrayBox const& z_nd_slice)
{
    amrex::Box const& nd_box = z_nd_slice.box();
    int const ilo = nd_box.smallEnd(0); int const ihi = nd_box.bigEnd(0);
    int const jlo = nd_box.smallEnd(1); int const jhi = nd_box.bigEnd(1);

    auto const z_slice_arr = z_nd_slice.const_array();

    for ( amrex::MFIter mfi(z_phys_nd); mfi.isValid(); ++mfi ) {
        amrex::Box const& vbx = mfi.validbox();
        amrex::Box gbx = mfi.growntilebox();

        // Boxes that do not reach this level get their surface data from the
        // ParallelCopy in make_terrain_fitted_coords
        if (klev < gbx.smallEnd(2) || klev > gbx.bigEnd(2)) { continue; }

        // Skip boxes outside z_nd_slice's horizontal footprint (e.g. a sibling nest
        // on the same level), and clip interior seams if a box spans touching nests.
        amrex::Box vbx2d(vbx);
        vbx2d.setRange(2, 0);
        if (!(vbx2d & nd_box).ok()) { continue; }

        amrex::Box sbx = amrex::makeSlab(gbx, 2, klev);
        for (int d = 0; d < 2; ++d) {
            if (vbx.smallEnd(d) < nd_box.smallEnd(d)) {
                sbx.setSmall(d, amrex::max(sbx.smallEnd(d), nd_box.smallEnd(d)));
            }
            if (vbx.bigEnd(d) > nd_box.bigEnd(d)) {
                sbx.setBig(d, amrex::min(sbx.bigEnd(d), nd_box.bigEnd(d)));
            }
        }
        if (!sbx.ok()) { continue; }

        auto const z_arr = z_phys_nd.array(mfi);
        amrex::ParallelFor(sbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int const ii = amrex::max(amrex::min(i,ihi),ilo);
            int const jj = amrex::max(amrex::min(j,jhi),jlo);
            z_arr(i,j,k) = z_slice_arr(ii,jj,0);
        });
    }

    // The kernels above read z_nd_slice, which every caller destroys as soon as
    // this returns.  Freeing it while the launch is still queued would hand its
    // bytes back to the arena for reuse under a running kernel.
    amrex::Gpu::streamSynchronize();
}

#endif
