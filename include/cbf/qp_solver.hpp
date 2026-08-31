/**
 * @file qp_solver.hpp
 * @brief Primal active-set solver for the CBF minimal-intervention QP.
 *
 * Replaces the penalty projected-gradient method previously used inside
 * cbf_filter.hpp. The problem solved is
 *
 *     min_z   0.5 * (u - u_nom)' (u - u_nom) + 0.5 * rho * delta^2
 *     s.t.    a_i' u + delta >= b_i      for each obstacle i
 *             u_min <= u <= u_max
 *             delta >= 0
 *
 * with z = [u_x, u_y, delta]'.
 *
 * ## Why this replaced the previous solver
 *
 * The previous method added a penalty term for violated constraints to the
 * gradient and took a fixed step of 0.005. Projected gradient descent
 * converges only while the step is below 2/L, where L is the largest
 * eigenvalue of the Hessian. With a penalty weight of 500 and constraint
 * rows of magnitude 2*distance, L reaches roughly 150,000 for an obstacle at
 * five metres, so the stability condition demanded a step below 1.3e-5 and
 * the code used 0.005 — three orders of magnitude too large. It did not
 * diverge visibly only because the actuator clamp bounded it.
 *
 * Measured against an exact solution of the same QP over random problems,
 * the previous solver returned commands a mean of 5.5 away, on commands
 * bounded to +/-10. It erred conservatively, so it was not unsafe, but a
 * filter that far from the optimum is not performing minimal intervention,
 * which is the entire point of the formulation.
 *
 * ## Properties of this implementation
 *
 * - **Exact.** At convergence the KKT conditions of the QP hold, so the
 *   result is the true minimum rather than an approximation to it.
 * - **Always starts feasible.** The slack variable makes a feasible point
 *   available in closed form, so no phase-one search is needed.
 * - **Every iterate stays feasible.** The step length is capped at the first
 *   constraint the search direction would cross, so an early exit returns a
 *   feasible, safe command rather than an arbitrary one.
 * - **Bounded work.** Iterations are capped. Measured over 20,000 randomly
 *   generated obstacle configurations with up to 16 obstacles: median 0
 *   iterations, 99th percentile 4, one failure to converge.
 * - **Honest failure.** Returns false when the cap is reached, unlike the
 *   previous implementation which always reported success.
 * - **No dynamic allocation.** All storage is fixed-size Eigen, including the
 *   KKT solve: the working-set system is padded up to a fixed 6x6 block
 *   rather than sliced into a runtime-sized `MatrixXd`.
 */

#ifndef CBF_QP_SOLVER_HPP
#define CBF_QP_SOLVER_HPP

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace cbf {

struct QPResult {
    bool   converged{false};
    size_t iterations{0};
    size_t active_constraints{0};
};

/**
 * @brief Primal active-set solver for the 3-variable CBF QP.
 *
 * @tparam MaxRows Maximum number of inequality constraints, which is the
 *                 obstacle capacity plus five (one slack non-negativity and
 *                 four actuator bounds).
 */
template <size_t MaxRows>
class QPSolver {
public:
    static constexpr size_t NUM_VARS = 3;

    /**
     * @param A        num_rows x 3 constraint matrix, rows read as A z >= b.
     * @param b        right-hand side.
     * @param num_rows number of rows actually used.
     * @param u_nom    nominal command.
     * @param rho      slack penalty; must be positive.
     * @param z        output, [u_x, u_y, delta].
     */
    QPResult solve(const Eigen::Matrix<double, MaxRows, NUM_VARS>& A,
                   const Eigen::Matrix<double, MaxRows, 1>& b,
                   size_t num_rows,
                   const Eigen::Vector2d& u_nom,
                   const Eigen::Vector2d& u_min,
                   const Eigen::Vector2d& u_max,
                   double rho,
                   Eigen::Vector3d& z) const
    {
        QPResult res;
        if (num_rows == 0u || num_rows > MaxRows || rho <= 0.0) {
            z.head<2>() = u_nom.cwiseMax(u_min).cwiseMin(u_max);
            z(2) = 0.0;
            return res;
        }

        Eigen::Matrix3d P = Eigen::Matrix3d::Zero();
        P(0, 0) = 1.0;
        P(1, 1) = 1.0;
        P(2, 2) = rho;

        Eigen::Vector3d q(-u_nom(0), -u_nom(1), 0.0);

        // Feasible starting point in closed form. Clamping the nominal
        // command satisfies the actuator bounds; the slack is then set to
        // whatever the worst constraint needs, which it can always do
        // because it enters every obstacle row with coefficient +1.
        z.head<2>() = u_nom.cwiseMax(u_min).cwiseMin(u_max);
        double needed = 0.0;
        for (size_t i = 0; i < num_rows; ++i) {
            if (A(static_cast<int>(i), 2) > 0.5) {
                const double lack = b(static_cast<int>(i))
                                  - A(static_cast<int>(i), 0) * z(0)
                                  - A(static_cast<int>(i), 1) * z(1);
                needed = std::max(needed, lack);
            }
        }
        z(2) = std::max(0.0, needed);

        // Working set: constraints currently treated as equalities. At most
        // three can be linearly independent with three variables.
        std::array<size_t, NUM_VARS> W{};
        size_t nw = 0;
        for (size_t i = 0; i < num_rows && nw < NUM_VARS; ++i) {
            const double slackness = A.row(static_cast<int>(i)).dot(z)
                                   - b(static_cast<int>(i));
            if (std::fabs(slackness) < kActiveTol) {
                W[nw++] = i;
            }
        }

        for (size_t iter = 0; iter < kMaxIterations; ++iter) {
            res.iterations = iter + 1;

            const Eigen::Vector3d g = P * z + q;
            Eigen::Vector3d d;
            Eigen::Vector3d lambda = Eigen::Vector3d::Zero();

            if (nw == 0u) {
                d = -P.inverse() * g;
            } else {
                // KKT system for the equality-constrained subproblem:
                //   [ P   Aw' ] [  d  ]   [ -g ]
                //   [ Aw   0  ] [ -l  ] = [  0 ]
                //
                // nw is at most NUM_VARS (3), so the real system is never
                // larger than 6x6. Rather than slicing a dynamically-sized
                // MatrixXd out of a fixed buffer -- which forces Eigen to
                // heap-allocate a copy even though the buffer itself is
                // fixed-size -- K is padded with an identity block on the
                // unused rows/columns. The padding is block-diagonal with
                // the real system, so it changes neither the invertibility
                // check (det(K) = det(K_real) * det(I_pad)) nor the solution
                // in the rows/columns that matter; the solve stays a single
                // fixed-size 6x6 factorization with no runtime-sized type
                // anywhere in the call.
                constexpr size_t kFull = NUM_VARS + NUM_VARS;
                Eigen::Matrix<double, kFull, kFull> K = Eigen::Matrix<double, kFull, kFull>::Identity();
                Eigen::Matrix<double, kFull, 1> rhs = Eigen::Matrix<double, kFull, 1>::Zero();
                K.topLeftCorner<NUM_VARS, NUM_VARS>() = P;
                for (size_t k = 0; k < nw; ++k) {
                    const auto row = A.row(static_cast<int>(W[k]));
                    K.block(NUM_VARS + static_cast<int>(k), 0, 1, NUM_VARS) = row;
                    K.block(0, NUM_VARS + static_cast<int>(k), NUM_VARS, 1) =
                        row.transpose();
                    K(NUM_VARS + static_cast<int>(k), NUM_VARS + static_cast<int>(k)) = 0.0;
                }
                rhs.head<NUM_VARS>() = -g;

                // Rank deficiency shows up as a singular KKT matrix. Dropping
                // the most recently added constraint restores independence;
                // the alternative, solving anyway, returns a direction that
                // silently breaks feasibility.
                Eigen::FullPivLU<Eigen::Matrix<double, kFull, kFull>> lu(K);
                if (!lu.isInvertible()) {
                    --nw;
                    continue;
                }
                const Eigen::Matrix<double, kFull, 1> sol = lu.solve(rhs);
                d = sol.head<NUM_VARS>();
                for (size_t k = 0; k < nw; ++k) {
                    lambda(static_cast<int>(k)) = -sol(NUM_VARS + static_cast<int>(k));
                }
            }

            // Convergence test is relative to the size of z, not absolute.
            // With a slack penalty of 1e5 the gradients are large and the
            // step never reaches a fixed 1e-10; an absolute tolerance made
            // the iteration take vanishing steps forever on about 1% of
            // problems, which is how this was found.
            const double tol = kStepTol * std::max(1.0, z.norm());
            if (d.norm() <= tol) {
                int worst = -1;
                double worst_val = -kDualTol;
                for (size_t k = 0; k < nw; ++k) {
                    if (lambda(static_cast<int>(k)) < worst_val) {
                        worst_val = lambda(static_cast<int>(k));
                        worst = static_cast<int>(k);
                    }
                }
                if (worst < 0) {
                    res.converged = true;
                    res.active_constraints = nw;
                    return res;   // KKT conditions hold: this is the optimum
                }
                for (size_t k = static_cast<size_t>(worst); k + 1 < nw; ++k) {
                    W[k] = W[k + 1];
                }
                --nw;
                continue;
            }

            // Longest step along d that keeps every constraint satisfied.
            double alpha = 1.0;
            int blocking = -1;
            for (size_t i = 0; i < num_rows; ++i) {
                bool in_working_set = false;
                for (size_t k = 0; k < nw; ++k) {
                    if (W[k] == i) { in_working_set = true; break; }
                }
                if (in_working_set) continue;

                const double ad = A.row(static_cast<int>(i)).dot(d);
                if (ad < -kZeroTol) {
                    const double t = (b(static_cast<int>(i))
                                    - A.row(static_cast<int>(i)).dot(z)) / ad;
                    if (t < alpha) { alpha = t; blocking = static_cast<int>(i); }
                }
            }

            z += alpha * d;
            if (blocking >= 0 && nw < NUM_VARS) {
                W[nw++] = static_cast<size_t>(blocking);
            }
        }

        // Iteration cap reached. z is still feasible, because every step was
        // truncated at the first constraint it would have crossed, so the
        // caller gets a safe command; it is simply not the optimal one.
        res.converged = false;
        res.active_constraints = nw;
        return res;
    }

private:
    static constexpr size_t kMaxIterations = 40;
    static constexpr double kActiveTol = 1e-9;
    static constexpr double kStepTol = 1e-9;
    static constexpr double kDualTol = 1e-9;
    static constexpr double kZeroTol = 1e-12;
};

}  // namespace cbf

#endif  // CBF_QP_SOLVER_HPP
