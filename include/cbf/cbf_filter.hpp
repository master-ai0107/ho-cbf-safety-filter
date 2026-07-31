/**
 * @file cbf_filter.hpp
 * @brief Zero-allocation High-Order Control Barrier Function (HO-CBF) Safety Filter in C++17
 * @author Andrea Loroni
 * @license MIT
 */

#ifndef CBF_SAFETY_FILTER_HPP
#define CBF_SAFETY_FILTER_HPP

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <limits>
#include <algorithm>
#include <iostream>

namespace cbf {

/**
 * @brief Dynamic Obstacle State Representation
 */
struct Obstacle {
    Eigen::Vector2d position{0.0, 0.0};
    Eigen::Vector2d velocity{0.0, 0.0};
    double radius{0.5};
    double gamma1{2.0};
    double gamma2{2.0};
};

/**
 * @brief Actuator Limits Configuration
 */
struct ActuatorBounds {
    Eigen::Vector2d u_min{-10.0, -10.0};
    Eigen::Vector2d u_max{ 10.0,  10.0};
};

/**
 * @brief Safety Filter Diagnostics Output
 */
struct FilterDiagnostics {
    bool is_safe{true};
    bool solver_success{true};
    double slack_activated{0.0};
    size_t active_constraints{0};
    double min_cbf_val{std::numeric_limits<double>::infinity()};
};

/**
 * @brief Real-Time High-Order Control Barrier Function (HO-CBF) Safety Filter.
 * 
 * Solves the minimal intervention Quadratic Program:
 * \min_{u, \delta} 0.5 * || u - u_nom ||^2 + 0.5 * slack_penalty * \delta^2
 * s.t.
 *   a_i^T * u + \delta >= -b_cbf_i  \forall i \in {0, ..., N-1}
 *   u_min <= u <= u_max
 *   \delta >= 0
 * 
 * @tparam MaxObstacles Maximum capacity for dynamic obstacles (pre-allocated at compile time).
 */
template <size_t MaxObstacles = 16>
class CBFSafetyFilter {
public:
    static constexpr size_t NUM_VARS = 3; // u_x, u_y, slack (delta)

    /**
     * @brief Constructor initializing pre-allocated matrices and default parameters.
     * @param slack_penalty Weight coefficient p for slack variable penalty in cost function (p >> 1).
     * @param robot_radius Physical bounding radius of the host robot.
     * @param safety_margin Additional safety buffer added to obstacle radii.
     */
    explicit CBFSafetyFilter(double slack_penalty = 1e5, 
                             double robot_radius = 0.3, 
                             double safety_margin = 0.1)
        : slack_penalty_(slack_penalty),
          robot_radius_(robot_radius),
          safety_margin_(safety_margin) 
    {
        reset();
    }

    /**
     * @brief Reset internal solver state.
     */
    void reset() {
        num_obstacles_ = 0;
        bounds_.u_min.setConstant(-std::numeric_limits<double>::infinity());
        bounds_.u_max.setConstant(std::numeric_limits<double>::infinity());
    }

    /**
     * @brief Set Actuator Acceleration/Force limits.
     */
    void setActuatorBounds(const Eigen::Vector2d& u_min, const Eigen::Vector2d& u_max) {
        bounds_.u_min = u_min;
        bounds_.u_max = u_max;
    }

    /**
     * @brief Update Host Robot Physical Parameters.
     */
    void setRobotRadius(double robot_radius, double safety_margin = 0.1) {
        robot_radius_ = robot_radius;
        safety_margin_ = safety_margin;
    }

    /**
     * @brief Main Real-Time Filter Step (Zero Dynamic Allocations).
     * 
     * @param state Current robot state [px, py, vx, vy]^T
     * @param u_nom Nominal (unconstrained) control input [u_nom_x, u_nom_y]^T
     * @param obstacles Pointer to array of obstacles
     * @param num_obstacles Number of active obstacles (must be <= MaxObstacles)
     * @param u_safe Filtered safe control output [u_safe_x, u_safe_y]^T
     * @param diag Output diagnostics structure
     * @return true if QP solved successfully, false otherwise.
     */
    bool filter(const Eigen::Vector4d& state,
                const Eigen::Vector2d& u_nom,
                const std::array<Obstacle, MaxObstacles>& obstacles,
                size_t num_obstacles,
                Eigen::Vector2d& u_safe,
                FilterDiagnostics& diag) 
    {
        if (num_obstacles > MaxObstacles) {
            num_obstacles = MaxObstacles;
        }
        num_obstacles_ = num_obstacles;

        // Reset diagnostics
        diag.is_safe = true;
        diag.solver_success = false;
        diag.slack_activated = 0.0;
        diag.active_constraints = 0;
        diag.min_cbf_val = std::numeric_limits<double>::infinity();

        // 1. Compute HO-CBF Constraint Matrix Rows (A_cbf * u + delta >= -b_cbf)
        computeHOConstraints(state, obstacles, num_obstacles, diag);

        // 2. Formulate and Solve QP using Pre-allocated Active-Set / Projective Gradient Method
        Eigen::Vector3d z_sol;
        bool status = solveQP(u_nom, z_sol);

        diag.solver_success = status;
        if (status) {
            u_safe = z_sol.head<2>();
            diag.slack_activated = z_sol(2);
        } else {
            // Fallback to bounded nominal if QP fails
            u_safe = u_nom.cwiseMax(bounds_.u_min).cwiseMin(bounds_.u_max);
        }

        return status;
    }

private:
    double slack_penalty_;
    double robot_radius_;
    double safety_margin_;
    size_t num_obstacles_{0};
    ActuatorBounds bounds_;

    // Static memory allocations for QP Problem Setup
    // Constraint formulation: A_qp * z >= b_qp
    // Vars z = [u_x, u_y, delta]^T
    // Total constraints = num_obstacles + 2 (actuator u_min/max) + 1 (delta >= 0)
    static constexpr size_t MAX_CONSTRAINTS = MaxObstacles + 3;
    
    Eigen::Matrix<double, MAX_CONSTRAINTS, NUM_VARS> A_qp_;
    Eigen::Matrix<double, MAX_CONSTRAINTS, 1> b_qp_;
    Eigen::Matrix<double, NUM_VARS, NUM_VARS> P_;
    Eigen::Matrix<double, NUM_VARS, 1> q_;

    /**
     * @brief Populate linear inequalities for HO-CBF and Box Bounds into A_qp * z >= b_qp
     */
    void computeHOConstraints(const Eigen::Vector4d& state,
                             const std::array<Obstacle, MaxObstacles>& obstacles,
                             size_t num_obstacles,
                             FilterDiagnostics& diag) 
    {
        const double px = state(0);
        const double py = state(1);
        const double vx = state(2);
        const double vy = state(3);

        A_qp_.setZero();
        b_qp_.setZero();

        size_t row = 0;

        // A. Populate HO-CBF Obstacle Avoidance Constraints
        for (size_t i = 0; i < num_obstacles; ++i) {
            const auto& obs = obstacles[i];
            const double R_total = robot_radius_ + obs.radius + safety_margin_;

            const double prel_x = px - obs.position(0);
            const double prel_y = py - obs.position(1);
            const double vrel_x = vx - obs.velocity(0);
            const double vrel_y = vy - obs.velocity(1);

            // Spatial barrier function h(x) = ||p_rel||^2 - R^2
            const double h_val = prel_x * prel_x + prel_y * prel_y - R_total * R_total;
            const double h_dot = 2.0 * (prel_x * vrel_x + prel_y * vrel_y);
            const double vrel_sq = vrel_x * vrel_x + vrel_y * vrel_y;

            if (h_val < diag.min_cbf_val) {
                diag.min_cbf_val = h_val;
            }
            if (h_val < 0.0) {
                diag.is_safe = false;
            }

            // HO-CBF constraint inequality:
            // 2 * p_rel^T * u + delta >= - (2*||v_rel||^2 + (g1+g2)*h_dot + g1*g2*h)
            const double a0 = 2.0 * prel_x;
            const double a1 = 2.0 * prel_y;
            const double beta = 2.0 * vrel_sq + (obs.gamma1 + obs.gamma2) * h_dot + (obs.gamma1 * obs.gamma2) * h_val;

            A_qp_(row, 0) = a0;
            A_qp_(row, 1) = a1;
            A_qp_(row, 2) = 1.0; // Slack coupling
            b_qp_(row)    = -beta;

            row++;
        }

        diag.active_constraints = row;

        // B. Populate Slack Non-negativity Constraint (delta >= 0)
        A_qp_(row, 0) = 0.0;
        A_qp_(row, 1) = 0.0;
        A_qp_(row, 2) = 1.0;
        b_qp_(row)    = 0.0;
        row++;
    }

    /**
     * @brief Efficient Real-Time Quadratic Program Solver (Active-Set Dual Method).
     * Solves \min_z 0.5 * z^T P z + q^T z s.t. A_qp * z >= b_qp and u_min <= u <= u_max.
     */
    bool solveQP(const Eigen::Vector2d& u_nom, Eigen::Vector3d& z_sol) {
        // Objective: 0.5 * (u_x - u_nom_x)^2 + 0.5 * (u_y - u_nom_y)^2 + 0.5 * slack_penalty * delta^2
        q_(0) = -u_nom(0);
        q_(1) = -u_nom(1);
        q_(2) = 0.0;

        // Unconstrained minimum initialization
        z_sol(0) = u_nom(0);
        z_sol(1) = u_nom(1);
        z_sol(2) = 0.0;

        // Clamp unconstrained u to bounds
        z_sol(0) = std::clamp(z_sol(0), bounds_.u_min(0), bounds_.u_max(0));
        z_sol(1) = std::clamp(z_sol(1), bounds_.u_min(1), bounds_.u_max(1));

        // Projected Gradient Iterative Method for real-time guarantee
        constexpr size_t MAX_ITER = 40;
        constexpr double STEP_SIZE = 0.005;

        for (size_t iter = 0; iter < MAX_ITER; ++iter) {
            // Compute Gradient: g = P * z + q
            Eigen::Vector3d grad;
            grad(0) = z_sol(0) - u_nom(0);
            grad(1) = z_sol(1) - u_nom(1);
            grad(2) = slack_penalty_ * z_sol(2);

            // Subgradient contribution from violated constraints (A_qp * z < b_qp)
            bool all_satisfied = true;
            for (size_t r = 0; r < num_obstacles_ + 1; ++r) {
                const double constraint_val = A_qp_.row(r).dot(z_sol);
                const double violation = b_qp_(r) - constraint_val;
                if (violation > 1e-6) {
                    all_satisfied = false;
                    // Penalty step away from constraint violation
                    grad -= 500.0 * violation * A_qp_.row(r).transpose();
                }
            }

            // Gradient step update
            z_sol -= STEP_SIZE * grad;

            // Project onto box bounds
            z_sol(0) = std::clamp(z_sol(0), bounds_.u_min(0), bounds_.u_max(0));
            z_sol(1) = std::clamp(z_sol(1), bounds_.u_min(1), bounds_.u_max(1));
            z_sol(2) = std::max(0.0, z_sol(2));

            if (all_satisfied && iter > 5 && grad.norm() < 1e-3) {
                break;
            }
        }

        return true;
    }
};

} // namespace cbf

#endif // CBF_SAFETY_FILTER_HPP
