/**
 * @file main.cpp
 * @brief Benchmark & Verification of C++ HO-CBF Safety Filter
 * @author Andrea Loroni
 */

#include "cbf/cbf_filter.hpp"
#include <iostream>
#include <chrono>

int main() {
    std::cout << "=== Testing Real-Time HO-CBF Safety Filter ===" << std::endl;

    constexpr size_t MAX_OBS = 16;
    cbf::CBFSafetyFilter<MAX_OBS> filter(1e5, 0.3, 0.1);

    // Set actuator limits
    filter.setActuatorBounds(Eigen::Vector2d(-5.0, -5.0), Eigen::Vector2d(5.0, 5.0));

    // Robot state: [px, py, vx, vy] heading straight towards obstacle at (2.0, 0.0)
    Eigen::Vector4d state(0.0, 0.0, 2.0, 0.0);
    Eigen::Vector2d u_nom(3.0, 0.0); // Aggressive forward acceleration request

    std::array<cbf::Obstacle, MAX_OBS> obstacles;
    obstacles[0].position = Eigen::Vector2d(2.0, 0.0);
    obstacles[0].velocity = Eigen::Vector2d(0.0, 0.0);
    obstacles[0].radius = 0.5;
    obstacles[0].gamma1 = 3.0;
    obstacles[0].gamma2 = 3.0;

    Eigen::Vector2d u_safe;
    cbf::FilterDiagnostics diag;

    // Benchmark Execution Latency
    auto start = std::chrono::high_resolution_clock::now();
    
    constexpr int NUM_LOOPS = 1000;
    for (int i = 0; i < NUM_LOOPS; ++i) {
        filter.filter(state, u_nom, obstacles, 1, u_safe, diag);
    }

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double, std::micro> elapsed = (end - start) / NUM_LOOPS;

    std::cout << "\nResults:" << std::endl;
    std::cout << "Nominal Control u_nom : [" << u_nom.transpose() << "] m/s^2" << std::endl;
    std::cout << "Filtered Safe u_safe : [" << u_safe.transpose() << "] m/s^2" << std::endl;
    std::cout << "Slack Activated delta: " << diag.slack_activated << std::endl;
    std::cout << "Min CBF Value h(x)   : " << diag.min_cbf_val << std::endl;
    std::cout << "Average Execution Time: " << elapsed.count() << " us" << std::endl;

    return 0;
}
