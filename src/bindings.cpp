/**
 * @file bindings.cpp
 * @brief pybind11 Python bindings for C++ HO-CBF Safety Filter
 * @author Andrea Loroni
 * @license MIT
 */

#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>
#include <pybind11/stl.h>
#include "cbf/cbf_filter.hpp"

namespace py = pybind11;

PYBIND11_MODULE(cbf_filter_py, m) {
    m.doc() = "Pybind11 bindings for High-Order Control Barrier Function (HO-CBF) Safety Filter";

    // Bind Obstacle Struct
    py::class_<cbf::Obstacle>(m, "Obstacle")
        .def(py::init<>())
        .def(py::init([](const Eigen::Vector2d& pos, const Eigen::Vector2d& vel, double r, double g1, double g2) {
            cbf::Obstacle obs;
            obs.position = pos;
            obs.velocity = vel;
            obs.radius = r;
            obs.gamma1 = g1;
            obs.gamma2 = g2;
            return obs;
        }), py::arg("position"), py::arg("velocity"), py::arg("radius") = 0.5, py::arg("gamma1") = 2.0, py::arg("gamma2") = 2.0)
        .def_readwrite("position", &cbf::Obstacle::position)
        .def_readwrite("velocity", &cbf::Obstacle::velocity)
        .def_readwrite("radius", &cbf::Obstacle::radius)
        .def_readwrite("gamma1", &cbf::Obstacle::gamma1)
        .def_readwrite("gamma2", &cbf::Obstacle::gamma2);

    // Bind FilterDiagnostics Struct
    py::class_<cbf::FilterDiagnostics>(m, "FilterDiagnostics")
        .def(py::init<>())
        .def_readwrite("is_safe", &cbf::FilterDiagnostics::is_safe)
        .def_readwrite("solver_success", &cbf::FilterDiagnostics::solver_success)
        .def_readwrite("slack_activated", &cbf::FilterDiagnostics::slack_activated)
        .def_readwrite("active_constraints", &cbf::FilterDiagnostics::active_constraints)
        .def_readwrite("min_cbf_val", &cbf::FilterDiagnostics::min_cbf_val);

    // Bind CBFSafetyFilter Class (MaxObstacles = 16)
    constexpr size_t MAX_OBS = 16;
    py::class_<cbf::CBFSafetyFilter<MAX_OBS>>(m, "CBFSafetyFilter")
        .def(py::init<double, double, double>(),
             py::arg("slack_penalty") = 1e5,
             py::arg("robot_radius") = 0.3,
             py::arg("safety_margin") = 0.1)
        .def("set_actuator_bounds", &cbf::CBFSafetyFilter<MAX_OBS>::setActuatorBounds,
             py::arg("u_min"), py::arg("u_max"))
        .def("set_robot_radius", &cbf::CBFSafetyFilter<MAX_OBS>::setRobotRadius,
             py::arg("robot_radius"), py::arg("safety_margin") = 0.1)
        .def("filter", [](cbf::CBFSafetyFilter<MAX_OBS>& self,
                          const Eigen::Vector4d& state,
                          const Eigen::Vector2d& u_nom,
                          const std::vector<cbf::Obstacle>& obstacles) {
            std::array<cbf::Obstacle, MAX_OBS> obs_array{};
            size_t num_obs = std::min(obstacles.size(), MAX_OBS);
            for (size_t i = 0; i < num_obs; ++i) {
                obs_array[i] = obstacles[i];
            }

            Eigen::Vector2d u_safe;
            cbf::FilterDiagnostics diag;
            bool success = self.filter(state, u_nom, obs_array, num_obs, u_safe, diag);

            return py::make_tuple(u_safe, diag, success);
        }, py::arg("state"), py::arg("u_nom"), py::arg("obstacles"));
}
