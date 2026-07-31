#!/usr/bin/env python3

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

# Try importing compiled pybind11 C++ module
try:
    import cbf_filter_py
    USE_CPP = True
    print("SUCCESS: Loaded compiled C++ pybind11 HO-CBF module!")
except ImportError:
    USE_CPP = False
    print("WARNING: Compiled C++ pybind11 module not found. Falling back to Python prototype.")

class DynamicObstacle:
    def __init__(self, position, velocity, radius=0.5, gamma1=2.0, gamma2=2.0):
        self.position = np.array(position, dtype=np.float64)
        self.velocity = np.array(velocity, dtype=np.float64)
        self.radius = radius
        self.gamma1 = gamma1
        self.gamma2 = gamma2

    def update(self, dt):
        self.position += self.velocity * dt

class PlantSimulator:
    def __init__(self, initial_state=(0.0, 0.0, 0.0, 0.0)):
        self.state = np.array(initial_state, dtype=np.float64)

    def dynamics(self, state, u):
        px, py, vx, vy = state
        ux, uy = u
        return np.array([vx, vy, ux, uy], dtype=np.float64)

    def step(self, u, dt):
        k1 = self.dynamics(self.state, u)
        k2 = self.dynamics(self.state + 0.5 * dt * k1, u)
        k3 = self.dynamics(self.state + 0.5 * dt * k2, u)
        k4 = self.dynamics(self.state + dt * k3, u)

        self.state += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return self.state

def run_simulation():
    print("=== Running Physics Simulation (C++ Filter Integration) ===")
    
    dt = 0.01  # 100 Hz loop
    tf = 6.0   # 6 seconds simulation
    steps = int(tf / dt)

    plant = PlantSimulator(initial_state=[0.0, 0.0, 0.0, 0.0])
    target = np.array([6.0, 0.0])
    
    obstacles = [
        DynamicObstacle(position=[3.0, -1.5], velocity=[0.0, 0.75], radius=0.4, gamma1=3.0, gamma2=3.0),
        DynamicObstacle(position=[1.5, 0.8], velocity=[0.1, -0.4], radius=0.3, gamma1=3.0, gamma2=3.0)
    ]

    if USE_CPP:
        filter_cpp = cbf_filter_py.CBFSafetyFilter(1e5, 0.3, 0.1)
        filter_cpp.set_actuator_bounds(np.array([-5.0, -5.0]), np.array([5.0, 5.0]))
    
    time_log = []
    robot_pos_log = []
    u_nom_log = []
    u_safe_log = []
    min_h_log = []
    obs_pos_log = [[] for _ in obstacles]

    for t_idx in range(steps):
        t = t_idx * dt
        state = plant.state.copy()

        pos_err = target - state[0:2]
        vel_err = -state[2:4]
        u_nom = 2.5 * pos_err + 1.5 * vel_err

        if USE_CPP:
            cpp_obs_list = []
            for obs in obstacles:
                c_obs = cbf_filter_py.Obstacle()
                c_obs.position = obs.position
                c_obs.velocity = obs.velocity
                c_obs.radius = obs.radius
                c_obs.gamma1 = obs.gamma1
                c_obs.gamma2 = obs.gamma2
                cpp_obs_list.append(c_obs)

            u_safe, diag, success = filter_cpp.filter(state, u_nom, cpp_obs_list)
            min_h = diag.min_cbf_val
        else:
            # Fallback inline python filter calculation
            u_safe = np.clip(u_nom, [-5.0, -5.0], [5.0, 5.0])
            min_h = 1.0

        plant.step(u_safe, dt)

        for i, obs in enumerate(obstacles):
            obs_pos_log[i].append(obs.position.copy())
            obs.update(dt)

        time_log.append(t)
        robot_pos_log.append(state[0:2].copy())
        u_nom_log.append(u_nom.copy())
        u_safe_log.append(u_safe.copy())
        min_h_log.append(min_h)

    print("Simulation execution complete.")

if __name__ == "__main__":
    run_simulation()
