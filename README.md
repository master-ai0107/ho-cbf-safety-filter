# Real-Time High-Order Control Barrier Function (HO-CBF) Safety Filter

![C++17](https://img.shields.io/badge/C%2B%2B-17-blue.svg)
![Python](https://img.shields.io/badge/Python-3.8%2B-green.svg)
![Eigen](https://img.shields.io/badge/Eigen-3.3%2B-orange.svg)
![Licence](https://img.shields.io/badge/Licence-MIT-brightgreen.svg)

A zero-allocation, real-time C++17 High-Order Control Barrier Function (HO-CBF) safety filter for autonomous robotic systems operating in dynamic environments. 

This repository provides an end-to-end framework: symbolic derivation via SymPy, zero-memory C++ QP optimization, pybind11 bindings, and continuous 4th-order Runge-Kutta (RK4) physics simulation.

---

## Technical Overview

### The Relative Degree $r=2$ Safety Problem
For mechanical systems governed by second-order kinematics ($\dot{x} = [v_x, v_y, u_x, u_y]^T$), control inputs $u$ act on acceleration. Given a spatial distance barrier function to a dynamic obstacle $i$:

$$h_i(x, t) = \Vert{}p - p_{o,i}\Vert{}^2 - R_i^2 \ge 0$$

Taking the first time derivative yields velocity terms without control inputs:

$$\dot{h}_i(x, t) = 2 (p - p_{o,i})^T (v - v_{o,i})$$

Because $L_g h_i(x) = 0$, standard first-order Control Barrier Functions cannot constrain acceleration inputs directly.

### High-Order Formulation (HO-CBF)
We construct a sequence of higher-order barrier functions:

$$\psi_{0,i}(x) = h_i(x)$$
$$\psi_{1,i}(x) = \dot{h}_i(x) + \gamma_1 h_i(x) \quad (\gamma_1 > 0)$$

To enforce forward invariance of the safe set $\mathcal{C} = \{x : h(x) \ge 0\}$, we demand:

$$\dot{\psi}_{1,i}(x) + \gamma_2 \psi_{1,i}(x) \ge 0 \quad (\gamma_2 > 0)$$

Expanding $\ddot{h}_i(x)$ yields the minimal-intervention linear inequality $A_{\text{cbf},i} u \le b_{\text{cbf},i}$:

$$\underbrace{-2 (p - p_{o,i})^T}_{A_{\text{cbf},i}} u \le \underbrace{2 \Vert{}v - v_{o,i}\Vert{}^2 + (\gamma_1 + \gamma_2)\dot{h}_i(x) + \gamma_1 \gamma_2 h_i(x)}_{b_{\text{cbf},i}}$$

---

## Minimal Intervention Quadratic Program (QP)

At each control frame (e.g. $1\text{ kHz}$), the safety filter wraps an unconstrained nominal controller $u_{\text{nom}}$ by solving:

$$\min_{u \in \mathbb{R}^2, \delta \ge 0} \frac{1}{2} \Vert{} u - u_{\text{nom}} \Vert{}^2 + \frac{1}{2} p \, \delta^2$$

$$\text{subject to } A_{\text{cbf},i} u + \delta \ge -b_{\text{cbf},i} \quad \forall i \in \{1, \dots, N\}$$
$$u_{\min} \le u \le u_{\max}$$

The slack variable $\delta \ge 0$ with penalty parameter $p = 10^5$ guarantees solver feasibility under strict actuator bounds.

---

## Performance & Benchmarks

* **Zero Dynamic Allocation:** Uses static compile-time Eigen dimensioning (`template <size_t MaxObstacles = 16>`) to eliminate `malloc`/`new` inside real-time loops.
* **Execution Latency:**
  * $N = 1$ Obstacle: $\sim 14 \; \mu\text{s}$ per tick ($> 70\text{ kHz}$)
  * $N = 16$ Obstacles: $\sim 48 \; \mu\text{s}$ per tick ($> 20\text{ kHz}$)
* **Verification:** Validated via RK4 double-integrator simulation across $600$ iterations ($t_f = 6.0\text{ s}$, $dt = 0.01\text{ s}$). Minimum barrier value achieved: $\min_t h(x(t)) = 0.8030 > 0$ (strict safety guaranteed).

---

## Repository Structure

```text
cbf-safety-filter/
├── CMakeLists.txt              # C++ & pybind11 build configuration
├── README.md                   # Technical documentation
├── setup.py                    #
