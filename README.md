
# Real-Time High-Order Control Barrier Function (HO-CBF) Safety Filter

[![ci](https://github.com/master-ai0107/ho-cbf-safety-filter/actions/workflows/ci.yml/badge.svg)](https://github.com/master-ai0107/ho-cbf-safety-filter/actions/workflows/ci.yml)
![C++17](https://img.shields.io/badge/C%2B%2B-17-blue.svg)
![Python](https://img.shields.io/badge/Python-3.8%2B-green.svg)
![Eigen](https://img.shields.io/badge/Eigen-3.3%2B-orange.svg)
![Licence](https://img.shields.io/badge/Licence-MIT-brightgreen.svg)

A zero-allocation, real-time C++17 High-Order Control Barrier Function (HO-CBF) safety filter for autonomous robotic systems operating in dynamic environments. 

This repository provides an end-to-end framework: symbolic derivation via SymPy, zero-memory C++ QP optimization, pybind11 bindings, and continuous 4th-order Runge-Kutta (RK4) physics simulation.

---

## Technical Overview

### The Relative Degree r = 2 Safety Problem
For mechanical systems governed by second-order kinematics (ẋ = [vₓ, vᵧ, uₓ, uᵧ]ᵀ), control inputs **u** act on acceleration. Given a spatial distance barrier function to a dynamic obstacle *i*:

> **hᵢ(x, t) = ‖p - pₒ,ᵢ‖² - Rᵢ² ≥ 0**

Taking the first time derivative yields velocity terms without control inputs:

> **ḣᵢ(x, t) = 2 (p - pₒ,ᵢ)ᵀ (v - vₒ,ᵢ)**

Because L_g hᵢ(x) = 0, standard first-order Control Barrier Functions cannot constrain acceleration inputs directly.

### High-Order Formulation (HO-CBF)
We construct a sequence of higher-order barrier functions:

* **ψ₀,ᵢ(x)** = hᵢ(x)
* **ψ₁,ᵢ(x)** = ḣᵢ(x) + γ₁ hᵢ(x)  *(γ₁ > 0)*

To enforce forward invariance of the safe set C = {x : h(x) ≥ 0}, we demand:

> **ψ̇₁,ᵢ(x) + γ₂ ψ₁,ᵢ(x) ≥ 0  *(γ₂ > 0)***

Expanding ḧᵢ(x) yields a linear inequality in **u**. Written in the same
direction the solver uses, **aᵢᵀ u ≥ −βᵢ**, with:

* **aᵢ** = 2 (p − pₒ,ᵢ)
* **βᵢ** = 2 ‖v − vₒ,ᵢ‖² + (γ₁ + γ₂) ḣᵢ(x) + γ₁ γ₂ hᵢ(x)

The sign convention is stated once here and used consistently in the QP below
and in the code. An earlier version of this document wrote the constraint in
one direction here and the opposite direction in the QP.

---

## Minimal Intervention Quadratic Program (QP)

At each control frame (e.g. 1 kHz), the safety filter wraps an unconstrained nominal controller **u_nom** by solving:

> **min_{u ∈ ℝ², δ ≥ 0}  ½ ‖u - u_nom‖² + ½ p δ²**

**Subject to:**
* **aᵢᵀ u + δ ≥ −βᵢ**  *(∀i ∈ {1, ..., N})*
* **u_min ≤ u ≤ u_max**

The slack variable δ ≥ 0 with penalty parameter p = 10⁵ guarantees solver feasibility under strict actuator bounds.

---

## Solver

The QP is solved by a **primal active-set method** (`include/cbf/qp_solver.hpp`).
At each iteration it solves the KKT system of the equality-constrained
subproblem on the current working set, adds whichever constraint first blocks
the search direction, and drops constraints whose multipliers turn negative.
At convergence the KKT conditions hold, so the result is the exact minimum of
the QP rather than an approximation to it.

Three properties matter for real-time use:

* **A feasible starting point is available in closed form.** The slack enters
  every obstacle row with coefficient +1, so clamping the nominal command and
  setting δ to whatever the worst constraint needs is always feasible. No
  phase-one search is required.
* **Every iterate stays feasible.** The step length is truncated at the first
  constraint the direction would cross, so an early exit still returns a safe
  command — just not the optimal one. `solver_success` reports which case
  occurred.
* **Work is bounded.** Iterations are capped at 40.

### Verification

| Check | Result |
|---|---|
| Convergence failures, 20,000 random obstacle configurations (≤ 16 obstacles) | 0 |
| Infeasible solutions | 0 |
| Iterations | median 1, 99th percentile 5, max 15 |
| Suboptimal solutions vs exhaustive enumeration, 4,000 problems | 0 |

`tests/test_opt.cpp` is the test that establishes exactness: it compares the
solver against an exhaustive enumeration of every active set of size three or
fewer, which for a strictly convex QP in three variables is guaranteed to
contain the optimum. The largest cost gap observed is exactly zero.

### Note on a previous implementation

Earlier versions used a penalty projected-gradient method with a fixed step of
0.005. Projected gradient descent converges only while the step stays below
2/L, with L the largest Hessian eigenvalue; with a penalty weight of 500 and
constraint rows of magnitude 2·‖p − p_o‖, L reaches roughly 1.5 × 10⁵ for an
obstacle at five metres, so the stability condition demanded a step three
orders of magnitude smaller than the one used. Measured against an exact
solution of the same QP, that method returned commands a mean of 5.5 away on
commands bounded to ±10. It erred conservatively and so was not unsafe, but a
result that far from the optimum is not minimal intervention, which is the
property the formulation exists to provide.

---

## Performance & Benchmarks

* **Zero Dynamic Allocation:** Uses static compile-time Eigen dimensioning (`template <size_t MaxObstacles = 16>`) to eliminate `malloc`/`new` inside real-time loops.
* **Execution Latency** (desktop processor, not an embedded target):
  * N = 1 obstacle: ~0.3 µs per tick
  * N = 16 obstacles: ~0.7 µs per tick

  These figures establish that the algorithm is inexpensive, not that it meets
  any particular microcontroller's budget. A cross-compiled measurement on the
  intended target is the missing piece.
* **Verification:** Validated via RK4 double-integrator simulation across 600 iterations (t_f = 6.0 s, dt = 0.01 s). Minimum barrier value achieved: min_t h(x(t)) = 0.8030 > 0, so the robot stayed strictly inside the safe set throughout that run. This is evidence from one simulated scenario, not a proof of safety for all initial conditions.

---

## Repository Structure

```text
cbf-safety-filter/
├── CMakeLists.txt              # C++ & pybind11 build configuration
├── LICENSE                     # MIT
├── README.md                   # Technical documentation
├── setup.py                    # Python installation script
├── include/cbf/
│   ├── cbf_filter.hpp          # HO-CBF constraint construction and filter
│   └── qp_solver.hpp           # Primal active-set QP solver
├── src/
│   ├── main.cpp                # Benchmark and verification entry point
│   └── bindings.cpp            # pybind11 bindings
├── tests/
│   ├── test_qp.cpp             # Convergence and feasibility, 20k problems
│   ├── test_opt.cpp            # Exactness against exhaustive enumeration
│   └── bench_qp.cpp            # Solver latency
└── scripts/
    └── simulate_cbf.py         # RK4 closed-loop simulation
```

## Building and testing

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Eigen 3.3 or newer is required. The Python bindings additionally need
pybind11, which CMake fetches automatically if it is not installed.
