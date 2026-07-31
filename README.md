# High-Order Control Barrier Function (HO-CBF) Safety Filter

A real-time, zero-allocation C++17 safety filter for dynamic obstacle avoidance using Quadratic Programming (QP), with seamless `pybind11` bindings for Python simulation workflows.

## Key Features
- **Relative Degree 2 Support:** High-Order Control Barrier Function (HO-CBF) formulation for acceleration-controlled systems.
- **Zero Dynamic Allocation:** All matrices and solvers pre-allocated using static Eigen dimensions in C++.
- **Soft Constraint Slack Coupling:** Prevents solver infeasibility under actuator saturation.
- **pybind11 C++ Extensions:** Direct Python integration for high-speed simulation in NumPy/SciPy.

## C++ Build Instructions
```bash
mkdir build && cd build
cmake ..
make
./cbf_benchmark
```

## Python Extension Build & Installation
```bash
# Option 1: Direct pip installation
pip install .

# Option 2: Build with CMake and import build/cbf_filter_py.so
mkdir build && cd build
cmake ..
make cbf_filter_py
```

## Running the Physics Simulation
```bash
python3 scripts/simulate_cbf.py
```
