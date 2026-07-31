cmake_minimum_required(VERSION 3.14)
project(cbf_safety_filter VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Eigen3 3.3 REQUIRED CONFIG)

include_directories(include ${EIGEN3_INCLUDE_DIRS})

# Standard C++ Executable Benchmark
add_executable(cbf_benchmark src/main.cpp)
target_link_libraries(cbf_benchmark PRIVATE Eigen3::Eigen)

# pybind11 Python Extension Module
find_package(pybind11 CONFIG QUIET)
if (NOT pybind11_FOUND)
    include(FetchContent)
    FetchContent_Declare(
        pybind11
        GIT_REPOSITORY https://github.com/pybind/pybind11.git
        GIT_TAG        v2.12.0
    )
    FetchContent_MakeAvailable(pybind11)
endif()

pybind11_add_module(cbf_filter_py src/bindings.cpp)
target_link_libraries(cbf_filter_py PRIVATE Eigen3::Eigen)
