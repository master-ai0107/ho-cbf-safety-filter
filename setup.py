from setuptools import setup
from pybind11.setup_helpers import Pybind11Extension, build_ext

ext_modules = [
    Pybind11Extension(
        "cbf_filter_py",
        ["src/bindings.cpp"],
        include_dirs=["include"],
        cxx_std=17,
    ),
]

setup(
    name="cbf_filter_py",
    version="1.0.0",
    author="Andrea Loroni",
    description="Python bindings for Real-Time HO-CBF C++ Safety Filter",
    ext_modules=ext_modules,
    cmdclass={"build_ext": build_ext},
    zip_safe=False,
)
