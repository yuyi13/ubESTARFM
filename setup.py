"""
Script: setup.py
Objective: Compile the C++ kernel into the Python extension ubestarfm._core.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-27
Last updated: 2026-12-27
Inputs: ubestarfm/_core.cpp and the headers in cpp/include/ubestarfm.
Outputs: The extension module ubestarfm/_core.
Usage: python -m pip install . (the metadata are in pyproject.toml)
Dependencies: setuptools, pybind11 and a C++17 compiler.
"""

import sys
from pathlib import Path

from pybind11.setup_helpers import Pybind11Extension, build_ext
from setuptools import setup

# The kernel uses std::thread, which needs this flag with GCC and Clang.
thread_flags = [] if sys.platform == "win32" else ["-pthread"]
# A change to a header of the kernel compiles the extension again.
headers = sorted(str(path) for path in Path("cpp/include/ubestarfm").glob("*.hpp"))

setup(
    ext_modules=[
        Pybind11Extension(
            "ubestarfm._core",
            ["ubestarfm/_core.cpp"],
            include_dirs=["cpp/include"],
            depends=headers,
            cxx_std=17,
            extra_compile_args=thread_flags,
            extra_link_args=thread_flags,
        )
    ],
    cmdclass={"build_ext": build_ext},
)
