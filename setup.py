"""
The C core is compiled into the extension, so a wheel needs no installed
library; the bundle in data/bundle/ is copied into the package at build time.
Paths are relative to this file, which is why it lives at the repository root.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

from setuptools import Extension, setup
from setuptools.command.build_py import build_py

HERE = Path(__file__).resolve().parent

SOURCES = ["python/src/samba_module.c"] + sorted(
    os.path.relpath(p, HERE) for p in (HERE / "src").glob("*.c")
)

# The CMake warning set, minus two the CPython API forces (see merkmal's setup.py):
# -Wcast-function-type (PyMethodDef casts) and -Wmissing-prototypes (PyInit__native).
WARNINGS = ["-Wall", "-Wextra", "-Wpedantic", "-Wshadow", "-Wstrict-prototypes",
            "-Werror=implicit-function-declaration"]


class BuildWithBundle(build_py):
    """Copies data/bundle/ into the package."""

    def run(self):
        super().run()
        src = HERE / "data" / "bundle"
        dst = Path(self.build_lib) / "samba_sampler" / "bundle"
        if src.exists():
            shutil.rmtree(dst, ignore_errors=True)
            shutil.copytree(src, dst)


setup(
    cmdclass={"build_py": BuildWithBundle},
    options={"bdist_wheel": {"py_limited_api": "cp312"}},
    ext_modules=[
        Extension(
            "samba_sampler._native",
            sources=SOURCES,
            include_dirs=["include", "src"],
            define_macros=[("Py_LIMITED_API", "0x030C0000")],
            py_limited_api=True,
            # no fused multiply-add: the same bits on every platform
            extra_compile_args=["-std=c99", "-ffp-contract=off", *WARNINGS],
        )
    ],
)
