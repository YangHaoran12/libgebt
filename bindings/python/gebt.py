"""ctypes loader for libgebt. Model construction is done in C++ for now; this module
exposes the state accessors and the step loop so a Python script can drive and inspect a
model through the C ABI.

The C ABI is implemented: include/gebt/gebt_c.h (pure C11) over the C++ facade in
include/gebt/api/, with the design decisions recorded in docs/abi_overview.md. This module
is still only a loader -- it finds and opens libgebt.so and exposes nothing else yet.

shortcut: the ctypes wrapper is not implemented yet. The next step is to follow
docs/python_binding_options.md (ctypes over the C ABI, a Simulation owning a model/system
pair); until then the C++ and C ABI tests are the real gate.
"""
import ctypes
import ctypes.util
import os


def _find_library():
    here = os.path.dirname(os.path.abspath(__file__))
    for candidate in (
        os.environ.get("GEBT_LIB"),
        os.path.join(here, "..", "..", "build", "libgebt.so"),
        ctypes.util.find_library("gebt"),
    ):
        if candidate and os.path.exists(candidate):
            return candidate
    raise OSError(
        "libgebt.so not found. Build with `cmake -S . -B build -DBUILD_SHARED_LIBS=ON "
        "&& cmake --build build` "
        "and set GEBT_LIB if it lives elsewhere."
    )


_lib = None


def load():
    """Load libgebt once and return the CDLL handle."""
    global _lib
    if _lib is None:
        _lib = ctypes.CDLL(_find_library())
    return _lib
