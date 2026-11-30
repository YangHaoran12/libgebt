"""ctypes loader for libgebt. Model construction is done in C++ for now; this module
exposes the state accessors and the step loop so a Python script can drive and inspect a
model after the C ABI lands.

shortcut: no C ABI yet, so this only wraps what the current library exports (nothing).
It becomes useful once include/gebt/gebt_c.h is implemented; until then the smoke and
cantilever C++ tests are the real gate.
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
