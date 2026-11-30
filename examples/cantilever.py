"""Placeholder driver mirroring tests/cantilever.cpp.

shortcut: blocked on the C ABI (include/gebt/gebt_c.h). The same model is expressed and
verified in C++ at tests/cantilever.cpp, which is what CI runs today.
"""
raise SystemExit(
    "examples/cantilever.py: waiting on the C ABI. Run `./build/gebt_cantilever` instead."
)
