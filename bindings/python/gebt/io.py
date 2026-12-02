"""Readers for the structured geometry dumps used by the cross-validation cases.

The library does **not** parse YAML (or any other deck format).  Translating an input deck --
windIO/OpenFAST YAML, a spreadsheet, an external tool's output -- into the flat arrays the C ABI
takes is the binding's job, and this module holds the piece that is shared by the test suite: the
TSV dumps that ``xval/kynema/gen_*.cpp`` write from a builder's own model.

The most important one is :func:`read_iea15mw_beam_tsv`, which reads
``xval/data/iea15mw_beam.tsv``: the IEA-15-240-RWT blade exactly as kynema-fmb's ``BeamBuilder``
produced it from the windIO YAML (11 spectral nodes, 50 refined -- already twist-rotated --
sections, the 50-point segmented 2-point Gauss-Legendre quadrature and the damping ``mu``).  Both
the C++ cross-validation test (``tests/xval_iea15mw.cpp``) and its Python mirror
(``bindings/python/tests/mirror_dynamic.py``) start from that file, so the two ends run the same
discrete model instead of each re-implementing the YAML pipeline.

Example
-------
::

    import gebt

    beam = gebt.io.read_iea15mw_beam_tsv("xval/data/iea15mw_beam.tsv")
    model = gebt.Model(dynamic=True, dt=1e-3, rho_inf=0.4, atol=1e-10, rtol=1e-8, max_iter=20)
    model.add_beam(
        nodes=beam["nodes"],             # [(s, x0_7), ...]
        sections=beam["sections"],       # [(s, M6, C6), ...]
        quadrature=beam["quadrature"],   # [(xi, weight), ...]
        damping=beam["mu"],              # 6 floats
        root="prescribed",               # clamped root: enforced identity at the first node
    )

The TSV format is intentionally boring and stable (``#`` comments are metadata; every data row
is ``<tag> <numbers...>``)::

    # n_nodes <count>
    node <s> <x0[0]> ... <x0[6]>
    # n_sections <count>
    section <s> <M[36]> <C[36]>          (row major, material frame)
    # n_quad <count>
    quad <xi> <weight>
    # mu <mu[0]> ... <mu[5]>
"""

from __future__ import annotations

import numpy as np

__all__ = ["read_iea15mw_beam_tsv"]


def _line_error(path: str, number: int, message: str) -> ValueError:
    return ValueError(f"{path}:{number}: {message}")


def _numbers(path: str, number: int, tokens, count: int, what: str) -> np.ndarray:
    """Parse exactly ``count`` floats from ``tokens``; raise a located ``ValueError`` otherwise."""
    if len(tokens) != count:
        raise _line_error(
            path, number, f"{what} needs {count} values, got {len(tokens)}"
        )
    try:
        return np.array([float(token) for token in tokens], dtype=np.float64)
    except ValueError:
        raise _line_error(path, number, f"{what} contains a value that is not a number") from None


def _scalar(path: str, number: int, token, what: str) -> float:
    """Parse one float; raise a located ``ValueError`` otherwise."""
    try:
        return float(token)
    except ValueError:
        raise _line_error(path, number, f"{what} is not a number: {token!r}") from None


def read_iea15mw_beam_tsv(path="xval/data/iea15mw_beam.tsv") -> dict:
    """Read the IEA-15MW blade geometry dump written by ``xval/kynema/gen_iea15mw.cpp``.

    Parameters
    ----------
    path : str or os.PathLike
        Location of ``iea15mw_beam.tsv``.  A missing file raises :class:`FileNotFoundError`.

    Returns
    -------
    dict
        ``nodes``
            ``list[(s, x0)]`` -- one entry per beam node: the element parameter coordinate
            ``s`` in ``[0, 1]`` and the global reference pose ``x0`` as a 7-float
            ``[x, y, z, qw, qx, qy, qz]`` array (the ``u0``/``v0``/``vd0`` of the explicit node
            records default to identity/zero, which is what this dump means).
        ``sections``
            ``list[(s, M6, C6)]`` -- one entry per section, already in the final material frame
            (the dump stores the refined, twist-rotated matrices): ``s`` in ``[0, 1]``,
            ``M6``/``C6`` ``(6, 6)`` float64 row-major ``[axial, shear1, shear2, bend1, bend2,
            torsion]``.
        ``quadrature``
            ``list[(xi, weight)]`` -- the element-domain quadrature, used verbatim.
        ``mu``
            ``numpy.ndarray`` of 6 float64 stiffness-proportional damping coefficients.
        ``n_nodes``, ``n_sections``, ``n_quad``
            The counts declared in the file's ``#`` header (already checked against the rows).

    Raises
    ------
    FileNotFoundError
        The file does not exist.
    ValueError
        A row is malformed, a declared count disagrees with the number of rows, or a required
        declaration is missing.  The message names the file and line.
    """
    path = str(path)
    nodes = []
    sections = []
    quadrature = []
    mu = None
    declared = {"n_nodes": None, "n_sections": None, "n_quad": None}

    with open(path, encoding="utf-8") as stream:
        for number, raw in enumerate(stream, start=1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith("#"):
                tokens = line[1:].split()
                if not tokens:
                    continue
                key = tokens[0]
                if key in declared:
                    if len(tokens) != 2:
                        raise _line_error(
                            path, number, f"'{key}' requires exactly one count"
                        )
                    try:
                        declared[key] = int(tokens[1])
                    except ValueError:
                        raise _line_error(
                            path, number, f"'{key}' count is not an integer: {tokens[1]!r}"
                        ) from None
                    if declared[key] < 0:
                        raise _line_error(path, number, f"'{key}' count must be >= 0")
                elif key == "mu":
                    mu = _numbers(path, number, tokens[1:], 6, "mu")
                # Any other '#' line is free-form metadata (upstream/generator/date/...).
                continue

            tokens = line.split()
            tag = tokens[0]
            values = tokens[1:]
            if tag == "node":
                if len(values) != 1 + 7:
                    raise _line_error(
                        path,
                        number,
                        f"'node' requires s and 7 x0 values, got {len(values)} values",
                    )
                s = _scalar(path, number, values[0], f"node {number} s")
                x0 = _numbers(path, number, values[1:], 7, f"node {number} x0")
                nodes.append((s, x0))
            elif tag == "section":
                if len(values) != 1 + 36 + 36:
                    raise _line_error(
                        path,
                        number,
                        "'section' requires s, 36 mass values and 36 stiffness values, "
                        f"got {len(values)} values",
                    )
                s = _scalar(path, number, values[0], f"section {number} s")
                mass = _numbers(path, number, values[1:37], 36, f"section {number} mass")
                stiffness = _numbers(path, number, values[37:73], 36, f"section {number} stiffness")
                sections.append((s, mass.reshape(6, 6), stiffness.reshape(6, 6)))
            elif tag == "quad":
                if len(values) != 2:
                    raise _line_error(
                        path, number, f"'quad' requires xi and weight, got {len(values)} values"
                    )
                quadrature.append(
                    (
                        _scalar(path, number, values[0], f"quad {number} xi"),
                        _scalar(path, number, values[1], f"quad {number} weight"),
                    )
                )
            else:
                raise _line_error(path, number, f"unexpected row tag {tag!r}")

    for key, actual in (
        ("n_nodes", len(nodes)),
        ("n_sections", len(sections)),
        ("n_quad", len(quadrature)),
    ):
        expected = declared[key]
        if expected is None:
            raise ValueError(f"{path}: missing '# {key} <count>' declaration")
        if expected != actual:
            raise ValueError(
                f"{path}: '# {key} {expected}' declares {expected} rows, but {actual} were read"
            )
    if mu is None:
        raise ValueError(f"{path}: missing '# mu <mu[0]> ... <mu[5]>' line")

    return {
        "nodes": nodes,
        "sections": sections,
        "quadrature": quadrature,
        "mu": mu,
        "n_nodes": len(nodes),
        "n_sections": len(sections),
        "n_quad": len(quadrature),
    }
