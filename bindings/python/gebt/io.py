"""Readers that translate an external blade definition into the explicit-geometry arrays.

The library does **not** parse YAML (or any other deck format).  Translating an input deck --
windIO/OpenFAST YAML, a spreadsheet, an external tool's output -- into the flat arrays the C ABI
takes is the binding's job, and this module holds the two readers the Python distribution ships:

* :func:`read_windio_blade_yaml` -- **user input**: reads the windIO ``components.blade`` keys
  (reference axis, twist, 6x6 mass/stiffness) straight out of the IEA-15-240-RWT YAML and builds
  the explicit node/section/quadrature lists itself.  This is the workflow a real study starts
  from and what the free-decay tutorial demonstrates.
* :func:`read_iea15mw_beam_tsv` -- **regression data**: reads ``xval/data/iea15mw_beam.tsv``, the
  FINAL discretisation kynema-fmb's ``BeamBuilder`` produced from the same YAML (11 spectral
  nodes, 50 refined -- already twist-rotated -- sections, the 50-point segmented 2-point
  Gauss-Legendre quadrature and the damping ``mu``).  The C++ cross-validation test
  (``tests/xval_iea15mw.cpp``) and its Python mirror (``bindings/python/tests/mirror_dynamic.py``)
  both start from that file, so the two ends run the same discrete model instead of each
  re-implementing the YAML pipeline.  It is *not* the reader a user of an arbitrary windIO deck
  should copy: it only understands this checkout's fixed dump format.

Examples
--------
User input (windIO YAML, tutorial discretisation)::

    import gebt

    beam = gebt.io.read_windio_blade_yaml("xval/data/iea15mw_blade.yaml")
    model = gebt.Model(dynamic=True, dt=1e-3, rho_inf=0.4)
    model.add_beam(
        nodes=beam["nodes"],             # [(s, x0_7), ...]
        sections=beam["sections"],       # [(s, M6, C6), ...]
        quadrature=beam["quadrature"],   # [(xi, weight), ...]  (weights sum to 2)
        damping=beam["mu"],              # 6 floats
        root="fixed",
    )

Golden regression data (kynema's final discretisation)::

    beam = gebt.io.read_iea15mw_beam_tsv("xval/data/iea15mw_beam.tsv")
    model.add_beam(
        nodes=beam["nodes"], sections=beam["sections"], quadrature=beam["quadrature"],
        damping=beam["mu"], root="prescribed",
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

__all__ = ["read_iea15mw_beam_tsv", "read_windio_blade_yaml"]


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


# ---------------------------------------------------------------------------------------------
# windIO YAML -> explicit geometry (the reader a user of a windIO deck should start from)
# ---------------------------------------------------------------------------------------------
#
# windIO conventions this reader implements (all verified against ``iea15mw_beam.tsv``, which
# kynema's own ``BeamBuilder`` produced from the same YAML):
#
# * The reference axis is parameterised by ``s`` in [0, 1] and windIO stores the blade along
#   +z (``ReferenceAxisOrientation::Z`` in kynema's builder).  libgebt's beam frame puts the
#   reference axis on local 1 (+x), so the builder re-expresses a windIO vector
#   ``(x, y, z)`` as ``(z, y, -x)``.  The same block-diagonal rotation applies to a section
#   matrix (its translational and rotational 3x3 blocks).
# * A section matrix is the symmetric 6x6 from the 21 upper-triangle values, in windIO's
#   ``[x, y, z, rx, ry, rz]`` order.
# * The reference twist rotates the section matrix about local 1 as ``R C R^T``, with the
#   angle NEGATED (``AddRefAxisTwist(grid, -twist)`` in kynema's builder).
#
# Doing the two rotations in that order and interpolating the 21 values at the same ``s``
# reproduces the TSV dump's M_star/C_star to round-off, so the tutorial's YAML and TSV modes
# describe the same blade.  The *discretisation* is this reader's own: cosine-spaced nodes and
# a ``segments x points_per_segment`` Gauss-Legendre rule, i.e. a tutorial-grade model, not a
# mirror of kynema's spline fit / section refinement.

#: windIO reference axis (+z) -> libgebt beam frame (+x): ``(x, y, z) -> (z, y, -x)``.
_WINDIO_TO_BEAM = np.array(
    [
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ],
    dtype=np.float64,
)

#: Indices of the upper triangle (row major, diagonal included) of a symmetric 6x6 matrix.
_UPPER_TRIANGLE = np.triu_indices(6)

#: Gauss-Legendre node/weight tables on the segment reference domain ``[-1, 1]``.
_GAUSS_LEGENDRE = {
    1: ([0.0], [2.0]),
    2: (
        [-0.5773502691896257, 0.5773502691896257],
        [1.0, 1.0],
    ),
    3: (
        [-0.7745966692414834, 0.0, 0.7745966692414834],
        [0.5555555555555556, 0.8888888888888888, 0.5555555555555556],
    ),
    4: (
        [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526],
        [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538],
    ),
    5: (
        [-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640],
        [0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665,
         0.2369268850561891],
    ),
}


def _windio_child(path, node, key: str, what: str):
    """Return ``node[key]``, raising a located ``ValueError`` when it is missing."""
    if not isinstance(node, dict) or key not in node:
        raise ValueError(f"{path}: {what} has no {key!r} entry")
    return node[key]


def _windio_grid(path: str, what: str, node) -> tuple[np.ndarray, np.ndarray]:
    """Parse a windIO ``{grid, values}`` mapping into two float64 arrays.

    Validates that ``grid`` is 1-D, strictly ascending and has one entry per value row, and
    that everything is finite.  Raises a located ``ValueError`` otherwise.
    """
    if not isinstance(node, dict):
        raise ValueError(f"{path}: {what} must be a mapping with 'grid' and 'values'")
    try:
        grid = np.asarray(node["grid"], dtype=np.float64)
        values = np.asarray(node["values"], dtype=np.float64)
    except KeyError as error:
        raise ValueError(f"{path}: {what} is missing the {error.args[0]!r} key") from None
    except (TypeError, ValueError) as error:
        raise ValueError(f"{path}: {what} is not numeric: {error}") from None
    if grid.ndim != 1:
        raise ValueError(f"{path}: {what}.grid must be a flat list of numbers")
    if values.ndim not in (1, 2):
        raise ValueError(
            f"{path}: {what}.values must be a list of numbers or a list of equal-length lists"
        )
    if values.shape[0] != grid.size:
        raise ValueError(
            f"{path}: {what} has {grid.size} grid points but {values.shape[0]} value rows"
        )
    if not np.all(np.isfinite(grid)) or not np.all(np.isfinite(values)):
        raise ValueError(f"{path}: {what} contains NaN or infinity")
    if grid.size > 1 and not np.all(np.diff(grid) > 0.0):
        raise ValueError(f"{path}: {what}.grid must be strictly ascending")
    return grid, values


def _windio_blade(path: str, document):
    """Return the ``components.blade`` mapping of a full windIO deck or a blade sub-node."""
    if not isinstance(document, dict):
        raise ValueError(f"{path}: expected a YAML mapping at the top level")
    if "components" in document:
        components = document["components"]
        if not isinstance(components, dict) or "blade" not in components:
            raise ValueError(f"{path}: 'components' has no 'blade' entry")
        blade = components["blade"]
    elif "blade" in document:
        blade = document["blade"]
    else:
        blade = document  # already the components.blade node
    if not isinstance(blade, dict):
        raise ValueError(f"{path}: the blade node must be a mapping")
    for key in ("outer_shape_bem", "elastic_properties_mb"):
        if key not in blade:
            raise ValueError(f"{path}: blade is missing the {key!r} block")
    return blade


def _symmetric_6x6(values: np.ndarray) -> np.ndarray:
    """Expand 21 upper-triangle values (row major, diagonal first in each row) to a 6x6."""
    matrix = np.zeros((6, 6), dtype=np.float64)
    matrix[_UPPER_TRIANGLE] = values
    matrix[_UPPER_TRIANGLE[1], _UPPER_TRIANGLE[0]] = values
    return matrix


def _section_rotation(twist: float) -> np.ndarray:
    """6x6 section-frame rotation: windIO -> beam frame, then ``-twist`` about local 1."""
    cosine, sine = np.cos(-twist), np.sin(-twist)
    rot_x = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, cosine, -sine],
            [0.0, sine, cosine],
        ],
        dtype=np.float64,
    )
    rotation = np.zeros((6, 6), dtype=np.float64)
    rotation[:3, :3] = rot_x @ _WINDIO_TO_BEAM
    rotation[3:, 3:] = rotation[:3, :3]
    return rotation


def _quaternion_from_tangent(tangent: np.ndarray) -> np.ndarray:
    """Minimal rotation ``[w, x, y, z]`` taking the local 1 axis ``(1, 0, 0)`` to ``tangent``."""
    cosine = 1.0 + float(tangent[0])
    if cosine < 1.0e-12:  # tangent ~ -x: 180 degrees about +z (also takes +x to -x)
        return np.array([0.0, 0.0, 0.0, 1.0], dtype=np.float64)
    quaternion = np.array(
        [cosine, 0.0, -float(tangent[2]), float(tangent[1])], dtype=np.float64
    )
    return quaternion / np.linalg.norm(quaternion)


def read_windio_blade_yaml(path, *, n_nodes: int = 11, segments: int = 10,
                           points_per_segment: int = 2) -> dict:
    """Read the IEA-15-240-RWT blade out of a windIO YAML deck and build explicit geometry.

    This is the "user input" path: the windIO deck is the source of truth and the reader does
    the deck-to-arrays translation in Python (the library never parses YAML).  It reads only
    the four blade keys the tutorial needs --

    * ``components.blade.outer_shape_bem.reference_axis.{x,y,z}`` -- ``{grid, values}``;
    * ``components.blade.outer_shape_bem.twist`` -- ``{grid, values}``;
    * ``components.blade.elastic_properties_mb.six_x_six.stiff_matrix``/``inertia_matrix`` --
      ``{grid, values}`` with 21 upper-triangle values per station;

    -- and returns the ``nodes``/``sections``/``quadrature``/``mu`` lists
    :meth:`Model.add_beam` takes on its explicit-geometry path.  The returned dict has the same
    shape as :func:`read_iea15mw_beam_tsv`'s (plus ``meta``), so either reader can feed the
    same script.

    Parameters
    ----------
    path : str or os.PathLike
        A full windIO deck (``components.blade...``), or the ``components.blade`` sub-node, or
        a mapping whose top level is already the blade node.  A missing file raises
        :class:`FileNotFoundError`.
    n_nodes : int, default 11
        Number of beam nodes on the cosine distribution
        ``0.5 * (1 - cos(pi * i / (n_nodes - 1)))``, ``i = 0 .. n_nodes - 1``.  This is a
        tutorial-grade discretisation of the reference axis, not kynema's spectral fit.
    segments : int, default 10
        Each beam element is split into ``segments`` equal pieces in ``s``; every piece gets
        its own Gauss-Legendre rule.
    points_per_segment : int, default 2
        Gauss-Legendre order per segment (1-5).  The default ``10 x 2`` = 20 sections and 20
        quadrature points.

    Returns
    -------
    dict
        ``nodes``
            ``list[(s, x0)]`` -- global reference pose ``x0`` as a 7-float
            ``[x, y, z, qw, qx, qy, qz]`` array.  ``s`` is the element parameter in ``[0, 1]``;
            the position is the interpolated reference axis and the quaternion the minimal
            rotation taking the local 1 axis ``(1, 0, 0)`` onto the unit tangent (central
            differences in the interior, one-sided at the ends).  ``u0``/``v0``/``vd0`` are
            left to the caller (identity/zero).
        ``sections``
            ``list[(s, M6, C6)]`` -- one entry per quadrature point, in the final material
            frame (windIO frame rotation and the negated reference twist already applied):
            6x6 float64 mass and stiffness matrices, order ``[axial, shear1, shear2, bend1,
            bend2, torsion]``.
        ``quadrature``
            ``list[(xi, weight)]`` -- ``xi = 2 s - 1`` in ``[-1, 1]``, in ascending order, with
            the same ``s`` as ``sections``.  Weights are the element-domain weights the
            library expects (the same normalization as the TSV): each Gauss weight is divided
            by ``segments`` (the 2-point rule gives ``1 / segments`` per point), so the whole
            element integrates to 2.
        ``mu``
            ``numpy.ndarray`` of 6 zeros -- the YAML deck carries no damping coefficients.
        ``n_nodes``, ``n_sections``, ``n_quad``
            Counts (``n_sections == n_quad == segments * points_per_segment``).
        ``meta``
            ``source`` (the path), ``frame`` (a one-line description of the beam frame) and the
            ``segments``/``points_per_segment`` of the rule that was used.

    Raises
    ------
    FileNotFoundError
        The YAML file does not exist.
    ValueError
        A required windIO key is missing, a ``grid``/``values`` pair is inconsistent, a
        section row is not 21 values, the two section grids differ, or an argument is out of
        range.
    ImportError
        PyYAML is not installed (``pip install pyyaml``).

    Notes
    -----
    The windIO deck stores the span along +z (kynema's ``ReferenceAxisOrientation::Z``); this
    reader expresses the geometry in libgebt's beam frame (reference axis on +x) and rotates
    the section matrices the same way, then applies the reference twist about local 1 with the
    angle negated.  Section matrices therefore match ``xval/data/iea15mw_beam.tsv`` at equal
    ``s`` to round-off; what differs is the discretisation (nodes, section stations and
    quadrature), which is this tutorial's own, simplified choice -- not a golden mirror.

    Requires **PyYAML** (imported lazily, so :mod:`gebt` itself still needs only numpy).
    """
    try:
        import yaml
    except ImportError:
        raise ImportError("pip install pyyaml") from None

    if isinstance(n_nodes, bool) or not isinstance(n_nodes, int) or n_nodes < 2:
        raise ValueError(f"n_nodes must be an integer >= 2, got {n_nodes!r}")
    if isinstance(segments, bool) or not isinstance(segments, int) or segments < 1:
        raise ValueError(f"segments must be an integer >= 1, got {segments!r}")
    if points_per_segment not in _GAUSS_LEGENDRE:
        raise ValueError(
            f"points_per_segment must be one of {sorted(_GAUSS_LEGENDRE)} "
            f"(Gauss-Legendre order), got {points_per_segment!r}"
        )

    path = str(path)
    with open(path, encoding="utf-8") as stream:
        document = yaml.safe_load(stream)
    blade = _windio_blade(path, document)

    outer = _windio_child(path, blade, "outer_shape_bem", "the blade node")
    reference_axis = _windio_child(path, outer, "reference_axis", "outer_shape_bem")
    twist_node = _windio_child(path, outer, "twist", "outer_shape_bem")
    elastic = _windio_child(path, blade, "elastic_properties_mb", "the blade node")
    six_x_six = _windio_child(path, elastic, "six_x_six", "elastic_properties_mb")
    stiffness_node = _windio_child(path, six_x_six, "stiff_matrix", "six_x_six")
    inertia_node = _windio_child(path, six_x_six, "inertia_matrix", "six_x_six")

    # --- reference axis: one shared [0, 1] grid, three value lists ---------------------------
    axis_grid = None
    axis_values = []
    for name in ("x", "y", "z"):
        node = _windio_child(path, reference_axis, name, "reference_axis")
        grid, values = _windio_grid(path, f"reference_axis.{name}", node)
        if values.ndim != 1:
            raise ValueError(f"{path}: reference_axis.{name}.values must be a flat list")
        if axis_grid is None:
            axis_grid = grid
        elif not np.array_equal(grid, axis_grid):
            raise ValueError(f"{path}: reference_axis x/y/z must share the same grid")
        axis_values.append(values)

    twist_grid, twist_values = _windio_grid(path, "twist", twist_node)
    if twist_values.ndim != 1:
        raise ValueError(f"{path}: twist.values must be a flat list")
    stiffness_grid, stiffness_values = _windio_grid(path, "stiff_matrix", stiffness_node)
    inertia_grid, inertia_values = _windio_grid(path, "inertia_matrix", inertia_node)
    for what, values in (("stiff_matrix", stiffness_values), ("inertia_matrix", inertia_values)):
        if values.ndim != 2 or values.shape[1] != 21:
            raise ValueError(
                f"{path}: {what}.values must hold 21 symmetric-tensor values per station, "
                f"got shape {values.shape}"
            )
    if stiffness_grid.size != inertia_grid.size or not np.allclose(
        stiffness_grid, inertia_grid, rtol=0.0, atol=1.0e-8
    ):
        raise ValueError(f"{path}: stiff_matrix and inertia_matrix are not on the same grid")

    # --- nodes: cosine-spaced stations, reference axis interpolated there, q0 from the tangent
    s_nodes = 0.5 * (1.0 - np.cos(np.pi * np.arange(n_nodes) / (n_nodes - 1)))
    windio_positions = np.column_stack(
        [np.interp(s_nodes, axis_grid, values) for values in axis_values]
    )
    positions = windio_positions @ _WINDIO_TO_BEAM.T

    tangents = np.empty_like(positions)
    tangents[1:-1] = (positions[2:] - positions[:-2]) / (s_nodes[2:] - s_nodes[:-2])[:, None]
    tangents[0] = (positions[1] - positions[0]) / (s_nodes[1] - s_nodes[0])
    tangents[-1] = (positions[-1] - positions[-2]) / (s_nodes[-1] - s_nodes[-2])
    tangents /= np.linalg.norm(tangents, axis=1)[:, None]

    nodes = []
    for index, s in enumerate(s_nodes):
        x0 = np.empty(7, dtype=np.float64)
        x0[:3] = positions[index]
        x0[3:] = _quaternion_from_tangent(tangents[index])
        nodes.append((float(s), x0))

    # --- sections + quadrature: one section exactly at every quadrature point -----------------
    rule_nodes, rule_weights = _GAUSS_LEGENDRE[points_per_segment]
    sections = []
    quadrature = []
    for segment in range(segments):
        for rule_node, rule_weight in zip(rule_nodes, rule_weights):
            s = (segment + 0.5 * (1.0 + rule_node)) / segments
            inertia = np.array(
                [np.interp(s, inertia_grid, inertia_values[:, column]) for column in range(21)]
            )
            stiffness = np.array(
                [np.interp(s, stiffness_grid, stiffness_values[:, column]) for column in range(21)]
            )
            rotation = _section_rotation(float(np.interp(s, twist_grid, twist_values)))
            mass_matrix = rotation @ _symmetric_6x6(inertia) @ rotation.T
            stiffness_matrix = rotation @ _symmetric_6x6(stiffness) @ rotation.T
            sections.append((float(s), mass_matrix, stiffness_matrix))
            # Each segment is 2/segments wide in xi, so a rule weight on the segment's own
            # [-1, 1] scales by 1/segments; across the element the weights then sum to 2.
            quadrature.append((float(2.0 * s - 1.0), float(rule_weight / segments)))

    return {
        "nodes": nodes,
        "sections": sections,
        "quadrature": quadrature,
        "mu": np.zeros(6, dtype=np.float64),
        "n_nodes": n_nodes,
        "n_sections": len(sections),
        "n_quad": len(quadrature),
        "meta": {
            "source": path,
            "frame": "beam frame (reference axis on +x; kynema ReferenceAxisOrientation::Z)",
            "segments": segments,
            "points_per_segment": points_per_segment,
        },
    }
