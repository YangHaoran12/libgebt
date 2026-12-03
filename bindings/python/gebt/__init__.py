"""Python API for libgebt -- a ctypes binding over the C ABI in ``include/gebt/gebt_c.h``.

The package needs ``numpy`` (data exchange) and nothing else at runtime.  Importing it does
**not** load ``libgebt.so``; the library is loaded on the first :func:`abi_version` call or
``Model`` creation, finding it through ``GEBT_LIB`` -> the package's ``_libs/`` -> the
repository's ``build/libgebt.so`` -> ``ctypes.util.find_library("gebt")``.

Object model
------------
* :class:`Model` -- geometry/topology/constraint definitions; frozen by :meth:`Model.finalize`.
  ABI v1.1 adds standalone nodes (:meth:`Model.add_node`), point masses
  (:meth:`Model.add_mass_element`), axial springs (:meth:`Model.add_spring_element`) and the
  :class:`RotationControl` constraint kind.  ABI v1.2 adds the reference twist array
  (``Model.add_beam(twist=[(s, angle), ...])``), the :class:`SphericalJoint` (3 rows) and
  :class:`RevoluteJointTorque` (5 rows + torque) constraint kinds.  ABI v1.3 adds **explicit
  geometry**: ``Model.add_beam(nodes=[(s, x0_7), ...], quadrature=[(xi, weight), ...])`` hands
  the library the final discretisation (nodes with their element coordinate, final sections and
  quadrature points) instead of a sparse reference axis to fit.  Translating an input deck (YAML,
  TSV, ...) into those arrays is the *caller's* job: the library never parses YAML.  The shared
  structured-dump reader lives in :mod:`gebt.io` (``gebt.read_iea15mw_beam_tsv``).
* :class:`System` -- one simulation, a private snapshot of a finalized model.  One model can
  create any number of independent systems.  ABI v1.2 adds ``System.num_system_dofs``,
  :meth:`System.structural_matrices` (dense ``(n, n)`` ``(M, K, C)``), and the per-node initial
  conditions :meth:`System.set_node_velocity` / :meth:`System.set_node_acceleration`.
* :class:`Simulation` -- convenience shell holding one model plus one system (context manager).

Node numbering (ABI v1.1): standalone nodes come first (``0 .. n-1``, in ``add_node`` order),
then every beam node in body order.  ``Model.add_node`` returns that final global id; the beam
node ids are available through ``Model.body_node_range(body)`` / ``root_node`` / ``tip_node``.

Node states come back as a ``(num_nodes,)`` numpy structured array (:data:`NODE_DTYPE`, 264 B
per record) with named fields ``id``, ``position``, ``displacement``, ``velocity``,
``acceleration``, ``loads``; ``read_node_states(out=...)`` writes a caller-allocated array
instead.  All quaternions are ``[w, x, y, z]`` (scalar first), positions are metres, rotations
radians, and 6x6 sections are 36 row-major doubles in
``[axial, shear1, shear2, bend1, bend2, torsion]`` order.

Example
-------
::

    import numpy as np
    import gebt

    mass = np.diag([8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2])
    stiffness = np.diag([1368.17e3, 88.56e3, 38.78e3, 16.96e3, 59.12e3, 141.47e3])

    model = gebt.Model(dynamic=True, dt=0.005, rho_inf=0.0,
                       atol=1e-7, rtol=1e-5, max_iter=15)
    model.add_beam(
        element_order=4, quadrature="gauss-legendre", style="whole-beam",
        section_refinement=4,
        ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (10.0, 0.0, 0.0))],
        sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
        damping=np.zeros(6), root="fixed",
    )
    model.finalize()

    sim = model.system()
    sim.set_tip_load([0.0, 0.0, 150.0, 0.0, 0.0, 0.0])
    for _ in range(200):
        result = sim.step()               # StepResult; non-convergence does not raise
        tip = sim.node_states()[-1]       # structured record: tip["displacement"][0:3] ...
    sim.close()
    model.close()

Handles are **not thread safe**: use one handle per thread (separate systems from one model
are independent and may be stepped concurrently).
"""

from ._capi import (
    ABI_VERSION,
    CONSTRAINT_KIND_NAMES,
    CONSTRAINT_KINDS,
    GEBT_ABI_VERSION,
    GEBT_ERROR_MESSAGE_MAX,
    NODE_COLUMNS,
    NODE_DTYPE,
    NODE_FIELD_ACCELERATION,
    NODE_FIELD_DISPLACEMENT,
    NODE_FIELD_ID,
    NODE_FIELD_LOADS,
    NODE_FIELD_POSITION,
    NODE_FIELD_VELOCITY,
    NODE_FIELDS,
    GebtError,
    GebtInternalError,
    GebtInvalidArgumentError,
    GebtLinearSolveError,
    GebtMemoryError,
    GebtModelFrozenError,
    GebtRangeError,
    GebtSizeError,
    GebtStateError,
    NotConverged,
    abi_version,
    load_library,
    loaded_library_path,
)
from ._model import (
    Fixed,
    Model,
    Prescribed,
    RevoluteJoint,
    RevoluteJointTorque,
    RigidJoint,
    RotationControl,
    Simulation,
    SolutionParams,
    SphericalJoint,
    StepResult,
    System,
)
from .io import read_iea15mw_beam_tsv, read_windio_blade_yaml

__version__ = "1.3"

__all__ = [
    # version / loading
    "ABI_VERSION",
    "GEBT_ABI_VERSION",
    "GEBT_ERROR_MESSAGE_MAX",
    "CONSTRAINT_KINDS",
    "CONSTRAINT_KIND_NAMES",
    "abi_version",
    "load_library",
    "loaded_library_path",
    # io
    "read_iea15mw_beam_tsv",
    "read_windio_blade_yaml",
    # node layout
    "NODE_DTYPE",
    "NODE_COLUMNS",
    "NODE_FIELDS",
    "NODE_FIELD_ID",
    "NODE_FIELD_POSITION",
    "NODE_FIELD_DISPLACEMENT",
    "NODE_FIELD_VELOCITY",
    "NODE_FIELD_ACCELERATION",
    "NODE_FIELD_LOADS",
    # object model
    "Model",
    "System",
    "Simulation",
    "SolutionParams",
    "StepResult",
    # constraints
    "Fixed",
    "Prescribed",
    "RigidJoint",
    "RevoluteJoint",
    "RotationControl",
    "SphericalJoint",
    "RevoluteJointTorque",
    # exceptions
    "GebtError",
    "GebtInvalidArgumentError",
    "GebtRangeError",
    "GebtStateError",
    "GebtSizeError",
    "GebtLinearSolveError",
    "GebtMemoryError",
    "GebtInternalError",
    "GebtModelFrozenError",
    "NotConverged",
]
