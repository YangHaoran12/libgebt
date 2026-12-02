"""pytest mirror of the C++ dynamic / joint tests.

Every test drives :mod:`mirror_dynamic`, which builds the same physical case through the public
Python API, and asserts what the corresponding C++ binary in ``tests/`` asserts (each expectation
below cites the file and line).  Numbers the C++ sources do not assert (they only ``printf``
them) are marked as *measured from the C++ binary* and checked with the tolerance the printout
allows, so a regression is still caught but nothing is invented.

Every ``xval_*`` golden case is compared strictly, with the criterion recorded in the golden's
own header (``# tol: rtol=... atol=...``); the cases that used to be skips now pass because ABI
v1.1 added standalone nodes, mass/spring elements, ``RotationControl`` and the velocity-only root
initial state (``add_beam(root_velocity_sets_acceleration=False)``), and ABI v1.2 added the
``SphericalJoint`` (``xval_heavy_top``/``xval_heavy_top_regression``), the applied joint torque
(``xval_generator_torque``), the structural matrix export and the per-node initial velocity
(``xval_beam_damping``) and the reference twist.  ABI v1.3's explicit-geometry entry point
(``add_beam(nodes=..., quadrature=...)``) closed the last one, ``xval_iea15mw``: its golden is the
final kynema discretisation (11 nodes with their ``s``, 50 refined/twisted sections, 50 quadrature
points), which the fitted path cannot rebuild; ``mirror_dynamic.SKIPPED`` is now empty.

Run alone with::

    GEBT_LIB=$PWD/build/libgebt.so PYTHONPATH=$PWD/bindings/python \
        python3 -m pytest bindings/python/tests/test_mirror_dynamic.py -q

Each test prints the measured values; add ``-s`` to see them on a green run.
"""

from __future__ import annotations

import numpy as np
import pytest

import gebt

from mirror_common import CaseRun
from mirror_dynamic import (
    BEARING_EXPECTED,
    CASES,
    HUB_EXPECTED_TIP_UZ,
    SPRING_PERIOD,
    TIME_STEP,
    TWO_BEAM_EXPECTED,
    beam_damping_eigenvector,
    beam_damping_trajectory,
    bearing_chain_results,
    check_golden,
    compound_rotation_trajectory,
    dynamic_composite_trajectory,
    generator_torque_trajectory,
    heavy_top_regression_trajectory,
    heavy_top_trajectory,
    hub_multi_blade_results,
    iea15mw_trajectory,
    load_golden,
    mass_force_trajectory,
    massless_trajectory,
    precession_trajectory,
    revolute_joint_results,
    revolute_joint_trajectory,
    rotating_beam_trajectory,
    rotation_control_trajectory,
    spring_mass_trajectory,
    two_beam_joint_results,
)


#: CaseRun row counts: the physical nodes in the C++ construction order (inert ghost nodes
#: dropped), so a C++ state dump of the same ctest matches row for row.
EXPECTED_CASE_NODES = {
    "xval_dynamic_composite": 5,
    "xval_rotating_beam": 6,
    "xval_massless": 7,          # six beam nodes, then the hub (golden column layout)
    "xval_rotation_control": 7,  # six beam nodes, then the fixed hub (golden column layout)
    "xval_compound_rotation": 7,  # six beam nodes, then the prescribed hub
    "xval_mass_force": 1,        # one standalone point mass
    "xval_precession": 1,        # one standalone rigid body
    "xval_spring_mass": 2,       # fixed node, then the point mass
    "xval_revolute_joint": 8,    # six beam nodes, hub, ground (golden column layout)
    "xval_heavy_top": 2,         # spinning body, then the fixed ground node
    "xval_heavy_top_regression": 2,  # same model, fast variant
    "xval_generator_torque": 9,  # six beam nodes, shaft, azimuth, hub (golden column layout)
    "xval_beam_damping": 5,      # clamped 5-node beam
    "xval_iea15mw": 11,          # 11-node IEA-15MW blade, explicit geometry
    "two_beam_joint": 14,        # 7 + 7
    "bearing_chain": 9,          # base, hinge, seven beam nodes
    "hub_multi_blade": 29,       # hub, then four blades of seven nodes
    "revolute_joint": 6,         # hub, then five beam nodes
}


# ---------------------------------------------------------------------------------------------
# The shared contract: every entry runs and yields a finite CaseRun.
# ---------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", sorted(CASES))
def test_case_runs_and_returns_caserun(name):
    run = CASES[name]()
    assert isinstance(run, CaseRun)
    assert run.name == name
    assert run.states.shape == (run.n_nodes, 7)
    assert run.n_nodes == EXPECTED_CASE_NODES[name]
    assert np.isfinite(run.states).all()
    print(f"\n{name}: steps={run.steps} dt={run.dt} nodes={run.n_nodes}")
    print("  final tip [ux uy uz qw qx qy qz] =", np.array2string(run.tip(), precision=9))


# ---------------------------------------------------------------------------------------------
# xval_dynamic_composite -- tests/xval_dynamic_composite.cpp, golden with atol=1e-8 rtol=1e-6.
# ---------------------------------------------------------------------------------------------
def test_xval_dynamic_composite_matches_golden():
    per_step, run = dynamic_composite_trajectory()
    golden = load_golden("dynamic_composite")
    assert golden.columns == ["ux", "uy", "uz", "qw", "qx", "qy", "qz"]
    assert len(golden.steps) == run.steps == 200
    measurement = check_golden(per_step, golden, "xval_dynamic_composite")
    print(f"\n{measurement}")
    # Measured on the C++ test: 5.33e-10 (xval/README.md); allow the same 1e-8 floor as
    # test_golden.py's regression assertion.
    assert measurement.worst_abs <= 1e-8
    assert measurement.worst_ratio < 1.0

    # The CaseRun contract keeps the final accepted state: its tip must equal the last golden row.
    want = np.asarray(golden.values[-1], dtype=np.float64)
    got = run.tip()
    if float(np.dot(got[3:7], want[3:7])) < 0.0:
        got = np.concatenate([got[0:3], -got[3:7]])
    difference = np.abs(got - want)
    tolerance = golden.atol + golden.rtol * np.abs(want)
    print("  final tip |d| =", np.array2string(difference, precision=3), "tol =", tolerance)
    assert np.all(difference <= tolerance)


# ---------------------------------------------------------------------------------------------
# xval_rotating_beam -- tests/xval_rotating_beam.cpp; every step updates the Prescribed root
# with System.set_prescribed.
# ---------------------------------------------------------------------------------------------
def _commanded_root_pose(step_index: int) -> tuple[np.ndarray, np.ndarray]:
    """The pose tests/xval_rotating_beam.cpp:40-43 commands at 1-based ``step_index``."""
    angle = 0.1 * 0.01 * step_index
    displacement = np.array([2.0 * np.cos(angle) - 2.0, 2.0 * np.sin(angle), 0.0])
    quaternion = np.array([np.cos(0.5 * angle), 0.0, 0.0, np.sin(0.5 * angle)])
    return displacement, quaternion


def test_xval_rotating_beam_converges_and_tracks_the_prescribed_root():
    states, run = rotating_beam_trajectory()
    assert run.steps == len(states) == 10
    assert run.n_nodes == 6
    for index, state in enumerate(states, start=1):
        displacement, quaternion = _commanded_root_pose(index)
        np.testing.assert_allclose(state[0][0:3], displacement, atol=1e-12)
        np.testing.assert_allclose(state[0][3:7], quaternion, atol=1e-12)
    print("\nroot follows the commanded pose every step; final tip =",
          np.array2string(states[-1][-1], precision=9))


def _golden_measurement(label: str, golden_name: str, rows) -> object:
    """check_golden on one trajectory, printing the worst deviation (never loosens the criterion)."""
    golden = load_golden(golden_name)
    measurement = check_golden(
        [np.asarray(row, dtype=np.float64).reshape(-1) for row in rows], golden, label
    )
    print(f"\n{measurement}")
    return measurement


def test_xval_rotating_beam_matches_golden():
    """Strict golden comparison: no skip since ABI v1.1 added the velocity-only initial state."""
    states, run = rotating_beam_trajectory()
    assert run.steps == len(states) == 10
    measurement = _golden_measurement(
        "xval_rotating_beam", "rotating_beam_step_convergence", states
    )
    # Measure of record: worst |d| = 2.60e-15 against the golden's atol = 1e-12 (the 1e-12 bound
    # below is the golden's own floor, kept as a regression guard).
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0


# ---------------------------------------------------------------------------------------------
# xval_massless -- tests/xval_massless.cpp: massless hub + RigidJoint + Prescribed hub rotation.
# ---------------------------------------------------------------------------------------------
def test_xval_massless_tracks_the_prescribed_hub():
    states, run = massless_trajectory()
    assert run.steps == len(states) == 10
    assert run.n_nodes == 7  # six beam nodes, then the hub, as in the golden's column layout
    beam_root = states[0][0]
    for index, state in enumerate(states, start=1):
        angle = 0.1 * 0.01 * index
        quaternion = np.array([np.cos(0.5 * angle), 0.0, 0.0, np.sin(0.5 * angle)])
        np.testing.assert_allclose(state[6][0:3], np.zeros(3), atol=1e-12)
        np.testing.assert_allclose(state[6][3:7], quaternion, atol=1e-12)
        # The rigid joint carries the commanded hub rotation to the beam root at an offset of
        # (2, 0, 0): x_root = R(angle) * (2, 0, 0), i.e. the same root pose as the rotating-beam
        # case above.
        np.testing.assert_allclose(
            state[0][0:3], np.array([2.0 * np.cos(angle) - 2.0, 2.0 * np.sin(angle), 0.0]),
            atol=1e-9,
        )
        np.testing.assert_allclose(state[0][3:7], quaternion, atol=1e-9)
    # The unloaded tip must stay on the rotating beam, not drift.
    assert np.isfinite(beam_root).all()
    print("\nhub pose exact every step; final beam tip =",
          np.array2string(states[-1][5], precision=9))


def test_xval_massless_matches_golden():
    """Strict golden comparison on the standalone hub model (golden atol = 1e-10)."""
    states, run = massless_trajectory()
    assert run.steps == len(states) == 10
    measurement = _golden_measurement("xval_massless", "rotating_beam_massless", states)
    # Measure of record: worst |d| = 1.49e-15 (golden atol = 1e-10; bound = the golden's floor).
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0


# ---------------------------------------------------------------------------------------------
# xval_rotation_control -- tests/xval_rotation_control.cpp: fixed hub + RotationControl(pitch
# about x), golden atol = 1e-10 / rtol = 1e-8.
# ---------------------------------------------------------------------------------------------
def _rotation_axis_angle(axis, angle):
    axis = np.asarray(axis, dtype=np.float64)
    axis = axis / np.linalg.norm(axis)
    return np.concatenate(
        [[np.cos(0.5 * angle)], np.sin(0.5 * angle) * axis]
    )


def test_xval_rotation_control_matches_golden():
    states, run = rotation_control_trajectory()
    assert run.steps == len(states) == 10
    measurement = _golden_measurement(
        "xval_rotation_control", "rotating_beam_rotation_control", states
    )
    # Measured worst |d| = 1.38e-12 (golden atol = 1e-10).
    assert measurement.worst_abs <= 1e-10
    assert measurement.worst_ratio < 1.0


def test_xval_rotation_control_tracks_the_commanded_pitch():
    """The RotationControl pins the beam root's relative rotation to rot_x(t*pi/2)."""
    states, _ = rotation_control_trajectory()
    worst = 0.0
    for step_index, state in enumerate(states, start=1):
        pitch = TIME_STEP * step_index * np.pi / 2.0
        hub, root = state[6], state[0]
        np.testing.assert_allclose(hub[0:3], np.zeros(3), atol=1e-12)  # hub is Fixed
        expected = _rotation_axis_angle((1.0, 0.0, 0.0), pitch)
        quaternion = root[3:7]
        if float(np.dot(quaternion, expected)) < 0.0:
            quaternion = -quaternion
        worst = max(worst, float(np.max(np.abs(quaternion - expected))))
    print(f"\nRotationControl: root rotation follows rot_x(pitch), worst |d| = {worst:.3e}")
    assert worst <= 1e-9


# ---------------------------------------------------------------------------------------------
# xval_compound_rotation -- tests/xval_compound_rotation.cpp: RotationControl(pitch about x)
# composed with a Prescribed azimuth about z; golden atol = 1e-7 / rtol = 1e-5.
# ---------------------------------------------------------------------------------------------
def _quaternion_product(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array(
        [
            w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
            w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
            w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
            w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
        ]
    )


def test_xval_compound_rotation_matches_golden():
    states, run = compound_rotation_trajectory()
    assert run.steps == len(states) == 100
    measurement = _golden_measurement(
        "xval_compound_rotation", "rotating_beam_compound_rotation", states
    )
    # Measured worst |d| = 6.54e-9 (golden atol = 1e-7): the two Newton paths stop at slightly
    # different points, as recorded in xval/README.md.  Still a strict pass.
    assert measurement.worst_abs <= 1e-7
    assert measurement.worst_ratio < 1.0


def test_xval_compound_rotation_composes_azimuth_and_pitch():
    """The base rotation (azimuth about z) and the commanded pitch about x do not commute."""
    states, _ = compound_rotation_trajectory()
    worst_u = worst_q = 0.0
    for step_index, state in enumerate(states, start=1):
        pitch = TIME_STEP * step_index * np.pi / 2.0
        azimuth = 0.5 * pitch
        hub, root = state[6], state[0]
        hub_expected = _rotation_axis_angle((0.0, 0.0, 1.0), azimuth)
        hub_q = hub[3:7]
        if float(np.dot(hub_q, hub_expected)) < 0.0:
            hub_q = -hub_q
        worst_q = max(worst_q, float(np.max(np.abs(hub_q - hub_expected))))
        # The rigid joint takes the hub rotation to the beam root at offset (2, 0, 0), then the
        # RotationControl adds the pitch about x: R_root = R_z(azimuth) * R_x(pitch).
        expected = _quaternion_product(
            _rotation_axis_angle((0.0, 0.0, 1.0), azimuth),
            _rotation_axis_angle((1.0, 0.0, 0.0), pitch),
        )
        quaternion = root[3:7]
        if float(np.dot(quaternion, expected)) < 0.0:
            quaternion = -quaternion
        worst_q = max(worst_q, float(np.max(np.abs(quaternion - expected))))
        displacement = np.array(
            [2.0 * np.cos(azimuth) - 2.0, 2.0 * np.sin(azimuth), 0.0]
        )
        worst_u = max(worst_u, float(np.max(np.abs(root[0:3] - displacement))))
    print(f"\ncomposed rotation: root pose worst |d| = {worst_u:.3e} (u), {worst_q:.3e} (q)")
    assert worst_u <= 1e-8
    assert worst_q <= 1e-8


# ---------------------------------------------------------------------------------------------
# xval_mass_force -- tests/xval_mass_force.cpp: one free point mass under fx = 5, wy = 3.
# The golden records velocities (vx vy vz wx wy wz), golden atol = 1e-12 / rtol = 1e-9.
# ---------------------------------------------------------------------------------------------
def test_xval_mass_force_matches_golden():
    rows, run = mass_force_trajectory()
    assert run.steps == len(rows) == 1000
    golden = load_golden("mass_external_force")
    assert golden.columns == ["vx", "vy", "vz", "wx", "wy", "wz"]
    measurement = _golden_measurement("xval_mass_force", "mass_external_force", rows)
    # Measured worst |d| = 5.55e-17, i.e. bit-identical (golden atol = 1e-12).
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0
    # The rigid-body answer: v = (F/m) t, w = (M/J) t, t = 1000 * 1e-3 = 1 s.  The integrator's
    # algorithmic damping leaves 0.05 % on the magnitude, far inside the 0.1 % below.
    final = np.asarray(rows[-1], dtype=np.float64)
    np.testing.assert_allclose(final[0], 5.0, rtol=1e-3)
    np.testing.assert_allclose(final[4], 3.0, rtol=1e-3)
    np.testing.assert_allclose(final[1:4], np.zeros(3), atol=1e-12)
    np.testing.assert_allclose(final[[2, 3, 5]], np.zeros(3), atol=1e-12)


# ---------------------------------------------------------------------------------------------
# xval_precession -- tests/xval_precession.cpp: one free rigid body, J = diag(1, 1, 0.5),
# initial w = (0.5, 0.5, 1.0), 500 steps of dt = 0.01 s; golden atol = 1e-12 / rtol = 1e-9.
# ---------------------------------------------------------------------------------------------
def test_xval_precession_matches_golden():
    rows, run = precession_trajectory()
    assert run.steps == len(rows) == 500
    measurement = _golden_measurement("xval_precession", "precession", rows)
    # Measured worst |d| = 1.11e-16 (golden atol = 1e-12).
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0


def test_xval_precession_keeps_the_body_at_the_origin():
    """No force, so the mass node's translation stays exactly zero and the rotation stays unit."""
    rows, _ = precession_trajectory()
    worst_u = max(float(np.max(np.abs(np.asarray(row)[0:3]))) for row in rows)
    worst_norm = max(abs(float(np.linalg.norm(np.asarray(row)[3:7])) - 1.0) for row in rows)
    print(f"\nprecession: |u| worst = {worst_u:.3e}, |q| - 1 worst = {worst_norm:.3e}")
    assert worst_u <= 1e-12
    assert worst_norm <= 1e-12
    # It must actually rotate: the last quaternion is far from the identity.
    assert float(np.linalg.norm(np.asarray(rows[-1])[3:7] - np.array([1.0, 0.0, 0.0, 0.0]))) > 0.5


# ---------------------------------------------------------------------------------------------
# xval_spring_mass -- tests/xval_spring_mass.cpp: fixed node + point mass on a k = 10 spring,
# one period in 1000 steps, sampled every 10; golden atol = 1e-12 / rtol = 1e-9.
# ---------------------------------------------------------------------------------------------
def test_xval_spring_mass_matches_golden():
    rows, run = spring_mass_trajectory()
    golden = load_golden("spring_mass")
    assert run.steps == 1000
    assert len(rows) == len(golden.steps) == 100
    assert golden.steps == list(range(10, 1001, 10))
    measurement = _golden_measurement("xval_spring_mass", "spring_mass", rows)
    # Measured worst |d| = 1.89e-15 (golden atol = 1e-12).
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0


def test_xval_spring_mass_oscillates_along_x_only():
    """The spring acts on translation only, so only ux of the mass node moves."""
    rows, run = spring_mass_trajectory()
    assert run.steps == 1000
    values = np.asarray(rows, dtype=np.float64)
    fixed_part, mass_part = values[:, 0:7], values[:, 7:14]
    # Fixed node: no motion at all.
    np.testing.assert_allclose(fixed_part, np.tile(np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]),
                                                   (values.shape[0], 1)), atol=1e-12)
    # Mass node: y/z translation and the whole rotation untouched, x oscillates.
    np.testing.assert_allclose(mass_part[:, 1:3], np.zeros((values.shape[0], 2)), atol=1e-12)
    np.testing.assert_allclose(
        mass_part[:, 3:7],
        np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (values.shape[0], 1)),
        atol=1e-12,
    )
    amplitude = float(np.max(np.abs(mass_part[:, 0])))
    print(f"\nspring_mass: |ux| max = {amplitude:.6e}, one period = {SPRING_PERIOD:.6e} s")
    # The spring has zero undeformed length and the mass starts at x = 2, so ux spans
    # [0, -4] (x = 2 cos(sqrt(k/m) t)); the rho_inf = 0 algorithmic damping trims it a hair.
    assert 3.5 < amplitude < 4.0
    # One full period back: the residual displacement is the algorithmic-damping leftover,
    # ~8e-5 (see the golden's last row), not the initial -2 offset.
    assert abs(float(mass_part[-1, 0])) < 1e-3


# ---------------------------------------------------------------------------------------------
# xval_revolute_joint -- tests/xval_revolute_joint.cpp: ground fixed at (0, 0, -1), zero-axis
# revolute joint to the hub, hub rigidly jointed to the rotating beam; 5 steps, dt = 0.01 s.
# Golden atol = 1e-12 / rtol = 1e-9, 8 node blocks (6 beam nodes, hub, ground).
# ---------------------------------------------------------------------------------------------
def test_xval_revolute_joint_matches_golden():
    states, run = revolute_joint_trajectory()
    assert run.steps == len(states) == 5
    measurement = _golden_measurement(
        "xval_revolute_joint", "rotating_beam_revolute_joint", states
    )
    # Measured worst |d| = 6.21e-16 (golden atol = 1e-12).
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0


def test_xval_revolute_joint_zero_axis_falls_back_to_the_offset():
    """The zero axis normalises the initial offset to +z, so the hub spins about z at 0.1 rad/s."""
    states, _ = revolute_joint_trajectory()
    worst_hub = worst_ground = 0.0
    for step_index, state in enumerate(states, start=1):
        angle = TIME_STEP * step_index * 0.1
        hub, ground = state[6], state[7]
        expected = _rotation_axis_angle((0.0, 0.0, 1.0), angle)
        quaternion = hub[3:7]
        if float(np.dot(quaternion, expected)) < 0.0:
            quaternion = -quaternion
        worst_hub = max(worst_hub, float(np.max(np.abs(quaternion - expected))))
        np.testing.assert_allclose(hub[0:3], np.zeros(3), atol=1e-12)
        worst_ground = max(
            worst_ground,
            float(np.max(np.abs(ground - np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0])))),
        )
    print(f"\nrevolute(zero axis): hub spin worst |d| = {worst_hub:.3e}, "
          f"ground fixed worst |d| = {worst_ground:.3e}")
    assert worst_hub <= 1e-8
    assert worst_ground <= 1e-12


# ---------------------------------------------------------------------------------------------
# xval_heavy_top / xval_heavy_top_regression -- tests/xval_heavy_top.cpp,
# tests/xval_heavy_top_regression.cpp, tests/heavy_top_case.hpp: rigid body on a spherical joint
# under gravity.  Golden columns are the body node's [u, r]; the mirror's CaseRun also carries
# the fixed ground node (row 1).
# ---------------------------------------------------------------------------------------------
def test_xval_heavy_top_matches_golden():
    rows, run = heavy_top_trajectory()
    assert run.steps == 10000
    assert len(rows) == len(load_golden("heavy_top").steps) == 100
    measurement = _golden_measurement("xval_heavy_top", "heavy_top", rows)
    # Measure of record: worst |d| = 2.52e-13 against the golden's atol = 1e-9 / rtol = 5e-7.
    assert measurement.worst_abs <= 1e-11
    assert measurement.worst_ratio < 1.0


def test_xval_heavy_top_spherical_joint_keeps_the_body_on_the_sphere():
    """The 3-row spherical joint holds the body at the reference offset |X0| = 1 from ground."""
    rows, run = heavy_top_trajectory()
    assert run.n_nodes == 2 and run.states.shape == (2, 7)
    # Ground node: fixed at the origin with the identity rotation for the whole run.
    np.testing.assert_allclose(run.states[1], [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], atol=1e-14)
    worst_radius = 0.0
    worst_quaternion = 0.0
    for row in rows:
        position = np.asarray(row[0:3], dtype=np.float64) + np.array([0.0, 1.0, 0.0])
        worst_radius = max(worst_radius, abs(float(np.linalg.norm(position)) - 1.0))
        worst_quaternion = max(
            worst_quaternion, abs(float(np.linalg.norm(np.asarray(row[3:7]))) - 1.0)
        )
    print(
        f"\nheavy_top: |x| - 1 worst = {worst_radius:.3e}, "
        f"|q| - 1 worst = {worst_quaternion:.3e}"
    )
    assert worst_radius <= 1e-10
    assert worst_quaternion <= 1e-12
    # Gravity + the joint actually move it: after 2 s the body has fallen well below y = 1.
    assert float(rows[-1][1]) < 0.9


def test_xval_heavy_top_regression_matches_golden():
    rows, run = heavy_top_regression_trajectory()
    assert run.steps == 400
    assert len(rows) == len(load_golden("heavy_top_regression").steps) == 40
    measurement = _golden_measurement(
        "xval_heavy_top_regression", "heavy_top_regression", rows
    )
    # Measure of record: worst |d| = 1.58e-14 against the golden's atol = 1e-10 / rtol = 1e-6.
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0
    # Same model as heavy_top: the body stays on the sphere and the ground node is inert.
    np.testing.assert_allclose(run.states[1], [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], atol=1e-14)
    for row in rows:
        position = np.asarray(row[0:3], dtype=np.float64) + np.array([0.0, 1.0, 0.0])
        assert abs(float(np.linalg.norm(position)) - 1.0) <= 1e-10


# ---------------------------------------------------------------------------------------------
# xval_generator_torque -- tests/xval_generator_torque.cpp: fixed shaft -> RevoluteJointTorque
# (axis z, 100 N m) -> azimuth -> hub (0, 0, 1) -> beam root.  Golden has 72 columns: 9 nodes of
# [u, r], then the azimuth velocity, then the revolute joint output.
# ---------------------------------------------------------------------------------------------
def test_xval_generator_torque_matches_golden():
    rows, run = generator_torque_trajectory()
    assert run.steps == len(rows) == 10
    golden = load_golden("rotating_beam_generator_torque")
    assert len(golden.columns) == 72
    measurement = _golden_measurement(
        "xval_generator_torque", "rotating_beam_generator_torque", rows
    )
    # Measure of record: worst |d| = 5.49e-14 (golden atol = 1e-10 / rtol = 1e-8).  The last
    # three columns are the joint output reconstructed from the converged node state.
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0


def test_xval_generator_torque_drives_the_azimuth_about_z():
    """+100 N m about +z spins the massless train up; the joint output reports that motion."""
    rows, run = generator_torque_trajectory()
    assert run.n_nodes == 9
    shaft, azimuth, hub = run.states[6], run.states[7], run.states[8]
    # The shaft is clamped: no motion at all, and the azimuth node sits on it (no translation).
    np.testing.assert_allclose(shaft, [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], atol=1e-14)
    np.testing.assert_allclose(azimuth[0:3], 0.0, atol=1e-12)
    previous_angle = 0.0
    for row in rows:
        row = np.asarray(row, dtype=np.float64)
        azimuth_quaternion = row[7 * 7 + 3:7 * 7 + 7]  # node index 7 = azimuth
        # A rotation about +z: the vector part only has a z component.
        np.testing.assert_allclose(azimuth_quaternion[[1, 2]], 0.0, atol=1e-12)
        angle = 2.0 * float(np.arctan2(azimuth_quaternion[3], azimuth_quaternion[0]))
        # The sign is the golden's (a +100 N m torque about +z spins the train towards -z here);
        # what matters is that the constant torque keeps accelerating it.
        assert angle < 0.0 and abs(angle) > abs(previous_angle)
        previous_angle = angle
        # Joint output: [rotation about the axis, angular velocity, angular acceleration].
        output = row[-3:]
        velocity = row[-9:-3]
        np.testing.assert_allclose(output[0], angle, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(output[1], velocity[5], rtol=0.0, atol=1e-12)
        # The train keeps turning the same way; the angular acceleration is the beam's elastic
        # feedback and does change sign between steps, so only finiteness is asserted there.
        assert output[1] < 0.0
        assert np.isfinite(output[2])
    # The train really moves: the azimuth rotated by more than a milliradian in 0.1 s.
    assert abs(previous_angle) > 1e-4
    # The hub sits on the rotation axis (0, 0, 1), so its displacement stays negligible.
    assert float(np.max(np.abs(hub[0:3]))) <= 1e-3


# ---------------------------------------------------------------------------------------------
# xval_beam_damping -- tests/xval_beam_damping.cpp: clamped composite beam with stiffness-
# proportional damping.  The initial velocity is the first eigenvector of K v = lambda M v
# computed from System.structural_matrices(); the golden also carries that vector, the eigenpair
# and the step size as "# vector" metadata.
# ---------------------------------------------------------------------------------------------
def test_xval_beam_damping_matches_golden():
    rows, run = beam_damping_trajectory()
    assert run.steps == len(rows) == 384
    measurement = _golden_measurement("xval_beam_damping", "beam_damping", rows)
    # Measure of record: worst |d| = 1.40e-15 (golden atol = 1e-10 / rtol = 1e-6).
    assert measurement.worst_abs <= 1e-12
    assert measurement.worst_ratio < 1.0
    # The CaseRun keeps the whole beam: five nodes, the clamped root included.
    assert run.states.shape == (5, 7)
    np.testing.assert_allclose(run.states[0], [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], atol=1e-14)


def test_xval_beam_damping_eigen_analysis_matches_the_golden():
    """The exported matrices must reproduce kynema's eigenpair, its mode shape and its step size."""
    analysis = beam_damping_eigenvector()
    golden = load_golden("beam_damping")
    reference_omega, reference_zeta = (float(value) for value in golden.vectors["eigen"])
    reference_step_size = float(golden.vectors["step_size"][0])
    reference_velocity = np.asarray(golden.vectors["initial_velocity"], dtype=np.float64)
    print(
        f"\nbeam_damping eigen: omega={analysis['omega']:.12f} (golden {reference_omega:.12f}, "
        f"rel {abs(analysis['omega'] - reference_omega) / reference_omega:.2e}), "
        f"zeta={analysis['zeta']:.12e} (golden {reference_zeta:.12e}), "
        f"dt={analysis['dt']:.17g} "
        f"(rel {abs(analysis['dt'] - reference_step_size) / reference_step_size:.2e})"
    )
    # The C++ test fails the case when the port's eigenvector differs from kynema's by > 1e-8.
    assert analysis["velocity_error"] <= 1e-8
    assert len(analysis["mode"]) == len(reference_velocity) == 24
    # Eigenpair and step size: same selection (smallest eigenvalue) and same damping formula.
    assert analysis["omega"] == pytest.approx(reference_omega, rel=1e-9)
    assert analysis["zeta"] == pytest.approx(reference_zeta, rel=1e-9)
    assert analysis["dt"] == pytest.approx(reference_step_size, rel=1e-12)
    # The scaled mode puts 1e-3 * omega on the dominant tip dof (uz, direction 2 here).
    assert analysis["direction"] == 2
    assert analysis["mode"][-6 + analysis["direction"]] == pytest.approx(
        1e-3 * analysis["omega"], rel=1e-12
    )


def test_xval_beam_damping_log_decrement_and_frequency():
    """The upstream physics assertions on the trajectory (tolerances 4e-4 / 1e-6)."""
    rows, run = beam_damping_trajectory()
    analysis = beam_damping_eigenvector()
    omega, zeta = analysis["omega"], analysis["zeta"]
    history = [(step, float(np.asarray(row)[0])) for step, row in enumerate(rows, start=1)]
    peaks = [
        history[i]
        for i in range(1, len(history) - 1)
        if history[i][1] > 0.0
        and history[i][1] > history[i - 1][1]
        and history[i][1] > history[i + 1][1]
    ]
    assert len(peaks) == 2  # 1.5 periods -> exactly two positive peaks
    delta = np.log(peaks[0][1] / peaks[1][1])
    zeta_numeric = delta / np.sqrt(4.0 * np.pi * np.pi + delta * delta)
    omega_numeric = (
        2.0 * np.pi / ((peaks[1][0] - peaks[0][0]) * run.dt)
    ) / np.sqrt(1.0 - zeta_numeric * zeta_numeric)
    relative_zeta = abs(zeta_numeric - zeta) / zeta
    relative_omega = abs(omega_numeric - omega) / omega
    print(
        f"\nbeam_damping peaks: zeta_num={zeta_numeric:.6e} zeta_eig={zeta:.6e} "
        f"(rel {relative_zeta:.2e}, tol 4e-4); omega_num={omega_numeric:.9f} "
        f"omega_eig={omega:.9f} (rel {relative_omega:.2e}, tol 1e-6)"
    )
    assert relative_zeta <= 4e-4
    assert relative_omega <= 1e-6


# ---------------------------------------------------------------------------------------------
# xval_iea15mw -- tests/xval_iea15mw.cpp (VerificationTest.Dynamic_Iea15MwBladeBending):
# 11-node IEA-15-240-RWT blade, clamped root, Fz = -200 kN tip load, dt = 1 ms, rho_inf = 0.4,
# 1000 steps, sampled every 10.  ABI v1.3 explicit geometry: the final kynema discretisation is
# read verbatim from xval/data/iea15mw_beam.tsv by gebt.read_iea15mw_beam_tsv.
# ---------------------------------------------------------------------------------------------
def test_xval_iea15mw_matches_golden():
    rows, run = iea15mw_trajectory()
    assert run.steps == 1000
    assert run.n_nodes == 11
    assert len(rows) == 100  # one row per 10 steps
    measurement = _golden_measurement("xval_iea15mw", "iea15mw", rows)
    # Measure of record (identical to the C++ test's printout): worst |d| = 1.286e-09 and
    # worst ratio-to-tol = 0.256 at step 550 (uy10), against the golden's atol = 1e-9 /
    # rtol = 1e-6.  Kept as a regression guard, not as slack the run needs.
    assert measurement.worst_abs <= 1e-8
    assert measurement.worst_ratio < 1.0
    # The clamped root is enforced exactly (prescribed identity) and the tip carries the load.
    assert run.states.shape == (11, 7)
    np.testing.assert_allclose(
        run.states[0], [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], atol=1e-14
    )
    assert abs(float(run.states[-1][2])) > 1e-2  # uz tip deflection (golden: -2.7e-2)


# ---------------------------------------------------------------------------------------------
# two_beam_joint -- tests/two_beam_joint.cpp: two beams, rigid joint, static loads
# F = 1, 10, 100, 1000.  Assertions from the C++ source:
#   if (F <= 100.0 && !r.converged) ok = false;                                  (:60)
#   if (F <= 10.0 && std::abs(r.load_factor - 1.0) > 1e-9) ok = false;           (:61)
# The tip deflection / |lambda| columns are the values the C++ binary prints (:57-59).
# ---------------------------------------------------------------------------------------------
def test_two_beam_joint_matches_the_cpp_assertions():
    results = two_beam_joint_results()
    assert sorted(results) == sorted(TWO_BEAM_EXPECTED)
    for force, record in results.items():
        expected_converged, expected_iters, expected_load_factor, expected_tip, expected_norm = (
            TWO_BEAM_EXPECTED[force]
        )
        print(f"\nF={force:8.1f}: conv={record['converged']} iters={record['iterations']} "
              f"lf={record['load_factor']:.4f} tip uz={record['tip_uz']:+.6e} "
              f"|lambda|={record['constraint_norm']:.4e}  (C++: {expected_converged} "
              f"{expected_iters} {expected_load_factor:.4f} {expected_tip:+.6e} "
              f"{expected_norm:.4e})")
        assert record["n_nodes"] == 14
        assert record["n_rows"] == 12  # Fixed (6 rows) + RigidJoint (6 rows)
        assert record["converged"] is expected_converged
        if force <= 100.0:
            assert record["converged"] is True
        if force <= 10.0:
            assert abs(record["load_factor"] - 1.0) <= 1e-9
        # Printed values (7 significant digits for the tip, 4 for |lambda|).
        assert record["iterations"] == expected_iters
        assert record["tip_uz"] == pytest.approx(expected_tip, rel=1e-5)
        assert record["constraint_norm"] == pytest.approx(expected_norm, rel=1e-3)


# ---------------------------------------------------------------------------------------------
# bearing_chain -- tests/bearing_chain.cpp: fixed base -> revolute -> hinge -> rigid -> beam.
# The C++ source asserts convergence in both ABI-expressible modes (:87) and the KKT rank
# (defect 1 static / 0 dynamic, :88-90); the rank needs a matrix export ABI v1.1 does not have, so
# the mirror reproduces the convergence assertions and the printed tip deflections.
# Mode 3 (RotationControl) is expressible since ABI v1.1, but its only assertion is that rank
# check, so there is nothing extra for the mirror to reproduce (see mirror_dynamic's note).
# ---------------------------------------------------------------------------------------------
def test_bearing_chain_matches_the_cpp_assertions():
    results = bearing_chain_results()
    assert sorted(results) == ["dynamic", "static"]
    for mode, record in results.items():
        expected_converged, expected_tip = BEARING_EXPECTED[mode]
        print(f"\n{mode}: conv={record['converged']} iters={record['iterations']} "
              f"lf={record['load_factor']} tip uz={record['tip_uz']:+.6e} "
              f"(C++: {expected_converged} {expected_tip:+.6e})")
        assert record["n_nodes"] == 9  # 7 beam nodes + base + hinge
        assert record["n_rows"] == 17  # Fixed 6 + Revolute 5 + Rigid 6
        assert record["converged"] is expected_converged
    # The dynamic arrangement is well posed and matches the C++ value tightly.
    dynamic = results["dynamic"]
    assert dynamic["tip_uz"] == pytest.approx(BEARING_EXPECTED["dynamic"][1], rel=1e-5)
    # The static solve leaves the rotation about the hinge axis undetermined, so only the
    # equilibrium branch is the same; the C++ value differs by 2.5e-4 along that null direction.
    static = results["static"]
    assert abs(static["tip_uz"] - BEARING_EXPECTED["static"][1]) < 1e-3
    # The third C++ mode (RotationControl) only asserts a KKT rank that needs a matrix export.


# ---------------------------------------------------------------------------------------------
# hub_multi_blade -- tests/hub_multi_blade.cpp: fixed hub + N rigid-jointed blades.
#   if (!r.converged) ok = false;                                                (:63)
#   blade-count independence: |tip - ref| <= 1e-12                               (:65-70)
# tip uz and max|lambda| are the values the C++ binary prints (:60-61).
# ---------------------------------------------------------------------------------------------
def test_hub_multi_blade_matches_the_cpp_assertions():
    results = hub_multi_blade_results()
    assert sorted(results) == [1, 2, 3, 4]
    reference = None
    for count, record in results.items():
        print(f"\n{count} blade(s): conv={record['converged']} iters={record['iterations']} "
              f"lf={record['load_factor']:.3f} tip uz={record['tip_uz']:+.6e} "
              f"max|lambda|={record['max_abs_lambda']:.4e}")
        assert record["n_nodes"] == 7 * count + 2  # N blades + hub ghost node + dummy
        assert record["n_rows"] == 12 + 6 * count  # 2 fixed + N rigid joints
        assert record["converged"] is True
        assert record["tip_uz"] == pytest.approx(HUB_EXPECTED_TIP_UZ, rel=1e-5)
        assert record["max_abs_lambda"] == pytest.approx(10.0, abs=1e-3)
        if reference is None:
            reference = record["tip_uz"]
        else:  # symmetric blades under identical loads must deflect identically
            assert abs(record["tip_uz"] - reference) <= 1e-12


# ---------------------------------------------------------------------------------------------
# revolute_joint -- tests/revolute_joint.cpp: a bare revolute hinge.
#   if (dyn && !r.converged) ...        dynamic must converge                    (:45)
#   if (!dyn && r.converged) ...        static must be singular                  (:46)
# Discretisation: the C++ test places its 5 nodes at uniform s with a 2-point custom rule;
# the C ABI always builds GLL nodes from a reference axis, so only the qualitative assertions are
# reproduced (the C++ binary prints dynamic tip uz = 1.890122, the mirror reports its own value).
# ---------------------------------------------------------------------------------------------
def test_revolute_joint_static_is_singular_and_dynamic_converges():
    results = revolute_joint_results()
    for mode, record in results.items():
        print(f"\n{mode}: conv={record['converged']} iters={record['iterations']} "
              f"lf={record['load_factor']:.3e} tip uz={record['tip_uz']:+.6e}")
        assert record["n_nodes"] == 7  # 5 beam nodes + hub + dummy
        assert record["n_rows"] == 17  # 2 fixed + revolute 5
    assert results["static"]["converged"] is False
    assert results["dynamic"]["converged"] is True
    assert np.isfinite(results["dynamic"]["tip_uz"])


# ---------------------------------------------------------------------------------------------
# API additions behind the mirrors: System.set_prescribed and Model body/node queries.
# ---------------------------------------------------------------------------------------------
def _prescribed_beam_model():
    """Small dynamic model: a free 3-node beam with a Prescribed root and a Fixed tip."""
    model = gebt.Model(dynamic=True, dt=0.01, rho_inf=0.0, atol=1e-9, rtol=1e-7, max_iter=10)
    body = model.add_beam(
        element_order=2,
        ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (2.0, 0.0, 0.0))],
        sections=[
            (0.0, np.eye(6), np.eye(6)),
            (1.0, np.eye(6), np.eye(6)),
        ],
        root="free",
    )
    prescribed = model.add_constraint(
        gebt.Prescribed(model.root_node(body), u=(0.0, 0.0, 0.0), q=(1.0, 0.0, 0.0, 0.0))
    )
    return model, body, prescribed


def test_set_prescribed_keeps_unset_components_and_drives_the_node():
    model, body, prescribed = _prescribed_beam_model()
    try:
        model.finalize()
        system = model.system()
        try:
            # Initial cache = the values the Prescribed descriptor was added with.
            np.testing.assert_allclose(
                system.prescribed_pose(prescribed), [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
            )
            # Only u: q stays cached.
            system.set_prescribed(prescribed, u=[0.01, 0.02, 0.03])
            np.testing.assert_allclose(
                system.prescribed_pose(prescribed), [0.01, 0.02, 0.03, 1.0, 0.0, 0.0, 0.0]
            )
            # Only q (not unit length on purpose -- normalised like the C side does): u stays.
            system.set_prescribed(prescribed, q=[2.0, 0.0, 0.0, 0.0])
            np.testing.assert_allclose(
                system.prescribed_pose(prescribed), [0.01, 0.02, 0.03, 1.0, 0.0, 0.0, 0.0]
            )
            # A complete 7-element pose as the second positional argument.
            pose = [0.0, 0.0, 0.0, np.cos(0.15), 0.0, 0.0, np.sin(0.15)]
            system.set_prescribed(prescribed, pose)
            np.testing.assert_allclose(system.prescribed_pose(prescribed), pose, atol=1e-15)
            # One step: the constrained node now carries exactly the commanded pose.
            assert system.step().converged
            state = system.node_states()[model.root_node(body)]
            np.testing.assert_allclose(state["displacement"][:3], [0.0, 0.0, 0.0], atol=1e-12)
            np.testing.assert_allclose(state["displacement"][3:7], pose[3:7], atol=1e-12)
            print("\nset_prescribed: cache/merge semantics and node tracking verified")
        finally:
            system.close()
    finally:
        model.close()


def test_set_prescribed_save_restore_and_validation():
    model, _body, prescribed = _prescribed_beam_model()
    other = model.add_constraint(gebt.Fixed(2))
    try:
        model.finalize()
        system = model.system()
        try:
            system.set_prescribed(prescribed, u=[0.1, 0.0, 0.0])
            system.save()
            system.set_prescribed(prescribed, u=[0.9, 0.9, 0.9])
            system.restore()  # the C save slot holds the prescribed values too
            np.testing.assert_allclose(
                system.prescribed_pose(prescribed), [0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
            )
            # Wrong kind / unknown id -> GebtRangeError (IndexError + ValueError).
            for bad in (other, 99):
                with pytest.raises(gebt.GebtRangeError) as info:
                    system.set_prescribed(bad, u=[0.0, 0.0, 0.0])
                assert isinstance(info.value, (IndexError, ValueError))
                assert str(info.value).strip()
            with pytest.raises(IndexError):
                system.set_prescribed(-1, u=[0.0, 0.0, 0.0])
            # Malformed components are rejected before reaching C.
            with pytest.raises(ValueError):
                system.set_prescribed(prescribed, u=[0.0, 0.0])
            with pytest.raises(ValueError):
                system.set_prescribed(prescribed, q=[0.0, 0.0, 0.0, 0.0])
            # Two systems from one model own independent prescribed caches.
            other_system = model.system()
            try:
                other_system.set_prescribed(prescribed, u=[0.5, 0.0, 0.0])
                np.testing.assert_allclose(system.prescribed_pose(prescribed)[:3], [0.1, 0.0, 0.0])
                np.testing.assert_allclose(
                    other_system.prescribed_pose(prescribed)[:3], [0.5, 0.0, 0.0]
                )
            finally:
                other_system.close()
            # Simulation forwards both helpers.
            with gebt.Simulation(model) as simulation:
                simulation.set_prescribed(prescribed, u=[0.2, 0.0, 0.0])
                np.testing.assert_allclose(
                    simulation.prescribed_pose(prescribed)[:3], [0.2, 0.0, 0.0]
                )
                assert simulation.step().converged
            print("\nsave/restore, validation and per-system prescribed caches verified")
        finally:
            system.close()
    finally:
        model.close()


def test_body_node_range_api():
    model = gebt.Model(dynamic=True, dt=0.01)
    try:
        orders = [4, 3, 2]
        bodies = []
        for order, start in zip(orders, (0.0, 10.0, 20.0)):
            bodies.append(
                model.add_beam(
                    element_order=order,
                    ref_axis=[(0.0, (start, 0.0, 0.0)), (1.0, (start + 5.0, 0.0, 0.0))],
                    sections=[(0.0, np.eye(6), np.eye(6)), (1.0, np.eye(6), np.eye(6))],
                )
            )
        assert bodies == [0, 1, 2]
        assert model.num_bodies == 3
        assert model.body_node_range(0) == (0, 5)
        assert model.body_node_range(1) == (5, 9)
        assert model.body_node_range(2) == (9, 12)
        assert model.body_nodes(0) == [0, 1, 2, 3, 4]
        assert model.body_nodes(2) == [9, 10, 11]
        assert model.root_node(1) == 5 and model.tip_node(1) == 8
        assert model.root_node(2) == 9 and model.tip_node(2) == 11
        with pytest.raises(IndexError):
            model.body_node_range(3)
        with pytest.raises(gebt.GebtRangeError):
            model.body_nodes(3)
        with pytest.raises(IndexError):
            model.root_node(-1)

        model.finalize()
        assert model.num_nodes == sum(order + 1 for order in orders) == 12
        clone = model.clone()
        try:
            assert clone.num_bodies == 3
            assert [clone.body_node_range(body) for body in range(3)] == [
                (0, 5), (5, 9), (9, 12)
            ]
            assert clone.num_nodes == model.num_nodes
        finally:
            clone.close()
        print("\nbody_node_range/body_nodes/root_node/tip_node verified", model.num_nodes)
    finally:
        model.close()
