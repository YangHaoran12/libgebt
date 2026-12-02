"""Contract tests for the libgebt Python API (C ABI v1.3).

Covers the C ABI contract (as far as Python can observe it): ABI version and frozen layout,
status-code -> exception mapping, model freeze, index/buffer errors, non-convergence semantics,
independent systems from one model, save/restore, handle lifetime, the constraint kinds and the
v1.1 additions (standalone nodes, mass/spring elements, RotationControl, the initial-condition
decomposition flag), the v1.2 additions (reference twist, SphericalJoint, RevoluteJointTorque,
structural matrix export, per-node initial velocity/acceleration) and the v1.3 additions
(explicit geometry: ``add_beam(nodes=..., quadrature=...)``, the 416 B beam descriptor and the
``gebt_quadrature_point`` value type).
"""

from __future__ import annotations

import ctypes
from contextlib import ExitStack

import numpy as np
import pytest

import gebt
from gebt import _capi

FROZEN_SIZES = {
    "Header": 16,
    "Vec3": 24,
    "Vec6": 48,
    "Pose": 56,
    "Matrix6": 288,
    "NodeInput": 216,
    "QuadraturePoint": 16,
    "NodeData": 264,
    "NodeLoads": 48,
    "Section": 600,
    "BeamInput": 416,
    "Params": 96,
    "StepResult": 80,
    "Constraint": 160,
    "MassElement": 312,
    "SpringElement": 48,
}

#: v1.2/v1.3 field offsets that Python must observe (from include/gebt/gebt_c.h).
FROZEN_OFFSETS = {
    "BeamInput": {
        "element_order": 16,
        "root_velocity_sets_acceleration": 352,
        "ref_twist_s": 360,
        "ref_twist": 368,
        "n_twist": 376,
        # v1.3 explicit geometry.
        "nodes": 384,
        "n_nodes": 392,
        "quadrature": 400,
        "n_quadrature": 408,
    },
    "QuadraturePoint": {"xi": 0, "weight": 8},
    "Constraint": {"kind": 16, "control": 152},
    "NodeInput": {"x0": 0, "u0": 56, "v0": 112, "vd0": 160, "s": 208},
    "MassElement": {"h": 0, "node": 16, "M_star": 24},
    "SpringElement": {
        "h": 0,
        "node0": 16,
        "node1": 24,
        "stiffness": 32,
        "undeformed_length": 40,
    },
}

NODE_FIELD_OFFSETS = {
    "id": 0,
    "position": 8,
    "displacement": 64,
    "velocity": 120,
    "acceleration": 168,
    "loads": 216,
}


def test_abi_version():
    assert gebt.ABI_VERSION == gebt.GEBT_ABI_VERSION == 0x00010003
    assert gebt.abi_version() == 0x00010003
    assert gebt.__version__ == "1.3"


def test_frozen_layout():
    """ctypes structs and NODE_DTYPE must match the frozen ABI v1.3 layout in gebt_c.h."""
    for name, expected in FROZEN_SIZES.items():
        assert ctypes.sizeof(getattr(_capi, name)) == expected, name
    assert ctypes.sizeof(_capi.NodeData) == 264
    assert gebt.NODE_DTYPE.itemsize == 264 == ctypes.sizeof(_capi.NodeData)
    assert gebt.NODE_COLUMNS == 32
    assert tuple(gebt.NODE_DTYPE.names) == tuple(gebt.NODE_FIELDS)
    for field, offset in NODE_FIELD_OFFSETS.items():
        assert gebt.NODE_DTYPE.fields[field][1] == offset, field
    for name, offsets in FROZEN_OFFSETS.items():
        ctype = getattr(_capi, name)
        for field, offset in offsets.items():
            assert getattr(ctype, field).offset == offset, f"{name}.{field}"
    # v1.2 constraint kinds: the descriptor's kind field must agree with the mapping.
    assert gebt.CONSTRAINT_KINDS["rotation_control"] == 4
    assert gebt.CONSTRAINT_KINDS["spherical_joint"] == 5
    assert gebt.CONSTRAINT_KINDS["revolute_joint_torque"] == 6
    for name, kind in gebt.CONSTRAINT_KINDS.items():
        assert gebt.CONSTRAINT_KIND_NAMES[kind] == name
    assert set(gebt.CONSTRAINT_KINDS.values()) == {0, 1, 2, 3, 4, 5, 6}


def test_model_rejects_zero_time_step():
    with pytest.raises(ValueError) as info:
        gebt.Model(dt=0.0)
    message = str(info.value)
    assert message.strip()
    assert "time step" in message.lower()


def test_add_beam_rejects_zero_element_order(make_model, add_standard_beam):
    model = make_model()
    try:
        with pytest.raises(ValueError) as info:
            add_standard_beam(model, element_order=0)
        message = str(info.value)
        assert message.strip()
        assert "element_order" in message
        assert model.num_nodes == 0
    finally:
        model.close()


def test_model_is_frozen_after_finalize(make_model, add_standard_beam):
    with ExitStack() as stack:
        model = stack.enter_context(make_model())
        add_standard_beam(model)
        assert model.num_nodes == 0  # not finalized yet
        assert not model.finalized
        model.finalize()
        assert model.finalized
        assert model.num_nodes == 5
        model.finalize()  # idempotent no-op
        with pytest.raises(gebt.GebtModelFrozenError) as info:
            add_standard_beam(model)
        assert str(info.value).strip()
        assert isinstance(info.value, RuntimeError)  # unified hybrid catch
        with pytest.raises(gebt.GebtModelFrozenError):
            model.add_constraint(gebt.Fixed(0))
        with pytest.raises(gebt.GebtError):
            model.add_constraint(gebt.Fixed(0))


def test_bad_node_index_raises_index_error(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        with pytest.raises(IndexError):
            sim.set_node_load(999, np.zeros(6))
        with pytest.raises(IndexError):
            sim.add_node_load(-1, np.zeros(6))
        with pytest.raises(gebt.GebtRangeError):
            sim.set_node_load(5, np.zeros(6))


def test_node_state_buffer_contract(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        assert sim.num_nodes == 5

        states = sim.node_states()
        assert states.shape == (5,)
        assert states.dtype == gebt.NODE_DTYPE
        assert states["id"].tolist() == [0, 1, 2, 3, 4]

        out = np.empty(sim.num_nodes, dtype=gebt.NODE_DTYPE)
        assert sim.read_node_states(out=out) is out
        np.testing.assert_array_equal(
            out["position"], states["position"]
        )  # freshly built system: same state
        # A larger buffer is accepted; only the first num_nodes records are written.
        big = np.zeros(sim.num_nodes + 2, dtype=gebt.NODE_DTYPE)
        assert sim.read_node_states(out=big) is big
        np.testing.assert_array_equal(big[: sim.num_nodes], out)
        # Too small -> GebtSizeError.
        small = np.empty(sim.num_nodes - 1, dtype=gebt.NODE_DTYPE)
        with pytest.raises(gebt.GebtSizeError) as info:
            sim.read_node_states(out=small)
        assert isinstance(info.value, RuntimeError)
        # Wrong dtype / wrong shape / non-contiguous -> ValueError.
        with pytest.raises(ValueError):
            sim.read_node_states(out=np.empty(sim.num_nodes, dtype=np.float64))
        with pytest.raises(ValueError):
            sim.read_node_states(out=np.empty((sim.num_nodes, 1), dtype=gebt.NODE_DTYPE))
        with pytest.raises(TypeError):
            sim.read_node_states(out=[0.0] * sim.num_nodes)


def test_restore_before_save_raises_state_error(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        with pytest.raises(RuntimeError) as info:
            sim.restore()
        assert isinstance(info.value, gebt.GebtStateError)
        assert str(info.value).strip()


def test_non_convergence_is_reported_not_raised(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model(max_iter=0))
        model.finalize()
        sim = stack.enter_context(model.system())
        sim.set_tip_load([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        result = sim.step()
        assert result.converged is False
        assert result.iterations == 0
        assert result.solve_attempts == 1
        assert result.load_factor == 1.0
        assert result.linear_solve_failed is False
        assert result.errors is None
        with pytest.raises(gebt.NotConverged) as info:
            sim.step(strict=True)
        assert isinstance(info.value.result, gebt.StepResult)
        assert info.value.result.converged is False


def test_step_capture_errors(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        sim.set_tip_load([0.0, 0.0, 150.0, 0.0, 0.0, 0.0])
        result = sim.step(capture_errors=True)
        assert result.converged is True
        assert isinstance(result.errors, np.ndarray)
        assert result.errors.dtype == np.float64
        assert result.errors.size >= 1
        assert np.isfinite(result.errors).all()
        assert (result.errors >= 0.0).all()
        assert sim.step().errors is None


def test_load_helpers(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        count = sim.num_nodes

        sim.set_tip_load([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        states = sim.node_states()
        assert states[-1]["loads"].tolist() == [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
        for node in range(count - 1):
            assert not states[node]["loads"].any()

        sim.add_node_load(count - 1, [10.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        assert sim.node_states()[-1]["loads"][0] == 11.0

        loads = np.zeros((count, 6), dtype=np.float64)
        loads[:, 0] = np.arange(count)
        sim.set_node_loads(loads)
        np.testing.assert_array_equal(sim.node_states()["loads"][:, 0], np.arange(count))

        sim.add_node_loads(np.ones((count, 6)))
        np.testing.assert_array_equal(sim.node_states()["loads"], loads + 1.0)

        sim.clear_loads()
        assert not sim.node_states()["loads"].any()

        with pytest.raises(ValueError):
            sim.set_node_loads(np.zeros((count, 5)))


def test_two_systems_from_one_model_are_independent(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        first = stack.enter_context(model.system())
        second = stack.enter_context(model.system())

        first.set_node_load(4, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        second.set_node_load(4, [0.0, 0.0, 2.0, 0.0, 0.0, 0.0])
        for _ in range(3):
            assert first.step().converged
        first_after_three = first.node_states().tobytes()

        for _ in range(3):
            assert second.step().converged
        assert first.node_states().tobytes() == first_after_three  # untouched
        assert second.node_states().tobytes() != first_after_three  # different load

        # A third system with the same loads reproduces the first one bit for bit.
        third = stack.enter_context(model.system())
        third.set_node_load(4, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        for _ in range(3):
            assert third.step().converged
        assert third.node_states().tobytes() == first_after_three

        assert first.time_step_index == second.time_step_index == 3
        assert first.time == pytest.approx(3 * 0.005, abs=1e-12)


def test_save_restore_round_trip(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        sim.set_tip_load([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        for _ in range(3):
            assert sim.step().converged
        sim.save()
        saved = sim.node_states()
        saved_time = sim.time
        saved_index = sim.time_step_index
        assert saved_index == 3

        # Mutate: another load and two more steps.
        sim.set_tip_load([0.0, 0.0, 50.0, 0.0, 0.0, 0.0])
        for _ in range(2):
            assert sim.step().converged
        assert sim.time_step_index == 5
        assert sim.node_states().tobytes() != saved.tobytes()

        sim.restore()
        restored = sim.node_states()
        assert restored.tobytes() == saved.tobytes()  # motion bit for bit
        assert sim.time_step_index == saved_index
        assert sim.time == saved_time
        # Loads and multipliers are part of the saved state too.
        np.testing.assert_array_equal(restored[-1]["loads"], saved[-1]["loads"])
        assert restored[-1]["loads"][2] == 1.0


def test_constraint_loads(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        assert sim.num_constraint_rows == 6
        sim.set_tip_load([0.0, 0.0, 150.0, 0.0, 0.0, 0.0])
        assert sim.step().converged
        loads = sim.constraint_loads()
        assert loads.shape == (6,)
        assert loads.dtype == np.float64
        assert np.isfinite(loads).all()
        assert loads.any()  # the clamped root carries load


def test_four_constraint_kinds(make_model, add_standard_beam):
    """All four descriptors through the Python API; 23 constraint rows and a converged step.

    Node numbering in add order: beam0 0..4, beam1 5..9, beam2 10..13, beam3 14..17.  Beam 0
    uses a free root plus an explicit ``Fixed(0)`` constraint, so all four kinds appear.
    """
    with ExitStack() as stack:
        model = stack.enter_context(make_model())
        assert add_standard_beam(model, length=10.0, element_order=4, root="free") == 0
        assert (
            add_standard_beam(
                model, length=8.0, element_order=4, root="free", root_position=[0, 2, 0, 1, 0, 0, 0]
            )
            == 1
        )
        assert (
            add_standard_beam(
                model, length=5.0, element_order=3, root="free", root_position=[10, 0, 0, 1, 0, 0, 0]
            )
            == 2
        )
        assert (
            add_standard_beam(
                model, length=4.0, element_order=3, root="free", root_position=[8, 2, 0, 1, 0, 0, 0]
            )
            == 3
        )
        assert model.add_constraint(gebt.Fixed(0)) == 0
        assert model.add_constraint(gebt.Prescribed(5)) == 1
        assert model.add_constraint(gebt.RevoluteJoint(4, 10, axis=(0.0, 0.0, 1.0))) == 2
        assert model.add_constraint(gebt.RigidJoint(9, 14)) == 3
        model.finalize()
        assert model.num_nodes == 18
        sim = stack.enter_context(model.system())
        assert sim.num_nodes == 18
        assert sim.num_constraint_rows == 23

        sim.set_node_load(4, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        sim.set_node_load(13, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        for _ in range(3):
            assert sim.step().converged
        loads = sim.constraint_loads()
        assert loads.shape == (23,)
        assert loads.any()


def test_model_clone(beam_model):
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        clone = stack.enter_context(model.clone())
        assert clone.finalized
        assert clone.num_nodes == model.num_nodes == 5
        sim = stack.enter_context(clone.system())
        assert sim.num_nodes == 5
        assert sim.step().converged


def test_close_is_idempotent_and_context_managers_work(make_model, add_standard_beam):
    with gebt.Model(dt=0.005) as model:
        add_standard_beam(model)
        model.finalize()
        with model.system() as sim:
            assert sim.num_nodes == 5
            assert sim.step().converged
        sim.close()  # double close must be safe
        with pytest.raises(RuntimeError):
            sim.step()
        with pytest.raises(RuntimeError):
            _ = sim.num_nodes
        # The model is still open and can create another system.
        with model.system() as second:
            assert second.num_nodes == 5
    model.close()  # double close must be safe
    with pytest.raises(RuntimeError):
        _ = model.num_nodes


def test_simulation_context_manager(make_model, add_standard_beam):
    model = make_model()
    try:
        add_standard_beam(model)
        with gebt.Simulation(model) as sim:
            assert model.finalized  # auto-finalized by Simulation
            assert sim.model is model
            assert sim.num_nodes == 5
            sim.set_tip_load([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
            assert sim.step().converged
            assert sim.time_step_index == 1
        with pytest.raises(RuntimeError):
            sim.step()
        # Simulation.close() destroys only its own system: the model stays usable.
        with model.system() as other:
            assert other.num_nodes == 5
    finally:
        model.close()


def test_system_survives_model_close(beam_model):
    """A system is a deep snapshot: closing the model must not invalidate it."""
    model = beam_model()
    try:
        model.finalize()
        sim = model.system()
        try:
            model.close()
            sim.set_tip_load([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
            assert sim.step().converged
            assert sim.node_states().shape == (5,)
        finally:
            sim.close()
    finally:
        model.close()


def test_system_does_not_hold_the_model_alive(beam_model):
    """System keeps no Python reference to Model; the C system outlives the C model."""
    import gc
    import weakref

    model = beam_model()
    model.finalize()
    sim = model.system()
    try:
        reference = weakref.ref(model)
        del model
        gc.collect()
        assert reference() is None  # collected, and its C handle destroyed by __del__
        sim.set_tip_load([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        assert sim.step().converged
        assert sim.num_nodes == 5
    finally:
        sim.close()


def test_system_requires_a_finalized_model(make_model, add_standard_beam):
    model = make_model()
    try:
        add_standard_beam(model)
        with pytest.raises(gebt.GebtStateError) as info:
            model.system()
        assert "finalized" in str(info.value).lower()
    finally:
        model.close()


def test_prescribed_root_and_optional_root_fields(make_model, add_standard_beam):
    """root=("prescribed", u7) with explicit root_position/velocity/acceleration."""
    with ExitStack() as stack:
        model = stack.enter_context(make_model())
        add_standard_beam(
            model,
            root=("prescribed", (0.01, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)),
            root_position=[0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
            root_velocity=np.zeros(6),
            root_acceleration=np.zeros(6),
        )
        model.finalize()
        sim = stack.enter_context(model.system())
        assert sim.num_constraint_rows == 6
        sim.set_tip_load([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        assert sim.step().converged
        root = sim.node_states()[0]
        np.testing.assert_allclose(root["displacement"][:3], [0.01, 0.0, 0.0], atol=1e-12)


# ---------------------------------------------------------------------------------------------
# ABI v1.1: standalone nodes, mass/spring elements, RotationControl, initial-condition flag
# ---------------------------------------------------------------------------------------------
def _rotation_about_z(state: np.void) -> float:
    """Relative rotation angle about +z from a node record's displacement quaternion."""
    return 2.0 * float(np.arctan2(state["displacement"][6], state["displacement"][3]))


def test_add_node_numbering_precedes_beam_nodes(make_model, add_standard_beam):
    """Standalone nodes are numbered 0..n-1 first; beam nodes follow, so the beam root is id 2."""
    with ExitStack() as stack:
        model = stack.enter_context(make_model())
        assert model.add_node() == 0
        assert model.add_node(x0=(1.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0)) == 1
        assert model.num_standalone_nodes == 2
        assert model.standalone_nodes == [0, 1]

        body = add_standard_beam(model, element_order=4)
        assert body == 0
        assert model.body_node_range(body) == (2, 7)  # 2 standalone + 5 beam nodes
        assert model.root_node(body) == 2
        assert model.tip_node(body) == 6
        assert model.body_nodes(body) == [2, 3, 4, 5, 6]
        assert model.num_bodies == 1

        model.finalize()
        assert model.num_nodes == 7
        sim = stack.enter_context(model.system())
        states = sim.node_states()
        assert states["id"].tolist() == list(range(7))
        # A standalone node stores x0/u0 verbatim (no rigid-body decomposition).
        np.testing.assert_allclose(states[1]["position"][:3], [1.0, 0.0, -1.0], atol=0.0)
        np.testing.assert_allclose(
            states[1]["displacement"], [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], atol=0.0
        )

        # The clone keeps the standalone-node accounting.
        clone = stack.enter_context(model.clone())
        assert clone.num_standalone_nodes == 2
        assert clone.body_node_range(0) == (2, 7)
        assert stack.enter_context(clone.system()).num_nodes == 7

        # A standalone node added AFTER a beam still gets id 0 (standalone nodes come first).
        other = stack.enter_context(make_model())
        add_standard_beam(other)
        assert other.add_node() == 0
        assert other.body_node_range(0) == (1, 6)
        other.finalize()
        assert other.num_nodes == 6


def test_mass_element_and_spring_element(make_model):
    """Standalone mass + axial spring: build, trajectory, and finalize-time validation."""
    with ExitStack() as stack:
        model = stack.enter_context(
            make_model(
                dynamic=True,
                dt=1e-3,
                rho_inf=0.5,
                max_iter=15,
                atol=1e-10,
                rtol=1e-8,
                static_load_retries=1,
                gravity=(0.0, 0.0, -9.81),
            )
        )
        support = model.add_node()
        mass_node = model.add_node(x0=(0.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0))
        mass = np.zeros((6, 6))
        np.fill_diagonal(mass, [2.0, 2.0, 2.0, 0.5, 0.5, 0.5])
        assert model.add_mass_element(mass_node, mass) is model  # chainable
        assert model.add_spring_element(support, mass_node, 50.0, 1.0) is model
        assert model.add_constraint(gebt.Fixed(support)) == 0
        model.finalize()
        assert model.num_nodes == 2

        sim = stack.enter_context(model.system())
        assert sim.num_nodes == 2
        # A standalone node stores vd0 verbatim: gravity is applied by the solver, not the state.
        np.testing.assert_allclose(sim.node_states()[1]["acceleration"], np.zeros(6), atol=0.0)
        for _ in range(20):
            assert sim.step().converged
        moved = sim.node_states()[1]["displacement"][:3]
        assert np.isfinite(moved).all()
        assert np.linalg.norm(moved) > 1e-3  # the mass actually falls under gravity
        # The support is clamped by the Fixed constraint.
        np.testing.assert_allclose(sim.node_states()[0]["displacement"][:3], np.zeros(3), atol=1e-12)

        # A mass naming a node that does not exist -> finalize reports -2 (out of range).
        bad = stack.enter_context(make_model())
        bad.add_node()
        bad.add_node()
        bad.add_mass_element(5, [float(index) for index in range(36)])  # flat 36 row-major
        with pytest.raises(gebt.GebtRangeError) as info:
            bad.finalize()
        assert isinstance(info.value, IndexError)
        assert "mass element" in str(info.value).lower()
        assert bad.finalized is False  # a failed finalize does not freeze the model

        # A spring from a node to itself -> finalize reports -1 (invalid argument).
        bad = stack.enter_context(make_model())
        bad.add_node()
        bad.add_node()
        bad.add_spring_element(1, 1, 1.0, 1.0)
        with pytest.raises(gebt.GebtInvalidArgumentError) as info:
            bad.finalize()
        assert isinstance(info.value, ValueError)
        assert "spring" in str(info.value).lower()

        # Wrong matrix sizes are rejected before the C call.
        with pytest.raises(ValueError):
            bad.add_mass_element(0, np.eye(3))
        with pytest.raises(ValueError):
            bad.add_mass_element(0, np.zeros(35))
        with pytest.raises(gebt.GebtRangeError):
            bad.add_mass_element(-1, np.eye(6))
        with pytest.raises(gebt.GebtRangeError):
            bad.add_spring_element(-1, 0, 1.0, 1.0)

        # After finalize the new add_* entry points are frozen (-8).
        frozen = stack.enter_context(make_model())
        frozen.add_node()
        frozen.finalize()
        with pytest.raises(gebt.GebtModelFrozenError):
            frozen.add_node()
        with pytest.raises(gebt.GebtModelFrozenError):
            frozen.add_mass_element(0, np.eye(6))
        with pytest.raises(gebt.GebtModelFrozenError):
            frozen.add_spring_element(0, 0, 1.0, 1.0)


def test_rotation_control_and_set_constraint_control(make_model, add_standard_beam):
    """kind 4: the descriptor's control field and the run-time setter drive the relative angle."""
    with ExitStack() as stack:
        model = stack.enter_context(
            make_model(
                dt=1e-2, rho_inf=0.9, max_iter=15, atol=1e-10, rtol=1e-8, static_load_retries=1
            )
        )
        base = model.add_node()
        body = add_standard_beam(
            model,
            element_order=1,
            quadrature="gauss-lobatto",
            style="segmented",
            section_refinement=0,
            root="free",
        )
        root = model.root_node(body)
        tip = model.tip_node(body)
        assert (base, root, tip) == (0, 1, 2)

        # The descriptor conversion sets kind 4, the axis and the control field.
        descriptor = gebt.RotationControl(base, root, axis=(0.0, 0.0, 1.0), control=0.3).to_c()
        assert descriptor.kind == gebt.CONSTRAINT_KINDS["rotation_control"] == 4
        assert descriptor.node_a == base and descriptor.node_b == root
        assert descriptor.control == 0.3
        assert descriptor.derive_offset == 1
        assert [descriptor.axis.v[i] for i in range(3)] == [0.0, 0.0, 1.0]

        assert model.add_constraint(gebt.Fixed(base)) == 0
        control = model.add_constraint(
            gebt.RotationControl(base, root, axis=(0.0, 0.0, 1.0), control=0.0)
        )
        assert control == 1
        model.finalize()
        assert model.num_nodes == 3

        sim = stack.enter_context(model.system())
        assert sim.num_constraint_rows == 12  # Fixed (6) + RotationControl (6)
        for step in range(1, 6):
            target = 0.1 * step
            sim.set_constraint_control(control, target)
            assert sim.step().converged
            states = sim.node_states()
            assert _rotation_about_z(states[root]) == pytest.approx(target, abs=1e-12)
            assert abs(states[root]["displacement"][4]) <= 1e-12  # qx
            assert abs(states[root]["displacement"][5]) <= 1e-12  # qy
        # The beam responds: the tip swings, it does not just sit at the commanded root angle.
        assert np.linalg.norm(sim.node_states()[tip]["displacement"][:3]) > 1e-4

        # Error contract: unknown id, another kind and a negative id are all range errors.
        with pytest.raises(gebt.GebtRangeError):
            sim.set_constraint_control(99, 0.1)
        with pytest.raises(gebt.GebtRangeError) as info:
            sim.set_constraint_control(0, 0.1)  # a Fixed constraint
        assert isinstance(info.value, IndexError)
        with pytest.raises(gebt.GebtRangeError):
            sim.set_constraint_control(-1, 0.1)

        # Simulation forwards the setter to its system.
        sim.close()
        simulation = stack.enter_context(gebt.Simulation(model))
        simulation.set_constraint_control(control, 0.25)
        assert simulation.step().converged
        np.testing.assert_allclose(
            _rotation_about_z(simulation.node_states()[root]), 0.25, atol=1e-12
        )


def test_rotation_control_initial_value_from_descriptor(make_model, add_standard_beam):
    """Without any setter call, the descriptor's control field drives the first step."""
    with ExitStack() as stack:
        model = stack.enter_context(
            make_model(
                dt=1e-2, rho_inf=0.9, max_iter=15, atol=1e-10, rtol=1e-8, static_load_retries=1
            )
        )
        base = model.add_node()
        body = add_standard_beam(
            model,
            element_order=1,
            quadrature="gauss-lobatto",
            style="segmented",
            section_refinement=0,
            root="free",
        )
        root = model.root_node(body)
        model.add_constraint(gebt.Fixed(base))
        model.add_constraint(gebt.RotationControl(base, root, axis=(0.0, 0.0, 1.0), control=0.3))
        model.finalize()
        sim = stack.enter_context(model.system())
        assert sim.step().converged
        np.testing.assert_allclose(_rotation_about_z(sim.node_states()[root]), 0.3, atol=1e-12)


def test_root_velocity_sets_acceleration_flag(make_model, add_standard_beam):
    """v1.1 initial-condition decomposition: flag=False omits the centripetal acceleration."""
    omega = 2.0
    length = 10.0

    def build(flag):
        model = make_model(dt=1e-3)
        kwargs = {} if flag is None else {"root_velocity_sets_acceleration": flag}
        add_standard_beam(
            model,
            length=length,
            element_order=4,
            root="free",
            root_velocity=[0.0, 0.0, 0.0, 0.0, 0.0, omega],
            **kwargs,
        )
        model.finalize()
        sim = model.system()
        try:
            return sim.node_states()
        finally:
            sim.close()
            model.close()

    centripetal = build(True)
    velocity_only = build(False)
    default = build(None)  # omitted: must keep the old (v1.0) rigid-body field
    assert len(centripetal) == 5

    for node in range(len(centripetal)):
        x = centripetal[node]["position"][0]
        y = centripetal[node]["position"][1]
        expected_velocity = np.array([-omega * y, omega * x, 0.0, 0.0, 0.0, omega])
        expected_acceleration = np.array([-omega * omega * x, -omega * omega * y, 0.0, 0.0, 0.0, 0.0])
        # The velocity field is the same in both modes (omega x r, plus the root angular rate).
        np.testing.assert_allclose(centripetal[node]["velocity"], expected_velocity, atol=1e-14)
        np.testing.assert_allclose(velocity_only[node]["velocity"], expected_velocity, atol=1e-14)
        np.testing.assert_allclose(default[node]["velocity"], expected_velocity, atol=1e-14)
        # flag != 0 (and the default): full rigid-body field, centripetal term included.
        np.testing.assert_allclose(
            centripetal[node]["acceleration"], expected_acceleration, atol=1e-14
        )
        np.testing.assert_allclose(default[node]["acceleration"], expected_acceleration, atol=1e-14)
        # flag == 0: velocity-only, so a zero root acceleration means zero nodal acceleration.
        np.testing.assert_allclose(velocity_only[node]["acceleration"], np.zeros(6), atol=1e-14)

    # The two modes must actually differ at the tip: |w x (w x r)| = omega^2 * length.
    tip_difference = centripetal[-1]["acceleration"][0] - velocity_only[-1]["acceleration"][0]
    np.testing.assert_allclose(tip_difference, -omega * omega * length, atol=1e-12)


# ---------------------------------------------------------------------------------------------
# ABI v1.2: reference twist, spherical joint, revolute torque, structural matrices, node initial
# velocity/acceleration
# ---------------------------------------------------------------------------------------------
def _static_tip_displacement(make_model, add_standard_beam, twist):
    """Static tip displacement of the standard beam under ``Fy = 20`` for one twist distribution."""
    model = make_model(dynamic=False, static_load_retries=20)
    try:
        add_standard_beam(model, length=10.0, element_order=5, twist=twist)
        model.finalize()
        simulation = model.system()
        try:
            simulation.set_node_load(model.tip_node(0), [0.0, 20.0, 0.0, 0.0, 0.0, 0.0])
            for _ in range(3):
                assert simulation.step().converged
            return simulation.node_states()[-1]["displacement"].copy()
        finally:
            simulation.close()
    finally:
        model.close()


def test_reference_twist_changes_the_response(make_model, add_standard_beam):
    """v1.2 reference twist: 90 deg rotates the SECTION matrices, changing the bending response."""
    quarter_turn = 0.5 * np.pi
    twisted = _static_tip_displacement(
        make_model, add_standard_beam, [(0.0, quarter_turn), (1.0, quarter_turn)]
    )
    plain = _static_tip_displacement(make_model, add_standard_beam, None)
    assert np.isfinite(twisted).all() and np.isfinite(plain).all()
    # A quarter turn swaps the two bending stiffnesses: the loaded tip deflection differs a lot
    # (the C++ capi_v12 acceptance bound is 1e-3; measured ~0.12 here).
    assert abs(twisted[1] - plain[1]) > 1e-3

    # A zero-angle distribution and an empty one are no-ops (bit for bit, as in C).
    zero_angle = _static_tip_displacement(
        make_model, add_standard_beam, [(0.0, 0.0), (1.0, 0.0)]
    )
    empty = _static_tip_displacement(make_model, add_standard_beam, [])
    np.testing.assert_array_equal(zero_angle, plain)
    np.testing.assert_array_equal(empty, plain)


def test_invalid_twist_stations_raise_at_finalize(make_model, add_standard_beam):
    """Twist station values are the facade's job, so bad stations surface at finalize as -1."""
    invalid = (
        [(0.0, 0.0), (1.5, 0.0)],     # outside [0, 1]
        [(-0.1, 0.0), (1.0, 0.0)],    # outside [0, 1]
        [(0.5, 0.1), (0.5, 0.2)],     # not strictly ascending
    )
    for twist in invalid:
        model = make_model()
        try:
            add_standard_beam(model, twist=twist)
            with pytest.raises(gebt.GebtInvalidArgumentError) as info:
                model.finalize()
            assert isinstance(info.value, ValueError)
            assert "twist" in str(info.value).lower()
            assert model.finalized is False  # a failed finalize does not freeze the model
        finally:
            model.close()

    # A malformed (s, angle) item is rejected by the Python wrapper before the C call.
    model = make_model()
    try:
        with pytest.raises(ValueError):
            add_standard_beam(model, twist=[(0.0,)])
    finally:
        model.close()


def _joint_model(make_model, add_standard_beam):
    """Standalone base node (id 0) + free-root two-node beam (ids 1, 2).

    The same construction the C++ ``capi_v12``/``api_v12`` acceptance tests use.
    """
    model = make_model(
        dt=1e-2, rho_inf=0.9, max_iter=15, atol=1e-10, rtol=1e-8, static_load_retries=1
    )
    base = model.add_node()
    body = add_standard_beam(
        model,
        element_order=1,
        quadrature="gauss-lobatto",
        style="segmented",
        section_refinement=0,
        root="free",
    )
    return model, base, model.root_node(body), model.tip_node(body)


def test_spherical_joint(make_model, add_standard_beam):
    """kind 5: 3 position rows, all rotations free; the beam swings about the ball joint."""
    model, base, root, tip = _joint_model(make_model, add_standard_beam)
    try:
        assert (base, root, tip) == (0, 1, 2)
        descriptor = gebt.SphericalJoint(base, root).to_c()
        assert descriptor.kind == gebt.CONSTRAINT_KINDS["spherical_joint"] == 5
        assert (descriptor.node_a, descriptor.node_b) == (base, root)
        # Kind 5 ignores axis/offset/prescribed_*/derive_offset: the wrapper leaves them zero.
        assert descriptor.derive_offset == 0
        assert not any(descriptor.offset.v)
        assert not any(descriptor.axis.v)
        assert not any(descriptor.prescribed_u.v)
        assert not any(descriptor.prescribed_q)
        assert descriptor.control == 0.0

        model.add_constraint(gebt.Fixed(base))
        assert model.add_constraint(gebt.SphericalJoint(base, root)) == 1
        model.finalize()
        with model.system() as sim:
            assert sim.num_nodes == 3
            assert sim.num_constraint_rows == 9  # Fixed (6 rows) + SphericalJoint (3 rows)
            sim.set_node_load(tip, [0.0, 0.0, 25.0, 0.0, 0.0, 0.0])
            for _ in range(5):
                assert sim.step().converged
            assert np.linalg.norm(sim.node_states()[tip]["displacement"][:3]) > 1e-6
    finally:
        model.close()

    # The same model WITHOUT the joint has exactly 3 constraint rows fewer.
    model, base, _root, _tip = _joint_model(make_model, add_standard_beam)
    try:
        model.add_constraint(gebt.Fixed(base))
        model.finalize()
        with model.system() as sim:
            assert sim.num_constraint_rows == 6
    finally:
        model.close()


def _torque_model(make_model, add_standard_beam, initial_torque=0.0):
    """Base node + free-root beam, clamped base and a kind-6 hinge about +z, tip load Fy = 5."""
    model, base, root, tip = _joint_model(make_model, add_standard_beam)
    model.add_constraint(gebt.Fixed(base))
    joint = model.add_constraint(
        gebt.RevoluteJointTorque(base, root, axis=(0.0, 0.0, 1.0), torque=initial_torque)
    )
    model.finalize()
    simulation = model.system()
    simulation.set_node_load(tip, [0.0, 5.0, 0.0, 0.0, 0.0, 0.0])
    return model, simulation, joint, root, tip


def test_revolute_joint_torque(make_model, add_standard_beam):
    """kind 6: 5 hinge rows + a torque read from ``control``; the setter drives the hinge."""
    model, sim, joint, root, _tip = _torque_model(make_model, add_standard_beam)
    try:
        descriptor = gebt.RevoluteJointTorque(0, 1, axis=(1.0, 0.0, 0.0), torque=2.5).to_c()
        assert descriptor.kind == gebt.CONSTRAINT_KINDS["revolute_joint_torque"] == 6
        assert (descriptor.node_a, descriptor.node_b) == (0, 1)
        assert [descriptor.axis.v[i] for i in range(3)] == [1.0, 0.0, 0.0]
        assert descriptor.control == 2.5  # the initial torque lives in the control slot
        assert sim.num_constraint_rows == 11  # Fixed (6) + RevoluteJointTorque (5)
        for step in range(1, 6):
            sim.set_constraint_control(joint, 40.0 * step)
            assert sim.step().converged
        hinge = sim.node_states()[root]["displacement"]
        assert abs(hinge[4]) < 1e-8  # qx is locked by the z-axis hinge
        assert abs(hinge[5]) < 1e-8  # qy is locked
        assert abs(hinge[6]) > 1e-6  # qz is driven by the torque
    finally:
        sim.close()
        model.close()

    # The run-time setter changes the state: the same model at two torques diverges after one step.
    qz = {}
    for torque in (0.0, 200.0):
        model, sim, joint, root, _tip = _torque_model(make_model, add_standard_beam)
        try:
            sim.set_constraint_control(joint, torque)
            assert sim.step().converged
            qz[torque] = float(sim.node_states()[root]["displacement"][6])
        finally:
            sim.close()
            model.close()
    assert abs(qz[0.0] - qz[200.0]) > 1e-6

    # The descriptor's initial torque is honoured without any setter call.
    initial = {}
    for torque in (0.0, 25.0):
        model, sim, _joint, root, _tip = _torque_model(
            make_model, add_standard_beam, initial_torque=torque
        )
        try:
            assert sim.step().converged
            initial[torque] = float(sim.node_states()[root]["displacement"][6])
        finally:
            sim.close()
            model.close()
    assert abs(initial[0.0] - initial[25.0]) > 1e-6

    # A plain RevoluteJoint (kind 3) has no control slot: the C layer reports -2, which maps to
    # GebtRangeError (an IndexError).
    model, base, root, _tip = _joint_model(make_model, add_standard_beam)
    try:
        model.add_constraint(gebt.Fixed(base))
        plain = model.add_constraint(gebt.RevoluteJoint(base, root, axis=(0.0, 0.0, 1.0)))
        model.finalize()
        with model.system() as sim:
            with pytest.raises(gebt.GebtRangeError) as info:
                sim.set_constraint_control(plain, 1.0)
            assert isinstance(info.value, IndexError)
            with pytest.raises(gebt.GebtRangeError):
                sim.set_constraint_control(99, 1.0)
            with pytest.raises(gebt.GebtRangeError):
                sim.set_constraint_control(-1, 1.0)
    finally:
        model.close()


def test_structural_matrices(beam_model):
    """v1.2 export: dense ``n x n`` (M, K, C), ``n = num_system_dofs = 6 * num_nodes``."""
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        dimension = sim.num_system_dofs
        assert dimension == 6 * sim.num_nodes == 30
        assert sim.num_constraint_rows == 6  # the constraint block is NOT part of the export

        mass, stiffness, damping = sim.structural_matrices()
        for matrix in (mass, stiffness, damping):
            assert isinstance(matrix, np.ndarray)
            assert matrix.shape == (dimension, dimension)
            assert matrix.dtype == np.float64
            assert matrix.flags.c_contiguous
            assert np.isfinite(matrix).all()
        # Reference-state structural properties: M is symmetric positive definite, K is symmetric
        # and C vanishes because the standard beam has mu == 0.
        np.testing.assert_allclose(mass, mass.T, rtol=1e-12, atol=1e-14)
        assert np.linalg.eigvalsh(mass).min() > 0.0
        np.testing.assert_allclose(stiffness, stiffness.T, rtol=1e-9, atol=1e-6)
        assert not damping.any()
        # Deterministic: a second call returns the same values.
        again = sim.structural_matrices()
        for first, second in zip((mass, stiffness, damping), again):
            assert first.tobytes() == second.tobytes()

        # The C ABI's two-stage capacity rule, as the Python wrapper relies on it.
        handle = sim._h
        needed = ctypes.c_size_t(0)
        status = _capi._lib().gebt_system_copy_structural_matrices(
            handle, None, None, None, 0, ctypes.byref(needed)
        )
        assert status == _capi.GEBT_OK
        assert needed.value == dimension
        double_p = ctypes.POINTER(ctypes.c_double)
        short = np.full(dimension * dimension - 1, -12345.0, dtype=np.float64)
        status = _capi._lib().gebt_system_copy_structural_matrices(
            handle,
            short.ctypes.data_as(double_p),
            short.ctypes.data_as(double_p),
            short.ctypes.data_as(double_p),
            short.size,
            ctypes.byref(needed),
        )
        assert status == _capi.GEBT_SIZE_MISMATCH
        assert needed.value == dimension  # *n holds the dimension, so each buffer needs n*n
        assert (short == -12345.0).all()  # nothing is written on the short-buffer path
        status = _capi._lib().gebt_system_copy_structural_matrices(
            handle,
            short.ctypes.data_as(double_p),
            None,
            None,
            dimension * dimension,
            ctypes.byref(needed),
        )
        assert status == _capi.GEBT_INVALID_ARGUMENT  # all three buffers or none

        # K is the tangent at the CURRENT state, so it changes after stepping under a load.
        sim.set_tip_load([0.0, 0.0, 10.0, 0.0, 0.0, 0.0])
        for _ in range(3):
            assert sim.step().converged
        _, stiffness_after, _ = sim.structural_matrices()
        assert stiffness_after.shape == (dimension, dimension)
        assert not np.array_equal(stiffness, stiffness_after)

        # Simulation forwards both the dimension and the export; a fresh system has the reference
        # state, so its matrices are the pre-step ones bit for bit.
        simulation = stack.enter_context(gebt.Simulation(model))
        assert simulation.num_system_dofs == dimension
        forwarded = simulation.structural_matrices()
        for first, second in zip((mass, stiffness, damping), forwarded):
            assert first.tobytes() == second.tobytes()


def test_node_initial_velocity_and_acceleration(beam_model):
    """v1.2 per-node initial conditions write the STATE; read back exactly and save/restore."""
    with ExitStack() as stack:
        model = stack.enter_context(beam_model())
        model.finalize()
        sim = stack.enter_context(model.system())
        count = sim.num_nodes
        velocity = [0.1, -0.2, 0.3, 0.01, 0.02, 0.03]
        acceleration = [-0.4, 0.5, -0.6, -0.01, -0.02, -0.03]
        sim.set_node_velocity(2, velocity)
        sim.set_node_acceleration(2, acceleration)
        states = sim.node_states()
        np.testing.assert_array_equal(states[2]["velocity"], velocity)
        np.testing.assert_array_equal(states[2]["acceleration"], acceleration)
        assert not states[0]["velocity"].any()  # the other nodes are untouched

        # Index contract: out-of-range node -> -2 (GebtRangeError / IndexError).
        with pytest.raises(gebt.GebtRangeError) as info:
            sim.set_node_velocity(count, np.zeros(6))
        assert isinstance(info.value, IndexError)
        with pytest.raises(IndexError):
            sim.set_node_acceleration(count, np.zeros(6))
        with pytest.raises(IndexError):
            sim.set_node_velocity(-1, np.zeros(6))
        with pytest.raises(ValueError):
            sim.set_node_velocity(0, np.zeros(5))
        with pytest.raises(ValueError):
            sim.set_node_acceleration(0, np.zeros(7))

        # The values live in the state: save/restore covers them.
        sim.save()
        sim.set_node_velocity(2, np.zeros(6))
        sim.set_node_acceleration(2, np.zeros(6))
        sim.restore()
        states = sim.node_states()
        np.testing.assert_array_equal(states[2]["velocity"], velocity)
        np.testing.assert_array_equal(states[2]["acceleration"], acceleration)

        # A custom initial condition still yields a converging step.
        sim.set_tip_load([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        assert sim.step().converged

        # Simulation forwards both setters.
        simulation = stack.enter_context(gebt.Simulation(model))
        simulation.set_node_velocity(1, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        simulation.set_node_acceleration(1, [6.0, 5.0, 4.0, 3.0, 2.0, 1.0])
        forwarded = simulation.node_states()
        np.testing.assert_array_equal(forwarded[1]["velocity"], [1, 2, 3, 4, 5, 6])
        np.testing.assert_array_equal(forwarded[1]["acceleration"], [6, 5, 4, 3, 2, 1])


# ---------------------------------------------------------------------------------------------
# ABI v1.3: explicit geometry -- caller-supplied nodes + quadrature, used verbatim
# ---------------------------------------------------------------------------------------------
#: 5-point Gauss-Lobatto nodes of the degree-4 spectral element, as xi in [-1, 1]
#: (``gebt::math::GetGllLocations(4)``; the fitted path derives the same element).
_GLL_XI = (-1.0, -np.sqrt(3.0 / 7.0), 0.0, np.sqrt(3.0 / 7.0), 1.0)
#: 5-point Gauss-Legendre rule (``gebt::math::GetGlLocations(5)`` / ``GetGlWeights(5)``), which is
#: exactly what the fitted path generates for two user sections with ``section_refinement = 4``.
_GL_QUADRATURE = (
    (-0.90617984593866396, 0.23692688505618908),
    (-0.53846931010568311, 0.47862867049936647),
    (0.0, 0.56888888888888889),
    (0.53846931010568311, 0.47862867049936647),
    (0.90617984593866396, 0.23692688505618908),
)


def _straight_axis_nodes(length=10.0):
    """Explicit nodes for a straight beam along +x: GLL positions, identity q0, s = (xi + 1)/2."""
    return [
        (
            0.5 * (xi + 1.0),
            (length * 0.5 * (xi + 1.0), 0.0, 0.0, 1.0, 0.0, 0.0, 0.0),
        )
        for xi in _GLL_XI
    ]


def _static_tip(make_model, add_standard_beam, explicit):
    """Tip displacement of the same straight beam under Fz = 100 through one geometry path.

    ``explicit`` selects ``add_beam(nodes=..., quadrature=...)`` (the v1.3 path) instead of
    ``add_beam(element_order=..., ref_axis=..., ...)`` (the fitted v1.0 path).  Both describe the
    SAME discretisation: the GLL nodes, the two user sections and the 5-point Gauss-Legendre rule.
    """
    mass, stiffness = _beam_sections()
    model = make_model(dynamic=False, static_load_retries=20, atol=1e-11, rtol=1e-9, max_iter=20)
    try:
        if explicit:
            body = model.add_beam(
                nodes=_straight_axis_nodes(),
                quadrature=_GL_QUADRATURE,
                sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
                damping=np.zeros(6),
                root="fixed",
            )
        else:
            body = add_standard_beam(model, length=10.0, element_order=4,
                                     section_refinement=4)
        assert model.body_node_range(body) == (0, 5)
        model.finalize()
        simulation = model.system()
        try:
            simulation.set_node_load(model.tip_node(body), [0.0, 0.0, 100.0, 0.0, 0.0, 0.0])
            assert simulation.step().converged
            return np.array(simulation.node_states()["displacement"])
        finally:
            simulation.close()
    finally:
        model.close()


def _beam_sections():
    """The composite section the standard beam fixture uses (material frame, [axial..torsion])."""
    mass = np.diag([8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2])
    stiffness = np.zeros((6, 6))
    stiffness[0, 0] = 1368.17e3
    stiffness[1, 1] = 88.56e3
    stiffness[2, 2] = 38.78e3
    stiffness[3, 3] = 16.9600e3
    stiffness[3, 4] = stiffness[4, 3] = 17.6100e3
    stiffness[3, 5] = stiffness[5, 3] = -0.3510e3
    stiffness[4, 4] = 59.1200e3
    stiffness[4, 5] = stiffness[5, 4] = -0.3700e3
    stiffness[5, 5] = 141.470e3
    return mass, stiffness


def test_explicit_geometry_matches_the_fitted_path(make_model, add_standard_beam):
    """v1.3: the explicit entry point with the fitted path's own discretisation is a no-op change.

    This is the Python counterpart of ``tests/capi_v13.cpp`` case 2: the same straight beam built
    from GLL nodes + the 5-point Gauss-Legendre rule must converge to the same state as the fitted
    model that generates exactly that discretisation (measured difference ~3e-16).
    """
    fitted = _static_tip(make_model, add_standard_beam, explicit=False)
    explicit = _static_tip(make_model, add_standard_beam, explicit=True)
    assert np.isfinite(fitted).all() and np.isfinite(explicit).all()
    np.testing.assert_allclose(explicit, fitted, rtol=0.0, atol=1e-12)
    assert abs(float(explicit[-1, 2])) > 0.1  # the cantilever really deflects


def test_explicit_geometry_carries_node_motion(make_model):
    """v1.3: every field of an explicit node record is used, ``s`` included."""
    mass, stiffness = _beam_sections()
    model = make_model(dynamic=True, dt=1e-3, rho_inf=0.0, max_iter=20)
    try:
        nodes = [
            (0.0, (0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)),                 # (s, x0)
            (0.5, (5.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0),
             (1e-3, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0)),                     # (s, x0, u0)
            (1.0, (10.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0),
             (0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0),
             (0.1, 0.2, 0.3, 0.4, 0.5, 0.6),                             # v0
             (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),                            # vd0
        ]
        body = model.add_beam(
            nodes=nodes,
            quadrature=((0.0, 1.0),),
            sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
            damping=np.zeros(6),
            root="free",
        )
        assert model.body_node_range(body) == (0, 3)
        model.finalize()
        simulation = model.system()
        try:
            used = getattr(simulation, "node_states")()
        finally:
            simulation.close()
        # The initial state is the given u0 / v0 verbatim (x0 is geometry, not state).
        np.testing.assert_array_equal(used[1]["displacement"],
                                      [1e-3, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
        np.testing.assert_array_equal(used[1]["velocity"], np.zeros(6))
        np.testing.assert_array_equal(used[2]["velocity"], [0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
        np.testing.assert_array_equal(used[2]["acceleration"], np.zeros(6))
    finally:
        model.close()


def test_explicit_geometry_validates_its_inputs(make_model):
    """v1.3: malformed nodes/quadrature are rejected with a clear Python-side ValueError."""
    mass, stiffness = _beam_sections()
    sections = [(0.0, mass, stiffness), (1.0, mass, stiffness)]
    good_nodes = _straight_axis_nodes()
    good_quadrature = _GL_QUADRATURE

    def attempt(**overrides):
        model = make_model()
        kwargs = dict(
            nodes=good_nodes,
            quadrature=good_quadrature,
            sections=sections,
            damping=np.zeros(6),
            root="fixed",
        )
        kwargs.update(overrides)
        try:
            model.add_beam(**kwargs)
        finally:
            model.close()

    # One node is not a beam element.
    with pytest.raises(ValueError, match="at least two nodes"):
        attempt(nodes=good_nodes[:1])
    # Node s must be non-decreasing.
    with pytest.raises(ValueError, match="non-decreasing"):
        attempt(nodes=[good_nodes[1], good_nodes[0]])
    # A node item must have 2..5 fields and a 7-value x0.
    with pytest.raises(ValueError, match="must be"):
        attempt(nodes=[(0.0,), (1.0,)])
    with pytest.raises(ValueError, match="x0"):
        attempt(nodes=[(0.0, (0.0, 0.0, 0.0)), (1.0, (1.0, 0.0, 0.0))])
    # Quadrature is required, must be a point list and stay inside [-1, 1].
    with pytest.raises(ValueError, match="quadrature"):
        attempt(quadrature=None)
    with pytest.raises(ValueError, match="quadrature"):
        attempt(quadrature="gauss-legendre")
    with pytest.raises(ValueError, match=r"outside.*\[-1, 1\]"):
        attempt(quadrature=[(1.5, 1.0)])
    with pytest.raises(ValueError, match=r"outside.*\[-1, 1\]"):
        attempt(quadrature=[(float("nan"), 1.0)])
    with pytest.raises(ValueError, match="at least one"):
        attempt(quadrature=[])

    # The fitted path now needs element_order / ref_axis explicitly.
    with pytest.raises(ValueError, match="element_order"):
        attempt(nodes=None, ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (10.0, 0.0, 0.0))],
                element_order=None)
    with pytest.raises(ValueError, match="ref_axis"):
        attempt(nodes=None, element_order=4)


def test_quadrature_without_explicit_nodes_is_rejected_by_the_library(
    make_model, add_standard_beam
):
    """v1.3: ``n_nodes == 0 && n_quadrature > 0`` is a self-inconsistent descriptor (C -1).

    The wrapper deliberately does NOT pre-judge this combination: it passes the descriptor to
    ``gebt_model_add_beam``, whose ``-1`` surfaces as :class:`gebt.GebtInvalidArgumentError` (a
    ``ValueError``).  That is what the C ABI contract promises, so it is what Python observes.
    """
    model = make_model()
    try:
        with pytest.raises(gebt.GebtInvalidArgumentError) as info:
            add_standard_beam(model, quadrature=_GL_QUADRATURE)
        assert isinstance(info.value, ValueError)
        message = str(info.value)
        assert "n_quadrature" in message and "n_nodes" in message
        assert model.num_nodes == 0  # the rejected body never entered the model
    finally:
        model.close()
