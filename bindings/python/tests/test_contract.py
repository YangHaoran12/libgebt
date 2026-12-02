"""Contract tests for the libgebt Python API.

Covers the C ABI contract (as far as Python can observe it): ABI version and frozen layout,
status-code -> exception mapping, model freeze, index/buffer errors, non-convergence semantics,
independent systems from one model, save/restore, handle lifetime and the four constraint kinds.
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
    "NodeData": 264,
    "NodeLoads": 48,
    "Section": 600,
    "BeamInput": 352,
    "Params": 96,
    "StepResult": 80,
    "Constraint": 152,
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
    assert gebt.abi_version() == 0x00010000


def test_frozen_layout():
    """ctypes structs and NODE_DTYPE must match the frozen ABI v1 layout in gebt_c.h."""
    for name, expected in FROZEN_SIZES.items():
        assert ctypes.sizeof(getattr(_capi, name)) == expected, name
    assert ctypes.sizeof(_capi.NodeData) == 264
    assert gebt.NODE_DTYPE.itemsize == 264 == ctypes.sizeof(_capi.NodeData)
    assert gebt.NODE_COLUMNS == 32
    assert tuple(gebt.NODE_DTYPE.names) == tuple(gebt.NODE_FIELDS)
    for field, offset in NODE_FIELD_OFFSETS.items():
        assert gebt.NODE_DTYPE.fields[field][1] == offset, field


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
