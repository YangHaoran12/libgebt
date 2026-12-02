"""Documentation drift guard: run the minimal example printed in README.md.

If the public API changes shape, the README example is updated and this test fails until it is
run again -- the snippet is intentionally kept small and duplicated verbatim.
"""

from __future__ import annotations

import numpy as np

import gebt


def test_readme_example():
    mass = np.diag([8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2])
    stiffness = np.diag([1368.17e3, 88.56e3, 38.78e3, 16.96e3, 59.12e3, 141.47e3])
    model = gebt.Model(dynamic=True, dt=0.005, atol=1e-7, rtol=1e-5, max_iter=15)
    try:
        model.add_beam(
            element_order=4,
            section_refinement=4,
            ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (10.0, 0.0, 0.0))],
            sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
            damping=np.zeros(6),
            root="fixed",
        )
        model.finalize()
        with gebt.Simulation(model) as sim:
            sim.set_tip_load([0.0, 0.0, 150.0, 0.0, 0.0, 0.0])
            for _ in range(3):
                result = sim.step()
            tip = sim.node_states()[-1]

        assert result.converged
        assert tip["displacement"].shape == (7,)
        assert 0.0 < tip["displacement"][2] < 0.2
        assert tip["position"].shape == (7,)
    finally:
        model.close()
