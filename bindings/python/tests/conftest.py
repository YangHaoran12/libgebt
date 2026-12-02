"""pytest configuration for the libgebt Python API tests.

* puts ``bindings/python`` on ``sys.path`` so ``import gebt`` works from a source checkout;
* points ``GEBT_LIB`` at the repository's ``build/libgebt.so`` when the variable is not already
  set and that file exists;
* provides the fixtures shared by the contract and golden tests.
"""

from __future__ import annotations

import os
import sys

import numpy as np
import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
_PYTHON_DIR = os.path.dirname(_HERE)  # <repo>/bindings/python
_REPO_ROOT = os.path.dirname(os.path.dirname(_PYTHON_DIR))  # <repo>

if _PYTHON_DIR not in sys.path:
    sys.path.insert(0, _PYTHON_DIR)

_DEFAULT_LIBRARY = os.path.join(_REPO_ROOT, "build", "libgebt.so")
if "GEBT_LIB" not in os.environ and os.path.isfile(_DEFAULT_LIBRARY):
    os.environ["GEBT_LIB"] = _DEFAULT_LIBRARY


@pytest.fixture(scope="session")
def golden_dir():
    """Directory holding the cross-validation golden files (skips if not checked out)."""
    path = os.path.join(_REPO_ROOT, "xval", "golden")
    if not os.path.isdir(path):
        pytest.skip(f"cross-validation golden directory not found: {path}")
    return path


@pytest.fixture(scope="session")
def composite_section():
    """Section matrices of the dynamic_composite case: (mass6, stiffness6), material frame."""
    mass = np.zeros((6, 6), dtype=np.float64)
    np.fill_diagonal(mass, [8.538e-2, 8.538e-2, 8.538e-2, 1.4433e-2, 0.4097e-2, 1.0336e-2])
    stiffness = np.zeros((6, 6), dtype=np.float64)
    stiffness[0, 0] = 1368.17e3
    stiffness[1, 1] = 88.56e3
    stiffness[2, 2] = 38.78e3
    stiffness[3, 3] = 16.9600e3
    stiffness[3, 4] = 17.6100e3
    stiffness[3, 5] = -0.3510e3
    stiffness[4, 3] = 17.6100e3
    stiffness[4, 4] = 59.1200e3
    stiffness[4, 5] = -0.3700e3
    stiffness[5, 3] = -0.3510e3
    stiffness[5, 4] = -0.3700e3
    stiffness[5, 5] = 141.470e3
    return mass, stiffness


@pytest.fixture
def make_model():
    """Factory for a ``gebt.Model`` with the golden case's solver parameters."""
    import gebt

    def _make(**overrides):
        params = dict(
            dynamic=True,
            dt=0.005,
            rho_inf=0.0,
            atol=1e-7,
            rtol=1e-5,
            max_iter=15,
            static_load_retries=1,
        )
        params.update(overrides)
        return gebt.Model(**params)

    return _make


@pytest.fixture
def add_standard_beam(composite_section):
    """Factory: append the dynamic_composite-style straight beam to a model."""
    mass, stiffness = composite_section

    def _add(model, *, length=10.0, element_order=4, root="fixed", **overrides):
        kwargs = dict(
            element_order=element_order,
            quadrature="gauss-legendre",
            style="whole-beam",
            section_refinement=element_order,
            ref_axis=[(0.0, (0.0, 0.0, 0.0)), (1.0, (length, 0.0, 0.0))],
            sections=[(0.0, mass, stiffness), (1.0, mass, stiffness)],
            damping=np.zeros(6),
            root=root,
        )
        kwargs.update(overrides)
        return model.add_beam(**kwargs)

    return _add


@pytest.fixture
def beam_model(make_model, add_standard_beam):
    """Factory: a model with one standard beam added (not finalized)."""

    def _make(**model_params):
        model = make_model(**model_params)
        add_standard_beam(model)
        return model

    return _make
