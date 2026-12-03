"""Contract checks for the windIO YAML reader used by the free-decay tutorial.

``xval/data/iea15mw_blade.yaml`` is the user-facing input (the tutorial's default), while
``xval/data/iea15mw_beam.tsv`` is kynema's golden regression dump.  These tests pin the reader's
contract: the discretisation counts, the node ordering and unit quaternions, the symmetry and
positive definiteness of the section matrices, the quadrature/section correspondence, and the
missing-file error.  PyYAML is optional (the reader imports it lazily), so the module skips when
it is not installed; the deck may also be absent in a partial checkout.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

# PyYAML is only needed for the YAML reader; skip (not fail) when it is not installed.
yaml = pytest.importorskip("yaml")

import gebt

_HERE = Path(__file__).resolve().parent  # <repo>/bindings/python/tests
_REPO_ROOT = _HERE.parents[2]  # <repo>
_YAML = _REPO_ROOT / "xval" / "data" / "iea15mw_blade.yaml"

pytestmark = pytest.mark.skipif(
    not _YAML.is_file(), reason=f"trimmed windIO deck not checked out: {_YAML}"
)


@pytest.fixture(scope="module")
def beam():
    """The tutorial's default discretisation of the IEA-15MW blade."""
    return gebt.read_windio_blade_yaml(_YAML)


def test_counts_and_metadata(beam):
    """11 nodes, 20 sections and 20 quadrature points, with zero damping."""
    assert beam["n_nodes"] == 11
    assert len(beam["nodes"]) == 11
    assert len(beam["sections"]) == 20
    assert len(beam["quadrature"]) == 20
    assert beam["n_sections"] == 20
    assert beam["n_quad"] == 20
    assert beam["mu"].shape == (6,)
    assert not np.any(beam["mu"])
    assert beam["meta"]["source"].endswith("iea15mw_blade.yaml")


def test_nodes_are_ordered_unit_poses(beam):
    """Node stations are strictly increasing in [0, 1] and every quaternion has unit length."""
    stations = np.array([station for station, _ in beam["nodes"]])
    assert np.all(stations >= 0.0) and np.all(stations <= 1.0)
    assert np.all(np.diff(stations) > 0.0)
    assert stations[0] == 0.0 and stations[-1] == 1.0

    for station, x0 in beam["nodes"]:
        assert np.asarray(x0).shape == (7,)
        assert np.all(np.isfinite(x0))
        quaternion = np.asarray(x0[3:], dtype=np.float64)
        assert np.isclose(np.dot(quaternion, quaternion), 1.0, rtol=0.0, atol=1.0e-14)


def test_sections_are_symmetric_and_stiffness_positive_definite(beam):
    """Every section has a symmetric mass/stiffness matrix and a positive-definite stiffness."""
    for _, mass, stiffness in beam["sections"]:
        assert mass.shape == (6, 6)
        assert stiffness.shape == (6, 6)
        for matrix, what in ((mass, "mass"), (stiffness, "stiffness")):
            scale = np.max(np.abs(matrix))
            assert scale > 0.0, f"{what} matrix is all zeros"
            assert np.max(np.abs(matrix - matrix.T)) / scale < 1.0e-12, what
        assert np.linalg.eigvalsh(stiffness).min() > 0.0


def test_quadrature_and_sections_share_stations(beam):
    """xi = 2 s - 1 at every quadrature point and the element weights sum to 2 (kynema's scale)."""
    xi = np.array([point[0] for point in beam["quadrature"]])
    weights = np.array([point[1] for point in beam["quadrature"]])
    stations = np.array([station for station, _, _ in beam["sections"]])
    assert np.all(np.diff(xi) > 0.0)
    assert np.allclose(xi, 2.0 * stations - 1.0, rtol=0.0, atol=1.0e-12)
    assert np.isclose(weights.sum(), 2.0, rtol=0.0, atol=1.0e-12)


def test_missing_file_raises_file_not_found(tmp_path):
    """A nonexistent deck is a clear ``FileNotFoundError``."""
    with pytest.raises(FileNotFoundError):
        gebt.read_windio_blade_yaml(tmp_path / "does-not-exist.yaml")


def test_blade_subnode_and_custom_discretisation(beam, tmp_path):
    """The reader also accepts a bare ``components.blade`` node and honours its size arguments."""
    document = yaml.safe_load(_YAML.read_text(encoding="utf-8"))
    blade = tmp_path / "blade_node.yaml"
    blade.write_text(yaml.safe_dump(document["components"]["blade"]), encoding="utf-8")

    smaller = gebt.read_windio_blade_yaml(
        blade, n_nodes=5, segments=4, points_per_segment=3
    )
    assert smaller["n_nodes"] == 5
    assert smaller["n_sections"] == 12  # 4 segments x 3-point Gauss-Legendre
    assert smaller["n_quad"] == 12
    assert smaller["mu"].shape == (6,)
