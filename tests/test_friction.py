import numpy as np
import pytest

from flowpat import friction
from flowpat.legacy import FlowpatLegacy


def _colebrook_fanning(re, eps):
    f = np.full_like(re, 0.005)
    for _ in range(100):
        f = (-4.0 * np.log10(eps / 3.7 + 1.256 / (re * np.sqrt(f)))) ** -2
    return f


def test_churchill_laminar_limit():
    re = np.array([1.0, 10.0, 100.0, 1000.0])
    np.testing.assert_allclose(friction.churchill(re), 16.0 / re, rtol=1e-3)


@pytest.mark.parametrize("eps", [0.0, 1e-5, 1e-3, 1e-2])
def test_churchill_follows_colebrook_in_turbulent_flow(eps):
    re = np.geomspace(1e4, 1e8, 30)
    np.testing.assert_allclose(friction.churchill(re, eps), _colebrook_fanning(re, eps), rtol=0.03)


def test_blasius_is_continuous():
    re = np.geomspace(100, 1e5, 20001)
    f = friction.blasius(re)
    assert np.max(np.abs(np.diff(np.log(f)))) < 1e-3


@pytest.mark.parametrize("eps", [0.0, 1e-4])
def test_flopatn_friction_matches_legacy(eps):
    re = np.geomspace(10, 1e7, 400)
    itype = 2 if eps > 1e-12 else 1
    expected = [FlowpatLegacy.friction(itype, r, eps) for r in re]
    np.testing.assert_allclose(friction.flopatn(re, eps), expected, rtol=1e-12)
