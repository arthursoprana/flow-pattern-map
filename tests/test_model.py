import math

import numpy as np
import pytest

from flowpat import legacy
from flowpat.model import (FlowPattern, Fluids, ModelOptions, Pipe, UnifiedModel, flow_pattern_map,
                           predict_flow_pattern)

P = FlowPattern
AIR_WATER = Fluids(rho_l=997.0, rho_g=1.2, mu_l=0.9e-3, mu_g=1.8e-5, sigma=0.072)


def test_input_validation():
    with pytest.raises(ValueError):
        Fluids(rho_l=1.0, rho_g=2.0, mu_l=1e-3, mu_g=1e-5, sigma=0.07)
    with pytest.raises(ValueError):
        Fluids(rho_l=1000.0, rho_g=2.0, mu_l=-1e-3, mu_g=1e-5, sigma=0.07)
    with pytest.raises(ValueError):
        Pipe(diameter=0.1, inclination_deg=95.0)
    with pytest.raises(ValueError):
        Pipe(diameter=0.1, roughness=-1e-5)


def test_scalar_and_array_predictions():
    m = UnifiedModel(AIR_WATER, Pipe(0.051))
    assert m.predict(0.005, 0.5) is P.STRATIFIED_SMOOTH
    codes = m.predict(np.array([[0.005], [5.0]]), np.array([0.5, 0.1]))
    assert codes.shape == (2, 2)
    assert codes[1, 1] == P.DISPERSED_BUBBLE
    assert predict_flow_pattern(0.01, 50.0, AIR_WATER, Pipe(0.051)) is P.ANNULAR


@pytest.mark.parametrize("vsl, vsg, expected", [
    (0.005, 0.5, P.STRATIFIED_SMOOTH), (0.005, 8.0, P.STRATIFIED_WAVY), (0.01, 50.0, P.ANNULAR),
    (5.0, 0.1, P.DISPERSED_BUBBLE), (0.5, 1.0, P.INTERMITTENT),
])
def test_horizontal_air_water(vsl, vsg, expected):
    """Interior points of the horizontal map of Barnea (1987), Fig. 1 (5.1 cm, air-water)."""
    assert UnifiedModel(AIR_WATER, Pipe(0.051)).predict(vsl, vsg) is expected


@pytest.mark.parametrize("vsl, vsg, expected", [
    (0.3, 0.02, P.BUBBLY), (0.3, 1.0, P.INTERMITTENT), (5.0, 0.3, P.DISPERSED_BUBBLE),
])
def test_vertical_air_water(vsl, vsg, expected):
    assert UnifiedModel(AIR_WATER, Pipe(0.1, 90.0)).predict(vsl, vsg) is expected


def _vsg_bubble(theta, vsl):
    """Eq. [4]: U_LS = 3 U_GS - 1.53 (1 - 0.25) [g drho sigma / rho_L^2]^0.25 sin(theta)."""
    f = AIR_WATER
    u0 = 1.53 * (9.80665 * (f.rho_l - f.rho_g) * f.sigma / f.rho_l**2) ** 0.25
    return (vsl + 0.75 * u0 * math.sin(math.radians(theta))) / 3.0


@pytest.mark.parametrize("theta", [90.0, 70.0])
def test_bubble_slug_line_is_eq4(theta):
    m = UnifiedModel(AIR_WATER, Pipe(0.1, theta))
    vsg_b = _vsg_bubble(theta, 0.3)
    assert m.predict(0.3, 0.97 * vsg_b) is P.BUBBLY
    assert m.predict(0.3, 1.03 * vsg_b) is P.INTERMITTENT


def test_bubbly_criterion_applies_downward():
    """Fig. 6 uses |beta|; in this example stratified flow takes precedence (checked first)."""
    m = UnifiedModel(AIR_WATER, Pipe(0.1, -75.0))
    vsg_b = _vsg_bubble(-75.0, 0.3)
    assert m.margins(0.3, 0.97 * vsg_b).bubbly > 0 > m.margins(0.3, 1.03 * vsg_b).bubbly
    assert UnifiedModel(AIR_WATER, Pipe(0.1, -75.0), ModelOptions.flopatn()).margins(0.3, 0.01).bubbly < 0


def test_bubbly_needs_large_pipe():
    small = 0.9 * 19.0 * math.sqrt((997.0 - 1.2) * 0.072 / (997.0**2 * 9.80665))
    m = UnifiedModel(AIR_WATER, Pipe(small, 90.0))
    assert m.predict(0.3, 0.02) is not P.BUBBLY


def test_liquid_level_is_smallest_root():
    m = UnifiedModel(AIR_WATER, Pipe(0.1, 2.0))
    vsl, vsg = np.geomspace(1e-3, 1.0, 25), np.geomspace(0.05, 20.0, 25)
    h = m.liquid_level(vsl[:, None], vsg[None, :])
    assert np.isfinite(h).all()
    np.testing.assert_allclose(m._cme(h, vsl[:, None], vsg[None, :]), 0.0, atol=1e-6)
    grid = np.linspace(1e-6, 1.0 - 1e-9, 4001)[:, None]
    for i, j in [(0, 24), (12, 3), (24, 0), (5, 20)]:
        f = m._cme(grid, vsl[i], vsg[j])[:, 0]
        below = grid[:, 0] < h[i, j] * (1 - 1e-6)
        assert (f[below] < 0).all(), "a smaller root exists"


def test_film_holdup_picks_thin_film():
    """Eq. [15] can have three roots for upward flow; the thin film is selected."""
    f = Fluids(rho_l=820.0, rho_g=4.0, mu_l=2e-3, mu_g=1.5e-5, sigma=0.03)
    m = UnifiedModel(f, Pipe(0.05, 87.0))
    vsl, vsg = 0.00125, 5.86
    a = m.film_holdup(vsl, vsg)
    x2, y = m._lockhart_martinelli(np.array(vsl), np.array(vsg))
    grid = np.linspace(1e-6, 0.95, 200001)
    F = m._annular_balance(grid, x2, y)
    roots = grid[:-1][np.sign(F[:-1]) != np.sign(F[1:])]
    assert len(roots) >= 1
    assert a == pytest.approx(roots[0], abs=1e-5)


def test_map_orientation_and_region_margins_are_consistent():
    m = UnifiedModel(AIR_WATER, Pipe(0.051, -5.0, 1e-5))
    fmap = m.flow_map(n=60)
    i, j = 17, 41
    assert fmap.pattern[i, j] == m.predict(fmap.vsl[i], fmap.vsg[j])
    for p, z in fmap.regions.items():
        np.testing.assert_array_equal(z > 0, fmap.pattern == p)


def test_boundaries_follow_pattern_changes():
    fmap = flow_pattern_map(AIR_WATER, Pipe(0.051), n=150)
    lines = fmap.boundaries()
    assert lines[P.STRATIFIED_SMOOTH] and lines[P.DISPERSED_BUBBLE] and lines[P.ANNULAR]
    model = fmap.model
    for p, polylines in lines.items():
        for line in polylines:
            ll = np.log10(line)
            seg = np.diff(ll, axis=0)
            length = np.hypot(seg[:, 0], seg[:, 1])
            ok = length > 1e-9
            mid, normal = 0.5 * (ll[1:] + ll[:-1])[ok], (seg[:, ::-1] * [-1, 1])[ok] / length[ok, None]
            a, b = 10 ** (mid + 0.02 * normal), 10 ** (mid - 0.02 * normal)
            inside = model.predict(a[:, 1], a[:, 0]) == p
            outside = model.predict(b[:, 1], b[:, 0]) == p
            # stepping across the line (1/50 decade each way) flips membership
            assert np.mean(inside != outside) > 0.95


def test_paper_vs_flopatn_logic():
    """Barnea's Fig. 6 checks dispersed bubble first and applies transition L at every angle."""
    pipe = Pipe(0.051, -60.0)
    paper, old = UnifiedModel(AIR_WATER, pipe), UnifiedModel(AIR_WATER, pipe, ModelOptions.flopatn())
    m = paper.margins(np.geomspace(1e-3, 10, 40)[:, None], np.geomspace(1e-3, 10, 40)[None, :])
    assert ((m.kelvin_helmholtz > 0) & (m.transition_l <= 0)).any()
    assert old.options.transition_l_max_inclination_deg == -70.0
    assert not ModelOptions.flopatn().dispersed_bubble_first and ModelOptions().dispersed_bubble_first


@pytest.mark.parametrize("theta, iface", [(0.0, 1), (0.0, 2), (-30.0, 1), (-80.0, 2), (3.0, 1), (40.0, 2)])
def test_flopatn_preset_agrees_with_legacy_port(theta, iface):
    """Same physics as FLOWPATN (smooth pipe, so the friction choices coincide).

    Remaining differences are the documented fixes: smallest-root selection,
    the corrected bubble line and the combined wave criteria for theta < 0.
    """
    rng = np.random.default_rng([abs(int(theta)), iface])
    f = Fluids(rho_l=900.0, rho_g=10.0, mu_l=2e-3, mu_g=1.5e-5, sigma=0.05)
    D = 0.08
    old = legacy.FlowpatLegacy(legacy.LegacyInputs(f.rho_l, f.mu_l, f.sigma, f.rho_g, f.mu_g, D,
                                                   math.radians(theta), 0.0, interface=iface))
    new = UnifiedModel(f, Pipe(D, theta), ModelOptions.flopatn("smooth" if iface == 1 else "wavy"))
    vsl, vsg = 10 ** rng.uniform(-3, 1.5, 300), 10 ** rng.uniform(-3, 1.9, 300)
    expected = np.array([old.gl_fp_pred(a, b)[0] for a, b in zip(vsl, vsg)])
    assert np.mean(new.predict(vsl, vsg) == expected) >= 0.99


def test_liquid_level_matches_legacy_for_unique_roots():
    f = Fluids(rho_l=900.0, rho_g=10.0, mu_l=2e-3, mu_g=1.5e-5, sigma=0.05)
    old = legacy.FlowpatLegacy(legacy.LegacyInputs(f.rho_l, f.mu_l, f.sigma, f.rho_g, f.mu_g, 0.08,
                                                   math.radians(-10.0), 0.0, interface=1))
    new = UnifiedModel(f, Pipe(0.08, -10.0), ModelOptions.flopatn())
    for vsl, vsg in [(0.01, 0.1), (0.1, 1.0), (0.001, 10.0), (1.0, 0.05)]:
        assert new.liquid_level(vsl, vsg) == pytest.approx(old.hl_level(vsl, vsg)[0], abs=2e-6)
