"""Gas-liquid flow-pattern prediction with the Barnea (1987) unified model.

Modern replacement for FLOWPATN 2.7 (``external/Flowpat.exe``). The physics
is the same family of mechanistic transition criteria (see
``docs/flowpat-reverse-engineering.md`` for the equations, the original code
and the list of defects fixed here), but the implementation is different:

* every criterion is evaluated as a continuous, signed *margin* (a log-ratio,
  positive when the criterion holds), vectorized over arrays of superficial
  velocities;
* the only implicit quantities, the stratified liquid level ``h_L/D`` and the
  annular film holdup ``alpha_L``, are the *smallest* roots of their momentum
  balances, located by a scan and refined with Chandrupatla's method;
* the flow-pattern map is the classification of a grid, and its transition
  lines are contours of the region margins. A drawn boundary therefore always
  agrees with :meth:`UnifiedModel.predict`.

Units are SI. Velocities are superficial velocities [m/s]. The inclination is
in degrees from horizontal, positive for upward flow.

References
----------
Barnea, D. (1987). A unified model for predicting flow-pattern transitions for
the whole range of pipe inclinations. Int. J. Multiphase Flow 13(1), 1-12.
Equation numbers in this module refer to that paper.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, fields
from enum import IntEnum
from typing import Callable

import numpy as np

from . import friction as _friction
from ._roots import smallest_root

__all__ = [
    "G",
    "FlowPattern",
    "Fluids",
    "Pipe",
    "ModelOptions",
    "Margins",
    "UnifiedModel",
    "FlowPatternMap",
    "predict_flow_pattern",
    "flow_pattern_map",
]

G = 9.80665  # standard gravity [m/s2]
BIG = 30.0  # margins are log-ratios clipped to [-BIG, BIG]
_QUARTER_PI = math.pi / 4.0


def _holdup_grid() -> np.ndarray:
    """Scan grid on (0, 1): logit-spaced near the ends (down to 1e-8), uniform in the middle."""
    u = np.linspace(-18.4, 18.4, 41)
    return np.unique(np.concatenate([1.0 / (1.0 + np.exp(-u)), np.linspace(0.03, 0.97, 33)]))


_GRID = _holdup_grid()


class FlowPattern(IntEnum):
    """Flow patterns. The codes are those of FLOWPATN (mode 2 output)."""

    UNDETERMINED = 0
    STRATIFIED_SMOOTH = 1
    STRATIFIED_WAVY = 2
    ANNULAR = 3
    DISPERSED_BUBBLE = 4
    BUBBLY = 5
    INTERMITTENT = 6  # slug / elongated bubble / churn

    @property
    def abbreviation(self) -> str:
        return ("?", "SS", "SW", "A", "DB", "B", "I")[self]

    @property
    def label(self) -> str:
        return ("Undetermined", "Stratified smooth", "Stratified wavy", "Annular",
                "Dispersed bubble", "Bubbly", "Intermittent (slug)")[self]


@dataclass(frozen=True)
class Fluids:
    """Fluid properties: densities [kg/m3], viscosities [Pa s], surface tension [N/m]."""

    rho_l: float
    rho_g: float
    mu_l: float
    mu_g: float
    sigma: float

    def __post_init__(self):
        for f in fields(self):
            v = getattr(self, f.name)
            if not (isinstance(v, (int, float)) and math.isfinite(v) and v > 0):
                raise ValueError(f"{f.name} must be a positive finite number, got {v!r}")
        if self.rho_g >= self.rho_l:
            raise ValueError("gas density must be lower than liquid density")


@dataclass(frozen=True)
class Pipe:
    """Pipe geometry: diameter [m], inclination [deg, upward > 0], absolute roughness [m]."""

    diameter: float
    inclination_deg: float = 0.0
    roughness: float = 0.0

    def __post_init__(self):
        if not (math.isfinite(self.diameter) and self.diameter > 0):
            raise ValueError(f"diameter must be positive, got {self.diameter!r}")
        if not (-90.0 <= self.inclination_deg <= 90.0):
            raise ValueError(f"inclination must be within [-90, 90] deg, got {self.inclination_deg!r}")
        if not (math.isfinite(self.roughness) and 0.0 <= self.roughness < self.diameter):
            raise ValueError(f"roughness must be in [0, diameter), got {self.roughness!r}")

    @property
    def relative_roughness(self) -> float:
        return self.roughness / self.diameter


@dataclass(frozen=True)
class ModelOptions:
    """Closure relations and the choices that differ between the paper and FLOWPATN.

    The defaults follow Barnea (1987). :meth:`flopatn` returns the modelling
    choices of FLOWPATN 2.7 (with its defects fixed) for comparisons.
    """

    g: float = G
    #: Fanning friction factor ``f(Re, k_s/D)`` used for every single-phase,
    #: phase and mixture friction factor.
    friction: Callable = _friction.churchill
    #: ``None``: interfacial friction equal to the gas wall friction (Taitel &
    #: Dukler 1976, used by Barnea 1987). A number: constant value (FLOWPATN's
    #: "wavy interface" option uses 0.0142).
    interfacial_friction: float | None = None
    sheltering_coefficient: float = 0.01  # s in eq. [19]
    wave_froude_number: float = 1.5  # eq. [22]
    bridging_holdup: float = 0.24  # 0.5 R_sm with R_sm = 0.48, eq. [17]
    max_bubble_packing: float = 0.52  # eq. [8]
    bubble_slug_void_fraction: float = 0.25  # alpha_c in eq. [4]
    #: Bubbly flow needs |inclination| >= this angle. It stands in for eq. [2],
    #: which needs a bubble size the paper does not give.
    bubbly_min_inclination_deg: float = 60.0
    #: Allow bubbly flow in downward flow as well (Fig. 6 uses |beta|).
    bubbly_downward: bool = True
    #: Check dispersed bubble before the other transitions (Fig. 6).
    dispersed_bubble_first: bool = True
    #: Stratified flow is only considered for inclinations <= this angle.
    stratified_max_inclination_deg: float = 90.0
    #: Transition L (eq. [13]) is applied for inclinations <= this angle.
    transition_l_max_inclination_deg: float = 90.0
    #: The gravity-wave criterion (eq. [22]) is applied for inclinations < this angle.
    froude_waves_max_inclination_deg: float = math.inf
    #: Liquid Reynolds number of eq. [13]-[14] based on the liquid hydraulic
    #: diameter (paper) instead of the pipe diameter (FLOWPATN).
    transition_l_hydraulic_diameter: bool = True

    @classmethod
    def barnea1987(cls, **overrides) -> "ModelOptions":
        """Barnea (1987) as published (the default)."""
        return cls(**overrides)

    @classmethod
    def flopatn(cls, interface: str = "smooth", **overrides) -> "ModelOptions":
        """Modelling choices of FLOWPATN 2.7, without its defects.

        ``interface`` is ``"smooth"`` (f_i = f_G) or ``"wavy"`` (f_i = 0.0142).
        """
        if interface not in ("smooth", "wavy"):
            raise ValueError("interface must be 'smooth' or 'wavy'")
        opts = dict(
            g=9.809,
            friction=_friction.flopatn,
            interfacial_friction=None if interface == "smooth" else 0.0142,
            bubbly_downward=False,
            dispersed_bubble_first=False,
            stratified_max_inclination_deg=5.0,
            transition_l_max_inclination_deg=-70.0,
            froude_waves_max_inclination_deg=0.0,
            transition_l_hydraulic_diameter=False,
        )
        opts.update(overrides)
        return cls(**opts)


@dataclass(frozen=True)
class Margins:
    """Signed criterion margins (log-ratios, > 0 when the criterion holds).

    ``stratified = min(kelvin_helmholtz, transition_l)``,
    ``wavy = max(wind_waves, gravity_waves)``,
    ``annular = min(bridging, film_stability)``.
    """

    liquid_level: np.ndarray  # h_L / D of stratified flow (NaN when not evaluated)
    film_holdup: np.ndarray  # alpha_L of annular flow
    dispersed_bubble: np.ndarray
    kelvin_helmholtz: np.ndarray
    transition_l: np.ndarray
    wind_waves: np.ndarray
    gravity_waves: np.ndarray
    bridging: np.ndarray
    film_stability: np.ndarray
    bubbly: np.ndarray

    @property
    def stratified(self) -> np.ndarray:
        return np.minimum(self.kelvin_helmholtz, self.transition_l)

    @property
    def wavy(self) -> np.ndarray:
        return np.maximum(self.wind_waves, self.gravity_waves)

    @property
    def annular(self) -> np.ndarray:
        return np.minimum(self.bridging, self.film_stability)


def _clean(m) -> np.ndarray:
    """Clip a margin and treat undefined values (NaN) as 'criterion not met'."""
    m = np.asarray(m, dtype=float)
    return np.clip(np.where(np.isnan(m), -BIG, m), -BIG, BIG)


def _log_ratio(num, den) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        return _clean(np.log(num) - np.log(den))


def _geometry(h):
    """Dimensionless stratified geometry for the level ``h = h_L/D``.

    Returns A_L/D^2, A_G/D^2, S_L/D, S_G/D, S_i/D.
    """
    x = 2.0 * h - 1.0
    si = np.sqrt(np.maximum(1.0 - x * x, 0.0))
    ac = np.arccos(np.clip(x, -1.0, 1.0))
    ag = 0.25 * (ac - x * si)
    al = _QUARTER_PI - ag
    return al, ag, math.pi - ac, ac, si


class UnifiedModel:
    """Barnea (1987) unified flow-pattern model for one fluid pair and pipe."""

    def __init__(self, fluids: Fluids, pipe: Pipe, options: ModelOptions | None = None):
        self.fluids = fluids
        self.pipe = pipe
        self.options = options or ModelOptions()
        theta = math.radians(pipe.inclination_deg)
        self._sin = math.sin(theta)
        self._cos = math.cos(theta) if abs(pipe.inclination_deg) < 90.0 else 0.0
        self._drho = fluids.rho_l - fluids.rho_g

    def __repr__(self):
        return f"UnifiedModel({self.fluids!r}, {self.pipe!r})"

    # ------------------------------------------------------------ closures
    def _f(self, re):
        return self.options.friction(re, self.pipe.relative_roughness)

    def _cme(self, h, vsl, vsg):
        """Combined momentum equation of stratified flow (Taitel & Dukler 1976) times D."""
        fl, D, g = self.fluids, self.pipe.diameter, self.options.g
        al, ag, sl, sg, si = _geometry(h)
        ul = vsl * (_QUARTER_PI / al)
        ug = vsg * (_QUARTER_PI / ag)
        fwl = self._f(fl.rho_l * ul * D * (4.0 * al / sl) / fl.mu_l)
        fwg = self._f(fl.rho_g * ug * D * (4.0 * ag / (sg + si)) / fl.mu_g)
        fi = fwg if self.options.interfacial_friction is None else self.options.interfacial_friction
        tau_wl = 0.5 * fwl * fl.rho_l * ul * ul
        tau_wg = 0.5 * fwg * fl.rho_g * ug * ug
        du = ug - ul
        tau_i = 0.5 * fi * fl.rho_g * du * np.abs(du)
        return (tau_wg * sg / ag - tau_wl * sl / al + tau_i * si * (1.0 / al + 1.0 / ag)
                - self._drho * g * self._sin * D)

    def _lockhart_martinelli(self, vsl, vsg):
        """X^2 and Y of eq. [12a,b] from single-phase superficial pressure gradients."""
        fl, D = self.fluids, self.pipe.diameter
        dp_ls = 2.0 / D * self._f(fl.rho_l * vsl * D / fl.mu_l) * fl.rho_l * vsl * vsl
        dp_gs = 2.0 / D * self._f(fl.rho_g * vsg * D / fl.mu_g) * fl.rho_g * vsg * vsg
        return dp_ls / dp_gs, self._drho * self.options.g * self._sin / dp_gs

    @staticmethod
    def _annular_balance(a, x2, y):
        """Eq. [15]: (1 + 75 a) / ((1 - a)^2.5 a) - X^2 / a^3 - Y."""
        return (1.0 + 75.0 * a) / ((1.0 - a) ** 2.5 * a) - x2 / a**3 - y

    # ------------------------------------------------------------ implicit quantities
    def liquid_level(self, vsl, vsg) -> np.ndarray:
        """Equilibrium stratified liquid level ``h_L/D`` (smallest root of the CME)."""
        vsl, vsg = np.broadcast_arrays(np.asarray(vsl, float), np.asarray(vsg, float))
        return smallest_root(self._cme, _GRID, [vsl, vsg]).reshape(vsl.shape)

    def film_holdup(self, vsl, vsg) -> np.ndarray:
        """Annular liquid holdup ``alpha_L`` (smallest root of eq. [15])."""
        vsl, vsg = np.broadcast_arrays(np.asarray(vsl, float), np.asarray(vsg, float))
        x2, y = self._lockhart_martinelli(vsl, vsg)
        return smallest_root(self._annular_balance, _GRID, [x2, y]).reshape(vsl.shape)

    # ------------------------------------------------------------ criteria
    def margins(self, vsl, vsg) -> Margins:
        """All transition criteria at the given superficial velocities (broadcast)."""
        vsl, vsg = np.broadcast_arrays(np.asarray(vsl, float), np.asarray(vsg, float))
        shape = vsl.shape
        vsl, vsg = vsl.ravel(), vsg.ravel()
        fl, pipe, o = self.fluids, self.pipe, self.options
        D, g, drho, cos = pipe.diameter, o.g, self._drho, self._cos
        theta = pipe.inclination_deg
        nan = np.full(vsl.shape, np.nan)
        neg = np.full(vsl.shape, -BIG)

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            # dispersed bubble, eqs. [5]-[8]
            vm = vsl + vsg
            lam = vsg / vm
            rho_m = lam * fl.rho_g + (1.0 - lam) * fl.rho_l
            mu_m = lam * fl.mu_g + (1.0 - lam) * fl.mu_l
            fm = self._f(rho_m * vm * D / mu_m)
            d_max = (0.725 + 4.15 * np.sqrt(lam)) * (fl.sigma / fl.rho_l) ** 0.6 * (2.0 * fm * vm**3 / D) ** -0.4
            d_cd = 2.0 * math.sqrt(0.4 * fl.sigma / (drho * g))
            d_cb = 0.375 * fl.rho_l / drho * fm * vm * vm / (g * cos)  # inf for vertical pipes
            m_db = np.minimum(_log_ratio(np.minimum(d_cd, d_cb), d_max),
                              _log_ratio(o.max_bubble_packing, lam))

            # bubbly, eqs. [1]-[4]
            u0 = 1.53 * (g * drho * fl.sigma / fl.rho_l**2) ** 0.25
            big_pipe = D > 19.0 * math.sqrt(drho * fl.sigma / (fl.rho_l**2 * g))
            angle = abs(theta) if o.bubbly_downward else theta
            if big_pipe and angle >= o.bubbly_min_inclination_deg:
                ac = o.bubble_slug_void_fraction
                vsg_b = ac / (1.0 - ac) * (vsl + (1.0 - ac) * u0 * self._sin)
                m_b = np.where(vsg_b > 0.0, _log_ratio(vsg_b, vsg), -BIG)
            else:
                m_b = neg

            # annular, eqs. [15]-[17]
            x2, y = self._lockhart_martinelli(vsl, vsg)
            a_l = smallest_root(self._annular_balance, _GRID, [x2, y])
            m_bridge = _log_ratio(o.bridging_holdup, a_l)
            c = (2.0 - 1.5 * a_l) / (a_l**3 * (1.0 - 1.5 * a_l))
            m_film = np.where(y <= 0.0, BIG, np.where(c > 0.0, _log_ratio(c * x2, y), -BIG))
            m_film = _clean(np.where(np.isnan(a_l), np.nan, m_film))

            # stratified, eqs. [9]-[14] and [19]-[22]
            if theta <= o.stratified_max_inclination_deg and cos > 0.0:
                h = smallest_root(self._cme, _GRID, [vsl, vsg])
                al, ag, sl, _, si = _geometry(h)
                ul = vsl * (_QUARTER_PI / al)
                ug = vsg * (_QUARTER_PI / ag)
                f2 = fl.rho_g / drho * vsg**2 / (D * g * cos)
                m_kh = _log_ratio(1.0, f2 * (_QUARTER_PI / ag) ** 2 * si / ((1.0 - h) ** 2 * ag))
                if theta <= o.transition_l_max_inclination_deg:
                    d_l = D * 4.0 * al / sl if o.transition_l_hydraulic_diameter else D
                    f_l = self._f(fl.rho_l * ul * d_l / fl.mu_l)
                    m_l = _log_ratio(g * D * (1.0 - h) * cos, ul * ul * f_l)
                else:
                    m_l = np.full(vsl.shape, BIG)
                ug_wave = np.sqrt(4.0 * (fl.mu_l / fl.rho_l) * drho * g * cos
                                  / (o.sheltering_coefficient * fl.rho_g * ul))
                m_wind = _log_ratio(ug, ug_wave)
                if theta < o.froude_waves_max_inclination_deg:
                    m_grav = _log_ratio(ul, o.wave_froude_number * np.sqrt(g * h * D))
                else:
                    m_grav = neg
            else:
                h, m_kh, m_l, m_wind, m_grav = nan, neg, neg, neg, neg

        r = lambda a: np.asarray(a, dtype=float).reshape(shape)  # noqa: E731
        return Margins(r(h), r(a_l), r(m_db), r(m_kh), r(m_l), r(m_wind), r(m_grav),
                       r(m_bridge), r(m_film), r(m_b))

    def region_margins(self, m: Margins) -> dict[FlowPattern, np.ndarray]:
        """Continuous indicator of each flow-pattern region (> 0 inside the region)."""
        d, s, w, a, b = m.dispersed_bubble, m.stratified, m.wavy, m.annular, m.bubbly
        mn = lambda *xs: np.minimum.reduce(xs)  # noqa: E731
        if self.options.dispersed_bubble_first:
            db, st = d, mn(-d, s)
            ann = mn(-d, -s, a)
            bub = mn(-d, -s, -a, b)
            inter = mn(-d, -s, -a, -b)
        else:
            st, ann = s, mn(-s, a)
            db = mn(-s, -a, d)
            bub = mn(-s, -a, -d, b)
            inter = mn(-s, -a, -d, -b)
        P = FlowPattern
        return {P.STRATIFIED_SMOOTH: mn(st, -w), P.STRATIFIED_WAVY: mn(st, w), P.ANNULAR: ann,
                P.DISPERSED_BUBBLE: db, P.BUBBLY: bub, P.INTERMITTENT: inter}

    def classify(self, m: Margins) -> np.ndarray:
        """Flow-pattern codes from margins, following the logical path of Fig. 6."""
        d, s, w, a, b = (x > 0.0 for x in (m.dispersed_bubble, m.stratified, m.wavy, m.annular, m.bubbly))
        P = FlowPattern
        strat = np.where(w, P.STRATIFIED_WAVY, P.STRATIFIED_SMOOTH)
        rest = np.where(a, P.ANNULAR, np.where(b, P.BUBBLY, P.INTERMITTENT))
        if self.options.dispersed_bubble_first:
            out = np.where(d, P.DISPERSED_BUBBLE, np.where(s, strat, rest))
        else:
            out = np.where(s, strat, np.where(a, P.ANNULAR, np.where(d, P.DISPERSED_BUBBLE, rest)))
        return out.astype(int)

    def predict(self, vsl, vsg):
        """Flow pattern at superficial velocities ``vsl``, ``vsg`` [m/s].

        Scalars return a :class:`FlowPattern`; arrays return an integer array of codes.
        """
        codes = self.classify(self.margins(vsl, vsg))
        if np.ndim(vsl) == 0 and np.ndim(vsg) == 0:
            return FlowPattern(int(codes))
        return codes

    def flow_map(self, vsg_range=(1e-3, 100.0), vsl_range=(1e-3, 100.0), n=200) -> "FlowPatternMap":
        """Flow-pattern map on a log-spaced ``n x n`` grid of superficial velocities."""
        vsg = np.geomspace(*vsg_range, n)
        vsl = np.geomspace(*vsl_range, n)
        m = self.margins(vsl[:, None], vsg[None, :])
        return FlowPatternMap(vsg=vsg, vsl=vsl, pattern=self.classify(m),
                              regions=self.region_margins(m), margins=m, model=self)


@dataclass
class FlowPatternMap:
    """Classified grid. ``pattern[i, j]`` is the pattern at ``(vsl[i], vsg[j])``."""

    vsg: np.ndarray
    vsl: np.ndarray
    pattern: np.ndarray
    regions: dict
    margins: Margins
    model: UnifiedModel

    def boundaries(self) -> dict[FlowPattern, list[np.ndarray]]:
        """Outline of every pattern region as polylines of ``(vsg, vsl)`` points (k x 2)."""
        import contourpy

        lx, ly = np.log10(self.vsg), np.log10(self.vsl)
        out = {}
        for pattern, z in self.regions.items():
            lines = contourpy.contour_generator(lx, ly, z).lines(0.0)
            out[pattern] = [10.0**line for line in lines if len(line) > 1]
        return out

    def present(self) -> list[FlowPattern]:
        return [FlowPattern(c) for c in np.unique(self.pattern)]

    def plot(self, ax=None, fill=True, outline=True, annotate=True, colors=None):
        """Draw the map on a log-log matplotlib axes (created if not given) and return it."""
        from . import plotting

        return plotting.plot_map(self, ax=ax, fill=fill, outline=outline, annotate=annotate, colors=colors)


def predict_flow_pattern(vsl, vsg, fluids: Fluids, pipe: Pipe, options: ModelOptions | None = None):
    """Shortcut for ``UnifiedModel(fluids, pipe, options).predict(vsl, vsg)``."""
    return UnifiedModel(fluids, pipe, options).predict(vsl, vsg)


def flow_pattern_map(fluids: Fluids, pipe: Pipe, options: ModelOptions | None = None, **kwargs):
    """Shortcut for ``UnifiedModel(fluids, pipe, options).flow_map(**kwargs)``."""
    return UnifiedModel(fluids, pipe, options).flow_map(**kwargs)
