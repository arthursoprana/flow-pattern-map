"""Single-phase Fanning friction factor correlations.

All functions are vectorized: ``re`` and ``rel_roughness`` (absolute roughness
divided by the hydraulic diameter of the pipe, ``k_s / D``) broadcast with
NumPy rules. They return the *Fanning* friction factor (Darcy / 4).
"""

from __future__ import annotations

import numpy as np

__all__ = ["churchill", "blasius", "flopatn"]

_RE_MIN = 1e-20  # avoid 0 / overflow for vanishing velocities
_LN7, _LN8, _LN37530 = np.log(7.0), np.log(8.0), np.log(37530.0)


def churchill(re, rel_roughness=0.0):
    """Churchill (1977) correlation, valid for laminar, transition and turbulent flow.

    Continuous and smooth in ``re``, reduces to ``16/Re`` in laminar flow and
    follows the Colebrook/Moody curves for rough turbulent flow.
    """
    # f = 2 [(8/Re)^12 + (A + B)^-1.5]^(1/12),  A = [2.457 ln(1/((7/Re)^0.9 + 0.27 eps))]^16,
    # B = (37530/Re)^16. Evaluated with exp/log and repeated squaring (several
    # times faster than fractional powers on large arrays).
    lre = np.log(np.maximum(np.asarray(re, dtype=float), _RE_MIN))
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        a = 2.457 * -np.log(np.exp(0.9 * (_LN7 - lre)) + 0.27 * rel_roughness)
        a = a * a
        a = a * a
        a = a * a
        a = a * a  # ^16
        s = a + np.exp(16.0 * (_LN37530 - lre))
        return 2.0 * np.exp(np.log(np.exp(12.0 * (_LN8 - lre)) + 1.0 / (s * np.sqrt(s))) / 12.0)


def blasius(re, rel_roughness=0.0):
    """Smooth pipe ``f = C Re^-n`` (Taitel & Dukler 1976): 16/Re laminar, 0.046 Re^-0.2 turbulent.

    The switch is placed where both branches intersect (Re ~ 1503) so the
    friction factor is continuous. Roughness is ignored.
    """
    re = np.maximum(np.asarray(re, dtype=float), _RE_MIN)
    return np.maximum(16.0 / re, 0.046 * re**-0.2) + 0.0 * rel_roughness


def flopatn(re, rel_roughness=0.0):
    """Friction model of FLOPATN 2.7 (``GENERIC::FRICTION``), for legacy comparisons.

    * smooth pipe (``rel_roughness <= 1e-12``): 16/Re below Re = 1536.16 and
      0.046 Re^-0.2 above (discontinuous);
    * rough pipe: 16/Re below Re = 2000, explicit Moody (1947) correlation
      ``0.001375 [1 + (2e4 eps + 1e6/Re)^(1/3)]`` above Re = 4000 and a linear
      blend in between.
    """
    re = np.maximum(np.asarray(re, dtype=float), _RE_MIN)
    eps = np.asarray(rel_roughness, dtype=float)
    smooth = np.where(re < 1536.16, 16.0 / re, 0.046 * re**-0.2)
    moody = 0.001375 * (1.0 + (2e4 * eps + 1e6 / re) ** (1.0 / 3.0))
    lam = 16.0 / re
    blend = ((4000.0 - re) * lam + (re - 2000.0) * moody) / 2000.0
    rough = np.where(re < 2000.0, lam, np.where(re > 4000.0, moody, blend))
    return np.where(eps > 1e-12, rough, smooth)
