"""Faithful Python port of FLOWPATN 2.7 (``external/Flowpat.exe``).

This module is an *executable specification* recovered by disassembling the
32-bit Compaq Visual Fortran binary (built 2013-10-15 from TUFFP sources
``Flowpat.f90``, ``GasLiqFP.f90`` and ``Vars.f90``).  Every routine below maps
1:1 to a Fortran procedure; the address of the original code is given in each
docstring.  The port deliberately reproduces the original behaviour,
including its defects (single-precision literals, IMSL error propagation,
roughness handling, ...), so it can be validated bit-for-bit against the
executable.  See ``docs/flowpat-reverse-engineering.md`` for the review of
those defects and :mod:`flowpat.model` for the corrected implementation.

Units are SI throughout.  Velocities are superficial velocities [m/s].
"""

from __future__ import annotations

import math
import struct
from dataclasses import dataclass, field

import numpy as np

__all__ = ["LegacyInputs", "FlowpatLegacy", "run_mode1", "run_mode2", "main"]

G = 9.809  # gravity as hard-coded in the binary (not 9.80665)
PI = 3.141592653589793
NAN = float("nan")
INF = float("inf")
MINUS_70_DEG = -1.2217304763960306
PLUS_5_DEG = 0.08726646259971647
PLUS_7_DEG = 0.12217304763960307
PLUS_60_DEG = 1.0471975511965976


def _f32(x: float) -> float:
    """Value of a Fortran REAL*4 literal used in a REAL*8 expression."""
    return struct.unpack("<f", struct.pack("<f", x))[0]


RE_TRANS = _f32(1536.16)        # 1536.1600341796875
HL_BRIDGE = _f32(0.24)          # 0.23999999463558197 (only in ANN_TRAN_VSL)
EXP_5_9 = _f32(5.0 / 9.0)       # 0.5555555820465088
SHELTER = _f32(0.01)            # 0.009999999776482582
C_115 = _f32(1.15)              # 1.149999976158142 (BUBBLE_TRAN, GL_FP_PRED)
N_02 = _f32(0.2)                # 0.20000000298023224 (HL_LEVEL2)
C_0046 = _f32(0.046)            # 0.04600000008940697 (HL_LEVEL2)
QUARTER_PI = 0.7853981633974483


# ----------------------------------------------------------------- x87 helpers
def _sqrt(x):
    return math.sqrt(x) if x >= 0.0 else NAN


def _acos(x):
    return math.acos(x) if -1.0 <= x <= 1.0 else NAN


def _log10(x):
    if x > 0.0:
        return math.log10(x)
    return -INF if x == 0.0 else NAN


def _pow(x, y):
    """REAL*8 ** REAL*8 (CVF ``_FIIfexp_``) without Python exceptions."""
    if x == 0.0:
        return 0.0 if y > 0.0 else (1.0 if y == 0.0 else INF)
    if x < 0.0 and y != int(y):
        return NAN
    try:
        return math.pow(x, y)
    except OverflowError:
        return INF


def _powi(x, n: int):
    """REAL*8 ** INTEGER (CVF ``dpowi``)."""
    if x == 0.0 and n < 0:
        return INF
    return x ** n


# ----------------------------------------------------------------- IMSL emulation
class _Imsl:
    """Minimal model of the IMSL error stack (E1PSH/E1POP/E1MES/N1RTY).

    On E1POP an error of type 2..7 is copied to the caller's level, so an error
    raised by a *nested* IMSL call (e.g. DZBREN inside the function being
    solved by another DZBREN) makes the outer call look failed as well.
    """

    def __init__(self):
        self.level = 1
        self.type: dict[int, int] = {}

    def push(self):
        self.level += 1
        self.type[self.level] = 0

    def error(self, iertyp: int):
        self.type[self.level] = iertyp

    def pop(self):
        t = self.type.get(self.level, 0)
        if 2 <= t <= 7:
            self.type[self.level - 1] = t
        self.type[self.level + 1] = -1
        self.level -= 1

    def n1rty(self, i: int) -> int:
        return self.type.get(self.level + i, 0)


def _dzbren(imsl: _Imsl, f, errabs, errrel, a, b, maxfn):
    """IMSL DZBREN (Brent/Dekker zero of a function), code at 0x409208.

    Returns ``(a, b, nfev)``.  ``b`` is the root estimate.  If ``f(a)*f(b) > 0``
    a type-5 error is raised and ``nfev == 2`` with ``a``/``b`` unchanged.
    """
    imsl.push()
    fa = f(a)
    fb = f(b)
    ic = 2
    if not (fa * fb <= 0.0):
        f(a)  # re-evaluated for the error message
        f(b)
        imsl.error(5)
        imsl.pop()
        return a, b, 2
    c, fc = a, fa
    d = b - c
    e = d
    while True:
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol = max(abs(b), 0.1) * errrel
        cb = c - b
        rm = cb * 0.5
        if abs(fb) <= errabs or abs(cb) <= tol:
            break
        if ic >= maxfn:
            imsl.error(4)
            break
        if abs(e) < tol or not (abs(fa) > abs(fb)):
            e = rm
            d = rm
        else:
            s = fb / fa
            if c == a:
                p = s * cb
                q = 1.0 - s
            else:
                q = fa / fc
                r = fb / fc
                p = s * (cb * q * (q - r) - (b - a) * (r - 1.0))
                q = (q - 1.0) * (r - 1.0) * (s - 1.0)
            if p > 0.0:
                q = -q
            if p < 0.0:
                p = -p
            eold = e
            e = d
            if p + p < rm * 3.0 * q and p + p < abs(eold * q):
                d = p / q
            else:
                e = rm
                d = rm
        fa = fb
        a = b
        half = tol * 0.5
        if abs(d) > half:
            b = d + b
        else:
            b = (abs(half) if rm >= 0.0 else -abs(half)) + b
        fb = f(b)
        ic += 1
        if not (fb * fc <= 0.0):
            c, fc = a, fa
            d = b - c
            e = d
    a = c
    imsl.pop()
    return a, b, ic


class _Muller:
    """Static (SAVEd) state of DZREAL: f1, f2, f3 and lambda."""

    f1 = f2 = f3 = lam = 0.0


def _dzreal(imsl: _Imsl, f, errabs, errrel, eps, eta, nroot, itmax, xguess):
    """IMSL DZREAL (Muller's method with deflation), code at 0x4096c0."""
    imsl.push()
    st = _Muller
    x = list(xguess[:nroot])
    info = [0] * nroot
    xa, xb, xc, h = -1.0, 1.0, 0.0, 0.0
    for L in range(nroot):
        x0 = x[L]
        if x0 != 0.0:
            xc = x0
            xa = x0 * 0.9
            xb = x0 * 1.1
        X = xa
        i = 1
        converged = False
        while i < itmax:
            fx = f(X)
            fxd = fx
            too_close = False
            for j in range(L):
                dlt = X - x[j]
                if abs(dlt) < eps:
                    too_close = True
                    break
                fxd = fxd / dlt
            if too_close:
                X = X + eta
                i += 1 - 1  # IMSL decrements then increments the counter
                continue
            if abs(fx) < errabs and abs(fxd) < errabs:
                converged = True
                break
            if i == 1:
                st.f1 = fxd
                X = xb
            elif i == 2:
                st.f2 = fxd
                X = xc
            else:
                if i == 3:
                    st.f3 = fxd
                    lam = -0.5
                    h = -1.0 if x0 == 0.0 else -(x0 * 0.1)
                elif not (abs(fxd) < abs(st.f3 * 10.0)):
                    st.lam = st.lam * 0.5
                    h = h * 0.5
                    X = X - h
                    i += 1
                    continue
                else:
                    st.f1, st.f2, st.f3 = st.f2, st.f3, fxd
                    lam = st.lam
                dl = lam + 1.0
                c1 = lam * lam * st.f1 - dl * dl * st.f2
                bq = (dl + lam) * st.f3 + c1
                aq = st.f1 * lam - st.f2 * dl + st.f3
                four_ac = aq * (st.f3 * 4.0 * lam * dl)
                disc = bq * bq - four_ac
                sq = _sqrt(disc) if disc > 0.0 else 0.0
                bp, bm = bq + sq, bq - sq
                den = bp if abs(bp) > abs(bm) else bm
                if den == 0.0:
                    den = 1.0
                st.lam = -((st.f3 + st.f3) * dl / den)
                h = h * st.lam
                X = X + h
                if abs(h) < abs(X) * errrel:
                    converged = True
                    break
            i += 1
        x[L] = X
        if converged:
            info[L] = i
        else:
            info[L] = itmax + 1
            imsl.error(3)
    imsl.pop()
    return x, info


# ----------------------------------------------------------------- the model
@dataclass
class LegacyInputs:
    rho_l: float
    mu_l: float
    sigma: float
    rho_g: float
    mu_g: float
    D: float
    theta: float          # radians
    eps: float            # roughness as stored by the main program (see run_mode*)
    interface: int = 1    # 1 smooth, 2 wavy (interfacial friction)
    ifric: int = 0        # derived: 1 smooth pipe, 2 rough (Moody)
    maxfn: int = 100
    errabs: float = 1e-6
    errrel: float = 1e-6

    def __post_init__(self):
        if not self.ifric:
            self.ifric = 2 if self.eps > 1e-12 else 1


@dataclass
class FlowpatLegacy:
    """Module GAS_LIQ_FLOW_PATT with its module-level state."""

    p: LegacyInputs
    imsl: _Imsl = field(default_factory=_Imsl)

    # ------------------------------------------------------------- GENERIC
    @staticmethod
    def friction(itype: int, re: float, eps: float = 0.0) -> float:
        """GENERIC_mp_FRICTION (0x408e08): Fanning friction factor."""
        if itype == 0:
            return 0.0142
        if itype == 1:
            if re < RE_TRANS:
                c, n = 16.0, -1.0
            else:
                c, n = 0.046, -0.2
            return _pow(re, n) * c
        if re < 2000.0:
            return 16.0 / re
        moody = (_pow(1000000.0 / re + eps * 20000.0, 0.3333333333333333) + 1.0) * 0.001375
        if re > 4000.0:
            return moody
        return (4000.0 - re) * (16.0 / re) / 2000.0 + (re - 2000.0) * moody / 2000.0

    # ------------------------------------------------------------- stratified
    def cme2f(self, h, vsl, vsg):
        """CME2F (0x408a80): Taitel-Dukler combined momentum equation * D."""
        p = self.p
        x = h * 2.0 - 1.0
        if x * x > 1.0:
            return 1000.0
        s = _sqrt(1.0 - x * x)
        ac = _acos(x)
        sl = PI - ac
        ag = (ac - x * s) * 0.25
        al = QUARTER_PI - ag
        dl = p.D * 4.0 * al / sl
        dg = p.D * 4.0 * ag / (ac + s)
        vl = QUARTER_PI * vsl / al
        vg = QUARTER_PI * vsg / ag
        rel = vl * dl * p.rho_l / p.mu_l
        reg = vg * dg * p.rho_g / p.mu_g
        fg = self.friction(p.ifric, reg, p.eps)
        fl = self.friction(p.ifric, rel, p.eps)
        fi = fg if p.interface == 1 else self.friction(0, 0.0)
        twg = fg * 0.5 * vg * vg * p.rho_g
        twl = fl * 0.5 * vl * vl * p.rho_l
        ti = abs(vg - vl) * (vg - vl) * fi * 0.5 * p.rho_g
        grav = math.sin(p.theta) * ((p.rho_l - p.rho_g) * G) * p.D
        return twg * ac / ag - twl * sl / al + (1.0 / ag + 1.0 / al) * ti * s - grav

    def hl_level2(self, vsl, vsg):
        """HL_LEVEL2 (0x40816e): dimensionless liquid level hL/D. Returns (hl, ierr)."""
        p, imsl = self.p, self.imsl
        f = lambda h: self.cme2f(h, vsl, vsg)  # noqa: E731
        _, b, nf = _dzbren(imsl, f, p.errabs, p.errrel, 1e-06, 0.999, p.maxfn)
        et = imsl.n1rty(1)
        fail = et in (4, 5)
        hl = b
        if not fail and nf > p.maxfn:  # unreachable in practice
            return -0.99, 3 if (nf == 2 or nf <= p.maxfn) else et
        reg = p.D * vsg * p.rho_g / p.mu_g
        n, c = (1.0, 1.0) if reg < RE_TRANS else (N_02, C_0046)
        dpdl = _pow(reg, -n) * (c * 2.0 / p.D) * p.rho_g * vsg * vsg
        y = math.sin(p.theta) * ((p.rho_l - p.rho_g) * G) / dpdl
        if 0.0 < y < 2000000000000.0:
            dh = hl / 10.0
            h1 = 1e-09
            h2 = h1 + dh
            f1, f2 = f(h1), f(h2)
            while h2 < hl and not (f1 * f2 <= 0.0):
                h1 = h2
                h2 = h1 + dh
                f1, f2 = f(h1), f(h2)
            if h2 < hl:
                _, b, nf = _dzbren(imsl, f, p.errabs, p.errrel, h1, h2, p.maxfn)
                et = imsl.n1rty(1)
                if et in (4, 5) or nf < p.maxfn:
                    hl = b
        return hl, 0

    def hl_level(self, vsl, vsg):
        """HL_LEVEL (0x408117)."""
        return self.hl_level2(vsl, vsg)

    @staticmethod
    def _geometry(h):
        x = h * 2.0 - 1.0
        t = _sqrt(1.0 - x * x) * x
        ag = (_acos(x) - t) * 0.25
        al = QUARTER_PI - ag
        si = _sqrt(1.0 - x * x)
        return ag, al, si

    def strat_cond(self, vsl, vsg):
        """STRAT_COND (0x407e4c): Taitel-Dukler K-H criterion. (val, istrat, hl, ierr)."""
        p = self.p
        hl, ierr = self.hl_level(vsl, vsg)
        val = NAN
        istrat = False
        if ierr != 0:
            val = -999.0  # original falls through and recomputes val
        if not hl > 0.0:
            hl = 1e-06
        if not hl < 1.0:
            hl = 0.999999
        ag, al, si = self._geometry(hl)
        if p.theta == -PI:
            return -999.0, False, hl, ierr
        den = _sqrt(math.cos(p.theta) * (p.D * G))
        fr = _sqrt(p.rho_g / (p.rho_l - p.rho_g)) * vsg / den
        ug = QUARTER_PI / ag
        val = 1.0 - fr * fr * ug * ug * si / ((1.0 - hl) * (1.0 - hl)) / ag
        istrat = val > 0.0
        return val, istrat, hl, ierr

    def strat_cond_m2(self, vsl, vsg):
        """STRAT_COND_M2 (0x407bcb): Barnea (1987) downward criterion."""
        p = self.p
        hl, ierr = self.hl_level(vsl, vsg)
        if ierr != 0:
            return -999.0, False, hl, ierr
        if not hl > 0.0:
            hl = 1e-12
        if not hl < 1.0:
            hl = 0.999999999999
        ag, al, si = self._geometry(hl)
        holdup = al / QUARTER_PI
        if p.theta == PI:
            return -999.0, False, hl, ierr
        vl = vsl / holdup
        rel = vl * p.rho_l * p.D / p.mu_l
        fl = self.friction(1, rel)
        val = math.cos(p.theta) * ((1.0 - hl) * p.D * G) / fl - vl * vl
        return val, val > 0.0, hl, ierr

    def wavy_cond(self, vsl, vsg, itype):
        """WAVY_COND (0x404fce): 0 = Taitel-Dukler sheltering, 1 = Froude (downward)."""
        p = self.p
        hl, ierr = self.hl_level(vsl, vsg)
        if ierr != 0:
            return -999.0, False, hl, ierr
        if not hl > 0.0:
            hl = 1e-12
        if not hl < 1.0:
            hl = 0.999999999999
        ag, al, si = self._geometry(hl)
        vl = vsl / (al / QUARTER_PI)
        vg = vsg / (ag / QUARTER_PI)
        if itype == 0:
            t = math.cos(p.theta) * ((p.rho_l - p.rho_g) * p.mu_l * 4.0 * G)
            t = t / (SHELTER * p.rho_l * p.rho_g * vl)
            val = _sqrt(t) - vg
        else:
            val = 1.5 - vl / _sqrt(p.D * G * hl)
        return val, not (val >= 0.0), hl, ierr

    # ------------------------------------------------------------- annular
    def xlockhart(self, vsl, vsg):
        """XLOCKHART (0x406e1a): returns X^2 = (dp/dx)_SL / (dp/dx)_SG."""
        p = self.p
        rel = p.rho_l * vsl * p.D / p.mu_l
        reg = p.rho_g * vsg * p.D / p.mu_g
        fl = self.friction(1, rel)
        fg = self.friction(1, reg)
        dl = 2.0 / p.D * fl * p.rho_l * vsl * vsl
        dg = 2.0 / p.D * fg * p.rho_g * vsg * vsg
        return dl / dg

    def ylockhart(self, vsg):
        """YLOCKHART (0x406d6b): Y = (rhoL-rhoG) g sin(theta) / (dp/dx)_SG."""
        p = self.p
        reg = p.rho_g * vsg * p.D / p.mu_g
        fg = self.friction(1, reg)
        dg = 2.0 / p.D * fg * p.rho_g * vsg * vsg
        return math.sin(p.theta) * ((p.rho_l - p.rho_g) * G) / dg

    def anncmf(self, vsl, vsg, h):
        """ANNCMF (0x406cb8): Barnea annular film momentum balance."""
        X = self.xlockhart(vsl, vsg)
        Y = self.ylockhart(vsg)
        phi = (h * 75.0 + 1.0) / (_pow(1.0 - h, 2.5) * h)
        return phi - 1.0 / _powi(h, 3) * X - Y

    def hl_ann(self, vsl, vsg):
        """HL_ANN (0x406b94): film holdup from ANNCMF = 0. (hl, ierr)."""
        p, imsl = self.p, self.imsl
        _, b, nf = _dzbren(imsl, lambda h: self.anncmf(vsl, vsg, h), p.errabs, p.errrel,
                           1e-05, 0.9999, p.maxfn)
        et = imsl.n1rty(1)
        if et in (4, 5) or nf > p.maxfn:
            return -999.0, 3 if (nf == 2 or nf <= p.maxfn) else et
        return b, 0

    def ann_cond(self, vsl, vsg, itype):
        """ANN_COND (0x406a42): 1 = bridging (HL<=0.24), 2 = film stability."""
        hl, ierr = self.hl_ann(vsl, vsg)
        if ierr != 0:
            hl = vsl / (vsl + vsg)
        if itype == 2:
            X = self.xlockhart(vsl, vsg)
            Y = self.ylockhart(vsg)
            c = (2.0 - hl * 1.5) / (_powi(hl, 3) * (1.0 - hl * 1.5))
            val = Y - c * X
        else:
            val = hl - 0.24
        return val, val <= 0.0, ierr

    def ann_tran_vsl(self, vsg):
        """ANN_TRAN_VSL (0x406320): closed-form annular boundary vsl(vsg)."""
        p = self.p
        H = HL_BRIDGE
        phi = (H * 75.0 + 1.0) / (_pow(1.0 - H, 2.5) * H)
        reg = p.rho_g * vsg * p.D / p.mu_g
        fg = self.friction(1, reg)
        dpg = 2.0 / p.D * fg * p.rho_g * vsg * vsg
        drive = dpg * phi - math.sin(p.theta) * ((p.rho_l - p.rho_g) * G)
        vsl = abs(_powi(H, 3) * (p.D * p.D) * 0.03125 / p.mu_l * drive)
        rel = vsl * p.rho_l * p.D / p.mu_l
        if rel <= RE_TRANS:
            return vsl, 0
        t = _powi(H, 3) * drive
        den = _pow(p.mu_l, 0.2) * (_pow(p.rho_l, 0.8) * 0.092)
        t = _pow(p.D, 1.2) * t / den
        return _pow(abs(t), EXP_5_9), 0

    def ann_tran_vsg(self, vsl):
        """ANN_TRAN_VSG (0x406680): annular boundary vsg(vsl) for upward flow."""
        p, imsl = self.p, self.imsl
        ierr = 0
        flag = False
        _, b, nf = _dzbren(imsl, lambda v: self.anncmf(vsl, v, 0.24), p.errabs, p.errrel,
                           0.01, 100.0, p.maxfn)
        et = imsl.n1rty(1)
        if not (et in (4, 5)) and not nf > p.maxfn:
            res = vsgc = b
        else:
            res = -999.0
            if nf == 2 or nf <= p.maxfn:
                ierr = 3
            vsgc = 1e-10
            flag = True
        H = 0.24
        phi = (H * 75.0 + 1.0) / (_pow(1.0 - H, 2.5) * H)
        c = (2.0 - H * 1.5) / _powi(H, 3) / (1.0 - H * 1.5)
        xc = phi / (1.0 / _powi(H, 3) + c)
        X = self.xlockhart(vsl, vsgc)
        Y = self.ylockhart(vsgc)
        if flag or (X < xc and Y > 0.0):
            _, b, nf = _dzbren(imsl, lambda v: self.ann_cond(vsl, v, 2)[0], p.errabs, p.errrel,
                               0.01, 110.0, p.maxfn)
            et = imsl.n1rty(1)
            if not (et in (4, 5)) and not nf > p.maxfn:
                res = b  # NOTE: ierr from the first solve is not reset
            else:
                res = -999.0
                ierr = 3 if (nf == 2 or nf <= p.maxfn) else et
        return res, ierr

    def intp_ann_st(self):
        """INTP_ANN_ST (0x406054): intersection of annular and stratified boundaries."""
        p, imsl = self.p, self.imsl
        ierr = 0

        def fip(vsg, cond):
            vsl, e = self.ann_tran_vsl(vsg)
            if e != 0:
                return -999.0
            val, _, _, e2 = cond(vsl, vsg)
            return -999.0 if e2 != 0 else val

        _, b, nf = _dzbren(imsl, lambda v: fip(v, self.strat_cond), p.errabs, p.errrel,
                           0.001, 110.0, p.maxfn)
        et = imsl.n1rty(1)
        if et in (4, 5) or nf > p.maxfn:
            return -999.0, -999.0, ierr  # NOTE: ierr stays 0
        vsg_i = b
        vsl_i, ierr = self.ann_tran_vsl(vsg_i)
        if ierr != 0:
            return -999.0, -999.0, ierr
        if not p.theta >= MINUS_70_DEG:
            _, b, nf = _dzbren(imsl, lambda v: fip(v, self.strat_cond_m2), p.errabs, p.errrel,
                               0.01, 110.0, p.maxfn)
            et = imsl.n1rty(1)
            if not (et in (4, 5)) and not nf > p.maxfn:
                vsg2 = b
                vsl2, ierr = self.ann_tran_vsl(vsg_i)  # NOTE: original uses the 1st root
                if ierr != 0:
                    vsl2 = vsg2 = -999.0
                    ierr = 3 if (nf == 2 or nf <= p.maxfn) else et
            else:
                vsl2 = vsg2 = -999.0
                ierr = et
            if vsl2 < vsl_i:
                vsl_i, vsg_i = vsl2, vsg2
        return vsl_i, vsg_i, ierr

    # ------------------------------------------------------------- dispersed bubble
    def _mixture_friction(self, vsl, vsg):
        p = self.p
        a = vsg / (vsl + vsg)
        rm = a * p.rho_g + (1.0 - a) * p.rho_l
        mm = a * p.mu_g + (1.0 - a) * p.mu_l
        re = (vsl + vsg) * p.D * rm / mm
        fm = self.friction(1, re) if p.eps == 0.0 else self.friction(2, re, p.eps)
        return a, fm

    def dcrit(self, vsl, vsg, itype):
        """DCRIT (0x4040de): 0 = d_CB (Barnea), 1 = d_CD (Brodkey), else min."""
        p = self.p
        dr = abs(p.rho_l - p.rho_g)
        _, fm = self._mixture_friction(vsl, vsg)
        ct = math.cos(p.theta) + 1e-12
        vm = vsl + vsg
        dcb = fm * 0.375 * p.rho_l / dr * vm * vm / G / ct
        dcd = _sqrt(p.sigma * 0.4 / dr / G) * 2.0
        if itype == 0:
            return dcb
        if itype == 1:
            return dcd
        return dcb if dcb <= dcd else dcd

    def dmax(self, vsl, vsg):
        """DMAX (0x4042f2): Hinze/Barnea maximum stable bubble diameter."""
        p = self.p
        a, fm = self._mixture_friction(vsl, vsg)
        e = _powi(vsl + vsg, 3) * (fm * 2.0) / p.D
        c = _pow(p.sigma / p.rho_l, 0.6) * (_sqrt(a) * 4.15 + 0.725)
        return c / _pow(e, 0.4)

    def bd_vsl(self, vsg):
        """BD_VSL (0x404543): vsl on the dmax = dcrit boundary."""
        p, imsl = self.p, self.imsl
        ierr = 0
        res = NAN
        fcb = lambda v: (self.dmax(v, vsg) - self.dcrit(v, vsg, 0)) * 2000.0  # noqa: E731
        _, b, nf = _dzbren(imsl, fcb, p.errabs, p.errrel, 0.1, 15.0, p.maxfn)
        et = imsl.n1rty(1)
        if not (et in (4, 5)) and not nf > p.maxfn:
            res = b
            dcd = self.dcrit(res, vsg, 1)
            dcb = self.dcrit(res, vsg, 0)
        else:
            dcd, dcb = 1.0, 2.0
        if dcd < dcb:
            fcd = lambda v: (self.dmax(v, vsg) - self.dcrit(v, vsg, 1)) * 2000.0  # noqa: E731
            _, b, nf = _dzbren(imsl, fcd, p.errabs, p.errrel, 0.1, 15.0, p.maxfn)
            et = imsl.n1rty(1)
            if not (et in (4, 5)) and not nf > p.maxfn:
                res = b
            else:
                res = -999.0
                ierr = 3 if (nf == 2 or nf <= p.maxfn) else et
        return res, ierr

    def _u_inf(self):
        p = self.p
        return _pow((p.rho_l - p.rho_g) * G * p.sigma / (p.rho_l * p.rho_l), 0.25)

    def db_bb_intp(self):
        """DB_BB_INTP (0x403815): intersection of DB and bubble boundaries."""
        p, imsl = self.p, self.imsl
        u115 = self._u_inf() * 1.15  # REAL*8 here, REAL*4 1.15 elsewhere

        def f(vsg):
            vsl = vsg * 3.0 - u115
            return self.dmax(vsl, vsg) - self.dcrit(vsl, vsg, 1)

        f(0.5)
        f(15.0)
        _, b, nf = _dzbren(imsl, f, p.errabs, p.errrel, 0.5, 15.0, p.maxfn)
        et = imsl.n1rty(1)
        if not (et in (4, 5)) and not nf > p.maxfn:
            return b * 3.0 - u115, b, 0
        return -999.0, -999.0, 3 if (nf == 2 or not nf < p.maxfn) else et

    # ------------------------------------------------------------- 1-D boundary solvers
    def _status_after(self, nf, ok_when_lt):
        et = self.imsl.n1rty(1)
        ok = not (et in (4, 5)) and (nf < self.p.maxfn if ok_when_lt else not nf > self.p.maxfn)
        return ok, et

    def strat_tran_vsl(self, vsg):
        """STRAT_TRAN_VSL (0x40793b)."""
        p, imsl = self.p, self.imsl
        ierr = 0
        _, b, nf = _dzbren(imsl, lambda v: self.strat_cond(v, vsg)[0], p.errabs, p.errrel,
                           0.0008, 40.0, p.maxfn)
        ok, et = self._status_after(nf, True)
        if not ok:
            return -999.0, 3 if (nf == 2 or nf <= p.maxfn) else et
        res = b
        if not p.theta > MINUS_70_DEG:
            f3 = lambda v: self.strat_cond_m2(v, vsg)[0]  # noqa: E731
            if f3(res) < 0.0:
                _, b, nf = _dzbren(imsl, f3, p.errabs, p.errrel, 0.001, 20.0, p.maxfn)
                ok, et = self._status_after(nf, True)
                if ok:
                    res, ierr = b, 0
                else:
                    res = -999.0
                    ierr = 3 if (nf == 2 or nf <= p.maxfn) else et
        return res, ierr

    def wavy_tran_vsl(self, vsg):
        """WAVY_TRAN_VSL (0x404d3e)."""
        p, imsl = self.p, self.imsl
        ierr = 0
        _, b, nf = _dzbren(imsl, lambda v: self.wavy_cond(v, vsg, 0)[0], p.errabs, p.errrel,
                           0.0001, 20.0, p.maxfn)
        ok, et = self._status_after(nf, True)
        if not ok:
            return -999.0, 3 if (nf == 2 or nf <= p.maxfn) else et
        res = b
        if not p.theta >= 0.0:
            f3 = lambda v: self.wavy_cond(v, vsg, 1)[0]  # noqa: E731
            if f3(res) < 0.0:
                _, b, nf = _dzbren(imsl, f3, p.errabs, p.errrel, 0.0001, 20.0, p.maxfn)
                ok, et = self._status_after(nf, True)
                if ok:
                    res, ierr = b, 0
                else:
                    res = -999.0
                    ierr = 3 if (nf == 2 or nf <= p.maxfn) else et
        return res, ierr

    # ------------------------------------------------------------- map builders
    # TL is indexed TL[row, col] with 1-based Fortran indices mapped to 0-based arrays.
    @staticmethod
    def _grid_next(k, j, npd, ndec, a2):
        return (float(k) / float(npd)) * _pow(10.0, _log10(a2) + (float(j) - float(ndec)))

    def strat_tran(self, a1, a2, npd, ndec, TL, IFP):
        """STRAT_TRAN (0x406ff8): columns 1-2."""
        p = self.p

        def bd_st(vsl, vsg):
            if vsg / (vsl + vsg) > 0.52:
                return True
            return self.dmax(vsl, vsg) - self.dcrit(vsl, vsg, 2) > 0.0

        if p.theta > 0.0:
            fsc = lambda v: self.strat_cond(0.001, v)[0] / 5.0  # noqa: E731
            fsc(10.0)
            fsc(60.0)
            itmax = 500
            roots, info = _dzreal(self.imsl, fsc, 0.001, 0.001, 0.001, 0.001, 2, itmax, [10.0, 60.0])
            self.imsl.n1rty(1)
            ok = [roots[i] > 0.0 and info[i] < itmax for i in range(2)]
            count = float(sum(ok))
            if count == 0.0:
                return a1, a2
            if count > 1.0:
                a1, a2 = roots[0], roots[1]
            if a1 > a2:
                a1, a2 = a2, a1
        done = False
        x = a1
        for j in range(1, ndec + 1):
            for k in range(npd // 10 + 1, npd + 1):
                if x < a1:
                    continue
                idx = npd * (j - 1) + k - 1
                vsl, ierr = self.strat_tran_vsl(x)
                if ierr == 0 and not vsl < 0.0:
                    if bd_st(vsl, x):
                        TL[idx, 0] = x
                        TL[idx, 1] = vsl
                        IFP[idx, 0] = 0
                elif 0.001 < vsl < 100.0:
                    IFP[idx, 0] = ierr
                    TL[idx, 0] = x
                x = self._grid_next(k, j, npd, ndec, a2) + a1
                if done:
                    break
                if x > a2:
                    x = a2
                    done = True
        return a1, a2

    def ann_tran_u_vsg(self, a1, a2, npd, ndec, TL, IFP):
        """ANN_TRAN_U_VSG (0x405271): columns 3-4, sweep in vsg (theta <= 0)."""
        x = a1
        prev = -999.0
        for j in range(1, ndec + 1):
            for k in range(npd // 10 + 1, npd + 1):
                if not x < a1:
                    idx = npd * (j - 1) + k - 1
                    vsl, ierr = self.ann_tran_vsl(x)
                    if ierr == 0 and vsl > 0.0:
                        TL[idx, 2] = x
                        TL[idx, 3] = vsl
                        IFP[idx, 1] = 0
                        prev = vsl
                    else:
                        if prev > 95.0:
                            return
                        IFP[idx, 1] = ierr
                        TL[idx, 2] = x
                x = self._grid_next(k, j, npd, ndec, a2)
                if x > a2:
                    return

    def ann_tran_u_vsl(self, a1, a2, npd, ndec, TL, IFP):
        """ANN_TRAN_U_VSL (0x405771): columns 3-4, sweep in vsl (theta > 0)."""
        x = a1
        prev = -999.0
        n = npd * ndec
        for j in range(1, ndec + 1):
            for k in range(npd // 10 + 1, npd + 1):
                if x < a1:
                    continue
                idx = npd * (j - 1) + k - 1
                vsg, ierr = self.ann_tran_vsg(x)
                if ierr == 0:
                    TL[idx, 2] = vsg
                    TL[idx, 3] = x
                    IFP[idx, 1] = 0
                    prev = vsg
                elif not prev >= 95.0:
                    IFP[idx, 1] = ierr
                    TL[idx, 3] = x
                x = self._grid_next(k, j, npd, ndec, a2)
                if prev > 95.0 or not x < a2:
                    for m in range(2, n + 1):
                        if IFP[m - 1, 1] == 0:
                            TL[m - 2, 2] = TL[m - 1, 2]
                            TL[m - 2, 3] = 0.001
                            IFP[m - 2, 1] = 0
                            return

    def db_tran(self, a1, a2, npd, ndec, TL, IFP):
        """DB_TRAN (0x403a4e): columns 7-8."""
        x = a1
        for j in range(1, ndec + 1):
            for k in range(npd // 10 + 1, npd + 1):
                idx = npd * (j - 1) + k - 1
                vsl52 = x / 0.52 - x
                if self.dmax(vsl52, x) - self.dcrit(vsl52, x, 2) > 0.0:
                    vsl, ierr = self.bd_vsl(x)
                    if ierr == 0 and not vsl < 0.0:
                        TL[idx, 6] = x
                        TL[idx, 7] = vsl
                        IFP[idx, 3] = 0
                    else:
                        TL[idx, 6] = x
                        IFP[idx, 3] = ierr
                else:
                    TL[idx, 6] = x
                    TL[idx, 7] = vsl52
                    IFP[idx, 3] = 0
                x = self._grid_next(k, j, npd, ndec, a2)
                if x > a2:
                    return

    def bubble_tran(self, a1, a2, npd, ndec, TL, IFP):
        """BUBBLE_TRAN (0x40322c): columns 9-10, sweep in vsl."""
        done = False
        x = a1
        for j in range(1, ndec + 1):
            for k in range(npd // 10 + 1, npd + 1):
                idx = npd * (j - 1) + k - 1
                vsg_b = (self._u_inf() * C_115 + x) * 0.3
                vl, vg = x * 0.99, vsg_b * 0.99
                if not (self.dmax(vl, vg) - self.dcrit(vl, vg, 2) < 0.0):
                    TL[idx, 8] = vsg_b
                    TL[idx, 9] = x
                    IFP[idx, 4] = 0
                else:
                    TL[idx, 9] = x
                    IFP[idx, 4] = 3
                x = self._grid_next(k, j, npd, ndec, a2)
                if done:
                    return
                if x > a2:
                    done = True
                    x = a2

    def wavy_tran(self, a1, a2, npd, ndec, TL, IFP):
        """WAVY_TRAN (0x4047a6): columns 5-6."""
        p = self.p
        x = 0.1 if p.theta > 0.0 else a1
        for j in range(1, ndec + 1):
            for k in range(npd // 10 + 1, npd + 1):
                idx = npd * (j - 1) + k - 1
                vsl, ierr = self.wavy_tran_vsl(x)
                if ierr == 0 and not vsl < 0.0:
                    _, istrat, _, ierr = self.strat_cond(vsl, x)
                    if not p.theta >= MINUS_70_DEG and istrat and ierr == 0:
                        _, istrat, _, ierr = self.strat_cond_m2(vsl, x)
                    if istrat and ierr == 0:
                        TL[idx, 4] = x
                        TL[idx, 5] = vsl
                        IFP[idx, 2] = 0
                if p.theta > 0.0:
                    if x == 1.0:
                        x = 1.0 / float(npd) + x
                    else:
                        x = _powi(10.0, j - 1) / float(npd) + x
                else:
                    x = self._grid_next(k, j, npd, ndec, a2)
                if x > a2:
                    return

    # ------------------------------------------------------------- drivers
    def gl_fp_tl(self, npd=40, ndec=5, ntr=6):
        """GL_FP_TL (0x401e60): transition lines. Returns (TL[npd*ndec, 2*ntr], IFP)."""
        p = self.p
        n = npd * ndec
        TL = np.full((n, 2 * ntr), -999.0)
        IFP = np.full((n, ntr), 6, dtype=int)
        top = _powi(10.0, ndec) * 0.001
        if p.theta > 0.0:
            self.ann_tran_u_vsl(0.001, top, npd, ndec, TL, IFP)
            if not p.theta > PLUS_5_DEG:
                self.strat_tran(0.001, top, npd, ndec, TL, IFP)
        else:
            vsl_i, vsg_i, ierr = self.intp_ann_st()
            start = vsg_i if ierr == 0 else 0.001
            self.ann_tran_u_vsg(start, top, npd, ndec, TL, IFP)
            self.strat_tran(0.001, top, npd, ndec, TL, IFP)
        a1, a2 = 0.001, top
        self.db_tran(a1, a2, npd, ndec, TL, IFP)
        nb = _pow(p.rho_l * p.D * p.rho_l * p.D * G / ((p.rho_l - p.rho_g) * p.sigma), 0.25)
        if nb > 4.36 and p.theta >= PLUS_60_DEG:
            vsl_i, vsg_i, ierr = self.db_bb_intp()
            if ierr != 0:
                vsl_i = _powi(10.0, ndec) * 0.001
            a2 = vsg_i
            self.bubble_tran(0.001, vsl_i, npd, ndec, TL, IFP)
        if p.theta < PLUS_7_DEG:
            self.wavy_tran(a1, a2, npd, ndec, TL, IFP)
        return TL, IFP

    def gl_fp_pred(self, vsl, vsg):
        """GL_FP_PRED (0x402317): returns (pattern, ierr).

        Patterns: 0 error, 1 stratified smooth, 2 stratified wavy, 3 annular,
        4 dispersed bubble, 5 bubbly, 6 slug/intermittent.
        """
        p = self.p
        if p.theta <= PLUS_5_DEG:
            _, ierr = self.hl_level(vsl, vsg)
            if ierr:
                return 0, ierr
            _, istrat, _, ierr = self.strat_cond(vsl, vsg)
            if ierr:
                return 0, ierr
            if istrat and not p.theta > MINUS_70_DEG:
                _, istrat, _, ierr = self.strat_cond_m2(vsl, vsg)
                if ierr:
                    return 0, ierr
            if istrat:
                _, iwavy, _, ierr = self.wavy_cond(vsl, vsg, 1 if p.theta < 0.0 else 0)
                if ierr:
                    return 0, ierr
                return (2 if iwavy else 1), 0
        _, iann, ierr = self.ann_cond(vsl, vsg, 1)
        if ierr:
            return 0, ierr
        if iann:
            _, iann, ierr = self.ann_cond(vsl, vsg, 2)
            if ierr:
                return 0, ierr
            if iann:
                return 3, 0
        dcd = self.dcrit(vsl, vsg, 1)
        dcb = self.dcrit(vsl, vsg, 0)
        dm = self.dmax(vsl, vsg)
        if vsg / (vsl + vsg) < 0.52 and dm < dcd and dm < dcb:
            return 4, 0
        nb = _pow(p.rho_l * p.D * p.rho_l * p.D * G / ((p.rho_l - p.rho_g) * p.sigma), 0.25)
        if nb > 4.36 and p.theta >= PLUS_60_DEG:
            vsg_b = (self._u_inf() * C_115 + vsl) * 0.3
            if vsg < vsg_b:
                return 5, 0
        return 6, 0


# ----------------------------------------------------------------- main program
def run_mode1(rho_l, mu_l, sigma, rho_g, mu_g, D, theta_deg, roughness, interface):
    """Mode 1 of FLOWPAT: roughness is divided by D (relative roughness)."""
    inp = LegacyInputs(rho_l, mu_l, sigma, rho_g, mu_g, D, theta_deg * PI / 180.0,
                       roughness / D, interface=int(interface))
    return FlowpatLegacy(inp).gl_fp_tl()


def run_mode2(vsl, vsg, rho_l, mu_l, rho_g, mu_g, sigma, D, theta_deg, roughness):
    """Mode 2 of FLOWPAT: roughness is NOT divided by D and interface is forced to 2."""
    inp = LegacyInputs(rho_l, mu_l, sigma, rho_g, mu_g, D, theta_deg * PI / 180.0,
                       roughness, interface=2)
    return FlowpatLegacy(inp).gl_fp_pred(vsl, vsg)


def _read_tokens(path):
    with open(path) as f:
        return f.read().splitlines()


def main(workdir=".", precision=5):
    """Drop-in replacement for ``Flowpat.exe``: Input.txt -> Output.txt in *workdir*."""
    import os

    lines = _read_tokens(os.path.join(workdir, "Input.txt"))
    mode = int(lines[0].split()[0])
    out = []
    w = 15 + (precision - 5)
    fnum = lambda v: " " * 10 + f"{v:{w}.{precision}f}"  # noqa: E731
    if mode == 1:
        v = [float(lines[i].split()[0]) for i in range(1, 10)]
        TL, _ = run_mode1(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], int(v[8]))
        for row in TL:
            out.append("".join(fnum(x) for x in row[:11]))
    else:
        toks = " ".join(lines[1:]).split()
        for i in range(0, len(toks) - len(toks) % 10, 10):
            v = [float(t) for t in toks[i:i + 10]]
            fp, ierr = run_mode2(*v)
            v[8] = v[8] * PI / 180.0
            ints = "".join(" " * 10 + (str(n) if 0 <= n <= 9 else "*") for n in (fp, ierr))
            out.append("".join(fnum(x) for x in v) + ints)
    with open(os.path.join(workdir, "Output.txt"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    import sys

    main(*(sys.argv[1:2] or ["."]))
