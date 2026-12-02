"""Vectorized bracketing root finders used by :mod:`flowpat.model`."""

from __future__ import annotations

import numpy as np

_EPS = np.finfo(float).eps


def chandrupatla(f, a, b, fa, fb, args=(), xtol=1e-14, rtol=2 * _EPS, maxiter=200):
    """Solve ``f(x, *args) = 0`` elementwise on brackets ``[a, b]`` (Chandrupatla 1997).

    ``a``, ``b``, ``fa``, ``fb`` and every array in ``args`` are 1-D with the
    same length. ``fa * fb <= 0`` is assumed. Elements are dropped from the
    iteration as soon as they converge, so ``f`` is always called on the
    still-active subset only.
    """
    n = a.shape[0]
    x = np.full(n, np.nan)
    zero_a, zero_b = fa == 0.0, fb == 0.0
    x[zero_b] = b[zero_b]
    x[zero_a] = a[zero_a]
    idx = np.nonzero(~(zero_a | zero_b))[0]
    # state (notation of the original paper): A newest point, B other end of the
    # bracket, C previous point
    B, A = a[idx], b[idx]
    FB, FA = fa[idx], fb[idx]
    C, FC = A.copy(), FA.copy()
    args = [arg[idx] for arg in args]
    t = np.full(idx.size, 0.5)
    with np.errstate(all="ignore"):
        for _ in range(maxiter):
            if idx.size == 0:
                break
            xt = A + t * (B - A)
            ft = f(xt, *args)
            same = np.sign(ft) == np.sign(FA)
            C = np.where(same, A, B)
            FC = np.where(same, FA, FB)
            B = np.where(same, B, A)
            FB = np.where(same, FB, FA)
            A, FA = xt, ft
            small = np.abs(FA) < np.abs(FB)
            xm = np.where(small, A, B)
            fm = np.where(small, FA, FB)
            tlim = (2.0 * rtol * np.abs(xm) + xtol) / np.abs(B - C)
            done = (fm == 0.0) | (tlim > 0.5) | ~np.isfinite(fm)
            if done.any():
                x[idx[done]] = xm[done]
                keep = ~done
                idx, A, B, C, FA, FB, FC, tlim = (v[keep] for v in (idx, A, B, C, FA, FB, FC, tlim))
                args = [arg[keep] for arg in args]
                if idx.size == 0:
                    break
            xi = (A - B) / (C - B)
            phi = (FA - FB) / (FC - FB)
            iqi = (phi**2 < xi) & ((1.0 - phi) ** 2 < 1.0 - xi)
            t_iqi = FA / (FB - FA) * FC / (FB - FC) + (C - A) / (B - A) * FA / (FC - FA) * FB / (FC - FB)
            t = np.clip(np.where(iqi, t_iqi, 0.5), tlim, 1.0 - tlim)
        else:
            x[idx] = np.where(np.abs(FA) < np.abs(FB), A, B)
    return x


def smallest_root(f, grid, args, chunk_elems=2_000_000):
    """Smallest root of ``f(x, *args)`` on ``[grid[0], grid[-1]]`` for each element.

    ``f`` must broadcast: it is first evaluated on ``grid[:, None]`` against
    ``arg[None, :]`` to find the first sign change, which is then refined with
    :func:`chandrupatla`. Elements without a sign change on the grid get NaN.
    Two roots closer than one grid cell are not resolved (they cancel), which
    only matters right at a fold where both roots disappear together.
    """
    args = [np.asarray(arg, dtype=float).ravel() for arg in args]
    n = args[0].size
    k = grid.size
    lo, hi = np.full(n, np.nan), np.full(n, np.nan)
    flo, fhi = np.full(n, np.nan), np.full(n, np.nan)
    step = max(1, chunk_elems // k)
    g = grid[:, None]
    with np.errstate(all="ignore"):
        for s in range(0, n, step):
            e = min(n, s + step)
            F = f(g, *(arg[None, s:e] for arg in args))
            change = (np.sign(F[:-1]) * np.sign(F[1:]) <= 0.0) & np.isfinite(F[:-1]) & np.isfinite(F[1:])
            has = change.any(axis=0)
            first = np.argmax(change, axis=0)
            cols = np.arange(e - s)
            lo[s:e] = np.where(has, grid[first], np.nan)
            hi[s:e] = np.where(has, grid[np.minimum(first + 1, k - 1)], np.nan)
            flo[s:e] = np.where(has, F[first, cols], np.nan)
            fhi[s:e] = np.where(has, F[np.minimum(first + 1, k - 1), cols], np.nan)
    root = np.full(n, np.nan)
    ok = np.isfinite(lo)
    if ok.any():
        root[ok] = chandrupatla(f, lo[ok], hi[ok], flo[ok], fhi[ok], [arg[ok] for arg in args])
    return root
