"""Matplotlib rendering of :class:`flowpat.model.FlowPatternMap`."""

from __future__ import annotations

import numpy as np

from .model import FlowPattern

P = FlowPattern
_BLUE, _ORANGE, _AQUA, _GRAY = "#257de0", "#f47230", "#00b894", "#8a8a8a"
INK, INK_2, GRID = "#191919", "#666666", "#e7e7e7"

#: Region fills: one hue per family (stratified, annular, bubble) at two
#: strengths, neutral gray for intermittent. Identity is also carried by the
#: direct labels and outlines, never by color alone.
FILLS = {
    P.STRATIFIED_SMOOTH: (_BLUE, 0.16),
    P.STRATIFIED_WAVY: (_BLUE, 0.38),
    P.ANNULAR: (_ORANGE, 0.30),
    P.DISPERSED_BUBBLE: (_AQUA, 0.38),
    P.BUBBLY: (_AQUA, 0.16),
    P.INTERMITTENT: (_GRAY, 0.12),
    P.UNDETERMINED: ("#ffffff", 0.0),
}


def _rgba(color, alpha):
    from matplotlib.colors import to_rgba

    return to_rgba(color, alpha)


def _label_cell(mask: np.ndarray):
    """Grid cell deepest inside ``mask`` (repeated 4-neighbour erosion)."""
    core = mask.copy()
    while True:
        inner = core.copy()
        inner[1:, :] &= core[:-1, :]
        inner[:-1, :] &= core[1:, :]
        inner[:, 1:] &= core[:, :-1]
        inner[:, :-1] &= core[:, 1:]
        inner[0, :] = inner[-1, :] = inner[:, 0] = inner[:, -1] = False
        if not inner.any():
            break
        core = inner
    ii, jj = np.nonzero(core)
    k = np.argmin((ii - ii.mean()) ** 2 + (jj - jj.mean()) ** 2)
    return ii[k], jj[k]


def plot_map(fmap, ax=None, fill=True, outline=True, annotate=True, colors=None):
    """Draw regions, region outlines and direct labels on log-log axes."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 7.0))
    fills = {**FILLS, **(colors or {})}
    present = fmap.present()

    if fill:
        cmap = ListedColormap([_rgba(*fills[P(c)]) for c in range(len(P))])
        ax.pcolormesh(fmap.vsg, fmap.vsl, fmap.pattern, cmap=cmap,
                      norm=BoundaryNorm(np.arange(-0.5, len(P)), len(P)),
                      shading="nearest", rasterized=True, zorder=0)
    if outline:
        for lines in fmap.boundaries().values():
            for line in lines:
                ax.plot(line[:, 0], line[:, 1], color=INK, lw=1.1, solid_capstyle="round", zorder=2)
    if annotate:
        for p in present:
            if p == P.UNDETERMINED:
                continue
            i, j = _label_cell(fmap.pattern == p)
            ax.text(fmap.vsg[j], fmap.vsl[i], p.abbreviation, ha="center", va="center",
                    fontsize=12, fontweight="bold", color=INK, zorder=3)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(fmap.vsg[0], fmap.vsg[-1])
    ax.set_ylim(fmap.vsl[0], fmap.vsl[-1])
    ax.set_aspect("equal", adjustable="box")
    ax.set_facecolor("white")
    ax.grid(True, which="major", color=GRID, lw=0.6, zorder=1)
    ax.grid(False, which="minor")
    for s in ax.spines.values():
        s.set_color("#c2c2c2")
    ax.tick_params(colors=INK_2, which="both")
    ax.set_xlabel(r"$U_{SG}$ [m/s]", color=INK_2)
    ax.set_ylabel(r"$U_{SL}$ [m/s]", color=INK_2)

    pipe = fmap.model.pipe
    ax.set_title(f"D = {pipe.diameter:g} m, θ = {pipe.inclination_deg:g}°, k_s = {pipe.roughness:g} m",
                 color=INK, fontsize=11, loc="left")
    handles = [Patch(facecolor=_rgba(*fills[p]), edgecolor=INK, lw=0.8, label=f"{p.abbreviation}  {p.label}")
               for p in present if p != P.UNDETERMINED]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=3, frameon=False,
              labelcolor=INK_2, fontsize=9)
    return ax


def mark_point(ax, vsg, vsl, pattern: FlowPattern):
    """Mark an operating point and its predicted pattern."""
    ax.plot([vsg], [vsl], "o", ms=9, mfc=INK, mec="white", mew=2, zorder=4)
    return ax.annotate(f"{pattern.abbreviation} – {pattern.label}", (vsg, vsl), xytext=(8, 8),
                       textcoords="offset points", fontsize=11, color=INK, zorder=4,
                       bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#c2c2c2", lw=0.6))
