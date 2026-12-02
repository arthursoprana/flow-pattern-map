"""Randomized differential test of flowpat.legacy against Flowpat.exe (Windows only).

usage: python tools/difftest.py EXE WORKDIR [N_CASES] [SEED]

EXE should be the F25.15 copy made by tools/patch_exe_precision.py so that
mode-1 transition lines can be compared to ~1e-9. Both modes are exercised;
mismatches are written to WORKDIR/difftest_<seed>.json.
"""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from flowpat import legacy  # noqa: E402

KEYS = ("rho_l", "mu_l", "sigma", "rho_g", "mu_g", "D", "theta", "ks")
THETAS = [0.0, 0.5, 1.0, 5.0, 6.0, -1.0, -5.0, -10.0, -30.0, -45.0, -69.0, -70.0, -71.0, -80.0,
          -89.5, -90.0, 10.0, 30.0, 45.0, 59.0, 60.0, 70.0, 80.0, 89.5, 90.0]


def run_exe(exe, work, lines):
    # every READ in FLOWPATN is "READ(3,*) value, comment": each line needs a comment token
    Path(work, "Input.txt").write_text("\n".join(lines) + "\n")
    subprocess.run([exe], cwd=work, check=True, capture_output=True, timeout=120)
    return Path(work, "Output.txt").read_text().splitlines()


def main(exe, work, n=50, seed=1):
    os.makedirs(work, exist_ok=True)
    rng = np.random.default_rng(seed)
    logu = lambda a, b: float(10 ** rng.uniform(np.log10(a), np.log10(b)))  # noqa: E731
    bad1, bad2, n2 = [], [], 0
    t0 = time.time()
    for i in range(n):
        rho_l = float(rng.uniform(500, 1200))
        p = dict(rho_l=rho_l, mu_l=logu(1e-4, 1e-2), sigma=float(rng.uniform(0.005, 0.1)),
                 rho_g=min(logu(0.5, 300), rho_l * 0.5), mu_g=logu(8e-6, 3e-5), D=logu(0.01, 0.6),
                 theta=THETAS[i % len(THETAS)] if i < 2 * len(THETAS) else float(rng.uniform(-90, 90)),
                 ks=0.0 if rng.random() < 0.3 else logu(1e-7, 1e-3), interface=int(rng.integers(1, 3)))
        out = run_exe(exe, work, ["1 mode"] + [f"{p[k]!r} c" for k in KEYS] + [f"{p['interface']} c"])
        exe_tl = np.loadtxt(out)
        tl, _ = legacy.run_mode1(*(p[k] for k in KEYS), p["interface"])
        bad = ~np.isclose(exe_tl, tl[:, :11], rtol=1e-9, atol=1e-12)
        if bad.any():
            bad1.append(dict(case=p, n=int(bad.sum()), max_rel=float(np.max(np.abs(exe_tl - tl[:, :11])[bad]
                                                                             / np.abs(exe_tl[bad])))))
        pts = [(logu(1e-3, 50), logu(1e-3, 80)) for _ in range(40)]
        rows = [" ".join(repr(v) for v in (vsl, vsg, p["rho_l"], p["mu_l"], p["rho_g"], p["mu_g"], p["sigma"],
                                           p["D"], p["theta"], p["ks"])) for vsl, vsg in pts]
        out = run_exe(exe, work, ["2 mode"] + rows)
        for (vsl, vsg), line in zip(pts, out):
            t = line.split()
            got = legacy.run_mode2(vsl, vsg, p["rho_l"], p["mu_l"], p["rho_g"], p["mu_g"], p["sigma"], p["D"],
                                   p["theta"], p["ks"])
            n2 += 1
            if got != tuple(int(x) if x != "*" else -1 for x in t[10:12]):
                bad2.append(dict(case=p, vsl=vsl, vsg=vsg, exe=t[10:12], port=got))
        print(f"[{i + 1}/{n}] theta={p['theta']:7.2f} mode1 mismatches={int(bad.sum())} "
              f"mode2 mismatches so far={len(bad2)}", flush=True)
    summary = dict(mode1_cases=n, mode1_cases_with_mismatch=bad1, mode2_points=n2, mode2_mismatches=bad2)
    Path(work, f"difftest_{seed}.json").write_text(json.dumps(summary, indent=1))
    print(f"{time.time() - t0:.0f}s: {len(bad1)}/{n} maps differ (rtol 1e-9), {len(bad2)}/{n2} points differ")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], *(int(x) for x in a[2:4]))
