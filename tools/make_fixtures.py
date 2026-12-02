"""Regenerate tests/data from the original Flowpat.exe and its F25.15 copy (Windows only).

usage: python tools/make_fixtures.py PATCHED_EXE ORIGINAL_EXE WORKDIR
"""
import json
import os
import shutil
import subprocess
import sys

import numpy as np

HP_EXE, ORIG_EXE, WORK = sys.argv[1:4]
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "tests", "data")
os.makedirs(DATA, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

CASES = {
    "horizontal": dict(rho_l=1000.0, mu_l=1e-3, sigma=0.07, rho_g=2.0, mu_g=1e-5, D=0.1, theta=0.0, ks=1e-5, interface=1),
    "down80_wavy": dict(rho_l=850.0, mu_l=3e-3, sigma=0.03, rho_g=20.0, mu_g=1.5e-5, D=0.05, theta=-80.0, ks=0.0, interface=2),
    "up3_dzreal": dict(rho_l=997.9, mu_l=5e-3, sigma=0.07, rho_g=3.0, mu_g=2e-5, D=0.1, theta=3.0, ks=1e-5, interface=1),
    "up30_rough": dict(rho_l=1100.0, mu_l=1e-3, sigma=0.06, rho_g=50.0, mu_g=1.8e-5, D=0.2, theta=30.0, ks=1e-4, interface=2),
    "vertical": dict(rho_l=1000.0, mu_l=1e-3, sigma=0.07, rho_g=1.2, mu_g=1.8e-5, D=0.15, theta=90.0, ks=0.0, interface=1),
}
KEYS = ("rho_l", "mu_l", "sigma", "rho_g", "mu_g", "D", "theta", "ks")


def write_mode1(p, path):
    with open(path, "w") as f:
        f.write("1          Mode 1-Transition Lines, 2-FlowPattern Prediction\n")
        for k in KEYS:
            f.write(f"{p[k]!r} {k}\n")
        f.write(f"{p['interface']}          Interface 1-Smooth, 2-Wavy\n")


def write_mode2(p, pts, path):
    with open(path, "w") as f:
        f.write("2          Mode 1-Transition Lines, 2-FlowPattern Prediction\n")
        for vsl, vsg in pts:
            vals = [vsl, vsg, p["rho_l"], p["mu_l"], p["rho_g"], p["mu_g"], p["sigma"], p["D"], p["theta"], p["ks"]]
            f.write(" ".join(repr(float(v)) for v in vals) + "\n")


def run(exe):
    subprocess.run([exe], cwd=WORK, check=True, capture_output=True, timeout=120)
    return open(os.path.join(WORK, "Output.txt")).read()


rng = np.random.default_rng(2024)
arrays = {}
for name, p in CASES.items():
    write_mode1(p, os.path.join(WORK, "Input.txt"))
    arrays[f"{name}/TL"] = np.loadtxt(run(HP_EXE).splitlines())
    pts = np.column_stack([10 ** rng.uniform(-3, 1.7, 150), 10 ** rng.uniform(-3, 1.9, 150)])
    write_mode2(p, pts, os.path.join(WORK, "Input.txt"))
    out = run(ORIG_EXE).splitlines()
    arrays[f"{name}/points"] = pts
    arrays[f"{name}/pattern"] = np.array([[int(t) for t in line.split()[10:12]] for line in out])
np.savez_compressed(os.path.join(DATA, "flowpat_exe_reference.npz"), cases=json.dumps(CASES), **arrays)

# verbatim input/output pairs of the original executable (drop-in CLI test)
for mode, name in ((1, "horizontal"), (2, "vertical")):
    d = os.path.join(DATA, f"exe_mode{mode}")
    os.makedirs(d, exist_ok=True)
    p = CASES[name]
    if mode == 1:
        write_mode1(p, os.path.join(WORK, "Input.txt"))
    else:
        write_mode2(p, arrays[f"{name}/points"][:25], os.path.join(WORK, "Input.txt"))
    run(ORIG_EXE)
    for fn in ("Input.txt", "Output.txt"):
        shutil.copy(os.path.join(WORK, fn), os.path.join(d, fn))
print({k: v.shape for k, v in arrays.items()})
