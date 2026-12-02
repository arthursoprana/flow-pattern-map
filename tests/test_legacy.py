"""flowpat.legacy reproduces external/Flowpat.exe.

Reference data in tests/data was produced by the original executable (mode 2
and the verbatim Input/Output pairs) and by a copy patched to print F25.15
instead of F15.5 (mode 1 transition lines); see tests/data/README.md.
"""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from flowpat import legacy

DATA = Path(__file__).parent / "data"
REF = np.load(DATA / "flowpat_exe_reference.npz")
CASES = json.loads(str(REF["cases"]))


def _mode1(p):
    return legacy.run_mode1(p["rho_l"], p["mu_l"], p["sigma"], p["rho_g"], p["mu_g"], p["D"], p["theta"],
                            p["ks"], p["interface"])


@pytest.mark.parametrize("name", list(CASES))
def test_transition_lines_match_executable(name):
    TL, _ = _mode1(CASES[name])
    ref = REF[f"{name}/TL"]
    assert ((TL[:, :11] == -999.0) == (ref == -999.0)).all()
    # The executable evaluates in x87 80-bit precision; the loosely converged
    # DZREAL root (theta > 0) shifts all grid points by up to ~1e-8.
    np.testing.assert_allclose(TL[:, :11], ref, rtol=1e-7, atol=1e-12)


@pytest.mark.parametrize("name", list(CASES))
def test_point_predictions_match_executable(name):
    p = CASES[name]
    got = [legacy.run_mode2(vsl, vsg, p["rho_l"], p["mu_l"], p["rho_g"], p["mu_g"], p["sigma"], p["D"],
                            p["theta"], p["ks"]) for vsl, vsg in REF[f"{name}/points"]]
    np.testing.assert_array_equal(np.array(got), REF[f"{name}/pattern"])


@pytest.mark.parametrize("mode", [1, 2])
def test_main_is_a_drop_in_replacement(tmp_path, mode):
    src = DATA / f"exe_mode{mode}"
    shutil.copy(src / "Input.txt", tmp_path / "Input.txt")
    legacy.main(tmp_path)
    expected = (src / "Output.txt").read_text().splitlines()
    assert (tmp_path / "Output.txt").read_text().splitlines() == expected
