# flow-pattern-map
This repo contains a jupyter notebook with two-phase flow pattern map calculation based on the **FLOPATN - Flow Pattern Prediction and Plotting Computer Code**.

![Flow-pattern map for air-water in a horizontal 0.1 m pipe](images/flow-pattern-map.png)

The maps and predictions are computed by the Python package `flowpat`, which implements the Barnea (1987) unified model and replaces `external/Flowpat.exe`:

- `flowpat.model` is the implementation used by the notebook. It is vectorized, and map boundaries are always consistent with point predictions. `ModelOptions.flopatn()` reproduces the modelling choices of the original program.
- `flowpat.legacy` is an exact Python port of `Flowpat.exe` (FLOWPATN 2.7), kept as a reference. `python -m flowpat.legacy [dir]` reads `Input.txt` and writes `Output.txt` like the executable.
- [`docs/flowpat-reverse-engineering.md`](docs/flowpat-reverse-engineering.md) describes the original executable and the issues found in it, and explains how the new implementation differs.

```python
from flowpat import Fluids, Pipe, UnifiedModel

model = UnifiedModel(Fluids(rho_l=997.0, rho_g=1.2, mu_l=0.9e-3, mu_g=1.8e-5, sigma=0.072),
                     Pipe(diameter=0.051, inclination_deg=0.0, roughness=1e-5))
model.predict(0.07, 1.0)       # FlowPattern.STRATIFIED_SMOOTH
model.flow_map(n=200).plot()
```

Please Contact to [Dr. Eduardo Pereyra](https://www.researchgate.net/profile/Eduardo_Pereyra2) for more info about `FlowPat.exe`.

# Installation

Install [pixi](https://pixi.sh), then run from the repository root:

```
pixi run notebook
```

On the first run, pixi creates the environment from `pixi.toml` and `pixi.lock`. It then opens `flow_pattern.ipynb` in Jupyter. Choose **Run All** to get the interactive map.

`pixi run python` and `pixi run jupyter ...` run any other command in the same environment.

With conda instead: `conda env create`, `conda activate flow-pattern-map`, then `jupyter notebook flow_pattern.ipynb`.

# Tests

Run `pixi run test`. The reference data in `tests/data` was produced with `external/Flowpat.exe`. On Windows, `tools/` contains the scripts that regenerate that data and compare the port with the executable.
