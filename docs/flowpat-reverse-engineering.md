# FLOWPATN 2.7 (`external/Flowpat.exe`): reverse engineering, review and modernization

## Summary

`Flowpat.exe` was recovered completely:
- I disassembled it and lifted its x87 floating-point code into readable form.
- The two IMSL solvers it links statically were emulated, including their error stack.

[`flowpat/legacy.py`](../flowpat/legacy.py) is the result: a routine-by-routine Python port that reproduces the executable.
- Point predictions are identical in all 8,000 random tests.
- 194 of 200 random transition-line maps agree to 1e-9.
- In the remaining six, the differences are below 1e-7 relative, except 7 isolated points (≤ 5e-5). Those points sit on discontinuities of a transition criterion, where the x87 80-bit arithmetic and IEEE doubles round differently.

The model is the Barnea (1987) unified flow-pattern model. The review found three kinds of problems:
- **Defects.** The most visible is that the point prediction (mode 2) and the map (mode 1) use different inputs and different logic. A predicted point can therefore contradict the region it is drawn in.
- **Deviations from the paper.** Examples are the precedence of dispersed bubble, the bubble/slug line, and the inclination range of the downward stratified–annular criterion.
- **Fragile I/O.** A missing comment on an input line silently shifts every value.

[`flowpat/model.py`](../flowpat/model.py) is a new implementation built differently:
- Every criterion is a continuous margin evaluated on arrays.
- The map is a classification of a grid, and its boundaries are contours of those same margins. A map line therefore cannot disagree with the prediction.
- The defects below are fixed.
- `ModelOptions.flopatn()` reproduces FLOWPATN's modelling choices. In that mode it agrees with the legacy port on 99.75% of 16,000 random points, and every difference is one of the documented fixes.

The ten most important findings:

| # | Severity | Finding |
|---|---|---|
| A1 | high | Mode 2 uses `k_s` as relative roughness (mode 1 uses `k_s/D`) |
| A2 | high | Mode 2 forces the wavy-interface friction (`f_i = 0.0142`), whatever the user chose |
| A3 | high | The map and the point prediction use different logic (DB precedence, waves for θ < 0, the 5°/7° cut-offs) |
| A4 | medium | The bubble/slug line uses 0.3 instead of 1/3, omits sin θ, and disagrees with `DB_BB_INTP` |
| A5 | medium | The annular film holdup takes whichever of up to three roots Brent finds, often the thick film |
| A6 | medium | Nested IMSL errors propagate, discarding valid transition points |
| A7 | medium | `INTP_ANN_ST`: wrong root for θ < −70°, and on failure the annular line is drawn from the left edge |
| B1–B2 | medium | Dispersed bubble is not checked first, and transition L is applied only for θ ≤ −70° (Barnea Fig. 6) |
| C1 | high (usability) | Every input line needs a trailing comment, or the following line is silently consumed |

---

## 1. The binary

| Property | Value |
|---|---|
| Format | PE32 console application, i386, built 2013-10-15 |
| Compiler | Compaq Visual Fortran 6 (runtime `DFORRT.DLL`), x87 FPU code |
| Sources (from the `.trace` table) | `Z:\TUFFP TUHOP\Projects\Confidence Level in Flowpattern Prediction\Flowpat 2.7\Fortran FLOWPATN 2.7\{Flowpat.f90, GasLiqFP.f90, Vars.f90}` |
| Libraries | IMSL `DZBREN` (Brent/Dekker zero), `DZREAL` (Müller's method), and the IMSL error handler (`ERSET`, `E1PSH`, `E1POP`, `E1MES`, `N1RTY`), all statically linked |
| Module | `GAS_LIQ_FLOW_PATT`, plus `GENERIC::FRICTION` |

The CVF traceback table (`.trace` section) gives the name and start address of every routine.

Several conventions apply throughout the code:
- Arguments are passed by reference, and SAVEd locals live in `.data`.
- Internal procedures, the functions handed to the solvers, reach their host's variables through stack trampolines (`mov eax,ebp; mov ecx,F; jmp ecx`).
- An absent OPTIONAL argument is passed as a NULL pointer.

### Routine map

Addresses are code start addresses. "Python" is the method in `flowpat/legacy.py`.

| Address | Routine | Role | Python |
|---|---|---|---|
| 0x401000 | `FLOWPAT` | main program: reads `Input.txt`, writes `Output.txt` | `main`, `run_mode1`, `run_mode2` |
| 0x401e60 | `GL_FP_TL` | transition lines (mode 1) | `gl_fp_tl` |
| 0x402317 | `GL_FP_PRED` | flow pattern at one point (mode 2) | `gl_fp_pred` |
| 0x408a80 | `CME2F` | Taitel–Dukler combined momentum equation (× D) | `cme2f` |
| 0x40816e | `HL_LEVEL2` (via `HL_LEVEL` 0x408117) | stratified level h_L/D | `hl_level2` |
| 0x407e4c | `STRAT_COND` | Kelvin–Helmholtz criterion (eq. 9) | `strat_cond` |
| 0x407bcb | `STRAT_COND_M2` | stratified–annular criterion for downward flow (eq. 13) | `strat_cond_m2` |
| 0x404fce | `WAVY_COND` | wind waves (eq. 19) or gravity waves (eq. 22) | `wavy_cond` |
| 0x406e1a / 0x406d6b | `XLOCKHART` / `YLOCKHART` | X² and Y (eq. 12) | `xlockhart`, `ylockhart` |
| 0x406cb8 | `ANNCMF` | annular film balance (eq. 15) | `anncmf` |
| 0x406b94 | `HL_ANN` | annular film holdup | `hl_ann` |
| 0x406a42 | `ANN_COND` | bridging (eq. 17) or film stability (eq. 16) | `ann_cond` |
| 0x406320 | `ANN_TRAN_VSL` | closed-form U_SL on the H_L = 0.24 line | `ann_tran_vsl` |
| 0x406680 | `ANN_TRAN_VSG` | annular boundary U_SG(U_SL), upward flow | `ann_tran_vsg` |
| 0x406054 | `INTP_ANN_ST` | intersection of the annular and stratified lines | `intp_ann_st` |
| 0x4040de / 0x4042f2 | `DCRIT` / `DMAX` | d_CB, d_CD (eqs. 6–7) and d_max (eq. 5) | `dcrit`, `dmax` |
| 0x404543 | `BD_VSL` | U_SL on the dispersed-bubble boundary | `bd_vsl` |
| 0x403815 | `DB_BB_INTP` | intersection of the dispersed-bubble and bubble lines | `db_bb_intp` |
| 0x40793b / 0x404d3e | `STRAT_TRAN_VSL` / `WAVY_TRAN_VSL` | 1-D boundary solves | `strat_tran_vsl`, `wavy_tran_vsl` |
| 0x406ff8, 0x405271, 0x405771, 0x403a4e, 0x40322c, 0x4047a6 | `STRAT_TRAN`, `ANN_TRAN_U_VSG`, `ANN_TRAN_U_VSL`, `DB_TRAN`, `BUBBLE_TRAN`, `WAVY_TRAN` | map builders (fill `TL`/`IFP`) | same names |
| 0x408e08 | `GENERIC::FRICTION` | Fanning friction | `friction` |
| 0x402917, 0x402bd2, 0x402ea8, 0x40305a, 0x40860c | `HL_HLD`, `VL_CONST`, `VL_CONSTUP`, `HL_LEVEL_CONST`, `HL_LEVEL2UP` | **dead code** (never called) | – |
| 0x409208 | IMSL `DZBREN` | Brent/Dekker zero | `_dzbren` |
| 0x4096c0 | IMSL `DZREAL` | Müller's method with deflation | `_dzreal` |

### IMSL behaviour that matters

**`DZBREN(F, ERRABS, ERRREL, A, B, MAXFN)`**
- If `f(A)·f(B) > 0`, it evaluates F twice more, raises error type 5, and returns after 2 evaluations with A and B unchanged.
- Otherwise it iterates until either `|f(B)| ≤ ERRABS` or `|C − B| ≤ max(|B|, 0.1)·ERRREL`. If the evaluation count reaches `MAXFN`, it raises error type 4.
- On exit, B is the root, A is the other end of the bracket, and MAXFN holds the number of evaluations.

**`DZREAL`**
- Müller's method with deflation.
- The starting points are 0.9x₀, 1.1x₀ and x₀.
- f₁, f₂, f₃ and λ are SAVEd between calls.
- On failure it sets `INFO = ITMAX+1` and raises error type 3.

**Error stack**
- `E1PSH` pushes a level.
- `E1POP` copies an error of type 2–7 to the caller's level before popping. This is the root of A6.
- Callers read the error type with `N1RTY(1)`.

---

## 2. Input and output

FLOWPAT reads `Input.txt` and writes `Output.txt` in the current directory.

Every READ has the form `READ(3,*) value, comment`, where the comment is `CHARACTER*50`. Every input line therefore needs a second token. If it is missing, the next line is consumed as the comment (C1).

**Mode 1 (transition lines)**

The first line is `1 <comment>`. Nine lines of `value <comment>` follow:

ρ_L, μ_L, σ, ρ_G, μ_G, D, θ [deg], k_s, interface (1 smooth, 2 wavy)

The main program then sets:
- ε = k_s/D, and `ifric = 2` (rough) if ε > 1e-12, else `ifric = 1`;
- `maxfn = 100`, `errabs = errrel = 1e-6`.

It calls `GL_FP_TL(npd = 40, ndec = 5, ntr = 6)`.

**Mode 1 output**
- `TL(200, 12)` is initialised to −999 and `IFP(200, 6)` to 6.
- Each transition writes a pair of columns of `TL` and one error-flag column of `IFP`:

  | TL columns | Transition |
  |---|---|
  | 1–2 | stratified |
  | 3–4 | annular |
  | 5–6 | wavy |
  | 7–8 | dispersed bubble |
  | 9–10 | bubble |

- Each pair is (U_SG, U_SL).
- `TL(:, 1:11)` is written with format `(12(10X,F15.5))`. Column 11 is always −999, column 12 is never written, and `IFP` is never written.

**The grid**
- The sweep variable takes the values `x = (k/40)·10^(log10(a₂) + j − 5)` for k = 5…40 and j = 1…5, i.e. 36 points per decade.
- Rows k = 1…4 of each decade are never written.

**Mode 2 (point prediction)**
- The first line is `2 <comment>`. Records of 10 values follow until end of file:

  U_SL, U_SG, ρ_L, μ_L, ρ_G, μ_G, σ, D, θ, k_s

- For mode 2, the main program sets ε = **k_s** (not divided by D) and `interface = 2`.
- Each output line repeats the 10 inputs (θ in radians) followed by `pattern, ierr`, with format `(10(10X,F15.5),2(10X,I1))`.
- Pattern codes: 1 stratified smooth, 2 stratified wavy, 3 annular, 4 dispersed bubble, 5 bubbly, 6 slug/intermittent, 0 error.

---

## 3. The model as implemented

Equation numbers refer to Barnea (1987). FLOWPATN's prediction logic (`GL_FP_PRED`) runs in this order:

1. **Stratified**, if θ ≤ 5°.
   - The level h_L/D comes from the Taitel–Dukler combined momentum equation (eq. 12): phase hydraulic diameters, and interfacial friction `f_i = f_G` (interface 1) or `0.0142` (interface 2).
   - Stratified holds when the Kelvin–Helmholtz criterion (eq. 9) is met. For θ ≤ −70°, it must also meet `U_L² < g D (1 − h̃_L) cos θ / f_L` (eq. 13), where f_L uses the **pipe** diameter.
   - Wavy flow is then decided by the wind criterion (eq. 19, s = 0.01) for θ ≥ 0, and by `U_L/√(g h_L) ≥ 1.5` (eq. 22) for θ < 0.
2. **Annular** (eqs. 15–17).
   - The film holdup is a root of eq. 15 in [1e-5, 0.9999].
   - Annular holds when H_L ≤ 0.24 and Y ≤ (2 − 1.5H)/(H³(1 − 1.5H))·X².
   - X and Y always use smooth-pipe friction.
3. **Dispersed bubble** (eqs. 5–8): U_SG/U_M < 0.52, and d_max < d_CD and d_max < d_CB. The mixture friction is Moody if ε ≠ 0, else smooth.
4. **Bubbly**: N_B = (ρ_L² g D²/(Δρ σ))^¼ > 4.36 (which is eq. 1), θ ≥ 60°, and U_SG < 0.3 (U_SL + 1.15 U*), where U* = (g Δρ σ/ρ_L²)^¼.
5. Otherwise **slug/intermittent**.

**Friction (`GENERIC::FRICTION`, Fanning)**
- itype 0: constant 0.0142.
- itype 1 (smooth): 16/Re below Re = 1536.16, and 0.046 Re^−0.2 above.
- itype 2 (rough): 16/Re below Re = 2000; Moody's explicit formula `0.001375 [1 + (2·10⁴ ε + 10⁶/Re)^⅓]` above Re = 4000; linear blend in between.

**The map**
- The map is built differently from the prediction: each transition is traced as a 1-D root (U_SL as a function of U_SG, or the reverse) with nested Brent solves.
- For θ > 0, the vertical extent of the stratified region is first estimated with `DZREAL` on the K-H criterion at U_SL = 0.001.

---

## 4. Verification of the legacy port

I compared `flowpat/legacy.py` with the executable using [`tools/difftest.py`](../tools/difftest.py).

The mode-1 comparison uses a copy of the executable patched to print F25.15 instead of F15.5 ([`tools/patch_exe_precision.py`](../tools/patch_exe_precision.py), four bytes in the two FORMAT descriptors). The random cases span:
- ρ_L 500–1200, μ_L 1e-4–1e-2, σ 0.005–0.1;
- ρ_G 0.5–300, D 0.01–0.6 m, θ −90° to 90°;
- smooth and rough pipes, and both interface options.

| Check | Result |
|---|---|
| Mode 2, 8,000 random points in 200 cases | 8,000 identical (pattern and ierr) |
| Mode 1, 200 random maps (200 × 11 values each) | identical −999 structure in all 200; 194 maps within 1e-9 relative, 4 within 4e-8, 2 with 7 points at ≤ 5e-5 |
| Verbatim `Output.txt` of both modes | identical (tests) |

All residual mode-1 differences are in the stratified columns for θ > 0:
- The `DZREAL` root is converged only to 1e-3 and offsets every grid point, so x87 rounding shows up at about 1e-8.
- The 5e-5 points are not roots of the K-H criterion at all. For example, the criterion is +0.56 on one side and −87.8 on the other, because h_L jumps between two roots of the momentum equation (0.0056 and 0.497). Brent converges onto that jump, and where the jump falls depends on rounding.

`tests/test_legacy.py` pins all of this against fixtures produced by the executable.

---

## 5. Issues found

**Severity scale**

| Severity | Meaning |
|---|---|
| High | wrong or self-contradictory results in normal use |
| Medium | wrong results in specific regimes, or missing or wrong map segments |
| Low | negligible numerical effect, robustness, or code quality |

"Fixed" describes what `flowpat/model.py` does.

### A. Defects

| # | Sev. | Where | Issue and effect | Fixed |
|---|---|---|---|---|
| A1 | high | `FLOWPAT`, mode 2 | Roughness is stored as `k_s`, while mode 1 stores `k_s/D`. Point predictions therefore use a relative roughness 1/D times too small (D < 1 m). This affects both the rough/smooth switch and the friction values. | `Pipe.roughness` is absolute, and `k_s/D` is used everywhere |
| A2 | high | `FLOWPAT`, mode 2 | The interface is forced to 2 (`f_i = 0.0142`), while the map uses the user's choice. The notebook draws a mode-1 map with a mode-2 point, so they disagree near the stratified boundaries. | one model object for both map and point |
| A3 | high | `GL_FP_PRED` vs map builders | The map and the prediction use different logic. (a) `STRAT_TRAN` hides the stratified line where dispersed bubble holds (`BD_ST`), but `GL_FP_PRED` checks stratified first. (b) For θ < 0, `WAVY_TRAN_VSL` uses the union of the wind and gravity criteria, but `GL_FP_PRED` uses the gravity criterion only. (c) Stratified is predicted for θ ≤ 5°, but the wavy line is drawn up to 7°. | the map is the classifier's output; boundaries are contours of the same margins |
| A4 | medium | `BUBBLE_TRAN`, `GL_FP_PRED`, `DB_BB_INTP` | The bubble/slug line is `U_SG = 0.3 (U_SL + 1.15 U*)`. Eq. 4 with α = 0.25 gives `U_SG = ⅓ (U_SL + 0.75·1.53 U* sin θ)`: the factor should be ⅓, not 0.3, and sin θ is missing. `DB_BB_INTP` uses the correct factor of 3, so the two curves are computed with different lines and do not meet. | eq. 4 as published; the angle and void fraction are parameters |
| A5 | medium | `HL_ANN` | For upward flow, eq. 15 can have three roots, e.g. α_L = 0.010, 0.034 and 0.107. Brent on [1e-5, 0.9999] returns whichever root its bracket leads to, often the thick film, which then fails eq. 16 or 17. The result is intermittent where the thin-film annular solution exists and is stable. | smallest (thin-film) root |
| A6 | medium | IMSL `E1POP` | Error types 2–7 are copied to the caller's level. A failed inner solve (for example the h_L solve inside the function of `STRAT_TRAN_VSL`) makes the outer Brent report failure, so valid transition points are dropped from the map. | no nested solves; the margins are explicit |
| A7 | medium | `INTP_ANN_ST` | (a) For θ < −70°, U_SL of the second intersection is evaluated at the *first* root's U_SG, so the downward intersection is never used correctly. (b) If the first solve fails, it returns `ierr = 0` with −999 coordinates. `GL_FP_TL` then starts `ANN_TRAN_U_VSG` at U_SG = −999, and the annular line spans the whole axis, including inside the stratified region. | not needed |
| A8 | medium | `STRAT_TRAN`, θ > 0 | The U_SG range of the stratified region is estimated with `DZREAL` (tolerance 1e-3) at U_SL = 0.001 only. With one valid root, the range is not restricted; with none, no stratified line is drawn even if stratified flow exists at other U_SL. Many traced points sit on h_L branch switches (see §4) rather than on K-H roots. | the region comes from the classification of a grid |
| A9 | medium | `ANN_TRAN_VSG` | After the first solve fails (`ierr = 3`), a successful fallback solve does not reset `ierr`, so the valid point is discarded. | – |
| A10 | low | `HL_LEVEL2` | (a) The laminar Y uses C = 1 instead of 16. Only the sign of Y and a 2e12 cap are used, so the effect is small. (b) The failure branch is unreachable: when no root is bracketed, h_L silently becomes 0.999 with `ierr = 0`. | robust smallest-root search; NaN on failure |
| A11 | low | callers of `DZBREN` | The success tests are inconsistent: some use `nf < maxfn`, others `nf ≤ maxfn`. `ierr = 3` encodes "nf = 2" (no sign change) through a convoluted expression. | – |
| A12 | low | `STRAT_COND`, `ANN_COND` | `STRAT_COND` sets −999 on an h_L error but then falls through and overwrites it. `ANN_COND` uses the no-slip holdup when `HL_ANN` fails but keeps the error, so `GL_FP_PRED` returns 0 ("error"). | – |
| A13 | low | `DCRIT`, `DMAX` | The friction form is chosen by `eps == 0`, while the rest of the code uses `ifric` (ε > 1e-12). | one friction function |
| A14 | low | `STRAT_COND`, `STRAT_COND_M2` | The guards `θ == −π` (tested twice) and `θ == π` can never be true. They were probably meant for vertical pipes (±π/2). | vertical pipes handled explicitly |
| A15 | low | several | REAL*4 literals in REAL*8 arithmetic: 1536.16, 0.24 (`ANN_TRAN_VSL`), 5/9, s = 0.01, 1.15, 0.2, 0.046. The relative error is about 1e-8. | double-precision constants |
| A16 | low | module | g = 9.809 m/s² is hard-coded. | `ModelOptions.g`, default 9.80665 |
| A17 | low | map grid | Rows k = 1–4 of each decade stay −999 (20 of 200 rows). `STRAT_TRAN` adds `+a₁` to its grid. `WAVY_TRAN` uses a linear grid from 0.1 for θ > 0, with an exact `x == 1.0` float comparison. The `done` flag only exits the inner loop. | log grid, contouring |
| A18 | low | `ANN_TRAN_VSL` | It takes `abs()` of the driving force, which is meaningless when the force is negative. This is harmless only because the routine is used only for θ ≤ 0. | – |
| A19 | low | `FRICTION` | The smooth form jumps by about 2% at Re = 1536.16, and switching between smooth and Moody at ε = 1e-12 is also discontinuous. Brent can converge onto these jumps. | Churchill (1977): continuous, smooth and rough |
| A20 | low | `XLOCKHART`, `YLOCKHART`, `STRAT_COND_M2`, `ANN_TRAN_VSL` | Smooth-pipe friction is always used, even in rough pipes. Barnea (1987, after eq. 12) says f_S depends on roughness. | the same friction everywhere |

### B. Deviations from Barnea (1987)

| # | Sev. | FLOWPATN | Paper | Default in `model.py` |
|---|---|---|---|---|
| B1 | medium | Stratified is checked before dispersed bubble (prediction) | Fig. 6 checks dispersed bubble first: "curve A may be terminated by … the transition to dispersed bubble" | paper (`dispersed_bubble_first=True`) |
| B2 | medium | Transition L (eq. 13) is applied only for θ ≤ −70° | "transition L can be checked and applied in the whole range of pipe inclinations" | paper |
| B3 | low | f_L in eq. 13 is based on the pipe diameter | eq. 14 uses the liquid hydraulic diameter (f_LS/f_L = (D̃_L Ũ_L)^−n) | paper |
| B4 | low | K-H stratified only for θ ≤ 5° | "transition A is applicable in the whole range of pipe inclinations"; the region closes by itself | paper |
| B5 | low | Wind waves for θ ≥ 0 and gravity waves for θ < 0 (prediction) | wavy if eq. 20 **or** eq. 23 (Fig. 6) | paper |
| B6 | low | Bubbly only for θ ≥ 60° (upward) | Fig. 6: \|β\| ≥ β_crit from eq. 2, which needs a bubble size the paper does not give | \|θ\| ≥ 60° (kept as an approximation of eq. 2) |
| B7 | medium | bubble/slug line (A4) | eq. 4 | paper |
| B8 | low | smooth friction for X and Y (A20) | Moody diagram or equivalent, including roughness | Churchill (1977) |

The table shows how much these choices move the map. It compares the default model with `ModelOptions.flopatn()` for air–water at 0.1 MPa, D = 5.1 cm, smooth pipe, on a 120 × 120 grid with U_SL and U_SG from 1e-3 to 100 m/s:

| θ | cells that differ | main changes (FLOWPATN → paper) | main cause |
|---|---|---|---|
| 90° | 0.1% | A → I, DB → I | friction model |
| 10° | 0.5% | A → SW | stratified allowed above 5° |
| 0° | 0.6% | SS → I | friction model |
| −1° | 5.6% | SW ↔ SS | friction model; the gravity-wave line runs nearly parallel to the U_SG axis, so small shifts flip many cells |
| −30° | 2.5% | SW → DB | DB checked first |
| −60° | 6.7% | SW → DB, SW → I | DB checked first, and transition L applied above −70° |
| −80° | 2.4% | SW → A | f_L from the liquid hydraulic diameter |

### C. Input/output and usability

| # | Sev. | Issue |
|---|---|---|
| C1 | high | Every READ expects `value, comment`. If the comment is missing, the next line is consumed as the comment: all values shift, or the program aborts with "forrtl: severe (24): end-of-file during read". In mode 2, a bare `2` on the first line silently swallows the first record. |
| C2 | medium | `F15.5` output: values below 5e-6 print as 0.00000, and pattern and `ierr` are printed as `I1` (`*` for values ≥ 10 or negative). |
| C3 | medium | `IFP` (the per-point error flags) is never written, so failed points are indistinguishable from points that are not applicable. Column 11 is always −999. |
| C4 | low | Mode 2 echoes θ in radians although the input is in degrees. |
| C5 | low | Fixed file names in the working directory; Windows-only 32-bit binary that needs `DFORRT.DLL`. The sources are not in the repository. |

### D. Code quality

| # | Issue |
|---|---|
| D1 | Dead code: `HL_HLD`, `VL_CONST`, `VL_CONSTUP`, `HL_LEVEL_CONST` and `HL_LEVEL2UP`, with their `F_CME2F` internal functions, are never called. |
| D2 | Redundant work: each criterion re-solves the momentum equation, up to five h_L solves per predicted point, and the map nests Brent solves inside Brent solves. |
| D3 | Global state (module variables, the SAVEd `DZREAL` state, the IMSL error stack) makes the code non-reentrant. |

---

## 6. The modern implementation (`flowpat/model.py`)

```python
from flowpat import Fluids, Pipe, ModelOptions, UnifiedModel

model = UnifiedModel(
    Fluids(rho_l=997.0, rho_g=1.2, mu_l=0.9e-3, mu_g=1.8e-5, sigma=0.072),
    Pipe(diameter=0.051, inclination_deg=0.0, roughness=1e-5),
)
model.predict(0.07, 1.0)          # FlowPattern.STRATIFIED_SMOOTH
model.predict(vsl_array, vsg_array)  # vectorized, broadcasting
fmap = model.flow_map(n=200)      # FlowPatternMap: grid, patterns, margins
fmap.boundaries()                 # {FlowPattern: [polyline (vsg, vsl), ...]}
fmap.plot()                       # matplotlib
model.margins(vsl, vsg)           # every criterion, for diagnostics
```

### Design

**Margins**
- Each criterion is a signed log-ratio, positive when the criterion holds.
- Examples: `ln(d_c/d_max)` for dispersed bubble, `−ln(F²·…)` for K-H, `ln(0.24/α_L)` for bridging.
- `Margins` exposes them all, together with h_L/D and α_L.

**Implicit quantities**
- Only two quantities are implicit: h_L/D (momentum equation, eq. 12) and α_L (eq. 15).
- Each is the **smallest** root on (0, 1). It is found by a scan on a 73-point grid, logit-spaced down to 1e-8, then refined with a vectorized Chandrupatla solver (`flowpat/_roots.py`).
- There are no nested solves and no global state.

**Classification**
- `classify` follows the logical path of Fig. 6.
- `region_margins` builds a continuous indicator for each pattern from the same margins: min for "and", negation for "not".

**Map**
- The map is the classification of a log grid. Its boundaries are the zero contours of the region indicators (`contourpy`).
- The tests check that stepping 1/50 of a decade across any drawn boundary changes the predicted pattern.

**Options**
- `ModelOptions()` follows the paper.
- `ModelOptions.flopatn("smooth" | "wavy")` restores FLOWPATN's choices: g = 9.809, its friction, f_i, the 5° and −70° limits, and stratified checked first.
- Every constant (s, Fr = 1.5, 0.24, 0.52, α_c = 0.25, the bubbly angle) is a field.

**Friction**
- `flowpat/friction.py` provides `churchill` (default), `blasius` (Taitel–Dukler smooth, made continuous) and `flopatn`.

**Performance**
- A 200 × 200 map takes about 0.7 s and 150 × 150 about 0.4 s (single thread, NumPy).

### Agreement with the legacy code

With `ModelOptions.flopatn()` and the same inputs, `UnifiedModel.predict` matches `FlowpatLegacy.gl_fp_pred` on 16,000 random points from 80 random fluid, pipe and angle cases.

**Smooth pipes: 99.75% identical.** All 40 differences are intended:

| Count | Cause |
|---|---|
| 36 | bubble line (A4) |
| 3 | thin-film root (A5) |
| 1 | wind waves included for θ < 0 (A3b/B5) |

**Random roughness: 99.08%.** The additional differences come from using the pipe roughness in X, Y and transition L (A20).

### Tests

`pytest tests` runs 46 tests in about 3 s:

| File | What it checks |
|---|---|
| `test_legacy.py` | the port against the executable's fixtures, including verbatim `Output.txt` |
| `test_friction.py` | Churchill against Colebrook; FLOWPATN friction against the port |
| `test_model.py` | textbook points from Barnea's Fig. 1, eq. 4, the smallest-root properties, map/prediction consistency, and agreement with the legacy port |

---

## 7. Open questions for the model owner

1. **Default logic.** The notebook now defaults to the paper. Should the FLOWPATN preset be the default instead, for continuity with past results?
2. **Bubbly-flow inclination.** Keep |θ| ≥ 60°, or implement eq. 2 with a bubble-size model (C_L = 0.8, γ = 1.1–1.5)?
3. **Friction.** Churchill (1977), or the Taitel–Dukler power laws used to derive Fig. 3? The choice moves the low-U_SG stratified boundary.
4. **Interfacial friction.** The paper uses f_i = f_G. Keep the 0.0142 "wavy interface" option?
5. **Intermittent sub-patterns.** Should intermittent be split into elongated bubble, slug and churn using eq. 18 (Barnea & Brauner 1985), which FLOWPATN never did?

## References

- Barnea, D. (1987). A unified model for predicting flow-pattern transitions for the whole range of pipe inclinations. *Int. J. Multiphase Flow* 13(1), 1–12.
- Taitel, Y. & Dukler, A. E. (1976). A model for predicting flow regime transitions in horizontal and near horizontal gas-liquid flow. *AIChE J.* 22(1), 47–55.
- Churchill, S. W. (1977). Friction-factor equation spans all fluid-flow regimes. *Chem. Eng.* 84(24), 91–92.
- Chandrupatla, T. R. (1997). A new hybrid quadratic/bisection algorithm for finding the zero of a nonlinear function without using derivatives. *Adv. Eng. Softw.* 28(3), 145–149.
