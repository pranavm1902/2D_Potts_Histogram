# Data worklog

This log covers every dataset in `data/`: what each file is, how it was made, and its run
parameters. Rules (see `CLAUDE.md`): existing files are never modified. New results go in new
files, and each new file gets an entry here.

## Conventions shared by all files

- **Model:** zero-field ferromagnetic q-state Potts model, H = −Σ J_ij δ(s_i, s_j).
  - Periodic L × L square lattice. k_B = 1, energies and T in units of J.
  - `ConstantJ` means uniform J_ij = 1.
- **Columns:** `L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std`. The original
  `beta_and_C.csv` files have only the first five.
  - `C = β²(⟨E²⟩ − ⟨E⟩²)` with E the total lattice energy. Per-spin c = C/L².
  - `chi = β(⟨m²⟩ − ⟨m⟩²)` as returned by the code. **Per-spin χ = L²·chi.**
  - `M2 = ⟨m²⟩`, with m = (q·ρ_max − 1)/(q − 1).
  - `*_std` is the standard deviation over the parallel workers, not the standard error. Divide by
    √(parallel_workers) to get the standard error.
- **Histogram bins:** delta_E = 1. The bin range is `min_E = -L*L` in the original files and
  `min_E = -2*L*L` (the true ground state) everywhere else.
- **Exact references:** β_c = ln(1 + √q).

## Sweep bias (important)

Before commit `a820af6` (2026-11-22), each measurement sweep flipped clusters until at least
0.7·L² spins had flipped. That data-dependent stopping rule biases the sampled states towards
order: on a 4×4 lattice at β_c, c came out about 40% low against exact enumeration. The fix makes
each measurement sweep a fixed number of clusters, ceil(0.7·L²/⟨|cluster|⟩), estimated during
thermalization. `Numba_Optimized/test_exact_L4.py` checks this.

- **BIASED** files were made with the old adaptive sweep. They are kept for comparison only;
  don't use them for results.
- **FIXED** files were made with the fixed-length sweep.

## Files

### `ConstantJ/q2/`, `ConstantJ/q3/`, `ConstantJ/q4/`: `beta_and_C.csv` (original, BIASED)

User's original runs from `Numba_Optimized/2DPotts_analysisN.ipynb`, before this log existed.

- **Method:** `converge_transition_temperature`, method = "C". Values are at the C peak.
- **Parameters:**
  - L = 24, 32, 64, 96, 128.
  - n_therm = 1e3, n_meas = 1e4, meas_steps = 1.
  - parallel_workers = 5, max_iters = 5.
- **Bins:** `min_E = -L*L`. Energies below −L² wrapped around in the bin indices, which shifts all
  energies by a constant. C and β are unaffected by that shift; ⟨E⟩ would not be.
- **Unknown:** the seed β for each q isn't recorded. The notebook's last state shows 1.098 for
  q = 4.

### `ConstantJ/q2/beta_C_chi_M2.csv` (BIASED)

Repeat of the original q = 2 run with corrected bins, now also recording χ and ⟨m²⟩.

- **Script:** `Numba_Optimized/fss_simulate.py`, which calls `converge_transition_temperature`
  with method = "C". β_peak is the C peak, and C, χ and M2 are all evaluated there.
- **Parameters:**
  - L = 24, 32, 64, 96, 128.
  - n_therm = 1000, n_meas = 10000, meas_steps = 1.
  - parallel_workers = 8, max_iters = 5.
  - seed β = 0.88, which is ln(1+√2) truncated to 2 d.p.
- **Bins:** `min_E = -2*L*L`.
- **Generated:** 2026-11-22.

### `ConstantJ/q2/beta_C_chi_M2_fixedsweep.csv` (FIXED)

Same script and parameters as `beta_C_chi_M2.csv`, run after the sweep fix. Generated 2026-11-22.

### `ConstantJ/q2/seek_at_beta_c_biased.csv` (BIASED) and `seek_at_beta_c_fixedsweep.csv` (FIXED)

- **Script:** `Numba_Optimized/fss_critical_point.py`, step 1. It makes one call to
  `seek_transition_temperature`, seeded at the exact β_c = ln(1+√2) = 0.881374, with
  method = "C".
- **What the values are:** C, χ and M2 at the C peak inside the reweighting window β_c ± 1/σ_E,
  not at β_c itself. The `beta` column is that peak.
- **Parameters:**
  - L = 24, 32, 64, 96, 128.
  - n_therm = 1000, n_meas = 10000, meas_steps = 1.
  - parallel_workers = 8, single iteration.
- **Bins:** `min_E = -2*L*L`.
- **Generated:** 2026-11-22.

### `ConstantJ/q2/at_beta_c_biased.csv` (BIASED) and `at_beta_c_fixedsweep.csv` (FIXED)

- **Script:** `Numba_Optimized/fss_critical_point.py`, step 2 (`measure_at_beta`). An independent
  set of 8 workers is run at the exact β_c = 0.881374, and C, χ and M2 are evaluated exactly at
  β_c with no reweighting. The `beta_std` column is 0.
- **Use:** these are the files for γ/ν (from L²·chi) and β/ν (from M2).
- **Parameters:**
  - L = 24, 32, 64, 96, 128.
  - n_therm = 1000, n_meas = 10000, meas_steps = 1.
  - parallel_workers = 8.
- **Bins:** `min_E = -2*L*L`.
- **Generated:** 2026-11-22.

## Results summary (q = 2, analysis by `Numba_Optimized/fss_compare.py`)

Errors are standard errors over the 8 workers. The figure is
`figures/q2_compare_biased_vs_fixed.png`.

| Quantity | Exact | Biased | Fixed |
|---|---|---|---|
| γ/ν (at β_c) | 1.75 | 2.014 ± 0.007 | 1.748 ± 0.007 |
| β/ν (at β_c) | 0.125 | 0.1394 ± 0.0005 | 0.1249 ± 0.0006 |
| c_max slope vs ln L | 0.4945 | 0.537 ± 0.007 | 0.496 ± 0.011 |
| T_c (C-peak shift, all L) | 1.13459 | 1.1264 ± 0.0013 | 1.127 ± 0.009 |
| ν (C-peak shift, all L) | 1 | 0.897 ± 0.049 | 1.6 ± 1.0 |

With fixed sweeps, the C-peak shift is too small relative to its errors to constrain ν, so it
needs a different estimator. Run 2 below adds one.

## Run 2 (q = 2): three peaks, saved histograms, D = d ln⟨m²⟩/dβ

All run-2 files use fixed sweeps and were generated on 2026-11-22.

**Parameters (every run-2 file):**
- L = 24, 32, 64, 96, 128.
- n_therm = 1000, n_meas = 10000, meas_steps = 1.
- parallel_workers = 8, max_iters = 5 for the converge runs.
- Bins: `min_E = -2*L*L`, delta_E = 1.

**What's new:**
- The raw histograms are saved, one `*_histograms.npz` per CSV.
- D = d ln⟨m²⟩/dβ = ⟨E⟩ − ⟨m²E⟩/⟨m²⟩ (total energy), computed by
  `compute_extended_log_derivative` in `Wolff2DHistogram.py`. It scales as L^(1/ν).

**npz layout:** for each L there are three keys:
- `L{L}_histograms`: shape (workers, 4, n_bins). Rows are the count, then the sums of m, m² and m³
  per energy bin.
- `L{L}_beta0`: the β the histograms were collected at.
- `L{L}_central_energies`: the bin centers.

A `header` key holds the run parameters.

| File | Script and method | Contents |
|---|---|---|
| `run2_Cpeak.csv` + `_histograms.npz` | `fss_simulate.py 2 … C`, seed β = 0.88 | converged on the C peak; final-iteration histograms |
| `run2_chipeak.csv` + `_histograms.npz` | `fss_simulate.py 2 … chi`, seed β = 0.88 | converged on the χ peak |
| `run2_Dpeak.csv` + `_histograms.npz` | `fss_simulate.py 2 … D`, seed β = 0.88 | converged on the D peak |
| `run2_seek_at_beta_c.csv` + `_histograms.npz` | `fss_critical_point.py`, step 1 | one `seek_transition_temperature` call at β_c (CSV values are at the C peak) |
| `run2_at_beta_c.csv` + `_histograms.npz` | `fss_critical_point.py`, step 2 | `measure_at_beta`, histograms collected at β_c |
| `run2_*_summary.csv` | `fss_histogram_analysis.py` | per L: mean and std over workers of C, χ, M2 and D at β_c and at the C, χ and D peaks, found by reweighting over β₀ ± 1/σ_E |

**Which peak to read from which file:** each peak is analysed from the run that converged on
it. Use `Cpk` from the C run, `chipk` from the χ run and `Dpk` from the D run. The β_c values pool
the 16 workers of the two β_c runs. A peak taken from a run centred elsewhere often lands on
the window edge, which makes it meaningless: χ and D peaks lie on the disordered side, outside
β_c ± 1/σ_E. The analysis script flags edge hits.

### Run 2 results (q = 2)

Fits over all L. Errors are standard errors. The σ values are deviations from exact, and the
χ²/dof of each fit is in brackets.

| Quantity (exact) | at β_c | C peak | χ peak | D peak |
|---|---|---|---|---|
| c slope vs ln L (0.4945) | 0.509(9) 1.6σ [0.6] | 0.518(8) 2.7σ [0.04] | 0.483(11) 1.0σ [0.5] | 0.512(10) 1.7σ [3.0] |
| γ/ν (1.75) | 1.754(5) 0.9σ [0.2] | 1.768(13) 1.4σ [1.0] | 1.757(3) 2.0σ [1.3] | 1.770(5) 4.4σ [2.2] |
| β/ν (0.125) | 0.1247(5) 0.5σ [0.4] | 0.130(6) 0.8σ [0.7] | 0.1339(16) 5.4σ [0.01] | 0.125(5) 0.0σ [0.3] |
| ν (1) | 0.969(5) 6.4σ [0.3] | 0.963(14) 2.6σ [0.7] | 0.999(5) 0.2σ [1.4] | 1.003(3) 0.8σ [6.6] |

T_c from the peak shift, with 1/ν fixed to the D-peak value (exact T_c = 1.13459):

| Peak | T_c |
|---|---|
| C peak | 1.13478(42) |
| χ peak | 1.13470(12) |
| D peak | 1.13352(28), 3.9σ off |

With L ≥ 32 most deviations shrink, but a few stay at 3–5σ: β/ν at the χ peak, ν at β_c, and
ν and T_c from the D peak.

### Reproducing the run-2 fits

Only the `*_histograms.npz` files are needed. Run from `Numba_Optimized/`:

```bash
/opt/miniconda3/envs/al_group_v2/bin/python fss_histogram_analysis.py 2 <out_dir> \
  C=../data/ConstantJ/q2/run2_Cpeak_histograms.npz \
  chi=../data/ConstantJ/q2/run2_chipeak_histograms.npz \
  D=../data/ConstantJ/q2/run2_Dpeak_histograms.npz \
  bc=../data/ConstantJ/q2/run2_at_beta_c_histograms.npz,../data/ConstantJ/q2/run2_seek_at_beta_c_histograms.npz
```

- It re-reweights every worker's histogram and reads each peak from its own run. The β_c
  values pool the 16 workers of the two β_c runs.
- It prints the fits above and the T_c peak-shift fits, with deviations in σ and χ²/dof.
- `out_dir` can be a scratch directory or this folder. Existing summaries are skipped, never
  overwritten.
- Add `Lmin=32` for the L ≥ 32 fits.
- Faster, with no reweighting: fit the `*_summary.csv` columns instead, using `fit` from
  `Numba_Optimized/fss_analysis.py`.
  - Use the suffix that matches the run: `*_Cpk` from the C run, `*_chipk` from the χ run and
    `*_Dpk` from the D run. For β_c, pool `*_bc` from both β_c summaries.
  - Errors are std/√workers: √8 for a peak run, √16 for pooled β_c.
  - χ is per-spin L²·chi, and c = C/L².
- The `run2_*.csv` files are the simulation scripts' own output, kept as a record. The fits don't
  use them.

## Analysis change: edge-flagged workers are dropped (2026-11-22)

`fss_histogram_analysis.py` now drops any worker whose peak lands on the reweighting-window edge,
for that peak at that L. That worker's values are set to NaN, and the means, stds and standard
errors use only the remaining workers. Each summary header lists the unflagged worker counts.

- The q = 2 `run2_*_summary.csv` files above predate this change. They still include the one
  flagged worker (C run, L = 64).
- Re-running the q = 2 peak analysis with the change shifts only the C-peak column, and by less
  than 0.5σ: γ/ν 1.768 → 1.764, β/ν 0.130 → 0.1303, ν 0.963 → 0.966.

## q = 3 (peak-tracking only)

The routine is peak-tracking only, as in `CLAUDE.md`. There are no β_c runs. All files use fixed
sweeps and were generated on 2026-11-22.

**Parameters:**
- L = 24, 32, 64, 96, 128.
- n_therm = 1000, n_meas = 10000, meas_steps = 1.
- parallel_workers = 8, max_iters = 5.
- Seed β = 1.00, which is ln(1+√3) = 1.00505 truncated to 2 d.p.
- Bins: `min_E = -2*L*L`, delta_E = 1.

The npz layout is the same as for q = 2 run 2.

| File (`ConstantJ/q3/`) | Script and method | Contents |
|---|---|---|
| `run2_Cpeak.csv` + `_histograms.npz` | `fss_simulate.py 3 … C` | converged on the C peak; final-iteration histograms |
| `run2_chipeak.csv` + `_histograms.npz` | `fss_simulate.py 3 … chi` | converged on the χ peak |
| `run2_Dpeak.csv` + `_histograms.npz` | `fss_simulate.py 3 … D` | converged on the D peak |
| `run2_*_summary.csv` | `fss_histogram_analysis.py`, with edge-flagged workers dropped | per L: C, χ, M2 and D at each peak |

**Edge flags:** one worker at L = 128 in the C run (`Cpk`) and one at L = 128 in the D run
(`Dpk`). Both were dropped.

**Reproduce:** run from `Numba_Optimized/`:

```bash
/opt/miniconda3/envs/al_group_v2/bin/python fss_histogram_analysis.py 3 <out_dir> \
  C=../data/ConstantJ/q3/run2_Cpeak_histograms.npz \
  chi=../data/ConstantJ/q3/run2_chipeak_histograms.npz \
  D=../data/ConstantJ/q3/run2_Dpeak_histograms.npz
```

Add `Lmin=32` for the L ≥ 32 fits.

### q = 3 results (all L; errors are standard errors; σ deviation from exact; χ²/dof in brackets)

| Quantity (exact) | C peak | χ peak | D peak |
|---|---|---|---|
| α/ν, pure power law (0.4) | 0.467(12) 5.6σ [2.2] | 0.501(12) 8.1σ [3.6] | 0.520(11) 11.2σ [0.2] |
| γ/ν (26/15 = 1.7333) | 1.758(12) 2.1σ [0.2] | 1.763(6) 4.7σ [1.6] | 1.775(8) 5.0σ [0.7] |
| β/ν (2/15 = 0.1333) | 0.1325(70) 0.1σ [0.2] | 0.1275(25) 2.3σ [1.2] | 0.1275(86) 0.7σ [0.4] |
| ν (5/6 = 0.8333) | 0.829(13) 0.3σ [0.5] | 0.820(7) 1.9σ [1.8] | 0.821(6) 2.0σ [0.1] |

T_c from the peak shift, with 1/ν fixed to the D-peak value 1.2175 (exact T_c = 0.99497):

| Peak | T_c |
|---|---|
| C peak | 0.99500(16), 0.2σ |
| χ peak | 0.99508(8), 1.2σ |
| D peak | 0.99495(14), 0.2σ |

**On α/ν:** the pure power law c ~ L^(α/ν) overestimates α/ν at every peak. Adding a constant
background, c = A·L^(α/ν) + B, brings it in line:
- At the D peak, a free exponent gives α/ν = 0.40 ± 0.12 with B ≈ −1.7 [χ²/dof 0.1].
- With α/ν fixed to 0.4, all three peaks fit with B ≈ −1.3 to −1.7 [χ²/dof 1.9, 3.6 and 0.07 for
  the C, χ and D peaks].

The background fit is a scratch check only; it is not yet part of `fss_histogram_analysis.py`.

### q = 3 analysis update: background fit and L ≥ 32 default (2026-11-22)

`fss_histogram_analysis.py` has two changes:
- **Background fit:** it now also fits ln c = ln(A·L^(α/ν) + B), in log-log over all L.
- **Default L range:** for q = 3, 4 the two-parameter fits now default to `Lmin=32`, dropping
  L = 24. q = 2 keeps every L. The reproduce command above therefore gives these numbers by
  default.

Results, with the background fit over all L and the other fits over L ≥ 32:

| Quantity (exact) | C peak | χ peak | D peak |
|---|---|---|---|
| α/ν, pure power law, L ≥ 32 (0.4) | 0.434(18) 1.9σ [0.6] | 0.513(15) 7.5σ [4.2] | 0.515(15) 7.8σ [0.2] |
| α/ν, + background B, all L (0.4) | 0.28(13) 0.9σ [2.3] | 0.45(14) 0.3σ [5.3] | 0.43(12) 0.3σ [0.02] |
| γ/ν (1.7333) | 1.748(23) 0.6σ [0.1] | 1.761(9) 3.3σ [2.3] | 1.772(11) 3.4σ [1.0] |
| β/ν (0.1333) | 0.131(12) 0.2σ [0.3] | 0.1283(33) 1.5σ [1.7] | 0.128(12) 0.4σ [0.5] |
| ν (0.8333) | 0.842(26) 0.3σ [0.5] | 0.812(9) 2.4σ [1.7] | 0.819(9) 1.7σ [0.01] |

T_c from the peak shift, with 1/ν fixed to the D-peak value 1.2215 (exact T_c = 0.99497):

| Peak | T_c |
|---|---|
| C peak | 0.99499(21) |
| χ peak | 0.99510(9) |
| D peak | 0.99504(17) |

- **Background B:** every fit finds B < 0, which is why the pure power law overestimates α/ν.
- **Errors on the background α/ν:** ±0.12–0.14, so it shows consistency with 0.4 rather than
  measuring it precisely.

## q = 4 (peak-tracking only)

The routine and analysis defaults are the same as for q = 3: edge-flagged workers dropped, the
two-parameter fits over L ≥ 32, and the background fit over all L. All files use fixed sweeps and
were generated on 2026-11-22.

**Parameters:**
- L = 24, 32, 64, 96, 128.
- n_therm = 1000, n_meas = 10000, meas_steps = 1.
- parallel_workers = 8, max_iters = 5.
- Seed β = 1.09, which is ln(1+√4) = ln 3 = 1.09861 truncated to 2 d.p.
- Bins: `min_E = -2*L*L`, delta_E = 1.

| File (`ConstantJ/q4/`) | Script and method | Contents |
|---|---|---|
| `run2_Cpeak.csv` + `_histograms.npz` | `fss_simulate.py 4 … C` | converged on the C peak; final-iteration histograms |
| `run2_chipeak.csv` + `_histograms.npz` | `fss_simulate.py 4 … chi` | converged on the χ peak |
| `run2_Dpeak.csv` + `_histograms.npz` | `fss_simulate.py 4 … D` | converged on the D peak |
| `run2_*_summary.csv` | `fss_histogram_analysis.py` | per L: C, χ, M2 and D at each peak |

**Edge flags:** no worker's own peak was on the window edge.

**Reproduce:** the same command as for q = 3, with `4` and the `q4/` paths.

### q = 4 results (L ≥ 32; background fit over all L)

Errors are 1σ fit uncertainties, weighted by standard errors. The σ values are deviations from
exact, and the χ²/dof of each fit is in brackets.

| Quantity (exact) | C peak | χ peak | D peak |
|---|---|---|---|
| α/ν, pure power law (1) | 0.753(26) 9.6σ [4.4] | 0.767(25) 9.5σ [0.3] | 0.770(15) 15.8σ [3.5] |
| α/ν, + background B (1) | 0.81(11) 1.8σ [4.4] | 0.80(14) 1.4σ [0.3] | 0.81(10) 1.9σ [3.4] |
| γ/ν (1.75) | 1.782(19) 1.7σ [2.4] | 1.797(16) 2.8σ [0.2] | 1.812(11) 5.8σ [3.0] |
| β/ν (0.125) | 0.113(9) 1.3σ [1.5] | 0.1280(36) 0.8σ [1.3] | 0.117(12) 0.6σ [0.6] |
| ν (2/3) | 0.730(17) 3.6σ | 0.714(10) 4.6σ | 0.709(8) 5.2σ |

T_c from the peak shift, with 1/ν fixed to the D-peak value 1.4103 (exact T_c = 1/ln 3 = 0.91024):

| Peak | T_c |
|---|---|
| C peak | 0.91012(6), 2.0σ |
| χ peak | 0.91035(7), 1.7σ |
| D peak | 0.91009(10), 1.5σ |

**Log corrections (scratch check, not in the analysis script):** q = 4 has the known
multiplicative logarithmic corrections:
- c ~ L·(ln L)^(−3/2)
- χ ~ L^(7/4)·(ln L)^(−1/8)
- ⟨m²⟩ ~ L^(−1/4)·(ln L)^(1/8)
- D ~ L^(3/2)·(ln L)^(−3/4)

Dividing them out over-corrects at every peak, for L ≥ 32:

| Quantity | Without the correction | With the correction |
|---|---|---|
| α/ν | 0.75–0.77 | 1.12–1.14 |
| ν | 0.71–0.73 | 0.63–0.65 |
| γ/ν | 1.78–1.81 | 1.81–1.84 |

The exact values for α/ν and ν lie between the uncorrected and log-corrected fits. This is the
expected q = 4 behaviour at these L: subleading (ln ln L)/ln L terms are large, so the leading
correction alone does not fix it.

## Bimodal random bonds (`BimodalJ/`)

**Model:** P(J) = 0.5 δ(J − J1) + 0.5 δ(J − J2), with J2/J1 an integer. The folder name
`q{q}_r{r}` gives q and r = J2/J1. The model is self-dual, and the exact β_c solves
(e^(βJ1) − 1)(e^(βJ2) − 1) = q; `tools.bimodal_beta_c` computes it. T is in units of J1.

**Method:** `Numba_Optimized/random_simulate.py q J1 J2 out.csv method=C|chi|D`.
- Each L uses 15 disorder realizations, made by `tools.generate_bimodal_J` with
  `fixed_fraction=True`: exactly half the bonds are J1, at random positions.
- Realization r at size L uses seed 1000·L + r, so the C, χ and D runs see identical J
  configurations.
- Each realization is one worker. `converge_random_transition_temperature` (`random_bond.py`)
  converges it, seeded at the exact β_c truncated to 2 d.p.
  - A realization stops once its peak moves by less than the std of β_peak over all
    realizations, or after max_iters.
  - The npz flags realizations that stopped at max_iters (`L{L}_converged`).
- The realizations run as 9 parallel Numba threads.

**Parameters:**
- L = 24, 32, 64, 96, 128.
- n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5.

**Bins:** min_E = −L²(J1+J2), max_E = 0, delta_E = J1. Every energy is a multiple of J1, so
the reweighting is exact.

**npz layout:** for each L, the keys are:
- `L{L}_histograms`: shape (realizations, 4, n_bins).
- `L{L}_beta0`, `L{L}_central_energies` and `L{L}_seeds`.
- `L{L}_peaks`: β_peak, C, chi, M2 and D for each realization, from the run.
- `L{L}_n_iters` and `L{L}_converged`.

A `header` key holds the run parameters.

**Analysis:** `Numba_Optimized/random_fss_analysis.py q J1 J2 out_dir C=… chi=… D=…` writes the
`*_summary.csv` files. These contain two disorder averages at each peak:
- `*_avgpk`: each realization's own peak, averaged over realizations. Error std/√n; edge-flagged
  peaks dropped.
- `*_pkavg`: the peak of the realization-averaged curves, taken over the overlap of all windows.
  Errors are bootstrapped over realizations.

The figure is made by `Numba_Optimized/random_plot_peaks.py`.

### `BimodalJ/q2_r2/` (q = 2, J1 = 1, J2 = 2; generated 2026-11-23)

Exact β_c = 0.609378 (T_c = 1.641018); seed β = 0.60.

| File | Contents |
|---|---|
| `Cpeak.csv` + `_histograms.npz` + `_summary.csv` | converged on each realization's C peak |
| `chipeak.csv` + `_histograms.npz` + `_summary.csv` | converged on the χ peak |
| `Dpeak.csv` + `_histograms.npz` + `_summary.csv` | converged on the D peak |

**Flags:** 1–3 realizations per L, out of 15, stopped at max_iters: C run at L = 32, 96 and 128;
χ run at L = 128; D run at L = 24, 32 and 64. One realization's C peak at L = 128 was
edge-flagged and dropped.

**Results** (peak of average, all L; average of peaks within 0.4σ; deviation from 2D Ising):

| Quantity | C peak | χ peak | D peak |
|---|---|---|---|
| γ/ν (Ising 1.75) | 1.757(12) 0.6σ | 1.752(3) 0.6σ | 1.773(6) 3.9σ |
| β/ν (Ising 0.125) | 0.132(6) 1.3σ | 0.138(1) 11σ | 0.119(6) 1.0σ |
| ν (Ising 1) | 1.002(14) 0.1σ | 1.021(5) 4.7σ | 1.035(5) 7.0σ |
| c = a + b ln L, χ²/dof | 1.9 | 1.2 | 1.4 |
| T_c (1.641018) | 1.64118(75) 0.2σ | 1.64098(23) 0.2σ | 1.63834(63) 4.2σ |

- **Overall:** consistent with the random-bond Ising class, with ν = 1 and α = 0.
- **Heat capacity:** grows logarithmically. a + b·ln(1 + f·ln L), the random-bond Ising form,
  also fits, but leaves f unconstrained at these L (scratch check only), so the simple ln L form
  is used.
- **Outliers:** they repeat the uniform q = 2 pattern: β/ν at the χ peak, and ν and T_c from the
  D peak.
- **Figure:** `figures/bimodal_q2_r2_peak_tracking_fss.png`.
