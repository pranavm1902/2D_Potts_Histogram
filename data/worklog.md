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

### `BimodalJ/q3_r2/` (q = 3, J1 = 1, J2 = 2; generated 2026-11-23)

Same method, parameters and file set as `q2_r2/`: `{C,chi,D}peak.csv`, `_histograms.npz` and
`_summary.csv`. Run parameters are in each file's header.

`fits.txt` is the printed output of the command below, saved unedited. This table is
script-generated; per the no-hand-edited-data rule, prefer it to any hand-typed numbers.

```
python random_fss_analysis.py 3 1 2 <out_dir> C=Cpeak_histograms.npz chi=chipeak_histograms.npz D=Dpeak_histograms.npz
```

Reading: ν comes out between the pure q = 3 value (5/6) and 1 at all three peaks. This is
likely an incomplete crossover to the random fixed point at this weak disorder. The heat
capacity is consistent with a + b ln L at the C and D peaks.

Run header (from `Cpeak_histograms.npz`):

```
q = 3, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 15 (one worker each, 9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.6931471805599452; seed beta = 0.69 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak; *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 64: 2 realizations stopped at max_iters
NOTE C run, L = 96: 1 realizations stopped at max_iters
NOTE D run, L = 24: 1 realizations stopped at max_iters
NOTE D run, L = 64: 1 realizations stopped at max_iters
NOTE D run, L = 96: 2 realizations stopped at max_iters

q = 3, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         1.8673 +- 0.0687 [1.13]         1.8643 +- 0.0685 [1.41]         1.7282 +- 0.0617 [1.87]         1.7095 +- 0.0608 [2.22]         1.6060 +- 0.0656 [0.38]         1.5928 +- 0.0667 [0.29]
alpha/nu               -         0.3399 +- 0.0121 [3.92]         0.3401 +- 0.0122 [4.66]         0.3384 +- 0.0119 [0.09]         0.3360 +- 0.0118 [0.20]         0.3601 +- 0.0149 [3.07]         0.3596 +- 0.0154 [2.93]
alpha/nu (+B)          -         0.0161 +- 0.1293 [1.47]         0.0197 +- 0.1276 [1.94]         0.1737 +- 0.1305 [1.05]         0.1986 +- 0.1281 [1.11]         0.0002 +- 0.1130 [0.44]         0.0002 +- 0.1530 [0.33]
gamma/nu          1.7500   1.7043 +- 0.0185 (2.5) [2.94]   1.7062 +- 0.0201 (2.2) [3.65]   1.7165 +- 0.0112 (3.0) [1.07]   1.7140 +- 0.0115 (3.1) [0.58]   1.7381 +- 0.0132 (0.9) [1.92]   1.7386 +- 0.0139 (0.8) [1.82]
beta/nu           0.1250   0.1318 +- 0.0093 (0.7) [1.18]   0.1304 +- 0.0087 (0.6) [2.37]   0.1429 +- 0.0031 (5.7) [0.33]   0.1416 +- 0.0032 (5.1) [0.09]   0.1226 +- 0.0076 (0.3) [0.84]   0.1190 +- 0.0077 (0.8) [0.52]
1/nu              1.0000   1.0834 +- 0.0207 (4.0) [3.05]   1.0829 +- 0.0216 (3.8) [4.56]   1.1023 +- 0.0118 (8.6) [0.17]   1.1003 +- 0.0119 (8.4) [0.11]   1.0835 +- 0.0133 (6.3) [1.33]   1.0812 +- 0.0140 (5.8) [1.62]
nu = 1/(1/nu)     1.0000          0.9230 +- 0.0176 (4.4)          0.9234 +- 0.0184 (4.2)          0.9072 +- 0.0097 (9.5)          0.9089 +- 0.0098 (9.3)          0.9230 +- 0.0113 (6.8)          0.9249 +- 0.0120 (6.3)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 1.442695
  C / avg of peaks     T_c = 1.442014 +- 0.000379 (1.8 sig) [1.63]
  C / peak of avg      T_c = 1.441817 +- 0.000353 (2.5 sig) [2.77]
  chi / avg of peaks   T_c = 1.442843 +- 0.000243 (0.6 sig) [0.22]
  chi / peak of avg    T_c = 1.442768 +- 0.000233 (0.3 sig) [0.46]
  D / avg of peaks     T_c = 1.441871 +- 0.000442 (1.9 sig) [1.02]
  D / peak of avg      T_c = 1.441605 +- 0.000422 (2.6 sig) [0.72]
```

### `BimodalJ/q2_r2/fits.txt` (script-generated fit table for q = 2, r = 2)

This is the printed output of `random_fss_analysis.py 2 1 2 …` on the `q2_r2` histograms,
saved unedited. It supersedes the hand-typed q2_r2 results table above.

```
NOTE C run, L = 32: 1 realizations stopped at max_iters
NOTE C run, L = 96: 1 realizations stopped at max_iters
NOTE C run, L = 128: 3 realizations stopped at max_iters
NOTE C run, L = 128: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE chi run, L = 128: 1 realizations stopped at max_iters
NOTE D run, L = 24: 2 realizations stopped at max_iters
NOTE D run, L = 32: 1 realizations stopped at max_iters
NOTE D run, L = 64: 2 realizations stopped at max_iters

q = 2, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 24
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         0.3682 +- 0.0089 [1.62]         0.3615 +- 0.0091 [1.89]         0.3663 +- 0.0075 [1.31]         0.3661 +- 0.0077 [1.22]         0.3995 +- 0.0070 [0.83]         0.3923 +- 0.0078 [1.35]
alpha/nu               -         0.2041 +- 0.0050 [4.40]         0.2007 +- 0.0050 [5.03]         0.2158 +- 0.0043 [4.04]         0.2158 +- 0.0045 [3.79]         0.2677 +- 0.0046 [5.91]         0.2647 +- 0.0050 [6.57]
gamma/nu          1.7500   1.7575 +- 0.0125 (0.6) [1.84]   1.7572 +- 0.0124 (0.6) [1.77]   1.7524 +- 0.0031 (0.8) [0.50]   1.7519 +- 0.0032 (0.6) [0.48]   1.7712 +- 0.0058 (3.7) [0.80]   1.7729 +- 0.0059 (3.9) [0.81]
beta/nu           0.1250   0.1347 +- 0.0056 (1.8) [1.68]   0.1324 +- 0.0056 (1.3) [1.65]  0.1385 +- 0.0012 (11.6) [3.51]  0.1383 +- 0.0012 (11.1) [3.42]   0.1190 +- 0.0060 (1.0) [0.39]   0.1192 +- 0.0060 (1.0) [0.31]
1/nu              1.0000   1.0066 +- 0.0142 (0.5) [2.00]   0.9980 +- 0.0142 (0.1) [2.20]   0.9800 +- 0.0042 (4.8) [0.84]   0.9794 +- 0.0043 (4.8) [0.82]   0.9689 +- 0.0045 (6.9) [0.80]   0.9659 +- 0.0047 (7.2) [0.69]
nu = 1/(1/nu)     1.0000          0.9935 +- 0.0140 (0.5)          1.0020 +- 0.0143 (0.1)          1.0204 +- 0.0043 (4.7)          1.0211 +- 0.0045 (4.7)          1.0321 +- 0.0048 (6.7)          1.0353 +- 0.0051 (7.0)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 1.641018
  C / avg of peaks     T_c = 1.641493 +- 0.000757 (0.6 sig) [2.04]
  C / peak of avg      T_c = 1.641179 +- 0.000747 (0.2 sig) [1.85]
  chi / avg of peaks   T_c = 1.641076 +- 0.000222 (0.3 sig) [1.32]
  chi / peak of avg    T_c = 1.640979 +- 0.000226 (0.2 sig) [1.20]
  D / avg of peaks     T_c = 1.638595 +- 0.000624 (3.9 sig) [1.67]
  D / peak of avg      T_c = 1.638343 +- 0.000633 (4.2 sig) [1.78]
```

### `BimodalJ/q2_r5/` (q = 2, J1 = 1, J2 = 5; generated 2026-11-23)

This is a stronger-disorder sanity check. The method and file set are the same as `q2_r2/`,
and each file's header holds its run parameters. `fits.txt` is the printed output of
`random_fss_analysis.py 2 1 5 …`, saved unedited.

Caveats at this disorder strength:
- **Peak of average:** unreliable at the C and D peaks. The realizations' peaks scatter by
  more than their reweighting windows, so the windows don't overlap at L = 96, and at L = 64 and
  128 the averaged peak is on the edge of the overlap. Use the average of peaks for C and D. At
  the χ peak both schemes agree.
- **Noisier data:** more realizations stopped at max_iters and more peaks were edge-flagged than
  at r = 2. 15 realizations are not enough here.
- **Reading:** the χ peak gives Ising γ/ν and the exact T_c. The effective ν comes out above 1
  at every peak, plausibly from the log corrections of the random-bond Ising model, which grow
  with disorder.
- **Decision:** further runs focus on r = 2.

Run header (from `Cpeak_histograms.npz`):

```
q = 2, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 15 (one worker each, 9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.35039822043551655; seed beta = 0.35 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak; *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 24: 1 realizations stopped at max_iters
NOTE C run, L = 24: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 64: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 2 realizations stopped at max_iters
NOTE C run, L = 128: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: peak of averaged C is on the edge of the window overlap
NOTE D run, L = 24: 1 realizations stopped at max_iters
NOTE D run, L = 32: 1 realizations stopped at max_iters
NOTE D run, L = 32: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 64: 3 realizations stopped at max_iters
NOTE D run, L = 64: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 64: peak of averaged D is on the edge of the window overlap
NOTE D run, L = 96: 2 realizations stopped at max_iters
NOTE D run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 128: peak of averaged D is on the edge of the window overlap

q = 2, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 24
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         0.1361 +- 0.0089 [0.73]         0.1276 +- 0.0119 [0.95]         0.1313 +- 0.0068 [1.48]         0.1269 +- 0.0072 [1.70]         0.1680 +- 0.0066 [1.56]         0.1499 +- 0.0073 [7.56]
alpha/nu               -         0.1264 +- 0.0083 [1.07]         0.1203 +- 0.0112 [1.42]         0.1254 +- 0.0066 [2.30]         0.1219 +- 0.0071 [2.43]         0.1783 +- 0.0069 [2.73]        0.1603 +- 0.0076 [10.34]
gamma/nu          1.7500   1.6915 +- 0.0215 (2.7) [0.39]   1.7876 +- 0.0185 (2.0) [2.19]   1.7573 +- 0.0086 (0.8) [1.01]   1.7527 +- 0.0090 (0.3) [1.28]   1.8023 +- 0.0125 (4.2) [2.64]  1.7748 +- 0.0089 (2.8) [11.18]
beta/nu           0.1250   0.1009 +- 0.0081 (3.0) [1.42]   0.1540 +- 0.0073 (4.0) [4.08]   0.1440 +- 0.0026 (7.3) [3.15]   0.1445 +- 0.0026 (7.6) [2.83]   0.0991 +- 0.0091 (2.9) [1.86]  0.1253 +- 0.0078 (0.0) [11.50]
1/nu              1.0000   0.8692 +- 0.0210 (6.2) [0.45]   0.9553 +- 0.0226 (2.0) [1.03]  0.9120 +- 0.0081 (10.9) [0.16]  0.9097 +- 0.0088 (10.3) [0.17]  0.8791 +- 0.0088 (13.8) [0.47]  0.8763 +- 0.0102 (12.1) [0.03]
nu = 1/(1/nu)     1.0000          1.1505 +- 0.0278 (5.4)          1.0468 +- 0.0247 (1.9)          1.0965 +- 0.0097 (9.9)          1.0993 +- 0.0106 (9.4)         1.1375 +- 0.0114 (12.1)         1.1412 +- 0.0133 (10.6)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 2.853896
  C / avg of peaks     T_c = 2.842433 +- 0.003064 (3.7 sig) [1.75]
  C / peak of avg      T_c = 2.876232 +- 0.001012 (22.1 sig) [83.49]
  chi / avg of peaks   T_c = 2.852203 +- 0.002164 (0.8 sig) [1.97]
  chi / peak of avg    T_c = 2.851829 +- 0.002116 (1.0 sig) [2.30]
  D / avg of peaks     T_c = 2.836209 +- 0.003471 (5.1 sig) [2.12]
  D / peak of avg      T_c = 2.914596 +- 0.001630 (37.2 sig) [909.68]
```

### `BimodalJ/q2_r2_n45/` (q = 2, J1 = 1, J2 = 2, 45 realizations; generated 2026-11-23)

Same as `q2_r2/` but with 45 disorder realizations per L instead of 15. The default seeds
(1000·L + r) were used, so realizations 0–14 are the same J configurations as in `q2_r2/`. This
dataset is a superset with independent thermal runs and should not be pooled with `q2_r2/`.
`fits.txt` is the printed output of `random_fss_analysis.py 2 1 2 …`, saved unedited.

- **Precision and stability:** the errors shrink by about √3. The central values agree with the
  15-realization run within its errors.
- **Systematic offsets:** the remaining deviations from Ising are estimator-dependent offsets
  that more realizations don't remove: β/ν at the C and χ peaks, and ν and T_c at the D peak. The
  uniform q = 2 runs at the same L show the same offsets, so these are finite-size effects of the
  estimators.

Run header (from `Cpeak_histograms.npz`):

```
q = 2, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 45 (one worker each, 9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.6093778634360062; seed beta = 0.6 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak; *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 24: 3 realizations stopped at max_iters
NOTE C run, L = 32: 2 realizations stopped at max_iters
NOTE C run, L = 64: 5 realizations stopped at max_iters
NOTE C run, L = 64: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 96: 4 realizations stopped at max_iters
NOTE C run, L = 96: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 10 realizations stopped at max_iters
NOTE chi run, L = 24: 1 realizations stopped at max_iters
NOTE chi run, L = 64: 1 realizations stopped at max_iters
NOTE chi run, L = 128: 2 realizations stopped at max_iters
NOTE D run, L = 24: 5 realizations stopped at max_iters
NOTE D run, L = 32: 10 realizations stopped at max_iters
NOTE D run, L = 64: 2 realizations stopped at max_iters
NOTE D run, L = 96: 1 realizations stopped at max_iters
NOTE D run, L = 128: 2 realizations stopped at max_iters

q = 2, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 24
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         0.3747 +- 0.0051 [1.99]         0.3713 +- 0.0053 [4.36]         0.3790 +- 0.0047 [0.99]         0.3788 +- 0.0047 [1.02]         0.3953 +- 0.0047 [2.64]         0.3918 +- 0.0046 [3.17]
alpha/nu               -         0.2061 +- 0.0028 [7.74]        0.2031 +- 0.0028 [17.05]         0.2232 +- 0.0027 [9.15]         0.2233 +- 0.0027 [9.31]        0.2630 +- 0.0031 [15.98]        0.2622 +- 0.0031 [17.63]
gamma/nu          1.7500   1.7630 +- 0.0061 (2.1) [0.99]   1.7644 +- 0.0073 (2.0) [2.13]   1.7598 +- 0.0019 (5.1) [0.19]   1.7598 +- 0.0020 (5.0) [0.18]   1.7748 +- 0.0033 (7.5) [5.40]   1.7747 +- 0.0033 (7.6) [5.89]
beta/nu           0.1250   0.1342 +- 0.0032 (2.9) [1.20]   0.1331 +- 0.0036 (2.2) [2.79]  0.1338 +- 0.0007 (12.0) [0.88]  0.1338 +- 0.0008 (11.3) [0.49]   0.1169 +- 0.0032 (2.6) [2.24]   0.1173 +- 0.0031 (2.5) [2.92]
1/nu              1.0000   1.0084 +- 0.0076 (1.1) [0.55]   1.0030 +- 0.0082 (0.4) [1.50]   0.9827 +- 0.0027 (6.3) [0.15]   0.9827 +- 0.0027 (6.4) [0.17]  0.9653 +- 0.0026 (13.1) [1.10]  0.9640 +- 0.0026 (13.6) [0.75]
nu = 1/(1/nu)     1.0000          0.9917 +- 0.0075 (1.1)          0.9970 +- 0.0081 (0.4)          1.0176 +- 0.0028 (6.2)          1.0176 +- 0.0028 (6.3)         1.0359 +- 0.0028 (12.7)         1.0374 +- 0.0028 (13.1)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 1.641018
  C / avg of peaks     T_c = 1.641629 +- 0.000392 (1.6 sig) [1.57]
  C / peak of avg      T_c = 1.641285 +- 0.000412 (0.6 sig) [3.37]
  chi / avg of peaks   T_c = 1.640660 +- 0.000123 (2.9 sig) [0.17]
  chi / peak of avg    T_c = 1.640621 +- 0.000127 (3.1 sig) [0.20]
  D / avg of peaks     T_c = 1.638434 +- 0.000329 (7.9 sig) [10.08]
  D / peak of avg      T_c = 1.638489 +- 0.000323 (7.8 sig) [11.86]
```

### `BimodalJ/q3_r2_n45/` (q = 3, J1 = 1, J2 = 2, 45 realizations; generated 2026-11-23)

Same as `q3_r2/` but with 45 disorder realizations per L instead of 15. The default seeds were
used, so realizations 0–14 are the same J configurations as in `q3_r2/`. This dataset is a
superset and should not be pooled with `q3_r2/`. `fits.txt` is the printed output of
`random_fss_analysis.py 3 1 2 …`, saved unedited. The figure is
`figures/bimodal_q3_r2_n45_peak_tracking_fss.png`, which uses the average of peaks.

Reading:
- **Heat capacity:** grows like a + b ln L at all three peaks. The power-law-plus-background fit
  gives α/ν consistent with 0.
- **ν:** below 1 at every peak, and below the q = 2 bimodal values from the same estimators at
  the same L.
- **γ/ν and β/ν:** lie between the pure q = 3 and Ising values.
- **Interpretation:** consistent with an incomplete crossover to the random fixed point at
  r = 2 and L ≤ 128.
- **C-peak estimator:** the least stable. Its values moved more than their error bars between 15
  and 45 realizations.

Run header (from `Cpeak_histograms.npz`):

```
q = 3, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 45 (one worker each, 9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.6931471805599452; seed beta = 0.69 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak; *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 24: 1 realizations stopped at max_iters
NOTE C run, L = 24: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 32: 1 realizations stopped at max_iters
NOTE C run, L = 64: 3 realizations stopped at max_iters
NOTE C run, L = 96: 1 realizations stopped at max_iters
NOTE C run, L = 128: 3 realizations stopped at max_iters
NOTE C run, L = 128: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE chi run, L = 32: 1 realizations stopped at max_iters
NOTE D run, L = 24: 3 realizations stopped at max_iters
NOTE D run, L = 32: 1 realizations stopped at max_iters
NOTE D run, L = 64: 4 realizations stopped at max_iters
NOTE D run, L = 128: 1 realizations stopped at max_iters

q = 3, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         1.8916 +- 0.0521 [0.95]         1.8567 +- 0.0538 [0.99]         1.7627 +- 0.0434 [1.68]         1.7481 +- 0.0438 [1.88]         1.6194 +- 0.0347 [0.02]         1.5889 +- 0.0358 [0.00]
alpha/nu               -         0.3425 +- 0.0097 [6.86]         0.3359 +- 0.0101 [6.95]         0.3402 +- 0.0083 [4.80]         0.3373 +- 0.0084 [4.86]         0.3610 +- 0.0076 [4.34]         0.3575 +- 0.0078 [3.98]
alpha/nu (+B)          -         0.0009 +- 0.0914 [1.42]         0.0004 +- 0.1090 [1.17]         0.0909 +- 0.0894 [2.02]         0.0865 +- 0.0897 [2.15]         0.0003 +- 0.0827 [0.14]         0.0003 +- 0.1098 [0.19]
gamma/nu          1.7500   1.7459 +- 0.0120 (0.3) [2.80]   1.7475 +- 0.0123 (0.2) [2.17]   1.7283 +- 0.0063 (3.4) [0.72]   1.7256 +- 0.0064 (3.8) [0.74]   1.7346 +- 0.0069 (2.2) [0.11]   1.7351 +- 0.0069 (2.2) [0.16]
beta/nu           0.1250   0.1520 +- 0.0051 (5.3) [3.79]   0.1527 +- 0.0047 (5.9) [2.82]   0.1419 +- 0.0017 (9.8) [0.11]   0.1402 +- 0.0016 (9.3) [0.03]   0.1287 +- 0.0053 (0.7) [0.06]   0.1269 +- 0.0051 (0.4) [0.01]
1/nu              1.0000   1.1480 +- 0.0153 (9.7) [4.68]   1.1416 +- 0.0154 (9.2) [3.62]  1.1088 +- 0.0074 (14.7) [1.96]  1.1061 +- 0.0076 (14.0) [2.05]  1.0898 +- 0.0072 (12.5) [1.20]  1.0853 +- 0.0073 (11.7) [0.99]
nu = 1/(1/nu)     1.0000         0.8711 +- 0.0116 (11.1)         0.8760 +- 0.0118 (10.5)         0.9019 +- 0.0060 (16.3)         0.9041 +- 0.0062 (15.5)         0.9176 +- 0.0060 (13.7)         0.9214 +- 0.0062 (12.7)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 1.442695
  C / avg of peaks     T_c = 1.443145 +- 0.000219 (2.1 sig) [3.76]
  C / peak of avg      T_c = 1.443152 +- 0.000199 (2.3 sig) [2.95]
  chi / avg of peaks   T_c = 1.442759 +- 0.000134 (0.5 sig) [0.30]
  chi / peak of avg    T_c = 1.442632 +- 0.000134 (0.5 sig) [0.40]
  D / avg of peaks     T_c = 1.442162 +- 0.000238 (2.2 sig) [0.17]
  D / peak of avg      T_c = 1.441981 +- 0.000225 (3.2 sig) [0.89]
```

### `BimodalJ/q5_r2_n45/` (q = 5, J1 = 1, J2 = 2, 45 realizations; generated 2026-11-23)

Same method and file set as the other `_n45` runs. Pure q = 5 is weakly first order. `fits.txt`
is the printed output of `random_fss_analysis.py 5 1 2 …`, saved unedited. The figure is
`figures/bimodal_q5_r2_n45_peak_tracking_fss.png`, which uses the average of peaks.

Reading:
- **T_c:** agrees with the exact self-dual value at all three peaks.
- **Exponents:** not Ising at these L. γ/ν and ν are well below their Ising values at every
  peak, β/ν differs between peaks, and hyperscaling holds at the χ and D peaks but not at the C
  peak.
- **Interpretation:** effective exponents far from the random fixed point at r = 2 and L ≤ 128.

Run header (from `Cpeak_histograms.npz`):

```
q = 5, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 45 (one worker each, 9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.8073221875617985; seed beta = 0.8 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak; *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 24: 1 realizations stopped at max_iters
NOTE C run, L = 96: 4 realizations stopped at max_iters
NOTE C run, L = 96: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: 5 realizations stopped at max_iters
NOTE C run, L = 128: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 128: 1 realizations stopped at max_iters
NOTE chi run, L = 128: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 32: 1 realizations stopped at max_iters
NOTE D run, L = 96: peak of averaged D is on the edge of the window overlap
NOTE D run, L = 128: 1 realizations stopped at max_iters
NOTE D run, L = 128: reweighting windows do not overlap; no peak of avg

q = 5, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         8.4766 +- 0.4385 [0.30]         7.8770 +- 0.5437 [0.00]         8.9125 +- 0.4093 [0.03]         8.6596 +- 0.5253 [0.20]         7.1512 +- 0.3140 [0.02]         6.3703 +- 0.3179 [1.98]
alpha/nu               -         0.4506 +- 0.0214 [0.65]         0.4467 +- 0.0285 [0.70]         0.4773 +- 0.0197 [1.27]         0.4954 +- 0.0266 [0.26]         0.4910 +- 0.0194 [1.63]         0.4614 +- 0.0213 [6.16]
alpha/nu (+B)          -         0.0004 +- 0.2514 [0.50]         0.0003 +- 0.2519 [0.62]         0.1009 +- 0.1477 [0.05]         0.1044 +- 0.2014 [0.08]         0.0804 +- 0.1427 [0.04]         0.0003 +- 0.0973 [2.00]
gamma/nu          1.7500   1.5693 +- 0.0221 (8.2) [0.09]   1.5642 +- 0.0303 (6.1) [0.03]   1.6166 +- 0.0170 (7.8) [0.58]   1.6149 +- 0.0246 (5.5) [0.02]   1.6112 +- 0.0188 (7.4) [0.98]   1.5897 +- 0.0200 (8.0) [1.53]
beta/nu           0.1250   0.1313 +- 0.0081 (0.8) [0.59]   0.1192 +- 0.0116 (0.5) [1.72]   0.1654 +- 0.0047 (8.6) [3.31]   0.1492 +- 0.0053 (4.5) [2.72]   0.1741 +- 0.0102 (4.8) [1.52]   0.1656 +- 0.0121 (3.4) [0.82]
1/nu              1.0000   1.1295 +- 0.0245 (5.3) [0.08]   1.1156 +- 0.0367 (3.1) [0.06]  1.1816 +- 0.0167 (10.9) [0.42]   1.1824 +- 0.0236 (7.7) [0.01]   1.1670 +- 0.0186 (9.0) [1.11]   1.1551 +- 0.0243 (6.4) [1.98]
nu = 1/(1/nu)     1.0000          0.8854 +- 0.0192 (6.0)          0.8964 +- 0.0295 (3.5)         0.8463 +- 0.0120 (12.8)          0.8458 +- 0.0169 (9.1)         0.8569 +- 0.0137 (10.5)          0.8657 +- 0.0182 (7.4)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 1.238663
  C / avg of peaks     T_c = 1.238442 +- 0.000193 (1.1 sig) [1.86]
  C / peak of avg      T_c = 1.238028 +- 0.000317 (2.0 sig) [3.75]
  chi / avg of peaks   T_c = 1.238977 +- 0.000150 (2.1 sig) [2.97]
  chi / peak of avg    T_c = 1.238515 +- 0.000160 (0.9 sig) [6.55]
  D / avg of peaks     T_c = 1.239189 +- 0.000241 (2.2 sig) [1.54]
  D / peak of avg      T_c = 1.238910 +- 0.000146 (1.7 sig) [3.91]
```

### `BimodalJ/q8_r2_n20_m1e5/` (q = 8, J1 = 1, J2 = 2; C peak only; generated 2026-11-23)

This is the comparison run for Chen, Ferrenberg & Landau, PRE 52, 1377 (1995), who used q = 8
with r = 2 and L ≤ 128.
- **Realizations:** 20 disorder realizations, one worker each.
- **Run length:** n_meas = 1e5 sweeps with meas_steps = 3, i.e. 10× the standard run length,
  giving 33,334 recorded measurements per histogram.
- **Runs:** only the C-peak run was made, at the user's request to save time, so there are no
  χ- or D-peak files.

Files:
- **`Cpeak.csv`, `Cpeak_histograms.npz`, `Cpeak_summary.csv`:** same format as the other bimodal
  runs.
- **`fits.txt`:** printed output of `random_fss_analysis.py 8 1 2 … C=Cpeak_histograms.npz`, saved
  unedited. It has only the C-peak columns, and its T_c block is empty because there is no
  D-peak run.
- **`diagnostics.txt`:** printed output of
  `random_peak_diagnostics.py 8 1 2 peak=C histograms=… summary=…`, saved unedited. It contains:
  - T_c from the C-peak shift, with 1/ν from D at the C peak;
  - the fluctuation fraction (⟨m²⟩ − ⟨m⟩²)/⟨m²⟩ per L;
  - double-peaked P(E) counts.

Why this run: the earlier q = 8 runs with 1e4 sweeps (1 worker × 45 realizations, and 5 workers ×
20, both kept only in the scratchpad) were under-sampled:
- Workers with identical J and β disagreed 3–10× more than uniform-J workers.
- Many P(E) were double-peaked.
- γ/ν came out about 1.3, hyperscaling failed, and T_c was 6–7σ low.

Reading:
- **Fixed by the 10× longer runs:** strictly double-peaked P(E) disappear (consistent with Chen
  et al.). β/ν and ν are Ising-like, and T_c is 2.5σ from exact.
- **Not fixed:** γ/ν is still about 1.34 and hyperscaling still fails. The fluctuation fraction
  falls with L (flat at about 0.10 for q = 2 and 3) and was still rising with run length at
  L ≥ 64, so χ may not be converged in run length yet.

Run header (from `Cpeak_histograms.npz`):

```
q = 8, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 20, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 3, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.9201852712982231; seed beta = 0.92 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg

q = 8, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -        25.1357 +- 3.2107 [1.36]                nan +- nan [nan]
alpha/nu               -         0.4782 +- 0.0544 [2.39]                nan +- nan [nan]
alpha/nu (+B)          -         0.0003 +- 0.2033 [1.45]                nan +- nan [nan]
gamma/nu          1.7500   1.3351 +- 0.0581 (7.1) [1.22]                nan +- nan [nan]
beta/nu           0.1250   0.1172 +- 0.0134 (0.6) [0.35]                nan +- nan [nan]
1/nu              1.0000   1.0426 +- 0.0554 (0.8) [1.49]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          0.9591 +- 0.0510 (0.8)                nan +- nan (nan)
```

`diagnostics.txt`:

```
q = 8, J1 = 1.0, J2 = 2.0; C peak, average of peaks, fits over L >= 32
1/nu from D at the C peak = 1.0426 +- 0.0554 [chi2_red 1.49]
T_c = 1.085985 +- 0.000300  (exact self-dual T_c = 1.086738, deviation 2.5 sigma) [chi2_red 3.03]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1811; double-peaked 8/20 (dip < 80%), 0/20 (dip < 50%)
  L =  32: fluctuation fraction 0.1725; double-peaked 6/20 (dip < 80%), 0/20 (dip < 50%)
  L =  64: fluctuation fraction 0.1393; double-peaked 7/20 (dip < 80%), 0/20 (dip < 50%)
  L =  96: fluctuation fraction 0.1034; double-peaked 0/20 (dip < 80%), 0/20 (dip < 50%)
  L = 128: fluctuation fraction 0.0928; double-peaked 1/20 (dip < 80%), 0/20 (dip < 50%)
```

### `BimodalJ/q6_r5_n18_m1e5/` (q = 6, J1 = 1, J2 = 5; C peak only; generated 2026-11-23)

A sanity check that the random-bond routine recovers Ising-like exponents for a q > 4 model when
the disorder is strong. The pure q = 6 transition is first-order with a correlation length at T_c
of about 160 lattice spacings, above L_max = 128, so the stronger disorder r = 5 was chosen
(the user's choice) to speed the crossover to the random fixed point.
- **Realizations:** 18 disorder realizations, one worker each (two full rounds on 9 threads).
- **Run length:** n_therm = 1e3, n_meas = 1e5 sweeps with meas_steps = 5, i.e. 20,000 recorded
  measurements per histogram.
- **Runs:** only the C-peak run, so there are no χ- or D-peak files.
- **Seeds:** 1000·L + r as usual; no other run uses J2 = 5 with q = 6.

Files:
- **`Cpeak.csv`, `Cpeak_histograms.npz`, `Cpeak_summary.csv`:** same format as the other bimodal
  runs. `Cpeak.csv` and `Cpeak_histograms.npz` from `random_simulate.py 6 1 5 Cpeak.csv method=C
  n_realizations=18 workers=1 n_threads=9 n_meas=1e5 meas_steps=5`; `Cpeak_summary.csv` from
  `random_fss_analysis.py`.
- **`fits.txt`:** printed output of `random_fss_analysis.py 6 1 5 … C=Cpeak_histograms.npz`, saved
  unedited. Only the C-peak columns; its T_c block is empty because there is no D-peak run.
- **`diagnostics.txt`:** printed output of
  `random_peak_diagnostics.py 6 1 5 peak=C histograms=… summary=…`, saved unedited (T_c with 1/ν
  from D at the C peak, fluctuation fraction per L, double-peaked P(E) counts).
- **Figure:** `figures/bimodal_q6_r5_n18_m1e5_Cpeak_fss.png`, from
  `random_plot_peaks.py 6 1 5 … C=Cpeak_summary.csv`.

Reading (numbers in the tables below): γ/ν, β/ν and ν are within 2σ of 2D Ising, hyperscaling
γ/ν + 2β/ν = 2 holds within errors, the fluctuation fraction is flat in L, no P(E) is
double-peaked, and T_c agrees with the exact self-dual value. The peak of the realization-averaged
curves is missing at L ≥ 64 because the reweighting windows do not overlap at r = 5 (cross-check
only). Compared with `q8_r2_n20_m1e5/`, which used the same code and run length, this suggests
the q = 8, r = 2 shortfall in γ/ν is incomplete crossover rather than sampling, though q and r
both differ between the two runs.

Run header (from `Cpeak_histograms.npz`):

```
q = 6, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 18, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 5, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.4764652841037926; seed beta = 0.47 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/a4a80e01-4f11-42d2-a907-1ef5622670ab/scratchpad/q6_r5_n18_m1e5/Cpeak_summary.csv

q = 6, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -         1.3961 +- 0.2003 [0.96]                nan +- nan [nan]
alpha/nu               -         0.2385 +- 0.0346 [1.08]                nan +- nan [nan]
alpha/nu (+B)          -         0.0866 +- 0.5531 [1.05]                nan +- nan [nan]
gamma/nu          1.7500   1.6802 +- 0.0500 (1.4) [0.18]                nan +- nan [nan]
beta/nu           0.1250   0.1488 +- 0.0128 (1.9) [1.09]                nan +- nan [nan]
1/nu              1.0000   1.0428 +- 0.0445 (1.0) [0.40]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          0.9590 +- 0.0410 (1.0)                nan +- nan (nan)
```

`diagnostics.txt`:

```
q = 6, J1 = 1.0, J2 = 5.0; C peak, average of peaks, fits over L >= 32
1/nu from D at the C peak = 1.0428 +- 0.0445 [chi2_red 0.40]
T_c = 2.099113 +- 0.002292  (exact self-dual T_c = 2.098789, deviation 0.1 sigma) [chi2_red 0.57]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1102; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L =  32: fluctuation fraction 0.0979; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L =  64: fluctuation fraction 0.0949; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L =  96: fluctuation fraction 0.0907; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L = 128: fluctuation fraction 0.0973; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
```

### `BimodalJ/q5_r5_n18_m1e5/` (q = 5, J1 = 1, J2 = 5; C peak only; generated 2026-11-23)

A second attempt at q = 5 with stronger disorder. The r = 2 run (`q5_r2_n45/`) gave ν and γ/ν well
below Ising, read as incomplete crossover: the pure q = 5 transition is only weakly first-order
(correlation length at T_c of about 2500 lattice spacings), so at L ≤ 128 it still looks nearly
continuous. Same settings as `q6_r5_n18_m1e5/`.
- **Realizations:** 18 disorder realizations, one worker each (two full rounds on 9 threads).
- **Run length:** n_therm = 1e3, n_meas = 1e5 sweeps with meas_steps = 5, i.e. 20,000 recorded
  measurements per histogram. Note that `q5_r2_n45/` used the standard n_meas = 1e4, meas_steps = 1,
  so run length differs between the two q = 5 datasets as well as r.
- **Runs:** only the C-peak run, so there are no χ- or D-peak files.
- **Seeds:** 1000·L + r as usual; no other run uses J2 = 5 with q = 5.

Files:
- **`Cpeak.csv`, `Cpeak_histograms.npz`, `Cpeak_summary.csv`:** same format as the other bimodal
  runs. `Cpeak.csv` and `Cpeak_histograms.npz` from `random_simulate.py 5 1 5 Cpeak.csv method=C
  n_realizations=18 workers=1 n_threads=9 n_meas=1e5 meas_steps=5`; `Cpeak_summary.csv` from
  `random_fss_analysis.py`.
- **`fits.txt`:** printed output of `random_fss_analysis.py 5 1 5 … C=Cpeak_histograms.npz`, saved
  unedited. Only the C-peak columns; its T_c block is empty because there is no D-peak run.
- **`diagnostics.txt`:** printed output of
  `random_peak_diagnostics.py 5 1 5 peak=C histograms=… summary=…`, saved unedited (T_c with 1/ν
  from D at the C peak, fluctuation fraction per L, double-peaked P(E) counts).
- **Figure:** `figures/bimodal_q5_r5_n18_m1e5_Cpeak_fss.png`, from
  `random_plot_peaks.py 5 1 5 … C=Cpeak_summary.csv`.

Reading (numbers in the tables below): ν and β/ν agree with 2D Ising, γ/ν is within 2σ, and
hyperscaling holds within errors, in contrast to `q5_r2_n45/`. No P(E) is double-peaked, the
fluctuation fraction drifts only slightly with L, and T_c agrees with the exact self-dual value.
The peak of the realization-averaged curves is missing at L ≥ 64 because the reweighting windows do
not overlap at r = 5 (cross-check only). Together with `q6_r5_n18_m1e5/`, this supports the
incomplete-crossover reading of the r = 2 results for q > 4.

Run header (from `Cpeak_histograms.npz`):

```
q = 5, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 18, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 5, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.45430907700050405; seed beta = 0.45 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-23
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 32: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/a4a80e01-4f11-42d2-a907-1ef5622670ab/scratchpad/q5_r5_n18_m1e5/Cpeak_summary.csv

q = 5, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -         1.0271 +- 0.1400 [0.84]                nan +- nan [nan]
alpha/nu               -         0.2156 +- 0.0301 [1.02]                nan +- nan [nan]
alpha/nu (+B)          -         0.0009 +- 0.4846 [0.89]                nan +- nan [nan]
gamma/nu          1.7500   1.6734 +- 0.0458 (1.7) [0.35]                nan +- nan [nan]
beta/nu           0.1250   0.1256 +- 0.0121 (0.1) [0.10]                nan +- nan [nan]
1/nu              1.0000   0.9968 +- 0.0425 (0.1) [0.37]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          1.0032 +- 0.0428 (0.1)                nan +- nan (nan)
```

`diagnostics.txt`:

```
q = 5, J1 = 1.0, J2 = 5.0; C peak, average of peaks, fits over L >= 32
1/nu from D at the C peak = 0.9968 +- 0.0425 [chi2_red 0.37]
T_c = 2.197649 +- 0.002525  (exact self-dual T_c = 2.201145, deviation 1.4 sigma) [chi2_red 0.95]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1086; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L =  32: fluctuation fraction 0.0999; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L =  64: fluctuation fraction 0.0962; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L =  96: fluctuation fraction 0.0903; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
  L = 128: fluctuation fraction 0.0884; double-peaked 0/18 (dip < 80%), 0/18 (dip < 50%)
```

### `BimodalJ/q3_r5_n45/` (q = 3, J1 = 1, J2 = 5, 45 realizations; generated 2026-11-24)

The r = 5 counterpart of `q3_r2_n45/`, at the same standard parameters (45 realizations × 1
worker, n_therm = 1e3, n_meas = 1e4, meas_steps = 1, all three peaks). Default seeds, so each
realization has the same bond positions as the matching realization of `q3_r2_n45/`, with
J2 = 5 in place of 2 (`generate_bimodal_J` with `fixed_fraction=True` permutes a fixed array).
No 1e5-sweep reference exists for q = 3, r = 5, so the run length is untested here (see
`q5_r5_n45/`).

Files:
- **`{C,chi,D}peak.csv`, `{C,chi,D}peak_histograms.npz`:** from
  `random_simulate.py 3 1 5 {C,chi,D}peak.csv method={C,chi,D} n_realizations=45 workers=1 n_threads=9`
  (scratchpad, copied with `cp -n`).
- **`{C,chi,D}peak_summary.csv`, `fits.txt`:** from `random_fss_analysis.py 3 1 5
  ../data/BimodalJ/q3_r5_n45 C=… chi=… D=…`, run on the copies in `data/`; `fits.txt` is its
  printed output, unedited. It is identical (apart from the `saved` paths) to the same analysis
  of the scratchpad originals.
- **`diagnostics.txt`:** the printed output of `random_peak_diagnostics.py 3 1 5 peak=X
  histograms=… summary=…` for X = C, chi, D in turn, unedited. Each block names the npz and
  summary it read (the script prints its inputs since this commit).
- **Figure:** `figures/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss.png`, from
  `random_plot_peaks.py 3 1 5 … C=… chi=… D=…` (average of peaks).

Reading (numbers in the tables below):
- **Ising-like:** ν and γ/ν agree with 2D Ising at all three peaks, unlike `q3_r2_n45/`, where ν
  is well below 1. T_c agrees with the exact self-dual value at every peak.
- **β/ν:** above the Ising value at the C and χ peaks, Ising at the D peak; the spread between
  peaks is larger than for the other exponents.
- **Heat capacity:** the background fit gives α/ν consistent with 0; a + b ln L fits as well.
- **Sampling checks:** fluctuation fraction flat in L at every peak, no strict double-peaked
  P(E), few realizations at max_iters or edge-flagged.
- **Peak of average:** mostly missing, since the windows do not overlap at r = 5 (cross-check
  only, as in `q2_r5/` and `q5_r5_n18_m1e5/`).

Run header (from `Cpeak.csv`):

```
q = 3, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 45, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.3947602161473475; seed beta = 0.39 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 24: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 32: 2 realizations stopped at max_iters
NOTE C run, L = 32: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 64: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 96: 1 realizations stopped at max_iters
NOTE C run, L = 96: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 3 realizations stopped at max_iters
NOTE C run, L = 128: 3 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q3_r5_n45/Cpeak_summary.csv
NOTE chi run, L = 64: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q3_r5_n45/chipeak_summary.csv
NOTE D run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 64: 1 realizations stopped at max_iters
NOTE D run, L = 64: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 96: 1 realizations stopped at max_iters
NOTE D run, L = 96: peak of averaged D is on the edge of the window overlap
saved ../data/BimodalJ/q3_r5_n45/Dpeak_summary.csv

q = 3, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         0.3926 +- 0.0269 [0.41]                nan +- nan [nan]         0.3785 +- 0.0241 [0.77]         0.3754 +- 0.0241 [0.11]         0.3791 +- 0.0207 [0.50]                nan +- nan [nan]
alpha/nu               -         0.1677 +- 0.0117 [0.29]                nan +- nan [nan]         0.1662 +- 0.0108 [1.22]         0.1688 +- 0.0111 [0.00]         0.1845 +- 0.0104 [1.02]                nan +- nan [nan]
alpha/nu (+B)          -         0.0004 +- 0.2010 [0.78]                nan +- nan [nan]         0.0003 +- 0.2124 [0.79]         0.1353 +- 0.3273 [0.01]         0.0002 +- 1.2546 [1.86]                nan +- nan [nan]
gamma/nu          1.7500   1.7541 +- 0.0189 (0.2) [1.28]                nan +- nan [nan]   1.7616 +- 0.0129 (0.9) [0.04]   1.7609 +- 0.0144 (0.8) [0.02]   1.7719 +- 0.0136 (1.6) [1.03]                nan +- nan [nan]
beta/nu           0.1250   0.1400 +- 0.0078 (1.9) [0.62]                nan +- nan [nan]   0.1406 +- 0.0036 (4.3) [0.81]   0.1410 +- 0.0040 (4.0) [0.04]   0.1173 +- 0.0083 (0.9) [3.08]                nan +- nan [nan]
1/nu              1.0000   0.9958 +- 0.0190 (0.2) [1.61]                nan +- nan [nan]   0.9864 +- 0.0128 (1.1) [0.64]   0.9901 +- 0.0141 (0.7) [0.38]   0.9624 +- 0.0126 (3.0) [0.66]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          1.0042 +- 0.0191 (0.2)                nan +- nan (nan)          1.0138 +- 0.0132 (1.0)          1.0100 +- 0.0144 (0.7)          1.0391 +- 0.0136 (2.9)                nan +- nan (nan)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 2.533183
  C / avg of peaks     T_c = 2.534189 +- 0.001518 (0.7 sig) [0.07]
  C / peak of avg      not enough sizes with a value (1)
  chi / avg of peaks   T_c = 2.532428 +- 0.001457 (0.5 sig) [0.02]
  chi / peak of avg    not enough sizes with a value (3)
  D / avg of peaks     T_c = 2.530169 +- 0.001812 (1.7 sig) [1.09]
  D / peak of avg      not enough sizes with a value (2)
```

`diagnostics.txt`:

```
q = 3, J1 = 1.0, J2 = 5.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q3_r5_n45/Cpeak_histograms.npz
summary = ../data/BimodalJ/q3_r5_n45/Cpeak_summary.csv
1/nu from D at the C peak = 0.9958 +- 0.0190 [chi2_red 1.61]
T_c = 2.534963 +- 0.001466  (exact self-dual T_c = 2.533183, deviation 1.2 sigma) [chi2_red 0.09]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.0976; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.0952; double-peaked 1/45 (dip < 80%), 0/45 (dip < 50%)
  L =  64: fluctuation fraction 0.0946; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.0938; double-peaked 1/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.1011; double-peaked 2/45 (dip < 80%), 0/45 (dip < 50%)
q = 3, J1 = 1.0, J2 = 5.0; chi peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q3_r5_n45/chipeak_histograms.npz
summary = ../data/BimodalJ/q3_r5_n45/chipeak_summary.csv
1/nu from D at the chi peak = 0.9864 +- 0.0128 [chi2_red 0.64]
T_c = 2.533421 +- 0.001416  (exact self-dual T_c = 2.533183, deviation 0.2 sigma) [chi2_red 0.06]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1384; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.1375; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  64: fluctuation fraction 0.1418; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.1413; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.1427; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
q = 3, J1 = 1.0, J2 = 5.0; D peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q3_r5_n45/Dpeak_histograms.npz
summary = ../data/BimodalJ/q3_r5_n45/Dpeak_summary.csv
1/nu from D at the D peak = 0.9624 +- 0.0126 [chi2_red 0.66]
T_c = 2.530169 +- 0.001812  (exact self-dual T_c = 2.533183, deviation 1.7 sigma) [chi2_red 1.09]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1956; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.1885; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  64: fluctuation fraction 0.1858; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.1814; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.1876; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
```

### `BimodalJ/q5_r5_n45/` (q = 5, J1 = 1, J2 = 5, 45 realizations, 1e4 sweeps; generated 2026-11-24)

**Kept for reference; the C-peak exponents are not reliable (run length too short).** The r = 5
counterpart of `q5_r2_n45/` at the same standard parameters (45 realizations × 1 worker,
n_therm = 1e3, n_meas = 1e4, meas_steps = 1, all three peaks). Default seeds: realizations
0–17 have exactly the couplings of `q5_r5_n18_m1e5/` (1e5 sweeps, meas_steps = 5), which allows a
paired run-length test.

Files: as for `q3_r5_n45/` (commands with q = 5), plus
- **`compare_Cpeak_vs_n18_m1e5.txt`:** printed output of `random_compare_runs.py
  a=../data/BimodalJ/q5_r5_n45/Cpeak_histograms.npz b=../data/BimodalJ/q5_r5_n18_m1e5/Cpeak_histograms.npz`,
  unedited.
- **Figure:** `figures/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss.png`.

Reading (numbers in the tables below):
- **χ and D peaks:** ν, γ/ν and T_c agree with Ising and the exact T_c; β/ν is Ising at the D
  peak and above it at the χ peak.
- **C peak disagrees with `q5_r5_n18_m1e5/`:** 1/ν and β/ν come out well above both Ising and
  the 1e5 run, and T_c is off the exact value.
- **It is the run length, not the disorder sample:** on the 18 shared realizations, the
  per-realization peaks differ between 1e4 and 1e5 sweeps by an amount whose sign changes with L
  (small L and large L shift in opposite directions), which tilts the fitted slopes. The subset
  fits of the 1e4 run give similarly shifted exponents on the shared seeds as on the 27 seeds that
  appear only here.
- **The standard diagnostics did not flag it:** flat fluctuation fraction, no strict double-peaked
  P(E), clean convergence. Only the comparison with a longer run showed it.
- **Decision (user):** an autocorrelation issue at 1e4 sweeps. q = 5, r = 5 is repeated at 1e5
  sweeps, meas_steps = 5, C peak only (see the next entry).

Run header (from `Cpeak.csv`):

```
q = 5, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 45, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.45430907700050405; seed beta = 0.45 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 24: 1 realizations stopped at max_iters
NOTE C run, L = 24: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 96: 1 realizations stopped at max_iters
NOTE C run, L = 96: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q5_r5_n45/Cpeak_summary.csv
NOTE chi run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q5_r5_n45/chipeak_summary.csv
NOTE D run, L = 24: 1 realizations stopped at max_iters
NOTE D run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q5_r5_n45/Dpeak_summary.csv

q = 5, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         1.0746 +- 0.1110 [0.07]                nan +- nan [nan]         0.9824 +- 0.0910 [0.50]                nan +- nan [nan]         0.9631 +- 0.0749 [0.15]                nan +- nan [nan]
alpha/nu               -         0.2213 +- 0.0237 [0.31]                nan +- nan [nan]         0.2096 +- 0.0196 [0.44]                nan +- nan [nan]         0.2331 +- 0.0181 [0.07]                nan +- nan [nan]
alpha/nu (+B)          -         0.0004 +- 0.3168 [0.08]                nan +- nan [nan]         0.1561 +- 0.3536 [0.44]                nan +- nan [nan]         0.0848 +- 0.2749 [0.11]                nan +- nan [nan]
gamma/nu          1.7500   1.7495 +- 0.0293 (0.0) [0.66]                nan +- nan [nan]   1.7165 +- 0.0235 (1.4) [0.10]                nan +- nan [nan]   1.7436 +- 0.0236 (0.3) [0.05]                nan +- nan [nan]
beta/nu           0.1250   0.1873 +- 0.0110 (5.7) [0.11]                nan +- nan [nan]   0.1520 +- 0.0065 (4.2) [1.89]                nan +- nan [nan]   0.1239 +- 0.0110 (0.1) [1.85]                nan +- nan [nan]
1/nu              1.0000   1.0982 +- 0.0319 (3.1) [0.25]                nan +- nan [nan]   1.0286 +- 0.0216 (1.3) [0.28]                nan +- nan [nan]   1.0102 +- 0.0239 (0.4) [0.70]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          0.9106 +- 0.0265 (3.4)                nan +- nan (nan)          0.9722 +- 0.0204 (1.4)                nan +- nan (nan)          0.9899 +- 0.0234 (0.4)                nan +- nan (nan)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 2.201145
  C / avg of peaks     T_c = 2.204965 +- 0.001471 (2.6 sig) [0.11]
  C / peak of avg      not enough sizes with a value (0)
  chi / avg of peaks   T_c = 2.201772 +- 0.001437 (0.4 sig) [0.18]
  chi / peak of avg    not enough sizes with a value (0)
  D / avg of peaks     T_c = 2.200092 +- 0.001611 (0.7 sig) [0.73]
  D / peak of avg      not enough sizes with a value (0)
```

`diagnostics.txt`:

```
q = 5, J1 = 1.0, J2 = 5.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q5_r5_n45/Cpeak_histograms.npz
summary = ../data/BimodalJ/q5_r5_n45/Cpeak_summary.csv
1/nu from D at the C peak = 1.0982 +- 0.0319 [chi2_red 0.25]
T_c = 2.206097 +- 0.001348  (exact self-dual T_c = 2.201145, deviation 3.7 sigma) [chi2_red 0.10]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.0961; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.0883; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  64: fluctuation fraction 0.0941; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.1039; double-peaked 1/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.1019; double-peaked 2/45 (dip < 80%), 0/45 (dip < 50%)
q = 5, J1 = 1.0, J2 = 5.0; chi peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q5_r5_n45/chipeak_histograms.npz
summary = ../data/BimodalJ/q5_r5_n45/chipeak_summary.csv
1/nu from D at the chi peak = 1.0286 +- 0.0216 [chi2_red 0.28]
T_c = 2.202210 +- 0.001407  (exact self-dual T_c = 2.201145, deviation 0.8 sigma) [chi2_red 0.16]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1303; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.1293; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  64: fluctuation fraction 0.1282; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.1278; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.1322; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
q = 5, J1 = 1.0, J2 = 5.0; D peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q5_r5_n45/Dpeak_histograms.npz
summary = ../data/BimodalJ/q5_r5_n45/Dpeak_summary.csv
1/nu from D at the D peak = 1.0102 +- 0.0239 [chi2_red 0.70]
T_c = 2.200092 +- 0.001611  (exact self-dual T_c = 2.201145, deviation 0.7 sigma) [chi2_red 0.73]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1790; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.1756; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  64: fluctuation fraction 0.1664; double-peaked 1/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.1648; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.1718; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
```

`compare_Cpeak_vs_n18_m1e5.txt`:

```
a = ../data/BimodalJ/q5_r5_n45/Cpeak_histograms.npz
b = ../data/BimodalJ/q5_r5_n18_m1e5/Cpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 18): beta +0.38% +- 0.13% (+3.0); C -3.76% +- 1.26% (-3.0); chi -4.75% +- 1.66% (-2.9); M2 +8.06% +- 2.34% (+3.4); D -8.60% +- 2.34% (-3.7); beta_peak correlation 0.84
  L =  32 (n = 18): beta +0.08% +- 0.11% (+0.7); C -2.43% +- 1.50% (-1.6); chi -3.28% +- 2.01% (-1.6); M2 +3.95% +- 3.02% (+1.3); D -4.04% +- 2.97% (-1.4); beta_peak correlation 0.90
  L =  64 (n = 18): beta +0.05% +- 0.05% (+1.1); C +1.35% +- 1.91% (+0.7); chi +0.15% +- 1.93% (+0.1); M2 +1.22% +- 2.85% (+0.4); D +1.67% +- 3.31% (+0.5); beta_peak correlation 0.92
  L =  96 (n = 18): beta -0.09% +- 0.04% (-2.2); C -0.51% +- 2.21% (-0.2); chi +3.38% +- 1.90% (+1.8); M2 -6.36% +- 2.95% (-2.2); D +5.71% +- 3.69% (+1.5); beta_peak correlation 0.92
  L = 128 (n = 18): beta -0.13% +- 0.06% (-2.2); C +5.82% +- 4.28% (+1.4); chi +4.28% +- 3.88% (+1.1); M2 -12.12% +- 5.69% (-2.1); D +15.94% +- 7.32% (+2.2); beta_peak correlation 0.74
subset fits over L >= 32 (stored peaks, no edge drop)
  b, all               n = 18: 1/nu = 0.9962 +- 0.0425; beta/nu = 0.1254 +- 0.0122; gamma/nu = 1.6731 +- 0.0458
  a, shared seeds      n = 18: 1/nu = 1.1000 +- 0.0523; beta/nu = 0.1673 +- 0.0172; gamma/nu = 1.7245 +- 0.0452
  a, seeds only in a   n = 27: 1/nu = 1.1063 +- 0.0424; beta/nu = 0.1922 +- 0.0130; gamma/nu = 1.7760 +- 0.0380
  a, all               n = 45: 1/nu = 1.1114 +- 0.0349; beta/nu = 0.1864 +- 0.0111; gamma/nu = 1.7552 +- 0.0302
```

## Figures moved (2026-11-24)

`figures/` is now organised as `figures/bimodal/q{q}/` (bimodal random bonds) and
`figures/UniformJ/q{q}/` (uniform J = 1). The files are unchanged (git renames); earlier entries
in this log still give the old paths. Old → new, from `git diff --cached -M --name-status master -- figures`:

```
figures/q2_compare_biased_vs_fixed.png -> figures/UniformJ/q2/q2_compare_biased_vs_fixed.png
figures/q2_peak_shift.png -> figures/UniformJ/q2/q2_peak_shift.png
figures/q3_peak_tracking_fss.png -> figures/UniformJ/q3/q3_peak_tracking_fss.png
figures/q4_peak_tracking_fss.png -> figures/UniformJ/q4/q4_peak_tracking_fss.png
figures/bimodal_q2_r2_n45_peak_tracking_fss.png -> figures/bimodal/q2/bimodal_q2_r2_n45_peak_tracking_fss.png
figures/bimodal_q2_r2_peak_tracking_fss.png -> figures/bimodal/q2/bimodal_q2_r2_peak_tracking_fss.png
figures/bimodal_q3_r2_n45_peak_tracking_fss.png -> figures/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss.png
figures/bimodal_q5_r2_n45_peak_tracking_fss.png -> figures/bimodal/q5/bimodal_q5_r2_n45_peak_tracking_fss.png
figures/bimodal_q5_r5_n18_m1e5_Cpeak_fss.png -> figures/bimodal/q5/bimodal_q5_r5_n18_m1e5_Cpeak_fss.png
figures/bimodal_q6_r5_n18_m1e5_Cpeak_fss.png -> figures/bimodal/q6/bimodal_q6_r5_n18_m1e5_Cpeak_fss.png
figures/bimodal_q8_r2_n20_m1e5_Cpeak_fss.png -> figures/bimodal/q8/bimodal_q8_r2_n20_m1e5_Cpeak_fss.png
```

`figures/bimodal/q{3,5}/bimodal_q{3,5}_r5_n45_peak_tracking_fss_v2.png` are duplicates of the
figures without `_v2` (made from the `data/` copies of the same runs), tracked for now.

### `BimodalJ/q5_r5_n27_m1e5/` (q = 5, J1 = 1, J2 = 5; C peak only, 1e5 sweeps; generated 2026-11-24)

Repeat of q = 5, r = 5 at the run length of `q5_r5_n18_m1e5/`, after the 1e4-sweep C peak of
`q5_r5_n45/` turned out to be biased by the run length (user's decision).
- **Realizations:** 27, one worker each (three full rounds on 9 threads). Default seeds
  (user's choice), so realizations 0–17 have exactly the couplings of `q5_r5_n18_m1e5/` and
  realizations 0–26 those of `q5_r5_n45/`. **Not independent of `q5_r5_n18_m1e5/`: do not pool
  the two.**
- **Run length:** n_therm = 1e3, n_meas = 1e5, meas_steps = 5 (20,000 recorded measurements per
  histogram), as in `q5_r5_n18_m1e5/`. Wall time about 11 minutes on 9 threads.

Files:
- **`Cpeak.csv`, `Cpeak_histograms.npz`:** from `random_simulate.py 5 1 5 Cpeak.csv method=C
  n_realizations=27 workers=1 n_threads=9 n_meas=1e5 meas_steps=5` (scratchpad, copied with `cp -n`).
- **`Cpeak_summary.csv`, `fits.txt`:** from `random_fss_analysis.py 5 1 5
  ../data/BimodalJ/q5_r5_n27_m1e5 C=…`, run on the copy in `data/`; `fits.txt` is its printed
  output, unedited (C-peak columns only, empty T_c block: no D-peak run).
- **`diagnostics.txt`:** printed output of `random_peak_diagnostics.py 5 1 5 peak=C histograms=… summary=…`.
- **`compare_Cpeak_vs_n18_m1e5.txt`:** `random_compare_runs.py a=<this run> b=../data/BimodalJ/q5_r5_n18_m1e5/Cpeak_histograms.npz`.
  Same couplings, same run length, independent thermal noise: a reproducibility check.
- **`compare_Cpeak_n45_1e4_vs_this.txt`:** `random_compare_runs.py a=../data/BimodalJ/q5_r5_n45/Cpeak_histograms.npz b=<this run>`.
  Same couplings (all 27), 1e4 against 1e5 sweeps.
- **Figure:** `figures/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss.png`, from
  `random_plot_peaks.py 5 1 5 … C=Cpeak_summary.csv`.

Reading (numbers in the outputs below):
- **Agrees with `q5_r5_n18_m1e5/` and with 2D Ising:** ν, β/ν and γ/ν are within errors of
  Ising, and T_c agrees with the exact self-dual value.
- **Reproducible at 1e5 sweeps:** on the 18 shared couplings, the per-realization peaks of the
  two 1e5 runs agree within errors at L ≥ 32 with no trend in L, and β_peak is far more strongly
  correlated between them than between the 1e4 and 1e5 runs. The paired 1e4-vs-1e5 comparison on
  all 27 couplings again shows the shift that changes sign with L.
- **Conclusion:** at r = 5, 1e4 sweeps is too short for the C peak of q = 5; 1e5 sweeps with
  meas_steps = 5 is adequate.

Run header (from `Cpeak.csv`):

```
q = 5, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 27, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 5, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.45430907700050405; seed beta = 0.45 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 64: 1 realizations stopped at max_iters
NOTE C run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q5_r5_n27_m1e5/Cpeak_summary.csv

q = 5, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -         1.0411 +- 0.1056 [1.56]                nan +- nan [nan]
alpha/nu               -         0.2198 +- 0.0227 [1.98]                nan +- nan [nan]
alpha/nu (+B)          -         0.0008 +- 0.3997 [1.75]                nan +- nan [nan]
gamma/nu          1.7500   1.7022 +- 0.0332 (1.4) [0.71]                nan +- nan [nan]
beta/nu           0.1250   0.1290 +- 0.0099 (0.4) [2.55]                nan +- nan [nan]
1/nu              1.0000   1.0201 +- 0.0289 (0.7) [0.83]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          0.9803 +- 0.0278 (0.7)                nan +- nan (nan)
```

`diagnostics.txt`:

```
q = 5, J1 = 1.0, J2 = 5.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q5_r5_n27_m1e5/Cpeak_histograms.npz
summary = ../data/BimodalJ/q5_r5_n27_m1e5/Cpeak_summary.csv
1/nu from D at the C peak = 1.0201 +- 0.0289 [chi2_red 0.83]
T_c = 2.199429 +- 0.002043  (exact self-dual T_c = 2.201145, deviation 0.8 sigma) [chi2_red 2.46]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1071; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  32: fluctuation fraction 0.0995; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  64: fluctuation fraction 0.0960; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  96: fluctuation fraction 0.0909; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L = 128: fluctuation fraction 0.0966; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
```

`compare_Cpeak_vs_n18_m1e5.txt`:

```
a = ../data/BimodalJ/q5_r5_n27_m1e5/Cpeak_histograms.npz
b = ../data/BimodalJ/q5_r5_n18_m1e5/Cpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 18): beta +0.04% +- 0.06% (+0.7); C -1.45% +- 0.59% (-2.5); chi -0.87% +- 0.58% (-1.5); M2 +1.18% +- 1.14% (+1.0); D -1.99% +- 1.04% (-1.9); beta_peak correlation 0.97
  L =  32 (n = 18): beta +0.02% +- 0.06% (+0.3); C -0.29% +- 0.53% (-0.6); chi +0.23% +- 0.83% (+0.3); M2 +0.90% +- 1.48% (+0.6); D -0.46% +- 1.18% (-0.4); beta_peak correlation 0.97
  L =  64 (n = 18): beta +0.00% +- 0.03% (+0.2); C +0.40% +- 0.47% (+0.9); chi +0.06% +- 1.00% (+0.1); M2 -0.35% +- 1.63% (-0.2); D +1.00% +- 1.39% (+0.7); beta_peak correlation 0.97
  L =  96 (n = 18): beta -0.00% +- 0.03% (-0.0); C -1.08% +- 0.70% (-1.6); chi +0.17% +- 1.45% (+0.1); M2 +0.53% +- 2.16% (+0.2); D -0.52% +- 2.11% (-0.2); beta_peak correlation 0.95
  L = 128 (n = 18): beta -0.06% +- 0.04% (-1.4); C -0.41% +- 1.11% (-0.4); chi +0.85% +- 1.30% (+0.7); M2 -3.83% +- 3.28% (-1.2); D +2.31% +- 2.19% (+1.1); beta_peak correlation 0.86
subset fits over L >= 32 (stored peaks, no edge drop)
  b, all               n = 18: 1/nu = 0.9962 +- 0.0425; beta/nu = 0.1254 +- 0.0122; gamma/nu = 1.6731 +- 0.0458
  a, shared seeds      n = 18: 1/nu = 1.0067 +- 0.0394; beta/nu = 0.1313 +- 0.0117; gamma/nu = 1.6720 +- 0.0443
  a, seeds only in a   n =  9: 1/nu = 1.0491 +- 0.0349; beta/nu = 0.1538 +- 0.0150; gamma/nu = 1.7647 +- 0.0412
  a, all               n = 27: 1/nu = 1.0199 +- 0.0289; beta/nu = 0.1288 +- 0.0099; gamma/nu = 1.7021 +- 0.0332
```

`compare_Cpeak_n45_1e4_vs_this.txt`:

```
a = ../data/BimodalJ/q5_r5_n45/Cpeak_histograms.npz
b = ../data/BimodalJ/q5_r5_n27_m1e5/Cpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 27): beta +0.31% +- 0.10% (+3.0); C -1.39% +- 1.26% (-1.1); chi -2.86% +- 1.43% (-2.0); M2 +5.90% +- 2.06% (+2.9); D -4.93% +- 2.31% (-2.1); beta_peak correlation 0.87
  L =  32 (n = 27): beta +0.29% +- 0.12% (+2.4); C -3.96% +- 1.45% (-2.7); chi -7.42% +- 2.31% (-3.2); M2 +9.27% +- 3.38% (+2.7); D -8.72% +- 3.00% (-2.9); beta_peak correlation 0.78
  L =  64 (n = 27): beta -0.02% +- 0.05% (-0.4); C +0.40% +- 1.36% (+0.3); chi +1.43% +- 1.53% (+0.9); M2 -1.61% +- 2.83% (-0.6); D +3.13% +- 2.45% (+1.3); beta_peak correlation 0.85
  L =  96 (n = 27): beta -0.09% +- 0.04% (-2.5); C +0.99% +- 1.38% (+0.7); chi +3.57% +- 1.55% (+2.3); M2 -7.52% +- 2.56% (-2.9); D +7.69% +- 2.60% (+3.0); beta_peak correlation 0.87
  L = 128 (n = 27): beta -0.02% +- 0.04% (-0.6); C +4.87% +- 3.05% (+1.6); chi +0.40% +- 2.84% (+0.1); M2 -2.90% +- 3.89% (-0.7); D +7.44% +- 5.22% (+1.4); beta_peak correlation 0.83
subset fits over L >= 32 (stored peaks, no edge drop)
  b, all               n = 27: 1/nu = 1.0199 +- 0.0289; beta/nu = 0.1288 +- 0.0099; gamma/nu = 1.7021 +- 0.0332
  a, shared seeds      n = 27: 1/nu = 1.1462 +- 0.0450; beta/nu = 0.1877 +- 0.0150; gamma/nu = 1.7674 +- 0.0395
  a, seeds only in a   n = 18: 1/nu = 1.0752 +- 0.0489; beta/nu = 0.1886 +- 0.0156; gamma/nu = 1.7460 +- 0.0418
  a, all               n = 45: 1/nu = 1.1114 +- 0.0349; beta/nu = 0.1864 +- 0.0111; gamma/nu = 1.7552 +- 0.0302
```

### `BimodalJ/q5_r2_n27_m1e5/` (q = 5, J1 = 1, J2 = 2; C peak only, 1e5 sweeps; generated 2026-11-24)

The r = 2 counterpart of `q5_r5_n27_m1e5/`, same settings (user's plan): 27 realizations, one
worker each, default seeds (so realizations 0–26 have the couplings of `q5_r2_n45/`), n_therm =
1e3, n_meas = 1e5, meas_steps = 5, C peak only. Wall time about 19 minutes on 9 threads.

Files:
- **`Cpeak.csv`, `Cpeak_histograms.npz`:** from `random_simulate.py 5 1 2 Cpeak.csv method=C
  n_realizations=27 workers=1 n_threads=9 n_meas=1e5 meas_steps=5` (scratchpad, copied with `cp -n`).
- **`Cpeak_summary.csv`, `fits.txt`:** from `random_fss_analysis.py 5 1 2
  ../data/BimodalJ/q5_r2_n27_m1e5 C=…`, run on the copy in `data/`, printed output unedited.
- **`diagnostics.txt`:** printed output of `random_peak_diagnostics.py 5 1 2 peak=C histograms=… summary=…`.
- **`compare_Cpeak_n45_1e4_vs_this.txt`:** `random_compare_runs.py a=../data/BimodalJ/q5_r2_n45/Cpeak_histograms.npz b=<this run>`.
  Same 27 couplings, 1e4 against 1e5 sweeps.
- **Figure:** `figures/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss.png`.

Reading (numbers in the outputs below):
- **Still not Ising at r = 2 with 1e5 sweeps:** ν and γ/ν are well below Ising, β/ν above it,
  α/ν clearly positive; T_c agrees with the exact self-dual value. Contrast with
  `q5_r5_n27_m1e5/` (Ising), at the same settings and the same bond positions.
- **Poor power-law fits:** the reduced χ² of the 1/ν, γ/ν and α/ν fits is large; the L = 96
  point lies below the line in c and D, so the local slopes between successive L scatter.
- **Run length at r = 2:** unlike r = 5, the paired per-realization peaks of the 1e4 and 1e5
  runs show no shift that changes sign with L (differences within about 2σ, no trend). The
  exponents of the two runs still differ by a few σ for β/ν and 1/ν, both away from Ising.
- **Fluctuation fraction:** lower at L = 96, 128 than at L ≤ 64. No double-peaked P(E).
- **Interpretation (tentative):** consistent with an incomplete crossover to the random fixed
  point at r = 2 and L ≤ 128, as for `q5_r2_n45/`, rather than a run-length artefact.

Run header (from `Cpeak.csv`):

```
q = 5, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 27, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 5, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.8073221875617985; seed beta = 0.8 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 96: 1 realizations stopped at max_iters
NOTE C run, L = 128: 1 realizations stopped at max_iters
NOTE C run, L = 128: peak of averaged C is on the edge of the window overlap
saved ../data/BimodalJ/q5_r2_n27_m1e5/Cpeak_summary.csv

q = 5, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -         9.6887 +- 0.4213 [2.83]         9.1464 +- 0.4112 [4.05]
alpha/nu               -         0.5165 +- 0.0206 [7.71]        0.4923 +- 0.0208 [10.56]
alpha/nu (+B)          -         0.1759 +- 0.1432 [4.80]         0.0401 +- 0.1502 [5.74]
gamma/nu          1.7500   1.6370 +- 0.0222 (5.1) [6.29]   1.6255 +- 0.0234 (5.3) [6.36]
beta/nu           0.1250   0.1514 +- 0.0057 (4.7) [0.48]  0.1549 +- 0.0061 (4.9) [15.08]
1/nu              1.0000  1.2157 +- 0.0213 (10.1) [7.65]   1.2297 +- 0.0236 (9.7) [7.82]
nu = 1/(1/nu)     1.0000         0.8226 +- 0.0144 (12.3)         0.8132 +- 0.0156 (11.9)
```

`diagnostics.txt`:

```
q = 5, J1 = 1.0, J2 = 2.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q5_r2_n27_m1e5/Cpeak_histograms.npz
summary = ../data/BimodalJ/q5_r2_n27_m1e5/Cpeak_summary.csv
1/nu from D at the C peak = 1.2157 +- 0.0213 [chi2_red 7.65]
T_c = 1.238687 +- 0.000184  (exact self-dual T_c = 1.238663, deviation 0.1 sigma) [chi2_red 1.09]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1355; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  32: fluctuation fraction 0.1337; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  64: fluctuation fraction 0.1370; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  96: fluctuation fraction 0.1174; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L = 128: fluctuation fraction 0.1183; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
```

`compare_Cpeak_n45_1e4_vs_this.txt`:

```
a = ../data/BimodalJ/q5_r2_n45/Cpeak_histograms.npz
b = ../data/BimodalJ/q5_r2_n27_m1e5/Cpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 27): beta -0.00% +- 0.03% (-0.1); C -1.41% +- 1.64% (-0.9); chi -1.85% +- 1.26% (-1.5); M2 +1.48% +- 1.17% (+1.3); D -1.99% +- 1.94% (-1.0); beta_peak correlation 0.66
  L =  32 (n = 27): beta -0.04% +- 0.02% (-1.9); C +0.86% +- 1.23% (+0.7); chi +0.29% +- 1.14% (+0.3); M2 -2.05% +- 1.25% (-1.6); D +2.36% +- 1.68% (+1.4); beta_peak correlation 0.78
  L =  64 (n = 27): beta +0.01% +- 0.02% (+0.7); C -4.77% +- 2.30% (-2.1); chi -4.94% +- 2.33% (-2.1); M2 +4.22% +- 2.68% (+1.6); D -5.96% +- 3.19% (-1.9); beta_peak correlation 0.59
  L =  96 (n = 27): beta +0.03% +- 0.02% (+1.7); C +1.34% +- 4.63% (+0.3); chi -4.41% +- 3.51% (-1.3); M2 +6.12% +- 3.93% (+1.6); D -1.98% +- 5.20% (-0.4); beta_peak correlation 0.46
  L = 128 (n = 27): beta +0.01% +- 0.01% (+0.4); C -2.02% +- 2.80% (-0.7); chi -4.53% +- 2.75% (-1.6); M2 +2.56% +- 4.49% (+0.6); D -2.05% +- 4.36% (-0.5); beta_peak correlation 0.82
subset fits over L >= 32 (stored peaks, no edge drop)
  b, all               n = 27: 1/nu = 1.2153 +- 0.0215; beta/nu = 0.1515 +- 0.0057; gamma/nu = 1.6368 +- 0.0223
  a, shared seeds      n = 27: 1/nu = 1.1519 +- 0.0330; beta/nu = 0.1216 +- 0.0111; gamma/nu = 1.5851 +- 0.0287
  a, seeds only in a   n = 18: 1/nu = 1.1232 +- 0.0352; beta/nu = 0.1521 +- 0.0103; gamma/nu = 1.5607 +- 0.0318
  a, all               n = 45: 1/nu = 1.1337 +- 0.0249; beta/nu = 0.1338 +- 0.0081; gamma/nu = 1.5665 +- 0.0221
```

### `BimodalJ/q6_r5_n27_m1e5/` (q = 6, J1 = 1, J2 = 5; C peak only, 1e5 sweeps; generated 2026-11-24)

Same settings as `q5_r5_n27_m1e5/` (user's plan): 27 realizations, one worker each, default
seeds, n_therm = 1e3, n_meas = 1e5, meas_steps = 5, C peak only. Realizations 0–17 have exactly
the couplings of `q6_r5_n18_m1e5/` (same settings): **not independent of it, do not pool.**
Wall time about 15 minutes on 9 threads.

Files (commands as for `q5_r5_n27_m1e5/`, with q = 6):
- **`Cpeak.csv`, `Cpeak_histograms.npz`:** `random_simulate.py 6 1 5 Cpeak.csv method=C
  n_realizations=27 workers=1 n_threads=9 n_meas=1e5 meas_steps=5` (scratchpad, `cp -n`).
- **`Cpeak_summary.csv`, `fits.txt`:** `random_fss_analysis.py 6 1 5 ../data/BimodalJ/q6_r5_n27_m1e5 C=…`.
- **`diagnostics.txt`:** `random_peak_diagnostics.py 6 1 5 peak=C histograms=… summary=…`.
- **`compare_Cpeak_vs_n18_m1e5.txt`:** `random_compare_runs.py a=<this run> b=../data/BimodalJ/q6_r5_n18_m1e5/Cpeak_histograms.npz`
  (same couplings and run length: a reproducibility check).
- **Figure:** `figures/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss.png`.

Reading (numbers in the outputs below): ν, γ/ν and β/ν are within errors of 2D Ising and T_c
agrees with the exact self-dual value, as in `q6_r5_n18_m1e5/`. On the 18 shared couplings the
per-realization peaks of the two runs agree within about 2σ with no trend in L. Sampling checks
clean (no double-peaked P(E), nearly flat fluctuation fraction).

Run header (from `Cpeak.csv`):

```
q = 6, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 27, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 5, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.4764652841037926; seed beta = 0.47 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 96: 1 realizations stopped at max_iters
NOTE C run, L = 96: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 3 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q6_r5_n27_m1e5/Cpeak_summary.csv

q = 6, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -         1.3642 +- 0.1628 [1.04]                nan +- nan [nan]
alpha/nu               -         0.2316 +- 0.0282 [1.28]                nan +- nan [nan]
alpha/nu (+B)          -         0.0070 +- 0.4644 [1.16]                nan +- nan [nan]
gamma/nu          1.7500   1.6979 +- 0.0394 (1.3) [0.43]                nan +- nan [nan]
beta/nu           0.1250   0.1353 +- 0.0129 (0.8) [0.82]                nan +- nan [nan]
1/nu              1.0000   1.0228 +- 0.0364 (0.6) [0.28]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          0.9777 +- 0.0348 (0.6)                nan +- nan (nan)
```

`diagnostics.txt`:

```
q = 6, J1 = 1.0, J2 = 5.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q6_r5_n27_m1e5/Cpeak_histograms.npz
summary = ../data/BimodalJ/q6_r5_n27_m1e5/Cpeak_summary.csv
1/nu from D at the C peak = 1.0228 +- 0.0364 [chi2_red 0.28]
T_c = 2.097429 +- 0.002173  (exact self-dual T_c = 2.098789, deviation 0.6 sigma) [chi2_red 1.75]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1092; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  32: fluctuation fraction 0.1017; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  64: fluctuation fraction 0.0986; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  96: fluctuation fraction 0.0968; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L = 128: fluctuation fraction 0.0950; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
```

`compare_Cpeak_vs_n18_m1e5.txt`:

```
a = ../data/BimodalJ/q6_r5_n27_m1e5/Cpeak_histograms.npz
b = ../data/BimodalJ/q6_r5_n18_m1e5/Cpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 18): beta +0.05% +- 0.09% (+0.5); C -0.71% +- 0.97% (-0.7); chi -0.24% +- 0.93% (-0.3); M2 +1.45% +- 2.12% (+0.7); D -1.02% +- 1.97% (-0.5); beta_peak correlation 0.93
  L =  32 (n = 18): beta -0.14% +- 0.07% (-1.9); C +1.41% +- 0.86% (+1.6); chi +2.50% +- 1.13% (+2.2); M2 -3.69% +- 1.92% (-1.9); D +4.70% +- 2.15% (+2.2); beta_peak correlation 0.97
  L =  64 (n = 18): beta -0.04% +- 0.05% (-0.8); C -0.16% +- 0.67% (-0.2); chi +0.56% +- 1.90% (+0.3); M2 -1.64% +- 2.69% (-0.6); D +1.60% +- 2.50% (+0.6); beta_peak correlation 0.94
  L =  96 (n = 18): beta -0.06% +- 0.05% (-1.3); C +1.19% +- 0.83% (+1.4); chi +4.43% +- 2.64% (+1.7); M2 -2.72% +- 2.90% (-0.9); D +5.39% +- 3.31% (+1.6); beta_peak correlation 0.89
  L = 128 (n = 18): beta +0.05% +- 0.05% (+1.0); C +0.57% +- 1.21% (+0.5); chi -2.55% +- 2.20% (-1.2); M2 +6.70% +- 4.92% (+1.4); D -2.38% +- 2.98% (-0.8); beta_peak correlation 0.82
subset fits over L >= 32 (stored peaks, no edge drop)
  b, all               n = 18: 1/nu = 1.0332 +- 0.0451; beta/nu = 0.1437 +- 0.0133; gamma/nu = 1.6699 +- 0.0506
  a, shared seeds      n = 18: 1/nu = 0.9982 +- 0.0474; beta/nu = 0.1293 +- 0.0156; gamma/nu = 1.6547 +- 0.0509
  a, seeds only in a   n =  9: 1/nu = 1.0633 +- 0.0472; beta/nu = 0.1433 +- 0.0234; gamma/nu = 1.7615 +- 0.0528
  a, all               n = 27: 1/nu = 1.0180 +- 0.0358; beta/nu = 0.1339 +- 0.0130; gamma/nu = 1.6868 +- 0.0389
```

### `BimodalJ/q6_r2_n27_m1e5/` (q = 6, J1 = 1, J2 = 2; C peak only, 1e5 sweeps; generated 2026-11-24)

The r = 2 counterpart of `q6_r5_n27_m1e5/`, same settings and the same bond positions (default
seeds). No other q = 6, r = 2 dataset exists. Wall time about 12 minutes on 9 threads.

Files (as above, with J2 = 2; no comparison file): `Cpeak.csv`, `Cpeak_histograms.npz`,
`Cpeak_summary.csv`, `fits.txt`, `diagnostics.txt`; figure
`figures/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss.png`.

Reading (numbers in the outputs below):
- **Not Ising at r = 2,** as for `q5_r2_n27_m1e5/`: ν and γ/ν well below Ising, β/ν above it,
  α/ν clearly positive; T_c agrees with the exact self-dual value.
- **Poor power-law fits:** large reduced χ² for 1/ν, γ/ν and α/ν.
- **Fluctuation fraction falls with L,** more strongly than at q = 5, r = 2. TODO.md lists this
  as a possible sampling warning; here it may equally be the crossover (pure q = 6 is first order).
  No strict double-peaked P(E).
- **Interpretation (tentative):** incomplete crossover at r = 2 and L ≤ 128, as for q = 5.

Run header (from `Cpeak.csv`):

```
q = 6, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 27, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 5, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.8502581159877813; seed beta = 0.85 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q6_r2_n27_m1e5/Cpeak_summary.csv

q = 6, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -        14.8944 +- 0.8844 [2.58]        14.0341 +- 1.0365 [4.97]
alpha/nu               -         0.5251 +- 0.0297 [6.35]         0.5263 +- 0.0379 [9.72]
alpha/nu (+B)          -         0.0082 +- 0.2013 [3.20]         0.0007 +- 0.2744 [5.55]
gamma/nu          1.7500   1.5563 +- 0.0320 (6.0) [5.53]   1.5497 +- 0.0403 (5.0) [6.86]
beta/nu           0.1250   0.1436 +- 0.0072 (2.6) [1.30]   0.1408 +- 0.0080 (2.0) [2.75]
1/nu              1.0000   1.1807 +- 0.0303 (6.0) [5.58]   1.1844 +- 0.0375 (4.9) [6.68]
nu = 1/(1/nu)     1.0000          0.8469 +- 0.0217 (7.0)          0.8443 +- 0.0268 (5.8)
```

`diagnostics.txt`:

```
q = 6, J1 = 1.0, J2 = 2.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q6_r2_n27_m1e5/Cpeak_histograms.npz
summary = ../data/BimodalJ/q6_r2_n27_m1e5/Cpeak_summary.csv
1/nu from D at the C peak = 1.1807 +- 0.0303 [chi2_red 5.58]
T_c = 1.175816 +- 0.000196  (exact self-dual T_c = 1.176113, deviation 1.5 sigma) [chi2_red 1.13]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1498; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  32: fluctuation fraction 0.1465; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  64: fluctuation fraction 0.1418; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  96: fluctuation fraction 0.1203; double-peaked 1/27 (dip < 80%), 0/27 (dip < 50%)
  L = 128: fluctuation fraction 0.1045; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
```

### `BimodalJ/q2_r5_n45/` (q = 2, J1 = 1, J2 = 5, 45 realizations, 1e4 sweeps; generated 2026-11-24)

The r = 5 counterpart of `q2_r2_n45/` at the same standard parameters (user's plan): 45
realizations × 1 worker, n_therm = 1e3, n_meas = 1e4, meas_steps = 1, all three peaks. Default
seeds: realizations 0–14 have exactly the couplings of `q2_r5/` (15 realizations, same
settings), so this dataset is a superset of it and must not be pooled with it; all 45 have the
bond positions of `q2_r2_n45/`. Wall time about 12 minutes for the three runs on 9 threads.

Files (commands as for `q3_r5_n45/`, with q = 2):
- **`{C,chi,D}peak.csv`, `{C,chi,D}peak_histograms.npz`:** `random_simulate.py 2 1 5 {C,chi,D}peak.csv
  method={C,chi,D} n_realizations=45 workers=1 n_threads=9` (scratchpad, `cp -n`).
- **`{C,chi,D}peak_summary.csv`, `fits.txt`:** `random_fss_analysis.py 2 1 5 ../data/BimodalJ/q2_r5_n45 C=… chi=… D=…`.
  For q = 2 the two-parameter fits use all L (L ≥ 24, the q = 2 default).
- **`diagnostics.txt`:** `random_peak_diagnostics.py 2 1 5 peak=X …` for X = C, chi, D (its fits use L ≥ 32).
- **`compare_vs_q2_r5_n15.txt`:** for each peak, `random_compare_runs.py a=<this run, X peak>
  b=../data/BimodalJ/q2_r5/Xpeak_histograms.npz Lmin=24` (same couplings and run length: a
  reproducibility check, and 15 vs 45 realizations).
- **Figure:** `figures/bimodal/q2/bimodal_q2_r5_n45_peak_tracking_fss.png`.

Reading (numbers in the outputs below):
- **Reproduces `q2_r5/`:** on the 15 shared couplings the exponents agree with the 15-realization
  run at each peak.
- **The three peaks disagree:** γ/ν and β/ν differ between the C, χ and D peaks by much more than
  their errors, on opposite sides of Ising; ν is above 1 at every peak. In `q3_r5_n45/` the peaks
  agree, and in `q5_r5_n45/` a similar disagreement turned out to be a run-length effect.
- **T_c:** exact at the χ peak, several σ off at the C and D peaks (with 1/ν fixed to the D-peak
  value, which is itself far from 1).
- **Convergence:** many D-peak realizations stopped at max_iters or were edge-flagged at every
  L, more than at the other peaks and than at q = 3, 5 with r = 5.
- **Open:** whether this is the log corrections of the random-bond Ising model (the reading of
  `q2_r5/`) or the 1e4-sweep run length. Needs a 1e5-sweep reference (not run yet).

Run header (from `Cpeak.csv`):

```
q = 2, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 5.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 45, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.35039822043551655; seed beta = 0.35 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 24: 1 realizations stopped at max_iters
NOTE C run, L = 24: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 24: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 32: 2 realizations stopped at max_iters
NOTE C run, L = 32: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 64: 1 realizations stopped at max_iters
NOTE C run, L = 96: 3 realizations stopped at max_iters
NOTE C run, L = 96: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: 3 realizations stopped at max_iters
NOTE C run, L = 128: 1 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q2_r5_n45/Cpeak_summary.csv
saved ../data/BimodalJ/q2_r5_n45/chipeak_summary.csv
NOTE D run, L = 24: 5 realizations stopped at max_iters
NOTE D run, L = 24: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 24: peak of averaged D is on the edge of the window overlap
NOTE D run, L = 32: 7 realizations stopped at max_iters
NOTE D run, L = 32: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 32: peak of averaged D is on the edge of the window overlap
NOTE D run, L = 64: 5 realizations stopped at max_iters
NOTE D run, L = 64: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 96: 5 realizations stopped at max_iters
NOTE D run, L = 96: 3 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 128: 7 realizations stopped at max_iters
NOTE D run, L = 128: 6 edge-flagged realization peaks dropped (avg of peaks)
NOTE D run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/BimodalJ/q2_r5_n45/Dpeak_summary.csv

q = 2, J1 = 1.0, J2 = 5.0; two-parameter fits over L >= 24
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         0.1320 +- 0.0046 [3.78]         0.1292 +- 0.0060 [4.92]         0.1298 +- 0.0040 [2.92]         0.1293 +- 0.0041 [2.28]         0.1633 +- 0.0036 [0.93]                nan +- nan [nan]
alpha/nu               -         0.1227 +- 0.0044 [4.84]         0.1228 +- 0.0058 [6.32]         0.1243 +- 0.0038 [3.82]         0.1247 +- 0.0040 [2.84]         0.1730 +- 0.0039 [3.36]                nan +- nan [nan]
gamma/nu          1.7500   1.7151 +- 0.0114 (3.1) [0.31]   1.7010 +- 0.0162 (3.0) [1.44]   1.7745 +- 0.0054 (4.6) [0.29]   1.7758 +- 0.0058 (4.5) [0.43]  1.8265 +- 0.0076 (10.0) [0.13]                nan +- nan [nan]
beta/nu           0.1250   0.1019 +- 0.0049 (4.7) [0.50]   0.0934 +- 0.0052 (6.0) [2.18]   0.1365 +- 0.0017 (6.6) [0.79]   0.1365 +- 0.0017 (6.8) [1.23]   0.0845 +- 0.0056 (7.3) [0.41]                nan +- nan [nan]
1/nu              1.0000  0.8788 +- 0.0114 (10.6) [1.08]   0.8563 +- 0.0146 (9.8) [2.86]  0.9103 +- 0.0045 (19.8) [1.49]  0.9107 +- 0.0048 (18.6) [1.49]  0.8790 +- 0.0044 (27.5) [0.94]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000          1.1379 +- 0.0147 (9.4)          1.1678 +- 0.0200 (8.4)         1.0985 +- 0.0055 (18.0)         1.0980 +- 0.0058 (17.0)         1.1377 +- 0.0057 (24.1)                nan +- nan (nan)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme; exact self-dual T_c = 2.853896
  C / avg of peaks     T_c = 2.843724 +- 0.002040 (5.0 sig) [0.32]
  C / peak of avg      not enough sizes with a value (4)
  chi / avg of peaks   T_c = 2.851028 +- 0.001329 (2.2 sig) [0.03]
  chi / peak of avg    not enough sizes with a value (5)
  D / avg of peaks     T_c = 2.834439 +- 0.002218 (8.8 sig) [1.39]
  D / peak of avg      not enough sizes with a value (2)
```

`diagnostics.txt`:

```
q = 2, J1 = 1.0, J2 = 5.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q2_r5_n45/Cpeak_histograms.npz
summary = ../data/BimodalJ/q2_r5_n45/Cpeak_summary.csv
1/nu from D at the C peak = 0.8688 +- 0.0169 [chi2_red 1.30]
T_c = 2.843824 +- 0.002578  (exact self-dual T_c = 2.853896, deviation 3.9 sigma) [chi2_red 0.43]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1071; double-peaked 1/45 (dip < 80%), 1/45 (dip < 50%)
  L =  32: fluctuation fraction 0.1048; double-peaked 1/45 (dip < 80%), 1/45 (dip < 50%)
  L =  64: fluctuation fraction 0.0989; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.0912; double-peaked 2/45 (dip < 80%), 2/45 (dip < 50%)
  L = 128: fluctuation fraction 0.0922; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
q = 2, J1 = 1.0, J2 = 5.0; chi peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q2_r5_n45/chipeak_histograms.npz
summary = ../data/BimodalJ/q2_r5_n45/chipeak_summary.csv
1/nu from D at the chi peak = 0.9134 +- 0.0064 [chi2_red 2.01]
T_c = 2.853819 +- 0.001613  (exact self-dual T_c = 2.853896, deviation 0.0 sigma) [chi2_red 0.03]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1678; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.1673; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  64: fluctuation fraction 0.1703; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  96: fluctuation fraction 0.1711; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.1730; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
q = 2, J1 = 1.0, J2 = 5.0; D peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q2_r5_n45/Dpeak_histograms.npz
summary = ../data/BimodalJ/q2_r5_n45/Dpeak_summary.csv
1/nu from D at the D peak = 0.8814 +- 0.0063 [chi2_red 1.27]
T_c = 2.836809 +- 0.002650  (exact self-dual T_c = 2.853896, deviation 6.4 sigma) [chi2_red 1.08]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.2407; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
  L =  32: fluctuation fraction 0.2367; double-peaked 1/45 (dip < 80%), 1/45 (dip < 50%)
  L =  64: fluctuation fraction 0.2281; double-peaked 1/45 (dip < 80%), 1/45 (dip < 50%)
  L =  96: fluctuation fraction 0.2224; double-peaked 1/45 (dip < 80%), 0/45 (dip < 50%)
  L = 128: fluctuation fraction 0.2203; double-peaked 0/45 (dip < 80%), 0/45 (dip < 50%)
```

`compare_vs_q2_r5_n15.txt`:

```
### C peak
a = ../data/BimodalJ/q2_r5_n45/Cpeak_histograms.npz
b = ../data/BimodalJ/q2_r5/Cpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 15): beta +0.51% +- 0.54% (+0.9); C -0.71% +- 1.10% (-0.6); chi +0.76% +- 2.51% (+0.3); M2 +8.65% +- 7.94% (+1.1); D -2.52% +- 3.78% (-0.7); beta_peak correlation 0.48
  L =  32 (n = 15): beta -0.21% +- 0.32% (-0.7); C +0.42% +- 1.07% (+0.4); chi -0.06% +- 2.80% (-0.0); M2 -2.05% +- 3.97% (-0.5); D +2.85% +- 4.02% (+0.7); beta_peak correlation 0.52
  L =  64 (n = 15): beta -0.18% +- 0.14% (-1.3); C -0.25% +- 0.70% (-0.4); chi +6.62% +- 3.78% (+1.8); M2 -2.97% +- 3.34% (-0.9); D +4.99% +- 3.82% (+1.3); beta_peak correlation 0.67
  L =  96 (n = 15): beta +0.04% +- 0.12% (+0.3); C -1.16% +- 0.72% (-1.6); chi +0.34% +- 4.39% (+0.1); M2 +3.08% +- 3.91% (+0.8); D -1.85% +- 3.96% (-0.5); beta_peak correlation 0.44
  L = 128 (n = 15): beta -0.05% +- 0.12% (-0.4); C -0.35% +- 1.47% (-0.2); chi +2.81% +- 6.73% (+0.4); M2 -2.31% +- 4.56% (-0.5); D +3.77% +- 6.11% (+0.6); beta_peak correlation 0.47
subset fits over L >= 24 (stored peaks, no edge drop)
  b, all               n = 15: 1/nu = 0.8724 +- 0.0228; beta/nu = 0.0978 +- 0.0102; gamma/nu = 1.7019 +- 0.0209
  a, shared seeds      n = 15: 1/nu = 0.8959 +- 0.0197; beta/nu = 0.1129 +- 0.0087; gamma/nu = 1.7130 +- 0.0173
  a, seeds only in a   n = 30: 1/nu = 0.8729 +- 0.0135; beta/nu = 0.0986 +- 0.0058; gamma/nu = 1.7156 +- 0.0137
  a, all               n = 45: 1/nu = 0.8802 +- 0.0116; beta/nu = 0.1026 +- 0.0051; gamma/nu = 1.7145 +- 0.0114
### chi peak
a = ../data/BimodalJ/q2_r5_n45/chipeak_histograms.npz
b = ../data/BimodalJ/q2_r5/chipeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 15): beta -0.02% +- 0.05% (-0.4); C -0.10% +- 1.01% (-0.1); chi +0.89% +- 0.43% (+2.1); M2 -0.15% +- 0.40% (-0.4); D +0.49% +- 0.78% (+0.6); beta_peak correlation 0.96
  L =  32 (n = 15): beta +0.07% +- 0.05% (+1.4); C -0.12% +- 0.81% (-0.2); chi +0.23% +- 0.39% (+0.6); M2 +0.61% +- 0.67% (+0.9); D -0.27% +- 0.88% (-0.3); beta_peak correlation 0.98
  L =  64 (n = 15): beta -0.02% +- 0.03% (-0.8); C +0.90% +- 1.10% (+0.8); chi +0.79% +- 0.42% (+1.9); M2 -0.30% +- 0.54% (-0.6); D +1.46% +- 1.05% (+1.4); beta_peak correlation 0.98
  L =  96 (n = 15): beta +0.02% +- 0.03% (+0.9); C -1.32% +- 0.74% (-1.8); chi -0.48% +- 0.42% (-1.1); M2 +0.98% +- 0.93% (+1.1); D -1.84% +- 1.08% (-1.7); beta_peak correlation 0.95
  L = 128 (n = 15): beta +0.02% +- 0.02% (+1.4); C +0.46% +- 0.58% (+0.8); chi -0.04% +- 0.35% (-0.1); M2 +0.64% +- 0.73% (+0.9); D -0.11% +- 0.65% (-0.2); beta_peak correlation 0.95
subset fits over L >= 24 (stored peaks, no edge drop)
  b, all               n = 15: 1/nu = 0.9119 +- 0.0081; beta/nu = 0.1439 +- 0.0026; gamma/nu = 1.7573 +- 0.0086
  a, shared seeds      n = 15: 1/nu = 0.9098 +- 0.0087; beta/nu = 0.1399 +- 0.0028; gamma/nu = 1.7516 +- 0.0087
  a, seeds only in a   n = 30: 1/nu = 0.9124 +- 0.0050; beta/nu = 0.1356 +- 0.0021; gamma/nu = 1.7834 +- 0.0062
  a, all               n = 45: 1/nu = 0.9103 +- 0.0045; beta/nu = 0.1365 +- 0.0017; gamma/nu = 1.7745 +- 0.0054
### D peak
a = ../data/BimodalJ/q2_r5_n45/Dpeak_histograms.npz
b = ../data/BimodalJ/q2_r5/Dpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 15): beta +0.05% +- 0.24% (+0.2); C +0.71% +- 0.59% (+1.2); chi +0.55% +- 1.56% (+0.4); M2 +1.16% +- 2.71% (+0.4); D +0.38% +- 0.68% (+0.6); beta_peak correlation 0.65
  L =  32 (n = 15): beta +0.10% +- 0.26% (+0.4); C -0.81% +- 0.79% (-1.0); chi +1.58% +- 2.38% (+0.7); M2 +3.14% +- 4.61% (+0.7); D -0.30% +- 0.77% (-0.4); beta_peak correlation 0.59
  L =  64 (n = 15): beta -0.17% +- 0.15% (-1.1); C -0.46% +- 2.55% (-0.2); chi -1.76% +- 2.14% (-0.8); M2 -3.94% +- 4.05% (-1.0); D +0.97% +- 2.17% (+0.4); beta_peak correlation 0.71
  L =  96 (n = 15): beta +0.01% +- 0.14% (+0.1); C +1.04% +- 0.72% (+1.5); chi +0.10% +- 2.83% (+0.0); M2 +2.77% +- 5.37% (+0.5); D +0.02% +- 0.75% (+0.0); beta_peak correlation 0.66
  L = 128 (n = 15): beta -0.01% +- 0.10% (-0.1); C -0.53% +- 1.03% (-0.5); chi +0.58% +- 2.35% (+0.2); M2 +2.13% +- 5.12% (+0.4); D +0.06% +- 0.97% (+0.1); beta_peak correlation 0.42
subset fits over L >= 24 (stored peaks, no edge drop)
  b, all               n = 15: 1/nu = 0.8811 +- 0.0089; beta/nu = 0.0984 +- 0.0091; gamma/nu = 1.8042 +- 0.0125
  a, shared seeds      n = 15: 1/nu = 0.8800 +- 0.0077; beta/nu = 0.0952 +- 0.0106; gamma/nu = 1.8060 +- 0.0137
  a, seeds only in a   n = 30: 1/nu = 0.8814 +- 0.0053; beta/nu = 0.0904 +- 0.0066; gamma/nu = 1.8238 +- 0.0083
  a, all               n = 45: 1/nu = 0.8810 +- 0.0044; beta/nu = 0.0899 +- 0.0060; gamma/nu = 1.8216 +- 0.0077
```

### `BimodalJ/q3_r2_n27_m1e5/` (q = 3, J1 = 1, J2 = 2; C peak only, 1e5 sweeps; generated 2026-11-24)

Run-length check for `q3_r2_n45/` (user's plan), at the settings of the q = 5, 6 `_n27_m1e5` runs:
27 realizations, one worker each, default seeds (realizations 0–26 have the couplings of
`q3_r2_n45/` and of `q3_r2/` for 0–14; **not independent of either, do not pool**), n_therm = 1e3,
n_meas = 1e5, meas_steps = 5, C peak only. Wall time about 14 minutes on 9 threads.

Files (commands as for `q5_r2_n27_m1e5/`, with q = 3): `Cpeak.csv`, `Cpeak_histograms.npz`,
`Cpeak_summary.csv`, `fits.txt`, `diagnostics.txt`, and `compare_Cpeak_n45_1e4_vs_this.txt`
(`random_compare_runs.py a=../data/BimodalJ/q3_r2_n45/Cpeak_histograms.npz b=<this run>`: same 27
couplings, 1e4 against 1e5 sweeps). Figure `figures/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss.png`.

Reading (numbers in the outputs below):
- **Same qualitative picture as `q3_r2_n45/`:** ν below 1, γ/ν close to both Ising and pure
  q = 3, β/ν above Ising, the power-law α/ν positive while the background fit allows a smaller value;
  T_c agrees with the exact self-dual value.
- **Mild run-length effect at the C peak:** the paired per-realization peaks show the same
  pattern as `q5_r5_n45/` vs 1e5, weaker: at L = 24, 32 the 1e4 peaks sit at higher β with higher
  ⟨m²⟩ and lower D (about 2–3σ), at L = 96 the other way (about 2σ). On the shared couplings the
  1e4 C-peak β/ν is higher than at 1e5 by about 3σ; ν and γ/ν move by less than 2σ.
- **Open (user's plan):** measure the autocorrelation times directly.

Run header (from `Cpeak.csv`):

```
q = 3, bimodal random bonds P(J) = 0.5 delta(J - 1.0) + 0.5 delta(J - 2.0), fixed fraction (exactly half J1)
periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_realizations = 27, workers per realization = 1 (9 threads), disorder seed = 0 + 1000*L + r
n_therm = 1000, n_meas = 100000, meas_steps = 5, max_iters = 5, method = C
stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
exact self-dual beta_c = 0.6931471805599452; seed beta = 0.69 (truncated to 2 d.p.)
histogram bins: min_E = -L^2 (J1 + J2), max_E = 0, delta_E = J1 = 1.0
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
values at each realization's own peak (worker-averaged if workers > 1); *_std = std over realizations (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
```

`fits.txt`:

```
NOTE C run, L = 96: 1 realizations stopped at max_iters
saved ../data/BimodalJ/q3_r2_n27_m1e5/Cpeak_summary.csv

q = 3, J1 = 1.0, J2 = 2.0; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising                C / avg of peaks                 C / peak of avg
c slope vs ln L        -         1.8689 +- 0.0389 [1.76]         1.8634 +- 0.0394 [1.71]
alpha/nu               -         0.3455 +- 0.0071 [7.32]         0.3444 +- 0.0072 [7.75]
alpha/nu (+B)          -         0.1029 +- 0.0705 [2.67]         0.0939 +- 0.0701 [2.65]
gamma/nu          1.7500   1.7281 +- 0.0083 (2.6) [4.08]   1.7268 +- 0.0088 (2.7) [4.15]
beta/nu           0.1250   0.1351 +- 0.0026 (3.8) [0.02]   0.1347 +- 0.0025 (3.9) [0.03]
1/nu              1.0000  1.1156 +- 0.0086 (13.4) [3.74]  1.1149 +- 0.0089 (12.9) [3.89]
nu = 1/(1/nu)     1.0000         0.8964 +- 0.0069 (14.9)         0.8969 +- 0.0072 (14.4)
```

`diagnostics.txt`:

```
q = 3, J1 = 1.0, J2 = 2.0; C peak, average of peaks, fits over L >= 32
histograms = ../data/BimodalJ/q3_r2_n27_m1e5/Cpeak_histograms.npz
summary = ../data/BimodalJ/q3_r2_n27_m1e5/Cpeak_summary.csv
1/nu from D at the C peak = 1.1156 +- 0.0086 [chi2_red 3.74]
T_c = 1.442627 +- 0.000163  (exact self-dual T_c = 1.442695, deviation 0.4 sigma) [chi2_red 0.40]
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak; double-peaked P(E) at each worker's own peak
  L =  24: fluctuation fraction 0.1086; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  32: fluctuation fraction 0.1077; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  64: fluctuation fraction 0.1095; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L =  96: fluctuation fraction 0.1058; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
  L = 128: fluctuation fraction 0.1057; double-peaked 0/27 (dip < 80%), 0/27 (dip < 50%)
```

`compare_Cpeak_n45_1e4_vs_this.txt`:

```
a = ../data/BimodalJ/q3_r2_n45/Cpeak_histograms.npz
b = ../data/BimodalJ/q3_r2_n27_m1e5/Cpeak_histograms.npz
paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)
  L =  24 (n = 27): beta +0.13% +- 0.05% (+2.9); C -0.97% +- 0.89% (-1.1); chi -2.70% +- 1.14% (-2.4); M2 +3.15% +- 0.99% (+3.2); D -3.45% +- 1.41% (-2.4); beta_peak correlation 0.44
  L =  32 (n = 27): beta +0.08% +- 0.03% (+2.6); C -1.93% +- 0.94% (-2.1); chi -2.71% +- 1.13% (-2.4); M2 +2.77% +- 1.03% (+2.7); D -3.90% +- 1.44% (-2.7); beta_peak correlation 0.36
  L =  64 (n = 27): beta -0.00% +- 0.02% (-0.2); C +0.99% +- 1.23% (+0.8); chi -0.54% +- 1.19% (-0.5); M2 +0.34% +- 1.41% (+0.2); D +0.57% +- 1.95% (+0.3); beta_peak correlation 0.37
  L =  96 (n = 27): beta -0.04% +- 0.02% (-2.0); C +1.07% +- 1.09% (+1.0); chi +3.06% +- 1.55% (+2.0); M2 -4.01% +- 2.03% (-2.0); D +5.32% +- 2.53% (+2.1); beta_peak correlation 0.29
  L = 128 (n = 27): beta +0.01% +- 0.02% (+0.7); C -2.44% +- 1.10% (-2.2); chi -2.13% +- 1.98% (-1.1); M2 +1.30% +- 2.43% (+0.5); D -2.02% +- 2.73% (-0.7); beta_peak correlation 0.22
subset fits over L >= 32 (stored peaks, no edge drop)
  b, all               n = 27: 1/nu = 1.1160 +- 0.0087; beta/nu = 0.1354 +- 0.0027; gamma/nu = 1.7284 +- 0.0084
  a, shared seeds      n = 27: 1/nu = 1.1632 +- 0.0175; beta/nu = 0.1517 +- 0.0062; gamma/nu = 1.7584 +- 0.0135
  a, seeds only in a   n = 18: 1/nu = 1.1567 +- 0.0279; beta/nu = 0.1627 +- 0.0102; gamma/nu = 1.7356 +- 0.0184
  a, all               n = 45: 1/nu = 1.1577 +- 0.0159; beta/nu = 0.1565 +- 0.0055; gamma/nu = 1.7452 +- 0.0119
```

### `BimodalJ/autocorrelation_L128/` (autocorrelation times at L = 128; generated 2026-11-24)

Order-of-magnitude autocorrelation times at the C peak, to calibrate n_meas (user's plan), from
`Numba_Optimized/random_autocorrelation.py`. For realizations 0–8 of a saved C-peak run (same
seeds, so the same couplings), each lattice is thermalized as in production (n_therm = 1e3
adaptive sweeps, then fixed n_clusters) at that realization's saved β_peak, and E and m² are
recorded after every sweep. The normalized autocorrelation comes from `np.correlate` on the
mean-subtracted series (each lag divided by its number of pairs). τ_exp is the first lag where it
drops below 1/e; τ_int is ½ + Σρ(t) with the window W ≥ 6τ_int. Units: lattice sweeps (the unit of
n_meas). 9 realizations in parallel on 9 threads; about 10 s per case at 1e4 sweeps.

Couplings and β_peak from `q3_r2_n27_m1e5/`, `q3_r5_n45/`, `q{5,6}_r{2,5}_n27_m1e5/` (`Cpeak_histograms.npz`).

Files:
- **`q{q}_r{r}_m1e4.npz`, `.txt`** (q = 3, 5, 6; r = 2, 5): 1e4-sweep series. Command:
  `random_autocorrelation.py q 1 r <Cpeak_histograms.npz> out.npz L=128 n_realizations=9`;
  `.txt` is its printed output, unedited. The npz holds the time series (`E`, `M2`), β, seeds,
  n_clusters and the τ values per realization.
- **`q{5,6}_r{2,5}_m1e5.npz`, `.txt`:** the same with `n_meas=1e5` (longer series, since τ is long there).
- **`tau_exp_E.csv`:** mean τ_exp(E) over realizations; rows r = 2, 5, columns q = 3, 5, 6; the
  1e5 series where available. From `random_tau_table.py ../data/BimodalJ/autocorrelation_L128
  ../data/BimodalJ/autocorrelation_L128/tau_exp_E.csv q=3,5,6 r=2,5`.
- **`tau_table.txt`:** printed output of that command (mean, std, max of τ_exp and τ_int, E and m², per cell).

Reading (numbers in the outputs below):
- τ is short for q = 3 at both r and for q = 5, 6 at r = 5, and an order of magnitude longer for
  q = 5, 6 at r = 2, with a broad spread between realizations (one q = 6, r = 2 realization is far
  above the rest; the 1e4 series underestimated it).
- n_therm = 1e3 adaptive sweeps is long compared with τ in every case.
- Independent measurements per realization, N/(2τ_int): the 1e4 runs whose C peak was biased
  (`q5_r5_n45/`) or mildly biased (`q3_r2_n45/`) had a few hundred; the 1e5 runs confirmed
  reproducible had of order a thousand or more. The q = 5, 6, r = 2 runs at 1e5 sweeps have only
  a few hundred, so they are probably still short.

`tau_table.txt`:

```
q = 3, r = 2 (q3_r2_m1e4.npz): tau_exp_E mean 15.39 std 3.86 max 22.73; tau_int_E mean 14.97 std 4.19 max 24.30; tau_exp_M2 mean 9.31 std 2.11 max 12.98; tau_int_M2 mean 10.44 std 2.45 max 15.44
q = 5, r = 2 (q5_r2_m1e5.npz): tau_exp_E mean 135.05 std 57.86 max 248.19; tau_int_E mean 143.43 std 69.91 max 282.41; tau_exp_M2 mean 98.15 std 44.71 max 185.18; tau_int_M2 mean 112.56 std 54.20 max 210.71
q = 6, r = 2 (q6_r2_m1e5.npz): tau_exp_E mean 314.13 std 242.82 max 971.23; tau_int_E mean 330.98 std 253.91 max 1019.19; tau_exp_M2 mean 229.26 std 162.94 max 669.44; tau_int_M2 mean 264.70 std 200.00 max 810.16
q = 3, r = 5 (q3_r5_m1e4.npz): tau_exp_E mean 8.05 std 1.34 max 9.99; tau_int_E mean 9.21 std 2.24 max 13.57; tau_exp_M2 mean 4.04 std 1.13 max 5.40; tau_int_M2 mean 5.29 std 1.60 max 7.58
q = 5, r = 5 (q5_r5_m1e5.npz): tau_exp_E mean 30.90 std 4.12 max 34.95; tau_int_E mean 33.44 std 4.59 max 37.92; tau_exp_M2 mean 18.06 std 3.68 max 22.79; tau_int_M2 mean 21.98 std 4.21 max 26.59
q = 6, r = 5 (q6_r5_m1e5.npz): tau_exp_E mean 47.98 std 11.53 max 72.92; tau_int_E mean 49.83 std 11.87 max 78.13; tau_exp_M2 mean 30.22 std 8.30 max 43.07; tau_int_M2 mean 34.99 std 8.34 max 50.02
saved ../data/BimodalJ/autocorrelation_L128/tau_exp_E.csv
```

`tau_exp_E.csv`:

```
# mean over realizations of tau_exp(E), in lattice sweeps, at each realization's C-peak beta, L = 128
# tau_exp = first lag where the normalized energy autocorrelation drops below 1/e (random_autocorrelation.py)
# rows: r = J2/J1 (bimodal, J1 = 1); columns: q
# q = 3, r = 2: ../data/BimodalJ/autocorrelation_L128/q3_r2_m1e4.npz, n_meas = 10000, 9 realizations
# q = 5, r = 2: ../data/BimodalJ/autocorrelation_L128/q5_r2_m1e5.npz, n_meas = 100000, 9 realizations
# q = 6, r = 2: ../data/BimodalJ/autocorrelation_L128/q6_r2_m1e5.npz, n_meas = 100000, 9 realizations
# q = 3, r = 5: ../data/BimodalJ/autocorrelation_L128/q3_r5_m1e4.npz, n_meas = 10000, 9 realizations
# q = 5, r = 5: ../data/BimodalJ/autocorrelation_L128/q5_r5_m1e5.npz, n_meas = 100000, 9 realizations
# q = 6, r = 5: ../data/BimodalJ/autocorrelation_L128/q6_r5_m1e5.npz, n_meas = 100000, 9 realizations
# generated 2026-11-24 by random_tau_table.py
# r, q=3, q=5, q=6
2.00,15.39,135.05,314.13
5.00,8.05,30.90,47.98
```

## Bimodal data collection closed (2026-11-24)

User decision: no further bimodal runs for now. The datasets of record for the r = 2 vs r = 5
comparison are `q{2,3}_r{2,5}_n45/` (1e4 sweeps, three peaks) and `q{5,6}_r{2,5}_n27_m1e5/`
(1e5 sweeps, C peak), with `q3_r2_n27_m1e5/` as the q = 3 run-length cross-check.

Caveat for the r = 2, q = 5, 6 exponents: by `autocorrelation_L128/`, the 1e5-sweep runs span only
a few hundred τ_exp(E) per realization at L = 128 (about 10² for the slowest q = 6 realization),
the range where shorter runs elsewhere showed a run-length bias at the C peak. The exponents are
quoted with that caveat; the qualitative result (an incomplete crossover at r = 2, Ising-like
exponents at r = 5) is the same in every dataset. A 5e5-sweep check is described in TODO.md but
not planned.

## Uniform J: autocorrelation times at L = 128 (`ConstantJ/autocorrelation_L128/`; generated 2026-11-24)

From `Numba_Optimized/uniform_autocorrelation.py` (same recording and τ estimators as
`random_autocorrelation.py`, with J = 1): 9 independent runs on 9 threads at the L = 128 `beta0`
of each q's `run2_Cpeak_histograms.npz` (the β of the converged C-peak run), each thermalized as in
production (n_therm = 1e3 adaptive sweeps, then fixed n_clusters), E and m² recorded after every
sweep. The runs differ only in their thermal noise. τ in lattice sweeps.

Files:
- **`q{2,3,4}_m1e4.npz`, `.txt`:** 1e4-sweep series. `uniform_autocorrelation.py q
  ../data/ConstantJ/q{q}/run2_Cpeak_histograms.npz out.npz` (defaults L = 128, 9 runs); `.txt` is
  its printed output, unedited.
- **`q{3,4}_m1e5.npz`, `.txt`:** the same with `n_meas=1e5` (τ is long there).
- **`tau_table.csv`, `tau_table.txt`:** `uniform_tau_table.py ../data/ConstantJ/autocorrelation_L128
  ../data/ConstantJ/autocorrelation_L128/tau_table.csv q=2,3,4` and its printed output: one row per q,
  mean and std of τ_exp and τ_int for E and m² (1e5 series where available), and N_eff_1e4, the
  independent measurements per worker in a 1e4-sweep run.

Reading (numbers in the table below):
- τ grows steeply with q at fixed L. q = 2 is fast; q = 3 and especially q = 4 are not.
- **The run-2 data (8 workers × 1e4 sweeps per peak) is well sampled at q = 2 but has few
  independent measurements per worker at q = 3 and very few at q = 4,** in the range where the
  bimodal runs showed a run-length bias at the C peak. The q = 4 deviations attributed to log
  corrections may partly be a run-length effect.
- τ per sweep tracks each run's n_clusters (fewer clusters per sweep, longer τ), so part of the
  spread between runs comes from the sweep length, not from the statistics.

`tau_table.txt`:

```
uniform J = 1, L = 128, at the L = 128 beta0 of each q's run2 C-peak run (uniform_autocorrelation.py)
tau in lattice sweeps; mean and std over independent runs; tau_exp = first lag with rho < 1/e; tau_int windowed (W >= 6 tau_int)
N_eff_1e4 = 1e4/(2 max tau_int): independent measurements per worker in a 1e4-sweep run
q = 2: ../data/ConstantJ/autocorrelation_L128/q2_m1e4.npz, 9 independent runs, beta = np.float64(0.8791675625311868)
q = 3: ../data/ConstantJ/autocorrelation_L128/q3_m1e5.npz, 9 independent runs, beta = np.float64(1.0036170834047278)
q = 4: ../data/ConstantJ/autocorrelation_L128/q4_m1e5.npz, 9 independent runs, beta = np.float64(1.0974692606106013)
generated 2026-11-24 by uniform_tau_table.py
q, n_meas, tau_exp_E, tau_exp_E_std, tau_int_E, tau_int_E_std, tau_exp_M2, tau_exp_M2_std, tau_int_M2, tau_int_M2_std, N_eff_1e4
2.00, 10000.00, 3.12, 0.14, 3.33, 0.25, 1.59, 0.04, 2.01, 0.12, 1336.95
3.00, 100000.00, 22.40, 3.12, 23.87, 3.94, 14.50, 1.95, 16.90, 2.47, 173.17
4.00, 100000.00, 125.81, 26.05, 124.47, 24.79, 97.17, 22.38, 102.46, 19.62, 32.25
saved ../data/ConstantJ/autocorrelation_L128/tau_table.csv
```

## Uniform J, q = 2: peak-tracking figure; `fss_plot_peaks.py` fix (2026-11-24)

`figures/UniformJ/q2/q2_peak_tracking_fss_v2.png`, from `fss_plot_peaks.py 2 <png>
C=../data/ConstantJ/q2/run2_Cpeak_histograms.npz chi=…run2_chipeak… D=…run2_Dpeak…` (no new
simulation). Fix in `fss_plot_peaks.py`: for q = 2 the heat-capacity panel was fitted with a power
law and its exponent was shown in the table as "c slope vs ln L"; it now fits a + b ln L and shows
b against the exact Onsager slope. The table values now agree with the run-2 fits above (from
`fss_histogram_analysis.py`, which was always correct). `q2_peak_tracking_fss.png` in the same
folder was made before the fix and has the wrong c entry; the q = 3, 4 figures are unaffected
(q > 2 code path).

## q = 4, run 3: 1e5 sweeps (`ConstantJ/q4/run3_*`; generated 2026-11-24)

Run-length check of run 2 (user's plan): at L = 128 τ_exp(E) is about 125 sweeps
(`ConstantJ/autocorrelation_L128/`), so the 1e4-sweep run 2 had only a few tens of independent
measurements per worker. Run 3 is run 2 with n_meas = 1e5 and meas_steps = 5 (2e4 recorded
measurements per worker); everything else as in run 2 (8 workers, n_therm = 1e3, max_iters = 5,
L = 24–128, seed β = 1.09, bins min_E = −2L², delta_E = 1). Wall time about 6–7 minutes per peak
run with 8 threads. `fss_simulate.py` gained `n_meas=` and `meas_steps=` options for this (defaults
unchanged; the header records the values).

| File (`ConstantJ/q4/`) | Script | Contents |
|---|---|---|
| `run3_{C,chi,D}peak.csv` + `_histograms.npz` | `fss_simulate.py 4 run3_{C,chi,D}peak.csv {C,chi,D} n_meas=1e5 meas_steps=5` (scratchpad, `cp -n`) | converged on each peak; final-iteration histograms |
| `run3_*_summary.csv`, `run3_fits.txt` | `fss_histogram_analysis.py 4 ../data/ConstantJ/q4 C=…run3_Cpeak… chi=… D=…` | per-L values at each peak; `run3_fits.txt` is the printed output, unedited |

Figure: `figures/UniformJ/q4/q4_run3_peak_tracking_fss.png` (`fss_plot_peaks.py 4 … C=… chi=… D=…`).

Reading (numbers in `run3_fits.txt` below; run 2 in the q = 4 section above):
- **The run-2 deviations are not a run-length effect.** α/ν, γ/ν and ν come out where run 2 put
  them, with errors 3–4× smaller, so the deviations from the exact values are now many σ. They are
  the q = 4 logarithmic corrections, as the scratch log-correction check suggested.
- β/ν at the D peak moved up by a couple of σ between the runs; the other β/ν values agree.
- The background fit no longer brings α/ν towards 1 (it spreads between peaks), consistent with the
  corrections being multiplicative logs rather than a constant background.
- T_c agrees with the exact value at every peak within a few σ of its (now very small) error.

Run header (from `run3_Cpeak.csv`):

```
q = 4, J_ij = 1 (uniform), periodic L x L square lattice
L_array = [24, 32, 64, 96, 128]
n_therm = 1000, n_meas = 100000, meas_steps = 5
parallel_workers = 8, max_iters = 5, method = C
seed beta = 1.09 (ln(1+sqrt(q)) truncated to 2 d.p.)
histogram bins: min_E = -2*L*L, max_E = 0, delta_E = 1
C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>
*_std = std over parallel workers (not standard error)
generated 2026-11-24
L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std
```

`run3_fits.txt`:

```
saved ../data/ConstantJ/q4/run3_Cpeak_summary.csv
saved ../data/ConstantJ/q4/run3_chipeak_summary.csv
saved ../data/ConstantJ/q4/run3_Dpeak_summary.csv

q = 4, L = [32, 64, 96, 128] (background fit: all L); columns: value +- error (deviation from exact in sigma) [chi2_red]
                      exact                               Cpk                             chipk                               Dpk
alpha/nu             1.0000    0.7598 +- 0.0073 (32.7) [0.05]    0.7635 +- 0.0095 (24.9) [3.64]    0.7481 +- 0.0065 (38.8) [0.03]
alpha/nu (+B)        1.0000     0.7548 +- 0.0350 (7.0) [0.08]     0.8670 +- 0.0458 (2.9) [1.24]    0.6800 +- 0.0309 (10.4) [0.74]
gamma/nu             1.7500    1.8103 +- 0.0056 (10.7) [1.30]     1.8005 +- 0.0059 (8.5) [0.20]     1.7792 +- 0.0038 (7.7) [0.91]
beta/nu              0.1250     0.1330 +- 0.0035 (2.3) [0.25]     0.1264 +- 0.0012 (1.2) [3.34]     0.1465 +- 0.0033 (6.4) [0.29]
1/nu                 1.5000     1.4135 +- 0.0088 (9.8) [0.03]    1.3978 +- 0.0079 (12.9) [2.81]    1.4041 +- 0.0058 (16.5) [0.07]
nu = 1/(1/nu)        0.6667            0.7075 +- 0.0044 (9.2)           0.7154 +- 0.0041 (12.0)           0.7122 +- 0.0029 (15.5)

T_c from peak shift, 1/nu fixed to the D-peak value 1.4041; exact T_c = 0.91024
  Cpk    T_c = 0.91030 +- 0.00003 (2.3 sig) [1.18]
  chipk  T_c = 0.91023 +- 0.00002 (0.2 sig) [2.13]
  Dpk    T_c = 0.91035 +- 0.00003 (3.4 sig) [0.25]
```

### q = 4: log-corrected fits of run 3 (`ConstantJ/q4/run3_logfits.txt`; generated 2026-11-24)

Printed output, unedited, of `Numba_Optimized/uniform_q4_log_fits.py C=../data/ConstantJ/q4/run3_Cpeak_summary.csv
chi=…run3_chipeak_summary.csv D=…run3_Dpeak_summary.csv` (reads the saved run-3 summaries; no new
simulation). For each observable at each peak it fits, in log space: a pure power law; the exact
leading log correction (L^x (ln L)^p0 with p0 exact: −3/2 for c, −1/8 for L²χ, +1/8 for ⟨m²⟩, −3/4
for D) with x free; the exact exponent with the log power free; the leading log plus a subleading
(ln ln L)/ln L term (three parameters, all L); and the fully exact form (amplitude only).

Reading (numbers below):
- **The exact leading form is rejected at L ≤ 128** (reduced χ² of tens to about a hundred).
- **Thermal exponents are bracketed:** for c and D the pure power law gives exponents below exact
  and the leading-log fit above exact, at every peak (as in the scratch check of run 2).
- **Magnetic exponents are not:** for L²χ and ⟨m²⟩ both fits lie on the same side of exact, and
  the free log power has the opposite sign to the exact one, so the subleading corrections dominate.
- **The subleading fit is not usable:** with five sizes the (ln ln L)/ln L term is nearly degenerate
  with the others, giving large coefficients and exponents that scatter between peaks.
- Conclusion: the L range is too small to resolve the q = 4 log corrections; the exact exponents
  are only bracketed for the thermal observables.

`run3_logfits.txt`:

```
q = 4 log-corrected fits; two-parameter fits over L >= 32, lead+sub over all L
C = ../data/ConstantJ/q4/run3_Cpeak_summary.csv
chi = ../data/ConstantJ/q4/run3_chipeak_summary.csv
D = ../data/ConstantJ/q4/run3_Dpeak_summary.csv
value +- error [chi2_red]; exponent x of L, log power p of ln L, subleading coefficient b

C peak
  c        exact x = +1.0000, p = -1.5000
    power      x = +0.7598 +- 0.0073 [0.05]
    lead log   x = +1.1295 +- 0.0073 [1.92]
    free log   p = -0.9732 +- 0.0298 [0.76]
    lead+sub   x = +1.5618 +- 0.1053, b = +18.258 +- 4.628 [0.37]
    exact      [104.79]
  L^2 chi  exact x = +1.7500, p = -0.1250
    power      x = +1.8103 +- 0.0056 [1.30]
    lead log   x = +1.8408 +- 0.0056 [1.67]
    free log   p = +0.2480 +- 0.0230 [0.71]
    lead+sub   x = +2.1561 +- 0.0930, b = +13.266 +- 4.061 [0.43]
    exact      [88.25]
  <m^2>    exact x = -0.2500, p = +0.1250
    power      x = -0.2660 +- 0.0070 [0.25]
    lead log   x = -0.2969 +- 0.0070 [0.24]
    free log   p = -0.0646 +- 0.0283 [0.27]
    lead+sub   x = -0.4497 +- 0.0996, b = -6.399 +- 4.403 [0.38]
    exact      [15.10]
  D        exact x = +1.5000, p = -0.7500
    power      x = +1.4135 +- 0.0088 [0.03]
    lead log   x = +1.5983 +- 0.0088 [0.58]
    free log   p = -0.3501 +- 0.0357 [0.19]
    lead+sub   x = +1.9491 +- 0.1289, b = +14.783 +- 5.681 [0.09]
    exact      [41.87]

chi peak
  c        exact x = +1.0000, p = -1.5000
    power      x = +0.7635 +- 0.0095 [3.64]
    lead log   x = +1.1316 +- 0.0095 [0.48]
    free log   p = -0.9664 +- 0.0386 [1.21]
    lead+sub   x = +1.2768 +- 0.1553, b = +5.970 +- 6.769 [0.93]
    exact      [64.44]
  L^2 chi  exact x = +1.7500, p = -0.1250
    power      x = +1.8005 +- 0.0059 [0.20]
    lead log   x = +1.8313 +- 0.0059 [0.09]
    free log   p = +0.2037 +- 0.0241 [0.52]
    lead+sub   x = +1.9005 +- 0.0846, b = +2.868 +- 3.738 [0.24]
    exact      [62.57]
  <m^2>    exact x = -0.2500, p = +0.1250
    power      x = -0.2528 +- 0.0024 [3.34]
    lead log   x = -0.2840 +- 0.0024 [4.93]
    free log   p = -0.0123 +- 0.0096 [3.21]
    lead+sub   x = -0.3538 +- 0.0356, b = -3.006 +- 1.570 [3.61]
    exact      [70.18]
  D        exact x = +1.5000, p = -0.7500
    power      x = +1.3978 +- 0.0079 [2.81]
    lead log   x = +1.5822 +- 0.0079 [0.78]
    free log   p = -0.4183 +- 0.0322 [1.51]
    lead+sub   x = +1.5664 +- 0.1168, b = -0.773 +- 5.133 [0.82]
    exact      [36.39]

D peak
  c        exact x = +1.0000, p = -1.5000
    power      x = +0.7481 +- 0.0065 [0.03]
    lead log   x = +1.1203 +- 0.0065 [0.98]
    free log   p = -1.0145 +- 0.0261 [0.37]
    lead+sub   x = +1.7099 +- 0.0804, b = +24.873 +- 3.560 [0.08]
    exact      [115.13]
  L^2 chi  exact x = +1.7500, p = -0.1250
    power      x = +1.7792 +- 0.0038 [0.91]
    lead log   x = +1.8104 +- 0.0038 [1.16]
    free log   p = +0.1175 +- 0.0153 [0.71]
    lead+sub   x = +2.1415 +- 0.0494, b = +13.988 +- 2.180 [0.58]
    exact      [84.31]
  <m^2>    exact x = -0.2500, p = +0.1250
    power      x = -0.2929 +- 0.0067 [0.29]
    lead log   x = -0.3240 +- 0.0067 [0.25]
    free log   p = -0.1723 +- 0.0269 [0.39]
    lead+sub   x = -0.1588 +- 0.1183, b = +6.953 +- 5.173 [0.27]
    exact      [40.85]
  D        exact x = +1.5000, p = -0.7500
    power      x = +1.4041 +- 0.0058 [0.07]
    lead log   x = +1.5878 +- 0.0058 [0.31]
    free log   p = -0.3914 +- 0.0237 [0.04]
    lead+sub   x = +1.8267 +- 0.0910, b = +10.037 +- 3.998 [0.01]
    exact      [76.44]
```

## Gaussian random bonds (`GaussianJ/`)

**Model:** J_ij drawn from a Gaussian N(μ, σ²) truncated to [J_min, J_max]; draws outside the
range are redrawn from the same Gaussian (`tools.generate_gaussian_J`). The folder name
`q{q}_mu{μ}_s{σ}_n{N}` gives q, μ, σ and the number of realizations. Energies and T are in
absolute units (J = 1 is the unit, not the mean bond).
- **Realizations:** for each L, one base set of 2L² couplings is drawn with seed
  base_seed + 1000·L (default base_seed = 0). Its sample mean is kept as drawn (not shifted to μ).
  Realization 0 is the base set in drawn order (layer 0 then layer 1, row-major, reshaped to
  (2, L, L)); realization r > 0 is `np.random.default_rng(1000·L + r).permutation(base set)`.
  All realizations at one L therefore share the same coupling multiset and ground-state energy
  −ΣJ, so they share one bin grid. The seed numbers are the same as in the bimodal runs (by
  choice; the Gaussian draws are unrelated to the bimodal ones).
- **No exact β_c:** the model is not self-dual. The seed β for the peak runs comes from direct
  (no-histogram) Wolff scans of c(β) (`Numba_Optimized/gaussian_seed_scan.py`).
- **Monte Carlo random numbers** (spin updates) come from Numba's unseeded `np.random`, as in all
  other runs: results are statistically, not bitwise, reproducible.

### `GaussianJ/q3_mu5_s1_n45/seed_peak_finding/`: seed-β scans (q = 3, μ = 5, σ = 1, J ∈ [1, 9]; generated 2026-11-24)

All four files below were first saved in `GaussianJ/q3_mu5_s1_n45/` and then moved by the user into
`seed_peak_finding/` (2026-11-24; checked byte-identical with `cmp` afterwards). The paths printed
inside `seed_peak.txt` are the pre-move paths; to reproduce, use the `seed_peak_finding/` paths.

Three direct Wolff scans of the per-spin heat capacity c = C/L² vs β on realization 0 at
L = 96, each with 27 evenly spaced β values (`np.linspace`), n_therm = 1000, meas_steps = 1,
9 Numba threads (`compute_temperature_dependence` in `Wolff2DPotts.py`, per-spin output).
Columns `beta, e, m, c`: e = ⟨E⟩/L², m = ⟨m⟩, c = C/L². Run from `Numba_Optimized/`, written to
the session scratchpad and copied here with `cp -n` (checked identical with `cmp`):

- **`seed_scan_L96_coarse_m1e4.csv`:** β over ln(1+√3)/5 · (1 ∓ 0.1) (the uniform-J q = 3 β_c
  for J = μ), n_meas = 1e4.
  `python gaussian_seed_scan.py 3 5 1 1 9 96 <scratch>/seed_scan_L96.csv`
- **`seed_scan_L96_fine_m1e4.csv`:** β over 0.2025567424234645 · (1 ∓ 0.01), centered on the
  coarse grid maximum, n_meas = 1e4.
  `python gaussian_seed_scan.py 3 5 1 1 9 96 <scratch>/seed_scan_L96_fine1.csv center=0.2025567424234645 spread=0.01`
- **`seed_scan_L96_fine_m1e5.csv`:** same β grid as the fine scan, n_meas = 1e5. Its header also
  records the full command line (added to the script before this run; the two earlier headers
  hold the same parameters but not the command line, given above instead).
  `python gaussian_seed_scan.py 3 5 1 1 9 96 <scratch>/seed_scan_L96_fine_m1e5.csv center=0.2025567424234645 spread=0.01 n_meas=1e5`

The "seed beta (2 d.p.)" line in the scan headers is the grid maximum truncated to 2 d.p.; it is
**not** the seed used. Truncating to 2 d.p. puts the seed several reweighting windows (1/σ_E)
below the L ≥ 96 peaks, more than in the bimodal runs. Proposed instead (pending user
confirmation, 2026-11-24): seed the peak runs at the fitted peak of the 1e5 scan truncated to
3 d.p., **β_seed = 0.203**.

- **`seed_peak.txt`:** printed output of
  `python gaussian_seed_peak.py ../figures/GaussianJ/q3/gaussian_q3_mu5_s1_seed_scan_L96.png
  ../data/GaussianJ/q3_mu5_s1_n45/seed_scan_L96_{coarse_m1e4,fine_m1e4,fine_m1e5}.csv`
  (pre-move paths; now `../data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_…`)
  (unedited): each scan's header, its grid maximum and quadratic fits of c(β) over
  |β − β_argmax| ≤ w for w = 0.0008, 0.001, 0.0012, 0.0015 (fit error from the residual-scaled
  polyfit covariance). The coarse grid is too sparse for the fit.
- **Figures:** `figures/GaussianJ/q3/gaussian_q3_mu5_s1_seed_scan_L96.png` (from the command
  above; overlapping β tick labels) and `..._seed_scan_L96_v2.png` (same command and inputs after
  limiting the number of ticks; its printed text was identical to `seed_peak.txt` apart from the
  `saved` line). c vs β per scan, with the w = 0.0008 quadratic fit.

`seed_peak.txt`:

```
== ../data/GaussianJ/q3_mu5_s1_n45/seed_scan_L96_coarse_m1e4.csv
   q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn), realization 0
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(4.995853450254141)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 10000, meas_steps = 1, 9 threads
   27 betas in 0.2010105077484762 * (1 -+ 0.1)
   c peak at beta = np.float64(0.2025567424234645) (index 14); seed beta (2 d.p.) = 0.2
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-24
   beta, e, m, c
   grid maximum: beta = 0.202557, c = 7.9704 (index 14 of 27), grid spacing = 1.546e-03
   quadratic fit, half-width 0.0008: fewer than 5 points
   quadratic fit, half-width 0.001: fewer than 5 points
   quadratic fit, half-width 0.0012: fewer than 5 points
   quadratic fit, half-width 0.0015: fewer than 5 points

== ../data/GaussianJ/q3_mu5_s1_n45/seed_scan_L96_fine_m1e4.csv
   q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn), realization 0
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(4.995853450254141)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 10000, meas_steps = 1, 9 threads
   27 betas in 0.2025567424234645 * (1 -+ 0.01)
   c peak at beta = np.float64(0.20302418105982634) (index 16); seed beta (2 d.p.) = 0.2
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-24
   beta, e, m, c
   grid maximum: beta = 0.203024, c = 8.1448 (index 16 of 27), grid spacing = 1.558e-04
   quadratic fit, half-width 0.0008: beta_peak = 0.203116 +- 0.000131 (11 points, residual rms in c = 0.375)
   quadratic fit, half-width 0.001: beta_peak = 0.203082 +- 0.000064 (13 points, residual rms in c = 0.367)
   quadratic fit, half-width 0.0012: beta_peak = 0.203130 +- 0.000068 (15 points, residual rms in c = 0.374)
   quadratic fit, half-width 0.0015: beta_peak = 0.203117 +- 0.000048 (19 points, residual rms in c = 0.359)
   fitted beta_peak over half-widths: min 0.203082, max 0.203130

== ../data/GaussianJ/q3_mu5_s1_n45/seed_scan_L96_fine_m1e5.csv
   q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn), realization 0
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(4.995853450254141)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 100000, meas_steps = 1, 9 threads
   27 betas in 0.2025567424234645 * (1 -+ 0.01), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 5 1 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/seed_scan_L96_fine_m1e5.csv center=0.2025567424234645 spread=0.01 n_meas=1e5
   c peak at beta = np.float64(0.20302418105982634) (index 16); seed beta (2 d.p.) = 0.2
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-24
   beta, e, m, c
   grid maximum: beta = 0.203024, c = 8.0841 (index 16 of 27), grid spacing = 1.558e-04
   quadratic fit, half-width 0.0008: beta_peak = 0.203070 +- 0.000029 (11 points, residual rms in c = 0.131)
   quadratic fit, half-width 0.001: beta_peak = 0.203083 +- 0.000022 (13 points, residual rms in c = 0.125)
   quadratic fit, half-width 0.0012: beta_peak = 0.203080 +- 0.000017 (15 points, residual rms in c = 0.119)
   quadratic fit, half-width 0.0015: beta_peak = 0.203086 +- 0.000021 (19 points, residual rms in c = 0.176)
   fitted beta_peak over half-widths: min 0.203070, max 0.203086

saved ../figures/GaussianJ/q3/gaussian_q3_mu5_s1_seed_scan_L96.png
```

### `GaussianJ/q3_mu5_s1_n45/autocorrelation_L96/` (autocorrelation times at L = 96; generated 2026-11-24)

Autocorrelation check before the peak runs (user's plan), from
`Numba_Optimized/gaussian_autocorrelation.py`, the Gaussian counterpart of
`random_autocorrelation.py` (it imports that script's `record_time_series`, `autocorrelation`,
`tau_exp`, `tau_int` unchanged). Realizations 0–8 at L = 96, generated exactly as in
`gaussian_simulate.py` (base set seed 96000, realization r a permutation with seed 96000 + r).
There is no peak run yet, so every realization runs at the seed β = 0.203 (the confirmed seed, just
below the L = 96 scan peak of realization 0; `seed_peak_finding/seed_peak.txt`), not at its own peak.
n_therm = 1e3 adaptive sweeps, then n_meas = 1e4 sweeps of fixed n_clusters; E and m² recorded
every sweep; 9 threads. τ definitions as in `BimodalJ/autocorrelation_L128/`.

Files (written to the scratchpad, copied with `cp -n`, checked with `cmp`):
- **`q3_mu5_s1_beta0.203_m1e4.npz`:** time series `E`, `M2` (9, 1e4), `beta`, `seeds`,
  `n_clusters`, τ values per realization, `header` (with the command line).
- **`q3_mu5_s1_beta0.203_m1e4.txt`:** printed output, unedited. Command (from `Numba_Optimized/`):
  `python gaussian_autocorrelation.py 3 5 1 1 9 0.203 <scratch>/autocorr_L96_m1e4.npz > <scratch>/autocorr_L96_m1e4.txt`

`q3_mu5_s1_beta0.203_m1e4.txt`:

```
q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); L = 96; n_realizations = 9 (9 threads)
realizations as in gaussian_simulate.py: base set seed 96000, realization r = permutation with seed 0 + 1000*L + r (seeds [96000, 96001, 96002, 96003, 96004, 96005, 96006, 96007, 96008]); mean J = np.float64(4.995853450254141)
all realizations at beta = 0.203
n_therm = 1000 (adaptive), then n_meas = 10000 lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep
tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int
Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
command: python gaussian_autocorrelation.py 3 5 1 1 9 0.203 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/autocorr_L96_m1e4.npz
generated 2026-11-24
 r  seed       beta   n_clusters   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)
 0   96000  0.203000           4       14.77       17.24         8.32        12.40
 1   96001  0.203000           4       13.87       12.61         8.73         9.05
 2   96002  0.203000           3       16.86       22.23         9.76        12.42
 3   96003  0.203000           3       16.54       17.58        10.63        12.69
 4   96004  0.203000           4       15.91       16.31        10.10        11.43
 5   96005  0.203000           4       12.19       12.85         8.12         8.76
 6   96006  0.203000           4       15.25       14.37         9.10        10.32
 7   96007  0.203000           3       19.59       16.62        12.28        12.64
 8   96008  0.203000           3       18.11       17.48        11.52        12.01
tau_exp(E): mean 15.90, min 12.19, max 19.59 sweeps
tau_int(E): mean 16.37, min 12.61, max 22.23 sweeps
tau_exp(M2): mean 9.84, min 8.12, max 12.28 sweeps
tau_int(M2): mean 11.30, min 8.76, max 12.69 sweeps
independent measurements in N = 10000 sweeps, N/(2 tau_int) with the largest tau_int: 225
independent measurements in N = 100000 sweeps, N/(2 tau_int) with the largest tau_int: 2249
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/autocorr_L96_m1e4.npz
```

### `GaussianJ/q3_mu5_s1_n45/autocorrelation_L128/` (autocorrelation times at L = 128; generated 2026-11-24)

Same check as `autocorrelation_L96/` (same script, β = 0.203, n_therm = 1e3, n_meas = 1e4,
9 threads) at L = 128, realizations 0–8 (base set seed 128000, permutation seeds 128000 + r).
β = 0.203 is the L = 96 seed; the L = 128 peaks were not known when this ran.

Files (scratchpad, copied with `cp -n`, checked with `cmp`):
- **`q3_mu5_s1_beta0.203_m1e4.npz`**, **`.txt`**: as for L = 96. Command (from `Numba_Optimized/`):
  `python gaussian_autocorrelation.py 3 5 1 1 9 0.203 <scratch>/autocorr_L128_m1e4.npz L=128 > <scratch>/autocorr_L128_m1e4.txt`

`q3_mu5_s1_beta0.203_m1e4.txt`:

```
q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); L = 128; n_realizations = 9 (9 threads)
realizations as in gaussian_simulate.py: base set seed 128000, realization r = permutation with seed 0 + 1000*L + r (seeds [128000, 128001, 128002, 128003, 128004, 128005, 128006, 128007, 128008]); mean J = np.float64(5.005147723570856)
all realizations at beta = 0.203
n_therm = 1000 (adaptive), then n_meas = 10000 lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep
tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int
Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
command: python gaussian_autocorrelation.py 3 5 1 1 9 0.203 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/autocorr_L128_m1e4.npz L=128
generated 2026-11-24
 r  seed       beta   n_clusters   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)
 0  128000  0.203000           3       20.01       24.07        13.40        16.76
 1  128001  0.203000           3       22.88       22.48        14.13        18.42
 2  128002  0.203000           3       22.02       24.27        15.21        18.65
 3  128003  0.203000           3       18.90       21.97        12.02        14.24
 4  128004  0.203000           3       16.83       14.33        12.03        12.64
 5  128005  0.203000           3       15.86       19.03        11.90        15.30
 6  128006  0.203000           3       18.25       18.49        13.13        14.61
 7  128007  0.203000           3       15.81       14.51        10.81        11.49
 8  128008  0.203000           3       22.32       23.54        12.88        17.54
tau_exp(E): mean 19.21, min 15.81, max 22.88 sweeps
tau_int(E): mean 20.30, min 14.33, max 24.27 sweeps
tau_exp(M2): mean 12.84, min 10.81, max 15.21 sweeps
tau_int(M2): mean 15.52, min 11.49, max 18.65 sweeps
independent measurements in N = 10000 sweeps, N/(2 tau_int) with the largest tau_int: 206
independent measurements in N = 100000 sweeps, N/(2 tau_int) with the largest tau_int: 2060
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/autocorr_L128_m1e4.npz
```

### `GaussianJ/q3_mu5_s1_n45/`: C, χ, D peak runs (q = 3, μ = 5, σ = 1, J ∈ [1, 9], 45 realizations, 1e4 sweeps; generated 2026-11-24)

Peak runs at the standard q = 3 bimodal parameters (user): 45 realizations × 1 worker,
n_therm = 1e3, n_meas = 1e4, meas_steps = 1, max_iters = 5, L = 24, 32, 64, 96, 128, 9 threads,
seeded at β = 0.203 (`seed_peak_finding/`), δE = 1 (bins from −ΣJ to 0). Couplings as described at
the top of the Gaussian section. Wall time about 2.5–3.5 min per peak.

Files:
- **`{C,chi,D}peak.csv`, `{C,chi,D}peak_histograms.npz`:** from (run from `Numba_Optimized/`)
  `python gaussian_simulate.py 3 5 1 1 9 0.203 <scratch>/peak_runs/{C,chi,D}peak.csv method={C,chi,D} n_realizations=45 n_threads=9`
  (scratchpad, copied with `cp -n`, checked with `cmp`). The npz layout is that of
  `random_simulate.py` (workers = 1) plus `L{L}_J_base`, the base coupling set of each L.
- **`{C,chi,D}peak_summary.csv`, `fits.txt`:** from
  `python gaussian_fss_analysis.py 3 ../data/GaussianJ/q3_mu5_s1_n45 C=../data/GaussianJ/q3_mu5_s1_n45/Cpeak_histograms.npz chi=…/chipeak_histograms.npz D=…/Dpeak_histograms.npz > ../data/GaussianJ/q3_mu5_s1_n45/fits.txt`
  run on the copies in `data/`; `fits.txt` is its printed output, unedited (it reprints each
  input npz header). Same per-realization peak analysis as `random_fss_analysis.py`; no exact T_c;
  reference columns 2D Ising and pure q = 3. No edge-flagged peaks were dropped (no such NOTE).
- **`couplings.txt`:** printed output of
  `python gaussian_plot_couplings.py 5 1 1 9 ../figures/GaussianJ/q3/gaussian_q3_mu5_s1_couplings.png npz=../data/GaussianJ/q3_mu5_s1_n45/Cpeak_histograms.npz`,
  unedited: sample statistics of each base set, and checks that the regenerated base set equals the
  stored `L{L}_J_base` and that realizations 0–44 share its multiset. The `L{L}_J_base` arrays of the
  χ and D npz files are identical to those of the C file (checked).
- **Figure:** `figures/GaussianJ/q3/gaussian_q3_mu5_s1_couplings.png`: histogram of the base set
  per L with the truncated-Gaussian density.

**Caveat (found after the runs): the β_peak(L) are not monotonic in L, and the T_c fits in
`fits.txt` are not usable (χ²_red ≫ 1).** The base set of each L keeps its sample mean J̄_L as
drawn (`couplings.txt`), and all realizations of one L share it, so the mean does not average out
over realizations. Scaling every coupling by s maps β to β/s exactly, so the peak of size L sits at
β ≈ (μ/J̄_L)·β_peak(μ); the relative spread of J̄_L between sizes is comparable to the finite-size
shift between L = 96 and 128. A scratch check (not saved) of K = β_peak·J̄_L/μ gives monotonic
peak positions at all three peaks. Not corrected in place: the sample std also differs between
sizes and cannot be rescaled away, so the user chose a rerun with independent realizations,
`q3_mu5_s1_n63_indep/` (below). This dataset is kept for reference.

`fits.txt`:

```
input C: ../data/GaussianJ/q3_mu5_s1_n45/Cpeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); realizations are permutations of one base set per L
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J of the base set per L = {24: 4.99208691455536, 32: 4.997779594315292, 64: 4.996627888983957, 96: 4.995853450254141, 128: 5.005147723570856}
  n_realizations = 45, workers per realization = 1 (9 threads), base set seed = 0 + 1000*L, permutation seed = 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.203 (from gaussian_seed_scan.py)
  histogram bins: min_E = -sum(J), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE C run, L = 24: 1 realizations stopped at max_iters
NOTE C run, L = 64: 4 realizations stopped at max_iters
NOTE C run, L = 64: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 96: 2 realizations stopped at max_iters
NOTE C run, L = 128: 2 realizations stopped at max_iters
saved ../data/GaussianJ/q3_mu5_s1_n45/Cpeak_summary.csv
input chi: ../data/GaussianJ/q3_mu5_s1_n45/chipeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); realizations are permutations of one base set per L
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J of the base set per L = {24: 4.99208691455536, 32: 4.997779594315292, 64: 4.996627888983957, 96: 4.995853450254141, 128: 5.005147723570856}
  n_realizations = 45, workers per realization = 1 (9 threads), base set seed = 0 + 1000*L, permutation seed = 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = chi
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.203 (from gaussian_seed_scan.py)
  histogram bins: min_E = -sum(J), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE chi run, L = 24: 4 realizations stopped at max_iters
NOTE chi run, L = 32: 7 realizations stopped at max_iters
NOTE chi run, L = 64: 4 realizations stopped at max_iters
NOTE chi run, L = 96: 1 realizations stopped at max_iters
NOTE chi run, L = 128: 2 realizations stopped at max_iters
saved ../data/GaussianJ/q3_mu5_s1_n45/chipeak_summary.csv
input D: ../data/GaussianJ/q3_mu5_s1_n45/Dpeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); realizations are permutations of one base set per L
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J of the base set per L = {24: 4.99208691455536, 32: 4.997779594315292, 64: 4.996627888983957, 96: 4.995853450254141, 128: 5.005147723570856}
  n_realizations = 45, workers per realization = 1 (9 threads), base set seed = 0 + 1000*L, permutation seed = 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = D
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.203 (from gaussian_seed_scan.py)
  histogram bins: min_E = -sum(J), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE D run, L = 24: 5 realizations stopped at max_iters
NOTE D run, L = 32: 3 realizations stopped at max_iters
NOTE D run, L = 64: 5 realizations stopped at max_iters
NOTE D run, L = 128: 1 realizations stopped at max_iters
saved ../data/GaussianJ/q3_mu5_s1_n45/Dpeak_summary.csv

q = 3, Gaussian random bonds; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising  pure q=3                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         -         2.7376 +- 0.0559 [5.78]         2.7144 +- 0.0574 [6.47]        2.7220 +- 0.0486 [12.89]        2.7014 +- 0.0474 [12.36]         2.3925 +- 0.0395 [4.96]         2.3641 +- 0.0385 [5.01]
alpha/nu               -    0.4000         0.4103 +- 0.0082 [0.58]         0.4095 +- 0.0084 [0.68]         0.4251 +- 0.0072 [1.93]         0.4244 +- 0.0070 [1.60]         0.4436 +- 0.0069 [1.94]         0.4397 +- 0.0066 [1.76]
alpha/nu (+B)          -    0.4000         0.3977 +- 0.0724 [0.57]         0.4153 +- 0.0752 [0.69]         0.4245 +- 0.0635 [2.04]         0.4163 +- 0.0622 [1.70]         0.2952 +- 0.0576 [0.32]         0.2924 +- 0.0573 [0.29]
gamma/nu          1.7500    1.7333   1.7256 +- 0.0100 (2.4) [3.17]  1.7256 +- 0.0101 (2.4) [11.23]   1.7392 +- 0.0041 (2.7) [2.51]   1.7391 +- 0.0039 (2.8) [2.64]   1.7467 +- 0.0053 (0.6) [2.88]   1.7475 +- 0.0050 (0.5) [3.13]
beta/nu           0.1250    0.1333   0.1276 +- 0.0044 (0.6) [7.79]  0.1283 +- 0.0043 (0.8) [38.30]   0.1384 +- 0.0014 (9.7) [1.94]   0.1387 +- 0.0014 (9.5) [1.40]   0.1284 +- 0.0045 (0.8) [0.96]   0.1290 +- 0.0043 (0.9) [0.74]
1/nu              1.0000    1.2000  1.1556 +- 0.0135 (11.5) [3.54]  1.1547 +- 0.0138 (11.2) [7.98]  1.1685 +- 0.0061 (27.6) [3.27]  1.1681 +- 0.0059 (28.4) [2.91]  1.1566 +- 0.0053 (29.7) [0.77]  1.1543 +- 0.0052 (29.9) [0.63]
nu = 1/(1/nu)     1.0000    0.8333         0.8653 +- 0.0101 (13.3)         0.8660 +- 0.0104 (12.9)         0.8558 +- 0.0045 (32.2)         0.8561 +- 0.0043 (33.2)         0.8646 +- 0.0039 (34.4)         0.8663 +- 0.0039 (34.5)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme (no exact T_c: not self-dual)
  C / avg of peaks     T_c = 4.921479 +- 0.000448 (beta_c = 0.203191) [119.18]
  C / peak of avg      T_c = 4.921061 +- 0.000409 (beta_c = 0.203208) [129.79]
  chi / avg of peaks   T_c = 4.922642 +- 0.000234 (beta_c = 0.203143) [691.17]
  chi / peak of avg    T_c = 4.923322 +- 0.000227 (beta_c = 0.203115) [642.72]
  D / avg of peaks     T_c = 4.919238 +- 0.000463 (beta_c = 0.203284) [179.21]
  D / peak of avg      T_c = 4.918972 +- 0.000435 (beta_c = 0.203295) [201.24]
```

`couplings.txt`:

```
Gaussian N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); base set seed 0 + 1000*L
checked against ../data/GaussianJ/q3_mu5_s1_n45/Cpeak_histograms.npz
L =  24: 1152 bonds, mean 4.99209, std 0.99085, min 1.72425, max 8.37064
          stored L24_J_base identical: True; realizations 0..44 share the base multiset: True
L =  32: 2048 bonds, mean 4.99778, std 1.01801, min 1.69159, max 8.88678
          stored L32_J_base identical: True; realizations 0..44 share the base multiset: True
L =  64: 8192 bonds, mean 4.99663, std 1.01219, min 1.21864, max 8.63542
          stored L64_J_base identical: True; realizations 0..44 share the base multiset: True
L =  96: 18432 bonds, mean 4.99585, std 1.00751, min 1.24088, max 8.71819
          stored L96_J_base identical: True; realizations 0..44 share the base multiset: True
L = 128: 32768 bonds, mean 5.00515, std 1.00076, min 1.09307, max 8.77331
          stored L128_J_base identical: True; realizations 0..44 share the base multiset: True
saved ../figures/GaussianJ/q3/gaussian_q3_mu5_s1_couplings.png
```

### `GaussianJ/q3_mu5_s1_n63_indep/`: C, χ, D peak runs with independent realizations (q = 3, μ = 5, σ = 1, J ∈ [1, 9], 63 realizations, 1e4 sweeps; generated 2026-11-24)

Rerun of `q3_mu5_s1_n45/` with **independent coupling draws per realization** (user), so that the
sample mean and std of the couplings average over realizations instead of being fixed per L (the
cause of the non-monotonic β_peak(L) in `q3_mu5_s1_n45/`). 63 realizations (user; 7 full rounds of
9 threads). Otherwise as `q3_mu5_s1_n45/`: 1 worker per realization, n_therm = 1e3, n_meas = 1e4,
meas_steps = 1, max_iters = 5, L = 24, 32, 64, 96, 128, seed β = 0.203, δE = 1. Wall time about
2.5–4 min per peak (9 min in all).
- **Couplings:** realization r at size L is `tools.generate_gaussian_J(L, 5, 1, 1, 9, 0, 1000·L + r)`
  (a fresh draw, redrawn outside [1, 9]; realization 0 equals the base set of `q3_mu5_s1_n45/`).
  Every realization's couplings are stored in the npz as `L{L}_J_realizations` (n, 2, L, L).
- **Bins:** one grid for all realizations of an L, from the lowest ground state
  E_min = −max_r ΣJ_r to 0, δE = 1 (`compute_gaussian_bins(..., shared_multiset=False)`).
- **Stopping:** the per-realization test (|Δβ_peak| ≤ std of β_peak over realizations) is looser
  than in `q3_mu5_s1_n45/`, since that std now includes the coupling-composition spread; no
  realization stopped at max_iters and no edge-flagged peak was dropped (no such NOTE in `fits.txt`).

Files:
- **`{C,chi,D}peak.csv`, `{C,chi,D}peak_histograms.npz`:** from (run from `Numba_Optimized/`)
  `python gaussian_simulate.py 3 5 1 1 9 0.203 <scratch>/peak_runs_indep/{C,chi,D}peak.csv method={C,chi,D} n_realizations=63 n_threads=9 realizations=independent`
  (scratchpad, copied with `cp -n`, checked with `cmp`; the CSV and npz headers hold the full
  command line).
- **`{C,chi,D}peak_summary.csv`, `fits.txt`:** from
  `python gaussian_fss_analysis.py 3 ../data/GaussianJ/q3_mu5_s1_n63_indep C=…/Cpeak_histograms.npz chi=…/chipeak_histograms.npz D=…/Dpeak_histograms.npz > ../data/GaussianJ/q3_mu5_s1_n63_indep/fits.txt`
  run on the copies in `data/`; `fits.txt` is its printed output, unedited.
- **Peak of average:** at L = 128 the reweighting windows of the 63 realizations do not overlap, so
  the peak-of-average fits use only L = 32, 64, 96 (cross-check only, as for bimodal).

Reading (numbers in `fits.txt` below): β_peak(L) is now monotonic in L at all three peaks and the
T_c peak-shift fits have χ²_red of order 1 (average of peaks), with T_c agreeing between the three
peaks. The exponents are close to the pure q = 3 values (weak disorder, σ/μ = 0.2), with ν slightly
above the pure 5/6.

`fits.txt`:

```
input C: ../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 4.9997374967882, 32: 4.997937202624248, 64: 5.001508397372641, 96: 4.999933595957812, 128: 4.999347533421833}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.203 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 5 1 1 9 0.203 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/peak_runs_indep/Cpeak.csv method=C n_realizations=63 n_threads=9 realizations=independent
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE C run, L = 32: peak of averaged C is on the edge of the window overlap
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak_summary.csv
input chi: ../data/GaussianJ/q3_mu5_s1_n63_indep/chipeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 4.9997374967882, 32: 4.997937202624248, 64: 5.001508397372641, 96: 4.999933595957812, 128: 4.999347533421833}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = chi
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.203 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 5 1 1 9 0.203 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/peak_runs_indep/chipeak.csv method=chi n_realizations=63 n_threads=9 realizations=independent
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE chi run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/GaussianJ/q3_mu5_s1_n63_indep/chipeak_summary.csv
input D: ../data/GaussianJ/q3_mu5_s1_n63_indep/Dpeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 1.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 4.9997374967882, 32: 4.997937202624248, 64: 5.001508397372641, 96: 4.999933595957812, 128: 4.999347533421833}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = D
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.203 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 5 1 1 9 0.203 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/peak_runs_indep/Dpeak.csv method=D n_realizations=63 n_threads=9 realizations=independent
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE D run, L = 24: peak of averaged D is on the edge of the window overlap
NOTE D run, L = 64: peak of averaged D is on the edge of the window overlap
NOTE D run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/GaussianJ/q3_mu5_s1_n63_indep/Dpeak_summary.csv

q = 3, Gaussian random bonds; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising  pure q=3                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         -        2.7590 +- 0.0479 [10.00]         2.6043 +- 0.0584 [8.83]         2.6668 +- 0.0466 [1.32]         2.4995 +- 0.0694 [0.13]         2.3644 +- 0.0319 [4.17]         2.3011 +- 0.0515 [1.49]
alpha/nu               -    0.4000         0.4140 +- 0.0069 [0.26]         0.4157 +- 0.0089 [0.69]         0.4099 +- 0.0070 [2.85]         0.4120 +- 0.0111 [1.97]         0.4367 +- 0.0058 [2.75]         0.4408 +- 0.0089 [6.75]
alpha/nu (+B)          -    0.4000         0.3742 +- 0.0624 [0.74]         0.3820 +- 0.0998 [1.41]         0.1794 +- 0.0602 [0.01]         0.1704 +- 0.1144 [0.16]         0.2564 +- 0.0527 [0.40]         0.2854 +- 0.1472 [5.61]
gamma/nu          1.7500    1.7333   1.7385 +- 0.0081 (1.4) [1.01]   1.6982 +- 0.0159 (3.3) [6.75]   1.7366 +- 0.0040 (3.4) [1.13]   1.7320 +- 0.0087 (2.1) [0.04]   1.7445 +- 0.0050 (1.1) [0.79]   1.7482 +- 0.0097 (0.2) [5.24]
beta/nu           0.1250    0.1333   0.1345 +- 0.0042 (2.3) [3.61]  0.1081 +- 0.0122 (1.4) [15.38]  0.1374 +- 0.0012 (10.0) [0.72]   0.1431 +- 0.0062 (2.9) [0.28]   0.1342 +- 0.0042 (2.2) [0.13]   0.1325 +- 0.0074 (1.0) [4.80]
1/nu              1.0000    1.2000  1.1716 +- 0.0112 (15.3) [2.09]  1.1090 +- 0.0233 (4.7) [10.69]  1.1597 +- 0.0060 (26.4) [1.31]  1.1606 +- 0.0110 (14.7) [0.36]  1.1589 +- 0.0050 (31.5) [0.53]  1.1573 +- 0.0072 (21.9) [0.00]
nu = 1/(1/nu)     1.0000    0.8333         0.8535 +- 0.0082 (17.9)          0.9017 +- 0.0189 (5.2)         0.8623 +- 0.0045 (30.6)         0.8616 +- 0.0081 (17.0)         0.8629 +- 0.0038 (36.5)         0.8641 +- 0.0054 (25.4)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme (no exact T_c: not self-dual)
  C / avg of peaks     T_c = 4.917123 +- 0.001179 (beta_c = 0.203371) [0.34]
  C / peak of avg      T_c = 4.914249 +- 0.000834 (beta_c = 0.203490) [2.44]
  chi / avg of peaks   T_c = 4.916674 +- 0.001162 (beta_c = 0.203390) [1.17]
  chi / peak of avg    T_c = 4.919105 +- 0.001535 (beta_c = 0.203289) [1.16]
  D / avg of peaks     T_c = 4.916413 +- 0.001259 (beta_c = 0.203400) [0.56]
  D / peak of avg      T_c = 4.917842 +- 0.001712 (beta_c = 0.203341) [3.36]
```

**Figure (`q3_mu5_s1_n63_indep/`):** `figures/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_v2.png`, from
(run from `Numba_Optimized/`)
`python gaussian_plot_peaks.py 3 5 1 1 9 ../figures/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_v2.png C=../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak_summary.csv chi=…/chipeak_summary.csv D=…/Dpeak_summary.csv`
(average of peaks; fits over L ≥ 32, L = 24 drawn open). `gaussian_plot_peaks.py` is a copy of
`random_plot_peaks.py` without the exact T_c and with pure q = 3 reference slopes and table column
next to the Ising ones. Its table values agree with `fits.txt` (average-of-peaks columns). An
earlier rendering without `_v2` (same data; overlong T axis label, overflowing T_c cells) was not
committed.

### `GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/`: seed-β scans (q = 3, μ = 5, nominal σ = 3, J ∈ [1, 9]; generated 2026-11-24)

Stronger disorder: J drawn from N(5, 3²), redrawn outside [1, 9] (same cut as σ = 1, user). The cut
lies at ±1.33σ, so 18% of draws are redrawn and the couplings are much narrower than N(5, 9): the
L = 96 base set (realization 0, seed 96000) has sample mean 5.0048 and **std 2.056**, min 1.001,
max 9.000. The folder names the nominal σ. The user accepts this trade-off (larger disorder with
bounded bond strengths). Folder name assumes the peak runs will follow `q3_mu5_s1_n63_indep/`
(63 independent realizations); to be confirmed.

Same procedure as `q3_mu5_s1_n45/seed_peak_finding/`: direct Wolff scans of c(β) on realization 0
at L = 96, 27 evenly spaced β, n_therm = 1000, meas_steps = 1, 9 threads. Run from
`Numba_Optimized/` into the session scratchpad, copied with `cp -n`, checked with `cmp`; every header
holds the full command line.
- **`seed_scan_L96_coarse_m1e4.csv`:** β over ln(1+√3)/5 · (1 ∓ 0.1), n_meas = 1e4.
  `python gaussian_seed_scan.py 3 5 3 1 9 96 <scratch>/s3/seed_scan_L96_coarse_m1e4.csv`
- **`seed_scan_L96_fine_m1e4.csv`:** β over 0.2102879157984059 · (1 ∓ 0.01) (the coarse grid
  maximum), n_meas = 1e4.
  `python gaussian_seed_scan.py 3 5 3 1 9 96 <scratch>/s3/seed_scan_L96_fine_m1e4.csv center=0.2102879157984059 spread=0.01`
- **`seed_scan_L96_fine_m1e5.csv`:** same grid, n_meas = 1e5.
  `python gaussian_seed_scan.py 3 5 3 1 9 96 <scratch>/s3/seed_scan_L96_fine_m1e5.csv center=0.2102879157984059 spread=0.01 n_meas=1e5`
- **`seed_peak.txt`:** printed output, unedited, of
  `python gaussian_seed_peak.py ../figures/GaussianJ/q3/gaussian_q3_mu5_s3_seed_scan_L96.png ../data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_{coarse_m1e4,fine_m1e4,fine_m1e5}.csv half_widths=0.001,0.0008,0.0012,0.0015,0.002`.
  The half-width 0.001 is listed first, so it is the fit drawn in the figure: the c peak is
  flatter than at σ = 1 and the grid maximum lies right of the fitted peak, so the ±0.0008 range is
  lopsided. The fits are centred on the grid maximum (script behaviour).
- **Figure:** `figures/GaussianJ/q3/gaussian_q3_mu5_s3_seed_scan_L96.png` (c vs β per scan).

The "seed beta (2 d.p.)" header line is the script default, not the seed used. Proposed (pending
user): seed β = fitted peak of the 1e5 scan truncated to 3 d.p.

`seed_peak.txt`:

```
== ../data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv
   q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn), realization 0
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(5.004846191100403)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 10000, meas_steps = 1, 9 threads
   27 betas in 0.2010105077484762 * (1 -+ 0.1), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 5 3 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/seed_scan_L96_coarse_m1e4.csv
   c peak at beta = np.float64(0.2102879157984059) (index 19); seed beta (2 d.p.) = 0.21
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-24
   beta, e, m, c
   grid maximum: beta = 0.210288, c = 4.2035 (index 19 of 27), grid spacing = 1.546e-03
   quadratic fit, half-width 0.001: fewer than 5 points
   quadratic fit, half-width 0.0008: fewer than 5 points
   quadratic fit, half-width 0.0012: fewer than 5 points
   quadratic fit, half-width 0.0015: fewer than 5 points
   quadratic fit, half-width 0.002: fewer than 5 points

== ../data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e4.csv
   q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn), realization 0
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(5.004846191100403)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 10000, meas_steps = 1, 9 threads
   27 betas in 0.2102879157984059 * (1 -+ 0.01), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 5 3 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/seed_scan_L96_fine_m1e4.csv center=0.2102879157984059 spread=0.01
   c peak at beta = np.float64(0.21125847540978315) (index 19); seed beta (2 d.p.) = 0.21
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-24
   beta, e, m, c
   grid maximum: beta = 0.211258, c = 5.1132 (index 19 of 27), grid spacing = 1.618e-04
   quadratic fit, half-width 0.001: beta_peak = 0.210815 +- 0.000251 (13 points, residual rms in c = 0.258)
   quadratic fit, half-width 0.0008: beta_peak = 0.211164 +- 0.000054 (9 points, residual rms in c = 0.176)
   quadratic fit, half-width 0.0012: beta_peak = 0.210719 +- 0.000287 (15 points, residual rms in c = 0.256)
   quadratic fit, half-width 0.0015: beta_peak = 0.210761 +- 0.000143 (17 points, residual rms in c = 0.240)
   quadratic fit, half-width 0.002: beta_peak = 0.210704 +- 0.000094 (20 points, residual rms in c = 0.234)
   fitted beta_peak over half-widths: min 0.210704, max 0.211164

== ../data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e5.csv
   q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn), realization 0
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(5.004846191100403)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 100000, meas_steps = 1, 9 threads
   27 betas in 0.2102879157984059 * (1 -+ 0.01), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 5 3 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/seed_scan_L96_fine_m1e5.csv center=0.2102879157984059 spread=0.01 n_meas=1e5
   c peak at beta = np.float64(0.2110967154745536) (index 18); seed beta (2 d.p.) = 0.21
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-24
   beta, e, m, c
   grid maximum: beta = 0.211097, c = 4.7663 (index 18 of 27), grid spacing = 1.618e-04
   quadratic fit, half-width 0.001: beta_peak = 0.210630 +- 0.000109 (13 points, residual rms in c = 0.058)
   quadratic fit, half-width 0.0008: beta_peak = 0.210500 +- 0.000400 (9 points, residual rms in c = 0.063)
   quadratic fit, half-width 0.0012: beta_peak = 0.210614 +- 0.000076 (15 points, residual rms in c = 0.055)
   quadratic fit, half-width 0.0015: beta_peak = 0.210621 +- 0.000048 (18 points, residual rms in c = 0.058)
   quadratic fit, half-width 0.002: beta_peak = 0.210631 +- 0.000025 (21 points, residual rms in c = 0.054)
   fitted beta_peak over half-widths: min 0.210500, max 0.210631

saved ../figures/GaussianJ/q3/gaussian_q3_mu5_s3_seed_scan_L96.png
```

### `GaussianJ/q3_mu5_s3_n63_indep/autocorrelation_L{96,128}/` (autocorrelation and double-peak check, σ = 3; generated 2026-11-24)

Run before the σ = 3 peak runs (user), to look for slow realizations and double-peaked energy
histograms at strong disorder. `Numba_Optimized/gaussian_autocorrelation.py`, now with
`realizations=independent` (realization r drawn with seed 1000·L + r, as in the planned peak runs)
and a double-peak check: each realization's 1e4 recorded energies are histogrammed in bins of
width 1 and tested with `random_peak_diagnostics.double_peaked` (unchanged; dip < 80% / < 50%),
plus a count of mean crossings of E smoothed over 2τ_int. The test was checked on synthetic data
(two equal Gaussians: not flagged at 2σ separation, flagged at 4σ and 6σ; scratch check, not saved).
All 9 realizations at the seed β = 0.210, not at their own peaks; n_therm = 1e3, n_meas = 1e4,
9 threads. Files (scratchpad, copied with `cp -n`, checked with `cmp`):
- **`autocorrelation_L96/q3_mu5_s3_beta0.210_m1e4.{npz,txt}`:**
  `python gaussian_autocorrelation.py 3 5 3 1 9 0.210 <scratch>/s3/autocorr_L96_m1e4.npz L=96 realizations=independent > <scratch>/s3/autocorr_L96_m1e4.txt`
- **`autocorrelation_L128/q3_mu5_s3_beta0.210_m1e4.{npz,txt}`:** the same with `L=128`.
The npz also stores `double_80`, `double_50`, `crossings` per realization. The `.txt` is the
printed output, unedited (columns include each realization's mean and std of J and n_clusters).

Caveat: at a common β the realizations sit at different distances from their own transition (see
the spread of n_clusters per sweep), so neither τ nor the double-peak test is measured where the
peak runs will sample. The definitive check is at each realization's own peak, after the peak runs.

`autocorrelation_L96/q3_mu5_s3_beta0.210_m1e4.txt`:

```
q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); L = 96; n_realizations = 9 (9 threads)
realizations as in gaussian_simulate.py, independent draws: realization r drawn with seed 0 + 1000*L + r (seeds [96000, 96001, 96002, 96003, 96004, 96005, 96006, 96007, 96008])
double-peaked P(E): random_peak_diagnostics.double_peaked on the recorded energies (bins of width 1), dip < 80% / < 50%; crossings: sign changes of E - mean(E) smoothed over 2 tau_int(E)
all realizations at beta = 0.21
n_therm = 1000 (adaptive), then n_meas = 10000 lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep
tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int
Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
command: python gaussian_autocorrelation.py 3 5 3 1 9 0.210 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/autocorr_L96_m1e4.npz L=96 realizations=independent
generated 2026-11-24
 r  seed       beta   n_clusters  mean J  std J   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)  double(80/50)  crossings
 0   96000  0.210000           4  5.005  2.056        8.99        8.04         4.47         5.05    no /no           311
 1   96001  0.210000           6  4.998  2.055        9.76       11.72         2.94         4.78    no /no           264
 2   96002  0.210000           6  5.001  2.037        8.08        8.27         3.38         4.94    no /no           340
 3   96003  0.210000           7  4.985  2.054        8.70        9.08         2.56         3.63    no /no           299
 4   96004  0.210000           4  5.008  2.048       14.06       15.44         5.52         7.57    no /no           199
 5   96005  0.210000           4  5.004  2.034        9.83       12.81         4.81         7.80    no /no           233
 6   96006  0.210000           5  5.010  2.052       10.06       10.94         4.62         6.03    no /no           265
 7   96007  0.210000           6  4.981  2.056       10.00       12.75         2.01         3.49    no /no           250
 8   96008  0.210000           7  4.984  2.038       10.08       10.27         2.47         4.37    no /no           278
double-peaked P(E): 0/9 (dip < 80%), 0/9 (dip < 50%)
tau_exp(E): mean 9.95, min 8.08, max 14.06 sweeps
tau_int(E): mean 11.04, min 8.04, max 15.44 sweeps
tau_exp(M2): mean 3.64, min 2.01, max 5.52 sweeps
tau_int(M2): mean 5.30, min 3.49, max 7.80 sweeps
independent measurements in N = 10000 sweeps, N/(2 tau_int) with the largest tau_int: 324
independent measurements in N = 100000 sweeps, N/(2 tau_int) with the largest tau_int: 3238
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/autocorr_L96_m1e4.npz
```

`autocorrelation_L128/q3_mu5_s3_beta0.210_m1e4.txt`:

```
q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); L = 128; n_realizations = 9 (9 threads)
realizations as in gaussian_simulate.py, independent draws: realization r drawn with seed 0 + 1000*L + r (seeds [128000, 128001, 128002, 128003, 128004, 128005, 128006, 128007, 128008])
double-peaked P(E): random_peak_diagnostics.double_peaked on the recorded energies (bins of width 1), dip < 80% / < 50%; crossings: sign changes of E - mean(E) smoothed over 2 tau_int(E)
all realizations at beta = 0.21
n_therm = 1000 (adaptive), then n_meas = 10000 lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep
tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int
Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
command: python gaussian_autocorrelation.py 3 5 3 1 9 0.210 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/autocorr_L128_m1e4.npz L=128 realizations=independent
generated 2026-11-24
 r  seed       beta   n_clusters  mean J  std J   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)  double(80/50)  crossings
 0  128000  0.210000           5  5.022  2.047        9.99       12.60         5.28         7.27    no /no           226
 1  128001  0.210000           8  4.996  2.046       10.07        9.85         2.49         3.75    no /no           270
 2  128002  0.210000           6  5.001  2.038       11.27       13.07         3.80         4.76    no /no           216
 3  128003  0.210000           5  5.016  2.044        9.70        8.48         4.87         5.98    no /no           304
 4  128004  0.210000          12  4.986  2.055        8.09        8.60         1.06         2.19    no /no           342
 5  128005  0.210000           9  4.995  2.047        7.70        8.21         1.79         2.97    no /no           343
 6  128006  0.210000           7  5.002  2.057       12.32       16.09         2.38         3.91    no /no           175
 7  128007  0.210000           4  5.020  2.040       12.03       11.29         5.87         7.15    no /no           240
 8  128008  0.210000          11  4.984  2.042        8.60       10.23         1.05         2.07    no /no           287
double-peaked P(E): 0/9 (dip < 80%), 0/9 (dip < 50%)
tau_exp(E): mean 9.97, min 7.70, max 12.32 sweeps
tau_int(E): mean 10.93, min 8.21, max 16.09 sweeps
tau_exp(M2): mean 3.18, min 1.05, max 5.87 sweeps
tau_int(M2): mean 4.45, min 2.07, max 7.27 sweeps
independent measurements in N = 10000 sweeps, N/(2 tau_int) with the largest tau_int: 311
independent measurements in N = 100000 sweeps, N/(2 tau_int) with the largest tau_int: 3107
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/autocorr_L128_m1e4.npz
```

### `GaussianJ/q3_mu5_s3_n63_indep/`: C, χ, D peak runs, σ = 3 (q = 3, μ = 5, nominal σ = 3, J ∈ [1, 9], 63 independent realizations, 1e4 sweeps; generated 2026-11-24)

Stronger-disorder counterpart of `q3_mu5_s1_n63_indep/`, same settings (user): 63 independent
realizations per L (realization r drawn with seed 1000·L + r), 1 worker each, n_therm = 1e3,
n_meas = 1e4, meas_steps = 1, max_iters = 5, L = 24, 32, 64, 96, 128, 9 threads, δE = 1 (shared grid
from the lowest ground state), seeded at **β = 0.210** (fitted L = 96 peak 0.2106 truncated to
3 d.p., user-confirmed; `seed_peak_finding/`). Effective coupling std ≈ 2.06 because of the [1, 9]
cut (see `seed_peak_finding/`). Wall time about 9 min for the three peaks. A first launch with 64
realizations (a typo) was stopped before it wrote any data; only its partial log existed, in the
scratchpad.

Files:
- **`{C,chi,D}peak.csv`, `{C,chi,D}peak_histograms.npz`:** from (run from `Numba_Optimized/`)
  `python gaussian_simulate.py 3 5 3 1 9 0.210 <scratch>/s3/peak_runs_n63/{C,chi,D}peak.csv method={C,chi,D} n_realizations=63 n_threads=9 realizations=independent`
  (scratchpad, copied with `cp -n`, checked with `cmp`; headers hold the full command line).
- **`{C,chi,D}peak_summary.csv`, `fits.txt`:** from
  `python gaussian_fss_analysis.py 3 ../data/GaussianJ/q3_mu5_s3_n63_indep C=…/Cpeak_histograms.npz chi=…/chipeak_histograms.npz D=…/Dpeak_histograms.npz > ../data/GaussianJ/q3_mu5_s3_n63_indep/fits.txt`
  on the copies in `data/`; unedited printed output.
- **`diagnostics.txt`:** the printed output, unedited, of the new
  `Numba_Optimized/gaussian_peak_diagnostics.py peak=X histograms=…/Xpeak_histograms.npz summary=…/Xpeak_summary.csv`
  for X = C, chi, D in turn (the Gaussian counterpart of `random_peak_diagnostics.py`, reusing its
  `at_beta` and `double_peaked`; no exact T_c). Per L: each realization's P(E) reweighted to its own
  peak and tested for a double peak (dip < 80% / < 50%), double-peaked realizations listed by index,
  fluctuation fraction, max_iters and edge-flag counts. This is the user's check for slowly
  converging, double-peaked realizations at strong disorder. Wall time about 6 min.
- **Figure:** `figures/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss.png`, from
  `python gaussian_plot_peaks.py 3 5 3 1 9 ../figures/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss.png C=…/Cpeak_summary.csv chi=…/chipeak_summary.csv D=…/Dpeak_summary.csv`
  (average of peaks; the title gives the nominal σ).
- **Peak of average:** the reweighting windows of the 63 realizations do not overlap at almost any
  L, so there are no peak-of-average values (cross-check only).

Reading (numbers in the outputs below): β_peak(L) is monotonic at all three peaks and the T_c
fits have χ²_red below 1, with T_c agreeing between the three peaks. Compared with σ = 1, ν moves
further from pure q = 3 towards the Ising value 1 and α/ν drops, while γ/ν stays near both reference
values. Double peaks are rare and never pass the strict test; the one realization that stopped at
max_iters and was edge-flagged (C peak, L = 128) is among the loosely double-peaked ones and is
dropped from the average. The fluctuation fraction is flat in L at every peak.

`fits.txt`:

```
input C: ../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 5.003426204816007, 32: 4.991576110334161, 64: 5.000821580861963, 96: 4.999735812823073, 128: 5.001015757414991}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.21 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 5 3 1 9 0.210 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/peak_runs_n63/Cpeak.csv method=C n_realizations=63 n_threads=9 realizations=independent
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE C run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 2 realizations stopped at max_iters
NOTE C run, L = 128: 2 edge-flagged realization peaks dropped (avg of peaks)
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_summary.csv
input chi: ../data/GaussianJ/q3_mu5_s3_n63_indep/chipeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 5.003426204816007, 32: 4.991576110334161, 64: 5.000821580861963, 96: 4.999735812823073, 128: 5.001015757414991}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = chi
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.21 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 5 3 1 9 0.210 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/peak_runs_n63/chipeak.csv method=chi n_realizations=63 n_threads=9 realizations=independent
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE chi run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/GaussianJ/q3_mu5_s3_n63_indep/chipeak_summary.csv
input D: ../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_histograms.npz
  q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 5.003426204816007, 32: 4.991576110334161, 64: 5.000821580861963, 96: 4.999735812823073, 128: 5.001015757414991}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = D
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.21 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 5 3 1 9 0.210 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s3/peak_runs_n63/Dpeak.csv method=D n_realizations=63 n_threads=9 realizations=independent
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-24
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE D run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_summary.csv

q = 3, Gaussian random bonds; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising  pure q=3                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         -         1.4085 +- 0.0360 [2.27]                nan +- nan [nan]         1.3163 +- 0.0334 [0.45]                nan +- nan [nan]         1.2826 +- 0.0291 [0.56]                nan +- nan [nan]
alpha/nu               -    0.4000         0.3024 +- 0.0079 [4.83]                nan +- nan [nan]         0.2929 +- 0.0074 [4.22]                nan +- nan [nan]         0.3306 +- 0.0077 [4.37]                nan +- nan [nan]
alpha/nu (+B)          -    0.4000         0.1553 +- 0.0948 [3.57]                nan +- nan [nan]         0.0003 +- 0.1620 [0.47]                nan +- nan [nan]         0.1170 +- 0.0830 [1.48]                nan +- nan [nan]
gamma/nu          1.7500    1.7333   1.7313 +- 0.0117 (1.6) [1.49]                nan +- nan [nan]   1.7159 +- 0.0069 (4.9) [2.64]                nan +- nan [nan]   1.7304 +- 0.0087 (2.3) [6.24]                nan +- nan [nan]
beta/nu           0.1250    0.1333   0.1452 +- 0.0049 (4.1) [1.20]                nan +- nan [nan]   0.1429 +- 0.0019 (9.2) [1.59]                nan +- nan [nan]   0.1282 +- 0.0061 (0.5) [4.24]                nan +- nan [nan]
1/nu              1.0000    1.2000   1.1032 +- 0.0135 (7.6) [2.61]                nan +- nan [nan]   1.0697 +- 0.0071 (9.8) [2.11]                nan +- nan [nan]   1.0664 +- 0.0081 (8.2) [0.79]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000    0.8333          0.9065 +- 0.0111 (8.4)                nan +- nan (nan)         0.9348 +- 0.0062 (10.5)                nan +- nan (nan)          0.9378 +- 0.0071 (8.8)                nan +- nan (nan)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme (no exact T_c: not self-dual)
  C / avg of peaks     T_c = 4.729535 +- 0.002707 (beta_c = 0.211437) [0.41]
  C / peak of avg      not enough sizes with a value (0)
  chi / avg of peaks   T_c = 4.728324 +- 0.002735 (beta_c = 0.211491) [0.09]
  chi / peak of avg    not enough sizes with a value (0)
  D / avg of peaks     T_c = 4.726835 +- 0.002712 (beta_c = 0.211558) [0.21]
  D / peak of avg      not enough sizes with a value (0)
```

`diagnostics.txt`:

```
C peak diagnostics
histograms = ../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz
summary = ../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_summary.csv
  q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak (avg of peaks); double-peaked P(E) at each realization's own peak; realizations at max_iters; edge-flagged peaks
  L =  24: fluctuation fraction 0.1035; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  32: fluctuation fraction 0.1007; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  64: fluctuation fraction 0.1042; double-peaked 2/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
      double-peaked realization 5 (seed 64005): beta_peak = 0.207402
      double-peaked realization 21 (seed 64021): beta_peak = 0.209030
  L =  96: fluctuation fraction 0.1005; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L = 128: fluctuation fraction 0.1051; double-peaked 1/63 (dip < 80%), 0/63 (dip < 50%); max_iters 2; edge-flagged 2
      double-peaked realization 35 (seed 128035): beta_peak = 0.212320, max_iters, edge-flagged

chi peak diagnostics
histograms = ../data/GaussianJ/q3_mu5_s3_n63_indep/chipeak_histograms.npz
summary = ../data/GaussianJ/q3_mu5_s3_n63_indep/chipeak_summary.csv
  q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak (avg of peaks); double-peaked P(E) at each realization's own peak; realizations at max_iters; edge-flagged peaks
  L =  24: fluctuation fraction 0.1500; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  32: fluctuation fraction 0.1518; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  64: fluctuation fraction 0.1519; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  96: fluctuation fraction 0.1510; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L = 128: fluctuation fraction 0.1497; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0

D peak diagnostics
histograms = ../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_histograms.npz
summary = ../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_summary.csv
  q = 3, Gaussian random bonds N(5.0, 3.0^2) truncated to [1.0, 9.0] (redrawn); realizations are independent draws
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak (avg of peaks); double-peaked P(E) at each realization's own peak; realizations at max_iters; edge-flagged peaks
  L =  24: fluctuation fraction 0.2042; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  32: fluctuation fraction 0.2051; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  64: fluctuation fraction 0.1993; double-peaked 1/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
      double-peaked realization 46 (seed 64046): beta_peak = 0.207759
  L =  96: fluctuation fraction 0.1978; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L = 128: fluctuation fraction 0.1986; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0

```

**Flagged realizations (`q3_mu5_s3_n63_indep/`):** c(β) of the four loosely double-peaked
realizations of `diagnostics.txt` (C run L = 64 r = 5, 21; C run L = 128 r = 35; D run L = 64
r = 46), each reweighted from its own final histogram over β₀ ± 1/σ_E (user request).
- **Figure:** `figures/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_double_peaked_c.png`, one panel per
  realization, marking β₀, the window edges and the peak the run tracked (from `analyse_worker`).
- **`double_peaked_realizations_c.txt`:** the printed output, unedited, of (from `Numba_Optimized/`)
  `python gaussian_plot_realization_c.py ../figures/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_double_peaked_c.png panel=../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz:C:64:5 panel=…/Cpeak_histograms.npz:C:64:21 panel=…/Cpeak_histograms.npz:C:128:35 panel=…/Dpeak_histograms.npz:D:64:46`
  (new script; β₀, window, tracked peak, edge flag, n_iters, converged per panel).

`double_peaked_realizations_c.txt`:

```
../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz (C run), L = 64, realization 5 (seed 64005): beta0 = 0.208416, window +- 0.001523, tracked C peak at beta = 0.207402; n_iters = 2, converged = True
../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz (C run), L = 64, realization 21 (seed 64021): beta0 = 0.210000, window +- 0.001527, tracked C peak at beta = 0.209030; n_iters = 1, converged = True
../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz (C run), L = 128, realization 35 (seed 128035): beta0 = 0.211612, window +- 0.000708, tracked C peak at beta = 0.212320 (edge-flagged); n_iters = 5, converged = False
../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_histograms.npz (D run), L = 64, realization 46 (seed 64046): beta0 = 0.208589, window +- 0.001551, tracked D peak at beta = 0.207759; n_iters = 2, converged = True
saved ../figures/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_double_peaked_c.png
```

**Peak offsets in the reweighting window (`q3_mu5_s3_n63_indep/peak_offsets.txt`; generated 2026-11-24):**
the flagged-realization figure showed peaks close to the window edge (user), so the distance of
every realization's stored peak from the β₀ of its final histogram was measured in units of the
window 1/σ_E, for the σ = 1 and σ = 3 independent runs. From (run from `Numba_Optimized/`)
`python random_peak_offsets.py s1_C=../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak_histograms.npz s1_chi=… s1_D=… s3_C=../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz s3_chi=… s3_D=… > ../data/GaussianJ/q3_mu5_s3_n63_indep/peak_offsets.txt`
(new script; printed output unedited). The stopping test of
`converge_random_transition_temperature` (|Δβ_peak| ≤ std of β_peak over realizations) has a
tolerance set by the realization-to-realization spread, which with independent couplings is mostly
disorder. At σ = 3 that tolerance is a large fraction of the window, so many realizations stop
with their peak far out in the window (still inside it; edge-flagged peaks are dropped as usual).
At σ = 1 the offsets stay at or below about half the window. **Decision (user, 2026-11-24): the
σ = 3 run is kept as is**, for consistency with how every other J distribution was converged; the
±1/σ_E window is considered reliable. A per-window stopping tolerance, an extra iteration at the
found peak, or rerunning the far-out realizations were considered and not adopted.

`peak_offsets.txt`:

```
offset = |beta_peak - beta0|/(1/sigma_E at beta0), per realization; tolerance = std(beta_peak)/mean(window)
s1_C: ../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak_histograms.npz
  L =  24: offset median 0.13, max 0.35, > 0.5:  0/63; tolerance 0.37
  L =  32: offset median 0.11, max 0.35, > 0.5:  0/63; tolerance 0.37
  L =  64: offset median 0.15, max 0.39, > 0.5:  0/63; tolerance 0.42
  L =  96: offset median 0.15, max 0.43, > 0.5:  0/63; tolerance 0.39
  L = 128: offset median 0.17, max 0.52, > 0.5:  2/63; tolerance 0.49
s1_chi: ../data/GaussianJ/q3_mu5_s1_n63_indep/chipeak_histograms.npz
  L =  24: offset median 0.09, max 0.35, > 0.5:  0/63; tolerance 0.35
  L =  32: offset median 0.07, max 0.35, > 0.5:  0/63; tolerance 0.35
  L =  64: offset median 0.07, max 0.39, > 0.5:  0/63; tolerance 0.40
  L =  96: offset median 0.09, max 0.39, > 0.5:  0/63; tolerance 0.41
  L = 128: offset median 0.11, max 0.41, > 0.5:  0/63; tolerance 0.47
s1_D: ../data/GaussianJ/q3_mu5_s1_n63_indep/Dpeak_histograms.npz
  L =  24: offset median 0.11, max 0.31, > 0.5:  0/63; tolerance 0.34
  L =  32: offset median 0.11, max 0.31, > 0.5:  0/63; tolerance 0.33
  L =  64: offset median 0.13, max 0.35, > 0.5:  0/63; tolerance 0.39
  L =  96: offset median 0.13, max 0.41, > 0.5:  0/63; tolerance 0.40
  L = 128: offset median 0.15, max 0.49, > 0.5:  0/63; tolerance 0.50
s3_C: ../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_histograms.npz
  L =  24: offset median 0.21, max 0.56, > 0.5:  1/63; tolerance 0.61
  L =  32: offset median 0.19, max 0.62, > 0.5:  7/63; tolerance 0.67
  L =  64: offset median 0.31, max 0.78, > 0.5: 16/63; tolerance 0.80
  L =  96: offset median 0.19, max 0.74, > 0.5: 12/63; tolerance 0.69
  L = 128: offset median 0.35, max 1.00, > 0.5: 17/63; tolerance 0.85
s3_chi: ../data/GaussianJ/q3_mu5_s3_n63_indep/chipeak_histograms.npz
  L =  24: offset median 0.17, max 0.49, > 0.5:  0/63; tolerance 0.58
  L =  32: offset median 0.19, max 0.60, > 0.5:  4/63; tolerance 0.70
  L =  64: offset median 0.21, max 0.74, > 0.5:  8/63; tolerance 0.81
  L =  96: offset median 0.13, max 0.62, > 0.5:  5/63; tolerance 0.68
  L = 128: offset median 0.15, max 0.72, > 0.5:  9/63; tolerance 0.78
s3_D: ../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_histograms.npz
  L =  24: offset median 0.15, max 0.47, > 0.5:  0/63; tolerance 0.55
  L =  32: offset median 0.17, max 0.62, > 0.5:  7/63; tolerance 0.63
  L =  64: offset median 0.21, max 0.76, > 0.5: 11/63; tolerance 0.78
  L =  96: offset median 0.21, max 0.64, > 0.5:  8/63; tolerance 0.59
  L = 128: offset median 0.31, max 0.72, > 0.5: 11/63; tolerance 0.73
```

## Gaussian σ = 5 and uniform random bonds (2026-11-25)

### `GaussianJ/q3_mu5_s5/seed_peak_finding/` (q = 3, μ = 5, nominal σ = 5, J ∈ [1, 9]; coarse scan only)

User's next disorder strength after σ = 3. With the [1, 9] cut (at ±0.8σ) 42% of draws are
redrawn and the truncated distribution is close to uniform: effective std 2.21 (σ = 3: 2.05;
uniform on [1, 9]: 2.31), so σ = 5 is only slightly stronger disorder than σ = 3. After this coarse
scan the user chose the uniform limit instead (below); the σ = 5 scan is kept for the record (user).
- **`seed_scan_L96_coarse_m1e4.csv`:** L = 96, realization 0 (seed 96000), 27 β over
  0.211437 · (1 ∓ 0.1) (the σ = 3 C-peak β_c of `q3_mu5_s3_n63_indep/fits.txt`), n_meas = 1e4,
  9 threads. `python gaussian_seed_scan.py 3 5 5 1 9 96 <scratch>/s5/seed_scan_L96_coarse_m1e4.csv center=0.211437`
  (scratchpad, `cp -n`, `cmp`; header holds the command line).
- **`seed_peak.txt`:** `python gaussian_seed_peak.py ../figures/GaussianJ/q3/gaussian_q3_mu5_s5_seed_scan_L96.png ../data/GaussianJ/q3_mu5_s5/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv`
  (printed output, unedited; grid maximum only, the grid is too coarse for the fit).
- **Figure:** `figures/GaussianJ/q3/gaussian_q3_mu5_s5_seed_scan_L96.png`.

`seed_peak.txt`:

```
== ../data/GaussianJ/q3_mu5_s5/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv
   q = 3, Gaussian random bonds N(5.0, 5.0^2) truncated to [1.0, 9.0] (redrawn), realization 0
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(5.001540744173225)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 10000, meas_steps = 1, 9 threads
   27 betas in 0.211437 * (1 -+ 0.1), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 5 5 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/s5/seed_scan_L96_coarse_m1e4.csv center=0.211437
   c peak at beta = np.float64(0.2130634384615385) (index 14); seed beta (2 d.p.) = 0.21
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-25
   beta, e, m, c
   grid maximum: beta = 0.213063, c = 4.9100 (index 14 of 27), grid spacing = 1.626e-03
   quadratic fit, half-width 0.0008: fewer than 5 points
   quadratic fit, half-width 0.001: fewer than 5 points
   quadratic fit, half-width 0.0012: fewer than 5 points
   quadratic fit, half-width 0.0015: fewer than 5 points

saved ../figures/GaussianJ/q3/gaussian_q3_mu5_s5_seed_scan_L96.png
```

### `UniformJ/` (uniform random bonds; **not** the uniform J = 1 of `ConstantJ/`)

**Naming:** elsewhere in this repo (CLAUDE.md, the "Uniform J" sections above, `figures/UniformJ/`)
"uniform J" means constant J = 1. `data/UniformJ/` (user's choice) holds **random** couplings drawn
uniformly on [J_min, J_max]; its figures go to `figures/UniformRandomJ/` to stay apart from the
constant-J figures in `figures/UniformJ/`.

**Model:** J_ij uniform on [1, 9] (`tools.generate_uniform_J`), the σ → ∞ limit of the truncated
Gaussian with the same cut-offs: mean 5, std 8/√12 = 2.309 (σ_eff/μ = 0.46, the strongest disorder
with these cut-offs). Same seeding and realization modes as the Gaussian runs; the Gaussian scripts
take `distribution=uniform` with mu and sigma given as `-` (`tools.generate_continuous_J`,
`describe_continuous_J`, `parse_distribution_args`). Headers record the coupling sample std.

### `UniformJ/q3_J1_9_n63_indep/seed_peak_finding/` (q = 3, J uniform on [1, 9]; generated 2026-11-25)

Same procedure as the Gaussian seed scans: L = 96, realization 0 (seed 96000; sample std 2.3098),
27 β, n_therm = 1000, meas_steps = 1, 9 threads; scratchpad, `cp -n`, `cmp`; headers hold the
command lines.
- **`seed_scan_L96_coarse_m1e4.csv`:** β over 0.211437 · (1 ∓ 0.1) (σ = 3 C-peak β_c), n_meas = 1e4.
  `python gaussian_seed_scan.py 3 - - 1 9 96 <scratch>/uniform/seed_scan_L96_coarse_m1e4.csv center=0.211437 distribution=uniform`
- **`seed_scan_L96_fine_m1e4.csv`:** β over 0.2130634384615385 · (1 ∓ 0.01) (coarse grid maximum).
  `python gaussian_seed_scan.py 3 - - 1 9 96 <scratch>/uniform/seed_scan_L96_fine_m1e4.csv center=0.2130634384615385 spread=0.01 distribution=uniform`
- **`seed_scan_L96_fine_m1e5.csv`:** same grid, `n_meas=1e5`.
- **`seed_peak.txt`:** `python gaussian_seed_peak.py ../figures/UniformRandomJ/q3/uniform_q3_J1_9_seed_scan_L96.png ../data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_{coarse_m1e4,fine_m1e4,fine_m1e5}.csv half_widths=0.001,0.0008,0.0012,0.0015,0.002`
  (printed output, unedited; the ±0.001 fit is drawn).
- **Figure:** `figures/UniformRandomJ/q3/uniform_q3_J1_9_seed_scan_L96.png`.

**Seed β = 0.213** (fitted 1e5 peak truncated to 3 d.p.; user-confirmed). Folder name assumes 63
independent realizations, as for σ = 1 and 3.

`seed_peak.txt`:

```
== ../data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv
   q = 3, uniform random bonds on [1.0, 9.0], realization 0
   coupling sample std of this realization = np.float64(2.309754593057306)
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(5.025726324506645)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 10000, meas_steps = 1, 9 threads
   27 betas in 0.211437 * (1 -+ 0.1), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 - - 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/seed_scan_L96_coarse_m1e4.csv center=0.211437 distribution=uniform
   c peak at beta = np.float64(0.2130634384615385) (index 14); seed beta (2 d.p.) = 0.21
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-25
   beta, e, m, c
   grid maximum: beta = 0.213063, c = 5.1732 (index 14 of 27), grid spacing = 1.626e-03
   quadratic fit, half-width 0.001: fewer than 5 points
   quadratic fit, half-width 0.0008: fewer than 5 points
   quadratic fit, half-width 0.0012: fewer than 5 points
   quadratic fit, half-width 0.0015: fewer than 5 points
   quadratic fit, half-width 0.002: fewer than 5 points

== ../data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e4.csv
   q = 3, uniform random bonds on [1.0, 9.0], realization 0
   coupling sample std of this realization = np.float64(2.309754593057306)
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(5.025726324506645)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 10000, meas_steps = 1, 9 threads
   27 betas in 0.2130634384615385 * (1 -+ 0.01), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 - - 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/seed_scan_L96_fine_m1e4.csv center=0.2130634384615385 spread=0.01 distribution=uniform
   c peak at beta = np.float64(0.21322733341420122) (index 14); seed beta (2 d.p.) = 0.21
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-25
   beta, e, m, c
   grid maximum: beta = 0.213227, c = 5.2155 (index 14 of 27), grid spacing = 1.639e-04
   quadratic fit, half-width 0.001: beta_peak = 0.212938 +- 0.000213 (13 points, residual rms in c = 0.201)
   quadratic fit, half-width 0.0008: beta_peak = 0.213143 +- 0.000082 (9 points, residual rms in c = 0.181)
   quadratic fit, half-width 0.0012: beta_peak = 0.213007 +- 0.000139 (15 points, residual rms in c = 0.194)
   quadratic fit, half-width 0.0015: beta_peak = 0.213139 +- 0.000074 (19 points, residual rms in c = 0.197)
   quadratic fit, half-width 0.002: beta_peak = 0.213130 +- 0.000053 (25 points, residual rms in c = 0.186)
   fitted beta_peak over half-widths: min 0.212938, max 0.213143

== ../data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e5.csv
   q = 3, uniform random bonds on [1.0, 9.0], realization 0
   coupling sample std of this realization = np.float64(2.309754593057306)
   periodic L x L square lattice, L = 96; base seed 0 + 1000*L; mean J = np.float64(5.025726324506645)
   direct Wolff MC (compute_temperature_dependence), n_therm = 1000, n_meas = 100000, meas_steps = 1, 9 threads
   27 betas in 0.2130634384615385 * (1 -+ 0.01), evenly spaced (np.linspace)
   Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
   command: python gaussian_seed_scan.py 3 - - 1 9 96 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/seed_scan_L96_fine_m1e5.csv center=0.2130634384615385 spread=0.01 n_meas=1e5 distribution=uniform
   c peak at beta = np.float64(0.21322733341420122) (index 14); seed beta (2 d.p.) = 0.21
   per-spin quantities: e = <E>/L^2, m = <m>, c = C/L^2
   generated 2026-11-25
   beta, e, m, c
   grid maximum: beta = 0.213227, c = 4.8046 (index 14 of 27), grid spacing = 1.639e-04
   quadratic fit, half-width 0.001: beta_peak = 0.213035 +- 0.000038 (13 points, residual rms in c = 0.059)
   quadratic fit, half-width 0.0008: beta_peak = 0.213018 +- 0.000064 (9 points, residual rms in c = 0.055)
   quadratic fit, half-width 0.0012: beta_peak = 0.213029 +- 0.000038 (15 points, residual rms in c = 0.066)
   quadratic fit, half-width 0.0015: beta_peak = 0.213066 +- 0.000037 (19 points, residual rms in c = 0.085)
   quadratic fit, half-width 0.002: beta_peak = 0.213076 +- 0.000029 (25 points, residual rms in c = 0.089)
   fitted beta_peak over half-widths: min 0.213018, max 0.213076

saved ../figures/UniformRandomJ/q3/uniform_q3_J1_9_seed_scan_L96.png
```

### `UniformJ/q3_J1_9_n63_indep/autocorrelation_L{96,128}/` (generated 2026-11-25)

As for σ = 3 (`gaussian_autocorrelation.py`, 9 independent realizations, seed 1000·L + r,
n_therm = 1e3, n_meas = 1e4, 9 threads, double-peak and crossing checks), at the seed β = 0.213, not
at each realization's own peak; scratchpad, `cp -n`, `cmp`.
- **`autocorrelation_L96/q3_uniform_J1_9_beta0.213_m1e4.{npz,txt}`:**
  `python gaussian_autocorrelation.py 3 - - 1 9 0.213 <scratch>/uniform/autocorr_L96_m1e4.npz L=96 realizations=independent distribution=uniform > <scratch>/uniform/autocorr_L96_m1e4.txt`
- **`autocorrelation_L128/q3_uniform_J1_9_beta0.213_m1e4.{npz,txt}`:** the same with `L=128`.
Same caveat as for σ = 3: at L = 128 most realizations need many clusters per sweep at β = 0.213
(they sit on the disordered side of their own transition), so τ(m²) there is short.

`autocorrelation_L96/q3_uniform_J1_9_beta0.213_m1e4.txt`:

```
q = 3, uniform random bonds on [1.0, 9.0]; L = 96; n_realizations = 9 (9 threads)
realizations as in gaussian_simulate.py, independent draws: realization r drawn with seed 0 + 1000*L + r (seeds [96000, 96001, 96002, 96003, 96004, 96005, 96006, 96007, 96008])
double-peaked P(E): random_peak_diagnostics.double_peaked on the recorded energies (bins of width 1), dip < 80% / < 50%; crossings: sign changes of E - mean(E) smoothed over 2 tau_int(E)
all realizations at beta = 0.213
n_therm = 1000 (adaptive), then n_meas = 10000 lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep
tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int
Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
command: python gaussian_autocorrelation.py 3 - - 1 9 0.213 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/autocorr_L96_m1e4.npz L=96 realizations=independent distribution=uniform
generated 2026-11-25
 r  seed       beta   n_clusters  mean J  std J   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)  double(80/50)  crossings
 0   96000  0.213000           4  5.026  2.310        9.79        9.99         5.20         6.54    no /no           312
 1   96001  0.213000           7  4.986  2.295        9.74       11.04         2.54         3.65    no /no           264
 2   96002  0.213000           5  5.001  2.295        9.79        8.23         3.80         4.58    no /no           324
 3   96003  0.213000           6  5.004  2.311        7.92        8.19         2.50         3.71    no /no           355
 4   96004  0.213000           5  5.000  2.307       10.50       13.28         3.48         4.39    no /no           202
 5   96005  0.213000           5  5.003  2.291        8.71        8.99         3.79         5.15    no /no           315
 6   96006  0.213000           7  4.997  2.314        7.15        7.43         2.13         3.14    no /no           364
 7   96007  0.213000           3  5.043  2.314        9.14       11.28         5.43         7.07    no /no           256
 8   96008  0.213000           4  5.023  2.311        7.41        7.14         4.38         4.91    no /no           406
double-peaked P(E): 0/9 (dip < 80%), 0/9 (dip < 50%)
tau_exp(E): mean 8.90, min 7.15, max 10.50 sweeps
tau_int(E): mean 9.51, min 7.14, max 13.28 sweeps
tau_exp(M2): mean 3.69, min 2.13, max 5.43 sweeps
tau_int(M2): mean 4.79, min 3.14, max 7.07 sweeps
independent measurements in N = 10000 sweeps, N/(2 tau_int) with the largest tau_int: 376
independent measurements in N = 100000 sweeps, N/(2 tau_int) with the largest tau_int: 3764
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/autocorr_L96_m1e4.npz
```

`autocorrelation_L128/q3_uniform_J1_9_beta0.213_m1e4.txt`:

```
q = 3, uniform random bonds on [1.0, 9.0]; L = 128; n_realizations = 9 (9 threads)
realizations as in gaussian_simulate.py, independent draws: realization r drawn with seed 0 + 1000*L + r (seeds [128000, 128001, 128002, 128003, 128004, 128005, 128006, 128007, 128008])
double-peaked P(E): random_peak_diagnostics.double_peaked on the recorded energies (bins of width 1), dip < 80% / < 50%; crossings: sign changes of E - mean(E) smoothed over 2 tau_int(E)
all realizations at beta = 0.213
n_therm = 1000 (adaptive), then n_meas = 10000 lattice sweeps (fixed n_clusters), E and m^2 recorded every sweep
tau in sweeps: tau_exp = first lag with rho < 1/e; tau_int = 1/2 + sum rho(t), window W >= 6 tau_int
Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
command: python gaussian_autocorrelation.py 3 - - 1 9 0.213 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/autocorr_L128_m1e4.npz L=128 realizations=independent distribution=uniform
generated 2026-11-25
 r  seed       beta   n_clusters  mean J  std J   tau_exp(E)  tau_int(E)   tau_exp(m2)  tau_int(m2)  double(80/50)  crossings
 0  128000  0.213000           7  5.007  2.314       10.31       10.33         2.84         4.06    no /no           266
 1  128001  0.213000          11  4.985  2.305        9.23       10.70         1.18         2.14    no /no           258
 2  128002  0.213000          11  4.994  2.305        7.08        8.08         1.03         1.95    no /no           357
 3  128003  0.213000          17  4.981  2.318        7.63        7.33         0.77         1.03    no /no           372
 4  128004  0.213000           9  4.999  2.316        8.99        9.65         1.55         2.83    no /no           295
 5  128005  0.213000          11  4.992  2.308        7.09        7.73         1.40         2.26    no /no           359
 6  128006  0.213000          11  4.983  2.313        7.82        9.83         0.98         2.14    no /no           303
 7  128007  0.213000           5  5.006  2.303       13.55       17.09         3.98         6.80    no /no           182
 8  128008  0.213000          15  4.983  2.325        7.42        7.96         0.86         1.45    no /no           360
double-peaked P(E): 0/9 (dip < 80%), 0/9 (dip < 50%)
tau_exp(E): mean 8.79, min 7.08, max 13.55 sweeps
tau_int(E): mean 9.86, min 7.33, max 17.09 sweeps
tau_exp(M2): mean 1.62, min 0.77, max 3.98 sweeps
tau_int(M2): mean 2.74, min 1.03, max 6.80 sweeps
independent measurements in N = 10000 sweeps, N/(2 tau_int) with the largest tau_int: 293
independent measurements in N = 100000 sweeps, N/(2 tau_int) with the largest tau_int: 2925
saved /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/autocorr_L128_m1e4.npz
```

### `UniformJ/q3_J1_9_n63_indep/`: C, χ, D peak runs (q = 3, J uniform on [1, 9], 63 independent realizations, 1e4 sweeps; generated 2026-11-25)

Same settings as `GaussianJ/q3_mu5_s3_n63_indep/` (user): 63 independent realizations per L
(seed 1000·L + r), 1 worker each, n_therm = 1e3, n_meas = 1e4 (user: comparable to σ = 3 from the
autocorrelation check), meas_steps = 1, max_iters = 5, L = 24–128, 9 threads, δE = 1 (shared grid
from the lowest ground state), seed β = 0.213. Wall time about 9 min for the three peaks.

Files (run from `Numba_Optimized/`; scratchpad, `cp -n`, `cmp`; headers hold the command lines):
- **`{C,chi,D}peak.csv`, `{C,chi,D}peak_histograms.npz`:**
  `python gaussian_simulate.py 3 - - 1 9 0.213 <scratch>/uniform/peak_runs_n63/{C,chi,D}peak.csv method={C,chi,D} n_realizations=63 n_threads=9 realizations=independent distribution=uniform`
  (every realization's couplings in `L{L}_J_realizations`).
- **`{C,chi,D}peak_summary.csv`, `fits.txt`:**
  `python gaussian_fss_analysis.py 3 ../data/UniformJ/q3_J1_9_n63_indep C=…/Cpeak_histograms.npz chi=… D=… > ../data/UniformJ/q3_J1_9_n63_indep/fits.txt`
- **`diagnostics.txt`:** `gaussian_peak_diagnostics.py peak=X histograms=…/Xpeak_histograms.npz summary=…/Xpeak_summary.csv` for X = C, chi, D in turn.
- **`peak_offsets.txt`:** `python random_peak_offsets.py uniform_C=…/Cpeak_histograms.npz uniform_chi=… uniform_D=… > ../data/UniformJ/q3_J1_9_n63_indep/peak_offsets.txt`
- **Figure:** `figures/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss.png`, from
  `python gaussian_plot_peaks.py 3 - - 1 9 ../figures/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss.png C=…/Cpeak_summary.csv chi=… D=… distribution=uniform`
  (average of peaks).
All text outputs are printed output, unedited. No peak-of-average values (the windows do not overlap).

Reading (numbers below): β_peak(L) monotonic at all three peaks; T_c agrees between the peaks with
χ²_red of order 1; ν and α/ν continue the trend σ = 1 → σ = 3 towards the Ising values, slightly
beyond σ = 3, as expected for an effective std only slightly above σ = 3. Double peaks remain rare;
one realization (C peak, L = 96) passes the strict test. As at σ = 3, many realizations stop with
their peak far out in the window (`peak_offsets.txt`); kept as is for consistency (user decision for
σ = 3).

`fits.txt`:

```
input C: ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz
  q = 3, uniform random bonds on [1.0, 9.0]; realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 5.002948303768361, 32: 5.004747677239503, 64: 4.998188151551561, 96: 5.000977150139811, 128: 5.001196362814739}
  sample std J (same bonds as the mean) per L = {24: 2.317214442266661, 32: 2.309481891528226, 64: 2.3091405261974796, 96: 2.309616467209569, 128: 2.310264214933623}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = C
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.213 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 - - 1 9 0.213 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/peak_runs_n63/Cpeak.csv method=C n_realizations=63 n_threads=9 realizations=independent distribution=uniform
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-25
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE C run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE C run, L = 128: 1 realizations stopped at max_iters
NOTE C run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_summary.csv
input chi: ../data/UniformJ/q3_J1_9_n63_indep/chipeak_histograms.npz
  q = 3, uniform random bonds on [1.0, 9.0]; realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 5.002948303768361, 32: 5.004747677239503, 64: 4.998188151551561, 96: 5.000977150139811, 128: 5.001196362814739}
  sample std J (same bonds as the mean) per L = {24: 2.317214442266661, 32: 2.309481891528226, 64: 2.3091405261974796, 96: 2.309616467209569, 128: 2.310264214933623}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = chi
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.213 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 - - 1 9 0.213 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/peak_runs_n63/chipeak.csv method=chi n_realizations=63 n_threads=9 realizations=independent distribution=uniform
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-25
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE chi run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE chi run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/UniformJ/q3_J1_9_n63_indep/chipeak_summary.csv
input D: ../data/UniformJ/q3_J1_9_n63_indep/Dpeak_histograms.npz
  q = 3, uniform random bonds on [1.0, 9.0]; realizations are independent draws
  periodic L x L square lattice
  L_array = [24, 32, 64, 96, 128]
  sample mean J over all bonds of all realizations per L = {24: 5.002948303768361, 32: 5.004747677239503, 64: 4.998188151551561, 96: 5.000977150139811, 128: 5.001196362814739}
  sample std J (same bonds as the mean) per L = {24: 2.317214442266661, 32: 2.309481891528226, 64: 2.3091405261974796, 96: 2.309616467209569, 128: 2.310264214933623}
  n_realizations = 63, workers per realization = 1 (9 threads), realization r drawn with seed 0 + 1000*L + r
  n_therm = 1000, n_meas = 10000, meas_steps = 1, max_iters = 5, method = D
  stopping: per realization, |delta beta_peak| <= std of beta_peak over all realizations (random_bond.py)
  no exact beta_c (not self-dual); seed beta = 0.213 (from gaussian_seed_scan.py)
  histogram bins: min_E = -max_r sum(J_r), max_E = 0, delta_E = 1.0 (bin-center reweighting approximate)
  Monte Carlo random numbers: Numba np.random, unseeded (statistically, not bitwise, reproducible)
  command: python gaussian_simulate.py 3 - - 1 9 0.213 /private/tmp/claude-501/-Users-pranav-Documents-PHYS212-Final-Project-Ferromagnetic/8aa7c963-d486-47d4-81c2-c7b359115079/scratchpad/uniform/peak_runs_n63/Dpeak.csv method=D n_realizations=63 n_threads=9 realizations=independent distribution=uniform
  C total (per-spin c = C/L^2); chi as returned by the code (per-spin chi = L^2 * chi); M2 = <m^2>; D = d ln<m^2>/d beta
  values at each realization's own peak; *_std = std over realizations (not standard error)
  generated 2026-11-25
  L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std, D, D_std
NOTE D run, L = 24: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 32: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 64: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 96: reweighting windows do not overlap; no peak of avg
NOTE D run, L = 128: reweighting windows do not overlap; no peak of avg
saved ../data/UniformJ/q3_J1_9_n63_indep/Dpeak_summary.csv

q = 3, Gaussian random bonds; two-parameter fits over L >= 32; +B fit over all L
value +- error (deviation from the 2D Ising value in sigma, where one applies) [chi2_red]
                   Ising  pure q=3                C / avg of peaks                 C / peak of avg              chi / avg of peaks               chi / peak of avg                D / avg of peaks                 D / peak of avg
c slope vs ln L        -         -         1.1259 +- 0.0355 [0.49]                nan +- nan [nan]         1.0817 +- 0.0317 [0.28]                nan +- nan [nan]         1.0236 +- 0.0269 [0.08]                nan +- nan [nan]
alpha/nu               -    0.4000         0.2715 +- 0.0087 [0.37]                nan +- nan [nan]         0.2719 +- 0.0082 [1.71]                nan +- nan [nan]         0.2977 +- 0.0079 [1.54]                nan +- nan [nan]
alpha/nu (+B)          -    0.4000         0.0917 +- 0.1106 [0.19]                nan +- nan [nan]         0.0003 +- 0.1080 [0.49]                nan +- nan [nan]         0.0105 +- 0.0934 [0.10]                nan +- nan [nan]
gamma/nu          1.7500    1.7333   1.7352 +- 0.0125 (1.2) [0.77]                nan +- nan [nan]   1.7296 +- 0.0079 (2.6) [1.02]                nan +- nan [nan]   1.7357 +- 0.0090 (1.6) [1.01]                nan +- nan [nan]
beta/nu           0.1250    0.1333   0.1511 +- 0.0058 (4.5) [1.63]                nan +- nan [nan]   0.1423 +- 0.0023 (7.4) [0.09]                nan +- nan [nan]   0.1418 +- 0.0058 (2.9) [2.85]                nan +- nan [nan]
1/nu              1.0000    1.2000   1.0893 +- 0.0147 (6.1) [0.76]                nan +- nan [nan]   1.0571 +- 0.0079 (7.2) [1.00]                nan +- nan [nan]   1.0502 +- 0.0081 (6.2) [1.05]                nan +- nan [nan]
nu = 1/(1/nu)     1.0000    0.8333          0.9180 +- 0.0124 (6.6)                nan +- nan (nan)          0.9459 +- 0.0071 (7.6)                nan +- nan (nan)          0.9522 +- 0.0074 (6.5)                nan +- nan (nan)

T_c from peak shift, 1/nu fixed to the D-peak value of the same scheme (no exact T_c: not self-dual)
  C / avg of peaks     T_c = 4.653389 +- 0.002939 (beta_c = 0.214897) [1.11]
  C / peak of avg      not enough sizes with a value (0)
  chi / avg of peaks   T_c = 4.650895 +- 0.002758 (beta_c = 0.215012) [0.61]
  chi / peak of avg    not enough sizes with a value (0)
  D / avg of peaks     T_c = 4.650640 +- 0.002740 (beta_c = 0.215024) [1.36]
  D / peak of avg      not enough sizes with a value (0)
```

`diagnostics.txt`:

```
C peak diagnostics
histograms = ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz
summary = ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_summary.csv
  q = 3, uniform random bonds on [1.0, 9.0]; realizations are independent draws
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak (avg of peaks); double-peaked P(E) at each realization's own peak; realizations at max_iters; edge-flagged peaks
  L =  24: fluctuation fraction 0.1055; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  32: fluctuation fraction 0.1029; double-peaked 1/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
      double-peaked realization 25 (seed 32025): beta_peak = 0.210851
  L =  64: fluctuation fraction 0.1016; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  96: fluctuation fraction 0.1046; double-peaked 3/63 (dip < 80%), 1/63 (dip < 50%); max_iters 0; edge-flagged 0
      double-peaked realization 28 (seed 96028): beta_peak = 0.213351, strict
      double-peaked realization 48 (seed 96048): beta_peak = 0.213183
      double-peaked realization 49 (seed 96049): beta_peak = 0.213014
  L = 128: fluctuation fraction 0.1091; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 1; edge-flagged 0

chi peak diagnostics
histograms = ../data/UniformJ/q3_J1_9_n63_indep/chipeak_histograms.npz
summary = ../data/UniformJ/q3_J1_9_n63_indep/chipeak_summary.csv
  q = 3, uniform random bonds on [1.0, 9.0]; realizations are independent draws
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak (avg of peaks); double-peaked P(E) at each realization's own peak; realizations at max_iters; edge-flagged peaks
  L =  24: fluctuation fraction 0.1470; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  32: fluctuation fraction 0.1484; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  64: fluctuation fraction 0.1497; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  96: fluctuation fraction 0.1475; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L = 128: fluctuation fraction 0.1495; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0

D peak diagnostics
histograms = ../data/UniformJ/q3_J1_9_n63_indep/Dpeak_histograms.npz
summary = ../data/UniformJ/q3_J1_9_n63_indep/Dpeak_summary.csv
  q = 3, uniform random bonds on [1.0, 9.0]; realizations are independent draws
per L: fluctuation fraction (<m^2>-<m>^2)/<m^2> at the peak (avg of peaks); double-peaked P(E) at each realization's own peak; realizations at max_iters; edge-flagged peaks
  L =  24: fluctuation fraction 0.2037; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  32: fluctuation fraction 0.1981; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  64: fluctuation fraction 0.1978; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L =  96: fluctuation fraction 0.1931; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0
  L = 128: fluctuation fraction 0.2005; double-peaked 0/63 (dip < 80%), 0/63 (dip < 50%); max_iters 0; edge-flagged 0

```

`peak_offsets.txt`:

```
offset = |beta_peak - beta0|/(1/sigma_E at beta0), per realization; tolerance = std(beta_peak)/mean(window)
uniform_C: ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz
  L =  24: offset median 0.23, max 0.66, > 0.5:  9/63; tolerance 0.68
  L =  32: offset median 0.23, max 0.70, > 0.5:  9/63; tolerance 0.64
  L =  64: offset median 0.29, max 0.66, > 0.5:  7/63; tolerance 0.70
  L =  96: offset median 0.35, max 0.74, > 0.5: 17/63; tolerance 0.77
  L = 128: offset median 0.39, max 0.96, > 0.5: 27/63; tolerance 0.91
uniform_chi: ../data/UniformJ/q3_J1_9_n63_indep/chipeak_histograms.npz
  L =  24: offset median 0.15, max 0.66, > 0.5:  2/63; tolerance 0.67
  L =  32: offset median 0.13, max 0.54, > 0.5:  2/63; tolerance 0.64
  L =  64: offset median 0.19, max 0.62, > 0.5:  5/63; tolerance 0.75
  L =  96: offset median 0.15, max 0.64, > 0.5:  5/63; tolerance 0.68
  L = 128: offset median 0.13, max 0.68, > 0.5:  6/63; tolerance 0.76
uniform_D: ../data/UniformJ/q3_J1_9_n63_indep/Dpeak_histograms.npz
  L =  24: offset median 0.17, max 0.76, > 0.5:  9/63; tolerance 0.66
  L =  32: offset median 0.23, max 0.58, > 0.5:  5/63; tolerance 0.59
  L =  64: offset median 0.23, max 0.80, > 0.5: 14/63; tolerance 0.72
  L =  96: offset median 0.27, max 0.68, > 0.5: 13/63; tolerance 0.61
  L = 128: offset median 0.31, max 0.64, > 0.5:  5/63; tolerance 0.71
```

## Scheme comparison: average of peaks vs. peak of average (1/nu, T_c)

- `data/scheme_comparison/inv_nu_avgpk_vs_pkavg.csv`: 1/nu and T_c at the C, chi and D peaks from both disorder-averaging schemes (avgpk = average of each realization's own peak, the standard; pkavg = peak of the realization-averaged curve, cross-check only), with fit errors and reduced chi^2, copied as printed from each run's `fits.txt` (no new fits).
- Made by `Numba_Optimized/compare_peak_schemes.py` (run from `Numba_Optimized/`) from `BimodalJ/q3_r2_n45`, `BimodalJ/q2_r2_n45` and `GaussianJ/q3_mu5_s1_n63_indep`, the runs where peak of avg exists at most L. It cannot be computed for Gaussian sigma = 3 or uniform [1, 9] (the reweighting windows of the realizations do not overlap at any L).
- Script output (verbatim):

```
$ /opt/miniconda3/envs/al_group_v2/bin/python compare_peak_schemes.py ../data/scheme_comparison/inv_nu_avgpk_vs_pkavg.csv ../data/BimodalJ/q3_r2_n45/fits.txt ../data/BimodalJ/q2_r2_n45/fits.txt ../data/GaussianJ/q3_mu5_s1_n63_indep/fits.txt  (stdout reproduced below)
BimodalJ/q3_r2_n45: 1/nu C avgpk = 1.1480 +- 0.0153, 1/nu C pkavg = 1.1416 +- 0.0154, 1/nu chi avgpk = 1.1088 +- 0.0074, 1/nu chi pkavg = 1.1061 +- 0.0076, 1/nu D avgpk = 1.0898 +- 0.0072, 1/nu D pkavg = 1.0853 +- 0.0073
BimodalJ/q2_r2_n45: 1/nu C avgpk = 1.0084 +- 0.0076, 1/nu C pkavg = 1.0030 +- 0.0082, 1/nu chi avgpk = 0.9827 +- 0.0027, 1/nu chi pkavg = 0.9827 +- 0.0027, 1/nu D avgpk = 0.9653 +- 0.0026, 1/nu D pkavg = 0.9640 +- 0.0026
GaussianJ/q3_mu5_s1_n63_indep: 1/nu C avgpk = 1.1716 +- 0.0112, 1/nu C pkavg = 1.1090 +- 0.0233, 1/nu chi avgpk = 1.1597 +- 0.0060, 1/nu chi pkavg = 1.1606 +- 0.0110, 1/nu D avgpk = 1.1589 +- 0.0050, 1/nu D pkavg = 1.1573 +- 0.0072
saved ../data/scheme_comparison/inv_nu_avgpk_vs_pkavg.csv
```

- CSV contents (verbatim):

```
# Average of peaks (avgpk) vs. peak of the realization-averaged curve (pkavg): 1/nu and T_c at the C, chi and D peaks.
# Values copied as printed in each run's fits.txt (random_fss_analysis.py / gaussian_fss_analysis.py output):
#   1/nu from D ~ L^(1/nu) at that peak; T_c from T_peak(L) = T_c + a L^(-1/nu), 1/nu fixed to the D-peak value of the same scheme.
#   err = fit standard error; chi2red = reduced chi^2 of the fit; nan = no value printed (too few sizes with a peak of avg).
# Sources: ../data/BimodalJ/q3_r2_n45/fits.txt, ../data/BimodalJ/q2_r2_n45/fits.txt, ../data/GaussianJ/q3_mu5_s1_n63_indep/fits.txt
# Generated by: python compare_peak_schemes.py ../data/scheme_comparison/inv_nu_avgpk_vs_pkavg.csv ../data/BimodalJ/q3_r2_n45/fits.txt ../data/BimodalJ/q2_r2_n45/fits.txt ../data/GaussianJ/q3_mu5_s1_n63_indep/fits.txt
# run,inv_nu_C_avgpk,inv_nu_C_avgpk_err,inv_nu_C_avgpk_chi2red,inv_nu_C_pkavg,inv_nu_C_pkavg_err,inv_nu_C_pkavg_chi2red,inv_nu_chi_avgpk,inv_nu_chi_avgpk_err,inv_nu_chi_avgpk_chi2red,inv_nu_chi_pkavg,inv_nu_chi_pkavg_err,inv_nu_chi_pkavg_chi2red,inv_nu_D_avgpk,inv_nu_D_avgpk_err,inv_nu_D_avgpk_chi2red,inv_nu_D_pkavg,inv_nu_D_pkavg_err,inv_nu_D_pkavg_chi2red,T_c_C_avgpk,T_c_C_avgpk_err,T_c_C_avgpk_chi2red,T_c_C_pkavg,T_c_C_pkavg_err,T_c_C_pkavg_chi2red,T_c_chi_avgpk,T_c_chi_avgpk_err,T_c_chi_avgpk_chi2red,T_c_chi_pkavg,T_c_chi_pkavg_err,T_c_chi_pkavg_chi2red,T_c_D_avgpk,T_c_D_avgpk_err,T_c_D_avgpk_chi2red,T_c_D_pkavg,T_c_D_pkavg_err,T_c_D_pkavg_chi2red
BimodalJ/q3_r2_n45,1.1480,0.0153,4.68,1.1416,0.0154,3.62,1.1088,0.0074,1.96,1.1061,0.0076,2.05,1.0898,0.0072,1.20,1.0853,0.0073,0.99,1.443145,0.000219,3.76,1.443152,0.000199,2.95,1.442759,0.000134,0.30,1.442632,0.000134,0.40,1.442162,0.000238,0.17,1.441981,0.000225,0.89
BimodalJ/q2_r2_n45,1.0084,0.0076,0.55,1.0030,0.0082,1.50,0.9827,0.0027,0.15,0.9827,0.0027,0.17,0.9653,0.0026,1.10,0.9640,0.0026,0.75,1.641629,0.000392,1.57,1.641285,0.000412,3.37,1.640660,0.000123,0.17,1.640621,0.000127,0.20,1.638434,0.000329,10.08,1.638489,0.000323,11.86
GaussianJ/q3_mu5_s1_n63_indep,1.1716,0.0112,2.09,1.1090,0.0233,10.69,1.1597,0.0060,1.31,1.1606,0.0110,0.36,1.1589,0.0050,0.53,1.1573,0.0072,0.00,4.917123,0.001179,0.34,4.914249,0.000834,2.44,4.916674,0.001162,1.17,4.919105,0.001535,1.16,4.916413,0.001259,0.56,4.917842,0.001712,3.36
```

## Uniform [1, 9], C run, L = 96, realization 28: the strict double-peak flag

- Figures (in `figures/UniformRandomJ/q3/`, made by `Numba_Optimized/gaussian_plot_realization_PE.py` from `data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz`): left panel c(beta) over beta0 +- 1/sigma_E; right panel P(E) with the smoothed curve of the double-peak test.
  - `uniform_q3_J1_9_n63_indep_Cpeak_L96_r28_strict_double_peak.png`: P(E) reweighted from beta0 to the tracked C peak, drawn as a line trace (first version of the script; superseded by `_v2`).
  - `uniform_q3_J1_9_n63_indep_Cpeak_L96_r28_strict_double_peak_v2.png`: the same, drawn as a pyplot histogram on the run's bins (delta_E = 1). Command: `python gaussian_plot_realization_PE.py <png> ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz C 96 28`.
  - `uniform_q3_J1_9_n63_indep_Cpeak_L96_r28_raw_histogram_beta0.png`: the raw final-iteration (iteration 2) histogram as collected at beta0, no reweighting. Same command plus `at=beta0`.
- Finding: the strict flag comes from reweighting the sparsely sampled high-energy tail of the histogram (collected at beta0 = 0.214084) to the tracked peak (0.213351, 0.71 window below beta0, never simulated: the loop stopped after iteration 2). The raw histogram is single-peaked and not flagged. The realization is kept in the average (only edge-flagged peaks are dropped; this one is not).
- Script output (verbatim; regenerated with the figure written to the scratchpad, since the script does not overwrite):

```
$ python gaussian_plot_realization_PE.py <png> ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz C 96 28
../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz (C run), L = 96, realization 28 (seed 96028): beta0 = 0.214084, window +- 0.001032, tracked C peak at beta = 0.213351; n_iters = 2, converged = True
  P(E) reweighted to the tracked peak (beta = 0.213351): <E>/L^2 = -8.11171, sigma_E = 984.04 (984.0 bins of 1), smoothing width 123.01 bins
  smoothed maxima above 5% of top: E/L^2 = [np.float64(-8.12323), np.float64(-7.83243)]
  dip at E/L^2 = -7.87388; dip/lower maximum = 0.482
  double-peaked: loose (< 0.8) True, strict (< 0.5) True
$ python gaussian_plot_realization_PE.py <png> ../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz C 96 28 at=beta0
../data/UniformJ/q3_J1_9_n63_indep/Cpeak_histograms.npz (C run), L = 96, realization 28 (seed 96028): beta0 = 0.214084, window +- 0.001032, tracked C peak at beta = 0.213351; n_iters = 2, converged = True
  P(E) raw, as collected at beta0 (beta = 0.214084): <E>/L^2 = -8.18785, sigma_E = 969.39 (969.4 bins of 1), smoothing width 121.17 bins
  smoothed maxima above 5% of top: E/L^2 = [np.float64(-8.17846)]
  double-peaked: loose (< 0.8) False, strict (< 0.5) False
```

## Local-only files: biased data and scratch notebooks untracked (2026-11-30)

User decision, before the repository is made public: the biased files and the scratch notebooks are
removed from version control (`git rm --cached`) and listed in `.gitignore`. Nothing was modified,
moved or deleted on disk (SHA-1 of every file checked before and after); all of them remain in
the git history. Entries above that name these files still describe them; the files now exist
only in local copies and in history.

- Biased data (adaptive-sweep bug, before commit `a820af6`; labelled BIASED above):
  `ConstantJ/q2/beta_and_C.csv`, `ConstantJ/q3/beta_and_C.csv`, `ConstantJ/q4/beta_and_C.csv`,
  `ConstantJ/q2/beta_C_chi_M2.csv`, `ConstantJ/q2/seek_at_beta_c_biased.csv`,
  `ConstantJ/q2/at_beta_c_biased.csv`.
- Figure built from the biased data: `figures/UniformJ/q2/q2_compare_biased_vs_fixed.png`
  (the biased-vs-fixed table in the q = 2 results summary above is kept).
- Scratch notebooks: `2D_qstate_potts_Nitha.ipynb`, `Numba_Optimized/2DPotts_analysisN.ipynb`,
  `Numba_Optimized/ipynb_implementation/Optimized_2D_Potts_Nitha.ipynb`.

Kept tracked: every FIXED file (`*_fixedsweep.csv`, `run2_*`, `run3_*`), and
`figures/UniformJ/q2/q2_peak_shift.png`, whose input file is not recorded (not known to be biased).
