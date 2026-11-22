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
