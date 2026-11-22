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
needs a different estimator.
