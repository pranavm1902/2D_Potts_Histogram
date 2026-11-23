# TODO

## Tests: collect into a `test/` directory at the repository root

The checks below currently live in `Numba_Optimized/` or only in a session scratchpad. Move them
into `test/` as runnable scripts (they import from `Numba_Optimized/`, so add it to `sys.path`),
small enough to run in a few minutes at L <= 32 unless noted.

- [ ] **Exact enumeration** (`Numba_Optimized/test_exact_L4.py`, existing): Wolff sampling vs exact
      4x4 enumeration (q = 2 at beta_c), plus e at L = 64, 128 vs Onsager. Re-run after any change to
      the update or measurement loop.
- [ ] **Bit-identity regression** (scratch `bench_reference.py`, used for the `optimize-wolff` PR):
      `run_single_histogram` with a fixed Numba seed for uniform q = 2, 3, 8 and bimodal r = 2,
      q = 2, 8 at L = 24, 32; saves the histograms, compares them with a stored reference and prints
      wall times. Needs a committed reference file (in `test/`, not `data/`).
- [ ] **Single-variable peak search** (scratch `check_single_peak.py`, `q8-chi-peak` branch):
      `random_bond.find_single_variable_peak` reproduces the stored `L*_peaks` of a saved run and
      matches the all-variables routine for C, chi and D (read-only on `data/`).
- [ ] **Driver smoke tests**: `random_simulate.py` end to end at L = 16 for workers = 1 and > 1 and
      each method (C, chi, D), writing to a temporary directory; and `random_fss_analysis.py` /
      `fss_histogram_analysis.py` giving identical output on saved data.
- [ ] Add a short `test/README.md` saying what each test checks and how long it takes.

## Bimodal random bonds: r = 2 vs r = 5 at matched statistics

Goal: comparable error bars between weak (r = 2) and strong (r = 5) disorder, to see how much
stronger disorder moves each q towards the random fixed point (Ising-like exponents, ν ≈ 1).
Common settings: the standard parameters of the existing `q{2,3,5}_r2_n45/` runs, i.e.
45 realizations × 1 worker (5 full rounds on 9 threads), n_therm = 1e3, n_meas = 1e4,
meas_steps = 1. The r = 2 runs for q = 2, 3, 5 are kept as they are (user: 1e4 sweeps is above
their autocorrelation time). Only if the r = 5 runs show sampling problems (e.g. a fluctuation
fraction that falls with L, double-peaked P(E), workers disagreeing), consider n_meas = 1e5.
Save as `data/BimodalJ/q{q}_r{r}_n45/` with fits, diagnostics, figure and worklog entry.

- [ ] q = 2, r = 5 (existing `q2_r5/` has 15 realizations, all three peaks)
- [ ] q = 3, r = 5 (no r = 5 run exists yet for q = 3)
- [ ] q = 5, r = 5 (existing `q5_r5_n18_m1e5/` has 18 realizations at 1e5 sweeps, which also gives
      a run-length check at r = 5)
- [ ] q = 6, r = 5 (existing `q6_r5_n18_m1e5/` has 18 realizations at 1e5 sweeps)
- [ ] q = 6, r = 2 (no r = 2 run exists yet for q = 6)
- [ ] Decide C peak only, or all three peaks (C, chi, D) as in the existing `_n45` runs.
