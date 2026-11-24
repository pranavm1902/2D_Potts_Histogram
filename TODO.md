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

## Gaussian random bonds (after the r = 2 vs r = 5 runs)

Try continuous disorder for one q (q = 5): J_ij drawn from a Gaussian truncated to J > 0. If the
random fixed point is universal, the exponents should match the bimodal r = 5 results.
- **No exact T_c:** the Gaussian model is not self-dual, so run all three peaks (C, chi, D) and get
  T_c from the peak shifts. The seed β also needs a pilot run (or a short β scan) at small L instead
  of `bimodal_seed_beta`.
- **Energy binning:** energies are no longer multiples of J1, so the bins must be finer and
  bin-center reweighting becomes approximate (also D, which uses the bin-averaged ⟨m²⟩_E). Open
  points:
  - Bin size vs memory: the range is −ΣJ_ij to 0 (about −2L²·mean J), so at L = 128 a bin of
    0.01 gives ~3·10^6 bins, i.e. ~100 MB per (4, n_bins) histogram per worker. Choose a bin
    relative to σ_E at the peak instead, or store only the occupied range.
  - Alternative: record the (E, m) time series per worker (1e4 measurements is ~0.2 MB) and reweight
    each sample exactly, which removes the binning error altogether. That needs a new collection
    routine (core modules: ask first).
- **Distribution parameters:** choose the mean and width (and hence how much weight the J > 0 cut
  removes); decide whether to fix the sample mean of J per realization, the analogue of
  `fixed_fraction=True`.
- **Bins and realizations:** `compute_bimodal_bins` assumes all realizations share their bin
  centers, which no longer holds when ΣJ differs per realization.

## Uniform J, q = 4: fits with the logarithmic corrections

The pure power-law fits at q = 4 give α/ν ≈ 0.75–0.77 (exact 1) and ν ≈ 0.71–0.73 (exact 2/3) at
all three peaks, from the known multiplicative log corrections: c ~ L (ln L)^(−3/2),
χ ~ L^(7/4) (ln L)^(−1/8), ⟨m²⟩ ~ L^(−1/4) (ln L)^(1/8), D ~ L^(3/2) (ln L)^(−3/4). A scratch check
(worklog, q = 4 section) divided out the leading correction and over-corrected (α/ν ≈ 1.12–1.14,
ν ≈ 0.63–0.65); that script was not kept.
- [ ] Add the log-corrected fits to the analysis as a committed script (new file, reading the saved
      `run2_*_summary.csv` / histograms), not a scratch check.
- [ ] Try forms that absorb the subleading terms, e.g. a free log power, L^x (ln L)^p, or the
      leading correction times (1 + b ln ln L/ln L), and see whether the exact exponents come out
      with a sensible χ².
- [ ] Add the log-corrected lines to the q = 4 figure (new file in `figures/UniformJ/q4/`).

## Uniform J: general review of the q = 2, 3, 4 data

- [ ] Re-check the uniform-J datasets (`data/ConstantJ/q{2,3,4}/`, `run2_*` files) and figures
      (`figures/UniformJ/`) end to end: fits against the exact exponents and T_c, agreement between
      the three peaks, edge-flag counts, and that the worklog entries match the files.

## Bimodal: why are the C_max error bars large at q = 5, 6?

The C-peak error bars (std/sqrt(n) over realizations) at q = 5, 6 are larger than at q = 3 by more
than the sqrt(45/27) from fewer realizations, so the realization-to-realization spread of C_max itself
must be larger. Check from the stored per-realization peaks (`L{L}_peaks`), no new runs:
- [ ] Relative spread std/mean of C_max (and chi, D) per L, for q = 3, 5, 6 at r = 2 and r = 5.
- [ ] Thermal part of that spread from the paired 1e5 runs on shared couplings
      (`q{5,6}_r5_n27_m1e5` vs `q{5,6}_r5_n18_m1e5`); subtract in quadrature to get the disorder part.
- [ ] Does the relative spread shrink with L (self-averaging) or not? If disorder dominates and does
      not shrink, the error bars are physical and only more realizations help.
- [ ] Put this in a committed script and save its output.
