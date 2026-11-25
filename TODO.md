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

- [x] q = 2, r = 5: `q2_r5_n45/` (1e4, three peaks). The peaks disagree; a 1e5 reference was not
      run (user: focus on q = 3, 5, 6).
- [x] q = 3, r = 5: `q3_r5_n45/` (1e4, three peaks). q = 3 stays at 45 realizations and 1e4 sweeps
      (user); `q3_r2_n27_m1e5/` is the 1e5 C-peak cross-check at r = 2.
- [x] q = 5, r = 5: `q5_r5_n45/` at 1e4 has a biased C peak (kept for reference); redone as
      `q5_r5_n27_m1e5/` (1e5, C peak), reproducing `q5_r5_n18_m1e5/`.
- [x] q = 6, r = 5: `q6_r5_n27_m1e5/` (1e5, C peak), reproducing `q6_r5_n18_m1e5/`.
- [x] q = 6, r = 2 and q = 5, r = 2: `q{5,6}_r2_n27_m1e5/` (1e5, C peak).
- [x] Decided: three peaks at 1e4 for q = 2, 3; C peak only at 1e5 for q = 5, 6.

### Longer r = 2 runs for q = 5, 6 (from the autocorrelation times)

`data/BimodalJ/autocorrelation_L128/` gives mean τ_exp(E) of order 1e2 sweeps at L = 128 for
q = 5, 6 at r = 2 (one q = 6 realization near 1e3), so the 1e5-sweep runs have only a few hundred
independent measurements per realization; the r = 5 and q = 3 cases are an order of magnitude
faster. τ is not expected to be larger at smaller L, so L = 128 sets the requirement.
- [ ] ~~q = 5, r = 2 and q = 6, r = 2 with n_meas = 5e5~~ **Not planned (user, 2026-11-24):** the
      bimodal data collection stops with the existing datasets, given the compute time (about
      1–2.5 h). The incomplete crossover at r = 2 is clear in every dataset; the r = 2 exponents of
      `q{5,6}_r2_n27_m1e5/` are quoted with the caveat that the runs span only a few hundred τ at
      L = 128 and may carry a small run-length bias. If revisited: C peak, default seeds (paired
      with the 1e5 runs), meas_steps = 10 (user), optionally seeded at the 1e5 β_peak per
      realization (a new `seed_from` option in `random_simulate.py`) to cut the iterations.

## Gaussian random bonds (after the r = 2 vs r = 5 runs)

**q = 3 first (user, 2026-11-24); q = 5 is pending the q = 3 results.** Setup for q = 3
(`data/GaussianJ/q3_mu5_s1_n45/`, seed scans in `seed_peak_finding/`; worklog): J ~ N(5, 1) redrawn outside [1, 9]; realizations are
permutations of one base set per L (realization 0 = base set, mean kept as drawn); delta_E = 1;
seed beta from direct c(beta) scans at L = 96 (`gaussian_seed_scan.py`, `gaussian_seed_peak.py`);
peak runs with `gaussian_simulate.py` at the q = 3 bimodal parameters (45 realizations, 1e4 sweeps,
C, chi, D).
- [x] Seed-beta scans at L = 96 (coarse 1e4, fine 1e4, fine 1e5) with fits and figure.
- [x] C, chi, D peak runs, permuted realizations (`q3_mu5_s1_n45/`): beta_peak(L) not monotonic
      (one coupling composition per L); kept for reference.
- [x] Rerun with independent realizations, 63 per L (`q3_mu5_s1_n63_indep/`), analysis, worklog.
- [ ] Figure of the peak-tracking fits (Gaussian variant of `random_plot_peaks.py`).
- [ ] Coupling histogram for the independent realizations (on hold, user).
- [x] sigma = 3 (`q3_mu5_s3_n63_indep/`, branch `gaussian-q3-s3`): seed scans (seed 0.210), autocorrelation
      and double-peak checks at L = 96, 128, C/chi/D runs (63 independent realizations, 1e4 sweeps), fits,
      double-peak diagnostics at each realization's own peak, flagged-realization figure, peak-offset table.
      Kept as is (user): peaks sit further out in the window than at sigma = 1 (peak_offsets.txt).
- [x] sigma = 5 on [1, 9]: coarse scan only (`GaussianJ/q3_mu5_s5/`); effective std 2.21, barely above
      sigma = 3, so replaced by the uniform limit (user).
- [x] Uniform random bonds on [1, 9] (`UniformJ/q3_J1_9_n63_indep/`, std 2.31): seed scans (seed 0.213),
      autocorrelation at L = 96, 128, C/chi/D runs (63 independent, 1e4 sweeps), fits, diagnostics,
      peak offsets, figure (`figures/UniformRandomJ/q3/`).

Original plan: continuous disorder for one q (q = 5): J_ij drawn from a Gaussian truncated to J > 0. If the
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
- [x] Committed script `uniform_q4_log_fits.py`, run on the 1e5-sweep run 3
      (`data/ConstantJ/q4/run3_logfits.txt`). Run 3 also showed the deviations are not a run-length
      effect (same exponents as run 2, smaller errors).
- [x] Free log power and leading log × (1 + b ln ln L/ln L) tried: the exact leading form is
      rejected at L ≤ 128, the thermal exponents (c, D) are bracketed by the pure-power and
      leading-log fits, the magnetic ones are not, and the subleading fit is unstable. A b/ln L term
      was not tried (nearly degenerate over L = 24–128).
- [ ] ~~Log-corrected lines in the q = 4 figure~~ **Not planned (user):** q = 4 is reported with the
      pure power-law fits and figure (`figures/UniformJ/q4/q4_run3_peak_tracking_fss.png`); the
      deviations are the expected q = 4 log corrections, not a sampling bias.

## Uniform J, q = 3: corrections to scaling in the heat capacity

The pure power law overestimates α/ν (exact 2/5) at every peak because of a negative constant
background; the background fit A L^(α/ν) + B is consistent with 2/5 but has errors of about ±0.13
(worklog, q = 3 section). q = 3 has no multiplicative log corrections (those are specific to q = 4);
its corrections are the background B and power-law corrections L^(−ω), with ω = 4/5 for the
3-state Potts model.
- [ ] ~~Fit c = A L^(α/ν) (1 + b L^(−4/5)) + B with ω fixed, and with α/ν fixed too~~ **Not planned
      (user):** q = 3 is reported with the simple power-law fits of run 2. The α/ν offset is
      corrections to scaling, not sampling: τ_exp(E) ≈ 22 sweeps at L = 128
      (`data/ConstantJ/autocorrelation_L128/`) and the other exponents fit well.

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
