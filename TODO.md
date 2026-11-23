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
