# CLAUDE.md

Single-histogram Monte Carlo study of the 2D ferromagnetic q-state Potts model: locating the
transition temperature and extracting critical exponents via finite-size scaling.

## Rules

- **Git:** never commit to `master`. All work goes on a feature branch.
- **Existing files in `data/` are untouchable.** Never modify, overwrite, rename, or delete any
  file already in `data/`. New files may be written into `data/`, but never to a path that
  already exists. Check before saving. Every new data file gets an entry in `data/worklog.md`
  describing what it is, the script that made it, and its run parameters.
- **Core modules need permission.** `Numba_Optimized/Wolff2DPotts.py` and
  `Numba_Optimized/Wolff2DHistogram.py` may be edited, but only after asking the user.
- **New analysis code goes in new files.** Write a new `.py` file or `.ipynb` notebook; do not
  build on `2DPotts_analysisN.ipynb`.
- **Ask before long simulations.** Quick sanity checks at small L (L ≤ 32, modest `n_meas`) are
  fine. Ask before running L ≥ 64 or anything expected to take more than a few minutes.

## Environment

- Python: `/opt/miniconda3/envs/al_group_v2/bin/python` (conda env `al_group_v2`). There is no
  `python` on the default PATH.
- Dependencies: numpy, numba, scipy, matplotlib.
- The modules import each other by bare name (`from Wolff2DPotts import *`), so run scripts and
  notebooks from `Numba_Optimized/`, or add that directory to `sys.path`.

## Layout

- `Numba_Optimized/Wolff2DPotts.py`: Numba Wolff-cluster simulator (lattice init, cluster
  flips, energy, order parameter, direct thermodynamic averages).
- `Numba_Optimized/Wolff2DHistogram.py`: single-histogram collection, reweighting to nearby β,
  C/χ peak finding (`seek_transition_temperature`, `converge_transition_temperature`).
- `Numba_Optimized/2DPotts_analysisN.ipynb`: informal scratch/test notebook the user used to check
  that the extracted values look right. It's not a reference implementation. Its cell state is
  inconsistent (e.g. `q` and the save path disagree, and the `results_array` has 9 columns while
  the save header has 5), so never re-run its save cell.
- `data/ConstantJ/q{2,3,4}/beta_and_C.csv`: extracted peak values for uniform J = 1, with columns
  `L, beta, beta_std, C, C_std`, for L ∈ {24, 32, 64, 96, 128}.
- `2D_qstate_potts_Nitha.ipynb`, `Numba_Optimized/ipynb_implementation/`: earlier pure-Python and
  early-Numba versions. Historical only.

## Finite-size scaling routine (per q): peak-tracking

The standard method is peak-tracking. Every observable is read at a peak whose position β(L) is
found from the data, so no prior knowledge of β_c is needed and the method carries over to random J.

1. **Three peak runs:** run `Numba_Optimized/fss_simulate.py q out.csv method` once for each of
   method = `C`, `chi` and `D`.
   - It calls `converge_transition_temperature` seeded at ln(1+√q), truncated to 2 d.p.
   - D = d ln⟨m²⟩/dβ = ⟨E⟩ − ⟨m²E⟩/⟨m²⟩, which scales as L^(1/ν).
   - Parameters: L = 24, 32, 64, 96, 128; n_therm = 1e3, n_meas = 1e4, meas_steps = 1;
     parallel_workers = 8, max_iters = 5.
   - Every run saves its raw histograms (`*_histograms.npz`). The fits are made from these.
2. **Analysis:** run `Numba_Optimized/fss_histogram_analysis.py q out_dir C=<npz> chi=<npz> D=<npz>`.
   - For each worker and L, it reweights over β₀ ± 1/σ_E and finds the peak of the variable that
     run converged on. It reads C, L²·chi, ⟨m²⟩ and D all at that same β(L).
   - Each peak comes only from its own run.
   - At each of the three peaks it fits:
     - c = C/L² against ln L for q = 2 (exact slope (8/π)(ln(1+√2)/2)² ≈ 0.4945), or as
       L^(α/ν) for q = 3, 4. For q = 3, 4 it also fits a power law plus a constant background,
       ln c = ln(A·L^(α/ν) + B), in log-log over all L. That fit has three parameters, and q = 3
       needs B < 0. It is a consistency check on α/ν (errors about ±0.12 at these L), not a
       precise measurement;
     - L²·chi ~ L^(γ/ν), always including the L² factor;
     - ⟨m²⟩ ~ L^(−2β/ν);
     - D ~ L^(1/ν).
   - It also gives T_c from each peak shift, T_peak(L) = T_c + a·L^(−1/ν), with 1/ν fixed to the
     D-peak value.
   - Exponents from the three peaks should agree up to corrections to scaling.
   - It flags peaks on the reweighting-window edge and drops those workers from that peak, since an
     edge-flagged peak is never a real peak. Report how many were dropped.
   - `Lmin=` restricts the two-parameter fits to L ≥ Lmin. It defaults to 32 (drop L = 24) for
     q = 3, 4 and to no cut for q = 2. The background fit always uses every L.
3. **Save and log:** save validated outputs to new files in `data/ConstantJ/q{q}/` and add each
   one to `data/worklog.md`.

**Fixed-β (exact β_c) runs are no longer part of the routine.** They were used for q = 2 only
(`fss_critical_point.py`, `measure_at_beta`; the `bc=` input of the analysis) and are kept as a
cross-check. `seek_transition_temperature` seeded at β_c reports values at the C peak, not at β_c,
so never use its CSV output for fixed-β exponents. `fss_compare.py` gives the q = 2
biased-vs-fixed figure.

## Physics and code conventions

Match the existing code style: `@njit` functions, `'''` docstrings, `npt.NDArray` type hints.
Keep the physics conventions below consistent across all new code.

- **Units:** k_B = 1, energies in units of J, so T is in units of J. Work in terms of β = 1/T.
- **Hamiltonian:** H = −Σ_⟨ij⟩ J_ij δ(s_i, s_j), zero field, spins s ∈ {1, …, q}, periodic L×L
  square lattice, N = L².
- **Couplings:** `J[2, L, L]` uses layer 0 for the bond (a,b)–(a+1,b) and layer 1 for the bond
  (a,b)–(a,b+1). Every J_ij > 0 (ferromagnetic). J may be random.
- **Wolff bond probability:** p = 1 − exp(−β J_ij).
- **Sweeps:** a measurement sweep (`lattice_sweep`) is a *fixed* number of clusters,
  n_clusters = ceil(0.7·L²/⟨|cluster|⟩), estimated during `thermalize`.
  - Never measure after a sweep whose length depends on the clusters drawn (the old "flip until
    ≥ 0.7·L² spins" rule, now `adaptive_sweep`). That stopping rule biases the sampled
    states towards order: at L=4 it gave c about 40% low.
  - All data produced before this fix, including the original `beta_and_C.csv` files, carry
    that bias.
    - Biased q=2 files: `beta_and_C.csv`, `beta_C_chi_M2.csv` and `at_beta_c_biased.csv`.
    - Fixed q=2 files: `*_fixedsweep.csv`.
    - The biased files are kept for comparison only.
  - `Numba_Optimized/test_exact_L4.py` checks sampling against exact 4×4 enumeration. Re-run it
    after any change to the update or measurement loop.
- **Order parameter:** m = (q·ρ_max − 1)/(q − 1), where ρ_max is the fraction of spins in the
  majority state, so m ∈ [0, 1].
- **Extensive vs. per-spin:**
  - In `Wolff2DHistogram.py`, E is the total lattice energy.
  - `C = β²(⟨E²⟩ − ⟨E⟩²)` is total; the per-spin value is c = C/L².
  - `chi = β(⟨m²⟩ − ⟨m⟩²)` as returned by the code. In the user's convention the per-spin
    susceptibility is χ = L²·`chi`. Always multiply by L² before reporting or fitting χ.
  - `Wolff2DPotts.thermalize_and_measure` returns per-spin quantities.
  - State which normalization is used whenever reporting or plotting.
- **Histograms:** bins are indexed by energy and reweighted at bin centers.
  - The bin range must span the ground-state energy −Σ J_ij, which is −2L² for uniform J. Use
    `compute_bin_size(J)` or `E_min = -2*L*L`, with `delta_E = 1` for uniform J.
  - The existing `data/` values were produced with `min_E = -L*L` (since fixed in the scratch
    notebook). Energies below −L² then got negative bin indices, which Numba silently wraps
    around, shifting every energy by L²+2. That shift cancels in the reweighting, so C, χ and
    β_peak are unaffected, but ⟨E⟩ comes out wrong. If energies straddle −L², the histogram is
    corrupted outright.
  - For random J, bin-center reweighting is approximate.
- **Error bars:** `beta_std` and `C_std` in the data files are the standard deviation over the
  parallel workers (5 by default), not the standard error of the mean. Be explicit about which
  one is used in fits.
- **Exact references for sanity checks (uniform J):**
  - β_c = ln(1 + √q).
  - q ≤ 4 is continuous, and q = 4 has strong logarithmic corrections. q > 4 is first-order.
  - q = 2 (Ising): α = 0 (c_max ~ ln L), γ/ν = 7/4, ν = 1.
  - q = 3: α/ν = 2/5, γ/ν = 26/15, ν = 5/6.
  - q = 4: α/ν = 1, γ/ν = 7/4, ν = 2/3.
