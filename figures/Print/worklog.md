# figures/Print worklog

Final figures for print. Folder layout mirrors `figures/` (by coupling distribution, then q). Only
reliable runs are included. Each peak-tracking figure has its fitted-exponent table as a separate PNG
(`<name>_table.png`); the figure itself has only the plot panels.

All commands are run from `Numba_Optimized/` with `/opt/miniconda3/envs/al_group_v2/bin/python`.
No new simulations: every figure is made from saved histograms in `data/`.

Note: `fss_plot_peaks.py` applies the matplotlib style sheet
`/Users/pranav/Library/CloudStorage/OneDrive-Stanford/Personal/mplstylesheets/custom.mplstyle` if it
exists (it is outside the repo). Without it the figures have the same content but default styling.

## Reliability criterion

A run is included if it has more than 100 independent measurements per worker at L = 128 (the
largest L, where the autocorrelation time is longest): n_meas/(2 tau_int,max), with tau_int,max from
`data/ConstantJ/autocorrelation_L128/tau_table.csv`. Computed by `Numba_Optimized/print_selection.py`
(see its docstring). Output (verbatim):

```
$ python print_selection.py ../data/ConstantJ/autocorrelation_L128/tau_table.csv 2:ConstantJ/q2/run2:../data/ConstantJ/q2/run2_Cpeak.csv 3:ConstantJ/q3/run2:../data/ConstantJ/q3/run2_Cpeak.csv 4:ConstantJ/q4/run2:../data/ConstantJ/q4/run2_Cpeak.csv 4:ConstantJ/q4/run3:../data/ConstantJ/q4/run3_Cpeak.csv
tau table: ../data/ConstantJ/autocorrelation_L128/tau_table.csv
criterion: independent measurements per worker at L = 128 > 100
 q  run                                   n_meas  meas_steps  tau_int_E(L=128)  N_eff_1e4  independent/worker  included
 2  ConstantJ/q2/run2                      10000           1              3.33     1337.0              1337.0  yes
 3  ConstantJ/q3/run2                      10000           1             23.87      173.2               173.2  yes
 4  ConstantJ/q4/run2                      10000           1            124.47       32.2                32.2  no
 4  ConstantJ/q4/run3                     100000           5            124.47       32.2               322.5  yes
```

The chi- and D-peak runs of each included run have the same n_therm, n_meas and meas_steps as its
C-peak run (CSV headers). Excluded: `ConstantJ/q4/run2`. Not included as print figures (by choice,
not by the cut): `figures/UniformJ/q2/q2_compare_biased_vs_fixed.png` (shows the biased pre-fix
data by design) and `figures/UniformJ/q2/q2_peak_shift.png` (older fixed-beta analysis; the
peak-tracking figure has its own peak-shift panel).

## Uniform J (J = 1), peak-tracking FSS

Made by `Numba_Optimized/fss_plot_peaks.py` with the `table=` option (same analysis as
`fss_histogram_analysis.py`: each peak from its own run, edge-flagged workers dropped, error bars
std/sqrt(unflagged workers); Lmin = 32 for q > 2, no cut for q = 2). 8 workers per L.

| figure (in `figures/Print/UniformJ/`) | raw data (in `data/ConstantJ/`) | sweeps |
|---|---|---|
| `q2/q2_peak_tracking_fss.png`, `q2/q2_peak_tracking_fss_table.png` | `q2/run2_Cpeak_histograms.npz`, `q2/run2_chipeak_histograms.npz`, `q2/run2_Dpeak_histograms.npz` (run records: `q2/run2_{C,chi,D}peak.csv`) | n_meas = 1e4, meas_steps = 1 |
| `q3/q3_peak_tracking_fss.png`, `q3/q3_peak_tracking_fss_table.png` | `q3/run2_Cpeak_histograms.npz`, `q3/run2_chipeak_histograms.npz`, `q3/run2_Dpeak_histograms.npz` (run records: `q3/run2_{C,chi,D}peak.csv`) | n_meas = 1e4, meas_steps = 1 |
| `q4/q4_run3_peak_tracking_fss.png`, `q4/q4_run3_peak_tracking_fss_table.png` | `q4/run3_Cpeak_histograms.npz`, `q4/run3_chipeak_histograms.npz`, `q4/run3_Dpeak_histograms.npz` (run records: `q4/run3_{C,chi,D}peak.csv`) | n_meas = 1e5, meas_steps = 5 |

Commands:

```
python fss_plot_peaks.py 2 ../figures/Print/UniformJ/q2/q2_peak_tracking_fss.png C=../data/ConstantJ/q2/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q2/run2_chipeak_histograms.npz D=../data/ConstantJ/q2/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q2/q2_peak_tracking_fss_table.png
python fss_plot_peaks.py 3 ../figures/Print/UniformJ/q3/q3_peak_tracking_fss.png C=../data/ConstantJ/q3/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q3/run2_chipeak_histograms.npz D=../data/ConstantJ/q3/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q3/q3_peak_tracking_fss_table.png
python fss_plot_peaks.py 4 ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss.png C=../data/ConstantJ/q4/run3_Cpeak_histograms.npz chi=../data/ConstantJ/q4/run3_chipeak_histograms.npz D=../data/ConstantJ/q4/run3_Dpeak_histograms.npz table=../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_table.png
```

Provenance check: the same command without `table=`, written to the scratchpad, reproduces the
earlier figures pixel for pixel, so those figures came from exactly these inputs (the main worklog
did not record the inputs of `figures/UniformJ/q3/q3_peak_tracking_fss.png`). Output (verbatim):

```
q2_run2 (regenerated, no table= option) vs ../figures/UniformJ/q2/q2_peak_tracking_fss_v2.png: pixel-identical
q3_run2 (regenerated, no table= option) vs ../figures/UniformJ/q3/q3_peak_tracking_fss.png: pixel-identical
q4_run3 (regenerated, no table= option) vs ../figures/UniformJ/q4/q4_run3_peak_tracking_fss.png: pixel-identical
```

### q = 2 heat-capacity panel on semi-log axes (`_v2`)

`fss_plot_peaks.py` now draws the q = 2 heat-capacity panel with a linear c axis (log L axis), so
the fit c = a + b ln L and the exact Onsager slope are straight lines; on the earlier log-log axes
they curved. Only that panel changed; the fits, the other panels and q > 2 are unchanged (the
`_v2_table.png` is pixel-identical to `q2_peak_tracking_fss_table.png`). Since this change, the
default output for q = 2 no longer reproduces `figures/UniformJ/q2/q2_peak_tracking_fss_v2.png`
pixel for pixel (the provenance check above was run before it). Use the `_v2` files for q = 2.

| figure (in `figures/Print/UniformJ/`) | raw data (in `data/ConstantJ/`) | sweeps |
|---|---|---|
| `q2/q2_peak_tracking_fss_v2.png`, `q2/q2_peak_tracking_fss_v2_table.png` | `q2/run2_Cpeak_histograms.npz`, `q2/run2_chipeak_histograms.npz`, `q2/run2_Dpeak_histograms.npz` | n_meas = 1e4, meas_steps = 1 |

```
python fss_plot_peaks.py 2 ../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v2.png C=../data/ConstantJ/q2/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q2/run2_chipeak_histograms.npz D=../data/ConstantJ/q2/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v2_table.png
```

### Print format: SVG plots, ± errors in tables (`_v3`)

New rules for Print figures (also in CLAUDE.md): plots are saved as SVG (tables are the only
exception, PNG), and table errors are written as value ± fit standard error. `fss_plot_peaks.py`
now formats table cells as `x ± err` (3 d.p. for exponents, 5 d.p. for T_c; previously errors in
the last digits) and writes the figure in the format given by the extension of out_png. Same fits
and panels as `_v2` (q = 2 heat capacity on semi-log axes). Use the `_v3` files.

| figure (in `figures/Print/UniformJ/`) | raw data (in `data/ConstantJ/`) | sweeps |
|---|---|---|
| `q2/q2_peak_tracking_fss_v3.svg`, `q2/q2_peak_tracking_fss_v3_table.png` | `q2/run2_Cpeak_histograms.npz`, `q2/run2_chipeak_histograms.npz`, `q2/run2_Dpeak_histograms.npz` | n_meas = 1e4, meas_steps = 1 |
| `q3/q3_peak_tracking_fss_v3.svg`, `q3/q3_peak_tracking_fss_v3_table.png` | `q3/run2_Cpeak_histograms.npz`, `q3/run2_chipeak_histograms.npz`, `q3/run2_Dpeak_histograms.npz` | n_meas = 1e4, meas_steps = 1 |
| `q4/q4_run3_peak_tracking_fss_v3.svg`, `q4/q4_run3_peak_tracking_fss_v3_table.png` | `q4/run3_Cpeak_histograms.npz`, `q4/run3_chipeak_histograms.npz`, `q4/run3_Dpeak_histograms.npz` | n_meas = 1e5, meas_steps = 5 |

```
python fss_plot_peaks.py 2 ../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v3.svg C=../data/ConstantJ/q2/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q2/run2_chipeak_histograms.npz D=../data/ConstantJ/q2/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v3_table.png
python fss_plot_peaks.py 3 ../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v3.svg C=../data/ConstantJ/q3/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q3/run2_chipeak_histograms.npz D=../data/ConstantJ/q3/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v3_table.png
python fss_plot_peaks.py 4 ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v3.svg C=../data/ConstantJ/q4/run3_Cpeak_histograms.npz chi=../data/ConstantJ/q4/run3_chipeak_histograms.npz D=../data/ConstantJ/q4/run3_Dpeak_histograms.npz table=../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v3_table.png
```

## Bimodal J (J1 = 1, J2 = r), peak-tracking FSS

### Selection

Same cut as for uniform J, per realization (one worker per realization): independent measurements
at L = 128 = n_meas/(2 tau_int,max), with tau_int,max the largest tau_int over the 9 realizations of
the run's L = 128 autocorrelation check (`data/BimodalJ/autocorrelation_L128/`, from
`random_autocorrelation.py`) and over E and m^2. For q = 5, 6 the 1e5-sweep autocorrelation runs are
used (they resolve the long tau better than the 1e4 ones). Output (verbatim):

```
$ python print_selection.py ../data/ConstantJ/autocorrelation_L128/tau_table.csv 3:BimodalJ/q3_r2:../data/BimodalJ/q3_r2/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q3_r2_m1e4.npz 3:BimodalJ/q3_r2_n45:../data/BimodalJ/q3_r2_n45/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q3_r2_m1e4.npz 3:BimodalJ/q3_r2_n27_m1e5:../data/BimodalJ/q3_r2_n27_m1e5/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q3_r2_m1e4.npz 3:BimodalJ/q3_r5_n45:../data/BimodalJ/q3_r5_n45/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q3_r5_m1e4.npz 5:BimodalJ/q5_r2_n45:../data/BimodalJ/q5_r2_n45/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q5_r2_m1e5.npz 5:BimodalJ/q5_r2_n27_m1e5:../data/BimodalJ/q5_r2_n27_m1e5/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q5_r2_m1e5.npz 5:BimodalJ/q5_r5_n45:../data/BimodalJ/q5_r5_n45/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q5_r5_m1e5.npz 5:BimodalJ/q5_r5_n18_m1e5:../data/BimodalJ/q5_r5_n18_m1e5/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q5_r5_m1e5.npz 5:BimodalJ/q5_r5_n27_m1e5:../data/BimodalJ/q5_r5_n27_m1e5/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q5_r5_m1e5.npz 6:BimodalJ/q6_r2_n27_m1e5:../data/BimodalJ/q6_r2_n27_m1e5/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q6_r2_m1e5.npz 6:BimodalJ/q6_r5_n18_m1e5:../data/BimodalJ/q6_r5_n18_m1e5/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q6_r5_m1e5.npz 6:BimodalJ/q6_r5_n27_m1e5:../data/BimodalJ/q6_r5_n27_m1e5/Cpeak.csv:../data/BimodalJ/autocorrelation_L128/q6_r5_m1e5.npz
tau table: ../data/ConstantJ/autocorrelation_L128/tau_table.csv
criterion: independent measurements per worker at L = 128 > 100
 q  run                                   n_meas  meas_steps  tau_int,max(L=128)  independent/worker  included  tau source
 3  BimodalJ/q3_r2                         10000           1               24.30               205.7  yes       ../data/BimodalJ/autocorrelation_L128/q3_r2_m1e4.npz
 3  BimodalJ/q3_r2_n45                     10000           1               24.30               205.7  yes       ../data/BimodalJ/autocorrelation_L128/q3_r2_m1e4.npz
 3  BimodalJ/q3_r2_n27_m1e5               100000           5               24.30              2057.4  yes       ../data/BimodalJ/autocorrelation_L128/q3_r2_m1e4.npz
 3  BimodalJ/q3_r5_n45                     10000           1               13.57               368.5  yes       ../data/BimodalJ/autocorrelation_L128/q3_r5_m1e4.npz
 5  BimodalJ/q5_r2_n45                     10000           1              282.41                17.7  no        ../data/BimodalJ/autocorrelation_L128/q5_r2_m1e5.npz
 5  BimodalJ/q5_r2_n27_m1e5               100000           5              282.41               177.0  yes       ../data/BimodalJ/autocorrelation_L128/q5_r2_m1e5.npz
 5  BimodalJ/q5_r5_n45                     10000           1               37.92               131.9  yes       ../data/BimodalJ/autocorrelation_L128/q5_r5_m1e5.npz
 5  BimodalJ/q5_r5_n18_m1e5               100000           5               37.92              1318.5  yes       ../data/BimodalJ/autocorrelation_L128/q5_r5_m1e5.npz
 5  BimodalJ/q5_r5_n27_m1e5               100000           5               37.92              1318.5  yes       ../data/BimodalJ/autocorrelation_L128/q5_r5_m1e5.npz
 6  BimodalJ/q6_r2_n27_m1e5               100000           5             1019.19                49.1  no        ../data/BimodalJ/autocorrelation_L128/q6_r2_m1e5.npz
 6  BimodalJ/q6_r5_n18_m1e5               100000           5               78.13               640.0  yes       ../data/BimodalJ/autocorrelation_L128/q6_r5_m1e5.npz
 6  BimodalJ/q6_r5_n27_m1e5               100000           5               78.13               640.0  yes       ../data/BimodalJ/autocorrelation_L128/q6_r5_m1e5.npz
```

Choices (user decisions, 2026-11-28):
- **Excluded, no L = 128 autocorrelation data** (the cut cannot be applied): `q2_r2`, `q2_r2_n45`,
  `q2_r5`, `q2_r5_n45`, `q8_r2_n20_m1e5`.
- **Excluded by the cut:** `q5_r2_n45`, `q6_r2_n27_m1e5`.
- **Included:** the best passing run per (q, r): the 45-realization C/chi/D run where it passes
  (`q3_r2_n45`, `q3_r5_n45`, `q5_r5_n45`), otherwise the largest 1e5-sweep C-peak run
  (`q5_r2_n27_m1e5`, `q6_r5_n27_m1e5`). Also the 1e5-sweep C-peak runs where a passing n45 run
  exists (`q3_r2_n27_m1e5`, `q5_r5_n27_m1e5`), as a check at 10x the sweeps.
- **Left out as superseded** (they pass the cut): `q3_r2` (15 realizations), `q5_r5_n18_m1e5`,
  `q6_r5_n18_m1e5` (18 realizations; the n27 runs contain the same 18 couplings plus 9 more).

### Figures

Made by `Numba_Optimized/random_plot_peaks.py` with `table=` (average of realization peaks, error
bars std/sqrt(n) over realizations, edge-flagged peaks dropped; Lmin = 32). Inputs are the
`*_summary.csv` files that `random_fss_analysis.py` wrote from the run's `*_histograms.npz`; both
are listed. Plots are SVG, tables PNG; table errors are value ± fit standard error.

| figure (in `figures/Print/bimodal/`) | raw data (in `data/BimodalJ/`) | realizations, sweeps |
|---|---|---|
| `q3/bimodal_q3_r2_n45_peak_tracking_fss.svg`, `..._table.png` | `q3_r2_n45/{C,chi,D}peak_summary.csv` from `q3_r2_n45/{C,chi,D}peak_histograms.npz` | 45, n_meas = 1e4, meas_steps = 1 |
| `q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss.svg`, `..._table.png` | `q3_r2_n27_m1e5/Cpeak_summary.csv` from `q3_r2_n27_m1e5/Cpeak_histograms.npz` | 27, n_meas = 1e5, meas_steps = 5 |
| `q3/bimodal_q3_r5_n45_peak_tracking_fss.svg`, `..._table.png` | `q3_r5_n45/{C,chi,D}peak_summary.csv` from `q3_r5_n45/{C,chi,D}peak_histograms.npz` | 45, n_meas = 1e4, meas_steps = 1 |
| `q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss.svg`, `..._table.png` | `q5_r2_n27_m1e5/Cpeak_summary.csv` from `q5_r2_n27_m1e5/Cpeak_histograms.npz` | 27, n_meas = 1e5, meas_steps = 5 |
| `q5/bimodal_q5_r5_n45_peak_tracking_fss.svg`, `..._table.png` | `q5_r5_n45/{C,chi,D}peak_summary.csv` from `q5_r5_n45/{C,chi,D}peak_histograms.npz` | 45, n_meas = 1e4, meas_steps = 1 |
| `q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss.svg`, `..._table.png` | `q5_r5_n27_m1e5/Cpeak_summary.csv` from `q5_r5_n27_m1e5/Cpeak_histograms.npz` | 27, n_meas = 1e5, meas_steps = 5 |
| `q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss.svg`, `..._table.png` | `q6_r5_n27_m1e5/Cpeak_summary.csv` from `q6_r5_n27_m1e5/Cpeak_histograms.npz` | 27, n_meas = 1e5, meas_steps = 5 |

The C-peak-only figures have no chi or D series; their peak shift uses 1/nu from D at the C peak.

Commands:

```
python random_plot_peaks.py 3 1 2 ../figures/Print/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss.svg C=../data/BimodalJ/q3_r2_n45/Cpeak_summary.csv chi=../data/BimodalJ/q3_r2_n45/chipeak_summary.csv D=../data/BimodalJ/q3_r2_n45/Dpeak_summary.csv table=../figures/Print/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss_table.png
python random_plot_peaks.py 3 1 2 ../figures/Print/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss.svg C=../data/BimodalJ/q3_r2_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss_table.png
python random_plot_peaks.py 3 1 5 ../figures/Print/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss.svg C=../data/BimodalJ/q3_r5_n45/Cpeak_summary.csv chi=../data/BimodalJ/q3_r5_n45/chipeak_summary.csv D=../data/BimodalJ/q3_r5_n45/Dpeak_summary.csv table=../figures/Print/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss_table.png
python random_plot_peaks.py 5 1 2 ../figures/Print/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss.svg C=../data/BimodalJ/q5_r2_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss_table.png
python random_plot_peaks.py 5 1 5 ../figures/Print/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss.svg C=../data/BimodalJ/q5_r5_n45/Cpeak_summary.csv chi=../data/BimodalJ/q5_r5_n45/chipeak_summary.csv D=../data/BimodalJ/q5_r5_n45/Dpeak_summary.csv table=../figures/Print/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss_table.png
python random_plot_peaks.py 5 1 5 ../figures/Print/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss.svg C=../data/BimodalJ/q5_r5_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss_table.png
python random_plot_peaks.py 6 1 5 ../figures/Print/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss.svg C=../data/BimodalJ/q6_r5_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss_table.png
```

Provenance check: the same commands without `table=`, run before the Print changes to
`random_plot_peaks.py` and written to the scratchpad as PNG, against the earlier figures in
`figures/bimodal/`. Output (verbatim):

```
q3_r2_n45 vs figures/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss.png: DIFFERENT (0.1056% of pixels)
q3_r2_n27_m1e5 vs figures/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss.png: pixel-identical
q3_r5_n45 vs figures/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss.png: pixel-identical
q5_r2_n27_m1e5 vs figures/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss.png: pixel-identical
q5_r5_n45 vs figures/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss.png: pixel-identical
q5_r5_n27_m1e5 vs figures/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss.png: pixel-identical
q6_r5_n27_m1e5 vs figures/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss.png: pixel-identical
```

The one difference is the peak-shift panel title only: ", 1/nu from D peak" was added to the script
(`c350268`) after `bimodal_q3_r2_n45_peak_tracking_fss.png` was committed (`8fffa18`); data, fits
and every other element match. Since the Print changes, the script's default output also differs
in the in-figure table (value ± error instead of errors in the last digits); the plot panels are
unchanged.

### Exception: `q6_r2_n27_m1e5` (included although it fails the cut)

User decision (2026-11-28), one time only: `q6_r2_n27_m1e5` is included in Print although it fails
the reliability cut (49.1 independent measurements per realization at L = 128, from the selection
output above; tau_int,max = 1019 sweeps). Treat its exponents with that in mind; the cut is
unchanged for every other run.

| figure (in `figures/Print/bimodal/`) | raw data (in `data/BimodalJ/`) | realizations, sweeps |
|---|---|---|
| `q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss.svg`, `..._table.png` | `q6_r2_n27_m1e5/Cpeak_summary.csv` from `q6_r2_n27_m1e5/Cpeak_histograms.npz` | 27, n_meas = 1e5, meas_steps = 5 |

```
python random_plot_peaks.py 6 1 2 ../figures/Print/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss.svg C=../data/BimodalJ/q6_r2_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss_table.png
```

Provenance check, with `random_plot_peaks.py` as it was before the Print changes (commit
`17c50f3`, run from the scratchpad with `PYTHONPATH=Numba_Optimized`). Output (verbatim):

```
q6_r2_n27_m1e5 (random_plot_peaks.py before the Print changes, no table=) vs figures/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss.png: pixel-identical
```

## Uniform J, q = 2: panel labels (`_v4`)

New rule for all figures (also in CLAUDE.md): plot panels are labelled (a), (b), … in reading
order. `fss_plot_peaks.py` now labels its five plot panels (a) heat capacity, (b) susceptibility,
(c) order parameter, (d) log-derivative, (e) peak shift. Same data, fits and table as `_v3`. Use the
`_v4` files for q = 2.

| figure (in `figures/Print/UniformJ/`) | raw data (in `data/ConstantJ/`) | sweeps |
|---|---|---|
| `q2/q2_peak_tracking_fss_v4.svg`, `q2/q2_peak_tracking_fss_v4_table.png` | `q2/run2_Cpeak_histograms.npz`, `q2/run2_chipeak_histograms.npz`, `q2/run2_Dpeak_histograms.npz` | n_meas = 1e4, meas_steps = 1 |

```
python fss_plot_peaks.py 2 ../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v4.svg C=../data/ConstantJ/q2/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q2/run2_chipeak_histograms.npz D=../data/ConstantJ/q2/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v4_table.png
```

## Uniform J, q = 2: more space between rows (`_v5`)

`fss_plot_peaks.py` now lays out the figure with extra vertical padding between the two rows
(`tight_layout(h_pad = 3.0)`), so the second-row panel labels clear the first row's x-axis labels.
Same data, fits, labels and table as `_v4` (which was never adopted). Use the `_v5` files for q = 2.

| figure (in `figures/Print/UniformJ/`) | raw data (in `data/ConstantJ/`) | sweeps |
|---|---|---|
| `q2/q2_peak_tracking_fss_v5.svg`, `q2/q2_peak_tracking_fss_v5_table.png` | `q2/run2_Cpeak_histograms.npz`, `q2/run2_chipeak_histograms.npz`, `q2/run2_Dpeak_histograms.npz` | n_meas = 1e4, meas_steps = 1 |

```
python fss_plot_peaks.py 2 ../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v5.svg C=../data/ConstantJ/q2/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q2/run2_chipeak_histograms.npz D=../data/ConstantJ/q2/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q2/q2_peak_tracking_fss_v5_table.png
```

## Current Print set: panel labels on every figure (2026-11-29)

All earlier Print versions were moved by the user to `figures/Print/old/`, which is gitignored
(local only; they remain in git history). The entries above that name those files describe
superseded versions. The current set follows every Print rule, including the panel-label rule
(plot panels (a)-(e), with extra padding between rows): `random_plot_peaks.py` now labels its
panels and pads the rows the same way as `fss_plot_peaks.py`. Data, selection, fits and tables are
unchanged from the previous versions of each figure.

| figure | raw data |
|---|---|
| `UniformJ/q2/q2_peak_tracking_fss_v5.svg` + `_v5_table.png` | `data/ConstantJ/q2/run2_{C,chi,D}peak_histograms.npz` (logged above) |
| `UniformJ/q3/q3_peak_tracking_fss_v4.svg` + `_v4_table.png` | `data/ConstantJ/q3/run2_{C,chi,D}peak_histograms.npz` |
| `UniformJ/q4/q4_run3_peak_tracking_fss_v4.svg` + `_v4_table.png` | `data/ConstantJ/q4/run3_{C,chi,D}peak_histograms.npz` |
| `bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q3_r2_n45/{C,chi,D}peak_summary.csv` |
| `bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q3_r2_n27_m1e5/Cpeak_summary.csv` |
| `bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q3_r5_n45/{C,chi,D}peak_summary.csv` |
| `bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q5_r2_n27_m1e5/Cpeak_summary.csv` |
| `bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q5_r5_n45/{C,chi,D}peak_summary.csv` |
| `bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q5_r5_n27_m1e5/Cpeak_summary.csv` |
| `bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q6_r2_n27_m1e5/Cpeak_summary.csv` (one-time exception, see above) |
| `bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss_v2.svg` + `_v2_table.png` | `data/BimodalJ/q6_r5_n27_m1e5/Cpeak_summary.csv` |

The bimodal summaries were written by `random_fss_analysis.py` from the matching
`*_histograms.npz` in the same folders. Commands and output (verbatim, run from `Numba_Optimized/`):

```
python fss_plot_peaks.py 3 ../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v4.svg C=../data/ConstantJ/q3/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q3/run2_chipeak_histograms.npz D=../data/ConstantJ/q3/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v4_table.png
saved ../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v4.svg
saved ../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v4_table.png
python fss_plot_peaks.py 4 ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v4.svg C=../data/ConstantJ/q4/run3_Cpeak_histograms.npz chi=../data/ConstantJ/q4/run3_chipeak_histograms.npz D=../data/ConstantJ/q4/run3_Dpeak_histograms.npz table=../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v4_table.png
saved ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v4.svg
saved ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v4_table.png
python random_plot_peaks.py 3 1 2 ../figures/Print/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss_v2.svg C=../data/BimodalJ/q3_r2_n45/Cpeak_summary.csv chi=../data/BimodalJ/q3_r2_n45/chipeak_summary.csv D=../data/BimodalJ/q3_r2_n45/Dpeak_summary.csv table=../figures/Print/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss_v2_table.png
saved ../figures/Print/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss_v2.svg
saved ../figures/Print/bimodal/q3/bimodal_q3_r2_n45_peak_tracking_fss_v2_table.png
python random_plot_peaks.py 3 1 2 ../figures/Print/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss_v2.svg C=../data/BimodalJ/q3_r2_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss_v2_table.png
saved ../figures/Print/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss_v2.svg
saved ../figures/Print/bimodal/q3/bimodal_q3_r2_n27_m1e5_Cpeak_fss_v2_table.png
python random_plot_peaks.py 3 1 5 ../figures/Print/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss_v2.svg C=../data/BimodalJ/q3_r5_n45/Cpeak_summary.csv chi=../data/BimodalJ/q3_r5_n45/chipeak_summary.csv D=../data/BimodalJ/q3_r5_n45/Dpeak_summary.csv table=../figures/Print/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss_v2_table.png
saved ../figures/Print/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss_v2.svg
saved ../figures/Print/bimodal/q3/bimodal_q3_r5_n45_peak_tracking_fss_v2_table.png
python random_plot_peaks.py 5 1 2 ../figures/Print/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss_v2.svg C=../data/BimodalJ/q5_r2_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss_v2_table.png
saved ../figures/Print/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss_v2.svg
saved ../figures/Print/bimodal/q5/bimodal_q5_r2_n27_m1e5_Cpeak_fss_v2_table.png
python random_plot_peaks.py 5 1 5 ../figures/Print/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss_v2.svg C=../data/BimodalJ/q5_r5_n45/Cpeak_summary.csv chi=../data/BimodalJ/q5_r5_n45/chipeak_summary.csv D=../data/BimodalJ/q5_r5_n45/Dpeak_summary.csv table=../figures/Print/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss_v2_table.png
saved ../figures/Print/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss_v2.svg
saved ../figures/Print/bimodal/q5/bimodal_q5_r5_n45_peak_tracking_fss_v2_table.png
python random_plot_peaks.py 5 1 5 ../figures/Print/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss_v2.svg C=../data/BimodalJ/q5_r5_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss_v2_table.png
saved ../figures/Print/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss_v2.svg
saved ../figures/Print/bimodal/q5/bimodal_q5_r5_n27_m1e5_Cpeak_fss_v2_table.png
python random_plot_peaks.py 6 1 2 ../figures/Print/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss_v2.svg C=../data/BimodalJ/q6_r2_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss_v2_table.png
saved ../figures/Print/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss_v2.svg
saved ../figures/Print/bimodal/q6/bimodal_q6_r2_n27_m1e5_Cpeak_fss_v2_table.png
python random_plot_peaks.py 6 1 5 ../figures/Print/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss_v2.svg C=../data/BimodalJ/q6_r5_n27_m1e5/Cpeak_summary.csv table=../figures/Print/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss_v2_table.png
saved ../figures/Print/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss_v2.svg
saved ../figures/Print/bimodal/q6/bimodal_q6_r5_n27_m1e5_Cpeak_fss_v2_table.png
```

## Uniform J, q = 3: no power-law-plus-background fit (`_v5`)

User decision (2026-11-29): the q = 3 heat-capacity panel and table leave out the three-parameter
fit A L^(alpha/nu) + B (dotted line, "alpha/nu (+B)" row). With five sizes and three strongly
correlated parameters its alpha/nu error is about ±0.12-0.14, too loose to be informative. New
option `background=off` in `fss_plot_peaks.py` (default `on`, so other figures are unchanged). The
two-parameter fit c ~ L^(alpha/nu) over L >= 32 and every other panel and row are as in `_v4`.
Use the `_v5` files for q = 3.

| figure (in `figures/Print/UniformJ/`) | raw data (in `data/ConstantJ/`) | sweeps |
|---|---|---|
| `q3/q3_peak_tracking_fss_v5.svg`, `q3/q3_peak_tracking_fss_v5_table.png` | `q3/run2_Cpeak_histograms.npz`, `q3/run2_chipeak_histograms.npz`, `q3/run2_Dpeak_histograms.npz` | n_meas = 1e4, meas_steps = 1 |

Command and output (verbatim, run from `Numba_Optimized/`):

```
python fss_plot_peaks.py 3 ../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v5.svg C=../data/ConstantJ/q3/run2_Cpeak_histograms.npz chi=../data/ConstantJ/q3/run2_chipeak_histograms.npz D=../data/ConstantJ/q3/run2_Dpeak_histograms.npz table=../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v5_table.png background=off
saved ../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v5.svg
saved ../figures/Print/UniformJ/q3/q3_peak_tracking_fss_v5_table.png
```

## Uniform J, q = 4 (run 3): no power-law-plus-background fit (`_v5`)

User decision (2026-11-29), as for q = 3: the heat-capacity panel and table leave out the
three-parameter fit A L^(alpha/nu) + B (`background=off`). Every other panel and row is as in `_v4`.
No workers were edge-flagged in the three run-3 peak runs. Use the `_v5` files for q = 4.

| figure (in `figures/Print/UniformJ/`) | raw data (in `data/ConstantJ/`) | sweeps |
|---|---|---|
| `q4/q4_run3_peak_tracking_fss_v5.svg`, `q4/q4_run3_peak_tracking_fss_v5_table.png` | `q4/run3_Cpeak_histograms.npz`, `q4/run3_chipeak_histograms.npz`, `q4/run3_Dpeak_histograms.npz` | n_meas = 1e5, meas_steps = 5 |

Command and output (verbatim, run from `Numba_Optimized/`):

```
python fss_plot_peaks.py 4 ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v5.svg C=../data/ConstantJ/q4/run3_Cpeak_histograms.npz chi=../data/ConstantJ/q4/run3_chipeak_histograms.npz D=../data/ConstantJ/q4/run3_Dpeak_histograms.npz table=../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v5_table.png background=off
saved ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v5.svg
saved ../figures/Print/UniformJ/q4/q4_run3_peak_tracking_fss_v5_table.png
```

## Uniform J, q = 4 (run 3): heat capacity vs log-corrected theory

`UniformJ/q4/q4_run3_C_logcorr.svg`, a single panel (no panel label), made by the new script
`Numba_Optimized/fss_plot_q4_logcorr.py` from `data/ConstantJ/q4/run3_{C,chi,D}peak_histograms.npz`
(n_meas = 1e5, meas_steps = 5; 8 workers per L; no workers edge-flagged). Data and power-law fits
(L >= 32) exactly as in panel (a) of `q4_run3_peak_tracking_fss_v5.svg`. Theory curves (grey) from
Salas & Sokal, J. Stat. Phys. 88, 567 (1997), Eq. (3.23), C ~ L (ln L)^(-3/2) [1 - (3/4) ln ln L/ln L
+ k'/ln L + ...] (universal log power and ln ln L coefficient; k' and the amplitude nonuniversal):
L^1 (dashed), L (ln L)^(-3/2) (dotted), and with the ln ln L term (solid); k'/ln L not included.
Amplitudes anchored at the C-peak value at L = 128. The script also prints each theory curve's
effective log-log slope over the simulated L >= 32. Command and output (verbatim, from
`Numba_Optimized/`):

```
$ python fss_plot_q4_logcorr.py ../figures/Print/UniformJ/q4/q4_run3_C_logcorr.svg C=../data/ConstantJ/q4/run3_Cpeak_histograms.npz chi=../data/ConstantJ/q4/run3_chipeak_histograms.npz D=../data/ConstantJ/q4/run3_Dpeak_histograms.npz
q = 4 heat capacity c = C/L^2; fits over L >= 32
  C peak     fitted alpha/nu = 0.760 +- 0.007
  $\chi$ peak fitted alpha/nu = 0.764 +- 0.009
  D peak     fitted alpha/nu = 0.748 +- 0.006
  theory with 0 log-correction term(s): effective alpha/nu over L >= 32 = 1.000
  theory with 1 log-correction term(s): effective alpha/nu over L >= 32 = 0.634
  theory with 2 log-correction term(s): effective alpha/nu over L >= 32 = 0.658
saved ../figures/Print/UniformJ/q4/q4_run3_C_logcorr.svg
```

## Uniform J, q = 4 (run 3): two-parameter fit of the log-corrected form

`UniformJ/q4/q4_run3_C_logcorr_fit.svg` (single panel), from `fss_plot_q4_logcorr.py ... mode=kfit`
and the same run-3 histograms. Per peak, c = A L (ln L)^(-3/2) [1 - (3/4) ln ln L/ln L + k'/ln L] with
alpha/nu = 1 and the universal pieces fixed (Salas & Sokal 1997, Eq. 3.23) and A, k' free, over all
L including L = 24 (user decision, to keep 3 dof). Weighted linear least squares; errors from the
fit covariance. The script also prints a free power law over the same L (also two parameters) for
comparison. Command and output (verbatim, from `Numba_Optimized/`):

```
$ python fss_plot_q4_logcorr.py ../figures/Print/UniformJ/q4/q4_run3_C_logcorr_fit.svg C=../data/ConstantJ/q4/run3_Cpeak_histograms.npz chi=../data/ConstantJ/q4/run3_chipeak_histograms.npz D=../data/ConstantJ/q4/run3_Dpeak_histograms.npz mode=kfit
q = 4 heat capacity c = C/L^2; fit c = A L (ln L)^(-3/2) [1 - (3/4) ln ln L/ln L + k'/ln L], all L
  C peak     A = 5.5825 +- 0.0849, k' = -0.870 +- 0.025, chi2_red = 0.53 (3 dof)
             for comparison, free power law c ~ L^(alpha/nu) over the same L: alpha/nu = 0.761 +- 0.005, chi2_red = 0.06 (3 dof)
  $\chi$ peak A = 5.3371 +- 0.0988, k' = -0.834 +- 0.035, chi2_red = 1.46 (3 dof)
             for comparison, free power law c ~ L^(alpha/nu) over the same L: alpha/nu = 0.757 +- 0.007, chi2_red = 2.74 (3 dof)
  D peak     A = 4.2914 +- 0.0608, k' = -0.877 +- 0.022, chi2_red = 4.88 (3 dof)
             for comparison, free power law c ~ L^(alpha/nu) over the same L: alpha/nu = 0.760 +- 0.005, chi2_red = 2.75 (3 dof)
saved ../figures/Print/UniformJ/q4/q4_run3_C_logcorr_fit.svg
```

## Truncated-Gaussian and uniform random J, q = 3, peak-tracking FSS

Models (`tools.generate_gaussian_J`, `tools.generate_uniform_J`): Gaussian N(5, sigma^2) truncated to
[1, 9] by redrawing, sigma = 1 or 3; uniform on [1, 9]. Realization modes as in
`gaussian_simulate.py`: `permuted` (one coupling multiset per L, realizations are permutations of it)
or `indep` (independent draws). All runs: L = 24, 32, 64, 96, 128; n_therm = 1000, n_meas = 1e4,
meas_steps = 1; C, chi and D peak runs. Note: `data/UniformJ/` is uniform *random* J; its Print
figures go to `figures/Print/UniformRandomJ/` (mirroring `figures/UniformRandomJ/`), while
`figures/Print/UniformJ/` holds the constant-J figures.

### Selection

Same cut as for bimodal J, from each run's L = 128 autocorrelation npz (`gaussian_autocorrelation.py`
output, 9 realizations). `q3_mu5_s1_n63_indep` has no autocorrelation data of its own; it uses the
sigma = 1 npz of `q3_mu5_s1_n45` (same distribution and beta0; that npz's realizations are
permutations of one base set rather than independent draws). Output (verbatim):

```
$ python print_selection.py ../data/ConstantJ/autocorrelation_L128/tau_table.csv 3:GaussianJ/q3_mu5_s1_n45:../data/GaussianJ/q3_mu5_s1_n45/Cpeak.csv:../data/GaussianJ/q3_mu5_s1_n45/autocorrelation_L128/q3_mu5_s1_beta0.203_m1e4.npz 3:GaussianJ/q3_mu5_s1_n63_indep:../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak.csv:../data/GaussianJ/q3_mu5_s1_n45/autocorrelation_L128/q3_mu5_s1_beta0.203_m1e4.npz 3:GaussianJ/q3_mu5_s3_n63_indep:../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak.csv:../data/GaussianJ/q3_mu5_s3_n63_indep/autocorrelation_L128/q3_mu5_s3_beta0.210_m1e4.npz 3:UniformJ/q3_J1_9_n63_indep:../data/UniformJ/q3_J1_9_n63_indep/Cpeak.csv:../data/UniformJ/q3_J1_9_n63_indep/autocorrelation_L128/q3_uniform_J1_9_beta0.213_m1e4.npz
tau table: ../data/ConstantJ/autocorrelation_L128/tau_table.csv
criterion: independent measurements per worker at L = 128 > 100
 q  run                                   n_meas  meas_steps  tau_int,max(L=128)  independent/worker  included  tau source
 3  GaussianJ/q3_mu5_s1_n45                10000           1               24.27               206.0  yes       ../data/GaussianJ/q3_mu5_s1_n45/autocorrelation_L128/q3_mu5_s1_beta0.203_m1e4.npz
 3  GaussianJ/q3_mu5_s1_n63_indep          10000           1               24.27               206.0  yes       ../data/GaussianJ/q3_mu5_s1_n45/autocorrelation_L128/q3_mu5_s1_beta0.203_m1e4.npz
 3  GaussianJ/q3_mu5_s3_n63_indep          10000           1               16.09               310.7  yes       ../data/GaussianJ/q3_mu5_s3_n63_indep/autocorrelation_L128/q3_mu5_s3_beta0.210_m1e4.npz
 3  UniformJ/q3_J1_9_n63_indep             10000           1               17.09               292.5  yes       ../data/UniformJ/q3_J1_9_n63_indep/autocorrelation_L128/q3_uniform_J1_9_beta0.213_m1e4.npz
```

All four runs pass and are included. `GaussianJ/q3_mu5_s5` has only seed-peak-finding data (no
FSS runs) and is not considered.

### Figures

Made by `Numba_Optimized/gaussian_plot_peaks.py` with `table=` (average of realization peaks,
error bars std/sqrt(n) over realizations, edge-flagged peaks dropped; Lmin = 32). The script was
given the Print options of `random_plot_peaks.py` for this: `table=`, `latex=`, panel labels (a)-(e),
value ± fit standard error, and the five-panel layout. The table has both an Ising and a pure q = 3
reference column; there is no exact T_c (not self-dual). Inputs are the `*_summary.csv` files that
`gaussian_fss_analysis.py` wrote from the run's `*_histograms.npz`.

| figure | raw data | realizations |
|---|---|---|
| `GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss.svg`, `..._table.png` | `data/GaussianJ/q3_mu5_s1_n45/{C,chi,D}peak_summary.csv` from `{C,chi,D}peak_histograms.npz` | 45, permuted |
| `GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss.svg`, `..._table.png` | `data/GaussianJ/q3_mu5_s1_n63_indep/{C,chi,D}peak_summary.csv` from `{C,chi,D}peak_histograms.npz` | 63, independent |
| `GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss.svg`, `..._table.png` | `data/GaussianJ/q3_mu5_s3_n63_indep/{C,chi,D}peak_summary.csv` from `{C,chi,D}peak_histograms.npz` | 63, independent |
| `UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss.svg`, `..._table.png` | `data/UniformJ/q3_J1_9_n63_indep/{C,chi,D}peak_summary.csv` from `{C,chi,D}peak_histograms.npz` | 63, independent |

Commands (from `Numba_Optimized/`; each printed only its "saved" lines):

```
python gaussian_plot_peaks.py 3 5 1 1 9 ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss.svg C=../data/GaussianJ/q3_mu5_s1_n45/Cpeak_summary.csv chi=../data/GaussianJ/q3_mu5_s1_n45/chipeak_summary.csv D=../data/GaussianJ/q3_mu5_s1_n45/Dpeak_summary.csv table=../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss_table.png
python gaussian_plot_peaks.py 3 5 1 1 9 ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss.svg C=../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak_summary.csv chi=../data/GaussianJ/q3_mu5_s1_n63_indep/chipeak_summary.csv D=../data/GaussianJ/q3_mu5_s1_n63_indep/Dpeak_summary.csv table=../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_table.png
python gaussian_plot_peaks.py 3 5 3 1 9 ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss.svg C=../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_summary.csv chi=../data/GaussianJ/q3_mu5_s3_n63_indep/chipeak_summary.csv D=../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_summary.csv table=../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss_table.png
python gaussian_plot_peaks.py 3 - - 1 9 ../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss.svg C=../data/UniformJ/q3_J1_9_n63_indep/Cpeak_summary.csv chi=../data/UniformJ/q3_J1_9_n63_indep/chipeak_summary.csv D=../data/UniformJ/q3_J1_9_n63_indep/Dpeak_summary.csv distribution=uniform table=../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss_table.png
```

Dropped realizations (edge-flagged peaks), from each run's `fits.txt` ("NOTE" lines): none, except
`q3_mu5_s3_n63_indep`, C run, L = 128: 2 dropped (61 of 63 used). Realizations stopped at max_iters
are kept (`q3_mu5_s1_n45`: in all three runs at several L; `q3_mu5_s3_n63_indep`: C run, L = 128, 2;
`q3_J1_9_n63_indep`: C run, L = 128, 1).

Provenance check: the same commands without `table=`, run with the script as committed before the
Print changes (`git show HEAD:Numba_Optimized/gaussian_plot_peaks.py`) and written to the
scratchpad as PNG, against the earlier figures. Output (verbatim):

```
q3_mu5_s1_n63_indep vs ../figures/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_v2.png: pixel-identical
q3_mu5_s3_n63_indep vs ../figures/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss.png: pixel-identical
q3_J1_9_n63_indep vs ../figures/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss.png: pixel-identical
```

### `_v2`: fits only, no reference slopes

User request (2026-11-29): the same four figures without the Ising (grey dashed) and pure q = 3
(red dash-dotted) reference slopes in the plot panels, so the panels show only the data and fits.
New option `references=off` in `gaussian_plot_peaks.py`; the dotted a + b ln L curves in panel (a)
are fits and stay. Same data, selection and dropped realizations as above. The `_v2_table.png`
files are byte-identical to the first-version tables (still with the Ising and pure q = 3 reference
columns). Commands and output (verbatim, from `Numba_Optimized/`; matplotlib's "layout has changed
to tight" warnings omitted):

```
$ python gaussian_plot_peaks.py 3 5 1 1 9 ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss_v2.svg C=../data/GaussianJ/q3_mu5_s1_n45/Cpeak_summary.csv chi=../data/GaussianJ/q3_mu5_s1_n45/chipeak_summary.csv D=../data/GaussianJ/q3_mu5_s1_n45/Dpeak_summary.csv table=../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss_v2_table.png references=off
saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss_v2.svg
saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss_v2_table.png
$ python gaussian_plot_peaks.py 3 5 1 1 9 ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_v2.svg C=../data/GaussianJ/q3_mu5_s1_n63_indep/Cpeak_summary.csv chi=../data/GaussianJ/q3_mu5_s1_n63_indep/chipeak_summary.csv D=../data/GaussianJ/q3_mu5_s1_n63_indep/Dpeak_summary.csv table=../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_v2_table.png references=off
saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_v2.svg
saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_n63_indep_peak_tracking_fss_v2_table.png
$ python gaussian_plot_peaks.py 3 5 3 1 9 ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss_v2.svg C=../data/GaussianJ/q3_mu5_s3_n63_indep/Cpeak_summary.csv chi=../data/GaussianJ/q3_mu5_s3_n63_indep/chipeak_summary.csv D=../data/GaussianJ/q3_mu5_s3_n63_indep/Dpeak_summary.csv table=../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss_v2_table.png references=off
saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss_v2.svg
saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_n63_indep_peak_tracking_fss_v2_table.png
$ python gaussian_plot_peaks.py 3 - - 1 9 ../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss_v2.svg C=../data/UniformJ/q3_J1_9_n63_indep/Cpeak_summary.csv chi=../data/UniformJ/q3_J1_9_n63_indep/chipeak_summary.csv D=../data/UniformJ/q3_J1_9_n63_indep/Dpeak_summary.csv distribution=uniform table=../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss_v2_table.png references=off
saved ../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss_v2.svg
saved ../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_n63_indep_peak_tracking_fss_v2_table.png
```

### `q3_mu5_s1_n45` excluded (2026-11-29)

User decision: `GaussianJ/q3_mu5_s1_n45` is removed from Print although it passes the reliability
cut. It is a permuted-mode run: at each L all 45 realizations are permutations of one base set of
2L^2 couplings, so that set's sample mean and std are common to every realization and are not
averaged out over disorder. Each L therefore carries its own offset of the effective coupling
scale, of random sign and typical size std/(sqrt(2L^2) mean) (shrinking only as 1/L). To first order
T_c is proportional to the mean coupling, so the offsets shift T_peak by amounts comparable to the
finite-size shift between neighbouring L; the C-peak T_peak rises from L = 96 to L = 128, where the
base-set mean goes from below mu to above it. The independent-draw runs (`*_n63_indep`) do not have
this problem (the offsets average as 1/sqrt(n 2L^2)); bimodal runs fix the mean exactly
(`fixed_fraction=True`). Output (verbatim, from `Numba_Optimized/`):

```
$ python gaussian_multiset_offsets.py 5 1 1 9 ../data/GaussianJ/q3_mu5_s1_n45/Cpeak_summary.csv
N(5, 1^2) truncated to [1, 9]: mean = 5.00000, std = 0.99946
T_peak from ../data/GaussianJ/q3_mu5_s1_n45/Cpeak_summary.csv (1/beta_avgpk)
   L   base-set mean J   (mean - mu)/mu   base-set std J   std/(sqrt(2L^2) mean)   T_peak
  24           4.99209         -0.00158           0.9909                 0.00589   4.96666
  32           4.99778         -0.00044           1.0180                 0.00442   4.95346
  64           4.99663         -0.00067           1.0122                 0.00221   4.92882
  96           4.99585         -0.00083           1.0075                 0.00147   4.92427
 128           5.00515         +0.00103           1.0008                 0.00110   4.92866
```

Removed with `git rm` (they remain in the git history, commit `7def143`):
`GaussianJ/q3/gaussian_q3_mu5_s1_n45_peak_tracking_fss.svg`, `..._table.png`,
`..._v2.svg`, `..._v2_table.png`. The run's data in `data/GaussianJ/q3_mu5_s1_n45/` and its earlier
figures outside Print are unchanged. The Print set for q = 3 Gaussian J is now `q3_mu5_s1_n63_indep`
and `q3_mu5_s3_n63_indep` (both versions).

## Seed-β scans, q = 3 Gaussian and uniform random J

User request (2026-11-29). These are the scans that chose the seed β of the peak runs: direct Wolff
MC (`gaussian_seed_scan.py`, no histograms) of c = C/L^2 on **one disorder realization (realization
0) at L = 96**, 27 evenly spaced β per scan; no disorder average of any kind. Coarse grid
β0 (1 ∓ 0.1) at n_meas = 1e4, then a fine grid β_max (1 ∓ 0.01) at n_meas = 1e4 and 1e5; quadratic
fits of c(β) near the grid maximum (`gaussian_seed_peak.py`). Realization 0 is the base coupling
set, identical to realization 0 of the independent-draw peak runs.

**Exception to the reliability cut:** the cut is defined for histogram peak runs at L = 128; these
L = 96 direct scans have no autocorrelation data of their own, so it cannot be applied. Included at
the user's request. `q3_mu5_s5` has only the coarse scan (no peak runs followed); it is included too.

Figures: `gaussian_seed_peak.py ... style=print` (new option: title naming model, realization and L
from the scan header; panel titles with each scan's β grid and n_meas instead of the file name;
panel labels (a)-(c) when there is more than one panel; title wrapped to the figure width). Half-widths
as in the original commands (`data/worklog.md`); the first one listed is the drawn fit. For each
figure the printed output (scan headers, grid maxima, fits) is identical, apart from the `==` path
lines and the `saved` line, to the run's `seed_peak_finding/seed_peak.txt` (checked with `diff`).
The first `gaussian_q3_mu5_s5_seed_scan_L96.svg` had its one-panel title cut off at both edges; it
was deleted (untracked, never committed) and regenerated after the title wrap was added; the
three-panel titles are short enough not to wrap, so those figures are unchanged by it.

| figure (in `figures/Print/`) | raw data | scans |
|---|---|---|
| `GaussianJ/q3/gaussian_q3_mu5_s1_seed_scan_L96.svg` | `data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_{coarse_m1e4,fine_m1e4,fine_m1e5}.csv` | 3 |
| `GaussianJ/q3/gaussian_q3_mu5_s3_seed_scan_L96.svg` | `data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_{coarse_m1e4,fine_m1e4,fine_m1e5}.csv` | 3 |
| `GaussianJ/q3/gaussian_q3_mu5_s5_seed_scan_L96.svg` | `data/GaussianJ/q3_mu5_s5/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv` | 1 |
| `UniformRandomJ/q3/uniform_q3_J1_9_seed_scan_L96.svg` | `data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_{coarse_m1e4,fine_m1e4,fine_m1e5}.csv` | 3 |

The σ = 1 scans sit in the excluded `q3_mu5_s1_n45` folder, but they are on realization 0 only and
gave the seed β = 0.203 of `q3_mu5_s1_n63_indep`; the shared-multiset problem of that run does not
apply to a single-realization scan.

Commands and output (verbatim, from `Numba_Optimized/`):

```
$ python gaussian_seed_peak.py ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_seed_scan_L96.svg ../data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv ../data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_fine_m1e4.csv ../data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_fine_m1e5.csv style=print
== ../data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv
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

== ../data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_fine_m1e4.csv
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

== ../data/GaussianJ/q3_mu5_s1_n45/seed_peak_finding/seed_scan_L96_fine_m1e5.csv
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

saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s1_seed_scan_L96.svg
```

```
$ python gaussian_seed_peak.py ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_seed_scan_L96.svg ../data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv ../data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e4.csv ../data/GaussianJ/q3_mu5_s3_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e5.csv half_widths=0.001,0.0008,0.0012,0.0015,0.002 style=print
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

saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s3_seed_scan_L96.svg
```

```
$ python gaussian_seed_peak.py ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s5_seed_scan_L96.svg ../data/GaussianJ/q3_mu5_s5/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv style=print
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

saved ../figures/Print/GaussianJ/q3/gaussian_q3_mu5_s5_seed_scan_L96.svg
```

```
$ python gaussian_seed_peak.py ../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_seed_scan_L96.svg ../data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_coarse_m1e4.csv ../data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e4.csv ../data/UniformJ/q3_J1_9_n63_indep/seed_peak_finding/seed_scan_L96_fine_m1e5.csv half_widths=0.001,0.0008,0.0012,0.0015,0.002 style=print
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

saved ../figures/Print/UniformRandomJ/q3/uniform_q3_J1_9_seed_scan_L96.svg
```

