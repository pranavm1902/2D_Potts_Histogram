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
