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
