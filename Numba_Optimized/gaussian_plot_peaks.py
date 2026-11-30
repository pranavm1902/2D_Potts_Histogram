import os
import sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from fss_plot_peaks import series, exact_color, power_fit, shift_fit
from fss_analysis import fit
from tools import parse_distribution_args

'''
Figure of the disorder-averaged peak-tracking fits for the truncated-Gaussian random-bond Potts
model, from the summary CSVs written by gaussian_fss_analysis.py (one per peak run: C, chi, D).
A copy of random_plot_peaks.py with these changes: no exact T_c (not self-dual), so the peak-shift
panel shows only the fits; reference slopes and table columns for both the 2D Ising class (grey
dashed) and the pure q-state Potts model (q = 2, 3, 4; red dash-dotted); title from mu, sigma,
J_min, J_max.

scheme selects the disorder average: "avgpk" (average of each realization's own peak, the
default) or "pkavg" (peak of the realization-averaged curves).

Panels (one series per peak, all observables at that peak's beta(L)):
    c = C/L^2 vs ln L : for q = 2, a + b ln L per peak (alpha = 0);
                        for q > 2, a power law L^(alpha/nu) (solid) and a + b ln L (dotted),
                        both over L >= Lmin
    L^2 chi, <m^2>, D : power laws over L >= Lmin, with the 2D Ising slope for reference (grey)
    T_peak vs L^(-1/nu): T_c + a L^(-1/nu), 1/nu fixed to the D-peak value (or, without a D-peak
                         run, to D at the first given peak); no exact T_c
    fitted values vs 2D Ising and pure q, as value ± fit standard error (with table=<png>: written to
                         that file instead, and the figure has only the five plot panels)
The plot panels are labelled (a)-(e) in the order above.
Error bars: std/sqrt(n) over realizations (avgpk) or bootstrap (pkavg), as in the summaries.
Normalizations: c = C/L^2 (C total), per-spin chi = L^2 * chi, D uses the total energy.

Usage: python gaussian_plot_peaks.py q mu sigma J_min J_max out_png C=<summary.csv> chi=<summary.csv> D=<summary.csv>
                                   [scheme=avgpk|pkavg] [Lmin=<L>] [distribution=gaussian|uniform]
                                   [table=<png>] [latex=<tex>] [references=on|off] [table_refs=on|off]
       references=off leaves out the Ising (grey dashed) and pure q (red dash-dotted) reference
       slopes from the plot panels, so they show only the data and fits; the table keeps both
       reference columns. table_refs=off leaves the Ising and pure q columns out of the table (image
       and LaTeX), so it holds only the fitted values.
       distribution=uniform (uniform random bonds on [J_min, J_max]): give mu and sigma as '-'.
       Any non-empty subset of C, chi, D may be given; only those peaks are plotted.
       The figure format follows the extension of out_png (e.g. .svg for figures/Print); the table
       is written as given (PNG). latex=<tex> also writes the table as a LaTeX tabular (booktabs),
       the tabular only, with the same values as the image. No file is overwritten if it exists.
'''

observables = ["beta", "C", "chi", "M2", "D"]
ising = {"chi": 7/4, "M2": -1/4, "D": 1.0}
pure = {2: {"chi": 7/4, "M2": -1/4, "D": 1.0},
        3: {"c": 2/5, "chi": 26/15, "M2": -4/15, "D": 6/5},
        4: {"c": 1.0, "chi": 7/4, "M2": -1/4, "D": 3/2}}
pure_color = "#c0392b"


def load_summary(path, scheme):
    '''Returns (L, mean {observable: array}, err {observable: array}) for one scheme.'''
    data = np.loadtxt(path, delimiter = ",")
    offset = 1 if scheme == "avgpk" else 1 + 2*len(observables)
    mean = {o: data[:, offset + 2*i] for i, o in enumerate(observables)}
    err = {o: data[:, offset + 2*i + 1] for i, o in enumerate(observables)}
    return data[:, 0], mean, err


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_png = sys.argv[6]
    inputs = dict(arg.split("=", 1) for arg in sys.argv[7:])
    distribution = inputs.pop("distribution", "gaussian")
    mu, sigma, J_min, J_max = parse_distribution_args(distribution, sys.argv[2:6])
    scheme = inputs.pop("scheme", "avgpk")
    L_min = int(inputs.pop("Lmin", 32 if q > 2 else 0))
    table_png = inputs.pop("table", None)
    latex_path = inputs.pop("latex", None)
    show_references = inputs.pop("references", "on") != "off"
    table_refs = inputs.pop("table_refs", "on") != "off"
    n_ref = 2 if table_refs else 0
    for path in (out_png, table_png, latex_path):
        if path is not None and os.path.exists(path):
            raise FileExistsError(f"{path} already exists; refusing to overwrite.")
    reference = pure.get(q, {})

    data = {}
    for label, point in (("C", "Cpk"), ("chi", "chipk"), ("D", "Dpk")):
        if label in inputs:
            data[point] = load_summary(inputs[label], scheme)
    if not data:
        raise ValueError("give at least one of C=, chi=, D=")
    active = {point: series[point] for point in data}
    first = next(iter(active))
    L_all = data[first][0]
    L_line = np.geomspace(L_all.min()*0.9, L_all.max()*1.1, 100)

    if table_png is None:
        fig, axes = plt.subplots(2, 3, figsize = (15, 9))
        ax_list = dict(zip(["c", "chi", "M2", "D", "T", "table"], axes.ravel()))
    else:
        # five panels: three on top, two centred below; the table goes to its own figure
        fig = plt.figure(figsize = (15, 9))
        grid = fig.add_gridspec(2, 6)
        slots = [grid[0, 0:2], grid[0, 2:4], grid[0, 4:6], grid[1, 1:3], grid[1, 3:5]]
        ax_list = {key: fig.add_subplot(slot) for key, slot in zip(["c", "chi", "M2", "D", "T"], slots)}
        table_fig, table_ax = plt.subplots(figsize = (1.6 + 1.2*n_ref + 1.6*len(active), 3.6))
        ax_list["table"] = table_ax
    fitted = {p: {} for p in active}

    # heat capacity
    ax = ax_list["c"]
    for k, (point, (name, color, marker)) in enumerate(active.items()):
        L, mean, err = data[point]
        c, c_err = mean["C"]/L**2, err["C"]/L**2
        keep = L >= L_min
        ax.errorbar(L[keep], c[keep], yerr = c_err[keep], fmt = marker, ms = 7, color = color, capsize = 3, label = name)
        if (~keep).any():
            ax.errorbar(L[~keep], c[~keep], yerr = c_err[~keep], fmt = marker, ms = 7, mfc = "none", color = color, capsize = 3)
        if q == 2:
            b, b_err, _ = fit(np.log(L[keep]), c[keep], c_err[keep])
            slope, intercept = np.polyfit(np.log(L[keep]), c[keep], 1, w = 1/c_err[keep])
            ax.plot(L_line, intercept + slope*np.log(L_line), color = color, lw = 2, ls = "-")
            fitted[point]["c"] = (b, b_err)
        else:
            L_fit = L_line[L_line >= L[keep].min()*0.9]
            A, x, x_err = power_fit(L[keep], c[keep], c_err[keep])
            ax.plot(L_fit, A*L_fit**x, color = color, lw = 2, ls = "-")
            slope, intercept = np.polyfit(np.log(L[keep]), c[keep], 1, w = 1/c_err[keep])
            ax.plot(L_fit, intercept + slope*np.log(L_fit), color = color, lw = 1.2, ls = ":")
            fitted[point]["c"] = (x, x_err)
    ax.set_xscale("log")
    ax.set_ylabel(r"$c = C/L^2$ (per spin)")
    if q == 2:
        ax.set_title(r"Heat capacity, fit $a + b\ln L$ ($\alpha = 0$)", fontsize = 10)
    else:
        ax.set_yscale("log")
        ax.set_title(r"Heat capacity: solid $L^{\alpha/\nu}$, dotted $a + b\ln L$", fontsize = 10)
        if "c" in reference and show_references:
            L_c, mean_c, _ = data[first]
            ax.plot(L_line, (mean_c["C"]/L_c**2)[-1]*(L_line/L_c[-1])**reference["c"], color = pure_color,
                    ls = "-.", lw = 1.2, label = rf"pure $q = {q}$ $\alpha/\nu$ = {reference['c']:.3f}")

    # chi, M2, D power laws
    panels = {"chi": (lambda L, m: m["chi"]*L**2, lambda L, e: e["chi"]*L**2, r"$L^2\chi$ (per-spin $\chi$)",
                      r"Susceptibility, fit $L^{\gamma/\nu}$", r"$\gamma/\nu$"),
              "M2": (lambda L, m: m["M2"], lambda L, e: e["M2"], r"$\langle m^2\rangle$",
                     r"Order parameter, fit $L^{-2\beta/\nu}$", r"$-2\beta/\nu$"),
              "D": (lambda L, m: m["D"], lambda L, e: e["D"], r"$D = d\ln\langle m^2\rangle/d\beta$",
                    r"Log-derivative, fit $L^{1/\nu}$", r"$1/\nu$")}
    for key, (get_y, get_err, ylabel, title, xname) in panels.items():
        ax = ax_list[key]
        for point, (name, color, marker) in active.items():
            L, mean, err = data[point]
            y, y_err = get_y(L, mean), get_err(L, err)
            keep = L >= L_min
            ax.errorbar(L[keep], y[keep], yerr = y_err[keep], fmt = marker, ms = 7, color = color, capsize = 3, label = name)
            if (~keep).any():
                ax.errorbar(L[~keep], y[~keep], yerr = y_err[~keep], fmt = marker, ms = 7, mfc = "none", color = color, capsize = 3)
            A, x, x_err = power_fit(L[keep], y[keep], y_err[keep])
            fitted[point][key] = (x, x_err)
            L_fit = L_line[L_line >= L[keep].min()*0.9]
            ax.plot(L_fit, A*L_fit**x, color = color, lw = 2, ls = "-")
        L_c, mean_c, _ = data[first]
        if show_references:
            ax.plot(L_line, get_y(L_c, mean_c)[-1]*(L_line/L_c[-1])**ising[key], color = exact_color, ls = "--",
                    lw = 1.2, label = f"Ising {xname} = {ising[key]:.3f}")
        if key in reference and show_references:
            ax.plot(L_line, get_y(L_c, mean_c)[-1]*(L_line/L_c[-1])**reference[key], color = pure_color, ls = "-.",
                    lw = 1.2, label = f"pure q = {q} {xname} = {reference[key]:.3f}")
        ax.set_yscale("log")
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize = 10)
    for key in ("c", "chi", "M2", "D"):
        ax = ax_list[key]
        ax.set_xscale("log")
        ax.set_xticks(L_all)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
            axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        if key != "c" or q > 2:
            ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs = (1.0, 2.0, 5.0)))
        ax.set_xlabel(r"$L$")
        ax.legend(fontsize = 8)

    # peak shift, 1/nu fixed to the D-peak value
    nu_source = "Dpk" if "Dpk" in fitted else first
    inv_nu = fitted[nu_source]["D"][0]
    nu_label = "D peak" if nu_source == "Dpk" else f"D at {active[first][0]}"
    ax = ax_list["T"]
    x_max = L_all.min()**(-inv_nu)*1.1
    for point, (name, color, marker) in active.items():
        L, mean, err = data[point]
        T, T_err = 1/mean["beta"], err["beta"]/mean["beta"]**2
        keep = L >= L_min
        T_c, a, T_c_err = shift_fit(L[keep], T[keep], T_err[keep], inv_nu)
        fitted[point]["T_c"] = (T_c, T_c_err)
        ax.errorbar(L[keep]**(-inv_nu), T[keep], yerr = T_err[keep], fmt = marker, ms = 7, color = color, capsize = 3,
                    label = rf"{name}: $T_c = {T_c:.5f}$")
        if (~keep).any():
            ax.errorbar(L[~keep]**(-inv_nu), T[~keep], yerr = T_err[~keep], fmt = marker, ms = 7, mfc = "none",
                        color = color, capsize = 3)
        x = np.linspace(0, L[keep].min()**(-inv_nu)*1.05, 50)
        ax.plot(x, T_c + a*x, color = color, lw = 2, ls = "-")
    ax.set_xlim(-0.02*x_max, x_max)
    ax.set_xlabel(rf"$L^{{-1/\nu}}$, $1/\nu = {inv_nu:.4f}$ ({nu_label})")
    ax.set_ylabel(r"$T_{\mathrm{peak}}$  [$J$]")
    ax.set_title(r"Peak shift, fit $T_c + aL^{-1/\nu}$" + rf", $1/\nu$ from {nu_label}", fontsize = 10)
    ax.legend(fontsize = 8)

    # fitted values vs 2D Ising and pure q
    ax = ax_list["table"]
    ax.axis("off")
    pure_value = lambda key, scale: (None if key not in reference else
                                     (1/reference[key] if key == "D" else reference[key]*scale))
    rows = [("c", r"$b$ in $a + b\ln L$" if q == 2 else r"$\alpha/\nu$", None, 1),
            ("chi", r"$\gamma/\nu$", 7/4, 1), ("M2", r"$\beta/\nu$", 1/8, -0.5),
            ("D", r"$\nu$", 1.0, None), ("T_c", r"$T_c$", None, 0)]
    cell_text = []
    for key, name, ref, scale in rows:
        ref_pure = None if q == 2 and key == "c" else pure_value(key, scale)
        cells = [name] + (["-" if ref is None else f"{ref:.4f}", "-" if ref_pure is None else f"{ref_pure:.4f}"]
                          if table_refs else [])
        for point in active:
            v, e = fitted[point][key]
            if key == "D":
                v, e = 1/v, e/v**2
            elif scale:
                v, e = v*scale, e*abs(scale)
            if np.isnan(e):
                cells.append(f"{v:.3f}")
            else:
                cells.append(f"{v:.5f} ± {e:.5f}" if key == "T_c" else f"{v:.3f} ± {e:.3f}")
        cell_text.append(cells)
    if latex_path is not None:
        # the same cells as a LaTeX tabular (booktabs), values as printed in the table image
        to_tex = lambda cell: cell if "$" in cell or cell == "-" else f"${cell.replace('±', r'\pm')}$"
        header = [""] + (["Ising", f"pure $q = {q}$"] if table_refs else []) + [r"$\chi$ peak" if p == "chipk" else s[0] for p, s in active.items()]
        lines = [r"\begin{tabular}{l" + "c"*(len(header) - 1) + "}", r"\toprule",
                 " & ".join(header) + r" \\", r"\midrule"]
        lines += [" & ".join(to_tex(cell) for cell in row) + r" \\" for row in cell_text]
        lines += [r"\bottomrule", r"\end{tabular}"]
        with open(latex_path, "w") as f:
            f.write("\n".join(lines) + "\n")
        print(f"saved {latex_path}")
    table = ax.table(cellText = cell_text, colLabels = [""] + (["Ising", f"pure q = {q}"] if table_refs else [])
                     + [s[0] for s in active.values()],
                     loc = "center", cellLoc = "center",
                     colWidths = [0.19]*(1 + n_ref + len(active)) if table_png is None
                     else list(np.array([1.0]*(1 + n_ref) + [1.45]*len(active))/(1 + n_ref + 1.45*len(active))))
    table.auto_set_font_size(False)
    table.set_fontsize(8.5)
    table.scale(1.05, 1.7)
    ax.set_title(f"Fitted values: value ± fit standard error, L ≥ {max(L_min, int(L_all.min()))}"
, fontsize = 10)

    scheme_name = "average of realization peaks" if scheme == "avgpk" else "peak of realization-averaged curves"
    model = (rf"Gaussian random bonds $J \sim N({mu:g}, {sigma:g}^2)$ on $[{J_min:g}, {J_max:g}]$"
             if distribution == "gaussian" else rf"uniform random bonds $J \in [{J_min:g}, {J_max:g}]$")
    # panel labels (a)-(e), above the top-left corner of each plot panel
    for letter, key in zip("abcde", ["c", "chi", "M2", "D", "T"]):
        ax_list[key].text(-0.1, 1.06, f"({letter})", transform = ax_list[key].transAxes, fontsize = 13,
                          fontweight = "bold", ha = "right", va = "bottom")

    title = rf"$q = {q}$ {model}: peak-tracking FSS ({scheme_name})"
    fig.suptitle(title)
    fig.tight_layout(h_pad = 3.0)   # room between rows for the second-row panel labels
    fig.savefig(out_png, dpi = 200)
    print(f"saved {out_png}")
    if table_png is not None:
        table_fig.suptitle(title, fontsize = 10)
        table_fig.tight_layout()
        table_fig.savefig(table_png, dpi = 200, bbox_inches = "tight")
        print(f"saved {table_png}")
