import os
import sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from fss_analysis import exact
from fss_histogram_analysis import analyse_file, nu_exact

'''
Figure of the peak-tracking finite-size scaling fits for one q, from the saved histograms of the
three peak runs (fss_simulate.py with method C, chi and D). Same analysis as
fss_histogram_analysis.py: each peak from its own run, edge-flagged workers dropped, error bars
std/sqrt(unflagged workers).

Panels (one series per peak, all four observables read at that peak's beta(L)):
    c = C/L^2 vs L     : q = 2: a + b ln L over L >= Lmin (alpha = 0; b vs the exact Onsager slope),
                         on semi-log axes (linear c, log L) so the fit is a straight line
                         q > 2: power law over L >= Lmin (solid) and A L^(alpha/nu) + B over all L (dotted;
                         left out of the figure and table with background=off)
    L^2 chi vs L       : power law L^(gamma/nu) over L >= Lmin
    <m^2> vs L         : power law L^(-2 beta/nu) over L >= Lmin
    D vs L             : power law L^(1/nu) over L >= Lmin
    T_peak vs L^(-1/nu): T_c + a L^(-1/nu), 1/nu fixed to the D-peak value, over L >= Lmin
    fitted exponents vs exact, as value ± fit standard error (with table=<png>: written to that file instead, and the figure has
                         only the five plot panels)
The plot panels are labelled (a)-(e) in the order above.
Points excluded from the two-parameter fits (L < Lmin) are drawn hollow. Grey dashed lines show
the exact slope, anchored at the largest L of the C-peak series.

Normalizations: c = C/L^2 (C total), per-spin chi = L^2 * chi, D uses the total energy.

Usage: python fss_plot_peaks.py q out_png C=<npz> chi=<npz> D=<npz> [Lmin=<L>] [table=<png>] [latex=<tex>]
                              [background=on|off]
latex=<tex> also writes the table as a LaTeX tabular (booktabs), with the same values as the image:
the tabular only (no caption, title or comments; provenance goes in the worklog).
The figure format follows the extension of out_png (e.g. .svg for figures/Print); the table is
always written as given (PNG). Neither file is overwritten if it exists.
'''

style = "/Users/pranav/Library/CloudStorage/OneDrive-Stanford/Personal/mplstylesheets/custom.mplstyle"
if os.path.exists(style):
    plt.style.use(style)

series = {"Cpk": ("C peak", "#2a78d6", "o"),
          "chipk": (r"$\chi$ peak", "#eb6834", "s"),
          "Dpk": ("D peak", "#1baf7a", "^")}
exact_color = "#555555"


def power_fit(L, y, err):
    '''Weighted log-log fit ln y = ln A + x ln L. Returns (A, x, x_err).'''
    popt, pcov = curve_fit(lambda lnL, a, x: a + x*lnL, np.log(L), np.log(y), sigma = err/y,
                           absolute_sigma = True)
    return np.exp(popt[0]), popt[1], np.sqrt(pcov[1, 1])


def log_fit(L, y, err):
    '''Weighted fit y = a + b ln L. Returns (a, b, b_err).'''
    popt, pcov = curve_fit(lambda lnL, a, b: a + b*lnL, np.log(L), y, sigma = err, absolute_sigma = True)
    return popt[0], popt[1], np.sqrt(pcov[1, 1])


def background_fit(L, y, err, x0):
    '''Weighted log-log fit ln y = ln(A L^x + B). Returns (A, x, B, x_err).'''
    model = lambda lnL, A, x, B: np.log(A*np.exp(x*lnL) + B)
    popt, pcov = curve_fit(model, np.log(L), np.log(y), p0 = (y[-1]/L[-1]**x0, x0, 0.0),
                           sigma = err/y, absolute_sigma = True, maxfev = 20000)
    return popt[0], popt[1], popt[2], np.sqrt(pcov[1, 1])


def shift_fit(L, T, T_err, inv_nu):
    '''T_peak = T_c + a L^(-1/nu) with 1/nu fixed. Returns (T_c, a, T_c_err).'''
    popt, pcov = curve_fit(lambda L, T_c, a: T_c + a*L**(-inv_nu), L, T, p0 = (T[-1], 0.0),
                           sigma = T_err, absolute_sigma = True)
    return popt[0], popt[1], np.sqrt(pcov[0, 0])


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_png = sys.argv[2]
    inputs = dict(arg.split("=", 1) for arg in sys.argv[3:])
    L_min = int(inputs.pop("Lmin", 32 if q > 2 else 0))
    table_png = inputs.pop("table", None)
    latex_path = inputs.pop("latex", None)
    show_background = q > 2 and inputs.pop("background", "on") != "off"
    for path in (out_png, table_png, latex_path):
        if path is not None and os.path.exists(path):
            raise FileExistsError(f"{path} already exists; refusing to overwrite.")

    alpha_nu, gamma_nu, beta_nu = exact[q]
    T_c_exact = 1/np.log(1 + np.sqrt(q))

    # per-peak mean and standard error of every observable, edge-flagged workers dropped
    data = {}
    for label, point in (("C", "Cpk"), ("chi", "chipk"), ("D", "Dpk")):
        L, values, _ = analyse_file(q, inputs[label])
        n = np.sum(~np.isnan(values[f"C_{point}"]), 1)
        mean = {o: np.nanmean(values[f"{o}_{point}"], 1) for o in ("beta", "C", "chi", "M2", "D")}
        err = {o: np.nanstd(values[f"{o}_{point}"], 1)/np.sqrt(n) for o in mean}
        data[point] = (L, mean, err)

    panels = {"c": (lambda L, m: m["C"]/L**2, lambda L, e: e["C"]/L**2, alpha_nu,
                    r"$c = C/L^2$ (per spin)", r"$\alpha/\nu$"),
              "chi": (lambda L, m: m["chi"]*L**2, lambda L, e: e["chi"]*L**2, gamma_nu,
                      r"$L^2\chi$ (per-spin $\chi$)", r"$\gamma/\nu$"),
              "M2": (lambda L, m: m["M2"], lambda L, e: e["M2"], -2*beta_nu,
                     r"$\langle m^2\rangle$", r"$-2\beta/\nu$"),
              "D": (lambda L, m: m["D"], lambda L, e: e["D"], 1/nu_exact[q],
                    r"$D = d\ln\langle m^2\rangle/d\beta$", r"$1/\nu$")}

    if table_png is None:
        fig, axes = plt.subplots(2, 3, figsize = (15, 9))
        ax_list = dict(zip(["c", "chi", "M2", "D", "T", "table"], axes.ravel()))
    else:
        # five panels: three on top, two centred below; the table goes to its own figure
        fig = plt.figure(figsize = (15, 9))
        grid = fig.add_gridspec(2, 6)
        slots = [grid[0, 0:2], grid[0, 2:4], grid[0, 4:6], grid[1, 1:3], grid[1, 3:5]]
        ax_list = {key: fig.add_subplot(slot) for key, slot in zip(["c", "chi", "M2", "D", "T"], slots)}
        table_fig, table_ax = plt.subplots(figsize = (7.6, 3.6))
        ax_list["table"] = table_ax
    fitted = {p: {} for p in series}

    L_all = data["Cpk"][0]
    L_line = np.geomspace(L_all.min()*0.9, L_all.max()*1.1, 100)
    for key, (get_y, get_err, x_exact, ylabel, xname) in panels.items():
        ax = ax_list[key]
        for point, (name, color, marker) in series.items():
            L, mean, err = data[point]
            y, y_err = get_y(L, mean), get_err(L, err)
            keep = L >= L_min
            ax.errorbar(L[keep], y[keep], yerr = y_err[keep], fmt = marker, ms = 7, color = color,
                        capsize = 3, label = name)
            if (~keep).any():
                ax.errorbar(L[~keep], y[~keep], yerr = y_err[~keep], fmt = marker, ms = 7, mfc = "none",
                            color = color, capsize = 3)
            L_fit = L_line[L_line >= L[keep].min()*0.9]
            if key == "c" and q == 2:
                a, b, b_err = log_fit(L[keep], y[keep], y_err[keep])
                fitted[point][key] = (b, b_err)
                ax.plot(L_fit, a + b*np.log(L_fit), color = color, lw = 2, ls = "-")
            else:
                A, x, x_err = power_fit(L[keep], y[keep], y_err[keep])
                fitted[point][key] = (x, x_err)
                ax.plot(L_fit, A*L_fit**x, color = color, lw = 2, ls = "-")
            if key == "c" and show_background:
                A_b, x_b, B, x_b_err = background_fit(L, y, y_err, alpha_nu)
                fitted[point]["c+B"] = (x_b, x_b_err)
                ax.plot(L_line, A_b*L_line**x_b + B, color = color, lw = 1.5, ls = ":")
        # exact slope, anchored at the C-peak series' largest L
        L_c, mean_c, _ = data["Cpk"]
        y_anchor = get_y(L_c, mean_c)[-1]
        if key == "c" and q == 2:
            ax.plot(L_line, y_anchor + 8/np.pi*np.log(1 + np.sqrt(2))**2/4*np.log(L_line/L_c[-1]),
                    color = exact_color, ls = "--", lw = 1.2, label = "exact slope")
        else:
            ax.plot(L_line, y_anchor*(L_line/L_c[-1])**x_exact, color = exact_color, ls = "--", lw = 1.2,
                    label = f"exact {xname} = {x_exact:.3f}")
        # q = 2 heat capacity: linear y (semi-log), where a + b ln L is a straight line
        semilog = key == "c" and q == 2
        ax.set_xscale("log")
        if not semilog:
            ax.set_yscale("log")
        ax.set_xticks(L_all)
        for axis in (ax.xaxis,) if semilog else (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
            axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        if not semilog:
            ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs = (1.0, 2.0, 5.0)))
        ax.ticklabel_format(axis = "y", style = "plain")
        ax.set_xlabel(r"$L$")
        ax.set_ylabel(ylabel)
        ax.legend(fontsize = 8)
    ax_list["c"].set_title("Heat capacity" + (": solid $L^{\\alpha/\\nu}$, dotted $AL^{\\alpha/\\nu} + B$" if show_background
                                              else ", fit $L^{\\alpha/\\nu}$" if q > 2
                                              else r", fit $a + b\ln L$ ($\alpha = 0$)"), fontsize = 10)
    ax_list["chi"].set_title(r"Susceptibility, fit $L^{\gamma/\nu}$", fontsize = 10)
    ax_list["M2"].set_title(r"Order parameter, fit $L^{-2\beta/\nu}$", fontsize = 10)
    ax_list["D"].set_title(r"Log-derivative, fit $L^{1/\nu}$", fontsize = 10)

    # peak shift, 1/nu fixed to the D-peak value
    inv_nu = fitted["Dpk"]["D"][0]
    ax = ax_list["T"]
    x_max = L_all.min()**(-inv_nu)*1.1
    for point, (name, color, marker) in series.items():
        L, mean, err = data[point]
        T, T_err = 1/mean["beta"], err["beta"]/mean["beta"]**2
        keep = L >= L_min
        T_c, a, T_c_err = shift_fit(L[keep], T[keep], T_err[keep], inv_nu)
        fitted[point]["T_c"] = (T_c, T_c_err)
        ax.errorbar(L[keep]**(-inv_nu), T[keep], yerr = T_err[keep], fmt = marker, ms = 7, color = color,
                    capsize = 3, label = rf"{name}: $T_c = {T_c:.5f}$")
        if (~keep).any():
            ax.errorbar(L[~keep]**(-inv_nu), T[~keep], yerr = T_err[~keep], fmt = marker, ms = 7, mfc = "none",
                        color = color, capsize = 3)
        x = np.linspace(0, L[keep].min()**(-inv_nu)*1.05, 50)
        ax.plot(x, T_c + a*x, color = color, lw = 2, ls = "-")
    ax.axhline(T_c_exact, color = exact_color, ls = "--", lw = 1.2, label = rf"exact $T_c = {T_c_exact:.5f}$")
    ax.set_xlim(-0.02*x_max, x_max)
    ax.set_xlabel(rf"$L^{{-1/\nu}}$, $1/\nu = {inv_nu:.4f}$ (D peak)")
    ax.set_ylabel(r"$T_{\mathrm{peak}}$  [$J$]")
    ax.set_title(r"Peak shift, fit $T_c + aL^{-1/\nu}$", fontsize = 10)
    ax.legend(fontsize = 8)

    # fitted exponents vs exact
    ax = ax_list["table"]
    ax.axis("off")
    rows = [("c", r"$\alpha/\nu$", alpha_nu, 1)]
    if show_background:
        rows.append(("c+B", r"$\alpha/\nu$ (+$B$)", alpha_nu, 1))
    rows += [("chi", r"$\gamma/\nu$", gamma_nu, 1), ("M2", r"$\beta/\nu$", beta_nu, -0.5),
             ("D", r"$\nu$", nu_exact[q], None), ("T_c", r"$T_c$", T_c_exact, 0)]
    cell_text = []
    for key, name, ref, scale in rows:
        cells = [name, f"{ref:.5f}" if key == "T_c" else f"{ref:.4f}"]
        for point in series:
            v, e = fitted[point][key]
            if scale is None:
                v, e = 1/v, e/v**2
            elif scale:
                v, e = v*scale, e*abs(scale)
            cells.append(f"{v:.5f} ± {e:.5f}" if key == "T_c" else f"{v:.3f} ± {e:.3f}")
        cell_text.append(cells)
    if q == 2:
        cell_text[0][0] = r"$b$ in $a + b\ln L$"
        cell_text[0][1] = f"{8/np.pi*np.log(1 + np.sqrt(2))**2/4:.4f}"
    if latex_path is not None:
        # the same cells as a LaTeX tabular (booktabs), values as printed in the table image
        to_tex = lambda cell: cell if "$" in cell else f"${cell.replace('±', r'\pm')}$"
        header = ["", "exact"] + [r"$\chi$ peak" if p == "chipk" else s[0] for p, s in series.items()]
        lines = [r"\begin{tabular}{l" + "c"*(len(header) - 1) + "}", r"\toprule",
                 " & ".join(header) + r" \\", r"\midrule"]
        lines += [" & ".join(to_tex(cell) for cell in row) + r" \\" for row in cell_text]
        lines += [r"\bottomrule", r"\end{tabular}"]
        with open(latex_path, "w") as f:
            f.write("\n".join(lines) + "\n")
        print(f"saved {latex_path}")
    table = ax.table(cellText = cell_text, colLabels = ["", "exact"] + [s[0] for s in series.values()],
                     loc = "center", cellLoc = "center", colWidths = [0.17, 0.14, 0.23, 0.23, 0.23])
    table.auto_set_font_size(False)
    table.set_fontsize(8.5)
    table.scale(1.05, 1.7)
    ax.set_title(f"Fitted values: value ± fit standard error\nL ≥ {max(L_min, int(L_all.min()))}"
                 + (r"; $\alpha/\nu$ (+$B$) uses all L" if show_background else ""), fontsize = 10)

    # panel labels (a)-(e), above the top-left corner of each plot panel
    for letter, key in zip("abcde", ["c", "chi", "M2", "D", "T"]):
        ax_list[key].text(-0.1, 1.06, f"({letter})", transform = ax_list[key].transAxes, fontsize = 13,
                          fontweight = "bold", ha = "right", va = "bottom")

    title = rf"$q = {q}$ peak-tracking finite-size scaling (uniform $J$, 8 workers per run)"
    fig.suptitle(title)
    fig.tight_layout(h_pad = 3.0)   # room between rows for the second-row panel labels
    fig.savefig(out_png, dpi = 200)
    print(f"saved {out_png}")
    if table_png is not None:
        table_fig.suptitle(title, fontsize = 10)
        table_fig.tight_layout()
        table_fig.savefig(table_png, dpi = 200, bbox_inches = "tight")
        print(f"saved {table_png}")
