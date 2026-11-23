import os
import sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from fss_plot_peaks import series, exact_color, power_fit, shift_fit
from tools import bimodal_beta_c

'''
Figure of the disorder-averaged peak-tracking fits for the bimodal random-bond Potts model, from
the summary CSVs written by random_fss_analysis.py (one per peak run: C, chi, D).

scheme selects the disorder average: "avgpk" (average of each realization's own peak, the
default) or "pkavg" (peak of the realization-averaged curves).

Panels (one series per peak, all observables at that peak's beta(L)):
    c = C/L^2 vs ln L : for q = 2, c = a_k + b_k ln(1 + f ln L) with f shared by the three peaks
                        (solid; the random-bond Ising form) and a + b ln L per peak (dotted);
                        for q > 2, a power law L^(alpha/nu) (solid) and a + b ln L (dotted),
                        both over L >= Lmin
    L^2 chi, <m^2>, D : power laws over L >= Lmin, with the 2D Ising slope for reference (grey)
    T_peak vs L^(-1/nu): T_c + a L^(-1/nu), 1/nu fixed to the D-peak value, vs the exact self-dual T_c
    fitted values vs 2D Ising
Error bars: std/sqrt(n) over realizations (avgpk) or bootstrap (pkavg), as in the summaries.
Normalizations: c = C/L^2 (C total), per-spin chi = L^2 * chi, D uses the total energy.

Usage: python random_plot_peaks.py q J1 J2 out_png C=<summary.csv> chi=<summary.csv> D=<summary.csv>
                                   [scheme=avgpk|pkavg] [Lmin=<L>]
'''

observables = ["beta", "C", "chi", "M2", "D"]
ising = {"chi": 7/4, "M2": -1/4, "D": 1.0}


def load_summary(path, scheme):
    '''Returns (L, mean {observable: array}, err {observable: array}) for one scheme.'''
    data = np.loadtxt(path, delimiter = ",")
    offset = 1 if scheme == "avgpk" else 1 + 2*len(observables)
    mean = {o: data[:, offset + 2*i] for i, o in enumerate(observables)}
    err = {o: data[:, offset + 2*i + 1] for i, o in enumerate(observables)}
    return data[:, 0], mean, err


def fit_shared_loglog(datasets):
    '''Fits c_k = a_k + b_k ln(1 + f ln L) to every dataset (L, c, c_err) with one shared f.
    Returns (f, ln f error, [(a_k, b_k)], chi2_red).'''
    def resid(p):
        f = np.exp(p[0])
        return np.concatenate([(c - (p[1 + 2*k] + p[2 + 2*k]*np.log(1 + f*np.log(L))))/c_err
                               for k, (L, c, c_err) in enumerate(datasets)])
    best = min((least_squares(resid, [np.log(f0)] + [1.0, 0.5]*len(datasets)) for f0 in (0.1, 0.3, 1, 3, 10, 100)),
               key = lambda r: r.cost)
    cov = np.linalg.inv(best.jac.T @ best.jac)
    dof = sum(len(d[0]) for d in datasets) - len(best.x)
    pairs = [(best.x[1 + 2*k], best.x[2 + 2*k]) for k in range(len(datasets))]
    return np.exp(best.x[0]), np.sqrt(cov[0, 0]), pairs, 2*best.cost/dof


if __name__ == "__main__":
    q = int(sys.argv[1])
    J1, J2 = float(sys.argv[2]), float(sys.argv[3])
    out_png = sys.argv[4]
    inputs = dict(arg.split("=", 1) for arg in sys.argv[5:])
    scheme = inputs.pop("scheme", "avgpk")
    L_min = int(inputs.pop("Lmin", 32 if q > 2 else 0))
    if os.path.exists(out_png):
        raise FileExistsError(f"{out_png} already exists; refusing to overwrite.")
    T_c_exact = 1/bimodal_beta_c(q, J1, J2)

    data = {}
    for label, point in (("C", "Cpk"), ("chi", "chipk"), ("D", "Dpk")):
        data[point] = load_summary(inputs[label], scheme)
    L_all = data["Cpk"][0]
    L_line = np.geomspace(L_all.min()*0.9, L_all.max()*1.1, 100)

    fig, axes = plt.subplots(2, 3, figsize = (15, 9))
    ax_list = dict(zip(["c", "chi", "M2", "D", "T", "table"], axes.ravel()))
    fitted = {p: {} for p in series}

    # heat capacity
    ax = ax_list["c"]
    if q == 2:
        datasets = [(L, m["C"]/L**2, e["C"]/L**2) for L, m, e in (data[p] for p in series)]
        f, lnf_err, pairs, chi2_red = fit_shared_loglog(datasets)
    for k, (point, (name, color, marker)) in enumerate(series.items()):
        L, mean, err = data[point]
        c, c_err = mean["C"]/L**2, err["C"]/L**2
        keep = L >= L_min
        ax.errorbar(L[keep], c[keep], yerr = c_err[keep], fmt = marker, ms = 7, color = color, capsize = 3, label = name)
        if (~keep).any():
            ax.errorbar(L[~keep], c[~keep], yerr = c_err[~keep], fmt = marker, ms = 7, mfc = "none", color = color, capsize = 3)
        if q == 2:
            a, b = pairs[k]
            ax.plot(L_line, a + b*np.log(1 + f*np.log(L_line)), color = color, lw = 2, ls = "-")
            slope, intercept = np.polyfit(np.log(L), c, 1, w = 1/c_err)
            ax.plot(L_line, intercept + slope*np.log(L_line), color = color, lw = 1.2, ls = ":")
            fitted[point]["c"] = (b, np.nan)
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
        ax.set_title(rf"Heat capacity: solid $a + b\ln(1 + f\ln L)$, shared $f = {f:.2g}$" "\n"
                     rf"($\ln f = {np.log(f):.2f} \pm {lnf_err:.2f}$, $\chi^2/\mathrm{{dof}} = {chi2_red:.2f}$); dotted $a + b\ln L$",
                     fontsize = 9)
    else:
        ax.set_yscale("log")
        ax.set_title(r"Heat capacity: solid $L^{\alpha/\nu}$, dotted $a + b\ln L$", fontsize = 10)

    # chi, M2, D power laws
    panels = {"chi": (lambda L, m: m["chi"]*L**2, lambda L, e: e["chi"]*L**2, r"$L^2\chi$ (per-spin $\chi$)",
                      r"Susceptibility, fit $L^{\gamma/\nu}$", r"$\gamma/\nu$"),
              "M2": (lambda L, m: m["M2"], lambda L, e: e["M2"], r"$\langle m^2\rangle$",
                     r"Order parameter, fit $L^{-2\beta/\nu}$", r"$-2\beta/\nu$"),
              "D": (lambda L, m: m["D"], lambda L, e: e["D"], r"$D = d\ln\langle m^2\rangle/d\beta$",
                    r"Log-derivative, fit $L^{1/\nu}$", r"$1/\nu$")}
    for key, (get_y, get_err, ylabel, title, xname) in panels.items():
        ax = ax_list[key]
        for point, (name, color, marker) in series.items():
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
        L_c, mean_c, _ = data["Cpk"]
        ax.plot(L_line, get_y(L_c, mean_c)[-1]*(L_line/L_c[-1])**ising[key], color = exact_color, ls = "--", lw = 1.2,
                label = f"Ising {xname} = {ising[key]:.3f}")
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
    inv_nu = fitted["Dpk"]["D"][0]
    ax = ax_list["T"]
    x_max = L_all.min()**(-inv_nu)*1.1
    for point, (name, color, marker) in series.items():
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
    ax.axhline(T_c_exact, color = exact_color, ls = "--", lw = 1.2, label = rf"exact self-dual $T_c = {T_c_exact:.5f}$")
    ax.set_xlim(-0.02*x_max, x_max)
    ax.set_xlabel(rf"$L^{{-1/\nu}}$, $1/\nu = {inv_nu:.4f}$ (D peak)")
    ax.set_ylabel(r"$T_{\mathrm{peak}}$  [$J_1$]")
    ax.set_title(r"Peak shift, fit $T_c + aL^{-1/\nu}$", fontsize = 10)
    ax.legend(fontsize = 8)

    # fitted values vs 2D Ising
    ax = ax_list["table"]
    ax.axis("off")
    rows = [("c", r"$b$ in $c$ fit" if q == 2 else r"$\alpha/\nu$", None, 1),
            ("chi", r"$\gamma/\nu$", 7/4, 1), ("M2", r"$\beta/\nu$", 1/8, -0.5),
            ("D", r"$\nu$", 1.0, None), ("T_c", r"$T_c$", T_c_exact, 0)]
    cell_text = []
    for key, name, ref, scale in rows:
        cells = [name, "-" if ref is None else (f"{ref:.5f}" if key == "T_c" else f"{ref:.4f}")]
        for point in series:
            v, e = fitted[point][key]
            if key == "D":
                v, e = 1/v, e/v**2
            elif scale:
                v, e = v*scale, e*abs(scale)
            if np.isnan(e):
                cells.append(f"{v:.3f}")
            else:
                cells.append(f"{v:.5f}({e*1e5:.0f})" if key == "T_c" else f"{v:.3f}({e*1e3:.0f})")
        cell_text.append(cells)
    table = ax.table(cellText = cell_text, colLabels = ["", "Ising / exact"] + [s[0] for s in series.values()],
                     loc = "center", cellLoc = "center", colWidths = [0.2, 0.2, 0.2, 0.2, 0.2])
    table.auto_set_font_size(False)
    table.set_fontsize(8.5)
    table.scale(1.05, 1.7)
    ax.set_title(f"Fitted values (error in last digits), L ≥ {max(L_min, int(L_all.min()))}"
                 + ("\n$c$ fit over all L, shared $f$" if q == 2 else ""), fontsize = 10)

    scheme_name = "average of realization peaks" if scheme == "avgpk" else "peak of realization-averaged curves"
    fig.suptitle(rf"$q = {q}$ bimodal random bonds $J \in \{{{J1:g}, {J2:g}\}}$: peak-tracking FSS ({scheme_name})")
    fig.tight_layout()
    fig.savefig(out_png, dpi = 200)
    print(f"saved {out_png}")
