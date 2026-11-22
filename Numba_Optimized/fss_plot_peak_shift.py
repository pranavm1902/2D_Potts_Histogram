import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from fss_analysis import fit_peak_shift, peak_shift

'''
Plots the C-peak temperatures T_peak(L) = 1/beta_peak from fss_simulate.py output, together with
the fits T_peak(L) = T_c + a L^(-1/nu) over all L and over L > L_min_cut.
Error bars are the standard error over workers, std/sqrt(parallel_workers).

Usage: python fss_plot_peak_shift.py q data_path out_path [parallel_workers]
'''

style = "/Users/pranav/Library/CloudStorage/OneDrive-Stanford/Personal/mplstylesheets/custom.mplstyle"
if os.path.exists(style):
    plt.style.use(style)

colors = {"data": "#2a78d6", "fit_all": "#eb6834", "fit_cut": "#1baf7a", "exact": "#555555"}
L_min_cut = 24

if __name__ == "__main__":
    q = int(sys.argv[1])
    data = np.loadtxt(sys.argv[2], delimiter = ",")
    out_path = sys.argv[3]
    n_workers = int(sys.argv[4]) if len(sys.argv) > 4 else 8

    if os.path.exists(out_path):
        raise FileExistsError(f"{out_path} already exists; refusing to overwrite.")

    L, beta, beta_std = data[:, 0], data[:, 1], data[:, 2]
    beta_err = beta_std/np.sqrt(n_workers)
    T = 1/beta
    T_err = beta_err/beta**2
    T_c_exact = 1/np.log(1 + np.sqrt(q))

    cut = L > L_min_cut
    fits = [("all L", np.ones_like(cut), colors["fit_all"]),
            (f"L > {L_min_cut}", cut, colors["fit_cut"])]

    L_fine = np.geomspace(L.min()*0.9, 1e4, 400)

    fig, axes = plt.subplots(1, 2, figsize = (11, 4.2))

    for ax, x_of_L, xlabel in [(axes[0], lambda l: l, r"$L$"),
                               (axes[1], lambda l: 1/l, r"$1/L$")]:

        ax.axhline(T_c_exact, color = colors["exact"], ls = "--", lw = 1.2,
                   label = rf"exact $T_c = {T_c_exact:.5f}$")

        for label, mask, color in fits:
            (T_c, a, inv_nu), (T_c_err, a_err, inv_nu_err), chi2_red = fit_peak_shift(L[mask], beta[mask], beta_err[mask])
            nu, nu_err = 1/inv_nu, inv_nu_err/inv_nu**2
            ax.plot(x_of_L(L_fine), peak_shift(L_fine, T_c, a, inv_nu), color = color, lw = 2,
                    label = rf"fit {label}: $T_c = {T_c:.4f} \pm {T_c_err:.4f}$, $\nu = {nu:.3f} \pm {nu_err:.3f}$")
            ax.axhline(T_c, color = color, ls = ":", lw = 1)

        ax.errorbar(x_of_L(L), T, yerr = T_err, fmt = "o", ms = 6, color = colors["data"],
                    capsize = 3, zorder = 3, label = r"$T_{\mathrm{peak}}(L)$ from $C_{\max}$")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(r"$T_{\mathrm{peak}}$  [$J$]")

    axes[0].set_xscale("log")
    axes[0].set_xlim(20, 1e4)
    axes[0].set_title(rf"$q = {q}$: C-peak temperature vs $L$")
    axes[1].set_xlim(-0.002, 1/L.min()*1.1)
    axes[1].set_title(r"vs $1/L$ ($\nu = 1$ would be a straight line)")
    axes[0].legend(fontsize = 8, loc = "upper right")

    fig.tight_layout()
    fig.savefig(out_path, dpi = 200)
    print(f"saved {out_path}")
