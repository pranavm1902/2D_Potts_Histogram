import os
import sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from fss_histogram_analysis import analyse_file
from fss_plot_peaks import series, exact_color, power_fit
from fss_analysis import fit

'''
Heat capacity c = C/L^2 (per spin) vs L for the q = 4 uniform-J peak runs, with the power-law fits of
fss_plot_peaks.py and the q = 4 theory curve including its logarithmic corrections.

Data and fits exactly as in fss_plot_peaks.py: each peak from its own run (C, chi, D), edge-flagged
workers dropped, error bars std/sqrt(unflagged workers), and a weighted log-log power law
c ~ L^(alpha/nu) over L >= Lmin (default 32; hollow points are excluded from the fit).

Theory (Salas & Sokal, J. Stat. Phys. 88, 567 (1997), Eq. 3.23), at criticality:
    C ~ L (ln L)^(-3/2) [1 - (3/4) ln ln L / ln L + k'/ln L + ...]
The power alpha/nu = 1, the log power -3/2 and the ln ln L coefficient -3/4 (= 3a'/(2a^2)) are
universal; k' and the overall amplitude are not. Drawn (grey), each with its amplitude anchored at
the C-peak value at the largest L, as the exact-slope lines in fss_plot_peaks.py:
    dashed : pure power law L^1 (no corrections)
    dotted : L (ln L)^(-3/2)                                  (first log correction)
    solid  : L (ln L)^(-3/2) [1 - (3/4) ln ln L / ln L]       (first two log corrections)
The nonuniversal k'/ln L term is not included. Printed: the fitted alpha/nu at each peak, and the
effective exponent of each theory curve, i.e. its own log-log slope fitted over the same sizes
L >= Lmin (unweighted, at the simulated L), for comparison with the fitted alpha/nu.

With mode=kfit the figure instead shows, per peak, a fit of the log-corrected form with alpha/nu = 1
and the universal pieces fixed and only the amplitude A and the nonuniversal k' free,
    c = A L (ln L)^(-3/2) [1 - (3/4) ln ln L / ln L + k'/ln L],
over every L (including L = 24, to keep 3 degrees of freedom with 5 sizes). The model is linear in
(A, A k'), so it is a weighted linear least-squares fit (curve_fit, absolute_sigma); k' = (A k')/A
with its error propagated from the covariance. Printed per peak: A, k', reduced chi^2 and dof, and
for comparison a free power law c ~ L^(alpha/nu) (also two parameters) over the same L.

Usage: python fss_plot_q4_logcorr.py out_svg C=<npz> chi=<npz> D=<npz> [Lmin=<L>] [mode=theory|kfit]
The figure is not overwritten if it exists.
'''


def theory(L, terms):
    '''q = 4 specific-heat shape (no amplitude) with 0, 1 or 2 log-correction terms.'''
    lnL = np.log(L)
    shape = L.astype(float)
    if terms >= 1:
        shape = shape*lnL**(-1.5)
    if terms >= 2:
        shape = shape*(1 - 0.75*np.log(lnL)/lnL)
    return shape


if __name__ == "__main__":
    out_svg = sys.argv[1]
    inputs = dict(arg.split("=", 1) for arg in sys.argv[2:])
    L_min = int(inputs.pop("Lmin", 32))
    mode = inputs.pop("mode", "theory")
    if os.path.exists(out_svg):
        raise FileExistsError(f"{out_svg} already exists; refusing to overwrite.")

    data = {}
    for label, point in (("C", "Cpk"), ("chi", "chipk"), ("D", "Dpk")):
        L, values, _ = analyse_file(4, inputs[label])
        C = values[f"C_{point}"]
        n = np.sum(~np.isnan(C), 1)
        data[point] = (L, np.nanmean(C, 1)/L**2, np.nanstd(C, 1)/np.sqrt(n)/L**2)

    if mode == "kfit":
        from scipy.optimize import curve_fit
        fig, ax = plt.subplots(figsize = (6.5, 5))
        L_all = data["Cpk"][0]
        L_line = np.geomspace(L_all.min()*0.9, L_all.max()*1.1, 200)
        f = lambda L: theory(L, 2)
        g = lambda L: L*np.log(L)**(-2.5)
        print("q = 4 heat capacity c = C/L^2; fit c = A L (ln L)^(-3/2) [1 - (3/4) ln ln L/ln L + k'/ln L], all L")
        for point, (name, color, marker) in series.items():
            L, c, c_err = data[point]
            popt, pcov = curve_fit(lambda L, A, B: A*f(L) + B*g(L), L, c, p0 = (c[-1]/f(L[-1:])[0], 0.0),
                                   sigma = c_err, absolute_sigma = True)
            A, B = popt
            k = B/A
            gradient = np.array([-B/A**2, 1/A])
            k_err = np.sqrt(gradient @ pcov @ gradient)
            dof = len(L) - 2
            chi2_red = np.sum(((c - A*f(L) - B*g(L))/c_err)**2)/dof
            ax.errorbar(L, c, yerr = c_err, fmt = marker, ms = 7, color = color, capsize = 3, label = name)
            ax.plot(L_line, A*f(L_line) + B*g(L_line), color = color, lw = 2, ls = "-",
                    label = rf"fit: $k' = {k:.2f} \pm {k_err:.2f}$, $\chi^2_\nu = {chi2_red:.2f}$")
            print(f"  {name:10s} A = {A:.4f} +- {np.sqrt(pcov[0, 0]):.4f}, k' = {k:.3f} +- {k_err:.3f}, "
                  f"chi2_red = {chi2_red:.2f} ({dof} dof)")
            x, x_err, chi2_power = fit(np.log(L), np.log(c), c_err/c)
            print(f"  {'':10s} for comparison, free power law c ~ L^(alpha/nu) over the same L: alpha/nu = {x:.3f} +- {x_err:.3f}, "
                  f"chi2_red = {chi2_power:.2f} ({dof} dof)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks(L_all)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
            axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs = (1.0, 2.0, 5.0)))
        ax.set_xlabel(r"$L$")
        ax.set_ylabel(r"$c = C/L^2$ (per spin)")
        ax.set_title(r"$q = 4$: fit $AL(\ln L)^{-3/2}[1 - \frac{3}{4}\ln\ln L/\ln L + k'/\ln L]$, "
                     r"$\alpha/\nu = 1$ fixed, all $L$", fontsize = 9)
        ax.legend(fontsize = 7.5)
        fig.tight_layout()
        fig.savefig(out_svg, dpi = 200)
        print(f"saved {out_svg}")
        sys.exit(0)

    fig, ax = plt.subplots(figsize = (6.5, 5))
    L_all = data["Cpk"][0]
    L_line = np.geomspace(L_all.min()*0.9, L_all.max()*1.1, 200)
    print(f"q = 4 heat capacity c = C/L^2; fits over L >= {L_min}")
    for point, (name, color, marker) in series.items():
        L, c, c_err = data[point]
        keep = L >= L_min
        ax.errorbar(L[keep], c[keep], yerr = c_err[keep], fmt = marker, ms = 7, color = color, capsize = 3, label = name)
        if (~keep).any():
            ax.errorbar(L[~keep], c[~keep], yerr = c_err[~keep], fmt = marker, ms = 7, mfc = "none", color = color, capsize = 3)
        A, x, x_err = power_fit(L[keep], c[keep], c_err[keep])
        L_fit = L_line[L_line >= L[keep].min()*0.9]
        ax.plot(L_fit, A*L_fit**x, color = color, lw = 2, ls = "-")
        print(f"  {name:10s} fitted alpha/nu = {x:.3f} +- {x_err:.3f}")

    L_c, c_c, _ = data["Cpk"]
    keep = L_all >= L_min
    curves = [(0, "--", r"$L^{1}$ (no corrections)"),
              (1, ":", r"$L(\ln L)^{-3/2}$"),
              (2, "-", r"$L(\ln L)^{-3/2}\,[1 - \frac{3}{4}\,\ln\ln L/\ln L]$")]
    for terms, ls, label in curves:
        amplitude = c_c[-1]/theory(L_c[-1:], terms)[0]
        slope = np.polyfit(np.log(L_all[keep]), np.log(theory(L_all[keep], terms)), 1)[0]
        ax.plot(L_line, amplitude*theory(L_line, terms), color = exact_color, ls = ls, lw = 1.4,
                label = f"theory {label}, effective slope {slope:.3f}")
        print(f"  theory with {terms} log-correction term(s): effective alpha/nu over L >= {L_min} = {slope:.3f}")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(L_all)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        axis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(subs = (1.0, 2.0, 5.0)))
    ax.set_xlabel(r"$L$")
    ax.set_ylabel(r"$c = C/L^2$ (per spin)")
    ax.set_title(r"$q = 4$ heat capacity: power-law fits vs log-corrected theory (amplitudes at C peak, largest $L$)",
                 fontsize = 9)
    ax.legend(fontsize = 7.5)
    fig.tight_layout()
    fig.savefig(out_svg, dpi = 200)
    print(f"saved {out_svg}")
