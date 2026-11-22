import os
import sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from fss_analysis import exact, fit, fit_peak_shift, peak_shift

'''
Full finite-size analysis for one or more q = const datasets, printed side by side and plotted.

Each dataset is given as label=peak_csv,beta_c_csv where
    peak_csv   : fss_simulate.py output (C peak, method = "C")
    beta_c_csv : fss_critical_point.py measure_at_beta output (values at the exact beta_c)

Analysis per dataset:
    1. T_peak(L) = T_c + a L^(-1/nu) from the C peaks, over all L and over L > L_min_cut
    2. c_max = C/L^2 at the C peak vs ln L (q = 2) or L^(alpha/nu)
    3. At beta_c: per-spin chi = L^2 chi ~ L^(gamma/nu), <m^2> ~ L^(-2 beta/nu)
    4. gamma = (gamma/nu) nu and beta = (beta/nu) nu using nu from step 1 (all L), and with exact nu
Fits are weighted by std/sqrt(parallel_workers).

Usage: python fss_compare.py q out_png parallel_workers label=peak_csv,beta_c_csv [label=...]
'''

style = "/Users/pranav/Library/CloudStorage/OneDrive-Stanford/Personal/mplstylesheets/custom.mplstyle"
if os.path.exists(style):
    plt.style.use(style)

series_colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
exact_color = "#555555"
L_min_cut = 24
nu_exact = {2: 1.0, 3: 5/6, 4: 2/3}


def analyse(q, peak, at_bc, sem):
    '''Returns a dict of fitted quantities (value, error) for one dataset.'''
    out = {}
    L, beta, beta_std, C = peak[:, 0], peak[:, 1], peak[:, 2], peak[:, 3]
    C_std = peak[:, 4]

    for key, mask in [("all", np.ones(len(L), dtype = bool)), ("cut", L > L_min_cut)]:
        (T_c, a, inv_nu), (T_c_err, a_err, inv_nu_err), chi2_red = fit_peak_shift(L[mask], beta[mask], beta_std[mask]*sem)
        out[f"T_c_{key}"] = (T_c, T_c_err)
        out[f"nu_{key}"] = (1/inv_nu, inv_nu_err/inv_nu**2)
        out[f"shift_{key}"] = (T_c, a, inv_nu, chi2_red)

    c, c_err = C/L**2, C_std*sem/L**2
    if q == 2:
        A, A_err, _ = fit(np.log(L), c, c_err)
        out["c_slope"] = (A, A_err)
    else:
        m, m_err, _ = fit(np.log(L), np.log(c), c_err/c)
        out["c_slope"] = (m, m_err)

    Lb, chi, chi_std, M2, M2_std = at_bc[:, 0], at_bc[:, 5], at_bc[:, 6], at_bc[:, 7], at_bc[:, 8]
    chi_full = chi*Lb**2
    g, g_err, _ = fit(np.log(Lb), np.log(chi_full), chi_std*sem/chi)
    m, m_err, _ = fit(np.log(Lb), np.log(M2), M2_std*sem/M2)
    out["gamma_nu"] = (g, g_err)
    out["beta_nu"] = (-m/2, m_err/2)

    nu, nu_err = out["nu_all"]
    for name, ratio in [("gamma", out["gamma_nu"]), ("beta", out["beta_nu"])]:
        out[name] = (ratio[0]*nu, np.hypot(ratio[1]*nu, ratio[0]*nu_err))
        out[f"{name}_nu_exact"] = (ratio[0]*nu_exact[q], ratio[1]*nu_exact[q])
    return out


if __name__ == "__main__":
    q = int(sys.argv[1])
    out_png = sys.argv[2]
    n_workers = int(sys.argv[3])
    sem = 1/np.sqrt(n_workers)

    if os.path.exists(out_png):
        raise FileExistsError(f"{out_png} already exists; refusing to overwrite.")

    datasets = []
    for arg in sys.argv[4:]:
        label, paths = arg.split("=", 1)
        peak_path, bc_path = paths.split(",")
        datasets.append((label, np.loadtxt(peak_path, delimiter = ","), np.loadtxt(bc_path, delimiter = ",")))

    alpha_nu, gamma_nu, beta_nu = exact[q]
    T_c_exact = 1/np.log(1 + np.sqrt(q))
    c_exact = 8/np.pi*np.log(1 + np.sqrt(2))**2/4 if q == 2 else alpha_nu
    ref = {"T_c_all": T_c_exact, "T_c_cut": T_c_exact, "nu_all": nu_exact[q], "nu_cut": nu_exact[q],
           "c_slope": c_exact, "gamma_nu": gamma_nu, "beta_nu": beta_nu,
           "gamma": gamma_nu*nu_exact[q], "beta": beta_nu*nu_exact[q],
           "gamma_nu_exact": gamma_nu*nu_exact[q], "beta_nu_exact": beta_nu*nu_exact[q]}
    names = {"T_c_all": "T_c (peak shift, all L)", "T_c_cut": f"T_c (peak shift, L > {L_min_cut})",
             "nu_all": "nu (peak shift, all L)", "nu_cut": f"nu (peak shift, L > {L_min_cut})",
             "c_slope": "c_max slope vs ln L" if q == 2 else "alpha/nu (c_max)",
             "gamma_nu": "gamma/nu (at beta_c)", "beta_nu": "beta/nu (at beta_c)",
             "gamma": "gamma (fitted nu)", "beta": "beta (fitted nu)",
             "gamma_nu_exact": "gamma (exact nu)", "beta_nu_exact": "beta (exact nu)"}

    results = [(label, analyse(q, peak, at_bc, sem)) for label, peak, at_bc in datasets]

    header = f"{'q = ' + str(q):<30}{'exact':>10}" + "".join(f"{label:>30}" for label, _ in results)
    print(header)
    for key in names:
        row = f"{names[key]:<30}{ref[key]:>10.4f}"
        for _, res in results:
            v, e = res[key]
            row += f"{v:.4f} +- {e:.4f} ({abs(v - ref[key])/e:.1f} sig)".rjust(30)
        print(row)

    # Figure: 4 panels comparing datasets
    fig, axes = plt.subplots(2, 2, figsize = (11, 8.5))
    ax_T, ax_c, ax_chi, ax_m = axes.ravel()
    ax_T.axhline(T_c_exact, color = exact_color, ls = "--", lw = 1.2, label = rf"exact $T_c = {T_c_exact:.5f}$")

    for (label, peak, at_bc), (_, res), color in zip(datasets, results, series_colors):
        L, beta = peak[:, 0], peak[:, 1]
        T, T_err = 1/beta, peak[:, 2]*sem/beta**2
        T_c, a, inv_nu, _ = res["shift_all"]
        L_fine = np.geomspace(L.min()*0.9, 1e5, 300)
        ax_T.plot(1/L_fine, peak_shift(L_fine, T_c, a, inv_nu), color = color, lw = 2)
        ax_T.errorbar(1/L, T, yerr = T_err, fmt = "o", ms = 6, color = color, capsize = 3,
                      label = rf"{label}: $T_c = {T_c:.4f}$, $\nu = {1/inv_nu:.3f}$")

        c, c_err = peak[:, 3]/L**2, peak[:, 4]*sem/L**2
        ax_c.errorbar(L, c, yerr = c_err, fmt = "o", ms = 6, color = color, capsize = 3, label = label)

        Lb = at_bc[:, 0]
        chi_full, chi_err = at_bc[:, 5]*Lb**2, at_bc[:, 6]*sem*Lb**2
        ax_chi.errorbar(Lb, chi_full, yerr = chi_err, fmt = "o", ms = 6, color = color, capsize = 3,
                        label = rf"{label}: $\gamma/\nu = {res['gamma_nu'][0]:.3f}$")
        M2, M2_err = at_bc[:, 7], at_bc[:, 8]*sem
        ax_m.errorbar(Lb, M2, yerr = M2_err, fmt = "o", ms = 6, color = color, capsize = 3,
                      label = rf"{label}: $\beta/\nu = {res['beta_nu'][0]:.3f}$")

    # Exact-slope reference lines, anchored to the last dataset's largest L
    L_ref = np.geomspace(20, 140, 50)
    L_ticks = datasets[-1][1][:, 0]
    _, peak0, bc0 = datasets[-1]
    Lmax = bc0[-1, 0]
    ax_chi.plot(L_ref, bc0[-1, 5]*Lmax**2*(L_ref/Lmax)**gamma_nu, color = exact_color, ls = "--", lw = 1.2,
                label = rf"exact slope ${gamma_nu:.3f}$")
    ax_m.plot(L_ref, bc0[-1, 7]*(L_ref/Lmax)**(-2*beta_nu), color = exact_color, ls = "--", lw = 1.2,
              label = rf"exact slope $-2\beta/\nu = {-2*beta_nu:.3f}$")
    if q == 2:
        c_last = peak0[-1, 3]/peak0[-1, 0]**2
        ax_c.plot(L_ref, c_last + c_exact*np.log(L_ref/peak0[-1, 0]), color = exact_color, ls = "--", lw = 1.2,
                  label = rf"exact slope $A = {c_exact:.4f}$")
        ax_c.set_xscale("log")
        ax_c.set_ylabel(r"$c_{\max} = C_{\max}/L^2$")
    else:
        ax_c.plot(L_ref, peak0[-1, 3]/peak0[-1, 0]**2*(L_ref/peak0[-1, 0])**alpha_nu, color = exact_color,
                  ls = "--", lw = 1.2, label = rf"exact slope $\alpha/\nu = {alpha_nu:.3f}$")
        ax_c.set_xscale("log"); ax_c.set_yscale("log")
        ax_c.set_ylabel(r"$c_{\max} = C_{\max}/L^2$")

    ax_T.set_xlim(-0.002, 1/L.min()*1.1)
    ax_T.set_xlabel(r"$1/L$"); ax_T.set_ylabel(r"$T_{\mathrm{peak}}$  [$J$]")
    ax_T.set_title(r"C-peak temperature, fit $T_c + aL^{-1/\nu}$")
    ax_c.set_xlabel(r"$L$"); ax_c.set_title(r"Heat capacity at the C peak")
    ax_chi.set_xscale("log"); ax_chi.set_yscale("log")
    ax_chi.set_xlabel(r"$L$"); ax_chi.set_ylabel(r"$L^2\chi$ (per-spin $\chi$)")
    ax_chi.set_title(r"Susceptibility at exact $\beta_c$")
    ax_m.set_xscale("log"); ax_m.set_yscale("log")
    ax_m.set_xlabel(r"$L$"); ax_m.set_ylabel(r"$\langle m^2 \rangle$")
    ax_m.set_title(r"$\langle m^2 \rangle$ at exact $\beta_c$")
    for ax in (ax_c, ax_chi, ax_m):
        ax.set_xticks(L_ticks)
        ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for ax in axes.ravel():
        ax.legend(fontsize = 8)
    fig.suptitle(rf"$q = {q}$ finite-size scaling")
    fig.tight_layout()
    fig.savefig(out_png, dpi = 200)
    print(f"saved {out_png}")
