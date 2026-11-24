import os
import sys
import numpy as np
from scipy.optimize import curve_fit

'''
Log-corrected finite-size scaling fits for the uniform-J q = 4 Potts model, from the *_summary.csv
files of fss_histogram_analysis.py (each peak read from the run that converged on it; error
std/sqrt(unflagged workers)).

At q = 4 the leading behaviour carries multiplicative logarithms (marginal dilution operator):
    c      ~ L^(alpha/nu)  (ln L)^(-3/2),   alpha/nu = 1
    L^2chi ~ L^(gamma/nu)  (ln L)^(-1/8),   gamma/nu = 7/4
    <m^2>  ~ L^(-2beta/nu) (ln L)^(+1/8),   2 beta/nu = 1/4
    D      ~ L^(1/nu)      (ln L)^(-3/4),   1/nu = 3/2
For each observable y = A L^x (ln L)^p ..., fitted in log space (ln y, error sigma_y/y):
    power        ln y = a + x ln L                                   (x free, no log)
    lead log     ln y = a + x ln L + p0 ln ln L                      (x free, p fixed to exact p0)
    free log     ln y = a + x0 ln L + p ln ln L                      (x fixed to exact, p free)
    lead+sub     ln y = a + x ln L + p0 ln ln L + b ln ln L / ln L   (x, b free; subleading term)
    exact        ln y = a + x0 ln L + p0 ln ln L                     (amplitude only; chi2 tests the form)
The two-parameter fits use L >= Lmin (default 32); the three-parameter lead+sub fit uses all L.

Usage: python uniform_q4_log_fits.py C=<Cpeak_summary> chi=<chipeak_summary> D=<Dpeak_summary> [Lmin=32]
'''

observables = {
    # name: (summary column, transform y(L, value), exact x0, exact log power p0)
    "c":      ("C",   lambda L, v: v/L**2, 1.0,   -1.5),
    "L^2 chi": ("chi", lambda L, v: v*L**2, 1.75,  -0.125),
    "<m^2>":  ("M2",  lambda L, v: v,      -0.25,  0.125),
    "D":      ("D",   lambda L, v: v,      1.5,   -0.75),
}
peaks = {"C": "Cpk", "chi": "chipk", "D": "Dpk"}


def load(path, point):
    '''Returns L, {column: (mean, standard error)} at one peak.'''
    with open(path) as f:
        header = [line[2:].strip() for line in f if line.startswith("#")]
    names = header[-1].split(", ")
    counts_line = next(h for h in header if h.startswith("unflagged workers per L"))
    counts = dict(part.strip().split(" ", 1) for part in counts_line.split(":", 1)[1].split(";"))
    n = np.array(counts[point].split(), dtype = float)
    table = np.loadtxt(path, delimiter = ",")
    col = {name: table[:, i] for i, name in enumerate(names)}
    out = {k: (col[f"{k}_{point}"], col[f"{k}_{point}_std"]/np.sqrt(n)) for k in ("C", "chi", "M2", "D")}
    return col["L"], out


def weighted_fit(model, x, y, sigma, p0):
    popt, pcov = curve_fit(model, x, y, p0 = p0, sigma = sigma, absolute_sigma = True, maxfev = 20000)
    dof = len(y) - len(popt)
    chi2_red = np.sum(((y - model(x, *popt))/sigma)**2)/dof if dof > 0 else np.nan
    return popt, np.sqrt(np.diag(pcov)), chi2_red


if __name__ == "__main__":
    inputs = dict(arg.split("=", 1) for arg in sys.argv[1:])
    L_min = int(inputs.pop("Lmin", 32))
    print(f"q = 4 log-corrected fits; two-parameter fits over L >= {L_min}, lead+sub over all L")
    for label in peaks:
        print(f"{label} = {inputs[label]}")
    print("value +- error [chi2_red]; exponent x of L, log power p of ln L, subleading coefficient b")

    for label, point in peaks.items():
        L, data = load(inputs[label], point)
        print(f"\n{label} peak")
        for name, (column, transform, x0, p0) in observables.items():
            mean, err = data[column]
            y, sy = transform(L, mean), transform(L, err)
            lny, s = np.log(y), sy/y
            lnL = np.log(L)
            keep = L >= L_min
            k = keep

            (a, x), (_, x_e), c_pow = weighted_fit(lambda t, a, x: a + x*t, lnL[k], lny[k], s[k], (0, x0))
            (a, x_l), (_, x_l_e), c_lead = weighted_fit(lambda t, a, x: a + x*t + p0*np.log(t),
                                                        lnL[k], lny[k], s[k], (0, x0))
            (a, p), (_, p_e), c_free = weighted_fit(lambda t, a, p: a + x0*t + p*np.log(t),
                                                    lnL[k], lny[k], s[k], (0, p0))
            (a, x_s, b), (_, x_s_e, b_e), c_sub = weighted_fit(
                lambda t, a, x, b: a + x*t + p0*np.log(t) + b*np.log(t)/t, lnL, lny, s, (0, x0, 0))
            amp = np.sum((lny[k] - x0*lnL[k] - p0*np.log(lnL[k]))/s[k]**2)/np.sum(1/s[k]**2)
            c_exact = np.sum(((lny[k] - amp - x0*lnL[k] - p0*np.log(lnL[k]))/s[k])**2)/(k.sum() - 1)

            print(f"  {name:8s} exact x = {x0:+.4f}, p = {p0:+.4f}")
            print(f"    power      x = {x:+.4f} +- {x_e:.4f} [{c_pow:.2f}]")
            print(f"    lead log   x = {x_l:+.4f} +- {x_l_e:.4f} [{c_lead:.2f}]")
            print(f"    free log   p = {p:+.4f} +- {p_e:.4f} [{c_free:.2f}]")
            print(f"    lead+sub   x = {x_s:+.4f} +- {x_s_e:.4f}, b = {b:+.3f} +- {b_e:.3f} [{c_sub:.2f}]")
            print(f"    exact      [{c_exact:.2f}]")
