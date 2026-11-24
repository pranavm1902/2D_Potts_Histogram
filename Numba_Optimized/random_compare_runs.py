import sys
import numpy as np
from fss_analysis import fit

'''
Run-length check for two random_simulate.py peak runs (same q, J1, J2, method) that share some
disorder seeds, e.g. n_meas = 1e4 against n_meas = 1e5. Reads only the stored per-realization peaks
(L{L}_peaks: beta_peak, C, chi, M2, D at each realization's own peak, one worker per realization).

1. Paired comparison: for the realizations present in both runs (identical couplings), the mean
   of x_a/x_b - 1 over realizations and its standard error, per L and observable. A shift that
   changes sign with L tilts the fitted exponents.
2. Subset fits: 1/nu (D ~ L^(1/nu)), beta/nu (M2 ~ L^(-2 beta/nu)) and gamma/nu (L^2 chi ~
   L^(gamma/nu)) from the average of the stored peaks over a realization subset, over L >= Lmin
   (error std/sqrt(n)). Unlike random_fss_analysis.py, no edge-flagged peaks are dropped, so the
   values differ slightly from fits.txt; they are for comparing subsets with each other.
   Subsets: run b (all), run a on the shared seeds, run a on the seeds only in a, run a (all).

Usage: python random_compare_runs.py a=<npz> b=<npz> [Lmin=32]
'''

names = ["beta", "C", "chi", "M2", "D"]


def subset_fits(peaks, L_values):
    '''peaks: {L: (n, 5) array}. Returns {name: (value, error)} for 1/nu, beta/nu, gamma/nu.'''
    L = np.array(L_values, dtype = float)
    mean = np.array([peaks[l].mean(0) for l in L_values])
    err = np.array([peaks[l].std(0)/np.sqrt(len(peaks[l])) for l in L_values])
    inv_nu = fit(np.log(L), np.log(mean[:, 4]), err[:, 4]/mean[:, 4])
    two_beta = fit(np.log(L), np.log(mean[:, 3]), err[:, 3]/mean[:, 3])
    gamma = fit(np.log(L), np.log(L**2*mean[:, 2]), err[:, 2]/mean[:, 2])
    return {"1/nu": inv_nu[:2], "beta/nu": (-two_beta[0]/2, two_beta[1]/2), "gamma/nu": gamma[:2]}


if __name__ == "__main__":
    inputs = dict(arg.split("=", 1) for arg in sys.argv[1:])
    L_min = int(inputs.get("Lmin", 32))
    a, b = np.load(inputs["a"]), np.load(inputs["b"])
    L_values = sorted(int(k[1:].split("_")[0]) for k in a.files if k.endswith("_peaks"))
    print(f"a = {inputs['a']}")
    print(f"b = {inputs['b']}")

    shared, only_a, all_a, all_b = {}, {}, {}, {}
    print("paired comparison on shared seeds: mean of a/b - 1 +- standard error (sigma)")
    for L in L_values:
        seeds_a, seeds_b = a[f"L{L}_seeds"], b[f"L{L}_seeds"]
        peaks_a, peaks_b = a[f"L{L}_peaks"], b[f"L{L}_peaks"]
        common = np.intersect1d(seeds_a, seeds_b)
        in_a = np.isin(seeds_a, common)
        pa = peaks_a[in_a][np.argsort(seeds_a[in_a])]
        pb = peaks_b[np.isin(seeds_b, common)][np.argsort(seeds_b[np.isin(seeds_b, common)])]
        shared[L], only_a[L], all_a[L], all_b[L] = pa, peaks_a[~in_a], peaks_a, peaks_b
        cells = []
        for k, name in enumerate(names):
            rel = pa[:, k]/pb[:, k] - 1
            d, e = rel.mean(), rel.std(ddof = 1)/np.sqrt(len(rel))
            cells.append(f"{name} {100*d:+.2f}% +- {100*e:.2f}% ({d/e:+.1f})")
        r = np.corrcoef(pa[:, 0], pb[:, 0])[0, 1]
        print(f"  L = {L:3d} (n = {len(common)}): " + "; ".join(cells) + f"; beta_peak correlation {r:.2f}")

    fit_L = [L for L in L_values if L >= L_min]
    print(f"subset fits over L >= {L_min} (stored peaks, no edge drop)")
    subsets = [("b, all", all_b), ("a, shared seeds", shared), ("a, seeds only in a", only_a), ("a, all", all_a)]
    for label, peaks in subsets:
        n = len(peaks[fit_L[0]])
        if n < 2:
            print(f"  {label:20s} n = {n}: too few realizations")
            continue
        res = subset_fits({L: peaks[L] for L in fit_L}, fit_L)
        print(f"  {label:20s} n = {n:2d}: " + "; ".join(f"{k} = {v:.4f} +- {e:.4f}" for k, (v, e) in res.items()))
