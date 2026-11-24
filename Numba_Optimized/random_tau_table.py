import os
import sys
import datetime
import numpy as np

'''
Table of autocorrelation times from random_autocorrelation.py outputs: one row per r = J2/J1, one
column per q. Each cell is the mean over realizations of tau_exp(E) (first lag where the energy
autocorrelation drops below 1/e, in sweeps), read from <dir>/q{q}_r{r}_m1e5.npz if it exists, else
<dir>/q{q}_r{r}_m1e4.npz (the longer series is preferred).

Writes out_csv (np.savetxt): first column r, then one column per q. Also prints, per cell, the
source file and the mean, std over realizations and max of tau_exp and tau_int for E and m^2.

Usage: python random_tau_table.py dir out_csv q=3,5,6 r=2,5
'''

if __name__ == "__main__":
    directory, out_csv = sys.argv[1], sys.argv[2]
    options = dict(arg.split("=", 1) for arg in sys.argv[3:])
    q_values = [int(x) for x in options["q"].split(",")]
    r_values = [int(x) for x in options["r"].split(",")]
    if os.path.exists(out_csv):
        raise FileExistsError(f"{out_csv} already exists; refusing to overwrite.")

    table = np.zeros((len(r_values), len(q_values) + 1))
    table[:, 0] = r_values
    sources = []
    for i, r in enumerate(r_values):
        for j, q in enumerate(q_values):
            path = os.path.join(directory, f"q{q}_r{r}_m1e5.npz")
            if not os.path.exists(path):
                path = os.path.join(directory, f"q{q}_r{r}_m1e4.npz")
            data = np.load(path)
            table[i, j + 1] = np.mean(data["tau_exp_E"])
            sources.append(f"q = {q}, r = {r}: {path}, n_meas = {data['E'].shape[1]}, "
                           f"{data['E'].shape[0]} realizations")
            cells = [f"{k} mean {np.mean(data[k]):.2f} std {np.std(data[k]):.2f} max {np.max(data[k]):.2f}"
                     for k in ("tau_exp_E", "tau_int_E", "tau_exp_M2", "tau_int_M2")]
            print(f"q = {q}, r = {r} ({os.path.basename(path)}): " + "; ".join(cells))

    header = "\n".join([
        "mean over realizations of tau_exp(E), in lattice sweeps, at each realization's C-peak beta, L = 128",
        "tau_exp = first lag where the normalized energy autocorrelation drops below 1/e (random_autocorrelation.py)",
        "rows: r = J2/J1 (bimodal, J1 = 1); columns: q",
        *sources,
        f"generated {datetime.date.today().isoformat()} by random_tau_table.py",
        "r, " + ", ".join(f"q={q}" for q in q_values),
    ])
    np.savetxt(out_csv, table, delimiter = ",", header = header, fmt = "%.2f")
    print(f"saved {out_csv}")
