import os
import sys
import datetime
import numpy as np

'''
Table of uniform-J autocorrelation times from uniform_autocorrelation.py outputs, one row per q,
read from <dir>/q{q}_m1e5.npz if it exists, else <dir>/q{q}_m1e4.npz (the longer series is
preferred). Columns (all in lattice sweeps, mean and std over the independent runs):
    q, n_meas of the series, tau_exp(E), std, tau_int(E), std, tau_exp(m^2), std, tau_int(m^2), std,
    N_eff = 1e4/(2 max tau_int): independent measurements in the 1e4-sweep production runs (run2)

Usage: python uniform_tau_table.py dir out_csv q=2,3,4
'''

if __name__ == "__main__":
    directory, out_csv = sys.argv[1], sys.argv[2]
    options = dict(arg.split("=", 1) for arg in sys.argv[3:])
    q_values = [int(x) for x in options["q"].split(",")]
    if os.path.exists(out_csv):
        raise FileExistsError(f"{out_csv} already exists; refusing to overwrite.")

    keys = ("tau_exp_E", "tau_int_E", "tau_exp_M2", "tau_int_M2")
    table = np.zeros((len(q_values), 2 + 2*len(keys) + 1))
    sources = []
    for i, q in enumerate(q_values):
        path = os.path.join(directory, f"q{q}_m1e5.npz")
        if not os.path.exists(path):
            path = os.path.join(directory, f"q{q}_m1e4.npz")
        data = np.load(path)
        table[i, 0], table[i, 1] = q, data["E"].shape[1]
        for k, key in enumerate(keys):
            table[i, 2 + 2*k] = np.mean(data[key])
            table[i, 3 + 2*k] = np.std(data[key])
        table[i, -1] = 1e4/(2*max(data["tau_int_E"].max(), data["tau_int_M2"].max()))
        sources.append(f"q = {q}: {path}, {data['E'].shape[0]} independent runs, beta = {data['beta'][0]!r}")

    columns = "q, n_meas, tau_exp_E, tau_exp_E_std, tau_int_E, tau_int_E_std, tau_exp_M2, tau_exp_M2_std, tau_int_M2, tau_int_M2_std, N_eff_1e4"
    header = "\n".join([
        "uniform J = 1, L = 128, at the L = 128 beta0 of each q's run2 C-peak run (uniform_autocorrelation.py)",
        "tau in lattice sweeps; mean and std over independent runs; tau_exp = first lag with rho < 1/e; tau_int windowed (W >= 6 tau_int)",
        "N_eff_1e4 = 1e4/(2 max tau_int): independent measurements per worker in a 1e4-sweep run",
        *sources,
        f"generated {datetime.date.today().isoformat()} by uniform_tau_table.py",
        columns,
    ])
    np.savetxt(out_csv, table, delimiter = ",", header = header, fmt = "%.2f")
    print(header)
    for row in table:
        print(", ".join(f"{v:.2f}" for v in row))
    print(f"saved {out_csv}")
