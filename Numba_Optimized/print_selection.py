import sys
import numpy as np

'''
Reliability cut for the figures in figures/Print: a run is included if it has more than n_min
independent measurements per worker at L = 128 (the largest L, where tau is longest).

Independent measurements per worker = n_meas/(2 tau_int,max), from the uniform-J autocorrelation
table (uniform_tau_table.py output, tau_table.csv): its N_eff_1e4 column is 1e4/(2 tau_int,max) for
each q, with tau_int,max the largest tau_int over the independent autocorrelation runs and over E
and m^2, at L = 128 and at the L = 128 beta0 of that q's run-2 C-peak run. For a run with n_meas
sweeps it is scaled as N_eff_1e4*n_meas/1e4. n_meas is read from each run's CSV header
("# n_therm = ..., n_meas = ..., meas_steps = ..."). With meas_steps > 1 the histogram is filled every
meas_steps sweeps; that spacing is far below tau_int here, so the independent count is still set by
the n_meas sweeps.

Random-bond runs (one worker per realization): give the run's L = 128 autocorrelation npz
(random_autocorrelation.py / gaussian_autocorrelation.py output) as a fourth field. tau_int,max is
then the largest tau_int over its realizations and over E and m^2 (tau_int_E, tau_int_M2 in the npz),
and independent measurements per realization = n_meas/(2 tau_int,max). Without the fourth field the
uniform-J table is used as above.

Usage: python print_selection.py tau_table.csv q:label:run_csv[:tau_npz] [...] [n_min=100]
'''


if __name__ == "__main__":
    tau_csv = sys.argv[1]
    runs = [a.split(":", 3) for a in sys.argv[2:] if not a.startswith("n_min=")]
    options = dict(a.split("=", 1) for a in sys.argv[2:] if a.startswith("n_min="))
    n_min = float(options.get("n_min", 100))

    table = np.loadtxt(tau_csv, delimiter = ",", comments = "#")
    with open(tau_csv) as f:
        columns = [line[2:].strip() for line in f if line.startswith("#")][-1].split(", ")
    N_eff_1e4 = {int(row[columns.index("q")]): row[columns.index("N_eff_1e4")] for row in table}

    print(f"tau table: {tau_csv}")
    print(f"criterion: independent measurements per worker at L = 128 > {n_min:g}")
    print(" q  run                                   n_meas  meas_steps  tau_int,max(L=128)  independent/worker  included  tau source")
    for run in runs:
        q, label, path = int(run[0]), run[1], run[2]
        with open(path) as f:
            line = [l for l in f if l.startswith("#") and "n_meas" in l][0]
        settings = dict(item.strip().split(" = ") for item in line[1:].split(","))
        n_meas, meas_steps = int(settings["n_meas"]), int(settings["meas_steps"])
        if len(run) == 4:
            tau = np.load(run[3])
            tau_max = max(np.nanmax(tau["tau_int_E"]), np.nanmax(tau["tau_int_M2"]))
            independent, source = n_meas/(2*tau_max), run[3]
        else:
            tau_max = 1e4/(2*N_eff_1e4[q])
            independent, source = N_eff_1e4[q]*n_meas/1e4, f"{tau_csv} (q = {q})"
        print(f" {q}  {label:36s}  {n_meas:6d}  {meas_steps:10d}  {tau_max:18.2f}  "
              f"{independent:18.1f}  {'yes' if independent > n_min else 'no':8s}  {source}")
