import os
import re
import sys
import textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

'''
Peak of the per-spin heat capacity c(beta) from the seed scans of gaussian_seed_scan.py, and a
figure of c vs beta for quick reference.

For each scan CSV (columns beta, e, m, c), prints the grid point with the largest c and, for every
half-width w in half_widths, a quadratic fit c = a (beta - b0)^2 + b (beta - b0) + const over the
points with |beta - beta_argmax| <= w. The fitted peak is beta_peak = b0 - b/(2a); its error comes
from the polyfit covariance (scaled by the residuals) by linear error propagation. The scatter of the
fitted peak over the half-widths shows how much the fit range matters. Each scan's header is printed
first, so the output names its inputs and their parameters.

The figure has one panel per scan: c vs beta, with the quadratic fit for the first half-width
drawn over its range (only where the fit range holds at least 5 points).

With style=print (for figures/Print) the figure gets a title naming the model, the disorder
realization and L (from the first scan's header), panel titles giving each scan's beta grid and
n_meas instead of its file name, and panel labels (a), (b), ... when there is more than one panel.
The printed output is the same in both styles.

Usage: python gaussian_seed_peak.py out_png scan1.csv [scan2.csv ...] [half_widths=0.0008,0.001,0.0012,0.0015]
                                    [style=default|print]
The figure format follows the extension of out_png (e.g. .svg). It is not overwritten if it exists.
'''

min_points = 5


def quadratic_peak(beta, c, center, half_width):
    '''Quadratic fit over |beta - center| <= half_width. Returns (beta_peak, error, n_points,
    residual rms, coefficients, b0), or None if fewer than min_points points are in range.'''
    sel = np.abs(beta - center) <= half_width
    if np.sum(sel) < min_points:
        return None
    b0 = center
    p, cov = np.polyfit(beta[sel] - b0, c[sel], 2, cov = True)
    peak = -p[1]/(2*p[0])
    gradient = np.array([p[1]/(2*p[0]**2), -1/(2*p[0]), 0.0])
    error = np.sqrt(gradient @ cov @ gradient)
    residual = c[sel] - np.polyval(p, beta[sel] - b0)
    return b0 + peak, error, int(np.sum(sel)), residual.std(), p, b0


if __name__ == "__main__":
    out_png = sys.argv[1]
    paths = [a for a in sys.argv[2:] if "=" not in a]
    options = dict(a.split("=", 1) for a in sys.argv[2:] if "=" in a)
    half_widths = [float(w) for w in options.pop("half_widths", "0.0008,0.001,0.0012,0.0015").split(",")]
    print_style = options.pop("style", "default") == "print"
    if options:
        raise ValueError(f"unknown options {list(options)}")
    if os.path.exists(out_png):
        raise FileExistsError(f"{out_png} already exists; refusing to overwrite.")

    fig, axes = plt.subplots(1, len(paths), figsize = (5*len(paths), 4), squeeze = False)

    for path, ax in zip(paths, axes[0]):
        with open(path) as f:
            header = [line[2:].rstrip() for line in f if line.startswith("#")]
        data = np.loadtxt(path, delimiter = ",")
        beta, c = data[:, 0], data[:, 3]
        idx = np.argmax(c)

        print(f"== {path}")
        print("\n".join(f"   {line}" for line in header))
        print(f"   grid maximum: beta = {beta[idx]:.6f}, c = {c[idx]:.4f} (index {idx} of {len(beta)}), "
              f"grid spacing = {beta[1] - beta[0]:.3e}")
        peaks = []
        for w in half_widths:
            result = quadratic_peak(beta, c, beta[idx], w)
            if result is None:
                print(f"   quadratic fit, half-width {w}: fewer than {min_points} points")
                continue
            peak, error, n, rms, p, b0 = result
            peaks.append(peak)
            print(f"   quadratic fit, half-width {w}: beta_peak = {peak:.6f} +- {error:.6f} "
                  f"({n} points, residual rms in c = {rms:.3f})")
        if peaks:
            print(f"   fitted beta_peak over half-widths: min {min(peaks):.6f}, max {max(peaks):.6f}")
        print()

        ax.plot(beta, c, "o", ms = 4, color = "C0", label = "scan")
        first = quadratic_peak(beta, c, beta[idx], half_widths[0])
        if first is not None:
            peak, error, n, rms, p, b0 = first
            x = np.linspace(beta[idx] - half_widths[0], beta[idx] + half_widths[0], 200)
            ax.plot(x, np.polyval(p, x - b0), "-", color = "C1",
                    label = f"quadratic fit (±{half_widths[0]})")
            ax.axvline(peak, color = "C1", ls = ":", lw = 1)
            result_line = f"peak {peak:.5f} ± {error:.5f}"
        else:
            result_line = f"grid max {beta[idx]:.5f}"
        if print_style:
            # beta grid and n_meas from the scan header
            center, spread = re.search(r"betas in (\S+) \* \(1 -\+ (\S+)\)", " ".join(header)).groups()
            n_meas = int(re.search(r"n_meas = (\d+)", " ".join(header)).group(1))
            ax.set_title(rf"$\beta \in {float(center):.4f}\,(1 \mp {spread})$, $n_{{\mathrm{{meas}}}} = 10^{{{np.log10(n_meas):.0f}}}$"
                         f"\n{result_line}", fontsize = 9)
        else:
            ax.set_title(f"{os.path.basename(path)}\n{result_line}", fontsize = 9)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        ax.set_xlabel(r"$\beta$")
        ax.set_ylabel(r"$c = C/L^2$ (per spin)")
        ax.legend(fontsize = 8)

    if print_style:
        with open(paths[0]) as f:
            first_header = [line[2:].rstrip() for line in f if line.startswith("#")]
        L = int(re.search(r"L = (\d+)", " ".join(first_header)).group(1))
        # wrapped to the figure width (about 75 characters per 5-inch panel at this size)
        fig.suptitle(textwrap.fill(f"{first_header[0]}, L = {L}: seed-β scan of c(β), direct Wolff MC",
                                   75*len(paths)), fontsize = 10)
        if len(paths) > 1:
            # panel labels (a), (b), ..., above the top-left corner of each panel
            for letter, ax in zip("abcdefgh", axes[0]):
                ax.text(-0.1, 1.06, f"({letter})", transform = ax.transAxes, fontsize = 13,
                        fontweight = "bold", ha = "right", va = "bottom")
    fig.tight_layout()
    fig.savefig(out_png, dpi = 150)
    print(f"saved {out_png}")
