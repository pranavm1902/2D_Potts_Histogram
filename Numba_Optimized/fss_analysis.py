import sys
import numpy as np
from scipy.optimize import curve_fit

'''
Finite-size scaling fits for the output of fss_simulate.py, compared against exact 2D Potts exponents.

At the C peak (inside the critical window, beta_peak - beta_c ~ L^(-1/nu)):
    c_max = C/L^2       ~ L^(alpha/nu)     (q = 2: alpha = 0, so c_max ~ A ln L + B)
    per-spin chi = L^2 chi ~ L^(gamma/nu)
    <m^2>               ~ L^(-2 beta/nu)

Fits are weighted by the standard error over workers, std/sqrt(parallel_workers).

Usage: python fss_analysis.py q data_path [parallel_workers]
'''

# exact exponents: (alpha/nu, gamma/nu, beta/nu)
exact = {2: (0.0, 7/4, 1/8),
         3: (2/5, 26/15, 2/15),
         4: (1.0, 7/4, 1/8)}


def line(x, m, c):
    return m*x + c


def fit(x, y, sigma):
    '''Weighted fit of y = m x + c. Returns (m, m_err, reduced chi^2).'''
    popt, pcov = curve_fit(line, x, y, sigma = sigma, absolute_sigma = True)
    chi2_red = np.sum(((y - line(x, *popt))/sigma)**2)/(len(x) - 2)
    return popt[0], np.sqrt(pcov[0, 0]), chi2_red


def peak_shift(L, T_c, a, inv_nu):
    return T_c + a*L**(-inv_nu)


def fit_peak_shift(L, beta, beta_err):
    '''Fits T_peak(L) = T_c + a L^(-1/nu) in temperature T = 1/beta.
    Returns (popt, perr, reduced chi^2) with popt = (T_c, a, 1/nu).'''
    T = 1/beta
    T_err = beta_err/beta**2
    p0 = (T[-1], (T[0] - T[-1])*L[0], 1.0)
    popt, pcov = curve_fit(peak_shift, L, T, p0 = p0, sigma = T_err, absolute_sigma = True, maxfev = 20000)
    chi2_red = np.sum(((T - peak_shift(L, *popt))/T_err)**2)/(len(L) - 3)
    return popt, np.sqrt(np.diag(pcov)), chi2_red


def report(name, measured, err, expected, chi2_red):
    n_sigma = abs(measured - expected)/err
    print(f"{name:<22} fit = {measured: .4f} +- {err:.4f}   exact = {expected: .4f}   "
          f"|dev| = {n_sigma:.1f} sigma   chi2_red = {chi2_red:.2f}")


if __name__ == "__main__":
    q = int(sys.argv[1])
    data = np.loadtxt(sys.argv[2], delimiter = ",")
    n_workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8

    L, beta, beta_std, C, C_std, chi, chi_std, M2, M2_std = data.T
    sem = 1/np.sqrt(n_workers)
    alpha_nu, gamma_nu, beta_nu = exact[q]
    lnL = np.log(L)

    print(f"q = {q}, beta_c exact = {np.log(1 + np.sqrt(q)):.6f}")
    for row in data:
        print(f"  L = {int(row[0]):4d}  beta_peak = {row[1]:.6f} +- {row[2]*sem:.1e}")

    # Peak shift: T_peak(L) - T_c ~ L^(-1/nu)
    nu_exact = {2: 1.0, 3: 5/6, 4: 2/3}[q]
    T_c_exact = 1/np.log(1 + np.sqrt(q))
    (T_c, a, inv_nu), (T_c_err, a_err, inv_nu_err), chi2_red = fit_peak_shift(L, beta, beta_std*sem)
    nu, nu_err = 1/inv_nu, inv_nu_err/inv_nu**2
    print(f"{'T_c (peak shift)':<22} fit = {T_c: .5f} +- {T_c_err:.5f}   exact = {T_c_exact: .5f}   "
          f"|dev| = {abs(T_c - T_c_exact)/T_c_err:.1f} sigma   chi2_red = {chi2_red:.2f}")
    print(f"{'nu (peak shift)':<22} fit = {nu: .4f} +- {nu_err:.4f}   exact = {nu_exact: .4f}   "
          f"|dev| = {abs(nu - nu_exact)/nu_err:.1f} sigma   (a = {a:.3f} +- {a_err:.3f})")

    # Heat capacity per spin
    c = C/L**2
    c_err = C_std*sem/L**2
    if q == 2:
        A, A_err, chi2_red = fit(lnL, c, c_err)
        print(f"{'c_max vs ln L (q=2)':<22} slope A = {A:.4f} +- {A_err:.4f}   "
              f"(alpha = 0 => linear in ln L; exact Onsager A = {8/np.pi*np.log(1+np.sqrt(2))**2/4:.4f})"
              f"   chi2_red = {chi2_red:.2f}")
    else:
        m, m_err, chi2_red = fit(lnL, np.log(c), c_err/c)
        report("alpha/nu  (c_max)", m, m_err, alpha_nu, chi2_red)

    # Susceptibility
    chi_full = chi*L**2
    chi_err = chi_std*sem*L**2
    m, m_err, chi2_red = fit(lnL, np.log(chi_full), chi_err/chi_full)
    report("gamma/nu  (L^2 chi)", m, m_err, gamma_nu, chi2_red)

    # <m^2>
    M2_err = M2_std*sem
    m, m_err, chi2_red = fit(lnL, np.log(M2), M2_err/M2)
    report("-2beta/nu (<m^2>)", m, m_err, -2*beta_nu, chi2_red)
