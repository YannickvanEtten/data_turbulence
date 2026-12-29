"""Trend + Fieller interval for the first-to-last-year relative change (fitted x[-1] /
fitted x[0] - 1, so 1979->2020 or 1979->2025 depending on the data), under OLS errors and
under Prais-Winsten AR(1) errors (two-step: rho from the OLS residuals).
The PW version reproduces MEMO_PREP_2026-11-16 (ensemble mean: LOG [+5.3, +33.2],
MOG [+18.2, +64.5], SOG [+30.2, +97.1]; PW t 2.92 / 4.13 / 4.77)."""
import numpy as np
from scipy import stats


def _fieller(beta, V, a, b, df, level):
    N, D = a @ beta, b @ beta
    t = stats.t.ppf(0.5 + level / 2, df)
    A = D**2 - t**2 * (b @ V @ b)
    B = -2 * (N * D - t**2 * (a @ V @ b))
    C = N**2 - t**2 * (a @ V @ a)
    disc = B**2 - 4 * A * C
    if A > 0 and disc >= 0:
        r1, r2 = sorted(((-B - np.sqrt(disc)) / (2 * A), (-B + np.sqrt(disc)) / (2 * A)))
        return r1 - 1, r2 - 1
    return -np.inf, np.inf


def trend(x, y, level=0.95, pw=True):
    x = np.asarray(x, float); y = np.asarray(y, float); n = x.size
    X = np.column_stack([np.ones(n), x])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ beta
    rho = float(e[1:] @ e[:-1] / (e @ e))
    a, b = np.array([1.0, x[-1]]), np.array([1.0, x[0]])
    out = dict(a=beta[0], b=beta[1], fit=X @ beta, delta=(a @ beta) / (b @ beta) - 1, rho=rho,
               dw=float(np.sum(np.diff(e) ** 2) / (e @ e)))
    V_ols = (e @ e / (n - 2)) * np.linalg.inv(X.T @ X)
    out["lo_ols"], out["hi_ols"] = _fieller(beta, V_ols, a, b, n - 2, level)
    out["t_ols"] = beta[1] / np.sqrt(V_ols[1, 1])
    if pw:
        P = np.eye(n) - rho * np.eye(n, k=-1)
        P[0, 0] = np.sqrt(1 - rho**2)
        Xs, ys = P @ X, P @ y
        bp = np.linalg.lstsq(Xs, ys, rcond=None)[0]
        es = ys - Xs @ bp
        Vp = (es @ es / (n - 2)) * np.linalg.inv(Xs.T @ Xs)
        out["delta_pw"] = (a @ bp) / (b @ bp) - 1
        out["lo_pw"], out["hi_pw"] = _fieller(bp, Vp, a, b, n - 2, level)
        out["t_pw"] = bp[1] / np.sqrt(Vp[1, 1])
    return out
