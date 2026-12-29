"""
quantile/quantile_deciles.py -- stage 1 of PLAN_quantile_trends.md (local, not ADA).

Reads cat_outputs/quantile/box_share_ensemble_audit.npz (job 1275459): pi_t, the
cos(phi)-weighted share of Prosser's box in which the 21-diagnostic ensemble
signals CAT, at every 3-hourly step 1979-2020.

Per year tau the ~2,920 values of pi_t form a distribution G_tau. Two summaries
of it are fitted over the 42 years with the same linear trend as eq. (5) of the
supervisor note:
    the mean      F_tau       = (1/N_tau) sum_t pi_t   (= the existing trend series)
    the deciles   q_tau(theta) = G_tau^{-1}(theta), theta = 0.1, ..., 0.9  (Hazen)
and summarised by the relative change of eq. (6),
    Delta(theta) = fitted(2020) / fitted(1979) - 1,
with a Fieller 95 % interval (OLS errors; no serial-correlation correction yet).

Ten panels: the nine deciles and the mean, each with its 42 annual values and
fitted line. Output next to the input:
    cat_outputs/quantile/fig_deciles_<severity>.png / .pdf
    cat_outputs/quantile/deciles_trend_<severity>.csv

    python quantile/quantile_deciles.py                 # moderate (MOG)
    python quantile/quantile_deciles.py --severity severe
    python quantile/quantile_deciles.py --period extended   # 1979-2025

PERIOD (analysis_period.py). Every script in quantile/ takes --period:
replication (default) = 1979-2020, reads box_share_ensemble_audit.npz and writes
the file names it always wrote; extended = 1979-2025, reads
box_share_ensemble_audit_1979-2025.npz and appends _1979-2025 to every output, so
the note's figures are never overwritten. Years, axis labels, the 'fitted <last> /
fitted <first>' wording and the first/last-decade windows all follow the years in
the data file. The helpers for that (add_period_arg, load, year_ticks, OUT_ROOT)
live here and are shared by the other scripts.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
import numpy as np                                               # noqa: E402
from scipy import stats                                          # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT_ROOT = REPO / "cat_outputs" / "quantile"
DATA = OUT_ROOT / "box_share_ensemble_audit.npz"          # the replication period's file

import sys as _sys                                       # noqa: E402
if str(REPO) not in _sys.path:
    _sys.path.insert(0, str(REPO))
import analysis_period                                   # noqa: E402
DECILES = np.round(np.arange(0.1, 1.0, 0.1), 2)
LABEL = {"light": "LOG", "light_to_moderate": "LMOG", "moderate": "MOG",
         "moderate_to_severe": "MSOG", "severe": "SOG"}

# colours: reference palette, slot 1 (deciles) and slot 2 (the mean); text inks
C_DEC, C_MEAN = "#257de0", "#f47230"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


# ---------------------------------------------------------------- period helpers
def add_period_arg(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--period", choices=list(analysis_period.PERIODS),
                    default=analysis_period.DEFAULT,
                    help="replication = 1979-2020 (the quantile note, default), "
                         "extended = 1979-2025. Picks the input file; outputs of any "
                         "period other than replication get a _<start>-<end> suffix.")


def data_path(period: str) -> Path:
    a, b = analysis_period.PERIODS[period]
    suffix = analysis_period.Period(a, b, period).suffix
    return OUT_ROOT / f"box_share_ensemble_audit{suffix}.npz"


def load(period: str, data: str | None = None):
    """(npz, Period). The Period is read from the years IN THE FILE, so labels and
    file suffixes can never disagree with the data that was plotted."""
    path = Path(data) if data else data_path(period)
    if not path.exists():
        raise SystemExit(f"!! {path} not found. On ADA: sbatch --export=ALL,PERIOD={period} "
                         f"jobs/31_box_share_series.sbatch, then commit and pull the result.")
    z = np.load(path)
    P = analysis_period.from_years(z["year"])
    if data is None and P.name != period:
        raise SystemExit(f"!! {path.name} covers {P.start}-{P.end}, not the {period} period "
                         f"{analysis_period.PERIODS[period]}. Refusing.")
    print(f"data: {path.name}  ({P.start}-{P.end}, {P.n} years, period {P.name})")
    return z, P


def year_ticks(P, step: int = 10) -> list[int]:
    """Multiples of `step` inside the period: 1980, 1990, ... (step 20: 1980, 2000, 2020)."""
    first = -(-P.start // step) * step
    return list(range(first, P.end + 1, step))


def annual_summaries(pi: np.ndarray, year: np.ndarray):
    """Per year: deciles (Hazen), mean, and theta* = share of steps <= mean."""
    years = np.unique(year)
    q = np.empty((years.size, DECILES.size))
    mean = np.empty(years.size)
    theta_star = np.empty(years.size)
    for k, y in enumerate(years):
        v = pi[year == y]
        q[k] = np.quantile(v, DECILES, method="hazen")
        mean[k] = v.mean()
        theta_star[k] = (v <= mean[k]).mean()
    return years, q, mean, theta_star


def fit_with_fieller(x: np.ndarray, y: np.ndarray, level: float = 0.95) -> dict:
    """OLS y = a + b x; Delta = yhat(x_last)/yhat(x_first) - 1 with a Fieller
    interval for the ratio of the two fitted values (OLS covariance)."""
    X = np.column_stack([np.ones_like(x), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df = x.size - 2
    s2 = resid @ resid / df
    V = s2 * np.linalg.inv(X.T @ X)
    a = np.array([1.0, x[-1]])          # numerator: fitted last year
    b = np.array([1.0, x[0]])           # denominator: fitted first year
    N, D = a @ beta, b @ beta
    vaa, vbb, vab = a @ V @ a, b @ V @ b, a @ V @ b
    t = stats.t.ppf(0.5 + level / 2, df)
    # (N - R D)^2 <= t^2 (vaa - 2 R vab + R^2 vbb)
    A = D**2 - t**2 * vbb
    B = -2 * (N * D - t**2 * vab)
    C = N**2 - t**2 * vaa
    disc = B**2 - 4 * A * C
    if A > 0 and disc >= 0:
        r1, r2 = sorted(((-B - np.sqrt(disc)) / (2 * A), (-B + np.sqrt(disc)) / (2 * A)))
        lo, hi = r1 - 1, r2 - 1
    else:                               # denominator not bounded away from 0
        lo, hi = -np.inf, np.inf
    se_b = np.sqrt(V[1, 1])
    return dict(a=beta[0], b=beta[1], fit=X @ beta, delta=N / D - 1, lo=lo, hi=hi,
                t=beta[1] / se_b, dw=np.sum(np.diff(resid) ** 2) / (resid @ resid))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--severity", default="moderate", choices=list(LABEL))
    ap.add_argument("--data", default=None, help="explicit input file (overrides --period)")
    add_period_arg(ap)
    args = ap.parse_args()

    z, P = load(args.period, args.data)
    sevs = [str(s) for s in z["severities"]]
    pi = z["pi"][sevs.index(args.severity)]
    years, q, mean, theta_star = annual_summaries(pi, z["year"])
    x = years.astype(float)

    series = [(f"{th:.1f} quantile", q[:, m], C_DEC) for m, th in enumerate(DECILES)]
    series.append(("mean", mean, C_MEAN))
    fits = [fit_with_fieller(x, s[1]) for s in series]

    # ------------------------------------------------------------- table
    out_dir = Path(args.data).parent if args.data else OUT_ROOT
    csv = out_dir / f"deciles_trend_{args.severity}{P.suffix}.csv"
    with csv.open("w") as fh:
        fh.write(f"summary,level_{P.start}_pct,level_{P.end}_pct,delta,fieller_lo,fieller_hi,t_ols,dw\n")
        for (name, _, _), f in zip(series, fits):
            fh.write(f"{name},{f['fit'][0]*100:.5f},{f['fit'][-1]*100:.5f},{f['delta']:.4f},"
                     f"{f['lo']:.4f},{f['hi']:.4f},{f['t']:.3f},{f['dw']:.3f}\n")
    print(f"{LABEL[args.severity]}: mean sits at theta* = {theta_star.mean():.2f} "
          f"(range {theta_star.min():.2f}-{theta_star.max():.2f} over years)")
    for (name, _, _), f in zip(series, fits):
        print(f"  {name:<14} Delta {f['delta']:+6.1%}  [{f['lo']:+6.1%}, {f['hi']:+6.1%}]  "
              f"t {f['t']:5.2f}  DW {f['dw']:.2f}")

    # ------------------------------------------------------------- figure
    plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "font.family": "DejaVu Sans"})
    fig, axes = plt.subplots(2, 5, figsize=(12.5, 5.4), sharex=True)
    for ax, (name, y, col), f in zip(axes.flat, series, fits):
        ax.plot(x, y * 100, "o", ms=3.2, color=col, alpha=0.85, mec="white", mew=0.5, zorder=3)
        ax.plot(x, f["fit"] * 100, "-", lw=2, color=col, zorder=4)
        ax.set_title(name, loc="left", fontsize=9.5, color=INK,
                     fontweight="bold" if name == "mean" else "normal")
        ax.text(0.02, 0.97, f"Δ = {f['delta']:+.0%}\n[{f['lo']:+.0%}, {f['hi']:+.0%}]",
                transform=ax.transAxes, va="top", ha="left", fontsize=8.5, color=INK)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.set_xticks(year_ticks(P, 20))
        ax.margins(y=0.12)
    for ax in axes[:, 0]:
        ax.set_ylabel("share of box in CAT (%)")
    axes[1, 4].text(0.98, 0.03, f"mean sits at θ* ≈ {theta_star.mean():.2f}",
                    transform=axes[1, 4].transAxes, ha="right", va="bottom", fontsize=8, color=INK2)
    fig.suptitle(f"Within-year distribution of the turbulent box share, "
                 f"{LABEL[args.severity]}, ensemble of 21, {P.label}: "
                 f"annual deciles and mean with linear trend",
                 x=0.01, ha="left", fontsize=10.5, color=INK)
    fig.text(0.01, 0.005,
             "Each point: one year's quantile (Hazen) or mean of ~2,920 three-hourly values of the "
             f"cos(lat)-weighted box share.\nΔ: fitted {P.end} / fitted {P.start} − 1, Fieller 95 % interval "
             "under OLS errors (no serial-correlation correction). Own y-axis per panel.",
             fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.05, 1, 0.96))
    for ext in ("png", "pdf"):
        p = out_dir / f"fig_deciles_{args.severity}{P.suffix}.{ext}"
        fig.savefig(p, dpi=200 if ext == "png" else None)
        print("  ->", p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
