"""
quantile/seasonal_cycle.py -- does the seasonal cycle of CAT change shape?

Prosser (2023) finds spring (MAM) the season with the strongest trend. This
asks the finer question: per calendar month, how much did the box share pi
change 1979->2020, and does the cycle keep its shape (all months scaled
alike) or does the calm part of the year (April-May at 200 hPa) fill in?

Input: cat_outputs/quantile/box_share_ensemble_audit.npz (job 1275459).
Per year and calendar month: the mean of pi over that month's 3-hourly steps.
Trend and relative change exactly as for the annual series (eq. 5-6 of the
supervisor note), Fieller 95 % intervals under OLS errors.

    python quantile/seasonal_cycle.py                     # figure for MOG
    python quantile/seasonal_cycle.py --severity severe
    python quantile/seasonal_cycle.py --period extended   # 1979-2025, outputs get _1979-2025
Output (cat_outputs/quantile/):
    fig_seasonal_cycle_<severity>.png / .pdf
    seasonal_cycle.csv          all five severities, per month
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
import numpy as np                                               # noqa: E402

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("qd", HERE / "quantile_deciles.py")
qd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qd)

MONTHS = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]


def monthly_means(pi, yr, mo, years):
    """(n_years, 12): mean of pi over each calendar month of each year."""
    return np.array([[pi[(yr == y) & (mo == m)].mean() for m in range(1, 13)] for y in years])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--severity", default="moderate", choices=list(qd.LABEL))
    qd.add_period_arg(ap)
    args = ap.parse_args()

    z, P = qd.load(args.period)
    EARLY, LATE = P.windows(10)          # (1979, 1988), (2011, 2020) for the replication period
    e_tag = f"{EARLY[0]}_{str(EARLY[1])[2:]}"
    l_tag = f"{LATE[0]}_{str(LATE[1])[2:]}"
    t = z["time"].astype("datetime64[ns]")
    yr = t.astype("datetime64[Y]").astype(int) + 1970
    mo = t.astype("datetime64[M]").astype(int) % 12 + 1
    years = np.unique(yr)
    x = years.astype(float)
    sevs = [str(s) for s in z["severities"]]
    out = qd.OUT_ROOT

    res = {}
    with (out / f"seasonal_cycle{P.suffix}.csv").open("w") as fh:
        fh.write(f"severity,month,level_{e_tag}_pct,level_{l_tag}_pct,delta,fieller_lo,fieller_hi,t_ols,dw\n")
        for s in sevs:
            M = monthly_means(z["pi"][sevs.index(s)], yr, mo, years)
            fits = [qd.fit_with_fieller(x, M[:, m]) for m in range(12)]
            ann = qd.fit_with_fieller(x, M.mean(1))
            e = M[(years >= EARLY[0]) & (years <= EARLY[1])].mean(0)
            l = M[(years >= LATE[0]) & (years <= LATE[1])].mean(0)
            res[s] = (M, fits, ann, e, l)
            for m, f in enumerate(fits):
                fh.write(f"{s},{m+1},{e[m]*100:.5f},{l[m]*100:.5f},{f['delta']:.4f},"
                         f"{f['lo']:.4f},{f['hi']:.4f},{f['t']:.3f},{f['dw']:.3f}\n")
            print(f"{qd.LABEL[s]:<5} annual {ann['delta']:+.0%} | "
                  + " ".join(f"{f['delta']:+4.0%}" for f in fits))

    M, fits, ann, e, l = res[args.severity]
    print(f"\n{qd.LABEL[args.severity]}: calmest/busiest decade-mean month ratio "
          f"{e.min()/e.max():.2f} ({EARLY[0]}-{str(EARLY[1])[2:]}) -> {l.min()/l.max():.2f} "
          f"({LATE[0]}-{str(LATE[1])[2:]})")

    # ------------------------------------------------------------- figure
    plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": qd.INK2,
                         "xtick.color": qd.INK2, "ytick.color": qd.INK2,
                         "axes.labelcolor": qd.INK2, "font.family": "DejaVu Sans"})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.0))
    mm = np.arange(1, 13)

    a1.plot(mm, e * 100, "-o", color=qd.INK2, lw=2, ms=4.5, mec="white", mew=0.8)
    a1.plot(mm, l * 100, "-o", color=qd.C_DEC, lw=2, ms=4.5, mec="white", mew=0.8)
    a1.annotate(f"{EARLY[0]}–{EARLY[1]}", (4.5, e[3:5].mean() * 100), xytext=(0, -14),
                textcoords="offset points", ha="center", color=qd.INK2, fontsize=8.5)
    a1.annotate(f"{LATE[0]}–{LATE[1]}", (9, l[8] * 100), xytext=(-6, 10),
                textcoords="offset points", ha="right", color=qd.C_DEC, fontsize=8.5)
    a1.set_ylim(bottom=0)
    a1.set_ylabel("share of box in CAT (%), decade mean")
    a1.set_title("a  Seasonal cycle, first and last decade", loc="left", fontsize=9.5, color=qd.INK)

    d = np.array([f["delta"] for f in fits]) * 100
    lo = np.array([f["lo"] for f in fits]) * 100
    hi = np.array([f["hi"] for f in fits]) * 100
    a2.axhspan(ann["lo"] * 100, ann["hi"] * 100, color=qd.C_MEAN, alpha=0.13, lw=0, zorder=1)
    a2.axhline(ann["delta"] * 100, color=qd.C_MEAN, lw=2, zorder=2)
    a2.axhline(0, color=qd.INK2, lw=0.8, zorder=2)
    a2.vlines(mm, lo, hi, color=qd.C_DEC, lw=1.2, alpha=0.55, zorder=3)
    a2.plot(mm, d, "o", ms=5.5, color=qd.C_DEC, mec="white", mew=0.8, zorder=4)
    a2.text(12.4, ann["delta"] * 100, f"whole year\n{ann['delta']:+.0%}", va="center",
            ha="left", fontsize=8, color=qd.INK, clip_on=False)
    a2.set_ylabel(f"fitted change {P.start}→{P.end} (%)")
    a2.set_title("b  Fitted change per calendar month, with 95 % interval", loc="left",
                 fontsize=9.5, color=qd.INK)

    for ax in (a1, a2):
        ax.set_xticks(mm, MONTHS)
        ax.set_xlim(0.5, 12.5)
        ax.grid(axis="y", color=qd.GRID, lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    fig.suptitle(f"Seasonal cycle of the turbulent box share and its change, "
                 f"{qd.LABEL[args.severity]}, ensemble of 21, {P.label}",
                 x=0.01, ha="left", fontsize=10.5, color=qd.INK)
    fig.text(0.01, 0.01,
             "Per year and month: mean of the 3-hourly cos(lat)-weighted share of Prosser's box above "
             f"threshold. Δ = fitted {P.end} / fitted {P.start} − 1, linear trend over {P.n} years;\nFieller 95 % "
             "intervals under OLS errors, pointwise, no serial-correlation or multiple-testing "
             "correction (12 months tested). Orange: the whole-year series.",
             fontsize=7.5, color=qd.INK2)
    fig.tight_layout(rect=(0, 0.08, 0.97, 0.93))
    for ext in ("png", "pdf"):
        p = out / f"fig_seasonal_cycle_{args.severity}{P.suffix}.{ext}"
        fig.savefig(p, dpi=200 if ext == "png" else None)
        print("  ->", p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
