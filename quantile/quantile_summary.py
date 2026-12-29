"""
quantile/quantile_summary.py -- stage 2 of PLAN_quantile_trends.md (local, not ADA).

One picture for all five severities: the fitted 1979->2020 relative change
Delta(theta) of each within-year quantile of the box share pi_t, against theta,
with the mean's Delta as a horizontal reference line. A flat curve on the
line = the whole distribution scales up proportionally.

Same data, quantile definition (Hazen), trend and Fieller interval as
quantile/quantile_deciles.py, whose functions it imports.

    python quantile/quantile_summary.py [--period extended]
Output (with _1979-2025 appended for --period extended):
    cat_outputs/quantile/fig_quantile_summary.png / .pdf
    cat_outputs/quantile/quantile_summary.csv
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

THETAS = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])


def main() -> int:
    ap = argparse.ArgumentParser()
    qd.add_period_arg(ap)
    args = ap.parse_args()
    z, P = qd.load(args.period)
    sevs = [str(s) for s in z["severities"]]
    year = z["year"]
    years = np.unique(year)
    x = years.astype(float)

    rows, results = [], {}
    for s in sevs:
        pi = z["pi"][sevs.index(s)]
        q = np.array([np.quantile(pi[year == y], THETAS, method="hazen") for y in years])
        mean = np.array([pi[year == y].mean() for y in years])
        theta_star = np.mean([(pi[year == y] <= m).mean() for y, m in zip(years, mean)])
        fq = [qd.fit_with_fieller(x, q[:, m]) for m in range(THETAS.size)]
        fm = qd.fit_with_fieller(x, mean)
        results[s] = (fq, fm, theta_star)
        for th, f in zip(THETAS, fq):
            rows.append((s, f"{th:g}", f))
        rows.append((s, "mean", fm))

    out = qd.OUT_ROOT
    with (out / f"quantile_summary{P.suffix}.csv").open("w") as fh:
        fh.write(f"severity,summary,level_{P.start}_pct,level_{P.end}_pct,delta,fieller_lo,fieller_hi,t_ols,dw\n")
        for s, name, f in rows:
            fh.write(f"{s},{name},{f['fit'][0]*100:.5f},{f['fit'][-1]*100:.5f},{f['delta']:.4f},"
                     f"{f['lo']:.4f},{f['hi']:.4f},{f['t']:.3f},{f['dw']:.3f}\n")

    # ---------------------------------------------------------------- print
    for s in sevs:
        fq, fm, ts = results[s]
        cells = " ".join(f"{f['delta']:+5.0%}" for f in fq)
        print(f"{qd.LABEL[s]:<5} mean {fm['delta']:+4.0%} (theta* {ts:.2f}) | {cells}")

    # ---------------------------------------------------------------- figure
    plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": qd.INK2,
                         "xtick.color": qd.INK2, "ytick.color": qd.INK2,
                         "axes.labelcolor": qd.INK2, "font.family": "DejaVu Sans"})
    fig, axes = plt.subplots(1, 5, figsize=(13, 3.9))
    for ax, s in zip(axes, sevs):
        fq, fm, ts = results[s]
        d = np.array([f["delta"] for f in fq]) * 100
        lo = np.array([f["lo"] for f in fq]) * 100
        hi = np.array([f["hi"] for f in fq]) * 100
        # the mean: band and line
        ax.axhspan(fm["lo"] * 100, fm["hi"] * 100, color=qd.C_MEAN, alpha=0.13, lw=0, zorder=1)
        ax.axhline(fm["delta"] * 100, color=qd.C_MEAN, lw=2, zorder=2)
        # the quantiles: interval bars, curve, points
        # y-range from the point estimates, not from the widest interval; bars that
        # run past the top are cut and marked with their upper end
        top = max(d.max(), fm["hi"] * 100) * 1.3
        cut = hi > top
        ax.vlines(THETAS, lo, np.minimum(hi, top), color=qd.C_DEC, lw=1.2, alpha=0.55, zorder=3)
        for th, h in zip(THETAS[cut], hi[cut]):
            ax.annotate(f"↑ {h:.0f}", (th, top), xytext=(3, -2), textcoords="offset points",
                        ha="left", va="top", fontsize=7.5, color=qd.INK2)
        ax.plot(THETAS, d, "-", color=qd.C_DEC, lw=2, zorder=4)
        ax.plot(THETAS, d, "o", ms=4.5, color=qd.C_DEC, mec="white", mew=0.8, zorder=5)
        ax.axvline(ts, color=qd.INK2, lw=0.8, ls=":", zorder=1)
        ax.set_title(qd.LABEL[s], loc="left", fontsize=10, color=qd.INK, fontweight="bold")
        ax.set_title(f"mean {fm['delta']:+.0%}", loc="right", fontsize=8.5, color=qd.INK)
        ax.set_xlim(0, 1)
        ax.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9])
        ax.grid(axis="y", color=qd.GRID, lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.set_ylim(0, top)
    axes[0].set_ylabel(f"fitted change {P.start}→{P.end} (%)")
    fig.supxlabel("quantile θ of the within-year distribution of the box share",
                  fontsize=8.5, color=qd.INK2, y=0.115)
    # one legend, in words, for the two encodings
    h_q = plt.Line2D([], [], color=qd.C_DEC, lw=2, marker="o", ms=4.5, mec="white")
    h_m = plt.Line2D([], [], color=qd.C_MEAN, lw=2)
    h_s = plt.Line2D([], [], color=qd.INK2, lw=0.8, ls=":")
    fig.legend([h_q, h_m, h_s],
               ["quantile θ, with 95 % interval", "mean, with 95 % band",
                "θ* = where the mean sits in the distribution"],
               loc="upper right", ncol=3, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.995, 0.955))
    fig.suptitle(f"Fitted {P.label} change of each quantile of the turbulent box share, "
                 "by severity (ensemble of 21)", x=0.01, ha="left", fontsize=10.5, color=qd.INK)
    fig.text(0.01, 0.01,
             "Per year: quantiles (Hazen) and mean of ~2,920 three-hourly values of the "
             f"cos(lat)-weighted share of Prosser's box above threshold. Linear trend over {P.n} years; "
             f"Δ = fitted {P.end} / fitted {P.start} − 1.\nFieller 95 % intervals under OLS errors, pointwise, "
             "no serial-correlation correction (Durbin–Watson 1.2–1.6), so they are too narrow. "
             "Own y-axis per panel; bars cut at the top carry their upper end.", fontsize=7.5, color=qd.INK2)
    fig.tight_layout(rect=(0, 0.12, 1, 0.9))
    for ext in ("png", "pdf"):
        p = out / f"fig_quantile_summary{P.suffix}.{ext}"
        fig.savefig(p, dpi=200 if ext == "png" else None)
        print("  ->", p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
