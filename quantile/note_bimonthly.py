"""
quantile/note_bimonthly.py -- the share of the box in turbulence per two-month block, 1979-2020.

Six blocks covering the year: Dec-Jan (December of the previous year + January: one
winter, labelled by its January; 1980-2020, as there is no December 1978),
FM, AM, JJ, AS, ON. Per block and year: the mean of pi_t over its 3-hourly steps; linear
trend and relative change (as eq. 5-6), OLS Fieller 95 % interval. Dashed: the path the
block would have followed had it grown by the same percentage as the whole year.
Shared y-axis, so the seasonal levels can be compared between panels.

    python quantile/note_bimonthly.py [--severity moderate] [--period extended]
Output: cat_outputs/quantile/note/fig_note_bimonthly_<severity>.pdf/.png (+ numbers on stdout)
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
import numpy as np                                               # noqa: E402

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("qd", HERE / "quantile_deciles.py")
qd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qd)
sys.path.insert(0, str(HERE))
from pw_fieller import trend                                     # noqa: E402

WIDTH = 140 / 25.4
BLOCKS = {"Dec–Jan": (12, 1), "Feb–Mar": (2, 3), "Apr–May": (4, 5),
          "Jun–Jul": (6, 7), "Aug–Sep": (8, 9), "Oct–Nov": (10, 11)}
plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 7.5, "axes.labelsize": 7.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.edgecolor": qd.INK2, "xtick.color": qd.INK2, "ytick.color": qd.INK2,
                     "axes.labelcolor": qd.INK2, "font.family": "DejaVu Sans", "pdf.fonttype": 42})


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--severity", default="moderate")
    qd.add_period_arg(ap)
    args = ap.parse_args()
    z, P = qd.load(args.period)
    t = z["time"].astype("datetime64[ns]")
    yr = t.astype("datetime64[Y]").astype(int) + 1970
    mo = t.astype("datetime64[M]").astype(int) % 12 + 1
    years = np.unique(yr)
    byear = np.where(mo == 12, yr + 1, yr)            # Dec(Y-1) + Jan(Y) = one winter, labelled Y
    x = years.astype(float)
    sevs = [str(s) for s in z["severities"]]
    pi = z["pi"][sevs.index(args.severity)]
    year_fit = trend(x, np.array([pi[yr == y].mean() for y in years]), pw=False)
    dy = year_fit["delta"]
    print(f"whole year: {dy:+.1%} [{year_fit['lo_ols']:+.1%}, {year_fit['hi_ols']:+.1%}]")

    ymax = 0.0
    fig, axes = plt.subplots(3, 2, figsize=(WIDTH, 0.82 * WIDTH), sharex=True, sharey=True)
    for ax, (name, ms) in zip(axes.flat, BLOCKS.items()):
        sel = np.isin(mo, ms)
        ys = years[1:] if name == "Dec–Jan" else years          # no December 1978
        xs = ys.astype(float)
        v = np.array([pi[sel & (byear == y)].mean() for y in ys])
        f = trend(xs, v)
        print(f"{name}: level {f['fit'][0]*100:.3f} -> {f['fit'][-1]*100:.3f} %  Delta {f['delta']:+.1%} "
              f"OLS [{f['lo_ols']:+.1%}, {f['hi_ols']:+.1%}] t {f['t_ols']:.2f} | AR1 t {f['t_pw']:.2f}")
        ymax = max(ymax, v.max() * 100)
        ax.plot(xs, v * 100, "o", ms=2.4, color=qd.C_DEC, alpha=0.85, mec="white", mew=0.3, zorder=3)
        ax.plot(xs, f["fit"] * 100, "-", lw=1.5, color=qd.C_DEC, zorder=4)
        y0 = f["fit"][0]
        ax.plot(xs, y0 * (1 + dy * (xs - xs[0]) / (x[-1] - x[0])) * 100, "--", lw=1.1, color=qd.C_MEAN, zorder=4)
        ax.set_title(f"{name}:  Δ = {f['delta']:+.0%}  [{f['lo_ols']:+.0%}, {f['hi_ols']:+.0%}]",
                     loc="left", color=qd.INK)
        ax.set_xticks(qd.year_ticks(P, 10))
        ax.grid(axis="y", color=qd.GRID, lw=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0, 0].set_ylim(0, ymax * 1.06)
    for ax in axes[:, 0]:
        ax.set_ylabel("share of box (%)")
    fig.tight_layout(pad=0.4, h_pad=0.7, w_pad=1.2)
    out = qd.OUT_ROOT / "note"
    out.mkdir(exist_ok=True)
    for e in ("pdf", "png"):
        fig.savefig(out / f"fig_note_bimonthly_{args.severity}{P.suffix}.{e}", dpi=300 if e == "png" else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
