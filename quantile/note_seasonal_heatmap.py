"""
quantile/note_seasonal_heatmap.py -- seasonality and trend in one picture, all 42 years.

Monthly mean of the box share pi_t per year and calendar month (MOG):
  a  the level (% of the box), sequential colour scale;
  b  each month relative to its own 1979-1988 average, as a log ratio (diverging scale,
     halving and doubling equally far from 0), labelled in %.

    python quantile/note_seasonal_heatmap.py [--severity moderate] [--period extended]
(Panel b's reference is the first ten years of the data: 1979-1988 in both periods.)
Output: cat_outputs/quantile/note/fig_note_seasonal_heatmap_<severity>.pdf/.png
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap  # noqa: E402
import numpy as np                                               # noqa: E402

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("qd", HERE / "quantile_deciles.py")
qd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qd)

WIDTH = 140 / 25.4
MONTHS = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
# one hue light -> dark (sequential); two hues with a neutral midpoint (diverging)
SEQ = LinearSegmentedColormap.from_list("seq", ["#f2f6fc", "#9cc3ee", "#257de0", "#0d3f7a"])
DIV = LinearSegmentedColormap.from_list("div", ["#7a4ab8", "#c9b6e4", "#f2f2f2", "#f7b98f", "#d9531e", "#8a2c08"])
plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.edgecolor": qd.INK2, "xtick.color": qd.INK2, "ytick.color": qd.INK2,
                     "axes.labelcolor": qd.INK2, "font.family": "DejaVu Sans", "pdf.fonttype": 42})


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--severity", default="moderate")
    qd.add_period_arg(ap)
    args = ap.parse_args()
    z, P = qd.load(args.period)
    (b0, b1), _ = P.windows(10)
    t = z["time"].astype("datetime64[ns]")
    yr = t.astype("datetime64[Y]").astype(int) + 1970
    mo = t.astype("datetime64[M]").astype(int) % 12 + 1
    years = np.unique(yr)
    sevs = [str(s) for s in z["severities"]]
    pi = z["pi"][sevs.index(args.severity)]
    M = np.array([[pi[(yr == y) & (mo == m)].mean() for m in range(1, 13)] for y in years]) * 100
    base = M[(years >= b0) & (years <= b1)].mean(0)
    R = np.log(M / base)                       # log ratio: halving and doubling equally far from 0

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 0.72 * WIDTH))
    ext = (0.5, 12.5, years[-1] + 0.5, years[0] - 0.5)
    im1 = a1.imshow(M, aspect="auto", cmap=SEQ, extent=ext, interpolation="nearest",
                    vmin=0, vmax=np.percentile(M, 99))
    lim = np.log(2.5)
    im2 = a2.imshow(R, aspect="auto", cmap=DIV, extent=ext, interpolation="nearest",
                    norm=TwoSlopeNorm(vcenter=0, vmin=-lim, vmax=lim))
    a1.set_title("a  Share of the box in turbulence (%)", loc="left", color=qd.INK)
    a2.set_title(f"b  Change vs. same month {b0}–{b1}", loc="left", color=qd.INK)
    for ax in (a1, a2):
        ax.set_xticks(np.arange(1, 13), MONTHS)
        ax.set_yticks(qd.year_ticks(P, 10))
        ax.tick_params(length=2)
        for sp in ax.spines.values():
            sp.set_visible(False)
    c1 = fig.colorbar(im1, ax=a1, orientation="horizontal", fraction=0.05, pad=0.06)
    ticks = np.array([0.5, 0.75, 1, 1.5, 2])
    c2 = fig.colorbar(im2, ax=a2, orientation="horizontal", fraction=0.05, pad=0.06, ticks=np.log(ticks))
    c2.ax.set_xticklabels(["−50%", "−25%", "0", "+50%", "+100%"])
    for c in (c1, c2):
        c.outline.set_visible(False)
        c.ax.tick_params(labelsize=6.5, length=2)
    fig.tight_layout(pad=0.4, w_pad=1.4)
    out = qd.OUT_ROOT / "note"
    out.mkdir(exist_ok=True)
    for e in ("pdf", "png"):
        fig.savefig(out / f"fig_note_seasonal_heatmap_{args.severity}{P.suffix}.{e}", dpi=300 if e == "png" else None)
    print("range of panel a:", M.min().round(2), M.max().round(2),
          "| panel b ratio range", np.exp(R.min()).round(2), np.exp(R.max()).round(2), "(scale clips at 0.4 and 2.5)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
