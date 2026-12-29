"""
quantile/note_bimonthly_dots.py -- one picture of seasonality and change, no fitted trend.

x: the six two-month blocks (Dec-Jan = December of the previous year + January, so one
winter, labelled by its January; the first winter, 1979, is dropped), FM, AM, JJ, AS, ON.
Within each block one dot per year, spread from left (1979) to right (2020) and coloured
light (1979) to dark (2020). y: the mean share of the box in turbulence in that block and year.

    python quantile/note_bimonthly_dots.py [--severity moderate] [--period extended]
Output: cat_outputs/quantile/note/fig_note_bimonthly_dots_<severity>.pdf/.png
"""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
import numpy as np                                               # noqa: E402

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("qd", HERE / "quantile_deciles.py")
qd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qd)

WIDTH = 140 / 25.4
BLOCKS = {"Dec–Jan": (12, 1), "Feb–Mar": (2, 3), "Apr–May": (4, 5),
          "Jun–Jul": (6, 7), "Aug–Sep": (8, 9), "Oct–Nov": (10, 11)}
SEQ = LinearSegmentedColormap.from_list("seq", ["#c6dcf5", "#6aa7ea", "#257de0", "#0d3f7a"])
plt.rcParams.update({"font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7, "axes.edgecolor": qd.INK2, "xtick.color": qd.INK2,
                     "ytick.color": qd.INK2, "axes.labelcolor": qd.INK2,
                     "font.family": "DejaVu Sans", "pdf.fonttype": 42})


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
    sevs = [str(s) for s in z["severities"]]
    pi = z["pi"][sevs.index(args.severity)]
    norm = Normalize(years[0], years[-1])
    spread = 0.72                                   # width of a block's year-axis on the x scale

    fig, ax = plt.subplots(figsize=(WIDTH, 0.5 * WIDTH))
    for b, (name, ms) in enumerate(BLOCKS.items()):
        sel = np.isin(mo, ms)
        ys = years[1:] if name == "Dec–Jan" else years          # no December 1978
        v = np.array([pi[sel & (byear == y)].mean() for y in ys]) * 100
        xpos = b + (ys - years.mean()) / (years[-1] - years[0]) * spread
        ax.scatter(xpos, v, c=ys, cmap=SEQ, norm=norm, s=9, edgecolors="white", linewidths=0.3, zorder=3)
    ax.set_xticks(range(len(BLOCKS)), list(BLOCKS))
    ax.set_xlim(-0.55, len(BLOCKS) - 0.45)
    ax.set_ylim(bottom=0)
    ax.set_ylabel("share of box (%)")
    ax.tick_params(axis="x", length=0)
    ax.grid(axis="y", color=qd.GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=SEQ), ax=ax, fraction=0.035, pad=0.02,
                      ticks=qd.year_ticks(P, 10))
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6.5, length=2)
    fig.tight_layout(pad=0.4)
    out = qd.OUT_ROOT / "note"
    out.mkdir(exist_ok=True)
    for e in ("pdf", "png"):
        fig.savefig(out / f"fig_note_bimonthly_dots_{args.severity}{P.suffix}.{e}", dpi=300 if e == "png" else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
