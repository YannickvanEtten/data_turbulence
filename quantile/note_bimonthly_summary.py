"""
quantile/note_bimonthly_summary.py -- change per two-month block for all five severities.

Blocks: Dec-Jan (December of the previous year + January, one winter, 1980-2020), Feb-Mar,
Apr-May, Jun-Jul, Aug-Sep, Oct-Nov (1979-2020). Per block, severity and year the mean of
pi_t; linear trend and relative change Delta (as eq. 5-6), OLS Fieller 95 % interval.

Two display options:
  A  fig_note_bimonthly_change.pdf/.png        one panel per severity (like fig_note_quantile_change):
                                               Delta per block with interval, whole year as orange line
  B  fig_note_bimonthly_ratio.pdf/.png         one panel: Delta(block) / Delta(year), one line per
                                               severity (light LOG -> dark SOG); 1 = grew like the year
    python quantile/note_bimonthly_summary.py [--period extended]   (extended: outputs get _1979-2025)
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
SHORT = ["DJ", "FM", "AM", "JJ", "AS", "ON"]
NAMES = {"light": "LOG", "light_to_moderate": "LMOG", "moderate": "MOG",
         "moderate_to_severe": "MSOG", "severe": "SOG"}
SEV_COL = ["#a9cbf2", "#6aa7ea", "#257de0", "#1a5aa8", "#0d3f7a"]   # one hue, light -> dark
plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "axes.edgecolor": qd.INK2, "xtick.color": qd.INK2, "ytick.color": qd.INK2,
                     "axes.labelcolor": qd.INK2, "font.family": "DejaVu Sans", "pdf.fonttype": 42})


def tidy(ax):
    ax.grid(axis="y", color=qd.GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def main() -> int:
    ap = argparse.ArgumentParser()
    qd.add_period_arg(ap)
    args = ap.parse_args()
    z, P = qd.load(args.period)
    suf = P.suffix
    t = z["time"].astype("datetime64[ns]")
    yr = t.astype("datetime64[Y]").astype(int) + 1970
    mo = t.astype("datetime64[M]").astype(int) % 12 + 1
    byear = np.where(mo == 12, yr + 1, yr)
    years = np.unique(yr)
    sevs = [str(s) for s in z["severities"]]
    res = {}
    for s in sevs:
        pi = z["pi"][sevs.index(s)]
        fy = trend(years.astype(float), np.array([pi[yr == y].mean() for y in years]), pw=False)
        fb = []
        for name, ms in BLOCKS.items():
            ys = years[1:] if name == "Dec–Jan" else years
            sel = np.isin(mo, ms)
            fb.append(trend(ys.astype(float), np.array([pi[sel & (byear == y)].mean() for y in ys]), pw=False))
        res[s] = (fy, fb)
        print(f"{NAMES[s]:<5} year {fy['delta']:+.0%} | " + "  ".join(
            f"{k} {f['delta']:+.0%} [{f['lo_ols']:+.0%},{f['hi_ols']:+.0%}]" for k, f in zip(SHORT, fb)))
    out = qd.OUT_ROOT / "note"
    out.mkdir(exist_ok=True)
    xb = np.arange(len(BLOCKS))

    # ---------------------------------------------- option A: one panel per severity
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 0.66 * WIDTH))
    for ax, s in zip(axes.flat, sevs):
        fy, fb = res[s]
        d = np.array([f["delta"] for f in fb]) * 100
        lo = np.array([f["lo_ols"] for f in fb]) * 100
        hi = np.array([f["hi_ols"] for f in fb]) * 100
        ax.axhspan(fy["lo_ols"] * 100, fy["hi_ols"] * 100, color=qd.C_MEAN, alpha=0.13, lw=0, zorder=1)
        ax.axhline(fy["delta"] * 100, color=qd.C_MEAN, lw=1.6, zorder=2)
        ax.axhline(0, color=qd.INK2, lw=0.6, zorder=2)
        ax.vlines(xb, lo, hi, color=qd.C_DEC, lw=1.0, alpha=0.55, zorder=3)
        ax.plot(xb, d, "o", ms=3.6, color=qd.C_DEC, mec="white", mew=0.5, zorder=4)
        ax.set_title(NAMES[s], loc="left", color=qd.INK, fontweight="bold")
        ax.set_xticks(xb, SHORT)
        ax.set_xlim(-0.5, len(BLOCKS) - 0.5)
        tidy(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel(f"change {P.label} (%)")
    leg = axes[1, 2]
    leg.axis("off")
    h_b = plt.Line2D([], [], color=qd.C_DEC, lw=0, marker="o", ms=3.6, mec="white")
    h_i = plt.Line2D([], [], color=qd.C_DEC, lw=1.0, alpha=0.55)
    h_y = plt.Line2D([], [], color=qd.C_MEAN, lw=1.6)
    h_yb = plt.Rectangle((0, 0), 1, 1, color=qd.C_MEAN, alpha=0.13, lw=0)
    leg.legend([h_b, h_i, h_y, h_yb], ["Δ of the two-month block", "95% interval",
                                       "Δ of the whole year", "95% interval of the year"],
               loc="center left", frameon=False, handlelength=1.8)
    leg.text(0.0, 0.12, "DJ Dec–Jan, FM Feb–Mar, AM Apr–May,\nJJ Jun–Jul, AS Aug–Sep, ON Oct–Nov",
             transform=leg.transAxes, fontsize=6.5, color=qd.INK2, va="top")
    fig.tight_layout(pad=0.4, h_pad=0.9, w_pad=1.0)
    for e in ("pdf", "png"):
        fig.savefig(out / f"fig_note_bimonthly_change{suf}.{e}", dpi=300 if e == "png" else None)
    plt.close(fig)

    # ---------------------------------------------- option B: relative to the year, one panel
    fig, ax = plt.subplots(figsize=(WIDTH, 0.48 * WIDTH))
    ax.axhline(1, color=qd.C_MEAN, lw=1.4, zorder=1, label="1× = same as the whole year")
    for s, col in zip(sevs, SEV_COL):
        fy, fb = res[s]
        r = np.array([f["delta"] for f in fb]) / fy["delta"]
        ax.plot(xb, r, "-o", color=col, lw=1.5, ms=3.6, mec="white", mew=0.5, zorder=3, label=NAMES[s])
    ax.set_xticks(xb, list(BLOCKS))
    ax.set_xlim(-0.3, len(BLOCKS) - 0.7)
    h, l = ax.get_legend_handles_labels()
    ax.legend(h[1:] + h[:1], l[1:] + l[:1], loc="upper right", frameon=False, handlelength=1.6)
    ax.set_ylim(0, None)
    yt = np.arange(0, ax.get_ylim()[1] + 0.01, 0.5)
    ax.set_yticks(yt, [f"{v:g}×" for v in yt])
    ax.set_ylabel("increase compared with the whole year")
    tidy(ax)
    fig.tight_layout(pad=0.4)
    for e in ("pdf", "png"):
        fig.savefig(out / f"fig_note_bimonthly_ratio{suf}.{e}", dpi=300 if e == "png" else None)
    plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
