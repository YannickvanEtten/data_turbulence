"""
quantile/note_bimonthly_series.py -- the share of the box in turbulence as one time series,
one point per two-month block in time order, 1979-2020, no fitted trend.

Blocks in chronological order: Dec(Y-1)-Jan(Y), Feb-Mar, Apr-May, Jun-Jul, Aug-Sep, Oct-Nov.
The series starts with Feb-Mar 1979 (no December 1978) and ends with Oct-Nov 2020
(December 2020 has no January 2021 to pair with).

    python quantile/note_bimonthly_series.py [--severity moderate] [--period extended]
(The first and last year follow the data: Feb-Mar of the first year to Oct-Nov of the last.)
Output: cat_outputs/quantile/note/fig_note_bimonthly_series_<severity>.pdf/.png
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

WIDTH = 140 / 25.4
plt.rcParams.update({"font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 7,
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
    sevs = [str(s) for s in z["severities"]]
    pi = z["pi"][sevs.index(args.severity)]
    # block index: shift December into the next year's first block
    by = np.where(mo == 12, yr + 1, yr)                 # block year
    bk = ((mo % 12) // 2)                               # Dec,Jan->0  Feb,Mar->1 ... Oct,Nov->5
    keep = (by >= P.start) & (by <= P.end) & ~((by == P.start) & (bk == 0))
    centre, value = [], []
    for y in range(P.start, P.end + 1):
        for b in range(6):
            sel = keep & (by == y) & (bk == b)
            if not sel.any():
                continue
            value.append(pi[sel].mean() * 100)
            centre.append(y + (2 * b) / 12)             # Dec-Jan at the turn of the year, then +2 months
    centre, value = np.array(centre), np.array(value)

    fig, ax = plt.subplots(figsize=(WIDTH, 0.4 * WIDTH))
    ax.plot(centre, value, "-", color=qd.C_DEC, lw=0.8, alpha=0.6, zorder=2)
    ax.plot(centre, value, "o", ms=2.0, color=qd.C_DEC, mec="white", mew=0.2, zorder=3)
    ax.set_xlim(P.start - 0.2, P.end + 1.0)
    ax.set_ylim(bottom=0)
    ax.set_xticks(qd.year_ticks(P, 5))
    ax.set_ylabel("share of box (%)")
    ax.grid(axis="y", color=qd.GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout(pad=0.4)
    out = qd.OUT_ROOT / "note"
    out.mkdir(exist_ok=True)
    for e in ("pdf", "png"):
        fig.savefig(out / f"fig_note_bimonthly_series_{args.severity}{P.suffix}.{e}", dpi=300 if e == "png" else None)
    print(f"{value.size} blocks, from {centre[0]:.2f} to {centre[-1]:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
