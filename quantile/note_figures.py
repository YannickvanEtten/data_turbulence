"""
quantile/note_figures.py -- print versions of the quantile figures for the note.

Sized for a 140 mm text width (A4, 35 mm margins), no titles or footnotes in
the image (the LaTeX caption carries them), vector PDF + PNG preview.

    python quantile/note_figures.py [--period extended]   (extended: outputs get _1979-2025)
Intervals in the figures: OLS Fieller 95 % (as Prosser and the first note). The Prais-Winsten
(AR(1)) intervals (pw_fieller.py, reproduces the memo) are in note_numbers.txt for the footnote. Output (cat_outputs/quantile/note/):
    fig_note_deciles_<severity>.pdf/.png          Figure 1: nine deciles + mean, one severity
    fig_note_quantile_change.pdf/.png            Figure 2: Delta(theta), all severities
    note_numbers.txt                             every number quoted in the text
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
import sys                                                       # noqa: E402
sys.path.insert(0, str(HERE))
from pw_fieller import trend                                     # noqa: E402


def fit(x, y):
    """OLS point estimate and OLS Fieller interval, as Prosser and the first note.
    The Prais-Winsten (AR(1)) interval is kept in the dict and in note_numbers.txt."""
    f = trend(x, y)
    f["lo"], f["hi"] = f["lo_ols"], f["hi_ols"]
    f["t"] = f["t_ols"]
    return f

WIDTH = 140 / 25.4                       # text width in inches
THETAS = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
NAMES = {"light": "LOG", "light_to_moderate": "LMOG", "moderate": "MOG",
         "moderate_to_severe": "MSOG", "severe": "SOG"}

plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "axes.edgecolor": qd.INK2, "xtick.color": qd.INK2, "ytick.color": qd.INK2,
                     "axes.labelcolor": qd.INK2, "font.family": "DejaVu Sans",
                     "pdf.fonttype": 42})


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
    sevs = [str(s) for s in z["severities"]]
    year = z["year"]
    years = np.unique(year)
    x = years.astype(float)
    out = qd.OUT_ROOT / "note"
    out.mkdir(exist_ok=True)
    lines = [f"period {P.label} ({P.n} years)"] if suf else []

    # per severity: quantiles, mean, fits, theta*, CV
    res = {}
    for s in sevs:
        pi = z["pi"][sevs.index(s)]
        q = np.array([np.quantile(pi[year == y], THETAS, method="hazen") for y in years])
        mean = np.array([pi[year == y].mean() for y in years])
        cv = np.array([pi[year == y].std() / pi[year == y].mean() for y in years])
        ts = np.mean([(pi[year == y] <= m).mean() for y, m in zip(years, mean)])
        res[s] = dict(q=q, mean=mean, fq=[fit(x, q[:, m]) for m in range(THETAS.size)],
                      fm=fit(x, mean), fcv=fit(x, cv), ts=ts)

    # ------------------------------------------------ Figure 1: ten panels, one severity
    for sev in ("moderate", "severe", "light"):
        r = res[sev]
        dm = r["fm"]["delta"]
        panels = [(f"{th:g}-quantile" if th != 0.5 else "median", r["q"][:, m], r["fq"][m], qd.C_DEC)
                  for m, th in enumerate(THETAS) if th != 0.95]
        panels.append(("mean", r["mean"], r["fm"], qd.C_MEAN))
        fig, axes = plt.subplots(5, 2, figsize=(WIDTH, 1.18 * WIDTH), sharex=True)
        for ax, (name, y, f, col) in zip(axes.flat, panels):
            ax.plot(x, y * 100, "o", ms=2.2, color=col, alpha=0.85, mec="white", mew=0.3, zorder=3)
            ax.plot(x, f["fit"] * 100, "-", lw=1.5, color=col, zorder=4)
            if name != "mean":       # what this quantile would have done growing exactly like the mean
                y0 = f["fit"][0]
                ax.plot(x, y0 * (1 + dm * (x - x[0]) / (x[-1] - x[0])) * 100, "--", lw=1.1,
                        color=qd.C_MEAN, zorder=4)
            ax.set_title(f"{name}:  Δ = {f['delta']:+.0%}  [{f['lo']:+.0%}, {f['hi']:+.0%}]",
                         loc="left", color=qd.INK, fontsize=7.5)
            ax.set_xticks(qd.year_ticks(P, 20))
            ax.margins(y=0.12)
            tidy(ax)
        for ax in axes[:, 0]:
            ax.set_ylabel("share of box (%)", fontsize=6.8)
        fig.tight_layout(pad=0.3, h_pad=0.5, w_pad=1.2)
        for ext in ("pdf", "png"):
            fig.savefig(out / f"fig_note_deciles_{sev}{suf}.{ext}", dpi=300 if ext == "png" else None)
        plt.close(fig)

    # ------------------------------------------------ Figure 2: Delta(theta)
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 0.66 * WIDTH))
    for ax, s in zip(axes.flat, sevs):
        rr = res[s]
        d = np.array([f["delta"] for f in rr["fq"]]) * 100
        lo = np.array([f["lo"] for f in rr["fq"]]) * 100
        hi = np.array([f["hi"] for f in rr["fq"]]) * 100
        fm = rr["fm"]
        lo = np.where(np.isfinite(lo), lo, 0.0)
        fin = hi[1:][np.isfinite(hi[1:])]          # range set by all but the 0.1-quantile
        top = max(d.max(), fm["hi"] * 100, fin.max() if fin.size else 0) * 1.08
        ax.axhspan(fm["lo"] * 100, fm["hi"] * 100, color=qd.C_MEAN, alpha=0.13, lw=0, zorder=1)
        ax.axhline(fm["delta"] * 100, color=qd.C_MEAN, lw=1.6, zorder=2)
        ax.vlines(THETAS, lo, np.minimum(hi, top), color=qd.C_DEC, lw=1.0, alpha=0.55, zorder=3)
        for th, h in zip(THETAS[hi > top], hi[hi > top]):
            ax.annotate("↑ unbounded" if not np.isfinite(h) else f"↑{h:.0f}", (th, top), xytext=(2, -1),
                        textcoords="offset points", ha="left", va="top", fontsize=6.5, color=qd.INK2)
        ax.plot(THETAS, d, "-", color=qd.C_DEC, lw=1.6, zorder=4)
        ax.plot(THETAS, d, "o", ms=3.2, color=qd.C_DEC, mec="white", mew=0.5, zorder=5)
        ax.set_title(NAMES[s], loc="left", color=qd.INK, fontweight="bold")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, top)
        ax.set_xticks([0.1, 0.5, 0.9])
        tidy(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel(f"change {P.label} (%)")
    for ax in axes[1, :2]:
        ax.set_xlabel("quantile θ")
    axes[0, 2].set_xlabel("quantile θ")
    leg = axes[1, 2]
    leg.axis("off")
    h_q = plt.Line2D([], [], color=qd.C_DEC, lw=1.6, marker="o", ms=3.2, mec="white")
    h_i = plt.Line2D([], [], color=qd.C_DEC, lw=1.0, alpha=0.55)
    h_m = plt.Line2D([], [], color=qd.C_MEAN, lw=1.6)
    h_b = plt.Rectangle((0, 0), 1, 1, color=qd.C_MEAN, alpha=0.13, lw=0)
    leg.legend([h_q, h_i, h_m, h_b],
               ["Δ(θ) of the θ-quantile", "95% interval", "Δ of the mean", "95% interval of the mean"],
               loc="center left", frameon=False, handlelength=1.8)
    fig.tight_layout(pad=0.4, h_pad=0.9, w_pad=1.0)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"fig_note_quantile_change{suf}.{ext}", dpi=300 if ext == "png" else None)
    plt.close(fig)

    # ------------------------------------------------ the numbers for the text
    for s in sevs:
        rr = res[s]
        lines.append(f"{NAMES[s]}: mean {rr['fm']['delta']:+.1%} PW [{rr['fm']['lo_pw']:+.1%}, {rr['fm']['hi_pw']:+.1%}]"
                     f" OLS [{rr['fm']['lo_ols']:+.1%}, {rr['fm']['hi_ols']:+.1%}]"
                     f"  theta*={rr['ts']:.2f}  CV {rr['fcv']['fit'][0]:.2f}->{rr['fcv']['fit'][-1]:.2f}"
                     f" (t={rr['fcv']['t']:.2f})")
        for th, f in zip(THETAS, rr["fq"]):
            lines.append(f"   q{th:<5g} level {f['fit'][0]*100:.3f} -> {f['fit'][-1]*100:.3f} %  "
                         f"abs +{(f['fit'][-1]-f['fit'][0])*100:.3f} pp  Delta {f['delta']:+.1%} "
                         f"PW [{f['lo_pw']:+.1%}, {f['hi_pw']:+.1%}]  OLS [{f['lo_ols']:+.1%}, {f['hi_ols']:+.1%}]  DW {f['dw']:.2f}")
    lines.append("Direct tests, slope t-values OLS | Prais-Winsten:")
    for s in sevs:
        pi = z["pi"][sevs.index(s)]
        m = np.array([pi[year == y].mean() for y in years])
        cells = []
        for name, v in [("CV", np.array([pi[year == y].std() / pi[year == y].mean() for y in years])),
                        ("log(q0.1/mean)", np.log(res[s]["q"][:, 0] / m)),
                        ("log(q0.5/mean)", np.log(res[s]["q"][:, 4] / m)),
                        ("log(q0.9/mean)", np.log(res[s]["q"][:, 8] / m))]:
            f = trend(x, v)
            cells.append(f"{name} {f['t_ols']:+.1f}|{f['t_pw']:+.1f}")
        lines.append(f"   {NAMES[s]:<5} " + "   ".join(cells))
    dws = [f["dw"] for s in sevs for f in res[s]["fq"]]
    lines.append(f"DW over all quantile fits: {min(dws):.2f}-{max(dws):.2f}")
    (out / f"note_numbers{suf}.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
