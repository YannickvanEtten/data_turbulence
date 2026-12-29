#!/usr/bin/env python
"""
ada/box_share_series.py
=======================
(BOX-SHARE-2026-12-09)
The one ADA reduction for the quantile-trend analysis (PLAN_quantile_trends.md,
object A). For every 3-hourly step t of the period (default 1979-2020) it reduces the Prosser box to
ONE number per diagnostic and severity: the cos(phi)-weighted share of the box
in which the diagnostic is at or above its threshold,

    pi_{i,t,k} = sum_s w_s 1{d_{i,s,t} >= c_{i,k}} / sum_s w_s 1{d_{i,s,t} finite}

and the same for the 21-diagnostic ensemble (aggregate.py's populated-only
semantics, exactly as ada/per_diagnostic_all_severities.py):

    pi_{t,k} = sum_s w_s ybar_{s,t,k} / sum_s w_s 1{s populated at t}

The annual series F_{tau,k} that the mean trend is fitted to is the yearly
mean of pi_t. Quantiles of pi_t within a year are the new objects; they are
computed and fitted LOCALLY (ADA's pixi env has no statsmodels/matplotlib).

    pixi run python ada/box_share_series.py \
        --derived-subdir derived/north_atlantic_audit \
        --thresholds $BASE/calibration/thresholds_2026-09-11.json

THE BUILT-IN PROOF THAT THIS IS THE SAME DATA AS THE TREND
----------------------------------------------------------
Per year, two annual rates are formed from the step series: the ratio form
sum_t num_t / sum_t den_t (identical arithmetic to per_diagnostic_all_
severities.py) and the plain mean of pi_t. They agree exactly when every box
cell is finite at every step, which the finite census of job 1124312 found for
all 21 diagnostics in all 42 years. At the end both are compared with the
archived cat_outputs/final/per_diagnostic_annual_<severity>_audit_series.csv
(printed to 8 decimals). Tolerance 1e-8, i.e. one printed digit (FINAL_DATASET
4.3: half a digit is tighter than float noise between code paths). Any
difference above it gives exit 4 and the outputs must not be used.

RESUMABLE, LIKE EVERY OTHER DRIVER HERE
---------------------------------------
Each finished year is written atomically to <store-dir>/box_share_<year>.npz
with its configuration. Resubmitting the same command skips finished years
(seconds each) and refuses a file written under a different configuration.
A TIMEOUT therefore costs only the year in progress.

OUTPUT
------
On the share (not in git; float64, ~3 MB/year):
    <store-dir>/box_share_<year>.npz                  per-year, all 21 + ensemble
    <store-dir>/box_share_per_diagnostic_audit.npz    all years merged
In the repo (small, committed from ADA):
    cat_outputs/quantile/box_share_ensemble_audit.npz   ensemble, 5 severities,
                                                        every step 1979-2020
    cat_outputs/quantile/annual_mean_check_audit.csv    the built-in check

PERIOD (analysis_period.py)
---------------------------
Default --period replication = 1979-2020: exactly the original run, same file
names. --period extended = 1979-2025: the repo outputs and the merged
per-diagnostic file get the suffix _1979-2025 (box_share_ensemble_audit_1979-
2025.npz, annual_mean_check_audit_1979-2025.csv), so the 1979-2020 files are
never overwritten. The per-year files box_share_<year>.npz are the SAME for any
period (a year's step series does not depend on which other years are fitted),
so both periods share one store dir: an extended run after a replication run
only computes the new years.

The built-in check compares against the archived annual series OF THE SAME
PERIOD (per_diagnostic_annual_<sev>_audit_1979-2025_series.csv for extended),
so run ada/per_diagnostic_all_severities.py with the same --period first. If
that series is missing, or lacks a year of the period, the severity is
reported NOT CHECKED (exit 4) rather than crashing.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import resource
import socket
import sys
import time
from pathlib import Path

import numpy as np

VERSION = "BOX-SHARE-2026-12-09"
REPO = Path(__file__).resolve().parents[1]
BASE = Path("/scistor/SBE-EDS-ClimateKoopman/yen230")
sys.path.insert(0, str(REPO))

import analysis_period                               # noqa: E402
import calibration                                   # noqa: E402

SEVERITIES = ["light", "light_to_moderate", "moderate",
              "moderate_to_severe", "severe"]
TOL = 1e-8          # one printed digit of the archived 8-decimal series
DECILES = np.round(np.arange(0.1, 1.0, 0.1), 2)


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def peak_rss_gb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ----------------------------------------------------------------------------
# One year
# ----------------------------------------------------------------------------
def year_series(ftc, base: Path, subdir: str, year: int, names: list[str],
                thresholds: dict, signs: dict) -> dict:
    """Step series of one year. Arrays are (diag, severity, time) and
    (severity, time); numerators and denominators are kept so that any
    aggregate (day, month, season, year) can be re-formed exactly later."""
    ds = ftc.subset_box(ftc.load_year(base, year, subdir), **ftc.PROSSER_BOX)
    ds = ds[names].transpose("time", "latitude", "longitude").load()
    w_lat = np.asarray(ftc.lat_weights_for(ds).values, dtype=np.float64)

    n_t = ds.sizes["time"]
    expected = ftc.season_days(year, "annual") * 8
    if n_t != expected:
        print(f"   !! {year}: {n_t} timesteps, expected {expected}")
    times = ds["time"].values.astype("datetime64[ns]")
    if np.any(np.diff(times.astype(np.int64)) <= 0):
        raise ValueError(f"{year}: time axis is not strictly increasing")

    nd, ns = len(names), len(SEVERITIES)
    num = np.zeros((nd, ns, n_t))
    den = np.zeros((nd, n_t))
    k_sum = [None] * ns          # per cell: how many diagnostics exceed
    m_sum = None                 # per cell: how many diagnostics are finite
    for i, n in enumerate(names):
        arr = ds[n].values                                  # (T, Y, X)
        ok = np.isfinite(arr)
        den[i] = ok.sum(axis=2, dtype=np.int64) @ w_lat     # (T,)
        m_sum = ok.astype(np.uint8) if m_sum is None else m_sum + ok
        for j, s in enumerate(SEVERITIES):
            thr = thresholds[n][s]
            if signs[n] == "+":
                ex = arr >= thr                             # NaN compares False
            elif signs[n] == "-":
                ex = arr <= thr
            else:
                raise ValueError(f"{n}: sign {signs[n]!r} not supported "
                                 f"(all 21 are '+', FORMULAS_AND_DECISIONS 3)")
            num[i, j] = ex.sum(axis=2, dtype=np.int64) @ w_lat
            k_sum[j] = ex.astype(np.uint8) if k_sum[j] is None else k_sum[j] + ex
        del arr, ok

    populated = m_sum > 0
    den_ens = populated.sum(axis=2, dtype=np.int64) @ w_lat          # (T,)
    num_ens = np.zeros((ns, n_t))
    for j in range(ns):
        mean_cell = np.zeros(m_sum.shape, dtype=np.float64)
        np.divide(k_sum[j], m_sum, out=mean_cell, where=populated)
        num_ens[j] = mean_cell.sum(axis=2) @ w_lat
        del mean_cell
    del ds, k_sum, m_sum, populated

    with np.errstate(invalid="ignore", divide="ignore"):
        pi = num / den[:, None, :]
        pi_ens = num_ens / den_ens[None, :]
    return dict(time=times.astype(np.int64), num=num, den=den, pi=pi,
                num_ens=num_ens, den_ens=den_ens, pi_ens=pi_ens)


def annual_rates(y: dict) -> dict:
    """Both annual forms. 'ratio' is the arithmetic of the archived series."""
    return dict(
        ratio=y["num"].sum(-1) / y["den"].sum(-1)[:, None],          # (diag, sev)
        mean=y["pi"].mean(-1),
        ratio_ens=y["num_ens"].sum(-1) / y["den_ens"].sum(),          # (sev,)
        mean_ens=y["pi_ens"].mean(-1))


# ----------------------------------------------------------------------------
# Files
# ----------------------------------------------------------------------------
def save_atomic(path: Path, **arrays) -> None:
    tmp = path.with_name(path.name + ".tmp.npz")      # np.savez keeps the .npz
    np.savez_compressed(tmp, **arrays)
    os.replace(tmp, path)


def load_year_file(path: Path, meta: dict) -> dict | None:
    with np.load(path, allow_pickle=False) as z:
        old = json.loads(str(z["meta"]))
        if old != meta:
            raise RuntimeError(f"{path.name} was written under a different "
                               f"configuration. Move it aside or pass --no-resume.\n"
                               f"   file: {old}\n   now : {meta}")
        return {k: z[k] for k in z.files if k != "meta"}


def read_archived(final_dir: Path, sev: str, tag: str) -> dict:
    p = final_dir / f"per_diagnostic_annual_{sev}{tag}_series.csv"
    if not p.exists():
        return {}
    out = {}
    with p.open() as fh:
        for r in csv.DictReader(fh):
            out[int(r["year"])] = {k: float(v) for k, v in r.items() if k != "year"}
    return out


# ----------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description="Box share per 3-hourly step, all severities.")
    ap.add_argument("--base", default=str(BASE))
    ap.add_argument("--derived-subdir", required=True)
    ap.add_argument("--thresholds", required=True)
    analysis_period.add_args(ap)
    ap.add_argument("--store-dir", default=None,
                    help="per-year files; default $BASE/derived/box_share<tag>")
    ap.add_argument("--outdir", default=str(REPO / "cat_outputs" / "quantile"))
    ap.add_argument("--final-dir", default=str(REPO / "cat_outputs" / "final"),
                    help="archived annual series for the built-in check")
    ap.add_argument("--tag", default=None,
                    help="filename tag; default '_audit' for an audit series, '' otherwise")
    ap.add_argument("--no-resume", action="store_true")
    args = ap.parse_args()

    base = Path(args.base)
    ftc = _load("full_trend_check", REPO / "ada" / "full_trend_check.py")

    tpath = Path(args.thresholds)
    if not tpath.is_absolute():
        tpath = base / tpath
    thresholds, signs, prov = calibration.load_thresholds(tpath)
    names = list(thresholds)                      # the 21, in the file's order
    P = analysis_period.resolve(args)
    base_tag = args.tag if args.tag is not None else (
        "_audit" if "audit" in args.derived_subdir else "")
    tag = base_tag + P.suffix          # period-specific outputs
    # per-year files do not depend on the period -> one store dir for all periods
    store_dir = Path(args.store_dir) if args.store_dir else base / "derived" / f"box_share{base_tag}"
    outdir = Path(args.outdir)
    years = P.years

    # ------------------------------------------------ configuration, first lines
    print(f">>> {VERSION}")
    print(f">>> host        : {socket.gethostname()}  pid {os.getpid()}  "
          f"{time.strftime('%Y-%m-%dT%H:%M:%S')}")
    print(f">>> series      : {base / args.derived_subdir}")
    print(f">>> thresholds  : {tpath}")
    cal_dir = str(prov.get("derived_subdir", prov.get("period", "")))
    print(f"    calibrated on {cal_dir!r}, domain {prov.get('calibration_domain')}")
    print(f">>> years       : {years[0]}-{years[-1]} (n={len(years)}, period {P.name}), every 3-hourly step, "
          f"box {ftc.PROSSER_BOX}")
    print(f">>> diagnostics : {len(names)}   severities: {', '.join(SEVERITIES)}")
    print(f">>> per-year    : {store_dir}")
    print(f">>> repo output : {outdir}  tag {tag!r}")

    # ------------------------------------------------ pairing guard, two ways
    if len(names) != 21:
        print(f"!! {len(names)} diagnostics in the thresholds file, expected 21. Refusing.")
        return 2
    if "derived/" not in cal_dir:
        print("!! thresholds provenance names no derived directory -- cannot verify "
              "the convention pairing. Refusing.")
        return 2
    if ("audit" in args.derived_subdir) != ("audit" in cal_dir):
        print(f"!! CONVENTION MISMATCH -- series {args.derived_subdir!r} vs "
              f"thresholds calibrated on {cal_dir!r}. Refusing.")
        return 2
    first = base / args.derived_subdir / f"diagnostics_na_{years[0]}-01.zarr" / ".zattrs"
    try:
        fixes = json.loads(first.read_text()).get("audit_fixes", "baseline")
    except OSError as exc:
        print(f"!! cannot read {first}: {exc}")
        return 2
    print(f">>> store attrs : audit_fixes={fixes!r} ({first.parent.name})")
    if ("audit" in args.derived_subdir) != (fixes != "baseline"):
        print("!! the directory name and the stores' own audit_fixes disagree. Refusing.")
        return 2
    print("    pairing OK\n")

    store_dir.mkdir(parents=True, exist_ok=True)
    outdir.mkdir(parents=True, exist_ok=True)
    meta = dict(version=VERSION, series=str(base / args.derived_subdir),
                thresholds=str(tpath), thresholds_sha256=sha256(tpath),
                names=names, severities=SEVERITIES, box=str(ftc.PROSSER_BOX),
                weights="cos(lat), per step over finite cells; ensemble populated-only")

    # ------------------------------------------------ per year
    data: dict[int, dict] = {}
    t_start, n_new = time.time(), 0
    for year in years:
        path = store_dir / f"box_share_{year}.npz"
        if path.exists() and not args.no_resume:
            try:
                data[year] = load_year_file(path, meta)
            except (RuntimeError, ValueError, OSError, KeyError) as exc:
                print(f"!! {exc}")
                return 2
            print(f"   {year} already done ({path.name})")
            continue
        t0 = time.time()
        y = year_series(ftc, base, args.derived_subdir, year, names, thresholds, signs)
        save_atomic(path, meta=np.array(json.dumps(meta)), **y)
        data[year] = y
        n_new += 1
        a = annual_rates(y)
        gap = max(float(np.nanmax(np.abs(a["ratio"] - a["mean"]))),
                  float(np.nanmax(np.abs(a["ratio_ens"] - a["mean_ens"]))))
        n_nan = int((~np.isfinite(y["pi"])).sum() + (~np.isfinite(y["pi_ens"])).sum())
        left = len([yy for yy in years if yy > year and not
                    (store_dir / f"box_share_{yy}.npz").exists()])
        print(f"   {year} done in {time.time() - t0:5.1f} s   steps {y['pi'].shape[-1]}   "
              f"|ratio-mean| {gap:.1e}   NaN steps {n_nan}   rss {peak_rss_gb():.1f} G   "
              f"~{(time.time() - t_start) / n_new * left / 60:.0f} min to go")

    # ------------------------------------------------ merge
    time_all = np.concatenate([data[y]["time"] for y in years])
    year_all = np.concatenate([np.full(data[y]["time"].size, y, np.int16) for y in years])
    if np.any(np.diff(time_all) <= 0):
        print("!! merged time axis is not strictly increasing. Refusing to write.")
        return 3
    pi_ens = np.concatenate([data[y]["pi_ens"] for y in years], axis=-1)
    den_ens = np.concatenate([data[y]["den_ens"] for y in years])
    ens_path = outdir / f"box_share_ensemble{tag}.npz"
    # repo copy: pi and den only (num = pi * den), to keep the committed file small
    save_atomic(ens_path, meta=np.array(json.dumps(meta)), time=time_all, year=year_all,
                severities=np.array(SEVERITIES), pi=pi_ens, den=den_ens)
    diag_path = store_dir / f"box_share_per_diagnostic{tag}.npz"
    save_atomic(diag_path, meta=np.array(json.dumps(meta)), time=time_all, year=year_all,
                names=np.array(names), severities=np.array(SEVERITIES),
                pi=np.concatenate([data[y]["pi"] for y in years], axis=-1),
                num=np.concatenate([data[y]["num"] for y in years], axis=-1),
                den=np.concatenate([data[y]["den"] for y in years], axis=-1))
    print(f"\n   {time_all.size} steps written")
    print(f"   -> {ens_path}  ({ens_path.stat().st_size / 1e6:.1f} MB)")
    print(f"   -> {diag_path}  ({diag_path.stat().st_size / 1e6:.1f} MB)")

    # ------------------------------------------------ the built-in check
    print("\nCHECK — yearly means of the step series vs the archived annual series "
          f"(tolerance {TOL:g})")
    final_dir = Path(args.final_dir)
    rows, worst, missing = [], 0.0, []
    for j, s in enumerate(SEVERITIES):
        arch = read_archived(final_dir, s, tag)
        if not arch or any(yr not in arch for yr in years):
            missing.append(s)
            continue
        for col in names + ["ensemble"]:
            d_ratio, d_mean = [], []
            for yr in years:
                a = annual_rates(data[yr])
                if col == "ensemble":
                    r, m = a["ratio_ens"][j], a["mean_ens"][j]
                else:
                    i = names.index(col)
                    r, m = a["ratio"][i, j], a["mean"][i, j]
                d_ratio.append(abs(r - arch[yr][col]))
                d_mean.append(abs(m - arch[yr][col]))
            mr, mm = max(d_ratio), max(d_mean)
            worst = max(worst, mr, mm)
            rows.append([s, col, f"{mr:.3e}", f"{mm:.3e}",
                         "ok" if max(mr, mm) <= TOL else "FAIL"])
        n_fail = sum(1 for r in rows if r[0] == s and r[-1] == "FAIL")
        print(f"   {s:<20} 21 + ensemble x {len(years)} years   failures {n_fail}")
    chk = outdir / f"annual_mean_check{tag}.csv"
    with chk.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["severity", "column", "max_abs_diff_ratio_form",
                    "max_abs_diff_mean_of_steps", "verdict"])
        w.writerows(rows)
    if missing:
        print(f"   !! archived series for {years[0]}-{years[-1]} (tag {tag!r}) not found or "
              f"incomplete for {missing} in {final_dir}: NOT CHECKED.\n"
              f"      Run ada/per_diagnostic_all_severities.py with the same --period first.")
    print(f"   largest difference {worst:.2e}  -> {chk.name}")
    passed = not missing and all(r[-1] == "ok" for r in rows)
    print("   PASS: the step series reproduce the trend data" if passed else
          "   !! CHECK FAILED -- do not use these outputs before the cause is found")

    # ------------------------------------------------ quick look (preliminary)
    print("\nQUICK LOOK — ensemble, within-year distribution of pi_t "
          "(preliminary: plain OLS, Hazen quantiles; the analysis is done locally)")
    x = np.asarray(years, float)
    for j, s in enumerate(SEVERITIES):
        q = np.array([np.quantile(data[y]["pi_ens"][j], DECILES, method="hazen")
                      for y in years])                                 # (n_years, 9)
        mu = np.array([data[y]["pi_ens"][j].mean() for y in years])
        theta_star = np.mean([(data[y]["pi_ens"][j] <= mu[k]).mean()
                              for k, y in enumerate(years)])
        zeros = np.mean([(data[y]["pi_ens"][j] == 0).mean() for y in years])

        def delta(series):
            f = ftc.ols(x, series)
            y0 = f["intercept"] + f["slope"] * x[0]
            y1 = f["intercept"] + f["slope"] * x[-1]
            return (y1 - y0) / y0 if y0 > 0 else float("nan")

        cells = "  ".join(f"{delta(q[:, m]):+6.0%}" for m in range(len(DECILES)))
        print(f"   {s:<20} mean {delta(mu):+5.0%}   mean sits at theta* = {theta_star:.2f}   "
              f"zero steps {zeros:.1%}")
        print(f"   {'':<20} deciles 0.1..0.9: {cells}")

    print(f"\n   wall {(time.time() - t_start) / 60:.1f} min, peak RSS {peak_rss_gb():.1f} GB")
    return 0 if passed else 4


if __name__ == "__main__":
    raise SystemExit(main())
