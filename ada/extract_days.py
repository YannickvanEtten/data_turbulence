#!/usr/bin/env python
"""
ada/extract_days.py -- cut a few whole days out of the dataset on ADA, for
notebooks/walkthrough.ipynb. READ-ONLY on raw/ and derived/.

    pixi run python ada/extract_days.py 1992-12-07 2006-12-21 1979-04-08

For every day YYYY-MM-DD it writes two files to $BASE/walkthrough/walkthrough_data/:

  era5_na_YYYY-MM-DD.grib         the day's 8 steps plus ONE step before and after
                                  (f2d has a centred time derivative). The GRIB
                                  messages are copied byte for byte from
                                  raw/north_atlantic/era5_na_YYYY-MM.grib: nothing
                                  is decoded, repacked or regridded.
  diagnostics_na_YYYY-MM-DD.nc    the 21 diagnostics of those 8 steps as stored in
                                  derived/north_atlantic_audit/diagnostics_na_YYYY-MM.zarr
                                  (float32, unchanged), with the store's attributes.

and packs them into $BASE/walkthrough/walkthrough_data.tar (about 40 MB a day).
"""
import argparse
import tarfile
from pathlib import Path

import eccodes
import numpy as np
import xarray as xr

BASE = Path("/scistor/SBE-EDS-ClimateKoopman/yen230")
N_FIELDS = 7 * 3                                   # variables x pressure levels


def cut_grib(src: Path, dst: Path, times: np.ndarray) -> None:
    """Copy the GRIB messages whose validity time is in `times`, byte for byte."""
    wanted = {(int(str(t)[:10].replace("-", "")), int(str(t)[11:13]) * 100): 0 for t in times}
    with src.open("rb") as fin, dst.open("wb") as fout:
        while (msg := eccodes.codes_grib_new_from_file(fin, headers_only=False)) is not None:
            key = (eccodes.codes_get(msg, "dataDate"), eccodes.codes_get(msg, "dataTime"))
            if key in wanted:
                eccodes.codes_write(msg, fout)
                wanted[key] += 1
            eccodes.codes_release(msg)
    bad = {k: n for k, n in wanted.items() if n != N_FIELDS}
    if bad:
        raise SystemExit(f"!! {src.name}: expected {N_FIELDS} fields per step, got {bad}")


def cut_store(src: Path, dst: Path, times: np.ndarray) -> dict:
    """The day's 8 steps of all 21 diagnostics, float32, NetCDF-3 (no extra library needed to read)."""
    ds = xr.open_zarr(src)
    if len(ds.data_vars) != 21:
        raise SystemExit(f"!! {src.name}: {len(ds.data_vars)} variables, expected 21")
    keep = [c for c in ds.coords if c in ("time", "latitude", "longitude")]
    ds = ds.reset_coords(drop=True)[list(ds.data_vars)].sel(time=times).load()
    ds = ds.drop_vars([c for c in ds.coords if c not in keep])
    assert all(v.dtype == np.float32 for v in ds.data_vars.values())
    for v in ds.variables.values():
        v.encoding = {}
        v.attrs = {}
    ds.attrs["extracted_from"] = str(src)
    ds.to_netcdf(dst, format="NETCDF3_64BIT", encoding={k: {"_FillValue": None} for k in ds.data_vars})
    return ds.attrs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("days", nargs="+", help="YYYY-MM-DD; not the first or last day of a month")
    ap.add_argument("--base", type=Path, default=BASE)
    args = ap.parse_args()
    out = args.base / "walkthrough" / "walkthrough_data"
    out.mkdir(parents=True, exist_ok=True)

    files = []
    for day in args.days:
        t0 = np.datetime64(day, "h")
        steps = t0 + np.arange(-3, 25, 3).astype("timedelta64[h]")      # 21:00 the day before ... 00:00 the day after
        if len(set(np.datetime_as_string(steps, unit="M"))) > 1:
            raise SystemExit(f"!! {day} is at a month edge: production computed f2d one-sided there. Pick another day.")
        month = day[:7]
        grib, nc = out / f"era5_na_{day}.grib", out / f"diagnostics_na_{day}.nc"
        cut_grib(args.base / "raw/north_atlantic" / f"era5_na_{month}.grib", grib, steps)
        attrs = cut_store(args.base / "derived/north_atlantic_audit" / f"diagnostics_na_{month}.zarr", nc,
                          steps[1:-1].astype("datetime64[ns]"))
        files += [grib, nc]
        print(f"{day}   {grib.name} {grib.stat().st_size / 1e6:5.1f} MB   {nc.name} {nc.stat().st_size / 1e6:5.1f} MB   "
              f"audit_fixes={attrs.get('audit_fixes')}  f2d_variant={attrs.get('f2d_variant')}")

    tar = args.base / "walkthrough" / "walkthrough_data.tar"
    with tarfile.open(tar, "w") as t:
        for f in files:
            t.add(f, arcname=f"walkthrough_data/{f.name}")
    print(f"\n-> {tar}  ({tar.stat().st_size / 1e6:.0f} MB)")


if __name__ == "__main__":
    main()
