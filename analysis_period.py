"""
analysis_period.py -- the ONE place where the analysis period is defined.

Two named periods:

    replication   1979-2020   Prosser et al. (2023)'s period. Every result in the
                              replication, the scorecard and the first quantile note
                              is on this period. DEFAULT, so every script run
                              without --period does exactly what it did before.
    extended      1979-2025   the full series on ADA since the Dec 2026 extension
                              (FINAL_DATASET.md U7). For new analyses.

Any other span can be given with --start-year / --end-year (they override the
named period's ends).

FILE NAMES. Outputs of the replication period keep their existing names, so
nothing that already exists is renamed or overwritten and every downstream
reader keeps working. Any other period appends a suffix, e.g.

    per_diagnostic_annual_moderate_audit_series.csv            1979-2020
    per_diagnostic_annual_moderate_audit_1979-2025_series.csv  1979-2025

so two periods can never overwrite each other's results.

Usage in a script:

    import analysis_period as ap_period
    ap_period.add_args(parser)
    ...
    P = ap_period.resolve(args)       # P.start, P.end, P.years, P.suffix, P.label
    tag = base_tag + P.suffix
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass

PERIODS = {
    "replication": (1979, 2020),
    "extended": (1979, 2025),
}
DEFAULT = "replication"
REFERENCE = PERIODS["replication"]      # the period whose files carry no suffix


@dataclass(frozen=True)
class Period:
    start: int
    end: int
    name: str           # 'replication', 'extended' or 'custom'

    @property
    def years(self) -> list[int]:
        return list(range(self.start, self.end + 1))

    @property
    def n(self) -> int:
        return self.end - self.start + 1

    @property
    def suffix(self) -> str:
        """'' for 1979-2020, '_<start>-<end>' for anything else."""
        return "" if (self.start, self.end) == REFERENCE else f"_{self.start}-{self.end}"

    @property
    def label(self) -> str:
        """For titles and axis labels, with an en dash: '1979–2025'."""
        return f"{self.start}\u2013{self.end}"

    def windows(self, width: int = 10) -> tuple[tuple[int, int], tuple[int, int]]:
        """First and last `width` years, e.g. ((1979, 1988), (2016, 2025))."""
        return (self.start, self.start + width - 1), (self.end - width + 1, self.end)


def add_args(parser: argparse.ArgumentParser) -> None:
    g = parser.add_argument_group("analysis period")
    g.add_argument("--period", choices=list(PERIODS), default=None,
                   help=f"named period, default {DEFAULT} "
                        + ", ".join(f"{k}={a}-{b}" for k, (a, b) in PERIODS.items()))
    g.add_argument("--start-year", type=int, default=None,
                   help="override the first year of the period")
    g.add_argument("--end-year", type=int, default=None,
                   help="override the last year of the period")


def resolve(args: argparse.Namespace) -> Period:
    name = args.period or DEFAULT
    start, end = PERIODS[name]
    if getattr(args, "start_year", None) is not None:
        start = args.start_year
    if getattr(args, "end_year", None) is not None:
        end = args.end_year
    if end < start:
        raise SystemExit(f"!! end year {end} is before start year {start}")
    named = {v: k for k, v in PERIODS.items()}
    return Period(start, end, named.get((start, end), "custom"))


def from_years(years) -> Period:
    """The Period that a data file covers (for the local scripts, which read
    the years from the file rather than trusting an argument)."""
    ys = sorted(int(y) for y in set(years))
    start, end = ys[0], ys[-1]
    named = {v: k for k, v in PERIODS.items()}
    return Period(start, end, named.get((start, end), "custom"))
