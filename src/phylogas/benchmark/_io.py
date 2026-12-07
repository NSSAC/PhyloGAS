"""Shared I/O, calendar, and stratum-resolution helpers for benchmark modules."""

from __future__ import annotations

import datetime as _dt
import gzip
import lzma
import os
import re
from pathlib import Path
from typing import Sequence

import pandas as pd

NO_CONTACT_TOKENS = frozenset({"", "-1", "nan", "None", "<NA>", "null"})

# Candidate stratum column aliases so callers passing "county" or "age"
# transparently match tables using "county_fips"/"fips" or "age_group".
STRATUM_COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "county": ("county", "county_state", "county_fips", "fips"),
    "age": ("age_group", "age_band", "age"),
    "age_group": ("age_group", "age_band", "age"),
    "race": ("smh_race", "race"),
    "smh_race": ("smh_race", "race"),
    "sex": ("sex", "gender"),
    "rucc": ("rucc_code", "rucc"),
    "rucc_code": ("rucc_code", "rucc"),
}


def open_text_auto(path: str | Path, mode: str = "rt"):
    """Open plain, ``.gz``, or ``.xz`` UTF-8 text files transparently."""
    p = str(path)
    if p.endswith(".xz"):
        return lzma.open(p, mode, encoding="utf-8")
    if p.endswith(".gz"):
        return gzip.open(p, mode, encoding="utf-8")
    raw_mode = mode.replace("t", "")
    return open(p, raw_mode, encoding="utf-8", newline="" if "w" in raw_mode else None)


def parse_iso_ordinal(date_str: str) -> int:
    """Fast parser for ``YYYY-MM-DD`` prefixes to Gregorian proleptic ordinal (``0`` if invalid)."""
    if not date_str:
        return 0
    s = str(date_str).strip()[:10]
    if len(s) == 10 and s[4] == "-" and s[7] == "-":
        try:
            return _dt.date(int(s[0:4]), int(s[5:7]), int(s[8:10])).toordinal()
        except ValueError:
            return 0
    return 0


def week_index_series(dates: pd.Series, start_date: str | pd.Timestamp) -> pd.Series:
    """BeyondBaseline calendar week index: week ``0`` is ``[start_date - 7d, start_date - 1d]``."""
    start_ts = pd.Timestamp(start_date)
    week0 = start_ts - pd.Timedelta(days=7)
    return (pd.to_datetime(dates, errors="coerce") - week0).dt.days // 7


def strategy_label_from_path(path: str | Path) -> tuple[str, str]:
    """Recover ``(scenario_id, algorithm_label)`` from a sample CSV filename."""
    name = os.path.basename(str(path))
    for suffix in (".csv.xz", ".csv.gz", ".csv"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    name = re.sub(r"_samples$", "", name)
    m = re.search(r"scenario(\d+)_(.+)$", name)
    if m:
        return m.group(1), m.group(2)
    return "1", name


def resolve_stratum_columns(
    requested: Sequence[str],
    available_columns: Sequence[str],
) -> list[str]:
    """Resolve logical stratum names (e.g. ``['county']``) against actual DataFrame columns.

    Returns the resolved column list in order, or an empty list if any requested
    axis has no matching column in ``available_columns``.
    """
    have = {c.strip(): c.strip() for c in available_columns}
    lower_map = {c.lower(): c for c in have}
    resolved: list[str] = []
    for req in requested:
        key = str(req).strip()
        if not key:
            continue
        if key in have:
            resolved.append(have[key])
            continue
        if key.lower() in lower_map:
            resolved.append(lower_map[key.lower()])
            continue
        candidates = STRATUM_COLUMN_ALIASES.get(key.lower(), ())
        matched = next(
            (have[c] if c in have else lower_map.get(c.lower()) for c in candidates
             if c in have or c.lower() in lower_map),
            None,
        )
        if matched is None:
            return []
        if matched not in resolved:
            resolved.append(matched)
    return resolved
