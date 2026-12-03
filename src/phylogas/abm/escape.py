"""ESCAPE -> EpiHiper transmission log.

ESCAPE writes one run as a directory:

    tree.parquet      one row per infection: the transmission tree, already
                      reconstructed (see `goatflu/runs.py::extract_tree`)
    run.json          parameters, configs and calibration scores
    daily.parquet     per-tick, per-region counts
    reported.parquet  the same after ESCAPE's own detection model
    output.h5         the raw per-tick state/transmission arrays

Only `tree.parquet` is read here. The other files are aggregates or the raw
source `tree.parquet` was distilled from, and nothing in PhyloGAS needs them.

Why a translation rather than a second reader in the painter
------------------------------------------------------------
ESCAPE's output is the *more* distilled of the two: EpiHiper emits a long
event log that the painter and TwinSampler each independently reduce to a
tree, while ESCAPE hands over the reduction. Expanding it back to the long
form therefore looks backwards -- but it is what keeps the painter,
TwinSampler and BeyondBaseline untouched, and two of those are separate
packages pinned by version. The expansion is also cheap here: one ESCAPE run
is ~265k infections and ~760k transition rows, against ~91M rows for an
EpiHiper state.

The shape difference, concretely
--------------------------------
                    EpiHiper                      ESCAPE
    grain           one row per state transition  one row per infection
    tree            implicit: contact_pid on E*   explicit: infector_pid,
                    rows, -1 meaning an import    plus generation, root_node
    clinical course long: exit_state strings      wide: tick_onset,
                                                  tick_asymptomatic, ...
    reinfection     yes                           no (pid is unique)

`exit_state` carries two facts PhyloGAS's consumers destructure again:
`{prefix}_{age_code}`. The prefix gives the severity tier the ascertainment
model is keyed on, and the age code gives its age band. ESCAPE states both
exactly -- the clinical columns and an integer `age` -- so this module
composes the string rather than guessing at it.

Not every ESCAPE model emits every clinical column. A disease model with no
hospitalisation has no `tick_hospitalized`, and one that tracks only
infection has none of them. Missing columns are skipped with a note rather
than failed on; see `docs/abm_platforms.md` for what that costs downstream.
"""

from __future__ import annotations

import datetime as _dt
import json
from pathlib import Path

from . import AbmError

TREE_FILE = "tree.parquet"
RUN_FILE = "run.json"

#: Columns this module cannot work without.
REQUIRED_COLUMNS = ("pid", "tick_infected", "infector_pid")

#: ESCAPE's wide clinical columns, as (column, EpiHiper prefix, severity).
#:
#: The prefixes are the ones TwinSampler's severity map recognises
#: (`linelist_generation.ascertainment_module._map_abm_state_to_model_inputs`):
#: A/P are asymptomatic, I is mild, and H/hM/D/dM/Vent are severe. `severity`
#: is recorded here only so this table documents the consequence of each
#: mapping; nothing reads it back.
CLINICAL_STATES = (
    ("tick_asymptomatic", "A", "asymptomatic"),
    ("tick_onset", "I", "mild"),
    ("tick_hospitalized", "hM", "severe"),
    ("tick_died", "dM", "severe"),
)

#: Recovery. Emitted so the log is a faithful account of the run; it is not an
#: ascertainable state, so `ascertainment.prefix_override` filters it out.
RECOVERED_STATE = ("tick_recovered", "R")

#: ESCAPE's OWN detection, which is a second ascertainment model sitting in
#: front of TwinSampler's. Left out of the log unless asked for -- see
#: `emit_detections` in `ingest()` and `escape.sim_detections` in the config.
DETECTED_STATE = ("tick_identified", "Q")

#: Exact age -> EpiHiper age code, from the `ann:label` fields of the disease
#: model (`cfg/exp1/disease.json`) that TwinSampler's AGE_CODE_TO_BAND mirrors:
#: p preschool 0-4, s school-aged 5-17, a adult 18-49, o older adult 50-64,
#: g golden-aged 65+. Upper bounds are inclusive.
AGE_CODES = ((4, "p"), (17, "s"), (49, "a"), (64, "o"), (10**6, "g"))

#: Columns deliberately NOT carried into the log or the metadata.
#:
#: `region`/`region_id` are ESCAPE's five VDH health regions. Nextstrain also
#: has a `region`, which must stay "North America" for ncov to place the
#: sequences, so letting ESCAPE's through would silently overwrite a field the
#: tree build depends on. County is unaffected and reaches TwinSampler the
#: usual way, from the demographics join on `pid`.
DROPPED_COLUMNS = ("region", "region_id")


def _tree_path(run_dir: str | Path) -> Path:
    run = Path(run_dir)
    if run.is_file():
        # Tolerate being pointed straight at the parquet.
        return run
    tree = run / TREE_FILE
    if not tree.is_file():
        raise AbmError(
            f"no {TREE_FILE} in {run}; escape.run_dir should be an ESCAPE run "
            f"directory (it also holds {RUN_FILE}, daily.parquet, output.h5).")
    return tree


def _read_tree(run_dir: str | Path, columns=None):
    import pandas as pd

    tree = _tree_path(run_dir)
    try:
        df = pd.read_parquet(tree, columns=columns)
    except Exception as exc:                            # noqa: BLE001
        raise AbmError(f"could not read {tree}: {exc}") from exc
    if columns is None:
        missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
        if missing:
            raise AbmError(
                f"{tree} is missing required column(s) {', '.join(missing)}; "
                f"it does not look like an ESCAPE transmission tree.")
    return df


def tick_zero(run_dir: str | Path) -> _dt.date:
    """Calendar date of tick 0, read from the run's own dating.

    `date_infected` is `tick_zero + tick_infected` days for every row, so the
    offset is recoverable exactly and there is no second copy of the calendar
    to drift from the simulation's.
    """
    import pandas as pd

    df = _read_tree(run_dir, columns=["tick_infected", "date_infected"])
    if df.empty:
        raise AbmError(f"{_tree_path(run_dir)} has no infections to date tick 0 from")
    offsets = (pd.to_datetime(df["date_infected"])
               - pd.to_timedelta(df["tick_infected"].astype("int64"), unit="D"))
    distinct = offsets.drop_duplicates()
    if len(distinct) != 1:
        raise AbmError(
            f"{_tree_path(run_dir)} dates tick 0 inconsistently "
            f"({len(distinct)} distinct offsets, e.g. "
            f"{', '.join(str(d.date()) for d in distinct.head(3))}); "
            f"set abm.tick_zero explicitly.")
    return distinct.iloc[0].date()


def first_tick(run_dir: str | Path) -> int:
    """First tick carrying an infection."""
    df = _read_tree(run_dir, columns=["tick_infected"])
    if df.empty:
        raise AbmError(f"{_tree_path(run_dir)} has no infections")
    return int(df["tick_infected"].min())


def age_codes(ages):
    """Vectorised exact age -> EpiHiper age code.

    Ages outside the table cannot happen (the last bound is open), but a NaN
    can if a tree carries no age; those fall back to the adult code, matching
    TwinSampler's own fallback for a state with no age suffix.
    """
    import numpy as np
    import pandas as pd

    series = pd.to_numeric(pd.Series(ages).reset_index(drop=True), errors="coerce")
    out = pd.Series(np.full(len(series), "a", dtype=object))
    remaining = series.notna()
    previous = -1
    for bound, code in AGE_CODES:
        band = remaining & (series > previous) & (series <= bound)
        out[band] = code
        previous = bound
    return out


def _state_rows(df, column, prefix, variant_token, codes):
    """Transition rows for one clinical column, dropping infections that never
    reached it (ESCAPE writes NA when the run ended first)."""
    import pandas as pd

    present = df[column].notna()
    if not present.any():
        return None
    sub = df.loc[present]
    return pd.DataFrame({
        "tick": sub[column].astype("int64"),
        "pid": sub["pid"].astype("int64"),
        "exit_state": prefix + str(variant_token) + "_" + codes[present.to_numpy()],
        # Only the exposure row carries the infector. Every later state of the
        # same infection has none, exactly as EpiHiper writes it.
        "contact_pid": -1,
    })


def ingest(
    run_dir: str | Path,
    out_path: str | Path,
    *,
    variant_token: str | int = 2,
    emit_detections: bool = False,
    emit_recovered: bool = True,
    write_sidecars: bool = True,
    quiet: bool = False,
) -> dict:
    """Write an ESCAPE run as an EpiHiper-format transmission log.

    Args:
      run_dir: ESCAPE run directory (holding `tree.parquet`), or that file.
      out_path: destination log. `.gz`/`.xz` compresses by extension.
      variant_token: the digit in each state name. ESCAPE models one pathogen,
        but EpiHiper's two-wave runs made the variant part of the state, and
        `genetic_painter.painted_prefix`, `ascertainment.prefix_override` and
        TwinSampler's `--target_variant` all key on it. Keeping the default 2
        means an ESCAPE config needs no change to any of them.
      emit_detections: include ESCAPE's own detections (`tick_identified`) in
        the log. Off by default: TwinSampler is the pipeline's ascertainment
        model, and letting a second one through would stack two lenses. The
        detections are still written to a sidecar either way.
      emit_recovered: include recovery transitions. Harmless either way --
        `ascertainment.prefix_override` filters them out.
      write_sidecars: also write the chain-label and detection truth files.

    Returns a stats dict (also printed unless `quiet`).
    """
    import pandas as pd

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    df = _read_tree(run_dir)
    if df.empty:
        raise AbmError(f"{_tree_path(run_dir)} has no infections")

    token = str(variant_token)
    codes = age_codes(df["age"] if "age" in df.columns else [None] * len(df))

    # The exposure row. This is the one that carries the tree: contact_pid is
    # the infector, or -1 for an introduction, which is exactly how both
    # consumers find the roots.
    infector = pd.to_numeric(df["infector_pid"], errors="coerce").fillna(-1).astype("int64")
    frames = [pd.DataFrame({
        "tick": df["tick_infected"].astype("int64"),
        "pid": df["pid"].astype("int64"),
        "exit_state": "E" + token + "_" + codes,
        "contact_pid": infector,
    })]

    emitted, skipped = [], []
    states = list(CLINICAL_STATES)
    if emit_recovered:
        states.append((RECOVERED_STATE[0], RECOVERED_STATE[1], None))
    if emit_detections:
        states.append((DETECTED_STATE[0], DETECTED_STATE[1], None))
    for column, prefix, _severity in states:
        if column not in df.columns:
            skipped.append(column)
            continue
        rows = _state_rows(df, column, prefix, token, codes)
        if rows is None:
            skipped.append(column)
            continue
        frames.append(rows)
        emitted.append(f"{prefix}{token} ({column}, {len(rows):,})")

    log = pd.concat(frames, ignore_index=True)
    # EpiHiper emits in non-decreasing tick order and the painter relies on it
    # (it walks seeds and transmissions in one chronological pass). Sorting
    # stably keeps each tick's exposure rows ahead of that tick's later states.
    log = log.sort_values(["tick", "pid"], kind="stable").reset_index(drop=True)
    log.to_csv(out, index=False)

    stats = {
        "run_dir": str(run_dir),
        "log": str(out),
        "infections": int(len(df)),
        "rows": int(len(log)),
        "introductions": int((infector == -1).sum()),
        "ticks": (int(df["tick_infected"].min()), int(df["tick_infected"].max())),
        "variant_token": token,
        "states": emitted,
        "skipped_columns": skipped,
        "detections_in_log": bool(emit_detections),
        "sidecars": {},
    }
    if write_sidecars:
        stats["sidecars"] = _write_sidecars(df, out, quiet=quiet)
    if not quiet:
        _report(stats)
    return stats


def sidecar_paths(log_path: str | Path) -> dict:
    """Where the sidecars sit for a given transmission log.

    Derived from the log's path rather than configured separately, so the
    Snakefile's declared outputs and what `ingest()` actually writes cannot
    drift apart.
    """
    stem = str(log_path)
    for suffix in (".gz", ".xz", ".bz2", ".zst"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    if stem.endswith(".csv"):
        stem = stem[: -len(".csv")]
    return {"chains": f"{stem}.chains.csv",
            "sim_detections": f"{stem}.sim_detections.csv"}


def _write_sidecars(df, log_path: Path, *, quiet: bool = False) -> dict:
    """Write the two truth files derived from the tree.

    Both are ESCAPE facts that have no EpiHiper counterpart and so cannot
    travel in the transmission log. They are written unconditionally because
    they are small and are ground truth; whether anything *uses* them is a
    separate, configured decision.

    chains        alias_pid -> root_pid, root_source, generation. The chain
                  each infection belongs to, for `assign-variants
                  --sim-labels` and for scoring reconstruction against the
                  true generation depth.
    detections    the infections ESCAPE's own model detected, so its lens can
                  be compared against TwinSampler's rather than replaced by it.
    """
    import pandas as pd

    from .. import ids as _ids

    paths = sidecar_paths(log_path)
    alias = [_ids.alias_pid(p, t) for p, t
             in zip(df["pid"].astype("int64"), df["tick_infected"].astype("int64"))]
    written = {}

    # Both files are written even when the tree says nothing useful, because
    # the Snakefile declares them as outputs: a rule that does not create
    # every declared output fails the job. An empty file with a header is the
    # honest representation of "this simulation emitted no such label".
    chain_cols = [c for c in ("root_pid", "root_source", "generation") if c in df.columns]
    chains = df[chain_cols].copy() if chain_cols else pd.DataFrame(index=df.index)
    chains.insert(0, "alias_pid", alias)
    chains.to_csv(paths["chains"], index=False)
    written["chains"] = paths["chains"]
    if not chain_cols and not quiet:
        print("  no root_pid/root_source/generation in the tree: chain sidecar "
              "carries alias_pid only, and --sim-labels cannot be used")

    detected_col = DETECTED_STATE[0]
    if detected_col in df.columns:
        keep = df[detected_col].notna()
        pd.DataFrame({
            "alias_pid": [a for a, k in zip(alias, keep.to_numpy()) if k],
            "tick_identified": df.loc[keep, detected_col].astype("int64").to_numpy(),
        }).to_csv(paths["sim_detections"], index=False)
    else:
        pd.DataFrame(columns=["alias_pid", "tick_identified"]).to_csv(
            paths["sim_detections"], index=False)
        if not quiet:
            print(f"  no {detected_col} in the tree: this simulation models no "
                  f"detection of its own")
    written["sim_detections"] = paths["sim_detections"]
    return written


def _report(stats: dict) -> None:
    lo, hi = stats["ticks"]
    print(f"ESCAPE run : {stats['run_dir']}")
    print(f"  infections     : {stats['infections']:,} "
          f"({stats['introductions']:,} introductions)")
    print(f"  ticks          : {lo}-{hi}")
    print(f"  states emitted : E{stats['variant_token']} (exposure, "
          f"{stats['infections']:,})")
    for line in stats["states"]:
        print(f"                   {line}")
    if stats["skipped_columns"]:
        print(f"  not present    : {', '.join(stats['skipped_columns'])}")
        print("                   (a model that does not emit a clinical state "
              "cannot have it ascertained; see docs/abm_platforms.md)")
    if not stats["detections_in_log"]:
        print("  simulation detections: NOT in the log (TwinSampler applies its "
              "own lens; set escape.sim_detections: emit to include them)")
    for name, path in stats["sidecars"].items():
        print(f"  sidecar        : {name} -> {path}")
    print(f"  wrote          : {stats['rows']:,} rows -> {stats['log']}")


def ingest_from_config(cfg, out_path=None, **overrides) -> dict:
    """`ingest()` driven by a loaded config.

    Reads `escape.run_dir`, `escape.variant_token`, `escape.sim_detections`
    and `abm.transmission_log`; explicit keyword arguments win over all of
    them, so a CLI flag can override the config.
    """
    from . import _get, source, transmission_log

    mode = str(_get(cfg, "escape.sim_detections", "ignore") or "ignore").lower()
    if mode not in ("ignore", "emit"):
        raise AbmError(
            f"escape.sim_detections is {mode!r}; expected 'ignore' (the "
            f"default -- TwinSampler ascertains) or 'emit'.")
    kwargs = {
        "variant_token": _get(cfg, "escape.variant_token", 2) or 2,
        "emit_detections": mode == "emit",
        "emit_recovered": bool(_get(cfg, "escape.emit_recovered", True)),
    }
    kwargs.update({k: v for k, v in overrides.items() if v is not None})
    return ingest(source(cfg), out_path or transmission_log(cfg), **kwargs)
