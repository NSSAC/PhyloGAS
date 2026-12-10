"""Assign benchmark variant labels to transmission components.

Moved from TwinSampler (``label_components.py``) because this produces
*ground truth for benchmarking*, not an ascertainment artefact.

TwinSampler finds connected components and emits ``component_id``. PhyloGAS
consumes those component ids and assigns ``variant_benchmark`` via one of
three sources (``benchmark.variant_source``):

  * ``seed``        Derive each component's label directly from the founder
                    genome (``real_strain`` / ``seed_variant``) that painted
                    its root index case in ``genetic_painter``. Combined with
                    ``genetic_painter.seed_pairing: bipartite``, this pairs
                    founder genomes to ABM chains by ``(tick, size)`` *once*
                    at painting time and guarantees 100% concordance between
                    each chain's nucleotide backbone and ``variant_benchmark``.
  * ``schedule``    Match simulated components against an importation schedule
                    post-hoc (bipartite or temporal), independent of painted
                    genomes (useful for counterfactual variant overlays).
  * ``simulation``  Read the simulation's own chain attribution sidecar
                    (e.g. ESCAPE's ``root_source``: ``spill`` | ``conf``).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.preprocessing import minmax_scale


# ==========================================================================
# Matchers (ported verbatim from TwinSampler label_components.py)
# ==========================================================================
def mode1_temporal_match(sim_components, real_imports):
    """Assigns variants by finding the closest real importation in time."""
    print("  Applying Mode 1: Temporal & Proportional Matching...")
    if real_imports.empty or sim_components.empty:
        return {}

    # Sort both by tick
    sim_components = sim_components.sort_values('first_tick').reset_index(drop=True)
    real_imports = real_imports.sort_values('tick').reset_index(drop=True)
    
    assignments = {}
    real_imports_used = [False] * len(real_imports)
    
    # For each simulated component, find the best available real import
    for sim_idx, sim_row in sim_components.iterrows():
        best_real_idx = -1
        min_dist = float('inf')
        
        # Find the closest *unused* real import
        for real_idx, real_row in real_imports.iterrows():
            if not real_imports_used[real_idx]:
                dist = abs(sim_row['first_tick'] - real_row['tick'])
                if dist < min_dist:
                    min_dist = dist
                    best_real_idx = real_idx
        
        if best_real_idx != -1:
            assignments[sim_row['component_id']] = real_imports.loc[best_real_idx, 'variant']
            real_imports_used[best_real_idx] = True # Mark as used
            
    return assignments

def mode2_bipartite_match(sim_components, real_imports, time_weight=0.7, max_time_penalty_days=90):
    """
    Assigns variants using optimized bipartite matching on time and size,
    with a heavy penalty for matches outside a reasonable time window.
    (Optimized with NumPy broadcasting for massive component lists).
    """
    print(f"  Applying Mode 2: Bipartite Matching (time_weight={time_weight}, penalty_window={max_time_penalty_days} days)...")
    if real_imports.empty or sim_components.empty:
        return {}

    # Normalize size columns for fair comparison in cost function
    sim_components['norm_size'] = minmax_scale(sim_components['component_size'])
    real_imports['norm_size'] = minmax_scale(real_imports['sample_count'])
    
    # --- VECTORIZED MATRIX CALCULATION ---
    print("  Calculating cost matrix...")
    # 1. Extract values as numpy arrays and reshape for broadcasting
    # sim arrays become shape (N, 1)
    sim_ticks = sim_components['first_tick'].values[:, np.newaxis]
    sim_sizes = sim_components['norm_size'].values[:, np.newaxis]
    
    # real arrays become shape (1, M)
    real_ticks = real_imports['tick'].values[np.newaxis, :]
    real_sizes = real_imports['norm_size'].values[np.newaxis, :]
    
    # 2. Compute differences (Broadcasting automatically creates N x M matrices)
    time_diffs = np.abs(sim_ticks - real_ticks)
    size_costs = np.abs(sim_sizes - real_sizes)
    
    # 3. Calculate Base Cost
    time_normalizer = float(max_time_penalty_days)
    norm_time_cost = time_diffs / time_normalizer
    cost_matrix = (time_weight * norm_time_cost) + ((1 - time_weight) * size_costs)
    
    # 4. Apply massive penalty if out of window
    cost_matrix = np.where(time_diffs > max_time_penalty_days, cost_matrix + 1000, cost_matrix)
            
    # --- SOLVE THE ASSIGNMENT ---
    print(f"  Solving linear sum assignment for {cost_matrix.shape[0]}x{cost_matrix.shape[1]} matrix...")
    sim_indices, real_indices = linear_sum_assignment(cost_matrix)
    
    # --- CREATE THE ASSIGNMENT MAP ---
    assignments = {}
    
    # Extract native arrays for fast lookup
    comp_ids = sim_components['component_id'].values
    variants = real_imports['variant'].values
    
    for i, j in zip(sim_indices, real_indices):
        assignments[comp_ids[i]] = variants[j]
        
    return assignments


# ==========================================================================
# Plumbing
# ==========================================================================
VARIANT_COLUMN = "variant_benchmark"
LEGACY_VARIANT_COLUMN = "variant_label"

_TICK_COLUMNS = ("exposure_tick", "sim_tick", "tick")
_PID_COLUMNS = ("pid", "sim_pid", "alias_pid")


def summarize_components(events: pd.DataFrame) -> pd.DataFrame:
    """Rebuild the (component_id, first_tick, component_size) table.

    TwinSampler already ran connected-component detection, so this is a
    groupby rather than a second graph traversal.
    """
    if "component_id" not in events.columns:
        sys.exit(
            "  Error: no 'component_id' column in the events file.\n"
            "         Run TwinSampler's simulate-linelist first; it emits this."
        )
    tick_col = next((c for c in _TICK_COLUMNS if c in events.columns), None)
    if tick_col is None:
        sys.exit(f"  Error: no tick column; looked for {', '.join(_TICK_COLUMNS)}")
    pid_col = next((c for c in _PID_COLUMNS if c in events.columns), None)
    if pid_col is None:
        sys.exit(f"  Error: no pid column; looked for {', '.join(_PID_COLUMNS)}")

    summary = (
        events.groupby("component_id")
        .agg(first_tick=(tick_col, "min"), component_size=(pid_col, "nunique"))
        .reset_index()
    )
    print(f"  {len(summary):,} components (tick column '{tick_col}', "
          f"size by unique '{pid_col}')")
    return summary


def unroll_schedule(schedule: pd.DataFrame) -> pd.DataFrame:
    """Expand a per-row importation schedule into one row per cluster."""
    required = {"tick", "variant", "clusters", "sample_count"}
    missing = required - set(schedule.columns)
    if missing:
        sys.exit(f"  Error: schedule is missing columns: {', '.join(sorted(missing))}")
    rows = []
    for _, r in schedule.iterrows():
        n = int(r["clusters"])
        avg = r["sample_count"] / n if n > 0 else 0
        for _ in range(n):
            rows.append({"tick": r["tick"], "variant": r["variant"], "sample_count": avg})
    return pd.DataFrame(rows)


#: Default label when the simulation says nothing about a component.
UNLABELLED = "background"

#: Where a simulation's own chain label is looked for, in preference order.
#: ESCAPE's `extract_tree` writes `root_source` (spill | conf); `root_pid`
#: identifies the chain itself and is the fallback when the categorical label
#: is absent, which it is for any model without a zoonotic/point-source split.
SIM_LABEL_COLUMNS = ("root_source", "root_pid")


def assign_from_simulation(
    events: pd.DataFrame,
    labels: pd.DataFrame,
    column: str = VARIANT_COLUMN,
    label_column: str | None = None,
) -> pd.DataFrame:
    """Label components from the simulation's own chain attribution.

    The default path (`assign_variants`) matches components against a
    real-world importation schedule, which is what makes prevalence a
    *benchmark*: the truth comes from outside the simulation. This is the
    alternative, for a platform that already states which chain -- and which
    kind of introduction -- every infection descends from.

    It is deliberately not the default. Taking the label from the simulation
    means the prevalence benchmark no longer scores recovery of an external
    truth, and not every simulation emits such a label at all, so a config
    that relies on one is less portable.

    Components are labelled by majority vote over their members rather than by
    taking any single infection's value. The two agree whenever TwinSampler's
    components and the simulation's chains are the same partition; the vote is
    what makes a disagreement visible (and reported) instead of arbitrary.
    """
    summary = summarize_components(events)        # validates component_id
    if "alias_pid" not in events.columns:
        sys.exit("  Error: no 'alias_pid' column in the events file; it is the "
                 "join key to the simulation's chain labels.")
    if "alias_pid" not in labels.columns:
        sys.exit("  Error: the chain-label file has no 'alias_pid' column.")

    if label_column is None:
        label_column = next((c for c in SIM_LABEL_COLUMNS if c in labels.columns), None)
    if label_column is None:
        sys.exit(
            "  Error: the chain-label file carries none of "
            f"{', '.join(SIM_LABEL_COLUMNS)}, so the simulation states no chain "
            "label to assign from.\n"
            "         Not every simulation emits one. Use the schedule-based "
            "assignment instead (benchmark.variant_source: schedule).")
    if label_column not in labels.columns:
        sys.exit(f"  Error: the chain-label file has no '{label_column}' column "
                 f"(it has: {', '.join(labels.columns)}).")
    print(f"  labelling components from '{label_column}'")

    keyed = labels[["alias_pid", label_column]].astype({"alias_pid": str})
    paired = (events[["component_id", "alias_pid"]]
              .astype({"alias_pid": str})
              .merge(keyed, on="alias_pid", how="inner"))
    if paired.empty:
        sys.exit("  Error: no event's alias_pid matched the chain-label file. "
                 "Is it the sidecar from this run's `phylogas ingest-abm`?")
    matched = len(paired) / len(events)
    print(f"  {len(paired):,} of {len(events):,} events matched a chain label "
          f"({matched:.1%})")

    votes = (paired.groupby(["component_id", label_column])
             .size().reset_index(name="n")
             .sort_values(["component_id", "n"], ascending=[True, False]))
    winners = votes.drop_duplicates("component_id")
    mapping = dict(zip(winners["component_id"], winners[label_column].astype(str)))

    split = votes.groupby("component_id").size()
    mixed = int((split > 1).sum())
    if mixed:
        print(f"  NOTE: {mixed:,} of {len(mapping):,} components span more than "
              f"one {label_column} value; each takes its majority. TwinSampler's "
              f"components and the simulation's chains are not the same "
              f"partition for those.")

    out = events.copy()
    out[column] = out["component_id"].map(mapping).fillna(UNLABELLED)
    counts = out[column].value_counts()
    print(f"  assigned {len(mapping):,} of {len(summary):,} components; "
          f"event counts:")
    for v, n in counts.head(12).items():
        print(f"    {str(v):22s} {n:>10,}")
    return out


def _open_text_auto(path: str | Path):
    import gzip
    import lzma

    p = str(path)
    if p.endswith(".xz"):
        return lzma.open(p, "rt", encoding="utf-8")
    if p.endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8")
    return open(p, "r", encoding="utf-8")


def _load_manifest_sublineages(seed_manifest: str | Path | pd.DataFrame | None) -> dict[str, str]:
    """Map ``strain -> sublineage/variant`` (and ``donor_strain -> sublineage``) from a seed manifest."""
    if seed_manifest is None:
        return {}
    if isinstance(seed_manifest, pd.DataFrame):
        man = seed_manifest
    else:
        p = Path(seed_manifest)
        if not p.is_file():
            return {}
        man = pd.read_csv(p)
    if "strain" not in man.columns:
        return {}
    vcol = next((c for c in ("sublineage", "variant", "lineage", "pango", "clade") if c in man.columns), None)
    if vcol is None:
        return {}
    out: dict[str, str] = {}
    for st_val, var_val in zip(man["strain"].astype(str), man[vcol]):
        st_s = st_val.strip()
        var_s = "" if pd.isna(var_val) else str(var_val).strip()
        if st_s and var_s:
            out[st_s] = var_s
    if "donor_strain" in man.columns:
        for d_val, var_val in zip(man["donor_strain"].astype(str), man[vcol]):
            d_s = d_val.strip()
            var_s = "" if pd.isna(var_val) else str(var_val).strip()
            if d_s and var_s and d_s not in out:
                out[d_s] = var_s
    return out


def _resolve_seed_label(real_strain: str, seed_variant: str, manifest_map: dict[str, str]) -> str:
    if seed_variant:
        return seed_variant
    rs = real_strain.strip()
    if not rs:
        return ""
    if rs in manifest_map:
        return manifest_map[rs]
    base_rs = rs.split("__intro", 1)[0].split("__seed", 1)[0].split("__dup", 1)[0]
    if base_rs in manifest_map:
        return manifest_map[base_rs]
    return base_rs or rs


def assign_from_seeds(
    events: pd.DataFrame,
    seed_assignments: str | Path | pd.DataFrame | None = None,
    painted_metadata: str | Path | None = None,
    seed_manifest: str | Path | pd.DataFrame | None = None,
    column: str = VARIANT_COLUMN,
) -> pd.DataFrame:
    """Label transmission components directly from the founder seed sequences
    that painted their root index cases (``benchmark.variant_source: seed``).

    Reads ``<output_prefix>.seed_assignments.csv`` (written by ``genetic_painter``)
    when present, and falls back to streaming ``painted.metadata.tsv[.xz]``
    joined against ``*_seed_manifest.csv`` for runs painted before
    ``.seed_assignments.csv`` existed.
    """
    import csv

    summary = summarize_components(events)
    if "alias_pid" not in events.columns:
        sys.exit(
            "  Error: no 'alias_pid' column in the events file; it is required "
            "to join painted founder seed assignments to transmission components."
        )

    manifest_map = _load_manifest_sublineages(seed_manifest)
    alias_to_label: dict[str, str] = {}

    if seed_assignments is not None:
        if isinstance(seed_assignments, pd.DataFrame):
            sa_df = seed_assignments
        else:
            sa_path = Path(seed_assignments)
            sa_df = pd.read_csv(sa_path, dtype={"alias_pid": str}) if sa_path.is_file() else None
        if sa_df is not None and not sa_df.empty and "alias_pid" in sa_df.columns:
            for row in sa_df.itertuples(index=False):
                al = str(getattr(row, "alias_pid", "") or "").strip()
                if not al or al.lower() in ("nan", "none"):
                    continue
                raw_rs = getattr(row, "real_strain", "")
                rs_str = "" if pd.isna(raw_rs) else str(raw_rs).strip()
                raw_sv = getattr(row, "seed_variant", "")
                sv_str = "" if pd.isna(raw_sv) else str(raw_sv).strip()
                lbl = _resolve_seed_label(rs_str, sv_str, manifest_map)
                if lbl:
                    alias_to_label[al] = lbl

    if not alias_to_label and painted_metadata is not None and Path(painted_metadata).is_file():
        with _open_text_auto(painted_metadata) as fh:
            first = fh.readline().rstrip("\r\n")
            if first:
                dl = "\t" if first.count("\t") >= first.count(",") else ","
                cols = [c.strip() for c in next(csv.reader([first], delimiter=dl))]
                c_idx = {c: i for i, c in enumerate(cols)}
                i_al = c_idx.get("alias_pid")
                i_rs = c_idx.get("real_strain")
                i_sv = c_idx.get("seed_variant")
                if i_al is not None and (i_rs is not None or i_sv is not None):
                    req_max = max(x for x in (i_al, i_rs, i_sv) if x is not None)
                    for row in csv.reader(fh, delimiter=dl):
                        if len(row) <= req_max:
                            continue
                        al = row[i_al].strip()
                        rs_str = row[i_rs].strip() if i_rs is not None else ""
                        sv_str = row[i_sv].strip() if i_sv is not None else ""
                        if not al or (not rs_str and not sv_str):
                            continue
                        if rs_str.lower() in ("nan", "none", "na", "null"):
                            rs_str = ""
                        if sv_str.lower() in ("nan", "none", "na", "null"):
                            sv_str = ""
                        if not rs_str and not sv_str:
                            continue
                        lbl = _resolve_seed_label(rs_str, sv_str, manifest_map)
                        if lbl:
                            alias_to_label[al] = lbl

    if not alias_to_label:
        sys.exit(
            "  Error: could not recover any founder seed assignments from "
            "--seed-assignments or --painted-metadata.\n"
            "         Run `phylogas paint` first (or use benchmark.variant_source: schedule)."
        )

    keyed = pd.DataFrame(
        list(alias_to_label.items()),
        columns=["alias_pid", "_seed_label"],
    )
    paired = (
        events[["component_id", "alias_pid"]]
        .astype({"alias_pid": str})
        .merge(keyed, on="alias_pid", how="inner")
    )
    if paired.empty:
        sys.exit(
            "  Error: no event's alias_pid matched a painted root seed assignment. "
            "Check that paint_network and simulate_linelist ran on the same ABM log."
        )

    votes = (
        paired.groupby(["component_id", "_seed_label"])
        .size()
        .reset_index(name="n")
        .sort_values(["component_id", "n"], ascending=[True, False])
    )
    winners = votes.drop_duplicates("component_id")
    mapping = dict(zip(winners["component_id"], winners["_seed_label"].astype(str)))

    split = votes.groupby("component_id").size()
    mixed = int((split > 1).sum())
    if mixed:
        print(
            f"  NOTE: {mixed:,} of {len(mapping):,} components contained multiple "
            f"seeded roots with different labels; each takes its majority."
        )

    out = events.copy()
    out[column] = out["component_id"].map(mapping).fillna(UNLABELLED)
    counts = out[column].value_counts()
    print(
        f"  assigned {len(mapping):,} of {len(summary):,} components from painted "
        f"founder seeds ({len(alias_to_label):,} root seed(s)); event counts:"
    )
    for v, n in counts.head(12).items():
        print(f"    {str(v):22s} {n:>10,}")
    return out


def assign_variants(
    events: pd.DataFrame,
    schedule: pd.DataFrame,
    mode: str = "bipartite",
    column: str = VARIANT_COLUMN,
) -> pd.DataFrame:
    """Attach ``column`` to every event, via its component's matched variant."""
    summary = summarize_components(events)
    real_imports = unroll_schedule(schedule)
    if real_imports.empty:
        sys.exit("  Error: the importation schedule expanded to zero clusters.")
    print(f"  {len(real_imports):,} scheduled importation clusters")

    if mode in ("bipartite", "variant_bipartite"):
        mapping = mode2_bipartite_match(summary.copy(), real_imports.copy())
    elif mode in ("temporal", "variant_temporal"):
        mapping = mode1_temporal_match(summary.copy(), real_imports.copy())
    else:
        sys.exit(f"  Error: unknown mode '{mode}' (use bipartite or temporal)")

    out = events.copy()
    out[column] = out["component_id"].map(mapping).fillna("background")
    counts = out[column].value_counts()
    print(f"  assigned {len(mapping):,} components; event counts:")
    for v, n in counts.head(12).items():
        print(f"    {str(v):22s} {n:>10,}")
    return out
