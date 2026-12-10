"""Pathogen-agnostic local FASTA seed validation and ABM introduction pairing.

Supports ``seeds.mode: local_fasta`` for non-SARS-CoV-2 pathogens (e.g. ESCAPE
avian influenza / ``goatflu``, RSV, mpox) where seed genomes come from one or
more local FASTA files rather than UCSC's SARS-CoV-2 ClusterTracker TSV and
Pango lineage tables.

Key capabilities:
1. Validates donor seed FASTA(s) against ``genetic_painter.reference_fasta``
   (checking aligned sequence length concordance) and runs tool-free sequence
   quality screening (:func:`phylogas.seqprep.seed_qc.basic_failures`) without
   requiring ``nextclade`` or an ``ncov`` checkout.
2. Reads root introductions (``contact_pid == -1`` matching ``painted_prefix``)
   from the ABM transmission log in exact tick order (and optionally joins
   ESCAPE's ``<log>.chains.csv`` sidecar on ``alias_pid`` to stratify donor
   pools by ``root_source``, e.g. ``spill`` vs. ``conf``).
3. Emits one seed record per ABM root introduction (via deterministic ``cycle``
   or seeded ``random`` sampling with replacement when a small donor FASTA
   seeds hundreds of spillover chains), preventing ``genetic_painter.py`` from
   running out of positional seeds and dropping late-wave chains.
"""

from __future__ import annotations

import csv
import datetime as _dt
import gzip
import lzma
import random
from collections import Counter
from pathlib import Path
from typing import Mapping

from . import seed_qc as qc

VALID_SEED_MODES = ("clustertracker", "local_fasta")
VALID_SAMPLING_MODES = ("cycle", "random")


def _open_text_auto(path: str | Path, mode: str = "rt"):
    p = str(path)
    if p.endswith(".xz"):
        return lzma.open(p, mode, encoding="utf-8")
    if p.endswith(".gz"):
        return gzip.open(p, mode, encoding="utf-8")
    raw_mode = mode.replace("t", "")
    return open(p, raw_mode, encoding="utf-8", newline="" if "w" in raw_mode else None)


def read_fasta_records(path: str | Path) -> list[tuple[str, str]]:
    """Read ``(record_id, sequence_upper)`` pairs from a plain/``.gz``/``.xz`` FASTA."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"FASTA file not found: {p}")

    records: list[tuple[str, str]] = []
    cur_id: str | None = None
    buf: list[str] = []
    with _open_text_auto(p, "rt") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(buf).upper()))
                cur_id = line[1:].strip().split()[0]
                buf = []
            elif cur_id is not None:
                buf.append(line)
        if cur_id is not None:
            records.append((cur_id, "".join(buf).upper()))
    return records


def _screen_pool(
    records: list[tuple[str, str]],
    source_label: str,
    ref_len: int | None,
    qc_mode: str,
    max_ambiguous: float,
    require_aligned_length: bool,
) -> tuple[list[tuple[str, str]], list[dict[str, str]]]:
    """Validate sequence lengths and run tool-free ambiguity/terminal QC."""
    if not records:
        raise ValueError(f"No FASTA records found in {source_label}")

    rec_dict: dict[str, str] = {}
    dedup_records: list[tuple[str, str]] = []
    for idx, (rid, seq) in enumerate(records, start=1):
        if not seq:
            raise ValueError(f"Empty sequence for record {rid!r} in {source_label}")
        if require_aligned_length and ref_len is not None and len(seq) != ref_len:
            raise ValueError(
                f"Seed record {rid!r} in {source_label} has length {len(seq):,} nt, "
                f"which disagrees with reference FASTA length ({ref_len:,} nt). "
                "Pre-align donor seed sequences to genetic_painter.reference_fasta "
                "(or set seeds.require_aligned_length: false)."
            )
        uid = rid if rid not in rec_dict else f"{rid}__dup{idx}"
        rec_dict[uid] = seq
        dedup_records.append((uid, seq))

    if require_aligned_length and ref_len is None:
        lengths = {len(seq) for _, seq in dedup_records}
        if len(lengths) > 1:
            raise ValueError(
                f"Donor seed sequences in {source_label} have inconsistent lengths "
                f"({sorted(lengths)}); supply pre-aligned sequences or set "
                "seeds.require_aligned_length: false."
            )

    rejects: dict[str, str] = {}
    if qc_mode != "off":
        rejects = qc.basic_failures(rec_dict, max_ambiguous=max_ambiguous)

    kept: list[tuple[str, str]] = []
    qc_rows: list[dict[str, str]] = []
    for attempt, (uid, seq) in enumerate(dedup_records, start=1):
        reason = rejects.get(uid, "")
        verdict = "rejected" if reason else "accepted"
        qc_rows.append(
            {
                "cluster_id": source_label,
                "attempt": str(attempt),
                "strain": uid,
                "verdict": verdict,
                "reason": reason,
                "intro_date": "",
                "order": str(attempt),
            }
        )
        if not reason:
            kept.append((uid, seq))

    if not kept:
        sample_reasons = "; ".join(f"{k}: {v}" for k, v in list(rejects.items())[:3])
        raise ValueError(
            f"All {len(dedup_records)} candidate seed(s) in {source_label} failed "
            f"basic QC ({sample_reasons}). Relax seeds.max_ambiguous or set seeds.qc: off."
        )
    return kept, qc_rows


def _read_chain_root_sources(chains_csv: str | Path | None) -> dict[str, str]:
    """Map ``alias_pid -> root_source`` from ESCAPE's ``<log>.chains.csv`` sidecar."""
    out: dict[str, str] = {}
    if not chains_csv or not Path(chains_csv).exists():
        return out
    with _open_text_auto(chains_csv, "rt") as fh:
        first = fh.readline()
        if not first:
            return out
        dl = "\t" if first.count("\t") > first.count(",") else ","
        cols = [c.strip() for c in next(csv.reader([first], delimiter=dl))]
        c_idx = {c: i for i, c in enumerate(cols)}
        ia = c_idx.get("alias_pid")
        ir = c_idx.get("root_source", c_idx.get("variant"))
        if ia is None or ir is None:
            return out
        for row in csv.reader(fh, delimiter=dl):
            if len(row) > max(ia, ir):
                al = row[ia].strip()
                rs = row[ir].strip()
                if al and rs and al not in out:
                    out[al] = rs
    return out


def _load_donor_lineages(donor_lineages: Mapping[str, str] | str | Path | None) -> dict[str, str]:
    """Load optional ``donor_strain -> lineage/variant`` mapping from a dict or CSV/TSV."""
    if not donor_lineages:
        return {}
    if isinstance(donor_lineages, Mapping):
        return {str(k).strip(): str(v).strip() for k, v in donor_lineages.items() if str(k).strip() and str(v).strip()}
    p = Path(donor_lineages)
    if not p.is_file():
        raise FileNotFoundError(f"Donor lineage mapping file not found: {p}")
    out: dict[str, str] = {}
    with _open_text_auto(p, "rt") as fh:
        first = fh.readline()
        if not first:
            return out
        dl = "\t" if first.count("\t") > first.count(",") else ","
        cols = [c.strip() for c in next(csv.reader([first], delimiter=dl))]
        c_idx = {c.lower(): i for i, c in enumerate(cols)}
        i_id = next((c_idx[k] for k in ("strain", "id", "seq_id", "donor_strain", "name") if k in c_idx), 0)
        i_var = next(
            (c_idx[k] for k in ("sublineage", "variant", "lineage", "pango", "pangolineage", "clade", "genoflu") if k in c_idx),
            1 if len(cols) > 1 else None,
        )
        if i_var is None:
            return out
        for row in csv.reader(fh, delimiter=dl):
            if len(row) > max(i_id, i_var):
                sid = row[i_id].strip()
                var = row[i_var].strip()
                if sid and var:
                    out[sid] = var
    return out


def _minmax_norm(vals) -> "list[float]":
    if not vals:
        return []
    lo = float(min(vals))
    hi = float(max(vals))
    span = hi - lo
    if span <= 0.0:
        return [0.0 for _ in vals]
    return [(float(v) - lo) / span for v in vals]


def _bipartite_match_schedule_slots(
    intros: list[dict[str, object]],
    schedule_csv: str | Path,
    time_weight: float = 0.7,
    max_time_penalty_days: float = 90.0,
) -> list[tuple[str, int]]:
    """Match ABM root introductions ``(tick, chain_size)`` against an unrolled
    ``tick,date,variant,clusters,sample_count`` schedule via bipartite assignment.

    Returns ``[(matched_variant, matched_sample_count), ...]`` aligned 1-to-1
    with ``intros``. When ``len(intros) > len(slots)``, surplus introductions
    fall back to their lowest-cost schedule slot rather than being dropped.
    """
    import numpy as np
    from scipy.optimize import linear_sum_assignment

    slots: list[tuple[int, str, float]] = []
    with _open_text_auto(schedule_csv, "rt") as fh:
        reader = csv.DictReader(fh)
        req = {"tick", "variant", "clusters", "sample_count"}
        if not reader.fieldnames or not req.issubset({c.strip() for c in reader.fieldnames}):
            raise ValueError(
                f"Schedule {schedule_csv} must have columns tick, variant, clusters, sample_count; "
                f"found {reader.fieldnames}"
            )
        for row in reader:
            n_c = int(float(row["clusters"] or 0))
            if n_c <= 0:
                continue
            t_slot = int(float(row["tick"]))
            v_slot = str(row["variant"]).strip()
            sc_avg = float(row["sample_count"] or 0) / n_c
            for _ in range(n_c):
                slots.append((t_slot, v_slot, sc_avg))

    if not slots or not intros:
        return [("", 1) for _ in intros]

    sim_ticks = np.array([float(x["tick"]) for x in intros], dtype=float)[:, np.newaxis]
    sim_sizes = np.array(_minmax_norm([int(x.get("chain_size", 1) or 1) for x in intros]), dtype=float)[:, np.newaxis]

    slot_ticks = np.array([float(s[0]) for s in slots], dtype=float)[np.newaxis, :]
    slot_sizes = np.array(_minmax_norm([s[2] for s in slots]), dtype=float)[np.newaxis, :]

    time_diffs = np.abs(sim_ticks - slot_ticks)
    size_costs = np.abs(sim_sizes - slot_sizes)
    cost = (time_weight * (time_diffs / float(max_time_penalty_days))) + ((1.0 - time_weight) * size_costs)
    cost = np.where(time_diffs > max_time_penalty_days, cost + 1000.0, cost)

    row_ind, col_ind = linear_sum_assignment(cost)
    assigned: dict[int, tuple[str, int]] = {}
    for r_i, c_j in zip(row_ind.tolist(), col_ind.tolist()):
        assigned[r_i] = (slots[c_j][1], max(1, int(round(slots[c_j][2]))))

    # Fallback if more ABM introductions occurred than scheduled slots
    for r_i in range(len(intros)):
        if r_i not in assigned:
            best_j = int(np.argmin(cost[r_i]))
            assigned[r_i] = (slots[best_j][1], max(1, int(round(slots[best_j][2]))))

    return [assigned[i] for i in range(len(intros))]


def read_abm_root_introductions(
    graph_csv: str | Path,
    painted_prefix: str = "E2",
    start_tick: int = 0,
    num_ticks: int | None = None,
    chains_csv: str | Path | None = None,
) -> list[dict[str, object]]:
    """Extract ABM root introductions (``contact_pid == -1``) in stable tick order,
    along with each root chain's realized descendant ``chain_size``.

    Mirrors ``genetic_painter.py``'s exact filter and stable tick sort so
    positional seed record ``i`` lands on introduction ``i``.
    """
    p = Path(graph_csv)
    if not p.exists():
        raise FileNotFoundError(f"ABM transmission log not found: {p}")

    alias_to_source = _read_chain_root_sources(chains_csv)
    exposures: list[tuple[int, int, str, str]] = []
    # (tick, order_idx, pid_str, contact_str)

    with _open_text_auto(p, "rt") as fh:
        first = fh.readline()
        if not first:
            return []
        dl = "\t" if first.count("\t") > first.count(",") else ","
        cols = [c.strip().lstrip("#").strip() for c in next(csv.reader([first], delimiter=dl))]
        c_idx = {c: i for i, c in enumerate(cols)}
        i_tick = c_idx.get("tick")
        i_pid = c_idx.get("pid")
        i_exit = c_idx.get("exit_state")
        i_con = c_idx.get("contact_pid")
        if None in (i_tick, i_pid, i_exit, i_con):
            raise ValueError(
                f"ABM transmission log {p} must have tick, pid, exit_state, contact_pid; "
                f"found {cols}"
            )

        order_i = 0
        for row in csv.reader(fh, delimiter=dl):
            if len(row) <= max(i_tick, i_pid, i_exit, i_con):
                continue
            if row[0].strip().startswith("#"):
                continue
            ex = row[i_exit].strip()
            if painted_prefix and not ex.startswith(painted_prefix):
                continue
            try:
                t_val = int(float(row[i_tick].strip()))
                pid_clean = str(int(float(row[i_pid].strip())))
            except ValueError:
                continue
            con_raw = row[i_con].strip()
            if con_raw in ("-1", "-1.0", ""):
                con_clean = "-1"
            else:
                try:
                    con_clean = str(int(float(con_raw)))
                except ValueError:
                    con_clean = "-1"
            exposures.append((t_val, order_i, pid_clean, con_clean))
            order_i += 1

    exposures.sort(key=lambda item: (item[0], item[1]))

    end_tick: int | None = None
    if num_ticks is not None and exposures:
        min_t = min(t for t, _, _, _ in exposures if t >= start_tick) if any(t >= start_tick for t, _, _, _ in exposures) else exposures[0][0]
        eff_start = max(min_t, int(start_tick))
        end_tick = eff_start + int(num_ticks) - 1

    active_root: dict[str, str] = {}
    chain_sizes: Counter[str] = Counter()
    intros: list[tuple[int, int, str, str, str]] = []

    for t_val, ord_i, pid_s, con_s in exposures:
        in_window = (t_val >= int(start_tick)) and (end_tick is None or t_val <= end_tick)
        if con_s == "-1":
            al = f"{pid_s}.{t_val}"
            rsrc = alias_to_source.get(al, "")
            intros.append((t_val, ord_i, pid_s, al, rsrc))
            active_root[pid_s] = al
            if in_window or chain_sizes[al] == 0:
                chain_sizes[al] = max(1, chain_sizes[al] + (1 if in_window else 0))
        else:
            r_al = active_root.get(con_s)
            if r_al is not None:
                active_root[pid_s] = r_al
                if in_window:
                    chain_sizes[r_al] += 1

    return [
        {
            "tick": t,
            "pid": pid_s,
            "alias_pid": al,
            "root_source": rs,
            "chain_size": int(chain_sizes.get(al, 1) or 1),
        }
        for t, _, pid_s, al, rs in intros
    ]


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with _open_text_auto(path, "wt") as fh:
        for rid, seq in records:
            fh.write(f">{rid}\n")
            for k in range(0, len(seq), 80):
                fh.write(seq[k : k + 80] + "\n")


def _default_manifest_path(out_fasta: Path) -> Path | None:
    """Derive ``*_seed_manifest.csv`` beside ``*_seed_sequences.fasta[.gz/.xz]``."""
    import re

    stem = re.sub(r"\.(gz|xz)$", "", str(out_fasta))
    cand = stem.replace("_seed_sequences.fasta", "_seed_manifest.csv")
    return Path(cand) if cand != stem else None


def prepare_local_seeds(
    out_fasta: str | Path,
    source_fasta: str | Path | None = None,
    source_fasta_by_root_source: Mapping[str, str | Path] | None = None,
    reference_fasta: str | Path | None = None,
    graph_csv: str | Path | None = None,
    chains_csv: str | Path | None = None,
    painted_prefix: str = "E2",
    sampling: str = "cycle",
    seed: int = 42,
    qc_mode: str = "basic",
    max_ambiguous: float = qc.MAX_AMBIGUOUS,
    require_aligned_length: bool = True,
    start_date: str | None = None,
    start_tick: int = 0,
    num_ticks: int | None = None,
    input_schedule: str | Path | None = None,
    donor_lineages: Mapping[str, str] | str | Path | None = None,
    out_manifest: str | Path | bool | None = None,
    out_schedule: str | Path | None = None,
    out_qc_report: str | Path | None = None,
    default_variant: str = "local_seed",
    num_seeds: int | None = None,
) -> dict[str, object]:
    """Validate local donor FASTA(s) and stage ``out_fasta`` for ``genetic_painter``."""
    sampling_norm = str(sampling or "cycle").strip().lower()
    if sampling_norm not in VALID_SAMPLING_MODES:
        raise ValueError(
            f"seeds.sampling is {sampling!r}; expected one of {VALID_SAMPLING_MODES}"
        )
    qc_norm = str(qc_mode or "basic").strip().lower()
    if qc_norm == "nextclade":
        # In local_fasta mode, Nextclade's SARS-CoV-2 dataset does not apply; degrade
        # cleanly to tool-free basic screening.
        qc_norm = "basic"

    out_path = Path(out_fasta)
    ref_len: int | None = None
    if reference_fasta and Path(reference_fasta).exists():
        ref_recs = read_fasta_records(reference_fasta)
        if ref_recs:
            ref_len = len(ref_recs[0][1])

    lineage_map = _load_donor_lineages(donor_lineages)
    pools: dict[str, list[tuple[str, str]]] = {}
    all_qc_rows: list[dict[str, str]] = []

    if source_fasta_by_root_source:
        for rsrc, fpath in source_fasta_by_root_source.items():
            raw_recs = read_fasta_records(fpath)
            kept, qrows = _screen_pool(
                raw_recs,
                source_label=f"{rsrc}:{Path(fpath).name}",
                ref_len=ref_len,
                qc_mode=qc_norm,
                max_ambiguous=max_ambiguous,
                require_aligned_length=require_aligned_length,
            )
            pools[str(rsrc).strip()] = kept
            all_qc_rows.extend(qrows)

    effective_source = source_fasta
    if not effective_source and not pools and out_path.exists():
        effective_source = out_path

    if not effective_source and not pools:
        raise ValueError(
            "seeds.mode is 'local_fasta', but neither seeds.source_fasta nor "
            "seeds.source_fasta_by_root_source is configured (and genetic_painter.seed_fasta "
            f"{out_path} does not already exist)."
        )

    if effective_source:
        raw_default = read_fasta_records(effective_source)
        kept_default, qrows_default = _screen_pool(
            raw_default,
            source_label=Path(effective_source).name,
            ref_len=ref_len,
            qc_mode=qc_norm,
            max_ambiguous=max_ambiguous,
            require_aligned_length=require_aligned_length,
        )
        pools["__default__"] = kept_default
        all_qc_rows.extend(qrows_default)
        # Partition default pool by donor_lineages too so schedule-matched variants
        # draw sequences carrying that actual lineage!
        if lineage_map:
            for did, dseq in kept_default:
                base_id = did.split("__dup", 1)[0]
                lin = lineage_map.get(did) or lineage_map.get(base_id)
                if lin and lin not in (source_fasta_by_root_source or {}):
                    pools.setdefault(lin, []).append((did, dseq))
    elif "__default__" not in pools:
        # Combined fallback pool across all named root_source FASTAs
        combined: list[tuple[str, str]] = []
        for k in sorted(pools):
            combined.extend(pools[k])
        pools["__default__"] = combined

    if out_qc_report and all_qc_rows:
        qc.write_report(Path(out_qc_report), all_qc_rows)

    intros: list[dict[str, object]] = []
    if graph_csv and Path(graph_csv).exists():
        auto_chains = chains_csv
        if not auto_chains:
            base = str(graph_csv)
            for suf in (".csv.gz", ".csv.xz", ".csv"):
                if base.endswith(suf):
                    cand = Path(base[: -len(suf)] + ".chains.csv")
                    if cand.exists():
                        auto_chains = cand
                    break
        intros = read_abm_root_introductions(
            graph_csv,
            painted_prefix=painted_prefix,
            start_tick=start_tick,
            num_ticks=num_ticks,
            chains_csv=auto_chains,
        )

    schedule_matches: list[tuple[str, int]] | None = None
    if input_schedule and intros:
        schedule_matches = _bipartite_match_schedule_slots(intros, input_schedule)

    rng = random.Random(seed)
    pool_counters: Counter[str] = Counter()
    emitted: list[tuple[str, str]] = []
    schedule_counts: Counter[tuple[int, str]] = Counter()
    schedule_samples: Counter[tuple[int, str]] = Counter()
    manifest_rows: list[dict[str, object]] = []
    base_dt = _dt.date.fromisoformat(str(start_date)[:10]) if start_date else _dt.date(2021, 1, 1)

    if intros:
        for idx_i, intro in enumerate(intros, start=1):
            matched_var, matched_sc = (
                schedule_matches[idx_i - 1]
                if schedule_matches is not None
                else ("", int(intro.get("chain_size", 1) or 1))
            )
            rsrc = matched_var or str(intro.get("root_source") or "").strip()
            pool_key = rsrc if (rsrc and rsrc in pools) else "__default__"
            pool_list = pools[pool_key]
            if sampling_norm == "random":
                donor_id, donor_seq = rng.choice(pool_list)
            else:
                pos = pool_counters[pool_key] % len(pool_list)
                pool_counters[pool_key] += 1
                donor_id, donor_seq = pool_list[pos]
            t_val = int(intro["tick"])
            rec_id = f"{donor_id}__intro{idx_i}_t{t_val}"
            emitted.append((rec_id, donor_seq))

            base_donor = donor_id.split("__dup", 1)[0]
            donor_lin = lineage_map.get(donor_id) or lineage_map.get(base_donor) or ""
            var_label = (
                matched_var
                or donor_lin
                or rsrc
                or (base_donor if len(pool_list) <= 32 else default_variant)
            )
            c_size = int(matched_sc if schedule_matches is not None else (intro.get("chain_size", 1) or 1))
            schedule_counts[(t_val, var_label)] += 1
            schedule_samples[(t_val, var_label)] += max(1, c_size)
            d_iso = (base_dt + _dt.timedelta(days=(t_val - int(start_tick)))).isoformat()
            manifest_rows.append(
                {
                    "order": idx_i - 1,
                    "strain": rec_id,
                    "donor_strain": base_donor,
                    "alias_pid": str(intro["alias_pid"]),
                    "cluster_id": f"local_{idx_i}",
                    "sublineage": var_label,
                    "sample_count": max(1, c_size),
                    "surrogate_of": "",
                    "intro_date": d_iso,
                    "tick": t_val,
                }
            )
    else:
        base_pool = pools["__default__"]
        target_n = int(num_seeds) if (num_seeds is not None and int(num_seeds) > 0) else len(base_pool)
        for idx_i in range(target_n):
            if sampling_norm == "random":
                donor_id, donor_seq = rng.choice(base_pool)
            else:
                donor_id, donor_seq = base_pool[idx_i % len(base_pool)]
            rec_id = donor_id if target_n <= len(base_pool) else f"{donor_id}__seed{idx_i + 1}"
            emitted.append((rec_id, donor_seq))
            base_donor = donor_id.split("__dup", 1)[0]
            donor_lin = lineage_map.get(donor_id) or lineage_map.get(base_donor) or ""
            var_label = donor_lin or (base_donor if len(base_pool) <= 32 else default_variant)
            manifest_rows.append(
                {
                    "order": idx_i,
                    "strain": rec_id,
                    "donor_strain": base_donor,
                    "alias_pid": "",
                    "cluster_id": f"local_{idx_i + 1}",
                    "sublineage": var_label,
                    "sample_count": 1,
                    "surrogate_of": "",
                    "intro_date": base_dt.isoformat(),
                    "tick": int(start_tick),
                }
            )

    _write_fasta(out_path, emitted)

    manifest_path: Path | None = None
    if out_manifest is not False:
        if isinstance(out_manifest, (str, Path)) and str(out_manifest).strip():
            manifest_path = Path(out_manifest)
        elif out_manifest is None or out_manifest is True:
            manifest_path = _default_manifest_path(out_path)
    if manifest_path is not None and manifest_rows:
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "order",
            "strain",
            "donor_strain",
            "alias_pid",
            "cluster_id",
            "sublineage",
            "sample_count",
            "surrogate_of",
            "intro_date",
            "tick",
        ]
        with open(manifest_path, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(manifest_rows)

    if out_schedule and schedule_counts:
        sched_path = Path(out_schedule)
        sched_path.parent.mkdir(parents=True, exist_ok=True)
        with open(sched_path, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["tick", "date", "variant", "clusters", "sample_count"])
            for (t_val, v_lbl), cnt in sorted(schedule_counts.items()):
                d_iso = (base_dt + _dt.timedelta(days=(t_val - int(start_tick)))).isoformat()
                w.writerow([t_val, d_iso, v_lbl, cnt, schedule_samples[(t_val, v_lbl)]])

    summary = {
        "mode": "local_fasta",
        "sampling": sampling_norm,
        "qc_mode": qc_norm,
        "reference_length": ref_len,
        "n_donor_pools": len(pools),
        "n_donors_accepted": sum(len(v) for k, v in pools.items() if k != "__default__")
        or len(pools["__default__"]),
        "n_abm_introductions": len(intros),
        "n_emitted_seeds": len(emitted),
        "schedule_paired": bool(schedule_matches is not None),
        "out_fasta": str(out_path),
        "out_manifest": str(manifest_path) if (manifest_path and manifest_rows) else None,
        "out_schedule": str(out_schedule) if (out_schedule and schedule_counts) else None,
    }
    print(
        f"[prep-seeds local_fasta] Screened {summary['n_donors_accepted']} donor genome(s) "
        f"(len={ref_len or len(emitted[0][1]):,} nt) -> wrote {len(emitted):,} seed record(s) "
        f"to {out_path}"
    )
    return summary
