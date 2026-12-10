"""Multi-file Nextstrain / Augur pathogen recipe loader, reference bundler,
and disease-agnostic ``generic_augur`` build runner.

Supports two Stage 04 backends from one unified ``cfg/nextstrain/<recipe>/``
(or ``nextstrain.recipe_dir``) directory convention:

1. ``workflow_repo`` (e.g. ``ncov``, or a user-landed ``nextstrain/avian-flu``
   recipe): stages all shared + recipe assets into ``<nextstrain.dir>/<stage_subdir>/_shared/``,
   renders the arm's ``config.yaml`` overlay, and delegates execution to
   ``nextstrain build`` (or ``snakemake --use-conda``).
2. ``generic_augur`` (e.g. ``generic_augur`` or ``h5n1`` out-of-the-box):
   stages into ``<nextstrain.outdir>/_stage/`` with **no external repository
   clone required**, and runs a self-contained 5-step ``augur`` pipeline
   (``filter`` -> ``tree`` -> ``refine --timetree`` -> ``traits`` ->
   ``ancestral`` + ``export v2``) producing ``auspice.json`` plus the exact
   intermediates (``filtered.fasta``, ``metadata_adjusted.tsv``, ``tree_raw.nwk``,
   ``branch_lengths.json``, ``traits.json``) consumed by Stage 05 benchmarks.

Reference root handling follows a zero-breakage hybrid rule:
  * If the active recipe directory lands ``references_sequences.fasta`` and
    ``references_metadata.tsv`` (as ``ncov`` does), they are staged verbatim
    (or filtered to ``nextstrain.context_ids`` when configured), preserving
    workflow-specific metadata schemas while deriving/verifying ``reference_id.txt``.
  * Otherwise, a clean 1-record ``references_sequences.fasta``,
    ``references_metadata.tsv``, and ``reference_id.txt`` are synthesized
    automatically from ``genetic_painter.reference_fasta`` and
    ``genetic_painter.reference_location``.
"""

from __future__ import annotations

import csv
import gzip
import json
import lzma
import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import yaml

VALID_BACKENDS = ("workflow_repo", "generic_augur")
_CONTROL_FILES = frozenset(
    {
        "recipe.yaml",
        "base.yaml",
        "README.md",
        "references_sequences.fasta",
        "references_metadata.tsv",
        "reference_id.txt",
    }
)


@dataclass(frozen=True)
class PathogenRecipe:
    name: str
    recipe_dir: Path
    shared_dir: Path
    base_path: Path
    backend: str
    repo: str
    auspice_json_prefix: str
    default_virus: str
    root_id: str | None


@dataclass(frozen=True)
class StagedReferenceSummary:
    mode: str  # "recipe_library" | "recipe_library_filtered" | "synthesized"
    root_id: str
    context_ids: tuple[str, ...]
    sequences_path: Path
    metadata_path: Path
    include_path: Path


def _open_text_auto(path: str | Path):
    p = str(path)
    if p.endswith(".xz"):
        return lzma.open(p, "rt", encoding="utf-8", errors="replace")
    if p.endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8", errors="replace")


def read_fasta_records(path: str | Path) -> list[tuple[str, str]]:
    """Read ``(header_first_token, sequence)`` pairs from plain/.gz/.xz FASTA."""
    records: list[tuple[str, str]] = []
    cur_id: str | None = None
    chunks: list[str] = []
    with _open_text_auto(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(chunks)))
                cur_id = line[1:].strip().split(None, 1)[0]
                chunks = []
            else:
                chunks.append(line)
        if cur_id is not None:
            records.append((cur_id, "".join(chunks)))
    return records


def _expand_dict_str(s: str, root_cfg: dict, _depth: int = 0) -> str:
    import re

    if _depth > 10 or "{" not in s:
        return s

    def _sub(m):
        node = root_cfg
        for part in m.group(1).split("."):
            if not isinstance(node, dict) or part not in node:
                return m.group(0)
            node = node[part]
        return str(node) if not isinstance(node, (dict, list)) else m.group(0)

    out = re.sub(r"\{([a-zA-Z0-9_.]+)\}", _sub, s)
    return out if out == s else _expand_dict_str(out, root_cfg, _depth + 1)


def _cfg_get(cfg, dotted: str, default=None):
    """Look up ``dotted`` from either a :class:`phylogas.config.Config` or a raw ``dict``."""
    if cfg is None:
        return default
    if not isinstance(cfg, dict) and hasattr(cfg, "get"):
        try:
            return cfg.get(dotted, default=default)
        except TypeError:
            pass
    if isinstance(cfg, dict):
        node = cfg
        for part in dotted.split("."):
            if not isinstance(node, dict) or part not in node:
                return default
            node = node[part]
        if isinstance(node, str):
            return _expand_dict_str(node, cfg)
        return node
    return default


def resolve_pathogen_recipe(
    cfg,
    repo_root: Path,
    *,
    recipe_override: str | None = None,
    recipe_dir_override: str | Path | None = None,
    backend_override: str | None = None,
    base_override: str | Path | None = None,
) -> PathogenRecipe:
    """Resolve the active multi-file pathogen recipe directory and manifest."""
    ns_root = repo_root / "cfg" / "nextstrain"
    shared_dir = ns_root / "_shared"

    raw_dir = recipe_dir_override or _cfg_get(cfg, "nextstrain.recipe_dir", "")
    raw_name = (
        recipe_override
        or _cfg_get(cfg, "nextstrain.recipe", "ncov")
        or "ncov"
    )
    recipe_name = str(raw_name).strip()

    if raw_dir and str(raw_dir).strip():
        recipe_dir = Path(str(raw_dir).strip()).expanduser()
        if not recipe_dir.is_dir():
            raise FileNotFoundError(
                f"nextstrain.recipe_dir does not exist or is not a directory: {recipe_dir}"
            )
        if not recipe_override:
            recipe_name = recipe_dir.name
    else:
        recipe_dir = ns_root / recipe_name
        if not recipe_dir.is_dir():
            avail = sorted(
                p.name
                for p in ns_root.iterdir()
                if p.is_dir() and not p.name.startswith("_")
            ) if ns_root.is_dir() else []
            raise FileNotFoundError(
                f"Unknown nextstrain.recipe {recipe_name!r} (looked for {recipe_dir}). "
                f"Available bundled recipes: {', '.join(avail) or '(none)'}; "
                f"or set nextstrain.recipe_dir to a custom directory."
            )

    manifest_path = recipe_dir / "recipe.yaml"
    meta: dict = {}
    if manifest_path.is_file():
        meta = yaml.safe_load(manifest_path.read_text(encoding="utf-8")) or {}

    cfg_backend = _cfg_get(cfg, "nextstrain.backend", "")
    backend = str(
        backend_override or cfg_backend or meta.get("backend") or "workflow_repo"
    ).strip().lower()
    if backend not in VALID_BACKENDS:
        raise ValueError(
            f"nextstrain.backend must be one of {VALID_BACKENDS}, got {backend!r}"
        )

    cfg_repo = _cfg_get(cfg, "nextstrain.repo", "")
    repo = str(
        cfg_repo or meta.get("repo") or "https://github.com/nextstrain/ncov.git"
    ).strip()

    cfg_prefix = _cfg_get(cfg, "nextstrain.auspice_json_prefix", "")
    auspice_prefix = str(
        cfg_prefix or meta.get("auspice_json_prefix") or "ncov"
    ).strip()

    default_virus = str(meta.get("default_virus") or "ncov").strip()

    cfg_root = _cfg_get(cfg, "nextstrain.root_id", "")
    root_id = str(cfg_root or meta.get("root_id") or "").strip() or None

    if base_override:
        base_path = Path(base_override).expanduser()
    else:
        base_rel = str(meta.get("base_config") or "base.yaml").strip()
        base_path = recipe_dir / base_rel
    if not base_path.is_file():
        raise FileNotFoundError(f"Base config not found for recipe {recipe_name!r}: {base_path}")

    return PathogenRecipe(
        name=recipe_name,
        recipe_dir=recipe_dir,
        shared_dir=shared_dir,
        base_path=base_path,
        backend=backend,
        repo=repo,
        auspice_json_prefix=auspice_prefix,
        default_virus=default_virus,
        root_id=root_id,
    )


def recipe_context_ids(
    repo_root: Path,
    cfg=None,
    explicit: list[str] | set[str] | None = None,
) -> set[str]:
    """Return all exempt reference/context strain IDs for ``check-join`` and ``clock``."""
    if explicit:
        return {str(i).strip() for i in explicit if str(i).strip()}

    out: set[str] = set()

    # 1. Explicit nextstrain.context_ids in project config
    if cfg is not None:
        raw_ctx = _cfg_get(cfg, "nextstrain.context_ids", None)
        if isinstance(raw_ctx, (list, tuple, set)):
            for item in raw_ctx:
                if item and str(item).strip():
                    out.add(str(item).strip())
        raw_root = _cfg_get(cfg, "nextstrain.root_id", None)
        if raw_root and str(raw_root).strip():
            out.add(str(raw_root).strip())

    # 2. Active recipe's reference_id.txt (falling back to ncov/reference_id.txt)
    cand_files: list[Path] = []
    if cfg is not None:
        try:
            rec = resolve_pathogen_recipe(cfg, repo_root)
            cand_files.append(rec.recipe_dir / "reference_id.txt")
            if rec.root_id:
                out.add(rec.root_id)
        except (FileNotFoundError, ValueError):
            pass
    cand_files.append(repo_root / "cfg" / "nextstrain" / "ncov" / "reference_id.txt")
    cand_files.append(repo_root / "cfg" / "nextstrain" / "reference_id.txt")

    for f in cand_files:
        if f.is_file():
            for line in f.read_text(encoding="utf-8").splitlines():
                s = line.strip()
                if s and not s.startswith("#"):
                    out.add(s)
            break

    # 3. First header ID of genetic_painter.reference_fasta when present on disk
    if cfg is not None:
        ref_path = _cfg_get(cfg, "genetic_painter.reference_fasta", None)
        if ref_path and Path(str(ref_path)).is_file():
            try:
                recs = read_fasta_records(ref_path)
                if recs:
                    out.add(recs[0][0])
            except OSError:
                pass

    return out


def stage_recipe_assets_and_references(
    recipe: PathogenRecipe,
    base_cfg: dict,
    dest_shared_dir: Path,
    stage_fn: Callable[[Path, Path], str],
    *,
    cfg=None,
    reference_fasta: str | Path | None = None,
    reference_location: dict | str | None = None,
    virus: str | None = None,
    context_ids: list[str] | None = None,
) -> StagedReferenceSummary:
    """Stage all shared + recipe assets and stage or synthesize the reference bundle."""
    dest_shared_dir.mkdir(parents=True, exist_ok=True)

    # 1. Stage shared assets (e.g. US county custom_lat_longs.tsv)
    if recipe.shared_dir.is_dir():
        for src in sorted(recipe.shared_dir.iterdir()):
            if src.is_file() and not src.name.startswith("."):
                stage_fn(src, dest_shared_dir / src.name)

    # 2. Stage every non-control asset landed in the recipe folder (overriding _shared if named identically)
    for src in sorted(recipe.recipe_dir.iterdir()):
        if (
            src.is_file()
            and not src.name.startswith(".")
            and src.name not in _CONTROL_FILES
            and src.name != recipe.base_path.name
        ):
            stage_fn(src, dest_shared_dir / src.name)

    # 3. Resolve reference root & context bundle (recipe-first, synthesize-fallback)
    rec_seq = recipe.recipe_dir / "references_sequences.fasta"
    rec_meta = recipe.recipe_dir / "references_metadata.tsv"
    rec_inc = recipe.recipe_dir / "reference_id.txt"

    dest_seq = dest_shared_dir / "references_sequences.fasta"
    dest_meta = dest_shared_dir / "references_metadata.tsv"
    dest_inc = dest_shared_dir / "reference_id.txt"

    cfg_ctx = context_ids
    if cfg_ctx is None and cfg is not None:
        raw_c = _cfg_get(cfg, "nextstrain.context_ids", None)
        if isinstance(raw_c, (list, tuple)) and raw_c:
            cfg_ctx = [str(x).strip() for x in raw_c if str(x).strip()]

    base_root = (
        (base_cfg.get("refine") or {}).get("root")
        if isinstance(base_cfg.get("refine"), dict)
        else None
    )

    if rec_seq.is_file() and rec_meta.is_file():
        lib_records = read_fasta_records(rec_seq)
        if not lib_records:
            raise ValueError(f"Recipe reference FASTA is empty: {rec_seq}")
        lib_map = dict(lib_records)

        if cfg_ctx:
            missing_ids = [cid for cid in cfg_ctx if cid not in lib_map]
            if missing_ids:
                raise ValueError(
                    f"nextstrain.context_ids names strain(s) absent from {rec_seq}: {missing_ids}"
                )
            wanted = list(dict.fromkeys(cfg_ctx))
            with open(dest_seq, "w", encoding="utf-8") as out_fa:
                for cid in wanted:
                    out_fa.write(f">{cid}\n{lib_map[cid]}\n")

            with open(rec_meta, "r", encoding="utf-8", newline="") as in_tsv:
                reader = csv.DictReader(in_tsv, delimiter="\t")
                if not reader.fieldnames or "strain" not in reader.fieldnames:
                    raise ValueError(f"{rec_meta} has no 'strain' column")
                rows_by_id = {row["strain"].strip(): row for row in reader if row.get("strain")}
                missing_meta = [cid for cid in wanted if cid not in rows_by_id]
                if missing_meta:
                    raise ValueError(
                        f"nextstrain.context_ids names strain(s) absent from {rec_meta}: {missing_meta}"
                    )
                with open(dest_meta, "w", encoding="utf-8", newline="") as out_tsv:
                    writer = csv.DictWriter(
                        out_tsv, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n"
                    )
                    writer.writeheader()
                    for cid in wanted:
                        writer.writerow(rows_by_id[cid])
            staged_ids = tuple(wanted)
            mode = "recipe_library_filtered"
        else:
            stage_fn(rec_seq, dest_seq)
            stage_fn(rec_meta, dest_meta)
            staged_ids = tuple(rid for rid, _ in lib_records)
            mode = "recipe_library"

        root_id = str(recipe.root_id or base_root or staged_ids[0]).strip()
        if root_id not in staged_ids:
            raise ValueError(
                f"Root strain {root_id!r} is not present in staged references_sequences.fasta "
                f"({list(staged_ids)})."
            )

        if mode == "recipe_library" and rec_inc.is_file():
            inc_ids = [
                ln.strip()
                for ln in rec_inc.read_text(encoding="utf-8").splitlines()
                if ln.strip() and not ln.strip().startswith("#")
            ]
            if tuple(inc_ids) == staged_ids:
                stage_fn(rec_inc, dest_inc)
            else:
                dest_inc.write_text(
                    "# Generated by phylogas nextstrain-config to match staged references_sequences.fasta\n"
                    + "\n".join(staged_ids)
                    + "\n",
                    encoding="utf-8",
                )
        else:
            dest_inc.write_text(
                "# Generated by phylogas nextstrain-config\n" + "\n".join(staged_ids) + "\n",
                encoding="utf-8",
            )

        return StagedReferenceSummary(
            mode=mode,
            root_id=root_id,
            context_ids=staged_ids,
            sequences_path=dest_seq,
            metadata_path=dest_meta,
            include_path=dest_inc,
        )

    # Synthesize 1-record reference bundle from genetic_painter.reference_fasta + reference_location
    ref_fa = reference_fasta or _cfg_get(cfg, "genetic_painter.reference_fasta", None)
    if not ref_fa or not Path(str(ref_fa)).is_file():
        raise FileNotFoundError(
            f"Recipe {recipe.name!r} does not ship references_sequences.fasta / "
            f"references_metadata.tsv, and genetic_painter.reference_fasta was not found "
            f"at {ref_fa!r}. Either set genetic_painter.reference_fasta or land "
            f"references_sequences.fasta + references_metadata.tsv in {recipe.recipe_dir}."
        )
    recs = read_fasta_records(ref_fa)
    if not recs:
        raise ValueError(f"genetic_painter.reference_fasta contains no FASTA records: {ref_fa}")
    ref_id, ref_seq = recs[0]
    root_id = str(recipe.root_id or base_root or ref_id).strip()
    if root_id != ref_id:
        # Honour explicit root_id alias if overridden, otherwise ref_id
        ref_id = root_id

    loc = reference_location
    if loc is None and cfg is not None:
        loc = _cfg_get(cfg, "genetic_painter.reference_location", None)
    if isinstance(loc, str) and loc.strip():
        loc = json.loads(loc)
    if not isinstance(loc, dict):
        loc = {}

    ref_date = str(loc.get("date") or "2020-01-01").strip()
    ref_region = str(loc.get("region") or "Global").strip()
    ref_country = str(loc.get("country") or "Reference").strip()
    ref_division = str(loc.get("division") or "Reference").strip()
    # Leave county blank on synthesized outgroup references unless explicitly set
    # (matching Wuhan/Hu-1/2019 in ncov/references_metadata.tsv), so division names
    # like "Texas" do not pollute the county mugration alphabet or trigger missing
    # county lat/long warnings in `augur export v2`.
    ref_county = str(loc.get("county") or "").strip()
    eff_virus = str(
        virus
        or _cfg_get(cfg, "pathogen.virus", None)
        or recipe.default_virus
        or "ncov"
    ).strip()

    dest_seq.write_text(f">{ref_id}\n{ref_seq}\n", encoding="utf-8")
    with open(dest_meta, "w", encoding="utf-8", newline="") as out_tsv:
        writer = csv.DictWriter(
            out_tsv,
            fieldnames=[
                "strain",
                "virus",
                "date",
                "region",
                "country",
                "division",
                "county",
                "length",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerow(
            {
                "strain": ref_id,
                "virus": eff_virus,
                "date": ref_date,
                "region": ref_region,
                "country": ref_country,
                "division": ref_division,
                "county": ref_county,
                "length": len(ref_seq),
            }
        )
    dest_inc.write_text(
        f"# Auto-synthesized from {ref_fa}\n{ref_id}\n",
        encoding="utf-8",
    )

    return StagedReferenceSummary(
        mode="synthesized",
        root_id=ref_id,
        context_ids=(ref_id,),
        sequences_path=dest_seq,
        metadata_path=dest_meta,
        include_path=dest_inc,
    )


def _attach_variant_benchmark_from_csv(
    variants_csv: Path,
    meta_rows_by_id: dict[str, dict[str, str]],
    all_cols: list[str],
    target_ids: set[str],
) -> int:
    """Stream ``allevents_variants.csv(.xz)`` and attach ``variant_benchmark`` to
    matching rows in ``meta_rows_by_id`` without loading the full table into RAM.
    """
    if not target_ids or not variants_csv.is_file():
        return 0
    needed = {sid for sid in target_ids if sid in meta_rows_by_id and not meta_rows_by_id[sid].get("variant_benchmark")}
    if not needed:
        return 0

    matched = 0
    with _open_text_auto(variants_csv) as fh:
        first = fh.readline()
        if not first:
            return 0
        delim = "\t" if first.count("\t") >= first.count(",") else ","
        fh.seek(0)
        reader = csv.reader(fh, delimiter=delim)
        header = next(reader, None)
        if not header:
            return 0
        col_idx = {c.strip(): i for i, c in enumerate(header)}
        s_idx = col_idx.get("strain")
        v_idx = col_idx.get("variant_benchmark")
        c_idx = col_idx.get("component_id")
        if v_idx is None or (s_idx is None and c_idx is None):
            return 0

        comp_to_vb: dict[str, str] = {}
        max_idx = max(i for i in (s_idx, v_idx, c_idx) if i is not None)
        for row in reader:
            if len(row) <= max_idx:
                continue
            vb = row[v_idx].strip()
            if not vb:
                continue
            if c_idx is not None:
                cid = row[c_idx].strip()
                if cid and cid not in comp_to_vb:
                    comp_to_vb[cid] = vb
            if s_idx is not None:
                sid = row[s_idx].strip()
                if sid in needed:
                    meta_rows_by_id[sid]["variant_benchmark"] = vb
                    needed.remove(sid)
                    matched += 1
                    if not needed:
                        break

        # Fallback via component_id if any sampled rows matched by component rather than strain
        if needed and comp_to_vb:
            for sid in list(needed):
                cid = meta_rows_by_id[sid].get("component_id", "").strip()
                if cid and cid in comp_to_vb:
                    meta_rows_by_id[sid]["variant_benchmark"] = comp_to_vb[cid]
                    needed.remove(sid)
                    matched += 1

    if matched > 0 and "variant_benchmark" not in all_cols:
        all_cols.append("variant_benchmark")
    return matched


def _resolve_auspice_config_for_metadata(
    ac_path: Path,
    metadata_tsv: Path,
    trait_cols: list[str],
    work_dir: Path,
) -> Path:
    """Return ``ac_path`` unchanged if every requested coloring/filter is backed by
    non-empty metadata or Augur node data, else write a pruned copy into ``work_dir``
    so ``augur export v2`` does not emit missing-field warnings.
    """
    if not ac_path.is_file() or not metadata_tsv.is_file():
        return ac_path

    nonempty_cols: set[str] = set()
    with open(metadata_tsv, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            for k, v in row.items():
                if k and v and v.strip() and v.strip() != "?":
                    nonempty_cols.add(k.strip())

    available = nonempty_cols | set(trait_cols) | {"gt", "num_date"}
    raw = json.loads(ac_path.read_text(encoding="utf-8"))
    changed = False

    if isinstance(raw.get("colorings"), list):
        kept_colorings = [
            c for c in raw["colorings"]
            if not isinstance(c, dict) or str(c.get("key") or "") in available
        ]
        if len(kept_colorings) != len(raw["colorings"]):
            raw["colorings"] = kept_colorings
            changed = True

    if isinstance(raw.get("filters"), list):
        kept_filters = [f for f in raw["filters"] if str(f) in available]
        if len(kept_filters) != len(raw["filters"]):
            raw["filters"] = kept_filters
            changed = True

    disp = raw.get("display_defaults")
    if isinstance(disp, dict) and disp.get("color_by") and str(disp["color_by"]) not in available:
        disp["color_by"] = "county" if "county" in available else "num_date"
        changed = True

    if not changed:
        return ac_path

    resolved = work_dir / "auspice_config_resolved.json"
    resolved.write_text(json.dumps(raw, indent=2) + "\n", encoding="utf-8")
    return resolved


def _merge_inputs_for_generic_augur(
    stage_root_dir: Path,
    rendered_cfg: dict,
    build_name: str,
    work_dir: Path,
    *,
    variants_csv: Path | None = None,
) -> tuple[Path, Path, str, int]:
    """Combine staged reference + arm sequences and metadata into a clean TSV + FASTA
    for standalone ``augur`` execution, returning ``(filtered_fasta, metadata_tsv, root_id, ref_len)``.
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    inputs = rendered_cfg.get("inputs") or []
    if not inputs:
        raise ValueError("Rendered config contains no `inputs:` entries")

    # Collect sequences and metadata across inputs in order (reference first, focal arm second)
    seq_by_id: dict[str, str] = {}
    meta_rows_by_id: dict[str, dict[str, str]] = {}
    all_cols: list[str] = ["strain", "virus", "date", "region", "country", "division", "county"]
    ref_ids: list[str] = []
    ref_len = 0

    for idx, entry in enumerate(inputs):
        aln_path = stage_root_dir / str(entry["aligned"])
        meta_path = stage_root_dir / str(entry["metadata"])
        recs = read_fasta_records(aln_path)
        if idx == 0 and recs:
            ref_len = len(recs[0][1])
            ref_ids = [rid for rid, _ in recs]
        for rid, seq in recs:
            if rid not in seq_by_id:
                seq_by_id[rid] = seq

        with _open_text_auto(meta_path) as fh:
            first = fh.readline()
            if not first:
                continue
            delim = "\t" if first.count("\t") >= first.count(",") else ","
            fh.seek(0)
            reader = csv.DictReader(fh, delimiter=delim)
            for c in reader.fieldnames or []:
                c_clean = c.strip()
                if c_clean and c_clean not in all_cols:
                    all_cols.append(c_clean)
            for row in reader:
                sid = (row.get("strain") or "").strip()
                if sid and sid in seq_by_id and sid not in meta_rows_by_id:
                    meta_rows_by_id[sid] = {
                        k.strip(): (v or "").strip() for k, v in row.items() if k
                    }

    refine_cfg = rendered_cfg.get("refine") or {}
    root_id = str(refine_cfg.get("root") or (ref_ids[0] if ref_ids else "")).strip()
    if not root_id or root_id not in seq_by_id:
        raise ValueError(
            f"Root strain {root_id!r} not found among combined sequences ({len(seq_by_id)} total)."
        )

    # Apply length filter & optional max_sequences cap (for all_infections / country_17k)
    filt_cfg = rendered_cfg.get("filter") or {}
    min_len = filt_cfg.get("min_length")
    if min_len is None and ref_len > 0:
        frac = float(filt_cfg.get("min_length_fraction", 0.85) or 0.85)
        min_len = int(ref_len * frac)
    min_len = int(min_len or 1)

    build_spec = (rendered_cfg.get("builds") or {}).get(build_name) or {}
    scheme_name = str(build_spec.get("subsampling_scheme") or "")
    scheme_cfg = ((rendered_cfg.get("subsampling") or {}).get(scheme_name)) or {}
    max_focal: int | None = None
    for tier_cfg in scheme_cfg.values():
        if isinstance(tier_cfg, dict) and "country" in scheme_name and tier_cfg.get("max_sequences"):
            max_focal = int(tier_cfg["max_sequences"])

    force_keep = set(ref_ids) | {root_id}
    kept_ids: list[str] = []
    focal_kept = 0
    for sid, seq in seq_by_id.items():
        if sid not in force_keep:
            if len(seq) < min_len or sid not in meta_rows_by_id:
                continue
            if max_focal is not None and focal_kept >= max_focal:
                continue
            focal_kept += 1
        kept_ids.append(sid)

    if variants_csv is not None:
        focal_kept_set = {sid for sid in kept_ids if sid not in force_keep}
        _attach_variant_benchmark_from_csv(
            Path(variants_csv), meta_rows_by_id, all_cols, focal_kept_set
        )

    filtered_fa = work_dir / "filtered.fasta"
    adjusted_meta = work_dir / "metadata_adjusted.tsv"

    with open(filtered_fa, "w", encoding="utf-8") as out_fa:
        for sid in kept_ids:
            out_fa.write(f">{sid}\n{seq_by_id[sid]}\n")

    with open(adjusted_meta, "w", encoding="utf-8", newline="") as out_tsv:
        writer = csv.DictWriter(
            out_tsv,
            fieldnames=all_cols,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for sid in kept_ids:
            row = meta_rows_by_id.get(sid, {"strain": sid})
            writer.writerow({col: row.get(col, "") for col in all_cols})

    return filtered_fa, adjusted_meta, root_id, ref_len


def run_generic_augur_build(
    *,
    stage_root_dir: Path,
    arm_config_path: Path,
    out_auspice_path: Path,
    build_results_dir: Path | None = None,
    variants_csv: Path | None = None,
    threads: int = 4,
    augur_bin: str | None = None,
    dry_run: bool = False,
) -> int:
    """Execute the self-contained 5-step ``augur`` phylodynamic pipeline for one arm."""
    rendered_cfg = yaml.safe_load(arm_config_path.read_text(encoding="utf-8")) or {}
    builds = rendered_cfg.get("builds") or {}
    if not builds:
        raise ValueError(f"No `builds:` section in {arm_config_path}")
    build_name = next(iter(builds.keys()))

    work_dir = Path(build_results_dir) if build_results_dir else (stage_root_dir / "results" / build_name)
    exe = augur_bin or shutil.which("augur") or "augur"

    refine_cfg = rendered_cfg.get("refine") or {}
    tree_cfg = rendered_cfg.get("tree") or {}
    traits_cfg = ((rendered_cfg.get("traits") or {}).get("default")) or {}
    files_cfg = rendered_cfg.get("files") or {}

    trait_cols = [str(c) for c in (traits_cfg.get("columns") or ["county", "country", "region"])]
    bias_corr = traits_cfg.get("sampling_bias_correction", 2.5)

    filtered_fa = work_dir / "filtered.fasta"
    adjusted_meta = work_dir / "metadata_adjusted.tsv"
    tree_raw = work_dir / "tree_raw.nwk"
    tree_refined = work_dir / "tree.nwk"
    branch_lengths = work_dir / "branch_lengths.json"
    traits_json = work_dir / "traits.json"
    nt_muts = work_dir / "nt_muts.json"

    root_id = str(refine_cfg.get("root") or "ROOT")
    direct_cmd: list[str] | None = None
    direct_src = ""
    if augur_bin:
        direct_cmd = [str(augur_bin)]
        direct_src = "explicit"
    else:
        from . import nextstrain_runtime as _rt

        direct_cmd, direct_src = _rt.tool_command("augur", ncov_dir=stage_root_dir)

    if not dry_run:
        if direct_cmd is not None:
            exe_check = direct_cmd[0]
            if shutil.which(exe_check) is None and not Path(exe_check).is_file():
                raise FileNotFoundError(
                    f"augur executable not found ({exe_check!r}). Install augur in your environment "
                    f"or set `nextstrain.augur` in config.yaml."
                )
        elif shutil.which("nextstrain") is None:
            raise FileNotFoundError(
                "Neither `augur` nor `nextstrain` CLI was found on PATH (or under $NEXTSTRAIN_HOME). "
                "Install augur, configure the Nextstrain CLI runtime, or set `nextstrain.augur`."
            )
        filtered_fa, adjusted_meta, root_id, _ = _merge_inputs_for_generic_augur(
            stage_root_dir, rendered_cfg, build_name, work_dir, variants_csv=variants_csv
        )

    exe_label = direct_cmd[0] if direct_cmd else (augur_bin or "augur")

    cmds: list[list[str]] = [
        [
            exe,
            "tree",
            "--alignment",
            str(filtered_fa),
            "--method",
            str(tree_cfg.get("method") or "iqtree"),
            "--substitution-model",
            str(tree_cfg.get("substitution_model") or "GTR"),
            "--nthreads",
            str(max(1, int(threads))),
            "--output",
            str(tree_raw),
        ],
    ]

    refine_cmd = [
        exe,
        "refine",
        "--tree",
        str(tree_raw),
        "--alignment",
        str(filtered_fa),
        "--metadata",
        str(adjusted_meta),
        "--output-tree",
        str(tree_refined),
        "--output-node-data",
        str(branch_lengths),
        "--timetree",
        "--stochastic-resolve",
        "--root",
        root_id,
        "--coalescent",
        str(refine_cfg.get("coalescent") or "opt"),
        "--date-inference",
        str(refine_cfg.get("date_inference") or "marginal"),
        "--divergence-unit",
        str(refine_cfg.get("divergence_unit") or "mutations"),
        "--date-confidence",
        "--no-covariance",
    ]
    if refine_cfg.get("clock_rate") is not None:
        refine_cmd += ["--clock-rate", str(refine_cfg["clock_rate"])]
    if refine_cfg.get("clock_std_dev") is not None:
        refine_cmd += ["--clock-std-dev", str(refine_cfg["clock_std_dev"])]
    iqd = refine_cfg.get("clock_filter_iqd")
    if iqd:
        refine_cmd += ["--clock-filter-iqd", str(iqd)]
    cmds.append(refine_cmd)

    traits_cmd = [
        exe,
        "traits",
        "--tree",
        str(tree_refined),
        "--metadata",
        str(adjusted_meta),
        "--output-node-data",
        str(traits_json),
        "--columns",
        *trait_cols,
        "--confidence",
    ]
    if bias_corr is not None:
        traits_cmd += ["--sampling-bias-correction", str(bias_corr)]
    cmds.append(traits_cmd)

    cmds.append(
        [
            exe,
            "ancestral",
            "--tree",
            str(tree_refined),
            "--alignment",
            str(filtered_fa),
            "--output-node-data",
            str(nt_muts),
            "--inference",
            "joint",
        ]
    )

    export_cmd = [
        exe,
        "export",
        "v2",
        "--tree",
        str(tree_refined),
        "--metadata",
        str(adjusted_meta),
        "--node-data",
        str(branch_lengths),
        str(traits_json),
        str(nt_muts),
        "--output",
        str(out_auspice_path),
    ]
    auspice_cfg_rel = files_cfg.get("auspice_config")
    if auspice_cfg_rel:
        ac_path = stage_root_dir / str(auspice_cfg_rel)
        if not dry_run and ac_path.is_file():
            ac_path = _resolve_auspice_config_for_metadata(
                ac_path, adjusted_meta, trait_cols, work_dir
            )
        if dry_run or ac_path.is_file():
            export_cmd += ["--auspice-config", str(ac_path)]
    lat_longs_rel = files_cfg.get("lat_longs")
    if lat_longs_rel:
        ll_path = stage_root_dir / str(lat_longs_rel)
        if dry_run or ll_path.is_file():
            export_cmd += ["--lat-longs", str(ll_path)]
    cmds.append(export_cmd)

    if dry_run:
        for c in cmds:
            print("[dry-run] " + " ".join([exe_label, *c[1:]]))
        return 0

    out_auspice_path.parent.mkdir(parents=True, exist_ok=True)
    if direct_cmd is not None:
        run_env = dict(os.environ)
        if direct_src == "runtime":
            bin_dir = str(Path(direct_cmd[0]).parent)
            cur_p = run_env.get("PATH", "")
            run_env["PATH"] = f"{bin_dir}:{cur_p}" if cur_p else bin_dir
        for c in cmds:
            full_argv = [*direct_cmd, *c[1:]]
            print("+ " + " ".join(full_argv), flush=True)
            res = subprocess.run(full_argv, env=run_env)
            if res.returncode != 0:
                return res.returncode
        return 0

    # Container runtime fallback via `nextstrain shell <mount_root>` (Singularity / Docker)
    from . import nextstrain_runtime as _rt

    mount_root = Path(
        os.path.commonpath(
            [
                str(stage_root_dir.resolve()),
                str(work_dir.resolve()),
                str(out_auspice_path.resolve().parent),
            ]
        )
    )

    def _rel_if_under(arg: str) -> str:
        p = Path(arg)
        if p.is_absolute() or str(arg).startswith(str(stage_root_dir)) or str(arg).startswith(str(work_dir)) or str(arg) == str(out_auspice_path):
            try:
                return str(p.resolve().relative_to(mount_root))
            except ValueError:
                return arg
        return arg

    for c in cmds:
        rel_args = [_rel_if_under(a) for a in c[1:]]
        print(f"+ [nextstrain shell {mount_root}] augur " + " ".join(rel_args), flush=True)
        proc, _src = _rt.run("augur", rel_args, ncov_dir=mount_root, capture_output=False)
        if proc is None or proc.returncode != 0:
            return 1 if proc is None else proc.returncode
    return 0
