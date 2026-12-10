"""Reconstruct an exact concatenated (or single-segment) multi-sequence alignment,
ancestral reference FASTA, and host-stratified donor seed pools from a Nextstrain
Auspice v2 JSON carrying ``root_sequence.nuc`` and per-branch ``mutations.nuc``.

Verified against ``avian-flu_h5n1-cattle-outbreak_genome_2026_01_07.json.gz``
(13,590 nt concatenated 8-segment H5N1 genome across 5,229 tips), where Nextstrain's
``augur ancestral`` preserved original ``N`` and IUPAC ambiguity characters on
branches (0 ancestral-state mismatches across 2,402,635 branch mutations).
"""

from __future__ import annotations

import calendar
import csv
import datetime as _dt
import gzip
import json
import lzma
import math
import re
from collections import Counter
from pathlib import Path

ZOONOTIC_HOST_KEYWORDS = (
    "cattle",
    "bovine",
    "cow",
    "avian",
    "bird",
    "chicken",
    "turkey",
    "duck",
    "goose",
    "poultry",
    "galliformes",
    "waterfowl",
    "gull",
    "hawk",
    "owl",
    "eagle",
    "vulture",
    "dove",
    "pigeon",
    "pheasant",
    "quail",
    "swan",
    "magpie",
    "crow",
)

HUMAN_MAMMAL_HOST_KEYWORDS = (
    "human",
    "homo sapiens",
    "nonhuman mammal",
    "nonhuman-mammal",
    "feline",
    "cat",
    "fox",
    "skunk",
    "raccoon",
    "mouse",
    "alpaca",
    "goat",
    "swine",
    "pig",
    "dog",
    "canine",
    "seal",
    "opossum",
)


def _open_json_auto(path: str | Path):
    p = str(path)
    if p.endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8")
    if p.endswith(".xz"):
        return lzma.open(p, "rt", encoding="utf-8")
    return open(p, "r", encoding="utf-8")


_ZOONOTIC_RE = re.compile(
    r"\b(?:" + "|".join(re.escape(k) for k in ZOONOTIC_HOST_KEYWORDS) + r")\b",
    re.IGNORECASE,
)
_HUMAN_MAMMAL_RE = re.compile(
    r"\b(?:" + "|".join(re.escape(k) for k in HUMAN_MAMMAL_HOST_KEYWORDS) + r")\b",
    re.IGNORECASE,
)


def _classify_host_pool(host_raw: str | None) -> str:
    """Classify a tip's host string into ``'spill'`` (avian/livestock), ``'conf'``
    (human/mammalian), or ``'other'`` using whole-word token boundaries (so
    ``'cat'`` never matches ``'Cattle'`` and ``'pig'`` never matches ``'Pigeon'``).
    """
    h = str(host_raw or "").strip()
    if not h:
        return "other"
    if _HUMAN_MAMMAL_RE.search(h):
        return "conf"
    if _ZOONOTIC_RE.search(h):
        return "spill"
    return "other"


def _decimal_year_to_iso(num_date) -> str:
    """Convert a Nextstrain decimal ``num_date`` (e.g. ``2024.285``) to ``YYYY-MM-DD``."""
    if num_date is None or num_date == "":
        return ""
    try:
        dy = float(num_date)
    except (TypeError, ValueError):
        return ""
    if not math.isfinite(dy) or dy < 1900 or dy > 2200:
        return ""
    year = int(math.floor(dy))
    rem = max(0.0, dy - year)
    days_in_year = 366 if calendar.isleap(year) else 365
    day_offset = min(days_in_year - 1, int(round(rem * days_in_year)))
    return (_dt.date(year, 1, 1) + _dt.timedelta(days=day_offset)).isoformat()


def _parse_iso_date(raw: str | None) -> _dt.date | None:
    s = str(raw or "").strip()
    if not s or "XX" in s.upper():
        return None
    try:
        return _dt.date.fromisoformat(s[:10])
    except ValueError:
        return None


def extract_auspice_msa(
    auspice_json_path: str | Path,
    outdir: str | Path,
    *,
    prefix: str = "h5n1_concat",
    reference_id: str = "H5N1/cattle_outbreak_root/2024",
    max_ambiguous: float = 0.05,
    donor_min_date: str | None = None,
    donor_max_date: str | None = None,
    compress_msa: bool = True,
    force: bool = False,
) -> dict:
    """Rebuild aligned training MSA, ancestral reference FASTA, donor metadata TSV,
    and stratified donor seed pools from an Auspice v2 JSON with ``root_sequence.nuc``.

    Note: ``donor_min_date`` / ``donor_max_date`` (when given) restrict ONLY the
    emitted donor seed FASTAs; ``<prefix>_training_msa`` and ``<prefix>_donor_metadata.tsv``
    always retain the full QC-passing historical set so entropy training sees all
    polymorphic sites and ``phylogas prep-seeds`` can re-window dynamically via YAML.
    """
    min_dt = _parse_iso_date(donor_min_date)
    max_dt = _parse_iso_date(donor_max_date)
    if donor_min_date and min_dt is None:
        raise ValueError(f"Invalid donor_min_date {donor_min_date!r}; expected YYYY-MM-DD")
    if donor_max_date and max_dt is None:
        raise ValueError(f"Invalid donor_max_date {donor_max_date!r}; expected YYYY-MM-DD")
    if min_dt and max_dt and min_dt > max_dt:
        raise ValueError(
            f"donor_min_date ({donor_min_date}) is after donor_max_date ({donor_max_date})"
        )

    src = Path(auspice_json_path).expanduser()
    if not src.is_file():
        raise FileNotFoundError(f"Auspice JSON not found: {src}")

    out = Path(outdir).expanduser()
    out.mkdir(parents=True, exist_ok=True)

    ref_fasta = out / f"{prefix}_reference.fasta"
    msa_ext = ".fasta.xz" if compress_msa else ".fasta"
    msa_fasta = out / f"{prefix}_training_msa{msa_ext}"
    all_donors = out / f"{prefix}_all_donors.fasta"
    spill_donors = out / f"{prefix}_zoonotic_spill_donors.fasta"
    conf_donors = out / f"{prefix}_human_mammal_conf_donors.fasta"
    donor_meta_tsv = out / f"{prefix}_donor_metadata.tsv"
    manifest_json = out / f"{prefix}_manifest.json"

    req_min_str = min_dt.isoformat() if min_dt else ""
    req_max_str = max_dt.isoformat() if max_dt else ""

    expected_files = (
        ref_fasta,
        msa_fasta,
        all_donors,
        spill_donors,
        conf_donors,
        donor_meta_tsv,
        manifest_json,
    )
    if not force and all(f.is_file() and f.stat().st_size > 0 for f in expected_files):
        src_mtime = src.stat().st_mtime
        if all(f.stat().st_mtime >= src_mtime for f in expected_files):
            summary = json.loads(manifest_json.read_text(encoding="utf-8"))
            if (
                str(summary.get("donor_min_date") or "") == req_min_str
                and str(summary.get("donor_max_date") or "") == req_max_str
                and float(summary.get("max_ambiguous", max_ambiguous)) == float(max_ambiguous)
            ):
                summary["reused_existing"] = True
                return summary

    with _open_json_auto(src) as fh:
        aus = json.load(fh)

    root_seq_block = aus.get("root_sequence") or {}
    root_nuc = str(root_seq_block.get("nuc") or "").strip().upper()
    if not root_nuc:
        raise ValueError(
            f"Auspice JSON {src} does not contain `root_sequence.nuc`; "
            "cannot reconstruct tip sequences without the ancestral root sequence."
        )

    genome_len = len(root_nuc)
    tree = aus.get("tree")
    if not isinstance(tree, dict):
        raise ValueError(f"Auspice JSON {src} has no valid `tree` root object.")

    tips: list[dict] = []
    anc_mismatches = 0
    total_branch_muts = 0

    def _walk(node: dict, parent_seq: list[str]) -> None:
        nonlocal anc_mismatches, total_branch_muts
        muts = ((node.get("branch_attrs") or {}).get("mutations") or {}).get("nuc") or []
        cur = list(parent_seq)
        for m in muts:
            anc = m[0].upper()
            der = m[-1].upper()
            pos = int(m[1:-1]) - 1
            if pos < 0 or pos >= genome_len:
                raise ValueError(
                    f"Branch mutation {m!r} out of bounds for genome length {genome_len}"
                )
            if cur[pos] != anc:
                anc_mismatches += 1
            cur[pos] = der
            total_branch_muts += 1

        children = node.get("children") or []
        if not children:
            na = node.get("node_attrs") or {}

            def _attr(key: str):
                entry = na.get(key)
                return entry.get("value") if isinstance(entry, dict) else entry

            seq_str = "".join(cur)
            non_acgt = sum(1 for ch in seq_str if ch not in "ACGT")
            ambig_frac = non_acgt / genome_len
            snps_root = sum(
                1
                for r_ch, t_ch in zip(root_nuc, seq_str)
                if r_ch in "ACGT" and t_ch in "ACGT" and r_ch != t_ch
            )
            raw_name = str(node.get("name") or f"tip_{len(tips) + 1}").strip()
            clean_id = raw_name.split()[0]
            host = _attr("host")
            num_date_raw = _attr("num_date")
            explicit_date = str(_attr("date") or "").strip()
            iso_date = (
                explicit_date[:10]
                if _parse_iso_date(explicit_date) is not None
                else _decimal_year_to_iso(num_date_raw)
            )
            tips.append(
                {
                    "id": clean_id,
                    "seq": seq_str,
                    "ambig_frac": ambig_frac,
                    "snps_from_root": snps_root,
                    "date": iso_date,
                    "num_date": "" if num_date_raw is None else str(num_date_raw),
                    "host": str(host or ""),
                    "pool": _classify_host_pool(host),
                    "genoflu": str(_attr("genoflu") or ""),
                    "division": str(_attr("division") or ""),
                }
            )
        else:
            for ch in children:
                _walk(ch, cur)

    _walk(tree, list(root_nuc))

    if not tips:
        raise ValueError(f"No tip nodes found in Auspice tree {src}")
    if anc_mismatches > 0:
        raise ValueError(
            f"Encountered {anc_mismatches} ancestral-base mismatches while replaying "
            f"branch mutations from {src}"
        )

    # Deduplicate IDs deterministically while filtering by max_ambiguous
    seen_ids: set[str] = set()
    kept_tips: list[dict] = []
    for idx, t in enumerate(tips, start=1):
        if t["ambig_frac"] > max_ambiguous:
            continue
        uid = t["id"] if t["id"] not in seen_ids else f"{t['id']}__dup{idx}"
        seen_ids.add(uid)
        t_copy = dict(t)
        t_copy["id"] = uid
        kept_tips.append(t_copy)

    if not kept_tips:
        raise ValueError(
            f"No reconstructed tips passed max_ambiguous <= {max_ambiguous:.3f} "
            f"(out of {len(tips):,} total tips in {src})."
        )

    # Count polymorphic ACGT sites in the kept training alignment
    poly_sites = 0
    for pos in range(genome_len):
        bases = {t["seq"][pos] for t in kept_tips if t["seq"][pos] in "ACGT"}
        if len(bases) > 1:
            poly_sites += 1

    # 1. Write ancestral root reference FASTA
    clean_ref_id = reference_id.strip().split()[0]
    ref_fasta.write_text(f">{clean_ref_id}\n{root_nuc}\n", encoding="utf-8")

    # 2. Write aligned training MSA (.fasta.xz or .fasta) -- always ALL kept_tips
    if compress_msa:
        with lzma.open(msa_fasta, "wt", encoding="utf-8", preset=1) as msa_fh:
            for t in kept_tips:
                msa_fh.write(f">{t['id']}\n{t['seq']}\n")
    else:
        with open(msa_fasta, "w", encoding="utf-8") as msa_fh:
            for t in kept_tips:
                msa_fh.write(f">{t['id']}\n{t['seq']}\n")

    # 2b. Write donor metadata TSV across ALL kept_tips so `prep-seeds` can apply
    #     any configured `seeds.donor_date_*` window dynamically without re-extracting
    with open(donor_meta_tsv, "w", encoding="utf-8", newline="") as mfh:
        w = csv.writer(mfh, delimiter="\t")
        w.writerow(["strain", "date", "num_date", "host", "pool", "division", "genoflu", "snps_from_root"])
        for t in kept_tips:
            w.writerow(
                [
                    t["id"],
                    t["date"],
                    t["num_date"],
                    t["host"],
                    t["pool"],
                    t["division"],
                    t["genoflu"],
                    t["snps_from_root"],
                ]
            )

    # 3. Optional date-window restriction on donor FASTAs (when passed directly)
    donor_tips = kept_tips
    if min_dt is not None or max_dt is not None:
        windowed = []
        for t in kept_tips:
            td = _parse_iso_date(t["date"])
            if td is None:
                continue
            if min_dt is not None and td < min_dt:
                continue
            if max_dt is not None and td > max_dt:
                continue
            windowed.append(t)
        if not windowed:
            raise ValueError(
                f"No donor tips in {src} fell within [{req_min_str or '-inf'}, {req_max_str or '+inf'}]"
            )
        donor_tips = windowed

    spill_list = [t for t in donor_tips if t["pool"] == "spill"] or donor_tips
    conf_list = [t for t in donor_tips if t["pool"] == "conf"] or donor_tips

    for path, subset in (
        (all_donors, donor_tips),
        (spill_donors, spill_list),
        (conf_donors, conf_list),
    ):
        with open(path, "w", encoding="utf-8") as fh:
            for t in subset:
                fh.write(f">{t['id']}\n{t['seq']}\n")

    annotations = ((aus.get("meta") or {}).get("genome_annotations")) or {}
    host_counts = dict(Counter(t["host"] or "Unknown" for t in kept_tips).most_common(15))

    summary = {
        "source_auspice_json": str(src),
        "genome_length": genome_len,
        "reference_id": clean_ref_id,
        "total_tips_in_tree": len(tips),
        "kept_tips_le_max_ambiguous": len(kept_tips),
        "max_ambiguous": max_ambiguous,
        "donor_min_date": req_min_str,
        "donor_max_date": req_max_str,
        "n_donor_tips_in_window": len(donor_tips),
        "total_branch_nuc_mutations": total_branch_muts,
        "ancestral_mismatches": anc_mismatches,
        "polymorphic_acgt_sites": poly_sites,
        "n_spill_donors": len(spill_list),
        "n_conf_donors": len(conf_list),
        "top_hosts_kept": host_counts,
        "segments": sorted(k for k in annotations.keys() if k != "nuc"),
        "outputs": {
            "reference_fasta": str(ref_fasta),
            "training_msa": str(msa_fasta),
            "donor_metadata_tsv": str(donor_meta_tsv),
            "all_donors_fasta": str(all_donors),
            "spill_donors_fasta": str(spill_donors),
            "conf_donors_fasta": str(conf_donors),
            "manifest_json": str(manifest_json),
        },
        "reused_existing": False,
    }
    manifest_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
