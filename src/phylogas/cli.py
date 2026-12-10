"""Unified `phylogas` command line interface.

Wraps the previously-disparate scripts (`seq_prep.py`, `genetic_painter.py`,
`subset_fasta_streaming.py`, ...) behind one verb-based entry point, so the
suite behaves like a cohesive tool rather than a set of academic scripts.

Every subcommand accepts ``--config config.yaml``. Where a stage previously
took a long list of flags, those flags remain available and override the
config, so existing invocations can be migrated incrementally. See
``command_map.md`` for the old-to-new mapping.

Implemented with argparse rather than Typer/Click deliberately: it is in the
standard library, so `phylogas --help` works in a bare Python environment
before any third-party dependency is resolved.
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

from . import __version__
from . import abm as _abm

_PKG = Path(__file__).resolve().parent
# <repo>/src/phylogas -> <repo>, so bundled data/ can be found when the
# package is installed with `pip install -e .` and run from elsewhere.
_REPO_ROOT = _PKG.parent.parent


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def _load_config(args) -> "object":
    from .config import Config, ConfigError

    try:
        return Config.load(args.config)
    except ConfigError as exc:
        sys.exit(f"ERROR: {exc}")


def _run(cmd: list[str], dry_run: bool = False) -> int:
    """Echo and execute a subprocess, returning its exit status."""
    printable = " ".join(str(c) for c in cmd)
    print(f"+ {printable}", flush=True)
    if dry_run:
        return 0
    return subprocess.call([str(c) for c in cmd])


def _cfg_or_flag(cfg, dotted: str, flag_value, default=None):
    """Command-line flag wins; otherwise fall back to config, then default."""
    if flag_value is not None:
        return flag_value
    if cfg is None:
        return default
    return cfg.get(dotted, default=default)


# --------------------------------------------------------------------------
# phylogas paint
# --------------------------------------------------------------------------
def cmd_paint(args) -> int:
    """Stage 2: overlay viral genomes onto the transmission network."""
    cfg = _load_config(args) if args.config else None
    painter = _PKG / "painter" / "genetic_painter.py"

    def pick(dotted, val, default=None):
        return _cfg_or_flag(cfg, dotted, val, default)

    gp = "genetic_painter."
    cmd = [
        sys.executable, "-u", str(painter),
        "--analysis_type", args.analysis_type,
        "--threshold_file", pick(gp + "entropy_thresholds", args.threshold_file),
        "--base_threshold_df", pick(gp + "probability_matrix", args.base_threshold_df),
        "--random_number_seed", str(pick("random_seed", args.seed, 43)),
    ]

    # genetic_painter.location / .reference_location are mappings in YAML but
    # the painter takes them as JSON strings. These were never passed, so the
    # painter silently used its own argparse defaults (USA / Virginia / VA)
    # and the config key was dead -- which mattered once TwinSampler started
    # honouring the same values to build matching strain ids.
    def _location_json(dotted, flag_value):
        raw = flag_value if flag_value is not None else (
            cfg.get(dotted, default=None) if cfg is not None else None)
        if raw is None:
            return None
        if isinstance(raw, str):
            return raw            # already JSON, or passed through verbatim
        import json
        return json.dumps(raw, separators=(",", ":"), sort_keys=True)

    location = _location_json(gp + "location", getattr(args, "location", None))
    reference_location = _location_json(gp + "reference_location",
                                        getattr(args, "reference_location", None))

    from . import ids as _ids
    raw_virus = pick("pathogen.virus", getattr(args, "virus", None))
    raw_tag_flag = getattr(args, "strain_tag", None)
    raw_tag_cfg = cfg.get("pathogen.strain_tag", default=None) if cfg is not None else None
    resolved_tag = None
    if raw_tag_flag is not None or raw_tag_cfg is not None:
        abm_plat = _abm.platform(cfg) if cfg is not None else "epihiper"
        resolved_tag = _ids.resolve_strain_tag(
            raw_tag_flag if raw_tag_flag is not None else raw_tag_cfg,
            abm_type=abm_plat,
        )

    # The seed FASTA and the training alignment are produced by prep-seeds /
    # fetch-data under their own keys, so resolve them rather than trusting
    # genetic_painter.{seed,align}_fasta to have been edited by hand.
    align_fasta = pick(gp + "align_fasta", args.align_fasta)
    seed_fasta = args.seed_fasta or pick(gp + "seed_fasta", None)
    if cfg is not None:
        if not align_fasta:
            found, _ = _training_fasta_path(cfg, args)
            align_fasta = str(found) if found else None
        else:
            # The download compresses the alignment, so a config naming the
            # plain .fasta must still find the .fasta.xz beside it.
            found = cfg.resolve_variant(align_fasta)
            align_fasta = str(found) if found else align_fasta
        found, where = _seed_fasta_path(cfg, args)
        if found is not None and where != "genetic_painter.seed_fasta":
            seed_fasta = str(found)
            print(f"  seed FASTA: using {found}  (via {where})")
        elif found is not None:
            seed_fasta = str(found)

    # prep-seeds writes a manifest beside the seed FASTA; when it is there the
    # painter checks importations against seeds day by day.
    seed_manifest = None
    if seed_fasta:
        stem = re.sub(r"\.(gz|xz)$", "", str(seed_fasta))
        cand = Path(stem.replace("_seed_sequences.fasta", "_seed_manifest.csv"))
        if cand != Path(stem) and cand.is_file():
            seed_manifest = str(cand)

    seed_pairing = pick(gp + "seed_pairing", getattr(args, "seed_pairing", None))
    seed_schedule = pick(gp + "seed_schedule", getattr(args, "seed_schedule", None))
    if seed_schedule in ("", "none", "off", "false"):
        seed_schedule = None
    # When bipartite seed pairing is active and an older seed_manifest has no
    # sample_count column yet, fall back to benchmark.variant_schedule so
    # empirical cluster sizes are still honoured.
    if (
        str(seed_pairing or "").strip().lower() == "bipartite"
        and not seed_schedule
        and cfg is not None
    ):
        man_has_sc = False
        if seed_manifest and Path(seed_manifest).is_file():
            try:
                with open(seed_manifest, "r", encoding="utf-8") as _mfh:
                    hdr = _mfh.readline()
                    man_has_sc = "sample_count" in [c.strip() for c in hdr.split(",")]
            except OSError:
                man_has_sc = False
        if not man_has_sc:
            fb_sched = cfg.get("benchmark.variant_schedule", default=None)
            if fb_sched and Path(str(fb_sched)).is_file():
                seed_schedule = str(fb_sched)

    optional = [
        ("--align_fasta", align_fasta),
        ("--seed_fasta", seed_fasta),
        ("--seed_manifest", seed_manifest),
        ("--seed_pairing", seed_pairing),
        ("--seed_schedule", seed_schedule),
        # Whatever platform produced it, the painter reads one EpiHiper-format
        # transmission log. For a platform that needs ingesting this is the
        # derived file, written by `phylogas ingest-abm` (rule ingest_abm).
        ("--input_graph_csv", args.input_graph_csv
         or (_abm.transmission_log(cfg) if cfg is not None else None) or None),
        ("--output_prefix", pick(gp + "output_prefix", args.output_prefix)),
        ("--start_date", pick(gp + "start_date", args.start_date)),
        ("--start_tick", pick(gp + "start_tick", args.start_tick)),
        ("--num_ticks", pick(gp + "num_ticks", args.num_ticks)),
        ("--reference", pick(gp + "reference_fasta", args.reference)),
        ("--compression", pick(gp + "compression", args.compression)),
        ("--compression_level", pick(gp + "compression_level", args.compression_level)),
        ("--compression_threads", pick(gp + "compression_threads", args.compression_threads)),
        ("--persontrait_file", pick("population.demographics_file", args.persontrait_file)
                               or pick("population.persontrait_file", None)),
        ("--add_metadata", pick(gp + "add_metadata", args.add_metadata)),
        ("--input_graph_painted_prefix", pick(gp + "painted_prefix", args.painted_prefix)),
        ("--initial_viral_load", pick(gp + "initial_viral_load", args.initial_viral_load)),
        # Optional: unset leaves the mutational model's own defaults in place,
        # so an existing config keeps producing the same genomes.
        ("--mutation_rate_per_cycle",
         pick(gp + "mutation_rate_per_cycle", getattr(args, "mutation_rate_per_cycle", None))),
        ("--peak_viral_load", pick(gp + "peak_viral_load", None)),
        ("--rt_early_population_threshold",
         pick(gp + "rt_early_population_threshold", None)),
        ("--burst_distribution", pick(gp + "burst_distribution", None)),
        ("--mean_burst_size", pick(gp + "mean_burst_size", None)),
        ("--median_burst_size", pick(gp + "median_burst_size", None)),
        ("--burst_sigma", pick(gp + "burst_sigma", None)),
        ("--min_burst_size", pick(gp + "min_burst_size", None)),
        ("--max_burst_size", pick(gp + "max_burst_size", None)),
        ("--location", location),
        ("--reference_location", reference_location),
        ("--virus", raw_virus),
        ("--strain_tag", resolved_tag),
    ]
    # Create the directories the painter writes into. It does not make them
    # itself, so `train` failed outright when the configured entropy-map
    # folder did not exist yet.
    written = [pick(gp + "entropy_thresholds", args.threshold_file),
               pick(gp + "probability_matrix", args.base_threshold_df)]
    if args.analysis_type != "entropy_analysis":
        written.append(pick(gp + "output_prefix", args.output_prefix))
    for raw in written:
        if raw and not args.dry_run:
            Path(str(raw)).expanduser().parent.mkdir(parents=True, exist_ok=True)

    for flag, value in optional:
        if value is not None:
            cmd += [flag, str(value)]

    for spec in (args.linelist_filter or []):
        cmd += ["--linelist_filter", str(spec)]
    for spec in (_cfg_or_flag(cfg, gp + "linelist_filters", None, []) or []):
        if spec not in (args.linelist_filter or []):
            cmd += ["--linelist_filter", str(spec)]

    model = pick(gp + "mutation_model", args.mutation_model, "rate_limit")
    if model in ("rate_limit", "rate_limited"):
        cmd.append("--rate_limit")
    elif model == "poor":
        cmd.append("--poor")

    if pick(gp + "emit_reference", getattr(args, "emit_reference", None), False):
        cmd.append("--emit_reference")

    if pick(gp + "proportional", args.proportional, True):
        cmd.append("--proportional")
    else:
        cmd.append("--neutral")

    return _run(cmd, args.dry_run)


# --------------------------------------------------------------------------
# phylogas train
# --------------------------------------------------------------------------
def cmd_train(args) -> int:
    """Stage 1: derive the entropy 'fitness map' from a real-world MSA."""
    args.analysis_type = "entropy_analysis"
    for attr in (
        "input_graph_csv", "output_prefix", "start_date", "start_tick", "num_ticks",
        "reference", "compression", "compression_level", "compression_threads",
        "persontrait_file", "add_metadata", "painted_prefix", "initial_viral_load",
        "mutation_rate_per_cycle", "virus", "strain_tag", "seed_fasta",
        "seed_pairing", "seed_schedule", "linelist_filter",
    ):
        setattr(args, attr, None)
    args.mutation_model = None
    return cmd_paint(args)


# --------------------------------------------------------------------------
# phylogas prep-seeds
# --------------------------------------------------------------------------
def cmd_prep_seeds(args) -> int:
    """Stage 0: fetch seed sequences (ClusterTracker) or stage local pathogen seeds."""
    from .config import abm_tick_zero, resolve_generated_schedule_path

    cfg = _load_config(args) if args.config and Path(args.config).exists() else None
    mode = str(
        _cfg_or_flag(cfg, "seeds.mode", getattr(args, "mode", None), "clustertracker")
        or "clustertracker"
    ).strip().lower()

    if mode == "local_fasta":
        from .seqprep import local_seeds

        out_fasta = getattr(args, "out", None) or (
            cfg.get("genetic_painter.seed_fasta", default=None) if cfg else None
        )
        if not out_fasta:
            sys.exit(
                "ERROR: seeds.mode is 'local_fasta'; provide --out or set "
                "genetic_painter.seed_fasta in config."
            )
        source_fasta = getattr(args, "source_fasta", None) or (
            cfg.get("seeds.source_fasta", default=None) if cfg else None
        )
        by_root = cfg.get("seeds.source_fasta_by_root_source", default=None) if cfg else None
        ref_fasta = getattr(args, "reference", None) or (
            cfg.get("genetic_painter.reference_fasta", default=None) if cfg else None
        )
        graph_csv = getattr(args, "graph", None)
        chains_csv = getattr(args, "chains", None)
        if graph_csv is None and cfg is not None:
            try:
                cand_log = _abm.transmission_log(cfg)
                if cand_log and Path(cand_log).exists():
                    graph_csv = cand_log
                sc = _abm.sidecars(cfg)
                if chains_csv is None and sc.get("chains") and Path(sc["chains"]).exists():
                    chains_csv = sc["chains"]
            except _abm.AbmError:
                pass
        painted_prefix = str(
            _cfg_or_flag(cfg, "genetic_painter.painted_prefix", getattr(args, "painted_prefix", None), "E2")
            or "E2"
        )
        sampling = str(
            _cfg_or_flag(cfg, "seeds.sampling", getattr(args, "sampling", None), "cycle")
            or "cycle"
        )
        seed_val = int(_cfg_or_flag(cfg, "random_seed", getattr(args, "seed", None), 42) or 42)
        qc_val = str(_cfg_or_flag(cfg, "seeds.qc", args.seed_qc, "basic") or "basic")
        max_amb = float(_cfg_or_flag(cfg, "seeds.max_ambiguous", args.max_ambiguous, 0.05) or 0.05)
        req_len = bool(cfg.get("seeds.require_aligned_length", default=True)) if cfg else True
        start_date = _cfg_or_flag(cfg, "genetic_painter.start_date", None, "2021-01-01")
        start_tick = int(_cfg_or_flag(cfg, "genetic_painter.start_tick", None, 0) or 0)
        num_ticks_raw = _cfg_or_flag(cfg, "genetic_painter.num_ticks", None, None)
        num_ticks = int(num_ticks_raw) if num_ticks_raw not in (None, "") else None

        input_sched = getattr(args, "input_schedule", None) or (
            cfg.get("seeds.variant_schedule", default=None) if cfg else None
        )
        if input_sched in ("", "none", "off", "false"):
            input_sched = None
        donor_lin = getattr(args, "donor_lineages", None) or (
            cfg.get("seeds.donor_lineages", default=None) if cfg else None
        )
        if donor_lin in ("", "none", "off", "false"):
            donor_lin = None

        donor_meta = getattr(args, "donor_metadata", None) or (
            cfg.get("seeds.donor_metadata", default=None) if cfg else None
        )
        if donor_meta in ("", "none", "off", "false"):
            donor_meta = None
        donor_date_mode = str(
            _cfg_or_flag(cfg, "seeds.donor_date_mode", getattr(args, "donor_date_mode", None), "")
            or ""
        ).strip()
        donor_date_min = _cfg_or_flag(cfg, "seeds.donor_date_min", getattr(args, "donor_date_min", None), None)
        if donor_date_min in ("", "none", "off", "false"):
            donor_date_min = None
        donor_date_max = _cfg_or_flag(cfg, "seeds.donor_date_max", getattr(args, "donor_date_max", None), None)
        if donor_date_max in ("", "none", "off", "false"):
            donor_date_max = None
        donor_win_days = int(
            _cfg_or_flag(cfg, "seeds.donor_window_days", getattr(args, "donor_window_days", None), 21) or 21
        )
        donor_max_win_raw = _cfg_or_flag(
            cfg, "seeds.donor_max_window_days", getattr(args, "donor_max_window_days", None), None
        )
        donor_max_win_days = (
            int(donor_max_win_raw)
            if donor_max_win_raw not in (None, "", "auto", "none", "off", "false")
            else None
        )

        out_sched = getattr(args, "out_schedule", None) or (
            resolve_generated_schedule_path(cfg) if cfg else None
        )
        if args.dry_run:
            print(
                f"[dry-run] prep-seeds local_fasta: source={source_fasta or by_root} "
                f"-> out={out_fasta} (graph={graph_csv}, sampling={sampling}, "
                f"donor_date_mode={donor_date_mode or 'off'}[{donor_date_min}..{donor_date_max}], "
                f"input_schedule={input_sched}, out_schedule={out_sched})"
            )
            return 0
        try:
            local_seeds.prepare_local_seeds(
                out_fasta=out_fasta,
                source_fasta=source_fasta,
                source_fasta_by_root_source=by_root,
                reference_fasta=ref_fasta,
                graph_csv=graph_csv,
                chains_csv=chains_csv,
                painted_prefix=painted_prefix,
                sampling=sampling,
                seed=seed_val,
                qc_mode=qc_val,
                max_ambiguous=max_amb,
                require_aligned_length=req_len,
                start_date=str(start_date) if start_date else None,
                start_tick=start_tick,
                num_ticks=num_ticks,
                input_schedule=input_sched,
                donor_lineages=donor_lin,
                donor_metadata=donor_meta,
                donor_date_mode=donor_date_mode,
                donor_date_min=str(donor_date_min) if donor_date_min else None,
                donor_date_max=str(donor_date_max) if donor_date_max else None,
                donor_window_days=donor_win_days,
                donor_max_window_days=donor_max_win_days,
                out_schedule=out_sched,
                num_seeds=getattr(args, "num_seeds", None),
            )
        except (FileNotFoundError, ValueError) as exc:
            sys.exit(f"ERROR: {exc}")
        return 0

    script = _PKG / "seqprep" / "seq_prep.py"
    cmd = [sys.executable, "-u", str(script)]
    abm_cfg_val = _cfg_or_flag(cfg, "abm.config", args.abm_config)
    tick_zero_val = _cfg_or_flag(cfg, "abm.tick_zero", args.tick_zero)
    if tick_zero_val in (None, "", "auto") and not abm_cfg_val and cfg is not None:
        try:
            derived_t0 = abm_tick_zero(cfg.data, cfg.path.parent if cfg.path else None)
            if derived_t0 is not None:
                tick_zero_val = derived_t0.isoformat()
        except Exception:
            tick_zero_val = None
    pairs = [
        ("--state", _cfg_or_flag(cfg, "population.state_name", args.state)),
        ("--pango", _cfg_or_flag(cfg, "variant.pango", args.pango)),
        ("--output_folder", _cfg_or_flag(cfg, "seeds.output_folder", args.output_folder)),
        ("--outlier_method", _cfg_or_flag(cfg, "seeds.outlier_method", args.outlier_method)),
        # Absolute ticks for the ABM's seeding input. Preferred as a pointer to
        # the ABM's own config, so tick 0 is not a second copy of a date that
        # EpiHiper already defines; for platforms like ESCAPE that date their
        # own output, abm_tick_zero() passes the derived tick 0 through cleanly.
        ("--abm_config", abm_cfg_val),
        ("--tick_zero", None if tick_zero_val in ("", "auto") else tick_zero_val),
        ("--variant_start", _cfg_or_flag(cfg, "seeds.variant_start", args.variant_start)),
        ("--input_file", _cfg_or_flag(cfg, "seeds.input_file", args.input_file)),
        # Screening of candidate seeds. The ncov checkout supplies nextclade
        # and its dataset, so the seeds are judged by the same tool that will
        # later judge the painted genomes.
        ("--seed_qc", _cfg_or_flag(cfg, "seeds.qc", args.seed_qc)),
        ("--ncov_dir", _cfg_or_flag(cfg, "nextstrain.dir", args.ncov_dir)),
        ("--max_ambiguous", _cfg_or_flag(cfg, "seeds.max_ambiguous", args.max_ambiguous)),
        ("--max_contamination", _cfg_or_flag(cfg, "seeds.max_contamination",
                                             args.max_contamination)),
    ]
    if _cfg_or_flag(cfg, "seeds.no_surrogates", args.no_surrogates, False):
        cmd.append("--no_surrogates")
    for flag, value in pairs:
        if value not in (None, ""):
            cmd += [flag, str(value)]
    if args.seed_mode:
        cmd.append("--seed_mode")
    if _cfg_or_flag(cfg, "seeds.insecure_download", args.insecure_download, False):
        cmd.append("--insecure_download")

    # Sublineage scope. Default ON (query "B.1.617.2*" and roll descendants up).
    include_sub = _cfg_or_flag(cfg, "variant.include_sublineages",
                               args.include_sublineages, True)
    cmd.append("--include_sublineages" if include_sub else "--no_include_sublineages")
    return _run(cmd, args.dry_run)


# --------------------------------------------------------------------------
# phylogas subset-fasta
# --------------------------------------------------------------------------
def cmd_filter_viable_linelist(args) -> int:
    """Filter a TwinSampler line list down to rows with `specimen_viable == 1`."""
    from .sampling_canonical import filter_viable_linelist

    if args.dry_run:
        print(f"[dry-run] filter-viable-linelist: {args.linelist} -> {args.out}")
        return 0
    n_tot, n_kept = filter_viable_linelist(
        args.linelist, args.out, viable_col=args.column
    )
    pct = (100.0 * n_kept / n_tot) if n_tot else 100.0
    print(f"Filtered viable specimens: {n_kept:,} / {n_tot:,} ({pct:.1f}%) -> {args.out}")
    return 0


def cmd_extract_auspice_msa(args) -> int:
    """Reconstruct an exact concatenated (or single-segment) aligned MSA, reference
    FASTA, donor metadata TSV, and host-stratified donor seed pools from a Nextstrain
    Auspice v2 JSON.
    """
    from .seqprep.auspice_msa import extract_auspice_msa

    d_min = getattr(args, "donor_min_date", None)
    d_max = getattr(args, "donor_max_date", None)
    if args.dry_run:
        print(
            f"[dry-run] extract-auspice-msa: {args.auspice_json} -> {args.outdir} "
            f"(prefix={args.prefix}, max_ambiguous={args.max_ambiguous}, "
            f"donor_dates=[{d_min or '-inf'}..{d_max or '+inf'}])"
        )
        return 0
    try:
        summary = extract_auspice_msa(
            auspice_json_path=args.auspice_json,
            outdir=args.outdir,
            prefix=args.prefix,
            reference_id=args.reference_id,
            max_ambiguous=float(args.max_ambiguous),
            donor_min_date=d_min,
            donor_max_date=d_max,
            compress_msa=not bool(args.no_compress),
            force=bool(args.force),
        )
    except (FileNotFoundError, ValueError) as exc:
        sys.exit(f"ERROR: {exc}")

    tag = "Reused existing" if summary.get("reused_existing") else "Reconstructed"
    print(
        f"{tag} {summary['kept_tips_le_max_ambiguous']:,} / {summary['total_tips_in_tree']:,} "
        f"aligned genomes ({summary['genome_length']:,} nt; "
        f"{summary['polymorphic_acgt_sites']:,} polymorphic sites; "
        f"{summary['ancestral_mismatches']} ancestral mismatches)"
    )
    print(f"  Reference : {summary['outputs']['reference_fasta']}  (>{summary['reference_id']})")
    print(f"  MSA       : {summary['outputs']['training_msa']}")
    print(
        f"  Donors    : spill={summary['n_spill_donors']:,} ({summary['outputs']['spill_donors_fasta']}), "
        f"conf={summary['n_conf_donors']:,} ({summary['outputs']['conf_donors_fasta']})"
    )
    return 0


def cmd_subset_fasta(args) -> int:
    """Stage 5: pull the sampled strains out of the full ground-truth FASTA."""
    script = _PKG / "seqprep" / "subset_fasta_streaming.py"
    cmd = [
        sys.executable, "-u", str(script),
        "-m", args.metadata,
        "-f", args.fasta,
        "-o", args.output,
    ]
    return _run(cmd, args.dry_run)


# --------------------------------------------------------------------------
# phylogas check-join
# --------------------------------------------------------------------------
def _parse_date(value):
    """ISO date from a string or a date; None when absent or unparseable."""
    import datetime as _dt

    if value is None or value == "":
        return None
    if isinstance(value, _dt.datetime):
        return value.date()
    if isinstance(value, _dt.date):
        return value
    try:
        return _dt.date.fromisoformat(str(value).strip()[:10])
    except ValueError:
        sys.exit(f"ERROR: could not read '{value}' as an ISO date (YYYY-MM-DD).")


def _context_ids(explicit=None, cfg=None):
    """Sequence ids that legitimately have no line-list row.

    Resolves from `nextstrain.context_ids`, the active pathogen recipe's
    `reference_id.txt` (falling back to `cfg/nextstrain/ncov/reference_id.txt`),
    and the first header ID of `genetic_painter.reference_fasta`.
    """
    from .nextstrain_recipes import recipe_context_ids

    return recipe_context_ids(_REPO_ROOT, cfg=cfg, explicit=explicit)


def _open_text(path):
    """Open a possibly-compressed text file. These stages mix .xz, .gz and plain."""
    import gzip
    import lzma

    p = str(path)
    if p.endswith(".xz"):
        return lzma.open(p, "rt")
    if p.endswith(".gz"):
        return gzip.open(p, "rt")
    return open(p, "r")


def _fasta_ids(path):
    """Sequence ids, in file order. The id is the first whitespace-delimited
    token, because the painter appends metadata after a space."""
    out = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                out.append(line[1:].strip().split(None, 1)[0])
    return out


def _metadata_ids(path, column):
    """Values of one metadata column, in file order, plus the column list.

    The delimiter is sniffed from the header rather than taken from the
    extension, since these files are .tsv in one stage and .csv in another.
    """
    with _open_text(path) as fh:
        first = fh.readline().rstrip("\n").rstrip("\r")
        delim = "\t" if first.count("\t") >= first.count(",") else ","
        cols = first.split(delim)
        if column not in cols:
            return None, cols
        idx = cols.index(column)
        vals = []
        for line in fh:
            parts = line.rstrip("\n").rstrip("\r").split(delim)
            if len(parts) > idx:
                v = parts[idx].strip()
                if v:
                    vals.append(v)
    return vals, cols


def cmd_check_join(args) -> int:
    """Verify that every FASTA header has a metadata row.

    Nextstrain joins sequences to metadata on the `strain` string, and the two
    sides are built by different code in different repositories -- the painter
    writes the FASTA headers, TwinSampler writes the line list. A one-character
    disagreement makes ncov drop sequences, and depending on the step it may do
    so without an error, leaving a tree that is quietly missing data.

    So this is a precondition for a build, not a diagnostic.
    """
    fasta = Path(args.fasta)
    meta = Path(args.metadata)
    for f in (fasta, meta):
        if not f.exists():
            sys.exit(f"ERROR: not found: {f}")

    headers = _fasta_ids(fasta)
    header_set = set(headers)

    meta_vals, cols = _metadata_ids(meta, args.column)
    if meta_vals is None:
        sys.exit(f"ERROR: {meta} has no '{args.column}' column.\n"
                 f"       columns: {', '.join(cols[:12])}"
                 f"{' ...' if len(cols) > 12 else ''}")
    meta_ids = set(meta_vals)

    cfg = _load_config(args) if getattr(args, "config", None) and Path(args.config).exists() else None
    context = _context_ids(args.ignore_ids, cfg=cfg)
    exempt = header_set & context
    missing = (header_set - meta_ids) - context
    extra = meta_ids - header_set
    matched = len(header_set) - len(missing) - len(exempt)
    denom = len(header_set) - len(exempt)
    pct = 100.0 * matched / denom if denom else 0.0

    print(f"FASTA    : {fasta}")
    print(f"           {len(headers):,} records, {len(header_set):,} distinct ids")
    if len(headers) != len(header_set):
        print(f"           WARNING: {len(headers) - len(header_set):,} duplicate headers")
    print(f"Metadata : {meta}  (column '{args.column}', {len(meta_ids):,} distinct ids)")
    if len(meta_vals) != len(meta_ids):
        # ncov expects one metadata row per strain. An all-events line list has
        # several rows per person (E, P, I, ...), so it needs de-duplicating
        # before it can serve as metadata.
        print(f"           WARNING: {len(meta_vals) - len(meta_ids):,} duplicate "
              f"'{args.column}' values ({len(meta_vals):,} rows). ncov expects "
              f"one row per sequence.")
    print(f"\nMatched  : {matched:,} / {denom:,}  ({pct:.2f}%)")
    if exempt:
        print(f"Context  : {len(exempt):,} exempt (reference/clade anchor, no "
              f"line-list row by design): {', '.join(sorted(exempt))}")
    print(f"Unmatched: {len(missing):,} sequences with no metadata row")
    print(f"Spare    : {len(extra):,} metadata rows with no sequence  (harmless; ncov filters them)")

    if missing:
        print("\nSequences ncov would drop:")
        for sid in sorted(missing)[: args.max_report]:
            print(f"  {sid}")
        if len(missing) > args.max_report:
            print(f"  ... and {len(missing) - args.max_report:,} more")
        # A total mismatch is nearly always the geography or the date anchor,
        # since those shift every id at once.
        if matched == 0 and extra:
            print("\nNothing matched at all. The usual causes, in order:")
            print("  1. country/divisionAbbr differ between the painter's")
            print("     genetic_painter.location and what simulate_linelist was given")
            print("     (compare the prefixes below).")
            print("  2. start_date / start_tick differ between the two runs, which")
            print("     shifts the year in every id.")
            print(f"  FASTA    e.g.  {sorted(header_set)[0]}")
            print(f"  metadata e.g.  {sorted(extra)[0]}")
        print(f"\nFAIL: {len(missing):,} of {denom:,} sequences would be dropped.")
        return 1

    print("\nOK: every sequence has a metadata row.")
    return 0


# --------------------------------------------------------------------------
# phylogas nextstrain-config
# --------------------------------------------------------------------------
_NS_SHARED = ("custom_lat_longs.tsv", "auspice_augmented.json",
              "reference_id.txt", "references_metadata.tsv",
              "references_sequences.fasta")

# base.yaml spells the shared files out as "data/phylogas/_shared/<name>" so
# that it reads as a working ncov config on its own. The real location follows
# nextstrain.stage_subdir, which is per project so concurrent state runs do not
# write each other's staging tree, so every such path is retargeted at render
# time. Without this the paths only resolved when a checkout happened to carry
# a top-level _shared/ left over from an earlier, non-per-project stage_subdir.
_NS_SHARED_LITERAL = "data/phylogas/_shared"


def _walk_strings(obj):
    """Every string value under a nested dict/list, for path checks."""
    if isinstance(obj, dict):
        for v in obj.values():
            yield from _walk_strings(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk_strings(v)
    elif isinstance(obj, str):
        yield obj


def _retarget_shared(obj, shared_rel):
    """Rewrite the literal _shared prefix in every string under `obj`."""
    if isinstance(obj, dict):
        return {k: _retarget_shared(v, shared_rel) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_retarget_shared(v, shared_rel) for v in obj]
    if isinstance(obj, str) and obj.startswith(_NS_SHARED_LITERAL):
        return str(shared_rel) + obj[len(_NS_SHARED_LITERAL):]
    return obj


def _deep_merge(base: dict, over: dict) -> dict:
    """Recursive dict update, the same shape of merge ncov does on its own
    defaults. `over` wins."""
    out = dict(base)
    for k, v in over.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def _stage(src: Path, dest: Path) -> str:
    """Put a file inside the ncov checkout, hardlinking when possible.

    `nextstrain build <dir>` mounts only that directory, so under the docker
    and singularity runtimes nothing outside it is visible. Pointing at an
    absolute path elsewhere works under `ambient`/`conda` and fails under the
    runtime most likely on a cluster, which is why these are staged rather
    than referenced. Hardlinks because the FASTAs are large.

    Staged atomically, via a temporary name in the destination directory
    followed by os.replace. Two arms stage the same _shared/ files, and they
    can be configured in the same second: an unlink-then-link pair leaves a
    window where the other process links first, so os.link raises
    FileExistsError and the copy fallback is then handed a destination that is
    already a hardlink to its own source (SameFileError). Replacing into place
    has no such window, and makes re-staging idempotent.
    """
    import os
    import shutil

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(f".{dest.name}.{os.getpid()}.tmp")
    try:
        try:
            os.link(src, tmp)
            how = "hardlink"
        except OSError:
            shutil.copy2(src, tmp)
            how = "copy"
        os.replace(tmp, dest)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return how


def _resolve_recipe(rid: str) -> str:
    """Canonical form of a recipe id, via BeyondBaseline's registry.

    An id the registry has collapsed -- a target-blind algorithm is named by
    the axes it reads, so "4S-4_LL-P__surs" became "4S__surs" -- is
    translated, and an id it does not know at all is an error naming the
    index. Without the registry installed the id is taken at its word, which
    keeps this usable in a PhyloGAS-only checkout.
    """
    try:
        from scenarios_simulation.recipes import aliases, all_recipes
    except ImportError:
        return rid
    known = all_recipes()
    if rid in known:
        return rid
    alias = aliases().get(rid)
    if alias is not None:
        print(f"  note: {rid} -> {alias} "
              f"(that algorithm ignores the target distribution)")
        return alias
    sys.exit(f"ERROR: {rid!r} is not a recipe id.\n"
             f"       `scenarios-recipes` lists all {len(known)}.")


NCOV_REPO_DEFAULT = "https://github.com/nextstrain/ncov.git"


def cmd_sampling_calendar(args) -> int:
    """Resolve the sampler's --start-date and write it where both rules read it."""
    from .benchmark.truth_runner import resolve_sampling_start
    start = resolve_sampling_start(args.allevents, args.linelist, args.start_date,
                                   args.min_pool, args.date_field)
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(f"{start.date()}\n")
        print(f"Wrote {start.date()} -> {args.out}")
    else:
        print(start.date())
    return 0


def cmd_ncov_checkout(args) -> int:
    """Make sure this project's external Nextstrain workflow checkout exists.

    When `nextstrain.recipe` / `nextstrain.backend` resolves to `generic_augur`,
    no external checkout is required and this step exits 0 immediately.
    """
    from .nextstrain_recipes import resolve_pathogen_recipe

    cfg = _load_config(args)
    try:
        pathogen_recipe = resolve_pathogen_recipe(cfg, _REPO_ROOT)
    except (FileNotFoundError, ValueError) as exc:
        sys.exit(f"ERROR: {exc}")

    if pathogen_recipe.backend == "generic_augur":
        print(
            f"Stage 04 recipe '{pathogen_recipe.name}' uses backend 'generic_augur'; "
            f"no external Nextstrain workflow clone needed."
        )
        return 0

    ns_dir = Path(str(cfg.get("nextstrain.dir", default="") or "")).expanduser()
    if not str(ns_dir) or str(ns_dir) == ".":
        sys.exit("ERROR: nextstrain.dir is empty.")
    source = str(cfg.get("nextstrain.source_dir", default="") or "")
    repo = str(pathogen_recipe.repo or NCOV_REPO_DEFAULT)
    ref = str(cfg.get("nextstrain.ref", default="") or "")

    if (ns_dir / "Snakefile").is_file():
        head = subprocess.run(["git", "-C", str(ns_dir), "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True).stdout.strip()
        print(f"workflow checkout ({pathogen_recipe.name}): {ns_dir} (existing{', at ' + head if head else ''})")
    else:
        if ns_dir.exists() and any(ns_dir.iterdir()):
            sys.exit(f"ERROR: {ns_dir} exists but is not a Nextstrain workflow checkout "
                     f"(no Snakefile). Remove it or point nextstrain.dir elsewhere.")
        origin = source or repo
        print(f"workflow checkout ({pathogen_recipe.name}): cloning {origin} -> {ns_dir}"
              + (f" at {ref}" if ref else ""))
        ns_dir.parent.mkdir(parents=True, exist_ok=True)
        if _run(["git", "clone", "--quiet", origin, str(ns_dir)], False) != 0:
            sys.exit(f"ERROR: could not clone {origin}. Needs internet unless "
                     f"nextstrain.source_dir names a local checkout.")
        if ref and _run(["git", "-C", str(ns_dir), "checkout", "--quiet", ref],
                        False) != 0:
            sys.exit(f"ERROR: {origin} has no commit {ref} (nextstrain.ref).")

    # ncov fetches its Nextclade dataset into the checkout on first use; reuse
    # a local source's copy so that step needs no network.
    ds = Path("data/sars-cov-2-nextclade-defaults.zip")
    if source and (Path(source) / ds).is_file() and not (ns_dir / ds).is_file():
        (ns_dir / ds).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(Path(source) / ds, ns_dir / ds)
        print(f"  copied the Nextclade dataset from {source}")
    return 0


def _stage_base_dir(cfg, pathogen_recipe, dir_override=None) -> Path:
    """Base directory into which `nextstrain-config` stages `_shared/` and per-arm configs."""
    if dir_override:
        return Path(str(dir_override)).expanduser()
    if pathogen_recipe.backend == "generic_augur":
        out_root = Path(
            str(
                cfg.get(
                    "nextstrain.outdir",
                    default=f"{cfg.get('results_dir', default='results')}/04_nextstrain_builds",
                )
            )
        ).expanduser()
        return out_root / "_stage"
    return Path(str(cfg.get("nextstrain.dir", default="") or "")).expanduser()


def cmd_nextstrain_config(args) -> int:
    """Render one Nextstrain / Augur config for one arm, stage its inputs, and validate.

    Supports multi-file pathogen recipe folders (`cfg/nextstrain/<recipe>/` or
    `nextstrain.recipe_dir`) under either `workflow_repo` (external Nextstrain
    pathogen checkout) or `generic_augur` (standalone disease-agnostic Augur).
    """
    import yaml
    from .nextstrain_recipes import (
        resolve_pathogen_recipe,
        stage_recipe_assets_and_references,
    )

    cfg = _load_config(args)
    try:
        pathogen_recipe = resolve_pathogen_recipe(
            cfg,
            _REPO_ROOT,
            recipe_override=getattr(args, "pathogen_recipe", None),
            recipe_dir_override=getattr(args, "recipe_dir", None),
            backend_override=getattr(args, "backend", None),
            base_override=args.base,
        )
    except (FileNotFoundError, ValueError) as exc:
        sys.exit(f"ERROR: {exc}")

    ns_dir = _stage_base_dir(cfg, pathogen_recipe, dir_override=args.dir)
    if pathogen_recipe.backend == "workflow_repo":
        if not ns_dir.is_dir():
            sys.exit(f"ERROR: no Nextstrain workflow checkout at {ns_dir or '(unset)'}.\n"
                     f"       Create it with: phylogas ncov-checkout --config {args.config}")
        if not (ns_dir / "Snakefile").is_file():
            sys.exit(f"ERROR: {ns_dir} has no Snakefile; is it a Nextstrain workflow checkout?")
    else:
        ns_dir.mkdir(parents=True, exist_ok=True)

    base_path = pathogen_recipe.base_path
    base = yaml.safe_load(base_path.read_text(encoding="utf-8")) or {}

    # --- what this arm is -------------------------------------------------
    project = str(cfg.get("project_name", default="phylogas"))
    if args.build_type == "strategy":
        if getattr(args, "algo", None) and not args.recipe:
            sys.exit("ERROR: --algo was replaced by --recipe, which names a "
                     "scenario and an algorithm together.\n"
                     "       An algorithm alone no longer identifies a build: "
                     "1S__surs and 4S__surs are different trees.\n"
                     "       `scenarios-recipes` lists the ids.")
        if not args.recipe:
            sys.exit("ERROR: --recipe is required for --build-type strategy "
                     "(it names which sampled set to build).")
        arm = _resolve_recipe(str(args.recipe))
    else:
        arm = "all_infections"
    build_name = f"{project}_{arm}"

    loc = cfg.get("genetic_painter.location", default={}) or {}
    if isinstance(loc, str):
        import json
        loc = json.loads(loc)
    division = loc.get("division", "Virginia")

    # --- the two files this arm is built from ------------------------------
    if args.build_type == "strategy":
        sample_dir = Path(str(cfg.get("sampling.outdir",
                                      default=f"{cfg.get('results_dir', default='results')}"
                                              "/03_sampled_datasets")))
        comp = cfg.get("genetic_painter.compression", default="xz")
        ext = {"xz": ".xz", "bgzf": ".gz"}.get(comp, "")
        aligned = (Path(args.aligned) if args.aligned
                   else sample_dir / f"{project}.{arm}.fasta{ext}")
        metadata = (Path(args.metadata) if args.metadata
                    else sample_dir / f"{arm}_samples.csv.xz")
        scheme = args.scheme or "strategy_focal_context"
    else:
        prefix = cfg.get("genetic_painter.output_prefix", default=None)
        comp = cfg.get("genetic_painter.compression", default="xz")
        ext = {"xz": ".xz", "bgzf": ".gz"}.get(comp, "")
        aligned = Path(args.aligned) if args.aligned else Path(f"{prefix}.sequences.fasta{ext}")
        derived = cfg.ascertainment_outputs().get("allevents")
        metadata = Path(args.metadata) if args.metadata else Path(str(derived or ""))
        scheme = args.scheme or "country_17k"

    for label, f in (("sequences", aligned), ("metadata", metadata)):
        if not f or not Path(f).exists():
            sys.exit(f"ERROR: {label} not found for arm '{arm}': {f}\n"
                     f"       pass --aligned/--metadata to override.")

    # --- validate before writing anything ---------------------------------
    cols = base.get("traits", {}).get("default", {}).get("columns", [])
    if "county" not in cols:
        sys.exit("ERROR: base.yaml traits.default.columns must include 'county'.\n"
                 "       phylogas benchmark mugration reads the traits JSON as\n"
                 "       models['county'], so a build without it cannot be scored.")

    print(f"Recipe   : {pathogen_recipe.name}  (backend '{pathogen_recipe.backend}', dir {pathogen_recipe.recipe_dir})")
    print(f"Arm      : {arm}  (build '{build_name}', scheme '{scheme}')")
    print(f"Sequences: {aligned}")
    print(f"Metadata : {metadata}")

    seq_ids = _fasta_ids(aligned)
    meta_vals, meta_cols = _metadata_ids(metadata, args.column)
    if meta_vals is None:
        sys.exit(f"ERROR: {metadata} has no '{args.column}' column.\n"
                 f"       columns: {', '.join(meta_cols[:12])}"
                 f"{' ...' if len(meta_cols) > 12 else ''}")
    context = _context_ids(args.ignore_ids, cfg=cfg)
    exempt = set(seq_ids) & context
    missing = (set(seq_ids) - set(meta_vals)) - context
    denom = len(set(seq_ids)) - len(exempt)
    print(f"Join     : {denom - len(missing):,} / {denom:,} sequences have a "
          f"metadata row"
          + (f"  ({len(exempt)} context record(s) exempt)" if exempt else ""))
    if exempt and args.build_type != "all_infections":
        print(f"  note: this arm already contains {', '.join(sorted(exempt))}, "
              f"which reference_data also supplies (harmless).")
    if missing:
        print("\nSequences Nextstrain would drop:", file=sys.stderr)
        for sid in sorted(missing)[:5]:
            print(f"  {sid}", file=sys.stderr)
        if len(missing) > 5:
            print(f"  ... and {len(missing) - 5:,} more", file=sys.stderr)
        sys.exit(f"ERROR: {len(missing):,} sequences have no metadata row. "
                 f"Run:\n       phylogas check-join -f {aligned} -m {metadata}")
    if len(meta_vals) != len(set(meta_vals)):
        print(f"  note: metadata has {len(meta_vals) - len(set(meta_vals)):,} "
              f"duplicate '{args.column}' rows; Nextstrain wants one per sequence")

    # --- stage ------------------------------------------------------------
    stage_root = Path(str(cfg.get("nextstrain.stage_subdir", default="data/phylogas")))
    shared_rel = stage_root / "_shared"
    arm_rel = stage_root / arm

    try:
        ref_summary = stage_recipe_assets_and_references(
            pathogen_recipe,
            base,
            ns_dir / shared_rel,
            _stage,
            cfg=cfg,
        )
    except (FileNotFoundError, ValueError) as exc:
        sys.exit(f"ERROR: {exc}")

    print(
        f"Reference: {ref_summary.root_id}  "
        f"({ref_summary.mode}, {len(ref_summary.context_ids)} context record(s))"
    )

    aligned_rel = arm_rel / Path(aligned).name
    metadata_rel = arm_rel / Path(metadata).name
    how_a = _stage(Path(aligned), ns_dir / aligned_rel)
    how_m = _stage(Path(metadata), ns_dir / metadata_rel)
    print(f"Staged   : {ns_dir / arm_rel}  ({how_a}/{how_m})")

    # --- render -----------------------------------------------------------
    overlay: dict = {
        "inputs": [
            {"name": f"{project}_reference",
             "metadata": str(shared_rel / "references_metadata.tsv"),
             "aligned": str(shared_rel / "references_sequences.fasta")},
            {"name": build_name,
             "metadata": str(metadata_rel),
             "aligned": str(aligned_rel)},
        ],
        "builds": {
            build_name: {
                "subsampling_scheme": scheme,
                "division": division,
            },
        },
    }
    merged = _deep_merge(_retarget_shared(base, shared_rel), overlay)
    if pathogen_recipe.backend == "generic_augur" or not (merged.get("refine") or {}).get("root"):
        merged.setdefault("refine", {})
        if not merged["refine"].get("root"):
            merged["refine"]["root"] = ref_summary.root_id

    missing_shared = sorted({
        v for v in _walk_strings(merged)
        if v.startswith(str(shared_rel)) and not (ns_dir / v).exists()
    })
    if missing_shared:
        sys.exit("ERROR: config references staged shared files that are not "
                 "present:\n" + "\n".join(f"  {ns_dir / v}" for v in missing_shared)
                 + f"\n       expected from {pathogen_recipe.recipe_dir} or {pathogen_recipe.shared_dir}.")

    out = ns_dir / arm_rel / "config.yaml"
    header = (f"# Generated by `phylogas nextstrain-config` -- do not edit.\n"
              f"# recipe: {pathogen_recipe.name} ({pathogen_recipe.backend})\n"
              f"# arm: {arm}   build: {build_name}   scheme: {scheme}\n"
              f"# base: {base_path}\n")
    out.write_text(
        header + yaml.safe_dump(merged, sort_keys=False, default_flow_style=False),
        encoding="utf-8",
    )
    print(f"Wrote    : {out}")

    if pathogen_recipe.backend == "generic_augur":
        cmd = f"phylogas nextstrain-build --config {args.config} --arm {arm}"
    else:
        runner = str(cfg.get("nextstrain.runner", default="nextstrain"))
        if runner == "nextstrain":
            cmd = f"nextstrain build {ns_dir} --configfile {arm_rel / 'config.yaml'}"
        else:
            prefix = str(cfg.get("nextstrain.conda_prefix", default="") or "")
            cmd = (f"snakemake --snakefile {ns_dir / 'Snakefile'} "
                   f"--directory {ns_dir} "
                   f"--configfile {ns_dir / arm_rel / 'config.yaml'} "
                   f"--use-conda "
                   + (f"--conda-prefix {prefix} " if prefix else "")
                   + "--cores all")
    print(f"\nRun with:\n  {cmd}")
    return 0


def cmd_nextstrain_build(args) -> int:
    """Execute one Stage 04 phylodynamic build arm (`generic_augur` or `workflow_repo`)."""
    from .nextstrain_recipes import resolve_pathogen_recipe, run_generic_augur_build

    cfg = _load_config(args)
    try:
        pathogen_recipe = resolve_pathogen_recipe(
            cfg,
            _REPO_ROOT,
            recipe_override=getattr(args, "pathogen_recipe", None),
            recipe_dir_override=getattr(args, "recipe_dir", None),
            backend_override=getattr(args, "backend", None),
        )
    except (FileNotFoundError, ValueError) as exc:
        sys.exit(f"ERROR: {exc}")

    arm = (
        "all_infections"
        if args.arm == "all_infections"
        else _resolve_recipe(str(args.arm))
    )
    project = str(cfg.get("project_name", default="phylogas"))
    stage_base = _stage_base_dir(cfg, pathogen_recipe, dir_override=args.dir)
    stage_root = Path(str(cfg.get("nextstrain.stage_subdir", default="data/phylogas")))
    arm_cfg = stage_base / stage_root / arm / "config.yaml"
    if not arm_cfg.is_file() and not args.dry_run:
        sys.exit(
            f"ERROR: staged arm config not found: {arm_cfg}\n"
            f"       Run `phylogas nextstrain-config --config {args.config} ...` first."
        )

    ns_out = Path(
        str(
            args.out
            or cfg.get(
                "nextstrain.outdir",
                default=f"{cfg.get('results_dir', default='results')}/04_nextstrain_builds",
            )
        )
    ).expanduser()
    out_auspice = (
        ns_out if str(ns_out).endswith(".json") else (ns_out / arm / "auspice.json")
    )

    if pathogen_recipe.backend == "generic_augur":
        augur_bin = getattr(args, "augur", None) or cfg.get("nextstrain.augur", default=None)
        bench_dir = Path(
            str(
                cfg.get(
                    "benchmark.outdir",
                    default=f"{cfg.get('results_dir', default='results')}/05_benchmarks",
                )
            )
        ).expanduser()
        cand_variants = bench_dir / "allevents_variants.csv.xz"
        variants_csv = cand_variants if cand_variants.is_file() else None
        try:
            return run_generic_augur_build(
                stage_root_dir=stage_base,
                arm_config_path=arm_cfg,
                out_auspice_path=out_auspice,
                build_results_dir=stage_base / "results" / f"{project}_{arm}",
                variants_csv=variants_csv,
                threads=int(args.threads or 4),
                augur_bin=str(augur_bin) if augur_bin else None,
                dry_run=bool(args.dry_run),
            )
        except (FileNotFoundError, ValueError) as exc:
            sys.exit(f"ERROR: {exc}")

    # workflow_repo execution
    rel_cfg = stage_root / arm / "config.yaml"
    runner = str(cfg.get("nextstrain.runner", default="nextstrain"))
    threads = str(max(1, int(args.threads or 4)))
    for stale in (
        "results/combined_sequences_for_subsampling.fasta.xz",
        "results/combined_metadata.tsv.xz",
        "results/index.tsv.xz",
    ):
        p = stage_base / stale
        if p.exists() and not args.dry_run:
            p.unlink(missing_ok=True)

    if runner == "nextstrain":
        cmd = [
            "nextstrain", "build", str(stage_base),
            "--configfile", str(rel_cfg),
            "--cores", threads, "--rerun-incomplete", "--nolock",
        ]
    else:
        prefix = str(cfg.get("nextstrain.conda_prefix", default="") or "")
        cmd = [
            "snakemake",
            "--snakefile", str(stage_base / "Snakefile"),
            "--directory", str(stage_base),
            "--configfile", str(stage_base / rel_cfg),
            "--use-conda",
        ]
        if prefix:
            cmd += ["--conda-prefix", prefix]
        cmd += ["--cores", threads, "--rerun-incomplete", "--nolock"]

    rc = _run(cmd, args.dry_run)
    if rc != 0 or args.dry_run:
        return rc

    src_json = (
        stage_base
        / "auspice"
        / f"{pathogen_recipe.auspice_json_prefix}_{project}_{arm}.json"
    )
    if not src_json.is_file():
        sys.exit(f"ERROR: expected workflow output not found: {src_json}")
    out_auspice.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_json, out_auspice)
    print(f"Copied   : {src_json} -> {out_auspice}")
    return 0


# --------------------------------------------------------------------------
# phylogas run  (Snakemake driver)
# --------------------------------------------------------------------------
def cmd_run(args) -> int:
    """Run the whole pipeline via Snakemake."""
    if shutil.which("snakemake") is None:
        sys.exit(
            "ERROR: snakemake is not on PATH.\n"
            "  mamba env create -f environment.yml && conda activate phylogas_env"
        )
    snakefile = Path(args.snakefile) if args.snakefile else Path("Snakefile")
    if not snakefile.is_file():
        sys.exit(f"ERROR: Snakefile not found: {snakefile}")

    cmd = ["snakemake", "--snakefile", str(snakefile), "--configfile", str(args.config)]
    cmd += ["--cores", str(args.cores)]
    if args.profile:
        cmd += ["--profile", args.profile]
    if args.dry_run:
        cmd.append("--dry-run")
    if args.until:
        cmd += ["--until", args.until]
    cmd += args.extra
    return _run(cmd, dry_run=False)


# --------------------------------------------------------------------------
# phylogas validate-config
# --------------------------------------------------------------------------
def cmd_validate_config(args) -> int:
    """Load the config, expand placeholders, and report which inputs exist."""
    cfg = _load_config(args)
    print(f"Config OK: {cfg}")

    # The fix for each missing file. One generic hint used to cover them all
    # ("fetch-data --with-simulations"), which was wrong for every row but
    # one -- including when the simulations were already present.
    st = str(cfg.get("population.state", default="va") or "va").lower()
    cfg_flag = f" --config {args.config}" if getattr(args, "config", None) else ""
    fixes = {
        "training sequences":
            f"phylogas fetch-data --states {st} --with-training-sequences{cfg_flag}",
        # prep-seeds, not fetch-data --with-seeds: it writes into
        # seeds.output_folder, which is where the Snakefile's paint rule
        # looks. fetch-data writes <data_dir>/<state>/seeds, which only the
        # CLI's fallback search finds.
        "seed FASTA":
            f"phylogas prep-seeds{cfg_flag} --state {_state_name(cfg)} --seed-mode",
        "reference FASTA": "restore data/reference/reference.fasta from the repository",
        "EpiHiper transmission log":
            f"phylogas fetch-data --states {st} --with-simulations{cfg_flag}",
        "demographics (derived)": f"phylogas fetch-data --states {st}{cfg_flag}",
        "county FIPS lookup": "restore data/county_fips.csv from the repository",
    }
    # Outputs of an earlier stage, not inputs to fetch: `phylogas run` builds
    # them (rule train_entropy) from the training sequences.
    built = {"entropy thresholds", "probability matrix"}
    checks = [
        ("genetic_painter.entropy_thresholds", "entropy thresholds"),
        ("genetic_painter.probability_matrix", "probability matrix"),
        ("genetic_painter.reference_fasta", "reference FASTA"),
    ]
    # What counts as the ABM input depends on the platform: EpiHiper's log IS
    # its output, while a platform that needs ingesting has its own output as
    # the input and the log as a derived artefact.
    #
    # Reported rather than raised: this command exists to tell the user what is
    # wrong with their config, so an unsupported abm.type is a finding, not a
    # traceback. Config.load only validates the key when it has to resolve the
    # calendar from it, so this is the first check for many configs.
    try:
        _platform = _abm.platform(cfg)
    except _abm.AbmError as exc:
        sys.exit(f"ERROR: {exc}")
    if _abm.needs_ingest(cfg):
        checks.append(("escape.run_dir", f"{_platform} run directory"))
        fixes[f"{_platform} run directory"] = (
            f"point escape.run_dir at the {_platform} run directory "
            f"(the one holding tree.parquet)")
        _log_label = f"{_platform} transmission log (derived)"
        checks.append((None, _log_label, _abm.transmission_log(cfg)))
        built.add(_log_label)
        fixes[_log_label] = f"phylogas ingest-abm{cfg_flag}"
    else:
        checks.append(("epihiper.output_csv", "EpiHiper transmission log"))
    checks += [
        ("population.demographics_file", "demographics (derived)"),
        ("population.fips_file", "county FIPS lookup"),
    ]
    missing = []
    pending = []
    print("\nInput files:")

    seed_mode = str(cfg.get("seeds.mode", default="clustertracker") or "clustertracker").strip().lower()
    if seed_mode == "local_fasta":
        by_root = cfg.get("seeds.source_fasta_by_root_source", default=None)
        has_local_pool = False
        if cfg.get("seeds.source_fasta", default=None):
            checks.append(("seeds.source_fasta", "donor seed FASTA (local_fasta)"))
            fixes["donor seed FASTA (local_fasta)"] = "point seeds.source_fasta at an aligned donor FASTA"
            has_local_pool = True
        if isinstance(by_root, dict) and by_root:
            for rk, rv in sorted(by_root.items()):
                if rv:
                    lbl = f"donor seed pool '{rk}'"
                    checks.append((None, lbl, rv))
                    fixes[lbl] = f"point seeds.source_fasta_by_root_source.{rk} at an aligned donor FASTA (or run phylogas extract-auspice-msa)"
                    has_local_pool = True
        if has_local_pool:
            built.add("seed FASTA")
        dmeta = cfg.get("seeds.donor_metadata", default=None)
        if dmeta and str(dmeta).strip().lower() not in ("", "none", "off", "false"):
            checks.append(("seeds.donor_metadata", "donor seed metadata"))
            fixes["donor seed metadata"] = (
                "run `phylogas extract-auspice-msa` (or point seeds.donor_metadata at a strain/date TSV)"
            )
        samp_cfg = str(cfg.get("seeds.sampling", default="cycle") or "cycle").strip().lower()
        if samp_cfg not in ("cycle", "random", "shuffle"):
            sys.exit(
                f"ERROR: seeds.sampling is {samp_cfg!r}; "
                "expected 'cycle', 'random', or 'shuffle'."
            )
        dmode = str(cfg.get("seeds.donor_date_mode", default="") or "").strip().lower()
        if dmode not in ("", "off", "auto", "window", "sliding"):
            sys.exit(
                f"ERROR: seeds.donor_date_mode is {dmode!r}; "
                "expected 'off', 'window', or 'sliding'."
            )
        dmin = str(cfg.get("seeds.donor_date_min", default="") or "").strip()
        dmax = str(cfg.get("seeds.donor_date_max", default="") or "").strip()
        dmin_auto = dmin.lower() in ("", "auto", "none", "off", "false")
        dmax_auto = dmax.lower() in ("", "auto", "none", "off", "false")
        if not dmin_auto or not dmax_auto or dmode in ("window", "sliding"):
            import datetime as _dt

            try:
                dt_lo = None if dmin_auto else _dt.date.fromisoformat(dmin[:10])
                dt_hi = None if dmax_auto else _dt.date.fromisoformat(dmax[:10])
            except ValueError as exc:
                sys.exit(f"ERROR: invalid seeds.donor_date_min/max (expected YYYY-MM-DD or 'auto'): {exc}")
            if dt_lo and dt_hi and dt_lo > dt_hi:
                sys.exit(
                    f"ERROR: seeds.donor_date_min ({dmin}) is after seeds.donor_date_max ({dmax})."
                )
            eff_dmode = dmode if dmode in ("window", "sliding") else ("window" if (dt_lo or dt_hi) else "off")
            if eff_dmode != "off":
                win_d = int(cfg.get("seeds.donor_window_days", default=21) or 21)
                mwin_raw = cfg.get("seeds.donor_max_window_days", default=None)
                mwin_d = (
                    max(win_d, int(mwin_raw))
                    if mwin_raw not in (None, "", "auto", "none", "off", "false")
                    else 2 * win_d
                )
                if eff_dmode == "sliding":
                    sh_note = f", shoulder ±{mwin_d}d" if (samp_cfg == "shuffle" and mwin_d > win_d) else ""
                    w_extra = f" (±{win_d}d{sh_note}, sampling={samp_cfg})"
                else:
                    w_extra = f" (sampling={samp_cfg})"
                shown_lo = dmin if not dmin_auto else ("auto" if eff_dmode == "sliding" else "-inf")
                shown_hi = dmax if not dmax_auto else ("+sim_span" if eff_dmode == "sliding" else "+inf")
                print(
                    f"  [info] {'donor date filter':32s} {eff_dmode} "
                    f"[{shown_lo} .. {shown_hi}]{w_extra}"
                )

    # Resolved rather than looked up directly: these are produced under one
    # config key and read under another (see _seed_fasta_path).
    seed_found, seed_where = _seed_fasta_path(cfg)
    train_found, train_target = _training_fasta_path(cfg)
    for label, found, shown, note in (
        ("training sequences", train_found, train_target, None),
        ("seed FASTA", seed_found,
         seed_found or cfg.get("genetic_painter.seed_fasta", default=None),
         None if seed_where == "genetic_painter.seed_fasta" else seed_where),
    ):
        if found is not None:
            print(f"  [okay] {label:32s} {found}")
            if note:
                print(f"         (found via {note})")
        elif shown is None:
            print(f"  [ -- ] {label:32s} (not configured)")
        elif label in built:
            print(f"  [todo] {label:32s} {shown}")
            pending.append(label)
        else:
            print(f"  [MISS] {label:32s} {shown}")
            missing.append(label)
    for entry in checks:
        # A third element is an already-resolved path, for an artefact whose
        # location is computed rather than read from one config key (the
        # derived transmission log).
        key, label = entry[0], entry[1]
        raw = entry[2] if len(entry) > 2 else cfg.get(key, default=None)
        if raw is None:
            print(f"  [ -- ] {label:32s} (not configured)")
            continue
        found = cfg.resolve_variant(raw)
        if found is None and label in built:
            print(f"  [todo] {label:32s} {raw}")
            pending.append(label)
        elif found is None:
            print(f"  [MISS] {label:32s} {raw}")
            missing.append(label)
        elif str(found) != str(Path(str(raw)).expanduser()):
            # Same file, different compression extension than configured.
            print(f"  [okay] {label:32s} {found}")
            print(f"         (config says {raw})")
        else:
            print(f"  [okay] {label:32s} {raw}")

    # --- benchmark inputs, with auto-resolution ---------------------------
    print("\nBenchmarking inputs:")
    seed_pairing_cfg = str(cfg.get("genetic_painter.seed_pairing", default="day") or "day").strip().lower()
    if seed_pairing_cfg not in ("day", "bipartite", "positional"):
        sys.exit(
            f"ERROR: genetic_painter.seed_pairing is {seed_pairing_cfg!r}; "
            "expected 'day', 'bipartite', or 'positional'."
        )
    vsrc_cfg = str(cfg.get("benchmark.variant_source", default="schedule") or "schedule").strip().lower()
    if vsrc_cfg not in ("schedule", "simulation", "seed"):
        sys.exit(
            f"ERROR: benchmark.variant_source is {vsrc_cfg!r}; "
            "expected 'schedule', 'simulation', or 'seed'."
        )
    print(f"  [info] {'seed pairing':32s} {seed_pairing_cfg}")
    print(f"  [info] {'variant_benchmark source':32s} {vsrc_cfg}")
    if seed_pairing_cfg == "bipartite" and vsrc_cfg == "schedule":
        from .config import resolve_generated_schedule_path

        gen_sched = resolve_generated_schedule_path(cfg)
        raw_vsched = str(cfg.get("benchmark.variant_schedule", default="") or "").strip()
        raw_ssched = str(cfg.get("genetic_painter.seed_schedule", default="") or "").strip()
        same_sched = bool(
            gen_sched
            or (raw_ssched and raw_vsched and os.path.normpath(raw_ssched) == os.path.normpath(raw_vsched))
        )
        if same_sched:
            print(
                "  [note] Both `genetic_painter.seed_pairing: bipartite` and "
                "`benchmark.variant_source: schedule` are active against the same schedule.\n"
                "         To drive `variant_benchmark` directly from the bipartite-paired "
                "founder sequences (avoiding a second independent bipartite match), set:\n"
                "           benchmark.variant_source: \"seed\"\n"
                "         (Keep `variant_source: schedule` only when overlaying a different "
                "counterfactual prevalence schedule.)"
            )
    for key, kind, label in (
        ("benchmark.allevents", "allevents", "all-events (ABM truth)"),
        ("benchmark.truth_mugration", "mugration", "mugration truth"),
    ):
        path, why = cfg.resolve_benchmark_input(key, kind)
        if path is None:
            print(f"  [ -- ] {label:32s} skipped -- {why}")
        else:
            import datetime as _dt
            age = _dt.datetime.now() - _dt.datetime.fromtimestamp(path.stat().st_mtime)
            hrs = age.total_seconds() / 3600
            when = f"{hrs:.0f}h ago" if hrs < 48 else f"{hrs/24:.0f}d ago"
            print(f"  [okay] {label:32s} {path}")
            print(f"         {path.stat().st_size/1048576:.1f} MB, modified {when}  [{why}]")

    if pending:
        print(f"\n[todo] {', '.join(pending)}: built by `phylogas run` "
              f"(or `phylogas train{cfg_flag}`) from the training sequences.")
    if missing:
        print(f"\n{len(missing)} configured input(s) are missing:")
        for label in missing:
            fix = fixes.get(label, "see config.template.yaml for this key")
            print(f"  {label:32s} {fix}")
        return 1
    print("\nAll configured inputs are present.")
    return 0


# --------------------------------------------------------------------------
# phylogas fetch-data
# --------------------------------------------------------------------------
def cmd_build_demographics(args) -> int:
    """Join the population files into the painter's demographics table.

    The file the config calls `demographics_file` is NOT the EpiHiper
    persontrait file: it is this derived join. See the module docstring of
    phylogas.popprep.merge_persontrait for why.
    """
    from .popprep.merge_persontrait import build_demographics

    build_demographics(
        persontrait=args.persontrait,
        person=args.person,
        fips=args.fips,
        out=args.out,
        household=args.household,
        residence=args.residence,
    )
    return 0


_STATE_NAMES = {"va": "Virginia", "ca": "California", "ga": "Georgia",
                "ma": "Massachusetts", "mn": "Minnesota", "wa": "Washington"}


# --------------------------------------------------------------------------
# Derived input locations
#
# Several stages write a file under one config key and are read back under
# another: `prep-seeds` writes into `seeds.output_folder`, `fetch-data
# --with-seeds` writes into <data_dir>/<state>/seeds, and the painter reads
# `genetic_painter.seed_fasta`. Rather than have a producer rewrite the user's
# config, the readers resolve the configured key first and then fall back to
# the places the producers actually write to.
# --------------------------------------------------------------------------
def _sanitize_pango(pango) -> str:
    """Match seq_prep.py's filename sanitisation of a lineage name."""
    return str(pango).split(",")[0].strip().replace(".", "_").replace("/", "_")


def _state_name(cfg, args=None) -> str:
    """Full state name as seq_prep.py expects it (e.g. 'Virginia')."""
    name = _cfg_or_flag(cfg, "population.state_name", getattr(args, "state", None), None)
    if name:
        return str(name)
    code = str(_cfg_or_flag(cfg, "population.state", None, "va")).lower()
    return _STATE_NAMES.get(code, code)


def _seed_fasta_path(cfg, args=None):
    """Locate the seed FASTA. Returns ``(path_or_None, note)``.

    ``note`` says where it came from, so `status` can report a file that was
    found somewhere other than the configured key.
    """
    raw = cfg.get("genetic_painter.seed_fasta", default=None)
    if raw is not None:
        found = cfg.resolve_variant(raw)
        if found is not None:
            return found, "genetic_painter.seed_fasta"

    seed_mode = str(cfg.get("seeds.mode", default="clustertracker") or "clustertracker").strip().lower()
    if seed_mode == "local_fasta":
        return None, "genetic_painter.seed_fasta" if raw is not None else "not configured"

    state = _state_name(cfg, args)
    pango = _sanitize_pango(_cfg_or_flag(cfg, "variant.pango", None, "B.1.617.2"))
    stem = f"{state.replace(' ', '_')}_{pango}_seed_sequences.fasta"

    data_dir = str(cfg.get("data_dir", default="data"))
    code = str(cfg.get("population.state", default="va")).lower()
    for folder, note in (
        (cfg.get("seeds.output_folder", default=None), "seeds.output_folder"),
        (f"{data_dir}/{code}/seeds", "fetch-data --with-seeds output"),
        (f"{data_dir}/importations/sequences", "bundled importations folder"),
    ):
        if not folder:
            continue
        found = cfg.resolve_variant(Path(str(folder)) / stem)
        if found is not None:
            return found, note

    # Nothing on disk: report the configured target if there is one, so the
    # caller can print a meaningful path.
    return None, "genetic_painter.seed_fasta" if raw is not None else "not configured"


def _training_window(cfg):
    """``(date_from, date_to)`` for the bulk training-sequence download.

    Defaults to `training.days` from the painter's start date (the painted
    span, num_ticks, when that is unset). A mutational model is often better trained on a window that
    starts earlier than the simulation; set ``training.date_from`` /
    ``training.date_to`` explicitly to do that.
    """
    import datetime as _dt

    d_from = cfg.get("training.date_from", default=None)
    d_to = cfg.get("training.date_to", default=None)
    if d_from and d_to:
        return str(d_from), str(d_to)

    start = cfg.get("genetic_painter.start_date", default=None)
    # training.days sets the window's length from the painted start, so the
    # model can be trained on more of the wave than is painted. Unset, the
    # window is the painted span (num_ticks), as before.
    days = cfg.get("training.days", default=None) or cfg.get(
        "genetic_painter.num_ticks", default=None)
    if not start:
        return (str(d_from) if d_from else None, str(d_to) if d_to else None)
    s = _dt.date.fromisoformat(str(start))
    e = s + _dt.timedelta(days=int(days)) if days else None
    return (str(d_from) if d_from else s.isoformat(),
            str(d_to) if d_to else (e.isoformat() if e else None))


def _bulk_output_name(state, pango, d_from, d_to, include_sublineages=True) -> str:
    """The filename seq_prep.py's bulk mode writes, so callers can find it."""
    stem = f"{str(state).replace(' ', '_')}_{_sanitize_pango(pango)}"
    span = f"{d_from}_{d_to}" if d_from and d_to else "all-dates"
    name = f"{stem}_{span}.fasta"
    return name if include_sublineages else name.replace(".fasta", "_exact.fasta")


def _compress_file(src: Path, dst: Path) -> None:
    """Compress `src` to `dst` (.xz or .gz) and remove `src`.

    Uses the multi-threaded `xz` binary when present; the stdlib otherwise.
    Written to a temporary name first so an interrupted run never leaves a
    truncated file under the real name.
    """
    tmp = dst.with_name(dst.name + ".part")
    if dst.suffix == ".xz" and shutil.which("xz"):
        with open(tmp, "wb") as out:
            subprocess.run(["xz", "-T0", "-6", "-c", str(src)], stdout=out, check=True)
    else:
        import gzip
        import lzma
        opener = (lambda p: lzma.open(p, "wb", preset=6)) if dst.suffix == ".xz" \
            else (lambda p: gzip.open(p, "wb", compresslevel=6))
        with open(src, "rb") as fin, opener(tmp) as fout:
            shutil.copyfileobj(fin, fout, 1 << 20)
    tmp.replace(dst)
    src.unlink()


def _training_fasta_path(cfg, args=None):
    """Locate the bulk training alignment. Returns ``(found_or_None, target)``.

    ``target`` is where `fetch-data --with-training-sequences` would put it:
    the configured ``genetic_painter.align_fasta`` if set, otherwise a name
    derived the way seq_prep.py's bulk mode names its output.
    """
    raw = cfg.get("genetic_painter.align_fasta", default=None)
    if raw is not None:
        return cfg.resolve_variant(raw), Path(str(raw)).expanduser()

    state = _state_name(cfg, args).replace(" ", "_")
    pango = _sanitize_pango(_cfg_or_flag(cfg, "variant.pango", None, "B.1.617.2"))
    d_from, d_to = _training_window(cfg)
    span = f"{d_from}_{d_to}" if d_from and d_to else "all-dates"
    data_dir = str(cfg.get("data_dir", default="data"))
    target = Path(f"{data_dir}/training_sequences/{state}_{pango}_{span}.fasta")
    return cfg.resolve_variant(target), target


def cmd_fetch_data(args) -> int:
    """Download the synthetic population files from the UVA Dataverse."""
    from . import sources as dv

    cfg = _load_config(args) if args.config else None
    dest_root = Path(_cfg_or_flag(cfg, "data_dir", args.dest, "data"))
    states = args.states or ([cfg.get("population.state", default="va")] if cfg else ["va"])
    states = [s.lower() for s in states]

    unknown = [s for s in states if s not in dv.CORE_FILES]
    if unknown:
        sys.exit(
            f"ERROR: no Dataverse deposit registered for: {', '.join(unknown)}\n"
            f"       Known states: {', '.join(sorted(dv.CORE_FILES))}"
        )

    plan = dv.file_plan(states, with_epihiper_inputs=args.with_epihiper_inputs)
    total_mb = sum(mb for *_, mb, _ in plan)

    print(f"Destination : {dest_root.resolve()}")
    print(f"States      : {', '.join(states)}")
    for st in states:
        rec = dv.population_record(st)
        print(f"  {st}: https://doi.org/{rec[1]}")
    print(f"\nFiles to fetch ({len(plan)}, {total_mb / 1024:.2f} GB compressed):")
    for st, name, url, mb, md5 in plan:
        print(f"  {mb:9.1f} MB  {name}")
    if not args.with_epihiper_inputs:
        skipped = sum(
            mb for st in states for mb, _ in dv.EPIHIPER_INPUT_FILES.get(st, {}).values()
        )
        print(f"\n  (skipping {skipped / 1024:.2f} GB of EpiHiper contact networks;")
        print( "   nothing in PhyloGAS reads them. Use --with-epihiper-inputs if you")
        print( "   intend to run the ABM yourself.)")

    sim_plan = dv.simulation_plan(states) if args.with_simulations else []
    if args.with_simulations:
        missing_sim = [s for s in states if s not in dv.SIMULATION_FILES]
        print(f"\nEpiHiper simulation replicates (Zenodo {dv.ZENODO_DOI}):")
        for _st, key, _url, mb, _md5 in sim_plan:
            print(f"  {mb:9.1f} MB  {key}")
        if missing_sim:
            print(f"  (no replicate published for: {', '.join(missing_sim)})")
        total_mb += sum(mb for *_, mb, _ in sim_plan)
    else:
        avail = [s for s in states if s in dv.SIMULATION_FILES]
        if avail:
            sim_mb = sum(dv.SIMULATION_FILES[s][1] for s in avail)
            print(f"\n  (skipping {sim_mb / 1024:.2f} GB of EpiHiper simulation output;")
            print( "   add --with-simulations to fetch the transmission networks that")
            print( "   `phylogas paint` consumes.)")

    # Training sequences for the mutational model (Cov-Spectrum bulk mode).
    # seq_prep.py's bulk path is independent of --seed_mode: it queries
    # Cov-Spectrum over a date range and writes one FASTA, which `train` reads
    # as genetic_painter.align_fasta.
    if args.with_training_sequences:
        if cfg is None:
            print("\nERROR: --with-training-sequences needs --config to know the "
                  "date range and the target path.", file=sys.stderr)
            return 1
        found, target = _training_fasta_path(cfg, args)
        d_from, d_to = _training_window(cfg)
        print(f"\nTraining sequences (Cov-Spectrum bulk mode):")
        print(f"  target: {target}")
        if d_from and d_to:
            src = ("training.date_from/date_to" if cfg.get("training.date_from", default=None)
                   else "genetic_painter.start_date + training.days; set "
                        "training.date_from/date_to for exact dates")
            print(f"  window: {d_from} .. {d_to}   ({src})")
        else:
            print("  window: all dates (no training window or start_date configured)")
        if found is not None:
            print(f"  already present: {found}")

    if args.dry_run:
        print("\n--dry-run: nothing downloaded.")
        return 0

    for st, name, url, _mb, md5 in plan:
        state_dir = dest_root / st
        state_dir.mkdir(parents=True, exist_ok=True)
        target = state_dir / name
        plain = target.with_suffix("")
        if plain.exists():
            print(f"    exists (decompressed), skipping: {plain.name}")
            continue
        try:
            dv.download_url(url, target, expect_md5=None if args.no_verify else md5)
        except SystemExit:
            raise
        except Exception as exc:
            print(f"    ERROR downloading {name}: {exc}", file=sys.stderr)
            return 1
        if args.decompress:
            dv.decompress_xz(target, keep=args.keep_compressed)

    # EpiHiper simulation replicates (Zenodo).
    for st, key, url, _mb, md5 in sim_plan:
        state_dir = dest_root / st
        state_dir.mkdir(parents=True, exist_ok=True)
        try:
            dv.download_url(url, state_dir / key, expect_md5=None if args.no_verify else md5)
        except SystemExit:
            raise
        except Exception as exc:
            print(f"    ERROR downloading {key}: {exc}", file=sys.stderr)
            return 1

    # USDA rural-urban continuum codes. TwinSampler bundles the 2023 table;
    # this fetches the agency's current file for use via population.rucc_file.
    if args.with_rucc:
        dest_root.mkdir(parents=True, exist_ok=True)
        target = dest_root / dv.RUCC_FILENAME
        print(f"\nFetching RUCC codes from USDA ERS ...")
        try:
            dv.download_url(dv.RUCC_URL, target, expect_md5=None)
            print(f"    To use it, set population.rucc_file: {target}")
            print(f"    NOTE: USDA revises this file in place, so no checksum is")
            print(f"          pinned. Re-running an old analysis against a refreshed")
            print(f"          file may not reproduce; see data/README.md.")
        except Exception as exc:
            print(f"    ERROR fetching RUCC: {exc}", file=sys.stderr)

    # Seed sequences (Cov-Spectrum). Public data, so no redistribution
    # constraint; fetched on demand rather than committed.
    if args.with_seeds:
        for st in states:
            print(f"\nFetching seed sequences for {st} ...")
            seed_dir = dest_root / st / "seeds"
            seed_dir.mkdir(parents=True, exist_ok=True)
            sub = _cfg_or_flag(cfg, "variant.include_sublineages", args.include_sublineages, True)
            seed_cmd = [
                sys.executable, "-u", str(_PKG / "seqprep" / "seq_prep.py"),
                "--state", _STATE_NAMES.get(st, st),
                "--pango", str(_cfg_or_flag(cfg, "variant.pango", args.pango, "B.1.617.2")),
                "--output_folder", str(seed_dir),
                "--outlier_method", str(_cfg_or_flag(cfg, "seeds.outlier_method", None, "chaining")),
                "--seed_mode",
                "--include_sublineages" if sub else "--no_include_sublineages",
            ]
            if _cfg_or_flag(cfg, "seeds.insecure_download", args.insecure_download, False):
                seed_cmd.append("--insecure_download")
            if _run(seed_cmd) != 0:
                print(f"    WARNING: seed acquisition failed for {st}", file=sys.stderr)

    # Training sequences: the download itself (plan printed further up).
    if args.with_training_sequences:
        found, target = _training_fasta_path(cfg, args)
        d_from, d_to = _training_window(cfg)
        if found is None:   # already reported as present in the plan above
            print(f"\nFetching training sequences for {_state_name(cfg, args)} ...")
            target.parent.mkdir(parents=True, exist_ok=True)
            state = _state_name(cfg, args)
            pango = str(_cfg_or_flag(cfg, "variant.pango", args.pango, "B.1.617.2"))
            sub = _cfg_or_flag(cfg, "variant.include_sublineages",
                               args.include_sublineages, True)
            bulk_cmd = [
                sys.executable, "-u", str(_PKG / "seqprep" / "seq_prep.py"),
                "--state", state,
                "--pango", pango,
                "--output_folder", str(target.parent),
                "--include_sublineages" if sub else "--no_include_sublineages",
            ]
            if d_from and d_to:
                bulk_cmd += ["--date_from", d_from, "--date_to", d_to]
            rc = _run(bulk_cmd)
            produced_any = (target.parent / _bulk_output_name(
                state, pango, d_from, d_to, sub)).exists()
            if rc != 0 or not produced_any:
                # Loud and non-zero: the run cannot proceed without this, and
                # a silent miss only surfaced later as "training sequences
                # missing" from validate-config.
                print("\n    ERROR: no training alignment was downloaded.",
                      file=sys.stderr)
                print(f"    Expected: {target}", file=sys.stderr)
                print("    Usually the node has no route to Cov-Spectrum, or the "
                      "state/lineage/date window returned nothing.", file=sys.stderr)
                print(f"    Retry from a machine with internet access:\n"
                      f"      phylogas fetch-data --config {args.config or 'config.yaml'} "
                      f"--states {','.join(states)} --with-training-sequences",
                      file=sys.stderr)
                return 1
            else:
                # Bulk mode names its own output; move it onto the configured
                # align_fasta path so `train` finds it without config edits.
                produced = target.parent / _bulk_output_name(state, pango, d_from, d_to, sub)
                if produced.exists():
                    # Bulk mode writes plain FASTA, which is large and highly
                    # redundant. Compress it onto the configured name (adding
                    # .xz if the config names a plain file): `train` reads
                    # .xz directly and every lookup tolerates the suffix.
                    final = (target if target.suffix in (".xz", ".gz")
                             else Path(str(target) + ".xz"))
                    before = produced.stat().st_size
                    _compress_file(produced, final)
                    print(f"    {produced.name} -> {final}  "
                          f"({before / 1e6:,.0f} MB -> {final.stat().st_size / 1e6:,.0f} MB)")
                    print(f"            (genetic_painter.align_fasta, which "
                          f"`phylogas train` reads)")
                if cfg.get("genetic_painter.align_fasta", default=None) is None:
                    print(f"    NOTE: set genetic_painter.align_fasta to {target}")

    # Build the demographics table the pipeline actually reads.
    if args.build_demographics:
        fips = args.fips or _find_fips(dest_root)
        if fips is None:
            print(
                "\nWARNING: no county FIPS lookup found; skipping demographics build.\n"
                "         Pass --fips <county_fips.csv>, or place it at data/county_fips.csv",
                file=sys.stderr,
            )
        else:
            for st in states:
                print(f"\nBuilding demographics for {st} ...")
                d = dest_root / st
                out = d / f"{st}_2_4_0_demographics.csv"
                if out.exists():
                    print(f"  exists, skipping: {out.name}")
                    continue
                try:
                    from .popprep.merge_persontrait import build_demographics
                    build_demographics(
                        persontrait=str(_pick(d, f"{st}_persontrait_epihiper.txt")),
                        person=str(_pick(d, f"{st}_person.csv")),
                        household=str(_pick(d, f"{st}_household.csv")),
                        residence=str(_pick(d, f"{st}_residence_locations.csv")),
                        fips=str(fips),
                        out=str(out),
                    )
                except SystemExit as exc:
                    print(f"  demographics build failed: {exc}", file=sys.stderr)

    # Only name what is actually absent. RUCC is not listed: TwinSampler
    # bundles it, and an explicitly configured override is checked by
    # Snakemake as an input.
    outstanding = []
    if not args.with_simulations:
        outstanding.append("- EpiHiper simulation replicates    (--with-simulations)")
    if cfg is not None:
        found, target = _training_fasta_path(cfg, args)
        if found is None and not args.with_training_sequences:
            outstanding.append(
                "- training sequences for the mutational model "
                "(--with-training-sequences)")
    if outstanding:
        print("\nStill required from elsewhere (see docs/data_acquisition.md):")
        for line in outstanding:
            print(f"  {line}")
    print(f"\nVerify with:  phylogas validate-config --config {args.config or 'config.yaml'}")
    return 0


def _pick(d: Path, stem: str) -> Path:
    """Return the decompressed file if present, else the .xz (pandas reads both)."""
    plain = d / stem
    return plain if plain.exists() else d / (stem + ".xz")


def _find_fips(root: Path):
    for cand in (root / "county_fips.csv", root / "Data" / "county_fips.csv",
                 Path("data/county_fips.csv")):
        if cand.exists():
            return cand
    return None


# --------------------------------------------------------------------------
# parser
# --------------------------------------------------------------------------
# --------------------------------------------------------------------------
# phylogas benchmark / compare-strategies
# --------------------------------------------------------------------------
def cmd_benchmark(args) -> int:
    """Score inferred phylodynamics against the simulation's ground truth."""
    # Imported per branch, not up front: `benchmark clock` needs neither
    # networkx nor the mugration machinery, and requiring them would make a
    # clock estimate impossible in an environment that only has augur.
    if args.what == "truth":
        from .benchmark.truth_runner import score_samples
        score_samples(
            samples_globs=args.samples, infections=args.infections,
            linelist=args.linelist, date_field=args.date_field,
            out_csv=args.out, stride_weeks=args.stride_weeks,
            population=args.population, start_date=args.start_date,
            min_pool=args.min_pool, stratifiers=args.stratifiers,
            ht_prevalence=args.ht_prevalence,
            ht_strata=args.ht_strata,
            ht_max_weight=args.ht_max_weight,
            ht_oracle=args.ht_oracle,
        )
    elif args.what == "mugration":
        from .benchmark import runner
        runner.benchmark_mugration(
            truth_json=args.truth, samples=args.samples, infections=args.infections,
            out_csv=args.out, state_col=args.state_col,
            duration_years=args.duration_years, save_matrices=args.save_matrices,
        )
    elif args.what == "sequence":
        from .benchmark import runner
        runner.benchmark_sequence(
            painted_fasta=args.painted, infections=args.infections,
            out_csv=args.out, max_pairs=args.max_pairs,
            days_per_tick=args.days_per_tick, gi_window=args.gi_window,
        )
    elif args.what == "compare":
        from .benchmark import runner
        runner.benchmark_compare(
            truth_json=args.truth, simulated_json=args.simulated,
            augur_json=args.augur, out_csv=args.out, state_col=args.state_col,
        )
    elif args.what == "clock":
        return _benchmark_clock(args)
    elif args.what == "contrasts":
        return _benchmark_contrasts(args)
    elif args.what == "canonical":
        return _benchmark_canonical(args)
    elif args.what == "detection":
        from .benchmark.detection import benchmark_detection
        benchmark_detection(
            samples_globs=args.samples,
            infections=args.infections,
            linelist=args.linelist,
            target_col=args.target_col,
            date_field=args.date_field,
            start_date=args.start_date,
            min_pool=args.min_pool,
            min_chain_size=args.min_chain_size,
            stratum_cols=args.stratum_cols,
            metro_rucc_max=args.metro_rucc_max,
            alpha=args.alpha,
            out_csv=args.out,
            out_events_csv=args.out_events,
        )
    elif args.what == "phylogeny":
        return _benchmark_phylogeny(args)
    elif args.what == "outbreaks":
        return _benchmark_outbreaks(args)
    return 0


def _resolve_state_paths(args):
    cfg = _load_config(args)
    state = str(cfg.get("population.state", default="va"))
    results_dir = Path(str(cfg.get("results_dir", default=f"results/{state}_delta_wave")))
    bench_dir = Path(str(cfg.get("benchmark.outdir", default=str(results_dir / "05_benchmarks"))))
    bench_dir.mkdir(parents=True, exist_ok=True)
    infections = Path(getattr(args, "infections", None) or (bench_dir / "allevents_variants.csv.xz"))
    if not infections.exists():
        fb = cfg.ascertainment_outputs().get("allevents")
        if fb and Path(fb).exists():
            infections = Path(fb)
    comp = str(cfg.get("genetic_painter.compression", default="xz") or "xz")
    ext = {"xz": ".xz", "bgzf": ".gz"}.get(comp, "")
    prefix = str(cfg.get("genetic_painter.output_prefix", default=str(results_dir / "01_synthetic_genomes" / f"{state}_delta_wave")))
    painted_fasta = Path(f"{prefix}.sequences.fasta{ext}")
    ref_fasta = Path(str(cfg.get("genetic_painter.reference_fasta", default="data/reference/reference.fasta")))
    linelist = Path(str(cfg.get("ascertainment.output", default=str(results_dir / "02_simulated_linelists/linelist.csv.xz"))))
    builds_dir = Path(str(cfg.get("nextstrain.outdir", default=str(results_dir / "04_nextstrain_builds"))))
    ncov_dir = Path(str(cfg.get("nextstrain.dir", default=str(results_dir / "ncov"))))
    return cfg, state, results_dir, bench_dir, infections, painted_fasta, ref_fasta, linelist, builds_dir, ncov_dir


def _benchmark_phylogeny(args) -> int:
    from .benchmark.outbreak_prep import score_state_surveillance_trees

    _, state, _, bench_dir, infections, _, _, _, builds_dir, _ = _resolve_state_paths(args)
    bdir = Path(args.builds_dir) if args.builds_dir else builds_dir
    out_csv = Path(args.out) if args.out else (bench_dir / "Phylogeny_Metrics.csv")
    score_state_surveillance_trees(
        state=state,
        infections_path=infections,
        builds_dir=bdir,
        out_csv=out_csv,
        juniper_runs_dir=args.juniper_runs_dir,
    )
    return 0


def _benchmark_outbreaks(args) -> int:
    import csv as _csv
    from .benchmark import outbreak_prep as op

    cfg, state, results_dir, bench_dir, infections, painted_fasta, ref_fasta, linelist, _, ncov_dir = _resolve_state_paths(args)
    ob_root = Path(args.outdir) if args.outdir else (results_dir / "07_outbreak_bench")
    step = args.step

    if step == "prep":
        pcfg = op.OutbreakPathogenConfig(
            root_id=getattr(args, "root_id", None) or cfg.get("benchmark.outbreaks.root_id", default=None),
            root_date=getattr(args, "root_date", None) or cfg.get("benchmark.outbreaks.root_date", default=None),
            genome_length=cfg.get("benchmark.outbreaks.genome_length", default=None),
            clock_rate_yr=getattr(args, "clock_rate", None) or cfg.get("benchmark.outbreaks.clock_rate_yr", default=None),
            fix_augur_clock=bool(cfg.get("benchmark.outbreaks.fix_augur_clock", default=False)),
            gi_mean_days=getattr(args, "gi_mean", None) or cfg.get("benchmark.outbreaks.gi_mean_days", default=None),
            gi_sd_days=getattr(args, "gi_sd", None) or cfg.get("benchmark.outbreaks.gi_sd_days", default=None),
            sojourn_mean_days=float(cfg.get("benchmark.outbreaks.sojourn_mean_days", default=op.DEFAULT_SARSCOV2_SOJOURN_MEAN_DAYS) or op.DEFAULT_SARSCOV2_SOJOURN_MEAN_DAYS),
            sojourn_sd_days=float(cfg.get("benchmark.outbreaks.sojourn_sd_days", default=op.DEFAULT_SARSCOV2_SOJOURN_SD_DAYS) or op.DEFAULT_SARSCOV2_SOJOURN_SD_DAYS),
        )
        op.prepare_state_outbreaks(
            state=state,
            infections_path=infections,
            painted_fasta=painted_fasta,
            reference_fasta=ref_fasta,
            outdir=ob_root,
            linelist_path=linelist if linelist.exists() else None,
            bench_dir=bench_dir,
            n_clusters=args.n_clusters,
            sampling_rates=args.sampling_rates,
            max_cluster_snps=args.max_cluster_snps,
            seed=args.seed,
            pathogen_cfg=pcfg,
        )
    elif step == "nextstrain":
        if not args.workdir:
            sys.exit("ERROR: --workdir <outbreak_dir> is required for --step nextstrain")
        op.run_nextstrain_on_outbreak(
            run_dir=args.workdir,
            ncov_dir=ncov_dir if ncov_dir.exists() else None,
            threads=args.threads,
        )
    elif step == "refresh-dated-tree":
        if not args.workdir:
            sys.exit("ERROR: --workdir <outbreak_dir> is required for --step refresh-dated-tree")
        op.refresh_dated_tree_from_existing_treetime(args.workdir)
    elif step == "score":
        if not args.workdir:
            sys.exit("ERROR: --workdir <outbreak_dir> is required for --step score")
        op.score_outbreak_directory(
            run_dir=args.workdir,
            infections_path=infections,
            out_csv=args.out,
        )
    elif step == "aggregate":
        score_files = sorted(ob_root.glob("*/outbreak_scores.csv"))
        rows = []
        fieldnames: list[str] = []
        for sf in score_files:
            with open(sf, "r", encoding="utf-8") as fh:
                rd = _csv.DictReader(fh)
                for fn in (rd.fieldnames or []):
                    if fn not in fieldnames:
                        fieldnames.append(fn)
                rows.extend(list(rd))
        out_csv = Path(args.out) if args.out else (bench_dir / "Outbreak_Reconstruction_Metrics.csv")
        if rows:
            out_csv.parent.mkdir(parents=True, exist_ok=True)
            with open(out_csv, "w", newline="", encoding="utf-8") as fh:
                w = _csv.DictWriter(fh, fieldnames=fieldnames)
                w.writeheader()
                w.writerows(rows)
            print(f"[{state}] Aggregated {len(rows)} rows across {len(score_files)} outbreaks -> {out_csv}")
        else:
            print(f"[{state}] No outbreak_scores.csv files found under {ob_root}", file=sys.stderr)
    return 0


def _benchmark_contrasts(args) -> int:
    """Run contrast sampling arms (Stratified, LASSO50-Stratified, and stratifier
    ablations `nocounty` / `countyonly`) and score all arms on mechanism,
    mugration, and ABM ground-truth benchmarks without touching 03_sampled_datasets.
    """
    import glob as _glob

    cfg = _load_config(args)
    state = str(cfg.get("population.state", default="va"))
    results_dir = Path(str(cfg.get("results_dir", default=f"results/{state}_delta_wave")))
    base_sample_dir = Path(str(cfg.get("sampling.outdir", default=str(results_dir / "03_sampled_datasets"))))
    bench_dir = Path(str(cfg.get("benchmark.outdir", default=str(results_dir / "05_benchmarks"))))
    bench_dir.mkdir(parents=True, exist_ok=True)

    linelist = args.linelist or str(cfg.get("ascertainment.output", default=str(results_dir / "02_simulated_linelists/linelist.csv.xz")))
    population = args.population or str(cfg.get("population.demographics_file", default=f"data/{state}/{state}_2_4_0_demographics.csv"))

    allevents_variants = Path(args.infections) if args.infections else (bench_dir / "allevents_variants.csv.xz")
    if not allevents_variants.exists():
        fallback_ae = cfg.ascertainment_outputs().get("allevents")
        if fallback_ae and Path(fallback_ae).exists():
            allevents_variants = Path(fallback_ae)

    truth_json = args.truth or cfg.ascertainment_outputs().get("mugration")
    batch_size = int(args.batch_size or cfg.get("sampling.batch_size", default=400) or 400)
    seed = int(args.seed if args.seed is not None else (cfg.get("random_seed", default=43) or 43))
    no_replacement = bool(cfg.get("sampling.no_replacement", default=True))
    min_pool = cfg.get("sampling.min_pool", default=None)
    max_super = int(args.max_supergroups or 50)

    # Resolve start_date from existing sampling_start_date.txt or compute it
    cal_file = base_sample_dir / "sampling_start_date.txt"
    start_date_str = args.start_date
    if not start_date_str and cal_file.exists():
        start_date_str = cal_file.read_text().strip()
    if not start_date_str and not args.dry_run:
        from .benchmark.truth_runner import resolve_sampling_start
        cfg_start = str(cfg.get("sampling.start_date", default="auto") or "auto")
        mp_val = int(min_pool) if (min_pool is not None and str(min_pool).strip()) else None
        ts = resolve_sampling_start(str(allevents_variants), str(linelist), start_date=cfg_start, min_pool=mp_val)
        start_date_str = str(ts.date())
    if not start_date_str:
        start_date_str = "auto"

    print("=" * 72)
    print(f"PhyloGAS Contrast & Mechanism Benchmark  [state={state}, max_supergroups={max_super}]")
    print("=" * 72)
    print(f"  Config       : {args.config}")
    print(f"  Line list    : {linelist}")
    print(f"  Population   : {population}")
    print(f"  Infections   : {allevents_variants}")
    print(f"  Mugration    : {truth_json}")
    print(f"  Start date   : {start_date_str}  (batch_size={batch_size}, seed={seed})")

    contrast_specs = [
        {
            "name": f"foil_s{max_super}",
            "outdir": results_dir / f"03_sampled_foil_s{max_super}",
            "algorithms": ["stratified", "lasso_stratified"],
            "stratifiers": None,  # default: age race county sex
            "suffix": None,       # recipe names stratified / lasso_stratified are already distinct
        },
        {
            "name": "nocounty",
            "outdir": results_dir / "03_sampled_nocounty",
            "algorithms": ["stratified", "lasso_greedy"],
            "stratifiers": ["age", "race", "sex"],
            "suffix": "nocounty",
        },
        {
            "name": "countyonly",
            "outdir": results_dir / "03_sampled_countyonly",
            "algorithms": ["stratified", "lasso_greedy"],
            "stratifiers": ["county"],
            "suffix": "countyonly",
        },
    ]

    # ---- Step 1: Run contrast sampling arms ------------------------------
    if not args.skip_sampling:
        py_wrapper = (
            "import inspect, sys\n"
            "import scenarios_simulation.sampling_algorithms as sa\n"
            "def _wrap_s50(fn):\n"
            "    sig = inspect.signature(fn)\n"
            "    def _wrapped(*args, **kwargs):\n"
            "        ba = sig.bind_partial(*args, **kwargs)\n"
            "        ba.apply_defaults()\n"
            "        if 'state' in ba.arguments:\n"
            "            st = ba.arguments['state']\n"
            "            if isinstance(st, dict):\n"
            f"                st.setdefault('max_supergroups', {max_super})\n"
            "            else:\n"
            f"                ba.arguments['state'] = {{'max_supergroups': {max_super}}}\n"
            "        return fn(*ba.args, **ba.kwargs)\n"
            "    return _wrapped\n"
            "_patched_ls = _wrap_s50(sa.lasso_clustered_stratified_sampler)\n"
            "sa.lasso_clustered_stratified_sampler = _patched_ls\n"
            "if hasattr(sa, 'ALGORITHMS') and isinstance(sa.ALGORITHMS, dict):\n"
            "    for k in list(sa.ALGORITHMS.keys()):\n"
            "        if 'stratified' in k.lower() and 'lasso' in k.lower():\n"
            "            sa.ALGORITHMS[k] = _patched_ls\n"
            "from scenarios_simulation.run_all_scenarios import main\n"
            "sys.exit(main())\n"
        )
        for spec in contrast_specs:
            odir: Path = spec["outdir"]
            existing = sorted(odir.glob("*_samples.csv*"))
            if len(existing) >= 12 and not args.force_resample:
                print(f"\n[Sampling: {spec['name']}] Reusing {len(existing)} existing sample files in {odir}")
                continue

            if not args.dry_run:
                odir.mkdir(parents=True, exist_ok=True)
            cmd = [
                sys.executable, "-c", py_wrapper,
                "--linelist", str(linelist),
                "--population", str(population),
                "--outdir", str(odir),
                "--batch-size", str(batch_size),
                "--seed", str(seed),
                "--start-date", str(start_date_str),
                "--save-samples",
                "--algorithms", *spec["algorithms"],
            ]
            if no_replacement:
                cmd.append("--no-replacement")
            if min_pool is not None and str(min_pool).strip():
                cmd += ["--min-pool", str(min_pool).strip()]
            if spec["stratifiers"]:
                cmd += ["--stratifiers", *spec["stratifiers"]]

            if force_clean := args.force_resample:
                for old_f in odir.glob("*_samples.csv*"):
                    old_f.unlink(missing_ok=True)

            print(f"\n[Sampling: {spec['name']}] -> {odir}")
            rc = _run(cmd, args.dry_run)
            if rc != 0:
                return rc

            # Rename <recipe>_samples.csv.xz -> <recipe>_<suffix>_samples.csv.xz
            # so recipe ids stay unique across directories while still starting
            # with 1S / 4S for stride detection in truth_runner.py.
            sfx = spec["suffix"]
            if not args.dry_run:
                for fpath in sorted(odir.glob("*_samples.csv*")):
                    fname = fpath.name
                    if sfx:
                        if f"_{sfx}_samples.csv" in fname:
                            continue
                        new_name = fname.replace("_samples.csv", f"_{sfx}_samples.csv")
                    elif "lasso_stratified_samples.csv" in fname:
                        new_name = fname.replace(
                            "lasso_stratified_samples.csv",
                            f"lasso_stratified_s{max_super}_samples.csv",
                        )
                    else:
                        new_name = fname
                    if new_name != fname:
                        target_path = fpath.with_name(new_name)
                        fpath.rename(target_path)

    # Collect all sample directories that exist
    sample_dirs = [base_sample_dir] + [s["outdir"] for s in contrast_specs]
    sample_globs = [str(d / "*_samples.csv.xz") for d in sample_dirs if d.exists() or args.dry_run]

    if args.dry_run:
        print("\n[Dry Run] Would score mechanism, mugration, and truth across:")
        for g in sample_globs:
            print(f"  - {g}")
        return 0

    matched_files = []
    for g in sample_globs:
        matched_files.extend(sorted(_glob.glob(g)))
    print(f"\nMatched {len(matched_files)} total sampled strategy files across {len(sample_dirs)} directories.")

    # ---- Step 2: Homophily, Bridge Enrichment, LASSO Weights & Mechanism -
    if not args.skip_mechanism:
        print("\n" + "=" * 72)
        print("Running Homophily, LASSO Weight Attribution & Mugration Mechanism Analysis")
        print("=" * 72)
        from .benchmark.mechanism import run_mechanism_analysis
        mech_outdir = bench_dir / "mechanism"
        try:
            run_mechanism_analysis(
                infections_path=allevents_variants,
                outdir=mech_outdir,
                state_label=state,
                linelist_path=linelist if Path(linelist).exists() else None,
                population_path=population if Path(population).exists() else None,
                truth_mugration_path=truth_json if (truth_json and Path(str(truth_json)).exists()) else None,
                sample_specs=[str(d) for d in sample_dirs if d.exists()],
            )
        except Exception as exc:  # noqa: BLE001
            print(f"WARNING: mechanism analysis failed ({type(exc).__name__}: {exc})", file=sys.stderr)

    # ---- Step 3: Mugration Benchmark across all contrast arms ------------
    if not args.skip_mugration:
        if truth_json and Path(str(truth_json)).exists() and allevents_variants.exists():
            print("\n" + "=" * 72)
            print("Running Mugration Benchmark across base + contrast arms")
            print("=" * 72)
            from .benchmark import runner
            mug_out = bench_dir / "Mugration_Metrics_contrasts.csv"
            runner.benchmark_mugration(
                truth_json=str(truth_json),
                samples=sample_globs,
                infections=str(allevents_variants),
                out_csv=str(mug_out),
            )
        else:
            print("\nSkipping mugration benchmark (truth JSON or allevents missing).", file=sys.stderr)

    # ---- Step 4: ABM Ground-Truth & KL Benchmark across all contrast arms -
    if not args.skip_truth:
        if allevents_variants.exists():
            print("\n" + "=" * 72)
            print("Running ABM Ground-Truth Coverage & KL Benchmark across base + contrast arms")
            print("=" * 72)
            from .benchmark.truth_runner import score_samples
            truth_out = bench_dir / "AUC_truth_rankings_contrasts.csv"
            mp_val = int(min_pool) if (min_pool is not None and str(min_pool).strip()) else None
            ht_on = bool(cfg.get("benchmark.ht_prevalence", default=True))
            ht_strata_cfg = cfg.get("benchmark.ht_strata", default=None)
            score_samples(
                samples_globs=sample_globs,
                infections=str(allevents_variants),
                linelist=str(linelist),
                out_csv=str(truth_out),
                population=str(population),
                start_date=str(start_date_str),
                min_pool=mp_val,
                ht_prevalence=ht_on,
                ht_strata=ht_strata_cfg,
            )
        else:
            print("\nSkipping truth benchmark (allevents_variants missing).", file=sys.stderr)

    # ---- Step 5: Detection Lead-Time Benchmark across all contrast arms ---
    if not getattr(args, "skip_detection", False):
        if allevents_variants.exists():
            print("\n" + "=" * 72)
            print("Running Detection Lead-Time Benchmark (T95 / UT95) across base + contrast arms")
            print("=" * 72)
            from .benchmark.detection import benchmark_detection
            det_out = bench_dir / "Detection_Summary_contrasts.csv"
            det_events_out = bench_dir / "Detection_Events_contrasts.csv"
            mp_val = int(min_pool) if (min_pool is not None and str(min_pool).strip()) else 50
            ll_arg = str(linelist) if Path(linelist).exists() else None
            benchmark_detection(
                samples_globs=sample_globs,
                infections=str(allevents_variants),
                linelist=ll_arg,
                start_date=str(start_date_str),
                min_pool=mp_val,
                out_csv=str(det_out),
                out_events_csv=str(det_events_out),
            )
        else:
            print("\nSkipping detection benchmark (allevents_variants missing).", file=sys.stderr)

    print("\nAll requested contrast benchmarks complete.")
    return 0


def _benchmark_canonical(args) -> int:
    """Run canonical public-health specimen-pool & line-list-only sampling strategies
    (Convenience, Sentinel, Sentinel+CaseProp, Sentinel+GeoCap, Statewide SURS/CaseProp/GeoCap)
    and score them on mechanism, mugration, and ABM ground-truth benchmarks.
    """
    import datetime as _dt
    import glob as _glob
    from .sampling_canonical import CANONICAL_STRATEGIES, PoolConfig, open_text_auto, run_canonical_from_csv

    cfg = _load_config(args)
    state = str(cfg.get("population.state", default="va"))
    results_dir = Path(str(cfg.get("results_dir", default=f"results/{state}_delta_wave")))
    base_sample_dir = Path(str(cfg.get("sampling.outdir", default=str(results_dir / "03_sampled_datasets"))))
    canon_dir = Path(args.outdir) if args.outdir else (results_dir / "03_sampled_canonical")
    bench_dir = Path(str(cfg.get("benchmark.outdir", default=str(results_dir / "05_benchmarks"))))
    bench_dir.mkdir(parents=True, exist_ok=True)

    linelist_cfg = args.linelist or str(cfg.get("ascertainment.output", default=str(results_dir / "02_simulated_linelists/linelist.csv.xz")))
    population = args.population or str(cfg.get("population.demographics_file", default=f"data/{state}/{state}_2_4_0_demographics.csv"))

    allevents_variants = Path(args.infections) if args.infections else (bench_dir / "allevents_variants.csv.xz")
    if not allevents_variants.exists():
        fallback_ae = cfg.ascertainment_outputs().get("allevents")
        if fallback_ae and Path(fallback_ae).exists():
            allevents_variants = Path(fallback_ae)

    use_synth_ascertainment = False
    linelist_path = Path(linelist_cfg)
    if not linelist_path.exists() and allevents_variants.exists():
        print(f"  NOTE: {linelist_path} not present locally; synthesizing ascertained pool from {allevents_variants} `test_prob`.")
        linelist_path = allevents_variants
        use_synth_ascertainment = True

    truth_json = args.truth or cfg.ascertainment_outputs().get("mugration")
    batch_size = int(args.batch_size or cfg.get("sampling.batch_size", default=400) or 400)
    seed = int(args.seed if args.seed is not None else (cfg.get("random_seed", default=43) or 43))
    min_pool_raw = cfg.get("sampling.min_pool", default=None)
    min_pool_val = int(args.min_pool) if args.min_pool is not None else (
        int(min_pool_raw) if (min_pool_raw is not None and str(min_pool_raw).strip()) else 50
    )

    # Resolve start_date (preferring sampling_start_date.txt if present)
    cal_file = base_sample_dir / "sampling_start_date.txt"
    start_date_str = args.start_date
    if not start_date_str and cal_file.exists():
        start_date_str = cal_file.read_text().strip()
    if not start_date_str and str(start_date_str or "auto").strip().lower() in ("", "auto"):
        cfg_start = str(cfg.get("sampling.start_date", default="auto") or "auto")
        if cfg_start.strip().lower() not in ("", "auto"):
            start_date_str = cfg_start.strip()
        elif not args.dry_run and allevents_variants.exists():
            min_ord = None
            with open_text_auto(allevents_variants, "rt") as fh:
                hdr = fh.readline()
                dl = "\t" if hdr.count("\t") > hdr.count(",") else ","
                cols = [c.strip() for c in next(csv.reader([hdr], delimiter=dl))]
                id_col = cols.index("date") if "date" in cols else 0
                for row in csv.reader(fh, delimiter=dl):
                    if len(row) > id_col:
                        ds = row[id_col].strip()[:10]
                        if len(ds) == 10 and ds[4] == "-" and ds[7] == "-":
                            try:
                                d = _dt.date.fromisoformat(ds).toordinal()
                                if min_ord is None or d < min_ord:
                                    min_ord = d
                            except ValueError:
                                pass
            if min_ord is not None:
                start_date_str = _dt.date.fromordinal(min_ord + 7).isoformat()
    if not start_date_str:
        start_date_str = "2021-04-16"

    strides = tuple(args.strides) if args.strides else (1, 4)
    strategies = tuple(args.strategies) if args.strategies else CANONICAL_STRATEGIES
    vmode = str(
        getattr(args, "viability_mode", None)
        or cfg.get("sampling.viability_mode", default="auto")
        or "auto"
    )
    sim_det_path = getattr(args, "sim_detections", None)
    if not sim_det_path:
        try:
            sc = _abm.sidecars(cfg)
            if sc.get("detections") and Path(sc["detections"]).exists():
                sim_det_path = sc["detections"]
        except _abm.AbmError:
            pass
    pool_cfg = PoolConfig(
        sentinel_k_hubs=int(args.sentinel_hubs),
        convenience_k_hubs=int(args.convenience_hubs),
        viability_mode=vmode,
    )

    print("=" * 72)
    print(f"PhyloGAS Canonical Public-Health Sampling Benchmark  [state={state}]")
    print("=" * 72)
    print(f"  Config       : {args.config}")
    print(f"  Line list    : {linelist_path}" + (" (synthesized from test_prob)" if use_synth_ascertainment else ""))
    print(f"  Infections   : {allevents_variants}")
    print(f"  Output dir   : {canon_dir}")
    print(f"  Start date   : {start_date_str}  (batch_size={batch_size}/wk, min_pool={min_pool_val}, seed={seed})")
    print(f"  Strategies   : {', '.join(strategies)}  |  strides={strides}")

    if args.dry_run:
        return 0

    # ---- Step 1: Run canonical sampling suite ----------------------------
    if not args.skip_sampling:
        existing = sorted(canon_dir.glob("*_samples.csv*"))
        expected_n = len(strides) * len(strategies)
        if len(existing) >= expected_n and not args.force_resample:
            print(f"\n[Canonical Sampling] Reusing {len(existing)} existing sample files in {canon_dir}")
        else:
            if args.force_resample:
                for old_f in canon_dir.glob("*_samples.csv*"):
                    old_f.unlink(missing_ok=True)
            run_canonical_from_csv(
                linelist_path=linelist_path,
                outdir=canon_dir,
                start_date_iso=start_date_str,
                min_pool=min_pool_val,
                weekly_budget=batch_size,
                strides=strides,
                strategies=strategies,
                pool_cfg=pool_cfg,
                seed=seed,
                diagnostics_dir=bench_dir / "canonical_pools",
                state_label=state,
                synthesize_ascertainment_from_test_prob=use_synth_ascertainment,
                sim_detections_path=sim_det_path,
            )

    # Include canonical sample sets plus existing 1S__surs / 4S__surs (if present) for direct comparison
    sample_globs = [str(canon_dir / "*_samples.csv.xz")]
    for base_ref in ("1S__surs_samples.csv.xz", "4S__surs_samples.csv.xz", "1S-1_LL-P__lasso_greedy_samples.csv.xz"):
        bp = base_sample_dir / base_ref
        if bp.exists():
            sample_globs.append(str(bp))

    matched_files = []
    for g in sample_globs:
        matched_files.extend(sorted(_glob.glob(g)))
    print(f"\nMatched {len(matched_files)} sampled strategy files for scoring.")

    # ---- Step 2: Mechanism & True-Tree Parsimony Flow Summary ------------
    if not args.skip_mechanism and allevents_variants.exists():
        print("\n" + "=" * 72)
        print("Running Mechanism & Parsimony Flow Evaluation on Canonical Arms")
        print("=" * 72)
        from .benchmark.mechanism import run_mechanism_analysis
        mech_outdir = bench_dir / "canonical_pools"
        try:
            run_mechanism_analysis(
                infections_path=allevents_variants,
                outdir=mech_outdir,
                state_label=f"{state}_canonical",
                linelist_path=linelist_cfg if Path(linelist_cfg).exists() else None,
                population_path=population if Path(population).exists() else None,
                truth_mugration_path=truth_json if (truth_json and Path(str(truth_json)).exists()) else None,
                sample_specs=matched_files,
            )
        except Exception as exc:  # noqa: BLE001
            print(f"WARNING: mechanism analysis failed ({type(exc).__name__}: {exc})", file=sys.stderr)

    # ---- Step 3: Mugration Benchmark -------------------------------------
    if not args.skip_mugration:
        if truth_json and Path(str(truth_json)).exists() and allevents_variants.exists():
            print("\n" + "=" * 72)
            print("Running Mugration Benchmark across canonical arms")
            print("=" * 72)
            from .benchmark import runner
            mug_out = bench_dir / "Mugration_Metrics_canonical.csv"
            runner.benchmark_mugration(
                truth_json=str(truth_json),
                samples=sample_globs,
                infections=str(allevents_variants),
                out_csv=str(mug_out),
            )
        else:
            print("\nSkipping mugration benchmark (truth JSON or allevents missing).", file=sys.stderr)

    # ---- Step 4: ABM Ground-Truth Coverage & Prevalence Benchmark --------
    if not args.skip_truth:
        if allevents_variants.exists():
            print("\n" + "=" * 72)
            print("Running ABM Ground-Truth Coverage & Prevalence Benchmark across canonical arms")
            print("=" * 72)
            from .benchmark.truth_runner import score_samples
            truth_out = bench_dir / "AUC_truth_rankings_canonical.csv"
            pop_arg = str(population) if Path(population).exists() else None
            ll_arg = str(linelist_cfg) if Path(linelist_cfg).exists() else None
            ht_on = bool(cfg.get("benchmark.ht_prevalence", default=True))
            ht_strata_cfg = cfg.get("benchmark.ht_strata", default=None)
            score_samples(
                samples_globs=sample_globs,
                infections=str(allevents_variants),
                linelist=ll_arg,
                out_csv=str(truth_out),
                population=pop_arg,
                start_date=str(start_date_str),
                min_pool=min_pool_val,
                ht_prevalence=ht_on,
                ht_strata=ht_strata_cfg,
            )
        else:
            print("\nSkipping truth benchmark (allevents_variants missing).", file=sys.stderr)

    # ---- Step 5: Detection Lead-Time Benchmark (T95 / UT95 / ΔT95) -------
    if not getattr(args, "skip_detection", False):
        if allevents_variants.exists():
            print("\n" + "=" * 72)
            print("Running Detection Lead-Time Benchmark (T95 / UT95) across canonical arms")
            print("=" * 72)
            from .benchmark.detection import benchmark_detection
            det_out = bench_dir / "Detection_Summary_canonical.csv"
            det_events_out = bench_dir / "Detection_Events_canonical.csv"
            ll_arg = str(linelist_cfg) if Path(linelist_cfg).exists() else None
            benchmark_detection(
                samples_globs=sample_globs,
                infections=str(allevents_variants),
                linelist=ll_arg,
                start_date=str(start_date_str),
                min_pool=min_pool_val,
                out_csv=str(det_out),
                out_events_csv=str(det_events_out),
            )
        else:
            print("\nSkipping detection benchmark (allevents_variants missing).", file=sys.stderr)

    print("\nAll requested canonical sampling benchmarks complete.")
    return 0


def _benchmark_clock(args) -> int:
    """Measure, infer and record the molecular clock rate.

    Three quantities, kept apart on purpose. docs/clock_modes.md says which
    answers which question; the short version is that comparing TreeTime's
    simulated estimate directly to its real-data estimate conflates the
    simulation's physics with TreeTime's inference error, and mu_truth is what
    separates them.

    The arm matters as much as the mode: root-to-tip regression depends on
    which tips are present, so a rate fitted on a sampled arm is partly a
    property of the sampler, not of the simulation.
    """
    import csv

    from .benchmark import clock as clk

    # --config now defaults to config.yaml. An explicitly named file that is
    # missing is still an error; the default quietly degrades to no config so
    # the command keeps working outside a project directory.
    if args.config and (Path(args.config).exists() or args.config != "config.yaml"):
        cfg = _load_config(args)
    else:
        cfg = None
    arm = args.arm or "all_infections"
    want = (["truth", "inferred", "operational"] if args.mode == "all"
            else [args.mode])

    def _cfgget(dotted, default=None):
        return cfg.get(dotted, default=default) if cfg is not None else default

    comp = _cfgget("genetic_painter.compression", "xz")
    ext = {"xz": ".xz", "bgzf": ".gz"}.get(comp, "")
    prefix = _cfgget("genetic_painter.output_prefix")

    results = []

    # --- mu_truth: no tree, no inference --------------------------------
    if "truth" in want:
        fasta = args.fasta or (f"{prefix}.sequences.fasta{ext}" if prefix else None)
        meta = args.metadata or (f"{prefix}.metadata.tsv{ext}" if prefix else None)
        ref = args.reference or _cfgget("genetic_painter.reference_fasta")
        missing = [n for n, v in (("--fasta", fasta), ("--metadata", meta),
                                  ("--reference", ref)) if not v or not Path(v).exists()]
        if missing:
            print(f"  truth: skipped, need {', '.join(missing)}", file=sys.stderr)
        else:
            # The reference is never a data point: its divergence from itself
            # is structurally 0, and it carries Wuhan-Hu-1's real 2019-12-26
            # collection date, ~500 days before any simulated infection. Left
            # in, it reports a 537-day span for a 70-day study.
            drop = set() if args.keep_context else _context_ids(args.exclude_id, cfg=cfg)

            # Bound the window to the simulated period unless told otherwise.
            # Only for simulated data -- clipping real sequences to the
            # simulation's start date would be meaningless.
            dmin, dmax = _parse_date(args.date_min), _parse_date(args.date_max)
            if dmin is None and args.kind == "simulated":
                dmin = _parse_date(_cfgget("genetic_painter.start_date"))
                if dmin is not None:
                    print(f"         window: >= {dmin} "
                          f"(genetic_painter.start_date; --date-min to override)")

            print(f"  truth: {fasta}")
            res = clk.root_to_tip(
                fasta, ref, meta,
                date_col=args.date_field, id_col=args.column,
                max_records=(args.max_records
                             if args.max_records is not None
                             else _cfgget("nextstrain.clock.max_records")),
                reservoir_seed=int(_cfgget("random_seed", 0) or 0),
                date_min=dmin, date_max=dmax, exclude_ids=drop,
                # Same estimator either way; only the label differs. On real
                # sequences this is the cheapest and most comparable number
                # available -- no TreeTime on either side -- and it needs only
                # a `strain` and a `date` column.
                quantity="mu_truth" if args.kind == "simulated" else "mu_real_observed")
            results.append(clk.format_row(arm, res))

            # --- decompose the pooled rate ---------------------------
            # mu_truth mixes the painter's per-lineage rate with the
            # importation regime: the painter starts chains from real seed
            # genomes that already carry ~42 substitutions of their own, and
            # accumulates along time since each chain's import rather than
            # along calendar date. Pooled is still the right number to
            # compare against mu_sim, which fits the same shape on the same
            # Wuhan root -- but on its own it cannot say what rate the
            # painter produced. These rows split it.
            #
            # Simulated data only: real sequences have no component table and
            # no real_strain, so there is nothing to join.
            if args.decompose and args.kind == "simulated":
                from .benchmark import lineage as lin

                comp_path = args.components
                if comp_path is None and cfg is not None:
                    try:
                        comp_path = cfg.ascertainment_outputs().get("allevents")
                    except Exception:
                        comp_path = None
                comps = None
                if comp_path and Path(comp_path).exists():
                    print(f"  chains: {comp_path}")
                    try:
                        comps = lin.read_components(comp_path)
                        print(f"          {len(comps):,} infections mapped "
                              f"to chains")
                    except ValueError as exc:
                        print(f"  WARNING: {exc}", file=sys.stderr)
                else:
                    print("  chains: not found, so mu_lineage is skipped "
                          "(pass --components <allevents csv>)",
                          file=sys.stderr)
                try:
                    for row in lin.decompose(
                            fasta, ref, meta, components=comps,
                            date_col=args.date_field, id_col=args.column,
                            date_min=dmin, date_max=dmax, exclude_ids=drop,
                            takeoff_min=args.takeoff_min,
                            max_records=(args.max_records
                                         if args.max_records is not None
                                         else _cfgget(
                                             "nextstrain.clock.max_records"))):
                        results.append(clk.format_row(arm, row))
                except Exception as exc:          # noqa: BLE001
                    # The pooled number is the one the DAG depends on; a
                    # failure here must not take it down with it.
                    print(f"  WARNING: decomposition failed ({type(exc).__name__}: "
                          f"{exc}); mu_truth is unaffected", file=sys.stderr)

    # --- mu_sim / mu_real: unconstrained augur refine --------------------
    def _default_build_dir():
        project = _cfgget("project_name", "phylogas")
        if cfg is not None:
            try:
                from .nextstrain_recipes import resolve_pathogen_recipe

                rec = resolve_pathogen_recipe(cfg, _REPO_ROOT)
                sb = _stage_base_dir(cfg, rec)
                cand = sb / "results" / f"{project}_{arm}"
                if cand.is_dir():
                    return str(cand)
            except (FileNotFoundError, ValueError):
                pass
        ns_dir = _cfgget("nextstrain.dir", "")
        if ns_dir:
            return str(Path(ns_dir) / "results" / f"{project}_{arm}")
        return None

    resolved_build_dir = args.build_dir or _default_build_dir()

    if "inferred" in want:
        build = resolved_build_dir
        if not build or not Path(build).is_dir():
            print(f"  inferred: skipped, no Stage 04 build directory "
                  f"(pass --build-dir; expected results/<project>_<arm>)",
                  file=sys.stderr)
        else:
            res = _refine_unconstrained(Path(build), args, clk)
            if res:
                results.append(clk.format_row(arm, res))

    # --- mu_operational: what ncov assumed -------------------------------
    if "operational" in want:
        bl = args.branch_lengths
        if not bl and resolved_build_dir:
            bl = str(Path(resolved_build_dir) / "branch_lengths.json")
        if not bl or not Path(bl).exists():
            print("  operational: skipped, no branch_lengths.json "
                  "(pass --branch-lengths)", file=sys.stderr)
        else:
            results.append(clk.format_row(arm, clk.operational_rate(bl)))

    if not results:
        print("\nNothing computed. Every requested quantity was missing its "
              "inputs; see the messages above.", file=sys.stderr)
        return 1

    # --- report ----------------------------------------------------------
    print()
    for r in results:
        if r.get("error"):
            print(f"  {r.get('quantity', '?'):<16} ERROR: {r['error']}")
            continue
        rate = r.get("rate_subs_per_site_per_year")
        r2 = r.get("r_squared")
        line = f"  {r['quantity']:<24} {rate:.4e} subs/site/year"
        if r2 is not None and not isinstance(r2, str):
            line += f"   R2={r2:.3f}"
        if r.get("tips"):
            line += f"   n={r['tips']:,}"
        if r.get("date_span_days") is not None:
            line += f"  span={r['date_span_days']}d"
        if r.get("chains_fitted"):
            line += f"  chains={r['chains_fitted']:,}"
        if r.get("imports") and not r.get("chains_fitted"):
            line += f"  imports={r['imports']:,}"
        print(line)

    # Only measurements go in the results file; failures were reported above.
    measured = [r for r in results if not r.get("error")]
    if not measured:
        print("\nNo quantity could be computed.", file=sys.stderr)
        return 1

    out = args.out or str(Path(str(_cfgget("benchmark.outdir", "results/05_benchmarks")))
                          / "clock_estimates.csv")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    # Accumulate: one row per (arm, quantity), so arms can be added one at a
    # time and the sampling-bias comparison reads straight off the file.
    existing, fieldnames = [], []
    if Path(out).exists():
        with open(out) as fh:
            rd = csv.DictReader(fh)
            fieldnames = list(rd.fieldnames or [])
            keys = {(r["arm"], r.get("quantity")) for r in measured
                    if r.get("quantity")}
            existing = [r for r in rd if (r.get("arm"), r.get("quantity")) not in keys]
    for r in measured:
        for k in r:
            if k not in fieldnames:
                fieldnames.append(k)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in existing + measured:
            w.writerow(r)
    print(f"\nWrote: {out}  ({len(existing) + len(measured)} rows)")

    by_q = {r.get("quantity"): r for r in measured}
    if "mu_lineage" in by_q and "mu_between_chains" in by_q:
        w = by_q["mu_lineage"].get("within_date_variance_share")
        pooled = by_q.get("mu_truth", {}).get("rate_subs_per_site_per_year")
        lin_r = by_q["mu_lineage"]["rate_subs_per_site_per_year"]
        btw_r = by_q["mu_between_chains"]["rate_subs_per_site_per_year"]
        print(f"\nDecomposition: mu_truth = w*mu_lineage + (1-w)*mu_between_chains")
        if isinstance(w, float):
            print(f"      w = {w:.4f} of the date variance lies within chains")
            print(f"      {w:.4f}*{lin_r:.4e} + {1 - w:.4f}*{btw_r:.4e} "
                  f"= {w * lin_r + (1 - w) * btw_r:.4e}")
        if pooled:
            print(f"      pooled mu_truth = {pooled:.4e}")
        print("      mu_lineage is the painter's rate; pooled mu_truth is the\n"
              "      wave's, and is what mu_sim is comparable to. See\n"
              "      docs/clock_modes.md.")

    if any(r.get("quantity") == "mu_operational" for r in measured):
        print("\nNote: mu_operational was assumed by ncov, not measured. It "
              "cannot support\n      a claim about the simulation's rate -- "
              "see docs/clock_modes.md.")
    return 0


def _refine_unconstrained(build: Path, args, clk):
    """Run augur refine with no --clock-rate over ncov's own intermediates.

    ncov cannot be configured to do this: its refine rule reads
    config["refine"]["clock_rate"] with [] and passes --clock-rate
    unconditionally, so omitting the key leaves its 0.0008 default in force.
    Hence a separate invocation over the files that rule consumes.
    """
    tree = build / "tree_raw.nwk"
    aln = build / "filtered.fasta"
    meta = next((build / n for n in ("metadata_adjusted.tsv.xz",
                                     "metadata_adjusted.tsv") if (build / n).exists()),
                None)
    for label, f in (("tree_raw.nwk", tree), ("filtered.fasta", aln)):
        if not f.exists():
            print(f"  inferred: skipped, {build}/{label} not found "
                  f"(has the ncov build run?)", file=sys.stderr)
            return None
    if meta is None:
        print(f"  inferred: skipped, no metadata_adjusted.tsv[.xz] in {build}",
              file=sys.stderr)
        return None
    # Outputs go inside the build directory: the docker and singularity
    # runtimes mount only the directory given to the CLI, so /tmp would be
    # invisible to them.
    out_dir = build / "mu_sim"
    out_dir.mkdir(parents=True, exist_ok=True)
    node_data = out_dir / "branch_lengths.json"
    # augur lives in the Nextstrain runtime, not in this environment;
    # nextstrain_runtime.run finds it by path or, failing that, pipes the
    # command into `nextstrain shell <checkout>`. The checkout is the
    # directory the CLI mounts, so find it by walking up from the build.
    from . import nextstrain_runtime as _runtime
    checkout = next((d for d in (build, *build.parents)
                     if (d / "Snakefile").is_file()), None)

    def _p(f: Path) -> str:
        return str(f)

    refine = [
        "refine",
        "--tree", _p(tree),
        "--alignment", _p(aln),
        "--metadata", _p(meta),
        "--output-tree", _p(out_dir / "tree.nwk"),
        "--output-node-data", _p(node_data),
        "--timetree",
        "--coalescent", str(args.coalescent),
        "--date-inference", "marginal",
        "--divergence-unit", "mutations",
        "--date-confidence",
        "--no-covariance",
    ]
    # clock_filter_iqd deviation from the fitted line prunes valid branches
    # when the rate is being fitted rather than assumed, and prunes different
    # amounts per arm. Off by default here; --clock-filter-iqd to re-enable.
    if args.clock_filter_iqd:
        refine += ["--clock-filter-iqd", str(args.clock_filter_iqd)]
    print(f"  inferred: augur refine (unconstrained) on {build.name}")
    proc, source = _runtime.run("augur", refine, ncov_dir=checkout)
    if proc is None:
        print(f"  inferred: skipped, {source}", file=sys.stderr)
        return None
    if proc.returncode != 0 or not node_data.exists():
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-6:]
        print(f"  inferred: augur refine failed via {source}:\n    "
              + "\n    ".join(tail)
              + f"\n    command: augur {' '.join(refine)}", file=sys.stderr)
        return None

    res = clk.operational_rate(node_data)
    if res.get("error"):
        return res
    res["quantity"] = "mu_sim" if args.kind == "simulated" else "mu_real"
    res["method"] = ("augur refine, no --clock-rate (root-to-tip fit by TreeTime; "
                     f"{source})")
    res["node_data"] = str(node_data)
    return res


def cmd_ingest_abm(args) -> int:
    """Stage 0b: normalise a simulation platform's output into a transmission log.

    A no-op for EpiHiper, whose output already *is* the log. For every other
    platform this writes the EpiHiper-format CSV that the painter and
    TwinSampler read, so neither of them needs to know which simulator ran.
    """
    cfg = _load_config(args)
    try:
        if not _abm.needs_ingest(cfg) and not args.force:
            log = _abm.transmission_log(cfg)
            print(f"abm.type is '{_abm.platform(cfg)}', whose output is already a "
                  f"transmission log.\n  nothing to do: {log}")
            return 0
        stats = _abm.ingest(
            cfg,
            out_path=args.out,
            emit_detections=(True if args.sim_detections else None),
            variant_token=args.variant_token,
        )
    except _abm.AbmError as exc:
        sys.exit(f"ERROR: {exc}")
    return 0 if stats else 1


def cmd_assign_variants(args) -> int:
    """Attach benchmark variant labels to transmission components.

    Moved here from TwinSampler: these labels are ground truth for prevalence
    estimation, matched against a real importation schedule, derived from the
    founder seed genomes that painted each chain, or read from the simulation's
    own chain attribution.
    """
    import pandas as pd

    from .benchmark.variants import (
        assign_from_seeds,
        assign_from_simulation,
        assign_variants,
        VARIANT_COLUMN,
    )

    print(f"Events   : {args.allevents}")
    events = pd.read_csv(args.allevents, dtype={"alias_pid": str, "alias_contact": str,
                                                "sim_pid": str, "pid": str})
    events.columns = [c.strip() for c in events.columns]
    print(f"  {len(events):,} rows")

    if args.sim_labels:
        # The simulation's own chain attribution, rather than a match against a
        # real importation schedule. Opt-in: see assign_from_simulation.
        print(f"Chains   : {args.sim_labels}  (simulation-derived labels)")
        labels = pd.read_csv(args.sim_labels, dtype={"alias_pid": str})
        labels.columns = [c.strip() for c in labels.columns]
        out = assign_from_simulation(events, labels, column=args.column,
                                     label_column=args.sim_label_column)
    elif getattr(args, "seed_assignments", None) or getattr(args, "painted_metadata", None):
        sa = getattr(args, "seed_assignments", None)
        pm = getattr(args, "painted_metadata", None)
        sm = getattr(args, "seed_manifest", None)
        print(
            f"Seeds    : {sa or pm}  (founder-sequence derived labels"
            + (f", manifest={sm}" if sm else "")
            + ")"
        )
        out = assign_from_seeds(
            events,
            seed_assignments=sa,
            painted_metadata=pm,
            seed_manifest=sm,
            column=args.column,
        )
    else:
        if not args.schedule:
            sys.exit(
                "ERROR: give --schedule (the importation schedule), "
                "--seed-assignments / --painted-metadata (painted founder seed labels), "
                "or --sim-labels (the simulation's own chain labels)."
            )
        print(f"Schedule : {args.schedule}")
        schedule = pd.read_csv(args.schedule)
        out = assign_variants(events, schedule, mode=args.mode, column=args.column)

    dest = Path(args.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(dest, index=False,
               compression="xz" if str(dest).endswith(".xz") else None)
    print(f"\nWrote {len(out):,} rows with '{args.column}' -> {dest}")
    return 0


def cmd_compare_strategies(args) -> int:
    """Run a BeyondBaseline sweep, then score every strategy against ABM truth.

    Shells out to `beyond-baseline-sweep` (consistent with how `phylogas paint`
    invokes the painter), then scores all saved sample sets in one pass so the
    transmission graph is built once rather than per strategy.
    """
    from .benchmark import runner

    if shutil.which("beyond-baseline-sweep") is None:
        sys.exit(
            "ERROR: `beyond-baseline-sweep` not on PATH.\n"
            "  PhyloGAS depends on BeyondBaseline for sample selection:\n"
            "    pip install git+https://github.com/NSSAC/BeyondBaseline.git"
        )

    cfg = _load_config(args) if args.config else None
    outdir = Path(_cfg_or_flag(cfg, "sampling.outdir", args.outdir, "results/03_sampled_datasets"))
    outdir.mkdir(parents=True, exist_ok=True)
    algorithms = args.algorithms or _cfg_or_flag(cfg, "sampling.algorithms", None, ["surs"])
    batch = _cfg_or_flag(cfg, "sampling.batch_size", args.batch_size, 400)
    linelist = _cfg_or_flag(cfg, "ascertainment.output", args.linelist, None)
    population = _cfg_or_flag(cfg, "population.demographics_file", args.population, None)

    for name, val in (("linelist", linelist), ("population", population)):
        if not val:
            sys.exit(f"ERROR: --{name} not supplied and not resolvable from the config.")

    # ---- 1. selection (BeyondBaseline) ----------------------------------
    sweep = [
        "beyond-baseline-sweep",
        "--linelist", str(linelist),
        "--population", str(population),
        "--outdir", str(outdir),
        "--batch-size", str(batch),
        "--seed", str(_cfg_or_flag(cfg, "random_seed", args.seed, 42)),
        "--save-samples",
        "--algorithms", *[str(a) for a in algorithms],
    ]
    if args.no_replacement:
        sweep.append("--no-replacement")
    if args.stratifiers:
        sweep += ["--stratifiers", *args.stratifiers]
    if args.sweep_args:
        sweep += args.sweep_args

    if not args.skip_sweep:
        rc = _run(sweep, args.dry_run)
        if rc != 0:
            return rc
    else:
        print("--skip-sweep: reusing existing sample sets in the output directory")

    if args.dry_run:
        print(f"+ phylogas benchmark mugration --truth {args.truth} "
              f"--samples '{outdir}/*_samples.csv.xz' --infections {args.infections}")
        return 0

    # ---- 2. scoring (PhyloGAS), one graph build for all strategies -------
    print("\n" + "=" * 60)
    print("Scoring every strategy against ABM truth")
    print("=" * 60)
    df = runner.benchmark_mugration(
        truth_json=args.truth,
        samples=[str(outdir / "*_samples.csv.xz"), str(outdir / "*_samples.csv")],
        infections=args.infections,
        out_csv=args.out or str(outdir / "strategy_comparison.csv"),
        state_col=args.state_col,
    )
    print("\nRanking (best cosine similarity first):")
    print(df[["label", "cosine_similarity", "topological_f1", "n_samples"]].to_string(index=False))
    return 0


# --------------------------------------------------------------------------
# phylogas status  -- the "where am I / what next" entry point
# --------------------------------------------------------------------------
# Stage table: (key, label, config key holding the artefact, next command).
# `config key` may be None for stages whose output is not a single file.
# Pipeline stages in dependency order: each one's inputs are produced by the
# stages above it. `status` walks this list, so the order here is what decides
# the order of the report and which command is named as the next step.
#
#   key      -> internal id
#   label    -> what the report calls it
#   cfgkey   -> config key holding the path, or None for a derived location
#               (see _resolve_stage)
#   nxt      -> the command that produces it
_STAGES = [
    ("config",   "Configuration",         None,
     "cp config.template.yaml config.yaml"),
    ("pop",      "Synthetic population",  "population.demographics_file",
     "phylogas fetch-data --config {config} --states {state} --with-simulations"),
    ("training", "Training sequences",    None,
     "phylogas fetch-data --config {config} --states {state} --with-training-sequences"),
    ("map",      "Entropy map",           "genetic_painter.probability_matrix",
     "phylogas train --config {config}"),
    ("seeds",    "Seed sequences",        None,
     "phylogas prep-seeds --config {config} --seed-mode"),
    # cfgkey is None because which path matters depends on abm.type: EpiHiper's
    # own output is the transmission log, while a platform that needs ingesting
    # is waiting on the derived one. _resolve_stage picks.
    ("abm",      "ABM output",            None,
     "{abm_next}"),
    ("painted",  "Painted genomes",       None,
     "phylogas paint --config {config}"),
]


def _resolve_stage(key, cfgkey, cfg):
    """Locate one stage's artefact. Returns ``(found_or_None, shown, note)``.

    ``shown`` is the path to display when it is missing; ``note`` is an
    optional remark, used when a file turns up somewhere other than the
    configured key.
    """
    if cfgkey is not None:
        raw = cfg.get(cfgkey, default=None)
        if raw is None:
            return None, None, None          # not configured
        return (cfg.resolve_variant(raw),
                Path(str(raw)).expanduser(), None)

    if key == "abm":
        # The painter and TwinSampler both read the transmission log, so that
        # is the artefact the pipeline is actually waiting on. For EpiHiper it
        # is the configured output; for a platform that needs ingesting it is
        # derived, and missing it means `ingest-abm` has not run yet.
        raw = _abm.transmission_log(cfg)
        if not raw:
            return None, None, None
        note = None
        if _abm.needs_ingest(cfg):
            src = Path(_abm.source(cfg))
            note = (f"derived from {_abm.platform(cfg)} run {src}"
                    if src.exists() else
                    f"{_abm.platform(cfg)} run NOT found: {src}")
        return cfg.resolve_variant(raw), Path(str(raw)).expanduser(), note

    if key == "training":
        found, target = _training_fasta_path(cfg)
        note = None
        if found is None and cfg.get("genetic_painter.align_fasta", default=None) is None:
            note = "align_fasta not set; would be written here"
        return found, target, note

    if key == "seeds":
        found, where = _seed_fasta_path(cfg)
        raw = cfg.get("genetic_painter.seed_fasta", default=None)
        if found is None:
            return None, (Path(str(raw)).expanduser() if raw else None), None
        note = None
        if where != "genetic_painter.seed_fasta":
            note = f"found via {where}; config points elsewhere"
        return found, found, note

    if key == "painted":
        prefix = cfg.get("genetic_painter.output_prefix", default=None)
        if prefix is None:
            return None, None, None
        comp = cfg.get("genetic_painter.compression", default="xz")
        ext = {"xz": ".xz", "bgzf": ".gz"}.get(comp, "")
        raw = f"{prefix}.sequences.fasta{ext}"
        return cfg.resolve_variant(raw), Path(raw), None

    return None, None, None


# Flags the Snakefile passes to simulate_linelist that older TwinSampler
# builds do not accept. argparse rejects an unknown flag with exit status 2
# and "unrecognized arguments", which names the flag but not the cause, so
# `status` probes for it instead of letting a sweep discover it per job.
_TS_REQUIRED_FLAGS = ("--division_abbr",)


def _report_twinsampler(cfg=None) -> None:
    """Report the TwinSampler CLI, and whether it is new enough."""
    import shutil
    import subprocess
    from . import ids as _ids

    label = "TwinSampler"
    exe = shutil.which("simulate_linelist")
    if exe is None:
        print(f"  [MISS] {label:28s} simulate_linelist not on PATH")
        print("         pip install -e /path/to/TwinSampler")
        return
    try:
        helptext = subprocess.run([exe, "--help"], capture_output=True,
                                  text=True, timeout=60).stdout
    except Exception as exc:
        print(f"  [MISS] {label:28s} simulate_linelist not runnable: {exc}")
        return

    needed = list(_TS_REQUIRED_FLAGS)
    if cfg is not None:
        v = str(cfg.get("pathogen.virus", default="ncov") or "ncov").strip()
        t = _ids.resolve_strain_tag(
            cfg.get("pathogen.strain_tag", default="EHip"),
            abm_type=_abm.platform(cfg),
        )
        if v != "ncov" and "--virus" not in needed:
            needed.append("--virus")
        if t != "EHip" and "--strain_tag" not in needed:
            needed.append("--strain_tag")

    stale = [f for f in needed if f not in helptext]
    if stale:
        print(f"  [MISS] {label:28s} too old: no {', '.join(stale)}")
        print("         cd /path/to/TwinSampler && git pull && pip install -e .")
    else:
        print(f"  [okay] {label:28s} {exe}")


def _report_nextstrain(cfg) -> None:
    """Report Stage 04 phylodynamic dependencies (`generic_augur` or `workflow_repo`)."""
    import shutil
    import subprocess
    from .nextstrain_recipes import resolve_pathogen_recipe

    try:
        rec = resolve_pathogen_recipe(cfg, _REPO_ROOT)
        print(f"  [okay] {'Stage 04 recipe':28s} {rec.name} ({rec.backend}) -> {rec.recipe_dir}")
    except (FileNotFoundError, ValueError) as exc:
        print(f"  [MISS] {'Stage 04 recipe':28s} {exc}")
        return

    if rec.backend == "generic_augur":
        from . import nextstrain_runtime as _rt

        aug_cfg = str(cfg.get("nextstrain.augur", default="") or "")
        if aug_cfg and (Path(aug_cfg).is_file() or shutil.which(aug_cfg)):
            print(f"  [okay] {'augur CLI':28s} {aug_cfg}")
            return
        cmd_rt, src_rt = _rt.tool_command("augur")
        if cmd_rt is not None:
            print(f"  [okay] {'augur CLI':28s} {cmd_rt[0]} ({src_rt})")
            return
        if shutil.which("nextstrain") is None:
            print(f"  [MISS] {'augur / nextstrain CLI':28s} neither augur nor nextstrain on PATH")
            return
        # Fall through to check `nextstrain` CLI runtime below (used via `nextstrain shell`)
    else:
        ns_dir = str(cfg.get("nextstrain.dir", default="") or "")
        label = f"{rec.name} checkout"
        if not ns_dir:
            print(f"  [ -- ] {label:28s} (nextstrain.dir not set)")
        elif not (Path(ns_dir).expanduser() / "Snakefile").is_file():
            print(f"  [todo] {label:28s} {ns_dir}  (cloned by `phylogas ncov-checkout`,"
                  f" or automatically by `phylogas run`)")
        else:
            print(f"  [okay] {label:28s} {ns_dir}")

        runner = str(cfg.get("nextstrain.runner", default="nextstrain"))
        if runner == "snakemake":
            label = "runner: snakemake"
            missing = [t for t in ("snakemake",) if shutil.which(t) is None]
            if not (shutil.which("conda") or shutil.which("mamba")):
                missing.append("conda or mamba")
            if missing:
                print(f"  [MISS] {label:28s} not on PATH: {', '.join(missing)}")
            else:
                print(f"  [okay] {label:28s} snakemake + conda found")
            return

    label = "nextstrain CLI"
    if shutil.which("nextstrain") is None:
        print(f"  [MISS] {label:28s} not on PATH")
        plat = "mac" if sys.platform == "darwin" else "linux"
        print(f"         curl -fsSL --proto '=https' "
              f"https://nextstrain.org/cli/installer/{plat} | bash")
        return
    try:
        ver = subprocess.run(["nextstrain", "--version"], capture_output=True,
                             text=True, timeout=30).stdout.strip()
    except Exception as exc:
        print(f"  [MISS] {label:28s} present but not runnable: {exc}")
        return

    # Installed is not the same as usable: a runtime has to be set up too.
    try:
        chk = subprocess.run(["nextstrain", "check-setup"], capture_output=True,
                             text=True, timeout=180)
        ok = chk.returncode == 0
    except Exception:
        ok = False
    if ok:
        print(f"  [okay] {label:28s} {ver}")
    else:
        print(f"  [MISS] {label:28s} {ver}, but no runtime is set up")
        print("         nextstrain setup --set-default conda   # or docker")


def cmd_status(args) -> int:
    """Report pipeline readiness and print the single next command to run."""
    cfg_path = Path(args.config)
    print("PhyloGAS pipeline status\n" + "=" * 52)

    if not cfg_path.is_file():
        print(f"  [ -- ] Configuration            {cfg_path} not found")
        print("\nNext step:")
        print(f"  cp config.template.yaml {cfg_path}")
        print(f"  $EDITOR {cfg_path}")
        return 1

    cfg = _load_config(args)
    state = cfg.get("population.state", default="va")
    print(f"  [okay] Configuration            {cfg_path}")

    # How to produce the ABM's transmission log depends on the platform:
    # EpiHiper's is downloaded, ESCAPE's is ingested from a run it already has.
    abm_next = (f"phylogas ingest-abm --config {cfg_path}"
                if _abm.needs_ingest(cfg) else
                f"phylogas fetch-data --config {cfg_path} --states {state} "
                f"--with-simulations")

    missing = []   # (label, command) in dependency order
    for key, label, cfgkey, nxt in _STAGES[1:]:
        if key == "abm":
            label = f"{_abm.platform(cfg)} output"
        path, shown, note = _resolve_stage(key, cfgkey, cfg)

        if path is None and shown is None:
            print(f"  [ -- ] {label:28s} (not configured)")
            continue

        if path is not None:
            size = path.stat().st_size / 1048576
            print(f"  [okay] {label:28s} {size:8.1f} MB  {path}")
            if note:
                print(f"         {note}")
        else:
            print(f"  [MISS] {label:28s} {shown}")
            if note:
                print(f"         {note}")
            missing.append((label, nxt.format(state=state, config=cfg_path,
                                              abm_next=abm_next)))

    _report_twinsampler(cfg)

    if cfg.get("nextstrain.enabled", default=False):
        _report_nextstrain(cfg)

    print()
    if not missing:
        print("Everything is in place. Run the full pipeline with:")
        print(f"  phylogas run --config {cfg_path} --cores all")
        return 0

    # Report every gap, not just the first. A single "next step" sent people
    # to `train` while the seed FASTA was also absent, so they had to work the
    # rest out by backtracking.
    print("Next step:")
    print(f"  {missing[0][1]}")
    if len(missing) > 1:
        print(f"\nThen, for the other {len(missing) - 1} missing input"
              f"{'s' if len(missing) > 2 else ''}:")
        seen = {missing[0][1]}
        for label, cmd in missing[1:]:
            shown = cmd if cmd not in seen else "(same command as above)"
            print(f"  {label:22s}  {shown}")
            seen.add(cmd)
    print(f"\nFull input report:  phylogas validate-config --config {cfg_path}")
    return 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="phylogas",
        description="PhyloGAS: digital-twin benchmarking for genomic surveillance.",
        epilog="See command_map.md for the mapping from the older standalone scripts.",
    )
    p.add_argument("--version", action="version", version=f"phylogas {__version__}")
    sub = p.add_subparsers(dest="command", metavar="<command>")

    # -- check-join -------------------------------------------------------
    sp = sub.add_parser("check-join",
                        help="Verify every FASTA header has a metadata row "
                             "(ncov joins on the strain id)")
    sp.add_argument("-f", "--fasta", required=True,
                    help="painted or subset FASTA (.fasta, .xz, .gz)")
    sp.add_argument("-m", "--metadata", required=True,
                    help="metadata table; TwinSampler line list or painter metadata")
    sp.add_argument("--column", default="strain",
                    help="metadata column holding the id (default: strain)")
    sp.add_argument("--max-report", dest="max_report", type=int, default=10,
                    help="how many unmatched ids to print (default: 10)")
    sp.add_argument("--ignore-ids", dest="ignore_ids", nargs="+", default=None,
                    help="ids allowed to have no metadata row. Defaults to "
                         "cfg/nextstrain/reference_id.txt (the reference and "
                         "clade anchor, which are context rather than infections).")
    sp.set_defaults(func=cmd_check_join)

    # -- nextstrain-config -------------------------------------------------
    sp = sub.add_parser("sampling-calendar",
                        help="Resolve the sampler's start date (week 0) from the all-events file")
    sp.add_argument("--allevents", required=True, help="TwinSampler's linelist_allevents file")
    sp.add_argument("--linelist", required=True, help="The line list the sampler draws from")
    sp.add_argument("--start-date", dest="start_date", default="auto",
                    help="'auto' (week 0 = the first week of the all-events file) or YYYY-MM-DD")
    sp.add_argument("--min-pool", dest="min_pool", type=int, default=None,
                    help="The sampler's --min-pool (default: BeyondBaseline's)")
    sp.add_argument("--date-field", dest="date_field", default="date")
    sp.add_argument("--out", default=None, help="Write the date here (one line)")
    sp.set_defaults(func=cmd_sampling_calendar)

    sp = sub.add_parser("ncov-checkout",
                        help="Clone this project's ncov checkout (nextstrain.dir) if missing")
    sp.add_argument("--config", "-c", default="config.yaml")
    sp.set_defaults(func=cmd_ncov_checkout)

    sp = sub.add_parser("nextstrain-config",
                        help="Render, stage and validate a Nextstrain / Augur config for one arm")
    sp.add_argument("--config", "-c", default="config.yaml")
    sp.add_argument("--build-type", dest="build_type", required=True,
                    choices=["strategy", "all_infections"],
                    help="strategy: one BeyondBaseline recipe (needs --recipe). "
                         "all_infections: the full painted set with the 17k cap.")
    sp.add_argument("--recipe", default=None,
                    help="sampling recipe id, for --build-type strategy, as printed by "
                         "`scenarios-recipes` (e.g. 4S__surs)")
    sp.add_argument("--pathogen-recipe", dest="pathogen_recipe", default=None,
                    help="override nextstrain.recipe ('ncov', 'h5n1', 'generic_augur', ...)")
    sp.add_argument("--recipe-dir", dest="recipe_dir", default=None,
                    help="override nextstrain.recipe_dir (custom multi-file pathogen folder)")
    sp.add_argument("--backend", default=None, choices=["workflow_repo", "generic_augur"],
                    help="override nextstrain.backend ('workflow_repo' or 'generic_augur')")
    sp.add_argument("--algo", default=None, help=argparse.SUPPRESS)
    sp.add_argument("--dir", default=None, help="staging / workflow checkout directory")
    sp.add_argument("--base", default=None,
                    help="base config override (default: <recipe_dir>/base.yaml)")
    sp.add_argument("--aligned", default=None, help="override the sequences file")
    sp.add_argument("--metadata", default=None, help="override the metadata file")
    sp.add_argument("--scheme", default=None, help="override the subsampling scheme")
    sp.add_argument("--column", default="strain",
                    help="metadata column holding the sequence id (default: strain)")
    sp.add_argument("--ignore-ids", dest="ignore_ids", nargs="+", default=None,
                    help="ids allowed to have no metadata row (default: active recipe's "
                         "reference_id.txt + genetic_painter.reference_fasta)")
    sp.set_defaults(func=cmd_nextstrain_config)

    sp = sub.add_parser("nextstrain-build",
                        help="Execute one Stage 04 phylodynamic build arm (`generic_augur` or `workflow_repo`)")
    sp.add_argument("--config", "-c", default="config.yaml")
    sp.add_argument("--arm", required=True,
                    help="Arm to build (e.g. '1S__surs' or 'all_infections')")
    sp.add_argument("--pathogen-recipe", dest="pathogen_recipe", default=None,
                    help="override nextstrain.recipe")
    sp.add_argument("--recipe-dir", dest="recipe_dir", default=None,
                    help="override nextstrain.recipe_dir")
    sp.add_argument("--backend", default=None, choices=["workflow_repo", "generic_augur"],
                    help="override nextstrain.backend")
    sp.add_argument("--dir", default=None, help="override staging / workflow checkout directory")
    sp.add_argument("--out", default=None, help="override output auspice.json path or Stage 04 root")
    sp.add_argument("--augur", default=None, help="override augur binary path (for generic_augur)")
    sp.add_argument("--threads", type=int, default=4, help="threads for tree inference (default: 4)")
    sp.add_argument("--dry-run", "-n", dest="dry_run", action="store_true")
    sp.set_defaults(func=cmd_nextstrain_build)

    # -- status (start here) ----------------------------------------------
    sp = sub.add_parser("status",
                        help="Show pipeline readiness and the next command to run")
    sp.add_argument("--config", "-c", default="config.yaml")
    sp.set_defaults(func=cmd_status)

    def add_common(sp):
        sp.add_argument("--config", "-c", default=None, metavar="YAML",
                        help="Pipeline configuration file (default: config.yaml)")
        sp.add_argument("--dry-run", "-n", action="store_true",
                        help="Print the command that would run, then stop")

    # -- train ------------------------------------------------------------
    sp = sub.add_parser("train", help="Stage 1: build the entropy map from an MSA")
    add_common(sp)
    sp.add_argument("--align-fasta", dest="align_fasta")
    sp.add_argument("--threshold-file", dest="threshold_file")
    sp.add_argument("--base-threshold-df", dest="base_threshold_df")
    sp.add_argument("--seed", type=int)
    sp.add_argument("--proportional", action="store_true", default=None)
    sp.set_defaults(func=cmd_train)

    # -- paint ------------------------------------------------------------
    sp = sub.add_parser("paint", help="Stage 2: paint genomes onto the network")
    add_common(sp)
    sp.add_argument("--analysis-type", dest="analysis_type", default="generate_sequence",
                    choices=["entropy_analysis", "generate_sequence", "both"])
    sp.add_argument("--align-fasta", dest="align_fasta")
    sp.add_argument("--seed-fasta", dest="seed_fasta")
    sp.add_argument("--seed-pairing", dest="seed_pairing", default=None,
                    choices=["day", "bipartite", "positional"],
                    help="How seed sequences are paired to ABM root introductions "
                         "(config: genetic_painter.seed_pairing; default 'day')")
    sp.add_argument("--seed-schedule", dest="seed_schedule", default=None,
                    help="Optional importation/label schedule CSV driving `--seed-pairing bipartite` "
                         "(config: genetic_painter.seed_schedule)")
    sp.add_argument("--emit-reference", dest="emit_reference",
                    action="store_true", default=None,
                    help="Write the reference as the first output record. Off by "
                         "default; Nextstrain supplies its own root.")
    sp.add_argument("--location", default=None,
                    help="JSON location block; overrides genetic_painter.location")
    sp.add_argument("--reference-location", dest="reference_location", default=None,
                    help="JSON location block for the reference record")
    sp.add_argument("--virus", default=None,
                    help="Nextstrain metadata `virus` label (config: pathogen.virus; default 'ncov')")
    sp.add_argument("--strain-tag", dest="strain_tag", default=None,
                    help="ABM tag inside `<country>/<divAbbr>-<tag>-<pid>.<tick>/<year>` "
                         "(config: pathogen.strain_tag; 'auto', 'EHip', 'ESC', ...)")
    sp.add_argument("--threshold-file", dest="threshold_file")
    sp.add_argument("--base-threshold-df", dest="base_threshold_df")
    sp.add_argument("--input-graph-csv", dest="input_graph_csv")
    sp.add_argument("--output-prefix", dest="output_prefix")
    sp.add_argument("--start-date", dest="start_date")
    sp.add_argument("--start-tick", dest="start_tick", type=int)
    sp.add_argument("--num-ticks", dest="num_ticks", type=int)
    sp.add_argument("--reference")
    sp.add_argument("--compression", choices=["None", "xz", "bgzf"])
    sp.add_argument("--compression-level", dest="compression_level", type=int)
    sp.add_argument("--compression-threads", dest="compression_threads", type=int)
    sp.add_argument("--persontrait-file", dest="persontrait_file")
    sp.add_argument("--add-metadata", dest="add_metadata")
    sp.add_argument("--painted-prefix", dest="painted_prefix")
    sp.add_argument("--linelist-filter", dest="linelist_filter", action="append",
                    default=None, metavar="[LABEL=]FILE",
                    help="Also write a FASTA/metadata pair restricted to the infections "
                         "named in FILE. Repeatable: one output per filter, plus the "
                         "unrestricted set.")
    sp.add_argument("--mutation-model", dest="mutation_model",
                    choices=["rate_limit", "simple", "poor"])
    sp.add_argument("--mutation-rate-per-cycle", dest="mutation_rate_per_cycle", type=float,
                    default=None,
                    help="Per-site, per-cycle polymerase substitution rate for rate_limit "
                         "(config: genetic_painter.mutation_rate_per_cycle; default 3.40e-6)")
    sp.add_argument("--initial-viral-load", dest="initial_viral_load", type=float)
    sp.add_argument("--seed", type=int)
    sp.add_argument("--proportional", action="store_true", default=None)
    sp.set_defaults(func=cmd_paint)

    # -- prep-seeds -------------------------------------------------------
    sp = sub.add_parser("prep-seeds", help="Stage 0: acquire seed sequences")
    add_common(sp)
    sp.add_argument("--state")
    sp.add_argument("--pango")
    sp.add_argument("--output-folder", dest="output_folder")
    sp.add_argument("--outlier-method", dest="outlier_method",
                    choices=["none", "iqr", "zscore", "chaining"],
                    help="Drop clusters whose importation date is an outlier. The "
                         "published EpiHiper schedules were built with 'none'.")
    sp.add_argument("--seed-mode", dest="seed_mode", action="store_true")
    sp.add_argument("--abm-config", dest="abm_config", default=None,
                    help="ABM config to read tick 0 from (EpiHiper config.json). Makes "
                         "prep-seeds also write the schedule on absolute ticks.")
    sp.add_argument("--tick-zero", dest="tick_zero", default=None,
                    help="Calendar date of ABM tick 0, if there is no ABM config.")
    sp.add_argument("--input-file", dest="input_file", default=None,
                    help="Cluster table to read instead of downloading UCSC's current "
                         "one. The published EpiHiper schedules came from "
                         "data/importations/sarscov2_clusters_2024_11_12_filtered.tsv.gz.")
    sp.add_argument("--seed-qc", dest="seed_qc", default=None,
                    choices=("nextclade", "basic", "off"),
                    help="Screen candidate seeds before accepting them (config: seeds.qc)")
    sp.add_argument("--ncov-dir", dest="ncov_dir", default=None,
                    help="ncov checkout supplying nextclade (config: nextstrain.dir)")
    sp.add_argument("--max-ambiguous", dest="max_ambiguous", type=float, default=None,
                    help="Reject a seed above this fraction of non-ACGT bases")
    sp.add_argument("--max-contamination", dest="max_contamination", type=int, default=None,
                    help="Reject a seed above this many reversion+contaminant mutations")
    sp.add_argument("--no-surrogates", dest="no_surrogates", action="store_true",
                    default=None,
                    help="Drop importations whose cluster has no retrievable sequence, "
                         "rather than borrowing one from the nearest cluster of the "
                         "same sublineage.")
    sp.add_argument("--variant-start", dest="variant_start", default=None,
                    help="VARIANT=YYYY-MM-DD[,...]: earliest plausible date per variant.")
    sp.add_argument("--include-sublineages", dest="include_sublineages",
                    action="store_true", default=None,
                    help="Include descendant lineages (query 'B.1.617.2*'). Default: ON.")
    sp.add_argument("--no-include-sublineages", dest="include_sublineages",
                    action="store_false",
                    help="Match the named lineage exactly, excluding descendants.")
    sp.add_argument("--insecure-download", dest="insecure_download",
                    action="store_true", default=None,
                    help="Skip TLS verification for the cluster TSV. Workaround for the "
                         "expired clustertracker.gi.ucsc.edu certificate.")
    sp.add_argument("--mode", dest="mode", default=None,
                    choices=["clustertracker", "local_fasta"],
                    help="Seed source mode: 'clustertracker' (default SARS-CoV-2 UCSC "
                         "ClusterTracker) or 'local_fasta' (pathogen-agnostic donor FASTA)")
    sp.add_argument("--source-fasta", dest="source_fasta", default=None,
                    help="Local donor seed FASTA for --mode local_fasta (config: seeds.source_fasta)")
    sp.add_argument("--out", dest="out", default=None,
                    help="Output seed FASTA path for --mode local_fasta (default: genetic_painter.seed_fasta)")
    sp.add_argument("--input-schedule", dest="input_schedule", default=None,
                    help="Optional input schedule CSV (tick,date,variant,clusters,sample_count) "
                         "driving bipartite seed-to-chain assignment in --mode local_fasta "
                         "(config: seeds.variant_schedule)")
    sp.add_argument("--donor-lineages", dest="donor_lineages", default=None,
                    help="Optional CSV/TSV mapping donor strain IDs to sublineage/clade labels "
                         "(config: seeds.donor_lineages)")
    sp.add_argument("--donor-metadata", dest="donor_metadata", default=None,
                    help="Optional donor metadata TSV/CSV carrying `strain` and `date` / `num_date` "
                         "(config: seeds.donor_metadata)")
    sp.add_argument("--donor-date-mode", dest="donor_date_mode", default=None,
                    choices=["off", "window", "sliding"],
                    help="Donor collection-date filter mode for --mode local_fasta "
                         "(config: seeds.donor_date_mode)")
    sp.add_argument("--donor-date-min", dest="donor_date_min", default=None,
                    help="Earliest donor collection date YYYY-MM-DD or 'auto' (sliding anchor date; "
                         "config: seeds.donor_date_min)")
    sp.add_argument("--donor-date-max", dest="donor_date_max", default=None,
                    help="Optional latest donor collection date YYYY-MM-DD or 'auto' "
                         "(config: seeds.donor_date_max)")
    sp.add_argument("--donor-window-days", dest="donor_window_days", type=int, default=None,
                    help="Half-window in days around target reservoir date for --donor-date-mode sliding "
                         "(config: seeds.donor_window_days; default 21)")
    sp.add_argument("--donor-max-window-days", dest="donor_max_window_days", type=int, default=None,
                    help="Hard-capped outer shoulder half-window in days when --sampling shuffle "
                         "exhausts unique primary-window donors (config: seeds.donor_max_window_days; "
                         "default 2 * donor_window_days)")
    sp.add_argument("--out-schedule", dest="out_schedule", default=None,
                    help="Optional output schedule CSV for --mode local_fasta")
    sp.add_argument("--reference", dest="reference", default=None,
                    help="Reference FASTA for length validation in --mode local_fasta")
    sp.add_argument("--graph", dest="graph", default=None,
                    help="ABM transmission log to pair root introductions against in --mode local_fasta")
    sp.add_argument("--chains", dest="chains", default=None,
                    help="Optional ABM chains sidecar (<log>.chains.csv) for root_source stratification")
    sp.add_argument("--painted-prefix", dest="painted_prefix", default=None,
                    help="Exposure state prefix for root introductions (default: genetic_painter.painted_prefix)")
    sp.add_argument("--sampling", dest="sampling", default=None,
                    choices=["cycle", "random", "shuffle"],
                    help="How donor sequences are drawn across introductions: 'cycle' (round-robin), "
                         "'random' (with replacement), or 'shuffle' (without-replacement least-used "
                         "with bounded shoulder fallback)")
    sp.add_argument("--num-seeds", dest="num_seeds", type=int, default=None,
                    help="Explicit seed count to emit when no --graph is given")
    sp.add_argument("--seed", dest="seed", type=int, default=None,
                    help="Random seed for --sampling random / shuffle")
    sp.set_defaults(func=cmd_prep_seeds)

    # -- extract-auspice-msa ----------------------------------------------
    sp = sub.add_parser(
        "extract-auspice-msa",
        help="Reconstruct an exact aligned training MSA, reference FASTA, and donor seed pools from an Auspice v2 JSON",
    )
    add_common(sp)
    sp.add_argument("--auspice-json", dest="auspice_json", required=True,
                    help="Input Nextstrain Auspice v2 JSON (.json / .json.gz / .json.xz) carrying root_sequence.nuc")
    sp.add_argument("--outdir", required=True,
                    help="Destination directory for reconstructed reference, MSA, and donor seed FASTAs")
    sp.add_argument("--prefix", default="h5n1_concat",
                    help="Filename prefix inside --outdir (default: h5n1_concat)")
    sp.add_argument("--reference-id", dest="reference_id",
                    default="H5N1/cattle_outbreak_root/2024",
                    help="FASTA header ID for the reconstructed ancestral root sequence")
    sp.add_argument("--max-ambiguous", dest="max_ambiguous", type=float, default=0.05,
                    help="Maximum fraction of non-ACGT bases permitted in kept tips (default: 0.05)")
    sp.add_argument("--donor-min-date", dest="donor_min_date", default=None,
                    help="Optional earliest collection date YYYY-MM-DD for emitted donor seed FASTAs "
                         "(training MSA always retains all tips)")
    sp.add_argument("--donor-max-date", dest="donor_max_date", default=None,
                    help="Optional latest collection date YYYY-MM-DD for emitted donor seed FASTAs")
    sp.add_argument("--no-compress", dest="no_compress", action="store_true", default=False,
                    help="Write plain .fasta instead of .fasta.xz for the training MSA")
    sp.add_argument("--force", action="store_true", default=False,
                    help="Rebuild even when up-to-date outputs already exist")
    sp.set_defaults(func=cmd_extract_auspice_msa)

    # -- filter-viable-linelist -------------------------------------------
    sp = sub.add_parser(
        "filter-viable-linelist",
        help="Filter a TwinSampler line list to sequence-viable specimens (specimen_viable == 1)",
    )
    add_common(sp)
    sp.add_argument("--linelist", required=True, help="Input TwinSampler line list CSV (.xz/.gz/plain)")
    sp.add_argument("--out", required=True, help="Filtered output CSV (.xz/.gz/plain)")
    sp.add_argument("--column", default="specimen_viable",
                    help="Viability indicator column (default: specimen_viable)")
    sp.set_defaults(func=cmd_filter_viable_linelist)

    # -- subset-fasta -----------------------------------------------------
    sp = sub.add_parser("subset-fasta", help="Stage 5: subset FASTA by sampled metadata")
    add_common(sp)
    sp.add_argument("-m", "--metadata", required=True)
    sp.add_argument("-f", "--fasta", required=True)
    sp.add_argument("-o", "--output", required=True)
    sp.set_defaults(func=cmd_subset_fasta)

    # -- run --------------------------------------------------------------
    sp = sub.add_parser("run", help="Run the full pipeline via Snakemake")
    sp.add_argument("--config", "-c", default="config.yaml")
    sp.add_argument("--snakefile", default=None)
    sp.add_argument("--cores", default="all")
    sp.add_argument("--profile", default=None, help="Snakemake profile, e.g. slurm")
    sp.add_argument("--until", default=None, help="Stop after this rule")
    sp.add_argument("--dry-run", "-n", action="store_true")
    sp.add_argument("extra", nargs=argparse.REMAINDER,
                    help="Additional arguments passed through to snakemake")
    sp.set_defaults(func=cmd_run)

    # -- benchmark ---------------------------------------------------------
    sp = sub.add_parser("benchmark",
                        help="Score inferred phylodynamics against ABM ground truth")
    bsub = sp.add_subparsers(dest="what", metavar="<what>", required=True)

    b = bsub.add_parser("truth",
                        help="Score sampled sets against ABM ground truth "
                             "(KL vs true infections, prevalence error, "
                             "component coverage, tree coverage / Mean "
                             "Reciprocal Distance)")
    b.add_argument("--samples", required=True, nargs="+",
                   help="Sample CSVs from BeyondBaseline --save-samples (globs allowed)")
    b.add_argument("--infections", required=True,
                   help="ABM all-events file, after `phylogas assign-variants`")
    b.add_argument("--linelist", default=None,
                   help="Line list the sampler used: the cases the coverage "
                        "metrics are scored over, and the number of weeks it "
                        "ran (the pipeline passes it)")
    b.add_argument("--date-field", dest="date_field", default="date")
    b.add_argument("--stride-weeks", dest="stride_weeks", type=int, default=4,
                   help="Stride for a recipe whose id does not start with <N>S")
    b.add_argument("--population", default=None,
                   help="Population file the sampler used (demographics or "
                        "persontrait); needed for the KL-vs-infections metrics")
    b.add_argument("--start-date", dest="start_date", default=None,
                   help="The sampler's --start-date. Default: BeyondBaseline's "
                        "default, which is what the sampler uses without one")
    b.add_argument("--min-pool", dest="min_pool", type=int, default=None,
                   help="The sampler's --min-pool (default: BeyondBaseline's)")
    b.add_argument("--stratifiers", nargs="+", default=None,
                   help="The sampler's --stratifiers (default: age race county sex)")
    b.add_argument("--ht-prevalence", dest="ht_prevalence", action="store_true",
                   default=True,
                   help="Also emit operational Horvitz-Thompson (Hajek) line-list "
                        "debiased prevalence error (default: ON when --linelist is given)")
    b.add_argument("--no-ht-prevalence", dest="ht_prevalence", action="store_false",
                   help="Disable Horvitz-Thompson prevalence evaluation")
    b.add_argument("--ht-strata", dest="ht_strata", nargs="+", default=None,
                   help="Stratum columns for Horvitz-Thompson weighting (default: county)")
    b.add_argument("--ht-max-weight", dest="ht_max_weight", type=float, default=None,
                   help="Optional upper cap on raw N_{W,g}/n_{W,g} Horvitz-Thompson weights")
    b.add_argument("--ht-oracle", dest="ht_oracle", action="store_true", default=False,
                   help="Also emit diagnostic oracle Horvitz-Thompson prevalence error "
                        "weighted by true stratum infections")
    b.add_argument("--out", default=None, help="Output CSV (AUC_truth_rankings.csv)")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser("mugration",
                        help="Score sampled sets against the ABM mugration truth")
    b.add_argument("--truth", required=True, help="ABM truth traits JSON (linelist_mugration.json)")
    b.add_argument("--samples", required=True, nargs="+",
                   help="Sample CSVs from BeyondBaseline --save-samples (globs allowed)")
    b.add_argument("--infections", required=True, help="ABM all-events transmission file")
    b.add_argument("--out", default=None, help="Output CSV")
    b.add_argument("--state-col", dest="state_col", default="county")
    b.add_argument("--duration-years", dest="duration_years", type=float, default=1.0)
    b.add_argument("--save-matrices", dest="save_matrices", default=None,
                   help="Directory to write each inferred transition matrix as JSON")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser("sequence",
                        help="Measure parent->child divergence in the painted genomes")
    b.add_argument("--painted", required=True, help="Painted FASTA (.xz/.gz/plain)")
    b.add_argument("--infections", required=True, help="ABM all-events transmission file")
    b.add_argument("--out", default=None)
    b.add_argument("--max-pairs", dest="max_pairs", type=int, default=200000)
    b.add_argument("--days-per-tick", dest="days_per_tick", type=float, default=1.0,
                   help="Tick length, for the generation interval. EpiHiper ticks "
                        "are days: exposure_tick and exposure_date agree to the day "
                        "with no residual, so leave this at 1 unless that changes.")
    b.add_argument("--gi-window", dest="gi_window", type=int, default=60,
                   help="Plausibility window in ticks for the generation interval. "
                        "Pairs beyond it are counted and reported, never dropped (0 "
                        "to skip the check).")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser("compare",
                        help="Simulated parsimony vs augur inference, against the same truth")
    b.add_argument("--truth", required=True)
    b.add_argument("--simulated", required=True, help="Traits JSON from simulated parsimony")
    b.add_argument("--augur", required=True, help="Traits JSON from `augur traits`")
    b.add_argument("--out", default=None)
    b.add_argument("--state-col", dest="state_col", default="county")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser("clock",
                        help="Molecular clock rate: measured, inferred and assumed")
    # Default to config.yaml as `status` does. Without it every lookup fell
    # through to a hardcoded default, and the CSV landed in
    # results/05_benchmarks rather than the project's results/<name>/.
    b.add_argument("--config", "-c", default="config.yaml")
    b.add_argument("--mode", default="all",
                   choices=["truth", "inferred", "operational", "all"],
                   help="truth: tree-free root-to-tip from the painted sequences. "
                        "inferred: unconstrained augur refine on an ncov build. "
                        "operational: the rate ncov assumed. Default: all.")
    b.add_argument("--arm", default=None,
                   help="which arm these numbers describe (default: all_infections). "
                        "Fitting on a sampled arm measures the sampler too -- see "
                        "docs/clock_modes.md")
    b.add_argument("--kind", default="simulated", choices=["simulated", "real"],
                   help="labels the inferred rate mu_sim or mu_real")
    b.add_argument("--fasta", default=None, help="sequences for --mode truth")
    b.add_argument("--metadata", default=None, help="metadata for --mode truth")
    b.add_argument("--reference", default=None,
                   help="reference FASTA (default: genetic_painter.reference_fasta)")
    b.add_argument("--build-dir", dest="build_dir", default=None,
                   help="ncov results/<build> directory, for --mode inferred")
    b.add_argument("--branch-lengths", dest="branch_lengths", default=None,
                   help="branch_lengths.json, for --mode operational")
    b.add_argument("--date-field", dest="date_field", default="date")
    b.add_argument("--column", default="strain", help="metadata id column")
    # "opt", not "skyline", for the same reason cfg/nextstrain/ncov/base.yaml
    # gives: skyline fits a piecewise-constant Ne trajectory, and on these
    # builds (~14k tips, ~8e-4 subs/site/year over a 36-week window) most
    # internal branches are near zero, so the fit is flat rather than
    # divergent and TreeTime hits its 100-iteration cap. We changed it for the
    # ncov build and missed this call, so mu_sim had been failing for most
    # arms -- invisibly, because clock_estimates tolerates per-arm failures.
    b.add_argument("--coalescent", default="opt",
                   help="TreeTime coalescent model for the unconstrained refine")
    b.add_argument("--clock-filter-iqd", dest="clock_filter_iqd", type=float, default=0,
                   help="0 (default) disables it. With the rate being fitted, the "
                        "filter prunes valid branches, and by differing amounts per arm.")
    b.add_argument("--max-records", dest="max_records", type=int, default=None,
                   # Sampled across the file, not the first N -- see
                   # root_to_tip. Falls back to nextstrain.clock.max_records.
                   help="fit on at most N sequences (for a quick look at a "
                        "huge FASTA). Sampled uniformly across the file, so "
                        "the date range is preserved")
    b.add_argument("--components", default=None,
                   help="all-events table carrying component_id, joined on "
                        "alias_pid to split mu_truth into mu_lineage and "
                        "mu_between_chains (default: the configured "
                        "ascertainment allevents output)")
    b.add_argument("--takeoff-min", dest="takeoff_min", type=int, default=10,
                   help="tips a chain needs before it counts as having taken "
                        "off, for the seed-trend rows (default: 10)")
    b.add_argument("--no-decompose", dest="decompose", action="store_false",
                   default=True,
                   help="skip the mu_lineage / seed-trend rows; report the "
                        "pooled mu_truth alone")
    b.add_argument("--date-min", dest="date_min", default=None,
                   help="earliest date to fit (default for --kind simulated: "
                        "genetic_painter.start_date)")
    b.add_argument("--date-max", dest="date_max", default=None,
                   help="latest date to fit (default: unbounded)")
    b.add_argument("--exclude-id", dest="exclude_id", action="append", default=None,
                   help="drop this sequence id; repeatable. Defaults to the ids in "
                        "cfg/nextstrain/reference_id.txt")
    b.add_argument("--keep-context", dest="keep_context", action="store_true",
                   help="keep the reference and other context sequences in the fit")
    b.add_argument("--out", default=None, help="CSV (default: <benchmark.outdir>/clock_estimates.csv)")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser(
        "contrasts",
        help="Run Stratified, LASSO50-Stratified, and stratifier ablations (nocounty, countyonly) "
             "and score mechanism, mugration, and ABM ground-truth metrics",
    )
    b.add_argument("--config", "-c", default="config.yaml", help="Project YAML config (e.g. configs/va.yaml)")
    b.add_argument("--max-supergroups", dest="max_supergroups", type=int, default=50,
                   help="Max supergroups for LASSO-Stratified contrast arm (default: 50)")
    b.add_argument("--linelist", default=None, help="Override line list path")
    b.add_argument("--population", default=None, help="Override demographics file path")
    b.add_argument("--infections", default=None, help="Override allevents_variants.csv.xz path")
    b.add_argument("--truth", default=None, help="Override linelist_mugration.json path")
    b.add_argument("--start-date", dest="start_date", default=None, help="Override sampling start date")
    b.add_argument("--batch-size", dest="batch_size", type=int, default=None, help="Override weekly batch size")
    b.add_argument("--seed", type=int, default=None, help="Override random seed")
    b.add_argument("--force-resample", dest="force_resample", action="store_true",
                   help="Re-run contrast sampling even if 12 sample files already exist in an output folder")
    b.add_argument("--skip-sampling", dest="skip_sampling", action="store_true",
                   help="Skip contrast sampling and score existing sample directories")
    b.add_argument("--skip-mechanism", dest="skip_mechanism", action="store_true",
                   help="Skip homophily/LASSO mechanism analysis")
    b.add_argument("--skip-mugration", dest="skip_mugration", action="store_true",
                   help="Skip mugration benchmark")
    b.add_argument("--skip-truth", dest="skip_truth", action="store_true",
                   help="Skip ABM ground-truth coverage/KL benchmark")
    b.add_argument("--skip-detection", dest="skip_detection", action="store_true",
                   help="Skip T95 / UT95 detection lead-time benchmark")
    b.add_argument("--dry-run", "-n", dest="dry_run", action="store_true")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser(
        "canonical",
        help="Run canonical public-health sampling designs (Convenience, Sentinel, CaseProp, GeoCap, Statewide SURS) "
             "without a population model and score against ABM ground truth",
    )
    b.add_argument("--config", "-c", default="config.yaml", help="Project YAML config (e.g. configs/wa.yaml)")
    b.add_argument("--linelist", default=None, help="Override line list path")
    b.add_argument("--population", default=None, help="Optional demographics file path (only used by KL benchmark)")
    b.add_argument("--infections", default=None, help="Override allevents_variants.csv.xz path")
    b.add_argument("--truth", default=None, help="Override linelist_mugration.json path")
    b.add_argument("--outdir", default=None, help="Output folder for canonical sample sets (default: 03_sampled_canonical)")
    b.add_argument("--start-date", dest="start_date", default=None, help="Override sampling start date")
    b.add_argument("--min-pool", dest="min_pool", type=int, default=None, help="Minimum weekly cases for active window")
    b.add_argument("--batch-size", dest="batch_size", type=int, default=None, help="Weekly sequencing budget (default: 400)")
    b.add_argument("--strides", nargs="+", type=int, default=None, help="Stride windows in weeks (default: 1 4)")
    b.add_argument("--strategies", nargs="+", default=None, help="Subset of canonical strategies to run")
    b.add_argument("--sentinel-hubs", dest="sentinel_hubs", type=int, default=6, help="Number of regional sentinel lab hubs (default: 6)")
    b.add_argument("--convenience-hubs", dest="convenience_hubs", type=int, default=2, help="Number of pre-sentinel convenience hubs (default: 2)")
    b.add_argument("--viability-mode", dest="viability_mode", default=None,
                   choices=["auto", "linelist", "off", "legacy_covid"],
                   help="Specimen viability handling: 'auto' (uses TwinSampler specimen_viable when present), "
                        "'linelist', 'off' (pure lab routing, no Ct drop-off), or 'legacy_covid'")
    b.add_argument("--sim-detections", dest="sim_detections", default=None,
                   help="Optional ESCAPE <log>.sim_detections.csv sidecar for the 'sim_detected' strategy")
    b.add_argument("--seed", type=int, default=None, help="Override random seed")
    b.add_argument("--force-resample", dest="force_resample", action="store_true", help="Regenerate sample CSVs even if present")
    b.add_argument("--skip-sampling", dest="skip_sampling", action="store_true", help="Skip sampling and score existing files")
    b.add_argument("--skip-mechanism", dest="skip_mechanism", action="store_true", help="Skip mechanism/parsimony evaluation")
    b.add_argument("--skip-mugration", dest="skip_mugration", action="store_true", help="Skip mugration benchmark")
    b.add_argument("--skip-truth", dest="skip_truth", action="store_true", help="Skip ABM ground-truth coverage benchmark")
    b.add_argument("--skip-detection", dest="skip_detection", action="store_true", help="Skip T95 / UT95 detection lead-time benchmark")
    b.add_argument("--dry-run", "-n", dest="dry_run", action="store_true")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser(
        "detection",
        help="Compute T95, UT95, paired ΔT95, and true cases at T95 across "
             "established importation chains (or variants), stratified by "
             "metro vs. rural seeding geography",
    )
    b.add_argument("--samples", required=True, nargs="+",
                   help="Sample CSV/CSV.XZ files (globs allowed)")
    b.add_argument("--infections", required=True,
                   help="ABM all-events file (e.g. allevents_variants.csv.xz)")
    b.add_argument("--linelist", default=None,
                   help="Ascertained line list used by samplers (required for "
                        "exact stratified hypergeometric T95)")
    b.add_argument("--target-col", dest="target_col", default="component_id",
                   help="Target column to detect (default: component_id; also "
                        "supports variant_benchmark)")
    b.add_argument("--date-field", dest="date_field", default="date",
                   help="Date column shared by infections, linelist, and samples")
    b.add_argument("--start-date", dest="start_date", default=None,
                   help="Sampler --start-date (YYYY-MM-DD); default auto from infections")
    b.add_argument("--min-pool", dest="min_pool", type=int, default=50,
                   help="Minimum weekly reported cases defining active window (default: 50)")
    b.add_argument("--min-chain-size", dest="min_chain_size", type=int, default=100,
                   help="Establishment filter: minimum true infections in window (default: 100)")
    b.add_argument("--stratum-cols", dest="stratum_cols", nargs="+", default=["county"],
                   help="Stratum columns for hypergeometric T95 (default: county; use __all__ for unstratified)")
    b.add_argument("--metro-rucc-max", dest="metro_rucc_max", type=int, default=3,
                   help="USDA RUCC threshold for metro vs. rural seeding (default: <=3 metro)")
    b.add_argument("--alpha", type=float, default=0.95,
                   help="Cumulative detection probability threshold (default: 0.95)")
    b.add_argument("--out", default=None, help="Output summary CSV (e.g. Detection_Summary.csv)")
    b.add_argument("--out-events", dest="out_events", default=None,
                   help="Optional per-target detailed CSV (e.g. Detection_Events.csv)")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser(
        "phylogeny",
        help="Score statewide Nextstrain Auspice trees (and optional JUNIPER sub-studies) "
             "against the pruned ABM ground-truth genealogy",
    )
    b.add_argument("--config", "-c", default="config.yaml", help="Project YAML config (e.g. configs/va.yaml)")
    b.add_argument("--infections", default=None, help="Override allevents_variants.csv.xz path")
    b.add_argument("--builds-dir", dest="builds_dir", default=None, help="Override 04_nextstrain_builds directory")
    b.add_argument("--juniper-runs-dir", dest="juniper_runs_dir", default=None,
                   help="Optional directory of JUNIPER sub-study runs (each holding nodes.csv + input_data/sample_lookup.csv)")
    b.add_argument("--out", default=None, help="Output CSV (default: <benchmark.outdir>/Phylogeny_Metrics.csv)")
    b.set_defaults(func=cmd_benchmark)

    b = bsub.add_parser(
        "outbreaks",
        help="Prepare focal genetically-isolated outbreak benchmarks, run Nextstrain/TreeTime, "
             "and score MicrobeTrace, Nextstrain, outbreaker2, TransPhylo, and JUNIPER",
    )
    b.add_argument("--config", "-c", default="config.yaml", help="Project YAML config (e.g. configs/va.yaml)")
    b.add_argument("--step", required=True,
                   choices=["prep", "nextstrain", "refresh-dated-tree", "score", "aggregate"],
                   help="Pipeline step to run")
    b.add_argument("--infections", default=None, help="Override allevents_variants.csv.xz path")
    b.add_argument("--outdir", default=None, help="Outbreak benchmark root (default: <results_dir>/07_outbreak_bench)")
    b.add_argument("--workdir", default=None, help="Specific outbreak folder for --step nextstrain|score")
    b.add_argument("--n-clusters", dest="n_clusters", type=int, default=3,
                   help="Number of distinct focal community outbreaks per state (default: 3)")
    b.add_argument("--sampling-rates", dest="sampling_rates", nargs="+", type=float, default=[0.25, 0.50],
                   help="Surge sampling probabilities pi (default: 0.25 0.50)")
    b.add_argument("--max-cluster-snps", dest="max_cluster_snps", type=int, default=3,
                   help="SNP threshold for pre-isolating the focal outbreak cluster (default: 3)")
    b.add_argument("--threads", type=int, default=4, help="Threads for augur tree (default: 4)")
    b.add_argument("--seed", type=int, default=2026, help="Random seed (default: 2026)")
    b.add_argument("--root-id", dest="root_id", default=None,
                   help="Override outgroup root ID (default: parsed from genetic_painter.reference_fasta)")
    b.add_argument("--root-date", dest="root_date", default=None,
                   help="Override outgroup root date YYYY-MM-DD")
    b.add_argument("--clock-rate", dest="clock_rate", type=float, default=None,
                   help="Override pathogen clock rate in subs/site/year")
    b.add_argument("--gi-mean", dest="gi_mean", type=float, default=None,
                   help="Override generation interval mean in days")
    b.add_argument("--gi-sd", dest="gi_sd", type=float, default=None,
                   help="Override generation interval SD in days")
    b.add_argument("--out", default=None, help="Optional output CSV override")
    b.set_defaults(func=cmd_benchmark)

    # -- assign-variants ---------------------------------------------------
    # -- ingest-abm -------------------------------------------------------
    sp = sub.add_parser("ingest-abm",
                        help="Stage 0b: normalise an ABM's output into a "
                             "transmission log")
    sp.add_argument("--config", "-c", default="config.yaml")
    sp.add_argument("--out", default=None,
                    help="Destination log; default is abm.transmission_log")
    sp.add_argument("--sim-detections", dest="sim_detections",
                    action="store_true", default=False,
                    help="Include the simulation's OWN detections in the log. "
                         "Off by default: TwinSampler is the pipeline's "
                         "ascertainment model, and including them stacks two "
                         "lenses. Overrides escape.sim_detections.")
    sp.add_argument("--variant-token", dest="variant_token", default=None,
                    help="Digit used in synthesised state names (default 2, "
                         "matching genetic_painter.painted_prefix 'E2')")
    sp.add_argument("--force", action="store_true", default=False,
                    help="Run even when abm.type needs no ingestion")
    sp.set_defaults(func=cmd_ingest_abm)

    sp = sub.add_parser("assign-variants",
                        help="Attach benchmark variant labels to transmission components")
    sp.add_argument("--allevents", required=True,
                    help="TwinSampler all-events file (must carry component_id)")
    sp.add_argument("--schedule", default=None,
                    help="Importation schedule: tick,date,variant,clusters,sample_count")
    sp.add_argument("--sim-labels", dest="sim_labels", default=None,
                    help="Label components from the SIMULATION's own chain "
                         "attribution instead of matching a schedule. Takes the "
                         "chains sidecar from `phylogas ingest-abm`. Not every "
                         "simulation emits such a label; the schedule match is "
                         "the default because its truth is external.")
    sp.add_argument("--sim-label-column", dest="sim_label_column", default=None,
                    help="Column in --sim-labels to use (default: root_source, "
                         "else root_pid)")
    sp.add_argument("--seed-assignments", dest="seed_assignments", default=None,
                    help="Founder seed assignment CSV (<output_prefix>.seed_assignments.csv) "
                         "written by `phylogas paint`, for `benchmark.variant_source: seed`")
    sp.add_argument("--painted-metadata", dest="painted_metadata", default=None,
                    help="Painted metadata TSV (.xz/.gz supported) fallback for "
                         "`benchmark.variant_source: seed`")
    sp.add_argument("--seed-manifest", dest="seed_manifest", default=None,
                    help="Optional seed manifest CSV (*_seed_manifest.csv) mapping founder "
                         "strain IDs to sublineage/clade labels")
    sp.add_argument("--mode", default="bipartite", choices=["bipartite", "temporal"],
                    help="Matching strategy for --schedule (default: bipartite)")
    sp.add_argument("--column", default="variant_benchmark",
                    help="Output column name (default: variant_benchmark)")
    sp.add_argument("--out", required=True, help="Output CSV (.xz supported)")
    sp.set_defaults(func=cmd_assign_variants)

    # -- compare-strategies ------------------------------------------------
    sp = sub.add_parser("compare-strategies",
                        help="Run a BeyondBaseline sweep, then rank every strategy")
    sp.add_argument("--config", "-c", default=None)
    sp.add_argument("--truth", required=True, help="ABM truth traits JSON")
    sp.add_argument("--infections", required=True, help="ABM all-events transmission file")
    sp.add_argument("--linelist", default=None)
    sp.add_argument("--population", default=None)
    sp.add_argument("--algorithms", nargs="+", default=None)
    sp.add_argument("--stratifiers", nargs="+", default=None)
    sp.add_argument("--batch-size", dest="batch_size", type=int, default=None)
    sp.add_argument("--no-replacement", dest="no_replacement", action="store_true")
    sp.add_argument("--outdir", default=None)
    sp.add_argument("--out", default=None, help="Comparison CSV")
    sp.add_argument("--state-col", dest="state_col", default="county")
    sp.add_argument("--seed", type=int, default=None)
    sp.add_argument("--skip-sweep", dest="skip_sweep", action="store_true",
                    help="Score existing sample sets without re-running selection")
    sp.add_argument("--dry-run", "-n", dest="dry_run", action="store_true")
    sp.add_argument("--sweep-args", dest="sweep_args", nargs=argparse.REMAINDER, default=None,
                    help="Extra arguments passed through to beyond-baseline-sweep")
    sp.set_defaults(func=cmd_compare_strategies)

    # -- validate-config --------------------------------------------------
    sp = sub.add_parser("validate-config", help="Check the config and its inputs")
    sp.add_argument("--config", "-c", default="config.yaml")
    sp.set_defaults(func=cmd_validate_config)

    # -- fetch-data -------------------------------------------------------
    sp = sub.add_parser("fetch-data",
                        help="Download synthetic population files from the UVA Dataverse")
    sp.add_argument("--config", "-c", default=None)
    sp.add_argument("--states", nargs="+", metavar="ST",
                    help="State codes to fetch (va ca ga ma mn wa). Default: config population.state")
    sp.add_argument("--dest", default=None, help="Destination root (default: config data_dir)")
    sp.add_argument("--with-epihiper-inputs", dest="with_epihiper_inputs", action="store_true",
                    help="Also fetch the EpiHiper contact networks and persontrait "
                         "databases. Nothing in PhyloGAS reads these; only needed to "
                         "run the ABM yourself.")
    sp.add_argument("--decompress", action="store_true",
                    help="Decompress .xz after download. Off by default: pandas reads "
                         ".xz natively and these files expand ~6x.")
    sp.add_argument("--keep-compressed", dest="keep_compressed", action="store_true",
                    help="With --decompress, also keep the .xz original.")
    sp.add_argument("--no-build-demographics", dest="build_demographics",
                    action="store_false", default=True,
                    help="Skip building <state>_2_4_0_demographics.csv after download.")
    sp.add_argument("--fips", default=None, help="county FIPS -> name lookup CSV")
    sp.add_argument("--with-simulations", dest="with_simulations", action="store_true",
                    help="Also fetch the EpiHiper simulation replicates from Zenodo "
                         "(~0.4-0.6 GB per state). These are the transmission networks "
                         "`phylogas paint` consumes.")
    sp.add_argument("--with-rucc", dest="with_rucc", action="store_true",
                    help="Download the current Ruralurbancontinuumcodes2023.csv from "
                         "USDA ERS into data/. Optional: TwinSampler bundles the 2023 "
                         "table; point population.rucc_file here to use this copy.")
    sp.add_argument("--with-seeds", dest="with_seeds", action="store_true",
                    help="Also fetch per-state seed sequences from Cov-Spectrum. "
                         "Needed for states other than VA: the bundled seed FASTA is "
                         "Virginia Delta and will under-cover other states.")
    sp.add_argument("--with-training-sequences", "--training-sequences",
                    dest="with_training_sequences", action="store_true",
                    help="Also fetch the bulk Cov-Spectrum alignment that `phylogas "
                         "train` reads as genetic_painter.align_fasta. Uses "
                         "seq_prep.py's bulk mode over training.date_from/date_to, "
                         "defaulting to the painter's own window. Skipped if the "
                         "file is already present.")
    sp.add_argument("--pango", default=None,
                    help="Lineage for --with-seeds / --with-training-sequences "
                         "(default: config)")
    sp.add_argument("--include-sublineages", dest="include_sublineages",
                    action="store_true", default=None,
                    help="With --with-seeds / --with-training-sequences: include descendant lineages. Default: ON.")
    sp.add_argument("--no-include-sublineages", dest="include_sublineages",
                    action="store_false",
                    help="With --with-seeds / --with-training-sequences: match the named lineage exactly.")
    sp.add_argument("--insecure-download", dest="insecure_download",
                    action="store_true", default=None,
                    help="With --with-seeds: skip TLS verification for the cluster TSV "
                         "(expired UCSC certificate workaround).")
    sp.add_argument("--no-verify", dest="no_verify", action="store_true",
                    help="Skip MD5 verification of downloaded files.")
    sp.add_argument("--dry-run", "-n", dest="dry_run", action="store_true",
                    help="List what would be downloaded, then stop.")
    sp.set_defaults(func=cmd_fetch_data)

    # -- build-demographics -----------------------------------------------
    sp = sub.add_parser("build-demographics",
                        help="Join population files into the painter's demographics table")
    sp.add_argument("--persontrait", required=True)
    sp.add_argument("--person", required=True)
    sp.add_argument("--fips", required=True)
    sp.add_argument("--out", required=True)
    sp.add_argument("--household", default=None, help="needed for home_latitude/longitude")
    sp.add_argument("--residence", default=None, help="needed for home_latitude/longitude")
    sp.set_defaults(func=cmd_build_demographics)

    # -- export-microbetrace ----------------------------------------------
    from .microbetrace import add_microbetrace_arguments, run_from_args as cmd_export_microbetrace
    sp = sub.add_parser(
        "export-microbetrace",
        help="Export MicrobeTrace-ready FASTA, node metadata, and ground-truth link bundles",
    )
    add_microbetrace_arguments(sp)
    sp.set_defaults(func=cmd_export_microbetrace)

    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "command", None):
        parser.print_help()
        print("\nNot sure where to begin?  phylogas status")
        return 1
    return args.func(args) or 0


if __name__ == "__main__":
    raise SystemExit(main())
