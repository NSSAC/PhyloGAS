# ===========================================================================
# PhyloGAS pipeline
#
#   phylogas run --config config.yaml --cores all
#   phylogas run --config config.yaml --profile slurm
#
# or directly:
#   snakemake --configfile config.yaml --cores all
#
# Stage numbering matches the results/ directory layout in the README.
# ===========================================================================

import functools as _functools
import json as _json
import os
import sys
from pathlib import Path

try:                                    # the import path is stable, but do not
    from snakemake.exceptions import WorkflowError   # die at parse time over it
except ImportError:                     # pragma: no cover
    WorkflowError = ValueError

# The default config, only when none is given on the command line. As an
# unconditional directive it was loaded underneath every --configfile, so keys
# present only in config.yaml leaked into other runs.
if not config:
    configfile: "config.yaml"



# --------------------------------------------------------------------------
# Config access helpers
# --------------------------------------------------------------------------
def _expand_obj(obj):
    """Recursively expand {dotted.key} strings inside scalars, dicts, and lists."""
    if isinstance(obj, str):
        return _expand(obj)
    if isinstance(obj, dict):
        return {k: _expand_obj(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_expand_obj(v) for v in obj]
    return obj


def cfg(dotted, default=None):
    """Look up a dotted config key, with recursive {placeholder} expansion."""
    node = config
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            return default
        node = node[part]
    return _expand_obj(node)


def _expand(s, _depth=0):
    """Resolve {dotted.key} references the same way phylogas.config does."""
    import re
    if _depth > 10:
        return s
    def sub(m):
        node = config
        for part in m.group(1).split("."):
            if not isinstance(node, dict) or part not in node:
                return m.group(0)
            node = node[part]
        return str(node) if not isinstance(node, (dict, list)) else m.group(0)
    out = re.sub(r"\{([a-zA-Z0-9_.]+)\}", sub, s)
    return out if out == s else _expand(out, _depth + 1)


import os
import re


def _ascertainment_base():
    out = cfg("ascertainment.output", "")
    return re.sub(r"\.csv(\.gz|\.xz)?$", "", str(out)) if out else ""


def resolve_benchmark(key, kind):
    """'auto' | 'none' | <path> -> a path to depend on, or None.

    'auto' is the file this pipeline's line-list step writes, whether or not
    it exists yet. An explicit path is used if it exists (or is that same
    output). 'none' disables the benchmarks that need it.
    """
    raw = cfg(key, "auto")
    raw = "auto" if raw in (None, "") else str(raw)
    if raw.lower() in ("none", "skip", "off", "false"):
        return None
    produced = {"allevents": ALLEVENTS_OUT, "mugration": MUGRATION_OUT}[kind]
    if raw.lower() == "auto":
        # The pipeline's own line-list step writes both files, so 'auto' names
        # them as outputs-to-be rather than files that must already exist.
        # Snakemake then schedules each benchmark after ascertainment in the
        # same run. (Requiring existence made benchmarks vanish from a first
        # run and appear only on a second.)
        return produced
    cand = raw
    if os.path.normpath(cand) == os.path.normpath(produced):
        return produced
    alt = cand[:-3] if cand.endswith(".xz") else cand + ".xz"
    for p in (cand, alt):
        if os.path.exists(p):
            return p
    return None


RESULTS       = cfg("results_dir", "results")
# Derived settings -- location, start_tick, start_date -- filled by the same
# rule `phylogas` applies when it loads the config, so the painter and the
# line list cannot be handed different calendars or geography.
try:
    from phylogas.config import resolve_derived as _resolve_derived, ConfigError as _ConfigError
except ImportError:                     # pragma: no cover
    _resolve_derived = None
if _resolve_derived is not None:
    try:
        _resolve_derived(config, Path(workflow.configfiles[0]).parent
                         if workflow.configfiles else None, expand=_expand)
    except _ConfigError as _exc:
        raise WorkflowError(str(_exc))

PROJECT       = cfg("project_name", "phylogas")

# --------------------------------------------------------------------------
# The ABM's transmission log
#
# The painter and TwinSampler both read one EpiHiper-format log, whatever
# produced it. For EpiHiper that log is the simulation's own output; for a
# platform selected by `abm.type` it is derived first by rule ingest_abm.
# `phylogas.abm` owns that decision so the Snakefile and the CLI cannot
# disagree about which file the pipeline reads.
# --------------------------------------------------------------------------
try:
    from phylogas import abm as _abm
except ImportError:                     # pragma: no cover
    _abm = None

if _abm is not None:
    try:
        GRAPH = _expand(_abm.transmission_log(config))
        ABM_PLATFORM = _abm.platform(config)
        ABM_NEEDS_INGEST = _abm.needs_ingest(config)
        ABM_SOURCE = _expand(_abm.source(config)) if ABM_NEEDS_INGEST else GRAPH
        # Expanded like every other configured path: the default log name
        # carries {results_dir}, which itself carries {project_name}, and an
        # unexpanded brace would read as a Snakemake wildcard.
        _sidecars = {k: _expand(v) for k, v in
                     (_abm.sidecars(config) if ABM_NEEDS_INGEST else {}).items()}
    except _abm.AbmError as _exc:
        raise WorkflowError(str(_exc))
else:                                   # pragma: no cover
    GRAPH = cfg("epihiper.output_csv")
    ABM_PLATFORM, ABM_NEEDS_INGEST, ABM_SOURCE = "epihiper", False, GRAPH
    _sidecars = {}

ABM_CHAINS     = _sidecars.get("chains", "")
ABM_DETECTIONS = _sidecars.get("sim_detections", "")

try:
    from phylogas import ids as _ids
except ImportError:                     # pragma: no cover
    _ids = None

PATHOGEN_VIRUS = str(cfg("pathogen.virus", "ncov") or "ncov").strip()
if _ids is not None:
    try:
        PATHOGEN_STRAIN_TAG = _ids.resolve_strain_tag(
            cfg("pathogen.strain_tag", "EHip"), abm_type=ABM_PLATFORM
        )
    except ValueError as _exc:
        raise WorkflowError(str(_exc))
else:                                   # pragma: no cover
    _raw_tag = str(cfg("pathogen.strain_tag", "EHip") or "EHip").strip()
    PATHOGEN_STRAIN_TAG = (
        ("ESC" if ABM_PLATFORM == "escape" else "EHip")
        if _raw_tag.lower() == "auto"
        else _raw_tag
    )

THRESHOLD     = cfg("genetic_painter.entropy_thresholds")
PROBMATRIX    = cfg("genetic_painter.probability_matrix")
def _existing_variant(path):
    """The configured file, or its compressed / decompressed sibling on disk.

    fetch-data compresses the training alignment to .fasta.xz, while configs
    commonly name the plain .fasta; train reads either.
    """
    if not path or os.path.exists(path):
        return path
    for ext in (".xz", ".gz"):
        if os.path.exists(path + ext):
            return path + ext
        if path.endswith(ext) and os.path.exists(path[: -len(ext)]):
            return path[: -len(ext)]
    return path


ALIGN_FASTA   = _existing_variant(cfg("genetic_painter.align_fasta"))
PAINT_PREFIX  = cfg("genetic_painter.output_prefix", f"{RESULTS}/01_synthetic_genomes/{PROJECT}")

# genetic_painter.location is a mapping in YAML but the painter takes it as a
# JSON string, so it is read here once and shared with simulate_linelist.
_loc = cfg("genetic_painter.location", {}) or {}
if isinstance(_loc, str):
    import json as _json
    _loc = _json.loads(_loc)
LOCATION = _loc

_COMP         = cfg("genetic_painter.compression", "xz")
_EXT          = {"xz": ".xz", "bgzf": ".gz"}.get(_COMP, "")
PAINTED_FASTA = f"{PAINT_PREFIX}.sequences.fasta{_EXT}"
PAINTED_META  = f"{PAINT_PREFIX}.metadata.tsv{_EXT}"
SEED_ASSIGNMENTS = f"{PAINT_PREFIX}.seed_assignments.csv"

LINELIST      = cfg("ascertainment.output", f"{RESULTS}/02_simulated_linelists/linelist.csv")
SAMPLE_DIR    = cfg("sampling.outdir", f"{RESULTS}/03_sampled_datasets")
BENCH_DIR     = cfg("benchmark.outdir", f"{RESULTS}/05_benchmarks")
ALGORITHMS    = cfg("sampling.algorithms", ["surs"])

# Resolved once so every rule and the printed summary agree.
# Two different questions, so two names.
#
# ALLEVENTS_OUT is where simulate_linelist WILL write the all-events table:
# derived from ascertainment.output, no existence check. Declared as that
# rule's output and depended on by the all_infections arm, so the arm works on
# a clean project.
#
# ALLEVENTS is whether a file is there to SCORE, which is what the optional
# benchmark rules ask -- `benchmark.allevents: none` opts out, and `auto` on a
# project that has not run yet simply skips them. Resolving the arm's
# dependency that way meant it silently vanished on a first run and only
# appeared on a second, because the file it needs is produced during the run
# that would have used it.
# Derived from LINELIST, not from the raw config key: TwinSampler builds this
# sibling from whatever --out it was given, and --out is LINELIST. Deriving it
# the same way means the two cannot disagree, and it inherits LINELIST's
# fallback instead of collapsing to "" when the key is absent.
ALLEVENTS_OUT = re.sub(r"\.csv(\.gz|\.xz)?$", "", str(LINELIST)) + "_allevents.csv.xz"
MUGRATION_OUT = re.sub(r"\.csv(\.gz|\.xz)?$", "", str(LINELIST)) + "_mugration.json"
ALLEVENTS = resolve_benchmark("benchmark.allevents", "allevents")
MUGRATION = resolve_benchmark("benchmark.truth_mugration", "mugration")


# --------------------------------------------------------------------------
# Targets
# --------------------------------------------------------------------------
# Clock mode -> which `phylogas benchmark clock` invocations to make.
# docs/clock_modes.md explains why these are not interchangeable. Defined here
# rather than inside the nextstrain block because `rule all` needs it too, and
# the two must agree: a target nothing produces is a DAG error.
_CLOCK_MODES = {
    "operational": ["operational"],
    "generative":  ["truth", "inferred"],
    "both":        ["all"],
}


def _clock_invocations():
    mode = str(cfg("nextstrain.clock.mode", "both"))
    if mode not in _CLOCK_MODES:
        raise ValueError(
            f"nextstrain.clock.mode is '{mode}'; expected one of "
            f"{', '.join(sorted(_CLOCK_MODES))}. See docs/clock_modes.md.")
    return _CLOCK_MODES[mode]


def _nextstrain_targets():
    """Auspice JSONs and the clock CSV, when nextstrain is enabled.

    A function because the arm list and the clock mode are both read from
    config inside the `if cfg("nextstrain.enabled")` block below, which has
    not run yet when `rule all` is defined.
    """
    if not cfg("nextstrain.enabled", False):
        return []
    out = cfg("nextstrain.outdir", f"{RESULTS}/04_nextstrain_builds")
    targets = [f"{out}/{a}/auspice.json" for a in _ns_arms()]
    # Only ask for the CSV when a rule will exist to produce it.
    if _clock_invocations():
        targets.append(f"{BENCH_DIR}/clock_estimates.csv")
    return targets


def _target_variant() -> str:
    """Which variant's states to keep.

    Defaults to the variant token in genetic_painter.painted_prefix ("E2" ->
    "2") so the painter and the line list cannot end up describing different
    epidemics, and so an existing config needs no new key. Empty for a
    single-variant model whose states carry no variant token.
    """
    explicit = str(cfg("ascertainment.target_variant", "") or "").strip()
    if explicit:
        return explicit
    painted = str(cfg("genetic_painter.painted_prefix", "") or "")
    m = re.search(r"(\d+)$", painted)
    return m.group(1) if m else ""



def _recipe_scenario(rid: str) -> str:
    """Scenario half of a recipe id."""
    return rid.split("__", 1)[0] if "__" in rid else rid


def _sample_recipes() -> list:
    """Every recipe BeyondBaseline writes a sample file for, this run.

    The registry decides, not a scenario x algorithm cross product: a
    target-blind algorithm contributes one recipe per stride rather than one
    per scenario, so the product would declare outputs that are never
    written. Restricted to sampling.algorithms, which is what the runner is
    told to run.
    """
    want = {str(a).strip().lower() for a in (ALGORITHMS or []) if str(a).strip()}
    try:
        from scenarios_simulation.recipes import all_recipes
    except ImportError:
        # No registry: fall back to the recipes the tree needs, which is the
        # minimum that keeps the DAG buildable with PhyloGAS alone.
        return [r for r in _ns_recipes() if _recipe_algo(r) in want]

    return [r for r in all_recipes() if _recipe_algo(r) in want]


def _sample_files() -> list:
    """Paths of those sample files."""
    return [f"{SAMPLE_DIR}/{r}_samples.csv.xz" for r in _sample_recipes()]


@_functools.lru_cache(maxsize=None)
def _ns_recipes() -> tuple:
    """Recipe ids carried into the phylodynamic stage, one tree each.

    "all" means every id BeyondBaseline's registry knows. An id that the
    registry has collapsed -- a target-blind algorithm names only the axes it
    reads -- is translated to its canonical form here, so an older config
    keeps working and the DAG still builds exactly one tree per sample.
    """
    want = cfg("sampling.nextstrain_recipes", []) or []
    if isinstance(want, str):
        want = [want]
    want = [str(w).strip() for w in want if str(w).strip()]
    if not want:
        raise WorkflowError(
            'sampling.nextstrain_recipes is empty. Set it to one or more '
            'recipe ids from `scenarios-recipes`, e.g. ["4S__surs"], or '
            '"all".')

    try:
        from scenarios_simulation.recipes import all_recipes, aliases
    except ImportError:
        # PhyloGAS-only checkout: take the config at its word. "all" cannot be
        # expanded without the registry, so say which import is missing.
        if any(w.lower() == "all" for w in want):
            raise WorkflowError(
                'sampling.nextstrain_recipes is "all", which needs '
                "BeyondBaseline's recipe registry to expand. Install "
                "BeyondBaseline, or list the recipe ids explicitly.")
        return tuple(dict.fromkeys(want))

    known, alias = all_recipes(), aliases()
    if any(w.lower() == "all" for w in want):
        if len(want) > 1:
            raise WorkflowError(
                'sampling.nextstrain_recipes mixes "all" with specific ids; '
                "use one or the other.")
        # Only the algorithms this run samples: a recipe for an algorithm
        # absent from sampling.algorithms has no sample file to build from.
        algos = {str(a).strip().lower() for a in (ALGORITHMS or [])}
        every = [r for r in known if _recipe_algo(r) in algos]
        if not every:
            raise WorkflowError(
                f'sampling.nextstrain_recipes is "all", but no recipe matches '
                f"sampling.algorithms ({sorted(algos)}). Known algorithms: "
                f"{sorted({_recipe_algo(r) for r in known})}.")
        return tuple(every)

    out = []
    for w in want:
        rid = w if w in known else alias.get(w)
        if rid is None:
            raise WorkflowError(
                f"sampling.nextstrain_recipes has {w!r}, which is not a "
                f"recipe id. `scenarios-recipes` lists all {len(known)}.")
        if rid != w:
            # Collapsed: several grid cells share one sample, so two entries
            # could name the same tree. Deduplicated below.
            print(f"note: nextstrain_recipes {w!r} -> {rid!r} "
                  f"(that algorithm ignores the target distribution)",
                  file=sys.stderr)
        out.append(rid)
    return tuple(dict.fromkeys(out))


def _recipe_algo(rid: str) -> str:
    """Algorithm half of a recipe id, which is what BeyondBaseline samples by."""
    return rid.split("__", 1)[1] if "__" in rid else rid


def _ns_all_infections() -> bool:
    """Whether the control arm is requested.

    nextstrain.builds no longer carries an algorithm list -- which recipes get
    a tree is sampling.nextstrain_recipes -- so the only thing left to read
    from it is whether the all_infections arm is on.
    """
    for b in (cfg("nextstrain.builds", []) or []):
        if isinstance(b, dict) and b.get("type") == "all_infections":
            return True
    return False


def _ns_arms() -> list:
    """Every arm that gets a tree: one per recipe, plus the control if on.

    An arm name is a recipe id, which is also the sample filename stem and the
    ncov build suffix, so one string identifies the tree end to end.
    """
    if not cfg("nextstrain.enabled", False):
        return []
    return list(_ns_recipes()) + (["all_infections"]
                                  if _ns_all_infections() else [])


def _pkg_version(dist: str) -> str:
    """Installed version of a sibling package, for use as a rule `params`.

    Snakemake invalidates an output when a rule's params change, but it tracks
    files -- not the code that produced them. TwinSampler and BeyondBaseline
    are installed separately, so reinstalling one left its outputs looking
    current: a line list built with a swapped age map, or samples keyed on an
    all-NaN denominator, both survived a rerun untouched and had to be deleted
    by hand. Both now derive their version from git, so every commit changes
    this string and the affected stage rebuilds on its own.
    """
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version(dist)
    except PackageNotFoundError:
        # The rule's own command will fail with something clearer.
        return "absent"


def _seed_manifest_input(wildcards) -> dict:
    """The seed manifest beside the seed FASTA, when prep-seeds wrote one."""
    seeds = str(cfg("genetic_painter.seed_fasta", "") or "")
    stem = re.sub(r"\.(gz|xz)$", "", seeds)
    cand = stem.replace("_seed_sequences.fasta", "_seed_manifest.csv")
    return {"seed_manifest": cand} if cand != stem and os.path.exists(cand) else {}


def _rucc_override(wildcards) -> dict:
    """population.rucc_file as a named input, or nothing.

    TwinSampler ships the USDA 2023 table and uses it when --rucc is omitted,
    so this key is only for running against a different edition.
    """
    value = str(cfg("population.rucc_file", "") or "").strip()
    return {"rucc": value} if value else {}


def _required_path(dotted: str) -> str:
    """A config path that must be set, for use in an `input:` block.

    An empty value reaching `input:` becomes a nameless missing file, so fail
    at parse time naming the key instead.
    """
    value = str(cfg(dotted, "") or "").strip()
    if not value:
        raise WorkflowError(f"{dotted} is not set, and simulate_linelist requires it.")
    return value


rule all:
    """Default target: painted genomes plus every requested sampled subset."""
    input:
        PAINTED_FASTA,
        PAINTED_META,
        # One subset per recipe that gets a tree. The subset exists to feed
        # the tree, so when nextstrain is off there is nothing to subset.
        expand(f"{SAMPLE_DIR}/{PROJECT}.{{recipe}}.fasta{_EXT}",
               recipe=[a for a in _ns_arms() if a != "all_infections"]),
        _nextstrain_targets(),


rule paint_only:
    """Stop after the genetic painter (stages 1-2)."""
    input:
        PAINTED_FASTA,
        PAINTED_META,


# --------------------------------------------------------------------------
# Stage 0: seed acquisition
# --------------------------------------------------------------------------
_SEED_MODE = str(cfg("seeds.mode", "clustertracker") or "clustertracker").strip().lower()
if _SEED_MODE not in ("clustertracker", "local_fasta"):
    raise WorkflowError(
        f"seeds.mode is {_SEED_MODE!r}; expected 'clustertracker' (default) or 'local_fasta'."
    )

_LOCAL_SEED_SOURCE = str(cfg("seeds.source_fasta", "") or "").strip()
_LOCAL_SEED_BY_ROOT = cfg("seeds.source_fasta_by_root_source", None) or {}
_LOCAL_SEED_IN_SCHED = str(cfg("seeds.variant_schedule", "") or "").strip()
_LOCAL_SEED_DONOR_LIN = str(cfg("seeds.donor_lineages", "") or "").strip()
_LOCAL_SEED_DONOR_META = str(cfg("seeds.donor_metadata", "") or "").strip()

try:
    from phylogas.config import resolve_generated_schedule_path as _resolve_gen_sched
    _GENERATED_VARIANT_SCHEDULE = _resolve_gen_sched(config, expand=_expand)
except ImportError:                     # pragma: no cover
    _GENERATED_VARIANT_SCHEDULE = None

# Do not add a rule producing the seed FASTA (or schedule) when both already
# sit on disk as primary inputs unless an upstream input changed -- wait: for
# clustertracker, if genetic_painter.seed_fasta and _GENERATED_VARIANT_SCHEDULE
# specify the exact same path (degenerate), dedup cleanly:
if (
    _GENERATED_VARIANT_SCHEDULE
    and str(cfg("genetic_painter.seed_fasta", "") or "")
    and os.path.normpath(_GENERATED_VARIANT_SCHEDULE)
    == os.path.normpath(str(cfg("genetic_painter.seed_fasta", "")))
):
    _GENERATED_VARIANT_SCHEDULE = None


def _local_seed_inputs(wildcards):
    ins = {"graph": GRAPH}
    if ABM_NEEDS_INGEST and ABM_CHAINS:
        ins["chains"] = ABM_CHAINS
    if _LOCAL_SEED_SOURCE:
        ins["source_fasta"] = _LOCAL_SEED_SOURCE
    if isinstance(_LOCAL_SEED_BY_ROOT, dict):
        for k, v in sorted(_LOCAL_SEED_BY_ROOT.items()):
            if v:
                ins[f"pool_{k}"] = _expand(str(v))
    if _LOCAL_SEED_IN_SCHED and _LOCAL_SEED_IN_SCHED.lower() not in ("none", "off", "false"):
        ins["input_schedule"] = _LOCAL_SEED_IN_SCHED
    if _LOCAL_SEED_DONOR_LIN and _LOCAL_SEED_DONOR_LIN.lower() not in ("none", "off", "false"):
        ins["donor_lineages"] = _LOCAL_SEED_DONOR_LIN
    if _LOCAL_SEED_DONOR_META and _LOCAL_SEED_DONOR_META.lower() not in ("none", "off", "false"):
        ins["donor_metadata"] = _LOCAL_SEED_DONOR_META
    return ins


if _SEED_MODE == "clustertracker":

    if _GENERATED_VARIANT_SCHEDULE:

        rule prep_seeds:
            """Fetch seed sequences for the variant of interest and build a schedule."""
            output:
                seeds=cfg("genetic_painter.seed_fasta"),
                schedule=_GENERATED_VARIANT_SCHEDULE,
            params:
                folder=cfg("seeds.output_folder", "data/importations/sequences"),
                state=cfg("population.state_name", "Virginia"),
                pango=cfg("variant.pango", "B.1.617.2"),
                outlier=cfg("seeds.outlier_method", "none"),
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
                abm_arg=(f" --abm-config {cfg('abm.config')}" if cfg("abm.config", "") else ""),
            shell:
                "phylogas prep-seeds --config {params.config} "
                "--state {params.state} --pango {params.pango} "
                "--outlier-method {params.outlier} --seed-mode "
                "--output-folder {params.folder}{params.abm_arg}"

    else:

        rule prep_seeds:
            """Fetch seed sequences for the variant of interest and build a schedule.

            Seed QC (seeds.qc: nextclade) wants nextclade from the ncov checkout, but
            that is deliberately NOT declared as an input. Seeds are long-lived and
            the checkout is not: making it a dependency would re-fetch every seed
            whenever the checkout was re-cloned, changing the seed FASTA and forcing
            a repaint. slurm/prepare_inputs.sh runs `phylogas ncov-checkout` before
            Snakemake, so it is there in practice; when it is not, the screen says so
            and falls back (see seqprep/seed_qc.py).
            """
            output:
                seeds=cfg("genetic_painter.seed_fasta"),
            params:
                folder=cfg("seeds.output_folder", "data/importations/sequences"),
                state=cfg("population.state_name", "Virginia"),
                pango=cfg("variant.pango", "B.1.617.2"),
                outlier=cfg("seeds.outlier_method", "none"),
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
                abm_arg=(f" --abm-config {cfg('abm.config')}" if cfg("abm.config", "") else ""),
            shell:
                "phylogas prep-seeds --config {params.config} "
                "--state {params.state} --pango {params.pango} "
                "--outlier-method {params.outlier} --seed-mode "
                "--output-folder {params.folder}{params.abm_arg}"

elif _LOCAL_SEED_SOURCE or _LOCAL_SEED_BY_ROOT:
    # When seeds.mode is 'local_fasta' and a donor pool is configured via
    # seeds.source_fasta (or seeds.source_fasta_by_root_source), expand and
    # screen one seed genome per ABM root introduction into genetic_painter.seed_fasta.
    # When `benchmark.variant_schedule` points to a generated schedule path
    # (rather than a pre-existing static overlay CSV), declare `schedule` in
    # `output:` as well so Snakemake wires `prep_seeds -> assign_variants`.
    if _GENERATED_VARIANT_SCHEDULE:

        rule prep_seeds:
            """Screen local donor FASTA(s), pair one seed genome per ABM root introduction, and write variant schedule."""
            input:
                unpack(_local_seed_inputs),
            output:
                seeds=cfg("genetic_painter.seed_fasta"),
                schedule=_GENERATED_VARIANT_SCHEDULE,
            params:
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
                sampling=cfg("seeds.sampling", "cycle"),
                seed=cfg("random_seed", 42),
                painted_prefix=cfg("genetic_painter.painted_prefix", "E2"),
                donor_date_mode=cfg("seeds.donor_date_mode", ""),
                donor_date_min=cfg("seeds.donor_date_min", ""),
                donor_date_max=cfg("seeds.donor_date_max", ""),
                donor_window_days=cfg("seeds.donor_window_days", 21),
                donor_max_window_days=cfg("seeds.donor_max_window_days", ""),
                chains_arg=(f" --chains {ABM_CHAINS}" if (ABM_NEEDS_INGEST and ABM_CHAINS) else ""),
            shell:
                "phylogas prep-seeds --config {params.config} --mode local_fasta "
                "--graph {input.graph}{params.chains_arg} --out {output.seeds} "
                "--out-schedule {output.schedule}"

    else:

        rule prep_seeds:
            """Screen local donor FASTA(s) and pair one seed genome per ABM root introduction."""
            input:
                unpack(_local_seed_inputs),
            output:
                seeds=cfg("genetic_painter.seed_fasta"),
            params:
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
                sampling=cfg("seeds.sampling", "cycle"),
                seed=cfg("random_seed", 42),
                painted_prefix=cfg("genetic_painter.painted_prefix", "E2"),
                donor_date_mode=cfg("seeds.donor_date_mode", ""),
                donor_date_min=cfg("seeds.donor_date_min", ""),
                donor_date_max=cfg("seeds.donor_date_max", ""),
                donor_window_days=cfg("seeds.donor_window_days", 21),
                donor_max_window_days=cfg("seeds.donor_max_window_days", ""),
                chains_arg=(f" --chains {ABM_CHAINS}" if (ABM_NEEDS_INGEST and ABM_CHAINS) else ""),
            shell:
                "phylogas prep-seeds --config {params.config} --mode local_fasta "
                "--graph {input.graph}{params.chains_arg} --out {output.seeds}"



# --------------------------------------------------------------------------
# Stage 0b: ABM ingestion
#
# Only created when the configured platform needs it. For EpiHiper the log is
# the simulation's own output and no rule should claim to produce it -- a rule
# whose output already exists as a primary input would make Snakemake treat a
# downloaded replicate as something it could rebuild.
# --------------------------------------------------------------------------
if ABM_NEEDS_INGEST:

    rule ingest_abm:
        """Normalise the simulation platform's output into a transmission log.

        The sidecars are declared as outputs so Snakemake tracks and cleans
        them, and so a rule that reads the chain labels can depend on this one
        rather than on their existence.
        """
        input:
            run=ABM_SOURCE,
        output:
            log=GRAPH,
            chains=ABM_CHAINS,
            detections=ABM_DETECTIONS,
        params:
            config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
            # Not passed to the command -- the adapter reads them from the
            # config. Declared so changing either, or reinstalling PhyloGAS,
            # re-ingests rather than leaving a stale log in place.
            sim_detections=cfg("escape.sim_detections", "ignore"),
            variant_token=cfg("escape.variant_token", 2),
            phylogas_version=_pkg_version("phylogas"),
        shell:
            "phylogas ingest-abm --config {params.config} --out {output.log}"


# --------------------------------------------------------------------------
# Stage 1: entropy training ("the Map")
# --------------------------------------------------------------------------
rule train_entropy:
    """Derive per-site entropy thresholds and the substitution matrix from an MSA.

    Deterministic given the same MSA, so Snakemake will skip it on reruns.
    """
    input:
        msa=ALIGN_FASTA,
    output:
        thresholds=THRESHOLD,
        probmatrix=PROBMATRIX,
    params:
        config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
    shell:
        "phylogas train --config {params.config} --align-fasta {input.msa}"


# --------------------------------------------------------------------------
# Stage 2: the Genetic Painter
# --------------------------------------------------------------------------
_PAINTER_SEED_PAIRING = str(cfg("genetic_painter.seed_pairing", "day") or "day").strip().lower()
if _PAINTER_SEED_PAIRING not in ("day", "bipartite", "positional"):
    raise WorkflowError(
        f"genetic_painter.seed_pairing is {_PAINTER_SEED_PAIRING!r}; "
        f"expected 'day' (default), 'bipartite', or 'positional'."
    )
_PAINTER_SEED_SCHEDULE = str(cfg("genetic_painter.seed_schedule", "") or "").strip()


def _painter_extra_inputs(wildcards):
    ins = dict(_seed_manifest_input(wildcards))
    if _PAINTER_SEED_SCHEDULE and _PAINTER_SEED_SCHEDULE.lower() not in ("none", "off", "false"):
        ins["seed_schedule"] = _PAINTER_SEED_SCHEDULE
    return ins


rule paint_network:
    """Overlay evolving viral genomes onto the EpiHiper transmission network.

    Single-threaded in the painting loop; `threads` is sized for the external
    multi-threaded xz writer, which is otherwise the throughput bottleneck.
    """
    input:
        # unpack() is positional, so it must precede the keyword inputs.
        # Regenerated seeds must repaint: the manifest says which importation
        # each record founds, so a new one can change every pairing.
        unpack(_painter_extra_inputs),
        thresholds=THRESHOLD,
        probmatrix=PROBMATRIX,
        graph=GRAPH,
        seeds=cfg("genetic_painter.seed_fasta"),
    output:
        fasta=PAINTED_FASTA,
        metadata=PAINTED_META,
        seed_assignments=SEED_ASSIGNMENTS,
    threads: cfg("genetic_painter.compression_threads", 8) or 1
    resources:
        mem_mb=cfg("resources.paint_mem_mb", 64000),
        runtime=cfg("resources.paint_runtime_min", 240),
    params:
        config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
        # Not passed to the command -- the painter reads them from the config.
        # Declared so that changing any of them, or reinstalling PhyloGAS,
        # invalidates the painted set. Without this a 400-tick painting stayed
        # "up to date" after num_ticks was cut to 300.
        start_tick=cfg("genetic_painter.start_tick"),
        num_ticks=cfg("genetic_painter.num_ticks"),
        start_date=cfg("genetic_painter.start_date"),
        painted_prefix=cfg("genetic_painter.painted_prefix", "E2"),
        seed_pairing=_PAINTER_SEED_PAIRING,
        seed_schedule=_PAINTER_SEED_SCHEDULE,
        virus=PATHOGEN_VIRUS,
        strain_tag=PATHOGEN_STRAIN_TAG,
        mutation_model=cfg("genetic_painter.mutation_model", "rate_limit"),
        mutation_rate_per_cycle=cfg("genetic_painter.mutation_rate_per_cycle", None),
        initial_viral_load=cfg("genetic_painter.initial_viral_load", 10),
        # Sets the emergent molecular clock, so a change must repaint.
        peak_viral_load=cfg("genetic_painter.peak_viral_load", None),
        rt_early_population_threshold=cfg(
            "genetic_painter.rt_early_population_threshold", None),
        burst_distribution=cfg("genetic_painter.burst_distribution", None),
        mean_burst_size=cfg("genetic_painter.mean_burst_size", None),
        median_burst_size=cfg("genetic_painter.median_burst_size", None),
        burst_sigma=cfg("genetic_painter.burst_sigma", None),
        min_burst_size=cfg("genetic_painter.min_burst_size", None),
        max_burst_size=cfg("genetic_painter.max_burst_size", None),
        random_seed=cfg("random_seed", 42),
        phylogas_version=_pkg_version("phylogas"),
    shell:
        "phylogas paint --config {params.config} "
        "--analysis-type generate_sequence "
        "--compression-threads {threads}"


# --------------------------------------------------------------------------
# Stage 3: ascertainment  (TwinSampler)
# --------------------------------------------------------------------------
rule simulate_linelist:
    """Apply the 'lens of ascertainment' to produce a realistic, biased linelist.

    Provided by the TwinSampler package (installed via environment.yml).
    """
    input:
        # Optional override of the RUCC table TwinSampler bundles. Present
        # as an input only when configured, so a refreshed file still
        # triggers a rerun.
        unpack(_rucc_override),
        # Required by simulate_linelist, so inputs rather than params:
        # Snakemake checks them when it builds the DAG.
        graph=GRAPH,
        people=cfg("population.demographics_file", cfg("population.persontrait_file", "")),
        households=_required_path("population.household_file"),
        ascertain=_required_path("ascertainment.parameters"),
    output:
        linelist=LINELIST,
        # Written because the shell always passes --output_all_events.
        # Declared so Snakemake tracks and cleans it, and so the
        # all_infections arm can depend on it rather than on its existence.
        allevents=ALLEVENTS_OUT,
        # Also always written (TwinSampler derives it from --out). Declared so
        # benchmark_mugration can depend on it within the same run.
        mugration=MUGRATION_OUT,
    params:
        start_date=cfg("genetic_painter.start_date"),
        start_tick=cfg("genetic_painter.start_tick"),
        stop_tick=(cfg("genetic_painter.start_tick", 0) + cfg("genetic_painter.num_ticks", 0)),
        seed=cfg("random_seed", 42),
        schedule=cfg("ascertainment.schedule_input", ""),
        schedule_arg=(f" --schedule_input {_json.dumps(str(cfg('ascertainment.schedule_input')))}"
                      if str(cfg("ascertainment.schedule_input", "") or "").strip() else ""),
        # TwinSampler changed its own default to just_components when
        # benchmark variant assignment moved to `phylogas assign-variants`.
        # This fallback used to say variant_bipartite, which would have
        # silently re-enabled the moved step for a config without the key.
        variant_mode=cfg("ascertainment.variant_mode", "just_components"),
        # Geography must match what the painter puts in its FASTA headers:
        # both build the Nextstrain `strain` id from these, and ncov joins
        # sequences to metadata on that string. Single source of truth.
        country=LOCATION.get("country", "USA"),
        region=LOCATION.get("region", "North America"),
        division=LOCATION.get("division", "Virginia"),
        division_abbr=LOCATION.get("divisionAbbr", "VA"),
        virus=PATHOGEN_VIRUS,
        strain_tag=PATHOGEN_STRAIN_TAG,
        virus_arg=(f" --virus {_json.dumps(PATHOGEN_VIRUS)}"
                   if PATHOGEN_VIRUS != "ncov" else ""),
        strain_tag_arg=(f" --strain_tag {PATHOGEN_STRAIN_TAG}"
                        if PATHOGEN_STRAIN_TAG != "EHip" else ""),
        # One variant only, applied before the time filter.
        target_variant_arg=(f" --target_variant {_target_variant()}"
                            if _target_variant() else ""),
        prefix_override=_json.dumps(
            cfg("ascertainment.prefix_override",
                ["A", "P", "I", "dM", "hM"])),
        # Not passed to the command; present so a TwinSampler reinstall
        # invalidates this line list.
        twin_sampler_version=_pkg_version("twin-sampler"),
        rucc_arg=lambda wc, input: (f" --rucc {input.rucc}"
                                    if "rucc" in input.keys() else ""),
    shell:
        "simulate_linelist --epihiper {input.graph} --people {input.people} "
        "--households {input.households}{params.rucc_arg} "
        "--ascertain {input.ascertain} --start_date {params.start_date} "
        "--start_tick {params.start_tick} --stop_tick {params.stop_tick} "
        "--out {output.linelist} --seed {params.seed} --output_all_events"
        "{params.schedule_arg} --variant_mode {params.variant_mode} "
        "--country {params.country:q} --region {params.region:q} "
        "--division {params.division:q} --division_abbr {params.division_abbr:q} "
        "--prefix_override {params.prefix_override:q}"
        "{params.virus_arg}{params.strain_tag_arg}{params.target_variant_arg}"


# --------------------------------------------------------------------------
# Stage 4: adaptive sampling  (BeyondBaseline)
# --------------------------------------------------------------------------
# The sampler's calendar, resolved once into a file that both the sampler and
# `benchmark truth` read, so a scoring window always covers exactly the weeks
# the samples were drawn from. "auto" puts week 0 on the first week of the
# all-events file -- the simulated window being benchmarked.
SAMPLING_START = str(cfg("sampling.start_date", "auto") or "auto")
SAMPLING_MIN_POOL = str(cfg("sampling.min_pool", "") or "")
MIN_POOL_ARG = f"--min-pool {SAMPLING_MIN_POOL} " if SAMPLING_MIN_POOL else ""
SAMPLING_CALENDAR = f"{SAMPLE_DIR}/sampling_start_date.txt"


rule sampling_calendar:
    """Resolve the sampler's --start-date (see sampling.start_date)."""
    input:
        linelist=LINELIST,
        allevents=ALLEVENTS_OUT,
    output:
        SAMPLING_CALENDAR,
    params:
        start=SAMPLING_START,
    shell:
        "phylogas sampling-calendar --allevents {input.allevents} "
        "--linelist {input.linelist} --start-date {params.start} "
        f"{MIN_POOL_ARG}"
        "--out {output}"


_SAMPLING_VIABLE_ONLY = bool(cfg("sampling.viable_only", False))
SAMPLING_LINELIST = (
    f"{SAMPLE_DIR}/linelist_viable.csv.xz" if _SAMPLING_VIABLE_ONLY else LINELIST
)

if _SAMPLING_VIABLE_ONLY:

    rule filter_viable_linelist:
        """Restrict the sampler's candidate swab pool to `specimen_viable == 1`,
        while leaving the full reported `LINELIST` intact for Horvitz-Thompson
        and KL denominators in `benchmark_truth`."""
        input:
            linelist=LINELIST,
        output:
            viable=SAMPLING_LINELIST,
        shell:
            "phylogas filter-viable-linelist --linelist {input.linelist} --out {output.viable}"


rule sample_scenarios:
    """Select which cases get sequenced, under a fixed budget.

    Provided by the BeyondBaseline package (installed via environment.yml).
    """
    input:
        linelist=SAMPLING_LINELIST,
        population=cfg("population.demographics_file", cfg("population.persontrait_file", "")),
        calendar=SAMPLING_CALENDAR,
    output:
        # Every sample file the run produces, from BeyondBaseline's registry.
        # One rule rather than one per algorithm: the runner loops scenarios
        # x algorithms internally, so invoking it once per algorithm would
        # re-walk the whole scenario sweep each time. Registry-derived rather
        # than a cross product because a target-blind algorithm writes one
        # file per stride, not one per scenario.
        samples=_sample_files(),
    params:
        outdir=SAMPLE_DIR,
        batch=cfg("sampling.batch_size", 400),
        seed=cfg("random_seed", 42),
        norepl="--no-replacement" if cfg("sampling.no_replacement", True) else "",
        algorithms=" ".join(str(a) for a in ALGORITHMS),
        # Not passed to the command; present so a BeyondBaseline reinstall
        # invalidates these samples.
        beyond_baseline_version=_pkg_version("beyond-baseline"),
    shell:
        "scenarios-runner --linelist {input.linelist} "
        "--population {input.population} --outdir {params.outdir} "
        "--batch-size {params.batch} --seed {params.seed} {params.norepl} "
        "--start-date $(cat {input.calendar}) "
        f"{MIN_POOL_ARG}"
        "--save-samples --algorithms {params.algorithms}"


# --------------------------------------------------------------------------
# Stage 5: FASTA subsetting
# --------------------------------------------------------------------------
rule subset_fasta:
    """Pull the selected strains out of the full ground-truth FASTA."""
    input:
        fasta=PAINTED_FASTA,
        samples=f"{SAMPLE_DIR}/{{recipe}}_samples.csv.xz",
    output:
        # Named by recipe, not algorithm: two recipes can share an algorithm
        # (1S__surs and 4S__surs), and an algorithm-named output would have
        # them overwrite each other.
        fasta=f"{SAMPLE_DIR}/{PROJECT}.{{recipe}}.fasta{_EXT}",
    shell:
        "phylogas subset-fasta -m {input.samples} -f {input.fasta} -o {output.fasta}"


# --------------------------------------------------------------------------
# Stage 6: phylodynamic reconstruction  (Nextstrain / Augur)
# --------------------------------------------------------------------------
if cfg("nextstrain.enabled", False):

    try:
        from phylogas.nextstrain_recipes import resolve_pathogen_recipe as _resolve_ns_recipe
        _NS_RECIPE = _resolve_ns_recipe(
            config,
            Path(workflow.basedir),
            recipe_override=(cfg("nextstrain.recipe", "ncov") or "ncov"),
            recipe_dir_override=(cfg("nextstrain.recipe_dir", "") or None),
            backend_override=(cfg("nextstrain.backend", "") or None),
        )
        NS_BACKEND = _NS_RECIPE.backend
        NS_JSON_PREFIX = str(
            cfg("nextstrain.auspice_json_prefix", "") or _NS_RECIPE.auspice_json_prefix or "ncov"
        )
    except ImportError:
        NS_BACKEND = str(cfg("nextstrain.backend", "workflow_repo") or "workflow_repo")
        NS_JSON_PREFIX = str(cfg("nextstrain.auspice_json_prefix", "ncov") or "ncov")
    except Exception as _ns_exc:
        raise WorkflowError(str(_ns_exc))

    NS_DIR    = cfg("nextstrain.dir", "")
    NS_STAGE  = cfg("nextstrain.stage_subdir", "data/phylogas")
    NS_RUNNER = cfg("nextstrain.runner", "nextstrain")
    NS_CONDA_PREFIX = cfg("nextstrain.conda_prefix", "")
    NS_OUT    = cfg("nextstrain.outdir", f"{RESULTS}/04_nextstrain_builds")
    NS_STAGE_BASE = f"{NS_OUT}/_stage" if NS_BACKEND == "generic_augur" else NS_DIR

    NS_STRATEGY_ARMS = _ns_recipes()
    NS_ALL_INFECTIONS = _ns_all_infections()
    NS_ARMS = _ns_arms()

    NS_CLOCK = _clock_invocations()

    if NS_BACKEND == "workflow_repo":

        rule ncov_checkout:
            """Clone this project's own Nextstrain workflow checkout on first use."""
            output:
                f"{NS_DIR}/Snakefile",
            params:
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
            shell:
                "phylogas ncov-checkout --config {params.config}"

    def _ns_checkout_dep(wildcards):
        return {"ncov": f"{NS_DIR}/Snakefile"} if NS_BACKEND == "workflow_repo" else {}

    rule nextstrain_config_strategy:
        """Render, stage and validate the Stage 04 config for one sampling arm."""
        wildcard_constraints:
            recipe=("|".join(re.escape(r) for r in NS_STRATEGY_ARMS)
                    if NS_STRATEGY_ARMS else "$^")
        input:
            unpack(_ns_checkout_dep),
            fasta=f"{SAMPLE_DIR}/{PROJECT}.{{recipe}}.fasta{_EXT}",
            metadata=f"{SAMPLE_DIR}/{{recipe}}_samples.csv.xz",
        output:
            configfile=f"{NS_STAGE_BASE}/{NS_STAGE}/{{recipe}}/config.yaml",
        params:
            config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
            ns_recipe=cfg("nextstrain.recipe", "ncov"),
            ns_recipe_dir=cfg("nextstrain.recipe_dir", ""),
            ns_backend=NS_BACKEND,
        shell:
            "phylogas nextstrain-config --config {params.config} "
            "--build-type strategy --recipe {wildcards.recipe}"

    if NS_ALL_INFECTIONS:

        rule nextstrain_config_all_infections:
            """The specialised arm: every painted infection plus the all-events
            line list, capped by the country_17k scheme."""
            input:
                unpack(_ns_checkout_dep),
                fasta=PAINTED_FASTA,
                metadata=ALLEVENTS_OUT,
            output:
                configfile=f"{NS_STAGE_BASE}/{NS_STAGE}/all_infections/config.yaml",
            params:
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
                ns_recipe=cfg("nextstrain.recipe", "ncov"),
                ns_recipe_dir=cfg("nextstrain.recipe_dir", ""),
                ns_backend=NS_BACKEND,
            shell:
                "phylogas nextstrain-config --config {params.config} "
                "--build-type all_infections"

    if NS_BACKEND == "generic_augur":

        rule nextstrain_build:
            """Run the self-contained disease-agnostic Augur pipeline for one arm."""
            wildcard_constraints:
                arm=("|".join(re.escape(a) for a in NS_ARMS)
                     if NS_ARMS else "$^")
            input:
                configfile=f"{NS_STAGE_BASE}/{NS_STAGE}/{{arm}}/config.yaml",
                variants=([f"{BENCH_DIR}/allevents_variants.csv.xz"] if ALLEVENTS else []),
            output:
                auspice=f"{NS_OUT}/{{arm}}/auspice.json",
            params:
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
            threads: 8
            shell:
                "phylogas nextstrain-build --config {params.config} "
                "--arm {wildcards.arm} --threads {threads}"

    else:

        rule nextstrain_build:
            """Run the external Nextstrain pathogen workflow checkout."""
            wildcard_constraints:
                arm=("|".join(re.escape(a) for a in NS_ARMS)
                     if NS_ARMS else "$^")
            input:
                configfile=f"{NS_DIR}/{NS_STAGE}/{{arm}}/config.yaml",
            output:
                auspice=f"{NS_OUT}/{{arm}}/auspice.json",
            params:
                ns_dir=NS_DIR,
                rel_config=f"{NS_STAGE}/{{arm}}/config.yaml",
                runner=NS_RUNNER,
                conda_prefix=(f"--conda-prefix {NS_CONDA_PREFIX}"
                              if NS_CONDA_PREFIX else ""),
                project=PROJECT,
                json_prefix=NS_JSON_PREFIX,
            threads: 8
            shell:
                r"""
                exec 9>"{params.ns_dir}/.phylogas_ncov.lock"
                flock -x 9
                rm -f {params.ns_dir}/results/combined_sequences_for_subsampling.fasta.xz \
                      {params.ns_dir}/results/combined_metadata.tsv.xz \
                      {params.ns_dir}/results/index.tsv.xz
                if [ "{params.runner}" = "nextstrain" ]; then
                    nextstrain build {params.ns_dir} \
                        --configfile {params.rel_config} \
                        --cores {threads} --rerun-incomplete --nolock
                else
                    snakemake --snakefile {params.ns_dir}/Snakefile \
                        --directory {params.ns_dir} \
                        --configfile {params.ns_dir}/{params.rel_config} \
                        --use-conda {params.conda_prefix} \
                        --cores {threads} --rerun-incomplete --nolock
                fi
                mkdir -p $(dirname {output.auspice})
                cp {params.ns_dir}/auspice/{params.json_prefix}_{params.project}_{wildcards.arm}.json \
                   {output.auspice}
                """

    if NS_CLOCK:

        rule clock_estimates:
            """Measure, infer and record the molecular clock rate per arm."""
            input:
                fasta=PAINTED_FASTA,
                metadata=PAINTED_META,
                auspice=([f"{NS_OUT}/{a}/auspice.json" for a in NS_ARMS]
                         if any(m in ("all", "inferred", "operational")
                                for m in NS_CLOCK) else []),
            output:
                csv=f"{BENCH_DIR}/clock_estimates.csv",
            params:
                config=workflow.configfiles[0] if workflow.configfiles else "config.yaml",
                arms=" ".join(NS_ARMS),
                modes=" ".join(NS_CLOCK),
                stage_base=NS_STAGE_BASE,
                project=PROJECT,
            shell:
                r"""
                for arm in {params.arms}; do
                  for mode in {params.modes}; do
                    phylogas benchmark clock --config {params.config}                         --arm "$arm" --mode "$mode"                         --build-dir {params.stage_base}/results/{params.project}_"$arm"                         --out {output.csv} || true
                  done
                done
                test -f {output.csv} || : > {output.csv}
                """


# --------------------------------------------------------------------------
# Stage 7: benchmarking
# --------------------------------------------------------------------------
# Compares the inferred tree against the painter's ground truth
# (topological F1, mugration cosine similarity).
#
# Where the variant labels come from. "schedule" (the default) matches each
# transmission component against a real importation schedule, which is what
# makes prevalence a benchmark: the truth is external to the simulation.
# "simulation" takes the label from the simulation's own chain attribution
# instead -- available only for a platform that states one, and a weaker
# benchmark because the truth then comes from the thing being scored.
_VARIANT_SOURCE = str(cfg("benchmark.variant_source", "schedule") or "schedule").lower()
if _VARIANT_SOURCE not in ("schedule", "simulation", "seed"):
    raise WorkflowError(
        f"benchmark.variant_source is {_VARIANT_SOURCE!r}; expected 'schedule' "
        f"(the default), 'seed', or 'simulation'.")
if _VARIANT_SOURCE == "simulation" and not ABM_CHAINS:
    raise WorkflowError(
        f"benchmark.variant_source is 'simulation' but abm.type "
        f"'{ABM_PLATFORM}' writes no chain labels. Use 'schedule', 'seed', or a "
        f"platform whose output states which chain each infection descends "
        f"from (see docs/abm_platforms.md).")

if _PAINTER_SEED_PAIRING == "bipartite" and _VARIANT_SOURCE == "schedule":
    _raw_vs = str(cfg("benchmark.variant_schedule", "") or "").strip()
    if _GENERATED_VARIANT_SCHEDULE or (
        _PAINTER_SEED_SCHEDULE
        and _raw_vs
        and os.path.normpath(_PAINTER_SEED_SCHEDULE) == os.path.normpath(_raw_vs)
    ):
        print(
            "note: both genetic_painter.seed_pairing='bipartite' and "
            "benchmark.variant_source='schedule' are active against the same schedule. "
            "Set benchmark.variant_source='seed' to derive benchmark labels directly "
            "from the paired founder sequences without running a second bipartite match.",
            file=sys.stderr,
        )


def _variant_label_input(wildcards):
    """The truth file the labels are read from, by `benchmark.variant_source`."""
    if _VARIANT_SOURCE == "simulation":
        # An output of rule ingest_abm, so Snakemake schedules the ingest first.
        return {"labels": ABM_CHAINS}
    if _VARIANT_SOURCE == "seed":
        ins = {
            "seed_assignments": SEED_ASSIGNMENTS,
            "painted_meta": PAINTED_META,
        }
        ins.update(_seed_manifest_input(wildcards))
        return ins
    # benchmark.variant_schedule: the prep-seeds sublineage schedule by
    # default, or an overlay. ascertainment.schedule_input is the older key
    # and is still honoured when the new one is absent.
    return {"schedule": (cfg("benchmark.variant_schedule", "")
                         or cfg("ascertainment.schedule_input", ""))}


def _variant_label_arg(wildcards, input):
    if _VARIANT_SOURCE == "simulation":
        return f"--sim-labels {input.labels}"
    if _VARIANT_SOURCE == "seed":
        man_arg = f" --seed-manifest {input.seed_manifest}" if "seed_manifest" in input.keys() else ""
        return (
            f"--seed-assignments {input.seed_assignments} "
            f"--painted-metadata {input.painted_meta}{man_arg}"
        )
    return f"--schedule {input.schedule}"


if ALLEVENTS:

 rule assign_variants:
     """Attach benchmark variant labels to transmission components.

     Moved here from TwinSampler: these labels are ground truth for prevalence
     estimation, matched against a real importation schedule, and deliberately
     independent of the lineage a genome implies.

     `benchmark.variant_source` chooses between that schedule match and the
     simulation's own chain attribution.
     """
     input:
         unpack(_variant_label_input),
         allevents=ALLEVENTS or "",
     output:
         csv=f"{BENCH_DIR}/allevents_variants.csv.xz",
     params:
         mode=cfg("benchmark.variant_mode", "bipartite"),
         # Which truth the labels come from. Declared so switching source
         # relabels rather than leaving the previous run's labels in place.
         source=_VARIANT_SOURCE,
         arg=_variant_label_arg,
     shell:
         "phylogas assign-variants --allevents {input.allevents} "
         "{params.arg} --mode {params.mode} --out {output.csv}"


 rule benchmark_truth:
      """Score sampled sets against ABM ground truth."""
      input:
          samples=_sample_files(),
          infections=f"{BENCH_DIR}/allevents_variants.csv.xz",
          # The line list fixes how many weeks the sampler ran; the coverage
          # metrics are scored over every infection in `infections`.
          linelist=LINELIST,
          # Demographic groups for the KL-vs-infections metrics.
          population=cfg("population.demographics_file", cfg("population.persontrait_file", "")),
          calendar=SAMPLING_CALENDAR,
      output:
          csv=f"{BENCH_DIR}/AUC_truth_rankings.csv",
      params:
          # The configured recipes, spelled out -- NOT a glob of SAMPLE_DIR.
          # A glob scores whatever is on disk, including an arm left behind by
          # an earlier run with a different recipe list, which silently mixes
          # two different paints into one ranking table. Passing the same list
          # the input: block declares keeps the command and the DAG honest.
          samples=" ".join(_sample_files()),
          ht_arg=(
              "--no-ht-prevalence "
              if not bool(cfg("benchmark.ht_prevalence", True))
              else (
                  "--ht-strata " + " ".join(str(x) for x in cfg("benchmark.ht_strata")) + " "
                  if cfg("benchmark.ht_strata", None)
                  else ""
              )
          ),
      shell:
          "phylogas benchmark truth --samples {params.samples} "
          "--infections {input.infections} --linelist {input.linelist} "
          "--population {input.population} "
          "--start-date $(cat {input.calendar}) "
          f"{MIN_POOL_ARG}"
          "{params.ht_arg}"
          "--out {output.csv}"


if MUGRATION and ALLEVENTS:

    rule benchmark_mugration:
        """Score every sampled strategy against the ABM mugration truth.

        The transmission graph is built once and reused across all strategies,
        so this costs about the same as the old inline version in
        BeyondBaseline's run_all_scenarios.py.
        """
        input:
            truth=MUGRATION or "",
            infections=ALLEVENTS or "",
            samples=_sample_files(),
        output:
            csv=f"{BENCH_DIR}/Mugration_Metrics.csv",
        params:
            # Spelled out rather than globbed, for the reason in
            # benchmark_truth: a glob scores stale arms from earlier runs.
            samples=" ".join(_sample_files()),
        shell:
            "phylogas benchmark mugration --truth {input.truth} "
            "--samples {params.samples} --infections {input.infections} "
            "--out {output.csv}"


if ALLEVENTS:

 rule benchmark_sequence:
     """Parent->child divergence in the painted genomes (sanity + rate check)."""
     input:
         painted=PAINTED_FASTA,
         infections=ALLEVENTS or "",
     output:
         csv=f"{BENCH_DIR}/sequence_divergence.csv",
     shell:
         "phylogas benchmark sequence --painted {input.painted} "
         "--infections {input.infections} --out {output.csv}"


# --------------------------------------------------------------------------
# Stage 8: MicrobeTrace bundle export (included in `benchmarks`/`full` by default)
# --------------------------------------------------------------------------
MICROBETRACE_ENABLED = bool(cfg("microbetrace.enabled", True))
MICROBETRACE_DIR = cfg("microbetrace.outdir", f"{RESULTS}/06_microbetrace")
MICROBETRACE_MAX = cfg("microbetrace.max_sequences", 600)
MICROBETRACE_MODE = cfg("microbetrace.selection_mode", "cluster-enriched")
MICROBETRACE_RECIPES = cfg("microbetrace.recipes", "surs")

def _microbetrace_targets():
    if not ALLEVENTS or not MICROBETRACE_ENABLED:
        return []
    ns_list = [r for r in _ns_recipes() if r != "all_infections"]
    if isinstance(MICROBETRACE_RECIPES, (list, tuple)):
        recipes = [r for r in MICROBETRACE_RECIPES if r != "all_infections"]
    elif str(MICROBETRACE_RECIPES).strip().lower() == "all":
        recipes = ns_list
    else:
        # Default ("surs"): only export MicrobeTrace bundles for SURS recipes
        want_algo = str(MICROBETRACE_RECIPES).strip().lower() or "surs"
        recipes = [r for r in ns_list if _recipe_algo(r) == want_algo]
        if not recipes and ns_list:
            recipes = ns_list[:1]
    return expand(
        f"{MICROBETRACE_DIR}/{PROJECT}_{{recipe}}_microbetrace_summary.json",
        recipe=recipes,
    )

if ALLEVENTS:

    rule export_microbetrace:
        """Export a curated MicrobeTrace bundle (FASTA, nodes.csv, truth_links.csv,
        summary.json) for one sampled surveillance recipe."""
        input:
            fasta=f"{SAMPLE_DIR}/{PROJECT}.{{recipe}}.fasta{_EXT}",
            samples=f"{SAMPLE_DIR}/{{recipe}}_samples.csv.xz",
            infections=f"{BENCH_DIR}/allevents_variants.csv.xz",
        output:
            fasta=f"{MICROBETRACE_DIR}/{PROJECT}_{{recipe}}_microbetrace_sequences.fasta",
            nodes=f"{MICROBETRACE_DIR}/{PROJECT}_{{recipe}}_microbetrace_nodes.csv",
            links=f"{MICROBETRACE_DIR}/{PROJECT}_{{recipe}}_microbetrace_truth_links.csv",
            summary=f"{MICROBETRACE_DIR}/{PROJECT}_{{recipe}}_microbetrace_summary.json",
        params:
            outdir=MICROBETRACE_DIR,
            prefix=f"{PROJECT}_{{recipe}}_microbetrace",
            mode=MICROBETRACE_MODE,
            max_seq=MICROBETRACE_MAX,
        shell:
            "phylogas export-microbetrace "
            "--fasta {input.fasta} --samples {input.samples} "
            "--infections {input.infections} --outdir {params.outdir} "
            "--prefix {params.prefix} --selection-mode {params.mode} "
            "--max-sequences {params.max_seq}"

    rule microbetrace:
        """Export MicrobeTrace bundles for every recipe in sampling.nextstrain_recipes."""
        input:
            _microbetrace_targets()


# --------------------------------------------------------------------------
# End-to-end targets
#
# `all` (the default) stops at painted genomes, sampled subsets and -- with
# nextstrain enabled -- the trees and clock_estimates.csv. The ground-truth
# benchmarks and MicrobeTrace bundles depend on the line-list step's all-events
# and mugration outputs, which Snakemake schedules first, so one invocation
# runs everything:
#
#   phylogas run --config config.yaml --cores all benchmarks
#   phylogas run --config config.yaml --cores all microbetrace
#   phylogas run --config config.yaml --cores all full       # all + benchmarks + microbetrace
# --------------------------------------------------------------------------
def _benchmark_targets():
    targets = []
    if ALLEVENTS:
        targets += [f"{BENCH_DIR}/AUC_truth_rankings.csv",
                    f"{BENCH_DIR}/sequence_divergence.csv"]
    if MUGRATION and ALLEVENTS:
        targets.append(f"{BENCH_DIR}/Mugration_Metrics.csv")
    targets += _microbetrace_targets()
    return targets


rule benchmarks:
    """Every ground-truth benchmark and MicrobeTrace bundle the configured inputs allow."""
    input:
        _benchmark_targets(),


rule full:
    """The default target plus the ground-truth benchmarks and MicrobeTrace bundles."""
    input:
        rules.all.input,
        _benchmark_targets(),

