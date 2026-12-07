"""Simulation-platform adapters.

Two stages consume an agent-based model's output directly: the genetic painter
(`phylogas paint`) and TwinSampler (`rule simulate_linelist`). Both read the
same thing -- EpiHiper's transmission log, a long CSV of state transitions
with at least these columns:

    tick,pid,exit_state,contact_pid

That format is the pipeline's ABM contract, and everything downstream of the
line list is already platform-agnostic because it never sees the ABM at all.
So a new platform needs exactly one thing: a reader that normalises its output
into those four columns. It does *not* need changes to the painter, to
TwinSampler or to BeyondBaseline, which is why adapters live here rather than
in each consumer.

`abm.type` selects the adapter. It was a declared-but-unread key until ESCAPE
arrived; this module is what finally gives it a consumer.

    epihiper  the log IS the platform's output -- nothing to do.
    escape    `tree.parquet` is one row per infection, so the log is derived
              from it by `phylogas ingest-abm` (see `escape.py`).

Adding a platform means writing a module with the same three functions
`escape.py` exposes -- `ingest`, `tick_zero`, `first_tick` -- and listing it
in `_ADAPTERS`. See `docs/abm_platforms.md`.
"""

from __future__ import annotations

from pathlib import Path

#: Platforms whose output PhyloGAS can read, by `abm.type`.
PLATFORMS = ("epihiper", "escape")

#: Where a derived transmission log is written when the config does not say.
#: Stage 00 beside the mutation model: it is derived, not an input.
DEFAULT_LOG = "{results_dir}/00_abm/{project_name}.transmission_log.csv.gz"


class AbmError(RuntimeError):
    """An ABM output could not be read, or the platform is not supported."""


def _get(cfg, dotted: str, default=None):
    """Read a dotted key from either a `Config` or a plain dict.

    `phylogas.config` resolves the calendar while the configuration is still a
    raw dict (it runs before `Config` exists, and the Snakefile calls it the
    same way), while the CLI has a `Config`. Supporting both here keeps the
    "which platform, and where is its output" logic in one place instead of
    duplicating it on either side of that boundary.
    """
    if not isinstance(cfg, dict) and hasattr(cfg, "get"):
        return cfg.get(dotted, default=default)
    node = cfg
    for part in dotted.split("."):
        if not isinstance(node, dict) or part not in node:
            return default
        node = node[part]
    return default if node is None else node


def _resolve_path(raw: str, expand=None, base: Path | None = None) -> str:
    """Expand `{placeholders}` and make a relative path absolute against `base`.

    Mirrors what `phylogas.config` does for every other configured path, so an
    ESCAPE run directory written with `{data_dir}` in it behaves like one.
    """
    text = str((expand or (lambda x: x))(str(raw)))
    path = Path(text).expanduser()
    if not path.is_absolute() and base is not None and not path.exists():
        path = base / path
    return str(path)


def _adapter(name: str):
    if name == "escape":
        from . import escape
        return escape
    if name == "epihiper":
        return None             # no adapter needed: its log is the contract
    raise AbmError(
        f"abm.type {name!r} is not supported; expected one of "
        f"{', '.join(PLATFORMS)}. See docs/abm_platforms.md.")


def platform(cfg) -> str:
    """The configured platform, defaulting to EpiHiper.

    Defaulting rather than requiring the key keeps every config written before
    adapters existed working unchanged.
    """
    name = str(_get(cfg, "abm.type", "epihiper") or "epihiper").strip().lower()
    _adapter(name)              # validate early, with a useful message
    return name


def source(cfg, expand=None, base: Path | None = None) -> str:
    """The platform's own output: what the user points the config at.

    For EpiHiper that is the transmission log itself. For ESCAPE it is the run
    directory holding `tree.parquet`.
    """
    name = platform(cfg)
    if name == "escape":
        path = str(_get(cfg, "escape.run_dir", "") or "").strip()
        if not path:
            raise AbmError(
                "abm.type is 'escape' but escape.run_dir is not set; point it "
                "at the run directory holding tree.parquet.")
        return _resolve_path(path, expand, base)
    return _epihiper_log(cfg)


def _epihiper_log(cfg) -> str:
    """EpiHiper's log path, honouring the pre-adapter key name."""
    # `abm.transmission_log` is the platform-neutral name. `epihiper.output_csv`
    # is what every config written before adapters existed uses, so it is still
    # read -- silently, because those configs are not wrong.
    path = str(_get(cfg, "abm.transmission_log", "") or "").strip()
    if path:
        return path
    return str(_get(cfg, "epihiper.output_csv", "") or "").strip()


def transmission_log(cfg) -> str:
    """The EpiHiper-format log the painter and TwinSampler read.

    Identical to `source()` for EpiHiper. For a platform that needs ingesting
    this is the *derived* file, which may not exist yet.
    """
    if platform(cfg) == "epihiper":
        return _epihiper_log(cfg)
    configured = str(_get(cfg, "abm.transmission_log", "") or "").strip()
    if configured:
        return configured
    results = str(_get(cfg, "results_dir", "results") or "results")
    project = str(_get(cfg, "project_name", "phylogas") or "phylogas")
    return DEFAULT_LOG.format(results_dir=results, project_name=project)


def sidecars(cfg) -> dict:
    """Extra truth files the adapter writes beside the log, by name.

    Empty for a platform with no adapter. These carry facts that have no place
    in EpiHiper's four columns -- which chain an infection belongs to, and
    which infections the simulation itself detected.
    """
    mod = _adapter(platform(cfg))
    if mod is None or not hasattr(mod, "sidecar_paths"):
        return {}
    return mod.sidecar_paths(transmission_log(cfg))


def needs_ingest(cfg) -> bool:
    """Whether the transmission log has to be derived before the pipeline runs."""
    return platform(cfg) != "epihiper"


def ingest(cfg, out_path: str | Path | None = None, **overrides) -> dict:
    """Derive the transmission log for the configured platform.

    Returns the adapter's stats dict. Raises `AbmError` for EpiHiper, whose
    output is already in the contract format -- calling this for it means a
    caller has not checked `needs_ingest`.
    """
    name = platform(cfg)
    mod = _adapter(name)
    if mod is None:
        raise AbmError(
            "abm.type is 'epihiper', whose output is already a transmission "
            "log; there is nothing to ingest.")
    return mod.ingest_from_config(cfg, out_path, **overrides)


def tick_zero(cfg, expand=None, base: Path | None = None):
    """Calendar date of the platform's tick 0, or None if it has no opinion.

    EpiHiper keeps this in its own `config.json` (`abm.config`), which
    `phylogas.config` reads. A platform that dates its own output -- ESCAPE
    carries `date_infected` alongside `tick_infected` -- answers from the data
    instead, so no second copy of the calendar can drift from the simulation's.

    A missing or unreadable run is NOT swallowed: a silently absent calendar
    would relabel every painted and line-list date, which is the exact failure
    `resolve_calendar` exists to prevent.
    """
    mod = _adapter(platform(cfg))
    if mod is None or not hasattr(mod, "tick_zero"):
        return None
    return mod.tick_zero(source(cfg, expand, base))


def first_tick(cfg, expand=None, base: Path | None = None):
    """First tick of simulated activity, or None if the platform has no opinion.

    Stands in for EpiHiper's `abm.seed_schedule` when a platform does not have
    one: ESCAPE's first infection tick is simply `min(tick_infected)`.
    """
    mod = _adapter(platform(cfg))
    if mod is None or not hasattr(mod, "first_tick"):
        return None
    return mod.first_tick(source(cfg, expand, base))
