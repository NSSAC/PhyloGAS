"""Smoke tests: can a fresh install actually run?

Deliberately narrow. These check wiring -- imports resolve, entry points exist,
config expands, the mutation engine produces sane output -- not science. They
should pass on any machine with the package installed and no data downloaded.

    pytest tests/ -v
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest


# --------------------------------------------------------------------------
# imports
# --------------------------------------------------------------------------
def test_package_imports():
    import phylogas
    assert phylogas.__version__


@pytest.mark.parametrize("mod", [
    "phylogas.cli",
    "phylogas.config",
    "phylogas.sources",
    "phylogas.sampling_canonical",
    "phylogas.benchmark.mugration",
    "phylogas.benchmark.scoring",
    "phylogas.benchmark.runner",
    "phylogas.popprep.merge_persontrait",
])
def test_submodules_import(mod):
    __import__(mod)


def test_mutational_models_registered():
    from phylogas.painter.mutational_models import registry
    for name in ("rate_limited", "simple", "poor"):
        assert registry[name] is not None


# --------------------------------------------------------------------------
# CLI surface
# --------------------------------------------------------------------------
def test_phylogas_on_path():
    assert shutil.which("phylogas"), "phylogas not on PATH; was the package installed?"


@pytest.mark.parametrize("cmd", [
    "status", "train", "paint", "prep-seeds", "subset-fasta", "run",
    "benchmark", "compare-strategies", "validate-config", "fetch-data",
    "build-demographics",
])
def test_subcommand_help(cmd):
    r = subprocess.run(["phylogas", cmd, "--help"], capture_output=True, text=True)
    assert r.returncode == 0, f"`phylogas {cmd} --help` failed:\n{r.stdout}\n{r.stderr}"


@pytest.mark.parametrize("what", ["mugration", "sequence", "compare", "contrasts", "canonical"])
def test_benchmark_subcommand_help(what):
    r = subprocess.run(["phylogas", "benchmark", what, "--help"],
                       capture_output=True, text=True)
    assert r.returncode == 0


# --------------------------------------------------------------------------
# config
# --------------------------------------------------------------------------
def test_config_template_loads_and_expands(tmp_path):
    from pathlib import Path

    from phylogas.config import Config

    template = Path(__file__).resolve().parents[1] / "config.template.yaml"
    assert template.is_file(), "config.template.yaml is missing from the repo root"

    cfg = Config.load(template)
    assert cfg.get("project_name")

    # {data_dir} and {population.state} must be resolved, not left literal.
    out = str(cfg.get("genetic_painter.output_prefix"))
    assert "{" not in out, f"unexpanded placeholder in output_prefix: {out}"
    epihiper = str(cfg.get("epihiper.output_csv"))
    assert "{" not in epihiper, f"unexpanded placeholder in output_csv: {epihiper}"


def test_config_missing_key_raises():
    from phylogas.config import Config, ConfigError

    cfg = Config({"a": {"b": 1}})
    assert cfg.get("a.b") == 1
    assert cfg.get("a.nope", default="fallback") == "fallback"
    with pytest.raises(ConfigError):
        cfg.get("a.nope")


# --------------------------------------------------------------------------
# data source tables
# --------------------------------------------------------------------------
def test_source_tables_consistent():
    from phylogas import sources

    for state, files in sources.CORE_FILES.items():
        assert state in sources.ZENODO_POPULATION_RECORDS, f"{state} has files but no record"
        # Every state needs all four files to build a demographics table.
        kinds = {"persontrait", "person.csv", "household", "residence_locations"}
        for kind in kinds:
            assert any(kind in f for f in files), f"{state} missing {kind}"

    for state in sources.SIMULATION_FILES:
        assert state in sources.CORE_FILES, f"{state} has a replicate but no population"


def test_population_urls_well_formed():
    """Every core file must resolve to a Zenodo download URL with a checksum."""
    from phylogas import sources

    for state in sources.CORE_FILES:
        rid, doi = sources.population_record(state)
        assert doi.startswith("10.5281/zenodo."), f"{state}: {doi}"
        for name, (mb, md5) in sources.CORE_FILES[state].items():
            url = sources.population_file_url(state, name)
            assert url.startswith(f"https://zenodo.org/records/{rid}/files/")
            assert name in url
            assert len(md5) == 32, f"{state}/{name}: md5 looks wrong ({md5!r})"
            assert mb > 0


def test_file_plan_shape():
    """file_plan must yield (state, name, url, size_mb, md5)."""
    from phylogas import sources

    plan = sources.file_plan(["va"])
    assert len(plan) == 4
    for st, name, url, mb, md5 in plan:
        assert st == "va" and name.startswith("va_")
        assert url.startswith("https://zenodo.org/")
        assert len(md5) == 32


def test_simulation_urls_well_formed():
    from phylogas import sources

    for state in sources.SIMULATION_FILES:
        url = sources.simulation_url(state)
        assert url.startswith("https://zenodo.org/records/")
        assert state in url


# --------------------------------------------------------------------------
# mutation engine
# --------------------------------------------------------------------------
def test_rate_limited_model_produces_valid_sequences():
    import random

    import numpy as np

    from phylogas.painter.mutational_models import registry

    # The model draws from two *global* RNGs -- random.randint for the burst
    # size and np.random.randint to seed its own Generator -- so seeding only
    # a local default_rng leaves the test nondeterministic. Seed both.
    random.seed(0)
    np.random.seed(0)
    rng = np.random.default_rng(0)

    # Full genome length, not a toy one. The expected mutation count is
    # Poisson with mean mutation_rate_per_cycle * n * cycles, so it scales
    # with n and is unaffected by the thresholds (those only decide *which*
    # site is hit). At n=2000 the mean is ~0.014 per call, which left ~4 of
    # 300 calls mutating and a 1.6% chance of zero -- a test that failed
    # about one run in sixty. At full length the mean is ~0.21 and ~54 of 300
    # calls mutate.
    n = 29903
    # Mostly conserved, with a mutable head -- mirrors a real threshold file.
    thresholds = np.full(n, 100.0)
    thresholds[:3000] = 70.0

    letters = np.array(list("ACGTNRKSYMWBHDV"))
    prob = np.zeros((len(letters), n))
    prob[:4, :] = 0.25

    model = registry["rate_limited"](10.0, thresholds, prob, letters)
    seq = rng.choice(list("ACGT"), n).astype("S1")

    mutated = 0
    for _ in range(300):
        out = model.mutate(seq)
        assert len(out) == n
        diff = np.where(out != seq)[0]
        mutated += len(diff) > 0
        for i in diff:
            assert out[i] in (b"A", b"C", b"G", b"T"), "non-canonical base produced"
            assert out[i] != seq[i], "a 'mutation' left the base unchanged"
            assert thresholds[i] < 100.0, "mutation landed on a fully conserved site"

    # Expect ~54; the bounds only catch "never mutates" and "always mutates".
    assert 0 < mutated < 300, f"implausible mutation frequency: {mutated}/300"


def test_scoring_identical_matrices_scores_perfectly():
    import numpy as np

    from phylogas.benchmark.scoring import score_offdiagonals

    v = np.array([0.0, 0.2, 0.5, 0.0, 0.3])
    s = score_offdiagonals(v, v)
    assert s["cosine_similarity"] == pytest.approx(1.0)
    assert s["topological_f1"] == pytest.approx(1.0)
    assert s["masked_mae"] == pytest.approx(0.0)


def test_scoring_rejects_mismatched_shapes():
    import numpy as np

    from phylogas.benchmark.scoring import score_offdiagonals

    with pytest.raises(ValueError):
        score_offdiagonals(np.zeros(4), np.zeros(5))


# --------------------------------------------------------------------------
# optional integrations
# --------------------------------------------------------------------------
def test_beyondbaseline_available():
    """PhyloGAS hard-depends on BeyondBaseline for sample selection."""
    pytest.importorskip("scenarios_simulation")
    assert shutil.which("beyond-baseline-sweep"), \
        "BeyondBaseline is importable but its CLI is not on PATH"


def test_snakefile_present_and_parses():
    from pathlib import Path

    sf = Path(__file__).resolve().parents[1] / "Snakefile"
    assert sf.is_file()
    text = sf.read_text()
    for rule in ("rule all", "rule train_entropy", "rule paint_network"):
        assert rule in text, f"{rule} missing from the Snakefile"


# --------------------------------------------------------------------------
# compression-extension tolerance
# --------------------------------------------------------------------------
def test_resolve_variant_handles_extension_drift(tmp_path):
    """Inputs copied from a cluster are often decompressed, while the config
    names the .xz form (or vice versa). Both must be found."""
    from phylogas.config import Config

    plain = tmp_path / "va_person.csv"
    plain.write_text("pid\n1\n")
    # config says .xz, disk has plain
    assert Config.resolve_variant(str(plain) + ".xz") == plain
    # exact match
    assert Config.resolve_variant(str(plain)) == plain

    comp = tmp_path / "va_household.csv.xz"
    comp.write_bytes(b"\xfd7zXZ\x00")
    # config says plain, disk has .xz
    assert Config.resolve_variant(str(tmp_path / "va_household.csv")) == comp

    # genuinely absent stays absent
    assert Config.resolve_variant(str(tmp_path / "nope.csv")) is None
    assert Config.resolve_variant(None) is None


def test_resolve_variant_follows_symlinks(tmp_path):
    """Cluster inputs are normally symlinked, not copied."""
    from phylogas.config import Config

    real = tmp_path / "real.csv"
    real.write_text("pid\n1\n")
    link_dir = tmp_path / "data"
    link_dir.mkdir()
    link = link_dir / "va_person.csv"
    link.symlink_to(real)

    assert Config.resolve_variant(str(link)) == link
    assert Config.resolve_variant(str(link) + ".xz") == link


# --------------------------------------------------------------------------
# painter output filtering
# --------------------------------------------------------------------------
def test_filter_key_detection(tmp_path):
    """--linelist-filter must recognise the identifier column in any of the
    file shapes it is handed: painter metadata, TwinSampler linelist, or a
    BeyondBaseline samples file."""
    from phylogas.painter.genetic_painter import _read_filter_keys

    # BeyondBaseline samples: alias_pid
    p = tmp_path / "surs_samples.csv"
    p.write_text("alias_pid,county\n123.45,Fairfax\n678.90,Arlington\n")
    ids, pids, col = _read_filter_keys(str(p))
    assert col == "alias_pid" and ids == {"123.45", "678.90"} and not pids

    # painter metadata: strain
    p = tmp_path / "meta.csv"
    p.write_text("strain,date\nUSA/VA-EHip-123.45/2021,2021-06-01\n")
    ids, pids, col = _read_filter_keys(str(p))
    assert col == "strain" and ids == {"123.45"}

    # bare pids
    p = tmp_path / "pids.csv"
    p.write_text("pid,x\n123,1\n456,2\n")
    ids, pids, col = _read_filter_keys(str(p))
    assert col == "pid" and pids == {"123", "456"} and not ids


def test_output_paths_match_compression():
    from phylogas.painter.genetic_painter import _output_paths

    assert _output_paths("p", "xz") == ("p.sequences.fasta.xz", "p.metadata.tsv.xz")
    assert _output_paths("p", "bgzf") == ("p.sequences.fasta.gz", "p.metadata.tsv.gz")
    assert _output_paths("p", None) == ("p.sequences.fasta", "p.metadata.tsv")


def test_twinsampler_bundles_rucc():
    """TwinSampler must ship the RUCC table: the Snakefile omits --rucc unless
    population.rucc_file is set. An older TwinSampler still requires the flag,
    so a stale install fails the linelist rule with argparse's
    "--rucc is required" -- caught here instead."""
    import pandas as pd

    pytest.importorskip("linelist_generation")
    try:
        from linelist_generation.rucc_utils import bundled_rucc_path
    except ImportError:
        pytest.fail("installed TwinSampler predates the bundled RUCC table; "
                    "pip install --upgrade git+https://github.com/NSSAC/TwinSampler.git")
    df = pd.read_csv(bundled_rucc_path(), encoding="latin1")
    assert {"FIPS", "State", "County_Name", "Attribute", "Value"} <= set(df.columns)
    assert (df["Attribute"] == "RUCC_2023").any(), "no RUCC_2023 rows"


# --------------------------------------------------------------------------
# benchmark modules moved from BeyondBaseline / TwinSampler
# --------------------------------------------------------------------------
def test_benchmark_modules_import():
    import phylogas.benchmark.variants  # noqa: F401
    import phylogas.benchmark.truth_metrics  # noqa: F401
    import phylogas.benchmark.truth_runner  # noqa: F401


def test_variant_matchers_present_and_deterministic():
    """Both matchers moved from TwinSampler must be callable and stable."""
    import pandas as pd

    from phylogas.benchmark.variants import (
        mode1_temporal_match, mode2_bipartite_match, unroll_schedule,
        summarize_components, VARIANT_COLUMN,
    )

    comps = pd.DataFrame({
        "component_id": [1, 2, 3],
        "first_tick": [0, 20, 60],
        "component_size": [10, 5, 30],
    })
    sched = pd.DataFrame({
        "tick": [0, 20], "date": ["2021-06-01", "2021-06-21"],
        "variant": ["B.1.617.2", "AY.44"], "clusters": [1, 1], "sample_count": [10, 5],
    })
    real = unroll_schedule(sched)
    assert len(real) == 2

    for fn in (mode1_temporal_match, mode2_bipartite_match):
        a = fn(comps.copy(), real.copy())
        b = fn(comps.copy(), real.copy())
        assert a == b, f"{fn.__name__} is not deterministic"
        assert set(a.values()) <= {"B.1.617.2", "AY.44"}

    assert VARIANT_COLUMN == "variant_benchmark"


def test_summarize_components_rebuilds_from_events():
    """PhyloGAS must reconstruct component_summary without re-running
    component detection -- TwinSampler already did that."""
    import pandas as pd

    from phylogas.benchmark.variants import summarize_components

    events = pd.DataFrame({
        "component_id": [1, 1, 2],
        "exposure_tick": [5, 9, 30],
        "pid": ["a", "b", "c"],
    })
    s = summarize_components(events).set_index("component_id")
    assert s.loc[1, "first_tick"] == 5 and s.loc[1, "component_size"] == 2
    assert s.loc[2, "first_tick"] == 30 and s.loc[2, "component_size"] == 1


def test_variant_column_fallback():
    """Readers must accept the legacy column name."""
    import pandas as pd

    from phylogas.benchmark.truth_metrics import variant_column

    assert variant_column(pd.DataFrame(columns=["variant_benchmark"])) == "variant_benchmark"
    assert variant_column(pd.DataFrame(columns=["variant_label"])) == "variant_label"
    assert variant_column(pd.DataFrame(columns=["x"])) is None


# --------------------------------------------------------------------------
# benchmark input auto-resolution
# --------------------------------------------------------------------------
def test_ascertainment_outputs_derivation():
    """TwinSampler names these deterministically, so 'auto' must match exactly."""
    from phylogas.config import Config

    for out, base in (("a/linelist.csv", "a/linelist"),
                      ("a/linelist.csv.gz", "a/linelist"),
                      ("a/linelist.csv.xz", "a/linelist")):
        c = Config({"ascertainment": {"output": out}})
        d = c.ascertainment_outputs()
        assert d["allevents"] == f"{base}_allevents.csv.xz"
        assert d["mugration"] == f"{base}_mugration.json"

    assert Config({}).ascertainment_outputs() == {}


def test_resolve_benchmark_input_modes(tmp_path):
    from phylogas.config import Config

    ll = tmp_path / "linelist.csv"
    ae = tmp_path / "linelist_allevents.csv.xz"
    ae.write_text("x")
    base = {"ascertainment": {"output": str(ll)}}

    # auto, file present
    c = Config({**base, "benchmark": {"allevents": "auto"}})
    p, why = c.resolve_benchmark_input("benchmark.allevents", "allevents")
    assert p == ae and "auto" in why

    # auto, file absent -> skip with a reason, never an error
    c = Config({**base, "benchmark": {"truth_mugration": "auto"}})
    p, why = c.resolve_benchmark_input("benchmark.truth_mugration", "mugration")
    assert p is None and "not there yet" in why

    # explicitly disabled
    c = Config({**base, "benchmark": {"allevents": "none"}})
    p, why = c.resolve_benchmark_input("benchmark.allevents", "allevents")
    assert p is None and "disabled" in why

    # explicit path wins
    c = Config({**base, "benchmark": {"allevents": str(ae)}})
    p, why = c.resolve_benchmark_input("benchmark.allevents", "allevents")
    assert p == ae and why == "explicit"

    # explicit but missing
    c = Config({**base, "benchmark": {"allevents": str(tmp_path / "nope.xz")}})
    p, why = c.resolve_benchmark_input("benchmark.allevents", "allevents")
    assert p is None and "not found" in why


def test_benchmark_defaults_to_auto():
    """An unset key behaves as 'auto', so a fresh config needs no edits."""
    from phylogas.config import Config

    c = Config({"ascertainment": {"output": "nowhere/linelist.csv"}})
    p, why = c.resolve_benchmark_input("benchmark.allevents", "allevents")
    assert p is None and "auto" in why


def _rate_limited(**kw):
    """A rate-limited model at the configured viral loads, full genome length."""
    import numpy as np

    from phylogas.painter.mutational_models import registry

    n = 29903
    thresholds = np.full(n, 100.0)
    thresholds[:3000] = 70.0
    letters = np.array(list("ACGTNRKSYMWBHDV"))
    prob = np.zeros((len(letters), n))
    prob[:4, :] = 0.25
    kw.setdefault("peak_viral_load", 1.0e11)
    kw.setdefault("rt_early_population_threshold", 0.01)
    return registry["rate_limited"](
        kw.pop("initial_viral_load", 2), thresholds, prob, letters, **kw)


def test_burst_distributions_give_expected_lambda():
    """Each burst draw implies a known substitutions-per-transmission.

    lambda is what sets both the emergent clock (lambda / generation interval)
    and the parent->child divergence a tree works from, so a silent change here
    moves every downstream genomic result. The numbers come from the tables in
    rate_limited.py and the configs; if this test fails, those are stale too.
    """
    cases = [
        (dict(), 0.408),                                        # uniform default
        (dict(burst_distribution="exponential", mean_burst_size=100,
              min_burst_size=10, max_burst_size=1000), 0.582),
        (dict(burst_distribution="lognormal", median_burst_size=1000,
              burst_sigma=0.7, min_burst_size=100,
              max_burst_size=10000), 0.343),
    ]
    for kw, expected in cases:
        got = _rate_limited(**kw).burst_summary()["lambda_per_transmission"]
        assert abs(got - expected) < 0.01, f"{kw} -> lambda {got:.4f}, expected {expected}"


def test_burst_summary_does_not_disturb_the_rng_stream():
    """Reporting lambda must not change the painting.

    burst_summary draws tens of thousands of burst sizes. If it took them from
    the model's own Generator it would shift every subsequent mutation draw, so
    merely logging the configuration would silently produce different genomes.
    """
    import random

    import numpy as np

    kw = dict(burst_distribution="lognormal", median_burst_size=1000,
              burst_sigma=0.7, min_burst_size=100, max_burst_size=10000)

    # One model per arm, five draws from it. Building a fresh model per draw
    # would reseed its Generator from the global stream each time and compare
    # two different things.
    random.seed(42)
    np.random.seed(42)
    model = _rate_limited(**kw)
    without = [model._draw_burst() for _ in range(5)]

    random.seed(42)
    np.random.seed(42)
    model = _rate_limited(**kw)
    model.burst_summary()
    after = [model._draw_burst() for _ in range(5)]

    assert without == after, f"burst_summary shifted the stream: {without} vs {after}"


def test_burst_configuration_is_validated():
    import pytest

    bad = [
        dict(burst_distribution="normal"),
        dict(burst_distribution="lognormal", burst_sigma=0.0),
        dict(burst_distribution="lognormal", median_burst_size=1.0),
        # burst <= 1 makes calculate_replication_cycles return 1, collapsing
        # the cycle count silently instead of erroring.
        dict(min_burst_size=1),
        dict(min_burst_size=500, max_burst_size=100),
    ]
    for kw in bad:
        with pytest.raises(ValueError):
            _rate_limited(**kw)
