"""Platform adapters: the ABM contract, and ESCAPE's translation into it.

These build a small synthetic ESCAPE tree rather than reading a real run, so
they need no data on disk. The invariants they pin are the ones that fail
silently in production: a mis-synthesised `exit_state` costs ascertainment a
whole severity tier, and a wrong age code swaps the two largest multipliers in
the ascertainment model.
"""

from __future__ import annotations

import pandas as pd
import pytest

from phylogas import abm
from phylogas.abm import escape


# --------------------------------------------------------------------------
# A minimal ESCAPE tree
# --------------------------------------------------------------------------
def _tree():
    """Four infections: two introductions and two onward transmissions.

    Ages are chosen to land one in each of four age codes, and the clinical
    columns to exercise every severity tier plus a never-reached state (NA).
    """
    return pd.DataFrame({
        "node": [1, 2, 3, 4],
        "pid": [1001, 1002, 1003, 1004],
        "tick_infected": [10, 12, 12, 15],
        "date_infected": pd.to_datetime(
            ["2027-01-11", "2027-01-13", "2027-01-13", "2027-01-16"]),
        "source": ["spill", "human", "conf", "human"],
        "infector_pid": [-1, 1001, -1, 1003],
        "generation": [0, 1, 0, 1],
        "root_pid": [1001, 1001, 1003, 1003],
        "root_source": ["spill", "spill", "conf", "conf"],
        "age": [3, 30, 55, 70],              # -> p, a, o, g
        "county_fips": [51007, 51041, 51015, 51035],
        "region": ["Central", "Central", "Northwest", "Southwest"],
        "region_id": [1, 1, 3, 4],
        "tick_onset": [11, pd.NA, 14, 16],   # mild
        "tick_asymptomatic": [pd.NA, 13, pd.NA, pd.NA],
        "tick_identified": [pd.NA, pd.NA, 15, pd.NA],
        "tick_hospitalized": [pd.NA, pd.NA, 17, pd.NA],   # severe
        "tick_died": [pd.NA, pd.NA, pd.NA, 20],           # severe
        "tick_recovered": [15, 18, pd.NA, pd.NA],
    })


@pytest.fixture
def run_dir(tmp_path):
    _tree().to_parquet(tmp_path / escape.TREE_FILE)
    return tmp_path


# --------------------------------------------------------------------------
# Calendar
# --------------------------------------------------------------------------
def test_tick_zero_is_read_from_the_run(run_dir):
    # 2027-01-11 at tick 10 -> tick 0 is 2027-01-01.
    assert escape.tick_zero(run_dir).isoformat() == "2027-01-01"


def test_tick_zero_refuses_an_inconsistent_calendar(run_dir, tmp_path):
    bad = _tree()
    bad.loc[0, "date_infected"] = pd.Timestamp("2027-02-01")
    bad.to_parquet(run_dir / escape.TREE_FILE)
    with pytest.raises(abm.AbmError, match="inconsistently"):
        escape.tick_zero(run_dir)


def test_first_tick_is_the_first_infection(run_dir):
    assert escape.first_tick(run_dir) == 10


def test_a_directory_without_a_tree_says_so(tmp_path):
    with pytest.raises(abm.AbmError, match="tree.parquet"):
        escape.first_tick(tmp_path)


# --------------------------------------------------------------------------
# Age codes -- the suffix TwinSampler keys its age multipliers on
# --------------------------------------------------------------------------
@pytest.mark.parametrize("age,code", [
    (0, "p"), (4, "p"), (5, "s"), (17, "s"),
    (18, "a"), (49, "a"), (50, "o"), (64, "o"), (65, "g"), (94, "g"),
])
def test_age_code_boundaries(age, code):
    assert escape.age_codes([age]).iloc[0] == code


def test_every_synthesised_state_is_one_twinsampler_understands(run_dir, tmp_path):
    """The states must parse in TwinSampler's own mapper, not just look right.

    An unknown age code raises there, and an unknown prefix yields no severity
    and is silently never ascertained -- so this asserts against the real
    function rather than a copy of its table.
    """
    ts = pytest.importorskip("linelist_generation.ascertainment_module")
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    log = pd.read_csv(out)

    expected = {
        "E": None,          # exposure: not an ascertainable state
        "A": "asymptomatic",
        "I": "mild",
        "hM": "severe",
        "dM": "severe",
        "R": None,
    }
    seen = set()
    for state in sorted(log["exit_state"].unique()):
        prefix = state.split("_")[0].rstrip("0123456789")
        severity, band = ts._map_abm_state_to_model_inputs(state)
        assert prefix in expected, f"{state} has an unrecognised prefix"
        assert severity == expected[prefix], f"{state} -> {severity}"
        assert band in {"0-17", "18-49", "50-64", "65+"}
        seen.add(prefix)
    assert seen == set(expected), f"missing states: {set(expected) - seen}"


# --------------------------------------------------------------------------
# The translation itself
# --------------------------------------------------------------------------
def test_the_exposure_rows_carry_the_tree(run_dir, tmp_path):
    out = tmp_path / "log.csv"
    stats = escape.ingest(run_dir, out, quiet=True)
    log = pd.read_csv(out)

    exposures = log[log["exit_state"].str.startswith("E")]
    assert len(exposures) == 4 == stats["infections"]
    # One exposure row per infection, and the introductions are the -1 rows.
    assert (exposures["contact_pid"] == -1).sum() == 2 == stats["introductions"]
    # The edges survive the round trip.
    edges = set(zip(exposures["pid"], exposures["contact_pid"]))
    assert (1002, 1001) in edges and (1004, 1003) in edges
    # No infector dangles.
    onward = exposures[exposures["contact_pid"] != -1]
    assert onward["contact_pid"].isin(set(exposures["pid"])).all()


def test_only_the_exposure_row_names_an_infector(run_dir, tmp_path):
    """A later state of the same infection must not re-assert the edge.

    TwinSampler builds its transmission graph from exposure rows; a severity
    row repeating contact_pid would double-count the transmission.
    """
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    log = pd.read_csv(out)
    later = log[~log["exit_state"].str.startswith("E")]
    assert (later["contact_pid"] == -1).all()


def test_rows_are_in_tick_order(run_dir, tmp_path):
    """The painter walks seeds and transmissions in one chronological pass."""
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    assert pd.read_csv(out)["tick"].is_monotonic_increasing


def test_states_never_reached_are_not_emitted(run_dir, tmp_path):
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    log = pd.read_csv(out)
    # Only pid 1003 was hospitalised, and only 1004 died.
    assert set(log.loc[log["exit_state"].str.startswith("hM"), "pid"]) == {1003}
    assert set(log.loc[log["exit_state"].str.startswith("dM"), "pid"]) == {1004}


def test_variant_token_is_configurable(run_dir, tmp_path):
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, variant_token=1, quiet=True)
    log = pd.read_csv(out)
    assert log["exit_state"].str.contains("1_").all()
    assert not log["exit_state"].str.contains("2_").any()


def test_escape_region_is_never_emitted(run_dir, tmp_path):
    """ESCAPE's health region must not reach anything Nextstrain reads.

    Nextstrain's own `region` has to stay "North America"; ESCAPE's would
    overwrite it and misplace every sequence.
    """
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    log = pd.read_csv(out)
    assert list(log.columns) == ["tick", "pid", "exit_state", "contact_pid"]
    for dropped in escape.DROPPED_COLUMNS:
        assert dropped not in log.columns


# --------------------------------------------------------------------------
# Simulation-modelled detection: off unless asked for
# --------------------------------------------------------------------------
def test_simulation_detections_are_excluded_by_default(run_dir, tmp_path):
    out = tmp_path / "log.csv"
    stats = escape.ingest(run_dir, out, quiet=True)
    log = pd.read_csv(out)
    assert not log["exit_state"].str.startswith("Q").any()
    assert stats["detections_in_log"] is False


def test_simulation_detections_can_be_emitted(run_dir, tmp_path):
    out = tmp_path / "log.csv"
    stats = escape.ingest(run_dir, out, emit_detections=True, quiet=True)
    log = pd.read_csv(out)
    assert set(log.loc[log["exit_state"].str.startswith("Q"), "pid"]) == {1003}
    assert stats["detections_in_log"] is True


def test_detections_reach_the_sidecar_either_way(run_dir, tmp_path):
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    side = pd.read_csv(escape.sidecar_paths(out)["sim_detections"],
                       dtype={"alias_pid": str})
    assert list(side["alias_pid"]) == ["1003.12"]


# --------------------------------------------------------------------------
# Sidecars
# --------------------------------------------------------------------------
def test_sidecar_paths_track_the_log_name(tmp_path):
    for name in ("log.csv", "log.csv.gz", "log.csv.xz"):
        paths = escape.sidecar_paths(tmp_path / name)
        assert paths["chains"].endswith("log.chains.csv")
        assert paths["sim_detections"].endswith("log.sim_detections.csv")


def test_chain_sidecar_carries_the_join_key_and_labels(run_dir, tmp_path):
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    chains = pd.read_csv(escape.sidecar_paths(out)["chains"],
                         dtype={"alias_pid": str})
    assert list(chains.columns) == ["alias_pid", "root_pid", "root_source", "generation"]
    assert set(chains["alias_pid"]) == {"1001.10", "1002.12", "1003.12", "1004.15"}
    assert dict(zip(chains["alias_pid"], chains["root_source"]))["1002.12"] == "spill"


def test_alias_pid_must_be_read_as_a_string(run_dir, tmp_path):
    """`alias_pid` is "{pid}.{tick}", which pandas will happily read as a float.

    "1001.10" then becomes 1001.1 and no longer matches the same key in the
    events file -- and 1001.1 is also what "1001.1" (tick 1) would produce, so
    two distinct infections collide. Every reader in the pipeline therefore
    passes dtype={"alias_pid": str}; this pins the hazard so the dtype is not
    tidied away as redundant.
    """
    out = tmp_path / "log.csv"
    escape.ingest(run_dir, out, quiet=True)
    path = escape.sidecar_paths(out)["chains"]
    naive = pd.read_csv(path)["alias_pid"]
    assert naive.dtype == float and "1001.10" not in set(naive.astype(str))
    typed = pd.read_csv(path, dtype={"alias_pid": str})["alias_pid"]
    assert "1001.10" in set(typed)


def test_sidecars_exist_even_when_the_tree_has_no_labels(tmp_path):
    """They are declared Snakemake outputs, so they must always be created.

    A model with no zoonotic/point-source split has no root_source, and one
    that models no detection has no tick_identified; neither is an error.
    """
    bare = _tree().drop(columns=["root_pid", "root_source", "generation",
                                 "tick_identified"])
    bare.to_parquet(tmp_path / escape.TREE_FILE)
    out = tmp_path / "log.csv"
    escape.ingest(tmp_path, out, quiet=True)
    paths = escape.sidecar_paths(out)
    chains = pd.read_csv(paths["chains"])
    assert list(chains.columns) == ["alias_pid"]
    assert pd.read_csv(paths["sim_detections"]).empty


# --------------------------------------------------------------------------
# A disease model that emits fewer clinical states
# --------------------------------------------------------------------------
def test_a_model_without_hospitalisation_still_ingests(tmp_path):
    """Skipped with a note, not an error -- but reported, since the missing
    tier is invisible downstream."""
    lean = _tree().drop(columns=["tick_hospitalized", "tick_died"])
    lean.to_parquet(tmp_path / escape.TREE_FILE)
    out = tmp_path / "log.csv"
    stats = escape.ingest(tmp_path, out, quiet=True)
    log = pd.read_csv(out)
    assert not log["exit_state"].str.startswith(("hM", "dM")).any()
    assert "tick_hospitalized" in stats["skipped_columns"]
    assert "tick_died" in stats["skipped_columns"]
    # The infections themselves are still all present.
    assert (log["exit_state"].str.startswith("E")).sum() == 4


def test_a_tree_missing_a_required_column_is_refused(tmp_path):
    (_tree().drop(columns=["infector_pid"])).to_parquet(tmp_path / escape.TREE_FILE)
    with pytest.raises(abm.AbmError, match="infector_pid"):
        escape.ingest(tmp_path, tmp_path / "log.csv", quiet=True)


# --------------------------------------------------------------------------
# Platform dispatch
# --------------------------------------------------------------------------
class _Cfg(dict):
    """Stands in for a loaded Config: `abm` resolves dotted keys on dicts too."""


def test_epihiper_is_the_default_and_needs_no_ingestion():
    cfg = _Cfg({"epihiper": {"output_csv": "out.csv.gz"}})
    assert abm.platform(cfg) == "epihiper"
    assert abm.needs_ingest(cfg) is False
    assert abm.transmission_log(cfg) == "out.csv.gz"
    assert abm.sidecars(cfg) == {}


def test_the_platform_neutral_key_wins_over_the_legacy_one():
    cfg = _Cfg({"abm": {"transmission_log": "new.csv"},
                "epihiper": {"output_csv": "old.csv"}})
    assert abm.transmission_log(cfg) == "new.csv"


def test_escape_derives_its_log_under_results():
    cfg = _Cfg({"abm": {"type": "escape"},
                "escape": {"run_dir": "/runs/r12"},
                "results_dir": "results/va_escape",
                "project_name": "va_escape"})
    assert abm.needs_ingest(cfg) is True
    assert abm.source(cfg) == "/runs/r12"
    assert abm.transmission_log(cfg) == (
        "results/va_escape/00_abm/va_escape.transmission_log.csv.gz")
    assert abm.sidecars(cfg)["chains"].endswith(".chains.csv")


def test_escape_without_a_run_dir_says_what_to_set():
    cfg = _Cfg({"abm": {"type": "escape"}})
    with pytest.raises(abm.AbmError, match="escape.run_dir"):
        abm.source(cfg)


def test_an_unknown_platform_lists_the_known_ones():
    with pytest.raises(abm.AbmError, match="epihiper, escape"):
        abm.platform(_Cfg({"abm": {"type": "nosuchmodel"}}))


def test_ingesting_epihiper_is_refused_rather_than_silently_skipped():
    cfg = _Cfg({"epihiper": {"output_csv": "out.csv.gz"}})
    with pytest.raises(abm.AbmError, match="already a transmission"):
        abm.ingest(cfg)


def test_sim_detections_mode_is_validated(run_dir):
    cfg = _Cfg({"abm": {"type": "escape", "transmission_log": "x.csv"},
                "escape": {"run_dir": str(run_dir), "sim_detections": "maybe"}})
    with pytest.raises(abm.AbmError, match="sim_detections"):
        abm.ingest(cfg)


# --------------------------------------------------------------------------
# Labelling components from the simulation's own chain attribution
# --------------------------------------------------------------------------
def _events():
    """Two components, matching the two chains in `_tree()`."""
    return pd.DataFrame({
        "alias_pid": ["1001.10", "1002.12", "1003.12", "1004.15"],
        "component_id": [0, 0, 1, 1],
        "exposure_tick": [10, 12, 12, 15],
        "pid": ["1001", "1002", "1003", "1004"],
    })


def _labels():
    return pd.DataFrame({
        "alias_pid": ["1001.10", "1002.12", "1003.12", "1004.15"],
        "root_pid": [1001, 1001, 1003, 1003],
        "root_source": ["spill", "spill", "conf", "conf"],
    })


def test_simulation_labels_follow_the_chain_root():
    from phylogas.benchmark.variants import assign_from_simulation

    out = assign_from_simulation(_events(), _labels())
    assert dict(zip(out["alias_pid"], out["variant_benchmark"])) == {
        "1001.10": "spill", "1002.12": "spill",
        "1003.12": "conf", "1004.15": "conf"}


def test_simulation_labels_fall_back_to_the_chain_id():
    """A model with no zoonotic/point-source split still identifies chains."""
    from phylogas.benchmark.variants import assign_from_simulation

    out = assign_from_simulation(_events(), _labels().drop(columns=["root_source"]))
    assert set(out["variant_benchmark"]) == {"1001", "1003"}


def test_a_component_spanning_two_chains_takes_the_majority():
    from phylogas.benchmark.variants import assign_from_simulation

    events = _events()
    events["component_id"] = 0            # one component over both chains
    labels = _labels()
    labels.loc[3, "root_source"] = "spill"   # 3 spill vs 1 conf
    out = assign_from_simulation(events, labels)
    assert set(out["variant_benchmark"]) == {"spill"}


def test_unlabelled_components_are_not_silently_dropped():
    from phylogas.benchmark.variants import assign_from_simulation, UNLABELLED

    out = assign_from_simulation(_events(), _labels().iloc[:2])
    labels = dict(zip(out["alias_pid"], out["variant_benchmark"]))
    assert labels["1001.10"] == "spill"
    assert labels["1003.12"] == UNLABELLED


def test_a_label_file_with_no_usable_column_says_to_use_the_schedule():
    from phylogas.benchmark.variants import assign_from_simulation

    bare = _labels()[["alias_pid"]]
    with pytest.raises(SystemExit, match="schedule"):
        assign_from_simulation(_events(), bare)


def test_mismatched_label_file_is_refused_rather_than_labelling_nothing():
    from phylogas.benchmark.variants import assign_from_simulation

    other = _labels()
    other["alias_pid"] = ["9.1", "9.2", "9.3", "9.4"]
    with pytest.raises(SystemExit, match="alias_pid matched"):
        assign_from_simulation(_events(), other)
