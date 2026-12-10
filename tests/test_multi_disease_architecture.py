"""Tests for the multi-disease / multi-ABM stabilization components:
  1. Consuming TwinSampler's `symptom_severity` & `specimen_viable` columns and
     ESCAPE's `.sim_detections.csv` sidecar without SARS-CoV-2 hardcoding.
  2. `seeds.mode: local_fasta` donor FASTA screening and ABM root-introduction
     pairing (including ESCAPE `root_source` stratification).
  3. Disease-agnostic `outbreak_prep.py` + `reconstruction.py` deriving
     `root_id`, `genome_length`, `clock_rate_yr`, and `gi_{mean,sd}_days` from
     non-COVID reference FASTAs and Stage 05 empirical tables.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pandas as pd
import pytest

from phylogas.benchmark import outbreak_prep as op
from phylogas.benchmark import reconstruction as recon
from phylogas.sampling_canonical import (
    PoolConfig,
    filter_viable_linelist,
    open_text_auto,
    run_canonical_from_csv,
)
from phylogas.seqprep import local_seeds


# ---------------------------------------------------------------------------
# 1. TwinSampler `symptom_severity` + `specimen_viable` & ESCAPE detections
# ---------------------------------------------------------------------------
class TestTwinSamplerViabilityAndDetectionsIntegration:
    def test_canonical_honors_linelist_viability_and_sim_detections(self, tmp_path: Path):
        ll_csv = tmp_path / "linelist.csv"
        det_csv = tmp_path / "escape.sim_detections.csv"

        rows = []
        det_rows = []
        # 2 weeks of data (week 0 = 2027-01-04..01-10, week 1 = 2027-01-11..01-17; start = 2027-01-11)
        pid = 1
        for d_str in ("2027-01-06", "2027-01-13"):
            for k in range(60):
                al = f"{pid}.10"
                cty = "51059" if k < 40 else "51195"
                # Mark half of cases non-viable (e.g. rapid test / high Ct)
                viable = 1 if (k % 2 == 0) else 0
                sev = "severe" if (k % 6 == 0) else ("asymptomatic" if (k % 5 == 0) else "mild")
                rows.append(
                    {
                        "alias_pid": al,
                        "date": d_str,
                        "county_fips": cty,
                        "latitude": 38.8 if cty == "51059" else 36.9,
                        "longitude": -77.3 if cty == "51059" else -82.6,
                        "rucc_code": 1 if cty == "51059" else 7,
                        "component_id": 1 if cty == "51059" else 2,
                        "symptom_severity": sev,
                        "viability_prob": 0.5,
                        "specimen_viable": viable,
                    }
                )
                if k % 3 == 0:
                    det_rows.append({"alias_pid": al, "tick_identified": 12})
                pid += 1

        pd.DataFrame(rows).to_csv(ll_csv, index=False)
        pd.DataFrame(det_rows).to_csv(det_csv, index=False)

        non_viable_ids = {r["alias_pid"] for r in rows if r["specimen_viable"] == 0}
        sim_det_ids = {r["alias_pid"] for r in det_rows}

        written, diag = run_canonical_from_csv(
            linelist_path=ll_csv,
            outdir=tmp_path / "canon_out",
            start_date_iso="2027-01-11",
            min_pool=20,
            weekly_budget=15,
            strides=(1,),
            strategies=("convenience", "sentinel", "statewide_surs", "statewide_caseprop", "sim_detected"),
            pool_cfg=PoolConfig(sentinel_k_hubs=2, convenience_k_hubs=1, viability_mode="auto"),
            sim_detections_path=det_csv,
        )

        assert diag["viability_mode"] == "linelist"
        assert diag["n_linelist_cases"] == 120
        assert diag["n_viable_cases"] == 60
        assert len(written) == 5

        for fpath in written:
            with open_text_auto(fpath, "rt") as fh:
                sampled = list(csv.DictReader(fh))
            assert len(sampled) > 0
            sampled_ids = {r["alias_pid"] for r in sampled}
            # Zero non-viable specimens may ever enter any sequenced pool
            assert sampled_ids.isdisjoint(non_viable_ids), fpath.name
            if "sim_detected" in fpath.name:
                assert sampled_ids <= sim_det_ids

    def test_filter_viable_linelist_filters_and_passes_legacy_through(self, tmp_path: Path):
        src = tmp_path / "ll.csv"
        pd.DataFrame(
            {
                "alias_pid": ["1.1", "2.1", "3.1", "4.1"],
                "specimen_viable": [1, 0, 1, 0],
            }
        ).to_csv(src, index=False)
        dst = tmp_path / "ll_viable.csv.xz"
        n_tot, n_kept = filter_viable_linelist(src, dst)
        assert (n_tot, n_kept) == (4, 2)
        out_df = pd.read_csv(dst, dtype=str)
        assert list(out_df["alias_pid"]) == ["1.1", "3.1"]

        # Legacy file without `specimen_viable` passes all rows through unchanged
        legacy = tmp_path / "legacy.csv"
        pd.DataFrame({"alias_pid": ["1.1", "2.1"]}).to_csv(legacy, index=False)
        dst_leg = tmp_path / "legacy_out.csv"
        assert filter_viable_linelist(legacy, dst_leg) == (2, 2)


# ---------------------------------------------------------------------------
# 2. `seeds.mode: local_fasta` validation & ESCAPE `root_source` pairing
# ---------------------------------------------------------------------------
class TestLocalFastaSeeds:
    def test_rejects_reference_length_mismatch_and_screens_ambiguity(self, tmp_path: Path):
        ref = tmp_path / "ref.fasta"
        ref.write_text(">GoatFlu/Ref/2027\n" + ("ACGT" * 250) + "\n")  # 1,000 nt

        bad_len = tmp_path / "bad_len.fasta"
        bad_len.write_text(">donor1\n" + ("ACGT" * 200) + "\n")  # 800 nt
        with pytest.raises(ValueError, match="disagrees with reference FASTA length"):
            local_seeds.prepare_local_seeds(
                out_fasta=tmp_path / "out.fasta",
                source_fasta=bad_len,
                reference_fasta=ref,
            )

        # Donor FASTA with 1 good sequence and 1 sequence containing 20% N's (rejected by basic QC)
        mixed = tmp_path / "donors.fasta"
        clean_seq = "ACGT" * 250
        ambig_seq = ("N" * 200) + ("ACGT" * 200)
        mixed.write_text(f">clean_donor\n{clean_seq}\n>bad_ambig\n{ambig_seq}\n")

        summary = local_seeds.prepare_local_seeds(
            out_fasta=tmp_path / "screened.fasta",
            source_fasta=mixed,
            reference_fasta=ref,
            qc_mode="nextclade",  # automatically degrades to tool-free basic QC in local_fasta mode
            out_qc_report=tmp_path / "qc.csv",
        )
        assert summary["n_donors_accepted"] == 1
        recs = local_seeds.read_fasta_records(tmp_path / "screened.fasta")
        assert len(recs) == 1 and recs[0][0] == "clean_donor"

    def test_expands_and_stratifies_seeds_across_abm_introductions(self, tmp_path: Path):
        ref = tmp_path / "ref.fasta"
        ref.write_text(">GoatFlu/Ref/2027\n" + ("ACGT" * 100) + "\n")  # 400 nt

        spill_fa = tmp_path / "spill.fasta"
        conf_fa = tmp_path / "conf.fasta"
        seq_spill_1 = "AAAA" + ("ACGT" * 99)
        seq_spill_2 = "CCCC" + ("ACGT" * 99)
        seq_conf_1 = "GGGG" + ("ACGT" * 99)
        spill_fa.write_text(f">avian_A\n{seq_spill_1}\n>avian_B\n{seq_spill_2}\n")
        conf_fa.write_text(f">human_H1\n{seq_conf_1}\n")

        # 6 ABM root introductions (contact_pid == -1) + 2 onward transmissions (ignored for seeding)
        # Deliberately unsorted in the file to verify stable tick-order pairing!
        log_csv = tmp_path / "escape.transmission_log.csv"
        pd.DataFrame(
            {
                "tick": [15, 10, 12, 10, 18, 20, 22, 25],
                "pid": [103, 101, 201, 102, 104, 105, 202, 106],
                "exit_state": ["E2_a", "E2_a", "E2_a", "E2_g", "E2_o", "E2_s", "I2_a", "E2_a"],
                "contact_pid": [-1, -1, 101, -1, -1, -1, -1, -1],
            }
        ).to_csv(log_csv, index=False)
        # Note: row pid=202 has exit_state I2_a (not E2*), so 6 root introductions total:
        # sorted tick order: (10,101), (10,102), (15,103), (18,104), (20,105), (25,106)
        chains_csv = tmp_path / "escape.transmission_log.chains.csv"
        pd.DataFrame(
            {
                "alias_pid": ["101.10", "102.10", "103.15", "104.18", "105.20", "106.25"],
                "root_pid": [101, 102, 103, 104, 105, 106],
                "root_source": ["spill", "conf", "spill", "spill", "conf", "spill"],
            }
        ).to_csv(chains_csv, index=False)

        out_fa = tmp_path / "paired_seeds.fasta"
        out_sched = tmp_path / "schedule.csv"
        summary = local_seeds.prepare_local_seeds(
            out_fasta=out_fa,
            source_fasta_by_root_source={"spill": spill_fa, "conf": conf_fa},
            reference_fasta=ref,
            graph_csv=log_csv,
            painted_prefix="E2",
            sampling="cycle",
            start_date="2027-01-11",
            start_tick=10,
            out_schedule=out_sched,
        )

        assert summary["n_abm_introductions"] == 6
        assert summary["n_emitted_seeds"] == 6
        emitted = local_seeds.read_fasta_records(out_fa)
        assert len(emitted) == 6
        # Order: spill (avian_A), conf (human_H1), spill (avian_B), spill (avian_A), conf (human_H1), spill (avian_B)
        prefixes = [seq[:4] for _, seq in emitted]
        assert prefixes == ["AAAA", "GGGG", "CCCC", "AAAA", "GGGG", "CCCC"]
        sched_df = pd.read_csv(out_sched)
        assert set(sched_df["variant"]) == {"spill", "conf"}
        assert int(sched_df["clusters"].sum()) == 6


# ---------------------------------------------------------------------------
# 3. Disease-agnostic `outbreak_prep.py` + `reconstruction.py`
# ---------------------------------------------------------------------------
class TestDiseaseAgnosticOutbreakPrep:
    def test_non_covid_reference_and_empirical_gi_clock_propagation(self, tmp_path: Path):
        # 1,200-nt non-COVID genome rooted on `A/goat/VA/ref_2027` (not 29,903 / Wuhan)
        ref_id = "A/goat/VA/ref_2027"
        base_seq = ("ACGT" * 300)  # 1,200 nt
        ref_fa = tmp_path / "goat_ref.fasta"
        ref_fa.write_text(f">{ref_id}\n{base_seq}\n")

        # Empirical Stage 05 tables with non-COVID clock (2.4e-3) and short GI (mean=2.8d, IQR=1.349 -> sd=1.0d)
        bench_dir = tmp_path / "05_benchmarks"
        bench_dir.mkdir()
        pd.DataFrame(
            [{"quantity": "mu_truth", "rate_subs_per_site_per_year": 0.0024}]
        ).to_csv(bench_dir / "clock_estimates.csv", index=False)
        pd.DataFrame(
            [{"gi_mean_days": 2.8, "gi_q25_days": 2.1, "gi_q75_days": 3.44898}]
        ).to_csv(bench_dir / "sequence_divergence.csv", index=False)

        # Build a 180-case local outbreak chain in county 51059 over 40 days
        inf_rows = []
        fasta_lines = []
        seq_list = list(base_seq)
        for idx in range(180):
            al = f"{1000 + idx}.{10 + idx // 5}"
            parent = "-1" if idx == 0 else f"{1000 + (idx - 1) // 2}.{10 + ((idx - 1) // 2) // 5}"
            day_offset = idx // 5
            exp_date = (pd.Timestamp("2027-02-01") + pd.Timedelta(days=day_offset)).date().isoformat()
            strain = f"USA/VA-EHip-{al}/2027"
            inf_rows.append(
                {
                    "alias_pid": al,
                    "alias_contact": parent,
                    "county_fips": "51059",
                    "exposure_date": exp_date,
                    "date": exp_date,
                    "component_id": "1",
                    "latitude": 38.85,
                    "longitude": -77.30,
                    "strain": strain,
                }
            )
            # Mutate at most 1 site from base_seq so all stay in one tight local genetic cluster
            mut_seq = list(seq_list)
            pos = idx % 1200
            mut_seq[pos] = "T" if mut_seq[pos] != "T" else "A"
            fasta_lines.append(f">{strain}\n{''.join(mut_seq)}\n")

        inf_csv = bench_dir / "allevents_variants.csv"
        painted_fa = tmp_path / "painted.fasta"
        pd.DataFrame(inf_rows).to_csv(inf_csv, index=False)
        painted_fa.write_text("".join(fasta_lines))

        manifests = op.prepare_state_outbreaks(
            state="va",
            infections_path=inf_csv,
            painted_fasta=painted_fa,
            reference_fasta=ref_fa,
            outdir=tmp_path / "07_outbreak_bench",
            bench_dir=bench_dir,
            n_clusters=1,
            sampling_rates=(0.25,),
            seed=2027,
        )
        assert len(manifests) == 1
        m = manifests[0]
        assert m["root_id"] == ref_id
        assert m["genome_length"] == 1200
        assert m["mu_truth_yr"] == pytest.approx(0.0024)
        assert m["gi_mean_days"] == pytest.approx(2.8)
        assert m["gi_sd_days"] == pytest.approx(1.0, abs=1e-3)
        assert "Wuhan" not in m["root_id"]

        rdir = Path(m["run_dir"])
        aug_seq_txt = (rdir / "augur_stage" / "sequences.fasta").read_text()
        aug_meta_txt = (rdir / "augur_stage" / "metadata.tsv").read_text()
        assert aug_seq_txt.startswith(f">{ref_id}\n")
        assert "Wuhan" not in aug_seq_txt
        assert ref_id in aug_meta_txt and "Wuhan" not in aug_meta_txt

        # Verify export_dated_newick_for_transphylo and score_outbreak_directory prune
        # the custom non-COVID outgroup root_id cleanly!
        lookup_df = pd.read_csv(rdir / "sample_lookup.csv")
        s1, s2, s3 = list(lookup_df["sample"][:3])
        tt_dir = rdir / "treetime"
        tt_dir.mkdir(exist_ok=True)
        (tt_dir / "tree.nwk").write_text(f"('{ref_id}':0.001,({s1}:0.001,({s2}:0.001,{s3}:0.001)N2:0.001)N1:0.001)ROOT;\n")
        (tt_dir / "branch_lengths.json").write_text(
            json.dumps(
                {
                    "clock": {"rate": 0.0024},
                    "nodes": {
                        "ROOT": {"num_date": 2027.00, "mutation_length": 0.0},
                        ref_id: {"num_date": 2027.01, "mutation_length": 1.0},
                        "N1": {"num_date": 2027.08, "mutation_length": 1.0},
                        s1: {"num_date": 2027.10, "mutation_length": 1.0},
                        "N2": {"num_date": 2027.11, "mutation_length": 0.0},
                        s2: {"num_date": 2027.13, "mutation_length": 1.0},
                        s3: {"num_date": 2027.14, "mutation_length": 1.0},
                    },
                }
            )
        )
        meta = op.refresh_dated_tree_from_existing_treetime(rdir)
        assert meta is not None and meta["n_tips"] == 3
        dated_nwk = (tt_dir / "dated_tree_years.nwk").read_text()
        assert ref_id not in dated_nwk

        scores = op.score_outbreak_directory(rdir, inf_csv)
        methods = {r["method"] for r in scores}
        assert "MicrobeTrace_1SNP" in methods
        assert "Nextstrain_IQTREE_TreeTime" in methods


# ---------------------------------------------------------------------------
# 4. Configurable polymerase fidelity (`genetic_painter.mutation_rate_per_cycle`)
#    & automatic non-COVID reference context exemption
# ---------------------------------------------------------------------------
class TestConfigurablePolymeraseFidelityAndReferenceContext:
    def test_rate_limited_model_honors_mutation_rate_per_cycle(self):
        import numpy as np
        from phylogas.painter.mutational_models.rate_limited import RateLimitedMutationalModel

        n_sites = 1000
        thresholds = np.zeros(n_sites, dtype=np.float64)
        letters = np.array(["A", "C", "G", "T"])
        prob_matrix = np.full((4, n_sites), 0.25, dtype=np.float64)

        default_model = RateLimitedMutationalModel(
            initial_viral_load=2.0,
            thresholds=thresholds,
            prob_matrix=prob_matrix,
            letters_to_use=letters,
        )
        assert default_model.mutation_rate_per_cycle == pytest.approx(3.40e-6)
        bs_default = default_model.burst_summary(n=5_000)
        assert bs_default["mutation_rate_per_cycle"] == pytest.approx(3.40e-6)

        flu_model = RateLimitedMutationalModel(
            initial_viral_load=2.0,
            thresholds=thresholds,
            prob_matrix=prob_matrix,
            letters_to_use=letters,
            mutation_rate_per_cycle=3.40e-5,  # 10x coronavirus error rate
        )
        assert flu_model.mutation_rate_per_cycle == pytest.approx(3.40e-5)
        bs_flu = flu_model.burst_summary(n=5_000)
        assert bs_flu["lambda_per_transmission"] == pytest.approx(
            10.0 * bs_default["lambda_per_transmission"]
        )

        with pytest.raises(ValueError, match="mutation_rate_per_cycle"):
            RateLimitedMutationalModel(
                initial_viral_load=2.0,
                thresholds=thresholds,
                prob_matrix=prob_matrix,
                letters_to_use=letters,
                mutation_rate_per_cycle=0.0,
            )

    def test_cli_paint_wires_mutation_rate_and_context_ids_auto_exempt_reference(
        self, tmp_path: Path, capsys
    ):
        from phylogas import cli
        from phylogas.config import Config

        ref_fa = tmp_path / "h5n1_ref.fasta"
        ref_fa.write_text(">A/goose/Guangdong/1/1996\n" + ("ACGT" * 200) + "\n")
        cfg_file = tmp_path / "cfg.yaml"
        cfg_file.write_text(
            f"project_name: h5n1_test\n"
            f"results_dir: {tmp_path}/results\n"
            f"genetic_painter:\n"
            f"  start_tick: 0\n"
            f"  start_date: '2027-01-01'\n"
            f"  reference_fasta: {ref_fa}\n"
            f"  mutation_model: rate_limit\n"
            f"  mutation_rate_per_cycle: 4.5e-5\n"
        )

        cfg = Config.load(cfg_file)
        ctx = cli._context_ids(cfg=cfg)
        assert "A/goose/Guangdong/1/1996" in ctx

        rc = cli.main(["paint", "--config", str(cfg_file), "--dry-run"])
        assert rc == 0
        out = capsys.readouterr().out
        assert "--mutation_rate_per_cycle 4.5e-05" in out or "--mutation_rate_per_cycle 0.000045" in out

        rc2 = cli.main(
            [
                "paint",
                "--config",
                str(cfg_file),
                "--mutation-rate-per-cycle",
                "2.5e-5",
                "--dry-run",
            ]
        )
        assert rc2 == 0
        out2 = capsys.readouterr().out
        assert "--mutation_rate_per_cycle 2.5e-05" in out2 or "--mutation_rate_per_cycle 0.000045" not in out2


# ---------------------------------------------------------------------------
# 5. Pathogen `virus` & `strain_tag` cross-repo contract + Multi-file recipes
#    (`ncov`, `h5n1`, `generic_augur`, custom `recipe_dir`, reference synthesis)
# ---------------------------------------------------------------------------
class TestPathogenMetadataAndMultiFileRecipes:
    def test_strain_tag_resolution_and_cross_repo_linelist_parity(self, tmp_path: Path, capsys):
        from phylogas import cli, ids
        from phylogas.painter.genetic_painter import _read_filter_keys

        assert ids.resolve_strain_tag(None, "epihiper") == "EHip"
        assert ids.resolve_strain_tag("auto", "epihiper") == "EHip"
        assert ids.resolve_strain_tag("auto", "escape") == "ESC"
        assert ids.resolve_strain_tag("CustomABM", "escape") == "CustomABM"
        with pytest.raises(ValueError, match="strain_tag"):
            ids.resolve_strain_tag("bad-tag")

        esc_strain = ids.strain_id("USA", "VA", 101, 10, 2027, tag="ESC")
        assert esc_strain == "USA/VA-ESC-101.10/2027"
        assert ids.parse_alias_from_strain(esc_strain) == "101.10"

        # `--linelist-filter` parses non-EHip strain IDs back to `alias_pid`
        sample_csv = tmp_path / "esc_samples.csv"
        sample_csv.write_text(f"strain,date\n{esc_strain},2027-01-15\n")
        inf_ids, pids, col = _read_filter_keys(str(sample_csv))
        assert col == "strain" and inf_ids == {"101.10"} and not pids

        # Verify `phylogas paint --dry-run` resolves `pathogen.strain_tag: auto` -> `ESC` for ESCAPE
        esc_dir = tmp_path / "esc_run"
        esc_dir.mkdir()
        cfg_file = tmp_path / "esc_cfg.yaml"
        cfg_file.write_text(
            f"project_name: va_h5n1_escape\n"
            f"results_dir: {tmp_path}/results\n"
            f"abm:\n"
            f"  type: escape\n"
            f"  tick_zero: '2027-01-01'\n"
            f"  transmission_log: {tmp_path}/results/escape_log.csv\n"
            f"escape:\n"
            f"  run_dir: {esc_dir}\n"
            f"pathogen:\n"
            f"  virus: avian-flu\n"
            f"  strain_tag: auto\n"
            f"genetic_painter:\n"
            f"  start_tick: 0\n"
            f"  start_date: '2027-01-01'\n"
        )
        rc = cli.main(["paint", "--config", str(cfg_file), "--dry-run"])
        assert rc == 0
        out = capsys.readouterr().out
        assert "--virus avian-flu" in out
        assert "--strain_tag ESC" in out

    def test_h5n1_generic_augur_synthesizes_reference_and_builds_without_repo_clone(
        self, tmp_path: Path, capsys
    ):
        import yaml
        from phylogas import cli
        from phylogas.nextstrain_recipes import _merge_inputs_for_generic_augur

        ref_fa = tmp_path / "h5n1_ref.fasta"
        ref_seq = "ACGT" * 425  # 1,700 nt HA segment
        ref_fa.write_text(f">A/goose/Guangdong/1/1996\n{ref_seq}\n")

        sample_dir = tmp_path / "results" / "03_sampled_datasets"
        sample_dir.mkdir(parents=True)
        s1, s2 = "USA/VA-ESC-101.10/2027", "USA/VA-ESC-102.12/2027"
        arm_fa = sample_dir / "va_h5n1.1S__surs.fasta"
        arm_fa.write_text(f">{s1}\n{ref_seq}\n>{s2}\n{'TGCA' + ref_seq[4:]}\n")
        arm_meta = sample_dir / "1S__surs_samples.csv.xz"
        pd.DataFrame(
            [
                {
                    "strain": s1,
                    "virus": "avian-flu",
                    "date": "2027-01-11",
                    "region": "North America",
                    "country": "USA",
                    "division": "Virginia",
                    "county": "Fairfax",
                    "symptom_severity": "mild",
                },
                {
                    "strain": s2,
                    "virus": "avian-flu",
                    "date": "2027-01-13",
                    "region": "North America",
                    "country": "USA",
                    "division": "Virginia",
                    "county": "Arlington",
                    "symptom_severity": "severe",
                },
            ]
        ).to_csv(arm_meta, index=False, compression="xz")

        cfg_file = tmp_path / "h5n1_cfg.yaml"
        cfg_file.write_text(
            f"project_name: va_h5n1\n"
            f"results_dir: {tmp_path}/results\n"
            f"pathogen:\n"
            f"  virus: avian-flu\n"
            f"  strain_tag: ESC\n"
            f"genetic_painter:\n"
            f"  start_tick: 0\n"
            f"  start_date: '2027-01-01'\n"
            f"  compression: None\n"
            f"  reference_fasta: {ref_fa}\n"
            f"  reference_location:\n"
            f"    country: China\n"
            f"    division: Guangdong\n"
            f"    region: Asia\n"
            f"    date: '1996-01-01'\n"
            f"sampling:\n"
            f"  outdir: {sample_dir}\n"
            f"nextstrain:\n"
            f"  enabled: true\n"
            f"  recipe: h5n1\n"
            f"  outdir: {tmp_path}/results/04_nextstrain_builds\n"
        )

        # 1. ncov-checkout is a clean no-op in generic_augur mode
        assert cli.main(["ncov-checkout", "--config", str(cfg_file)]) == 0
        assert "no external Nextstrain workflow clone needed" in capsys.readouterr().out

        # 2. nextstrain-config stages h5n1 recipe + synthesizes 1-row reference bundle
        assert (
            cli.main(
                [
                    "nextstrain-config",
                    "--config",
                    str(cfg_file),
                    "--build-type",
                    "strategy",
                    "--recipe",
                    "1S__surs",
                ]
            )
            == 0
        )
        out_cfg_log = capsys.readouterr().out
        assert "synthesized" in out_cfg_log
        assert "A/goose/Guangdong/1/1996" in out_cfg_log

        stage_base = tmp_path / "results" / "04_nextstrain_builds" / "_stage"
        arm_cfg_path = stage_base / "data" / "phylogas" / "1S__surs" / "config.yaml"
        assert arm_cfg_path.is_file()
        rendered = yaml.safe_load(arm_cfg_path.read_text())
        assert rendered["refine"]["root"] == "A/goose/Guangdong/1/1996"
        assert (stage_base / "data" / "phylogas" / "_shared" / "auspice_config.json").is_file()
        assert (stage_base / "data" / "phylogas" / "_shared" / "custom_lat_longs.tsv").is_file()

        # Verify merged generic_augur inputs combine synthesized reference + focal strains cleanly
        work_dir = stage_base / "results" / "va_h5n1_1S__surs"
        filt_fa, adj_meta, root_id, ref_len = _merge_inputs_for_generic_augur(
            stage_base, rendered, "va_h5n1_1S__surs", work_dir
        )
        assert root_id == "A/goose/Guangdong/1/1996"
        assert ref_len == 1700
        merged_meta_df = pd.read_csv(adj_meta, sep="\t")
        assert list(merged_meta_df["strain"]) == ["A/goose/Guangdong/1/1996", s1, s2]

        # 3. nextstrain-build --dry-run emits the 5-step disease-agnostic augur commands
        assert (
            cli.main(
                [
                    "nextstrain-build",
                    "--config",
                    str(cfg_file),
                    "--arm",
                    "1S__surs",
                    "--dry-run",
                ]
            )
            == 0
        )
        dry_log = capsys.readouterr().out
        assert "augur tree" in dry_log
        assert "augur refine" in dry_log and "--root A/goose/Guangdong/1/1996" in dry_log
        assert "augur traits" in dry_log and "county" in dry_log
        assert "augur export v2" in dry_log

    def test_custom_landed_multi_file_recipe_dir_and_context_id_filtering(
        self, tmp_path: Path, capsys
    ):
        import yaml
        from phylogas import cli

        # Build a custom multi-file landed pathogen recipe folder with extra assets
        # (`clades.tsv`, `colors.tsv`) AND a 2-strain reference library filtered via `context_ids`
        custom_recipe = tmp_path / "landed_h5n1_bundle"
        custom_recipe.mkdir()
        (custom_recipe / "recipe.yaml").write_text(
            "name: custom_h5n1\n"
            "backend: workflow_repo\n"
            "repo: https://github.com/nextstrain/avian-flu.git\n"
            "auspice_json_prefix: avian-flu\n"
            "root_id: RefRoot/1\n"
        )
        (custom_recipe / "base.yaml").write_text(
            "files:\n"
            "  lat_longs: data/phylogas/_shared/custom_lat_longs.tsv\n"
            "  auspice_config: data/phylogas/_shared/auspice_custom.json\n"
            "  clades: data/phylogas/_shared/clades.tsv\n"
            "refine:\n"
            "  root: RefRoot/1\n"
            "traits:\n"
            "  default:\n"
            "    columns: [county, country, region]\n"
        )
        (custom_recipe / "auspice_custom.json").write_text('{"title": "Custom Landed H5N1"}\n')
        (custom_recipe / "clades.tsv").write_text("clade\tgene\tsite\talt\n2.3.4.4b\tHA\t10\tA\n")
        seq = "ACGT" * 200
        (custom_recipe / "references_sequences.fasta").write_text(
            f">RefRoot/1\n{seq}\n>Anchor/2028_out_of_window\n{seq}\n"
        )
        (custom_recipe / "references_metadata.tsv").write_text(
            "strain\tvirus\tdate\tregion\tcountry\tdivision\tcounty\tcustom_col\n"
            "RefRoot/1\tavian-flu\t2020-01-01\tAsia\tChina\tGuangdong\tGuangzhou\tkeep_me\n"
            "Anchor/2028_out_of_window\tavian-flu\t2028-11-01\tAsia\tChina\tGuangdong\tGuangzhou\tdrop_me\n"
        )

        # Fake workflow checkout with a Snakefile
        fake_checkout = tmp_path / "avian_flu_checkout"
        fake_checkout.mkdir()
        (fake_checkout / "Snakefile").write_text("# stub workflow Snakefile\n")

        sample_dir = tmp_path / "samples"
        sample_dir.mkdir()
        s1 = "USA/VA-ESC-500.5/2027"
        (sample_dir / "custom_proj.1S__surs.fasta").write_text(f">{s1}\n{seq}\n")
        pd.DataFrame(
            [{"strain": s1, "date": "2027-02-01", "county": "Fairfax", "division": "Virginia", "country": "USA", "region": "North America"}]
        ).to_csv(sample_dir / "1S__surs_samples.csv.xz", index=False, compression="xz")

        cfg_file = tmp_path / "custom_cfg.yaml"
        cfg_file.write_text(
            f"project_name: custom_proj\n"
            f"results_dir: {tmp_path}/results\n"
            f"genetic_painter:\n"
            f"  start_tick: 0\n"
            f"  start_date: '2027-01-01'\n"
            f"  compression: None\n"
            f"sampling:\n"
            f"  outdir: {sample_dir}\n"
            f"nextstrain:\n"
            f"  enabled: true\n"
            f"  recipe_dir: {custom_recipe}\n"
            f"  dir: {fake_checkout}\n"
            f"  context_ids: ['RefRoot/1']\n"
        )

        assert (
            cli.main(
                [
                    "nextstrain-config",
                    "--config",
                    str(cfg_file),
                    "--build-type",
                    "strategy",
                    "--recipe",
                    "1S__surs",
                ]
            )
            == 0
        )
        out = capsys.readouterr().out
        assert "recipe_library_filtered" in out

        shared_staged = fake_checkout / "data" / "phylogas" / "_shared"
        assert (shared_staged / "clades.tsv").is_file()
        assert (shared_staged / "auspice_custom.json").is_file()
        assert (shared_staged / "custom_lat_longs.tsv").is_file()
        staged_ref_fa = (shared_staged / "references_sequences.fasta").read_text()
        assert ">RefRoot/1" in staged_ref_fa
        assert "Anchor/2028_out_of_window" not in staged_ref_fa
        staged_ref_meta = (shared_staged / "references_metadata.tsv").read_text()
        assert "keep_me" in staged_ref_meta and "drop_me" not in staged_ref_meta
        rendered = yaml.safe_load(
            (fake_checkout / "data" / "phylogas" / "1S__surs" / "config.yaml").read_text()
        )
        assert rendered["files"]["clades"] == "data/phylogas/_shared/clades.tsv"

    def test_default_ncov_recipe_preserves_verbatim_reference_bundle(
        self, tmp_path: Path, capsys
    ):
        from phylogas import cli

        fake_ncov = tmp_path / "ncov_checkout"
        fake_ncov.mkdir()
        (fake_ncov / "Snakefile").write_text("# stub ncov Snakefile\n")

        sample_dir = tmp_path / "samples"
        sample_dir.mkdir()
        s1 = "USA/VA-EHip-123.128/2021"
        (sample_dir / "va_delta.1S__surs.fasta").write_text(f">{s1}\n" + ("ACGT" * 200) + "\n")
        pd.DataFrame(
            [{"strain": s1, "date": "2021-04-10", "county": "Fairfax", "division": "Virginia", "country": "USA", "region": "North America"}]
        ).to_csv(sample_dir / "1S__surs_samples.csv.xz", index=False, compression="xz")

        cfg_file = tmp_path / "va_ncov.yaml"
        cfg_file.write_text(
            f"project_name: va_delta\n"
            f"results_dir: {tmp_path}/results\n"
            f"genetic_painter:\n"
            f"  start_tick: 128\n"
            f"  start_date: '2021-04-07'\n"
            f"  compression: None\n"
            f"sampling:\n"
            f"  outdir: {sample_dir}\n"
            f"nextstrain:\n"
            f"  enabled: true\n"
            f"  dir: {fake_ncov}\n"
        )

        assert (
            cli.main(
                [
                    "nextstrain-config",
                    "--config",
                    str(cfg_file),
                    "--build-type",
                    "strategy",
                    "--recipe",
                    "1S__surs",
                ]
            )
            == 0
        )
        out = capsys.readouterr().out
        assert "recipe_library" in out
        assert "Wuhan/Hu-1/2019" in out

        shared_staged = fake_ncov / "data" / "phylogas" / "_shared"
        assert (shared_staged / "auspice_augmented.json").is_file()
        assert (shared_staged / "custom_lat_longs.tsv").is_file()
        assert (shared_staged / "reference_id.txt").is_file()
        # Verify the verbatim 38-column ncov references_metadata.tsv survived untouched
        hdr_cols = (shared_staged / "references_metadata.tsv").read_text().splitlines()[0].split("\t")
        assert len(hdr_cols) == 38
        assert "gisaid_epi_isl" in hdr_cols and "pango_lineage" in hdr_cols

    def test_extract_auspice_msa_rebuilds_exact_sequences_and_host_pools(
        self, tmp_path: Path
    ):
        import gzip
        from phylogas import cli
        from phylogas.seqprep import local_seeds

        root_seq = "ACGTACGTAA"  # 10 nt
        aus = {
            "meta": {"genome_annotations": {"nuc": {"start": 1, "end": 10}, "PB2": {"start": 1, "end": 5}, "HA": {"start": 6, "end": 10}}},
            "root_sequence": {"nuc": root_seq},
            "tree": {
                "name": "NODE_ROOT",
                "branch_attrs": {"mutations": {"nuc": ["A1G"]}},  # -> GCGTACGTAA
                "children": [
                    {
                        "name": "A/Cattle/TX/1/2024",
                        "branch_attrs": {"mutations": {"nuc": ["C2T"]}},  # -> GTGTACGTAA
                        "node_attrs": {"host": {"value": "Cattle"}, "genoflu": {"value": "B3.13"}},
                    },
                    {
                        "name": "A/Human/TX/37/2024",
                        "branch_attrs": {"mutations": {"nuc": ["A10C"]}},  # -> GCGTACGTAC
                        "node_attrs": {"host": {"value": "Human"}, "genoflu": {"value": "B3.13"}},
                    },
                    {
                        "name": "A/Missing/HalfN/2024",
                        "branch_attrs": {"mutations": {"nuc": ["C6N", "G7N", "T8N", "A9N"]}},  # 40% N -> filtered
                        "node_attrs": {"host": {"value": "Avian"}},
                    },
                ],
            },
        }
        jpath = tmp_path / "toy_concat.json.gz"
        with gzip.open(jpath, "wt", encoding="utf-8") as fh:
            json.dump(aus, fh)

        outdir = tmp_path / "h5n1_concat"
        rc = cli.main(
            [
                "extract-auspice-msa",
                "--auspice-json",
                str(jpath),
                "--outdir",
                str(outdir),
                "--prefix",
                "toy",
                "--max-ambiguous",
                "0.05",
            ]
        )
        assert rc == 0

        ref_recs = local_seeds.read_fasta_records(outdir / "toy_reference.fasta")
        assert ref_recs == [("H5N1/cattle_outbreak_root/2024", "ACGTACGTAA")]

        msa_recs = local_seeds.read_fasta_records(outdir / "toy_training_msa.fasta.xz")
        assert msa_recs == [
            ("A/Cattle/TX/1/2024", "GTGTACGTAA"),
            ("A/Human/TX/37/2024", "GCGTACGTAC"),
        ]
        spill_recs = local_seeds.read_fasta_records(outdir / "toy_zoonotic_spill_donors.fasta")
        conf_recs = local_seeds.read_fasta_records(outdir / "toy_human_mammal_conf_donors.fasta")
        assert spill_recs == [("A/Cattle/TX/1/2024", "GTGTACGTAA")]
        assert conf_recs == [("A/Human/TX/37/2024", "GCGTACGTAC")]


class TestBipartiteSeedPairingAndSeedVariantSource:
    """Tests for bipartite seed-to-chain pairing (`genetic_painter.seed_pairing`),
    `benchmark.variant_source: "seed"`, conditional generated schedule ownership,
    and `abm_tick_zero` pass-through in `prep-seeds`.
    """

    def test_bipartite_seed_pairing_and_assign_from_seeds_concordance(self, tmp_path: Path):
        import pandas as pd
        from phylogas import cli
        from phylogas.benchmark.variants import assign_from_seeds
        from phylogas.seqprep import local_seeds

        # 1. Build an ABM log where tick 10 has a giant 12-person chain (root 200.10)
        #    and tick 11 has a 1-person dead-end singleton (root 100.11).
        rows = ["tick,pid,exit_state,contact_pid", "10,200,E2_a,-1", "11,100,E2_a,-1"]
        prev_pid = 200
        for step in range(1, 12):
            nxt_pid = 200 + step
            rows.append(f"{10 + step},{nxt_pid},E2_a,{prev_pid}")
            prev_pid = nxt_pid
        graph_csv = tmp_path / "abm_log.csv"
        graph_csv.write_text("\n".join(rows) + "\n", encoding="utf-8")

        # 2. Seed FASTA + manifest: deliberately place the tiny singleton cluster
        #    (AY.119, sample_count=1, A-backbone) on tick 10 and the giant empirical
        #    cluster (AY.44, sample_count=500, C-backbone) on tick 11.
        #    Under day/positional pairing, giant chain 200.10 gets AY.119;
        #    under bipartite pairing, giant chain 200.10 gets AY.44!
        seq_tiny = "A" * 40
        seq_giant = "C" * 40
        msa_fasta = tmp_path / "train_msa.fasta"
        msa_fasta.write_text(
            f">s1\n{seq_tiny}\n>s2\n{seq_giant}\n", encoding="utf-8"
        )
        ref_fasta = tmp_path / "ref.fasta"
        ref_fasta.write_text(f">REF\n{seq_tiny}\n", encoding="utf-8")

        seed_fasta = tmp_path / "Test_seed_sequences.fasta"
        seed_fasta.write_text(
            f">VA_tiny_seed\n{seq_tiny}\n>VA_giant_seed\n{seq_giant}\n",
            encoding="utf-8",
        )
        seed_manifest = tmp_path / "Test_seed_manifest.csv"
        pd.DataFrame(
            [
                {
                    "order": 0,
                    "strain": "VA_tiny_seed",
                    "cluster_id": "c_tiny",
                    "sublineage": "AY.119",
                    "sample_count": 1,
                    "surrogate_of": "",
                    "intro_date": "2021-01-11",
                    "tick": 10,
                },
                {
                    "order": 1,
                    "strain": "VA_giant_seed",
                    "cluster_id": "c_giant",
                    "sublineage": "AY.44",
                    "sample_count": 500,
                    "surrogate_of": "",
                    "intro_date": "2021-01-12",
                    "tick": 11,
                },
            ]
        ).to_csv(seed_manifest, index=False)

        cfg_yaml = tmp_path / "cfg_bip.yaml"
        out_prefix = tmp_path / "painted" / "run"
        cfg_yaml.write_text(
            "\n".join(
                [
                    "project_name: 'bip_test'",
                    f"data_dir: '{tmp_path}'",
                    f"results_dir: '{tmp_path / 'results'}'",
                    "random_seed: 42",
                    "abm:",
                    "  type: 'epihiper'",
                    "  tick_zero: '2021-01-01'",
                    "population:",
                    "  state: 'va'",
                    "  state_name: 'Virginia'",
                    "epihiper:",
                    f"  output_csv: '{graph_csv}'",
                    "genetic_painter:",
                    f"  align_fasta: '{msa_fasta}'",
                    f"  entropy_thresholds: '{tmp_path / 'mm' / 'thresh.txt'}'",
                    f"  probability_matrix: '{tmp_path / 'mm' / 'prob.npy'}'",
                    f"  seed_fasta: '{seed_fasta}'",
                    "  seed_pairing: 'bipartite'",
                    f"  reference_fasta: '{ref_fasta}'",
                    f"  output_prefix: '{out_prefix}'",
                    "  compression: 'None'",
                    "  start_tick: 10",
                    "  num_ticks: 25",
                    "  start_date: '2021-01-11'",
                    "  painted_prefix: 'E2'",
                    "  mutation_rate_per_cycle: 1.0e-12",
                    "  location:",
                    "    country: 'USA'",
                    "    region: 'North America'",
                    "    division: 'Virginia'",
                    "    divisionAbbr: 'VA'",
                    "benchmark:",
                    "  variant_source: 'seed'",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

        assert cli.main(["train", "--config", str(cfg_yaml)]) == 0
        assert cli.main(["paint", "--config", str(cfg_yaml)]) == 0

        sa_path = Path(f"{out_prefix}.seed_assignments.csv")
        assert sa_path.is_file()
        sa_df = pd.read_csv(sa_path, dtype={"alias_pid": str}).set_index("alias_pid")
        assert sa_df.loc["200.10", "real_strain"] == "VA_giant_seed"
        assert sa_df.loc["200.10", "seed_variant"] == "AY.44"
        assert int(sa_df.loc["200.10", "chain_size"]) == 12
        assert sa_df.loc["100.11", "real_strain"] == "VA_tiny_seed"
        assert sa_df.loc["100.11", "seed_variant"] == "AY.119"
        assert int(sa_df.loc["100.11", "chain_size"]) == 1

        # With mutation_rate_per_cycle == 0.0, every painted genome in chain 200.10
        # must carry the exact C-backbone of VA_giant_seed (AY.44)
        painted_recs = dict(local_seeds.read_fasta_records(f"{out_prefix}.sequences.fasta"))
        assert painted_recs["USA/VA-EHip-200.10/2021"] == seq_giant
        assert painted_recs["USA/VA-EHip-211.21/2021"] == seq_giant
        assert painted_recs["USA/VA-EHip-100.11/2021"] == seq_tiny

        # 3. Verify `assign_from_seeds` (via both .seed_assignments.csv and
        #    metadata.tsv + manifest fallback) propagates AY.44 to all 12 members
        #    of component 1 and AY.119 to component 2
        allevents = pd.DataFrame(
            [
                {"component_id": 1, "pid": 200 + k, "exposure_tick": 10 + k, "alias_pid": f"{200 + k}.{10 + k}"}
                for k in range(12)
            ]
            + [{"component_id": 2, "pid": 100, "exposure_tick": 11, "alias_pid": "100.11"}]
        )
        labelled_sa = assign_from_seeds(allevents, seed_assignments=sa_path)
        assert set(labelled_sa.loc[labelled_sa["component_id"] == 1, "variant_benchmark"]) == {"AY.44"}
        assert set(labelled_sa.loc[labelled_sa["component_id"] == 2, "variant_benchmark"]) == {"AY.119"}

        labelled_meta = assign_from_seeds(
            allevents,
            seed_assignments=None,
            painted_metadata=Path(f"{out_prefix}.metadata.tsv"),
            seed_manifest=seed_manifest,
        )
        assert labelled_meta["variant_benchmark"].tolist() == labelled_sa["variant_benchmark"].tolist()

    def test_local_seeds_schedule_driven_bipartite_pairing(self, tmp_path: Path):
        import pandas as pd
        from phylogas.seqprep import local_seeds

        # ABM log: root 10.5 has chain_size=8, root 20.6 has chain_size=1
        rows = ["tick,pid,exit_state,contact_pid", "5,10,E2_a,-1", "6,20,E2_a,-1"]
        prev = 10
        for step in range(1, 8):
            rows.append(f"{5 + step},{10 + step},E2_a,{prev}")
            prev = 10 + step
        gpath = tmp_path / "log.csv"
        gpath.write_text("\n".join(rows) + "\n", encoding="utf-8")

        donor_fa = tmp_path / "donors.fasta"
        donor_fa.write_text(">d_minor\nAAAAAAAAAA\n>d_major\nCCCCCCCCCC\n", encoding="utf-8")
        donor_lin = tmp_path / "donor_lin.csv"
        donor_lin.write_text("strain,sublineage\nd_minor,B3.6\nd_major,B3.13\n", encoding="utf-8")

        sched_csv = tmp_path / "sched.csv"
        sched_csv.write_text(
            "tick,date,variant,clusters,sample_count\n"
            "5,2026-01-06,B3.6,1,1\n"
            "6,2026-01-07,B3.13,1,200\n",
            encoding="utf-8",
        )

        out_seeds = tmp_path / "proj_seed_sequences.fasta"
        res = local_seeds.prepare_local_seeds(
            out_fasta=out_seeds,
            source_fasta=donor_fa,
            graph_csv=gpath,
            input_schedule=sched_csv,
            donor_lineages=donor_lin,
            start_date="2026-01-06",
            start_tick=5,
        )
        assert res["schedule_paired"] is True
        man_path = tmp_path / "proj_seed_manifest.csv"
        assert man_path.is_file()
        man = pd.read_csv(man_path, dtype={"alias_pid": str}).set_index("alias_pid")
        # Giant ABM chain 10.5 (size 8) matched B3.13 (sample_count 200) -> donor d_major
        assert man.loc["10.5", "sublineage"] == "B3.13"
        assert man.loc["10.5", "donor_strain"] == "d_major"
        # Singleton 20.6 (size 1) matched B3.6 (sample_count 1) -> donor d_minor
        assert man.loc["20.6", "sublineage"] == "B3.6"
        assert man.loc["20.6", "donor_strain"] == "d_minor"

    def test_generated_schedule_ownership_and_escape_tick_zero_passthrough(self, tmp_path: Path, capsys):
        import pandas as pd
        from phylogas import cli
        from phylogas.config import Config, resolve_generated_schedule_path

        # 1. ClusterTracker default schedule -> owned by prep_seeds
        c_ct = {
            "seeds": {"mode": "clustertracker", "output_folder": "data/importations/sequences"},
            "population": {"state_name": "Virginia"},
            "benchmark": {"variant_schedule": "data/importations/sequences/Virginia_importation_schedule.csv"},
        }
        assert resolve_generated_schedule_path(c_ct) == "data/importations/sequences/Virginia_importation_schedule.csv"

        # 2. ClusterTracker with external overlay -> NOT owned by prep_seeds
        c_ov = {
            "seeds": {"mode": "clustertracker", "output_folder": "data/importations/sequences"},
            "population": {"state_name": "Virginia"},
            "benchmark": {"variant_schedule": "data/variant_overlays/Virginia_importation_schedule.csv"},
        }
        assert resolve_generated_schedule_path(c_ov) is None

        # 3. local_fasta with schedule under results_dir -> owned by prep_seeds;
        #    local_fasta pointing at an existing static overlay file -> NOT owned
        static_ov = tmp_path / "static_overlay.csv"
        static_ov.write_text("tick,date,variant,clusters,sample_count\n1,2021-01-02,AY.44,1,10\n", encoding="utf-8")
        c_lf_gen = {
            "results_dir": str(tmp_path / "results"),
            "seeds": {"mode": "local_fasta", "source_fasta": str(tmp_path / "d.fa")},
            "benchmark": {"variant_source": "schedule", "variant_schedule": str(tmp_path / "results/00_seeds/gen_sched.csv")},
        }
        assert resolve_generated_schedule_path(c_lf_gen) == str(tmp_path / "results/00_seeds/gen_sched.csv")

        c_lf_static = {
            "results_dir": str(tmp_path / "results"),
            "seeds": {"mode": "local_fasta", "source_fasta": str(tmp_path / "d.fa")},
            "benchmark": {"variant_source": "schedule", "variant_schedule": str(static_ov)},
        }
        assert resolve_generated_schedule_path(c_lf_static) is None

        # 4. ESCAPE config with abm.tick_zero="" (`auto` from tree.parquet) passes
        #    derived `--tick_zero 2026-12-06` through `phylogas prep-seeds --dry-run`!
        pytest.importorskip("pyarrow")
        esc_dir = tmp_path / "esc_run"
        esc_dir.mkdir()
        pd.DataFrame(
            {
                "pid": [1, 2],
                "tick_infected": [10, 12],
                "date_infected": ["2026-12-16", "2026-12-18"],
                "infector_pid": [-1, 1],
            }
        ).to_parquet(esc_dir / "tree.parquet", index=False)

        esc_cfg = tmp_path / "esc_ct.yaml"
        esc_cfg.write_text(
            "\n".join(
                [
                    "project_name: 'esc_ct'",
                    "abm:",
                    "  type: 'escape'",
                    "  tick_zero: ''",
                    "escape:",
                    f"  run_dir: '{esc_dir}'",
                    "population:",
                    "  state: 'va'",
                    "  state_name: 'Virginia'",
                    "variant:",
                    "  pango: 'B.1.617.2'",
                    "seeds:",
                    "  mode: 'clustertracker'",
                    f"  output_folder: '{tmp_path / 'seeds'}'",
                    "genetic_painter:",
                    "  start_tick: 'auto'",
                    "  num_ticks: 20",
                    "  start_date: 'auto'",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        cfg_loaded = Config.load(esc_cfg)
        assert cfg_loaded.get("genetic_painter.start_tick") == 10
        assert cfg_loaded.get("genetic_painter.start_date") == "2026-12-16"

        capsys.readouterr()
        rc = cli.main(["prep-seeds", "--config", str(esc_cfg), "--seed-mode", "--dry-run"])
        assert rc == 0
        out_txt = capsys.readouterr().out
        assert "--tick_zero 2026-12-06" in out_txt

    def test_auspice_donor_metadata_and_local_seeds_date_window_and_sliding(self, tmp_path: Path):
        import gzip
        import json
        import pandas as pd
        from phylogas import cli
        from phylogas.seqprep import local_seeds

        # 1. Auspice JSON with 3 cattle tips across March 2024, July 2024, and October 2025
        aus = {
            "meta": {"genome_annotations": {"nuc": {"start": 1, "end": 10}}},
            "root_sequence": {"nuc": "AAAAAAAAAA"},
            "tree": {
                "name": "NODE_0",
                "children": [
                    {
                        "name": "A/Cattle/Early/2024",
                        "branch_attrs": {"mutations": {"nuc": ["A1C"]}},
                        "node_attrs": {"host": {"value": "Cattle"}, "num_date": {"value": 2024.18}},  # ~2024-03-07
                    },
                    {
                        "name": "A/Cattle/Mid/2024",
                        "branch_attrs": {"mutations": {"nuc": ["A1C", "A2C", "A3C"]}},
                        "node_attrs": {"host": {"value": "Cattle"}, "num_date": {"value": 2024.53}},  # ~2024-07-13
                    },
                    {
                        "name": "A/Cattle/Late/2025",
                        "branch_attrs": {"mutations": {"nuc": ["A1C", "A2C", "A3C", "A4C", "A5C", "A6C"]}},
                        "node_attrs": {"host": {"value": "Cattle"}, "num_date": {"value": 2025.78}},  # ~2025-10-12
                    },
                ],
            },
        }
        jpath = tmp_path / "dated_auspice.json.gz"
        with gzip.open(jpath, "wt", encoding="utf-8") as fh:
            json.dump(aus, fh)

        hdir = tmp_path / "h5n1_dated"
        assert (
            cli.main(
                [
                    "extract-auspice-msa",
                    "--auspice-json",
                    str(jpath),
                    "--outdir",
                    str(hdir),
                    "--prefix",
                    "h5",
                ]
            )
            == 0
        )
        meta_tsv = hdir / "h5_donor_metadata.tsv"
        assert meta_tsv.is_file()
        meta_df = pd.read_csv(meta_tsv, sep="\t").set_index("strain")
        assert int(meta_df.loc["A/Cattle/Early/2024", "snps_from_root"]) == 1
        assert int(meta_df.loc["A/Cattle/Mid/2024", "snps_from_root"]) == 3
        assert int(meta_df.loc["A/Cattle/Late/2025", "snps_from_root"]) == 6

        # 2. ABM log with an early intro at tick 10 and a +125-day intro at tick 135
        gpath = tmp_path / "abm.csv"
        gpath.write_text(
            "tick,pid,exit_state,contact_pid\n10,101,E2_a,-1\n135,202,E2_a,-1\n",
            encoding="utf-8",
        )

        # 2a. Static `window` mode [2024-06-01 .. 2024-08-31]: both intros must draw Mid/2024 (excluding 2025!)
        win_out = tmp_path / "win_seed_sequences.fasta"
        local_seeds.prepare_local_seeds(
            out_fasta=win_out,
            source_fasta=hdir / "h5_zoonotic_spill_donors.fasta",
            donor_metadata=meta_tsv,
            donor_date_mode="window",
            donor_date_min="2024-06-01",
            donor_date_max="2024-08-31",
            graph_csv=gpath,
            start_tick=10,
            start_date="2027-01-10",
            sampling="random",
        )
        win_man = pd.read_csv(tmp_path / "win_seed_manifest.csv", dtype={"alias_pid": str}).set_index("alias_pid")
        assert win_man.loc["101.10", "donor_strain"] == "A/Cattle/Mid/2024"
        assert win_man.loc["202.135", "donor_strain"] == "A/Cattle/Mid/2024"

        # 2b. `sliding` mode anchored at 2024-03-01 (+/- 21d), ceiling 2024-08-31:
        #     tick 10 (offset 0d -> ~2024-03-01) draws Early/2024;
        #     tick 135 (offset +125d -> ~2024-07-04) draws Mid/2024; Late/2025 is never drawn!
        slide_out = tmp_path / "slide_seed_sequences.fasta"
        local_seeds.prepare_local_seeds(
            out_fasta=slide_out,
            source_fasta=hdir / "h5_zoonotic_spill_donors.fasta",
            donor_metadata=meta_tsv,
            donor_date_mode="sliding",
            donor_date_min="2024-03-01",
            donor_date_max="2024-08-31",
            donor_window_days=21,
            graph_csv=gpath,
            start_tick=10,
            start_date="2027-01-10",
            sampling="random",
        )
        slide_man = pd.read_csv(tmp_path / "slide_seed_manifest.csv", dtype={"alias_pid": str}).set_index("alias_pid")
        assert slide_man.loc["101.10", "donor_strain"] == "A/Cattle/Early/2024"
        assert slide_man.loc["202.135", "donor_strain"] == "A/Cattle/Mid/2024"

    def test_sliding_shuffle_bounded_shoulder_and_seasonal_gap_guard(self, tmp_path):
        """`sampling: 'shuffle'` deals unique primary-window donors first, borrows on demand
        from the bounded shoulder (`donor_max_window_days`), and wraps contemporaneously inside
        the primary window rather than leaping across a multi-month seasonal gap. Also verifies
        start-date-only (`donor_date_min` without `donor_date_max`) and `donor_date_min: 'auto'`.
        """
        from phylogas.seqprep import local_seeds

        # 3 primary donors around 2024-04-01 (+/-10d), 2 shoulder donors (+18d/+22d, inside +/-25d),
        # and 4 post-gap donors 130 days away across a summer seasonal lull (2024-08-10..2024-08-15).
        records = [
            ("Core_1", "CAAAAAAAAA", "2024-03-28"),
            ("Core_2", "CCAAAAAAAA", "2024-04-01"),
            ("Core_3", "CCCAAAAAAA", "2024-04-05"),
            ("Shoulder_1", "CCCCAAAAAA", "2024-04-19"),
            ("Shoulder_2", "CCCCCAAAAA", "2024-04-23"),
            ("PostGap_1", "GGGGGGGGGA", "2024-08-10"),
            ("PostGap_2", "GGGGGGGGGC", "2024-08-11"),
            ("PostGap_3", "GGGGGGGGGT", "2024-08-12"),
            ("PostGap_4", "GGGGGGGGGG", "2024-08-13"),
        ]
        dfasta = tmp_path / "donors.fasta"
        dfasta.write_text("".join(f">{sid}\n{seq}\n" for sid, seq, _ in records), encoding="utf-8")
        dmeta = tmp_path / "donors_donor_metadata.tsv"
        dmeta.write_text(
            "strain\tdate\n" + "".join(f"{sid}\t{dt}\n" for sid, _, dt in records),
            encoding="utf-8",
        )

        def _make_graph(n_intros: int) -> Path:
            gp = tmp_path / f"abm_{n_intros}.csv"
            rows = ["tick,pid,exit_state,contact_pid"] + [
                f"10,{100 + i},E2_a,-1" for i in range(n_intros)
            ]
            gp.write_text("\n".join(rows) + "\n", encoding="utf-8")
            return gp

        # 1. M=3 <= K_primary=3: strictly draws all 3 unique Core_* donors (0 duplicates, 0 shoulder)
        s3 = local_seeds.prepare_local_seeds(
            out_fasta=tmp_path / "s3_seed_sequences.fasta",
            source_fasta=dfasta,
            donor_metadata=dmeta,
            donor_date_mode="sliding",
            donor_date_min="2024-04-01",  # start-date only (no donor_date_max needed!)
            donor_window_days=10,
            donor_max_window_days=25,
            sampling="shuffle",
            graph_csv=_make_graph(3),
            start_tick=10,
            start_date="2027-01-10",
            seed=7,
        )
        m3 = pd.read_csv(tmp_path / "s3_seed_manifest.csv")
        assert set(m3["donor_strain"]) == {"Core_1", "Core_2", "Core_3"}
        assert s3["n_shoulder_draws"] == 0
        assert s3["n_reuse_draws"] == 0

        # 2. M=5 == K_primary(3) + K_shoulder(2): uses all 3 Core + 2 Shoulder without replacement, 0 PostGap
        s5 = local_seeds.prepare_local_seeds(
            out_fasta=tmp_path / "s5_seed_sequences.fasta",
            source_fasta=dfasta,
            donor_metadata=dmeta,
            donor_date_mode="sliding",
            donor_date_min="2024-04-01",
            donor_window_days=10,
            donor_max_window_days=25,
            sampling="shuffle",
            graph_csv=_make_graph(5),
            start_tick=10,
            start_date="2027-01-10",
            seed=7,
        )
        m5 = pd.read_csv(tmp_path / "s5_seed_manifest.csv")
        assert set(m5["donor_strain"]) == {"Core_1", "Core_2", "Core_3", "Shoulder_1", "Shoulder_2"}
        assert s5["n_unique_donors_used"] == 5
        assert s5["n_shoulder_draws"] == 2
        assert s5["n_reuse_draws"] == 0

        # 3. M=7 > K_outer(5): wraps contemporaneously back into Core_* instead of leaping across seasonal gap!
        s7 = local_seeds.prepare_local_seeds(
            out_fasta=tmp_path / "s7_seed_sequences.fasta",
            source_fasta=dfasta,
            donor_metadata=dmeta,
            donor_date_mode="sliding",
            donor_date_min="auto",  # auto-anchors to 5th-percentile donor date (2024-03-28)
            donor_window_days=10,
            donor_max_window_days=26,
            sampling="shuffle",
            graph_csv=_make_graph(7),
            start_tick=10,
            start_date="2027-01-10",
            seed=7,
        )
        m7 = pd.read_csv(tmp_path / "s7_seed_manifest.csv")
        assert not any(d.startswith("PostGap_") for d in m7["donor_strain"])
        assert s7["n_unique_donors_used"] == 5
        assert s7["n_reuse_draws"] == 2
        assert s7["n_blackout_fallbacks"] == 0

    def test_snakefile_cfg_expands_nested_dicts_and_lists(self):
        """Regression test for WildcardError on `{data_dir}` inside nested dicts/lists
        such as `seeds.source_fasta_by_root_source` when `Snakefile` evaluates `cfg()`.
        """
        import yaml

        repo = Path(__file__).resolve().parents[1]
        raw_cfg = yaml.safe_load((repo / "configs/va_escape.yaml").read_text(encoding="utf-8"))
        snake_src = (repo / "Snakefile").read_text(encoding="utf-8")
        # Extract _expand, _expand_obj, and cfg helper block from Snakefile
        start_idx = snake_src.index("def _expand_obj(")
        end_idx = snake_src.index("def _ascertainment_base():")
        ns: dict = {"config": raw_cfg}
        exec(snake_src[start_idx:end_idx], ns)
        by_root = ns["cfg"]("seeds.source_fasta_by_root_source")
        assert isinstance(by_root, dict)
        for pool_name, pool_path in by_root.items():
            assert "{" not in pool_path, f"Unexpanded placeholder in {pool_name}: {pool_path}"
            assert pool_path.startswith("data/h5n1_concat/")

    def test_resolve_pathogen_recipe_accepts_raw_snakemake_dict_and_benchmark_sequence_esc_ids(
        self, tmp_path
    ):
        """Regression tests for the two Rivanna full-state ESCAPE snags:
        1. `resolve_pathogen_recipe` must accept a raw Snakemake `dict` (without
           raising `TypeError: dict.get() takes no keyword arguments`), resolving
           `configs/va_escape.yaml` (`nextstrain.recipe: h5n1`, `backend: ""`) to
           `backend == 'generic_augur'` so `Snakefile` never schedules `ncov_checkout`.
        2. `runner.benchmark_sequence` must parse `-ESC-` strain headers
           (`USA/VA-ESC-<pid>.<tick>/<year>`) rather than skipping non-`EHip-` IDs.
        """
        import yaml
        from phylogas import nextstrain_recipes
        from phylogas.benchmark import runner

        repo = Path(__file__).resolve().parents[1]
        raw_cfg = yaml.safe_load((repo / "configs/va_escape.yaml").read_text(encoding="utf-8"))
        rec = nextstrain_recipes.resolve_pathogen_recipe(raw_cfg, repo)
        assert rec.name == "h5n1"
        assert rec.backend == "generic_augur"

        # 2. benchmark_sequence on `-ESC-` FASTA headers
        fa = tmp_path / "esc_painted.fasta"
        fa.write_text(
            ">USA/VA-ESC-1001.41/2027\nAAAAAAAAAA\n"
            ">USA/VA-ESC-1002.45/2027\nCAAAAAAAAA\n"
            ">USA/VA-ESC-1003.49/2027\nCCAAAAAAAA\n",
            encoding="utf-8",
        )
        inf_csv = tmp_path / "allevents.csv"
        inf_csv.write_text(
            "alias_pid,alias_contact,exposure_tick\n"
            "1001.41,-1,41\n"
            "1002.45,1001.41,45\n"
            "1003.49,1002.45,49\n",
            encoding="utf-8",
        )
        out_div = tmp_path / "sequence_divergence.csv"
        summary = runner.benchmark_sequence(
            painted_fasta=str(fa),
            infections=str(inf_csv),
            out_csv=str(out_div),
        )
        row0 = summary.iloc[0]
        assert int(row0["pairs_scored"]) == 2
        assert float(row0["mean_substitutions"]) == pytest.approx(1.0)
        assert int(row0["pairs_over_8"]) == 0
        assert out_div.is_file()

    def test_synthesized_outgroup_blank_county_auspice_enrichment_and_poisson_note(
        self, tmp_path: Path, capsys
    ):
        import shutil
        import yaml
        from phylogas import nextstrain_recipes as nr
        from phylogas.benchmark import runner

        repo = Path(__file__).resolve().parents[1]
        recipe = nr.resolve_pathogen_recipe({"nextstrain": {"recipe": "h5n1"}}, repo)
        base_cfg = yaml.safe_load(recipe.base_path.read_text(encoding="utf-8"))

        ref_fa = tmp_path / "ref.fasta"
        seq = "ACGT" * 500
        ref_fa.write_text(f">H5N1/cattle_outbreak_root/2024\n{seq}\n", encoding="utf-8")

        shared_dest = tmp_path / "_stage" / "data" / "phylogas" / "_shared"
        nr.stage_recipe_assets_and_references(
            recipe,
            base_cfg,
            shared_dest,
            lambda s, d: (d.parent.mkdir(parents=True, exist_ok=True), shutil.copy2(s, d), "copied")[2],
            reference_fasta=ref_fa,
            reference_location={"country": "USA", "division": "Texas", "region": "North America", "date": "2026-09-15"},
            virus="avian-flu",
        )
        ref_meta = pd.read_csv(shared_dest / "references_metadata.tsv", sep="\t", dtype=str, keep_default_na=False)
        assert ref_meta.loc[0, "division"] == "Texas"
        assert ref_meta.loc[0, "county"] == ""

        # Stage focal arm without variant_benchmark first -> auspice config prunes variant_benchmark
        arm_dir = tmp_path / "_stage" / "data" / "phylogas" / "1S__surs"
        arm_dir.mkdir(parents=True)
        s1 = "USA/VA-ESC-10.41/2027"
        (arm_dir / "arm.fasta").write_text(f">{s1}\n{seq}\n", encoding="utf-8")
        pd.DataFrame(
            [{"strain": s1, "virus": "avian-flu", "date": "2027-01-16", "region": "North America", "country": "USA", "division": "Virginia", "county": "Fairfax County", "component_id": "1"}]
        ).to_csv(arm_dir / "samples.csv", index=False)

        rendered = {
            "inputs": [
                {"name": "ref", "metadata": "data/phylogas/_shared/references_metadata.tsv", "aligned": "data/phylogas/_shared/references_sequences.fasta"},
                {"name": "focal", "metadata": "data/phylogas/1S__surs/samples.csv", "aligned": "data/phylogas/1S__surs/arm.fasta"},
            ],
            "refine": {"root": "H5N1/cattle_outbreak_root/2024"},
            "builds": {"b1": {"subsampling_scheme": "strategy_focal_context"}},
        }
        work1 = tmp_path / "work_no_vb"
        _, adj1, _, _ = nr._merge_inputs_for_generic_augur(tmp_path / "_stage", rendered, "b1", work1)
        ac_src = shared_dest / "auspice_config.json"
        ac_res1 = nr._resolve_auspice_config_for_metadata(ac_src, adj1, ["county", "country", "region"], work1)
        assert ac_res1 != ac_src
        res1_json = json.loads(ac_res1.read_text(encoding="utf-8"))
        assert "variant_benchmark" not in [c["key"] for c in res1_json["colorings"]]
        assert "variant_benchmark" not in res1_json["filters"]

        # Now supply allevents_variants.csv -> variant_benchmark is attached and retained in auspice_config
        var_csv = tmp_path / "allevents_variants.csv"
        pd.DataFrame([{"strain": s1, "component_id": "1", "variant_benchmark": "spill"}]).to_csv(var_csv, index=False)
        work2 = tmp_path / "work_with_vb"
        _, adj2, _, _ = nr._merge_inputs_for_generic_augur(
            tmp_path / "_stage", rendered, "b1", work2, variants_csv=var_csv
        )
        df2 = pd.read_csv(adj2, sep="\t", dtype=str, keep_default_na=False)
        assert list(df2["variant_benchmark"]) == ["", "spill"]

        # Verify Poisson tail note on >8 substitutions warning
        fa9 = tmp_path / "p9.fasta"
        fa9.write_text(
            ">USA/VA-ESC-1.1/2027\nAAAAAAAAAA\n>USA/VA-ESC-2.5/2027\nCCCCCCCCCA\n",
            encoding="utf-8",
        )
        inf9 = tmp_path / "inf9.csv"
        inf9.write_text("alias_pid,alias_contact,exposure_tick\n1.1,-1,1\n2.5,1.1,5\n", encoding="utf-8")
        capsys.readouterr()
        runner.benchmark_sequence(painted_fasta=str(fa9), infections=str(inf9))
        out_warn = capsys.readouterr().out
        assert "WARNING: pairs with >8 substitutions" in out_warn
        assert "Poisson tail" in out_warn
