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
        assert "--mutation_rate_per_cycle 2.5e-05" in out2 or "--mutation_rate_per_cycle 0.000025" in out2
