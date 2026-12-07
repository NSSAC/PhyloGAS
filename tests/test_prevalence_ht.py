"""Unit and integration tests for Horvitz-Thompson (Hajek) prevalence debiasing
and the packaged homophily/mechanism benchmark module.
"""

from __future__ import annotations

import pandas as pd
import pytest

from phylogas.benchmark import mechanism as M
from phylogas.benchmark import prevalence as P
from phylogas.benchmark import truth_runner as R


class TestHorvitzThompsonPrevalence:
    def test_exact_bias_recovery_under_geocap_rural_oversampling(self):
        """When Metro has 900 cases (90% AY.44, 10% AY.103) capped at 30 sequences
        and Rural has 100 cases (10% AY.44, 90% AY.103) oversampled at 70 sequences:
          - True frame prevalence is 82% AY.44 / 18% AY.103
          - Raw unweighted sample prevalence is 34% AY.44 / 66% AY.103 (L1 = 0.96)
          - Operational Line-List Horvitz-Thompson recovers 82% / 18% exactly (L1 = 0.0)
        """
        p_true = pd.Series({"AY.44": 820.0, "AY.103": 180.0})
        frame_counts = pd.Series({"Metro": 900.0, "Rural": 100.0})

        samples = pd.DataFrame(
            [
                *([{"county": "Metro", "variant_benchmark": "AY.44"}] * 27),
                *([{"county": "Metro", "variant_benchmark": "AY.103"}] * 3),
                *([{"county": "Rural", "variant_benchmark": "AY.44"}] * 7),
                *([{"county": "Rural", "variant_benchmark": "AY.103"}] * 63),
            ]
        )

        p_raw = P.unweighted_prevalence(samples, "variant_benchmark")
        err_raw = P.l1_prevalence_error(p_raw, p_true)
        assert err_raw == pytest.approx(0.96, abs=1e-12)

        p_ht, diag = P.horvitz_thompson_prevalence(
            samples, frame_counts, ["county"], "variant_benchmark"
        )
        err_ht = P.l1_prevalence_error(p_ht, p_true)
        assert p_ht["AY.44"] == pytest.approx(0.82, abs=1e-12)
        assert p_ht["AY.103"] == pytest.approx(0.18, abs=1e-12)
        assert err_ht == pytest.approx(0.0, abs=1e-12)
        assert diag["frame_caseload_coverage"] == pytest.approx(1.0)
        assert diag["n_samples_scored"] == 100
        assert diag["max_weight"] == pytest.approx(30.0)
        assert diag["design_effect"] > 1.0

    def test_background_specimens_included_in_inclusion_denominator(self):
        """Strata with different `background` shares require n_{W,g} to count all
        sequenced specimens prior to dropping `background` so 1/pi_{W,g} = N_{W,g}/n_{W,g}
        stays unbiased for each non-background lineage count N_{W,g}(v).
        """
        # Metro: N = 1000 total cases (500 background, 500 AY.44); 100 sequenced (50 bg, 50 AY.44) -> pi = 0.10, w = 10
        # Rural: N = 200 total cases (0 background, 200 AY.103); 100 sequenced (0 bg, 100 AY.103) -> pi = 0.50, w = 2
        # True non-background counts: 500 AY.44 vs 200 AY.103 -> 5/7 vs 2/7.
        p_true = pd.Series({"AY.44": 500.0, "AY.103": 200.0})
        frame_counts = pd.Series({"Metro": 1000.0, "Rural": 200.0})
        samples = pd.DataFrame(
            [
                *([{"county": "Metro", "variant_benchmark": "background"}] * 50),
                *([{"county": "Metro", "variant_benchmark": "AY.44"}] * 50),
                *([{"county": "Rural", "variant_benchmark": "AY.103"}] * 100),
            ]
        )

        p_ht, diag = P.horvitz_thompson_prevalence(
            samples, frame_counts, ["county"], "variant_benchmark"
        )
        assert p_ht["AY.44"] == pytest.approx(500.0 / 700.0, abs=1e-12)
        assert p_ht["AY.103"] == pytest.approx(200.0 / 700.0, abs=1e-12)
        assert P.l1_prevalence_error(p_ht, p_true) == pytest.approx(0.0, abs=1e-12)
        assert diag["n_samples_total"] == 200
        assert diag["n_samples_scored"] == 150

    def test_escape_labels_fips_normalization_and_missing_stratum_join(self):
        """Supports ESCAPE `spill | conf` labels, integral-float FIPS strings, and
        joining missing stratum columns from the line list by `alias_pid`.
        """
        ll = pd.DataFrame(
            {
                "alias_pid": [f"p{i}.10" for i in range(100)],
                "county_fips": (["51059"] * 80) + (["51195"] * 20),
            }
        )
        # Samples carry integral-float strings or omit county_fips entirely
        sampled_ids = [f"p{i}.10" for i in range(10)] + [f"p{i}.10" for i in range(80, 90)]
        samples = pd.DataFrame(
            {
                "alias_pid": sampled_ids,
                "variant_benchmark": (["conf"] * 10) + (["spill"] * 10),
            }
        )

        cols = P.resolve_ht_strata(["county"], ll)
        assert cols == ["county_fips"]

        enriched = P.attach_missing_stratum_columns(samples, ll, cols)
        assert "county_fips" in enriched.columns
        # Also confirm integral float formatting ("51059.0") normalizes cleanly
        enriched["county_fips"] = enriched["county_fips"].astype(str) + ".0"

        frame_counts = P.stratum_key_series(ll, cols).value_counts().astype(float)
        p_ht, _ = P.horvitz_thompson_prevalence(enriched, frame_counts, cols, "variant_benchmark")
        assert p_ht["conf"] == pytest.approx(0.80, abs=1e-12)
        assert p_ht["spill"] == pytest.approx(0.20, abs=1e-12)


class TestTruthRunnerHorvitzThompsonIntegration:
    def test_score_samples_emits_ht_linelist_by_default_and_honors_toggle(self, tmp_path):
        """End-to-end check on `truth_runner.score_samples`:
          1. Raw `stride_variant_prevalence_error` stays bit-for-bit identical whether
             `ht_prevalence` is True or False.
          2. `stride_variant_prevalence_error_ht_linelist` debiases a spatially capped
             sampler (`1S__geocap`) down to near-zero prevalence error.
          3. `ht_oracle=True` additionally debiases upstream ascertainment differences
             between true infections and the reported line list.
        """
        # Two weeks of infections (week 0 = 2021-03-29..04-04, week 1 = 2021-04-05..04-11; start = 2021-04-05)
        inf_rows = []
        ll_rows = []
        surs_rows = []
        geocap_rows = []
        pid = 1

        for wk_idx, date_str in ((0, "2021-03-31"), (1, "2021-04-07")):
            # Metro: 400 true infections (100% v_metro), 50% ascertained -> 200 line-list cases
            # SURS takes 40 (20% of LL), GeoCap caps Metro at 10 (5% of LL)
            for k in range(400):
                row = {
                    "alias_pid": f"{pid}.{wk_idx * 7 + 2}",
                    "alias_contact": "-1",
                    "sim_pid": str(pid),
                    "date": date_str,
                    "county": "Fairfax",
                    "age_group": "18-49",
                    "component_id": 1,
                    "variant_benchmark": "v_metro",
                }
                inf_rows.append(row)
                if k < 200:
                    ll_rows.append(row)
                if k < 40:
                    surs_rows.append(row)
                if k < 10:
                    geocap_rows.append(row)
                pid += 1

            # Rural: 100 true infections (100% v_rural), 50% ascertained -> 50 line-list cases
            # SURS takes 10 (20% of LL), GeoCap oversamples Rural at 40 (80% of LL)
            for k in range(100):
                row = {
                    "alias_pid": f"{pid}.{wk_idx * 7 + 2}",
                    "alias_contact": "-1",
                    "sim_pid": str(pid),
                    "date": date_str,
                    "county": "Wise",
                    "age_group": "65+",
                    "component_id": 2,
                    "variant_benchmark": "v_rural",
                }
                inf_rows.append(row)
                if k < 50:
                    ll_rows.append(row)
                if k < 10:
                    surs_rows.append(row)
                if k < 40:
                    geocap_rows.append(row)
                pid += 1

        inf_path = tmp_path / "allevents.csv"
        ll_path = tmp_path / "linelist.csv"
        surs_path = tmp_path / "1S__surs_samples.csv"
        geocap_path = tmp_path / "1S__geocap_samples.csv"

        pd.DataFrame(inf_rows).to_csv(inf_path, index=False)
        pd.DataFrame(ll_rows).to_csv(ll_path, index=False)
        pd.DataFrame(surs_rows).to_csv(surs_path, index=False)
        pd.DataFrame(geocap_rows).to_csv(geocap_path, index=False)

        df_on = R.score_samples(
            samples_globs=[str(tmp_path / "*_samples.csv")],
            infections=str(inf_path),
            linelist=str(ll_path),
            start_date="2021-04-05",
            min_pool=10,
            ht_prevalence=True,
            ht_oracle=True,
        )
        df_off = R.score_samples(
            samples_globs=[str(tmp_path / "*_samples.csv")],
            infections=str(inf_path),
            linelist=str(ll_path),
            start_date="2021-04-05",
            min_pool=10,
            ht_prevalence=False,
        )

        assert P.EVAL_PREVALENCE_HT_LINELIST in set(df_on["eval_type"])
        assert P.EVAL_PREVALENCE_HT_TRUE in set(df_on["eval_type"])
        assert P.EVAL_PREVALENCE_HT_LINELIST not in set(df_off["eval_type"])

        # Unweighted metric is bit-for-bit unchanged
        raw_on = df_on.loc[df_on["eval_type"] == P.EVAL_PREVALENCE_RAW].set_index("algorithm")["auc"]
        raw_off = df_off.loc[df_off["eval_type"] == P.EVAL_PREVALENCE_RAW].set_index("algorithm")["auc"]
        assert raw_on["1S__surs"] == pytest.approx(raw_off["1S__surs"], abs=1e-15)
        assert raw_on["1S__geocap"] == pytest.approx(raw_off["1S__geocap"], abs=1e-15)

        # Raw GeoCap has huge L1 error (true = 80/20, raw GeoCap = 20/80 -> L1 = 1.20),
        # whereas operational HT-LineList eliminates it completely (L1 = 0.00)!
        ht_ll = df_on.loc[df_on["eval_type"] == P.EVAL_PREVALENCE_HT_LINELIST].set_index("algorithm")["auc"]
        assert raw_on["1S__geocap"] == pytest.approx(1.20, abs=1e-12)
        assert ht_ll["1S__geocap"] == pytest.approx(0.0, abs=1e-12)
        assert ht_ll["1S__surs"] == pytest.approx(0.0, abs=1e-12)


def test_mechanism_package_and_script_wrapper_smoke(tmp_path):
    """Verify `phylogas.benchmark.mechanism.run_mechanism_analysis` runs cleanly on a mini graph."""
    inf = pd.DataFrame(
        {
            "alias_pid": ["1.1", "2.3", "3.5", "4.7", "5.9", "6.11"],
            "alias_contact": ["-1", "1.1", "2.3", "-1", "4.7", "5.9"],
            "county": ["Fairfax VA", "Fairfax VA", "Albemarle VA", "Wise VA", "Wise VA", "Albemarle VA"],
            "rucc_code": [1, 1, 3, 7, 7, 3],
            "age_group": ["18-49", "18-49", "65+", "65+", "50-64", "18-49"],
            "smh_race": ["White", "White", "Black", "White", "White", "Asian"],
            "sex": ["F", "M", "F", "M", "F", "M"],
            "component_id": [1, 1, 1, 2, 2, 2],
            "date": ["2021-07-01", "2021-07-03", "2021-07-05", "2021-07-07", "2021-07-09", "2021-07-11"],
        }
    )
    inf_csv = tmp_path / "inf.csv"
    samp_csv = tmp_path / "1S__surs_samples.csv"
    inf.to_csv(inf_csv, index=False)
    inf.iloc[[0, 2, 3, 5]].to_csv(samp_csv, index=False)

    res = M.run_mechanism_analysis(
        infections_path=inf_csv,
        outdir=tmp_path / "mech_out",
        state_label="va_mini",
        sample_specs=[str(samp_csv)],
    )
    assert (tmp_path / "mech_out" / "va_mini_hop_homophily_decay.csv").is_file()
    assert (tmp_path / "mech_out" / "va_mini_strategy_mechanism_summary.csv").is_file()
    assert res["strategy_summary_csv"] is not None
