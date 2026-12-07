"""Categorical variant/sublineage prevalence estimation and Horvitz-Thompson debiasing.

Spatial and demographic targeted sampling designs (such as ``LASSO50`` and
``GeoCap``) deliberately over-sample rural or under-ascertained strata
(:math:`\\pi_{W,g} > \\bar{\\pi}_W`) and down-weight high-volume urban cores
(:math:`\\pi_{W,g} < \\bar{\\pi}_W`) so that rare transmission chains and
cross-county bridges are captured early. Treating the resulting non-uniform
sequence pool as a simple random sample distorts raw unweighted variant shares.

Because every public-health laboratory observes its own reported case line list
counts :math:`N_{W,g}^{\\text{LL}}` alongside the number of specimens sequenced
in each stratum :math:`n_{W,g}` (including any background specimens drawn prior
to lineage typing), the exact post-stratified inclusion probability in window
:math:`W` and stratum :math:`g` is known operationally without any oracle inputs:

.. math::

    \\pi_{W,g} = \\frac{n_{W,g}}{N_{W,g}^{\\text{LL}}},
    \\qquad
    w_i^{\\text{LL}} = \\frac{1}{\\pi_{W,g(i)}} = \\frac{N_{W,g(i)}^{\\text{LL}}}{n_{W,g(i)}}.

The self-normalized Horvitz-Thompson (Hajek, 1971) prevalence estimator for
category :math:`v` is then:

.. math::

    \\hat{p}_{\\text{HT}}(v; W)
    = \\frac{\\sum_{i \\in S_W^*} w_i \\, \\mathbf{1}[v_i = v]}
           {\\sum_{i \\in S_W^*} w_i},

where :math:`S_W^*` denotes the non-background sequenced specimens in window
:math:`W`. Within every sampled stratum (:math:`n_{W,g} \\ge 1`), the weights sum
identically to the true frame caseload :math:`N_{W,g}^{\\text{LL}}`, eliminating
deliberate spatial/stratum over-sampling bias while requiring zero hidden ABM
information.
"""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from ._io import NO_CONTACT_TOKENS, resolve_stratum_columns

EVAL_PREVALENCE_RAW = "stride_variant_prevalence_error"
EVAL_PREVALENCE_HT_LINELIST = "stride_variant_prevalence_error_ht_linelist"
EVAL_PREVALENCE_HT_TRUE = "stride_variant_prevalence_error_ht_true"

DEFAULT_HT_STRATA: tuple[str, ...] = ("county",)
DEFAULT_DROP_LABELS: tuple[str, ...] = ("background",)


def stratum_key_series(df: pd.DataFrame, cols: Sequence[str]) -> pd.Series:
    """Build a canonical string stratum key series from one or more columns.

    Rows with missing or sentinel values on any stratum column receive ``""``
    so they can be handled cleanly without ``NaN`` key mismatches.
    """
    if not cols:
        return pd.Series("__all__", index=df.index, dtype="object")

    cleaned: list[pd.Series] = []
    valid_mask = pd.Series(True, index=df.index)
    for col in cols:
        s = df[col].astype(str).str.strip()
        # Normalize integral floats such as "51059.0" -> "51059"
        s = s.str.replace(r"\.0$", "", regex=True)
        bad = df[col].isna() | s.isin(NO_CONTACT_TOKENS)
        valid_mask &= ~bad
        cleaned.append(s)

    if len(cleaned) == 1:
        key = cleaned[0].where(valid_mask, "")
    else:
        key = cleaned[0]
        for part in cleaned[1:]:
            key = key + "||" + part
        key = key.where(valid_mask, "")
    return key


def build_weekly_stratum_counts(
    df: pd.DataFrame,
    stratum_cols: Sequence[str],
    n_weeks: int,
    wk_col: str = "_wk",
) -> list[pd.Series]:
    """Build per-week stratum caseload counts ``[week_0_series, ..., week_{n-1}_series]``.

    Computed in a single pass over ``df`` so scoring dozens of sampling arms
    against the same line list reuses one pre-aggregated histogram.
    """
    if n_weeks <= 0 or df.empty or wk_col not in df.columns:
        return [pd.Series(dtype=float) for _ in range(max(n_weeks, 0))]

    sub = df.loc[df[wk_col].between(0, n_weeks - 1)].copy()
    if sub.empty:
        return [pd.Series(dtype=float) for _ in range(n_weeks)]

    sub["_stratum_key"] = stratum_key_series(sub, stratum_cols)
    sub = sub.loc[sub["_stratum_key"] != ""]
    grouped = {
        int(w): grp["_stratum_key"].value_counts().astype(float)
        for w, grp in sub.groupby(wk_col)
    }
    return [grouped.get(w, pd.Series(dtype=float)) for w in range(n_weeks)]


def sum_stratum_window(hist: Sequence[pd.Series], lo: int, hi: int) -> pd.Series:
    """Sum weekly stratum count Series across inclusive calendar weeks ``[lo, hi]``."""
    out = pd.Series(dtype=float)
    if not hist:
        return out
    lo_c = max(0, int(lo))
    hi_c = min(int(hi), len(hist) - 1)
    for w in range(lo_c, hi_c + 1):
        if not hist[w].empty:
            out = out.add(hist[w], fill_value=0.0)
    return out


def attach_missing_stratum_columns(
    sample_df: pd.DataFrame,
    reference_df: pd.DataFrame | None,
    stratum_cols: Sequence[str],
    id_candidates: Sequence[str] = ("alias_pid", "sim_pid", "pid"),
) -> pd.DataFrame:
    """Ensure ``sample_df`` carries ``stratum_cols`` by mapping from ``reference_df`` on ID if needed."""
    missing = [c for c in stratum_cols if c not in sample_df.columns]
    if not missing or reference_df is None:
        return sample_df

    avail_in_ref = [c for c in missing if c in reference_df.columns]
    if not avail_in_ref:
        return sample_df

    join_col = next(
        (c for c in id_candidates if c in sample_df.columns and c in reference_df.columns),
        None,
    )
    if join_col is None:
        return sample_df

    out = sample_df.copy()
    ref_dedup = (
        reference_df[[join_col, *avail_in_ref]]
        .assign(**{join_col: reference_df[join_col].astype(str)})
        .drop_duplicates(join_col)
        .set_index(join_col)
    )
    s_ids = out[join_col].astype(str)
    for col in avail_in_ref:
        out[col] = s_ids.map(ref_dedup[col])
    return out


def unweighted_prevalence(
    sample_df: pd.DataFrame,
    variant_col: str,
    drop_labels: Iterable[str] = DEFAULT_DROP_LABELS,
) -> pd.Series:
    """Raw unweighted variant proportion vector over non-dropped categories."""
    if sample_df.empty or variant_col not in sample_df.columns:
        return pd.Series(dtype=float)
    drop_set = list(drop_labels)
    counts = sample_df[variant_col].dropna().value_counts().drop(drop_set, errors="ignore").astype(float)
    tot = float(counts.sum())
    return counts / tot if tot > 0.0 else counts


def horvitz_thompson_prevalence(
    sample_df: pd.DataFrame,
    frame_counts: pd.Series,
    stratum_cols: Sequence[str],
    variant_col: str,
    drop_labels: Iterable[str] = DEFAULT_DROP_LABELS,
    max_weight: float | None = None,
) -> tuple[pd.Series, dict]:
    """Self-normalized Horvitz-Thompson (Hajek) variant prevalence estimator.

    Parameters
    ----------
    sample_df : pd.DataFrame
        Sequenced specimens in the evaluation window :math:`W` (before dropping
        ``drop_labels``, so stratum inclusion denominators :math:`n_{W,g}` reflect
        all specimens sequenced in stratum :math:`g`).
    frame_counts : pd.Series
        Stratum caseloads :math:`N_{W,g}` in the sampling frame (e.g., reported
        line list cases per county over window :math:`W`), indexed by canonical
        stratum key from :func:`stratum_key_series`.
    stratum_cols : Sequence[str]
        Columns defining stratum :math:`g` (default ``("county",)``).
    variant_col : str
        Column holding categorical variant / lineage / spillover labels.
    drop_labels : Iterable[str]
        Labels excluded from the target prevalence distribution (default
        ``("background",)``), matching ``stride_variant_prevalence_error``.
    max_weight : float | None
        Optional upper cap on raw inverse-propensity weights :math:`N_{W,g}/n_{W,g}`
        for extreme-weight sensitivity checks. ``None`` (default) applies exact
        post-stratified Horvitz-Thompson weights.

    Returns
    -------
    p_hat : pd.Series
        Estimated prevalence proportions summing to ``1.0`` (or empty if no
        non-dropped specimens exist in ``sample_df``).
    diag : dict
        Diagnostic summary including ``n_samples_total``, ``n_samples_scored``,
        ``n_strata_sampled``, ``n_strata_frame``, ``frame_caseload_coverage``,
        ``kish_n_eff``, ``design_effect``, ``max_weight``, and ``n_fallback_rows``.
    """
    empty_diag = {
        "n_samples_total": int(len(sample_df)),
        "n_samples_scored": 0,
        "n_strata_sampled": 0,
        "n_strata_frame": int((frame_counts > 0).sum()) if len(frame_counts) else 0,
        "frame_caseload_coverage": 0.0,
        "kish_n_eff": 0.0,
        "design_effect": float("nan"),
        "max_weight": 0.0,
        "n_fallback_rows": 0,
    }
    if sample_df.empty or variant_col not in sample_df.columns:
        return pd.Series(dtype=float), empty_diag

    s_keys = stratum_key_series(sample_df, stratum_cols)
    valid_key_mask = s_keys != ""
    # Denominator n_{W,g} counts ALL sequenced specimens in stratum g (including background)
    n_wg = s_keys.loc[valid_key_mask].value_counts().astype(float)

    # Map N_{W,g} / n_{W,g} onto each row; if a sample's stratum is missing or absent
    # from frame_counts (e.g., incomplete metadata), fall back to self-representing weight 1.0.
    frame_lookup = frame_counts.astype(float) if len(frame_counts) else pd.Series(dtype=float)
    N_for_row = s_keys.map(frame_lookup)
    n_for_row = s_keys.map(n_wg)

    matched_mask = valid_key_mask & N_for_row.notna() & (N_for_row > 0.0) & n_for_row.notna() & (n_for_row > 0.0)
    weights = pd.Series(1.0, index=sample_df.index, dtype=float)
    weights.loc[matched_mask] = (N_for_row.loc[matched_mask] / n_for_row.loc[matched_mask]).astype(float)

    if max_weight is not None and max_weight > 0.0:
        weights = weights.clip(upper=float(max_weight))

    # Coverage of the total frame caseload represented by strata with n_{W,g} >= 1
    tot_frame = float(frame_lookup[frame_lookup > 0.0].sum()) if len(frame_lookup) else 0.0
    sampled_strata = set(n_wg.index) & set(frame_lookup[frame_lookup > 0.0].index)
    covered_frame = float(frame_lookup.loc[list(sampled_strata)].sum()) if sampled_strata else 0.0
    frame_cov = covered_frame / tot_frame if tot_frame > 0.0 else 0.0

    # Restrict numerator/denominator to non-dropped variant labels
    drop_set = set(drop_labels)
    v_series = sample_df[variant_col]
    keep_mask = v_series.notna() & (~v_series.astype(str).isin(drop_set))
    scored_v = v_series.loc[keep_mask]
    scored_w = weights.loc[keep_mask]

    if scored_v.empty or float(scored_w.sum()) <= 0.0:
        diag = dict(empty_diag)
        diag.update(
            n_strata_sampled=len(n_wg),
            frame_caseload_coverage=frame_cov,
            n_fallback_rows=int((~matched_mask).sum()),
        )
        return pd.Series(dtype=float), diag

    w_arr = scored_w.to_numpy(dtype=float)
    w_sum = float(w_arr.sum())
    w_sq_sum = float(np.dot(w_arr, w_arr))
    kish_neff = (w_sum * w_sum / w_sq_sum) if w_sq_sum > 0.0 else 0.0
    n_scored = len(w_arr)
    deff = (n_scored / kish_neff) if kish_neff > 0.0 else float("nan")

    weighted_counts = scored_w.groupby(scored_v).sum().astype(float)
    p_hat = weighted_counts / w_sum

    diag = {
        "n_samples_total": int(len(sample_df)),
        "n_samples_scored": int(n_scored),
        "n_strata_sampled": int(len(n_wg)),
        "n_strata_frame": int((frame_lookup > 0.0).sum()),
        "frame_caseload_coverage": float(frame_cov),
        "kish_n_eff": float(kish_neff),
        "design_effect": float(deff),
        "max_weight": float(w_arr.max()),
        "n_fallback_rows": int((~matched_mask & keep_mask).sum()),
    }
    return p_hat, diag


def l1_prevalence_error(
    p_hat: pd.Series,
    p_true: pd.Series,
    drop_labels: Iterable[str] = DEFAULT_DROP_LABELS,
) -> float:
    """Compute :math:`L_1` prevalence error :math:`\\sum_v |\\hat{p}(v) - p_{\\text{true}}(v)|`.

    Matches ``truth_runner.py``'s ``stride_variant_prevalence_error`` convention
    (range ``[0, 2]``, equal to twice the total-variation distance).
    """
    drop_list = list(drop_labels)
    ph = p_hat.drop(drop_list, errors="ignore").astype(float)
    pt = p_true.drop(drop_list, errors="ignore").astype(float)
    ph = ph / ph.sum() if ph.sum() > 0.0 else ph
    pt = pt / pt.sum() if pt.sum() > 0.0 else pt
    idx = sorted(set(ph.index) | set(pt.index))
    if not idx:
        return 0.0
    return float((ph.reindex(idx, fill_value=0.0) - pt.reindex(idx, fill_value=0.0)).abs().sum())


def resolve_ht_strata(
    requested_strata: Sequence[str] | None,
    frame_df: pd.DataFrame | None,
    sample_df: pd.DataFrame | None = None,
) -> list[str]:
    """Resolve requested Horvitz-Thompson stratum columns against ``frame_df``."""
    if frame_df is None or frame_df.empty:
        return []
    req = list(requested_strata) if requested_strata else list(DEFAULT_HT_STRATA)
    resolved = resolve_stratum_columns(req, list(frame_df.columns))
    if resolved:
        return resolved
    # If sample_df is passed and shares a known geographic column with frame_df, try county fallback
    if req != list(DEFAULT_HT_STRATA):
        return resolve_stratum_columns(DEFAULT_HT_STRATA, list(frame_df.columns))
    return []
