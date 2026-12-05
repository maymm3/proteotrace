"""Transparent group-comparison functions for ProteoTrace."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import t, ttest_ind


def benjamini_hochberg(p_values: pd.Series) -> pd.Series:
    """Return Benjamini-Hochberg adjusted p-values while preserving row order."""
    values = p_values.to_numpy(dtype=float)
    valid = np.isfinite(values)
    adjusted = np.full(values.shape, np.nan, dtype=float)
    if not valid.any():
        return pd.Series(adjusted, index=p_values.index, name="q_value")

    valid_values = values[valid]
    order = np.argsort(valid_values)
    ranked = valid_values[order]
    count = len(ranked)
    scaled = ranked * count / np.arange(1, count + 1)
    monotonic = np.minimum.accumulate(scaled[::-1])[::-1]
    restored = np.empty(count, dtype=float)
    restored[order] = np.clip(monotonic, 0, 1)
    adjusted[valid] = restored
    return pd.Series(adjusted, index=p_values.index, name="q_value")


def differential_by_response(proteins: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    """Run Welch tests with explicit handling of uninformative protein measurements.

    A protein is tested only when each response group has at least two finite
    observations and the pooled observations are not all identical. Otherwise
    inferential fields remain NaN and ``test_status`` records why no test ran.
    """
    merged = metadata[["sample_id", "response"]].merge(proteins, on="sample_id", validate="one_to_one")
    groups = merged["response"].dropna().unique().tolist()
    if len(groups) != 2:
        raise ValueError("response must contain exactly two groups for this demonstration")

    # Keep the sign of mean_difference stable when input rows are reordered.
    # For the demonstration labels, report responder minus non-responder;
    # arbitrary labels use a deterministic case-insensitive lexical order.
    normalized = {
        "".join(character for character in str(group).casefold() if character.isalnum()): group
        for group in groups
    }
    if set(normalized) == {"responder", "nonresponder"}:
        first, second = normalized["responder"], normalized["nonresponder"]
    else:
        first, second = sorted(groups, key=lambda group: (str(group).casefold(), str(group)))
    rows = []
    for protein in proteins.columns.drop("sample_id"):
        x = merged.loc[merged.response == first, protein].dropna()
        y = merged.loc[merged.response == second, protein].dropna()
        status = "tested"
        statistic = p_value = float("nan")
        ci95_lower = ci95_upper = float("nan")
        if len(x) < 2 or len(y) < 2:
            status = "insufficient_observations"
        elif x.nunique() == 1 and y.nunique() == 1:
            status = "constant_values"
        else:
            statistic, p_value = ttest_ind(x, y, equal_var=False)
            # Welch-Satterthwaite interval for the same responder-minus-
            # non-responder (or deterministic group_1-minus-group_2) contrast.
            variance_x = x.var(ddof=1) / len(x)
            variance_y = y.var(ddof=1) / len(y)
            standard_error = np.sqrt(variance_x + variance_y)
            degrees_freedom = (variance_x + variance_y) ** 2 / (
                variance_x**2 / (len(x) - 1) + variance_y**2 / (len(y) - 1)
            )
            margin = t.ppf(0.975, degrees_freedom) * standard_error
            difference = x.mean() - y.mean()
            ci95_lower = difference - margin
            ci95_upper = difference + margin
        rows.append({
            "protein": protein,
            "group_1": first,
            "group_2": second,
            "mean_group_1": x.mean(),
            "mean_group_2": y.mean(),
            "mean_difference": x.mean() - y.mean(),
            "ci95_lower": ci95_lower,
            "ci95_upper": ci95_upper,
            "p_value": p_value,
            "test_status": status,
            "n_group_1": len(x),
            "n_group_2": len(y),
        })
    result = pd.DataFrame(rows)
    result["q_value"] = benjamini_hochberg(result["p_value"])
    result["abs_mean_difference"] = result.mean_difference.abs()
    return result.sort_values(["q_value", "p_value", "abs_mean_difference"], ascending=[True, True, False]).reset_index(drop=True)
