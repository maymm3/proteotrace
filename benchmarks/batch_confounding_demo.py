"""Deterministic synthetic example of response--batch confounding.

This benchmark demonstrates a limitation of ProteoTrace's unadjusted Welch
contrast. It does not estimate or correct batch effects and does not model
real clinical data.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from src.qc import batch_response_overlap
from src.statistics import differential_by_response


SEED = 1729
N_PER_CELL = 40
RESPONSE_EFFECT = 0.8
BATCH_EFFECT = 1.5


def make_synthetic_design(design: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return proteins and metadata for a balanced or confounded design.

    Both designs contain 160 samples. In the balanced design, each response
    group is represented equally in both batches. In the confounded design,
    response and batch are perfectly aligned, so their effects cannot be
    separated by the current two-group analysis.
    """
    if design not in {"balanced", "confounded"}:
        raise ValueError("design must be 'balanced' or 'confounded'")

    rng = np.random.default_rng(SEED)
    if design == "balanced":
        cells = [
            (response, batch, N_PER_CELL)
            for response in ("non_responder", "responder")
            for batch in ("batch_A", "batch_B")
        ]
    else:
        cells = [
            ("non_responder", "batch_A", 2 * N_PER_CELL),
            ("responder", "batch_B", 2 * N_PER_CELL),
        ]

    metadata_rows: list[dict[str, str]] = []
    abundance_rows: list[dict[str, float | str]] = []
    sample_number = 0
    for response, batch, count in cells:
        response_indicator = float(response == "responder")
        batch_indicator = float(batch == "batch_B")
        for _ in range(count):
            sample_number += 1
            sample_id = f"S{sample_number:03d}"
            metadata_rows.append({
                "sample_id": sample_id,
                "response": response,
                "batch": batch,
            })
            abundance_rows.append({
                "sample_id": sample_id,
                "response_signal": RESPONSE_EFFECT * response_indicator
                + rng.normal(0, 1),
                "batch_only_signal": BATCH_EFFECT * batch_indicator
                + rng.normal(0, 1),
                "noise_only": rng.normal(0, 1),
            })

    return pd.DataFrame(abundance_rows), pd.DataFrame(metadata_rows)


def run_benchmark() -> dict[str, object]:
    """Summarize the unadjusted contrast and overlap diagnostic by design."""
    summaries: dict[str, object] = {}
    for design in ("balanced", "confounded"):
        proteins, metadata = make_synthetic_design(design)
        overlap = batch_response_overlap(metadata)
        results = differential_by_response(proteins, metadata).set_index("protein")
        summaries[design] = {
            "batch_design_status": sorted(overlap["design_status"].unique().tolist()),
            "mean_differences": {
                protein: float(results.loc[protein, "mean_difference"])
                for protein in ("response_signal", "batch_only_signal", "noise_only")
            },
            "p_values": {
                protein: float(results.loc[protein, "p_value"])
                for protein in ("response_signal", "batch_only_signal", "noise_only")
            },
        }
    return {
        "data_status": "fully synthetic; no patient or biological measurements",
        "seed": SEED,
        "samples_per_design": 4 * N_PER_CELL,
        "simulated_response_effect": RESPONSE_EFFECT,
        "simulated_batch_effect": BATCH_EFFECT,
        "analysis": "unadjusted two-group Welch tests; no batch correction",
        "designs": summaries,
        "interpretation": (
            "A response contrast is not separable from batch when the two are "
            "perfectly confounded. The overlap diagnostic flags this design; "
            "the unadjusted p-value is not evidence of a batch-independent response."
        ),
    }


if __name__ == "__main__":
    print(json.dumps(run_benchmark(), indent=2, sort_keys=True))
