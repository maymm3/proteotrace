"""Deterministic quality-control utilities for ProteoTrace."""

from __future__ import annotations

import numpy as np
import pandas as pd


def validate_inputs(proteins: pd.DataFrame, metadata: pd.DataFrame) -> list[str]:
    """Return schema and integrity findings for the demonstration pipeline.

    Missing protein measurements are allowed, but identifiers and the two
    metadata fields required by downstream analyses must be complete. Protein
    abundance columns must contain numeric, finite values or missing values.
    """
    findings: list[str] = []
    for name, frame in (("protein matrix", proteins), ("metadata", metadata)):
        if "sample_id" not in frame.columns:
            findings.append(f"{name} is missing required column: sample_id")
        else:
            if frame["sample_id"].isna().any() or frame["sample_id"].astype("string").str.strip().eq("").any():
                findings.append(f"{name} contains missing or blank sample_id values")
            if frame["sample_id"].duplicated().any():
                findings.append(f"{name} contains duplicated sample_id values")

    required_metadata = {"response", "batch"}
    missing_metadata = sorted(required_metadata - set(metadata.columns))
    if missing_metadata:
        findings.append("metadata is missing required column(s): " + ", ".join(missing_metadata))
    for column in sorted(required_metadata & set(metadata.columns)):
        if metadata[column].isna().any():
            findings.append(f"metadata contains missing values in required column: {column}")
    if "response" in metadata.columns and not metadata["response"].isna().any():
        if metadata["response"].nunique() != 2:
            findings.append("metadata response must contain exactly two groups for this demonstration")

    protein_columns = proteins.columns.drop("sample_id", errors="ignore")
    if len(protein_columns) == 0:
        findings.append("protein matrix must contain at least one protein-abundance column")
    for column in protein_columns:
        values = proteins[column]
        numeric = pd.to_numeric(values, errors="coerce")
        invalid = values.notna() & numeric.isna()
        if invalid.any():
            findings.append(f"protein matrix column {column} contains non-numeric values")
        if numeric.notna().any() and not np.isfinite(numeric.dropna().to_numpy(dtype=float)).all():
            findings.append(f"protein matrix column {column} contains infinite values")

    if "sample_id" in proteins and "sample_id" in metadata:
        unmatched = set(proteins.sample_id).symmetric_difference(metadata.sample_id)
        if unmatched:
            findings.append(f"sample identifiers differ between files: {len(unmatched)} unmatched")
    return findings


def missingness_by_sample(proteins: pd.DataFrame) -> pd.DataFrame:
    values = proteins.drop(columns="sample_id")
    return pd.DataFrame({
        "sample_id": proteins.sample_id,
        "missing_fraction": values.isna().mean(axis=1),
    })


def outlier_samples(proteins: pd.DataFrame, z_threshold: float = 3.0) -> pd.DataFrame:
    """Flag samples with extreme mean abundance, using a documented robust rule."""
    values = proteins.drop(columns="sample_id")
    sample_means = values.mean(axis=1)
    center = sample_means.median()
    mad = (sample_means - center).abs().median()
    robust_z = pd.Series(0.0, index=sample_means.index) if mad == 0 else 0.6745 * (sample_means - center) / mad
    return pd.DataFrame({
        "sample_id": proteins.sample_id,
        "mean_abundance": sample_means,
        "robust_z": robust_z,
        "is_outlier": robust_z.abs() > z_threshold,
    })


def batch_response_table(metadata: pd.DataFrame) -> pd.DataFrame:
    if not {"batch", "response"}.issubset(metadata.columns):
        raise ValueError("metadata must contain batch and response columns")
    return pd.crosstab(metadata["batch"], metadata["response"])


def batch_response_overlap(metadata: pd.DataFrame) -> pd.DataFrame:
    """Summarize response representation within batches as a design diagnostic.

    This flags batches missing a response group; it does not adjust for batch
    effects or establish that an outcome contrast is unbiased.
    """
    table = batch_response_table(metadata)
    rows = []
    for batch, counts in table.iterrows():
        represented = counts[counts > 0].index.tolist()
        rows.append({
            "batch": batch,
            "n_samples": int(counts.sum()),
            "response_groups_present": ";".join(map(str, represented)),
            "n_response_groups_present": len(represented),
            "design_status": (
                "response_overlap_present"
                if len(represented) == table.shape[1]
                else "missing_response_group"
            ),
        })
    return pd.DataFrame(rows, columns=[
        "batch", "n_samples", "response_groups_present",
        "n_response_groups_present", "design_status",
    ])
