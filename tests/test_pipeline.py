import hashlib
from pathlib import Path

import pandas as pd

from src.qc import batch_response_overlap, validate_inputs
from src.report import build_report
from src.statistics import benjamini_hochberg, differential_by_response
from benchmarks.batch_confounding_demo import make_synthetic_design


ROOT = Path(__file__).resolve().parents[1]


def test_synthetic_pipeline_recovers_expected_signal():
    proteins = pd.read_csv(ROOT / "data/synthetic_protein_matrix.csv")
    metadata = pd.read_csv(ROOT / "data/synthetic_clinical_metadata.csv")
    assert validate_inputs(proteins, metadata) == []
    results = differential_by_response(proteins, metadata)
    assert results.iloc[0]["protein"] in {"IL6", "CRP"}
    assert results["q_value"].between(0, 1).all()
    assert {"n_group_1", "n_group_2"}.issubset(results.columns)


def test_validation_reports_duplicate_sample_identifiers():
    proteins = pd.DataFrame({"sample_id": ["A", "A"], "P1": [1.0, 2.0]})
    metadata = pd.DataFrame({"sample_id": ["A", "B"], "response": ["x", "y"], "batch": ["b1", "b1"]})
    assert "protein matrix contains duplicated sample_id values" in validate_inputs(proteins, metadata)


def test_validation_catches_missing_schema_and_invalid_abundance_values():
    proteins = pd.DataFrame({"sample_id": ["A", "B", "C", "D"], "P1": [1.0, "bad", float("inf"), None]})
    metadata = pd.DataFrame({"sample_id": ["A", "B", "C", "D"], "response": ["x", "x", "y", "y"]})

    findings = validate_inputs(proteins, metadata)

    assert "metadata is missing required column(s): batch" in findings
    assert "protein matrix column P1 contains non-numeric values" in findings
    assert "protein matrix column P1 contains infinite values" in findings


def test_validation_rejects_missing_response_and_nonbinary_demo_groups():
    proteins = pd.DataFrame({"sample_id": ["A", "B", "C"], "P1": [1.0, 2.0, 3.0]})
    metadata = pd.DataFrame({
        "sample_id": ["A", "B", "C"],
        "response": ["x", None, "z"],
        "batch": ["b1", "b1", "b2"],
    })

    findings = validate_inputs(proteins, metadata)

    assert "metadata contains missing values in required column: response" in findings
    assert "metadata response must contain exactly two groups for this demonstration" not in findings


def test_validation_rejects_blank_identifiers_and_empty_protein_matrix():
    proteins = pd.DataFrame({"sample_id": ["A", " "], "P1": [1.0, 2.0]})
    metadata = pd.DataFrame({
        "sample_id": ["A", " "],
        "response": ["x", "y"],
        "batch": ["b1", "b1"],
    })
    findings = validate_inputs(proteins.drop(columns="P1"), metadata)

    assert "protein matrix contains missing or blank sample_id values" in findings
    assert "metadata contains missing or blank sample_id values" in findings
    assert "protein matrix must contain at least one protein-abundance column" in findings


def test_benjamini_hochberg_preserves_order_and_monotonicity_when_ranked():
    adjusted = benjamini_hochberg(pd.Series([0.04, 0.001, 0.02]))
    assert adjusted.tolist() == [0.04, 0.003, 0.03]


def test_differential_analysis_marks_uninformative_proteins_without_fake_significance():
    proteins = pd.DataFrame({
        "sample_id": ["A", "B", "C", "D"],
        "too_sparse": [1.0, None, 2.0, None],
        "constant": [5.0, 5.0, 5.0, 5.0],
        "informative": [1.0, 2.0, 7.0, 9.0],
    })
    metadata = pd.DataFrame({
        "sample_id": ["A", "B", "C", "D"],
        "response": ["control", "control", "case", "case"],
    })

    results = differential_by_response(proteins, metadata).set_index("protein")

    assert results.loc["too_sparse", "test_status"] == "insufficient_observations"
    assert pd.isna(results.loc["too_sparse", "p_value"])
    assert pd.isna(results.loc["too_sparse", "q_value"])
    assert results.loc["constant", "test_status"] == "constant_values"
    assert pd.isna(results.loc["constant", "p_value"])
    assert results.loc["informative", "test_status"] == "tested"
    assert pd.notna(results.loc["informative", "p_value"])
    assert pd.notna(results.loc["informative", "ci95_lower"])
    assert pd.notna(results.loc["informative", "ci95_upper"])
    assert results.loc["informative", "ci95_lower"] < results.loc["informative", "mean_difference"]
    assert results.loc["informative", "mean_difference"] < results.loc["informative", "ci95_upper"]
    assert pd.isna(results.loc["too_sparse", "ci95_lower"])
    assert pd.isna(results.loc["constant", "ci95_upper"])


def test_response_effect_direction_is_stable_when_sample_rows_are_reordered():
    proteins = pd.DataFrame({
        "sample_id": ["A", "B", "C", "D"],
        "P1": [1.0, 2.0, 7.0, 9.0],
    })
    metadata = pd.DataFrame({
        "sample_id": ["A", "B", "C", "D"],
        "response": ["non_responder", "non_responder", "responder", "responder"],
    })

    original = differential_by_response(proteins, metadata).iloc[0]
    reordered = differential_by_response(
        proteins.iloc[::-1].reset_index(drop=True),
        metadata.iloc[::-1].reset_index(drop=True),
    ).iloc[0]

    assert original["group_1"] == reordered["group_1"] == "responder"
    assert original["group_2"] == reordered["group_2"] == "non_responder"
    assert original["mean_difference"] == reordered["mean_difference"] == 6.5
    assert original["ci95_lower"] == reordered["ci95_lower"]
    assert original["ci95_upper"] == reordered["ci95_upper"]


def test_arbitrary_response_groups_have_deterministic_direction():
    proteins = pd.DataFrame({"sample_id": ["A", "B", "C", "D"], "P1": [1.0, 2.0, 7.0, 9.0]})
    metadata = pd.DataFrame({"sample_id": ["A", "B", "C", "D"], "response": ["zeta", "zeta", "alpha", "alpha"]})

    original = differential_by_response(proteins, metadata).iloc[0]
    reordered = differential_by_response(proteins.iloc[::-1], metadata.iloc[::-1]).iloc[0]

    assert original["group_1"] == reordered["group_1"] == "alpha"
    assert original["group_2"] == reordered["group_2"] == "zeta"
    assert original["mean_difference"] == reordered["mean_difference"] == 6.5


def test_run_manifest_records_input_fingerprints_and_tool_versions(tmp_path):
    output_dir = tmp_path / "run"
    build_report(
        str(ROOT / "data/synthetic_protein_matrix.csv"),
        str(ROOT / "data/synthetic_clinical_metadata.csv"),
        str(output_dir),
    )
    manifest = (output_dir / "run_manifest.txt").read_text()
    protein_hash = hashlib.sha256((ROOT / "data/synthetic_protein_matrix.csv").read_bytes()).hexdigest()
    metadata_hash = hashlib.sha256((ROOT / "data/synthetic_clinical_metadata.csv").read_bytes()).hexdigest()
    assert f"proteins_sha256={protein_hash}" in manifest
    assert f"metadata_sha256={metadata_hash}" in manifest
    assert "python_version=" in manifest
    assert "pandas_version=" in manifest
    assert "numpy_version=" in manifest
    assert "scipy_version=" in manifest


def test_run_manifest_redacts_source_paths_but_preserves_fingerprints(tmp_path):
    private_dir = tmp_path / "private_project_subject_123"
    private_dir.mkdir()
    proteins_path = private_dir / "patient_proteomics.csv"
    metadata_path = private_dir / "clinical_metadata.csv"
    proteins_path.write_bytes((ROOT / "data/synthetic_protein_matrix.csv").read_bytes())
    metadata_path.write_bytes((ROOT / "data/synthetic_clinical_metadata.csv").read_bytes())

    output_dir = tmp_path / "run"
    build_report(str(proteins_path), str(metadata_path), str(output_dir))
    manifest = (output_dir / "run_manifest.txt").read_text()

    assert "proteins_source=redacted" in manifest
    assert "metadata_source=redacted" in manifest
    assert str(private_dir) not in manifest
    assert "patient_proteomics.csv" not in manifest
    assert "clinical_metadata.csv" not in manifest
    assert f"proteins_sha256={hashlib.sha256(proteins_path.read_bytes()).hexdigest()}" in manifest
    assert f"metadata_sha256={hashlib.sha256(metadata_path.read_bytes()).hexdigest()}" in manifest


def test_batch_response_overlap_marks_balanced_and_missing_group_batches():
    metadata = pd.DataFrame({
        "sample_id": ["A", "B", "C", "D", "E"],
        "response": ["responder", "non_responder", "responder", "responder", "responder"],
        "batch": ["balanced", "balanced", "unbalanced", "unbalanced", "unbalanced"],
    })

    overlap = batch_response_overlap(metadata).set_index("batch")

    assert overlap.loc["balanced", "n_samples"] == 2
    assert overlap.loc["balanced", "design_status"] == "response_overlap_present"
    assert overlap.loc["balanced", "n_response_groups_present"] == 2
    assert overlap.loc["unbalanced", "n_samples"] == 3
    assert overlap.loc["unbalanced", "design_status"] == "missing_response_group"
    assert overlap.loc["unbalanced", "response_groups_present"] == "responder"


def test_report_exports_batch_response_overlap_diagnostic(tmp_path):
    output_dir = tmp_path / "run"
    build_report(
        str(ROOT / "data/synthetic_protein_matrix.csv"),
        str(ROOT / "data/synthetic_clinical_metadata.csv"),
        str(output_dir),
    )
    overlap = pd.read_csv(output_dir / "batch_response_overlap.csv")
    assert set(overlap["design_status"]) == {"response_overlap_present"}
    assert {"batch", "n_samples", "response_groups_present", "design_status"}.issubset(overlap.columns)


def test_synthetic_batch_confounding_demo_flags_nonidentifiable_design():
    balanced_proteins, balanced_metadata = make_synthetic_design("balanced")
    confounded_proteins, confounded_metadata = make_synthetic_design("confounded")

    balanced_overlap = batch_response_overlap(balanced_metadata)
    confounded_overlap = batch_response_overlap(confounded_metadata)
    assert set(balanced_overlap["design_status"]) == {"response_overlap_present"}
    assert set(confounded_overlap["design_status"]) == {"missing_response_group"}
    assert len(balanced_metadata) == len(confounded_metadata) == 160

    balanced = differential_by_response(balanced_proteins, balanced_metadata).set_index("protein")
    confounded = differential_by_response(confounded_proteins, confounded_metadata).set_index("protein")
    # In the balanced design the batch-only marker has no intended group effect.
    assert abs(balanced.loc["batch_only_signal", "mean_difference"]) < 0.4
    # Under perfect confounding, the unadjusted contrast includes the batch effect.
    assert confounded.loc["batch_only_signal", "mean_difference"] > 1.0
    assert confounded.loc["batch_only_signal", "p_value"] < 0.001
