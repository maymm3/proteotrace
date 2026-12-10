# ProteoTrace

**An auditable, research-use-only workflow for proteomics quality control, biomarker analysis, and evidence-based reporting.**

The test suite runs automatically on pushes and pull requests with Python 3.11 and 3.12.

ProteoTrace is a portfolio project designed for translational proteomics research. It demonstrates a safe architecture in which deterministic Python functions perform all calculations, while a future language-model layer may only explain validated outputs and cite sources. It is not a diagnostic or clinical decision-support system.

## What it does

1. Validates protein-abundance and clinical-metadata files.
2. Measures missingness and flags outlier samples.
3. Summarizes the batch-by-response counts and reports whether every batch contains both response groups. This is a descriptive design-overlap diagnostic; it does not test batch–outcome association or adjust for batch effects.
4. Compares responder and non-responder protein abundance with transparent Welch t-tests, 95% Welch confidence intervals for mean differences, and Benjamini-Hochberg false-discovery-rate adjustment.
5. Exports a reproducible CSV report with quality-control findings and ranked candidate proteins.

For differential analysis, proteins with fewer than two observed values in either response group are marked `insufficient_observations`; proteins whose values are constant within both groups are marked `constant_values`. These rows retain `NaN` inferential statistics and are excluded from the false-discovery-rate adjustment rather than being presented as significant or nonsignificant tests. This is a basic safeguard, not a substitute for study-specific missing-data and variance diagnostics.

The sign of `mean_difference` is reproducible: the demonstration's responder
labels are compared as responder minus non-responder, independent of sample
row order. Other two-group labels are ordered case-insensitively and
lexicographically. Check `group_1` and `group_2` in the exported results before
interpreting the direction of any real-study contrast.

The differential-results CSV includes `ci95_lower` and `ci95_upper`, a
two-sided 95% Welch-Satterthwaite confidence interval for the difference in
group means (`group_1` minus `group_2`). Intervals are `NaN` when a test cannot
be run under the observation and variance safeguards above. The interval
describes sampling uncertainty under the independent-observation Welch model;
it does not correct for confounding, repeated measures, batch effects, or
study-specific missingness, and should be interpreted with the design and
multiple-testing-adjusted results. It is not a clinical decision threshold.

The report also exports `batch_response_overlap.csv`. A batch missing a response group is flagged because the group contrast may be confounded with batch and cannot be disentangled by the current unadjusted Welch tests. The batch-by-response counts are descriptive; no inferential batch–outcome association test is performed. Representation of both response groups in each batch is not proof that batch has no effect; real analyses still need a model appropriate to the study design and covariates.

Input validation requires unique, nonblank sample IDs; `response` and `batch`
metadata columns without missing values; exactly two response groups for this
demonstration; and at least one numeric protein-abundance column. Missing
protein measurements are permitted, while nonnumeric and infinite abundance
values are rejected before downstream analysis. These checks validate the
demo's schema, not the scientific suitability of a real study design.

## Quick start

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m src.report --proteins data/synthetic_protein_matrix.csv --metadata data/synthetic_clinical_metadata.csv --output outputs
pytest
```

To open the local research-demo interface:

```bash
streamlit run app.py
```

## Data safety

The included files are entirely synthetic. Do not upload identifiable patient data, unpublished clinical data, or data that lacks ethical and institutional approval. See [data governance](governance/data_privacy.md).

See [synthetic demonstration results](docs/example_results.md) for the expected output and limitations.

See the [synthetic batch-confounding demonstration](docs/batch_confounding_demo.md)
for a reproducible example of why the batch-overlap diagnostic is not a batch
correction.

## Repository structure

```text
data/        Synthetic demonstration data and dictionary
src/         Reproducible analysis functions
benchmarks/  Deterministic synthetic design stress tests
tests/       Automated checks
governance/  Model and data-governance documentation
outputs/     Generated reports, excluded from version control
```

## Portfolio roadmap

The first release delivers the deterministic analysis core and a local Streamlit interface. Planned work: pathway enrichment, literature retrieval with source traceability, a constrained Gemini-powered report writer, and evaluation on pre-registered synthetic benchmark scenarios.

Run manifests record software versions and SHA-256 input fingerprints for reproducibility. They deliberately redact source paths and filenames, which can expose account names, project names, or sensitive directory structure.
Auditable AI workflow for proteomics quality control, biomarker analysis, and evidence-based reporting.
