# SampleAnnotationLikelihood

**Dataset-specific detection and evaluation of sample misannotations.**

`SampleAnnotationLikelihood` uses shrinkage linear discriminant analysis and
internal simulations to evaluate whether molecular abundance profiles agree
with annotated sample identities.

The package works with transformed transcriptomic or proteomic data. It reports
sample-level flags and correction candidates, plus dataset-specific feasibility
and calibration information.

## Input

Pass a numeric matrix with:

- features in rows;
- sample identifiers in columns;
- finite, non-missing values;
- unique, non-empty column names.

Pass matching metadata with one row per sample. The metadata must contain:

- the sample identifier column; and
- the annotated identity column.

Each annotated identity needs at least two samples. The package does not
normalize expression or abundance values and does not perform feature selection.

## Quick start

```r
results <- SampleAnnotationLikelihood::check_annotations(
  expr = expression_matrix,
  metadata = sample_metadata,
  sample_col = "sample",
  id_col = "individual",
  diagnostics = TRUE
)
```

Sample and metadata IDs must match exactly:

```r
identical(
  sort(colnames(expression_matrix)),
  sort(as.character(sample_metadata$sample))
)
```

## Result object

`check_annotations()` returns six top-level objects:

```r
results$predictions
results$detailed_prediction_info
results$identity_scores
results$assessment
results$mismatch_simulation
results$unknown_simulation
```

`diagnostics` is optional and adds `results$diagnostics` when
`diagnostics = TRUE`.

### `predictions`

A clean, one-row-per-sample table:

- `sample_id`
- `annotated_id`
- `annotation_status`
- `predicted_id`
- `potential_unknown_individual`, only when unknown detection is supported

`annotation_status` is one of:

- `no_evidence_of_incorrect_annotation`
- `weak_disagreement`
- `suspicious_with_candidate_correction`
- `suspicious_without_reliable_alternative`

### `detailed_prediction_info`

A detailed sample-level data frame:

- `sample_id`
- `annotated_id`
- `annotated_id_score`
- `annotation_score_margin`
- `suspicious`
- `predicted_id`
- `predicted_id_score`
- `predicted_score_margin`
- `confident_prediction`
- `unknown_detection_score`

### `identity_scores`

A sample-by-identity matrix of raw out-of-fold shrinkage-LDA scores.

### `assessment`

Contains dataset-level settings, thresholds, feasibility, held-out counts,
correction-gate output, prediction coverage, and estimated detection errors.

### `mismatch_simulation`

Contains mismatch settings and summary values, repeat-level sample records,
and mismatch-derived detection, correction, and recovery metrics.

### `unknown_simulation`

Contains unknown-detection status and settings, the unknown threshold, held-out
stranger records, raw stranger scores, and detection metrics. If unknown
detection is disabled or unsupported, the threshold and per-sample unknown flags
are not asserted.

## Annotation decisions

The package uses two main margins:

- **top score minus second score**: how strongly a sample favours a top identity;
- **top score minus annotated-identity score**: how strongly a sample conflicts
  with its annotation.

A sample is held out of the mismatch calibration reference when its first-pass
prediction disagrees and exceeds the `margin_coverage` cutoff.

Candidate corrections require:

- a suspicious annotation margin;
- a supported correction gate;
- a confident prediction; and
- a predicted identity different from the annotated identity.

Unknown detection does not block candidate corrections.

## Feasibility and thresholds

Key options include:

```r
target_specificity = 0.95
min_accuracy = 0.90
margin_coverage = 0.025
mismatch_repeats = 3
min_correction_samples = 3
correction_repeat_tolerance = 0.05
mismatch_rate = "held_out"
detect_unknown = TRUE
min_agreement = 0
```

`mismatch_rate` can also be `"held_out"` to use the first-pass held-out fraction.
Swaps are made in pairs, with at least one pair even when the fraction is zero.

Identity recovery is:

- `appears_feasible` when the correction gate is supported;
- `insufficient_evidence` when correction calibration is unavailable or lacks
  enough retained rows/samples;
- `unreliable` when retained accuracy or repeat stability misses the target.

The correction gate requires at least 20 input samples by default and at least
3 retained eligible simulated rows at the selected cutoff. Pooled retained
accuracy must meet `min_accuracy`, and repeat-level accuracy must be sufficiently
stable.

## QC report

Generate a two-page portrait PDF:

```r
annotation_report(results, "annotation-report.pdf")
```

Use `diagnostics = TRUE` to retain the detailed calibration populations used
by the report and plotting helpers.

## Interpretation

Margin values and rates are not absolute probabilities of annotation correctness.
Detection estimates use the same internal mismatch mechanism used to calibrate
the thresholds. Estimated misannotation burdens are exploratory projections,
not independently validated prevalence estimates or confidence intervals.

Candidate corrections should be independently reviewed before changing sample
metadata.
