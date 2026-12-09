#' Assess repeated-measures RNA-seq sample annotations
#'
#' The expression matrix must contain transformed, finite values with features
#' in rows and samples in columns. Each enrolled individual needs at least two
#' samples. Samples are scored out of fold: an evaluated sample is excluded
#' from its own fitted reference. This initial implementation uses all supplied
#' features and does not normalize or select features.
#'
#' Evidence is expressed as margins between raw shrinkage-LDA scores: the
#' top-versus-second margin and the annotation margin (top versus annotated
#' label). No probabilities are produced. Annotation margins are not
#' probabilities that an annotated identity is correct. The function therefore
#' therefore does not identify a real-data annotation-error prevalence.
#'
#' @param expr Numeric expression matrix, features by samples, with unique
#'   sample names in `colnames(expr)`.
#' @param metadata Data frame containing sample and annotated identity columns.
#' @param sample_col Name of the sample identifier column.
#' @param id_col Name of the annotated individual identifier column.
#' @param shrinkage Shrinkage fraction for the diagonal covariance target.
#' @param target_specificity Minimum specificity for each of the reference
#'   and unchanged simulated samples when selecting the annotation threshold.
#'   Also used for the simulated unknown-individual cutoff.
#' @param assess_feasibility Whether to return task-specific feasibility
#'   assessments based on internal validation.
#' @param progress Whether to report progress updates. Defaults to `TRUE` in
#'   interactive sessions and `FALSE` otherwise.
#' @param cv_folds `NULL` (default) uses leave-one-sample-out validation;
#'   otherwise, an integer from 2 to the smallest individual sample count
#'   selects the number of stratified cross-validation folds. Fold assignment
#'   is randomized; call `set.seed()` beforehand for reproducible results.
#' @param min_agreement Minimum fraction of samples whose out-of-fold top
#'   predicted identity equals the annotated identity. If agreement is below
#'   this value, the function stops before calibration. Defaults to 0.6;
#'   a warning is issued when agreement is below 0.75.
#' @param margin_coverage Quantile used to set the first-pass holdout cutoff.
#'   The cutoff pools top-versus-each-alternative margins from correctly
#'   predicted samples. The original out-of-fold models are not refit after holdout.
#' @param mismatch_rate Fraction of reference samples whose labels are swapped
#'   pairwise in the simulation. `"held_out"` uses the fraction of all input
#'   samples held out in the first pass, applied to the simulation reference
#'   samples. Swaps are rounded to whole pairs, with at least one pair for
#'   `"held_out"`, even when no samples were held out. The actual simulated
#'   fraction may differ. A positive numeric rate or `"held_out"` is required.
#'   Defaults to `"held_out"`.
#' @param mismatch_repeats Number of independent label-swap simulations whose
#'   results are pooled to tune the annotation cutoff. Sensitivity and
#'   specificity are in-sample simulation estimates.
#' @param diagnostics Whether to include intermediate gate data in the result.
#'   This is intended for understanding and plotting the validation steps; it
#'   can add substantially to the result size.
#' @param min_accuracy Target agreement for selecting the correction cutoff.
#'   The reference includes simulated swaps and unchanged samples whose
#'   predicted identity differs from their simulated label. Agreeing predictions
#'   are returned in clean `predictions$predicted_id`; disagreements are returned there
#'   only at or above the correction cutoff. Without a usable cutoff,
#'   disagreements have `predictions$predicted_id = NA`. The detailed table always
#'   retains the raw prediction.
#' @param min_correction_samples Minimum number of eligible simulated rows
#'   retained at the correction cutoff before candidate corrections are enabled.
#'   Defaults to 3.
#' @param correction_repeat_tolerance Maximum permitted shortfall of the lowest
#'   repeat-level correction accuracy below `min_accuracy`.
#' @param correction_gate_enabled Whether candidate corrections require the
#'   correction calibration gate. Set to `FALSE` for exploratory runs that
#'   should retain all otherwise qualified disagreement candidates.
#' @param detect_unknown If `FALSE`, unknown-individual detection is switched
#'   off: no stranger validation is run, no sample is marked as a potential
#'   unknown individual.
#'   `feasibility$unknown_individual_detection` is `"not_assessed"`.
#' @param unknown_stray_samples Unknown-individual validation pretends each
#'   enrolled individual is a stranger. Up to this many of their samples (never
#'   all of them) are kept in the data relabelled as random other individuals,
#'   as a stranger's samples would be in a real cohort, and the rest are
#'   dropped. Each kept sample is scored by a model that never saw it, giving a
#'   margin for an unknown person.
#' @param grouped_unknown_validation By default the stranger simulation is
#'   repeated for each individual separately. If `TRUE`
#'   and `cv_folds` is set, individuals are removed in `cv_folds` groups
#'   instead, so far fewer models are fit, at the cost of slightly optimistic
#'   (too large) unknown distances. It also affects the unknown cutoff.
#' @return A list with six public sections:
#'   `predictions` (minimal one-row-per-sample outcomes),
#'   `detailed_prediction_info` (scores, margins, confidence, and unknown scores),
#'   `identity_scores` (separate raw out-of-fold identity score matrix),
#'   `assessment` (feasibility, thresholds, held-out counts, gate, and
#'   estimated errors), `mismatch_simulation` (records and mismatch metrics),
#'   and `unknown_simulation` (records, scores, threshold, status, and metrics).
#'   `predictions$annotated_id` is the input annotated identity,
#'   `predictions$predicted_id` is the clean usable prediction, and
#'   `predictions$annotation_status` is one of the four descriptive statuses.
#'   `potential_unknown_individual` is present in `predictions` only when unknown
#'   detection is supported and feasible.
#'   All samples, including held-out samples, are flagged as suspicious only
#'   when their annotation margin exceeds the calibrated threshold. Every input
#'   sample has a row.
#'   `unknown_simulation$records` contains one row per held-out-individual sample,
#'   including its original and simulated labels, prediction, margins, distance,
#'   holdout group, scoring fold and unknown flag. `unknown_simulation$identity_scores`
#'   contains the corresponding raw LDA scores, in the same row order; held-out
#'   classes have `NA` scores. Records and scores are `NULL` when detection is disabled or
#'   no unknown samples are simulated. Scores come from different fitted
#'   models and should be compared between classes within a sample.
#'   `mismatch_simulation$metrics$misannotation_detection` includes simulated-swap sensitivity,
#'   `simulated_specificity` on unchanged simulation samples and `specificity`
#'   on the original reference samples. The detection verdict uses simulated
#'   sensitivity and simulated specificity; without simulated specificity it
#'   is `"insufficient_evidence"`. With one repeat both rates are in-sample.
#'   It is `"appears_feasible"` if sensitivity reaches 80% and specificity
#'   reaches `target_specificity`; `"unreliable"` if either misses its target
#'   by more than 10 percentage points; otherwise it is `"below_target"`.
#'   These verdicts do not change sample flags or candidate corrections.
#'   Precision, accuracy and ranking metrics in that table use the reference
#'   negatives and final cutoff.
#'   `assessment$estimated_detection_errors` estimates misannotation
#'   prevalence from the observed suspicious-flag rate and simulated swap
#'   sensitivity and specificity. It projects false positives and missed
#'   misannotations at that estimate and at +/- 2.5 percentage points,
#'   bounded to 0--100%. These are exploratory projections, not confidence
#'   intervals or sample-level probabilities; simulated swaps may not
#'   represent real errors or unknown individuals. It is unavailable when
#'   simulated rates are missing, uninformative, or incompatible with the
#'   observed flag rate. Set `progress = TRUE` to display the summary.
#'   `mismatch_simulation$metrics$recovery_accuracy_misannotated` and
#'   `$correction_validation` report recovery on simulated
#'   misannotated samples and the precision and recall of proposed corrections.
#'   The correction cutoff is the lowest top margin reaching `min_accuracy`
#'   on that filtered simulation reference. It includes swapped samples even
#'   when the prediction equals their simulated label, so this accuracy is not
#'   the precision of proposed corrections. The result records its threshold,
#'   retained count, coverage and in-sample accuracy in
#'   `assessment$correction_gate`.
#'   Identity recovery appears feasible when that cutoff exists and the input
#'   has at least 20 samples. Candidate corrections require a supported correction
#'   gate and suspicious, confident disagreement. Unknown-individual assessment
#'   does not block candidate corrections. Simulated swap distances are not used by this
#'   validation, and feasibility is not applied to the simulation rows. There is
#'   no minimum retained simulated count; even one correct row
#'   can meet the target. Repeated rows are dependent, and selecting and
#'   evaluating the cutoff on the same simulations can be optimistic.
#' @export
check_annotations <- function(expr, metadata, sample_col, id_col,
                              shrinkage = 0.1, target_specificity = 0.95,
                              assess_feasibility = TRUE,
                              progress = interactive(), cv_folds = NULL,
                              min_agreement = 0.6, margin_coverage = 0.025,
                              mismatch_rate = "held_out",
                              min_accuracy = 0.9, detect_unknown = TRUE,
                              grouped_unknown_validation = FALSE,
                              unknown_stray_samples = 2L,
                              mismatch_repeats = 3L,
                              min_correction_samples = 3L,
                              correction_repeat_tolerance = 0.05,
                              correction_gate_enabled = TRUE,
                              diagnostics = FALSE) {
  expr <- as.matrix(expr)
  storage.mode(expr) <- "double"
  if (length(dim(expr)) != 2L || nrow(expr) < 1L || ncol(expr) < 1L ||
      any(!is.finite(expr))) {
    stop("expr must be a non-empty matrix containing finite numeric values.")
  }
  if (is.null(colnames(expr)) || anyNA(colnames(expr)) ||
      any(!nzchar(colnames(expr))) || anyDuplicated(colnames(expr))) {
    stop("expr must have unique, non-empty sample names in its columns.")
  }
  if (!is.data.frame(metadata) ||
      !all(c(sample_col, id_col) %in% names(metadata))) {
    stop("metadata must contain the columns named by sample_col and id_col.")
  }
  sample_ids <- as.character(metadata[[sample_col]])
  annotated_ids <- as.character(metadata[[id_col]])
  if (anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
      anyDuplicated(sample_ids) || anyNA(annotated_ids) ||
      any(!nzchar(annotated_ids))) {
    stop("Sample and individual identifiers must be unique/non-missing as applicable.")
  }
  if (!setequal(sample_ids, colnames(expr))) {
    stop("metadata sample identifiers must match expr column names exactly.")
  }
  metadata <- metadata[match(colnames(expr), sample_ids), , drop = FALSE]
  y <- as.character(metadata[[id_col]])
  class_counts <- table(y)
  if (length(class_counts) < 2L || any(class_counts < 2L)) {
    stop("At least two individuals with at least two samples each are required.")
  }
  if (length(target_specificity) != 1L ||
      !is.finite(target_specificity) ||
      target_specificity <= 0 || target_specificity >= 1) {
    stop("target_specificity must be a single number between 0 and 1.")
  }
  if (!is.numeric(min_agreement) || is.complex(min_agreement) ||
      length(min_agreement) != 1L || !is.finite(min_agreement) ||
      min_agreement < 0 || min_agreement > 1) {
    stop("min_agreement must be a single number between 0 and 1.")
  }
  if (!is.numeric(margin_coverage) || length(margin_coverage) != 1L ||
      !is.finite(margin_coverage) || margin_coverage < 0 ||
      margin_coverage > 1) {
    stop("margin_coverage must be a single number between 0 and 1.")
  }
  if (!is.numeric(min_accuracy) || is.complex(min_accuracy) ||
      length(min_accuracy) != 1L || !is.finite(min_accuracy) ||
      min_accuracy < 0 || min_accuracy > 1) {
    stop("min_accuracy must be a single number between 0 and 1.")
  }
  if (!is.numeric(min_correction_samples) ||
      length(min_correction_samples) != 1L ||
      !is.finite(min_correction_samples) ||
      min_correction_samples != floor(min_correction_samples) ||
      min_correction_samples < 1L) {
    stop("min_correction_samples must be a positive integer.")
  }
  min_correction_samples <- as.integer(min_correction_samples)
  if (!is.numeric(correction_repeat_tolerance) ||
      is.complex(correction_repeat_tolerance) ||
      length(correction_repeat_tolerance) != 1L ||
      !is.finite(correction_repeat_tolerance) ||
      correction_repeat_tolerance < 0 ||
      correction_repeat_tolerance > 1) {
    stop("correction_repeat_tolerance must be a single number between 0 and 1.")
  }
  if (!is.logical(correction_gate_enabled) ||
      length(correction_gate_enabled) != 1L ||
      is.na(correction_gate_enabled)) {
    stop("correction_gate_enabled must be TRUE or FALSE.")
  }
  if (!is.numeric(unknown_stray_samples) ||
      length(unknown_stray_samples) != 1L ||
      !is.finite(unknown_stray_samples) ||
      unknown_stray_samples != floor(unknown_stray_samples) ||
      unknown_stray_samples < 1L) {
    stop("unknown_stray_samples must be a positive integer.")
  }
  unknown_stray_samples <- as.integer(unknown_stray_samples)
  if (!is.logical(detect_unknown) || length(detect_unknown) != 1L ||
      is.na(detect_unknown)) {
    stop("detect_unknown must be TRUE or FALSE.")
  }
  if (!is.logical(assess_feasibility) ||
      length(assess_feasibility) != 1L || is.na(assess_feasibility)) {
    stop("assess_feasibility must be TRUE or FALSE.")
  }
  if (!is.character(mismatch_rate) &&
      !(is.numeric(mismatch_rate) && !is.complex(mismatch_rate) &&
        length(mismatch_rate) == 1L && is.finite(mismatch_rate) &&
        mismatch_rate > 0 && mismatch_rate <= 1)) {
    stop('mismatch_rate must be "held_out" or a single number greater than 0 and at most 1.')
  }
  if (is.character(mismatch_rate) &&
      (length(mismatch_rate) != 1L || is.na(mismatch_rate) ||
       mismatch_rate != "held_out")) {
    stop('mismatch_rate must be "held_out" or a single number greater than 0 and at most 1.')
  }
  if (!is.numeric(mismatch_repeats) || length(mismatch_repeats) != 1L ||
      !is.finite(mismatch_repeats) || mismatch_repeats < 1L ||
      mismatch_repeats != floor(mismatch_repeats)) {
    stop("mismatch_repeats must be a positive integer.")
  }
  mismatch_repeats <- as.integer(mismatch_repeats)
  if (!is.null(cv_folds) &&
      (!is.numeric(cv_folds) || is.complex(cv_folds) ||
       length(cv_folds) != 1L || !is.finite(cv_folds) ||
       cv_folds != floor(cv_folds) || cv_folds < 2L ||
       cv_folds > min(class_counts))) {
    stop("cv_folds must be NULL or an integer from 2 to the smallest individual sample count.")
  }
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("progress must be TRUE or FALSE.")
  }
  if (!is.logical(diagnostics) || length(diagnostics) != 1L ||
      is.na(diagnostics)) {
    stop("diagnostics must be TRUE or FALSE.")
  }
  if (!is.logical(grouped_unknown_validation) ||
      length(grouped_unknown_validation) != 1L ||
      is.na(grouped_unknown_validation)) {
    stop("grouped_unknown_validation must be TRUE or FALSE.")
  }
  if (length(shrinkage) != 1L || !is.finite(shrinkage) ||
      shrinkage < 0 || shrinkage > 1) {
    stop("shrinkage must be a single number between 0 and 1.")
  }

  x <- t(expr)
  rownames(x) <- colnames(expr)
  oof_scores <- matrix(
    NA_real_, nrow = nrow(x), ncol = length(class_counts),
    dimnames = list(rownames(x), names(class_counts))
  )
  nearest_distance <- rep(NA_real_, nrow(x))
  n_folds <- if (is.null(cv_folds)) nrow(x) else as.integer(cv_folds)
  fold_id <- if (is.null(cv_folds)) {
    seq_len(nrow(x))
  } else {
    sample_folds <- integer(nrow(x))
    for (individual in names(class_counts)) {
      individual_samples <- which(y == individual)
      sample_folds[individual_samples] <- sample(rep(
        seq_len(n_folds), length.out = length(individual_samples)
      ))
    }
    sample_folds
  }
  if (isTRUE(progress)) {
    if (is.null(cv_folds)) {
      message(sprintf("Fitting leave-one-sample-out models for %d samples.",
                      nrow(x)))
    } else {
      message(sprintf("Fitting stratified %d-fold CV for %d samples.",
                      n_folds, nrow(x)))
    }
  }
  fold_progress_interval <- max(1L, ceiling(n_folds / 10L))
  for (fold in seq_len(n_folds)) {
    test <- which(fold_id == fold)
    train <- fold_id != fold
    model <- fit_shrinkage_lda(x[train, , drop = FALSE], y[train],
                               shrinkage = shrinkage)
    oof_scores[test, ] <- predict_shrinkage_lda(
      model, x[test, , drop = FALSE]
    )
    nearest_distance[test] <- .nearest_class_distance(
      model, x[test, , drop = FALSE], oof_scores[test, , drop = FALSE]
    )
    if (isTRUE(progress) &&
        (fold %% fold_progress_interval == 0L || fold == n_folds)) {
      if (is.null(cv_folds)) {
        message(sprintf("Leave-one-sample-out models: %d/%d samples.",
                        fold, n_folds))
      } else {
        message(sprintf("Cross-validation folds: %d/%d.", fold, n_folds))
      }
    }
  }

  margins <- .score_margins(oof_scores, y)
  predicted_id <- margins$predicted
  correct_identity <- margins$correct
  oof_agreement <- mean(correct_identity)
  if (isTRUE(progress)) {
    message(sprintf(
      "Out-of-fold agreement between predicted and observed identities: %.1f%% (minimum %.1f%%).",
      100 * oof_agreement, 100 * min_agreement
    ))
  }
  if (oof_agreement < min_agreement) {
    stop(sprintf(
      "Run stopped because first-pass agreement (%.1f%%) is below min_agreement (%.1f%%).",
      100 * oof_agreement, 100 * min_agreement
    ), call. = FALSE)
  }
  if (oof_agreement < 0.75) {
    warning(sprintf(
      paste("First-pass agreement (%.1f%%) is below 75%%; calibration may be",
            "off and results may be unreliable."),
      100 * oof_agreement
    ), call. = FALSE)
  }
  low_agreement <- FALSE

  top_margin <- margins$top_margin
  annotation_margin <- margins$annotation_margin
  top_margin_threshold <- .holdout_threshold(
    oof_scores, correct_identity, margin_coverage
  )
  confidently_misassigned <- !correct_identity &
    annotation_margin > top_margin_threshold
  if (isTRUE(progress)) {
    message(sprintf(
      "Holding out %d of %d samples (%.1f%%) as confidently misassigned.",
      sum(confidently_misassigned), nrow(x),
      100 * mean(confidently_misassigned)
    ))
  }
  first_pass_agreement <- oof_agreement
  held_out_ids <- rownames(x)[confidently_misassigned]
  n_samples_first_pass <- nrow(x)
  mismatch_rate_held_out <- identical(mismatch_rate, "held_out")
  simulation_rate <- if (mismatch_rate_held_out) {
    length(held_out_ids) / n_samples_first_pass
  } else mismatch_rate
  first_pass_diagnostics <- if (diagnostics) {
    data.frame(
      sample_id = rownames(x),
      annotated_id = y,
      predicted_id = predicted_id,
      correct = correct_identity,
      top_margin = top_margin,
      annotation_margin = annotation_margin,
      exclusion_margin_threshold = top_margin_threshold,
      held_out = confidently_misassigned,
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }
  first_pass_scores <- if (diagnostics) oof_scores else NULL
  if (isTRUE(progress)) {
    message("Setting the annotation margin threshold and summarizing validation metrics.")
  }
  # Confidently misassigned samples are probable misannotations; keeping them
  # in the reference set would inflate the thresholds and mask the errors.
  reference <- !confidently_misassigned
  validate_unknown <- function() .unknown_validation(
    x, y, shrinkage, exclude = confidently_misassigned, progress = progress,
    n_strays = as.integer(unknown_stray_samples),
    n_folds = if (is.null(cv_folds) || !isTRUE(grouped_unknown_validation)) {
      NULL
    } else {
      n_folds
    }
  )
  unknown <- if (!detect_unknown) {
    list(n = 0L, distance = numeric())
  } else {
    validate_unknown()
  }
  simulation <- NULL
  clean_counts <- table(y[reference])
  if (sum(clean_counts >= 2L) >= 2L) {
    clean <- reference & y %in% names(clean_counts)[clean_counts >= 2L]
    if (isTRUE(progress)) {
      message(sprintf(
        "Simulating label swaps (rate %.0f%%) on %d clean samples.",
        100 * simulation_rate, sum(clean)
      ))
    }
    draws <- lapply(seq_len(mismatch_repeats), function(r) {
      if (isTRUE(progress) && mismatch_repeats > 1L) {
        message(sprintf("Label-swap simulation %d/%d.", r, mismatch_repeats))
      }
      draw <- .simulate_mismatches(
        x[clean, , drop = FALSE], y[clean], simulation_rate,
        if (is.null(cv_folds)) NULL else n_folds, shrinkage, margin_coverage
      )
      if (!is.null(draw)) draw$repeat_id <- r
      draw
    })
    draws <- draws[!vapply(draws, is.null, logical(1))]
    if (length(draws)) {
      simulation <- do.call(rbind, draws)
    }
  }
    if (is.null(simulation)) {
      stop("At least two reference individuals with two clean samples each are required to simulate label swaps.")
    }
  swap_margin_positives <- if (!is.null(simulation)) {
    simulation$annotation_margin[simulation$actually_misannotated]
    } else numeric()
    swap_margin_negatives <- if (!is.null(simulation)) {
    simulation$annotation_margin[!simulation$actually_misannotated]
    } else numeric()
  margin_threshold <- .select_threshold(
    annotation_margin[reference],
      swap_margin_positives,
    target_specificity, "upper", additional_negatives = swap_margin_negatives
  )

  correction_threshold <- .correction_threshold(simulation, min_accuracy)
  correction_gate <- if (!correction_gate_enabled) {
    list(
      status = "disabled",
      reason = "Correction gate disabled by configuration.",
      threshold = correction_threshold$threshold,
      n_input = length(y),
      n_input_required = 20L,
      n_eligible = correction_threshold$n_eligible,
      n_retained = correction_threshold$n_retained,
      n_retained_required = min_correction_samples,
      coverage = correction_threshold$coverage,
      accuracy = correction_threshold$accuracy,
      target_accuracy = min_accuracy,
      repeat_accuracy = correction_threshold$repeat_accuracy,
      repeat_accuracy_range = correction_threshold$repeat_accuracy_range,
      repeat_tolerance = correction_repeat_tolerance
    )
  } else {
    .correction_gate(
      simulation, correction_threshold, length(y), min_accuracy,
      min_correction_samples, correction_repeat_tolerance
    )
  }
  correction_cutoff <- if (correction_gate_enabled) {
    correction_threshold$threshold
  } else {
    -Inf
  }
  confident_prediction <- .confident_prediction(
    predicted_id, y, top_margin, correction_cutoff
  )
  unknown_threshold <- if (!detect_unknown) {
    NA_real_
  } else if (!unknown$n) {
    NA_real_
  } else {
    .select_threshold(nearest_distance[reference], unknown$distance,
                      target_specificity, "upper")
  }
  unknown_statistic <- if (!detect_unknown) {
    rep(NA_real_, length(y))
  } else {
    nearest_distance
  }
  stranger_statistic <- unknown$distance
  is_unknown <- function(statistic) {
    if (!detect_unknown || !is.finite(unknown_threshold)) {
      rep(FALSE, length(statistic))
    } else {
      statistic > unknown_threshold
    }
  }
  assessed_unknown_flag <- is_unknown(unknown_statistic)
  assessed_stranger_flag <- is_unknown(stranger_statistic)
  unknown_simulation <- unknown$records
  unknown_metrics <- if (unknown$n) {
    .binary_metrics(
      c(rep(FALSE, sum(reference)), rep(TRUE, unknown$n)),
      c(assessed_unknown_flag[reference], assessed_stranger_flag),
      c(unknown_statistic[reference], stranger_statistic)
    )
  }
  unknown_status <- if (!detect_unknown) {
    "not_assessed"
  } else if (unknown$n < 10L) {
    "insufficient_evidence"
  } else if (!is.null(unknown_metrics) &&
             is.finite(unknown_metrics$sensitivity) &&
             unknown_metrics$sensitivity >= 0.8) {
    "appears_feasible"
  } else {
    "unreliable"
  }
  unknown_assessment_supported <- identical(unknown_status, "appears_feasible")
  if (!unknown_assessment_supported) {
    unknown_threshold <- NA_real_
    unknown_flag <- rep(NA, length(y))
  } else {
    unknown_flag <- assessed_unknown_flag
  }
  if (!is.null(unknown_simulation)) {
    unknown_simulation$potential_unknown_individual <- if (unknown_assessment_supported) {
      assessed_stranger_flag
    } else {
      rep(NA, nrow(unknown_simulation))
    }
  }
  if (isTRUE(progress)) {
    message(sprintf(
      "%d of %d samples lack a clean prediction (disagreement below correction margin %.3g); %d potential unknown (distance > %.3g).",
      sum(!confident_prediction), length(y), correction_threshold$threshold,
      sum(unknown_flag, na.rm = TRUE), unknown_threshold
    ))
  }
  # Flagging depends on the annotation margin alone: a clearly beaten observed
  # label is suspicious even when the top margin is too small to name the
  # replacement, which needs a confident prediction.
  flagged <- annotation_margin > margin_threshold

  # Estimate simulated sensitivity and specificity using the pairwise swaps.
  swap_simulation <- !is.null(simulation) && any(simulation$actually_misannotated)
  if (!swap_simulation) {
    stop("The label-swap simulation did not produce swapped samples.")
  }
  swap_margins <- simulation$annotation_margin[simulation$actually_misannotated]
  misannotation_metrics <- .binary_metrics(
    c(rep(FALSE, sum(reference)), rep(TRUE, length(swap_margins))),
    c(flagged[reference], swap_margins > margin_threshold),
    c(annotation_margin[reference], swap_margins)
  )
  detection_source <- "simulated_swaps_in_sample"
  misannotation_metrics$sensitivity_in_sample <- misannotation_metrics$sensitivity
  sim_negatives <- swap_margin_negatives
  sim_negatives <- sim_negatives[is.finite(sim_negatives)]
  misannotation_metrics$simulated_specificity_in_sample <- if (length(sim_negatives)) {
    mean(sim_negatives <= margin_threshold)
  } else NA_real_
  misannotation_metrics$simulated_specificity <- misannotation_metrics$simulated_specificity_in_sample
  misannotation_metrics$n_simulated_negatives <- length(sim_negatives)
  misannotation_metrics$sensitivity_sd <- NA_real_
  misannotation_metrics$n_repeats_validated <- length(unique(simulation$repeat_id))
  misannotation_metrics$source <- detection_source
  estimated_detection_errors <- .estimate_detection_errors(
    flagged, misannotation_metrics$sensitivity,
    misannotation_metrics$simulated_specificity, detection_source
  )
  if (isTRUE(progress)) {
    message(paste(.format_detection_error_estimate(estimated_detection_errors),
                  collapse = "\n"))
  }
  # Overall agreement: each sample is scored against every wrong label equally
  # often, so this equals the all-alternatives recovery.
  identity_recovery <- mean(correct_identity)
  # Recovery on the samples that actually need a correction: simulated swaps
  # whose top prediction equals the original label, and the quality of the
  # corrections that would be proposed.
  recovery_misannotated <- if (swap_simulation) {
    mean(simulation$agreement_real[simulation$actually_misannotated])
  } else {
    NA_real_
  }
  correction_validation <- if (!is.null(simulation)) {
    proposed <- simulation$annotation_margin > margin_threshold &
      simulation$top_margin >= max(
        correction_threshold$threshold,
        -Inf
      ) &
      !simulation$agreement_simulated
    swapped <- simulation$actually_misannotated
    list(
      n_proposed = sum(proposed),
      precision = .safe_divide(sum(simulation$agreement_real[proposed]),
                               sum(proposed)),
      recall = .safe_divide(sum(simulation$agreement_real[proposed & swapped]),
                            sum(swapped))
    )
  }
  swap_samples <- integer()
  swap_labels <- character()
  for (i in seq_len(length(class_counts) - 1L)) {
    for (j in seq.int(i + 1L, length(class_counts))) {
      first_samples <- which(y == names(class_counts)[i])
      second_samples <- which(y == names(class_counts)[j])
      n_pairs <- min(length(first_samples), length(second_samples))
      swap_samples <- c(
        swap_samples, first_samples[seq_len(n_pairs)],
        second_samples[seq_len(n_pairs)]
      )
      swap_labels <- c(
        swap_labels, rep(names(class_counts)[j], n_pairs),
        rep(names(class_counts)[i], n_pairs)
      )
    }
  }
  swap_margin <- margins$top_score[swap_samples] -
    oof_scores[cbind(swap_samples, match(swap_labels, colnames(oof_scores)))]
  pairwise_swap_metrics <- .binary_metrics(
    c(rep(FALSE, sum(reference)), rep(TRUE, length(swap_margin))),
    c(flagged[reference], swap_margin > margin_threshold),
    c(annotation_margin[reference], swap_margin)
  )
  top_three <- 1L + rowSums(oof_scores > margins$observed_score) <= 3L

  calibration <- list(
    method = "score_margin_threshold",
    margin_threshold = margin_threshold,
    exclusion_margin_threshold = top_margin_threshold,
    correction_margin = correction_threshold,
    correction_gate = correction_gate,
    prediction_coverage = mean(confident_prediction),
    min_accuracy = min_accuracy,
    first_pass_agreement = first_pass_agreement,
    low_agreement = low_agreement,
    oof_agreement = oof_agreement,
    n_confidently_misassigned = sum(confidently_misassigned),
    mismatch_simulation = if (is.null(simulation)) NULL else list(
      rate = simulation_rate,
      rate_mode = if (mismatch_rate_held_out) "held_out" else "fixed",
      actual_rate = mean(simulation$actually_misannotated),
      repeats = length(unique(simulation$repeat_id)),
      n_samples = nrow(simulation),
      n_misannotated = sum(simulation$actually_misannotated),
      n_confidently_misassigned = sum(simulation$confidently_misassigned),
      agreement_simulated = mean(simulation$agreement_simulated),
      agreement_real = mean(simulation$agreement_real)
    ),
    note = paste(
      "Flags samples whose top-versus-observed raw score margin exceeds a",
      "cutoff that keeps at least the target specificity separately among",
      "reference and unchanged simulated samples, when available, while",
      "maximizing sensitivity to simulated false labels;",
      "not an annotation-correctness probability."
    )
  )
  detailed_prediction_info <- data.frame(
    sample_id = rownames(x),
    annotated_id = y,
    annotated_id_score = margins$observed_score,
    annotation_score_margin = annotation_margin,
    suspicious = flagged,
    predicted_id = predicted_id,
    predicted_id_score = margins$top_score,
    predicted_score_margin = top_margin,
    confident_prediction = confident_prediction,
    unknown_detection_score = if (detect_unknown) unknown_statistic else
      rep(NA_real_, length(y)),
    stringsAsFactors = FALSE
  )
  performance <- list(
    correct_identity_recovery_accuracy = mean(correct_identity),
    top_three_identity_recovery_accuracy = mean(top_three),
    misannotation_detection = misannotation_metrics,
    estimated_detection_errors = estimated_detection_errors,
    identity_recovery_accuracy = identity_recovery,
    recovery_accuracy_misannotated = recovery_misannotated,
    correction_validation = correction_validation,
    pairwise_swap_detection = pairwise_swap_metrics,
    pairwise_swap_identity_recovery_accuracy = mean(
      predicted_id[swap_samples] == y[swap_samples]
    ),
    unknown_individual_detection = unknown_metrics,
    unknown_simulation_n = unknown$n
  )
  feasibility <- NULL
  if (isTRUE(assess_feasibility)) {
    enough_known <- length(y) >= 20L
    detection_status <- .detection_verdict(
      misannotation_metrics$sensitivity, misannotation_metrics$simulated_specificity,
      target_specificity, enough_known, swap_simulation
    )
    recovery_status <- if (correction_gate$status == "supported") {
      "appears_feasible"
    } else if (correction_gate$status == "insufficient_evidence") {
      "insufficient_evidence"
    } else {
      "unreliable"
    }
    feasibility <- list(
      misannotation_detection = detection_status,
      identity_recovery = recovery_status,
      correction_gate = correction_gate,
      unknown_individual_detection = unknown_status,
      warning = paste(
        "Internal estimates are exploratory: threshold selection and",
        "performance use the same out-of-fold predictions. Reference thresholds",
        "and specificity exclude confidently misassigned samples. Margin-based",
        "flagging has no probability interpretation. Detection sensitivity and",
        "simulated specificity are in-sample estimates. The nearest-class",
        "unknown cutoff is tuned on the same simulated strangers used to estimate unknown",
        "sensitivity, which makes that sensitivity optimistic. Correction",
        "cutoff selection and accuracy use the same simulated swaps, which",
        "can make the accuracy optimistic, especially with few retained rows."
      )
    )
    # Corrections need direct correction calibration support. The suspicious
    # flag itself does not depend on feasibility.
    reliable_correction <- correction_gate$status == "supported"
  } else {
    reliable_correction <- correction_gate$status == "supported"
  }
  clean_predictions <- data.frame(
    sample_id = rownames(x),
    annotated_id = y,
    annotation_status = ifelse(
      confident_prediction & flagged &
        predicted_id != y & reliable_correction,
      "suspicious_with_candidate_correction",
      ifelse(flagged,
             "suspicious_without_reliable_alternative",
             ifelse(predicted_id != y,
                    "weak_disagreement",
                    "no_evidence_of_incorrect_annotation"))),
    predicted_id = ifelse(confident_prediction, predicted_id, NA_character_),
    stringsAsFactors = FALSE
  )
  if (unknown_assessment_supported) {
    clean_predictions$potential_unknown_individual <- unknown_flag
  }
  predictions <- clean_predictions
  mismatch_summary <- if (is.null(simulation)) NULL else list(
    target_rate = simulation_rate,
    rate_mode = if (mismatch_rate_held_out) "held_out" else "fixed",
    actual_rate = mean(simulation$actually_misannotated),
    repeats = length(unique(simulation$repeat_id)),
    n_samples = nrow(simulation),
    n_misannotated = sum(simulation$actually_misannotated),
    n_confidently_misassigned = sum(simulation$confidently_misassigned),
    agreement_simulated = mean(simulation$agreement_simulated),
    agreement_real = mean(simulation$agreement_real)
  )
  mismatch_simulation_result <- if (is.null(simulation)) {
    list(status = "insufficient_evidence",
         summary = NULL,
         records = NULL,
         metrics = list(
           misannotation_detection = misannotation_metrics,
           estimated_detection_errors = estimated_detection_errors,
           recovery_accuracy_misannotated = recovery_misannotated,
           correction_validation = correction_validation,
           pairwise_swap_detection = pairwise_swap_metrics,
           pairwise_swap_identity_recovery_accuracy = mean(
             predicted_id[swap_samples] == y[swap_samples]
           ),
           identity_recovery_accuracy = identity_recovery,
           correct_identity_recovery_accuracy = mean(correct_identity)
         ))
  } else {
    list(status = "estimated",
         summary = mismatch_summary,
         records = simulation,
         metrics = list(
           misannotation_detection = misannotation_metrics,
           estimated_detection_errors = estimated_detection_errors,
           recovery_accuracy_misannotated = recovery_misannotated,
           correction_validation = correction_validation,
           pairwise_swap_detection = pairwise_swap_metrics,
           pairwise_swap_identity_recovery_accuracy = mean(
             predicted_id[swap_samples] == y[swap_samples]
           ),
           identity_recovery_accuracy = identity_recovery,
           correct_identity_recovery_accuracy = mean(correct_identity)
         ))
  }
  unknown_simulation_result <- list(
    status = unknown_status,
    enabled = detect_unknown,
    supported = unknown_assessment_supported,
    statistic = if (unknown_assessment_supported) "nearest_class_distance" else "not_assessed",
    threshold = if (unknown_assessment_supported) unknown_threshold else NA_real_,
    records = unknown_simulation,
    identity_scores = unknown$identity_scores,
    metrics = if (unknown_assessment_supported) unknown_metrics else NULL,
    known_values = if (unknown_assessment_supported) unknown_statistic[reference] else numeric(),
    simulated_unknown_values = if (unknown_assessment_supported) stranger_statistic else numeric(),
    n_samples = unknown$n,
    settings = list(
      grouped_validation = grouped_unknown_validation,
      stray_samples = unknown_stray_samples
    )
  )
  assessment <- list(
    settings = list(
      shrinkage = shrinkage,
      target_specificity = target_specificity,
      assess_feasibility = assess_feasibility,
      cv_folds = cv_folds,
      min_agreement = min_agreement,
      margin_coverage = margin_coverage,
      mismatch_rate = mismatch_rate,
      mismatch_repeats = mismatch_repeats,
      min_accuracy = min_accuracy,
      detect_unknown = detect_unknown,
      grouped_unknown_validation = grouped_unknown_validation,
      unknown_stray_samples = unknown_stray_samples,
      min_correction_samples = min_correction_samples,
      correction_repeat_tolerance = correction_repeat_tolerance,
      correction_gate_enabled = correction_gate_enabled
    ),
    first_pass = list(
      agreement = first_pass_agreement,
      low_agreement = low_agreement,
      oof_agreement = oof_agreement
    ),
    held_out = list(
      n_samples = n_samples_first_pass,
      n_confidently_misassigned = length(held_out_ids),
      fraction = length(held_out_ids) / n_samples_first_pass,
      sample_ids = held_out_ids
    ),
    prediction_coverage = mean(confident_prediction),
    feasibility = feasibility,
    thresholds = list(
      annotation_margin = margin_threshold,
      exclusion_margin = top_margin_threshold,
      correction_margin = correction_threshold$threshold,
      unknown_distance = if (unknown_assessment_supported) unknown_threshold else NA_real_,
      target_specificity = target_specificity
    ),
    correction_gate = correction_gate,
    estimated_detection_errors = estimated_detection_errors,
    low_agreement = low_agreement
  )
  result <- list(
    predictions = predictions,
    detailed_prediction_info = detailed_prediction_info,
    identity_scores = oof_scores,
    assessment = assessment,
    mismatch_simulation = mismatch_simulation_result,
    unknown_simulation = unknown_simulation_result
  )
  if (diagnostics) {
    simulated_positive_margins <- if (!is.null(simulation)) {
      simulated <- simulation[simulation$actually_misannotated, ,
                              drop = FALSE]
      data.frame(
        sample_id = simulated$sample_id,
        annotated_id = simulated$simulated_id,
        population = "simulated_swap_positive",
        margin = simulated$annotation_margin,
        stringsAsFactors = FALSE
      )
    } else {
      NULL
    }
    annotation_threshold_data <- data.frame(
      sample_id = rownames(oof_scores)[reference],
      annotated_id = y[reference],
      population = "reference_negative",
      margin = annotation_margin[reference],
      stringsAsFactors = FALSE
    )
    if (!is.null(simulated_positive_margins) &&
        nrow(simulated_positive_margins)) {
      simulated_negatives <- simulation[!simulation$actually_misannotated, ,
                                        drop = FALSE]
      simulated_negative_margins <- data.frame(
        sample_id = simulated_negatives$sample_id,
        annotated_id = simulated_negatives$simulated_id,
        population = rep("simulated_unchanged_negative", nrow(simulated_negatives)),
        margin = simulated_negatives$annotation_margin,
        stringsAsFactors = FALSE
      )
      annotation_threshold_data <- rbind(
        annotation_threshold_data, simulated_positive_margins,
        simulated_negative_margins
      )
    }
    annotation_threshold_data$threshold <- margin_threshold
    annotation_threshold_data$threshold_source <- "simulated_swaps"

    final_diagnostics <- data.frame(
      sample_id = rownames(x),
      annotated_id = y,
      predicted_id = predicted_id,
      correct = correct_identity,
      predicted_score_margin = top_margin,
      annotation_score_margin = annotation_margin,
      stringsAsFactors = FALSE
    )
    first_holdout_by_id <- setNames(first_pass_diagnostics$held_out,
                                    first_pass_diagnostics$sample_id)
    final_diagnostics$confidently_misassigned_first_pass <-
      unname(first_holdout_by_id[final_diagnostics$sample_id])
    final_diagnostics$confident_prediction <- detailed_prediction_info$confident_prediction
    final_diagnostics$suspicious <- detailed_prediction_info$suspicious
    final_diagnostics$potential_unknown_individual <- if (
      "potential_unknown_individual" %in% names(predictions)
    ) predictions$potential_unknown_individual else rep(NA, nrow(predictions))
    final_diagnostics$candidate_correction <- ifelse(
      predictions$annotation_status == "suspicious_with_candidate_correction",
      predictions$predicted_id,
      NA_character_
    )
    final_diagnostics$annotation_status <- predictions$annotation_status

    correction_eligible <- if (is.null(simulation)) logical() else
      simulation$actually_misannotated | !simulation$agreement_simulated
    correction_curve <- if (any(correction_eligible)) {
      .risk_coverage(simulation$top_margin[correction_eligible],
                     simulation$agreement_real[correction_eligible])
    } else NULL
    result$diagnostics <- list(
      first_pass = first_pass_diagnostics,
      first_pass_scores = first_pass_scores,
      final_pass = final_diagnostics,
      annotation_threshold = annotation_threshold_data,
      annotation_threshold_source = "simulated_swaps",
      correction = list(threshold = correction_threshold$threshold,
                        min_accuracy = min_accuracy,
                        curve = correction_curve),
      unknown = list(
        enabled = unknown_assessment_supported,
        threshold = if (unknown_assessment_supported) unknown_threshold else NA_real_,
        statistic = if (!unknown_assessment_supported) "not_assessed" else "nearest_class_distance",
        known_values = if (unknown_assessment_supported) unknown_statistic[reference] else numeric(),
        simulated_unknown_values = if (unknown_assessment_supported) stranger_statistic else numeric(),
        metrics = if (unknown_assessment_supported) unknown_metrics else NULL
      ),
      gates = list(
        min_agreement = min_agreement,
        first_pass_agreement = first_pass_agreement,
        low_agreement = low_agreement,
        target_specificity = target_specificity,
        feasibility = feasibility,
        thresholds = assessment$thresholds
      )
    )
  }
  result
}
