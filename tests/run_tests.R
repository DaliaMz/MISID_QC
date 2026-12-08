library(SampleAnnotationLikelihood)

set.seed(12)
ids <- rep(c("donor_a", "donor_b", "donor_c"), each = 4)
centers <- rbind(
  donor_a = c(-3, 0, 0, 0, 0, 0),
  donor_b = c(0, 3, 0, 0, 0, 0),
  donor_c = c(0, 0, 3, 0, 0, 0)
)
samples <- paste0("sample_", seq_along(ids))
expression <- vapply(seq_along(ids), function(i) {
  centers[ids[i], ] + rnorm(ncol(centers), sd = 0.25)
}, numeric(ncol(centers)))
rownames(expression) <- paste0("gene_", seq_len(nrow(expression)))
colnames(expression) <- samples
metadata <- data.frame(
  sample = rev(samples),
  individual = rev(ids),
  stringsAsFactors = FALSE
)

model <- fit_shrinkage_lda(t(expression), ids, shrinkage = 0.2)
scores <- predict_shrinkage_lda(model, t(expression))
stopifnot(is.matrix(scores), nrow(scores) == length(ids), ncol(scores) == 3L)
stopifnot(all(is.finite(scores)))
stopifnot(isTRUE(all.equal(
  unname(scores),
  unname(t(expression) %*% t(model$beta) +
           matrix(model$intercepts, nrow = length(ids), ncol = 3L,
                  byrow = TRUE))
)))

holdout_scores <- matrix(c(10, 9, 0), nrow = 1L,
                         dimnames = list("sample", c("a", "b", "c")))
holdout_threshold <- get(".holdout_threshold",
                         asNamespace("SampleAnnotationLikelihood"))
stopifnot(holdout_threshold(holdout_scores, TRUE, 0.75) == 10)

correction_threshold <- get(".correction_threshold",
                            asNamespace("SampleAnnotationLikelihood"))
simulated <- data.frame(
  top_margin = c(5, 4, 3, 100, 100),
  actually_misannotated = c(TRUE, TRUE, FALSE, FALSE, FALSE),
  agreement_simulated = c(FALSE, TRUE, FALSE, TRUE, TRUE),
  agreement_real = c(TRUE, FALSE, FALSE, TRUE, TRUE)
)
cutoff <- correction_threshold(simulated, 0.9)
stopifnot(cutoff$threshold == 5, cutoff$n_eligible == 3L,
          cutoff$n_retained == 1L, cutoff$coverage == 1/3, cutoff$accuracy == 1)
stopifnot(correction_threshold(simulated, 0.5)$threshold == 4)
simulated$top_margin[2] <- 5
stopifnot(is.infinite(correction_threshold(simulated, 0.9)$threshold),
          is.infinite(correction_threshold(NULL, 0.9)$threshold))
correction_gate <- get(".correction_gate",
                       asNamespace("SampleAnnotationLikelihood"))
correction_gate_fixture <- list(
  threshold = 4, n_eligible = 30L, n_retained = 30L,
  coverage = 1, accuracy = 0.95,
  repeat_accuracy = c(0.90, 0.95),
  repeat_accuracy_range = c(0.90, 0.95)
)
gate_supported <- correction_gate(
  data.frame(ok = TRUE), correction_gate_fixture, 30L,
  0.90, 20L, 0.05
)
stopifnot(gate_supported$status == "supported",
          gate_supported$n_retained_required == 20L)
correction_gate_fixture$repeat_accuracy <- c(0.84, 0.95)
gate_unstable <- correction_gate(
  data.frame(ok = TRUE), correction_gate_fixture, 30L,
  0.90, 20L, 0.05
)
stopifnot(gate_unstable$status == "unreliable")
confident_prediction <- get(".confident_prediction",
                            asNamespace("SampleAnnotationLikelihood"))
stopifnot(identical(confident_prediction(c("a", "b", "b", "b"),
                                         rep("a", 4), c(0, 4, 5, 6), 5),
                    c(TRUE, FALSE, TRUE, TRUE)),
          identical(confident_prediction(c("a", "b"), c("a", "a"),
                                         c(0, 100), Inf),
                    c(TRUE, FALSE)))

progress_messages <- character()
withCallingHandlers(
  result <- check_annotations(expression, metadata, "sample", "individual",
                              progress = TRUE),
  message = function(condition) {
    progress_messages <<- c(progress_messages, conditionMessage(condition))
    invokeRestart("muffleMessage")
  }
)
stopifnot(any(grepl("Leave-one-sample-out models", progress_messages)))
stopifnot(any(grepl("held-out individuals", progress_messages,
                    ignore.case = TRUE)))
stopifnot(any(grepl("Estimated detection errors unavailable|Estimated misannotation rate",
                    progress_messages)))
stopifnot(nrow(result$predictions) == length(ids))
stopifnot(setequal(names(result$predictions),
                   c("sample_id", "annotated_id", "annotation_status",
                     "predicted_id",
                     if (result$unknown_simulation$status == "appears_feasible")
                       "potential_unknown_individual" else character())))
stopifnot(setequal(names(result$detailed_prediction_info),
                   c("sample_id", "annotated_id", "annotated_id_score",
                     "annotation_score_margin", "suspicious", "predicted_id",
                     "predicted_id_score", "predicted_score_margin",
                     "confident_prediction", "unknown_detection_score",
                     "identity_scores")))
stopifnot(!any(result$predictions$annotation_status ==
                 "potential_unknown_individual"))
unknown_records <- result$unknown_simulation$records
unknown_scores <- result$unknown_simulation$identity_scores
stopifnot(nrow(unknown_records) == result$unknown_simulation$n_samples,
          identical(rownames(unknown_scores), unknown_records$sample_id),
          all(unknown_records$annotated_id == ids[match(unknown_records$sample_id, samples)]),
          all(unknown_records$annotated_id != unknown_records$simulated_id),
          all(is.na(unknown_scores[cbind(seq_len(nrow(unknown_scores)),
                                         match(unknown_records$annotated_id, colnames(unknown_scores)))])),
          all(unknown_records$predicted_id ==
                colnames(unknown_scores)[max.col(replace(unknown_scores, is.na(unknown_scores), -Inf),
                                                ties.method = "first")]),
          isTRUE(all.equal(
            unknown_records$simulated_id_score,
            unname(unknown_scores[cbind(seq_len(nrow(unknown_scores)),
                                        match(unknown_records$simulated_id, colnames(unknown_scores)))]))),
          isTRUE(all.equal(unknown_records$top_margin,
                           unname(apply(unknown_scores, 1, function(x) {
                             sorted <- sort(x, decreasing = TRUE)
                             sorted[1] - sorted[2]
                           })))),
          isTRUE(all.equal(unknown_records$annotation_margin,
                           unknown_records$predicted_id_score -
                             unknown_records$simulated_id_score)),
          identical(unknown_records$potential_unknown_individual,
                    unknown_records$nearest_class_distance >
                      result$assessment$thresholds$unknown_distance))
stopifnot(identical(dim(result$detailed_prediction_info$identity_scores),
                    c(length(ids), 3L)))
stopifnot(identical(result$predictions$sample_id, samples))
stopifnot(all(c("misannotation_detection", "identity_recovery",
                "unknown_individual_detection") %in%
              names(result$assessment$feasibility)))
stopifnot("pairwise_swap_detection" %in%
            names(result$mismatch_simulation$metrics))
stopifnot(length(result$assessment$thresholds$annotation_margin) == 1L)
stopifnot(all(is.na(result$predictions$predicted_id[
  !result$detailed_prediction_info$confident_prediction])))
stopifnot(!anyNA(result$detailed_prediction_info$predicted_id))
candidate_status <- result$predictions$annotation_status ==
  "suspicious_with_candidate_correction"
stopifnot(!any(candidate_status &
                 !result$detailed_prediction_info$confident_prediction))
stopifnot(!any(candidate_status))

# Detection is validated on simulated swaps using in-sample repeat estimates.
stopifnot(all(c("recovery_accuracy_misannotated",
                "correction_validation") %in%
              names(result$mismatch_simulation$metrics)))
stopifnot(identical(result$mismatch_simulation$metrics$misannotation_detection$source,
                    "simulated_swaps_in_sample"))
stopifnot(result$mismatch_simulation$metrics$misannotation_detection$n_repeats_validated <= 3L)

detection_verdict <- SampleAnnotationLikelihood:::.detection_verdict
stopifnot(
  detection_verdict(0.8, 0.995, 0.995, TRUE, TRUE) == "appears_feasible",
  detection_verdict(0.907, 0.994, 0.995, TRUE, TRUE) == "below_target",
  detection_verdict(0.7, 0.995, 0.995, TRUE, TRUE) == "below_target",
  detection_verdict(0.8, 0.895, 0.995, TRUE, TRUE) == "below_target",
  detection_verdict(0.699, 0.995, 0.995, TRUE, TRUE) == "unreliable",
  detection_verdict(0.8, 0.894, 0.995, TRUE, TRUE) == "unreliable",
  detection_verdict(0.1, 0.95, 0.95, TRUE, TRUE) == "unreliable",
  detection_verdict(NA_real_, 0.95, 0.95, TRUE, TRUE) == "insufficient_evidence",
  detection_verdict(0.9, 0.95, 0.95, FALSE, TRUE) == "insufficient_evidence",
  detection_verdict(0.9, 0.95, 0.95, TRUE, FALSE) == "insufficient_evidence"
)

estimate_errors <- SampleAnnotationLikelihood:::.estimate_detection_errors
estimate <- estimate_errors(c(rep(TRUE, 12), rep(FALSE, 88)), 0.8, 0.95,
                            "simulated_swaps_in_sample")
stopifnot(estimate$status == "available",
          isTRUE(all.equal(estimate$prevalence, 7 / 75)),
          isTRUE(all.equal(estimate$scenarios$prevalence,
                           7 / 75 + c(-0.025, 0, 0.025))),
          isTRUE(all.equal(estimate$scenarios$expected_false_positives[2], 68 / 15)),
          isTRUE(all.equal(estimate$scenarios$expected_false_negatives[2], 28 / 15)))
boundary <- estimate_errors(rep(FALSE, 100), 0.8, 1, "simulated_swaps_in_sample")
stopifnot(boundary$status == "available",
          identical(boundary$scenarios$prevalence[1], 0))
boundary <- estimate_errors(c(rep(TRUE, 5), rep(FALSE, 95)), 0.8, 0.95,
                            "simulated_swaps_in_sample")
stopifnot(boundary$status == "available", boundary$prevalence == 0)
boundary <- estimate_errors(rep(TRUE, 100), 1, 0.95, "simulated_swaps_in_sample")
stopifnot(boundary$status == "available",
          identical(boundary$scenarios$prevalence[3], 1))
stopifnot(estimate_errors(rep(FALSE, 100), 0.8, 0.95,
                          "simulated_swaps_cross_fitted")$status == "unavailable",
          estimate_errors(rep(FALSE, 100), 0.05, 0.95,
                          "simulated_swaps_in_sample")$status == "unavailable",
          estimate_errors(rep(FALSE, 100), 0.8, NA_real_,
                          "simulated_swaps_in_sample")$status == "unavailable",
          estimate_errors(rep(FALSE, 100), 0.8, 0.95,
                          "all_wrong_identities")$status == "unavailable")
estimate <- result$assessment$estimated_detection_errors
stopifnot(estimate$n_flagged == sum(result$detailed_prediction_info$suspicious),
          estimate$source ==
            result$mismatch_simulation$metrics$misannotation_detection$source)
if (estimate$status == "available") {
  stopifnot(isTRUE(all.equal(
    estimate$prevalence,
    (mean(result$detailed_prediction_info$suspicious) - (1 - estimate$specificity)) /
      (estimate$sensitivity + estimate$specificity - 1)
  )))
}

# Feasibility never overwrites sample statuses.
no_feasibility <- check_annotations(
  expression, metadata, "sample", "individual", progress = FALSE,
  assess_feasibility = FALSE
)
stopifnot(!any(no_feasibility$predictions$annotation_status ==
                 "insufficient_evidence"))
stopifnot(!any(result$predictions$annotation_status == "insufficient_evidence"))

select_threshold <- SampleAnnotationLikelihood:::.select_threshold
ref_negatives <- c(0, 0.1, 0.2, 0.3)
sim_negatives <- c(0, 9, 0, 20, 0, 3)
positives <- c(10, 11, 12, 13, 14, 15)
reference_only <- select_threshold(ref_negatives, positives, 0.95, "upper")
dual <- select_threshold(ref_negatives, positives, 0.95, "upper",
                         additional_negatives = sim_negatives)
stopifnot(mean(sim_negatives <= reference_only) < 0.95,
          mean(ref_negatives <= dual) >= 0.95,
          mean(sim_negatives <= dual) >= 0.95,
          dual == 21,
          select_threshold(ref_negatives, numeric(), 0.95, "upper",
                           additional_negatives = sim_negatives) == 20,
          select_threshold(c(3, 4), numeric(), 0.95, "lower",
                           additional_negatives = c(0, 1)) == 0)

set.seed(12)
diagnostic_result <- check_annotations(
  expression, metadata, "sample", "individual", progress = FALSE,
  diagnostics = TRUE
)
stopifnot(all(c("first_pass", "first_pass_scores", "final_pass",
                "annotation_threshold", "correction", "unknown", "gates") %in%
              names(diagnostic_result$diagnostics)))
stopifnot(identical(
  diagnostic_result$diagnostics$first_pass$sample_id, samples
))
stopifnot(setequal(
  diagnostic_result$assessment$held_out$sample_ids,
  diagnostic_result$diagnostics$first_pass$sample_id[
    diagnostic_result$diagnostics$first_pass$held_out
  ]
))
stopifnot(nrow(diagnostic_result$diagnostics$annotation_threshold) > 0L)
stopifnot("simulated_unchanged_negative" %in%
            diagnostic_result$diagnostics$annotation_threshold$population,
          diagnostic_result$mismatch_simulation$metrics$misannotation_detection$specificity >= 0.95,
          diagnostic_result$mismatch_simulation$metrics$misannotation_detection$simulated_specificity_in_sample >= 0.95)
stopifnot(nrow(diagnostic_result$diagnostics$correction$curve) > 0L,
          is.null(diagnostic_result$diagnostics$abstention))
holdout_reference <- SampleAnnotationLikelihood:::.report_holdout_reference(diagnostic_result)
stopifnot(isTRUE(all.equal(
  unname(quantile(holdout_reference, 0.025, type = 1)),
  diagnostic_result$assessment$thresholds$exclusion_margin
)))

recovery_curves <- SampleAnnotationLikelihood:::.report_recovery_curves(
  data.frame(top_margin = c(1, 2, 3, 4),
             actually_misannotated = c(TRUE, FALSE, FALSE, FALSE),
             agreement_simulated = c(FALSE, FALSE, TRUE, TRUE),
             agreement_real = c(TRUE, FALSE, TRUE, TRUE))
)
full_coverage <- recovery_curves[recovery_curves$x == 1, ]
stopifnot(full_coverage$y[full_coverage$group == "All simulated samples"] == 0.75,
          full_coverage$y[full_coverage$group ==
                            "Swaps and unchanged disagreements"] == 0.5,
          nrow(SampleAnnotationLikelihood:::.report_recovery_curves(NULL)) == 0L)
unchanged <- data.frame(top_margin = c(1, 2),
                        actually_misannotated = FALSE,
                        agreement_simulated = TRUE, agreement_real = TRUE)
stopifnot(all(SampleAnnotationLikelihood:::.report_recovery_curves(unchanged)$group ==
                "All simulated samples"))

summary_fixture <- diagnostic_result
summary_fixture$assessment$thresholds$annotation_margin <- 1
summary_fixture$assessment$thresholds$target_specificity <- 0.995
summary_fixture$mismatch_simulation$records <- data.frame(
  annotation_margin = c(2, 0, 0, 1, 2),
  actually_misannotated = c(TRUE, TRUE, FALSE, FALSE, FALSE)
)
summary_fixture$diagnostics$annotation_threshold <- data.frame(
  population = c("reference_negative", "reference_negative"), margin = c(0, 1)
)
summary_fixture$mismatch_simulation$metrics$misannotation_detection$sensitivity <- 0.907
summary_fixture$mismatch_simulation$metrics$misannotation_detection$simulated_specificity <- 0.994
summary_fixture$mismatch_simulation$metrics$misannotation_detection$source <- "simulated_swaps_in_sample"
summary_fixture$mismatch_simulation$metrics$misannotation_detection$n_repeats_validated <- 3L
summary_fixture$assessment$estimated_detection_errors <- estimate_errors(
  c(rep(TRUE, 12), rep(FALSE, 88)), 0.8, 0.95, "simulated_swaps_in_sample"
)
summary_lines <- SampleAnnotationLikelihood:::.report_detection_summary(summary_fixture)
stopifnot(any(grepl("sensitivity 80%; specificity 99.50%", summary_lines, fixed = TRUE)),
          any(grepl("sensitivity 50.00% (swapped n=2)", summary_lines, fixed = TRUE)),
          any(grepl("simulated specificity 66.67% (unchanged n=3); reference specificity 100.00%",
                    summary_lines, fixed = TRUE)),
          any(grepl("In-sample simulated-swap verdict rates: sensitivity",
                    summary_lines, fixed = TRUE)),
          any(grepl("Estimated misannotation rate:", summary_lines, fixed = TRUE)),
          any(grepl("Projected false positives:", summary_lines, fixed = TRUE)),
          any(grepl("Projected missed misannotations:", summary_lines, fixed = TRUE)),
          any(grepl("not confidence intervals", summary_lines, fixed = TRUE)))
summary_fixture$mismatch_simulation$metrics$misannotation_detection$source <- "simulated_swaps_in_sample"

report_file <- tempfile(fileext = ".pdf")
stopifnot(identical(annotation_report(diagnostic_result, report_file), report_file))
stopifnot(file.exists(report_file), file.info(report_file)$size > 0)
unlink(report_file)
report_file <- tempfile(fileext = ".pdf")
annotation_report(no_feasibility, report_file)
stopifnot(file.exists(report_file), file.info(report_file)$size > 0)
unlink(report_file)
older_result <- no_feasibility
older_result$assessment$estimated_detection_errors <- NULL
report_file <- tempfile(fileext = ".pdf")
annotation_report(older_result, report_file)
stopifnot(file.exists(report_file), file.info(report_file)$size > 0)
unlink(report_file)
unknown_off <- check_annotations(
  expression, metadata, "sample", "individual", progress = FALSE,
  detect_unknown = FALSE, diagnostics = TRUE
)
stopifnot(identical(unknown_off$unknown_simulation$status, "not_assessed"),
          isFALSE(unknown_off$unknown_simulation$enabled),
          is.null(unknown_off$unknown_simulation$records),
          is.null(unknown_off$unknown_simulation$identity_scores),
          !"potential_unknown_individual" %in% names(unknown_off$predictions))
set.seed(73)
unknown_nearest <- check_annotations(
  expression, metadata, "sample", "individual", progress = FALSE,
  diagnostics = TRUE, mismatch_rate = 0.1
)
if (unknown_nearest$assessment$feasibility$unknown_individual_detection == "appears_feasible") {
  stopifnot(identical(
    unknown_nearest$unknown_simulation$records$potential_unknown_individual,
    unknown_nearest$unknown_simulation$records$nearest_class_distance >
      unknown_nearest$assessment$thresholds$unknown_distance
  ))
} else {
  stopifnot(is.na(unknown_nearest$assessment$thresholds$unknown_distance),
            !"potential_unknown_individual" %in% names(unknown_nearest$predictions),
            all(is.na(unknown_nearest$unknown_simulation$records$potential_unknown_individual)))
}
set.seed(74)
grouped_validation <- SampleAnnotationLikelihood:::.unknown_validation(
  rbind(t(expression), t(expression[, 1:4]) + 8),
  c(ids, rep("donor_d", 4)), 0.1, n_folds = 2L
)
grouped_records <- grouped_validation$records
grouped_scores <- grouped_validation$identity_scores
stopifnot(nrow(grouped_records) == grouped_validation$n,
          identical(rownames(grouped_scores), grouped_records$sample_id),
          all(vapply(split(seq_len(nrow(grouped_records)), grouped_records$holdout_group),
                     function(i) {
                       held_classes <- unique(grouped_records$annotated_id[i])
                       all(is.na(grouped_scores[i, held_classes, drop = FALSE])) &&
                         all(!grouped_records$simulated_id[i] %in% held_classes)
                     }, logical(1))))
no_unknown <- check_annotations(
  expression[, ids != "donor_c"], metadata[metadata$individual != "donor_c", ],
  "sample", "individual", progress = FALSE, mismatch_rate = 0.1
)
stopifnot(identical(no_unknown$unknown_simulation$status,
                    "insufficient_evidence"),
          is.null(no_unknown$unknown_simulation$records),
          is.null(no_unknown$unknown_simulation$identity_scores),
          no_unknown$unknown_simulation$n_samples == 0L)
report_file <- tempfile(fileext = ".pdf")
annotation_report(unknown_off, report_file)
stopifnot(file.exists(report_file), file.info(report_file)$size > 0)
unlink(report_file)
curve <- SampleAnnotationLikelihood:::.report_rate_curve(
  c(1, 2, 2, 4), c(0, 1, 2, 3), 2
)
at_cutoff <- curve[curve$x == 2, ]
stopifnot(at_cutoff$rate[at_cutoff$metric == "Sensitivity"] == 0.25,
          at_cutoff$rate[at_cutoff$metric == "Specificity"] == 0.75)
curve <- SampleAnnotationLikelihood:::.report_rate_curve(
  c(1, 2, 2, 4), c(0, 1, 2, 3), 2, "lower"
)
at_cutoff <- curve[curve$x == 2, ]
stopifnot(at_cutoff$rate[at_cutoff$metric == "Sensitivity"] == 0.25,
          at_cutoff$rate[at_cutoff$metric == "Specificity"] == 0.5)
report_file <- tempfile(fileext = ".pdf")
set.seed(123)
seed_before <- .Random.seed
annotation_report(diagnostic_result, report_file)
stopifnot(identical(seed_before, .Random.seed))
pdf_bytes <- readBin(report_file, "raw", n = file.info(report_file)$size)
stopifnot(length(grepRaw(charToRaw("/Type /Page "), pdf_bytes, fixed = TRUE,
                         all = TRUE)) == 2L)
unlink(report_file)

cv_progress_messages <- character()
withCallingHandlers(
  cv_result <- check_annotations(expression, metadata, "sample", "individual",
                                 cv_folds = 3L, progress = TRUE),
  message = function(condition) {
    cv_progress_messages <<- c(cv_progress_messages,
                               conditionMessage(condition))
    invokeRestart("muffleMessage")
  }
)
stopifnot(any(grepl("stratified 3-fold CV", cv_progress_messages)))
stopifnot(any(grepl("Cross-validation folds: 3/3", cv_progress_messages)))
stopifnot(identical(dim(cv_result$detailed_prediction_info$identity_scores),
                    c(length(ids), 3L)))
stopifnot(all(is.finite(cv_result$detailed_prediction_info$identity_scores)))
stopifnot(inherits(
  try(check_annotations(expression, metadata, "sample", "individual",
                         cv_folds = 5L), silent = TRUE),
  "try-error"
))

bad_metadata <- metadata
bad_metadata$sample[1L] <- "not_a_sample"
stopifnot(inherits(
  try(check_annotations(expression, bad_metadata, "sample", "individual"),
       silent = TRUE),
  "try-error"
))

stopifnot(result$mismatch_simulation$summary$repeats == 3L)
stopifnot(result$mismatch_simulation$summary$target_rate == 0.1)
for (disabled_rate in list(0, NULL)) {
  stopifnot(inherits(
    try(check_annotations(
      expression, metadata, "sample", "individual", progress = FALSE,
      mismatch_rate = disabled_rate, detect_unknown = FALSE
    ), silent = TRUE),
    "try-error"
  ))
}
set.seed(12)
held_zero <- check_annotations(
  expression, metadata, "sample", "individual", progress = FALSE,
  mismatch_rate = "held_out", mismatch_repeats = 1, detect_unknown = FALSE
)
stopifnot(held_zero$assessment$held_out$n_confidently_misassigned == 0L,
          held_zero$mismatch_simulation$summary$target_rate == 0,
          held_zero$mismatch_simulation$summary$rate_mode == "held_out",
          sum(held_zero$mismatch_simulation$records$actually_misannotated) == 2L,
          held_zero$mismatch_simulation$summary$actual_rate ==
            mean(held_zero$mismatch_simulation$records$actually_misannotated))
for (invalid in list("invalid", NA_character_, -0.1, 1.1, NA_real_,
                     c(0.1, 0.2), numeric())) {
  stopifnot(inherits(try(
    check_annotations(expression, metadata, "sample", "individual",
                      progress = FALSE, mismatch_rate = invalid),
    silent = TRUE), "try-error"))
}
single <- check_annotations(expression, metadata, "sample", "individual",
                            progress = FALSE, mismatch_repeats = 1L)
stopifnot(single$mismatch_simulation$summary$repeats == 1L)
stopifnot(inherits(
  try(check_annotations(expression, metadata, "sample", "individual",
                        progress = FALSE, mismatch_repeats = 0),
      silent = TRUE),
  "try-error"
))

scrambled <- metadata
scrambled$individual <- rep(c("donor_a", "donor_b", "donor_c"), 4)
stopped <- tryCatch(
  check_annotations(expression, scrambled, "sample", "individual",
                    progress = FALSE, mismatch_rate = 0.1, detect_unknown = FALSE),
  error = function(e) e
)
stopifnot(inherits(stopped, "error"),
          grepl("below min_agreement \\(60.0%\\)", conditionMessage(stopped)))
stopped <- tryCatch(
  check_annotations(expression, scrambled, "sample", "individual",
                    progress = FALSE, min_agreement = 0.9,
                    mismatch_rate = 0.1, detect_unknown = FALSE),
  error = function(e) e
)
stopifnot(inherits(stopped, "error"),
          grepl("below min_agreement \\(90.0%\\)", conditionMessage(stopped)))
set.seed(2)
boundary_expr <- matrix(rnorm(40), nrow = 4)
colnames(boundary_expr) <- paste0("boundary_", seq_len(10))
boundary_meta <- data.frame(sample = colnames(boundary_expr),
                            individual = rep(c("a", "b"), each = 5))
boundary <- suppressWarnings(check_annotations(
  boundary_expr, boundary_meta, "sample", "individual", progress = FALSE,
  mismatch_rate = 0.1, detect_unknown = FALSE
))
stopifnot(boundary$assessment$first_pass$agreement == 0.6)
warning_at_boundary <- tryCatch(
  check_annotations(boundary_expr, boundary_meta, "sample", "individual",
                    progress = FALSE, mismatch_rate = 0.1, detect_unknown = FALSE),
  warning = function(w) w
)
stopifnot(inherits(warning_at_boundary, "warning"),
          grepl("below 75%", conditionMessage(warning_at_boundary)))
stopifnot(inherits(try(
  check_annotations(boundary_expr, boundary_meta, "sample", "individual",
                    progress = FALSE, min_agreement = 0.61,
                    mismatch_rate = 0.1, detect_unknown = FALSE),
  silent = TRUE), "try-error"))
for (invalid in list(-0.1, 1.01, NA_real_, Inf, numeric(), c(0, 1))) {
  stopifnot(inherits(try(
    check_annotations(expression, metadata, "sample", "individual",
                      progress = FALSE, min_agreement = invalid),
    silent = TRUE), "try-error"))
}

# Held-out samples remain scored and use the same cutoff as every other sample.
set.seed(3)
K <- 6; n <- 5
true_ids <- rep(paste0("d", 1:K), each = n)
cent <- diag(K) * 4
X <- vapply(seq_along(true_ids), function(i) {
  cent[match(true_ids[i], paste0("d", 1:K)), ] + rnorm(K, sd = 0.3)
}, numeric(K))
colnames(X) <- paste0("s", seq_along(true_ids))
rownames(X) <- paste0("g", 1:K)
obs_ids <- true_ids
obs_ids[2:5] <- "d2"; obs_ids[c(6, 11)] <- "d1"
set.seed(4)
held_result <- check_annotations(
  X, data.frame(sample = colnames(X), individual = obs_ids), "sample",
  "individual", cv_folds = NULL, min_agreement = 0, progress = FALSE,
  mismatch_repeats = 2, margin_coverage = 0, detect_unknown = FALSE
)
sim_records <- held_result$mismatch_simulation$records
selected <- with(sim_records,
                 actually_misannotated | simulated_id != predicted_id)
retained <- selected &
  sim_records$top_margin >= held_result$assessment$thresholds$correction_margin
correction_calibration <- held_result$assessment$correction_gate
stopifnot(correction_calibration$n_eligible == sum(selected),
          correction_calibration$n_retained == sum(retained))
if (any(retained)) {
  stopifnot(correction_calibration$accuracy ==
              mean(sim_records$agreement_real[retained]),
            correction_calibration$accuracy >= held_result$assessment$settings$min_accuracy)
}
stopifnot(!is.null(held_result$assessment$correction_gate),
          identical(held_result$assessment$correction_gate$n_retained_required, 20L))
candidate_status <- held_result$predictions$annotation_status ==
  "suspicious_with_candidate_correction"
stopifnot(all(held_result$detailed_prediction_info$predicted_score_margin[
  candidate_status] >= held_result$assessment$thresholds$correction_margin))
sim <- sim_records
proposed <- sim$annotation_margin > held_result$assessment$thresholds$annotation_margin &
  sim$top_margin >= held_result$assessment$thresholds$correction_margin &
  sim$simulated_id != sim$predicted_id
stopifnot(held_result$mismatch_simulation$metrics$correction_validation$n_proposed == sum(proposed))
if (any(proposed)) {
  stopifnot(held_result$mismatch_simulation$metrics$correction_validation$precision ==
              mean(sim$agreement_real[proposed]))
}
stopifnot(held_result$assessment$feasibility$identity_recovery ==
            switch(held_result$assessment$correction_gate$status,
                   supported = "appears_feasible",
                   insufficient_evidence = "insufficient_evidence",
                   unreliable = "unreliable"))
stopifnot(inherits(
  try(check_annotations(
    X, data.frame(sample = colnames(X), individual = obs_ids),
    "sample", "individual", progress = FALSE,
    mismatch_rate = 0, detect_unknown = FALSE
  ), silent = TRUE),
  "try-error"
))
set.seed(4)
unknown_gated <- check_annotations(
  X, data.frame(sample = colnames(X), individual = obs_ids), "sample",
  "individual", min_agreement = 0, progress = FALSE, mismatch_repeats = 2,
  margin_coverage = 0, detect_unknown = TRUE,
  min_correction_samples = 1L, correction_repeat_tolerance = 1
)
up <- unknown_gated$predictions
stopifnot(unknown_gated$assessment$feasibility$identity_recovery == "appears_feasible",
          all(up$potential_unknown_individual %in% c(TRUE, FALSE, NA)))
if (unknown_gated$assessment$feasibility$unknown_individual_detection == "appears_feasible") {
  stopifnot(all(up$potential_unknown_individual %in% c(TRUE, FALSE)))
} else {
  stopifnot(all(is.na(up$potential_unknown_individual)),
            is.na(unknown_gated$assessment$thresholds$unknown_distance))
}
expected_candidates <- unknown_gated$detailed_prediction_info$suspicious &
  unknown_gated$detailed_prediction_info$confident_prediction &
  up$predicted_id != up$annotated_id &
  unknown_gated$assessment$correction_gate$status == "supported"
candidate_status <- up$annotation_status ==
  "suspicious_with_candidate_correction"
stopifnot(identical(candidate_status, expected_candidates))
hp <- held_result$predictions
expected_candidates <- held_result$detailed_prediction_info$suspicious &
  held_result$detailed_prediction_info$confident_prediction &
  hp$predicted_id != hp$annotated_id &
  held_result$assessment$correction_gate$status == "supported"
candidate_status <- hp$annotation_status ==
  "suspicious_with_candidate_correction"
stopifnot(identical(candidate_status, expected_candidates))
usim <- unknown_gated$mismatch_simulation$records
mad_proposed <- usim$annotation_margin > unknown_gated$assessment$thresholds$annotation_margin &
  usim$top_margin >= unknown_gated$assessment$thresholds$correction_margin &
  usim$simulated_id != usim$predicted_id
stopifnot(unknown_gated$mismatch_simulation$metrics$correction_validation$n_proposed ==
            sum(mad_proposed))
dp <- held_result$predictions
set.seed(4)
held_rate_result <- check_annotations(
  X, data.frame(sample = colnames(X), individual = obs_ids), "sample",
  "individual", cv_folds = NULL, min_agreement = 0, progress = FALSE,
  mismatch_repeats = 2, margin_coverage = 0, detect_unknown = FALSE,
  mismatch_rate = "held_out"
)
held_rate <- held_rate_result$assessment$held_out$fraction
stopifnot(held_rate > 0,
          held_rate_result$mismatch_simulation$summary$target_rate == held_rate,
          held_rate_result$mismatch_simulation$summary$actual_rate ==
            mean(held_rate_result$mismatch_simulation$records$actually_misannotated))
set.seed(4)
fixed_rate_result <- check_annotations(
  X, data.frame(sample = colnames(X), individual = obs_ids), "sample",
  "individual", cv_folds = NULL, min_agreement = 0, progress = FALSE,
  mismatch_repeats = 2, margin_coverage = 0, detect_unknown = FALSE,
  mismatch_rate = held_rate
)
stopifnot(identical(held_rate_result$mismatch_simulation$records,
                    fixed_rate_result$mismatch_simulation$records))
stopifnot(identical(dp$sample_id, colnames(X)))
stopifnot(!("refit_clean" %in% names(formals(check_annotations))))
stopifnot(!("covariate_col" %in% names(formals(check_annotations))))
stopifnot(setequal(names(result),
                   c("predictions", "detailed_prediction_info",
                     "assessment", "mismatch_simulation",
                     "unknown_simulation")))
detail <- held_result$detailed_prediction_info
stopifnot(
          length(held_result$assessment$held_out$sample_ids) > 0L,
          all(detail$sample_id == dp$sample_id),
          identical(detail$suspicious,
                    detail$annotation_score_margin >
                      held_result$assessment$thresholds$annotation_margin))
clean_counts <- table(detail$annotated_id[
  !detail$sample_id %in% held_result$assessment$held_out$sample_ids])
simulation_ids <- detail$sample_id[
  !detail$sample_id %in% held_result$assessment$held_out$sample_ids &
    detail$annotated_id %in% names(clean_counts)[clean_counts >= 2L]]
miss_records <- held_result$mismatch_simulation$records
stopifnot(all(vapply(split(miss_records$sample_id,
                           miss_records$repeat_id),
                     function(ids) setequal(ids, simulation_ids), logical(1))))
metrics <- held_result$mismatch_simulation$metrics$misannotation_detection
stopifnot(identical(held_result$assessment$feasibility$misannotation_detection,
                    if (metrics$sensitivity >= 0.8 &&
                        metrics$simulated_specificity >= 0.95) {
                      "appears_feasible"
                    } else if (metrics$sensitivity < 0.7 - 16 * .Machine$double.eps ||
                               metrics$simulated_specificity < 0.85 - 16 * .Machine$double.eps) {
                      "unreliable"
                    } else "below_target"))
set.seed(2)
single_held <- check_annotations(
  X, data.frame(sample = colnames(X), individual = obs_ids), "sample",
  "individual", min_agreement = 0, progress = FALSE, mismatch_repeats = 1,
  margin_coverage = 0, detect_unknown = FALSE
)
single_metrics <- single_held$mismatch_simulation$metrics$misannotation_detection
stopifnot(identical(single_metrics$source, "simulated_swaps_in_sample"),
          identical(single_metrics$simulated_specificity,
                    single_metrics$simulated_specificity_in_sample))
set.seed(2)
stopifnot(inherits(
  try(check_annotations(
    X, data.frame(sample = colnames(X), individual = obs_ids), "sample",
    "individual", min_agreement = 0, progress = FALSE, mismatch_rate = 0,
    margin_coverage = 0, detect_unknown = FALSE
  ), silent = TRUE),
  "try-error"
))
