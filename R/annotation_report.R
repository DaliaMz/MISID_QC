utils::globalVariables(c("x", "y", "rate", "metric", "group", "held",
                         "annotation_margin"))

.report_rate_curve <- function(positives, negatives, cutoff, direction = "upper") {
  positives <- sort(positives[is.finite(positives)])
  negatives <- sort(negatives[is.finite(negatives)])
  values <- sort(unique(c(positives, negatives, cutoff[is.finite(cutoff)])))
  if (!length(values)) {
    return(data.frame(x = numeric(), rate = numeric(), metric = character()))
  }
  span <- max(diff(range(values)), abs(values), 1)
  thresholds <- sort(unique(c(
    values,
    min(values) - span * 0.01,
    max(values) + span * 0.01
  )))
  if (length(thresholds) > 400L) {
    thresholds <- sort(unique(c(
      thresholds[unique(round(seq(1, length(thresholds), length.out = 400L)))],
      cutoff[is.finite(cutoff)]
    )))
  }
  fraction <- function(v, lower) {
    if (!length(v)) return(rep(NA_real_, length(thresholds)))
    if (lower) {
      findInterval(thresholds, v, left.open = TRUE) / length(v)
    } else {
      1 - findInterval(thresholds, v) / length(v)
    }
  }
  lower <- identical(direction, "lower")
  sensitivity <- fraction(positives, lower)
  specificity <- 1 - fraction(negatives, lower)
  data.frame(
    x = rep(thresholds, 2L),
    rate = c(sensitivity, specificity),
    metric = rep(c("Sensitivity", "Specificity"), each = length(thresholds))
  )
}

.report_holdout_reference <- function(result) {
  first <- result$diagnostics$first_pass
  scores <- result$diagnostics$first_pass_scores
  if (is.null(first) || is.null(scores)) return(numeric())
  scores <- scores[first$correct, , drop = FALSE]
  if (!nrow(scores)) return(numeric())
  top <- cbind(seq_len(nrow(scores)), max.col(scores, ties.method = "first"))
  margins <- scores[top] - scores
  margins[top] <- NA_real_
  as.vector(margins[!is.na(margins)])
}

.report_recovery_curves <- function(simulation) {
  empty <- data.frame(x = numeric(), y = numeric(), group = character())
  if (is.null(simulation) || !nrow(simulation)) return(empty)
  eligible <- simulation$actually_misannotated |
    !simulation$agreement_simulated
  curve <- function(keep, label) {
    if (!any(keep)) return(empty)
    risk <- .risk_coverage(
      simulation$top_margin[keep],
      simulation$agreement_simulated[keep],
      simulation$agreement_real[keep]
    )
    data.frame(x = risk$coverage, y = risk$agreement_real, group = label)
  }
  rbind(
    curve(rep(TRUE, nrow(simulation)), "All simulated samples"),
    curve(eligible, "Swaps and unchanged disagreements")
  )
}

.report_detection_summary <- function(result) {
  sim <- result$mismatch_simulation
  det <- result$performance$misannotation_detection
  cutoff <- result$thresholds$annotation_margin
  positives <- if (is.null(sim)) numeric() else
    sim$annotation_margin[sim$actually_misannotated]
  negatives <- if (is.null(sim)) numeric() else
    sim$annotation_margin[!sim$actually_misannotated]
  annotation <- result$diagnostics$annotation_threshold
  reference <- if (is.null(annotation)) numeric() else
    annotation$margin[annotation$population == "reference_negative"]
  pct <- function(x) {
    if (length(x) != 1L || !is.finite(x)) "not available"
    else sprintf("%.2f%%", 100 * x)
  }
  flagged_rate <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x) || length(cutoff) != 1L || is.na(cutoff)) return(NA_real_)
    mean(x > cutoff)
  }
  c(
    sprintf("Detection targets: sensitivity 80%%; specificity %s.",
            pct(result$thresholds$target_specificity)),
    sprintf("In-sample at cutoff %s: sensitivity %s (swapped n=%d);",
            format(cutoff, digits = 4), pct(flagged_rate(positives)),
            sum(is.finite(positives))),
    sprintf("simulated specificity %s (unchanged n=%d); reference specificity %s.",
            pct(1 - flagged_rate(negatives)), sum(is.finite(negatives)),
            pct(1 - flagged_rate(reference))),
    sprintf("In-sample simulated-swap verdict rates: sensitivity %s; simulated specificity %s.",
            pct(det$sensitivity), pct(det$simulated_specificity)),
    "Rows may reuse samples across repeats; pre-swap labels are assumed correct.",
    "Estimated errors using the simulated verdict rates above:",
    .format_detection_error_estimate(result$performance$estimated_detection_errors)
  )
}

#' Write a printable annotation QC report
#'
#' Writes a two-page report covering dataset-level sample outcomes, model
#' feasibility, reference-set construction, misannotation detection, identity
#' recovery, and unknown detection. Set `diagnostics = TRUE` in
#' [check_annotations()] for detailed holdout and calibration plots.
#'
#' Internal validation uses simulated errors and is not ground truth or a
#' sample-level probability. Estimated detection errors are exploratory
#' projections, not confidence intervals.
#'
#' @param result A result from [check_annotations()].
#' @param file Path to the PDF to create.
#' @return The PDF path, invisibly.
#' @export
annotation_report <- function(result, file = "annotation_report.pdf") {
  if (!is.list(result) || !is.data.frame(result$predictions) ||
      is.null(result$calibration) || is.null(result$held_out) ||
      is.null(result$performance) || is.null(result$thresholds)) {
    stop("result must be an output from check_annotations().")
  }
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
    stop("file must be a non-empty PDF path.")
  }

  p <- result$predictions
  diag <- result$diagnostics
  sim <- result$mismatch_simulation
  det <- result$performance$misannotation_detection
  unknown <- if (is.null(diag)) NULL else diag$unknown
  first <- if (is.null(diag)) NULL else diag$first_pass

  safe_value <- function(value, digits = 1) {
    if (length(value) != 1L || is.na(value) || !is.finite(value)) {
      return("Not available")
    }
    format(value, digits = digits, trim = TRUE, scientific = FALSE)
  }
  pct <- function(value, digits = 1) {
    if (length(value) != 1L || is.na(value) || !is.finite(value)) {
      return("Not available")
    }
    sprintf(paste0("%.", digits, "f%%"), 100 * value)
  }
  verdict_title <- function(name) {
    if (is.null(result$feasibility) || is.null(result$feasibility[[name]])) {
      return("Not assessed")
    }
    value <- result$feasibility[[name]]
    if (!is.character(value) || length(value) != 1L || is.na(value)) {
      return("Not assessed")
    }
    words <- strsplit(value, "_", fixed = TRUE)[[1]]
    words <- words[nzchar(words)]
    if (!length(words)) return("Not assessed")
    paste(toupper(substr(words, 1, 1)), tolower(substr(words, 2, nchar(words))),
          sep = "", collapse = " ")
  }
  bool_column <- function(name) {
    if (!name %in% names(p)) return(rep(FALSE, nrow(p)))
    value <- p[[name]]
    value[is.na(value)] <- FALSE
    as.logical(value)
  }

  suspicious <- bool_column("suspicious")
  unknown_flag <- bool_column("potential_unknown_individual")
  candidate <- if ("candidate_correction" %in% names(p)) {
    !is.na(p$candidate_correction)
  } else rep(FALSE, nrow(p))
  weak_disagreement <- if ("annotation_status" %in% names(p)) {
    p$annotation_status == "weak_disagreement"
  } else {
    !suspicious & candidate == FALSE & p$predicted_id != p$observed_id
  }
  no_evidence <- if ("annotation_status" %in% names(p)) {
    p$annotation_status == "no_evidence_of_incorrect_annotation"
  } else {
    !suspicious & candidate == FALSE & p$predicted_id == p$observed_id
  }
  no_reliable <- if ("annotation_status" %in% names(p)) {
    p$annotation_status == "suspicious_without_reliable_alternative"
  } else {
    suspicious & candidate == FALSE
  }
  no_evidence_count <- sum(no_evidence)
  weak_disagreement_count <- sum(weak_disagreement)
  candidate_count <- sum(candidate)
  no_reliable_count <- sum(no_reliable)
  inspect_count <- sum(suspicious | unknown_flag | candidate)

  grDevices::pdf(file, width = 8.3, height = 11.7, onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)

  navy <- "#26384A"
  muted <- "#8A9BAA"
  border <- "#CBD5DE"
  teal <- "#4B8791"
  orange <- "#C66A32"
  red <- "#A64F4F"

  draw_header <- function(page, title, subtitle) {
    grid::grid.text("SAMPLE ANNOTATION QC",
                    x = 0.055, y = 0.968, hjust = 0,
                    gp = grid::gpar(fontsize = 8, fontface = "bold", col = teal))
    grid::grid.text(paste0(page, "/2"),
                    x = 0.945, y = 0.968, hjust = 1,
                    gp = grid::gpar(fontsize = 8, col = muted))
    grid::grid.text(title,
                    x = 0.055, y = 0.914, hjust = 0,
                    gp = grid::gpar(fontsize = 22, fontface = "bold", col = navy))
    grid::grid.text(subtitle,
                    x = 0.055, y = 0.872, hjust = 0,
                    gp = grid::gpar(fontsize = 8.5, col = muted))
  }
  section_box <- function(bottom, top) {
    grid::grid.rect(x = 0.5, y = (bottom + top) / 2,
                    width = 0.89, height = top - bottom,
                    gp = grid::gpar(fill = "#FFFFFF", col = NA))
  }
  section_title <- function(number, title, y) {
    grid::grid.text(number,
                    x = 0.075, y = y, hjust = 0,
                    gp = grid::gpar(fontsize = 11, fontface = "bold", col = teal))
    grid::grid.text(title,
                    x = 0.105, y = y, hjust = 0,
                    gp = grid::gpar(fontsize = 11, fontface = "bold", col = navy))
  }
  verdict_color <- function(label) {
    if (grepl("feasible", label, ignore.case = TRUE)) teal
    else if (grepl("unreliable|insufficient|not assessed", label,
                   ignore.case = TRUE)) red
    else orange
  }

  grid::grid.newpage()
  draw_header(1, "Annotation results",
              "Dataset-level summary  /  Individual identity")

  card <- function(x1, x2, value, label) {
    grid::grid.rect(x = (x1 + x2) / 2, y = 0.755,
                    width = x2 - x1, height = 0.105,
                    gp = grid::gpar(fill = "#FFFFFF", col = NA))
    grid::grid.text(value,
                    x = x1 + 0.018, y = 0.782, hjust = 0,
                    gp = grid::gpar(fontsize = 20, fontface = "bold", col = navy))
    grid::grid.text(label,
                    x = x1 + 0.018, y = 0.735, hjust = 0,
                    gp = grid::gpar(fontsize = 8.5, col = muted))
  }
  card(0.055, 0.345, format(nrow(p), big.mark = ","), "Samples")
  card(0.365, 0.655,
       pct(result$calibration$first_pass_agreement),
       "First-pass agreement")
  card(0.675, 0.945,
       format(inspect_count, big.mark = ","),
       "Samples to inspect")

  section_box(0.520, 0.682)
  section_title("01", "Model feasibility", 0.650)
  held_count <- if (!is.null(result$held_out$n_confidently_misassigned)) {
    result$held_out$n_confidently_misassigned
  } else 0L
  held_fraction <- if (nrow(p) > 0L) held_count / nrow(p) else NA_real_
  grid::grid.text(paste0(format(held_count, big.mark = ","), " / ",
                         format(nrow(p), big.mark = ","),
                         " held out"),
                  x = 0.925, y = 0.650, hjust = 1,
                  gp = grid::gpar(fontsize = 8.2, fontface = "bold", col = navy))
  grid::grid.text(paste0(pct(held_fraction), " of samples"),
                  x = 0.925, y = 0.630, hjust = 1,
                  gp = grid::gpar(fontsize = 7.0, col = muted))
  grid::grid.text("Task", x = 0.075, y = 0.616,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text("Performance", x = 0.400, y = 0.616,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text("Verdict", x = 0.925, y = 0.616, hjust = 1,
                  gp = grid::gpar(fontsize = 7.2, col = muted))

  det_sensitivity <- if (is.null(det) || is.null(det$sensitivity)) NA_real_ else det$sensitivity
  det_specificity <- if (is.null(det) || is.null(det$simulated_specificity)) NA_real_ else det$simulated_specificity
  unknown_metrics <- result$performance$unknown_individual_detection
  unknown_sensitivity <- if (is.null(unknown_metrics) || is.null(unknown_metrics$sensitivity)) NA_real_ else unknown_metrics$sensitivity
  unknown_specificity <- if (is.null(unknown_metrics) || is.null(unknown_metrics$specificity)) NA_real_ else unknown_metrics$specificity
  correction_accuracy <- if (!is.null(result$calibration$correction_margin) &&
                             !is.null(result$calibration$correction_margin$accuracy)) {
    result$calibration$correction_margin$accuracy
  } else NA_real_
  draw_model_row <- function(y, task, performance, name) {
    label <- verdict_title(name)
    grid::grid.text(task, x = 0.075, y = y, hjust = 0,
                    gp = grid::gpar(fontsize = 8.2, col = navy))
    grid::grid.text(performance, x = 0.400, y = y, hjust = 0,
                    gp = grid::gpar(fontsize = 8.2, col = navy))
    grid::grid.text(label, x = 0.925, y = y, hjust = 1,
                    gp = grid::gpar(fontsize = 8.2, fontface = "bold",
                                    col = verdict_color(label)))
  }
  draw_model_row(0.578, "Misannotation detection",
                 paste0(pct(det_sensitivity), " sens. / ", pct(det_specificity), " spec."),
                 "misannotation_detection")
  draw_model_row(0.554, "Identity recovery",
                 paste0(pct(correction_accuracy), " filtered accuracy"),
                 "identity_recovery")
  draw_model_row(0.530, "Unknown detection",
                 paste0(pct(unknown_sensitivity), " sens. / ", pct(unknown_specificity), " spec."),
                 "unknown_individual_detection")

  estimate <- result$performance$estimated_detection_errors
  estimate_center <- fp_center <- missed_center <- NA_real_
  estimate_low <- estimate_high <- fp_low <- fp_high <- NA_real_
  missed_low <- missed_high <- NA_real_
  if (!is.null(estimate) && identical(estimate$status, "available") &&
      !is.null(estimate$scenarios) && nrow(estimate$scenarios) >= 3L) {
    center_row <- estimate$scenarios[estimate$scenarios$scenario == "estimate", ,
                                     drop = FALSE]
    if (nrow(center_row)) {
      estimate_center <- center_row$prevalence
      fp_center <- center_row$expected_false_positives
      missed_center <- center_row$expected_false_negatives
    }
    estimate_low <- min(estimate$scenarios$prevalence)
    estimate_high <- max(estimate$scenarios$prevalence)
    fp_low <- min(estimate$scenarios$expected_false_positives)
    fp_high <- max(estimate$scenarios$expected_false_positives)
    missed_low <- min(estimate$scenarios$expected_false_negatives)
    missed_high <- max(estimate$scenarios$expected_false_negatives)
  }
  grid::grid.text("Estimated misannotation rate", x = 0.300, y = 0.482,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text("Projected false positives", x = 0.540, y = 0.482,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text("Projected missed errors", x = 0.785, y = 0.482,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text(if (is.finite(estimate_center)) pct(estimate_center) else "Not available",
                  x = 0.300, y = 0.458,
                  gp = grid::gpar(fontsize = 15, fontface = "bold", col = navy))
  grid::grid.text(if (is.finite(fp_center)) safe_value(fp_center, 1) else "Not available",
                  x = 0.540, y = 0.458,
                  gp = grid::gpar(fontsize = 15, fontface = "bold", col = navy))
  grid::grid.text(if (is.finite(missed_center)) safe_value(missed_center, 1) else "Not available",
                  x = 0.785, y = 0.458,
                  gp = grid::gpar(fontsize = 15, fontface = "bold", col = navy))
  grid::grid.text(if (is.finite(estimate_low) && is.finite(estimate_high))
                    paste0(pct(estimate_low), "-", pct(estimate_high))
                  else "Range not available",
                  x = 0.300, y = 0.434,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text(if (is.finite(fp_low) && is.finite(fp_high))
                    paste0(safe_value(fp_low, 1), "-", safe_value(fp_high, 1))
                  else "Range not available",
                  x = 0.540, y = 0.434,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text(if (is.finite(missed_low) && is.finite(missed_high))
                    paste0(safe_value(missed_low, 1), "-", safe_value(missed_high, 1))
                  else "Range not available",
                  x = 0.785, y = 0.434,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text("Exploratory projections; ranges reflect assumed misannotation rates, not confidence intervals.",
                  x = 0.300, y = 0.412, hjust = 0,
                  gp = grid::gpar(fontsize = 6.8, col = muted))

  section_box(0.150, 0.390)
  section_title("02", "Sample outcomes", 0.358)
  total_status <- no_evidence_count + weak_disagreement_count +
    candidate_count + no_reliable_count
  widths <- if (total_status > 0L) {
    c(no_evidence_count, weak_disagreement_count,
      candidate_count, no_reliable_count) /
      total_status * 0.850
  } else c(0.850, 0, 0, 0)
  colors <- c(teal, "#9EB4C2", "#C4A43A", orange)
  start <- 0.075
  for (i in seq_len(4)) {
    if (widths[i] > 0) {
      grid::grid.rect(x = start + widths[i] / 2, y = 0.306,
                      width = widths[i], height = 0.032,
                      gp = grid::gpar(fill = colors[i], col = NA))
      start <- start + widths[i]
    }
  }
  grid::grid.text(format(no_evidence_count, big.mark = ","),
                  x = 0.075, y = 0.278, hjust = 0,
                  gp = grid::gpar(fontsize = 11, fontface = "bold", col = teal))
  grid::grid.text("No evidence of incorrect annotation",
                  x = 0.075, y = 0.248, hjust = 0,
                  gp = grid::gpar(fontsize = 7.4, col = navy))
  grid::grid.text(format(weak_disagreement_count, big.mark = ","),
                  x = 0.350, y = 0.278, hjust = 0.5,
                  gp = grid::gpar(fontsize = 11, fontface = "bold", col = "#9EB4C2"))
  grid::grid.text("Weak disagreement",
                  x = 0.350, y = 0.248, hjust = 0.5,
                  gp = grid::gpar(fontsize = 7.4, col = navy))
  grid::grid.text(format(candidate_count, big.mark = ","),
                  x = 0.625, y = 0.278, hjust = 0.5,
                  gp = grid::gpar(fontsize = 11, fontface = "bold", col = "#A68A32"))
  grid::grid.text("Suspicious (candidate correction)",
                  x = 0.625, y = 0.248, hjust = 0.5,
                  gp = grid::gpar(fontsize = 7.4, col = navy))
  grid::grid.text(format(no_reliable_count, big.mark = ","),
                  x = 0.925, y = 0.278, hjust = 1,
                  gp = grid::gpar(fontsize = 11, fontface = "bold", col = orange))
  grid::grid.text("Suspicious (no suggested correction)",
                  x = 0.925, y = 0.248, hjust = 1,
                  gp = grid::gpar(fontsize = 7.4, col = navy))
  grid::grid.text("Unknown flags are separate, may overlap, and block candidate corrections.",
                  x = 0.075, y = 0.205, hjust = 0,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  grid::grid.text("Internal simulations assume pre-swap labels are correct; candidate corrections require independent review.",
                  x = 0.055, y = 0.035, hjust = 0,
                  gp = grid::gpar(fontsize = 7.2, col = muted))

  # Page 2
  grid::grid.newpage()
  draw_header(2, "Calibration diagnostics",
              "Performance on internal simulations  /  Dataset-specific decision thresholds")
  plot_theme <- ggplot2::theme_classic(base_size = 7) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.key.size = grid::unit(0.32, "lines"),
      legend.text = ggplot2::element_text(size = 6),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#6E7F8D"),
      axis.text = ggplot2::element_text(size = 6, colour = navy),
      axis.title = ggplot2::element_text(size = 7, colour = navy)
    )
  draw_calibration_panel <- function(bottom, top, letter, title, panel_verdict,
                                     plot, metric_items) {
    section_box(bottom, top)
    grid::grid.text(paste0(letter, " "),
                    x = 0.075, y = top - 0.024, hjust = 0,
                    gp = grid::gpar(fontsize = 10.5, fontface = "bold", col = navy))
    grid::grid.text(title,
                    x = 0.095, y = top - 0.024, hjust = 0,
                    gp = grid::gpar(fontsize = 10.5, fontface = "bold", col = navy))
    grid::grid.text(panel_verdict,
                    x = 0.925, y = top - 0.024, hjust = 1,
                    gp = grid::gpar(fontsize = 7.8, fontface = "bold",
                                    col = verdict_color(panel_verdict)))
    if (!is.null(plot)) {
      print(plot, vp = grid::viewport(x = 0.335,
                                      y = (bottom + top) / 2 - 0.035,
                                      width = 0.50, height = top - bottom - 0.055))
    }
    metric_y <- top - 0.060
    for (item in metric_items) {
      grid::grid.text(item$label,
                      x = 0.735, y = metric_y,
                      gp = grid::gpar(fontsize = 7.0, col = muted))
      grid::grid.text(item$value,
                      x = 0.735, y = metric_y - 0.018,
                      gp = grid::gpar(fontsize = 8.5, fontface = "bold", col = navy))
      metric_y <- metric_y - 0.038
    }
  }

  cutoff <- result$thresholds$annotation_margin
  positives <- if (is.null(sim)) numeric() else
    sim$annotation_margin[sim$actually_misannotated]
  negatives <- if (is.null(sim)) numeric() else
    sim$annotation_margin[!sim$actually_misannotated]
  detection_plot <- NULL
  if (length(positives) && length(negatives)) {
    curve <- .report_rate_curve(positives, negatives, cutoff, "upper")
    curve <- curve[is.finite(curve$rate), , drop = FALSE]
    detection_plot <- ggplot2::ggplot(curve,
                                      ggplot2::aes(x = x, y = rate,
                                                   colour = metric)) +
      ggplot2::geom_step(linewidth = 0.65, direction = "hv") +
      ggplot2::scale_colour_manual(values = c("Sensitivity" = red,
                                               "Specificity" = teal),
                                   name = NULL) +
      ggplot2::scale_y_continuous(limits = c(0, 1),
                                  breaks = seq(0, 1, 0.25),
                                  labels = function(v) paste0(round(100 * v), "%")) +
      ggplot2::labs(x = "Annotation margin cutoff", y = "Rate") +
      plot_theme
    if (length(cutoff) == 1L && is.finite(cutoff)) {
      detection_plot <- detection_plot +
        ggplot2::geom_vline(xintercept = cutoff, linetype = "dashed",
                            colour = "#8A9BAA")
    }
  }
  reference_spec <- if (!is.null(det) && !is.null(det$specificity)) {
    det$specificity
  } else NA_real_
  reference_count <- if (!is.null(diag) && !is.null(diag$annotation_threshold)) {
    sum(diag$annotation_threshold$population == "reference_negative")
  } else NA_integer_
  detection_items <- list(
    list(label = "Sensitivity",
         value = paste0(pct(det_sensitivity),
                        " (", sum(is.finite(positives)), " swaps)")),
    list(label = "Simulated specificity",
         value = paste0(pct(det_specificity),
                        " (", sum(is.finite(negatives)), " unchanged)")),
    list(label = "Reference specificity",
         value = paste0(pct(reference_spec),
                        if (is.finite(reference_count)) paste0(" (n = ", reference_count, ")") else "")),
    list(label = "Selected cutoff",
         value = safe_value(cutoff, 4))
  )
  draw_calibration_panel(0.625, 0.845, "A", "Misannotation detection",
                         verdict_title("misannotation_detection"),
                         detection_plot, detection_items)

  recovery_curves <- .report_recovery_curves(sim)
  recovery_plot <- NULL
  if (nrow(recovery_curves)) {
    singletons <- names(which(table(recovery_curves$group) == 1L))
    recovery_plot <- ggplot2::ggplot(recovery_curves,
                                    ggplot2::aes(x = x, y = y, colour = group)) +
      ggplot2::geom_line(data = recovery_curves[
        !recovery_curves$group %in% singletons, , drop = FALSE
      ], linewidth = 0.65) +
      ggplot2::geom_point(data = recovery_curves[
        recovery_curves$group %in% singletons, , drop = FALSE
      ], size = 1.6) +
      ggplot2::scale_colour_manual(
        values = c("All simulated samples" = orange,
                   "Swaps and unchanged disagreements" = teal),
        name = NULL
      ) +
      ggplot2::scale_x_continuous(limits = c(0, 1),
                                  breaks = seq(0, 1, 0.25),
                                  labels = function(v) paste0(round(100 * v), "%")) +
      ggplot2::scale_y_continuous(limits = c(0, 1),
                                  breaks = seq(0, 1, 0.25),
                                  labels = function(v) paste0(round(100 * v), "%")) +
      ggplot2::labs(x = "Coverage within population", y = "Agreement") +
      plot_theme
    correction <- result$calibration$correction_margin
    coverage <- if (!is.null(correction)) correction$coverage else NA_real_
    correction_cutoff <- result$thresholds$correction_margin
    if (is.finite(coverage) && length(correction_cutoff) == 1L &&
        is.finite(correction_cutoff)) {
      recovery_plot <- recovery_plot +
        ggplot2::geom_vline(xintercept = coverage,
                            linetype = "dashed",
                            colour = "#8A9BAA")
    }
  }
  correction <- result$calibration$correction_margin
  coverage <- if (!is.null(correction)) correction$coverage else NA_real_
  n_retained <- if (!is.null(correction)) correction$n_retained else NA_integer_
  n_eligible <- if (!is.null(correction)) correction$n_eligible else NA_integer_
  coverage_value <- if (is.finite(coverage)) pct(coverage) else "Not available"
  if (is.finite(n_retained) && is.finite(n_eligible)) {
    coverage_value <- paste0(coverage_value, " (of ", n_eligible, ")")
  }
  recovery_items <- list(
    list(label = "Filtered accuracy",
         value = paste0(pct(correction_accuracy),
                        if (is.finite(n_retained)) paste0(" (n = ", n_retained, ")") else "")),
    list(label = "Filtered coverage",
         value = coverage_value),
    list(label = "Selected cutoff",
         value = safe_value(result$thresholds$correction_margin, 4))
  )
  draw_calibration_panel(0.397, 0.617, "B", "Identity recovery",
                         verdict_title("identity_recovery"),
                         recovery_plot, recovery_items)

  unknown_plot <- NULL
  unknown_cutoff <- if (!is.null(result$thresholds$unknown_distance)) {
    result$thresholds$unknown_distance
  } else if (!is.null(unknown)) unknown$threshold else NA_real_
  unknown_count_positive <- unknown_count_negative <- NA_integer_
  if (!is.null(unknown) && isTRUE(unknown$enabled)) {
    direction <- if (identical(unknown$statistic, "top_margin")) "lower" else "upper"
    positive_unknown <- unknown$simulated_unknown_values[
      is.finite(unknown$simulated_unknown_values)
    ]
    negative_known <- unknown$known_values[is.finite(unknown$known_values)]
    unknown_count_positive <- length(positive_unknown)
    unknown_count_negative <- length(negative_known)
    if (length(positive_unknown) && length(negative_known) &&
        length(unknown_cutoff) == 1L && is.finite(unknown_cutoff)) {
      curve <- .report_rate_curve(positive_unknown, negative_known,
                                  unknown_cutoff, direction)
      curve <- curve[is.finite(curve$rate), , drop = FALSE]
      unknown_plot <- ggplot2::ggplot(curve,
                                      ggplot2::aes(x = x, y = rate,
                                                   colour = metric)) +
        ggplot2::geom_step(linewidth = 0.65, direction = "hv") +
        ggplot2::scale_colour_manual(values = c("Sensitivity" = red,
                                                 "Specificity" = teal),
                                     name = NULL) +
        ggplot2::scale_y_continuous(limits = c(0, 1),
                                    breaks = seq(0, 1, 0.25),
                                    labels = function(v) paste0(round(100 * v), "%")) +
        ggplot2::labs(x = if (direction == "upper") {
                        "Nearest-class distance cutoff"
                      } else "Top-margin cutoff",
                      y = "Rate") +
        plot_theme +
        ggplot2::geom_vline(xintercept = unknown_cutoff,
                            linetype = "dashed",
                            colour = "#8A9BAA")
    }
  }
  if (is.null(unknown) || !isTRUE(unknown$enabled)) {
    unknown_plot <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "Unknown detection was disabled",
                        size = 3.2, colour = muted) +
      ggplot2::theme_void()
  }
  unknown_items <- list(
    list(label = "Simulated sensitivity",
         value = paste0(pct(unknown_sensitivity),
                        if (is.finite(unknown_count_positive))
                          paste0(" (n = ", unknown_count_positive, ")") else "")),
    list(label = "Reference specificity",
         value = paste0(pct(unknown_specificity),
                        if (is.finite(unknown_count_negative))
                          paste0(" (n = ", unknown_count_negative, ")") else "")),
    list(label = "Selected cutoff",
         value = safe_value(unknown_cutoff, 4))
  )
  draw_calibration_panel(0.170, 0.390, "C", "Unknown detection",
                         verdict_title("unknown_individual_detection"),
                         unknown_plot, unknown_items)

  grid::grid.text("Curves are in-sample; repeated rows may reuse samples. Pre-swap annotations are assumed correct.",
                  x = 0.055, y = 0.035, hjust = 0,
                  gp = grid::gpar(fontsize = 7.2, col = muted))
  invisible(file)
}
