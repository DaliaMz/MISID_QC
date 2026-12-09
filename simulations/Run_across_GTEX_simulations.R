# Run check_annotations() on every scenario in results/gtex_scenarios.rds
# (made by Simulate_from_GTEX_grid.R) and score it against the known truth.
# Same outputs as Run_across_simulated_data.R, for the GTEx scenarios.
#
# Usage (repo root, package installed with R CMD INSTALL .): submit as a Slurm
# job array with simulations/run_gtex.sh, or run a slice by hand:
#   Rscript simulations/Run_across_GTEX_simulations.R task_id=1 n_tasks=20
# Task k of n handles scenarios k, k+n, k+2n, ... (interleaved so slow
# scenarios spread evenly). Without arguments it runs all scenarios in one
# process. Inside a Slurm array, task_id defaults to SLURM_ARRAY_TASK_ID.
# Combine the results afterwards with simulations/Aggregate_gtex_results.R.
#
# Arguments (key=value, all optional):
#   task_id, n_tasks  which slice to run (defaults: 1 of 1)
#   scenarios_file    GTEx scenarios      (default simulations/results/gtex_scenarios.rds)
#   expr              VST matrix, genes x samples (default: the cluster path below)
#   out               output directory    (default simulations/results)
#   n_features        most variable genes kept per dataset (default 2000)
#   subset            data.table expression on the scenario parameters
#   scenarios         R expression for scenario numbers, e.g. 1:20
#   cv_folds, mismatch_repeats, mismatch_rate, margin_coverage,
#   target_specificity, min_accuracy, detect_unknown
#                     comma-separated values to compare; every combination is
#                     run, e.g.  cv_folds=5,loo mismatch_repeats=1,3
#                     margin_coverage=0.01,0.025,0.05
#                     mismatch_rate=0.1,held_out
#                     target_specificity=0.9,0.95,0.99   ("loo" = leave-one-out)
#                     min_accuracy=0.85,0.9,0.95
#                     defaults: 5, 3, 0.025, 0.95 (mismatch_repeats >= 2 is
#                     margin_coverage is the quantile of selected correct-
#                     sample reference margins above which a disagreeing
#                     sample is held out; lower values hold out more samples.
#   detect_unknown     TRUE/FALSE; comma-separated values to compare (default FALSE)
#   force             TRUE to recompute scenarios that are already done
#                     (needed after a package or settings change: finished
#                     configs are skipped even if they used other settings)
#   min_agreement     first-pass agreement gate passed to check_annotations()
#                     (default 0 = off; first_pass_agreement is recorded so any
#                     cutoff can be applied afterwards)
#
# Outputs (one file per scenario, so tasks never write to the same file):
#   <out>/rows_gtex/scenario_<n>__<config>.rds   summary row (parameters + metrics)
#   <out>/dirty_gtex/scenario_<n>__<config>.rds  full check_annotations() result
#                                      plus the truth (disposable)
# Finished scenarios are skipped on a rerun, so a requeued or timed-out array
# task resumes where it stopped. Each scenario is seeded, so a result does not
# depend on how the scenarios are split across tasks.
suppressMessages({library(data.table); library(SampleAnnotationLikelihood)})
source("simulations/score_unknown.R")
source("simulations/runner_helpers.R")

# ---- Settings -----------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
opt <- list(scenarios_file = "simulations/results/gtex_scenarios.rds",
            expr = Sys.getenv("GTEX_VST_FILE", "GTEX/data/GTEx_v11_VST.rds"),
            out = "simulations/results", n_features = "2000",
            task_id = Sys.getenv("SLURM_ARRAY_TASK_ID", "1"), n_tasks = "1",
            subset = "", scenarios = "", cv_folds = "5", mismatch_repeats = "3", target_specificity = "0.95",
            margin_coverage = "0.025", mismatch_rate = "held_out",
            min_accuracy = "0.9",
            detect_unknown = "FALSE",
            shrinkage = "0.1",
            grouped_unknown_validation = "FALSE",
            unknown_stray_samples = "2",
            min_correction_samples = "3",
            correction_repeat_tolerance = "0.05",
            diagnostics = "FALSE",
            progress = "FALSE",
            min_agreement = "0", assess_feasibility = "TRUE",
            correction_gate_enabled = "TRUE",
            disable_feasibility_gates = "FALSE", force = "FALSE")
opt <- parse_runner_args(args, opt)
# min_agreement = 0 disables the agreement gate so every scenario is fully
# processed; first_pass_agreement is recorded to apply any cutoff afterwards.
# Settings to compare: every combination is run on every scenario, on the same
# seed, so differences between configs are paired. cv_folds: a number, or
# "loo" for leave-one-sample-out (cv_folds = NULL in the package). A number
# is capped at the smallest observed label count of the scenario.
as_vals <- runner_vals
mismatch_rates <- as_vals(opt$mismatch_rate)
numeric_rates <- suppressWarnings(as.numeric(mismatch_rates))
if (!length(mismatch_rates) || any(!nzchar(mismatch_rates)) ||
    any(mismatch_rates != "held_out" &
        (is.na(numeric_rates) | !is.finite(numeric_rates) |
         numeric_rates <= 0 | numeric_rates > 1))) {
  stop('mismatch_rate must contain "held_out" or numbers greater than 0 and at most 1.')
}
mismatch_rates[mismatch_rates != "held_out"] <-
  as.character(numeric_rates[mismatch_rates != "held_out"])
min_accuracy_values <- as.numeric(as_vals(opt$min_accuracy))
if (!length(min_accuracy_values) || any(!is.finite(min_accuracy_values)) ||
    any(min_accuracy_values < 0 | min_accuracy_values > 1)) {
  stop("min_accuracy must contain finite values from 0 to 1.")
}
configs <- CJ(cv_folds = as_vals(opt$cv_folds),
              mismatch_repeats = as.integer(as_vals(opt$mismatch_repeats)),
              mismatch_rate = unique(mismatch_rates),
              margin_coverage = as.numeric(as_vals(opt$margin_coverage)),
              target_specificity = as.numeric(as_vals(opt$target_specificity)),
              min_accuracy = as.numeric(as_vals(opt$min_accuracy)),
              shrinkage = as.numeric(as_vals(opt$shrinkage)),
              grouped_unknown_validation = runner_bool(opt$grouped_unknown_validation, "grouped_unknown_validation"),
              unknown_stray_samples = as.integer(as_vals(opt$unknown_stray_samples)),
              min_correction_samples = as.integer(as_vals(opt$min_correction_samples)),
              correction_repeat_tolerance = as.numeric(as_vals(opt$correction_repeat_tolerance)),
              detect_unknown = runner_bool(opt$detect_unknown, "detect_unknown"),
              correction_gate_enabled = runner_bool(opt$correction_gate_enabled, "correction_gate_enabled"),
              diagnostics = runner_bool(opt$diagnostics, "diagnostics"),
              progress = runner_bool(opt$progress, "progress"),
              sorted = FALSE)
# The suffix distinguishes dual calibration and verdicts from historical runs.
configs[, cfg := paste0(
  sprintf("cv%s_mr%d_mc%s_ts%s_ma%s_dualcal_simspec_corrcal_nogeneral_verdict10",
          cv_folds, mismatch_repeats, margin_coverage,
          target_specificity, min_accuracy),
  ifelse(mismatch_rate == "0.1", "", paste0("_swap", mismatch_rate)),
  ifelse(detect_unknown, "_du", ""),
  ifelse(shrinkage == 0.1, "", paste0("_sh", shrinkage)),
  ifelse(grouped_unknown_validation, "_grouped_unknown", ""),
  ifelse(unknown_stray_samples == 2L, "", paste0("_strays", unknown_stray_samples)),
  ifelse(min_correction_samples == 3L, "", paste0("_corrn", min_correction_samples)),
  ifelse(correction_repeat_tolerance == 0.05, "", paste0("_corrtol", correction_repeat_tolerance)),
  ifelse(correction_gate_enabled, "", "_nogate"),
  ifelse(diagnostics, "_diagnostics", "")
)]
disable_gates <- identical(tolower(trimws(opt$disable_feasibility_gates)), "true")
assess_feasibility <- if (disable_gates) FALSE else
  as.logical(opt$assess_feasibility)
correction_gate_enabled <- if (disable_gates) FALSE else
  as.logical(opt$correction_gate_enabled)
if (is.na(assess_feasibility) || is.na(correction_gate_enabled)) {
  stop("assess_feasibility and correction_gate_enabled must be TRUE or FALSE.")
}
cat(sprintf(
  "Effective GTEx runner settings: scenarios_file=%s, out=%s, cv_folds=%s, mismatch_rate=%s, target_specificity=%s, min_accuracy=%s, detect_unknown=%s, min_agreement=%s, disable_feasibility_gates=%s\n",
  opt$scenarios_file, opt$out, opt$cv_folds, opt$mismatch_rate,
  opt$target_specificity, opt$min_accuracy, opt$detect_unknown, opt$min_agreement,
  opt$disable_feasibility_gates
))
if (!as.logical(opt$combine) && !file.exists(opt$scenarios_file)) {
  stop("GTEx scenario RDS does not exist: ", opt$scenarios_file)
}
task_id <- as.integer(opt$task_id); n_tasks <- as.integer(opt$n_tasks)
stopifnot(task_id >= 1L, task_id <= n_tasks)
dirty_dir <- file.path(opt$out, "dirty_gtex")
rows_dir <- file.path(opt$out, "rows_gtex")
for (d in c(dirty_dir, rows_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- Scoring helpers (same as Run_across_simulated_data.R) ----------------------

auroc <- function(score, positive) {
  n1 <- sum(positive); n0 <- sum(!positive)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  (sum(rank(score)[positive]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ratio <- function(a, b) if (b > 0) a / b else NA_real_
or_na <- function(x) if (is.null(x) || !length(x)) NA_real_ else x
all_statuses <- c("insufficient_evidence", "potential_unknown_individual",
                  "suspicious_with_candidate_correction",
                  "suspicious_without_reliable_alternative",
                  "weak_disagreement",
                  "no_evidence_of_incorrect_annotation")

score_scenario <- function(r, meta, seconds, detect_unknown) {
  p <- r$predictions
  d <- r$detailed_prediction_info
  m <- match(p$sample_id, meta$sample)
  bad <- meta$is_misid[m]
  truth <- as.character(meta$label_true[m])
  low <- isTRUE(r$assessment$low_agreement)
  flagged <- if (low) rep(FALSE, nrow(p)) else d$suspicious
  tp <- sum(flagged & bad); fp <- sum(flagged & !bad)
  fn <- sum(!flagged & bad); tn <- sum(!flagged & !bad)
  held <- r$assessment$held_out$sample_ids
  held_bad <- meta$is_misid[match(held, meta$sample)]
  corr <- p$annotation_status == "suspicious_with_candidate_correction"
  candidate_ids <- ifelse(corr, p$predicted_id, NA_character_)
  conf <- d$confident_prediction
  sens <- ratio(tp, tp + fn); spec <- ratio(tn, tn + fp)
  rep_m <- r$mismatch_simulation$metrics$misannotation_detection
  perf <- r$mismatch_simulation$metrics
  det <- rep_m
  corr_v <- perf$correction_validation
  rec_true <- ratio(sum(d$predicted_id[bad] == truth[bad]), sum(bad))
  correction_reference <- (bad | d$predicted_id != d$annotated_id) &
    d$predicted_score_margin >= r$assessment$thresholds$correction_margin
  correction_reference_accuracy <- ratio(
    sum(d$predicted_id[correction_reference] == truth[correction_reference]),
    sum(correction_reference)
  )
  verdict <- r$assessment$feasibility$misannotation_detection
  true_detection_feasible <- if (!any(bad)) {
    isTRUE(spec >= 0.95)
  } else {
    isTRUE(sens >= 0.8) && isTRUE(spec >= 0.95)
  }
  st <- table(factor(p$annotation_status, levels = all_statuses))
  out <- data.table(
    status = if (low) "low_agreement" else "ok",
    n_samples = nrow(p), n_labels = length(unique(p$annotated_id)),
    n_misid = sum(bad),
    swap_rate_target = or_na(r$mismatch_simulation$summary$target_rate),
    swap_rate_actual = or_na(r$mismatch_simulation$summary$actual_rate),
    first_pass_agreement = r$assessment$first_pass$agreement,
    auroc_annotation_margin = auroc(d$annotation_score_margin, bad),
    # correction: among truly mislabelled samples, does a larger top margin rank
    # the predictions that recover the true identity higher?
    auroc_top_margin = auroc(d$predicted_score_margin[bad],
                             d$predicted_id[bad] == truth[bad]),
    tp = tp, fp = fp, fn = fn, tn = tn,
    sens_true = sens, spec_true = spec, precision_true = ratio(tp, tp + fp),
    sens_reported = rep_m$sensitivity, spec_reported = rep_m$simulated_specificity,
    reference_spec_reported = rep_m$specificity,
    sens_gap = rep_m$sensitivity - sens, spec_gap = rep_m$simulated_specificity - spec,
    verdict = verdict,
    # Sensitivity is undefined for clean scenarios, so score those on specificity.
    verdict_correct = if (low || verdict %in% c("below_target", "insufficient_evidence")) NA else
      (verdict == "appears_feasible") ==
      true_detection_feasible,
    recovery_verdict = r$assessment$feasibility$identity_recovery,
    recovery_verdict_correct = if (low || is.na(correction_reference_accuracy) ||
                                   r$assessment$feasibility$identity_recovery == "insufficient_evidence") NA else
      (r$assessment$feasibility$identity_recovery == "appears_feasible") ==
        (correction_reference_accuracy >= r$assessment$settings$min_accuracy),
    # detection benchmark behind the verdict: where sensitivity came from, its
    # in-sample value and spread, and the every-wrong-label diagnostic
    detection_source = or_na(det$source),
    n_repeats_validated = or_na(det$n_repeats_validated),
    sens_in_sample = or_na(det$sensitivity_in_sample),
    sens_sd = or_na(det$sensitivity_sd),
    # recovery on the truly misannotated samples: reported (simulated swaps)
    # versus true
    recovery_true_misid = rec_true,
    recovery_true_at_correction_cutoff = correction_reference_accuracy,
    recovery_reported_misid = or_na(perf$recovery_accuracy_misannotated),
    recovery_gap = or_na(perf$recovery_accuracy_misannotated) - rec_true,
    # proposed corrections: reported (simulated swaps) versus true
    n_corrections_reported = or_na(corr_v$n_proposed),
    correction_precision_reported = or_na(corr_v$precision),
    correction_recall_reported = or_na(corr_v$recall),
    correction_precision_gap = or_na(corr_v$precision) -
      ratio(sum(candidate_ids[corr] == truth[corr]), sum(corr)),
    correction_recall_gap = or_na(corr_v$recall) -
      ratio(sum(candidate_ids[corr & bad] == truth[corr & bad]), sum(bad)),
    n_held = length(held), n_held_misid = sum(held_bad),
    held_precision = ratio(sum(held_bad), length(held)),
    # Held-out samples and their denominators cover all input samples.
    n_samples_input = nrow(meta), n_misid_input = sum(meta$is_misid),
    held_recall = ratio(sum(held_bad), sum(meta$is_misid)),
    n_corrections = sum(corr),
    correction_accuracy = ratio(sum(candidate_ids[corr] == truth[corr]), sum(corr)),
    correction_recall = ratio(sum(candidate_ids[corr & bad] == truth[corr & bad]), sum(bad)),
    prediction_coverage = mean(conf),
    clean_accuracy_true = ratio(sum(p$predicted_id[conf] == truth[conf]), sum(conf)),
    raw_accuracy_true = mean(d$predicted_id == truth),
    margin_threshold = r$assessment$thresholds$annotation_margin,
    correction_threshold = r$assessment$thresholds$correction_margin,
    exclusion_threshold = r$assessment$thresholds$exclusion_margin,
    seconds = seconds
  )
  cbind(out, as.data.table(score_unknown(p, meta, detect_unknown)),
        as.data.table(as.list(setNames(as.integer(st), paste0("n_", names(st))))))
}

# ---- Running one scenario -----------------------------------------------------

# Features x samples matrix with the most variable genes within the dataset.
slice_expression <- function(expr, samples, n_features) {
  x <- expr[, samples, drop = FALSE]
  v <- apply(x, 1, var)
  x[order(v, decreasing = TRUE)[seq_len(min(n_features, nrow(x)))], , drop = FALSE]
}

run_config <- function(sim, id, cfg, meta, X, md) {
  f <- file.path(dirty_dir, sprintf("scenario_%s__%s.rds", id, cfg$cfg))
  folds <- if (cfg$cv_folds == "loo") NULL else
    min(as.integer(cfg$cv_folds), min(table(md$label)))
  warn <- character()
  set.seed(sim$params$seed)   # same draws for every config of a scenario
  t0 <- Sys.time()
  rate <- if (cfg$mismatch_rate == "held_out") "held_out" else
    as.numeric(cfg$mismatch_rate)
  check_args <- list(detect_unknown = cfg$detect_unknown, mismatch_rate = rate,
                     min_agreement = as.numeric(opt$min_agreement),
                     shrinkage = cfg$shrinkage,
                     grouped_unknown_validation = cfg$grouped_unknown_validation,
                     unknown_stray_samples = cfg$unknown_stray_samples,
                     min_correction_samples = cfg$min_correction_samples,
                     correction_repeat_tolerance = cfg$correction_repeat_tolerance,
                     assess_feasibility = assess_feasibility,
                     correction_gate_enabled = if (disable_gates) FALSE else
                       cfg$correction_gate_enabled,
                     diagnostics = cfg$diagnostics,
                     progress = cfg$progress)
  args <- c(list(expr = X, metadata = md, sample_col = "sample", id_col = "label",
                 cv_folds = folds,
                 mismatch_repeats = cfg$mismatch_repeats,
                 margin_coverage = cfg$margin_coverage,
                 min_accuracy = as.numeric(cfg$min_accuracy),
                 target_specificity = cfg$target_specificity), check_args)
  r <- tryCatch(
    withCallingHandlers(do.call(check_annotations, args),
      warning = function(w) {
        warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning")
      }),
    error = function(e) e)
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (inherits(r, "error")) {
    saveRDS(list(error = conditionMessage(r), truth = sim$meta, params = sim$params), f)
    return(data.table(status = "error", error = conditionMessage(r), seconds = seconds))
  }
  res <- score_scenario(r, meta, seconds, cfg$detect_unknown)
  res[, warnings := paste(unique(warn), collapse = " | ")]
  saveRDS(list(result = r, truth = sim$meta, params = sim$params, config = cfg,
               check_args = check_args, cv_folds = folds), f)
  res
}

row_file <- function(id, cfg) file.path(rows_dir, sprintf("scenario_%s__%s.rds", id, cfg))

# Runs the configs that are not finished yet for one scenario.
run_scenario <- function(sim, id, expr) {
  todo <- if (as.logical(opt$force)) configs$cfg else
    configs$cfg[!file.exists(row_file(id, configs$cfg))]
  if (!length(todo)) return(invisible())
  meta <- as.data.frame(sim$meta)
  meta$label_true <- as.character(meta$label_true)
  X <- slice_expression(expr, meta$sample, as.integer(opt$n_features))
  md <- data.frame(sample = meta$sample, label = as.character(meta$label_observed))
  for (k in todo) {
    cfg <- configs[cfg == k]
    res <- tryCatch(run_config(sim, id, cfg, meta, X, md),
                    error = function(e) data.table(status = "error", error = conditionMessage(e)))
    saveRDS(cbind(params[scenario == id], cfg, res), row_file(id, k))
    cat(sprintf("scenario %d [%s]: %s\n", id, k, res$status))
  }
}

# ---- Run ----------------------------------------------------------------------

sims <- readRDS(opt$scenarios_file)
params <- rbindlist(lapply(sims, `[[`, "params"), fill = TRUE)
keep <- rep(TRUE, nrow(params))
if (nzchar(opt$subset)) keep <- keep & params[, eval(parse(text = opt$subset))]
if (nzchar(opt$scenarios)) keep <- keep & params$scenario %in% eval(parse(text = opt$scenarios))
# Slice by position among the selected scenarios, so every task gets a share.
mine <- which(keep)
mine <- mine[(seq_along(mine) - 1L) %% n_tasks == task_id - 1L]
if (!as.logical(opt$force)) {
  # drop scenarios whose configs are all finished
  all_done <- vapply(params$scenario[mine], function(id) {
    all(file.exists(row_file(id, configs$cfg)))
  }, logical(1))
  mine <- mine[!all_done]
}
cat(sprintf("task %d/%d: %d scenarios x %d configs (%d scenarios in the grid)\n",
            task_id, n_tasks, length(mine), nrow(configs), nrow(params)))

if (length(mine)) {
  cat("Loading expression:", opt$expr, "\n")
  expr <- readRDS(opt$expr)
  needed <- unique(unlist(lapply(sims[mine], function(s) s$meta$sample)))
  if (!all(needed %in% colnames(expr))) {
    stop("Some scenario samples are missing from the expression matrix.")
  }
  expr <- expr[, needed, drop = FALSE]  # keep only what this task uses

  for (i in mine) {
    run_scenario(sims[[i]], params$scenario[i], expr)
  }
}
cat("task", task_id, "done\n")
