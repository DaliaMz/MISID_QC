# Run check_annotations() across proteomics GTEx scenarios built by
# Simulate_proteomics_from_GTEX_grid.R.

suppressMessages({library(data.table); library(SampleAnnotationLikelihood)})
source("simulations/runner_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
opt <- list(
  scenarios_file = Sys.getenv("GTEX_PROTEOMICS_SCENARIOS",
                              "simulations/results/gtex_proteomics_scenarios.rds"),
  expr = Sys.getenv("GTEX_PROTEOMICS_EXPR", ""),
  metadata = Sys.getenv("GTEX_PROTEOMICS_METADATA", ""),
  out = Sys.getenv("GTEX_PROTEOMICS_OUT", "simulations/results/gtex_proteomics"),
  task_id = Sys.getenv("SLURM_ARRAY_TASK_ID", "1"),
  n_tasks = "1",
  combine = "FALSE",
  cv_folds = "5",
  mismatch_repeats = "3",
  mismatch_rate = "held_out",
  mismatch_rate = "held_out",
  target_specificity = "0.95",
  margin_coverage = "0.025",
  min_accuracy = "0.9",
  min_agreement = "0",
  detect_unknown = "FALSE",
  shrinkage = "0.1",
  grouped_unknown_validation = "FALSE",
  unknown_stray_samples = "2",
  min_correction_samples = "3",
  correction_repeat_tolerance = "0.05",
  diagnostics = "FALSE",
  progress = "FALSE",
  assess_feasibility = "TRUE",
  disable_feasibility_gates = "FALSE",
  correction_gate_enabled = "TRUE",
  force = "FALSE",
  subset = "",
  scenarios = ""
)
opt <- parse_runner_args(args, opt)
as_vals <- runner_vals

if (!file.exists(opt$scenarios_file)) {
  stop("Proteomics scenario RDS does not exist: ", opt$scenarios_file)
}
bundle <- readRDS(opt$scenarios_file)
if (!is.list(bundle) || is.null(bundle$scenarios) || is.null(bundle$expr)) {
  stop("Proteomics scenario RDS must contain expr and scenarios.")
}
expr <- as.matrix(bundle$expr)
storage.mode(expr) <- "double"

if (nzchar(opt$expr)) {
  ext <- tolower(tools::file_ext(opt$expr))
  external <- if (ext == "rds") readRDS(opt$expr) else
    data.table::fread(opt$expr)
  if (is.data.frame(external) && "SAMPID" %in% names(external)) {
    external <- as.data.frame(external)
    rownames(external) <- as.character(external$SAMPID)
    external$SAMPID <- NULL
    expr <- t(as.matrix(external))
  } else {
    expr <- as.matrix(external)
  }
  storage.mode(expr) <- "double"
}

samples_in_expr <- colnames(expr)
if (is.null(samples_in_expr) && !is.null(rownames(expr))) {
  first_scenario <- bundle$scenarios[[1]]
  scenario_samples <- as.character(first_scenario$meta$sample)
  if (all(scenario_samples %in% rownames(expr))) {
    expr <- t(expr)
  }
}

mismatch_rates <- as_vals(opt$mismatch_rate)
numeric_rates <- suppressWarnings(as.numeric(mismatch_rates))
if (!length(mismatch_rates) ||
    any(mismatch_rates != "held_out" &
        (is.na(numeric_rates) | !is.finite(numeric_rates) |
         numeric_rates <= 0 | numeric_rates > 1))) {
  stop("mismatch_rate must contain held_out or positive values <= 1.")
}
mismatch_rates[mismatch_rates != "held_out"] <-
  as.character(numeric_rates[mismatch_rates != "held_out"])

min_accuracy_values <- as.numeric(as_vals(opt$min_accuracy))
if (!length(min_accuracy_values) || any(!is.finite(min_accuracy_values)) ||
    any(min_accuracy_values < 0 | min_accuracy_values > 1)) {
  stop("min_accuracy must contain finite values from 0 to 1.")
}

configs <- CJ(
  cv_folds = as_vals(opt$cv_folds),
  mismatch_repeats = as.integer(as_vals(opt$mismatch_repeats)),
  mismatch_rate = unique(mismatch_rates),
  target_specificity = as.numeric(as_vals(opt$target_specificity)),
  margin_coverage = as.numeric(as_vals(opt$margin_coverage)),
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
  sorted = FALSE
)
if (any(!is.finite(configs$target_specificity)) ||
    any(configs$target_specificity <= 0 | configs$target_specificity >= 1)) {
  stop("target_specificity values must be between 0 and 1.")
}
configs[, cfg := paste0(
  sprintf("cv%s_mr%d_ts%s_swap%s_mc%s_ma%s",
          cv_folds, mismatch_repeats, target_specificity,
          mismatch_rate, margin_coverage, min_accuracy),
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
  "Proteomics runner: scenarios=%s, out=%s, cv_folds=%s, mismatch_rate=%s, target_specificity=%s, min_accuracy=%s, disable_feasibility_gates=%s\n",
  opt$scenarios_file, opt$out, opt$cv_folds, opt$mismatch_rate,
  opt$target_specificity, opt$min_accuracy, opt$disable_feasibility_gates
))

rows_dir <- file.path(opt$out, "rows")
dirty_dir <- file.path(opt$out, "dirty")
dir.create(rows_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirty_dir, recursive = TRUE, showWarnings = FALSE)

ratio <- function(a, b) if (b > 0) a / b else NA_real_
or_na <- function(x) if (is.null(x) || !length(x)) NA_real_ else x
auroc <- function(score, positive) {
  n1 <- sum(positive); n0 <- sum(!positive)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  (sum(rank(score)[positive]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

slice_expression <- function(samples, n_features) {
  x <- expr[, samples, drop = FALSE]
  if (!nrow(x) || !ncol(x)) return(matrix(numeric(), nrow = 0L, ncol = 0L,
                                           dimnames = list(NULL, samples)))
  v <- apply(x, 1L, var)
  keep <- order(v, decreasing = TRUE, na.last = TRUE)[
    seq_len(min(as.integer(n_features), nrow(x)))
  ]
  x[keep, , drop = FALSE]
}

score_scenario <- function(result, meta, seconds, detect_unknown) {
  p <- result$predictions
  d <- result$detailed_prediction_info
  m <- match(p$sample_id, meta$sample)
  bad <- meta$is_misid[m]
  truth <- as.character(meta$label_true[m])
  flagged <- d$suspicious
  corr <- p$annotation_status == "suspicious_with_candidate_correction"
  candidate_ids <- ifelse(corr, p$predicted_id, NA_character_)
  conf <- d$confident_prediction
  tp <- sum(flagged & bad); fp <- sum(flagged & !bad)
  fn <- sum(!flagged & bad); tn <- sum(!flagged & !bad)
  rep_m <- result$mismatch_simulation$metrics$misannotation_detection
  corr_v <- result$mismatch_simulation$metrics$correction_validation
  data.table(
    status = "ok",
    n_samples = nrow(p),
    n_labels = uniqueN(p$annotated_id),
    n_misid = sum(bad),
    tp = tp, fp = fp, fn = fn, tn = tn,
    sens_true = ratio(tp, tp + fn),
    spec_true = ratio(tn, tn + fp),
    precision_true = ratio(tp, tp + fp),
    auroc_annotation_margin = auroc(d$annotation_score_margin, bad),
    sens_reported = rep_m$sensitivity,
    spec_reported = rep_m$simulated_specificity,
    n_corrections = sum(corr),
    correction_accuracy = ratio(
      sum(candidate_ids[corr] == truth[corr]), sum(corr)
    ),
    correction_recall = ratio(
      sum(candidate_ids[corr & bad] == truth[corr & bad]), sum(bad)
    ),
    n_corrections_reported = or_na(corr_v$n_proposed),
    correction_precision_reported = or_na(corr_v$precision),
    correction_recall_reported = or_na(corr_v$recall),
    prediction_coverage = mean(conf),
    clean_accuracy_true = ratio(
      sum(p$predicted_id[conf] == truth[conf]), sum(conf)
    ),
    raw_accuracy_true = mean(d$predicted_id == truth),
    correction_threshold = result$assessment$thresholds$correction_margin,
    margin_threshold = result$assessment$thresholds$annotation_margin,
    first_pass_agreement = result$assessment$first_pass$agreement,
    feasibility_misannotation = if (is.null(result$assessment$feasibility)) NA_character_
      else result$assessment$feasibility$misannotation_detection,
    feasibility_recovery = if (is.null(result$assessment$feasibility)) NA_character_
      else result$assessment$feasibility$identity_recovery,
    correction_gate_status = result$assessment$correction_gate$status,
    seconds = seconds
  )
}

run_config <- function(scenario, scenario_id, cfg) {
  meta <- as.data.frame(scenario$meta)
  meta$label_true <- as.character(meta$label_true)
  md <- data.frame(
    sample = meta$sample,
    label = as.character(meta$label_observed),
    SUBJID = meta$SUBJID,
    SMTS = meta$SMTS,
    SMTSD = meta$SMTSD,
    batch = meta$batch,
    tag = meta$tag
  )
  n_features_value <- if (is.list(bundle$params) &&
                          !is.null(bundle$params$n_features)) {
    suppressWarnings(as.integer(bundle$params$n_features))
  } else 2000L
  n_features <- if (length(n_features_value) == 1L &&
                     is.finite(n_features_value) &&
                     n_features_value > 0L) {
    n_features_value
  } else 2000L
  X <- slice_expression(meta$sample, n_features)
  folds <- if (cfg$cv_folds == "loo") NULL else
    min(as.integer(cfg$cv_folds), min(table(md$label)))
  rate <- if (cfg$mismatch_rate == "held_out") "held_out" else
    as.numeric(cfg$mismatch_rate)
  t0 <- Sys.time()
  result <- tryCatch(
    check_annotations(
      X, md, "sample", "label",
      cv_folds = folds,
      mismatch_repeats = as.integer(cfg$mismatch_repeats),
      mismatch_rate = rate,
      target_specificity = as.numeric(cfg$target_specificity),
      margin_coverage = as.numeric(cfg$margin_coverage),
      min_accuracy = as.numeric(cfg$min_accuracy),
      min_agreement = as.numeric(opt$min_agreement),
      detect_unknown = as.logical(cfg$detect_unknown),
      shrinkage = as.numeric(cfg$shrinkage),
      grouped_unknown_validation = cfg$grouped_unknown_validation,
      unknown_stray_samples = as.integer(cfg$unknown_stray_samples),
      min_correction_samples = as.integer(cfg$min_correction_samples),
      correction_repeat_tolerance = as.numeric(cfg$correction_repeat_tolerance),
      assess_feasibility = assess_feasibility,
      correction_gate_enabled = correction_gate_enabled,
      diagnostics = cfg$diagnostics,
      progress = cfg$progress
    ),
    error = function(e) e
  )
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  dirty_file <- file.path(dirty_dir, sprintf(
    "scenario_%s__%s.rds", scenario_id, cfg$cfg
  ))
  if (inherits(result, "error")) {
    saveRDS(list(error = conditionMessage(result), truth = meta,
                 params = scenario$params), dirty_file)
    res <- data.table(status = "error",
                      error = conditionMessage(result), seconds = seconds)
  } else {
    saveRDS(list(result = result, truth = meta, params = scenario$params),
            dirty_file)
    res <- score_scenario(result, meta, seconds, as.logical(cfg$detect_unknown))
  }
  cbind(as.data.table(scenario$params), cfg, res)
}

row_file <- function(id, cfg) file.path(
  rows_dir, sprintf("scenario_%s__%s.rds", id, cfg)
)

task_id <- suppressWarnings(as.integer(opt$task_id))
n_tasks <- suppressWarnings(as.integer(opt$n_tasks))
if (!is.finite(task_id) || !is.finite(n_tasks) || task_id < 1L ||
    task_id > n_tasks) {
  stop("task_id and n_tasks must be valid positive integers.")
}

scenarios <- bundle$scenarios
ids <- as.integer(names(scenarios))
keep <- rep(TRUE, length(scenarios))
if (nzchar(opt$subset)) {
  keep_params <- rbindlist(lapply(scenarios, function(x) x$params),
                           fill = TRUE)
  keep_params[, scenario := ids]
  keep <- keep_params[, eval(parse(text = opt$subset))]
}
if (nzchar(opt$scenarios)) {
  selected <- eval(parse(text = opt$scenarios))
  keep <- keep & ids %in% selected
}
mine <- which(keep)
mine <- mine[(seq_along(mine) - 1L) %% n_tasks == task_id - 1L]

for (i in mine) {
  id <- ids[i]
  for (j in seq_len(nrow(configs))) {
    cfg <- configs[j]
    target <- row_file(id, cfg$cfg)
    if (identical(tolower(opt$force), "false") && file.exists(target)) next
    res <- run_config(scenarios[[i]], id, cfg)
    saveRDS(res, target)
  }
}

combine_rows <- function() {
  files <- list.files(rows_dir, pattern = "^scenario_.*\\.rds$", full.names = TRUE)
  if (!length(files)) {
    cat("No proteomics rows found.\n")
    return(invisible())
  }
  out <- rbindlist(lapply(files, readRDS), fill = TRUE)
  saveRDS(out, file.path(opt$out, "summary_gtex_proteomics.rds"))
  fwrite(out, file.path(opt$out, "summary_gtex_proteomics.csv"))
  cat(sprintf("Combined %d proteomics result rows into %s\n",
              nrow(out), opt$out))
  print(out[, .N, by = status])
  invisible(out)
}

if (as.logical(opt$combine)) combine_rows()
if (n_tasks == 1L && !as.logical(opt$combine)) combine_rows()
