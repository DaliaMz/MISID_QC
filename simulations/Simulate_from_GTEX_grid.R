# Subsampled GTEx datasets across a grid of scenarios, for running
# check_annotations() against known mis-identifications.
#
# Two tasks:
#   tissue     label = tissue (SMTS); donors are sampled independently.
#   individual label = donor; each donor contributes n_per_label samples.
#   Scenarios use random tissue/donor sampling only.
#
# Only sample IDs and labels are stored per scenario (small). Expression is
# sliced from the full matrix when a scenario is run: build_gtex_dataset().
#
# Expected inputs (as in the draft script): `expr_vst` genes x samples (VST),
# `sample_info` with SAMPID, SMTS, SMTSD.
suppressMessages(library(data.table))
sys.source("simulations/Benchmark_grid.R", envir = environment())
source("simulations/runner_helpers.R")

if (sys.nframe() == 0L) {
  gtex_opt <- parse_runner_args(commandArgs(trailingOnly = TRUE), list(
    data_dir = Sys.getenv("GTEX_DATA_DIR", ""),
    sample_info = Sys.getenv("GTEX_SAMPLE_INFO_FILE", ""),
    expr = Sys.getenv("GTEX_VST_FILE", ""),
    out = Sys.getenv("GTEX_SCENARIOS_OUT", "simulations/results/gtex_scenarios.rds"),
    n_features = "2000",
    n_labels = "5,10,20",
    n_per_label = "2,3,5,7,10,15,20,30,40,50",
    misid_rate = "0,0.05,0.1,0.2,0.4",
    reps = "1,2,3"
  ))
  gtex_data_dir <- gtex_opt$data_dir
  gtex_sample_info_file <- gtex_opt$sample_info
  gtex_expr_file <- gtex_opt$expr
  gtex_scenarios_out <- gtex_opt$out
  n_features <- as.integer(gtex_opt$n_features)
  gtex_n_labels <- as.integer(runner_vals(gtex_opt$n_labels))
  gtex_n_per_label <- as.integer(runner_vals(gtex_opt$n_per_label))
  gtex_misid_rates <- as.numeric(runner_vals(gtex_opt$misid_rate))
  gtex_reps <- as.integer(runner_vals(gtex_opt$reps))
}

if (!exists("expr_vst") || !exists("sample_info")) {
  gtex_data_dir <- if (exists("gtex_data_dir") && nzchar(gtex_data_dir)) {
    gtex_data_dir
  } else if (nzchar(Sys.getenv("GTEX_DATA_DIR"))) {
    Sys.getenv("GTEX_DATA_DIR")
  } else {
    "../GTEX/data"
  }
  sample_info_file <- if (exists("gtex_sample_info_file") &&
                          nzchar(gtex_sample_info_file)) {
    gtex_sample_info_file
  } else {
    file.path(gtex_data_dir, "GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt")
  }
  expr_file <- if (exists("gtex_expr_file") && nzchar(gtex_expr_file)) {
    gtex_expr_file
  } else {
    file.path(gtex_data_dir, "GTEx_v11_VST.rds")
  }
  sample_info <- fread(sample_info_file)
  expr_vst <- readRDS(expr_file)
}
if (!exists("min_tissue_samples")) min_tissue_samples <- 200  # tissues eligible for sets
if (!exists("n_features")) n_features <- 2000                  # most variable genes per dataset
if (!exists("n_unknown_individuals")) n_unknown_individuals <- 1L
if (!exists("n_unknown_tissues")) n_unknown_tissues <- 1L
if (!exists("unknown_samples_per_individual")) unknown_samples_per_individual <- 2L
unknown_samples_per_tissue <- 2L
if (length(n_unknown_individuals) != 1L || !is.numeric(n_unknown_individuals) ||
  !is.finite(n_unknown_individuals) || n_unknown_individuals < 0 ||
  n_unknown_individuals != floor(n_unknown_individuals) ||
  length(n_unknown_tissues) != 1L || !is.numeric(n_unknown_tissues) ||
  !is.finite(n_unknown_tissues) || n_unknown_tissues < 0 ||
  n_unknown_tissues != floor(n_unknown_tissues) ||
    length(unknown_samples_per_individual) != 1L ||
    !is.numeric(unknown_samples_per_individual) ||
    !is.finite(unknown_samples_per_individual) ||
    unknown_samples_per_individual < 1 ||
    unknown_samples_per_individual != floor(unknown_samples_per_individual)) {
  stop("n_unknown_individuals and n_unknown_tissues must be non-negative integers; unknown_samples_per_individual must be a positive integer.")
}

meta_all <- data.table(sample = colnames(expr_vst))
meta_all[, ID := sub("^([^-]+-[^-]+).*", "\\1", sample)]
meta_all <- merge(meta_all, unique(sample_info[, .(sample = SAMPID, SMTS, SMTSD)]),
                  by = "sample")
meta_all <- meta_all[!is.na(SMTS) & SMTS != "" & !is.na(SMTSD) & SMTSD != ""]

# ---- Tissue similarity --------------------------------------------------------

# Correlation between tissue centroids over the most variable centroid genes.
tissue_similarity <- function(col, max_per_tissue = 100) {
  groups <- split(meta_all$sample, meta_all[[col]])
  groups <- groups[lengths(groups) >= 20]
  cent <- vapply(groups, function(s) {
    s <- if (length(s) > max_per_tissue) sample(s, max_per_tissue) else s
    rowMeans(expr_vst[, s, drop = FALSE])
  }, numeric(nrow(expr_vst)))
  top <- order(apply(cent, 1, var), decreasing = TRUE)[seq_len(min(5000, nrow(cent)))]
  cor(cent[top, , drop = FALSE])
}

set.seed(1)
sim_smtsd <- tissue_similarity("SMTSD")
sim_smts  <- tissue_similarity("SMTS")

# Choose k labels from `pool` by similarity to a random seed label.
pick_labels <- function(sim, pool, k, mode) {
  pool <- intersect(pool, rownames(sim))
  k <- min(k, length(pool))
  if (mode == "random") return(sample(pool, k))
  first <- sample(pool, 1)
  if (mode == "similar") {
    return(names(sort(sim[first, pool], decreasing = TRUE))[seq_len(k)])
  }
  chosen <- first  # dissimilar: farthest-first
  while (length(chosen) < k) {
    rest <- setdiff(pool, chosen)
    nearest <- vapply(rest, function(t) max(sim[t, chosen]), 1)
    chosen <- c(chosen, rest[which.min(nearest)])
  }
  chosen
}

# ---- Scenario construction ----------------------------------------------------

# Relabel a fraction of samples to a different label from the same set. The
# package needs at least 2 samples per observed label, so redraw until every
# label keeps that many.
introduce_misid <- function(label, rate, min_count = 2L, max_tries = 200L) {
  labs <- sort(unique(label))
  n_mis <- round(length(label) * rate)
  for (try in seq_len(max_tries)) {
    is_misid <- logical(length(label))
    is_misid[sample.int(length(label), n_mis)] <- TRUE
    new <- label
    new[is_misid] <- vapply(label[is_misid], function(l) sample(setdiff(labs, l), 1), "")
    if (all(table(factor(new, levels = labs)) >= min_count)) {
      return(list(label = new, is_misid = is_misid))
    }
  }
  NULL
}

make_tissue_scenario <- function(n_labels, n_per_label, set = "random") {
  # Labels need enough distinct donors to sample from.
  donors <- meta_all[, .(n = uniqueN(ID)), by = SMTS][n >= n_per_label, SMTS]
  if (length(donors) < n_labels) return(NULL)
  labs <- pick_labels(sim_smts, donors, n_labels, set)
  selected <- rbindlist(lapply(labs, function(l) {
    d <- meta_all[SMTS == l][sample(.N)]
    d <- d[!duplicated(ID)]
    if (nrow(d) < n_per_label) return(NULL)
    d <- d[seq_len(n_per_label)]
    d[, label_true := l]
  }))
  if (nrow(selected) != n_labels * n_per_label) return(NULL)
  selected
}

# n_per_label = Inf means "as many as possible": all samples of the donors
# covered by the most tissues in the set. A donor has at most about one sample
# per tissue, so n_tissues grows with n_per_label (at least 8).
make_individual_scenario <- function(n_labels, n_per_label, set = "random",
                                     n_tissues = NULL) {
  pool <- meta_all[, .N, by = SMTSD][N >= min_tissue_samples, SMTSD]
  if (is.null(n_tissues)) {
    n_tissues <- if (is.finite(n_per_label)) {
      max(8L, as.integer(n_per_label))
    } else {
      20L
    }
  }
  tis <- pick_labels(sim_smtsd, pool, n_tissues, set)
  d <- meta_all[SMTSD %in% tis]
  counts <- d[, .N, by = ID]
  elig <- if (is.finite(n_per_label)) counts[N >= n_per_label, ID] else
    counts[order(-N)][N >= 4L, ID]
  if (length(elig) < n_labels) return(NULL)
  keep <- if (is.finite(n_per_label)) sample(elig, min(n_labels, length(elig))) else
    head(elig, n_labels)
  d <- d[ID %in% keep][sample(.N)]
  if (is.finite(n_per_label)) d <- d[, head(.SD, n_per_label), by = ID]
  d[, label_true := ID]
  d[, tissues := paste(tis, collapse = "|")]
  d
}

build_scenario <- function(g) {
  set.seed(g$seed)
  n_unknown <- if (g$task == "tissue") {
    if ("n_unknown_tissues" %in% names(g)) g$n_unknown_tissues else
      n_unknown_tissues
  } else {
    if ("n_unknown_individuals" %in% names(g)) g$n_unknown_individuals else
      n_unknown_individuals
  }
  d <- if (g$task == "tissue") {
    make_tissue_scenario(g$n_labels, g$n_per_label, g$set)
  } else {
    make_individual_scenario(g$n_labels, g$n_per_label, g$set)
  }
  if (is.null(d) || uniqueN(d$label_true) < g$n_labels) return(NULL)
  mi <- introduce_misid(d$label_true, g$misid_rate)
  if (is.null(mi)) return(NULL)
  d[, `:=`(label_observed = mi$label, is_misid = mi$is_misid,
           is_unknown = FALSE)]
  if (n_unknown > 0L) {
    enrolled_labels <- unique(d$label_true)
    if (g$task == "tissue") {
      eligible <- meta_all[!SMTS %in% enrolled_labels,
                           .(n_donors = uniqueN(ID)), by = SMTS][
                             n_donors >= unknown_samples_per_tissue, SMTS]
      if (length(eligible) < n_unknown) {
        stop("Scenario ", g$scenario, ": not enough eligible unknown tissues (need ",
             n_unknown, ", found ", length(eligible), ").")
      }
      chosen <- sample(eligible, n_unknown)
      strangers <- rbindlist(lapply(chosen, function(tissue) {
        x <- meta_all[SMTS == tissue][sample(.N)]
        x <- x[!duplicated(ID)][seq_len(unknown_samples_per_tissue)]
        x[, label_true := tissue]
        x
      }))
      strangers[, label_observed := enrolled_labels[
        sample.int(length(enrolled_labels), .N, replace = TRUE)]]
    } else {
      enrolled_ids <- unique(d$ID)
      tissues <- unique(d$SMTSD)
      pool <- meta_all[SMTSD %in% tissues & !ID %in% enrolled_ids]
      eligible <- pool[, .N, by = ID][
        N >= unknown_samples_per_individual, ID]
      if (length(eligible) < n_unknown) {
        stop("Scenario ", g$scenario, ": not enough eligible unknown donors (need ",
             n_unknown, ", found ", length(eligible), ").")
      }
      chosen <- eligible[sample.int(length(eligible), n_unknown)]
      strangers <- pool[ID %in% chosen][
        , .SD[sample.int(.N, unknown_samples_per_individual)], by = ID]
      strangers[, `:=`(
        label_true = ID,
        label_observed = enrolled_labels[
          sample.int(length(enrolled_labels), .N, replace = TRUE)]
      )]
    }
    strangers[, `:=`(is_misid = TRUE, is_unknown = TRUE)]
    d <- rbindlist(list(d, strangers), use.names = TRUE, fill = TRUE)
  }
  d[, .(sample, ID, SMTS, SMTSD, label_true, label_observed, is_misid,
        is_unknown)]
}

# Samples x features matrix (most variable genes within the dataset).
build_gtex_dataset <- function(meta, n_features = 2000) {
  x <- expr_vst[, meta$sample, drop = FALSE]
  v <- apply(x, 1, var)
  x <- x[order(v, decreasing = TRUE)[seq_len(min(n_features, nrow(x)))], , drop = FALSE]
  t(x)
}

# ---- Scenario grid ------------------------------------------------------------

# Scenario numbers (and seeds) come from the full original grid, in its
# original order, with the extra high-rate block appended. Tissue sets are
# filtered afterwards, so the remaining scenarios keep the numbers and seeds of
# earlier runs and results can be compared scenario by scenario.
if (!exists("keep_sets")) keep_sets <- "random"
# Optional benchmark subset filters. Set these before sourcing to change them.
if (!exists("keep_rates")) keep_rates <- c(0, 0.05, 0.1, 0.2, 0.4)
if (!exists("gtex_n_labels")) gtex_n_labels <- c(5L, 10L, 20L)
if (!exists("gtex_n_per_label")) {
  gtex_n_per_label <- c(2L, 3L, 5L, 7L, 10L, 15L, 20L, 30L, 40L, 50L)
}
if (!exists("gtex_misid_rates")) {
  gtex_misid_rates <- c(0, 0.05, 0.1, 0.2, 0.4)
}
if (!exists("gtex_reps")) gtex_reps <- 1:3
if (!is.numeric(gtex_n_labels) || any(!is.finite(gtex_n_labels)) ||
    any(gtex_n_labels < 3L) ||
    any(gtex_n_labels != floor(gtex_n_labels))) {
  stop("gtex_n_labels must contain integers of at least 3.")
}
if (!is.numeric(gtex_n_per_label) || any(!is.finite(gtex_n_per_label)) ||
    any(gtex_n_per_label < 2L) ||
    any(gtex_n_per_label != floor(gtex_n_per_label))) {
  stop("gtex_n_per_label must contain integers of at least 2.")
}
if (!is.numeric(gtex_misid_rates) || any(!is.finite(gtex_misid_rates)) ||
    any(gtex_misid_rates < 0 | gtex_misid_rates > 1)) {
  stop("gtex_misid_rates must contain finite values from 0 to 1.")
}
grid <- rbind(
  CJ(task = "tissue",
     set = "random",
     n_labels = gtex_n_labels,
     n_per_label = gtex_n_per_label,
     misid_rate = gtex_misid_rates,
     rep = gtex_reps),
  CJ(task = "individual",
     set = "random",
     n_labels = gtex_n_labels,
     n_per_label = gtex_n_per_label,
     misid_rate = gtex_misid_rates,
     rep = gtex_reps)
)
grid[, scenario := .I]
grid[, seed := 5000L + scenario]
grid <- grid[set %in% keep_sets & misid_rate %in% keep_rates]

expand_unknown_grid <- function(task_grid, task, count, scenario_offset) {
  levels <- if (count == 0L) 0L else c(0L, as.integer(count))
  task_grid[, `:=`(base_scenario = scenario, base_seed = seed)]
  expanded <- task_grid[rep(seq_len(.N), each = length(levels))]
  unknown_count <- rep(levels, times = nrow(expanded) / length(levels))
  expanded[, `:=`(n_unknown_individuals = 0L, n_unknown_tissues = 0L)]
  expanded[[if (task == "tissue") "n_unknown_tissues" else
    "n_unknown_individuals"]] <- unknown_count
  expanded[, scenario := base_scenario +
    as.integer(unknown_count == 0L & length(levels) > 1L) * scenario_offset]
  expanded[, seed := base_seed]
  expanded
}

scenario_offset <- max(grid$scenario)
grid <- rbindlist(list(
  expand_unknown_grid(copy(grid[task == "tissue"]), "tissue",
                      n_unknown_tissues, scenario_offset),
  expand_unknown_grid(copy(grid[task == "individual"]), "individual",
                      n_unknown_individuals, scenario_offset)
), use.names = TRUE)

simulate_gtex_grid <- function(grid) {
  res <- lapply(seq_len(nrow(grid)), function(i) {
    m <- build_scenario(grid[i])
    if (is.null(m)) return(NULL)
    params <- copy(grid[i])
    params[, `:=`(
      unknown_samples_per_individual = if (task == "individual") {
        unknown_samples_per_individual
      } else {
        NA_integer_
      },
      unknown_samples_per_tissue = if (task == "tissue") {
        unknown_samples_per_tissue
      } else {
        NA_integer_
      }
    )]
    list(meta = m, params = params)
  })
  names(res) <- grid$scenario
  res[!vapply(res, is.null, logical(1))]
}

if (sys.nframe() == 0L) {
  gtex_sims <- simulate_gtex_grid(grid)
  cat(length(gtex_sims), "of", nrow(grid), "scenarios built\n")
  gtex_scenarios_out <- if (exists("gtex_scenarios_out")) {
    gtex_scenarios_out
  } else {
    "simulations/results/gtex_scenarios.rds"
  }
  dir.create(dirname(gtex_scenarios_out), recursive = TRUE, showWarnings = FALSE)
  saveRDS(gtex_sims, gtex_scenarios_out)
  cat("Saved:", gtex_scenarios_out, "\n")
}

# Running one scenario:
#   s <- gtex_sims[["1"]]
#   X <- build_gtex_dataset(s$meta)                      # samples x features
#   check_annotations(t(X), as.data.frame(s$meta), "sample", "label_observed",
#                     cv_folds = min(5, min(table(s$meta$label_observed))),
#                     detect_unknown = FALSE)
