# Build tissue-identification and individual-identification scenarios from
# GTEx proteomics sample metadata and a protein-by-sample expression matrix.

suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
opt <- list(
  metadata = Sys.getenv("GTEX_PROTEOMICS_METADATA",
                        "../GTEX_Protein/Jiang2020/gtex_proteomics_metadata.rds"),
  expr = Sys.getenv("GTEX_PROTEOMICS_EXPR",
                    "../GTEX_Protein/Jiang2020/gtex_proteomics_expression.rds"),
  out = Sys.getenv("GTEX_PROTEOMICS_SCENARIOS",
                   "simulations/results/gtex_proteomics_scenarios.rds"),
  n_labels = "5,10,20",
  n_per_label = "2,3,5,7,10,15,20,30,40,50",
  misid_rate = "0,0.05,0.1,0.2,0.4",
  reps = "1,2,3",
  seed = "10000",
  n_features = "2000"
)
for (arg in args) {
  if (!grepl("=", arg, fixed = TRUE)) {
    stop("Arguments must be key=value.")
  }
  parts <- strsplit(arg, "=", fixed = TRUE)[[1]]
  if (!parts[1] %in% names(opt)) stop("Unknown argument: ", parts[1])
  opt[[parts[1]]] <- paste(parts[-1], collapse = "=")
}

as_vals <- function(x) strsplit(x, ",", fixed = TRUE)[[1]]
as_integers <- function(x) {
  values <- suppressWarnings(as.integer(as_vals(x)))
  if (!length(values) || any(!is.finite(values)) || any(values < 1L)) {
    stop("Integer-valued arguments must contain positive integers.")
  }
  values
}
as_rates <- function(x) {
  values <- suppressWarnings(as.numeric(as_vals(x)))
  if (!length(values) || any(!is.finite(values)) ||
      any(values < 0 | values > 1)) {
    stop("Mislabel rates must contain finite values from 0 to 1.")
  }
  values
}

load_metadata <- function(path) {
  if (!file.exists(path)) stop("Proteomics metadata file does not exist: ", path)
  ext <- tolower(tools::file_ext(path))
  meta <- if (ext == "rds") readRDS(path) else
    data.table::fread(path)
  meta <- as.data.frame(meta)
  required <- c("SAMPID", "SUBJID", "SMTS", "SMTSD")
  missing <- setdiff(required, names(meta))
  if (length(missing)) {
    stop("Proteomics metadata is missing columns: ", paste(missing, collapse = ", "))
  }
  if (anyNA(meta[, required]) || any(!nzchar(as.character(meta[, required])))) {
    stop("Proteomics metadata identifiers and tissue columns must be non-missing.")
  }
  if (anyDuplicated(as.character(meta$SAMPID))) {
    stop("Proteomics metadata SAMPID values must be unique.")
  }
  as.data.table(meta)
}

load_expression <- function(path, metadata) {
  if (!file.exists(path)) stop("Proteomics expression file does not exist: ", path)
  ext <- tolower(tools::file_ext(path))
  obj <- if (ext == "rds") readRDS(path) else data.table::fread(path)

  if (is.list(obj) && !is.data.frame(obj)) {
    candidates <- c("expr", "expression", "X", "matrix")
    found <- intersect(candidates, names(obj))
    if (!length(found)) stop("Proteomics RDS list must contain expr, expression, X, or matrix.")
    obj <- obj[[found[1]]]
  }
  sample_ids <- as.character(metadata$SAMPID)
  if (is.data.frame(obj) && "SAMPID" %in% names(obj)) {
    obj <- as.data.frame(obj)
    rownames(obj) <- as.character(obj$SAMPID)
    obj$SAMPID <- NULL
    obj <- t(as.matrix(obj))
  } else if (is.data.frame(obj)) {
    obj_names <- names(obj)
    if (length(obj_names) > 1L &&
        all(obj_names[-1L] %in% sample_ids)) {
      feature_names <- as.character(obj[[1L]])
      obj <- as.matrix(obj[, -1L, drop = FALSE])
      rownames(obj) <- feature_names
      storage.mode(obj) <- "double"
    } else if (all(as.character(obj[[1L]]) %in% sample_ids)) {
      sample_names <- as.character(obj[[1L]])
      obj[[1L]] <- NULL
      obj <- t(as.matrix(obj))
      colnames(obj) <- sample_names
    } else {
      obj <- as.matrix(obj)
    }
  } else {
    obj <- as.matrix(obj)
  }
  storage.mode(obj) <- "double"
  if (nrow(obj) < 1L || ncol(obj) < 1L) {
    stop("Proteomics expression must be non-empty.")
  }
  if (any(!is.finite(obj))) {
    stop("Proteomics expression must contain only finite values.")
  }

  if (!is.null(colnames(obj)) && all(sample_ids %in% colnames(obj))) {
    obj <- obj[, sample_ids, drop = FALSE]
  } else if (!is.null(rownames(obj)) && all(sample_ids %in% rownames(obj))) {
    obj <- t(obj[sample_ids, , drop = FALSE])
  } else {
    stop("Proteomics expression sample names do not match SAMPID values.")
  }
  if (anyDuplicated(colnames(obj))) {
    stop("Proteomics expression must have unique sample names.")
  }
  obj
}

metadata <- load_metadata(opt$metadata)
expr <- load_expression(opt$expr, metadata)
metadata <- metadata[match(colnames(expr), as.character(metadata$SAMPID)), , drop = FALSE]

n_labels <- as_integers(opt$n_labels)
n_per_label <- as_integers(opt$n_per_label)
misid_rates <- as_rates(opt$misid_rate)
reps <- as_integers(opt$reps)
base_seed <- suppressWarnings(as.integer(opt$seed))
if (!is.finite(base_seed)) stop("seed must be an integer.")

grid <- CJ(
  task = c("tissue", "individual"),
  n_labels = n_labels,
  n_per_label = n_per_label,
  misid_rate = misid_rates,
  rep = reps,
  sorted = FALSE
)
grid[, scenario := .I]
grid[, seed := base_seed + scenario]

introduce_misid <- function(labels, rate) {
  n <- length(labels)
  classes <- sort(unique(labels))
  n_mis <- round(n * rate)
  if (!n_mis) return(list(label = labels, is_misid = rep(FALSE, n)))
  for (attempt in seq_len(1000L)) {
    is_misid <- rep(FALSE, n)
    is_misid[sample.int(n, n_mis)] <- TRUE
    observed <- labels
    observed[is_misid] <- vapply(labels[is_misid], function(label) {
      sample(setdiff(classes, label), 1L)
    }, character(1))
    if (all(table(factor(observed, levels = classes)) >= 2L)) {
      return(list(label = observed, is_misid = is_misid))
    }
  }
  NULL
}

make_tissue_scenario <- function(row) {
  counts <- metadata[, .(n_subjects = uniqueN(SUBJID)), by = SMTS]
  tissue_pool <- counts[n_subjects >= row$n_per_label, SMTS]
  if (length(tissue_pool) < row$n_labels) return(NULL)
  tissues <- sample(tissue_pool, row$n_labels)
  selected <- rbindlist(lapply(tissues, function(tissue) {
    rows <- metadata[SMTS == tissue]
    subjects <- unique(rows$SUBJID)
    if (length(subjects) < row$n_per_label) return(NULL)
    chosen_subjects <- sample(subjects, row$n_per_label)
    rbindlist(lapply(chosen_subjects, function(subject) {
      candidate <- rows[SUBJID == subject]
      candidate[sample.int(nrow(candidate), 1L)]
    }))
  }))
  if (is.null(selected) || nrow(selected) != row$n_labels * row$n_per_label) {
    return(NULL)
  }
  selected[, label_true := SMTS]
  selected
}

make_individual_scenario <- function(row) {
  subject_counts <- metadata[, .N, by = SUBJID]
  subject_pool <- subject_counts[N >= row$n_per_label, SUBJID]
  if (length(subject_pool) < row$n_labels) return(NULL)
  subjects <- sample(subject_pool, row$n_labels)
  selected <- rbindlist(lapply(subjects, function(subject) {
    candidate <- metadata[SUBJID == subject]
    candidate[sample.int(nrow(candidate), row$n_per_label)]
  }))
  if (nrow(selected) != row$n_labels * row$n_per_label) return(NULL)
  selected[, label_true := SUBJID]
  selected
}

build_scenario <- function(row) {
  set.seed(row$seed)
  selected <- if (identical(row$task, "tissue")) {
    make_tissue_scenario(row)
  } else {
    make_individual_scenario(row)
  }
  if (is.null(selected) || uniqueN(selected$label_true) < row$n_labels) return(NULL)
  misid <- introduce_misid(selected$label_true, row$misid_rate)
  if (is.null(misid)) return(NULL)
  selected[, `:=`(
    label_observed = misid$label,
    is_misid = misid$is_misid,
    is_unknown = FALSE
  )]
  list(
    meta = selected[, .(
      sample = SAMPID, SUBJID, SMTS, SMTSD,
      batch = if ("batch" %in% names(selected)) batch else NA_real_,
      tag = if ("tag" %in% names(selected)) tag else NA_character_,
      label_true, label_observed, is_misid, is_unknown
    )],
    params = as.data.frame(row)
  )
}

scenarios <- lapply(seq_len(nrow(grid)), function(i) build_scenario(grid[i]))
names(scenarios) <- grid$scenario
scenarios <- scenarios[!vapply(scenarios, is.null, logical(1))]

dir.create(dirname(opt$out), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(
  expr = expr,
  metadata = metadata,
  scenarios = scenarios,
  grid = grid,
  params = list(
    n_labels = n_labels,
    n_per_label = n_per_label,
    misid_rate = misid_rates,
    reps = reps,
    n_features = suppressWarnings(as.integer(opt$n_features))
  )
), opt$out)

feasible <- rbindlist(lapply(scenarios, `[[`, "params"), fill = TRUE)
cat(sprintf(
  "Built %d feasible proteomics scenarios of %d grid rows.\n",
  length(scenarios), nrow(grid)
))
if (nrow(feasible)) {
  cat("Feasible combinations by task:\n")
  print(feasible[, .N, by = .(task, n_labels, n_per_label)][
    order(task, n_labels, n_per_label)])
}
cat("Saved:", opt$out, "\n")
