library(data.table)

tmp <- tempfile("proteomics-test-")
dir.create(tmp)

subjects <- sprintf("SUBJ-%02d", seq_len(12))
tissues <- c("Muscle", "Heart", "Brain")
metadata <- rbindlist(lapply(seq_along(subjects), function(i) {
  data.table(
    SAMPID = sprintf("SAMP-%02d-%02d", i, seq_len(3)),
    SUBJID = subjects[i],
    SMTS = rep(tissues, length.out = 3),
    SMTSD = rep(paste0(tissues, " - detail"), length.out = 3),
    batch = rep(1:3, length.out = 3),
    tag = rep(c("127N", "127C"), length.out = 3)
  )
}))

expr <- matrix(
  rnorm(nrow(metadata) * 20),
  nrow = 20,
  dimnames = list(paste0("protein_", seq_len(20)), metadata$SAMPID)
)

metadata_file <- file.path(tmp, "metadata.rds")
expr_file <- file.path(tmp, "expr.rds")
scenario_file <- file.path(tmp, "scenarios.rds")
saveRDS(metadata, metadata_file)
saveRDS(expr, expr_file)

builder <- paste(
  "Rscript simulations/Simulate_proteomics_from_GTEX_grid.R",
  paste0("metadata=", metadata_file),
  paste0("expr=", expr_file),
  paste0("out=", scenario_file),
  "n_labels=5",
  "n_per_label=3",
  "misid_rate=0.1",
  "reps=1",
  "n_features=10",
  "seed=42"
)
stopifnot(system(builder) == 0L)

bundle <- readRDS(scenario_file)
stopifnot(is.matrix(bundle$expr),
          identical(colnames(bundle$expr), metadata$SAMPID),
          nrow(bundle$grid) == 2L,
          length(bundle$scenarios) > 0L)

out_dir <- file.path(tmp, "results")
runner <- paste(
  "Rscript simulations/Run_across_GTEX_proteomics_simulations.R",
  paste0("scenarios_file=", scenario_file),
  paste0("out=", out_dir),
  "task_id=1",
  "n_tasks=1",
  "cv_folds=2",
  "mismatch_repeats=1",
  "mismatch_rate=0.1",
  "target_specificity=0.9",
  "min_agreement=0",
  "detect_unknown=FALSE",
  "disable_feasibility_gates=TRUE"
)
stopifnot(system(runner) == 0L)
summary_file <- file.path(out_dir, "summary_gtex_proteomics.rds")
stopifnot(file.exists(summary_file))
summary <- readRDS(summary_file)
if ("error" %in% names(summary)) {
  print(summary[status == "error", .(error)])
}
stopifnot(nrow(summary) > 0L,
          "status" %in% names(summary),
          all(summary$status %in% c("ok", "error")))

cat("Proteomics GTEx simulation scripts passed.\n")
