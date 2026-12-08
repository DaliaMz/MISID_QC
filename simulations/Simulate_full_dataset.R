# Simulate repeated-sample data with label-driven and competing variance,
# and mis-identified labels.
# Grid: data type x label variance share x nuisance shares x samples/label.
library(data.table)
sys.source("simulations/Benchmark_grid.R", envir = environment())
source("simulations/runner_helpers.R")

if (sys.nframe() == 0L) {
  grid_opt <- parse_runner_args(commandArgs(trailingOnly = TRUE), list(
    n_labels = "25",
    n_per_label = "3,5,7,10,15,20,25,30",
    var_label = "0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.99",
    misid_rate = "0,0.025,0.05,0.1,0.2,0.4",
    reps = "1,2,3",
    n_features = "300",
    n_unknown_individuals = "1",
    unknown_samples_per_individual = "2",
    out = "simulations/results/simulated_datasets_v2.rds"
  ))
  n_labels <- as.integer(runner_vals(grid_opt$n_labels))
  n_per_label <- as.integer(runner_vals(grid_opt$n_per_label))
  var_label <- as.numeric(runner_vals(grid_opt$var_label))
  misid_rate <- as.numeric(runner_vals(grid_opt$misid_rate))
  reps <- as.integer(runner_vals(grid_opt$reps))
  n_features <- as.integer(grid_opt$n_features)
  n_unknown_individuals <- as.integer(grid_opt$n_unknown_individuals)
  unknown_samples_per_individual <- as.integer(grid_opt$unknown_samples_per_individual)
  grid_out <- grid_opt$out
}

# ---- Simulation -------------------------------------------------------------

# Latent log-scale = label + batch + numeric time + residual;
# variance shares sum to at most 1 (times sigma2_total).
simulate_latent <- function(n_labels, n_per_label, n_features,
                            var_label, var_discrete, var_cont,
                            n_batches = 4, sigma2_total = 1, shared_time = FALSE) {
  for (name in c("var_label", "var_discrete", "var_cont")) {
    value <- get(name)
    if (!is.numeric(value) || length(value) != 1L ||
        !is.finite(value) || value < 0) {
      stop(name, " must be a non-negative finite number.")
    }
  }
  if (var_label + var_discrete + var_cont > 1) {
    stop("Variance shares sum to more than 1.")
  }
  n     <- n_labels * n_per_label
  label <- rep(seq_len(n_labels), each = n_per_label)
  # Discrete batch and continuous time are assigned independently of label
  batch <- sample.int(n_batches, n, replace = TRUE)
  # shared_time = TRUE: every label has the same evenly spaced time points (sample j of each label at the j-th point)
  time  <- if (shared_time) rep(seq(0, 1, length.out = n_per_label), times = n_labels) else runif(n)

  fscale <- sqrt(rexp(n_features))
  fscale <- fscale / sqrt(mean(fscale^2))
  sd_mat <- function(k, v) matrix(rnorm(k * n_features), k, n_features) *
    rep(fscale * sqrt(sigma2_total * v), each = k)

  # Smooth time effect: linear + quadratic trend (orthogonal, unit-variance bases),
  # each with feature-specific random coefficients and half of the time variance share.
  time_effect <- function(v) {
    if (v == 0) return(matrix(0, n, n_features))
    deg <- min(2, length(unique(time)) - 1)
    B <- scale(poly(time, deg))
    # With only 2 unique time points a quadratic is unidentifiable, so the linear term takes all of v
    vk <- if (deg == 2) v / 2 else v
    Reduce(`+`, lapply(seq_len(deg), function(d) B[, d] %*% sd_mat(1, vk)))
  }

  z <- sd_mat(n_labels, var_label)[label, , drop = FALSE] +
    sd_mat(n_batches, var_discrete)[batch, , drop = FALSE] +
    time_effect(var_cont) +
    sd_mat(n, max(0, 1 - var_label - var_discrete - var_cont))
  list(z = z, label = label, batch = batch, time = time)
}

# Map latent values to the observed (log-scale) data type.
to_observed <- function(z, type) {
  n <- nrow(z); p <- ncol(z)
  switch(type,
    gaussian = z,
    rnaseq = {
      base <- rnorm(p, 5, 2)
      lib  <- exp(rnorm(n, 0, 0.3))
      mu   <- exp(z + rep(base, each = n)) * lib
      size <- 1 / (0.1 + 1 / sqrt(colMeans(mu) + 1))
      counts <- matrix(rnbinom(n * p, mu = mu, size = rep(size, each = n)), n, p)
      log2((counts + 0.5) / (rowSums(counts) + 1) * 1e6)
    },
    olink = {
      # NPX is log2; censor at a per-assay limit of detection
      npx <- z / log(2) + rep(rnorm(p, 4, 1.5), each = n) + rnorm(n * p, 0, 0.2)
      lod <- apply(npx, 2, quantile, probs = 0.05)
      pmax(npx, rep(lod, each = n))
    },
    stop("unknown type: ", type)
  )
}

# Relabel a fraction of samples to a different random label. The package needs
# at least 2 samples per observed label, so redraw (rarely needed at low rates)
# until every label keeps that many.
introduce_misid <- function(label, rate, min_count = 2L, max_tries = 200L) {
  n <- length(label); K <- max(label)
  for (try in seq_len(max_tries)) {
    is_misid <- logical(n)
    is_misid[sample.int(n, round(n * rate))] <- TRUE
    new <- label
    # Offset in 1..(K-1) guarantees a different label
    new[is_misid] <- (label[is_misid] - 1L + sample.int(K - 1L, sum(is_misid), replace = TRUE)) %% K + 1L
    if (all(tabulate(new, K) >= min_count)) break
  }
  list(label = new, is_misid = is_misid)
}

simulate_dataset <- function(type, var_label, var_discrete, var_cont, n_per_label,
                             n_labels = 25, n_features = 300, misid_rate = 0.1,
                             n_batches = 4, shared_time = TRUE,
                             n_unknown_individuals = 1L,
                             unknown_samples_per_individual = 2L) {
  if (length(n_unknown_individuals) != 1L || !is.numeric(n_unknown_individuals) ||
      !is.finite(n_unknown_individuals) || n_unknown_individuals < 0 ||
      n_unknown_individuals != floor(n_unknown_individuals) ||
      length(unknown_samples_per_individual) != 1L ||
      !is.numeric(unknown_samples_per_individual) ||
      !is.finite(unknown_samples_per_individual) ||
      unknown_samples_per_individual < 1 ||
      unknown_samples_per_individual != floor(unknown_samples_per_individual) ||
      unknown_samples_per_individual > n_per_label) {
    stop("n_unknown_individuals must be a non-negative integer and unknown_samples_per_individual must be an integer between 1 and n_per_label.")
  }
  sim <- simulate_latent(n_labels + n_unknown_individuals, n_per_label, n_features,
                         var_label, var_discrete, var_cont, n_batches,
                         shared_time = shared_time)
  enrolled <- which(sim$label <= n_labels)
  unknown <- if (n_unknown_individuals > 0L) {
    unlist(lapply(seq_len(n_unknown_individuals), function(i) {
      indices <- which(sim$label == n_labels + i)
      indices[sample.int(length(indices), unknown_samples_per_individual)]
    }), use.names = FALSE)
  } else {
    integer()
  }
  keep <- c(enrolled, unknown)
  X <- to_observed(sim$z[keep, , drop = FALSE], type)
  mi <- introduce_misid(sim$label[enrolled], misid_rate)
  unknown_labels <- if (length(unknown)) {
    sample.int(n_labels, length(unknown), replace = TRUE)
  } else {
    integer()
  }
  label_true <- sim$label[keep]
  is_unknown <- label_true > n_labels
  ids <- sprintf("S%05d", seq_along(keep))
  dimnames(X) <- list(ids, sprintf("F%04d", seq_len(n_features)))
  list(
    X = X,
    meta = data.table(sample = ids, label_true = label_true,
                      label_observed = c(mi$label, unknown_labels),
                      is_misid = c(mi$is_misid, rep(TRUE, length(unknown))),
                      is_unknown = is_unknown,
                      batch = sim$batch[keep], time = sim$time[keep])
  )
}

# ---- Scenario grid ----------------------------------------------------------

# One crossed design, so every effect is estimated on the same footing:
# Full factorial requested for label-signal sensitivity:
# 25 individuals, 3/5/7/10/15/20/25/30 samples per individual,
# 11 label-variance shares, 6 mislabel rates, and 3 repetitions.
# Discrete and continuous nuisance variance are fixed at zero.
if (!exists("n_labels")) n_labels <- 25L
if (!exists("n_per_label")) n_per_label <- c(3L, 5L, 7L, 10L, 15L, 20L, 25L, 30L)
if (!exists("var_label")) {
  var_label <- c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5,
                 0.6, 0.7, 0.8, 0.9, 0.99)
}
if (!exists("misid_rate")) misid_rate <- c(0, 0.025, 0.05, 0.1, 0.2, 0.4)
if (!exists("reps")) reps <- 1:3
if (!exists("grid_out")) grid_out <- "simulations/results/simulated_datasets_v2.rds"
if (!exists("n_features")) n_features <- 300L

grid <- CJ(
  type = "gaussian",
  var_label = var_label,
  n_labels = n_labels,
  n_per_label = n_per_label,
  misid_rate = misid_rate,
  rep = reps,
  sorted = FALSE
)
grid[, `:=`(
  nuisance = "none",
  var_discrete = 0,
  var_cont = 0
)]
stopifnot(all(grid$var_label + grid$var_discrete + grid$var_cont <= 1))
grid[, scenario := .I]
grid[, seed := 1000L + scenario]
if (!exists("n_unknown_individuals")) n_unknown_individuals <- 1L
if (!exists("unknown_samples_per_individual")) unknown_samples_per_individual <- 2L
grid[, unknown_samples_per_individual := unknown_samples_per_individual]
if (n_unknown_individuals == 0L) {
  grid[, n_unknown_individuals := 0L]
} else {
  no_unknown_grid <- copy(grid)
  no_unknown_grid[, `:=`(
    scenario = scenario + max(grid$scenario),
    n_unknown_individuals = 0L
  )]
  grid[, n_unknown_individuals := n_unknown_individuals]
  grid <- rbind(grid, no_unknown_grid, use.names = TRUE)
}

# Each scenario has its own seed, so changing the grid does not change the
# data of the remaining scenarios.
simulate_grid <- function(grid, ...) {
  res <- lapply(seq_len(nrow(grid)), function(i) {
    g <- grid[i]
    set.seed(g$seed)
    args <- list(
      g$type, g$var_label, g$var_discrete, g$var_cont, g$n_per_label,
      misid_rate = g$misid_rate,
      n_unknown_individuals = g$n_unknown_individuals,
      unknown_samples_per_individual = g$unknown_samples_per_individual
    )
    if ("n_labels" %in% names(g) && !("n_labels" %in% names(list(...)))) {
      args$n_labels <- g$n_labels
    }
    extra <- list(...)
    args <- c(args, extra)
    d <- do.call(simulate_dataset, args)
    d$params <- g
    d
  })
  names(res) <- grid$scenario
  res
}

if (sys.nframe() == 0L) {
  sims <- simulate_grid(grid, n_features = n_features)
  # Run from the repo root so this lands where the runner looks for it.
  dir.create(dirname(grid_out), recursive = TRUE, showWarnings = FALSE)
  saveRDS(sims, grid_out)
}
