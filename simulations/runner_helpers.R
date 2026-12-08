parse_runner_args <- function(args, opt) {
  for (arg in args) {
    if (!grepl("=", arg, fixed = TRUE)) {
      stop("Arguments must be key=value.")
    }
    parts <- strsplit(arg, "=", fixed = TRUE)[[1]]
    if (!parts[1] %in% names(opt)) {
      stop("Unknown argument: ", parts[1])
    }
    opt[[parts[1]]] <- paste(parts[-1], collapse = "=")
  }
  opt
}

runner_vals <- function(x) {
  values <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
  values[nzchar(values)]
}

runner_bool <- function(x, name) {
  values <- toupper(runner_vals(x))
  if (!length(values) || any(!values %in% c("TRUE", "FALSE"))) {
    stop(name, " must contain TRUE or FALSE.")
  }
  values == "TRUE"
}
