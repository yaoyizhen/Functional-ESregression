#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
source_dir <- dirname(script)
source(file.path(source_dir, "estimation.R"))

# Read saved replications from output_dir and write their combined prediction CSV there.
collect_predictions <- function(output_dir) {
  paths <- list.files(file.path(output_dir, "parts"), "^rep_[0-9]+[.]rds$",
                      recursive = TRUE, full.names = TRUE)
  if (!length(paths)) stop("No saved prediction replications in ", output_dir)
  saved <- lapply(paths, readRDS)
  unavailable <- vapply(saved, function(part) !is.null(part$error), logical(1))
  if (any(unavailable)) stop("Failed replication recorded in ", paths[which(unavailable)[1L]])
  environments <- lapply(saved, "[[", "environment")
  stopifnot(all(vapply(environments, identical, logical(1), environments[[1L]])))
  data <- do.call(rbind, lapply(saved, "[[", "result"))
  keys <- c("lambda", "neff", "tau", "replicate")
  stopifnot(!anyDuplicated(data[keys]))
  data <- with(data, data[order(-lambda, neff, -tau, replicate), ])
  write.csv(data, file.path(output_dir, "prediction_results.csv"), row.names = FALSE)
  print(with(data, table(lambda, neff, tau)))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 2L && args[1L] == "collect") {
  collect_predictions(args[2L])
} else {
  if (length(args) != 6L) {
    stop("Use run_predictions.R <lambda> <neff> <tau> <first> <last> <output-dir>, or collect <output-dir>")
  }
  lambda <- as.numeric(args[1L])
  neff <- as.integer(args[2L])
  tau <- as.numeric(args[3L])
  first <- as.integer(args[4L])
  last <- as.integer(args[5L])
  stopifnot(lambda %in% c(0, .5), neff %in% c(100L, 200L, 400L),
            tau %in% c(.2, .1, .05), is.finite(first), is.finite(last),
            first >= 1L, last <= 200L, first <= last)
  packages <- c("fdapace", "quantreg", "esreg", "conquer")
  for (package in packages) {
    if (!requireNamespace(package, quietly = TRUE)) stop("Install package ", package)
  }
  fingerprints <- unname(tools::md5sum(c(file.path(source_dir, "estimation.R"), script)))
  environment <- list(R = R.version.string, platform = R.version$platform, RNG = RNGkind(),
                      packages = vapply(packages, function(p) as.character(packageVersion(p)), ""),
                      fingerprints = fingerprints)
  folder <- file.path(args[6L], "parts", paste0("lambda", lambda),
                      sprintf("neff%d_tau%03d", neff, round(100 * tau)))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (seed in seq.int(first, last)) {
    file <- file.path(folder, sprintf("rep_%03d.rds", seed))
    if (file.exists(file)) {
      previous <- readRDS(file)
      if (!identical(previous$environment, environment) || !is.null(previous$error)) {
        stop("Incompatible or failed saved replication in ", file)
      }
      next
    }
    key <- data.frame(lambda = lambda, neff = neff, tau = tau, n_train = ceiling(neff / tau),
                      replicate = seed)
    fit <- tryCatch(GetResult(seed, neff, tau, alpha = 3, beta_q = 3, gamma_e = 3,
                              lamb = lambda, noisesd = 1, prediction_metrics = TRUE),
                    error = function(error) error)
    part <- if (inherits(fit, "error")) {
      list(environment = environment, error = conditionMessage(fit))
    } else {
      list(environment = environment, result = data.frame(key, fit))
    }
    temporary <- tempfile(".prediction-", tmpdir = folder)
    saveRDS(part, temporary)
    if (file.exists(file) || !file.rename(temporary, file)) {
      unlink(temporary)
      stop("Could not save replication without overwriting ", file)
    }
    if (inherits(fit, "error")) stop(conditionMessage(fit))
  }
}
