## Joint quantile and ES linearity diagnostics for the real-data applications.
## Requires quantreg. The design is held fixed throughout the bootstrap.

# X is the design matrix. label identifies the matrix in a rank error.
jl_qr <- function(X, label) {
  fit <- qr(X, tol = 1e-9)
  if (fit$rank != ncol(X)) stop(label, " is rank deficient")
  fit
}

# z contains the scores to evaluate. reference contains the scores used to place knots.
jl_spline <- function(z, reference) {
  k <- as.numeric(quantile(reference, c(.05, .35, .65, .95), type = 7))
  if (min(diff(k)) <= 1e-9) stop("Repeated spline knots")
  cubic <- function(j) pmax(z - k[j], 0)^3
  vapply(1:2, function(j) {
    (cubic(j) - (k[4L] - k[j]) / (k[4L] - k[3L]) * cubic(3L) +
       (k[3L] - k[j]) / (k[4L] - k[3L]) * cubic(4L)) / (k[4L] - k[1L])^2
  }, numeric(length(z)))
}

# input contains the signed response, partitions, standardized scores, and BMI age.
# outcome identifies the application and determines the design and reference rows.
joint_linearity_design <- function(input, outcome) {
  stopifnot(length(outcome) == 1L, outcome %in% c("bmi_upper", "fx_lower", "fx_upper"))
  bmi <- outcome == "bmi_upper"
  pcs <- paste0("pc", seq_len(if (bmi) 3L else 4L))
  required <- c("partition", "y", pcs, if (bmi) "age")
  if (!is.data.frame(input) || any(!required %in% names(input))) {
    stop("Missing diagnostic input columns: ", paste(setdiff(required, names(input)), collapse = ", "))
  }
  expected_partition <- if (bmi) rep("diagnostic", 2349L) else
    rep(c("basis", "gap", "diagnostic"), c(1707L, 5L, 1134L))
  stopifnot(identical(as.character(input$partition), expected_partition))
  if ("row_id" %in% names(input)) stopifnot(!anyNA(input$row_id), !anyDuplicated(input$row_id))
  if (!bmi && "predictor_date" %in% names(input)) {
    predictor <- as.Date(input$predictor_date)
    stopifnot(!anyNA(predictor), !is.unsorted(predictor, strictly = TRUE))
    if ("response_date" %in% names(input)) {
      response <- as.Date(input$response_date)
      stopifnot(!anyNA(response), all(predictor < response),
                identical(head(response, -1L), tail(predictor, -1L)))
    }
  }
  diagnostic <- input$partition == "diagnostic"
  reference <- if (bmi) diagnostic else input$partition == "basis"
  pc <- as.matrix(input[pcs])
  stopifnot(is.numeric(pc), all(is.finite(pc)), is.numeric(input$y),
            all(is.finite(input$y) & input$y <= 0))
  B <- cbind(intercept = 1, pc[diagnostic, , drop = FALSE])
  if (bmi) {
    stopifnot(is.numeric(input$age), all(is.finite(input$age)))
    B <- cbind(B, age = input$age[diagnostic])
  }
  qb <- jl_qr(B, "Baseline design")
  z <- pc[diagnostic, 1:3, drop = FALSE]
  raw <- list(
    Sq3 = z^2,
    Q3 = cbind(z^2, combn(3L, 2L, function(j) z[, j[1L]] * z[, j[2L]])),
    Trig3 = cbind(sin(z), cos(z)),
    Spline3 = do.call(cbind, lapply(seq_len(3L), function(j) {
      jl_spline(z[, j], pc[reference, j])
    }))
  )
  H <- lapply(raw, function(X) {
    residual <- qr.resid(qb, X)
    spread <- sqrt(colMeans(residual^2))
    if (any(!is.finite(spread) | spread == 0)) stop("Aliased nonlinear basis column")
    scaled <- sweep(residual, 2L, spread, "/")
    jl_qr(scaled, "Residualized nonlinear design")
    scaled
  })
  y <- input$y[diagnostic]
  response_sd <- sd(y)
  center <- median(y)
  stopifnot(is.finite(response_sd), response_sd > 0)
  list(B = B, H = H, y = (y - center) / response_sd, n = nrow(B),
       reference_n = sum(reference), pc = length(pcs), response_sd = response_sd,
       center = center, outcome = outcome)
}

# X is the regression design, y is the signed and standardized response, and tau
# is the lower-tail probability. weights gives one positive weight per row.
jl_q_fit <- function(X, y, tau, weights) {
  weighted_X <- weights * X
  weighted_y <- weights * y
  warnings <- character()
  for (solver in c("fn", "br")) {
    notices <- character()
    fit <- tryCatch(withCallingHandlers(
      quantreg::rq.fit(weighted_X, weighted_y, tau = tau, method = solver),
      warning = function(w) {
        notices <<- c(notices, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = identity)
    if (inherits(fit, "error")) notices <- c(notices, conditionMessage(fit))
    warnings <- c(warnings, notices)
    severe <- any(grepl("converg|singular|infeasib|iteration", notices, ignore.case = TRUE))
    if (!inherits(fit, "error") && !severe && all(is.finite(fit$coefficients))) {
      return(list(coef = as.numeric(fit$coefficients), warnings = warnings))
    }
  }
  stop("Quantile regression fit failed: ", paste(unique(warnings), collapse = " | "))
}

# X is the named list of baseline and augmented designs. p counts the baseline
# columns. y, tau, and weights specify the response, tail probability, and row weights.
jl_joint_coef <- function(X, p, y, tau, weights) {
  # Fit the baseline quantile, followed by Sq3, Q3, Trig3, and Spline3.
  # The augmented quantile for each basis is used in its own ES fit.
  quantile <- lapply(X, jl_q_fit, y = y, tau = tau, weights = weights)
  root_w <- sqrt(weights)
  basis <- setdiff(names(X), "L")
  coefficients <- lapply(basis, function(name) {
    design <- X[[name]]
    extra <- seq.int(p + 1L, ncol(design))
    a <- quantile[[name]]$coef
    q <- drop(design %*% a)
    u <- q - pmax(q - y, 0) / tau
    fit <- jl_qr(root_w * design, "Weighted ES design")
    d <- qr.coef(fit, root_w * u)
    c(a[extra], d[extra])
  })
  names(coefficients) <- basis
  value <- unlist(coefficients, use.names = FALSE)
  if (!all(is.finite(value))) stop("Nonfinite coefficient in a joint fit")
  list(coef = value, warnings = unique(unlist(lapply(quantile, "[[", "warnings"))))
}

# seed initializes the random-number generator. expr is evaluated with that seed.
jl_random_state <- function(seed, expr) {
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  force(expr)
}

# V is the estimated covariance matrix of the joint coefficient vector.
jl_covariance_inverse <- function(V) {
  V <- (V + t(V)) / 2
  values <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  if (any(!is.finite(values)) || min(values) <= max(values) * 1e-9 || min(values) <= 0) {
    stop("Restriction covariance is singular or ill-conditioned")
  }
  list(inverse = chol2inv(chol(V)), condition = max(values) / min(values))
}

# numerator is one plus the exceedance count. denominator is one plus the usable draw count.
jl_p_value_3dp <- function(numerator, denominator) {
  # Use the integer Monte Carlo counts to round exact half steps upward.
  units <- (2000 * numerator + denominator) %/% (2 * denominator)
  if (units == 0) formatC(numerator / denominator, digits = 2, format = "e")
  else sprintf("%.3f", units / 1000)
}

# design is the fixed output of joint_linearity_design. tau is the tail probability,
# B is the number of bootstrap draws, and seed initializes their random weights.
jl_one_tail <- function(design, tau, B, seed) {
  X <- c(list(L = design$B), lapply(design$H, function(h) cbind(design$B, h)))
  p <- ncol(design$B)
  y <- design$y
  n <- length(y)
  original <- jl_joint_coef(X, p, y, tau, rep(1, n))
  dims <- 2L * vapply(design$H, ncol, integer(1L))
  cols <- split(seq_len(sum(dims)), rep(seq_along(dims), dims))
  draws <- jl_random_state(seed, {
    values <- matrix(NA_real_, nrow = B, ncol = sum(dims))
    failed <- rep("", B)
    warning <- logical(B)
    for (b in seq_len(B)) {
      weights <- rexp(n)
      fit <- tryCatch(jl_joint_coef(X, p, y, tau, weights), error = identity)
      if (inherits(fit, "error")) {
        failed[b] <- conditionMessage(fit)
      } else {
        values[b, ] <- fit$coef
        warning[b] <- length(fit$warnings) > 0L
      }
    }
    list(values = values, failed = failed, warning = warning)
  })
  keep <- !nzchar(draws$failed)
  differences <- sweep(draws$values[keep, , drop = FALSE], 2L, original$coef)
  tests <- lapply(seq_along(dims), function(j) {
    pivot <- differences[, cols[[j]], drop = FALSE]
    reason <- if (mean(!keep) > .02) "Failed-draw fraction exceeds 2%" else ""
    if (!nzchar(reason) && sum(keep) <= dims[j]) reason <- "Insufficient draws for a full-rank covariance"
    V <- if (nzchar(reason)) NULL else tryCatch(jl_covariance_inverse(cov(pivot)), error = identity)
    if (inherits(V, "error")) reason <- conditionMessage(V)
    statistic <- p_value <- condition <- NA_real_
    p_value_3dp <- NA_character_
    exceedances <- NA_integer_
    if (!nzchar(reason)) {
      theta <- original$coef[cols[[j]]]
      statistic <- sum(theta * drop(V$inverse %*% theta))
      boot <- rowSums((pivot %*% V$inverse) * pivot)
      exceedances <- sum(boot >= statistic)
      p_value <- (1 + exceedances) / (1 + length(boot))
      p_value_3dp <- jl_p_value_3dp(1 + exceedances, 1 + length(boot))
      condition <- V$condition
    }
    data.frame(outcome = design$outcome, tau = tau, basis = names(dims)[j],
               n = n, retained_pcs = design$pc, df = dims[j],
               statistic = statistic, p_value = p_value, p_value_3dp = p_value_3dp,
               covariance_condition = condition, bootstrap_exceedances = exceedances,
               bootstrap_draws = B, bootstrap_usable = sum(keep), bootstrap_failed = sum(!keep),
               warning_draws = sum(draws$warning), seed = seed,
               status = if (nzchar(reason)) "failed" else "ok", reason = reason)
  })
  list(results = do.call(rbind, tests),
       failures = data.frame(tau = rep(tau, sum(!keep)), draw = which(!keep),
                             reason = draws$failed[!keep]))
}

# input supplies the response y signed for lower-tail estimation, the partition,
# standardized PC scores, and standardized age for BMI. For FX, supply all 2,846
# ordered pairs, including the basis and gap rows.
# outcome is "bmi_upper", "fx_lower", or "fx_upper".
# B is the number of independent exponential-weight draws per tail probability.
joint_linearity <- function(input, outcome, B = 3999L) {
  if (!requireNamespace("quantreg", quietly = TRUE)) stop("Install the R package quantreg")
  stopifnot(length(B) == 1L, is.finite(B), B == as.integer(B), B >= 13L)
  design <- joint_linearity_design(input, outcome)
  taus <- c(.20, .10, .05)
  outcome_index <- match(outcome, c("bmi_upper", "fx_lower", "fx_upper"))
  stored <- lapply(seq_along(taus), function(j) {
    jl_one_tail(design, taus[j], as.integer(B), 120128L + 100L * outcome_index + j)
  })
  results <- do.call(rbind, lapply(stored, "[[", "results"))
  labels <- list(sprintf("%.2f", taus), c("Sq3", "Q3", "Trig", "Spline"))
  table <- matrix(results$p_value, nrow = length(taus), byrow = TRUE,
                  dimnames = labels)
  table_3dp <- matrix(results$p_value_3dp, nrow = length(taus), byrow = TRUE,
                      dimnames = labels)
  list(table = table, table_3dp = table_3dp, results = results,
       failures = do.call(rbind, lapply(stored, "[[", "failures")), design = design)
}
