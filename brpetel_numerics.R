# Numerical controls -----------------------------------------------------

brpetel_control <- function() {
  list(
    max_iter = getOption("brpetel.etel_max_iter", 20L),
    max_backtrack = getOption("brpetel.max_backtrack", 12L),
    tol = getOption("brpetel.etel_tol", 1e-8),
    feasibility_tol = getOption("brpetel.feasibility_tol", 1e-9),
    lp_timeout = getOption("brpetel.lp_timeout", 1L),
    projection_max_iter = getOption("brpetel.projection_max_iter", 30L),
    projection_tol = getOption("brpetel.projection_tol", 1e-6)
  )
}

brpetel_log_sum_exp <- function(x) {
  largest <- max(x)
  largest + log(sum(exp(x - largest)))
}


# Strict feasibility of the moment constraints ---------------------------

brpetel_feasible <- function(scores, control = brpetel_control()) {
  if (!requireNamespace("lpSolve", quietly = TRUE)) {
    stop("Package 'lpSolve' is required.", call. = FALSE)
  }

  n <- nrow(scores)
  d <- ncol(scores)

  # Write w_i = v_i + s/n, with v_i >= 0 and s >= 0.
  # Positive weights exist exactly when the maximum of s is positive.
  constraints <- rbind(
    c(rep(1, n), 1),
    cbind(t(scores), colMeans(scores))
  )

  result <- lpSolve::lp(
    direction = "max",
    objective.in = c(rep(0, n), 1),
    const.mat = constraints,
    const.dir = rep("=", d + 1L),
    const.rhs = c(1, rep(0, d)),
    timeout = control$lp_timeout
  )

  if (result$status == 2L) {
    return(FALSE)
  }
  if (result$status != 0L) {
    stop(
      sprintf("RETEL feasibility optimization failed (status %d).", result$status),
      call. = FALSE
    )
  }

  result$objval > control$feasibility_tol
}


# RETEL log-likelihood and tilting parameter ------------------------------

brpetel_etel <- function(Xg, control = brpetel_control()) {
  Xg <- as.matrix(Xg)
  n <- nrow(Xg)
  d <- ncol(Xg)

  if (n == 0L || d == 0L || any(!is.finite(Xg))) {
    stop("RETEL requires a nonempty matrix of finite moments.", call. = FALSE)
  }

  column_scale <- apply(abs(Xg), 2, max)
  active_columns <- which(column_scale > 0)

  if (length(active_columns) == 0L) {
    return(list(lambda = numeric(d), logL = -n * log(n)))
  }

  # Scale the moments and remove numerically redundant columns.
  scores <- sweep(Xg[, active_columns, drop = FALSE], 2, column_scale[active_columns], "/")
  decomposition <- svd(scores, nu = 0)
  rank_cutoff <- max(dim(scores)) * .Machine$double.eps * decomposition$d[1]
  independent <- decomposition$d > rank_cutoff
  coordinate_map <- sweep(
    decomposition$v[, independent, drop = FALSE],
    2, decomposition$d[independent] / sqrt(n), "/"
  )
  scores <- scores %*% coordinate_map

  if (!brpetel_feasible(scores, control)) {
    return(list(lambda = numeric(d), logL = -Inf))
  }

  # Minimize log(sum(exp(scores %*% lambda))) from a deterministic start.
  lambda_reduced <- numeric(ncol(scores))

  for (iteration in 0:control$max_iter) {
    logits <- drop(scores %*% lambda_reduced)
    objective <- brpetel_log_sum_exp(logits)
    log_weights <- logits - objective
    weights <- exp(log_weights)
    gradient <- drop(crossprod(scores, weights))
    residual <- max(abs(gradient))

    if (residual <= control$tol) {
      lambda <- numeric(d)
      lambda[active_columns] <-
        drop(coordinate_map %*% lambda_reduced) / column_scale[active_columns]

      return(list(lambda = lambda, logL = sum(log_weights)))
    }

    if (iteration == control$max_iter) {
      break
    }

    centered_scores <- sweep(scores, 2, gradient, "-")
    hessian <- crossprod(centered_scores, centered_scores * weights)
    newton_step <- tryCatch(
      drop(solve(hessian, gradient)),
      error = function(e) NULL
    )

    if (is.null(newton_step) || any(!is.finite(newton_step))) {
      stop("RETEL Hessian solve failed.", call. = FALSE)
    }

    descent <- sum(gradient * newton_step)
    if (descent <= 0) {
      stop("RETEL Newton direction is not a descent direction.", call. = FALSE)
    }

    step_size <- 1
    step_accepted <- FALSE

    for (backtrack in seq_len(control$max_backtrack)) {
      candidate <- lambda_reduced - step_size * newton_step
      candidate_objective <- brpetel_log_sum_exp(drop(scores %*% candidate))
      decrease <- 1e-4 * step_size * descent

      if (is.finite(candidate_objective) &&
          candidate_objective <= objective - decrease + 1e-14) {
        lambda_reduced <- candidate
        step_accepted <- TRUE
        break
      }

      step_size <- step_size / 2
    }

    if (!step_accepted) {
      stop("RETEL line search reached its iteration limit.", call. = FALSE)
    }
  }

  stop(
    sprintf(
      "RETEL did not converge within %d iterations (moment residual %.3g).",
      control$max_iter, residual
    ),
    call. = FALSE
  )
}


# Initialization and Metropolis acceptance -------------------------------

brpetel_check_initial <- function(log_target) {
  if (length(log_target) != 1L || !is.finite(log_target)) {
    stop("Initial state must have finite, positive posterior density.", call. = FALSE)
  }

  invisible(log_target)
}

brpetel_log_accept <- function(log_ratio, u = runif(1)) {
  if (length(log_ratio) != 1L || is.na(log_ratio)) {
    stop("Metropolis log acceptance ratio is undefined.", call. = FALSE)
  }

  log(u) < min(0, log_ratio)
}
