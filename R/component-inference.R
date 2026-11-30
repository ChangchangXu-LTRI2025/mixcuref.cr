.cr_has_assignment <- function(cure_only, latency_only) {
  length(cure_only) || length(latency_only)
}

.cr_joint_names <- function(model) {
  setdiff(intersect(names(model$cure), names(model$latency)), "(Intercept)")
}

.cr_pair_name <- function(model, k) {
  cure_names <- names(model$cure)
  if (is.numeric(k) && length(k) == 1L && k %in% seq_along(cure_names)) {
    k <- cure_names[[k]]
  }
  if (!is.character(k) || length(k) != 1L || !k %in% .cr_joint_names(model)) {
    stop("Select a covariate coefficient present in both model components.", call. = FALSE)
  }
  k
}

.cr_pair_index <- function(model, name) {
  c(model$cure[[name]], model$latency[[name]])
}

.cr_profile_fit <- function(model, pair, values, pl, init, iterlim) {
  fixed <- stats::setNames(values, names(model$init)[pair])
  mixcuref::mixcure_profile_fit(
    model, pl = pl, init = init, fixed = fixed, iterlim = iterlim, hessian = FALSE
  )
}

.cr_selected_fit <- function(formula, data, init, pl, iterlim, cure_only, latency_only) {
  model <- mixcuref::mixcure_profile_model(
    formula, data, init = init, cure_only = cure_only, latency_only = latency_only
  )
  fit <- mixcuref::mixcure_profile_fit(model, pl = pl, iterlim = iterlim)
  cov <- solve(fit$hessian)
  dimnames(cov) <- rep(list(names(model$init)), 2L)
  list(model = model, fit = fit, cov = cov)
}

.cr_coefficients <- function(selected) {
  model <- selected$model
  estimates <- selected$fit$estimate
  errors <- sqrt(diag(selected$cov))
  z <- estimates / errors
  critical <- stats::qnorm(0.975)

  coefficient_table <- function(index) {
    result <- cbind(
      coef = estimates[index],
      `exp(coef)` = exp(estimates[index]),
      `se(coef)` = errors[index],
      z = z[index],
      `Pr(>|z|)` = 2 * stats::pnorm(-abs(z[index])),
      `LCI.95%` = estimates[index] - critical * errors[index],
      `UCI.95%` = estimates[index] + critical * errors[index]
    )
    rownames(result) <- names(index)
    result
  }

  shape <- model$shape
  shape_table <- cbind(
    coef = estimates[shape],
    `se(coef)` = errors[shape],
    z = z[shape],
    `Pr(>|z|)` = 2 * stats::pnorm(-abs(z[shape])),
    `LCI.95%` = estimates[shape] - critical * errors[shape],
    `UCI.95%` = estimates[shape] + critical * errors[shape],
    loglik = -selected$fit$minimum
  )
  rownames(shape_table) <- "alpha"
  list(cure = coefficient_table(model$cure), surv = coefficient_table(model$latency),
       alpha = shape_table)
}

.cr_boundary_radius <- function(selected, pair, direction, threshold, pl, iterlim) {
  center <- selected$fit$estimate[pair]
  precision <- solve(selected$cov[pair, pair, drop = FALSE])
  curvature <- drop(crossprod(direction, precision %*% direction))
  upper <- if (is.finite(curvature) && curvature > 0) sqrt(2 * threshold / curvature) else 1

  difference <- function(radius) {
    profiled <- .cr_profile_fit(
      selected$model, pair, center + radius * direction, pl, selected$fit$estimate, iterlim
    )
    profiled$minimum - selected$fit$minimum - threshold
  }

  tryCatch({
    for (step in seq_len(16L)) {
      value <- difference(upper)
      if (is.finite(value) && value >= 0) {
        return(stats::uniroot(
          difference, c(0, upper), f.lower = -threshold, f.upper = value, tol = 1e-5
        )$root)
      }
      upper <- 2 * upper
    }
    NA_real_
  }, error = function(error) NA_real_)
}

.cr_check_level <- function(apct) {
  if (!is.numeric(apct) || length(apct) != 1L || !is.finite(apct) || apct <= 0 || apct >= 1) {
    stop("'apct' must be a number between 0 and 1.", call. = FALSE)
  }
}

.cr_selected_region <- function(formula, data, apct, init, pl, iterlim, cure_only, latency_only) {
  .cr_check_level(apct)
  selected <- .cr_selected_fit(formula, data, init, pl, iterlim, cure_only, latency_only)
  pairs <- .cr_joint_names(selected$model)
  threshold <- stats::qchisq(1 - apct, df = 2) / 2
  angles <- seq(0, 2 * pi, length.out = 100L)
  directions <- cbind(cos(angles), sin(angles))
  radii <- vapply(pairs, function(name) {
    pair <- .cr_pair_index(selected$model, name)
    # The first and last angles identify the same ray.
    radius <- vapply(seq_len(length(angles) - 1L), function(i) {
      .cr_boundary_radius(selected, pair, directions[i, ], threshold, pl, iterlim)
    }, numeric(1L))
    if (anyNA(radius)) {
      warning("Could not locate all profile likelihood boundaries for '", name, "'.",
              call. = FALSE)
    }
    c(radius, radius[1L])
  }, numeric(length(angles)))
  region <- cbind(`(Intercept)` = seq_along(angles), radii, phi = angles)
  # Keep the legacy index and angle columns even if no coefficients are paired.
  out <- list(coefficients = .cr_coefficients(selected), plcr = as.data.frame(region),
              cov = selected$cov)
  attr(out, "joint_coefficients") <- pairs
  attr(out, "apct") <- apct
  out
}

.cr_selected_lrt <- function(formula, data, init, pl, iterlim, cure_only, latency_only) {
  selected <- .cr_selected_fit(formula, data, init, pl, iterlim, cure_only, latency_only)
  pairs <- .cr_joint_names(selected$model)
  loglik <- vapply(pairs, function(name) {
    pair <- .cr_pair_index(selected$model, name)
    profiled <- .cr_profile_fit(selected$model, pair, c(0, 0), pl, selected$fit$estimate, iterlim)
    -profiled$minimum
  }, numeric(1L))
  improvement <- -selected$fit$minimum - loglik
  tolerance <- sqrt(.Machine$double.eps) * max(1, abs(selected$fit$minimum))
  invalid <- improvement < -tolerance
  if (any(invalid)) {
    warning("The constrained fit improved on the unrestricted fit for: ",
            paste(pairs[invalid], collapse = ", "), ". Joint p-values are unavailable.",
            call. = FALSE)
  }
  lr <- 2 * pmax(improvement, 0)
  lr[invalid] <- NA_real_
  out <- list(
    coefficients = .cr_coefficients(selected),
    # Preserve the legacy llr column, which contains the constrained log likelihood.
    llr = data.frame(llr = loglik, pval = stats::pchisq(lr, df = 2, lower.tail = FALSE),
                     row.names = pairs)
  )
  class(out) <- c("mixcure", "list")
  out
}

.cr_selected_wald <- function(formula, data, apct, init, true.val, pl, cure_only, latency_only) {
  .cr_check_level(apct)
  selected <- .cr_selected_fit(formula, data, init, pl, 100L, cure_only, latency_only)
  pairs <- .cr_joint_names(selected$model)
  size <- length(selected$model$init)
  if (!is.numeric(true.val) || !length(true.val) %in% c(2L, size) || any(!is.finite(true.val))) {
    stop("'true.val' must contain a null pair or a value for each fitted parameter.", call. = FALSE)
  }
  critical <- stats::qchisq(1 - apct, df = 2)
  result <- vapply(pairs, function(name) {
    pair <- .cr_pair_index(selected$model, name)
    estimates <- selected$fit$estimate[pair]
    cov <- selected$cov[pair, pair, drop = FALSE]
    null <- if (length(true.val) == 2L) true.val else true.val[pair]
    difference <- estimates - null
    test <- drop(crossprod(difference, solve(cov, difference)))
    c(estimates, sqrt(diag(cov)), cov[1L, 2L], test,
      stats::pchisq(test, df = 2, lower.tail = FALSE), pi * critical * sqrt(det(cov)))
  }, numeric(8L))
  result <- t(result)
  colnames(result) <- c("coef.cure", "coef.surv", "se.cure", "se.surv", "corr", "2dchi", "Pval",
                        "area_cr")
  rownames(result) <- pairs
  result
}
