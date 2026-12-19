#' Delete-d jackknife inference for a forest balancing estimate
#'
#' Draw subsets without replacement and repeat the entire fitting procedure
#' on each subset, including fold assignment, response scaling, forest
#' estimation and balancing. Use the original fit as the center of the
#' jackknife variance. A failed refit stops the calculation.
#'
#' @param fit An unaugmented ATE fit from \code{\link{forest_balance}}
#'   version 0.1.2 or later. The procedure assumes independent observations.
#' @param B Number of independent subset draws, at least two.
#' @param level Nominal confidence level strictly between zero and one.
#' @param b Subset size. The default is \code{floor(n^0.8)}.
#' @param seed Optional integer random seed for the sequence of draws.
#'   With a fixed seed the caller's random number state is restored on exit.
#'   Set a seed before the original fit as well.
#' @param draw.seeds Optional vector of B distinct nonnegative integer seeds
#'   to reproduce a specific simulation. Each seed determines the ordered
#'   subset, and the next two integers seed the refit and the forest.
#'   Supply only one of \code{seed} and \code{draw.seeds}.
#' @param collect Optional function of \code{(fit, indices, j)} to extract
#'   diagnostics from refit j. Its return values are stored in \code{details}.
#'   By default no subset fits are retained.
#'
#' @details For a sample of size n, draw B independent subsets of size
#'   b = n - d. With full estimate \eqn{T_n} and subset estimates
#'   \eqn{T_{b,j}}, the variance estimate is
#'   \deqn{\frac{b}{n-b}\frac{1}{B}\sum_{j=1}^B(T_{b,j}-T_n)^2.}
#'   The normal interval uses the square root of this variance. The scaled
#'   error needs a centered normal limit and suitable moment control for
#'   the asymptotic argument, with b and B growing and b/n tending to zero.
#'   The calculation alone does not establish these conditions or guarantee
#'   coverage. Bias may be appreciable with many covariates.
#'
#'   The estimator evaluated in the paper uses two folds, full-sample
#'   balancing, joint responses, a ridge of 0.1, and
#'   \code{min.node.size = "coarse"}. On a subset the coarse rule uses
#'   \code{max(5, floor(floor(b/2)/16))}. The default adaptive rule is
#'   also reevaluated, while a fixed numeric node size stays fixed.
#'   Folds are fitted sequentially with fresh randomization. Response
#'   scaling and other forest options are inherited from the fit.
#'   Clustered observations, observation-specific forest sampling weights,
#'   and augmented estimators are unsupported.
#'
#' @return A list with \code{estimate}, \code{variance}, \code{std.error},
#'   \code{conf.int} (lower and upper limits), \code{level}, \code{n},
#'   \code{b}, \code{d}, \code{B} and \code{estimates} (subset estimates).
#'   The refitting interface also returns \code{draw.seeds},
#'   \code{min.node.size} for the refits and optional \code{details}.
#' @examples
#' # A short demonstration. Use more trees and draws in an analysis.
#' set.seed(2015)
#' X <- matrix(rnorm(1200), 300, 4)
#' A <- rbinom(300, 1, 0.5)
#' Y <- X[, 1] + A + rnorm(300)
#' fit <- forest_balance(X, A, Y, num.trees = 20, num.threads = 1,
#'                       crossfit.balance = "full", min.node.size = "coarse")
#' ans <- forest_balance_inference(fit, B = 3, seed = 213)
#' ans$conf.int
#' forest_balance_jackknife(fit$ate, ans$estimates, fit$n, ans$b)$std.error
#' @export
forest_balance_inference <- function(fit, B = 99L, level = 0.95,
                                     b = floor(fit$n^0.8), seed = NULL,
                                     draw.seeds = NULL, collect = NULL) {
  if (!inherits(fit, "forest_balance") || is.null(fit[["refit"]]) ||
      !identical(fit$estimand, "ATE") || isTRUE(fit$augmented)) {
    stop("Use an unaugmented ATE fit from forest_balance() version 0.1.2 or later.")
  }
  args <- fit[["refit"]]
  n <- fit$n
  .jackknife_inputs(fit$ate, n, b, B, level)
  if (nrow(fit$X) != n || length(fit$A) != n || length(fit$Y) != n ||
      !isTRUE(all.equal(fit$ate, if (fit$crossfit) mean(fit$fold_ates) else
        .compute_ate(fit$Y, fit$A, fit$weights, FALSE)))) {
    stop("Inconsistent data or estimate in fit.")
  }
  if (isTRUE(args$cross.fitting) && b < 2 * args$num.folds)
    stop("b must allow both treatment groups in every fold.")
  if (!is.null(args$clusters) || !is.null(args$sample.weights) ||
      isTRUE(args$equalize.cluster.weights))
    stop("Clustered data and forest sampling weights are unsupported.")
  if (any(!nzchar(names(args))) || anyDuplicated(names(args)))
    stop("Use unique, fully named forest arguments for refitting.")
  if (!is.null(collect) && !is.function(collect)) stop("collect must be a function.")
  if (!is.null(draw.seeds) && !is.null(seed)) stop("Specify seed or draw.seeds, not both.")
  if (!is.null(seed)) {
    .jackknife_integer(seed, "seed", 0)
    draw.seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max - 2L, B),
                                   .rng_kind = "L'Ecuyer-CMRG", .rng_sample_kind = "Rejection")
  } else if (is.null(draw.seeds)) {
    draw.seeds <- sample.int(.Machine$integer.max - 2L, B)
  }
  if (!is.numeric(draw.seeds) || length(draw.seeds) != B ||
      any(!is.finite(draw.seeds)) || any(draw.seeds != floor(draw.seeds)) ||
      any(draw.seeds < 0 | draw.seeds > .Machine$integer.max - 2) ||
      anyDuplicated(draw.seeds))
    stop("draw.seeds must contain B distinct integers from 0 to 2147483645.")
  draw.seeds <- as.integer(draw.seeds)
  args$parallel <- FALSE
  estimates <- sizes <- numeric(B)
  details <- if (!is.null(collect)) vector("list", B)
  for (j in seq_len(B)) {
    s <- draw.seeds[j]
    indices <- withr::with_seed(s, sample.int(n, b, replace = FALSE),
                                .rng_kind = "L'Ecuyer-CMRG", .rng_sample_kind = "Rejection")
    args$seed <- s + 2L
    inputs <- list(X = fit$X[indices, , drop = FALSE], A = fit$A[indices],
                   Y = fit$Y[indices])
    refit <- tryCatch(
      withr::with_seed(s + 1L, do.call(forest_balance, c(inputs, args)),
                       .rng_kind = "L'Ecuyer-CMRG", .rng_sample_kind = "Rejection"),
      error = function(e) stop("Jackknife refit ", j, " (draw seed ", s, ") failed: ",
                               conditionMessage(e), call. = FALSE))
    estimates[j] <- refit$ate
    sizes[j] <- refit$min.node.size
    if (!is.null(collect)) details[j] <- list(collect(refit, indices, j))
  }
  out <- forest_balance_jackknife(fit$ate, estimates, n, b, level)
  c(out, list(draw.seeds = draw.seeds, min.node.size = sizes, details = details))
}

.jackknife_integer <- function(x, name, minimum) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < minimum || x > .Machine$integer.max)
    stop(name, " must be an integer of at least ", minimum, ".")
}

.jackknife_inputs <- function(estimate, n, b, B, level) {
  .jackknife_integer(n, "n", 3)
  .jackknife_integer(b, "b", 2)
  .jackknife_integer(B, "B", 2)
  if (b >= n) stop("b must be less than n.")
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) stop("level must be strictly between 0 and 1.")
  if (!is.numeric(estimate) || length(estimate) != 1L || !is.finite(estimate))
    stop("estimate must be one finite number.")
}

#' @rdname forest_balance_inference
#' @param estimate Original full-sample estimate.
#' @param estimates Numeric vector of estimates from independent subset refits.
#'   This interface uses saved estimates and does not fit forests.
#' @param n Sample size of the original fit.
#' @export
forest_balance_jackknife <- function(estimate, estimates, n, b = floor(n^0.8),
                                     level = 0.95) {
  B <- length(estimates)
  .jackknife_inputs(estimate, n, b, B, level)
  if (!is.numeric(estimates) || !is.null(dim(estimates)) || any(!is.finite(estimates)))
    stop("estimates must be a vector of finite subset estimates.")
  variance <- b / (n - b) * mean((estimates - estimate)^2)
  if (!is.finite(variance)) stop("Nonfinite jackknife variance.")
  se <- sqrt(variance)
  half <- stats::qnorm((1 - level) / 2, lower.tail = FALSE) * se
  list(estimate = unname(estimate), variance = variance, std.error = se,
       conf.int = c(lower = unname(estimate) - half, upper = unname(estimate) + half),
       level = level, n = n, b = b, d = n - b, B = B, estimates = estimates)
}
