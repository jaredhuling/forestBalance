test_that("jackknife uses full centering, scaling and nominal quantiles", {
  x <- forest_balance_jackknife(3, c(1, 1, 4), 12, 4, level = .90)
  expect_equal(x$variance, 1.5)
  expect_equal(unname(x$conf.int), 3 + c(-1, 1) * qnorm(.95) * sqrt(1.5))
  expect_equal(x$d, 8)
  expect_equal(forest_balance_jackknife(0, c(0, 0), 500)$b, 144)
  expect_error(forest_balance_jackknife(0, 1, 10), "B must")
  expect_error(forest_balance_jackknife(0, c(1, NA), 10), "finite")
  expect_error(forest_balance_jackknife(0, 1:2, 10, 10), "less")
  expect_error(forest_balance_jackknife(0, 1:2, 10, 5.5), "integer")
  expect_error(forest_balance_jackknife(0, 1:2, 10, level = 1), "level")
})

test_that("delete-d draws reproduce independent, complete seeded refits", {
  set.seed(202701)
  n <- 400
  X <- matrix(rnorm(4*n), n)
  A <- rep(0:1, n/2)
  Y <- A + X[,1] + rnorm(n)
  fit <- forest_balance(X, A, Y, min.node.size = "coarse",
                        crossfit.balance = "full", solver = "cg",
                        num.trees = 30, num.threads = 1, seed = 712,
                        lambda = .17, tol = 1e-10, mtry = 3)
  expect_equal(fit$min.node.size, 12)
  collect <- function(fit, indices, j) {
    expect_equal(length(unique(indices)), 200)
    expect_equal(fit$ate, mean(fit$fold_ates))
    expect_equal(fit$X, X[indices,,drop=FALSE])
    expect_equal(fit$refit$mtry, 3)
    expect_true(all(vapply(fit$fold_diagnostics,
      function(z) length(z$balance_idx) == 200L, logical(1))))
    list(index = indices, folds = fit$fold_ids)
  }
  old <- .Random.seed
  a <- forest_balance_inference(fit, B = 3, b = 200, seed = 35, collect = collect)
  expect_identical(.Random.seed, old)
  expect_identical(a, forest_balance_inference(fit, B = 3, b = 200, seed = 35,
                                              collect = collect))
  expect_equal(a$min.node.size, rep(6, 3))
  expect_equal(forest_balance_inference(fit, B = 3, b = 200,
                 draw.seeds = a$draw.seeds)$estimates, a$estimates)
  for (j in 1:3) {
    s <- a$draw.seeds[j]
    ix <- withr::with_seed(s, sample.int(n, 200), .rng_kind = "L'Ecuyer-CMRG")
    f <- withr::with_seed(s+1L, forest_balance(X[ix,], A[ix], Y[ix],
          min.node.size = 6, crossfit.balance = "full", solver = "cg",
          num.trees = 30, num.threads = 1, seed = s+2L,
          lambda = .17, tol = 1e-10, mtry = 3), .rng_kind = "L'Ecuyer-CMRG")
    expect_identical(ix, a$details[[j]]$index)
    expect_identical(f$fold_ids, a$details[[j]]$folds)
    expect_equal(a$estimates[j], f$ate, tolerance = 1e-12)
  }
  expect_equal(a$std.error, sqrt(mean((a$estimates - fit$ate)^2)))
  expect_error(forest_balance_inference(fit, B = 2, draw.seeds = c(10,10)), "distinct")
  expect_error(forest_balance_inference(fit, B = 2, b = 3), "every fold")
  expect_error(forest_balance_inference(fit, B = 2, seed = 1, draw.seeds = 1:2), "not both")
  expect_error(forest_balance_inference(fit, B = 2, b = 4, draw.seeds = c(11, 17)),
               "refit .*failed")
  bad <- fit
  bad$augmented <- TRUE
  expect_error(forest_balance_inference(bad), "unaugmented")
  bad <- fit
  bad$refit <- NULL
  expect_error(forest_balance_inference(bad), "0.1.2")
  bad <- fit
  bad$estimand <- "ATT"
  expect_error(forest_balance_inference(bad), "unaugmented")
  bad <- fit
  bad$refit$clusters <- seq_len(n)
  expect_error(forest_balance_inference(bad), "Clustered")
})

test_that("default and fixed node rules are preserved", {
  set.seed(411)
  X <- matrix(rnorm(600), 200)
  A <- rep(0:1, 100)
  for (size in list(NULL, 7)) {
    f <- forest_balance(X, A, X[,1], min.node.size = size, num.trees = 20,
                        num.threads = 1)
    ans <- forest_balance_inference(f, B = 2, seed = 210)
    expect_equal(ans$min.node.size, rep(if (is.null(size)) 20 else 7, 2))
  }
})
