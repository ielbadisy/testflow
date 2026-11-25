near <- function(x, y, tol) expect_lt(max(abs(x - y)), tol)
SEQREF <- expand.grid(k = 2:5, boundary = c("obf", "pocock", "ldobf", "ldpocock"), side = 1:2,
                      alpha = c(0.025, 0.05), beta = c(0.1, 0.2), stringsAsFactors = FALSE)

test_that("samplesizesequential() matches gsDesign::gsDesign() (efficacy bounds)", {
  skip_if_not_installed("gsDesign")
  sf <- list(obf = "OF", pocock = "Pocock", ldobf = gsDesign::sfLDOF, ldpocock = gsDesign::sfLDPocock)
  for (i in seq_len(nrow(SEQREF))) with(SEQREF[i, ], {
    r <- gsDesign::gsDesign(k = k, test.type = 3 - side, alpha = alpha, beta = beta, sfu = sf[[boundary]])
    x <- samplesizesequential(k = k, alpha = alpha * (3 - side), power = 1 - beta, boundary = boundary,
                              alternative = c("one.sided", "two.sided")[3 - side], n_fixed = 100)
    near(x$bounds$z_efficacy, r$upper$bound, 1e-4)
    near(x$inflation, max(r$n.I), 1e-4)
    near(unname(x$n_expected), 100 * r$en, 1e-3)
  })
})

test_that("samplesizesequential() matches gsDesign with HSD non-binding futility and unequal timing", {
  skip_if_not_installed("gsDesign")
  sf <- list(ldobf = gsDesign::sfLDOF, ldpocock = gsDesign::sfLDPocock)
  for (cfg in list(list(2, "ldobf", -2, NULL), list(3, "ldobf", -4, NULL), list(4, "ldpocock", -2, NULL),
                   list(5, "ldobf", 1, NULL), list(3, "ldobf", 0, c(0.3, 0.7, 1)),
                   list(3, "ldpocock", -2, c(0.5, 0.8)))) {
    r <- gsDesign::gsDesign(k = cfg[[1]], test.type = 4, alpha = 0.025, beta = 0.1, sfu = sf[[cfg[[2]]]],
                            sfl = gsDesign::sfHSD, sflpar = cfg[[3]], timing = cfg[[4]] %||% 1)
    x <- samplesizesequential(k = cfg[[1]], timing = cfg[[4]], alpha = 0.025, alternative = "one.sided",
                              boundary = cfg[[2]], futility = cfg[[3]])
    near(x$bounds$z_efficacy, r$upper$bound, 1e-4)
    near(x$bounds$z_futility, r$lower$bound, 1e-4)
    near(x$inflation, max(r$n.I), 1e-4)
    near(x$bounds$beta_spent[x$k - 1], cumsum(r$lower$prob[, 2])[x$k - 1], 1e-5)
  }
})

test_that("samplesizesequential() matches gsDesign with HSD binding futility (test.type = 3)", {
  skip_if_not_installed("gsDesign")
  sf <- list(ldobf = gsDesign::sfLDOF, ldpocock = gsDesign::sfLDPocock)
  g <- expand.grid(k = 2:5, boundary = names(sf), stringsAsFactors = FALSE)
  g$alpha <- c(0.025, 0.05); g$beta <- rep(c(0.1, 0.2), each = 2); g$gam <- c(-4, -2, 0, 1, 1, 0, -2, -4)
  for (i in seq_len(nrow(g))) with(g[i, ], {
    # gsDesign's default tol (1e-6) leaves errors near 5e-5; tighten it where it converges.
    for (tl in c(1e-8, 1e-7)) if (!inherits(r <- try(gsDesign::gsDesign(k = k, test.type = 3, alpha = alpha,
      beta = beta, sfu = sf[[boundary]], sfl = gsDesign::sfHSD, sflpar = gam, tol = tl, r = 40), silent = TRUE),
      "try-error")) break
    x <- samplesizesequential(k = k, alpha = alpha, power = 1 - beta, alternative = "one.sided",
                              boundary = boundary, futility = gam, binding = TRUE)
    near(x$bounds$z_efficacy, r$upper$bound, 1e-5)
    near(x$bounds$z_futility, r$lower$bound, 1e-5)
    near(x$inflation, max(r$n.I), 1e-5)
    expect_equal(x$bounds$alpha_spent[k], alpha, tolerance = 1e-10)
  })
})

test_that("binding futility lowers the efficacy bounds and keeps alpha only if futility stops the trial", {
  nb <- samplesizesequential(k = 3, alternative = "one.sided", alpha = 0.025, boundary = "obf", futility = -2)
  x <- samplesizesequential(k = 3, alternative = "one.sided", alpha = 0.025, boundary = "obf", futility = -2,
                            binding = TRUE)
  expect_true(all(x$bounds$z_efficacy < nb$bounds$z_efficacy)); expect_lt(x$inflation, nb$inflation)
  expect_equal(x$bounds$z_efficacy * sqrt(x$timing), rep(x$bounds$z_efficacy[3], 3))
  expect_output(print(x), "binding futility"); expect_output(print(nb), "non-binding futility")
  expect_error(samplesizesequential(binding = TRUE), "futility")
  set.seed(2); nsim <- 2e5; t <- x$timing; bd <- x$bounds
  z <- t(apply(matrix(stats::rnorm(3 * nsim), nsim) * rep(sqrt(diff(c(0, t))), each = nsim), 1, cumsum)) /
    rep(sqrt(t), each = nsim)
  up <- z >= rep(bd$z_efficacy, each = nsim); lo <- z <= rep(bd$z_futility, each = nsim)
  # First look at which either bound is crossed; reject if it is the efficacy bound.
  first <- function(m) apply(m, 1, function(r) if (any(r)) which(r)[1] else Inf)
  rej <- mean(first(up) < first(lo)); se <- sqrt(0.025 * 0.975 / nsim)
  expect_lt(abs(rej - 0.025), 4 * se)
  expect_gt(mean(apply(up, 1, any)), 0.025 + 4 * se) # overruling futility inflates alpha
})

test_that("samplesizesequential() keeps the type I error by simulation", {
  set.seed(1)
  for (b in c("obf", "ldpocock")) {
    x <- samplesizesequential(k = 4, boundary = b)
    t <- x$timing; nsim <- 1e5
    z <- t(apply(matrix(stats::rnorm(4 * nsim), nsim) * rep(sqrt(diff(c(0, t))), each = nsim), 1, cumsum)) /
      rep(sqrt(t), each = nsim)
    rej <- mean(apply(abs(z) >= rep(x$bounds$z_efficacy, each = nsim), 1, any))
    expect_lt(abs(rej - 0.05), 4 * sqrt(0.05 * 0.95 / nsim))
  }
})

test_that("samplesizesequential() returns sizes, prints and plots", {
  fx <- samplesizecontinuous(delta = 0.5, sd = 1, power = 0.9)
  x <- samplesizesequential(k = 3, boundary = "ldobf", n_fixed = fx)
  expect_s3_class(x, "sample_size_sequential")
  expect_equal(x$n_fixed, sum(fx$n_per_group))
  expect_equal(x$n_max, ceiling(x$inflation * 170))
  expect_true(all(x$n_expected < x$n_max))
  expect_equal(x$bounds$alpha_spent[3], 0.05, tolerance = 1e-8)
  expect_equal(x$bounds$power[3], 0.9, tolerance = 1e-8)
  expect_equal(x$bounds$p_efficacy, 2 * pnorm(-x$bounds$z_efficacy))
  expect_output(print(x), "Group sequential design")
  expect_match(report(x), "inflates")
  expect_s3_class(plot(x), "ggplot")
  expect_s3_class(plot(samplesizesequential(timing = c(0.4, 1), alternative = "one.sided", futility = -2)), "ggplot")
  expect_equal(samplesizesequential(k = 1)$inflation, 1, tolerance = 1e-8)
  expect_error(samplesizesequential(futility = -2), "one.sided")
  expect_error(samplesizesequential(timing = c(0.6, 0.4)), "timing")
})
