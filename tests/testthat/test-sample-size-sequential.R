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
