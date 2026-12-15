test_that("samplesizeanova matches pwr and stats::power.anova.test", {
  skip_if_not_installed("pwr")
  x <- samplesizeanova(f = 0.25, k = 3, power = 0.8)
  ref <- pwr::pwr.anova.test(k = 3, f = 0.25, power = 0.8)$n
  expect_equal(x$n, ref, tolerance = 1e-5)
  expect_equal(x$n_per_group, c(A = 53L, B = 53L, C = 53L)); expect_equal(x$n_total, 159L)
  m <- c(lo = 10, mid = 12, hi = 15)
  y <- samplesizeanova(means = m, sd = 6, power = 0.9)
  ref2 <- stats::power.anova.test(groups = 3, between.var = var(m), within.var = 36, power = 0.9)$n
  expect_equal(y$n, ref2, tolerance = 1e-5); expect_named(y$n_per_group, names(m))
  expect_equal(y$inputs$sd, 6)
  z <- samplesizeanova(f = 0.4, k = 4, dropout = 0.1)
  expect_equal(z$n_per_group[[1]], ceiling(ceiling(pwr::pwr.anova.test(k = 4, f = 0.4, power = 0.8)$n) / 0.9))
})

test_that("samplesizeanova methods and errors", {
  x <- samplesizeanova(f = 0.25, k = 3)
  expect_output(print(x), "ANOVA"); expect_output(print(summary(x)))
  expect_match(report(x), "53 per group, 159 in total")
  expect_s3_class(as.data.frame(x), "data.frame")
  expect_s3_class(plot(x), "ggplot"); expect_s3_class(plot(x, vary = list(f = c(0.2, 0.25, 0.3))), "ggplot")
  expect_error(samplesizeanova(means = c(1, 2)), "sd")
  expect_error(samplesizeanova(f = 0.25), "k")
  expect_error(samplesizeanova(means = c(2, 2), sd = 1), "distinct")
})

test_that("samplesizeanova from means keeps its inputs for plot(vary = )", {
  x <- samplesizeanova(means = c(10, 12, 15), sd = 6)
  expect_null(x$inputs$f); expect_null(x$inputs$k)
  g <- plot(x, vary = list(sd = c(5, 6, 7)))
  expect_s3_class(g, "ggplot"); expect_equal(length(unique(g$data$v)), 3)
})
