set.seed(11)
eq <- data.frame(y = c(rnorm(40, 10, 3), rnorm(40, 10.5, 3)), g = rep(c("a", "b"), each = 40))

test_that("non-inferiority keeps only the one-sided test that is run", {
  x <- testequivalence(y ~ g, eq, lower = -2, upper = Inf, plot = FALSE)
  os <- x$alternative_tests$one_sided
  expect_equal(nrow(os), 1); expect_equal(os$test, "lower bound")
  ref <- t.test(y ~ g, eq, mu = -2, alternative = "greater")
  expect_equal(os$p.value, ref$p.value); expect_equal(os$statistic, unname(ref$statistic))
  out <- c(capture.output(print(x)), capture.output(print(summary(x))))
  expect_false(any(grepl("upper bound|Inf  *NA|>= Inf", out)))
  expect_false(grepl("NA", report(x))); expect_equal(nrow(as.data.frame(x)), 1)
  u <- testequivalence(y ~ g, eq, lower = -Inf, upper = 2, plot = FALSE)$alternative_tests$one_sided
  expect_equal(u$test, "upper bound")
  expect_equal(u$p.value, t.test(y ~ g, eq, mu = 2, alternative = "less")$p.value)
  expect_equal(nrow(testequivalence(y ~ g, eq, lower = -2, upper = 2, plot = FALSE)$alternative_tests$one_sided), 2)
})

dg <- data.frame(t = rep(c("pos", "neg", "pos", "neg"), c(70, 31, 46, 53)),
                 r = rep(c("yes", "yes", "no", "no"), c(70, 31, 46, 53)))

test_that("diagnostic target tests are printed, summarised and reported", {
  x <- testdiagnostic(dg, t, r, se0 = 0.6, sp0 = 0.4, plot = FALSE)
  tg <- x$alternative_tests$targets
  expect_equal(tg$p.value, c(binom.test(70, 101, 0.6, "greater")$p.value, binom.test(53, 99, 0.4, "greater")$p.value))
  expect_type(tg$successes, "integer")
  expect_match(x$primary_test$method, "no-information rate")
  pr <- capture.output(print(x))
  expect_true(any(grepl("^Target tests", pr))); expect_true(any(grepl("Sensitivity .* 70 +101", pr)))
  sm <- capture.output(print(summary(x)))
  expect_true(any(grepl("Target sensitivity: 0.69 vs 0.60 \\(70/101\\)", sm)))
  expect_true(any(grepl("Target specificity", sm)))
  expect_match(report(x), "Target tests .*sensitivity 69.3% \\(70/101\\) vs target 60%")
  y <- testdiagnostic(dg, t, r, plot = FALSE)
  expect_false(any(grepl("Target", c(capture.output(print(y)), capture.output(print(summary(y))), report(y)))))
})

test_that("samplesizeadjustdropout() returns a sample_size object", {
  x <- samplesizeadjustdropout(100, dropout = 0.15)
  expect_s3_class(x, "sample_size")
  expect_equal(x$n_total, ceiling(100 / 0.85)); expect_equal(x$n_per_group, x$n_total); expect_equal(x$n, 100)
  expect_equal(x$inputs$dropout, 0.15)
  expect_match(report(x), "15% dropout.*100.*118")
  expect_silent(capture.output(print(x), print(summary(x))))
  expect_s3_class(plot(x), "ggplot"); expect_equal(nrow(as.data.frame(x)), 1)
  p <- samplesizecontinuous(delta = 2, sd = 6.9, power = 0.9)
  y <- samplesizeadjustdropout(p, dropout = 0.1)
  expect_equal(y$n_per_group, samplesizecontinuous(delta = 2, sd = 6.9, power = 0.9, dropout = 0.1)$n_per_group)
  expect_equal(y$n_total, sum(y$n_per_group)); expect_equal(y$endpoint, "continuous"); expect_equal(y$power, 0.9)
  expect_true(inherits(plot(y), "gg"))
  expect_equal(samplesizeadjustdropout(c(50, 60), 0.2)$n_per_group, c(A = 63L, B = 75L))
  expect_error(samplesizeadjustdropout(100, 1))
})
