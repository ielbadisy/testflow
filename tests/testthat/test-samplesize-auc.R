test_that("samplesizeauc precision matches the Hanley-McNeil variance (presize::prec_auc values)", {
  # presize::prec_auc(auc = 0.8, prev = 0.5, conf.width = 0.1)$n = 301.7549
  x <- samplesizeauc(auc = 0.8, width = 0.05)
  expect_equal(2 * x$n, 301.7549, tolerance = 1e-6)
  expect_equal(x$n_per_group, c(cases = 151L, controls = 151L)); expect_equal(x$n_total, 302L)
  # presize::prec_auc(auc = 0.8, prev = 0.25, conf.width = 0.1): n1 = 123.1854
  y <- samplesizeauc(auc = 0.8, width = 0.05, ratio = 3)
  expect_equal(y$n, 123.1854, tolerance = 1e-6); expect_equal(y$n_per_group, c(cases = 124L, controls = 370L))
  a <- 0.8; q1 <- a / (2 - a); q2 <- 2 * a^2 / (1 + a); n <- y$n
  se <- sqrt((a * (1 - a) + (n - 1) * (q1 - a^2) + (3 * n - 1) * (q2 - a^2)) / (3 * n^2))
  expect_equal(qnorm(0.975) * se, 0.05, tolerance = 1e-8)
})

test_that("samplesizeauc power: binormal variance matches pROC::power.roc.test", {
  skip_if_not_installed("pROC")
  for (k in c(1, 2)) {
    b <- samplesizeauc(auc = 0.75, auc0 = 0.5, ratio = k, variance = "binormal", power = 0.9)
    ref <- pROC::power.roc.test(auc = 0.75, kappa = k, power = 0.9)$ncases
    expect_equal(b$n, ref, tolerance = 1e-4)
  }
  h <- samplesizeauc(auc = 0.8, auc0 = 0.7)
  v <- function(a, n) testflow:::aucvar(a, n, 1, "hanleymcneil")
  expect_equal(qnorm(0.975) * sqrt(v(0.7, h$n)) + qnorm(0.8) * sqrt(v(0.8, h$n)), 0.1, tolerance = 1e-8)
  expect_lt(samplesizeauc(auc = 0.8, auc0 = 0.7, alternative = "one.sided")$n, h$n)
})

test_that("samplesizeauc with prevalence, methods and errors", {
  p <- samplesizeauc(auc = 0.8, auc0 = 0.7, prevalence = 0.2)
  expect_equal(p$n_total, ceiling(ceiling(p$n) / 0.2)); expect_gte(p$n_per_group[["cases"]], p$n)
  expect_equal(sum(p$n_per_group), p$n_total)
  expect_output(print(p), "prevalence"); expect_output(print(summary(p))); expect_match(report(p), "expected")
  expect_s3_class(as.data.frame(p), "data.frame"); expect_s3_class(plot(p), "ggplot")
  expect_s3_class(plot(p, vary = list(auc = c(0.78, 0.8, 0.85))), "ggplot")
  expect_s3_class(plot(samplesizeauc(auc = 0.8, width = 0.05)), "ggplot")
  expect_error(samplesizeauc(0.8), "either"); expect_error(samplesizeauc(0.4, width = 0.1), "0.5, 1")
  expect_error(samplesizeauc(0.8, width = 0.05, ratio = 2, prevalence = 0.3), "not both")
})
