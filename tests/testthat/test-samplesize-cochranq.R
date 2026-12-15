test_that("samplesizecochranq: noncentrality, correlation route and k = 2 McNemar case", {
  x <- samplesizecochranq(p = c(0.3, 0.4, 0.5), discordance = 0.4)
  lam <- 2 * x$n * sum((c(0.3, 0.4, 0.5) - 0.4)^2) / 0.4
  expect_equal(pchisq(qchisq(0.95, 2), 2, ncp = lam, lower.tail = FALSE), 0.8, tolerance = 1e-8)
  expect_equal(x$n_total, 97L); expect_equal(x$n_per_group, x$n_total)
  # correlation 0 equals independence: pairwise discordance a(1-b) + b(1-a)
  p <- c(0.2, 0.3, 0.45); pr <- combn(3, 2); a <- p[pr[1, ]]; b <- p[pr[2, ]]
  expect_equal(samplesizecochranq(p, correlation = 0)$n, samplesizecochranq(p, discordance = mean(a + b - 2 * a * b))$n)
  r <- 0.4; d <- mean(a + b - 2 * (a * b + r * sqrt(a * (1 - a) * b * (1 - b))))
  expect_equal(samplesizecochranq(p, correlation = r)$n, samplesizecochranq(p, discordance = d)$n)
  m <- samplesizecochranq(c(0.3, 0.45), discordance = 0.35, power = 0.9)
  expect_equal(m$n, 0.35 * uniroot(function(l) pchisq(qchisq(0.95, 1), 1, l, lower.tail = FALSE) - 0.9,
                                   c(0, 100), tol = 1e-12)$root / 0.15^2, tolerance = 1e-6)
})

test_that("samplesizecochranq reaches the target power of testrepeatedcategorical() (simulation)", {
  skip_on_cran()
  set.seed(11); p <- c(0.3, 0.4, 0.5); mx <- 0.4
  pr <- combn(3, 2); a <- p[pr[1, ]]; b <- p[pr[2, ]]
  d <- mean(mx * abs(a - b) + (1 - mx) * (a * (1 - b) + b * (1 - a)))
  n <- samplesizecochranq(p, discordance = d)$n_total
  rej <- replicate(300, {
    u <- runif(n); s <- runif(n) < mx
    x <- as.data.frame(sapply(p, function(q) as.integer(ifelse(s, u < q, runif(n) < q)))); names(x) <- c("t1", "t2", "t3")
    testrepeatedcategorical(x, c(t1, t2, t3), plot = FALSE)$primary_test$p.value < 0.05
  })
  expect_lt(abs(mean(rej) - 0.8), 0.07)
})

test_that("samplesizecochranq methods and errors", {
  x <- samplesizecochranq(p = c(a = 0.3, b = 0.4, c = 0.5), correlation = 0.3, dropout = 0.1)
  expect_output(print(x), "Cochran"); expect_output(print(summary(x)))
  expect_match(report(x), "a = 0.300"); expect_s3_class(as.data.frame(x), "data.frame")
  expect_s3_class(plot(x), "ggplot"); expect_s3_class(plot(x, vary = list(correlation = c(0, 0.3, 0.5))), "ggplot")
  expect_error(samplesizecochranq(c(0.3, 0.4)), "either"); expect_error(samplesizecochranq(c(0.3, 0.3), discordance = 0.2), "differ")
  expect_error(samplesizecochranq(c(0.1, 0.9), correlation = 0.9), "attainable")
})
