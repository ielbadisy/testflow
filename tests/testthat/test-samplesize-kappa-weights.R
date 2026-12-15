test_that("weighted kappa variance equals vcd::Kappa ASE on the planning table", {
  skip_if_not_installed("vcd")
  p <- c(0.2, 0.3, 0.3, 0.2); k <- 0.6; n <- 1000
  tab <- n * ((1 - k) * outer(p, p) + k * diag(p))
  for (w in c("linear", "quadratic")) {
    K <- vcd::Kappa(tab, weights = c(linear = "Equal-Spacing", quadratic = "Fleiss-Cohen")[[w]])
    expect_equal(unname(K$Weighted["value"]), k)
    v <- testflow:::kappavar(k, p, testflow:::kappaweights(4, w))
    expect_equal(n * unname(K$Weighted["ASE"])^2, v, tolerance = 1e-10)
    x <- samplesizekappa(kappa = k, width = 0.1, props = p, weights = w)
    expect_equal(x$n, qnorm(0.975)^2 * v / 0.01)
  }
  expect_equal(n * unname(vcd::Kappa(tab)$Unweighted["ASE"])^2, testflow:::kappavar(k, p), tolerance = 1e-10)
})

test_that("samplesizekappa weights: unweighted unchanged, two categories identical, report", {
  expect_equal(samplesizekappa(kappa = 0.7, width = 0.1, props = 0.3)$n_total, 236L)
  a <- samplesizekappa(kappa = 0.6, kappa0 = 0.4, props = 0.3, power = 0.8)
  expect_equal(samplesizekappa(kappa = 0.6, kappa0 = 0.4, props = 0.3, power = 0.8, weights = "quadratic")$n, a$n)
  q <- samplesizekappa(kappa = 0.7, kappa0 = 0.5, props = c(0.2, 0.3, 0.3, 0.2), weights = "quadratic")
  expect_match(report(q), "quadratic weighted kappa = 0.700"); expect_output(print(q), "quadratic weights")
  expect_s3_class(plot(q, vary = list(kappa = c(0.65, 0.7, 0.75))), "ggplot")
})

test_that("weighted kappa design power holds by simulation", {
  skip_on_cran()
  set.seed(5); p <- c(0.2, 0.3, 0.3, 0.2); W <- testflow:::kappaweights(4, "linear")
  n <- samplesizekappa(kappa = 0.7, kappa0 = 0.5, props = p, weights = "linear")$n_total
  pr <- as.vector(0.3 * outer(p, p) + 0.7 * diag(p)); v0 <- testflow:::kappavar(0.5, p, W)
  kw <- function(t) { t <- t / sum(t); pe <- sum(W * outer(rowSums(t), colSums(t))); (sum(W * t) - pe) / (1 - pe) }
  rej <- mean(replicate(2000, abs(kw(matrix(rmultinom(1, n, pr), 4)) - 0.5) / sqrt(v0 / n) > qnorm(0.975)))
  expect_lt(abs(rej - 0.8), 0.03)
})
