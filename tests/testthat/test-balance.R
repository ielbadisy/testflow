baldata <- function(n = 400) {
  set.seed(42)
  d <- data.frame(x1 = rnorm(n), x2 = rexp(n), f = factor(sample(letters[1:3], n, TRUE)), b = runif(n) < 0.4)
  d$a <- rbinom(n, 1, plogis(0.8 * d$x1 - 0.5 * d$x2 + 0.6 * (d$f == "b") + 0.5 * d$b))
  ps <- fitted(glm(a ~ x1 + x2 + f + b, binomial, d))
  d$w <- ifelse(d$a == 1, 1 / ps, 1 / (1 - ps)); d
}

test_that("testbalance matches cobalt before and after weighting", {
  skip_if_not_installed("cobalt")
  d <- baldata(); tab <- testbalance(a ~ x1 + x2 + b, d, weights = w)$alternative_tests$balance_table
  X <- transform(d[c("x1", "x2")], b = as.numeric(d$b)); bin <- c(FALSE, FALSE, TRUE)
  smd <- function(w = NULL) unname(abs(cobalt::col_w_smd(X, d$a, w, std = TRUE, s.d.denom = "pooled", bin.vars = bin)))
  expect_equal(tab$smd, smd(), tolerance = 1e-10)
  expect_equal(tab$smd_weighted, smd(d$w), tolerance = 1e-10)
  expect_equal(tab$var_ratio_weighted[1:2], unname(cobalt::col_w_vr(X[1:2], d$a, d$w)), tolerance = 1e-10)
  expect_true(is.na(tab$var_ratio[3]))
})

test_that("unweighted SMDs equal sumtab, also with missing values, and unit weights change nothing", {
  d <- baldata(); d$x1[1:15] <- NA; d$f[20:30] <- NA
  x <- testbalance(a ~ x1 + x2 + f + b, d, plot = FALSE); s <- sumtab(~ x1 + x2 + f + b | a, d, smd = TRUE)
  expect_equal(x$alternative_tests$balance_table$smd, s$SMD[!is.na(s$SMD)], tolerance = 1e-12)
  u <- testbalance(a ~ x1 + x2 + f + b, d, weights = rep(2, nrow(d)))$alternative_tests$balance_table
  expect_equal(u$smd_weighted, u$smd); expect_equal(u$var_ratio_weighted, u$var_ratio)
  expect_match(x$assumptions$message[1], "2 covariate")
})

test_that("categorical weighted SMD follows Yang-Dalton with unweighted variances", {
  d <- baldata(); tab <- testbalance(a ~ f, d, weights = w)$alternative_tests$balance_table
  P <- function(k, w) vapply(c("b", "c"), function(l) weighted.mean(d$f[d$a == k] == l, w[d$a == k]), 0)
  one <- rep(1, nrow(d)); V <- function(p) diag(p) - outer(p, p)
  D <- P(1, d$w) - P(0, d$w); S <- (V(P(1, one)) + V(P(0, one))) / 2
  expect_equal(tab$smd_weighted, sqrt(drop(t(D) %*% solve(S) %*% D)), tolerance = 1e-12)
})

test_that("weights: bare name, string and vector agree; zero weights drop rows; ESS is Kish", {
  d <- baldata(); tb <- function(x) x$alternative_tests$balance_table
  a <- testbalance(a ~ x1 + f, d, weights = w); ww <- d$w
  expect_equal(tb(a), tb(testbalance(a ~ x1 + f, d, weights = "w")))
  expect_equal(tb(a), tb(testbalance(a ~ x1 + f, d, weights = ww)))
  expect_equal(a$alternative_tests$ess$ess, as.vector(tapply(d$w, d$a, function(w) sum(w)^2 / sum(w^2))))
  z <- as.numeric(seq_len(nrow(d)) > 100); m <- testbalance(a ~ x1, d, weights = z)
  expect_equal(m$alternative_tests$ess$ess, as.vector(table(d$a[101:nrow(d)])) + 0)
})

test_that("formula: dot, transformations, interactions and degenerate covariates", {
  d <- baldata(); tb <- function(x) x$alternative_tests$balance_table
  expect_equal(tb(testbalance(a ~ ., d[c("a", "x1", "f")]))$variable, c("x1", "f"))
  d$sq <- d$x1^2
  expect_equal(tb(testbalance(a ~ I(x1^2), d))$smd, tb(testbalance(a ~ sq, d))$smd)
  expect_error(testbalance(a ~ x1 * x2, d), "product")
  expect_error(testbalance(f ~ x1, d), "two")
  expect_error(testbalance(a ~ x1, d, weights = -w), "non-negative")
  expect_error(testbalance(a ~ nope, d), "Missing required")
  d$k <- 1; d$one <- "z"; d$sep <- ifelse(d$a == 1, "t", "c")
  expect_equal(tb(testbalance(a ~ k + one + sep, d))$smd, c(0, 0, Inf))
})

test_that("testbalance prints without a p-value and reports the decision", {
  d <- baldata(); x <- testbalance(a ~ x1 + x2 + f + b, d, weights = w); tab <- x$alternative_tests$balance_table
  txt <- capture.output(print(x))
  expect_true(any(grepl("^Covariate Balance$", txt))); expect_false(any(grepl("p = ", txt)))
  expect_equal(x$primary_test$statistic, max(tab$smd_weighted))
  expect_equal(x$primary_test$n_above, sum(tab$smd_weighted > 0.1))
  expect_match(report(x), "before weighting.*after weighting")
  expect_match(summary(x)$decision, "above the threshold"); expect_match(as.data.frame(x)$decision, "above the threshold")
  expect_s3_class(plot(x), "ggplot"); expect_silent(ggplot2::ggplot_build(plot(x)))
})
