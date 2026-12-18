psdata <- function(n = 600) {
  set.seed(1)
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4))
  d$a <- rbinom(n, 1, plogis(-0.3 + 0.8 * d$x1 - 0.6 * d$x2))
  d$y <- 1 + d$a + d$x1 + rnorm(n)
  d$b <- rbinom(n, 1, plogis(-0.5 + 0.5 * d$a + 0.7 * d$x1))
  d$time <- rexp(n, 0.1 * exp(0.4 * d$a + 0.5 * d$x1)); d$ev <- rbinom(n, 1, 0.8)
  d
}
vt <- function(x, i) x$alternative_tests$variance_table[i, ]

test_that("weighting: estimate and M-estimation SE equal PSweight for every estimand and effect", {
  skip_if_not_installed("PSweight")
  d <- psdata()
  for (est in c("ATE", "ATT", "ATO")) for (out in c("y", "b")) {
    p <- PSweight::PSweight(ps.formula = a ~ x1 + x2, yname = out, data = d,
                            weight = c(ATE = "IPW", ATT = "treated", ATO = "overlap")[[est]])
    for (ef in if (out == "y") "difference" else c("difference", "ratio", "oddsratio")) {
      s <- summary(p, type = c(difference = "DIF", ratio = "RR", oddsratio = "OR")[[ef]])$estimates
      x <- testpropensity(reformulate("a", out), d, ps = ~ x1 + x2, estimand = est, effect = ef)$primary_test
      expect_equal(if (ef == "difference") x$estimate else log(x$estimate), s[1, "Estimate"], tolerance = 1e-10)
      expect_equal(x$std.error, s[1, "Std.Error"], tolerance = 1e-8)
    }
  }
})

test_that("weighting: weights-known SE equals HC0 sandwich, naive SE equals weighted lm", {
  skip_if_not_installed("sandwich")
  d <- psdata()
  e <- fitted(glm(a ~ x1 + x2, binomial, d)); w <- ifelse(d$a == 1, 1 / e, 1 / (1 - e))
  fit <- lm(y ~ a, d, weights = w)
  x <- testpropensity(y ~ a, d, ps = ~ x1 + x2)
  expect_equal(vt(x, 2)$std.error, sqrt(sandwich::vcovHC(fit, type = "HC0")[2, 2]), tolerance = 1e-10)
  expect_equal(vt(x, 3)$std.error, summary(fit)$coefficients[2, 2], tolerance = 1e-10)
  expect_equal(x$primary_test$estimate, unname(coef(fit)[2]), tolerance = 1e-10)
  # supplied scores: no M-estimation row, primary = weights treated as known
  y <- testpropensity(y ~ a, d, ps = e)
  expect_equal(y$primary_test$std.error, vt(x, 2)$std.error, tolerance = 1e-12)
  expect_null(y$alternative_tests$balance_table)
})

test_that("weighting with a survival outcome equals a weighted robust Cox model", {
  d <- psdata()
  e <- fitted(glm(a ~ x1 + x2, binomial, d)); w <- ifelse(d$a == 1, 1 / e, 1 / (1 - e))
  fit <- survival::coxph(Surv(time, ev) ~ a, d, weights = w, robust = TRUE)
  x <- testpropensity(Surv(time, ev) ~ a, d, ps = ~ x1 + x2)
  expect_equal(x$primary_test$estimate, unname(exp(coef(fit))), tolerance = 1e-10)
  expect_equal(x$primary_test$std.error, sqrt(fit$var[1, 1]), tolerance = 1e-10)
})

test_that("matching: same pairs as MatchIt; paired SE equals the paired t-test SE", {
  skip_if_not_installed("MatchIt")
  d <- psdata()
  m <- MatchIt::matchit(a ~ x1 + x2, d, method = "nearest", distance = "glm", link = "linear.logit",
                        caliper = 0.2, m.order = "largest")
  x <- testpropensity(y ~ a, d, ps = ~ x1 + x2, method = "matching")
  e <- fitted(glm(a ~ x1 + x2, binomial, d))
  pr <- match_pairs(e, d$a, 0.2)
  mi <- MatchIt::match.data(m)
  expect_setequal(which(!is.na(pr)), as.integer(rownames(mi)))
  ours <- tapply(seq_along(pr), pr, function(i) paste(sort(i), collapse = "-"))
  theirs <- tapply(as.integer(rownames(mi)), mi$subclass, function(i) paste(sort(i), collapse = "-"))
  expect_setequal(unname(ours), unname(theirs))
  o <- order(pr, -d$a); Y <- matrix(d$y[o][!is.na(pr[o])], ncol = 2, byrow = TRUE)
  tt <- t.test(Y[, 1], Y[, 2], paired = TRUE)
  expect_equal(x$primary_test$estimate, unname(tt$estimate), tolerance = 1e-10)
  expect_equal(x$primary_test$std.error, tt$stderr, tolerance = 1e-10)
  expect_equal(vt(x, 2)$std.error, sqrt(var(Y[, 1]) / nrow(Y) + var(Y[, 2]) / nrow(Y)), tolerance = 1e-10)
  expect_equal(sum(x$alternative_tests$ess$n), nrow(d))
  expect_error(testpropensity(y ~ a, d, ps = ~ x1 + x2, method = "matching", estimand = "ATE"), "ATT")
})

test_that("matching: cluster-robust Cox for survival, paired delta method for the risk ratio", {
  d <- psdata()
  x <- testpropensity(Surv(time, ev) ~ a, d, ps = ~ x1 + x2, method = "matching")
  e <- fitted(glm(a ~ x1 + x2, binomial, d)); d$pair <- match_pairs(e, d$a, 0.2)
  fit <- survival::coxph(Surv(time, ev) ~ a, d[!is.na(d$pair), ], cluster = pair)
  expect_equal(x$primary_test$std.error, sqrt(fit$var[1, 1]), tolerance = 1e-10)
  r <- testpropensity(b ~ a, d, ps = ~ x1 + x2, method = "matching", effect = "ratio")$primary_test
  m <- d[!is.na(d$pair), ]; m <- m[order(m$pair, -m$a), ]
  Y <- matrix(m$b, ncol = 2, byrow = TRUE); mu <- colMeans(Y); D <- c(1, -1) / mu
  expect_equal(r$estimate, mu[1] / mu[2], tolerance = 1e-12)
  expect_equal(r$std.error, sqrt(drop(D %*% cov(Y) %*% D) / nrow(Y)), tolerance = 1e-12)
})

test_that("stratification: quintile estimate and variance by hand", {
  d <- psdata()
  x <- testpropensity(y ~ a, d, ps = ~ x1 + x2, method = "stratification")
  e <- fitted(glm(a ~ x1 + x2, binomial, d))
  s <- cut(e, quantile(e, 0:5 / 5), include.lowest = TRUE, labels = FALSE)
  k <- split(d, s); wk <- sapply(k, nrow) / nrow(d)
  tau <- sapply(k, function(z) mean(z$y[z$a == 1]) - mean(z$y[z$a == 0]))
  v <- sapply(k, function(z) var(z$y[z$a == 1]) / sum(z$a) + var(z$y[z$a == 0]) / sum(1 - z$a))
  expect_equal(x$primary_test$estimate, sum(wk * tau), tolerance = 1e-12)
  expect_equal(x$primary_test$std.error, sqrt(sum(wk^2 * v)), tolerance = 1e-12)
  expect_equal(nrow(x$alternative_tests$strata_table), 5)
  expect_equal(testpropensity(Surv(time, ev) ~ a, d, ps = ~ x1 + x2, method = "stratification")$primary_test$estimate,
    unname(exp(coef(survival::coxph(Surv(time, ev) ~ a + strata(s), d)))), tolerance = 1e-10)
})

test_that("interface: errors, missing values, ~ ., printing", {
  d <- psdata()
  expect_error(testpropensity(y ~ a, d, ps = ~ x1, effect = "ratio"), "binary")
  expect_error(testpropensity(y ~ a, d, ps = ~ x1, estimand = "ATO", method = "stratification"), "ATE")
  expect_error(testpropensity(y ~ a, d, ps = rep(1, nrow(d))), "\\(0, 1\\)")
  d$x1[1:3] <- NA
  x <- testpropensity(y ~ a, d[c("y", "a", "x1", "x2")], ps = ~ .)
  expect_equal(nrow(x$data), nrow(d) - 3)
  expect_equal(x$alternative_tests$balance_table$variable, c("x1", "x2"))
  expect_true(any(grepl("3 row", x$assumptions$message)))
  expect_output(print(x), "M-estimation")
  expect_s3_class(x$plot, "ggplot")
  expect_match(report(x), "accounts for the estimation of the propensity score")
  expect_equal(nrow(as_tibble(x)), 1)
})
