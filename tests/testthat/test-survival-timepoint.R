lungd <- function() {
  d <- survival::lung; d$sex <- factor(d$sex, 1:2, c("M", "F")); d$st <- d$status - 1; d
}

test_that("testsurvival(timepoint) matches survfit + Greenwood by hand (linear and cloglog)", {
  d <- lungd()
  x <- testsurvival(survival::Surv(time, st) ~ sex, d, timepoint = 365, plot = FALSE)
  s <- summary(survival::survfit(survival::Surv(time, st) ~ sex, d), times = 365)
  se <- sqrt(sum(s$std.err^2)); z <- diff(s$surv) / se
  expect_equal(x$primary_test$statistic, z); expect_equal(x$primary_test$p.value, 2 * pnorm(-abs(z)))
  expect_equal(x$effect_size$estimate, diff(s$surv))
  expect_equal(c(x$effect_size$conf.low, x$effect_size$conf.high), diff(s$surv) + c(-1, 1) * qnorm(0.975) * se)
  # ComparisonSurv::Fixpoint.test(time, st, sex, 365): naive chi-square 6.64504, cloglog 6.20657
  expect_equal(z^2, 6.64504, tolerance = 1e-5)
  y <- testsurvival(survival::Surv(time, st) ~ sex, d, timepoint = 365, method = "cloglog", plot = FALSE)
  g <- log(-log(s$surv)); vg <- s$std.err^2 / (s$surv * log(s$surv))^2
  expect_equal(y$primary_test$statistic, (g[1] - g[2]) / sqrt(sum(vg)))
  expect_equal(y$primary_test$statistic^2, 6.20657, tolerance = 1e-5)
  expect_equal(y$effect_size$estimate, x$effect_size$estimate)
})

test_that("testsurvival(timepoint) keeps the log-rank, prints, reports and plots t", {
  d <- lungd()
  lr <- testsurvival(survival::Surv(time, st) ~ sex, d, plot = FALSE)
  x <- testsurvival(survival::Surv(time, st) ~ sex, d, timepoint = 365)
  expect_equal(x$alternative_tests$logrank$p.value, lr$primary_test$p.value)
  expect_equal(x$alternative_tests$hazard_ratio$estimate, lr$effect_size$estimate)
  expect_equal(x$alternative_tests$survival_at$group, c("M", "F"))
  expect_match(x$primary_test$null_hypothesis, "S1(t) = S2(t)", fixed = TRUE)
  expect_output(print(x), "z = 2.58"); expect_match(report(x), "Survival difference at t = 365 \\(F - M\\)")
  expect_true(any(vapply(x$plot$layers, function(l) inherits(l$geom, "GeomSegment"), TRUE)))
  expect_error(testsurvival(survival::Surv(time, st) ~ sex, d, timepoint = 365, alternative = "less"), "two-sided")
  expect_error(testsurvival(survival::Surv(time, st) ~ sex, d, timepoint = 5000), "beyond")
  d$g3 <- factor(rep(1:3, length.out = nrow(d)))
  expect_error(testsurvival(survival::Surv(time, st) ~ g3, d, timepoint = 365), "two groups")
})
