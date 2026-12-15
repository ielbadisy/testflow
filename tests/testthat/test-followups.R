test_that("pairwise_mcnemar() keeps a 2 x 2 table for a constant measure and matches mcnemar.test", {
  m <- cbind(a = c(0, 1, 1, 0, 1, 1, 0, 1), b = c(1, 1, 0, 0, 1, 0, 1, 1), c = 1)
  pw <- pairwise_mcnemar(m, colnames(m))
  f <- function(x) factor(x, 0:1)
  ref <- stats::mcnemar.test(table(f(m[, "a"]), f(m[, "c"])))
  expect_equal(pw$statistic[2], unname(ref$statistic)); expect_equal(pw$p[2], ref$p.value)
  expect_equal(pw$p.adj, stats::p.adjust(pw$p, "BH"))
})

test_that("samplesize() routes the multinomial endpoint and the plot names the noncentral chi-square", {
  a <- samplesize("multinomial", w = 0.3, k = 4, power = 0.8)
  b <- samplesizemultinomial(w = 0.3, k = 4, power = 0.8)
  expect_equal(a$n, b$n); expect_equal(a$n_total, b$n_total)
  p <- plot(b, type = "curve")
  expect_equal(p$labels$caption, "Power curve: exact noncentral chi-square.")
})

test_that("report() gives the CI of the effect estimate when it has one", {
  d <- data.frame(x = rep(c("a", "b"), each = 50), y = rep(c("yes", "no", "yes", "no"), c(30, 20, 18, 32)))
  x <- testcategorical(d, x, y, plot = FALSE)
  e <- x$effect_size
  expect_match(report(x), paste0("95% CI [", format_stat(e$conf.low[1]), ", ", format_stat(e$conf.high[1]), "]"),
               fixed = TRUE)
})

test_that("correlation matrix prints the smallest adjusted pairwise p", {
  x <- suppressWarnings(testcorrelationmatrix(mtcars, c(mpg, wt, hp), plot = FALSE))
  expect_match(format_primary_result(x), "smallest adjusted pairwise p")
})

test_that("factorial Levene check keeps its p value with one p column", {
  d <- transform(ToothGrowth, dose = factor(dose))
  x <- testfactorial(len ~ supp * dose, d, plot = FALSE)
  lev <- x$assumptions[x$assumptions$name == "Variance homogeneity", ]
  ref <- car::leveneTest(len ~ interaction(supp, dose), d)
  expect_equal(lev$p_value, ref[["Pr(>F)"]][1]); expect_false("p" %in% names(x$assumptions))
})

test_that("post hoc plot reads group1 - group2 and names per-comparison CIs", {
  d <- transform(ToothGrowth, dose = factor(dose))
  x <- testgroups(len ~ dose, d, posthoc = "welch")
  p <- plot(x, type = "posthoc")
  tb <- x$posthoc$table
  expect_equal(levels(p$data$pair), rev(paste(tb$group1, "-", tb$group2)))
  expect_match(gsub("\n", " ", p$labels$caption), "per-comparison (unadjusted) CI", fixed = TRUE)
  expect_equal(p$labels$x, "Mean difference")
  expect_match(plot(testgroups(len ~ dose, d, method = "anova", posthoc = "tukey"), type = "posthoc")$labels$caption,
               "simultaneous 95% CI", fixed = TRUE)
})

test_that("descriptives keep the factor level order", {
  d <- data.frame(y = 1:9, g = factor(rep(c("low", "mid", "high"), each = 3), c("low", "mid", "high")))
  expect_equal(descriptives_numeric(d, "y", "g")$group, c("low", "mid", "high"))
  expect_equal(descriptives_numeric(transform(d, g = as.character(g)), "y", "g")$group, c("high", "low", "mid"))
})

test_that("paired rank-biserial r uses the 0.1 / 0.3 / 0.5 scale", {
  e <- rank_biserial_paired(c(1, 2, 3, 4, 5, 6), c(1.5, 2.2, 2.6, 4.8, 5.1, 6.9))
  expect_equal(e$magnitude, magnitude_w(e$estimate))
})

test_that("testdiagnostic prints the number correct as an integer", {
  d <- data.frame(t = rep(c("neg", "pos", "neg", "pos"), c(80, 12, 9, 41)),
                  r = rep(c("absent", "absent", "present", "present"), c(80, 12, 9, 41)))
  x <- testdiagnostic(d, t, r, plot = FALSE)
  expect_match(primary_text(x), "^number correct = 121, p")
})

test_that("one-sided log-rank prints the signed z", {
  skip_if_not_installed("carData")
  l <- testsurvival(survival::Surv(week, arrest) ~ fin, carData::Rossi, alternative = "less", plot = FALSE)
  expect_match(primary_text(l), paste0("^z = ", format_stat(l$primary_test$z), ", p"))
  two <- testsurvival(survival::Surv(week, arrest) ~ fin, carData::Rossi, plot = FALSE)
  expect_match(primary_text(two), "^chi-square\\(1\\)")
})

test_that("non-inferiority report labels the one-sided interval", {
  x <- testequivalence(len ~ supp, ToothGrowth, lower = -5, upper = Inf, plot = FALSE)
  expect_match(report(x), "95% one-sided CI [", fixed = TRUE)
})
