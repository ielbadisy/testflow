# Fixes from the book (core group): summary labels, Welch df, assumption p values, basetables, plot dots,
# local seeding, numeric sumtab columns, categorical rationale.

sumout <- function(x) { op <- options(testflow.cli_colors = FALSE); on.exit(options(op)); capture.output(summary(x)) }
set.seed(10)
laptop <- data.frame(y = c(rnorm(40, 70, 15), rnorm(40, 68, 15)), g = rep(c("laptop", "longhand"), each = 40))

test_that("summary() prints H0 once", {
  set.seed(1)
  out <- sumout(testtwogroups(y ~ g, laptop, plot = FALSE))
  expect_false(any(grepl("H0: H0:", out, fixed = TRUE)))
  expect_true(any(grepl("^H0: the population mean", out)))
})

test_that("summary() CI label follows conf.level, is one-sided for non-inferiority, absent without CI", {
  set.seed(2)
  d <- data.frame(y = c(rnorm(50, 0, 10), rnorm(50, 1, 10)), g = rep(c("a", "b"), each = 50))
  eq <- sumout(testequivalence(y ~ g, d, lower = -8, upper = 8, plot = FALSE))
  expect_true(any(grepl("^90% CI: \\[", eq)))
  expect_false(any(grepl("95% CI", eq)))
  ni <- sumout(testequivalence(y ~ g, d, lower = -8, upper = Inf, plot = FALSE))
  expect_true(any(grepl("^95% one-sided CI: \\[", ni)))
  d3 <- data.frame(y = c(rnorm(30), rnorm(30, 0, 3), rnorm(30, 0.5, 5)), g = rep(c("a", "b", "c"), each = 30))
  w <- sumout(testgroups(y ~ g, d3, method = "welch", plot = FALSE))
  expect_false(any(grepl("CI: [NA, NA]", w, fixed = TRUE)))
  expect_false(any(grepl("CI:", w, fixed = TRUE)))
})

test_that("Welch ANOVA keeps both df in summary() and as_tibble()", {
  set.seed(3)
  d3 <- data.frame(y = c(rnorm(30), rnorm(30, 0, 3), rnorm(30, 0.5, 5)), g = rep(c("a", "b", "c"), each = 30))
  x <- testgroups(y ~ g, d3, method = "welch", plot = FALSE)
  ref <- stats::oneway.test(y ~ g, d3)
  tb <- as_tibble(x)
  expect_s3_class(tb, "basetable")
  expect_equal(c(tb$df, tb$df2), unname(ref$parameter), tolerance = 1e-10)
  expect_equal(tb$statistic, unname(ref$statistic), tolerance = 1e-10)
  expect_true(any(grepl(paste0("^df: 2.00, ", format_stat(ref$parameter[2]), "$"), sumout(x))))
  expect_match(report(x), stat_text("F", tb$statistic, c(tb$df, tb$df2)), fixed = TRUE)
  expect_true(is.na(as_tibble(testtwogroups(y ~ g, laptop, plot = FALSE))$df2))
})

test_that("assumptions: one p column, printed for every check", {
  set.seed(4)
  x <- testtwogroups(y ~ g, laptop, plot = FALSE)
  a <- x$assumptions
  expect_false("p" %in% names(a))
  lev <- car::leveneTest(y ~ factor(g), laptop)
  expect_equal(a$p_value[a$name == "Variance homogeneity"], lev[["Pr(>F)"]][1], tolerance = 1e-10)
  expect_equal(a$p_value[a$name == "Variance ratio check"], stats::var.test(y ~ g, laptop)$p.value, tolerance = 1e-10)
  op <- options(testflow.cli_colors = FALSE); on.exit(options(op))
  out <- capture.output(print(x))
  expect_match(out[grepl("Levene test", out)], "; p = ", fixed = TRUE)
  expect_match(out[grepl("var.test", out)], "; p = ", fixed = TRUE)
  set.seed(5)
  d3 <- data.frame(y = rnorm(60), g = rep(c("a", "b", "c"), each = 20))
  g <- testgroups(y ~ g, d3, plot = FALSE)$assumptions
  expect_false("p" %in% names(g))
  expect_equal(g$p_value[g$name == "Bartlett test"], stats::bartlett.test(y ~ g, d3)$p.value, tolerance = 1e-10)
})

test_that("primary_test and alternative_tests elements are basetables", {
  set.seed(6)
  x <- testtwogroups(y ~ g, laptop, plot = FALSE)
  expect_s3_class(x$primary_test, "basetable")
  expect_false(inherits(x$primary_test, "tbl_df"))
  for (a in x$alternative_tests) if (is.data.frame(a)) expect_false(inherits(a, "tbl_df"))
  d3 <- data.frame(y = rnorm(60), g = rep(c("a", "b", "c"), each = 20))
  y <- testgroups(y ~ g, d3, plot = FALSE)
  expect_s3_class(y$primary_test, "basetable")
  expect_true(all(vapply(y$alternative_tests, inherits, NA, "basetable")))
  # Primary tests replaced after construction (partial correlation) are basetables too.
  d <- data.frame(u = rnorm(40), w = rnorm(40), z = rnorm(40))
  pc <- testcorrelation(d, u, w, covariates = "z", plot = FALSE)
  expect_s3_class(pc$primary_test, "basetable")
})

test_that("plot() warns on unknown arguments", {
  set.seed(7)
  x <- testtwogroups(y ~ g, laptop)
  expect_warning(plot(x, type = "posthoc"), "Unused argument.*type")
  expect_silent(plot(x, title = "A"))
})

test_that("makecardiodata() seeds locally and restores the caller's RNG state", {
  set.seed(1); a <- runif(1)
  set.seed(1); d1 <- makecardiodata(); b <- runif(1)
  expect_identical(a, b)
  set.seed(99); d2 <- makecardiodata()
  expect_identical(d1, d2)
  set.seed(99); c1 <- runif(1); set.seed(99); invisible(makecardiodata()); expect_identical(c1, runif(1))
})

test_that("sumtab() stores SMD and p.value as numbers, prints as before", {
  d <- makecardiodata(120, seed = 1)
  s <- sumtab(~ age + sex | smoker, d, p_value = TRUE, smd = TRUE)
  expect_type(s$p.value, "double"); expect_type(s$SMD, "double")
  expect_equal(s$p.value[1], stats::t.test(age ~ smoker, d)$p.value, tolerance = 1e-12)
  sm <- function(a, b) abs(mean(b) - mean(a)) / sqrt((var(a) + var(b)) / 2)
  expect_equal(s$SMD[1], sm(d$age[d$smoker == "yes"], d$age[d$smoker == "no"]), tolerance = 1e-12)
  out <- capture.output(print(s))
  expect_match(out[2], " 0.046 ", fixed = TRUE); expect_match(out[2], " 0.400$")
  s2 <- capture.output(print(sumtab(~ age | treatment, d, p_value = TRUE, p_digits = 2)))
  expect_match(s2[2], " 0.14 ", fixed = TRUE)
})

test_that("categorical_rationale() names the chi-square / Fisher rule", {
  expect_match(categorical_rationale(matrix(c(10, 12, 8, 9), 2)), "^Chi-square: all expected counts >= 5")
  expect_match(categorical_rationale(matrix(c(10, 12, 3, 9), 2)), "^Fisher: an expected count < 5")
})
