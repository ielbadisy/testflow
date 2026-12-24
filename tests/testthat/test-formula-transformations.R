# A transformed formula must give the same numbers as the same formula on a column transformed beforehand.
set.seed(1); n <- 120
d <- data.frame(y = exp(rnorm(n, 4, 0.6)), x = exp(rnorm(n)), z = exp(rnorm(n)), g = rep(c("a", "b"), n / 2),
                g3 = rep(c("u", "v", "w"), each = n / 3), s = sample(c("s1", "s2"), n, TRUE), time = rexp(n),
                st = sample(1:2, n, TRUE), o = sample(c("lo", "mid", "hi"), n, TRUE))
d <- transform(d, ly = log(y), lx = log(x), gr = factor(g, c("b", "a")), hi = x > 1, y50 = y > 50,
               of = factor(o, c("lo", "mid", "hi")), g3r = factor(g3, c("w", "v", "u")), t2 = time * 2, dead = st == 2)
nums <- function(r) {
  r <- unclass(r)
  unname(rapply(r[setdiff(names(r), c("data", "call", "plot"))], as.numeric, "numeric", how = "unlist"))
}
same <- function(a, b) suppressWarnings(expect_equal(nums(a), nums(b)))

test_that("two-variable tests apply transformations on both sides", {
  for (m in c("welch", "wilcoxon", "auto"))
    same(testtwogroups(log(y) ~ g, d, method = m, plot = FALSE), testtwogroups(ly ~ g, d, method = m, plot = FALSE))
  same(testtwogroups(y ~ factor(g, c("b", "a")), d, plot = FALSE), testtwogroups(y ~ gr, d, plot = FALSE))
  same(testtwogroups(y ~ I(x > 1), d, plot = FALSE), testtwogroups(y ~ hi, d, plot = FALSE))
  same(testgroups(log(y) ~ factor(g3, c("w", "v", "u")), d, method = "anova", plot = FALSE),
       testgroups(ly ~ g3r, d, method = "anova", plot = FALSE))
  same(testdunn(log(y) ~ factor(g3, c("w", "v", "u")), d, plot = FALSE), testdunn(ly ~ g3r, d, plot = FALSE))
  same(testcorrelation(log(y) ~ log(x), d, plot = FALSE), testcorrelation(ly ~ lx, d, plot = FALSE))
  same(testcategorical((x > 1) ~ s, d, plot = FALSE), testcategorical(hi ~ s, d, plot = FALSE))
  same(testtrend(g ~ factor(o, c("lo", "mid", "hi")), d, plot = FALSE), testtrend(g ~ of, d, plot = FALSE))
  same(testpaired(log(y) ~ log(x), d, plot = FALSE), testpaired(ly ~ lx, d, plot = FALSE))
  same(teststratified(I(x > 1) ~ g | s, d, plot = FALSE), teststratified(hi ~ g | s, d, plot = FALSE))
  same(testpermutation(log(y) ~ g, d, B = 199, seed = 1, plot = FALSE),
       testpermutation(ly ~ g, d, B = 199, seed = 1, plot = FALSE))
  for (f in list(log(y) ~ g, log(y) ~ 1))
    same(testbootstrap(f, d, B = 199, seed = 1, plot = FALSE),
         testbootstrap(update(f, ly ~ .), d, B = 199, seed = 1, plot = FALSE))
})

test_that("models describe the transformed outcome", {
  same(testfactorial(log(y) ~ I(x > 1) * g3, d, plot = FALSE), testfactorial(ly ~ hi * g3, d, plot = FALSE))
  same(testlinearregression(log(y) ~ x + g, d, plot = FALSE), testlinearregression(ly ~ x + g, d, plot = FALSE))
  same(testlogisticregression(I(y > 50) ~ x, d, plot = FALSE), testlogisticregression(y50 ~ x, d, plot = FALSE))
  skip_if_not_installed("MASS"); skip_if_not_installed("nnet")
  same(testordinalregression(factor(o, c("lo", "mid", "hi")) ~ x, d, plot = FALSE),
       testordinalregression(of ~ x, d, plot = FALSE))
  same(testmultinomialregression(factor(o, c("lo", "mid", "hi")) ~ x, d, plot = FALSE),
       testmultinomialregression(of ~ x, d, plot = FALSE))
})

test_that("survival functions accept calls in Surv() and keep the group labels right", {
  a <- testsurvival(survival::Surv(time * 2, st == 2) ~ factor(g, c("b", "a")), d, plot = FALSE)
  b <- testsurvival(survival::Surv(t2, dead) ~ gr, d, plot = FALSE)
  same(a, b)
  expect_equal(a$descriptives, b$descriptives)
  expect_equal(a$effect_size$name, "Hazard ratio (a vs b)")
  same(testcox(survival::Surv(time * 2, st == 2) ~ x + g, d, plot = FALSE),
       testcox(survival::Surv(t2, dead) ~ x + g, d, plot = FALSE))
})

test_that("sumtab, testbalance and testpropensity apply transformations", {
  cells <- function(x) lapply(as.list(x)[-1], as.character)
  expect_equal(cells(sumtab(~ log(y) + x | I(x > 1), d, p_value = TRUE)), cells(sumtab(~ ly + x | hi, d, p_value = TRUE)))
  same(testbalance(factor(g, c("b", "a")) ~ log(x) + z, d, plot = FALSE), testbalance(gr ~ lx + z, d, plot = FALSE))
  same(testpropensity(log(y) ~ factor(g, c("b", "a")), d, ps = ~ x + z, plot = FALSE),
       testpropensity(ly ~ gr, d, ps = ~ x + z, plot = FALSE))
  # `.` leaves out the raw columns behind the outcome and the treatment.
  e <- d[c("y", "g", "x", "z")]
  same(testpropensity(log(y) ~ factor(g), e, ps = ~ ., plot = FALSE),
       testpropensity(log(y) ~ factor(g), e, ps = ~ x + z, plot = FALSE))
})

test_that("transformations are shown, and find the caller's objects", {
  expect_equal(testtwogroups(log(y) ~ g, d, plot = FALSE)$outcome, "log(y)")
  f <- function() { lev <- c("b", "a"); testtwogroups(log(y) ~ factor(g, levels = lev), d, plot = FALSE) }
  same(f(), testtwogroups(ly ~ gr, d, plot = FALSE))
  fm <- log(y) ~ g
  same(testtwogroups(fm, d, plot = FALSE), testtwogroups(ly ~ g, d, plot = FALSE))
  same(testtwogroups(d, log(y) ~ g, plot = FALSE), testtwogroups(d, ly ~ g, plot = FALSE))
})

test_that("terms that are not one value per row, or combine variables, are refused", {
  expect_error(testtwogroups(mean(y) ~ g, d), "one value per row")
  expect_error(testtwogroups(cbind(y, x) ~ g, d), "one value per row")
  expect_error(testtwogroups(y ~ g + s, d), "one outcome")
  expect_error(testcorrelation(y ~ x / 2, d), "I(x / 2)", fixed = TRUE)
  expect_error(testpermutation(y ~ g + s, d), "one outcome")
  expect_error(teststratified(hi ~ g | s + g3, d), "stratum")
})

test_that("non-syntactic group names work in testsurvival and Tukey comparisons", {
  e <- setNames(d[c("y", "g3", "time", "st")], c("my y", "my group", "time", "st"))
  same(testgroups(`my y` ~ `my group`, e, method = "anova", plot = FALSE), testgroups(y ~ g3, d, method = "anova", plot = FALSE))
  same(testsurvival(survival::Surv(time, st) ~ `my group`, e, plot = FALSE),
       testsurvival(survival::Surv(time, st) ~ g3, d, plot = FALSE))
})
