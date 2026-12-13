# Rating items in small groups can be constant within a group.
V <- c(1, 4, 1, 2, 5, 3, 2, 3, 3, 1)
p <- function(x) x$primary_test$p.value[1]

test_that("one constant group does not stop the two-group tests", {
  d <- data.frame(y = c(rep(1, 10), V), g = gl(2, 10))
  expect_equal(p(testtwogroups(y ~ g, d)), stats::t.test(y ~ g, d)$p.value)
  expect_equal(p(testtwogroups(y ~ g, d, method = "wilcoxon")), stats::wilcox.test(y ~ g, d, exact = FALSE)$p.value)
  a <- testtwogroups(y ~ g, d, method = "auto")
  expect_equal(a$recommended$test, "Wilcoxon rank-sum test")
  expect_true("not checked" %in% a$assumptions$status)
  expect_equal(sumtab(~ y | g, d, p_value = TRUE, method = "welch")$test, "Welch t-test")
})

test_that("one constant group does not stop the multi-group tests", {
  d <- data.frame(y = c(rep(1, 10), V, V + 1), g = gl(3, 10))
  expect_equal(p(testgroups(y ~ g, d, method = "auto")), stats::kruskal.test(y ~ g, d)$p.value)
  expect_equal(p(testgroups(y ~ g, d, method = "anova")), summary(stats::aov(y ~ g, d))[[1]][["Pr(>F)"]][1])
  w <- testgroups(y ~ g, d, method = "welch")
  expect_true(is.na(p(w)))
  expect_null(w$posthoc)
  expect_match(report(w), "could not compute a p-value")
})

test_that("tests without any variation are NA, the valid ones still run", {
  two <- data.frame(y = rep(1:2, each = 10), g = gl(2, 10))
  expect_true(is.na(p(testtwogroups(y ~ g, two))))
  expect_lt(p(testtwogroups(y ~ g, two, method = "wilcoxon")), .001)
  flat <- data.frame(y = rep(3, 30), g = gl(3, 10))
  expect_true(is.na(p(suppressWarnings(testgroups(y ~ g, flat, method = "anova")))))
  expect_true(is.na(suppressWarnings(sumtab(~ y | g, flat, p_value = TRUE, method = "student"))$p.value))
  shift <- data.frame(b = 1:10, a = 2:11)
  expect_true(is.na(p(testpaired(a ~ b, shift, method = "t"))))
  expect_lt(p(testpaired(a ~ b, shift, method = "auto")), .01)
  expect_true(is.na(p(testpaired(a ~ b, data.frame(b = 1:10, a = 1:10)))))
  expect_true(is.na(p(testonesample(data.frame(y = rep(3, 10)), y, mu = 3))))
})

test_that("results without a p-value print, report, convert and plot", {
  for (m in c("welch", "wilcoxon")) {
    x <- testtwogroups(y ~ g, data.frame(y = rep(3, 20), g = gl(2, 10)), method = m)
    expect_output(print(x), "could not compute")
    expect_match(as.data.frame(x)$decision, "No decision")
    expect_no_error(ggplot2::ggplot_build(plot(x)))
  }
})

test_that("constant variables give a clear correlation error; other t test errors still surface", {
  expect_error(testcorrelation(y ~ x, data.frame(y = V, x = 1)), "same value for every row")
  expect_error(testtwogroups(y ~ g, data.frame(y = c(1, V), g = c("a", rep("b", 10)))), "not enough")
})
