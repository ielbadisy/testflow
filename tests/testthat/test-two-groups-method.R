test_that("testtwogroups method fixes the primary test", {
  set.seed(1)
  df <- data.frame(g = rep(c("a", "b"), each = 20))
  df$y <- c(stats::rnorm(20), stats::rnorm(20, 1, 3))
  w <- testtwogroups(y ~ g, df, method = "welch", plot = FALSE)
  s <- testtwogroups(y ~ g, df, method = "student", plot = FALSE)
  r <- testtwogroups(y ~ g, df, method = "wilcoxon", plot = FALSE)
  expect_equal(w$primary_test$p.value, stats::t.test(y ~ g, df)$p.value)
  expect_equal(s$primary_test$p.value, stats::t.test(y ~ g, df, var.equal = TRUE)$p.value)
  expect_equal(r$primary_test$p.value, stats::wilcox.test(y ~ g, df, exact = FALSE)$p.value)
  expect_match(w$recommended$rationale, "Pre-specified")
  a <- testtwogroups(y ~ g, df, plot = FALSE)
  expect_equal(a$recommended$test, testtwogroups(y ~ g, df, method = "welch", plot = FALSE)$recommended$test)
})

test_that("the default two-group test does not depend on the data", {
  set.seed(4)
  d <- data.frame(y = c(rexp(40), rexp(40) * 4), g = rep(c("a", "b"), each = 40))
  expect_equal(testtwogroups(y ~ g, d, plot = FALSE)$recommended$test, "Welch t-test")
  expect_equal(testtwogroups(y ~ g, d, method = "auto", plot = FALSE)$recommended$test, "Wilcoxon rank-sum test")
})

test_that("testgroups, testpaired and testonesample accept a fixed test", {
  set.seed(5)
  d <- data.frame(y = rexp(60), x = rexp(60), g = rep(c("a", "b", "c"), 20))
  p <- function(x) x$primary_test$p.value[1]
  expect_equal(p(testgroups(y ~ g, d, method = "anova", plot = FALSE)), summary(stats::aov(y ~ g, d))[[1]][["Pr(>F)"]][1])
  expect_equal(p(testgroups(y ~ g, d, method = "welch", plot = FALSE)), stats::oneway.test(y ~ g, d)$p.value)
  expect_equal(p(testgroups(y ~ g, d, method = "kruskal", plot = FALSE)), stats::kruskal.test(y ~ g, d)$p.value)
  expect_equal(p(testpaired(y ~ x, d, method = "t", plot = FALSE)), stats::t.test(d$y, d$x, paired = TRUE)$p.value)
  expect_equal(p(testpaired(y ~ x, d, method = "wilcoxon", plot = FALSE)),
               stats::wilcox.test(d$y, d$x, paired = TRUE, exact = FALSE)$p.value)
  expect_equal(p(testonesample(d, y, mu = 1, method = "t", plot = FALSE)), stats::t.test(d$y, mu = 1)$p.value)
  expect_equal(p(testonesample(d, y, mu = 1, method = "wilcoxon", plot = FALSE)),
               stats::wilcox.test(d$y, mu = 1, exact = FALSE)$p.value)
  expect_match(testgroups(y ~ g, d, method = "welch", plot = FALSE)$recommended$rationale, "Pre-specified")
})

test_that("rank tests state a rank null and tests of means a mean null", {
  set.seed(6)
  d <- data.frame(y = rexp(60), x = rexp(60), g = rep(c("a", "b", "c"), 20), h = rep(c("a", "b"), 30))
  h0 <- function(x) x$primary_test$null_hypothesis[1]
  rank <- list(testtwogroups(y ~ h, d, method = "wilcoxon", plot = FALSE), testgroups(y ~ g, d, method = "kruskal", plot = FALSE),
               testpaired(y ~ x, d, method = "wilcoxon", plot = FALSE), testonesample(d, y, mu = 1, method = "wilcoxon", plot = FALSE))
  mean <- list(testtwogroups(y ~ h, d, plot = FALSE), testgroups(y ~ g, d, method = "anova", plot = FALSE),
               testpaired(y ~ x, d, method = "t", plot = FALSE), testonesample(d, y, mu = 1, method = "t", plot = FALSE))
  for (x in rank) { expect_match(h0(x), "rank test"); expect_match(report(x), "rank test") }
  for (x in mean) { expect_match(h0(x), "mean"); expect_no_match(h0(x), "rank test") }
  expect_match(h0(testtwogroups(y ~ h, d, method = "wilcoxon", plot = FALSE)), "distribution of y is the same")
})
