test_that("Brunner-Munzel agrees with lawstat, with ties and unequal sizes", {
  skip_if_not_installed("lawstat")
  set.seed(1)
  for (i in 1:20) {
    d <- data.frame(y = c(rpois(12, 3), rpois(25, 4 + i %% 3)), g = rep(c("a", "b"), c(12, 25)))
    if (i %% 2) d$y <- d$y + rexp(37)
    x <- testtwogroups(y ~ g, d, method = "brunnermunzel", plot = FALSE)$primary_test
    # lawstat estimates P(X < Y) + P(X = Y)/2, so the groups are swapped
    ref <- lawstat::brunner.munzel.test(d$y[d$g == "b"], d$y[d$g == "a"])
    expect_equal(c(x$statistic, x$parameter, x$p.value, x$estimate), unname(c(ref$statistic, ref$parameter, ref$p.value, ref$estimate)), tolerance = 1e-10)
    expect_equal(c(x$conf.low, x$conf.high), pmin(1, pmax(0, as.numeric(ref$conf.int))), tolerance = 1e-10)
  }
})

test_that("theta, its interval and the reference group are reported", {
  d <- data.frame(y = c(3, 5, 8, 9, 12, 7, 1, 2, 4, 6, 5, 3), g = factor(rep(c("new", "old"), each = 6), c("new", "old")))
  x <- testtwogroups(y ~ g, d, method = "brunnermunzel")
  th <- mean(outer(d$y[1:6], d$y[7:12], ">") + outer(d$y[1:6], d$y[7:12], "==") / 2)
  expect_equal(x$recommended$test, "Brunner-Munzel test")
  expect_equal(x$primary_test$estimate, th)
  expect_equal(x$effect_size$estimate, c(th, 2 * th - 1))
  expect_equal(x$effect_size$conf.low[1], x$primary_test$conf.low)
  expect_match(report(x), "old, the reference group")
  expect_match(report(x), "P(new > old)", fixed = TRUE)
  expect_s3_class(x$plot, "ggplot")
  p <- vapply(c("two.sided", "less", "greater"), function(a) testtwogroups(y ~ g, d, alternative = a, method = "brunnermunzel", plot = FALSE)$primary_test$p.value, 0)
  expect_equal(p[["less"]] + p[["greater"]], 1)
  expect_equal(p[["two.sided"]], 2 * min(p[2:3]))
  expect_equal(testtwogroups(y ~ g, d, plot = FALSE)$alternative_tests$brunner_munzel$p.value, p[["two.sided"]])
})

test_that("groups that do not overlap give NA and a report that says so", {
  d <- data.frame(y = c(1:5, 11:15), g = rep(c("a", "b"), each = 5))
  x <- testtwogroups(y ~ g, d, method = "brunnermunzel")
  expect_true(is.na(x$primary_test$p.value))
  expect_match(report(x), "could not compute a p-value")
  expect_no_error(capture.output(print(x)))
  expect_lt(testtwogroups(y ~ g, d, plot = FALSE)$primary_test$p.value, 0.001)
})
