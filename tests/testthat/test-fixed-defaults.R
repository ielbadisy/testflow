test_that("no test is chosen from the data unless method = \"auto\"", {
  set.seed(1)
  d <- data.frame(id = 1:30, a = rexp(30)^2, b = rexp(30)^2, c = rexp(30)^2, g = gl(3, 10)) # skewed: "auto" picks rank tests
  l <- reshape(d, direction = "long", varying = list(c("a", "b", "c")), v.names = "y", timevar = "time", idvar = "id")
  f <- list(testonesample = \(...) testonesample(d, a, mu = 1, plot = FALSE, ...),
            testtwogroups = \(...) testtwogroups(a ~ g, droplevels(d[1:20, ]), plot = FALSE, ...),
            testpaired = \(...) testpaired(a ~ b, d, plot = FALSE, ...),
            testgroups = \(...) testgroups(a ~ g, d, plot = FALSE, ...),
            testrepeated = \(...) testrepeated(d, c(a, b, c), id = id, plot = FALSE, ...),
            testrepeatedlong = \(...) testrepeatedlong(l, y, time, id, plot = FALSE, ...),
            testcorrelation = \(...) testcorrelation(a ~ b, d, plot = FALSE, ...))
  test <- \(...) vapply(f, \(k) k(...)$recommended$test, "")
  expect_identical(unname(test()), c("One-sample t-test", "Welch t-test", "Paired t-test", "Welch ANOVA",
                                     "Repeated-measures ANOVA", "Repeated-measures ANOVA", "Pearson Correlation"))
  expect_false(any(test() == test(method = "auto")))
  expect_true(all(grepl("not chosen from the data", vapply(f, \(k) k()$recommended$rationale, ""))))
  expect_identical(sumtab(~ a + b | g, d, p_value = TRUE)$test, rep("Welch ANOVA", 2))
})
