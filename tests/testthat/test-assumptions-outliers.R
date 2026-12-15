test_that("outlier methods report different assumptions", {
  dat <- make_assumption_data(60)
  expect_silent(iqr <- testoutliers(c(sbp_3m), data = dat, method = "iqr", plot = FALSE))
  expect_silent(mahal <- testoutliers(c(sbp_3m, ldl, crp), data = dat, method = "mahalanobis", plot = FALSE))
  expect_true(any(grepl("Skewness sensitivity", iqr$assumptions$name)))
  expect_true(any(grepl("Approximate multivariate normality", mahal$assumptions$name)))
})
