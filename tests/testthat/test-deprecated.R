# exported names of the CRAN release 1.0.5 that were renamed
OLD <- c("make_cardio_data", "report_test", "sample_size", "sample_size_adjust_dropout", "sample_size_binary",
  "sample_size_bioequivalence", "sample_size_cluster_adjust", "sample_size_continuous", "sample_size_ordinal",
  "sample_size_precision", "sample_size_survival", "test_agreement", "test_categorical", "test_correlation",
  "test_correlation_matrix", "test_cox", "test_diagnostic", "test_factorial", "test_groups", "test_icc",
  "test_linear_regression", "test_logistic_regression", "test_multinomial", "test_one_sample", "test_outliers",
  "test_paired", "test_paired_categorical", "test_proportion", "test_repeated", "test_repeated_categorical",
  "test_repeated_long", "test_roc", "test_survival", "test_two_groups")

test_that("every renamed function is exported under both names and forwards to the new one", {
  ex <- getNamespaceExports("testflow")
  expect_setequal(intersect(OLD, ex), OLD)
  expect_setequal(intersect(gsub("_", "", OLD), ex), gsub("_", "", OLD))
  for (f in OLD) expect_true(gsub("_", "", f) %in% all.names(body(getExportedValue("testflow", f))))
})

test_that("old names warn and give the result of the new ones, bare column names and formulas included", {
  expect_warning(a <- test_two_groups(mtcars, mpg, am), "testtwogroups")
  expect_equal(a$primary_test$p.value, testtwogroups(mtcars, mpg, am)$primary_test$p.value)
  expect_warning(a <- test_groups(mpg ~ cyl, data = mtcars), "testgroups")
  expect_equal(a$primary_test$p.value, testgroups(mpg ~ cyl, data = mtcars)$primary_test$p.value)
  expect_warning(a <- sample_size_binary(p1 = .3, p2 = .5), "samplesizebinary")
  expect_equal(a$n_total, samplesizebinary(p1 = .3, p2 = .5)$n_total)
})

test_that("the two adjustment helpers still return a plain number under their old names", {
  expect_identical(suppressWarnings(sample_size_adjust_dropout(100, .1)), 112L)
  expect_identical(suppressWarnings(sample_size_adjust_dropout(c(50, 60), .1)), c(56L, 67L))
  expect_identical(suppressWarnings(sample_size_cluster_adjust(64, 20, .05)), 125L)
})
