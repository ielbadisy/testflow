test_that("targets as primary carry one effect size per row", {
  set.seed(1)
  d <- data.frame(ref = rep(c("case", "no"), c(80, 120)))
  d$test <- ifelse(d$ref == "case", ifelse(runif(200) < 0.7, "case", "no"),
                   ifelse(runif(200) < 0.9, "no", "case"))
  r <- testdiagnostic(d, test, ref, se0 = 0.6, sp0 = 0.85, primary = "targets", plot = FALSE)
  expect_equal(r$primary_test$effect_size, r$alternative_tests$targets$estimate)
  expect_equal(r$primary_test$effect_size_name, c("Sensitivity", "Specificity"))
})
