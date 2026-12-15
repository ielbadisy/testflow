dgdata <- function() {
  set.seed(2); ref <- rbinom(200, 1, 0.4); tst <- ifelse(ref == 1, rbinom(200, 1, 0.9), rbinom(200, 1, 0.2))
  data.frame(t = factor(tst), r = factor(ref))
}

test_that("testdiagnostic(primary = \"targets\"): both targets, Holm-adjusted exact binomial tests", {
  d <- dgdata(); tp <- sum(d$t == 1 & d$r == 1); np <- sum(d$r == 1); tn <- sum(d$t == 0 & d$r == 0); nn <- sum(d$r == 0)
  x <- testdiagnostic(d, t, r, se0 = 0.9, sp0 = 0.75, primary = "targets", plot = FALSE)
  p <- c(binom.test(tp, np, 0.9, alternative = "greater")$p.value, binom.test(tn, nn, 0.75, alternative = "greater")$p.value)
  expect_equal(x$primary_test$p.unadjusted, p); expect_equal(x$primary_test$p.value, p.adjust(p, "holm"))
  expect_equal(x$alternative_tests$targets$p.adj, p.adjust(p, "holm"))
  expect_equal(x$primary_test$statistic, c(tp, tn)); expect_equal(x$effect_size$name, c("Sensitivity", "Specificity"))
  expect_equal(x$effect_size$conf.low[1], binom.test(tp, np)$conf.int[1])
  expect_equal(x$primary_test$null_hypothesis, c("H0: sensitivity <= 0.90.", "H0: specificity <= 0.75."))
  acc <- testdiagnostic(d, t, r, plot = FALSE)$primary_test
  expect_equal(x$alternative_tests$accuracy$p.value, acc$p.value)
  expect_output(print(x), "Holm-adjusted"); expect_output(print(summary(x)), "Specificity: ")
  expect_match(report(x), "Holm adjustment")
})

test_that("testdiagnostic(primary = \"targets\"): one target, default unchanged, errors", {
  d <- dgdata()
  y <- testdiagnostic(d, t, r, sp0 = 0.7, primary = "targets")
  expect_equal(nrow(y$primary_test), 1); expect_equal(y$primary_test$statistic.label, "true negatives")
  expect_null(y$alternative_tests$targets$p.adj)
  expect_output(print(y), "true negatives = 99"); expect_s3_class(y$plot, "ggplot")
  z <- testdiagnostic(d, t, r, se0 = 0.8, sp0 = 0.7, plot = FALSE)
  expect_match(z$primary_test$method, "no-information"); expect_match(report(z), "Holm-adjusted")
  expect_error(testdiagnostic(d, t, r, primary = "targets"), "se0")
})
