test_that("p-values and statistics are written in APA style", {
  expect_equal(pstr(c(0.0004, 0.0470, 0.5, 0.9999, NA)), c("p < .001", "p = .047", "p = .500", "p = 1.000", "p not computable"))
  expect_equal(stat_text("t", 1.4986, 33.1035), "t(33.10) = 1.50")
  expect_equal(stat_text("F", 1.49, c(4, 760.674)), "F(4, 760.67) = 1.49")
  expect_equal(stat_text("W", 267.5, NA), "W = 267.50")
})

test_that("the report uses the symbol and df of the test and keeps the stored numbers", {
  d <- data.frame(y = c(5.1, 4.8, 6.2, 5.5, 6.9, 7.1, 6.4, 8.0, 7.7, 6.6, 9.2, 8.8, 7.9, 9.9, 8.1), g = gl(3, 5))
  two <- droplevels(d[d$g != "3", ])
  w <- testtwogroups(y ~ g, two, plot = FALSE)
  ref <- t.test(y ~ g, two)
  expect_equal(w$primary_test$p.value, ref$p.value)
  expect_equal(w$primary_test$parameter, unname(ref$parameter))
  expect_match(report(w), sprintf("t(%.2f) = %.2f, %s.", ref$parameter, ref$statistic, pstr(ref$p.value)), fixed = TRUE)
  expect_match(report(testtwogroups(y ~ g, two, method = "wilcoxon", plot = FALSE)), "W = 2.00, p = .037", fixed = TRUE)
  expect_match(report(testgroups(y ~ g, d, method = "anova", plot = FALSE)), "F(2, 12) = ", fixed = TRUE)
  expect_match(report(testgroups(y ~ g, d, method = "kruskal", plot = FALSE)), "chi-square(2) = ", fixed = TRUE)
  expect_match(report(testlinearregression(y ~ g, d, plot = FALSE)), "F(2, 12) = ", fixed = TRUE)
  r <- testicc(data.frame(a = c(9, 6, 8, 7, 10, 6), b = c(2, 1, 4, 1, 5, 2), c = c(5, 3, 6, 2, 6, 4), d = c(8, 2, 8, 6, 9, 7)), c("a", "b", "c", "d"), plot = FALSE)
  expect_match(report(r), "F(5, 15) = 11.03, p < .001", fixed = TRUE)
})

test_that("no report or printed result keeps the old wording", {
  d <- makecardiodata(60)
  out <- list(testpaired(sbp_baseline ~ sbp_3m, d, plot = FALSE), testcategorical(sex ~ controlled_3m, d, plot = FALSE),
              testrepeated(d, c(sbp_baseline, sbp_3m, sbp_6m), plot = FALSE), testcorrelation(age ~ sbp_3m, d, plot = FALSE),
              testfactorial(sbp_3m ~ sex * treatment, d, plot = FALSE))
  for (x in out) expect_no_match(paste(c(report(x), capture.output(print(x))), collapse = "\n"), "= <|df = |p = 0\\.")
})

test_that("the Bland-Altman bias test is written as a t test", {
  d <- data.frame(a = c(10, 12, 15, 11, 18), b = c(9, 13, 13, 10, 16))
  expect_match(report(testblandaltman(d, a, b, plot = FALSE)), sprintf("t(4) = %.2f", t.test(d$a, d$b, paired = TRUE)$statistic), fixed = TRUE)
})
