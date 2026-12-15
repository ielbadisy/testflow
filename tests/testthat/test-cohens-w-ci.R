test_that("testcategorical: Cohen's w and Cramer's V CIs match effectsize (two-sided)", {
  skip_if_not_installed("effectsize")
  d <- data.frame(cyl = factor(mtcars$cyl), gear = factor(mtcars$gear))
  x <- suppressWarnings(testcategorical(cyl ~ gear, d, plot = FALSE))
  ew <- effectsize::cohens_w(table(d$cyl, d$gear), ci = 0.95, alternative = "two.sided")
  w <- x$alternative_tests$cohens_w
  expect_equal(w$estimate, ew$Cohens_w, tolerance = 1e-6)
  expect_equal(c(w$conf.low, w$conf.high), c(ew$CI_low, ew$CI_high), tolerance = 1e-3)
  ev <- effectsize::cramers_v(table(d$cyl, d$gear), adjust = FALSE, ci = 0.95, alternative = "two.sided")
  expect_equal(c(x$effect_size$conf.low, x$effect_size$conf.high), c(ev$CI_low, ev$CI_high), tolerance = 1e-3)
  y <- testcategorical(am ~ vs, transform(mtcars, am = factor(am), vs = factor(vs)), plot = FALSE, alpha = 0.1)
  ey <- effectsize::cohens_w(table(mtcars$am, mtcars$vs), ci = 0.9, alternative = "two.sided")
  expect_equal(c(y$alternative_tests$cohens_w$conf.low, y$alternative_tests$cohens_w$conf.high),
               c(ey$CI_low, ey$CI_high), tolerance = 1e-3)
})

test_that("testmultinomial: Cohen's w CI matches effectsize and inverts the noncentral chi-square", {
  skip_if_not_installed("effectsize")
  d <- data.frame(g = factor(rep(c("a", "b", "c"), c(30, 20, 50))))
  x <- testmultinomial(d, g, plot = FALSE)
  ew <- effectsize::cohens_w(c(30, 20, 50), p = rep(1 / 3, 3), ci = 0.95, alternative = "two.sided")
  expect_equal(c(x$effect_size$conf.low, x$effect_size$conf.high), c(ew$CI_low, ew$CI_high), tolerance = 1e-3)
  chi <- x$primary_test$statistic
  expect_equal(pchisq(chi, 2, ncp = 100 * x$effect_size$conf.low^2), 0.975, tolerance = 1e-6)
  expect_equal(pchisq(chi, 2, ncp = 100 * x$effect_size$conf.high^2), 0.025, tolerance = 1e-6)
  p <- c(0.2, 0.3, 0.5)
  y <- testmultinomial(d, g, p = p, plot = FALSE)
  ey <- effectsize::cohens_w(c(30, 20, 50), p = p, ci = 0.95, alternative = "two.sided")
  expect_equal(y$effect_size$conf.low, ey$CI_low, tolerance = 1e-3)
  expect_match(report(x), "95% CI")
})
