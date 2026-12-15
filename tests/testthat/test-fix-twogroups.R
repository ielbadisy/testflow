skip_if_not_installed("WRS2")

h <- subset(WRS2::hangover, time == 1)

test_that("one-sided alternatives give one-sided nulls in testtwogroups", {
  h0 <- function(m, a) testtwogroups(symptoms ~ group, h, alternative = a, method = m, plot = FALSE)$primary_test$null_hypothesis
  expect_match(h0("welch", "greater"), "mean(control) <= mean(alcoholic)", fixed = TRUE)
  expect_match(h0("student", "less"), "mean(control) >= mean(alcoholic)", fixed = TRUE)
  expect_match(h0("wilcoxon", "greater"), "does not tend to be larger in control")
  expect_match(h0("brunnermunzel", "greater"), "<= 0.5", fixed = TRUE)
  expect_match(h0("brunnermunzel", "less"), ">= 0.5", fixed = TRUE)
  expect_match(h0("welch", "two.sided"), "is equal across levels")
  x <- testtwogroups(symptoms ~ group, h, alternative = "greater", plot = FALSE)
  expect_match(x$alternative_tests$brunner_munzel$null_hypothesis, "<= 0.5", fixed = TRUE)
  expect_equal(x$primary_test$p.value, t.test(symptoms ~ group, h, alternative = "greater")$p.value)
})

test_that("bootstrap and permutation report first level minus second", {
  b <- testbootstrap(symptoms ~ group, h, B = 499, seed = 1, plot = FALSE)
  m <- tapply(h$symptoms, h$group, mean)
  expect_equal(b$primary_test$estimate, unname(m[1] - m[2]))
  expect_match(b$effect_size$name, "(control - alcoholic)", fixed = TRUE)
  # same BCa interval as boot::boot.ci() on the stratified bootstrap of first minus second
  st <- function(d, i) { d <- d[i, ]; mean(d$symptoms[d$group == "control"]) - mean(d$symptoms[d$group == "alcoholic"]) }
  set.seed(1); bb <- boot::boot(h, st, R = 999, strata = h$group)
  ci <- boot::boot.ci(bb, type = "perc")$percent[4:5]
  b2 <- testbootstrap(symptoms ~ group, h, B = 999, type = "percentile", seed = 1, plot = FALSE)
  expect_equal(c(b2$primary_test$conf.low, b2$primary_test$conf.high), ci, tolerance = 0.25)
  r <- testbootstrap(symptoms ~ group, h, B = 199, seed = 1, contrast = "ratio", plot = FALSE)
  expect_equal(r$primary_test$estimate, unname(m[1] / m[2]))
  expect_match(r$effect_size$name, "(control / alcoholic)", fixed = TRUE)
  p <- testpermutation(symptoms ~ group, h, alternative = "greater", B = 1999, seed = 1, plot = FALSE)
  expect_equal(p$primary_test$estimate, unname(m[1] - m[2]))
  expect_match(p$effect_size$name, "(control - alcoholic)", fixed = TRUE)
  ref <- coin::pvalue(coin::oneway_test(symptoms ~ group, h, alternative = "greater",
                                        distribution = coin::approximate(nresample = 1e4)))
  expect_equal(p$primary_test$p.value, as.numeric(ref), tolerance = 0.02)
})

test_that("Brunner-Munzel plot shows theta and medians, not means", {
  x <- testtwogroups(symptoms ~ group, h, method = "brunnermunzel")
  expect_match(x$plot$labels$subtitle, "theta = 0.67 (95% CI 0.51 to 0.83)", fixed = TRUE)
  expect_match(x$plot$labels$caption, "median")
  expect_false(any(vapply(x$plot$layers, function(l) inherits(l$geom, "GeomPointrange"), logical(1))))
  ref <- lawstat::brunner.munzel.test(h$symptoms[h$group == "alcoholic"], h$symptoms[h$group == "control"])
  expect_equal(x$primary_test$estimate, unname(ref$estimate), tolerance = 1e-8)
})

test_that("Wilcoxon one-sample returns the pseudo-median and a rank effect size", {
  set.seed(1); d <- data.frame(v = rexp(30) - 0.3)
  o <- testonesample(d, v, method = "wilcoxon", plot = FALSE)
  ref <- wilcox.test(d$v, conf.int = TRUE, exact = FALSE)
  expect_equal(o$primary_test$estimate, unname(ref$estimate))
  expect_equal(c(o$primary_test$conf.low, o$primary_test$conf.high), as.numeric(ref$conf.int))
  es <- effectsize::rank_biserial(d$v, mu = 0)
  expect_equal(o$effect_size$name, "Matched-pairs rank-biserial r")
  expect_equal(o$effect_size$estimate, es$r_rank_biserial, tolerance = 1e-8)
  expect_equal(o$effect_size$magnitude, magnitude_w(es$r_rank_biserial))
  expect_match(testonesample(d, v, mu = 0.2, alternative = "greater", plot = FALSE)$primary_test$null_hypothesis,
               "mean of v is at most 0.20")
  expect_equal(testonesample(d, v, plot = FALSE)$effect_size$name, "Cohen's d")
})

test_that("design-based proportion uses degf df, t label and the design CI in the plot", {
  data(api, package = "survey", envir = environment())
  x <- testproportion(apiclus1, both, success = "Yes", p = 0.5, cluster = "dnum", weights = "pw")
  des <- survey::svydesign(ids = ~dnum, weights = ~pw, data = transform(apiclus1, s = as.numeric(both == "Yes")))
  ci <- as.numeric(confint(survey::svyciprop(~s, des, method = "logit")))
  expect_equal(x$primary_test$parameter, survey::degf(des))
  expect_equal(c(x$primary_test$conf.low, x$primary_test$conf.high), ci)
  m <- survey::svymean(~s, des); tt <- unname((coef(m) - 0.5) / survey::SE(m))[1]
  expect_equal(x$primary_test$p.value, unname(2 * pt(-abs(tt), survey::degf(des))))
  expect_match(report(x), "t(14) = 7.40", fixed = TRUE)
  eb <- ggplot2::layer_data(x$plot, 2)
  expect_equal(c(eb$ymin, eb$ymax), ci)
  g <- testproportion(apiclus1, both, success = "Yes", p = 0.5, cluster = "dnum", weights = "pw", alternative = "greater")
  expect_equal(g$primary_test$p.value, unname(pt(-tt, survey::degf(des))))
  expect_equal(g$primary_test$conf.high, 1)
})

test_that("testproportion gains alternative", {
  x <- testproportion(mtcars, am, success = 1, p = 0.3, alternative = "greater", plot = FALSE)
  expect_equal(x$primary_test$p.value, prop.test(13, 32, 0.3, "greater", correct = FALSE)$p.value)
  expect_match(x$primary_test$null_hypothesis, "at most 0.3")
  b <- testproportion(mtcars, am, success = 1, p = 0.3, alternative = "less", plot = FALSE)$alternative_tests$exact_binomial
  expect_equal(b$p.value, binom.test(13, 32, 0.3, "less")$p.value)
})

test_that("non-inferiority is labelled as one one-sided test", {
  x <- testequivalence(overall ~ condition, afex::laptop_urry, lower = -8, upper = Inf, plot = FALSE)
  expect_equal(x$primary_test$method, "One-sided Welch t (non-inferiority)")
  expect_match(report(x), "One-sided Welch t (non-inferiority)", fixed = TRUE)
  expect_false(grepl("TOST", report(x)))
  ref <- t.test(overall ~ condition, afex::laptop_urry, mu = -8, alternative = "greater")
  expect_equal(x$primary_test$p.value, ref$p.value)
  s <- testequivalence(overall ~ condition, afex::laptop_urry, lower = -Inf, upper = 8, var.equal = TRUE, plot = FALSE)
  expect_equal(s$primary_test$method, "One-sided Student t (non-inferiority)")
  e <- testequivalence(overall ~ condition, afex::laptop_urry, lower = -8, upper = 8, plot = FALSE)
  expect_equal(e$primary_test$method, "TOST, Welch t (difference in means)")
  d <- data.frame(y = rep(c(TRUE, FALSE, TRUE, FALSE), c(40, 10, 35, 15)), g = rep(c("a", "b"), each = 50))
  pr <- testequivalence(y ~ g, d, lower = -0.1, upper = Inf, plot = FALSE)
  expect_equal(pr$primary_test$method, "One-sided Wald z (non-inferiority)")
})
