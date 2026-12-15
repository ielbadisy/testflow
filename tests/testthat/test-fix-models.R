# Fixes from the book (correlation and regression models); references from stats, MASS, nnet and VGAM.

skip_if_not_installed("carData")
cw <- carData::Cowles
hs <- MASS::housing[rep(1:72, MASS::housing$Freq), ]

test_that("correlation effect names and magnitudes follow the method", {
  k <- testcorrelation(mpg ~ wt, mtcars, method = "kendall", plot = FALSE)
  ref <- suppressWarnings(cor.test(mtcars$wt, mtcars$mpg, method = "kendall", exact = FALSE))
  expect_equal(k$effect_size$name, "Kendall's tau")
  expect_equal(k$effect_size$estimate, unname(ref$estimate))
  expect_equal(k$effect_size$magnitude, magnitude_r(ref$estimate, "kendall"))
  expect_equal(testcorrelation(mpg ~ wt, mtcars, plot = FALSE)$effect_size$name, "Pearson's r")
  expect_equal(testcorrelation(mpg ~ wt, mtcars, method = "spearman", plot = FALSE)$effect_size$name, "Spearman's rho")
  # tau = 0.25 is "small" on its own scale but "moderate" (r = 0.38) on the r scale.
  expect_equal(magnitude_r(0.25, "kendall"), "moderate")
})

test_that("testcorrelation passes `alternative` to cor.test and to the partial test", {
  g <- testcorrelation(mpg ~ wt, mtcars, alternative = "less", plot = FALSE)
  ref <- cor.test(mtcars$wt, mtcars$mpg, alternative = "less")
  expect_equal(g$primary_test$p.value, ref$p.value)
  expect_equal(c(g$primary_test$conf.low, g$primary_test$conf.high), as.vector(ref$conf.int))
  expect_match(g$primary_test$null_hypothesis, "0 or positive")
  pc <- testcorrelation(mpg ~ wt, mtcars, covariates = "hp", alternative = "less", plot = FALSE)
  r <- cor(resid(lm(wt ~ hp, mtcars)), resid(lm(mpg ~ hp, mtcars))); tt <- r * sqrt(29 / (1 - r^2))
  expect_equal(pc$primary_test$p.value, pt(tt, 29))
  expect_equal(pc$primary_test$conf.low, -1)
})

test_that("with covariates, marginal checks and the method table are labelled", {
  pc <- testcorrelation(mpg ~ wt, mtcars, covariates = "hp", plot = FALSE)
  expect_true(all(grepl("(marginal)", pc$assumptions$name, fixed = TRUE)))
  expect_true(all(grepl("(marginal)", pc$alternative_tests$correlation_table$method, fixed = TRUE)))
  expect_equal(pc$effect_size$name, "Partial Pearson's r (given hp)")
})

test_that("testcorrelationmatrix: Pearson default, p.adjust.method, adjusted headline p", {
  m <- suppressWarnings(testcorrelationmatrix(mtcars, c(mpg, hp, wt, qsec), plot = FALSE))
  expect_match(m$recommended$test, "Pearson")
  expect_equal(m$posthoc$estimate[1], cor(mtcars$mpg, mtcars$hp))
  h <- suppressWarnings(testcorrelationmatrix(mtcars, c(mpg, hp, wt, qsec), plot = FALSE, p.adjust.method = "holm"))
  expect_equal(h$posthoc$p.adj, p.adjust(h$posthoc$p, "holm"))
  expect_equal(h$primary_test$p.value, min(p.adjust(h$posthoc$p, "holm")))
  expect_equal(h$effect_size$magnitude, magnitude_r(max(abs(h$posthoc$estimate))))
  # wt-qsec alone: raw p = .339, adjusted p = .339 with one pair; decision follows the adjusted p.
  d <- suppressWarnings(testcorrelationmatrix(mtcars, c(mpg, qsec, drat), plot = FALSE, p.adjust.method = "bonferroni"))
  expect_equal(summary(d)$decision, significance_decision(min(p.adjust(d$posthoc$p, "bonferroni"))))
  expect_error(suppressWarnings(testcorrelationmatrix(mtcars, c(mpg, hp), p.adjust.method = "nope")))
})

test_that("regression `term` gives the LR/F test of the named terms; omnibus kept", {
  f <- glm(volunteer ~ sex + neuroticism * extraversion, binomial, cw)
  r <- testlogisticregression(volunteer ~ sex + neuroticism * extraversion, cw, term = "extraversion:neuroticism",
                              plot = FALSE)
  a <- anova(glm(volunteer ~ sex + neuroticism + extraversion, binomial, cw), f, test = "LRT")
  expect_equal(r$primary_test$statistic, a$Deviance[2])
  expect_equal(r$primary_test$p.value, a[["Pr(>Chi)"]][2])
  expect_match(r$primary_test$null_hypothesis, "neuroticism x extraversion is not associated with volunteer given sex")
  expect_equal(r$alternative_tests$omnibus$statistic, f$null.deviance - f$deviance)
  expect_match(r$alternative_tests$omnibus$null_hypothesis, "none of sex, neuroticism, extraversion, neuroticism x extraversion")
  d1 <- drop1(f, test = "LRT")
  expect_equal(r$alternative_tests$terms$p.value, d1[["Pr(>Chi)"]][-1])
  expect_error(testlogisticregression(volunteer ~ sex + neuroticism, cw, term = "age", plot = FALSE), "not in the model")
  expect_warning(testlogisticregression(volunteer ~ sex + neuroticism * extraversion, cw, term = "neuroticism",
                                        plot = FALSE), "stays in the model")
  l <- testlinearregression(prestige ~ education + income + type, carData::Prestige, term = "type", plot = FALSE)
  al <- anova(lm(prestige ~ education + income, carData::Prestige, subset = !is.na(type)),
              lm(prestige ~ education + income + type, carData::Prestige))
  expect_equal(c(l$primary_test$statistic, l$primary_test$parameter, l$primary_test$df.error, l$primary_test$p.value),
               c(al$F[2], al$Df[2], al$Res.Df[2], al[["Pr(>F)"]][2]))
  expect_equal(report(l), make_report(l))
  o <- testlinearregression(mpg ~ wt + hp, mtcars, plot = FALSE)
  expect_equal(o$primary_test$p.value, unname(pf(summary(lm(mpg ~ wt + hp, mtcars))$fstatistic[1], 2, 29, lower.tail = FALSE)))
})

test_that("ordinal and multinomial `term` and per-term LR tests match MASS / nnet", {
  o <- testordinalregression(Sat ~ Infl + Type + Cont, hs, term = "Type", plot = FALSE)
  full <- MASS::polr(Sat ~ Infl + Type + Cont, hs); red <- MASS::polr(Sat ~ Infl + Cont, hs)
  expect_equal(o$primary_test$statistic, 2 * (c(logLik(full)) - c(logLik(red))), tolerance = 1e-6)
  expect_equal(o$primary_test$parameter, 3)
  expect_equal(o$alternative_tests$terms$statistic, drop1(full, test = "Chisq")$LRT[-1], tolerance = 1e-6)
  m <- testmultinomialregression(Species ~ Sepal.Width + Petal.Width, iris, plot = FALSE)
  fm <- nnet::multinom(Species ~ Sepal.Width + Petal.Width, iris, trace = FALSE, maxit = 1000)
  fr <- nnet::multinom(Species ~ Petal.Width, iris, trace = FALSE, maxit = 1000)
  expect_equal(m$alternative_tests$terms$parameter, c(2, 2))
  expect_equal(m$alternative_tests$terms$statistic[1], anova(fr, fm)[["LR stat."]][2], tolerance = 1e-6)
  mt <- testmultinomialregression(Species ~ Sepal.Width + Petal.Width, iris, term = "Sepal.Width", plot = FALSE)
  expect_equal(mt$primary_test$p.value, m$alternative_tests$terms$p.value[1])
})

test_that("potest = 'lr' is a nested LR test against the non-proportional cumulative logit", {
  o <- testordinalregression(Sat ~ Infl + Type + Cont, hs, potest = "lr", plot = FALSE)
  # VGAM::vglm(Sat ~ Infl + Type + Cont, cumulative(parallel = FALSE)) vs parallel = TRUE: 2 (l1 - l0) = 8.570599.
  expect_equal(o$alternative_tests$proportional_odds$statistic, 8.570599, tolerance = 1e-5)
  expect_equal(o$alternative_tests$proportional_odds$parameter, 6)
})

test_that("McFadden R2 has no magnitude label", {
  r <- testlogisticregression(volunteer ~ sex + neuroticism, cw, plot = FALSE)
  f <- glm(volunteer ~ sex + neuroticism, binomial, cw)
  expect_equal(r$effect_size$estimate, 1 - c(logLik(f)) / c(logLik(update(f, . ~ 1))))
  expect_true(is.na(r$effect_size$magnitude))
  expect_true(is.na(testordinalregression(Sat ~ Infl, hs, plot = FALSE)$effect_size$magnitude))
})

test_that("interaction units: product of units; VIF on the main-effects model", {
  r <- testlogisticregression(volunteer ~ sex + neuroticism * extraversion, cw,
                              units = c(neuroticism = 5, extraversion = 5))
  b <- coef(glm(volunteer ~ sex + neuroticism * extraversion, binomial, cw))
  pd <- ggplot2::ggplot_build(r$plot)$data[[3]]
  expect_equal(sort(10^pd$x), sort(exp(c(b[2], 5 * b[3:4], 25 * b[5]))), ignore_attr = TRUE)
  expect_equal(r$assumptions$status[r$assumptions$name == "Multicollinearity"], "acceptable")
  v <- car::vif(glm(volunteer ~ sex + neuroticism + extraversion, binomial, cw))
  expect_equal(r$assumptions$statistic[r$assumptions$name == "Multicollinearity"], max(v))
})
