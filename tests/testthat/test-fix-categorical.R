# Fixes from the book (categorical group): 2 x 2 headline RD, rationale, correct, McNemar effects and exact test,
# repeated recoding and wording, multinomial df and null, samplesizemultinomial.

rossi <- data.frame(arrest = rep(c(0, 1, 0, 1), c(158, 58, 66, 50)), fin = rep(c("no", "yes"), c(216, 116)))

test_that("testcategorical 2 x 2: RD headline, V kept, rationale, correct", {
  x <- testcategorical(arrest ~ fin, rossi, plot = FALSE)
  em <- x$alternative_tests$effect_measures
  expect_match(x$effect_size$name, "^Risk difference")
  expect_equal(x$effect_size$estimate, 50 / 116 - 58 / 216)
  expect_equal(c(x$effect_size$conf.low, x$effect_size$conf.high), c(em$conf.low[1], em$conf.high[1]))
  expect_equal(em$measure, c("RD", "RR", "OR", "NNT"))
  tab <- table(rossi$arrest, rossi$fin)
  expect_equal(x$alternative_tests$cramers_v$estimate, sqrt(unname(chisq.test(tab, correct = FALSE)$statistic) / 332))
  expect_match(x$recommended$rationale, "all expected counts >= 5", fixed = TRUE)
  y <- testcategorical(arrest ~ fin, rossi, plot = FALSE, correct = TRUE)
  expect_equal(y$primary_test$p.value, chisq.test(tab)$p.value)
  expect_equal(x$primary_test$p.value, chisq.test(tab, correct = FALSE)$p.value)
  z <- testcategorical(cyl ~ gear, mtcars, plot = FALSE)
  expect_equal(z$effect_size$name, "Cramer's V"); expect_null(z$alternative_tests$cramers_v)
  expect_match(z$recommended$rationale, "Fisher exact test chosen: 6 of 9 expected counts < 5", fixed = TRUE)
})

pc <- data.frame(before = factor(rep(c("yes", "yes", "no", "no"), c(30, 5, 15, 50)), c("no", "yes")),
                 after = factor(rep(c("yes", "no", "yes", "no"), c(30, 5, 15, 50)), c("no", "yes")))

test_that("testpairedcategorical: H0, marginal difference, discordant OR, exact test", {
  x <- testpairedcategorical(pc, before, after, plot = FALSE)
  expect_equal(x$primary_test$null_hypothesis,
               "H0: the proportion of yes is the same at before and after (marginal homogeneity).")
  es <- x$effect_size
  d <- (15 - 5) / 100; hw <- qnorm(0.975) * sqrt((20 / 100 - d^2) / 100)
  expect_equal(c(es$estimate[1], es$conf.low[1], es$conf.high[1]), c(d, d - hw, d + hw))
  expect_equal(es$estimate[2], 3)
  ci <- binom.test(15, 20)$conf.int  # exact2x2::mcnemar.exact() gives 1.03647, 10.55115
  expect_equal(c(es$conf.low[2], es$conf.high[2]), as.vector(ci / (1 - ci)))
  expect_equal(round(c(es$conf.low[2], es$conf.high[2]), 5), c(1.03647, 10.55115))
  y <- testpairedcategorical(pc, before, after, exact = TRUE, plot = FALSE)
  expect_equal(y$primary_test$p.value, binom.test(15, 20)$p.value)
  expect_equal(round(y$primary_test$p.value, 5), 0.04139)  # exact2x2::mcnemar.exact()
  expect_equal(y$recommended$test, "Exact McNemar test (binomial)")
  # Levels missing in one column: table stays 2 x 2.
  z <- testpairedcategorical(data.frame(b = c(rep("yes", 10), "no"), a = "yes"), b, a, plot = FALSE, exact = TRUE)
  expect_equal(z$alternative_tests$discordant_pairs$after_only, 1L); expect_equal(z$primary_test$p.value, 1)
})

test_that("testrepeatedcategorical: common levels, wording, id, W", {
  set.seed(1)
  d <- data.frame(a = sample(c("no", "yes"), 30, TRUE), b = sample(c("no", "yes"), 30, TRUE), c = "yes")
  x <- testrepeatedcategorical(d, c(a, b, c), plot = FALSE)
  m <- sapply(d, function(v) as.integer(v == "yes"))
  q <- unname(DescTools::CochranQTest(m)$statistic)
  expect_equal(unname(x$primary_test$statistic), q)
  expect_equal(nrow(x$posthoc), 3)
  expect_equal(x$posthoc$statistic[2], unname(mcnemar.test(table(factor(m[, 1], 0:1), factor(m[, 3], 0:1)))$statistic))
  expect_match(x$primary_test$null_hypothesis, "exchangeable across a, b, c (implies equal proportions", fixed = TRUE)
  expect_equal(x$effect_size$estimate, unname(friedman.test(m)$statistic) / (30 * 2))
  expect_equal(x$effect_size$magnitude, magnitude_w(q / 60))
  expect_warning(testrepeatedcategorical(d, c(a, b, c), id = a, plot = FALSE), "deprecated")
})

test_that("testmultinomial: estimated lowers df (vcd::goodfit on Saxony), H0 states p", {
  sax <- c(3, 24, 104, 286, 670, 1033, 1343, 1112, 829, 478, 181, 45, 7)
  sx <- data.frame(boys = factor(rep(0:12, sax), 0:12)); ph <- sum(0:12 * sax) / (12 * sum(sax))
  x <- testmultinomial(sx, boys, p = dbinom(0:12, 12, ph), estimated = 1, plot = FALSE)
  # vcd::goodfit(Saxony, "binomial", par = list(size = 12)): df = 11, Pearson X2 = 110.505
  expect_equal(unname(x$primary_test$parameter), 11)
  expect_equal(round(unname(x$primary_test$statistic), 3), 110.505)
  expect_equal(x$primary_test$p.value, pchisq(x$primary_test$statistic, 11, lower.tail = FALSE))
  expect_match(x$primary_test$null_hypothesis, "1 parameter estimated", fixed = TRUE)
  y <- testmultinomial(data.frame(g = c("a", "a", "b", "c")), g, plot = FALSE)
  expect_equal(y$primary_test$null_hypothesis, "H0: the 3 categories of g are equally likely (p = 1/3 each).")
  z <- testmultinomial(data.frame(g = c("a", "a", "b", "c")), g, p = c(.5, .25, .25), plot = FALSE)
  expect_match(report(z), "p = (a: 0.5, b: 0.25, c: 0.25)", fixed = TRUE)
  expect_error(testmultinomial(sx, boys, p = dbinom(0:12, 12, ph), estimated = 12, plot = FALSE), "degree")
})

test_that("samplesizemultinomial matches pwr::pwr.chisq.test", {
  x <- samplesizemultinomial(w = 0.3, k = 4, power = 0.8)
  expect_s3_class(x, "sample_size")
  expect_equal(x$n, 121.1396, tolerance = 1e-6)  # pwr::pwr.chisq.test(w = 0.3, df = 3, power = 0.8)$N
  expect_equal(x$n_adjusted, 122)
  y <- samplesizemultinomial(p1 = c(.4, .3, .2, .1), estimated = 1, dropout = 0.1)
  expect_equal(y$n, 63.2697, tolerance = 1e-6)  # pwr.chisq.test(w = sqrt(0.2), df = 2, power = 0.9)$N
  expect_equal(y$n_adjusted, 72)
  expect_s3_class(plot(x), "ggplot")
  expect_match(report(y), "Cohen's w = 0.447, df = 2", fixed = TRUE)
})
