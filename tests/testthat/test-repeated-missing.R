wide <- transform(data.frame(matrix(c(5, 7, 9, 6, 9, 12, 4, 4, 8, 7, 8, 8, 3, 6, 7, 5, 5, 9, 6, 8, 13, 4, 7, 6), 8, byrow = TRUE)),
                  id = 1:8, g = rep(c("a", "b"), 4))
gap <- wide; gap$X3[1] <- NA; gap$X2[4] <- NA

test_that("every repeated-measures test uses the subjects with all measures", {
  f <- \(d, m) testrepeated(d, c(X1, X2, X3), id = id, between = g, plot = FALSE, method = m)
  a <- f(gap, "anova"); b <- f(wide[-c(1, 4), ], "anova")
  expect_equal(a$primary_test, b$primary_test)
  expect_equal(a$alternative_tests$mixed_anova, b$alternative_tests$mixed_anova)
  expect_equal(a$effect_size, b$effect_size)
  expect_identical(a$alternative_tests$mixed_anova$term, c("g", "time", "time:g"))
  expect_match(report(a), "The tests use the 6 of 8 subjects with every measure.", fixed = TRUE)
  expect_no_match(report(b), "subjects with every measure")
})

test_that("method fixes the repeated-measures test", {
  f <- \(m) testrepeated(wide, c(X1, X2, X3), id = id, plot = FALSE, method = m)
  expect_identical(f("friedman")$recommended$test, "Friedman test")
  expect_identical(f("anova")$recommended$test, "Repeated-measures ANOVA")
  expect_match(f("friedman")$recommended$rationale, "Pre-specified")
  expect_equal(f("friedman")$primary_test$p.value, friedman.test(as.matrix(wide[1:3]))$p.value)
})

test_that("the multinomial effect size is Cohen's w", {
  r <- testmultinomial(data.frame(x = rep(c("a", "b"), c(30, 70))), x, p = c(.5, .5), plot = FALSE)
  expect_equal(r$effect_size$estimate, 0.4)
})

test_that("the mixed ANOVA text gives the corrected p-values", {
  r <- testrepeated(wide, c(X1, X2, X3), id = id, between = g, method = "anova"); m <- r$alternative_tests$mixed_anova
  expect_match(report(r), paste0("(", pstr(m$p.gg[3]), " with the Greenhouse-Geisser correction)"), fixed = TRUE)
  expect_match(r$plot$labels$subtitle, pstr(m$p.gg[3]), fixed = TRUE)
})
