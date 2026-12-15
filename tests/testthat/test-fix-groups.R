ph_d <- function() {
  set.seed(3)
  data.frame(y = c(rnorm(12, 10), rnorm(15, 11, 2), rnorm(9, 12, 3), 10),
             g = factor(rep(c("a", "b", "c", "a"), c(12, 15, 9, 1))))
}

test_that("welch and wilcoxon post hoc tables keep raw p, estimate, statistic and CI", {
  d <- ph_d(); lv <- levels(d$g)
  w <- testgroups(y ~ g, d, posthoc = "welch", p.adjust.method = "holm", plot = FALSE)$posthoc
  ref <- pairwise.t.test(d$y, d$g, pool.sd = FALSE, p.adjust.method = "holm")$p.value
  expect_equal(w$table$p.adj, ref[lower.tri(ref, TRUE)], tolerance = 1e-12)
  expect_equal(w$result$p.value, ref, tolerance = 1e-12)
  tt <- t.test(d$y[d$g == "a"], d$y[d$g == "b"])
  expect_equal(unlist(w$table[1, c("estimate", "statistic", "conf.low", "conf.high", "p")]),
               c(estimate = unname(tt$estimate[1] - tt$estimate[2]), statistic = unname(tt$statistic),
                 conf.low = tt$conf.int[1], conf.high = tt$conf.int[2], p = tt$p.value), tolerance = 1e-12)
  expect_equal(w$table$p.adj, p.adjust(w$table$p, "holm"))
  x <- testgroups(y ~ g, d, posthoc = "wilcoxon", plot = FALSE)$posthoc
  ref <- pairwise.wilcox.test(d$y, d$g, p.adjust.method = "BH", exact = FALSE)$p.value
  expect_equal(x$table$p.adj, ref[lower.tri(ref, TRUE)], tolerance = 1e-12)
  wt <- wilcox.test(d$y[d$g == "b"], d$y[d$g == "c"], exact = FALSE, conf.int = TRUE)
  expect_equal(x$table$estimate[3], unname(wt$estimate)); expect_equal(x$table$statistic[3], unname(wt$statistic))
  expect_false(anyNA(x$table[, c("estimate", "statistic", "conf.low", "conf.high", "p")]))
})

test_that("post hoc estimates are group1 minus group2 for every method", {
  d <- ph_d(); m <- tapply(d$y, d$g, mean); r <- tapply(rank(d$y), d$g, mean)
  est <- function(ph) testgroups(y ~ g, d, posthoc = ph, plot = FALSE)$posthoc$table$estimate[1]
  for (ph in c("tukey", "gameshowell", "welch")) expect_equal(est(ph), unname(m["a"] - m["b"]))
  for (ph in c("dunn", "conover")) expect_equal(est(ph), unname(r["a"] - r["b"]))
  expect_equal(est("dscf"), median(outer(d$y[d$g == "a"], d$y[d$g == "b"], "-")))
  skip_if_not_installed("PMCMRplus")
  gh <- testgroups(y ~ g, d, posthoc = "gameshowell", plot = FALSE)$posthoc$table
  ref <- PMCMRplus::gamesHowellTest(y ~ g, d)$p.value
  expect_equal(gh$p, ref[lower.tri(ref, TRUE)], tolerance = 1e-6)
  expect_true(all(gh$conf.low < gh$estimate & gh$estimate < gh$conf.high))
})

test_that("testdunn returns a testflow object with print, plot and report", {
  d <- transform(ToothGrowth, grp = interaction(supp, dose))
  x <- testdunn(len ~ grp, d, p.adjust.method = "holm")
  expect_s3_class(x, c("testflow_dunn", "testflow_groups", "testflow"))
  expect_equal(x$primary_test$p.value, kruskal.test(len ~ grp, d)$p.value)
  expect_equal(nrow(x$posthoc$table), choose(6, 2))
  expect_s3_class(plot(x), "ggplot"); expect_s3_class(plot(x, type = "posthoc"), "ggplot")
  expect_match(report(x), "Dunn's test \\(holm-adjusted\\)")
  expect_output(print(x), "Kruskal-Wallis")
  expect_equal(testdunn(d, len, grp, plot = FALSE)$posthoc$table, testdunn(len ~ grp, d, plot = FALSE)$posthoc$table)
})

test_that("testfactorial coerces type and uses sum-to-zero contrasts for Type III", {
  skip_if_not_installed("car")
  d <- afex::laptop_urry
  x3 <- testfactorial(overall ~ talk * condition, d, type = 3L, plot = FALSE)
  expect_equal(x3$primary_test, testfactorial(overall ~ talk * condition, d, type = 3, plot = FALSE)$primary_test)
  ref <- car::Anova(lm(overall ~ talk * condition, d, contrasts = list(talk = "contr.sum", condition = "contr.sum")),
                    type = 3)
  expect_equal(x3$primary_test$statistic, ref[c("talk", "condition", "talk:condition"), "F value"])
  old <- options(contrasts = c("contr.treatment", "contr.poly")); on.exit(options(old))
  expect_equal(testfactorial(overall ~ talk * condition, d, type = "3", plot = FALSE)$primary_test$statistic,
               x3$primary_test$statistic)
  x1 <- testfactorial(overall ~ talk * condition, d, type = 1L, plot = FALSE)
  expect_equal(x1$primary_test$statistic, unname(anova(aov(overall ~ talk * condition, d))[1:3, "F value"]))
  expect_error(testfactorial(overall ~ talk * condition, d, type = 4, plot = FALSE), "1, 2 or 3")
  msg <- x1$assumptions$message[x1$assumptions$name == "Balanced design"]
  expect_match(msg, "depend on the order"); expect_no_match(msg, "not order-dependent")
})

test_that("testfactorial reports partial eta squared per term and cell descriptives", {
  d <- afex::laptop_urry
  x <- testfactorial(overall ~ talk * condition, d, plot = FALSE)
  a <- car::Anova(lm(overall ~ talk * condition, d), type = 2)
  pe <- a$`Sum Sq`[1:3] / (a$`Sum Sq`[1:3] + a$`Sum Sq`[4])
  expect_equal(x$effect_size$estimate, pe); expect_equal(x$primary_test$effect_size, pe)
  expect_equal(x$alternative_tests$effect_sizes$eta.sq, a$`Sum Sq`[1:3] / sum(a$`Sum Sq`))
  skip_if_not_installed("effectsize")
  expect_equal(x$alternative_tests$effect_sizes$partial.eta.sq,
               effectsize::eta_squared(a, partial = TRUE, verbose = FALSE)$Eta2_partial, tolerance = 1e-10)
  out <- capture.output(print(x))
  expect_equal(sum(grepl("^partial eta squared \\(", out)), 3)
  expect_equal(nrow(x$descriptives), 10)
  expect_equal(x$descriptives$mean[x$descriptives$group == "islam:laptop"],
               mean(d$overall[d$talk == "islam" & d$condition == "laptop"]))
})

test_that("testtrend labels the ordinal result chi-square(1) and accepts data-first calls", {
  b <- psych::bfi
  r <- testtrend(N4 ~ education, b, plot = FALSE)
  expect_match(format_primary_result(r), "^chi-square\\(1\\) = ")
  expect_equal(testtrend(b, N4, education, plot = FALSE)$primary_test, r$primary_test)
  skip_if_not_installed("coin")
  bb <- na.omit(b[, c("N4", "education")])
  ref <- coin::lbl_test(factor(N4, ordered = TRUE) ~ factor(education, ordered = TRUE), bb)
  expect_equal(r$primary_test$p.value, coin::pvalue(ref), tolerance = 1e-8)
})

test_that("teststratified defaults to the uncorrected CMH test", {
  u <- as.data.frame(UCBAdmissions); u <- u[rep(seq_len(nrow(u)), u$Freq), 1:3]
  arr <- table(factor(u$Gender, c("Female", "Male")), factor(u$Admit, c("Rejected", "Admitted")), u$Dept)
  expect_equal(teststratified(Admit ~ Gender | Dept, u, plot = FALSE)$primary_test$p.value,
               mantelhaen.test(arr, correct = FALSE)$p.value)
  expect_equal(teststratified(Admit ~ Gender | Dept, u, correct = TRUE, plot = FALSE)$primary_test$p.value,
               mantelhaen.test(arr)$p.value)
})

test_that("testrepeated checks and plots the analysed subjects, in the order of measures", {
  skip_if_not_installed("HSAUR3")
  B <- HSAUR3::BtheB; m <- c("bdi.pre", "bdi.2m", "bdi.3m", "bdi.5m", "bdi.8m")
  x <- testrepeated(B, c(bdi.pre, bdi.2m, bdi.3m, bdi.5m, bdi.8m), between = treatment, times = c(0, 2, 3, 5, 8))
  cc <- B[complete.cases(B[, m]), ]
  nm <- x$assumptions$name[grepl("^Normality", x$assumptions$name)]
  expect_equal(nm, paste0("Normality: ", m))
  expect_equal(x$assumptions$statistic[match(nm, x$assumptions$name)],
               unname(vapply(m, function(v) shapiro.test(cc[[v]])$statistic, 0)))
  p <- plot(x)
  expect_true(is.numeric(p$data$time)); expect_equal(sort(unique(p$data$time)), c(0, 2, 3, 5, 8))
  expect_equal(nrow(p$data), nrow(cc) * length(m))
  expect_match(p$labels$caption, "Plot and tests: 52 of 100")
  skip_if_not_installed("afex")
  B$id <- seq_len(nrow(B))
  L <- reshape(B[complete.cases(B[, m]), ], direction = "long", varying = m, v.names = "bdi", timevar = "time",
               times = m, idvar = "id")
  a2 <- afex::aov_ez("id", "bdi", L, within = "time", between = "treatment", type = 2,
                     anova_table = list(correction = "none"))$anova_table
  expect_equal(x$alternative_tests$mixed_anova$statistic, a2$F, tolerance = 1e-8)
})

test_that("Kendall's W and the matched-pairs rank-biserial r use the 0.1/0.3/0.5 thresholds", {
  skip_if_not_installed("HSAUR3")
  B <- HSAUR3::BtheB; m <- c("bdi.pre", "bdi.2m", "bdi.3m", "bdi.5m", "bdi.8m")
  f <- testrepeated(B, c(bdi.pre, bdi.2m, bdi.3m, bdi.5m, bdi.8m), method = "friedman", plot = FALSE)$effect_size
  expect_equal(f$magnitude, magnitude_w(f$estimate)); expect_equal(f$magnitude, "small")
  expect_equal(magnitude_w(c(0.05, 0.1, 0.3, 0.5)), c("negligible", "small", "moderate", "large"))
  e <- testpaired(bdi.2m ~ bdi.pre, B, method = "wilcoxon", plot = FALSE)$effect_size
  expect_equal(e$magnitude[2], magnitude_w(e$estimate[2]))
})
