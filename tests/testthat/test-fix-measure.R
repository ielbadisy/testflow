rossi <- function() { skip_if_not_installed("carData"); carData::Rossi }

test_that("testcox(term =) makes the term's Wald test primary, LR and omnibus kept", {
  r <- rossi()
  x <- testcox(survival::Surv(week, arrest) ~ fin + age + prio, r, term = "fin", plot = FALSE)
  f <- survival::coxph(survival::Surv(week, arrest) ~ fin + age + prio, r)
  f0 <- survival::coxph(survival::Surv(week, arrest) ~ age + prio, r)
  expect_equal(x$primary_test$statistic, unname(summary(f)$coefficients["finyes", "z"]^2))
  expect_equal(x$primary_test$p.value, unname(summary(f)$coefficients["finyes", "Pr(>|z|)"]))
  expect_equal(x$alternative_tests$term_lr$statistic, anova(f0, f)$Chisq[2])
  expect_equal(x$alternative_tests$omnibus$statistic, unname(summary(f)$logtest["test"]))
  expect_equal(x$effect_size$estimate, unname(exp(coef(f)["finyes"])))
  expect_equal(c(x$effect_size$conf.low, x$effect_size$conf.high), unname(exp(confint(f)["finyes", ])))
  expect_match(report(x), "chi-square\\(1\\) = 3.33, p = .068")
  y <- testcox(survival::Surv(week, arrest) ~ fin + age + race, r, term = c("fin", "race"), plot = FALSE)
  b <- coef(f2 <- survival::coxph(survival::Surv(week, arrest) ~ fin + age + race, r))[c(1, 3)]
  expect_equal(y$primary_test$statistic, drop(b %*% solve(vcov(f2)[c(1, 3), c(1, 3)], b)))
  expect_equal(y$primary_test$parameter, 2)
  expect_equal(testcox(survival::Surv(week, arrest) ~ fin + age, r, plot = FALSE)$primary_test$parameter, 2)
  expect_error(testcox(survival::Surv(week, arrest) ~ fin, r, term = "age"), "not in the model")
})

test_that("testsurvival: rho, k groups and one-sided alternative match survdiff", {
  r <- rossi(); r$g <- cut(r$age, c(0, 20, 25, 30, 99))
  s <- testsurvival(survival::Surv(week, arrest) ~ fin, r, rho = 1, plot = FALSE)
  ref <- survival::survdiff(survival::Surv(week, arrest) ~ fin, r, rho = 1)
  expect_equal(s$primary_test$statistic, ref$chisq)
  expect_equal(s$primary_test$p.value, ref$pvalue)
  expect_match(s$primary_test$method, "Fleming-Harrington rho = 1")
  k <- testsurvival(survival::Surv(week, arrest) ~ g, r)
  refk <- survival::survdiff(survival::Surv(week, arrest) ~ g, r)
  expect_equal(k$primary_test$statistic, refk$chisq); expect_equal(k$primary_test$parameter, 3)
  expect_equal(nrow(k$effect_size), 3)
  expect_s3_class(plot(k), "ggplot")
  l <- testsurvival(survival::Surv(week, arrest) ~ fin, r, alternative = "less", plot = FALSE)
  two <- testsurvival(survival::Surv(week, arrest) ~ fin, r, plot = FALSE)
  expect_equal(l$primary_test$z^2, two$primary_test$statistic)
  expect_lt(l$primary_test$z, 0)
  expect_equal(l$primary_test$p.value, pnorm(l$primary_test$z))
  expect_equal(l$primary_test$p.value, two$primary_test$p.value / 2)
  g <- testsurvival(survival::Surv(week, arrest) ~ fin, r, alternative = "greater", plot = FALSE)
  expect_equal(g$primary_test$p.value, 1 - l$primary_test$p.value)
  expect_error(testsurvival(survival::Surv(week, arrest) ~ g, r, alternative = "less"), "two groups")
})

test_that("unweighted testagreement keeps the factor levels in table and plot", {
  skip_if_not_installed("vcd"); skip_if_not_installed("irr")
  d <- as.data.frame(as.table(vcd::MSPatients[, , 1])); d <- d[rep(seq_len(nrow(d)), d$Freq), 1:2]
  x <- testagreement(d, Winnipeg.Neurologist, New.Orleans.Neurologist)
  lv <- levels(d$Winnipeg.Neurologist)
  expect_identical(rownames(x$alternative_tests$agreement_table), lv)
  expect_identical(levels(ggplot2::ggplot_build(plot(x))$plot$data$r1), lv)
  expect_equal(x$effect_size$estimate, irr::kappa2(d)$value)
  n <- testagreement(data.frame(a = c(1, 2, 10, 10, 2), b = c(1, 10, 10, 2, 2)), a, b, plot = FALSE)
  expect_identical(rownames(n$alternative_tests$agreement_table), c("1", "2", "10"))
})

test_that("testroc defaults to DeLong (as pROC) and truncates the AUC interval to [0, 1]", {
  skip_if_not_installed("pROC")
  set.seed(3)
  d <- data.frame(m = c(rnorm(30, 3), rnorm(30)), y = rep(c("yes", "no"), each = 30))
  x <- testroc(d, m, y, plot = FALSE)
  r <- pROC::roc(d$y, d$m, levels = c("no", "yes"), direction = "<", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  expect_match(x$primary_test$method, "DeLong")
  expect_equal(x$primary_test$conf.low, ci[1], tolerance = 1e-10)
  expect_equal(x$primary_test$conf.high, min(ci[3], 1))
  expect_lte(x$primary_test$conf.high, 1)
  expect_match(testroc(d, m, y, plot = FALSE, method = "hanley")$primary_test$method, "Hanley")
})

test_that("testdiagnostic labels number correct, gives two-sided accuracy CI, no df, and target tests", {
  skip_if_not_installed("caret")
  d <- data.frame(t = rep(c("neg", "pos", "neg", "pos"), c(80, 12, 9, 41)),
                  r = rep(c("absent", "absent", "present", "present"), c(80, 12, 9, 41)))
  x <- testdiagnostic(d, t, r, se0 = 0.7, sp0 = 0.9, plot = FALSE)
  cm <- caret::confusionMatrix(factor(d$t, labels = c("absent", "present")), factor(d$r), positive = "present")$overall
  expect_equal(x$primary_test$statistic, 121); expect_equal(x$primary_test$trials, 142)
  expect_equal(x$primary_test$p.value, unname(cm["AccuracyPValue"]))
  expect_equal(c(x$primary_test$conf.low, x$primary_test$conf.high), unname(cm[c("AccuracyLower", "AccuracyUpper")]))
  expect_true(is.na(x$primary_test$parameter))
  expect_false(any(grepl("^df", capture.output(print(summary(x))))))
  expect_match(x$recommended$test, "number correct")
  tg <- x$alternative_tests$targets
  expect_equal(tg$p.value, c(binom.test(41, 50, 0.7, "greater")$p.value, binom.test(80, 92, 0.9, "greater")$p.value))
  expect_match(report(x), "sensitivity 82% \\(41/50\\) vs target 70%, p = .040")
  expect_s3_class(plot(testdiagnostic(d, t, r, se0 = 0.7)), "ggplot")
  expect_null(testdiagnostic(d, t, r, plot = FALSE)$alternative_tests$targets)
})

test_that("testicc adds average-measure ICCs matching psych::ICC and irr::icc", {
  skip_if_not_installed("psych"); skip_if_not_installed("irr")
  set.seed(1)
  m <- matrix(rnorm(120), 30) + rnorm(30) * 2 + rep(c(0, 0.5, 1, 0), each = 30); d <- as.data.frame(m)
  x <- testicc(d, c(V1, V2, V3, V4), plot = FALSE)$alternative_tests$icc_table
  ps <- psych::ICC(d, lmer = FALSE)$results
  expect_equal(x$estimate, ps$ICC[c(1:3, 4:6)], tolerance = 1e-10)
  expect_equal(x$conf.low, ps$`lower bound`, tolerance = 1e-8)
  expect_equal(x$conf.high, ps$`upper bound`, tolerance = 1e-8)
  expect_equal(x$estimate[4], irr::icc(d, "oneway", unit = "average")$value)
  expect_equal(x$estimate[6], irr::icc(d, "twoway", "consistency", "average")$value)
  expect_equal(x$conf.low[6], irr::icc(d, "twoway", "consistency", "average")$lbound)
})

test_that("testoutliers counts distinct rows, includes Mahalanobis, maps rows back and warns only when needed", {
  r <- rossi()
  expect_silent(x <- testoutliers(c(age, prio), r, plot = FALSE))
  i <- x$alternative_tests$iqr
  expect_equal(x$primary_test$statistic, length(unique(i$row[i$is_outlier])))
  expect_equal(x$primary_test$values, sum(i$is_outlier))
  expect_match(report(x), "flagged 55 distinct rows")
  b <- testoutliers(c(age, prio), r, method = "both", plot = FALSE)
  md <- mahalanobis(r[, c("age", "prio")], colMeans(r[, c("age", "prio")]), cov(r[, c("age", "prio")]))
  expect_equal(b$primary_test$mahalanobis, sum(md > qchisq(0.975, 2)))
  expect_equal(b$primary_test$statistic, length(union(i$row[i$is_outlier], which(md > qchisq(0.975, 2)))))
  g <- testoutliers(c(age, prio), r, group = fin)
  gi <- g$alternative_tests$iqr
  expect_equal(gi$value, ifelse(gi$variable == "age", r$age[gi$row], r$prio[gi$row]))
  a <- r$prio[r$fin == "yes"]; q <- quantile(a, c(0.25, 0.75))
  expect_equal(sum(gi$is_outlier & gi$variable == "prio" & gi$fin == "yes"), sum(a > q[2] + 1.5 * diff(q) | a < q[1] - 1.5 * diff(q)))
  pd <- ggplot2::ggplot_build(plot(g))$plot$data
  expect_equal(pd$is_outlier[match(paste(gi$row, gi$variable), paste(pd$row, pd$variable))], gi$is_outlier)
  r2 <- r; r2$age[3] <- NA
  expect_false(3 %in% testoutliers(c(age, prio), r2, method = "both", plot = FALSE)$alternative_tests$mahalanobis$row)
  expect_warning(testoutliers(c(age), r, method = "mahalanobis", plot = FALSE), "at least two")
})

test_that("samplesizekappa matches kappaSize (goodness of fit) and simulation (asymptotic)", {
  a <- samplesizekappa(0.6, kappa0 = 0.4, props = 0.3, method = "goodness-of-fit")
  expect_s3_class(a, "sample_size")
  expect_equal(a$n, 190.456, tolerance = 1e-4) # kappaSize::PowerBinary(0.4, 0.6, 0.3)$N = 190.4564
  expect_equal(a$n_adjusted, 191L)
  # Precision: half-width 0.1 at kappa 0.7; simulated mean half-width of testagreement's CI at n = 236 is 0.0995.
  b <- samplesizekappa(0.7, width = 0.1, props = 0.3)
  expect_equal(b$n_adjusted, 236L)
  # kappa0 = 0: the null variance is the one of testagreement's z test.
  p <- c(0.2, 0.3, 0.5); pe <- sum(p^2)
  expect_equal(kappavar(0, p), (pe + pe^2 - sum(p^2 * 2 * p)) / (1 - pe)^2)
  k3 <- samplesizekappa(0.6, kappa0 = 0.4, props = p)
  expect_equal(k3$n_adjusted, 110L)
  expect_match(report(k3), "required subjects = 110")
  expect_s3_class(plot(k3), "gg"); expect_s3_class(plot(b), "gg")
  expect_equal(samplesizekappa(0.7, width = 0.1, props = 0.3, dropout = 0.1)$n_adjusted, 263L)
  expect_error(samplesizekappa(0.7), "either")
  expect_error(samplesizekappa(0.6, kappa0 = 0.4, props = c(.2, .3, .5), method = "goodness-of-fit"), "two categories")
})

test_that("samplesizeicc matches ICC.Sample.Size (power) and Bonett (precision)", {
  expect_equal(samplesizeicc(0.8, icc0 = 0.6, raters = 2)$n_adjusted, 49L) # calculateIccSampleSize(.8, .6, 2)
  expect_equal(samplesizeicc(0.8, icc0 = 0.6, raters = 4, alternative = "one.sided", power = 0.9)$n_adjusted, 31L)
  # Bonett (2002) with full width w = 2 * half-width.
  expect_equal(samplesizeicc(0.85, width = 0.1, raters = 3)$n,
               1 + 8 * qnorm(0.975)^2 * 0.15^2 * (1 + 2 * 0.85)^2 / (3 * 2 * 0.2^2))
  x <- samplesizeicc(0.7, width = 0.1, raters = 3)
  expect_equal(x$n_adjusted, 68L) # simulated mean half-width of testicc ICC(1,1) at n = 68: 0.0995
  expect_null(x$power)
  expect_s3_class(plot(x), "gg"); expect_type(report(x), "character")
})
