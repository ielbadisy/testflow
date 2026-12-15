test_that("every samplesize* object fills n_per_group and n_total", {
  objs <- list(
    samplesizecontinuous(delta = 8, sd = 16), samplesizecontinuous("paired", delta = 4, sd_diff = 16),
    samplesizebinary(p1 = 0.3, p2 = 0.22, power = 0.8), samplesizebinary("paired", discordant_or = 2, discordance_rate = 0.3),
    samplesizesurvival(hr = 0.7, survival_a = 0.7, power = 0.8), samplesizeordinal(p_superiority = 0.6),
    samplesizecorrelation(r = 0.3), samplesizeprecision("continuous", width = 2, sd = 10),
    samplesizebioequivalence(cv_within = 0.2), samplesizeprediction(parameters = 10, csrsquared = 0.1, prevalence = 0.2)
  )
  for (x in objs) {
    expect_false(is.null(x$n_per_group)); expect_false(is.null(x$n_total))
    if (length(x$n_per_group) > 1) expect_equal(sum(x$n_per_group), x$n_total) else expect_equal(x$n_per_group, x$n_total)
  }
  b <- samplesizebinary(p1 = 0.3, p2 = 0.22, power = 0.8)
  expect_equal(b$n_total, 2 * ceiling(stats::power.prop.test(p1 = 0.3, p2 = 0.22, power = 0.8)$n))
  s <- samplesizesurvival(hr = 0.7, survival_a = 0.7, power = 0.8)
  expect_equal(s$n_per_group, c(A = 474L, B = 474L)); expect_equal(s$n_total, 948L)
})

test_that("samplesizesurvival: schoenfeld/freedman match gsDesign and powerSurvEpi, old names deprecated", {
  skip_if_not_installed("gsDesign"); skip_if_not_installed("powerSurvEpi")
  s <- samplesizesurvival(hr = 0.7, survival_a = 0.7, power = 0.8, method = "schoenfeld")
  expect_equal(s$required_events, ceiling(gsDesign::nEvents(hr = 0.7, alpha = 0.025, beta = 0.2)))
  f <- samplesizesurvival(hr = 0.7, survival_a = 0.7, power = 0.8, method = "freedman")
  ref <- powerSurvEpi::ssizeCT.default(power = 0.8, k = 1, pE = 1 - 0.7^0.7, pC = 0.3, RR = 0.7, alpha = 0.05)
  expect_equal(unname(f$n_per_group), unname(ref))
  expect_warning(o <- samplesizesurvival(hr = 0.7, survival_a = 0.7, method = "exponential"), "schoenfeld")
  expect_equal(o$n_total, samplesizesurvival(hr = 0.7, survival_a = 0.7)$n_total)
  expect_warning(samplesizesurvival(hr = 0.7, survival_a = 0.7, method = "ph_only"), "freedman")
})

test_that("samplesizesurvival without survival_a gives events only", {
  expect_message(e <- samplesizesurvival(hr = 0.7), "Only the number of events")
  expect_true(is.na(e$n_total)); expect_true(all(is.na(e$n_per_group))); expect_equal(e$required_events, 331)
  expect_match(report(e), "needs the event probability")
  expect_error(samplesizesequential(n_fixed = e), "required_events")
})

test_that("samplesizecontinuous uses `margin` for non-inferiority and equivalence", {
  ni <- samplesizecontinuous(objective = "noninferiority", delta = 0, sd = 16, margin = 5)
  ref <- stats::power.t.test(delta = 5, sd = 16, sig.level = 0.05, power = 0.9, alternative = "one.sided")$n
  expect_equal(ni$n_per_group[["A"]], ceiling(2 * 16^2 * (qnorm(0.95) + qnorm(0.9))^2 / 25))
  expect_lt(abs(ni$n_per_group[["A"]] - ref), 2)
  eq <- samplesizecontinuous(objective = "equivalence", sd = 16, margin = 8)
  expect_equal(eq$n_per_group, c(A = 87L, B = 87L))
  expect_warning(old <- samplesizecontinuous(objective = "equivalence", sd = 16, delta = 8), "deprecated")
  expect_equal(old$n_per_group, eq$n_per_group)
  expect_error(samplesizecontinuous(objective = "equivalence", sd = 16), "`margin` is required")
  expect_error(samplesizecontinuous(objective = "noninferiority", sd = 16, margin = 5, delta = 1, expected_difference = 2),
               "disagree")
  expect_equal(samplesizecontinuous(objective = "noninferiority", sd = 16, margin = 5, delta = 1)$n_per_group,
               samplesizecontinuous(objective = "noninferiority", sd = 16, margin = 5, expected_difference = 1)$n_per_group)
})

test_that("paired equivalence is the one-sample TOST (PowerTOST paired)", {
  skip_if_not_installed("PowerTOST")
  # PowerTOST's paired CV is the per-measurement SD: SD of differences = CV * sqrt(2).
  pt <- function(t0, pw) PowerTOST::sampleN.TOST(alpha = 0.05, targetpower = pw, logscale = FALSE, theta0 = t0,
                                                 theta1 = -5, theta2 = 5, CV = 16 / sqrt(2), design = "paired",
                                                 print = FALSE)[["Sample size"]]
  x <- samplesizecontinuous("paired", "equivalence", margin = 5, sd_diff = 16, method = "t")
  expect_equal(x$n_total, pt(0, 0.9))
  y <- samplesizecontinuous("paired", "equivalence", margin = 5, sd_diff = 16, expected_difference = 1, power = 0.8,
                            method = "t")
  expect_equal(y$n_total, pt(1, 0.8))
  z <- samplesizecontinuous("paired", "equivalence", margin = 5, sd_diff = 16)
  expect_equal(z$n_total, ceiling(16^2 * (qnorm(0.95) + qnorm(0.95))^2 / 25))
})

test_that("Wald precision warns only for small n p or n (1 - p)", {
  expect_warning(samplesizeprecision("binary", "one_sample", width = 0.05, p = 0.264), NA)
  expect_warning(samplesizeprecision("binary", "one_sample", width = 0.05, p = 0.02), "Wald")
})

test_that("repeated design reports the effective SD of the subject mean", {
  x <- samplesizecontinuous("repeated", delta = 4, sd = 16, n_time = 4, correlation = 0.5)
  expect_match(report(x), "effective SD of the subject mean = 12.649", fixed = TRUE)
  expect_false(grepl("sd_diff", report(x)))
  expect_match(report(samplesizecontinuous("paired", delta = 4, sd_diff = 16)), "sd_diff = 16.000", fixed = TRUE)
})

test_that("samplesizeclusteradjust returns a sample-size object and takes a planning object", {
  p <- samplesizecontinuous(delta = 2, sd = 6.9, power = 0.9)
  x <- samplesizeclusteradjust(p, m = 45, rho = 0.17)
  expect_s3_class(x, "sample_size_cluster"); expect_s3_class(x, "sample_size")
  de <- 1 + 44 * 0.17
  expect_equal(x$design_effect, de)
  expect_equal(x$n_per_group, c(A = 2129L, B = 2129L)); expect_equal(x$n_total, 4258L)
  expect_equal(x$clusters_per_group, c(A = 48, B = 48)); expect_equal(x$clusters_total, 96)
  expect_equal(samplesizeclusteradjust(p$n_per_group[[1]], m = 45, rho = 0.17)$n_per_group, x$n_per_group)
  expect_match(report(x), "48 clusters per arm")
  expect_output(print(x), "Adjusted per-group n")
  expect_s3_class(plot(x), "ggplot")
  expect_s3_class(plotclusteradjust(x, m = c(10, 45)), "ggplot")
  g <- samplesizeclusteradjust(100, m = c(10, 20), rho = c(0.01, 0.05))
  expect_equal(nrow(g$grid), 4); expect_equal(g$design_effect, max(g$grid$design_effect))
  # Rounded before ceiling: 100 * 1.09 is 109.00000000000001 in floating point.
  expect_equal(g$grid$n, ceiling(round(100 * (1 + (g$grid$m - 1) * g$grid$rho), 8)))
  expect_equal(samplesizesequential(n_fixed = x)$n_fixed, 4258L)
})
