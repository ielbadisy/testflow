test_that("samplesizesurvival allocation: Schoenfeld events match gsDesign::nEvents(ratio =)", {
  skip_if_not_installed("gsDesign")
  for (r in c(0.5, 2, 3)) {
    s <- samplesizesurvival(hr = 0.7, survival_a = 0.6, power = 0.8, allocation = r)
    expect_equal(s$required_events, ceiling(gsDesign::nEvents(hr = 0.7, alpha = 0.025, beta = 0.2, ratio = r)))
    qa <- 0.4; qb <- 1 - 0.6^0.7
    d <- (1 + r)^2 * (qnorm(0.975) + qnorm(0.8))^2 / (r * log(0.7)^2)
    expect_equal(unname(s$n_per_group), as.integer(ceiling(d * c(1, r) / (qa + r * qb))))
    expect_equal(s$n_total, sum(s$n_per_group))
  }
})

test_that("samplesizesurvival allocation: Freedman sizes match powerSurvEpi::ssizeCT.default(k =)", {
  skip_if_not_installed("powerSurvEpi")
  for (r in c(0.5, 2)) {
    f <- samplesizesurvival(hr = 0.7, survival_a = 0.7, power = 0.8, method = "freedman", allocation = r)
    ref <- powerSurvEpi::ssizeCT.default(power = 0.8, k = r, pE = 1 - 0.7^0.7, pC = 0.3, RR = 0.7, alpha = 0.05)
    expect_equal(unname(f$n_per_group), unname(ref[c("nC", "nE")]))
  }
})

test_that("samplesizesurvival allocation: equal allocation unchanged, other objectives, report", {
  expect_equal(samplesizesurvival(hr = 0.7, survival_a = 0.7, power = 0.8, allocation = 1)$n_per_group,
               c(A = 474L, B = 474L))
  ni2 <- samplesizesurvival(objective = "noninferiority", hr = 1, margin_hr = 1.3, survival_a = 0.7, allocation = 2)
  expect_equal(ni2$required_events, ceiling(4.5 * (qnorm(0.95) + qnorm(0.9))^2 / log(1.3)^2))
  x <- samplesizesurvival(hr = 0.7, survival_a = 0.6, allocation = 2, dropout = 0.1)
  expect_match(report(x), "allocation 2.000:1"); expect_output(print(x), "allocation B:A")
  expect_equal(x$n_per_group[["B"]], ceiling(ceiling(samplesizesurvival(hr = 0.7, survival_a = 0.6, allocation = 2)$n *
                                                       2 / 3) / 0.9))
  expect_s3_class(plot(x, vary = list(allocation = c(1, 2, 3))), "ggplot")
})
