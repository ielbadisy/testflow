sim <- function(n1, n2, seed = 1, gmr = 0.95, sw = 0.2) {
  set.seed(seed); n <- n1 + n2
  d <- data.frame(id = rep(seq_len(n), each = 2), per = rep(1:2, n),
                  trt = c(rep(c("T", "R"), n1), rep(c("R", "T"), n2)))
  d$auc <- exp(4 + 0.1 * (d$per == 2) + log(gmr) * (d$trt == "T") + rep(rnorm(n, 0, 0.4), each = 2) + rnorm(2 * n, 0, sw))
  d$seq <- rep(rep(c("TR", "RT"), c(n1, n2)), each = 2)
  d
}

test_that("crossover equals the ANOVA with subject, period and treatment", {
  for (k in list(c(12, 12), c(15, 8))) {
    d <- sim(k[1], k[2]); d$trt <- factor(d$trt, c("R", "T"))
    r <- testbioequivalence(auc ~ trt, d, reference = "R", id = id, period = per, plot = FALSE)
    m <- lm(log(auc) ~ factor(id) + factor(per) + trt, d); s <- summary(m)$coefficients
    expect_equal(log(r$primary_test$estimate), s["trtT", 1])
    expect_equal(log(c(r$primary_test$conf.low, r$primary_test$conf.high)), as.numeric(confint(m, "trtT", level = 0.9)))
    expect_equal(r$primary_test$parameter, m$df.residual)
    expect_equal(r$cv, sqrt(exp(sigma(m)^2) - 1))
    e <- r$alternative_tests$effects
    expect_equal(e$p.value[1:2], unname(s[c("trtT", "factor(per)2"), 4]))
    expect_equal(log(e$ratio[2]), s["factor(per)2", 1])
    # sequence effect: between-subject error stratum
    u <- aggregate(log(auc) ~ id + seq, d, mean)
    st <- t.test(u[[3]] ~ factor(u$seq, c("TR", "RT")), var.equal = TRUE)
    expect_equal(e$p.value[3], st$p.value)
    expect_equal(log(e$ratio[3]), st$estimate[[1]] - st$estimate[[2]])
  }
})

test_that("results agree with PowerTOST and the planning functions", {
  skip_if_not_installed("PowerTOST")
  d <- sim(14, 14)
  r <- testbioequivalence(auc ~ trt, d, reference = "R", id = id, period = per, plot = FALSE); p <- r$primary_test
  expect_equal(c(p$conf.low, p$conf.high),
               as.numeric(PowerTOST::CI.BE(pe = p$estimate, CV = r$cv, n = c(14, 14), design = "2x2")))
  expect_equal(p$p.value, as.numeric(PowerTOST::pvalue.TOST(pe = p$estimate, CV = r$cv, n = c(14, 14), design = "2x2")))
  expect_s3_class(samplesizebioequivalence(gmr = 0.95, cv_within = r$cv), "sample_size")
})

test_that("parallel design equals t.test on logs", {
  d <- sim(20, 26); d <- d[d$per == 1, ]; d$trt <- factor(d$trt, c("T", "R"))
  for (ve in c(FALSE, TRUE)) {
    p <- testbioequivalence(auc ~ trt, d, reference = "R", design = "parallel", var.equal = ve, plot = FALSE)$primary_test
    tt <- function(...) t.test(log(auc) ~ trt, d, var.equal = ve, ...)
    expect_equal(log(c(p$conf.low, p$conf.high)), as.numeric(tt(conf.level = 0.9)$conf.int))
    expect_equal(p$p.value, max(tt(mu = log(0.8), alternative = "greater")$p.value,
                                tt(mu = log(1.25), alternative = "less")$p.value))
  }
})

test_that("reference sets the direction, row order does not matter", {
  d <- sim(12, 12)
  f <- function(d, ref) testbioequivalence(auc ~ trt, d, reference = ref, id = id, period = per, plot = FALSE)$primary_test
  a <- f(d, "R"); b <- f(d, "T")
  expect_equal(a$estimate, 1 / b$estimate); expect_equal(a$p.value, b$p.value)
  set.seed(9); expect_equal(f(d[sample(nrow(d)), ], "R"), a)
})

test_that("incomplete subjects are left out and counted; output reads well", {
  d <- sim(12, 12); d$auc[3] <- NA
  r <- testbioequivalence(auc ~ trt, d, reference = "R", id = id, period = per)
  s <- testbioequivalence(auc ~ trt, d[d$id != 2, ], reference = "R", id = id, period = per)
  expect_equal(r$primary_test, s$primary_test)
  expect_match(paste(r$assumptions$message, collapse = " "), "23 subjects analysed (T-R: 11, R-T: 12); 1 without", fixed = TRUE)
  expect_output(print(r), "Average Bioequivalence"); expect_output(print(r), "t(21) = ", fixed = TRUE)
  expect_s3_class(plot(r), "ggplot")
})

test_that("wrong input stops", {
  d <- sim(6, 6); f <- function(...) testbioequivalence(auc ~ trt, ..., plot = FALSE)
  expect_error(f(d, reference = "R"), "id")
  expect_error(f(d, id = id, period = per), "reference")
  expect_error(f(d, reference = "X", id = id, period = per), "reference")
  expect_error(testbioequivalence(log(auc) ~ trt, d, reference = "R", id = id, period = per), "original scale")
  expect_error(f(transform(d, auc = auc * (id > 1)), reference = "R", id = id, period = per), "positive")
  expect_error(f(d[d$seq == "TR", ], reference = "R", id = id, period = per), "sequences")
  expect_error(f(rbind(d, d[1, ]), reference = "R", id = id, period = per), "one row per period")
})
