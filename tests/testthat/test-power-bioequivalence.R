# Absolute agreement within tol.
near <- function(x, y, tol) expect_lt(max(abs(x - y)), tol)

test_that("powerbioequivalence() matches PowerTOST::power.TOST() over a grid (exact and nct)", {
  skip_if_not_installed("PowerTOST")
  g <- expand.grid(cv = c(0.1, 0.2, 0.3, 0.5, 0.8), gmr = c(0.85, 0.9, 0.95, 1, 1.1, 1.25),
                   n = c(4, 7, 12, 24, 25, 48, 400))
  ref <- function(...) suppressMessages(suppressWarnings(PowerTOST::power.TOST(...)))
  for (m in c("exact", "nct")) {
    p <- with(g, powerbioequivalence(n, gmr = gmr, cv_within = cv, method = m))
    r <- mapply(function(cv, gmr, n) ref(CV = cv, theta0 = gmr, n = n, method = m), g$cv, g$gmr, g$n)
    near(p, r, 1e-7)
  }
  gp <- g[g$n %% 2 == 0, ]
  p <- with(gp, powerbioequivalence(n * 2.5, "parallel", gmr = gmr, cv_between = cv, allocation = 1.5))
  r <- mapply(function(cv, gmr, n) ref(CV = cv, theta0 = gmr, n = c(n, 1.5 * n), design = "parallel"),
              gp$cv, gp$gmr, gp$n)
  near(p, r, 1e-7)
  near(powerbioequivalence(30, gmr = 0.95, cv_within = 0.25, alpha = 0.025, lower = 0.9, upper = 1 / 0.9),
               ref(CV = 0.25, theta0 = 0.95, n = 30, alpha = 0.025, theta1 = 0.9), 1e-7)
})

test_that("powerbioequivalence() is consistent with samplesizebioequivalence()", {
  for (cfg in list(c(gmr = 0.95, cv = 0.25), c(gmr = 0.9, cv = 0.3), c(gmr = 1, cv = 0.2))) {
    x <- samplesizebioequivalence(gmr = cfg[["gmr"]], cv_within = cfg[["cv"]], power = 0.9)
    pw <- powerbioequivalence(x$n_total - c(2, 0), gmr = cfg[["gmr"]], cv_within = cfg[["cv"]])
    expect_true(pw[2] >= 0.9 && pw[1] < 0.9)
  }
  expect_equal(powerbioequivalence(c(12, 24, 48), gmr = 1.3, cv_within = 0.2) < 0.05, rep(TRUE, 3))
  expect_error(powerbioequivalence(24), "cv_within")
})
